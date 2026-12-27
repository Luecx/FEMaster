/**
 * @file test_writer.cpp
 * @brief Tests result-writer metadata and compiled shell-resultant output.
 */

#include "../src/data/field.h"
#include "../src/material/isotropic_elasticity.h"
#include "../src/model/model.h"
#include "../src/model/shell/frt_shell_s4.h"
#include "../src/io/writer/output_field.h"
#include "../src/io/writer/output_request_handler.h"
#include "../src/io/writer/writers.h"
#include "../src/io/writer/writer_frd.h"
#include "../src/io/writer/writer_femr.h"
#include "../src/io/writer/writer_res.h"
#include "../src/section/section_shell_integrated.h"

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

using namespace fem;

namespace {

std::string read_text(const std::string& path) {
    std::ifstream input(path);
    std::ostringstream buffer;
    buffer << input.rdbuf();
    return buffer.str();
}

template<typename T>
T read_binary_value(const std::vector<std::uint8_t>& bytes, Index offset) {
    T value{};
    std::memcpy(&value, bytes.data() + offset, sizeof(T));
    return value;
}

std::vector<std::pair<std::uint32_t, double>> read_femr_frames(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    const std::vector<std::uint8_t> bytes(
        std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>{});
    std::vector<std::pair<std::uint32_t, double>> frames;
    Index offset = 0;
    constexpr Index chunk_header_size = 32;
    while (offset + chunk_header_size <= bytes.size()) {
        const std::string type(reinterpret_cast<const char*>(bytes.data() + offset), 4);
        const auto stored_size = read_binary_value<std::uint64_t>(bytes, offset + 8);
        const Index payload = offset + chunk_header_size;
        if (type == "FRAM") {
            const auto frame_id = read_binary_value<std::uint32_t>(bytes, payload + 4);
            const auto frame_value = read_binary_value<double>(bytes, payload + 8);
            frames.emplace_back(frame_id, frame_value);
        }
        offset = payload + static_cast<Index>(stored_size);
    }
    return frames;
}

} // namespace

TEST(Reader_Writer, WritesFieldTypeForModelField) {
    const std::string output_path = "tests/TMP_WRITER_FIELD.RES";
    std::filesystem::remove(output_path);

    // Nodal output identifies rows through the compiled model
    model::Model model;
    model.set_node(0, 0.0, 0.0, 0.0);
    model.set_node(1, 1.0, 0.0, 0.0);
    model.compile();
    model::Field field("U", model::FieldDomain::NODE, 2, 3);
    field.set_zero();

    {
        io::writer::ResWriter writer(output_path);
        writer.write_field(field, "DISPLACEMENT", model._data.get());
    }

    const std::string text = read_text(output_path);
    EXPECT_NE(text.find("FIELD, NAME=DISPLACEMENT, TYPE=NODE, INDEX_COLS=1, VALUE_COLS=3, ROWS=2"), std::string::npos);

    std::filesystem::remove(output_path);
}

TEST(Reader_Writer, WritesUnprefixedElementNodalFieldThroughHandler) {
    const std::string output_path = "tests/TMP_WRITER_MATRIX.res";
    std::filesystem::remove(output_path);

    model::Model model;
    model.set_node(0, 0.0, 0.0, 0.0);
    model.set_node(1, 1.0, 0.0, 0.0);
    model.set_node(2, 1.0, 1.0, 0.0);
    model.set_node(3, 0.0, 1.0, 0.0);
    model.set_element<model::FRTShellS4>(0, 0, 1, 2, 3);
    auto material = std::make_shared<material::Material>("MAT");
    material->set_elasticity<material::IsotropicElasticity>(1000.0, 0.3);
    model.add_material(material);
    model.add_section(std::make_shared<IntegratedShellSection>(
        material, model._data->parts.get()->elem_sets.get(SET_ELEM_ALL), 0.1, nullptr
    ));
    model.compile();

    model::Field field("SECTION_MOMENTS", model::FieldDomain::ELEMENT_NODAL, 4, 3);
    field.set_zero();

    {
        io::writer::ResultWriters writer("tests/TMP_WRITER_MATRIX", {true, false, false});
        io::writer::OutputRequestHandler output;
        output.bind(&model);
        output.request(io::writer::OutputField::SECTION_MOMENTS, model::FieldDomain::ELEMENT_NODAL);
        output.begin_frame();
        output.provide(io::writer::OutputField::SECTION_MOMENTS, field);
        writer.add_loadcase(1);
        output.write_frame(writer, model._data.get());
    }

    const std::string text = read_text(output_path);
    EXPECT_NE(text.find("FIELD, NAME=SECTION_MOMENTS, TYPE=ELEMENT_NODAL, INDEX_COLS=2, VALUE_COLS=3, ROWS=4"),
              std::string::npos);

    std::filesystem::remove(output_path);
}

TEST(Reader_Writer, WritesSectionForcesAndMomentsToFrd) {
    const std::string output_path = "tests/TMP_WRITER_SECTION_FORCES.FRD";
    std::filesystem::remove(output_path);

    fem::model::Model model;
    model.set_node(0, 0.0, 0.0, 0.0);
    model.set_node(1, 1.0, 0.0, 0.0);
    model.set_node(2, 1.0, 1.0, 0.0);
    model.set_node(3, 0.0, 1.0, 0.0);
    model.set_element<fem::model::FRTShellS4>(0, 0, 1, 2, 3);

    auto material = std::make_shared<fem::material::Material>("MAT");
    material->set_elasticity<fem::material::IsotropicElasticity>(1000.0, 0.3);
    model.add_material(material);

    model.add_section(std::make_shared<fem::IntegratedShellSection>(
        material,
        model._data->parts.get()->elem_sets.get(SET_ELEM_ALL),
        0.1,
        nullptr
    ));
    model.compile();

    // Shell recovery requires the initialized reference geometry
    fem::model::State state;
    state.displacement = fem::model::Field("U0", fem::model::FieldDomain::NODE, 4, 6);
    model.step_begin(state);

    // Section forces and moments are recovered element-nodally and written
    // both unaveraged and as projected nodal values.
    auto [element_forces, element_moments] = model.compute_section_forces(state, state, state);
    fem::model::Field nodal_forces  = element_forces .nodal_avg(*model._data, "SECTION_FORCES");
    fem::model::Field nodal_moments = element_moments.nodal_avg(*model._data, "SECTION_MOMENTS");

    {
        fem::io::writer::FrdWriter writer(output_path);
        writer.write_model_data(*model._data);
        writer.write_field(nodal_forces   , "SECTION_FORCES" , model._data.get());
        writer.write_field(nodal_moments  , "SECTION_MOMENTS", model._data.get());
        writer.write_field(element_forces , "SECTION_FORCES" , model._data.get());
        writer.write_field(element_moments, "SECTION_MOMENTS", model._data.get());
    }

    const std::string text = read_text(output_path);
    EXPECT_NE(text.find(" -5  SF6"), std::string::npos);
    EXPECT_NE(text.find(" -5  SM3"), std::string::npos);

    const auto first_sf = text.find(" -4  SF          6    1");
    ASSERT_NE(first_sf, std::string::npos);
    EXPECT_NE(text.find(" -4  SF          6    1", first_sf + 1), std::string::npos);

    const auto first_sm = text.find(" -4  SM          3    1");
    ASSERT_NE(first_sm, std::string::npos);
    EXPECT_NE(text.find(" -4  SM          3    1", first_sm + 1), std::string::npos);

    std::filesystem::remove(output_path);
}

TEST(Reader_Writer, WritesReactionForcesToFrd) {
    const std::string output_path = "tests/TMP_WRITER_REACTIONS.FRD";
    std::filesystem::remove(output_path);

    model::Model model;
    model.set_node(0, 0.0, 0.0, 0.0);
    model.compile();

    model::Field reactions("REACTION_FORCES", model::FieldDomain::NODE, 1, 6);
    reactions.set_zero();
    reactions(0, 0) = Precision(123.0);
    reactions(0, 3) = Precision(-4.5);

    {
        io::writer::FrdWriter writer(output_path);
        writer.write_model_data(*model._data);
        writer.add_loadcase(1, io::writer::WriterStepType::Static);
        writer.write_field(
            reactions,
            "REACTION_FORCES_2",
            model._data.get(),
            Precision(0.5)
        );
    }

    const std::string text = read_text(output_path);
    EXPECT_NE(text.find(" -4  FORC"), std::string::npos);
    EXPECT_NE(text.find(" -5  F1"), std::string::npos);
    EXPECT_NE(text.find("1.23000E+02"), std::string::npos);
    EXPECT_NE(text.find("-4.50000E+00"), std::string::npos);

    std::filesystem::remove(output_path);
}

TEST(Reader_Writer, WritesPeeqToFrd) {
    const std::string output_path = "tests/TMP_WRITER_PEEQ.FRD";
    std::filesystem::remove(output_path);

    model::Model model;
    model.set_node(0, 0.0, 0.0, 0.0);
    model.compile();

    model::Field peeq("PEEQ", model::FieldDomain::NODE, 1, 1);
    peeq(0, 0) = Precision(0.125);

    {
        io::writer::FrdWriter writer(output_path);
        writer.write_model_data(*model._data);
        writer.add_loadcase(1, io::writer::WriterStepType::Static);
        writer.write_field(peeq, "PEEQ", model._data.get(), Precision(1));
    }

    const std::string text = read_text(output_path);
    EXPECT_NE(text.find(" -4  PE"), std::string::npos);
    EXPECT_NE(text.find(" -5  PE"), std::string::npos);
    EXPECT_NE(text.find("1.25000E-01"), std::string::npos);
    EXPECT_EQ(io::writer::output_field_from_request("peeq"), io::writer::OutputField::PEEQ);

    std::filesystem::remove(output_path);
}

TEST(Reader_Writer, FemrStaticFramesFollowChangingFrameValues) {
    const std::string output_path = "tests/TMP_WRITER_STATIC_FRAMES.FEMR";
    std::filesystem::remove(output_path);

    model::Field field("VALUE", model::FieldDomain::UNKNOWN, 1, 1);
    field.set_zero();

    {
        io::writer::FemrWriter writer(output_path);
        writer.add_loadcase(1, io::writer::WriterStepType::Static);
        writer.write_field(field, "DISPLACEMENT_1", nullptr, 0.25);
        writer.write_field(field, "STRESS_1", nullptr, 0.25);
        writer.write_field(field, "DISPLACEMENT_2", nullptr, 0.5);
        writer.write_field(field, "STRESS_2", nullptr, 0.5);
    }

    const auto frames = read_femr_frames(output_path);
    ASSERT_EQ(frames.size(), 2u);
    EXPECT_EQ(frames[0].first, 0u);
    EXPECT_DOUBLE_EQ(frames[0].second, 0.25);
    EXPECT_EQ(frames[1].first, 1u);
    EXPECT_DOUBLE_EQ(frames[1].second, 0.5);

    std::filesystem::remove(output_path);
}
