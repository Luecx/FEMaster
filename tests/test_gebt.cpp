/**
 * @file test_gebt.cpp
 * @brief Tests the family of geometrically exact beams.
 *
 * Every test runs for all supported node counts. The tests cover symmetry of
 * stiffness and mass, objectivity of an initially curved element with section
 * offsets, consistency of force and tangent, and locking-free bending.
 *
 * @see GEBT
 *
 * @author Finn Eggers
 * @date 22.12.2026
 */

#include "../src/material/isotropic_elasticity.h"
#include "../src/math/so3.h"
#include "../src/model/beam/gebt.h"
#include "../src/model/model.h"
#include "../src/section/profile.h"
#include "../src/section/section_beam.h"

#include <gtest/gtest.h>

#include <Eigen/LU>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <tuple>
#include <utility>

using namespace fem;

/**
 * @brief Provides a one-element model and typed element evaluations.
 *
 * @tparam Element Concrete GEBT instantiation.
 */
template<typename Element>
class GebtTest : public ::testing::Test {
protected:
    static constexpr Index N        = static_cast<Index>(std::tuple_size_v<decltype(Element::node_ids)>);
    static constexpr Index num_dofs = Element::num_dofs;

    using VecQ = StaticVector<num_dofs>;

    model::Model model_;
    Element*     element_ = nullptr;

    void                            build(Precision length, Precision rise, std::shared_ptr<Profile> profile);
    VecQ                            force(const model::Field& displacement);
    static std::shared_ptr<Profile> offset_profile();

private:
    template<std::size_t... I>
    void add_element(std::index_sequence<I...>) {
        model_.template set_element<Element>(0, static_cast<Index>(I)...);
    }
};

/**
 * @brief Builds one element with nodes on the parabola y = 4 h s (1 - s).
 *
 * @param length  Chord length along x.
 * @param rise    Height h of the parabola; zero gives a straight element.
 * @param profile Section profile.
 */
template<typename Element>
void GebtTest<Element>::build(Precision length, Precision rise, std::shared_ptr<Profile> profile) {
    // Nodes equidistant along the chord
    for (Index node = 0; node < N; ++node) {
        const Precision s = static_cast<Precision>(node) / static_cast<Precision>(N - 1);
        model_.set_node(node, s * length, Precision(4) * rise * s * (Precision(1) - s), 0.0);
    }
    add_element(std::make_index_sequence<static_cast<std::size_t>(N)>{});

    auto material = std::make_shared<material::Material>("MAT");
    material->template set_elasticity<material::IsotropicElasticity>(1000.0, 0.25);
    material->set_density(3.0);
    model_.add_material(material);
    model_.add_profile(profile);

    auto section = std::make_shared<BeamSection>();
    section->material_  = material;
    section->profile_   = profile;
    section->direction_ = Vec3(0.0, 1.0, 0.0);
    section->region_    = model_._data->parts.get()->elem_sets.get(SET_ELEM_ALL);
    model_.add_section(section);

    model_.compile();
    element_ = model_._data->elements[0]->template as<Element>();
}

/**
 * @brief Evaluates the exact internal force of a displacement state.
 *
 * @param displacement Nodal displacement field.
 * @return Element force in node-major order.
 */
template<typename Element>
typename GebtTest<Element>::VecQ GebtTest<Element>::force(const model::Field& displacement) {
    model::NodeData output("F", model::FieldDomain::ELEMENT_NODAL, N, 6);
    output.set_zero();

    // Exact evaluation, base and target are the same state
    model::State state;
    state.displacement = displacement;
    element_->evaluate(state, state, state, nullptr, nullptr, &output);

    VecQ result;
    for (Index dof = 0; dof < num_dofs; ++dof) result(dof) = output(dof / 6, dof % 6);
    return result;
}

/**
 * @brief Creates an unsymmetric profile with shear-point and reference offsets.
 *
 * @return Section profile.
 */
template<typename Element>
std::shared_ptr<Profile> GebtTest<Element>::offset_profile() {
    return std::make_shared<Profile>(
        "P",
        2.0, 0.30, 0.40, 0.10, 0.02,
        0.12, -0.08, -0.05, 0.06,
        1.50, 1.40
    );
}

using GebtTypes = ::testing::Types<model::GEBT<2>, model::GEBT<3>, model::GEBT<4>>;
TYPED_TEST_SUITE(GebtTest, GebtTypes);

TYPED_TEST(GebtTest, ReferenceTangentAndMassAreSymmetric) {
    constexpr Index n = TestFixture::num_dofs;
    this->build(2.0, 0.2, this->offset_profile());
    ASSERT_NE(this->element_, nullptr);

    // Reference state with zero displacement
    model::State state;
    state.displacement = model::Field("U0", model::FieldDomain::NODE, TestFixture::N, 6);

    Precision     stiffness_storage[n * n] {};
    Precision     mass_storage     [n * n] {};
    DynamicMatrix K = this->element_->evaluate(state, state, state, stiffness_storage, nullptr, nullptr);
    DynamicMatrix M = this->element_->mass(mass_storage);

    EXPECT_TRUE(K.allFinite());
    EXPECT_TRUE(M.allFinite());
    EXPECT_TRUE(K.isApprox(K.transpose(), 1e-10));
    EXPECT_TRUE(M.isApprox(M.transpose(), 1e-12));

    // The translational mass equals density times volume
    Precision mass = Precision(0);
    for (Index a = 0; a < TestFixture::N; ++a) {
        for (Index b = 0; b < TestFixture::N; ++b) mass += M(6 * a, 6 * b);
    }
    EXPECT_NEAR(mass, 3.0 * this->element_->volume(), 1e-10);
}

TYPED_TEST(GebtTest, FiniteRigidBodyMotionIsStrainFree) {
    // Two-node elements are straight, the rise only affects interior nodes
    this->build(2.0, 0.2, this->offset_profile());
    ASSERT_NE(this->element_, nullptr);

    const Vec3 theta(1.35, -0.75, 0.90);
    const Vec3 translation(0.35, -0.20, 0.15);
    const Mat3 R = math::so3::rotation_matrix(theta);

    model::Field displacement("U", model::FieldDomain::NODE, TestFixture::N, 6);
    for (Index node = 0; node < TestFixture::N; ++node) {
        const Vec3 X = this->model_._data->positions_reference->row_vec3(node);
        const Vec3 u = translation + R * X - X;
        for (Index d = 0; d < 3; ++d) {
            displacement(node, d)     = u(d);
            displacement(node, d + 3) = theta(d);
        }
    }

    EXPECT_LT(this->force(displacement).norm(), Precision(1e-8));
}

TYPED_TEST(GebtTest, TangentMatchesResidualDerivative) {
    constexpr Index n = TestFixture::num_dofs;
    this->build(2.0, 0.2, this->offset_profile());
    ASSERT_NE(this->element_, nullptr);

    // Deformed state with large, node-dependent rotations
    const std::array<Precision, 6> amplitude{0.06, 0.15, -0.09, 0.42, -0.38, 0.55};

    model::State state;
    state.displacement = model::Field("U", model::FieldDomain::NODE, TestFixture::N, 6);
    for (Index dof = 0; dof < n; ++dof) {
        state.displacement(dof / 6, dof % 6) = amplitude[dof % 6] * std::cos(Precision(1.3) * static_cast<Precision>(dof));
    }

    Precision     storage[n * n] {};
    DynamicMatrix K = this->element_->evaluate(state, state, state, storage, nullptr, nullptr);

    // Central differences of the exact residual
    const Precision h = Precision(2e-6);
    for (Index column = 0; column < n; ++column) {
        model::Field plus  = state.displacement;
        model::Field minus = state.displacement;
        plus (column / 6, column % 6) += h;
        minus(column / 6, column % 6) -= h;

        const StaticVector<n> numerical = (this->force(plus) - this->force(minus)) / (Precision(2) * h);
        const Precision       scale     = std::max(Precision(1), numerical.norm());
        EXPECT_LT((K.col(column) - numerical).norm() / scale, Precision(1e-5)) << "column " << column;
    }
}

TYPED_TEST(GebtTest, SlenderCantileverDoesNotLock) {
    constexpr Index n = TestFixture::num_dofs;

    // Straight beam with L / h = 200 and tip force in y
    const Precision L       = 200.0;
    const auto      profile = std::make_shared<Profile>("P", 1.0, 1.0 / 12.0, 1.0 / 12.0, 1.0 / 6.0);
    this->build(L, 0.0, profile);
    ASSERT_NE(this->element_, nullptr);

    // Reference state with zero displacement
    model::State state;
    state.displacement = model::Field("U0", model::FieldDomain::NODE, TestFixture::N, 6);

    Precision     storage[n * n] {};
    DynamicMatrix K = this->element_->evaluate(state, state, state, storage, nullptr, nullptr);

    // Clamp the first node
    DynamicVector load = DynamicVector::Zero(n - 6);
    load(n - 11)       = 1.0;
    const DynamicMatrix K_free = K.bottomRightCorner(n - 6, n - 6);
    const DynamicVector u      = K_free.partialPivLu().solve(load);

    // Linear interpolation carries the constant mean moment P L / 2 and gives
    // P L^3 / (4 EI); higher degrees reproduce the Timoshenko solution
    const Precision EI      = 1000.0 * profile->inertia_z_;
    const Precision GA      = 400.0  * profile->shear_area_y_;
    const Precision bending = TestFixture::N == 2 ? 4.0 : 3.0;
    const Precision exact   = L * L * L / (bending * EI) + L / GA;
    EXPECT_NEAR(u(n - 11) / exact, 1.0, 1e-6);
}
