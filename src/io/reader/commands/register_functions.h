/**
 * @file register_functions.h
 * @brief Declares unified FEMaster and Abaqus command registration functions.
 *
 * Command implementations are grouped into translation units by purpose.
 * This header declares the grammar used by the unified reader
 * and its command implementation files.
 *
 * Registration only constructs the DSL grammar. The parser owns semantic
 * execution order, while the registered callbacks translate parsed command
 * data into model and load-case state.
 *
 * @see Parser
 * @see io::dsl::Registry
 *
 * @author Finn Eggers
 * @date 29.08.2026
 */

#pragma once

namespace fem::io::dsl {
struct Registry;
}

namespace fem::model {
struct Model;
}

namespace fem::io::reader {
class Parser;
}

namespace fem::io::reader::commands {

// Native model and topology commands
void register_amplitude        (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_assembly         (fem::io::dsl::Registry& registry);
void register_boundary         (fem::io::dsl::Registry& registry,            Parser& parser);
void register_beam_section     (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_cload            (fem::io::dsl::Registry& registry,            Parser& parser);
void register_connector        (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_contact          (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_coupling         (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_conductivity     (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_density          (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_dload            (fem::io::dsl::Registry& registry,            Parser& parser);
void register_dsload           (fem::io::dsl::Registry& registry,            Parser& parser);
void register_elastic          (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_element          (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_expansion        (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_elset            (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_end_assembly     (fem::io::dsl::Registry& registry);
void register_end_instance     (fem::io::dsl::Registry& registry);
void register_end_part         (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_equation         (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_field            (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_heading          (fem::io::dsl::Registry& registry);
void register_hyperelastic     (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_inertialload     (fem::io::dsl::Registry& registry,            Parser& parser);
void register_initial_condition(fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_instance         (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_mass             (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_material         (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_mpc              (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_node             (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_imperfection     (fem::io::dsl::Registry& registry, fem::model::Model& model, Parser& parser);
void register_normal           (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_nset             (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_orientation      (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_overview         (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_part             (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_plastic          (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_pload            (fem::io::dsl::Registry& registry,            Parser& parser);
void register_point_mass       (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_profile          (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_rbm              (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_rotary_inertia   (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_sfset            (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_shell_section    (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_solid_section    (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_specific_heat    (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_spring           (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_support          (fem::io::dsl::Registry& registry,            Parser& parser);
void register_surface          (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_tie              (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_transform        (fem::io::dsl::Registry& registry,            Parser& parser);
void register_truss_section    (fem::io::dsl::Registry& registry, fem::model::Model& model);
void register_vload            (fem::io::dsl::Registry& registry,            Parser& parser);

// Direct thermal history commands update ModelData independently of named groups
void register_thermal_conditions(fem::io::dsl::Registry& registry, Parser& parser);

// Native load-case commands operating on parser-owned analysis state
void register_loadcase_begin            (fem::io::dsl::Registry& registry, Parser& parser);
void register_step                      (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_constraintmethod (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_constraintsummary(fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_damping          (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_frequency        (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_inertiarelief    (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_initialvelocity  (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_loads            (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_newmark          (fem::io::dsl::Registry& registry, Parser& parser);
void register_output                    (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_nonlinear        (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_numeigenvalues   (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_rebalance        (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_request_stgeom   (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_request_stiffness(fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_sigma            (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_solver           (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_supports         (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_thermals         (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_time             (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_topodensity      (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_topoexponent     (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_topoorient       (fem::io::dsl::Registry& registry, Parser& parser);
void register_loadcase_write_every      (fem::io::dsl::Registry& registry, Parser& parser);

} // namespace fem::io::reader::commands
