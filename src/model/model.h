/**
 * @file model.h
 * @brief Declares the high-level FEM model interface.
 *
 * `ModelData` is the single owner of semantic definitions, part/instance
 * topology and dense solver storage. `Model` provides behavior around that data:
 * construction, the one-way part/instance compile pass, assembly and result
 * recovery. No parallel part, instance or compiled-state mirror is kept here.
 *
 * The `compiled` flag has one deliberately narrow meaning: the semantic
 * `Part`/`Instance` graph has already been flattened into the dense assembly and
 * may no longer change. Shared definition objects such as materials, profiles,
 * coordinate systems and compiled section assignments are not inherently frozen
 * by that transition and may be registered afterwards when their own
 * dependencies permit it.
 *
 * Constraint objects are intentionally not constructed or dispatched by Model.
 * Parsers and direct C++ callers create the concrete constraint type themselves
 * and append it to the corresponding collection in `ModelData`. This keeps the
 * model interface focused on model behavior rather than input-format factories.
 *
 * @see ModelData
 * @see Part
 * @see Instance
 * @author Finn Eggers
 * @date 25.08.2026
 */

#pragma once

#include "../bc/amplitude.h"
#include "../bc/condition.h"
#include "../bc/structural/support.h"
#include "../constraints/constraint_groups.h"
#include "../core/types_cls.h"
#include "../cos/coordinate_system.h"
#include "element/element.h"
#include "element/element_structural.h"
#include "geometry/surface/surface.h"
#include "instance.h"
#include "model_data.h"
#include "../bc/condition_state.h"
#include "part.h"
#include "system_dofs.h"

#include <ostream>
#include <utility>

namespace fem::model {

/**
 * @brief Behavioral interface around semantic and compiled FEM model data.
 *
 * Before `compile()`, topology construction operates on the active Part stored
 * in `_data->parts`. The compile pass creates dense assembly nodes, elements,
 * surfaces and lines for every Instance and fills each instance-local-to-global
 * id map. Recompilation is intentionally unsupported because any later
 * assembly-level set, field, load or constraint may already reference those
 * dense identifiers.
 *
 * After compilation the same interface coordinates section assignment,
 * analysis-step element state, material history initialization, global operator
 * assembly and result recovery. Persistent data always remains owned by
 * `ModelData`; `Model` only implements the operations and invariants governing
 * that data.
 *
 * A model is intentionally non-copyable because copied semantic and compiled
 * identifiers could diverge. Move construction transfers the single shared data
 * root without duplicating any finite-element object.
 */
struct Model {
    // Root-level unqualified topology is stored as an implicit Part and embedded
    // through an identity Instance. This lets all semantic entity references use
    // one consistent namespace rule without a separate Assembly object.
    static constexpr const char* DEFAULT_PART_NAME     = "__DEFAULT_PART__";
    static constexpr const char* DEFAULT_INSTANCE_NAME = "__DEFAULT_INSTANCE__";

    // Single source of truth for semantic definitions, reusable topology and
    // compiled solver-facing storage. All Model operations act directly on this
    // shared root; no mirrored compile state or secondary entity container is
    // maintained by the behavioral interface.
    ModelDataPtr _data;

    // Construction and ownership. The default constructor creates the implicit
    // root Part and identity Instance used for unqualified input entities.
    // Copying is forbidden, while move construction transfers the data root and
    // every object reachable from it.
    Model();
    Model(const Model&)            = delete;
    Model& operator=(const Model&) = delete;
    Model(Model&&) noexcept        = default;

    // Semantic topology ownership. Parts contain reusable local geometry and
    // regions; instances embed those definitions through rigid placements.
    // Both operations are valid only before the one-way compilation boundary.
    void add_part(const std::string& name);
    void add_instance(const std::string& name,
                      const std::string& part,
                      Vec3 translation = Vec3::Zero(),
                      Mat3 rotation = Mat3::Identity());

    // One-way semantic-to-assembly transition. Compilation creates deterministic
    // dense identifiers, transforms nodal geometry and section orientations,
    // rewires copied element/surface/line connectivity, materializes inherited
    // regions and initializes element-nodal, integration-point and material-point
    // enumeration. The operation may be called exactly once.
    void compile();

    // Resolution of semantic local identifiers after compilation. The typed
    // overloads address a specified Instance map. String overloads accept
    // either `ID` or `INSTANCE.ID` and use the implicit identity Instance for
    // unqualified references.
    Index compiled_node_id   (Index id, const std::string& instance = DEFAULT_INSTANCE_NAME) const;
    Index compiled_element_id(Index id, const std::string& instance = DEFAULT_INSTANCE_NAME) const;
    Index compiled_surface_id(Index id, const std::string& instance = DEFAULT_INSTANCE_NAME) const;
    Index compiled_line_id   (Index id, const std::string& instance = DEFAULT_INSTANCE_NAME) const;

    Index compiled_node_id   (const std::string& reference) const;
    Index compiled_element_id(const std::string& reference) const;
    Index compiled_surface_id(const std::string& reference) const;
    Index compiled_line_id   (const std::string& reference) const;

    // Node reference on the current side of the compile boundary. Before
    // compile() it is a plain local id of the active Part, afterwards it is
    // resolved like compiled_node_id(reference).
    Index resolve_node_id(const std::string& reference) const;

    // Resolution of named compiled regions or scalar entity references.
    // Named node, element and surface sets are returned directly, while scalar references
    // are mapped through the corresponding compiled assembly identifier and wrapped
    // in a private single-entity region. References may be given as unqualified IDs
    // or as instance-qualified `INSTANCE.ID` expressions.
    NodeRegion::Ptr    resolve_node_region   (const std::string& reference) const;
    ElementRegion::Ptr resolve_element_region(const std::string& reference) const;
    SurfaceRegion::Ptr resolve_surface_region(const std::string& reference) const;

    // Named-region population in explicit semantic identifier spaces. Part
    // operations use the active Part and retain sparse local identifiers;
    // assembly operations use compiled regions and map scalar `ID` or
    // `INSTANCE.ID` references into dense identifiers.
    void add_nodes_to_part_set         (const std::string& set, const std::string& source);
    void add_nodes_to_assembly_set     (const std::string& set, const std::string& source);
    void add_elements_to_part_set      (const std::string& set, const std::string& source);
    void add_elements_to_assembly_set  (const std::string& set, const std::string& source);
    void add_surfaces_to_part_set      (const std::string& set, const std::string& source);
    void add_surfaces_to_assembly_set  (const std::string& set, const std::string& source);

    // Part-local topology construction in the currently active semantic Part.
    // Nodes and element connectivity retain their input identifiers, while
    // boundary extraction creates a local surface or line from an element side.
    // These operations are pre-compile because later changes would invalidate
    // dense assembly identifiers and inherited regions.
    inline void set_node(Index id, Precision x, Precision y, Precision z = 0);
    template<typename T, typename... Args>
    inline void set_element(Index id, Args&&... args);
    inline void set_surface(Index id, Index element_id, Index surface_id);
    inline void set_surface(const std::string& elset, Index surface_id);

    // Shared definitions and section assignments. Materials, profiles and
    // coordinate systems are independent of identifier flattening and may be
    // registered on either side of compile(). A pre-compile section belongs to
    // the active Part and is copied per Instance; a post-compile section must
    // already reference a compiled element region and is assigned immediately.
    void add_coordinate_system(cos::CoordinateSystem::Ptr coordinate_system);
    void add_material(material::Material::Ptr material);
    void add_profile(Profile::Ptr profile);
    void add_section(Section::Ptr section);

    // Register a named, reusable time-history definition.
    void add_amplitude(bc::Amplitude::Ptr amplitude);

    // Total nodal displacement relative to the reference geometry.
    Field get_displacement() const;
    void  set_displacement(const Field& displacement);
    void  reset_displacement();

    // Compiled element preparation and analysis lifecycle. Section assignment
    // binds compiled elements to their section definitions, and shell-normal
    // construction prepares element-nodal reference geometry. step_begin() and
    // step_end() manage analysis-local element caches independently of the
    // persistent topology created by compile().
    void step_begin();
    void step_end();
    void build_shell_element_normals(Precision equalize_angle_degrees = Precision(20));

    // Material-point history allocation and initialization. The maximum width is
    // derived from the elastic laws assigned to compiled elements; initialization
    // then prepares every enumerated material point in a compatible field.
    [[nodiscard]] Index maximum_material_state_size() const;
    void initialize_material_state(Field& state) const;

    // Global system construction. These operations enumerate active DOFs,
    // collect prescribed loads and constraints, and assemble structural tangent,
    // geometric, mass and internal-force contributions in global coordinates.
    // Optional stiffness-scaling fields act per element.
    SystemDofs build_structural_dofs();
    SystemDofs build_thermal_dofs();
    SparseMatrix build_thermal_conductivity_matrix(
        const SystemDofs& system_dof_ids);

    // Thermal passes read explicitly provided target conditions and retain
    // only the operator or right-hand side contribution required by the caller.
    Field build_thermal_load_matrix(const bc::ConditionState& target, Precision time = 0, Precision step_progress = Precision(1));
    SparseMatrix build_thermal_boundary_matrix(const SystemDofs& system_dof_ids, const bc::ConditionState& target, Precision time = 0);
    constraint::Equations collect_thermal_constraints(const bc::ConditionState& target);

    // Structural loads shared by both states remain constant; removed loads
    // ramp down and newly activated loads follow their amplitude or a linear
    // ramp. Supports are assembled from the target state only. A non-null
    // load_tangent receives the analytic follower-load derivative df/du in the
    // equation numbering of system_dof_ids, including coupling redistribution.
    Field build_load_matrix(const bc::ConditionState& initial,
                            const bc::ConditionState& target,
                            Precision                 time,
                            Precision                 step_progress,
                            const SystemDofs&         system_dof_ids,
                            TripletList*              load_tangent);
    constraint::ConstraintGroups collect_constraints(SystemDofs& system_dof_ids,
                                                    const bc::ConditionState& target);
    std::vector<std::pair<bc::Amplitude::Ptr, Field>> build_load_basis(const bc::ConditionState& target);

    // Element operators use active numbering and optional element scaling.
    // Internal forces are ELEMENT_NODAL and reduced by the caller with
    // Field::nodal_sum(); contact forces and tangents are assembled separately.
    SparseMatrix build_stiffness_matrix(
        SystemDofs& indices,
        const Field* base_temperature = nullptr,
        const Field* stiffness_scalar = nullptr);
    SparseMatrix build_tangent_stiffness_matrix(
        SystemDofs& indices,
        Field& element_forces,
        const Field& target_displacement,
        const Field* target_temperature,
        const Field& base_displacement,
        const Field* base_temperature,
        const Field* stiffness_scalar = nullptr,
        bool update_state = true,
        const SparseMatrix* pattern = nullptr);
    SparseMatrix build_geom_stiffness_matrix(
        SystemDofs& indices,
        const Field& target_displacement,
        const Field* target_temperature,
        const Field* base_displacement = nullptr,
        const Field* base_temperature = nullptr,
        const Field* stiffness_scalar = nullptr);
    void build_internal_force(
        Field& element_forces,
        const Field& target_displacement,
        const Field* target_temperature,
        const Field* base_displacement = nullptr,
        const Field* base_temperature = nullptr,
        bool update_state = true);
    void build_contact_force(
        SystemDofs& indices,
        NodeData& nodal_forces,
        SparseMatrix* tangent = nullptr);
    SparseMatrix build_lumped_mass_matrix(SystemDofs& indices);

    // Result recovery from compiled structural and thermal elements. Structural
    // stresses, shell faces, section forces, shell thickness, PEEQ and heat flux are recovered element-nodally;
    // nodal averaging is performed only when requested by output. Target
    // and base fields use the same state convention as evaluate().
    std::tuple<Field, Field> compute_stress(
        Field&       target_displacement,
        const Field* target_temperature = nullptr,
        const Field* base_displacement = nullptr,
        const Field* base_temperature = nullptr,
        FieldDomain  domain = FieldDomain::ELEMENT_NODAL);
    std::tuple<Field, Field> compute_stress_top_bot(
        Field&       target_displacement,
        const Field* target_temperature,
        const Field* base_displacement = nullptr,
        const Field* base_temperature = nullptr,
        FieldDomain  domain = FieldDomain::ELEMENT_NODAL);
    Field compute_compliance(Field& displacement);
    Field compute_compliance_angle_derivative(Field& displacement);
    Field compute_volumes();
    Field compute_peeq_element_nodal();
    Field compute_peeq_nodal();
    Field compute_thickness(
        const Field& displacement,
        const Field* temperature = nullptr,
        FieldDomain  domain = FieldDomain::ELEMENT_NODAL);
    std::tuple<Field, Field> compute_section_forces(
        Field&       target_displacement,
        const Field* target_temperature = nullptr,
        const Field* base_displacement = nullptr,
        const Field* base_temperature = nullptr);
    Field compute_shear_flow(Field& displacement);
    Field compute_heat_flux(const Field& temperature);

    // Human-readable diagnostics. The overview reports semantic topology,
    // compiled assembly data and associated definitions through the hierarchical
    // logger. The stream operator writes a compact, side-effect-free summary only
    // to the supplied stream.
    void print_overview() const;
    friend std::ostream& operator<<(std::ostream& ostream, const Model& model);

private:
    void assign_sections();
};

#include "model.ipp"

} // namespace fem::model
