/**
 * @file linear_buckling.cpp
 * @brief Linear buckling analysis using affine null-space constraints (u = u_p + T q).
 *
 * Overview
 * --------
 * We enforce linear constraints C u = d by parameterizing all admissible
 * displacements as u = u_p + T q, where q are the master DOFs. This keeps the
 * reduced operators symmetric (for SPD K and feasible constraints) and avoids
 * a saddle-point KKT system with Lagrange multipliers.
 *
 * Pipeline (null-space path, no Lagrange blocks)
 * ----------------------------------------------
 *   (0) Assign sections/materials.
 *   (1) Build unconstrained DOF indexing (node x 6 -> active dof id or -1).
 *   (2) Build constraint equations (supports/ties/couplings -> C u = d).
 *   (3) Assemble global load matrix (node x 6) and active stiffness K (n x n).
 *   (4) Reduce loads to active RHS f (n x 1).
 *   (5) Build ConstraintTransformer -> T, u_p (affine map).
 *   (6) Pre-buckling static solve in reduced space:
 *         A = T^T K T,  b = T^T (f - K u_p),  solve A q = b,  u = u_p + T q.
 *   (7) Expand u to the nodal displacement field and assemble geometric
 *       stiffness directly from that prestress state.
 *   (8) Reduce geometric operator:  B = T^T K_g T  (A is already available).
 *   (9) Solve generalized EVP:  A * phi = lambda * (-B) * phi  for k modes
 *       (optionally with a shift).
 *  (10) Expand each reduced phi (q-space) -> full u-mode -> node x 6 matrix.
 *
 * Remarks
 * -------
 * - The eigval problem is homogeneous; any inhomogeneous constraints have been
 *   reflected in the pre-buckling preload via u_p.
 * - Geometric stiffness receives the nodal preload displacement directly. Each
 *   element evaluates the stress or stress resultants required by its own
 *   formulation locally; no global integration-point stress scratch field is
 *   constructed by the buckling load case.
 * - We estimate a shift sigma from a quadratic Ritz subspace of the reduced
 *   elastic and geometric operators unless the user supplies a shift.
 * - If you use direct solvers for A and the EVP, building explicit A/B is fine.
 *   For very large systems you could switch to operator mode (matrix-free),
 *   but that is not required here.
 *
 * @date    15.09.2025
 * @author  Finn
 */

#include "linear_buckling.h"
#include "../core/config.h"

#include "../constraints/transformer/constraint_transformer.h"
#include "../constraints/types/equation.h"
#include "../core/logging.h"
#include "../mattools/eigenvalue_estimates.h"
#include "../solve/eigval/solve_eigval.h"
#include "../io/writer/write_mtx.h"

#include <algorithm>
#include <cmath>
#include <iomanip>

namespace fem { namespace loadcase {

using fem::constraint::ConstraintTransformer;

/**
 * @struct BucklingMode
 * @brief Container for one buckling mode in reduced space with expanded output.
 *
 * Data members
 * ------------
 * - lambda  : buckling factor (eigenvalue of the generalized EVP).
 * - q_mode  : eigenvector in reduced coordinates (size = n_master).
 * - mode_mat: full displacement shape in node x DOF layout for writer output.
 */
struct BucklingMode {
    Precision     lambda;       // buckling factor (eigenvalue)
    DynamicVector q_mode;       // reduced coordinates (in q-space)
    model::Field  mode_mat;     // expanded (node x DOF) layout for writing

    BucklingMode(Precision lam, DynamicVector q) : lambda(lam), q_mode(std::move(q)) {}
};

/**
 * @brief Pretty-print a short table of buckling factors and settings.
 */
static void print_buckling_summary(const std::vector<BucklingMode>& modes,
                                   double sigma_used,
                                   Index k_requested) {
    logging::info(true, "");
    logging::info(true, "Buckling summary");
    logging::up();
    logging::info(true, "requested modes k : ", k_requested);
    logging::info(true, "shift sigma       : ", std::scientific, std::setprecision(3), sigma_used);
    logging::down();

    logging::info(true, std::setw(6), "Idx", std::setw(24), "Buckling factor lambda");
    for (Index i = 0; i < static_cast<Index>(modes.size()); ++i) {
        logging::info(true,
                      std::setw(6), i + 1,
                      std::setw(24), std::fixed, std::setprecision(9),
                      Precision(modes[i].lambda));
    }
}

/**
 * @brief Execute the linear buckling analysis.
 *
 * Implementation notes
 * --------------------
 * - All heavyweight steps are wrapped with Timer::measure for consistent
 *   performance diagnostics (same style as LinearStatic and LinearEigenfrequency).
 * - The ConstraintTransformer creation is wrapped for timing, and diagnostics
 *   (rank, homogeneity, feasibility) are printed.
 *
 * Constraint construction reads current direct SUPPORT history and explicitly
 * collector-activated conditions from ModelData. The analysis owns eigenvalue and solver
 * settings only; condition definitions and collector identifiers are not retained.
 * The static preload likewise uses current structural load history before
 * stress recovery and geometric-stiffness assembly for the eigenproblem.
 */
void LinearBuckling::run() {
    logging::error(constraint_method != ConstraintTransformer::Method::Lagrange,
        "LinearBuckling: only NULLSPACE and ELIMINATION constraints are supported");

    if (global_config.datacheck_only) {
        return;
    }

    // Apply step-specific defaults only when no output variables were requested
    if (output.empty()) {
        using io::writer::OutputField;
        output.request({
            {OutputField::BUCKLING_MODE, model::FieldDomain::NODE}
        });
    }

    // Banner
    logging::info(true, "");
    logging::info(true, "===============================================================================================");
    logging::info(true, "LINEAR BUCKLING ANALYSIS");
    logging::info(true, "===============================================================================================");
    logging::info(true, "");

    // (0) Sections/materials
    model->assign_sections();
    model->step_begin();

    // (1) Unconstrained DOF index (node x 6 -> active dof id or -1)
    auto system_dofs = Timer::measure(
        [&]() { return model->build_structural_dofs(); },
        "numbering structural degrees of freedom"
    );

    // (2) Build constraint equations from supports/ties/couplings
    auto equations = Timer::measure(
        [&]() {
            auto groups = this->model->collect_constraints(system_dofs, target_conditions);
            report_constraint_groups(groups);
            return groups.flatten();
        },
        "building constraints"
    );

    // (3) Global load matrix (node x 6) -> keep for reporting if you like
    auto global_load_mat = Timer::measure(
        [&]() { return build_step_load_matrix(Precision(1), Precision(1), model::SystemDofs{}, nullptr); },
        "building global load matrix"
    );

    // (4) Active stiffness K (n x n)
    auto K = Timer::measure(
        [&]() { return model->build_stiffness_matrix(system_dofs); },
        "constructing stiffness matrix K"
    );

    // (5) Evaluate the preload force anchor f_int(u0,T) at zero displacement.
    // The linear stiffness remains the base operator K(u0,T0).
    model::Field reference_displacement = model->_data->create_field_("REFERENCE_DISPLACEMENT", model::FieldDomain::NODE, 6, false);
    reference_displacement.set_zero();

    model::Field reference_internal = model->_data->create_field_("REFERENCE_INTERNAL_FORCES", model::FieldDomain::ELEMENT_NODAL, 6, false);

    Timer::measure(
        [&]() {
            model->build_internal_force(
                reference_internal,
                reference_displacement,
                model->_data->temperature.get(),
                nullptr,
                nullptr,
                false);
        },
        "constructing reference internal preload force"
    );

    auto f_external = Timer::measure(
        [&]() { return system_dofs.reduce(global_load_mat); },
        "reducing external preload -> active vector"
    );

    auto f_reference = Timer::measure(
        [&]() { return system_dofs.reduce(reference_internal.nodal_sum(*model->_data)); },
        "reducing reference internal preload -> active vector"
    );

    auto f = f_external - f_reference;

    // (6) Assemble constraints and build the null-space transformation
    auto CT = Timer::measure(
        [&]() {
            ConstraintTransformer::Options copt;
            copt.method = constraint_method;
            return std::make_unique<ConstraintTransformer>(
                equations,
                system_dofs,          // system DOF map
                K.rows(),             // n (active DOFs)
                copt
            );
        },
        "building constraint transformer"
    );

    // Diagnostics for the constraint transformer
    logging::info(true, "");
    logging::info(true, "Constraint summary");
    logging::up();
    logging::info(true, "m (rows of C)     : ", CT->report().equations);
    logging::info(true, "n (cols of C)     : ", CT->report().dofs);
    logging::info(true, "rank(C)           : ", CT->rank());
    logging::info(true, "method            : ", CT->method_name());
    logging::info(true, "solver unknowns   : ", CT->unknowns());
    logging::info(true, "homogeneous       : ", CT->homogeneous() ? "true" : "false");
    logging::info(true, "feasible          : ", CT->feasible() ? "true" : "false");
    if (!CT->feasible()) {
        logging::info(true, "residual ||C u - d|| : ", CT->report().residual_norm);
    }
    logging::down();

    // (7) Pre-buckling static solve in reduced space
    //     We form A and b explicitly (direct-solver friendly), then solve for q_pre.
    auto A = Timer::measure(
        [&]() { return CT->assemble_system_matrix(K); },
        "assembling A = T^T K T (preload)"
    );
    auto b = Timer::measure(
        [&]() { return CT->assemble_system_rhs(K, f); },
        "assembling b = T^T (f - K u_p) (preload)"
    );

    auto q_pre = Timer::measure(
        [&]() { return solve(device, method, A, b); },
        "solving reduced preload A q = b"
    );
    auto u_pre = Timer::measure(
        [&]() { return CT->recover_displacement(q_pre); },
        "recovering full preload displacement u"
    );

    CT->post_check_static(K, f, q_pre);

    // (8) Expand the preload displacement once. Geometric stiffness is then
    // evaluated element-locally from this state, so the buckling solver never
    // constructs an intermediate global integration-point stress field.
    auto U_mat = Timer::measure(
        [&]() { return system_dofs.expand(u_pre); },
        "expanding preload displacement to node x DOF"
    );

    auto Kg = Timer::measure(
        [&]() {
            return model->build_geom_stiffness_matrix(
                system_dofs,
                U_mat,
                model->_data->temperature.get(),
                nullptr,
                nullptr);
        },
        "assembling geometric stiffness K_g from preload displacement"
    );

    // (9) Reduced buckling operator B = T^T K_g T
    auto B = Timer::measure(
        [&]() { return CT->reduce_secondary_matrix(Kg); },
        "assembling B = T^T K_g T"
    );

    // Without any geometric stiffness the problem A phi = lambda B phi has no
    // finite eigenvalue: the preload does not reduce the stiffness in any direction
    const bool geometric_stiffness_vanishes = B.nonZeros() == 0 || B.coeffs().cwiseAbs().maxCoeff() == Precision(0);
    logging::error(!geometric_stiffness_vanishes,
        "Buckling: geometric stiffness vanishes exactly; no finite buckling factor exists. "
        "Check that the preload produces stresses in the constrained model");

    // Use the generalized EVP convention A phi = lambda Bneg phi for both
    // the quadratic Ritz estimate and the subsequent buckling solve.
    SparseMatrix Bneg = (-1.0) * B;

    if (std::abs(this->sigma) > 1e-24) {
        logging::info(true, "");
        logging::info(true, "User-provided shift sigma = ",
                      std::scientific, std::setprecision(4), this->sigma);
    } else {
        // Bneg can be indefinite. The Ritz estimator uses elastic energy as
        // its positive metric and selects the smallest positive load factor.
        CT->initialize_dof_locations(system_dofs);
        const Precision lambda_est_raw = Timer::measure(
            [&]() { return mattools::estimate_eigenvalue_ritz(
                A, Bneg, *model->_data->positions, *CT); },
            "estimating initial raw lambda (quadratic Ritz)"
        );
        logging::info(true, "Raw quadratic Ritz estimate = ",
            std::scientific, std::setprecision(6), lambda_est_raw);

        // Preserve the established small positive buckling shift and its
        // fallback when the trial space contains no positive load factor.
        if (std::isfinite(lambda_est_raw) && lambda_est_raw > 0.0) {
            this->sigma = lambda_est_raw / 1e6;
        } else {
            this->sigma = 1e-12;
            logging::info(true, "Raw estimate invalid; using fallback sigma = ",
                          std::scientific, std::setprecision(6), this->sigma);
        }

        if (!std::isfinite(this->sigma) || this->sigma <= 0.0)
            this->sigma = 1e-12;

        logging::info(true, "Using generated sigma = ",
                      std::scientific, std::setprecision(6), this->sigma);
    }


    // (10) Solve generalized EVP in reduced space: A * phi = lambda * (-B) * phi
    // Many libraries expect the "K x = lambda M x" form; we pass (-B) as the "mass" side.

    const Index k_req = std::max<Index>(1, std::min<Index>(num_eigenvalues, std::max<Index>(1, A.rows())));
    solver::EigvalOpts eigopt;
    eigopt.mode  = solver::EigvalMode::Buckling;     // your solver's mode for buckling EVP
    eigopt.sigma = sigma;                           // shift to guide convergence
    eigopt.sort  = solver::EigvalOpts::Sort::LargestMagn; // consistent with the eigvals(...) contract

    auto eig_pairs = Timer::measure(
        [&]() { return solver::eigvals(device, A, Bneg, k_req, eigopt); },
        "solving reduced generalized EVP for buckling"
    );

    // Package modes and expand to node x DOF for writing
    std::vector<BucklingMode> modes;
    modes.reserve(eig_pairs.size());
    for (const auto& p : eig_pairs) modes.emplace_back(Precision(p.value), p.vector);

    // Sort ascending by buckling factor (smallest first is conventional)
    std::sort(modes.begin(), modes.end(),
        [](const BucklingMode& a, const BucklingMode& b) { return a.lambda < b.lambda; });

    for (auto& m : modes) {
        // Reduced -> full vector with constraints
        DynamicVector u_mode = CT->recover_displacement(m.q_mode);
        // Full -> node x DOF
        auto mode_field = system_dofs.expand(u_mode);
        m.mode_mat      = mode_field;
    }

    // Summary
    print_buckling_summary(modes, eigopt.sigma, k_req);

    // (11) Publish requested results. The eigensolver provides only the
    // displacement-like eigenvector; BUCKLING_MODE is resolved as an alias.
    using io::writer::OutputField;

    writer->add_loadcase(id, io::writer::WriterStepType::Buckling);
    const Index num_modes = static_cast<Index>(modes.size());

    model::Field lambdas{"BUCKLING_FACTORS", model::FieldDomain::UNKNOWN, num_modes, 1};
    for (Index i = 0; i < num_modes; ++i) {
        auto& mode = modes[i];
        lambdas(i) = mode.lambda;

        output.begin_frame(mode.lambda, "_" + std::to_string(i + 1));
        output.provide(OutputField::DISPLACEMENT,        mode.mode_mat);
        output.write_frame(*writer, model->_data.get());
    }

    writer->write_field(lambdas, "BUCKLING_FACTORS");

    // After (4) K assembled
    if (!stiffness_file.empty()) {
        io::writer::write_mtx(stiffness_file + "_K.mtx", K, 0, 17);
        io::writer::write_mtx(stiffness_file + "_A.mtx", A, 0, 17);
    }

    // After (9) B assembled
    if (!geom_file.empty()) {
        io::writer::write_mtx(geom_file + "_Kg.mtx", Kg, 0, 17);
        io::writer::write_mtx(geom_file + "_B.mtx", B  , 0, 17);
    }
    logging::info(true, "Buckling analysis completed.");
    model->step_end();
}
}} // namespace fem::loadcase
