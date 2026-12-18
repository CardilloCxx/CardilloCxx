#include "physics_pipeline.hpp"

#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>

#include "../../collision/collision_coal.hpp"

#include "../../io/csv_writer.hpp"
#include "../../io/vtk_writer.hpp"
#include "../../misc/progress/ProgressBar.hpp"
#include "../assembly/dynamics_assembler.hpp"
#include "../integration/moreau.hpp"
#include "../solver/condensed_solver.hpp"
#include "../solver/naive_schur_solver.hpp"
#include "../solver/projected_gauss_seidel.hpp"
#include "../solver/projected_jacobi.hpp"
#include "../solver/schur_gauss_seidel.hpp"
#ifdef CARDILLO_HAVE_FFCLIB
#include "../../io/ffclib/ffclib_exporter.hpp"
#endif
#ifdef CARDILLO_HAVE_CLARABEL
#include "../solver/conic/clarabel/clarabel_solver.hpp"
#endif
#ifdef CARDILLO_HAVE_CONICXX
#include "../solver/conic/conicxx/conicxx_solver.hpp"
#endif
#ifdef CARDILLO_HAVE_QOCO
#include "../solver/conic/qoco/qoco_solver.hpp"
#endif
#ifdef CARDILLO_HAVE_SCS
#include "../solver/conic/scs/scs_solver.hpp"
#endif
#ifdef CARDILLO_HAVE_MOSEK
#include "../solver/conic/mosek/mosek_solver.hpp"
#endif

namespace cardillo {
namespace physics {
namespace pipeline {

PhysicsPipeline::~PhysicsPipeline() = default;

PhysicsPipeline::PhysicsPipeline(World& world, config::Config& cfg, collision::CollisionCoal* collision_mgr, misc::TimingManager* timings)
    : m_world(world), m_cfg(cfg), m_collision_mgr(collision_mgr), m_timings(timings) {
    // Use engine-owned collision manager (passed-in)
    // Create owned components
    m_dyn = std::make_unique<physics::DynamicsAssembler>(m_world, m_collision_mgr, m_timings, m_cfg);

    // Choose solver based on config
    using namespace solver;
    switch (cfg.solver) {
        case config::SolverType::ProjectedJacobi:
            m_solver = std::make_unique<ProjectedJacobiSolver>(*m_dyn, m_cfg);
            break;
        case config::SolverType::Condensed:
            std::cerr << "Warning: solver.type = condensed is superseded by solver.type = schur_gauss_seidel (the default), which eliminates "
                         "the bilateral rows exactly once per step and needs no linear solve per sweep."
                      << std::endl;
            m_solver = std::make_unique<CondensedSolver>(*m_dyn, m_cfg);
            break;
        case config::SolverType::ProjectedGaussSeidel:
            m_solver = std::make_unique<ProjectedGaussSeidelSolver>(*m_dyn, m_cfg);
            break;
        case config::SolverType::NaiveSchur:
            m_solver = std::make_unique<NaiveSchurSolver>(*m_dyn, m_cfg);
            break;
        case config::SolverType::SchurGaussSeidel:
            m_solver = std::make_unique<SchurGaussSeidelSolver>(*m_dyn, m_cfg);
            break;
        case config::SolverType::Clarabel:
#ifdef CARDILLO_HAVE_CLARABEL
            m_solver = std::make_unique<ClarabelSolver>(*m_dyn, m_cfg);
            break;
#else
            throw std::runtime_error("solver.type = clarabel, but CardilloCxx was built without it (configure with -DCARDILLO_WITH_CLARABEL=ON)");
#endif
        case config::SolverType::Qoco:
#ifdef CARDILLO_HAVE_QOCO
            m_solver = std::make_unique<QocoSolver>(*m_dyn, m_cfg);
            break;
#else
            throw std::runtime_error("solver.type = qoco, but CardilloCxx was built without it (configure with -DCARDILLO_WITH_QOCO=ON)");
#endif
        case config::SolverType::Conicxx:
#ifdef CARDILLO_HAVE_CONICXX
            m_solver = std::make_unique<ConicxxSolver>(*m_dyn, m_cfg);
            break;
#else
            throw std::runtime_error("solver.type = conicxx, but CardilloCxx was built without it (configure with -DCARDILLO_WITH_CONICXX=ON)");
#endif
        case config::SolverType::Scs:
#ifdef CARDILLO_HAVE_SCS
            m_solver = std::make_unique<ScsSolver>(*m_dyn, m_cfg);
            break;
#else
            throw std::runtime_error("solver.type = scs, but CardilloCxx was built without it (configure with -DCARDILLO_WITH_SCS=ON)");
#endif
        case config::SolverType::Mosek:
#ifdef CARDILLO_HAVE_MOSEK
            m_solver = std::make_unique<MosekSolver>(*m_dyn, m_cfg);
            break;
#else
            throw std::runtime_error("solver.type = mosek, but CardilloCxx was built without it (configure with -DCARDILLO_WITH_MOSEK=ON)");
#endif
    }

    // Choose integrator based on config
    using namespace integration;
    if (cfg.integrator == config::IntegratorType::Moreau) {
        m_integrator = std::make_unique<MoreauIntegrator>(m_world, *m_solver, *m_dyn, *m_timings, m_cfg);
    } else {
        std::cerr << "Warning: Unrecognized integrator type in config; defaulting to Moreau." << std::endl;
        m_integrator = std::make_unique<MoreauIntegrator>(m_world, *m_solver, *m_dyn, *m_timings, m_cfg);
    }

    if (cfg.ffclibEnabled()) {
#ifdef CARDILLO_HAVE_FFCLIB
        m_ffclib_exporter = std::make_unique<io::ffclib_export::Exporter>(m_cfg);
        m_integrator->setStepObserver(m_ffclib_exporter.get());
#else
        throw std::runtime_error("ffclib.* export keys are set, but CardilloCxx was built without the ffclib export (configure with -DCARDILLO_WITH_FFCLIB=ON)");
#endif
    }

    // Create VTK writer if output is enabled
    if (cfg.output_interval_steps > 0) {
        m_vtk_writer = std::make_unique<io::VtkWriter>(cfg);
    }

    // Create tracked CSV writer object but do not open file yet; CsvWriter will open lazily on
    // first write
    m_tracked_writer = std::make_unique<io::CsvWriter>(m_cfg);

    // Progress bar if sim parameters are available; solver.verbosity >= 1 prints one line per step instead
    if (cfg.sim_dt > 0 && cfg.sim_T > 0) {
        m_total_steps = static_cast<int>(std::ceil(cfg.sim_T / cfg.sim_dt));
        if (m_total_steps > 0 && cfg.solver_verbosity == 0) {
            m_pbar = std::make_unique<misc::ProgressBar>(static_cast<std::size_t>(m_total_steps), std::cout);
            m_pbar->set_description("Simulating");
        }
    }
}

/**
 * @brief Advances the simulation by one time step of size dt. This method is responsible for:
 * 1. Refreshing the dynamics assembler state
 * 2. Running the integrator to advance the simulation state
 * 3. Writing output (VTK, tracked CSV) if enabled
 * 4. Updating the progress bar if enabled
 * 5. Tracking the current simulation time and step, and setting the finished flag when done
 * @param dt The time step size to advance the simulation by
 * @note This method may be called multiple times in a loop to advance the simulation through time
 */
void PhysicsPipeline::step(real_t dt) {
    if (m_finished) return;

    if (m_current_step == 0 && m_vtk_writer) {
        m_vtk_writer->maybeWrite(m_current_step, m_current_time, m_world, m_collision_mgr, m_timings, m_dyn.get());
    }

    // Run integrator (it refreshes the assembler state itself at the start of its step)
    if (m_integrator) m_integrator->step(dt);

    // Advance internal time/step
    ++m_current_step;
    m_current_time += dt;

    // Output VTK if present
    if (m_vtk_writer) {
        m_vtk_writer->maybeWrite(m_current_step, m_current_time, m_world, m_collision_mgr, m_timings, m_dyn.get());
    }

    // Write tracked state to CSV
    if (m_tracked_writer) {
        m_tracked_writer->writeTrackedState(m_current_time, m_world.ecs());
    }

    if (m_cfg.solver_verbosity >= 1) printStep();

    // Update progress bar if present
    if (m_pbar) {
        int iters = m_solver->lastIterations();
        if (iters >= 0) m_pbar->set_postfix("iters=" + std::to_string(iters) + "        ");
        m_pbar->update(1);
    }

    if (m_total_steps > 0 && m_current_step >= m_total_steps) {
        m_finished = true;
        if (m_pbar) m_pbar->close();
    }
}

// One line per step (solver.verbosity >= 1): iterations, solve time and the final check.
void PhysicsPipeline::printStep() const {
    std::ostringstream line;
    line << std::setprecision(3) << "step " << m_current_step;
    if (m_total_steps > 0) line << "/" << m_total_steps;
    line << " (t = " << m_current_time << " s): " << m_solver->lastIterations() << " iterations, solve " << std::fixed << std::setprecision(1) << 1e3 * m_integrator->lastSolveSeconds()
         << std::defaultfloat << std::setprecision(3) << " ms";
    if (const auto& residual = m_integrator->lastResidual()) {
        line << ", natural map " << residual->contact << " m/s";
        if (m_solver->contactLaw() == solver::ContactLaw::Convexified) line << " (Coulomb " << residual->coulomb << ")";
        line << ", bilateral " << residual->bilateral;
    }
    std::cout << line.str() << std::endl;
}

}  // namespace pipeline
}  // namespace physics
}  // namespace cardillo
