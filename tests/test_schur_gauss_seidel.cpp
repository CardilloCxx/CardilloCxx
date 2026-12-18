// Schur Gauss-Seidel solver (solver.type = schur_gauss_seidel, solver/schur_gauss_seidel.hpp).
//  T3  NaiveSchur oracle: on the one-step problems of a damped rod hanging from a perfect joint and swinging onto a
//      sphere, both solvers run the same local steps on the same exact Schur complement, so after k sweeps without
//      Nesterov (both stop on the sweep limit) their contact percussions and velocities agree up to the round-off of
//      the different factorizations (LU of S against L D L^T of K).
//  T4  Condensed oracle without bilateral rows (K = M, L = I): three spheres on the ground pushed together; the
//      iterates equal those of the condensed solver (sequential Gauss-Seidel, Nesterov off).
//  T5  As test_condensed_true_schur: without contacts the rod's trajectory equals that of projected Jacobi; with
//      contacts and a loose contact tolerance the returned velocities satisfy the bilateral rows exactly for the final
//      percussions.
//  T8  Invalid configurations throw: solver.criterion = velocity_rms, implicit gyroscopy, schur.sweep_mode = colored,
//      redundant perfect constraints (zero pivot of K).
//  T9  A contact between two bodies joined by a perfect fixed joint is blocked: skipped with zero percussion, warned
//      once, no exception.

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <cardillo/misc/spline.hpp>
#include <cardillo/physics/api/physics_engine.hpp>
#include <cardillo/physics/assembly/dynamics_assembler.hpp>
#include <cardillo/physics/integration/integration_base.hpp>
#include <cardillo/physics/solver/condensed_solver.hpp>
#include <cardillo/physics/solver/naive_schur_solver.hpp>
#include <cardillo/physics/solver/schur_gauss_seidel.hpp>

using namespace cardillo;

namespace {

int failures = 0;
void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cerr << "FAILED: " << what << std::endl;
    }
}

real_t relativeDifference(const VectorXr& a, const VectorXr& reference) {
    if (a.size() != reference.size()) return INFINITY;
    const real_t scale = reference.norm();
    return (a - reference).norm() / (scale > 0 ? scale : (real_t)1);
}

// Calls `onStep` after the solve of every step, while the assembler holds the step's problem.
struct AfterSolve : integration::StepObserver {
    std::function<void(physics::DynamicsAssembler&, real_t, real_t)> onStep;
    void beforeSolve(const physics::DynamicsAssembler&) override {}
    void afterSolve(physics::DynamicsAssembler& dyn, const VectorXr&, real_t dt, real_t theta, const solver::SolverBase&, const std::optional<solver::StepResidual>&, real_t) override {
        onStep(dyn, dt, theta);
    }
};

// Contact percussions and velocities of `solver` on the problem held by `dyn`, starting from the percussions stored
// there; the assembler's percussions are restored afterwards, so that several solvers see the same problem.
struct Iterate {
    VectorXr pi, u;
};
Iterate runSolver(solver::SolverBase& s, physics::DynamicsAssembler& dyn, real_t dt, real_t theta) {
    const VectorXr pi0 = dyn.contactPercussions(), lg = dyn.Lambda_g(), lgamma = dyn.Lambda_gamma();
    Iterate it;
    it.u = s.solve(dt, theta);
    it.pi = dyn.contactPercussions();
    dyn.setContactPercussions(pi0);
    dyn.setLambda_g(lg);
    dyn.setLambda_gamma(lgamma);
    return it;
}

// Settings of the oracle comparisons: k sweeps without Nesterov, a tolerance no sweep reaches.
config::Config oracleConfig(config::Config cfg, int sweeps) {
    cfg.solver_criterion = config::TerminationCriterion::NaturalMap;
    cfg.pj_nesterov = false;
    cfg.pj_warmstart = true;
    cfg.pj_tol_abs = 1e-140;
    cfg.pj_tol_rel = 0;
    cfg.pj_max_iterations = sweeps;
    cfg.condensed_sweep_mode = "gauss_seidel";
    cfg.condensed_true_schur = false;
    cfg.condensed_projection_rho_strategy = "full";  // the step of Schur GS: rho_c = 1 / lambda_max(G_c)
    return cfg;
}

// --- rod scene (test_condensed_true_schur) ---

struct RodScene {
    entt::entity sphere{entt::null};
};

RodScene rodScene(physics::PhysicsEngine& engine, bool obstacle) {
    const auto support = engine.addStaticBody(physics::SphereShape(0.01), physics::BodyState(physics::Pose(Vector3r::Zero())));
    misc::LinearSpline line(Vector3r::Zero(), Vector3r(0.5, 0, 0));
    const auto section = physics::BeamCrossSection::round(0.005);
    auto springs = physics::BeamSpringParams::fromMaterial(1e7, 0.3);
    springs.setDampingFromFactor(0.01);
    const auto ends = engine.createBeam(line, section, springs, physics::BodyState{}, physics::RigidProps::withDensity(1000.0), 20);
    engine.addRigidConstraint(ends.first, support);
    engine.disableCollisionBetween(ends.first, support);
    RodScene s;
    const real_t angle = 25.0 * M_PI / 180.0;
    if (obstacle) s.sphere = engine.addStaticBody(physics::SphereShape(0.05), physics::BodyState(physics::Pose(Vector3r(0.4 * std::cos(angle), 0, -0.4 * std::sin(angle)))));
    return s;
}

config::Config rodConfig(config::SolverType solver, bool obstacle) {
    config::Config cfg;
    cfg.solver = solver;
    cfg.moreau_theta = 0.6;
    cfg.sim_dt = 1e-3;
    cfg.sim_T = obstacle ? 0.3 : 0.2;
    cfg.output_interval_steps = 0;
    cfg.collision_disable_all = !obstacle;
    cfg.pj_tol_abs = obstacle ? 1e-3 : 1e-12;
    cfg.pj_tol_rel = obstacle ? 1e-3 : 1e-12;
    cfg.pj_max_iterations = 100000;
    cfg.condensed_num_threads = 1;
    if (solver == config::SolverType::SchurGaussSeidel) cfg.solver_criterion = config::TerminationCriterion::NaturalMap;
    return cfg;
}

bool touches(const physics::DynamicsAssembler& dyn, entt::entity e) {
    const auto& contacts = dyn.contacts();
    return std::any_of(contacts.begin(), contacts.end(), [&](const collision::Contact& c) { return c.impulse_base_index >= 0 && (c.entity1 == e || c.entity2 == e); });
}

// T3
void testNaiveSchurOracle() {
    config::Config cfg = rodConfig(config::SolverType::ProjectedJacobi, true);
    cfg.pj_tol_abs = cfg.pj_tol_rel = 1e-10;
    physics::PhysicsEngine engine(cfg);
    const RodScene scene = rodScene(engine, true);
    int compared = 0;
    real_t worst = 0;
    AfterSolve obs;
    obs.onStep = [&](physics::DynamicsAssembler& dyn, real_t dt, real_t theta) {
        if (compared >= 4 || !touches(dyn, scene.sphere)) return;
        ++compared;
        for (const int k : {1, 5, 50}) {
            const config::Config oc = oracleConfig(cfg, k);
            solver::NaiveSchurSolver naive(dyn, oc);
            solver::SchurGaussSeidelSolver sgs(dyn, oc);
            const Iterate a = runSolver(naive, dyn, dt, theta);
            const Iterate b = runSolver(sgs, dyn, dt, theta);
            const real_t dpi = relativeDifference(b.pi, a.pi), du = relativeDifference(b.u, a.u);
            worst = std::max({worst, dpi, du});
            check(sgs.lastIterations() == k, "T3: Schur GS ran " + std::to_string(k) + " sweeps");
            check(dpi < 1e-10 && du < 1e-10, "T3: NaiveSchur oracle, k = " + std::to_string(k) + ": percussions " + std::to_string(dpi) + ", velocities " + std::to_string(du));
        }
    };
    engine.setStepObserver(&obs);
    while (!engine.isFinished() && compared < 4) engine.step();
    engine.setStepObserver(nullptr);
    std::cout << "test_schur_gauss_seidel: T3 NaiveSchur oracle on " << compared << " rod steps with contacts, largest relative difference " << worst << std::endl;
    check(compared == 4, "T3: the rod hits the sphere");
}

// T4
void testCondensedOracle() {
    config::Config cfg;
    cfg.solver = config::SolverType::ProjectedJacobi;
    cfg.sim_dt = 1e-3;
    cfg.sim_T = 0.05;
    cfg.output_interval_steps = 0;
    cfg.friction_default_mu = 0.4;
    cfg.condensed_num_threads = 1;
    physics::PhysicsEngine engine(cfg);
    engine.addStaticBody(physics::PlaneShape(Vector3r(0, 0, 1), Vector3r(0, 1, 0), 5, 5), physics::BodyState{});
    const real_t r = 0.1, gap = 1e-6;
    engine.addRigidBody(physics::SphereShape(r), physics::BodyState(physics::Pose(Vector3r(0, 0, r - gap)), Vector3r(0.5, 0.1, 0), Vector3r(0, 2, 0)), physics::RigidProps(1));
    engine.addRigidBody(physics::SphereShape(r), physics::BodyState(physics::Pose(Vector3r(2 * r - gap, 0, r - gap))), physics::RigidProps(2));
    engine.addRigidBody(physics::SphereShape(r), physics::BodyState(physics::Pose(Vector3r(4 * r - 2 * gap, 0.01, r - gap)), Vector3r(-0.4, 0, 0)), physics::RigidProps(1.5));
    int compared = 0;
    real_t worst = 0;
    AfterSolve obs;
    obs.onStep = [&](physics::DynamicsAssembler& dyn, real_t dt, real_t theta) {
        if (compared >= 3 || dyn.numContactRows() == 0) return;
        ++compared;
        for (const int k : {1, 5, 50}) {
            const config::Config oc = oracleConfig(cfg, k);
            solver::CondensedSolver condensed(dyn, oc);
            solver::SchurGaussSeidelSolver sgs(dyn, oc);
            const Iterate a = runSolver(condensed, dyn, dt, theta);
            const Iterate b = runSolver(sgs, dyn, dt, theta);
            const real_t dpi = relativeDifference(b.pi, a.pi), du = relativeDifference(b.u, a.u);
            worst = std::max({worst, dpi, du});
            check(dpi < 1e-12 && du < 1e-12, "T4: condensed oracle, k = " + std::to_string(k) + ": percussions " + std::to_string(dpi) + ", velocities " + std::to_string(du));
        }
    };
    engine.setStepObserver(&obs);
    while (!engine.isFinished() && compared < 3) engine.step();
    engine.setStepObserver(nullptr);
    std::cout << "test_schur_gauss_seidel: T4 condensed oracle (K = M) on " << compared << " steps, largest relative difference " << worst << std::endl;
    check(compared == 3, "T4: the spheres touch");
}

// T5 (the pattern of test_condensed_true_schur)
struct RodRun {
    std::vector<Vector3r> positions;
    real_t maxBilateral{0};
    int contactSteps{0};
};

real_t bilateralResidual(physics::PhysicsEngine& engine) {
    const auto& dyn = engine.dynamicsAssembler();
    const auto& offsets = dyn.bodyVelOffsets();
    VectorXr u = VectorXr::Zero(offsets.back());
    for (auto [e, bi] : engine.ecs().view<C_BodyIndex, C_PhysicsObject>().each()) {
        if (bi.b < 0 || bi.b + 1 >= (int)offsets.size()) continue;
        const int nV = offsets[(size_t)bi.b + 1] - offsets[(size_t)bi.b];
        if (nV > 0) u.segment(offsets[(size_t)bi.b], nV) = engine.world().getVelocity(e).head(nV);
    }
    const real_t dt = engine.timeStep();
    const real_t theta = engine.config().moreau_theta;
    const real_t cSpring = physics::DynamicsAssembler::springComplianceScale(dt, theta);
    const real_t cDamper = physics::DynamicsAssembler::damperComplianceScale(dt, theta);
    real_t r = 0;
    if (dyn.Cdiag().size() > 0) r = std::max(r, (dyn.Wg() * u + dyn.springBias(dt, theta) + cSpring * dyn.Cdiag().cwiseProduct(dyn.Lambda_g())).cwiseAbs().maxCoeff());
    if (dyn.Adiag().size() > 0) r = std::max(r, (dyn.Wgamma() * u + dyn.damperBias(dt, theta) + cDamper * dyn.Adiag().cwiseProduct(dyn.Lambda_gamma())).cwiseAbs().maxCoeff());
    return r;
}

RodRun simulateRod(config::SolverType solver, bool obstacle) {
    physics::PhysicsEngine engine(rodConfig(solver, obstacle));
    const RodScene scene = rodScene(engine, obstacle);
    RodRun r;
    while (!engine.isFinished()) {
        engine.step();
        r.maxBilateral = std::max(r.maxBilateral, bilateralResidual(engine));
        if (obstacle && touches(engine.dynamicsAssembler(), scene.sphere)) ++r.contactSteps;
    }
    for (auto e : engine.ecs().view<C_BodyIndex>()) r.positions.push_back(engine.ecs().get<C_Position3>(e).value);
    return r;
}

void testRodAgainstProjectedJacobi() {
    const RodRun pj = simulateRod(config::SolverType::ProjectedJacobi, false);
    const RodRun sgs = simulateRod(config::SolverType::SchurGaussSeidel, false);
    real_t diff = pj.positions.size() == sgs.positions.size() ? 0 : INFINITY;
    for (size_t i = 0; i < pj.positions.size() && i < sgs.positions.size(); ++i) diff = std::max(diff, (pj.positions[i] - sgs.positions[i]).norm());
    std::cout << "test_schur_gauss_seidel: T5 rod without contacts, max position difference to projected Jacobi " << diff << " m" << std::endl;
    check(diff < 1e-8, "T5: Schur GS deviates from projected Jacobi by " + std::to_string(diff) + " m");

    const RodRun sgsc = simulateRod(config::SolverType::SchurGaussSeidel, true);
    std::cout << "test_schur_gauss_seidel: T5 rod on the sphere in " << sgsc.contactSteps << " steps, max bilateral residual " << sgsc.maxBilateral << " m/s" << std::endl;
    check(sgsc.contactSteps > 0, "T5: the rod does not hit the sphere");
    check(sgsc.maxBilateral < 1e-8, "T5: Schur GS violates the bilateral rows by " + std::to_string(sgsc.maxBilateral) + " m/s");
}

// T8
template <class Exception>
bool throws(const std::function<void()>& f) {
    try {
        f();
    } catch (const Exception&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

void testInvalidConfigurations() {
    config::Config base;
    base.solver = config::SolverType::SchurGaussSeidel;
    base.solver_criterion = config::TerminationCriterion::NaturalMap;
    base.output_interval_steps = 0;
    base.sim_T = 0;
    {
        config::Config cfg = base;
        cfg.solver_criterion = config::TerminationCriterion::VelocityRms;
        check(throws<std::invalid_argument>([&] { physics::PhysicsEngine e(cfg); }), "T8: velocity_rms throws");
    }
    {
        config::Config cfg;
        cfg.output_interval_steps = 0;
        cfg.sim_T = 0;
        check(cfg.solver == config::SolverType::SchurGaussSeidel && !throws<std::invalid_argument>([&] { physics::PhysicsEngine e(cfg); }),
              "T8: the default configuration selects schur_gauss_seidel and is valid");
    }
    {
        config::Config cfg = base;
        cfg.moreau_implicit_gyroscopy = true;
        check(throws<std::invalid_argument>([&] { physics::PhysicsEngine e(cfg); }), "T8: implicit gyroscopy throws");
    }
    {
        config::Config cfg = base;
        cfg.schur_sweep_mode = config::SchurSweepMode::Colored;
        check(throws<std::invalid_argument>([&] { physics::PhysicsEngine e(cfg); }), "T8: schur.sweep_mode = colored throws");
    }
    {
        // A unit point mass on two identical perfect distance constraints: K singular.
        config::Config cfg = base;
        cfg.collision_disable_all = true;
        cfg.sim_dt = 1e-2;
        physics::PhysicsEngine engine(cfg);
        const auto anchor = engine.addStaticBody(physics::SphereShape(0.01), physics::BodyState{});
        const auto mass = engine.addPointMass(1.0, Vector3r(1, 0, 0), Vector3r::Zero(), 0.01);
        for (int i = 0; i < 2; ++i) engine.addLinearDistanceConstraint(anchor, mass, Vector3r::Zero(), Vector3r::Zero(), std::numeric_limits<real_t>::infinity(), 0.0, 1.0);
        check(throws<std::runtime_error>([&] { engine.step(); }), "T8: redundant perfect constraints throw");
    }
}

// T9
void testBlockedContact() {
    config::Config cfg;
    cfg.solver = config::SolverType::SchurGaussSeidel;
    cfg.solver_criterion = config::TerminationCriterion::NaturalMap;
    cfg.output_interval_steps = 0;
    cfg.sim_dt = 1e-3;
    cfg.sim_T = 0;
    physics::PhysicsEngine engine(cfg);
    const auto a = engine.addRigidBody(physics::SphereShape(0.1), physics::BodyState(physics::Pose(Vector3r(0, 0, 1)), Vector3r(0.2, 0, 0)), physics::RigidProps(1));
    const auto b = engine.addRigidBody(physics::SphereShape(0.1), physics::BodyState(physics::Pose(Vector3r(0.19, 0, 1))), physics::RigidProps(2));
    engine.addRigidConstraint(a, b);

    std::ostringstream captured;
    std::streambuf* previous = std::cerr.rdbuf(captured.rdbuf());
    bool threw = false;
    int contactSteps = 0;
    real_t maxPercussion = 0;
    try {
        for (int k = 0; k < 5; ++k) {
            engine.step();
            const auto& dyn = engine.dynamicsAssembler();
            if (touches(dyn, a) && touches(dyn, b)) ++contactSteps;
            if (dyn.numContactRows() > 0) maxPercussion = std::max(maxPercussion, dyn.contactPercussions().cwiseAbs().maxCoeff());
        }
    } catch (const std::exception&) {
        threw = true;
    }
    std::cerr.rdbuf(previous);
    const std::string log = captured.str();
    int warnings = 0;
    for (std::size_t p = log.find("blocked by perfect constraints"); p != std::string::npos; p = log.find("blocked by perfect constraints", p + 1)) ++warnings;
    std::cout << "test_schur_gauss_seidel: T9 blocked contact in " << contactSteps << " steps, max percussion " << maxPercussion << ", " << warnings << " warning(s)" << std::endl;
    check(!threw, "T9: no exception");
    check(contactSteps == 5, "T9: the joined spheres touch in every step");
    check(maxPercussion == 0, "T9: blocked contact keeps zero percussion");
    check(warnings == 1, "T9: warned exactly once");
}

}  // namespace

int main() {
    testNaiveSchurOracle();
    testCondensedOracle();
    testRodAgainstProjectedJacobi();
    testInvalidConfigurations();
    testBlockedContact();
    if (failures == 0) std::cout << "test_schur_gauss_seidel: all checks passed" << std::endl;
    return failures == 0 ? 0 : 1;
}
