#include "physics_engine.hpp"

#include <array>

#include "../../collision/collision_coal.hpp"
#include "../../misc/timings/TimingManager.hpp"
#include "../integration/integration_base.hpp"
#include "../pipeline/physics_pipeline.hpp"

namespace cardillo {
namespace physics {

PhysicsEngine::~PhysicsEngine() = default;

PhysicsEngine::PhysicsEngine() = default;

PhysicsEngine::PhysicsEngine(const config::Config& cfg) : PhysicsEngine() {
    initFromConfig(cfg);
}

void PhysicsEngine::initFromConfig(const config::Config& cfg) {
    m_cfg = cfg;
    if (!m_world) m_world = std::make_unique<World>(m_cfg);
    m_timings = std::make_unique<misc::TimingManager>();
    m_collision_mgr = std::make_unique<collision::CollisionCoal>(*m_world, m_timings.get(), m_cfg);
    m_pipeline = std::make_unique<physics::pipeline::PhysicsPipeline>(*m_world, m_cfg, m_collision_mgr.get(), m_timings.get());
}

void PhysicsEngine::step(real_t dt) {
    if (m_pipeline) m_pipeline->step(dt);
}

void PhysicsEngine::step() {
    if (m_pipeline) m_pipeline->step(m_cfg.sim_dt);
}

collision::CollisionCoal& PhysicsEngine::collisionManager() {
    if (m_collision_mgr) return *m_collision_mgr;
    throw std::runtime_error("PhysicsEngine::collisionManager(): collision manager not initialized");
}

misc::TimingManager& PhysicsEngine::timings() {
    if (m_timings) return *m_timings;
    throw std::runtime_error("PhysicsEngine::timings(): timings manager not initialized");
}

bool PhysicsEngine::isFinished() const {
    return m_pipeline ? m_pipeline->isFinished() : true;
}

const physics::DynamicsAssembler& PhysicsEngine::dynamicsAssembler() const {
    if (!m_pipeline) throw std::runtime_error("PhysicsEngine::dynamicsAssembler: no pipeline");
    return m_pipeline->dynamicsAssembler();
}

const std::optional<solver::StepResidual>& PhysicsEngine::lastStepResidual() const {
    if (!m_pipeline) throw std::runtime_error("PhysicsEngine::lastStepResidual: no pipeline");
    return m_pipeline->integrator().lastResidual();
}

void PhysicsEngine::setStepObserver(integration::StepObserver* observer) {
    if (!m_pipeline) throw std::runtime_error("PhysicsEngine::setStepObserver: no pipeline");
    m_pipeline->integrator().setStepObserver(observer);
}

World& PhysicsEngine::world() {
    if (m_world) return *m_world;
    throw std::runtime_error("PhysicsEngine::world(): world not initialized");
}

const World& PhysicsEngine::world() const {
    if (m_world) return *m_world;
    throw std::runtime_error("PhysicsEngine::world() const: world not initialized");
}

void PhysicsEngine::applyForceAt(entt::entity e, const Vector3r& f, const Vector3r& r_local, const Vector3r& tau) {
    if (!m_world) throw std::runtime_error("PhysicsEngine::applyForce(): world not initialized");
    
    const RigidState& state = RigidBody::getState(m_world->ecs(), e);

    Vector3r r_world = transform::direction(r_local, state, physics::RigidState::inertial());
    Vector3r induced_tau = r_world.cross(f);
    Vector3r tauEff = tau + induced_tau; 
    Vector3r tauEff_body = state.rotation().transpose() * tauEff;

    m_world->applyForce(e, f, tauEff_body);
}

void PhysicsEngine::disableCollisionBetween(entt::entity a, entt::entity b) {
    if (!m_collision_mgr) return;
    const auto& reg = m_world->ecs();
    // The collision objects that move with `e`: its own collider and, for a node of a beam with hull colliders, the
    // hull from the previous node, which ends at `e`. A node carries the hull to its next node, so without the
    // previous one the segment before `e` (for the last node of an open beam its only segment) would still collide.
    const auto collidersOf = [&](entt::entity e) {
        std::array<entt::entity, 2> colliders{e, entt::null};
        const auto* element = reg.try_get<C_BeamElement>(e);
        if (!element || !element->prev) return colliders;
        const entt::entity prev = *element->prev;
        const auto* hull = reg.try_get<C_Collider_BeamHull>(prev);
        if (hull && hull->endA == e) colliders[1] = prev;
        return colliders;
    };
    for (const entt::entity ca : collidersOf(a)) {
        for (const entt::entity cb : collidersOf(b)) {
            if (ca != entt::null && cb != entt::null && ca != cb) m_collision_mgr->disablePair(ca, cb);
        }
    }
}

void PhysicsEngine::setConstraintScalarVelocity(size_t constraintIndex, real_t v) {
    if (constraintIndex >= m_world->constraintPatterns().size()) {
        std::cerr << "Warning: setConstraintScalarVelocity: constraintIndex " << constraintIndex << " out of bounds" << std::endl;
        return;
    }
    m_world->constraintPatterns()[constraintIndex]->setScalarVelocity(v);
}

void PhysicsEngine::setConstraintLinearVelocity(size_t constraintIndex, const Vector3r& v) {
    if (constraintIndex >= m_world->constraintPatterns().size()) {
        std::cerr << "Warning: setConstraintLinearVelocity: constraintIndex " << constraintIndex << " out of bounds" << std::endl;
        return;
    }
    m_world->constraintPatterns()[constraintIndex]->setLinearVelocity(v);
}

void PhysicsEngine::setConstraintAngularVelocity(size_t constraintIndex, const Vector3r& w) {
    if (constraintIndex >= m_world->constraintPatterns().size()) {
        std::cerr << "Warning: setConstraintAngularVelocity: constraintIndex " << constraintIndex << " out of bounds" << std::endl;
        return;
    }
    m_world->constraintPatterns()[constraintIndex]->setAngularVelocity(w);
}
}  // namespace physics
}  // namespace cardillo
