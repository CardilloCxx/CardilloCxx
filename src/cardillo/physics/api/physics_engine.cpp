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

void PhysicsEngine::applyForceAt(entt::entity e, const Vector3r& I_force, const Vector3r& B_r_CP) {
    if (!m_world) throw std::runtime_error("PhysicsEngine::applyForceAt(): world not initialized");

    // Moment about the center of mass: I_r_CP x I_force, in the body basis B_r_CP x (A_IB^T I_force).
    const Vector3r B_moment = B_r_CP.cross(getPose(e).inertialVectorToBody(I_force));
    m_world->applyForce(e, I_force);
    m_world->applyMoment(e, B_moment);
}

void PhysicsEngine::disableCollision(entt::entity e1, entt::entity e2) {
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
        if (!reg.all_of<C_Collider_BeamHull>(prev)) return colliders;
        const auto* hull = reg.try_get<C_BeamHull>(prev);
        if (hull && hull->right == e) colliders[1] = prev;
        return colliders;
    };
    for (const entt::entity c1 : collidersOf(e1)) {
        for (const entt::entity c2 : collidersOf(e2)) {
            if (c1 != entt::null && c2 != entt::null && c1 != c2) m_collision_mgr->disablePair(c1, c2);
        }
    }
}

entt::entity PhysicsEngine::addRigidBody(const RigidShape& shape, const BodyState& state, const RigidProps& props) {
    if (!props.mass() && !props.density()) throw std::invalid_argument("addRigidBody: RigidProps needs a mass or a density (static bodies: addStaticBody)");
    if (props.mass() ? !(*props.mass() > (real_t)0) : !(*props.density() > (real_t)0)) throw std::invalid_argument("addRigidBody: mass and density must be positive (static bodies: addStaticBody)");
    return BodyFactory::addRigidBody(*m_world, shape, resolveBodyState(m_world->ecs(), state), props);
}

entt::entity PhysicsEngine::addStaticBody(const RigidShape& shape, const BodyState& state, const RigidProps& props) {
    if (props.mass() || props.density()) throw std::invalid_argument("addStaticBody: a static body has no mass or density (dynamic bodies: addRigidBody)");
    return BodyFactory::addStaticBody(*m_world, shape, resolveBodyState(m_world->ecs(), state), props);
}

std::vector<entt::entity> PhysicsEngine::addSoftBody(const SoftBodyDesc& desc) {
    SoftBodyDesc resolved = desc;
    resolved.state(resolveBodyState(m_world->ecs(), desc.state()));
    return BodyFactory::addSoftBody(*m_world, resolved, m_collision_mgr.get());
}

namespace {
/// Copy of @p desc with its state resolved; throws if springs or segments are missing.
BeamDesc resolvedBeamDesc(const entt::registry& reg, const BeamDesc& desc) {
    if (!desc.springs()) throw std::invalid_argument("createBeam: BeamDesc needs springs()");
    if (!desc.segments() || *desc.segments() == 0) throw std::invalid_argument("createBeam: BeamDesc needs a positive segments()");
    BeamDesc resolved = desc;
    resolved.state(resolveBodyState(reg, desc.state()));
    return resolved;
}
}  // namespace

BeamEnds PhysicsEngine::createBeam(const misc::SplinePattern& spline, const BeamDesc& desc) {
    return BodyFactory::createBeam(*m_world, spline, resolvedBeamDesc(m_world->ecs(), desc), m_collision_mgr.get());
}

BeamEnds PhysicsEngine::createBeams(const std::vector<const misc::SplinePattern*>& splines, const BeamDesc& desc) {
    return BodyFactory::createBeams(*m_world, splines, resolvedBeamDesc(m_world->ecs(), desc), m_collision_mgr.get());
}

JointId PhysicsEngine::addDistance(entt::entity e1, entt::entity e2, const DistanceParams& params) {
    checkJointOptions(e1, e2, params);
    return finishJoint(ConstraintFactory::addDistance(*m_world, e1, e2, params), e1, e2, params);
}

JointId PhysicsEngine::addFixed(entt::entity e1, entt::entity e2, const FixedParams& params) {
    checkJointOptions(e1, e2, params);
    return finishJoint(ConstraintFactory::addFixed(*m_world, e1, e2), e1, e2, params);
}

JointId PhysicsEngine::addJoint(entt::entity e1, entt::entity e2, const JointFrame& frame, const JointParams& params) {
    checkJointOptions(e1, e2, params);
    const size_t index = ConstraintFactory::addJoint(*m_world, e1, e2, frame, params.translationStiffness(), params.translationDamping(), params.rotationStiffness(), params.rotationDamping());
    return finishJoint(index, e1, e2, params);
}

JointId PhysicsEngine::addTranslational(entt::entity e1, entt::entity e2, const JointFrame& frame, const TranslationalParams& params) {
    checkJointOptions(e1, e2, params);
    const size_t index = ConstraintFactory::addJoint(*m_world, e1, e2, frame, params.stiffness(), params.damping(), Vector3r::Zero(), Vector3r::Zero());
    return finishJoint(index, e1, e2, params);
}

JointId PhysicsEngine::addRotational(entt::entity e1, entt::entity e2, const JointFrame& frame, const RotationalParams& params) {
    checkJointOptions(e1, e2, params);
    const size_t index = ConstraintFactory::addJoint(*m_world, e1, e2, frame, Vector3r::Zero(), Vector3r::Zero(), params.stiffness(), params.damping());
    return finishJoint(index, e1, e2, params);
}

JointId PhysicsEngine::addHinge(entt::entity e1, entt::entity e2, const JointFrame& frame, const HingeParams& params) {
    checkJointOptions(e1, e2, params);
    return finishJoint(ConstraintFactory::addHinge(*m_world, e1, e2, frame, params), e1, e2, params);
}

JointId PhysicsEngine::addBeamJoint(entt::entity e1, entt::entity e2, const BeamSprings& springs, const BeamCrossSection& section) {
    return JointId{ConstraintFactory::addBeamJoint(*m_world, e1, e2, springs, section)};
}

ConstraintPattern& PhysicsEngine::jointPattern(JointId joint, const char* caller) {
    auto& patterns = m_world->constraintPatterns();
    if (joint.index >= patterns.size()) throw std::out_of_range(std::string(caller) + ": joint " + std::to_string(joint.index) + " does not exist");
    return *patterns[joint.index];
}

void PhysicsEngine::setJointScalarVelocity(JointId joint, real_t v) { jointPattern(joint, "setJointScalarVelocity").setScalarVelocity(v); }

void PhysicsEngine::setJointLinearVelocity(JointId joint, const Vector3r& v) { jointPattern(joint, "setJointLinearVelocity").setLinearVelocity(v); }

void PhysicsEngine::setJointAngularVelocity(JointId joint, const Vector3r& w) { jointPattern(joint, "setJointAngularVelocity").setAngularVelocity(w); }

}  // namespace physics
}  // namespace cardillo
