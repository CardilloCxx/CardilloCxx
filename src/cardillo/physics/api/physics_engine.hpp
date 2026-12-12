#pragma once

#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "../../config/config.hpp"
#include "../body_kinematics.hpp"
#include "../assets/body_factory.hpp"
#include "../constraints/constraint_factory.hpp"
#include "../solver/natural_map.hpp"
#include "../world.hpp"
#include "physics_types.hpp"

// Forward declarations for subsystems that will be owned by PhysicsEngine
namespace cardillo {
namespace collision {
class CollisionCoal;
}
}  // namespace cardillo
namespace cardillo {
namespace misc {
class TimingManager;
}
}  // namespace cardillo
namespace cardillo {
namespace integration {
class StepObserver;
}
}  // namespace cardillo
namespace cardillo {
namespace physics {
namespace pipeline {
class PhysicsPipeline;
}
class DynamicsAssembler;
}  // namespace physics
}  // namespace cardillo

namespace cardillo {
namespace physics {

/// High-level facade for building scenes and advancing the simulation.
class CARDILLO_API PhysicsEngine {
   public:
    /// Construct an empty engine. Call initFromConfig before stepping.
    PhysicsEngine();
    /// Destroy owned subsystems.
    ~PhysicsEngine();
    /// Construct the engine and initialize it from a simulation config.
    explicit PhysicsEngine(const config::Config& cfg);
    /// Rebuild the owned world, collision manager, timings, and pipeline from a config.
    void initFromConfig(const config::Config& cfg);

    /// Create a dynamic rigid body in the initial @p state and return its entity. For a mesh body the state is
    /// that of the mesh file's frame; the body itself lives in the principal-axes frame of the mesh.
    inline entt::entity addRigidBody(const RigidShape& shape, const BodyState& state, const RigidProps& props) { return BodyFactory::addRigidBody(*m_world, shape, state, props); }

    /// Create a static rigid body and return its entity.
    inline entt::entity addStaticBody(const RigidShape& shape, const BodyState& state) { return BodyFactory::addStaticBody(*m_world, shape, state); }

    /// Initial state for a body placed relative to the current state of the body @p reference and moving
    /// rigidly with it: @p relative gives R_r_RC of its center of mass C and its orientation q_RB in the
    /// reference frame R (center of mass and body basis of the reference).
    BodyState stateRelativeTo(entt::entity reference, const Pose& relative) const { return physics::stateRelativeTo(getBodyState(reference), relative); }

    /// Create a point mass with an optional visual radius.
    inline entt::entity addPointMass(real_t mass, const Vector3r& x0, const Vector3r& v0, real_t radius = (real_t)0.05) { return BodyFactory::addPointMass(*m_world, mass, x0, v0, radius); }

    /// Create a soft body from an OBJ mesh.
    inline std::vector<entt::entity> addSoftBody(const std::string& objPath, real_t stiffness, real_t damping, const Vector3r& position = Vector3r::Zero(),
                                                 const Quaternion4r& orientation = Quaternion4r::Identity(), const Vector3r& linearVelocity = Vector3r::Zero(),
                                                 const Vector3r& angularVelocity = Vector3r::Zero(), real_t totalMass = (real_t)0.0, real_t nodeRadius = (real_t)0.02) {
        return BodyFactory::addSoftBody(*m_world, objPath, stiffness, damping, position, orientation, linearVelocity, angularVelocity, totalMass, nodeRadius, m_collision_mgr.get());
    }

    /// Sample a spline into a beam chain and return the root and tip entities.
    inline std::pair<entt::entity, entt::entity> createBeam(const misc::SplinePattern& spline, const BeamCrossSection& section, const BeamSpringParams& springs,
                                                            const BodyState& stateDefaults, const RigidProps& propsDefaults, size_t segments, BeamColliderMode colliderMode = BeamColliderMode::RigidBodyPrimitive) {
        return BodyFactory::createBeam(*m_world, spline, section, springs, stateDefaults, propsDefaults, segments, m_collision_mgr.get(), colliderMode);
    }

    /// Create several beams from a list of spline patterns.
    inline std::pair<entt::entity, entt::entity> createBeams(const std::vector<const misc::SplinePattern*>& splines, const BeamCrossSection& section, const BeamSpringParams& springs,
                                                             const BodyState& stateDefaults, const RigidProps& propsDefaults, size_t segments, BeamColliderMode colliderMode = BeamColliderMode::RigidBodyPrimitive) {
        return BodyFactory::createBeams(*m_world, splines, section, springs, stateDefaults, propsDefaults, segments, m_collision_mgr.get(), colliderMode);
    }

    /// Advance the simulation by the engine's configured time step.
    void step();
    /// Time step size of step() (sim.dt).
    real_t timeStep() const { return m_cfg.sim_dt; }

    /// Add a linear distance constraint between the points P1 of body 1 and P2 of body 2, given relative to
    /// the centers of mass in the body bases (B1_r_C1P1, B2_r_C2P2).
    inline size_t addLinearDistanceConstraint(entt::entity e1, entt::entity e2, const Vector3r& B1_r_C1P1 = Vector3r::Zero(), const Vector3r& B2_r_C2P2 = Vector3r::Zero(),
                                              real_t stiffness = std::numeric_limits<real_t>::infinity(), real_t damping = (real_t)0, real_t targetDistance = (real_t)-1.0) {
        return ConstraintFactory::addLinearDistanceConstraint(*m_world, e1, e2, B1_r_C1P1, B2_r_C2P2, stiffness, damping, targetDistance);
    }

    /// Constrain two entities to the same rigid frame (joint frame at the center of mass of body 1, inertial basis).
    inline size_t addRigidConstraint(entt::entity e1, entt::entity e2 = entt::null) { return ConstraintFactory::addRigidConstraint(*m_world, e1, e2); }

    /// Add a six-DOF translation/rotation joint with configurable stiffness and damping.
    inline size_t addTranslationRotationConstraint(entt::entity e1, entt::entity e2, const JointFrame& frame, const Vector3r& K_trans = Vector3r::Constant(std::numeric_limits<real_t>::infinity()),
                                                   const Vector3r& D_trans = Vector3r::Zero(), const Vector3r& K_rot = Vector3r::Zero(), const Vector3r& D_rot = Vector3r::Zero()) {
        return ConstraintFactory::addTranslationRotationConstraint(*m_world, e1, e2, frame, K_trans, D_trans, K_rot, D_rot);
    }

    /// Constrain only translation while leaving rotation free.
    inline size_t addTranslationalConstraint(entt::entity e1, entt::entity e2, const JointFrame& frame, const Vector3r& K_trans = Vector3r::Constant(std::numeric_limits<real_t>::infinity()),
                                             const Vector3r& D_trans = Vector3r::Zero()) {
        return ConstraintFactory::addTranslationalConstraint(*m_world, e1, e2, frame, K_trans, D_trans);
    }

    /// Constrain only rotation while leaving translation free.
    inline size_t addRotationConstraint(entt::entity e1, entt::entity e2, const JointFrame& frame, const Vector3r& K_rot = Vector3r::Constant(std::numeric_limits<real_t>::infinity()),
                                        const Vector3r& D_rot = Vector3r::Zero()) {
        return ConstraintFactory::addRotationConstraint(*m_world, e1, e2, frame, K_rot, D_rot);
    }

    /// Add a hinge joint with a single rotational axis and optional translational stiffness.
    inline size_t addHingeConstraint(entt::entity e1, entt::entity e2, const JointFrame& frame, real_t K_axis = (real_t)0, real_t D_axis = (real_t)0,
                                     const Vector3r& K_trans = Vector3r::Constant(std::numeric_limits<real_t>::infinity()), const Vector3r& D_trans = Vector3r::Zero()) {
        return ConstraintFactory::addHingeConstraint(*m_world, e1, e2, frame, K_axis, D_axis, K_trans, D_trans);
    }

    /// Add a beam constraint between two beam segment entities.
    inline size_t addBeamConstraint(entt::entity e1, entt::entity e2, const BeamSpringParams& springs, const BeamCrossSection& section) {
        return ConstraintFactory::addBeamConstraint(*m_world, e1, e2, springs, section);
    }

    /// Set the scalar target velocity for a constraint pattern.
    void setConstraintScalarVelocity(size_t constraintIndex, real_t v);
    /// Set the translational target velocity for a constraint pattern.
    void setConstraintLinearVelocity(size_t constraintIndex, const Vector3r& v);
    /// Set the angular target velocity for a constraint pattern.
    void setConstraintAngularVelocity(size_t constraintIndex, const Vector3r& w);

    /// Expose the underlying ECS registry for queries and custom systems.
    entt::registry& ecs() { return m_world->ecs(); }
    /// Expose the underlying ECS registry for queries and custom systems.
    const entt::registry& ecs() const { return m_world->ecs(); }

    /// Disable collision checks between two bodies. For a node of a beam with hull colliders
    /// (BeamColliderMode::InterSegmentHull) this covers both segments at the node.
    void disableCollisionBetween(entt::entity e1, entt::entity e2);
    /// Convert a dynamic entity into a static one.
    void makeStatic(entt::entity e) { m_world->makeStatic(e); }

    /// Query the mass matrix for an entity.
    MatrixXXr getMass(entt::entity e) const { return m_world->getMass(e); }
    /// Query the inertia diagonal (body basis) for an entity.
    Vector3r getInertiaDiag(entt::entity e) const { return m_world->getInertiaDiag(e); }
    /// Pose of an entity: position I_r_OC of its center of mass and orientation (quaternion q_IB,
    /// transformation matrix A_IB); point masses have the identity orientation.
    Pose getPose(entt::entity e) const { return readPose(m_world->ecs(), e); }
    /// Kinematic state of an entity: pose, velocity of the center of mass and angular velocity.
    BodyState getBodyState(entt::entity e) const { return readBodyState(m_world->ecs(), e); }
    /// Velocity of the center of mass of an entity, in the requested basis.
    Vector3r getLinearVelocity(entt::entity e, Basis basis) const { return getBodyState(e).linearVelocity(basis); }
    /// Angular velocity of an entity (of its body basis relative to the inertial basis), in the requested basis.
    Vector3r getAngularVelocity(entt::entity e, Basis basis) const { return getBodyState(e).angularVelocity(basis); }
    /// Query the kinetic energy for an entity.
    real_t getKineticEnergy(entt::entity e) const { return m_world->getKineticEnergy(e); }
    /// Query whether an entity is static (has no mass or is explicitly marked as static).
    bool isStatic(entt::entity e) const { return isStaticBody(m_world->ecs(), e); }

    /// Apply a force given in the basis @p basis (I_force or B_force) at the center of mass of an entity.
    /// Loads accumulate until the next step and are cleared after it.
    void applyForce(entt::entity e, const Vector3r& force, Basis basis) {
        m_world->applyForce(e, basis == Basis::Inertial ? force : getPose(e).bodyVectorToInertial(force));
    }
    /// Apply a force I_force (inertial basis) at the body-fixed point P given by B_r_CP (relative to the
    /// center of mass, body basis): the force at the center of mass plus the moment I_r_CP x I_force.
    void applyForceAt(entt::entity e, const Vector3r& I_force, const Vector3r& B_r_CP);
    /// Apply a moment given in the basis @p basis (B_moment or I_moment) to an entity.
    void applyMoment(entt::entity e, const Vector3r& moment, Basis basis) {
        m_world->applyMoment(e, basis == Basis::Body ? moment : getPose(e).inertialVectorToBody(moment));
    }

    /// Set the position (inertial basis) of an entity.
    void setPosition(entt::entity e, const Vector3r& p) { m_world->setPosition(e, p); }
    /// Set the orientation (unit quaternion of the transformation matrix A_IB, body basis to inertial basis) of an entity.
    void setOrientation(entt::entity e, const Quaternion4r& q) { m_world->setOrientation(e, q); }
    /// Set the linear velocity (inertial basis) of an entity.
    void setLinearVelocity(entt::entity e, const Vector3r& v) { m_world->setLinearVelocity(e, v); }
    /// Set the angular velocity (body basis) of an entity.
    void setAngularVelocity(entt::entity e, const Vector3r& w) { m_world->setAngularVelocity(e, w); }
    /// Drive an entity kinematically by a prescribed pose (position, orientation) as a function of
    /// time. The entity is made static; its velocity is derived from the pose function in every step.
    void addTrajectory(entt::entity e, std::function<TrajectoryPose(real_t)> positionFunc) { m_world->setTrajectory(e, std::move(positionFunc)); }
    /// Attach a periodic spline trajectory to an entity.
    template <class TSpline, std::enable_if_t<std::is_base_of_v<misc::SplinePattern, TSpline>, int> = 0>
    void addTrajectory(entt::entity e, const TSpline& spline, real_t period) {
        auto splineCopy = std::make_shared<TSpline>(spline);
        const real_t safePeriod = std::max(period, (real_t)1e-8);
        m_world->setTrajectory(
            e,
            [splineCopy, safePeriod](real_t t) -> TrajectoryPose {
                const real_t phase = std::fmod(std::max(t, (real_t)0), safePeriod) / safePeriod;
                const auto sample = splineCopy->sample(phase);
                return {sample.position, Quaternion4r::Identity()};
            });
    }
    /// Remove an entity trajectory.
    void removeTrajectory(entt::entity e) { m_world->removeTrajectory(e); }

    /// Set the world gravity vector.
    void setGravity(const Vector3r& g) { m_world->setGravity(g); }
    /// Get the world gravity vector.
    const Vector3r& gravity() const { return m_world->gravity(); }

    /// Mark the world structure dirty so the next step rebuilds derived state.
    void markStructureDirty() { m_world->markStructureDirty(); }
    /// Attach a tracking label to an entity for output.
    void track(entt::entity e, const std::string& name) { m_world->track(e, name); }
    /// Prescribe the velocity of the material points of a body's surface relative to the body, in
    /// the body basis (e.g. a conveyor belt: static geometry, moving belt surface). It enters the
    /// contact laws only, projected onto the contact tangent plane (friction).
    void setSurfaceVelocity(entt::entity e, const Vector3r& v_body) { m_world->setSurfaceVelocity(e, v_body); }
    /// Configuration the engine was initialized with (e.g. scene parameters, see Config::sceneParam()).
    const config::Config& config() const { return m_cfg; }

    /// Advance the simulation pipeline by dt seconds.
    void step(real_t dt);

    /// Access the collision manager owned by the engine.
    collision::CollisionCoal& collisionManager();
    /// Access the timing manager owned by the engine.
    misc::TimingManager& timings();
    /// Access the underlying world owned by the engine.
    World& world();
    /// Access the underlying world owned by the engine.
    const World& world() const;
    /// Query whether the pipeline reached the configured simulation end time.
    bool isFinished() const;
    /// Read-only access to the dynamics assembler of the last step (contacts, Jacobians, impulses);
    /// intended for diagnostics and tests.
    const physics::DynamicsAssembler& dynamicsAssembler() const;
    /// Natural-map check of the last step (solver.final_check = natural_map, see solver/natural_map.hpp);
    /// empty if the check is disabled or no step was taken.
    const std::optional<solver::StepResidual>& lastStepResidual() const;
    /// Observer of every step's one-step problem, called before and after the solve (diagnostics and
    /// tests; not owned, nullptr removes it). Replaces the ffclib export of the ffclib.* keys.
    void setStepObserver(integration::StepObserver* observer);

   private:
    std::unique_ptr<World> m_world;
    // Owned subsystems
    config::Config m_cfg{};                                               // global config
    std::unique_ptr<collision::CollisionCoal> m_collision_mgr;  // engine-owned
    std::unique_ptr<misc::TimingManager> m_timings;             // engine-owned
    // Pipeline (orchestrates collision, assembly, solver, integrator)
    std::unique_ptr<physics::pipeline::PhysicsPipeline> m_pipeline;
};

}  // namespace physics
}  // namespace cardillo
