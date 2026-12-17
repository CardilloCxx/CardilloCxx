#pragma once

#include <stdexcept>

#include <entt/entt.hpp>

#include "api/physics_types.hpp"
#include "ecs_types.hpp"

/// Read access to the kinematic state of a body stored in the ECS components (see Pose and BodyState
/// for the notation and the bases).
namespace cardillo::physics {

/// Pose of entity @p e from its C_Position3 and C_Orientation components. A missing component counts
/// as zero position or identity orientation; entt::null and invalid entities give the identity pose.
inline Pose readPose(const entt::registry& reg, entt::entity e) {
    Pose pose;
    if (e == entt::null || !reg.valid(e)) return pose;
    if (const auto* c = reg.try_get<C_Position3>(e)) pose.setPosition(c->value);
    if (const auto* c = reg.try_get<C_Orientation>(e)) pose.setQuaternion(c->value);
    return pose;
}

/// Kinematic state of entity @p e: readPose() plus I_v_C from C_LinearVelocity3 and B_omega_IB from
/// C_AngularVelocity3 (zero if missing).
inline BodyState readBodyState(const entt::registry& reg, entt::entity e) {
    BodyState state = BodyState().pose(readPose(reg, e));
    if (e == entt::null || !reg.valid(e)) return state;
    if (const auto* c = reg.try_get<C_LinearVelocity3>(e)) state.velocity(c->value, Basis::Inertial);
    if (const auto* c = reg.try_get<C_AngularVelocity3>(e)) state.angularVelocity(c->value, Basis::Body);
    return state;
}

/// Absolute state of @p state: unchanged without a parent, otherwise resolved against the current state of the
/// parent (see BodyState::relativeTo()). Throws if the parent is not a valid entity.
inline BodyState resolveBodyState(const entt::registry& reg, const BodyState& state) {
    if (!state.parent()) return state;
    const entt::entity parent = *state.parent();
    if (parent == entt::null || !reg.valid(parent)) throw std::invalid_argument("BodyState::relativeTo: the parent is not a valid entity");
    return state.resolvedRelativeTo(readBodyState(reg, parent));
}

/// A body is static if it has no velocity dofs (no dynamics index or physics-object tag): fixed and
/// kinematically driven bodies, entt::null and invalid entities.
inline bool isStaticBody(const entt::registry& reg, entt::entity e) {
    if (!reg.valid(e)) return true;
    return !(reg.any_of<C_BodyIndex, C_PhysicsObject>(e));
}

}  // namespace cardillo::physics
