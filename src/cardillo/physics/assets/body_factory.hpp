#pragma once

#include <entt/entt.hpp>
#include <string>
#include <utility>
#include <vector>
#include "../../misc/math_helper.hpp"
#include "beam_factory.hpp"
#include "rigid_body_factory.hpp"

#include "../world.hpp"

namespace cardillo {
namespace physics {

class BodyFactory {
   public:
    static entt::entity addRigidBody(World& sys, const physics::RigidShape& shape, const physics::BodyState& state, const physics::RigidProps& props) {
        return RigidBodyFactory::create(sys, shape, state, props);
    }

    /// Static body: no mass, no velocity dofs.
    static entt::entity addStaticBody(World& sys, const physics::RigidShape& shape, const physics::BodyState& state, const physics::RigidProps& props) {
        return RigidBodyFactory::create(sys, shape, state, physics::RigidProps(props).mass(0));
    }

    static BeamEnds createBeam(World& sys, const misc::SplinePattern& spline, const BeamDesc& desc, collision::CollisionCoal* collision_mgr) {
        const auto [root, tip] = BeamFactory::createBeam(sys, spline, desc.section(), *desc.springs(), desc.state(), desc.props(), *desc.segments(), collision_mgr, desc.colliderMode());
        return {root, tip};
    }

    static BeamEnds createBeams(World& sys, const std::vector<const misc::SplinePattern*>& splines, const BeamDesc& desc, collision::CollisionCoal* collision_mgr) {
        const auto [root, tip] = BeamFactory::createBeams(sys, splines, desc.section(), *desc.springs(), desc.state(), desc.props(), *desc.segments(), collision_mgr, desc.colliderMode());
        return {root, tip};
    }

    static entt::entity addPointMass(World& sys, real_t mass, const Vector3r& x0, const Vector3r& v0, real_t radius);

    /// Soft body of @p desc; its state must have no parent (resolved by the engine).
    static std::vector<entt::entity> addSoftBody(World& sys, const SoftBodyDesc& desc, collision::CollisionCoal* collision_mgr);
};

}  // namespace physics
}  // namespace cardillo
