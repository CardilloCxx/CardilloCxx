#pragma once

#include <memory>

#include <entt/entt.hpp>

#include "../world.hpp"
#include "../api/joint_params.hpp"
#include "constraints.hpp"

namespace cardillo {
namespace physics {

class ConstraintFactory {
   public:
    static size_t addDistance(World& world, entt::entity e1, entt::entity e2, const DistanceParams& p) {
        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new LinearDistanceConstraint(world.ecs(), e1, e2, p.at1(), p.at2(), p.stiffness(), p.damping(), p.length())));
    }

    static size_t addFixed(World& world, entt::entity e1, entt::entity e2) {
        // joint origin at the center of mass of body 1, joint basis = inertial basis
        const JointFrame frame(readPose(world.ecs(), e1).position(), Matrix33r::Identity());
        const Vector3r K_trans = Vector3r::Constant(std::numeric_limits<real_t>::infinity());
        const Vector3r K_rot = Vector3r::Constant(std::numeric_limits<real_t>::infinity());
        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new TranslationRotationConstraint(world.ecs(), e2, e1, frame, K_trans, Vector3r::Zero(), K_rot, Vector3r::Zero())));
    }

    static size_t addJoint(World& world, entt::entity e1, entt::entity e2, const JointFrame& frame, const Vector3r& K_trans, const Vector3r& D_trans, const Vector3r& K_rot,
                           const Vector3r& D_rot) {
        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new TranslationRotationConstraint(world.ecs(), e1, e2, frame, K_trans, D_trans, K_rot, D_rot)));
    }

    static size_t addHinge(World& world, entt::entity e1, entt::entity e2, const JointFrame& frame, const HingeParams& p) {
        const Vector3r K_rot(p.axisStiffness(), std::numeric_limits<real_t>::infinity(), std::numeric_limits<real_t>::infinity());
        const Vector3r D_rot(p.axisDamping(), (real_t)0, (real_t)0);
        return addJoint(world, e1, e2, frame, p.translationStiffness(), p.translationDamping(), K_rot, D_rot);
    }

    static size_t addBeamJoint(World& world, entt::entity e1, entt::entity e2, const physics::BeamSprings& springs, const physics::BeamCrossSection& section) {
        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new BeamConstraint(world.ecs(), e1, e2, springs, section)));
    }

   private:
    static size_t insertPattern(World& world, std::unique_ptr<ConstraintPattern> pattern) {
        auto& patterns = world.constraintPatterns();
        patterns.push_back(std::move(pattern));
        world.markStructureDirty();
        return patterns.size() - 1;
    }
};

}  // namespace physics
}  // namespace cardillo
