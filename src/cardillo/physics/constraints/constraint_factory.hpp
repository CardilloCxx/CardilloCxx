#pragma once

#include <memory>

#include <entt/entt.hpp>

#include "../world.hpp"
#include "constraints.hpp"

namespace cardillo {
namespace physics {

class ConstraintFactory {
   public:
    static size_t addLinearDistanceConstraint(World& world, entt::entity e1, entt::entity e2, const Vector3r& B1_r_C1P1 = Vector3r::Zero(), const Vector3r& B2_r_C2P2 = Vector3r::Zero(),
                                              real_t stiffness = std::numeric_limits<real_t>::infinity(), real_t damping = (real_t)0, real_t targetDistance = (real_t)-1.0) {
        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new LinearDistanceConstraint(world.ecs(), e1, e2, B1_r_C1P1, B2_r_C2P2, stiffness, damping, targetDistance)));
    }

    static size_t addRigidConstraint(World& world, entt::entity e1, entt::entity e2) {
        // joint origin at the center of mass of body 1, joint basis = inertial basis
        const JointFrame frame(readPose(world.ecs(), e1).position(), Matrix33r::Identity());
        const Vector3r K_trans = Vector3r::Constant(std::numeric_limits<real_t>::infinity());
        const Vector3r K_rot = Vector3r::Constant(std::numeric_limits<real_t>::infinity());
        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new TranslationRotationConstraint(world.ecs(), e2, e1, frame, K_trans, Vector3r::Zero(), K_rot, Vector3r::Zero())));
    }

    static size_t addTranslationRotationConstraint(World& world, entt::entity e1, entt::entity e2, const JointFrame& frame,
                                                   const Vector3r& K_trans = Vector3r::Constant(std::numeric_limits<real_t>::infinity()), const Vector3r& D_trans = Vector3r::Zero(),
                                                   const Vector3r& K_rot = Vector3r::Zero(), const Vector3r& D_rot = Vector3r::Zero()) {
        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new TranslationRotationConstraint(world.ecs(), e1, e2, frame, K_trans, D_trans, K_rot, D_rot)));
    }

    static size_t addTranslationalConstraint(World& world, entt::entity e1, entt::entity e2, const JointFrame& frame,
                                             const Vector3r& K_trans = Vector3r::Constant(std::numeric_limits<real_t>::infinity()), const Vector3r& D_trans = Vector3r::Zero()) {
        const Vector3r K_rot = Vector3r::Zero();
        const Vector3r D_rot = Vector3r::Zero();
        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new TranslationRotationConstraint(world.ecs(), e1, e2, frame, K_trans, D_trans, K_rot, D_rot)));
    }

    static size_t addRotationConstraint(World& world, entt::entity e1, entt::entity e2, const JointFrame& frame, const Vector3r& K_rot = Vector3r::Constant(std::numeric_limits<real_t>::infinity()),
                                        const Vector3r& D_rot = Vector3r::Zero()) {
        const Vector3r K_trans = Vector3r::Zero();
        const Vector3r D_trans = Vector3r::Zero();
        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new TranslationRotationConstraint(world.ecs(), e1, e2, frame, K_trans, D_trans, K_rot, D_rot)));
    }

    static size_t addHingeConstraint(World& world, entt::entity e1, entt::entity e2, const JointFrame& frame, real_t K_axis = (real_t)0, real_t D_axis = (real_t)0,
                                     const Vector3r& K_trans = Vector3r::Constant(std::numeric_limits<real_t>::infinity()), const Vector3r& D_trans = Vector3r::Zero()) {
        const Vector3r K_rot(K_axis, std::numeric_limits<real_t>::infinity(), std::numeric_limits<real_t>::infinity());
        const Vector3r D_rot(D_axis, (real_t)0, (real_t)0);

        return insertPattern(world, std::unique_ptr<ConstraintPattern>(new TranslationRotationConstraint(world.ecs(), e1, e2, frame, K_trans, D_trans, K_rot, D_rot)));
    }

    static size_t addBeamConstraint(World& world, entt::entity e1, entt::entity e2, const physics::BeamSpringParams& springs, const physics::BeamCrossSection& section) {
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
