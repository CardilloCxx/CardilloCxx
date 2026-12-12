#include "derived_entity_sync.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>

#include "../body_kinematics.hpp"
#include "trajectory.hpp"

namespace cardillo {
namespace physics {

void DerivedEntitySync::updateBeamElementEntity(World& world, entt::entity e) {
    auto& reg = world.ecs();

    if (!reg.valid(e) || !reg.any_of<C_BeamElement, C_Position3>(e)) return;
    auto& be = reg.get<C_BeamElement>(e);
    real_t newLen = be.l0;

    auto getDesiredLengthBetween = [&](entt::entity e1, entt::entity e2) -> real_t {
        if (!(reg.valid(e1) && reg.valid(e2))) {
            std::cout << "Beam length: invalid entities e1=" << (int)e1 << " e2=" << (int)e2 << "\n";
        }
        if (!reg.any_of<C_Position3>(e1) || !reg.any_of<C_Position3>(e2)) {
            std::cout << "Beam length: missing positions e1=" << reg.any_of<C_Position3>(e1) << " e2=" << reg.any_of<C_Position3>(e2) << " for entities e1=" << (int)e1 << " e2=" << (int)e2
                      << "\n";
        }
        if (!reg.any_of<C_Orientation>(e1) || !reg.any_of<C_Orientation>(e2)) {
            std::cout << "Beam length: missing orientations e1=" << reg.any_of<C_Orientation>(e1) << " e2=" << reg.any_of<C_Orientation>(e2) << " for entities e1=" << (int)e1
                      << " e2=" << (int)e2 << "\n";
        }
        if (reg.valid(e1) && reg.valid(e2) && reg.any_of<C_Position3>(e1) && reg.any_of<C_Position3>(e2) && reg.any_of<C_Orientation>(e1) &&
            reg.any_of<C_Orientation>(e2)) {
            const Pose pose1 = readPose(reg, e1);
            const Pose pose2 = readPose(reg, e2);
            const Vector3r I_r_C1C2 = pose2.position() - pose1.position();

            // Beam nodes carry the beam tangent on their body x-axis for every collider shape
            // (capsules map the z-axis of their shape basis onto it via A_BS).
            const Vector3r I_ex1 = pose1.transformationMatrix().col(0);
            const Vector3r I_ex2 = pose2.transformationMatrix().col(0);
            real_t base = I_r_C1C2.norm();
            if (base > (real_t)0) {
                const Vector3r I_e = I_r_C1C2.normalized();
                real_t d1 = std::clamp(I_ex1.dot(I_e), (real_t)-1, (real_t)1);
                real_t d2 = std::clamp(I_ex2.dot(I_e), (real_t)-1, (real_t)1);
                real_t s1 = std::sqrt(std::max((real_t)0, (real_t)1 - d1 * d1));
                real_t s2 = std::sqrt(std::max((real_t)0, (real_t)1 - d2 * d2));
                real_t base_angle = std::atan2(s1 + s2, d1 + d2);
                real_t c = std::cos(base_angle);
                if (std::abs(c) > (real_t)1e-12) return base / c;
            }
        }
        return (real_t)0;
    };

    index_t contributions = 0;
    real_t totalLen = (real_t)0;

    if (be.prev.has_value()) {
        totalLen += getDesiredLengthBetween(be.prev.value(), e);
        contributions++;
    }

    if (be.next.has_value()) {
        totalLen += getDesiredLengthBetween(e, be.next.value());
        contributions++;
    }

    if (contributions > 0) {
        real_t avgLen = totalLen / (real_t)contributions;
        newLen = avgLen;
    }

    be.l = newLen;

    // Primitive segment shapes follow the element length; CollisionCoal resizes its geometry in place.
    const real_t half = be.l * (real_t)0.5;
    if (auto* cb = reg.try_get<C_Cube>(e)) cb->halfExtents.x() = half;
    if (auto* cap = reg.try_get<C_Capsule>(e)) cap->halfLength = half;
    if (auto* cyl = reg.try_get<C_Cylinder>(e)) cyl->halfLength = half;
    if (auto* cb = reg.try_get<C_Collider_Cube>(e)) cb->halfExtents.x() = half;
    if (auto* cap = reg.try_get<C_Collider_Capsule>(e)) cap->halfLength = half;
    if (auto* cyl = reg.try_get<C_Collider_Cylinder>(e)) cyl->halfLength = half;
}

void DerivedEntitySync::updateEntities(World& world, real_t dt, real_t evalOffset) {
    auto& reg = world.ecs();

    Trajectory::update(world, dt, evalOffset);

    for (auto e : reg.view<C_BeamElement, const C_Position3>()) updateBeamElementEntity(world, e);
}

}  // namespace physics
}  // namespace cardillo
