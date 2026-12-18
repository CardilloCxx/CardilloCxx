#pragma once

#include <cmath>
#include "../SceneBase.hpp"
#include <cardillo/misc/spline.hpp>

using namespace cardillo;

class StringTestScene : public SceneBase {
   public:
    const char* sceneName() const override { return "StringTest"; }

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;
        using namespace misc;

        engine.setGravity(Vector3r(0, 0, -9.81));

        const Vector3r topCubeHalfExtents((real_t)0.22, (real_t)0.22, (real_t)0.03);
        const Vector3r topCubeCenter((real_t)0.0, (real_t)0.0, (real_t)0.45);
        m_topCube = engine.addStaticBody(CubeShape(topCubeHalfExtents), BodyState().position(topCubeCenter));

        const Vector3r floorHalfExtents((real_t)1.2, (real_t)1.2, (real_t)0.05);
        engine.addStaticBody(CubeShape(floorHalfExtents), BodyState().position(Vector3r(0, 0, -floorHalfExtents.z())));

        const int nx = 9;
        const int ny = 7;
        const real_t spacing = (real_t)0.045;
        const real_t zTop = topCubeCenter.z() - topCubeHalfExtents.z() - (real_t)0.002;
        const real_t stringLength = (real_t)0.26;
        const real_t zBottom = zTop - stringLength;
        const size_t segments = 16;

        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                const real_t x = ((real_t)ix - (real_t)(nx - 1) * (real_t)0.5) * spacing;
                const real_t y = ((real_t)iy - (real_t)(ny - 1) * (real_t)0.5) * spacing;

                const real_t u = (nx > 1) ? (real_t)ix / (real_t)(nx - 1) : (real_t)0;
                const real_t v = (ny > 1) ? (real_t)iy / (real_t)(ny - 1) : (real_t)0;

                const real_t d = (real_t)0.002 + (real_t)0.004 * v;
                const real_t E = (real_t)4.0e4 + (real_t)1.2e5 * u;
                const real_t nu = (real_t)0.35;
                const real_t damping = (real_t)0.04 + (real_t)0.26 * ((u + v) * (real_t)0.5);

                const auto springs = BeamSprings::fromMaterial(E, nu).axialScale((real_t)50).damping(damping);

                LinearSpline spline(Vector3r(x, y, zTop), Vector3r(x, y, zBottom));
                const BeamEnds ends = engine.createBeam(spline, BeamDesc(BeamCrossSection::round(d * (real_t)0.5)).springs(springs).segments(segments).props(RigidProps().density((real_t)850.0)));
                engine.makeStatic(ends.root);
                const Vector3r pos = engine.getPose(ends.tip).position();
                auto weight = engine.addRigidBody(SphereShape(spacing * 0.25), BodyState().position(pos), RigidProps().density((real_t)200.0));
                engine.addFixed(ends.tip, weight);

                engine.disableCollision(ends.root, m_topCube);
            }
        }

        const Vector3r combHalfExtents((real_t)0.014, (real_t)0.18, (real_t)0.024);
        const Vector3r combStart((real_t)-0.20, (real_t)0.0, zBottom + (real_t)0.08);

        m_combCube = engine.addRigidBody(CubeShape(combHalfExtents), BodyState().position(combStart), RigidProps().mass((real_t)45.0));

        // Velocity 0.5 sin(t) along x, prescribed through the pose.
        engine.makeStatic(m_combCube);
        engine.addTrajectory(m_combCube, [combStart](real_t t) -> TrajectoryPose {
            return TrajectoryPose{combStart + Vector3r((real_t)0.5 * ((real_t)1 - std::cos(t)), 0, 0), Quaternion4r::Identity()};
        });
    }

   private:
    entt::entity m_topCube{entt::null};
    entt::entity m_combCube{entt::null};
};
