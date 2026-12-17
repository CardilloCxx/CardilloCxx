#pragma once

#include "../SceneBase.hpp"

#include <algorithm>
#include <array>
#include <memory>
#include <string>
#include <vector>

#include <cardillo/misc/spline.hpp>

using namespace cardillo;

class TennisScene : public SceneBase {
   public:
    const char* sceneName() const override { return "tennis"; }

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;
        using namespace misc;

        engine.setGravity(Vector3r(-9.81, 0, 0));

        // ── Frame geometry ────────────────────────────────────────────────────
        const real_t frameHalfX = (real_t)0.010;
        const real_t innerHalfY = (real_t)0.130;
        const real_t innerHalfZ = (real_t)0.130;
        const real_t frameBar = (real_t)0.008;

        const Vector3r topBottomHalf(frameHalfX, innerHalfY + frameBar, frameBar);
        const Vector3r sideHalf(frameHalfX, frameBar, innerHalfZ);

        const Vector3r topPos((real_t)0.0, (real_t)0.0, innerHalfZ + frameBar);
        const Vector3r bottomPos((real_t)0.0, (real_t)0.0, -(innerHalfZ + frameBar));
        const Vector3r leftPos((real_t)0.0, -(innerHalfY + frameBar), (real_t)0.0);
        const Vector3r rightPos((real_t)0.0, (innerHalfY + frameBar), (real_t)0.0);

        const RigidProps frameProps = RigidProps().density((real_t)650.0);
        const entt::entity frameTop = engine.addRigidBody(CubeShape(topBottomHalf), BodyState().position(topPos), frameProps);
        const entt::entity frameBottom = engine.addRigidBody(CubeShape(topBottomHalf), BodyState().position(bottomPos), frameProps);
        const entt::entity frameLeft = engine.addRigidBody(CubeShape(sideHalf), BodyState().position(leftPos), frameProps);
        const entt::entity frameRight = engine.addRigidBody(CubeShape(sideHalf), BodyState().position(rightPos), frameProps);

        const Vector3r handleHalf((real_t)0.012, (real_t)0.018, (real_t)0.140);
        const Vector3r handlePos((real_t)0.0, (real_t)0.0, -(innerHalfZ + (real_t)2.0 * frameBar + handleHalf.z()));
        const entt::entity handle = engine.addRigidBody(CubeShape(handleHalf), BodyState().position(handlePos), RigidProps().density((real_t)520.0));

        const std::array<entt::entity, 4> frameBars{frameTop, frameBottom, frameLeft, frameRight};
        for (size_t i = 0; i < frameBars.size(); ++i) {
            engine.addFixed(frameBars[i], handle, FixedParams().noCollision());
            for (size_t j = i + 1; j < frameBars.size(); ++j) engine.disableCollision(frameBars[i], frameBars[j]);
        }

        // Elastic grip: the handle is held in the inertial frame by translational and rotational springs
        engine.addJoint(handle, entt::null, JointFrame(handle),
                        JointParams().translationStiffness(Vector3r::Constant((real_t)250000.0)).rotationStiffness(Vector3r::Constant((real_t)45000.0)));

        // ── String grid ───────────────────────────────────────────────────────
        const int totalMains = 18;
        const int totalCrosses = 21;
        const int trimEdge = 1;

        const real_t stringRadius = (real_t)0.000625;  // 1.25 mm gauge

        // zigAmp: each layer offsets by exactly 1× radius so capsule surfaces
        // just touch (total separation = 2r = 1 diameter). No extra factor needed.
        const real_t zigAmp = stringRadius * 0.5;

        const real_t yMin = -innerHalfY;
        const real_t yMax = innerHalfY;
        const real_t zMin = -innerHalfZ;
        const real_t zMax = innerHalfZ;

        const auto lerp = [](real_t a, real_t b, real_t t) { return a + (b - a) * t; };

        // Crossing positions — shared between both layers.
        std::vector<real_t> mainY(totalMains);
        for (int col = 0; col < totalMains; ++col) mainY[col] = lerp(yMin, yMax, (real_t)col / (real_t)(totalMains - 1));

        std::vector<real_t> crossZ(totalCrosses);
        for (int row = 0; row < totalCrosses; ++row) crossZ[row] = lerp(zMin, zMax, (real_t)row / (real_t)(totalCrosses - 1));

        const auto stringSection = BeamCrossSection::round(stringRadius);
        const BeamDesc stringDesc = BeamDesc(stringSection)
                                        .springs(BeamSprings::fromMaterial((real_t)5.0e10, (real_t)0.35)
                                                     .damping((real_t)0.0005)
                                                     .relaxedInInitialConfiguration()
                                                     .withAxialPretension((real_t)0.0025))  // About 10 um shortening per element
                                        .segments(64)
                                        .props(RigidProps().density((real_t)1200.0));

        auto buildPolylineBeam = [&](const std::vector<Vector3r>& pts, entt::entity attachA, entt::entity attachB, const std::string& /*tag*/) {
            std::vector<std::unique_ptr<LinearSpline>> ownedParts;
            std::vector<const SplinePattern*> parts;
            ownedParts.reserve(pts.size());
            parts.reserve(pts.size());
            for (size_t i = 1; i < pts.size(); ++i) {
                if ((pts[i] - pts[i - 1]).norm() <= (real_t)1e-10) continue;
                ownedParts.push_back(std::make_unique<LinearSpline>(pts[i - 1], pts[i]));
                parts.push_back(ownedParts.back().get());
            }
            if (parts.empty()) return;
            const BeamEnds ends = engine.createBeams(parts, stringDesc);
            if (ends.root != entt::null) engine.addFixed(ends.root, attachA, FixedParams().noCollision());
            if (ends.tip != entt::null) engine.addFixed(ends.tip, attachB, FixedParams().noCollision());
        };

        // ── Main strings: run along Z, fixed Y ───────────────────────────────

        const real_t halfGapZ = 0;
        const real_t halfGapY = 0;

        for (int col = 0; col < totalMains; ++col) {
            if (col < trimEdge || col >= totalMains - trimEdge) continue;

            const real_t y = mainY[col];

            std::vector<Vector3r> pts;
            pts.reserve(totalCrosses + 4);

            // Anchor + approach: both at x=0, horizontally level with the frame face
            pts.push_back(Vector3r((real_t)0.0, y, crossZ[0] - halfGapZ));

            // One node per crossing — direct alternating ±zigAmp, no midpoints
            for (int row = 0; row < totalCrosses; ++row) {
                const int sign = ((col + row) % 2 == 0) ? 1 : -1;
                pts.push_back(Vector3r(zigAmp * (real_t)sign, y, crossZ[row]));
            }

            // Runout + anchor: mirror of approach
            pts.push_back(Vector3r((real_t)0.0, y, crossZ[totalCrosses - 1] + halfGapZ));

            buildPolylineBeam(pts, frameBottom, frameTop, "string_v_" + std::to_string(col));
        }

        // ── Cross strings: run along Y, fixed Z ──────────────────────────────
        // Mirror of above. Parity +1 so crosses are always on the opposite X
        // side from mains at each crossing → genuine over/under weave.

        for (int row = 0; row < totalCrosses; ++row) {
            if (row < trimEdge || row >= totalCrosses - trimEdge) continue;

            const real_t z = crossZ[row];

            std::vector<Vector3r> pts;
            pts.reserve(totalMains + 4);

            pts.push_back(Vector3r((real_t)0.0, mainY[0] - halfGapY, z));

            for (int col = 0; col < totalMains; ++col) {
                const int sign = ((col + row + 1) % 2 == 0) ? 1 : -1;
                pts.push_back(Vector3r(zigAmp * (real_t)sign, mainY[col], z));
            }

            pts.push_back(Vector3r((real_t)0.0, mainY[totalMains - 1] + halfGapY, z));

            buildPolylineBeam(pts, frameLeft, frameRight, "string_h_" + std::to_string(row));
        }

        // ── Tennis ball ───────────────────────────────────────────────────────
        const BodyState ballState = BodyState().position(Vector3r((real_t)-0.05, (real_t)0.0, (real_t)0.0)).velocity(Vector3r((real_t)7.0, (real_t)0.0, (real_t)0.0));
        // engine.addSoftBody(SoftBodyDesc("res/meshes/sphere.obj").stiffness((real_t)1.0e5).damping((real_t)0.05).state(ballState).mass((real_t)0.057).nodeRadius((real_t)0.005));
        engine.addRigidBody(SphereShape((real_t)0.033), ballState, RigidProps().density((real_t)800.0));
    }
};