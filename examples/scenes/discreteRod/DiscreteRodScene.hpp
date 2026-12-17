#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>
#include <cmath>
#include <vector>
#include <algorithm>

using namespace cardillo;

// Interlocking half-circles scene with attached rods
class DiscreteRodScene : public SceneBase {
public:
    const char* sceneName() const override { return "discrete_rod"; }
    DiscreteRodScene() = default;
    ~DiscreteRodScene() = default;

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;
        using namespace misc;
        // Simple ground
        engine.addStaticBody(CubeShape(Vector3r(15.0, 15.0, 0.1)), BodyState().position(Vector3r(0, 0, -0.1)));

        // Common material/geometry
        const size_t seg_arc = 160;         // smooth semicircles
        const real_t radius = (real_t)0.8;  // D radius
        const real_t density = (real_t)600;
        const real_t E = (real_t)5e7;
        const real_t nu = (real_t)0.3;
        const auto section = BeamCrossSection::round((real_t)0.01);
        const BeamDesc arcDesc = BeamDesc(section).springs(BeamSprings::fromMaterial(E, nu)).segments(seg_arc).props(RigidProps().density(density));

        // Center height and layout
        const Vector3r C(0, 0, (real_t)1.5);

        // Create two rigid rods (the straight sides of the Ds), very heavy
        const Vector3r halfExtents((real_t)0.03, radius * 1.1, (real_t)0.03); // length 2R along Y
        m_leftRod = engine.addRigidBody(CubeShape(halfExtents),
                                        BodyState().position(Vector3r(C.x() - radius * 0.8, 0, C.z())).orientation(Quaternion4r(Eigen::AngleAxis<real_t>((real_t)M_PI, Vector3r::UnitY()))),
                                        RigidProps().mass((real_t)1e10));
        m_rightRod = engine.addRigidBody(CubeShape(halfExtents),
                                         BodyState().position(Vector3r(C.x() + radius * 0.8, 0, C.z())).orientation(Quaternion4r(Eigen::AngleAxis<real_t>((real_t)0.5 * M_PI, Vector3r::UnitX()))),
                                         RigidProps().mass((real_t)1e10));

        // Build two half-circles in the XY-plane (normal Z), opening right and left
        const real_t thetaSpan = (real_t)M_PI;
        CircleSpline arc(Vector3r::Zero(), radius, Vector3r::UnitZ(), Vector3r::UnitX(), (real_t)(0.5*M_PI), thetaSpan);

        const BeamEnds arcRightEnds = engine.createBeam(arc, BeamDesc(arcDesc).state(BodyState().relativeTo(m_leftRod).position(Vector3r(-halfExtents.x(), 0, 0))));
        const BeamEnds arcLeftEnds = engine.createBeam(arc, BeamDesc(arcDesc).state(BodyState().relativeTo(m_rightRod).position(Vector3r(-halfExtents.x(), 0, 0))));

        // Attach semicircle endpoints to corresponding rods to form two Ds
        engine.addFixed(m_leftRod, arcRightEnds.root, FixedParams().noCollision());
        engine.addFixed(m_leftRod, arcRightEnds.tip, FixedParams().noCollision());

        engine.addFixed(m_rightRod, arcLeftEnds.root, FixedParams().noCollision());
        engine.addFixed(m_rightRod, arcLeftEnds.tip, FixedParams().noCollision());

        // Kinematically driven rods: they move apart along -x/+x with 0.5 m/s and rotate with 1 rad/s
        // about their body x-axis.
        const real_t v_sep = (real_t)0.5;
        const real_t omega = (real_t)1.0;
        for (auto [rod, sign] : {std::pair<entt::entity, real_t>{m_leftRod, (real_t)-1}, {m_rightRod, (real_t)1}}) {
            const Pose pose0 = engine.getPose(rod);
            const Vector3r p0 = pose0.position();
            const Quaternion4r q0 = pose0.quaternion();
            engine.makeStatic(rod);
            engine.addTrajectory(rod, [=](real_t t) -> TrajectoryPose {
                return TrajectoryPose{p0 + Vector3r(sign * v_sep * t, 0, 0), q0 * Quaternion4r(Eigen::AngleAxis<real_t>(omega * t, Vector3r::UnitX()))};
            });
        }
    }


    private:
        entt::entity m_leftRod{entt::null};
        entt::entity m_rightRod{entt::null};
};