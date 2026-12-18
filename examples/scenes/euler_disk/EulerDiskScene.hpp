#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>

using namespace cardillo;

// Euler disk scene: approximate a spinning coin/cylinder on a plane using a
// short capsule (cylinder with rounded ends). The body is given a high
// initial spin and a slight tilt so it precesses on the plane.
class EulerDiskScene : public SceneBase {
public:
    EulerDiskScene() = default;
    ~EulerDiskScene() override = default;

    const char* sceneName() const override { return "euler_disk"; }

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;

        // Ground plane
        engine.addStaticBody(CubeShape(Vector3r(1, 1, 0.1)), BodyState().position(Vector3r(0, 0, -0.1)));

        // Cylinder approximation
        const real_t radius = (real_t)0.05;      // 5 cm radius
        const real_t halfLength = (real_t)0.01; // thin disk (2 cm thick)
        const real_t mass = (real_t)0.25;

        // Slight tilt so the disk contacts the plane at an edge and can precess
        const real_t tilt = (real_t) M_PI_2 + 0.4; // radians
        Quaternion4r q = Quaternion4r(Eigen::AngleAxis<real_t>(tilt, Vector3r::UnitX()));

        const BodyState state = BodyState()
                                    .position(Vector3r(0.0, 0.0, radius + (real_t)0.001))
                                    .orientation(q)
                                    .angularVelocity(Vector3r((real_t)0.0, (real_t)0.0, (real_t)50.0), Basis::Inertial);  // spin about the inertial z-axis
        entt::entity e = engine.addRigidBody(CylinderShape(radius, halfLength), state, RigidProps().mass(mass));
        engine.track(e, "euler_disk_cylinder");
    }
};
