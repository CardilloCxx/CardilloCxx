#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>
#include <cmath>

using namespace cardillo;

// Gears scene.
class DoublePendulumScene : public SceneBase {
public:
    const char* sceneName() const override { return "double_pendulum"; }
    DoublePendulumScene() = default;
    ~DoublePendulumScene() = default;

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;
        using namespace misc;

        real_t density = 7750.0; // kg/m^3

        // base link
        m_base = engine.addStaticBody(MeshShape(std::string(CARDILLO_SOURCE_DIR) + "/res/meshes/double_pendulum/base_link.stl"), BodyState());

        // first rigid body
        m_rb1 = engine.addRigidBody(
            MeshShape(std::string(CARDILLO_SOURCE_DIR) + "/res/meshes/double_pendulum/link1.stl"),
            // When using meshes the actually position and orientation differ 
            // to values passed here, as the mesh COM and principal axes are 
            // used. The passed values are passsed are offset from the model 
            // origin, when passing zeroes the model appears exactly where it 
            // is in the model, yet the COM may not be zero. 
            BodyState()
                .position(Vector3r{0.007, 0.0, 0.035})                              // initial position
                .orientation(Quaternion4r{AngleAxis3r(-M_PI / 2, Vector3r::UnitX())}),  // initial orientation
            RigidProps().density(density));

        // revolute joint between base and first rigid body, which do not collide
        engine.addHinge(m_base, m_rb1,
                        JointFrame::fromAxis(Vector3r(0.02, 0.0002, 0.0349),  // Position of the joint (inertial basis)
                                             Vector3r::UnitX()),              // Axis of the joint (inertial basis)
                        HingeParams().noCollision());

        // second rigid body
        m_rb2 = engine.addRigidBody(
            MeshShape(std::string(CARDILLO_SOURCE_DIR) + "/res/meshes/double_pendulum/link2.stl"),
            BodyState()
                .position(Vector3r{0.007, 0.1, 0.04 - 0.004})                                        // initial position
                .orientation(Quaternion4r{Eigen::AngleAxis<real_t>(-M_PI / 2, Vector3r::UnitX())}),  // initial orientation
            RigidProps().density(density));

        // revolute joint between first and second rigid body, which do not collide
        engine.addHinge(m_rb1, m_rb2,
                        JointFrame::fromAxis(Vector3r(0.0058, 0.0991, 0.0344),  // Position of the joint (inertial basis)
                                             Vector3r::UnitX()),                // Axis of the joint (inertial basis)
                        HingeParams().noCollision());

        // // optionally disable collision between second rigid body and base
        // engine.disableCollision(m_base, m_rb2);
    }

    private:
        entt::entity m_base = {entt::null};
        entt::entity m_rb1 = {entt::null};
        entt::entity m_rb2 = {entt::null};
};
