#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>
#include <cmath>

using namespace cardillo;

// Gears scene.
class PendulumScene : public SceneBase {
public:
    const char* sceneName() const override { return "pendulum"; }
    PendulumScene() = default;
    ~PendulumScene() = default;

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;
        using namespace misc;

        // floor 
        auto floor = engine.addStaticBody(CubeShape{Vector3r{5, 5, 0.1}}, BodyState().position(Vector3r{0, 0, -3.5}));

        // capsule 1
        const real_t phi1 = M_PI / 2;
        const real_t mass1 = 1.0;
        const real_t l1 = 1.0;
        const real_t thickness1 = 0.2;
        auto capsule1 = engine.addRigidBody(CapsuleShape(thickness1 * 0.5, l1), BodyState().position(Vector3r(l1, 0.0, 0.0)).orientation(Quaternion4r(AngleAxis3r(phi1, Vector3r::UnitY()))),
                                            RigidProps().mass(mass1));

        // capsule 2
        const real_t phi2 = M_PI / 2;
        const real_t mass2 = 1.0;
        const real_t l2 = 1.0;
        const real_t thickness2 = 0.1;
        auto capsule2 = engine.addRigidBody(CapsuleShape(thickness2 * 0.5, l2), BodyState().position(Vector3r(2 * l1 + l2, 0.0, 0.0)).orientation(Quaternion4r(AngleAxis3r(phi2, Vector3r::UnitY()))),
                                            RigidProps().mass(mass2));

        // hinge origin <> capsule1
        Vector3r k_axis1 = Vector3r::Constant(std::numeric_limits<real_t>::max());
        k_axis1(2) = 1e-1; // small stiffness on y-axis
        Vector3r d_axis1 = Vector3r::Zero(); // no damping
        engine.addJoint(floor, capsule1, JointFrame(Vector3r::Zero()),
                        JointParams().translationStiffness(Vector3r::Constant(std::numeric_limits<real_t>::max())).rotationStiffness(k_axis1).rotationDamping(d_axis1));

        // hinge capsule1 <> capsule2, which do not collide
        Vector3r k_axis2 = Vector3r::Constant(std::numeric_limits<real_t>::max());
        k_axis2(2) = 1e2; // moderate stiffness on y-axis
        Vector3r d_axis2 = Vector3r::Zero();
        // d_axis2(2) = 1e-3; // small stiffness on y-axis
        engine.addJoint(capsule1, capsule2, JointFrame(Vector3r(2 * l1, 0, 0)),
                        JointParams().translationStiffness(Vector3r::Constant(std::numeric_limits<real_t>::max())).rotationStiffness(k_axis2).rotationDamping(d_axis2).noCollision());
    }

    // void updateScene(PhysicsEngine& engine, real_t t) override {
    //     sys.applyMoment(m_gear1, Vector3r(0.0, 0.0, 5.0), Basis::Body);
    //     sys.applyMoment(m_gear4, Vector3r(0.0, 0.0, 5.0), Basis::Body);
    //     sys.applyMoment(m_gear5, Vector3r(0.0, 0.0, 5.0), Basis::Body);
    //     sys.applyMoment(m_gear8, Vector3r(0.0, 0.0, 5.0), Basis::Body);
    //     sys.applyMoment(m_gear9, Vector3r(0.0, 0.0, 5.0), Basis::Body);
    //     sys.applyMoment(m_gear10, Vector3r(0.0, 0.0, 5.0), Basis::Body);
    //     sys.applyMoment(m_gear12, Vector3r(0.0, 0.0, 10.0), Basis::Body);
    // }

    // private:
    //     entt::entity m_gear1 = {entt::null};
    //     entt::entity m_gear4 = {entt::null};
    //     entt::entity m_gear5 = {entt::null};
    //     entt::entity m_gear8 = {entt::null};
    //     entt::entity m_gear9 = {entt::null};
    //     entt::entity m_gear10 = {entt::null};
    //     entt::entity m_gear12 = {entt::null};
};
