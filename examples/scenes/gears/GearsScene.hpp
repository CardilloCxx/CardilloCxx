#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>
#include <cmath>

using namespace cardillo;

// Gears scene.
class GearsScene : public SceneBase {
public:
    const char* sceneName() const override { return "gears"; }
    GearsScene() = default;
    ~GearsScene() = default;

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;

        const auto floor = engine.addStaticBody(CubeShape{Vector3r{5, 5, 1}}, BodyState().position(Vector3r{0, 0, -1.0}));

        // Gear from res/meshes/<mesh> with its center of mass at I_r_OC
        const RigidProps gearProps = RigidProps().density(5000.0);
        const auto addGear = [&](const std::string& mesh, const Vector3r& I_r_OC) {
            return engine.addRigidBody(MeshShape(std::string(CARDILLO_SOURCE_DIR) + "/res/meshes/" + mesh).scale(Vector3r(0.01, 0.01, 0.01)), BodyState().position(I_r_OC), gearProps);
        };
        // Hinge between floor and gear through the point B_r_CJ of the gear, about B_axis (both body basis)
        const auto hinge = [&](entt::entity gear, const Vector3r& B_r_CJ, const Vector3r& B_axis, const HingeParams& params = HingeParams()) {
            engine.addHinge(floor, gear, JointFrame::fromAxis(B_r_CJ, B_axis, gear), params);
        };
        const auto inertialToBody = [&](entt::entity gear, const Vector3r& I_v) { return engine.getPose(gear).inertialVectorToBody(I_v); };

        // gear system 1
        m_gear1 = addGear("gears2/gear1.obj", Vector3r::Zero());
        hinge(m_gear1, Vector3r::Zero(), Vector3r::UnitZ());
        const auto gear2 = addGear("gears2/gear2.obj", Vector3r::Zero());
        hinge(gear2, Vector3r::Zero(), Vector3r::UnitZ());

        // gear system 2
        const auto gear3 = addGear("gears3/gear1.obj", Vector3r{1, 0, 0});
        hinge(gear3, Vector3r::Zero(), inertialToBody(gear3, Vector3r::UnitY()));
        m_gear4 = addGear("gears3/gear2.obj", Vector3r{1, 0, 0});
        hinge(m_gear4, Vector3r::Zero(), Vector3r::UnitZ());

        // gear system 3
        m_gear5 = addGear("gears4/gear1.obj", Vector3r{-1, 0, 0});
        hinge(m_gear5, inertialToBody(m_gear5, Vector3r(-0.055, -0.055, 0)), Vector3r::UnitZ());
        const auto gear6 = addGear("gears4/gear2.obj", Vector3r{-1, 0, 0});
        hinge(gear6, inertialToBody(gear6, Vector3r(-0.05, 0.05, 0)), Vector3r::UnitZ());

        // gear system 4
        const auto gear7 = addGear("gears5/gear1.obj", Vector3r{0, 1, 0});
        hinge(gear7, inertialToBody(gear7, Vector3r(-0.015, 0.07, 0)), Vector3r::UnitZ(), HingeParams().axisStiffness(50).axisDamping(1));
        m_gear8 = addGear("gears5/gear2.obj", Vector3r{0, 1, 0});
        hinge(m_gear8, Vector3r::Zero(), Vector3r::UnitZ());

        // gear system 5
        const auto gear10 = addGear("gears6/gear1.obj", Vector3r{0, -1, 0});
        hinge(gear10, Vector3r::Zero(), Vector3r::UnitZ());
        m_gear9 = addGear("gears6/gear2.obj", Vector3r{0, -1, 0});
        hinge(m_gear9, Vector3r::Zero(), Vector3r::UnitZ());

        // gear system 6
        m_gear10 = addGear("gears7/gear1.obj", Vector3r{1, 1, 0});
        hinge(m_gear10, Vector3r::Zero(), Vector3r::UnitZ());
        const auto gear11 = addGear("gears7/gear2.obj", Vector3r{1, 1, 0});
        hinge(gear11, Vector3r::Zero(), Vector3r::UnitZ());

        // gear system 7
        m_gear12 = addGear("gears8/gear1.obj", Vector3r{1, -1, 0});
        hinge(m_gear12, inertialToBody(m_gear12, Vector3r(0.022, -0.012, 0)), Vector3r::UnitZ());
        const auto gear13 = addGear("gears8/gear2.obj", Vector3r{1, -1, 0});
        hinge(gear13, inertialToBody(gear13, Vector3r(-0.019, 0.01, 0)), Vector3r::UnitZ());
    }

    void updateScene(PhysicsEngine& engine, real_t /*t*/) override {
        engine.applyMoment(m_gear1, Vector3r(0.0, 0.0, 5.0), Basis::Body);
        engine.applyMoment(m_gear4, Vector3r(0.0, 0.0, 5.0), Basis::Body);
        engine.applyMoment(m_gear5, Vector3r(0.0, 0.0, 5.0), Basis::Body);
        engine.applyMoment(m_gear8, Vector3r(0.0, 0.0, 5.0), Basis::Body);
        engine.applyMoment(m_gear9, Vector3r(0.0, 0.0, 5.0), Basis::Body);
        engine.applyMoment(m_gear10, Vector3r(0.0, 0.0, 5.0), Basis::Body);
        engine.applyMoment(m_gear12, Vector3r(0.0, 0.0, 10.0), Basis::Body);
    }

    private:
        entt::entity m_gear1 = {entt::null};
        entt::entity m_gear4 = {entt::null};
        entt::entity m_gear5 = {entt::null};
        entt::entity m_gear8 = {entt::null};
        entt::entity m_gear9 = {entt::null};
        entt::entity m_gear10 = {entt::null};
        entt::entity m_gear12 = {entt::null};
};
