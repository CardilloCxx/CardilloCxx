#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

using namespace cardillo;

// Joint test scene: parts attached to a tumbling cube by fixed, translational, rotational and hinge
// joints, a double pendulum of hinged spheres and levers on torsional hinge springs.
class ConstraintTestScene : public SceneBase {
public:
    const char* sceneName() const override { return "constraint_test"; }
    ConstraintTestScene() = default;
    ~ConstraintTestScene() = default;

    void populate(PhysicsEngine& engine) override {
        const real_t inf = std::numeric_limits<real_t>::infinity();
        const RigidProps props = RigidProps().density(2500.0);

        // Floor (static)
        auto floor = engine.addStaticBody(CubeShape(Vector3r(15.0, 15.0, 0.1)), BodyState().position(Vector3r(0, 0, -0.1)));
        const real_t cubeHalfExt = 0.5;

        // Heavy tumbling cube carrying the attached parts below; gravity on it is compensated in updateScene
        m_cube = engine.addRigidBody(CubeShape(Vector3r(cubeHalfExt, cubeHalfExt, cubeHalfExt)),
                                     BodyState().position(Vector3r(0, 0, 4)).orientation(Quaternion4r::UnitRandom()).angularVelocity(Vector3r(1, 0.2, 0.3)),
                                     RigidProps().mass(1e10));

        // Cube of the given half extent at R_r_RC relative to the center of mass and basis of parent R, moving rigidly with it
        const auto addAttached = [&](const Vector3r& halfExtents, entt::entity parent, const Vector3r& R_r_RC) {
            return engine.addRigidBody(CubeShape(halfExtents), BodyState().relativeTo(parent).position(R_r_RC), props);
        };
        const Vector3r smallCube = Vector3r::Constant(0.05);
        const real_t corner = cubeHalfExt + 0.05;

        // small cube fixed to the cube
        auto cube2 = addAttached(smallCube, m_cube, Vector3r(corner, corner, corner));
        engine.addFixed(m_cube, cube2, FixedParams().noCollision());

        // small cubes on springs along one joint axis, rigid along the other two
        auto cube3 = addAttached(smallCube, m_cube, Vector3r(-corner, corner, corner));
        engine.addTranslational(m_cube, cube3, JointFrame(cube3), TranslationalParams().stiffness(Vector3r(inf, inf, 1000)).noCollision());

        auto cube4 = addAttached(smallCube, m_cube, Vector3r(-corner, -corner, corner));
        engine.addTranslational(m_cube, cube4, JointFrame(cube4), TranslationalParams().stiffness(Vector3r(inf, 1000, inf)).noCollision());

        auto cube5 = addAttached(smallCube, m_cube, Vector3r(corner, -corner, corner));
        engine.addTranslational(m_cube, cube5, JointFrame(cube5), TranslationalParams().stiffness(Vector3r(1000, inf, inf)).noCollision());

        // small cube on a ball joint at the cube's corner
        auto cube6 = addAttached(smallCube, m_cube, Vector3r(corner, corner, -corner));
        engine.addTranslational(m_cube, cube6, JointFrame(Vector3r(cubeHalfExt, cubeHalfExt, -cubeHalfExt), Matrix33r::Identity(), m_cube));

        // plate hinged on top of the cube, carrying a fixed small cube
        auto plate = addAttached(Vector3r(0.3, 0.3, 0.02), m_cube, Vector3r(0, 0, cubeHalfExt + 0.02 + 0.05));
        engine.addHinge(m_cube, plate, JointFrame::fromAxis(Vector3r::Zero(), Vector3r::UnitZ(), plate));

        auto cube7 = addAttached(smallCube, plate, Vector3r(0.2, 0.2, 0.05));
        engine.addFixed(plate, cube7, FixedParams().noCollision());

        // walls of a box on the +x face of the cube
        const real_t wallHeight = 0.05;
        const real_t wallLength = 0.45;
        const real_t wallThickness = 0.01;
        const Vector3r wallXY(wallHeight, wallLength, wallThickness);
        const Vector3r wallXZ(wallHeight, wallThickness, wallLength);
        for (const auto& [halfExtents, R_r_RC] : std::array<std::pair<Vector3r, Vector3r>, 4>{{{wallXY, Vector3r(cubeHalfExt + wallHeight, 0, wallLength)},
                                                                                              {wallXY, Vector3r(cubeHalfExt + wallHeight, 0, -wallLength)},
                                                                                              {wallXZ, Vector3r(cubeHalfExt + wallHeight, wallLength, 0)},
                                                                                              {wallXZ, Vector3r(cubeHalfExt + 0.05, -wallLength, 0)}}}) {
            engine.addFixed(m_cube, addAttached(halfExtents, m_cube, R_r_RC), FixedParams().noCollision());
        }

        // small cube sliding in the box: rigid along the joint x-axis, springs along y and z, no rotation
        auto cube8 = addAttached(smallCube, m_cube, Vector3r(corner + 0.01, 0, 0));
        engine.addTranslational(m_cube, cube8, JointFrame(cube8), TranslationalParams().stiffness(Vector3r(inf, 100, 100)));
        engine.addRotational(m_cube, cube8, JointFrame(cube8), RotationalParams().noCollision());

        // -----------------------------------------------------------------
        // Double pendulum built from three spheres
        // -----------------------------------------------------------------

        const real_t sphereRadius = 0.00005;

        // Top sphere: static, acts as fixed anchor
        auto topSphere = engine.addStaticBody(SphereShape(sphereRadius), BodyState().position(Vector3r(-1.0, 0.0, 2.5)));

        // Pendulum masses
        auto midSphere = engine.addRigidBody(SphereShape(sphereRadius), BodyState().position(Vector3r(-1.0, 0.0, 2.2)).velocity(Vector3r(1.0, 0.0, 0.0)), RigidProps().mass(1.0));
        auto bottomSphere = engine.addRigidBody(SphereShape(sphereRadius), BodyState().position(Vector3r(-1.0, 0.0, 1.9)).velocity(Vector3r(-4.0, 0.0, 0.0)), RigidProps().mass(1.0));

        // Hinges about the y-axis through the center of the upper sphere
        engine.addHinge(topSphere, midSphere, JointFrame::fromAxis(Vector3r::Zero(), Vector3r::UnitY(), topSphere), HingeParams().noCollision());
        engine.addHinge(midSphere, bottomSphere, JointFrame::fromAxis(Vector3r::Zero(), Vector3r::UnitY(), midSphere), HingeParams().noCollision());
        engine.disableCollision(topSphere, bottomSphere);

        // -------------------------------------------------------------
        // Levers hinged to the floor with torsional springs of different stiffness
        // -------------------------------------------------------------

        // Lever at I_r_OC, hinged to the floor about its z-axis through B_r_CJ (lever's basis)
        const auto addLever = [&](const Vector3r& I_r_OC, const Vector3r& B_r_CJ, real_t K_axis) {
            const entt::entity lever = engine.addRigidBody(CubeShape(Vector3r(0.4, 0.05, 0.02)), BodyState().position(I_r_OC), props);
            engine.addHinge(floor, lever, JointFrame::fromAxis(B_r_CJ, Vector3r::UnitZ(), lever), HingeParams().axisStiffness(K_axis));
            return lever;
        };
        // hinged at the left end
        m_lever_1 = addLever(Vector3r(-1.5, 1.0, 0.2), Vector3r(-0.4, 0.0, 0.0), 1e0);
        m_lever_2 = addLever(Vector3r(-1.5, -1.0, 0.2), Vector3r(-0.4, 0.0, 0.0), 2e0);
        // hinged at the center
        m_lever_3 = addLever(Vector3r(-1.5, 3.0, 0.2), Vector3r::Zero(), 1e0);
        m_lever_4 = addLever(Vector3r(-1.5, -3.0, 0.2), Vector3r::Zero(), 2e0);
    }

    void updateScene(PhysicsEngine& engine, real_t /*t*/) override {
        const Vector3r torque(0.0, 0.0, 5.0);

        engine.applyMoment(m_lever_1, torque, Basis::Body);
        engine.applyMoment(m_lever_2, torque, Basis::Body);
        engine.applyMoment(m_lever_3, torque, Basis::Body);
        engine.applyMoment(m_lever_4, torque, Basis::Body);

        engine.applyForce(m_cube, 1e10 * Vector3r(0,0,9.81), Basis::Inertial);  // counteract gravity
    }

    private:
        entt::entity m_cube{entt::null};
        entt::entity m_lever_1{entt::null};
        entt::entity m_lever_2{entt::null};
        entt::entity m_lever_3{entt::null};
        entt::entity m_lever_4{entt::null};
};
