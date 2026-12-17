#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>
#include <cmath>

// SpherePacking scene (from collisions_demo.cpp logic)
class SpherePackingScene : public SceneBase {
public:
    const char* sceneName() const override { return "sphere_packing"; }
    SpherePackingScene() = default;
    ~SpherePackingScene() override = default;

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;

    // Ground plane (static)
        engine.addStaticBody(PlaneShape(Vector3r(0, 0, 1), Vector3r(0, 1, 0), (real_t)6.0, (real_t)6.0), BodyState());

        const real_t r = 0.075;
        const real_t dia = 2.0 * r;
        const int rows = 16; 
        const Vector3r base_center(0.0, 0.0, 0.0 + r);

        for (int k = 0; k < rows; ++k) {
            int n = rows - k;
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n - i; ++j) {
                    real_t x = (2.0 * i + (( j + k))) * r;
                    real_t y = std::sqrt(3.0) * (j + 1.0 / 3.0 * (k)) * r;
                    real_t z = std::sqrt(6.0) * 2.0 / 3.0 * k * r;
                    Vector3r pos = base_center + Vector3r(x, y, z);
                    Vector3r vel = Vector3r::Zero();
                    engine.addPointMass(1.0, pos, vel, r * 1.01);
                }
            }
        }

        // Add three walls around the base of the pyramid
        const real_t wall_thickness = 0.1;
        {
            const CubeShape wallShape(Vector3r((rows * dia) / 2.0 + r, wall_thickness / 2.0, (dia * std::sqrt(6.0)) / 3.0));
            const Vector3r wall1Center((rows * dia) / 2.0 - r, -wall_thickness / 2.0 - r, (dia * std::sqrt(6.0)) / 6.0);
            engine.addStaticBody(wallShape, BodyState().position(wall1Center).orientation(Quaternion4r(Eigen::AngleAxis<real_t>(0.0, Vector3r::UnitZ()))));

            Vector3r wall2Center = Vector3r((rows * dia) / 4.0 - r, (rows * dia * std::sqrt(3.0)) / 4.0 + wall_thickness / 2.0 + r, (dia * std::sqrt(6.0)) / 6.0);
            wall2Center -= Vector3r(std::cos(M_PI / 3.0) * 1.25 * r, std::sin(M_PI / 3.0) * 1.25 * r, 0.0);
            engine.addStaticBody(wallShape, BodyState().position(wall2Center).orientation(Quaternion4r(Eigen::AngleAxis<real_t>(M_PI / 3.0, Vector3r::UnitZ()))));

            Vector3r wall3Center = Vector3r((rows * dia) * 3.0 / 4.0 - r / 2.0, (rows * dia * std::sqrt(3.0)) / 4.0 - wall_thickness / 2.0 - r, (dia * std::sqrt(6.0)) / 6.0);
            wall3Center += Vector3r(std::cos(M_PI / 3.0) * r * 1.25, std::sin(M_PI / 3.0) * r * 1.25, 0.0);
            engine.addStaticBody(wallShape, BodyState().position(wall3Center).orientation(Quaternion4r(Eigen::AngleAxis<real_t>(-M_PI / 3.0, Vector3r::UnitZ()))));
        }

        // // Add a heavy point mass above to drop into pyramid
        // engine.addPointMass(10000.0, base_center + Vector3r(r * rows, rows * r / std::sqrt(3.0), 5.0), Vector3r(0.0, 0.0, -10.0), 10*r);

        // add cube that flies in from the side with rotation
        engine.addRigidBody(
            CubeShape{Vector3r(0.25, 0.25, 0.25)},
            BodyState().position(Vector3r(-2.0, 0.0, 1.25)).velocity(Vector3r(10.0, 0.0, 0.0)).angularVelocity(Vector3r(40.0, 10.0, 70.0)),
            RigidProps().density(2000.0));
    }
};
