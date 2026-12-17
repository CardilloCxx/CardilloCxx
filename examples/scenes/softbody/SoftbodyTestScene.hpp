#pragma once

#include "../SceneBase.hpp"
#include <vector>

using namespace cardillo;

class SoftbodyTestScene : public SceneBase {
public:
    const char* sceneName() const override { return "softbody"; }
    SoftbodyTestScene() = default;
    ~SoftbodyTestScene() override = default;

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;

        engine.addStaticBody(PlaneShape(Vector3r(0, 0, 1), Vector3r(0, 1, 0), (real_t)15.0, (real_t)15.0), BodyState());

        // Load soft body from OBJ and place it 0.7 m above the floor (floor top at z = 0)
        const Quaternion4r orientation(Eigen::AngleAxis<real_t>(M_PI_2, Vector3r::UnitX()));
        engine.addSoftBody(SoftBodyDesc("res/meshes/teapot.obj")
                               .stiffness((real_t)200000.0)
                               .damping((real_t)3000.0)
                               .mass((real_t)2.0)  // distributed uniformly over the nodes
                               .state(BodyState().position(Vector3r(0.0, 0.0, 0.01)).orientation(orientation)));

        // Add a cube to crush the soft body
        engine.addRigidBody(CubeShape(Vector3r(0.2, 0.2, 0.2)), BodyState().position(Vector3r(0.0, 0.0, 2.5)), RigidProps().mass((real_t)100.0));
    }
};
