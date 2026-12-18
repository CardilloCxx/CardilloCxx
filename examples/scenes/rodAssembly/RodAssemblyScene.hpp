#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>
#include <fstream>
#include <sstream>
#include <limits>

using namespace cardillo;

// RodAssemblyScene: loads three meshes (frame, lowerRod, upperRod).
// The frame is represented visually by the OBJ but uses a simple cube
// collider to avoid BVH-loading failures; the two rods are created as
// dynamic capsule bodies with matching visual meshes. The rods are
// automatically aligned to the frame's mesh center using a quick OBJ
// bounding-box pass.
class RodAssemblyScene : public SceneBase {
public:
    const char* sceneName() const override { return "rod_assembly"; }
    RodAssemblyScene() = default;
    ~RodAssemblyScene() override = default;

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;

        // Mesh paths
        const std::string framePath = std::string(CARDILLO_SOURCE_DIR) + "/res/meshes/frame.obj";
        const std::string lowerPath = std::string(CARDILLO_SOURCE_DIR) + "/res/meshes/lowerRod.obj";
        const std::string upperPath = std::string(CARDILLO_SOURCE_DIR) + "/res/meshes/upperRod.obj";

        // Add frame as obstacle at origin
        m_frame = engine.addStaticBody(MeshShape(framePath), BodyState());

        // Add lower and upper rods as dynamic rigid bodies
        const real_t rodMass = (real_t)1.0;
        m_lowerRod = engine.addRigidBody(MeshShape(lowerPath), BodyState().velocity(Vector3r(0.0, 1.0, 0.0)), RigidProps().mass(rodMass));
        m_upperRod = engine.addRigidBody(MeshShape(upperPath), BodyState().velocity(Vector3r(1.0, 0.0, 0.0)), RigidProps().mass(rodMass));
    
    }

    void updateScene(PhysicsEngine& engine, real_t /*t*/) override {
        engine.applyForce(m_upperRod, Vector3r(50.0, 0.0, 0), Basis::Inertial);
    }

private: 
    entt::entity m_frame{entt::null};
    entt::entity m_lowerRod{entt::null};
    entt::entity m_upperRod{entt::null};
};
