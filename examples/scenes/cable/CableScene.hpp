#pragma once

#include <Eigen/Geometry>
#include <cmath>
#include <algorithm>
#include <optional>
#include <vector>
#include "../SceneBase.hpp"
#include <cardillo/misc/spline.hpp>

using namespace cardillo;

class CableScene : public SceneBase {
public:
    const char* sceneName() const override { return "cable"; }
    CableScene() = default;
    ~CableScene() = default;

    void populate(PhysicsEngine& engine) override {
        using namespace cardillo;
        using namespace misc;

        // Set standard gravity (Z is up)
        engine.setGravity(Vector3r(0,  0, -9.81));

        // Add a ground plane somewhat below the jack to catch the longer cable
        engine.addStaticBody(CubeShape(Vector3r(10.0, 10.0, 0.1)), BodyState().position(Vector3r(0.0, 0.0, -0.5)));

        engine.addStaticBody(MeshShape(std::string(CARDILLO_SOURCE_DIR) + "/res/meshes/ethernet_jack.obj").boundingBoxCollider(), BodyState());

        Vector3r loosePortPos(-0.3, -0.5, 0.0);
        Vector3r initialPlugPos(-0.6, 0.0, 0.0);

        std::vector<Vector3r> cablePoints = {
            loosePortPos,
            Vector3r(-0.4, 0.0, 0.2),
            Vector3r(-0.3, 0.3, -0.1),
            Vector3r(- 0.1,-0.1, 0.2),
            initialPlugPos
        };
        
        CatmullRomSpline cableSpline(cablePoints, false);

        // --------------------------------------------------------
        const MeshShape plugShape = MeshShape(std::string(CARDILLO_SOURCE_DIR) + "/res/meshes/ethernet_plug.obj").boundingBoxCollider();

        SplineSample cableEndSample = cableSpline.sample(1.0);
        
        // The cable enters from -Z in untransformed space. 
        Quaternion4r initialPlugRot = Eigen::Quaternion<real_t>::FromTwoVectors(-Vector3r::UnitX(), -cableEndSample.tangent);
        entt::entity movingPlug = engine.addStaticBody(plugShape, BodyState().position(initialPlugPos).orientation(initialPlugRot), RigidProps().noCollider());

        // Define the insertion trajectory via a spline
        std::vector<Vector3r> trajPoints = {
            initialPlugPos,
            Vector3r(-0.4, 0.15,-0.1), // Swoop to the side
            Vector3r(-0.15, 0.0, 0.0),  // Align straight above the jack
            Vector3r::Zero()           // Final docked position
        };
        CatmullRomSpline trajSpline(trajPoints, false);

        std::function<TrajectoryPose(real_t)> poseFunc = [trajSpline, initialPlugRot](real_t t) -> TrajectoryPose {
            real_t time_clamped = std::min(t, (real_t)4.0);
            real_t progress = time_clamped / (real_t)4.0;

            real_t s = progress * progress * (3 - 2 * progress);
            
            TrajectoryPose pose;
            pose.first = trajSpline.sample(s).position; 
            pose.second = initialPlugRot.slerp(s, Quaternion4r::Identity());
            
            return pose;
        };
        engine.addTrajectory(movingPlug, poseFunc);


        // Sample the beginning of the cable spline (alpha = 0.0
        SplineSample cableStartSample = cableSpline.sample(0.0);
        
        // At the start of the spline, the cable runs in the +tangent direction.
        Quaternion4r looseRot = Eigen::Quaternion<real_t>::FromTwoVectors(-Vector3r::UnitX(), cableStartSample.tangent);
        entt::entity loosePort = engine.addRigidBody(plugShape, BodyState().position(loosePortPos).orientation(looseRot), RigidProps().density((real_t)500.0));

        const real_t r_cable = (real_t)0.003;
        const auto cableSection = BeamCrossSection::round(r_cable);
        const auto cableSprings = BeamSprings::fromMaterial((real_t)5e7, (real_t)0.4).damping((real_t)1.0).relaxedInStraightConfiguration();

        const size_t cableSegments = 320;
        const BeamEnds cableEnds = engine.createBeam(cableSpline, BeamDesc(cableSection).springs(cableSprings).segments(cableSegments).props(RigidProps().density((real_t)1200.0)).hullCollider());
        
        // First end attached to the loose dynamic port
        // The end nodes lie at the cable ends, inside the bodies they are attached to.
        engine.addFixed(cableEnds.root, loosePort, FixedParams().noCollision());
        // Second end attached to the moving, trajectory-driven plug
        engine.addFixed(cableEnds.tip, movingPlug, FixedParams().noCollision());
    }
};