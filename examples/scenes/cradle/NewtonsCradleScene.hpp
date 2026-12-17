#pragma once

#include "../SceneBase.hpp"
#include <cardillo/misc/spline.hpp>
#include <vector>

using namespace cardillo;

class NewtonsCradleScene : public SceneBase {
public:
    const char* sceneName() const override { return "newtons_cradle"; }

    void populate(PhysicsEngine& engine) override {
        engine.setGravity(Vector3r(0.0, 0.0, -9.81));

        const real_t t = 0.02;         // Half-thickness for pillars and bars
        const real_t frameHx = 0.4;    // Half-length of the cradle (X axis)
        const real_t frameHy = 0.2;    // Half-width of the cradle (Y axis)
        const real_t frameHz = 0.3;    // Half-height of the pillars (Z axis)

        const real_t topZ = 2.0 * frameHz; // Absolute top Z coordinate
        const real_t bottomZ = 0.0;        // Absolute bottom Z coordinate

        const Vector3r pillarExtents(t, t, frameHz);
        engine.addStaticBody(CubeShape(pillarExtents), BodyState().position(Vector3r(-frameHx, -frameHy, frameHz)));
        engine.addStaticBody(CubeShape(pillarExtents), BodyState().position(Vector3r( frameHx, -frameHy, frameHz)));
        engine.addStaticBody(CubeShape(pillarExtents), BodyState().position(Vector3r(-frameHx,  frameHy, frameHz)));
        engine.addStaticBody(CubeShape(pillarExtents), BodyState().position(Vector3r( frameHx,  frameHy, frameHz)));

        const Vector3r horizontalExtents(frameHx + t, t, t);
        const Vector3r leftPos = Vector3r(0.0, -frameHy, topZ);
        const Vector3r rightPos = Vector3r(0.0,  frameHy, topZ);
        auto leftTopBar = engine.addStaticBody(CubeShape(horizontalExtents), BodyState().position(leftPos));
        auto rightTopBar = engine.addStaticBody(CubeShape(horizontalExtents), BodyState().position(rightPos));

        engine.addStaticBody(CubeShape(Vector3r(t, frameHy, t)), BodyState().position(Vector3r(-frameHx, 0.0, bottomZ + t)));
        engine.addStaticBody(CubeShape(Vector3r(t, frameHy, t)), BodyState().position(Vector3r( frameHx, 0.0, bottomZ + t)));

        const int numSpheres = 7;
        const real_t radius = 0.038;
        const real_t spacing = 2.01 * radius; // Ensure they are exactly touching
        const real_t ballZ = 0.15;            // Hanging height, safely above the floor

        const RigidProps sphereProps = RigidProps().density(7800.0).restitution(0.999, 0.1);  // steel

        for (int i = 0; i < numSpheres; ++i) {
            real_t xPos = (i - (numSpheres-1) / 2.0) * spacing;
            
            // the first two spheres swing out to the left, the last one to the right
            Vector3r I_v_C = Vector3r::Zero();
            if (i == 0 || i == 1) I_v_C = Vector3r(-2.0, 0.0, 0.0);
            if (i == numSpheres - 1) I_v_C = Vector3r(2.0, 0.0, 0.0);
            const BodyState state = BodyState().position(Vector3r(xPos, 0.0, ballZ)).velocity(I_v_C);

            auto sphereEnt = engine.addRigidBody(SphereShape(radius), state, sphereProps);

            Vector3r leftAnchor(xPos, -frameHy, topZ);
            Vector3r rightAnchor(xPos, frameHy, topZ);

            // LINEAR DISTANCE CONSTRAINTS 

            engine.addDistance(sphereEnt, leftTopBar, DistanceParams().at2(leftAnchor - leftPos));    // Left wire
            engine.addDistance(sphereEnt, rightTopBar, DistanceParams().at2(rightAnchor - rightPos));  // Right wire

            // WIRES BETWEEN SPHERE AND TOP BARS

//             auto crossSection = BeamCrossSection::rectangular(0.002, 0.002);
//             const BeamDesc wireDesc = BeamDesc(crossSection).springs(BeamSprings::fromMaterial(1e9, 0.3).axialScale(500.0)).segments(10).props(RigidProps().density(50.0));
//
//             const BeamEnds rightBeam = engine.createBeam(misc::LinearSpline({rightAnchor, state.position()}), wireDesc);
//             engine.addTranslational(sphereEnt, rightBeam.tip, JointFrame{rightBeam.tip}, TranslationalParams().noCollision());
//             engine.addTranslational(rightTopBar, rightBeam.root, JointFrame{rightBeam.root}, TranslationalParams().noCollision());
//
//             const BeamEnds leftBeam = engine.createBeam(misc::LinearSpline({leftAnchor, state.position()}), wireDesc);
//             engine.addTranslational(sphereEnt, leftBeam.tip, JointFrame{leftBeam.tip}, TranslationalParams().noCollision());
//             engine.addTranslational(leftTopBar, leftBeam.root, JointFrame{leftBeam.root}, TranslationalParams().noCollision());
        }
    }
};