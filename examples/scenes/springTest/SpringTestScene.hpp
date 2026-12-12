#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>
#include <cmath>

using namespace cardillo;

class SpringTestScene : public SceneBase {
public:
    const char* sceneName() const override { return "spring_test"; }
    SpringTestScene() = default;
    ~SpringTestScene() override = default;

    void populate(physics::PhysicsEngine& engine) override {
        using namespace cardillo;

        // ground (static obstacle cube via unified API)
        physics::CubeShape groundShape{Vector3r(5.0, 5.0, 0.5)};
        physics::BodyState groundState(physics::Pose(Vector3r(0.0,0.0,-0.5), Quaternion4r::Identity()));
        engine.addStaticBody(groundShape, groundState);

        // Flat cube that acts as a "foot" (dynamic)
        physics::CubeShape footShape{Vector3r(0.2, 0.2, 0.02)}; // wide and flat
        real_t footMass = (real_t)0.5;
        physics::BodyState footState(physics::Pose(Vector3r(0.0,0.0,0.3), Quaternion4r::Identity()));
        physics::RigidProps footProps; footProps.mass = footMass;
        entt::entity eFoot = engine.addRigidBody(footShape, footState, footProps);

        // Rigid sphere above the foot that will be connected by four corner springs
        real_t sphereRadius = (real_t)0.06;
        Vector3r spherePos = Vector3r(0.0, 0.0, 0.7); // dropped from above
        real_t sphereMass = (real_t)1.0;
        physics::SphereShape sphereShape{sphereRadius};
        physics::BodyState sphereState(physics::Pose(spherePos, Quaternion4r::Identity()));
        physics::RigidProps sphereProps; sphereProps.mass = sphereMass;
        entt::entity eSphere = engine.addRigidBody(sphereShape, sphereState, sphereProps);

        // Create four springs from the top corners of the foot to the sphere center
        const real_t k_corner = (real_t)5e2;
        const real_t d_corner = (real_t)0.0;

        // compute local corner offsets on foot (top face)
        Vector3r he = footShape.halfExtents;
        std::vector<Vector3r> corners = {
            Vector3r( he.x(),  he.y(),  he.z()),
            Vector3r(-he.x(),  he.y(),  he.z()),
            Vector3r(-he.x(), -he.y(),  he.z()),
            Vector3r( he.x(), -he.y(),  he.z())
        };
        for (const auto& B1_r_C1P1 : corners) {
            // attach to sphere center (local offset zero)
            engine.addLinearDistanceConstraint(eFoot, eSphere, B1_r_C1P1, Vector3r::Zero(), k_corner, d_corner);
        }

        // Double pendulum: One obstacle sphere in the air, two dynamic spheres besides it with infinite stiffness springs
        Vector3r obstaclePos = Vector3r(0.5, 0.0, 1.5);
        real_t obstacleRadius = (real_t)0.05;
        physics::CubeShape cubeShape{Vector3r(obstacleRadius, obstacleRadius, obstacleRadius)};
        physics::BodyState cubeState(physics::Pose(obstaclePos, Quaternion4r::Identity()));
        physics::RigidProps cubeProps; // static
        entt::entity eObs = engine.addRigidBody(cubeShape, cubeState, cubeProps);

        // First dynamic sphere
        Vector3r dyn1Pos = obstaclePos + Vector3r(0.0, -0.4, 0.0);
        real_t dyn1Mass = (real_t)0.3;
        physics::SphereShape dyn1Shape{obstacleRadius * (real_t)0.8};
        physics::BodyState dyn1State(physics::Pose(dyn1Pos, Quaternion4r::Identity()), Vector3r(0.0,0.0,0.1));
        physics::RigidProps dyn1Props; dyn1Props.mass = dyn1Mass; entt::entity eDyn1 = engine.addRigidBody(dyn1Shape, dyn1State, dyn1Props);

        // Second dynamic sphere
        Vector3r dyn2Pos = dyn1Pos + Vector3r(0.0, -0.4, 0.0);
        real_t dyn2Mass = (real_t)0.3;
        physics::SphereShape dyn2Shape{obstacleRadius * (real_t)0.8};
        physics::BodyState dyn2State(physics::Pose(dyn2Pos, Quaternion4r::Identity()), Vector3r(0.0,0.0,1.0));
        physics::RigidProps dyn2Props; dyn2Props.mass = dyn2Mass; entt::entity eDyn2 = engine.addRigidBody(dyn2Shape, dyn2State, dyn2Props);

        // Create very stiff springs to connect them (use large finite value to avoid zero-compliance drop)
        const real_t k_inf = (real_t)1e9;
            // obs to dyn1
        engine.addLinearDistanceConstraint(eObs, eDyn1, Vector3r::Zero(), Vector3r::Zero(), k_inf, 0);
            // dyn1 to dyn2
        engine.addLinearDistanceConstraint(eDyn1, eDyn2, Vector3r::Zero(), Vector3r::Zero(), k_inf, 0);

            // rope between second anker point and lower dynamic sphere
            // anker point
        Vector3r ankerPos = obstaclePos + Vector3r(0.0, -1.2, 0.0);
        physics::CubeShape ankerShape{Vector3r(0.001, 0.001, 0.001)};
        physics::BodyState ankerState(physics::Pose(ankerPos, Quaternion4r::Identity()));
        physics::RigidProps ankerProps; // static
        entt::entity eAnker = engine.addRigidBody(ankerShape, ankerState, ankerProps);
        // create rope
        createRope(engine, eAnker, eDyn2, 50, (real_t)8.0, (real_t)0.001, Vector3r::Zero(), Vector3r( 0.0, 0.0, -obstacleRadius * 0.8));
    }

private:
    // Create a rope between two existing bodies (entities) e1 and e2.
    // - numSegments: number of internal segments (positive integer). The rope will have numSegments+1 links between endpoints.
    // - slack: a small non-negative value that controls initial sag/extra length (fraction of straight distance).
    // - segmentMass: mass for each intermediate segment body.
    // This implementation creates small spherical segments and connects consecutive bodies with
    // very large stiffness translational springs (approximate infinite stiffness).
    void createRope(physics::PhysicsEngine& engine, entt::entity e1, entt::entity e2,
                    int numSegments, real_t slack = (real_t)0.0, real_t segmentMass = (real_t)0.05,
                    Vector3r B1_r_C1P1 = Vector3r::Zero(),
                    Vector3r B2_r_C2P2 = Vector3r::Zero()) {
        using namespace cardillo;
        using namespace physics;
        if (numSegments <= 0) return;

        entt::registry& reg = engine.ecs();

        // Poses of the end bodies (identity if not present)
        const Pose pose1 = engine.getPose(e1);
        const Pose pose2 = engine.getPose(e2);

        // Attachment points in the body bases. For spheres, ensure the attachment lies on the surface.
        const real_t eps = (real_t)1e-9;
        // If body 1 is a sphere: without an attachment point, point toward body 2; otherwise project to the surface
        if (reg.all_of<C_Collider_Sphere>(e1) && reg.all_of<C_Radius>(e1)) {
            real_t radius1 = reg.get<C_Radius>(e1).r;
            if (B1_r_C1P1.squaredNorm() < eps) {
                // default: direction from center to other body center, inertial basis
                Vector3r I_dir = (pose2.position() - pose1.position());
                if (I_dir.norm() < eps) I_dir = Vector3r::UnitZ(); else I_dir.normalize();
                // convert to the body basis
                Vector3r B_dir = pose1.inertialVectorToBody(I_dir);
                B1_r_C1P1 = B_dir.normalized() * radius1;
            } else {
                B1_r_C1P1 = B1_r_C1P1.normalized() * radius1;
            }
        }
        // Same for body 2
        if (reg.all_of<C_Collider_Sphere>(e2) && reg.all_of<C_Radius>(e2)) {
            real_t radius2 = reg.get<C_Radius>(e2).r;
            if (B2_r_C2P2.squaredNorm() < eps) {
                Vector3r I_dir = (pose1.position() - pose2.position());
                if (I_dir.norm() < eps) I_dir = Vector3r::UnitZ(); else I_dir.normalize();
                Vector3r B_dir = pose2.inertialVectorToBody(I_dir);
                B2_r_C2P2 = B_dir.normalized() * radius2;
            } else {
                B2_r_C2P2 = B2_r_C2P2.normalized() * radius2;
            }
        }

        // Compute the attachment points (inertial basis) to use as rope endpoints
        Vector3r I_r_OP1 = pose1.bodyPointToInertial(B1_r_C1P1);
        Vector3r I_r_OP2 = pose2.bodyPointToInertial(B2_r_C2P2);

        // Straight-line distance and direction
        Vector3r d = I_r_OP2 - I_r_OP1;
        real_t L = d.norm();
        Vector3r dir;
        if (L > (real_t)0) dir = d / L; else dir = Vector3r::UnitZ();

        // Construct intermediate node positions (inertial basis) with a parabolic sag and
        // resample so nodes are equally spaced along the curve (arc-length)
        // Heuristic: desired extra length = slack * L. We approximate sag height h proportional to slack.
        real_t h = (real_t)0.25 * slack * L; // heuristic factor

        // Parametric curve p(t) = I_r_OP1 + t * d + (0,0, sag(t)) with sag(t) = -4*h*t*(1-t)
        // We'll sample the curve and compute cumulative arc-length, then pick t values
        // that correspond to equally spaced arc-length positions.
        const int samples = std::max<int>(200, (numSegments + 1) * 8);
        std::vector<real_t> ts(samples + 1);
        std::vector<Vector3r> sample_pos(samples + 1);
        ts[0] = 0.0; sample_pos[0] = I_r_OP1;
        for (int i = 1; i <= samples; ++i) {
            real_t t = (real_t)i / (real_t)samples;
            ts[i] = t;
            Vector3r p = I_r_OP1 + t * d;
            real_t sag = -4.0 * h * t * (1.0 - t);
            p.z() += sag;
            sample_pos[i] = p;
        }

        // cumulative arc-length
        std::vector<real_t> cum(samples + 1);
        cum[0] = 0.0;
        for (int i = 1; i <= samples; ++i) {
            cum[i] = cum[i-1] + (sample_pos[i] - sample_pos[i-1]).norm();
        }
        real_t total_arc = cum.back();

        // Build nodes: endpoints plus numSegments interior nodes spaced equally by arc-length
        std::vector<Vector3r> nodes; nodes.reserve((size_t)numSegments + 2);
        nodes.push_back(I_r_OP1);
        for (int k = 1; k <= numSegments; ++k) {
            real_t target_s = (real_t)k * (total_arc / (real_t)(numSegments + 1));
            // find interval j such that cum[j] <= target_s <= cum[j+1]
            int j = 0;
            // binary search
            int lo = 0, hi = samples;
            while (lo <= hi) {
                int mid = (lo + hi) / 2;
                if (cum[mid] <= target_s) { j = mid; lo = mid + 1; }
                else { hi = mid - 1; }
            }
            // interpolate t between j and j+1
            real_t t_interp = ts[j];
            if (j < samples) {
                real_t seg_s = cum[j+1] - cum[j];
                if (seg_s > (real_t)0) {
                    real_t alpha = (target_s - cum[j]) / seg_s;
                    t_interp = ts[j] + alpha * (ts[j+1] - ts[j]);
                } else {
                    t_interp = ts[j];
                }
            }
            // evaluate position at t_interp
            Vector3r p = I_r_OP1 + t_interp * d;
            real_t sag = -4.0 * h * t_interp * (1.0 - t_interp);
            p.z() += sag;
            nodes.push_back(p);
        }
        nodes.push_back(I_r_OP2);

        // Create rigid bodies for intermediate nodes (skip endpoints which are existing bodies)
        std::vector<entt::entity> bodies; bodies.reserve(nodes.size());
        bodies.push_back(e1);
        
        // approximate segment length for radius heuristic
        real_t segmentLength = (real_t)1.0 / (numSegments + 1) * L;

        const real_t nodeRadius = std::min<real_t>((real_t)0.03, segmentLength * (real_t)0.75);
        for (size_t i = 1; i + 1 < nodes.size(); ++i) {
            const Vector3r& p = nodes[i];
            // add small point-mass segment (visual + collidable radius provided)
            entt::entity seg = engine.addPointMass(segmentMass, p, Vector3r::Zero(), nodeRadius);
            bodies.push_back(seg);
        }
        bodies.push_back(e2);

        // Connect consecutive bodies with very large stiffness translational springs (large finite value)
        const real_t k_inf = (real_t)1e9;
        for (size_t i = 0; i + 1 < bodies.size(); ++i) {
            // The first and the last link attach at P1 of body 1 and P2 of body 2, all others at the centers.
            const Vector3r r_first = i == 0 ? B1_r_C1P1 : Vector3r::Zero().eval();
            const Vector3r r_second = i + 1 == bodies.size() - 1 ? B2_r_C2P2 : Vector3r::Zero().eval();
            // Distance spring between nodes approximates a link
            engine.addLinearDistanceConstraint(bodies[i], bodies[i + 1], r_first, r_second, k_inf, 0);
        }
    }
};
