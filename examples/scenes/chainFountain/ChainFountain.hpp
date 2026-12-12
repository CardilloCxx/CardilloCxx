#pragma once

#include "../SceneBase.hpp"
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace cardillo;

class ChainFountainScene : public SceneBase {
public:
    const char* sceneName() const override { return "chain_fountain"; }
    ChainFountainScene() = default;
    ~ChainFountainScene() = default;

    Vector3r m_containerDims = Vector3r(0.04, 0.04, 0.025);
    real_t m_capRadius = 0.0015;
    real_t m_capLength = 0.0000001;
    real_t m_distanceBetweenCaps = 0.0002;  // link length; also the clearance between neighbouring turns and layers
    int m_numLayers = 10;
    // Innermost radius of the coil. Neighbouring beads touch once a link bends by more than about 41 deg
    // (bead radius 1.5 mm, link 0.2 mm); the bend per link is about pitch * curvature, and the largest
    // curvature of the coil, sqrt(2) / m_coilInnerRadius, occurs where it climbs a layer on the inner turn.
    real_t m_coilInnerRadius = 0.008;
    real_t m_dropHeight = 20.0;
    real_t m_settlingTime = 0.25;

    real_t m_yeetUpTime = 0.2;
    real_t m_yeetArcTime = 0.1;
    real_t m_yeetDownTime = 0.2;
    real_t m_yeetForceMag = 0.1;
    Vector3r m_yeetHorizontalDir = Vector3r(1.0, 0.0, 0.0);
    real_t m_yeetStartAngleDeg = 90.0;
    real_t m_yeetEndAngleDeg = -90.0;

    std::vector<entt::entity> m_chainEntities;
    bool m_yeeted = false;
    real_t m_yeetStartTime = -1.0;

private:
    // Center line of the coiled chain, parametrized by the cumulative polar angle theta (counter-clockwise
    // about the container axis): Archimedean spirals stacked in layers, inward on even and outward on odd
    // layers, each connected to the next by a climb of one layer on its last (innermost or outermost) turn.
    struct CoilPath {
        struct Segment {
            real_t theta0{0}, length{0};  // start angle and angle covered
            real_t rho0{0}, rho1{0};      // radius at the start and the end (linear in theta)
            real_t z0{0}, z1{0};          // height at the start and the end (smoothstep in theta)
        };
        std::vector<Segment> segments;

        real_t thetaEnd() const { return segments.back().theta0 + segments.back().length; }

        Vector3r operator()(real_t theta) const {
            auto it = std::upper_bound(segments.begin(), segments.end(), theta, [](real_t t, const Segment& s) { return t < s.theta0; });
            const Segment& s = (it == segments.begin()) ? *it : *std::prev(it);
            const real_t u = std::clamp((theta - s.theta0) / s.length, (real_t)0, (real_t)1);
            const real_t rho = s.rho0 + (s.rho1 - s.rho0) * u;
            // Smoothstep: a climb leaves and enters the layers horizontally.
            const real_t z = s.z0 + (s.z1 - s.z0) * u * u * (3 - 2 * u);
            return Vector3r(rho * std::cos(theta), rho * std::sin(theta), z);
        }
    };

    // Smallest theta > theta0 at which the path is at the distance dist from p, with p closer than dist to
    // path(theta0) (the distance then grows along the path while dist is small against the curvature
    // radius). Infinity if the path ends before.
    static real_t nextTheta(const CoilPath& path, real_t theta0, const Vector3r& p, real_t dist, real_t maxRadius) {
        const real_t dTheta = dist / maxRadius;  // arc length of a bracketing step <= dist
        real_t lo = theta0, hi = theta0;
        while ((path(hi) - p).norm() < dist) {
            if (hi >= path.thetaEnd()) return std::numeric_limits<real_t>::infinity();
            lo = hi;
            hi = std::min(hi + dTheta, path.thetaEnd());
        }
        while (true) {
            const real_t mid = (real_t)0.5 * (lo + hi);
            if (mid <= lo || mid >= hi) return hi;
            ((path(mid) - p).norm() < dist ? lo : hi) = mid;
        }
    }

public:
    void populate(cardillo::physics::PhysicsEngine& engine) override {
        using namespace cardillo;

        engine.setGravity(Vector3r(0, 0, -9.81));

        const real_t wallThickness = 0.005;
        const real_t halfThick = wallThickness * 0.5;
        const real_t cx = m_containerDims.x() * 0.5;
        const real_t cy = m_containerDims.y() * 0.5;
        const real_t cz = m_containerDims.z() * 0.5;
        const Vector3r center(0.0, 0.0, m_dropHeight + cz);

        engine.addStaticBody(physics::CubeShape(Vector3r(cx + wallThickness, cy + wallThickness, halfThick)),
            physics::BodyState(physics::Pose(center + Vector3r(0.0, 0.0, -cz - halfThick))));
        engine.addStaticBody(physics::CubeShape(Vector3r(halfThick, cy + wallThickness, cz)),
            physics::BodyState(physics::Pose(center + Vector3r(-cx - halfThick, 0.0, 0.0))));
        engine.addStaticBody(physics::CubeShape(Vector3r(halfThick, cy + wallThickness, cz)),
            physics::BodyState(physics::Pose(center + Vector3r(cx + halfThick, 0.0, 0.0))));
        engine.addStaticBody(physics::CubeShape(Vector3r(cx, halfThick, cz)),
            physics::BodyState(physics::Pose(center + Vector3r(0.0, -cy - halfThick, 0.0))));
        engine.addStaticBody(physics::CubeShape(Vector3r(cx, halfThick, cz)),
            physics::BodyState(physics::Pose(center + Vector3r(0.0, cy + halfThick, 0.0))));

        // Coil of bead centers inside the container, resting on its floor (top face at m_dropHeight). Turns
        // and layers are 2 r + clearance apart; the outermost turn keeps the clearance to the walls.
        const real_t r = m_capRadius;
        const real_t clearance = m_distanceBetweenCaps;
        const real_t spacing = 2.0 * r + clearance;
        const real_t outerLimit = std::min(cx, cy) - r - clearance;
        const int numTurns = static_cast<int>(std::floor((outerLimit - m_coilInnerRadius) / spacing));
        if (numTurns < 1) throw std::runtime_error("ChainFountainScene: the container is too small for m_coilInnerRadius");
        const real_t rhoIn = m_coilInnerRadius;
        const real_t rhoOut = rhoIn + numTurns * spacing;
        // Arc length of a climb: the largest vertical curvature of the smoothstep, 6 spacing / climbLength^2,
        // equals the curvature of the innermost turn.
        const real_t climbLength = std::sqrt(6.0 * spacing * rhoIn);
        constexpr real_t kPi = static_cast<real_t>(3.14159265358979323846);

        CoilPath path;
        real_t theta = 0.0;
        real_t z = m_dropHeight + r;
        for (int layer = 0; layer < m_numLayers; ++layer) {
            const bool inward = (layer % 2 == 0);
            const real_t rhoStart = inward ? rhoOut : rhoIn;
            const real_t rhoEnd = inward ? rhoIn : rhoOut;
            path.segments.push_back({theta, 2.0 * kPi * numTurns, rhoStart, rhoEnd, z, z});
            theta += path.segments.back().length;
            if (layer + 1 < m_numLayers) {
                path.segments.push_back({theta, climbLength / rhoEnd, rhoEnd, rhoEnd, z, z + spacing});
                theta += path.segments.back().length;
                z += spacing;
            }
        }

        physics::SphereShape sphereShape(m_capRadius);

        physics::RigidProps capProps = physics::RigidProps::withDensity(8000.0);

        // All bead centers lie on the path. Bead i+1 sits at the distance link + halfLength from the top
        // attachment point of bead i, with its axis pointing from that point to its center, so every link
        // starts exactly at its rest length m_distanceBetweenCaps (a perfect constraint would remove any
        // initial violation within one step).
        const real_t halfLength = 0.5 * m_capLength + r;  // center to attachment point
        real_t beadTheta = 0.0;
        Vector3r beadCenter = path(beadTheta);
        Vector3r dir = (path(nextTheta(path, beadTheta, beadCenter, halfLength, rhoOut)) - beadCenter).normalized();
        while (true) {
            const Quaternion4r q_IB = Eigen::Quaternion<real_t>::FromTwoVectors(Vector3r::UnitZ(), dir);
            m_chainEntities.push_back(engine.addRigidBody(sphereShape, physics::BodyState(physics::Pose(beadCenter, q_IB)), capProps));

            const Vector3r top = beadCenter + halfLength * dir;
            beadTheta = nextTheta(path, beadTheta, top, m_distanceBetweenCaps + halfLength, rhoOut);
            if (!std::isfinite(beadTheta)) break;
            beadCenter = path(beadTheta);
            dir = (beadCenter - top).normalized();
        }
        engine.track(m_chainEntities.back(), "chain_end");
        const size_t numCaps = m_chainEntities.size();
        const real_t chainLength = numCaps * 2.0 * halfLength + (numCaps - 1) * m_distanceBetweenCaps;
        std::cout << "ChainFountainScene: Created " << numCaps << " capsules, total chain length = " << chainLength << std::endl;

        const Vector3r localTop(0.0, 0.0, halfLength);
        const Vector3r localBottom(0.0, 0.0, -halfLength);

        for (size_t i = 1; i < m_chainEntities.size(); ++i) {
            engine.addLinearDistanceConstraint(m_chainEntities[i - 1], m_chainEntities[i], localTop, localBottom, std::numeric_limits<real_t>::infinity(), 0.0, m_distanceBetweenCaps);
        }
    }

    void updateScene(cardillo::physics::PhysicsEngine& engine, real_t t) override {

        if (t >= m_settlingTime && !m_yeeted && !m_chainEntities.empty()) {
            m_yeeted = true;
            m_yeetStartTime = t;
        }

        if (m_yeeted && !m_chainEntities.empty()) {
            const real_t elapsed = t - m_yeetStartTime;

            if (elapsed >= 0.0 && elapsed <= m_yeetUpTime + m_yeetArcTime + m_yeetDownTime) {
                const real_t upS = std::clamp(elapsed / m_yeetUpTime, 0.0, 1.0);
                const real_t arcS = std::clamp((elapsed - m_yeetUpTime) / m_yeetArcTime, 0.0, 1.0);
                const real_t downS = std::clamp((elapsed - m_yeetUpTime - m_yeetArcTime) / m_yeetDownTime, 0.0, 1.0);
                const real_t envelope = upS + downS;

                constexpr real_t kPi = static_cast<real_t>(3.14159265358979323846);
                const real_t angleDeg = m_yeetStartAngleDeg + (m_yeetEndAngleDeg - m_yeetStartAngleDeg) * arcS;
                const real_t angleRad = angleDeg * kPi / static_cast<real_t>(180.0);

                Vector3r dir = m_yeetHorizontalDir.normalized() * std::cos(angleRad) + Vector3r::UnitZ() * std::sin(angleRad);

                auto endCapsule = m_chainEntities.back();
                engine.applyForce(endCapsule, dir * (m_yeetForceMag * envelope), physics::Basis::Inertial);
            }
        }
    }
};