#pragma once

#include <entt/entt.hpp>
#include <vector>
#include "../physics/world.hpp"
#include "cardillo/misc/types.hpp"

namespace cardillo::io {

class MeshGenerator {
   public:
    struct EntityMesh {
        entt::entity entity{entt::null};
        bool isDynamic{false};
        int entityId{-1};
        real_t beamLengthRatio{(real_t)1};

        std::vector<Vector3r> vertices;
        std::vector<Eigen::Vector3i> triangles;

        bool hasUV{false};
        std::vector<Eigen::Vector2f> uvs;

        bool hasKinematics{false};
        // Rigid-body kinematics, used for the vertex velocities and accelerations
        Vector3r I_r_OC{Vector3r::Zero()};
        Matrix33r A_IB{Matrix33r::Identity()};
        Vector3r I_v_C{Vector3r::Zero()};
        Vector3r B_omega_IB{Vector3r::Zero()};
        Vector3r I_a_C{Vector3r::Zero()};
        Vector3r B_psi_IB{Vector3r::Zero()};  // angular acceleration, body basis
        real_t entityPressure{(real_t)0};

        std::vector<Vector3r> perVertexVelocity;
        std::vector<Vector3r> perVertexAcceleration;
    };

    // Generate a unit UV-sphere triangulation.
    static void generateUVSphere(int latSegments, int lonSegments, std::vector<Vector3r>& outVertices, std::vector<Eigen::Vector3i>& outTriangles);

    static void generateCapsuleMesh(int segmentsCircumference, int segmentsHemisphere, int segmentsCylinder, real_t radius, real_t halfLength, std::vector<Vector3r>& vertices,
                                    std::vector<Eigen::Vector3i>& triangles);

    static void generateCylinderMesh(int segmentsCircumference, real_t radius, real_t halfLength, std::vector<Vector3r>& vertices, std::vector<Eigen::Vector3i>& triangles);

    static void generateConeMesh(int segmentsCircumference, real_t radius, real_t height, std::vector<Vector3r>& vertices, std::vector<Eigen::Vector3i>& triangles);

    // Extract a renderable mesh for a visual entity, vertices in the inertial basis.
    // Returns false if the entity has no supported visual geometry.
    static bool buildEntityMesh(const World& sys, entt::entity e, EntityMesh& out);
};

}  // namespace cardillo::io
