#pragma once

#include <coal/BVH/BVH_model.h>
#include <Eigen/Dense>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>
#include "../../misc/types.hpp"

namespace cardillo {

struct MeshAsset {
    coal::BVHModelPtr_t bvh;           // geometry BVH (possibly normalized)
    std::vector<Eigen::Vector2f> uvs;  // optional UVs parsed for OBJ
    bool hasUV = false;
    // Normalization metadata (unit density)
    Vector3r inertia_diag_unit = Vector3r::Zero();
    real_t volume = (real_t)0.0;            // signed volume
    Matrix33r A_MB = Matrix33r::Identity();  // transformation matrix from the principal-axes basis B (body basis) to the mesh basis M
    Vector3r com = Vector3r::Zero();        // center of mass
    bool normalized = false;                // if true: COM-centered & PA-aligned
};

class PhysicsAssets {
   public:
    PhysicsAssets() = default;

    // Return mesh asset for path/scale. If normalized=true, asset is COM-centered & principal-axes
    // aligned.
    const MeshAsset& getMesh(const std::string& path, const Vector3r& scale = Vector3r::Ones(), bool normalized = false) const;

    void clear();

   private:
    mutable std::unordered_map<std::string, MeshAsset> m_meshCache;

    static std::string meshKey(const std::string& path, const Vector3r& s, bool normalized);

    // Builders
    MeshAsset buildMeshAsset(const std::string& path, const Vector3r& scale, bool normalized) const;
};

}  // namespace cardillo
