#pragma once

#include <coal/BV/AABB.h>
#include <coal/collision_object.h>
#include <coal/shape/geometric_shapes.h>


#include <cstddef>
#include <vector>
#include "../misc/types.hpp"
#include "../physics/world.hpp"

namespace cardillo::collision {

class BeamHullShape : public coal::ShapeBase {
public:
    struct Disc {
        Vector3r c;  Vector3r n;  real_t r;
        bool operator==(const Disc& o) const { return c == o.c && n == o.n && r == o.r; }
    };
    
    // End cross-sections of the segment, at the left and the right node of C_BeamHull.
    enum class End { Left, Right };

    BeamHullShape(const C_BeamHull& hull, const entt::registry& reg);

    void updateRings(const C_BeamHull& hull, const entt::registry& reg);

    const std::vector<Vector3r>& ringLeft() const { return m_ringLeft; }
    const std::vector<Vector3r>& ringRight() const { return m_ringRight; }

    // Return the support witness on one endpoint cross-section
    Vector3r endpointSupport(const Vector3r& dir, End end) const;

    // Edge of the endpoint cross-section's support set in dir: another ring vertex within tol of the supporting plane
    // minus the support point. Zero where the support point is unique (a polygon vertex, or a disc on the lateral surface).
    Vector3r endpointSupportEdge(const Vector3r& dir, const Vector3r& support, End end, real_t tol) const;

    coal::NODE_TYPE getNodeType() const override { return coal::GEOM_CUSTOM; }

    void computeShapeSupport(const Vector3r& dir, Vector3r& support, int& hint, coal::details::ShapeSupportData& data) const override;

    // Support set (contact face) in the direction of supportSet.getNormal()
    void computeShapeSupportSet(coal::SupportSet& supportSet, int& hint,
                                coal::details::ShapeSupportData& data,
                                std::size_t numSamples, real_t tol) const override;

    void computeLocalAABB() override;
    CollisionGeometry* clone() const override;
    bool isEqual(const coal::CollisionGeometry& other) const override;

private:
    void recomputeLocalAABB();

    bool m_circular = false;
    std::vector<Vector3r> m_ringLeft, m_ringRight;  // for arbitrary cross-sections, inertial basis
    Disc m_discLeft, m_discRight;
};

}  // namespace cardillo::collision