// beam_hull_shape.cpp
#include "beam_hull_shape.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include <coal/narrowphase/support_functions.h>  // details::computeSupportSetConvexHull
#include "tangent_frame.hpp"

namespace cardillo::collision {

inline std::vector<Vector3r> ringFromEntityPose(const entt::registry& reg, entt::entity e, const std::vector<Vector2r>& polygon) {
    const Vector3r origin = reg.any_of<C_Position3>(e) ? reg.get<C_Position3>(e).value : Vector3r::Zero();
    const Quaternion4r q = reg.any_of<C_Orientation>(e) ? reg.get<C_Orientation>(e).value : Quaternion4r::Identity();
    std::vector<Vector3r> ring;
    ring.reserve(polygon.size());
    for (const Vector2r& p2 : polygon) {
        ring.push_back(origin + q * Vector3r((real_t)0, p2.x(), p2.y()));
    }
    return ring;
}

BeamHullShape::BeamHullShape(const C_BeamHull& hull, const entt::registry& reg){
    updateRings(hull, reg);
 }

void BeamHullShape::updateRings(const C_BeamHull& hull, const entt::registry& reg) {
    if (hull.radiusLeft > 0 && hull.radiusRight > 0) {
        m_circular = true;
        m_ringLeft.clear();
        m_ringRight.clear();
        m_discLeft.c = reg.get<C_Position3>(hull.left).value;
        m_discRight.c = reg.get<C_Position3>(hull.right).value;
        m_discLeft.n = reg.get<C_Orientation>(hull.left).A_IB.col(0);
        m_discRight.n = reg.get<C_Orientation>(hull.right).A_IB.col(0);
        m_discLeft.r = hull.radiusLeft;
        m_discRight.r = hull.radiusRight;
    } else {
        m_circular = false;
        m_discLeft = Disc{};
        m_discRight = Disc{};
        m_ringLeft = ringFromEntityPose(reg, hull.left, hull.polygonLeft);
        m_ringRight = ringFromEntityPose(reg, hull.right, hull.polygonRight);
    }
    recomputeLocalAABB();
}

Vector3r BeamHullShape::endpointSupport(const Vector3r& dir, End end) const {
    if (m_circular) {
        const Disc& disc = end == End::Left ? m_discLeft : m_discRight;
        const Vector3r perp = dir - dir.dot(disc.n) * disc.n;
        const real_t len = perp.norm();
        if (len > std::numeric_limits<real_t>::epsilon() * dir.norm()) {
            return disc.c + (disc.r / len) * perp;
        }
        const Vector3r axis = (std::abs(disc.n.x()) < 0.9) ? Vector3r::UnitX() : Vector3r::UnitY();
        return disc.c + disc.r * disc.n.cross(axis).normalized();
    }

    const auto& ring = end == End::Left ? m_ringLeft : m_ringRight;
    Vector3r support = Vector3r::Zero();
    real_t bestDot = -std::numeric_limits<real_t>::infinity();
    for (const auto& point : ring) {
        const real_t dot = dir.dot(point);
        if (dot > bestDot) {
            bestDot = dot;
            support = point;
        }
    }
    return support;
}

Vector3r BeamHullShape::endpointSupportEdge(const Vector3r& dir, const Vector3r& support, End end, real_t tol) const {
    if (m_circular) return Vector3r::Zero();
    const auto& ring = end == End::Left ? m_ringLeft : m_ringRight;
    const auto it = std::find_if(ring.begin(), ring.end(), [&](const Vector3r& p) { return dir.dot(support - p) <= tol && (p - support).squaredNorm() > tol * tol; });
    return it == ring.end() ? Vector3r::Zero() : Vector3r(*it - support);
}

void BeamHullShape::computeShapeSupport(const Vector3r& dir, Vector3r& support, int& hint, coal::details::ShapeSupportData& /*data*/) const {
    const Vector3r supportRight = endpointSupport(dir, End::Right);
    const Vector3r supportLeft = endpointSupport(dir, End::Left);
    support = (dir.dot(supportRight) >= dir.dot(supportLeft)) ? supportRight : supportLeft;
    hint = 0;
}

void BeamHullShape::computeShapeSupportSet(coal::SupportSet& supportSet, int& /*hint*/, coal::details::ShapeSupportData& data,
                                           std::size_t numSamples, real_t tol) const {
    const Vector3r n = supportSet.getNormal();

    auto forEachCandidate = [&](auto&& f) {
        if (m_circular) {
            for (const End e : {End::Right, End::Left}) {
                const Disc& d = e == End::Left ? m_discLeft : m_discRight;

                const real_t s = std::sqrt(std::max<real_t>(0, 1 - n.dot(d.n) * n.dot(d.n)));
                if (2 * d.r * s <= tol) {
                    Vector3r u, v;
                    tangentFrameFromNormal(d.n, u, v);
                    for (std::size_t k = 0; k < numSamples; ++k) {
                        const real_t a = 2 * M_PI * real_t(k) / real_t(numSamples);
                        f(d.c + d.r * (std::cos(a) * u + std::sin(a) * v));
                    }
                } else {
                    f(endpointSupport(n, e));
                }
            }
        } else {
            for (const auto& p : m_ringRight) f(p);
            for (const auto& p : m_ringLeft) f(p);
        }
    };

    real_t best = -std::numeric_limits<real_t>::infinity();
    forEachCandidate([&](const Vector3r& p) { best = std::max(best, n.dot(p)); });

    auto& poly = data.polygon;
    poly.clear();
    if (!std::isfinite(best)) {  // degenerate element (non-finite node state): no support set
        supportSet.points().clear();
        return;
    }
    forEachCandidate([&](const Vector3r& p) {
        if (best - n.dot(p) <= tol) poly.push_back(supportSet.tf.inverseTransform(p).head<2>());
    });
    // Coincident rings (degenerate element) give duplicate points; the hull needs distinct ones.
    std::sort(poly.begin(), poly.end(), [](const auto& a, const auto& b) { return a.x() < b.x() || (a.x() == b.x() && a.y() < b.y()); });
    poly.erase(std::unique(poly.begin(), poly.end(), [tol](const auto& a, const auto& b) { return (a - b).squaredNorm() <= tol * tol; }), poly.end());
    coal::details::computeSupportSetConvexHull(poly, supportSet.points());
}

void BeamHullShape::computeLocalAABB() { recomputeLocalAABB(); }

coal::CollisionGeometry* BeamHullShape::clone() const { return new BeamHullShape(*this); }

bool BeamHullShape::isEqual(const coal::CollisionGeometry& other) const {
    const auto* o = dynamic_cast<const BeamHullShape*>(&other);
    if (o == nullptr) return false;

    COAL_EQUAL_OPERATOR_CHECK(ShapeBase::isEqual(other));
    COAL_EQUAL_OPERATOR_CHECK(m_circular == o->m_circular);
    if (m_circular) {
        COAL_EQUAL_OPERATOR_CHECK(m_discRight == o->m_discRight);
        COAL_EQUAL_OPERATOR_CHECK(m_discLeft == o->m_discLeft);
    } else {
        COAL_EQUAL_OPERATOR_CHECK(m_ringRight == o->m_ringRight);
        COAL_EQUAL_OPERATOR_CHECK(m_ringLeft == o->m_ringLeft);
    }
    return true;
}

void BeamHullShape::recomputeLocalAABB() {

    if (m_circular) {
        auto half = [](const Disc& D) -> Vector3r {
            return D.r * (Vector3r::Ones() - D.n.cwiseProduct(D.n)).cwiseMax(0).cwiseSqrt();
        };
        const Vector3r hRight = half(m_discRight), hLeft = half(m_discLeft);
        const Vector3r lo = (m_discRight.c - hRight).cwiseMin(m_discLeft.c - hLeft);
        const Vector3r hi = (m_discRight.c + hRight).cwiseMax(m_discLeft.c + hLeft);
        aabb_local = coal::AABB(lo, hi);
        aabb_center = aabb_local.center();
        aabb_radius = (hi - lo).norm() / 2;
        return;
    }

    if (m_ringRight.empty() && m_ringLeft.empty()) {
        aabb_local = coal::AABB(Vector3r::Zero());
        aabb_center = Vector3r::Zero();
        aabb_radius = 0;
        return;
    }
    Vector3r lo = m_ringRight.empty() ? m_ringLeft.front() : m_ringRight.front();
    Vector3r hi = lo;
    auto absorb = [&](const std::vector<Vector3r>& ring) {
        for (const auto& p : ring) {
            lo = lo.cwiseMin(p);
            hi = hi.cwiseMax(p);
        }
    };
    absorb(m_ringRight);
    absorb(m_ringLeft);
    aabb_local = coal::AABB(lo, hi);
    aabb_center = aabb_local.center();
    aabb_radius = (hi - lo).norm() / 2;
}

}  // namespace cardillo::collision