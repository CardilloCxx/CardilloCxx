#pragma once

#include <entt/entt.hpp>
#include <array>
#include <unordered_map>
#include <vector>
#include "../physics/world.hpp"
#include "cardillo/misc/types.hpp"

namespace cardillo::collision {

// A body taking part in one side of a contact: the contact point P relative to its center of
// mass C, body basis, and the weight of this body within the side.
struct ContactAttachment {
    entt::entity entity{entt::null};
    real_t weight{1};
    Vector3r B_r_CP{Vector3r::Zero()};
};

struct ContactSide {
    std::array<ContactAttachment, 2> attachments{};
    int count{0};
};

// Contact information for a pairwise collision between body 1 and body 2
struct Contact {
    entt::entity entity1;  // first colliding body
    entt::entity entity2;  // second colliding body
    Vector3r I_r_OP;       // contact point P (on a surface or midway between them), inertial basis
    Vector3r I_n;          // unit normal pointing from body 1 to body 2, inertial basis
    // Unit tangents spanning the contact plane, inertial basis; (I_t1, I_t2, I_n) is a right-handed
    // orthonormal basis.
    Vector3r I_t1;
    Vector3r I_t2;
    real_t penetration;       // overlap distance (> 0 means interpenetration)
    real_t friction_mu{0};    // combined friction coefficient for the pair at this contact
    // Percussion (pn, pt1, pt2) of the last solve, the warm start of the next step: it acts on body 2
    // as pn * I_n + pt1 * I_t1 + pt2 * I_t2 (normal from body 1 to body 2), pn >= 0, in every solver
    // and in the VTK contact output. Solvers access it through DynamicsAssembler::contactPercussions().
    Vector3r last_impulse{Vector3r::Zero()};
    // Base index into dynamic solver rows for this contact (-1 if not dynamic)
    int impulse_base_index{-1};
    // Number of rows allocated for this contact in solver (1 or 3)
    int impulse_size{0};
    // Global indices in the flattened contacts vector
    int prev_global_out_index{-1};
    // Index of this contact in the current generation's flattened output (set during flatten)
    int global_out_index{-1};
    // Ordinary contacts use one attachment per side. Beam hulls use two weighted endpoint
    // attachments so the solver can distribute the contact Jacobian over the segment.
    ContactSide side1;
    ContactSide side2;
};

// Stable key for a contact pair (canonical entity order: entity1.id <= entity2.id)
struct ContactPairKey {
    entt::entity entity1{entt::null};
    entt::entity entity2{entt::null};
    static inline ContactPairKey make(entt::entity e1, entt::entity e2) {
        if (entt::to_integral(e1) <= entt::to_integral(e2)) return {e1, e2};
        return {e2, e1};
    }
    bool operator==(const ContactPairKey& other) const noexcept { return entity1 == other.entity1 && entity2 == other.entity2; }
};

struct ContactPairKeyHash {
    std::size_t operator()(const ContactPairKey& k) const noexcept {
        // Combine 32-bit ids into 64-bit and hash
        const uint64_t i1 = static_cast<uint64_t>(entt::to_integral(k.entity1));
        const uint64_t i2 = static_cast<uint64_t>(entt::to_integral(k.entity2));
        const uint64_t x = (i1 << 32) ^ i2;
        return std::hash<uint64_t>{}(x);
    }
};

using ContactList = std::vector<Contact>;
using ContactMap = std::unordered_map<ContactPairKey, ContactList, ContactPairKeyHash>;

// The actual clipped contact patch coal computed for one colliding pair (a line segment, a
// polygon, or a single point), as opposed to Contact's single representative point. Points are
// mid-surface (coal::ContactPatch::getPoint), in coal's own CCW winding order. I_n/I_t1/I_t2/
// penetration/friction_mu are patch-level (one contact basis per patch, matching
// coal::ContactPatch's single normal); impulse is per-point since force distribution across a
// patch is not necessarily uniform.
struct ContactManifold {
    entt::entity entity1{entt::null};
    entt::entity entity2{entt::null};
    Vector3r I_n{Vector3r::Zero()};  // unit normal from body 1 to body 2, inertial basis
    Vector3r I_t1{Vector3r::Zero()};
    Vector3r I_t2{Vector3r::Zero()};
    real_t penetration{0};
    real_t friction_mu{0};
    real_t pressure{0};  // filled in later by VtkWriter; 0 at capture time

    struct Point {
        Vector3r I_r_OP{Vector3r::Zero()};   // mid-surface point, inertial basis
        Vector3r impulse{Vector3r::Zero()};  // (pn, pt1, pt2) along (I_n, I_t1, I_t2); zero until matched
    };
    std::vector<Point> points;
};

// Collider shapes resolved from ECS
struct SphereCollider {
    entt::entity e;
    Vector3r center;
    real_t radius;
};

struct PlaneCollider {
    entt::entity e;
    Vector3r point;   // plane origin/center
    Vector3r normal;  // unit normal
    Vector3r u;       // unit in-plane axis U (orthonormal to normal)
    Vector3r v;       // unit in-plane axis V (orthonormal to normal and U)
    real_t hx;        // half extent along U
    real_t hy;        // half extent along V
};

}  // namespace cardillo::collision
