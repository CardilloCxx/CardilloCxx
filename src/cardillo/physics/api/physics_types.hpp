#pragma once

#include <algorithm>
#include <limits>
#include <optional>
#include <string>
#include <variant>

#include <entt/entt.hpp>

#include "../../misc/types.hpp"

namespace cardillo {
class World;
}

namespace cardillo::physics {

// Bases: vectors are expressed in the inertial basis I (also called world basis) unless their
// name or documentation says body basis B (body-fixed, principal axes, origin at the center of mass).
// The orientation of a body is the transformation matrix A_IB (or its unit quaternion q_IB): applied
// to the coordinates of a vector in the body basis it returns its coordinates in the inertial basis.
//
// Notation of kinematic quantities: <basis>_<quantity>_<from><to>, e.g. I_r_OP is the position vector
// from the origin O to the point P in inertial coordinates, B1_r_C1P1 the vector from the center of mass
// C1 of body 1 to the point P1 in coordinates of the body basis B1. A_XY maps coordinates in basis Y to
// coordinates in basis X, q_XY is its unit quaternion. Velocities: I_v_C (center of mass), I_v_P
// (point P), B_omega_IB / I_omega_IB (angular velocity of the body basis relative to the inertial
// basis, in body or inertial coordinates). Forces and moments: I_force, B_moment, I_moment. Two-body quantities
// (constraints, contacts) number their bodies 1 and 2.

/// Basis in which the coordinates of a vector are given.
enum class Basis {
    Inertial,  ///< Inertial basis I (also called world basis).
    Body,      ///< Body basis B: body-fixed, principal axes of the body.
};

/// Pose of a body: position I_r_OC of its center of mass C and orientation A_IB of its body basis.
class Pose {
   public:
    /// Identity pose: center of mass at the origin, body basis equal to the inertial basis.
    Pose() = default;
    /// @param I_r_OC Position of the center of mass, inertial basis (metres).
    /// @param q_IB Unit quaternion of A_IB; normalised here, a non-finite or zero quaternion gives the identity.
    explicit Pose(const Vector3r& I_r_OC, const Quaternion4r& q_IB = Quaternion4r::Identity()) : m_I_r_OC(I_r_OC) { setQuaternion(q_IB); }

    static Pose identity() { return Pose{}; }

    /// Position I_r_OC of the center of mass, inertial basis (metres).
    const Vector3r& position() const { return m_I_r_OC; }
    /// Unit quaternion q_IB of the transformation matrix A_IB; represents the orientation.
    const Quaternion4r& quaternion() const { return m_q_IB; }
    /// Transformation matrix A_IB from body-basis to inertial-basis coordinates; represents the
    /// orientation, always consistent with quaternion().
    const Matrix33r& transformationMatrix() const { return m_A_IB; }

    void setPosition(const Vector3r& I_r_OC) { m_I_r_OC = I_r_OC; }
    /// Sets q_IB (normalised; a non-finite or zero quaternion gives the identity) and A_IB.
    void setQuaternion(const Quaternion4r& q_IB) {
        Quaternion4r q = q_IB;
        if (!q.coeffs().allFinite() || q.coeffs().squaredNorm() <= std::numeric_limits<real_t>::epsilon()) {
            q = Quaternion4r::Identity();
        } else {
            q.normalize();
        }
        m_q_IB = q;
        m_A_IB = q.toRotationMatrix();
    }

    /// Point P fixed to the body: I_r_OP = I_r_OC + A_IB B_r_CP.
    Vector3r bodyPointToInertial(const Vector3r& B_r_CP) const { return m_I_r_OC + m_A_IB * B_r_CP; }
    /// Point P given in the inertial basis, seen from the body: B_r_CP = A_IB^T (I_r_OP - I_r_OC).
    Vector3r inertialPointToBody(const Vector3r& I_r_OP) const { return m_A_IB.transpose() * (I_r_OP - m_I_r_OC); }
    /// Coordinates of a vector x (direction, velocity, force, ...): I_x = A_IB B_x.
    Vector3r bodyVectorToInertial(const Vector3r& B_x) const { return m_A_IB * B_x; }
    /// Coordinates of a vector x (direction, velocity, force, ...): B_x = A_IB^T I_x.
    Vector3r inertialVectorToBody(const Vector3r& I_x) const { return m_A_IB.transpose() * I_x; }

    /// Composition: *this is the pose of a reference frame R (I_r_OR, A_IR; R names its origin and its basis),
    /// @p relative the pose of a body B given relative to R (R_r_RC, A_RB). Returns the pose of B:
    /// I_r_OC = I_r_OR + A_IR R_r_RC, q_IB = q_IR q_RB.
    Pose operator*(const Pose& relative) const { return Pose(bodyPointToInertial(relative.m_I_r_OC), m_q_IB * relative.m_q_IB); }
    /// Inverse pose: the inertial frame seen from the body, (-A_IB^T I_r_OC, q_IB^*).
    Pose inverse() const { return Pose(-inertialVectorToBody(m_I_r_OC), m_q_IB.conjugate()); }

   private:
    Vector3r m_I_r_OC{Vector3r::Zero()};
    Quaternion4r m_q_IB{Quaternion4r::Identity()};
    Matrix33r m_A_IB{Matrix33r::Identity()};
};

/// Kinematic state of a body: pose, velocity I_v_C of the center of mass and angular velocity
/// B_omega_IB of the body basis relative to the inertial basis (stored in the body basis).
class BodyState {
   public:
    /// Identity pose, at rest.
    BodyState() = default;
    /// @param I_v_C Velocity of the center of mass, inertial basis (m/s).
    /// @param B_omega_IB Angular velocity, body basis (rad/s).
    explicit BodyState(const Pose& pose, const Vector3r& I_v_C = Vector3r::Zero(), const Vector3r& B_omega_IB = Vector3r::Zero())
        : m_pose(pose), m_I_v_C(I_v_C), m_B_omega_IB(B_omega_IB) {}

    const Pose& pose() const { return m_pose; }
    /// Position I_r_OC of the center of mass, inertial basis (metres).
    const Vector3r& position() const { return m_pose.position(); }
    /// Unit quaternion q_IB of the transformation matrix A_IB; represents the orientation.
    const Quaternion4r& quaternion() const { return m_pose.quaternion(); }
    /// Transformation matrix A_IB from body-basis to inertial-basis coordinates; represents the orientation.
    const Matrix33r& transformationMatrix() const { return m_pose.transformationMatrix(); }

    /// Velocity of the center of mass: I_v_C (Basis::Inertial) or B_v_C = A_IB^T I_v_C (Basis::Body).
    Vector3r linearVelocity(Basis basis) const { return basis == Basis::Inertial ? m_I_v_C : m_pose.inertialVectorToBody(m_I_v_C); }
    /// Angular velocity of the body basis relative to the inertial basis: B_omega_IB (Basis::Body) or
    /// I_omega_IB = A_IB B_omega_IB (Basis::Inertial).
    Vector3r angularVelocity(Basis basis) const { return basis == Basis::Body ? m_B_omega_IB : m_pose.bodyVectorToInertial(m_B_omega_IB); }
    /// Velocity of the point P fixed to the body, v_P = v_C + omega_IB x r_CP, in the requested basis.
    /// @param B_r_CP Position of P relative to the center of mass, body basis.
    Vector3r pointVelocity(const Vector3r& B_r_CP, Basis basis) const {
        const Vector3r B_v_P = m_pose.inertialVectorToBody(m_I_v_C) + m_B_omega_IB.cross(B_r_CP);
        if (basis == Basis::Body) return B_v_P;
        return m_I_v_C + m_pose.bodyVectorToInertial(m_B_omega_IB).cross(m_pose.bodyVectorToInertial(B_r_CP));
    }

    void setPose(const Pose& pose) { m_pose = pose; }
    /// Sets the velocity of the center of mass, given in @p basis.
    void setLinearVelocity(const Vector3r& v_C, Basis basis) { m_I_v_C = basis == Basis::Inertial ? v_C : m_pose.bodyVectorToInertial(v_C); }
    /// Sets the angular velocity of the body basis relative to the inertial basis, given in @p basis.
    void setAngularVelocity(const Vector3r& omega_IB, Basis basis) { m_B_omega_IB = basis == Basis::Body ? omega_IB : m_pose.inertialVectorToBody(omega_IB); }

   private:
    Pose m_pose{};
    Vector3r m_I_v_C{Vector3r::Zero()};
    Vector3r m_B_omega_IB{Vector3r::Zero()};
};

/// Axis-aligned box shape. Half-extents are in the body basis.
struct CubeShape {
    /// Half-extents along local x, y, z axes (metres).
    Vector3r halfExtents{Vector3r::Zero()};
    CubeShape() = default;
    explicit CubeShape(const Vector3r& he) : halfExtents(he) {}
};

/// Infinite flat surface (collision-wise). The visual quad is finite.
/// Use with @ref PhysicsEngine::addStaticBody — PlaneShape has no inertia.
struct PlaneShape {
    /// Outward surface normal, inertial basis.
    Vector3r normal{Vector3r(0, 0, 1)};
    /// Up direction for the visual quad.
    Vector3r up{Vector3r(0, 1, 0)};
    /// Visual half-width along the tangent axis (metres).
    real_t sizeX{5};
    /// Visual half-width along the up axis (metres).
    real_t sizeY{5};
    PlaneShape() = default;
    PlaneShape(const Vector3r& n, const Vector3r& u, real_t sx, real_t sy) : normal(n), up(u), sizeX(sx), sizeY(sy) {}
};

/// Cylinder capped with two hemispheres. Long axis runs along the z-axis of the shape basis S.
struct CapsuleShape {
    /// Hemisphere cap radius (metres). Total extent along the shape's z-axis: ±(halfLength + radius).
    real_t radius{0};
    /// Half-length of the cylindrical shaft between the two caps (metres).
    real_t halfLength{0};
    /// Transformation matrix from the shape basis S to the body basis B (identity: long axis = body z-axis).
    Matrix33r A_BS{Matrix33r::Identity()};
    CapsuleShape() = default;
    CapsuleShape(real_t r, real_t h, const Matrix33r& A_BS_ = Matrix33r::Identity()) : radius(r), halfLength(h), A_BS(A_BS_) {}
};

/// Flat-ended cylinder. Long axis runs along the body's local z-axis.
struct CylinderShape {
    /// Barrel radius (metres).
    real_t radius{0};
    /// Half of the total cylinder height (metres).
    real_t halfLength{0};
    CylinderShape() = default;
    CylinderShape(real_t r, real_t h) : radius(r), halfLength(h) {}
};

/// Right circular cone. Tip points along the body's local +z axis.
struct ConeShape {
    /// Base radius (metres).
    real_t radius{0};
    /// Full height from base to tip (metres).
    real_t height{0};
    ConeShape() = default;
    ConeShape(real_t r, real_t h) : radius(r), height(h) {}
};

/// Sphere shape.
struct SphereShape {
    /// Sphere radius (metres).
    real_t radius{0};
    SphereShape() = default;
    explicit SphereShape(real_t r) : radius(r) {}
};

/// Triangle mesh shape loaded from an OBJ or STL file.
/// The mesh is normalised to its principal-axes frame and volume-weighted CoM.
struct MeshShape {
    /// Path to the OBJ or STL file on disk.
    std::string path;
    /// Per-axis scale applied to the mesh on load. Use (0.001,0.001,0.001) for mm→m conversion.
    Vector3r scale{1, 1, 1};
    /// When true, replace the exact mesh hull with its axis-aligned bounding box for collision.
    bool use_bbox_collider{false};
    /// When true, also render the bounding box in the VTK output (only meaningful with use_bbox_collider).
    bool show_collider{false};
    /// When true, collide with the mesh as a convex polyhedron built from its vertices and
    /// triangles (the mesh must be closed and convex). Unlike a general triangle mesh, which yields
    /// one contact point per intersecting triangle, a convex collider yields full contact patches
    /// against primitives (e.g. the corners of a box lying on it).
    bool convex{false};
    MeshShape() = default;
    explicit MeshShape(const std::string& p, bool bbox = false, bool showCol = false) : path(p), use_bbox_collider(bbox), show_collider(showCol) {}
    MeshShape(const std::string& p, const Vector3r& s, bool bbox = false, bool showCol = false) : path(p), scale(s), use_bbox_collider(bbox), show_collider(showCol) {}
};

/// Physical properties and pipeline flags for a rigid body.
struct RigidProps {
    /// Body mass (kg). Takes priority over @p density when both are set.
    /// If neither is set the body is created with zero mass and treated as static.
    std::optional<real_t> mass;
    /// Density (kg/m³). Multiplied by the shape volume to compute mass when @p mass is unset.
    std::optional<real_t> density;
    /// Coulomb friction coefficient. Negative value (-1) means use Config::friction_default_mu.
    real_t friction = -1;
    /// Normal coefficient of restitution. Negative value (-1) means use Config::restitution_default_normal.
    real_t restitution_normal = -1;
    /// Tangential coefficient of restitution. Negative value (-1) means use Config::restitution_default_tangential.
    real_t restitution_tangential = -1;
    /// Register this body with the collision detection system.
    bool collidable = true;
    /// Include this body in VTK output.
    bool visual = true;

    RigidProps() = default;
    explicit RigidProps(real_t m) : mass(m) {}
    RigidProps(real_t m, real_t fric, bool vis = true, bool coll = true) : mass(m), friction(fric), collidable(coll), visual(vis) {}

    static RigidProps withDensity(real_t rho) {
        RigidProps p;
        p.density = rho;
        return p;
    }
};

enum class BeamColliderMode { RigidBodyPrimitive, InterSegmentHull };
enum class BeamCrossSectionType { Square, Triangle, Round, Polygon };

struct BeamCrossSection; // Forward declaration for recursive type usage in BeamHullShape
using CrossSectionEvaluator = std::function<BeamCrossSection(real_t s)>;

struct BeamCrossSection {
    real_t width{0};   
    real_t height{0};  
    real_t radius{0};  
    std::vector<Vector2r> polygon;  
    BeamCrossSectionType type{BeamCrossSectionType::Square};
    std::optional<CrossSectionEvaluator> evaluator;

    static Vector2r centroidOf(const std::vector<Vector2r>& poly);
    static std::vector<Vector2r> recenter(const std::vector<Vector2r>& poly);

    static BeamCrossSection rectangular(real_t w, real_t h);
    static BeamCrossSection triangle(real_t w, real_t h);
    static BeamCrossSection round(real_t radius, size_t numSegments = 8);
    static BeamCrossSection custom(const std::vector<Vector2r>& poly);

    static BeamCrossSection procedural(CrossSectionEvaluator eval) {
        BeamCrossSection sec;
        sec.evaluator = std::move(eval);
        return sec;
    }

    real_t area() const;
    real_t Iy() const;
    real_t Iz() const;
    real_t Jp() const;               // polar moment Iy + Iz (rotary inertia)
    real_t torsionConstant() const;  // Saint-Venant torsion constant J (torsional stiffness G J)
    real_t maxAbsY() const;
    real_t maxAbsX() const;
    real_t sectionModulus() const;
    BeamCrossSection evaluate(real_t s) const { return evaluator ? (*evaluator)(s) : *this; }
};

struct BeamHullShape {
    BeamCrossSection cross_section;
    float length{0};

    BeamHullShape() = default;
    explicit BeamHullShape(const BeamCrossSection& cs, float len);
};

using RigidShape = std::variant<CubeShape, PlaneShape, CapsuleShape, CylinderShape, ConeShape, SphereShape, MeshShape, BeamHullShape>;

enum class BeamRestConfiguration { Initial, Straight };

struct BeamSpringParams {
    real_t E{0};
    real_t nu{0};
    Vector3r scaleKe{Vector3r::Ones()};
    Vector3r scaleKf{Vector3r::Ones()};
    std::optional<Vector3r> Ke_direct;
    std::optional<Vector3r> Kf_direct;
    BeamRestConfiguration restConfiguration{BeamRestConfiguration::Initial};
    std::optional<real_t> axialPretension;
    real_t dampingFactor = 0.0;

    BeamSpringParams() = default;
    BeamSpringParams(const Vector3r& Ke_in, const Vector3r& Kf_in, real_t dampingFactor_in = 0.0);

    Vector3r Ke(real_t segLen, const BeamCrossSection& sec) const;
    Vector3r Kf(real_t segLen, const BeamCrossSection& sec) const;
    void setDampingFromFactor(real_t d);
    BeamSpringParams& relaxedInInitialConfiguration();
    BeamSpringParams& relaxedInStraightConfiguration();
    BeamSpringParams& withAxialPretension(real_t relativeStrain);

    static BeamSpringParams fromMaterial(real_t E_in, real_t nu_in, real_t axialScale = (real_t)1, 
                                          real_t shearScale = (real_t)1, real_t torsionScale = (real_t)1, 
                                          real_t bendYScale = (real_t)1, real_t bendZScale = (real_t)1, 
                                          real_t dampingFactor_in = (real_t)0);
};

}  // namespace cardillo::physics
