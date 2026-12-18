#pragma once

#include <algorithm>
#include <limits>
#include <optional>
#include <string>
#include <utility>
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

/// Kinematic state of a body: pose, velocity of the center of mass and angular velocity of the body basis
/// relative to the inertial basis. Built with chained setters, in any order:
///
///     BodyState().position(I_r_OC).orientation(q_IB).velocity(I_v_C).angularVelocity(B_omega_IB)
///
/// Velocities keep the basis they were given in and are converted with the pose when read, so a later
/// orientation() does not change their meaning.
///
/// relativeTo(parent) places the body relative to the body @p parent, resolved by the engine when the body is
/// created: position() and orientation() are then R_r_RC and q_RB in the frame R of the parent (its center of
/// mass and body basis), and the body moves rigidly with the parent plus the velocities given here
/// (v_C = v_R + omega_IR x r_RC + v_rel, omega_IB = omega_IR + omega_rel; Basis::Inertial gives the relative
/// velocities in inertial coordinates, Basis::Body in the basis of the new body).
class BodyState {
   public:
    /// Identity pose, at rest.
    BodyState() = default;

    /// Sets position and orientation.
    BodyState& pose(const Pose& pose) {
        m_pose = pose;
        return *this;
    }
    /// Position I_r_OC of the center of mass (metres); R_r_RC with relativeTo().
    BodyState& position(const Vector3r& I_r_OC) {
        m_pose.setPosition(I_r_OC);
        return *this;
    }
    /// Orientation q_IB (normalised, see Pose::setQuaternion()); q_RB with relativeTo().
    BodyState& orientation(const Quaternion4r& q_IB) {
        m_pose.setQuaternion(q_IB);
        return *this;
    }
    /// Velocity of the center of mass (m/s), given in @p basis.
    BodyState& velocity(const Vector3r& v_C, Basis basis = Basis::Inertial) {
        m_v_C = v_C;
        m_v_basis = basis;
        return *this;
    }
    /// Angular velocity of the body basis relative to the inertial basis (rad/s), given in @p basis.
    BodyState& angularVelocity(const Vector3r& omega_IB, Basis basis = Basis::Body) {
        m_omega_IB = omega_IB;
        m_omega_basis = basis;
        return *this;
    }
    /// Places the body relative to the body @p parent (see the class documentation).
    BodyState& relativeTo(entt::entity parent) {
        m_parent = parent;
        return *this;
    }

    /// Parent body set by relativeTo(), if any.
    const std::optional<entt::entity>& parent() const { return m_parent; }
    /// Absolute state of a body given relative to a parent in state @p parentState (see the class
    /// documentation); the result has no parent.
    BodyState resolvedRelativeTo(const BodyState& parentState) const {
        BodyState state;
        state.pose(parentState.pose() * m_pose);
        state.velocity(parentState.pointVelocity(m_pose.position(), Basis::Inertial) + relativeInertial(state.m_pose, m_v_C, m_v_basis));
        state.angularVelocity(parentState.angularVelocity(Basis::Inertial) + relativeInertial(state.m_pose, m_omega_IB, m_omega_basis), Basis::Inertial);
        return state;
    }

    const Pose& pose() const { return m_pose; }
    /// Position I_r_OC of the center of mass, inertial basis (metres).
    const Vector3r& position() const { return m_pose.position(); }
    /// Unit quaternion q_IB of the transformation matrix A_IB; represents the orientation.
    const Quaternion4r& quaternion() const { return m_pose.quaternion(); }
    /// Transformation matrix A_IB from body-basis to inertial-basis coordinates; represents the orientation.
    const Matrix33r& transformationMatrix() const { return m_pose.transformationMatrix(); }

    /// Velocity of the center of mass: I_v_C (Basis::Inertial) or B_v_C = A_IB^T I_v_C (Basis::Body).
    Vector3r linearVelocity(Basis basis) const { return convert(m_v_C, m_v_basis, basis); }
    /// Angular velocity of the body basis relative to the inertial basis: B_omega_IB (Basis::Body) or
    /// I_omega_IB = A_IB B_omega_IB (Basis::Inertial).
    Vector3r angularVelocity(Basis basis) const { return convert(m_omega_IB, m_omega_basis, basis); }
    /// Velocity of the point P fixed to the body, v_P = v_C + omega_IB x r_CP, in the requested basis.
    /// @param B_r_CP Position of P relative to the center of mass, body basis.
    /// @param basis Basis of the returned velocity.
    Vector3r pointVelocity(const Vector3r& B_r_CP, Basis basis) const {
        if (basis == Basis::Body) return linearVelocity(Basis::Body) + angularVelocity(Basis::Body).cross(B_r_CP);
        return linearVelocity(Basis::Inertial) + angularVelocity(Basis::Inertial).cross(m_pose.bodyVectorToInertial(B_r_CP));
    }

   private:
    /// Coordinates of a vector x given in basis @p from, in basis @p to.
    Vector3r convert(const Vector3r& x, Basis from, Basis to) const {
        if (from == to) return x;
        return to == Basis::Inertial ? m_pose.bodyVectorToInertial(x) : m_pose.inertialVectorToBody(x);
    }
    /// Inertial coordinates of a relative velocity x given in @p basis of a body with pose @p pose.
    static Vector3r relativeInertial(const Pose& pose, const Vector3r& x, Basis basis) { return basis == Basis::Inertial ? x : pose.bodyVectorToInertial(x); }

    Pose m_pose{};
    Vector3r m_v_C{Vector3r::Zero()};
    Basis m_v_basis{Basis::Inertial};
    Vector3r m_omega_IB{Vector3r::Zero()};
    Basis m_omega_basis{Basis::Body};
    std::optional<entt::entity> m_parent{};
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

/// Triangle mesh shape loaded from an OBJ or STL file:
///
///     MeshShape("res/meshes/gear.obj").scale(Vector3r::Constant(1e-3)).convex()
///
/// A dynamic mesh body is normalised to its principal-axes frame and volume-weighted center of mass.
class MeshShape {
   public:
    /// @param path OBJ or STL file on disk.
    explicit MeshShape(std::string path) : m_path(std::move(path)) {}

    /// Per-axis scale applied to the mesh on load, e.g. (0.001, 0.001, 0.001) for mm to m.
    MeshShape& scale(const Vector3r& s) {
        m_scale = s;
        return *this;
    }
    /// Collide with the mesh as a convex polyhedron built from its vertices and triangles (the mesh must be
    /// closed and convex). Unlike a general triangle mesh, which yields one contact point per intersecting
    /// triangle, a convex collider yields full contact patches against primitives (e.g. the corners of a box
    /// lying on it).
    MeshShape& convex() {
        m_convex = true;
        return *this;
    }
    /// Collide with the axis-aligned bounding box of the mesh instead of the mesh.
    MeshShape& boundingBoxCollider() {
        m_bbox_collider = true;
        return *this;
    }
    /// Also render the bounding box collider in the VTK output (only with boundingBoxCollider()).
    MeshShape& showCollider() {
        m_show_collider = true;
        return *this;
    }

    const std::string& path() const { return m_path; }
    const Vector3r& scale() const { return m_scale; }
    bool isConvex() const { return m_convex; }
    bool hasBoundingBoxCollider() const { return m_bbox_collider; }
    bool showsCollider() const { return m_show_collider; }

   private:
    std::string m_path;
    Vector3r m_scale{Vector3r::Ones()};
    bool m_convex{false};
    bool m_bbox_collider{false};
    bool m_show_collider{false};
};

/// Physical properties and pipeline flags of a rigid body:
///
///     RigidProps().density(rho).friction(mu).restitution(e_N, e_T)
///
/// A dynamic body (PhysicsEngine::addRigidBody) needs a mass or a density; a static body
/// (PhysicsEngine::addStaticBody) has neither.
class RigidProps {
   public:
    RigidProps() = default;

    /// Body mass (kg). Takes priority over the density.
    RigidProps& mass(real_t m) {
        m_mass = m;
        return *this;
    }
    /// Density (kg/m^3), multiplied by the shape volume to give the mass when no mass is set.
    RigidProps& density(real_t rho) {
        m_density = rho;
        return *this;
    }
    /// Coulomb friction coefficient; Config::friction_default_mu if not set.
    RigidProps& friction(real_t mu) {
        m_friction = mu;
        return *this;
    }
    /// Normal and tangential coefficients of restitution; Config::restitution_default_normal and
    /// restitution_default_tangential if not set.
    RigidProps& restitution(real_t normal, real_t tangential) {
        m_restitution_normal = normal;
        m_restitution_tangential = tangential;
        return *this;
    }
    /// Leave the body out of the VTK output.
    RigidProps& invisible() {
        m_visible = false;
        return *this;
    }
    /// Give the body no collider: it takes part in no contact.
    RigidProps& noCollider() {
        m_collidable = false;
        return *this;
    }

    const std::optional<real_t>& mass() const { return m_mass; }
    const std::optional<real_t>& density() const { return m_density; }
    const std::optional<real_t>& friction() const { return m_friction; }
    const std::optional<real_t>& restitutionNormal() const { return m_restitution_normal; }
    const std::optional<real_t>& restitutionTangential() const { return m_restitution_tangential; }
    bool isVisible() const { return m_visible; }
    bool isCollidable() const { return m_collidable; }

   private:
    std::optional<real_t> m_mass;
    std::optional<real_t> m_density;
    std::optional<real_t> m_friction;
    std::optional<real_t> m_restitution_normal;
    std::optional<real_t> m_restitution_tangential;
    bool m_visible{true};
    bool m_collidable{true};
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

/// Spring parameters of the Cosserat rod elements of a beam:
///
///     BeamSprings::fromMaterial(E, nu).damping(0.01).relaxedInStraightConfiguration()
struct BeamSprings {
    real_t E{0};
    real_t nu{0};
    Vector3r scaleKe{Vector3r::Ones()};
    Vector3r scaleKf{Vector3r::Ones()};
    std::optional<Vector3r> Ke_direct;
    std::optional<Vector3r> Kf_direct;
    BeamRestConfiguration restConfiguration{BeamRestConfiguration::Initial};
    std::optional<real_t> axialPretension;
    real_t dampingFactor = 0.0;

    BeamSprings() = default;

    /// Stiffnesses from Young's modulus @p E_in (Pa) and Poisson's ratio @p nu_in and the cross-section of each element.
    static BeamSprings fromMaterial(real_t E_in, real_t nu_in);
    /// Element stiffnesses given directly: @p Ke_in (axial, shear y, shear z) and @p Kf_in (torsion, bending y, bending z).
    static BeamSprings fromStiffness(const Vector3r& Ke_in, const Vector3r& Kf_in);

    Vector3r Ke(real_t segLen, const BeamCrossSection& sec) const;
    Vector3r Kf(real_t segLen, const BeamCrossSection& sec) const;

    /// Damping factor of the elements (damping = factor * stiffness).
    BeamSprings& damping(real_t factor);
    /// Scale of the axial stiffness.
    BeamSprings& axialScale(real_t s);
    /// Scale of both shear stiffnesses.
    BeamSprings& shearScale(real_t s);
    /// Scale of the torsional stiffness.
    BeamSprings& torsionScale(real_t s);
    /// Scales of the bending stiffnesses about the y- and z-axes of the cross-section.
    BeamSprings& bendingScale(real_t y, real_t z);
    BeamSprings& relaxedInInitialConfiguration();
    BeamSprings& relaxedInStraightConfiguration();
    BeamSprings& withAxialPretension(real_t relativeStrain);
};

/// Root and tip node of a beam.
struct BeamEnds {
    entt::entity root{entt::null};
    entt::entity tip{entt::null};
};

/// Description of a beam sampled from one or several splines (PhysicsEngine::createBeam, createBeams):
///
///     BeamDesc(section).springs(springs).segments(n).props(RigidProps().density(rho)).hullCollider()
///
/// springs() and segments() are required. The state is the rigid motion of the whole beam: its pose places
/// the spline (center of mass of the spline at the position) and every node moves rigidly with it.
class BeamDesc {
   public:
    explicit BeamDesc(const BeamCrossSection& section) : m_section(section) {}

    BeamDesc& springs(const BeamSprings& springs) {
        m_springs = springs;
        return *this;
    }
    /// Number of segments, distributed over the splines by length.
    BeamDesc& segments(size_t n) {
        m_segments = n;
        return *this;
    }
    BeamDesc& state(const BodyState& state) {
        m_state = state;
        return *this;
    }
    /// Properties of the whole beam; a mass is distributed over the segments by length, a density gives
    /// every segment the mass of its cross-section times its length.
    BeamDesc& props(const RigidProps& props) {
        m_props = props;
        return *this;
    }
    /// Collide with the convex hulls between neighbouring nodes (BeamColliderMode::InterSegmentHull)
    /// instead of a box or capsule per segment.
    BeamDesc& hullCollider() {
        m_collider_mode = BeamColliderMode::InterSegmentHull;
        return *this;
    }

    const BeamCrossSection& section() const { return m_section; }
    const std::optional<BeamSprings>& springs() const { return m_springs; }
    const std::optional<size_t>& segments() const { return m_segments; }
    const BodyState& state() const { return m_state; }
    const RigidProps& props() const { return m_props; }
    BeamColliderMode colliderMode() const { return m_collider_mode; }

   private:
    BeamCrossSection m_section;
    std::optional<BeamSprings> m_springs;
    std::optional<size_t> m_segments;
    BodyState m_state{};
    RigidProps m_props{};
    BeamColliderMode m_collider_mode{BeamColliderMode::RigidBodyPrimitive};
};

/// Description of a soft body: the vertices of an OBJ mesh become point masses, its edges distance springs:
///
///     SoftBodyDesc("res/meshes/sphere.obj").stiffness(k).damping(d).state(state).mass(m)
///
/// The state is that of the mesh frame; all nodes move rigidly with it.
class SoftBodyDesc {
   public:
    explicit SoftBodyDesc(std::string path) : m_path(std::move(path)) {}

    /// Stiffness of the edge springs (N/m); infinite (rigid edges) if not set.
    SoftBodyDesc& stiffness(real_t k) {
        m_stiffness = k;
        return *this;
    }
    /// Damping of the edge springs (N s/m).
    SoftBodyDesc& damping(real_t d) {
        m_damping = d;
        return *this;
    }
    SoftBodyDesc& state(const BodyState& state) {
        m_state = state;
        return *this;
    }
    /// Total mass (kg), divided equally over the nodes.
    SoftBodyDesc& mass(real_t m) {
        m_mass = m;
        return *this;
    }
    /// Collision radius of the nodes (metres).
    SoftBodyDesc& nodeRadius(real_t r) {
        m_node_radius = r;
        return *this;
    }

    const std::string& path() const { return m_path; }
    real_t stiffness() const { return m_stiffness; }
    real_t damping() const { return m_damping; }
    const BodyState& state() const { return m_state; }
    const std::optional<real_t>& mass() const { return m_mass; }
    real_t nodeRadius() const { return m_node_radius; }

   private:
    std::string m_path;
    real_t m_stiffness{std::numeric_limits<real_t>::infinity()};
    real_t m_damping{0};
    BodyState m_state{};
    std::optional<real_t> m_mass;
    real_t m_node_radius{(real_t)0.02};
};

}  // namespace cardillo::physics
