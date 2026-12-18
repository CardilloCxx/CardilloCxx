#pragma once

#include <limits>

#include "../../misc/types.hpp"

/// Parameters of the joints created by PhysicsEngine (addDistance, addFixed, addJoint, addTranslational,
/// addRotational, addHinge). Stiffness infinity makes a row a perfect constraint, stiffness zero leaves it free.
namespace cardillo::physics {

/// Handle of a joint, returned by the PhysicsEngine::add... joint functions.
struct JointId {
    size_t index{0};
};

/// Options shared by all joints, chained from the parameters of the joint (CRTP).
template <class Derived>
class JointOptions {
   public:
    /// Disable collisions between the two bodies of the joint (see PhysicsEngine::disableCollision()).
    /// Rejected for a joint to the inertial frame.
    Derived& noCollision() {
        m_no_collision = true;
        return static_cast<Derived&>(*this);
    }
    bool disablesCollision() const { return m_no_collision; }

   private:
    bool m_no_collision{false};
};

namespace detail {
inline Vector3r rigidRows() { return Vector3r::Constant(std::numeric_limits<real_t>::infinity()); }
}  // namespace detail

/// Distance between a point P1 of body 1 and a point P2 of body 2:
///
///     DistanceParams().at1(B1_r_C1P1).at2(B2_r_C2P2).stiffness(k).damping(d).length(l)
class DistanceParams : public JointOptions<DistanceParams> {
   public:
    /// Point P1 relative to the center of mass of body 1, body basis B1 (metres); default the center of mass.
    DistanceParams& at1(const Vector3r& B1_r_C1P1) {
        m_B1_r_C1P1 = B1_r_C1P1;
        return *this;
    }
    /// Point P2 relative to the center of mass of body 2, body basis B2 (metres); default the center of mass.
    DistanceParams& at2(const Vector3r& B2_r_C2P2) {
        m_B2_r_C2P2 = B2_r_C2P2;
        return *this;
    }
    /// Stiffness (N/m); infinite (perfect constraint) if not set.
    DistanceParams& stiffness(real_t k) {
        m_stiffness = k;
        return *this;
    }
    /// Damping (N s/m).
    DistanceParams& damping(real_t d) {
        m_damping = d;
        return *this;
    }
    /// Rest length (metres); the initial distance if not set.
    DistanceParams& length(real_t l) {
        m_length = l;
        return *this;
    }

    const Vector3r& at1() const { return m_B1_r_C1P1; }
    const Vector3r& at2() const { return m_B2_r_C2P2; }
    real_t stiffness() const { return m_stiffness; }
    real_t damping() const { return m_damping; }
    const std::optional<real_t>& length() const { return m_length; }

   private:
    Vector3r m_B1_r_C1P1{Vector3r::Zero()};
    Vector3r m_B2_r_C2P2{Vector3r::Zero()};
    real_t m_stiffness{std::numeric_limits<real_t>::infinity()};
    real_t m_damping{0};
    std::optional<real_t> m_length;
};

/// Rigid connection of two bodies (or of one body to the inertial frame); only the options.
class FixedParams : public JointOptions<FixedParams> {};

/// Joint with springs and dampers on the three translational and the three rotational rows of the joint frame:
///
///     JointParams().translationStiffness(K).rotationStiffness(K_rot).rotationDamping(D_rot)
///
/// Default: translation locked, rotation free.
class JointParams : public JointOptions<JointParams> {
   public:
    JointParams& translationStiffness(const Vector3r& K) {
        m_K_trans = K;
        return *this;
    }
    JointParams& translationDamping(const Vector3r& D) {
        m_D_trans = D;
        return *this;
    }
    JointParams& rotationStiffness(const Vector3r& K) {
        m_K_rot = K;
        return *this;
    }
    JointParams& rotationDamping(const Vector3r& D) {
        m_D_rot = D;
        return *this;
    }

    const Vector3r& translationStiffness() const { return m_K_trans; }
    const Vector3r& translationDamping() const { return m_D_trans; }
    const Vector3r& rotationStiffness() const { return m_K_rot; }
    const Vector3r& rotationDamping() const { return m_D_rot; }

   private:
    Vector3r m_K_trans{detail::rigidRows()};
    Vector3r m_D_trans{Vector3r::Zero()};
    Vector3r m_K_rot{Vector3r::Zero()};
    Vector3r m_D_rot{Vector3r::Zero()};
};

/// Translational rows only (rotation free); default all three locked.
class TranslationalParams : public JointOptions<TranslationalParams> {
   public:
    TranslationalParams& stiffness(const Vector3r& K) {
        m_K = K;
        return *this;
    }
    TranslationalParams& damping(const Vector3r& D) {
        m_D = D;
        return *this;
    }

    const Vector3r& stiffness() const { return m_K; }
    const Vector3r& damping() const { return m_D; }

   private:
    Vector3r m_K{detail::rigidRows()};
    Vector3r m_D{Vector3r::Zero()};
};

/// Rotational rows only (translation free); default all three locked.
class RotationalParams : public JointOptions<RotationalParams> {
   public:
    RotationalParams& stiffness(const Vector3r& K) {
        m_K = K;
        return *this;
    }
    RotationalParams& damping(const Vector3r& D) {
        m_D = D;
        return *this;
    }

    const Vector3r& stiffness() const { return m_K; }
    const Vector3r& damping() const { return m_D; }

   private:
    Vector3r m_K{detail::rigidRows()};
    Vector3r m_D{Vector3r::Zero()};
};

/// Hinge about the x-axis of the joint frame: the other two rotations locked, a torsional spring and damper
/// on the hinge axis, translation locked by default:
///
///     HingeParams().axisStiffness(k).axisDamping(d)
class HingeParams : public JointOptions<HingeParams> {
   public:
    /// Torsional stiffness about the hinge axis (N m/rad); free if not set.
    HingeParams& axisStiffness(real_t k) {
        m_K_axis = k;
        return *this;
    }
    /// Torsional damping about the hinge axis (N m s/rad).
    HingeParams& axisDamping(real_t d) {
        m_D_axis = d;
        return *this;
    }
    HingeParams& translationStiffness(const Vector3r& K) {
        m_K_trans = K;
        return *this;
    }
    HingeParams& translationDamping(const Vector3r& D) {
        m_D_trans = D;
        return *this;
    }

    real_t axisStiffness() const { return m_K_axis; }
    real_t axisDamping() const { return m_D_axis; }
    const Vector3r& translationStiffness() const { return m_K_trans; }
    const Vector3r& translationDamping() const { return m_D_trans; }

   private:
    real_t m_K_axis{0};
    real_t m_D_axis{0};
    Vector3r m_K_trans{detail::rigidRows()};
    Vector3r m_D_trans{Vector3r::Zero()};
};

}  // namespace cardillo::physics
