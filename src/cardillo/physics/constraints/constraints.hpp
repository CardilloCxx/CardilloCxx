#pragma once

#include <cmath>
#include <entt/entt.hpp>
#include <iostream>
#include <limits>
#include <optional>
#include "../../misc/types.hpp"
#include "../body_kinematics.hpp"
#include "../world.hpp"

namespace cardillo {
namespace physics {

// Aliases for compact Jacobian rows (1 x 6 per body)
using Row6r = Matrixr<1, 6>;

// Multi-row constraint result with dense row-storage for cleaner assembly
struct ConstraintResult {
    entt::entity entity1{entt::null};
    entt::entity entity2{entt::null};
    // Force directions of body 1 and body 2: each W* is 6 x N (columns = scalar constraint rows;
    // velocity rows: I_v_C, then B_omega_IB)
    MatrixXXr Wg1;
    MatrixXXr Wg2;
    MatrixXXr Wgamma1;
    MatrixXXr Wgamma2;
    VectorXr Crows;  // size N (compliances per spring row)
    VectorXr Arows;  // size N (compliances per damper row)

    VectorXr positionError;

    std::vector<bool> c_used;
    std::vector<bool> a_used;
};

/// Describes the position and orientation of a joint frame J relative to a reference frame R. The letter R
/// names both the origin and the basis of the reference frame: the center of mass and the body basis of
/// the body @p ref or, when @p ref is empty, the inertial frame (R = O as point, R = I as basis).
/// Column 0 of @p A_RJ is the primary (hinge) axis for revolute joints.
struct JointFrame {
    /// Joint origin J relative to the origin R of the reference frame, basis R (metres).
    Vector3r R_r_RJ{Vector3r::Zero()};
    /// Transformation matrix A_RJ from joint-basis to reference-basis coordinates. Column 0 is the hinge/primary axis.
    Matrix33r A_RJ{Matrix33r::Identity()};
    /// Optional reference entity whose frame defines R_r_RJ and A_RJ. Empty = inertial frame.
    std::optional<entt::entity> ref{std::nullopt};

    JointFrame() = default;
    JointFrame(entt::entity ref_) : ref(ref_) {}

    /// Joint frame with origin R_r_RJ whose x-axis (hinge axis) is @p xAxis, both given in the reference frame R;
    /// the y- and z-axes complete an orthonormal basis.
    static JointFrame fromAxis(const Vector3r& R_r_RJ, const Vector3r& xAxis, std::optional<entt::entity> ref = std::nullopt) {
        JointFrame jf;
        jf.R_r_RJ = R_r_RJ;
        jf.ref = ref;

        Vector3r yAxis = Vector3r::UnitY();
        if (std::abs(xAxis.dot(yAxis)) > (real_t)0.99) {
            yAxis = Vector3r::UnitZ();
        }
        Vector3r zAxis = xAxis.cross(yAxis).normalized();
        Vector3r yAxis_orth = zAxis.cross(xAxis).normalized();
        jf.A_RJ.col(0) = xAxis.normalized();
        jf.A_RJ.col(1) = yAxis_orth;
        jf.A_RJ.col(2) = zAxis;
        return jf;
    }
    JointFrame(const Vector3r& R_r_RJ_, const Matrix33r& A_RJ_ = Matrix33r::Identity(), std::optional<entt::entity> ref_ = std::nullopt) : R_r_RJ(R_r_RJ_), A_RJ(A_RJ_), ref(ref_) {}
};

// Joint frame J seen from body 1 and from body 2, taken from the reference configuration.
struct JointProperties {
    JointProperties() = default;

    explicit JointProperties(entt::registry& reg, entt::entity e1, entt::entity e2, const JointFrame& jf) : entity1(e1), entity2(e2) {
        // Pose of the reference frame R: I_r_OR and A_IR (identity for the inertial frame).
        const Pose refPose = jf.ref.has_value() ? readPose(reg, *jf.ref) : Pose::identity();
        const Pose pose1 = readPose(reg, e1);
        const Pose pose2 = readPose(reg, e2);

        const Vector3r I_r_OJ = refPose.bodyPointToInertial(jf.R_r_RJ);  // I_r_OR + A_IR R_r_RJ
        B1_r_C1J = pose1.inertialPointToBody(I_r_OJ);
        B2_r_C2J = pose2.inertialPointToBody(I_r_OJ);

        // A_BiJ = A_IBi^T A_IR A_RJ
        const Matrix33r A_IR = refPose.transformationMatrix();
        A_B1J = pose1.transformationMatrix().transpose() * A_IR * jf.A_RJ;
        A_B2J = pose2.transformationMatrix().transpose() * A_IR * jf.A_RJ;

        B1_r_C1J_skew = SkewSymmetricMatrix3r(B1_r_C1J);
        B2_r_C2J_skew = SkewSymmetricMatrix3r(B2_r_C2J);
    }

    Vector3r B1_r_C1J{Vector3r::Zero()};  // joint origin J relative to the center of mass C1, body basis B1
    Vector3r B2_r_C2J{Vector3r::Zero()};  // joint origin J relative to the center of mass C2, body basis B2
    // Joint basis seen from body 1 and from body 2 (both constant, taken from the reference
    // configuration, analogous to B1_r_C1J/B2_r_C2J). A_IJ1 = A_IB1 A_B1J and A_IJ2 = A_IB2 A_B2J
    // describe the same joint basis J via body 1 and via body 2; they coincide as long as the
    // rotational rows are satisfied, and their mismatch is what the rotational position error measures.
    Matrix33r A_B1J{Matrix33r::Identity()};
    Matrix33r A_B2J{Matrix33r::Identity()};
    Matrix33r B1_r_C1J_skew{Matrix33r::Zero()};
    Matrix33r B2_r_C2J_skew{Matrix33r::Zero()};

    // Joint offset J1_g = A_IJ1^T (I_r_OJ2 - I_r_OJ1) in the joint basis J1 of body 1, with
    // I_r_OJi = I_r_OCi + A_IBi Bi_r_CiJ the joint origin attached to body i.
    Vector3r compute_g(const Vector3r& I_r_OC1, const Vector3r& I_r_OC2, const Matrix33r& A_IB1, const Matrix33r& A_IB2) const {
        const Vector3r I_r_OJ1 = I_r_OC1 + A_IB1 * B1_r_C1J;
        const Vector3r I_r_OJ2 = I_r_OC2 + A_IB2 * B2_r_C2J;
        const Matrix33r A_IJ1 = A_IB1 * A_B1J;
        return A_IJ1.transpose() * (I_r_OJ2 - I_r_OJ1);
    }

    entt::entity entity1{entt::null};
    entt::entity entity2{entt::null};
};

// Base pattern: stores registry, the two bodies, their attachment points and shared helpers
class ConstraintPattern {
   public:
    ConstraintPattern(entt::registry& reg, entt::entity e1, entt::entity e2, index_t numRows);

    virtual ~ConstraintPattern() = default;

    entt::entity entity1() const { return m_entity1; }
    entt::entity entity2() const { return m_entity2; }

    // Compute the constraint data ready for assembly
    virtual ConstraintResult getConstraint() const = 0;

    virtual VectorXr getSource() const { return VectorXr::Zero(m_numRows); }
    // Integrates a prescribed rate chi = getSource() over one time step into the position-level
    // reference of the pattern, so that d/dt g = W^T u + chi holds for the position error as well.
    // Without it, the position-level force law would pull back
    // against the prescribed motion. Default: no prescribed rate, nothing to do.
    virtual void advancePrescribedMotion(real_t /*dt*/) {}
    virtual void setScalarVelocity(real_t /*v*/) { std::cerr << "Warning: setScalarVelocity not implemented for this constraint pattern" << std::endl; }
    virtual void setLinearVelocity(const Vector3r& /*v*/) { std::cerr << "Warning: setLinearVelocity not implemented for this constraint pattern" << std::endl; }
    virtual void setAngularVelocity(const Vector3r& /*w*/) { std::cerr << "Warning: setAngularVelocity not implemented for this constraint pattern" << std::endl; }

    /// Current attachment points I_r_OP1 and I_r_OP2 of body 1 and body 2, inertial basis.
    bool getAttachPointsInertial(Vector3r& I_r_OP1, Vector3r& I_r_OP2) const;

   protected:
    // Current poses of both bodies and their attachment points P1, P2
    struct Attachments {
        Quaternion4r q_IB1{Quaternion4r::Identity()};
        Quaternion4r q_IB2{Quaternion4r::Identity()};  // in the hemisphere of q_IB1
        Matrix33r A_IB1{Matrix33r::Identity()};
        Matrix33r A_IB2{Matrix33r::Identity()};
        Vector3r I_r_OC1{Vector3r::Zero()};   // centers of mass
        Vector3r I_r_OC2{Vector3r::Zero()};
        Vector3r I_r_C1P1{Vector3r::Zero()};  // attachment points relative to the centers of mass
        Vector3r I_r_C2P2{Vector3r::Zero()};
        Vector3r I_r_OP1{Vector3r::Zero()};   // attachment points
        Vector3r I_r_OP2{Vector3r::Zero()};
    };

    Attachments computeAttachments() const;
    // Shared compliance helpers to avoid duplication in patterns
    static real_t stiffnessToCompliance(real_t k);
    static void fillCompliance3(VectorXr& dst, int offset, const Vector3r& K);
    static void setCompliance1(VectorXr& dst, int idx, real_t k);

    entt::registry* m_reg{nullptr};
    entt::entity m_entity1{entt::null};
    entt::entity m_entity2{entt::null};

    // Attachment points relative to the centers of mass, body bases
    Vector3r m_B1_r_C1P1{Vector3r::Zero()};
    Vector3r m_B2_r_C2P2{Vector3r::Zero()};

    index_t m_numRows{0};
};

class LinearDistanceConstraint : public ConstraintPattern {
   public:
    // B1_r_C1P1, B2_r_C2P2: attachment points relative to the centers of mass, body bases
    LinearDistanceConstraint(entt::registry& reg, entt::entity e1, entt::entity e2, const Vector3r& B1_r_C1P1 = Vector3r::Zero(), const Vector3r& B2_r_C2P2 = Vector3r::Zero(),
                             real_t stiffness = std::numeric_limits<real_t>::infinity(), real_t damping = (real_t)0, std::optional<real_t> length = std::nullopt)
        : ConstraintPattern(reg, e1, e2, 1), m_k(stiffness), m_d(damping) {
        m_B1_r_C1P1 = B1_r_C1P1;
        m_B2_r_C2P2 = B2_r_C2P2;
        if (length) {
            L0 = *length;
        } else {
            const Attachments at = computeAttachments();
            L0 = (at.I_r_OP2 - at.I_r_OP1).norm();
        }
    }

    ConstraintResult getConstraint() const override;
    VectorXr getSource() const override { return VectorXr::Constant(1, scalarVelocity); }
    void setScalarVelocity(real_t v) override { scalarVelocity = v; }
    // g = |I_r_OP2 - I_r_OP1| - L0 and d/dt g = W^T u + scalarVelocity  =>  d/dt L0 = -scalarVelocity
    void advancePrescribedMotion(real_t dt) override { L0 -= dt * scalarVelocity; }

   private:
    real_t m_k{(real_t)0};
    real_t m_d{(real_t)0};
    real_t L0{(real_t)0};  // rest length
    real_t scalarVelocity = (real_t)0;
};

// Generic 6-DOF translation+rotation constraint using the joint-frame Jacobian
// Specialised constraints (hinge, planar, spherical, translational, rigid)
// configure stiffness and damping in translation/rotation directions via K and D.
class TranslationRotationConstraint : public ConstraintPattern {
   public:
    TranslationRotationConstraint(entt::registry& reg, entt::entity e1, entt::entity e2, const JointFrame& frame, const Vector3r& K_trans = Vector3r::Constant(std::numeric_limits<real_t>::infinity()),
                                  const Vector3r& D_trans = Vector3r::Zero(), const Vector3r& K_rot = Vector3r::Zero(), const Vector3r& D_rot = Vector3r::Zero());

    ConstraintResult getConstraint() const override;
    VectorXr getSource() const override {
        VectorXr src(6);
        src.head<3>() = m_translational_velocity;
        src.tail<3>() = m_angular_velocity;
        return src;
    }
    void setLinearVelocity(const Vector3r& v) override { m_translational_velocity = v; }
    void setAngularVelocity(const Vector3r& w) override { m_angular_velocity = w; }
    void advancePrescribedMotion(real_t dt) override;

    // Access joint-frame description for visualization/debugging
    const JointProperties& jointProperties() const { return m_joint; }

   protected:
    JointProperties m_joint;
    Vector3r m_K_trans{Vector3r::Zero()};
    Vector3r m_D_trans{Vector3r::Zero()};
    Vector3r m_K_rot{Vector3r::Zero()};
    Vector3r m_D_rot{Vector3r::Zero()};

    Vector3r m_translational_velocity{Vector3r::Zero()};
    Vector3r m_angular_velocity{Vector3r::Zero()};

    // Joint triads attached to body 1 (A_IJ1) and to body 2 (A_IJ2) at the current poses, and the sine
    // and cosine of the twist angle phi about the joint x-axis; evaluated once per getConstraint()
    // and shared by the Jacobian and the position error.
    struct JointTriads {
        Matrix33r A_IJ1;
        Matrix33r A_IJ2;
        real_t s;  // sin(phi) = (e1_z . e2_y - e1_y . e2_z) / 2
        real_t c;  // cos(phi) = (e1_y . e2_y + e1_z . e2_z) / 2
    };
    JointTriads computeJointTriads(const Attachments& at) const;

    VectorXr getPositionError(const Vector3r& J1_g, const JointTriads& tr) const;
    VectorXr m_g0{VectorXr::Zero(6)};
    // Twist angle about the joint x-axis at the last evaluation; the angle measured by
    // getPositionError() is unwrapped against it, so that a torsional spring about x stays linear
    // over several revolutions (rotations between two evaluations must stay below pi).
    mutable real_t m_twist_ref{0};

    // Build the full 6x6 force directions of both bodies for a rigid joint at the current poses.
    void buildJointJacobian(const Attachments& at, const JointTriads& tr, const Vector3r& J1_g, MatrixXXr& Wg1, MatrixXXr& Wg2) const;
};

// Beam constraint (6 scalar rows): stretch/shear (x,y,z) and torsion/bend (x,y,z)
// Ke: [E1, E2, E3] stiffnesses for generalized stretch/shear
// Kf: [F1, F2, F3] stiffnesses for torsion/bending
class BeamConstraint : public ConstraintPattern {
   public:
    BeamConstraint(entt::registry& reg, entt::entity e1, entt::entity e2, const physics::BeamSprings& springs, const physics::BeamCrossSection& section);

    // Fill W and compliance vectors for 6 beam rows
    ConstraintResult getConstraint() const override;

   private:
    physics::BeamSprings m_springs{};
    physics::BeamCrossSection m_section{};
    Vector3r m_gamma0{Vector3r::Zero()};
    Vector3r m_kappa0{Vector3r::Zero()};
    real_t l_0{0};
};

}  // namespace physics
}  // namespace cardillo
