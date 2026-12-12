#include "constraints.hpp"
#include <cmath>

namespace cardillo {
namespace physics {

// ===================== ConstraintPattern base =====================
ConstraintPattern::ConstraintPattern(entt::registry& reg, entt::entity e1, entt::entity e2, index_t numRows) : m_reg(&reg), m_entity1(e1), m_entity2(e2), m_numRows(numRows) {}

bool ConstraintPattern::getAttachPointsInertial(Vector3r& I_r_OP1, Vector3r& I_r_OP2) const {
    const Attachments at = computeAttachments();
    I_r_OP1 = at.I_r_OP1;
    I_r_OP2 = at.I_r_OP2;
    return true;
}

ConstraintPattern::Attachments ConstraintPattern::computeAttachments() const {
    Attachments at;
    if (m_reg) {
        const Pose pose1 = readPose(*m_reg, m_entity1);
        const Pose pose2 = readPose(*m_reg, m_entity2);

        at.q_IB1 = pose1.quaternion();
        at.q_IB2 = MathHelper::alignQuaternionTo(pose2.quaternion(), at.q_IB1);
        at.A_IB1 = pose1.transformationMatrix();
        at.A_IB2 = pose2.transformationMatrix();
        at.I_r_C1P1 = at.A_IB1 * m_B1_r_C1P1;
        at.I_r_C2P2 = at.A_IB2 * m_B2_r_C2P2;
        at.I_r_OC1 = pose1.position();
        at.I_r_OC2 = pose2.position();
        at.I_r_OP1 = at.I_r_OC1 + at.I_r_C1P1;
        at.I_r_OP2 = at.I_r_OC2 + at.I_r_C2P2;
    }
    return at;
}

// Compliance 1/k of a row with stiffness (or damping coefficient) k: zero for a perfect
// constraint (k = +inf), +inf for a free row (k <= 0), which is not assembled at all (see
// DynamicsAssembler::rebuildInteractionW()).
real_t ConstraintPattern::stiffnessToCompliance(real_t k) {
    if (std::isinf(k)) return (real_t)0;
    return (k > (real_t)0) ? (real_t)1 / k : std::numeric_limits<real_t>::infinity();
}

void ConstraintPattern::fillCompliance3(VectorXr& dst, int offset, const Vector3r& K) {
    if (dst.size() < offset + 3) dst.conservativeResize(offset + 3);
    dst[offset + 0] = stiffnessToCompliance(K.x());
    dst[offset + 1] = stiffnessToCompliance(K.y());
    dst[offset + 2] = stiffnessToCompliance(K.z());
}

void ConstraintPattern::setCompliance1(VectorXr& dst, int idx, real_t k) {
    if (dst.size() < idx + 1) dst.conservativeResize(idx + 1);
    dst[idx] = stiffnessToCompliance(k);
}

// ===================== LinearDistanceConstraint =====================
ConstraintResult LinearDistanceConstraint::getConstraint() const {
    ConstraintResult out;
    out.entity1 = m_entity1;
    out.entity2 = m_entity2;

    const Attachments at = computeAttachments();
    const Vector3r I_r_P1P2 = at.I_r_OP2 - at.I_r_OP1;
    const real_t len = I_r_P1P2.norm();
    out.positionError = VectorXr::Constant(1, len - L0);

    const Vector3r I_e = (len > (real_t)0) ? Vector3r(I_r_P1P2 / len) : Vector3r((real_t)1, (real_t)0, (real_t)0);

    // Prepare single-row matrices (6 x 1)
    out.Wg1 = MatrixXXr::Zero(6, 1);
    out.Wg2 = MatrixXXr::Zero(6, 1);
    // d g / d I_v_C1 = -I_e^T, d g / d B1_omega_IB1 = -(B1_r_C1P1 x B1_e)^T
    out.Wg1.topLeftCorner<3, 1>() = -I_e;
    out.Wg1.bottomLeftCorner<3, 1>() = -(m_B1_r_C1P1.cross(at.A_IB1.transpose() * I_e));
    // d g / d I_v_C2 = +I_e^T, d g / d B2_omega_IB2 = (B2_r_C2P2 x B2_e)^T
    out.Wg2.topLeftCorner<3, 1>() = I_e;
    out.Wg2.bottomLeftCorner<3, 1>() = (m_B2_r_C2P2.cross(at.A_IB2.transpose() * I_e));

    out.Wgamma1 = out.Wg1;
    out.Wgamma2 = out.Wg2;

    out.Crows = VectorXr::Zero(1);
    out.Arows = VectorXr::Zero(1);
    setCompliance1(out.Crows, 0, m_k);
    setCompliance1(out.Arows, 0, m_d);

    return out;
}

// ===================== TranslationRotationConstraint =====================

TranslationRotationConstraint::TranslationRotationConstraint(entt::registry& reg, entt::entity e1, entt::entity e2, const JointFrame& frame, const Vector3r& K_trans, const Vector3r& D_trans,
                                                             const Vector3r& K_rot, const Vector3r& D_rot)
    : ConstraintPattern(reg, e1, e2, 6), m_joint(JointProperties(reg, e1, e2, frame)), m_K_trans(K_trans), m_D_trans(D_trans), m_K_rot(K_rot), m_D_rot(D_rot) {
    m_B1_r_C1P1 = m_joint.B1_r_C1J;
    m_B2_r_C2P2 = m_joint.B2_r_C2J;

    const auto res = getConstraint();
    m_g0 = res.positionError;
}

TranslationRotationConstraint::JointTriads TranslationRotationConstraint::computeJointTriads(const Attachments& at) const {
    JointTriads tr;
    // Joint basis reconstructed via body 1 (J1) and via body 2 (J2); both coincide as long as the
    // joint is satisfied.
    tr.A_IJ1 = at.A_IB1 * m_joint.A_B1J;
    tr.A_IJ2 = at.A_IB2 * m_joint.A_B2J;
    const Vector3r e1y = tr.A_IJ1.col(1), e1z = tr.A_IJ1.col(2);
    const Vector3r e2y = tr.A_IJ2.col(1), e2z = tr.A_IJ2.col(2);
    tr.s = (real_t)0.5 * (e1z.dot(e2y) - e1y.dot(e2z));
    tr.c = (real_t)0.5 * (e1y.dot(e2y) + e1z.dot(e2z));
    return tr;
}

// Helper: build the full 6x6 force directions of body 1 and body 2 for a joint using the
// precomputed joint geometry. This encodes a fully locked 6-DOF joint; specialised constraints
// mask DOFs via C/A.
void TranslationRotationConstraint::buildJointJacobian(const ConstraintPattern::Attachments& at, const JointTriads& tr, const Vector3r& J1_g, MatrixXXr& Wg1,
                                                       MatrixXXr& Wg2) const {
    Wg1 = MatrixXXr::Zero(6, 6);
    Wg2 = MatrixXXr::Zero(6, 6);

    const auto& A_IB1 = at.A_IB1;
    const auto& A_IB2 = at.A_IB2;
    const auto& A_B1J = m_joint.A_B1J;
    const Matrix33r J1_g_skew = SkewSymmetricMatrix3r(J1_g);

    // translations: J1_g = A_IJ1^T (I_r_OJ2 - I_r_OJ1), in the joint basis of body 1
    Wg1.topLeftCorner<3, 3>() = -tr.A_IJ1;
    Wg1.bottomLeftCorner<3, 3>() = -m_joint.B1_r_C1J_skew * A_B1J - A_B1J * J1_g_skew;
    Wg2.topLeftCorner<3, 3>() = tr.A_IJ1;
    Wg2.bottomLeftCorner<3, 3>() = m_joint.B2_r_C2J_skew * (A_IB2.transpose() * tr.A_IJ1);

    // orientations: exact time derivatives of the rotational rows of getPositionError(). With the
    // joint triads e1_i = A_IJ1*e_i (attached to body 1) and e2_i = A_IJ2*e_i (attached to body 2),
    // d/dt (e1_j . e2_k) = (e1_j x e2_k) . (I_omega_IB1 - I_omega_IB2). Near the
    // reference configuration this reduces to A_B1J and -A_B2J. For a rotation about the primary
    // axis e1_x, the directions of the y and z rows are -e1_x x e2_z = e2_y and e1_x x e2_y = e2_z,
    // which stay orthonormal for every hinge angle.
    // The x row is the twist angle phi = atan2(s, c) with s and c from computeJointTriads(), hence
    // d/dt(-phi) = -(c n_s - s n_c)/(s^2 + c^2) . (I_omega_IB1 - I_omega_IB2), n_s and n_c the directions of
    // d/dt s and d/dt c; for a pure rotation about e1_x, this direction is e1_x itself.
    const Vector3r e1x = tr.A_IJ1.col(0), e1y = tr.A_IJ1.col(1), e1z = tr.A_IJ1.col(2);
    const Vector3r e2y = tr.A_IJ2.col(1), e2z = tr.A_IJ2.col(2);
    const Vector3r n_s = (real_t)0.5 * (e1z.cross(e2y) - e1y.cross(e2z));
    const Vector3r n_c = (real_t)0.5 * (e1y.cross(e2y) + e1z.cross(e2z));
    Matrix33r N;
    // s = c = 0 only for a half turn about an axis normal to e1_x, where the twist angle is undefined.
    const real_t sc2 = tr.s * tr.s + tr.c * tr.c;
    N.col(0) = sc2 > 0 ? Vector3r(-(tr.c * n_s - tr.s * n_c) / sc2) : Vector3r(-e1x);
    N.col(1) = -e1x.cross(e2z);
    N.col(2) = e1x.cross(e2y);
    Wg1.bottomRightCorner<3, 3>() = A_IB1.transpose() * N;
    Wg2.bottomRightCorner<3, 3>() = -A_IB2.transpose() * N;
}

void TranslationRotationConstraint::advancePrescribedMotion(real_t dt) {
    // Translational rows: g_t = A_IJ1^T (I_r_OJ2 - I_r_OJ1) - g_t0 with d/dt g_t = W_t^T u + v_src
    // => d/dt g_t0 = -v_src.
    m_g0.head<3>() -= dt * m_translational_velocity;
    // Rotational rows: W_r^T u + w_src = 0 prescribes the relative angular velocity of body 2 with
    // respect to body 1 as w_src (components in the joint basis J1). The joint basis attached to body 2
    // must follow this rotation so that the rotational rows of getPositionError() stay zero:
    // A_B2J <- A_B2J * exp(-dt * w_src~), exact for a constant rate.
    const real_t angle = dt * m_angular_velocity.norm();
    if (angle > (real_t)0) {
        const Matrix33r R = Eigen::AngleAxis<real_t>(-angle, m_angular_velocity.normalized()).toRotationMatrix();
        m_joint.A_B2J = m_joint.A_B2J * R;
    }
}

ConstraintResult TranslationRotationConstraint::getConstraint() const {
    ConstraintResult out;
    out.entity1 = m_entity1;
    out.entity2 = m_entity2;

    // Attachment points are the joint origin J seen from both bodies
    const Attachments at = computeAttachments();

    // Build full 6x6 force directions for a rigid joint at the current poses.
    const Vector3r J1_g = m_joint.compute_g(at.I_r_OC1, at.I_r_OC2, at.A_IB1, at.A_IB2);
    const JointTriads tr = computeJointTriads(at);
    buildJointJacobian(at, tr, J1_g, out.Wg1, out.Wg2);

    out.positionError = getPositionError(J1_g, tr);

    // For now, gamma rows mirror g rows
    out.Wgamma1 = out.Wg1;
    out.Wgamma2 = out.Wg2;

    // 6 scalar rows: 3 translational (0..2), 3 rotational (3..5)
    out.Crows = VectorXr::Zero(6);
    out.Arows = VectorXr::Zero(6);

    // Translational compliances
    fillCompliance3(out.Crows, 0, m_K_trans);
    fillCompliance3(out.Arows, 0, m_D_trans);

    // Rotational compliances
    fillCompliance3(out.Crows, 3, m_K_rot);
    fillCompliance3(out.Arows, 3, m_D_rot);

    return out;
}

VectorXr TranslationRotationConstraint::getPositionError(const Vector3r& J1_g, const JointTriads& tr) const {
    VectorXr posErr(6);
    posErr.head<3>() = J1_g;
    // Rotational rows, built from the joint triad attached to body 1 (A_IJ1) and the one attached to
    // body 2 (A_IJ2). They vanish in the reference configuration (A_IJ1 == A_IJ2) and measure the negative
    // relative rotation of body 2 with respect to body 1 about the joint x, y and z axes, with time
    // derivatives given by the rotational rows of buildJointJacobian().
    //  - x row (primary/hinge axis): the negative twist angle -phi, phi = atan2(s, c), unwrapped
    //    against the previous evaluation. It is exact for every hinge angle, so a torsional spring
    //    (finite compliance of this row only) is linear in phi also beyond 180 degrees.
    //  - y and z rows: axis products measured against the primary axis e1_x, i.e. -sin of the
    //    rotation angle. They stay exactly zero under an arbitrary rotation about e1_x, and their
    //    directions remain linearly independent for every hinge angle (a cyclic choice such as
    //    e1_z . e2_x for the y row loses rank at 90 degrees).
    const real_t twoPi = (real_t)2 * (real_t)M_PI;
    const real_t phi = m_twist_ref + std::remainder(std::atan2(tr.s, tr.c) - m_twist_ref, twoPi);
    m_twist_ref = phi;
    const Vector3r e1x = tr.A_IJ1.col(0);
    posErr(3) = -phi;                       // -phi, rotation about x
    posErr(4) = -e1x.dot(tr.A_IJ2.col(2));  // -x1 . z2 -> rotation about y
    posErr(5) = e1x.dot(tr.A_IJ2.col(1));   // x1 . y2 -> rotation about z
    return posErr - m_g0;
}

// ===================== BeamConstraint =====================
BeamConstraint::BeamConstraint(entt::registry& reg, entt::entity e1, entt::entity e2, const physics::BeamSpringParams& springs, const physics::BeamCrossSection& section)
    : ConstraintPattern(reg, e1, e2, 6), m_springs(springs), m_section(section) {
    const Attachments at = computeAttachments();
    const Quaternion4r q_mid(0.5 * (at.q_IB1.coeffs() + at.q_IB2.coeffs()));  // 0.5*(q_IB1 + q_IB2), not normalised
    const Matrix33r A_IM = q_mid.normalized().toRotationMatrix();             // mid basis M
    const Vector3r gammaGeom = A_IM.transpose() * (at.I_r_OP2 - at.I_r_OP1);  // axial + shear term from current pose
    const real_t geometricLength = gammaGeom.norm();
    m_gamma0 = m_springs.restConfiguration == physics::BeamRestConfiguration::Straight
                   ? Vector3r(geometricLength, (real_t)0, (real_t)0)
                   : gammaGeom;

    if (m_springs.axialPretension) m_gamma0.x() /= (real_t)1 + *m_springs.axialPretension;

    const Vector4r dQ = at.q_IB2.coeffs() - at.q_IB1.coeffs();
    const real_t factor = (real_t)2.0 / q_mid.coeffs().squaredNorm();
    const real_t Qmid_w = q_mid.coeffs()(3);
    const Vector3r Qmid_q = q_mid.coeffs().head<3>();
    const Vector3r kappaGeom = factor * (Qmid_w * dQ.head<3>() - Qmid_q.cross(dQ.head<3>()) - Qmid_q * dQ(3));
    m_kappa0 = m_springs.restConfiguration == physics::BeamRestConfiguration::Straight ? Vector3r::Zero() : kappaGeom;

    // Constitutive length: the stress-free length of the element (the geometric length without the
    // axial pretension).
    l_0 = geometricLength / ((real_t)1 + m_springs.axialPretension.value_or((real_t)0));
}

ConstraintResult BeamConstraint::getConstraint() const {
    ConstraintResult out;
    out.entity1 = m_entity1;
    out.entity2 = m_entity2;
    const Attachments at = computeAttachments();

    // Mid orientation from the quaternions in one hemisphere (see computeAttachments())
    const Quaternion4r q_mid(0.5 * (at.q_IB1.coeffs() + at.q_IB2.coeffs()));  // 0.5*(q_IB1 + q_IB2), not normalised
    const Matrix33r A_IM = q_mid.normalized().toRotationMatrix();             // mid basis M

    const Vector3r gamma = A_IM.transpose() * (at.I_r_OP2 - at.I_r_OP1);  // axial + shear strain

    const Vector4r dQ = at.q_IB2.coeffs() - at.q_IB1.coeffs();
    const real_t factor = (real_t)2.0 / q_mid.coeffs().squaredNorm();
    const real_t Qmid_w = q_mid.coeffs()(3);
    const Vector3r Qmid_q = q_mid.coeffs().head<3>();
    const Vector3r kappa = factor * (Qmid_w * dQ.head<3>() - Qmid_q.cross(dQ.head<3>()) - Qmid_q * dQ(3));  // bending + twisting strain

    out.positionError = VectorXr::Zero(6);
    out.positionError.head<3>() = gamma - m_gamma0;
    out.positionError.tail<3>() = kappa - m_kappa0;

    const Matrix33r gamma_skew = SkewSymmetricMatrix3r(gamma);
    const Matrix33r kappa_skew = SkewSymmetricMatrix3r(kappa);

    out.Wg1 = MatrixXXr::Zero(6, 6);
    out.Wg1.topLeftCorner<3, 3>() = -A_IM;
    out.Wg1.bottomLeftCorner<3, 3>() = (real_t)-0.5 * gamma_skew;
    out.Wg1.bottomRightCorner<3, 3>() = -Matrix33r::Identity() - (real_t)0.5 * kappa_skew;  // l_0 jeweils rausgekürzt

    out.Wg2 = MatrixXXr::Zero(6, 6);
    out.Wg2.topLeftCorner<3, 3>() = A_IM;
    out.Wg2.bottomLeftCorner<3, 3>() = (real_t)-0.5 * gamma_skew;
    out.Wg2.bottomRightCorner<3, 3>() = Matrix33r::Identity() - (real_t)0.5 * kappa_skew;  // l_0 jeweils rausgekürzt

    out.Wgamma1 = out.Wg1;
    out.Wgamma2 = out.Wg2;

    // Row-wise compliances (spring and damper)
    out.Crows = VectorXr::Zero(6);
    out.Arows = VectorXr::Zero(6);

    // Stiffnesses (Ke()/Kf() include the scale factors scaleKe/scaleKf)
    const Vector3r Ke_eff = m_springs.Ke(l_0, m_section);
    const Vector3r Kf_eff = m_springs.Kf(l_0, m_section);
    Vector3r De_eff = Ke_eff * m_springs.dampingFactor;
    Vector3r Df_eff = Kf_eff * m_springs.dampingFactor;

    fillCompliance3(out.Crows, 0, Ke_eff);
    fillCompliance3(out.Crows, 3, Kf_eff);
    fillCompliance3(out.Arows, 0, De_eff);
    fillCompliance3(out.Arows, 3, Df_eff);

    return out;
}

}  // namespace physics
}  // namespace cardillo
