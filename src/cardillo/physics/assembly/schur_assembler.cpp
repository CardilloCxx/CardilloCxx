#include "schur_assembler.hpp"

namespace cardillo::physics::assembly {

SchurAssembler::SchurAssembler(DynamicsAssembler& dyn, const config::Config& cfg)
    : m_dyn(dyn), m_ordering(cfg.schur_ordering == config::SchurOrdering::Amd ? misc::EliminationOrdering::AMD : misc::EliminationOrdering::NestedDissection) {}

bool SchurAssembler::assemble(real_t dt, real_t theta) {
    const VectorXr& MDiag = m_dyn.MDiag();
    const CscMatrix& Wg = m_dyn.Wg();
    const CscMatrix& Wgamma = m_dyn.Wgamma();
    const int nS = (int)Wg.rows();
    const int nD = (int)Wgamma.rows();
    m_nV = (int)MDiag.size();
    m_nb = nS + nD;
    const int n = m_nV + m_nb;

    // Lower triangle of K. The entries are added in the same order every step, zeros included, so that the pattern
    // only changes with the structure (misc::FixedPatternMatrix). A row without compliance adds a zero diagonal
    // entry, which stays out of the pattern.
    m_K.begin(n);
    for (int i = 0; i < m_nV; ++i) m_K.add(i, i, MDiag[i]);
    auto addRows = [&](const CscMatrix& rows, int rowOffset) {
        for (int col = 0; col < rows.outerSize(); ++col)
            for (CscMatrix::InnerIterator it(rows, col); it; ++it) m_K.add(rowOffset + it.row(), col, it.value());
    };
    addRows(Wg, m_nV);
    addRows(Wgamma, m_nV + nS);
    const real_t cScale = DynamicsAssembler::springComplianceScale(dt, theta);
    const real_t aScale = DynamicsAssembler::damperComplianceScale(dt, theta);
    std::vector<char> withoutCompliance((std::size_t)m_nb, 0);
    for (int k = 0; k < nS; ++k) {
        const real_t c = cScale * m_dyn.Cdiag()[k];
        withoutCompliance[(std::size_t)k] = c == 0;
        m_K.add(m_nV + k, m_nV + k, -c);
    }
    for (int k = 0; k < nD; ++k) {
        const real_t c = aScale * m_dyn.Adiag()[k];
        withoutCompliance[(std::size_t)(nS + k)] = c == 0;
        m_K.add(m_nV + nS + k, m_nV + nS + k, -c);
    }
    const bool patternChanged = m_K.finish(n);

    m_fBar = MDiag.cwiseProduct(m_dyn.vVec()) + dt * (m_dyn.fVecExternal() + m_dyn.fVecGyroscopic());
    m_b.resize(m_nb);
    if (nS > 0) m_b.head(nS) = m_dyn.springBias(dt, theta);
    if (nD > 0) m_b.tail(nD) = m_dyn.damperBias(dt, theta);

    const bool analyze = !m_analyzed || patternChanged || withoutCompliance != m_withoutCompliance;
    if (analyze) {
        m_factor.analyze(m_K.matrix(), m_ordering);
        m_withoutCompliance = std::move(withoutCompliance);
        m_analyzed = true;
    }
    m_factor.factorize(m_K.matrix(), m_nV);
    return analyze;
}

VectorXr SchurAssembler::contactBias() const {
    const CsrMatrix& W = m_dyn.W().asSparseRowMajor();
    const VectorXr& chi = m_dyn.contactVVec();
    return chi + m_dyn.restitutionVec().cwiseProduct(W * m_dyn.vVec() + chi);
}

void SchurAssembler::balance(const VectorXr& piC, VectorXr& u, VectorXr& piB) const {
    const int n = m_nV + m_nb;
    VectorXr rhs(n);
    rhs.head(m_nV) = m_fBar;
    if (piC.size() > 0) rhs.head(m_nV).noalias() += m_dyn.W().asSparseRowMajor().transpose() * piC;
    rhs.tail(m_nb) = -m_b;
    const VectorXr x = m_factor.solve(rhs);
    u = x.head(m_nV);
    piB = -x.tail(m_nb);
}

}  // namespace cardillo::physics::assembly
