#pragma once

#include <vector>

#include "../../config/config.hpp"
#include "../../misc/fixed_pattern_matrix.hpp"
#include "../../misc/ldlt_factor.hpp"
#include "../../misc/types.hpp"
#include "dynamics_assembler.hpp"

namespace cardillo::physics::assembly {

// One-step problem of the Schur Gauss-Seidel solver (solver/schur_gauss_seidel.hpp): the KKT matrix of the velocities
// u (n_V) and the bilateral percussions pi_b = (pi_g, pi_gamma) (n_b rows, springs then dampers),
//
//   K = [ M     W_b^T ]        K [ u ; -pi_b ] = [ f_bar + W^T pi_c ; -b ],
//       [ W_b   -C_hat ]
//
// with f_bar = M u_n + h (f_ext + f_gyr), W_b = [W_g; W_gamma], b = (springBias, damperBias) and
// C_hat = diag(c_g C, c_gamma A) (DynamicsAssembler). This is ffclib's kktMatrix() of the exported problem
// (io/ffclib/ffclib_capture.cpp) and, up to the signs of the bilateral unknowns, the saddle-point matrix S of
// projected Jacobi (S = Sigma K Sigma, Sigma = diag(I, -I)).
//
// K is assembled as its lower triangle in a misc::FixedPatternMatrix: rows without compliance (perfect constraints)
// have no diagonal entry. The misc::LdltFactor is kept between steps; its analysis is repeated only when the pattern
// of K or the set of rows without compliance changes (the moved elimination order depends on both), the numeric
// factorization runs every step.
class SchurAssembler {
   public:
    SchurAssembler(DynamicsAssembler& dyn, const config::Config& cfg);

    // Assembles K, f_bar and b of the step and factorizes K (analysis only if needed). Returns whether the analysis
    // ran. Throws std::runtime_error if K is singular (redundant perfect constraints).
    bool assemble(real_t dt, real_t theta);

    int numV() const { return m_nV; }
    int numBilateral() const { return m_nb; }
    misc::LdltFactor& factor() { return m_factor; }
    const misc::LdltFactor& factor() const { return m_factor; }
    const CscMatrix& lowerK() const { return m_K.matrix(); }
    misc::EliminationOrdering ordering() const { return m_ordering; }

    // w = chi + e (.) (W u_n + chi): contact velocity bias with Newton's restitution, rows of W.
    VectorXr contactBias() const;

    // (u, pi_b) for the contact percussions pi_c (rows of W): K [u; -pi_b] = [f_bar + W^T pi_c; -b].
    void balance(const VectorXr& piC, VectorXr& u, VectorXr& piB) const;

   private:
    DynamicsAssembler& m_dyn;
    misc::EliminationOrdering m_ordering{misc::EliminationOrdering::NestedDissection};
    misc::FixedPatternMatrix m_K;  // lower triangle of K
    misc::LdltFactor m_factor;
    std::vector<char> m_withoutCompliance;  // rows of K with C_hat_kk = 0 at the last analysis
    bool m_analyzed{false};
    int m_nV{0};
    int m_nb{0};
    VectorXr m_fBar;  // f_bar
    VectorXr m_b;     // b
};

}  // namespace cardillo::physics::assembly
