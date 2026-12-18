#pragma once

#include "../../config/config.hpp"
#include "../../misc/types.hpp"
#include "../assembly/dynamics_assembler.hpp"
#include "../assembly/schur_assembler.hpp"
#include "solver_base.hpp"

namespace cardillo::solver {

// Projected Gauss-Seidel on the contacts of the exact condensed problem. The bilateral rows (springs, dampers, perfect
// joints) are eliminated once per step by P K P^T = L D L^T of the KKT matrix K (assembly::SchurAssembler), which
// leaves the contact velocities
//
//   xi = q + G pi_c,   G = Y^T D^-1 Y,   Y = L^-1 P [W^T; 0],   q = W u_0 + w   (u_0: velocities for pi_c = 0).
//
// Y_c, the columns of contact c, is nonzero only on the paths from the contact's velocities to the root of the
// elimination tree of L (misc::LdltFactor::forward()); it is stored on these rows. The sweep keeps
// t = D^-1 Y pi_c (length n_V + n_b) and visits each contact c once:
//
//   xi_c   = q_c + Y_c^T t                                   gather
//   pi_c  <- -proj_C(sigma alpha rho_c (.) xi_c - pi_c)       local step of NaiveSchurSolver (or the local AC Newton solve)
//   t     += D^-1 Y_c (pi_c^new - pi_c^old)                  scatter
//
// A contact visit costs O(|rows of Y_c|) and no linear solve, and the bilateral rows are exact for the current pi_c at
// every update, however stiff they are. Step length rho_c = 1 / lambda_max(G_c), G_c = Y_c^T D^-1 Y_c,
// the step of the final check's natural map. Stopping on the natural map of every contact update (solver.criterion =
// natural_map only); a passing sweep counts only if its t was computed from pi_c, not accumulated by scatters or
// extrapolated, otherwise t is recomputed and the sweep repeated. Nesterov's extrapolation (pj.nesterov) acts on
// (pi_c, t). At the end (u, pi_b) are solved from pi_c with K.
//
// Contacts blocked by perfect constraints (W_c in the span of the rows without compliance: G_c = 0 up to round-off)
// are skipped with pi_c = 0 and a warning. Not supported: implicit gyroscopic forces (K not symmetric) and
// solver.criterion = velocity_rms (u is not available per sweep); both throw std::invalid_argument at construction.
class SchurGaussSeidelSolver : public SolverBase {
   public:
    SchurGaussSeidelSolver(physics::DynamicsAssembler& dyn, const config::Config& cfg);

    VectorXr solve(real_t dt, real_t theta) override;
    const char* name() const override { return "SchurGaussSeidel"; }

   private:
    physics::DynamicsAssembler& m_dyn;
    config::Config m_cfg;
    physics::assembly::SchurAssembler m_assembler;  // owns K and its factorization across steps
    bool m_warnedBlocked{false};                    // blocked-contact warning given once
};

}  // namespace cardillo::solver
