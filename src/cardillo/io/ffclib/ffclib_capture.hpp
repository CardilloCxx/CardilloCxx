#pragma once

#include <ffclib/io.hpp>

#include "../../misc/types.hpp"

namespace cardillo::physics {
class DynamicsAssembler;
}

// The one-step problem of the Moreau-theta scheme as an ffclib problem (fclib's global problem with compliant
// bilateral rows; docs/chapters/using_the_engine/ffclib_export.rst):
//
//   M v = H r + G lambda + f
//   G^T v + b + C lambda = 0                            C = diag(C_g): Moreau-theta scaled compliances
//   u = H^T v + w,  K_mu* ∋ u + (mu ||u_T||, 0, 0) ⊥ r ∈ K_mu   per contact, contact basis (N, T1, T2)
//
// v = u_{n+1}, r the contact percussions (Contact::last_impulse), lambda the bilateral percussions
// pi = h lambda_theta (springs, then dampers).
namespace cardillo::io::ffclib_export {

// Percussions in the assembler before the solve, the solvers' warm start: contact rows in the row
// order of W, bilateral rows (springs, then dampers).
struct WarmStart {
    VectorXr contact;
    VectorXr bilateral;
};
WarmStart warmStart(const physics::DynamicsAssembler& dyn);

// The problem of the current step as the solvers see it, after updateStateDependentTerms() and the
// solve, before the velocities are written back: the problem, the solver's solution (`u` and the
// percussions in the assembler) and its warm start as the only guess. Info::math_info states the
// compliance; title and description are left to the caller. Throws if the mass diagonal is not positive.
::ffclib::Record capture(physics::DynamicsAssembler& dyn, const VectorXr& u, const WarmStart& warm_start, real_t dt, real_t theta);

// Momentum balance right-hand side f = M v_n + h (f_ext + f_gyr) with explicit gyroscopic forces, as the
// conic backends assemble it (ConeProgramAssembler::q).
VectorXr balanceRhs(physics::DynamicsAssembler& dyn, real_t dt);

}  // namespace cardillo::io::ffclib_export
