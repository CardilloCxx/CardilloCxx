#include "ffclib_capture.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "../../physics/assembly/dynamics_assembler.hpp"

namespace cardillo::io::ffclib_export {

namespace {

// Columns of H from the contact rows of W (frictionless contacts: one row, padded with two zero columns).
CscMatrix contactDirections(const CsrMatrix& W, const std::vector<const collision::Contact*>& contacts, int n) {
    std::vector<Eigen::Triplet<real_t>> triplets;
    triplets.reserve(static_cast<std::size_t>(W.nonZeros()));
    for (std::size_t k = 0; k < contacts.size(); ++k) {
        const collision::Contact& c = *contacts[k];
        for (int j = 0; j < c.impulse_size; ++j)
            for (CsrMatrix::InnerIterator it(W, c.impulse_base_index + j); it; ++it)
                if (it.value() != 0) triplets.emplace_back(static_cast<int>(it.col()), static_cast<int>(3 * k) + j, it.value());
    }
    CscMatrix H(n, static_cast<Eigen::Index>(3 * contacts.size()));
    H.setFromTriplets(triplets.begin(), triplets.end());
    H.makeCompressed();
    return H;
}

// Rows of the engine's contact vectors (frictionless contacts: one row) in the 3-per-contact layout.
VectorXr contactRows(const VectorXr& rows, const std::vector<const collision::Contact*>& contacts) {
    VectorXr out = VectorXr::Zero(static_cast<Eigen::Index>(3 * contacts.size()));
    for (std::size_t k = 0; k < contacts.size(); ++k) {
        const collision::Contact& c = *contacts[k];
        out.segment(static_cast<Eigen::Index>(3 * k), c.impulse_size) = rows.segment(c.impulse_base_index, c.impulse_size);
    }
    return out;
}

// G = [W_g^T W_gamma^T] without explicit zeros (the engine keeps them in a fixed pattern).
CscMatrix bilateralDirections(const CscMatrix& Wg, const CscMatrix& Wgamma, int n) {
    std::vector<Eigen::Triplet<real_t>> triplets;
    triplets.reserve(static_cast<std::size_t>(Wg.nonZeros() + Wgamma.nonZeros()));
    for (Eigen::Index j = 0; j < Wg.outerSize(); ++j)
        for (CscMatrix::InnerIterator it(Wg, j); it; ++it)
            if (it.value() != 0) triplets.emplace_back(static_cast<int>(it.col()), static_cast<int>(it.row()), it.value());
    const int ns = static_cast<int>(Wg.rows());
    for (Eigen::Index j = 0; j < Wgamma.outerSize(); ++j)
        for (CscMatrix::InnerIterator it(Wgamma, j); it; ++it)
            if (it.value() != 0) triplets.emplace_back(static_cast<int>(it.col()), ns + static_cast<int>(it.row()), it.value());
    CscMatrix G(n, Wg.rows() + Wgamma.rows());
    G.setFromTriplets(triplets.begin(), triplets.end());
    G.makeCompressed();
    return G;
}

}  // namespace

VectorXr balanceRhs(physics::DynamicsAssembler& dyn, real_t dt) {
    return dyn.MDiag().cwiseProduct(dyn.vVec()) + dt * (dyn.fVecGyroscopic() + dyn.fVecExternal());
}

WarmStart warmStart(const physics::DynamicsAssembler& dyn) {
    const int ns = dyn.numSprings();
    const int nd = dyn.numDampers();
    WarmStart ws;
    ws.contact = dyn.contactPercussions();
    ws.bilateral = VectorXr::Zero(ns + nd);
    if (ns > 0 && dyn.Lambda_g().size() == ns) ws.bilateral.head(ns) = dyn.Lambda_g();
    if (nd > 0 && dyn.Lambda_gamma().size() == nd) ws.bilateral.tail(nd) = dyn.Lambda_gamma();
    return ws;
}

::ffclib::Record capture(physics::DynamicsAssembler& dyn, const VectorXr& u, const WarmStart& warm_start, real_t dt, real_t theta) {
    const int n = static_cast<int>(dyn.numV());
    if (n == 0 || !(dyn.MDiag().array() > 0).all()) throw std::runtime_error("ffclib export: the mass matrix must have a positive diagonal");

    // Contacts with rows, in row order (frictionless contacts first, as in W).
    std::vector<const collision::Contact*> contacts;
    for (const auto& c : dyn.contacts())
        if (c.impulse_base_index >= 0) contacts.push_back(&c);
    std::sort(contacts.begin(), contacts.end(), [](const auto* a, const auto* b) { return a->impulse_base_index < b->impulse_base_index; });
    const int nc = static_cast<int>(contacts.size());

    ::ffclib::Record rec;
    ::ffclib::Problem& pb = rec.problem;
    const CsrMatrix& W = dyn.W().asSparseRowMajor();
    pb.M.resize(n, n);
    pb.M.reserve(Eigen::VectorXi::Ones(n));
    for (int i = 0; i < n; ++i) pb.M.insert(i, i) = dyn.MDiag()[i];
    pb.M.makeCompressed();
    pb.f = balanceRhs(dyn, dt);
    pb.H = contactDirections(W, contacts, n);

    // w = chi + e (.) gamma^-, gamma^- = W v_n + chi (restitution of Newton's impact law).
    const VectorXr gamma_old = W * dyn.vVec() + dyn.contactVVec();
    pb.w = contactRows(dyn.contactVVec() + dyn.restitutionVec().cwiseProduct(gamma_old), contacts);
    pb.mu = VectorXr::Zero(nc);
    for (int k = 0; k < nc; ++k)
        if (contacts[(size_t)k]->impulse_size == 3) pb.mu[k] = dyn.muVec()[contacts[(size_t)k]->impulse_base_index];

    const int ns = dyn.numSprings();
    const int nd = dyn.numDampers();
    pb.G = bilateralDirections(dyn.Wg(), dyn.Wgamma(), n);
    pb.b.resize(ns + nd);
    VectorXr Cg(ns + nd);
    if (ns > 0) {
        pb.b.head(ns) = dyn.springBias(dt, theta);
        Cg.head(ns) = physics::DynamicsAssembler::springComplianceScale(dt, theta) * dyn.Cdiag();
    }
    if (nd > 0) {
        pb.b.tail(nd) = dyn.damperBias(dt, theta);
        Cg.tail(nd) = physics::DynamicsAssembler::damperComplianceScale(dt, theta) * dyn.Adiag();
    }
    pb.C.resize(ns + nd, ns + nd);
    for (int k = 0; k < ns + nd; ++k)
        if (Cg[k] > 0) pb.C.insert(k, k) = Cg[k];
    pb.C.makeCompressed();

    // The solver's solution: its velocities, the percussions as stored in the assembler.
    ::ffclib::Solution sol;
    sol.v = u;
    sol.r = contactRows(dyn.contactPercussions(), contacts);
    sol.lambda.resize(ns + nd);
    if (ns > 0) sol.lambda.head(ns) = dyn.Lambda_g().size() == ns ? dyn.Lambda_g() : VectorXr::Zero(ns);
    if (nd > 0) sol.lambda.tail(nd) = dyn.Lambda_gamma().size() == nd ? dyn.Lambda_gamma() : VectorXr::Zero(nd);
    rec.solution = std::move(sol);

    // Warm start of the solver: v_n and the percussions before the solve.
    ::ffclib::Solution guess;
    guess.v = dyn.vVec();
    guess.r = warm_start.contact.size() == W.rows() ? contactRows(warm_start.contact, contacts) : VectorXr::Zero(3 * nc);
    guess.lambda = warm_start.bilateral.size() == ns + nd ? warm_start.bilateral : VectorXr::Zero(ns + nd);
    rec.guesses.push_back(std::move(guess));

    const int nk = static_cast<int>(pb.C.nonZeros());
    rec.info.math_info = "M diagonal positive definite; " +
                         (nk > 0 ? std::to_string(nk) + " of " + std::to_string(ns + nd) + " bilateral rows compliant, C diagonal in /fclib_global/C (fclib readers see the rigid problem)"
                                 : std::string("no compliance (C = 0)"));
    return rec;
}

}  // namespace cardillo::io::ffclib_export
