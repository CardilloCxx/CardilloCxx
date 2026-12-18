#include "schur_gauss_seidel.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "../../misc/contact_projection.hpp"
#include "local_contact_newton.hpp"
#include "nesterov.hpp"

namespace cardillo::solver {

namespace {

using misc::TimingManager;

// Settings of the local step and of the stopping test, the same as those of NaiveSchurSolver.
struct LocalParams {
    real_t stepScale{1};  // pj.alpha * pj.relaxation
    bool useNewton{false};
    NewtonACParams newton{};
    real_t tolAbs{0};
    real_t tolRel{0};
};

// The columns Y_c = L^-1 P [W_c^T; 0] of all contacts on their nonzero rows (rows of P K P^T, ascending within a
// contact), contact-major with three values per row (frictionless contacts: the columns 1 and 2 are zero), with the
// diagonal blocks G_c = Y_c^T D^-1 Y_c and the step lengths. Contacts in the row order of W (frictionless first).
struct SchurContactBlocks {
    std::vector<int> offset{0};   // m + 1 (m contacts), into row and value
    std::vector<int> row;         // rows of P K P^T
    std::vector<real_t> value;    // 3 per row, row-major
    std::vector<int> base, dim;   // impulse_base_index / impulse_size: rows of W and of pi_c
    std::vector<Matrix33r> G;     // G_c, top-left dim x dim
    std::vector<real_t> rho;      // 1 / lambda_max(G_c); zero: the contact is skipped
    std::vector<real_t> invStep;  // 1 / (sigma alpha rho_c), 0 where rho_c = 0 (natural map of the stopping test)
    std::vector<real_t> mu;
    const VectorXr* inverseD{nullptr};

    int size() const { return (int)base.size(); }
    long rows() const { return (long)row.size(); }

    // t = D^-1 Y pi, computed from pi (without the round-off of the scatters).
    VectorXr t(const VectorXr& pi) const {
        VectorXr y = VectorXr::Zero(inverseD->size());
        for (int c = 0; c < size(); ++c) {
            real_t p[3] = {0, 0, 0};
            for (int j = 0; j < dim[c]; ++j) p[j] = pi[base[c] + j];
            if (p[0] == 0 && p[1] == 0 && p[2] == 0) continue;
            for (int k = offset[c]; k < offset[c + 1]; ++k) {
                const real_t* yk = &value[3 * (std::size_t)k];
                y[row[k]] += yk[0] * p[0] + yk[1] * p[1] + yk[2] * p[2];
            }
        }
        return inverseD->cwiseProduct(y);
    }
};

// Largest eigenvalue of the symmetric part of the top-left dim x dim block of G.
real_t largestEigenvalue(const Matrix33r& G, int dim) {
    if (dim == 1) return G(0, 0);
    const Matrix33r S = (real_t)0.5 * (G + G.transpose());
    return Eigen::SelfAdjointEigenSolver<Matrix33r>(S, Eigen::EigenvaluesOnly).eigenvalues()[2];
}

// W_c diag(M)^-1 W_c^T of the rows base .. base + dim - 1 of W (sorted columns): the Delassus block of the contact
// without bilateral rows, the reference of the blocked-contact test.
Matrix33r massOnlyBlock(const CsrMatrix& W, const VectorXr& MinvDiag, int base, int dim) {
    Matrix33r A = Matrix33r::Zero();
    for (int a = 0; a < dim; ++a)
        for (int b = a; b < dim; ++b) {
            real_t s = 0;
            CsrMatrix::InnerIterator ia(W, base + a), ib(W, base + b);
            while (ia && ib) {
                if (ia.col() < ib.col()) {
                    ++ia;
                } else if (ib.col() < ia.col()) {
                    ++ib;
                } else {
                    s += MinvDiag[ia.col()] * ia.value() * ib.value();
                    ++ia;
                    ++ib;
                }
            }
            A(a, b) = A(b, a) = s;
        }
    return A;
}

// Step length of a contact, one for all its rows: rho_c = 1 / lambda_max(G_c) (frictionless 1 / G_c(0, 0)), the step of
// the natural map of the final check (solver/natural_map.hpp); 0 if G_c has no positive eigenvalue.
real_t contactRho(const Matrix33r& G, int dim) {
    const real_t lambdaMax = largestEigenvalue(G, dim);
    return lambdaMax > (real_t)0 ? (real_t)1 / lambdaMax : (real_t)0;
}

// A contact whose bilateral rows without compliance fix its relative velocity (W_c in the span of their force
// directions): G_c = 0 and pi_c is not determined, so numerically G_c is round-off. The reference of the same units is
// the mobility without bilateral rows, lambda_max(W_c diag(M)^-1 W_c^T), which bounds lambda_max(G_c) from above
// (the rows only take mobility away). Blocked if the ratio is below sqrt(eps); W_c = 0 is not blocked.
bool isBlocked(const Matrix33r& G, int dim, const CsrMatrix& W, const VectorXr& MinvDiag, int base) {
    const real_t free = largestEigenvalue(massOnlyBlock(W, MinvDiag, base, dim), dim);
    if (!(free > (real_t)0)) return false;
    return !(largestEigenvalue(G, dim) / free >= std::sqrt(std::numeric_limits<real_t>::epsilon()));
}

// The new percussion of contact c from its velocity xi and percussion lamOld: the local AC Newton solve for frictional
// contacts with condensed.local_solve = newton, otherwise (or if Newton fails) the projection step
// lambda = -proj_C(sigma alpha rho (.) xi - lambda) (misc/contact_projection.hpp). Identical to NaiveSchurSolver's
// updateBlock(). Returns whether the Newton solve produced it.
bool localUpdate(const SchurContactBlocks& cb, int c, const Vector3r& xi, const Vector3r& lamOld, const LocalParams& lp, Vector3r& lamNew) {
    if (lp.useNewton && cb.dim[c] == 3) {
        lamNew = lamOld;
        if (solveContactBlockNewtonAC(cb.G[c], xi, cb.mu[c], lamNew, lp.newton)) return true;
    }
    const Vector3r step = (lp.stepScale * cb.rho[c]) * xi;
    lamNew = Vector3r::Zero();
    if (cb.dim[c] == 1)
        lamNew[0] = misc::proxNormal(step[0] - lamOld[0]);
    else
        misc::proxCoulomb(step - lamOld, cb.mu[c], lamNew);
    return false;
}

// e^2 of the natural map of a contact update (misc::naturalMapError2): the increment divided by the step, or G_c times
// the increment after a Newton local solve, which has no step. Scalar arithmetic: this runs per contact in every sweep.
real_t contactError2(const SchurContactBlocks& cb, int c, const Vector3r& xi, const Vector3r& lamOld, const Vector3r& lamNew, bool newton, const LocalParams& lp) {
    const real_t d[3] = {lamOld[0] - lamNew[0], lamOld[1] - lamNew[1], lamOld[2] - lamNew[2]};
    const real_t invStep = cb.invStep[c];
    if (cb.dim[c] == 1) return misc::naturalMapError2(d[0] * invStep, xi[0], lp.tolAbs, lp.tolRel);
    real_t r[3];
    if (newton) {
        const Matrix33r& G = cb.G[c];
        for (int i = 0; i < 3; ++i) r[i] = G(i, 0) * d[0] + G(i, 1) * d[1] + G(i, 2) * d[2];
    } else {
        for (int i = 0; i < 3; ++i) r[i] = d[i] * invStep;
    }
    return misc::naturalMapError2(r[0], r[1], r[2], xi[0], xi[1], xi[2], lp.tolAbs, lp.tolRel);
}

// One Gauss-Seidel sweep over the contacts in `order`, updating pi and t = D^-1 Y pi; returns the largest e^2 of the
// natural map and sets `changed` if a percussion changed. Contacts with rho = 0 keep their value.
real_t sweep(const SchurContactBlocks& cb, const std::vector<int>& order, const VectorXr& q, VectorXr& pi, VectorXr& t, const LocalParams& lp, bool& changed) {
    const real_t* invD = cb.inverseD->data();
    real_t error2 = 0;
    for (const int c : order) {
        if (cb.rho[c] == 0) continue;
        const int d = cb.dim[c], o = cb.base[c];
        Vector3r xi = Vector3r::Zero(), lamOld = Vector3r::Zero(), lamNew;
        for (int j = 0; j < d; ++j) {
            xi[j] = q[o + j];
            lamOld[j] = pi[o + j];
        }
        for (int k = cb.offset[c]; k < cb.offset[c + 1]; ++k) {  // gather
            const real_t tj = t[cb.row[k]];
            const real_t* y = &cb.value[3 * (std::size_t)k];
            xi[0] += tj * y[0];
            xi[1] += tj * y[1];
            xi[2] += tj * y[2];
        }
        const bool newton = localUpdate(cb, c, xi, lamOld, lp, lamNew);
        error2 = std::max(error2, contactError2(cb, c, xi, lamOld, lamNew, newton, lp));
        const real_t dl[3] = {lamNew[0] - lamOld[0], lamNew[1] - lamOld[1], lamNew[2] - lamOld[2]};
        if (dl[0] == 0 && dl[1] == 0 && dl[2] == 0) continue;
        for (int j = 0; j < d; ++j) pi[o + j] = lamNew[j];
        for (int k = cb.offset[c]; k < cb.offset[c + 1]; ++k) {  // scatter
            const int r = cb.row[k];
            const real_t* y = &cb.value[3 * (std::size_t)k];
            t[r] += invD[r] * (y[0] * dl[0] + y[1] * dl[1] + y[2] * dl[2]);
        }
        changed = true;
    }
    return error2;
}

double secondsSince(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

}  // namespace

SchurGaussSeidelSolver::SchurGaussSeidelSolver(physics::DynamicsAssembler& dyn, const config::Config& cfg) : m_dyn(dyn), m_cfg(cfg), m_assembler(dyn, cfg) {
    if (cfg.solver_criterion == config::TerminationCriterion::VelocityRms)
        throw std::invalid_argument("schur_gauss_seidel stops on the natural map of the contact law only: set solver.criterion = natural_map");
    if (cfg.moreau_implicit_gyroscopy) throw std::invalid_argument("schur_gauss_seidel: moreau.implicit_gyroscopy needs a non-symmetric factorization; use solver.type = pj");
    if (cfg.schur_sweep_mode != config::SchurSweepMode::GaussSeidel)
        throw std::invalid_argument("schur.sweep_mode: only gauss_seidel is implemented; colored, colored_relaxed and jacobi are reserved");
}

VectorXr SchurGaussSeidelSolver::solve(real_t dt, real_t theta) {
    m_last_iters = 0;
    if (m_dyn.MDiag().size() == 0) return VectorXr();

    // K factorized, and the velocities u_0 of pi_c = 0 with the bilateral rows acting.
    const auto start = std::chrono::steady_clock::now();
    auto scFactor = m_dyn.timings()->scope(TimingManager::TimerId::SchurFactor);
    const bool analyzed = m_assembler.assemble(dt, theta);
    const misc::LdltFactor& factor = m_assembler.factor();
    const int nS = m_dyn.numSprings();
    const int nD = m_dyn.numDampers();
    const int nC = m_dyn.numContactRows();
    VectorXr u, piB;
    auto finish = [&](const VectorXr& pi) {
        auto scFinish = m_dyn.timings()->scope(TimingManager::TimerId::SchurFinish);
        m_assembler.balance(pi, u, piB);
        m_dyn.setLambda_g(piB.head(nS));
        m_dyn.setLambda_gamma(piB.tail(nD));
        if (nC > 0) m_dyn.setContactPercussions(pi);
    };
    if (nC == 0) {
        scFactor.stop();
        finish(VectorXr());
        return u;
    }
    const CsrMatrix& W = m_dyn.W().asSparseRowMajor();
    m_assembler.balance(VectorXr::Zero(nC), u, piB);
    const VectorXr q = W * u + m_assembler.contactBias();
    scFactor.stop();
    const double factorSeconds = secondsSince(start);

    // Contact blocks: Y_c by forward substitution along the elimination tree, G_c, step lengths.
    const auto blocksStart = std::chrono::steady_clock::now();
    auto scBlocks = m_dyn.timings()->scope(TimingManager::TimerId::SchurBlocks);
    std::vector<const collision::Contact*> contacts;
    for (const auto& c : m_dyn.contacts())
        if (c.impulse_base_index >= 0) contacts.push_back(&c);
    std::sort(contacts.begin(), contacts.end(), [](const auto* a, const auto* b) { return a->impulse_base_index < b->impulse_base_index; });

    LocalParams lp;
    lp.stepScale = m_cfg.pj_alpha * m_cfg.pj_relaxation;
    lp.useNewton = m_cfg.condensed_local_solve == "newton";
    lp.newton =
        NewtonACParams{m_cfg.condensed_newton_max_iters, m_cfg.condensed_newton_tol, (m_cfg.condensed_newton_rho_strategy == "full") ? NewtonRhoStrategy::FullSpectral : NewtonRhoStrategy::Split};
    lp.tolAbs = m_cfg.pj_tol_abs;
    lp.tolRel = m_cfg.pj_tol_rel;
    const bool withBilateralRows = m_assembler.numBilateral() > 0;

    SchurContactBlocks blocks;
    blocks.inverseD = &factor.inverseD();
    const int m = (int)contacts.size();
    for (auto* v : {&blocks.base, &blocks.dim}) v->reserve(m);
    blocks.offset.reserve(m + 1);
    blocks.G.reserve(m);
    blocks.rho.reserve(m);
    blocks.invStep.reserve(m);
    blocks.mu.reserve(m);
    std::vector<int> blocked;  // contacts blocked by perfect constraints
    misc::LdltFactor::Columns Y;
    for (int c = 0; c < m; ++c) {
        const int base = contacts[c]->impulse_base_index;
        const int dim = contacts[c]->impulse_size;
        const Matrix33r G = m_assembler.factor().forward(W, base, dim, &Y);
        real_t rho = contactRho(G, dim);
        if (withBilateralRows && isBlocked(G, dim, W, m_dyn.MinvDiag(), base)) {
            rho = 0;
            blocked.push_back(c);
        }
        const real_t step = lp.stepScale * rho;
        const real_t invStep = (step > (real_t)0 && std::isfinite(step)) ? (real_t)1 / step : (real_t)0;
        blocks.base.push_back(base);
        blocks.dim.push_back(dim);
        blocks.G.push_back(G);
        blocks.rho.push_back(rho);
        blocks.invStep.push_back(invStep);
        blocks.mu.push_back(dim == 3 ? m_dyn.muVec()[base] : (real_t)0);
        blocks.row.insert(blocks.row.end(), Y.rows.data(), Y.rows.data() + Y.rows.size());
        blocks.value.insert(blocks.value.end(), Y.values.data(), Y.values.data() + Y.values.size());  // row major: 3 per row
        blocks.offset.push_back((int)blocks.row.size());
    }

    // Warm start; blocked contacts start (and stay) at zero.
    VectorXr pi = m_cfg.pj_warmstart ? m_dyn.contactPercussions() : VectorXr::Zero(nC);
    if (pi.size() != nC) pi = VectorXr::Zero(nC);
    for (const int c : blocked) pi.segment(blocks.base[c], blocks.dim[c]).setZero();
    if (!blocked.empty() && !m_warnedBlocked) {
        const auto& first = *contacts[blocked.front()];
        std::cerr << "Warning: SchurGaussSeidel: " << blocked.size()
                  << " contact(s) blocked by perfect constraints (their relative velocity is fixed by rows without compliance), e.g. between entities " << entt::to_integral(first.entity1) << " and "
                  << entt::to_integral(first.entity2) << "; skipped with zero percussion (warned once)." << std::endl;
        m_warnedBlocked = true;
    }
    VectorXr t = blocks.t(pi);
    scBlocks.stop();
    const double blocksSeconds = secondsSince(blocksStart);

    // Iteration. A sweep that passes counts only if its input t was computed from pi ("fresh"), not accumulated by the
    // scatters or extrapolated: otherwise t is recomputed and the sweep repeated without momentum, so that round-off in
    // t cannot fake convergence.
    auto scSolve = m_dyn.timings()->scope(TimingManager::TimerId::SchurSolve);
    std::vector<int> order(m);
    std::iota(order.begin(), order.end(), 0);
    const int maxSweeps = m_cfg.pj_max_iterations;
    int sweeps = 0;
    real_t error2 = 0;       // e^2 of the last sweep
    bool fresh = true;       // t computed from pi and unchanged since
    bool freshInput = true;  // the input of the last sweep was fresh
    auto refresh = [&]() {
        t = blocks.t(pi);
        fresh = true;
    };
    auto sweepOnce = [&]() {
        auto scSweep = m_dyn.timings()->scope(TimingManager::TimerId::SchurSweep);
        freshInput = fresh;
        bool changed = false;
        error2 = sweep(blocks, order, q, pi, t, lp, changed);
        if (changed) fresh = false;
        ++sweeps;
    };
    if (m_cfg.pj_nesterov) {
        // The restart test of nesterovIterate() reads the percussions (the gradient-mapping restart in percussion space);
        // t is linear in pi, so extrapolating both is consistent. Each call after a refresh starts without momentum, so
        // its first sweep is the confirmation from the fresh t.
        auto error = [&](const VectorXr& /*piIn*/) -> real_t { return std::sqrt(error2); };
        while (sweeps < maxSweeps) {
            const NesterovSettings settings{maxSweeps - sweeps, m_cfg.pj_nesterov_beta_threshold, m_cfg.pj_nesterov_restart_limit, m_cfg.solver_verbosity, "SchurGaussSeidel"};
            nesterovIterate(pi, t, pi.size(), settings, sweepOnce, error);
            if (!(error2 <= 1) || freshInput) break;  // sweep limit, or converged from a fresh t
            refresh();
        }
    } else {
        while (sweeps < maxSweeps) {
            sweepOnce();
            if (!std::isfinite(error2)) {
                std::cerr << "[SchurGaussSeidel] Divergence detected after " << sweeps << " sweeps." << std::endl;
                throw std::runtime_error("SchurGaussSeidel diverged");
            }
            if (m_cfg.solver_verbosity >= 2 && (sweeps - 1) % 1000 == 0) std::cout << "[SchurGaussSeidel] sweep " << sweeps << ", error " << std::sqrt(error2) << std::endl;
            if (error2 <= 1) {
                if (freshInput) break;
                refresh();
            }
        }
    }
    m_last_iters = sweeps;
    scSolve.stop();

    finish(pi);

    if (m_cfg.solver_verbosity >= 2) {
        std::vector<int> multiplicity((std::size_t)factor.size(), 0);  // contacts with row j in their Y_c
        for (const int r : blocks.row) ++multiplicity[(std::size_t)r];
        const int maxMultiplicity = multiplicity.empty() ? 0 : *std::max_element(multiplicity.begin(), multiplicity.end());
        char text[512];
        std::snprintf(text, sizeof text,
                      "[SchurGaussSeidel] %s (analysis %s), n %d, nnz L %ld, height %d, Y rows %ld (%.1f per contact), max row multiplicity %d, blocked %d, factor %.3g s, blocks %.3g s, sweeps %d",
                      misc::orderingName(m_assembler.ordering()), analyzed ? "computed" : "reused", factor.size(), factor.nonZerosL(), factor.height(), blocks.rows(),
                      m > 0 ? (double)blocks.rows() / m : 0.0, maxMultiplicity, (int)blocked.size(), factorSeconds, blocksSeconds, sweeps);
        std::cout << text << std::endl;
    }
    return u;
}

}  // namespace cardillo::solver
