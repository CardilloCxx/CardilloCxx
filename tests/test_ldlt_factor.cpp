// L D L^T of the KKT matrix with our elimination order (misc/ldlt_factor.hpp, misc/elimination_ordering.hpp), the
// factor of the Schur Gauss-Seidel solver, against dense references.
//  T1  Random K = [M, W_b^T; W_b, -C_hat] (diagonal M, sparse W_b, rows with and without compliance), both orderings:
//      forward() (Y_c = L^-1 P [W_c^T; 0] on its rows, G_c = W_c (K^-1)_uu W_c^T) and solve() against dense
//      computations, the inertia (n_V positive, n_b negative pivots), a fresh analysis against a reused one with new
//      values, the zero pivot of the natural order with a perfect row first (why the moved order exists), and the
//      exception for redundant perfect rows.
//  T2  Elimination tree: the tree of the analysis is that of L; every stored row of Y_c lies on a path from one of the
//      contact's velocities to its root, rows ascending, exactly zero rows not stored; the workspace is clean after
//      forward() (repeated and interleaved calls give the same result). Nested dissection keeps the tree of a chain
//      lower than AMD.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include <cardillo/misc/elimination_ordering.hpp>
#include <cardillo/misc/ldlt_factor.hpp>

using namespace cardillo;
using misc::EliminationOrdering;
using misc::LdltFactor;

namespace {

int failures = 0;
void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cerr << "FAILED: " << what << std::endl;
    }
}

// A KKT test problem: dense K, its lower triangle, and contact rows W (CSR, m_c x n_V).
struct Problem {
    int nV{0}, nb{0};
    MatrixXXr K;
    CscMatrix lowerK;
    CsrMatrix W;
    std::vector<int> contactBase, contactDim;
};

CscMatrix lowerOf(const MatrixXXr& K) {
    std::vector<Eigen::Triplet<real_t>> t;
    for (int j = 0; j < K.cols(); ++j)
        for (int i = j; i < K.rows(); ++i)
            if (K(i, j) != 0) t.emplace_back(i, j, K(i, j));
    CscMatrix L(K.rows(), K.cols());
    L.setFromTriplets(t.begin(), t.end());
    L.makeCompressed();
    return L;
}

// Bodies of 6 velocities; every bilateral row and contact row acts on one or two random bodies. Every second row has
// no compliance. `values` scales the random values (changed values with the same pattern).
Problem randomProblem(unsigned seed, int bodies, int rows, int contacts, real_t values = 1) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<real_t> u(-1, 1), pos(0.5, 2);
    std::uniform_int_distribution<int> body(0, bodies - 1);
    Problem p;
    p.nV = 6 * bodies;
    p.nb = rows;
    const int n = p.nV + p.nb;
    p.K = MatrixXXr::Zero(n, n);
    for (int i = 0; i < p.nV; ++i) p.K(i, i) = values * pos(gen);
    auto randomRow = [&](VectorXr& w) {
        w = VectorXr::Zero(p.nV);
        const int b1 = body(gen), b2 = body(gen);
        for (int b : {b1, b2})
            for (int j = 0; j < 6; ++j)
                if (u(gen) > -0.3) w[6 * b + j] = values * u(gen);
    };
    VectorXr w;
    for (int k = 0; k < rows; ++k) {
        randomRow(w);
        p.K.block(p.nV + k, 0, 1, p.nV) = w.transpose();
        p.K.block(0, p.nV + k, p.nV, 1) = w;
        p.K(p.nV + k, p.nV + k) = (k % 2 == 0) ? 0 : -values * 1e-2 * pos(gen);
    }
    p.lowerK = lowerOf(p.K);
    std::vector<Eigen::Triplet<real_t>> t;
    int row = 0;
    for (int c = 0; c < contacts; ++c) {
        const int dim = (c % 3 == 0) ? 1 : 3;
        p.contactBase.push_back(row);
        p.contactDim.push_back(dim);
        for (int d = 0; d < dim; ++d, ++row) {
            randomRow(w);
            for (int j = 0; j < p.nV; ++j)
                if (w[j] != 0) t.emplace_back(row, j, w[j]);
        }
    }
    p.W.resize(row, p.nV);
    p.W.setFromTriplets(t.begin(), t.end());
    p.W.makeCompressed();
    return p;
}

real_t relativeError(const MatrixXXr& a, const MatrixXXr& reference) {
    const real_t scale = reference.norm();
    return (a - reference).norm() / (scale > 0 ? scale : (real_t)1);
}

// Dense L (unit lower triangular) and P (P x: row i of x to row permutation[i]).
MatrixXXr denseL(const LdltFactor& f) {
    return MatrixXXr::Identity(f.size(), f.size()) + MatrixXXr(f.matrixL());
}
MatrixXXr denseP(const LdltFactor& f) {
    MatrixXXr P = MatrixXXr::Zero(f.size(), f.size());
    for (int i = 0; i < f.size(); ++i) P(f.permutation()[i], i) = 1;
    return P;
}

void testFactor(const Problem& p, EliminationOrdering ordering, const std::string& tag) {
    LdltFactor f;
    f.analyze(p.lowerK, ordering);
    f.factorize(p.lowerK, p.nV);
    const int n = p.nV + p.nb;

    // Inertia (factorize() throws otherwise; checked here directly as well).
    const VectorXr D = f.vectorD();
    check((D.array() > 0).count() == p.nV && (D.array() < 0).count() == p.nb, tag + ": inertia (n_V, n_b)");

    // P K P^T = L D L^T.
    const MatrixXXr L = denseL(f), P = denseP(f);
    check(relativeError(L * D.asDiagonal() * L.transpose(), P * p.K * P.transpose()) < 1e-12, tag + ": P K P^T = L D L^T");

    // solve() against the dense solve.
    const Eigen::FullPivLU<MatrixXXr> lu(p.K);
    const VectorXr rhs = VectorXr::LinSpaced(n, -1, 2);
    check(relativeError(f.solve(rhs), lu.solve(rhs)) < 1e-12, tag + ": solve");

    // T2: the tree of the analysis is the tree of L.
    check(f.parent() == misc::eliminationTree(f.matrixL()), tag + ": elimination tree of the analysis = tree of L");

    const MatrixXXr Kinv = lu.inverse();
    const MatrixXXr Wd = MatrixXXr(p.W);
    const MatrixXXr Linv = L.inverse();
    for (std::size_t c = 0; c < p.contactBase.size(); ++c) {
        const int base = p.contactBase[c], dim = p.contactDim[c];
        const std::string ct = tag + ", contact " + std::to_string(c);
        LdltFactor::Columns Y;
        const Matrix33r G = f.forward(p.W, base, dim, &Y);

        // G_c = W_c (K^-1)_uu W_c^T, zero outside the top-left dim x dim block.
        const MatrixXXr Gref = Wd.middleRows(base, dim) * Kinv.topLeftCorner(p.nV, p.nV) * Wd.middleRows(base, dim).transpose();
        check(relativeError(G.topLeftCorner(dim, dim), Gref) < 1e-12, ct + ": G_c against W_c (K^-1)_uu W_c^T");
        check(G.isZero(0) || (G.bottomRows(3 - dim).isZero(0) && G.rightCols(3 - dim).isZero(0)), ct + ": G_c zero outside its block");

        // Y_c against dense L^-1 P [W_c^T; 0]; the rows not stored are zero.
        MatrixXXr B = MatrixXXr::Zero(n, 3);
        B.topLeftCorner(p.nV, dim) = Wd.middleRows(base, dim).transpose();
        const MatrixXXr Yref = Linv * (P * B);
        MatrixXXr Yfull = MatrixXXr::Zero(n, 3);
        for (int k = 0; k < Y.rows.size(); ++k) Yfull.row(Y.rows[k]) = Y.values.row(k);
        check(relativeError(Yfull, Yref) < 1e-12, ct + ": Y_c against dense L^-1 P W_c^T");

        // T2: rows ascending, nonzero, on the paths from the contact's velocities to the root.
        std::vector<char> onPath(n, 0);
        for (int d = 0; d < dim; ++d)
            for (CsrMatrix::InnerIterator it(p.W, base + d); it; ++it)
                for (int j = f.permutation()[it.col()]; j != -1; j = f.parent()[j]) onPath[j] = 1;
        bool ascending = true, onPaths = true, nonzero = true;
        for (int k = 0; k < Y.rows.size(); ++k) {
            if (k > 0 && !(Y.rows[k] > Y.rows[k - 1])) ascending = false;
            if (!onPath[Y.rows[k]]) onPaths = false;
            if (Y.values.row(k).isZero(0)) nonzero = false;
        }
        check(ascending && onPaths && nonzero, ct + ": rows of Y_c ascending, nonzero, on the tree paths");

        // T2: clean workspace: the same call again gives the same result bit for bit.
        LdltFactor::Columns Y2;
        const Matrix33r G2 = f.forward(p.W, base, dim, &Y2);
        check(G2 == G && Y2.rows == Y.rows && Y2.values == Y.values, ct + ": repeated forward() identical (workspace clean)");
    }
}

// Reused analysis with changed values against a fresh analysis.
void testReusedAnalysis(EliminationOrdering ordering, const std::string& tag) {
    const Problem a = randomProblem(11, 8, 20, 6, 1);
    const Problem b = randomProblem(11, 8, 20, 6, 3);  // the same pattern, other values
    LdltFactor reused, fresh;
    reused.analyze(a.lowerK, ordering);
    reused.factorize(a.lowerK, a.nV);
    reused.factorize(b.lowerK, b.nV);
    fresh.analyze(b.lowerK, ordering);
    fresh.factorize(b.lowerK, b.nV);
    check(reused.permutation() == fresh.permutation() && reused.vectorD() == fresh.vectorD() && MatrixXXr(reused.matrixL()) == MatrixXXr(fresh.matrixL()),
          tag + ": analysis reused with new values = fresh analysis");
    for (std::size_t c = 0; c < b.contactBase.size(); ++c)
        check(reused.forward(b.W, b.contactBase[c], b.contactDim[c]) == fresh.forward(b.W, b.contactBase[c], b.contactDim[c]), tag + ": forward() after reuse");
}

// A perfect row eliminated before its velocities has a zero pivot; the moved order puts it behind them.
void testMovedOrder() {
    // One body (6 velocities), one perfect row on velocity 0, unit mass.
    MatrixXXr K = MatrixXXr::Zero(7, 7);
    for (int i = 0; i < 6; ++i) K(i, i) = 1;
    K(6, 0) = K(0, 6) = 1;
    // Natural order with the perfect row first: K permuted so that row 6 comes first.
    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int> first(7);
    for (int i = 0; i < 7; ++i) first.indices()[i] = (i + 1) % 7;  // row i of K to row i + 1, row 6 to row 0
    const MatrixXXr Kfirst = first * K * first.transpose();
    Eigen::SimplicialLDLT<CscMatrix, Eigen::Lower, Eigen::NaturalOrdering<int>> natural(lowerOf(Kfirst));
    check(natural.info() != Eigen::Success, "natural order with the perfect row first: zero pivot");
    for (EliminationOrdering ordering : {EliminationOrdering::AMD, EliminationOrdering::NestedDissection}) {
        // Our order moves the perfect row (row 0 of Kfirst) behind its velocity (row 1); the inertia does not depend on
        // the order (6 positive, 1 negative pivot).
        LdltFactor f;
        f.analyze(lowerOf(Kfirst), ordering);
        bool ok = true;
        try {
            f.factorize(lowerOf(Kfirst), 6);
        } catch (const std::runtime_error&) {
            ok = false;
        }
        check(ok && f.permutation()[0] > f.permutation()[1], std::string(misc::orderingName(ordering)) + ": perfect row moved behind its velocity, factorized");
    }
}

// Two identical perfect rows (K singular): factorize() throws.
void testRedundantRows() {
    MatrixXXr K = MatrixXXr::Zero(5, 5);
    for (int i = 0; i < 3; ++i) K(i, i) = 1;
    K(3, 0) = K(0, 3) = 1;
    K(4, 0) = K(0, 4) = 1;
    for (EliminationOrdering ordering : {EliminationOrdering::AMD, EliminationOrdering::NestedDissection}) {
        LdltFactor f;
        f.analyze(lowerOf(K), ordering);
        bool threw = false;
        try {
            f.factorize(lowerOf(K), 3);
        } catch (const std::runtime_error&) {
            threw = true;
        }
        check(threw, std::string(misc::orderingName(ordering)) + ": redundant perfect rows throw");
    }
}

// A chain of point masses (3 velocities) with 3 perfect rows between neighbours: nested dissection keeps the
// elimination tree far lower than AMD, which orders the chain almost sequentially.
void testChainHeight() {
    const int bodies = 400, nV = 3 * bodies, nb = 3 * (bodies - 1), n = nV + nb;
    std::vector<Eigen::Triplet<real_t>> t;
    for (int i = 0; i < nV; ++i) t.emplace_back(i, i, 1.0);
    for (int b = 0; b + 1 < bodies; ++b)
        for (int d = 0; d < 3; ++d) {
            const int row = nV + 3 * b + d;
            t.emplace_back(row, 3 * b + d, -1.0);
            t.emplace_back(row, 3 * (b + 1) + d, 1.0);
        }
    CscMatrix lowerK(n, n);
    lowerK.setFromTriplets(t.begin(), t.end());
    LdltFactor amd, nd;
    amd.analyze(lowerK, EliminationOrdering::AMD);
    amd.factorize(lowerK, nV);
    nd.analyze(lowerK, EliminationOrdering::NestedDissection);
    nd.factorize(lowerK, nV);
    std::cout << "test_ldlt_factor: chain of " << bodies << " point masses: height AMD " << amd.height() << ", nested dissection " << nd.height() << "; nnz L AMD " << amd.nonZerosL()
              << ", nested dissection " << nd.nonZerosL() << std::endl;
    check(4 * nd.height() < amd.height(), "chain: nested dissection tree at least 4x lower than AMD's");
}

}  // namespace

int main() {
    for (EliminationOrdering ordering : {EliminationOrdering::AMD, EliminationOrdering::NestedDissection}) {
        const std::string name = misc::orderingName(ordering);
        testFactor(randomProblem(1, 4, 10, 8), ordering, name + ", small");
        testFactor(randomProblem(2, 30, 60, 25), ordering, name + ", medium");
        testFactor(randomProblem(3, 12, 0, 10), ordering, name + ", K = M");
        testReusedAnalysis(ordering, name);
    }
    testMovedOrder();
    testRedundantRows();
    testChainHeight();
    if (failures == 0) std::cout << "test_ldlt_factor: all checks passed" << std::endl;
    return failures == 0 ? 0 : 1;
}
