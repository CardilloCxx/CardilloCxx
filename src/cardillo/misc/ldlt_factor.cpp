#include "ldlt_factor.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace cardillo::misc {

namespace {

// position[i] = k where order[k] = i: row i of A is row position[i] of P A P^T.
Eigen::VectorXi positions(const std::vector<int>& order) {
    Eigen::VectorXi position((Eigen::Index)order.size());
    for (std::size_t k = 0; k < order.size(); ++k) position[order[k]] = (int)k;
    return position;
}

// The fill-reducing order `order` with every row of zero diagonal (in K: a bilateral row without compliance) moved
// directly behind the last of its neighbours with a nonzero diagonal (in K: its velocities). All of these are then
// eliminated before it, which makes its pivot nonzero. Rows behind the same neighbour follow in their order in A, which
// keeps the rows of one joint together. A row without such neighbours (in K: a row without compliance that acts on no
// velocity, K singular) stays, and the factorization reports its zero pivot.
std::vector<int> movedOrder(const CscMatrix& lowerA, const std::vector<int>& order) {
    const int n = (int)order.size();
    const VectorXr diagonal = lowerA.diagonal();
    const Eigen::VectorXi position = positions(order);
    // Both triangles: column j holds all neighbours of row j. The lower triangle alone holds only those of larger
    // index, and in K the velocities come before the bilateral rows.
    const CscMatrix A = lowerA.selfadjointView<Eigen::Lower>();
    std::vector<std::vector<int>> behind(n);  // behind[i]: the rows that follow row i directly
    std::vector<char> moved(n, 0);            // rows in some behind[i], skipped at their own place
    for (int j = 0; j < n; ++j) {
        if (diagonal[j] != 0) continue;  // a pivot of its own: stays
        // The neighbour i with a nonzero diagonal that `order` eliminates last. The test skips row j itself (an
        // explicitly stored zero diagonal) and other rows of zero diagonal (none in K, whose C_hat is diagonal).
        int last = -1;
        for (CscMatrix::InnerIterator it(A, j); it; ++it) {
            const int i = (int)it.row();
            if (diagonal[i] != 0 && (last < 0 || position[i] > position[last])) last = i;
        }
        if (last < 0) continue;
        behind[last].push_back(j);
        moved[j] = 1;
    }
    // Each row of `order` that stays, directly followed by the rows moved behind it. Only rows of nonzero diagonal have
    // followers and those are never moved, so every row appears exactly once.
    std::vector<int> result;
    result.reserve(order.size());
    for (const int i : order) {
        if (moved[i]) continue;
        result.push_back(i);
        for (const int k : behind[i]) result.push_back(k);
    }
    return result;
}

// The elimination tree of the lower triangle of a symmetric pattern (Liu's algorithm with path compression; Davis,
// Direct Methods for Sparse Linear Systems, cs_etree): the same tree as eliminationTree() of its factor.
Eigen::VectorXi patternEliminationTree(const CscMatrix& lowerA) {
    const int n = (int)lowerA.cols();
    const CscMatrix upper = lowerA.transpose();  // column k: the rows i <= k of row k of the lower triangle
    Eigen::VectorXi parent = Eigen::VectorXi::Constant(n, -1);
    Eigen::VectorXi ancestor = Eigen::VectorXi::Constant(n, -1);
    for (int k = 0; k < n; ++k)
        for (CscMatrix::InnerIterator it(upper, k); it; ++it)
            for (int i = (int)it.row(); i != -1 && i < k;) {
                const int next = ancestor[i];
                ancestor[i] = k;
                if (next == -1) parent[i] = k;
                i = next;
            }
    return parent;
}

// The rows on the longest path from a column to its root, both included (a parent's index is larger than its child's).
int treeHeight(const Eigen::VectorXi& parent) {
    Eigen::VectorXi depth = Eigen::VectorXi::Ones(parent.size());  // rows from j to its root
    for (Eigen::Index j = parent.size() - 1; j >= 0; --j)
        if (parent[j] >= 0) depth[j] = depth[parent[j]] + 1;
    return parent.size() > 0 ? depth.maxCoeff() : 0;
}

}  // namespace

std::vector<int> factorOrder(const CscMatrix& lowerA, EliminationOrdering ordering) {
    return movedOrder(lowerA, eliminationOrder(lowerA, ordering));
}

Eigen::VectorXi eliminationTree(const CscMatrix& L) {
    Eigen::VectorXi parent = Eigen::VectorXi::Constant(L.cols(), -1);
    for (int j = 0; j < L.cols(); ++j)
        for (CscMatrix::InnerIterator it(L, j); it; ++it)
            if (it.row() > j) {
                parent[j] = (int)it.row();
                break;
            }
    return parent;
}

CscMatrix LdltFactor::permuted(const CscMatrix& lowerA) const {
    const Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int> P(m_permutation);
    CscMatrix A(lowerA.rows(), lowerA.cols());
    A.selfadjointView<Eigen::Lower>() = lowerA.selfadjointView<Eigen::Lower>().twistedBy(P);
    return A;
}

void LdltFactor::analyze(const CscMatrix& lowerA, EliminationOrdering ordering) {
    m_permutation = positions(factorOrder(lowerA, ordering));
    const CscMatrix A = permuted(lowerA);
    m_ldlt.analyzePattern(A);
    m_parent = patternEliminationTree(A);
    m_height = treeHeight(m_parent);
    const int n = size();
    m_inverseD.resize(0);
    m_y.setZero(n, 3);
    m_onPath.setConstant(n, false);
    m_path.clear();
    m_path.reserve(n);
}

void LdltFactor::factorize(const CscMatrix& lowerA, int numPositivePivots) {
    if (lowerA.rows() != size()) throw std::logic_error("LdltFactor::factorize: the matrix does not match the analysis");
    m_ldlt.factorize(permuted(lowerA));
    if (m_ldlt.info() != Eigen::Success)
        throw std::runtime_error("LDL^T of the KKT matrix: a zero pivot, the matrix is singular (linearly dependent rows without compliance, i.e. redundant perfect constraints)");
    const VectorXr d = m_ldlt.vectorD();
    const int positive = (int)(d.array() > 0).count();
    const int negative = (int)(d.array() < 0).count();
    if (positive != numPositivePivots || negative != size() - numPositivePivots)
        throw std::runtime_error("LDL^T of the KKT matrix: inertia (" + std::to_string(positive) + " positive, " + std::to_string(negative) + " negative pivots) instead of (" +
                                 std::to_string(numPositivePivots) + ", " + std::to_string(size() - numPositivePivots) + "): the matrix is singular or nearly so (redundant perfect constraints)");
    m_inverseD = d.cwiseInverse();
}

void LdltFactor::markPath(const CsrMatrix& B, int first, int k) {
    m_path.clear();
    for (int col = 0; col < k; ++col)
        for (CsrMatrix::InnerIterator it(B, first + col); it; ++it) {
            const int row = m_permutation[it.col()];
            m_y(row, col) += it.value();
            for (int j = row; j != -1 && !m_onPath[j]; j = m_parent[j]) {
                m_onPath[j] = true;
                m_path.push_back(j);
            }
        }
    std::sort(m_path.begin(), m_path.end());
}

Matrix33r LdltFactor::forward(const CsrMatrix& B, int first, int k, Columns* Y) {
    const CscMatrix& L = matrixL();
    markPath(B, first, k);

    // Forward substitution in ascending rows: row j of Y is final when it is reached (column j of L only updates rows
    // below j, which are its ancestors and hence on the path). Its contribution to Y^T D^-1 Y is added, and the
    // workspace is cleared behind it.
    if (Y) {
        Y->rows.resize((Eigen::Index)m_path.size());
        Y->values.resize((Eigen::Index)m_path.size(), 3);
    }
    Matrix33r G = Matrix33r::Zero();
    int count = 0;  // nonzero rows of Y
    for (const int j : m_path) {
        const Eigen::Matrix<real_t, 1, 3> y = m_y.row(j);
        if (!y.isZero(0)) {
            for (CscMatrix::InnerIterator it(L, j); it; ++it)
                if (it.row() > j) m_y.row(it.row()) -= it.value() * y;
            G.noalias() += (m_inverseD[j] * y.transpose()) * y;
            if (Y) {
                Y->rows[count] = j;
                Y->values.row(count) = y;
            }
            ++count;
        }
        m_y.row(j).setZero();
        m_onPath[j] = false;
    }
    if (Y) {
        Y->rows.conservativeResize(count);
        Y->values.conservativeResize(count, 3);
    }
    return G;
}

VectorXr LdltFactor::forwardSolve(const VectorXr& x) const {
    VectorXr y(x.size());
    for (Eigen::Index i = 0; i < x.size(); ++i) y[m_permutation[i]] = x[i];
    m_ldlt.matrixL().solveInPlace(y);
    return y.cwiseProduct(m_inverseD);
}

VectorXr LdltFactor::backwardSolve(const VectorXr& t) const {
    VectorXr y = t;
    m_ldlt.matrixU().solveInPlace(y);
    VectorXr x(t.size());
    for (Eigen::Index i = 0; i < t.size(); ++i) x[i] = y[m_permutation[i]];
    return x;
}

}  // namespace cardillo::misc
