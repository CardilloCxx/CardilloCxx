#pragma once

#include <vector>

#include <Eigen/SparseCholesky>

#include "elimination_ordering.hpp"
#include "types.hpp"

namespace cardillo::misc {

// P A P^T = L D L^T of a symmetric matrix A of the form of the KKT matrix of a step,
//
//   K = [ M     W_b^T ]       (n_V velocities, then n_b bilateral rows; M positive definite, C_hat >= 0 diagonal),
//       [ W_b   -C_hat ]
//
// with L unit lower triangular, D diagonal (1 x 1 pivots) and P our own elimination order (Eigen's SimplicialLDLT
// runs with the natural ordering on the permuted matrix). Port of ffclib's LdltFactor
// (FlexibleFrictionalContactLibrary/ffclib, src/ffclib/schur.cpp), with the analysis and the numeric factorization
// separated so that the analysis is reused while the pattern does not change.
//
// Elimination order. The fill-reducing order (elimination_ordering.hpp) is used as given, except that every row with a
// zero diagonal entry (a perfect constraint, C_hat_kk = 0) is moved directly behind the last of its neighbours with a
// nonzero diagonal entry (its velocities). Its pivot is then minus the sum of the updates of its velocities, < 0,
// instead of an exact zero. Rows behind the same velocity keep their order in K, which keeps the rows of one joint
// together. With every row compliant, K is quasi-definite and every symmetric order has an L D L^T with 1 x 1 pivots
// (Vanderbei 1995); with rows without compliance the moved order guarantees it for every nonsingular K.
//
// Reach. For a sparse right-hand side b the nonzero rows of L^-1 b are the union of the paths from the nonzero rows of
// b to their roots in the elimination tree of L (parent of column j: its first row below the diagonal; Liu 1990,
// Gilbert-Peierls). forward() walks these paths and substitutes in ascending rows, which is a topological order:
// row j of the result is final when it is reached, because column j of L only updates rows below j, its ancestors.
// The cost is the entries of L in the path columns, not a full solve.
class LdltFactor {
   public:
    // Symbolic part: elimination order (+ moved order), pattern of P A P^T, SimplicialLDLT::analyzePattern(),
    // elimination tree and its height. A by its lower triangle; the moved order reads which diagonal entries are
    // zero, so the analysis must be repeated when the pattern of A or its set of zero diagonal entries changes.
    void analyze(const CscMatrix& lowerA, EliminationOrdering ordering);

    // Numeric part with the pattern of the last analyze(): permuted values, factorization, D^-1. Throws
    // std::runtime_error for a zero pivot (A singular: redundant rows without compliance) or if the inertia is not
    // (numPositivePivots positive, size() - numPositivePivots negative pivots); for K numPositivePivots = n_V
    // (Sylvester's law of inertia: K is nonsingular iff C_hat + W_b M^-1 W_b^T is positive definite).
    void factorize(const CscMatrix& lowerA, int numPositivePivots);

    // Y = L^-1 P B on its nonzero rows: `rows` (indices of P A P^T, ascending) and `values` (row k: row rows[k] of Y).
    struct Columns {
        Eigen::VectorXi rows;
        Eigen::Matrix<real_t, Eigen::Dynamic, 3, Eigen::RowMajor> values;
    };

    // Y = L^-1 P [B_k^T; 0] for the k <= 3 rows first .. first + k - 1 of B (B_k, at most size() columns; rows of
    // P A P^T beyond B's columns are zero), on its nonzero rows, and Y^T D^-1 Y (k x k in the top left, zero
    // elsewhere). Columns of `values` beyond k are zero. Rows of Y that are exactly zero (cancellation) are not
    // stored. Uses a workspace of the object: not thread safe.
    Matrix33r forward(const CsrMatrix& B, int first, int k, Columns* Y = nullptr);

    VectorXr forwardSolve(const VectorXr& x) const;   // D^-1 L^-1 P x
    VectorXr backwardSolve(const VectorXr& t) const;  // P^T L^-T t
    VectorXr solve(const VectorXr& x) const { return backwardSolve(forwardSolve(x)); }

    int size() const { return (int)m_permutation.size(); }
    const VectorXr& inverseD() const { return m_inverseD; }                           // D^-1, rows of P A P^T
    VectorXr vectorD() const { return m_ldlt.vectorD(); }                             // D, rows of P A P^T
    const Eigen::VectorXi& permutation() const { return m_permutation; }              // row i of A is row permutation()[i] of P A P^T
    const Eigen::VectorXi& parent() const { return m_parent; }                        // elimination tree, -1 at a root
    int height() const { return m_height; }                                           // rows on the longest path of the elimination tree
    long nonZerosL() const { return (long)matrixL().nonZeros(); }                     // entries of L below its unit diagonal
    const CscMatrix& matrixL() const { return m_ldlt.matrixL().nestedExpression(); }  // as Eigen stores it (strictly lower)

   private:
    // P B_k^T (rows first .. first + k - 1 of B) into the workspace m_y, and in m_path the rows of Y, ascending: the
    // union of the paths from the rows of P B_k^T to the root, marked in m_onPath.
    void markPath(const CsrMatrix& B, int first, int k);
    // The lower triangle of P A P^T.
    CscMatrix permuted(const CscMatrix& lowerA) const;

    Eigen::VectorXi m_permutation;                                                       // row i of A is row m_permutation[i] of P A P^T
    Eigen::SimplicialLDLT<CscMatrix, Eigen::Lower, Eigen::NaturalOrdering<int>> m_ldlt;  // of P A P^T
    VectorXr m_inverseD;
    Eigen::VectorXi m_parent;  // elimination tree of L: parent of each column, -1 at a root
    int m_height{0};
    // Y, zero between calls; row major: the forward substitution reads and updates whole rows.
    Eigen::Matrix<real_t, Eigen::Dynamic, 3, Eigen::RowMajor> m_y;
    Eigen::Array<bool, Eigen::Dynamic, 1> m_onPath;  // rows of the current Y, false between calls
    std::vector<int> m_path;                         // the same rows, in the order found
};

// The elimination order of LdltFactor for A given by its lower triangle (order[k]: the row eliminated k-th): the
// fill-reducing order with every row of zero diagonal moved directly behind the last of its neighbours with a nonzero
// diagonal (see LdltFactor).
std::vector<int> factorOrder(const CscMatrix& lowerA, EliminationOrdering ordering);

// The elimination tree of a lower triangular factor L (strictly lower or with diagonal, sorted columns): the parent of
// column j is its first row below the diagonal, -1 at a root.
Eigen::VectorXi eliminationTree(const CscMatrix& L);

}  // namespace cardillo::misc
