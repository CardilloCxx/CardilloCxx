#pragma once

#include <vector>

#include "types.hpp"

namespace cardillo::misc {

// Fill-reducing elimination orders of a symmetric sparse matrix A (its pattern), for its L D L^T factorization
// (misc/ldlt_factor.hpp).
//
// The Schur Gauss-Seidel solver depends on the height of the elimination tree, not only on the fill: a contact costs
// the rows on the paths from its velocities to the root. AMD minimizes fill only and orders a chain (a rod) almost
// sequentially, so the tree is a path through the whole chain. Nested dissection splits the graph of A by a small
// vertex separator, orders both halves recursively and the separator last; the separators form the upper levels of
// the tree, so its height is about the sum of the separator sizes along one branch (a chain: log2(n) separators).
//
//   AMD               Eigen's approximate minimum degree
//   NestedDissection  recursive level-structure bisection (George and Liu): from a pseudo-peripheral vertex, the
//                     breadth-first levels of each connected part; the level that splits the part in half, restricted
//                     to its vertices with a neighbour in the next level, is the separator. Parts with at most
//                     kNestedDissectionLeafSize vertices or fewer than three levels are ordered by AMD.
//
// Port of ffclib's ordering (FlexibleFrictionalContactLibrary/ffclib, src/ffclib/ordering.cpp) without METIS; both
// produce the same order for the same pattern.
enum class EliminationOrdering { AMD, NestedDissection };

// order[k] = the row of A eliminated k-th. A is given by its pattern: one triangle or both (entries of either triangle
// count for both, the diagonal is ignored).
std::vector<int> eliminationOrder(const CscMatrix& A, EliminationOrdering ordering);

const char* orderingName(EliminationOrdering ordering);

}  // namespace cardillo::misc
