#pragma once
#include <Eigen/Sparse>
#include <memory>
#include <stdexcept>
#include <vector>
#include "types.hpp"

namespace cardillo {

class TripletMatrix {
   public:
    using Triplet = Eigen::Triplet<real_t>;
    using ColSparse = Eigen::SparseMatrix<real_t, Eigen::ColMajor>;
    using RowSparse = Eigen::SparseMatrix<real_t, Eigen::RowMajor>;

    // Constructors
    TripletMatrix() = default;

    TripletMatrix(int rows, int cols) : m_n_rows(rows), m_n_cols(cols) {}

    TripletMatrix(int rows, int cols, std::shared_ptr<std::vector<Triplet>> data) : m_n_rows(rows), m_n_cols(cols) { m_blocks.push_back({0, 0, 1.0, false, std::move(data)}); }

    // Static constructors
    static TripletMatrix zero(int rows, int cols) { return TripletMatrix(rows, cols); }

    static TripletMatrix zeroLike(const TripletMatrix& other) { return TripletMatrix(other.m_n_rows, other.m_n_cols); }

    static TripletMatrix fromDiag(const VectorXr& diag) {
        std::vector<Triplet> trips;
        trips.reserve((size_t)diag.size());
        for (int i = 0; i < diag.size(); ++i) {
            trips.emplace_back(i, i, diag[i]);
        }
        return TripletMatrix((int)diag.size(), (int)diag.size(), std::make_shared<std::vector<Triplet>>(std::move(trips)));
    }

    // Entries of a compressed sparse matrix, stored zeros included.
    static TripletMatrix fromSparse(const ColSparse& m) {
        std::vector<Triplet> trips;
        trips.reserve((size_t)m.nonZeros());
        for (int c = 0; c < m.outerSize(); ++c)
            for (ColSparse::InnerIterator it(m, c); it; ++it) trips.emplace_back((int)it.row(), (int)it.col(), it.value());
        return TripletMatrix((int)m.rows(), (int)m.cols(), std::make_shared<std::vector<Triplet>>(std::move(trips)));
    }

    TripletMatrix zeroLike() const { return TripletMatrix(m_n_rows, m_n_cols); }

    // Horizontal concatenation
    TripletMatrix operator|(const TripletMatrix& other) const {
        TripletMatrix result = concat(other, true);
        result.invalidateCache();
        return result;
    }

    // Vertical concatenation
    TripletMatrix vConcat(const TripletMatrix& other) const {
        TripletMatrix result = concat(other, false);
        result.invalidateCache();
        return result;
    }

    // Scale operator: returns a scaled copy
    TripletMatrix operator*(real_t s) const {
        TripletMatrix result = *this;
        result.m_scale *= s;
        result.invalidateCache();
        return result;
    }

    // Transpose: returns a transposed copy
    TripletMatrix T() const {
        TripletMatrix result = *this;
        result.m_transposed = !result.m_transposed;
        std::swap(result.m_n_rows, result.m_n_cols);
        std::swap(result.m_rowScales, result.m_colScales);
        result.invalidateCache();
        return result;
    }

    // Scale rows: returns a copy with rows scaled by the given vector
    TripletMatrix scaleRows(const VectorXr& rowScales) const {
        if (rowScales.size() != m_n_rows) throw std::runtime_error("Row scale vector size mismatch");

        TripletMatrix result = *this;
        if (result.m_rowScales.empty()) {
            result.m_rowScales.assign((size_t)rowScales.size(), (real_t)1);
        }
        for (int i = 0; i < rowScales.size(); ++i) {
            result.m_rowScales[(size_t)i] *= rowScales[i];
        }
        result.invalidateCache();

        return result;
    }

    // Convert to Eigen SparseMatrix with internal caching.
    const ColSparse& asSparse() const {
        if (!m_sparse_cache_col) {
            auto outTriplets = materializeTriplets();
            ColSparse mat(m_n_rows, m_n_cols);
            mat.setFromTriplets(outTriplets.begin(), outTriplets.end());
            mat.makeCompressed();
            m_sparse_cache_col = std::make_shared<ColSparse>(std::move(mat));
        }
        return *m_sparse_cache_col;
    }

    const RowSparse& asSparseRowMajor() const {
        if (!m_sparse_cache_row) {
            auto outTriplets = materializeTriplets();
            RowSparse mat(m_n_rows, m_n_cols);
            mat.setFromTriplets(outTriplets.begin(), outTriplets.end());
            mat.makeCompressed();
            m_sparse_cache_row = std::make_shared<RowSparse>(std::move(mat));
        }
        return *m_sparse_cache_row;
    }

    // Accessors
    int nRows() const { return m_n_rows; }
    int nCols() const { return m_n_cols; }

   private:
    struct Block {
        int row_offset = 0;
        int col_offset = 0;
        real_t scale = 1.0;
        bool transposed = false;
        std::shared_ptr<std::vector<Triplet>> data;
    };

    int m_n_rows = 0;
    int m_n_cols = 0;
    real_t m_scale = 1.0;
    bool m_transposed = false;
    std::vector<real_t> m_rowScales;
    std::vector<real_t> m_colScales;

    std::vector<Block> m_blocks;

    mutable std::shared_ptr<ColSparse> m_sparse_cache_col;
    mutable std::shared_ptr<RowSparse> m_sparse_cache_row;

    std::vector<Triplet> materializeTriplets() const {
        std::vector<Triplet> outTriplets;
        size_t totalSize = 0;
        for (const auto& b : m_blocks) {
            totalSize += b.data->size();
        }
        outTriplets.reserve(totalSize);

        for (const auto& b : m_blocks) {
            bool effective_transpose = m_transposed ^ b.transposed;
            for (const auto& t : *(b.data)) {
                int r = effective_transpose ? t.col() : t.row();
                int c = effective_transpose ? t.row() : t.col();
                // A transpose of the whole matrix also swaps the block offsets.
                const int rr = r + (m_transposed ? b.col_offset : b.row_offset);
                const int cc = c + (m_transposed ? b.row_offset : b.col_offset);

                real_t v = t.value() * b.scale * m_scale;
                if (!m_rowScales.empty()) v *= m_rowScales[(size_t)rr];
                if (!m_colScales.empty()) v *= m_colScales[(size_t)cc];

                outTriplets.emplace_back(rr, cc, v);
            }
        }
        return outTriplets;
    }

    // Shared concat logic
    TripletMatrix concat(const TripletMatrix& other, bool horizontal) const {
        if (horizontal && m_n_rows != other.m_n_rows) throw std::runtime_error("Row mismatch for horizontal concat");
        if (!horizontal && m_n_cols != other.m_n_cols) throw std::runtime_error("Column mismatch for vertical concat");

        TripletMatrix result;
        result.m_n_rows = horizontal ? m_n_rows : m_n_rows + other.m_n_rows;
        result.m_n_cols = horizontal ? m_n_cols + other.m_n_cols : m_n_cols;

        // Fold pending matrix-level scale/transpose into block metadata so
        // concatenation preserves transforms from both operands.
        result.m_blocks = transformedBlocks();
        auto otherBlocks = other.transformedBlocks();
        for (const auto& b : otherBlocks) {
            Block shifted = b;
            if (horizontal)
                shifted.col_offset += m_n_cols;
            else
                shifted.row_offset += m_n_rows;
            result.m_blocks.push_back(shifted);
        }

        result.m_scale = 1.0;
        result.m_transposed = false;

        return result;
    }

    std::vector<Block> transformedBlocks() const {
        std::vector<Block> transformed;
        transformed.reserve(m_blocks.size());
        for (const auto& b : m_blocks) {
            Block out = b;
            out.scale *= m_scale;
            if (m_transposed) {
                out.transposed = !out.transposed;
                std::swap(out.row_offset, out.col_offset);
            }

            // Fold pending row/column scaling into block values so concat preserves semantics.
            if (!m_rowScales.empty() || !m_colScales.empty()) {
                auto scaledData = std::make_shared<std::vector<Triplet>>();
                scaledData->reserve(out.data->size());

                for (const auto& t : *out.data) {
                    const int lr = out.transposed ? t.col() : t.row();
                    const int lc = out.transposed ? t.row() : t.col();
                    const int rr = lr + out.row_offset;
                    const int cc = lc + out.col_offset;

                    real_t v = t.value();
                    if (!m_rowScales.empty()) v *= m_rowScales[(size_t)rr];
                    if (!m_colScales.empty()) v *= m_colScales[(size_t)cc];
                    scaledData->emplace_back(t.row(), t.col(), v);
                }

                out.data = std::move(scaledData);
            }
            transformed.push_back(out);
        }
        return transformed;
    }

    // Invalidate cached sparse matrix
    void invalidateCache() const {
        m_sparse_cache_col.reset();
        m_sparse_cache_row.reset();
    }
};

}  // namespace cardillo