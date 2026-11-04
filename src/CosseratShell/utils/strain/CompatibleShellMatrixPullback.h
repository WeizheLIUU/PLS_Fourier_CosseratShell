#pragma once

#include <CosseratShell/utils/ShellParallel.h>
#include "ShellDenseAlgebra.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <stdexcept>
#include <vector>

namespace CosseratShell::shell::mc::research
{
// Exact sum of P_l^T H_l P_l for P_l = I_axial (x) F_l (x) I_6.
// Contract all Fourier rows together, rather than materializing one global
// matrix per curve. No coefficients, couplings, or quadrature terms are dropped.
class CompatibleShellMatrixPullback
{
  public:
    using Matrix = Eigen::MatrixXd;
    unsigned nodes = 0, harmonics = 0;
    std::vector<unsigned> ranks, offsets;
    Matrix weights;

    void initialize(const std::vector<const Eigen::SparseMatrix<double>*>& maps,
                    unsigned axialNodes, unsigned fourierHarmonics)
    {
        nodes = axialNodes;
        harmonics = fourierHarmonics;
        ranks.clear();
        offsets.clear();
        unsigned count = 0;
        for (const auto* p : maps)
        {
            if (!nodes || !harmonics || p->cols() != 6 * nodes * harmonics ||
                p->rows() % (6 * nodes))
                throw std::invalid_argument("Compatible Fourier pullback dimensions");
            const unsigned rank = p->rows() / (6 * nodes);
            if (!rank)
                throw std::invalid_argument("Empty Compatible Fourier pullback");
            ranks.push_back(rank);
            offsets.push_back(count);
            count += rank * rank;
        }
        weights.resize(count, harmonics * harmonics);
        for (unsigned line = 0; line < maps.size(); ++line)
        {
            const auto& p = *maps[line];
            const unsigned rank = ranks[line];
            Matrix row(rank, harmonics);
            for (unsigned r = 0; r < rank; ++r)
                for (unsigned j = 0; j < harmonics; ++j)
                    row(r, j) = p.coeff(6 * r, 6 * j);
            std::vector<Eigen::Triplet<double>> entries;
            for (unsigned a = 0; a < nodes; ++a)
                for (unsigned r = 0; r < rank; ++r)
                    for (unsigned j = 0; j < harmonics; ++j)
                        for (unsigned c = 0; c < 6; ++c)
                            entries.emplace_back(6 * (rank * a + r) + c,
                                                 6 * (harmonics * a + j) + c, row(r, j));
            Eigen::SparseMatrix<double> expected(p.rows(), p.cols());
            expected.setFromTriplets(entries.begin(), entries.end());
            if ((p - expected).norm() != 0)
                throw std::invalid_argument("Compatible pullback is not a repeated Fourier row map");
            for (unsigned r = 0; r < rank; ++r)
                for (unsigned s = 0; s < rank; ++s)
                    for (unsigned j = 0; j < harmonics; ++j)
                        for (unsigned k = 0; k < harmonics; ++k)
                            weights(offsets[line] + rank * r + s, harmonics * j + k) =
                                row(r, j) * row(s, k);
        }
    }

    Matrix assemble(const std::vector<Matrix>& local, unsigned workers) const
    {
        if (local.size() != ranks.size())
            throw std::invalid_argument("Compatible pullback matrix count");
        // Rows encode the axial pair and the 6x6 component pair; columns
        // encode curve and local Fourier row pair.
        Matrix packed(36 * nodes * nodes, weights.rows());
        for (unsigned line = 0; line < local.size(); ++line)
        {
            const unsigned rank = ranks[line];
            if (!local[line].size())
            {
                packed.middleCols(offsets[line], rank * rank).setZero();
                continue;
            }
            if (local[line].rows() != 6 * nodes * rank ||
                local[line].cols() != 6 * nodes * rank)
                throw std::invalid_argument("Compatible local pullback matrix dimensions");
            for (unsigned r = 0; r < rank; ++r)
                for (unsigned s = 0; s < rank; ++s)
                {
                    auto column = packed.col(offsets[line] + rank * r + s);
                    for (unsigned a = 0; a < nodes; ++a)
                        for (unsigned b = 0; b < nodes; ++b)
                            for (unsigned c = 0; c < 6; ++c)
                                for (unsigned d = 0; d < 6; ++d)
                                    column[36 * (nodes * a + b) + 6 * c + d] =
                                        local[line](6 * (rank * a + r) + c,
                                                    6 * (rank * b + s) + d);
                }
        }
        Matrix result(6 * nodes * harmonics, 6 * nodes * harmonics);
        shell::forEachAssemblyChunk(
            nodes * nodes, std::min(std::max(1u, workers), nodes * nodes),
            [&](unsigned first, unsigned last)
            {
                // Each task owns disjoint axial blocks; no atomic updates or
                // thread-dependent reductions. Contract over all lines.
                const Matrix values = shell::denseProduct(
                    packed.middleRows(36 * first, 36 * (last - first)), weights);
                for (unsigned pair = first; pair < last; ++pair)
                {
                    const unsigned a = pair / nodes, b = pair % nodes;
                    for (unsigned j = 0; j < harmonics; ++j)
                        for (unsigned k = 0; k < harmonics; ++k)
                            for (unsigned c = 0; c < 6; ++c)
                                for (unsigned d = 0; d < 6; ++d)
                                    result(6 * (harmonics * a + j) + c,
                                           6 * (harmonics * b + k) + d) =
                                        values(36 * (pair - first) + 6 * c + d, harmonics * j + k);
                }
            });
        return result;
    }
};
} // namespace CosseratShell::shell::mc::research
