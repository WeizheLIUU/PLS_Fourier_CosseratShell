#pragma once
#include "CompatibleShellPatch.h"
#include "CompatibleShellMatrixPullback.h"
#include <sofa/helper/ScopedAdvancedTimer.h>

namespace CosseratShell::shell::mc::research
{
// Compatible primary-strain reconstruction and elastic force/tangent assembly.
class CompatibleShellKernel
{
  public:
    using Vector = Eigen::VectorXd;
    using Matrix = Eigen::MatrixXd;
    using Model = std::unique_ptr<CompatibleShellPatch>;
    Model model;
    CompatibleDynamicsConfig config;
    Vector state, reference, residual;
    Matrix elasticCache, materialCache;
    // A material line depends only on the value and transverse derivative of
    // each axial coefficient. Assemble in that exact row space, then scatter
    // to the original Fourier coordinates. This is not model reduction.
    struct LineAssembly
    {
        Eigen::SparseMatrix<double> pullback;
        std::vector<Matrix> edgeX, edgeY, pointX;
        std::vector<unsigned> activeBegin, activeWidth;
        std::vector<unsigned> pointActiveWidth;
        std::vector<Matrix> activeX, activeY;
        std::vector<Eigen::Matrix<double, 12, 12>> materialRoots;
    };
    std::vector<LineAssembly> lineAssembly;
    CompatibleShellMatrixPullback elasticPullback;
    double energy = 0, area = 0;
    explicit CompatibleShellKernel(const CompatibleDynamicsConfig& c) : config(c)
    {
        const bool quadratic = c.transverseBasis == "quadratic";
        const bool legendre = c.transverseBasis == "legendre";
        const bool cubic = c.transverseBasis == "cubic_bspline";
        if (c.transverseBasis != "fourier" && !quadratic && !legendre && !cubic)
            throw std::invalid_argument("Unknown transverseBasis");
        if (c.transverseBasis != "fourier" && c.geometry != "plate")
            throw std::invalid_argument("Open polynomial transverse bases currently support plates only");
        if ((legendre && !c.transverseDegree) || (cubic && !c.transverseCells))
            throw std::invalid_argument("Polynomial degree or spline cells must be positive");
        model = std::make_unique<CompatibleShellPatch>(c);
        reference = model->reference;
        for (const auto& line : model->lines)
            for (const auto& point : line.m->points)
                area += point.weight;
        update(reference);
    }
    unsigned dofs() const
    {
        return reference.size();
    }
    template <class F> decltype(auto) visit(F&& f)
    {
        return f(*model);
    }
    void update(const Vector& q)
    {
        if (q.size() != reference.size() || !q.allFinite())
            throw std::invalid_argument("Compatible dynamics state size/finite");
        if (state.size() == q.size() && (state.array() == q.array()).all())
            return;
        visit(
            [&](auto& m)
            {
                // Each material curve owns its transport/stress cache. Evaluate
                // those independently, then reduce in the original fixed order.
                sofa::helper::ScopedAdvancedTimer timer("CompatibleElasticForceUpdate");
                const unsigned count = m.lines.size();
                shell::forEachAssemblyChunk(
                    count, std::min(std::max(1u, config.assemblyThreads), count),
                    [&](unsigned first, unsigned last)
                    {
                        for (unsigned i = first; i < last; ++i)
                        {
                            auto& line = m.lines[i];
                            m.updateLine(line, q);
                        }
                    });
                m.energy = 0;
                m.residual = Vector::Zero(dofs());
                for (const auto& line : m.lines)
                {
                    m.energy += line.m->energy;
                    m.residual.noalias() += line.pullback.transpose() * line.m->residual;
                }
                m.potential = m.energy;
                if (!std::isfinite(m.energy) || !m.residual.allFinite())
                    throw std::runtime_error("Nonfinite Compatible energy/gradient");
                energy = m.energy;
                residual = m.residual;
            });
        state = q;
        elasticCache.resize(0, 0);
        materialCache.resize(0, 0);
    }
    Vector tangentAction(const Vector& v, bool exact = true)
    {
        if (v.size() != dofs() || !v.allFinite())
            throw std::invalid_argument("Compatible tangent direction");
        Vector out = Vector::Zero(dofs());
        visit(
            [&](auto& m)
            {
                for (auto& l : m.lines)
                {
                    Vector local = l.pullback * v;
                    out.noalias() += l.pullback.transpose() * l.m->tangent(local, exact);
                }
            });
        return out;
    }
    void prepareLineAssembly()
    {
        if (!lineAssembly.empty())
            return;
        visit(
            [&](auto& m)
            {
                for (const auto& l : m.lines)
                {
                    // Recover the two Fourier evaluation rows from a nonzero Compatible
                    // shape value. The span is identical at every axial station.
                    Vector value = Vector::Zero(m.harmonics), dy = value;
                    double best = -1;
                    for (const auto& sample : l.samples)
                    {
                        for (unsigned a = 0; a < sample.size() / m.harmonics; ++a)
                        {
                            Vector v(m.harmonics), d(m.harmonics);
                            for (unsigned j = 0; j < m.harmonics; ++j)
                            {
                                v[j] = sample[a * m.harmonics + j].value;
                                d[j] = sample[a * m.harmonics + j].derivative;
                            }
                            if (v.squaredNorm() > best)
                            {
                                best = v.squaredNorm();
                                value = v;
                                dy = d;
                            }
                        }
                    }
                    value.normalize();
                    dy -= value * value.dot(dy);
                    const unsigned rank = dy.norm() > 1e-10 ? 2 : 1;
                    if (rank == 2)
                        dy.normalize();
                    LineAssembly cache;
                    std::vector<Eigen::Triplet<double>> entries;
                    for (unsigned a = 0; a < m.axialNodes; ++a)
                        for (unsigned r = 0; r < rank; ++r)
                            for (unsigned j = 0; j < m.harmonics; ++j)
                                for (unsigned c = 0; c < 6; ++c)
                                    entries.emplace_back(6 * (rank * a + r) + c, m.index(a, j, c),
                                                         r ? dy[j] : value[j]);
                    cache.pullback.resize(6 * rank * m.axialNodes, dofs());
                    cache.pullback.setFromTriplets(entries.begin(), entries.end());
                    auto compress = [&](const Matrix& full)
                    {
                        Matrix compact = full * cache.pullback.transpose();
                        if ((compact * cache.pullback - full).norm() >
                            2e-11 * std::max(1., full.norm()))
                            throw std::runtime_error(
                                "Compatible line assembly does not span exact derivative");
                        return compact;
                    };
                    for (unsigned k = 0; k < l.m->edges.size(); ++k)
                    {
                        const double h = l.m->edges[k].h;
                        cache.edgeX.push_back(compress(h * m.fieldJac(l, l.edgeSlot[k])));
                        cache.edgeY.push_back(compress(h * m.fieldJac(l, l.edgeSlot[k], true)));
                        const auto& x = cache.edgeX.back();
                        const auto& y = cache.edgeY.back();
                        unsigned first = x.cols(), last = 0;
                        for (int j = 0; j < x.cols(); ++j)
                            if (!x.col(j).isZero(0) || !y.col(j).isZero(0))
                            {
                                first = std::min(first, unsigned(j));
                                last = j + 1;
                            }
                        const unsigned count = last > first ? last - first : 0;
                        cache.activeBegin.push_back(count ? first : 0);
                        cache.activeWidth.push_back(count);
                        cache.activeX.emplace_back(x.middleCols(count ? first : 0, count));
                        cache.activeY.emplace_back(y.middleCols(count ? first : 0, count));
                    }
                    for (auto slot : l.pointSlot)
                    {
                        cache.pointX.push_back(compress(m.fieldJac(l, slot)));
                        unsigned width = 0;
                        const auto& x = cache.pointX.back();
                        for (unsigned j = 0; j < unsigned(x.cols()); ++j)
                            if (!x.col(j).isZero(0))
                                width = j + 1;
                        cache.pointActiveWidth.push_back(width);
                    }
                    for (const auto& p : l.m->points)
                    {
                        Eigen::LLT<Eigen::Matrix<double, 12, 12>> factor(p.weight * p.constitutive);
                        if (factor.info() != Eigen::Success)
                            throw std::runtime_error("Compatible constitutive quadrature metric is not positive definite");
                        cache.materialRoots.emplace_back(factor.matrixU());
                    }
                    lineAssembly.push_back(std::move(cache));
                }
                std::vector<const Eigen::SparseMatrix<double>*> maps;
                for (const auto& line : lineAssembly)
                    maps.push_back(&line.pullback);
                elasticPullback.initialize(maps, m.axialNodes, m.harmonics);
            });
    }
    const Matrix& elasticTangent(bool exact = true)
    {
        Matrix& assembled = exact ? elasticCache : materialCache;
        if (assembled.rows() == dofs())
            return assembled;
        // Assemble in the actual Compatible coefficient space. Carrier strip assembly
        // is deliberately not used: its artificial rows are not shell strips.
        prepareLineAssembly();
        assembled = Matrix::Zero(dofs(), dofs());
        visit(
            [&](auto& m)
            {
                std::vector<Matrix> contributions(m.lines.size());
                {
                sofa::helper::ScopedAdvancedTimer timer("CompatibleElasticLocalAssembly");
                shell::forEachAssemblyChunk(
                    unsigned(m.lines.size()), std::min(std::max(1u, config.assemblyThreads), unsigned(m.lines.size())),
                    [&](unsigned first, unsigned last)
                {
                for (unsigned lineIndex = first; lineIndex < last; ++lineIndex)
                {
                    auto& l = m.lines[lineIndex];
                    const auto& cache = lineAssembly[lineIndex];
                    const unsigned n = cache.pullback.rows();
                    Matrix lineK = Matrix::Zero(n, n);
                    auto& local = *l.m;
                    Matrix W = Matrix::Zero(6, n);
                    // Form one weighted strain matrix per curve, then perform
                    // one BLAS-3-style Gram contraction instead of repeatedly
                    // traversing the same tangent for every quadrature point.
                    Matrix weightedPoints(12 * local.points.size(), n);
                    std::vector<unsigned> pointWidths(local.points.size());
                    unsigned point = 0;
                    unsigned activePrefix = 0;
                    for (unsigned k = 0; k < local.edges.size(); ++k)
                    {
                        const auto& e = local.edges[k];
                        // Compatible support is local. Unvisited coefficient columns
                        // remain exactly zero; do not multiply those zeros at
                        // every transport stage. Keep all nonzero entries.
                        if (activePrefix)
                            W.leftCols(activePrefix) = (e.A * W.leftCols(activePrefix)).eval();
                        const unsigned firstColumn = cache.activeBegin[k], count = cache.activeWidth[k];
                        if (count)
                            W.middleCols(firstColumn, count).noalias() +=
                                e.L * cache.activeX[k] + e.J * cache.activeY[k];
                        activePrefix = std::max(activePrefix, firstColumn + count);
                        if (point < local.points.size() && local.points[point].node == e.child)
                        {
                            // Transport to a point cannot depend on downstream
                            // axial coefficients. The support was checked from
                            // the exact Compatible maps, with no magnitude threshold.
                            const unsigned width = std::max(activePrefix, cache.pointActiveWidth[point]);
                            pointWidths[point] = width;
                            Matrix B(12, width);
                            B << cache.pointX[point].leftCols(width), W.leftCols(width);
                            weightedPoints.block(12 * point, 0, 12, width).noalias() =
                                cache.materialRoots[point] * B;
                            ++point;
                        }
                    }
                    if (point != local.points.size())
                        throw std::runtime_error("Compatible tangent quadrature traversal");
                    // Group quadrature rows with the same causal support. This
                    // is the identical sum B_p^T C_p B_p, without BLAS products
                    // over the structurally zero downstream columns. Unwritten
                    // tails of weightedPoints are deliberately never read.
                    for (unsigned firstPoint = 0; firstPoint < point;)
                    {
                        unsigned lastPoint = firstPoint + 1;
                        const unsigned width = pointWidths[firstPoint];
                        while (lastPoint < point && pointWidths[lastPoint] == width)
                            ++lastPoint;
                        lineK.topLeftCorner(width, width) += shell::denseGram(
                            weightedPoints.block(12 * firstPoint, 0,
                                                 12 * (lastPoint - firstPoint), width));
                        firstPoint = lastPoint;
                    }
                    if (exact)
                    {
                        local.prepareGeometric();
                        // Reverse elimination of the transverse-strain sensitivity:
                        // retain only a 6 x N cross block, never an N-column AD sweep.
                        Matrix T = Matrix::Zero(6, n);
                        for (int k = int(local.edges.size()) - 1; k >= 0; --k)
                        {
                            const auto& e = local.edges[k];
                            const auto& H = local.edgeHessians[k];
                            Matrix Z(12, n);
                            Z << cache.edgeX[k], cache.edgeY[k];
                            const Matrix D = e.L * Z.topRows(6) + e.J * Z.bottomRows(6);
                            const Matrix cross = D.transpose() * T;
                            lineK += cross + cross.transpose();
                            lineK.noalias() +=
                                Z.transpose() * H.template topLeftCorner<12, 12>() * Z;
                            T = (e.A.transpose() * T + H.template block<6, 12>(12, 0) * Z).eval();
                        }
                    }
                    contributions[lineIndex] = std::move(lineK);
                }
                });
                }
                sofa::helper::ScopedAdvancedTimer timer("CompatibleElasticPullback");
                assembled = elasticPullback.assemble(contributions, config.assemblyThreads);
            });
        if (!assembled.allFinite())
            throw std::runtime_error("Nonfinite Compatible elastic tangent");
        assembled = .5 * (assembled + assembled.transpose()).eval();
        return assembled;
    }
    std::vector<Transform> surface(unsigned rows = 33)
    {
        std::vector<Transform> out;
        visit(
            [&](auto& m)
            {
                out.reserve(rows * m.stations.size());
                for (unsigned row = 0; row < rows; ++row)
                {
                    double y = m.width * row / (rows - 1.);
                    auto l = m.makeMaterialLine(y);
                    m.updateLine(l, state);
                    for (auto node : l.displayNodes)
                        out.push_back(l.m->poses[node]);
                }
            });
        return out;
    }
};
} // namespace CosseratShell::shell::mc::research
