#pragma once
#include "CompatibleShellKernel.h"

namespace CosseratShell::shell::mc::research
{
// SOFA boundary convention: world linear velocity followed by world angular
// velocity. The transport inside each material curve is body angular/linear.
struct CompatibleFrameSample
{
    Transform pose;
    Eigen::MatrixXd J, compactJ;
    unsigned line = 0, node = 0;
    unsigned activeWidth = 0; // Exact axial support of compactJ, never a tolerance.
    double weight = 0;
};
class CompatibleShellKinematics
{
  public:
    using Line = CompatibleFourierShell::Line;
    using Matrix = Eigen::MatrixXd;
    using Vector = Eigen::VectorXd;
    struct Curve
    {
        Line line;
        Vector referenceOffset;
        std::vector<Matrix> fields, compactFields;
        // Nonzero columns of h*fieldJac are fixed by Compatible support. Retain every
        // nonzero (no thresholding), so this is exact sparse algebra.
        std::vector<std::vector<unsigned>> activeColumns;
        std::vector<Matrix> activeX;
        Eigen::SparseMatrix<double> posePullback;
        std::vector<std::pair<unsigned, unsigned>> targets;
    };
    std::vector<Curve> curves;
    std::vector<CompatibleFrameSample> samples;
    CompatibleShellMatrixPullback matrixPullback;
    Vector cached;
    unsigned assemblyThreads = 1;
    bool expandJacobians = true;
    void initialize(CompatibleShellKernel& kernel, const std::vector<Eigen::Vector2d>& points,
                    bool quadrature, bool expand = true)
    {
        expandJacobians = expand;
        curves.clear();
        samples.clear();
        cached.resize(0);
        assemblyThreads = std::max(1u, kernel.config.assemblyThreads);
        kernel.visit(
            [&](auto& m)
            {
                auto make = [&](double y, double weight)
                {
                    return m.makeMaterialLine(y, weight);
                };
                auto addCurve = [&](Line line)
                {
                    Curve c;
                    c.line = std::move(line);
                    c.referenceOffset = c.line.referenceOffset;
                    Vector row = Vector::Zero(m.harmonics);
                    double best = -1;
                    for (const auto& sample : c.line.samples)
                        for (unsigned a = 0; a < sample.size() / m.harmonics; ++a)
                        {
                            Vector v(m.harmonics);
                            for (unsigned j = 0; j < m.harmonics; ++j)
                                v[j] = sample[a * m.harmonics + j].value;
                            if (v.squaredNorm() > best)
                            {
                                best = v.squaredNorm();
                                row = v;
                            }
                        }
                    row.normalize();
                    std::vector<Eigen::Triplet<double>> entries;
                    for (unsigned a = 0; a < m.axialNodes; ++a)
                        for (unsigned j = 0; j < m.harmonics; ++j)
                            for (unsigned component = 0; component < 6; ++component)
                                entries.emplace_back(6 * a + component, m.index(a, j, component),
                                                     row[j]);
                    c.posePullback.resize(6 * m.axialNodes, kernel.dofs());
                    c.posePullback.setFromTriplets(entries.begin(), entries.end());
                    for (unsigned k = 0; k < c.line.m->edges.size(); ++k)
                    {
                        c.fields.push_back(m.fieldJac(c.line, c.line.edgeSlot[k]));
                        c.compactFields.push_back(c.fields.back() * c.posePullback.transpose());
                        if ((c.compactFields.back() * c.posePullback - c.fields.back()).norm() >
                            2e-11 * std::max(1., c.fields.back().norm()))
                            throw std::runtime_error("Compatible pose row-space mismatch");
                        auto& columns = c.activeColumns.emplace_back();
                        const auto& field = c.compactFields.back();
                        for (unsigned j = 0; j < field.cols(); ++j)
                            if (!field.col(j).isZero(0))
                                columns.push_back(j);
                        auto& x = c.activeX.emplace_back(6, columns.size());
                        for (unsigned j = 0; j < columns.size(); ++j)
                            x.col(j) = c.line.m->edges[k].h * field.col(columns[j]);
                    }
                    curves.push_back(std::move(c));
                };
                auto add = [&](unsigned line, unsigned node, double weight)
                {
                    curves[line].targets.emplace_back(node, samples.size());
                    CompatibleFrameSample sample;
                    sample.line = line;
                    sample.node = node;
                    sample.weight = weight;
                    samples.push_back(std::move(sample));
                };
                if (quadrature)
                {
                    // Build the same physical quadrature curves; no display mass.
                    for (unsigned panel = 0; panel < m.yPanels; ++panel)
                        for (auto [u, w] :
                             CompatibleFourierShell::integrationRule(
                                 kernel.config.transverseGauss ? kernel.config.transverseGauss :
                                                                 kernel.config.gauss))
                        {
                            addCurve(
                                make(m.width * (panel + u) / m.yPanels, m.width * w / m.yPanels));
                            const unsigned l = curves.size() - 1;
                            for (const auto& p : curves[l].line.m->points)
                                add(l, p.node, p.weight);
                        }
                }
                else
                {
                    std::vector<double> ys;
                    for (const auto& p : points)
                    {
                        auto found = std::find(ys.begin(), ys.end(), p[1]);
                        unsigned l = found - ys.begin();
                        if (found == ys.end())
                        {
                            ys.push_back(p[1]);
                            // Physical attachment locations need not coincide with
                            // strain nodes or area Gauss points. Insert their CF4
                            // transport stops on this dependent observation curve.
                            std::vector<double> positions;
                            for (const auto& point : points)
                                if (point[1] == p[1])
                                {
                                    if (!std::isfinite(point[0]) || point[0] < 0 || point[0] > m.L)
                                        throw std::invalid_argument("Frame axial coordinate outside shell");
                                    positions.push_back(point[0]);
                                }
                            addCurve(m.makeMaterialLine(p[1], 0, positions));
                        }
                        const auto& line = curves[l].line;
                        auto station = std::min_element(line.displayS.begin(), line.displayS.end(),
                            [&](double a, double b) { return std::abs(a - p[0]) < std::abs(b - p[0]); });
                        if (station == line.displayS.end() || std::abs(*station - p[0]) > 1e-12 * std::max(1., m.L))
                            throw std::runtime_error("Requested frame transport station missing");
                        add(l, line.displayNodes.at(station - line.displayS.begin()), 0);
                    }
                }
                std::vector<const Eigen::SparseMatrix<double>*> maps;
                for (const auto& curve : curves)
                    maps.push_back(&curve.posePullback);
                matrixPullback.initialize(maps, m.axialNodes, m.harmonics);
            });
        update(kernel);
    }
    void update(CompatibleShellKernel& kernel)
    {
        update(kernel, kernel.state);
    }
    void update(CompatibleShellKernel& kernel, const Vector& state)
    {
        if (cached.size() == state.size() && (cached.array() == state.array()).all())
            return;
        kernel.visit(
            [&](auto&)
            {
                shell::forEachAssemblyChunk(
                    unsigned(curves.size()),
                    std::min(std::max(1u, kernel.config.assemblyThreads), unsigned(curves.size())),
                    [&](unsigned first, unsigned last)
                {
                for (unsigned curve = first; curve < last; ++curve)
                {
                    auto& c = curves[curve];
                    // A mapping needs pose transport, not another evaluation
                    // of transverse strain, elastic stress and reverse forces.
                    // Reuse the exact SE(3) transport/Jacobian kernels.
                    const Vector coefficients = c.line.pullback * state + c.referenceOffset;
                    for (auto& edge : c.line.m->edges)
                    {
                        edge.x = edge.h * edge.shape.gather(coefficients);
                        const auto step = transportExp(edge.x, 1.);
                        c.line.m->poses[edge.child] = multiply(c.line.m->poses[edge.parent], step);
                        edge.A = adjointSE3(inverseTransform(step));
                        edge.J = kgeo::rightJacobian(edge.x);
                    }
                    // Never advertise stale elastic caches on this pose-only carrier.
                    c.line.m->state.resize(0);
                    c.line.m->geometricReady = false;
                    Matrix P = Matrix::Zero(6, c.posePullback.rows());
                    unsigned activePrefix = 0;
                    auto save = [&](unsigned node)
                    {
                        for (auto [n, i] : c.targets)
                            if (n == node)
                            {
                                auto& s = samples[i];
                                s.pose = c.line.m->poses[node];
                                s.activeWidth = activePrefix;
                                s.compactJ.resize(6, P.cols());
                                s.compactJ.topRows(3) = s.pose.R * P.bottomRows(3);
                                s.compactJ.bottomRows(3) = s.pose.R * P.topRows(3);
                                if (expandJacobians)
                                    s.J.noalias() = s.compactJ * c.posePullback;
                            }
                    };
                    save(0);
                    for (unsigned k = 0; k < c.line.m->edges.size(); ++k)
                    {
                        const auto& e = c.line.m->edges[k];
                        if (activePrefix)
                            P.leftCols(activePrefix) = (e.A * P.leftCols(activePrefix)).eval();
                        const Matrix increment = e.J * c.activeX[k];
                        for (unsigned j = 0; j < c.activeColumns[k].size(); ++j)
                        {
                            const auto column = c.activeColumns[k][j];
                            P.col(column) += increment.col(j);
                            activePrefix = std::max(activePrefix, column + 1);
                        }
                        save(e.child);
                    }
                }
                });
            });
        cached = state;
    }
    // Exact Jv / J^T f through the curve row space. Native callbacks do not
    // need the expanded six-by-global-DOF matrix at every integration point.
    std::vector<Vec6d> applyJacobian(const Vector& direction) const
    {
        std::vector<Vec6d> out(samples.size(), Vec6d::Zero());
        for (const auto& c : curves)
        {
            const Vector local = c.posePullback * direction;
            for (auto [node, i] : c.targets)
                out[i].noalias() = samples[i].compactJ * local;
        }
        return out;
    }
    Vector applyJacobianTranspose(const std::vector<Vec6d>& forces) const
    {
        if (forces.size() != samples.size())
            throw std::invalid_argument("Compatible frame wrench count");
        Vector out = Vector::Zero(cached.size());
        for (const auto& c : curves)
        {
            Vector local = Vector::Zero(c.posePullback.rows());
            for (auto [node, i] : c.targets)
                local.noalias() += samples[i].compactJ.transpose() * forces[i];
            out.noalias() += c.posePullback.transpose() * local;
        }
        return out;
    }
    std::vector<Vec6d> acceleration(const Vector& velocity) const
    {
        std::vector<Vec6d> out(samples.size(), Vec6d::Zero());
        for (const auto& c : curves)
        {
            const Vector localVelocity = c.posePullback * velocity;
            Vec6d z = Vec6d::Zero(), a = z;
            for (unsigned k = 0; k < c.line.m->edges.size(); ++k)
            {
                const auto& e = c.line.m->edges[k];
                Vec6d b = Vec6d::Zero();
                for (unsigned j = 0; j < c.activeColumns[k].size(); ++j)
                    b.noalias() += c.activeX[k].col(j) * localVelocity[c.activeColumns[k][j]];
                const Vec6d eta = e.J * b, u = e.A * z;
                a = e.A * a - adSE3(eta) * u + jacobianProductDerivative(e.x, b) * b;
                z = u + eta;
                for (auto [n, i] : c.targets)
                    if (n == e.child)
                    {
                        out[i].head<3>() =
                            samples[i].pose.R * (a.tail<3>() + z.head<3>().cross(z.tail<3>()));
                        out[i].tail<3>() = samples[i].pose.R * a.head<3>();
                    }
            }
        }
        return out;
    }
    // Assemble d(J^T f)/dq in one forward/reverse curve traversal. f is
    // fixed in the local shell reference world's [linear, angular] ordering.
    // Angular wrench directions are nonconservative; do not symmetrize this.
    Matrix forceDerivative(const std::vector<Vec6d>& forces) const
    {
        if (forces.size() != samples.size())
            throw std::invalid_argument("Compatible frame wrench count");
        if (std::all_of(forces.begin(), forces.end(),
                        [](const Vec6d& f) { return f.isZero(0); }))
            return Matrix::Zero(cached.size(), cached.size());
        std::vector<Matrix> localHessians(curves.size());
        {
        sofa::helper::ScopedAdvancedTimer timer("CompatibleFrameHessianLocal");
        shell::forEachAssemblyChunk(
            unsigned(curves.size()), std::min(assemblyThreads, unsigned(curves.size())),
            [&](unsigned first, unsigned last)
        {
          for (unsigned curve = first; curve < last; ++curve)
          {
            const auto& c = curves[curve];
            bool loaded = false;
            for (auto [node, i] : c.targets)
                loaded |= !forces[i].isZero(0);
            if (!loaded)
                continue;
            const auto& m = *c.line.m;
            const unsigned n = c.posePullback.rows();
            Matrix localH = Matrix::Zero(n, n);
            std::vector<Matrix> P(m.poses.size(), Matrix::Zero(6, n));
            std::vector<Vec6d> adj(m.poses.size(), Vec6d::Zero());
            for (unsigned k = 0; k < m.edges.size(); ++k)
            {
                const auto& e = m.edges[k];
                P[e.child] = e.A * P[e.parent] + e.h * e.J * c.compactFields[k];
            }
            for (auto [node, i] : c.targets)
            {
                Vec6d w;
                w.head<3>() = samples[i].pose.R.transpose() * forces[i].tail<3>();
                w.tail<3>() = samples[i].pose.R.transpose() * forces[i].head<3>();
                adj[node] += w;
                Mat6d G = Mat6d::Zero();
                G.topLeftCorner<3, 3>() = hat3(w.head<3>());
                G.bottomLeftCorner<3, 3>() = hat3(w.tail<3>());
                localH.noalias() += P[node].transpose() * G * P[node];
            }
            for (int k = int(m.edges.size()) - 1; k >= 0; --k)
            {
                const auto& e = m.edges[k];
                const auto& X = c.activeX[k];
                const auto& columns = c.activeColumns[k];
                const Matrix AP = e.A * P[e.parent];
                const Vec6d& w = adj[e.child];
                Mat6d contraction, R;
                for (int j = 0; j < 6; ++j)
                {
                    contraction.col(j) = -adSE3(e.J.col(j)).transpose() * w;
                    R.col(j) = kgeo::rightJacobianDerivative(e.x, Vec6d::Unit(j)).transpose() * w;
                }
                const Matrix cross = AP.transpose() * (contraction * X);
                const Matrix quadratic = X.transpose() * R * X;
                for (unsigned j = 0; j < columns.size(); ++j)
                {
                    localH.col(columns[j]) += cross.col(j);
                    for (unsigned i = 0; i < columns.size(); ++i)
                        localH(columns[i], columns[j]) += quadratic(i, j);
                }
                adj[e.parent] += e.A.transpose() * w;
            }
            localHessians[curve] = std::move(localH);
          }
        });
        }
        sofa::helper::ScopedAdvancedTimer timer("CompatibleFrameHessianPullback");
        return matrixPullback.assemble(localHessians, assemblyThreads);
    }
    // Apply d(J^T f)/dq to a direction by differentiating the reverse force
    // recursion. The RHS needs a vector, not a full dJ at every sample.
    Vector forceDerivativeAction(const Vector& direction,
                                 const std::vector<Vec6d>& forces) const
    {
        if (direction.size() != cached.size() || forces.size() != samples.size())
            throw std::invalid_argument("Compatible force differential dimensions");
        std::vector<Vector> contributions(curves.size());
        shell::forEachAssemblyChunk(
            unsigned(curves.size()), std::min(assemblyThreads, unsigned(curves.size())),
            [&](unsigned first, unsigned last)
            {
                for (unsigned curve = first; curve < last; ++curve)
                {
                    const auto& c = curves[curve];
                    bool loaded = false;
                    for (auto [node, i] : c.targets)
                        loaded |= !forces[i].isZero(0);
                    if (!loaded)
                        continue;
                    const auto& m = *c.line.m;
                    const Vector localDirection = c.posePullback * direction;
                    std::vector<Vec6d> eta(m.poses.size(), Vec6d::Zero());
                    std::vector<Vec6d> dx(m.edges.size(), Vec6d::Zero());
                    for (unsigned k = 0; k < m.edges.size(); ++k)
                    {
                        const auto& e = m.edges[k];
                        for (unsigned j = 0; j < c.activeColumns[k].size(); ++j)
                            dx[k] += c.activeX[k].col(j) * localDirection[c.activeColumns[k][j]];
                        eta[e.child] = e.A * eta[e.parent] + e.J * dx[k];
                    }
                    std::vector<Vec6d> adj(m.poses.size(), Vec6d::Zero()), derivative = adj;
                    for (auto [node, i] : c.targets)
                    {
                        Vec6d w;
                        w.head<3>() = samples[i].pose.R.transpose() * forces[i].tail<3>();
                        w.tail<3>() = samples[i].pose.R.transpose() * forces[i].head<3>();
                        adj[node] += w;
                        derivative[node].head<3>() -= eta[node].head<3>().cross(w.head<3>());
                        derivative[node].tail<3>() -= eta[node].head<3>().cross(w.tail<3>());
                    }
                    Vector local = Vector::Zero(c.posePullback.rows());
                    for (int k = int(m.edges.size()) - 1; k >= 0; --k)
                    {
                        const auto& e = m.edges[k];
                        const Mat6d dJ = kgeo::rightJacobianDerivative(e.x, dx[k]);
                        const Vec6d edgeDerivative =
                            dJ.transpose() * adj[e.child] + e.J.transpose() * derivative[e.child];
                        for (unsigned j = 0; j < c.activeColumns[k].size(); ++j)
                            local[c.activeColumns[k][j]] += c.activeX[k].col(j).dot(edgeDerivative);
                        derivative[e.parent] +=
                            e.A.transpose() *
                            (derivative[e.child] - adSE3(e.J * dx[k]).transpose() * adj[e.child]);
                        adj[e.parent] += e.A.transpose() * adj[e.child];
                    }
                    contributions[curve] = c.posePullback.transpose() * local;
                }
            });
        Vector result = Vector::Zero(cached.size());
        for (const auto& contribution : contributions)
            if (contribution.size())
                result += contribution;
        return result;
    }
    // Directional derivative of each WORLD Jacobian, at fixed body/world force.
    std::vector<Matrix> derivative(const Vector& direction) const
    {
        std::vector<Matrix> out(samples.size());
        for (const auto& c : curves)
        {
            // The pose depends on one Fourier value row at this y. Propagate
            // in that exact row space, then scatter to every original DOF.
            Matrix P = Matrix::Zero(6, c.posePullback.rows()), dP = P;
            const Vector localDirection = c.posePullback * direction;
            auto save = [&](unsigned node)
            {
                const Vec6d eta = P * localDirection;
                for (auto [n, i] : c.targets)
                    if (n == node)
                    {
                        const auto& R = samples[i].pose.R;
                        out[i].resize(6, cached.size());
                        out[i].topRows(3) =
                            (R * (hat3(eta.head<3>()) * P.bottomRows(3) + dP.bottomRows(3))) *
                            c.posePullback;
                        out[i].bottomRows(3) =
                            (R * (hat3(eta.head<3>()) * P.topRows(3) + dP.topRows(3))) *
                            c.posePullback;
                    }
            };
            save(0);
            for (unsigned k = 0; k < c.line.m->edges.size(); ++k)
            {
                const auto& e = c.line.m->edges[k];
                const Matrix X = e.h * c.compactFields[k];
                const Vec6d dx = X * localDirection;
                const Mat6d dA = -adSE3(e.J * dx) * e.A;
                const Mat6d dJ = kgeo::rightJacobianDerivative(e.x, dx);
                dP = (dA * P + e.A * dP + dJ * X).eval();
                P = (e.A * P + e.J * X).eval();
                save(e.child);
            }
        }
        return out;
    }
};
} // namespace CosseratShell::shell::mc::research
