#pragma once
#include "OpenTransverseBasis.h"
#include <CosseratShell/utils/MCStrainShell.h>
#include <Eigen/Sparse>
#include <Eigen/Cholesky>
#include <memory>

namespace CosseratShell::shell::mc::research
{
// Primary xi1: continuous PLS in s; Fourier or periodic splines in phi.
// xi2 is NOT an independent
// unknown: the native MC SE(3)/compatibility transport computes it. This
// research discretization retains the unchanged fully integrated C6 energy.
// Virtual two-row carriers are algebraic value/derivative samplers, not a
// physical strip mesh. Never call native assembleStrips/surfaceGrid on them.
class CompatibleFourierShell
{
  public:
    struct Term
    {
        unsigned index;
        double value, derivative;
    };
    struct Line
    {
        std::unique_ptr<Model> m;
        Eigen::SparseMatrix<double> pullback;
        // Fixed affine reference strain on the value/dy carrier. All native
        // geometries use the same update and derivative paths.
        Eigen::VectorXd referenceOffset;
        std::vector<std::vector<Term>> samples;
        std::vector<unsigned> edgeSlot, pointSlot, displayNodes;
        std::vector<double> displayS;
        unsigned loadNode = 0;
        double phi = 0, phiWeight = 0;
    };
    unsigned cells, modes, phiPoints, substeps, gauss, harmonics, axialDegree, axialNodes, collarBubbles;
    double R, h, E, nu, L, collar, end, alpha, D;
    bool flat;
    bool quadraticTransverse = false;
    unsigned openLegendreDegree = 0, openCubicCells = 0;
    unsigned periodicSplineCells = 0, periodicSplineDegree = 2;
    Mat12d H;
    Eigen::VectorXd reference, residual;
    std::vector<Line> lines;
    double energy = 0, potential = 0, reaction = 0;
    std::array<double, 5> energyGroups{};
    CompatibleFourierShell(unsigned n, unsigned M, unsigned nphi, double ratio, double cwidth,
                           unsigned order = 4, unsigned sub = 1, bool flatPatch = false,
                           double flatLength = .15, unsigned bubbles = 0, unsigned periodicCells = 0,
                           unsigned periodicDegree = 2, unsigned axialOrder = 1)
        : cells(n), modes(M), phiPoints(nphi), substeps(sub), gauss(order), harmonics(periodicCells ? periodicCells : 2 * M + 1),
          axialDegree(axialOrder), axialNodes(axialOrder * n + 1), collarBubbles(flatPatch ? 0 : bubbles), R(.1), h(R * ratio),
          E(1e6), nu(.3), L(0), collar(cwidth), end(R * (M_PI / 2 - .05)), alpha(.05),
          D(E * h * h * h / (12 * (1 - nu * nu))), flat(flatPatch),
          H(material(E, nu, h, 5. / 6., .7))
    {
        periodicSplineCells = periodicCells;
        periodicSplineDegree = periodicDegree;
        if (periodicCells && (flatPatch || periodicCells < std::max(4u, periodicDegree + 1) || nphi % periodicCells ||
                              (periodicDegree != 2 && periodicDegree != 3 && periodicDegree != 5)))
            throw std::invalid_argument("Periodic splines require a closed shell, degree 2/3/5, enough cells and whole Gauss panels");
        if (!n || nphi < 2 * M + 1 || !sub || h <= 0 || bubbles > 2 ||
            axialDegree != 1)
            throw std::invalid_argument("Compatible Fourier resolution");
        if (flat)
        {
            end = flatLength;
            collar = 0;
        }
        L = end - collar;
        if (L <= 0 || (!flat && collar <= 0))
            throw std::invalid_argument("MC collar/length");
        reference = Eigen::VectorXd::Zero(dofs());
        for (unsigned i = 0; i < axialNodes; ++i)
            for (unsigned f = 0; f < (periodicCells ? harmonics : 1u); ++f)
            {
                if (!flat)
                    reference[index(i, f, 1)] = -1.;
                reference[index(i, f, 3)] = 1.;
            }
        auto addLine = [&](double phi, double weight)
        {
            lines.push_back(makeLine(phi, weight));
            auto& line = lines.back();
            line.m->setReference(line.pullback * reference);
        };
        if (periodicCells)
        {
            // Integrate each polynomial knot interval with Gauss quadrature.
            // nphi records the actual number of angular integration curves.
            for (unsigned cell = 0; cell < periodicCells; ++cell)
                for (auto [u, weight] : integrationRule(nphi / periodicCells))
                    addLine(2 * M_PI * (cell + u) / periodicCells,
                            2 * M_PI * weight / periodicCells);
        }
        else
            for (unsigned j = 0; j < nphi; ++j)
                addLine(2 * M_PI * j / nphi, 2 * M_PI / nphi);
        evaluate(reference, 0, 0);
    }
    static std::vector<std::pair<double, double>> integrationRule(unsigned order)
    {
        if (order <= 4)
            return gaussRule(order);
        if (order != 6 && order != 8)
            throw std::invalid_argument("Research quadrature 2,3,4,6,8");
        std::vector<double> roots, weights;
        if (order == 6)
        {
            roots = {.2386191860831969, .6612093864662645, .9324695142031521};
            weights = {.4679139345726910, .3607615730481386, .1713244923791704};
        }
        else
        {
            roots = {.1834346424956498, .5255324099163290, .7966664774136267, .9602898564975363};
            weights = {.3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763};
        }
        std::vector<std::pair<double, double>> rule;
        for (unsigned i = 0; i < roots.size(); ++i)
        {
            rule.emplace_back((1 - roots[i]) / 2, weights[i] / 2);
            rule.emplace_back((1 + roots[i]) / 2, weights[i] / 2);
        }
        std::sort(rule.begin(), rule.end());
        return rule;
    }
    unsigned bulkDofs() const
    {
        return 6 * axialNodes * harmonics;
    }
    unsigned dofs() const
    {
        return bulkDofs() + 6 * harmonics * collarBubbles;
    }
    unsigned index(unsigned i, unsigned f, unsigned c) const
    {
        return 6 * (i * harmonics + f) + c;
    }
    double scale(unsigned c) const
    {
        return c < 3 ? 1 / R : 1.;
    }
    Eigen::Vector3d axialShape(double u) const
    {
        // The third entry is unused for PLS. Adjacent elements share endpoints.
        return Eigen::Vector3d(1 - u, u, 0);
    }
    std::pair<double, double> angular(unsigned f, double phi) const
    {
        if (openCubicCells)
            return openCubicBSpline(f, openCubicCells, phi / M_PI + .5, M_PI * R);
        if (openLegendreDegree)
            return openLegendre(f, 2 * phi / M_PI, M_PI * R);
        if (periodicSplineCells)
        {
            // Cardinal B-splines on the material circle; support is degree+1
            // knot intervals. angular() returns the physical Y derivative.
            const double cells = periodicSplineCells;
            double x = phi * cells / (2 * M_PI) - f - .5 * (periodicSplineDegree + 1);
            x -= cells * std::floor(x / cells + .5);
            const double a = std::abs(x), scale = cells / (2 * M_PI * R);
            if (periodicSplineDegree == 5)
            {
                if (a >= 3)
                    return {0, 0};
                // Centered cardinal quintic. Even value and odd derivative;
                // the truncated powers stay inside [0,3] for stable evaluation.
                const double b = 3 - a, c = std::max(0., 2 - a), d = std::max(0., 1 - a);
                const double value = (std::pow(b, 5) - 6 * std::pow(c, 5) + 15 * std::pow(d, 5)) / 120;
                const double derivative = (-std::pow(b, 4) + 6 * std::pow(c, 4) - 15 * std::pow(d, 4)) / 24;
                return {value, derivative * (x < 0 ? -1. : 1.) * scale};
            }
            if (periodicSplineDegree == 3)
            {
                const double sign = x < 0 ? -1. : 1.;
                if (a < 1)
                    return {(4 - 6 * a * a + 3 * a * a * a) / 6,
                            (-2 * a + 1.5 * a * a) * sign * scale};
                if (a < 2)
                    return {std::pow(2 - a, 3) / 6, -.5 * (2 - a) * (2 - a) * sign * scale};
                return {0, 0};
            }
            if (a < .5)
                return {.75 - x * x, -2 * x * scale};
            if (a < 1.5)
                return {.5 * (1.5 - a) * (1.5 - a),
                        -(1.5 - a) * (x < 0 ? -1. : 1.) * scale};
            return {0, 0};
        }
        if (!f)
            return {1, 0};
        if (quadraticTransverse)
        {
            // Orthonormal Legendre basis on the open material width:
            // t=2*y/W-1=2*phi/pi, with W=pi*R. The returned derivative
            // is with respect to physical y, as required by MC transport.
            const double t = 2 * phi / M_PI;
            const double dt = 2 / (M_PI * R);
            if (f == 1)
                return {std::sqrt(3.) * t, std::sqrt(3.) * dt};
            if (f == 2)
                return {.5 * std::sqrt(5.) * (3 * t * t - 1), 3 * std::sqrt(5.) * t * dt};
            throw std::invalid_argument("Quadratic transverse basis has exactly three functions");
        }
        double k = (f + 1) / 2;
        return f % 2 ? std::pair<double, double>{cos(k * phi), -k * sin(k * phi) / R}
                     : std::pair<double, double>{sin(k * phi), k * cos(k * phi) / R};
    }
    Transform root(double phi) const
    {
        Transform g;
        if (flat)
        {
            g.r = Vec3d(0, R * phi, 0);
            return g;
        }
        Vec3d er(cos(phi), sin(phi), 0), ep(-sin(phi), cos(phi), 0);
        g.r = R * er;
        g.R.col(0) = Vec3d::UnitZ();
        g.R.col(1) = ep;
        g.R.col(2) = -er;
        return g;
    }
    Vec6d rootSeed() const
    {
        Vec6d s = Vec6d::Zero();
        s[4] = 1;
        if (!flat)
            s[0] = 1 / R;
        return s;
    }
    Transform target(double phi, double delta) const
    {
        double t = end / R;
        Vec3d er(cos(phi), sin(phi), 0), ep(-sin(phi), cos(phi), 0), ez = Vec3d::UnitZ();
        Transform g;
        g.R.col(0) = -sin(t) * er + cos(t) * ez;
        g.R.col(1) = ep;
        g.R.col(2) = -cos(t) * er - sin(t) * ez;
        g.r = R * (cos(t) * er + sin(t) * ez - delta * ez);
        return g;
    }
    Vec6d capSeed() const
    {
        Vec6d v = Vec6d::Zero();
        v[0] = cos(end / R) / R;
        v[2] = -sin(end / R) / R;
        v[4] = cos(end / R);
        return v;
    }
    Line makeLine(double phi, double phiWeight, const std::vector<double>& extraS = {}) const
    {
        Line line;
        line.phi = phi;
        line.phiWeight = phiWeight;
        line.m = std::make_unique<Model>(1, 1, 1, L, R, rootSeed(), H, false, root(phi), true,
                                         std::vector<Transform>{}, 2, false);
        auto& m = *line.m;
        m.edges.clear();
        m.points.clear();
        m.poses.assign(1, root(phi));
        m.transverse.assign(1, rootSeed());
        m.quadratureOrder = 1;
        m.ny = 1;
        m.periodic = false;
        m.state.resize(0);
        auto slot = [&](unsigned cell, const Eigen::Vector3d& N)
        {
            std::vector<Term> terms;
            terms.reserve((axialDegree + 1) * harmonics);
            for (unsigned a = 0; a <= axialDegree; ++a)
                for (unsigned f = 0; f < harmonics; ++f)
                {
                    auto [v, d] = angular(f, phi);
                    terms.push_back({(axialDegree * cell + a) * harmonics + f, N[a] * v, N[a] * d});
                }
            line.samples.push_back(std::move(terms));
            return unsigned(line.samples.size() - 1);
        };
        const auto rule = integrationRule(gauss);
        unsigned parent = 0;
        line.displayNodes.push_back(0);
        line.displayS.push_back(0);
        const double seedS = end * 17. / 24.;
        for (unsigned cell = 0; cell < cells; ++cell)
        {
            std::vector<double> stops{1};
            for (auto [u, w] : rule)
                stops.push_back(u);
            for (double sampleS : extraS)
            {
                double u = sampleS * cells / L - cell;
                if (u > 1e-13 && u < 1 - 1e-13)
                    stops.push_back(u);
            }
            for (unsigned k = 1; k < substeps; ++k)
                stops.push_back(double(k) / substeps);
            const double loadU = seedS * cells / L - cell;
            if (!flat && loadU > 1e-12 && loadU < 1 - 1e-12)
                stops.push_back(loadU);
            std::sort(stops.begin(), stops.end());
            stops.erase(std::unique(stops.begin(), stops.end(),
                                    [](double a, double b) { return std::abs(a - b) < 1e-13; }),
                        stops.end());
            double last = 0;
            for (double u : stops)
            {
                double du = u - last;
                const double ca = .5 - std::sqrt(3.) / 6, cb = .5 + std::sqrt(3.) / 6;
                const double a = (3 - 2 * std::sqrt(3.)) / 12, b = (3 + 2 * std::sqrt(3.)) / 12;
                Eigen::Vector3d n1 = axialShape(last + du * ca), n2 = axialShape(last + du * cb);
                for (unsigned stage = 0; stage < 2; ++stage)
                {
                    unsigned k = slot(cell, 2 * (stage ? (a * n1 + b * n2) : (b * n1 + a * n2)));
                    Edge e;
                    e.parent = parent;
                    e.child = m.poses.size();
                    e.h = du * L / (2 * cells);
                    e.output = stage == 1;
                    m.edges.push_back(e);
                    line.edgeSlot.push_back(k);
                    m.poses.emplace_back();
                    m.transverse.emplace_back(Vec6d::Zero());
                    parent = e.child;
                }
                line.displayNodes.push_back(parent);
                line.displayS.push_back((cell + u) * L / cells);
                if (!flat && std::abs((cell + u) * L / cells - seedS) < 1e-12)
                    line.loadNode = parent;
                for (auto [ug, wg] : rule)
                    if (std::abs(u - ug) < 1e-14)
                    {
                        unsigned k = slot(cell, axialShape(u));
                        Point p;
                        p.node = parent;
                        p.weight = p.parameterWeight = L / cells * wg * R * phiWeight;
                        p.constitutive = H;
                        p.rest.setZero();
                        m.points.push_back(p);
                        line.pointSlot.push_back(k);
                        break;
                    }
                last = u;
            }
        }
        if (m.points.size() != cells * rule.size())
            throw std::runtime_error("MC physical quadrature count");
        const unsigned slots = line.samples.size();
        m.nx = slots - 1;
        std::vector<Eigen::Triplet<double>> trip;
        for (unsigned k = 0; k < slots; ++k)
            for (const auto& t : line.samples[k])
                for (unsigned c = 0; c < 6; ++c)
                    for (unsigned row = 0; row < 2; ++row)
                        trip.emplace_back(6 * (row * slots + k) + c, 6 * t.index + c,
                                          scale(c) *
                                              (t.value + (row ? .5 : -.5) * R * t.derivative));
        line.pullback.resize(m.dofs(), dofs());
        line.pullback.setFromTriplets(trip.begin(), trip.end());
        line.referenceOffset = Eigen::VectorXd::Zero(m.dofs());
        auto shape = [&](unsigned k)
        {
            Shape s;
            s.index = {k, k, slots + k, slots + k};
            s.n = {.5, 0, .5, 0};
            s.dy = {-1 / R, 0, 1 / R, 0};
            return s;
        };
        for (unsigned k = 0; k < m.edges.size(); ++k)
            m.edges[k].shape = shape(line.edgeSlot[k]);
        for (unsigned k = 0; k < m.points.size(); ++k)
            m.points[k].shape = shape(line.pointSlot[k]);
        if (!flat && !line.loadNode)
            throw std::runtime_error("Seed ring is not in MC reconstruction graph");
        return line;
    }
    Eigen::MatrixXd fieldJac(const Line& l, unsigned slot, bool derivative = false) const
    {
        Eigen::MatrixXd V = Eigen::MatrixXd::Zero(6, dofs());
        for (const auto& t : l.samples[slot])
            for (unsigned c = 0; c < 6; ++c)
                V(c, 6 * t.index + c) = scale(c) * (derivative ? t.derivative : t.value);
        return V;
    }
    void split(const Vec12d& error, const Mat12d& C, double weight)
    {
        static const std::vector<std::vector<unsigned>> group{
            {3, 4, 9, 10}, {5}, {11}, {0, 1, 6, 7}, {2, 8}};
        for (unsigned k = 0; k < 5; ++k)
        {
            Vec12d v = Vec12d::Zero();
            for (auto c : group[k])
                v[c] = error[c];
            energyGroups[k] += .5 * weight * v.dot(C * v);
        }
    }
    // Full internal energy and analytic gradient; optional dead load selects a
    // branch but is zero at the reported final equilibrium. No shear scaling.
    double evaluate(const Eigen::VectorXd& q, double delta, double bias = 0)
    {
        if (bias != 0 && (modes < 3 || phiPoints < 7))
            throw std::invalid_argument("cos3 load resolution");
        if (q.size() != dofs() || !q.allFinite())
            throw std::invalid_argument("Compatible Fourier coefficient count");
        energy = potential = reaction = 0;
        energyGroups.fill(0);
        residual = Eigen::VectorXd::Zero(dofs());
        double norm = 0;
        for (auto& l : lines)
            norm += std::abs(cos(3 * l.phi));
        for (auto& l : lines)
        {
            auto& m = *l.m;
            m.update(l.pullback * q);
            energy += m.energy;
            for (auto& p : m.points)
                split(p.strain - p.rest, p.constitutive, p.weight);
            std::vector<Vec6d> adj(m.poses.size(), Vec6d::Zero()), forces = adj;
            if (!flat)
            {
                const unsigned endpoint = m.poses.size() - 1;
                const auto& g = m.poses[endpoint];
                const auto& w = m.transverse[endpoint];
                auto gp = target(l.phi, delta);
                Vec6d A = se3Log(multiply(inverseTransform(g), gp));
                Mat6d B = adjointSE3(inverseTransform(transportExp(A, 1))),
                      Ji = kgeo::rightJacobian(A).inverse();
                Vec6d gA = Vec6d::Zero(), gw = Vec6d::Zero();
                auto [bc, bcy] = collarFields(q, l.phi);
                for (auto [t, wt] : integrationRule(gauss))
                {
                    auto ck = collarKinematics(t, collar, A, w, capSeed(), bc, bcy);
                    double theta = (L + t * collar) / R;
                    Vec6d first = Vec6d::Zero(), second = Vec6d::Zero();
                    first[1] = -1 / R;
                    first[3] = 1;
                    second[0] = cos(theta) / R;
                    second[2] = -sin(theta) / R;
                    second[4] = cos(theta);
                    Vec12d rest;
                    rest << first, second;
                    auto metric = shellReferenceMetric(Transform{}, first, second);
                    Mat12d C =
                        metric.parameterToMaterial.transpose() * H * metric.parameterToMaterial;
                    double weight = collar * R * l.phiWeight * wt * metric.areaJacobian;
                    Vec12d stress = weight * C * (ck.strain - rest);
                    energy += .5 * (ck.strain - rest).dot(stress);
                    split(ck.strain - rest, C, weight);
                    gA += ck.JA.transpose() * stress;
                    gw += ck.Jw.transpose() * stress;
                    for (unsigned b = 0; b < collarBubbles; ++b)
                    {
                        Vec6d gb = ck.Jb[b].transpose() * stress,
                              gby = ck.Jby[b].transpose() * stress;
                        for (unsigned f = 0; f < harmonics; ++f)
                        {
                            auto [v, dy] = angular(f, l.phi);
                            for (unsigned c = 0; c < 6; ++c)
                                residual[bulkDofs() + 6 * (b * harmonics + f) + c] +=
                                    (c < 3 ? 1 : R) * (v * gb[c] + dy * gby[c]);
                        }
                    }
                }
                adj[endpoint] += gw;
                Vec6d cov = Ji.transpose() * gA;
                forces[endpoint] -= B.transpose() * cov;
                reaction -= (gp.R * cov.tail<3>()).z();
                const double f = bias * cos(3 * l.phi) / norm;
                potential -= f * m.poses[l.loadNode].r.z();
                forces[l.loadNode].tail<3>() -= m.poses[l.loadNode].R.transpose() * Vec3d(0, 0, f);
            }
            Eigen::VectorXd extra = Eigen::VectorXd::Zero(m.dofs());
            m.reverse(adj, extra);
            extra += m.project(forces);
            residual.noalias() += l.pullback.transpose() * (m.residual + extra);
        }
        potential += energy;
        residual /= D;
        if (!std::isfinite(potential) || !residual.allFinite())
            throw std::runtime_error("nonfinite MC energy/gradient");
        return potential / D;
    }
    Eigen::MatrixXd materialGN(const Eigen::VectorXd& q, double delta)
    {
        evaluate(q, delta);
        Eigen::MatrixXd K = Eigen::MatrixXd::Zero(dofs(), dofs());
        auto add = [&](const Eigen::MatrixXd& B, const Mat12d& C, double w)
        {
            Eigen::LLT<Mat12d> ch(C);
            if (ch.info() != Eigen::Success)
                throw std::runtime_error("C6 Cholesky");
            Eigen::MatrixXd J = ch.matrixL().transpose() * B;
            J *= std::sqrt(w / D);
            K.selfadjointView<Eigen::Lower>().rankUpdate(J.transpose());
        };
        for (auto& l : lines)
        {
            auto& m = *l.m;
            Eigen::MatrixXd W = Eigen::MatrixXd::Zero(6, dofs()), P = W;
            unsigned point = 0;
            for (unsigned k = 0; k < m.edges.size(); ++k)
            {
                auto& e = m.edges[k];
                auto V = fieldJac(l, l.edgeSlot[k]), Vy = fieldJac(l, l.edgeSlot[k], true);
                W = (e.A * W + e.h * (e.L * V + e.J * Vy)).eval();
                P = (e.A * P + e.h * e.J * V).eval();
                if (point < m.points.size() && m.points[point].node == e.child)
                {
                    auto& p = m.points[point];
                    Eigen::MatrixXd B(12, dofs());
                    B << fieldJac(l, l.pointSlot[point]), W;
                    add(B, p.constitutive, p.weight);
                    ++point;
                }
            }
            if (!flat)
            {
                const auto& g = m.poses.back();
                Vec6d w = m.transverse.back();
                auto gp = target(l.phi, delta);
                Vec6d A = se3Log(multiply(inverseTransform(g), gp));
                Mat6d B = adjointSE3(inverseTransform(transportExp(A, 1))),
                      Ji = kgeo::rightJacobian(A).inverse();
                Eigen::MatrixXd MA = -Ji * B * P;
                auto [bc, bcy] = collarFields(q, l.phi);
                for (auto [t, wt] : integrationRule(gauss))
                {
                    auto ck = collarKinematics(t, collar, A, w, capSeed(), bc, bcy);
                    Eigen::MatrixXd Bg = ck.JA * MA + ck.Jw * W;
                    for (unsigned b = 0; b < collarBubbles; ++b)
                        Bg.noalias() += ck.Jb[b] * collarFieldJac(l.phi, b) +
                                        ck.Jby[b] * collarFieldJac(l.phi, b, true);
                    double theta = (L + t * collar) / R;
                    Vec6d first = Vec6d::Zero(), second = Vec6d::Zero();
                    first[1] = -1 / R;
                    first[3] = 1;
                    second[0] = cos(theta) / R;
                    second[2] = -sin(theta) / R;
                    second[4] = cos(theta);
                    auto metric = shellReferenceMetric(Transform{}, first, second);
                    Mat12d C =
                        metric.parameterToMaterial.transpose() * H * metric.parameterToMaterial;
                    add(Bg, C, collar * R * l.phiWeight * wt * metric.areaJacobian);
                }
            }
        }
        Eigen::MatrixXd full = K.selfadjointView<Eigen::Lower>();
        return full;
    }
    // Lie-polynomial collar preserves both prescribed endpoint poses exactly.
    // B,C are FREE primary geometry coefficients, not independent xi2 strains.
    // The compatible xi2 follows by differentiating g(s,phi)=g0(phi)Exp Z.
    using Mat126 = Eigen::Matrix<double, 12, 6>;
    struct CollarState
    {
        Vec12d strain;
        Mat126 JA, Jw;
        std::array<Mat126, 2> Jb, Jby;
    };
    static CollarState collarKinematics(double t, double width, const Vec6d& A, const Vec6d& w,
                                        const Vec6d& wp, const std::array<Vec6d, 2>& bc,
                                        const std::array<Vec6d, 2>& bcy)
    {
        Mat6d BA = adjointSE3(inverseTransform(transportExp(A, 1))), JA = kgeo::rightJacobian(A),
              Ji = JA.inverse();
        Vec6d bw = BA * w, Ay = Ji * (wp - bw);
        Mat6d Va = Ji * (-adSE3(bw) * JA - jacobianProductDerivative(A, Ay));
        double f[2] = {t * (1 - t), t * (1 - t) * (2 * t - 1)},
               fp[2] = {1 - 2 * t, -6 * t * t + 6 * t - 1};
        Vec6d Z = t * A, Zt = A, Zy = t * Ay;
        for (unsigned b = 0; b < 2; ++b)
        {
            Z += f[b] * bc[b];
            Zt += fp[b] * bc[b];
            Zy += f[b] * bcy[b];
        }
        Mat6d J = kgeo::rightJacobian(Z), BZ = adjointSE3(inverseTransform(transportExp(Z, 1)));
        Vec6d tw = BZ * w;
        Mat6d Q = jacobianProductDerivative(Z, Zt),
              K = adSE3(tw) * J + jacobianProductDerivative(Z, Zy);
        CollarState ck;
        ck.strain << J * Zt / width, tw + J * Zy;
        ck.JA.topRows<6>() = (t * Q + J) / width;
        ck.JA.bottomRows<6>() = t * K + t * J * Va;
        ck.Jw.setZero();
        ck.Jw.bottomRows<6>() = BZ - t * J * Ji * BA;
        for (unsigned b = 0; b < 2; ++b)
        {
            ck.Jb[b].topRows<6>() = (f[b] * Q + fp[b] * J) / width;
            ck.Jb[b].bottomRows<6>() = f[b] * K;
            ck.Jby[b].setZero();
            ck.Jby[b].bottomRows<6>() = f[b] * J;
        }
        return ck;
    }
    std::pair<std::array<Vec6d, 2>, std::array<Vec6d, 2>> collarFields(const Eigen::VectorXd& q,
                                                                       double phi) const
    {
        std::array<Vec6d, 2> b{Vec6d::Zero(), Vec6d::Zero()}, by = b;
        for (unsigned k = 0; k < collarBubbles; ++k)
            for (unsigned f = 0; f < harmonics; ++f)
            {
                auto [v, dy] = angular(f, phi);
                for (unsigned c = 0; c < 6; ++c)
                {
                    double qv = q[bulkDofs() + 6 * (k * harmonics + f) + c] * (c < 3 ? 1 : R);
                    b[k][c] += v * qv;
                    by[k][c] += dy * qv;
                }
            }
        return {b, by};
    }
    Eigen::MatrixXd collarFieldJac(double phi, unsigned b, bool derivative = false) const
    {
        Eigen::MatrixXd J = Eigen::MatrixXd::Zero(6, dofs());
        for (unsigned f = 0; f < harmonics; ++f)
        {
            auto [v, dy] = angular(f, phi);
            for (unsigned c = 0; c < 6; ++c)
                J(c, bulkDofs() + 6 * (b * harmonics + f) + c) =
                    (c < 3 ? 1 : R) * (derivative ? dy : v);
        }
        return J;
    }
    // Pointwise linearized fields at the actual reference, for a manufactured
    // Kirchhoff patch. This checks both shears independently of total energy.
    std::array<double, 4> linearPatch(const Eigen::VectorXd& v)
    {
        evaluate(reference, 0);
        double U = 0, s1 = 0, s2 = 0, mem = 0;
        for (auto& l : lines)
        {
            auto& m = *l.m;
            Vec6d W = Vec6d::Zero();
            unsigned point = 0;
            for (unsigned k = 0; k < m.edges.size(); ++k)
            {
                auto& e = m.edges[k];
                W = (e.A * W + e.h * (e.L * (fieldJac(l, l.edgeSlot[k]) * v) +
                                      e.J * (fieldJac(l, l.edgeSlot[k], true) * v)))
                        .eval();
                if (point < m.points.size() && m.points[point].node == e.child)
                {
                    auto& p = m.points[point];
                    Vec12d de;
                    de << fieldJac(l, l.pointSlot[point]) * v, W;
                    U += .5 * p.weight * de.dot(p.constitutive * de);
                    s1 = std::max(s1, std::abs(de[5]));
                    s2 = std::max(s2, std::abs(de[11]));
                    mem = std::max(mem, std::sqrt(de[3] * de[3] + de[4] * de[4] + de[9] * de[9] +
                                                  de[10] * de[10]));
                    ++point;
                }
            }
        }
        return {U, s1, s2, mem};
    }
};
} // namespace CosseratShell::shell::mc::research
