#pragma once
#include "CompatibleFourierShell.h"
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <limits>

namespace CosseratShell::shell::mc::research
{
// Open plate primary strain: C0 P1/PLS or Compatible(s) x Fourier(pi*(y/W-1/2)).
// Fourier continuation has period 2W; y=0 and y=W are DISTINCT free edges.
// Reuses only native value/dy carrier, update, reverse and exact pullback.
// No native strip assembly or native surfaceGrid is meaningful on a carrier.
class CompatibleOpenFourierShell : public CompatibleFourierShell
{
  public:
    using Matrix = Eigen::MatrixXd;
    using Vector = Eigen::VectorXd;
    struct Kinematics
    {
        Transform pose;
        Matrix J;
    }; // J world [linear, angular]
    unsigned yPanels;
    double width;
    bool orthonormal;
    Matrix basisMap; // raw Fourier row times basisMap gives coefficient basis
    std::vector<double> stations;
    CompatibleOpenFourierShell(unsigned n = 4, unsigned M = 3, unsigned panels = 4, unsigned g = 4,
                               unsigned sub = 2, double length = .2, double w = .08,
                               double thickness = .002, double young = 1e6, double poisson = .3,
                               bool ortho = true, bool quadratic = false,
                               unsigned legendreDegree = 0, unsigned cubicCells = 0,
                               unsigned transverseGauss = 0, unsigned axialOrder = 1)
        : CompatibleFourierShell(n, M, std::max(2 * M + 1, panels * (transverseGauss ? transverseGauss : g)), .02, 0, g, sub, true,
                                 length, 0, 0, 2, axialOrder),
          yPanels(panels), width(w), orthonormal(ortho)
    {
        if (!panels || !std::isfinite(length + w + thickness + young + poisson) || length <= 0 ||
            w <= 0 || thickness <= 0 || young <= 0 || poisson <= -1 || poisson >= .5)
            throw std::invalid_argument("Open Fourier physical parameters");
        if (quadratic && M != 1)
            throw std::invalid_argument("Quadratic transverse basis requires three coefficients");
        if ((quadratic && (legendreDegree || cubicCells)) || (legendreDegree && cubicCells))
            throw std::invalid_argument("Select one transverse basis");
        if (legendreDegree > 16)
            throw std::invalid_argument("Open Legendre degree must be <=16");
        if (cubicCells && panels % cubicCells)
            throw std::invalid_argument("Cubic B-spline quadrature panels must align with knot intervals");
        quadraticTransverse = quadratic;
        openLegendreDegree = legendreDegree;
        openCubicCells = cubicCells;
        if (legendreDegree)
            harmonics = legendreDegree + 1;
        if (cubicCells)
            harmonics = cubicCells + 3;
        R = width / M_PI;
        L = end = length;
        h = thickness;
        E = young;
        nu = poisson;
        H = material(E, nu, h, 5. / 6., .7);
        D = E * h * h * h / (12 * (1 - nu * nu));
        basisMap = Matrix::Identity(harmonics, harmonics);
        if (orthonormal && !quadraticTransverse && !legendreDegree && !cubicCells)
        {
            // Fixed 64-panel Gauss8 integration of Gram over the physical open interval.
            // This invertible constant map changes conditioning, never function space.
            Matrix G = Matrix::Zero(harmonics, harmonics);
            for (unsigned panel = 0; panel < 64; ++panel)
                for (auto [u, wt] : integrationRule(8))
                {
                    double y = width * (panel + u) / 64;
                    Vector b(harmonics);
                    for (unsigned f = 0; f < harmonics; ++f)
                        b[f] = angular(f, M_PI * (y / width - .5)).first;
                    G.noalias() += (wt / 64) * b * b.transpose();
                }
            Eigen::LLT<Matrix> ch(G);
            if (ch.info() != Eigen::Success)
                throw std::runtime_error("Open Fourier Gram not SPD");
            basisMap = ch.matrixU().solve(Matrix::Identity(harmonics, harmonics));
            if (!basisMap.allFinite() ||
                (basisMap.transpose() * G * basisMap - Matrix::Identity(harmonics, harmonics))
                        .norm() > 1e-7)
                throw std::runtime_error("Open Fourier Gram transformation failed");
        }
        reference = Vector::Zero(dofs());
        Vector constant = Vector::Zero(harmonics);
        if (cubicCells)
            constant.setOnes(); // Partition of unity, including both open edges.
        else
            constant[0] = 1;
        const Vector ref = basisMap.fullPivLu().solve(constant);
        for (unsigned i = 0; i < axialNodes; ++i)
            for (unsigned f = 0; f < harmonics; ++f)
                reference[index(i, f, 3)] = ref[f];
        lines.clear();
        for (unsigned panel = 0; panel < panels; ++panel)
            for (auto [u, wt] : integrationRule(transverseGauss ? transverseGauss : g))
                lines.push_back(makeOpenLine(width * (panel + u) / panels, width * wt / panels));
        phiPoints = lines.size();
        stations = lines.front().displayS;
        evaluate(reference);
        if (energy > 1e-22 || residual.norm() > 1e-10)
            throw std::runtime_error("Open Fourier stressfree gate");
        double area = 0;
        for (auto& line : lines)
        {
            const auto& g0 = line.m->poses.front();
            const auto& g1 = line.m->poses.back();
            double y = R * line.phi + width / 2;
            if ((g0.r - Vec3d(0, y, 0)).norm() > 1e-12 || (g1.r - Vec3d(L, y, 0)).norm() > 1e-10 ||
                (g1.R - Mat3d::Identity()).norm() > 1e-10)
                throw std::runtime_error("Open Fourier reference geometry gate");
            for (auto& p : line.m->points)
            {
                Vec12d expected = Vec12d::Zero();
                expected[3] = expected[10] = 1;
                if ((p.rest - expected).norm() > 1e-9)
                    throw std::runtime_error("Open Fourier reference strain gate");
                area += p.weight;
            }
        }
        if (std::abs(area - L * width) > 1e-11 * L * width)
            throw std::runtime_error("Open Fourier area quadrature gate");
    }
    Line makeOpenLine(double y, double weight = 0) const
    {
        if (!std::isfinite(y + weight) || y < 0 || y > width || weight < 0)
            throw std::invalid_argument("Open Fourier y/weight");
        Line l = CompatibleFourierShell::makeLine(M_PI * (y / width - .5), weight / R);
        l.m->poses[0].r = Vec3d(0, y, 0);
        l.m->origin = l.m->poses[0];
        transformLineBasis(l);
        l.m->setReference(l.pullback * reference);
        return l;
    }
    void transformLineBasis(Line& l) const
    {
        for (auto& sample : l.samples)
        {
            std::vector<Term> transformed;
            transformed.reserve((axialDegree + 1) * harmonics);
            for (unsigned a = 0; a <= axialDegree; ++a)
                for (unsigned f = 0; f < harmonics; ++f)
                {
                    double v = 0, d = 0;
                    for (unsigned raw = 0; raw < harmonics; ++raw)
                    {
                        const auto& t = sample[a * harmonics + raw];
                        v += t.value * basisMap(raw, f);
                        d += t.derivative * basisMap(raw, f);
                    }
                    unsigned node = sample[a * harmonics].index / harmonics;
                    transformed.push_back({node * harmonics + f, v, d});
                }
            sample = std::move(transformed);
        }
        const unsigned slots = l.samples.size();
        std::vector<Eigen::Triplet<double>> trip;
        for (unsigned k = 0; k < slots; ++k)
            for (const auto& t : l.samples[k])
                for (unsigned c = 0; c < 6; ++c)
                    for (unsigned row = 0; row < 2; ++row)
                        trip.emplace_back(6 * (row * slots + k) + c, 6 * t.index + c,
                                          scale(c) *
                                              (t.value + (row ? .5 : -.5) * R * t.derivative));
        l.pullback.setZero();
        l.pullback.setFromTriplets(trip.begin(), trip.end());
    }
    void validate(const Vector& q) const
    {
        if (q.size() != dofs() || !q.allFinite())
            throw std::invalid_argument("Open Fourier q size/finite");
    }
    double evaluate(const Vector& q)
    {
        validate(q);
        energy = potential = 0;
        residual = Vector::Zero(dofs());
        for (auto& l : lines)
        {
            l.m->update(l.pullback * q + l.referenceOffset);
            energy += l.m->energy;
            residual.noalias() += l.pullback.transpose() * l.m->residual;
        }
        potential = energy;
        if (!std::isfinite(energy) || !residual.allFinite())
            throw std::runtime_error("Open Fourier nonfinite energy/gradient");
        return energy;
    }
    Matrix materialGN(const Vector& q)
    {
        evaluate(q);
        Matrix K = Matrix::Zero(dofs(), dofs());
        for (auto& l : lines)
        {
            auto& m = *l.m;
            Matrix W = Matrix::Zero(6, dofs());
            unsigned point = 0;
            for (unsigned k = 0; k < m.edges.size(); ++k)
            {
                auto& e = m.edges[k];
                W = (e.A * W + e.h * (e.L * fieldJac(l, l.edgeSlot[k]) +
                                      e.J * fieldJac(l, l.edgeSlot[k], true)))
                        .eval();
                if (point < m.points.size() && m.points[point].node == e.child)
                {
                    auto& p = m.points[point];
                    Matrix B(12, dofs());
                    B << fieldJac(l, l.pointSlot[point]), W;
                    K.noalias() += p.weight * B.transpose() * p.constitutive * B;
                    ++point;
                }
            }
            if (point != m.points.size())
                throw std::runtime_error("Open Fourier point Jacobian traversal");
        }
        K = .5 * (K + K.transpose()).eval();
        if (!K.allFinite())
            throw std::runtime_error("Open Fourier nonfinite GN");
        return K;
    }
    unsigned stationIndex(double s) const
    {
        if (!std::isfinite(s) || s < 0 || s > L)
            throw std::invalid_argument("Open Fourier s range");
        auto it = std::min_element(stations.begin(), stations.end(), [&](double a, double b)
                                   { return std::abs(a - s) < std::abs(b - s); });
        if (it == stations.end() || std::abs(*it - s) > 1e-12 * std::max(1., L))
            throw std::invalid_argument("Point must be an existing transport graph station");
        return it - stations.begin();
    }
    Kinematics fromLine(Line& l, unsigned station) const
    {
        auto& m = *l.m;
        const unsigned node = l.displayNodes.at(station);
        Matrix P = Matrix::Zero(6, dofs());
        for (unsigned k = 0; k < m.edges.size() && m.edges[k].child <= node; ++k)
        {
            auto& e = m.edges[k];
            P = (e.A * P + e.h * e.J * fieldJac(l, l.edgeSlot[k])).eval();
        }
        Kinematics result;
        result.pose = m.poses.at(node);
        result.J.resize(6, dofs());
        result.J.topRows(3) = result.pose.R * P.bottomRows(3);
        result.J.bottomRows(3) = result.pose.R * P.topRows(3);
        if (!result.J.allFinite() || !result.pose.r.allFinite() || !result.pose.R.allFinite())
            throw std::runtime_error("Open Fourier nonfinite point");
        return result;
    }
    Kinematics point(const Vector& q, double s, double y)
    {
        validate(q);
        unsigned k = stationIndex(s);
        auto l = makeOpenLine(y);
        l.m->update(l.pullback * q);
        return fromLine(l, k);
    }
    // kind: 0 internal only; 1 uniform tip +z total F; 2 uniform tip +x
    // total F; 3 single tip y=W corner +z F. Reference dead loads, no follower load.
    double deadLoad(const Vector& q, unsigned kind, double force)
    {
        if (kind > 3 || !std::isfinite(force))
            throw std::invalid_argument("Open Fourier dead-load selector/force");
        evaluate(q);
        if (!kind)
            return potential;
        auto add = [&](const Kinematics& k, const Vec3d& f, double y)
        {
            potential -= f.dot(k.pose.r - Vec3d(L, y, 0));
            residual.noalias() -= k.J.topRows(3).transpose() * f;
        };
        if (kind == 3)
            add(point(q, L, width), Vec3d(0, 0, force), width);
        else
            for (auto& l : lines)
            {
                auto k = fromLine(l, stations.size() - 1);
                Vec3d f = Vec3d::Zero();
                f[kind == 1 ? 2 : 0] = force * R * l.phiWeight / width;
                add(k, f, R * l.phi + width / 2);
            }
        if (!std::isfinite(potential) || !residual.allFinite())
            throw std::runtime_error("Open Fourier nonfinite full potential");
        return potential;
    }
};
} // namespace CosseratShell::shell::mc::research
