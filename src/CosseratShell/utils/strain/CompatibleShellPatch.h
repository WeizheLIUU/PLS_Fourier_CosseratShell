#pragma once
#include "CompatibleOpenFourierShell.h"
#include <functional>
#include <tuple>

namespace CosseratShell::shell::mc::research
{
struct CompatibleDynamicsConfig
{
    unsigned nx = 4, modes = 3, panels = 4, gauss = 4, sub = 2, assemblyThreads = 1;
    unsigned axialDegree = 1; // Continuous longitudinal PLS strain.
    unsigned transverseDegree = 4, transverseCells = 4, transverseGauss = 0;
    std::string geometry = "plate", transverseBasis = "fourier";
    double L = .2, W = .08, radius = .05, h = .002, E = 1e6, nu = .3;
    // Positive C6 elastic moduli; defaults reproduce the accepted material.
    double shearCorrection = 5. / 6., drillingCorrection = .7;
    double tip = .18, shortening = .45, sigma = .034, cut = .001;
    bool periodic = false;
    // Physical angular/linear strains, not internally scaled coordinates.
    Vec6d referencePrimary = (Vec6d() << 0, 0, 0, 1, 0, 0).finished();
    Vec6d referenceRoot = (Vec6d() << 0, 0, 0, 0, 1, 0).finished();
    Eigen::VectorXd referenceModes;
};

inline Mat12d patchConstitutiveMatrix(const CompatibleDynamicsConfig& c)
{
    if (!std::isfinite(c.shearCorrection + c.drillingCorrection) ||
        c.shearCorrection <= 0 || c.drillingCorrection <= 0)
        throw std::invalid_argument("Shell shear/drilling elastic coefficients must be positive and finite");
    return material(c.E, c.nu, c.h, c.shearCorrection, c.drillingCorrection);
}

// Geometry supplies data/functions only. C6 constitutive response, MC transport,
// residual, tangent, mass and all SOFA mappings belong to the common patch.
// Root seed must equal (g_b^-1 dg_b/dy)^vee. Offset is an optional known,
// axially constant primary field and its EXACT physical-y derivative.
// General x/y reference variation is represented by physicalCoefficients.
struct ShellReferenceChart
{
    double width = 0;
    bool periodic = false;
    std::function<Transform(double)> root;
    std::function<Vec6d(double)> seed;
    std::function<std::pair<Vec6d, Vec6d>(double)> offset;
    Eigen::MatrixXd physicalCoefficients; // (axial node * harmonic, component)
};

inline ShellReferenceChart makeShellReferenceChart(const CompatibleDynamicsConfig& c)
{
    if (c.axialDegree != 1)
        throw std::invalid_argument("axialDegree must be 1 (continuous PLS)");
    ShellReferenceChart g;
    const bool cylinder = c.geometry == "half_cylinder" || c.geometry == "closed_cylinder";
    const bool sphere = c.geometry == "spherical_patch";
    const bool custom = c.geometry == "parametric";
    if (!cylinder && !sphere && !custom && c.geometry != "plate" &&
        c.geometry != "fish_fin" && c.geometry != "hardware_fish")
        throw std::invalid_argument("Unknown reference geometry");
    g.periodic = c.geometry == "closed_cylinder" || sphere || (custom && c.periodic);
    g.width = cylinder ? c.radius * (g.periodic ? 2 * M_PI : M_PI) :
              (sphere ? 2 * M_PI * c.radius : c.W);
    if ((cylinder || sphere) && (!std::isfinite(c.radius) || c.radius <= 0))
        throw std::invalid_argument("Reference radius must be positive");
    if (sphere && !(c.L > 0 && c.L < .5 * M_PI * c.radius))
        throw std::invalid_argument("Spherical patch must stop before the polar singularity");
    const unsigned harmonics = c.transverseBasis == "quadratic" ? 3 :
        (c.transverseBasis == "legendre" ? c.transverseDegree + 1 :
        (c.transverseBasis == "cubic_bspline" ? c.transverseCells + 3 : 2 * c.modes + 1));
    g.physicalCoefficients = Eigen::MatrixXd::Zero((c.axialDegree * c.nx + 1) * harmonics, 6);
    for (unsigned a = 0; a < c.axialDegree * c.nx + 1; ++a)
        for (unsigned f = 0; f < (c.transverseBasis == "cubic_bspline" ? harmonics : 1u); ++f)
            g.physicalCoefficients(a * harmonics + f, 3) = 1;
    g.root = [](double y) { Transform t; t.r = Vec3d(0, y, 0); return t; };
    g.seed = [](double) { Vec6d v = Vec6d::Zero(); v[4] = 1; return v; };
    g.offset = [](double) { return std::make_pair(Vec6d::Zero().eval(), Vec6d::Zero().eval()); };
    if (cylinder)
    {
        const double width = g.width;
        g.root = [radius = c.radius, width](double y)
        {
            const double t = (y - width / 2) / radius;
            Transform p;
            p.R = Eigen::AngleAxisd(t, Vec3d::UnitX()).toRotationMatrix();
            p.r = Vec3d(0, radius * std::sin(t), radius * (1 - std::cos(t)));
            return p;
        };
        g.seed = [radius = c.radius](double) { Vec6d v = Vec6d::Zero(); v[0] = 1 / radius; v[4] = 1; return v; };
    }
    else if (sphere)
    {
        // Equator-to-polar-ring chart, with both meridional and hoop curvature.
        // This is NOT the archived hemispherical indentation boundary protocol.
        for (unsigned a = 0; a < c.axialDegree * c.nx + 1; ++a)
            g.physicalCoefficients(a * harmonics, 1) = -1 / c.radius;
        g.root = [radius = c.radius](double y)
        {
            const double t = y / radius - M_PI;
            const Vec3d er(std::cos(t), std::sin(t), 0), ep(-std::sin(t), std::cos(t), 0);
            Transform p;
            p.r = radius * er;
            p.R.col(0) = Vec3d::UnitZ(); p.R.col(1) = ep; p.R.col(2) = -er;
            return p;
        };
        g.seed = [radius = c.radius](double) { Vec6d v = Vec6d::Zero(); v[0] = 1 / radius; v[4] = 1; return v; };
    }
    else if (c.geometry == "fish_fin")
    {
        if (!(c.tip > c.W && c.tip < c.W + 2 * c.L && c.shortening >= 0 &&
              c.shortening < 1) || (c.shortening > 0 && c.modes < 2))
            throw std::invalid_argument("Invalid fan reference parameters");
        const double angle = std::asin((c.tip - c.W) / (2 * c.L));
        for (unsigned a = 0; a < c.axialDegree * c.nx + 1; ++a)
        {
            g.physicalCoefficients(a * harmonics, 3) = 1 - c.shortening / 2;
            if (c.shortening > 0)
                g.physicalCoefficients(a * harmonics + 3, 3) = -c.shortening / 2;
        }
        g.root = [angle, width = c.W](double y)
        {
            Transform p; p.r = Vec3d(0, y, 0);
            p.R = Eigen::AngleAxisd(angle * std::sin(M_PI * (y / width - .5)), Vec3d::UnitZ()).toRotationMatrix();
            return p;
        };
        g.seed = [angle, width = c.W](double y)
        {
            const double t = angle * std::sin(M_PI * (y / width - .5));
            Vec6d v = Vec6d::Zero();
            v[2] = angle * M_PI / width * std::cos(M_PI * (y / width - .5));
            v[3] = std::sin(t); v[4] = std::cos(t); return v;
        };
    }
    else if (c.geometry == "hardware_fish")
    {
        if (!std::isfinite(c.tip + c.shortening + c.sigma + c.cut) || c.tip <= c.W ||
            c.shortening < 0 || c.shortening >= 1 || c.sigma <= 0 || c.cut < 0 ||
            c.cut >= c.L * (1 - c.shortening))
            throw std::invalid_argument("Invalid hardware fish reference parameters");
        g.physicalCoefficients.setZero();
        // A single analytic reference evaluator, used only while constructing
        // material curves. No geometry branch or transcendental work per step.
        auto reference = [c](double y)
        {
            const double ratio = c.tip / c.W, tipY = ratio * (y - c.W / 2);
            const double dy = (ratio - 1) * (y - c.W / 2);
            const double exp = std::exp(-std::pow(tipY / c.sigma, 2));
            const double x = c.L * (1 - c.shortening * exp);
            const double xy = 2 * c.L * c.shortening * exp * tipY * ratio / (c.sigma * c.sigma);
            const double t = std::atan2(dy, x), a = std::hypot(x, dy);
            const double ty = (x * (ratio - 1) - dy * xy) / (x * x + dy * dy);
            const double ry = 1 + c.cut * ((ratio - 1) / x - dy * xy / (x * x));
            const double chord = (1 - c.cut / x) * a / c.L;
            const double chordY = ((1 - c.cut / x) * (x * xy + dy * (ratio - 1)) / a +
                                    c.cut * xy * a / (x * x)) / c.L;
            Transform p; p.r = Vec3d(c.cut, y - c.W / 2 + c.cut * dy / x, 0);
            p.R = Eigen::AngleAxisd(t, Vec3d::UnitZ()).toRotationMatrix();
            Vec6d seed = Vec6d::Zero(), primary = seed, primaryY = seed;
            seed[2] = ty; seed[3] = ry * std::sin(t); seed[4] = ry * std::cos(t);
            primary[3] = chord; primaryY[3] = chordY;
            return std::make_tuple(p, seed, primary, primaryY);
        };
        g.root = [reference](double y) { return std::get<0>(reference(y)); };
        g.seed = [reference](double y) { return std::get<1>(reference(y)); };
        g.offset = [reference](double y) { auto r = reference(y); return std::make_pair(std::get<2>(r), std::get<3>(r)); };
    }
    else if (custom)
    {
        if (!c.referencePrimary.allFinite() || !c.referenceRoot.allFinite())
            throw std::invalid_argument("Nonfinite parametric reference strain");
        g.physicalCoefficients.setZero();
        if (c.referenceModes.size())
        {
            if (c.referenceModes.size() != g.physicalCoefficients.size() || !c.referenceModes.allFinite())
                throw std::invalid_argument("Reference modal strains require (axialDegree*nx+1)*(2*modes+1) six-vectors");
            for (int i = 0; i < g.physicalCoefficients.rows(); ++i)
                g.physicalCoefficients.row(i) = c.referenceModes.segment<6>(6 * i).transpose();
        }
        else
            for (unsigned a = 0; a < c.axialDegree * c.nx + 1; ++a)
                g.physicalCoefficients.row(a * harmonics) = c.referencePrimary.transpose();
        g.root = [v = c.referenceRoot](double y) { return transportExp(v, y); };
        g.seed = [v = c.referenceRoot](double) { return v; };
    }
    return g;
}

class CompatibleShellPatch final : public CompatibleOpenFourierShell
{
  public:
    ShellReferenceChart chart;
    unsigned transverseOrder;
    explicit CompatibleShellPatch(const CompatibleDynamicsConfig& c)
        : CompatibleShellPatch(c, makeShellReferenceChart(c)) {}
    CompatibleShellPatch(const CompatibleDynamicsConfig& c, ShellReferenceChart geometry)
        : CompatibleOpenFourierShell(c.nx, c.transverseBasis == "quadratic" ? 1u : c.modes,
              c.panels, c.gauss, c.sub, c.L, geometry.width, c.h, c.E, c.nu, !geometry.periodic,
              c.transverseBasis == "quadratic", c.transverseBasis == "legendre" ? c.transverseDegree : 0,
              c.transverseBasis == "cubic_bspline" ? c.transverseCells : 0, c.transverseGauss, c.axialDegree),
          chart(std::move(geometry)), transverseOrder(c.transverseGauss ? c.transverseGauss : c.gauss)
    {
        H = patchConstitutiveMatrix(c);
        if (chart.periodic)
        {
            R = width / (2 * M_PI);
            basisMap.setIdentity(); orthonormal = false;
            const auto a = chart.root(0), b = chart.root(width);
            if ((a.r - b.r).norm() > 1e-10 || (a.R - b.R).norm() > 1e-10 ||
                (chart.seed(0) - chart.seed(width)).norm() > 1e-10)
                throw std::invalid_argument("Periodic reference root does not close");
        }
        if (chart.physicalCoefficients.rows() != axialNodes * harmonics ||
            chart.physicalCoefficients.cols() != 6 || !chart.physicalCoefficients.allFinite())
            throw std::invalid_argument("Reference coefficient dimensions/finite");
        const auto transform = basisMap.fullPivLu();
        for (unsigned a = 0; a < axialNodes; ++a)
            for (unsigned component = 0; component < 6; ++component)
            {
                const Vector coefficient = transform.solve(
                    chart.physicalCoefficients.block(a * harmonics, component, harmonics, 1)) / scale(component);
                for (unsigned f = 0; f < harmonics; ++f)
                    reference[index(a, f, component)] = coefficient[f];
            }
        lines.clear();
        for (unsigned panel = 0; panel < yPanels; ++panel)
            for (auto [u, weight] : integrationRule(transverseOrder))
                lines.push_back(makeMaterialLine(width * (panel + u) / yPanels, width * weight / yPanels));
        phiPoints = lines.size(); stations = lines.front().displayS;
        evaluate(reference);
        if (std::abs(energy) > 1e-22 || residual.norm() > 1e-10)
            throw std::runtime_error("Common shell reference is not stress-free");
    }
    Line makeMaterialLine(double y, double weight = 0, const std::vector<double>& samples = {}) const
    {
        if (!std::isfinite(y + weight) || y < 0 || y > width || weight < 0)
            throw std::invalid_argument("Shell material line coordinates/weight");
        auto l = CompatibleFourierShell::makeLine((chart.periodic ? 2 * M_PI : M_PI) * (y / width - .5), weight / R, samples);
        transformLineBasis(l);
        l.m->origin = chart.root(y); l.m->seed = chart.seed(y);
        l.m->poses.front() = l.m->origin; l.m->transverse.front() = l.m->seed;
        const auto [value, derivative] = chart.offset(y);
        const unsigned slots = l.samples.size();
        for (unsigned row = 0; row < 2; ++row)
            for (unsigned k = 0; k < slots; ++k)
                l.referenceOffset.segment<6>(6 * (row * slots + k)) =
                    value + (row ? .5 : -.5) * R * derivative;
        l.m->setReference(l.pullback * reference + l.referenceOffset);
        return l;
    }
    void updateLine(Line& line, const Vector& q) const
    {
        line.m->update(line.pullback * q + line.referenceOffset);
    }
    Kinematics point(const Vector& q, double s, double y)
    {
        validate(q);
        auto line = makeMaterialLine(y);
        updateLine(line, q);
        return fromLine(line, stationIndex(s));
    }
};
} // namespace CosseratShell::shell::mc::research
