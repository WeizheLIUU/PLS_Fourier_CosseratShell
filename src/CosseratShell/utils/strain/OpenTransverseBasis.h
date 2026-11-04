#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace CosseratShell::shell::mc::research
{
// Values and derivatives in the physical material coordinate y. These
// functions describe primary strain; they do not interpolate shell poses.
inline std::pair<double, double> openLegendre(unsigned order, double t, double width)
{
    double p0 = 1, d0 = 0;
    if (!order)
        return {p0, d0};
    double p1 = t, d1 = 1;
    for (unsigned k = 2; k <= order; ++k)
    {
        const double p = ((2 * k - 1) * t * p1 - (k - 1) * p0) / k;
        const double d = ((2 * k - 1) * (p1 + t * d1) - (k - 1) * d0) / k;
        p0 = p1;
        d0 = d1;
        p1 = p;
        d1 = d;
    }
    const double normalization = std::sqrt(2. * order + 1);
    return {normalization * p1, normalization * d1 * 2 / width};
}

inline std::pair<double, double> openCubicBSpline(unsigned index, unsigned cells,
                                                double u, double width)
{
    const unsigned count = cells + 3;
    if (!cells || index >= count || u < -1e-13 || u > 1 + 1e-13)
        throw std::invalid_argument("Open cubic B-spline coordinate/index");
    u = std::max(0., std::min(1., u));
    const auto knot = [cells](unsigned i)
    {
        return i <= 3 ? 0. : (i >= cells + 3 ? 1. : double(i - 3) / cells);
    };
    std::vector<double> values(count + 3, 0), previous;
    for (unsigned i = 0; i < values.size(); ++i)
        if ((knot(i) <= u && u < knot(i + 1)) || (u == 1 && i == count - 1))
            values[i] = 1;
    for (unsigned degree = 1; degree <= 3; ++degree)
    {
        previous = values;
        values.assign(previous.size() - 1, 0);
        for (unsigned i = 0; i < values.size(); ++i)
        {
            const double left = knot(i + degree) - knot(i);
            const double right = knot(i + degree + 1) - knot(i + 1);
            if (left > 0)
                values[i] += (u - knot(i)) * previous[i] / left;
            if (right > 0)
                values[i] += (knot(i + degree + 1) - u) * previous[i + 1] / right;
        }
    }
    const double left = knot(index + 3) - knot(index);
    const double right = knot(index + 4) - knot(index + 1);
    const double derivative = (left > 0 ? 3 * previous[index] / left : 0) -
                              (right > 0 ? 3 * previous[index + 1] / right : 0);
    return {values[index], derivative / width};
}
} // namespace CosseratShell::shell::mc::research
