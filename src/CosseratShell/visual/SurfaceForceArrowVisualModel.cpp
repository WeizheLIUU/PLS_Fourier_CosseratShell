#include <CosseratShell/visual/SurfaceForceArrowVisualModel.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/core/visual/VisualParams.h>
#include <sofa/helper/visual/DrawTool.h>
#include <algorithm>
#include <cmath>

namespace CosseratShell
{
SurfaceForceArrowVisualModel::SurfaceForceArrowVisualModel()
    : d_centers(initData(&d_centers, "centers", "Selected current face centers [m]; arrow tips."))
    , d_forces(initData(&d_forces, "forces", "Accepted integrated face forces [N]."))
    , d_colors(initData(&d_colors, "colors", "RGBA colors, one per selected face."))
    , d_forceScale(initData(&d_forceScale, 1.0, "forceScale", "Display length scale [m/N]."))
    , d_minLength(initData(&d_minLength, .009, "minLength", "Minimum visible length [m], graphics only."))
    , d_maxLength(initData(&d_maxLength, .022, "maxLength", "Maximum visible length [m], graphics only."))
{}

void SurfaceForceArrowVisualModel::doDrawVisual(const sofa::core::visual::VisualParams* params)
{
    if (!params || !params->drawTool()) return;
    const auto& centers = d_centers.getValue();
    const auto& forces = d_forces.getValue();
    const auto& colors = d_colors.getValue();
    if (centers.size() != forces.size() || centers.size() != colors.size()) return;
    const double scale = d_forceScale.getValue();
    const double lo = d_minLength.getValue(), hi = d_maxLength.getValue();
    if (!std::isfinite(scale) || !std::isfinite(lo) || !std::isfinite(hi)
        || scale < 0 || lo < 0 || hi < lo) return;
    auto* draw = params->drawTool();
    const auto state = draw->makeStateLifeCycle();
    draw->setLightingEnabled(false);
    for (std::size_t i = 0; i < centers.size(); ++i)
    {
        const double magnitude = forces[i].norm();
        if (!std::isfinite(magnitude) || magnitude <= 1e-9) continue;
        if (!std::isfinite(centers[i][0]) || !std::isfinite(centers[i][1])
            || !std::isfinite(centers[i][2])) continue;
        const double length = std::clamp(scale * magnitude, lo, hi);
        const auto start = centers[i] - forces[i] * (length / magnitude);
        // Tip at the face; the vector from tail to tip keeps the force sign.
        draw->drawArrow(start, centers[i], float(.025 * length),
                        float(.28 * length), float(.10 * length), colors[i], 8);
    }
}

void registerSurfaceForceArrowVisualModel(sofa::core::ObjectFactory* factory)
{
    factory->registerObjects(sofa::core::ObjectRegistrationData(
        "Sparse magnitude-colored surface force arrows, with tips on the loaded faces.")
        .add<SurfaceForceArrowVisualModel>());
}
}
