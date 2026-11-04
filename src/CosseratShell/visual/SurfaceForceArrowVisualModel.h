#pragma once
#include <CosseratShell/config.h>
#include <sofa/core/visual/VisualModel.h>
#include <sofa/type/Vec.h>
#include <sofa/type/RGBAColor.h>
#include <sofa/type/vector.h>

namespace CosseratShell
{
// Pure graphics: accepted face forces are supplied by the pressure controller.
class SOFA_COSSERATSHELL_API SurfaceForceArrowVisualModel final : public sofa::core::visual::VisualModel
{
public:
    using Inherit = sofa::core::visual::VisualModel;
    using Vectors = sofa::type::vector<sofa::type::Vec3>;
    using Colors = sofa::type::vector<sofa::type::RGBAColor>;
    SOFA_CLASS(SurfaceForceArrowVisualModel, Inherit);
    SurfaceForceArrowVisualModel();
    sofa::Data<Vectors> d_centers, d_forces;
    sofa::Data<Colors> d_colors;
    sofa::Data<double> d_forceScale, d_minLength, d_maxLength;
protected:
    void doDrawVisual(const sofa::core::visual::VisualParams*) override;
};
}
