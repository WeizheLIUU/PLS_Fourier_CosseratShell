#include <CosseratShell/mapping/CompatibleShellMapping.h>
#include <sofa/core/DataEngine.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/defaulttype/RigidMass.h>

namespace CosseratShell
{
// Geometry/material adapter only. SOFA DiagonalMass owns all mass callbacks.
// Reference quadrature weights preserve total material mass on every chart.
class SOFA_COSSERATSHELL_API CompatibleShellMassProperties final : public sofa::core::DataEngine
{
  public:
    SOFA_CLASS(CompatibleShellMassProperties, sofa::core::DataEngine);
    using Mass = sofa::defaulttype::RigidMass<3, SReal>;
    sofa::SingleLink<CompatibleShellMassProperties, CompatibleShellMapping,
                     sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
        l_mapping;
    sofa::Data<SReal> d_density, d_totalMass, d_referenceArea;
    sofa::Data<sofa::type::vector<Mass>> d_vertexMass;

    CompatibleShellMassProperties()
        : l_mapping(initLink("mapping", "Shell quadrature frames supplying material area weights")),
          d_density(initData(&d_density, SReal(1000), "density", "Physical mass density in kg/m^3")),
          d_totalMass(initData(&d_totalMass, SReal(0), "totalMass", "Sum of physical point masses")),
          d_referenceArea(initData(&d_referenceArea, SReal(0), "referenceArea", "Reference material area")),
          d_vertexMass(initData(&d_vertexMass, "vertexMass", "Rigid3 lumped masses for native DiagonalMass"))
    {
        addInput(&d_density);
        addOutput(&d_totalMass);
        addOutput(&d_referenceArea);
        addOutput(&d_vertexMass);
    }

    void init() override
    {
        if (!l_mapping.get() || !l_mapping.get()->l_shell.get() ||
            !l_mapping.get()->d_quadrature.getValue())
        {
            d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
            msg_error() << "Requires the shell's quadrature frame mapping";
            return;
        }
        addInput(&l_mapping.get()->l_shell.get()->d_h);
        setDirtyValue();
        update();
    }

    void reinit() override
    {
        setDirtyValue();
        update();
    }

    void doUpdate() override
    {
        auto* mapping = l_mapping.get();
        if (!mapping || !mapping->l_shell.get())
            return;
        const double rho = d_density.getValue(), h = mapping->l_shell.get()->d_h.getValue();
        if (!(std::isfinite(rho) && std::isfinite(h) && rho > 0 && h > 0) ||
            mapping->samples().empty())
        {
            d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
            msg_error() << "Requires positive density/thickness and initialized quadrature frames";
            return;
        }
        sofa::type::vector<Mass> masses;
        masses.reserve(mapping->samples().size());
        double area = 0;
        for (const auto& sample : mapping->samples())
        {
            if (!(std::isfinite(sample.weight) && sample.weight > 0))
            {
                d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
                msg_error() << "Invalid reference area weight";
                return;
            }
            Mass m;
            m.volume = sample.weight * h;
            m.mass = rho * m.volume;
            m.inertiaMatrix.clear();
            // Same isotropic h^2/12 director inertia as the former drilling=1
            // model; no arbitrary default unit inertia from UniformMass.
            for (unsigned c = 0; c < 3; ++c)
                m.inertiaMatrix(c, c) = h * h / 12;
            m.recalc();
            masses.push_back(m);
            area += sample.weight;
        }
        d_vertexMass.setValue(masses);
        d_referenceArea.setValue(area);
        d_totalMass.setValue(rho * h * area);
        d_componentState.setValue(sofa::core::objectmodel::ComponentState::Valid);
    }
};

void registerCompatibleShellMassProperties(sofa::core::ObjectFactory* factory)
{
    factory->registerObjects(sofa::core::ObjectRegistrationData(
        "Reference shell area weights and physical inertia data for SOFA native DiagonalMass")
        .add<CompatibleShellMassProperties>());
}
} // namespace CosseratShell
