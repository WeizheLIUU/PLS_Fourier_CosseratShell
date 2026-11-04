#pragma once
#include <CosseratShell/config.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/core/behavior/ForceField.h>
#include <sofa/defaulttype/VecTypes.h>
#include <memory>
#include <Eigen/Core>
namespace CosseratShell::shell::mc::research
{
class CompatibleShellKernel;
}
namespace CosseratShell
{
using CompatibleShellTypes = sofa::defaulttype::Vec6Types;
class SOFA_COSSERATSHELL_API CompatibleShellForceField final
    : public sofa::core::behavior::ForceField<CompatibleShellTypes>
{
  public:
    SOFA_CLASS(CompatibleShellForceField,
               SOFA_TEMPLATE(sofa::core::behavior::ForceField, CompatibleShellTypes));
    using Inherit = sofa::core::behavior::ForceField<CompatibleShellTypes>;
    CompatibleShellForceField();
    ~CompatibleShellForceField() override;
    void init() override;
    void reinit() override;
    void addForce(const sofa::core::MechanicalParams*, DataVecDeriv&, const DataVecCoord&,
                  const DataVecDeriv&) override;
    void addDForce(const sofa::core::MechanicalParams*, DataVecDeriv&,
                   const DataVecDeriv&) override;
    void addKToMatrix(sofa::linearalgebra::BaseMatrix*, SReal, unsigned&) override;
    void buildStiffnessMatrix(sofa::core::behavior::StiffnessMatrix*) override;
    SReal getPotentialEnergy(const sofa::core::MechanicalParams*,
                             const DataVecCoord&) const override;
    shell::mc::research::CompatibleShellKernel& current();
    // Geometry metadata only: mappings must not replace the forcefield's
    // elastic cache with SOFA's trial/free positions.
    shell::mc::research::CompatibleShellKernel& model();
    sofa::Data<bool> d_initialize;
    sofa::Data<sofa::type::vector<SReal>> d_stations;
    sofa::Data<CompatibleShellTypes::VecCoord> d_reference;
    sofa::Data<CompatibleShellTypes::VecCoord> d_referenceModes;
    sofa::Data<CompatibleShellTypes::Coord> d_referencePrimary, d_referenceRoot;
    sofa::Data<bool> d_periodic;
    sofa::Data<std::string> d_geometry, d_timeStepTangent, d_transverseBasis;
    sofa::Data<unsigned> d_nx, d_axialDegree, d_modes, d_panels, d_gauss, d_sub, d_assemblyThreads;
    sofa::Data<unsigned> d_transverseDegree, d_transverseCells, d_transverseGauss;
    sofa::Data<SReal> d_L, d_W, d_radius, d_h, d_E, d_nu, d_tip, d_shortening, d_sigma, d_cut,
        d_energy;
    sofa::Data<SReal> d_shearCorrection, d_drillingCorrection;

  private:
    mutable std::unique_ptr<shell::mc::research::CompatibleShellKernel> kernel;
};
void registerCompatibleShell(sofa::core::ObjectFactory*);
} // namespace CosseratShell
