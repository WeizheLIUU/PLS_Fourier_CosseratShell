#pragma once
#include <CosseratShell/mapping/CompatibleShellMapping.h>
namespace CosseratShell
{
class SOFA_COSSERATSHELL_API CompatibleShellFluidForceField final
    : public sofa::core::behavior::ForceField<CompatibleFrameTypes>
{
  public:
    SOFA_CLASS(CompatibleShellFluidForceField,
               SOFA_TEMPLATE(sofa::core::behavior::ForceField, CompatibleFrameTypes));
    using Inherit = sofa::core::behavior::ForceField<CompatibleFrameTypes>;
    CompatibleShellFluidForceField();
    void init() override;
    void addForce(const sofa::core::MechanicalParams*, DataVecDeriv&, const DataVecCoord&,
                  const DataVecDeriv&) override;
    void addDForce(const sofa::core::MechanicalParams*, DataVecDeriv&,
                   const DataVecDeriv&) override;
    void addKToMatrix(sofa::linearalgebra::BaseMatrix*, SReal, unsigned&) override {}
    void buildStiffnessMatrix(sofa::core::behavior::StiffnessMatrix*) override {}
    void addBToMatrix(sofa::linearalgebra::BaseMatrix*, SReal, unsigned&) override;
    void buildDampingMatrix(sofa::core::behavior::DampingMatrix*) override;
    SReal getPotentialEnergy(const sofa::core::MechanicalParams*,
                             const DataVecCoord&) const override
    {
        return 0;
    }
    sofa::SingleLink<CompatibleShellFluidForceField, CompatibleShellMapping,
                     sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
        l_mapping;
    sofa::Data<SReal> d_density, d_normal, d_tangent;
    sofa::Data<sofa::type::Vec3d> d_flow;
    sofa::Data<CompatibleFrameTypes::VecDeriv> d_forces, d_normalForces, d_tangentForces;
    sofa::Data<CompatibleFrameTypes::VecCoord> d_forceFrames;

  private:
    std::vector<shell::Mat3d> damping;
};
void registerCompatibleShellFluidForceField(sofa::core::ObjectFactory*);
} // namespace CosseratShell
