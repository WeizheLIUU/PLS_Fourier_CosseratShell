#include <CosseratShell/forcefield/standard/CompatibleShellFluidForceField.h>
#include <sofa/core/behavior/BaseLocalForceFieldMatrix.h>
#include <sofa/core/ObjectFactory.h>
namespace CosseratShell
{
using namespace shell;
namespace
{
Vec6d vec(const CompatibleFrameTypes::Deriv& v)
{
    Vec6d z;
    for (int k = 0; k < 6; ++k)
        z[k] = v[k];
    return z;
}
} // namespace
CompatibleShellFluidForceField::CompatibleShellFluidForceField()
    : l_mapping(
          initLink("mapping", "Compatible quadrature mapping for physical area weights and directors")),
      d_density(initData(&d_density, SReal(998.2), "fluidDensity", "Fluid mass density")),
      d_normal(initData(&d_normal, SReal(1.28), "normalDrag", "Quadratic normal drag coefficient")),
      d_tangent(initData(&d_tangent, SReal(.01), "tangentialDrag",
                         "Quadratic tangential drag coefficient")),
      d_flow(initData(&d_flow, sofa::type::Vec3d(0, 0, 0), "flowVelocity", "World fluid velocity")),
      d_forces(initData(&d_forces, "fluidForces", "Last quadrature force, in world coordinates")),
      d_normalForces(initData(&d_normalForces, "normalForces", "Normal part of fluidForces")),
      d_tangentForces(initData(&d_tangentForces, "tangentForces", "Tangential part of fluidForces")),
      d_forceFrames(initData(&d_forceFrames, "forceFrames", "World frames at last force evaluation"))
{
}
void CompatibleShellFluidForceField::init()
{
    Inherit::init();
    if (!l_mapping.get() || !l_mapping.get()->d_quadrature.getValue() ||
        l_mapping.get()->getTo()[0] != mstate)
    {
        d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
        msg_error() << "Fluid requires same-node Compatible quadrature mapping";
        return;
    }
    d_componentState.setValue(sofa::core::objectmodel::ComponentState::Valid);
}
void CompatibleShellFluidForceField::addForce(const sofa::core::MechanicalParams*, DataVecDeriv& out,
                                      const DataVecCoord& positions, const DataVecDeriv& in)
{
    auto* map = l_mapping.get();
    map->ensureCurrent();
    const auto& flow = d_flow.getValue();
    const Vec3d u(flow[0], flow[1], flow[2]);
    auto& f = *out.beginEdit();
    f.resize(map->samples().size());
    damping.resize(f.size());
    CompatibleFrameTypes::VecDeriv result(f.size()), normal(f.size()), tangent(f.size());
    for (unsigned i = 0; i < f.size(); ++i)
    {
        const auto& s = map->samples()[i];
        const Vec3d n = map->baseRotation() * s.pose.R.col(2);
        const Vec3d v = vec(in.getValue()[i]).head<3>() - u;
        double vn = v.dot(n);
        const Vec3d vt = v - vn * n;
        double speed = vt.norm();
        const double a = .5 * d_density.getValue() * s.weight;
        const Vec3d force =
            -a * (d_normal.getValue() * std::abs(vn) * vn * n + d_tangent.getValue() * speed * vt);
        const Mat3d P = Mat3d::Identity() - n * n.transpose();
        damping[i] = a * (2 * d_normal.getValue() * std::abs(vn) * n * n.transpose() +
                          d_tangent.getValue() * speed * P);
        if (speed > 0)
            damping[i] += a * d_tangent.getValue() * (vt * vt.transpose() / speed);
        for (int c = 0; c < 3; ++c)
        {
            f[i][c] += force[c];
            result[i][c] = force[c];
            normal[i][c] = -a * d_normal.getValue() * std::abs(vn) * vn * n[c];
            tangent[i][c] = -a * d_tangent.getValue() * speed * vt[c];
        }
    }
    out.endEdit();
    d_forces.setValue(result);
    d_normalForces.setValue(normal);
    d_tangentForces.setValue(tangent);
    d_forceFrames.setValue(positions.getValue());
}
void CompatibleShellFluidForceField::addDForce(const sofa::core::MechanicalParams* p, DataVecDeriv& out,
                                       const DataVecDeriv& in)
{
    auto& f = *out.beginEdit();
    for (unsigned i = 0; i < damping.size(); ++i)
    {
        const Vec3d z = -p->bFactor() * damping[i] * vec(in.getValue()[i]).head<3>();
        for (int c = 0; c < 3; ++c)
            f[i][c] += z[c];
    }
    out.endEdit();
}
void CompatibleShellFluidForceField::addBToMatrix(sofa::linearalgebra::BaseMatrix* B, SReal factor,
                                          unsigned& offset)
{
    for (unsigned i = 0; i < damping.size(); ++i)
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                B->add(offset + 6 * i + r, offset + 6 * i + c, -factor * damping[i](r, c));
}
void CompatibleShellFluidForceField::buildDampingMatrix(sofa::core::behavior::DampingMatrix* B)
{
    auto d = B->getForceDerivativeIn(mstate).withRespectToVelocityIn(mstate);
    for (unsigned i = 0; i < damping.size(); ++i)
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                d(6 * i + r, 6 * i + c) += -damping[i](r, c);
}
void registerCompatibleShellFluidForceField(sofa::core::ObjectFactory* factory)
{
    factory->registerObjects(sofa::core::ObjectRegistrationData(
        "Quadratic normal/tangential fluid drag on actual shell quadrature points.")
        .add<CompatibleShellFluidForceField>());
}
} // namespace CosseratShell
