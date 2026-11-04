#include <CosseratShell/forcefield/standard/CompatibleShellForceField.h>
#include <CosseratShell/utils/strain/CompatibleShellKernel.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/core/behavior/BaseLocalForceFieldMatrix.h>
namespace CosseratShell
{
using namespace shell::mc::research;
using Vector = Eigen::VectorXd;
namespace
{
Vector flatten(const CompatibleShellTypes::VecDeriv& x)
{
    Vector v(6 * x.size());
    for (unsigned i = 0; i < x.size(); ++i)
        for (unsigned c = 0; c < 6; ++c)
            v[6 * i + c] = x[i][c];
    return v;
}
template <class Data> void accumulate(Data& out, const Vector& v, double s = 1)
{
    auto& x = *out.beginEdit();
    x.resize(v.size() / 6);
    for (unsigned i = 0; i < x.size(); ++i)
        for (unsigned c = 0; c < 6; ++c)
            x[i][c] += s * v[6 * i + c];
    out.endEdit();
}
CompatibleShellTypes::VecDeriv pack(const Vector& v)
{
    CompatibleShellTypes::VecDeriv out(v.size() / 6);
    for (unsigned i = 0; i < out.size(); ++i)
        for (unsigned c = 0; c < 6; ++c)
            out[i][c] = v[6 * i + c];
    return out;
}
template <class Add> void blocks(Add&& add, const Eigen::MatrixXd& A, double s, unsigned offset)
{
    for (int i = 0; i < A.rows(); i += 6)
        for (int j = 0; j < A.cols(); j += 6)
        {
            sofa::type::Mat6x6d b;
            for (unsigned r = 0; r < 6; ++r)
                for (unsigned c = 0; c < 6; ++c)
                    b[r][c] = s * A(i + r, j + c);
            add(offset + i, offset + j, b);
        }
}
} // namespace
CompatibleShellForceField::CompatibleShellForceField()
    : d_initialize(initData(&d_initialize, false, "initializeState",
                            "Initialize the primary MechanicalObject from the stress-free "
                            "reference during init/reinit")),
      d_stations(initData(&d_stations, "stations", "Axial transport sample coordinates")),
      d_reference(initData(&d_reference, "referenceCoefficients",
                           "Stress-free primary strain coefficients")),
      d_referenceModes(initData(&d_referenceModes, "referenceStrainModes",
                                 "Parametric geometry: raw Fourier/Compatible reference strain six-vectors [curvature,translation]; SI units; empty uses referencePrimaryStrain")),
      d_referencePrimary(initData(&d_referencePrimary, CompatibleShellTypes::Coord(0,0,0,1,0,0),
                                   "referencePrimaryStrain", "Parametric constant reference primary strain [angular,linear] in SI units")),
      d_referenceRoot(initData(&d_referenceRoot, CompatibleShellTypes::Coord(0,0,0,0,1,0),
                                "referenceRootStrain", "Parametric root curve g_b(y)=Exp(y*rootStrain), body angular/linear")),
      d_periodic(initData(&d_periodic, false, "periodic", "Parametric closed transverse direction; root must close")),
      d_geometry(initData(&d_geometry, std::string("plate"), "geometry",
                          "Reference presets: plate, half_cylinder, closed_cylinder, fish_fin, hardware_fish, spherical_patch; or parametric strain-defined geometry")),
      d_timeStepTangent(initData(&d_timeStepTangent, std::string("exact"), "timeStepTangent",
                                 "exact Hessian (default) or material Gauss-Newton approximation "
                                 "for linearized time stepping; forces always use full C6 energy")),
      d_transverseBasis(initData(&d_transverseBasis, std::string("fourier"), "transverseBasis",
                                  "fourier (default); open plate options: quadratic, legendre, cubic_bspline")),
      d_nx(initData(&d_nx, 4u, "nx", "Longitudinal strain cells")),
      d_axialDegree(initData(&d_axialDegree, 1u, "axialDegree", "Axial strain degree: 1 continuous PLS")),
      d_modes(initData(&d_modes, 3u, "modes", "Transverse Fourier order")),
      d_panels(initData(&d_panels, 4u, "panels", "Transverse quadrature panels")),
      d_gauss(initData(&d_gauss, 4u, "gauss", "Gauss order")),
      d_sub(initData(&d_sub, 2u, "sub", "Nominal CF4 subdivisions")),
      d_assemblyThreads(initData(&d_assemblyThreads, 1u, "assemblyThreads", "Independent material-line assembly workers; 1 is serial")),
      d_transverseDegree(initData(&d_transverseDegree, 4u, "transverseDegree", "Legendre polynomial degree; degree+1 transverse coefficients")),
      d_transverseCells(initData(&d_transverseCells, 4u, "transverseCells", "Open cubic B-spline knot intervals; cells+3 transverse coefficients")),
      d_transverseGauss(initData(&d_transverseGauss, 0u, "transverseGauss", "Transverse Gauss order for every reference geometry; 0 follows axial gauss")),
      d_L(initData(&d_L, SReal(.2), "length", "Reference material length")),
      d_W(initData(&d_W, SReal(.08), "width", "Reference root width")),
      d_radius(initData(&d_radius, SReal(.05), "radius", "Cylinder radius")),
      d_h(initData(&d_h, SReal(.002), "thickness", "Reference thickness")),
      d_E(initData(&d_E, SReal(1e6), "youngModulus", "Young modulus")),
      d_nu(initData(&d_nu, SReal(.3), "poissonRatio", "Poisson ratio")),
      d_tip(initData(&d_tip, SReal(.18), "tipWidth", "Fish tip span")),
      d_shortening(
          initData(&d_shortening, SReal(.45), "centerShortening", "Gaussian center fraction")),
      d_sigma(initData(&d_sigma, SReal(.034), "notchSigma", "Gaussian notch width")),
      d_cut(initData(&d_cut, SReal(.001), "clampCut", "Exposed-root cut")),
      d_energy(initData(&d_energy, SReal(0), "elasticEnergy", "Full six-parameter elastic energy")),
      d_shearCorrection(initData(&d_shearCorrection, SReal(5. / 6.), "shearCorrection",
                                 "Positive k_s: transverse-shear stiffness is 2*k_s*G*h")),
      d_drillingCorrection(initData(&d_drillingCorrection, SReal(.7), "drillingCorrection",
                                    "Positive k_d: normal-director curvature stiffness is k_d*D*(1-nu); not drilling inertia"))
{
}
CompatibleShellForceField::~CompatibleShellForceField() = default;
void CompatibleShellForceField::init()
{
    Inherit::init();
    reinit();
}
void CompatibleShellForceField::reinit()
{
    kernel.reset();
    if (!mstate)
        return;
    try
    {
        if (d_timeStepTangent.getValue() != "exact" && d_timeStepTangent.getValue() != "material")
            throw std::invalid_argument("timeStepTangent must be exact or material");
        CompatibleDynamicsConfig c;
        c.geometry = d_geometry.getValue();
        c.periodic = d_periodic.getValue();
        for (unsigned i = 0; i < 6; ++i)
        {
            c.referencePrimary[i] = d_referencePrimary.getValue()[i];
            c.referenceRoot[i] = d_referenceRoot.getValue()[i];
        }
        c.referenceModes = flatten(d_referenceModes.getValue());
        c.transverseBasis = d_transverseBasis.getValue();
        c.transverseDegree = d_transverseDegree.getValue();
        c.transverseCells = d_transverseCells.getValue();
        c.transverseGauss = d_transverseGauss.getValue();
        c.nx = d_nx.getValue();
        c.axialDegree = d_axialDegree.getValue();
        c.modes = d_modes.getValue();
        c.panels = d_panels.getValue();
        c.gauss = d_gauss.getValue();
        c.sub = d_sub.getValue();
        c.assemblyThreads = std::max(1u, d_assemblyThreads.getValue());
        c.L = d_L.getValue();
        c.W = d_W.getValue();
        c.radius = d_radius.getValue();
        c.h = d_h.getValue();
        c.E = d_E.getValue();
        c.nu = d_nu.getValue();
        c.shearCorrection = d_shearCorrection.getValue();
        c.drillingCorrection = d_drillingCorrection.getValue();
        c.tip = d_tip.getValue();
        c.shortening = d_shortening.getValue();
        c.sigma = d_sigma.getValue();
        c.cut = d_cut.getValue();
        kernel = std::make_unique<CompatibleShellKernel>(c);
        d_reference.setValue(pack(kernel->reference));
        sofa::type::vector<SReal> stations;
        kernel->visit([&](auto& m) { stations.assign(m.stations.begin(), m.stations.end()); });
        d_stations.setValue(stations);
        if (d_initialize.getValue())
        {
            mstate->resize(kernel->dofs() / 6);
            mstate->write(sofa::core::vec_id::write_access::position)
                ->setValue(pack(kernel->reference));
            mstate->write(sofa::core::vec_id::write_access::restPosition)
                ->setValue(pack(kernel->reference));
            mstate->write(sofa::core::vec_id::write_access::velocity)
                ->setValue(pack(Vector::Zero(kernel->dofs())));
        }
        if (mstate->getSize() * 6 != kernel->dofs())
            throw std::invalid_argument(
                "Compatible MechanicalObject size must equal primary coefficient count");
        current();
        d_componentState.setValue(sofa::core::objectmodel::ComponentState::Valid);
    }
    catch (const std::exception& e)
    {
        kernel.reset();
        d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
        msg_error() << e.what();
    }
}
CompatibleShellKernel& CompatibleShellForceField::current()
{
    auto& k = model();
    k.update(flatten(mstate->read(sofa::core::vec_id::read_access::position)->getValue()));
    return k;
}
CompatibleShellKernel& CompatibleShellForceField::model()
{
    if (!kernel)
        throw std::runtime_error("Compatible Fourier shell is not initialized");
    return *kernel;
}
void CompatibleShellForceField::addForce(const sofa::core::MechanicalParams*, DataVecDeriv& f,
                                        const DataVecCoord& x, const DataVecDeriv&)
{
    if (!kernel)
        return;
    kernel->update(flatten(x.getValue()));
    accumulate(f, kernel->residual, -1);
    d_energy.setValue(kernel->energy);
}
void CompatibleShellForceField::addDForce(const sofa::core::MechanicalParams* p, DataVecDeriv& df,
                                         const DataVecDeriv& dx)
{
    if (kernel)
    {
        auto& k = current();
        const Vector direction = flatten(dx.getValue());
        // Matrix-based implicit Euler requests K*dx for its right-hand side
        // before assembling the same material tangent. Build it once and
        // reuse the state-keyed cache in buildStiffnessMatrix. Exact Hessian
        // callers retain their matrix-free directional path.
        const Vector action = d_timeStepTangent.getValue() == "material"
            ? Vector(k.elasticTangent(false) * direction)
            : k.tangentAction(direction, true);
        accumulate(df, action,
                   -p->kFactorIncludingRayleighDamping(rayleighStiffness.getValue()));
    }
}
void CompatibleShellForceField::addKToMatrix(sofa::linearalgebra::BaseMatrix* K, SReal s,
                                            unsigned& offset)
{
    if (kernel)
        blocks([K](auto i, auto j, const auto& b) { K->add(i, j, b); },
               current().elasticTangent(d_timeStepTangent.getValue() == "exact"), -s, offset);
}
void CompatibleShellForceField::buildStiffnessMatrix(sofa::core::behavior::StiffnessMatrix* K)
{
    if (!kernel || !K)
        return;
    auto d = K->getForceDerivativeIn(mstate).withRespectToPositionsIn(mstate);
    blocks([&](auto i, auto j, const auto& b) { d(i, j) += b; },
           current().elasticTangent(d_timeStepTangent.getValue() == "exact"), -1, 0);
}
SReal CompatibleShellForceField::getPotentialEnergy(const sofa::core::MechanicalParams*,
                                                   const DataVecCoord& x) const
{
    if (!kernel)
        return 0;
    kernel->update(flatten(x.getValue()));
    return kernel->energy;
}
void registerCompatibleShell(sofa::core::ObjectFactory* f)
{
    f->registerObjects(sofa::core::ObjectRegistrationData(
                           "Compatible Fourier primary-strain MC shell with complete elastic tangent.")
                           .add<CompatibleShellForceField>());

}
} // namespace CosseratShell
