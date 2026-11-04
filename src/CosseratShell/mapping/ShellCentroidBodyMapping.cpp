#include <CosseratShell/mapping/ShellCentroidBodyMapping.h>
#include <sofa/core/Multi2Mapping.inl>
#include <sofa/core/ObjectFactory.h>

namespace CosseratShell
{
namespace
{
Eigen::Vector3d point(const CompatibleFrameTypes::Coord& p)
{
    return {p.getCenter()[0], p.getCenter()[1], p.getCenter()[2]};
}
Eigen::Matrix3d rotation(const CompatibleFrameTypes::Coord& p)
{
    const auto& q = p.getOrientation();
    return Eigen::Quaterniond(q[3], q[0], q[1], q[2]).normalized().toRotationMatrix();
}
template<class Values> Eigen::VectorXd flat(const Values& values)
{
    Eigen::VectorXd result(6 * values.size());
    for (unsigned i = 0; i < values.size(); ++i)
        for (int k = 0; k < 6; ++k) result[6*i+k] = values[i][k];
    return result;
}
}
ShellCentroidBodyMapping::ShellCentroidBodyMapping()
    : l_shell(initLink("shell", "Same primary-strain forcefield as physical shell quadrature")),
      d_density(initData(&d_density, SReal(1090), "density", "Physical shell density")),
      d_fixedMass(initData(&d_fixedMass, SReal(.3), "fixedMass", "Body plus rigid appendage masses")),
      d_totalMass(initData(&d_totalMass, SReal(0), "totalMass", "Total physical mass including shell quadrature")),
      d_fixedMoment(initData(&d_fixedMoment, sofa::type::Vec3d(0,0,0), "fixedFirstMoment", "Rigid appendage mass times local center, summed")),
      d_offset(initData(&d_offset, sofa::type::Vec3d(0,0,0), "baseOffset", "Shell origin in physical body coordinates")),
      d_initialize(initData(&d_initialize, true, "initializeCenter", "Initialize COM from the prescribed physical body pose"))
{
    matrices.push_back(&primaryMatrix);
    matrices.push_back(&centerMatrix);
}
void ShellCentroidBodyMapping::init()
{
    valid = false;
    if (!l_shell.get() || getFromModels1().size()!=1 || getFromModels2().size()!=1 ||
        getToModels().size()!=1 || getFromModels1()[0].get()!=l_shell.get()->getMState() ||
        getFromModels2()[0]->getSize()!=1 || getToModels()[0]->getSize()!=1 ||
        !(std::isfinite(d_density.getValue()) && d_density.getValue()>0 &&
          std::isfinite(d_fixedMass.getValue()) && d_fixedMass.getValue()>0))
    {
        d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
        msg_error()<<"Requires the same primary shell state, one COM frame, one body and positive masses";
        return;
    }
    frames.initialize(l_shell.get()->current(), {}, true, false);
    weights.clear();
    double mass = d_fixedMass.getValue();
    for (const auto& sample : frames.samples)
    {
        const double value = d_density.getValue()*l_shell.get()->d_h.getValue()*sample.weight;
        if (!(std::isfinite(value) && value>0))
        {
            d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
            msg_error()<<"Invalid physical shell mass weight";
            return;
        }
        weights.push_back(value);
        mass += value;
    }
    d_totalMass.setValue(mass);
    for (auto& weight : weights) weight /= mass;
    cachedQ.resize(0);
    updatePrimary(getFromModels1()[0]->read(sofa::core::vec_id::read_access::position)->getValue());
    if (d_initialize.getValue())
    {
        auto c = getToModels()[0]->read(sofa::core::vec_id::read_access::position)->getValue()[0];
        const Eigen::Vector3d center = point(c)+rotation(c)*meanPosition;
        for (int k=0; k<3; ++k) c.getCenter()[k] = center[k];
        for (const auto& id : {sofa::core::vec_id::write_access::position, sofa::core::vec_id::write_access::restPosition})
        {
            auto* data = getFromModels2()[0]->write(id);
            auto& x = *data->beginEdit();
            x.resize(1); x[0]=c; data->endEdit();
        }
    }
    valid = true;
    CentroidMapBase::init();
    d_componentState.setValue(sofa::core::objectmodel::ComponentState::Valid);
}
void ShellCentroidBodyMapping::updatePrimary(const CompatibleShellTypes::VecCoord& q)
{
    const Eigen::VectorXd x = flat(q);
    if (cachedQ.size()==x.size() && (cachedQ.array()==x.array()).all()) return;
    auto& kernel = l_shell.get()->model();
    frames.update(kernel, x);
    const auto& moment = d_fixedMoment.getValue();
    const auto& offset = d_offset.getValue();
    meanPosition = Eigen::Vector3d(moment[0], moment[1], moment[2])/d_totalMass.getValue();
    for (unsigned i=0; i<weights.size(); ++i)
        meanPosition += weights[i]*(frames.samples[i].pose.r+Eigen::Vector3d(offset[0],offset[1],offset[2]));
    cachedQ = x;
    primaryJacobianReady = false;
}
void ShellCentroidBodyMapping::updateJacobians()
{
    updatePrimary(getFromModels1()[0]->read(sofa::core::vec_id::read_access::position)->getValue());
    if (!primaryJacobianReady)
    {
        // Three exact pullbacks compute d(mean position)/dq without expanding
        // a 6*N-quadrature Jacobian or adding auxiliary mechanical states.
        meanJacobian.resize(3, cachedQ.size());
        for (int k=0; k<3; ++k)
        {
            std::vector<shell::Vec6d> forces(weights.size(), shell::Vec6d::Zero());
            for (unsigned i=0; i<weights.size(); ++i) forces[i][k]=weights[i];
            meanJacobian.row(k)=frames.applyJacobianTranspose(forces).transpose();
        }
        primaryJacobianReady = true;
    }
    const auto& c = getFromModels2()[0]->read(sofa::core::vec_id::read_access::position)->getValue()[0];
    const Eigen::Matrix3d R = rotation(c);
    const Eigen::Vector3d arm = -R*meanPosition;
    jq = Eigen::MatrixXd::Zero(6, cachedQ.size());
    jq.topRows(3).noalias() = -R*meanJacobian;
    jb.setIdentity();
    jb.topRightCorner<3,3>() = -shell::hat3(arm);
}
void ShellCentroidBodyMapping::apply(const sofa::core::MechanicalParams*, const V<P*>& out,
    const V<const QP*>& q, const V<const P*>& center)
{
    if (!valid) return;
    updatePrimary(q[0]->getValue());
    auto& x = *out[0]->beginEdit(); x.resize(1); x[0]=center[0]->getValue()[0];
    const Eigen::Vector3d b = point(x[0])-rotation(x[0])*meanPosition;
    for (int k=0; k<3; ++k) x[0].getCenter()[k]=b[k];
    out[0]->endEdit();
}
void ShellCentroidBodyMapping::applyJ(const sofa::core::MechanicalParams*, const V<D*>& out,
    const V<const QD*>& q, const V<const D*>& center)
{
    if (!valid) return;
    updateJacobians();
    const Eigen::VectorXd v = jq*flat(q[0]->getValue())+jb*flat(center[0]->getValue());
    auto& x = *out[0]->beginEdit(); x.resize(1);
    for (int k=0; k<6; ++k) x[0][k]=v[k];
    out[0]->endEdit();
}
void ShellCentroidBodyMapping::applyJT(const sofa::core::MechanicalParams*, const V<QD*>& q,
    const V<D*>& center, const V<const D*>& in)
{
    if (!valid) return;
    updateJacobians();
    const Eigen::VectorXd f = flat(in[0]->getValue());
    const Eigen::VectorXd fq = jq.transpose()*f;
    const Eigen::VectorXd fc = jb.transpose()*f;
    auto& a = *q[0]->beginEdit(); a.resize(cachedQ.size()/6);
    for (unsigned i=0; i<a.size(); ++i) for (int k=0; k<6; ++k) a[i][k]+=fq[6*i+k];
    q[0]->endEdit();
    auto& b = *center[0]->beginEdit(); b.resize(1);
    for (int k=0; k<6; ++k) b[0][k]+=fc[k];
    center[0]->endEdit();
}
void ShellCentroidBodyMapping::applyJT(const sofa::core::ConstraintParams*, const V<QC*>& q,
    const V<C*>& center, const V<const C*>& in)
{
    if (!valid) return;
    updateJacobians();
    auto& a = *q[0]->beginEdit(); auto& b = *center[0]->beginEdit();
    const auto& input = in[0]->getValue();
    for (auto row=input.begin(); row!=input.end(); ++row)
    {
        shell::Vec6d f = shell::Vec6d::Zero();
        for (auto col=row.begin(); col!=row.end(); ++col)
            for (int k=0; k<6; ++k) f[k]+=col.val()[k];
        const Eigen::VectorXd fq = jq.transpose()*f;
        const shell::Vec6d fc = jb.transpose()*f;
        auto ra=a.writeLine(row.index()); auto rb=b.writeLine(row.index());
        for (int i=0; i<cachedQ.size()/6; ++i)
        {
            CompatibleShellTypes::Deriv value;
            for (int k=0; k<6; ++k) value[k]=fq[6*i+k];
            ra.addCol(i,value);
        }
        CompatibleFrameTypes::Deriv value;
        for (int k=0; k<6; ++k) value[k]=fc[k];
        rb.addCol(0,value);
    }
    q[0]->endEdit(); center[0]->endEdit();
}
const ShellCentroidBodyMapping::V<sofa::linearalgebra::BaseMatrix*>* ShellCentroidBodyMapping::getJs()
{
    if (!valid) return &matrices;
    updateJacobians();
    primaryMatrix.resizeBlocks(1,cachedQ.size()/6); centerMatrix.resizeBlocks(1,1);
    std::vector<Eigen::Triplet<SReal>> a,b;
    for (int r=0; r<6; ++r)
    {
        for (int c=0; c<jq.cols(); ++c) if (jq(r,c)!=0) a.emplace_back(r,c,jq(r,c));
        for (int c=0; c<6; ++c) if (jb(r,c)!=0) b.emplace_back(r,c,jb(r,c));
    }
    primaryMatrix.compressedMatrix.setFromTriplets(a.begin(),a.end());
    centerMatrix.compressedMatrix.setFromTriplets(b.begin(),b.end());
    return &matrices;
}
void registerShellCentroidBodyMapping(sofa::core::ObjectFactory* factory)
{
    factory->registerObjects(sofa::core::ObjectRegistrationData(
        "Recover physical body pose from total-COM coordinates and compatible primary strains, with analytic work-conjugate maps")
        .add<ShellCentroidBodyMapping>());
}
}
