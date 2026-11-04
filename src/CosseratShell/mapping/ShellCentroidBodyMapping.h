#pragma once
#include <CosseratShell/mapping/CompatibleShellMapping.h>

namespace CosseratShell
{
using CentroidMapBase = sofa::core::Multi2Mapping<CompatibleShellTypes, CompatibleFrameTypes, CompatibleFrameTypes>;
// Coordinate change: total COM translation + body orientation + primary strain
// -> physical body pose. Native SOFA masses remain on physical body/tail states.
class SOFA_COSSERATSHELL_API ShellCentroidBodyMapping final : public CentroidMapBase
{
public:
    SOFA_CLASS(ShellCentroidBodyMapping, CentroidMapBase);
    template<class T> using V = sofa::type::vector<T>;
    using QP = sofa::Data<CompatibleShellTypes::VecCoord>;
    using QD = sofa::Data<CompatibleShellTypes::VecDeriv>;
    using QC = sofa::Data<CompatibleShellTypes::MatrixDeriv>;
    using P = sofa::Data<CompatibleFrameTypes::VecCoord>;
    using D = sofa::Data<CompatibleFrameTypes::VecDeriv>;
    using C = sofa::Data<CompatibleFrameTypes::MatrixDeriv>;
    ShellCentroidBodyMapping();
    void init() override;
    void apply(const sofa::core::MechanicalParams*, const V<P*>&, const V<const QP*>&, const V<const P*>&) override;
    void applyJ(const sofa::core::MechanicalParams*, const V<D*>&, const V<const QD*>&, const V<const D*>&) override;
    void applyJT(const sofa::core::MechanicalParams*, const V<QD*>&, const V<D*>&, const V<const D*>&) override;
    void applyJT(const sofa::core::ConstraintParams*, const V<QC*>&, const V<C*>&, const V<const C*>&) override;
    void applyDJT(const sofa::core::MechanicalParams*, sofa::core::MultiVecDerivId, sofa::core::ConstMultiVecDerivId) override {}
    void buildGeometricStiffnessMatrix(sofa::core::GeometricStiffnessMatrix*) override {}
    const V<sofa::linearalgebra::BaseMatrix*>* getJs() override;
    const Eigen::MatrixXd& primaryJacobian() { updateJacobians(); return jq; }
    const Eigen::Matrix<double,6,6>& centerJacobian() { updateJacobians(); return jb; }
    sofa::SingleLink<ShellCentroidBodyMapping, CompatibleShellForceField,
        sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK> l_shell;
    sofa::Data<SReal> d_density, d_fixedMass, d_totalMass;
    sofa::Data<sofa::type::Vec3d> d_fixedMoment, d_offset;
    sofa::Data<bool> d_initialize;
private:
    void updatePrimary(const CompatibleShellTypes::VecCoord&);
    void updateJacobians();
    shell::mc::research::CompatibleShellKinematics frames;
    std::vector<double> weights;
    Eigen::Vector3d meanPosition;
    Eigen::VectorXd cachedQ;
    Eigen::MatrixXd meanJacobian, jq;
    Eigen::Matrix<double,6,6> jb;
    sofa::linearalgebra::EigenSparseMatrix<CompatibleShellTypes,CompatibleFrameTypes> primaryMatrix;
    sofa::linearalgebra::EigenSparseMatrix<CompatibleFrameTypes,CompatibleFrameTypes> centerMatrix;
    V<sofa::linearalgebra::BaseMatrix*> matrices;
    bool primaryJacobianReady = false;
    bool valid = false;
};
void registerShellCentroidBodyMapping(sofa::core::ObjectFactory*);
}
