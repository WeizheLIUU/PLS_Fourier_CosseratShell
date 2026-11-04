#pragma once
#include <CosseratShell/forcefield/standard/CompatibleShellForceField.h>
#include <CosseratShell/utils/strain/CompatibleShellKinematics.h>
#include <sofa/core/Multi2Mapping.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/linearalgebra/EigenSparseMatrix.h>

namespace CosseratShell
{
using CompatibleFrameTypes = sofa::defaulttype::Rigid3Types;
using CompatibleMappingBase = sofa::core::Multi2Mapping<CompatibleShellTypes, CompatibleFrameTypes, CompatibleFrameTypes>;
class SOFA_COSSERATSHELL_API CompatibleShellMapping final : public CompatibleMappingBase
{
  public:
    SOFA_CLASS(CompatibleShellMapping, CompatibleMappingBase);
    template <class T> using V = sofa::type::vector<T>;
    using QPos = sofa::Data<CompatibleShellTypes::VecCoord>;
    using QVel = sofa::Data<CompatibleShellTypes::VecDeriv>;
    using QMat = sofa::Data<CompatibleShellTypes::MatrixDeriv>;
    using FPos = sofa::Data<CompatibleFrameTypes::VecCoord>;
    using FVel = sofa::Data<CompatibleFrameTypes::VecDeriv>;
    using FMat = sofa::Data<CompatibleFrameTypes::MatrixDeriv>;
    using Matrix = Eigen::MatrixXd;
    using Vector = Eigen::VectorXd;
    CompatibleShellMapping();
    void init() override;
    void reinit() override;
    void apply(const sofa::core::MechanicalParams*, const V<FPos*>&, const V<const QPos*>&,
               const V<const FPos*>&) override;
    void applyJ(const sofa::core::MechanicalParams*, const V<FVel*>&, const V<const QVel*>&,
                const V<const FVel*>&) override;
    void applyJT(const sofa::core::MechanicalParams*, const V<QVel*>&, const V<FVel*>&,
                 const V<const FVel*>&) override;
    void applyJT(const sofa::core::ConstraintParams*, const V<QMat*>&, const V<FMat*>&,
                 const V<const FMat*>&) override;
    void applyDJT(const sofa::core::MechanicalParams*, sofa::core::MultiVecDerivId,
                  sofa::core::ConstMultiVecDerivId) override;
    void buildGeometricStiffnessMatrix(sofa::core::GeometricStiffnessMatrix*) override;
    void computeAccFromMapping(const sofa::core::MechanicalParams*, const V<FVel*>&,
                               const V<const QVel*>&, const V<const FVel*>&, const V<const QVel*>&,
                               const V<const FVel*>&) override;
    const V<sofa::linearalgebra::BaseMatrix*>* getJs() override;
    void ensureCurrent();
    Matrix projectPointBlocks(const std::vector<shell::Mat6d>& blocks);
    Matrix projectSingleCurveChild(const Matrix& childJacobian, const Matrix& childMatrix);
    std::vector<shell::Vec6d> acceleration(const Vector&, const shell::Vec6d&);
    std::vector<shell::Vec6d> currentAcceleration();
    const std::vector<shell::mc::research::CompatibleFrameSample>& samples() const
    {
        return frames.samples;
    }
    const shell::Mat3d& baseRotation() const
    {
        return rotation;
    }
    const std::vector<Matrix>& strainJacobians()
    {
        ensureCurrent();
        ensureFullJacobians();
        return jq;
    }
    const std::vector<shell::Mat6d>& baseJacobians() const
    {
        return jb;
    }
    sofa::SingleLink<CompatibleShellMapping, CompatibleShellForceField,
                     sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
        l_shell;
    sofa::Data<V<sofa::type::Vec2d>> d_points;
    sofa::Data<bool> d_quadrature, d_geometric;
    sofa::Data<unsigned> d_fullJacobianBuilds;
    sofa::Data<sofa::type::Vec3d> d_offset;

  private:
    shell::mc::research::CompatibleShellKinematics frames;
    shell::Mat3d rotation = shell::Mat3d::Identity();
    shell::Vec3d translation = shell::Vec3d::Zero();
    Vector cachedQ;
    CompatibleFrameTypes::Coord cachedBase;
    bool valid = false, sparseReady = false, fullJacobianReady = false;
    std::vector<Matrix> jq;
    std::vector<shell::Mat6d> jb;
    std::vector<shell::Vec3d> arms;
    sofa::linearalgebra::EigenSparseMatrix<CompatibleShellTypes, CompatibleFrameTypes> sparseQ;
    sofa::linearalgebra::EigenSparseMatrix<CompatibleFrameTypes, CompatibleFrameTypes> sparseB;
    V<sofa::linearalgebra::BaseMatrix*> matrices;
    void update(const CompatibleShellTypes::VecCoord&, const CompatibleFrameTypes::VecCoord&);
    void ensureFullJacobians();
    std::vector<shell::Vec6d> strainVelocity(const Vector&);
    Vector geometricAction(const Vector&, const shell::Vec6d&, const CompatibleFrameTypes::VecDeriv&);
};
void registerCompatibleShellMapping(sofa::core::ObjectFactory*);
} // namespace CosseratShell
