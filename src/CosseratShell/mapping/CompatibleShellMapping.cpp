#include <CosseratShell/mapping/CompatibleShellMapping.h>
#include <sofa/core/Multi2Mapping.inl>
#include <sofa/core/BaseLocalMappingMatrix.h>
#include <sofa/helper/ScopedAdvancedTimer.h>

namespace CosseratShell
{
using namespace shell;
namespace
{
template <class Values> Eigen::VectorXd flat(const Values& a)
{
    Eigen::VectorXd out(6 * a.size());
    for (unsigned i = 0; i < a.size(); ++i)
        for (unsigned c = 0; c < 6; ++c)
            out[6 * i + c] = a[i][c];
    return out;
}
template <class Data> void add(Data& data, const Eigen::VectorXd& v, double factor = 1)
{
    auto& out = *data.beginEdit();
    out.resize(v.size() / 6);
    for (unsigned i = 0; i < out.size(); ++i)
        for (unsigned c = 0; c < 6; ++c)
            out[i][c] += factor * v[6 * i + c];
    data.endEdit();
}
} // namespace
CompatibleShellMapping::CompatibleShellMapping()
    : l_shell(initLink("shell", "Compatible forcefield owning the same strain state")),
      d_points(initData(&d_points, "points",
                        "Material (s,y) coordinates; attachment stations are inserted in CF4 transport")),
      d_quadrature(initData(&d_quadrature, false, "quadraturePoints",
                            "Use actual shell integration points for mapped consistent inertia")),
      d_geometric(initData(&d_geometric, true, "geometricStiffness",
                           "Assemble the derivative of mapped forces; disable on inertial "
                           "quadrature mapping for frozen-inertia Euler")),
      d_fullJacobianBuilds(initData(&d_fullJacobianBuilds, 0u, "fullJacobianBuilds",
                                    "Diagnostic count of full strain Jacobian expansions")),
      d_offset(initData(&d_offset, sofa::type::Vec3d(0, 0, 0), "baseOffset",
                        "Shell origin relative to the rigid base center, in base coordinates"))
{
    matrices.push_back(&sparseQ);
    matrices.push_back(&sparseB);
}
void CompatibleShellMapping::init()
{
    valid = false;
    d_fullJacobianBuilds.setValue(0);
    try
    {
        if (!l_shell.get() || getFromModels1().size() != 1 || getFromModels2().size() != 1 ||
            getToModels().size() != 1)
            throw std::invalid_argument(
                "Compatible mapping requires one strain input, one rigid base and one output");
        if (getFromModels1()[0].get() != l_shell.get()->getMState())
            throw std::invalid_argument(
                "Compatible mapping shell and input1 must own the same strain state");
        std::vector<Eigen::Vector2d> points;
        for (const auto& p : d_points.getValue())
            points.emplace_back(p[0], p[1]);
        if (!d_quadrature.getValue() && points.empty())
            throw std::invalid_argument("Compatible mapping points are empty");
        frames.initialize(l_shell.get()->current(), points, d_quadrature.getValue(), false);
        getToModels()[0].get()->resize(frames.samples.size());
        cachedQ.resize(0);
        valid = true;
        CompatibleMappingBase::init();
        d_componentState.setValue(sofa::core::objectmodel::ComponentState::Valid);
    }
    catch (const std::exception& e)
    {
        valid = false;
        d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
        msg_error() << e.what();
    }
}
void CompatibleShellMapping::reinit()
{
    init();
}
void CompatibleShellMapping::update(const CompatibleShellTypes::VecCoord& q,
                                   const CompatibleFrameTypes::VecCoord& base)
{
    if (!valid)
        return;
    if (base.size() != 1)
        throw std::invalid_argument("Compatible mapping requires exactly one rigid base");
    Vector x = flat(q);
    if (cachedQ.size() == x.size() && (cachedQ.array() == x.array()).all() && cachedBase == base[0])
        return;
    sofa::helper::ScopedAdvancedTimer timer("CompatibleUpdate_" + getContext()->getName());
    auto& kernel = l_shell.get()->model();
    frames.update(kernel, x);
    const auto& b = base[0];
    const auto& o = b.getOrientation();
    rotation = Eigen::Quaterniond(o[3], o[0], o[1], o[2]).normalized().toRotationMatrix();
    translation = Vec3d(b.getCenter()[0], b.getCenter()[1], b.getCenter()[2]);
    const auto& offset = d_offset.getValue();
    const Vec3d off(offset[0], offset[1], offset[2]);
    jq.resize(frames.samples.size());
    jb.resize(jq.size());
    arms.resize(jq.size());
    for (unsigned i = 0; i < jq.size(); ++i)
    {
        const auto& s = frames.samples[i];
        arms[i] = rotation * (s.pose.r + off);
        jb[i].setIdentity();
        jb[i].topRightCorner<3, 3>() = -hat3(arms[i]);
    }
    cachedQ = x;
    cachedBase = b;
    sparseReady = false;
    fullJacobianReady = false;
}
void CompatibleShellMapping::ensureFullJacobians()
{
    if (!valid || fullJacobianReady)
        return;
    for (unsigned i = 0; i < jq.size(); ++i)
    {
        const auto& sample = frames.samples[i];
        Matrix local(6, sample.compactJ.cols());
        local.topRows(3) = rotation * sample.compactJ.topRows(3);
        local.bottomRows(3) = rotation * sample.compactJ.bottomRows(3);
        jq[i].noalias() = local * frames.curves[sample.line].posePullback;
    }
    fullJacobianReady = true;
    d_fullJacobianBuilds.setValue(d_fullJacobianBuilds.getValue() + 1);
}
std::vector<Vec6d> CompatibleShellMapping::strainVelocity(const Vector& direction)
{
    auto out = frames.applyJacobian(direction);
    for (auto& v : out)
    {
        v.head<3>() = (rotation * v.head<3>()).eval();
        v.tail<3>() = (rotation * v.tail<3>()).eval();
    }
    return out;
}
void CompatibleShellMapping::ensureCurrent()
{
    if (valid)
        update(
            getFromModels1()[0].get()->read(sofa::core::vec_id::read_access::position)->getValue(),
            getFromModels2()[0].get()->read(sofa::core::vec_id::read_access::position)->getValue());
}
void CompatibleShellMapping::apply(const sofa::core::MechanicalParams*, const V<FPos*>& out,
                                  const V<const QPos*>& q, const V<const FPos*>& base)
{
    update(q[0]->getValue(), base[0]->getValue());
    if (!valid)
        return;
    auto& r = *out[0]->beginEdit();
    r.resize(jq.size());
    for (unsigned i = 0; i < r.size(); ++i)
    {
        const Vec3d p = translation + arms[i];
        for (int c = 0; c < 3; ++c)
            r[i].getCenter()[c] = p[c];
        const Eigen::Quaterniond o(rotation * frames.samples[i].pose.R);
        r[i].getOrientation() = sofa::type::Quat<SReal>(o.x(), o.y(), o.z(), o.w());
    }
    out[0]->endEdit();
}
void CompatibleShellMapping::applyJ(const sofa::core::MechanicalParams*, const V<FVel*>& out,
                                   const V<const QVel*>& q, const V<const FVel*>& base)
{
    ensureCurrent();
    if (!valid)
        return;
    const Vector v = flat(q[0]->getValue());
    const Vec6d b = flat(base[0]->getValue());
    const auto velocities = strainVelocity(v);
    auto& r = *out[0]->beginEdit();
    r.resize(jq.size());
    for (unsigned i = 0; i < r.size(); ++i)
    {
        const Vec6d z = velocities[i] + jb[i] * b;
        for (int c = 0; c < 6; ++c)
            r[i][c] = z[c];
    }
    out[0]->endEdit();
}
void CompatibleShellMapping::applyJT(const sofa::core::MechanicalParams*, const V<QVel*>& q,
                                    const V<FVel*>& base, const V<const FVel*>& in)
{
    ensureCurrent();
    if (!valid)
        return;
    std::vector<Vec6d> localForces(jq.size(), Vec6d::Zero());
    Vec6d b = Vec6d::Zero();
    const auto& w = in[0]->getValue();
    for (unsigned i = 0; i < w.size(); ++i)
    {
        Vec6d z;
        for (int c = 0; c < 6; ++c)
            z[c] = w[i][c];
        localForces[i].head<3>() = rotation.transpose() * z.head<3>();
        localForces[i].tail<3>() = rotation.transpose() * z.tail<3>();
        b += jb[i].transpose() * z;
    }
    add(*q[0], frames.applyJacobianTranspose(localForces));
    add(*base[0], b);
}
void CompatibleShellMapping::applyJT(const sofa::core::ConstraintParams*, const V<QMat*>& q,
                                    const V<FMat*>& base, const V<const FMat*>& in)
{
    ensureCurrent();
    if (!valid)
        return;
    auto& a = *q[0]->beginEdit();
    auto& b = *base[0]->beginEdit();
    const auto& input = in[0]->getValue();
    for (auto row = input.begin(); row != input.end(); ++row)
    {
        std::vector<Vec6d> localForces(jq.size(), Vec6d::Zero());
        Vec6d g = Vec6d::Zero();
        for (auto col = row.begin(); col != row.end(); ++col)
        {
            Vec6d z;
            for (int c = 0; c < 6; ++c)
                z[c] = col.val()[c];
            localForces.at(col.index()).head<3>() += rotation.transpose() * z.head<3>();
            localForces.at(col.index()).tail<3>() += rotation.transpose() * z.tail<3>();
            g += jb.at(col.index()).transpose() * z;
        }
        const Vector f = frames.applyJacobianTranspose(localForces);
        auto ra = a.writeLine(row.index());
        auto rb = b.writeLine(row.index());
        for (unsigned j = 0; j < f.size() / 6; ++j)
        {
            CompatibleShellTypes::Deriv z;
            for (int c = 0; c < 6; ++c)
                z[c] = f[6 * j + c];
            ra.addCol(j, z);
        }
        CompatibleFrameTypes::Deriv z;
        for (int c = 0; c < 6; ++c)
            z[c] = g[c];
        rb.addCol(0, z);
    }
    q[0]->endEdit();
    base[0]->endEdit();
}
const CompatibleShellMapping::V<sofa::linearalgebra::BaseMatrix*>* CompatibleShellMapping::getJs()
{
    ensureCurrent();
    if (!valid || sparseReady)
        return &matrices;
    ensureFullJacobians();
    sparseQ.resizeBlocks(jq.size(), cachedQ.size() / 6);
    sparseB.resizeBlocks(jb.size(), 1);
    auto fill = [](auto& sparse, const auto& blocks)
    {
        auto& m = sparse.compressedMatrix;
        m.setZero();
        std::vector<Eigen::Triplet<SReal>> entries;
        for (unsigned i = 0; i < blocks.size(); ++i)
            for (int r = 0; r < 6; ++r)
                for (int c = 0; c < blocks[i].cols(); ++c)
                    if (blocks[i](r, c) != 0)
                        entries.emplace_back(6 * i + r, c, blocks[i](r, c));
        m.setFromTriplets(entries.begin(), entries.end());
    };
    fill(sparseQ, jq);
    fill(sparseB, jb);
    sparseReady = true;
    return &matrices;
}
std::vector<Vec6d> CompatibleShellMapping::acceleration(const Vector& v, const Vec6d& b)
{
    ensureCurrent();
    auto out = frames.acceleration(v);
    const auto velocities = strainVelocity(v);
    const Vec3d omega = b.tail<3>();
    for (unsigned i = 0; i < out.size(); ++i)
    {
        Vec6d a = out[i];
        out[i].head<3>() = rotation * a.head<3>() + 2 * omega.cross(Vec3d(velocities[i].head<3>())) +
                           omega.cross(omega.cross(arms[i]));
        out[i].tail<3>() = rotation * a.tail<3>() + omega.cross(Vec3d(velocities[i].tail<3>()));
    }
    return out;
}
std::vector<Vec6d> CompatibleShellMapping::currentAcceleration()
{
    return acceleration(
        flat(
            getFromModels1()[0].get()->read(sofa::core::vec_id::read_access::velocity)->getValue()),
        flat(getFromModels2()[0]
                 .get()
                 ->read(sofa::core::vec_id::read_access::velocity)
                 ->getValue()));
}
void CompatibleShellMapping::computeAccFromMapping(const sofa::core::MechanicalParams*,
                                                  const V<FVel*>& out, const V<const QVel*>& v,
                                                  const V<const FVel*>& b, const V<const QVel*>& aq,
                                                  const V<const FVel*>& ab)
{
    auto a = acceleration(flat(v[0]->getValue()), flat(b[0]->getValue()));
    const Vector qacc = flat(aq[0]->getValue());
    const Vec6d bacc = flat(ab[0]->getValue());
    const auto mappedAcc = strainVelocity(qacc);
    auto& r = *out[0]->beginEdit();
    r.resize(a.size());
    for (unsigned i = 0; i < a.size(); ++i)
    {
        a[i] += mappedAcc[i] + jb[i] * bacc;
        for (int c = 0; c < 6; ++c)
            r[i][c] = a[i][c];
    }
    out[0]->endEdit();
}
CompatibleShellMapping::Vector
CompatibleShellMapping::geometricAction(const Vector& dq, const Vec6d& db,
                                       const CompatibleFrameTypes::VecDeriv& forces)
{
    ensureFullJacobians();
    Vector out = Vector::Zero(cachedQ.size() + 6);
    std::vector<Vec6d> localForces(forces.size());
    for (unsigned i = 0; i < forces.size(); ++i)
    {
        Vec6d f;
        for (int c = 0; c < 6; ++c)
            f[c] = forces[i][c];
        localForces[i].head<3>() = rotation.transpose() * f.head<3>();
        localForces[i].tail<3>() = rotation.transpose() * f.tail<3>();
        out.head(cachedQ.size()).noalias() +=
            jq[i].topRows(3).transpose() * f.head<3>().cross(db.tail<3>()) +
            jq[i].bottomRows(3).transpose() * f.tail<3>().cross(db.tail<3>());
        const Vec3d da = db.tail<3>().cross(arms[i]) + jq[i].topRows(3) * dq;
        out.tail<3>() += da.cross(f.head<3>());
    }
    out.head(cachedQ.size()) += frames.forceDerivativeAction(dq, localForces);
    return out;
}
void CompatibleShellMapping::applyDJT(const sofa::core::MechanicalParams* p,
                                     sofa::core::MultiVecDerivId dest,
                                     sofa::core::ConstMultiVecDerivId)
{
    ensureCurrent();
    if (!valid || !d_geometric.getValue() || p->kFactor() == 0)
        return;
    // FreeMotion registers lambda/dt as an additional force vector. The
    // right-hand-side differential must use the same total force as assembly.
    const auto& total = getToModels()[0]->readTotalForces();
    CompatibleFrameTypes::VecDeriv f(jq.size());
    for (unsigned i = 0; i < f.size(); ++i)
        f[i] = total[i];
    if (flat(f).isZero(0))
        return;
    Vector r = geometricAction(flat(p->readDx(getFromModels1()[0].get())->getValue()),
                               flat(p->readDx(getFromModels2()[0].get())->getValue()), f);
    add(*dest[getFromModels1()[0].get()].write(), r.head(cachedQ.size()), p->kFactor());
    add(*dest[getFromModels2()[0].get()].write(), r.tail(6), p->kFactor());
}
void CompatibleShellMapping::buildGeometricStiffnessMatrix(
    sofa::core::GeometricStiffnessMatrix* matrices)
{
    ensureCurrent();
    if (!valid || !d_geometric.getValue())
        return;
    // FreeMotionAnimationLoop registers the previous constraint multipliers
    // in readTotalForces. Omitting them loses cable prestress stiffness.
    const auto& total = getToModels()[0]->readTotalForces();
    CompatibleFrameTypes::VecDeriv forces(jq.size());
    for (unsigned i = 0; i < forces.size(); ++i)
        forces[i] = total[i];
    if (flat(forces).isZero(0))
        return;
    ensureFullJacobians();
    auto* a = getFromModels1()[0].get();
    auto* b = getFromModels2()[0].get();
    auto aa = matrices->getMappingDerivativeIn(a).withRespectToPositionsIn(a);
    auto ab = matrices->getMappingDerivativeIn(a).withRespectToPositionsIn(b);
    auto ba = matrices->getMappingDerivativeIn(b).withRespectToPositionsIn(a);
    auto bb = matrices->getMappingDerivativeIn(b).withRespectToPositionsIn(b);
    const unsigned n = cachedQ.size();
    std::vector<Vec6d> localForces(forces.size());
    Matrix qb = Matrix::Zero(n, 6), bq = Matrix::Zero(6, n);
    Mat6d baseH = Mat6d::Zero();
    for (unsigned i = 0; i < forces.size(); ++i)
    {
        Vec6d f;
        for (int c = 0; c < 6; ++c)
            f[c] = forces[i][c];
        localForces[i].head<3>() = rotation.transpose() * f.head<3>();
        localForces[i].tail<3>() = rotation.transpose() * f.tail<3>();
        qb.rightCols(3).noalias() += jq[i].topRows(3).transpose() * hat3(f.head<3>()) +
                                     jq[i].bottomRows(3).transpose() * hat3(f.tail<3>());
        bq.bottomRows(3).noalias() -= hat3(f.head<3>()) * jq[i].topRows(3);
        baseH.bottomRightCorner<3, 3>() += hat3(f.head<3>()) * hat3(arms[i]);
    }
    const Matrix h = frames.forceDerivative(localForces);
    auto scatter = [](auto& target, const Matrix& matrix)
    {
        for (int i = 0; i < matrix.rows(); i += 6)
            for (int j = 0; j < matrix.cols(); j += 6)
            {
                sofa::type::Mat6x6d block;
                for (int r = 0; r < 6; ++r)
                    for (int c = 0; c < 6; ++c)
                        block[r][c] = matrix(i + r, j + c);
                target(i, j) += block;
            }
    };
    scatter(aa, h);
    scatter(ab, qb);
    scatter(ba, bq);
    scatter(bb, baseH);
}
CompatibleShellMapping::Matrix
CompatibleShellMapping::projectPointBlocks(const std::vector<Mat6d>& blocks)
{
    sofa::helper::ScopedAdvancedTimer timer("CompatibleProjectPointBlocks");
    ensureCurrent();
    if (blocks.size() != jq.size())
        throw std::invalid_argument("Compatible point block count");
    const unsigned n = cachedQ.size();
    Matrix result = Matrix::Zero(n + 6, n + 6);
    const unsigned count = frames.curves.size();
    std::vector<Matrix> aa(count), ab(count), ba(count);
    std::vector<Mat6d> bb(count);
    {
        sofa::helper::ScopedAdvancedTimer timer("CompatiblePointBlockLocal");
        shell::forEachAssemblyChunk(
            count, std::min(frames.assemblyThreads, count),
            [&](unsigned first, unsigned last)
            {
                for (unsigned curve = first; curve < last; ++curve)
                {
                    const auto& c = frames.curves[curve];
                    const unsigned local = c.posePullback.rows();
                    aa[curve] = Matrix::Zero(local, local);
                    ab[curve] = Matrix::Zero(local, 6);
                    ba[curve] = Matrix::Zero(6, local);
                    bb[curve].setZero();
                    Matrix stackedJ(6 * c.targets.size(), local);
                    Matrix stackedAJ(6 * c.targets.size(), local);
                    std::vector<unsigned> widths(c.targets.size());
                    unsigned target = 0;
                    for (auto [node, i] : c.targets)
                    {
                        // Reuse the compact Jacobian from pose transport.
                        // Do not reconstruct it from the expanded SOFA Jacobian.
                        const auto& sample = frames.samples[i];
                        const unsigned width = sample.activeWidth;
                        widths[target] = width;
                        Matrix j(6, width);
                        j.topRows(3) = rotation * sample.compactJ.topLeftCorner(3, width);
                        j.bottomRows(3) = rotation * sample.compactJ.bottomLeftCorner(3, width);
                        const Matrix aj = blocks[i] * j;
                        stackedJ.block(6 * target, 0, 6, width) = j;
                        stackedAJ.block(6 * target, 0, 6, width) = aj;
                        ++target;
                        ab[curve].topRows(width).noalias() += j.transpose() * blocks[i] * jb[i];
                        ba[curve].leftCols(width).noalias() += jb[i].transpose() * aj;
                        bb[curve].noalias() += jb[i].transpose() * blocks[i] * jb[i];
                    }
                    // Keep the complete point operator, including nonsymmetric
                    // blocks. Only structurally zero downstream J columns are
                    // excluded; stored tails above are never read.
                    for (unsigned begin = 0; begin < target;)
                    {
                        unsigned end = begin + 1;
                        const unsigned width = widths[begin];
                        while (end < target && widths[end] == width)
                            ++end;
                        aa[curve].topLeftCorner(width, width) += shell::denseProduct(
                            stackedJ.block(6 * begin, 0, 6 * (end - begin), width),
                            stackedAJ.block(6 * begin, 0, 6 * (end - begin), width), true);
                        begin = end;
                    }
                }
            });
    }
    sofa::helper::ScopedAdvancedTimer pullbackTimer("CompatiblePointBlockPullback");
    result.topLeftCorner(n, n) = frames.matrixPullback.assemble(aa, frames.assemblyThreads);
    // Retain every strain/base cross block, including nonsymmetric matrices.
    for (unsigned curve = 0; curve < count; ++curve)
    {
        const auto& p = frames.curves[curve].posePullback;
        result.topRightCorner(n, 6).noalias() += p.transpose() * ab[curve];
        result.bottomLeftCorner(6, n).noalias() += ba[curve] * p;
        result.bottomRightCorner<6, 6>() += bb[curve];
    }
    return result;
}
CompatibleShellMapping::Matrix
CompatibleShellMapping::projectSingleCurveChild(const Matrix& childJacobian,
                                              const Matrix& childMatrix)
{
    ensureCurrent();
    if (frames.curves.size() != 1 || childJacobian.cols() != Eigen::Index(6 * jq.size()) ||
        childMatrix.rows() != childJacobian.rows() ||
        childMatrix.cols() != childJacobian.rows())
        return {};
    sofa::helper::ScopedAdvancedTimer timer("CompatibleProjectCurveChild");
    const auto& pullback = frames.curves.front().posePullback;
    const unsigned n = cachedQ.size(), local = pullback.rows();
    Matrix parent(6 * jq.size(), local + 6);
    for (unsigned i = 0; i < jq.size(); ++i)
    {
        parent.block(6 * i, 0, 3, local) = rotation * frames.samples[i].compactJ.topRows(3);
        parent.block(6 * i + 3, 0, 3, local) = rotation * frames.samples[i].compactJ.bottomRows(3);
        parent.block<6, 6>(6 * i, local) = jb[i];
    }
    const Matrix j = childJacobian * parent;
    const Matrix small = j.transpose() * childMatrix * j;
    Matrix out(n + 6, n + 6);
    const Matrix scattered = small.topLeftCorner(local, local) * pullback;
    out.topLeftCorner(n, n) = pullback.transpose() * scattered;
    out.topRightCorner(n, 6) = pullback.transpose() * small.topRightCorner(local, 6);
    out.bottomLeftCorner(6, n) = small.bottomLeftCorner(6, local) * pullback;
    out.bottomRightCorner<6, 6>() = small.bottomRightCorner<6, 6>();
    return out;
}
void registerCompatibleShellMapping(sofa::core::ObjectFactory* f)
{
    f->registerObjects(
        sofa::core::ObjectRegistrationData(
            "Compatible Fourier compatible shell frames with native force and cable transpose.")
            .add<CompatibleShellMapping>());
}
} // namespace CosseratShell
