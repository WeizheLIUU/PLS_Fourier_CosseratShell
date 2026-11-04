#include <CosseratShell/solver/CosseratBlockCholeskySolver.h>
#include <sofa/helper/ScopedAdvancedTimer.h>
#include <sofa/helper/logging/Messaging.h>
#include <Eigen/SparseCore>
#include <algorithm>

#if COSSERATSHELL_HAS_LAPACK
extern "C" {
void dpotrf_(const char*, const int*, double*, const int*, int*);
void dpotrs_(const char*, const int*, const int*, const double*, const int*, double*, const int*, int*);
}
#endif
#if COSSERATSHELL_HAS_OPENBLAS
extern "C" { int openblas_get_num_threads(); void openblas_set_num_threads(int); }
#endif

namespace CosseratShell {
namespace {
// Preserve the existing single-worker factorization policy; restore afterward.
struct SingleBlasThread {
#if COSSERATSHELL_HAS_OPENBLAS
    int previous = openblas_get_num_threads();
    SingleBlasThread() { openblas_set_num_threads(1); }
    ~SingleBlasThread() { openblas_set_num_threads(previous); }
#endif
};
}

CosseratBlockCholeskySolver::CosseratBlockCholeskySolver()
    : d_usedDense(initData(&d_usedDense, false, "usedDense", "Last factorization used exact dense Cholesky."))
    , d_maxRelativeResidual(initData(&d_maxRelativeResidual, SReal(-1), "maxRelativeResidual", "Maximum nonzero-RHS solve relative residual since factorization; -1 if unavailable."))
    , d_nonzeroRhsSolves(initData(&d_nonzeroRhsSolves, 0u, "nonzeroRhsSolves", "Number of nonzero-RHS solves since factorization."))
{}

void CosseratBlockCholeskySolver::invert(Matrix& matrix)
{
    sofa::helper::ScopedAdvancedTimer timer("CosseratBlockCholeskySolver::factor");
    m_ready = false;
    d_usedDense.setValue(false);
    d_maxRelativeResidual.setValue(-1);
    d_nonzeroRhsSolves.setValue(0);
    m_systemSize = matrix.rows();
    sofa::helper::ScopedAdvancedTimer denseTimer("Dense Cholesky");
    // SOFA already owns compressed rows. Do not copy/filter the CSR,
    // transpose it to CSC, then form two more sparse matrices just to
    // factor a dense system. Preserve the full original for residuals.
    matrix.compress();
    matrix.fullRows();
    const int size = matrix.rows();
    if (size <= 0 || size != matrix.cols()) {
        msg_error() << "Expected a nonempty square matrix."; return;
    }
    if (matrix.rowBegin.size() != static_cast<std::size_t>(size + 1) ||
        std::any_of(matrix.colsIndex.begin(), matrix.colsIndex.end(),
                    [size](auto column) { return column < 0 || column >= size; })) {
        msg_error() << "Invalid compressed system indices: size=" << size
                    << ", row offsets=" << matrix.rowBegin.size();
        return;
    }
    using RowSparse = Eigen::SparseMatrix<double, Eigen::RowMajor>;
    const Eigen::Map<const RowSparse> source(size, size, matrix.colsValue.size(),
        matrix.rowBegin.data(), matrix.colsIndex.data(), matrix.colsValue.data());
    m_denseOriginal = Eigen::MatrixXd(source);
    if (!m_denseOriginal.allFinite()) {
        msg_error() << "Nonfinite system matrix."; return;
    }
    if ((m_denseOriginal - m_denseOriginal.transpose()).norm() >
        1e-12 * m_denseOriginal.norm()) {
        msg_error() << "Dense Cholesky requested for an asymmetric system."; return;
    }
    m_denseValues = m_denseOriginal;
#if COSSERATSHELL_HAS_LAPACK
    const char lower = 'L';
    int info = 0;
    SingleBlasThread singleThread;
    dpotrf_(&lower, &size, m_denseValues.data(), &size, &info);
    m_ready = info == 0;
#else
    m_denseLLT.compute(m_denseValues);
    m_ready = m_denseLLT.info() == Eigen::Success;
#endif
    d_usedDense.setValue(m_ready);
    if (!m_ready)
        msg_error() << "Dense Cholesky requires a positive-definite system; no LU fallback.";
    return;
}

void CosseratBlockCholeskySolver::solve(Matrix&, Vector& solution, Vector& rhs)
{
    sofa::helper::ScopedAdvancedTimer timer("CosseratBlockCholeskySolver::solve");
    Eigen::Map<Eigen::VectorXd> x(solution.ptr(), solution.size());
    const Eigen::Map<const Eigen::VectorXd> b(rhs.ptr(), rhs.size());
    if (!m_ready || rhs.size() != m_systemSize || solution.size() != rhs.size()) {
        x.setZero(); msg_error() << "No matching valid factorization."; return;
    }
#if COSSERATSHELL_HAS_LAPACK
    const int size = b.size(), nrhs = 1;
    const char lower = 'L';
    int info = 0;
    x = b;
    SingleBlasThread singleThread;
    dpotrs_(&lower, &size, &nrhs, m_denseValues.data(), &size, x.data(), &size, &info);
    if (info != 0) { x.setZero(); msg_error() << "Dense Cholesky solve failed."; return; }
#else
    x = m_denseLLT.solve(b);
#endif
    if (!x.allFinite()) { x.setZero(); msg_error() << "Nonfinite dense solution."; return; }
    const double rhsNorm = b.norm();
    if (rhsNorm > 1e-30) {
        // Constraint compliance involves RHS vectors with very different
        // physical scales. Refine only inaccurate solves, using the SAME
        // factor and the unmodified system matrix; no tolerance relaxation.
        for (unsigned iteration = 0; iteration < 3; ++iteration) {
            if ((m_denseOriginal * x - b).norm() <= 1e-10 * rhsNorm) break;
            Eigen::VectorXd correction(b.size());
            for (Eigen::Index i = 0; i < b.size(); ++i) {
                long double residual = b[i];
                for (Eigen::Index j = 0; j < b.size(); ++j)
                    residual -= static_cast<long double>(m_denseOriginal(i,j)) * x[j];
                correction[i] = static_cast<double>(residual);
            }
#if COSSERATSHELL_HAS_LAPACK
            const int n = b.size(), one = 1;
            const char lower = 'L';
            int info = 0;
            dpotrs_(&lower, &n, &one, m_denseValues.data(), &n, correction.data(), &n, &info);
            if (info != 0) { msg_error() << "Dense refinement failed."; break; }
#else
            correction = m_denseLLT.solve(correction).eval();
#endif
            x += correction;
        }
        const double residual = (m_denseOriginal * x - b).norm() / rhsNorm;
        d_maxRelativeResidual.setValue(std::max(d_maxRelativeResidual.getValue(), residual));
        d_nonzeroRhsSolves.setValue(d_nonzeroRhsSolves.getValue() + 1);
    }
    return;
}

void registerCosseratBlockCholeskySolver(sofa::core::ObjectFactory* factory)
{
    factory->registerObjects(sofa::core::ObjectRegistrationData(
        "Exact Cholesky for compatible strain shells, using LAPACK or portable Eigen; no alternate solver fallback.")
        .add<CosseratBlockCholeskySolver>());
}
}
