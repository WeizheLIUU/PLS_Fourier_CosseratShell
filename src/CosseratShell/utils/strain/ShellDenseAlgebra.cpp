#include "ShellDenseAlgebra.h"
#include <stdexcept>
#if COSSERATSHELL_HAS_LAPACK
extern "C"
{
void dgemm_(const char*, const char*, const int*, const int*, const int*, const double*,
            const double*, const int*, const double*, const int*, const double*, double*, const int*);
void dsyrk_(const char*, const char*, const int*, const int*, const double*, const double*,
            const int*, const double*, double*, const int*);
}
#endif

namespace CosseratShell::shell
{
Eigen::MatrixXd denseProduct(const Eigen::Ref<const Eigen::MatrixXd>& a,
                            const Eigen::Ref<const Eigen::MatrixXd>& b, bool transposeLeft)
{
    const int m = transposeLeft ? a.cols() : a.rows(), n = b.cols();
    const int k = transposeLeft ? a.rows() : a.cols();
    if (k != b.rows())
        throw std::invalid_argument("Shell matrix product dimensions");
    Eigen::MatrixXd result = Eigen::MatrixXd::Zero(m, n);
    if (!m || !n || !k)
        return result;
#if COSSERATSHELL_HAS_LAPACK
    const char ta = transposeLeft ? 'T' : 'N', tb = 'N';
    const int lda = a.outerStride(), ldb = b.outerStride();
    const double alpha = 1, beta = 0;
    dgemm_(&ta, &tb, &m, &n, &k, &alpha, a.data(), &lda, b.data(), &ldb,
           &beta, result.data(), &m);
#else
    if (transposeLeft)
        result.noalias() = a.transpose() * b;
    else
        result.noalias() = a * b;
#endif
    return result;
}

Eigen::MatrixXd denseGram(const Eigen::Ref<const Eigen::MatrixXd>& a)
{
    const int n = a.cols(), k = a.rows();
    Eigen::MatrixXd result = Eigen::MatrixXd::Zero(n, n);
    if (!n || !k)
        return result;
#if COSSERATSHELL_HAS_LAPACK
    const char lower = 'L', transpose = 'T';
    const int lda = a.outerStride();
    const double alpha = 1, beta = 0;
    dsyrk_(&lower, &transpose, &n, &k, &alpha, a.data(), &lda, &beta, result.data(), &n);
#else
    result.selfadjointView<Eigen::Lower>().rankUpdate(a.transpose());
#endif
    return Eigen::MatrixXd(result.selfadjointView<Eigen::Lower>());
}
}
