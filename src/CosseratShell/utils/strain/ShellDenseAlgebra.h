#pragma once
#include <CosseratShell/config.h>
#include <Eigen/Core>

namespace CosseratShell::shell
{
// BLAS where available, identical Eigen algebra otherwise. Both retain every
// entry and use the caller's thread policy (no process-global thread changes).
SOFA_COSSERATSHELL_API Eigen::MatrixXd denseProduct(
    const Eigen::Ref<const Eigen::MatrixXd>& a,
    const Eigen::Ref<const Eigen::MatrixXd>& b, bool transposeLeft = false);
SOFA_COSSERATSHELL_API Eigen::MatrixXd denseGram(const Eigen::Ref<const Eigen::MatrixXd>& a);
}
