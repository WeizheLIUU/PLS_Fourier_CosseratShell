#pragma once
#include <CosseratShell/config.h>
#include <sofa/component/linearsolver/iterative/MatrixLinearSolver.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/linearalgebra/CompressedRowSparseMatrix.h>
#include <sofa/linearalgebra/FullVector.h>
#include <Eigen/Cholesky>

namespace CosseratShell {

// Exact dense Cholesky on the native SOFA sparse assembly interface.
// The registered name is retained for existing scene links. No LU, band,
// strip, or alternative block factorization is provided.
class SOFA_COSSERATSHELL_API CosseratBlockCholeskySolver final
    : public sofa::component::linearsolver::MatrixLinearSolver<
        sofa::linearalgebra::CompressedRowSparseMatrix<SReal>,
        sofa::linearalgebra::FullVector<SReal>> {
public:
    using Matrix = sofa::linearalgebra::CompressedRowSparseMatrix<SReal>;
    using Vector = sofa::linearalgebra::FullVector<SReal>;
    using Inherit = sofa::component::linearsolver::MatrixLinearSolver<Matrix, Vector>;
    SOFA_CLASS(CosseratBlockCholeskySolver, Inherit);
    CosseratBlockCholeskySolver();
    void invert(Matrix& matrix) override;
    void solve(Matrix& matrix, Vector& solution, Vector& rhs) override;
    // Preserve SOFA's existing rigid-mapping compatibility path: its local
    // geometric term can be nonsymmetric even when the assembled operator is
    // symmetric. invert() checks the complete matrix before Cholesky.
    bool supportNonSymmetricSystem() const override { return true; }
private:
    int m_systemSize = 0;
    bool m_ready = false;
    sofa::Data<bool> d_usedDense;
    sofa::Data<SReal> d_maxRelativeResidual;
    sofa::Data<unsigned> d_nonzeroRhsSolves;
    Eigen::MatrixXd m_denseValues, m_denseOriginal;
    Eigen::LLT<Eigen::MatrixXd> m_denseLLT;
};
void registerCosseratBlockCholeskySolver(sofa::core::ObjectFactory* factory);
}
