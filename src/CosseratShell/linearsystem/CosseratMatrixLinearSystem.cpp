#include <CosseratShell/linearsystem/CosseratMatrixLinearSystem.inl>
#include <sofa/core/ObjectFactory.h>
namespace sofa::component::linearsystem {
template class SOFA_COSSERATSHELL_API CosseratMatrixLinearSystem<sofa::linearalgebra::CompressedRowSparseMatrix<SReal>, sofa::linearalgebra::FullVector<SReal>>;
}
namespace CosseratShell {
void registerCosseratMatrixLinearSystem(sofa::core::ObjectFactory* factory) {
    using namespace sofa::component::linearsystem;
    factory->registerObjects(sofa::core::ObjectRegistrationData("Shell state-pair mass assembly on upstream SOFA.")
      .add<CosseratMatrixLinearSystem<sofa::linearalgebra::CompressedRowSparseMatrix<SReal>, sofa::linearalgebra::FullVector<SReal>>>(true));
}
}
