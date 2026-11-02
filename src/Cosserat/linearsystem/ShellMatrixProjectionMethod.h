#pragma once
#include <sofa/component/linearsystem/MatrixProjectionMethod.inl>
#include <algorithm>
#include <set>

namespace sofa::component::linearsystem
{
// Keep SOFA's Jacobian construction. For a state-pair block, its row and
// column ancestors are separate sets. A missing Jacobian is identity only
// for the independent state itself, never for an unrelated ancestor.
template<class Matrix>
class ShellMatrixProjectionMethod : public MatrixProjectionMethod<Matrix>
{
public:
    SOFA_CLASS(SOFA_TEMPLATE(ShellMatrixProjectionMethod,Matrix),
               SOFA_TEMPLATE(MatrixProjectionMethod,Matrix));
    using Base=MatrixProjectionMethod<Matrix>;
    using Pair=typename Base::PairMechanicalStates;
    using Block=typename Matrix::Block;
    ShellMatrixProjectionMethod() = default;
    explicit ShellMatrixProjectionMethod(const Pair& pair):Base(pair){}
protected:
    void projectMatrixToGlobalMatrix(const core::MechanicalParams* params,
        const simulation::MappingGraph& graph, Matrix* matrix,
        linearalgebra::BaseMatrix* output) override
    {
        matrix->compress();
        if(std::all_of(matrix->colsValue.begin(),matrix->colsValue.end(),
                       [](auto value){return value==Block(0);})) return;
        if(matrix->rowSize()!=matrix->colSize())
        {
            // Native sparse affected-DoF selection combines row and column
            // indices. For unequal state sizes, build valid full identities
            // for each side separately before using native JT propagation.
            if(!this->m_mappingJacobians || !this->d_areJacobiansConstant.getValue())
            {
                const auto jacobian=[&](core::behavior::BaseMechanicalState* state)
                {
                    Matrix mask;
                    const auto size=state->getMatrixSize();
                    mask.resize(size,size);
                    for(unsigned k=0;k<size;k+=state->getMatrixBlockSize()) mask.add(k,k,Block(1));
                    mask.compress();
                    return this->computeJacobiansFrom(state,params,graph,&mask);
                };
                const auto first=jacobian(this->l_mechanicalStates[0]);
                const auto second=jacobian(this->l_mechanicalStates[1]);
                this->m_mappingJacobians.emplace(
                    sofa::type::fixed_array<simulation::MappingJacobians<Matrix>,2>({first,second}));
            }
            computeMatrixProduct(graph,matrix,output);
            return;
        }
        Base::projectMatrixToGlobalMatrix(params,graph,matrix,output);
    }
    void computeMatrixProduct(const simulation::MappingGraph& graph, Matrix* matrix,
                              linearalgebra::BaseMatrix* output) override
    {
        matrix->compress();
        if (std::all_of(matrix->colsValue.begin(),matrix->colsValue.end(),
                        [](auto value){return value==Block(0);})) return;
        matrix->fullRows();
        const auto K=this->makeEigenMap(*matrix);
        auto* rowState=this->l_mechanicalStates[0];
        auto* colState=this->l_mechanicalStates[1];
        const auto rows=graph.getTopMostMechanicalStates(rowState);
        const auto cols=graph.getTopMostMechanicalStates(colState);
        const std::set<core::behavior::BaseMechanicalState*> uniqueRows(rows.begin(),rows.end());
        const std::set<core::behavior::BaseMechanicalState*> uniqueCols(cols.begin(),cols.end());
        for(auto* a:uniqueRows) for(auto* b:uniqueCols)
        {
            const sofa::type::fixed_array<std::shared_ptr<Matrix>,2> J({
                (*this->m_mappingJacobians)[0].getJacobianFrom(a),
                (*this->m_mappingJacobians)[1].getJacobianFrom(b)});
            if ((!J[0] && a!=rowState) || (!J[1] && b!=colState)) continue;
            Eigen::SparseMatrix<Block,Eigen::RowMajor> projected;
            this->computeProjection(K,J,projected);
            const auto offset=graph.getPositionInGlobalMatrix(a,b);
            if(projected.rows()!=a->getMatrixSize() || projected.cols()!=b->getMatrixSize())
            {
                msg_error()<<"Inconsistent projected state-pair block dimensions";
                continue;
            }
            for(int row=0;row<projected.outerSize();++row)
                for(typename Eigen::SparseMatrix<Block,Eigen::RowMajor>::InnerIterator it(projected,row);it;++it)
                    if(it.value()!=Block(0)) output->add(offset[0]+it.row(),offset[1]+it.col(),it.value());
        }
    }
};
}
