#pragma once
#include <sofa/component/linearsystem/matrixaccumulators/AssemblingMatrixAccumulator.h>
#include <sofa/linearalgebra/CompressedRowSparseMatrix.h>
#include <algorithm>

namespace sofa::component::linearsystem {
// Native accumulator with a contiguous-row fast path for MC's full 6x6 blocks.
// It retains SOFA's offsets/factors and normal insertion for a changing pattern.
// No raw storage pointer is cached; index hints are checked against the
// current row bounds and columns on every call, including after compression.
template<core::matrixaccumulator::Contribution c>
class MCBlockMatrixAccumulator : public AssemblingMatrixAccumulator<c> {
public:
    SOFA_CLASS(SOFA_TEMPLATE(MCBlockMatrixAccumulator,c), SOFA_TEMPLATE(AssemblingMatrixAccumulator,c));
    using Base=AssemblingMatrixAccumulator<c>;
    using Base::add;
protected:
    std::vector<int> nextSlot;
    void add(const core::matrixaccumulator::no_check_policy& policy, SignedIndex row, SignedIndex col,
             const type::Mat<6,6,double>& value) override {
        using CSR=linearalgebra::CompressedRowSparseMatrix<double>;
        auto* matrix=dynamic_cast<CSR*>(this->m_globalMatrix);
        if(!matrix){Base::add(policy,row,col,value);return;}
        row+=this->m_cachedPositionInGlobalMatrix[0];
        col+=this->m_cachedPositionInGlobalMatrix[1];
        const double factor=this->m_cachedFactor;
        if(nextSlot.size()!=static_cast<std::size_t>(matrix->rowSize()))nextSlot.assign(matrix->rowSize(),-1);
        for(int r=0;r<6;++r) {
            const auto target=row+r;
            typename CSR::Index ri=target;
            if(ri>=static_cast<typename CSR::Index>(matrix->rowIndex.size())||matrix->rowIndex[ri]!=target) {
                auto it=std::lower_bound(matrix->rowIndex.begin(),matrix->rowIndex.end(),target);
                ri=it==matrix->rowIndex.end()||*it!=target?-1:it-matrix->rowIndex.begin();
            }
            bool contiguous=false;
            typename CSR::Index slot=0;
            if(ri>=0) {
                const auto beginSlot=matrix->rowBegin[ri],endSlot=matrix->rowBegin[ri+1];
                const auto hint=nextSlot[target];
                // Validate the hint against this row and actual column indices
                // on every use, so pattern changes never reuse a stale slot.
                if(hint>=beginSlot&&hint+6<=endSlot&&matrix->colsIndex[hint]==col&&matrix->colsIndex[hint+5]==col+5) {
                    slot=hint;contiguous=true;
                } else {
                    auto begin=matrix->colsIndex.begin()+beginSlot;
                    auto end=matrix->colsIndex.begin()+endSlot;
                    auto it=std::lower_bound(begin,end,col);
                    if(end-it>=6&&*it==col&&*(it+5)==col+5) {
                        slot=it-matrix->colsIndex.begin();contiguous=true;
                    }
                }
            }
            nextSlot[target]=contiguous?slot+6:-1;
            if(contiguous)for(int k=0;k<6;++k)matrix->colsValue[slot+k]+=factor*value[r][k];
            else for(int k=0;k<6;++k)matrix->add(target,col+k,factor*value[r][k]);
        }
    }
};
}
