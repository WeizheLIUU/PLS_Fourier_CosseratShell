#include <CosseratShell/mapping/CompatibleShellMapping.h>
#include <CosseratShell/mapping/ShellCentroidBodyMapping.h>
#include <CosseratShell/linearsystem/ShellMatrixProjectionMethod.h>
#include <sofa/component/linearsystem/MatrixProjectionMethod.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/core/Multi2Mapping.inl>
#include <algorithm>

namespace CosseratShell
{
using CompatibleProjectionMatrix = sofa::linearalgebra::CompressedRowSparseMatrix<SReal>;
using CompatibleProjectionBase = sofa::component::linearsystem::ShellMatrixProjectionMethod<CompatibleProjectionMatrix>;
// Standard SOFA matrix-projection extension. The constitutive, mass, damping,
// integrator and constraint components continue to assemble their own matrices.
class SOFA_COSSERATSHELL_API CompatibleShellMatrixProjection final : public CompatibleProjectionBase
{
  public:
    SOFA_CLASS(CompatibleShellMatrixProjection, CompatibleProjectionBase);
    sofa::SingleLink<CompatibleShellMatrixProjection, CompatibleShellMapping,
                     sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
        l_mapping;
    sofa::SingleLink<CompatibleShellMatrixProjection, sofa::core::BaseMapping,
                     sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
        l_child;
    sofa::Data<unsigned> d_calls, d_fallbackCalls, d_zeroCalls;
    CompatibleShellMatrixProjection()
        : l_mapping(initLink("mapping",
                             "Direct Compatible quadrature mapping to independent strain/base states")),
          l_child(initLink("childMapping", "Optional direct RigidMapping on a single material curve")),
          d_calls(
              initData(&d_calls, 0u, "optimizedCalls", "Number of exact curve-local projections")),
          d_fallbackCalls(
              initData(&d_fallbackCalls, 0u, "fallbackCalls", "Number of general SOFA projections")),
          d_zeroCalls(initData(&d_zeroCalls, 0u, "zeroMatrixCalls",
                              "Exactly zero local matrices requiring no projection"))
    {
    }
    void init() override
    {
        if (!l_mapping.get())
        {
            d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
            msg_error() << "Requires Compatible frame mapping";
            return;
        }
        auto* state = dynamic_cast<sofa::core::behavior::BaseMechanicalState*>(
            l_mapping.get()->getToModels()[0].get());
        if (auto* child = l_child.get())
        {
            if (child->getClassName() != "RigidMapping" || child->getFrom().size() != 1 ||
                child->getFrom()[0] != state || child->getTo().size() != 1)
            {
                d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
                msg_error() << "childMapping must be a direct RigidMapping of these Compatible frames";
                return;
            }
            state = dynamic_cast<sofa::core::behavior::BaseMechanicalState*>(child->getTo()[0]);
        }
        setPairStates({state, state});
        CompatibleProjectionBase::init();
    }
    void projectMatrixToGlobalMatrix(const sofa::core::MechanicalParams* params,
                                     const sofa::simulation::MappingGraph& graph,
                                     CompatibleProjectionMatrix* input,
                                     sofa::linearalgebra::BaseMatrix* output) override
    {
        // SOFA keeps matrix contributors for mapped states even when they have
        // no local mass/stiffness, or an inactive cable has zero force. Their
        // stored sparsity is not evidence of a nonzero operator. J^T 0 J is
        // exactly zero for every mapping chain: avoid constructing dense global
        // zeros and inserting them into the system. No numerical tolerance.
        input->compress();
        if (std::all_of(input->colsValue.begin(), input->colsValue.end(),
                        [](SReal value) { return value == SReal(0); }))
        {
            d_zeroCalls.setValue(d_zeroCalls.getValue() + 1);
            return;
        }
        auto* map = l_mapping.get();
        auto* q = dynamic_cast<sofa::core::behavior::BaseMechanicalState*>(
            map->getFromModels1()[0].get());
        auto* b = dynamic_cast<sofa::core::behavior::BaseMechanicalState*>(
            map->getFromModels2()[0].get());
        // Upstream or downstream mapping chains, and point couplings, use
        // SOFA's general projection. Never drop an unsupported matrix entry.
        auto fallback = [&]
        {
            d_fallbackCalls.setValue(d_fallbackCalls.getValue() + 1);
            CompatibleProjectionBase::projectMatrixToGlobalMatrix(params, graph, input, output);
        };
        const auto& main = graph.getMainMechanicalStates();
        auto* globalBase = b;
        ShellCentroidBodyMapping* centroid = nullptr;
        if (std::find(main.begin(), main.end(), b) == main.end())
        {
            centroid = b->getContext()->get<ShellCentroidBodyMapping>();
            if (centroid && dynamic_cast<sofa::core::behavior::BaseMechanicalState*>(centroid->getFromModels1()[0].get())==q &&
                dynamic_cast<sofa::core::behavior::BaseMechanicalState*>(centroid->getToModels()[0].get())==b)
                globalBase = dynamic_cast<sofa::core::behavior::BaseMechanicalState*>(centroid->getFromModels2()[0].get());
            else centroid = nullptr;
        }
        if (std::find(main.begin(), main.end(), q) == main.end() ||
            std::find(main.begin(), main.end(), globalBase) == main.end())
        {
            fallback();
            return;
        }
        if (input->rowSize() != input->colSize())
        {
            fallback();
            return;
        }
        CompatibleShellMapping::Matrix matrix;
        if (auto* child = l_child.get())
        {
            const auto* jacobians = child->getJs();
            if (!jacobians || jacobians->size() != 1 ||
                (*jacobians)[0]->rowSize() != input->rowSize())
            {
                fallback();
                return;
            }
            const auto* source = (*jacobians)[0];
            Eigen::MatrixXd j(source->rowSize(), source->colSize());
            Eigen::MatrixXd h(input->rowSize(), input->colSize());
            for (int i = 0; i < j.rows(); ++i)
                for (int k = 0; k < j.cols(); ++k)
                    j(i, k) = source->element(i, k);
            for (int i = 0; i < h.rows(); ++i)
                for (int k = 0; k < h.cols(); ++k)
                    h(i, k) = input->element(i, k);
            matrix = map->projectSingleCurveChild(j, h);
            if (!matrix.size())
            {
                fallback();
                return;
            }
        }
        else
        {
        if (input->rowSize() != static_cast<int>(6 * map->getToModels()[0]->getSize()))
        {
            fallback();
            return;
        }
        input->compress();
        std::vector<shell::Mat6d> blocks(input->rowSize() / 6, shell::Mat6d::Zero());
        for (unsigned r = 0; r < input->rowIndex.size(); ++r)
            for (auto e = input->rowBegin[r]; e < input->rowBegin[r + 1]; ++e)
            {
                const auto i = input->rowIndex[r], j = input->colsIndex[e];
                const double v = input->colsValue[e];
                if (i / 6 != j / 6 && v != 0)
                {
                    fallback();
                    return;
                }
                if (i / 6 == j / 6)
                    blocks[i / 6](i % 6, j % 6) += v;
            }
        matrix = map->projectPointBlocks(blocks);
        }
        if (centroid)
        {
            // Exact chain rule for b=b(q,c): T^T A T. Only its final six
            // rows differ from identity; use low-rank block products instead
            // of expanding all physical quadrature Jacobians through SOFA.
            const unsigned n=q->getMatrixSize();
            const auto& jq=centroid->primaryJacobian();
            const auto& jb=centroid->centerJacobian();
            const auto h=matrix.bottomRightCorner(6,6).eval();
            const auto qb=matrix.topRightCorner(n,6).eval();
            const auto bq=matrix.bottomLeftCorner(6,n).eval();
            CompatibleShellMapping::Matrix transformed(n+6,n+6);
            transformed.topLeftCorner(n,n)=matrix.topLeftCorner(n,n)+qb*jq+jq.transpose()*bq+jq.transpose()*h*jq;
            transformed.topRightCorner(n,6)=(qb+jq.transpose()*h)*jb;
            transformed.bottomLeftCorner(6,n)=jb.transpose()*(bq+h*jq);
            transformed.bottomRightCorner(6,6)=jb.transpose()*h*jb;
            matrix.swap(transformed);
        }
        d_calls.setValue(d_calls.getValue() + 1);
        const unsigned n = q->getMatrixSize();
        const std::array<sofa::core::behavior::BaseMechanicalState*, 2> states{q, globalBase};
        auto* sparseOutput = dynamic_cast<CompatibleProjectionMatrix*>(output);
        if (sparseOutput)
            sparseOutput->compress();
        // Elastic assembly already creates the dense primary-state block.
        // Reuse each verified contiguous CSR row rather than searching it
        // once per scalar. Missing structure still uses SOFA's public add.
        const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> rowMatrix = matrix;
        for (unsigned a = 0; a < 2; ++a)
            for (unsigned c = 0; c < 2; ++c)
            {
                const auto position = graph.getPositionInGlobalMatrix(states[a], states[c]);
                const unsigned rows = a ? 6 : n, cols = c ? 6 : n, ra = a ? n : 0, ca = c ? n : 0;
                if (sparseOutput)
                {
                    for (unsigned i = 0; i < rows; ++i)
                    {
                        const auto globalRow = position[0] + i, globalCol = position[1];
                        const auto row = std::lower_bound(sparseOutput->rowIndex.begin(),
                                                         sparseOutput->rowIndex.end(), globalRow);
                        bool contiguous = false;
                        unsigned begin = 0;
                        if (row != sparseOutput->rowIndex.end() && *row == globalRow)
                        {
                            const auto index = row - sparseOutput->rowIndex.begin();
                            const auto first = sparseOutput->rowBegin[index];
                            const auto end = sparseOutput->rowBegin[index + 1];
                            const auto found = std::lower_bound(sparseOutput->colsIndex.begin() + first,
                                                               sparseOutput->colsIndex.begin() + end,
                                                               globalCol);
                            begin = found - sparseOutput->colsIndex.begin();
                            contiguous = begin + cols <= unsigned(end);
                            for (unsigned j = 0; contiguous && j < cols; ++j)
                                contiguous = sparseOutput->colsIndex[begin + j] == globalCol + j;
                        }
                        if (contiguous)
                            for (unsigned j = 0; j < cols; ++j)
                                sparseOutput->colsValue[begin + j] += rowMatrix(ra + i, ca + j);
                        else
                            for (unsigned j = 0; j < cols; ++j)
                                sparseOutput->add(globalRow, globalCol + j, rowMatrix(ra + i, ca + j));
                    }
                    continue;
                }
                for (unsigned i = 0; i < rows; i += 6)
                    for (unsigned j = 0; j < cols; j += 6)
                    {
                        sofa::type::Mat6x6d block;
                        for (unsigned r = 0; r < 6; ++r)
                            for (unsigned s = 0; s < 6; ++s)
                                block[r][s] = matrix(ra + i + r, ca + j + s);
                        output->add(position[0] + i, position[1] + j, block);
                    }
            }
    }
};
void registerCompatibleShellMatrixProjection(sofa::core::ObjectFactory* f)
{
    f->registerObjects(
        sofa::core::ObjectRegistrationData("Exact curve-local Compatible block and rigid-child projection; "
                                           "general SOFA fallback for unsupported mapping graphs.")
            .add<CompatibleShellMatrixProjection>());
}
} // namespace CosseratShell
