/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                         *
 *                                                                            *
 * This library is free software; you can redistribute it and/or modify it    *
 * under the terms of the GNU Lesser General Public License as published by   *
 * the Free Software Foundation; either version 2.1 of the License, or        *
 * (at your option) any later version.                                        *
 ******************************************************************************/
#include <Cosserat/linearsystem/CosseratMatrixLinearSystem.h>

#include <sofa/core/ObjectFactory.h>
#include <sofa/core/behavior/BaseMechanicalState.h>
#include <sofa/core/objectmodel/SPtr.h>

#include <Eigen/Sparse>

#include <limits>
#include <memory>
#include <set>
#include <utility>
#include <vector>

namespace Cosserat::linearsystem {

namespace {

using EigenSparseMatrix = Eigen::SparseMatrix<typename ScalarMatrix::Block, Eigen::RowMajor>;

void addToGlobalMatrix(sofa::linearalgebra::BaseMatrix *globalMatrix,
					   const EigenSparseMatrix &projectedMatrix,
					   const sofa::type::Vec2u &position)
{
	for (int outer = 0; outer < projectedMatrix.outerSize(); ++outer) {
		for (EigenSparseMatrix::InnerIterator entry(projectedMatrix, outer); entry; ++entry) {
			globalMatrix->add(entry.row() + position[0],
						  entry.col() + position[1],
						  entry.value());
		}
	}
}

} // namespace

CosseratMatrixProjectionMethod::CosseratMatrixProjectionMethod() = default;

CosseratMatrixProjectionMethod::CosseratMatrixProjectionMethod(
	const PairMechanicalStates &states)
	: ProjectionBase(states)
{
}

void CosseratMatrixProjectionMethod::computeMatrixProduct(
	const sofa::simulation::MappingGraph &mappingGraph,
	ScalarMatrix *matrixToProject,
	sofa::linearalgebra::BaseMatrix *globalMatrix)
{
	if (matrixToProject == nullptr || matrixToProject->rows() == 0 ||
		matrixToProject->cols() == 0) {
		return;
	}
	if (matrixToProject->getColsValue().empty() && matrixToProject->btemp.empty()) {
		return;
	}

	matrixToProject->fullRows();
	const auto matrixMap = this->makeEigenMap(*matrixToProject);
	const auto statePair = sofa::type::fixed_array<sofa::core::behavior::BaseMechanicalState *, 2>({
		this->l_mechanicalStates[0], this->l_mechanicalStates[1]});

	msg_error_when(sofa::Size(matrixToProject->rows()) != statePair[0]->getMatrixSize(),
				   "CosseratMatrixProjectionMethod")
		<< "[K] incompatible row count " << matrixToProject->rows() << " instead of "
		<< statePair[0]->getMatrixSize();
	msg_error_when(sofa::Size(matrixToProject->cols()) != statePair[1]->getMatrixSize(),
				   "CosseratMatrixProjectionMethod")
		<< "[K] incompatible column count " << matrixToProject->cols() << " instead of "
		<< statePair[1]->getMatrixSize();

	const auto firstInputs = mappingGraph.getTopMostMechanicalStates(statePair[0]);
	const auto secondInputs = mappingGraph.getTopMostMechanicalStates(statePair[1]);
	std::set<sofa::core::behavior::BaseMechanicalState *> inputs;
	inputs.insert(firstInputs.begin(), firstInputs.end());
	inputs.insert(secondInputs.begin(), secondInputs.end());

	using StatePair = std::pair<sofa::core::behavior::BaseMechanicalState *,
								sofa::core::behavior::BaseMechanicalState *>;
	std::set<StatePair> uniquePairs;
	for (auto *first : inputs) {
		for (auto *second : inputs) {
			uniquePairs.emplace(first, second);
		}
	}

	struct RightProjection {
		std::shared_ptr<ScalarMatrix> jacobian;
		EigenSparseMatrix matrixTimesJacobian;
	};
	std::vector<RightProjection> rightProjections;

	const auto findOrCreateRightProjection =
		[&](const std::shared_ptr<ScalarMatrix> &rightJacobian) -> std::size_t {
		if (!rightJacobian) {
			return std::numeric_limits<std::size_t>::max();
		}
		for (std::size_t index = 0; index < rightProjections.size(); ++index) {
			if (rightProjections[index].jacobian.get() == rightJacobian.get()) {
				return index;
			}
		}
		const auto rightMap = this->makeEigenMap(*rightJacobian);
		rightProjections.push_back({rightJacobian, matrixMap * rightMap});
		return rightProjections.size() - 1;
	};

	const auto &mappingJacobians = *this->m_mappingJacobians;
	for (const auto &[first, second] : uniquePairs) {
		const auto leftJacobian = mappingJacobians[0].getJacobianFrom(first);
		const auto rightJacobian = mappingJacobians[1].getJacobianFrom(second);

		if (leftJacobian) {
			msg_error_when(sofa::Size(leftJacobian->rows()) != statePair[0]->getMatrixSize(),
						   "CosseratMatrixProjectionMethod")
				<< "[J0] incompatible row count";
			msg_error_when(sofa::Size(leftJacobian->cols()) != first->getMatrixSize(),
						   "CosseratMatrixProjectionMethod")
				<< "[J0] incompatible column count";
		}
		if (rightJacobian) {
			msg_error_when(sofa::Size(rightJacobian->rows()) != statePair[1]->getMatrixSize(),
						   "CosseratMatrixProjectionMethod")
				<< "[J1] incompatible row count";
			msg_error_when(sofa::Size(rightJacobian->cols()) != second->getMatrixSize(),
						   "CosseratMatrixProjectionMethod")
				<< "[J1] incompatible column count";
		}

		EigenSparseMatrix projected;
		if (leftJacobian && rightJacobian) {
			const auto leftMap = this->makeEigenMap(*leftJacobian);
			const std::size_t rightIndex = findOrCreateRightProjection(rightJacobian);
			projected = leftMap.transpose() * rightProjections[rightIndex].matrixTimesJacobian;
		} else if (leftJacobian) {
			const auto leftMap = this->makeEigenMap(*leftJacobian);
			projected = leftMap.transpose() * matrixMap;
		} else if (rightJacobian) {
			const std::size_t rightIndex = findOrCreateRightProjection(rightJacobian);
			projected = rightProjections[rightIndex].matrixTimesJacobian;
		} else {
			projected = matrixMap;
		}

		addToGlobalMatrix(globalMatrix, projected,
						  mappingGraph.getPositionInGlobalMatrix(first, second));
	}
}

typename sofa::component::linearsystem::BaseMatrixProjectionMethod<ScalarMatrix>::SPtr
CosseratMatrixLinearSystem::createMatrixMapping(const PairMechanicalStates &pair)
{
	return sofa::core::objectmodel::New<CosseratMatrixProjectionMethod>(pair);
}

} // namespace Cosserat::linearsystem

namespace Cosserat {

void registerCosseratMatrixLinearSystem(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData(
			"SOFA assembled scalar sparse system with deterministic cached mapped-matrix projection.")
			.add<linearsystem::CosseratMatrixLinearSystem>());
}

} // namespace Cosserat
