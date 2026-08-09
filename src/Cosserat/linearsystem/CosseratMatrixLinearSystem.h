/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                         *
 *                                                                            *
 * This library is free software; you can redistribute it and/or modify it    *
 * under the terms of the GNU Lesser General Public License as published by   *
 * the Free Software Foundation; either version 2.1 of the License, or        *
 * (at your option) any later version.                                        *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/component/linearsystem/MatrixLinearSystem.h>
#include <sofa/component/linearsystem/MatrixProjectionMethod.h>
#include <sofa/linearalgebra/CompressedRowSparseMatrix.h>
#include <sofa/linearalgebra/FullVector.h>

namespace Cosserat::linearsystem {

using ScalarMatrix = sofa::linearalgebra::CompressedRowSparseMatrix<SReal>;
using ScalarVector = sofa::linearalgebra::FullVector<SReal>;
using ProjectionBase = sofa::component::linearsystem::MatrixProjectionMethod<ScalarMatrix>;
using LinearSystemBase = sofa::component::linearsystem::MatrixLinearSystem<ScalarMatrix, ScalarVector>;

/**
 * Deterministic J^T K J projection that reuses identical K J products within
 * one assembly call. Matrix blocks are accumulated in the same order as in
 * SOFA's standard MatrixProjectionMethod.
 */
class SOFA_COSSERAT_API CosseratMatrixProjectionMethod final : public ProjectionBase {
public:
	SOFA_CLASS(CosseratMatrixProjectionMethod,
			   SOFA_TEMPLATE(sofa::component::linearsystem::MatrixProjectionMethod, ScalarMatrix));

	using PairMechanicalStates = typename ProjectionBase::PairMechanicalStates;

	CosseratMatrixProjectionMethod();
	explicit CosseratMatrixProjectionMethod(const PairMechanicalStates &states);

protected:
	void computeMatrixProduct(const sofa::simulation::MappingGraph &mappingGraph,
						  ScalarMatrix *matrixToProject,
						  sofa::linearalgebra::BaseMatrix *globalMatrix) override;
};

/**
 * Standard SOFA assembled linear system using the deterministic cached
 * projection above. The assembled matrix is passed unchanged to EigenSparseLU.
 */
class SOFA_COSSERAT_API CosseratMatrixLinearSystem final : public LinearSystemBase {
public:
	SOFA_CLASS(CosseratMatrixLinearSystem,
			   SOFA_TEMPLATE2(sofa::component::linearsystem::MatrixLinearSystem,
						  ScalarMatrix, ScalarVector));

	CosseratMatrixLinearSystem() = default;

protected:
	typename sofa::component::linearsystem::BaseMatrixProjectionMethod<ScalarMatrix>::SPtr
	createMatrixMapping(const PairMechanicalStates &pair) override;
};

} // namespace Cosserat::linearsystem
