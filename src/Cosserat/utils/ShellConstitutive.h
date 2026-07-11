/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/utils/ShellKinematics.h>

namespace Cosserat::shell {

using Mat12d = Eigen::Matrix<double, 12, 12>;

inline Mat12d makeShellMaterialMatrix(const double youngModulus,
									  const double poissonRatio,
									  const double thickness,
									  const double shearCorrection,
									  const double drillingCorrection)
{
	const double shearModulus = youngModulus / (2.0 * (1.0 + poissonRatio));
	const double membraneScale = youngModulus * thickness / (1.0 - poissonRatio * poissonRatio);
	const double bendingScale = youngModulus * thickness * thickness * thickness
								  / (12.0 * (1.0 - poissonRatio * poissonRatio));

	Eigen::Matrix<double, 4, 4> membrane = Eigen::Matrix<double, 4, 4>::Zero();
	membrane.diagonal() << 1.0, 1.0, 0.5 * (1.0 - poissonRatio), drillingCorrection * 0.5 * (1.0 - poissonRatio);
	membrane *= membraneScale;
	membrane(0, 1) = membrane(1, 0) = membraneScale * poissonRatio;

	Eigen::Matrix<double, 4, 4> bending = Eigen::Matrix<double, 4, 4>::Zero();
	bending.diagonal() << 1.0, 1.0, 0.5 * (1.0 - poissonRatio), drillingCorrection * 0.5 * (1.0 - poissonRatio);
	bending *= bendingScale;
	bending(0, 1) = bending(1, 0) = bendingScale * poissonRatio;

	const Eigen::Matrix2d shear = shearCorrection * shearModulus * thickness * Eigen::Matrix2d::Identity();
	const Eigen::Matrix2d drilling = drillingCorrection * bendingScale * (1.0 - poissonRatio)
								 * Eigen::Matrix2d::Identity();

	Eigen::Matrix<double, 4, 12> membraneSelector = Eigen::Matrix<double, 4, 12>::Zero();
	membraneSelector(0, 3) = 1.0;
	membraneSelector(1, 10) = 1.0;
	membraneSelector(2, 4) = membraneSelector(2, 9) = 1.0;
	membraneSelector(3, 4) = 1.0;
	membraneSelector(3, 9) = -1.0;

	Eigen::Matrix<double, 4, 12> bendingSelector = Eigen::Matrix<double, 4, 12>::Zero();
	bendingSelector(0, 1) = -1.0;
	bendingSelector(1, 6) = 1.0;
	bendingSelector(2, 0) = 1.0;
	bendingSelector(2, 7) = -1.0;
	bendingSelector(3, 0) = bendingSelector(3, 7) = 1.0;

	Eigen::Matrix<double, 2, 12> shearSelector = Eigen::Matrix<double, 2, 12>::Zero();
	shearSelector(0, 5) = 1.0;
	shearSelector(1, 11) = 1.0;

	Eigen::Matrix<double, 2, 12> drillingSelector = Eigen::Matrix<double, 2, 12>::Zero();
	drillingSelector(0, 2) = 1.0;
	drillingSelector(1, 8) = 1.0;

	const Mat12d H = membraneSelector.transpose() * membrane * membraneSelector
					  + bendingSelector.transpose() * bending * bendingSelector
					  + shearSelector.transpose() * shear * shearSelector
					  + drillingSelector.transpose() * drilling * drillingSelector;
	return 0.5 * (H + H.transpose());
}

} // namespace Cosserat::shell
