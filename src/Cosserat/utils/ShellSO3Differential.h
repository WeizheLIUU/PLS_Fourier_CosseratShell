/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/utils/ShellKinematics.h>

#include <cmath>

namespace Cosserat::shell {

inline bool isExactlyZero(const Vec3d &v)
{
	return v[0] == 0.0 && v[1] == 0.0 && v[2] == 0.0;
}

inline Mat3d so3RightJacobian(const Vec3d &w)
{
	const double theta = w.norm();
	const Mat3d W = hat3(w);
	if (theta < 1e-10)
		return Mat3d::Identity() - 0.5 * W + (1.0 / 6.0) * W * W;
	const double A = (1.0 - std::cos(theta)) / (theta * theta);
	const double B = (theta - std::sin(theta)) / (theta * theta * theta);
	return Mat3d::Identity() - A * W + B * W * W;
}

inline Mat3d so3RightJacobianInv(const Vec3d &w)
{
	const double theta = w.norm();
	const Mat3d W = hat3(w);
	if (theta < 1e-10)
		return Mat3d::Identity() + 0.5 * W + (1.0 / 12.0) * W * W;
	const double cosine = std::cos(theta);
	const double sine = std::sin(theta);
	const double coefficient = 1.0 / (theta * theta)
						 - (1.0 + cosine) / (2.0 * theta * sine);
	return Mat3d::Identity() + 0.5 * W + coefficient * W * W;
}

struct SO3RightJacobianDerivativeCache {
	Mat3d W = Mat3d::Zero();
	Mat3d W2 = Mat3d::Zero();
	Vec3d unit = Vec3d::Zero();
	double theta = 0.0;
	double A = 0.0;
	double B = 0.0;
	double dAOverDtheta = 0.0;
	double dBOverDtheta = 0.0;
	double inverseCoefficient = 0.0;
	double dInverseCoefficientOverDtheta = 0.0;
	bool small = true;
};

inline SO3RightJacobianDerivativeCache makeSO3RightJacobianDerivativeCache(const Vec3d &w)
{
	SO3RightJacobianDerivativeCache cache;
	cache.W = hat3(w);
	cache.W2 = cache.W * cache.W;
	cache.theta = w.norm();
	cache.small = cache.theta < 1e-8;
	if (cache.small)
		return cache;

	const double theta = cache.theta;
	const double theta2 = theta * theta;
	const double theta3 = theta2 * theta;
	const double theta4 = theta2 * theta2;
	const double cosine = std::cos(theta);
	const double sine = std::sin(theta);
	cache.unit = w / theta;
	cache.A = (1.0 - cosine) / theta2;
	cache.B = (theta - sine) / theta3;
	cache.dAOverDtheta = (theta * sine - 2.0 * (1.0 - cosine)) / theta3;
	cache.dBOverDtheta = (theta * (1.0 - cosine) - 3.0 * (theta - sine)) / theta4;

	cache.inverseCoefficient = 1.0 / theta2 - (1.0 + cosine) / (2.0 * theta * sine);
	const double numerator = 1.0 + cosine;
	const double denominator = 2.0 * theta * sine;
	const double dNumerator = -sine;
	const double dDenominator = 2.0 * (sine + theta * cosine);
	const double derivative = (dNumerator * denominator - numerator * dDenominator)
						  / (denominator * denominator);
	cache.dInverseCoefficientOverDtheta = -2.0 / theta3 - derivative;
	return cache;
}

inline Mat3d dRightJacobianSO3Cached(const SO3RightJacobianDerivativeCache &cache, const Vec3d &dw)
{
	if (isExactlyZero(dw))
		return Mat3d::Zero();
	const Mat3d dW = hat3(dw);
	if (cache.small)
		return -0.5 * dW + (1.0 / 6.0) * (cache.W * dW + dW * cache.W);
	const double dTheta = cache.unit.dot(dw);
	return -(cache.dAOverDtheta * dTheta) * cache.W - cache.A * dW
		 + (cache.dBOverDtheta * dTheta) * cache.W2
		 + cache.B * (cache.W * dW + dW * cache.W);
}

inline Mat3d dRightJacobianInvSO3Cached(const SO3RightJacobianDerivativeCache &cache, const Vec3d &dw)
{
	if (isExactlyZero(dw))
		return Mat3d::Zero();
	const Mat3d dW = hat3(dw);
	if (cache.small)
		return 0.5 * dW + (1.0 / 12.0) * (cache.W * dW + dW * cache.W);
	const double dTheta = cache.unit.dot(dw);
	return 0.5 * dW + (cache.dInverseCoefficientOverDtheta * dTheta) * cache.W2
		 + cache.inverseCoefficient * (cache.W * dW + dW * cache.W);
}

} // namespace Cosserat::shell
