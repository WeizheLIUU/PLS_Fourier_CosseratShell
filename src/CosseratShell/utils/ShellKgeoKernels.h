/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <CosseratShell/utils/ShellAssemblyCommon.h>

#include <array>
#include <cmath>

namespace CosseratShell::shell::kgeo {

struct Coefficient {
	double value = 0.0;
	double first = 0.0;
	double second = 0.0;
};

using Coefficients = std::array<Coefficient, 5>;

namespace detail {

// A fixed-size scalar second-order jet.  The explicit coefficient branch
// below differentiates with respect to theta; conversion to t=theta^2 is
// performed only after all scalar formulas have been evaluated.
struct ScalarJet2 {
	double value = 0.0;
	double first = 0.0;
	double second = 0.0;
};

inline ScalarJet2 makeJet(const double value,
	const double first = 0.0,
	const double second = 0.0)
{
	return ScalarJet2{value, first, second};
}

inline ScalarJet2 operator+(const ScalarJet2 &a, const ScalarJet2 &b)
{
	return makeJet(a.value + b.value, a.first + b.first, a.second + b.second);
}

inline ScalarJet2 operator-(const ScalarJet2 &a, const ScalarJet2 &b)
{
	return makeJet(a.value - b.value, a.first - b.first, a.second - b.second);
}

inline ScalarJet2 operator-(const ScalarJet2 &a)
{
	return makeJet(-a.value, -a.first, -a.second);
}

inline ScalarJet2 operator-(const double a, const ScalarJet2 &b)
{
	return makeJet(a - b.value, -b.first, -b.second);
}

inline ScalarJet2 operator*(const ScalarJet2 &a, const ScalarJet2 &b)
{
	return makeJet(a.value * b.value,
		a.first * b.value + a.value * b.first,
		a.second * b.value + 2.0 * a.first * b.first + a.value * b.second);
}

inline ScalarJet2 operator*(const ScalarJet2 &a, const double b)
{
	return makeJet(a.value * b, a.first * b, a.second * b);
}

inline ScalarJet2 operator*(const double a, const ScalarJet2 &b)
{
	return b * a;
}

inline ScalarJet2 reciprocal(const ScalarJet2 &a)
{
	const double inverse = 1.0 / a.value;
	return makeJet(inverse,
		-a.first * inverse * inverse,
		2.0 * a.first * a.first * inverse * inverse * inverse
			- a.second * inverse * inverse);
}

inline ScalarJet2 operator/(const ScalarJet2 &a, const ScalarJet2 &b)
{
	return a * reciprocal(b);
}

inline ScalarJet2 operator/(const ScalarJet2 &a, const double b)
{
	return a * (1.0 / b);
}

inline ScalarJet2 jetSin(const ScalarJet2 &a)
{
	const double sine = std::sin(a.value);
	const double cosine = std::cos(a.value);
	return makeJet(sine,
		cosine * a.first,
		cosine * a.second - sine * a.first * a.first);
}

inline ScalarJet2 jetCos(const ScalarJet2 &a)
{
	const double sine = std::sin(a.value);
	const double cosine = std::cos(a.value);
	return makeJet(cosine,
		-sine * a.first,
		-sine * a.second - cosine * a.first * a.first);
}

inline Coefficient thetaJetToT(const ScalarJet2 &coefficient, const double theta)
{
	const double thetaSquared = theta * theta;
	return Coefficient{
		coefficient.value,
		coefficient.first / (2.0 * theta),
		(coefficient.second - coefficient.first / theta) / (4.0 * thetaSquared)};
}

inline Coefficient evaluateTaylorPolynomial(const std::array<long double, 15> &terms,
	const double t)
{
	long double value = terms[14];
	long double first = 0.0L;
	long double second = 0.0L;
	for (int j = 13; j >= 0; --j) {
		second = second * static_cast<long double>(t) + 2.0L * first;
		first = first * static_cast<long double>(t) + value;
		value = value * static_cast<long double>(t) + terms[static_cast<std::size_t>(j)];
	}
	return Coefficient{
		static_cast<double>(value),
		static_cast<double>(first),
		static_cast<double>(second)};
}

inline Coefficient evaluateTaylorCoefficient(const std::array<long double, 33> &h,
	const int kind,
	const double t)
{
	std::array<long double, 15> terms{};
	for (int j = 0; j < 15; ++j) {
		long double factor = static_cast<long double>(j + 1);
		long double sign = 1.0L;
		int index = 2 * j + 3;
		switch (kind) {
		case 0:
			factor = static_cast<long double>(1 - j);
			sign = (j & 1) == 0 ? 1.0L : -1.0L;
			index = 2 * j + 1;
			break;
		case 1:
			factor = static_cast<long double>(j - 1);
			sign = (j & 1) == 0 ? -1.0L : 1.0L;
			index = 2 * j + 2;
			break;
		case 2:
		case 3:
			factor = static_cast<long double>(j + 1);
			sign = (j & 1) == 0 ? 1.0L : -1.0L;
			index = 2 * j + (kind == 2 ? 3 : 4);
			break;
		default:
			break;
		}
		terms[static_cast<std::size_t>(j)] = factor * sign * h[static_cast<std::size_t>(index)];
	}
	return evaluateTaylorPolynomial(terms, t);
}

inline std::array<long double, 33> interpolationH(const double lambda)
{
	std::array<long double, 33> h{};
	std::array<long double, 33> b{};
	b[0] = 1.0L;
	h[0] = static_cast<long double>(lambda);
	long double lambdaPower = static_cast<long double>(lambda);
	for (int n = 1; n <= 32; ++n) {
		b[static_cast<std::size_t>(n)] = -b[static_cast<std::size_t>(n - 1)]
			/ static_cast<long double>(n + 1);
		lambdaPower *= static_cast<long double>(lambda);
		long double convolution = 0.0L;
		for (int k = 1; k <= n; ++k)
			convolution += b[static_cast<std::size_t>(k)]
				* h[static_cast<std::size_t>(n - k)];
		h[static_cast<std::size_t>(n)] = b[static_cast<std::size_t>(n)] * lambdaPower
			- convolution;
	}
	return h;
}

inline Coefficients interpolationTaylor(const double t, const double lambda)
{
    // Quadrature lambdas recur at every axial point. Bounded, thread-local
    // storage avoids repeated long-double convolutions and shared scratch.
    struct Entry { bool valid = false; double lambda = 0; std::array<long double, 33> h{}; };
    static thread_local std::array<Entry, 4> entries{};
    static thread_local unsigned next = 0;
    const std::array<long double, 33> *h = nullptr;
    for (const auto &entry : entries)
        if (entry.valid && entry.lambda == lambda) { h = &entry.h; break; }
    if (!h) {
        auto &entry = entries[(next++) % entries.size()];
        entry.h = interpolationH(lambda);
        entry.lambda = lambda;
        entry.valid = true;
        h = &entry.h;
    }
	Coefficients result{};
	result[0].value = lambda;
	for (int kind = 0; kind < 4; ++kind)
		result[static_cast<std::size_t>(kind + 1)] =
			evaluateTaylorCoefficient(*h, kind, t);
	return result;
}

inline Coefficients interpolationExplicit(const double thetaSquared,
	const double lambda)
{
	const double theta = std::sqrt(thetaSquared);
	const ScalarJet2 thetaJet = makeJet(theta, 1.0, 0.0);
	const ScalarJet2 halfTheta = 0.5 * thetaJet;
	const ScalarJet2 sinHalfTheta = jetSin(halfTheta);
	const ScalarJet2 lambdaHalfTheta = lambda * halfTheta;
	const ScalarJet2 sinLambdaHalfTheta = jetSin(lambdaHalfTheta);
	const ScalarJet2 ratio = sinLambdaHalfTheta / sinHalfTheta;
	const ScalarJet2 phase = (1.0 - lambda) * halfTheta;
	const ScalarJet2 cosinePhase = jetCos(phase);
	const ScalarJet2 sinePhase = jetSin(phase);
	const ScalarJet2 U = ratio * cosinePhase;
	const ScalarJet2 V = ratio * sinePhase;

	const ScalarJet2 ratioPrime =
		(lambda * jetCos(lambdaHalfTheta) * sinHalfTheta
			- sinLambdaHalfTheta * jetCos(halfTheta))
		/ (2.0 * sinHalfTheta * sinHalfTheta);
	const ScalarJet2 UPrime = ratioPrime * cosinePhase
		- (0.5 * (1.0 - lambda)) * ratio * sinePhase;
	const ScalarJet2 VPrime = ratioPrime * sinePhase
		+ (0.5 * (1.0 - lambda)) * ratio * cosinePhase;

	Coefficients result{};
	result[0].value = lambda;
	result[1] = thetaJetToT((3.0 * V - thetaJet * VPrime) / (2.0 * thetaJet), theta);
	result[2] = thetaJetToT(
		(4.0 * (lambda - U) + thetaJet * UPrime) / (2.0 * thetaJet * thetaJet), theta);
	result[3] = thetaJetToT(
		(V - thetaJet * VPrime) / (2.0 * thetaJet * thetaJet * thetaJet), theta);
	result[4] = thetaJetToT(
		(2.0 * (lambda - U) + thetaJet * UPrime)
			/ (2.0 * thetaJet * thetaJet * thetaJet * thetaJet),
		theta);
	return result;
}

inline Coefficients rightJacobianTaylor(const double t)
{
    static const std::array<long double, 33> b = [] {
        std::array<long double, 33> values{};
        values[0] = 1.0L;
        for (int n = 1; n <= 32; ++n)
            values[n] = -values[n - 1] / static_cast<long double>(n + 1);
        return values;
    }();

	Coefficients result{};
	result[0].value = 1.0;
	for (int kind = 0; kind < 4; ++kind)
		result[static_cast<std::size_t>(kind + 1)] =
			evaluateTaylorCoefficient(b, kind, t);
	return result;
}

inline Coefficients rightJacobianExplicit(const double thetaSquared)
{
	const double theta = std::sqrt(thetaSquared);
	const ScalarJet2 thetaJet = makeJet(theta, 1.0, 0.0);
	const ScalarJet2 sine = jetSin(thetaJet);
	const ScalarJet2 cosine = jetCos(thetaJet);
	const ScalarJet2 U = sine / thetaJet;
	const ScalarJet2 V = (cosine - makeJet(1.0)) / thetaJet;
	const ScalarJet2 UPrime = (thetaJet * cosine - sine)
		/ (thetaJet * thetaJet);
	const ScalarJet2 VPrime =
		(-thetaJet * sine - cosine + makeJet(1.0))
		/ (thetaJet * thetaJet);

	Coefficients result{};
	result[0].value = 1.0;
	result[1] = thetaJetToT((3.0 * V - thetaJet * VPrime) / (2.0 * thetaJet), theta);
	result[2] = thetaJetToT(
		(4.0 * (1.0 - U) + thetaJet * UPrime)
			/ (2.0 * thetaJet * thetaJet),
		theta);
	result[3] = thetaJetToT(
		(V - thetaJet * VPrime) / (2.0 * thetaJet * thetaJet * thetaJet), theta);
	result[4] = thetaJetToT(
		(2.0 * (1.0 - U) + thetaJet * UPrime)
			/ (2.0 * thetaJet * thetaJet * thetaJet * thetaJet),
		theta);
	return result;
}

inline Coefficients rightJacobianCoefficients(const double thetaSquared)
{
	if (thetaSquared < 1.0)
		return rightJacobianTaylor(thetaSquared);
	return rightJacobianExplicit(thetaSquared);
}

inline Vec6d adTransposeAction(const Vec6d &xi, const Vec6d &vector)
{
	const Mat6d A = adSE3(xi);
	return A.transpose() * vector;
}

} // namespace detail

inline Coefficients interpolationCoefficients(const double thetaSquared,
	const double lambda)
{
	Coefficients result{};
	result[0].value = lambda;
	if (lambda == 0.0 || lambda == 1.0)
		return result;
	if (thetaSquared < 1.0)
		return detail::interpolationTaylor(thetaSquared, lambda);
	return detail::interpolationExplicit(thetaSquared, lambda);
}

inline Mat6d rightJacobian(const Vec6d &x)
{
	const Coefficients coefficients =
		detail::rightJacobianCoefficients(x.template head<3>().squaredNorm());
	const Mat6d A = adSE3(x);
	Mat6d power = Mat6d::Identity();
	Mat6d result = coefficients[0].value * power;
	for (int j = 1; j < 5; ++j) {
		const Mat6d nextPower = A * power;
		power = nextPower;
		result.noalias() += coefficients[static_cast<std::size_t>(j)].value * power;
	}
	return result;
}

inline Mat6d rightJacobianDerivative(const Vec6d &x, const Vec6d &direction)
{
	const double thetaSquared = x.template head<3>().squaredNorm();
	const double deltaThetaSquared =
		2.0 * x.template head<3>().dot(direction.template head<3>());
	const Coefficients coefficients = detail::rightJacobianCoefficients(thetaSquared);
	const Mat6d A = adSE3(x);
	const Mat6d deltaA = adSE3(direction);
	Mat6d power = Mat6d::Identity();
	Mat6d deltaPower = Mat6d::Zero();
	Mat6d result = Mat6d::Zero();
	for (int j = 1; j < 5; ++j) {
		Mat6d nextPower;
		nextPower.noalias() = A * power;
		Mat6d nextDeltaPower;
		nextDeltaPower.noalias() = deltaA * power + A * deltaPower;
		result.noalias() +=
			coefficients[static_cast<std::size_t>(j)].first * deltaThetaSquared * nextPower
			+ coefficients[static_cast<std::size_t>(j)].value * nextDeltaPower;
		power = nextPower;
		deltaPower = nextDeltaPower;
	}
	return result;
}

struct LocalScalar {
	Vec6d chi = Vec6d::Zero();
	Vec6d d = Vec6d::Zero();
	Vec6d a = Vec6d::Zero();
	Vec6d b = Vec6d::Zero();
	Vec6d gChi = Vec6d::Zero();
	Vec6d gD = Vec6d::Zero();
	Coefficients coefficients{};
	std::array<Vec6d, 5> z{
		Vec6d::Zero(), Vec6d::Zero(), Vec6d::Zero(), Vec6d::Zero(), Vec6d::Zero()};
	std::array<Vec6d, 5> r{
		Vec6d::Zero(), Vec6d::Zero(), Vec6d::Zero(), Vec6d::Zero(), Vec6d::Zero()};
	double alpha = 0.0;

	LocalScalar() = default;

	LocalScalar(const Vec6d &chiValue,
		const Vec6d &dValue,
		const double lambda,
		const Vec6d &aValue,
		const Vec6d &bValue)
		: chi(chiValue), d(dValue), a(aValue), b(bValue),
		  coefficients(interpolationCoefficients(
			chiValue.template head<3>().squaredNorm(), lambda))
	{
		const Mat6d A = adSE3(chi);
		z[0] = d;
		for (int j = 1; j < 5; ++j)
			z[static_cast<std::size_t>(j)] = adSE3Action(
				chi, z[static_cast<std::size_t>(j - 1)]);

		r[4] = coefficients[4].value * a;
		for (int j = 3; j >= 0; --j)
			r[static_cast<std::size_t>(j)] =
				coefficients[static_cast<std::size_t>(j)].value * a
				+ A.transpose() * r[static_cast<std::size_t>(j + 1)];

		Vec6d e = Vec6d::Zero();
		e.template head<3>() = 2.0 * chi.template head<3>();
		alpha = 0.0;
		for (int j = 1; j < 5; ++j)
			alpha += coefficients[static_cast<std::size_t>(j)].first
				* a.dot(z[static_cast<std::size_t>(j)]);

		gD = r[0];
		gChi = b + e * alpha;
		for (int j = 1; j < 5; ++j)
			gChi -= detail::adTransposeAction(
				z[static_cast<std::size_t>(j - 1)], r[static_cast<std::size_t>(j)]);
	}

	void apply(const Vec6d &pChi,
		const Vec6d &pD,
		Vec6d &dgChi,
		Vec6d &dgD) const
	{
		const Mat6d A = adSE3(chi);
		const Mat6d deltaA = adSE3(pChi);
		std::array<Vec6d, 5> deltaZ{};
		std::array<Vec6d, 5> deltaR{};
		deltaZ[0] = pD;
		for (int j = 1; j < 5; ++j)
			deltaZ[static_cast<std::size_t>(j)] = adSE3Action(
				pChi, z[static_cast<std::size_t>(j - 1)])
				+ adSE3Action(chi, deltaZ[static_cast<std::size_t>(j - 1)]);

		const Vec3d phi = chi.template head<3>();
		const double deltaT =
			2.0 * phi.dot(pChi.template head<3>());
		deltaR[4] = coefficients[4].first * deltaT * a;
		for (int j = 3; j >= 0; --j)
			deltaR[static_cast<std::size_t>(j)] =
				coefficients[static_cast<std::size_t>(j)].first * deltaT * a
				+ deltaA.transpose() * r[static_cast<std::size_t>(j + 1)]
				+ A.transpose() * deltaR[static_cast<std::size_t>(j + 1)];

		Vec6d e = Vec6d::Zero();
		e.template head<3>() = 2.0 * phi;
		Vec6d deltaE = Vec6d::Zero();
		deltaE.template head<3>() = 2.0 * pChi.template head<3>();
		double deltaAlpha = 0.0;
		for (int j = 1; j < 5; ++j)
			deltaAlpha += coefficients[static_cast<std::size_t>(j)].second * deltaT
				* a.dot(z[static_cast<std::size_t>(j)])
				+ coefficients[static_cast<std::size_t>(j)].first
				* a.dot(deltaZ[static_cast<std::size_t>(j)]);

		dgD = deltaR[0];
		dgChi = deltaE * alpha + e * deltaAlpha;
		for (int j = 1; j < 5; ++j)
			dgChi -= detail::adTransposeAction(
				deltaZ[static_cast<std::size_t>(j - 1)], r[static_cast<std::size_t>(j)])
				+ detail::adTransposeAction(
					z[static_cast<std::size_t>(j - 1)], deltaR[static_cast<std::size_t>(j)]);
	}
};

} // namespace CosseratShell::shell::kgeo
