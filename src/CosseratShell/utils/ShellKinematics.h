/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Eigen/Dense>

#include <CosseratShell/liegroups/SO3.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <string>
#include <vector>

namespace CosseratShell::shell {

using Vec3d = Eigen::Vector3d;
using Vec6d = Eigen::Matrix<double, 6, 1>;
using Vec12d = Eigen::Matrix<double, 12, 1>;
using Mat3d = Eigen::Matrix3d;
using Mat6d = Eigen::Matrix<double, 6, 6>;

struct Transform {
	Mat3d R = Mat3d::Identity();
	Vec3d r = Vec3d::Zero();
};

enum class TransverseInterpolationMode {
	SE3Geodesic,
	SeparateRotationTranslation,
};

inline TransverseInterpolationMode transverseInterpolationMode(const std::string &value)
{
	std::string mode = value;
	std::transform(mode.begin(), mode.end(), mode.begin(), [](unsigned char c) {
		return static_cast<char>(std::tolower(c));
	});
	if (mode == "separate" || mode == "split" || mode == "rotationtranslation"
		|| mode == "separaterotationtranslation") {
		return TransverseInterpolationMode::SeparateRotationTranslation;
	}
	return TransverseInterpolationMode::SE3Geodesic;
}

inline bool sameTransforms(const std::vector<Transform> &a, const std::vector<Transform> &b)
{
	if (a.size() != b.size())
		return false;
	for (std::size_t i = 0; i < a.size(); ++i)
		if (!a[i].R.isApprox(b[i].R, 0.0) || !a[i].r.isApprox(b[i].r, 0.0))
			return false;
	return true;
}

inline std::string normalizedGeometryMode(std::string mode)
{
	std::transform(mode.begin(), mode.end(), mode.begin(), [](unsigned char c) {
		return static_cast<char>(std::tolower(c));
	});
	if (mode == "flat" || mode == "plane") {
		return "plate";
	}
	return mode;
}

inline bool isPlateGeometry(const std::string &mode)
{
	return normalizedGeometryMode(mode) == "plate";
}

template<class Values>
std::vector<Vec3d> makeRodBasePositions(const unsigned int nRods,
										const double radius,
										const double width,
										const Values &flatPositions,
										const std::string &geometryMode)
{
	std::vector<Vec3d> out(std::max(1u, nRods), Vec3d::Zero());
	const std::size_t required = static_cast<std::size_t>(out.size()) * 3;
	if (flatPositions.size() >= required) {
		for (std::size_t i = 0; i < out.size(); ++i) {
			out[i] = Vec3d(static_cast<double>(flatPositions[3 * i + 0]),
						   static_cast<double>(flatPositions[3 * i + 1]),
						   static_cast<double>(flatPositions[3 * i + 2]));
		}
		return out;
	}

	const std::string mode = normalizedGeometryMode(geometryMode);
	if (mode == "plate") {
		const double w = width > 0.0 ? width : 2.0 * radius;
		for (std::size_t i = 0; i < out.size(); ++i) {
			const double t = out.size() == 1 ? 0.5 : static_cast<double>(i) / static_cast<double>(out.size() - 1);
			out[i] = Vec3d(0.0, (t - 0.5) * w, 0.0);
		}
		return out;
	}

	constexpr double pi = 3.141592653589793238462643383279502884;
	for (std::size_t i = 0; i < out.size(); ++i) {
		const double phi = 2.0 * pi * static_cast<double>(i) / static_cast<double>(out.size());
		out[i] = Vec3d(0.0, radius * std::cos(phi), radius * std::sin(phi));
	}
	return out;
}

// The shell constitutive law uses local x/y/z components.  Local x is the
// axial direction and local y follows the transverse strip chord.  Keeping
// arbitrary curved strips in one global y axis incorrectly projects their
// membrane and bending strains.
inline std::vector<Mat3d> makeRodBaseRotations(const std::vector<Vec3d> &positions,
											const std::string &geometryMode,
											const bool closed)
{
	std::vector<Mat3d> rotations(positions.size(), Mat3d::Identity());
	if ((!closed && isPlateGeometry(geometryMode)) || positions.size() < 2)
		return rotations;

	const Vec3d axial = Vec3d::UnitX();
	for (std::size_t rod = 0; rod < positions.size(); ++rod) {
		Vec3d transverse;
		if (rod + 1 < positions.size())
			transverse = positions[rod + 1] - positions[rod];
		else if (closed)
			transverse = positions.front() - positions[rod];
		else
			transverse = positions[rod] - positions[rod - 1];
		transverse -= axial * axial.dot(transverse);
		const double norm = transverse.norm();
		if (norm <= 1.0e-12)
			continue;
		transverse /= norm;
		const Vec3d normal = axial.cross(transverse);
		rotations[rod].col(0) = axial;
		rotations[rod].col(1) = transverse;
		rotations[rod].col(2) = normal;
	}
	return rotations;
}

struct RodAxialDiscretization {
	std::vector<double> lengths;
	std::vector<std::vector<double>> nodes;
};

template<class Values>
inline RodAxialDiscretization makeRodAxialDiscretization(const unsigned int nRods,
															const unsigned int nSections,
															const double defaultLength,
															const Values &requestedLengths)
{
	const unsigned int rodCount = std::max(1u, nRods);
	const unsigned int sectionCount = std::max(1u, nSections);
	RodAxialDiscretization result;
	result.lengths.assign(rodCount, defaultLength);
	if (requestedLengths.size() == rodCount) {
		for (unsigned int rod = 0; rod < rodCount; ++rod) {
			const double value = static_cast<double>(requestedLengths[rod]);
			result.lengths[rod] = value > 1.0e-12 ? value : defaultLength;
		}
	}
	result.nodes.assign(rodCount, std::vector<double>(static_cast<std::size_t>(sectionCount) + 1, 0.0));
	for (unsigned int rod = 0; rod < rodCount; ++rod)
		for (unsigned int section = 0; section <= sectionCount; ++section)
			result.nodes[rod][section] = result.lengths[rod] * static_cast<double>(section)
				/ static_cast<double>(sectionCount);
	return result;
}

template<class RodValues, class SectionValues>
inline RodAxialDiscretization makeRodAxialDiscretization(
	const unsigned int nRods,
	const unsigned int nSections,
	const double defaultLength,
	const RodValues &requestedRodLengths,
	const SectionValues &requestedSectionLengths)
{
	const unsigned int rodCount = std::max(1u, nRods);
	const unsigned int sectionCount = std::max(1u, nSections);
	if (requestedSectionLengths.size() != sectionCount)
		return makeRodAxialDiscretization(
			nRods, nSections, defaultLength, requestedRodLengths);

	std::vector<double> sectionLengths(sectionCount, 0.0);
	double totalLength = 0.0;
	for (unsigned int section = 0; section < sectionCount; ++section) {
		const double value = static_cast<double>(requestedSectionLengths[section]);
		if (value <= 1.0e-12)
			return makeRodAxialDiscretization(
				nRods, nSections, defaultLength, requestedRodLengths);
		sectionLengths[section] = value;
		totalLength += value;
	}

	RodAxialDiscretization result;
	result.lengths.assign(rodCount, totalLength);
	result.nodes.assign(
		rodCount, std::vector<double>(static_cast<std::size_t>(sectionCount) + 1, 0.0));
	for (unsigned int rod = 0; rod < rodCount; ++rod)
		for (unsigned int section = 0; section < sectionCount; ++section)
			result.nodes[rod][section + 1] = result.nodes[rod][section]
				+ sectionLengths[section];
	return result;
}

template<class Values>
inline std::vector<Transform> makeRodReferenceBases(const unsigned int nRods,
																								 const double radius,
															 const double width,
															 const Values &flatPositions,
															 const std::string &geometryMode,
															 const bool closed)
{
	const auto positions = makeRodBasePositions(nRods, radius, width, flatPositions, geometryMode);
	const auto rotations = makeRodBaseRotations(positions, geometryMode, closed);
	std::vector<Transform> bases(positions.size());
	for (std::size_t rod = 0; rod < bases.size(); ++rod) {
		bases[rod].R = rotations[rod];
		bases[rod].r = positions[rod];
	}
	return bases;
}

// Optional explicit reference rotations are useful for non-extruded shells,
// for example an annular plate whose rods follow radial lines.  The existing
// generated geometry remains unchanged when the list is empty or malformed.
template<class Values, class RotationValues>
inline std::vector<Transform> makeRodReferenceBases(const unsigned int nRods,
																								 const double radius,
																								 const double width,
																								 const Values &flatPositions,
																								 const RotationValues &flatRotations,
																								 const std::string &geometryMode,
																								 const bool closed)
{
		auto bases = makeRodReferenceBases(nRods, radius, width, flatPositions, geometryMode, closed);
		const std::size_t required = bases.size() * 9;
		if (flatRotations.size() < required)
			return bases;
		for (std::size_t rod = 0; rod < bases.size(); ++rod) {
			Mat3d R;
			for (std::size_t row = 0; row < 3; ++row)
				for (std::size_t col = 0; col < 3; ++col)
					R(static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(col)) =
						static_cast<double>(flatRotations[9 * rod + 3 * row + col]);
			if (R.allFinite() && std::abs(R.determinant()) > 1.0e-8)
				bases[rod].R = R;
		}
		return bases;
}

inline Mat3d hat3(const Vec3d &v)
{
	return sofa::component::cosseratshell::liegroups::SO3<double>::computeHat(v);
}

inline Mat3d so3Exp(const Vec3d &w)
{
	const double th = w.norm();
	const Mat3d W = hat3(w);
	if (th < 1e-10) {
		return Mat3d::Identity() + W + 0.5 * W * W;
	}

	const double A = std::sin(th) / th;
	const double B = (1.0 - std::cos(th)) / (th * th);
	return Mat3d::Identity() + A * W + B * W * W;
}

inline Vec3d vee3(const Mat3d &W)
{
	return Vec3d(W(2, 1), W(0, 2), W(1, 0));
}

inline Vec3d so3Log(const Mat3d &R)
{
	double c = 0.5 * (R.trace() - 1.0);
	c = std::max(-1.0, std::min(1.0, c));
	const double th = std::acos(c);
	if (th < 1e-10) {
		return vee3(0.5 * (R - R.transpose()));
	}
	if (3.141592653589793238462643383279502884 - th < 1e-6) {
		Vec3d axis = Vec3d::Zero();
		if (R(0, 0) >= R(1, 1) && R(0, 0) >= R(2, 2)) {
			axis[0] = std::sqrt(std::max(0.0, 0.5 * (R(0, 0) + 1.0)));
			const double denom = std::max(1e-12, 4.0 * axis[0]);
			axis[1] = (R(0, 1) + R(1, 0)) / denom;
			axis[2] = (R(0, 2) + R(2, 0)) / denom;
		} else if (R(1, 1) >= R(2, 2)) {
			axis[1] = std::sqrt(std::max(0.0, 0.5 * (R(1, 1) + 1.0)));
			const double denom = std::max(1e-12, 4.0 * axis[1]);
			axis[0] = (R(0, 1) + R(1, 0)) / denom;
			axis[2] = (R(1, 2) + R(2, 1)) / denom;
		} else {
			axis[2] = std::sqrt(std::max(0.0, 0.5 * (R(2, 2) + 1.0)));
			const double denom = std::max(1e-12, 4.0 * axis[2]);
			axis[0] = (R(0, 2) + R(2, 0)) / denom;
			axis[1] = (R(1, 2) + R(2, 1)) / denom;
		}
		const double n = axis.norm();
		if (std::isfinite(n) && n > 1e-12)
			return th * axis / n;
	}
	return vee3((th / (2.0 * std::sin(th))) * (R - R.transpose()));
}

// Select the logarithm branch closest to an already selected neighbouring
// axial sample.  This keeps the transverse director field continuous when a
// relative rod rotation crosses pi.  The caller must provide samples in axial
// order; the exponential map is still singular at multiples of 2*pi.
inline Vec3d so3LogNear(const Mat3d &R, const Vec3d &reference)
{
	// Recover the signed principal axis from the skew part whenever possible.
	// The diagonal near-pi construction in so3Log() necessarily loses this
	// sign, which would otherwise select opposite branches on the two sides
	// of pi.  Exactly at pi, orient its arbitrary-sign axis toward the
	// neighbouring axial sample.
	double cosine = 0.5 * (R.trace() - 1.0);
	cosine = std::max(-1.0, std::min(1.0, cosine));
	const double principalAngle = std::acos(cosine);
	const Vec3d skewAxis = vee3(R - R.transpose());
	Vec3d principal;
	constexpr double pi = 3.141592653589793238462643383279502884;
	if (pi - principalAngle >= 1.0e-4) {
		principal = so3Log(R);
	} else if (skewAxis.norm() > 1.0e-10) {
		principal = principalAngle * skewAxis.normalized();
	} else {
		principal = so3Log(R);
		if (reference.allFinite() && principal.dot(reference) < 0.0)
			principal = -principal;
	}
	const double theta = principal.norm();
	if (theta < 1.0e-10 || !reference.allFinite())
		return principal;
	const Vec3d axis = principal / theta;
	constexpr double twoPi = 6.283185307179586476925286766559005768;
	const double winding = std::round((axis.dot(reference) - theta) / twoPi);
	return (theta + twoPi * winding) * axis;
}

// Continue the selected logarithm from the preceding axial sample. Do not
// extrapolate its winding: at a turn reversal a linear prediction can select
// one extra 2*pi branch, then keep inventing turns on a constant-rotation tail.
// Resolved rotation increments (less than pi between samples) retain genuine
// multiple turns by choosing the representative nearest the last selected log.
struct AxialRotationLogUnwrapper {
    Vec3d last = Vec3d::Zero();
    double lastX = 0.0;
    bool initialized = false;

    void reset(const Vec3d &baseLog, const double baseX = 0.0)
    {
        last = baseLog;
        lastX = baseX;
        initialized = true;
    }

    Vec3d select(const Mat3d &R, const double x)
    {
        if (!initialized)
            reset(Vec3d::Zero());
        const Vec3d selected = so3LogNear(R, last);
        // Repeated transverse samples share the branch at this axial point.
        last = selected;
        lastX = x;
        return selected;
    }
};

inline Mat3d rightJacobianSO3(const Vec3d &phi)
{
	const Mat3d A = hat3(phi);
	Mat3d J = Mat3d::Identity();
	Mat3d term = Mat3d::Identity();
	double sign = -1.0;
	double fact = 1.0;
	for (int n = 1; n <= 32; ++n) {
		term = term * A;
		fact *= static_cast<double>(n + 1);
		J += sign * term / fact;
		sign *= -1.0;
	}
	return J;
}

inline Vec3d rightJacobianDirectionalActionSO3(const Vec3d &phi,
												const Vec3d &direction,
												const Vec3d &vector)
{
	Vec3d powerVector = vector;
	Vec3d dPowerVector = Vec3d::Zero();
	Vec3d result = Vec3d::Zero();
	double sign = -1.0;
	double fact = 1.0;
	for (int n = 1; n <= 32; ++n) {
		const Vec3d nextPowerVector = phi.cross(powerVector);
		const Vec3d nextDPowerVector = direction.cross(powerVector)
			+ phi.cross(dPowerVector);
		fact *= static_cast<double>(n + 1);
		result.noalias() += (sign / fact) * nextDPowerVector;
		powerVector = nextPowerVector;
		dPowerVector = nextDPowerVector;
		sign *= -1.0;
	}
	return result;
}

inline Transform multiply(const Transform &a, const Transform &b)
{
	Transform out;
	out.R = a.R * b.R;
	out.r = a.r + a.R * b.r;
	return out;
}

inline Transform inverseTransform(const Transform &g)
{
	Transform out;
	out.R = g.R.transpose();
	out.r = -(out.R * g.r);
	return out;
}

// Logarithm compatible with se3Exp: [angular, linear] ordering and
// translation V(omega) * rho.  This is used by the optional exact transverse
// shell interpolation uses the exact SE(3) geodesic path.
inline Vec6d se3Log(const Transform &g)
{
	const Vec3d omega = so3Log(g.R);
	const Mat3d W = hat3(omega);
	const double theta = omega.norm();
	Mat3d VInv;
	if (theta < 1.0e-10) {
		VInv = Mat3d::Identity() - 0.5 * W + (1.0 / 12.0) * W * W;
	} else {
		// (1 + cos(theta)) / sin(theta) = cot(theta / 2).  The
		// half-angle form avoids catastrophic cancellation at theta = pi,
		// which is precisely where an unwrapped logarithm changes branch.
		const double coefficient = 1.0 / (theta * theta)
			- 1.0 / (2.0 * theta * std::tan(0.5 * theta));
		VInv = Mat3d::Identity() - 0.5 * W + coefficient * W * W;
	}
	Vec6d result;
	result << omega, VInv * g.r;
	return result;
}

inline Vec6d se3LogNear(const Transform &g, const Vec3d &angularReference)
{
	const Vec3d omega = so3LogNear(g.R, angularReference);
	const Mat3d W = hat3(omega);
	const double theta = omega.norm();
	Mat3d VInv;
	if (theta < 1.0e-10) {
		VInv = Mat3d::Identity() - 0.5 * W + (1.0 / 12.0) * W * W;
	} else {
		const double coefficient = 1.0 / (theta * theta)
			- 1.0 / (2.0 * theta * std::tan(0.5 * theta));
		VInv = Mat3d::Identity() - 0.5 * W + coefficient * W * W;
	}
	Vec6d result;
	result << omega, VInv * g.r;
	return result;
}

inline Transform se3Exp(const Vec6d &xi, const double x)
{
	const Vec3d w = xi.template segment<3>(0);
	const Vec3d v = xi.template segment<3>(3);
	const Vec3d wx = x * w;
	const Mat3d R = so3Exp(wx);
	const double th = wx.norm();
	const Mat3d W = hat3(wx);
	Mat3d V;
	if (th < 1e-10) {
		V = Mat3d::Identity() + 0.5 * W + (1.0 / 6.0) * W * W;
	} else {
		V = Mat3d::Identity()
		  + ((1.0 - std::cos(th)) / (th * th)) * W
		  + ((th - std::sin(th)) / (th * th * th)) * W * W;
	}

	Transform out;
	out.R = R;
	out.r = V * (x * v);
	return out;
}

struct SeparateTransverseState {
	double lambda = 0.0;
	Mat3d Q = Mat3d::Identity();
	Mat3d Qlambda = Mat3d::Identity();
	Mat3d Jinv = Mat3d::Identity();
	Mat3d Jlambda = Mat3d::Identity();
	Vec3d phi = Vec3d::Zero();
	Vec3d phiX = Vec3d::Zero();
	Transform g;
	Vec6d xi1 = Vec6d::Zero();
	Vec6d xi2 = Vec6d::Zero();
};

inline SeparateTransverseState separateTransverseState(
	const Transform &left,
	const Transform &right,
	const Vec6d &leftXi,
	const Vec6d &rightXi,
	const double lambda,
	const Vec3d &unwrappedPhi)
{
	SeparateTransverseState state;
	state.lambda = lambda;
	state.Q = left.R.transpose() * right.R;
	state.phi = unwrappedPhi;
	state.Qlambda = so3Exp(lambda * state.phi);
	state.Jinv = rightJacobianSO3(state.phi).inverse();
	state.Jlambda = rightJacobianSO3(lambda * state.phi);
	state.phiX = state.Jinv
		* (rightXi.head<3>() - state.Q.transpose() * leftXi.head<3>());
	state.g.R = left.R * state.Qlambda;
	state.g.r = (1.0 - lambda) * left.r + lambda * right.r;
	state.xi1.head<3>() = state.Qlambda.transpose() * leftXi.head<3>()
		+ state.Jlambda * (lambda * state.phiX);
	const Vec3d worldX = (1.0 - lambda) * (left.R * leftXi.tail<3>())
		+ lambda * (right.R * rightXi.tail<3>());
	state.xi1.tail<3>() = state.g.R.transpose() * worldX;
	state.xi2.head<3>() = state.phi;
	state.xi2.tail<3>() = state.g.R.transpose() * (right.r - left.r);
	return state;
}

// Analytic directional derivative of the separate SO(3)+R3 shell strain.
// Pose perturbations and endpoint axial strains use body [omega,v] ordering.
inline Vec12d separateTransverseStateDirectional(
	const SeparateTransverseState &state,
	const Transform &left,
	const Transform &right,
	const Vec6d &leftXi,
	const Vec6d &rightXi,
	const Vec6d &dLeftPose,
	const Vec6d &dRightPose,
	const Vec6d &dLeftXi,
	const Vec6d &dRightXi)
{
	const double lambda = state.lambda;
	const Vec3d dRelativeRotation = dRightPose.head<3>()
		- state.Q.transpose() * dLeftPose.head<3>();
	const Vec3d dPhi = state.Jinv * dRelativeRotation;
	const Vec3d dLambdaRotation = state.Jlambda * (lambda * dPhi);
	const Vec3d dShellRotation = state.Qlambda.transpose() * dLeftPose.head<3>()
		+ dLambdaRotation;

	const Vec3d qTw0 = state.Q.transpose() * leftXi.head<3>();
	const Vec3d dRelativeXi = dRightXi.head<3>()
		- (hat3(qTw0) * dRelativeRotation + state.Q.transpose() * dLeftXi.head<3>());
	const Vec3d dPhiX = state.Jinv * (
		dRelativeXi
		- rightJacobianDirectionalActionSO3(state.phi, dPhi, state.phiX));

	Vec12d result = Vec12d::Zero();
	const Vec3d qLambdaTw0 = state.Qlambda.transpose() * leftXi.head<3>();
	result.head<3>() = hat3(qLambdaTw0) * dLambdaRotation
		+ state.Qlambda.transpose() * dLeftXi.head<3>()
		+ rightJacobianDirectionalActionSO3(
			lambda * state.phi, lambda * dPhi, lambda * state.phiX)
		+ state.Jlambda * (lambda * dPhiX);

	const Vec3d worldX = (1.0 - lambda) * (left.R * leftXi.tail<3>())
		+ lambda * (right.R * rightXi.tail<3>());
	const Vec3d dWorldX = (1.0 - lambda) * left.R
		* (-hat3(leftXi.tail<3>()) * dLeftPose.head<3>() + dLeftXi.tail<3>())
		+ lambda * right.R
		* (-hat3(rightXi.tail<3>()) * dRightPose.head<3>() + dRightXi.tail<3>());
	result.segment<3>(3) = hat3(state.g.R.transpose() * worldX) * dShellRotation
		+ state.g.R.transpose() * dWorldX;
	result.segment<3>(6) = dPhi;
	const Vec3d chord = right.r - left.r;
	const Vec3d dChord = right.R * dRightPose.tail<3>()
		- left.R * dLeftPose.tail<3>();
	result.tail<3>() = hat3(state.g.R.transpose() * chord) * dShellRotation
		+ state.g.R.transpose() * dChord;
	return result;
}

struct SeparateTransverseOperators {
	double lambda = 0.0;
	Mat3d Q = Mat3d::Identity();
	Mat3d Qlambda = Mat3d::Identity();
	Mat3d Jinv = Mat3d::Identity();
	Mat3d Jlambda = Mat3d::Identity();
	Vec3d phi = Vec3d::Zero();
	Mat6d left = Mat6d::Zero();
	Mat6d right = Mat6d::Zero();
};

inline SeparateTransverseOperators separateTransverseOperators(
	const Transform &left,
	const Transform &right,
	const double lambda,
	const Vec3d &unwrappedPhi)
{
	SeparateTransverseOperators result;
	result.lambda = lambda;
	result.Q = left.R.transpose() * right.R;
	result.phi = unwrappedPhi;
	result.Qlambda = so3Exp(lambda * result.phi);
	result.Jinv = rightJacobianSO3(result.phi).inverse();
	result.Jlambda = rightJacobianSO3(lambda * result.phi);
	const Mat3d T = lambda * result.Jlambda * result.Jinv;
	result.left.block<3, 3>(0, 0) = result.Qlambda.transpose() - T * result.Q.transpose();
	result.right.block<3, 3>(0, 0) = T;
	result.left.block<3, 3>(3, 3) = (1.0 - lambda) * result.Qlambda.transpose();
	result.right.block<3, 3>(3, 3) = lambda * result.Qlambda.transpose() * result.Q;
	return result;
}

inline Vec6d separateTransverseOperatorDotVelocity(
	const SeparateTransverseOperators &ops,
	const Vec6d &etaLeft,
	const Vec6d &etaRight)
{
	const Vec3d qTw0 = ops.Q.transpose() * etaLeft.head<3>();
	const Vec3d delta = etaRight.head<3>() - qTw0;
	const Vec3d phiDot = ops.Jinv * delta;
	const Vec3d lambdaRotation = ops.Jlambda * (ops.lambda * phiDot);
	const Vec3d deltaDot = delta.cross(qTw0);
	const Vec3d phiDDot = ops.Jinv * (
		deltaDot - rightJacobianDirectionalActionSO3(ops.phi, phiDot, phiDot));
	const Vec3d qLambdaTw0 = ops.Qlambda.transpose() * etaLeft.head<3>();
	const Vec3d omega = ops.left.block<3, 3>(0, 0) * etaLeft.head<3>()
		+ ops.right.block<3, 3>(0, 0) * etaRight.head<3>();
	const Vec3d omegaDot = qLambdaTw0.cross(lambdaRotation)
		+ rightJacobianDirectionalActionSO3(
			ops.lambda * ops.phi, ops.lambda * phiDot, ops.lambda * phiDot)
		+ ops.Jlambda * (ops.lambda * phiDDot);
	const Vec3d velocity = ops.left.block<3, 3>(3, 3) * etaLeft.tail<3>()
		+ ops.right.block<3, 3>(3, 3) * etaRight.tail<3>();
	const Vec3d worldAccelerationInShell =
		(1.0 - ops.lambda) * ops.Qlambda.transpose()
			* etaLeft.head<3>().cross(etaLeft.tail<3>())
		+ ops.lambda * ops.Qlambda.transpose() * ops.Q
			* etaRight.head<3>().cross(etaRight.tail<3>());
	Vec6d result;
	result.head<3>() = omegaDot;
	result.tail<3>() = -omega.cross(velocity) + worldAccelerationInShell;
	return result;
}

inline Transform interpolateTransverseTransform(const Transform &a,
												const Transform &b,
												const double alpha,
												const TransverseInterpolationMode mode)
{
	if (alpha <= 0.0)
		return a;
	if (alpha >= 1.0)
		return b;

	if (mode == TransverseInterpolationMode::SeparateRotationTranslation) {
		Transform out;
		const Vec3d rotationLog = so3Log(a.R.transpose() * b.R);
		out.R = a.R * so3Exp(alpha * rotationLog);
		out.r = (1.0 - alpha) * a.r + alpha * b.r;
		return out;
	}

	const Transform relative = multiply(inverseTransform(a), b);
	return multiply(a, se3Exp(se3Log(relative), alpha));
}

inline Mat6d adjointSE3(const Transform &g)
{
	Mat6d out = Mat6d::Zero();
	out.template block<3, 3>(0, 0) = g.R;
	out.template block<3, 3>(3, 0) = hat3(g.r) * g.R;
	out.template block<3, 3>(3, 3) = g.R;
	return out;
}

inline Mat6d adjointExpSE3(const Vec6d &xi, const double x)
{
	// exp(x * ad_xi) = Ad_{Exp(x * xi)} for the angular-first [omega, v] convention.
	return adjointSE3(se3Exp(xi, x));
}

template<class Coord>
inline Vec6d coordToVec6(const Coord &c)
{
	Vec6d out;
	for (int i = 0; i < 6; ++i) {
		out[i] = static_cast<double>(c[i]);
	}
	return out;
}

template<class Coord>
inline Coord vec3ToCoord(const Vec3d &p)
{
	Coord out;
	for (int i = 0; i < 3; ++i) {
		out[i] = static_cast<typename Coord::value_type>(p[i]);
	}
	return out;
}

} // namespace CosseratShell::shell
