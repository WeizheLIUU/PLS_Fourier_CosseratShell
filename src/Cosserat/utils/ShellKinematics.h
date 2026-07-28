/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Eigen/Dense>

#include <liegroups/SO3.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <string>
#include <vector>

namespace Cosserat::shell {

using Vec3d = Eigen::Vector3d;
using Vec6d = Eigen::Matrix<double, 6, 1>;
using Mat3d = Eigen::Matrix3d;
using Mat6d = Eigen::Matrix<double, 6, 6>;

struct Transform {
	Mat3d R = Mat3d::Identity();
	Vec3d r = Vec3d::Zero();
};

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
	if (isPlateGeometry(geometryMode) || positions.size() < 2)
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
	return sofa::component::cosserat::liegroups::SO3<double>::computeHat(v);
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
		const double sine = std::sin(theta);
		const double cosine = std::cos(theta);
		const double coefficient = 1.0 / (theta * theta)
			- (1.0 + cosine) / (2.0 * theta * sine);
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

} // namespace Cosserat::shell
