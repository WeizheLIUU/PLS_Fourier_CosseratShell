/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_HighOrderStrainGradientForceField

#include <Cosserat/forcefield/standard/HighOrderStrainGradientForceField.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/linearalgebra/BaseMatrix.h>

#include <algorithm>

namespace sofa::component::forcefield {

template<typename DataTypes>
HighOrderStrainGradientForceField<DataTypes>::HighOrderStrainGradientForceField()
	: d_nRods(initData(&d_nRods, 6u, "nRods", "Number of Cosserat rods."))
	, d_nSections(initData(&d_nSections, 8u, "nSections", "Number of high-order control sections per rod."))
	, d_order(initData(&d_order, 1u, "order", "Axial polynomial order: 1 linear or 2 quadratic."))
	, d_length(initData(&d_length, Real(1), "length", "Total axial length."))
	, d_gradientStiffness(initData(&d_gradientStiffness, Real(0), "gradientStiffness",
								   "Continuous strain-gradient stiffness beta. Zero disables the force field."))
	, d_jumpStiffness(initData(&d_jumpStiffness, Real(0), "jumpStiffness",
							   "Penalty stiffness for strain jumps between neighboring high-order sections. Zero disables jump regularization."))
	, d_linearScale(initData(&d_linearScale, Real(1), "linearScale", "Multiplier for the linear coefficient regularization."))
	, d_quadraticScale(initData(&d_quadraticScale, Real(1), "quadraticScale", "Multiplier for the quadratic coefficient regularization."))
	, d_enableDiagnostics(initData(&d_enableDiagnostics, false, "enableDiagnostics", "Store last regularization energy."))
	, d_lastEnergy(initData(&d_lastEnergy, Real(0), "lastEnergy", "Last computed regularization energy."))
{
}

template<typename DataTypes>
void HighOrderStrainGradientForceField<DataTypes>::init()
{
	Inherit::init();
}

template<typename DataTypes>
void HighOrderStrainGradientForceField<DataTypes>::reinit()
{
	Inherit::reinit();
}

template<typename DataTypes>
unsigned int HighOrderStrainGradientForceField<DataTypes>::order() const
{
	return std::min(2u, d_order.getValue());
}

template<typename DataTypes>
unsigned int HighOrderStrainGradientForceField<DataTypes>::coefficientCount() const
{
	return order() + 1u;
}

template<typename DataTypes>
std::size_t HighOrderStrainGradientForceField<DataTypes>::expectedSize() const
{
	return static_cast<std::size_t>(d_nRods.getValue()) * d_nSections.getValue() * coefficientCount();
}

template<typename DataTypes>
std::size_t HighOrderStrainGradientForceField<DataTypes>::index(
	const unsigned int rod,
	const unsigned int section,
	const unsigned int coefficient) const
{
	return (static_cast<std::size_t>(rod) * d_nSections.getValue() + section) * coefficientCount() + coefficient;
}

template<typename DataTypes>
double HighOrderStrainGradientForceField<DataTypes>::modalStiffness(const unsigned int coefficient) const
{
	const double beta = static_cast<double>(d_gradientStiffness.getValue());
	if (beta <= 0.0 || coefficient == 0)
		return 0.0;
	const double nSections = std::max(1.0, static_cast<double>(d_nSections.getValue()));
	const double sectionLength = std::max(1.0e-12, static_cast<double>(d_length.getValue()) / nSections);
	if (coefficient == 1)
		return static_cast<double>(d_linearScale.getValue()) * (4.0 * beta / sectionLength);
	if (coefficient == 2)
		return static_cast<double>(d_quadraticScale.getValue()) * (12.0 * beta / sectionLength);
	return 0.0;
}

template<typename DataTypes>
double HighOrderStrainGradientForceField<DataTypes>::endpointBasis(const unsigned int coefficient, const bool rightEndpoint) const
{
	if (coefficient == 0)
		return 1.0;
	if (coefficient == 1)
		return rightEndpoint ? 1.0 : -1.0;
	if (coefficient == 2)
		return 1.0;
	return 0.0;
}

template<typename DataTypes>
void HighOrderStrainGradientForceField<DataTypes>::addForce(
	const sofa::core::MechanicalParams *mparams,
	DataVecDeriv &d_f,
	const DataVecCoord &d_x,
	const DataVecDeriv &d_v)
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(d_v);
	const VecCoord &x = d_x.getValue();
	if (x.size() != expectedSize()) {
		msg_error() << "high-order strain-gradient state size mismatch. Got "
					<< x.size() << ", expected " << expectedSize() << ".";
		return;
	}
	if (d_gradientStiffness.getValue() <= Real(0) && d_jumpStiffness.getValue() <= Real(0))
		return;

	double energy = 0.0;
	VecDeriv &f = *d_f.beginEdit();
	f.resize(x.size());
	const unsigned int coeffCount = coefficientCount();
	if (d_gradientStiffness.getValue() > Real(0)) {
		for (unsigned int rod = 0; rod < d_nRods.getValue(); ++rod) {
			for (unsigned int section = 0; section < d_nSections.getValue(); ++section) {
				for (unsigned int coefficient = 1; coefficient < coeffCount; ++coefficient) {
					const double k = modalStiffness(coefficient);
					if (k == 0.0)
						continue;
					const std::size_t i = index(rod, section, coefficient);
					for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c) {
						const double value = static_cast<double>(x[i][c]);
						f[i][c] -= static_cast<Real>(k * value);
						energy += 0.5 * k * value * value;
					}
				}
			}
		}
	}
	const double jumpK = static_cast<double>(d_jumpStiffness.getValue());
	if (jumpK > 0.0 && d_nSections.getValue() > 1) {
		for (unsigned int rod = 0; rod < d_nRods.getValue(); ++rod) {
			for (unsigned int section = 0; section + 1 < d_nSections.getValue(); ++section) {
				double jump[DataTypes::spatial_dimensions] = {};
				for (unsigned int coefficient = 0; coefficient < coeffCount; ++coefficient) {
					const double bRight = endpointBasis(coefficient, true);
					const double bLeft = endpointBasis(coefficient, false);
					const std::size_t iRight = index(rod, section, coefficient);
					const std::size_t iLeft = index(rod, section + 1, coefficient);
					for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c)
						jump[c] += bRight * static_cast<double>(x[iRight][c])
								   - bLeft * static_cast<double>(x[iLeft][c]);
				}
				for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c)
					energy += 0.5 * jumpK * jump[c] * jump[c];
				for (unsigned int coefficient = 0; coefficient < coeffCount; ++coefficient) {
					const double bRight = endpointBasis(coefficient, true);
					const double bLeft = endpointBasis(coefficient, false);
					const std::size_t iRight = index(rod, section, coefficient);
					const std::size_t iLeft = index(rod, section + 1, coefficient);
					for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c) {
						f[iRight][c] -= static_cast<Real>(jumpK * bRight * jump[c]);
						f[iLeft][c] += static_cast<Real>(jumpK * bLeft * jump[c]);
					}
				}
			}
		}
	}
	d_f.endEdit();
	if (d_enableDiagnostics.getValue())
		d_lastEnergy.setValue(static_cast<Real>(energy));
}

template<typename DataTypes>
void HighOrderStrainGradientForceField<DataTypes>::addDForce(
	const sofa::core::MechanicalParams *mparams,
	DataVecDeriv &d_df,
	const DataVecDeriv &d_dx)
{
	if (d_gradientStiffness.getValue() <= Real(0) && d_jumpStiffness.getValue() <= Real(0))
		return;
	const VecDeriv &dx = d_dx.getValue();
	const std::size_t n = expectedSize();
	const double kFactor = mparams ? mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue()) : 1.0;
	const unsigned int coeffCount = coefficientCount();

	VecDeriv &df = *d_df.beginEdit();
	df.resize(n);
	if (d_gradientStiffness.getValue() > Real(0)) {
		for (unsigned int rod = 0; rod < d_nRods.getValue(); ++rod) {
			for (unsigned int section = 0; section < d_nSections.getValue(); ++section) {
				for (unsigned int coefficient = 1; coefficient < coeffCount; ++coefficient) {
					const double k = modalStiffness(coefficient);
					if (k == 0.0)
						continue;
					const std::size_t i = index(rod, section, coefficient);
					if (i >= dx.size())
						continue;
					for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c)
						df[i][c] -= static_cast<Real>(kFactor * k * static_cast<double>(dx[i][c]));
				}
			}
		}
	}
	const double jumpK = static_cast<double>(d_jumpStiffness.getValue());
	if (jumpK > 0.0 && d_nSections.getValue() > 1) {
		for (unsigned int rod = 0; rod < d_nRods.getValue(); ++rod) {
			for (unsigned int section = 0; section + 1 < d_nSections.getValue(); ++section) {
				double jumpDx[DataTypes::spatial_dimensions] = {};
				for (unsigned int coefficient = 0; coefficient < coeffCount; ++coefficient) {
					const double bRight = endpointBasis(coefficient, true);
					const double bLeft = endpointBasis(coefficient, false);
					const std::size_t iRight = index(rod, section, coefficient);
					const std::size_t iLeft = index(rod, section + 1, coefficient);
					for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c) {
						if (iRight < dx.size())
							jumpDx[c] += bRight * static_cast<double>(dx[iRight][c]);
						if (iLeft < dx.size())
							jumpDx[c] -= bLeft * static_cast<double>(dx[iLeft][c]);
					}
				}
				for (unsigned int coefficient = 0; coefficient < coeffCount; ++coefficient) {
					const double bRight = endpointBasis(coefficient, true);
					const double bLeft = endpointBasis(coefficient, false);
					const std::size_t iRight = index(rod, section, coefficient);
					const std::size_t iLeft = index(rod, section + 1, coefficient);
					for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c) {
						df[iRight][c] -= static_cast<Real>(kFactor * jumpK * bRight * jumpDx[c]);
						df[iLeft][c] += static_cast<Real>(kFactor * jumpK * bLeft * jumpDx[c]);
					}
				}
			}
		}
	}
	d_df.endEdit();
}

template<typename DataTypes>
void HighOrderStrainGradientForceField<DataTypes>::addKToMatrix(
	const sofa::core::MechanicalParams *mparams,
	const sofa::core::behavior::MultiMatrixAccessor *matrix)
{
	if ((d_gradientStiffness.getValue() <= Real(0) && d_jumpStiffness.getValue() <= Real(0)) || !this->mstate || !matrix)
		return;
	const auto mref = matrix->getMatrix(this->mstate);
	sofa::linearalgebra::BaseMatrix *mat = mref.matrix;
	if (!mat)
		return;

	const unsigned int offset = mref.offset;
	const double kFactor = mparams ? mparams->kFactorIncludingRayleighDamping(-this->rayleighStiffness.getValue()) : 1.0;
	const unsigned int coeffCount = coefficientCount();
	if (d_gradientStiffness.getValue() > Real(0)) {
		for (unsigned int rod = 0; rod < d_nRods.getValue(); ++rod) {
			for (unsigned int section = 0; section < d_nSections.getValue(); ++section) {
				for (unsigned int coefficient = 1; coefficient < coeffCount; ++coefficient) {
					const double k = modalStiffness(coefficient);
					if (k == 0.0)
						continue;
					const std::size_t i = index(rod, section, coefficient);
					for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c) {
						const unsigned int row = offset + static_cast<unsigned int>(DataTypes::spatial_dimensions * i + c);
						mat->add(row, row, static_cast<SReal>(-kFactor * k));
					}
				}
			}
		}
	}
	const double jumpK = static_cast<double>(d_jumpStiffness.getValue());
	if (jumpK > 0.0 && d_nSections.getValue() > 1) {
		for (unsigned int rod = 0; rod < d_nRods.getValue(); ++rod) {
			for (unsigned int section = 0; section + 1 < d_nSections.getValue(); ++section) {
				for (unsigned int a = 0; a < coeffCount; ++a) {
					const double aRight = endpointBasis(a, true);
					const double aLeft = endpointBasis(a, false);
					const std::size_t iRight = index(rod, section, a);
					const std::size_t iLeft = index(rod, section + 1, a);
					for (unsigned int b = 0; b < coeffCount; ++b) {
						const double bRight = endpointBasis(b, true);
						const double bLeft = endpointBasis(b, false);
						const std::size_t jRight = index(rod, section, b);
						const std::size_t jLeft = index(rod, section + 1, b);
						for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c) {
							const unsigned int rRight = offset + static_cast<unsigned int>(DataTypes::spatial_dimensions * iRight + c);
							const unsigned int rLeft = offset + static_cast<unsigned int>(DataTypes::spatial_dimensions * iLeft + c);
							const unsigned int cRight = offset + static_cast<unsigned int>(DataTypes::spatial_dimensions * jRight + c);
							const unsigned int cLeft = offset + static_cast<unsigned int>(DataTypes::spatial_dimensions * jLeft + c);
							mat->add(rRight, cRight, static_cast<SReal>(-kFactor * jumpK * aRight * bRight));
							mat->add(rRight, cLeft, static_cast<SReal>(kFactor * jumpK * aRight * bLeft));
							mat->add(rLeft, cRight, static_cast<SReal>(kFactor * jumpK * aLeft * bRight));
							mat->add(rLeft, cLeft, static_cast<SReal>(-kFactor * jumpK * aLeft * bLeft));
						}
					}
				}
			}
		}
	}
}

template<typename DataTypes>
double HighOrderStrainGradientForceField<DataTypes>::getPotentialEnergy(
	const sofa::core::MechanicalParams *mparams,
	const DataVecCoord &d_x) const
{
	SOFA_UNUSED(mparams);
	const VecCoord &x = d_x.getValue();
	if (x.size() != expectedSize() || (d_gradientStiffness.getValue() <= Real(0) && d_jumpStiffness.getValue() <= Real(0)))
		return 0.0;

	double energy = 0.0;
	const unsigned int coeffCount = coefficientCount();
	if (d_gradientStiffness.getValue() > Real(0)) {
		for (unsigned int rod = 0; rod < d_nRods.getValue(); ++rod)
			for (unsigned int section = 0; section < d_nSections.getValue(); ++section)
				for (unsigned int coefficient = 1; coefficient < coeffCount; ++coefficient) {
					const double k = modalStiffness(coefficient);
					const std::size_t i = index(rod, section, coefficient);
					for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c) {
						const double value = static_cast<double>(x[i][c]);
						energy += 0.5 * k * value * value;
					}
				}
	}
	const double jumpK = static_cast<double>(d_jumpStiffness.getValue());
	if (jumpK > 0.0 && d_nSections.getValue() > 1) {
		for (unsigned int rod = 0; rod < d_nRods.getValue(); ++rod) {
			for (unsigned int section = 0; section + 1 < d_nSections.getValue(); ++section) {
				double jump[DataTypes::spatial_dimensions] = {};
				for (unsigned int coefficient = 0; coefficient < coeffCount; ++coefficient) {
					const double bRight = endpointBasis(coefficient, true);
					const double bLeft = endpointBasis(coefficient, false);
					const std::size_t iRight = index(rod, section, coefficient);
					const std::size_t iLeft = index(rod, section + 1, coefficient);
					for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c)
						jump[c] += bRight * static_cast<double>(x[iRight][c])
								   - bLeft * static_cast<double>(x[iLeft][c]);
				}
				for (unsigned int c = 0; c < DataTypes::spatial_dimensions; ++c)
					energy += 0.5 * jumpK * jump[c] * jump[c];
			}
		}
	}
	return energy;
}

template class SOFA_COSSERAT_API HighOrderStrainGradientForceField<sofa::defaulttype::Vec6Types>;

} // namespace sofa::component::forcefield

namespace Cosserat {

void registerHighOrderStrainGradientForceField(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData(
			"Modal strain-gradient regularization for high-order axial Cosserat shell strain.")
			.addAlias("RouteCHighOrderStrainGradientForceField")
			.add<sofa::component::forcefield::HighOrderStrainGradientForceField<
				sofa::defaulttype::Vec6Types>>(true));
}

} // namespace Cosserat
