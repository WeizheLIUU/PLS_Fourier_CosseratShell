/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/mapping/StrainAssemblyMapping.h>

#include <sofa/core/ConstraintParams.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/core/MultiMapping.inl>

namespace Cosserat::mapping {

template<class T>
void StrainAssemblyMapping<T>::init()
{
	Inherit::init();
	if (this->getFromModels().empty())
		msg_error("StrainAssemblyMapping") << "At least one input rod strain state is required.";
	if (this->getToModels().empty())
		msg_error("StrainAssemblyMapping") << "One output shell q state is required.";
}

template<class T>
std::vector<std::size_t> StrainAssemblyMapping<T>::offsets(
	const sofa::type::vector<const DataVecCoord *> &inputs) const
{
	std::vector<std::size_t> out(inputs.size() + 1, 0);
	for (std::size_t i = 0; i < inputs.size(); ++i)
		out[i + 1] = out[i] + inputs[i]->getValue().size();
	return out;
}

template<class T>
std::size_t StrainAssemblyMapping<T>::totalSize(
	const sofa::type::vector<const DataVecCoord *> &inputs) const
{
	std::size_t total = 0;
	for (const auto *input : inputs)
		total += input->getValue().size();
	return total;
}

template<class T>
void StrainAssemblyMapping<T>::apply(
	const sofa::core::MechanicalParams * /*mparams*/,
	const sofa::type::vector<DataVecCoord *> &dataVecOutPos,
	const sofa::type::vector<const DataVecCoord *> &dataVecInPos)
{
	if (dataVecOutPos.empty())
		return;

	auto *outData = dataVecOutPos[0];
	VecCoord &out = *outData->beginEdit();
	out.resize(totalSize(dataVecInPos));

	std::size_t offset = 0;
	for (const auto *inputData : dataVecInPos) {
		const VecCoord &in = inputData->getValue();
		for (std::size_t i = 0; i < in.size(); ++i)
			out[offset + i] = in[i];
		offset += in.size();
	}
	outData->endEdit();
}

template<class T>
void StrainAssemblyMapping<T>::applyJ(
	const sofa::core::MechanicalParams * /*mparams*/,
	const sofa::type::vector<DataVecDeriv *> &dataVecOutVel,
	const sofa::type::vector<const DataVecDeriv *> &dataVecInVel)
{
	if (dataVecOutVel.empty())
		return;

	std::size_t total = 0;
	for (const auto *inputData : dataVecInVel)
		total += inputData->getValue().size();

	auto *outData = dataVecOutVel[0];
	VecDeriv &out = *outData->beginEdit();
	out.resize(total);

	std::size_t offset = 0;
	for (const auto *inputData : dataVecInVel) {
		const VecDeriv &in = inputData->getValue();
		for (std::size_t i = 0; i < in.size(); ++i)
			out[offset + i] = in[i];
		offset += in.size();
	}
	outData->endEdit();
}

template<class T>
void StrainAssemblyMapping<T>::applyJT(
	const sofa::core::MechanicalParams * /*mparams*/,
	const sofa::type::vector<DataVecDeriv *> &dataVecOutForce,
	const sofa::type::vector<const DataVecDeriv *> &dataVecInForce)
{
	if (dataVecOutForce.empty() || dataVecInForce.empty())
		return;

	const VecDeriv &child = dataVecInForce[0]->getValue();
	std::size_t offset = 0;
	for (std::size_t r = 0; r < dataVecOutForce.size(); ++r) {
		VecDeriv &parent = *dataVecOutForce[r]->beginEdit();
		const std::size_t size = this->getFromModels()[r]->getSize();
		parent.resize(size);
		for (std::size_t i = 0; i < size && offset + i < child.size(); ++i)
			parent[i] += child[offset + i];
		dataVecOutForce[r]->endEdit();
		offset += size;
	}
}

template<class T>
void StrainAssemblyMapping<T>::applyJT(
	const sofa::core::ConstraintParams * /*cparams*/,
	const sofa::type::vector<DataMatrixDeriv *> &dataMatOutConst,
	const sofa::type::vector<const DataMatrixDeriv *> &dataMatInConst)
{
	if (dataMatOutConst.empty() || dataMatInConst.empty())
		return;

	std::vector<MatrixDeriv *> parentMatrices;
	parentMatrices.reserve(dataMatOutConst.size());
	for (auto *data : dataMatOutConst)
		parentMatrices.push_back(data->beginEdit());

	std::vector<std::size_t> offset(dataMatOutConst.size() + 1, 0);
	for (std::size_t r = 0; r < dataMatOutConst.size(); ++r)
		offset[r + 1] = offset[r] + this->getFromModels()[r]->getSize();

	const MatrixDeriv &child = dataMatInConst[0]->getValue();
	for (auto rowIt = child.begin(); rowIt != child.end(); ++rowIt) {
		for (auto colIt = rowIt.begin(); colIt != rowIt.end(); ++colIt) {
			const std::size_t childCol = static_cast<std::size_t>(colIt.index());
			for (std::size_t r = 0; r < dataMatOutConst.size(); ++r) {
				if (childCol < offset[r] || childCol >= offset[r + 1])
					continue;
				auto row = parentMatrices[r]->writeLine(rowIt.index());
				row.addCol(childCol - offset[r], colIt.val());
				break;
			}
		}
	}

	for (auto *data : dataMatOutConst)
		data->endEdit();
}

} // namespace Cosserat::mapping
