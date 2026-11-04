/******************************************************************************
*                 SOFA, Simulation Open-Framework Architecture                *
*                    (c) 2006 INRIA, USTL, UJF, CNRS, MGH                     *
*                                                                             *
* This program is free software; you can redistribute it and/or modify it     *
* under the terms of the GNU Lesser General Public License as published by    *
* the Free Software Foundation; either version 2.1 of the License, or (at     *
* your option) any later version.                                             *
*                                                                             *
* This program is distributed in the hope that it will be useful, but WITHOUT *
* ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
* FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License *
* for more details.                                                           *
*                                                                             *
* You should have received a copy of the GNU Lesser General Public License    *
* along with this program. If not, see <http://www.gnu.org/licenses/>.        *
*******************************************************************************
* Authors: The SOFA Team and external contributors (see Authors.txt)          *
*                                                                             *
* Contact information: contact@sofa-framework.org                             *
******************************************************************************/
#pragma once

#include <CosseratShell/config.h>
#include <sofa/component/linearsystem/MatrixLinearSystem.h>

namespace sofa::component::linearsystem {

// Extend native SOFA assembly only where shell mass exposes independent state
// pairs. SOFA owns accumulator storage, projection, constraints and dispatch.
template<class TMatrix, class TVector>
class CosseratMatrixLinearSystem : public MatrixLinearSystem<TMatrix, TVector>
{
public:
    SOFA_CLASS(SOFA_TEMPLATE2(CosseratMatrixLinearSystem, TMatrix, TVector),
               SOFA_TEMPLATE2(MatrixLinearSystem, TMatrix, TVector));
    using Base = MatrixLinearSystem<TMatrix, TVector>;
    using Real = typename Base::Real;
    using PairMechanicalStates = typename Base::PairMechanicalStates;

protected:
    CosseratMatrixLinearSystem() = default;
    using IndependentContributors = typename Base::IndependentContributors;

    void assembleSystem(const core::MechanicalParams* mparams) override;
    typename BaseMatrixProjectionMethod<LocalMappedMatrixType<Real>>::SPtr
        createMatrixMapping(const PairMechanicalStates& pair) override;
    void associateLocalMatrixToComponents(const core::MechanicalParams* mparams) override;
    void makeLocalMatrixGroups(const core::MechanicalParams* mparams);
    void buildGroupsOfComponentAssociatedToMechanicalStates(
        std::map<PairMechanicalStates, GroupOfComponentsAssociatedToAPairOfMechanicalStates>& groups);
    template<Contribution c>
    void contribute(const core::MechanicalParams* mparams, IndependentContributors& contributors);
    template<Contribution c>
    void associateLocalMatrixTo(core::matrixaccumulator::get_component_type<c>* component,
                                const core::MechanicalParams* mparams);
};

} // namespace sofa::component::linearsystem
