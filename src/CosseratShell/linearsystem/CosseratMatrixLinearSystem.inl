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
#include <CosseratShell/linearsystem/CosseratMatrixLinearSystem.h>
#include <CosseratShell/linearsystem/MCBlockMatrixAccumulator.h>
#include <CosseratShell/forcefield/standard/CompatibleShellForceField.h>
#include <CosseratShell/mapping/CompatibleShellMapping.h>
#include <CosseratShell/linearsystem/ShellMatrixProjectionMethod.h>
#include <sofa/component/linearsystem/MatrixLinearSystem.inl>

namespace sofa::component::linearsystem {
template<class TMatrix,class TVector>
auto CosseratMatrixLinearSystem<TMatrix,TVector>::createMatrixMapping(const PairMechanicalStates& pair)
    -> typename BaseMatrixProjectionMethod<LocalMappedMatrixType<Real>>::SPtr
{
    return core::objectmodel::New<ShellMatrixProjectionMethod<LocalMappedMatrixType<Real>>>(pair);
}
// Prescribed interaction endpoints (notably the native mouse state) can live
// outside this solver subtree. They have zero increment in this solve, so no
// matrix block with an external row/column belongs in its global system.
inline bool cosseratStateInSolve(const simulation::MappingGraph& graph,
                                core::behavior::BaseMechanicalState* state)
{
    const auto& main=graph.getMainMechanicalStates();
    if (std::find(main.begin(),main.end(),state)!=main.end()) return true;
    if (!graph.hasAnyMappingInput(state)) return false;
    const auto parents=graph.getTopMostMechanicalStates(state);
    return std::any_of(parents.begin(),parents.end(),[&](auto* parent) {
        return std::find(main.begin(),main.end(),parent)!=main.end();
    });
}
inline bool shellPairMass(const core::behavior::BaseMass* mass)
{
    (void)mass;
    return false; // Current inertia uses native SOFA mapped mass assembly.
}

inline auto retrieveCosseratMechanicalStates(const core::behavior::StateAccessor* component)
{
    return retrieveAssociatedMechanicalState(component);
}
inline auto retrieveCosseratMechanicalStates(BaseMapping* component)
{
    return retrieveAssociatedMechanicalState(component);
}
inline auto retrieveCosseratMechanicalStates(const BaseMass* component)
{
    auto states = retrieveAssociatedMechanicalState(component);
    std::sort(states.begin(), states.end());
    states.erase(std::unique(states.begin(), states.end()), states.end());
    return states;
}

template<class TMatrix, class TVector>
template<Contribution c>
void CosseratMatrixLinearSystem<TMatrix, TVector>::contribute(
    const core::MechanicalParams* mparams, IndependentContributors& contributors)
{
    Base::template contribute<c>(mparams, contributors);
}

template<class TMatrix, class TVector>
void CosseratMatrixLinearSystem<TMatrix, TVector>::assembleSystem(const core::MechanicalParams* mparams)
{
    if (this->getSystemMatrix()->rowSize() == 0 || this->getSystemMatrix()->colSize() == 0)
    {
        msg_error() << "Global system matrix is not resized appropriately (" << this->getPathName() << ")";
        return;
    }

    SCOPED_TIMER_VARNAME(assembleSystemTimer, "AssembleSystem");

    {
        SCOPED_TIMER_VARNAME(buildMatricesTimer, "buildMatrices");

        simulation::TaskScheduler* taskScheduler = simulation::MainTaskSchedulerFactory::createInRegistry();
        assert(taskScheduler);

        if (this->d_parallelAssemblyIndependentMatrices.getValue() && taskScheduler && taskScheduler->getThreadCount() < 1)
        {
            taskScheduler->init(0);
        }

        const simulation::ForEachExecutionPolicy execution = this->d_parallelAssemblyIndependentMatrices.getValue() ?
            simulation::ForEachExecutionPolicy::PARALLEL :
            simulation::ForEachExecutionPolicy::SEQUENTIAL;

        const bool assembleStiffness = this->d_assembleStiffness.getValue();
        const bool assembleMass = this->d_assembleMass.getValue();
        const bool assembleDamping = this->d_assembleDamping.getValue();
        const bool assembleGeometricStiffness = this->d_assembleGeometricStiffness.getValue();

        int counter{};
        for (auto& c : this->m_independentContributors)
        {
            c.id = counter++;
        }

        simulation::forEach(execution, *taskScheduler,
            this->m_independentContributors.begin(), this->m_independentContributors.end(),
            [this, mparams, assembleStiffness, assembleMass, assembleDamping, assembleGeometricStiffness](IndependentContributors& contributors)
            {
                helper::ScopedAdvancedTimer timerContributors("buildContributors" + std::to_string(contributors.id));

                if (assembleStiffness)
                {
                    helper::ScopedAdvancedTimer timerStiffness("buildStiffness" + std::to_string(contributors.id));
                    contribute<Contribution::STIFFNESS>(mparams, contributors);
                }

                if (assembleMass)
                {
                    helper::ScopedAdvancedTimer timerMass("buildMass" + std::to_string(contributors.id));
                    contribute<Contribution::MASS>(mparams, contributors);
                }

                if (assembleDamping)
                {
                    helper::ScopedAdvancedTimer timerDamping("buildDamping" + std::to_string(contributors.id));
                    contribute<Contribution::DAMPING>(mparams, contributors);
                }

                if (assembleGeometricStiffness)
                {
                    helper::ScopedAdvancedTimer timerGeometricStiffness("buildGeometricStiffness" + std::to_string(contributors.id));
                    contribute<Contribution::GEOMETRIC_STIFFNESS>(mparams, contributors);
                }
            });
    }

    if (this->d_applyMappedComponents.getValue() && this->m_mappingGraph.hasAnyMapping())
    {
        this->assembleMappedMatrices(mparams);
    }

    if (this->d_applyProjectiveConstraints.getValue())
    {
        this->applyProjectiveConstraints(mparams);
    }
}

template <class TMatrix, class TVector>
void CosseratMatrixLinearSystem<TMatrix, TVector>::buildGroupsOfComponentAssociatedToMechanicalStates(
    std::map<PairMechanicalStates, GroupOfComponentsAssociatedToAPairOfMechanicalStates>& groups)
{
    const auto addComponents = [&](const auto& components, auto member)
    {
        for (auto* component : components)
            for (const auto& pair : generatePairs(retrieveCosseratMechanicalStates(component)))
                (groups[pair].*member).insert(component);
    };
    using Group = GroupOfComponentsAssociatedToAPairOfMechanicalStates;
    addComponents(this->m_forceFields, &Group::forcefieds);
    addComponents(this->m_masses, &Group::masses);
    addComponents(this->m_mechanicalMappings, &Group::mappings);
}

template <class TMatrix, class TVector>
void CosseratMatrixLinearSystem<TMatrix, TVector>::makeLocalMatrixGroups(const core::MechanicalParams* mparams)
{
    SOFA_UNUSED(mparams);
    const bool stiffness = this->d_assembleStiffness.getValue();
    const bool damping = this->d_assembleDamping.getValue();
    const bool mass = this->d_assembleMass.getValue();
    const bool geometric = this->d_assembleGeometricStiffness.getValue();
    this->m_localMappedMatrices.clear();
    std::map<PairMechanicalStates, GroupOfComponentsAssociatedToAPairOfMechanicalStates> groups;
    buildGroupsOfComponentAssociatedToMechanicalStates(groups);

    for (const auto& [pair, group] : groups)
    {
        const bool externalPair = !cosseratStateInSolve(this->m_mappingGraph,pair[0])
                               || !cosseratStateInSolve(this->m_mappingGraph,pair[1]);
        if (!externalPair && !this->m_mappingGraph.hasAnyMappingInput(pair[0])
            && !this->m_mappingGraph.hasAnyMappingInput(pair[1]))
            continue;

        // Preserve native SOFA's lookup order: each forcefield's K then B,
        // followed by masses and geometric mapping stiffness. A true result
        // stops lookup; assignment visits every enabled contribution.
        const auto visitGroup = [&](auto&& visit)
        {
            for (auto* component : group.forcefieds)
            {
                if (stiffness
                    && visit.template operator()<Contribution::STIFFNESS>(component)) return;
                if (damping
                    && visit.template operator()<Contribution::DAMPING>(component)) return;
            }
            if (mass)
                for (auto* component : group.masses)
                    if (visit.template operator()<Contribution::MASS>(component)) return;
            if (geometric)
                for (auto* component : group.mappings)
                    if (visit.template operator()<Contribution::GEOMETRIC_STIFFNESS>(component)) return;
        };
        std::shared_ptr<LocalMappedMatrixType<Real>> mat;
        bool hasContributors = false;
        visitGroup([&]<Contribution c>(auto* component)
        {
            hasContributors = true;
            mat = this->template getSharedMatrix<c>(component, pair);
            return bool(mat);
        });
        if (!hasContributors) continue;
        if (!mat) mat = std::make_shared<LocalMappedMatrixType<Real>>();

        std::optional<type::Vec2u> matrixSize;
        visitGroup([&]<Contribution c>(auto* component)
        {
            this->template setSharedMatrix<c>(component, pair, mat);
            if (!matrixSize)
                matrixSize = this->template getSharedMatrixSize<c>(component, pair);
            return false;
        });
        if (matrixSize) mat->resize((*matrixSize)[0], (*matrixSize)[1]);
        if (!externalPair) this->m_localMappedMatrices.emplace_back(pair, mat);
    }
}

template<class TMatrix, class TVector>
void CosseratMatrixLinearSystem<TMatrix, TVector>::associateLocalMatrixToComponents(const core::MechanicalParams* mparams)
{
    SCOPED_TIMER("InitializeSystem");

    // Native mouse springs are created and destroyed between animation steps.
    // Their matrix accumulators are slaves owned by the force field, so cached
    // raw pointers cease to be valid when it is removed. Purge all corresponding
    // lookup tables before clearing/reusing local matrices (and before an
    // allocator can reuse the old component address for another mouse spring).
    const auto purgeRemoved = []<class T>(const sofa::type::vector<T*>& live, auto& map)
    {
        for (auto it = map.begin(); it != map.end(); )
            if (std::find(live.begin(), live.end(), it->first) == live.end())
                it = map.erase(it);
            else
                ++it;
    };
    const auto purgeContribution = [&]<Contribution c>(const auto& live, auto& assembled)
    {
        auto& maps = this->template getLocalMatrixMap<c>();
        purgeRemoved(live, maps.componentLocalMatrix);
        purgeRemoved(live, maps.mappedLocalMatrix);
        purgeRemoved(live, maps.indexVerificationStrategy);
        purgeRemoved(live, assembled);
    };
    purgeContribution.template operator()<Contribution::STIFFNESS>(this->m_forceFields, this->m_stiffness);
    purgeContribution.template operator()<Contribution::DAMPING>(this->m_forceFields, this->m_damping);
    purgeContribution.template operator()<Contribution::MASS>(this->m_masses, this->m_mass);
    purgeContribution.template operator()<Contribution::GEOMETRIC_STIFFNESS>(this->m_mechanicalMappings, this->m_geometricStiffness);

    this->m_needClearLocalMatrices.updateIfDirty();
    if (this->m_needClearLocalMatrices.getValue())
    {
        this->cleanLocalMatrices();

        this->m_needClearLocalMatrices.setValue(false);
    }

    const sofa::Size totalSize = this->m_mappingGraph.getTotalNbMainDofs();
    this->d_matrixSize.setValue({totalSize, totalSize});
    this->m_discarder.m_globalMatrix = this->getSystemMatrix();

    {
        SCOPED_TIMER_VARNAME(resizeTimer, "resizeSystem");
        this->resizeSystem(totalSize);
    }
    {
        SCOPED_TIMER_VARNAME(clearSystemTimer, "clearSystem");
        this->clearSystem();

    }

    {
        SCOPED_TIMER_VARNAME(localMatricesTimer, "initializeLocalMatrices");

        const auto associate = [&]<Contribution c>(bool enabled, const auto& components)
        {
            if (enabled)
                for (auto* component : components)
                    associateLocalMatrixTo<c>(component, mparams);
        };
        associate.template operator()<Contribution::MASS>(
            this->d_assembleMass.getValue(), this->m_masses);
        associate.template operator()<Contribution::STIFFNESS>(
            this->d_assembleStiffness.getValue(), this->m_forceFields);
        associate.template operator()<Contribution::DAMPING>(
            this->d_assembleDamping.getValue(), this->m_forceFields);
        associate.template operator()<Contribution::GEOMETRIC_STIFFNESS>(
            this->d_assembleGeometricStiffness.getValue(), this->m_mechanicalMappings);

        makeLocalMatrixGroups(mparams);
        this->makeIndependentLocalMatrixGroups();
    }
}

template <class TMatrix, class TVector>
template <core::matrixaccumulator::Contribution c>
void CosseratMatrixLinearSystem<TMatrix, TVector>::associateLocalMatrixTo(
    sofa::core::matrixaccumulator::get_component_type<c>* component,
    const core::MechanicalParams* mparams)
{
    const sofa::type::vector<core::behavior::BaseMechanicalState*> mstates =
        retrieveCosseratMechanicalStates(component);
    if (mstates.empty())
    {
        msg_error() << "The component " << component->getPathName() << " is not associated to any mechanical state";
        return;
    }

    // generate all possible pairs of mechanical states
    const auto mstatesPairs = generatePairs(mstates);

    auto& matrixMaps = this->template getLocalMatrixMap<c>();

    // The factor that will be applied to all contributions from this component
    const auto factor = Inherit1::template getContributionFactor<c>(mparams, component);

    // index checking strategy
    auto& strategy = matrixMaps.indexVerificationStrategy[component];
    if (this->d_checkIndices.getValue() && !strategy)
    {
        strategy = this->makeIndexVerificationStrategy(component);
    }



    auto& componentLocalMatrix = matrixMaps.componentLocalMatrix[component];
    for (const auto& pairs : mstatesPairs)
    {
        auto* mstate0 = pairs[0];
        auto* mstate1 = pairs[1];

        const bool isMapped0 = this->getMappingGraph().hasAnyMappingInput(mstate0);
        const bool isMapped1 = this->getMappingGraph().hasAnyMappingInput(mstate1);
        const bool isAnyMapped = isMapped0 || isMapped1;

        // Pair-aware masses already provide blocks in their independent
        // physical coordinates.  Projecting those blocks once more through
        // the mapping graph would apply P twice (and, for a multi-input
        // nonlinear mapping such as Frames2Strain, creates an ill-conditioned
        // or singular contact system).  Forcefields remain mapped normally.
        const bool externalPair = !cosseratStateInSolve(this->m_mappingGraph,mstate0)
                               || !cosseratStateInSolve(this->m_mappingGraph,mstate1);
        // Route external blocks to isolated local storage; makeLocalMatrixGroups
        // excludes these from projection, while retaining the in-solve diagonal.
        bool useMappedAccumulator = isAnyMapped || externalPair;
        if constexpr (c == Contribution::MASS)
        {
            useMappedAccumulator = externalPair || (isAnyMapped && !shellPairMass(component));
        }

        auto it = componentLocalMatrix.find(pairs);
        if (it == componentLocalMatrix.end())
        {
            BaseAssemblingMatrixAccumulator<c>* mat { nullptr };
            if (useMappedAccumulator) //is component mapped?
            {
                AssemblingMappedMatrixAccumulator<c, Real>* mappedMatrix = this->template createLocalMappedMatrixT<c>(component, factor);

                matrixMaps.mappedLocalMatrix[component][pairs] = mappedMatrix;
                mat = mappedMatrix;
            }
            else
            {
                const bool mcBlock = dynamic_cast<CosseratShell::CompatibleShellForceField*>(component)
                                  || dynamic_cast<CosseratShell::CompatibleShellMapping*>(component);
                if(mcBlock && !this->d_checkIndices.getValue()) {
                    auto fast=core::objectmodel::New<MCBlockMatrixAccumulator<c>>();
                    configureCreatedMatrixComponent<c>(fast,component,factor,!this->notMuted());
                    mat=fast.get();
                } else mat = this->template createLocalMatrixT<c>(component, factor);
            }

            auto insertResult = componentLocalMatrix.insert({pairs, mat});
            it = insertResult.first;

            if constexpr (c == Contribution::STIFFNESS)
            {
                this->m_stiffness[component].setMatrixAccumulator(mat, mstate0, mstate1);
                this->m_stiffness[component].setMechanicalParams(mparams);
            }
            else if constexpr (c == Contribution::DAMPING)
            {
                this->m_damping[component].setMatrixAccumulator(mat, mstate0, mstate1);
                this->m_damping[component].setMechanicalParams(mparams);
            }
            else if constexpr (c == Contribution::GEOMETRIC_STIFFNESS)
            {
                this->m_geometricStiffness[component].setMatrixAccumulator(mat, mstate0, mstate1);
                this->m_geometricStiffness[component].setMechanicalParams(mparams);
            }
            else if constexpr (c == Contribution::MASS)
            {
                this->m_mass[component] = mat;

                if (isAnyMapped)
                {
                    assert(mstate0 == mstate1);
                    const auto parentMappings = this->m_mappingGraph.getBottomUpMappingsFrom(mstate0);
                    if (!parentMappings.empty())
                    {
                        const bool isMappingChainLinear =
                           std::all_of(parentMappings.begin(), parentMappings.end(),
                               [](const core::BaseMapping* mapping){ return mapping->isLinear(); });

                        // A component that exposes separate state-pair blocks must
                        // be assembled through those blocks.  Registering the
                        // legacy mapped-mass observer here makes contribute<MASS>
                        // skip the component entirely, which drops frame--base
                        // coupling for nonlinear multi-state mappings such as
                        // Frames2Strain followed by StrainAssembly.
                        if (isMappingChainLinear && !shellPairMass(component))
                        {
                            auto observer = std::make_shared<MappedMassMatrixObserver<Real>>();
                            observer->observe(component);
                            observer->observe(mstate0);
                            for (auto* parentMapping : parentMappings)
                            {
                                observer->observe(parentMapping);
                            }
                            observer->accumulator = mat;

                            this->m_mappedMassMatrixObservers.push_back(observer);
                        }
                    }
                }
            }
        }

        BaseAssemblingMatrixAccumulator<c>* localMatrix = it->second;
        if (!localMatrix)
        {
            dmsg_fatal() << "Local matrix is invalid";
        }

        localMatrix->setFactor(factor);

        const auto matrixSize1 = mstate0->getMatrixSize();
        const auto matrixSize2 = mstate1->getMatrixSize();
        if (!isAnyMapped) // mapped components don't add their contributions directly into the global matrix
        {
            localMatrix->setGlobalMatrix(this->getSystemMatrix());

            const auto position = this->m_mappingGraph.getPositionInGlobalMatrix(mstate0, mstate1);
            localMatrix->setPositionInGlobalMatrix(position);
        }
        localMatrix->setMatrixSize({matrixSize1, matrixSize2});
        if (auto* rangeStrategy = dynamic_cast<sofa::core::matrixaccumulator::RangeVerification*>(strategy.get()))
        {
            rangeStrategy->maxRowIndex = matrixSize1;
            rangeStrategy->maxColIndex = matrixSize2 - 1;
        }
    }

}

} // namespace sofa::component::linearsystem
