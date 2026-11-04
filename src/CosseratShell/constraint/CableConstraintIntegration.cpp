#include <CosseratShell/config.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/core/ConstraintParams.h>
#include <sofa/core/BaseMapping.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/core/objectmodel/ScriptEvent.h>
#include <sofa/core/objectmodel/MouseEvent.h>
#include <sofa/core/objectmodel/KeypressedEvent.h>
#include <sofa/core/behavior/LagrangianConstraint.h>
#include <sofa/core/behavior/ConstraintSolver.h>
#include <sofa/core/behavior/ForceField.h>
#include <sofa/core/behavior/BaseLocalForceFieldMatrix.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/Mat.h>
#include <SoftRobots/component/behavior/SoftRobotsConstraint.h>

namespace CosseratShell
{
using CableTypes = sofa::defaulttype::Vec3Types;
using NativeCable = softrobots::behavior::SoftRobotsConstraint<CableTypes>;
// Reset SOFA's dynamically allocated prestress vectors, including non-cable
// constraints (e.g. the prescribed twisting fixture), in the common scene.
class SOFA_COSSERATSHELL_API CosseratConstraintReset final : public sofa::core::objectmodel::BaseObject
{
  public:
    SOFA_CLASS(CosseratConstraintReset, sofa::core::objectmodel::BaseObject);
    sofa::SingleLink<CosseratConstraintReset, sofa::core::behavior::ConstraintSolver,
                     sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK> l_solver;
    CosseratConstraintReset() : l_solver(initLink("constraintSolver", "Native constraint solver owning prestress vectors"))
    {
        f_listening.setValue(true);
    }
    void init() override
    {
        if (!l_solver.get())
        {
            d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
            msg_error() << "Requires the scene's constraint solver";
        }
    }
    void handleEvent(sofa::core::objectmodel::Event* event) override
    {
        if (!l_solver.get() ||
            (!sofa::core::objectmodel::MouseEvent::checkEventType(event) &&
             !sofa::core::objectmodel::KeypressedEvent::checkEventType(event))) return;
        // The native picker inserts mouse states after scene initialization.
        // FreeMotion reads the solver's multiplier IDs before prepareStates()
        // can allocate them on those new states. Refresh the native solver's
        // bookkeeping before the next animation step, only when an ID is absent.
        // Existing multiplier vectors are retained by its native realloc path.
        const auto lambda = l_solver->getLambda();
        std::vector<sofa::core::behavior::BaseMechanicalState*> states;
        getContext()->getObjects(states, sofa::core::objectmodel::BaseContext::SearchDown);
        for (auto* state : states)
            if (lambda.getId(state).isNull())
            {
                l_solver->init();
                break;
            }
    }
    void reset() override
    {
        if (!l_solver.get()) return;
        const auto lambda = l_solver->getLambda();
        std::vector<sofa::core::behavior::BaseMechanicalState*> states;
        getContext()->getObjects(states, sofa::core::objectmodel::BaseContext::SearchDown);
        for (auto* state : states)
            if (!lambda.getId(state).isNull())
                state->resetForce(sofa::core::ExecParams::defaultInstance(), lambda.getId(state));
    }
};
// SofaPython3 26.06 controllers do not override BaseObject::reset/cleanup.
// Forward those native lifecycle calls as standard SOFA events, without a
// Python dependency or any change to SOFA itself. Used only by external I/O scenes.
class SOFA_COSSERATSHELL_API CosseratExternalControlLifecycle final
    : public sofa::core::objectmodel::BaseObject
{
  public:
    SOFA_CLASS(CosseratExternalControlLifecycle, sofa::core::objectmodel::BaseObject);
    void reset() override { emit("cosserat_external_control_reset"); }
    void cleanup() override { emit("cosserat_external_control_close"); }

  private:
    void emit(const char* name)
    {
        sofa::core::objectmodel::ScriptEvent event(nullptr, name);
        getContext()->propagateEvent(sofa::core::ExecParams::defaultInstance(), &event);
    }
};
// SoftRobots 26.06 CableModel::storeLambda reports tension but does not write
// the motion-space multiplier. This zero-row companion supplies that missing
// transfer, without adding another constraint or changing its resolution.
class SOFA_COSSERATSHELL_API CableConstraintForceTransfer final
    : public sofa::core::behavior::LagrangianConstraint<CableTypes>
{
  public:
    SOFA_CLASS(CableConstraintForceTransfer,
               SOFA_TEMPLATE(sofa::core::behavior::LagrangianConstraint, CableTypes));
    using Inherit = sofa::core::behavior::LagrangianConstraint<CableTypes>;
    sofa::SingleLink<CableConstraintForceTransfer, sofa::core::behavior::BaseLagrangianConstraint,
                     sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
        l_cable;
    sofa::SingleLink<CableConstraintForceTransfer, sofa::core::BaseMapping,
                     sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
        l_frameMapping, l_guideMapping;
    sofa::Data<CableTypes::VecDeriv> d_force;
    sofa::Data<unsigned>* index = nullptr;
    sofa::core::MultiVecDerivId lastLambda = sofa::core::MultiVecDerivId::null();
    CableConstraintForceTransfer()
        : l_cable(initLink("cable", "Same-node SoftRobots CableConstraint")),
          l_frameMapping(initLink("frameMapping", "Optional parent shell frame mapping")),
          l_guideMapping(initLink("guideMapping", "Optional direct rigid guide mapping")),
          d_force(initData(&d_force, "transferredForce", "Last motion-space cable force"))
    {
    }
    void init() override
    {
        Inherit::init();
        if (l_cable.get() && l_cable.get()->getContext() == getContext() &&
            l_cable.get()->getClassName() == "CableConstraint")
            index = dynamic_cast<sofa::Data<unsigned>*>(l_cable.get()->findData("constraintIndex"));
        if (!index)
        {
            d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
            msg_error() << "Requires same-node SoftRobots CableConstraint with constraintIndex";
        }
        if (bool(l_frameMapping.get()) != bool(l_guideMapping.get()))
        {
            index = nullptr;
            d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
            msg_error() << "frameMapping and guideMapping must be provided together";
        }
        else if (l_frameMapping.get() &&
                 (!dynamic_cast<NativeCable*>(l_cable.get()) ||
                  l_frameMapping->getClassName() != "CompatibleShellMapping" ||
                  l_guideMapping->getClassName() != "RigidMapping" ||
                  l_frameMapping->getTo().size() != 1 ||
                  l_guideMapping->getFrom().size() != 1 ||
                  l_guideMapping->getTo().size() != 1 ||
                  l_frameMapping->getTo()[0] != l_guideMapping->getFrom()[0] ||
                  l_guideMapping->getTo()[0] != getMState()))
        {
            index = nullptr;
            d_componentState.setValue(sofa::core::objectmodel::ComponentState::Invalid);
            msg_error() << "Expected a Vec3 cable on the linked Compatible frame / RigidMapping chain";
        }
    }
    void buildConstraintMatrix(const sofa::core::ConstraintParams*, DataMatrixDeriv&, unsigned&,
                               const DataVecCoord&) override
    {
    }
    void getConstraintViolation(const sofa::core::ConstraintParams*,
                                sofa::linearalgebra::BaseVector*, const DataVecCoord&,
                                const DataVecDeriv&) override
    {
    }
    void getConstraintResolution(const sofa::core::ConstraintParams*,
                                 std::vector<sofa::core::behavior::ConstraintResolution*>&,
                                 unsigned&) override
    {
    }
    void storeLambda(const sofa::core::ConstraintParams* p, sofa::core::MultiVecDerivId dest,
                     const sofa::linearalgebra::BaseVector* lambda) override
    {
        if (!index)
            return;
        lastLambda = dest;
        // ConstraintStoreLambdaVisitor runs after the independent positions
        // are corrected, before FreeMotion propagates the new positions.
        // Compatible applyJT uses those corrected strains immediately. Refresh its
        // rigid child too, so both Jacobian transposes use the same geometry.
        // This updates dependent positions only, not the constraint solution.
        if (l_frameMapping.get())
        {
            sofa::core::MechanicalParams mp(*p);
            const auto position = sofa::core::vec_id::write_access::position;
            l_frameMapping->apply(&mp, position, position);
            l_guideMapping->apply(&mp, position, position);
        }
        auto* state = getMState();
        // Re-evaluate SoftRobots' own cable gradient at the corrected route
        // for NEXT step's lagged-tension geometric stiffness. In particular,
        // an internal cable must exert zero net spatial force and moment on
        // a floating shell. An old spatial gradient at new guide positions
        // violates that property. Do not overwrite the solve's constraint J.
        DataMatrixDeriv refreshed;
        const MatrixDeriv* J = &p->readJ(state)->getValue();
        if (l_frameMapping.get())
        {
            unsigned rowIndex = index->getValue();
            auto* cable = dynamic_cast<NativeCable*>(l_cable.get());
            cable->buildConstraintMatrix(p, refreshed, rowIndex,
                *state->read(sofa::core::vec_id::read_access::position));
            J = &refreshed.getValue();
        }
        const auto row = J->readLine(index->getValue());
        CableTypes::VecDeriv reported(state->getSize());
        auto* data = dest[state].write();
        auto& out = *data->beginEdit();
        out.resize(state->getSize());
        for (auto col = row.begin(); col != row.end(); ++col)
        {
            const auto f = col.val() * lambda->element(index->getValue());
            out[col.index()] += f;
            reported[col.index()] += f;
        }
        data->endEdit();
        d_force.setValue(reported);
    }
    void reset() override
    {
        // SOFA's generic state reset does not clear dynamically allocated
        // constraint multipliers; CableModel::reset restores length only.
        // No cable prestress may survive a reset to the unloaded reference.
        Inherit::reset();
        if (l_cable.get())
            if (auto* force = dynamic_cast<sofa::Data<SReal>*>(l_cable->findData("force")))
                force->setValue(0);
        auto clear = [&](sofa::core::BaseState* state)
        {
            auto* mechanical = dynamic_cast<sofa::core::behavior::BaseMechanicalState*>(state);
            if (mechanical && !lastLambda.getId(state).isNull())
                mechanical->resetForce(sofa::core::ExecParams::defaultInstance(), lastLambda.getId(state));
        };
        clear(getMState());
        if (l_frameMapping.get())
        {
            for (auto* state : l_frameMapping->getFrom()) clear(state);
            for (auto* state : l_frameMapping->getTo()) clear(state);
        }
        d_force.setValue(CableTypes::VecDeriv(getMState() ? getMState()->getSize() : 0));
    }
};
// The constraint supplies -lambda grad(length). Its spatial derivative is
// -lambda Hess(length); SOFA's mapped geometric term accounts for dJ_mapping.
// Only the tangent is added here: the constraint solver already applies force.
class SOFA_COSSERATSHELL_API CableConstraintTangentForceField final
    : public sofa::core::behavior::ForceField<CableTypes>
{
  public:
    SOFA_CLASS(CableConstraintTangentForceField,
               SOFA_TEMPLATE(sofa::core::behavior::ForceField, CableTypes));
    sofa::Data<sofa::type::vector<unsigned>> d_indices;
    sofa::Data<SReal> d_tension;
    CableConstraintTangentForceField()
        : d_indices(
              initData(&d_indices, "indices", "Same ordered indices as the internal cable route")),
          d_tension(initData(&d_tension, SReal(0), "tension",
                             "Link to CableConstraint.force, a nonnegative impulse in the "
                             "EulerImplicitSolver / FreeMotion chain"))
    {
    }
    void addForce(const sofa::core::MechanicalParams*, DataVecDeriv&, const DataVecCoord&,
                  const DataVecDeriv&) override
    {
    }
    SReal getPotentialEnergy(const sofa::core::MechanicalParams*,
                             const DataVecCoord&) const override
    {
        return 0;
    }
    template <class F> void segments(F f) const
    {
        const auto& x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
        const auto& ids = d_indices.getValue();
        // EulerImplicitSolver's constraint correction has velocity factor 1,
        // hence CableConstraint.force is lambda (impulse). FreeMotion likewise
        // divides its stored multiplier by dt before mapping geometric stiffness.
        const double dt = getContext()->getDt();
        const double tension = dt > 0 ? std::max(0., d_tension.getValue()) / dt : 0;
        if (tension == 0)
            return;
        for (unsigned k = 1; k < ids.size(); ++k)
        {
            unsigned a = ids[k - 1], b = ids[k];
            auto t = x.at(b) - x.at(a);
            double L = t.norm();
            if (L < 1e-12)
                continue;
            t /= L;
            sofa::type::Mat3x3d H;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    H[i][j] = tension / L * ((i == j ? 1. : 0.) - t[i] * t[j]);
            f(a, b, H);
        }
    }
    void addDForce(const sofa::core::MechanicalParams* p, DataVecDeriv& output,
                   const DataVecDeriv& input) override
    {
        auto& out = *output.beginEdit();
        const auto& dx = input.getValue();
        out.resize(dx.size());
        segments(
            [&](unsigned a, unsigned b, const auto& H)
            {
                auto v = p->kFactor() * (H * (dx[b] - dx[a]));
                out[a] += v;
                out[b] -= v;
            });
        output.endEdit();
    }
    void addKToMatrix(sofa::linearalgebra::BaseMatrix* K, SReal factor, unsigned& offset) override
    {
        segments(
            [&](unsigned a, unsigned b, const auto& H)
            {
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                    {
                        double h = factor * H[i][j];
                        K->add(offset + 3 * a + i, offset + 3 * a + j, -h);
                        K->add(offset + 3 * b + i, offset + 3 * b + j, -h);
                        K->add(offset + 3 * a + i, offset + 3 * b + j, h);
                        K->add(offset + 3 * b + i, offset + 3 * a + j, h);
                    }
            });
    }
    void buildStiffnessMatrix(sofa::core::behavior::StiffnessMatrix* K) override
    {
        auto d = K->getForceDerivativeIn(this->mstate).withRespectToPositionsIn(this->mstate);
        segments(
            [&](unsigned a, unsigned b, const auto& H)
            {
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                    {
                        double h = H[i][j];
                        d(3 * a + i, 3 * a + j) += -h;
                        d(3 * b + i, 3 * b + j) += -h;
                        d(3 * a + i, 3 * b + j) += h;
                        d(3 * b + i, 3 * a + j) += h;
                    }
            });
    }
};
void registerCableConstraintIntegration(sofa::core::ObjectFactory* f)
{
    f->registerObjects(sofa::core::ObjectRegistrationData(
        "Forward native reset and cleanup to external-control Python subscribers.")
        .add<CosseratExternalControlLifecycle>());
    f->registerObjects(sofa::core::ObjectRegistrationData(
        "Clear native constraint prestress on reset of a Cosserat scene.").add<CosseratConstraintReset>());
    f->registerObjects(
        sofa::core::ObjectRegistrationData(
            "Transfer SoftRobots cable multipliers for complete mapped prestress stiffness.")
            .add<CableConstraintForceTransfer>());
    f->registerObjects(
        sofa::core::ObjectRegistrationData("Analytic internal cable route tangent; tension "
                                           "resolution remains SoftRobots CableConstraint.")
            .add<CableConstraintTangentForceField>());
}
} // namespace CosseratShell
