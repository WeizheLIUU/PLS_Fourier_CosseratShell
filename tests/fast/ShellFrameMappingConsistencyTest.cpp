#include <Cosserat/mapping/ShellFrameMapping.h>
#include <liegroups/SE3.h>
#include <sofa/component/statecontainer/MechanicalObject.h>
#include <sofa/core/objectmodel/SPtr.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/testing/BaseTest.h>
#include <sofa/type/Quat.h>
#include <sofa/type/Vec.h>
#include <sofa/type/vector.h>

namespace Cosserat::mapping::testing {

using InTypes = sofa::defaulttype::Rigid3Types;
using OutTypes = sofa::defaulttype::Vec3Types;
using Mapping = ShellFrameMapping<InTypes, OutTypes>;
using InDataVecCoord = Mapping::InDataVecCoord;
using InDataVecDeriv = Mapping::InDataVecDeriv;
using OutDataVecCoord = Mapping::OutDataVecCoord;
using OutDataVecDeriv = Mapping::OutDataVecDeriv;
using InMechanicalObject = sofa::component::statecontainer::MechanicalObject<InTypes>;
using OutMechanicalObject = sofa::component::statecontainer::MechanicalObject<OutTypes>;

class PublicShellFrameMapping final : public Mapping {
   public:
    PublicShellFrameMapping() = default;
    ~PublicShellFrameMapping() override = default;
};

InTypes::Coord pose(double x, double y, double z) {
    return {sofa::type::Vec3(x, y, z), sofa::type::Quat<SReal>(0.0, 0.0, 0.0, 1.0)};
}

InTypes::Deriv rigidDerivative(double scale) {
    InTypes::Deriv value;
    for (std::size_t i = 0; i < 6; ++i) {
        value[i] = scale * static_cast<double>(i + 1);
    }
    return value;
}

TEST(ShellFrameMappingConsistency, OpenAndClosedOutputIndexing) {
    PublicShellFrameMapping mapping;
    mapping.d_samplesPerStrip.setValue(1);
    mapping.d_samplesPerSection.setValue(1);

    InDataVecCoord rod0;
    InDataVecCoord rod1;
    InDataVecCoord rod2;
    rod0.setValue({pose(0.0, -1.0, 0.0), pose(1.0, -1.0, 0.0)});
    rod1.setValue({pose(0.0, 0.0, 0.0), pose(1.0, 0.0, 0.0)});
    rod2.setValue({pose(0.0, 1.0, 0.0), pose(1.0, 1.0, 0.0)});

    const sofa::type::vector<const InDataVecCoord *> inputs{&rod0, &rod1, &rod2};
    OutDataVecCoord output;
    const sofa::type::vector<OutDataVecCoord *> outputs{&output};

    mapping.d_closed.setValue(false);
    mapping.apply(nullptr, outputs, inputs);
    EXPECT_EQ(output.getValue().size(), 8u);

    mapping.d_closed.setValue(true);
    mapping.apply(nullptr, outputs, inputs);
    EXPECT_EQ(output.getValue().size(), 12u);
}

TEST(ShellFrameMappingConsistency, ApplyJAndApplyJTSatisfyVirtualWork) {
    PublicShellFrameMapping mapping;
    mapping.d_samplesPerStrip.setValue(2);
    mapping.d_samplesPerSection.setValue(2);
    mapping.d_closed.setValue(false);

    const auto rod0 = sofa::core::objectmodel::New<InMechanicalObject>();
    const auto rod1 = sofa::core::objectmodel::New<InMechanicalObject>();
    const auto shell = sofa::core::objectmodel::New<OutMechanicalObject>();
    rod0->resize(2);
    rod1->resize(2);
    {
        auto positions = rod0->writePositions();
        positions[0] = pose(0.0, -0.4, 0.1);
        positions[1] = pose(0.8, -0.3, 0.2);
    }
    {
        auto positions = rod1->writePositions();
        positions[0] = pose(0.1, 0.5, -0.1);
        positions[1] = pose(0.9, 0.6, 0.3);
    }
    mapping.addInputModel(rod0.get());
    mapping.addInputModel(rod1.get());
    mapping.addOutputModel(shell.get());

    const sofa::type::vector<const InDataVecCoord *> positions{
        rod0->read(sofa::core::vec_id::read_access::position),
        rod1->read(sofa::core::vec_id::read_access::position)};

    OutDataVecCoord outputPosition;
    const sofa::type::vector<OutDataVecCoord *> outputPositions{&outputPosition};
    mapping.apply(nullptr, outputPositions, positions);

    InDataVecDeriv rod0Velocity;
    InDataVecDeriv rod1Velocity;
    rod0Velocity.setValue({rigidDerivative(0.07), rigidDerivative(-0.04)});
    rod1Velocity.setValue({rigidDerivative(0.03), rigidDerivative(0.09)});
    const sofa::type::vector<const InDataVecDeriv *> velocities{&rod0Velocity, &rod1Velocity};

    OutDataVecDeriv outputVelocity;
    const sofa::type::vector<OutDataVecDeriv *> outputVelocities{&outputVelocity};
    mapping.applyJ(nullptr, outputVelocities, velocities);

    OutTypes::VecDeriv pointForces(outputVelocity.getValue().size());
    for (std::size_t point = 0; point < pointForces.size(); ++point) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            pointForces[point][axis] = 0.013 * static_cast<double>((point + 1) * (axis + 2));
        }
    }
    OutDataVecDeriv outputForce;
    outputForce.setValue(pointForces);
    const sofa::type::vector<const OutDataVecDeriv *> outputForces{&outputForce};

    InDataVecDeriv rod0Force;
    InDataVecDeriv rod1Force;
    rod0Force.setValue(InTypes::VecDeriv(2));
    rod1Force.setValue(InTypes::VecDeriv(2));
    const sofa::type::vector<InDataVecDeriv *> inputForces{&rod0Force, &rod1Force};
    mapping.applyJT(nullptr, inputForces, outputForces);

    double outputWork = 0.0;
    for (std::size_t point = 0; point < pointForces.size(); ++point) {
        outputWork += pointForces[point] * outputVelocity.getValue()[point];
    }

    double inputWork = 0.0;
    const InTypes::VecDeriv inputVelocities[] = {rod0Velocity.getValue(), rod1Velocity.getValue()};
    const InTypes::VecDeriv inputForceValues[] = {rod0Force.getValue(), rod1Force.getValue()};
    for (std::size_t rod = 0; rod < 2; ++rod) {
        for (std::size_t frame = 0; frame < inputVelocities[rod].size(); ++frame) {
            inputWork += inputVelocities[rod][frame] * inputForceValues[rod][frame];
        }
    }

    EXPECT_NEAR(outputWork, inputWork, 1.0e-11);
}

TEST(LieGroupsConsistency, SE3ExpLogInverseAndAction) {
    using SE3 = sofa::component::cosserat::liegroups::SE3<double>;
    SE3::TangentVector tangent;
    tangent << 0.12, -0.08, 0.05, 0.3, -0.2, 0.1;

    const SE3 transform = SE3::computeExp(tangent);
    EXPECT_TRUE(transform.computeLog().isApprox(tangent, 1.0e-11));
    const SE3 identity = transform.compose(transform.computeInverse());
    EXPECT_TRUE(identity.rotation().matrix().isApprox(SE3::Matrix3::Identity(), 1.0e-11));
    EXPECT_TRUE(identity.translation().isZero(1.0e-11));

    const SE3::Vector3 point(0.4, -0.1, 0.2);
    const auto recovered = transform.computeInverse().computeAction(transform.computeAction(point));
    EXPECT_TRUE(recovered.isApprox(point, 1.0e-11));
}

}  // namespace Cosserat::mapping::testing
