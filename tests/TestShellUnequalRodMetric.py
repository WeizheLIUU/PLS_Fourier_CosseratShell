"""Consistency checks for the reference metric with unequal rod lengths."""

import math

import Sofa


REST = [[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]] * 4
DEFORMED = [
    [0.18, -0.11, 0.07, 1.03, 0.08, -0.04],
    [-0.09, 0.16, 0.12, 0.97, -0.06, 0.09],
    [0.13, 0.05, -0.14, 1.01, 0.04, 0.06],
    [-0.17, 0.09, 0.08, 0.99, -0.03, -0.07],
]
DIRECTION = [
    0.31, -0.17, 0.23, 0.11, -0.07, 0.05,
    -0.19, 0.29, -0.13, -0.08, 0.14, 0.09,
    0.22, 0.06, -0.27, 0.13, 0.04, -0.12,
    -0.15, -0.21, 0.18, -0.09, 0.16, 0.07,
]
EPSILON = 1.0e-5


def shifted(values, scale):
    flat = [component for row in values for component in row]
    moved = [value + scale * direction for value, direction in zip(flat, DIRECTION)]
    return [moved[index:index + 6] for index in range(0, len(moved), 6)]


def add_case(root, name, position):
    node = root.addChild(name)
    node.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="state",
        position=position,
        rest_position=REST,
    )
    return node.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="forcefield",
        nRods=2,
        nSections=2,
        length=0.4,
        rodLengths=[0.37, 0.43],
        geometryMode="custom",
        width=0.12,
        basePositions=[0.0, -0.06, 0.0, 0.0, 0.06, 0.02],
        closed=False,
        youngModulus=2.3e5,
        poissonRatio=0.31,
        shellThickness=0.004,
        shearCorrection=5.0 / 6.0,
        drillingCorrection=0.7,
        parallelAssembly=False,
        enableDiagnostics=True,
    )


class MetricConsistency(Sofa.Core.Controller):
    def __init__(self, cases):
        super().__init__()
        self.cases = cases
        self.done = False

    @staticmethod
    def residual(forcefield):
        return [float(value) for value in forcefield.lastInternalResidual.value]

    def onAnimateBeginEvent(self, _event):
        if self.done:
            return
        self.done = True

        centre = self.cases["deformed"]
        plus = self.cases["deformed_plus"]
        minus = self.cases["deformed_minus"]
        energy_fd = (float(plus.lastEnergy.value) - float(minus.lastEnergy.value)) / (2.0 * EPSILON)
        energy_analytic = sum(
            value * direction
            for value, direction in zip(self.residual(centre), DIRECTION)
        )
        energy_scale = max(1.0, abs(energy_fd), abs(energy_analytic))
        energy_relative_error = abs(energy_fd - energy_analytic) / energy_scale

        deformed_residual_fd = [
            (positive - negative) / (2.0 * EPSILON)
            for positive, negative in zip(
                self.residual(plus), self.residual(minus)
            )
        ]
        deformed_tangent = [float(value) for value in centre.lastTangentMatrix.value]
        size = len(DIRECTION)
        deformed_tangent_direction = [
            sum(
                deformed_tangent[row * size + column] * DIRECTION[column]
                for column in range(size)
            )
            for row in range(size)
        ]
        deformed_tangent_error = math.sqrt(sum(
            (finite - analytic) ** 2
            for finite, analytic in zip(deformed_residual_fd, deformed_tangent_direction)
        ))
        deformed_tangent_scale = max(
            1.0,
            math.sqrt(sum(value * value for value in deformed_residual_fd)),
            math.sqrt(sum(value * value for value in deformed_tangent_direction)),
        )
        deformed_tangent_relative_error = deformed_tangent_error / deformed_tangent_scale
        deformed_residual_norm = math.sqrt(sum(
            value * value for value in self.residual(centre)
        ))

        reference = self.cases["reference"]
        reference_plus = self.cases["reference_plus"]
        reference_minus = self.cases["reference_minus"]
        reference_residual_norm = math.sqrt(sum(
            value * value for value in self.residual(reference)
        ))
        reference_energy = abs(float(reference.lastEnergy.value))
        residual_fd = [
            (positive - negative) / (2.0 * EPSILON)
            for positive, negative in zip(
                self.residual(reference_plus), self.residual(reference_minus)
            )
        ]
        tangent = [float(value) for value in reference.lastTangentMatrix.value]
        tangent_direction = [
            sum(tangent[row * size + column] * DIRECTION[column] for column in range(size))
            for row in range(size)
        ]
        tangent_error = math.sqrt(sum(
            (finite - analytic) ** 2
            for finite, analytic in zip(residual_fd, tangent_direction)
        ))
        tangent_scale = max(
            1.0,
            math.sqrt(sum(value * value for value in residual_fd)),
            math.sqrt(sum(value * value for value in tangent_direction)),
        )
        tangent_relative_error = tangent_error / tangent_scale

        energy_second_fd = (
            float(reference_plus.lastEnergy.value)
            - 2.0 * float(reference.lastEnergy.value)
            + float(reference_minus.lastEnergy.value)
        ) / (EPSILON * EPSILON)
        energy_second_analytic = sum(
            direction * value
            for direction, value in zip(DIRECTION, tangent_direction)
        )

        print(
            "Unequal-rod metric consistency: "
            f"reference_energy={reference_energy:.3e}, "
            f"reference_residual={reference_residual_norm:.3e}, "
            f"deformed_energy={float(centre.lastEnergy.value):.9e}, "
            f"deformed_residual={deformed_residual_norm:.9e}, "
            f"energy_gradient={energy_relative_error:.3e}, "
            f"deformed_material_tangent_vs_full_hessian={deformed_tangent_relative_error:.3e}, "
            f"reference_tangent={tangent_relative_error:.3e}, "
            f"energy_fd={energy_fd:.9e}, energy_analytic={energy_analytic:.9e}, "
            f"fd_norm={math.sqrt(sum(value * value for value in residual_fd)):.9e}, "
            f"K_norm={math.sqrt(sum(value * value for value in tangent_direction)):.9e}, "
            f"energy_second_fd={energy_second_fd:.9e}, "
            f"energy_second_analytic={energy_second_analytic:.9e}"
        )
        if (
            reference_energy > 1.0e-12
            or reference_residual_norm > 1.0e-10
            or energy_relative_error > 2.0e-6
            or tangent_relative_error > 2.0e-5
        ):
            raise RuntimeError("Unequal-rod reference metric consistency failed")


def createScene(root):
    root.addObject(
        "RequiredPlugin",
        pluginName=["Cosserat", "Sofa.Component.StateContainer"],
    )
    root.addObject("DefaultAnimationLoop")
    cases = {
        "deformed": add_case(root, "deformed", DEFORMED),
        "deformed_plus": add_case(root, "deformed_plus", shifted(DEFORMED, EPSILON)),
        "deformed_minus": add_case(root, "deformed_minus", shifted(DEFORMED, -EPSILON)),
        "reference": add_case(root, "reference", REST),
        "reference_plus": add_case(root, "reference_plus", shifted(REST, EPSILON)),
        "reference_minus": add_case(root, "reference_minus", shifted(REST, -EPSILON)),
    }
    root.addObject(MetricConsistency(cases))
    return root
