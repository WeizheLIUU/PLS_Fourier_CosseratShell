"""Regression data for the nonlinear shell residual and analytic tangent."""

import json

import Sofa


POSITIONS = [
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

EXPECTED_ENERGY = 0.3061486234310051
EXPECTED_RESIDUAL = [
    -0.03843391018908282, -0.15108419110471033, 0.8081066477949568,
    0.6164445017030291, 5.20205906616175, -0.31877738132329586,
    0.03973506454680578, -0.0818477362393526, 0.17332520003268392,
    -0.5593315128523852, 1.9021816673144394, 1.0976046579633,
    -0.015934009214075395, 0.18161835691968284, -0.9367946915715795,
    -0.44839408888751003, -4.791067016010951, 0.40186728867570864,
    0.04651486575211802, 0.06063495648692119, -0.11229764196277438,
    -0.4723731437073895, -2.075793238143409, -0.9625987852263324,
]
EXPECTED_TANGENT_DIRECTION = [
    0.6710149467626149, -2.0302716761269086, 0.10457732952501912,
    -0.7750615600685447, -1.8611820450943626, 11.528587928844662,
    0.24612139084307577, -0.37852799879194515, 0.13629204920134783,
    -2.1091193531937145, 1.8465158616041795, 5.906357516947465,
    0.744196870422424, 2.1796180247872523, 0.18941169680600167,
    4.601516514990687, 1.6653128665191848, -13.49384961651836,
    0.2577399555443268, 0.2474765136701776, 0.0070497984483130416,
    -0.07090341074731793, 0.9053956767786244, -3.357906838471533,
]


class ShellDiagnostics(Sofa.Core.Controller):
    def __init__(self, forcefield):
        super().__init__()
        self.forcefield = forcefield
        self.done = False

    def onAnimateBeginEvent(self, _event):
        if self.done:
            return
        self.done = True
        residual = [float(value) for value in self.forcefield.lastInternalResidual.value]
        tangent_flat = [float(value) for value in self.forcefield.lastTangentMatrix.value]
        size = len(residual)
        if len(tangent_flat) != size * size:
            raise RuntimeError("ShellHookeLawForceField tangent diagnostic size changed")
        tangent_direction = [
            sum(tangent_flat[row * size + col] * DIRECTION[col] for col in range(size))
            for row in range(size)
        ]
        values = {
            "energy": float(self.forcefield.lastEnergy.value),
            "residual": residual,
            "tangent_direction": tangent_direction,
        }
        energy_error = abs(values["energy"] - EXPECTED_ENERGY)
        residual_error = max(
            abs(value - reference)
            for value, reference in zip(residual, EXPECTED_RESIDUAL)
        )
        tangent_error = max(
            abs(value - reference)
            for value, reference in zip(tangent_direction, EXPECTED_TANGENT_DIRECTION)
        )
        if max(energy_error, residual_error, tangent_error) > 1.0e-12:
            raise RuntimeError(
                "ShellHookeLawForceField regression: "
                f"energy={energy_error:.3e}, residual={residual_error:.3e}, "
                f"tangent={tangent_error:.3e}"
            )
        print(
            "ShellHookeLawForceField errors: "
            f"energy={energy_error:.3e}, residual={residual_error:.3e}, "
            f"tangent={tangent_error:.3e}"
        )
        print("SHELL_HOOKE_DIAGNOSTICS=" + json.dumps(values, separators=(",", ":")))


def createScene(root):
    root.addObject("RequiredPlugin", pluginName=["Cosserat"])
    root.addObject("DefaultAnimationLoop")
    root.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="state",
        position=POSITIONS,
        rest_position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]] * 4,
    )
    forcefield = root.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_forcefield",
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
    root.addObject(ShellDiagnostics(forcefield))
    return root
