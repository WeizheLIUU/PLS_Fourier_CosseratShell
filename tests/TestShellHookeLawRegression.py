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

EXPECTED_ENERGY = 0.34228563495681974
EXPECTED_RESIDUAL = [
    -0.04069405965828995, -0.1412231881170616, 0.9229514518668414,
    0.7890775621026, 5.62280931324044, -0.3380002978145512,
    0.03822275121063651, -0.07940189748731234, 0.19778428195584818,
    -0.5805799988026845, 1.814353687260624, 0.9907486801780852,
    -0.02395902336362877, 0.17264809629223454, -1.0831735760282069,
    -0.6135497703858929, -5.425966674701323, 0.513151915139999,
    0.04553121919436534, 0.05924557490870522, -0.1368458230201652,
    -0.6147127506359513, -2.939268442743404, -0.9928671607765798,
]
EXPECTED_TANGENT_DIRECTION = [
    0.6441869184287361, -1.901143891010911, -0.3691487954544659,
    -0.12880132566001168, -3.7777415805127608, 10.798821487518596,
    0.21222035119235905, -0.34523682917994714, 0.008922127992186236,
    -1.3225806195299352, 0.692544339981563, 4.623356917235711,
    0.7120115466113799, 2.0423771034261207, 0.6291058087311711,
    3.8200455088102485, 4.17361971313555, -12.999678609758568,
    0.2568243016036753, 0.2232587203867052, 0.0507021062286848,
    -0.037606410108718624, 2.030836137055014, -4.143453751797178,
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
