"""Regression test for exact CosseratMass force assembly at a deformed state."""

import json

import Sofa


POSITIONS = [
    [0.18, -0.11, 0.07, 1.03, 0.08, -0.04],
    [-0.09, 0.16, 0.12, 0.97, -0.06, 0.09],
    [0.13, 0.05, -0.14, 1.01, 0.04, 0.06],
    [-0.17, 0.09, 0.08, 0.99, -0.03, -0.07],
]

VELOCITIES = [
    [0.31, -0.17, 0.23, 0.11, -0.07, 0.05],
    [-0.19, 0.29, -0.13, -0.08, 0.14, 0.09],
    [0.22, 0.06, -0.27, 0.13, 0.04, -0.12],
    [-0.15, -0.21, 0.18, -0.09, 0.16, 0.07],
]

MASS_DIRECTION = [value for row in VELOCITIES for value in row]

EXPECTED_CONVECTIVE = [
    2.3727780926715857e-07, -2.1754101754457703e-06, -1.2625661759921947e-06,
    -4.3610120564424595e-06, -5.388238492034328e-06, 9.909528713016047e-06,
    1.0131085121236204e-07, -4.895123285868622e-07, -2.838587401572445e-07,
    -3.3408907790308063e-06, -3.892986756051252e-06, 6.32165135775181e-06,
    -2.3063238464911778e-07, -2.4900972626723876e-06, -7.937220344092042e-07,
    3.2493147646083617e-06, -3.195013559639855e-06, 1.0548674750007819e-05,
    -1.4569065424845225e-07, -4.793991268144037e-07, -1.6092454322772073e-07,
    1.4967694207295184e-06, -2.1679658337669234e-06, 6.717598378518146e-06,
]

EXPECTED_GRAVITY = [
    -0.002192830070737839, 0.015977598695053115, -0.010060873742092446,
    0.022876159195083325, -0.06366484709077475, -0.10586150577696732,
    -0.0004398026138315598, 0.002406294478695406, -0.0015938757379759228,
    0.007281291981440872, -0.021734835571671905, -0.03504961376318362,
    0.002213387665301411, 0.01982570516823822, -0.011461912275858495,
    0.027715682751176078, -0.07399397679803628, -0.12277803708422128,
    0.00071904248939178, 0.002514774858536393, -0.0013748196826722018,
    0.009991094445391896, -0.02476021455096634, -0.040692516276667146,
]

EXPECTED_MASS_DIRECTION = [
    -6.612945211887781e-07, -1.6074200921235388e-05, 1.5405189294122256e-05,
    0.00019423829416806836, 7.328819986345786e-05, 7.428220497435856e-05,
    -7.47152277602871e-08, -3.4040904479913364e-06, 4.454855151652398e-06,
    5.265011024887121e-05, 6.668328517855275e-05, 5.065004736130164e-05,
    6.40134865277627e-07, 1.3416888074034692e-05, 3.672058965035799e-05,
    0.00025676739163898473, 0.0001295542129297839, -0.00010657557164376747,
    -2.5848999908217e-08, 4.343775009372569e-07, 7.937270184468034e-06,
    6.901532375161679e-05, 9.151923685943876e-05, -1.3447726124945154e-05,
]


class MassDiagnostics(Sofa.Core.Controller):
    def __init__(self, mass):
        super().__init__()
        self.mass = mass
        self.done = False

    def onAnimateBeginEvent(self, _event):
        if self.done:
            return
        self.done = True
        values = {
            "convective": [float(value) for value in self.mass.lastConvectiveInertia.value],
            "gravity": [float(value) for value in self.mass.lastGravityForce.value],
        }
        mass_flat = [float(value) for value in self.mass.lastMassMatrix.value]
        size = len(MASS_DIRECTION)
        if len(mass_flat) != size * size:
            raise RuntimeError("CosseratMass matrix diagnostic size changed")
        values["mass_direction"] = [
            sum(mass_flat[row * size + col] * MASS_DIRECTION[col] for col in range(size))
            for row in range(size)
        ]
        if len(values["convective"]) != len(EXPECTED_CONVECTIVE):
            raise RuntimeError("CosseratMass convective diagnostic size changed")
        if len(values["gravity"]) != len(EXPECTED_GRAVITY):
            raise RuntimeError("CosseratMass gravity diagnostic size changed")
        convective_error = max(
            abs(value - reference)
            for value, reference in zip(values["convective"], EXPECTED_CONVECTIVE)
        )
        gravity_error = max(
            abs(value - reference)
            for value, reference in zip(values["gravity"], EXPECTED_GRAVITY)
        )
        mass_error = max(
            abs(value - reference)
            for value, reference in zip(values["mass_direction"], EXPECTED_MASS_DIRECTION)
        )
        if convective_error > 1.0e-13:
            raise RuntimeError(f"CosseratMass convective regression: max error={convective_error:.3e}")
        if gravity_error > 1.0e-13:
            raise RuntimeError(f"CosseratMass gravity regression: max error={gravity_error:.3e}")
        if mass_error > 1.0e-13:
            raise RuntimeError(f"CosseratMass matrix regression: max error={mass_error:.3e}")
        print(
            "CosseratMass recurrence errors: "
            f"convective={convective_error:.3e}, gravity={gravity_error:.3e}, "
            f"mass={mass_error:.3e}"
        )
        print("COSSERAT_MASS_DIAGNOSTICS=" + json.dumps(values, separators=(",", ":")))


def createScene(root):
    root.addObject(
        "RequiredPlugin",
        pluginName=["Cosserat", "Sofa.Component.StateContainer"],
    )
    root.addObject("DefaultAnimationLoop")
    root.gravity = [1.7, -3.2, -8.4]
    state = root.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="state",
        position=POSITIONS,
        velocity=VELOCITIES,
    )
    mass = root.addObject(
        "CosseratMass",
        template="Vec6d",
        name="mass",
        nRods=2,
        nSections=2,
        length=0.4,
        rodLengths=[0.37, 0.43],
        geometryMode="custom",
        width=0.12,
        basePositions=[0.0, -0.06, 0.0, 0.0, 0.06, 0.02],
        closed=False,
        density=1130.0,
        shellThickness=0.003,
        drillingAlpha=0.65,
        massScale=1.2,
        enableConsistentGravity=True,
        enableConvectiveInertia=True,
        includeZDot=True,
        includeAd=True,
        parallelAssembly=False,
        enableDiagnostics=True,
    )
    root.addObject(MassDiagnostics(mass))
    return root
