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
    2.100617213587382e-07, -1.8942629157002702e-06, -1.0895330078426382e-06,
    -3.6215394287264733e-06, -4.615437268549027e-06, 8.63723464638267e-06,
    9.015364299857433e-08, -4.2612766082162916e-07, -2.461539610076298e-07,
    -2.807596104431745e-06, -3.347425304767637e-06, 5.49660514024624e-06,
    -2.0632133625103255e-07, -2.27939249299338e-06, -7.036609071997262e-07,
    3.194166734954927e-06, -2.8596509642897517e-06, 9.661600299379207e-06,
    -1.3018499811948945e-07, -4.390434611861633e-07, -1.4014757462344132e-07,
    1.4904664148882908e-06, -1.929858066327352e-06, 6.136568225054544e-06,
]

EXPECTED_GRAVITY = [
    -0.0020191894567002456, 0.014112666492800468, -0.008903608519085,
    0.020534284393587985, -0.057066351969510355, -0.09492001510193436,
    -0.00039882045794460317, 0.0021028876857219388, -0.0013958731321401644,
    0.006359950812325367, -0.018961270803643016, -0.03058301026380727,
    0.0020352409361957834, 0.018401924940485447, -0.010638963108737999,
    0.026122117872330874, -0.06966999625914949, -0.1156514271908704,
    0.0006421847012991273, 0.0023075303276004983, -0.0012651384599404643,
    0.009170408596064498, -0.022703828826918362, -0.03731945810943934,
]

EXPECTED_MASS_DIRECTION = [
    -7.272393637316777e-07, -1.3370463953278139e-05, 1.3269165547943593e-05,
    0.0001745710323650791, 6.376428961532026e-05, 6.0883221816905826e-05,
    -8.886552690672018e-08, -2.8686028386174856e-06, 3.87870361960094e-06,
    4.618542028640152e-05, 5.830859284938523e-05, 4.2716724865807876e-05,
    7.319159393369883e-07, 1.3383590606300947e-05, 3.3801379314662644e-05,
    0.00024234729310442212, 0.00011961666888832539, -0.00010556106329914338,
    3.857202527201933e-08, 4.87306148181311e-07, 7.273888123707415e-06,
    6.365697469889025e-05, 8.401355359487507e-05, -1.409204096414218e-05,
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
