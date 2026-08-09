"""Construct the public rod and shell components with small open/closed/custom states."""

import Sofa
import Sofa.Core


class OutputCountCheck(Sofa.Core.Controller):
    def __init__(self, open_points, closed_points, custom_points):
        super().__init__()
        self.open_points = open_points
        self.closed_points = closed_points
        self.custom_points = custom_points
        self.checked = False

    def onAnimateBeginEvent(self, _event):
        if self.checked:
            return
        self.checked = True
        counts = (
            len(self.open_points.position.value),
            len(self.closed_points.position.value),
            len(self.custom_points.position.value),
        )
        expected = (12, 18, 12)
        if counts != expected:
            raise RuntimeError(f"ShellGaussPointMapping output counts {counts}, expected {expected}")
        print(f"Component registration and shell indexing checks passed: {counts}")


def _add_sampled_shell(parent, name, mode, closed, base_positions=None):
    shell = parent.addChild(name)
    q_state = shell.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]] * 6,
    )
    common = dict(
        nRods=3,
        nSections=2,
        length=0.4,
        geometryMode=mode,
        width=0.2,
        closed=closed,
    )
    if base_positions is not None:
        common["basePositions"] = base_positions

    shell.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        youngModulus=1.0e5,
        poissonRatio=0.3,
        shellThickness=0.003,
        parallelAssembly=False,
        **common,
    )
    shell.addObject(
        "CosseratMass",
        template="Vec6d",
        density=1000.0,
        shellThickness=0.003,
        parallelAssembly=False,
        **common,
    )

    sampled = shell.addChild("sampled")
    points = sampled.addObject("MechanicalObject", template="Vec3d", name="points")
    sampled.addObject(
        "ShellGaussPointMapping",
        template="Vec6d,Vec3d",
        input=q_state.getLinkPath(),
        output=points.getLinkPath(),
        samplesPerStrip=1,
        samplesPerSection=1,
        **common,
    )
    return points


def createScene(root):
    root.addObject(
        "RequiredPlugin",
        pluginName=[
            "Cosserat",
            "Sofa.Component.AnimationLoop",
            "Sofa.Component.LinearSystem",
            "Sofa.Component.StateContainer",
        ],
    )
    root.addObject("DefaultAnimationLoop")
    root.addObject("CosseratMatrixLinearSystem", name="linear_system")

    rod = root.addChild("rod")
    rod.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="strain",
        position=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
    )
    rod.addObject(
        "BeamHookeLawForceField",
        template="Vec3d",
        crossSectionShape="circular",
        length=[0.2, 0.2],
        radius=0.01,
        youngModulus=1.0e5,
        poissonRatio=0.3,
    )

    open_points = _add_sampled_shell(root, "open_plate", "plate", False)
    closed_points = _add_sampled_shell(root, "closed_cylinder", "cylinder", True)
    custom_points = _add_sampled_shell(
        root,
        "custom_open_shell",
        "custom",
        False,
        [0.0, -0.10, 0.00, 0.0, 0.00, 0.03, 0.0, 0.12, -0.01],
    )
    root.addObject(OutputCountCheck(open_points, closed_points, custom_points))
    return root
