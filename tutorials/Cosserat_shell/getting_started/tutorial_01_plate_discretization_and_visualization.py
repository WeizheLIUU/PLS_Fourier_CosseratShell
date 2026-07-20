"""Tutorial 01: discretize and visualize a Cosserat shell plate.

Run from the SOFA build tree:
    ./bin/runSofa ../external/Cosserat/tutorials/Cosserat_shell/getting_started/tutorial_01_plate_discretization_and_visualization.py
"""

import Sofa


# Mechanical discretization: N_RODS parallel Cosserat centerlines, each with
# N_SECTIONS piecewise-constant-strain intervals.  This first tutorial has no
# strain state or force field; frames are specified directly at rest.
N_RODS = 5
N_SECTIONS = 4
LENGTH = 0.30
WIDTH = 0.16

# Surface-only refinement.  It changes the displayed mesh, not the mechanical
# number of rods or sections.
SAMPLES_PER_SECTION = 3
SAMPLES_PER_STRIP = 2


def rod_frames(rod):
    """Rest poses [x, y, z, qx, qy, qz, qw] for one rod."""
    y = -0.5 * WIDTH + rod * WIDTH / (N_RODS - 1)
    return [
        [section * LENGTH / N_SECTIONS, y, 0.0, 0.0, 0.0, 0.0, 1.0]
        for section in range(N_SECTIONS + 1)
    ]


def surface_positions():
    """Initial positions in the exact ordering used by ShellFrameMapping."""
    positions = []
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    for strip in range(N_RODS - 1):
        left = rod_frames(strip)
        right = rod_frames(strip + 1)
        for axial in range(axial_count):
            section = min(axial // SAMPLES_PER_SECTION, N_SECTIONS - 1)
            alpha = 1.0 if axial == axial_count - 1 else (axial % SAMPLES_PER_SECTION) / SAMPLES_PER_SECTION
            for transverse in range(SAMPLES_PER_STRIP + 1):
                lam = transverse / SAMPLES_PER_STRIP
                p0 = [(1.0 - alpha) * left[section][axis] + alpha * left[section + 1][axis] for axis in range(3)]
                p1 = [(1.0 - alpha) * right[section][axis] + alpha * right[section + 1][axis] for axis in range(3)]
                positions.append([(1.0 - lam) * p0[axis] + lam * p1[axis] for axis in range(3)])
    return positions


def surface_quads():
    quads = []
    transverse_count = SAMPLES_PER_STRIP + 1
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    strip_size = axial_count * transverse_count
    for strip in range(N_RODS - 1):
        offset = strip * strip_size
        for axial in range(axial_count - 1):
            for transverse in range(SAMPLES_PER_STRIP):
                a = offset + axial * transverse_count + transverse
                quads.append([a, a + 1, a + transverse_count + 1, a + transverse_count])
    return quads


def createScene(root):
    root.addObject("RequiredPlugin", name="state", pluginName="Sofa.Component.StateContainer")
    root.addObject("RequiredPlugin", name="mapping_linear", pluginName="Sofa.Component.Mapping.Linear")
    root.addObject("RequiredPlugin", name="mapping_nonlinear", pluginName="Sofa.Component.Mapping.NonLinear")
    root.addObject("RequiredPlugin", name="topology", pluginName="Sofa.Component.Topology.Container.Constant")
    root.addObject("RequiredPlugin", name="visual", pluginName="Sofa.Component.Visual")
    root.addObject("RequiredPlugin", name="rendering", pluginName="Sofa.GL.Component.Rendering3D")
    root.addObject("RequiredPlugin", name="setting", pluginName="Sofa.Component.Setting")
    root.addObject("RequiredPlugin", name="cosserat", pluginName="Cosserat")
    root.addObject("DefaultAnimationLoop")
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels")
    root.addObject("BackgroundSetting", color="0.12 0.12 0.14 1")

    frame_paths = []
    rods = root.addChild("rods")
    for rod in range(N_RODS):
        rod_node = rods.addChild(f"rod_{rod}")
        frames = rod_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=rod_frames(rod),
            showObject=True,
            showObjectScale=0.012,
        )
        frame_paths.append(frames.getLinkPath())

    surface = root.addChild("shell_surface")
    surface.addObject("MeshTopology", name="topology", quads=surface_quads())
    surface_points = surface.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="points",
        position=surface_positions(),
        showObject=False,
        tags="NoPicking",
    )
    surface.addObject(
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="frame_to_surface",
        input=" ".join(frame_paths),
        output=surface_points.getLinkPath(),
        samplesPerStrip=SAMPLES_PER_STRIP,
        samplesPerSection=SAMPLES_PER_SECTION,
        closed=False,
    )

    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel",
        name="plate",
        quads="@../topology.quads",
        color=[0.18, 0.55, 0.95, 0.72],
    )
    visual.addObject("IdentityMapping", input="@../points", output="@plate")
    return root
