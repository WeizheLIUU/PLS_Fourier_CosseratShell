"""Tutorial 02: map shell frames to strain and attach elastic energy.

Run from the SOFA build tree:
    ./bin/runSofa ../external/Cosserat/tutorials/Cosserat_shell/getting_started/tutorial_02_strain_and_elastic_energy.py
"""

import Sofa


# Geometry and mechanical discretization.
N_RODS = 5
N_SECTIONS = 4
LENGTH = 0.30
WIDTH = 0.16
SAMPLES_PER_SECTION = 3
SAMPLES_PER_STRIP = 2

# Six-parameter shell material.  No external load is applied in this tutorial,
# so this reference plate must have zero strain energy.
YOUNG_MODULUS = 2.0e5
POISSON_RATIO = 0.30
THICKNESS = 0.01
SHEAR_CORRECTION = 5.0 / 6.0
DRILLING_CORRECTION = 0.70


def base_position(rod):
    return [0.0, -0.5 * WIDTH + rod * WIDTH / (N_RODS - 1), 0.0]


def rod_frames(rod):
    y = base_position(rod)[1]
    return [
        [section * LENGTH / N_SECTIONS, y, 0.0, 0.0, 0.0, 0.0, 1.0]
        for section in range(N_SECTIONS + 1)
    ]


def surface_positions():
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
    for name, plugin in (
        ("state", "Sofa.Component.StateContainer"),
        ("mapping_linear", "Sofa.Component.Mapping.Linear"),
        ("mapping_nonlinear", "Sofa.Component.Mapping.NonLinear"),
        ("topology", "Sofa.Component.Topology.Container.Constant"),
        ("visual", "Sofa.Component.Visual"),
        ("rendering", "Sofa.GL.Component.Rendering3D"),
        ("setting", "Sofa.Component.Setting"),
        ("cosserat", "Cosserat"),
    ):
        root.addObject("RequiredPlugin", name=name, pluginName=plugin)

    root.addObject("DefaultAnimationLoop")
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels showForceFields")
    root.addObject("BackgroundSetting", color="0.12 0.12 0.14 1")

    rod_strain_paths = []
    frame_paths = []
    rods = root.addChild("rods")
    for rod in range(N_RODS):
        rod_node = rods.addChild(f"rod_{rod}")
        base_pose = rod_frames(rod)[0]

        base = rod_node.addChild("base")
        base_mo = base.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[base_pose],
            showObject=False,
            tags="NoPicking",
        )

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=rod_frames(rod),
            showObject=True,
            showObjectScale=0.012,
        )
        frame_paths.append(frames_mo.getLinkPath())

        strain_node = frame_node.addChild("strain")
        rod_strain = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="q_rod",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)],
            tags="NoPicking",
        )
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            name="frames_to_strain",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_strain.getLinkPath(),
            curv_abs_input=[section * LENGTH / N_SECTIONS for section in range(N_SECTIONS + 1)],
            curv_abs_output=[section * LENGTH / N_SECTIONS for section in range(N_SECTIONS + 1)],
            radius=0.005,
        )
        rod_strain_paths.append(rod_strain.getLinkPath())

    shell = root.addChild("shell_strain")
    shell_q = shell.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_RODS * N_SECTIONS)],
        tags="NoPicking",
    )
    shell.addObject(
        "StrainAssemblyMapping",
        name="assemble_rod_strains",
        input=" ".join(rod_strain_paths),
        output=shell_q.getLinkPath(),
    )
    shell.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="elastic_energy",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=0.5 * WIDTH,
        geometryMode="plate",
        width=WIDTH,
        basePositions=[coordinate for rod in range(N_RODS) for coordinate in base_position(rod)],
        closed=False,
        youngModulus=YOUNG_MODULUS,
        poissonRatio=POISSON_RATIO,
        shellThickness=THICKNESS,
        shearCorrection=SHEAR_CORRECTION,
        drillingCorrection=DRILLING_CORRECTION,
    )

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
    visual.addObject("OglModel", name="plate", quads="@../topology.quads", color=[0.18, 0.55, 0.95, 0.55])
    visual.addObject("IdentityMapping", input="@../points", output="@plate")
    return root
