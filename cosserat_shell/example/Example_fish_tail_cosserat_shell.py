"""Stress-free forked fish-tail Cosserat shell.

The rods run in the axial X direction.  Their reference bases are distributed
across Y, while their individual lengths create a central trailing-edge notch:
the two longer groups form the upper and lower caudal lobes.  A small symmetric
Z offset gives the tail a shallow initial dihedral without introducing initial
elastic stress, because the reference strain is built from the same frames.
"""

import math
import sys
from pathlib import Path

import Sofa

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.geometry import ShellGeometry
from shell_scene.parameters import (
    BoundaryParameters,
    DynamicsParameters,
    GeometryParameters,
    MassParameters,
    MaterialParameters,
    VisualParameters,
)
from shell_scene.wing import WingGeometryParameters, WingShellGeometry


# -----------------------------------------------------------------------------
# Fish-tail reference configuration, SI units
# -----------------------------------------------------------------------------
N_RODS = 9
N_SECTIONS = 8
TAIL_SPAN = 0.180
TAIL_MAX_LENGTH = 0.200
TAIL_NOTCH_LENGTH = 0.090
TAIL_NOTCH_WIDTH = 0.034
BASE_SWEEP = 0.0
DIHEDRAL_HEIGHT = 0.0

THICKNESS = 0.004
YOUNG_MODULUS = 26.0e6
POISSON_RATIO = 0.48
DENSITY = 1220.0

TIME_STEP = 0.01
GRAVITY = (0.0, 0, 0)
RAYLEIGH_MASS = 0.1
RAYLEIGH_STIFFNESS = 0.1

SHEAR_CORRECTION = 5.0 / 6.0
DRILLING_CORRECTION = 0.7
DRILLING_ALPHA = 1.0
CLAMP_STIFFNESS = 1.0e10

CABLE_MAX_DISPLACEMENT = 0.015
CABLE_OSCILLATION_AMPLITUDE = 0.015
CABLE_OSCILLATION_FREQUENCY = 1
CABLE_STARTUP_TIME = 1.0
CABLE_MAX_VARIATION = 0.001
CABLE_SIGNED_DIFFERENTIAL = False
# The cable pair is rotated by 90 degrees around the center rod: the two
# paths are placed above and below the fish-tail plane in Z.
DISK_RADIUS_ROOT = 0.010
DISK_RADIUS_TIP = 0.005
DISK_VISUAL_SAMPLES = 20


def _disk_radii():
    """Return a different guide-disc radius at every center-rod frame."""
    return tuple(
        DISK_RADIUS_ROOT
        + (DISK_RADIUS_TIP - DISK_RADIUS_ROOT) * index / N_SECTIONS
        for index in range(N_SECTIONS + 1)
    )


DISK_RADII = _disk_radii()
CENTER_ROD = N_RODS // 2

# Each entry is: (rod index, name, local-Z side, phase sign, frequency).
# The default keeps the original two cables on the center rod.
CABLE_CONFIG = (
    (CENTER_ROD, "center_left_cable", -1.0, 1.0, CABLE_OSCILLATION_FREQUENCY),
    (CENTER_ROD, "center_right_cable", 1.0, -1.0, CABLE_OSCILLATION_FREQUENCY),
)


def _fish_tail_base_positions():
    """Generate a symmetric swept root edge for the two-lobed tail."""
    positions = []
    half_span = 0.5 * TAIL_SPAN
    for rod in range(N_RODS):
        eta = rod / (N_RODS - 1)
        y = -half_span + TAIL_SPAN * eta
        normalized = abs(y) / half_span
        x = BASE_SWEEP * normalized * normalized
        z = DIHEDRAL_HEIGHT
        positions.extend((x, y, z))
    return tuple(positions)


def _fish_tail_rod_lengths():
    """Make the center short and the two outer groups long."""
    lengths = []
    half_span = 0.5 * TAIL_SPAN
    for rod in range(N_RODS):
        y = -half_span + TAIL_SPAN * rod / (N_RODS - 1)
        center_weight = math.exp(-((y / TAIL_NOTCH_WIDTH) ** 2))
        lengths.append(TAIL_MAX_LENGTH - TAIL_NOTCH_LENGTH * center_weight)
    return tuple(lengths)


GEOMETRY = WingShellGeometry(WingGeometryParameters(
    rods=N_RODS,
    sections=N_SECTIONS,
    transverse_refinement=1,
    radius=0.01,
    rod_radius=0.0015,
    mode="custom",
    closed=False,
    width=TAIL_SPAN,
    length=TAIL_MAX_LENGTH,
    layout_enabled=False,
    layout_preset="custom",
    root_y=0.0,
    span=TAIL_SPAN,
    root_chord=TAIL_MAX_LENGTH,
    tip_chord=TAIL_MAX_LENGTH,
    leading_edge_sweep=0.0,
    dihedral=0.0,
    taper_exponent=1.0,
    span_distribution_exponent=1.0,
    base_positions=_fish_tail_base_positions(),
    rod_lengths=_fish_tail_rod_lengths(),
    samples_per_strip=3,
    samples_per_section=3,
))

DYNAMICS = DynamicsParameters(
    time_step=TIME_STEP,
    first_order_relaxation=False,
    rayleigh_mass=RAYLEIGH_MASS,
    rayleigh_stiffness=RAYLEIGH_STIFFNESS,
    gravity=GRAVITY,
)

MATERIAL = MaterialParameters(
    cylinder_young_modulus=YOUNG_MODULUS,
    plate_young_modulus=YOUNG_MODULUS,
    poisson_ratio=POISSON_RATIO,
    thickness=THICKNESS,
    shear_correction=SHEAR_CORRECTION,
    drilling_correction=DRILLING_CORRECTION,
    constitutive_model="six_parameter",
)

MASS = MassParameters(
    density=DENSITY,
    thickness=THICKNESS,
    drilling_alpha=DRILLING_ALPHA,
    cylinder_scale=1.0,
    plate_scale=1.0,
    consistent_shell_gravity=True,
)

BOUNDARY = BoundaryParameters(
    clamp_base=True,
    clamp_stiffness=CLAMP_STIFFNESS,
    mouse_button="Left",
    mouse_stiffness=300.0,
    mouse_arrow_size=0.01,
)

VISUAL = VisualParameters(
    show_rigid_frames=False,
    show_rod_centerlines=False,
    rigid_frame_scale=0.004,
    rod_line_width=0.001,
    color_quantity="strainNorm",
)


class FishTailOscillationController(Sofa.Core.Controller):
    """Cyclically pull configured cables with non-negative displacements."""

    def __init__(self, cable_specs):
        super().__init__()
        self.name = "FishTailOscillationController"
        self.cable_specs = tuple(cable_specs)
        self.time = 0.0

    def onAnimateBeginEvent(self, _event):
        self.time += TIME_STEP
        if CABLE_STARTUP_TIME <= 0.0:
            envelope = 1.0
        else:
            u = min(1.0, self.time / CABLE_STARTUP_TIME)
            envelope = u * u * (3.0 - 2.0 * u)
        amplitude = min(CABLE_MAX_DISPLACEMENT, envelope * CABLE_OSCILLATION_AMPLITUDE)
        for cable, phase_sign, frequency in self.cable_specs:
            phase = 2.0 * math.pi * frequency * self.time
            if CABLE_SIGNED_DIFFERENTIAL:
                value = phase_sign * amplitude * math.sin(phase)
            else:
                value = max(0.0, 0.5 * amplitude * (1.0 + phase_sign * math.sin(phase)))
            cable.findData("valueType").value = "displacement"
            cable.findData("value").value = [value]


def add_fish_tail_center_cable(frame_node, frames_mo, base_mo, geometry, rod_index, name, side):
    """Attach one cable above or below a rod with shrinking disk radii."""
    frame_positions = geometry.rod_frame_positions(rod_index)
    frame_indices = list(range(geometry.sections + 1))
    cable_positions = [
        [pose[0], pose[1], pose[2] + side * DISK_RADII[index]]
        for index, pose in enumerate(frame_positions)
    ]

    cable_node = frame_node.addChild(name)
    cable_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="cable_points",
        position=cable_positions,
        showObject=True,
        showObjectScale=0.0015,
        tags="NoPicking",
    )
    cable_node.addObject(
        "RigidMapping",
        input=frames_mo.getLinkPath(),
        rigidIndexPerPoint=frame_indices,
        globalToLocalCoords=True,
        mapForces=True,
    )

    pull_node = cable_node.addChild("pull_point")
    pull_mo = pull_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="pull_mo",
        position=[[
            frame_positions[0][0],
            frame_positions[0][1],
            frame_positions[0][2] + side * DISK_RADII[0],
        ]],
        showObject=True,
        showObjectScale=0.002,
        tags="NoPicking",
    )
    pull_node.addObject(
        "RigidMapping",
        input=base_mo.getLinkPath(),
        index=0,
        globalToLocalCoords=True,
    )

    return cable_node.addObject(
        "CableConstraint",
        template="Vec3d",
        name="cable_constraint",
        indices=frame_indices,
        pullPoint=pull_mo.position.getLinkPath(),
        maxPositiveDisp=CABLE_MAX_DISPLACEMENT,
        maxNegativeDisp=CABLE_MAX_DISPLACEMENT,
        maxDispVariation=CABLE_MAX_VARIATION,
        minForce=0.0,
        valueType="displacement",
        value=[0.0],
    )


def add_fish_tail_cable_guide_disks(frame_node, frames_mo, geometry, rod_index):
    """Display one mapped guide disk at every center-rod frame.

    The disk center is the frame position and its radius is exactly the local
    cable offset at that frame.  The disk is visual-only: it has no mechanical
    state, collision model, or force mapping.
    """
    frame_positions = geometry.rod_frame_positions(rod_index)
    samples = max(8, int(DISK_VISUAL_SAMPLES))
    positions = []
    rigid_indices = []
    triangles = []
    edges = []

    for frame_index, _pose in enumerate(frame_positions):
        center_index = len(positions)
        positions.append([0.0, 0.0, 0.0])
        rigid_indices.append(frame_index)
        radius = DISK_RADII[frame_index]

        # The cable pair is placed at +/- local Z, so each disk is the local
        # Y-Z cross-section through the corresponding frame.
        ring_start = len(positions)
        for sample in range(samples):
            angle = 2.0 * math.pi * sample / samples
            positions.append([
                0.0,
                radius * math.cos(angle),
                radius * math.sin(angle),
            ])
            rigid_indices.append(frame_index)

        for sample in range(samples):
            a = ring_start + sample
            b = ring_start + (sample + 1) % samples
            triangles.append([center_index, a, b])
            edges.append([a, b])

    disk_node = frame_node.addChild("cable_guide_disks")
    disk_node.addObject(
        "TriangleSetTopologyContainer",
        name="guide_disk_topology",
        triangles=triangles,
    )
    disk_mo = disk_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="guide_disk_points",
        position=positions,
        showObject=False,
        tags="NoPicking",
    )
    disk_node.addObject(
        "RigidMapping",
        name="guide_disk_mapping",
        input=frames_mo.getLinkPath(),
        output=disk_mo.getLinkPath(),
        rigidIndexPerPoint=rigid_indices,
        globalToLocalCoords=False,
        mapForces=False,
    )
    visual = disk_node.addChild("visual")
    visual.addObject(
        "OglModel",
        template="Vec3d",
        name="guide_disk_visual",
        triangles="@../guide_disk_topology.triangles",
        color=[0.6, 0.62, 0.08, 0.9],
    )
    visual.addObject(
        "IdentityMapping",
        input=disk_mo.getLinkPath(),
        output="@guide_disk_visual",
    )
    outline = disk_node.addChild("outline")
    outline.addObject(
        "OglModel",
        template="Vec3d",
        name="guide_disk_outline",
        edges=edges,
        lineWidth=3.0,
        color=[0.90, 0.25, 0.02, 1.0],
    )
    outline.addObject(
        "IdentityMapping",
        input=disk_mo.getLinkPath(),
        output="@guide_disk_outline",
    )
    return disk_node


def createScene(root):
    add_required_plugins(root)
    root.addObject("RequiredPlugin", name="plugin_SoftRobots", pluginName="SoftRobots")
    root.gravity = DYNAMICS.gravity
    root.dt = DYNAMICS.time_step
    root.addObject("BackgroundSetting", color="1 1 1 1")
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1.0e-6, maxIterations=500)
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels showBehaviorModels hideMechanicalMappings hideCollisionModels",
    )

    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        name="time_integrator",
        firstOrder=DYNAMICS.first_order_relaxation,
        rayleighMass=DYNAMICS.rayleigh_mass,
        rayleighStiffness=DYNAMICS.rayleigh_stiffness,
    )
    add_linear_solver(solver)
    solver.addObject("GenericConstraintCorrection")

    frame_states = []
    rod_states = []
    base_states = []
    cable_specs = []
    guide_disk_rods = set()

    for rod in range(GEOMETRY.n_rods):
        rod_node = solver.addChild(f"rod_{rod}")
        base_pose = GEOMETRY.rod_frame_positions(rod)[0]

        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[base_pose],
            showObject=False,
            tags="NoPicking",
        )
        base_states.append(base_mo.getLinkPath())
        base_node.addObject(
            "RestShapeSpringsForceField",
            template="Rigid3d",
            name="base_clamp",
            stiffness=BOUNDARY.clamp_stiffness,
            angularStiffness=BOUNDARY.clamp_stiffness,
            external_points=[0],
            mstate=base_mo.getLinkPath(),
            points=[0],
        )

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=GEOMETRY.rod_frame_positions(rod),
            showObject=VISUAL.show_rigid_frames,
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
        )
        frame_states.append(frames_mo.getLinkPath())
        frame_node.addObject(
            "RestShapeSpringsForceField",
            template="Rigid3d",
            name="frame_base_clamp",
            stiffness=BOUNDARY.clamp_stiffness,
            angularStiffness=BOUNDARY.clamp_stiffness,
            external_points=[0],
            mstate=frames_mo.getLinkPath(),
            points=[0],
        )

        for cable_rod, cable_name, side, phase_sign, frequency in CABLE_CONFIG:
            if rod != cable_rod:
                continue
            if rod not in guide_disk_rods:
                add_fish_tail_cable_guide_disks(frame_node, frames_mo, GEOMETRY, rod)
                guide_disk_rods.add(rod)
            cable = add_fish_tail_center_cable(
                frame_node,
                frames_mo,
                base_mo,
                GEOMETRY,
                rod,
                cable_name,
                side,
            )
            cable_specs.append((cable, phase_sign, frequency))

        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)],
            tags="NoPicking",
        )
        rod_states.append(rod_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
            curv_abs_input=GEOMETRY.curv_abs(rod),
            curv_abs_output=GEOMETRY.curv_abs(rod),
            radius=GEOMETRY.rod_radius,
            color=[0.0, 0.8, 0.25, 0.8]
        )

    shell_q = solver.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=GEOMETRY.shell_q_rest_positions(),
        tags="NoPicking",
    )
    shell_q.addObject(
        "StrainAssemblyMapping",
        name="assemble_rod_strains",
        input=" ".join(rod_states),
        output=shell_q_mo.getLinkPath(),
    )

    component_geometry = dict(
        template="Vec6d",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius,
        geometryMode="custom",
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=False,
    )
    shell_q.addObject(
        "ShellHookeLawForceField",
        name="fish_tail_shell_forcefield",
        youngModulus=MATERIAL.plate_young_modulus,
        poissonRatio=MATERIAL.poisson_ratio,
        shellThickness=MATERIAL.thickness,
        shearCorrection=MATERIAL.shear_correction,
        drillingCorrection=MATERIAL.drilling_correction,
        **component_geometry,
    )
    shell_q.addObject(
        "CosseratMass",
        name="fish_tail_shell_mass",
        density=MASS.density,
        shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha,
        massScale=MASS.plate_scale,
        enableConsistentGravity=True,
        **component_geometry,
    )

    surface = solver.addChild("shell_surface")
    surface.addObject("MeshTopology", name="surface_topology", quads=GEOMETRY.surface_quads())
    surface_mo = surface.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="surface_points",
        position=GEOMETRY.surface_positions(),
        showObject=False,
        tags="NoPicking",
    )
    surface.addObject(
        "ShellGaussPointMapping",
        template="Vec6d,Vec3d",
        input=shell_q_mo.getLinkPath(),
        output=surface_mo.getLinkPath(),
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius,
        geometryMode="custom",
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        samplesPerStrip=GEOMETRY.samples_per_strip,
        samplesPerSection=GEOMETRY.samples_per_section,
        closed=False,
        drawPoints=False,
    )
    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel",
        template="Vec3d",
        name="fish_tail_visual",
        quads="@../surface_topology.quads",
        color=[0.10, 0.48, 0.88, 0.86],
    )
    visual.addObject("IdentityMapping", input=surface_mo.getLinkPath(), output="@fish_tail_visual")

    if cable_specs:
        root.addObject(FishTailOscillationController(cable_specs))

    print("Fish-tail Cosserat shell")
    print(f"Discretization: rods={N_RODS}, sections={N_SECTIONS}")
    print(f"Tail span={TAIL_SPAN} m, maximum lobe length={TAIL_MAX_LENGTH} m")
    print(f"Rod lengths: min={min(GEOMETRY.rod_lengths()):.6g} m, max={max(GEOMETRY.rod_lengths()):.6g} m")
    print("The central short rods create the trailing-edge notch; all base frames are clamped.")
    print(f"Configured cables: {len(CABLE_CONFIG)}; guide disks follow the corresponding frames.")
    print(f"Guide-disc radii: {DISK_RADIUS_ROOT} m -> {DISK_RADIUS_TIP} m")
    print("Guide-disc radii by frame [mm]: " + ", ".join(f"{1.0e3 * radius:.3f}" for radius in DISK_RADII))
    return root
