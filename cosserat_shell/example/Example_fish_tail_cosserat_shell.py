"""Stress-free forked fish-tail Cosserat shell.

The rods run in the axial X direction.  Their reference bases lie on the
straight line x=z=0 and are distributed uniformly across Y.  Their individual
lengths create a central trailing-edge notch, so the two longer groups form the
upper and lower caudal lobes.
"""

import math
import sys
from dataclasses import replace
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
TAIL_ROOT_SPAN = 0.110
TAIL_TIP_SPAN = 0.180
TAIL_MAX_LENGTH = 0.200
TAIL_NOTCH_LENGTH = 0.090
TAIL_NOTCH_WIDTH = 0.034
DIHEDRAL_HEIGHT = 0.0
# Bambu TPU 95A HF, printed flat with a 1.6 mm nominal thickness.
# The modulus is a slightly stiffened initial calibration value relative to
# the manufacturer's 9.8 MPa printed-XY tensile datum.
# The effective density estimates the mostly solid 1.6 mm section produced by
# the default 0.20 mm process (solid skins around a thin 15% infill core).
THICKNESS = 0.0016
YOUNG_MODULUS = 24.0e8
POISSON_RATIO = 0.45
DENSITY = 1090.0

TIME_STEP = 0.01
GRAVITY = (0.0, 0, 0)
RAYLEIGH_MASS = 0.1
RAYLEIGH_STIFFNESS = 0.1

SHEAR_CORRECTION = 5.0 / 6.0
DRILLING_CORRECTION = 0.7
DRILLING_ALPHA = 1.0
CLAMP_STIFFNESS = 1.0e10

CABLE_MAX_DISPLACEMENT = 0.025
CABLE_OSCILLATION_AMPLITUDE = 0.025
CABLE_OSCILLATION_FREQUENCY = 1
CABLE_STARTUP_TIME = 1.0
CABLE_MAX_VARIATION = 0.001
CABLE_SIGNED_DIFFERENTIAL = True
ENABLE_AUTOMATIC_CABLE_OSCILLATION = True
# The cable pair is rotated by 90 degrees around the center rod: the two
# paths are placed above and below the fish-tail plane in Z.
DISK_RADIUS_ROOT = 0.010
DISK_RADIUS_TIP = 0.005
# Additional radial offset from the nominal guide-hole center to the loaded
# cable centerline. Hardware-specific scenes can override this value.
CABLE_CONTACT_OUTWARD_OFFSET = 0.0
DISK_VISUAL_SAMPLES = 20
SHELL_TARGET_MASS_KG = 0.041
GUIDE_DISK_TOTAL_MASS_KG = 0.004


def _disk_radii():
    """Return a different guide-disc radius at every center-rod frame."""
    return tuple(
        DISK_RADIUS_ROOT
        + (DISK_RADIUS_TIP - DISK_RADIUS_ROOT) * index / N_SECTIONS
        for index in range(N_SECTIONS + 1)
    )


DISK_RADII = _disk_radii()
CENTER_ROD = N_RODS // 2


def _cable_contact_radii():
    """Return the loaded cable-center radii without changing disk visuals."""
    return tuple(radius + CABLE_CONTACT_OUTWARD_OFFSET for radius in DISK_RADII)

# Each entry is: (rod index, name, local-Z side, phase sign, frequency).
# The default keeps the original two cables on the center rod.
CABLE_CONFIG = (
    (CENTER_ROD, "center_left_cable", -1.0, 1.0, CABLE_OSCILLATION_FREQUENCY),
    (CENTER_ROD, "center_right_cable", 1.0, -1.0, CABLE_OSCILLATION_FREQUENCY),
)


def _fish_tail_base_positions():
    """Generate the narrower, straight clamped root edge along Y."""
    positions = []
    half_span = 0.5 * TAIL_ROOT_SPAN
    for rod in range(N_RODS):
        eta = rod / (N_RODS - 1)
        y = -half_span + TAIL_ROOT_SPAN * eta
        positions.extend((0.0, y, DIHEDRAL_HEIGHT))
    return tuple(positions)


def _fish_tail_tip_positions():
    """Generate a wider trailing edge, making every outer rod fan outward."""
    positions = []
    half_span = 0.5 * TAIL_TIP_SPAN
    for rod, chord in enumerate(_fish_tail_rod_lengths()):
        eta = rod / (N_RODS - 1)
        y = -half_span + TAIL_TIP_SPAN * eta
        positions.extend((chord, y, DIHEDRAL_HEIGHT))
    return tuple(positions)


def _fish_tail_rod_lengths():
    """Make the center short and the two outer groups long."""
    lengths = []
    half_span = 0.5 * TAIL_TIP_SPAN
    for rod in range(N_RODS):
        y = -half_span + TAIL_TIP_SPAN * rod / (N_RODS - 1)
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
    width=TAIL_ROOT_SPAN,
    length=TAIL_MAX_LENGTH,
    layout_enabled=False,
    layout_preset="custom",
    root_y=0.0,
    span=TAIL_TIP_SPAN,
    root_chord=TAIL_MAX_LENGTH,
    tip_chord=TAIL_MAX_LENGTH,
    leading_edge_sweep=0.0,
    dihedral=0.0,
    taper_exponent=1.0,
    span_distribution_exponent=1.0,
    base_positions=_fish_tail_base_positions(),
    rod_lengths=_fish_tail_rod_lengths(),
    tip_positions=_fish_tail_tip_positions(),
    samples_per_strip=3,
    samples_per_section=3,
))
NOMINAL_GEOMETRY = GEOMETRY
CLAMPED_ROOT_LENGTH = 0.0


def _cosserat_reference_area():
    """Return the planar reference area represented by the rod strips."""
    def triangle_area(a, b, c):
        ab = [b[axis] - a[axis] for axis in range(3)]
        ac = [c[axis] - a[axis] for axis in range(3)]
        cross = [
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        ]
        return 0.5 * math.sqrt(sum(value * value for value in cross))

    area = 0.0
    for rod in range(N_RODS - 1):
        left_base = GEOMETRY.rod_base_position(rod)
        right_base = GEOMETRY.rod_base_position(rod + 1)
        left_tip = GEOMETRY.rod_tip_position(rod)
        right_tip = GEOMETRY.rod_tip_position(rod + 1)
        area += triangle_area(left_base, right_base, right_tip)
        area += triangle_area(left_base, right_tip, left_tip)
    return area


SHELL_REFERENCE_MASS_KG = DENSITY * THICKNESS * _cosserat_reference_area()
SHELL_MASS_SCALE = SHELL_TARGET_MASS_KG / SHELL_REFERENCE_MASS_KG
ACTIVE_SHELL_MASS_KG = SHELL_TARGET_MASS_KG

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
    plate_scale=SHELL_MASS_SCALE,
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


def configure_clamped_root_length(clamped_length):
    """Start the deformable shell at a physical clamp-exit plane.

    The nominal printed tips remain fixed in world coordinates. Each rod base
    is moved to ``x = clamped_length`` along its nominal centerline, so all
    rod lengths, shell quadrature domains, cable paths, and moving shell mass
    use only the exposed part of the print.
    """
    global GEOMETRY
    global CLAMPED_ROOT_LENGTH
    global SHELL_REFERENCE_MASS_KG
    global ACTIVE_SHELL_MASS_KG

    offset = max(0.0, float(clamped_length))
    nominal = NOMINAL_GEOMETRY
    if offset <= 0.0:
        GEOMETRY = nominal
        CLAMPED_ROOT_LENGTH = 0.0
    else:
        bases = []
        tips = []
        for rod in range(nominal.n_rods):
            base = nominal.rod_base_position(rod)
            tip = nominal.rod_tip_position(rod)
            axial_span = tip[0] - base[0]
            if axial_span <= offset:
                raise ValueError(
                    f"clamped root length {offset} m reaches rod {rod} tip"
                )
            fraction = offset / axial_span
            bases.extend(
                base[axis] + fraction * (tip[axis] - base[axis])
                for axis in range(3)
            )
            tips.extend(tip)

        effective_lengths = [
            math.dist(bases[3 * rod:3 * rod + 3], tips[3 * rod:3 * rod + 3])
            for rod in range(nominal.n_rods)
        ]
        parameters = replace(
            nominal.parameters,
            length=max(effective_lengths),
            base_positions=tuple(bases),
            rod_lengths=tuple(effective_lengths),
            tip_positions=tuple(tips),
        )
        GEOMETRY = WingShellGeometry(parameters)
        CLAMPED_ROOT_LENGTH = offset

    SHELL_REFERENCE_MASS_KG = DENSITY * THICKNESS * _cosserat_reference_area()
    ACTIVE_SHELL_MASS_KG = SHELL_REFERENCE_MASS_KG * SHELL_MASS_SCALE


class FishTailOscillationController(Sofa.Core.Controller):
    """Drive configured cables with signed wind-in and pay-out displacements."""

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
    cable_contact_radii = _cable_contact_radii()
    cable_positions = [
        [pose[0], pose[1], pose[2] + side * cable_contact_radii[index]]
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
            frame_positions[0][2] + side * cable_contact_radii[0],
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
    configured_disk_rods = {entry[0] for entry in CABLE_CONFIG}
    disk_mass_per_rod = (
        GUIDE_DISK_TOTAL_MASS_KG / len(configured_disk_rods)
        if configured_disk_rods
        else 0.0
    )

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
                frame_node.addObject(
                    "UniformMass",
                    template="Rigid3d",
                    name="guide_disk_mass",
                    totalMass=disk_mass_per_rod,
                    showAxisSizeFactor=0.0,
                )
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
        baseRotations=GEOMETRY.base_rotation_matrices(),
        baseFrameStates=" ".join(base_states),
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
        baseFrameStates=" ".join(base_states),
        samplesPerStrip=GEOMETRY.samples_per_strip,
        samplesPerSection=GEOMETRY.samples_per_section,
        closed=False,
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

    if cable_specs and ENABLE_AUTOMATIC_CABLE_OSCILLATION:
        root.addObject(FishTailOscillationController(cable_specs))

    print("Fish-tail Cosserat shell")
    print(f"Discretization: rods={N_RODS}, sections={N_SECTIONS}")
    print(f"Tail root span={TAIL_ROOT_SPAN} m, tip span={TAIL_TIP_SPAN} m, maximum lobe length={TAIL_MAX_LENGTH} m")
    print(f"Rod lengths: min={min(GEOMETRY.rod_lengths()):.6g} m, max={max(GEOMETRY.rod_lengths()):.6g} m")
    print(
        f"Clamped root length={1.0e3 * CLAMPED_ROOT_LENGTH:.3f} mm; "
        f"deformable domain starts at x={1.0e3 * CLAMPED_ROOT_LENGTH:.3f} mm."
    )
    print("The narrower root and wider tip form a stress-free fan; central short rods create the trailing-edge notch.")
    print("Reference rod endpoints [m]:")
    for rod in range(N_RODS):
        print(
            f"  rod {rod}: base={GEOMETRY.rod_base_position(rod)}, "
            f"tip={GEOMETRY.rod_tip_position(rod)}"
        )
    print("Configured cable path points [m]:")
    cable_contact_radii = _cable_contact_radii()
    for rod, cable_name, side, _phase_sign, _frequency in CABLE_CONFIG:
        points = [
            [pose[0], pose[1], pose[2] + side * cable_contact_radii[frame]]
            for frame, pose in enumerate(GEOMETRY.rod_frame_positions(rod))
        ]
        print(f"  {cable_name} (rod={rod}, local-Z side={side:+.0f}): {points}")
    print(f"Configured cables: {len(CABLE_CONFIG)}; guide disks follow the corresponding frames.")
    print(f"Guide-disc radii: {DISK_RADIUS_ROOT} m -> {DISK_RADIUS_TIP} m")
    print("Guide-disc radii by frame [mm]: " + ", ".join(f"{1.0e3 * radius:.3f}" for radius in DISK_RADII))
    print(
        "Loaded cable-center radii by frame [mm]: "
        + ", ".join(f"{1.0e3 * radius:.3f}" for radius in cable_contact_radii)
    )
    print(
        f"Mass calibration: active shell={1.0e3 * ACTIVE_SHELL_MASS_KG:.1f} g, "
        f"guide disks={1.0e3 * GUIDE_DISK_TOTAL_MASS_KG:.1f} g, "
        f"active total={1.0e3 * (ACTIVE_SHELL_MASS_KG + GUIDE_DISK_TOTAL_MASS_KG):.1f} g; "
        f"shell massScale={SHELL_MASS_SCALE:.6f}."
    )
    return root
