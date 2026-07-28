"""Flapping wing using collision2's strain-primary Cosserat-shell topology.

Only the two span-end base poses are prescribed.  Every interior rod base is
an independent, dynamic SE(3) state coupled to the shell force and mass.
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import math

import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.wing import WingGeometryParameters, WingShellGeometry


GEOMETRY = WingShellGeometry(WingGeometryParameters(
    rods=8,
    sections=8,
    transverse_refinement=1,
    radius=0.1,
    rod_radius=0.005,
    mode="custom",
    closed=False,
    width=0.2,
    length=0.2,
    layout_enabled=True,
    layout_preset="fan",
    root_y=-0.10,
    span=0.28,
    root_chord=0.2,
    tip_chord=0.42 * 0.2,
    leading_edge_sweep=0.045,
    dihedral=0.012,
    taper_exponent=0.85,
    span_distribution_exponent=1.15,
    samples_per_strip=2,
    samples_per_section=2,
))

TIME_STEP = 0.01
GRAVITY = [0.0, -1.0, 0.0]
RAYLEIGH_MASS = 0.1
RAYLEIGH_STIFFNESS = 0.05

MASS_DENSITY = 1.0
MASS_THICKNESS = 0.01
MASS_DRILLING_ALPHA = 1.0
MASS_SCALE = 1.0

YOUNG_MODULUS = 5.0e6
POISSON_RATIO = 0.3
SHELL_THICKNESS = 0.01
SHEAR_CORRECTION = 5.0 / 6.0
DRILLING_CORRECTION = 0.7

FLAP_AXIS = "y"
FLAP_AMPLITUDE_DEG = 45.0
FLAP_FREQUENCY_HZ = 0.5
FLAP_DIFFERENTIAL_PHASE_DEG = 130.0
FLAP_STARTUP_TIME = 1.0

SHOW_RIGID_FRAMES = True
RIGID_FRAME_SCALE = 0.01
MOUSE_ATTACH_ENABLED = True
MOUSE_ATTACH_BUTTON = "Left"
MOUSE_ATTACH_STIFFNESS = 300.0


def _axis_vector(axis):
    if str(axis).lower() in ("x", "roll"):
        return [1.0, 0.0, 0.0]
    if str(axis).lower() in ("z", "yaw"):
        return [0.0, 0.0, 1.0]
    return [0.0, 1.0, 0.0]


def _quaternion_product(a, b):
    ax, ay, az, aw = a
    bx, by, bz, bw = b
    return [
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
        aw * bw - ax * bx - ay * by - az * bz,
    ]


def _axis_angle_quaternion(axis, angle):
    x, y, z = _axis_vector(axis)
    half_angle = 0.5 * angle
    scale = math.sin(half_angle)
    return [x * scale, y * scale, z * scale, math.cos(half_angle)]


class EndpointBaseFlapController(Sofa.Core.Controller):
    """Prescribe the two end bases; leave every interior base dynamic."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.controls = kwargs["controls"]
        self.amplitude = math.radians(float(kwargs["amplitudeDeg"]))
        self.frequency = float(kwargs["frequencyHz"])
        self.phase_offset = math.radians(float(kwargs["differentialPhaseDeg"]))
        self.startup_time = max(0.0, float(kwargs["startupTime"]))
        self.dt = float(kwargs["dt"])
        self.time = 0.0
        self._apply()

    def _envelope(self):
        if self.startup_time == 0.0:
            return 1.0, 0.0
        u = min(1.0, self.time / self.startup_time)
        return u * u * (3.0 - 2.0 * u), 6.0 * u * (1.0 - u) / self.startup_time

    def _apply(self):
        envelope, envelope_dot = self._envelope()
        omega = 2.0 * math.pi * self.frequency
        axis = _axis_vector(FLAP_AXIS)
        for base_mo, rest_pose, sign in self.controls:
            phase = sign * 0.5 * self.phase_offset
            carrier = math.sin(omega * self.time + phase)
            angle = self.amplitude * envelope * carrier
            angular_speed = self.amplitude * (
                envelope_dot * carrier + envelope * omega * math.cos(omega * self.time + phase)
            )
            rotation = _axis_angle_quaternion(FLAP_AXIS, angle)
            pose = [*rest_pose[:3], *_quaternion_product(rotation, rest_pose[3:7])]
            base_mo.position.value = [pose]
            base_mo.rest_position.value = [pose]
            base_mo.velocity.value = [[0.0, 0.0, 0.0, *(angular_speed * value for value in axis)]]

    def onAnimateBeginEvent(self, _event):
        self.time += self.dt
        self._apply()


def createScene(root):
    add_required_plugins(root)
    root.gravity = GRAVITY
    root.dt = TIME_STEP
    root.addObject("BackgroundSetting", color="1 1 1 0")
    if MOUSE_ATTACH_ENABLED:
        root.addObject(
            "AttachBodyButtonSetting",
            button=MOUSE_ATTACH_BUTTON,
            stiffness=MOUSE_ATTACH_STIFFNESS,
        )
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1.0e-8, maxIterations=500)
    root.addObject("VisualStyle", displayFlags="showVisualModels showForceFields hideMechanicalMappings")

    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        name="time_integrator",
        firstOrder=False,
        rayleighMass=RAYLEIGH_MASS,
        rayleighStiffness=RAYLEIGH_STIFFNESS,
    )
    add_linear_solver(solver)
    solver.addObject("GenericConstraintCorrection")

    shell_q_node = solver.addChild("shell_q")
    shell_q = shell_q_node.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=GEOMETRY.shell_q_rest_positions(),
        tags="NoPicking",
    )

    base_paths = []
    frame_paths = []
    endpoint_controls = []
    endpoint_rods = {0, GEOMETRY.n_rods - 1}
    for rod in range(GEOMETRY.n_rods):
        rod_node = solver.addChild(f"rod_{rod}_strain")
        base_node = rod_node.addChild("base")
        rest_pose = GEOMETRY.rod_frame_positions(rod)[0]
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[rest_pose],
            showObject=SHOW_RIGID_FRAMES,
            showIndices=False,
            showObjectScale=RIGID_FRAME_SCALE,
            tags="NoPicking",
        )
        if rod in endpoint_rods:
            base_node.addObject("FixedProjectiveConstraint", template="Rigid3d", indices=[0])
            endpoint_controls.append((base_mo, rest_pose, -1.0 if rod == 0 else 1.0))
        base_paths.append(base_mo.getLinkPath())

        frame_node = base_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=GEOMETRY.rod_frame_positions(rod),
            showObject=SHOW_RIGID_FRAMES,
            showIndices=False,
            showObjectScale=RIGID_FRAME_SCALE,
        )
        frame_node.addObject("UniformMass", template="Rigid3d", totalMass=0.0)
        frame_node.addObject(
            "Strain2RigidCosseratMapping",
            name="strain_to_frames_mapping",
            input1=shell_q.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=frames_mo.getLinkPath(),
            curv_abs_input=GEOMETRY.curv_abs(rod),
            curv_abs_output=GEOMETRY.curv_abs(rod),
            baseIndex=0,
            strainIndexOffset=rod * GEOMETRY.sections,
            inputUsesPhysicalStrain=True,
            mapConstraints=True,
            radius=GEOMETRY.rod_radius,
        )
        frame_paths.append(frames_mo.getLinkPath())

    solver.addObject(
        EndpointBaseFlapController(
            name="endpoint_base_flap_controller",
            controls=endpoint_controls,
            amplitudeDeg=FLAP_AMPLITUDE_DEG,
            frequencyHz=FLAP_FREQUENCY_HZ,
            differentialPhaseDeg=FLAP_DIFFERENTIAL_PHASE_DEG,
            startupTime=FLAP_STARTUP_TIME,
            dt=TIME_STEP,
        )
    )

    common_shell_arguments = dict(
        template="Vec6d",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=GEOMETRY.is_closed,
        baseFrameStates=" ".join(base_paths),
        useBaseFrameStatesInAssembly=True,
        baseFrameStatesAreIndependent=True,
    )
    shell_q_node.addObject(
        "ShellHookeLawForceField",
        name="shell_force",
        youngModulus=YOUNG_MODULUS,
        poissonRatio=POISSON_RATIO,
        shellThickness=SHELL_THICKNESS,
        shearCorrection=SHEAR_CORRECTION,
        drillingCorrection=DRILLING_CORRECTION,
        assembleBaseFrameForces=True,
        assembleBaseFrameTangent=True,
        **common_shell_arguments,
    )
    shell_q_node.addObject(
        "CosseratMass",
        name="cosserat_mass",
        density=MASS_DENSITY,
        shellThickness=MASS_THICKNESS,
        drillingAlpha=MASS_DRILLING_ALPHA,
        massScale=MASS_SCALE,
        enableConsistentGravity=True,
        assembleBaseFrameMass=True,
        **common_shell_arguments,
    )

    shell_node = solver.addChild("shell_surface")
    shell_node.addObject("MeshTopology", name="shell_topology", quads=GEOMETRY.surface_quads())
    shell_mo = shell_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_points",
        position=GEOMETRY.surface_positions(),
        showObject=False,
        tags="NoPicking",
    )
    shell_node.addObject(
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="shell_surface_frame_mapping",
        input=" ".join(frame_paths),
        output=shell_mo.getLinkPath(),
        samplesPerStrip=GEOMETRY.samples_per_strip,
        samplesPerSection=GEOMETRY.samples_per_section,
        closed=GEOMETRY.is_closed,
    )
    visual = shell_node.addChild("visual")
    visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        quads="@../shell_topology.quads",
        color=[0.18, 0.55, 0.95, 0.55],
    )
    visual.addObject("IdentityMapping", input="@../shell_points", output="@Visual")
    return root
