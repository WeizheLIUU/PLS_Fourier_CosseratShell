"""Flapping wing-like Cosserat shell scene using frame-to-strain coupling."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import math

import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.mechanics import material_value
from shell_scene.parameters import (
    BoundaryParameters,
    DynamicsParameters,
    MassParameters,
    MaterialParameters,
    VisualParameters,
)
from shell_scene.wing import BaseFlapParameters, WingGeometryParameters, WingShellGeometry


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
DYNAMICS = DynamicsParameters(
    time_step=0.01,
    first_order_relaxation=False,
    rayleigh_mass=0.05,
    rayleigh_stiffness=0.05,
    gravity=(0.0, -1.0, 0.0),
)
MASS = MassParameters(density=1.0, thickness=0.01, drilling_alpha=1.0, cylinder_scale=80.0, plate_scale=1.0,
                      consistent_shell_gravity=True)  # options: True = shell Gauss gravity; False = disabled
MATERIAL = MaterialParameters(
    cylinder_young_modulus=2.0e6,
    plate_young_modulus=5.0e6,
    poisson_ratio=0.3,
    thickness=0.01,
    shear_correction=5.0 / 6.0,
    drilling_correction=0.7,
    constitutive_model="six_parameter",  # options: "six_parameter", "legacy"
)
BOUNDARY = BoundaryParameters(
    clamp_base=True,
    clamp_stiffness=1.0e10,
    mouse_button="Left",
    mouse_stiffness=300.0,
    mouse_arrow_size=0.01,
)
BASE = {
    "states_are_independent": True,
    "passive_stiffness": 1.0e9,
    "passive_angular_stiffness": 1.0,
    "assemble_forces": False,
    "assemble_tangent": False,
    "assemble_mass": False,
}
FLAP = BaseFlapParameters(
    enabled=True,
    axis="y",
    amplitude_deg=60.0,
    frequency=0.5,
    phase_deg=0.0,
    differential_phase_deg=130.0,
    interpolate_span=True,
    rods="ends",
    startup_time=1.0,
)
VISUAL = VisualParameters(
    show_rigid_frames=True,
    show_rod_centerlines=True,
    rigid_frame_scale=0.01,
    rod_line_width=0.01,
)


def _axis_vector(axis):
    key = str(axis).lower()
    if key in ("x", "roll"):
        return [1.0, 0.0, 0.0]
    if key in ("z", "yaw"):
        return [0.0, 0.0, 1.0]
    return [0.0, 1.0, 0.0]


def _quat_mul(a, b):
    ax, ay, az, aw = a
    bx, by, bz, bw = b
    return [
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
        aw * bw - ax * bx - ay * by - az * bz,
    ]


def _quat_from_axis_angle(axis, angle):
    vx, vy, vz = _axis_vector(axis)
    half = 0.5 * angle
    scale = math.sin(half)
    return [vx * scale, vy * scale, vz * scale, math.cos(half)]


def _flapped_pose(rest_pose, angle):
    rest = [float(value) for value in rest_pose]
    quat = _quat_mul(_quat_from_axis_angle(FLAP.axis, angle), rest[3:7])
    return [rest[0], rest[1], rest[2], quat[0], quat[1], quat[2], quat[3]]


class BaseFlapController(Sofa.Core.Controller):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.base_controls = kwargs.get("baseControls", [])
        self.amplitude = math.radians(float(kwargs["amplitudeDeg"]))
        self.frequency = float(kwargs["frequency"])
        self.phase = math.radians(float(kwargs["phaseDeg"]))
        self.dt = float(kwargs["dt"])
        self.startup_time = max(0.0, float(kwargs["startupTime"]))
        self.time = 0.0
        self._apply()

    def _startup_envelope(self):
        if self.startup_time <= 0.0:
            return 1.0, 0.0
        u = min(1.0, self.time / self.startup_time)
        return u * u * (3.0 - 2.0 * u), 6.0 * u * (1.0 - u) / self.startup_time

    def _apply(self):
        axis = _axis_vector(FLAP.axis)
        omega_t = 2.0 * math.pi * self.frequency * self.time
        envelope, envelope_dot = self._startup_envelope()
        omega = 2.0 * math.pi * self.frequency
        for base_mo, frames_mo, rest_pose, phase_deg in self.base_controls:
            phase = self.phase + math.radians(float(phase_deg))
            carrier = math.sin(omega_t + phase)
            angle = self.amplitude * envelope * carrier
            angle_dot = self.amplitude * (envelope_dot * carrier + envelope * omega * math.cos(omega_t + phase))
            velocity = [0.0, 0.0, 0.0, axis[0] * angle_dot, axis[1] * angle_dot, axis[2] * angle_dot]
            pose = _flapped_pose(rest_pose, angle)
            base_mo.position.value = [pose]
            base_mo.rest_position.value = [pose]
            base_mo.velocity.value = [velocity]
            frame_pos = [list(p) for p in frames_mo.position.value]
            frame_rest = [list(p) for p in frames_mo.rest_position.value]
            frame_vel = [list(v) for v in frames_mo.velocity.value]
            if frame_pos:
                frame_pos[0] = pose
                frames_mo.position.value = frame_pos
            if frame_rest:
                frame_rest[0] = pose
                frames_mo.rest_position.value = frame_rest
            if frame_vel:
                frame_vel[0] = velocity
                frames_mo.velocity.value = frame_vel

    def onAnimateBeginEvent(self, event):
        self.time += self.dt
        self._apply()


class BaseFrameDisplaySyncController(Sofa.Core.Controller):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.frame_pairs = kwargs.get("framePairs", [])
        self._sync()

    def _sync(self):
        for base_mo, frames_mo in self.frame_pairs:
            if not len(frames_mo.position.value):
                continue
            base_pose = list(base_mo.position.value[0])
            frame_pos = [list(p) for p in frames_mo.position.value]
            frame_rest = [list(p) for p in frames_mo.rest_position.value]
            frame_vel = [list(v) for v in frames_mo.velocity.value]
            frame_pos[0] = base_pose
            frames_mo.position.value = frame_pos
            if frame_rest:
                frame_rest[0] = base_pose
                frames_mo.rest_position.value = frame_rest
            if frame_vel and len(base_mo.velocity.value):
                frame_vel[0] = list(base_mo.velocity.value[0])
                frames_mo.velocity.value = frame_vel

    def onAnimateEndEvent(self, event):
        self._sync()


def createScene(root):
    add_required_plugins(root)
    root.gravity = DYNAMICS.gravity
    root.dt = DYNAMICS.time_step
    root.addObject("BackgroundSetting", color="1 1 1 0")
    root.addObject(
        "AttachBodyButtonSetting",
        button=BOUNDARY.mouse_button,
        stiffness=BOUNDARY.mouse_stiffness,
        arrowSize=BOUNDARY.mouse_arrow_size,
    )
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1e-6, maxIterations=500)

    root.addObject("CollisionPipeline", depth=6)
    root.addObject("ParallelBruteForceBroadPhase")
    root.addObject("ParallelBVHNarrowPhase")
    root.addObject("NewProximityIntersection", alarmDistance=3, contactDistance=2)
    root.addObject(
        "RuleBasedContactManager",
        responseParams="mu=0.0 stiffness=1000",
        response="FrictionContactConstraint",
        rules="default",
    )
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels hideMechanicalMappings hideCollisionModels")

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

    rod_state_paths = []
    base_state_paths = []
    base_flap_controls = []
    base_frame_display_pairs = []
    flap_rods = GEOMETRY.base_flap_kinematic_rod_indices(FLAP)

    mass_scale = material_value(GEOMETRY, cylinder=MASS.cylinder_scale, plate=MASS.plate_scale)

    for rod in range(GEOMETRY.n_rods):
        rod_is_flap_driven = FLAP.enabled and rod in flap_rods
        rod_node = solver.addChild(f"rod_{rod}_strain")

        base_node = rod_node.addChild("base")
        base_rest_pose = GEOMETRY.rod_frame_positions(rod)[0]
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[base_rest_pose],
            showObject=False,
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
            tags="NoPicking",
        )
        base_state_paths.append(base_mo.getLinkPath())
        if BOUNDARY.clamp_base and rod_is_flap_driven:
            base_node.addObject("FixedProjectiveConstraint", template="Rigid3d", indices=[0])
        elif BOUNDARY.clamp_base:
            base_node.addObject(
                "RestShapeSpringsForceField",
                name="base_spring",
                stiffness=BASE["passive_stiffness"],
                angularStiffness=BASE["passive_angular_stiffness"],
                external_points=[0],
                mstate="@base_mo",
                points=[0],
                template="Rigid3d",
            )

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=GEOMETRY.rod_frame_positions(rod),
            showObject="1" if VISUAL.show_rigid_frames else "0",
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
        )
        base_frame_display_pairs.append((base_mo, frames_mo))
        if BOUNDARY.clamp_base and rod_is_flap_driven:
            frame_node.addObject(
                "RestShapeSpringsForceField",
                name="driven_frame_base_spring",
                stiffness=BOUNDARY.clamp_stiffness,
                angularStiffness=BOUNDARY.clamp_stiffness,
                external_points=[0],
                mstate="@FramesMO",
                points=[0],
                template="Rigid3d",
            )
            base_flap_controls.append((base_mo, frames_mo, base_rest_pose, GEOMETRY.base_flap_phase_deg(rod, FLAP)))
        elif BOUNDARY.clamp_base:
            frame_node.addObject(
                "RestShapeSpringsForceField",
                name="frame_base_spring",
                stiffness=BASE["passive_stiffness"],
                angularStiffness=BASE["passive_angular_stiffness"],
                external_points=[0],
                mstate="@FramesMO",
                points=[0],
                template="Rigid3d",
            )
        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(GEOMETRY.sections)],
            tags="NoPicking",
        )
        rod_state_paths.append(rod_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            curv_abs_input=GEOMETRY.curv_abs(rod),
            curv_abs_output=GEOMETRY.curv_abs(rod),
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
            debug=0,
            radius=GEOMETRY.rod_radius,
            color=[0.0, 0.8, 0.25, 0.8],
        )

    if FLAP.enabled and BOUNDARY.clamp_base and base_flap_controls:
        solver.addObject(
            BaseFlapController(
                name="base_flap_controller",
                baseControls=base_flap_controls,
                amplitudeDeg=FLAP.amplitude_deg,
                frequency=FLAP.frequency,
                phaseDeg=FLAP.phase_deg,
                dt=DYNAMICS.time_step,
                startupTime=FLAP.startup_time,
            )
        )

    solver.addObject(BaseFrameDisplaySyncController(name="base_frame_display_sync", framePairs=base_frame_display_pairs))

    shell_q = solver.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=GEOMETRY.shell_q_rest_positions(),
        tags="NoPicking",
    )
    shell_q.addObject("StrainAssemblyMapping", input=" ".join(rod_state_paths), output=shell_q_mo.getLinkPath())

    shell_q.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_force",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=GEOMETRY.is_closed,
        youngModulus=material_value(GEOMETRY, cylinder=MATERIAL.cylinder_young_modulus, plate=MATERIAL.plate_young_modulus),
        poissonRatio=MATERIAL.poisson_ratio,
        shellThickness=MATERIAL.thickness,
        shearCorrection=MATERIAL.shear_correction,
        drillingCorrection=MATERIAL.drilling_correction,
        useBaseFrameStatesInAssembly=BASE["states_are_independent"],
        baseFrameStatesAreIndependent=BASE["states_are_independent"],
        assembleBaseFrameForces=BASE["assemble_forces"],
        assembleBaseFrameTangent=BASE["assemble_tangent"],
        baseFrameStates=" ".join(base_state_paths),
    )
    shell_q.addObject(
        "CosseratMass",
        template="Vec6d",
        name="cosserat_mass",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=GEOMETRY.is_closed,
        density=MASS.density,
        shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha,
        massScale=mass_scale,
        enableConsistentGravity=MASS.consistent_shell_gravity,
        useBaseFrameStatesInAssembly=BASE["states_are_independent"],
        baseFrameStatesAreIndependent=BASE["states_are_independent"],
        assembleBaseFrameMass=BASE["assemble_mass"],
        baseFrameStates=" ".join(base_state_paths),
    )

    shell = solver.addChild("shell_surface")
    shell.addObject("MeshTopology", name="shell_topology", quads=GEOMETRY.surface_quads())
    shell_mo = shell.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_points",
        position=GEOMETRY.surface_positions(),
        showObject=False,
        showObjectScale=0.1,
        tags="NoPicking",
    )
    shell.addObject(
        "ShellGaussPointMapping",
        template="Vec6d,Vec3d",
        input=shell_q_mo.getLinkPath(),
        output=shell_mo.getLinkPath(),
        baseFrameStates=" ".join(base_state_paths),
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        samplesPerStrip=GEOMETRY.samples_per_strip,
        samplesPerSection=GEOMETRY.samples_per_section,
        closed=GEOMETRY.is_closed,
        drawPoints=False,
    )
    shell_visual = shell.addChild("visual")
    shell_visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        quads="@../shell_topology.quads",
        color=[0.18, 0.55, 0.95, 0.55],
        material=(
            "Default Diffuse 1 0.18 0.55 0.95 0.55 "
            "Ambient 1 0.04 0.08 0.12 1 "
            "Specular 0 0.7 0.8 0.9 1 "
            "Emissive 0 0 0 0 1 Shininess 0 35"
        ),
    )
    shell_visual.addObject("IdentityMapping", input="@../shell_points", output="@Visual")
    return root
