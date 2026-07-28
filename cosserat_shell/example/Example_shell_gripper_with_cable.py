"""Two-jaw Cosserat shell gripper actuated by differential cables."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import math
from dataclasses import dataclass

import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.collision import add_shell_collision
from shell_scene.geometry import ShellGeometry
from shell_scene.mechanics import material_value
from shell_scene.parameters import (
    AssemblyParameters,
    BoundaryParameters,
    DynamicsParameters,
    GeometryParameters,
    MassParameters,
    MaterialParameters,
    VisualParameters,
)
from shell_scene.sphere import rigid_position, sphere_offsets, sphere_triangles


N_RODS = 6
N_SECTIONS = 10
JAW_LENGTH = 0.30
JAW_WIDTH = 0.20
JAW_RADIUS = 0.05
JAW_ROD_RADIUS = 0.005
JAW_GAP = 0.15
JAW_CABLE_OFFSET = 1.5 * JAW_ROD_RADIUS
BASE_TRANSLATION_STEP = 0.001
BASE_TRANSLATION_LIMIT = 0.10
FLOOR_X = JAW_LENGTH + 0.02
FLOOR_Y_HALF = 0.40
FLOOR_Z_MIN = -0.25
FLOOR_Z_MAX = 0.35
SPHERE_RADIUS = 0.045
SPHERE_POSITION = (FLOOR_X - SPHERE_RADIUS - 0.002, 0.0, 0.0)
SPHERE_MASS = 0.005
SPHERE_COLLISION_GROUP = 1

DYNAMICS = DynamicsParameters(
    time_step=0.01,
    first_order_relaxation=False,
    rayleigh_mass=0.05,
    rayleigh_stiffness=0.05,
    gravity=(9.8, 0.0, 0),
)
MASS = MassParameters(
    density=1.0,
    thickness=0.01,
    drilling_alpha=1.0,
    cylinder_scale=80.0,
    plate_scale=20.0,
    consistent_shell_gravity=True,
)
MATERIAL = MaterialParameters(
    cylinder_young_modulus=2.0e5,
    plate_young_modulus=5.0e4,
    poisson_ratio=0.3,
    thickness=0.01,
    shear_correction=5.0 / 6.0,
    drilling_correction=0.7,
    constitutive_model="six_parameter",
)
BOUNDARY = BoundaryParameters(
    clamp_base=True,
    clamp_stiffness=1.0e10,
    mouse_button="Left",
    mouse_stiffness=300.0,
    mouse_arrow_size=0.01,
)
VISUAL = VisualParameters(
    show_rigid_frames=False,
    show_rod_centerlines=True,
    rigid_frame_scale=0.02,
    rod_line_width=0.01,
)
ASSEMBLY = AssemblyParameters(parallel_threads=8)


@dataclass(frozen=True)
class CollisionParameters:
    group: int = 2
    triangle: bool = True
    line: bool = False
    point: bool = False
    self_collision: bool = False
    alarm_distance: float = 0.01
    contact_distance: float = 0.005
    friction_coefficient: float = 0.8
    floor_color: tuple[float, float, float, float] = (0.24, 0.26, 0.30, 1.0)


COLLISION = CollisionParameters()


def make_jaw_geometry(center_y):
    base_positions = []
    for rod in range(N_RODS):
        transverse = -0.5 * JAW_WIDTH + JAW_WIDTH * rod / (N_RODS - 1)
        base_positions.extend((0.0, center_y, transverse))
    return ShellGeometry(GeometryParameters(
        rods=N_RODS,
        sections=N_SECTIONS,
        transverse_refinement=1,
        radius=JAW_RADIUS,
        rod_radius=JAW_ROD_RADIUS,
        mode="plate",
        closed=False,
        width=JAW_WIDTH,
        length=JAW_LENGTH,
        base_positions=tuple(base_positions),
        samples_per_strip=2,
        samples_per_section=2,
    ))


def add_cable(frame_node, frames_mo, base_mo, geometry, name, rod_index, offset_y):
    frame_positions = geometry.rod_frame_positions(rod_index)
    frame_indices = list(range(geometry.sections + 1))
    cable_positions = [[pose[0], pose[1] + offset_y, pose[2]] for pose in frame_positions]

    cable_node = frame_node.addChild(name)
    cable_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="cable_points",
        position=cable_positions,
        showObject=True,
        showObjectScale=0.004,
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
        position=[[frame_positions[0][0], frame_positions[0][1] + offset_y, frame_positions[0][2]]],
        showObject=True,
        showObjectScale=0.006,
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
        name="cable",
        indices=frame_indices,
        pullPoint=pull_mo.position.getLinkPath(),
        maxPositiveDisp=0.20,
        maxNegativeDisp=0.20,
        maxDispVariation=0.005,
        minForce=0.0,
        valueType="displacement",
        value=[0.0],
    )


class GripperCableController(Sofa.Core.Controller):
    """Q closes and A opens with a continuous antagonistic cable command."""

    def __init__(self, cable_pairs, step=0.001, maximum=0.16):
        super().__init__()
        self.name = "GripperCableController"
        self.cable_pairs = cable_pairs
        self.step = float(step)
        self.maximum = float(maximum)
        self.command = 0.0
        self.direction = 0.0

    def _set_cables(self):
        inner_value = max(0.0, self.command)
        outer_value = max(0.0, -self.command)
        for inner, outer, sign in self.cable_pairs:
            inner.findData("valueType").value = "displacement"
            outer.findData("valueType").value = "displacement"
            inner.findData("value").value = [inner_value]
            outer.findData("value").value = [outer_value]

    def onKeypressedEvent(self, event):
        key = event["key"].lower()
        if key in ("q", "close"):
            self.direction = 1.0
        elif key in ("a", "open"):
            self.direction = -1.0

    def onKeyreleasedEvent(self, event):
        if event["key"].lower() in ("q", "close", "a", "open"):
            self.direction = 0.0

    def onAnimateBeginEvent(self, _event):
        if self.direction == 0.0:
            return
        self.command = max(
            -self.maximum,
            min(self.maximum, self.command + self.direction * self.step),
        )
        self._set_cables()


class GripperBaseController(Sofa.Core.Controller):
    """Translate both jaw bases along X through their rest-shape targets."""

    def __init__(self, control_targets, step=BASE_TRANSLATION_STEP, limit=BASE_TRANSLATION_LIMIT):
        super().__init__()
        self.name = "GripperBaseController"
        self.control_targets = []
        self.step = float(step)
        self.limit = float(limit)
        self.translation = 0.0
        self.direction = 0.0

        for base_target, frame_target in control_targets:
            self.control_targets.append(
                (
                    base_target,
                    frame_target,
                    list(base_target.position.value[0]),
                    list(frame_target.position.value[0]),
                )
            )

    def _apply_targets(self):
        for base_target, frame_target, base_reference, frame_reference in self.control_targets:
            base_pose = list(base_reference)
            frame_pose = list(frame_reference)
            base_pose[0] += self.translation
            frame_pose[0] += self.translation
            base_target.position.value = [base_pose]
            frame_target.position.value = [frame_pose]
            base_target.velocity.value = [[0.0] * 6]
            frame_target.velocity.value = [[0.0] * 6]

    def onKeypressedEvent(self, event):
        key = event["key"].lower()
        if key in ("1", "r"):
            self.direction = 1.0
        elif key in ("2", "f"):
            self.direction = -1.0

    def onKeyreleasedEvent(self, event):
        if event["key"].lower() in ("1", "2", "r", "f"):
            self.direction = 0.0

    def onAnimateBeginEvent(self, _event):
        if self.direction == 0.0:
            return
        self.translation = max(
            -self.limit,
            min(self.limit, self.translation + self.direction * self.step),
        )
        self._apply_targets()


def add_jaw(solver, control_node, geometry, name, color, cable_sign, collision_group):
    jaw = solver.addChild(name)
    rod_state_paths = []
    frame_state_paths = []
    base_state_paths = []
    cable_pairs = []
    control_targets = []

    for rod in range(geometry.n_rods):
        rod_node = jaw.addChild(f"rod_{rod}")
        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[geometry.rod_frame_positions(rod)[0]],
            showObject=False,
            tags="NoPicking",
        )
        base_state_paths.append(base_mo.getLinkPath())
        base_target_node = control_node.addChild(f"{name}_rod_{rod}_base_target")
        base_target = base_target_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_target_mo",
            position=[geometry.rod_frame_positions(rod)[0]],
            showObject=False,
            tags="NoPicking",
        )
        if BOUNDARY.clamp_base:
            base_node.addObject(
                "RestShapeSpringsForceField",
                name="base_spring",
                stiffness=BOUNDARY.clamp_stiffness,
                angularStiffness=BOUNDARY.clamp_stiffness,
                external_points=[0],
                external_rest_shape=base_target.getLinkPath(),
                mstate="@base_mo",
                points=[0],
                template="Rigid3d",
            )

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=geometry.rod_frame_positions(rod),
            showObject="1" if VISUAL.show_rigid_frames else "0",
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
        )
        frame_target_node = control_node.addChild(f"{name}_rod_{rod}_frame_target")
        frame_target = frame_target_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="frame_target_mo",
            position=[geometry.rod_frame_positions(rod)[0]],
            showObject=False,
            tags="NoPicking",
        )
        frame_state_paths.append(frames_mo.getLinkPath())
        if BOUNDARY.clamp_base:
            frame_node.addObject(
                "RestShapeSpringsForceField",
                name="frame_base_spring",
                stiffness=BOUNDARY.clamp_stiffness,
                angularStiffness=BOUNDARY.clamp_stiffness,
                external_points=[0],
                external_rest_shape=frame_target.getLinkPath(),
                mstate="@FramesMO",
                points=[0],
                template="Rigid3d",
            )
        control_targets.append((base_target, frame_target))

        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(geometry.sections)],
            tags="NoPicking",
        )
        rod_state_paths.append(rod_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            curv_abs_input=geometry.curv_abs(),
            curv_abs_output=geometry.curv_abs(),
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
            radius=geometry.rod_radius,
        )

        if rod in (0, geometry.n_rods - 1):
            inner_offset = cable_sign * JAW_CABLE_OFFSET
            outer_offset = -cable_sign * JAW_CABLE_OFFSET
            inner = add_cable(frame_node, frames_mo, base_mo, geometry, "inner_cable", rod, inner_offset)
            outer = add_cable(frame_node, frames_mo, base_mo, geometry, "outer_cable", rod, outer_offset)
            cable_pairs.append((inner, outer, cable_sign))

    shell_q = jaw.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=geometry.shell_q_rest_positions(),
        tags="NoPicking",
    )
    shell_q.addObject("StrainAssemblyMapping", input=" ".join(rod_state_paths), output=shell_q_mo.getLinkPath())
    shell_q.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_force",
        nRods=geometry.n_rods,
        nSections=geometry.sections,
        length=geometry.length,
        radius=geometry.radius,
        geometryMode=geometry.mode,
        width=geometry.width,
        basePositions=geometry.base_positions,
        closed=geometry.is_closed,
        youngModulus=material_value(
            geometry,
            cylinder=MATERIAL.cylinder_young_modulus,
            plate=MATERIAL.plate_young_modulus,
        ),
        poissonRatio=MATERIAL.poisson_ratio,
        shellThickness=MATERIAL.thickness,
        shearCorrection=MATERIAL.shear_correction,
        drillingCorrection=MATERIAL.drilling_correction,
        baseFrameStates=" ".join(base_state_paths),
    )
    shell_q.addObject(
        "CosseratMass",
        template="Vec6d",
        name="cosserat_mass",
        nRods=geometry.n_rods,
        nSections=geometry.sections,
        length=geometry.length,
        radius=geometry.radius,
        geometryMode=geometry.mode,
        width=geometry.width,
        basePositions=geometry.base_positions,
        closed=geometry.is_closed,
        density=MASS.density,
        shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha,
        massScale=material_value(geometry, cylinder=MASS.cylinder_scale, plate=MASS.plate_scale),
        enableConsistentGravity=MASS.consistent_shell_gravity,
        baseFrameStates=" ".join(base_state_paths),
    )

    surface = jaw.addChild("surface")
    surface.addObject("MeshTopology", name="surface_topology", quads=geometry.surface_quads())
    surface_mo = surface.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="surface_points",
        position=geometry.surface_positions(),
        showObject=False,
        tags="NoPicking",
    )
    surface.addObject(
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="surface_frame_mapping",
        input=" ".join(frame_state_paths),
        output=surface_mo.getLinkPath(),
        samplesPerStrip=geometry.samples_per_strip,
        samplesPerSection=geometry.samples_per_section,
        closed=geometry.is_closed,
    )
    add_shell_collision(
        surface,
        geometry=geometry,
        frame_paths=frame_state_paths,
        group=collision_group,
        triangle=COLLISION.triangle,
        line=COLLISION.line,
        point=COLLISION.point,
        self_collision=COLLISION.self_collision,
        # The two jaws share the same local x/z parameterization.  Reverse
        # only the right collision surface so both normals face the sphere.
        reverse_winding=(name == "right_jaw"),
    )
    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        quads="@../surface_topology.quads",
        color=color,
    )
    visual.addObject("IdentityMapping", input="@../surface_points", output="@Visual")
    return cable_pairs, control_targets, base_state_paths


def add_sphere(root):
    sphere = root.addChild("sphere")
    sphere.addObject("EulerImplicitSolver", firstOrder=False)
    sphere.addObject("EigenSparseLU", name="sphere_linear_solver", template="CompressedRowSparseMatrixd")
    sphere_mo = sphere.addObject(
        "MechanicalObject",
        name="sphere_mo",
        template="Rigid3d",
        position=rigid_position(SPHERE_POSITION),
        showObject=False,
        tags="NoPicking",
    )
    sphere.addObject("UniformMass", template="Rigid3d", totalMass=SPHERE_MASS)

    collision = sphere.addChild("collision")
    collision_mo = collision.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="sphere_collision_points",
        position=[[0.0, 0.0, 0.0]],
        showObject=False,
        tags="NoPicking",
    )
    collision.addObject(
        "SphereCollisionModel",
        name="sphere_collision",
        radius=SPHERE_RADIUS,
        group=SPHERE_COLLISION_GROUP,
    )
    collision.addObject(
        "RigidMapping",
        name="sphere_collision_mapping",
        input=sphere_mo.getLinkPath(),
        output=collision_mo.getLinkPath(),
    )

    visual = sphere.addChild("visual")
    visual.addObject(
        "MeshTopology",
        name="sphere_visual_topology",
        position=sphere_offsets(SPHERE_RADIUS, 16, 32),
        triangles=sphere_triangles(16, 32),
    )
    sphere_visual = visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        triangles="@../sphere_visual_topology.triangles",
        color=[0.95, 0.32, 0.08, 1.0],
    )
    visual.addObject(
        "RigidMapping",
        name="sphere_visual_mapping",
        input=sphere_mo.getLinkPath(),
        output=sphere_visual.getLinkPath(),
    )
    sphere.addObject("GenericConstraintCorrection")
    return sphere


def add_floor(root):
    """Add a fixed Y-Z floor plane with its normal along X."""
    positions = [
        [FLOOR_X, -FLOOR_Y_HALF, FLOOR_Z_MIN],
        [FLOOR_X, FLOOR_Y_HALF, FLOOR_Z_MIN],
        [FLOOR_X, FLOOR_Y_HALF, FLOOR_Z_MAX],
        [FLOOR_X, -FLOOR_Y_HALF, FLOOR_Z_MAX],
    ]
    triangles = [[0, 1, 2], [0, 2, 3]]

    floor = root.addChild("floor")
    floor.addObject(
        "MeshTopology",
        name="floor_topology",
        position=positions,
        triangles=triangles,
    )
    floor_mo = floor.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="floor_mo",
        position=positions,
        showObject=False,
        tags="NoPicking",
    )

    collision = floor.addChild("collision")
    collision.addObject("MeshTopology", src="@../floor_topology")
    collision_mo = collision.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="floor_collision_mo",
        src="@../floor_mo",
        showObject=False,
    )
    collision.addObject(
        "TriangleCollisionModel",
        name="floor_triangle_collision",
        moving=False,
        simulated=False,
    )
    collision.addObject(
        "IdentityMapping",
        input=floor_mo.getLinkPath(),
        output=collision_mo.getLinkPath(),
    )

    visual = floor.addChild("visual")
    visual_model = visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        triangles="@../floor_topology.triangles",
        color=COLLISION.floor_color,
    )
    visual.addObject(
        "IdentityMapping",
        input=floor_mo.getLinkPath(),
        output=visual_model.getLinkPath(),
    )
    return floor


def createScene(root):
    add_required_plugins(root)
    root.addObject("RequiredPlugin", name="plugin_SoftRobots", pluginName="SoftRobots")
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
    root.addObject(
        "NewProximityIntersection",
        alarmDistance=COLLISION.alarm_distance,
        contactDistance=COLLISION.contact_distance,
    )
    root.addObject(
        "RuleBasedContactManager",
        responseParams=f"mu={COLLISION.friction_coefficient} stiffness=1000",
        response="FrictionContactConstraint",
        rules="default",
    )
    root.addObject("VisualStyle", displayFlags="showVisualModels showCollisionModels hideMechanicalMappings")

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
    control_node = root.addChild("gripper_base_control")

    left_geometry = make_jaw_geometry(-0.5 * JAW_GAP)
    right_geometry = make_jaw_geometry(0.5 * JAW_GAP)
    left_cables, left_base_targets, _left_base_states = add_jaw(
        solver, control_node, left_geometry, "left_jaw", [0.12, 0.48, 0.95, 0.65], 1.0, COLLISION.group
    )
    right_cables, right_base_targets, _right_base_states = add_jaw(
        solver, control_node, right_geometry, "right_jaw", [0.95, 0.35, 0.12, 0.65], -1.0, COLLISION.group + 1
    )

    root.addObject(GripperCableController(left_cables + right_cables, step=0.001, maximum=0.16))
    root.addObject(GripperBaseController(left_base_targets + right_base_targets))
    add_floor(root)
    add_sphere(root)
    print("Gripper controls: hold Q to close, hold A to open")
    print("Base controls: hold 1/R to move +X, hold 2/F to move -X")
    print("Contact friction coefficient: mu=0.5")
    return root
