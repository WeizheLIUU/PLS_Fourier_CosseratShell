"""Cable-actuated Cosserat shell wing with a kinematically controlled root."""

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
from shell_scene.parameters import AssemblyParameters, BoundaryParameters, DynamicsParameters, GeometryParameters, MassParameters, MaterialParameters, VisualParameters


GEOMETRY = ShellGeometry(GeometryParameters(
    rods=5, sections=8, transverse_refinement=1, radius=0.05, rod_radius=0.005, 
    mode="plate", closed=False, width=0.20, length=0.3, 
    base_positions=(0.0, -0.10, 0.0,
                    0.0, -0.05, 0.0,
                    0.0, 0.0, 0.0, 
                    0.0, 0.05, 0.0, 
                    0.0, 0.10, 0.0), 
    samples_per_strip=2, samples_per_section=2))
DYNAMICS = DynamicsParameters(time_step=0.01, first_order_relaxation=False, 
                              rayleigh_mass=0.05, rayleigh_stiffness=0.05, 
                              gravity=(0.0, 0.0, -9.8))
MASS = MassParameters(density=1.0, thickness=0.01, 
                      drilling_alpha=1.0, cylinder_scale=80.0, plate_scale=20.0,
                      consistent_shell_gravity=True)  # options: True = shell Gauss gravity; False = disabled
MATERIAL = MaterialParameters(cylinder_young_modulus=2.0e5, 
                              plate_young_modulus=2.0e5, 
                              poisson_ratio=0.3, thickness=0.01, 
                              shear_correction=5.0/6.0, drilling_correction=0.7,
                              constitutive_model="six_parameter")  # options: "six_parameter", "legacy"
BOUNDARY = BoundaryParameters(clamp_base=True, clamp_stiffness=1.0e10,
                              mouse_button="Left", mouse_stiffness=300.0, mouse_arrow_size=0.01)
VISUAL = VisualParameters(show_rigid_frames=False, show_rod_centerlines=True, rigid_frame_scale=0.02, rod_line_width=0.01, color_quantity="strainNorm")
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


COLLISION = CollisionParameters()

CABLE_OFFSET = 1.5 * GEOMETRY.rod_radius
CABLE_MAX_DISPLACEMENT = 0.5
CABLE_DISPLACEMENT_STEP = 0.0005
CABLE_MAX_VARIATION = 0.01
BASE_TRANSLATION_STEP = 0.01
BASE_ROTATION_STEP = math.radians(1.0)


class WingBaseKeyboardController(Sofa.Core.Controller):
    """Move the entire wing root along X and rotate it about its X axis."""

    def __init__(self, control_targets, translation_step, rotation_step):
        super().__init__()
        self.name = "WingBaseKeyboardController"
        self.translation_step = float(translation_step)
        self.rotation_step = float(rotation_step)
        self.translation = 0.0
        self.rotation = 0.0
        self.translation_direction = 0.0
        self.rotation_direction = 0.0
        self.states = []

        for base_target, frame_target in control_targets:
            self.states.append((
                base_target,
                frame_target,
                list(base_target.position.value[0]),
                list(frame_target.position.value[0]),
            ))

    @staticmethod
    def _multiply_quaternions(left, right):
        lx, ly, lz, lw = left
        rx, ry, rz, rw = right
        return [
            lw * rx + lx * rw + ly * rz - lz * ry,
            lw * ry - lx * rz + ly * rw + lz * rx,
            lw * rz + lx * ry - ly * rx + lz * rw,
            lw * rw - lx * rx - ly * ry - lz * rz,
        ]

    def _transform_pose(self, pose):
        half_angle = 0.5 * self.rotation
        root_rotation = [math.sin(half_angle), 0.0, 0.0, math.cos(half_angle)]
        y = math.cos(self.rotation) * pose[1] - math.sin(self.rotation) * pose[2]
        z = math.sin(self.rotation) * pose[1] + math.cos(self.rotation) * pose[2]
        return [
            pose[0] + self.translation,
            y,
            z,
            *self._multiply_quaternions(root_rotation, pose[3:7]),
        ]

    def _update_targets(self):
        for base_target, frame_target, base_reference, frame_reference in self.states:
            base_pose = self._transform_pose(base_reference)
            frame_pose = self._transform_pose(frame_reference)
            base_target.position.value = [base_pose]
            base_target.velocity.value = [[0.0] * 6]
            frame_target.position.value = [frame_pose]
            frame_target.velocity.value = [[0.0] * 6]

    def onKeypressedEvent(self, event):
        key = event["key"].lower()
        if key in ("1", "&", "r"):
            self.translation_direction = 1.0
        elif key in ("2", "é", "f"):
            self.translation_direction = -1.0
        elif key in ("+", "=", "t"):
            self.rotation_direction = 1.0
        elif key in ("-", "_", "g"):
            self.rotation_direction = -1.0
        else:
            return

        self.translation += self.translation_direction * self.translation_step
        self.rotation += self.rotation_direction * self.rotation_step
        self._update_targets()
        print(
            "[Wing root] "
            f"x={self.translation:.4f}, roll={math.degrees(self.rotation):.1f} deg"
        )

    def onKeyreleasedEvent(self, event):
        key = event["key"].lower()
        if key in ("1", "&", "2", "é", "r", "f"):
            self.translation_direction = 0.0
        elif key in ("+", "=", "-", "_", "t", "g"):
            self.rotation_direction = 0.0

    def onAnimateBeginEvent(self, _event):
        if self.translation_direction == 0.0 and self.rotation_direction == 0.0:
            return

        self.translation += self.translation_direction * self.translation_step
        self.rotation += self.rotation_direction * self.rotation_step
        self._update_targets()


class WingCableController(Sofa.Core.Controller):
    """Independently pull and release three cables on each outer rod."""

    def __init__(self, *, differential_controls, single_controls):
        super().__init__()
        self.name = "WingCableController"
        self.key_actions = {}
        self.values = {}
        for name, positive_cable, negative_cable, positive_key, negative_key in differential_controls:
            self.values[name] = 0.0
            action = ("differential", name, positive_cable, negative_cable)
            self.key_actions[positive_key] = action + (1.0,)
            self.key_actions[negative_key] = action + (-1.0,)
        for name, cable, pull_key, release_key in single_controls:
            self.values[name] = 0.0
            action = ("single", name, cable, None)
            self.key_actions[pull_key] = action + (1.0,)
            self.key_actions[release_key] = action + (-1.0,)
        self.active_key = None

    def onKeypressedEvent(self, event):
        key = event["key"].lower()
        if key in self.key_actions:
            self.active_key = key

    def onKeyreleasedEvent(self, event):
        if event["key"].lower() == self.active_key:
            self.active_key = None

    def onAnimateBeginEvent(self, _event):
        if self.active_key is None:
            return

        mode, name, positive_cable, negative_cable, direction = self.key_actions[self.active_key]
        limit = CABLE_MAX_DISPLACEMENT
        value = self.values[name] + direction * CABLE_DISPLACEMENT_STEP
        lower_bound = -limit if mode == "differential" else 0.0
        value = max(lower_bound, min(limit, value))
        self.values[name] = value
        positive_cable.findData("valueType").value = "displacement"
        positive_cable.findData("value").value = [value]
        if negative_cable is not None:
            negative_cable.findData("valueType").value = "displacement"
            negative_cable.findData("value").value = [-value]


def add_wing_cable(frame_node, frames_mo, base_mo, rod_index, name, offset_y, offset_z):
    frame_indices = list(range(GEOMETRY.sections + 1))
    frame_positions = GEOMETRY.rod_frame_positions(rod_index)
    cable_positions = [
        [pose[0], pose[1] + offset_y, pose[2] + offset_z]
        for pose in frame_positions
    ]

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
        position=[[
            frame_positions[0][0],
            frame_positions[0][1] + offset_y,
            frame_positions[0][2] + offset_z,
        ]],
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
        maxPositiveDisp=CABLE_MAX_DISPLACEMENT,
        maxNegativeDisp=CABLE_MAX_DISPLACEMENT,
        maxDispVariation=CABLE_MAX_VARIATION,
        minForce=0.0,
        valueType="force",
        value=[0.0],
    )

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
        responseParams="mu=0.0 stiffness=1000",
        response="FrictionContactConstraint",
        rules="default",
    )
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels showBehaviorModels showCollisionModels",
    )

    root_control = root.addChild("wing_root_control")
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
    frame_state_paths = []
    base_state_paths = []
    wing_cables = {"left": {}, "right": {}}
    base_control_targets = []
    for rod in range(GEOMETRY.n_rods):
        control_rod = root_control.addChild(f"rod_{rod}")
        base_target_node = control_rod.addChild("base_target")
        frame_target_node = control_rod.addChild("frame_target")
        rod_node = solver.addChild(f"rod_{rod}_strain")
        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[GEOMETRY.rod_frame_positions(rod)[0]],
            showObject=False,
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
            tags="NoPicking",
        )
        base_state_paths.append(base_mo.getLinkPath())
        base_target = base_target_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_target",
            position=[GEOMETRY.rod_frame_positions(rod)[0]],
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
                template="Rigid3d",
                points=[0],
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
        frame_state_paths.append(frames_mo.getLinkPath())
        frame_target = frame_target_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="frame_base_target",
            position=[GEOMETRY.rod_frame_positions(rod)[0]],
            showObject=False,
            tags="NoPicking",
        )
        if BOUNDARY.clamp_base:
            frame_node.addObject(
                "RestShapeSpringsForceField",
                name="frame_base_spring",
                stiffness=BOUNDARY.clamp_stiffness,
                angularStiffness=BOUNDARY.clamp_stiffness,
                external_points=[0],
                external_rest_shape=frame_target.getLinkPath(),
                mstate="@FramesMO",
                template="Rigid3d",
                points=[0],
            )
        base_control_targets.append((base_target, frame_target))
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
            curv_abs_input=GEOMETRY.curv_abs(),
            curv_abs_output=GEOMETRY.curv_abs(),
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
            debug=0,
            radius=GEOMETRY.rod_radius,
            color=[0.0, 0.8, 0.25, 0.8],
        )

        if rod == 0 or rod == GEOMETRY.n_rods - 1:
            side = "left" if rod == 0 else "right"
            outward_y = -CABLE_OFFSET if side == "left" else CABLE_OFFSET
            cable_offsets = (
                ("top", 0.0, CABLE_OFFSET),
                ("outer", outward_y, 0.0),
                ("bottom", 0.0, -CABLE_OFFSET),
            )
            for position_name, offset_y, offset_z in cable_offsets:
                wing_cables[side][position_name] = add_wing_cable(
                    frame_node,
                    frames_mo,
                    base_mo,
                    rod,
                    f"{side}_{position_name}_cable",
                    offset_y,
                    offset_z,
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
        input=" ".join(rod_state_paths),
        output=shell_q_mo.getLinkPath(),
    )

    shell_q.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_force",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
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
        baseFrameStates=" ".join(base_state_paths),
    )

    shell_q.addObject(
        "CosseratMass",
        template="Vec6d",
        name="cosserat_mass",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=GEOMETRY.is_closed,
        density=MASS.density,
        shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha,
        massScale=material_value(GEOMETRY, cylinder=MASS.cylinder_scale, plate=MASS.plate_scale),
        enableConsistentGravity=MASS.consistent_shell_gravity,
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
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="shell_surface_frame_mapping",
        input=" ".join(frame_state_paths),
        output=shell_mo.getLinkPath(),
        samplesPerStrip=GEOMETRY.samples_per_strip,
        samplesPerSection=GEOMETRY.samples_per_section,
        closed=GEOMETRY.is_closed,
    )
    add_shell_collision(
        shell,
        geometry=GEOMETRY,
        frame_paths=frame_state_paths,
        group=COLLISION.group,
        triangle=COLLISION.triangle,
        line=COLLISION.line,
        point=COLLISION.point,
        self_collision=COLLISION.self_collision,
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

    root.addObject(
        WingCableController(
            differential_controls=(
                ("left_vertical", wing_cables["left"]["top"], wing_cables["left"]["bottom"], "q", "a"),
                ("right_vertical", wing_cables["right"]["top"], wing_cables["right"]["bottom"], "u", "j"),
            ),
            single_controls=(
                ("left_outer", wing_cables["left"]["outer"], "w", "s"),
                ("right_outer", wing_cables["right"]["outer"], "i", "k"),
            ),
        )
    )
    root.addObject(
        WingBaseKeyboardController(
            base_control_targets,
            translation_step=BASE_TRANSLATION_STEP,
            rotation_step=BASE_ROTATION_STEP,
        )
    )

    print("Vertical differential cables: Q/A left up/down, U/J right up/down")
    print("Outer cables: W/S left pull/release, I/K right pull/release")
    print("Wing root: 1/2 or R/F translate along X, +/- or T/G rotate about X")

    return root
