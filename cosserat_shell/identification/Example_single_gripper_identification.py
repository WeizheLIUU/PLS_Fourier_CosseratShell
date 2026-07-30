"""Single Cosserat-shell gripper identification scene.

The scene contains one open plate shell and four antagonistic cables:
L+/L- on the left side and R+/R- on the right side.  It is intentionally
independent from the two-jaw interactive example.  Cable commands, hanging-weight
loads, marker trajectories, and trial summaries are recorded for identification
from dynamic runs after the motion has settled.
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import Sofa

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.geometry import ShellGeometry
from shell_scene.parameters import (
    AssemblyParameters,
    BoundaryParameters,
    DynamicsParameters,
    GeometryParameters,
    MassParameters,
    MaterialParameters,
    VisualParameters,
)


CONFIG_PATH = HERE / "active_config.json"
OUTPUT_DIR = HERE / "outputs"

N_RODS = 5
N_SECTIONS = 8
LENGTH = 0.30
WIDTH = 0.20
ROD_RADIUS = 0.005
SHELL_RADIUS = 0.05
CABLE_OFFSET = 0.008
CABLE_STEP = 0.0005
CABLE_MAX_DISPLACEMENT = 0.05
GRAVITY = (0.0, 0.0, -9.81)

MARKER_SPECS = {
    "M0_base": (N_RODS // 2, 0, [0.95, 0.55, 0.05, 1.0]),
    "M1_left_mid": (0, N_SECTIONS // 2, [0.10, 0.35, 0.95, 1.0]),
    "M2_left_tip": (0, N_SECTIONS, [0.10, 0.35, 0.95, 1.0]),
    "M3_center_mid": (N_RODS // 2, N_SECTIONS // 2, [0.95, 0.55, 0.05, 1.0]),
    "M4_center_tip": (N_RODS // 2, N_SECTIONS, [0.95, 0.55, 0.05, 1.0]),
    "M5_right_mid": (N_RODS - 1, N_SECTIONS // 2, [0.75, 0.10, 0.10, 1.0]),
    "M6_right_tip": (N_RODS - 1, N_SECTIONS, [0.75, 0.10, 0.10, 1.0]),
}


def _load_config():
    if not CONFIG_PATH.is_file():
        return {}
    return json.loads(CONFIG_PATH.read_text(encoding="utf-8"))


CONFIG = _load_config()
MATERIAL_CONFIG = CONFIG.get("material", {})
MASS_CONFIG = CONFIG.get("mass", {})
DAMPING_CONFIG = CONFIG.get("damping", {})
CABLE_CONFIG = CONFIG.get("cable", {})
WEIGHT_CONFIG = CONFIG.get("cable_weights", {})

GEOMETRY = ShellGeometry(GeometryParameters(
    rods=N_RODS,
    sections=N_SECTIONS,
    transverse_refinement=1,
    radius=SHELL_RADIUS,
    rod_radius=ROD_RADIUS,
    mode="plate",
    closed=False,
    width=WIDTH,
    length=LENGTH,
    base_positions=tuple(
        value
        for rod in range(N_RODS)
        for value in (0.0, -0.5 * WIDTH + WIDTH * rod / (N_RODS - 1), 0.0)
    ),
    samples_per_strip=2,
    samples_per_section=2,
))

DYNAMICS = DynamicsParameters(
    time_step=0.01,
    first_order_relaxation=False,
    rayleigh_mass=float(DAMPING_CONFIG.get("rayleigh_mass", 0.05)),
    rayleigh_stiffness=float(DAMPING_CONFIG.get("rayleigh_stiffness", 0.05)),
    gravity=GRAVITY,
)
MASS = MassParameters(
    density=float(MASS_CONFIG.get("density", 1.0)),
    thickness=float(MASS_CONFIG.get("thickness", 0.01)),
    drilling_alpha=1.0,
    cylinder_scale=80.0,
    plate_scale=20.0,
    consistent_shell_gravity=True,
)
MATERIAL = MaterialParameters(
    cylinder_young_modulus=float(MATERIAL_CONFIG.get("young_modulus", 2.0e5)),
    plate_young_modulus=float(MATERIAL_CONFIG.get("young_modulus", 2.0e5)),
    poisson_ratio=float(MATERIAL_CONFIG.get("poisson_ratio", 0.3)),
    thickness=float(MASS_CONFIG.get("thickness", 0.01)),
    shear_correction=float(MATERIAL_CONFIG.get("shear_correction", 5.0 / 6.0)),
    drilling_correction=float(MATERIAL_CONFIG.get("drilling_correction", 0.7)),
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


def _command_from_pair(positive, negative, command, weight_mass=0.0):
    """Use displacement control or a hanging-weight force for one cable pair."""
    scale = float(CABLE_CONFIG.get("displacement_scale", 1.0))
    value = max(-CABLE_MAX_DISPLACEMENT, min(CABLE_MAX_DISPLACEMENT, scale * command))
    if weight_mass > 0.0:
        gravity_norm = math.sqrt(sum(component * component for component in GRAVITY))
        tension = float(weight_mass) * gravity_norm
        positive.findData("valueType").value = "force"
        negative.findData("valueType").value = "force"
        positive.findData("value").value = [tension if command >= 0.0 else 0.0]
        negative.findData("value").value = [tension if command < 0.0 else 0.0]
        return
    positive.findData("valueType").value = "displacement"
    negative.findData("valueType").value = "displacement"
    positive.findData("value").value = [max(0.0, value)]
    negative.findData("value").value = [max(0.0, -value)]


def _add_cable(frame_node, frames_mo, base_mo, rod_index, name, offset_z):
    frames = GEOMETRY.rod_frame_positions(rod_index)
    indices = list(range(N_SECTIONS + 1))
    points = [[pose[0], pose[1], pose[2] + offset_z] for pose in frames]
    cable_node = frame_node.addChild(name)
    cable_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="cable_points",
        position=points,
        showObject=True,
        showObjectScale=0.004,
        showColor=[0.85, 0.12, 0.08, 1.0] if offset_z > 0 else [0.08, 0.25, 0.9, 1.0],
    )
    cable_node.addObject(
        "RigidMapping",
        input=frames_mo.getLinkPath(),
        rigidIndexPerPoint=indices,
        globalToLocalCoords=True,
        mapForces=True,
    )
    weight_node = cable_node.addChild("hanging_weight_visual")
    weight_mo = weight_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="weight_visual_point",
        position=[[0.0, 0.0, -0.04]],
        showObject=True,
        drawMode=1,
        showObjectScale=0.014,
        showColor=[0.25, 0.25, 0.25, 1.0],
    )
    weight_node.addObject(
        "RigidMapping",
        input=base_mo.getLinkPath(),
        output=weight_mo.getLinkPath(),
        globalToLocalCoords=True,
    )
    weight_visual = weight_node.addChild("visual")
    weight_visual.addObject(
        "VisualPointCloud",
        template="Vec3d",
        name="weight_visual",
        position=weight_mo.position.getLinkPath(),
        drawMode="Sphere",
        sphereRadius=[0.014],
        color=[0.20, 0.20, 0.20, 1.0],
    )
    constraint = cable_node.addObject(
        "CableConstraint",
        template="Vec3d",
        name="cable_constraint",
        indices=indices,
        pullPoint=[frames[0][0], frames[0][1], frames[0][2] + offset_z],
        maxPositiveDisp=CABLE_MAX_DISPLACEMENT,
        maxNegativeDisp=CABLE_MAX_DISPLACEMENT,
        maxDispVariation=0.005,
        maxForce=1.0e6,
        minForce=0.0,
        valueType="displacement",
        value=[0.0],
    )
    return constraint


def _add_marker(frame_node, frames_mo, name, rod_index, section, color):
    pose = GEOMETRY.rod_frame_positions(rod_index)[section]
    marker = frame_node.addChild(f"marker_{name}")
    marker_mo = marker.addObject(
        "MechanicalObject",
        template="Vec3d",
        name=f"marker_{name}_mo",
        position=[[pose[0], pose[1], pose[2]]],
        showObject=True,
        drawMode=1,
        showObjectScale=0.012,
        showColor=color,
        showIndices=False,
        tags="NoPicking",
    )
    marker_visual = marker.addChild("visual")
    marker_visual.addObject(
        "VisualPointCloud",
        template="Vec3d",
        name=f"marker_{name}_visual",
        position=marker_mo.position.getLinkPath(),
        drawMode="Sphere",
        sphereRadius=[0.012],
        color=color,
    )
    marker.addObject(
        "RigidMapping",
        input=frames_mo.getLinkPath(),
        output=marker_mo.getLinkPath(),
        rigidIndexPerPoint=[section],
        globalToLocalCoords=True,
        mapForces=False,
    )
    return marker_mo


def _data_vector(value):
    """Normalize SOFA single-point data returned as [xyz] or [[xyz]]."""
    raw = value.value
    if len(raw) > 0 and hasattr(raw[0], "__iter__"):
        return list(raw[0])
    return list(raw)


def _data_scalar(value):
    """Normalize scalar SOFA data returned as a scalar or one-element list."""
    raw = value.value
    if hasattr(raw, "__iter__") and not isinstance(raw, (str, bytes)):
        return float(raw[0])
    return float(raw)


class IdentificationController(Sofa.Core.Controller):
    """Manual controls and optional repeatable dynamic identification protocol."""

    TRIALS = (
        ("baseline", 0.0, 0.0, 0.0, 0.0),
        ("single_left", 0.025, 0.0, 0.0, 0.0),
        ("single_right", 0.0, 0.025, 0.0, 0.0),
        ("bilateral_same", 0.025, 0.025, 0.0, 0.0),
        ("bilateral_opposite", 0.025, -0.025, 0.0, 0.0),
        ("weight_left", 0.0, 0.0, 0.02, 0.0),
        ("weight_right", 0.0, 0.0, 0.0, 0.02),
        ("weight_both", 0.0, 0.0, 0.02, 0.02),
    )

    def __init__(self, cables, markers):
        super().__init__()
        self.name = "SingleGripperIdentificationController"
        self.cables = cables
        self.markers = markers
        self.left_command = 0.0
        self.right_command = 0.0
        self.left_mass = float(WEIGHT_CONFIG.get("left_mass", 0.0))
        self.right_mass = float(WEIGHT_CONFIG.get("right_mass", 0.0))
        self.auto = bool(CONFIG.get("auto_protocol", False))
        self.auto_started = self.auto
        self.trial_index = 0
        self.phase = "ramp" if self.auto else "idle"
        self.phase_step = 0
        self.record_rows = []
        self.trial_rows = {}
        self._set_commands()

    def _set_commands(self):
        _command_from_pair(
            self.cables["left_positive"], self.cables["left_negative"],
            self.left_command, self.left_mass,
        )
        _command_from_pair(
            self.cables["right_positive"], self.cables["right_negative"],
            self.right_command, self.right_mass,
        )

    def _set_target(self, left, right, left_mass, right_mass):
        self.left_command = float(left)
        self.right_command = float(right)
        self.left_mass = float(left_mass)
        self.right_mass = float(right_mass)
        self._set_commands()

    def _marker_row(self, trial, phase):
        row = {
            "time": float(self.getContext().time.value),
            "trial": trial,
            "phase": phase,
            "left_command": self.left_command,
            "right_command": self.right_command,
            "left_weight_kg": self.left_mass,
            "right_weight_kg": self.right_mass,
        }
        for name, marker in self.markers.items():
            point = _data_vector(marker.position)
            row.update({f"{name}_{axis}": float(point[i]) for i, axis in enumerate(("x", "y", "z"))})
        for name, cable in self.cables.items():
            force_data = cable.findData("force")
            row[f"{name}_command"] = _data_scalar(cable.findData("value"))
            row[f"{name}_force"] = None if force_data is None else _data_scalar(force_data)
        return row

    def _record(self, trial, phase):
        self.record_rows.append(self._marker_row(trial, phase))

    def _apply_trial_phase(self):
        name, left, right, left_mass, right_mass = self.TRIALS[self.trial_index]
        if self.phase == "ramp":
            alpha = min(1.0, self.phase_step / 100.0)
            self._set_target(alpha * left, alpha * right, alpha * left_mass, alpha * right_mass)
        elif self.phase in ("settle", "record"):
            self._set_target(left, right, left_mass, right_mass)
        elif self.phase == "release":
            alpha = max(0.0, 1.0 - self.phase_step / 100.0)
            self._set_target(alpha * left, alpha * right, alpha * left_mass, alpha * right_mass)
        else:
            self._set_target(0.0, 0.0, 0.0, 0.0)
        if self.phase == "record":
            self._record(name, self.phase)

    def _advance_protocol(self):
        if not self.auto_started or self.trial_index >= len(self.TRIALS):
            return
        self._apply_trial_phase()
        self.phase_step += 1
        limits = {"ramp": 100, "settle": 300, "record": 100, "release": 100, "reset": 300}
        if self.phase_step < limits[self.phase]:
            return
        self.phase_step = 0
        order = ("ramp", "settle", "record", "release", "reset")
        next_index = order.index(self.phase) + 1
        if next_index < len(order):
            self.phase = order[next_index]
            return
        trial_name = self.TRIALS[self.trial_index][0]
        self.trial_rows[trial_name] = [row for row in self.record_rows if row["trial"] == trial_name]
        self.trial_index += 1
        self.phase = "ramp" if self.trial_index < len(self.TRIALS) else "done"

    def _write_outputs(self):
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        tag = str(CONFIG.get("output_name", "manual_trial"))
        csv_path = OUTPUT_DIR / f"{tag}_timeseries.csv"
        json_path = OUTPUT_DIR / f"{tag}_summary.json"
        if self.record_rows:
            with csv_path.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=self.record_rows[0].keys())
                writer.writeheader()
                writer.writerows(self.record_rows)
        trial_means = {}
        for name, rows in self.trial_rows.items():
            if not rows:
                continue
            trial_means[name] = {
                marker: {
                    axis: sum(row[f"{marker}_{axis}"] for row in rows) / len(rows)
                    for axis in ("x", "y", "z")
                }
                for marker in self.markers
            }
        summary = {
            "geometry": {"rods": N_RODS, "sections": N_SECTIONS, "length": LENGTH, "width": WIDTH},
            "parameters": CONFIG,
            "marker_names": list(self.markers),
            "cable_names": list(self.cables),
            "completed_trials": list(self.trial_rows),
            "trial_record_counts": {name: len(rows) for name, rows in self.trial_rows.items()},
            "trial_marker_means": trial_means,
            "timeseries_csv": str(csv_path),
        }
        json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    def onKeypressedEvent(self, event):
        key = event["key"].lower()
        if key == "p":
            self.auto_started = True
            self.trial_index = 0
            self.phase = "ramp"
            self.phase_step = 0
            print("[Identification] automatic protocol started")
        elif key == "r":
            self.auto_started = False
            self.phase = "idle"
            self._set_target(0.0, 0.0, 0.0, 0.0)
        elif key == "q":
            self.left_command = min(CABLE_MAX_DISPLACEMENT, self.left_command + CABLE_STEP)
        elif key == "a":
            self.left_command = max(-CABLE_MAX_DISPLACEMENT, self.left_command - CABLE_STEP)
        elif key == "u":
            self.right_command = min(CABLE_MAX_DISPLACEMENT, self.right_command + CABLE_STEP)
        elif key == "j":
            self.right_command = max(-CABLE_MAX_DISPLACEMENT, self.right_command - CABLE_STEP)
        elif key == "1":
            self.left_mass += 0.005
        elif key == "2":
            self.right_mass += 0.005
        elif key == "0":
            self.left_mass = 0.0
            self.right_mass = 0.0
        else:
            return
        self._set_commands()
        print(
            f"[Identification] left={self.left_command:.5f} m, "
            f"right={self.right_command:.5f} m, "
            f"cable_weights=({self.left_mass:.4f}, {self.right_mass:.4f}) kg"
        )

    def onAnimateBeginEvent(self, _event):
        self._advance_protocol()

    def onAnimateEndEvent(self, _event):
        self._write_outputs()


def createScene(root):
    add_required_plugins(root)
    root.addObject("RequiredPlugin", name="plugin_SoftRobots", pluginName="SoftRobots")
    root.gravity = DYNAMICS.gravity
    root.dt = DYNAMICS.time_step
    root.addObject("BackgroundSetting", color="1 1 1 0")
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1.0e-6, maxIterations=500)
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels hideMechanicalMappings")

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

    shell = solver.addChild("single_gripper_shell")
    rod_states = []
    frame_states = []
    base_states = []
    cables = {}
    markers = {}

    for rod in range(N_RODS):
        rod_node = shell.addChild(f"rod_{rod}")
        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[GEOMETRY.rod_frame_positions(rod)[0]],
            showObject=False,
            tags="NoPicking",
        )
        base_states.append(base_mo.getLinkPath())

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=GEOMETRY.rod_frame_positions(rod),
            showObject=False,
            showIndices=False,
        )
        frame_states.append(frames_mo.getLinkPath())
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

        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=GEOMETRY.shell_q_rest_positions()[:N_SECTIONS],
            tags="NoPicking",
        )
        rod_states.append(rod_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
            curv_abs_input=GEOMETRY.curv_abs(),
            curv_abs_output=GEOMETRY.curv_abs(),
            radius=GEOMETRY.rod_radius,
        )

        if rod == 0:
            cables["left_positive"] = _add_cable(frame_node, frames_mo, base_mo, rod, "cable_L_positive", CABLE_OFFSET)
            cables["left_negative"] = _add_cable(frame_node, frames_mo, base_mo, rod, "cable_L_negative", -CABLE_OFFSET)
        if rod == N_RODS - 1:
            cables["right_positive"] = _add_cable(frame_node, frames_mo, base_mo, rod, "cable_R_positive", CABLE_OFFSET)
            cables["right_negative"] = _add_cable(frame_node, frames_mo, base_mo, rod, "cable_R_negative", -CABLE_OFFSET)

        for name, (marker_rod, section, color) in MARKER_SPECS.items():
            if marker_rod == rod:
                markers[name] = _add_marker(frame_node, frames_mo, name, rod, section, color)

    shell_q = shell.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=GEOMETRY.shell_q_rest_positions(),
        tags="NoPicking",
    )
    shell_q.addObject("StrainAssemblyMapping", input=" ".join(rod_states), output=shell_q_mo.getLinkPath())
    common_forcefield = dict(
        template="Vec6d",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=SHELL_RADIUS,
        geometryMode="plate",
        width=WIDTH,
        basePositions=GEOMETRY.base_positions,
        closed=False,
        youngModulus=MATERIAL.plate_young_modulus,
        poissonRatio=MATERIAL.poisson_ratio,
        shellThickness=MATERIAL.thickness,
        shearCorrection=MATERIAL.shear_correction,
        drillingCorrection=MATERIAL.drilling_correction,
        baseFrameStates=" ".join(base_states),
    )
    shell_q.addObject("ShellHookeLawForceField", name="shell_forcefield", **common_forcefield)
    shell_q.addObject(
        "CosseratMass",
        name="shell_mass",
        density=MASS.density,
        shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha,
        massScale=MASS.plate_scale,
        enableConsistentGravity=True,
        **{key: value for key, value in common_forcefield.items() if key not in ("youngModulus", "poissonRatio", "shellThickness", "shearCorrection", "drillingCorrection")},
    )

    surface = shell.addChild("surface")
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
        "ShellFrameMapping",
        name="surface_frame_mapping",
        template="Rigid3d,Vec3d",
        input=" ".join(frame_states),
        output=surface_mo.getLinkPath(),
        samplesPerStrip=GEOMETRY.samples_per_strip,
        samplesPerSection=GEOMETRY.samples_per_section,
        closed=False,
    )
    visual = surface.addChild("visual")
    visual.addObject("OglModel", template="Vec3d", name="Visual", quads="@../surface_topology.quads", color=[0.18, 0.48, 0.88, 0.78])
    visual.addObject("IdentityMapping", input=surface_mo.getLinkPath(), output="@Visual")

    controller = root.addObject(IdentificationController(cables, markers))
    print("Single gripper identification scene: one shell, four cables, seven markers")
    print("Markers: M0 base, M1/M2 left mid/tip, M3/M4 center mid/tip, M5/M6 right mid/tip")
    for name, (rod, section, _color) in MARKER_SPECS.items():
        pose = GEOMETRY.rod_frame_positions(rod)[section]
        print(f"  {name}: rod={rod}, section={section}, reference_xyz=({pose[0]:.6f}, {pose[1]:.6f}, {pose[2]:.6f})")
    print("Manual: Q/A left differential, U/J right differential, 1/2 add 5 g cable weight, 0 clear, P auto protocol, R reset")
    return root
