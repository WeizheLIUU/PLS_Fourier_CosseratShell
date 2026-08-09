"""Force-driven, two-cable fish-tail identification scene.

The mechanical shell, cable paths, and guide discs are reused from
``Example_fish_tail_cosserat_shell.py``.  Its automatic sinusoidal controller
is disabled here.  Cable tension is generated from the configured hanging
mass, T = m g, and marker trajectories are exported in the model frame.
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import Sofa


HERE = Path(__file__).resolve().parent
SHELL_ROOT = HERE.parents[1]
EXAMPLE_DIR = SHELL_ROOT / "example"
sys.path.insert(0, str(EXAMPLE_DIR))

import Example_fish_tail_cosserat_shell as fish_tail


CONFIG_PATH = HERE / "active_config.json"
OUTPUT_DIR = HERE / "outputs"
STANDARD_GRAVITY = 9.80665

# Three fixed markers define the laboratory-to-model registration frame.
REFERENCE_MARKERS = {
    "R0_root_lower": (-0.020, -0.055, 0.000),
    "R1_root_upper": (-0.020, 0.055, 0.000),
    "R2_root_normal": (-0.020, 0.000, 0.030),
}

# Nine material markers resolve both lobes, the center notch, and transverse
# asymmetry.  Each tuple contains (rod index, frame index, RGBA color).
SHELL_MARKERS = {
    "M0_lower_mid": (0, 4, (0.10, 0.35, 0.95, 1.0)),
    "M1_lower_tip": (0, 8, (0.10, 0.35, 0.95, 1.0)),
    "M2_lower_inner_tip": (2, 8, (0.10, 0.65, 0.85, 1.0)),
    "M3_center_quarter": (4, 2, (0.95, 0.55, 0.05, 1.0)),
    "M4_center_mid": (4, 4, (0.95, 0.55, 0.05, 1.0)),
    "M5_center_tip": (4, 8, (0.95, 0.35, 0.05, 1.0)),
    "M6_upper_inner_tip": (6, 8, (0.10, 0.70, 0.35, 1.0)),
    "M7_upper_mid": (8, 4, (0.75, 0.10, 0.25, 1.0)),
    "M8_upper_tip": (8, 8, (0.75, 0.10, 0.25, 1.0)),
}


def _load_config():
    if not CONFIG_PATH.is_file():
        return {}
    return json.loads(CONFIG_PATH.read_text(encoding="utf-8"))


def _set_data(component, name, value):
    data = component.findData(name)
    if data is None:
        raise RuntimeError(f"{component.getName()} has no Data field '{name}'")
    data.value = value


def _vec3(data):
    value = data.value
    if len(value) and hasattr(value[0], "__iter__"):
        value = value[0]
    return [float(value[i]) for i in range(3)]


def _scalar(data, default=0.0):
    if data is None:
        return float(default)
    value = data.value
    if hasattr(value, "__iter__") and not isinstance(value, (str, bytes)):
        return float(value[0]) if len(value) else float(default)
    return float(value)


def _add_shell_marker(frame_node, frames_mo, name, rod, section, color):
    pose = fish_tail.GEOMETRY.rod_frame_positions(rod)[section]
    marker_node = frame_node.addChild(f"marker_{name}")
    marker_mo = marker_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="marker_mo",
        position=[[pose[0], pose[1], pose[2]]],
        showObject=True,
        showObjectScale=0.004,
        showColor=color,
        showIndices=False,
        tags="NoPicking",
    )
    marker_node.addObject(
        "RigidMapping",
        input=frames_mo.getLinkPath(),
        output=marker_mo.getLinkPath(),
        rigidIndexPerPoint=[section],
        globalToLocalCoords=True,
        mapForces=False,
    )
    visual = marker_node.addChild("visual")
    visual.addObject(
        "VisualPointCloud",
        template="Vec3d",
        name="marker_visual",
        position=marker_mo.position.getLinkPath(),
        drawMode="Sphere",
        sphereRadius=[0.004],
        color=color,
    )
    return marker_mo


def _add_reference_markers(root):
    node = root.addChild("registration_markers")
    positions = [list(position) for position in REFERENCE_MARKERS.values()]
    node.addObject(
        "VisualPointCloud",
        template="Vec3d",
        name="registration_marker_visual",
        position=positions,
        drawMode="Sphere",
        sphereRadius=[0.004] * len(positions),
        color=[0.15, 0.15, 0.15, 1.0],
    )


class FishTailIdentificationController(Sofa.Core.Controller):
    """Ramp cable forces and persist synchronized marker trajectories."""

    def __init__(self, cables, markers, config):
        super().__init__()
        self.name = "FishTailIdentificationController"
        self.cables = cables
        self.markers = markers
        self.config = config
        self.step = 0
        self.rows = []

        cable = config.get("cable", {})
        scale = float(cable.get("force_scale", 1.0))
        preload = max(0.0, float(cable.get("preload_N", 0.0)))
        self.target_left = preload + scale * max(0.0, float(cable.get("left_mass_kg", 0.0))) * STANDARD_GRAVITY
        self.target_right = preload + scale * max(0.0, float(cable.get("right_mass_kg", 0.0))) * STANDARD_GRAVITY
        self.ramp_steps = max(1, int(cable.get("ramp_steps", 200)))
        self.record_stride = max(1, int(config.get("record_stride", 1)))
        self.save_stride = max(1, int(config.get("save_stride", 100)))
        self.settled_window = max(1, int(config.get("settled_window", 100)))
        for constraint in cables.values():
            _set_data(constraint, "valueType", "force")
            _set_data(constraint, "value", [0.0])

    def _ramp(self):
        u = min(1.0, self.step / self.ramp_steps)
        return u * u * (3.0 - 2.0 * u)

    def _apply_load(self):
        alpha = self._ramp()
        _set_data(self.cables["left"], "value", [alpha * self.target_left])
        _set_data(self.cables["right"], "value", [alpha * self.target_right])

    def _record(self):
        row = {
            "step": self.step,
            "time_s": float(self.getContext().time.value),
            "left_tension_command_N": _scalar(self.cables["left"].findData("value")),
            "right_tension_command_N": _scalar(self.cables["right"].findData("value")),
            "left_tension_reaction_N": _scalar(self.cables["left"].findData("force")),
            "right_tension_reaction_N": _scalar(self.cables["right"].findData("force")),
        }
        for name, marker in self.markers.items():
            point = _vec3(marker.position)
            for axis, value in zip("xyz", point):
                row[f"{name}_{axis}_m"] = value
        self.rows.append(row)

    def _write(self):
        if not self.rows:
            return
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        tag = str(self.config.get("output_name", "fish_tail_trial"))
        csv_path = OUTPUT_DIR / f"{tag}_timeseries.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=self.rows[0].keys())
            writer.writeheader()
            writer.writerows(self.rows)

        settled = self.rows[-self.settled_window:]
        marker_means = {
            name: {
                axis: sum(row[f"{name}_{axis}_m"] for row in settled) / len(settled)
                for axis in "xyz"
            }
            for name in self.markers
        }
        summary = {
            "configuration": self.config,
            "geometry": {
                "rods": fish_tail.N_RODS,
                "sections_per_rod": fish_tail.N_SECTIONS,
                "span_m": fish_tail.TAIL_SPAN,
                "rod_lengths_m": fish_tail.GEOMETRY.rod_lengths(),
                "base_positions_m": fish_tail.GEOMETRY.base_positions,
            },
            "reference_markers_m": REFERENCE_MARKERS,
            "shell_marker_specs": {
                name: {"rod": spec[0], "frame": spec[1]}
                for name, spec in SHELL_MARKERS.items()
            },
            "samples": len(self.rows),
            "settled_samples": len(settled),
            "settled_marker_means_m": marker_means,
            "timeseries_csv": str(csv_path),
        }
        (OUTPUT_DIR / f"{tag}_summary.json").write_text(
            json.dumps(summary, indent=2), encoding="utf-8"
        )

    def onAnimateBeginEvent(self, _event):
        self.step += 1
        self._apply_load()

    def onAnimateEndEvent(self, _event):
        if self.step % self.record_stride == 0:
            self._record()
        if self.step % self.save_stride == 0:
            self._write()


def createScene(root):
    config = _load_config()
    fish_tail.ENABLE_AUTOMATIC_CABLE_OSCILLATION = False
    fish_tail.createScene(root)

    solver = root.getChild("solver")
    shell_q = solver.getChild("shell_q")
    forcefield = shell_q.getObject("fish_tail_shell_forcefield")
    mass = shell_q.getObject("fish_tail_shell_mass")
    integrator = solver.getObject("time_integrator")

    material = config.get("material", {})
    mass_config = config.get("mass", {})
    damping = config.get("damping", {})
    _set_data(forcefield, "youngModulus", float(material.get("young_modulus", fish_tail.YOUNG_MODULUS)))
    _set_data(forcefield, "poissonRatio", float(material.get("poisson_ratio", fish_tail.POISSON_RATIO)))
    _set_data(forcefield, "shearCorrection", float(material.get("shear_correction", fish_tail.SHEAR_CORRECTION)))
    _set_data(forcefield, "drillingCorrection", float(material.get("drilling_correction", fish_tail.DRILLING_CORRECTION)))
    _set_data(mass, "density", float(mass_config.get("density", fish_tail.DENSITY)))
    _set_data(integrator, "rayleighMass", float(damping.get("rayleigh_mass", fish_tail.RAYLEIGH_MASS)))
    _set_data(integrator, "rayleighStiffness", float(damping.get("rayleigh_stiffness", fish_tail.RAYLEIGH_STIFFNESS)))

    center_frames = solver.getChild(f"rod_{fish_tail.CENTER_ROD}").getChild("frames")
    cables = {
        "left": center_frames.getChild("center_left_cable").getObject("cable_constraint"),
        "right": center_frames.getChild("center_right_cable").getObject("cable_constraint"),
    }

    markers = {}
    for name, (rod, section, color) in SHELL_MARKERS.items():
        frame_node = solver.getChild(f"rod_{rod}").getChild("frames")
        frames_mo = frame_node.getObject("FramesMO")
        markers[name] = _add_shell_marker(frame_node, frames_mo, name, rod, section, color)
    _add_reference_markers(root)
    root.addObject(FishTailIdentificationController(cables, markers, config))

    print("Fish-tail identification: two force-driven antagonistic cables")
    print("Straight root line: x=z=0, y in [-0.09, 0.09] m")
    for rod in range(fish_tail.N_RODS):
        frames = fish_tail.GEOMETRY.rod_frame_positions(rod)
        print(f"  rod {rod}: base={frames[0][:3]}, tip={frames[-1][:3]}")
    print("Configured marker positions:")
    for name, (rod, section, _color) in SHELL_MARKERS.items():
        point = fish_tail.GEOMETRY.rod_frame_positions(rod)[section][:3]
        print(f"  {name}: rod={rod}, frame={section}, xyz={point}")
    return root
