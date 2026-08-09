"""Common SOFA scene for force-driven identification of fish-tail side cables.

The mechanics are deliberately inherited from the ordinary fish-tail example.
This module changes only the actuation protocol: four cables on rods 0 and 8
are commanded in force mode from their hanging masses.  It also maps visible
marker spheres to material frames, prints their world coordinates during the
run, and writes a time series for parameter identification.
"""

from __future__ import annotations

import csv
import json
import math
import sys
from copy import deepcopy
from pathlib import Path

import Sofa

from case_definitions import CABLE_NAMES, case_config
from marker_layout import REFERENCE_MARKERS, SHELL_MARKERS


HERE = Path(__file__).resolve().parent
SHELL_ROOT = HERE.parents[1]
EXAMPLE_DIR = SHELL_ROOT / "example"
sys.path.insert(0, str(EXAMPLE_DIR))

import Example_fish_tail_cosserat_shell as fish_tail


STANDARD_GRAVITY = 9.80665
ACTIVE_CONFIG_PATH = HERE / "active_config.json"
OUTPUT_DIR = HERE / "outputs"

DEFAULT_CONFIG = {
    "name": "manual_side_cable_trial",
    "output_name": "manual_side_cable_trial",
    "gravity_m_s2": [0.0, 0.0, -STANDARD_GRAVITY],
    "material": {
        "young_modulus": fish_tail.YOUNG_MODULUS,
        "poisson_ratio": fish_tail.POISSON_RATIO,
        "shear_correction": fish_tail.SHEAR_CORRECTION,
        "drilling_correction": fish_tail.DRILLING_CORRECTION,
    },
    "mass": {"density": fish_tail.DENSITY},
    "damping": {
        "rayleigh_mass": fish_tail.RAYLEIGH_MASS,
        "rayleigh_stiffness": fish_tail.RAYLEIGH_STIFFNESS,
    },
    "cable": {
        "masses_kg": {name: 0.0 for name in CABLE_NAMES},
        "force_scale": 1.0,
        "preload_N": 0.0,
        "ramp_steps": 200,
        "release_step": None,
    },
    "record_stride": 1,
    "save_stride": 100,
    "print_stride": 100,
    "settled_window": 100,
}


def _deep_update(target, source):
    for key, value in source.items():
        if isinstance(value, dict) and isinstance(target.get(key), dict):
            _deep_update(target[key], value)
        else:
            target[key] = value
    return target


def _load_active_config():
    config = deepcopy(DEFAULT_CONFIG)
    if ACTIVE_CONFIG_PATH.is_file():
        _deep_update(config, json.loads(ACTIVE_CONFIG_PATH.read_text(encoding="utf-8")))
    return config


def _set_data(component, name, value):
    data = component.findData(name)
    if data is None:
        raise RuntimeError(f"{component.getName()} has no Data field '{name}'")
    data.value = value


def _scalar(component, field, default=0.0):
    data = component.findData(field)
    if data is None:
        return float(default)
    value = data.value
    if hasattr(value, "__iter__") and not isinstance(value, (str, bytes)):
        return float(value[0]) if len(value) else float(default)
    return float(value)


def _point(marker):
    value = marker.position.value[0]
    return [float(value[index]) for index in range(3)]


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
    visual_node = marker_node.addChild("visual")
    visual_node.addObject(
        "VisualPointCloud",
        template="Vec3d",
        name="marker_sphere",
        position=marker_mo.position.getLinkPath(),
        drawMode="Sphere",
        sphereRadius=[0.004],
        color=color,
    )
    return marker_mo


def _add_reference_markers(root):
    node = root.addChild("registration_markers")
    node.addObject(
        "VisualPointCloud",
        template="Vec3d",
        name="reference_marker_spheres",
        position=[list(point) for point in REFERENCE_MARKERS.values()],
        drawMode="Sphere",
        sphereRadius=[0.004] * len(REFERENCE_MARKERS),
        color=[0.08, 0.08, 0.08, 1.0],
    )


class SideCableIdentificationController(Sofa.Core.Controller):
    """Apply force-controlled hanging-mass loads and export marker data."""

    def __init__(self, cables, markers, config):
        super().__init__()
        self.name = "SideCableIdentificationController"
        self.cables = cables
        self.markers = markers
        self.config = config
        self.step = 0
        self.rows = []

        cable_config = config["cable"]
        masses = cable_config["masses_kg"]
        force_scale = max(0.0, float(cable_config["force_scale"]))
        preload = max(0.0, float(cable_config["preload_N"]))
        self.targets_N = {
            name: preload + force_scale * max(0.0, float(masses.get(name, 0.0))) * STANDARD_GRAVITY
            for name in CABLE_NAMES
        }
        self.ramp_steps = max(1, int(cable_config["ramp_steps"]))
        self.release_step = cable_config.get("release_step")
        self.record_stride = max(1, int(config["record_stride"]))
        self.save_stride = max(1, int(config["save_stride"]))
        self.print_stride = max(1, int(config["print_stride"]))
        self.settled_window = max(1, int(config["settled_window"]))
        for constraint in cables.values():
            _set_data(constraint, "valueType", "force")
            _set_data(constraint, "value", [0.0])

    def _load_factor(self):
        if self.release_step is not None and self.step >= int(self.release_step):
            return 0.0
        u = min(1.0, self.step / self.ramp_steps)
        return u * u * (3.0 - 2.0 * u)

    def _apply_loads(self):
        factor = self._load_factor()
        for name, constraint in self.cables.items():
            _set_data(constraint, "value", [factor * self.targets_N[name]])

    def _make_row(self):
        row = {
            "step": self.step,
            "time_s": float(self.getContext().time.value),
            "load_factor": self._load_factor(),
        }
        for name, constraint in self.cables.items():
            row[f"{name}_tension_command_N"] = _scalar(constraint, "value")
            row[f"{name}_tension_reaction_N"] = _scalar(constraint, "force")
        for name, marker in self.markers.items():
            for axis, value in zip("xyz", _point(marker)):
                row[f"{name}_{axis}_m"] = value
        return row

    def _print_row(self, row):
        tensions = ", ".join(
            f"{name}={row[f'{name}_tension_command_N']:.4f} N"
            for name in CABLE_NAMES
        )
        positions = "; ".join(
            f"{name}=({row[f'{name}_x_m']:.4f}, {row[f'{name}_y_m']:.4f}, {row[f'{name}_z_m']:.4f})"
            for name in self.markers
        )
        print(f"[side-cable ID] step={self.step} t={row['time_s']:.3f} s | {tensions} | {positions}")

    def _write_outputs(self):
        if not self.rows:
            return
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        tag = str(self.config["output_name"])
        csv_path = OUTPUT_DIR / f"{tag}_timeseries.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=self.rows[0].keys())
            writer.writeheader()
            writer.writerows(self.rows)

        window = self.rows[-self.settled_window:]
        marker_means = {
            name: {
                axis: sum(row[f"{name}_{axis}_m"] for row in window) / len(window)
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
            },
            "reference_markers_m": REFERENCE_MARKERS,
            "shell_marker_specs": {
                name: {"rod": spec[0], "frame": spec[1]}
                for name, spec in SHELL_MARKERS.items()
            },
            "samples": len(self.rows),
            "settled_samples": len(window),
            "settled_marker_means_m": marker_means,
            "timeseries_csv": str(csv_path),
        }
        (OUTPUT_DIR / f"{tag}_summary.json").write_text(
            json.dumps(summary, indent=2), encoding="utf-8"
        )

    def onAnimateBeginEvent(self, _event):
        self.step += 1
        self._apply_loads()

    def onAnimateEndEvent(self, _event):
        if self.step % self.record_stride:
            return
        row = self._make_row()
        self.rows.append(row)
        if self.step % self.print_stride == 0:
            self._print_row(row)
        if self.step % self.save_stride == 0:
            self._write_outputs()


def _configure_base_scene(config):
    fish_tail.ENABLE_AUTOMATIC_CABLE_OSCILLATION = False
    fish_tail.CABLE_SIGNED_DIFFERENTIAL = False
    fish_tail.CABLE_CONFIG = (
        (0, "left_side_cable_minus_z", -1.0, 1.0, 0.0),
        (0, "left_side_cable_plus_z", 1.0, 1.0, 0.0),
        (fish_tail.N_RODS - 1, "right_side_cable_minus_z", -1.0, 1.0, 0.0),
        (fish_tail.N_RODS - 1, "right_side_cable_plus_z", 1.0, 1.0, 0.0),
    )


def _find_side_cables(root):
    solver = root.getChild("solver")
    locations = {
        "left_side_cable_minus_z": (0, "left_side_cable_minus_z"),
        "left_side_cable_plus_z": (0, "left_side_cable_plus_z"),
        "right_side_cable_minus_z": (fish_tail.N_RODS - 1, "right_side_cable_minus_z"),
        "right_side_cable_plus_z": (fish_tail.N_RODS - 1, "right_side_cable_plus_z"),
    }
    return {
        name: solver.getChild(f"rod_{rod}").getChild("frames").getChild(node).getObject("cable_constraint")
        for name, (rod, node) in locations.items()
    }


def _apply_model_parameters(root, config):
    solver = root.getChild("solver")
    shell_q = solver.getChild("shell_q")
    forcefield = shell_q.getObject("fish_tail_shell_forcefield")
    mass = shell_q.getObject("fish_tail_shell_mass")
    integrator = solver.getObject("time_integrator")
    material = config["material"]
    _set_data(forcefield, "youngModulus", float(material["young_modulus"]))
    _set_data(forcefield, "poissonRatio", float(material["poisson_ratio"]))
    _set_data(forcefield, "shearCorrection", float(material["shear_correction"]))
    _set_data(forcefield, "drillingCorrection", float(material["drilling_correction"]))
    _set_data(mass, "density", float(config["mass"]["density"]))
    _set_data(integrator, "rayleighMass", float(config["damping"]["rayleigh_mass"]))
    _set_data(integrator, "rayleighStiffness", float(config["damping"]["rayleigh_stiffness"]))


def create_side_cable_scene(root, config):
    """Build one force-driven, marker-instrumented identification scene."""
    _configure_base_scene(config)
    fish_tail.createScene(root)
    root.gravity = tuple(float(value) for value in config["gravity_m_s2"])
    _apply_model_parameters(root, config)

    solver = root.getChild("solver")
    markers = {}
    for name, (rod, section, color) in SHELL_MARKERS.items():
        frame_node = solver.getChild(f"rod_{rod}").getChild("frames")
        markers[name] = _add_shell_marker(
            frame_node, frame_node.getObject("FramesMO"), name, rod, section, color
        )
    _add_reference_markers(root)
    root.addObject(SideCableIdentificationController(_find_side_cables(root), markers, config))

    print(f"Fish-tail side-cable identification case: {config['name']}")
    print("Visible material markers:")
    for name, (rod, section, _color) in SHELL_MARKERS.items():
        print(f"  {name}: rod={rod}, frame={section}, initial={fish_tail.GEOMETRY.rod_frame_positions(rod)[section][:3]}")
    print("Fixed registration markers:")
    for name, point in REFERENCE_MARKERS.items():
        print(f"  {name}: {point}")
    return root


def create_case_scene(root, name):
    config = _deep_update(deepcopy(DEFAULT_CONFIG), case_config(name))
    config["cable"]["masses_kg"] = config.pop("cable_masses_kg")
    if "release_step" in config:
        config["cable"]["release_step"] = config.pop("release_step")
    config["output_name"] = name
    return create_side_cable_scene(root, config)


def createScene(root):
    """Run a manually edited active_config.json without changing a wrapper."""
    return create_side_cable_scene(root, _load_active_config())
