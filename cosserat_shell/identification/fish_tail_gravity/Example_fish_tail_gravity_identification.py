"""Cable-free fish-tail gravity scene for E/rho identification."""

from __future__ import annotations

import json
import sys
from collections import deque
from dataclasses import replace
from pathlib import Path

import Sofa


HERE = Path(__file__).resolve().parent
SHELL_ROOT = HERE.parents[1]
EXAMPLE_DIR = SHELL_ROOT / "example"
sys.path.insert(0, str(EXAMPLE_DIR))

import Example_fish_tail_cosserat_shell as fish_tail


CONFIG_PATH = HERE / "active_config.json"
TARGET_PATH = HERE / "measured_targets.json"
OUTPUT_DIR = HERE / "outputs"
OUTER_RODS = (0, fish_tail.N_RODS - 1)


def _load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _point_from_rigid_state(frames_mo, frame_index):
    pose = frames_mo.position.value[frame_index]
    return [float(pose[axis]) for axis in range(3)]


def _velocity_norm(frames_mo, frame_index):
    velocity = frames_mo.velocity.value[frame_index]
    return sum(float(value) ** 2 for value in velocity) ** 0.5


def _relative_point(frames_by_rod, specification):
    frame = _point_from_rigid_state(
        frames_by_rod[int(specification["rod"])], int(specification["frame"])
    )
    base = _point_from_rigid_state(
        frames_by_rod[int(specification["base_rod"])], 0
    )
    return [frame[axis] - base[axis] for axis in range(3)]


def _add_mapped_marker(frame_node, frames_mo, name, rod, frame_index, color):
    pose = fish_tail.GEOMETRY.rod_frame_positions(rod)[frame_index]
    marker_node = frame_node.addChild(f"identification_marker_{name}")
    marker_mo = marker_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="marker_mo",
        position=[[pose[0], pose[1], pose[2]]],
        showObject=True,
        showObjectScale=0.003,
        showColor=color,
        tags="NoPicking",
    )
    marker_node.addObject(
        "RigidMapping",
        input=frames_mo.getLinkPath(),
        output=marker_mo.getLinkPath(),
        rigidIndexPerPoint=[frame_index],
        globalToLocalCoords=True,
        mapForces=False,
    )


class GravityIdentificationRecorder(Sofa.Core.Controller):
    def __init__(self, frames_by_rod, target_data, config):
        super().__init__()
        self.name = "GravityIdentificationRecorder"
        self.frames_by_rod = frames_by_rod
        self.targets = target_data["relative_targets"]
        self.config = config
        self.step = 0
        self.record_stride = max(1, int(config.get("record_stride", 5)))
        self.save_stride = max(1, int(config.get("save_stride", 25)))
        self.history = deque(maxlen=max(1, int(config.get("settled_window", 40))))

    def _sample(self):
        positions = {
            name: _relative_point(self.frames_by_rod, specification)
            for name, specification in self.targets.items()
        }
        errors = {
            name: [
                positions[name][axis] - specification["displacement"][axis]
                for axis in range(3)
            ]
            for name, specification in self.targets.items()
        }
        velocity_norm = max(
            _velocity_norm(self.frames_by_rod[int(specification["rod"])], int(specification["frame"]))
            for specification in self.targets.values()
        )
        rod_profiles = {
            str(rod): [
                [
                    _point_from_rigid_state(frames, frame)[axis]
                    - _point_from_rigid_state(frames, 0)[axis]
                    for axis in range(3)
                ]
                for frame in range(fish_tail.N_SECTIONS + 1)
            ]
            for rod, frames in self.frames_by_rod.items()
            if rod in (0, fish_tail.CENTER_ROD, fish_tail.N_RODS - 1)
        }
        return positions, errors, velocity_norm, rod_profiles

    def _write(self):
        if not self.history:
            return
        names = tuple(self.targets)
        count = len(self.history)
        mean_positions = {
            name: [
                sum(sample[0][name][axis] for sample in self.history) / count
                for axis in range(3)
            ]
            for name in names
        }
        errors = {
            name: [
                mean_positions[name][axis] - self.targets[name]["displacement"][axis]
                for axis in range(3)
            ]
            for name in names
        }
        mean_profiles = {
            rod: [
                [
                    sum(sample[3][rod][frame][axis] for sample in self.history) / count
                    for axis in range(3)
                ]
                for frame in range(fish_tail.N_SECTIONS + 1)
            ]
            for rod in self.history[0][3]
        }
        squared_error = sum(
            value * value for vector in errors.values() for value in vector
        )
        window_position_span_mm = max(
            1000.0
            * max(
                max(sample[0][name][axis] for sample in self.history)
                - min(sample[0][name][axis] for sample in self.history)
                for axis in range(3)
            )
            for name in names
        )
        point_count = 3 * len(errors)
        summary = {
            "step": self.step,
            "time_s": float(self.getContext().time.value),
            "configuration": self.config,
            "cable_components": 0,
            "marker_targets_m": {
                name: specification["displacement"]
                for name, specification in self.targets.items()
            },
            "settled_relative_positions_m": mean_positions,
            "settled_rod_profiles_m": mean_profiles,
            "error_vectors_m": errors,
            "rmse_mm": 1000.0 * (squared_error / point_count) ** 0.5,
            "maximum_sampled_velocity": max(sample[2] for sample in self.history),
            "window_position_span_mm": window_position_span_mm,
            "averaged_samples": count,
        }
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        output_name = str(self.config.get("output_name", "gravity_candidate"))
        (OUTPUT_DIR / f"{output_name}_summary.json").write_text(
            json.dumps(summary, indent=2), encoding="utf-8"
        )

    def onAnimateEndEvent(self, _event):
        self.step += 1
        if self.step % self.record_stride == 0:
            self.history.append(self._sample())
        if self.step % self.save_stride == 0:
            self._write()


def createScene(root):
    config = _load_json(CONFIG_PATH)
    targets = _load_json(TARGET_PATH)
    material = config["material"]
    mass = config["mass"]
    damping = config["damping"]

    fish_tail.CABLE_CONFIG = ()
    fish_tail.ENABLE_AUTOMATIC_CABLE_OSCILLATION = False
    fish_tail.configure_clamped_root_length(
        float(config["boundary"]["clamped_root_length_m"])
    )
    fish_tail.DYNAMICS = replace(
        fish_tail.DYNAMICS,
        gravity=tuple(float(value) for value in config["gravity_m_s2"]),
        rayleigh_mass=float(damping["rayleigh_mass"]),
        rayleigh_stiffness=float(damping["rayleigh_stiffness"]),
    )
    fish_tail.MATERIAL = replace(
        fish_tail.MATERIAL,
        cylinder_young_modulus=float(material["young_modulus"]),
        plate_young_modulus=float(material["young_modulus"]),
        poisson_ratio=float(material["poisson_ratio"]),
        shear_correction=float(material["shear_correction"]),
        drilling_correction=float(material["drilling_correction"]),
    )
    fish_tail.MASS = replace(fish_tail.MASS, density=float(mass["density"]))
    fish_tail.createScene(root)

    solver = root.getChild("solver")
    frames_by_rod = {}
    extension_mass = float(mass["guide_extensions_total_mass_kg"]) / len(OUTER_RODS)
    for rod in range(fish_tail.N_RODS):
        frame_node = solver.getChild(f"rod_{rod}").getChild("frames")
        frames_mo = frame_node.getObject("FramesMO")
        frames_by_rod[rod] = frames_mo
        if rod in OUTER_RODS:
            frame_node.addObject(
                "UniformMass",
                template="Rigid3d",
                name="physical_guide_extension_mass",
                totalMass=extension_mass,
            )
            fish_tail.add_fish_tail_cable_guide_disks(
                frame_node, frames_mo, fish_tail.GEOMETRY, rod
            )

    marker_colors = {
        "upper_disc_5": [0.05, 0.45, 0.95, 1.0],
        "upper_tip": [0.05, 0.20, 0.75, 1.0],
        "lower_disc_5": [0.95, 0.45, 0.05, 1.0],
        "lower_tip": [0.75, 0.15, 0.05, 1.0],
        "center_tip": [0.10, 0.65, 0.20, 1.0],
    }
    target_positions = []
    for name, specification in targets["relative_targets"].items():
        rod = int(specification["rod"])
        frame_node = solver.getChild(f"rod_{rod}").getChild("frames")
        _add_mapped_marker(
            frame_node,
            frames_by_rod[rod],
            name,
            rod,
            int(specification["frame"]),
            marker_colors[name],
        )
        base = fish_tail.GEOMETRY.rod_frame_positions(rod)[0]
        target_positions.append([
            base[axis] + specification["displacement"][axis]
            for axis in range(3)
        ])

    target_node = root.addChild("measured_gravity_targets")
    target_node.addObject(
        "VisualPointCloud",
        template="Vec3d",
        name="target_spheres",
        position=target_positions,
        drawMode="Sphere",
        sphereRadius=[0.004] * len(target_positions),
        color=[0.85, 0.05, 0.75, 0.85],
    )
    root.addObject(GravityIdentificationRecorder(frames_by_rod, targets, config))
    print("Gravity identification scene: no CableConstraint components were created.")
    print(
        f"E={material['young_modulus']:.6g} Pa, rho={mass['density']:.6g} kg/m^3, "
        f"fixed guide-extension mass={1.0e3 * mass['guide_extensions_total_mass_kg']:.3f} g"
    )
    return root
