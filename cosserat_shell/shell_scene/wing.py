"""Wing-shaped shell geometry helpers for the flapping plate example."""

import math

from dataclasses import dataclass


@dataclass(frozen=True)
class WingGeometryParameters:
    rods: int
    sections: int
    transverse_refinement: int
    radius: float
    rod_radius: float
    mode: str
    closed: bool
    width: float
    length: float
    layout_enabled: bool
    layout_preset: str
    root_y: float
    span: float
    root_chord: float
    tip_chord: float
    leading_edge_sweep: float
    dihedral: float
    taper_exponent: float
    span_distribution_exponent: float
    base_positions: tuple[float, ...] = ()
    rod_lengths: tuple[float, ...] = ()
    tip_positions: tuple[float, ...] = ()
    samples_per_strip: int = 2
    samples_per_section: int = 2


@dataclass(frozen=True)
class BaseFlapParameters:
    enabled: bool
    axis: str
    amplitude_deg: float
    frequency: float
    phase_deg: float
    differential_phase_deg: float
    interpolate_span: bool
    rods: object
    startup_time: float = 1.0


class WingShellGeometry:
    """Custom shell frame layout with per-rod chord length."""

    def __init__(self, parameters: WingGeometryParameters):
        self.parameters = parameters

    @property
    def n_rods(self):
        return max(1, int(self.parameters.rods) * max(1, int(self.parameters.transverse_refinement)))

    @property
    def sections(self):
        return self.parameters.sections

    @property
    def radius(self):
        return self.parameters.radius

    @property
    def rod_radius(self):
        return self.parameters.rod_radius

    @property
    def mode(self):
        mode = self.parameters.mode.lower()
        return "plate" if mode in ("plate", "flat", "plane") else mode

    @property
    def is_closed(self):
        return self.parameters.closed and self.mode != "plate"

    @property
    def width(self):
        return self.parameters.width

    @property
    def length(self):
        return self.parameters.length

    @property
    def base_positions(self):
        return self._base_positions()

    @property
    def samples_per_strip(self):
        return self.parameters.samples_per_strip

    @property
    def samples_per_section(self):
        return self.parameters.samples_per_section

    @property
    def strip_count(self):
        return self.n_rods if self.is_closed else max(0, self.n_rods - 1)

    def layout_params(self):
        presets = {
            "gull": (self.parameters.root_y, self.parameters.span, self.parameters.root_chord,
                     self.parameters.tip_chord, self.parameters.leading_edge_sweep, self.parameters.dihedral,
                     self.parameters.taper_exponent, self.parameters.span_distribution_exponent),
            "swift": (-0.11, 0.33, 0.90 * self.length, 0.22 * self.length, 0.085, 0.008, 1.25, 1.35),
            "fan": (-0.09, 0.24, 1.05 * self.length, 0.62 * self.length, 0.020, 0.018, 0.60, 0.95),
        }
        values = presets.get(self.parameters.layout_preset.lower(), presets["gull"])
        return {
            "root_y": values[0],
            "span": values[1],
            "root_chord": values[2],
            "tip_chord": values[3],
            "leading_edge_sweep": values[4],
            "dihedral": values[5],
            "taper_exponent": values[6],
            "span_distribution_exponent": values[7],
        }

    def wing_param(self, rod_index):
        if self.n_rods <= 1:
            return 0.0
        return (rod_index / (self.n_rods - 1)) ** self.layout_params()["span_distribution_exponent"]

    def generated_base_positions(self):
        params = self.layout_params()
        positions = []
        for rod in range(self.n_rods):
            t = self.wing_param(rod)
            positions.extend([
                params["leading_edge_sweep"] * t * t,
                params["root_y"] + params["span"] * t,
                params["dihedral"] * math.sin(0.5 * math.pi * t) ** 2,
            ])
        return positions

    def generated_rod_lengths(self):
        params = self.layout_params()
        lengths = []
        for rod in range(self.n_rods):
            t = self.wing_param(rod)
            chord = params["root_chord"] + (params["tip_chord"] - params["root_chord"]) * (t ** params["taper_exponent"])
            lengths.append(max(1.0e-6, chord))
        return lengths

    def rod_lengths(self):
        if len(self.parameters.tip_positions) >= 3 * self.n_rods:
            return [
                math.dist(self.rod_base_position(rod), self.rod_tip_position(rod))
                for rod in range(self.n_rods)
            ]
        if len(self.parameters.rod_lengths) == self.n_rods:
            return [float(value) if float(value) > 1.0e-12 else self.length for value in self.parameters.rod_lengths]
        if self.parameters.layout_enabled and self.mode == "custom":
            return self.generated_rod_lengths()
        return [float(self.length) for _ in range(self.n_rods)]

    def rod_length(self, rod_index):
        return self.rod_lengths()[int(rod_index)]

    def _base_positions(self):
        if len(self.parameters.base_positions) >= 3 * self.n_rods:
            return list(self.parameters.base_positions)
        if self.parameters.layout_enabled and self.mode == "custom":
            return self.generated_base_positions()
        return list(self.parameters.base_positions)

    def rod_base_position(self, rod_index):
        base_positions = self._base_positions()
        if len(base_positions) >= 3 * self.n_rods:
            offset = 3 * rod_index
            return base_positions[offset:offset + 3]
        if self.mode == "plate":
            ratio = 0.5 if self.n_rods <= 1 else rod_index / (self.n_rods - 1)
            return [0.0, (ratio - 0.5) * self.width, 0.0]
        angle = 2.0 * math.pi * rod_index / self.n_rods
        return [0.0, self.radius * math.cos(angle), self.radius * math.sin(angle)]

    def has_explicit_tip_positions(self):
        return len(self.parameters.tip_positions) >= 3 * self.n_rods

    def rod_tip_position(self, rod_index):
        if self.has_explicit_tip_positions():
            offset = 3 * rod_index
            return list(self.parameters.tip_positions[offset:offset + 3])
        base = self.rod_base_position(rod_index)
        return [base[0] + self.rod_length(rod_index), base[1], base[2]]

    def rod_direction(self, rod_index):
        base = self.rod_base_position(rod_index)
        tip = self.rod_tip_position(rod_index)
        length = max(1.0e-12, math.dist(base, tip))
        return [(tip[axis] - base[axis]) / length for axis in range(3)]

    def rod_frame_positions(self, rod_index, sections=None):
        count = self.sections if sections is None else sections
        base = self.rod_base_position(rod_index)
        tip = self.rod_tip_position(rod_index)
        orientation = self.rod_frame_orientation(rod_index)
        return [
            [
                *(base[axis] + (tip[axis] - base[axis]) * i / count for axis in range(3)),
                *orientation,
            ]
            for i in range(count + 1)
        ]

    def rod_frame_orientation(self, rod_index):
        if self.has_explicit_tip_positions():
            direction = self.rod_direction(rod_index)
            yaw = math.atan2(direction[1], direction[0])
            return [0.0, 0.0, math.sin(0.5 * yaw), math.cos(0.5 * yaw)]
        if self.mode == "plate" or self.n_rods < 2:
            return [0.0, 0.0, 0.0, 1.0]
        left = self.rod_base_position(rod_index)
        if rod_index + 1 < self.n_rods:
            right = self.rod_base_position(rod_index + 1)
        elif self.is_closed:
            right = self.rod_base_position(0)
        else:
            previous = self.rod_base_position(rod_index - 1)
            left, right = previous, left
        dy = right[1] - left[1]
        dz = right[2] - left[2]
        if math.hypot(dy, dz) <= 1.0e-12:
            return [0.0, 0.0, 0.0, 1.0]
        angle = math.atan2(dz, dy)
        return [math.sin(0.5 * angle), 0.0, 0.0, math.cos(0.5 * angle)]

    def base_rotation_matrices(self):
        """Row-major local-to-world base rotations for shell reconstruction."""
        matrices = []
        for rod in range(self.n_rods):
            if self.has_explicit_tip_positions():
                direction = self.rod_direction(rod)
                yaw = math.atan2(direction[1], direction[0])
                cosine = math.cos(yaw)
                sine = math.sin(yaw)
                matrices.extend((cosine, -sine, 0.0, sine, cosine, 0.0, 0.0, 0.0, 1.0))
                continue
            qx, qy, qz, qw = self.rod_frame_orientation(rod)
            matrices.extend((
                1.0 - 2.0 * (qy * qy + qz * qz), 2.0 * (qx * qy - qz * qw), 2.0 * (qx * qz + qy * qw),
                2.0 * (qx * qy + qz * qw), 1.0 - 2.0 * (qx * qx + qz * qz), 2.0 * (qy * qz - qx * qw),
                2.0 * (qx * qz - qy * qw), 2.0 * (qy * qz + qx * qw), 1.0 - 2.0 * (qx * qx + qy * qy),
            ))
        return matrices

    def curv_abs(self, rod_index=None):
        length = self.length if rod_index is None else self.rod_length(rod_index)
        return [length * i / self.sections for i in range(self.sections + 1)]

    def cross_section_measure(self):
        if self.mode == "cylinder":
            return 2.0 * math.pi * self.radius
        if self.mode == "plate":
            return self.width
        if self.n_rods < 2:
            return 0.0
        bases = [self.rod_base_position(i) for i in range(self.n_rods)]
        return sum(math.dist(bases[i], bases[(i + 1) % self.n_rods]) for i in range(self.strip_count))

    def frame_mass_per_rod(self, rod_index, mass, mass_scale):
        rod_area = self.rod_length(rod_index) * self.cross_section_measure() / max(1, self.n_rods)
        return mass.density * mass.thickness * mass_scale * rod_area

    def shell_q_rest_positions(self):
        return [[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(self.n_rods * self.sections)]

    def surface_positions(self):
        points = []
        axial_count = self.sections * self.samples_per_section + 1
        for strip in range(self.strip_count):
            left = self.rod_frame_positions(strip)
            right_index = (strip + 1) % self.n_rods if self.is_closed else strip + 1
            right = self.rod_frame_positions(right_index)
            for axial_sample in range(axial_count):
                section = min(axial_sample // self.samples_per_section, self.sections - 1)
                alpha = 1.0 if axial_sample == axial_count - 1 else (axial_sample % self.samples_per_section) / self.samples_per_section
                for transverse in range(self.samples_per_strip + 1):
                    lam = transverse / self.samples_per_strip
                    p0 = [(1.0 - alpha) * left[section][axis] + alpha * left[section + 1][axis] for axis in range(3)]
                    p1 = [(1.0 - alpha) * right[section][axis] + alpha * right[section + 1][axis] for axis in range(3)]
                    points.append([(1.0 - lam) * p0[axis] + lam * p1[axis] for axis in range(3)])
        return points

    def surface_quads(self):
        quads = []
        cross_count = self.samples_per_strip + 1
        axial_count = self.sections * self.samples_per_section + 1
        strip_block = axial_count * cross_count
        for strip in range(self.strip_count):
            base = strip * strip_block
            for axial in range(axial_count - 1):
                for transverse in range(self.samples_per_strip):
                    point = base + axial * cross_count + transverse
                    quads.append([point, point + 1, base + (axial + 1) * cross_count + transverse + 1, base + (axial + 1) * cross_count + transverse])
        return quads

    def base_flap_rod_indices(self, flap):
        if isinstance(flap.rods, str):
            mode = flap.rods.lower()
            if mode == "all":
                return set(range(self.n_rods))
            if mode == "ends":
                return {0, self.n_rods - 1}
            return set()
        return {int(i) for i in flap.rods if 0 <= int(i) < self.n_rods}

    def base_flap_kinematic_rod_indices(self, flap):
        if flap.interpolate_span and isinstance(flap.rods, str) and flap.rods.lower() == "ends":
            return set(range(self.n_rods))
        return self.base_flap_rod_indices(flap)

    def base_flap_phase_deg(self, rod_index, flap):
        if flap.interpolate_span and isinstance(flap.rods, str) and flap.rods.lower() == "ends":
            ratio = 0.0 if self.n_rods <= 1 else rod_index / (self.n_rods - 1)
            return (ratio - 0.5) * flap.differential_phase_deg
        rods = sorted(self.base_flap_rod_indices(flap))
        if len(rods) <= 1:
            return 0.0
        return 0.5 * flap.differential_phase_deg if rod_index == rods[-1] else -0.5 * flap.differential_phase_deg
