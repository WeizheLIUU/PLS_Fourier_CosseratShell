"""Reference geometry, PCS frame layout, and mapped surface topology.

``ShellGeometry`` is the single Python source for the reference rod positions,
rod frames, strip count, surface points, quads, and triangles used by a scene.
The C++ components receive the same values as SOFA attributes.  Keeping these
paths together prevents the common bug where the forcefield and collision mesh
use different rod ordering or a different closed/open seam convention.
"""

import math

from dataclasses import dataclass

from .parameters import GeometryParameters


@dataclass(frozen=True)
class ShellGeometry:
    """Geometry shared by the mechanics, mapping, visual, and collision paths."""

    parameters: GeometryParameters

    @property
    def rods(self):
        return self.parameters.rods

    @property
    def sections(self):
        return self.parameters.sections

    @property
    def transverse_refinement(self):
        return self.parameters.transverse_refinement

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
        return self.parameters.base_positions

    @property
    def samples_per_strip(self):
        return self.parameters.samples_per_strip

    @property
    def samples_per_section(self):
        return self.parameters.samples_per_section

    @property
    def n_rods(self):
        return max(1, int(self.rods) * max(1, int(self.transverse_refinement)))

    @property
    def strip_count(self):
        return self.n_rods if self.is_closed else max(0, self.n_rods - 1)

    def curv_abs(self):
        """Return the axial section boundaries used by PCS mappings."""
        return [self.length * i / self.sections for i in range(self.sections + 1)]

    def rod_base_position(self, rod_index):
        """Return the reference xyz position of one rod base."""
        if len(self.base_positions) >= 3 * self.n_rods:
            offset = 3 * rod_index
            return list(self.base_positions[offset:offset + 3])
        if self.mode == "plate":
            ratio = 0.5 if self.n_rods <= 1 else rod_index / (self.n_rods - 1)
            return [0.0, (ratio - 0.5) * self.width, 0.0]
        angle = 2.0 * math.pi * rod_index / self.n_rods
        return [0.0, self.radius * math.cos(angle), self.radius * math.sin(angle)]

    def rod_frame_positions(self, rod_index, sections=None):
        """Return ``[x,y,z,qx,qy,qz,qw]`` reference frames for one rod."""
        count = self.sections if sections is None else sections
        x0, y0, z0 = self.rod_base_position(rod_index)
        orientation = self.rod_frame_orientation(rod_index)
        return [
            [x0 + self.length * i / count, y0, z0, *orientation]
            for i in range(count + 1)
        ]

    def rod_frame_orientation(self, rod_index):
        """Orient a cylindrical rod frame along its local transverse tangent."""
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

    def cross_section_measure(self):
        """Return plate width, cylinder circumference, or custom perimeter."""
        if self.mode == "cylinder":
            return 2.0 * math.pi * self.radius
        if self.mode == "plate":
            return self.width
        if self.n_rods < 2:
            return 0.0
        bases = [self.rod_base_position(index) for index in range(self.n_rods)]
        return sum(
            math.dist(bases[index], bases[(index + 1) % self.n_rods])
            for index in range(self.strip_count)
        )

    def shell_q_rest_positions(self):
        """Return zero-strain rest entries in rod-major/section-major order."""
        return [[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(self.n_rods * self.sections)]

    def surface_positions(self, samples_per_strip=None, samples_per_section=None):
        """Generate mapped surface points for visual or collision topology.

        This function creates reference points only.  During simulation the SOFA
        ``ShellFrameMapping`` or ``ShellGaussPointMapping`` updates the mechanical
        output from current states; these points must not receive mass or force.
        """
        samples_per_strip = self.samples_per_strip if samples_per_strip is None else max(1, int(samples_per_strip))
        samples_per_section = self.samples_per_section if samples_per_section is None else max(1, int(samples_per_section))
        points = []
        axial_count = self.sections * samples_per_section + 1
        for strip in range(self.strip_count):
            left = self.rod_frame_positions(strip)
            right_index = (strip + 1) % self.n_rods if self.is_closed else strip + 1
            right = self.rod_frame_positions(right_index)
            for axial_sample in range(axial_count):
                section = min(axial_sample // samples_per_section, self.sections - 1)
                alpha = 1.0 if axial_sample == axial_count - 1 else (axial_sample % samples_per_section) / samples_per_section
                for transverse in range(samples_per_strip + 1):
                    lam = transverse / samples_per_strip
                    p0 = [(1.0 - alpha) * left[section][axis] + alpha * left[section + 1][axis] for axis in range(3)]
                    p1 = [(1.0 - alpha) * right[section][axis] + alpha * right[section + 1][axis] for axis in range(3)]
                    points.append([(1.0 - lam) * p0[axis] + lam * p1[axis] for axis in range(3)])
        return points

    def surface_quads(self, samples_per_strip=None, samples_per_section=None):
        """Return quad connectivity matching ``surface_positions`` ordering."""
        samples_per_strip = self.samples_per_strip if samples_per_strip is None else max(1, int(samples_per_strip))
        samples_per_section = self.samples_per_section if samples_per_section is None else max(1, int(samples_per_section))
        quads = []
        cross_count = samples_per_strip + 1
        axial_count = self.sections * samples_per_section + 1
        strip_block = axial_count * cross_count
        for strip in range(self.strip_count):
            base = strip * strip_block
            for axial in range(axial_count - 1):
                for transverse in range(samples_per_strip):
                    point = base + axial * cross_count + transverse
                    quads.append([point, point + 1, base + (axial + 1) * cross_count + transverse + 1, base + (axial + 1) * cross_count + transverse])
        return quads

    def surface_triangles(self, two_sided=False, samples_per_strip=None, samples_per_section=None):
        """Split surface quads into front triangles and optionally reverse faces."""
        triangles = []
        for quad in self.surface_quads(samples_per_strip, samples_per_section):
            front = ([quad[0], quad[1], quad[2]], [quad[0], quad[2], quad[3]])
            triangles.extend(front)
            if two_sided:
                triangles.extend(([quad[2], quad[1], quad[0]], [quad[3], quad[2], quad[0]]))
        return triangles
