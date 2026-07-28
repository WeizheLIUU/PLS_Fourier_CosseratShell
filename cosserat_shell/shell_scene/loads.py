"""External load builders.

SOFA frame loads act on ``Rigid3d`` frame states and return through
``Frames2StrainCosseratMapping.applyJT``. Shell point wrenches act directly
on the shell strain state using the shell's own generalized-load mapping.
The preferred path is ``add_sofa_frame_load``.  It creates a native SOFA
``ConstantForceField<Rigid3d>`` and lets mapping ``applyJT`` transfer the wrench
to the shell.  The shell point-wrench helper is retained only for historical
comparisons and must not duplicate a native frame load.
"""

import math

import Sofa


def has_load(load):
    """Return whether a load has a nonzero force, moment, and scale."""
    return load.scale != 0.0 and any(abs(value) > 0.0 for value in (*load.force, *load.moment))


def uses_frame_mapping(load):
    """Return whether the load target selects a native frame path."""
    return load.target.lower() in ("frame", "frames", "rigid", "sofa")


def uses_shell_wrench(load):
    """Return whether the load selects the historical shell-wrench path."""
    return has_load(load) and not uses_frame_mapping(load)


def uses_ramp(load):
    """Return whether load activation needs more than one animation step."""
    return has_load(load) and load.ramp_steps > 1


def ramp_alpha(raw_alpha, profile):
    """Evaluate linear, smoothstep, or sinusoidal normalized load activation."""
    alpha = max(0.0, min(1.0, raw_alpha))
    mode = profile.lower()
    if mode in ("smooth", "smoothstep"):
        return alpha * alpha * (3.0 - 2.0 * alpha)
    if mode in ("sine", "sin"):
        return 0.5 - 0.5 * math.cos(math.pi * alpha)
    return alpha


class LoadRampController(Sofa.Core.Controller):
    """Ramps either mapped frame loads or a shell-native point wrench."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.frame_loads = kwargs.get("frameLoads", [])
        self.shell_point_wrench = kwargs.get("shellPointWrench")
        self.target_scale = float(kwargs["targetScale"])
        self.steps = max(1, int(kwargs["steps"]))
        self.profile = kwargs.get("profile", "linear")
        self.step = 0

    def onAnimateBeginEvent(self, event):
        if self.step < self.steps:
            self.step += 1
        alpha = ramp_alpha(self.step / self.steps, self.profile)
        for force_field, target_force in self.frame_loads:
            force_field.forces.value = [[alpha * value for value in target_force]]
        if self.shell_point_wrench is not None:
            self.shell_point_wrench.scale.value = alpha * self.target_scale


def add_shell_frame_gravity(frame_node, total_mass, frame_count, indices=None, mass_weights=None):
    """Add equivalent body gravity to selected Rigid3d frame states."""
    if total_mass <= 0.0 or frame_count <= 0:
        return None
    if indices is None:
        indices = list(range(frame_count))
    if not indices:
        return None
    kwargs = {}
    if mass_weights is not None:
        if len(mass_weights) != len(indices):
            raise ValueError("mass_weights must have one entry per gravity frame index")
        kwargs["massWeights"] = mass_weights
    return frame_node.addObject(
        "ShellFrameGravityForceField",
        template="Rigid3d",
        name="shell_frame_gravity",
        indices=indices,
        totalMass=total_mass,
        **kwargs,
    )


def frame_load_wrench_from_geometry(load, geometry, rod_index):
    """Compute one rod-tip Rigid3d wrench from a total shell load."""
    def vec_add(a, b):
        return [a[i] + b[i] for i in range(3)]

    def vec_sub(a, b):
        return [a[i] - b[i] for i in range(3)]

    def vec_scale(s, a):
        return [s * a[i] for i in range(3)]

    def vec_cross(a, b):
        return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

    def mat_vec(A, x):
        return [sum(A[i][j] * x[j] for j in range(3)) for i in range(3)]

    def inverse(A):
        a, b, c = A[0]
        d, e, f = A[1]
        g, h, i = A[2]
        det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
        if abs(det) < 1.0e-14:
            return None
        inv = 1.0 / det
        return [
            [(e * i - f * h) * inv, (c * h - b * i) * inv, (b * f - c * e) * inv],
            [(f * g - d * i) * inv, (a * i - c * g) * inv, (c * d - a * f) * inv],
            [(d * h - e * g) * inv, (b * g - a * h) * inv, (a * e - b * d) * inv],
        ]

    scale = load.scale
    if load.wrench_is_total and geometry.n_rods > 0:
        scale /= geometry.n_rods
    if load.moment_application.lower() in ("frame_moment", "direct", "torque"):
        return [*(scale * value for value in load.force), *(scale * value for value in load.moment)]

    bases = [geometry.rod_base_position(index) for index in range(geometry.n_rods)]
    center = [sum(point[axis] for point in bases) / max(1, geometry.n_rods) for axis in range(3)]
    rel = [vec_sub(point, center) for point in bases]
    inertia = [[0.0] * 3 for _ in range(3)]
    for r in rel:
        rr = sum(value * value for value in r)
        for row in range(3):
            inertia[row][row] += rr
            for col in range(3):
                inertia[row][col] -= r[row] * r[col]
    moment_total = vec_scale(load.scale, load.moment)
    force = vec_scale(scale, load.force)
    residual = moment_total
    inv = inverse(inertia)
    if inv is not None:
        lam = mat_vec(inv, moment_total)
        force = vec_add(force, vec_cross(lam, rel[rod_index]))
        applied = [0.0, 0.0, 0.0]
        for r in rel:
            applied = vec_add(applied, vec_cross(r, vec_cross(lam, r)))
        residual = vec_sub(moment_total, applied)
    residual = vec_scale(1.0 / geometry.n_rods if geometry.n_rods else 1.0, residual)
    return [*force, *residual]


def add_sofa_frame_load(frame_node, *, index, wrench, name="frame_load", arrow_size=0.02):
    """Add a native Rigid3d wrench whose mapping transpose transfers it to shell DOFs."""
    return frame_node.addObject(
        "ConstantForceField",
        template="Rigid3d",
        name=name,
        indices=[index],
        forces=[wrench],
        showArrowSize=arrow_size,
    )


def add_shell_point_wrench(parent, *, geometry, load, name="shell_point_wrench"):
    """Shell-native load assembled directly in shell generalized coordinates."""
    return parent.addObject(
        "ShellPointWrenchForceField",
        template="Vec6d",
        name=name,
        nRods=geometry["n_rods"],
        nSections=geometry["n_sections"],
        length=geometry["length"],
        radius=geometry["radius"],
        geometryMode=geometry["mode"],
        width=geometry["width"],
        basePositions=geometry["base_positions"],
        closed=geometry["closed"],
        rods=load["rods"],
        section=load["section"],
        xi=load.get("xi", 1.0),
        force=load["force"],
        moment=load["moment"],
        momentApplication=load["moment_application"],
        frame=load["frame"],
        mode=load["mode"],
        scale=load["scale"],
        wrenchIsTotal=load.get("wrench_is_total", True),
        useFollowerTangent=load.get("use_follower_tangent", True),
        cacheTangentOnForce=load.get("cache_tangent", True),
    )
