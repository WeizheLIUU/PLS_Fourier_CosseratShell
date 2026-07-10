"""Shared Route-C Cosserat shell scene using the 0-order PCS rod model."""

import math
import os

import Sofa


def _env_bool(name, default):
    value = os.environ.get(name)
    if value is None:
        return default
    return value.strip().lower() in ("1", "true", "yes", "on")


def _env_float(name, default):
    value = os.environ.get(name)
    if value is None:
        return default
    return float(value)


N_RODS = 10
N_SECTIONS = 10
TRANSVERSE_REFINEMENT = 1

RADIUS = 0.4
RADIUS_rod=0.005
SHELL_GEOMETRY = "plate"
SHELL_CLOSED = False
SHELL_WIDTH = 2.0 * RADIUS
CUSTOM_BASE_POSITIONS = []
LENGTH = 1

TIME_STEP = 0.01
FIRST_ORDER_RELAXATION = False  # True: stable implicit relaxation; False: second-order dynamics
RAYLEIGH_MASS = _env_float("COS_SHELL_RAYLEIGH_MASS", 0.05)
RAYLEIGH_STIFFNESS = _env_float("COS_SHELL_RAYLEIGH_STIFFNESS", 0.05)
SHOW_RIGID_FRAMES = True
SHOW_ROD_CENTERLINES = True
RIGID_FRAME_SCALE = 0.01
ROD_VISUAL_LINE_WIDTH = 0.01
SHELL_SURFACE_ENABLED = _env_bool("COS_SHELL_SURFACE_ENABLED", True)
ROD_COLLISION_ENABLED = _env_bool("COS_ROD_COLLISION_ENABLED", False)
ROD_LINE_COLLISION = False
ROD_SPHERE_COLLISION = False
ROD_COLLISION_RADIUS = RADIUS_rod
ROD_COLLISION_GROUP = 2
SHELL_COLLISION_ENABLED = _env_bool("COS_SHELL_COLLISION_ENABLED", True)
SHELL_TRIANGLE_COLLISION = _env_bool("COS_SHELL_TRIANGLE_COLLISION", True)
SHELL_LINE_COLLISION = _env_bool("COS_SHELL_LINE_COLLISION", False)
SHELL_POINT_COLLISION = _env_bool("COS_SHELL_POINT_COLLISION", False)
SHELL_DOUBLE_SIDED_TRIANGLES = _env_bool("COS_SHELL_DOUBLE_SIDED_TRIANGLES", False)
SHELL_COLLISION_GROUP = ROD_COLLISION_GROUP
SHELL_FORCEFIELD_COLOR_ENABLED = True
SHELL_FORCEFIELD_COLOR_QUANTITY = "energyDensity"  # options: "strainNorm", "energyDensity"
SHELL_FORCEFIELD_COLOR_AUTO_RANGE = True
SHELL_FORCEFIELD_COLOR_RANGE = [0.0, 0.5]
SHELL_FORCEFIELD_COLOR_ALPHA = 0.65
SHELL_FORCEFIELD_COLOR_SAMPLES_PER_SECTION = 6
SHELL_FORCEFIELD_COLOR_SAMPLES_PER_STRIP = 6
COLLISION_ALARM_DISTANCE = _env_float("COS_SHELL_ALARM_DISTANCE", 0.02)
COLLISION_CONTACT_DISTANCE = _env_float("COS_SHELL_CONTACT_DISTANCE", 0.003)
COLLISION_FRICTION_COEFFICIENT = _env_float("COS_SHELL_COLLISION_MU", 0.)
FLOOR_ENABLED = False
FLOOR_COLLISION_ENABLED = True
FLOOR_LINE_COLLISION = False
FLOOR_POINT_COLLISION = False
FLOOR_Z = -0.1 
FLOOR_SIZE = 0.8
FLOOR_COLOR = [0.25, 0.27, 0.30, 1.0]
SPHERE_POSITION = [0.5, 0.0, -0.12]
SPHERE_RADIUS = 0.1
SPHERE_VISUAL_RINGS = 12
SPHERE_VISUAL_SEGMENTS = 24
SPHERE_VISUAL_COLOR = [0.95, 0.38, 0.18, 1.0]
SPHERE_FIXED = True
SAMPLES_PER_STRIP = 2
SAMPLES_PER_SECTION = 2
CLAMP_BASE = _env_bool("COS_SHELL_CLAMP_BASE", False)
CLAMP_TIP = _env_bool("COS_SHELL_CLAMP_TIP", False)
# Default to the physical free-base topology: each rod gets a separate base_mo.
# A common shell base is a rigid boundary and suppresses relative base motion.
# Reusing frame[0] as base also duplicates the same state in the mapping graph,
# so keep both legacy modes opt-in for debugging/comparison only.
USE_COMMON_SHELL_BASE = _env_bool("COS_SHELL_USE_COMMON_BASE", False)
USE_FRAME0_AS_BASE = _env_bool("COS_SHELL_USE_FRAME0_AS_BASE", False)
USE_SHARED_BASE_STATE = _env_bool(
    "COS_SHELL_USE_SHARED_BASE_STATE",
    False,
)
USE_MAPPED_COMMON_BASES = True
USE_EXPLICIT_BASE_FRAME = _env_bool("COS_SHELL_USE_EXPLICIT_BASE_FRAME", USE_FRAME0_AS_BASE)
SHELL_BASE_STATES_ARE_INDEPENDENT = USE_FRAME0_AS_BASE or not USE_COMMON_SHELL_BASE
CLAMP_STIFFNESS = 1.0e10
MOUSE_ATTACH_ENABLED = True
MOUSE_ATTACH_BUTTON = "Left"
MOUSE_ATTACH_STIFFNESS = 300.0
MOUSE_ATTACH_ARROW_SIZE = 0.01

LOAD_FORCE = [-0, 0.0, -0.0]
LOAD_MOMENT = [0, 0.0, 0.0]
LOAD_TARGET = "shell"
FRAME_LOAD_BACKEND = "mapping"
LOAD_MOMENT_APPLICATION = "frame_moment"
LOAD_FRAME = "base"
LOAD_MODE = "constant"
LOAD_SCALE = 1.0
LOAD_WRENCH_IS_TOTAL = True
LOAD_SHOW_ARROW_SIZE = 0.02
LOAD_RAMP_STEPS = 200
LOAD_RAMP_PROFILE = "linear"

GRAVITY_ENABLED = _env_bool("COS_SHELL_GRAVITY_ENABLED", True)
GRAVITY = [0.0, 0.0, -29.8]

MASS_DENSITY = 1.0
MASS_THICKNESS = 0.01
MASS_DRILLING_ALPHA = 1
MASS_SCALE = 1.0
PLATE_MASS_SCALE = 1.0
FRAME_INTERACTION_MASS = False
FRAME_INTERACTION_MASS_SCALE = 1.0
FRAME_INTERACTION_RIGID_INERTIA = _env_bool("COS_FRAME_INTERACTION_RIGID_INERTIA", False)

SHELL_YOUNG_MODULUS = 2.0e5
PLATE_YOUNG_MODULUS = 2.0e4
SHELL_POISSON_RATIO = 0.3
SHELL_THICKNESS = 0.01
SHELL_SHEAR_CORRECTION = 5.0 / 6.0
SHELL_DRILLING_CORRECTION = 1
SHELL_ENERGY_GRADIENT_RESIDUAL = True

SHELL_GEOMETRIC_STIFFNESS = True
SHELL_DYNAMIC_BASE_STATES = _env_bool("COS_SHELL_DYNAMIC_BASE_STATES", True)
SHELL_USE_BASE_STATES_IN_ASSEMBLY = _env_bool(
    "COS_SHELL_USE_BASE_STATES_IN_ASSEMBLY",
    SHELL_BASE_STATES_ARE_INDEPENDENT,
)
SHELL_ASSEMBLE_BASE_FRAME_FORCES = _env_bool(
    "COS_SHELL_ASSEMBLE_BASE_FORCES",
    False,
)
SHELL_ASSEMBLE_BASE_FRAME_TANGENT = _env_bool(
    "COS_SHELL_ASSEMBLE_BASE_TANGENT",
    False,
)
SHELL_ASSEMBLE_BASE_FRAME_MASS = _env_bool(
    "COS_SHELL_ASSEMBLE_BASE_MASS",
    False,
)
# Keep gravity on SOFA Rigid3d frame masses by default. The analytic Cosserat
# base gravity path is still available for comparison with
# COS_SHELL_ASSEMBLE_BASE_GRAVITY=1, but it is not the stable/default scene
# path for the free-base shell topology.
SHELL_ASSEMBLE_BASE_FRAME_GRAVITY = _env_bool(
    "COS_SHELL_ASSEMBLE_BASE_GRAVITY",
    False,
)

CONVECTIVE_INERTIA = True
CONVECTIVE_ZDOT = True
CONVECTIVE_AD = True
LOAD_TANGENT = True
CACHE_TANGENT_ON_FORCE = True
PARALLEL_SHELL_ASSEMBLY = True
PARALLEL_MASS_ASSEMBLY = True
PARALLEL_ASSEMBLY_THREADS = 8
PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS = 64
MODEL_DIAGNOSTICS_ENABLED = _env_bool("COS_SHELL_MODEL_DIAGNOSTICS", False)
MODEL_DIAGNOSTICS_EVERY = int(os.environ.get("COS_SHELL_MODEL_DIAGNOSTICS_EVERY", "50"))
MODEL_DIAGNOSTICS_GAUSS_SURFACE = _env_bool("COS_SHELL_MODEL_DIAGNOSTICS_GAUSS_SURFACE", True)
MODEL_DIAGNOSTICS_MAX_BASE_FRAME_GAP = 5.0e-2
MODEL_DIAGNOSTICS_MAX_COLLISION_GAP = 1.0e-8
MODEL_DIAGNOSTICS_MAX_SPHERE_PENETRATION = 5.0e-2


def _n_rods():
    return max(1, int(N_RODS) * max(1, int(TRANSVERSE_REFINEMENT)))


def _has_point_wrench():
    return LOAD_SCALE != 0.0 and any(abs(v) > 0.0 for v in LOAD_FORCE + LOAD_MOMENT)


def _use_load_ramp():
    return _has_point_wrench() and LOAD_RAMP_STEPS > 1


def _ramp_profile_alpha(raw_alpha):
    alpha = max(0.0, min(1.0, raw_alpha))
    mode = LOAD_RAMP_PROFILE.lower()
    if mode in ("smooth", "smoothstep"):
        return alpha * alpha * (3.0 - 2.0 * alpha)
    if mode in ("sine", "sin"):
        return 0.5 - 0.5 * math.cos(math.pi * alpha)
    return alpha


def _use_native_frame_load():
    return (
        _has_point_wrench()
        and LOAD_TARGET.lower() in ("frame", "frames", "rigid", "sofa")
        and FRAME_LOAD_BACKEND.lower() in ("mapping", "discrete", "discrete_mapping", "sofa_mapping")
    )


def _use_shell_point_wrench():
    return _has_point_wrench() and not _use_native_frame_load()




def _use_sofa_frame_gravity():
    return GRAVITY_ENABLED


def _geometry_mode():
    mode = SHELL_GEOMETRY.lower()
    return "plate" if mode in ("plate", "flat", "plane") else mode


def _effective_shell_closed():
    return SHELL_CLOSED and _geometry_mode() != "plate"


def _shell_young_modulus():
    return PLATE_YOUNG_MODULUS if _geometry_mode() == "plate" else SHELL_YOUNG_MODULUS


def _mass_scale():
    return PLATE_MASS_SCALE if _geometry_mode() == "plate" else MASS_SCALE


def _curv_abs():
    return [LENGTH * i / N_SECTIONS for i in range(N_SECTIONS + 1)]


def _curv_abs_frames():
    curv = _curv_abs()
    return curv if USE_EXPLICIT_BASE_FRAME else curv[1:]


def _strip_count():
    n_rods = _n_rods()
    return n_rods if _effective_shell_closed() else max(0, n_rods - 1)


def _rod_base_position(rod_index):
    n_rods = _n_rods()
    if len(CUSTOM_BASE_POSITIONS) >= 3 * n_rods:
        i = 3 * rod_index
        return [
            CUSTOM_BASE_POSITIONS[i + 0],
            CUSTOM_BASE_POSITIONS[i + 1],
            CUSTOM_BASE_POSITIONS[i + 2],
        ]
    if _geometry_mode() == "plate":
        t = 0.5 if n_rods <= 1 else rod_index / (n_rods - 1)
        return [0.0, (t - 0.5) * SHELL_WIDTH, 0.0]
    phi = 2.0 * math.pi * rod_index / n_rods
    return [0.0, RADIUS * math.cos(phi), RADIUS * math.sin(phi)]


def _rod_frame_positions(rod_index, n_sections=None):
    if n_sections is None:
        n_sections = N_SECTIONS
    x0, y, z = _rod_base_position(rod_index)
    return [[x0 + LENGTH * i / n_sections, y, z, 0.0, 0.0, 0.0, 1.0] for i in range(n_sections + 1)]


def _rod_dynamic_frame_positions(rod_index):
    frames = _rod_frame_positions(rod_index)
    return frames if USE_EXPLICIT_BASE_FRAME else frames[1:]


def _tip_frame_index():
    return N_SECTIONS if USE_EXPLICIT_BASE_FRAME else N_SECTIONS - 1


def _rod_base_pose(rod_index):
    return _rod_frame_positions(rod_index)[0]


def _all_rod_base_poses():
    return [_rod_base_pose(rod) for rod in range(_n_rods())]


def _base_local_poses():
    poses = []
    for rod in range(_n_rods()):
        poses.extend(_rod_base_pose(rod))
    return poses


def _all_rod_frame_positions():
    frames = []
    for rod in range(_n_rods()):
        frames.extend(_rod_frame_positions(rod))
    return frames


def _cross_section_measure():
    if _geometry_mode() == "cylinder":
        return 2.0 * math.pi * RADIUS
    if _geometry_mode() == "plate":
        return SHELL_WIDTH

    n_rods = _n_rods()
    if n_rods < 2:
        return 0.0
    bases = [_rod_base_position(i) for i in range(n_rods)]
    count = n_rods if _effective_shell_closed() else n_rods - 1
    measure = 0.0
    for i in range(count):
        a = bases[i]
        b = bases[(i + 1) % n_rods]
        measure += math.sqrt(sum((a[j] - b[j]) ** 2 for j in range(3)))
    return measure


def _frame_interaction_mass_per_rod():
    n_rods = _n_rods()
    if n_rods <= 0:
        return 0.0
    shell_area = LENGTH * _cross_section_measure()
    total_mass = MASS_DENSITY * MASS_THICKNESS * _mass_scale() * shell_area
    return FRAME_INTERACTION_MASS_SCALE * total_mass / n_rods


def _base_interaction_mass_per_rod():
    return _frame_interaction_mass_per_rod() / max(1, N_SECTIONS + 1)


def _frame_interaction_mass_without_base_per_rod():
    return _base_interaction_mass_per_rod() * max(1, N_SECTIONS)


def _frame_interaction_vertex_mass():
    frame_mass = _base_interaction_mass_per_rod()
    if frame_mass <= 0.0:
        frame_mass = 1.0e-12

    axial = LENGTH / max(1, N_SECTIONS)
    if _geometry_mode() == "plate":
        transverse = SHELL_WIDTH / max(1, _n_rods() - 1)
    else:
        transverse = _cross_section_measure() / max(1, _n_rods())
    thickness = max(1.0e-12, MASS_THICKNESS)

    ixx_over_m = (transverse * transverse + thickness * thickness) / 12.0
    iyy_over_m = (axial * axial + thickness * thickness) / 12.0
    izz_over_m = (axial * axial + transverse * transverse) / 12.0

    return [
        frame_mass,
        1.0,
        ixx_over_m, 0.0, 0.0,
        0.0, iyy_over_m, 0.0,
        0.0, 0.0, izz_over_m,
    ]


def _needs_frame_mass():
    return FRAME_INTERACTION_MASS or (_use_sofa_frame_gravity() and not SHELL_ASSEMBLE_BASE_FRAME_GRAVITY)


def _vec_add(a, b):
    return [a[i] + b[i] for i in range(3)]


def _vec_sub(a, b):
    return [a[i] - b[i] for i in range(3)]


def _vec_scale(s, a):
    return [s * a[i] for i in range(3)]


def _vec_cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def _mat3_vec_mul(A, x):
    return [sum(A[i][j] * x[j] for j in range(3)) for i in range(3)]


def _mat3_inverse(A):
    a, b, c = A[0]
    d, e, f = A[1]
    g, h, i = A[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    if abs(det) < 1.0e-14:
        return None
    inv_det = 1.0 / det
    return [
        [(e * i - f * h) * inv_det, (c * h - b * i) * inv_det, (b * f - c * e) * inv_det],
        [(f * g - d * i) * inv_det, (a * i - c * g) * inv_det, (c * d - a * f) * inv_det],
        [(d * h - e * g) * inv_det, (b * g - a * h) * inv_det, (a * e - b * d) * inv_det],
    ]


def _frame_load_wrench(rod_index):
    scale = LOAD_SCALE
    n_rods = _n_rods()
    if LOAD_WRENCH_IS_TOTAL and n_rods > 0:
        scale /= n_rods
    if LOAD_MOMENT_APPLICATION.lower() in ("frame_moment", "direct", "torque"):
        return [
            scale * LOAD_FORCE[0],
            scale * LOAD_FORCE[1],
            scale * LOAD_FORCE[2],
            scale * LOAD_MOMENT[0],
            scale * LOAD_MOMENT[1],
            scale * LOAD_MOMENT[2],
        ]

    bases = [_rod_base_position(i) for i in range(n_rods)]
    center = [
        sum(p[0] for p in bases) / max(1, n_rods),
        sum(p[1] for p in bases) / max(1, n_rods),
        sum(p[2] for p in bases) / max(1, n_rods),
    ]
    rel = [_vec_sub(p, center) for p in bases]
    B = [[0.0 for _ in range(3)] for _ in range(3)]
    for r in rel:
        rr = sum(v * v for v in r)
        for row in range(3):
            B[row][row] += rr
            for col in range(3):
                B[row][col] -= r[row] * r[col]

    moment_total = _vec_scale(LOAD_SCALE, LOAD_MOMENT)
    force = _vec_scale(scale, LOAD_FORCE)
    residual_moment = moment_total
    Binv = _mat3_inverse(B)
    if Binv is not None:
        lambda_m = _mat3_vec_mul(Binv, moment_total)
        force = _vec_add(force, _vec_cross(lambda_m, rel[rod_index]))
        applied_moment = [0.0, 0.0, 0.0]
        for r in rel:
            applied_moment = _vec_add(applied_moment, _vec_cross(r, _vec_cross(lambda_m, r)))
        residual_moment = _vec_sub(moment_total, applied_moment)

    residual_scale = 1.0 / n_rods if n_rods > 0 else 1.0
    residual = _vec_scale(residual_scale, residual_moment)
    return [force[0], force[1], force[2], residual[0], residual[1], residual[2]]


class LoadRampController(Sofa.Core.Controller):
    def __init__(self, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.frame_loads = kwargs.get("frameLoads", [])
        self.shell_point_wrench = kwargs.get("shellPointWrench", None)
        self.target_scale = float(kwargs["targetScale"])
        self.steps = max(1, int(kwargs["steps"]))
        self.step = 0

    def onAnimateBeginEvent(self, event):
        if self.step < self.steps:
            self.step += 1
        alpha = _ramp_profile_alpha(self.step / self.steps)
        for force_field, target_force in self.frame_loads:
            force_field.forces.value = [[alpha * v for v in target_force]]
        if self.shell_point_wrench is not None:
            self.shell_point_wrench.scale.value = alpha * self.target_scale


def _point_distance(a, b):
    return math.sqrt(sum((float(a[i]) - float(b[i])) ** 2 for i in range(3)))


class ShellModelDiagnosticsController(Sofa.Core.Controller):
    def __init__(self, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.base_frame_pairs = kwargs.get("baseFramePairs", [])
        self.shell_mo = kwargs.get("shellMO", None)
        self.shell_collision_mo = kwargs.get("shellCollisionMO", None)
        self.shell_gauss_mo = kwargs.get("shellGaussMO", None)
        self.frame_mos = kwargs.get("frameMOs", [])
        self.sphere_mo = kwargs.get("sphereMO", None)
        self.shell_force = kwargs.get("shellForce", None)
        self.every = max(1, int(kwargs.get("every", MODEL_DIAGNOSTICS_EVERY)))
        self.step = 0

    def _base_frame_gap(self):
        if not self.base_frame_pairs:
            return None
        gap = 0.0
        expected = 0.0 if USE_EXPLICIT_BASE_FRAME else LENGTH / max(1, N_SECTIONS)
        for pair in self.base_frame_pairs:
            if len(pair) == 2:
                base_mo, frames_mo = pair
                base_index = 0
            else:
                base_mo, frames_mo, base_index = pair
            if len(base_mo.position.value) <= base_index or not len(frames_mo.position.value):
                continue
            distance = _point_distance(base_mo.position.value[base_index], frames_mo.position.value[0])
            gap = max(gap, abs(distance - expected))
        return gap

    def _base_rod_gap_metrics(self):
        if len(self.base_frame_pairs) < 2:
            return None
        base_positions = []
        for pair in self.base_frame_pairs:
            if len(pair) == 2:
                base_mo, _frames_mo = pair
                base_index = 0
            else:
                base_mo, _frames_mo, base_index = pair
            if len(base_mo.position.value) <= base_index:
                continue
            base_positions.append(base_mo.position.value[base_index])
        if len(base_positions) < 2:
            return None
        rest = SHELL_WIDTH / max(1, _n_rods() - 1)
        min_gap = None
        max_gap = 0.0
        max_ratio = 0.0
        for i in range(len(base_positions) - 1):
            gap = _point_distance(base_positions[i], base_positions[i + 1])
            min_gap = gap if min_gap is None else min(min_gap, gap)
            max_gap = max(max_gap, gap)
            if rest > 1.0e-12:
                max_ratio = max(max_ratio, gap / rest)
        return min_gap if min_gap is not None else 0.0, max_gap, max_ratio

    def _surface_gap(self, other_mo):
        if self.shell_mo is None or other_mo is None:
            return None
        shell_pos = self.shell_mo.position.value
        other_pos = other_mo.position.value
        count = min(len(shell_pos), len(other_pos))
        if count == 0:
            return None
        return max(_point_distance(shell_pos[i], other_pos[i]) for i in range(count))

    def _collision_gap(self):
        gap = self._surface_gap(self.shell_collision_mo)
        return 0.0 if gap is None else gap

    def _gauss_surface_gap(self):
        return self._surface_gap(self.shell_gauss_mo)

    def _sphere_gap(self):
        if self.shell_mo is None or self.sphere_mo is None or not len(self.sphere_mo.position.value):
            return 0.0
        center = self.sphere_mo.position.value[0]
        shell_pos = self.shell_mo.position.value
        if not len(shell_pos):
            return 0.0
        return min(_point_distance(p, center) - SPHERE_RADIUS for p in shell_pos)

    def _energy(self):
        if self.shell_force is None:
            return 0.0
        try:
            return float(self.shell_force.lastEnergy.value)
        except Exception:
            return 0.0

    def _shell_shape_metrics(self):
        if self.shell_mo is None:
            return None
        shell_pos = self.shell_mo.position.value
        count = len(shell_pos)
        if count == 0:
            return None

        mins = [min(float(p[i]) for p in shell_pos) for i in range(3)]
        maxs = [max(float(p[i]) for p in shell_pos) for i in range(3)]
        center = [sum(float(p[i]) for p in shell_pos) / count for i in range(3)]

        base_edge = [0.0, 0.0, 0.0]
        tip_edge = [0.0, 0.0, 0.0]
        edge_count = 0
        cross_count = SAMPLES_PER_STRIP + 1
        axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
        strip_block = axial_count * cross_count
        for strip in range(_strip_count()):
            strip_base = strip * strip_block
            if strip_base + strip_block > count:
                break
            for j in range(cross_count):
                base_p = shell_pos[strip_base + j]
                tip_p = shell_pos[strip_base + (axial_count - 1) * cross_count + j]
                for c in range(3):
                    base_edge[c] += float(base_p[c])
                    tip_edge[c] += float(tip_p[c])
                edge_count += 1
        if edge_count > 0:
            base_edge = [v / edge_count for v in base_edge]
            tip_edge = [v / edge_count for v in tip_edge]

        max_speed = 0.0
        try:
            velocities = self.shell_mo.velocity.value
            for vel in velocities:
                max_speed = max(max_speed, math.sqrt(sum(float(vel[i]) ** 2 for i in range(3))))
        except Exception:
            max_speed = 0.0

        return {
            "center": center,
            "mins": mins,
            "maxs": maxs,
            "base": base_edge,
            "tip": tip_edge,
            "max_speed": max_speed,
        }

    def _mid_cross_section_z(self):
        if self.shell_mo is None:
            return None
        shell_pos = self.shell_mo.position.value
        count = len(shell_pos)
        if count == 0:
            return None
        cross_count = SAMPLES_PER_STRIP + 1
        axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
        strip_count = _strip_count()
        if strip_count <= 0:
            return None
        strip_block = axial_count * cross_count
        if count < strip_count * strip_block:
            return None
        mid_axial = axial_count // 2
        z_by_transverse = [[] for _ in range(strip_count * SAMPLES_PER_STRIP + 1)]
        for strip in range(strip_count):
            strip_base = strip * strip_block
            for j in range(cross_count):
                global_j = strip * SAMPLES_PER_STRIP + j
                p = shell_pos[strip_base + mid_axial * cross_count + j]
                z_by_transverse[global_j].append(float(p[2]))
        z_values = []
        for values in z_by_transverse:
            if values:
                z_values.append(sum(values) / len(values))
        if not z_values:
            return None
        left = z_values[0]
        right = z_values[-1]
        center = z_values[len(z_values) // 2]
        min_index = min(range(len(z_values)), key=lambda i: z_values[i])
        return left, center, right, z_values[min_index], min_index, len(z_values)

    def _frame_segment_metrics(self):
        if not self.frame_mos:
            return None
        rest = LENGTH / max(1, N_SECTIONS)
        transverse_rest = SHELL_WIDTH / max(1, _n_rods() - 1)
        min_len = None
        max_len = 0.0
        max_ratio = 0.0
        min_gap = None
        max_gap = 0.0
        max_gap_ratio = 0.0
        first_frame = 0 if (USE_FRAME0_AS_BASE or not USE_EXPLICIT_BASE_FRAME) else 1
        for frames_mo in self.frame_mos:
            positions = frames_mo.position.value
            for i in range(first_frame, max(first_frame, len(positions) - 1)):
                length = _point_distance(positions[i], positions[i + 1])
                min_len = length if min_len is None else min(min_len, length)
                max_len = max(max_len, length)
                if rest > 1.0e-12:
                    max_ratio = max(max_ratio, length / rest)
        for rod in range(max(0, len(self.frame_mos) - 1)):
            left = self.frame_mos[rod].position.value
            right = self.frame_mos[rod + 1].position.value
            count = min(len(left), len(right))
            for i in range(first_frame, count):
                gap = _point_distance(left[i], right[i])
                min_gap = gap if min_gap is None else min(min_gap, gap)
                max_gap = max(max_gap, gap)
                if transverse_rest > 1.0e-12:
                    max_gap_ratio = max(max_gap_ratio, gap / transverse_rest)
        if min_len is None:
            return None
        if min_gap is None:
            min_gap = 0.0
        return min_len, max_len, max_ratio, min_gap, max_gap, max_gap_ratio

    def _frame_shape_metrics(self):
        if not self.frame_mos:
            return None
        first_frame = 0 if (USE_FRAME0_AS_BASE or not USE_EXPLICIT_BASE_FRAME) else 1
        points = []
        for frames_mo in self.frame_mos:
            positions = frames_mo.position.value
            for i in range(first_frame, len(positions)):
                points.append(positions[i])
        if not points:
            return None
        mins = [min(float(p[i]) for p in points) for i in range(3)]
        maxs = [max(float(p[i]) for p in points) for i in range(3)]
        center = [sum(float(p[i]) for p in points) / len(points) for i in range(3)]
        return center, mins, maxs

    def onAnimateEndEvent(self, event):
        self.step += 1
        base_gap = self._base_frame_gap()
        collision_gap = self._collision_gap()
        gauss_gap = self._gauss_surface_gap()
        sphere_gap = self._sphere_gap()
        energy = self._energy()
        shape = self._shell_shape_metrics()
        frame_segments = self._frame_segment_metrics()
        frame_shape = self._frame_shape_metrics()
        base_rod_gaps = self._base_rod_gap_metrics()

        flags = []
        if base_gap is not None and base_gap > MODEL_DIAGNOSTICS_MAX_BASE_FRAME_GAP:
            flags.append("base-frame-mismatch")
        if collision_gap > MODEL_DIAGNOSTICS_MAX_COLLISION_GAP:
            flags.append("surface-collision-mismatch")
        if SHELL_COLLISION_ENABLED and sphere_gap < -MODEL_DIAGNOSTICS_MAX_SPHERE_PENETRATION:
            flags.append("large-sphere-penetration")

        if self.step % self.every == 0:
            shape_text = ""
            if shape is not None:
                c = shape["center"]
                mn = shape["mins"]
                mx = shape["maxs"]
                b = shape["base"]
                t = shape["tip"]
                shape_text = (
                    f"center=({c[0]:.4f},{c[1]:.4f},{c[2]:.4f}) "
                    f"bboxX=({mn[0]:.4f},{mx[0]:.4f}) "
                    f"bboxY=({mn[1]:.4f},{mx[1]:.4f}) "
                    f"bboxZ=({mn[2]:.4f},{mx[2]:.4f}) "
                    f"baseZ={b[2]:.4f} tipZ={t[2]:.4f} "
                    f"maxSpeed={shape['max_speed']:.4e} "
                )
            frame_text = ""
            if frame_segments is not None:
                frame_text = (
                    f"segLen=({frame_segments[0]:.4e},{frame_segments[1]:.4e}) "
                    f"maxStretch={frame_segments[2]:.4e} "
                    f"rodGap=({frame_segments[3]:.4e},{frame_segments[4]:.4e}) "
                    f"maxGapRatio={frame_segments[5]:.4e} "
                )
            frame_shape_text = ""
            if frame_shape is not None:
                fc, fmn, fmx = frame_shape
                frame_shape_text = (
                    f"frameCenter=({fc[0]:.4f},{fc[1]:.4f},{fc[2]:.4f}) "
                    f"frameBboxZ=({fmn[2]:.4f},{fmx[2]:.4f}) "
                )
            cross_section_text = ""
            mid_cross = self._mid_cross_section_z()
            if mid_cross is not None:
                cross_section_text = (
                    f"midCrossZ=({mid_cross[0]:.4f},{mid_cross[1]:.4f},{mid_cross[2]:.4f}) "
                    f"midCrossMinZ={mid_cross[3]:.4f} "
                    f"midCrossMinIndex={int(mid_cross[4])} "
                    f"midCrossCount={int(mid_cross[5])} "
                )
            flag_text = " flags=" + ",".join(flags) if flags else ""
            base_gap_text = "" if base_gap is None else f"baseFrameGap={base_gap:.3e} "
            base_rod_gap_text = ""
            if base_rod_gaps is not None:
                base_rod_gap_text = (
                    f"baseRodGap=({base_rod_gaps[0]:.4e},{base_rod_gaps[1]:.4e}) "
                    f"baseRodGapRatio={base_rod_gaps[2]:.4e} "
                )
            gauss_gap_text = "" if gauss_gap is None else f"gaussGap={gauss_gap:.3e} "
            print(
                "[ShellDiagnostics] "
                f"step={self.step} "
                f"{base_gap_text}"
                f"{base_rod_gap_text}"
                f"collisionGap={collision_gap:.3e} "
                f"{gauss_gap_text}"
                f"sphereGap={sphere_gap:.3e} "
                f"{shape_text}"
                f"{frame_text}"
                f"{frame_shape_text}"
                f"{cross_section_text}"
                f"energy={energy:.6e}"
                f"{flag_text}"
            )


def _shell_q_rest_positions():
    return [[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(_n_rods() * N_SECTIONS)]


def _rod_visual_positions(rod_index):
    frames = _rod_frame_positions(rod_index)
    points = []
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    for axial_sample in range(axial_count):
        section = min(axial_sample // SAMPLES_PER_SECTION, N_SECTIONS - 1)
        alpha = 1.0 if axial_sample == axial_count - 1 else (axial_sample % SAMPLES_PER_SECTION) / SAMPLES_PER_SECTION
        p0 = frames[section]
        p1 = frames[section + 1]
        points.append([(1.0 - alpha) * p0[c] + alpha * p1[c] for c in range(3)])
    return points


def _rod_visual_edges():
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    return [[i, i + 1] for i in range(axial_count - 1)]


def _rod_collision_positions(rod_index):
    return [frame[:3] for frame in _rod_dynamic_frame_positions(rod_index)]


def _rod_collision_edges():
    count = len(_rod_dynamic_frame_positions(0))
    return [[i, i + 1] for i in range(max(0, count - 1))]


def _floor_positions():
    half = 0.5 * FLOOR_SIZE
    return [
        [-0.10, -half, FLOOR_Z],
        [LENGTH + 0.10, -half, FLOOR_Z],
        [LENGTH + 0.10, half, FLOOR_Z],
        [-0.10, half, FLOOR_Z],
    ]


def _floor_triangles():
    return [[0, 1, 2], [0, 2, 3]]


def _sphere_visual_offsets(radius=SPHERE_RADIUS, rings=SPHERE_VISUAL_RINGS, segments=SPHERE_VISUAL_SEGMENTS):
    offsets = []
    rings = max(3, int(rings))
    segments = max(6, int(segments))
    for ring in range(rings + 1):
        theta = math.pi * ring / rings
        z = radius * math.cos(theta)
        r = radius * math.sin(theta)
        for segment in range(segments):
            phi = 2.0 * math.pi * segment / segments
            offsets.append([r * math.cos(phi), r * math.sin(phi), z])
    return offsets


def _sphere_rigid_position():
    return [[SPHERE_POSITION[0], SPHERE_POSITION[1], SPHERE_POSITION[2], 0.0, 0.0, 0.0, 1.0]]


def _sphere_visual_triangles(rings=SPHERE_VISUAL_RINGS, segments=SPHERE_VISUAL_SEGMENTS):
    triangles = []
    rings = max(3, int(rings))
    segments = max(6, int(segments))
    for ring in range(rings):
        row = ring * segments
        next_row = (ring + 1) * segments
        for segment in range(segments):
            a = row + segment
            b = row + (segment + 1) % segments
            c = next_row + (segment + 1) % segments
            d = next_row + segment
            triangles.append([a, b, c])
            triangles.append([a, c, d])
    return triangles


def _add_rod_collision(frame_node, frames_mo, rod_index):
    if not ROD_COLLISION_ENABLED:
        return None
    if not ROD_LINE_COLLISION and not ROD_SPHERE_COLLISION:
        return None

    collision_node = frame_node.addChild("rod_collision")
    collision_node.addObject(
        "EdgeSetTopologyContainer",
        name="rod_collision_topology",
        position=_rod_collision_positions(rod_index),
        edges=_rod_collision_edges(),
    )
    collision_mo = collision_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="rod_collision_mo",
        position=_rod_collision_positions(rod_index),
        showObject=False,
        showIndices=False,
    )
    if ROD_LINE_COLLISION:
        collision_node.addObject(
            "LineCollisionModel",
            name="rod_line_collision",
            group=ROD_COLLISION_GROUP,
        )
    if ROD_SPHERE_COLLISION:
        collision_node.addObject(
            "SphereCollisionModel",
            name="rod_sphere_collision",
            group=ROD_COLLISION_GROUP,
            radius=ROD_COLLISION_RADIUS,
        )
    collision_node.addObject(
        "RigidMapping",
        name="rod_collision_mapping",
        input=frames_mo.getLinkPath(),
        output=collision_mo.getLinkPath(),
        rigidIndexPerPoint=list(range(len(_rod_dynamic_frame_positions(rod_index)))),
        globalToLocalCoords=True,
    )
    return collision_node


def _shell_positions():
    points = []
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    for strip in range(_strip_count()):
        left = _rod_frame_positions(strip)
        right = _rod_frame_positions((strip + 1) % _n_rods() if _effective_shell_closed() else strip + 1)
        for axial_sample in range(axial_count):
            section = min(axial_sample // SAMPLES_PER_SECTION, N_SECTIONS - 1)
            alpha = 1.0 if axial_sample == axial_count - 1 else (axial_sample % SAMPLES_PER_SECTION) / SAMPLES_PER_SECTION
            for j in range(SAMPLES_PER_STRIP + 1):
                lam = j / SAMPLES_PER_STRIP
                p0a = left[section]
                p0b = left[section + 1]
                p1a = right[section]
                p1b = right[section + 1]
                p0 = [(1.0 - alpha) * p0a[c] + alpha * p0b[c] for c in range(3)]
                p1 = [(1.0 - alpha) * p1a[c] + alpha * p1b[c] for c in range(3)]
                points.append([
                    (1.0 - lam) * p0[0] + lam * p1[0],
                    (1.0 - lam) * p0[1] + lam * p1[1],
                    (1.0 - lam) * p0[2] + lam * p1[2],
                ])
    return points


def _shell_quads():
    quads = []
    cross_count = SAMPLES_PER_STRIP + 1
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    strip_block = axial_count * cross_count
    for strip in range(_strip_count()):
        base = strip * strip_block
        for axial in range(axial_count - 1):
            for j in range(SAMPLES_PER_STRIP):
                a = base + axial * cross_count + j
                quads.append([a, a + 1, base + (axial + 1) * cross_count + j + 1, base + (axial + 1) * cross_count + j])
    return quads


def _shell_triangles():
    triangles = []
    for a, b, c, d in _shell_quads():
        triangles.append([a, b, c])
        triangles.append([a, c, d])
        if SHELL_DOUBLE_SIDED_TRIANGLES:
            triangles.append([c, b, a])
            triangles.append([d, c, a])

    return triangles


def _add_shell_collision(shell_node, shell_mo):
    if not SHELL_COLLISION_ENABLED:
        return None
    if not SHELL_TRIANGLE_COLLISION and not SHELL_LINE_COLLISION and not SHELL_POINT_COLLISION:
        return None

    collision_node = shell_node.addChild("collision")
    collision_node.addObject(
        "MeshTopology",
        name="shell_collision_topology",
        position=_shell_positions(),
        triangles=_shell_triangles(),
    )
    collision_mo = collision_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_collision_points",
        position=_shell_positions(),
        showObject=False,
        showIndices=False,
    )
    if SHELL_TRIANGLE_COLLISION:
        collision_node.addObject(
            "TriangleCollisionModel",
            name="shell_triangle_collision",
            group=SHELL_COLLISION_GROUP,
            selfCollision=False,
        )
    if SHELL_LINE_COLLISION:
        collision_node.addObject(
            "LineCollisionModel",
            name="shell_line_collision",
            group=SHELL_COLLISION_GROUP,
            selfCollision=False,
        )
    if SHELL_POINT_COLLISION:
        collision_node.addObject(
            "PointCollisionModel",
            name="shell_point_collision",
            group=SHELL_COLLISION_GROUP,
            selfCollision=False,
        )
    collision_node.addObject(
        "IdentityMapping",
        name="shell_collision_mapping",
        input=shell_mo.getLinkPath(),
        output=collision_mo.getLinkPath(),
    )
    return collision_node


def _add_shell_frame_collision(parent_node, frame_state_paths):
    if not SHELL_COLLISION_ENABLED:
        return None
    if not frame_state_paths:
        return None
    if not SHELL_TRIANGLE_COLLISION and not SHELL_LINE_COLLISION and not SHELL_POINT_COLLISION:
        return None

    collision_node = parent_node.addChild("shell_frame_collision")
    collision_node.addObject(
        "MeshTopology",
        name="shell_frame_collision_topology",
        position=_shell_positions(),
        quads=_shell_quads(),
        triangles=_shell_triangles(),
    )
    collision_mo = collision_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_frame_collision_points",
        position=_shell_positions(),
        showObject=False,
        showIndices=False,
    )
    if SHELL_TRIANGLE_COLLISION:
        collision_node.addObject(
            "TriangleCollisionModel",
            name="shell_frame_triangle_collision",
            group=SHELL_COLLISION_GROUP,
            selfCollision=False,
        )
    if SHELL_LINE_COLLISION:
        collision_node.addObject(
            "LineCollisionModel",
            name="shell_frame_line_collision",
            group=SHELL_COLLISION_GROUP,
            selfCollision=False,
        )
    if SHELL_POINT_COLLISION:
        collision_node.addObject(
            "PointCollisionModel",
            name="shell_frame_point_collision",
            group=SHELL_COLLISION_GROUP,
            selfCollision=False,
        )
    collision_node.addObject(
        "CylinderShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="shell_frame_collision_mapping",
        input=" ".join(frame_state_paths),
        output=collision_mo.getLinkPath(),
        samplesPerStrip=SAMPLES_PER_STRIP,
        samplesPerSection=SAMPLES_PER_SECTION,
        closed=_effective_shell_closed(),
        drawShell=False,
        drawPointSize=0.1,
        color=[0.0, 0.9, 0.2, 0.8],
    )
    return collision_node


def _add_required_plugins(root):
    for plugin in [
        "Sofa.Component.AnimationLoop",
        "Sofa.Component.Collision.Detection.Algorithm",
        "Sofa.Component.Collision.Detection.Intersection",
        "Sofa.Component.Collision.Geometry",
        "Sofa.Component.Collision.Response.Contact",
        "Sofa.Component.Constraint.Lagrangian.Correction",
        "Sofa.Component.Constraint.Lagrangian.Model",
        "Sofa.Component.Constraint.Lagrangian.Solver",
        "Sofa.Component.Constraint.Projective",
        "Sofa.Component.IO.Mesh",
        "Sofa.Component.Mapping.Linear",
        "Sofa.Component.Mapping.NonLinear",
        "Sofa.Component.LinearSolver.Direct",
        "Sofa.Component.LinearSolver.Iterative",
        "Sofa.Component.Mass",
        "Sofa.Component.MechanicalLoad",
        "Sofa.Component.ODESolver.Backward",
        "Sofa.Component.SolidMechanics.Spring",
        "Sofa.Component.StateContainer",
        "Sofa.Component.Setting",
        "Sofa.Component.Topology.Container.Constant",
        "Sofa.Component.Topology.Container.Dynamic",
        "Sofa.Component.Visual",
        "Sofa.GL.Component.Rendering2D",
        "Sofa.GL.Component.Rendering3D",
        "Sofa.GUI.Component",
        "Cosserat",
        "MultiThreading",
    ]:
        root.addObject("RequiredPlugin", name=f"plugin_{plugin.replace('.', '_')}", pluginName=plugin)


def _add_linear_solver(parent):
    parent.addObject("EigenSparseLU", name="linear_solver", template="CompressedRowSparseMatrixd")


def _add_shell_base(solver_node, shared=False):
    base_node = solver_node.addChild("shell_base")
    base_positions = _all_rod_base_poses() if shared else [[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]]
    base_indices = list(range(len(base_positions)))
    shell_base_mo = base_node.addObject(
        "MechanicalObject",
        template="Rigid3d",
        name="shell_base_mo",
        position=base_positions,
        showObject=False,
        showIndices=False,
        showObjectScale=RIGID_FRAME_SCALE,
        tags="NoPicking",
    )
    if CLAMP_BASE:
        base_node.addObject(
            "RestShapeSpringsForceField",
            name="shell_base_spring",
            stiffness=CLAMP_STIFFNESS,
            angularStiffness=CLAMP_STIFFNESS,
            external_points=base_indices,
            mstate="@shell_base_mo",
            points=base_indices,
            template="Rigid3d",
        )
    elif _needs_frame_mass():
        base_node.addObject(
            "UniformMass",
            template="Rigid3d",
            name="shell_base_interaction_mass",
            totalMass=_base_interaction_mass_per_rod() * _n_rods(),
            showAxisSizeFactor=0.0,
        )
    return shell_base_mo


def _add_rod_base(rod_node, rod_index, common_base_mo=None):
    base_node = rod_node.addChild("base")
    base_mo = base_node.addObject(
        "MechanicalObject",
        template="Rigid3d",
        name="base_mo",
        position=[_rod_frame_positions(rod_index)[0]],
        showObject="1" if SHOW_RIGID_FRAMES else "0",
        showIndices=False,
        showObjectScale=RIGID_FRAME_SCALE,
    )
    if common_base_mo is not None:
        base_node.addObject(
            "RigidMapping",
            template="Rigid3d,Rigid3d",
            name="shell_base_mapping",
            input=common_base_mo.getLinkPath(),
            output=base_mo.getLinkPath(),
            globalToLocalCoords=True,
        )
    if CLAMP_BASE and common_base_mo is None:
        base_node.addObject(
            "RestShapeSpringsForceField",
            name="base_spring",
            stiffness=CLAMP_STIFFNESS,
            angularStiffness=CLAMP_STIFFNESS,
            external_points=[0],
            mstate="@base_mo",
            points=[0],
            template="Rigid3d",
        )
    elif _needs_frame_mass():
        base_node.addObject(
            "UniformMass",
            template="Rigid3d",
            name="base_interaction_mass",
            totalMass=_base_interaction_mass_per_rod(),
            showAxisSizeFactor=0.0,
        )
    return base_mo


def _add_floor(root):
    if not FLOOR_ENABLED:
        return None

    floor_node = root.addChild("floor")
    floor_node.addObject(
        "MeshTopology",
        name="floor_topology",
        position=_floor_positions(),
        triangles=_floor_triangles(),
    )
    floor_mo = floor_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="floor_mo",
        position=_floor_positions(),
        showObject=False,
        tags="NoPicking",
    )

    if FLOOR_COLLISION_ENABLED:
        floor_collision_node = floor_node.addChild("collision")
        floor_collision_node.addObject("MeshTopology", src="@../floor_topology")
        floor_collision_node.addObject("MechanicalObject", template="Vec3d", name="floor_collision_mo", src="@../floor_mo")
        floor_collision_node.addObject("TriangleCollisionModel", name="floor_triangle_collision", moving=False, simulated=False)
        if FLOOR_LINE_COLLISION:
            floor_collision_node.addObject("LineCollisionModel", name="floor_line_collision", moving=False, simulated=False)
        if FLOOR_POINT_COLLISION:
            floor_collision_node.addObject("PointCollisionModel", name="floor_point_collision", moving=False, simulated=False)
        floor_collision_node.addObject("IdentityMapping", input="@../floor_mo", output="@floor_collision_mo")

    floor_visual_node = floor_node.addChild("visual")
    floor_visual_node.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        triangles="@../floor_topology.triangles",
        color=FLOOR_COLOR,
    )
    floor_visual_node.addObject("IdentityMapping", input="@../floor_mo", output="@Visual")
    return floor_node


def createScene(root):
    _add_required_plugins(root)
    root.gravity = GRAVITY if _use_sofa_frame_gravity() else [0.0, 0.0, 0.0]
    root.dt = TIME_STEP
    # root.addObject("ViewerSetting", objectPickingMethod="Ray casting")
    root.addObject("BackgroundSetting", color="0.3 0.3 0.3 0")
    if MOUSE_ATTACH_ENABLED:
        root.addObject(
            "AttachBodyButtonSetting",
            button=MOUSE_ATTACH_BUTTON,
            stiffness=MOUSE_ATTACH_STIFFNESS,
            arrowSize=MOUSE_ATTACH_ARROW_SIZE,
        )
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1e-9, maxIterations=500)

    root.addObject("CollisionPipeline", depth=6)
    root.addObject("ParallelBruteForceBroadPhase")
    root.addObject("ParallelBVHNarrowPhase")
    root.addObject(
        "NewProximityIntersection",
        alarmDistance=COLLISION_ALARM_DISTANCE,
        contactDistance=COLLISION_CONTACT_DISTANCE,
    )
    root.addObject(
        "RuleBasedContactManager",
        responseParams=f"mu={COLLISION_FRICTION_COEFFICIENT} stiffness=1000",
        response="FrictionContactConstraint",
        rules="default",
    )
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels showForceFields hideMechanicalMappings",
    )

    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        name="time_integrator",
        firstOrder=FIRST_ORDER_RELAXATION,
        rayleighMass=RAYLEIGH_MASS,
        rayleighStiffness=RAYLEIGH_STIFFNESS,
    )
    _add_linear_solver(solver)
    solver.addObject("GenericConstraintCorrection")

    rod_state_paths = []
    frame_state_paths = []
    base_state_paths = []
    base_frame_pairs = []
    frame_loads = []
    frame_mos = []
    common_base_mo = None
    shared_base_mo = None
    if USE_COMMON_SHELL_BASE and not USE_FRAME0_AS_BASE:
        common_base_mo = _add_shell_base(solver, shared=False)
    elif USE_SHARED_BASE_STATE and not USE_FRAME0_AS_BASE:
        shared_base_mo = _add_shell_base(solver, shared=True)
    for rod in range(_n_rods()):
        rod_node = solver.addChild(f"rod_{rod}_strain")
        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=_rod_dynamic_frame_positions(rod),
            showObject="1" if SHOW_RIGID_FRAMES else "0",
            showIndices=False,
            showObjectScale=RIGID_FRAME_SCALE,
            )
        frame_mos.append(frames_mo)
        base_index = 0
        if USE_FRAME0_AS_BASE:
            base_mo = frames_mo
            if CLAMP_BASE:
                frame_node.addObject(
                    "RestShapeSpringsForceField",
                    name="frame_base_spring",
                    stiffness=CLAMP_STIFFNESS,
                    angularStiffness=CLAMP_STIFFNESS,
                    external_points=[0],
                    mstate="@FramesMO",
                    points=[0],
                        template="Rigid3d",
                )
        else:
            if shared_base_mo is not None:
                base_mo = shared_base_mo
                base_index = rod
            elif common_base_mo is not None and USE_MAPPED_COMMON_BASES:
                base_mo = _add_rod_base(rod_node, rod, common_base_mo)
            else:
                base_mo = common_base_mo if common_base_mo is not None else _add_rod_base(rod_node, rod)
            base_frame_pairs.append((base_mo, frames_mo, base_index))
        base_state_paths.append(base_mo.getLinkPath())
        frame_state_paths.append(frames_mo.getLinkPath())
        if CLAMP_TIP:
            frame_node.addObject(
                "RestShapeSpringsForceField",
                name="frame_tip_spring",
                stiffness=CLAMP_STIFFNESS,
                angularStiffness=CLAMP_STIFFNESS,
                external_points=[_tip_frame_index()],
                mstate="@FramesMO",
                points=[_tip_frame_index()],
                template="Rigid3d",
            )
        if _needs_frame_mass():
            mass_kwargs = {
                "template": "Rigid3d",
                "name": "frame_interaction_mass",
                "showAxisSizeFactor": 0.0,
            }
            if FRAME_INTERACTION_RIGID_INERTIA:
                mass_kwargs["vertexMass"] = _frame_interaction_vertex_mass()
            else:
                mass_kwargs["totalMass"] = _frame_interaction_mass_per_rod()
            frame_node.addObject("UniformMass", **mass_kwargs)
        _add_rod_collision(frame_node, frames_mo, rod)

        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)],
            tags="NoPicking",
        )
        rod_state_paths.append(rod_mo.getLinkPath())
        frames_to_strain_kwargs = dict(
            curv_abs_input=_curv_abs(),
            curv_abs_output=_curv_abs_frames(),
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            baseIndex=base_index,
            output=rod_mo.getLinkPath(),
            useExplicitBaseFrame=USE_EXPLICIT_BASE_FRAME,
            debug=0,
            radius=RADIUS_rod,
            color=[0.0, 0.8, 0.25, 0.8],
        )
        if common_base_mo is not None and not USE_FRAME0_AS_BASE and not USE_MAPPED_COMMON_BASES:
            frames_to_strain_kwargs["baseLocalPose"] = _rod_base_pose(rod)
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            **frames_to_strain_kwargs,
        )
        if _use_native_frame_load():
            target = _frame_load_wrench(rod)
            tip_frame_load = frame_node.addObject(
                "ConstantForceField",
                template="Rigid3d",
                name="tip_frame_load",
                indices=[_tip_frame_index()],
                forces=[[0.0] * 6] if _use_load_ramp() else [target],
                showArrowSize=LOAD_SHOW_ARROW_SIZE,
            )
            frame_loads.append((tip_frame_load, target))

    shell_q = solver.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=_shell_q_rest_positions(),
        tags="NoPicking",
    )
    shell_q.addObject(
        "StrainAssemblyMapping",
        input=" ".join(rod_state_paths),
        output=shell_q_mo.getLinkPath(),
    )
    dynamic_base_state_paths = (
        [shared_base_mo.getLinkPath()] if shared_base_mo is not None else base_state_paths
    )

    shell_force_kwargs = dict(
        template="Vec6d",
        name="shell_force",
        nRods=_n_rods(),
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=RADIUS,
        geometryMode=SHELL_GEOMETRY,
        width=SHELL_WIDTH,
        basePositions=CUSTOM_BASE_POSITIONS,
        closed=_effective_shell_closed(),
        youngModulus=_shell_young_modulus(),
        poissonRatio=SHELL_POISSON_RATIO,
        shellThickness=SHELL_THICKNESS,
        shearCorrection=SHELL_SHEAR_CORRECTION,
        drillingCorrection=SHELL_DRILLING_CORRECTION,
        useEnergyGradientResidual=SHELL_ENERGY_GRADIENT_RESIDUAL,
        useGeometricStiffness=SHELL_GEOMETRIC_STIFFNESS,
        cacheTangentOnForce=CACHE_TANGENT_ON_FORCE,
        parallelAssembly=PARALLEL_SHELL_ASSEMBLY,
        parallelAssemblyThreads=PARALLEL_ASSEMBLY_THREADS,
        parallelAssemblyMinGaussPoints=PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS,
        drawStrainEnergy=SHELL_FORCEFIELD_COLOR_ENABLED,
        drawColorQuantity=SHELL_FORCEFIELD_COLOR_QUANTITY,
        drawAutoRange=SHELL_FORCEFIELD_COLOR_AUTO_RANGE,
        drawEnergyMin=SHELL_FORCEFIELD_COLOR_RANGE[0],
        drawEnergyMax=SHELL_FORCEFIELD_COLOR_RANGE[1],
        drawOverlayAlpha=SHELL_FORCEFIELD_COLOR_ALPHA,
        drawSamplesPerSection=SHELL_FORCEFIELD_COLOR_SAMPLES_PER_SECTION,
        drawSamplesPerStrip=SHELL_FORCEFIELD_COLOR_SAMPLES_PER_STRIP,
        useBaseFrameStatesInAssembly=SHELL_USE_BASE_STATES_IN_ASSEMBLY,
        baseFrameStatesAreIndependent=SHELL_BASE_STATES_ARE_INDEPENDENT,
        assembleBaseFrameForces=SHELL_ASSEMBLE_BASE_FRAME_FORCES,
        assembleBaseFrameTangent=SHELL_ASSEMBLE_BASE_FRAME_TANGENT,
        enableDiagnostics=MODEL_DIAGNOSTICS_ENABLED,
    )
    if SHELL_DYNAMIC_BASE_STATES:
        if common_base_mo is not None and not USE_FRAME0_AS_BASE and not USE_MAPPED_COMMON_BASES:
            shell_force_kwargs["baseFrameStates"] = common_base_mo.getLinkPath()
        else:
            shell_force_kwargs["baseFrameStates"] = " ".join(dynamic_base_state_paths)
    shell_force = shell_q.addObject("ShellHookeLawForceField", **shell_force_kwargs)

    shell_mass_kwargs = dict(
        template="Vec6d",
        name="cosserat_mass",
        nRods=_n_rods(),
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=RADIUS,
        geometryMode=SHELL_GEOMETRY,
        width=SHELL_WIDTH,
        basePositions=CUSTOM_BASE_POSITIONS,
        closed=_effective_shell_closed(),
        density=MASS_DENSITY,
        shellThickness=MASS_THICKNESS,
        drillingAlpha=MASS_DRILLING_ALPHA,
        massScale=_mass_scale(),
        enableConvectiveInertia=CONVECTIVE_INERTIA,
        includeZDot=CONVECTIVE_ZDOT,
        includeAd=CONVECTIVE_AD,
        parallelAssembly=PARALLEL_MASS_ASSEMBLY,
        parallelAssemblyThreads=PARALLEL_ASSEMBLY_THREADS,
        parallelAssemblyMinGaussPoints=PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS,
        useBaseFrameStatesInAssembly=SHELL_USE_BASE_STATES_IN_ASSEMBLY,
        baseFrameStatesAreIndependent=SHELL_BASE_STATES_ARE_INDEPENDENT,
        assembleBaseFrameMass=SHELL_ASSEMBLE_BASE_FRAME_MASS,
        assembleBaseFrameGravity=SHELL_ASSEMBLE_BASE_FRAME_GRAVITY,
    )
    if SHELL_DYNAMIC_BASE_STATES:
        if common_base_mo is not None and not USE_FRAME0_AS_BASE and not USE_MAPPED_COMMON_BASES:
            shell_mass_kwargs["baseFrameStates"] = common_base_mo.getLinkPath()
        else:
            shell_mass_kwargs["baseFrameStates"] = " ".join(dynamic_base_state_paths)
    shell_q.addObject("CosseratMass", **shell_mass_kwargs)

    shell_point_wrench = None
    if _use_shell_point_wrench():
        shell_point_wrench = shell_q.addObject(
            "ShellPointWrenchForceField",
            template="Vec6d",
            name="shell_point_wrench",
            nRods=_n_rods(),
            nSections=N_SECTIONS,
            length=LENGTH,
            radius=RADIUS,
            geometryMode=SHELL_GEOMETRY,
            width=SHELL_WIDTH,
            basePositions=CUSTOM_BASE_POSITIONS,
            closed=_effective_shell_closed(),
            rods=list(range(_n_rods())),
            section=N_SECTIONS - 1,
            xi=1.0,
            force=LOAD_FORCE,
            moment=LOAD_MOMENT,
            momentApplication=LOAD_MOMENT_APPLICATION,
            frame=LOAD_FRAME,
            mode=LOAD_MODE,
            scale=0.0 if _use_load_ramp() else LOAD_SCALE,
            wrenchIsTotal=True,
            useFollowerTangent=LOAD_TANGENT,
            cacheTangentOnForce=CACHE_TANGENT_ON_FORCE and LOAD_TANGENT,
        )

    if _use_load_ramp():
        solver.addObject(
            LoadRampController(
                name="load_ramp_controller",
                frameLoads=frame_loads,
                shellPointWrench=shell_point_wrench,
                targetScale=LOAD_SCALE,
                steps=LOAD_RAMP_STEPS,
            )
        )
    shell_mo = None
    shell_collision_mo = None
    if SHELL_SURFACE_ENABLED:
        shell = solver.addChild("shell_surface")
        shell.addObject("MeshTopology", name="shell_topology", quads=_shell_quads(), triangles=_shell_triangles())
        shell_mo = shell.addObject(
            "MechanicalObject",
            template="Vec3d",
            name="shell_points",
            position=_shell_positions(),
            showObject=False,
            showObjectScale=0.1,
            tags="NoPicking",
        )
        shell_mapping_kwargs = dict(
            template="Rigid3d,Vec3d",
            name="shell_surface_frame_mapping",
            input=" ".join(frame_state_paths),
            output=shell_mo.getLinkPath(),
            samplesPerStrip=SAMPLES_PER_STRIP,
            samplesPerSection=SAMPLES_PER_SECTION,
            useExplicitBaseFrame=USE_EXPLICIT_BASE_FRAME,
            closed=_effective_shell_closed(),
            drawShell=False,
            drawPointSize=0.1,
            color=[0.2, 0.6, 1.0, 0.8],
        )
        if not USE_FRAME0_AS_BASE:
            if common_base_mo is not None and not USE_MAPPED_COMMON_BASES:
                shell_mapping_kwargs["input"] = " ".join(frame_state_paths + [common_base_mo.getLinkPath()])
                shell_mapping_kwargs["baseLocalPoses"] = _base_local_poses()
            else:
                shell_mapping_kwargs["input"] = " ".join(frame_state_paths + dynamic_base_state_paths)
            shell_mapping_kwargs["baseInputOffset"] = _n_rods()
        shell.addObject("CylinderShellFrameMapping", **shell_mapping_kwargs)
        shell_collision = _add_shell_collision(shell, shell_mo)
        shell_collision_mo = shell_collision.shell_collision_points if shell_collision is not None else None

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
        shell_visual.addObject("IdentityMapping", input="@..", output="@.")

    shell_gauss_mo = None
    if MODEL_DIAGNOSTICS_ENABLED and MODEL_DIAGNOSTICS_GAUSS_SURFACE:
        shell_gauss_diag = solver.addChild("shell_gauss_diagnostics")
        shell_gauss_mo = shell_gauss_diag.addObject(
            "MechanicalObject",
            template="Vec3d",
            name="gauss_points",
            position=_shell_positions(),
            showObject=False,
            showObjectScale=0.1,
            tags="NoPicking",
        )
        gauss_mapping_kwargs = dict(
            template="Vec6d,Vec3d",
            name="gauss_surface_mapping",
            input=shell_q_mo.getLinkPath(),
            output=shell_gauss_mo.getLinkPath(),
            nRods=_n_rods(),
            nSections=N_SECTIONS,
            length=LENGTH,
            radius=RADIUS,
            geometryMode=SHELL_GEOMETRY,
            width=SHELL_WIDTH,
            basePositions=CUSTOM_BASE_POSITIONS,
            samplesPerStrip=SAMPLES_PER_STRIP,
            samplesPerSection=SAMPLES_PER_SECTION,
            closed=_effective_shell_closed(),
            drawPoints=False,
            drawPointSize=0.1,
            color=[0.2, 0.6, 1.0, 0.8],
        )
        if SHELL_DYNAMIC_BASE_STATES:
            if common_base_mo is not None and not USE_FRAME0_AS_BASE and not USE_MAPPED_COMMON_BASES:
                gauss_mapping_kwargs["baseFrameStates"] = common_base_mo.getLinkPath()
            else:
                gauss_mapping_kwargs["baseFrameStates"] = " ".join(dynamic_base_state_paths)
        shell_gauss_diag.addObject("ShellGaussPointMapping", **gauss_mapping_kwargs)

    # _add_floor(root)

 
    # sphere = root.addChild("SphereObject")


    sphere = root.addChild('sphere')
    sphere.addObject(
        "VisualStyle",
        displayFlags="showVisualModels hideBehaviorModels showCollisionModels hideMechanicalMappings",
    )
    sphere.addObject('EulerImplicitSolver', firstOrder=False)
    sphere.addObject('CGLinearSolver', template='CompressedRowSparseMatrixd', iterations=100, tolerance=1e-5, threshold=1e-5)

    sphereMO = sphere.addObject(
        'MechanicalObject',
        name='sphereMO',
        template='Rigid3d',
        position=_sphere_rigid_position(),
        showObject=False,
        showObjectScale=0.05,
        showColor="50 1 255 255",
    )
    sphere.addObject('UniformMass', template='Rigid3d', totalMass=0.05)
    if SPHERE_FIXED:
        sphere.addObject("FixedProjectiveConstraint", template="Rigid3d", indices=[0])

    sphere_collision = sphere.addChild("collision")
    sphere_collision_mo = sphere_collision.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="sphere_collision_points",
        position=[[0.0, 0.0, 0.0]],
        showObject=False,
    )
    sphere_collision.addObject(
        'SphereCollisionModel',
        radius=SPHERE_RADIUS,
        group=1,
    )
    sphere_collision.addObject(
        "RigidMapping",
        name="sphere_collision_mapping",
        input=sphereMO.getLinkPath(),
        output=sphere_collision_mo.getLinkPath(),
    )

    sphere.addObject('GenericConstraintCorrection')

    sphere_visual = sphere.addChild("visual")
    sphere_visual.addObject(
        "MeshTopology",
        name="sphere_visual_topology",
        position=_sphere_visual_offsets(),
        triangles=_sphere_visual_triangles(),
    )
    sphere_visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        position=_sphere_visual_offsets(),
        triangles="@sphere_visual_topology.triangles",
        color=SPHERE_VISUAL_COLOR,
        material=(
            "Default Diffuse 1 0.95 0.38 0.18 1 "
            "Ambient 1 0.18 0.06 0.03 1 "
            "Specular 1 0.9 0.55 0.35 1 "
            "Emissive 0 0 0 0 1 Shininess 0 45"
        ),
    )
    sphere_visual.addObject(
        "RigidMapping",
        name="sphere_visual_mapping",
        input=sphereMO.getLinkPath(),
        output="@Visual",
    )

    if MODEL_DIAGNOSTICS_ENABLED:
        solver.addObject(
            ShellModelDiagnosticsController(
                name="shell_model_diagnostics",
                baseFramePairs=base_frame_pairs,
                shellMO=shell_mo,
                shellCollisionMO=shell_collision_mo,
                shellGaussMO=shell_gauss_mo,
                frameMOs=frame_mos,
                sphereMO=sphereMO,
                shellForce=shell_force,
                every=MODEL_DIAGNOSTICS_EVERY,
            )
        )

    return root
