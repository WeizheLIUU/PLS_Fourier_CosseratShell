"""Shared Route-C Cosserat shell scene using the 0-order PCS rod model."""

import math
import os

import Sofa

from shell_scene.loads import LoadRampController

from shell_scene.builders import add_required_plugins
from shell_scene.solver import add_linear_solver as add_shared_linear_solver

from shell_scene.options import FRAME_INTERACTION_MASS_ENABLED, FRAME_INTERACTION_MASS_SCALE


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


N_RODS = 16
N_SECTIONS = 10
TRANSVERSE_REFINEMENT = 1

# SI example: a 0.30 m x 0.12 m silicone sheet, 1 mm thick.
RADIUS = 0.2
RADIUS_rod = 0.001
SHELL_GEOMETRY = "plate"
SHELL_CLOSED = False
SHELL_WIDTH = 2.0 * RADIUS
CUSTOM_BASE_POSITIONS = []
LENGTH = 0.5

TIME_STEP = 0.01
FIRST_ORDER_RELAXATION = False  # True: stable implicit relaxation; False: second-order dynamics
RAYLEIGH_MASS = _env_float("COS_SHELL_RAYLEIGH_MASS", 0.02)
RAYLEIGH_STIFFNESS = _env_float("COS_SHELL_RAYLEIGH_STIFFNESS", 0.02)
SHOW_RIGID_FRAMES = False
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
COLLISION_ALARM_DISTANCE = _env_float("COS_SHELL_ALARM_DISTANCE", 0.004)
COLLISION_CONTACT_DISTANCE = _env_float("COS_SHELL_CONTACT_DISTANCE", 0.001)
COLLISION_FRICTION_COEFFICIENT = _env_float("COS_SHELL_COLLISION_MU", 0.0)
FLOOR_ENABLED = False
FLOOR_COLLISION_ENABLED = True
FLOOR_LINE_COLLISION = False
FLOOR_POINT_COLLISION = False
FLOOR_Z = -0.1
FLOOR_SIZE = 0.8
FLOOR_COLOR = [0.25, 0.27, 0.30, 1.0]
SPHERE_POSITION = [_env_float("COS_SHELL_SPHERE_X", 0.35), 0.0, -0.055]
SPHERE_RADIUS = 0.04
SPHERE_VISUAL_RINGS = 12
SPHERE_VISUAL_SEGMENTS = 24
SPHERE_VISUAL_COLOR = [0.95, 0.38, 0.18, 1.0]
SPHERE_FIXED = True
SAMPLES_PER_STRIP = 2
SAMPLES_PER_SECTION = 1
CLAMP_BASE = _env_bool("COS_SHELL_CLAMP_BASE",  False)
CLAMP_TIP = _env_bool("COS_SHELL_CLAMP_TIP", False)
if CLAMP_BASE and CLAMP_TIP:
    raise RuntimeError(
        "Choose one end condition: set COS_SHELL_CLAMP_BASE=0 for a tip-only clamp."
    )
USE_COMMON_SHELL_BASE = _env_bool("COS_SHELL_USE_COMMON_BASE", False)
USE_FRAME0_AS_BASE = _env_bool("COS_SHELL_USE_FRAME0_AS_BASE", False)
USE_SHARED_BASE_STATE = _env_bool(
    "COS_SHELL_USE_SHARED_BASE_STATE",
    False,
)
USE_MAPPED_COMMON_BASES = True
USE_EXPLICIT_BASE_FRAME = _env_bool("COS_SHELL_USE_EXPLICIT_BASE_FRAME", True)
# collision2 exercises free-base contact, so its physical coordinates are the
# shell strain q plus one independent Rigid3d base G_a per rod. Frames remain
# mapped output states for SOFA interaction and collision.
STRAIN_PRIMARY = _env_bool("COS_SHELL_STRAIN_PRIMARY", True)
SHELL_BASE_STATES_ARE_INDEPENDENT = USE_FRAME0_AS_BASE or not USE_COMMON_SHELL_BASE
CLAMP_STIFFNESS = _env_float("COS_SHELL_CLAMP_STIFFNESS", 1.0e10)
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
GRAVITY = [0.0, 0.0, _env_float("COS_SHELL_GRAVITY_Z", -9.81)]

MASS_DENSITY = 1100.0
MASS_THICKNESS = 0.001
MASS_DRILLING_ALPHA = 1
MASS_SCALE = 1.0
PLATE_MASS_SCALE = 1.0
FRAME_INTERACTION_RIGID_INERTIA = _env_bool("COS_FRAME_INTERACTION_RIGID_INERTIA", False)

SHELL_YOUNG_MODULUS = 1.0e6
PLATE_YOUNG_MODULUS = 1.0e6
SHELL_POISSON_RATIO = 0.49
SHELL_THICKNESS = 0.001
SHELL_SHEAR_CORRECTION = 5.0 / 6.0
SHELL_DRILLING_CORRECTION = 0.7
SHELL_CONSTITUTIVE_MODEL = "six_parameter"  # options: "six_parameter", "legacy"
SHELL_CONSISTENT_GRAVITY = _env_bool(
    "COS_SHELL_CONSISTENT_GRAVITY",
    True,
)  # True: shell Gauss gravity; False: no shell gravity

SHELL_DYNAMIC_BASE_STATES = _env_bool("COS_SHELL_DYNAMIC_BASE_STATES", not CLAMP_BASE)
SHELL_USE_BASE_STATES_IN_ASSEMBLY = _env_bool(
    "COS_SHELL_USE_BASE_STATES_IN_ASSEMBLY",
    SHELL_BASE_STATES_ARE_INDEPENDENT and not CLAMP_BASE,
)
SHELL_ASSEMBLE_BASE_FRAME_FORCES = _env_bool(
    "COS_SHELL_ASSEMBLE_BASE_FORCES",
    SHELL_BASE_STATES_ARE_INDEPENDENT and not USE_FRAME0_AS_BASE and not CLAMP_BASE,
)
SHELL_ASSEMBLE_BASE_FRAME_TANGENT = _env_bool(
    "COS_SHELL_ASSEMBLE_BASE_TANGENT",
    SHELL_BASE_STATES_ARE_INDEPENDENT and not USE_FRAME0_AS_BASE and not CLAMP_BASE,
)
SHELL_ASSEMBLE_BASE_FRAME_MASS = _env_bool(
    "COS_SHELL_ASSEMBLE_BASE_MASS",
    SHELL_BASE_STATES_ARE_INDEPENDENT and not USE_FRAME0_AS_BASE and not CLAMP_BASE,
)
LOAD_TANGENT = True
AXIAL_KINEMATIC_SCALE = _env_float("COS_SHELL_AXIAL_KINEMATIC_SCALE", 1.0)
TRANSVERSE_KINEMATIC_SCALE = _env_float("COS_SHELL_TRANSVERSE_KINEMATIC_SCALE", 0.6)
BOUNDARY_DIAGNOSTICS_ENABLED = _env_bool("COS_SHELL_BOUNDARY_DIAGNOSTICS", False)
BOUNDARY_DIAGNOSTICS_EVERY = int(os.environ.get("COS_SHELL_BOUNDARY_DIAGNOSTICS_EVERY", "50"))
BOUNDARY_DIAGNOSTICS_TRACE = _env_bool("COS_SHELL_BOUNDARY_DIAGNOSTICS_TRACE", False)
CONTACT_SYMMETRY_DIAGNOSTICS = _env_bool("COS_SHELL_CONTACT_SYMMETRY_DIAGNOSTICS", False)
CONTACT_SYMMETRY_EVERY = int(os.environ.get("COS_SHELL_CONTACT_SYMMETRY_EVERY", "100"))
DIRECT_FRAME_TEST_FORCE_Z = _env_float("COS_SHELL_DIRECT_FRAME_TEST_FORCE_Z", 0.0)
DIRECT_FRAME_TEST_MODE = os.environ.get(
    "COS_SHELL_DIRECT_FRAME_TEST_MODE", "balanced"
).strip().lower()
DIRECT_FRAME_TEST_SIGMA = _env_float("COS_SHELL_DIRECT_FRAME_TEST_SIGMA", 0.08)
DIRECT_FRAME_TEST_RING_RADIUS = _env_float("COS_SHELL_DIRECT_FRAME_TEST_RING_RADIUS", 0.35)
DIRECT_FRAME_TEST_RING_WIDTH = _env_float("COS_SHELL_DIRECT_FRAME_TEST_RING_WIDTH", 0.08)
SURFACE_MAPPING_TEST_FORCE_Z = _env_float("COS_SHELL_SURFACE_MAPPING_TEST_FORCE_Z", 0.0)


def _n_rods():
    return max(1, int(N_RODS) * max(1, int(TRANSVERSE_REFINEMENT)))


def _has_point_wrench():
    return LOAD_SCALE != 0.0 and any(abs(v) > 0.0 for v in LOAD_FORCE + LOAD_MOMENT)


def _use_load_ramp():
    return _has_point_wrench() and LOAD_RAMP_STEPS > 1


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


def _add_frame_clamp(frame_node, index, name):
    """Apply an exact rigid clamp to one frame of the physical frame state."""
    frame_node.addObject(
        "FixedProjectiveConstraint",
        name=name,
        template="Rigid3d",
        indices=[index],
    )


def _needs_frame_mass():
    return FRAME_INTERACTION_MASS_ENABLED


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


def _shell_positions(samples_per_strip=SAMPLES_PER_STRIP, samples_per_section=SAMPLES_PER_SECTION):
    samples_per_strip = max(1, int(samples_per_strip))
    samples_per_section = max(1, int(samples_per_section))
    points = []
    axial_count = N_SECTIONS * samples_per_section + 1
    for strip in range(_strip_count()):
        left = _rod_frame_positions(strip)
        right = _rod_frame_positions((strip + 1) % _n_rods() if _effective_shell_closed() else strip + 1)
        for axial_sample in range(axial_count):
            section = min(axial_sample // samples_per_section, N_SECTIONS - 1)
            alpha = 1.0 if axial_sample == axial_count - 1 else (axial_sample % samples_per_section) / samples_per_section
            for j in range(samples_per_strip + 1):
                lam = j / samples_per_strip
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


def _shell_quads(samples_per_strip=SAMPLES_PER_STRIP, samples_per_section=SAMPLES_PER_SECTION):
    samples_per_strip = max(1, int(samples_per_strip))
    samples_per_section = max(1, int(samples_per_section))
    quads = []
    cross_count = samples_per_strip + 1
    axial_count = N_SECTIONS * samples_per_section + 1
    strip_block = axial_count * cross_count
    for strip in range(_strip_count()):
        base = strip * strip_block
        for axial in range(axial_count - 1):
            for j in range(samples_per_strip):
                a = base + axial * cross_count + j
                quads.append([a, a + 1, base + (axial + 1) * cross_count + j + 1, base + (axial + 1) * cross_count + j])
    return quads


def _shell_triangles(samples_per_strip=SAMPLES_PER_STRIP, samples_per_section=SAMPLES_PER_SECTION):
    samples_per_strip = max(1, int(samples_per_strip))
    samples_per_section = max(1, int(samples_per_section))
    triangles = []
    cross_count = samples_per_strip + 1
    axial_count = N_SECTIONS * samples_per_section + 1
    strip_block = axial_count * cross_count
    for strip in range(_strip_count()):
        base = strip * strip_block
        for axial in range(axial_count - 1):
            for transverse in range(samples_per_strip):
                a = base + axial * cross_count + transverse
                b = a + 1
                c = base + (axial + 1) * cross_count + transverse + 1
                d = base + (axial + 1) * cross_count + transverse
                # Checkerboard diagonal pattern.  Use the actual patch index
                # so the pattern remains alternating for every mesh size.
                if (strip + axial + transverse) % 2 == 0:
                    cell_triangles = ([a, b, c], [a, c, d])
                else:
                    cell_triangles = ([a, b, d], [b, c, d])
                triangles.extend(cell_triangles)
                if SHELL_DOUBLE_SIDED_TRIANGLES:
                    triangles.extend([triangle[::-1] for triangle in cell_triangles])
    return triangles


def _add_shell_collision(shell_node, frame_mapping_kwargs):
    if not SHELL_COLLISION_ENABLED:
        return None
    if not SHELL_TRIANGLE_COLLISION and not SHELL_LINE_COLLISION and not SHELL_POINT_COLLISION:
        return None

    collision_points = _shell_positions(samples_per_strip=1, samples_per_section=1)
    collision_node = shell_node.addChild("collision")
    collision_node.addObject(
        "MeshTopology",
        name="shell_collision_topology",
        position=collision_points,
        # Keep only the explicit triangles. Passing quads as well would make
        # SOFA split them a second time with its own diagonal convention.
        triangles=_shell_triangles(samples_per_strip=1, samples_per_section=1),
    )
    collision_mo = collision_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_collision_points",
        position=collision_points,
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
    collision_mapping_kwargs = dict(frame_mapping_kwargs)
    collision_mapping_kwargs.update(
        name="shell_frame_collision_mapping",
        output=collision_mo.getLinkPath(),
        samplesPerStrip=1,
        samplesPerSection=1,
    )
    collision_node.addObject("ShellFrameMapping", **collision_mapping_kwargs)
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
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="shell_frame_collision_mapping",
        input=" ".join(frame_state_paths),
        output=collision_mo.getLinkPath(),
        samplesPerStrip=SAMPLES_PER_STRIP,
        samplesPerSection=SAMPLES_PER_SECTION,
        closed=_effective_shell_closed(),
    )
    return collision_node


class BoundaryDiagnostics(Sofa.Core.Controller):
    """Report physical boundary and mapped-shell states without changing mechanics."""

    def __init__(self, base_frame_pairs, frame_mos, shell_q_mo, shell_mass, shell_mo, every, trace=False):
        super().__init__()
        self.base_frame_pairs = base_frame_pairs
        self.frame_mos = frame_mos
        self.shell_q_mo = shell_q_mo
        self.shell_mass = shell_mass
        self.shell_mo = shell_mo
        self.every = max(1, int(every))
        self.trace = bool(trace)
        self.step = 0

    @staticmethod
    def _center(pose):
        # SofaPython3 exposes a Rigid3d pose as [x, y, z, qx, qy, qz, qw].
        return [float(pose[i]) for i in range(3)]

    @staticmethod
    def _mean(points):
        count = max(1, len(points))
        return [sum(point[c] for point in points) / count for c in range(3)]

    def onAnimateEndEvent(self, _event):
        self.step += 1
        if self.step % self.every != 0:
            return
        bases = [self._center(base.position.value[index]) for base, _frames, index in self.base_frame_pairs]
        tips = [self._center(frames.position.value[-1]) for frames in self.frame_mos]
        base_mean = self._mean(bases)
        tip_mean = self._mean(tips)
        base_spread = max(
            (sum((point[c] - base_mean[c]) ** 2 for c in range(3)) ** 0.5 for point in bases),
            default=0.0,
        )
        relative_tip = [tip_mean[c] - base_mean[c] for c in range(3)]
        mapped_mid = [float("nan")] * 3
        if self.shell_mo is not None and len(self.shell_mo.position.value) > 0:
            # The first strip's midpoint is an actual ShellFrameMapping output.
            points = self.shell_mo.position.value
            axial_mid = (N_SECTIONS * SAMPLES_PER_SECTION) // 2
            cross_count = SAMPLES_PER_STRIP + 1
            index = min(len(points) - 1, axial_mid * cross_count + SAMPLES_PER_STRIP // 2)
            mapped_mid = [float(points[index][c]) for c in range(3)]
        q0 = [float("nan")] * 6
        q_last = [float("nan")] * 6
        if self.shell_q_mo is not None and len(self.shell_q_mo.position.value) > 0:
            q0 = [float(value) for value in self.shell_q_mo.position.value[0]]
            q_last = [float(value) for value in self.shell_q_mo.position.value[N_SECTIONS - 1]]
        gravity_norm = float("nan")
        if self.shell_mass is not None and hasattr(self.shell_mass, "lastGravityForce"):
            gravity = self.shell_mass.lastGravityForce.value
            gravity_norm = math.sqrt(sum(float(value) ** 2 for value in gravity))
        # Compare every axial frame with its reflected counterpart.  Removing
        # the instantaneous mean axial translation keeps a free-free test
        # meaningful even when a native external force gives the shell a
        # rigid-body acceleration.
        axial_mid = 0.5 * (base_mean[0] + tip_mean[0])
        mirror_errors = []
        for frames in self.frame_mos:
            poses = frames.position.value
            for frame in range(len(poses) // 2):
                left = self._center(poses[frame])
                right = self._center(poses[-1 - frame])
                mirror_errors.append(
                    math.sqrt(
                        (left[0] + right[0] - 2.0 * axial_mid) ** 2
                        + (left[1] - right[1]) ** 2
                        + (left[2] - right[2]) ** 2
                    )
                )
        axial_mirror_max = max(mirror_errors, default=0.0)
        axial_mirror_rms = math.sqrt(
            sum(error * error for error in mirror_errors) / max(1, len(mirror_errors))
        )
        print(
            "[BoundaryDiagnostics] step=%d base=(%.8g,%.8g,%.8g) "
            "tip=(%.8g,%.8g,%.8g) relativeTip=(%.8g,%.8g,%.8g) "
            "baseSpread=%.8g axialMirrorRms=%.8g axialMirrorMax=%.8g mappedMid=(%.8g,%.8g,%.8g) q0=(%.8g,%.8g,%.8g,%.8g,%.8g,%.8g) qLast=(%.8g,%.8g,%.8g,%.8g,%.8g,%.8g) gravityNorm=%.8g"
            % (
                self.step,
                *base_mean,
                *tip_mean,
                *relative_tip,
                base_spread,
                axial_mirror_rms,
                axial_mirror_max,
                *mapped_mid,
                *q0,
                *q_last,
                gravity_norm,
            )
        )
        if self.trace:
            centers = [
                [self._center(pose) for pose in frames.position.value]
                for frames in self.frame_mos
            ]
            print("[BoundaryFrameTrace] step=%d bases=%r centers=%r" % (self.step, bases, centers))


class ContactSymmetryDiagnostics(Sofa.Core.Controller):
    """Measure center deflection relative to the two material directions."""

    def __init__(self, frame_mos, every):
        super().__init__()
        self.frame_mos = frame_mos
        self.every = max(1, int(every))
        self.step = 0

    @staticmethod
    def _z(pose):
        return float(pose[2])

    def onAnimateEndEvent(self, _event):
        self.step += 1
        if self.step % self.every != 0 or len(self.frame_mos) < 2:
            return

        rod_count = len(self.frame_mos)
        center_rods = [max(0, (rod_count - 1) // 2), min(rod_count - 1, rod_count // 2)]
        center_frame = N_SECTIONS // 2
        z_center = sum(self._z(self.frame_mos[rod].position.value[center_frame]) for rod in center_rods) / len(center_rods)
        z_x_edges = sum(
            self._z(self.frame_mos[rod].position.value[0])
            + self._z(self.frame_mos[rod].position.value[-1])
            for rod in center_rods
        ) / (2.0 * len(center_rods))
        z_y_edges = 0.5 * (
            self._z(self.frame_mos[0].position.value[center_frame])
            + self._z(self.frame_mos[-1].position.value[center_frame])
        )
        wx = z_center - z_x_edges
        wy = z_center - z_y_edges
        ratio = abs(wx) / max(abs(wy), 1.0e-12)
        print(
            "[ContactSymmetry] step=%d axialScale=%.6g transverseScale=%.6g wx=%.8g wy=%.8g absRatio=%.8g"
            % (self.step, AXIAL_KINEMATIC_SCALE, TRANSVERSE_KINEMATIC_SCALE, wx, wy, ratio)
        )


def _add_balanced_direct_frame_loads(frame_nodes, frame_mos):
    """Apply a native, axially mirror-symmetric verification load to FramesMO."""
    if DIRECT_FRAME_TEST_FORCE_Z == 0.0:
        return

    if DIRECT_FRAME_TEST_MODE == "center":
        center_frame = N_SECTIONS // 2
        total_force_per_frame = DIRECT_FRAME_TEST_FORCE_Z / _n_rods()
        for frame_node in frame_nodes:
            frame_node.addObject(
                "ConstantForceField",
                template="Rigid3d",
                name="center_direct_frame_load",
                indices=[center_frame],
                forces=[[0.0, 0.0, total_force_per_frame, 0.0, 0.0, 0.0]],
                showArrowSize=0.0,
            )
        return

    if DIRECT_FRAME_TEST_MODE != "balanced":
        raise ValueError(
            "COS_SHELL_DIRECT_FRAME_TEST_MODE must be 'balanced' or 'center'."
        )

    sigma = max(DIRECT_FRAME_TEST_SIGMA, 1.0e-14)
    ring_radius = max(DIRECT_FRAME_TEST_RING_RADIUS, 0.0)
    ring_width = max(DIRECT_FRAME_TEST_RING_WIDTH, 1.0e-14)
    samples = []
    for rod in range(_n_rods()):
        y = _rod_base_position(rod)[1]
        # FramesMO now explicitly contains both physical boundaries.  Omitting
        # index 0 while retaining index N biases this supposedly symmetric
        # verification load towards the tip.
        first_frame = 0 if USE_EXPLICIT_BASE_FRAME else 1
        for physical_frame in range(first_frame, N_SECTIONS + 1):
            x = LENGTH * physical_frame / N_SECTIONS
            radius = math.sqrt((x - 0.5 * LENGTH) ** 2 + y * y)
            center = math.exp(-0.5 * (radius / sigma) ** 2)
            ring = math.exp(-0.5 * ((radius - ring_radius) / ring_width) ** 2)
            frame_index = physical_frame if USE_EXPLICIT_BASE_FRAME else physical_frame - 1
            samples.append((rod, frame_index, center, ring))

    center_sum = sum(sample[2] for sample in samples)
    ring_sum = sum(sample[3] for sample in samples)
    if center_sum <= 0.0 or ring_sum <= 0.0:
        return

    per_rod = [[] for _ in range(_n_rods())]
    for rod, frame, center, ring in samples:
        force_z = DIRECT_FRAME_TEST_FORCE_Z * (center / center_sum - ring / ring_sum)
        per_rod[rod].append((frame, [0.0, 0.0, force_z, 0.0, 0.0, 0.0]))
    for rod, loads in enumerate(per_rod):
        frame_nodes[rod].addObject(
            "ConstantForceField",
            template="Rigid3d",
            name="balanced_direct_frame_load",
            indices=[frame for frame, _force in loads],
            forces=[force for _frame, force in loads],
            showArrowSize=0.0,
        )


def _add_center_surface_mapping_load(shell_node):
    """Test ShellFrameMapping force transfer without collision constraints."""
    if SURFACE_MAPPING_TEST_FORCE_Z == 0.0:
        return

    axial = (N_SECTIONS * SAMPLES_PER_SECTION) // 2
    cross_count = SAMPLES_PER_STRIP + 1
    strip_block = (N_SECTIONS * SAMPLES_PER_SECTION + 1) * cross_count
    indices = [
        strip * strip_block + axial * cross_count + transverse
        for strip in range(_strip_count())
        for transverse in range(cross_count)
    ]
    if not indices:
        return
    force_z = SURFACE_MAPPING_TEST_FORCE_Z / len(indices)
    shell_node.addObject(
        "ConstantForceField",
        template="Vec3d",
        name="center_surface_mapping_load",
        indices=indices,
        forces=[[0.0, 0.0, force_z] for _ in indices],
        showArrowSize=0.0,
    )


def add_required_plugins(root):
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
            "FixedLagrangianConstraint",
            name="shell_base_clamp",
            template="Rigid3d",
            indices=base_indices,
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
            name="base_fixed_constraint",
            template="Rigid3d",
            stiffness=CLAMP_STIFFNESS,
            angularStiffness=CLAMP_STIFFNESS,
            external_points=[0],
            mstate="@base_mo",
            points=[0],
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


def _add_strain_primary_base(rod_node, rod_index):
    """Create the independent G_a state used by the strain-primary topology."""
    base_node = rod_node.addChild("base")
    base_mo = base_node.addObject(
        "MechanicalObject",
        template="Rigid3d",
        name="base_mo",
        position=[_rod_base_pose(rod_index)],
        showObject="1" if SHOW_RIGID_FRAMES else "0",
        showIndices=False,
        showObjectScale=RIGID_FRAME_SCALE,
    )
    if CLAMP_BASE:
        base_node.addObject(
            "FixedProjectiveConstraint",
            name="base_spring",
            template="Rigid3d",
            indices=[0],
        )
    return base_node, base_mo


def _add_strain_primary_bases(parent_node):
    """Create one Rigid3d state containing one independent base pose per rod."""
    base_node = parent_node.addChild("shell_bases")
    base_mo = base_node.addObject(
        "MechanicalObject",
        template="Rigid3d",
        name="base_mo",
        position=[_rod_base_pose(rod) for rod in range(_n_rods())],
        showObject="1" if SHOW_RIGID_FRAMES else "0",
        showIndices=False,
        showObjectScale=RIGID_FRAME_SCALE,
        tags="NoPicking",
    )
    if CLAMP_BASE:
        base_node.addObject(
            "FixedProjectiveConstraint",
            template="Rigid3d",
            name="base_constraint",
            indices=list(range(_n_rods())),
        )
    return base_node, base_mo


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
    add_required_plugins(root)
    root.gravity = GRAVITY if _use_sofa_frame_gravity() else [0.0, 0.0, 0.0]
    root.dt = TIME_STEP
    # root.addObject("ViewerSetting", objectPickingMethod="Ray casting")
    root.addObject("BackgroundSetting", color="1 1 1 0")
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
    add_shared_linear_solver(solver)
    solver.addObject("GenericConstraintCorrection")

    rod_state_paths = []
    frame_state_paths = []
    base_state_paths = []
    base_frame_pairs = []
    frame_loads = []
    frame_mos = []
    frame_nodes = []
    common_base_mo = None
    shared_base_mo = None
    if USE_COMMON_SHELL_BASE and not USE_FRAME0_AS_BASE:
        common_base_mo = _add_shell_base(solver, shared=False)
    elif USE_SHARED_BASE_STATE and not USE_FRAME0_AS_BASE:
        shared_base_mo = _add_shell_base(solver, shared=True)
    shell_q = None
    shell_q_mo = None
    if STRAIN_PRIMARY:
        shell_q = solver.addChild("shell_q")
        shell_q_mo = shell_q.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="q",
            position=_shell_q_rest_positions(),
            tags="NoPicking",
        )
    for rod in range(_n_rods()):
        rod_node = solver.addChild(f"rod_{rod}_strain")
        if STRAIN_PRIMARY:
            if USE_FRAME0_AS_BASE or common_base_mo is not None or shared_base_mo is not None:
                raise RuntimeError(
                    "COS_SHELL_STRAIN_PRIMARY requires independent per-rod bases; "
                    "disable COS_SHELL_USE_COMMON_BASE and COS_SHELL_USE_SHARED_BASE_STATE"
                )
            base_node, base_mo = _add_strain_primary_base(rod_node, rod)
            base_index = 0
            # The output frame state has the same two parents as in the
            # Cosserat rod tutorials: base supplies G_a and the global shell q
            # supplies this rod's contiguous strain section range.
            frame_node = base_node.addChild("frames")
            frames_mo = frame_node.addObject(
                "MechanicalObject",
                template="Rigid3d",
                name="FramesMO",
                position=_rod_dynamic_frame_positions(rod),
                showObject="1" if SHOW_RIGID_FRAMES else "0",
                showIndices=False,
                showObjectScale=RIGID_FRAME_SCALE,
            )
            frame_node.addObject("UniformMass", template="Rigid3d", totalMass=0.0)
            frame_node.addObject(
                "Strain2RigidCosseratMapping",
                curv_abs_input=_curv_abs(),
                curv_abs_output=_curv_abs_frames(),
                name="strain_to_frames_mapping",
                input1=shell_q_mo.getLinkPath(),
                input2=base_mo.getLinkPath(),
                baseIndex=base_index,
                strainIndexOffset=rod * N_SECTIONS,
                inputUsesPhysicalStrain=True,
                mapConstraints=True,
                output=frames_mo.getLinkPath(),
                debug=0,
                radius=RADIUS_rod,
            )
            base_frame_pairs.append((base_mo, frames_mo, base_index))
            base_state_paths.append(base_mo.getLinkPath())
            frame_state_paths.append(frames_mo.getLinkPath())
        else:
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
            base_index = 0
            if USE_FRAME0_AS_BASE:
                base_mo = frames_mo
                if CLAMP_BASE:
                    _add_frame_clamp(frame_node, 0, "frame_base_clamp")
            elif shared_base_mo is not None:
                base_mo = shared_base_mo
                base_index = rod
            elif common_base_mo is not None and USE_MAPPED_COMMON_BASES:
                base_mo = _add_rod_base(rod_node, rod, common_base_mo)
            else:
                base_mo = common_base_mo if common_base_mo is not None else _add_rod_base(rod_node, rod)
            base_frame_pairs.append((base_mo, frames_mo, base_index))
            base_state_paths.append(base_mo.getLinkPath())
            frame_state_paths.append(frames_mo.getLinkPath())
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
            strain_node.addObject("Frames2StrainCosseratMapping", **frames_to_strain_kwargs)
        frame_mos.append(frames_mo)
        frame_nodes.append(frame_node)
        if CLAMP_TIP and STRAIN_PRIMARY:
            frame_node.addObject(
                "FixedLagrangianConstraint",
                template="Rigid3d",
                name="frame_tip_constraint",
                indices=[_tip_frame_index()],
            )
        elif CLAMP_TIP:
            frame_node.addObject(
                "RestShapeSpringsForceField",
                name="frame_tip_spring",
                template="Rigid3d",
                stiffness=CLAMP_STIFFNESS,
                angularStiffness=CLAMP_STIFFNESS,
                external_points=[_tip_frame_index()],
                mstate="@FramesMO",
                points=[_tip_frame_index()],
            )
        if _needs_frame_mass() and not STRAIN_PRIMARY:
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

    _add_balanced_direct_frame_loads(frame_nodes, frame_mos)

    if not STRAIN_PRIMARY:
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
        useBaseFrameStatesInAssembly=SHELL_USE_BASE_STATES_IN_ASSEMBLY,
        baseFrameStatesAreIndependent=SHELL_BASE_STATES_ARE_INDEPENDENT,
        assembleBaseFrameForces=SHELL_ASSEMBLE_BASE_FRAME_FORCES,
        assembleBaseFrameTangent=SHELL_ASSEMBLE_BASE_FRAME_TANGENT,
        tipClampStiffness=0.0,
        tipClampAngularStiffness=0.0,
    )
    if SHELL_DYNAMIC_BASE_STATES:
        if common_base_mo is not None and not USE_FRAME0_AS_BASE and not USE_MAPPED_COMMON_BASES:
            shell_force_kwargs["baseFrameStates"] = common_base_mo.getLinkPath()
        else:
            shell_force_kwargs["baseFrameStates"] = " ".join(dynamic_base_state_paths)
    if AXIAL_KINEMATIC_SCALE != 1.0:
        shell_force_kwargs["axialKinematicScale"] = AXIAL_KINEMATIC_SCALE
    if TRANSVERSE_KINEMATIC_SCALE != 1.0:
        shell_force_kwargs["transverseKinematicScale"] = TRANSVERSE_KINEMATIC_SCALE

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
        enableDiagnostics=BOUNDARY_DIAGNOSTICS_ENABLED,
        enableConsistentGravity=SHELL_CONSISTENT_GRAVITY,
        useBaseFrameStatesInAssembly=SHELL_USE_BASE_STATES_IN_ASSEMBLY,
        baseFrameStatesAreIndependent=SHELL_BASE_STATES_ARE_INDEPENDENT,
        assembleBaseFrameMass=SHELL_ASSEMBLE_BASE_FRAME_MASS,
    )
    if SHELL_DYNAMIC_BASE_STATES:
        if common_base_mo is not None and not USE_FRAME0_AS_BASE and not USE_MAPPED_COMMON_BASES:
            shell_mass_kwargs["baseFrameStates"] = common_base_mo.getLinkPath()
        else:
            shell_mass_kwargs["baseFrameStates"] = " ".join(dynamic_base_state_paths)
    shell_mass = shell_q.addObject("CosseratMass", **shell_mass_kwargs)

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
            cacheTangentOnForce=LOAD_TANGENT,
        )

    if _use_load_ramp():
        solver.addObject(
            LoadRampController(
                name="load_ramp_controller",
                frameLoads=frame_loads,
                shellPointWrench=shell_point_wrench,
                targetScale=LOAD_SCALE,
                steps=LOAD_RAMP_STEPS,
                profile=LOAD_RAMP_PROFILE,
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
            # The surface MechanicalObject and MeshTopology above are built
            # with the visual sampling resolution.  Keep this mapping at the
            # same resolution; the collision child below intentionally uses
            # one sample per frame patch (two triangles per patch).
            samplesPerStrip=SAMPLES_PER_STRIP,
            samplesPerSection=SAMPLES_PER_SECTION,
            useExplicitBaseFrame=USE_EXPLICIT_BASE_FRAME,
            closed=_effective_shell_closed(),
        )
        if not USE_FRAME0_AS_BASE and not USE_EXPLICIT_BASE_FRAME:
            if common_base_mo is not None and not USE_MAPPED_COMMON_BASES:
                shell_mapping_kwargs["input"] = " ".join(frame_state_paths + [common_base_mo.getLinkPath()])
                shell_mapping_kwargs["baseLocalPoses"] = _base_local_poses()
            else:
                shell_mapping_kwargs["input"] = " ".join(frame_state_paths + dynamic_base_state_paths)
            shell_mapping_kwargs["baseInputOffset"] = _n_rods()
        shell.addObject("ShellFrameMapping", **shell_mapping_kwargs)
        _add_center_surface_mapping_load(shell)
        shell_collision = _add_shell_collision(shell, shell_mapping_kwargs)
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

    # sphere_visual = sphere.addChild("visual")
    # sphere_visual.addObject(
    #     "MeshTopology",
    #     name="sphere_visual_topology",
    #     position=_sphere_visual_offsets(),
    #     triangles=_sphere_visual_triangles(),
    # )
    # sphere_visual.addObject(
    #     "OglModel",
    #     template="Vec3d",
    #     name="Visual",
    #     position=_sphere_visual_offsets(),
    #     triangles="@sphere_visual_topology.triangles",
    #     color=SPHERE_VISUAL_COLOR,
    #     material=(
    #         "Default Diffuse 1 0.95 0.38 0.18 1 "
    #         "Ambient 1 0.18 0.06 0.03 1 "
    #         "Specular 1 0.9 0.55 0.35 1 "
    #         "Emissive 0 0 0 0 1 Shininess 0 45"
    #     ),
    # )
    # sphere_visual.addObject(
    #     "RigidMapping",
    #     name="sphere_visual_mapping",
    #     input=sphereMO.getLinkPath(),
    #     output="@Visual",
    # )

    if BOUNDARY_DIAGNOSTICS_ENABLED:
        solver.addObject(
            BoundaryDiagnostics(
                base_frame_pairs=base_frame_pairs,
                frame_mos=frame_mos,
                shell_q_mo=shell_q_mo,
                shell_mass=shell_mass,
                shell_mo=shell_mo,
                every=BOUNDARY_DIAGNOSTICS_EVERY,
                trace=BOUNDARY_DIAGNOSTICS_TRACE,
            )
        )
    if CONTACT_SYMMETRY_DIAGNOSTICS:
        solver.addObject(ContactSymmetryDiagnostics(frame_mos=frame_mos, every=CONTACT_SYMMETRY_EVERY))

    return root
