"""Route-C Cosserat shell scene configured as a vine-growing robot tube."""

import math

import Sofa


N_RODS = 6
N_SECTIONS = 16
TRANSVERSE_REFINEMENT = 1

RADIUS = 0.035
RADIUS_rod=0.0035
SHELL_GEOMETRY = "cylinder"
SHELL_CLOSED = True
SHELL_WIDTH = 2.0 * RADIUS
CUSTOM_BASE_POSITIONS = []
VINE_INNER_RADIUS_SCALE = 0.56
VINE_INITIAL_OUTER_LENGTH = 0.14
VINE_FINAL_OUTER_LENGTH = 0.56
VINE_OUTER_LENGTH = VINE_INITIAL_OUTER_LENGTH
VINE_FOLD_LENGTH = 0.16
VINE_FOLD_X_BULGE = 0.055
VINE_INNER_STORED_LENGTH = 0.25
LENGTH = VINE_FINAL_OUTER_LENGTH + VINE_FOLD_LENGTH + VINE_INNER_STORED_LENGTH
GROWTH_CONTROLLER_ENABLED = False
GROWTH_UPDATE_EVERY_STEPS = 1
GROWTH_PROJECT_STORED_FRAMES = True
GROWTH_PROJECT_FOLD_FRAMES = False
VINE_INNER_ANCHOR_STIFFNESS = 2.0e2
VINE_INNER_ANCHOR_ANGULAR_STIFFNESS = 2.0e2
VINE_FOLD_GUIDE_STIFFNESS = 2e1
VINE_FOLD_GUIDE_ANGULAR_STIFFNESS = 2e1
VINE_SURFACE_PRESSURE_ENABLED = False
VINE_SURFACE_PRESSURE = 45.0
VINE_SURFACE_PRESSURE_INCLUDE_FOLD = True
VINE_SURFACE_PRESSURE_USE_TANGENT = True
VINE_SURFACE_PRESSURE_DRAW_SCALE = 0.0
VINE_PRESSURE_DRIVEN_GROWTH = False
VINE_GROWTH_INITIAL_SPEED = 0.0
VINE_GROWTH_EFFECTIVE_MASS = 0.03
VINE_GROWTH_CONTACT_RESISTANCE = 0.015
VINE_GROWTH_VISCOUS_RESISTANCE = 1.8
VINE_GROWTH_MAX_SPEED = 0.12
VINE_PRESSURE_FRONT_LOAD_ENABLED = True
VINE_PRESSURE_FRONT_SHOW_ARROW_SIZE = 0.02
VINE_EXTERNAL_FORCES_ON_GENERATED_ONLY = True

TIME_STEP = 0.01
FIRST_ORDER_RELAXATION = False  # True: stable implicit relaxation; False: second-order dynamics
RAYLEIGH_MASS = 0.1
RAYLEIGH_STIFFNESS = 0.1
SHOW_RIGID_FRAMES = True
SHOW_ROD_CENTERLINES = False
RIGID_FRAME_SCALE = 0.007
ROD_VISUAL_LINE_WIDTH = 0.006
ROD_COLLISION_ENABLED = False
ROD_LINE_COLLISION = True
ROD_SPHERE_COLLISION = True
ROD_COLLISION_RADIUS = RADIUS_rod
ROD_COLLISION_GROUP = 2
SHELL_COLLISION_ENABLED = True
SHELL_TRIANGLE_COLLISION = True
SHELL_LINE_COLLISION = False
SHELL_POINT_COLLISION = True
SHELL_SELF_COLLISION = True
SHELL_POINT_SELF_COLLISION = False
SHELL_COLLISION_GROUP = ROD_COLLISION_GROUP
COLLISION_ALARM_DISTANCE = 0.0032
COLLISION_CONTACT_DISTANCE = 0.001
FLOOR_ENABLED = False
FLOOR_COLLISION_ENABLED = False
FLOOR_Z = -0.08
FLOOR_SIZE = 1.0
FLOOR_COLOR = [0.25, 0.27, 0.30, 1.0]
BASE_NOZZLE_ENABLED = True
BASE_NOZZLE_LENGTH = 0.09
BASE_NOZZLE_RADIUS_SCALE = 1.35
BASE_NOZZLE_COLOR = [0.95, 0.64, 0.20, 1.0]
SAMPLES_PER_STRIP = 2
SAMPLES_PER_SECTION = 3
COLLISION_SAMPLES_PER_STRIP = 1
COLLISION_SAMPLES_PER_SECTION = 1
SHELL_SELF_COLLISION_PATCH_SECTIONS = 4
SHELL_SELF_COLLISION_GROUP_OFFSET = 1000
CLAMP_BASE = True
CLAMP_STIFFNESS = 1.0e10
MOUSE_ATTACH_ENABLED = True
MOUSE_ATTACH_BUTTON = "Left"
MOUSE_ATTACH_STIFFNESS = 300.0
MOUSE_ATTACH_ARROW_SIZE = 0.01

VINE_GROWTH_THRUST = 0.0
LOAD_FORCE = [VINE_GROWTH_THRUST, 0.0, 0.0]
LOAD_MOMENT = [0, 0.0, 0.0]
LOAD_TARGET = "frame"
FRAME_LOAD_BACKEND = "mapping"
LOAD_MOMENT_APPLICATION = "frame_moment"
LOAD_FRAME = "base"
LOAD_MODE = "constant"
LOAD_SCALE = 1.0
LOAD_WRENCH_IS_TOTAL = True
LOAD_SHOW_ARROW_SIZE = 0.02
LOAD_RAMP_STEPS = 200
LOAD_RAMP_PROFILE = "linear"

GRAVITY_ENABLED = True
GRAVITY = [0.0, 0.0, -9.81]

MASS_DENSITY = 1.0
MASS_THICKNESS = 0.01
MASS_DRILLING_ALPHA = 1
MASS_SCALE = 20.0
PLATE_MASS_SCALE = 1.0
FRAME_INTERACTION_MASS = False
FRAME_INTERACTION_MASS_SCALE = 1.0

SHELL_YOUNG_MODULUS = 7.5e3
PLATE_YOUNG_MODULUS = 2.0e4
SHELL_POISSON_RATIO = 0.3
SHELL_THICKNESS = 0.006
SHELL_SHEAR_CORRECTION = 5.0 / 6.0
SHELL_DRILLING_CORRECTION = 1
SHELL_ENERGY_GRADIENT_RESIDUAL = True

SHELL_GEOMETRIC_STIFFNESS = True

CONVECTIVE_INERTIA = True
CONVECTIVE_ZDOT = True
CONVECTIVE_AD = True
LOAD_TANGENT = True
CACHE_TANGENT_ON_FORCE = True
PARALLEL_SHELL_ASSEMBLY = True
PARALLEL_MASS_ASSEMBLY = True
PARALLEL_ASSEMBLY_THREADS = 8
PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS = 64

SHELL_FORCEFIELD_COLOR_ENABLED = True
SHELL_FORCEFIELD_COLOR_QUANTITY = "strainNorm"  # options: "strainNorm", "energyDensity"
SHELL_FORCEFIELD_COLOR_AUTO_RANGE = True
SHELL_FORCEFIELD_COLOR_RANGE = [0.0, 0.5]
SHELL_FORCEFIELD_COLOR_ALPHA = 0.65
SHELL_FORCEFIELD_COLOR_SAMPLES_PER_SECTION = 6
SHELL_FORCEFIELD_COLOR_SAMPLES_PER_STRIP = 6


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


def _clamped_outer_length(outer_length):
    return max(0.0, min(float(outer_length), VINE_FINAL_OUTER_LENGTH))


def _growth_front_frame_index_for_outer(outer_length):
    front_s = _clamped_outer_length(outer_length) + 0.5 * VINE_FOLD_LENGTH
    return max(0, min(N_SECTIONS, int(round(N_SECTIONS * front_s / LENGTH))))


def _growth_front_frame_index():
    return _growth_front_frame_index_for_outer(VINE_OUTER_LENGTH)


def _material_s(frame_index):
    return LENGTH * frame_index / N_SECTIONS


def _fold_frame_indices(outer_length):
    outer = _clamped_outer_length(outer_length)
    fold_end = outer + VINE_FOLD_LENGTH
    return [i for i in range(N_SECTIONS + 1) if outer < _material_s(i) <= fold_end]


def _stored_inner_frame_indices(outer_length):
    fold_end = _clamped_outer_length(outer_length) + VINE_FOLD_LENGTH
    return [i for i in range(N_SECTIONS + 1) if _material_s(i) > fold_end]


def _generated_shell_s_limit(outer_length):
    limit = _clamped_outer_length(outer_length)
    if VINE_SURFACE_PRESSURE_INCLUDE_FOLD:
        limit += VINE_FOLD_LENGTH
    return max(0.0, min(limit, LENGTH))


def _external_force_s_limit():
    if not VINE_EXTERNAL_FORCES_ON_GENERATED_ONLY:
        return LENGTH
    return _generated_shell_s_limit(VINE_OUTER_LENGTH)


def _active_generated_frame_indices():
    if not VINE_EXTERNAL_FORCES_ON_GENERATED_ONLY:
        return list(range(N_SECTIONS + 1))
    s_limit = _external_force_s_limit()
    last = max(0, min(N_SECTIONS, int(math.floor(N_SECTIONS * s_limit / max(1.0e-12, LENGTH)))))
    return list(range(last + 1))


def _shell_quad_indices_until_s(s_limit, samples_per_strip=SAMPLES_PER_STRIP, samples_per_section=SAMPLES_PER_SECTION):
    samples_per_strip = max(1, int(samples_per_strip))
    samples_per_section = max(1, int(samples_per_section))
    axial_count = N_SECTIONS * samples_per_section + 1
    quads_per_strip = (axial_count - 1) * samples_per_strip
    quad_indices = []
    for strip in range(_strip_count()):
        strip_offset = strip * quads_per_strip
        for axial in range(axial_count - 1):
            quad_center_s = LENGTH * (axial + 0.5) / (axial_count - 1)
            if quad_center_s > s_limit:
                continue
            axial_offset = axial * samples_per_strip
            for transverse in range(samples_per_strip):
                quad_indices.append(strip_offset + axial_offset + transverse)
    return quad_indices


def _shell_quads_until_s(s_limit, samples_per_strip=SAMPLES_PER_STRIP, samples_per_section=SAMPLES_PER_SECTION):
    quads = []
    samples_per_strip = max(1, int(samples_per_strip))
    samples_per_section = max(1, int(samples_per_section))
    cross_count = samples_per_strip + 1
    axial_count = N_SECTIONS * samples_per_section + 1
    strip_block = axial_count * cross_count
    for strip in range(_strip_count()):
        base = strip * strip_block
        for axial in range(axial_count - 1):
            quad_center_s = LENGTH * (axial + 0.5) / (axial_count - 1)
            if quad_center_s > s_limit:
                continue
            for j in range(samples_per_strip):
                a = base + axial * cross_count + j
                quads.append([a, a + 1, base + (axial + 1) * cross_count + j + 1, base + (axial + 1) * cross_count + j])
    return quads


def _shell_triangles_until_s(s_limit, samples_per_strip=SAMPLES_PER_STRIP, samples_per_section=SAMPLES_PER_SECTION):
    triangles = []
    for a, b, c, d in _shell_quads_until_s(s_limit, samples_per_strip, samples_per_section):
        triangles.append([a, b, c])
        triangles.append([a, c, d])
        triangles.append([c, b, a])
        triangles.append([d, c, a])
    return triangles


def _active_pressure_quad_indices(outer_length):
    if not VINE_SURFACE_PRESSURE_ENABLED:
        return []
    return _shell_quad_indices_until_s(_generated_shell_s_limit(outer_length))


def _vine_front_cap_area():
    if _geometry_mode() == "cylinder":
        return math.pi * RADIUS * RADIUS
    if _geometry_mode() == "plate":
        return SHELL_WIDTH * SHELL_THICKNESS
    return math.pi * RADIUS * RADIUS


def _vine_pressure_front_total_force():
    if not VINE_PRESSURE_FRONT_LOAD_ENABLED:
        return 0.0
    return max(0.0, VINE_SURFACE_PRESSURE) * _vine_front_cap_area()


def _vine_pressure_front_wrench():
    force_per_rod = _vine_pressure_front_total_force() / max(1, _n_rods())
    return [force_per_rod, 0.0, 0.0, 0.0, 0.0, 0.0]


def _vine_pressure_cap_area():
    if _geometry_mode() == "plate":
        return SHELL_WIDTH * SHELL_THICKNESS
    return math.pi * RADIUS * RADIUS


def _rod_strain_buffer():
    return [[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)]


def _shell_q_buffer():
    return [[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(_n_rods() * N_SECTIONS)]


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


def _dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def _norm(a):
    return math.sqrt(_dot(a, a))


def _normalize(a):
    n = _norm(a)
    if n < 1.0e-14:
        return [1.0, 0.0, 0.0]
    return [a[i] / n for i in range(3)]


def _quat_from_rotation_matrix(R):
    trace = R[0][0] + R[1][1] + R[2][2]
    if trace > 0.0:
        s = math.sqrt(trace + 1.0) * 2.0
        qw = 0.25 * s
        qx = (R[2][1] - R[1][2]) / s
        qy = (R[0][2] - R[2][0]) / s
        qz = (R[1][0] - R[0][1]) / s
    elif R[0][0] > R[1][1] and R[0][0] > R[2][2]:
        s = math.sqrt(1.0 + R[0][0] - R[1][1] - R[2][2]) * 2.0
        qw = (R[2][1] - R[1][2]) / s
        qx = 0.25 * s
        qy = (R[0][1] + R[1][0]) / s
        qz = (R[0][2] + R[2][0]) / s
    elif R[1][1] > R[2][2]:
        s = math.sqrt(1.0 + R[1][1] - R[0][0] - R[2][2]) * 2.0
        qw = (R[0][2] - R[2][0]) / s
        qx = (R[0][1] + R[1][0]) / s
        qy = 0.25 * s
        qz = (R[1][2] + R[2][1]) / s
    else:
        s = math.sqrt(1.0 + R[2][2] - R[0][0] - R[1][1]) * 2.0
        qw = (R[1][0] - R[0][1]) / s
        qx = (R[0][2] + R[2][0]) / s
        qy = (R[1][2] + R[2][1]) / s
        qz = 0.25 * s
    n = math.sqrt(qx * qx + qy * qy + qz * qz + qw * qw)
    return [qx / n, qy / n, qz / n, qw / n]


def _rotation_from_frame_axes(e1, e2, e3):
    return [
        [e1[0], e2[0], e3[0]],
        [e1[1], e2[1], e3[1]],
        [e1[2], e2[2], e3[2]],
    ]


def _rotation_about_axis(axis, angle):
    axis = _normalize(axis)
    x, y, z = axis
    c = math.cos(angle)
    s = math.sin(angle)
    v = 1.0 - c
    return [
        [c + x * x * v, x * y * v - z * s, x * z * v + y * s],
        [y * x * v + z * s, c + y * y * v, y * z * v - x * s],
        [z * x * v - y * s, z * y * v + x * s, c + z * z * v],
    ]


def _rotation_from_x_to_direction(direction, fallback_axis):
    tangent = _normalize(direction)
    c = max(-1.0, min(1.0, tangent[0]))
    if c > 1.0 - 1.0e-12:
        return [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ]
    if c < -1.0 + 1.0e-12:
        return _rotation_about_axis(fallback_axis, math.pi)
    axis = _vec_cross([1.0, 0.0, 0.0], tangent)
    return _rotation_about_axis(axis, math.acos(c))


def _vine_centerline_at_s(s, rod_index, outer_length=None):
    if outer_length is None:
        outer_length = VINE_OUTER_LENGTH
    outer_length = _clamped_outer_length(outer_length)
    phi = 2.0 * math.pi * rod_index / _n_rods()
    er = [0.0, math.cos(phi), math.sin(phi)]
    inner_radius = VINE_INNER_RADIUS_SCALE * RADIUS
    fold_end = outer_length + VINE_FOLD_LENGTH
    radial_drop = RADIUS - inner_radius
    fallback_axis = [0.0, math.sin(phi), -math.cos(phi)]

    if s <= outer_length:
        x = s
        rho = RADIUS
        tangent = [1.0, 0.0, 0.0]
    elif s <= fold_end:
        u = (s - outer_length) / max(1.0e-12, VINE_FOLD_LENGTH)
        theta = math.pi * u
        x = outer_length + VINE_FOLD_X_BULGE * math.sin(theta)
        rho = RADIUS - 0.5 * radial_drop * (1.0 - math.cos(theta))
        dx_ds = VINE_FOLD_X_BULGE * math.pi * math.cos(theta) / max(1.0e-12, VINE_FOLD_LENGTH)
        drho_ds = -0.5 * radial_drop * math.pi * math.sin(theta) / max(1.0e-12, VINE_FOLD_LENGTH)
        tangent = [dx_ds, drho_ds * er[1], drho_ds * er[2]]
    else:
        u = s - fold_end
        x = outer_length - u
        rho = inner_radius
        tangent = [-1.0, 0.0, 0.0]

    position = [x, rho * er[1], rho * er[2]]
    R = _rotation_from_x_to_direction(tangent, fallback_axis)
    q = _quat_from_rotation_matrix(R)
    return position + q


def _vine_reference_frame_at_s(s, rod_index):
    phi = 2.0 * math.pi * rod_index / _n_rods()
    return [s, RADIUS * math.cos(phi), RADIUS * math.sin(phi), 0.0, 0.0, 0.0, 1.0]


def _rod_frame_positions(rod_index, n_sections=None, outer_length=None):
    if n_sections is None:
        n_sections = N_SECTIONS
    return [_vine_centerline_at_s(LENGTH * i / n_sections, rod_index, outer_length) for i in range(n_sections + 1)]


def _rod_reference_frame_positions(rod_index, n_sections=None):
    if n_sections is None:
        n_sections = N_SECTIONS
    return [_vine_reference_frame_at_s(LENGTH * i / n_sections, rod_index) for i in range(n_sections + 1)]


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
    shell_area = _external_force_s_limit() * _cross_section_measure()
    total_mass = MASS_DENSITY * MASS_THICKNESS * _mass_scale() * shell_area
    return FRAME_INTERACTION_MASS_SCALE * total_mass / n_rods


def _base_interaction_mass_per_rod():
    return _frame_interaction_mass_per_rod() / max(1, N_SECTIONS + 1)


def _needs_frame_mass():
    return FRAME_INTERACTION_MASS or _use_sofa_frame_gravity()


def _active_frame_gravity_forces():
    indices = _active_generated_frame_indices()
    if not indices:
        return []
    mass_per_frame = _frame_interaction_mass_per_rod() / len(indices)
    return [[mass_per_frame * GRAVITY[0], mass_per_frame * GRAVITY[1], mass_per_frame * GRAVITY[2], 0.0, 0.0, 0.0] for _ in indices]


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
    return [frame[:3] for frame in _rod_frame_positions(rod_index)]


def _rod_collision_edges():
    return [[i, i + 1] for i in range(N_SECTIONS)]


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


def _base_nozzle_positions():
    points = []
    r = BASE_NOZZLE_RADIUS_SCALE * RADIUS
    for x in [-BASE_NOZZLE_LENGTH, 0.0]:
        for i in range(_n_rods()):
            phi = 2.0 * math.pi * i / _n_rods()
            points.append([x, r * math.cos(phi), r * math.sin(phi)])
    return points


def _base_nozzle_quads():
    quads = []
    n = _n_rods()
    for i in range(n):
        quads.append([i, (i + 1) % n, n + (i + 1) % n, n + i])
    return quads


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
        rigidIndexPerPoint=list(range(N_SECTIONS + 1)),
        globalToLocalCoords=True,
    )
    return collision_node


def _shell_positions(samples_per_strip=SAMPLES_PER_STRIP, samples_per_section=SAMPLES_PER_SECTION):
    points = []
    samples_per_strip = max(1, int(samples_per_strip))
    samples_per_section = max(1, int(samples_per_section))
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
    quads = []
    samples_per_strip = max(1, int(samples_per_strip))
    samples_per_section = max(1, int(samples_per_section))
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
    triangles = []
    for a, b, c, d in _shell_quads(samples_per_strip, samples_per_section):
        triangles.append([a, b, c])
        triangles.append([a, c, d])
        triangles.append([c, b, a])
        triangles.append([d, c, a])
    return triangles


def _shell_grid_index(strip, axial, transverse, samples_per_strip, samples_per_section):
    cross_count = samples_per_strip + 1
    axial_count = N_SECTIONS * samples_per_section + 1
    return strip * axial_count * cross_count + axial * cross_count + transverse


def _shell_collision_patch(start_axial, end_axial, samples_per_strip, samples_per_section, s_limit=None):
    indices = []
    local_by_global = {}
    triangles = []

    def local_index(global_index):
        if global_index not in local_by_global:
            local_by_global[global_index] = len(indices)
            indices.append(global_index)
        return local_by_global[global_index]

    for strip in range(_strip_count()):
        for axial in range(start_axial, end_axial):
            quad_center_s = LENGTH * (axial + 0.5) / max(1, N_SECTIONS * samples_per_section)
            if s_limit is not None and quad_center_s > s_limit:
                continue
            for transverse in range(samples_per_strip):
                a = _shell_grid_index(strip, axial, transverse, samples_per_strip, samples_per_section)
                b = _shell_grid_index(strip, axial, transverse + 1, samples_per_strip, samples_per_section)
                c = _shell_grid_index(strip, axial + 1, transverse + 1, samples_per_strip, samples_per_section)
                d = _shell_grid_index(strip, axial + 1, transverse, samples_per_strip, samples_per_section)
                la = local_index(a)
                lb = local_index(b)
                lc = local_index(c)
                ld = local_index(d)
                triangles.append([la, lb, lc])
                triangles.append([la, lc, ld])
                triangles.append([lc, lb, la])
                triangles.append([ld, lc, la])
    return indices, triangles


def _shell_collision_patch_groups(patch_index):
    base = SHELL_SELF_COLLISION_GROUP_OFFSET
    return [base + patch_index, base + patch_index + 1]


def _add_shell_collision_patch(parent_node, collision_mo, collision_positions, patch_index, start_axial, end_axial, s_limit=None):
    indices, triangles = _shell_collision_patch(
        start_axial,
        end_axial,
        COLLISION_SAMPLES_PER_STRIP,
        COLLISION_SAMPLES_PER_SECTION,
        s_limit,
    )
    if not indices or not triangles:
        return None

    patch_node = parent_node.addChild(f"shell_collision_patch_{patch_index}")
    patch_positions = [collision_positions[i] for i in indices]
    patch_node.addObject(
        "MeshTopology",
        name="topology",
        position=patch_positions,
        triangles=triangles,
    )
    patch_mo = patch_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="points",
        position=patch_positions,
        showObject=False,
        showIndices=False,
    )
    patch_node.addObject(
        "TriangleCollisionModel",
        name="triangle_collision",
        group=_shell_collision_patch_groups(patch_index),
        selfCollision=False,
    )
    patch_node.addObject(
        "SubsetMapping",
        template="Vec3d,Vec3d",
        name="subset_from_shell_collision_points",
        input=collision_mo.getLinkPath(),
        output=patch_mo.getLinkPath(),
        indices=indices,
        resizeToModel=True,
    )
    return patch_node


def _add_shell_frame_collision(parent_node, frame_state_paths):
    if not SHELL_COLLISION_ENABLED:
        return None
    if not frame_state_paths:
        return None
    if not SHELL_TRIANGLE_COLLISION and not SHELL_LINE_COLLISION and not SHELL_POINT_COLLISION:
        return None

    collision_node = parent_node.addChild("shell_frame_collision")
    collision_positions = _shell_positions(COLLISION_SAMPLES_PER_STRIP, COLLISION_SAMPLES_PER_SECTION)
    external_s_limit = _external_force_s_limit()
    collision_quads = _shell_quads_until_s(external_s_limit, COLLISION_SAMPLES_PER_STRIP, COLLISION_SAMPLES_PER_SECTION)
    collision_triangles = _shell_triangles_until_s(external_s_limit, COLLISION_SAMPLES_PER_STRIP, COLLISION_SAMPLES_PER_SECTION)
    collision_node.addObject(
        "MeshTopology",
        name="shell_frame_collision_topology",
        position=collision_positions,
        quads=collision_quads,
        triangles=collision_triangles,
    )
    collision_mo = collision_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_frame_collision_points",
        position=collision_positions,
        showObject=False,
        showIndices=False,
    )
    split_triangle_collision = SHELL_TRIANGLE_COLLISION and SHELL_SELF_COLLISION
    if split_triangle_collision:
        axial_count = N_SECTIONS * max(1, int(COLLISION_SAMPLES_PER_SECTION)) + 1
        patch_axial_samples = max(
            1,
            int(SHELL_SELF_COLLISION_PATCH_SECTIONS) * max(1, int(COLLISION_SAMPLES_PER_SECTION)),
        )
        patch_index = 0
        for start_axial in range(0, axial_count - 1, patch_axial_samples):
            end_axial = min(start_axial + patch_axial_samples, axial_count - 1)
            _add_shell_collision_patch(
                collision_node,
                collision_mo,
                collision_positions,
                patch_index,
                start_axial,
                end_axial,
                external_s_limit,
            )
            patch_index += 1
    elif SHELL_TRIANGLE_COLLISION:
        collision_node.addObject(
            "TriangleCollisionModel",
            name="shell_frame_triangle_collision",
            group=SHELL_COLLISION_GROUP,
            selfCollision=False,
        )
    if SHELL_LINE_COLLISION and not split_triangle_collision:
        collision_node.addObject(
            "LineCollisionModel",
            name="shell_frame_line_collision",
            group=SHELL_COLLISION_GROUP,
            selfCollision=False,
        )
    if SHELL_POINT_COLLISION and not split_triangle_collision:
        collision_node.addObject(
            "PointCollisionModel",
            name="shell_frame_point_collision",
            group=SHELL_COLLISION_GROUP,
            selfCollision=SHELL_POINT_SELF_COLLISION,
        )
    collision_node.addObject(
        "CylinderShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="shell_frame_collision_mapping",
        input=" ".join(frame_state_paths),
        output=collision_mo.getLinkPath(),
        samplesPerStrip=COLLISION_SAMPLES_PER_STRIP,
        samplesPerSection=COLLISION_SAMPLES_PER_SECTION,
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
        "Sofa.Component.LinearSystem",
        "Sofa.Component.Mass",
        "Sofa.Component.MechanicalLoad",
        "Sofa.Component.ODESolver.Backward",
        "Sofa.Component.SolidMechanics.Spring",
        "Sofa.Component.StateContainer",
        "Sofa.Component.Setting",
        "Sofa.Component.Topology.Container.Constant",
        "Sofa.Component.Topology.Container.Dynamic",
        "Sofa.Component.Visual",
        "Sofa.GL.Component.Rendering3D",
        "Sofa.GUI.Component",
        "Cosserat",
        "MultiThreading",
    ]:
        root.addObject("RequiredPlugin", name=f"plugin_{plugin.replace('.', '_')}", pluginName=plugin)


def _add_linear_solver(parent):
    parent.addObject("EigenSparseLU", name="linear_solver", template="CompressedRowSparseMatrixd")


def _add_rod_base(rod_node, rod_index):
    base_node = rod_node.addChild("base")
    base_mo = base_node.addObject(
        "MechanicalObject",
        template="Rigid3d",
        name="base_mo",
        position=[_rod_frame_positions(rod_index)[0]],
        rest_position=[_rod_reference_frame_positions(rod_index)[0]],
        showObject=False,
        showIndices=False,
        showObjectScale=RIGID_FRAME_SCALE,
        tags="NoPicking",
    )
    if CLAMP_BASE:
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
        floor_collision_node.addObject("LineCollisionModel", name="floor_line_collision", moving=False, simulated=False)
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


def _add_base_nozzle(root):
    if not BASE_NOZZLE_ENABLED:
        return None

    nozzle = root.addChild("vine_base_nozzle")
    nozzle.addObject("MeshTopology", name="nozzle_topology", position=_base_nozzle_positions(), quads=_base_nozzle_quads())
    nozzle_mo = nozzle.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="nozzle_points",
        position=_base_nozzle_positions(),
        showObject=False,
        tags="NoPicking",
    )
    nozzle_visual = nozzle.addChild("visual")
    nozzle_visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        quads="@../nozzle_topology.quads",
        color=BASE_NOZZLE_COLOR,
        material=(
            "Default Diffuse 1 0.95 0.64 0.20 1 "
            "Ambient 1 0.20 0.10 0.03 1 "
            "Specular 1 0.9 0.65 0.25 1 "
            "Emissive 0 0 0 0 1 Shininess 0 45"
        ),
    )
    nozzle_visual.addObject("IdentityMapping", input="@../nozzle_points", output="@Visual")
    return nozzle


def createScene(root):
    _add_required_plugins(root)
    root.gravity = [0.0, 0.0, 0.0]
    root.dt = TIME_STEP
    root.addObject("ViewerSetting", objectPickingMethod="Ray casting")
    root.addObject("BackgroundSetting", color="0.3 0.3 0.3 0")
    if MOUSE_ATTACH_ENABLED:
        root.addObject(
            "AttachBodyButtonSetting",
            button=MOUSE_ATTACH_BUTTON,
            stiffness=MOUSE_ATTACH_STIFFNESS,
            arrowSize=MOUSE_ATTACH_ARROW_SIZE,
        )
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1e-6, maxIterations=500)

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
        responseParams="mu=0.0 stiffness=1000",
        response="FrictionContactConstraint",
        rules="default",
    )
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels hideMechanicalMappings",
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

    if VINE_PRESSURE_DRIVEN_GROWTH:
        growth_node = solver.addChild("growth_pressure_state")
        growth_node.addObject(
            "MechanicalObject",
            template="Vec1d",
            name="active_length",
            position=[VINE_INITIAL_OUTER_LENGTH],
            rest_position=[VINE_INITIAL_OUTER_LENGTH],
            velocity=[VINE_GROWTH_INITIAL_SPEED],
            showObject=False,
        )
        growth_node.addObject(
            "UniformMass",
            template="Vec1d",
            name="active_length_mass",
            totalMass=VINE_GROWTH_EFFECTIVE_MASS,
        )
        growth_node.addObject(
            "VineEversionPressureForceField",
            template="Vec1d",
            name="pressure_driven_growth",
            pressure=VINE_SURFACE_PRESSURE,
            radius=RADIUS,
            area=_vine_pressure_cap_area(),
            minLength=VINE_INITIAL_OUTER_LENGTH,
            maxLength=VINE_FINAL_OUTER_LENGTH,
            contactResistance=VINE_GROWTH_CONTACT_RESISTANCE,
            viscousResistance=VINE_GROWTH_VISCOUS_RESISTANCE,
            allowRetraction=False,
            index=0,
        )

    rod_state_paths = []
    frame_state_paths = []
    frame_loads = []
    growth_rods = []
    for rod in range(_n_rods()):
        rod_node = solver.addChild(f"rod_{rod}_strain")
        base_mo = _add_rod_base(rod_node, rod)

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=_rod_frame_positions(rod),
            rest_position=_rod_reference_frame_positions(rod),
            showObject="1" if SHOW_RIGID_FRAMES else "0",
            showIndices=False,
            showObjectScale=RIGID_FRAME_SCALE,
        )
        if VINE_PRESSURE_DRIVEN_GROWTH:
            frame_node.addObject(
                "VineEversionFrameMapping",
                template="Vec1d,Rigid3d",
                name="pressure_growth_to_frames",
                input="@../../growth_pressure_state/active_length",
                output="@FramesMO",
                rodIndex=rod,
                nRods=_n_rods(),
                nSections=N_SECTIONS,
                length=LENGTH,
                radius=RADIUS,
                innerRadiusScale=VINE_INNER_RADIUS_SCALE,
                foldLength=VINE_FOLD_LENGTH,
                foldBulge=VINE_FOLD_X_BULGE,
                minOuterLength=VINE_INITIAL_OUTER_LENGTH,
                maxOuterLength=VINE_FINAL_OUTER_LENGTH,
            )
        frame_state_paths.append(frames_mo.getLinkPath())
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
        if GROWTH_CONTROLLER_ENABLED:
            guide_node = frame_node.addChild("growth_path")
            guide_mo = guide_node.addObject(
                "MechanicalObject",
                template="Rigid3d",
                name="growth_path_guide",
                position=_rod_frame_positions(rod),
                rest_position=_rod_frame_positions(rod),
                showObject=False,
                showIndices=False,
                tags="NoPicking",
            )
            guide_node.addObject(
                "FixedProjectiveConstraint",
                name="fix_growth_path_guide",
                indices=list(range(N_SECTIONS + 1)),
            )
            inner_storage_spring = frame_node.addObject(
                "RestShapeSpringsForceField",
                name="inner_storage_path_spring",
                stiffness=VINE_INNER_ANCHOR_STIFFNESS,
                angularStiffness=VINE_INNER_ANCHOR_ANGULAR_STIFFNESS,
                points=_stored_inner_frame_indices(VINE_OUTER_LENGTH),
                external_points=_stored_inner_frame_indices(VINE_OUTER_LENGTH),
                external_rest_shape=guide_mo.getLinkPath(),
                template="Rigid3d",
            )
            fold_guide_spring = frame_node.addObject(
                "RestShapeSpringsForceField",
                name="eversion_fold_guide_spring",
                stiffness=VINE_FOLD_GUIDE_STIFFNESS,
                angularStiffness=VINE_FOLD_GUIDE_ANGULAR_STIFFNESS,
                points=_fold_frame_indices(VINE_OUTER_LENGTH),
                external_points=_fold_frame_indices(VINE_OUTER_LENGTH),
                external_rest_shape=guide_mo.getLinkPath(),
                template="Rigid3d",
            )
            growth_rods.append((rod, frames_mo, guide_mo, inner_storage_spring, fold_guide_spring))
        if _needs_frame_mass():
            frame_node.addObject(
                "UniformMass",
                template="Rigid3d",
                name="frame_interaction_mass",
                totalMass=_frame_interaction_mass_per_rod(),
                showAxisSizeFactor=0.0,
            )
        if _use_sofa_frame_gravity():
            active_gravity_indices = _active_generated_frame_indices()
            frame_node.addObject(
                "ConstantForceField",
                template="Rigid3d",
                name="generated_frame_gravity",
                indices=active_gravity_indices,
                forces=_active_frame_gravity_forces(),
                showArrowSize=0.0,
            )
        _add_rod_collision(frame_node, frames_mo, rod)

        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=_rod_strain_buffer(),
            rest_position=[],
            tags="NoPicking",
        )
        rod_state_paths.append(rod_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            curv_abs_input=_curv_abs(),
            curv_abs_output=_curv_abs(),
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
            applyRestPosition=True,
            debug=0,
            radius=RADIUS_rod,
            color=[0.0, 0.8, 0.25, 0.8],
        )
        if _use_native_frame_load():
            target = _frame_load_wrench(rod)
            tip_frame_load = frame_node.addObject(
                "ConstantForceField",
                template="Rigid3d",
                name="tip_frame_load",
                indices=[_growth_front_frame_index()],
                forces=[[0.0] * 6] if _use_load_ramp() else [target],
                showArrowSize=LOAD_SHOW_ARROW_SIZE,
            )
            frame_loads.append((tip_frame_load, target))
        if VINE_PRESSURE_FRONT_LOAD_ENABLED:
            frame_node.addObject(
                "VineEversionCapPressureForceField",
                template="Rigid3d",
                name="vine_pressure_cap_load",
                index=_growth_front_frame_index(),
                pressure=VINE_SURFACE_PRESSURE,
                area=_vine_front_cap_area() / max(1, _n_rods()),
                direction=[1.0, 0.0, 0.0],
                followerDirection=False,
            )

    shell_q = solver.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=_shell_q_buffer(),
        rest_position=[],
        tags="NoPicking",
    )
    shell_q.addObject(
        "StrainAssemblyMapping",
        input=" ".join(rod_state_paths),
        output=shell_q_mo.getLinkPath(),
        applyRestPosition=True,
    )

    shell_q.addObject(
        "ShellHookeLawForceField",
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
    )

    shell_q.addObject(
        "CosseratMass",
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
    )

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
    _add_shell_frame_collision(solver, frame_state_paths)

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
    shell.addObject(
        "CylinderShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="shell_surface_frame_mapping",
        input=" ".join(frame_state_paths),
        output=shell_mo.getLinkPath(),
        samplesPerStrip=SAMPLES_PER_STRIP,
        samplesPerSection=SAMPLES_PER_SECTION,
        closed=_effective_shell_closed(),
        drawShell=False,
        drawPointSize=0.1,
        color=[0.2, 0.6, 1.0, 0.8],
    )
    surface_pressure = None
    if VINE_SURFACE_PRESSURE_ENABLED:
        surface_pressure = shell.addObject(
            "SurfacePressureForceField",
            template="Vec3d",
            name="vine_internal_surface_pressure",
            pressure=VINE_SURFACE_PRESSURE,
            quadIndices=_active_pressure_quad_indices(VINE_OUTER_LENGTH),
            triangleIndices=[],
            useTangentStiffness=VINE_SURFACE_PRESSURE_USE_TANGENT,
            drawForceScale=VINE_SURFACE_PRESSURE_DRAW_SCALE,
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
    _add_base_nozzle(root)
    _add_floor(root)

    return root
