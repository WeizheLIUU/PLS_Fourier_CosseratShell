"""Shared Route-C Cosserat shell scene using the 0-order PCS rod model."""

import math

import Sofa


N_RODS = 8
N_SECTIONS = 8
TRANSVERSE_REFINEMENT = 1


SHELL_GEOMETRY = "custom"
RADIUS = 0.1
RADIUS_rod=0.005
SHELL_CLOSED = False
SHELL_WIDTH = 2.0 * RADIUS
LENGTH = 0.2

WING_LAYOUT_ENABLED = True
WING_LAYOUT_PRESET = "fan"  # options: "gull", "swift", "fan"
WING_ROOT_Y = -0.10
WING_SPAN = 0.28
WING_ROOT_CHORD = LENGTH
WING_TIP_CHORD = 0.42 * LENGTH
WING_LEADING_EDGE_SWEEP = 0.045
WING_DIHEDRAL = 0.012
WING_TAPER_EXPONENT = 0.85
WING_SPAN_DISTRIBUTION_EXPONENT = 1.15
CUSTOM_BASE_POSITIONS = []  # optional manual override [x0,y0,z0,...]
ROD_LENGTHS = []  # optional manual override; use [] to keep generated wing taper


TIME_STEP = 0.01
FIRST_ORDER_RELAXATION = False  # True: stable implicit relaxation; False: second-order dynamics
RAYLEIGH_MASS = 0.05
RAYLEIGH_STIFFNESS = 0.05
SHOW_RIGID_FRAMES =    True
SHOW_ROD_CENTERLINES = True
RIGID_FRAME_SCALE = 0.01
ROD_VISUAL_LINE_WIDTH = 0.01
SAMPLES_PER_STRIP = 2
SAMPLES_PER_SECTION = 2
SHELL_BASE_STATES_ARE_INDEPENDENT = True
CLAMP_BASE = True
CLAMP_STIFFNESS = 1.0e10
CLAMP_ANGULAR_STIFFNESS = 0.001
PASSIVE_BASE_STIFFNESS = 1.0e9
PASSIVE_BASE_ANGULAR_STIFFNESS = 1.0

BASE_FLAP_ENABLED = True
BASE_FLAP_AXIS = "y"
BASE_FLAP_AMPLITUDE_DEG = 60
BASE_FLAP_FREQUENCY = 0.5
BASE_FLAP_PHASE_DEG = 0.0
BASE_FLAP_DIFFERENTIAL_PHASE_DEG = 130
BASE_FLAP_INTERPOLATE_SPAN = True
BASE_FLAP_RODS = "ends"  # options: "all", "ends", or a list like [0, 3]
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

GRAVITY_ENABLED = True
GRAVITY = [0.0, -1, 0]

MASS_DENSITY = 1.0
MASS_THICKNESS = 0.01
MASS_DRILLING_ALPHA = 1
MASS_SCALE = 80.0
PLATE_MASS_SCALE = 1.0
FRAME_INTERACTION_MASS = False
FRAME_INTERACTION_MASS_SCALE = 1.0

SHELL_YOUNG_MODULUS = 2.0e6
PLATE_YOUNG_MODULUS = 5e6
SHELL_POISSON_RATIO = 0.3
SHELL_THICKNESS = 0.01
SHELL_SHEAR_CORRECTION = 5.0 / 6.0
SHELL_DRILLING_CORRECTION = 1
SHELL_ENERGY_GRADIENT_RESIDUAL = True

SHELL_GEOMETRIC_STIFFNESS = True
SHELL_USE_BASE_STATES_IN_ASSEMBLY = SHELL_BASE_STATES_ARE_INDEPENDENT
SHELL_ASSEMBLE_BASE_FRAME_FORCES = False
SHELL_ASSEMBLE_BASE_FRAME_TANGENT = False
SHELL_ASSEMBLE_BASE_FRAME_MASS = False
SHELL_ASSEMBLE_BASE_FRAME_GRAVITY = False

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


def _wing_layout_params():
    preset = WING_LAYOUT_PRESET.lower()
    presets = {
        "gull": {
            "root_y": -0.10,
            "span": 0.28,
            "root_chord": LENGTH,
            "tip_chord": 0.42 * LENGTH,
            "leading_edge_sweep": 0.045,
            "dihedral": 0.012,
            "taper_exponent": 0.85,
            "span_distribution_exponent": 1.15,
        },
        "swift": {
            "root_y": -0.11,
            "span": 0.33,
            "root_chord": 0.90 * LENGTH,
            "tip_chord": 0.22 * LENGTH,
            "leading_edge_sweep": 0.085,
            "dihedral": 0.008,
            "taper_exponent": 1.25,
            "span_distribution_exponent": 1.35,
        },
        "fan": {
            "root_y": -0.09,
            "span": 0.24,
            "root_chord": 1.05 * LENGTH,
            "tip_chord": 0.62 * LENGTH,
            "leading_edge_sweep": 0.020,
            "dihedral": 0.018,
            "taper_exponent": 0.60,
            "span_distribution_exponent": 0.95,
        },
    }
    custom = {
        "root_y": WING_ROOT_Y,
        "span": WING_SPAN,
        "root_chord": WING_ROOT_CHORD,
        "tip_chord": WING_TIP_CHORD,
        "leading_edge_sweep": WING_LEADING_EDGE_SWEEP,
        "dihedral": WING_DIHEDRAL,
        "taper_exponent": WING_TAPER_EXPONENT,
        "span_distribution_exponent": WING_SPAN_DISTRIBUTION_EXPONENT,
    }
    if preset == "custom":
        return custom
    return presets.get(preset, presets["gull"])


def _wing_param(rod_index):
    n_rods = _n_rods()
    if n_rods <= 1:
        return 0.0
    params = _wing_layout_params()
    return (rod_index / (n_rods - 1)) ** params["span_distribution_exponent"]


def _generated_wing_base_positions():
    params = _wing_layout_params()
    positions = []
    for rod in range(_n_rods()):
        t = _wing_param(rod)
        x = params["leading_edge_sweep"] * t * t
        y = params["root_y"] + params["span"] * t
        z = params["dihedral"] * math.sin(0.5 * math.pi * t) ** 2
        positions.extend([x, y, z])
    return positions


def _generated_wing_rod_lengths():
    params = _wing_layout_params()
    lengths = []
    for rod in range(_n_rods()):
        t = _wing_param(rod)
        chord = params["root_chord"] + (params["tip_chord"] - params["root_chord"]) * (t ** params["taper_exponent"])
        lengths.append(max(1.0e-6, chord))
    return lengths


def _rod_lengths():
    n_rods = _n_rods()
    if len(ROD_LENGTHS) == n_rods:
        return [float(v) if float(v) > 1.0e-12 else LENGTH for v in ROD_LENGTHS]
    if WING_LAYOUT_ENABLED and _geometry_mode() == "custom":
        return _generated_wing_rod_lengths()
    return [float(LENGTH) for _ in range(n_rods)]


def _rod_length(rod_index):
    return _rod_lengths()[int(rod_index)]


def _base_positions():
    n_rods = _n_rods()
    if len(CUSTOM_BASE_POSITIONS) >= 3 * n_rods:
        return CUSTOM_BASE_POSITIONS
    if WING_LAYOUT_ENABLED and _geometry_mode() == "custom":
        return _generated_wing_base_positions()
    return CUSTOM_BASE_POSITIONS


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


def _curv_abs(rod_index=None):
    length = LENGTH if rod_index is None else _rod_length(rod_index)
    return [length * i / N_SECTIONS for i in range(N_SECTIONS + 1)]


def _strip_count():
    n_rods = _n_rods()
    return n_rods if _effective_shell_closed() else max(0, n_rods - 1)


def _rod_base_position(rod_index):
    n_rods = _n_rods()
    base_positions = _base_positions()
    if len(base_positions) >= 3 * n_rods:
        i = 3 * rod_index
        return [
            base_positions[i + 0],
            base_positions[i + 1],
            base_positions[i + 2],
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
    length = _rod_length(rod_index)
    return [[x0 + length * i / n_sections, y, z, 0.0, 0.0, 0.0, 1.0] for i in range(n_sections + 1)]


def _axis_vector(axis):
    key = str(axis).lower()
    if key in ("x", "roll"):
        return [1.0, 0.0, 0.0]
    if key in ("z", "yaw"):
        return [0.0, 0.0, 1.0]
    return [0.0, 1.0, 0.0]


def _quat_mul(a, b):
    ax, ay, az, aw = a
    bx, by, bz, bw = b
    return [
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
        aw * bw - ax * bx - ay * by - az * bz,
    ]


def _quat_from_axis_angle(axis, angle):
    vx, vy, vz = _axis_vector(axis)
    half = 0.5 * angle
    s = math.sin(half)
    return [vx * s, vy * s, vz * s, math.cos(half)]


def _flapped_pose(rest_pose, angle):
    rest = [float(v) for v in rest_pose]
    q = _quat_mul(_quat_from_axis_angle(BASE_FLAP_AXIS, angle), rest[3:7])
    return [rest[0], rest[1], rest[2], q[0], q[1], q[2], q[3]]


def _all_rod_frame_positions():
    frames = []
    for rod in range(_n_rods()):
        frames.extend(_rod_frame_positions(rod))
    return frames


def _base_flap_rod_indices():
    n_rods = _n_rods()
    if isinstance(BASE_FLAP_RODS, str):
        mode = BASE_FLAP_RODS.lower()
        if mode == "all":
            return set(range(n_rods))
        if mode == "ends":
            return {0, n_rods - 1}
        return set()
    return {int(i) for i in BASE_FLAP_RODS if 0 <= int(i) < n_rods}


def _base_flap_kinematic_rod_indices():
    n_rods = _n_rods()
    if BASE_FLAP_INTERPOLATE_SPAN and isinstance(BASE_FLAP_RODS, str) and BASE_FLAP_RODS.lower() == "ends":
        return set(range(n_rods))
    return _base_flap_rod_indices()


def _base_flap_phase_deg(rod_index):
    n_rods = _n_rods()
    if BASE_FLAP_INTERPOLATE_SPAN and isinstance(BASE_FLAP_RODS, str) and BASE_FLAP_RODS.lower() == "ends":
        t = 0.0 if n_rods <= 1 else rod_index / (n_rods - 1)
        return t * BASE_FLAP_DIFFERENTIAL_PHASE_DEG

    rods = sorted(_base_flap_rod_indices())
    if len(rods) <= 1:
        return 0.0
    if rod_index == rods[-1]:
        return BASE_FLAP_DIFFERENTIAL_PHASE_DEG
    return 0.0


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


def _frame_interaction_mass_per_rod(rod_index):
    n_rods = _n_rods()
    if n_rods <= 0:
        return 0.0
    rod_area = _rod_length(rod_index) * _cross_section_measure() / n_rods
    return FRAME_INTERACTION_MASS_SCALE * MASS_DENSITY * MASS_THICKNESS * _mass_scale() * rod_area


def _base_interaction_mass_per_rod(rod_index):
    return _frame_interaction_mass_per_rod(rod_index) / max(1, N_SECTIONS + 1)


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


class BaseFlapController(Sofa.Core.Controller):
    def __init__(self, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.base_controls = kwargs.get("baseControls", [])
        self.amplitude = math.radians(float(kwargs["amplitudeDeg"]))
        self.frequency = float(kwargs["frequency"])
        self.phase = math.radians(float(kwargs["phaseDeg"]))
        self.dt = float(kwargs["dt"])
        self.time = 0.0
        self._apply()

    def _apply(self):
        axis = _axis_vector(BASE_FLAP_AXIS)
        omega_t = 2.0 * math.pi * self.frequency * self.time
        for base_mo, frames_mo, rest_pose, phase_deg in self.base_controls:
            phase = self.phase + math.radians(float(phase_deg))
            angle = self.amplitude * math.sin(omega_t + phase)
            angle_dot = self.amplitude * 2.0 * math.pi * self.frequency * math.cos(omega_t + phase)
            velocity = [0.0, 0.0, 0.0, axis[0] * angle_dot, axis[1] * angle_dot, axis[2] * angle_dot]
            pose = _flapped_pose(rest_pose, angle)
            base_mo.position.value = [pose]
            base_mo.rest_position.value = [pose]
            base_mo.velocity.value = [velocity]
            frame_pos = [list(p) for p in frames_mo.position.value]
            frame_rest = [list(p) for p in frames_mo.rest_position.value]
            frame_vel = [list(v) for v in frames_mo.velocity.value]
            if frame_pos:
                frame_pos[0] = pose
                frames_mo.position.value = frame_pos
            if frame_rest:
                frame_rest[0] = pose
                frames_mo.rest_position.value = frame_rest
            if frame_vel:
                frame_vel[0] = velocity
                frames_mo.velocity.value = frame_vel

    def onAnimateBeginEvent(self, event):
        self.time += self.dt
        self._apply()


class BaseFrameDisplaySyncController(Sofa.Core.Controller):
    def __init__(self, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.frame_pairs = kwargs.get("framePairs", [])
        self._sync()

    def _sync(self):
        for base_mo, frames_mo in self.frame_pairs:
            if not len(frames_mo.position.value):
                continue
            base_pose = list(base_mo.position.value[0])
            frame_pos = [list(p) for p in frames_mo.position.value]
            frame_rest = [list(p) for p in frames_mo.rest_position.value]
            frame_vel = [list(v) for v in frames_mo.velocity.value]
            frame_pos[0] = base_pose
            frames_mo.position.value = frame_pos
            if frame_rest:
                frame_rest[0] = base_pose
                frames_mo.rest_position.value = frame_rest
            if frame_vel and len(base_mo.velocity.value):
                frame_vel[0] = list(base_mo.velocity.value[0])
                frames_mo.velocity.value = frame_vel

    def onAnimateEndEvent(self, event):
        self._sync()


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


def _add_required_plugins(root):
    for plugin in [
        "Sofa.Component.AnimationLoop",
        "Sofa.Component.Collision.Detection.Algorithm",
        "Sofa.Component.Collision.Detection.Intersection",
        "Sofa.Component.Collision.Response.Contact",
        "Sofa.Component.Constraint.Lagrangian.Correction",
        "Sofa.Component.Constraint.Lagrangian.Model",
        "Sofa.Component.Constraint.Lagrangian.Solver",
        "Sofa.Component.Constraint.Projective",
        "Sofa.Component.Mapping.Linear",
        "Sofa.Component.LinearSolver.Direct",
        "Sofa.Component.Mass",
        "Sofa.Component.MechanicalLoad",
        "Sofa.Component.ODESolver.Backward",
        "Sofa.Component.SolidMechanics.Spring",
        "Sofa.Component.StateContainer",
        "Sofa.Component.Setting",
        "Sofa.Component.Topology.Container.Constant",
        "Sofa.Component.Visual",
        "Sofa.GL.Component.Rendering3D",
        "Sofa.GUI.Component",
        "Cosserat",
        "MultiThreading",
    ]:
        root.addObject("RequiredPlugin", name=f"plugin_{plugin.replace('.', '_')}", pluginName=plugin)


def _add_linear_solver(parent):
    parent.addObject("EigenSparseLU", name="linear_solver", template="CompressedRowSparseMatrixd")


def createScene(root):
    _add_required_plugins(root)
    root.gravity = GRAVITY if _use_sofa_frame_gravity() else [0.0, 0.0, 0.0]
    root.dt = TIME_STEP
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
    root.addObject("NewProximityIntersection", alarmDistance=3, contactDistance=2)
    root.addObject(
        "RuleBasedContactManager",
        responseParams="mu=0.0 stiffness=1000",
        response="FrictionContactConstraint",
        rules="default",
    )
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels showBehaviorModels hideMechanicalMappings hideCollisionModels",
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
    base_states = []
    base_state_paths = []
    frame_loads = []
    base_flap_controls = []
    base_frame_display_pairs = []
    base_flap_rods = _base_flap_kinematic_rod_indices()
    for rod in range(_n_rods()):
        rod_is_flap_driven = BASE_FLAP_ENABLED and rod in base_flap_rods
        rod_node = solver.addChild(f"rod_{rod}_strain")
        base_node = rod_node.addChild("base")
        base_rest_pose = _rod_frame_positions(rod)[0]
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[base_rest_pose],
            showObject=False,
            showIndices=False,
            showObjectScale=RIGID_FRAME_SCALE,
            tags="NoPicking",
        )
        base_state_paths.append(base_mo.getLinkPath())
        base_states.append(base_mo)
        if CLAMP_BASE and rod_is_flap_driven:
            base_node.addObject("FixedProjectiveConstraint", template="Rigid3d", indices=[0])
        elif CLAMP_BASE:
            base_node.addObject(
                "RestShapeSpringsForceField",
                name="base_spring",
                stiffness=PASSIVE_BASE_STIFFNESS,
                angularStiffness=PASSIVE_BASE_ANGULAR_STIFFNESS,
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
                totalMass=_base_interaction_mass_per_rod(rod),
                showAxisSizeFactor=0.0,
            )

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=_rod_frame_positions(rod),
            showObject="1" if SHOW_RIGID_FRAMES else "0",
            showIndices=False,
            showObjectScale=RIGID_FRAME_SCALE,
        )
        base_frame_display_pairs.append((base_mo, frames_mo))
        if CLAMP_BASE and rod_is_flap_driven:
            frame_node.addObject("FixedProjectiveConstraint", template="Rigid3d", indices=[0])
            base_flap_controls.append((base_mo, frames_mo, base_rest_pose, _base_flap_phase_deg(rod)))
        elif CLAMP_BASE:
            frame_node.addObject(
                "RestShapeSpringsForceField",
                name="frame_base_spring",
                stiffness=PASSIVE_BASE_STIFFNESS,
                angularStiffness=PASSIVE_BASE_ANGULAR_STIFFNESS,
                external_points=[0],
                mstate="@FramesMO",
                points=[0],
                template="Rigid3d",
            )
        if _needs_frame_mass():
            frame_node.addObject(
                "UniformMass",
                template="Rigid3d",
                name="frame_interaction_mass",
                totalMass=_frame_interaction_mass_per_rod(rod),
                showAxisSizeFactor=0.0,
            )

        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)],
            tags="NoPicking",
        )
        rod_state_paths.append(rod_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            curv_abs_input=_curv_abs(rod),
            curv_abs_output=_curv_abs(rod),
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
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
                indices=[N_SECTIONS],
                forces=[[0.0] * 6] if _use_load_ramp() else [target],
                showArrowSize=LOAD_SHOW_ARROW_SIZE,
            )
            frame_loads.append((tip_frame_load, target))

    if BASE_FLAP_ENABLED and CLAMP_BASE and base_flap_controls:
        solver.addObject(
            BaseFlapController(
                name="base_flap_controller",
                baseControls=base_flap_controls,
                amplitudeDeg=BASE_FLAP_AMPLITUDE_DEG,
                frequency=BASE_FLAP_FREQUENCY,
                phaseDeg=BASE_FLAP_PHASE_DEG,
                dt=TIME_STEP,
            )
        )

    if base_frame_display_pairs:
        solver.addObject(
            BaseFrameDisplaySyncController(
                name="base_frame_display_sync",
                framePairs=base_frame_display_pairs,
            )
        )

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

    shell_q.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_force",
        nRods=_n_rods(),
        nSections=N_SECTIONS,
        length=LENGTH,
        rodLengths=_rod_lengths(),
        radius=RADIUS,
        geometryMode=SHELL_GEOMETRY,
        width=SHELL_WIDTH,
        basePositions=_base_positions(),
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
        baseFrameStates=" ".join(base_state_paths),
    )

    shell_q.addObject(
        "CosseratMass",
        template="Vec6d",
        name="cosserat_mass",
        nRods=_n_rods(),
        nSections=N_SECTIONS,
        length=LENGTH,
        rodLengths=_rod_lengths(),
        radius=RADIUS,
        geometryMode=SHELL_GEOMETRY,
        width=SHELL_WIDTH,
        basePositions=_base_positions(),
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
        baseFrameStates=" ".join(base_state_paths),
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
            rodLengths=_rod_lengths(),
            radius=RADIUS,
            geometryMode=SHELL_GEOMETRY,
            width=SHELL_WIDTH,
            basePositions=_base_positions(),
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
    shell = solver.addChild("shell_surface")
    shell.addObject("MeshTopology", name="shell_topology", quads=_shell_quads())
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
        "ShellGaussPointMapping",
        template="Vec6d,Vec3d",
        input=shell_q_mo.getLinkPath(),
        output=shell_mo.getLinkPath(),
        baseFrameStates=" ".join(base_state_paths),
        nRods=_n_rods(),
        nSections=N_SECTIONS,
        length=LENGTH,
        rodLengths=_rod_lengths(),
        radius=RADIUS,
        geometryMode=SHELL_GEOMETRY,
        width=SHELL_WIDTH,
        basePositions=_base_positions(),
        samplesPerStrip=SAMPLES_PER_STRIP,
        samplesPerSection=SAMPLES_PER_SECTION,
        closed=_effective_shell_closed(),
        drawPoints=False,
        drawPointSize=0.1,
        color=[0.2, 0.6, 1.0, 0.8],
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

    return root
