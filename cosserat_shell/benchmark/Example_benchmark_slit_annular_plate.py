"""Sze--Liu--Lo Figure 4: slit annular plate under a lifting line load.

The shell is represented by circumferential Cosserat rods distributed over
the radial width.  The common rod bases form one slit edge and are clamped;
the opposite rod endpoints form the loaded slit edge.  This scene uses the
native SOFA frame load and the isotropic six-parameter shell law.
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import json
import math
from pathlib import Path

import numpy as np
import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins


N_RODS = 21                        # 20 radial strips
N_SECTIONS = 20                    # circumferential sections
INNER_RADIUS = 6.0
OUTER_RADIUS = 10.0
LENGTH = OUTER_RADIUS - INNER_RADIUS
# One complete turn with an open material seam.  The coincident seam edges
# remain distinct: one is clamped and the other receives the line load.
SLIT_ANGLE = 2.0 * math.pi
THICKNESS = 0.03
YOUNG_MODULUS = 21.0e6
POISSON_RATIO = 0.0
# Effective six-parameter shell coefficients.  Keep the classical value as
# the baseline; calibration studies override these in a dedicated wrapper.
SHEAR_CORRECTION = 5.0 / 6.0
DRILLING_CORRECTION = 0.70
P_MAX = 0.8                        # force / unit length
LOAD_FACTORS = tuple(round(0.025 * i, 3) for i in range(1, 41))
STEPS_PER_LOAD = 20
DT = 0.01
RAYLEIGH_MASS = 0.5
RAYLEIGH_STIFFNESS = 0.5
OUTPUT = Path(__file__).resolve().parent / "benchmark_outputs/slit_annular_plate"
OUTPUT_JSON = OUTPUT / f"slit_annular_plate_{N_RODS - 1}x{N_SECTIONS}_results.json"
STATIC_RESTART_JSON = None
STATIC_MODE = False
DYNAMIC_RELAXATION_MODE = False
FIRST_ORDER_RELAXATION = False
RELAXATION_MIN_STEPS = 20
RELAXATION_MAX_STEPS = 1000
RELAXATION_SPEED_TOLERANCE = 1.0e-3
RELAXATION_POSITION_TOLERANCE = 1.0e-5
RELAXATION_POSITION_WINDOW = 20
RELAXATION_RAMP_STEPS = 0
VELOCITY_DAMPING = 0.0
RELAXATION_MASS_SCALE = 1.0
STATIC_NEWTON_MAX_ITERATIONS = 40
STATIC_NEWTON_MAX_LINE_SEARCH_ITERATIONS = 8
STATIC_ABSOLUTE_RESIDUAL_TOLERANCE = 1.0e-7
STATIC_RELATIVE_INITIAL_RESIDUAL_TOLERANCE = 1.0e-8
STATIC_MAX_STAGE_RETRIES = 8
STATIC_POSITION_TOLERANCE = 1.0e-7
STATIC_POSITION_STABLE_RETRIES = 2
STATE_TRACE_FILE = None
ENABLE_BENCHMARK_CONTROLLER = True

# Sofa stores the C++ component in the node, but the Python object must also
# remain alive for event callbacks after createScene() returns.
_ACTIVE_BENCHMARK_CONTROLLER = None


def rod_angle(rod):
    return -0.5 * SLIT_ANGLE


def rod_radius(rod):
    return INNER_RADIUS + LENGTH * rod / (N_RODS - 1)


def base_positions():
    values = []
    for rod in range(N_RODS):
        theta = rod_angle(rod)
        radius = rod_radius(rod)
        values.extend((radius * math.cos(theta), radius * math.sin(theta), 0.0))
    return values


def base_rotations():
    values = []
    for rod in range(N_RODS):
        theta = rod_angle(rod)
        c = math.cos(theta)
        s = math.sin(theta)
        # Local x follows the circumferential rod tangent, local y follows
        # the radial strip direction, and local z completes a right-handed
        # frame.  This director convention must match the rod ordering used
        # by ShellHookeLawForceField in the transverse direction.
        values.extend((-s, c, 0.0, c, s, 0.0, 0.0, 0.0, -1.0))
    return values


def rod_frames(rod):
    theta = rod_angle(rod)
    radius = rod_radius(rod)
    return [
        frame_pose(radius, theta + SLIT_ANGLE * section / N_SECTIONS)
        for section in range(N_SECTIONS + 1)
    ]


def frame_pose(radius, theta):
    # Quaternion of the right-handed frame [tangent, radial, -normal].
    # It is Rz(theta + pi/2) followed by a pi rotation about local x.
    half = 0.5 * (theta + 0.5 * math.pi)
    return [
        radius * math.cos(theta), radius * math.sin(theta), 0.0,
        math.cos(half), math.sin(half), 0.0, 0.0,
    ]


def rod_lengths():
    return [rod_radius(rod) * SLIT_ANGLE for rod in range(N_RODS)]


def surface_quads():
    axial_count = N_SECTIONS * 2 + 1
    cross_count = 3
    block_size = axial_count * cross_count
    quads = []
    for strip in range(N_RODS - 1):
        base = strip * block_size
        for axial in range(axial_count - 1):
            for transverse in range(cross_count - 1):
                a = base + axial * cross_count + transverse
                quads.append([a, a + 1, a + cross_count + 1, a + cross_count])
    return quads


def reference_surface_positions():
    axial_count = N_SECTIONS * 2 + 1
    positions = []
    for strip in range(N_RODS - 1):
        left = rod_frames(strip)
        right = rod_frames(strip + 1)
        for axial_sample in range(axial_count):
            section = min(axial_sample // 2, N_SECTIONS - 1)
            alpha = 1.0 if axial_sample == axial_count - 1 else 0.5 * (axial_sample % 2)
            p0 = np.asarray(left[section][:3]) * (1.0 - alpha) + np.asarray(left[section + 1][:3]) * alpha
            p1 = np.asarray(right[section][:3]) * (1.0 - alpha) + np.asarray(right[section + 1][:3]) * alpha
            positions.extend((p0, 0.5 * (p0 + p1), p1))
    return np.asarray(positions, dtype=float).tolist()


def shell_q_reference_positions():
    positions = []
    for rod in range(N_RODS):
        reference_strain = [0.0, 0.0, -1.0 / rod_radius(rod), 1.0, 0.0, 0.0]
        positions.extend([reference_strain[:] for _ in range(N_SECTIONS)])
    return positions


def load_value(factor, rod):
    radial_step = LENGTH / (N_RODS - 1)
    weight = 0.5 if rod in (0, N_RODS - 1) else 1.0
    return [0.0, 0.0, factor * P_MAX * radial_step * weight, 0.0, 0.0, 0.0]


class SlitAnnularResult(Sofa.Core.Controller):
    def __init__(self, free_edges, load_fields, surface_state, shell_forcefield, shell_q, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.listening.value = True
        self.free_edges = free_edges
        self.load_fields = load_fields
        self.surface_state = surface_state
        self.shell_forcefield = shell_forcefield
        self.shell_q = shell_q
        self.step = 0
        self.stage = 0
        self.rows = []
        self.initial_reported = False

    def onSimulationInitDoneEvent(self, _event):
        # StrainAssemblyMapping computes the actual curved reference strain
        # after the scene is initialized.  Use that state as the material rest
        # state; the placeholder zero strain must not become the benchmark
        # reference for a curved annular plate.
        mapped_reference = [list(value) for value in self.shell_q.position.value]
        print(
            "[figure4-check] mapped_reference_first=%s mapped_reference_norm=%.12e"
            % (
                mapped_reference[0] if mapped_reference else [],
                max((np.linalg.norm(value) for value in mapped_reference), default=0.0),
            )
        )

    def onAnimateBeginEvent(self, _event):
        if not self.initial_reported:
            print(
                "[figure4-check] sweep_deg=%.6f seam_gap_deg=%.6f "
                "base_inner=(%.6f, %.6f, %.6f) tip_inner=(%.6f, %.6f, %.6f)"
                % (
                    SLIT_ANGLE * 180.0 / math.pi,
                    (2.0 * math.pi - SLIT_ANGLE) * 180.0 / math.pi,
                    *rod_frames(0)[0][:3],
                    *rod_frames(0)[-1][:3],
                )
            )
            print(
                "[figure4-check] radii=%s sections=%d radial_strips=%d "
                "initial_last_energy=%s"
                % (
                    [round(rod_radius(i), 6) for i in range(N_RODS)],
                    N_SECTIONS,
                    N_RODS - 1,
                    self.shell_forcefield.lastEnergy.value,
                )
            )
            self.initial_reported = True
        factor = LOAD_FACTORS[min(self.stage, len(LOAD_FACTORS) - 1)]
        for rod, load_field in enumerate(self.load_fields):
            load_field.forces.value = [load_value(factor, rod)]
        self.step += 1

    def onAnimateEndEvent(self, _event):
        if self.step % STEPS_PER_LOAD != 0:
            return
        factor = LOAD_FACTORS[self.stage]
        inner_tip = np.asarray(self.free_edges[0].position.value, dtype=float)[-1]
        outer_tip = np.asarray(self.free_edges[-1].position.value, dtype=float)[-1]
        inner_velocity = np.asarray(self.free_edges[0].velocity.value, dtype=float)[-1]
        outer_velocity = np.asarray(self.free_edges[-1].velocity.value, dtype=float)[-1]
        self.rows.append({
            "load_factor": factor,
            "wa": float(inner_tip[2]),
            "wb": float(outer_tip[2]),
            "endpoint_speed": float(max(np.linalg.norm(inner_velocity[:3]), np.linalg.norm(outer_velocity[:3]))),
        })
        self.stage += 1
        if self.stage < len(LOAD_FACTORS):
            return
        OUTPUT.mkdir(parents=True, exist_ok=True)
        payload = {
            "benchmark": "Sze-Liu-Lo Figure 4",
            "mesh": {"radial_strips": N_RODS - 1, "circumferential_sections": N_SECTIONS},
            "parameters": {
                "inner_radius": INNER_RADIUS,
                "outer_radius": OUTER_RADIUS,
                "thickness": THICKNESS,
                "young_modulus": YOUNG_MODULUS,
                "poisson_ratio": POISSON_RATIO,
                "shear_correction": SHEAR_CORRECTION,
                "drilling_correction": DRILLING_CORRECTION,
                "p_max": P_MAX,
            },
            "rows": self.rows,
            "final_surface_xyz": np.asarray(self.surface_state.position.value, dtype=float).tolist(),
        }
        OUTPUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(f"[slit-annular-benchmark] wrote {OUTPUT_JSON}")
        self.step = -10**9


class StaticSlitAnnularResult(Sofa.Core.Controller):
    """Apply one load level per StaticSolver call and store its equilibrium."""

    def __init__(self, free_edges, load_fields, surface_state, newton_solver, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.listening.value = True
        self.free_edges = free_edges
        self.load_fields = load_fields
        self.surface_state = surface_state
        self.newton_solver = newton_solver
        self.stage = 0
        self.attempts_at_stage = 0
        self.rows = []
        self.written = False
        self.previous_endpoint_positions = None
        self.position_stable_retries = 0
        self.last_position_increment = float("inf")
        if STATIC_RESTART_JSON and Path(STATIC_RESTART_JSON).exists():
            restart = json.loads(Path(STATIC_RESTART_JSON).read_text(encoding="utf-8"))
            requested = restart.get("requested_load_factors", [])
            if requested == list(LOAD_FACTORS)[:len(requested)]:
                self.rows = restart.get("rows", [])
                self.stage = len(self.rows)
                self.written = bool(restart.get("complete", False)) and self.stage >= len(LOAD_FACTORS)
                self.previous_endpoint_positions = restart.get("previous_endpoint_positions")
                self.position_stable_retries = int(restart.get("position_stable_retries", 0))
                self.last_position_increment = float(restart.get("last_position_increment", float("inf")))
                print(
                    "[slit-annular-static-benchmark] resumed %d accepted load levels"
                    % self.stage
                )

    def write_results(self, complete):
        """Persist every accepted continuation state, not only the last one."""
        OUTPUT.mkdir(parents=True, exist_ok=True)
        payload = {
            "benchmark": "Sze-Liu-Lo Figure 4 static",
            "solver": "StaticSolver + NewtonRaphsonSolver",
            "complete": complete,
            "requested_load_factors": list(LOAD_FACTORS),
            "mesh": {"radial_strips": N_RODS - 1, "circumferential_sections": N_SECTIONS},
            "parameters": {
                "inner_radius": INNER_RADIUS,
                "outer_radius": OUTER_RADIUS,
                "thickness": THICKNESS,
                "young_modulus": YOUNG_MODULUS,
                "poisson_ratio": POISSON_RATIO,
                "shear_correction": SHEAR_CORRECTION,
                "drilling_correction": DRILLING_CORRECTION,
                "p_max": P_MAX,
            },
            "rows": self.rows,
            "final_surface_xyz": np.asarray(self.surface_state.position.value, dtype=float).tolist(),
        }
        OUTPUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        self.write_restart(complete)

    def write_restart(self, complete):
        if STATIC_RESTART_JSON:
            restart_payload = {
                "complete": complete,
                "requested_load_factors": list(LOAD_FACTORS),
                "rows": self.rows,
                "frame_positions": [
                    [list(frame) for frame in edge.position.value]
                    for edge in self.free_edges
                ],
                "previous_endpoint_positions": self.previous_endpoint_positions,
                "position_stable_retries": self.position_stable_retries,
                "last_position_increment": self.last_position_increment,
            }
            Path(STATIC_RESTART_JSON).write_text(
                json.dumps(restart_payload, indent=2), encoding="utf-8"
            )

    def onAnimateBeginEvent(self, _event):
        factor = LOAD_FACTORS[min(self.stage, len(LOAD_FACTORS) - 1)]
        for rod, load_field in enumerate(self.load_fields):
            load_field.forces.value = [load_value(factor, rod)]

    def onAnimateEndEvent(self, _event):
        if self.written:
            return
        status = str(self.newton_solver.status.value)
        endpoints = np.concatenate((
            np.asarray(self.free_edges[0].position.value, dtype=float)[-1, :3],
            np.asarray(self.free_edges[-1].position.value, dtype=float)[-1, :3],
        ))
        position_increment = float("inf")
        if self.previous_endpoint_positions is not None:
            position_increment = float(np.max(np.abs(
                endpoints - np.asarray(self.previous_endpoint_positions, dtype=float)
            )))
        self.last_position_increment = position_increment
        self.previous_endpoint_positions = endpoints.tolist()
        position_converged = (
            position_increment <= STATIC_POSITION_TOLERANCE
            and self.position_stable_retries + 1 >= STATIC_POSITION_STABLE_RETRIES
        )
        if position_increment <= STATIC_POSITION_TOLERANCE:
            self.position_stable_retries += 1
        else:
            self.position_stable_retries = 0
        if position_converged:
            status = "ConvergedPositionIncrement"
        if not status.startswith("Converged"):
            self.attempts_at_stage += 1
            # A material-tangent Newton step can need several animation
            # batches at high load. Preserve its updated configuration so a
            # restarted batch continues that same solve instead of resetting.
            self.write_restart(complete=False)
            if self.attempts_at_stage <= STATIC_MAX_STAGE_RETRIES:
                print(
                    "[slit-annular-static-benchmark] retrying load factor %.3f after %s"
                    % (LOAD_FACTORS[self.stage], status)
                )
                return
            raise RuntimeError(
                "Static Newton did not converge at load factor %.3f after %d attempts: %s"
                % (LOAD_FACTORS[self.stage], self.attempts_at_stage, status)
            )
        inner_tip = np.asarray(self.free_edges[0].position.value, dtype=float)[-1]
        outer_tip = np.asarray(self.free_edges[-1].position.value, dtype=float)[-1]
        self.rows.append({
            "load_factor": LOAD_FACTORS[self.stage],
            "wa": float(inner_tip[2]),
            "wb": float(outer_tip[2]),
            "newton_status": status,
            "newton_attempts": self.attempts_at_stage + 1,
            "endpoint_position_increment": position_increment,
        })
        self.stage += 1
        self.attempts_at_stage = 0
        self.previous_endpoint_positions = None
        self.position_stable_retries = 0
        self.write_results(complete=self.stage == len(LOAD_FACTORS))
        if self.stage < len(LOAD_FACTORS):
            return
        print(f"[slit-annular-static-benchmark] wrote {OUTPUT_JSON}")
        self.written = True


class DynamicRelaxationResult(Sofa.Core.Controller):
    """Hold each prescribed load until the endpoint velocity is negligible."""

    def __init__(self, free_edges, load_fields, surface_state, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.listening.value = True
        self.free_edges = free_edges
        self.load_fields = load_fields
        self.surface_state = surface_state
        self.stage = 0
        self.steps_at_stage = 0
        self.rows = []
        self.written = False
        self.position_window = []

    def onAnimateBeginEvent(self, _event):
        factor = LOAD_FACTORS[min(self.stage, len(LOAD_FACTORS) - 1)]
        previous_factor = 0.0 if self.stage == 0 else LOAD_FACTORS[self.stage - 1]
        if RELAXATION_RAMP_STEPS > 0:
            ramp = min(1.0, (self.steps_at_stage + 1) / RELAXATION_RAMP_STEPS)
            ramp = ramp * ramp * (3.0 - 2.0 * ramp)
            factor = previous_factor + (factor - previous_factor) * ramp
        for rod, load_field in enumerate(self.load_fields):
            load_field.forces.value = [load_value(factor, rod)]

    def onAnimateEndEvent(self, _event):
        if self.written:
            return
        self.steps_at_stage += 1
        inner_tip = np.asarray(self.free_edges[0].position.value, dtype=float)[-1]
        outer_tip = np.asarray(self.free_edges[-1].position.value, dtype=float)[-1]
        inner_velocity = np.asarray(self.free_edges[0].velocity.value, dtype=float)[-1]
        outer_velocity = np.asarray(self.free_edges[-1].velocity.value, dtype=float)[-1]
        speed = float(max(np.linalg.norm(inner_velocity[:3]), np.linalg.norm(outer_velocity[:3])))
        self.position_window.append(np.concatenate((inner_tip[:3], outer_tip[:3])))
        if len(self.position_window) > RELAXATION_POSITION_WINDOW:
            self.position_window.pop(0)
        position_increment = float("inf")
        if len(self.position_window) == RELAXATION_POSITION_WINDOW:
            position_increment = float(np.max(np.abs(
                self.position_window[-1] - self.position_window[0]
            )))
        if self.steps_at_stage % 20 == 0:
            print(
                "[slit-annular-dynamic-relaxation] factor=%.3f step=%d speed=%.6e positionWindow=%.6e"
                % (LOAD_FACTORS[self.stage], self.steps_at_stage, speed, position_increment)
            )
        if self.steps_at_stage < RELAXATION_RAMP_STEPS + RELAXATION_MIN_STEPS:
            return
        if position_increment > RELAXATION_POSITION_TOLERANCE:
            if self.steps_at_stage < RELAXATION_MAX_STEPS:
                return
            raise RuntimeError(
                "Dynamic relaxation did not settle at load factor %.3f after %d steps: positionWindow=%.6e"
                % (LOAD_FACTORS[self.stage], self.steps_at_stage, position_increment)
            )
        self.rows.append({
            "load_factor": LOAD_FACTORS[self.stage],
            "wa": float(inner_tip[2]),
            "wb": float(outer_tip[2]),
            "endpoint_speed": speed,
            "position_window_increment": position_increment,
            "relaxation_steps": self.steps_at_stage,
        })
        print(
            "[slit-annular-dynamic-relaxation] settled factor=%.3f in %d steps"
            % (LOAD_FACTORS[self.stage], self.steps_at_stage)
        )
        self.stage += 1
        self.steps_at_stage = 0
        self.position_window = []
        if self.stage < len(LOAD_FACTORS):
            return
        OUTPUT.mkdir(parents=True, exist_ok=True)
        payload = {
            "benchmark": "Sze-Liu-Lo Figure 4 dynamic relaxation",
            "solver": "EulerImplicitSolver second-order",
            "mesh": {"radial_strips": N_RODS - 1, "circumferential_sections": N_SECTIONS},
            "relaxation": {
                "min_steps": RELAXATION_MIN_STEPS,
                "max_steps": RELAXATION_MAX_STEPS,
                "speed_tolerance": RELAXATION_SPEED_TOLERANCE,
                "ramp_steps": RELAXATION_RAMP_STEPS,
                "velocity_damping": VELOCITY_DAMPING,
            },
            "parameters": {
                "inner_radius": INNER_RADIUS,
                "outer_radius": OUTER_RADIUS,
                "thickness": THICKNESS,
                "young_modulus": YOUNG_MODULUS,
                "poisson_ratio": POISSON_RATIO,
                "shear_correction": SHEAR_CORRECTION,
                "drilling_correction": DRILLING_CORRECTION,
                "p_max": P_MAX,
            },
            "rows": self.rows,
            "final_surface_xyz": np.asarray(self.surface_state.position.value, dtype=float).tolist(),
        }
        OUTPUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(f"[slit-annular-dynamic-relaxation] wrote {OUTPUT_JSON}")
        self.written = True


def createScene(root):
    global _ACTIVE_BENCHMARK_CONTROLLER
    add_required_plugins(root)
    root.gravity = [0.0, 0.0, 0.0]
    root.dt = 1.0 if STATIC_MODE else DT
    if STATIC_MODE:
        # StaticSolver is driven by the regular animation loop.  A
        # FreeMotionAnimationLoop would incorrectly build a dynamic free
        # motion/constraint solve around the static Newton iterations.
        root.addObject("DefaultAnimationLoop")
    else:
        root.addObject("FreeMotionAnimationLoop")
        root.addObject("NNCGConstraintSolver", tolerance=1.0e-8, maxIterations=500)
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels hideCollisionModels")

    solver = root.addChild("solver")
    if STATIC_MODE:
        newton_solver = solver.addObject(
            "NewtonRaphsonSolver", name="newton_solver",
            maxNbIterationsNewton=STATIC_NEWTON_MAX_ITERATIONS,
            maxNbIterationsLineSearch=STATIC_NEWTON_MAX_LINE_SEARCH_ITERATIONS,
            absoluteResidualStoppingThreshold=STATIC_ABSOLUTE_RESIDUAL_TOLERANCE,
            relativeInitialStoppingThreshold=STATIC_RELATIVE_INITIAL_RESIDUAL_TOLERANCE,
            relativeSuccessiveStoppingThreshold=-1.0,
            warnWhenDiverge=True,
            warnWhenLineSearchFails=False,
        )
        solver.addObject("StaticSolver", name="static_solver", newtonSolver="@newton_solver")
    else:
        newton_solver = None
        solver.addObject(
            "EulerImplicitSolver",
            firstOrder=FIRST_ORDER_RELAXATION,
            rayleighMass=RAYLEIGH_MASS,
            rayleighStiffness=RAYLEIGH_STIFFNESS,
            vdamping=VELOCITY_DAMPING,
        )
    add_linear_solver(solver)
    if not STATIC_MODE:
        solver.addObject("GenericConstraintCorrection")

    positions = base_positions()
    rotations = base_rotations()
    restart_frames = None
    if STATIC_MODE and STATIC_RESTART_JSON and Path(STATIC_RESTART_JSON).exists():
        restart = json.loads(Path(STATIC_RESTART_JSON).read_text(encoding="utf-8"))
        candidate = restart.get("frame_positions")
        if (
            restart.get("requested_load_factors") == list(LOAD_FACTORS)[:len(restart.get("requested_load_factors", []))]
            and isinstance(candidate, list)
            and len(candidate) == N_RODS
            and all(len(rod) == N_SECTIONS for rod in candidate)
        ):
            restart_frames = candidate
    frame_paths = []
    base_paths = []
    lengths = rod_lengths()
    for rod in range(N_RODS):
        frames = rod_frames(rod)
        rod_node = solver.addChild(f"rod_{rod}")
        base = rod_node.addChild("base")
        base_mo = base.addObject("MechanicalObject", template="Rigid3d", name="base_mo", position=[frames[0]])
        # The physical clamp is the external base input of
        # Frames2StrainCosseratMapping.  Do not also keep a duplicate fixed
        # frame in FramesMO: it is disconnected from the strain mapping and
        # makes the constrained system needlessly singular.
        base.addObject("FixedProjectiveConstraint", template="Rigid3d", indices=[0])
        base_paths.append(base_mo.getLinkPath())

        frame_node = rod_node.addChild("frames")
        frame_mo = frame_node.addObject(
            "MechanicalObject", template="Rigid3d", name="FramesMO",
            position=restart_frames[rod] if restart_frames else frames[1:],
            showObject=True, showObjectScale=0.025,
        )
        frame_paths.append(frame_mo.getLinkPath())
        if rod == 0:
            free_edges = []
            load_fields = []
        free_edges.append(frame_mo)
        initial_load = load_value(LOAD_FACTORS[0], rod) if (STATIC_MODE or DYNAMIC_RELAXATION_MODE) else [0.0] * 6
        load_fields.append(frame_node.addObject(
                "ConstantForceField", template="Rigid3d",
                indices=[N_SECTIONS - 1], forces=[initial_load],
            ))
        if STATE_TRACE_FILE and rod == 0:
            frame_node.addObject(
                "WriteState", name="state_trace", filename=str(STATE_TRACE_FILE),
                time=[0.0], period=DT, writeX=True, writeV=True, writeF=False,
            )

        strain = frame_node.addChild("strain")
        strain_mo = strain.addObject(
            "MechanicalObject", template="Vec6d", name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)],
        )
        strain.addObject(
            "Frames2StrainCosseratMapping",
            input1=frame_mo.getLinkPath(), input2=base_mo.getLinkPath(), output=strain_mo.getLinkPath(),
            useExplicitBaseFrame=False,
            curv_abs_input=[lengths[rod] * section / N_SECTIONS for section in range(N_SECTIONS + 1)],
            curv_abs_output=[lengths[rod] * section / N_SECTIONS for section in range(N_SECTIONS + 1)],
        )

    shell = solver.addChild("shell")
    shell_q = shell.addObject(
        "MechanicalObject", template="Vec6d", name="q",
        position=shell_q_reference_positions(),
    )
    shell.addObject("StrainAssemblyMapping", input=" ".join(
        f"@../rod_{rod}/frames/strain/cosserat_state" for rod in range(N_RODS)
    ), output=shell_q.getLinkPath())
    shell_forcefield = shell.addObject(
        "ShellHookeLawForceField", nRods=N_RODS, nSections=N_SECTIONS, length=sum(lengths) / N_RODS,
        rodLengths=lengths,
        geometryMode="custom", basePositions=positions, baseRotations=rotations,
        closed=False, youngModulus=YOUNG_MODULUS, poissonRatio=POISSON_RATIO,
        shellThickness=THICKNESS, shearCorrection=SHEAR_CORRECTION,
        drillingCorrection=DRILLING_CORRECTION, enableDiagnostics=True,
    )
    if not STATIC_MODE:
        shell.addObject(
            "CosseratMass", nRods=N_RODS, nSections=N_SECTIONS, length=sum(lengths) / N_RODS,
            rodLengths=lengths,
            geometryMode="custom", basePositions=positions, baseRotations=rotations,
            closed=False, density=1.0, shellThickness=THICKNESS, massScale=RELAXATION_MASS_SCALE,
        )

    surface = solver.addChild("surface")
    surface.addObject("MeshTopology", name="surface_topology", quads=surface_quads())
    surface_mo = surface.addObject(
        "MechanicalObject", template="Vec3d", name="points",
        position=reference_surface_positions(), showObject=False, tags="NoPicking",
    )
    surface.addObject(
        "ShellFrameMapping", input=" ".join(frame_paths + base_paths), output=surface_mo.getLinkPath(),
        baseInputOffset=N_RODS, useExplicitBaseFrame=False,
        samplesPerStrip=2, samplesPerSection=2, closed=False,
    )
    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel", template="Vec3d", name="Visual",
        quads="@../surface_topology.quads",
        color=[0.18, 0.55, 0.95, 1.0],
    )
    visual.addObject("IdentityMapping", input=surface_mo.getLinkPath(), output="@Visual")
    if not ENABLE_BENCHMARK_CONTROLLER:
        _ACTIVE_BENCHMARK_CONTROLLER = None
    elif STATIC_MODE:
        # DefaultAnimationLoop dispatches the static solve from this node.
        # Keep the continuation controller in the same subtree so its load
        # update runs before each StaticSolver call.
        _ACTIVE_BENCHMARK_CONTROLLER = StaticSlitAnnularResult(
            free_edges, load_fields, surface_mo, newton_solver,
            name="static_load_continuation", parent=solver, listening=True,
        )
        solver.addObject(_ACTIVE_BENCHMARK_CONTROLLER)
    elif DYNAMIC_RELAXATION_MODE:
        _ACTIVE_BENCHMARK_CONTROLLER = DynamicRelaxationResult(
            free_edges, load_fields, surface_mo,
            name="dynamic_relaxation_continuation", parent=root, listening=True,
        )
        root.addObject(_ACTIVE_BENCHMARK_CONTROLLER)
    else:
        _ACTIVE_BENCHMARK_CONTROLLER = SlitAnnularResult(
            free_edges, load_fields, surface_mo, shell_forcefield, shell_q,
            name="dynamic_load_continuation", parent=root, listening=True,
        )
        root.addObject(_ACTIVE_BENCHMARK_CONTROLLER)
    return root
