"""Sze--Liu--Lo Figure 4 using the collision2 strain-primary shell chain.

This is a controlled counterpart of
``Example_benchmark_slit_annular_plate_shear_calibrated.py``.  Geometry,
material, native SOFA line load, mesh, and static continuation are identical.
Only the generalized-coordinate chain changes from

    frame states -> Frames2Strain -> StrainAssembly -> shell q

to

    shell q + independent base poses -> Strain2Rigid -> frame states.

The annular plate's inner circumferential edge is clamped by fixing every
rod base pose.  The outer circumferential edge receives the same distributed
dead load as the frame-primary reference scene.
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import json
from pathlib import Path

import Sofa

import Example_benchmark_slit_annular_plate as benchmark
from shell_scene.builders import add_linear_solver, add_required_plugins


# Keep these values aligned with the existing calibrated 20 x 20 result.
N_RODS = 21
N_SECTIONS = 20
SHEAR_CORRECTION = 0.1
DRILLING_CORRECTION = 0.70
# Follow the continuation path of the successful frame-primary static study:
# 1.25% increments through the difficult low/mid-load interval, then retain
# the published 2.5% sampling grid through P/Pmax = 1.0.
LOAD_FACTORS = (
    tuple(round(0.0125 * i, 4) for i in range(1, 25))
    + tuple(round(0.025 * i, 4) for i in range(13, 41))
)
OUTPUT = Path(__file__).resolve().parent / "benchmark_outputs/slit_annular_plate"
OUTPUT_JSON = OUTPUT / "slit_annular_plate_collision2_shear010_fine_20x20_results.json"
RESTART_JSON = OUTPUT / "slit_annular_plate_collision2_shear010_fine_20x20_restart.json"
ENERGY_PROBE_PATH = None

STATIC_NEWTON_MAX_ITERATIONS = 24
STATIC_NEWTON_MAX_LINE_SEARCH_ITERATIONS = 8
STATIC_MAX_STAGE_RETRIES = 1000
STATIC_ABSOLUTE_RESIDUAL_TOLERANCE = 1.0e-2
STATIC_RELATIVE_INITIAL_RESIDUAL_TOLERANCE = 1.0e-8

# ``StaticSlitAnnularResult`` is deliberately reused below.  Its event
# callbacks read these continuation controls from the original benchmark
# module, so set the shared controls explicitly rather than silently using
# that module's short diagnostic defaults.
benchmark.LOAD_FACTORS = LOAD_FACTORS
benchmark.STATIC_NEWTON_MAX_ITERATIONS = STATIC_NEWTON_MAX_ITERATIONS
benchmark.STATIC_NEWTON_MAX_LINE_SEARCH_ITERATIONS = STATIC_NEWTON_MAX_LINE_SEARCH_ITERATIONS
benchmark.STATIC_MAX_STAGE_RETRIES = STATIC_MAX_STAGE_RETRIES
benchmark.STATIC_ABSOLUTE_RESIDUAL_TOLERANCE = STATIC_ABSOLUTE_RESIDUAL_TOLERANCE
benchmark.STATIC_RELATIVE_INITIAL_RESIDUAL_TOLERANCE = STATIC_RELATIVE_INITIAL_RESIDUAL_TOLERANCE
benchmark.STATIC_RESTART_JSON = None

_ACTIVE_BENCHMARK_CONTROLLER = None


class EnergyProbe(Sofa.Core.Controller):
    def __init__(self, forcefield, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.forcefield = forcefield

    def onSimulationInitDoneEvent(self, _event):
        if ENERGY_PROBE_PATH:
            Path(ENERGY_PROBE_PATH).write_text(
                json.dumps({"alpha_s": SHEAR_CORRECTION, "total_energy": float(self.forcefield.lastEnergy.value)}),
                encoding="utf-8",
            )


class Collision2StaticResult(benchmark.StaticSlitAnnularResult):
    """Reuse the benchmark continuation while identifying this kinematic path."""

    def __init__(self, free_edges, load_fields, surface_state, shell_q, newton_solver, *args, **kwargs):
        super().__init__(free_edges, load_fields, surface_state, newton_solver, *args, **kwargs)
        self.shell_q = shell_q
        if not RESTART_JSON.exists():
            return
        restart = json.loads(RESTART_JSON.read_text(encoding="utf-8"))
        if restart.get("requested_load_factors") != list(LOAD_FACTORS):
            return
        self.rows = restart.get("rows", [])
        self.stage = len(self.rows)
        self.written = bool(restart.get("complete", False)) and self.stage >= len(LOAD_FACTORS)
        self.attempts_at_stage = int(restart.get("attempts_at_stage", 0))
        self.previous_endpoint_positions = restart.get("previous_endpoint_positions")
        self.position_stable_retries = int(restart.get("position_stable_retries", 0))
        self.last_position_increment = float(restart.get("last_position_increment", float("inf")))
        print("[slit-annular-collision2] resumed %d accepted load levels" % self.stage)

    def write_results(self, complete):
        OUTPUT.mkdir(parents=True, exist_ok=True)
        payload = {
            "benchmark": "Sze-Liu-Lo Figure 4 static",
            "kinematic_chain": "strain-primary collision2: q + base -> Strain2Rigid",
            "solver": "StaticSolver + NewtonRaphsonSolver",
            "complete": complete,
            "requested_load_factors": list(LOAD_FACTORS),
            "mesh": {"radial_strips": N_RODS - 1, "circumferential_sections": N_SECTIONS},
            "parameters": {
                "inner_radius": benchmark.INNER_RADIUS,
                "outer_radius": benchmark.OUTER_RADIUS,
                "thickness": benchmark.THICKNESS,
                "young_modulus": benchmark.YOUNG_MODULUS,
                "poisson_ratio": benchmark.POISSON_RATIO,
                "shear_correction": SHEAR_CORRECTION,
                "drilling_correction": DRILLING_CORRECTION,
                "p_max": benchmark.P_MAX,
            },
            "rows": self.rows,
            "final_surface_xyz": [
                list(point) for point in self.surface_state.position.value
            ],
        }
        OUTPUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        self.write_restart(complete)

    def write_restart(self, complete):
        """Persist q after every Newton batch so a fresh SOFA process can resume."""
        OUTPUT.mkdir(parents=True, exist_ok=True)
        payload = {
            "complete": complete,
            "requested_load_factors": list(LOAD_FACTORS),
            "rows": self.rows,
            "attempts_at_stage": self.attempts_at_stage,
            "previous_endpoint_positions": self.previous_endpoint_positions,
            "position_stable_retries": self.position_stable_retries,
            "last_position_increment": self.last_position_increment,
            "shell_q_position": [list(value) for value in self.shell_q.position.value],
        }
        RESTART_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")


def createScene(root):
    global _ACTIVE_BENCHMARK_CONTROLLER

    add_required_plugins(root)
    root.gravity = [0.0, 0.0, 0.0]
    root.dt = 1.0
    root.addObject("DefaultAnimationLoop")
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels hideCollisionModels")

    solver = root.addChild("solver")
    newton_solver = solver.addObject(
        "NewtonRaphsonSolver",
        name="newton_solver",
        maxNbIterationsNewton=STATIC_NEWTON_MAX_ITERATIONS,
        maxNbIterationsLineSearch=STATIC_NEWTON_MAX_LINE_SEARCH_ITERATIONS,
        absoluteResidualStoppingThreshold=STATIC_ABSOLUTE_RESIDUAL_TOLERANCE,
        relativeInitialStoppingThreshold=STATIC_RELATIVE_INITIAL_RESIDUAL_TOLERANCE,
        relativeSuccessiveStoppingThreshold=-1.0,
        warnWhenDiverge=True,
        warnWhenLineSearchFails=False,
    )
    solver.addObject("StaticSolver", name="static_solver", newtonSolver="@newton_solver")
    add_linear_solver(solver)

    q_position = benchmark.shell_q_reference_positions()
    if RESTART_JSON.exists():
        restart = json.loads(RESTART_JSON.read_text(encoding="utf-8"))
        candidate = restart.get("shell_q_position")
        if (
            restart.get("requested_load_factors") == list(LOAD_FACTORS)
            and isinstance(candidate, list)
            and len(candidate) == N_RODS * N_SECTIONS
        ):
            q_position = candidate

    shell_q_node = solver.addChild("shell_q")
    shell_q = shell_q_node.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=q_position,
        rest_position=benchmark.shell_q_reference_positions(),
        tags="NoPicking",
    )

    base_paths = []
    frame_paths = []
    free_edges = []
    load_fields = []
    lengths = benchmark.rod_lengths()
    for rod in range(N_RODS):
        frames = benchmark.rod_frames(rod)
        rod_node = solver.addChild(f"rod_{rod}")
        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject", template="Rigid3d", name="base_mo", position=[frames[0]],
        )
        base_node.addObject("FixedProjectiveConstraint", template="Rigid3d", indices=[0])
        base_paths.append(base_mo.getLinkPath())

        frame_node = rod_node.addChild("frames")
        frame_mo = frame_node.addObject(
            "MechanicalObject", template="Rigid3d", name="FramesMO", position=frames,
            showObject=True, showObjectScale=0.025,
        )
        frame_node.addObject("UniformMass", template="Rigid3d", totalMass=0.0)
        frame_node.addObject(
            "Strain2RigidCosseratMapping",
            name="strain_to_frames_mapping",
            input1=shell_q.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=frame_mo.getLinkPath(),
            curv_abs_input=[lengths[rod] * section / N_SECTIONS for section in range(N_SECTIONS + 1)],
            curv_abs_output=[lengths[rod] * section / N_SECTIONS for section in range(N_SECTIONS + 1)],
            baseIndex=0,
            strainIndexOffset=rod * N_SECTIONS,
            inputUsesPhysicalStrain=True,
            mapConstraints=True,
        )
        frame_paths.append(frame_mo.getLinkPath())
        free_edges.append(frame_mo)
        load_fields.append(frame_node.addObject(
            "ConstantForceField",
            template="Rigid3d",
            indices=[N_SECTIONS],
            forces=[benchmark.load_value(LOAD_FACTORS[0], rod)],
        ))

    common_shell_arguments = dict(
        template="Vec6d",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=sum(lengths) / N_RODS,
        rodLengths=lengths,
        geometryMode="custom",
        basePositions=benchmark.base_positions(),
        baseRotations=benchmark.base_rotations(),
        closed=False,
        baseFrameStates=" ".join(base_paths),
        useBaseFrameStatesInAssembly=True,
        baseFrameStatesAreIndependent=True,
    )
    shell_force = shell_q_node.addObject(
        "ShellHookeLawForceField",
        name="shell_force",
        youngModulus=benchmark.YOUNG_MODULUS,
        poissonRatio=benchmark.POISSON_RATIO,
        shellThickness=benchmark.THICKNESS,
        shearCorrection=SHEAR_CORRECTION,
        drillingCorrection=DRILLING_CORRECTION,
        enableDiagnostics=True,
        assembleBaseFrameForces=True,
        assembleBaseFrameTangent=True,
        **common_shell_arguments,
    )
    if ENERGY_PROBE_PATH:
        solver.addObject(EnergyProbe(shell_force, name="energy_probe"))

    surface = solver.addChild("surface")
    surface.addObject("MeshTopology", name="surface_topology", quads=benchmark.surface_quads())
    surface_mo = surface.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="points",
        position=benchmark.reference_surface_positions(),
        showObject=False,
        tags="NoPicking",
    )
    surface.addObject(
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        input=" ".join(frame_paths),
        output=surface_mo.getLinkPath(),
        samplesPerStrip=2,
        samplesPerSection=2,
        closed=False,
    )
    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        quads="@../surface_topology.quads",
        color=[0.18, 0.55, 0.95, 1.0],
    )
    visual.addObject("IdentityMapping", input=surface_mo.getLinkPath(), output="@Visual")

    _ACTIVE_BENCHMARK_CONTROLLER = Collision2StaticResult(
        free_edges,
        load_fields,
        surface_mo,
        shell_q,
        newton_solver,
        name="static_load_continuation",
        parent=solver,
        listening=True,
    )
    solver.addObject(_ACTIVE_BENCHMARK_CONTROLLER)
    return root
