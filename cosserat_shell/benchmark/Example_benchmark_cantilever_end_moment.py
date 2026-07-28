"""Large-rotation cantilever strip under a pure end moment."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import json
import math
import os

import numpy as np
import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins


N_RODS = 3
BENCHMARK_KIND = os.environ.get("COS_BENCHMARK_KIND", "end_moment")
N_SECTIONS = int(os.environ.get("COS_BENCHMARK_SECTIONS", "12"))
LOAD_FACTOR = float(os.environ.get("COS_BENCHMARK_LOAD_FACTOR", "1.0"))
OUTPUT_PATH = os.environ.get("COS_BENCHMARK_OUTPUT", "/tmp/cantilever_end_moment.json")
RELAXATION_STEPS = int(os.environ.get("COS_BENCHMARK_STEPS", "200"))
RAMP_STEPS = int(os.environ.get("COS_BENCHMARK_RAMP_STEPS", str(max(1, RELAXATION_STEPS // 2))))
TIME_STEP = float(os.environ.get("COS_BENCHMARK_DT", "0.01"))
RAYLEIGH_MASS = float(os.environ.get("COS_BENCHMARK_RAYLEIGH_MASS", "0.5"))
RAYLEIGH_STIFFNESS = float(os.environ.get("COS_BENCHMARK_RAYLEIGH_STIFFNESS", "0.5"))
# These only densify the exported ShellFrameMapping surface.  They do not add
# mechanical DOFs or modify the piecewise-constant-strain shell model.
SURFACE_SAMPLES_PER_SECTION = 12
SURFACE_SAMPLES_PER_STRIP = 8

LENGTH = 10.0 if BENCHMARK_KIND == "end_shear" else 12.0
WIDTH = 1.0
THICKNESS = 0.1
YOUNG_MODULUS = 1.2e6
POISSON_RATIO = 0.0
BENDING_RIGIDITY = YOUNG_MODULUS * WIDTH * THICKNESS**3 / 12.0
MAX_MOMENT = 2.0 * math.pi * BENDING_RIGIDITY / LENGTH
APPLIED_MOMENT = LOAD_FACTOR * MAX_MOMENT
MAX_FORCE = 4.0
APPLIED_FORCE = LOAD_FACTOR * MAX_FORCE


def base_y(rod):
    return -0.5 * WIDTH + WIDTH * rod / (N_RODS - 1)


def rod_frames(rod):
    return [
        [LENGTH * section / N_SECTIONS, base_y(rod), 0.0, 0.0, 0.0, 0.0, 1.0]
        for section in range(N_SECTIONS + 1)
    ]


BASE_POSITIONS = [value for rod in range(N_RODS) for value in (0.0, base_y(rod), 0.0)]


def analytic_centerline():
    if BENCHMARK_KIND == "end_shear":
        return None
    curvature = APPLIED_MOMENT / BENDING_RIGIDITY
    points = []
    for section in range(N_SECTIONS + 1):
        s = LENGTH * section / N_SECTIONS
        if abs(curvature) < 1.0e-14:
            points.append([s, 0.0])
        else:
            points.append([
                math.sin(curvature * s) / curvature,
                (math.cos(curvature * s) - 1.0) / curvature,
            ])
    return np.asarray(points)


class BenchmarkResult(Sofa.Core.Controller):
    def __init__(self, center_frames, frame_states, frame_loads, surface_state):
        super().__init__()
        self.center_frames = center_frames
        self.frame_states = frame_states
        self.frame_loads = frame_loads
        self.surface_state = surface_state
        self.written = False
        self.step = 0
        self.tip_history = []

    def _set_load(self):
        self.step += 1
        ramp_fraction = min(1.0, self.step / RAMP_STEPS)
        scale = ramp_fraction * ramp_fraction * (3.0 - 2.0 * ramp_fraction)
        for frame_load in self.frame_loads:
            if BENCHMARK_KIND == "end_shear":
                value = [0.0, 0.0, -APPLIED_FORCE * scale / N_RODS, 0.0, 0.0, 0.0]
            else:
                value = [0.0, 0.0, 0.0, 0.0, APPLIED_MOMENT * scale / N_RODS, 0.0]
            frame_load.forces.value = [value]

    def onAnimateBeginEvent(self, _event):
        self._set_load()

    def onAnimateEndEvent(self, _event):
        if self.written:
            return
        numerical = np.asarray(self.center_frames.position.value, dtype=float)
        self.tip_history.append(numerical[-1, [0, 2]].copy())
        self.tip_history = self.tip_history[-50:]
        if self.step != RELAXATION_STEPS:
            return
        numerical_xz = numerical[:, [0, 2]]
        analytic_xz = analytic_centerline()
        errors = None if analytic_xz is None else np.linalg.norm(numerical_xz - analytic_xz, axis=1)
        tail_tip_change = float(np.max(np.linalg.norm(
            np.asarray(self.tip_history) - self.tip_history[-1], axis=1
        )))
        sampled = np.asarray(self.surface_state.position.value, dtype=float)
        axial_samples = N_SECTIONS * SURFACE_SAMPLES_PER_SECTION + 1
        transverse_samples = (N_RODS - 1) * SURFACE_SAMPLES_PER_STRIP + 1
        surface_grid = np.empty((axial_samples, transverse_samples, 3), dtype=float)
        strip_samples = SURFACE_SAMPLES_PER_STRIP + 1
        strip_size = axial_samples * strip_samples
        for strip in range(N_RODS - 1):
            block = sampled[strip * strip_size:(strip + 1) * strip_size]
            surface_grid[:, strip * SURFACE_SAMPLES_PER_STRIP:
                         strip * SURFACE_SAMPLES_PER_STRIP + strip_samples] = block.reshape(
                             axial_samples, strip_samples, 3
                         )
        payload = {
            "benchmark": BENCHMARK_KIND,
            "n_rods": N_RODS,
            "n_sections": N_SECTIONS,
            "strain_dofs": 6 * N_RODS * N_SECTIONS,
            "load_factor": LOAD_FACTOR,
            "applied_moment": APPLIED_MOMENT,
            "applied_force": APPLIED_FORCE,
            "bending_rigidity": BENDING_RIGIDITY,
            "tip_numerical_x": float(numerical_xz[-1, 0]),
            "tip_numerical_z": float(numerical_xz[-1, 1]),
            "tip_reference_x": None if analytic_xz is None else float(analytic_xz[-1, 0]),
            "tip_reference_z": None if analytic_xz is None else float(analytic_xz[-1, 1]),
            "centerline_rms_error": None if errors is None else float(np.sqrt(np.mean(errors**2))),
            "centerline_max_error": None if errors is None else float(np.max(errors)),
            "relative_centerline_error": None if analytic_xz is None else float(
                np.linalg.norm(numerical_xz - analytic_xz) / max(1.0e-15, np.linalg.norm(analytic_xz))
            ),
            "relaxation_steps": self.step,
            "ramp_steps": RAMP_STEPS,
            "tail_tip_change": tail_tip_change,
            "converged": tail_tip_change / LENGTH < 2.0e-7,
            "numerical_centerline_xz": numerical_xz.tolist(),
            "numerical_surface_xyz": [
                np.asarray(frame_state.position.value, dtype=float)[:, :3].tolist()
                for frame_state in self.frame_states
            ],
            "sampled_surface_xyz": surface_grid.tolist(),
            "surface_samples_per_section": SURFACE_SAMPLES_PER_SECTION,
            "surface_samples_per_strip": SURFACE_SAMPLES_PER_STRIP,
            "reference_centerline_xz": None if analytic_xz is None else analytic_xz.tolist(),
            "parameters": {
                "length": LENGTH,
                "width": WIDTH,
                "thickness": THICKNESS,
                "young_modulus": YOUNG_MODULUS,
                "poisson_ratio": POISSON_RATIO,
            },
        }
        with open(OUTPUT_PATH, "w", encoding="utf-8") as output:
            json.dump(payload, output, indent=2)
        print(
            f"[cantilever-benchmark] wrote {OUTPUT_PATH} "
            f"({axial_samples} x {transverse_samples} surface samples)"
        )
        self.written = True


def createScene(root):
    add_required_plugins(root)
    root.gravity = [0.0, 0.0, 0.0]
    root.dt = TIME_STEP
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1.0e-8, maxIterations=500)
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels hideCollisionModels")

    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver", firstOrder=False,
        rayleighMass=RAYLEIGH_MASS, rayleighStiffness=RAYLEIGH_STIFFNESS,
    )
    add_linear_solver(solver)
    solver.addObject("GenericConstraintCorrection")

    rod_strain_paths = []
    frame_paths = []
    frame_states = []
    frame_loads = []
    curv_abs = [LENGTH * section / N_SECTIONS for section in range(N_SECTIONS + 1)]
    for rod in range(N_RODS):
        frames = rod_frames(rod)
        rod_node = solver.addChild(f"rod_{rod}")
        base = rod_node.addChild("base")
        base_mo = base.addObject("MechanicalObject", template="Rigid3d", name="base_mo", position=[frames[0]])
        base.addObject(
            "RestShapeSpringsForceField", template="Rigid3d", name="base_reference",
            mstate="@base_mo", points=[0], external_points=[0],
            stiffness=1.0e12, angularStiffness=1.0e12,
        )

        frame_node = rod_node.addChild("frames")
        frame_mo = frame_node.addObject(
            "MechanicalObject", template="Rigid3d", name="FramesMO", position=frames,
            showObject=True, showObjectScale=0.025,
        )
        frame_node.addObject("FixedProjectiveConstraint", template="Rigid3d", indices=[0])
        frame_states.append(frame_mo)
        frame_paths.append(frame_mo.getLinkPath())
        frame_loads.append(frame_node.addObject(
            "ConstantForceField", template="Rigid3d", indices=[N_SECTIONS],
            forces=[[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]],
        ))

        strain = frame_node.addChild("strain")
        strain_mo = strain.addObject(
            "MechanicalObject", template="Vec6d", name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)],
        )
        rod_strain_paths.append(strain_mo.getLinkPath())
        strain.addObject(
            "Frames2StrainCosseratMapping",
            input1=frame_mo.getLinkPath(), input2=base_mo.getLinkPath(), output=strain_mo.getLinkPath(),
            curv_abs_input=curv_abs, curv_abs_output=curv_abs,
        )

    shell = solver.addChild("shell")
    shell_q = shell.addObject(
        "MechanicalObject", template="Vec6d", name="q",
        position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_RODS * N_SECTIONS)],
    )
    shell.addObject("StrainAssemblyMapping", input=" ".join(rod_strain_paths), output=shell_q.getLinkPath())
    shell.addObject(
        "ShellHookeLawForceField",
        nRods=N_RODS, nSections=N_SECTIONS, length=LENGTH,
        geometryMode="plate", width=WIDTH, basePositions=BASE_POSITIONS, closed=False,
        youngModulus=YOUNG_MODULUS, poissonRatio=POISSON_RATIO, shellThickness=THICKNESS,
    )
    shell.addObject(
        "CosseratMass",
        nRods=N_RODS, nSections=N_SECTIONS, length=LENGTH,
        geometryMode="plate", width=WIDTH, basePositions=BASE_POSITIONS, closed=False,
        density=1.0, shellThickness=THICKNESS, massScale=1.0,
    )
    surface = solver.addChild("surface")
    surface_mo = surface.addObject("MechanicalObject", template="Vec3d", name="points")
    surface.addObject(
        "ShellFrameMapping", input=" ".join(frame_paths), output=surface_mo.getLinkPath(),
        samplesPerStrip=SURFACE_SAMPLES_PER_STRIP,
        samplesPerSection=SURFACE_SAMPLES_PER_SECTION,
        closed=False,
    )

    root.addObject(BenchmarkResult(
        frame_states[N_RODS // 2], frame_states, frame_loads, surface_mo
    ))
    return root
