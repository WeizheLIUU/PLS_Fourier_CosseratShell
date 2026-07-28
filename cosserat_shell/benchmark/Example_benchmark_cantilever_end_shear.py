"""Sze-Liu-Lo cantilever benchmark under a transverse tip force.

This is a standalone scene.  The left edge is clamped and the transverse
force is applied to the free end through SOFA's native ConstantForceField.
The scene writes the numerical centerline and convergence data to JSON.
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import json
import os

import numpy as np
import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins


N_RODS = 3
N_SECTIONS = int(os.environ.get("COS_BENCHMARK_SECTIONS", "12"))
LOAD_FACTOR = float(os.environ.get("COS_BENCHMARK_LOAD_FACTOR", "1.0"))
OUTPUT_PATH = os.environ.get("COS_BENCHMARK_OUTPUT", "/tmp/cantilever_end_shear.json")
RELAXATION_STEPS = int(os.environ.get("COS_BENCHMARK_STEPS", "200"))
RAMP_STEPS = int(os.environ.get(
    "COS_BENCHMARK_RAMP_STEPS", str(max(1, RELAXATION_STEPS // 2))
))

LENGTH = 10.0
WIDTH = 1.0
THICKNESS = 0.1
YOUNG_MODULUS = 1.2e6
POISSON_RATIO = 0.0
MAX_FORCE = 4.0
APPLIED_FORCE = LOAD_FACTOR * MAX_FORCE


def base_y(rod):
    return -0.5 * WIDTH + WIDTH * rod / (N_RODS - 1)


def rod_frames(rod):
    return [
        [LENGTH * section / N_SECTIONS, base_y(rod), 0.0, 0.0, 0.0, 0.0, 1.0]
        for section in range(N_SECTIONS + 1)
    ]


BASE_POSITIONS = [
    value for rod in range(N_RODS) for value in (0.0, base_y(rod), 0.0)
]


class BenchmarkResult(Sofa.Core.Controller):
    """Ramp the native end loads and write the converged benchmark result."""

    def __init__(self, center_frames, frame_loads):
        super().__init__()
        self.center_frames = center_frames
        self.frame_loads = frame_loads
        self.written = False
        self.step = 0
        self.tip_history = []

    def onAnimateEndEvent(self, _event):
        self.step += 1
        ramp_fraction = min(1.0, self.step / RAMP_STEPS)
        scale = ramp_fraction * ramp_fraction * (3.0 - 2.0 * ramp_fraction)
        for frame_load in self.frame_loads:
            frame_load.forces.value = [[
                0.0, 0.0, -APPLIED_FORCE * scale / N_RODS,
                0.0, 0.0, 0.0,
            ]]

        numerical = np.asarray(self.center_frames.position.value, dtype=float)
        self.tip_history.append(numerical[-1, [0, 2]].copy())
        self.tip_history = self.tip_history[-50:]
        if self.written or self.step != RELAXATION_STEPS:
            return

        numerical_xz = numerical[:, [0, 2]]
        tail_tip_change = float(np.max(np.linalg.norm(
            np.asarray(self.tip_history) - self.tip_history[-1], axis=1
        )))
        payload = {
            "benchmark": "end_shear",
            "n_rods": N_RODS,
            "n_sections": N_SECTIONS,
            "strain_dofs": 6 * N_RODS * N_SECTIONS,
            "load_factor": LOAD_FACTOR,
            "applied_force": APPLIED_FORCE,
            "tip_numerical_x": float(numerical_xz[-1, 0]),
            "tip_numerical_z": float(numerical_xz[-1, 1]),
            "tip_u": float(LENGTH - numerical_xz[-1, 0]),
            "tip_w": float(-numerical_xz[-1, 1]),
            "relaxation_steps": self.step,
            "ramp_steps": RAMP_STEPS,
            "tail_tip_change": tail_tip_change,
            "converged": tail_tip_change / LENGTH < 2.0e-7,
            "numerical_centerline_xz": numerical_xz.tolist(),
            "reference_centerline_xz": None,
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
        print("[cantilever-end-shear]", json.dumps(payload))
        self.written = True


def createScene(root):
    add_required_plugins(root)
    root.gravity = [0.0, 0.0, 0.0]
    root.dt = 0.01
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1.0e-8, maxIterations=500)
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels showBehaviorModels hideCollisionModels",
    )

    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        firstOrder=True,
        rayleighMass=0.1,
        rayleighStiffness=0.1,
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
        base_mo = base.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[frames[0]],
        )
        base.addObject(
            "RestShapeSpringsForceField",
            template="Rigid3d",
            name="base_reference",
            mstate="@base_mo",
            points=[0],
            external_points=[0],
            stiffness=1.0e12,
            angularStiffness=1.0e12,
        )

        frame_node = rod_node.addChild("frames")
        frame_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=frames,
            showObject=True,
            showObjectScale=0.025,
        )
        frame_node.addObject(
            "FixedProjectiveConstraint",
            template="Rigid3d",
            indices=[0],
        )
        frame_states.append(frame_mo)
        frame_paths.append(frame_mo.getLinkPath())
        frame_loads.append(frame_node.addObject(
            "ConstantForceField",
            template="Rigid3d",
            indices=[N_SECTIONS],
            forces=[[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]],
        ))

        strain = frame_node.addChild("strain")
        strain_mo = strain.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=[
                [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
                for _ in range(N_SECTIONS)
            ],
        )
        rod_strain_paths.append(strain_mo.getLinkPath())
        strain.addObject(
            "Frames2StrainCosseratMapping",
            input1=frame_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=strain_mo.getLinkPath(),
            curv_abs_input=curv_abs,
            curv_abs_output=curv_abs,
        )

    shell = solver.addChild("shell")
    shell_q = shell.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=[
            [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
            for _ in range(N_RODS * N_SECTIONS)
        ],
    )
    shell.addObject(
        "StrainAssemblyMapping",
        input=" ".join(rod_strain_paths),
        output=shell_q.getLinkPath(),
    )
    shell.addObject(
        "ShellHookeLawForceField",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        geometryMode="plate",
        width=WIDTH,
        basePositions=BASE_POSITIONS,
        closed=False,
        youngModulus=YOUNG_MODULUS,
        poissonRatio=POISSON_RATIO,
        shellThickness=THICKNESS,
    )
    shell.addObject(
        "CosseratMass",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        geometryMode="plate",
        width=WIDTH,
        basePositions=BASE_POSITIONS,
        closed=False,
        density=1.0,
        shellThickness=THICKNESS,
        massScale=1.0,
    )

    surface = solver.addChild("surface")
    surface_mo = surface.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="points",
    )
    surface.addObject(
        "ShellFrameMapping",
        input=" ".join(frame_paths),
        output=surface_mo.getLinkPath(),
        samplesPerStrip=2,
        samplesPerSection=2,
        closed=False,
    )

    root.addObject(BenchmarkResult(frame_states[N_RODS // 2], frame_loads))
    return root
