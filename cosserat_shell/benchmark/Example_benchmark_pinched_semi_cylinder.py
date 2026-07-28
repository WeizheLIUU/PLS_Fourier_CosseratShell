"""Sze--Liu--Lo Figure 8: pinched semi-cylindrical shell.

This scene evaluates the isotropic branch of the benchmark.  The two laminate
curves in the paper require an orthotropic laminate constitutive law and are
therefore not claimed by this scene.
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


N_RODS = 17                       # 16 circumferential strips
N_SECTIONS = 16                   # 16 longitudinal sections
RADIUS = 100.0
LENGTH = 200.0
THICKNESS = 1.0
YOUNG_MODULUS = 2.0685e7
POISSON_RATIO = 0.3
P_MAX = 2000.0
LOAD_FACTORS = (
    0.05, 0.10, 0.125, 0.15, 0.175, 0.20, 0.225, 0.25, 0.275, 0.30,
    0.325, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75,
    0.80, 0.85, 0.90, 0.95, 1.00,
)
STEPS_PER_LOAD = 20
DT = 0.01
RAYLEIGH_MASS = 0.5
RAYLEIGH_STIFFNESS = 0.5
OUTPUT = Path(__file__).resolve().parent / "benchmark_outputs/pinched_semi_cylinder"
OUTPUT_JSON = OUTPUT / "pinched_semi_cylinder_results.json"


def base_positions():
    values = []
    for rod in range(N_RODS):
        theta = math.pi * rod / (N_RODS - 1)
        values.extend((0.0, RADIUS * math.cos(theta), RADIUS * math.sin(theta)))
    return values


def base_rotations():
    values = []
    for rod in range(N_RODS):
        theta = math.pi * rod / (N_RODS - 1)
        phi = 0.5 * math.pi + theta
        c = math.cos(phi)
        s = math.sin(phi)
        # Local x is longitudinal, local y is circumferential tangent, and
        # local z is the shell normal.  Store the 3x3 matrix row-major.
        values.extend((1.0, 0.0, 0.0, 0.0, c, -s, 0.0, s, c))
    return values


def quaternion_x(angle):
    return [math.sin(0.5 * angle), 0.0, 0.0, math.cos(0.5 * angle)]


def rod_frames(rod):
    theta = math.pi * rod / (N_RODS - 1)
    y = RADIUS * math.cos(theta)
    z = RADIUS * math.sin(theta)
    q = quaternion_x(0.5 * math.pi + theta)
    return [
        [LENGTH * section / N_SECTIONS, y, z, q[0], q[1], q[2], q[3]]
        for section in range(N_SECTIONS + 1)
    ]


def load_values(factor):
    return [[0.0, 0.0, -factor * P_MAX, 0.0, 0.0, 0.0]]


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


class PinchedSemiCylinderResult(Sofa.Core.Controller):
    def __init__(self, loaded_frame, load_field, surface_state):
        super().__init__()
        self.loaded_frame = loaded_frame
        self.load_field = load_field
        self.surface_state = surface_state
        self.step = 0
        self.stage = 0
        self.rows = []

    def onAnimateBeginEvent(self, _event):
        self.load_field.forces.value = load_values(LOAD_FACTORS[min(self.stage, len(LOAD_FACTORS) - 1)])
        self.step += 1

    def onAnimateEndEvent(self, _event):
        if self.step % STEPS_PER_LOAD != 0:
            return
        factor = LOAD_FACTORS[self.stage]
        position = np.asarray(self.loaded_frame.position.value, dtype=float)[N_SECTIONS // 2]
        self.rows.append({
            "load_factor": factor,
            "downward_deflection": float(-position[2]),
            "x": float(position[0]),
            "y": float(position[1]),
            "z": float(position[2]),
        })
        self.stage += 1
        if self.stage < len(LOAD_FACTORS):
            return
        OUTPUT.mkdir(parents=True, exist_ok=True)
        payload = {
            "benchmark": "Sze-Liu-Lo Figure 8 isotropic branch",
            "mesh": {"circumferential_strips": N_RODS - 1, "longitudinal_sections": N_SECTIONS},
            "parameters": {
                "radius": RADIUS,
                "length": LENGTH,
                "thickness": THICKNESS,
                "young_modulus": YOUNG_MODULUS,
                "poisson_ratio": POISSON_RATIO,
                "p_max": P_MAX,
            },
            "rows": self.rows,
            "final_surface_xyz": np.asarray(self.surface_state.position.value, dtype=float).tolist(),
        }
        OUTPUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(f"[pinched-semi-cylinder-benchmark] wrote {OUTPUT_JSON}")
        self.step = -10**9


def createScene(root):
    add_required_plugins(root)
    root.gravity = [0.0, 0.0, 0.0]
    root.dt = DT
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

    positions = base_positions()
    rotations = base_rotations()
    frame_paths = []
    strain_paths = []
    curv_abs = [LENGTH * section / N_SECTIONS for section in range(N_SECTIONS + 1)]
    loaded_frame = None
    load_field = None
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
        frame_node.addObject(
            "FixedProjectiveConstraint", template="Rigid3d",
            indices=list(range(N_SECTIONS + 1)) if rod == N_RODS - 1 else [0],
        )
        frame_paths.append(frame_mo.getLinkPath())
        if rod == 0:
            loaded_frame = frame_mo
            load_field = frame_node.addObject(
                "ConstantForceField", template="Rigid3d", indices=[N_SECTIONS // 2],
                forces=load_values(0.0),
            )

        strain = frame_node.addChild("strain")
        strain_mo = strain.addObject(
            "MechanicalObject", template="Vec6d", name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)],
        )
        strain.addObject(
            "Frames2StrainCosseratMapping",
            input1=frame_mo.getLinkPath(), input2=base_mo.getLinkPath(), output=strain_mo.getLinkPath(),
            curv_abs_input=curv_abs, curv_abs_output=curv_abs,
        )
        strain_paths.append(strain_mo.getLinkPath())

    shell = solver.addChild("shell")
    shell_q = shell.addObject(
        "MechanicalObject", template="Vec6d", name="q",
        position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_RODS * N_SECTIONS)],
    )
    shell.addObject("StrainAssemblyMapping", input=" ".join(strain_paths), output=shell_q.getLinkPath())
    shell.addObject(
        "ShellHookeLawForceField", nRods=N_RODS, nSections=N_SECTIONS, length=LENGTH,
        geometryMode="custom", basePositions=positions, baseRotations=rotations,
        closed=False, youngModulus=YOUNG_MODULUS, poissonRatio=POISSON_RATIO,
        shellThickness=THICKNESS,
    )
    shell.addObject(
        "CosseratMass", nRods=N_RODS, nSections=N_SECTIONS, length=LENGTH,
        geometryMode="custom", basePositions=positions, baseRotations=rotations,
        closed=False, density=1.0, shellThickness=THICKNESS, massScale=1.0,
    )

    surface = solver.addChild("surface")
    surface.addObject("MeshTopology", name="surface_topology", quads=surface_quads())
    surface_mo = surface.addObject(
        "MechanicalObject", template="Vec3d", name="points",
        position=reference_surface_positions(), showObject=False, tags="NoPicking",
    )
    surface.addObject(
        "ShellFrameMapping", input=" ".join(frame_paths), output=surface_mo.getLinkPath(),
        samplesPerStrip=2, samplesPerSection=2, closed=False,
    )
    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel", template="Vec3d", name="Visual",
        quads="@../surface_topology.quads",
        color=[0.18, 0.55, 0.95, 1.0],
    )
    visual.addObject("IdentityMapping", input=surface_mo.getLinkPath(), output="@Visual")
    root.addObject(PinchedSemiCylinderResult(loaded_frame, load_field, surface_mo))
    return root
