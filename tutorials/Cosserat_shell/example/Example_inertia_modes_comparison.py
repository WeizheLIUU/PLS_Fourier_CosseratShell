"""Compare Taylor1-zeta and exact-recursive inertia on the semi-cylinder demo.

Interactive two-shell comparison:
    build/bin/runSofa external/Cosserat/tutorials/Cosserat_shell/example/Example_inertia_modes_comparison.py

Fair single-shell timing:
    COS_INERTIA_COMPARE_MODE=taylor1_zeta build/bin/runSofa -g batch -n 120 <scene>
    COS_INERTIA_COMPARE_MODE=exact_recursive build/bin/runSofa -g batch -n 120 <scene>

The controller prints errors and wall time every REPORT_EVERY_STEPS and writes
/tmp/cosserat_inertia_modes_<mode>.csv.
"""

import csv
import os
import time

import numpy as np
import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.geometry import ShellGeometry
from shell_scene.parameters import GeometryParameters


N_RODS = 5
N_SECTIONS = 8
LENGTH = 0.3
TIME_STEP = 0.01
GRAVITY = (0.0, 0.0, -10.0)
BASE_POSITIONS = (
    (0.0, -0.10, 0.00),
    (0.0, -0.05, -0.01),
    (0.0, 0.00, -0.04),
    (0.0, 0.05, -0.08),
    (0.0, 0.10, -0.10),
)
COMPARISON_Y_OFFSET = 0.30

COMPARE_RUN_MODE = os.environ.get("COS_INERTIA_COMPARE_MODE", "both")
# options: "both", "taylor1_zeta", "exact_recursive"
REPORT_EVERY_STEPS = 20
CSV_PATH = os.environ.get(
    "COS_INERTIA_COMPARE_CSV",
    f"/tmp/cosserat_inertia_modes_{COMPARE_RUN_MODE}.csv",
)

MASS = {
    "density": 1.0,
    "thickness": 0.01,
    "drilling_alpha": 1.0,
    "scale": 80.0,
    "consistent_gravity": True,
}

MATERIAL = {
    "young_modulus": 2.0e5,
    "poisson_ratio": 0.3,
    "thickness": 0.01,
    "shear_correction": 5.0 / 6.0,
    "drilling_correction": 0.7,
    "constitutive_model": "six_parameter",
}

def make_geometry(y_offset):
    bases = tuple(value for x, y, z in BASE_POSITIONS for value in (x, y + y_offset, z))
    return ShellGeometry(GeometryParameters(
        rods=N_RODS,
        sections=N_SECTIONS,
        transverse_refinement=1,
        radius=0.05,
        rod_radius=0.005,
        mode="custom",
        closed=False,
        width=0.10,
        length=LENGTH,
        base_positions=bases,
        samples_per_strip=2,
        samples_per_section=2,
    ))


REFERENCE_GEOMETRY = make_geometry(0.0)


def translated_reference_frames(rod, y_offset):
    frames = [list(frame) for frame in REFERENCE_GEOMETRY.rod_frame_positions(rod)]
    for frame in frames:
        frame[1] += y_offset
    return frames


def add_shell_system(root, name, mode, y_offset, color):
    geometry = make_geometry(y_offset)
    solver = root.addChild(name)
    solver.addObject(
        "EulerImplicitSolver",
        name="time_integrator",
        firstOrder=False,
        rayleighMass=0.05,
        rayleighStiffness=0.05,
    )
    add_linear_solver(solver)
    solver.addObject("GenericConstraintCorrection")

    rod_state_paths = []
    frame_state_paths = []
    frame_states = []
    for rod in range(N_RODS):
        frame_positions = translated_reference_frames(rod, y_offset)
        rod_node = solver.addChild(f"rod_{rod}")
        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[frame_positions[0]],
            showObject=False,
            tags="NoPicking",
        )
        base_node.addObject(
            "RestShapeSpringsForceField",
            template="Rigid3d",
            name="base_spring",
            mstate="@base_mo",
            points=[0],
            external_points=[0],
            stiffness=1.0e10,
            angularStiffness=1.0e10,
        )

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=frame_positions,
            showObject=False,
        )
        frame_state_paths.append(frames_mo.getLinkPath())
        frame_states.append(frames_mo)
        frame_node.addObject(
            "RestShapeSpringsForceField",
            template="Rigid3d",
            name="frame_base_spring",
            mstate="@FramesMO",
            points=[0],
            external_points=[0],
            stiffness=1.0e10,
            angularStiffness=1.0e10,
        )
        strain_node = frame_node.addChild("strain")
        strain_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)],
            tags="NoPicking",
        )
        rod_state_paths.append(strain_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            name="frames_to_strain",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=strain_mo.getLinkPath(),
            curv_abs_input=geometry.curv_abs(),
            curv_abs_output=geometry.curv_abs(),
            radius=geometry.rod_radius,
            debug=0,
            color=color,
        )

    shell_q = solver.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=geometry.shell_q_rest_positions(),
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
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        geometryMode="custom",
        basePositions=geometry.base_positions,
        closed=False,
        youngModulus=MATERIAL["young_modulus"],
        poissonRatio=MATERIAL["poisson_ratio"],
        shellThickness=MATERIAL["thickness"],
        shearCorrection=MATERIAL["shear_correction"],
        drillingCorrection=MATERIAL["drilling_correction"],
        drawOverlayAlpha=0.72,
        drawSamplesPerSection=4,
    )
    mass = shell_q.addObject(
        "CosseratMass",
        template="Vec6d",
        name="cosserat_mass",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        geometryMode="custom",
        basePositions=geometry.base_positions,
        closed=False,
        density=MASS["density"],
        shellThickness=MASS["thickness"],
        drillingAlpha=MASS["drilling_alpha"],
        massScale=MASS["scale"],
        inertiaKinematics=mode,
        enableConsistentGravity=MASS["consistent_gravity"],
        enableConvectiveInertia=True,
        includeZDot=True,
        includeAd=True,
    )

    surface = solver.addChild("surface")
    surface.addObject("MeshTopology", name="topology", quads=geometry.surface_quads())
    surface_mo = surface.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="points",
        position=geometry.surface_positions(),
        showObject=False,
        tags="NoPicking",
    )
    surface.addObject(
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="shell_frame_mapping",
        input=" ".join(frame_state_paths),
        output=surface_mo.getLinkPath(),
        samplesPerStrip=geometry.samples_per_strip,
        samplesPerSection=geometry.samples_per_section,
        closed=False,
    )
    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        quads="@../topology.quads",
        color=color,
    )
    visual.addObject("IdentityMapping", input="@../points", output="@Visual")
    return {
        "mode": mode,
        "q": shell_q_mo,
        "surface": surface_mo,
        "frames": frame_states,
        "geometry": geometry,
        "mass": mass,
        "offset": np.array([0.0, y_offset, 0.0]),
    }


class ComparisonController(Sofa.Core.Controller):
    def __init__(self, systems):
        super().__init__()
        self.systems = systems
        self.step = 0
        self.last_report_time = None
        self.initial_alignment_checked = False
        with open(CSV_PATH, "w", newline="", encoding="utf-8") as csv_file:
            csv.writer(csv_file).writerow([
                "step", "time", "wall_ms_per_step", "q_rms", "velocity_rms",
                "surface_rms", "q_relative", "velocity_relative", "visual_frame_rms",
            ])
        print("Inertia comparison modes:", ", ".join(system["mode"] for system in systems))
        print("CSV:", CSV_PATH)

    def onAnimateBeginEvent(self, _event):
        if not self.initial_alignment_checked and len(self.systems) == 2:
            old, exact = self.systems
            old_frames = np.concatenate([
                np.asarray(state.position.value, dtype=float)[:, :3] for state in old["frames"]
            ])
            exact_frames = np.concatenate([
                np.asarray(state.position.value, dtype=float)[:, :3] for state in exact["frames"]
            ])
            translation_error = exact_frames - old_frames - np.array([0.0, COMPARISON_Y_OFFSET, 0.0])
            old_surface = np.asarray(old["surface"].position.value, dtype=float)
            exact_surface = np.asarray(exact["surface"].position.value, dtype=float)
            surface_translation_error = (
                exact_surface - old_surface - np.array([0.0, COMPARISON_Y_OFFSET, 0.0])
            )
            print(
                "[initial-frame-alignment] "
                f"x_max={np.max(np.abs(translation_error[:, 0])):.3e} "
                f"y_max={np.max(np.abs(translation_error[:, 1])):.3e} "
                f"z_max={np.max(np.abs(translation_error[:, 2])):.3e}"
            )
            print(
                "[initial-surface-alignment] "
                f"x_max={np.max(np.abs(surface_translation_error[:, 0])):.3e} "
                f"y_max={np.max(np.abs(surface_translation_error[:, 1])):.3e} "
                f"z_max={np.max(np.abs(surface_translation_error[:, 2])):.3e}"
            )
            self.initial_alignment_checked = True
        if self.last_report_time is None:
            self.last_report_time = time.perf_counter()

    def onAnimateEndEvent(self, _event):
        self.step += 1
        if self.step % REPORT_EVERY_STEPS != 0:
            return
        now = time.perf_counter()
        wall_ms = 1000.0 * (now - self.last_report_time) / REPORT_EVERY_STEPS
        self.last_report_time = now
        q_rms = velocity_rms = surface_rms = q_relative = velocity_relative = float("nan")
        visual_frame_rms = max(self._visual_frame_rms(system) for system in self.systems)
        if len(self.systems) == 2:
            old, exact = self.systems
            q_old = np.asarray(old["q"].position.value, dtype=float)
            q_exact = np.asarray(exact["q"].position.value, dtype=float)
            v_old = np.asarray(old["q"].velocity.value, dtype=float)
            v_exact = np.asarray(exact["q"].velocity.value, dtype=float)
            p_old = np.asarray(old["surface"].position.value, dtype=float) - old["offset"]
            p_exact = np.asarray(exact["surface"].position.value, dtype=float) - exact["offset"]
            q_delta = q_old - q_exact
            v_delta = v_old - v_exact
            p_delta = p_old - p_exact
            q_rms = float(np.sqrt(np.mean(q_delta * q_delta)))
            velocity_rms = float(np.sqrt(np.mean(v_delta * v_delta)))
            surface_rms = float(np.sqrt(np.mean(p_delta * p_delta)))
            q_relative = float(np.linalg.norm(q_delta) / max(1.0, np.linalg.norm(q_exact)))
            velocity_relative = float(np.linalg.norm(v_delta) / max(1.0, np.linalg.norm(v_exact)))
        with open(CSV_PATH, "a", newline="", encoding="utf-8") as csv_file:
            csv.writer(csv_file).writerow([
                self.step, self.step * TIME_STEP, wall_ms, q_rms, velocity_rms,
                surface_rms, q_relative, velocity_relative, visual_frame_rms,
            ])
        print(
            f"[compare] step={self.step:5d} wall={wall_ms:8.3f} ms/step "
            f"q_rms={q_rms:.3e} v_rms={velocity_rms:.3e} "
            f"surface_rms={surface_rms:.3e} q_rel={q_relative:.3e} "
            f"v_rel={velocity_relative:.3e} visual_frame_rms={visual_frame_rms:.3e}"
        )

    @staticmethod
    def _visual_frame_rms(system):
        geometry = system["geometry"]
        points = np.asarray(system["surface"].position.value, dtype=float)
        cross_count = geometry.samples_per_strip + 1
        axial_count = N_SECTIONS * geometry.samples_per_section + 1
        strip_block = axial_count * cross_count
        squared = []

        for rod in range(N_RODS - 1):
            frames = np.asarray(system["frames"][rod].position.value, dtype=float)[:, :3]
            for section in range(N_SECTIONS + 1):
                axial = section * geometry.samples_per_section
                point = points[rod * strip_block + axial * cross_count]
                squared.append(float(np.sum((point - frames[section]) ** 2)))

        frames = np.asarray(system["frames"][-1].position.value, dtype=float)[:, :3]
        for section in range(N_SECTIONS + 1):
            axial = section * geometry.samples_per_section
            point = points[(N_RODS - 2) * strip_block + axial * cross_count + geometry.samples_per_strip]
            squared.append(float(np.sum((point - frames[section]) ** 2)))

        return float(np.sqrt(sum(squared) / len(squared)))


def createScene(root):
    add_required_plugins(root)
    root.gravity = GRAVITY
    root.dt = TIME_STEP
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1.0e-6, maxIterations=500)
    root.addObject(
        "VisualStyle",
        displayFlags=(
            "showVisualModels showBehaviorModels showForceFields "
            "showMechanicalMappings hideCollisionModels"
        ),
    )
    root.addObject("BackgroundSetting", color=[0.08, 0.09, 0.11, 1.0])

    systems = []
    if COMPARE_RUN_MODE in ("both", "taylor1_zeta"):
        systems.append(add_shell_system(
            root, "Taylor1ZetaShell", "taylor1_zeta", 0.0, [0.20, 0.62, 0.96, 0.78]
        ))
    if COMPARE_RUN_MODE in ("both", "exact_recursive"):
        systems.append(add_shell_system(
            root, "ExactRecursiveShell", "exact_recursive", COMPARISON_Y_OFFSET, [0.96, 0.42, 0.22, 0.78]
        ))
    root.addObject(ComparisonController(systems))
    return root
