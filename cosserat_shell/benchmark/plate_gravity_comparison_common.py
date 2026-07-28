"""Shared mechanics for the plate-gravity dynamic/static comparison.

The geometry and physical parameters intentionally match
``Example_plate_gravity.py``.  This module is not a new shell model; it only
provides two solver entry points so their equilibria can be compared without
mixing two animation loops in one SOFA root node.
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
from pathlib import Path
import json

import numpy as np
import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.mechanics import material_value
from shell_scene.parameters import (
    BoundaryParameters,
    DynamicsParameters,
    MassParameters,
    MaterialParameters,
    VisualParameters,
)
from shell_scene.wing import WingGeometryParameters, WingShellGeometry


GEOMETRY = WingShellGeometry(WingGeometryParameters(
    rods=8,
    sections=8,
    transverse_refinement=1,
    radius=0.1,
    rod_radius=0.002,
    mode="custom",
    closed=False,
    width=0.2,
    length=0.4,
    layout_enabled=True,
    layout_preset="fan",
    root_y=-0.10,
    span=0.28,
    root_chord=0.2,
    tip_chord=0.42 * 0.2,
    leading_edge_sweep=0.045,
    dihedral=0.012,
    taper_exponent=0.85,
    span_distribution_exponent=1.15,
    samples_per_strip=2,
    samples_per_section=2,
))
DYNAMICS = DynamicsParameters(
    time_step=0.01,
    first_order_relaxation=False,
    rayleigh_mass=0.05,
    rayleigh_stiffness=0.05,
    gravity=(0.0, 0.0, -98.0),
)
MASS = MassParameters(
    density=1.0,
    thickness=0.01,
    drilling_alpha=1.0,
    cylinder_scale=80.0,
    plate_scale=1.0,
    consistent_shell_gravity=True,
)
MATERIAL = MaterialParameters(
    cylinder_young_modulus=2.0e6,
    plate_young_modulus=2.0e6,
    poisson_ratio=0.3,
    thickness=0.01,
    shear_correction=5.0 / 6.0,
    drilling_correction=0.7,
    constitutive_model="six_parameter",
)
BOUNDARY = BoundaryParameters(
    clamp_base=True,
    clamp_stiffness=1.0e10,
    mouse_button="Left",
    mouse_stiffness=300.0,
    mouse_arrow_size=0.01,
)
BASE = {
    "states_are_independent": True,
    "clamp_stiffness": 1.0e10,
    "assemble_forces": False,
    "assemble_tangent": False,
    "assemble_mass": False,
}
VISUAL = VisualParameters(
    show_rigid_frames=True,
    show_rod_centerlines=True,
    rigid_frame_scale=0.01,
    rod_line_width=0.01,
)


def _write_json(path, payload):
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[plate-gravity-comparison] wrote {output}")


class DynamicResultRecorder(Sofa.Core.Controller):
    """Record the dynamic equilibrium once the tip position and speed settle."""

    def __init__(self, root, tip_mo, output_path, max_steps, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.listening.value = True
        self.root = root
        self.tip_mo = tip_mo
        self.output_path = str(output_path)
        self.max_steps = int(max_steps)
        self.step = 0
        self.previous = None
        self.stable_steps = 0
        self.written = False

    def onAnimateEndEvent(self, _event):
        if self.written:
            return
        self.step += 1
        position = np.asarray(self.tip_mo.position.value, dtype=float)[-1, :3]
        velocity = np.asarray(self.tip_mo.velocity.value, dtype=float)[-1, :3]
        increment = float(np.linalg.norm(position - self.previous)) if self.previous is not None else float("inf")
        speed = float(np.linalg.norm(velocity))
        self.previous = position.copy()
        if increment < 1.0e-9 and speed < 1.0e-7:
            self.stable_steps += 1
        else:
            self.stable_steps = 0
        if self.stable_steps >= 30 or self.step >= self.max_steps:
            _write_json(self.output_path, {
                "case": "plate_gravity",
                "solver": "EulerImplicitSolver dynamic relaxation",
                "converged": self.stable_steps >= 30,
                "steps": self.step,
                "tip_position": position.tolist(),
                "tip_velocity": velocity.tolist(),
                "tip_increment": increment,
                "stable_steps": self.stable_steps,
                "geometry": {"rods": GEOMETRY.n_rods, "sections": GEOMETRY.sections},
                "gravity": list(DYNAMICS.gravity),
            })
            print(
                "[plate-gravity-dynamic] final tip position="
                + repr(position.tolist()),
                flush=True,
            )
            self.written = True


class StaticGravityContinuation(Sofa.Core.Controller):
    """Adaptively ramp gravity and retry failed Newton load levels."""

    def __init__(self, root, tip_mos, output_path, newton_solver, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.listening.value = True
        self.root = root
        self.tip_mos = list(tip_mos)
        self.output_path = str(output_path)
        self.newton_solver = newton_solver
        self.current_factor = 0.0
        self.step_factor = 0.05
        self.attempts = 0
        self.accepted_steps = 0
        self.written = False

    def onAnimateBeginEvent(self, _event):
        factor = min(1.0, self.current_factor + self.step_factor)
        self.root.gravity = [factor * value for value in DYNAMICS.gravity]

    def onAnimateEndEvent(self, _event):
        if self.written:
            return
        self.attempts += 1
        status = str(self.newton_solver.status.value)
        target_factor = min(1.0, self.current_factor + self.step_factor)
        converged = status.startswith("Converged")
        print(
            "[plate-gravity-static] attempt=%d target=%.6f status=%s"
            % (self.attempts, target_factor, status),
            flush=True,
        )
        if converged:
            self.current_factor = target_factor
            self.accepted_steps += 1
            self.step_factor = min(0.10, self.step_factor * 1.25)
        else:
            self.step_factor *= 0.5

        if self.current_factor < 1.0 - 1.0e-12 and self.step_factor >= 1.0e-4 and self.attempts < 600:
            return

        positions = [
            np.asarray(frame_mo.position.value, dtype=float)[-1, :3].tolist()
            for frame_mo in self.tip_mos
        ]
        position = positions[-1]
        _write_json(self.output_path, {
            "case": "plate_gravity",
            "solver": "StaticSolver + NewtonRaphsonSolver",
            "continuation_completed": self.current_factor >= 1.0 - 1.0e-12,
            "converged": self.current_factor >= 1.0 - 1.0e-12 and converged,
            "newton_status": status,
            "attempts": self.attempts,
            "accepted_load_steps": self.accepted_steps,
            "final_load_factor": self.current_factor,
            "tip_position": position,
            "tip_positions_all_rods": positions,
            "tip_velocity": [0.0, 0.0, 0.0],
            "geometry": {"rods": GEOMETRY.n_rods, "sections": GEOMETRY.sections},
            "gravity": list(DYNAMICS.gravity),
        })
        print(
            "[plate-gravity-static] final load factor=%.6f final tip position=%s"
            % (self.current_factor, repr(position)),
            flush=True,
        )
        self.written = True


def _add_solver(root, mode):
    if mode == "dynamic":
        root.addObject("FreeMotionAnimationLoop")
        root.addObject("NNCGConstraintSolver", tolerance=1.0e-6, maxIterations=500)
    elif mode == "static":
        root.addObject("DefaultAnimationLoop")
    else:
        raise ValueError(f"unknown solver mode: {mode}")

    solver = root.addChild("solver")
    if mode == "dynamic":
        solver.addObject(
            "EulerImplicitSolver",
            name="time_integrator",
            firstOrder=DYNAMICS.first_order_relaxation,
            rayleighMass=DYNAMICS.rayleigh_mass,
            rayleighStiffness=DYNAMICS.rayleigh_stiffness,
        )
        add_linear_solver(solver)
        solver.addObject("GenericConstraintCorrection")
        return solver, None
    else:
        newton = solver.addObject(
            "NewtonRaphsonSolver",
            name="newton_solver",
            maxNbIterationsNewton=80,
            maxNbIterationsLineSearch=20,
            # This is a residual norm threshold; SOFA logs its square.  It is
            # only a stopping tolerance for the static Newton solve.
            absoluteResidualStoppingThreshold=1.0e-4,
            relativeInitialStoppingThreshold=-1.0,
            relativeSuccessiveStoppingThreshold=-1.0,
            lineSearchCoefficient=0.25,
            updateStateWhenDiverged=False,
            warnWhenDiverge=True,
            warnWhenLineSearchFails=False,
        )
        solver.addObject("StaticSolver", name="static_solver", newtonSolver=newton.getLinkPath())
        add_linear_solver(solver)
        return solver, newton


def _add_rod_states(solver):
    rod_state_paths = []
    base_state_paths = []
    frame_mos = []
    for rod in range(GEOMETRY.n_rods):
        rod_node = solver.addChild(f"rod_{rod}_strain")
        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[GEOMETRY.rod_frame_positions(rod)[0]],
            showObject=False,
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
            tags="NoPicking",
        )
        base_state_paths.append(base_mo.getLinkPath())
        if BOUNDARY.clamp_base:
            base_node.addObject(
                "RestShapeSpringsForceField",
                name="base_spring",
                stiffness=BASE["clamp_stiffness"],
                angularStiffness=BASE["clamp_stiffness"],
                external_points=[0],
                mstate="@base_mo",
                points=[0],
                template="Rigid3d",
            )

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=GEOMETRY.rod_frame_positions(rod),
            showObject=VISUAL.show_rigid_frames,
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
        )
        frame_mos.append(frames_mo)
        if BOUNDARY.clamp_base:
            frame_node.addObject(
                "RestShapeSpringsForceField",
                name="frame_base_spring",
                stiffness=BASE["clamp_stiffness"],
                angularStiffness=BASE["clamp_stiffness"],
                external_points=[0],
                mstate="@FramesMO",
                points=[0],
                template="Rigid3d",
            )
        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=GEOMETRY.shell_q_rest_positions()[:GEOMETRY.sections],
            tags="NoPicking",
        )
        rod_state_paths.append(rod_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            curv_abs_input=GEOMETRY.curv_abs(rod),
            curv_abs_output=GEOMETRY.curv_abs(rod),
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
            debug=0,
            radius=GEOMETRY.rod_radius,
            color=[0.0, 0.8, 0.25, 0.8],
        )
    return rod_state_paths, base_state_paths, frame_mos


def build_scene(root, mode, output_path, max_steps=2500):
    add_required_plugins(root)
    root.gravity = [0.0, 0.0, 0.0] if mode == "static" else list(DYNAMICS.gravity)
    root.dt = DYNAMICS.time_step if mode == "dynamic" else 1.0
    root.addObject("BackgroundSetting", color="1 1 1 0")
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels hideMechanicalMappings hideCollisionModels")
    solver, newton_solver = _add_solver(root, mode)
    rod_state_paths, base_state_paths, frame_mos = _add_rod_states(solver)
    mass_scale = material_value(GEOMETRY, cylinder=MASS.cylinder_scale, plate=MASS.plate_scale)

    shell_q = solver.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject", template="Vec6d", name="q",
        position=GEOMETRY.shell_q_rest_positions(), tags="NoPicking",
    )
    shell_q.addObject("StrainAssemblyMapping", input=" ".join(rod_state_paths), output=shell_q_mo.getLinkPath())
    shell_q.addObject(
        "ShellHookeLawForceField",
        template="Vec6d", name="shell_force",
        nRods=GEOMETRY.n_rods, nSections=GEOMETRY.sections,
        length=GEOMETRY.length, rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius, geometryMode=GEOMETRY.mode, width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions, closed=GEOMETRY.is_closed,
        youngModulus=material_value(GEOMETRY, cylinder=MATERIAL.cylinder_young_modulus, plate=MATERIAL.plate_young_modulus),
        poissonRatio=MATERIAL.poisson_ratio, shellThickness=MATERIAL.thickness,
        shearCorrection=MATERIAL.shear_correction, drillingCorrection=MATERIAL.drilling_correction,
        useBaseFrameStatesInAssembly=BASE["states_are_independent"],
        baseFrameStatesAreIndependent=BASE["states_are_independent"],
        assembleBaseFrameForces=BASE["assemble_forces"],
        assembleBaseFrameTangent=BASE["assemble_tangent"],
        baseFrameStates=" ".join(base_state_paths),
    )
    shell_q.addObject(
        "CosseratMass",
        template="Vec6d", name="cosserat_mass",
        nRods=GEOMETRY.n_rods, nSections=GEOMETRY.sections,
        length=GEOMETRY.length, rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius, geometryMode=GEOMETRY.mode, width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions, closed=GEOMETRY.is_closed,
        density=MASS.density, shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha, massScale=mass_scale,
        enableConsistentGravity=MASS.consistent_shell_gravity,
        useBaseFrameStatesInAssembly=BASE["states_are_independent"],
        baseFrameStatesAreIndependent=BASE["states_are_independent"],
        assembleBaseFrameMass=BASE["assemble_mass"],
        baseFrameStates=" ".join(base_state_paths),
    )

    shell = solver.addChild("shell_surface")
    shell.addObject("MeshTopology", name="shell_topology", quads=GEOMETRY.surface_quads())
    shell_mo = shell.addObject(
        "MechanicalObject", template="Vec3d", name="shell_points",
        position=GEOMETRY.surface_positions(), showObject=False, tags="NoPicking",
    )
    shell.addObject(
        "ShellGaussPointMapping", template="Vec6d,Vec3d",
        input=shell_q_mo.getLinkPath(), output=shell_mo.getLinkPath(),
        baseFrameStates=" ".join(base_state_paths),
        nRods=GEOMETRY.n_rods, nSections=GEOMETRY.sections,
        length=GEOMETRY.length, rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius, geometryMode=GEOMETRY.mode, width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions, samplesPerStrip=GEOMETRY.samples_per_strip,
        samplesPerSection=GEOMETRY.samples_per_section, closed=GEOMETRY.is_closed,
        drawPoints=False,
    )
    visual = shell.addChild("visual")
    visual.addObject(
        "OglModel", template="Vec3d", name="Visual",
        quads="@../shell_topology.quads", color=[0.18, 0.55, 0.95, 0.55],
    )
    visual.addObject("IdentityMapping", input="@../shell_points", output="@Visual")

    tip_mo = frame_mos[-1]
    if mode == "dynamic":
        root.addObject(DynamicResultRecorder(root, tip_mo, output_path, max_steps, name="dynamic_result"))
    else:
        solver.addObject(StaticGravityContinuation(root, frame_mos, output_path, newton_solver, name="static_result"))
    return root
