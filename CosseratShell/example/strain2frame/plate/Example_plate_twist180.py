"""plate_twist180: native SOFA scene for its individual paper-video clip.

Parameters are explicit and match the saved native recording; SI units.
Open paused with SOFA 26.06 Qt, then press Animate. No trajectory playback.
"""

import sys
from pathlib import Path

sys.path.insert(
    0,
    str(
        next(
            parent
            for parent in Path(__file__).resolve().parents
            if (parent / "shell_scene").is_dir()
        )
    ),
)
from shell_scene.mc.native_scenes import shell_configuration, add_scene_loads
from shell_scene.mc.components import (
    add_required_plugins,
    add_scene_environment,
    add_shell_states,
    add_shell_elasticity,
    add_shell_observation,
    add_shell_inertia,
)
from shell_scene.solvers import add_shell_solver

PARAMETERS = {
    "inertia_model": "native_lumped",
    "time_step_tangent": "material",
    "rayleigh_stiffness": 0.2,
    "name": "plate_twist180",
    "geometry": "plate",
    "loading": "twist",
    "L": 0.2,
    "W": 0.08,
    "radius": 0.05,
    "h": 0.002,
    "E": 1000000.0,
    "nu": 0.3,
    "nx": 6,
    "axial_degree": 1,
    "modes": 6,
    "ypanels": 8,
    "gauss": 4,
    "sub": 2,
    "force_N": 0.0,
    "load_selector": 0,
    "max_rotation_deg": 180.0,
    "cable_shortening_m": [0.0, 0.0],
    "cable_y_fraction": [0.15, 0.85],
    "cable_offset_m": 0.008,
    "load_steps": 12,
    "time_step": 0.02,
    "ramp_duration": 6.0,
    "validation_duration_s": 10.0,
    "show_frames": True,
    "frame_scale": 0.009,
    "frame_rows": 3,
    "frame_stride": 4,
    "visual": True,
    "fast_projection": True,
}


def createScene(root):
    PARAMETERS["scene_file"] = __file__
    root.animate = False
    # SOFA environment and native time/constraint solvers.
    add_required_plugins(root)
    root.dt = PARAMETERS.get("time_step", 0.02)
    root.gravity = [0.0, 0.0, 0.0]
    add_scene_environment(root)
    # Keep tight native constraint convergence for the imposed rigid end bar.
    # The animation loop retains its default combined constraint solve.
    for component in root.objects:
        if component.getClassName() == "NNCGConstraintSolver":
            component.tolerance = 1e-11
    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        name="integrator",
        firstOrder=False,
        rayleighMass=PARAMETERS.get("rayleigh_mass", 0.2),
        rayleighStiffness=0.2,
    )
    add_shell_solver(solver, "CosseratBlockCholeskySolver")
    solver.addObject("GenericConstraintCorrection")

    # Independent strain/base states -> C6 force field -> mapped material frames
    # -> native lumped quadrature inertia. Display nodes have no independent mass.
    configuration = shell_configuration(PARAMETERS)
    shell = add_shell_states(solver, configuration)
    add_shell_elasticity(shell, configuration)
    add_shell_observation(shell, configuration)
    add_shell_inertia(shell, configuration)

    # Loads, prescribed end-bar motion or SoftRobots cable constraints.
    add_scene_loads(root, shell, PARAMETERS)
    return root
