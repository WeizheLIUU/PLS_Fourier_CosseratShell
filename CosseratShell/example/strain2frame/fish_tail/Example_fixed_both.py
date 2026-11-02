"""Paper video: fixed-base both cable drive, 12-mm travel, 0.5 Hz.

Native SOFA second-order implicit integration and SoftRobots CableConstraint.
No motor driver, serial connection or saved trajectory is opened.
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
from shell_scene.mc.components import (
    add_required_plugins,
    add_scene_environment,
    add_shell_states,
    add_shell_elasticity,
    add_shell_observation,
    add_shell_inertia,
)
from example.strain2frame.fish_tail.components import (
    fish_parameters,
    fish_configuration,
    add_fish_actuation,
    add_fish_visuals,
)
from shell_scene.solvers import add_shell_solver

PARAMETERS = {
    "inertia_model": "native_lumped",
    "thickness": 0.0016,
    "young_modulus": 16678085.485809583,
    "poisson_ratio": 0.45,
    "density": 1090.0,
    "nx": 6,
    "axial_degree": 1,
    "modes": 6,
    "panels": 8,
    "gauss": 4,
    "assembly_threads": 2,
    "blas_threads": 1,
    "guide_count": 9,
    "dt": 0.02,
    "active_cable_edges": "both",
    "amplitude_m": 0.012,
    "frequency_hz": 0.5,
    "startup_s": 2.0,
    "time_step_tangent": "material",
    "fast_projection": True,
    "rayleigh_stiffness": 0.02,
    "fluid": False,
    "free_base": False,
    "show_hull": False,
    "validation_duration_s": 12.0,
    "show_frames": True,
    "frame_scale": 0.007,
    "guide_half_heights_m": [0.01, 0.005],
    "guide_width_m": 0.005,
    "cable_clearance_m": 0.001,
    "visual": True,
    "time_step": 0.02,
}


def createScene(root):
    root.animate = False
    p = fish_parameters(PARAMETERS)
    add_required_plugins(root, blas_threads=p["blas_threads"])
    root.dt = p["dt"]
    root.gravity = [0.0, 0.0, 0.0]
    add_scene_environment(root)
    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        name="integrator",
        firstOrder=False,
        rayleighMass=p.get("rayleigh_mass", 0.0),
        rayleighStiffness=p["rayleigh_stiffness"],
    )
    add_shell_solver(solver, "CosseratBlockCholeskySolver")
    solver.addObject("GenericConstraintCorrection")

    # Fixed rigid base + compatible-strain tail, with native mapped point masses.
    configuration = fish_configuration(p)
    shell = add_shell_states(solver, configuration)
    add_shell_elasticity(shell, configuration)
    add_shell_observation(shell, configuration)
    add_shell_inertia(shell, configuration)

    # Four native CableConstraint components, rectangular guide plates and live views.
    add_fish_actuation(root, shell, p)
    add_fish_visuals(root, shell, p)
    # Y is vertical; the Z cable offsets produce left/right flapping.
    from shell_scene.mc.native_visuals import configure_camera

    configure_camera(root, eye=(0.34, 0.25, 0.40), target=(0.10, 0.0, 0.0))
    return root
