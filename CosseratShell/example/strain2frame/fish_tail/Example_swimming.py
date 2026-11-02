"""Free fish driven by synchronized upper/lower tendon pairs.

SOFA solves the free rigid body and the compatible-strain tail. Water loads act
on the tail only. Gravity and hydrostatics are omitted; there are no lateral
fins, auxiliary actuators, depth controller or prescribed body trajectory.
Open paused in the native Qt GUI, then press Animate.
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
    setup,
    add_shell_states,
    add_shell_elasticity,
    add_shell_observation,
    add_shell_inertia,
)
from example.strain2frame.fish_tail.components import (
    fish_parameters,
    fish_configuration,
    add_fish_actuation,
    add_centroidal_translation,
    add_fish_visuals,
)

PARAMETERS = dict(
    inertia_model="native_lumped",
    dt=0.02,
    thickness=0.0016,
    young_modulus=16678085.485809583,
    poisson_ratio=0.45,
    density=1090.0,
    nx=6,
    axial_degree=1,
    modes=6,
    panels=8,
    gauss=4,
    assembly_threads=2,
    blas_threads=1,
    guide_count=9,
    free_base=True,
    active_cable_edges="both",
    amplitude_m=0.022,  # Same travel amplitude and phase on the two edges.
    frequency_hz=1.0,
    startup_s=2.0,
    time_step_tangent="material",
    fast_projection=True,
    rayleigh_stiffness=0.02,
    fluid=True,
    visual=True,
    follow_camera=True,
    body_mass=0.3,
    body_axes=(0.16, 0.055, 0.035),
    validation_duration_s=70.0,
    grid_bounds_m=(-4.0, 1.0, -1.0, 1.0),
    show_frames=True,
)


def createScene(root):
    root.animate = False
    p = fish_parameters(PARAMETERS)
    solver = setup(
        root,
        dt=p["dt"],
        gravity=(0.0, 0.0, 0.0),
        rayleigh_stiffness=p["rayleigh_stiffness"],
        blas_threads=p["blas_threads"],
    )
    configuration = fish_configuration(p)
    shell = add_shell_states(solver, configuration)
    add_shell_elasticity(shell, configuration)
    add_shell_observation(shell, configuration)
    add_shell_inertia(shell, configuration)
    add_fish_actuation(root, shell, p)
    add_centroidal_translation(root, shell, p)
    add_fish_visuals(root, shell, p)
    root.animate = False
    return root
