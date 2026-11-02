"""Fixed-base PLS--Fourier fish, actual encoder feedback from the motor driver.

Start paused in native SOFA Qt; click Animate to consume ROS samples.
No serial port, hardware commands or automatic oscillation are created.
Edit PARAMETERS directly; dt=0.02 and the current physical material settings.
"""

import sys
from pathlib import Path

sys.path.insert(
    0,
    str(
        next(
            p for p in Path(__file__).resolve().parents if (p / "shell_scene").is_dir()
        )
    ),
)
from dataclasses import replace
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
    fish_edge_indices,
    add_fish_actuation,
    add_fish_visuals,
)
from shell_scene.solvers import add_shell_solver
from shell_scene.mc.native_visuals import configure_camera

PARAMETERS = dict(
    dt=0.02,
    nx=6,
    axial_degree=1,
    modes=6,
    panels=8,
    gauss=4,
    thickness=0.0016,
    young_modulus=38.66e6,
    poisson_ratio=0.45,
    density=1111.8273001951645,
    shear_correction=5.0 / 6.0,
    drilling_correction=0.12,
    inertia_model="native_lumped",
    time_step_tangent="material",
    assembly_threads=2,
    blas_threads=1,
    fast_projection=True,
    rayleigh_stiffness=0.02,
    rayleigh_mass=0.0,
    gravity_m_s2=(0.0, -9.80665, 0.0),
    # Motor 2: lower edge; Motor 1: upper edge. Use "lower" or "upper"
    # if only that motor's antagonistic cable pair is installed.
    active_cable_edges="both",
    amplitude_m=0.0,  # Only the ROS bridge writes cable travel.
    guide_count=9,
    guide_half_heights_m=(0.01, 0.005),
    guide_width_m=0.005,
    cable_clearance_m=0.001,
    fluid=False,
    free_base=False,
    show_hull=False,
    visual=True,
    show_frames=False,
    frame_scale=0.004,
    camera_target_m=(0.10, 0.0, 0.03),
    camera_offset_m=(0.46, 0.14, 0.20),
)


def createScene(root):
    root.animate = False
    p = fish_parameters(PARAMETERS)
    root.animate = False
    add_required_plugins(root, blas_threads=p["blas_threads"])
    root.dt = p["dt"]
    root.gravity = list(p["gravity_m_s2"])
    add_scene_environment(root)
    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        name="integrator",
        firstOrder=False,
        rayleighMass=p["rayleigh_mass"],
        rayleighStiffness=p["rayleigh_stiffness"],
    )
    add_shell_solver(solver, "CosseratBlockCholeskySolver")
    solver.addObject("GenericConstraintCorrection")
    configuration = replace(
        fish_configuration(p),
        shear_correction=p["shear_correction"],
        drilling_correction=p["drilling_correction"],
    )
    shell = add_shell_states(solver, configuration)
    add_shell_elasticity(shell, configuration)
    add_shell_observation(shell, configuration)
    add_shell_inertia(shell, configuration)
    add_fish_actuation(root, shell, p, automatic=False)
    from hardware.ros_motor_sofa.sofa_bridge import add_ros_cable_control

    add_ros_cable_control(
        root, shell, mode="hardware", edge_indices=fish_edge_indices(p)
    )
    add_fish_visuals(root, shell, p)
    target = p["camera_target_m"]
    eye = [a + b for a, b in zip(target, p["camera_offset_m"])]
    configure_camera(root, eye=eye, target=target)
    return root
