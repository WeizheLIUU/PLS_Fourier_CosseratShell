"""Bare fish-tail shell under opposite world-Z forces at the trailing-edge corners; SI, native SOFA.

Nominal bare-shell simulation matching the saved CalculiX comparison geometry.
Nominal E=10 MPa; independent of the identified physical specimen parameters.
No cable, guide plate, fluid force or hardware connection is present.
Start Animate in the native Qt window to ramp the prescribed forces.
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
from example.strain2frame.fish_tail.validation import add_tip_force_ramp


PARAMETERS = dict(
    dt=0.02,
    nx=6,
    axial_degree=1,  # Continuous piecewise-linear primary strain along X.
    modes=6,
    panels=8,
    gauss=4,
    sub=2,
    young_modulus=10.0e6,
    poisson_ratio=0.45,
    thickness=0.0016,
    shear_correction=(5.0 / 6.0),
    drilling_correction=0.7,
    density=1000.0,
    assembly_threads=2,
    blas_threads=1,
    rayleigh_stiffness=0.02,
    rayleigh_mass=1.0,
    lower_tip_force_N=-0.005,
    upper_tip_force_N=0.005,
    ramp_duration_s=2.0,
    automatic_load=True,
    visual=True,
)


def createScene(root):
    root.animate = False
    from shell_scene.mc.components import (
        ShellConfiguration,
        setup,
        add_shell_states,
        add_shell_elasticity,
        add_shell_observation,
        add_shell_inertia,
        add_frames,
    )

    p = PARAMETERS
    solver = setup(
        root,
        dt=p["dt"],
        rayleigh_stiffness=p["rayleigh_stiffness"],
        rayleigh_mass=p["rayleigh_mass"],
        blas_threads=p["blas_threads"],
    )
    configuration = ShellConfiguration(
        geometry="hardware_fish",
        length=0.2,
        width=0.11,
        nx=p["nx"],
        axial_degree=p["axial_degree"],
        modes=p["modes"],
        panels=p["panels"],
        gauss=p["gauss"],
        sub=p["sub"],
        thickness=p["thickness"],
        young_modulus=p["young_modulus"],
        poisson_ratio=p["poisson_ratio"],
        shear_correction=p.get("shear_correction", 5.0 / 6.0),
        drilling_correction=p.get("drilling_correction", 0.7),
        density=p["density"],
        inertia_model="native_lumped",
        time_step_tangent="material",
        assembly_threads=p["assembly_threads"],
        visual=p["visual"],
    )
    shell = add_shell_states(solver, configuration)
    add_shell_elasticity(shell, configuration)
    add_shell_observation(shell, configuration)
    add_shell_inertia(shell, configuration)
    node, frames, mapping = add_frames(
        shell.node,
        shell.base_node,
        shell.q,
        shell.base,
        shell.elastic,
        "tip_loads",
        points=[[0.2, 0.0], [0.2, 0.11]],
        show=p["visual"],
        geometric_stiffness=False,
    )
    load = node.addObject(
        "ConstantForceField",
        name="tip_forces",
        template="Rigid3d",
        indices=[0, 1],
        forces=[[0.0] * 6, [0.0] * 6],
    )
    if p["visual"]:
        from shell_scene.mc.native_visuals import add_load_arrows

        add_load_arrows(root, frames, load, length=0.035)
    if p["automatic_load"]:
        add_tip_force_ramp(root, load, p)
    return root
