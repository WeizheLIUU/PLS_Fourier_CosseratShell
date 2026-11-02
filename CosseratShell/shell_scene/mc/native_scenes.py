"""SOFA-only scene assembly for prescribed loads and cable commands.

These are transient simulations. Static reference solutions and their convergence
are separate from the time step; an animation step is not an equilibrium solve.
"""

from math import pi, sin, cos

import numpy as np

from .components import add_cable, add_frames, add_shell, setup, ShellConfiguration


def shell_configuration(parameters):
    p = dict(parameters)
    geometry = p["geometry"]
    loading = p["loading"]
    if loading not in ("force", "cables", "twist"):
        raise ValueError("Native scene supports force, cable, or rotating-bar loading")
    if geometry not in (
        "plate",
        "half_cylinder",
        "closed_cylinder",
        "hardware_fish",
        "fish_fin",
        "parametric",
        "spherical_patch",
    ):
        raise ValueError("Unsupported native Compatible reference geometry")
    return ShellConfiguration(
        geometry=geometry,
        nx=p["nx"],
        axial_degree=p.get("axial_degree", 1),
        modes=p["modes"],
        transverse_basis=p.get("transverse_basis", "fourier"),
        periodic=p.get("periodic", False),
        reference_primary_strain=p.get("reference_primary_strain", (0, 0, 0, 1, 0, 0)),
        reference_root_strain=p.get("reference_root_strain", (0, 0, 0, 0, 1, 0)),
        reference_strain_modes=p.get("reference_strain_modes"),
        transverse_degree=p.get("transverse_degree", 4),
        transverse_cells=p.get("transverse_cells", 4),
        transverse_gauss=p.get("transverse_gauss", 0),
        panels=p["ypanels"],
        gauss=p["gauss"],
        sub=p.get("sub", 2),
        assembly_threads=p.get("assembly_threads", 1),
        fast_projection=p.get("fast_projection", True),
        inertia_model=p.get("inertia_model", "native_lumped"),
        length=p["L"],
        width=p.get("W", 0.08),
        radius=p.get("radius", 0.05),
        thickness=p["h"],
        young_modulus=p["E"],
        poisson_ratio=p["nu"],
        density=p.get("density", 1000),
        visual=p.get("visual", True),
        time_step_tangent=p.get("time_step_tangent", "exact"),
        tip_width=p.get("tip_width", 0.18),
        center_shortening=p.get("center_shortening_fraction", 0.45),
        notch_sigma=p.get("notch_sigma_m", 0.034),
        clamp_cut=p.get("clamp_cut_m", 0.001),
    )


def add_scene_loads(root, shell, parameters):
    """Native loads and constraints; the controller writes external commands only."""
    import Sofa.Core

    p = dict(parameters)
    geometry, loading = p["geometry"], p["loading"]
    shell.frames.showObject = p.get("show_frames", True)
    shell.frames.showObjectScale = p.get("frame_scale", 0.009)
    commands = []
    if loading == "force":
        selector = p["load_selector"]
        if selector not in (1, 2, 3, 4):
            raise ValueError(
                "Native load selectors: 1 tip z, 2 tip x, 3 corner z, 4 center -z"
            )
        width = (
            p["radius"] * (2 * pi if geometry == "closed_cylinder" else pi)
            if "cylinder" in geometry
            else (
                2 * pi * p["radius"]
                if geometry == "spherical_patch"
                else p.get("W", 0.08)
            )
        )
        if selector in (3, 4):
            positions = [[p["L"], width if selector == 3 else width / 2]]
            weights = [1.0]
        else:
            nodes, weights_gauss = np.polynomial.legendre.leggauss(p["gauss"])
            positions, weights = [], []
            for panel in range(p["ypanels"]):
                for node, weight in zip(nodes, weights_gauss):
                    positions.append(
                        [p["L"], width * (panel + (node + 1) / 2) / p["ypanels"]]
                    )
                    weights.append(weight / (2 * p["ypanels"]))
        node, frames, _ = add_frames(
            shell.node,
            shell.base_node,
            shell.q,
            shell.base,
            shell.elastic,
            "tip_load",
            positions,
        )
        force = node.addObject(
            "ConstantForceField",
            name="load",
            template="Rigid3d",
            indices=list(range(len(positions))),
            forces=[[0.0] * 6] * len(positions),
        )
        target = np.zeros((len(positions), 6))
        target[:, 0 if selector == 2 else 2] = (
            np.array(weights) * p["force_N"] * (-1 if selector == 4 else 1)
        )
    elif loading == "twist":
        if geometry != "plate":
            raise ValueError("The rotating end bar is defined for a plate")
        width = p["W"]
        tip_node, tip_frames, _ = add_frames(
            shell.node,
            shell.base_node,
            shell.q,
            shell.base,
            shell.elastic,
            "end_bar_frames",
            [[p["L"], width / 2], [p["L"], 0], [p["L"], width]],
        )
        if p.get("time_step_tangent", "exact") == "material":
            # Gauss-Newton time-step approximation at the prescribed fixture;
            # constraint positions and Jacobian transpose remain exact.
            tip_node.mapping.geometricStiffness = False
        points_node = tip_node.addChild("end_points")
        tip_points = points_node.addObject(
            "MechanicalObject",
            name="points",
            template="Vec3d",
            tags="NoPicking",
            position=[[0.0, 0.0, 0.0]] * 2,
        )
        points_node.addObject(
            "RigidMapping",
            input=tip_frames.getLinkPath(),
            output=tip_points.getLinkPath(),
            rigidIndexPerPoint=[1, 2],
            globalToLocalCoords=False,
            applyRestPosition=True,
        )
        fixture = root.addChild("prescribed_bar")
        center_node = fixture.addChild("center")
        center_target = center_node.addObject(
            "MechanicalObject",
            name="target",
            template="Rigid3d",
            tags="NoPicking",
            position=[[p["L"], width / 2, 0.0, 0.0, 0.0, 0.0, 1.0]],
        )
        center_node.addObject("FixedProjectiveConstraint", indices=[0])
        end_node = fixture.addChild("ends")
        ends_target = end_node.addObject(
            "MechanicalObject",
            name="target",
            template="Vec3d",
            tags="NoPicking",
            position=[[p["L"], 0.0, 0.0], [p["L"], width, 0.0]],
        )
        end_node.addObject("FixedProjectiveConstraint", indices=[0, 1])
        root.addObject(
            "BilateralLagrangianConstraint",
            name="bar_pose",
            template="Rigid3d",
            object1=tip_frames.getLinkPath(),
            object2=center_target.getLinkPath(),
            first_point=[0],
            second_point=[0],
        )
        root.addObject(
            "BilateralLagrangianConstraint",
            name="bar_ends",
            template="Vec3d",
            object1=tip_points.getLinkPath(),
            object2=ends_target.getLinkPath(),
            first_point=[0, 1],
            second_point=[0, 1],
        )
    else:
        if geometry == "hardware_fish":
            travel = p["motor_travel_m"]
            lo, hi = p.get("guide_half_heights_m", (0.01, 0.005))
            clearance = p.get("cable_clearance_m", 0.001)
            for i, y in enumerate((0, 0, p["W"], p["W"])):
                sign = -1 if i % 2 == 0 else 1
                offset = [
                    sign
                    * (lo + (hi - lo) * j / (p.get("guide_count", 9) - 1) + clearance)
                    for j in range(p.get("guide_count", 9))
                ]
                add_cable(
                    shell,
                    name=f"cable_{i}",
                    y=y,
                    length=p["L"],
                    guides=p.get("guide_count", 9),
                    offset=offset,
                )
                commands.append(travel[i // 2] * (1 if i % 2 == 0 else -1))
            if p.get("visual", True):
                from example.strain2frame.fish_tail.components import add_guide_discs

                add_guide_discs(
                    shell,
                    length=p["L"],
                    width=p["W"],
                    guides=p.get("guide_count", 9),
                    half_heights=p.get("guide_half_heights_m", (0.01, 0.005)),
                    axial_width=p["h"],
                    transverse_width=p.get("guide_width_m", 0.005),
                )
        else:
            for i, fraction in enumerate(p["cable_y_fraction"]):
                add_cable(
                    shell,
                    name=f"cable_{i}",
                    y=p["W"] * fraction,
                    length=p["L"],
                    guides=p.get("guide_count", 9),
                    offset=p["cable_offset_m"],
                )
                commands.append(p["cable_shortening_m"][i])

    class Ramp(Sofa.Core.Controller):
        def __init__(self):
            super().__init__(name="load_ramp")

        def onAnimateBeginEvent(self, event):
            duration = p.get("ramp_duration", 2.0 if loading == "twist" else 1.0)
            u = min(1.0, (float(root.time.value) + float(root.dt.value)) / duration)
            scale = u * u * (3 - 2 * u)
            if loading == "force":
                force.forces.value = (scale * target).tolist()
            elif loading == "twist":
                theta = scale * p["max_rotation_deg"] * pi / 180
                center = [
                    [p["L"], width / 2, 0.0, sin(theta / 2), 0.0, 0.0, cos(theta / 2)]
                ]
                ends = [
                    [
                        p["L"],
                        width / 2 + sign * width / 2 * cos(theta),
                        sign * width / 2 * sin(theta),
                    ]
                    for sign in (-1, 1)
                ]
                # These are prescribed fixture commands, outside the shell solve.
                center_target.position.value = center
                center_target.free_position.value = center
                ends_target.position.value = ends
                ends_target.free_position.value = ends
            else:
                for cable, command in zip(shell.cables, commands):
                    cable.value.value = [scale * command]

        def onResetEvent(self, event):
            if loading == "force":
                force.forces.value = np.zeros_like(target).tolist()
            elif loading == "twist":
                center_target.position.value = [
                    [p["L"], width / 2, 0.0, 0.0, 0.0, 0.0, 1.0]
                ]
                ends_target.position.value = [[p["L"], 0.0, 0.0], [p["L"], width, 0.0]]
            else:
                for cable in shell.cables:
                    cable.value.value = [0.0]

    root.addObject(Ramp())
    if p.get("visual", True):
        from .native_visuals import add_load_arrows, add_rotation_arrow

        if loading == "force" and p["force_N"] != 0:
            add_load_arrows(
                root,
                frames,
                force,
                aggregate=selector in (1, 2),
                tail_at_point=geometry == "half_cylinder",
                length=0.22 * p["L"],
            )
        gravity = np.asarray(root.gravity.value, dtype=float)
        if np.linalg.norm(gravity) > 0:
            add_load_arrows(
                root,
                shell.frames,
                gravity=gravity,
                gravity_position=[p["L"], 0.5 * p.get("W", 0.08), 0.4 * p["L"]],
                length=0.22 * p["L"],
                name="gravity_direction",
            )
        if loading == "twist":
            add_rotation_arrow(root, [p["L"], width / 2, 0.0], 0.68 * width)
    return shell


def create_native_scene(root, parameters):
    """Composable native simulation helper; public entries build each stage explicitly."""
    p = dict(parameters)
    solver = setup(
        root,
        dt=p.get("time_step", 0.02),
        rayleigh_stiffness=p.get("rayleigh_stiffness", 0.002),
        rayleigh_mass=p.get("rayleigh_mass", 0.0),
        linear_solver=p.get("linear_solver", "CosseratBlockCholeskySolver"),
        linear_solver_options=p.get("linear_solver_options"),
        blas_threads=p.get("blas_threads", 1),
    )
    shell = add_shell(solver, **vars(shell_configuration(p)))
    add_scene_loads(root, shell, p)
    return root
