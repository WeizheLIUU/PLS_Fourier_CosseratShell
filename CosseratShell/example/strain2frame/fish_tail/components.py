"""Fish-tail geometry, tendon routing and guide visuals; SOFA owns mechanics."""

from shell_scene.mc.components import (
    ShellConfiguration,
    add_frames,
    add_cable,
    cable_commands,
)


def add_guide_discs(
    shell,
    *,
    length=0.2,
    width=0.11,
    guides=9,
    base_offset=(0, 0, 0),
    half_heights=(0.01, 0.005),
    axial_width=0.0016,
    transverse_width=0.005,
    edge_indices=(0, 1),
):
    """Rectangular local-Y/Z guide plates, with no added mass or stiffness.

    The sofa2 identification geometry uses constant local-Y width and local-X
    thickness; only the local-Z length tapers with the cable-hole offset.
    Reuse an identical cable frame sample set when one already exists.
    """
    for side in edge_indices:
        y = side * width
        points = [[length * (i / (guides - 1)), y] for i in range(guides)]
        key = (tuple(map(tuple, points)), tuple(base_offset))
        source = shell.cable_frame_sources.get(key)
        if source is None:
            node, frames, _ = add_frames(
                shell.node,
                shell.base_node,
                shell.q,
                shell.base,
                shell.elastic,
                f"guide_discs_{side}",
                points,
                base_offset=base_offset,
            )
        else:
            frame_node, frames = source
            node = frame_node.addChild(f"guide_discs_{side}")
        vertices, triangles, indices = [], [], []
        for i in range(guides):
            half = half_heights[0] + (half_heights[1] - half_heights[0]) * i / (
                guides - 1
            )
            start = len(vertices)
            # Physical guide: thin in X, fixed width in Y, tapered length in Z.
            vertices.extend(
                [
                    [x, yy, zz]
                    for x in (-axial_width / 2, axial_width / 2)
                    for yy in (-transverse_width / 2, transverse_width / 2)
                    for zz in (-half, half)
                ]
            )
            indices.extend([i] * 8)
            for a, b, c in [
                (0, 1, 3),
                (0, 3, 2),
                (4, 6, 7),
                (4, 7, 5),
                (0, 4, 5),
                (0, 5, 1),
                (2, 3, 7),
                (2, 7, 6),
                (0, 2, 6),
                (0, 6, 4),
                (1, 5, 7),
                (1, 7, 3),
            ]:
                triangles.append([start + a, start + b, start + c])
        child = node.addChild("visual")
        model = child.addObject(
            "OglModel",
            name="discs",
            position=vertices,
            triangles=triangles,
            color=[0.60, 0.62, 0.08, 1.0],
        )
        child.addObject(
            "RigidMapping",
            input=frames.getLinkPath(),
            output=model.getLinkPath(),
            rigidIndexPerPoint=indices,
            globalToLocalCoords=False,
            mapForces=False,
        )


def fish_parameters(parameters=None):
    p = dict(
        dt=0.02,
        amplitude_m=0.018,
        frequency_hz=1.0,
        startup_s=1.0,
        density=1090.0,
        body_mass=0.3,
        body_axes=(0.16, 0.055, 0.035),
        thickness=0.0016,
        young_modulus=16678085.485809583,
        poisson_ratio=0.45,
        rayleigh_stiffness=0.002,
        rayleigh_mass=0.0,
        visual=True,
        nx=4,
        modes=3,
        panels=4,
        gauss=4,
        fluid=True,
        time_step_tangent="exact",
        fast_projection=True,
        assembly_threads=1,
        blas_threads=1,
        free_base=True,
        show_hull=True,
        show_frames=True,
        frame_scale=0.007,
        guide_half_heights_m=(0.01, 0.005),
        guide_count=9,
        guide_width_m=0.005,
        cable_clearance_m=0.001,
        active_cable_edges="both",
    )
    p.update(parameters or {})
    if p["free_base"] and p["active_cable_edges"] != "both":
        raise ValueError("The free fish requires both upper and lower cable pairs")
    p.setdefault(
        "base_offset_m", (p["body_axes"][0], 0, 0) if p["free_base"] else (0, 0, 0)
    )
    if not isinstance(p["guide_count"], int) or p["guide_count"] < 2:
        raise ValueError("guide_count must be an integer of at least two")
    fish_edge_indices(p)  # Validate the physical cable topology.
    return p


def fish_edge_indices(p):
    """Reference y=0 is the lower edge/Motor 2; y=width is upper/Motor 1."""
    choices = {"both": (0, 1), "lower": (0,), "upper": (1,)}
    try:
        return choices[p.get("active_cable_edges", "both")]
    except (KeyError, TypeError):
        raise ValueError("active_cable_edges must be both, upper or lower") from None


def fish_configuration(p):
    offset = tuple(p["base_offset_m"])
    return ShellConfiguration(
        geometry="hardware_fish",
        nx=p["nx"],
        axial_degree=p.get("axial_degree", 1),
        modes=p["modes"],
        panels=p.get("ypanels", p["panels"]),
        gauss=p["gauss"],
        sub=p.get("sub", 2),
        transverse_gauss=p.get("transverse_gauss", 0),
        width=0.11,
        thickness=p["thickness"],
        young_modulus=p["young_modulus"],
        poisson_ratio=p["poisson_ratio"],
        density=p["density"],
        inertia_model=p.get("inertia_model", "native_lumped"),
        fast_projection=p["fast_projection"],
        assembly_threads=p["assembly_threads"],
        time_step_tangent=p["time_step_tangent"],
        free_base=p["free_base"],
        body_mass=p["body_mass"],
        body_axes=p["body_axes"],
        base_pose=(*(-float(x) for x in offset), 0, 0, 0, 1),
        base_offset=offset,
        fluid=p["fluid"],
        visual=p["visual"],
    )


def add_fish_actuation(root, shell, p, *, automatic=True):
    """Build selected native cable pairs; one controller owns their commands."""
    offset = tuple(p["base_offset_m"])
    guides = p["guide_count"]
    lo, hi = p["guide_half_heights_m"]
    for i in (2 * side + local for side in fish_edge_indices(p) for local in (0, 1)):
        y = 0.11 * (i // 2)
        sign = -1 if i % 2 == 0 else 1
        offsets = [
            sign * (lo + (hi - lo) * j / (guides - 1) + p["cable_clearance_m"])
            for j in range(guides)
        ]
        add_cable(
            shell,
            name=f"cable_{i}",
            y=y,
            guides=guides,
            offset=offsets,
            base_offset=offset,
        )
    if automatic:
        cable_commands(
            root, shell.cables, p["amplitude_m"], p["frequency_hz"], p["startup_s"]
        )


def add_centroidal_translation(root, shell, p):
    """Use COM translation and body orientation as the free rigid coordinates.

    Native SOFA mappings transfer physical body/tail masses and forces. No
    body trajectory or stabilizing force is prescribed.
    """
    if not p["free_base"]:
        raise ValueError("Centroidal translation requires a free base")
    center_node = root.solver.addChild("centroid")
    center = center_node.addObject(
        "MechanicalObject",
        name="dofs",
        template="Rigid3d",
        position=shell.base.position.value.tolist(),
        tags="NoPicking",
    )
    shell.node.addChild(shell.base_node)
    center_node.addChild(shell.base_node)
    mapping = shell.base_node.addObject(
        "ShellCentroidBodyMapping",
        name="centroid_mapping",
        input1=shell.q.getLinkPath(),
        input2=center.getLinkPath(),
        output=shell.base.getLinkPath(),
        shell=shell.elastic.getLinkPath(),
        density=p["density"],
        baseOffset=list(p["base_offset_m"]),
        fixedMass=p["body_mass"],
        fixedFirstMoment=[0.0, 0.0, 0.0],
    )
    visited = set()

    def material_tangent(node):
        if node.getPathName() in visited:
            return
        visited.add(node.getPathName())
        for obj in node.objects:
            if obj.getClassName() == "CompatibleShellMapping":
                obj.geometricStiffness.value = False
            elif obj.getClassName() == "RigidMapping":
                obj.geometricStiffness.value = "None"
        for child in node.children:
            material_tangent(child)

    material_tangent(root.solver)
    return mapping


def add_fish_visuals(root, shell, p):
    """Mapped hull and rectangular guide plates; visuals do not add mechanics."""
    offset = tuple(p["base_offset_m"])
    guides = p["guide_count"]
    shell.frames.showObject = p["visual"] and p["show_frames"]
    shell.frames.showObjectScale = p["frame_scale"]
    if p["visual"]:
        if p["show_hull"]:
            add_hull_visual(shell, p)
        add_guide_discs(
            shell,
            guides=guides,
            base_offset=offset,
            half_heights=p["guide_half_heights_m"],
            axial_width=p["thickness"],
            transverse_width=p["guide_width_m"],
            edge_indices=fish_edge_indices(p),
        )
        if p["free_base"]:
            from .visuals import add_swimming_overlays

            add_swimming_overlays(root, shell, p)


def add_hull_visual(shell, p):
    from example.strain2frame.fish_tail.body_visuals import ellipsoid_mesh

    vertices, triangles = ellipsoid_mesh(p["body_axes"])
    view = shell.base_node.addChild("visual")
    model = view.addObject(
        "OglModel",
        name="body",
        position=vertices.tolist(),
        triangles=triangles,
        color=[0.62, 0.66, 0.69, 1],
    )
    view.addObject(
        "RigidMapping",
        input=shell.base.getLinkPath(),
        output=model.getLinkPath(),
        globalToLocalCoords=False,
    )
