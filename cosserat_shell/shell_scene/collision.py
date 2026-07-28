"""Named builders for shell and static-triangle collision models."""


def floor_positions(*, length, size, z, margin=0.10):
    half = 0.5 * size
    return [
        [-margin, -half, z],
        [length + margin, -half, z],
        [length + margin, half, z],
        [-margin, half, z],
    ]


def add_static_triangle_floor(root, *, positions, color):
    """Add the visible and collidable static floor used by shell examples."""
    floor = root.addChild("floor")
    floor.addObject(
        "MeshTopology",
        name="floor_topology",
        position=positions,
        triangles=[[0, 1, 2], [0, 2, 3]],
    )
    mechanical = floor.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="floor_mo",
        position=positions,
        showObject=False,
        tags="NoPicking",
    )
    collision = floor.addChild("collision")
    collision.addObject("MeshTopology", src="@../floor_topology")
    collision_mo = collision.addObject(
        "MechanicalObject", template="Vec3d", name="floor_collision_mo", src="@../floor_mo"
    )
    collision.addObject("TriangleCollisionModel", name="floor_triangle_collision", moving=False, simulated=False)
    collision.addObject("IdentityMapping", input=mechanical.getLinkPath(), output=collision_mo.getLinkPath())

    visual = floor.addChild("visual")
    visual_model = visual.addObject(
        "OglModel", template="Vec3d", name="Visual", triangles="@../floor_topology.triangles", color=color
    )
    visual.addObject("IdentityMapping", input=mechanical.getLinkPath(), output=visual_model.getLinkPath())
    return floor


def _checkerboard_triangles(quads, *, cells_per_strip, cells_per_axial_row, reverse_winding=False):
    """Split adjacent quads with a 2-D checkerboard diagonal pattern."""
    triangles = []
    for cell, quad in enumerate(quads):
        a, b, c, d = quad
        strip = cell // cells_per_strip
        local = cell % cells_per_strip
        axial = local // cells_per_axial_row
        transverse = local % cells_per_axial_row
        if (strip + axial + transverse) % 2 == 0:
            triangles.extend(([a, b, c], [a, c, d]))
        else:
            triangles.extend(([a, b, d], [b, c, d]))
    if reverse_winding:
        return [triangle[::-1] for triangle in triangles]
    return triangles


def add_shell_collision(
    shell_node,
    *,
    geometry,
    frame_paths,
    group,
    triangle,
    line,
    point,
    self_collision=False,
    reverse_winding=False,
):
    """Create two mapped collision triangles per frame patch."""
    if not triangle and not line and not point:
        return None

    # Keep the collision grid on the frame patch corners: four frame points
    # and two triangles per patch.  Only the diagonal pattern is staggered.
    samples_per_strip = 1
    samples_per_section = 1
    collision_points = geometry.surface_positions(samples_per_strip=1, samples_per_section=1)
    collision_quads = geometry.surface_quads(samples_per_strip=1, samples_per_section=1)
    collision_triangles = _checkerboard_triangles(
        collision_quads,
        cells_per_strip=max(1, int(geometry.sections)),
        cells_per_axial_row=1,
        reverse_winding=reverse_winding,
    )
    collision = shell_node.addChild("collision")
    collision.addObject(
        "MeshTopology",
        name="shell_collision_topology",
        # Do not also pass quads here. TriangleCollisionModel would split
        # them again with SOFA's default diagonal and duplicate our pattern.
        triangles=collision_triangles,
    )
    collision_mo = collision.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_collision_points",
        position=collision_points,
        showObject=False,
        showIndices=False,
    )
    if triangle:
        collision.addObject(
            "TriangleCollisionModel", name="shell_triangle_collision", group=group, selfCollision=self_collision
        )
    if line:
        collision.addObject("LineCollisionModel", name="shell_line_collision", group=group, selfCollision=self_collision)
    if point:
        collision.addObject("PointCollisionModel", name="shell_point_collision", group=group, selfCollision=self_collision)
    collision.addObject(
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        name="shell_frame_collision_mapping",
        input=" ".join(frame_paths),
        output=collision_mo.getLinkPath(),
        samplesPerStrip=samples_per_strip,
        samplesPerSection=samples_per_section,
        closed=geometry.is_closed,
    )
    return collision
