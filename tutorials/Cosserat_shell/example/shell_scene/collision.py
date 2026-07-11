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


def add_shell_collision(shell_node, shell_mo, *, points, group, triangle, line, point, self_collision=False):
    """Map a shell surface MechanicalObject to SOFA collision primitives."""
    if not triangle and not line and not point:
        return None
    collision = shell_node.addChild("collision")
    collision.addObject("MeshTopology", name="shell_collision_topology", src="@../shell_topology")
    collision_mo = collision.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_collision_points",
        position=points,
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
    collision.addObject("IdentityMapping", name="shell_collision_mapping", input=shell_mo.getLinkPath(), output=collision_mo.getLinkPath())
    return collision
