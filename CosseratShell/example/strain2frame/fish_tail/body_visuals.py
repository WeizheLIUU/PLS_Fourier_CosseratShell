"""Ordinary SOFA visual graph for a coupled MC fish; no visual mechanics.

The ellipsoid dimensions and mesh topology follow sofa3's fish robot example.
All tail vertices, material frames, guide boxes and routes come from one q.
"""

import numpy as np
from scipy.spatial.transform import Rotation

from shell_scene.mc.geometry import frame_indices, rigid_positions, surface_triangles
from .fluid_glyphs import arrow_mesh, spatial_samples

CAMERA_POSITION = np.array([0.38, 0.48, 0.82])
CAMERA_TARGET = np.array([-0.06, 0.0, 0.0])


def camera_orientation():
    """Original sofa2 world convention: Y up, Z lateral, X longitudinal."""
    forward = CAMERA_TARGET - CAMERA_POSITION
    forward /= np.linalg.norm(forward)
    right = np.cross(forward, [0.0, 1.0, 0.0])
    right /= np.linalg.norm(right)
    up = np.cross(right, forward)
    return Rotation.from_matrix(np.column_stack((right, up, -forward))).as_quat()


def mapped_visual(parent, name, positions, **appearance):
    """Drive OglModel through a SOFA mapping so its GPU buffers refresh.

    These externally assigned display samples carry no mass or force fields.
    The coupled body/strain model remains the only integrated mechanical state.
    """
    node = parent.addChild(name)
    points = node.addObject(
        "MechanicalObject",
        name="points",
        template="Vec3d",
        position=positions,
        showObject=False,
        tags="NoPicking",
    )
    view = node.addChild("visual")
    view.addObject("OglModel", name="model", position=positions, **appearance)
    view.addObject("IdentityMapping", input="@../points", output="@model")
    return points


def ellipsoid_mesh(axes, rings=16, sectors=32):
    a, b, c = axes
    points = [[-a, 0.0, 0.0]]
    for k in range(1, rings):
        theta = np.pi * k / rings
        for j in range(sectors):
            phi = 2 * np.pi * j / sectors
            points.append(
                [
                    -a * np.cos(theta),
                    b * np.sin(theta) * np.cos(phi),
                    c * np.sin(theta) * np.sin(phi),
                ]
            )
    tip = len(points)
    points.append([a, 0.0, 0.0])
    faces = []
    for j in range(sectors):
        jj = (j + 1) % sectors
        faces.append([0, 1 + jj, 1 + j])
        for k in range(rings - 2):
            ia, ib = 1 + k * sectors + j, 1 + k * sectors + jj
            faces.extend([[ia, ib, ia + sectors], [ib, ib + sectors, ia + sectors]])
        faces.append(
            [tip, 1 + (rings - 2) * sectors + j, 1 + (rings - 2) * sectors + jj]
        )
    return np.array(points), faces


class CableFishVisual:
    def __init__(self, root, tail, parameters):
        self.tail, self.parameters = tail, parameters
        root.addObject(
            "RequiredPlugin",
            pluginName=[
                "Sofa.Component.AnimationLoop",
                "Sofa.Component.Visual",
                "Sofa.Component.StateContainer",
                "Sofa.Component.Mapping.Linear",
                "Sofa.GL.Component.Rendering3D",
                "Sofa.GL.Component.Rendering2D",
                "Sofa.Component.Setting",
            ],
        )
        root.addObject("DefaultAnimationLoop")
        root.addObject("DefaultVisualManagerLoop")
        root.addObject("BackgroundSetting", color=[1.0, 1.0, 1.0, 1.0])
        root.addObject(
            "VisualStyle",
            displayFlags="showVisualModels showBehaviorModels hideCollisionModels hideMechanicalMappings",
        )
        root.addObject(
            "InteractiveCamera",
            name="camera",
            position=CAMERA_POSITION.tolist(),
            lookAt=CAMERA_TARGET.tolist(),
            orientation=camera_orientation().tolist(),
            fieldOfView=35.0,
            projectionType="Orthographic",
            zNear=0.001,
            zFar=10.0,
        )
        field = tail.backend.surface(tail.backend.q0)
        self.indices = frame_indices(field.shape, 3, 4, False)
        visual = root.addChild("dependent_robot_visuals")
        self.sheet = mapped_visual(
            visual,
            "tail",
            field[..., :3].reshape(-1, 3).tolist(),
            triangles=surface_triangles(field.shape),
            color=[0.12, 0.48, 0.86, 1.0],
        )
        self.frames = visual.addChild("material_frames").addObject(
            "MechanicalObject",
            name="FramesMO",
            template="Rigid3d",
            position=rigid_positions(field, self.indices).tolist(),
            showObject=True,
            showObjectScale=0.012,
            drawMode=0,
        )
        self.body_local, faces = ellipsoid_mesh(parameters["body_axes"])
        self.body_local[:, 0] -= parameters["body_axes"][0]
        self.body = mapped_visual(
            visual,
            "body",
            self.body_local.tolist(),
            triangles=faces,
            color=[0.26, 0.36, 0.46, 1.0],
        )
        cablecolors = [
            [0.95, 0.40, 0.06, 1.0],
            [0.62, 0.18, 0.71, 1.0],
            [0.95, 0.40, 0.06, 1.0],
            [0.62, 0.18, 0.71, 1.0],
        ]
        self.cables = []
        for i, path in enumerate(tail.cable_points(tail.backend.q0)):
            self.cables.append(
                mapped_visual(
                    visual,
                    f"cable_{i}",
                    path.tolist(),
                    edges=[[j, j + 1] for j in range(8)],
                    lineWidth=3.0,
                    color=cablecolors[i],
                )
            )
        faces = np.array(
            [
                [0, 2, 1],
                [0, 3, 2],
                [4, 5, 6],
                [4, 6, 7],
                [0, 1, 5],
                [0, 5, 4],
                [1, 2, 6],
                [1, 6, 5],
                [2, 3, 7],
                [2, 7, 6],
                [3, 0, 4],
                [3, 4, 7],
            ]
        )
        self.guides = mapped_visual(
            visual,
            "rectangular_guides",
            tail.guide_geometry(tail.backend.q0).tolist(),
            triangles=np.concatenate([faces + 8 * i for i in range(18)]).tolist(),
            color=[0.70, 0.73, 0.76, 1.0],
        )
        self.fluid_indices = None
        self.force_views = {}
        # 32 tail samples + 12 hull samples. Exact force magnitudes are
        # preserved in the data; only visual arrow length is capped.
        for name, color in (
            ("normal_water_force", [0.02, 0.62, 0.28, 1.0]),
            ("tangential_friction", [0.98, 0.43, 0.04, 1.0]),
            ("water_reaction", [0.57, 0.34, 0.78, 0.48]),
        ):
            vertices, faces = arrow_mesh(np.zeros((44, 3)), np.zeros((44, 3)), 1)
            self.force_views[name] = mapped_visual(
                visual, name, vertices.tolist(), triangles=faces, color=color
            )
        # Fixed reference floor: its grid is visual only; there are no walls/contact.
        vertices = []
        edges = []
        for x in np.arange(-0.8, 0.401, 0.1):
            n = len(vertices)
            vertices.extend([[x, -0.14, -0.3], [x, -0.14, 0.3]])
            edges.append([n, n + 1])
        for z in np.arange(-0.3, 0.301, 0.1):
            n = len(vertices)
            vertices.extend([[-0.8, -0.14, z], [0.4, -0.14, z]])
            edges.append([n, n + 1])
        visual.addChild("fixed_reference_grid").addObject(
            "OglModel",
            name="grid",
            position=vertices,
            edges=edges,
            color=[0.78, 0.84, 0.88, 1.0],
        )
        self.label = root.addObject(
            "OglLabel",
            name="simulation_label",
            x=20,
            y=20,
            fontsize=16,
            color=[0.08, 0.13, 0.19, 1.0],
            label="Cable-driven MC fish",
        )
        self.detail = root.addObject(
            "OglLabel",
            name="actuation_label",
            x=20,
            y=48,
            fontsize=13,
            color=[0.08, 0.13, 0.19, 1.0],
            label="",
        )
        self.limit = root.addObject(
            "OglLabel",
            name="model_label",
            x=20,
            y=74,
            fontsize=12,
            color=[0.30, 0.36, 0.42, 1.0],
            label="Y up | Z lateral | green: normal | orange: friction | purple: water reaction",
        )

    def update(self, q, R, t, row, fluid=None):
        field = self.tail.backend.surface(q)
        world = field.copy()
        world[..., :3] = field[..., :3] @ R.T + t
        world[..., 3:] = (R @ field[..., 3:].reshape(*field.shape[:2], 3, 3)).reshape(
            *field.shape[:2], 9
        )
        self.sheet.position.value = world[..., :3].reshape(-1, 3).tolist()
        self.frames.position.value = rigid_positions(world, self.indices).tolist()
        self.body.position.value = (self.body_local @ R.T + t).tolist()
        paths = self.tail.cable_points(q)
        for view, path in zip(self.cables, paths):
            view.position.value = (path @ R.T + t).tolist()
        self.guides.position.value = (self.tail.guide_geometry(q) @ R.T + t).tolist()
        self.label.label.value = f"Cable-driven fish | t = {row['time_s']:.2f} s"
        command = np.array(row.get("cable_commands_m", [0.0] * 4)) * 1000
        self.detail.label.value = (
            f"Motor travel 1/2: {command[0]:+.1f} / {command[2]:+.1f} mm"
        )
        if fluid is not None and len(fluid):
            if self.fluid_indices is None:
                selected = []
                for kind, count in ((0, 32), (1, 12)):
                    ids = np.flatnonzero(fluid[:, 0] == kind)
                    selected.extend(ids[spatial_samples(fluid[ids, 1:4], count)])
                self.fluid_indices = np.asarray(selected)
            samples = fluid[self.fluid_indices]
            centers = samples[:, 1:4]
            normal, tangent = samples[:, 4:7], samples[:, 7:10]
            # Separate fixed scales keep the much smaller skin-friction
            # arrows legible; they must not be compared by rendered length.
            for name, force, scale in (
                ("normal_water_force", normal, 400.0),
                ("tangential_friction", tangent, 400000.0),
                ("water_reaction", -(normal + tangent), 400.0),
            ):
                vertices, _ = arrow_mesh(centers, force, scale)
                self.force_views[name].position.value = vertices.tolist()
        else:
            for points in self.force_views.values():
                points.position.value = np.zeros((44 * 13, 3)).tolist()
