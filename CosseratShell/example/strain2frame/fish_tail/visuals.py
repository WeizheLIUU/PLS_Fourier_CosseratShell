"""Fish display helpers, without independent mechanical states."""

import numpy as np
from shell_scene.mc.native_visuals import configure_camera, _line_material


def add_swimming_overlays(root, shell, parameters):
    import Sofa.Core
    from scipy.spatial.transform import Rotation
    from example.strain2frame.fish_tail.body_visuals import mapped_visual

    root.addObject(
        "RequiredPlugin",
        name="NativeSwimmingVisualPlugins",
        pluginName=["Sofa.GL.Component.Rendering2D", "Sofa.Component.Setting"],
    )
    root.addObject("BackgroundSetting", color=[1.0, 1.0, 1.0, 1.0])
    base0 = -np.asarray(parameters["base_offset_m"], dtype=float)
    center_offset = np.array([0.10, 0.0, 0.0])
    center0 = base0 + center_offset
    if parameters.get("follow_camera", False):
        offset = np.array([0.27, 0.29, 0.63])
        offset *= 1.18 / np.linalg.norm(offset)
        forward = -offset / np.linalg.norm(offset)
        right = np.cross(forward, [0.0, 1.0, 0.0])
        right /= np.linalg.norm(right)
        up = np.cross(right, forward)
        target = center0 + 0.045 * up  # Leave room for captions above the robot.
        configure_camera(root, eye=target + offset, target=target)
    else:
        configure_camera(root, eye=(0.12, 0.29, 0.63), target=(-0.15, 0.0, 0.0))
    floor, edges = [], []
    xmin, xmax, zmin, zmax = parameters.get("grid_bounds_m", (-0.65, 0.3, -0.24, 0.24))
    spacing_x, spacing_z = (
        (0.1, 0.1) if parameters.get("follow_camera", False) else (0.05, 0.04)
    )
    for x in np.linspace(xmin, xmax, round((xmax - xmin) / spacing_x) + 1):
        edges.append([len(floor), len(floor) + 1])
        floor.extend([[x, -0.14, zmin], [x, -0.14, zmax]])
    for z in np.linspace(zmin, zmax, round((zmax - zmin) / spacing_z) + 1):
        edges.append([len(floor), len(floor) + 1])
        floor.extend([[xmin, -0.14, z], [xmax, -0.14, z]])
    root.addChild("fixed_reference_grid").addObject(
        "OglModel",
        position=floor,
        edges=edges,
        material=_line_material((0.86, 0.89, 0.92)),
    )
    if parameters.get("follow_camera", False):
        # A fixed vertical grid remains visible when the free hull pitches and
        # leaves the horizontal reference plane; it does not move with the camera.
        wall, wall_edges = [], []
        ymin, ymax, wall_z = -1.2, 1.2, -0.32
        for x in np.linspace(xmin, xmax, round((xmax - xmin) / 0.1) + 1):
            wall_edges.append([len(wall), len(wall) + 1])
            wall.extend([[x, ymin, wall_z], [x, ymax, wall_z]])
        for y in np.linspace(ymin, ymax, 25):
            wall_edges.append([len(wall), len(wall) + 1])
            wall.extend([[xmin, y, wall_z], [xmax, y, wall_z]])
        root.addChild("fixed_vertical_grid").addObject(
            "OglModel",
            position=wall,
            edges=wall_edges,
            material=_line_material((0.93, 0.94, 0.96)),
        )
    trace = mapped_visual(
        root,
        "body_path",
        [[*base0]] * 301,
        edges=[[i, i + 1] for i in range(300)],
        material=_line_material((0.1, 0.3, 0.45)),
        lineWidth=2.0,
    )
    label = root.addObject(
        "OglLabel",
        name="simulation_label",
        x=20,
        y=20,
        fontsize=16,
        color=[0.08, 0.13, 0.19, 1.0],
        label="Compatible Strain Cosserat Shell | native SOFA",
    )
    detail = root.addObject(
        "OglLabel",
        name="simulation_detail",
        x=20,
        y=48,
        fontsize=13,
        color=[0.08, 0.13, 0.19, 1.0],
        label="",
    )
    root.addObject(
        "OglLabel",
        name="water_arrow_legend",
        x=20,
        y=74,
        fontsize=12,
        color=[0.3, 0.36, 0.42, 1.0],
        label="Green: normal drag | orange: friction | purple: opposite water force | arrows scaled separately",
    )
    arrows = []
    for name, color, scale in (
        ("normal", [0.02, 0.62, 0.28, 1.0], 100.0),
        ("tangent", [0.95, 0.45, 0.05, 1.0], 20000.0),
        ("reaction", [0.6, 0.2, 0.7, 1.0], 100.0),
    ):
        arrows.append(
            root.addObject(
                "SurfaceForceArrowVisualModel",
                name=name + "_arrows",
                centers=[],
                forces=[],
                colors=[],
                forceScale=scale,
                minLength=0.0,
                maxLength=0.045,
            )
        )

    camera = next(o for o in root.objects if o.getClassName() == "InteractiveCamera")
    eye0 = np.array(camera.position.value)
    look0 = np.array(camera.lookAt.value)

    class Overlay(Sofa.Core.Controller):
        def __init__(self):
            super().__init__(name="native_visual_annotations")
            self.history = []
            self.previous_time = -1.0

        def onAnimateEndEvent(self, event):
            t = float(root.time.value)
            if t < self.previous_time:
                self.history.clear()
            self.previous_time = t
            body = np.asarray(shell.base.position.value)[0, :3]
            if parameters.get("follow_camera", False):
                orientation = np.asarray(shell.base.position.value)[0, 3:]
                center = body + Rotation.from_quat(orientation).apply(center_offset)
                shift = center - center0
                if not parameters.get("follow_camera_vertical", True):
                    shift[1] = 0.0
                camera.position.value = (eye0 + shift).tolist()
                camera.lookAt.value = (look0 + shift).tolist()
            if not self.history or len(self.history) < int(t / 0.04) + 1:
                self.history.append(body.copy())
            selected = np.array(self.history)[
                np.linspace(0, len(self.history) - 1, 301).astype(int)
            ]
            if not parameters.get("follow_camera", False):
                selected[:, 1] = -0.139
            trace.position.value = selected.tolist()
            detail.label.value = f"t = {t:.2f} s | forward travel = {-1000*(body[0]-base0[0]):.1f} mm | upper/lower cables together"
            if not parameters["fluid"]:
                return
            water = shell.quadrature.water
            frames = np.asarray(water.forceFrames.value)
            if len(frames) == 0:
                return
            ids = np.linspace(0, len(frames) - 1, 24).astype(int)
            centers = frames[ids, :3]
            normal = np.asarray(water.normalForces.value)[ids, :3]
            tangent = np.asarray(water.tangentForces.value)[ids, :3]
            for arrow, force, color in zip(
                arrows,
                (normal, tangent, -normal - tangent),
                (
                    [0.02, 0.62, 0.28, 1.0],
                    [0.95, 0.45, 0.05, 1.0],
                    [0.6, 0.2, 0.7, 1.0],
                ),
            ):
                arrow.centers.value = centers.tolist()
                arrow.forces.value = force.tolist()
                arrow.colors.value = [color] * len(ids)

    root.addObject(Overlay())
