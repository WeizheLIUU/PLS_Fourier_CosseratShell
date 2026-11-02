"""Read-only annotations for native SOFA swimming; no state integration."""

import numpy as np


def _line_material(rgb):
    """Unlit native material: edge-only OglModels have no lighting normals."""
    red, green, blue = rgb
    return (
        "Default Diffuse 0 0 0 0 1 Ambient 0 0 0 0 1 Specular 0 0 0 0 1 "
        f"Emissive 1 {red} {green} {blue} 1 Shininess 0 1"
    )


def configure_camera(
    root, eye=(0.22, 0.40, 0.85), target=(-0.15, 0.0, 0.0), world_up=(0.0, 1.0, 0.0)
):
    """Set native SOFA camera orientation; Y remains the default vertical."""
    from scipy.spatial.transform import Rotation

    camera = next(o for o in root.objects if o.getClassName() == "InteractiveCamera")
    eye, target = np.asarray(eye, dtype=float), np.asarray(target, dtype=float)
    forward = (target - eye) / np.linalg.norm(target - eye)
    up_hint = np.asarray(world_up, dtype=float)
    if up_hint.shape != (3,) or not np.isfinite(up_hint).all():
        raise ValueError("Camera up direction must be a finite 3-vector")
    right = np.cross(forward, up_hint)
    if np.linalg.norm(right) < 1.0e-12:
        raise ValueError(
            "Camera up direction must not be parallel to viewing direction"
        )
    right /= np.linalg.norm(right)
    up = np.cross(right, forward)
    camera.position.value = eye.tolist()
    camera.lookAt.value = target.tolist()
    camera.orientation.value = (
        Rotation.from_matrix(np.column_stack((right, up, -forward))).as_quat().tolist()
    )
    camera.distance.value = float(np.linalg.norm(target - eye))
    # SOFA BaseCamera expects position+orientation+distance OR position+lookAt.
    # Marking all three as explicit makes its init choose an automatic view.
    camera.lookAt.unset()
    camera.projectionType.value = "Orthographic"
    camera.fieldOfView.value = 35.0
    camera.zNear.value, camera.zFar.value = 0.001, 10.0


def add_load_arrows(
    root,
    frames,
    force_field=None,
    *,
    gravity=None,
    gravity_position=(0.0, 0.0, 0.0),
    aggregate=False,
    tail_at_point=False,
    length=0.04,
    name="applied_load",
):
    """Read native loads/positions for graphics only; no force is applied here.

    Parallel edge loads are represented by one resultant at their weighted
    application center. Concentrated loads keep their individual arrow tips.
    Gravity is a fixed spatial direction indicator, not attached to the shell.
    tail_at_point draws an outgoing vector for a normally obscured inner rim.
    """
    import Sofa.Core

    arrows = root.addObject(
        "SurfaceForceArrowVisualModel",
        name=name,
        centers=[[0.0, 0.0, 0.0]],
        forces=[[0.0, 0.0, 0.0]],
        colors=[[0.88, 0.22, 0.03, 1.0]],
        forceScale=1.0,
        minLength=length,
        maxLength=length,
    )

    if gravity is not None:
        # Fixed graphics only: no frame link or animation callback.
        arrows.centers.value = [list(gravity_position)]
        arrows.forces.value = [list(gravity)]
        return arrows

    class LoadDisplay(Sofa.Core.Controller):
        def refresh(self):
            positions = np.asarray(frames.position.value, dtype=float)[:, :3]
            indices = np.asarray(force_field.indices.value, dtype=int)
            centers = positions[indices]
            forces = np.asarray(force_field.forces.value, dtype=float)[:, :3]
            if aggregate:
                weights = np.linalg.norm(forces, axis=1)
                centers = (
                    np.average(centers, axis=0, weights=weights)
                    if weights.sum() > 0
                    else centers.mean(axis=0)
                )[None]
                forces = forces.sum(axis=0, keepdims=True)
            if tail_at_point:
                norms = np.linalg.norm(forces, axis=1, keepdims=True)
                directions = np.divide(
                    forces, norms, out=np.zeros_like(forces), where=norms > 0.0
                )
                centers = centers + length * directions
            arrows.centers.value = centers.tolist()
            arrows.forces.value = forces.tolist()
            arrows.colors.value = [[0.88, 0.22, 0.03, 1.0]] * len(centers)

        def onSimulationInitDoneEvent(self, event):
            self.refresh()

        def onAnimateEndEvent(self, event):
            self.refresh()

        def onResetEvent(self, event):
            self.refresh()

    root.addObject(LoadDisplay(name=name + "_display"))
    return arrows


def add_rotation_arrow(root, center, radius):
    """Fixed right-hand rotation guide about +X; not an applied moment."""
    angles = np.linspace(0.12 * np.pi, 1.65 * np.pi, 49)
    points = np.asarray(center) + np.column_stack(
        (np.zeros_like(angles), radius * np.cos(angles), radius * np.sin(angles))
    )
    # Two intersecting arrowhead planes stay legible from an oblique view.
    tip = points[-1]
    tangent = np.array([0.0, -np.sin(angles[-1]), np.cos(angles[-1])])
    radial = np.array([0.0, np.cos(angles[-1]), np.sin(angles[-1])])
    base = tip - 0.35 * radius * tangent
    head = [
        tip,
        base + 0.17 * radius * radial,
        base - 0.17 * radius * radial,
        base + np.array([0.17 * radius, 0.0, 0.0]),
        base - np.array([0.17 * radius, 0.0, 0.0]),
    ]
    count = len(points)
    root.addChild("prescribed_rotation_guide").addObject(
        "OglModel",
        position=np.vstack((points, head)).tolist(),
        edges=[[i, i + 1] for i in range(count - 1)],
        triangles=[[count, count + 1, count + 2], [count, count + 3, count + 4]],
        material=_line_material((0.88, 0.22, 0.03)),
        lineWidth=3.0,
    )
