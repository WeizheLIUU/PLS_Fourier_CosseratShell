"""Dependent SOFA display geometry from actual native Compatible--Fourier poses."""

import numpy as np
from scipy.spatial.transform import Rotation


def surface_triangles(shape):
    ny, nx = shape[:2]
    return [
        [a, c, b]
        for j in range(ny - 1)
        for i in range(nx - 1)
        for a, b, c in [
            (j * nx + i, (j + 1) * nx + i, j * nx + i + 1),
            ((j + 1) * nx + i, (j + 1) * nx + i + 1, j * nx + i + 1),
        ]
    ]


def frame_indices(shape, row_count=3, axial_stride=6, closed=False):
    ny, nx = shape[:2]
    end = ny - 2 if closed else ny - 1
    rows = np.unique(np.rint(np.linspace(0, end, row_count)).astype(int))
    columns = list(range(0, nx, axial_stride))
    if columns[-1] != nx - 1:
        columns.append(nx - 1)
    return np.array([(j, i) for j in rows for i in columns], dtype=int)


def rigid_positions(surface, indices):
    surface = np.asarray(surface, dtype=float)
    if surface.ndim != 3 or surface.shape[-1] != 12 or not np.isfinite(surface).all():
        raise ValueError("Expected finite native xyz and full material rotations")
    sample = surface[indices[:, 0], indices[:, 1]]
    matrices = sample[:, 3:].reshape(-1, 3, 3)
    if (
        np.max(abs(np.einsum("...ji,...jk->...ik", matrices, matrices) - np.eye(3)))
        > 1e-9
        or np.max(abs(np.linalg.det(matrices) - 1)) > 1e-9
    ):
        raise ValueError(
            "Native material frame is not a proper rotation; refusing projection"
        )
    return np.column_stack((sample[:, :3], Rotation.from_matrix(matrices).as_quat()))
