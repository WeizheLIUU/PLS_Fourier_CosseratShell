"""Display actual solver forces with fixed scales; glyphs carry no mechanics.

Shaft/cone construction follows sofa2's shell_scene.fluid.arrow_mesh.
The equal-and-opposite water reaction is a force pair, not a simulated wake.
"""

import numpy as np


def arrow_mesh(centers, forces, scale, max_length=0.065):
    centers, forces = np.asarray(centers), np.asarray(forces)
    magnitude = np.linalg.norm(forces, axis=1)
    direction = np.divide(
        forces,
        magnitude[:, None],
        out=np.zeros_like(forces),
        where=magnitude[:, None] > 1e-16,
    )
    length = np.minimum(scale * magnitude, max_length)
    helper = np.zeros_like(direction)
    helper[np.arange(len(forces)), np.argmin(abs(direction), axis=1)] = 1
    side = np.cross(direction, helper)
    norm = np.linalg.norm(side, axis=1)
    side = np.divide(
        side, norm[:, None], out=np.zeros_like(side), where=norm[:, None] > 1e-16
    )
    up = np.cross(direction, side)
    ring = np.stack((side, up, -side, -up), axis=1)
    tail = centers[:, None] + 0.035 * length[:, None, None] * ring
    shoulder = centers + 0.72 * length[:, None] * direction
    shaft = shoulder[:, None] + 0.035 * length[:, None, None] * ring
    cone = shoulder[:, None] + 0.14 * length[:, None, None] * ring
    tip = centers + length[:, None] * direction
    vertices = np.concatenate((tail, shaft, cone, tip[:, None]), axis=1)
    faces = []
    for i in range(len(forces)):
        o = 13 * i
        for k in range(4):
            j = (k + 1) % 4
            faces.extend(
                (
                    [o + k, o + j, o + 4 + k],
                    [o + j, o + 4 + j, o + 4 + k],
                    [o + 8 + k, o + 8 + j, o + 12],
                )
            )
    return vertices.reshape(-1, 3), faces


def spatial_samples(points, count):
    """Deterministic farthest-point samples; selection never depends on force."""
    count = min(count, len(points))
    if not count:
        return np.array([], dtype=int)
    chosen = [int(np.argmin(points[:, 0]))]
    distances = np.full(len(points), np.inf)
    while len(chosen) < count:
        distances = np.minimum(
            distances, np.sum((points - points[chosen[-1]]) ** 2, axis=1)
        )
        distances[chosen] = -1
        chosen.append(int(np.argmax(distances)))
    return np.asarray(chosen)
