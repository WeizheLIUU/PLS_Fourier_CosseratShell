"""Build cable-free gravity targets from the recorded Qualisys marker CSV."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[4]
SOURCE = SOFA_ROOT / "external/ConnectSofaToMocap/data/base_plane_023.csv"
OUTPUT = HERE / "measured_targets.json"


def _unit(vector):
    norm = np.linalg.norm(vector)
    if norm <= 0.0:
        raise ValueError("cannot normalize a zero vector")
    return vector / norm


def _load_marker_means():
    samples = defaultdict(list)
    with SOURCE.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            marker = int(row["marker_id"]) - 1
            samples[marker].append([
                float(row["x_mm"]), float(row["y_mm"]), float(row["z_mm"])
            ])
    if any(marker not in samples for marker in range(8)):
        raise ValueError("the recording must contain SOFA markers 0 through 7")
    return {marker: np.mean(values, axis=0) for marker, values in samples.items()}, len(samples[0])


def _local_frame(marker_means):
    origin = marker_means[2]
    axis_x = _unit(marker_means[0] - origin)
    toward_marker_0 = marker_means[0] - marker_means[3]
    axis_y = _unit(toward_marker_0 - axis_x * np.dot(toward_marker_0, axis_x))
    axis_z = np.cross(axis_x, axis_y)
    if axis_z[2] < 0.0:
        axis_z *= -1.0
    axis_y = _unit(np.cross(axis_z, axis_x))
    return origin, np.vstack((axis_x, axis_y, axis_z))


def _as_list(vector):
    return [float(value) for value in vector]


def main():
    means, sample_count = _load_marker_means()
    origin, qtm_to_local = _local_frame(means)
    local_mm = {
        marker: qtm_to_local @ (position - origin)
        for marker, position in means.items()
    }

    # The outer reference rods fan by 35 mm over a 200 mm axial projection.
    upper_reference_tangent = _unit(np.asarray([200.0, 35.0, 0.0]))
    lower_reference_tangent = _unit(np.asarray([200.0, -35.0, 0.0]))
    upper_base = local_mm[0] - upper_reference_tangent
    lower_base = local_mm[3] - lower_reference_tangent

    # The measured disc marker is 2 mm behind the physical disc center.
    upper_disc = local_mm[4] + 2.0 * _unit(local_mm[1] - local_mm[4])
    lower_disc = local_mm[7] + 2.0 * _unit(local_mm[6] - local_mm[7])
    center_base = 0.5 * (upper_base + lower_base)

    corrected = {
        "upper_base": upper_base,
        "upper_disc_5": upper_disc,
        "upper_tip": local_mm[1],
        "lower_base": lower_base,
        "lower_disc_5": lower_disc,
        "lower_tip": local_mm[6],
        "center_base_estimate": center_base,
        "center_tip": local_mm[5],
    }
    targets = {
        "upper_disc_5": (8, 4, upper_disc - upper_base),
        "upper_tip": (8, 8, local_mm[1] - upper_base),
        "lower_disc_5": (0, 4, lower_disc - lower_base),
        "lower_tip": (0, 8, local_mm[6] - lower_base),
        "center_tip": (4, 8, local_mm[5] - center_base),
    }
    output = {
        "description": (
            "Settled fish-tail shape under gravity, registered to the QTM marker-2 "
            "origin with +X from marker 2 to marker 0 and +Y from marker 3 to marker 0."
        ),
        "units": "m",
        "source": str(SOURCE.relative_to(SOFA_ROOT)),
        "samples": sample_count,
        "marker_index_convention": "SOFA zero-based display indices",
        "placement_corrections": {
            "base_markers": (
                "Markers 0 and 3 were 1 mm forward from the physical clamp exit. "
                "The correction uses the corresponding undeformed outer-rod tangent."
            ),
            "disc_5_markers": (
                "Markers 4 and 7 were 2 mm behind the fifth physical guide. Counting "
                "the base guide as the first guide, this is SOFA frame index 4."
            ),
            "tip_markers": "Markers 1, 5, and 6 are used without an offset correction.",
        },
        "qtm_to_local_rotation": qtm_to_local.tolist(),
        "qtm_origin_mm": origin.tolist(),
        "local_marker_positions": {
            str(marker): _as_list(position / 1000.0)
            for marker, position in sorted(local_mm.items())
        },
        "corrected_material_points": {
            name: _as_list(position / 1000.0) for name, position in corrected.items()
        },
        "relative_targets": {
            name: {
                "rod": rod,
                "frame": frame,
                "base_rod": rod,
                "displacement": _as_list(displacement / 1000.0),
            }
            for name, (rod, frame, displacement) in targets.items()
        },
    }
    OUTPUT.write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
