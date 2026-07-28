"""Render the Sze-Liu-Lo cantilever comparisons with deformed shell surfaces."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D


HERE = Path(__file__).resolve().parent
LOADS = tuple(round(0.05 * i, 2) for i in range(1, 21))
SHAPES = (0.25, 0.50, 0.75, 1.00)

MOMENT_U = (0.196, 0.773, 1.698, 2.916, 4.357, 5.942, 7.582, 9.191, 10.687, 12.000,
            13.075, 13.875, 14.384, 14.603, 14.556, 14.280, 13.826, 13.254, 12.625, 12.000)
MOMENT_W = (1.870, 3.648, 5.249, 6.600, 7.643, 8.338, 8.671, 8.646, 8.291, 7.652,
            6.788, 5.772, 4.678, 3.583, 2.556, 1.656, 0.931, 0.407, 0.099, 0.000)
SHEAR_U = (0.026, 0.103, 0.224, 0.381, 0.563, 0.763, 0.971, 1.184, 1.396, 1.604,
           1.807, 2.002, 2.190, 2.370, 2.541, 2.705, 2.861, 3.010, 3.151, 3.286)
SHEAR_W = (0.663, 1.309, 1.922, 2.493, 3.015, 3.488, 3.912, 4.292, 4.631, 4.933,
           5.202, 5.444, 5.660, 5.855, 6.031, 6.190, 6.335, 6.467, 6.588, 6.698)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 10,
    "axes.titlesize": 10,
    "legend.fontsize": 8,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.6,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.03,
})


def read_rows(directory):
    return [json.loads((directory / f"result_s8_l{factor:.2f}.json").read_text()) for factor in LOADS]


def surface_grid(row, width=1.0):
    if "sampled_surface_xyz" in row:
        return np.asarray(row["sampled_surface_xyz"], dtype=float)
    if "numerical_surface_xyz" in row:
        # Legacy output stores [rod][frame][xyz].  This preserves the actual
        # frame grid, but has no intra-section PCS samples.
        return np.asarray(row["numerical_surface_xyz"], dtype=float).transpose(1, 0, 2)
    line = np.asarray(row["numerical_centerline_xz"])
    y = np.linspace(-0.5 * width, 0.5 * width, 3)
    return np.stack((np.tile(line[:, 0], (3, 1)), np.tile(y[:, None], (1, len(line))),
                     np.tile(line[:, 1], (3, 1))), axis=2)


def add_overlaid_surface_snapshots(figure, slot, rows, prefix):
    # Okabe-Ito colours remain distinct in greyscale print and colour-vision
    # deficient viewing.  They are used only to distinguish load snapshots.
    colors = ("#0072B2", "#E69F00", "#009E73", "#D55E00")
    snapshot_rows = [rows[LOADS.index(factor)] for factor in SHAPES]
    surfaces = [surface_grid(row) for row in snapshot_rows]
    all_points = np.concatenate([surface.reshape(-1, 3) for surface in surfaces], axis=0)
    lower = all_points.min(axis=0)
    upper = all_points.max(axis=0)
    padding = np.maximum(0.04 * (upper - lower), 0.04)
    lower -= padding
    upper += padding
    spans = upper - lower

    axis = figure.add_subplot(slot, projection="3d")
    # Align the visual mass with the left response panel while the panel title
    # remains at its fixed figure-level coordinate.
    position = axis.get_position()
    axis.set_position((position.x0, position.y0 + 0.035, position.width, position.height))
    for color, factor, row, surface in zip(colors, SHAPES, snapshot_rows, surfaces):
        axis.plot_surface(surface[:, :, 0], surface[:, :, 1], surface[:, :, 2],
                          color=color, alpha=0.52, linewidth=0.0, edgecolor="none",
                          antialiased=True, shade=False)
        # All configurations share the fixed base.  Draw only the physical PCS
        # mesh so the overlay remains readable and does not show visual samples.
        for boundary in (surface[0], surface[-1], surface[:, 0], surface[:, -1]):
            axis.plot(boundary[:, 0], boundary[:, 1], boundary[:, 2],
                      color=color, linewidth=0.72, alpha=0.95, zorder=5)
        axial_stride = int(row.get("surface_samples_per_section", 1))
        transverse_stride = int(row.get("surface_samples_per_strip", 1))
        for axial in range(0, surface.shape[0], axial_stride):
            axis.plot(surface[axial, :, 0], surface[axial, :, 1], surface[axial, :, 2],
                      color="0.20", linewidth=0.28, alpha=0.42, zorder=4)
        for transverse in range(0, surface.shape[1], transverse_stride):
            axis.plot(surface[:, transverse, 0], surface[:, transverse, 1], surface[:, transverse, 2],
                      color="0.20", linewidth=0.28, alpha=0.42, zorder=4)
    axis.set_xlim(lower[0], upper[0])
    axis.set_ylim(lower[1], upper[1])
    axis.set_zlim(lower[2], upper[2])
    # One x/y/z unit retains the same plotted scale in the overlay.
    axis.set_box_aspect(tuple(spans))
    axis.set_proj_type("ortho")
    axis.view_init(elev=23, azim=-58)
    handles = [
        Line2D([0], [0], color=color, linewidth=2.0, label=f"{prefix}={factor:g}")
        for color, factor in zip(colors, SHAPES)
    ]
    axis.legend(handles=handles, fontsize=6.5, loc="lower left", frameon=False,
                handlelength=1.4, handletextpad=0.4, borderpad=0.2)
    # The coordinate box is hidden only to avoid unreadable ticks on a thin
    # shell; the physical limits and aspect ratio above are retained.
    axis.set_axis_off()


def plot_moment():
    directory = HERE / "benchmark_outputs/cantilever_end_moment"
    rows = read_rows(directory)
    length = 12.0
    tip_u = [length - row["tip_numerical_x"] for row in rows]
    tip_w = [-row["tip_numerical_z"] for row in rows]
    angle = 2.0 * np.pi * np.asarray(LOADS)
    exact_u = length - length * np.sin(angle) / angle
    exact_w = -length * (np.cos(angle) - 1.0) / angle

    figure = plt.figure(figsize=(10.0, 5.2))
    grid = figure.add_gridspec(1, 2, width_ratios=(1.05, 1.0), wspace=0.10)
    axis = figure.add_subplot(grid[0, 0])
    scale = 10.0
    axis.plot(exact_u / scale, LOADS, "k-", linewidth=1.8, label=r"Exact $-U$")
    axis.plot(exact_w / scale, LOADS, "k--", linewidth=1.8, label=r"Exact $W$")
    axis.plot(np.asarray(MOMENT_U) / scale, LOADS, "s", color="#0072B2", fillstyle="none",
              label=r"S4R $-U$")
    axis.plot(np.asarray(MOMENT_W) / scale, LOADS, "s", color="#D55E00", fillstyle="none",
              label=r"S4R $W$")
    axis.plot(np.asarray(tip_u) / scale, LOADS, "o", color="#0072B2", markersize=4,
              label=r"Shell $-U$")
    axis.plot(np.asarray(tip_w) / scale, LOADS, "o", color="#D55E00", markersize=4,
              label=r"Shell $W$")
    axis.set_xlabel(r"Tip deflection $(\times 10)$")
    axis.set_ylabel(r"End moment $M/M_{max}$")
    axis.set_xlim(0.0, 1.55)
    axis.set_ylim(0.0, 1.03)
    axis.set_box_aspect(0.75)
    axis.set_anchor("N")
    axis.grid(True, alpha=0.30)
    axis.legend(fontsize=6.2, ncol=3, loc="lower right", bbox_to_anchor=(1.0, 0.01),
                handlelength=1.35, columnspacing=0.75, handletextpad=0.35, borderpad=0.25)
    add_overlaid_surface_snapshots(figure, grid[0, 1], rows, r"$M/M_{max}$")
    figure.text(0.274, 0.970, "(a) Load-displacement response",
                ha="center", va="top", fontsize=10)
    figure.text(0.762, 0.970, "(b) Deformed configurations",
                ha="center", va="top", fontsize=10)
    figure.savefig(directory / "cantilever_end_moment_sze_comparison.png", dpi=600)
    figure.savefig(directory / "cantilever_end_moment_sze_comparison.pdf")
    return directory / "cantilever_end_moment_sze_comparison.png"


def plot_shear():
    directory = HERE / "benchmark_outputs/cantilever_end_shear"
    rows = read_rows(directory)
    length = 10.0
    tip_u = [length - row["tip_numerical_x"] for row in rows]
    tip_w = [-row["tip_numerical_z"] for row in rows]

    figure = plt.figure(figsize=(10.0, 5.2))
    grid = figure.add_gridspec(1, 2, width_ratios=(1.05, 1.0), wspace=0.10)
    axis = figure.add_subplot(grid[0, 0])
    axis.plot(SHEAR_U, LOADS, "s--", color="#0072B2", fillstyle="none",
              label=r"S4R $-U_{tip}$")
    axis.plot(SHEAR_W, LOADS, "s--", color="#D55E00", fillstyle="none",
              label=r"S4R $W_{tip}$")
    axis.plot(tip_u, LOADS, "o-", color="#0072B2", markersize=4,
              label=r"Cosserat $-U_{tip}$")
    axis.plot(tip_w, LOADS, "o-", color="#D55E00", markersize=4,
              label=r"Cosserat $W_{tip}$")
    axis.set_xlabel("Tip deflection")
    axis.set_ylabel(r"End force $P/P_{max}$")
    axis.set_xlim(left=0.0)
    axis.set_ylim(0.0, 1.03)
    axis.set_box_aspect(0.75)
    axis.set_anchor("N")
    axis.grid(True, alpha=0.30)
    axis.legend(fontsize=6.5, ncol=2, loc="lower right", bbox_to_anchor=(1.0, 0.01),
                handlelength=1.35, columnspacing=0.75, handletextpad=0.35, borderpad=0.25)
    add_overlaid_surface_snapshots(figure, grid[0, 1], rows, r"$P/P_{max}$")
    figure.text(0.274, 0.970, "(a) Load-displacement response",
                ha="center", va="top", fontsize=10)
    figure.text(0.762, 0.970, "(b) Deformed configurations",
                ha="center", va="top", fontsize=10)
    figure.savefig(directory / "cantilever_end_shear_sze_comparison.png", dpi=600)
    figure.savefig(directory / "cantilever_end_shear_sze_comparison.pdf")
    return directory / "cantilever_end_shear_sze_comparison.png"


if __name__ == "__main__":
    plot_moment()
    plot_shear()
