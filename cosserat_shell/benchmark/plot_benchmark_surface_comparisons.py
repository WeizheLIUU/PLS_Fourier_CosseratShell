"""Render IEEE-ready Sze--Liu--Lo cantilever benchmark figures."""

import json
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D


HERE = Path(__file__).resolve().parent
LOADS = tuple(round(0.05 * i, 2) for i in range(1, 21))
IEEE_DOUBLE_COLUMN_WIDTH = 7.16
STACK_LOADS = (0.25, 0.50, 0.75, 1.00)
STACK_COLORS = ("#0080FF", "#80FF80", "#FF8000", "#800000")

MOMENT_U = (0.196, 0.773, 1.698, 2.916, 4.357, 5.942, 7.582, 9.191, 10.687, 12.000,
            13.075, 13.875, 14.384, 14.603, 14.556, 14.280, 13.826, 13.254, 12.625, 12.000)
MOMENT_W = (1.870, 3.648, 5.249, 6.600, 7.643, 8.338, 8.671, 8.646, 8.291, 7.652,
            6.788, 5.772, 4.678, 3.583, 2.556, 1.656, 0.931, 0.407, 0.099, 0.000)
SHEAR_U = (0.026, 0.103, 0.224, 0.381, 0.563, 0.763, 0.971, 1.184, 1.396, 1.604,
           1.807, 2.002, 2.190, 2.370, 2.541, 2.705, 2.861, 3.010, 3.151, 3.286)
SHEAR_W = (0.663, 1.309, 1.922, 2.493, 3.015, 3.488, 3.912, 4.292, 4.631, 4.933,
           5.202, 5.444, 5.660, 5.855, 6.031, 6.190, 6.335, 6.467, 6.588, 6.698)

BLUE = "#315A72"
VERMILLION = "#A65346"
DARK_GRAY = "#30343B"
MID_GRAY = "#777C83"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Liberation Sans",
    "mathtext.it": "Liberation Sans:italic",
    "mathtext.bf": "Liberation Sans:bold",
    "mathtext.cal": "Liberation Sans",
    "font.size": 8.0,
    "axes.labelsize": 8.5,
    "axes.titlesize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.2,
    "axes.linewidth": 0.75,
    "lines.linewidth": 1.35,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.025,
})


def read_rows(directory):
    return [json.loads((directory / f"result_s8_l{factor:.2f}.json").read_text()) for factor in LOADS]


def surface_grid(row, width=1.0):
    if "sampled_surface_xyz" in row:
        return np.asarray(row["sampled_surface_xyz"], dtype=float)
    if "numerical_surface_xyz" in row:
        return np.asarray(row["numerical_surface_xyz"], dtype=float).transpose(1, 0, 2)
    line = np.asarray(row["numerical_centerline_xz"], dtype=float)
    y = np.linspace(-0.5 * width, 0.5 * width, 3)
    return np.stack((np.tile(line[:, 0], (3, 1)), np.tile(y[:, None], (1, len(line))),
                     np.tile(line[:, 1], (3, 1))), axis=2)


def reference_grid(surface, length, width):
    x = np.linspace(0.0, length, surface.shape[0])
    y = np.linspace(-0.5 * width, 0.5 * width, surface.shape[1])
    xx, yy = np.meshgrid(x, y, indexing="ij")
    return np.stack((xx, yy, np.zeros_like(xx)), axis=2)


def sofa_overlay_colormap():
    """Reproduce ShellHookeLawForceField::energyColor."""
    values = np.linspace(0.0, 1.0, 256)
    x = 4.0 * values
    red = np.clip(np.minimum(x - 1.5, -x + 4.5), 0.0, 1.0)
    green = np.clip(np.minimum(x - 0.5, -x + 3.5), 0.0, 1.0)
    blue = np.clip(np.minimum(x + 0.5, -x + 2.5), 0.0, 1.0)
    return mpl.colors.ListedColormap(np.column_stack((red, green, blue)))


def shaded_surface_colors(surface, scalar, cmap, norm, alpha=0.82):
    """Apply a restrained Lambert-style light to scalar-mapped face colors."""
    tangent_u = np.gradient(surface, axis=0)
    tangent_v = np.gradient(surface, axis=1)
    normals = np.cross(tangent_u, tangent_v)
    normal_length = np.linalg.norm(normals, axis=2, keepdims=True)
    normals /= np.maximum(normal_length, 1.0e-12)
    light = np.asarray([0.35, -0.25, 0.90], dtype=float)
    light /= np.linalg.norm(light)
    illumination = 0.70 + 0.30 * np.abs(np.einsum("ijk,k->ij", normals, light))
    colors = cmap(norm(scalar))
    colors[..., :3] = np.clip(colors[..., :3] * illumination[..., None], 0.0, 1.0)
    colors[..., 3] = alpha
    return colors


def style_response_axis(axis):
    axis.grid(True, color="0.72", linewidth=0.45, alpha=0.38)
    axis.tick_params(direction="in", top=True, right=True, length=3.0, width=0.7)
    axis.set_axisbelow(True)


def set_physical_3d_limits(axis, surfaces):
    points = np.concatenate([surface.reshape(-1, 3) for surface in surfaces], axis=0)
    lower = points.min(axis=0)
    upper = points.max(axis=0)
    span = np.maximum(upper - lower, 1.0e-12)
    padding = np.maximum(0.045 * span, 0.012 * np.max(span))
    axis.set_xlim(lower[0] - padding[0], upper[0] + padding[0])
    axis.set_ylim(lower[1] - padding[1], upper[1] + padding[1])
    axis.set_zlim(lower[2] - padding[2], upper[2] + padding[2])
    display_span = span.copy()
    display_span[1] = max(display_span[1], 0.14 * np.max(span))
    axis.set_box_aspect(display_span)
    axis.set_proj_type("ortho")


def add_stacked_surfaces(figure, slot, rows, load_symbol):
    selected_rows = [rows[LOADS.index(factor)] for factor in STACK_LOADS]
    surfaces = [surface_grid(row) for row in selected_rows]
    length = float(selected_rows[0]["parameters"]["length"])
    width = float(selected_rows[0]["parameters"]["width"])
    displacement_fields = [
        np.linalg.norm(surface - reference_grid(surface, length, width), axis=2) / length
        for surface in surfaces
    ]
    norm = mpl.colors.Normalize(
        vmin=0.0,
        vmax=max(float(np.max(field)) for field in displacement_fields),
    )
    cmap = sofa_overlay_colormap()
    reference = reference_grid(surfaces[0], length, width)
    axis = figure.add_subplot(slot, projection="3d")

    axis.plot_surface(
        reference[:, :, 0], reference[:, :, 1], reference[:, :, 2],
        color="#1868E0", alpha=0.92, linewidth=0.0,
        antialiased=True, shade=True, rasterized=True,
    )

    for color, surface, displacement in zip(
            STACK_COLORS, surfaces, displacement_fields):
        facecolors = shaded_surface_colors(surface, displacement, cmap, norm)
        axis.plot_surface(
            surface[:, :, 0], surface[:, :, 1], surface[:, :, 2],
            facecolors=facecolors, linewidth=0.0,
            antialiased=True, shade=False, rasterized=True,
        )
        tip = surface[-1].mean(axis=0)
        axis.scatter(*tip, color=color, edgecolor="none", linewidth=0.0,
                     s=10.0, depthshade=False)
    set_physical_3d_limits(axis, [reference, *surfaces])
    axis.view_init(elev=22, azim=-58)
    axis.set_axis_off()
    handles = [Line2D([0], [0], color="#1868E0", linewidth=2.2,
                      label="Reference")]
    handles.extend(
        Line2D([0], [0], linestyle="none", marker="o", color=color,
               markeredgecolor="white", markeredgewidth=0.35, markersize=4.5,
               label=rf"${load_symbol}={factor:g}$")
        for factor, color in zip(STACK_LOADS, STACK_COLORS)
    )
    axis.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.01, 0.00),
                ncol=2, frameon=False, fontsize=6.7, columnspacing=0.75,
                handlelength=1.35, handletextpad=0.35, labelspacing=0.25)
    scalar_map = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    colorbar = figure.colorbar(
        scalar_map, ax=axis, orientation="horizontal", fraction=0.035,
        pad=0.012, aspect=30,
    )
    colorbar.set_label(r"Normalized displacement $\|\mathbf{u}\|/L$",
                       fontsize=7.0, labelpad=1.0)
    colorbar.ax.tick_params(labelsize=6.5, direction="in", length=2.0, pad=1.0)
    colorbar.outline.set_linewidth(0.5)
    return axis


def save_figure(figure, directory, stem):
    figure.savefig(directory / f"{stem}.pdf")
    figure.savefig(directory / f"{stem}.png", dpi=600)
    plt.close(figure)
    return directory / f"{stem}.png"


def plot_moment():
    directory = HERE / "benchmark_outputs/cantilever_end_moment"
    rows = read_rows(directory)
    length = 12.0
    tip_u = np.asarray([length - row["tip_numerical_x"] for row in rows])
    tip_w = np.asarray([-row["tip_numerical_z"] for row in rows])
    angle = 2.0 * np.pi * np.asarray(LOADS)
    exact_u = length - length * np.sin(angle) / angle
    exact_w = -length * (np.cos(angle) - 1.0) / angle

    figure = plt.figure(figsize=(IEEE_DOUBLE_COLUMN_WIDTH, 3.55))
    grid = figure.add_gridspec(1, 2, width_ratios=(1.13, 1.0), wspace=0.08,
                               left=0.075, right=0.985, bottom=0.15, top=0.89)
    axis = figure.add_subplot(grid[0, 0])
    scale = 10.0
    axis.plot(exact_u / scale, LOADS, color=DARK_GRAY, linestyle="-", linewidth=1.35,
              label=r"Exact $-U_{tip}$")
    axis.plot(exact_w / scale, LOADS, color=MID_GRAY, linestyle="-", linewidth=1.35,
              label=r"Exact $W_{tip}$")
    axis.plot(np.asarray(MOMENT_U) / scale, LOADS, linestyle="-",
              color=BLUE, linewidth=1.05,
              label=r"S4R $-U_{tip}$")
    axis.plot(np.asarray(MOMENT_W) / scale, LOADS, linestyle="-",
              color=VERMILLION, linewidth=1.05,
              label=r"S4R $W_{tip}$")
    axis.plot(tip_u / scale, LOADS, linestyle="none", marker="s", color=BLUE,
              markerfacecolor="none", markeredgewidth=1.05, markersize=4.0,
              label=r"Cosserat $-U_{tip}$")
    axis.plot(tip_w / scale, LOADS, linestyle="none", marker="s", color=VERMILLION,
              markerfacecolor="none", markeredgewidth=1.05, markersize=4.0,
              label=r"Cosserat $W_{tip}$")
    axis.set_xlabel(r"Scaled tip deflection ($-U_{tip}/10$, $W_{tip}/10$)")
    axis.set_ylabel(r"Normalized end moment $M/M_{\max}$")
    axis.set_xlim(0.0, 1.55)
    axis.set_ylim(0.0, 1.03)
    style_response_axis(axis)
    axis.legend(ncol=2, loc="lower right", frameon=True, framealpha=0.94,
                columnspacing=0.8, handletextpad=0.35, borderpad=0.35,
                labelspacing=0.25, handlelength=1.25)
    axis.set_title("(a) Load-displacement response", fontweight="bold", pad=5.0)

    surface_axis = add_stacked_surfaces(figure, grid[0, 1], rows, r"M/M_{\max}")
    surface_axis.set_title("(b) Reference and deformed configurations",
                           fontweight="bold", pad=5.0)
    return save_figure(figure, directory, "cantilever_end_moment_sze_comparison")


def plot_shear():
    directory = HERE / "benchmark_outputs/cantilever_end_shear"
    rows = read_rows(directory)
    length = 10.0
    tip_u = np.asarray([length - row["tip_numerical_x"] for row in rows])
    tip_w = np.asarray([-row["tip_numerical_z"] for row in rows])

    figure = plt.figure(figsize=(IEEE_DOUBLE_COLUMN_WIDTH, 3.55))
    grid = figure.add_gridspec(1, 2, width_ratios=(1.13, 1.0), wspace=0.08,
                               left=0.075, right=0.985, bottom=0.15, top=0.89)
    axis = figure.add_subplot(grid[0, 0])
    axis.plot(SHEAR_U, LOADS, linestyle="-", color=BLUE, linewidth=1.25,
              label=r"S4R $-U_{tip}$")
    axis.plot(SHEAR_W, LOADS, linestyle="-", color=VERMILLION, linewidth=1.25,
              label=r"S4R $W_{tip}$")
    axis.plot(tip_u, LOADS, linestyle="none", marker="s", color=BLUE,
              markerfacecolor="none", markeredgewidth=1.05, markersize=4.0,
              label=r"Cosserat $-U_{tip}$")
    axis.plot(tip_w, LOADS, linestyle="none", marker="s", color=VERMILLION,
              markerfacecolor="none", markeredgewidth=1.05, markersize=4.0,
              label=r"Cosserat $W_{tip}$")
    axis.set_xlabel("Tip deflection")
    axis.set_ylabel(r"Normalized end force $P/P_{\max}$")
    axis.set_xlim(left=0.0)
    axis.set_ylim(0.0, 1.03)
    style_response_axis(axis)
    axis.legend(ncol=2, loc="lower right", frameon=True, framealpha=0.94,
                columnspacing=0.8, handletextpad=0.35, borderpad=0.35,
                labelspacing=0.25, handlelength=1.45)
    axis.set_title("(a) Load-displacement response", fontweight="bold", pad=5.0)

    surface_axis = add_stacked_surfaces(figure, grid[0, 1], rows, r"P/P_{\max}")
    surface_axis.set_title("(b) Reference and deformed configurations",
                           fontweight="bold", pad=5.0)
    return save_figure(figure, directory, "cantilever_end_shear_sze_comparison")


if __name__ == "__main__":
    print(plot_moment())
    print(plot_shear())
