"""Plot Sze--Liu--Lo Figure 4 and Figure 8 comparisons from SOFA outputs."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D


plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


HERE = Path(__file__).resolve().parent
ROOT = HERE / "benchmark_outputs"
FIGURE_4_RESULT = ROOT / "slit_annular_plate/slit_annular_plate_static_linesearch_20x20_results.json"
FIGURE_4_SHEAR_CALIBRATED_RESULT = (
    ROOT / "slit_annular_plate/slit_annular_plate_static_shear010_20x20_results.json"
)
FIGURE_4_SHEAR_CALIBRATED_10X80_RESTART = (
    ROOT / "slit_annular_plate/slit_annular_plate_static_shear010_10x80_restart.json"
)

FIGURE_4_REFERENCE = np.asarray([
    (0.025, 1.305, 1.789), (0.05, 2.455, 3.370), (0.075, 3.435, 4.720),
    (0.10, 4.277, 5.876), (0.125, 5.007, 6.872), (0.15, 5.649, 7.736),
    (0.20, 6.725, 9.160), (0.25, 7.602, 10.288), (0.30, 8.340, 11.213),
    (0.35, 8.974, 11.992), (0.40, 9.529, 12.661), (0.45, 10.023, 13.247),
    (0.50, 10.468, 13.768), (0.55, 10.876, 14.240), (0.60, 11.257, 14.674),
    (0.65, 11.620, 15.081), (0.70, 11.970, 15.469), (0.75, 12.310, 15.842),
    (0.80, 12.642, 16.202), (0.85, 12.966, 16.550), (0.90, 13.282, 16.886),
    (0.95, 13.590, 17.212), (1.00, 13.891, 17.528),
])

FIGURE_8_REFERENCE = np.asarray([
    (0.05, 5.421), (0.10, 16.100), (0.125, 22.195), (0.15, 27.657),
    (0.175, 32.700), (0.20, 37.582), (0.225, 42.633), (0.25, 48.537),
    (0.275, 56.355), (0.30, 66.410), (0.325, 79.810), (0.35, 94.669),
    (0.40, 113.704), (0.45, 124.751), (0.50, 132.653), (0.55, 138.920),
    (0.60, 144.185), (0.65, 148.770), (0.70, 152.863), (0.75, 156.584),
    (0.80, 160.015), (0.85, 163.211), (0.90, 166.200), (0.95, 168.973),
    (1.00, 171.505),
])


def _style(axis):
    axis.spines["top"].set_visible(True)
    axis.spines["right"].set_visible(True)
    axis.tick_params(direction="in", top=True, right=True)
    axis.grid(True, color="#b0b0b0", alpha=0.22, linewidth=0.7)


def _save(figure, stem):
    figure.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(stem.with_suffix(".png"), dpi=320, bbox_inches="tight")
    plt.close(figure)


def _surface_array(data, strip_count, axial_count, transverse_count):
    points = np.asarray(data["final_surface_xyz"], dtype=float)
    expected = strip_count * axial_count * transverse_count * 3
    if points.size != expected:
        raise ValueError(
            f"surface point count mismatch: got {points.size // 3}, "
            f"expected {expected // 3}"
        )
    return points.reshape(strip_count, axial_count, transverse_count, 3)


def _set_equal_3d(axis, points):
    span = np.ptp(points, axis=0)
    span[span < 1.0e-12] = 1.0
    center = np.mean(points, axis=0)
    radius = 0.55 * max(span)
    # Matplotlib normalizes the array passed to set_box_aspect in place.
    axis.set_box_aspect(span.copy())
    axis.set_xlim(center[0] - radius, center[0] + radius)
    axis.set_ylim(center[1] - radius, center[1] + radius)
    axis.set_zlim(center[2] - radius, center[2] + radius)


def _plot_surface(data, stem, strip_count, axial_count, transverse_count, view):
    surface = _surface_array(data, strip_count, axial_count, transverse_count)
    points = surface.reshape(-1, 3)
    figure = plt.figure(figsize=(6.2, 5.0))
    axis = figure.add_subplot(111, projection="3d")
    colors = plt.cm.viridis(np.linspace(0.18, 0.82, strip_count))
    for strip, color in enumerate(colors):
        block = surface[strip]
        axis.plot_surface(
            block[:, :, 0], block[:, :, 1], block[:, :, 2],
            color=color, linewidth=0.35, edgecolor="#303030",
            antialiased=True, shade=True, alpha=0.92,
        )
    axis.set_xlabel("x")
    axis.set_ylabel("y")
    axis.set_zlabel("z")
    axis.view_init(elev=view[0], azim=view[1])
    _set_equal_3d(axis, points)
    axis.grid(False)
    _save(figure, stem)


def _relative_errors(reference_x, reference_y, result_x, result_y):
    valid = (result_x >= reference_x[0]) & (result_x <= reference_x[-1])
    result_x = result_x[valid]
    result_y = result_y[valid]
    if not len(result_x):
        raise ValueError("no result samples lie inside the reference load range")
    expected = np.interp(result_x, reference_x, reference_y)
    error = np.abs(result_y - expected) / np.maximum(np.abs(expected), 1.0e-14)
    return {
        "max_relative_error": float(np.max(error)),
        "mean_relative_error": float(np.mean(error)),
        "final_relative_error": float(error[-1]),
    }


def plot_figure_4():
    directory = ROOT / "slit_annular_plate"
    data = json.loads(FIGURE_4_RESULT.read_text(encoding="utf-8"))
    rows = data["rows"]
    cos = np.asarray([(r["load_factor"], r["wa"], r["wb"]) for r in rows])
    ref = FIGURE_4_REFERENCE
    # Single-column, near-square paper layout.  The coordinate limits below
    # remain unchanged from the reference presentation.
    figure, axis = plt.subplots(figsize=(5.15, 5.6))
    # Paper coordinates: W/10 on the abscissa and P/(0.1 force/length)
    # on the ordinate.  The tabulated reference deflections are dimensional.
    p_max = 0.8
    axis.plot(ref[:, 1] / 10.0, ref[:, 0] * p_max / 0.1, "s", fillstyle="none",
              color="#1f77b4", markersize=4.7, markeredgewidth=1.25)
    axis.plot(ref[:, 2] / 10.0, ref[:, 0] * p_max / 0.1, "s", fillstyle="none",
              color="#d95f02", markersize=4.7, markeredgewidth=1.25)
    mesh = data["mesh"]
    mesh_label = f"Cosserat shell ({mesh['radial_strips']}×{mesh['circumferential_sections']})"
    axis.plot(cos[:, 1] / 10.0, cos[:, 0] * p_max / 0.1, "o-", color="#1f77b4",
              markersize=2.65, linewidth=1.15)
    axis.plot(cos[:, 2] / 10.0, cos[:, 0] * p_max / 0.1, "o-", color="#d95f02",
              markersize=2.65, linewidth=1.15)
    axis.set_xlabel(r"Vertical deflections at points A and B $(\times 10)$")
    axis.set_ylabel(r"Force/unit length $(\times 0.1)$")
    axis.set_xlim(0.0, 1.8)
    axis.set_ylim(0.0, 8.0)
    axis.legend(handles=[
        Line2D([], [], color="#222222", marker="s", markersize=5.5,
               markerfacecolor="none", linestyle="None", label="Sze et al. S4R (10×80)"),
        Line2D([], [], color="#222222", marker="o", markersize=4.0,
               linewidth=1.2, label=mesh_label),
        Line2D([], [], color="#1f77b4", linewidth=1.8, label="point A"),
        Line2D([], [], color="#d95f02", linewidth=1.8, label="point B"),
    ], frameon=True, fontsize=6.9, loc="upper left", ncol=1,
       handletextpad=0.4, borderpad=0.4, labelspacing=0.28)
    _style(axis)
    _save(figure, directory / "Figure_4b_slit_annular_plate")

    # Keep the comparison plot uncluttered; report the quantitative mismatch
    # in a separate panel using the same accepted continuation samples.
    comparable = (cos[:, 0] >= ref[0, 0]) & (cos[:, 0] <= ref[-1, 0])
    error_load = cos[comparable, 0]
    ref_a = np.interp(error_load, ref[:, 0], ref[:, 1])
    ref_b = np.interp(error_load, ref[:, 0], ref[:, 2])
    err_a = 100.0 * np.abs(cos[comparable, 1] - ref_a) / ref_a
    err_b = 100.0 * np.abs(cos[comparable, 2] - ref_b) / ref_b
    error_figure, error_axis = plt.subplots(figsize=(7.1, 2.45))
    error_axis.plot(error_load, err_a, "o-", color="#1f77b4", markersize=2.65,
                    linewidth=1.15, label="point A")
    error_axis.plot(error_load, err_b, "o-", color="#d95f02", markersize=2.65,
                    linewidth=1.15, label="point B")
    error_axis.set_xlabel(r"$P/P_{\max}$")
    error_axis.set_ylabel(r"Relative deflection error (\%)")
    error_axis.set_xlim(0.0, 1.0)
    error_axis.set_ylim(bottom=0.0)
    error_axis.legend(frameon=True, loc="upper left", ncol=2, fontsize=7.7,
                      columnspacing=0.9, handletextpad=0.4, borderpad=0.45)
    _style(error_axis)
    _save(error_figure, directory / "Figure_4b_slit_annular_plate_error")

    _plot_surface(
        data,
        directory / "Figure_4c_slit_annular_plate",
        strip_count=mesh["radial_strips"],
        axial_count=2 * mesh["circumferential_sections"] + 1,
        transverse_count=3,
        view=(28, -62),
    )

    np.savetxt(directory / "figure4_reference.csv", ref, delimiter=",",
               header="P_over_Pmax,WA,WB", comments="")
    return {
        "benchmark": data["benchmark"],
        "mesh": data["mesh"],
        "A": _relative_errors(ref[:, 0], ref[:, 1], cos[:, 0], cos[:, 1]),
        "B": _relative_errors(ref[:, 0], ref[:, 2], cos[:, 0], cos[:, 2]),
    }


def plot_figure_4_shear_calibrated():
    """Compare the uncalibrated and effective-shear Figure 4 responses."""
    directory = ROOT / "slit_annular_plate"
    baseline_data = json.loads(FIGURE_4_RESULT.read_text(encoding="utf-8"))
    calibrated_data = json.loads(FIGURE_4_SHEAR_CALIBRATED_RESULT.read_text(encoding="utf-8"))
    baseline = np.asarray([(r["load_factor"], r["wa"], r["wb"])
                           for r in baseline_data["rows"]])
    calibrated = np.asarray([(r["load_factor"], r["wa"], r["wb"])
                             for r in calibrated_data["rows"]])
    ref = FIGURE_4_REFERENCE
    p_max = 0.8
    point_specs = ((1, "A", "#1f77b4"), (2, "B", "#d95f02"))

    figure, axes = plt.subplots(1, 2, figsize=(7.15, 3.55), sharey=True)
    for axis, (column, point, color) in zip(axes, point_specs):
        axis.plot(ref[:, column] / 10.0, ref[:, 0] * p_max / 0.1,
                  marker="s", fillstyle="none", color="#343434", linestyle="None",
                  markersize=4.4, markeredgewidth=1.15)
        axis.plot(baseline[:, column] / 10.0, baseline[:, 0] * p_max / 0.1,
                  color="#787878", linestyle="--", linewidth=1.0, marker="o", markersize=2.2)
        axis.plot(calibrated[:, column] / 10.0, calibrated[:, 0] * p_max / 0.1,
                  color=color, linestyle="-", linewidth=1.35, marker="o", markersize=2.5)
        axis.set_title(f"({chr(96 + column)}) Point {point}", pad=5.0)
        axis.set_xlabel(rf"Vertical deflection at {point} $(\times 10)$")
        axis.set_xlim(0.0, 1.8)
        axis.set_ylim(0.0, 8.0)
        _style(axis)
    axes[0].set_ylabel(r"Force/unit length $(\times 0.1)$")
    figure.legend(handles=[
        Line2D([], [], color="#343434", marker="s", markersize=4.8,
               markerfacecolor="none", linestyle="None", label="Sze et al. S4R (10×80)"),
        Line2D([], [], color="#787878", linestyle="--", linewidth=1.1,
               marker="o", markersize=3.2, label=r"Cosserat shell, $\alpha_s=5/6$"),
        Line2D([], [], color="#222222", linestyle="-", linewidth=1.35,
               marker="o", markersize=3.4, label=r"Cosserat shell, $\alpha_s=0.1$"),
    ], loc="upper center", ncol=3, frameon=True, fontsize=7.5,
       columnspacing=1.0, handletextpad=0.45, borderpad=0.4)
    figure.subplots_adjust(top=0.78, bottom=0.18, left=0.10, right=0.985, wspace=0.16)
    _save(figure, directory / "Figure_4b_slit_annular_plate_shear_calibrated")

    return {
        "baseline": {
            "A": _relative_errors(ref[:, 0], ref[:, 1], baseline[:, 0], baseline[:, 1]),
            "B": _relative_errors(ref[:, 0], ref[:, 2], baseline[:, 0], baseline[:, 2]),
        },
        "shear_calibrated": {
            "A": _relative_errors(ref[:, 0], ref[:, 1], calibrated[:, 0], calibrated[:, 1]),
            "B": _relative_errors(ref[:, 0], ref[:, 2], calibrated[:, 0], calibrated[:, 2]),
        },
    }


def plot_figure_4_mesh_refinement_low_load():
    """Plot only the accepted 10x80 continuation prefix through P/Pmax=0.3."""
    directory = ROOT / "slit_annular_plate"
    coarse_data = json.loads(FIGURE_4_SHEAR_CALIBRATED_RESULT.read_text(encoding="utf-8"))
    fine_restart = json.loads(FIGURE_4_SHEAR_CALIBRATED_10X80_RESTART.read_text(encoding="utf-8"))
    coarse = np.asarray([(r["load_factor"], r["wa"], r["wb"])
                         for r in coarse_data["rows"] if r["load_factor"] <= 0.3])
    fine = np.asarray([(r["load_factor"], r["wa"], r["wb"])
                       for r in fine_restart["rows"] if r["load_factor"] <= 0.3])
    ref = FIGURE_4_REFERENCE[FIGURE_4_REFERENCE[:, 0] <= 0.3]
    p_max = 0.8
    point_specs = ((1, "A", "#1f77b4"), (2, "B", "#d95f02"))

    figure, axes = plt.subplots(1, 2, figsize=(7.15, 3.55), sharey=True)
    for axis, (column, point, color) in zip(axes, point_specs):
        axis.plot(ref[:, column] / 10.0, ref[:, 0] * p_max / 0.1,
                  marker="s", fillstyle="none", color="#343434", linestyle="None",
                  markersize=4.4, markeredgewidth=1.15)
        axis.plot(coarse[:, column] / 10.0, coarse[:, 0] * p_max / 0.1,
                  color=color, linewidth=1.25, marker="o", markersize=2.8)
        axis.plot(fine[:, column] / 10.0, fine[:, 0] * p_max / 0.1,
                  color="#6a6a6a", linestyle="--", linewidth=1.15, marker="D", markersize=2.65)
        axis.set_title(f"({chr(96 + column)}) Point {point}", pad=5.0)
        axis.set_xlabel(rf"Vertical deflection at {point} $(\times 10)$")
        axis.set_xlim(0.0, 1.2)
        axis.set_ylim(0.0, 2.5)
        _style(axis)
    axes[0].set_ylabel(r"Force/unit length $(\times 0.1)$")
    figure.legend(handles=[
        Line2D([], [], color="#343434", marker="s", markersize=4.8,
               markerfacecolor="none", linestyle="None", label="Sze et al. S4R (10×80)"),
        Line2D([], [], color="#222222", linestyle="-", linewidth=1.25,
               marker="o", markersize=3.3, label=r"Cosserat shell, 20×20, $\alpha_s=0.1$"),
        Line2D([], [], color="#6a6a6a", linestyle="--", linewidth=1.15,
               marker="D", markersize=3.2, label=r"Cosserat shell, 10×80, $\alpha_s=0.1$"),
    ], loc="upper center", ncol=3, frameon=True, fontsize=7.3,
       columnspacing=0.8, handletextpad=0.4, borderpad=0.4)
    figure.subplots_adjust(top=0.78, bottom=0.18, left=0.10, right=0.985, wspace=0.16)
    _save(figure, directory / "Figure_4b_slit_annular_plate_mesh_refinement_low_load")

    return {
        "range": [0.025, 0.3],
        "fine_mesh": {"radial_strips": 10, "circumferential_sections": 80},
        "A": _relative_errors(ref[:, 0], ref[:, 1], fine[:, 0], fine[:, 1]),
        "B": _relative_errors(ref[:, 0], ref[:, 2], fine[:, 0], fine[:, 2]),
    }


def plot_figure_4_mesh_refinement_progress():
    """Plot every currently accepted 10x80 continuation state against S4R."""
    directory = ROOT / "slit_annular_plate"
    coarse_data = json.loads(FIGURE_4_SHEAR_CALIBRATED_RESULT.read_text(encoding="utf-8"))
    fine_restart = json.loads(FIGURE_4_SHEAR_CALIBRATED_10X80_RESTART.read_text(encoding="utf-8"))
    fine = np.asarray([(r["load_factor"], r["wa"], r["wb"])
                       for r in fine_restart["rows"]])
    if not len(fine):
        raise ValueError("the 10x80 restart file contains no accepted continuation state")

    accepted_max_load = min(float(fine[-1, 0]), float(FIGURE_4_REFERENCE[-1, 0]))
    ref = FIGURE_4_REFERENCE[FIGURE_4_REFERENCE[:, 0] <= accepted_max_load + 1.0e-12]
    coarse = np.asarray([(r["load_factor"], r["wa"], r["wb"])
                         for r in coarse_data["rows"]
                         if r["load_factor"] <= accepted_max_load + 1.0e-12])
    p_max = 0.8
    point_specs = ((1, "A", "#1f77b4"), (2, "B", "#d95f02"))

    figure, axes = plt.subplots(1, 2, figsize=(7.15, 3.55), sharey=True)
    for axis, (column, point, color) in zip(axes, point_specs):
        axis.plot(ref[:, column] / 10.0, ref[:, 0] * p_max / 0.1,
                  marker="s", fillstyle="none", color="#343434", linestyle="None",
                  markersize=4.4, markeredgewidth=1.15)
        axis.plot(coarse[:, column] / 10.0, coarse[:, 0] * p_max / 0.1,
                  color=color, linewidth=1.1, marker="o", markersize=2.3, alpha=0.55)
        axis.plot(fine[:, column] / 10.0, fine[:, 0] * p_max / 0.1,
                  color="#202020", linestyle="--", linewidth=1.15,
                  marker="D", markersize=2.65)
        axis.set_title(f"({chr(96 + column)}) Point {point}", pad=5.0)
        axis.set_xlabel(rf"Vertical deflection at {point} $(\times 10)$")
        axis.set_xlim(0.0, 1.55 if point == "A" else 1.9)
        axis.set_ylim(0.0, max(4.0, 1.05 * accepted_max_load * p_max / 0.1))
        _style(axis)
    axes[0].set_ylabel(r"Force/unit length $(\times 0.1)$")
    figure.legend(handles=[
        Line2D([], [], color="#343434", marker="s", markersize=4.8,
               markerfacecolor="none", linestyle="None", label="Sze et al. S4R (10×80)"),
        Line2D([], [], color="#555555", linestyle="-", linewidth=1.15,
               marker="o", markersize=3.0, label=r"Cosserat shell, 20×20, $\alpha_s=0.1$"),
        Line2D([], [], color="#202020", linestyle="--", linewidth=1.15,
               marker="D", markersize=3.1, label=r"Cosserat shell, 10×80, $\alpha_s=0.1$"),
    ], loc="upper center", ncol=3, frameon=True, fontsize=7.3,
       columnspacing=0.8, handletextpad=0.4, borderpad=0.4)
    figure.subplots_adjust(top=0.78, bottom=0.18, left=0.10, right=0.985, wspace=0.16)
    _save(figure, directory / "Figure_4b_slit_annular_plate_10x80_progress")

    return {
        "range": [float(fine[0, 0]), accepted_max_load],
        "accepted_points": int(len(fine)),
        "fine_mesh": {"radial_strips": 10, "circumferential_sections": 80},
        "A": _relative_errors(ref[:, 0], ref[:, 1], fine[:, 0], fine[:, 1]),
        "B": _relative_errors(ref[:, 0], ref[:, 2], fine[:, 0], fine[:, 2]),
    }


def plot_figure_8():
    directory = ROOT / "pinched_semi_cylinder"
    data = json.loads((directory / "pinched_semi_cylinder_results.json").read_text(encoding="utf-8"))
    rows = data["rows"]
    cos = np.asarray([(r["load_factor"], r["downward_deflection"]) for r in rows])
    ref = FIGURE_8_REFERENCE
    figure, axis = plt.subplots(figsize=(7.0, 5.25))
    # Paper coordinates: W/100 and P/1000, with Pmax = 2000.
    p_max = 2000.0
    axis.plot(ref[:, 1] / 100.0, ref[:, 0] * p_max / 1000.0, "o", fillstyle="none",
              color="#333333", markersize=4.6, label="Sze et al. S4R (40×40)")
    axis.plot(cos[:, 1] / 100.0, cos[:, 0] * p_max / 1000.0, "-", color="#1f77b4",
              linewidth=1.35, marker="o", markersize=3.2,
              label="Cosserat shell (16×16)")
    axis.set_xlabel(r"Downward deflection at point A $(\times 100)$")
    axis.set_ylabel(r"Load at point A $(\times 1000)$")
    axis.set_xlim(0.0, 2.2)
    axis.set_ylim(0.0, 2.0)
    axis.legend(frameon=True, fontsize=8, loc="upper left")
    _style(axis)
    _save(figure, directory / "Figure_8b_pinched_semi_cylinder")

    _plot_surface(
        data,
        directory / "Figure_8c_pinched_semi_cylinder",
        strip_count=16,
        axial_count=33,
        transverse_count=3,
        view=(24, -58),
    )

    np.savetxt(directory / "figure8_reference.csv", ref, delimiter=",",
               header="P_over_Pmax,downward_deflection", comments="")
    return {
        "benchmark": data["benchmark"],
        "mesh": data["mesh"],
        "isotropic": _relative_errors(ref[:, 0], ref[:, 1], cos[:, 0], cos[:, 1]),
    }


if __name__ == "__main__":
    summary = {
        "figure4": plot_figure_4(),
        "figure4_shear_calibrated": plot_figure_4_shear_calibrated(),
        "figure4_mesh_refinement_low_load": plot_figure_4_mesh_refinement_low_load(),
        "figure4_mesh_refinement_progress": plot_figure_4_mesh_refinement_progress(),
    }
    (ROOT / "benchmark_comparison_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))
