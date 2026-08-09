"""Plot the slit-annular-plate benchmark against the Sze--Liu--Lo S4R data.

The script collects every configured result file that exists.  In-progress
continuations are plotted too, with their legend entry marked ``partial``.
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "benchmark_outputs/slit_annular_plate"
REFERENCE = np.loadtxt(OUTPUT / "figure4_reference.csv", delimiter=",", skiprows=1)
DATASET = {
    "key": "strain_primary_shear080_10x80",
    "label": r"Cosserat shell (10$\times$80, $\alpha_s=0.8$)",
    "path": OUTPUT / "slit_annular_plate_collision2_shear080_10x80_results.json",
}
SLIT_CONFIGURATION_IMAGE = HERE.parents[3] / "cosserat_shell_v2/figure/slit.png"
IEEE_DOUBLE_COLUMN_WIDTH = 7.16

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
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.025,
})


def result_payload(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rows(payload):
    return np.asarray([(r["load_factor"], r["wa"], r["wb"]) for r in payload["rows"]])


def error(data, column):
    mask = (data[:, 0] >= REFERENCE[0, 0] - 1.0e-12) & (data[:, 0] <= REFERENCE[-1, 0] + 1.0e-12)
    x = data[mask, 0]
    reference = np.interp(x, REFERENCE[:, 0], REFERENCE[:, column])
    return x, 100.0 * np.abs(data[mask, column] - reference) / reference


def sofa_overlay_colormap():
    """Reproduce ShellHookeLawForceField::energyColor for a normalized scalar."""
    values = np.linspace(0.0, 1.0, 256)
    x = 4.0 * values
    red = np.clip(np.minimum(x - 1.5, -x + 4.5), 0.0, 1.0)
    green = np.clip(np.minimum(x - 0.5, -x + 3.5), 0.0, 1.0)
    blue = np.clip(np.minimum(x + 0.5, -x + 2.5), 0.0, 1.0)
    return mpl.colors.ListedColormap(np.column_stack((red, green, blue)))


def load_dataset():
    if not DATASET["path"].is_file():
        raise FileNotFoundError(f"Result not found: {DATASET['path']}")
    payload = result_payload(DATASET["path"])
    complete = bool(payload.get("complete", False))
    level_count = len(payload.get("rows", []))
    requested_count = len(payload.get("requested_load_factors", []))
    label = DATASET["label"]
    if not complete:
        label += f" [partial: {level_count}/{requested_count} levels]"
        print(f"[partial] plotting {level_count}/{requested_count} accepted levels")
    return {
        **DATASET,
        "data": rows(payload),
        "complete": complete,
        "level_count": level_count,
        "requested_count": requested_count,
        "plot_label": label,
    }


def main():
    dataset = load_dataset()
    data = dataset["data"]
    colors = {"A": "#315A72", "B": "#A65346"}
    result_markevery = max(1, len(data) // 16)
    figure = plt.figure(figsize=(IEEE_DOUBLE_COLUMN_WIDTH, 3.55))
    grid = figure.add_gridspec(
        1, 2, width_ratios=(1.16, 0.95), wspace=0.08,
        left=0.075, right=0.985, bottom=0.15, top=0.89,
    )
    axis = figure.add_subplot(grid[0, 0])

    # The S4R reference is a continuous literature curve. Cosserat results
    # remain discrete markers because the two datasets do not share samples.
    axis.plot(
        REFERENCE[:, 1] / 10.0,
        REFERENCE[:, 0] * 8.0,
        color=colors["A"],
        linestyle="-",
        linewidth=1.35,
        label="S4R, point A",
        zorder=2,
    )
    axis.plot(
        REFERENCE[:, 2] / 10.0,
        REFERENCE[:, 0] * 8.0,
        color=colors["B"],
        linestyle="-",
        linewidth=1.35,
        label="S4R, point B",
        zorder=2,
    )
    axis.plot(
        data[:, 1] / 10.0,
        data[:, 0] * 8.0,
        color=colors["A"],
        linestyle="none",
        marker="s",
        markevery=result_markevery,
        markerfacecolor="none",
        markeredgewidth=1.05,
        markersize=4.5,
        label="Cosserat, point A",
        zorder=3,
    )
    axis.plot(
        data[:, 2] / 10.0,
        data[:, 0] * 8.0,
        color=colors["B"],
        linestyle="none",
        marker="s",
        markevery=result_markevery,
        markerfacecolor="none",
        markeredgewidth=1.05,
        markersize=4.5,
        label="Cosserat, point B",
        zorder=3,
    )
    axis.set_xlabel(r"Vertical deflection at points A and B $(\times 10)$")
    axis.set_ylabel(r"Force per unit length $(\times 0.1)$")
    axis.set_xlim(0.0, 1.8)
    axis.set_ylim(0.0, 8.0)
    axis.grid(True, color="#b0b0b0", linewidth=0.55, alpha=0.35)
    axis.tick_params(direction="in", top=True, right=True, length=3.0, width=0.7)
    axis.legend(
        loc="lower right",
        ncol=2,
        frameon=True,
        framealpha=0.92,
        borderpad=0.35,
        handletextpad=0.35,
        columnspacing=0.75,
        labelspacing=0.25,
    )
    image_axis = figure.add_subplot(grid[0, 1])
    if not SLIT_CONFIGURATION_IMAGE.is_file():
        raise FileNotFoundError(f"Configuration image not found: {SLIT_CONFIGURATION_IMAGE}")
    image_axis.imshow(plt.imread(SLIT_CONFIGURATION_IMAGE))
    image_axis.set_axis_off()
    scalar_map = mpl.cm.ScalarMappable(
        norm=mpl.colors.Normalize(vmin=0.0, vmax=1.0),
        cmap=sofa_overlay_colormap(),
    )
    colorbar = figure.colorbar(
        scalar_map, ax=image_axis, orientation="horizontal",
        fraction=0.042, pad=0.012, aspect=28,
    )
    colorbar.set_ticks((0.0, 0.5, 1.0))
    colorbar.set_label("Normalized shell-strain magnitude (auto range)",
                       fontsize=7.0, labelpad=1.0)
    colorbar.ax.tick_params(labelsize=6.5, direction="in", length=2.0, pad=1.0)
    colorbar.outline.set_linewidth(0.5)

    axis.set_title("(a) Load-displacement response", fontweight="bold", pad=5.0)
    image_axis.set_title("(b) Deformed configuration", fontweight="bold", pad=5.0)

    stem = OUTPUT / "slit_annular_plate_sze_comparison"
    figure.savefig(stem.with_suffix(".pdf"))
    figure.savefig(stem.with_suffix(".png"), dpi=600)
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(6.6, 3.2))
    summary = {}
    for column, label in ((1, "A"), (2, "B")):
        x, e = error(data, column)
        axis.plot(
            x,
            e,
            color=colors[label],
            linewidth=1.25,
            marker="o",
            markevery=max(1, len(x) // 16),
            markersize=3.7,
            markeredgecolor="white",
            markeredgewidth=0.4,
            label=f"Point {label}",
        )
        summary[f"{DATASET['key']}_{label}"] = {
            "complete": dataset["complete"],
            "accepted_levels": dataset["level_count"],
            "requested_levels": dataset["requested_count"],
            "mean_percent": float(e.mean()),
            "max_percent": float(e.max()),
            "final_percent": float(e[-1]),
        }
    axis.set_xlabel(r"$P/P_{\max}$")
    axis.set_ylabel("Relative deflection error (%)")
    axis.set_xlim(0.0, 1.0)
    axis.grid(True, color="#b0b0b0", linewidth=0.55, alpha=0.35)
    axis.tick_params(direction="in", top=True, right=True)
    axis.legend(loc="upper left", frameon=True, borderpad=0.35)
    figure.tight_layout()
    stem = OUTPUT / "Figure_4b_slit_annular_plate_collision2_error"
    figure.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(stem.with_suffix(".png"), dpi=320, bbox_inches="tight")
    plt.close(figure)
    (OUTPUT / "slit_annular_plate_collision2_comparison.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
