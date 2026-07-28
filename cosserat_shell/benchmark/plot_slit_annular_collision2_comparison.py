"""Plot the slit-annular-plate benchmark against the Sze--Liu--Lo S4R data.

The script collects every configured result file that exists.  In-progress
continuations are plotted too, with their legend entry marked ``partial``.
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import json
from pathlib import Path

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

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 10,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 7.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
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
    colors = {"A": "#0072B2", "B": "#D55E00"}
    reference_markevery = max(1, len(REFERENCE) // 12)
    result_markevery = max(1, len(data) // 16)
    figure, axis = plt.subplots(figsize=(6.6, 4.45))

    # Lines carry the full load--deflection path; sparse markers keep the
    # publication figure readable while preserving the original samples.
    axis.plot(
        REFERENCE[:, 1] / 10.0,
        REFERENCE[:, 0] * 8.0,
        color=colors["A"],
        linestyle=(0, (3.0, 1.8)),
        linewidth=1.15,
        marker="s",
        markevery=reference_markevery,
        markerfacecolor="white",
        markeredgewidth=1.15,
        markersize=4.8,
        label="S4R reference, point A",
        zorder=2,
    )
    axis.plot(
        REFERENCE[:, 2] / 10.0,
        REFERENCE[:, 0] * 8.0,
        color=colors["B"],
        linestyle=(0, (3.0, 1.8)),
        linewidth=1.15,
        marker="s",
        markevery=reference_markevery,
        markerfacecolor="white",
        markeredgewidth=1.15,
        markersize=4.8,
        label="S4R reference, point B",
        zorder=2,
    )
    axis.plot(
        data[:, 1] / 10.0,
        data[:, 0] * 8.0,
        color=colors["A"],
        linewidth=1.45,
        marker="o",
        markevery=result_markevery,
        markerfacecolor=colors["A"],
        markeredgecolor="white",
        markeredgewidth=0.45,
        markersize=4.1,
        label="Cosserat shell, point A",
        zorder=3,
    )
    axis.plot(
        data[:, 2] / 10.0,
        data[:, 0] * 8.0,
        color=colors["B"],
        linewidth=1.45,
        marker="o",
        markevery=result_markevery,
        markerfacecolor=colors["B"],
        markeredgecolor="white",
        markeredgewidth=0.45,
        markersize=4.1,
        label="Cosserat shell, point B",
        zorder=3,
    )
    axis.set_xlabel(r"Vertical deflection at points A and B $(\times 10)$")
    axis.set_ylabel(r"Force per unit length $(\times 0.1)$")
    axis.set_xlim(0.0, 1.8)
    axis.set_ylim(0.0, 8.0)
    axis.grid(True, color="#b0b0b0", linewidth=0.55, alpha=0.35)
    axis.tick_params(direction="in", top=True, right=True)
    axis.legend(
        loc="upper left",
        ncol=2,
        frameon=True,
        framealpha=0.92,
        borderpad=0.45,
        handletextpad=0.45,
        columnspacing=1.0,
    )
    figure.tight_layout()
    stem = OUTPUT / "Figure_4b_slit_annular_plate_collision2_comparison"
    figure.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(stem.with_suffix(".png"), dpi=320, bbox_inches="tight")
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
