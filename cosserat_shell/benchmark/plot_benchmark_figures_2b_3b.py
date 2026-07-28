"""Reproduce the layout of Figures 2b and 3b from Sze-Liu-Lo (2004)."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import csv
from pathlib import Path

import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
OUTPUT_ROOT = HERE / "benchmark_outputs"


def read_primary(path):
    with path.open(encoding="utf-8") as source:
        return [row for row in csv.DictReader(source) if int(row["n_sections"]) == 8]


def finish(figure, stem):
    png = stem.with_suffix(".png")
    pdf = stem.with_suffix(".pdf")
    figure.tight_layout()
    figure.savefig(png, dpi=220)
    figure.savefig(pdf)
    plt.close(figure)
    print(png)
    print(pdf)


def plot_figure_2b():
    directory = OUTPUT_ROOT / "cantilever_end_shear"
    rows = read_primary(directory / "cantilever_end_shear_sze_comparison.csv")
    load = [float(row["load_factor"]) for row in rows]
    cos_u = [float(row["tip_u"]) for row in rows]
    cos_w = [float(row["tip_w"]) for row in rows]
    s4r_u = [float(row["s4r_u"]) for row in rows]
    s4r_w = [float(row["s4r_w"]) for row in rows]

    figure, axis = plt.subplots(figsize=(7.2, 5.4))
    axis.plot(s4r_u, load, "s--", color="#2869a6", fillstyle="none", label=r"S4R $-U_{tip}$")
    axis.plot(s4r_w, load, "s--", color="#cf5c20", fillstyle="none", label=r"S4R $W_{tip}$")
    axis.plot(cos_u, load, "o-", color="#2869a6", markersize=3.5, label=r"Cosserat $-U_{tip}$")
    axis.plot(cos_w, load, "o-", color="#cf5c20", markersize=3.5, label=r"Cosserat $W_{tip}$")
    axis.set_xlabel("Tip deflection")
    axis.set_ylabel(r"End force $P/P_{max}$")
    axis.set_xlim(left=0.0)
    axis.set_ylim(0.0, 1.03)
    axis.grid(True, alpha=0.25)
    axis.legend(fontsize=8)
    axis.set_title("Cantilever subjected to end shear force")
    finish(figure, directory / "Figure_2b_end_shear")


def plot_figure_3b():
    directory = OUTPUT_ROOT / "cantilever_end_moment"
    rows = read_primary(directory / "cantilever_end_moment_sze_comparison.csv")
    load = [float(row["load_factor"]) for row in rows]
    scale = 10.0
    values = {
        "cos_u": [float(row["tip_u"]) / scale for row in rows],
        "cos_w": [float(row["tip_w"]) / scale for row in rows],
        "s4r_u": [float(row["s4r_u"]) / scale for row in rows],
        "s4r_w": [float(row["s4r_w"]) / scale for row in rows],
        "exact_u": [float(row["exact_u"]) / scale for row in rows],
        "exact_w": [float(row["exact_w"]) / scale for row in rows],
    }

    figure, axis = plt.subplots(figsize=(7.2, 5.4))
    axis.plot(values["exact_u"], load, "k-", linewidth=1.8, label=r"Exact $-U_{tip}$")
    axis.plot(values["exact_w"], load, "k--", linewidth=1.8, label=r"Exact $W_{tip}$")
    axis.plot(values["s4r_u"], load, "s", color="#2869a6", fillstyle="none", label=r"S4R $-U_{tip}$")
    axis.plot(values["s4r_w"], load, "s", color="#cf5c20", fillstyle="none", label=r"S4R $W_{tip}$")
    axis.plot(values["cos_u"], load, "o", color="#2869a6", markersize=3.5, label=r"Cosserat $-U_{tip}$")
    axis.plot(values["cos_w"], load, "o", color="#cf5c20", markersize=3.5, label=r"Cosserat $W_{tip}$")
    axis.set_xlabel(r"Tip deflection $(\times 10)$")
    axis.set_ylabel(r"End moment $M/M_{max}$")
    axis.set_xlim(0.0, 1.55)
    axis.set_ylim(0.0, 1.03)
    axis.grid(True, alpha=0.25)
    axis.legend(fontsize=8, ncol=2)
    axis.set_title("Cantilever subjected to end moment")
    finish(figure, directory / "Figure_3b_end_moment")


if __name__ == "__main__":
    plot_figure_2b()
    plot_figure_3b()
