"""Compare the Cosserat shell with Sze-Liu-Lo Table 3a and the exact solution."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import csv
import json
import math
import os
from pathlib import Path
import subprocess

import matplotlib.pyplot as plt
import numpy as np

from plot_benchmark_surface_comparisons import plot_moment


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[3]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"
SCENE = HERE / "Example_benchmark_cantilever_end_moment.py"
OUTPUT_DIR = HERE / "benchmark_outputs/cantilever_end_moment"
LOAD_FACTORS = tuple(round(0.05 * i, 2) for i in range(1, 21))
SHAPE_FACTORS = (0.25, 0.50, 0.75, 1.00)
RELAXATION_STEPS = 3000
RAMP_STEPS = 1000
LENGTH = 12.0
WIDTH = 1.0

# Sze, Liu & Lo (2004), Table 3a, 16x1 ABAQUS S4R mesh.
S4R_U = (
    0.196, 0.773, 1.698, 2.916, 4.357, 5.942, 7.582, 9.191, 10.687, 12.000,
    13.075, 13.875, 14.384, 14.603, 14.556, 14.280, 13.826, 13.254, 12.625, 12.000,
)
S4R_W = (
    1.870, 3.648, 5.249, 6.600, 7.643, 8.338, 8.671, 8.646, 8.291, 7.652,
    6.788, 5.772, 4.678, 3.583, 2.556, 1.656, 0.931, 0.407, 0.099, 0.000,
)


def exact_tip(load_factor):
    angle = 2.0 * math.pi * load_factor
    x = LENGTH * math.sin(angle) / angle
    z = LENGTH * (math.cos(angle) - 1.0) / angle
    return LENGTH - x, -z


def surface_grid(row):
    if "numerical_surface_xyz" in row:
        return np.asarray(row["numerical_surface_xyz"])
    centerline = np.asarray(row["numerical_centerline_xz"])
    y = np.linspace(-0.5 * WIDTH, 0.5 * WIDTH, 3)
    return np.stack((
        np.tile(centerline[:, 0], (len(y), 1)),
        np.tile(y[:, None], (1, len(centerline))),
        np.tile(centerline[:, 1], (len(y), 1)),
    ), axis=2)


def run_case(sections, load_factor):
    output = OUTPUT_DIR / f"result_s{sections}_l{load_factor:.2f}.json"
    environment = os.environ.copy()
    environment.update({
        "COS_BENCHMARK_SECTIONS": str(sections),
        "COS_BENCHMARK_LOAD_FACTOR": str(load_factor),
        "COS_BENCHMARK_OUTPUT": str(output),
        "COS_BENCHMARK_STEPS": str(RELAXATION_STEPS),
        "COS_BENCHMARK_RAMP_STEPS": str(RAMP_STEPS),
    })
    subprocess.run(
        [str(RUN_SOFA), "-g", "batch", "-n", str(RELAXATION_STEPS), str(SCENE)],
        cwd=SOFA_ROOT, env=environment, check=True,
        stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT,
    )
    result = json.loads(output.read_text(encoding="utf-8"))
    result["tip_u"] = LENGTH - result["tip_numerical_x"]
    result["tip_w"] = -result["tip_numerical_z"]
    result["exact_u"], result["exact_w"] = exact_tip(load_factor)
    return result


def write_csv(rows):
    path = OUTPUT_DIR / "cantilever_end_moment_sze_comparison.csv"
    fields = (
        "load_factor", "n_sections", "strain_dofs", "tip_u", "tip_w",
        "exact_u", "exact_w", "s4r_u", "s4r_w", "relative_centerline_error",
        "tail_tip_change", "converged",
    )
    s4r = {factor: (u, w) for factor, u, w in zip(LOAD_FACTORS, S4R_U, S4R_W)}
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            s4r_u, s4r_w = s4r[row["load_factor"]]
            record = {field: row.get(field) for field in fields}
            record.update(
                s4r_u=s4r_u,
                s4r_w=s4r_w,
                converged=row["tail_tip_change"] / LENGTH < 2.0e-7,
            )
            writer.writerow(record)
    return path


def make_plot(rows):
    primary = [row for row in rows if row["n_sections"] == 8]
    for row in primary:
        row.setdefault("tip_u", LENGTH - row["tip_numerical_x"])
        row.setdefault("tip_w", -row["tip_numerical_z"])
    exact_u = [exact_tip(factor)[0] for factor in LOAD_FACTORS]
    exact_w = [exact_tip(factor)[1] for factor in LOAD_FACTORS]
    figure, axes = plt.subplots(2, 2, figsize=(12, 9))

    for axis, exact, s4r, key, label in (
        (axes[0, 0], exact_u, S4R_U, "tip_u", r"$-U_{tip}$"),
        (axes[0, 1], exact_w, S4R_W, "tip_w", r"$W_{tip}$"),
    ):
        axis.plot(LOAD_FACTORS, exact, "k-", linewidth=2, label="Exact circular arc")
        axis.plot(LOAD_FACTORS, s4r, "s", fillstyle="none", label="Sze et al. S4R (16x1)")
        axis.plot(LOAD_FACTORS, [row[key] for row in primary], "o", markersize=4,
                  label="Cosserat shell (8 sections)")
        axis.set_xlabel(r"$M/M_{max}$")
        axis.set_ylabel(label)
        axis.grid(True, alpha=0.3)
        axis.legend(fontsize=8)

    exact_norm = np.hypot(exact_u, exact_w)
    cos_error = np.hypot(
        np.asarray([row["tip_u"] for row in primary]) - exact_u,
        np.asarray([row["tip_w"] for row in primary]) - exact_w,
    ) / np.maximum(exact_norm, 1.0e-15)
    s4r_error = np.hypot(np.asarray(S4R_U) - exact_u, np.asarray(S4R_W) - exact_w) \
        / np.maximum(exact_norm, 1.0e-15)
    axes[1, 0].remove()

    surface_axis = axes[1, 1]
    surface_axis.remove()
    surface_axis = figure.add_subplot(2, 2, 4, projection="3d")
    for factor in SHAPE_FACTORS:
        row = primary[LOAD_FACTORS.index(factor)]
        surface = surface_grid(row)
        surface_axis.plot_surface(
            surface[:, :, 0], surface[:, :, 1], surface[:, :, 2],
            alpha=0.42, linewidth=0.35, edgecolor="k",
        )
        surface_axis.plot([], [], [], label=f"M/Mmax={factor:g}")
    surface_axis.set_xlabel("x")
    surface_axis.set_ylabel("y")
    surface_axis.set_zlabel("z")
    surface_axis.set_title("Deformed shell surfaces")
    surface_axis.view_init(elev=24, azim=-62)
    surface_axis.legend(fontsize=8)

    figure.suptitle("Sze-Liu-Lo cantilever under end moment")
    figure.tight_layout()
    path = OUTPUT_DIR / "cantilever_end_moment_sze_comparison.png"
    figure.savefig(path, dpi=200)
    return path, cos_error, s4r_error


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = [run_case(8, factor) for factor in LOAD_FACTORS]
    rows.extend(run_case(16, factor) for factor in SHAPE_FACTORS)
    csv_path = write_csv(rows)
    plot_path = plot_moment()
    primary = rows[:len(LOAD_FACTORS)]
    cos_error = np.hypot(
        np.asarray([row["tip_u"] for row in primary]) - np.asarray([exact_tip(factor)[0] for factor in LOAD_FACTORS]),
        np.asarray([row["tip_w"] for row in primary]) - np.asarray([exact_tip(factor)[1] for factor in LOAD_FACTORS]),
    ) / np.maximum(np.hypot(
        [exact_tip(factor)[0] for factor in LOAD_FACTORS],
        [exact_tip(factor)[1] for factor in LOAD_FACTORS],
    ), 1.0e-15)
    s4r_error = np.hypot(
        np.asarray(S4R_U) - np.asarray([exact_tip(factor)[0] for factor in LOAD_FACTORS]),
        np.asarray(S4R_W) - np.asarray([exact_tip(factor)[1] for factor in LOAD_FACTORS]),
    ) / np.maximum(np.hypot(
        [exact_tip(factor)[0] for factor in LOAD_FACTORS],
        [exact_tip(factor)[1] for factor in LOAD_FACTORS],
    ), 1.0e-15)
    print(f"CSV: {csv_path}")
    print(f"Plot: {plot_path}")
    print(f"Cosserat max/mean tip error: {cos_error.max():.6e} / {cos_error.mean():.6e}")
    print(f"S4R max/mean tip error:      {s4r_error.max():.6e} / {s4r_error.mean():.6e}")
    print(f"All cases converged: {all(row['tail_tip_change'] / LENGTH < 2.0e-7 for row in rows)}")


if __name__ == "__main__":
    main()
