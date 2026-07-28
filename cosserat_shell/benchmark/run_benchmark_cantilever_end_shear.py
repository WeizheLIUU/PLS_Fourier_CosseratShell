"""Compare the Cosserat shell with Sze-Liu-Lo Table 2a (end shear)."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import csv
import json
import os
from pathlib import Path
import subprocess

import matplotlib.pyplot as plt
import numpy as np

from plot_benchmark_surface_comparisons import plot_shear


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[3]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"
SCENE = HERE / "Example_benchmark_cantilever_end_moment.py"
OUTPUT_DIR = HERE / "benchmark_outputs/cantilever_end_shear"
LOAD_FACTORS = tuple(round(0.05 * i, 2) for i in range(1, 21))
CHECK_FACTORS = (0.25, 0.50, 0.75, 1.00)
S4R_U = (0.026, 0.103, 0.224, 0.381, 0.563, 0.763, 0.971, 1.184, 1.396, 1.604,
          1.807, 2.002, 2.190, 2.370, 2.541, 2.705, 2.861, 3.010, 3.151, 3.286)
S4R_W = (0.663, 1.309, 1.922, 2.493, 3.015, 3.488, 3.912, 4.292, 4.631, 4.933,
          5.202, 5.444, 5.660, 5.855, 6.031, 6.190, 6.335, 6.467, 6.588, 6.698)
LENGTH = 10.0
WIDTH = 1.0
STEPS = 2000
RAMP_STEPS = 800


def run_case(sections, factor):
    output = OUTPUT_DIR / f"result_s{sections}_l{factor:.2f}.json"
    environment = os.environ.copy()
    environment.update({
        "COS_BENCHMARK_KIND": "end_shear",
        "COS_BENCHMARK_SECTIONS": str(sections),
        "COS_BENCHMARK_LOAD_FACTOR": str(factor),
        "COS_BENCHMARK_STEPS": str(STEPS),
        "COS_BENCHMARK_RAMP_STEPS": str(RAMP_STEPS),
        "COS_BENCHMARK_OUTPUT": str(output),
    })
    subprocess.run(
        [str(RUN_SOFA), "-g", "batch", "-n", str(STEPS), str(SCENE)],
        cwd=SOFA_ROOT, env=environment, check=True,
        stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT,
    )
    result = json.loads(output.read_text(encoding="utf-8"))
    result["tip_u"] = LENGTH - result["tip_numerical_x"]
    result["tip_w"] = -result["tip_numerical_z"]
    return result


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


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = [run_case(8, factor) for factor in LOAD_FACTORS]
    rows.extend(run_case(16, factor) for factor in CHECK_FACTORS)
    reference = {factor: (u, w) for factor, u, w in zip(LOAD_FACTORS, S4R_U, S4R_W)}

    csv_path = OUTPUT_DIR / "cantilever_end_shear_sze_comparison.csv"
    fields = ("load_factor", "n_sections", "tip_u", "tip_w", "s4r_u", "s4r_w",
              "relative_tip_error", "tail_tip_change", "converged")
    with csv_path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            u_ref, w_ref = reference[row["load_factor"]]
            error = np.hypot(row["tip_u"] - u_ref, row["tip_w"] - w_ref) / np.hypot(u_ref, w_ref)
            writer.writerow({
                "load_factor": row["load_factor"], "n_sections": row["n_sections"],
                "tip_u": row["tip_u"], "tip_w": row["tip_w"],
                "s4r_u": u_ref, "s4r_w": w_ref, "relative_tip_error": error,
                "tail_tip_change": row["tail_tip_change"],
                "converged": row["tail_tip_change"] / LENGTH < 2.0e-7,
            })

    primary = rows[:len(LOAD_FACTORS)]
    for row in primary:
        row.setdefault("tip_u", LENGTH - row["tip_numerical_x"])
        row.setdefault("tip_w", -row["tip_numerical_z"])
    errors = np.asarray([
        np.hypot(row["tip_u"] - u, row["tip_w"] - w) / np.hypot(u, w)
        for row, u, w in zip(primary, S4R_U, S4R_W)
    ])
    plot_path = plot_shear()
    print(f"CSV: {csv_path}")
    print(f"Plot: {plot_path}")
    print(f"Max/mean difference from S4R: {100*errors.max():.4f}% / {100*errors.mean():.4f}%")
    print(f"All cases converged: {all(row['tail_tip_change']/LENGTH < 2e-7 for row in rows)}")


if __name__ == "__main__":
    main()
