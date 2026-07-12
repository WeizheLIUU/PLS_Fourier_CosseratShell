"""Compare the Cosserat shell with Sze-Liu-Lo Table 2a (end shear)."""

import csv
import json
import os
from pathlib import Path
import subprocess

import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[4]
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
    errors = np.asarray([
        np.hypot(row["tip_u"] - u, row["tip_w"] - w) / np.hypot(u, w)
        for row, u, w in zip(primary, S4R_U, S4R_W)
    ])
    figure, axes = plt.subplots(2, 2, figsize=(12, 9))
    for axis, reference_values, key, label in (
        (axes[0, 0], S4R_U, "tip_u", r"$-U_{tip}$"),
        (axes[0, 1], S4R_W, "tip_w", r"$W_{tip}$"),
    ):
        axis.plot(LOAD_FACTORS, reference_values, "s--", fillstyle="none", label="Sze et al. S4R (16x1)")
        axis.plot(LOAD_FACTORS, [row[key] for row in primary], "o-", markersize=4,
                  label="Cosserat shell (8 sections)")
        axis.set_xlabel(r"$P/P_{max}$")
        axis.set_ylabel(label)
        axis.grid(True, alpha=0.3)
        axis.legend(fontsize=8)

    axes[1, 0].plot(LOAD_FACTORS, 100.0 * errors, "o-")
    axes[1, 0].set_xlabel(r"$P/P_{max}$")
    axes[1, 0].set_ylabel("difference from S4R [%]")
    axes[1, 0].grid(True, alpha=0.3)

    for factor in CHECK_FACTORS:
        row = primary[LOAD_FACTORS.index(factor)]
        centerline = np.asarray(row["numerical_centerline_xz"])
        axes[1, 1].plot(centerline[:, 0], centerline[:, 1], "o-", markersize=3,
                        label=f"P/Pmax={factor:g}")
    axes[1, 1].set_aspect("equal", adjustable="box")
    axes[1, 1].set_xlabel("x")
    axes[1, 1].set_ylabel("z")
    axes[1, 1].set_title("Deformed centerlines")
    axes[1, 1].grid(True, alpha=0.3)
    axes[1, 1].legend(fontsize=8)

    figure.suptitle("Sze-Liu-Lo cantilever under end shear force")
    figure.tight_layout()
    plot_path = OUTPUT_DIR / "cantilever_end_shear_sze_comparison.png"
    figure.savefig(plot_path, dpi=200)
    print(f"CSV: {csv_path}")
    print(f"Plot: {plot_path}")
    print(f"Max/mean difference from S4R: {100*errors.max():.4f}% / {100*errors.mean():.4f}%")
    print(f"All cases converged: {all(row['tail_tip_change']/LENGTH < 2e-7 for row in rows)}")


if __name__ == "__main__":
    main()
