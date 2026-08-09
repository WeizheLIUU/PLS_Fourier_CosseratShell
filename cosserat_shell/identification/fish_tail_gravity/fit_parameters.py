"""Fit effective Young's modulus and density to the gravity marker shape."""

from __future__ import annotations

import argparse
import copy
import json
import math
import shutil
import subprocess
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[4]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"
SCENE = HERE / "Example_fish_tail_gravity_identification.py"
CONFIG_PATH = HERE / "active_config.json"
OUTPUT_DIR = HERE / "outputs"
TARGET_PATH = HERE / "measured_targets.json"


def _run_candidate(config, evaluation, steps):
    candidate = copy.deepcopy(config)
    candidate["output_name"] = f"fit_eval_{evaluation:03d}"
    CONFIG_PATH.write_text(json.dumps(candidate, indent=2), encoding="utf-8")
    result = subprocess.run(
        [str(RUN_SOFA), "-g", "batch", "-n", str(steps), str(SCENE)],
        cwd=SOFA_ROOT,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        errors="replace",
        check=False,
    )
    if result.returncode:
        raise RuntimeError(result.stdout)
    summary_path = OUTPUT_DIR / f"fit_eval_{evaluation:03d}_summary.json"
    if not summary_path.is_file():
        raise RuntimeError(f"SOFA did not create {summary_path}")
    return json.loads(summary_path.read_text(encoding="utf-8")), summary_path


def _residual_mm(summary, marker_names):
    return np.asarray([
        1000.0 * value
        for name in marker_names
        for value in summary["error_vectors_m"][name]
    ])


def _plot_comparison(best_summary, output_path):
    import matplotlib.pyplot as plt

    targets = json.loads(TARGET_PATH.read_text(encoding="utf-8"))["relative_targets"]
    profiles = best_summary["settled_rod_profiles_m"]
    simulated = best_summary["settled_relative_positions_m"]
    names = tuple(targets)

    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9,
        "axes.linewidth": 0.8,
        "xtick.direction": "in",
        "ytick.direction": "in",
    })
    figure, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)
    colors = {"0": "#D55E00", "4": "#009E73", "8": "#0072B2"}
    labels = {"0": "Lower outer rod", "4": "Center rod", "8": "Upper outer rod"}
    for rod in ("0", "4", "8"):
        values = np.asarray(profiles[rod]) * 1000.0
        axes[0].plot(values[:, 0], values[:, 2], "-o", ms=2.5, lw=1.4,
                     color=colors[rod], label=labels[rod])
    for index, name in enumerate(names):
        point = 1000.0 * np.asarray(targets[name]["displacement"])
        axes[0].scatter(point[0], point[2], s=34, marker="x", linewidths=1.5,
                        color="black", label="Measured marker" if index == 0 else None,
                        zorder=5)
    axes[0].set_xlabel(r"$X$ displacement (mm)")
    axes[0].set_ylabel(r"$Z$ displacement (mm)")
    axes[0].set_aspect("equal", adjustable="box")
    axes[0].grid(alpha=0.2, linewidth=0.5)
    axes[0].legend(frameon=False, fontsize=7, loc="best")

    norms = [
        1000.0 * np.linalg.norm(
            np.asarray(simulated[name]) - np.asarray(targets[name]["displacement"])
        )
        for name in names
    ]
    short_names = ["U-D5", "U-tip", "L-D5", "L-tip", "C-tip"]
    axes[1].bar(np.arange(len(names)), norms, color="#4C78A8", width=0.68)
    axes[1].set_xticks(np.arange(len(names)), short_names, rotation=25, ha="right")
    axes[1].set_ylabel("Euclidean marker error (mm)")
    axes[1].grid(axis="y", alpha=0.2, linewidth=0.5)
    axes[1].set_axisbelow(True)
    figure.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=1600)
    parser.add_argument("--max-evals", type=int, default=10)
    parser.add_argument("--fit-density", action="store_true",
                        help="Fit rho jointly with E. Without this flag, rho is fixed to the measured prior.")
    parser.add_argument("--density-prior", type=float, default=1090.0)
    parser.add_argument("--density-prior-sigma", type=float, default=100.0)
    parser.add_argument("--output", type=Path, default=OUTPUT_DIR / "fit_result.json")
    args = parser.parse_args()

    try:
        from scipy.optimize import least_squares
    except ImportError as exc:
        raise SystemExit("scipy is required for fitting") from exc

    original = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    marker_names = tuple(
        json.loads(TARGET_PATH.read_text(encoding="utf-8"))["relative_targets"]
    )
    initial_e = float(original["material"]["young_modulus"])
    initial_rho = float(original["mass"]["density"])
    evaluation = 0
    cache = {}

    def evaluate(log_parameters, return_summary=False):
        nonlocal evaluation
        young = 10.0 ** float(log_parameters[0])
        density = 10.0 ** float(log_parameters[1]) if args.fit_density else args.density_prior
        key = (round(math.log10(young), 8), round(math.log10(density), 8))
        if key not in cache:
            evaluation += 1
            config = copy.deepcopy(original)
            config["material"]["young_modulus"] = young
            config["mass"]["density"] = density
            summary, path = _run_candidate(config, evaluation, args.steps)
            cache[key] = (summary, path)
            print(
                f"evaluation={evaluation:02d}, E={young / 1.0e6:.6g} MPa, "
                f"rho={density:.6g} kg/m^3, RMSE={summary['rmse_mm']:.6g} mm",
                flush=True,
            )
        summary, path = cache[key]
        residual = _residual_mm(summary, marker_names)
        if args.fit_density:
            residual = np.append(
                residual,
                (density - args.density_prior) / args.density_prior_sigma,
            )
        if return_summary:
            return residual, summary, path
        return residual

    if args.fit_density:
        x0 = np.log10([initial_e, initial_rho])
        lower = np.log10([1.0e6, 500.0])
        upper = np.log10([1.0e8, 1600.0])
    else:
        x0 = np.asarray([math.log10(initial_e)])
        lower = np.asarray([math.log10(1.0e6)])
        upper = np.asarray([math.log10(1.0e8)])

    try:
        result = least_squares(
            evaluate,
            x0,
            bounds=(lower, upper),
            max_nfev=args.max_evals,
            x_scale="jac",
            diff_step=0.005,
        )
        residual, best_summary, best_path = evaluate(result.x, return_summary=True)
    finally:
        CONFIG_PATH.write_text(json.dumps(original, indent=2), encoding="utf-8")

    young = 10.0 ** float(result.x[0])
    density = 10.0 ** float(result.x[1]) if args.fit_density else args.density_prior
    singular_values = np.linalg.svd(result.jac, compute_uv=False).tolist()
    condition = (
        singular_values[0] / singular_values[-1]
        if singular_values and singular_values[-1] > 0.0
        else math.inf
    )
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    best_copy = OUTPUT_DIR / "best_fit_summary.json"
    shutil.copy2(best_path, best_copy)
    plot_path = OUTPUT_DIR / "gravity_fit_comparison.png"
    _plot_comparison(best_summary, plot_path)
    output = {
        "fitted_parameters": {
            "young_modulus_Pa": young,
            "density_kg_m3": density,
            "rho_over_E": density / young,
        },
        "marker_rmse_mm": best_summary["rmse_mm"],
        "evaluations": evaluation,
        "steps_per_evaluation": args.steps,
        "fit_density": args.fit_density,
        "jacobian_singular_values": singular_values,
        "jacobian_condition_number": condition,
        "best_summary": str(best_copy),
        "comparison_plot": str(plot_path),
        "interpretation": (
            "A single settled gravity shape primarily identifies rho/E. "
            "The fixed 4 g guide-extension mass gives weak additional separation, "
            "but rho remains prior-sensitive and should be measured independently."
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(json.dumps(output, indent=2), flush=True)


if __name__ == "__main__":
    main()
