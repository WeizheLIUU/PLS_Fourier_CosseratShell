"""Black-box fit of equilibrium-sensitive gripper parameters.

The script repeatedly runs the dynamic SOFA identification scene.  The
experimental JSON must contain ``trial_marker_means`` with the same trial and
marker names as the scene summary.  Only parameters that affect the settled
configuration should be fitted here; damping and mass are identified from the
recorded transient in a separate dynamic pass described in README_zh.md.
"""

from __future__ import annotations

import argparse
import copy
import json
import subprocess
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[3]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"
SCENE = HERE / "Example_single_gripper_identification.py"
CONFIG_PATH = HERE / "active_config.json"
OUTPUT_DIR = HERE / "outputs"

PARAMETERS = {
    "young_modulus": ("material.young_modulus", 5.0e4, 2.0e6),
    "shear_correction": ("material.shear_correction", 0.1, 1.0),
    "drilling_correction": ("material.drilling_correction", 0.1, 1.5),
    "cable_scale": ("cable.displacement_scale", 0.5, 1.5),
}


def _get(data, path):
    value = data
    for part in path.split("."):
        value = value[part]
    return value


def _set(data, path, value):
    parts = path.split(".")
    target = data
    for part in parts[:-1]:
        target = target.setdefault(part, {})
    target[parts[-1]] = float(value)


def _residual(predicted, measured):
    residuals = []
    for trial, marker_data in measured["trial_marker_means"].items():
        if trial not in predicted.get("trial_marker_means", {}):
            continue
        for marker, axes in marker_data.items():
            if marker not in predicted["trial_marker_means"][trial]:
                continue
            for axis in ("x", "y", "z"):
                scale = max(1.0e-4, abs(float(axes[axis])))
                residuals.append(
                    (float(predicted["trial_marker_means"][trial][marker][axis]) - float(axes[axis])) / scale
                )
    if not residuals:
        raise RuntimeError("No common trial/marker values were found in the two summaries")
    return residuals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--experiment", type=Path, required=True, help="measured summary JSON")
    parser.add_argument("--fit", nargs="+", choices=sorted(PARAMETERS), default=["young_modulus", "cable_scale"])
    parser.add_argument("--steps", type=int, default=8000)
    parser.add_argument("--max-evals", type=int, default=20)
    parser.add_argument("--output", type=Path, default=OUTPUT_DIR / "fit_result.json")
    args = parser.parse_args()

    try:
        from scipy.optimize import least_squares
    except ImportError as exc:
        raise SystemExit("This script needs scipy: python3 -m pip install scipy") from exc

    measured = json.loads(args.experiment.read_text(encoding="utf-8"))
    original = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    initial = copy.deepcopy(original)
    x0 = [float(_get(initial, PARAMETERS[name][0])) for name in args.fit]
    lower = [PARAMETERS[name][1] for name in args.fit]
    upper = [PARAMETERS[name][2] for name in args.fit]
    evaluation = {"count": 0}

    def evaluate(x):
        evaluation["count"] += 1
        config = copy.deepcopy(initial)
        config["auto_protocol"] = True
        config["output_name"] = "fit_candidate"
        for name, value in zip(args.fit, x):
            _set(config, PARAMETERS[name][0], value)
        CONFIG_PATH.write_text(json.dumps(config, indent=2), encoding="utf-8")
        result = subprocess.run(
            [str(RUN_SOFA), "-g", "batch", "-n", str(args.steps), str(SCENE)],
            cwd=SOFA_ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            check=False,
        )
        if result.returncode != 0:
            raise RuntimeError(result.stdout)
        summary = OUTPUT_DIR / "fit_candidate_summary.json"
        if not summary.is_file():
            raise RuntimeError("SOFA run did not complete the automatic protocol")
        predicted = json.loads(summary.read_text(encoding="utf-8"))
        residual = _residual(predicted, measured)
        print(f"evaluation {evaluation['count']}: objective={sum(v*v for v in residual):.6g}")
        return residual

    try:
        result = least_squares(evaluate, x0, bounds=(lower, upper), max_nfev=args.max_evals, x_scale="jac")
    finally:
        CONFIG_PATH.write_text(json.dumps(original, indent=2), encoding="utf-8")

    fitted = {name: float(value) for name, value in zip(args.fit, result.x)}
    output = {
        "fitted_parameters": fitted,
        "cost": float(result.cost),
        "optimality": float(result.optimality),
        "evaluations": evaluation["count"],
        "fit_parameters": args.fit,
        "note": "Settled configurations do not identify mass or damping independently; use transient timing for those parameters.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
