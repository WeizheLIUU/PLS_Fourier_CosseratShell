"""Fit equilibrium-sensitive fish-tail parameters from marker measurements.

The experimental CSV may contain a time series for every trial.  The last
``--settled-samples`` rows of each trial are averaged after rigid registration
with the three R markers.  Model residuals use baseline-subtracted marker
displacements, so camera-frame translation does not become a material
parameter.  Each objective evaluation launches an independent SOFA process for
every load case.
"""

from __future__ import annotations

import argparse
import copy
import csv
import json
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[4]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"
SCENE = HERE / "Example_fish_tail_identification.py"
CONFIG_PATH = HERE / "active_config.json"
OUTPUT_DIR = HERE / "outputs"

REFERENCE_NAMES = ("R0_root_lower", "R1_root_upper", "R2_root_normal")
MARKER_NAMES = (
    "M0_lower_mid", "M1_lower_tip", "M2_lower_inner_tip",
    "M3_center_quarter", "M4_center_mid", "M5_center_tip",
    "M6_upper_inner_tip", "M7_upper_mid", "M8_upper_tip",
)

PARAMETERS = {
    "young_modulus": ("material.young_modulus", 1.0e6, 1.0e8),
    "force_scale": ("cable.force_scale", 0.5, 1.5),
    "shear_correction": ("material.shear_correction", 0.1, 1.2),
    "drilling_correction": ("material.drilling_correction", 0.1, 1.5),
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


def _point(row, name):
    return np.array([float(row[f"{name}_{axis}_m"]) for axis in "xyz"], dtype=float)


def _rigid_registration(measured_reference, model_reference):
    measured_center = measured_reference.mean(axis=0)
    model_center = model_reference.mean(axis=0)
    source = measured_reference - measured_center
    target = model_reference - model_center
    u, _singular, vt = np.linalg.svd(source.T @ target)
    rotation = vt.T @ u.T
    if np.linalg.det(rotation) < 0.0:
        vt[-1, :] *= -1.0
        rotation = vt.T @ u.T
    translation = model_center - rotation @ measured_center
    return rotation, translation


def _load_experiment(path, settled_samples):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["trial_id"]].append(row)
    if "baseline" not in grouped:
        raise ValueError("experimental CSV must contain a 'baseline' trial")

    model_reference = np.array([
        [-0.020, -0.055, 0.000],
        [-0.020, 0.055, 0.000],
        [-0.020, 0.000, 0.030],
    ])
    trials = {}
    for name, trial_rows in grouped.items():
        selected = trial_rows[-max(1, settled_samples):]
        reference = np.array([
            np.mean([_point(row, marker) for row in selected], axis=0)
            for marker in REFERENCE_NAMES
        ])
        rotation, translation = _rigid_registration(reference, model_reference)
        markers = {}
        for marker in MARKER_NAMES:
            measured = np.mean([_point(row, marker) for row in selected], axis=0)
            markers[marker] = rotation @ measured + translation
        trials[name] = {
            "left_mass_kg": float(selected[-1]["left_mass_kg"]),
            "right_mass_kg": float(selected[-1]["right_mass_kg"]),
            "markers": markers,
        }
    return trials


def _run_trial(config, trial_name, trial, steps):
    candidate = copy.deepcopy(config)
    candidate["output_name"] = f"fit_{trial_name}"
    candidate.setdefault("cable", {})["left_mass_kg"] = trial["left_mass_kg"]
    candidate["cable"]["right_mass_kg"] = trial["right_mass_kg"]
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
    summary_path = OUTPUT_DIR / f"fit_{trial_name}_summary.json"
    if not summary_path.is_file():
        raise RuntimeError(f"SOFA did not write {summary_path}")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    return {
        marker: np.array([values[axis] for axis in "xyz"], dtype=float)
        for marker, values in summary["settled_marker_means_m"].items()
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--experiment", type=Path, required=True)
    parser.add_argument("--fit", nargs="+", choices=sorted(PARAMETERS), default=["young_modulus", "force_scale"])
    parser.add_argument("--steps", type=int, default=2000)
    parser.add_argument("--settled-samples", type=int, default=100)
    parser.add_argument("--marker-noise-mm", type=float, default=0.5)
    parser.add_argument("--max-evals", type=int, default=12)
    parser.add_argument("--output", type=Path, default=OUTPUT_DIR / "fit_result.json")
    args = parser.parse_args()

    try:
        from scipy.optimize import least_squares
    except ImportError as exc:
        raise SystemExit("scipy is required: python3 -m pip install scipy") from exc

    if any(name in args.fit for name in ("shear_correction", "drilling_correction")):
        print("WARNING: planar cable bending weakly identifies shear/drilling terms; include an off-axis validation load.")

    measured = _load_experiment(args.experiment, args.settled_samples)
    original = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    initial = copy.deepcopy(original)
    x0 = np.array([float(_get(initial, PARAMETERS[name][0])) for name in args.fit])
    lower = np.array([PARAMETERS[name][1] for name in args.fit])
    upper = np.array([PARAMETERS[name][2] for name in args.fit])
    sigma = max(1.0e-6, 1.0e-3 * args.marker_noise_mm)
    evaluations = 0

    def evaluate(values):
        nonlocal evaluations
        evaluations += 1
        config = copy.deepcopy(initial)
        for name, value in zip(args.fit, values):
            _set(config, PARAMETERS[name][0], value)
        simulated = {
            trial_name: _run_trial(config, trial_name, trial, args.steps)
            for trial_name, trial in measured.items()
        }
        measured_baseline = measured["baseline"]["markers"]
        simulated_baseline = simulated["baseline"]
        residual = []
        for trial_name, trial in measured.items():
            if trial_name == "baseline":
                continue
            for marker in MARKER_NAMES:
                measured_delta = trial["markers"][marker] - measured_baseline[marker]
                simulated_delta = simulated[trial_name][marker] - simulated_baseline[marker]
                residual.extend(((simulated_delta - measured_delta) / sigma).tolist())
        if not residual:
            raise RuntimeError("at least one non-baseline trial is required")
        objective = float(np.dot(residual, residual))
        print(f"evaluation {evaluations}: objective={objective:.6g}, values={values}")
        return np.asarray(residual)

    try:
        result = least_squares(
            evaluate, x0, bounds=(lower, upper), max_nfev=args.max_evals, x_scale="jac"
        )
    finally:
        CONFIG_PATH.write_text(json.dumps(original, indent=2), encoding="utf-8")

    output = {
        "fitted_parameters": {name: float(value) for name, value in zip(args.fit, result.x)},
        "cost": float(result.cost),
        "optimality": float(result.optimality),
        "evaluations": evaluations,
        "experiment": str(args.experiment),
        "marker_noise_mm": args.marker_noise_mm,
        "limitations": [
            "Density is measured from specimen mass and volume rather than fitted from settled shapes.",
            "Rayleigh damping requires transient data and is not fitted by this equilibrium objective.",
            "Poisson ratio and transverse/drilling corrections require an independent transverse or torsional test.",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
