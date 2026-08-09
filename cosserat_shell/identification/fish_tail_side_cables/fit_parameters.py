"""Fit side-cable fish-tail parameters from stable marker configurations.

The physical experiment supplies hanging masses for each of the four cables.
This program launches an isolated SOFA batch scene per trial, compares the
settled marker displacement to the measured one, and performs bounded least
squares. It intentionally fits only parameters observable from the chosen
load cases; use the step-release case separately for damping identification.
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

from case_definitions import CABLE_NAMES
from marker_layout import REFERENCE_MARKERS, SHELL_MARKERS


HERE = Path(__file__).resolve().parent
ACTIVE_CONFIG_PATH = HERE / "active_config.json"
OUTPUT_DIR = HERE / "outputs"
SOFA_ROOT = HERE.parents[4]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"
SCENE = HERE / "side_cable_identification_scene.py"
REFERENCE_NAMES = tuple(REFERENCE_MARKERS)
MARKER_NAMES = tuple(SHELL_MARKERS)

PARAMETERS = {
    "young_modulus": ("material.young_modulus", 1.0e6, 1.0e8),
    "force_scale": ("cable.force_scale", 0.5, 1.5),
    "shear_correction": ("material.shear_correction", 0.1, 1.2),
    "drilling_correction": ("material.drilling_correction", 0.1, 1.5),
}

DEFAULT_CONFIG = {
    "material": {
        "young_modulus": 26.0e6,
        "poisson_ratio": 0.48,
        "shear_correction": 5.0 / 6.0,
        "drilling_correction": 0.7,
    },
    "mass": {"density": 1220.0},
    "damping": {"rayleigh_mass": 0.1, "rayleigh_stiffness": 0.1},
    "cable": {"force_scale": 1.0, "preload_N": 0.0, "masses_kg": {}},
}


def _deep_update(target, source):
    for key, value in source.items():
        if isinstance(value, dict) and isinstance(target.get(key), dict):
            _deep_update(target[key], value)
        else:
            target[key] = value
    return target


def _get(data, path):
    for key in path.split("."):
        data = data[key]
    return data


def _set(data, path, value):
    keys = path.split(".")
    for key in keys[:-1]:
        data = data.setdefault(key, {})
    data[keys[-1]] = float(value)


def _point(row, marker):
    return np.array([float(row[f"{marker}_{axis}_m"]) for axis in "xyz"], dtype=float)


def _rigid_registration(measured, model):
    measured_center = measured.mean(axis=0)
    model_center = model.mean(axis=0)
    u, _singular, vt = np.linalg.svd((measured - measured_center).T @ (model - model_center))
    rotation = vt.T @ u.T
    if np.linalg.det(rotation) < 0.0:
        vt[-1, :] *= -1.0
        rotation = vt.T @ u.T
    return rotation, model_center - rotation @ measured_center


def _read_mass(row, cable):
    value = row.get(f"{cable}_mass_kg", "")
    return float(value) if value not in ("", None) else 0.0


def _load_experiment(path, settled_samples):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["trial_id"]].append(row)
    if "01_gravity_baseline" not in grouped:
        raise ValueError("CSV must contain trial_id '01_gravity_baseline'")

    model_reference = np.array(list(REFERENCE_MARKERS.values()), dtype=float)
    trials = {}
    for trial_name, values in grouped.items():
        settled = values[-max(1, settled_samples):]
        measured_reference = np.array([
            np.mean([_point(row, name) for row in settled], axis=0)
            for name in REFERENCE_NAMES
        ])
        rotation, translation = _rigid_registration(measured_reference, model_reference)
        trials[trial_name] = {
            "masses_kg": {name: _read_mass(settled[-1], name) for name in CABLE_NAMES},
            "markers": {
                name: rotation @ np.mean([_point(row, name) for row in settled], axis=0) + translation
                for name in MARKER_NAMES
            },
        }
    return trials


def _run_trial(config, trial_name, trial, steps):
    candidate = copy.deepcopy(config)
    candidate["name"] = f"fit_{trial_name}"
    candidate["output_name"] = f"fit_{trial_name}"
    candidate.setdefault("cable", {})["masses_kg"] = trial["masses_kg"]
    candidate["cable"]["release_step"] = None
    ACTIVE_CONFIG_PATH.write_text(json.dumps(candidate, indent=2), encoding="utf-8")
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
        raise RuntimeError(f"SOFA did not create {summary_path}")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    return {
        name: np.array([coordinates[axis] for axis in "xyz"], dtype=float)
        for name, coordinates in summary["settled_marker_means_m"].items()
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
        print("WARNING: include an independent off-axis or torsion trial before fitting shear/drilling parameters.")

    original_file = ACTIVE_CONFIG_PATH.read_text(encoding="utf-8") if ACTIVE_CONFIG_PATH.is_file() else None
    base_config = _deep_update(copy.deepcopy(DEFAULT_CONFIG), json.loads(original_file) if original_file else {})
    measured = _load_experiment(args.experiment, args.settled_samples)
    x0 = np.array([float(_get(base_config, PARAMETERS[name][0])) for name in args.fit])
    lower = np.array([PARAMETERS[name][1] for name in args.fit])
    upper = np.array([PARAMETERS[name][2] for name in args.fit])
    sigma_m = max(1.0e-6, args.marker_noise_mm * 1.0e-3)
    evaluations = 0

    def residual(values):
        nonlocal evaluations
        evaluations += 1
        candidate = copy.deepcopy(base_config)
        for name, value in zip(args.fit, values):
            _set(candidate, PARAMETERS[name][0], value)
        simulated = {
            name: _run_trial(candidate, name, trial, args.steps)
            for name, trial in measured.items()
        }
        residual_values = []
        measured_baseline = measured["01_gravity_baseline"]["markers"]
        simulated_baseline = simulated["01_gravity_baseline"]
        for name, trial in measured.items():
            if name == "01_gravity_baseline" or name.endswith("step_release"):
                continue
            for marker in MARKER_NAMES:
                measured_delta = trial["markers"][marker] - measured_baseline[marker]
                simulated_delta = simulated[name][marker] - simulated_baseline[marker]
                residual_values.extend(((simulated_delta - measured_delta) / sigma_m).tolist())
        if not residual_values:
            raise RuntimeError("Need at least one non-baseline, non-release identification trial")
        objective = float(np.dot(residual_values, residual_values))
        print(f"evaluation {evaluations}: objective={objective:.6g}, parameters={values}")
        return np.asarray(residual_values)

    try:
        result = least_squares(residual, x0, bounds=(lower, upper), max_nfev=args.max_evals, x_scale="jac")
    finally:
        if original_file is None:
            ACTIVE_CONFIG_PATH.unlink(missing_ok=True)
        else:
            ACTIVE_CONFIG_PATH.write_text(original_file, encoding="utf-8")

    report = {
        "fitted_parameters": {name: float(value) for name, value in zip(args.fit, result.x)},
        "cost": float(result.cost),
        "optimality": float(result.optimality),
        "evaluations": evaluations,
        "experiment": str(args.experiment),
        "marker_noise_mm": args.marker_noise_mm,
        "notes": [
            "Baseline-subtracted marker displacement is fitted after rigid registration with R0--R2.",
            "Density is measured from specimen mass and volume, not fitted from settled configurations.",
            "Rayleigh damping needs the full step-release trajectory and is not fitted by this settled-shape objective.",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
