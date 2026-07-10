#!/usr/bin/env python3
"""Batch physical sanity checks for Example_plate_sphere_with_collision2.py.

The goal is to catch non-physical model/topology errors that can still run
without crashing, such as independent rod bases tearing apart under contact.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path


SCENE = "external/Cosserat/tutorials/Cosserat_shell/example/Example_plate_sphere_with_collision2.py"
RUNSOFA = "build/bin/runSofa-26.06.99"
DIAG_RE = re.compile(r"([A-Za-z][A-Za-z0-9_]*)=\(([^)]*)\)|([A-Za-z][A-Za-z0-9_]*)=([^\s]+)")


@dataclass(frozen=True)
class Case:
    name: str
    steps: int
    env: dict[str, str]
    checks: dict[str, tuple[str, float]]


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in (here.parent, *here.parents):
        if (parent / RUNSOFA).exists() and (parent / SCENE).exists():
            return parent
    raise RuntimeError("Cannot find sofa2 repo root with built runSofa.")


def parse_diag(line: str) -> dict[str, object]:
    values: dict[str, object] = {}
    for tuple_key, tuple_value, scalar_key, scalar_value in DIAG_RE.findall(line):
        if tuple_key:
            values[tuple_key] = tuple(float(v) for v in tuple_value.split(","))
        else:
            key = scalar_key
            try:
                values[key] = float(scalar_value)
            except ValueError:
                values[key] = scalar_value
    return values


def run_case(root: Path, case: Case) -> dict[str, object]:
    env = os.environ.copy()
    env.update(
        {
            "COS_SHELL_MODEL_DIAGNOSTICS": "1",
            "COS_SHELL_MODEL_DIAGNOSTICS_EVERY": str(max(1, case.steps // 4)),
        }
    )
    env.update(case.env)

    cmd = [
        str(root / RUNSOFA),
        SCENE,
        "-a",
        "-g",
        "batch",
        "-l",
        "SofaPython3",
        "-n",
        str(case.steps),
    ]
    completed = subprocess.run(
        cmd,
        cwd=root,
        env=env,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    lines = [line for line in completed.stdout.splitlines() if "[ShellDiagnostics]" in line]
    if completed.returncode != 0:
        sys.stdout.write(completed.stdout)
        raise RuntimeError(f"{case.name}: runSofa failed with code {completed.returncode}")
    if not lines:
        sys.stdout.write(completed.stdout)
        raise RuntimeError(f"{case.name}: no ShellDiagnostics output")
    return parse_diag(lines[-1])


def scalar(values: dict[str, object], key: str) -> float:
    value = values.get(key)
    if not isinstance(value, (float, int)) or not math.isfinite(float(value)):
        raise RuntimeError(f"Missing or non-finite scalar diagnostic: {key}")
    return float(value)


def assert_case(case: Case, values: dict[str, object]) -> list[str]:
    errors: list[str] = []
    for key, (op, threshold) in case.checks.items():
        value = scalar(values, key)
        ok = value <= threshold if op == "<=" else value >= threshold
        if not ok:
            errors.append(f"{key}={value:.6g} expected {op} {threshold:.6g}")
    return errors


def format_summary(values: dict[str, object]) -> str:
    keys = ["step", "maxSpeed", "maxStretch", "maxGapRatio", "collisionGap", "sphereGap", "gaussGap", "energy"]
    parts = []
    for key in keys:
        value = values.get(key)
        if isinstance(value, (float, int)):
            parts.append(f"{key}={float(value):.6g}")
    mid_cross = values.get("midCrossZ")
    if isinstance(mid_cross, tuple) and len(mid_cross) == 3:
        bend = mid_cross[1] - 0.5 * (mid_cross[0] + mid_cross[2])
        parts.append(f"midCrossBend={bend:.6g}")
    return " ".join(parts)


def default_cases() -> list[Case]:
    return [
        Case(
            name="zero_response",
            steps=40,
            env={
                "COS_SHELL_GRAVITY_ENABLED": "0",
                "COS_SHELL_COLLISION_ENABLED": "0",
            },
            checks={
                "maxSpeed": ("<=", 1.0e-12),
                "energy": ("<=", 1.0e-12),
                "maxStretch": ("<=", 1.000001),
                "maxGapRatio": ("<=", 1.000001),
                "collisionGap": ("<=", 1.0e-10),
            },
        ),
        Case(
            name="freefall_no_collision",
            steps=100,
            env={
                "COS_SHELL_COLLISION_ENABLED": "0",
            },
            checks={
                "maxSpeed": (">=", 1.0),
                "energy": ("<=", 1.0e-3),
                "maxStretch": ("<=", 1.001),
                "maxGapRatio": ("<=", 1.001),
                "collisionGap": ("<=", 1.0e-10),
            },
        ),
        Case(
            name="sphere_contact",
            steps=200,
            env={},
            checks={
                "energy": ("<=", 1.0),
                "maxStretch": ("<=", 1.02),
                "maxGapRatio": ("<=", 1.01),
                "collisionGap": ("<=", 1.0e-8),
                "sphereGap": (">=", -1.0e-2),
            },
        ),
    ]


def legacy_control() -> Case:
    return Case(
        name="legacy_independent_base_control",
        steps=175,
        env={
            "COS_SHELL_USE_COMMON_BASE": "0",
            "COS_SHELL_USE_FRAME0_AS_BASE": "1",
        },
        checks={
            "maxGapRatio": (">=", 10.0),
        },
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--legacy-control",
        action="store_true",
        help="Also run the old independent-base setup and expect it to show a large rod-gap error.",
    )
    args = parser.parse_args()

    root = repo_root()
    failures: list[str] = []
    cases = default_cases()
    if args.legacy_control:
        cases.append(legacy_control())

    for case in cases:
        values = run_case(root, case)
        errors = assert_case(case, values)
        status = "PASS" if not errors else "FAIL"
        print(f"[{status}] {case.name}: {format_summary(values)}")
        for error in errors:
            print(f"  - {error}")
        failures.extend(f"{case.name}: {error}" for error in errors)

    if failures:
        print("\nPhysical validation failed:")
        for failure in failures:
            print(f"  - {failure}")
        return 1

    print("\nPhysical validation passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
