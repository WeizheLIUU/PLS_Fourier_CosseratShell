"""Run selected force-driven side-cable experiments in isolated SOFA processes."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

from case_definitions import CASES


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[4]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=2000)
    parser.add_argument(
        "--cases",
        nargs="+",
        choices=tuple(CASES),
        default=tuple(name for name in CASES if not name.endswith("step_release")),
    )
    args = parser.parse_args()

    for name in args.cases:
        scene = HERE / f"{name}.py"
        print(f"\n=== {name}: {CASES[name]['title']} ===")
        result = subprocess.run(
            [str(RUN_SOFA), "-g", "batch", "-n", str(args.steps), str(scene)],
            cwd=SOFA_ROOT,
            check=False,
        )
        if result.returncode:
            raise SystemExit(result.returncode)


if __name__ == "__main__":
    main()
