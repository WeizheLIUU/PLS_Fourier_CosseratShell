"""Run a restartable SOFA static-continuation scene without manual polling.

Example
-------
python3 run_sofa_static_continuation.py \
  Example_benchmark_slit_annular_plate_collision2_alpha080_10x80.py \
  benchmark_outputs/slit_annular_plate/slit_annular_plate_collision2_shear080_10x80_restart.json
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import argparse
import json
import subprocess
import sys
from pathlib import Path


RUNSOFA = Path("/home/weizliu/sofa2/build/bin/runSofa")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scene", type=Path)
    parser.add_argument("restart", type=Path)
    parser.add_argument("--max-batches", type=int, default=400)
    parser.add_argument("--steps-per-batch", type=int, default=1)
    args = parser.parse_args()
    args.scene = args.scene.resolve()
    args.restart = args.restart.resolve()

    if not RUNSOFA.is_file():
        raise FileNotFoundError(f"runSofa not found: {RUNSOFA}")

    for batch in range(1, args.max_batches + 1):
        result = subprocess.run(
            [str(RUNSOFA), "-g", "batch", "-n", str(args.steps_per_batch), str(args.scene)],
            cwd=args.scene.parent,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.STDOUT,
            check=False,
        )
        if result.returncode:
            raise RuntimeError(f"runSofa failed in batch {batch}: exit code {result.returncode}")
        if not args.restart.exists():
            raise RuntimeError(f"restart file was not written: {args.restart}")
        state = json.loads(args.restart.read_text(encoding="utf-8"))
        print(
            "batch=%d accepted=%d attempts=%d complete=%s"
            % (
                batch,
                len(state.get("rows", [])),
                state.get("attempts_at_stage", 0),
                state.get("complete", False),
            ),
            flush=True,
        )
        if state.get("complete", False):
            return
    raise RuntimeError(f"continuation did not finish in {args.max_batches} batches")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise
