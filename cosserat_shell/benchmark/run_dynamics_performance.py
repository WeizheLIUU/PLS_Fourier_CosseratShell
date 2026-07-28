"""Run the SOFA dynamics performance benchmark.

Usage:
    python3 run_dynamics_performance.py
    python3 run_dynamics_performance.py --case plate
    python3 run_dynamics_performance.py --reuse-results

Each case is launched through build/bin/runSofa.  The scenes write JSON
checkpoints and final metrics to benchmark_outputs/dynamics_performance.
"""

import argparse
import json
import subprocess
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[3]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"
OUTPUT_DIR = HERE / "benchmark_outputs" / "dynamics_performance"
DEFAULT_STEPS = 1200
CASES = {
    "plate": HERE / "Example_dynamics_performance_plate.py",
    "cylinder": HERE / "Example_dynamics_performance_cylinder.py",
    "complex_wing": HERE / "Example_dynamics_performance_complex_wing.py",
}


def run_case(name, scene, steps):
    output_path = OUTPUT_DIR / f"{name}.json"
    log_path = OUTPUT_DIR / f"{name}.log"
    output_path.unlink(missing_ok=True)
    result = subprocess.run(
        [str(RUN_SOFA), "-g", "batch", "-n", str(steps), str(scene)],
        cwd=SOFA_ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        errors="replace",
        check=False,
    )
    log_path.write_text(result.stdout, encoding="utf-8")
    if result.returncode != 0:
        raise RuntimeError(
            f"{name} failed with exit code {result.returncode}; see {log_path}"
        )
    if not output_path.is_file():
        raise RuntimeError(
            f"{name} did not write {output_path}; run the scene for {steps} steps"
        )
    data = json.loads(output_path.read_text(encoding="utf-8"))
    output_path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=["all", *CASES], default="all")
    parser.add_argument("--steps", type=int, default=DEFAULT_STEPS)
    parser.add_argument("--reuse-results", action="store_true")
    args = parser.parse_args()

    if not RUN_SOFA.is_file():
        raise FileNotFoundError(f"runSofa not found: {RUN_SOFA}")
    if args.steps <= 0:
        raise ValueError("--steps must be positive")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    selected = list(CASES) if args.case == "all" else [args.case]
    results = {}
    for name in selected:
        scene = CASES[name]
        if args.reuse_results:
            path = OUTPUT_DIR / f"{name}.json"
            if not path.is_file():
                raise FileNotFoundError(f"missing saved result: {path}")
            results[name] = json.loads(path.read_text(encoding="utf-8"))
        else:
            results[name] = run_case(name, scene, args.steps)
        result = results[name]
        print(
            f"{name:14s} "
            f"steps={result['completed_steps']:4d} "
            f"average={result['step_wall_ms']['mean']:.3f} ms/step"
        )

    summary = {
        "cases": results,
        "steps_requested": args.steps,
        "measurement": (
            "SOFA animation wall time between AnimateBegin and AnimateEnd; "
            "viewer rendering is excluded in batch mode"
        ),
    }
    summary_path = OUTPUT_DIR / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"summary: {summary_path}")


if __name__ == "__main__":
    main()
