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
import time
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[3]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"
OUTPUT_DIR = HERE / "benchmark_outputs" / "dynamics_performance"
DEFAULT_STEPS = 1200
CASES = {
    "plate": HERE / "Example_dynamics_performance_plate.py",
    "cylinder": HERE / "Example_dynamics_performance_cylinder.py",
    "semi_cylinder": HERE / "Example_dynamics_performance_semi_cylinder.py",
    "complex_wing": HERE / "Example_dynamics_performance_complex_wing.py",
}


def run_case(name, scene, steps):
    output_path = OUTPUT_DIR / f"{name}.json"
    log_path = OUTPUT_DIR / f"{name}.log"
    output_path.unlink(missing_ok=True)
    start = time.perf_counter()
    result = subprocess.run(
        [str(RUN_SOFA), "-g", "batch", "-n", str(steps), str(scene)],
        cwd=SOFA_ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        errors="replace",
        check=False,
    )
    process_wall = time.perf_counter() - start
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
    data["process_wall_time"] = process_wall
    data["process_real_time_factor"] = (
        data["completed_steps"] * data["dynamics"]["dt"] / process_wall
        if process_wall > 0.0
        else 0.0
    )
    output_path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return data


def _trajectory_displacement(data):
    trajectory = data.get("trajectory", {})
    positions = trajectory.get("tip_position", [])
    if not positions:
        return [], []
    reference = positions[0]
    displacement = []
    for point in positions:
        displacement.append(
            sum((float(point[index]) - float(reference[index])) ** 2 for index in range(3)) ** 0.5
        )
    return trajectory.get("simulation_time", []), displacement


def make_plot(results, output_path):
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed; JSON results were still written")
        return

    names = list(results)
    labels = [name.replace("_", " ") for name in names]
    median_ms = [results[name]["step_wall_ms"]["median"] for name in names]
    realtime = [results[name]["real_time_factor"] for name in names]
    convergence_sim = [
        results[name]["convergence_simulation_time"]
        if results[name]["convergence_simulation_time"] is not None
        else float("nan")
        for name in names
    ]
    convergence_wall = [
        results[name]["convergence_wall_time"]
        if results[name]["convergence_wall_time"] is not None
        else float("nan")
        for name in names
    ]

    figure, axes = plt.subplots(2, 2, figsize=(11.0, 7.0), constrained_layout=True)
    colors = ["#2878b5", "#d95f02", "#1b9e77", "#7570b3"]

    axes[0, 0].bar(labels, median_ms, color=colors)
    axes[0, 0].axhline(10.0, color="black", linestyle="--", linewidth=1.0,
                       label="1x real time at dt=0.01 s")
    axes[0, 0].set_ylabel("Median SOFA step time [ms]")
    axes[0, 0].set_title("(a) Dynamics cost")
    axes[0, 0].legend(frameon=False, fontsize=8)
    axes[0, 0].tick_params(axis="x", rotation=20)

    axes[0, 1].bar(labels, realtime, color=colors)
    axes[0, 1].axhline(1.0, color="black", linestyle="--", linewidth=1.0)
    axes[0, 1].set_ylabel("Simulation seconds / wall seconds")
    axes[0, 1].set_title("(b) Real-time factor")
    axes[0, 1].tick_params(axis="x", rotation=20)

    width = 0.36
    index = list(range(len(names)))
    axes[1, 0].bar(
        [value - width / 2 for value in index],
        convergence_sim,
        width=width,
        color="#2878b5",
        label="simulation time",
    )
    axes[1, 0].bar(
        [value + width / 2 for value in index],
        convergence_wall,
        width=width,
        color="#d95f02",
        label="wall time",
    )
    axes[1, 0].set_xticks(index, labels, rotation=20)
    axes[1, 0].set_ylabel("Time to settling [s]")
    axes[1, 0].set_title("(c) Gravity convergence")
    axes[1, 0].legend(frameon=False, fontsize=8)

    for index, name in enumerate(names):
        simulation_time, displacement = _trajectory_displacement(results[name])
        if simulation_time:
            axes[1, 1].plot(
                simulation_time,
                displacement,
                color=colors[index],
                linewidth=1.6,
                label=labels[index],
            )
    axes[1, 1].set_xlabel("Simulation time [s]")
    axes[1, 1].set_ylabel("Tip displacement from initial [m]")
    axes[1, 1].set_title("(d) Gravity response")
    axes[1, 1].legend(frameon=False, fontsize=8)
    axes[1, 1].grid(alpha=0.25)

    figure.savefig(output_path, dpi=240)
    figure.savefig(output_path.with_suffix(".pdf"))
    print(f"figure: {output_path}")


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
        convergence = result["convergence_simulation_time"]
        convergence_text = f"{convergence:.3f} s" if convergence is not None else "not reached"
        print(
            f"{name:14s} "
            f"steps={result['completed_steps']:4d} "
            f"median={result['step_wall_ms']['median']:.3f} ms "
            f"realtime={result['real_time_factor']:.3f} "
            f"convergence={convergence_text}"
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
    make_plot(results, OUTPUT_DIR / "dynamics_performance_summary.png")
    print(f"summary: {summary_path}")


if __name__ == "__main__":
    main()

