"""Run and compare dynamic and static plate-gravity equilibria.

Usage::

    python3 compare_plate_gravity_dynamic_static.py

The two SOFA runs use identical shell mechanics.  They are launched
separately because SOFA's dynamic and static animation loops must not coexist
in one root node.
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import argparse
import json
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[3]
RUN_SOFA = SOFA_ROOT / "build/bin/runSofa"
OUTPUT_DIR = HERE / "benchmark_outputs/plate_gravity_dynamic_static"


def run_scene(scene, steps):
    result = subprocess.run(
        [str(RUN_SOFA), "-g", "batch", "-n", str(steps), str(scene)],
        cwd=SOFA_ROOT,
        check=False,
    )
    if result.returncode:
        raise RuntimeError(f"runSofa failed for {scene.name}: exit code {result.returncode}")


def make_plot(dynamic, static, path):
    try:
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("matplotlib is not installed; JSON comparison was still written")
        return
    d = np.asarray(dynamic["tip_position"], dtype=float)
    s = np.asarray(static["tip_position"], dtype=float)
    error = d - s
    labels = ("x", "y", "z")
    figure, axes = plt.subplots(1, 2, figsize=(9, 3.8), constrained_layout=True)
    axes[0].bar(labels, [d[0], d[1], d[2]], color="#1f77b4", label="dynamic")
    axes[0].bar(labels, [s[0], s[1], s[2]], width=0.45, color="#e67e22", alpha=0.78, label="static")
    axes[0].set_ylabel("tip position")
    axes[0].set_title("Equilibrium tip position")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False)
    axes[1].bar(labels, error, color="#444444")
    axes[1].set_ylabel("dynamic - static")
    axes[1].set_title("Absolute endpoint error")
    axes[1].grid(axis="y", alpha=0.25)
    figure.savefig(path, dpi=220)
    print(f"plot: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dynamic-steps", type=int, default=2500)
    parser.add_argument("--static-steps", type=int, default=600)
    parser.add_argument(
        "--reuse-results", action="store_true",
        help="reuse existing dynamic.json and static.json without rerunning SOFA",
    )
    args = parser.parse_args()
    if not RUN_SOFA.is_file():
        raise FileNotFoundError(f"runSofa not found: {RUN_SOFA}")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    dynamic_scene = HERE / "Example_plate_gravity_dynamic_comparison.py"
    static_scene = HERE / "Example_plate_gravity_static_comparison.py"
    dynamic_json = OUTPUT_DIR / "dynamic.json"
    static_json = OUTPUT_DIR / "static.json"
    if not args.reuse_results:
        for output in (dynamic_json, static_json):
            output.unlink(missing_ok=True)
        run_scene(dynamic_scene, args.dynamic_steps)
        run_scene(static_scene, args.static_steps)
    dynamic = json.loads(dynamic_json.read_text(encoding="utf-8"))
    static = json.loads(static_json.read_text(encoding="utf-8"))
    import math
    d = dynamic["tip_position"]
    s = static["tip_position"]
    difference = [float(d[i] - s[i]) for i in range(3)]
    absolute = math.sqrt(sum(value * value for value in difference))
    reference = math.sqrt(sum(value * value for value in s))
    relative = absolute / max(reference, 1.0e-15)
    comparison = {
        "dynamic": dynamic,
        "static": static,
        "comparison_is_between_converged_states": bool(
            dynamic.get("converged", False)
            and static.get("converged", False)
        ),
        "tip_error": {
            "vector_dynamic_minus_static": difference,
            "absolute_norm": absolute,
            "relative_to_static_norm": relative,
        },
    }
    comparison_path = OUTPUT_DIR / "comparison.json"
    comparison_path.write_text(json.dumps(comparison, indent=2), encoding="utf-8")
    make_plot(dynamic, static, OUTPUT_DIR / "comparison.png")
    print(f"dynamic tip: {d}")
    print(f"static tip:  {s}")
    print(f"absolute endpoint error: {absolute:.9e}")
    print(f"relative endpoint error: {relative:.9e}")
    if not static.get("converged", False):
        print(
            "WARNING: the static branch did not converge; the endpoint difference "
            "is diagnostic, not a valid equilibrium error."
        )
    print(f"comparison: {comparison_path}")


if __name__ == "__main__":
    main()
