"""Run and plot the no-contact clamp-axis symmetry/convergence verification."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import csv
import json
import math
import re
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
SOFA_ROOT = HERE.parents[3]
RUN_SOFA = SOFA_ROOT / "build" / "bin" / "runSofa"
SCENE = HERE / "Example_collision2_clamp_axis_convergence.py"
OUTPUT = HERE / "benchmark_outputs" / "clamp_axis_symmetry_E1e9_rayleigh10"

MESHES = ((2, 2), (2, 6), (6, 2), (6, 5), (11, 10), (20, 20))
REFERENCE_MESH = MESHES[-1]
TOTAL_TIME = 5.0
MAX_ACCEPTABLE_ABS_Z = 10.0


def _run_case(boundary, rods, sections, dt):
    steps = round(TOTAL_TIME / dt)
    argv = f"--boundary={boundary} --rods={rods} --sections={sections} --steps={steps} --dt={dt}"
    completed = subprocess.run(
        [str(RUN_SOFA), "-g", "batch", "-n", str(steps), str(SCENE), "--argv", argv],
        cwd=SOFA_ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        timeout=180,
    )
    match = re.search(r"\[ClampAxisResult\] (\{.*\})", completed.stdout)
    if completed.returncode != 0 or match is None:
        raise RuntimeError(
            f"case {boundary}, {rods}x{sections}, dt={dt} failed\n{completed.stdout[-4000:]}"
        )
    return json.loads(match.group(1))


def _case_path(boundary, rods, sections, dt):
    dt_label = f"{dt:.5f}".replace(".", "p")
    return OUTPUT / "raw" / f"{boundary}_{rods}x{sections}_dt{dt_label}.json"


def _failure_path(boundary, rods, sections, dt):
    return _case_path(boundary, rods, sections, dt).with_suffix(".failure.json")


def _load_or_run_case(boundary, rods, sections, dt):
    path = _case_path(boundary, rods, sections, dt)
    if path.exists():
        with path.open() as stream:
            return {"status": "completed", "result": json.load(stream)}
    failure_path = _failure_path(boundary, rods, sections, dt)
    if failure_path.exists():
        with failure_path.open() as stream:
            return {"status": "failed", "failure": json.load(stream)}
    try:
        result = _run_case(boundary, rods, sections, dt)
    except RuntimeError as error:
        failure = {"message": str(error), "boundary": boundary, "rods": rods, "sections": sections, "dt": dt}
        failure_path.parent.mkdir(parents=True, exist_ok=True)
        with failure_path.open("w") as stream:
            json.dump(failure, stream, indent=2)
        return {"status": "failed", "failure": failure}
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as stream:
        json.dump(result, stream, indent=2)
    return {"status": "completed", "result": result}


def _transpose_error(left, bottom):
    a = np.asarray(left["z"], dtype=float)
    b = np.asarray(bottom["z"], dtype=float)
    # Both fields use (X^2, X^1) storage, but a 90-degree material rotation
    # maps L(X^1, X^2) to B(X^1, X^2)=L(X^2, X^1).  Resampling permits a
    # meaningful comparison for anisotropic rod/section resolutions.
    sample_count = max(33, 2 * max(a.shape + b.shape) + 1)
    coordinates = np.linspace(0.0, 1.0, sample_count)
    bottom_resampled = np.array(
        [[_bilinear(b, y, x) for x in coordinates] for y in coordinates]
    )
    left_rotated = np.array(
        [[_bilinear(a, x, y) for x in coordinates] for y in coordinates]
    )
    difference = bottom_resampled - left_rotated
    scale = max(np.max(np.abs(a)), 1.0e-16)
    return {
        "max_abs": float(np.max(np.abs(difference))),
        "rms": float(np.sqrt(np.mean(difference * difference))),
        "relative_max": float(np.max(np.abs(difference)) / scale),
        "relative_rms": float(np.sqrt(np.mean(difference * difference)) / scale),
    }


def _is_diverged(result):
    field = np.asarray(result["z"], dtype=float)
    return not np.all(np.isfinite(field)) or np.max(np.abs(field)) > MAX_ACCEPTABLE_ABS_Z


def _bilinear(field, y, x):
    rows, columns = field.shape
    sy = y * (rows - 1)
    sx = x * (columns - 1)
    y0, x0 = int(math.floor(sy)), int(math.floor(sx))
    y1, x1 = min(y0 + 1, rows - 1), min(x0 + 1, columns - 1)
    ty, tx = sy - y0, sx - x0
    return (
        (1.0 - ty) * ((1.0 - tx) * field[y0, x0] + tx * field[y0, x1])
        + ty * ((1.0 - tx) * field[y1, x0] + tx * field[y1, x1])
    )


def _mesh_error(coarse, reference):
    field = np.asarray(coarse["z"], dtype=float)
    fine = np.asarray(reference["z"], dtype=float)
    sampled = np.array(
        [
            [_bilinear(fine, row / (field.shape[0] - 1), col / (field.shape[1] - 1))
             for col in range(field.shape[1])]
            for row in range(field.shape[0])
        ]
    )
    error = field - sampled
    scale = max(np.max(np.abs(fine)), 1.0e-16)
    return float(np.sqrt(np.mean(error * error)) / scale)


def _write_csv(rows):
    path = OUTPUT / "clamp_axis_symmetry_results.csv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _plot(results):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 9, "axes.titlesize": 9})
    figure = plt.figure(figsize=(7.16, 5.1), constrained_layout=True)
    grid = figure.add_gridspec(2, 2, height_ratios=(1.0, 1.05))

    axis = figure.add_subplot(grid[0, 0])
    colors = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#6A3D9A", "#7F7F7F")
    completed = [item for item in results if item["bottom"] is not None]
    for color, item in zip(colors, completed):
        z_left = np.mean(np.asarray(item["left"]["z"]), axis=0)
        z_bottom = np.mean(np.asarray(item["bottom"]["z"]), axis=1)
        label = f"{item['rods']} rods, {item['sections']} sections"
        axis.plot(np.linspace(0.0, 1.0, len(z_left)), -z_left * 1.0e3, color=color, linewidth=1.4, label=label)
        axis.plot(np.linspace(0.0, 1.0, len(z_bottom)), -z_bottom * 1.0e3, color=color, linestyle="--", linewidth=1.0)
    axis.set_title("(a) Clamp-axis response")
    axis.set_xlabel("normalized free direction")
    axis.set_ylabel("downward displacement [mm]")
    axis.legend(loc="upper left", frameon=False, fontsize=7)
    axis.text(0.98, 0.04, "solid: left clamp\ndashed: lower clamp", transform=axis.transAxes,
              ha="right", va="bottom", fontsize=7)

    axis = figure.add_subplot(grid[0, 1])
    h = np.array([item["h"] for item in results])
    completed_h = np.array([item["h"] for item in completed])
    axis.loglog(completed_h, [item["symmetry"]["relative_max"] for item in completed], "o-", color="#0072B2", label="symmetry: max.")
    axis.loglog(completed_h, [item["symmetry"]["relative_rms"] for item in completed], "s--", color="#D55E00", label="symmetry: RMS")
    axis.set_title("(b) Axis-symmetry residual")
    axis.set_xlabel("max($L/N_s$, $W/(N_r-1)$) [m]")
    axis.set_ylabel("relative displacement error")
    axis.legend(frameon=False, fontsize=7)

    axis = figure.add_subplot(grid[1, 0])
    finest = results[-1]
    left = np.asarray(finest["left"]["z"], dtype=float)
    xx, yy = np.meshgrid(np.linspace(0.0, 1.0, left.shape[1]), np.linspace(0.0, 1.0, left.shape[0]))
    contour = axis.contourf(xx, yy, -left * 1.0e3, levels=16, cmap="viridis")
    figure.colorbar(contour, ax=axis, label="downward displacement [mm]")
    axis.set_title("(c) 20 rods, 20 sections: left clamp")
    axis.set_xlabel("$X^1/L$")
    axis.set_ylabel("$X^2/W$")

    axis = figure.add_subplot(grid[1, 1])
    axis.plot(h, [-item["left"]["centerZ"] * 1.0e3 for item in results], "o-", color="#009E73", label="left clamp")
    axis.plot(
        h,
        [np.nan if item["bottom"] is None else -item["bottom"]["centerZ"] * 1.0e3 for item in results],
        "s--",
        color="#CC79A7",
        label="lower clamp",
    )
    axis.set_xscale("log")
    axis.set_xlabel("max($L/N_s$, $W/(N_r-1)$) [m]")
    axis.set_ylabel("center displacement [mm]")
    axis.set_title("(d) Clamp-axis comparison")
    axis.legend(frameon=False, fontsize=7)
    axis.text(
        0.98,
        0.04,
        "20 rods, 20 sections\nlower clamp: diverged",
        transform=axis.transAxes,
        ha="right",
        va="bottom",
        fontsize=7,
        color="#A00000",
    )

    for suffix in ("png", "pdf"):
        figure.savefig(OUTPUT / f"clamp_axis_symmetry_convergence.{suffix}", dpi=600, bbox_inches="tight")
    plt.close(figure)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    results = []
    for rods, sections in MESHES:
        left_outcome = _load_or_run_case("left", rods, sections, 0.01)
        bottom_outcome = _load_or_run_case("bottom", rods, sections, 0.01)
        if left_outcome["status"] != "completed":
            raise RuntimeError(f"left-clamp reference case failed: {left_outcome['failure']['message']}")
        left = left_outcome["result"]
        bottom = bottom_outcome.get("result")
        failure = bottom_outcome.get("failure")
        if bottom is not None and _is_diverged(bottom):
            failure = {
                "message": (
                    f"diverged: max |z|={np.max(np.abs(np.asarray(bottom['z'], dtype=float))):.6g} m "
                    f"exceeds {MAX_ACCEPTABLE_ABS_Z:g} m"
                )
            }
            bottom = None
        results.append(
            {
                "rods": rods,
                "sections": sections,
                "h": max(0.5 / sections, 0.5 / (rods - 1)),
                "left": left,
                "bottom": bottom,
                "symmetry": None if bottom is None else _transpose_error(left, bottom),
                "failure": failure,
            }
        )

    reference = results[-1]["left"]
    for item in results:
        item["mesh_error"] = 0.0 if item is results[-1] else _mesh_error(item["left"], reference)

    rows = []
    for item in results:
        rows.append({
            "study": "spatial",
            "rods": item["rods"],
            "sections": item["sections"],
            "dt": 0.01,
            "left_center_z_m": item["left"]["centerZ"],
            "bottom_center_z_m": "" if item["bottom"] is None else item["bottom"]["centerZ"],
            "relative_symmetry_max": "" if item["symmetry"] is None else item["symmetry"]["relative_max"],
            "relative_symmetry_rms": "" if item["symmetry"] is None else item["symmetry"]["relative_rms"],
            "relative_mesh_error": item["mesh_error"],
            "left_min_z_m": item["left"]["minZ"],
            "bottom_min_z_m": "" if item["bottom"] is None else item["bottom"]["minZ"],
            "left_velocity_inf": item["left"]["velocityInf"],
            "bottom_velocity_inf": "" if item["bottom"] is None else item["bottom"]["velocityInf"],
            "left_boundary_drift_m": item["left"]["boundaryZDrift"],
            "bottom_boundary_drift_m": "" if item["bottom"] is None else item["bottom"]["boundaryZDrift"],
            "bottom_status": "completed" if item["bottom"] is not None else "failed",
            "bottom_failure": "" if item["failure"] is None else item["failure"]["message"].splitlines()[0],
        })
    _write_csv(rows)
    with (OUTPUT / "clamp_axis_symmetry_results.json").open("w") as stream:
        json.dump({"spatial": results}, stream, indent=2)
    _plot(results)


if __name__ == "__main__":
    main()
