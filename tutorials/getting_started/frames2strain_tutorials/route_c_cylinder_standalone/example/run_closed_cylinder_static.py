#!/usr/bin/env python3
"""Run the standalone Route C closed cylindrical shell static demo."""

from __future__ import annotations

from argparse import Namespace
from pathlib import Path
import json
import os
import sys
import time

import numpy as np

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-route-c")

_ROOT = Path(__file__).resolve().parents[1]
_SRC = _ROOT / "src"
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

import matplotlib.pyplot as plt
from scipy.linalg import solve as scipy_solve

from route_c_cylinder_standalone.backend_loader import load_route_c_dynamic_environment
from route_c_cylinder_standalone.cylinder_demo import (
    install_cylindrical_model,
    install_periodic_cylinder_backend,
    make_point_loads_from_specs,
    make_periodic_shell_matplotlib_figure,
    plot_periodic_shell,
)
from route_c_cylinder_standalone.dynamic_helpers import rod_endpoint_response
from route_c_cylinder_standalone.reference_model import install_gauss_reference_internal_model


ROUTE_C_RUN_CLOSED_CYLINDER_STATIC = True
ROUTE_C_CYL_N_RODS = 6
ROUTE_C_CYL_N_SECTIONS = 3
ROUTE_C_CYL_RADIUS = 0.05
ROUTE_C_CYL_LENGTH = 1.0

ROUTE_C_CYL_FORCE = np.array([0.0, 0.0, 0], dtype=float)
ROUTE_C_CYL_MOMENT = np.array([0.0, 0.0, 0], dtype=float)
ROUTE_C_CYL_WRENCH_FRAME = "base"
ROUTE_C_CYL_LOAD_ROD_INDICES = "all"
ROUTE_C_CYL_PER_ROD_WRENCH = False
ROUTE_C_CYL_EXTRA_POINT_LOADS = [
    {"rod": 2, "section": 2, "xi": 0.5, "frame": "base", "force": [0.0, 0.0, -0], "moment": [0.0, 0.0, 0.0]},
    {"rod": 4, "section": 1, "xi": 0.25, "frame": "base", "force": [0.0, -0.0, 0.0], "moment": [0.0, 0.0, 0.0]},
]

ROUTE_C_CYL_TARGET_LAMBDA = 1.0
ROUTE_C_CYL_LOAD_HISTORY = "ramp"
ROUTE_C_CYL_STATIC_LOAD_STEPS = 5
ROUTE_C_CYL_STATIC_MAX_ITER = 300
ROUTE_C_CYL_STATIC_TOL = 1e-4
ROUTE_C_CYL_REGULARIZATION = 1e-1
ROUTE_C_CYL_STATIC_REGULARIZATION_MAX = 1e-1
ROUTE_C_CYL_MAX_STEP_NORM = 0.35
ROUTE_C_CYL_LINE_SEARCH_TRIALS = 4
ROUTE_C_CYL_TANGENT_MODE = "full"
ROUTE_C_CYL_GRAVITY_ENABLED = True
ROUTE_C_CYL_GRAVITY = np.array([0.0, 0.0, -9.8], dtype=float)
ROUTE_C_CYL_GRAVITY_SCALE = 1.0
ROUTE_C_CYL_GRAVITY_RAMP_WITH_LOAD = False
ROUTE_C_CYL_VERBOSE = True
ROUTE_C_CYL_RUN_TAG = "standalone_cyl6_static"
ROUTE_C_CYL_OUTPUT_DIR = str(_ROOT / "outputs")
ROUTE_C_CYL_SHOW_PLOTS = True


def _make_loads(env: dict, args: Namespace) -> list:
    rod_text = str(args.rod_indices).strip().lower()
    if rod_text in ("", "all", "none"):
        rod_indices = tuple(range(int(args.n_rods))) if rod_text != "none" else ()
    else:
        rod_indices = tuple(int(i) for i in rod_text.split(",") if i.strip())
    loads = env["route_c_dynamic_endpoint_wrench_loads"](
        force=np.array([args.fx, args.fy, args.fz], dtype=float),
        moment=np.array([args.mx, args.my, args.mz], dtype=float),
        rod_indices=rod_indices,
        frame=args.frame,
        wrench_is_total=not args.per_rod_wrench,
    )
    if args.extra_point_loads:
        loads = list(loads) + make_point_loads_from_specs(
            env,
            args.extra_point_loads,
            n_sections=int(args.n_sections),
        )
    return loads


def _static_residual(env: dict, q: np.ndarray, lam: float, fdead: np.ndarray, loads: list) -> np.ndarray:
    fext = env["route_c_demo_external_force_for_solve"](
        q,
        lam,
        fdead_target=fdead,
        endpoint_loads=loads,
        external_mode="follower",
    )
    return env["route_c_demo_internal_force"](q) - fext


def solve_static_load_steps(env: dict, q0: np.ndarray, loads: list, args: Namespace) -> dict:
    q = np.asarray(q0, dtype=float).reshape(-1).copy()
    fdead = env["route_c_demo_dead_load_generalized_force"](q0, loads)
    n_steps = 1 if args.load_history == "step" else max(1, int(args.static_load_steps))
    history = []
    states = [{"step": 0, "lambda": 0.0, "q": q.copy(), "residual": float(np.linalg.norm(_static_residual(env, q, 0.0, fdead, loads)))}]
    failed_step = None
    wall0 = time.perf_counter()
    tangent_time = 0.0

    for step in range(1, n_steps + 1):
        lam = float(args.target_lambda) if args.load_history == "step" else float(args.target_lambda) * step / n_steps
        step_converged = False
        for it in range(int(args.static_max_iter)):
            iter_t0 = time.perf_counter()
            t0 = time.perf_counter()
            fint, Kint, _, _ = env["_route_c_demo_internal_force_tangent_for_solve"](
                q,
                return_parts=False,
                tangent_mode=args.tangent_mode,
            )
            fext, Kext = env["route_c_demo_external_force_tangent_for_solve"](
                q,
                lam,
                fdead_target=fdead,
                endpoint_loads=loads,
                external_mode="follower",
            )
            tangent_dt = time.perf_counter() - t0
            tangent_time += tangent_dt
            R = fint - fext
            Rnorm = float(np.linalg.norm(R))
            row = {
                "step": step,
                "iter": it,
                "lambda": lam,
                "residual": Rnorm,
                "alpha": 0.0,
                "raw_dq_norm": 0.0,
                "used_dq_norm": 0.0,
                "tangent_s": tangent_dt,
                "iter_s": 0.0,
            }
            history.append(row)
            if args.verbose:
                print(
                    f"Route C static step {step:03d}/{n_steps}, iter {it:02d}, "
                    f"lambda={lam:.6f}, ||R||={Rnorm:.6e}, tangent={tangent_dt:.3f}s",
                    flush=True,
                )
            if Rnorm < float(args.static_tol):
                row["iter_s"] = time.perf_counter() - iter_t0
                step_converged = True
                break

            best_q = None
            best_norm = np.inf
            best_alpha = 0.0
            best_raw_norm = 0.0
            best_used_norm = 0.0
            best_method = ""
            best_reg = float(args.regularization)
            reg_min = max(float(args.regularization), 1e-12)
            reg_max = max(float(args.regularization_max), reg_min)
            reg_values = []
            reg = reg_min
            while reg <= reg_max * (1.0 + 1e-12):
                reg_values.append(reg)
                reg *= 10.0
            Kbase = Kint - Kext
            eye = np.eye(q.size)
            for reg_try in reg_values:
                K = Kbase + float(reg_try) * eye
                try:
                    dq_try = scipy_solve(K, -R, assume_a="gen", check_finite=False)
                    solve_method = f"solve/reg={reg_try:.1e}"
                except Exception:
                    dq_try = np.linalg.lstsq(K, -R, rcond=None)[0]
                    solve_method = f"lstsq/reg={reg_try:.1e}"
                raw_norm = float(np.linalg.norm(dq_try))
                if args.max_step_norm is not None and raw_norm > float(args.max_step_norm):
                    dq_try = dq_try * (float(args.max_step_norm) / raw_norm)
                    solve_method += "+clip"
                used_norm = float(np.linalg.norm(dq_try))
                alpha = 1.0
                for _ in range(int(args.line_search_trials)):
                    q_trial = q + alpha * dq_try
                    trial_norm = float(np.linalg.norm(_static_residual(env, q_trial, lam, fdead, loads)))
                    if np.isfinite(trial_norm) and trial_norm < best_norm:
                        best_q = q_trial
                        best_norm = trial_norm
                        best_alpha = alpha
                        best_raw_norm = raw_norm
                        best_used_norm = used_norm
                        best_method = solve_method
                        best_reg = reg_try
                    if np.isfinite(trial_norm) and trial_norm < Rnorm:
                        break
                    alpha *= 0.5

            row.update({
                "alpha": best_alpha,
                "raw_dq_norm": best_raw_norm,
                "used_dq_norm": best_used_norm,
                "trial_residual": best_norm,
                "solve_method": best_method,
                "regularization": best_reg,
                "iter_s": time.perf_counter() - iter_t0,
            })
            if best_q is None or best_norm >= Rnorm:
                if args.verbose:
                    print(f"    static line search failed, best ||R||={best_norm:.6e}, method={solve_method}", flush=True)
                failed_step = step
                break
            q = best_q
            if args.verbose:
                print(
                    f"    accept static Newton alpha={best_alpha:.3e}, "
                    f"trial ||R||={best_norm:.6e}, raw ||dq||={best_raw_norm:.3e}, "
                    f"used ||dq||={best_used_norm:.3e}, reg={best_reg:.1e}",
                    flush=True,
                )
        states.append({
            "step": step,
            "lambda": lam,
            "q": q.copy(),
            "residual": float(np.linalg.norm(_static_residual(env, q, lam, fdead, loads))),
        })
        if failed_step is not None:
            break
        if not step_converged:
            failed_step = step
            break

    final_lam = states[-1]["lambda"]
    final_residual = float(np.linalg.norm(_static_residual(env, q, final_lam, fdead, loads)))
    return {
        "q": q,
        "loads": loads,
        "history": history,
        "states": states,
        "converged": failed_step is None,
        "failed_step": failed_step,
        "lambda": final_lam,
        "residual": final_residual,
        "wall_time": time.perf_counter() - wall0,
        "tangent_time": tangent_time,
    }


def plot_static_history(result: dict, path: Path) -> None:
    hist = result.get("history", [])
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    if hist:
        x = np.arange(len(hist))
        y = [row["residual"] for row in hist]
        ax.semilogy(x, y, marker="o", markersize=2.5, linewidth=1.2)
    ax.set_xlabel("Newton iteration")
    ax.set_ylabel("||fint - fext||")
    ax.set_title("Route C static residual history")
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    if ROUTE_C_CYL_SHOW_PLOTS:
        plt.show(block=False)
    plt.close(fig)


def main() -> None:
    print("Closed cylinder STATIC rods/sections =", ROUTE_C_CYL_N_RODS, ROUTE_C_CYL_N_SECTIONS)
    print("Closed cylinder STATIC radius/length =", ROUTE_C_CYL_RADIUS, ROUTE_C_CYL_LENGTH)
    print("Closed cylinder STATIC force =", ROUTE_C_CYL_FORCE)
    print("Closed cylinder STATIC moment =", ROUTE_C_CYL_MOMENT)
    print("Closed cylinder STATIC frame / loaded rods =", ROUTE_C_CYL_WRENCH_FRAME, ROUTE_C_CYL_LOAD_ROD_INDICES)
    print("Closed cylinder STATIC extra point loads =", ROUTE_C_CYL_EXTRA_POINT_LOADS)
    print("Closed cylinder STATIC gravity =", ROUTE_C_CYL_GRAVITY_ENABLED, ROUTE_C_CYL_GRAVITY, "scale", ROUTE_C_CYL_GRAVITY_SCALE)
    if not ROUTE_C_RUN_CLOSED_CYLINDER_STATIC:
        print("Closed cylinder static skipped: set ROUTE_C_RUN_CLOSED_CYLINDER_STATIC = True to run.")
        return

    load_history = str(ROUTE_C_CYL_LOAD_HISTORY).lower()
    if load_history not in ("ramp", "step"):
        raise ValueError("ROUTE_C_CYL_LOAD_HISTORY must be 'ramp' or 'step'.")

    env = load_route_c_dynamic_environment()
    install_periodic_cylinder_backend(env)
    q0 = install_cylindrical_model(
        env,
        n_rods=ROUTE_C_CYL_N_RODS,
        n_sections=ROUTE_C_CYL_N_SECTIONS,
        radius=ROUTE_C_CYL_RADIUS,
        length=ROUTE_C_CYL_LENGTH,
    )
    env["ROUTE_C_GRAVITY_ENABLED"] = ROUTE_C_CYL_GRAVITY_ENABLED
    env["ROUTE_C_GRAVITY"] = ROUTE_C_CYL_GRAVITY
    env["ROUTE_C_GRAVITY_SCALE"] = ROUTE_C_CYL_GRAVITY_SCALE
    env["ROUTE_C_GRAVITY_RAMP_WITH_LOAD"] = ROUTE_C_CYL_GRAVITY_RAMP_WITH_LOAD
    reference_info = install_gauss_reference_internal_model(env, q0)

    args = Namespace(
        n_rods=ROUTE_C_CYL_N_RODS,
        n_sections=ROUTE_C_CYL_N_SECTIONS,
        radius=ROUTE_C_CYL_RADIUS,
        length=ROUTE_C_CYL_LENGTH,
        fx=float(ROUTE_C_CYL_FORCE[0]),
        fy=float(ROUTE_C_CYL_FORCE[1]),
        fz=float(ROUTE_C_CYL_FORCE[2]),
        mx=float(ROUTE_C_CYL_MOMENT[0]),
        my=float(ROUTE_C_CYL_MOMENT[1]),
        mz=float(ROUTE_C_CYL_MOMENT[2]),
        frame=ROUTE_C_CYL_WRENCH_FRAME,
        rod_indices=str(ROUTE_C_CYL_LOAD_ROD_INDICES),
        per_rod_wrench=ROUTE_C_CYL_PER_ROD_WRENCH,
        extra_point_loads=ROUTE_C_CYL_EXTRA_POINT_LOADS,
        target_lambda=ROUTE_C_CYL_TARGET_LAMBDA,
        load_history=load_history,
        static_load_steps=ROUTE_C_CYL_STATIC_LOAD_STEPS,
        static_max_iter=ROUTE_C_CYL_STATIC_MAX_ITER,
        static_tol=ROUTE_C_CYL_STATIC_TOL,
        regularization=ROUTE_C_CYL_REGULARIZATION,
        regularization_max=ROUTE_C_CYL_STATIC_REGULARIZATION_MAX,
        max_step_norm=ROUTE_C_CYL_MAX_STEP_NORM,
        line_search_trials=ROUTE_C_CYL_LINE_SEARCH_TRIALS,
        tangent_mode=ROUTE_C_CYL_TANGENT_MODE,
        verbose=ROUTE_C_CYL_VERBOSE,
    )
    loads = _make_loads(env, args)
    result = solve_static_load_steps(env, q0, loads, args)

    out_dir = Path(ROUTE_C_CYL_OUTPUT_DIR)
    out_dir.mkdir(parents=True, exist_ok=True)
    wrench_tag = (
        f"Fx{args.fx:g}_Fy{args.fy:g}_Fz{args.fz:g}_"
        f"Mx{args.mx:g}_My{args.my:g}_Mz{args.mz:g}"
    ).replace(".", "p").replace("-", "m")
    run_tag = "" if not ROUTE_C_CYL_RUN_TAG else f"_{ROUTE_C_CYL_RUN_TAG.replace('.', 'p').replace('-', 'm')}"
    stem = f"static_cylinder_{args.n_rods}rod_{args.n_sections}sec_R{args.radius:g}_L{args.length:g}_{wrench_tag}{run_tag}".replace(".", "p").replace("-", "m")
    shape_path = out_dir / f"{stem}_shape.png"
    result_path = out_dir / f"{stem}_result.json"

    plot_periodic_shell(
        env,
        result["q"],
        shape_path,
        title=f"Closed cylindrical shell static final shape: {args.n_rods} rods / {args.n_sections} sections",
        x_nodes=env["route_c_demo_x_nodes"](),
        rods_template=env["route_c_demo_rods_template"](),
        gauss_points=env["route_c_demo_gauss_points"](),
    )

    payload = {
        "n_rods": int(args.n_rods),
        "n_sections": int(args.n_sections),
        "radius": float(args.radius),
        "length": float(args.length),
        "closed_periodic": True,
        "solver": "static_load_control_newton",
        "reference": reference_info,
        "loads": [
            {
                "rod": int(load.rod),
                "section": int(load.section),
                "xi": float(load.xi),
                "frame": str(load.frame),
                "force": np.asarray(load.force, dtype=float).reshape(3).tolist(),
                "moment": np.asarray(load.moment, dtype=float).reshape(3).tolist(),
            }
            for load in loads
        ],
        "gravity_enabled": bool(ROUTE_C_CYL_GRAVITY_ENABLED),
        "gravity": ROUTE_C_CYL_GRAVITY.tolist(),
        "gravity_scale": float(ROUTE_C_CYL_GRAVITY_SCALE),
        "gravity_ramp_with_load": bool(ROUTE_C_CYL_GRAVITY_RAMP_WITH_LOAD),
        "target_lambda": float(args.target_lambda),
        "lambda": float(result["lambda"]),
        "converged": bool(result["converged"]),
        "failed_step": result["failed_step"],
        "final_residual": float(result["residual"]),
        "history_len": len(result["history"]),
        "wall_s": float(result["wall_time"]),
        "tangent_s": float(result["tangent_time"]),
        "rod_endpoint_response": rod_endpoint_response(env, result["q"], q_ref=q0),
        "plots": {
            "shape": str(shape_path),
        },
    }
    result_path.write_text(json.dumps(payload, indent=2))
    print("Closed cylinder STATIC summary")
    print("  converged =", payload["converged"])
    print("  failed step =", payload["failed_step"])
    print("  final lambda =", payload["lambda"])
    print("  final residual =", payload["final_residual"])
    print("  wall time =", payload["wall_s"])
    print("  result json =", result_path)
    print("  plots =", payload["plots"])
    if ROUTE_C_CYL_SHOW_PLOTS:
        make_periodic_shell_matplotlib_figure(
            env,
            result["q"],
            title=f"Closed cylindrical shell static final shape: {args.n_rods} rods / {args.n_sections} sections",
            x_nodes=env["route_c_demo_x_nodes"](),
            rods_template=env["route_c_demo_rods_template"](),
        )
        plt.show()


if __name__ == "__main__":
    main()
