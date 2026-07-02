#!/usr/bin/env python3
"""Run the standalone Route C closed cylindrical shell demo."""

from __future__ import annotations

from argparse import Namespace
from pathlib import Path
import sys

import numpy as np

_ROOT = Path(__file__).resolve().parents[1]
_SRC = _ROOT / "src"
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

from route_c_cylinder_standalone.cylinder_demo import run_case, show_last_run_interactive


ROUTE_C_RUN_CLOSED_CYLINDER = True
ROUTE_C_CYL_N_RODS = 6
ROUTE_C_CYL_N_SECTIONS = 4
ROUTE_C_CYL_RADIUS = 0.05
ROUTE_C_CYL_LENGTH = 1.0

ROUTE_C_CYL_FORCE = np.array([0.0, 0.0, 0], dtype=float)
ROUTE_C_CYL_MOMENT = np.array([0.0, 0.0, 0.0], dtype=float)
ROUTE_C_CYL_WRENCH_FRAME = "base"
ROUTE_C_CYL_LOAD_ROD_INDICES = "0,1,2,3,4,5"
ROUTE_C_CYL_PER_ROD_WRENCH = False
ROUTE_C_CYL_EXTRA_POINT_LOADS = [
    {"rod": 2, "section": 2, "xi": 0.5, "frame": "base", "force": [0.0, 0.00, -0.0], "moment": [0.0, 0.0, 0.0]},
    {"rod": 4, "section": 1, "xi": 0.25, "frame": "base", "force": [0.0, -0.0, 0.0], "moment": [0.0, 0.0, 0.0]},
]

ROUTE_C_CYL_TARGET_LAMBDA = 1.0
ROUTE_C_CYL_LOAD_HISTORY = "ramp"
ROUTE_C_CYL_INTEGRATOR = "euler"
ROUTE_C_CYL_NEWMARK_GAMMA = 0.6
ROUTE_C_CYL_NEWMARK_BETA = 0.3025
ROUTE_C_CYL_DT = 0.01
ROUTE_C_CYL_RAMP_STEPS = 100
ROUTE_C_CYL_HOLD_STEPS = 300
ROUTE_C_CYL_MAX_TOTAL_STEPS = 400
ROUTE_C_CYL_NEWTON_MAX_ITER = 15
ROUTE_C_CYL_TOL = 1e-7
ROUTE_C_CYL_STATIC_TOL = 1e-5
ROUTE_C_CYL_VELOCITY_TOL = 1e-5
ROUTE_C_CYL_REGULARIZATION = 1e-8
ROUTE_C_CYL_MASS_DAMPING = 0.2
ROUTE_C_CYL_IDENTITY_DAMPING = 0.0
ROUTE_C_CYL_MAX_STEP_NORM = 0.35
ROUTE_C_CYL_LINE_SEARCH_TRIALS = 8
ROUTE_C_CYL_STORE_EVERY = 1
ROUTE_C_CYL_VELOCITY_DECAY = 0.92
ROUTE_C_CYL_KINETIC_DAMPING = True
ROUTE_C_CYL_TANGENT_MODE = "full"
ROUTE_C_CYL_CONVECTIVE_INERTIA = True
ROUTE_C_CYL_CONVECTIVE_MODE = "implicit"
ROUTE_C_CYL_CONVECTIVE_ZDOT = True
ROUTE_C_CYL_CONVECTIVE_AD = True
ROUTE_C_CYL_FULLY_FD_EPS = 1e-6
ROUTE_C_CYL_GRAVITY_ENABLED = True
ROUTE_C_CYL_GRAVITY = np.array([0.0, 0.0, -9.81], dtype=float)
ROUTE_C_CYL_GRAVITY_SCALE = 1.0
ROUTE_C_CYL_GRAVITY_RAMP_WITH_LOAD = False
ROUTE_C_CYL_STATIC_POLISH = False
ROUTE_C_CYL_STATIC_POLISH_MAX_ITER = 20
ROUTE_C_CYL_STATIC_POLISH_TOL = 1e-7
ROUTE_C_CYL_SAVE_ANIMATION = True
ROUTE_C_CYL_ANIMATION_EVERY = 2
ROUTE_C_CYL_ANIMATION_MAX_FRAMES = 500
ROUTE_C_CYL_ANIMATION_DURATION_MS = 120
ROUTE_C_CYL_VERBOSE = True
ROUTE_C_CYL_RUN_TAG = "standalone_cyl6"
ROUTE_C_CYL_OUTPUT_DIR = str(_ROOT / "outputs")
ROUTE_C_CYL_SHOW_PLOTS = True


def main() -> None:
    print("Closed cylinder rods/sections =", ROUTE_C_CYL_N_RODS, ROUTE_C_CYL_N_SECTIONS)
    print("Closed cylinder radius/length =", ROUTE_C_CYL_RADIUS, ROUTE_C_CYL_LENGTH)
    print("Closed cylinder force =", ROUTE_C_CYL_FORCE)
    print("Closed cylinder moment =", ROUTE_C_CYL_MOMENT)
    print("Closed cylinder frame / loaded rods =", ROUTE_C_CYL_WRENCH_FRAME, ROUTE_C_CYL_LOAD_ROD_INDICES)
    print("Closed cylinder extra point loads =", ROUTE_C_CYL_EXTRA_POINT_LOADS)
    print("Closed cylinder target lambda =", ROUTE_C_CYL_TARGET_LAMBDA)
    print("Closed cylinder load history =", ROUTE_C_CYL_LOAD_HISTORY)
    print("Closed cylinder integrator =", ROUTE_C_CYL_INTEGRATOR)
    print("Closed cylinder convective inertia =", ROUTE_C_CYL_CONVECTIVE_INERTIA, ROUTE_C_CYL_CONVECTIVE_MODE)
    print("Closed cylinder gravity =", ROUTE_C_CYL_GRAVITY_ENABLED, ROUTE_C_CYL_GRAVITY, "scale", ROUTE_C_CYL_GRAVITY_SCALE)
    if ROUTE_C_CYL_CONVECTIVE_MODE == "fully_fd":
        print("Closed cylinder fully_fd warning = full residual centered tangent; accurate for testing, slow for large rod/section counts.")

    if not ROUTE_C_RUN_CLOSED_CYLINDER:
        print("Closed cylinder skipped: set ROUTE_C_RUN_CLOSED_CYLINDER = True to run and display.")
        return

    ramp_steps = ROUTE_C_CYL_RAMP_STEPS
    load_history = str(ROUTE_C_CYL_LOAD_HISTORY).lower()
    if load_history == "step":
        ramp_steps = 1
    elif load_history != "ramp":
        raise ValueError("ROUTE_C_CYL_LOAD_HISTORY must be 'ramp' or 'step'.")

    result = run_case(Namespace(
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
        integrator=ROUTE_C_CYL_INTEGRATOR,
        newmark_beta=ROUTE_C_CYL_NEWMARK_BETA,
        newmark_gamma=ROUTE_C_CYL_NEWMARK_GAMMA,
        dt=ROUTE_C_CYL_DT,
        ramp_steps=ramp_steps,
        hold_steps=ROUTE_C_CYL_HOLD_STEPS,
        max_total_steps=ROUTE_C_CYL_MAX_TOTAL_STEPS,
        newton_max_iter=ROUTE_C_CYL_NEWTON_MAX_ITER,
        tol=ROUTE_C_CYL_TOL,
        static_tol=ROUTE_C_CYL_STATIC_TOL,
        velocity_tol=ROUTE_C_CYL_VELOCITY_TOL,
        regularization=ROUTE_C_CYL_REGULARIZATION,
        mass_damping=ROUTE_C_CYL_MASS_DAMPING,
        identity_damping=ROUTE_C_CYL_IDENTITY_DAMPING,
        max_step_norm=ROUTE_C_CYL_MAX_STEP_NORM,
        line_search_trials=ROUTE_C_CYL_LINE_SEARCH_TRIALS,
        store_every=ROUTE_C_CYL_STORE_EVERY,
        velocity_decay=ROUTE_C_CYL_VELOCITY_DECAY,
        kinetic_damping=ROUTE_C_CYL_KINETIC_DAMPING,
        tangent_mode=ROUTE_C_CYL_TANGENT_MODE,
        convective_inertia=ROUTE_C_CYL_CONVECTIVE_INERTIA,
        convective_mode=ROUTE_C_CYL_CONVECTIVE_MODE,
        convective_zdot=ROUTE_C_CYL_CONVECTIVE_ZDOT,
        convective_ad=ROUTE_C_CYL_CONVECTIVE_AD,
        fully_fd_eps=ROUTE_C_CYL_FULLY_FD_EPS,
        gravity_enabled=ROUTE_C_CYL_GRAVITY_ENABLED,
        gx=float(ROUTE_C_CYL_GRAVITY[0]),
        gy=float(ROUTE_C_CYL_GRAVITY[1]),
        gz=float(ROUTE_C_CYL_GRAVITY[2]),
        gravity_scale=ROUTE_C_CYL_GRAVITY_SCALE,
        gravity_ramp_with_load=ROUTE_C_CYL_GRAVITY_RAMP_WITH_LOAD,
        static_polish=ROUTE_C_CYL_STATIC_POLISH,
        static_polish_max_iter=ROUTE_C_CYL_STATIC_POLISH_MAX_ITER,
        static_polish_tol=ROUTE_C_CYL_STATIC_POLISH_TOL,
        save_animation=ROUTE_C_CYL_SAVE_ANIMATION,
        animation_every=ROUTE_C_CYL_ANIMATION_EVERY,
        animation_max_frames=ROUTE_C_CYL_ANIMATION_MAX_FRAMES,
        animation_duration_ms=ROUTE_C_CYL_ANIMATION_DURATION_MS,
        verbose_progress=ROUTE_C_CYL_VERBOSE,
        show_plots=False,
        output_dir=ROUTE_C_CYL_OUTPUT_DIR,
        run_tag=ROUTE_C_CYL_RUN_TAG,
        full_json=False,
    ))

    print("Closed cylinder summary")
    print("  initial internal force norm =", result["initial_internal_force_norm"])
    print("  converged time steps =", result["converged_time_steps"])
    print("  relaxed static state =", result["relaxed_static_state"])
    print("  final lambda =", result["lambda"])
    print("  total residual =", result["total_residual"])
    print("  static residual before polish =", result["static_residual_before_polish"])
    print("  final static residual =", result["final_static_residual"])
    print("  wall time =", result["wall_s"])
    print("  active loads =")
    for load in result.get("loads", []):
        print("   ", load)
    if ROUTE_C_CYL_SHOW_PLOTS:
        show_last_run_interactive()


if __name__ == "__main__":
    main()
