"""Local plotting/response helpers for the standalone cylinder demo."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

def show_saved_plot_images(paths: list[Path], title: str = "Route C dynamic demo plots") -> None:
    paths = [Path(path) for path in paths if path and Path(path).exists()]
    if not paths:
        return
    fig, axes = plt.subplots(1, len(paths), figsize=(7 * len(paths), 5))
    axes = np.atleast_1d(axes)
    for ax, path in zip(axes, paths):
        ax.imshow(plt.imread(path))
        ax.set_title(path.name, fontsize=9)
        ax.axis("off")
    fig.suptitle(title)
    fig.tight_layout()
    plt.show()


def _so3_log_vector(env: dict, R: np.ndarray) -> np.ndarray:
    R = np.asarray(R, dtype=float).reshape(3, 3)
    if "so3_log" in env:
        return np.asarray(env["so3_log"](R), dtype=float).reshape(3)
    cos_theta = np.clip((float(np.trace(R)) - 1.0) * 0.5, -1.0, 1.0)
    theta = float(np.arccos(cos_theta))
    if theta < 1e-12:
        return np.zeros(3)
    skew = (R - R.T) * (0.5 * theta / np.sin(theta))
    return np.array([skew[2, 1], skew[0, 2], skew[1, 0]], dtype=float)


def rod_endpoint_response(env: dict, q: np.ndarray, q_ref: np.ndarray | None = None) -> list[dict]:
    q = np.asarray(q, dtype=float).reshape(-1)
    q_ref = np.zeros_like(q) if q_ref is None else np.asarray(q_ref, dtype=float).reshape(-1)
    x_nodes = env["route_c_demo_x_nodes"]()
    rods_template = env["route_c_demo_rods_template"]()
    x_tip = float(x_nodes[-1])
    rows = []
    for rod in range(int(env["route_c_demo_n_rods"]())):
        state = env["route_c_multisection_rod_state_at_x"](
            q, x_tip, rod, x_nodes, rods_template=rods_template
        )
        state_ref = env["route_c_multisection_rod_state_at_x"](
            q_ref, x_tip, rod, x_nodes, rods_template=rods_template
        )
        R = np.asarray(state["R"], dtype=float).reshape(3, 3)
        R0 = np.asarray(state_ref["R"], dtype=float).reshape(3, 3)
        r = np.asarray(state["r"], dtype=float).reshape(3)
        r0 = np.asarray(state_ref["r"], dtype=float).reshape(3)
        rotvec = _so3_log_vector(env, R0.T @ R)
        rows.append({
            "rod": int(rod),
            "position": r.tolist(),
            "displacement": (r - r0).tolist(),
            "displacement_norm": float(np.linalg.norm(r - r0)),
            "rotation_vector": rotvec.tolist(),
            "rotation_angle": float(np.linalg.norm(rotvec)),
            "rotation_x": float(rotvec[0]),
            "rotation_y": float(rotvec[1]),
            "rotation_z": float(rotvec[2]),
        })
    return rows


def dynamic_rod_response_history(env: dict, result: dict, q_ref: np.ndarray) -> list[dict]:
    rows = []
    for state in result.get("states", []):
        rows.append({
            "step": int(state["step"]),
            "time": float(state.get("time", 0.0)),
            "lambda": float(state.get("lambda", 0.0)),
            "rods": rod_endpoint_response(env, np.asarray(state["q"], dtype=float), q_ref=q_ref),
        })
    return rows

