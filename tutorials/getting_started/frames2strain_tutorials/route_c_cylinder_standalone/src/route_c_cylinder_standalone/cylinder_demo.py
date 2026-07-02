#!/usr/bin/env python3
"""Closed cylindrical shell demo using periodic strip assembly.

This runner keeps the existing Route C analytic zeta formulation, but changes
the shell topology from an open strip chain to a periodic ring of strips:
strip k connects rod k to rod (k+1) mod n_rods, including the closing strip
between the last and first rods.  No extra closure constraints are introduced;
the closure is encoded directly in the strip-wise internal-force/tangent
assembly.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-route-c")

import matplotlib

if "--no-show-plots" in sys.argv or os.environ.get("ROUTE_C_SHOW_PLOTS", "1") == "0":
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve as scipy_solve

from .dynamic_helpers import (
    dynamic_rod_response_history,
    rod_endpoint_response,
    show_saved_plot_images,
)
from .backend_loader import load_route_c_dynamic_environment
from .reference_model import install_gauss_reference_internal_model


PACKAGE_ROOT = Path(__file__).resolve().parents[2]
ROD_RENDER_COLOR = "#1f4e79"
SHELL_RENDER_COLOR = "#9ec5d1"
SHELL_RENDER_ALPHA = 0.38
STATIC_PLOT_X_SAMPLES = 28
STATIC_PLOT_LAM_SAMPLES = 7
ANIMATION_X_SAMPLES = 22
ANIMATION_LAM_SAMPLES = 4
ANIMATION_DPI = 90
LAST_RUN_CONTEXT = None


def make_point_loads_from_specs(env: dict, specs, *, n_sections: int) -> list:
    if specs is None:
        return []
    loads = []
    if isinstance(specs, str):
        specs = json.loads(specs)
    for spec in specs:
        if spec is None:
            continue
        rod = int(spec["rod"])
        section = int(spec.get("section", n_sections - 1))
        xi = float(spec.get("xi", 1.0))
        frame = str(spec.get("frame", "base"))
        force = np.asarray(spec.get("force", (0.0, 0.0, 0.0)), dtype=float).reshape(3)
        moment = np.asarray(spec.get("moment", (0.0, 0.0, 0.0)), dtype=float).reshape(3)
        wrench = spec.get("wrench", None)
        loads.append(
            env["route_c_make_point_load_compatible"](
                rod=rod,
                section=section,
                xi=xi,
                frame=frame,
                force=force,
                moment=moment,
                wrench=wrench,
            )
        )
    return loads


def _periodic_shell_sampled_geometry(
    env: dict,
    q: np.ndarray,
    x_nodes: np.ndarray,
    rods_template: list[dict],
    x_samples: int = 40,
    lam_samples: int = 5,
):
    q = np.asarray(q, dtype=float).reshape(-1)
    xs = np.linspace(float(x_nodes[0]), float(x_nodes[-1]), int(x_samples))
    n_rods = len(rods_template)
    rod_lines = []
    rod_points = []
    shell_lines = []
    surfaces = []
    all_pts = []
    for rod in range(n_rods):
        pts = np.array([
            env["route_c_multisection_rod_state_at_x"](q, x, rod, x_nodes, rods_template=rods_template)["r"]
            for x in xs
        ])
        rod_lines.append((rod, pts))
        rod_points.append(pts)
        all_pts.append(pts)
    lams = np.linspace(0.0, 1.0, int(lam_samples))
    for strip in range(n_rods):
        rod_left, rod_right = periodic_strip_pair(strip, n_rods)
        p0 = rod_points[rod_left]
        p1 = rod_points[rod_right]
        surf = (1.0 - lams[:, None, None]) * p0[None, :, :] + lams[:, None, None] * p1[None, :, :]
        surfaces.append((strip, surf))
        all_pts.append(surf.reshape(-1, 3))
        for i_lam, lam in enumerate(lams):
            shell_lines.append((strip, float(lam), surf[i_lam]))
    all_pts = np.vstack(all_pts) if all_pts else np.zeros((0, 3))
    return {"rod_lines": rod_lines, "shell_lines": shell_lines, "surfaces": surfaces, "points": all_pts}


def _periodic_shell_sampled_lines(
    env: dict,
    q: np.ndarray,
    x_nodes: np.ndarray,
    rods_template: list[dict],
    x_samples: int = 40,
    lam_samples: int = 5,
):
    sampled = _periodic_shell_sampled_geometry(
        env, q, x_nodes, rods_template, x_samples=x_samples, lam_samples=lam_samples
    )
    return {
        "rod_lines": sampled["rod_lines"],
        "shell_lines": sampled["shell_lines"],
        "points": sampled["points"],
    }


def _periodic_shell_sampled_surfaces(
    env: dict,
    q: np.ndarray,
    x_nodes: np.ndarray,
    rods_template: list[dict],
    x_samples: int = 40,
    lam_samples: int = 12,
):
    sampled = _periodic_shell_sampled_geometry(
        env, q, x_nodes, rods_template, x_samples=x_samples, lam_samples=lam_samples
    )
    return {"surfaces": sampled["surfaces"], "points": sampled["points"]}


def _periodic_shell_bounds_from_points(points: np.ndarray):
    pts = np.asarray(points, dtype=float).reshape(-1, 3)
    if pts.size == 0:
        return {"center": np.zeros(3), "radius": 1.0, "ranges": [(-1.0, 1.0)] * 3}
    lo = pts.min(axis=0)
    hi = pts.max(axis=0)
    center = 0.5 * (lo + hi)
    radius = 0.55 * max(float(np.max(hi - lo)), 1e-6)
    ranges = [
        (center[0] - radius, center[0] + radius),
        (center[1] - radius, center[1] + radius),
        (center[2] - radius, center[2] + radius),
    ]
    return {"center": center, "radius": radius, "ranges": ranges}


def _surface_quads(surf: np.ndarray) -> list[np.ndarray]:
    surf = np.asarray(surf, dtype=float)
    if surf.shape[0] < 2 or surf.shape[1] < 2:
        return []
    return [
        np.array([surf[i, j], surf[i + 1, j], surf[i + 1, j + 1], surf[i, j + 1]], dtype=float)
        for i in range(surf.shape[0] - 1)
        for j in range(surf.shape[1] - 1)
    ]


def _set_axis_bounds(ax, bounds: dict) -> None:
    xr, yr, zr = bounds["ranges"]
    ax.set_xlim(*xr)
    ax.set_ylim(*yr)
    ax.set_zlim(*zr)
    ax.set_box_aspect((1.0, 1.0, 1.0))


def _set_line3d(line, pts: np.ndarray) -> None:
    line.set_data(pts[:, 0], pts[:, 1])
    line.set_3d_properties(pts[:, 2])


def make_cylindrical_rods(env: dict, n_rods: int, radius: float, rest_xi: np.ndarray | None = None) -> list[dict]:
    n_rods = int(n_rods)
    if n_rods < 3:
        raise ValueError("cylindrical shell needs at least 3 rods.")
    radius = float(radius)
    if radius <= 0.0:
        raise ValueError("radius must be positive.")
    if rest_xi is None:
        rest_xi = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0], dtype=float)
    rest_xi = np.asarray(rest_xi, dtype=float).reshape(6)
    rods = []
    for a in range(n_rods):
        phi = 2.0 * np.pi * a / n_rods
        r = np.array([0.0, radius * np.cos(phi), radius * np.sin(phi)], dtype=float)
        rods.append({
            "name": f"cyl rod {a}",
            "g_b": env["make_transform"](np.eye(3), r),
            "xi": rest_xi.copy(),
            "color": ROD_RENDER_COLOR,
        })
    return rods


def periodic_strip_pair(strip: int, n_rods: int) -> tuple[int, int]:
    strip = int(strip)
    n_rods = int(n_rods)
    if strip < 0 or strip >= n_rods:
        raise ValueError(f"strip_index={strip} is outside [0, {n_rods - 1}].")
    return strip, (strip + 1) % n_rods


def periodic_strip_width(rods_template: list[dict], strip: int) -> float:
    a0, a1 = periodic_strip_pair(strip, len(rods_template))
    r0 = np.asarray(rods_template[a0]["g_b"], dtype=float)[:3, 3]
    r1 = np.asarray(rods_template[a1]["g_b"], dtype=float)[:3, 3]
    width = float(np.linalg.norm(r1 - r0))
    if width <= 0.0:
        raise ValueError("periodic neighboring rod bases have zero distance.")
    return width


def periodic_strip_widths(rods_template: list[dict]) -> np.ndarray:
    return np.array([periodic_strip_width(rods_template, s) for s in range(len(rods_template))], dtype=float)


def make_periodic_gauss_points_2x2(x_nodes: np.ndarray, rods_template: list[dict]) -> list[dict]:
    x_nodes = np.asarray(x_nodes, dtype=float).reshape(-1)
    n_sections = x_nodes.size - 1
    n_rods = len(rods_template)
    widths = periodic_strip_widths(rods_template)
    abscissae = np.array([-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)])
    points = []
    for strip in range(n_rods):
        h_local = float(widths[strip])
        rod_pair = periodic_strip_pair(strip, n_rods)
        for k in range(n_sections):
            Lk = float(x_nodes[k + 1] - x_nodes[k])
            for s_hat in abscissae:
                for t_hat in abscissae:
                    s = 0.5 * Lk * (1.0 + s_hat)
                    y = 0.5 * h_local * (1.0 + t_hat)
                    points.append({
                        "strip_index": strip,
                        "rod_pair": rod_pair,
                        "section": k,
                        "s": s_hat,
                        "t": t_hat,
                        "local_s": s,
                        "x": float(x_nodes[k] + s),
                        "y": y,
                        "lambda": y / h_local,
                        "weight": Lk * h_local / 4.0,
                    })
    return points


def install_periodic_cylinder_backend(env: dict) -> None:
    base_shell_state = env["route_c_multisection_shell_state_at_xy"]
    base_shell_strain = env["route_c_multisection_shell_strain_at_xy"]

    def shell_state_periodic(q, x_query, y_query, x_nodes, strip_index=0, rods_template=None, assembly_cache=None):
        rods_template = env["rods"] if rods_template is None else rods_template
        if assembly_cache is None:
            n_rods = env["route_c_multisection_infer_n_rods"](q, x_nodes, rods_template=rods_template)
            starts, _ = env["route_c_multisection_rod_start_poses"](q, x_nodes, rods_template=rods_template, n_rods=n_rods)
            q_sections = None
        else:
            n_rods = int(assembly_cache["n_rods"])
            starts = assembly_cache["rod_pose_starts"]
            q_sections = assembly_cache["q_sections"]
        strip = int(strip_index)
        rod_left, rod_right = periodic_strip_pair(strip, n_rods)
        state_cache = None if assembly_cache is None else assembly_cache.setdefault("rod_state_at_x", {})

        def _rod_state_cached(rod_idx: int):
            if state_cache is None:
                return env["route_c_multisection_rod_state_at_x"](
                    q, x_query, rod_idx, x_nodes, rods_template=rods_template, starts=starts, q_sections=q_sections
                )
            key = (int(rod_idx), float(x_query))
            if key not in state_cache:
                state_cache[key] = env["route_c_multisection_rod_state_at_x"](
                    q, x_query, rod_idx, x_nodes, rods_template=rods_template, starts=starts, q_sections=q_sections
                )
            return state_cache[key]

        st0 = _rod_state_cached(rod_left)
        st1 = _rod_state_cached(rod_right)
        if st0["section"] != st1["section"]:
            raise RuntimeError("Periodic boundary rods must use aligned sections.")
        h_strip = periodic_strip_width(rods_template, strip)
        lam = float(y_query) / h_strip
        theta = env["so3_log"](st0["R"].T @ st1["R"])
        R = st0["R"] @ env["so3_exp"](lam * theta)
        r = (1.0 - lam) * st0["r"] + lam * st1["r"]
        g = env["make_transform"](R, r)
        return {
            "strip_index": strip,
            "rod_pair": (rod_left, rod_right),
            "section": st0["section"],
            "s": st0["s"],
            "lambda": lam,
            "h_strip": h_strip,
            "x": float(x_query),
            "y": float(y_query),
            "g": g,
            "R": R,
            "r": r,
            "rod0_state": st0,
            "rod1_state": st1,
        }

    def shell_strain_periodic(q, x_query, y_query, x_nodes, strip_index=0, rods_template=None, assembly_cache=None):
        state = shell_state_periodic(
            q, x_query, y_query, x_nodes, strip_index=strip_index, rods_template=rods_template, assembly_cache=assembly_cache
        )
        R = state["R"]
        lam = float(state["lambda"])
        st0 = state["rod0_state"]
        st1 = state["rod1_state"]
        R0, R1 = st0["R"], st1["R"]
        r0, r1 = st0["r"], st1["r"]
        xi0 = st0["xi"]
        xi1 = st1["xi"]
        k0, G0 = xi0[:3], xi0[3:]
        k1, G1 = xi1[:3], xi1[3:]
        A = R0.T @ R1
        theta = env["so3_log"](A)
        Srot = env["so3_exp"](lam * theta)
        theta_s = env["so3_right_jacobian_inv"](theta) @ (k1 - A.T @ k0)
        kappa_1 = Srot.T @ k0 + env["so3_right_jacobian"](lam * theta) @ (lam * theta_s)
        Gamma_1 = R.T @ ((1.0 - lam) * (R0 @ G0) + lam * (R1 @ G1))
        h_strip = float(state["h_strip"])
        kappa_2 = theta / h_strip
        Gamma_2 = R.T @ (r1 - r0) / h_strip
        Xi = np.r_[kappa_1, Gamma_1, kappa_2, Gamma_2]
        return {
            **state,
            "xi1": np.r_[kappa_1, Gamma_1],
            "xi2": np.r_[kappa_2, Gamma_2],
            "Xi": Xi,
        }

    env["route_c_multisection_shell_state_at_xy_open_reference"] = base_shell_state
    env["route_c_multisection_shell_strain_at_xy_open_reference"] = base_shell_strain
    env["route_c_multisection_shell_state_at_xy"] = shell_state_periodic
    env["route_c_multisection_shell_strain_at_xy"] = shell_strain_periodic
    env["ROUTE_C_PERIODIC_CYLINDER"] = True


def install_cylindrical_model(
    env: dict,
    n_rods: int,
    n_sections: int,
    radius: float,
    length: float,
) -> np.ndarray:
    env["ROUTE_C_DEMO_N_RODS"] = int(n_rods)
    env["ROUTE_C_DEMO_N_SECTIONS"] = int(n_sections)
    env["ROUTE_C_DEMO_LX"] = float(length)
    env["L"] = float(length)
    rods_template = make_cylindrical_rods(env, n_rods, radius)
    x_nodes = env["route_c_multisection_nodes"](n_sections, L_value=length)
    gauss_points = make_periodic_gauss_points_2x2(x_nodes, rods_template)
    widths = periodic_strip_widths(rods_template)
    env["ROUTE_C_DEMO_RODS_TEMPLATE"] = rods_template
    env["ROUTE_C_DEMO_X_NODES"] = x_nodes
    env["ROUTE_C_DEMO_CACHED_RODS_TEMPLATE"] = rods_template
    env["ROUTE_C_DEMO_CACHED_X_NODES"] = x_nodes
    env["ROUTE_C_DEMO_CACHED_N_RODS"] = int(n_rods)
    env["ROUTE_C_DEMO_CACHED_STRIP_WIDTHS"] = widths
    env["ROUTE_C_DEMO_CACHED_GAUSS_POINTS"] = gauss_points
    env["ROUTE_C_DEMO_TOTAL_WIDTH"] = float(2.0 * np.pi * radius)
    env["ROUTE_C_DEMO_LOAD_ROD_INDICES"] = (0,)
    env["route_c_demo_rods_template"] = lambda: rods_template
    env["route_c_demo_x_nodes"] = lambda: x_nodes
    env["route_c_demo_n_rods"] = lambda: int(n_rods)
    env["route_c_demo_strip_widths"] = lambda: widths
    env["route_c_demo_gauss_points"] = lambda: gauss_points
    q0 = env["pack_q_multisection_from_rods"](rods_template, n_sections)
    return np.asarray(q0, dtype=float).reshape(-1)


def plot_periodic_shell(env: dict, q: np.ndarray, path: Path, title: str, x_nodes: np.ndarray, rods_template: list[dict], gauss_points: list[dict]) -> None:
    sampled = _periodic_shell_sampled_geometry(
        env,
        q,
        x_nodes,
        rods_template,
        x_samples=STATIC_PLOT_X_SAMPLES,
        lam_samples=STATIC_PLOT_LAM_SAMPLES,
    )
    bounds = _periodic_shell_bounds_from_points(sampled["points"])
    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_subplot(111, projection="3d")
    for _, surf in sampled["surfaces"]:
        ax.plot_surface(
            surf[:, :, 0],
            surf[:, :, 1],
            surf[:, :, 2],
            color=SHELL_RENDER_COLOR,
            alpha=SHELL_RENDER_ALPHA,
            linewidth=0.0,
            antialiased=False,
            shade=False,
        )
    for rod, pts in sampled["rod_lines"]:
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], lw=2.0, color=rods_template[rod].get("color", None))
    for _, _, pts in sampled["shell_lines"]:
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color="0.45", alpha=0.28, lw=0.8)
    ax.set_title(title)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    _set_axis_bounds(ax, bounds)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def save_periodic_shell_animation_gif(
    env: dict,
    result: dict,
    path: Path,
    x_nodes: np.ndarray,
    rods_template: list[dict],
    every: int = 1,
    max_frames: int = 24,
    duration_ms: int = 120,
    title: str = "Route C closed cylindrical shell",
) -> str:
    from PIL import Image
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    state_indices = env["route_c_dynamic_animation_state_indices"](result, every=every, max_frames=max_frames)
    if not state_indices:
        raise ValueError("result has no stored dynamic states to animate.")
    frames_data = []
    for idx in state_indices:
        sampled = _periodic_shell_sampled_geometry(
            env,
            result["states"][idx]["q"],
            x_nodes,
            rods_template,
            x_samples=ANIMATION_X_SAMPLES,
            lam_samples=ANIMATION_LAM_SAMPLES,
        )
        frames_data.append((idx, sampled))
    bounds = _periodic_shell_bounds_from_points(
        np.vstack([sampled["points"] for _, sampled in frames_data]) if frames_data else np.zeros((0, 3))
    )
    frames = []
    fig = plt.figure(figsize=(6.6, 5.1), dpi=ANIMATION_DPI)
    ax = fig.add_subplot(111, projection="3d")
    first_sampled = frames_data[0][1]
    surface_artists = []
    for _, surf in first_sampled["surfaces"]:
        artist = Poly3DCollection(
            _surface_quads(surf),
            facecolors=SHELL_RENDER_COLOR,
            edgecolors="none",
            linewidths=0.0,
            alpha=SHELL_RENDER_ALPHA,
        )
        ax.add_collection3d(artist)
        surface_artists.append(artist)
    rod_artists = [
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], lw=2.0, color=rods_template[rod].get("color", ROD_RENDER_COLOR))[0]
        for rod, pts in first_sampled["rod_lines"]
    ]
    shell_artists = [
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color="0.45", alpha=0.25, lw=0.65)[0]
        for _, _, pts in first_sampled["shell_lines"]
    ]
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    _set_axis_bounds(ax, bounds)
    ax.view_init(elev=22, azim=-58)
    fig.tight_layout()
    for idx, sampled in frames_data:
        state = result["states"][idx]
        subtitle = (
            f"{title}: step {state['step']}, "
            f"lambda={state['lambda']:.3f}, "
            f"||Rdyn||={state.get('total_residual', state.get('dynamic_residual', np.nan)):.2e}, "
            f"||Rstatic||={state.get('quasi_residual', np.nan):.2e}, "
            f"||v||={state.get('velocity_norm', np.nan):.2e}"
        )
        for artist, (_, surf) in zip(surface_artists, sampled["surfaces"]):
            artist.set_verts(_surface_quads(surf))
        for artist, (_, pts) in zip(rod_artists, sampled["rod_lines"]):
            _set_line3d(artist, pts)
        for artist, (_, _, pts) in zip(shell_artists, sampled["shell_lines"]):
            _set_line3d(artist, pts)
        ax.set_title(subtitle)
        fig.canvas.draw()
        rgba = np.asarray(fig.canvas.buffer_rgba())
        frames.append(Image.fromarray(rgba.copy()).convert("P", palette=Image.Palette.ADAPTIVE))
    plt.close(fig)
    path.parent.mkdir(parents=True, exist_ok=True)
    frames[0].save(
        path,
        save_all=True,
        append_images=frames[1:],
        duration=int(duration_ms),
        loop=0,
        optimize=False,
    )
    return str(path)


def _draw_periodic_shell_on_axis(ax, env: dict, q: np.ndarray, title: str, x_nodes: np.ndarray, rods_template: list[dict], bounds=None):
    sampled = _periodic_shell_sampled_geometry(
        env,
        q,
        x_nodes,
        rods_template,
        x_samples=STATIC_PLOT_X_SAMPLES,
        lam_samples=STATIC_PLOT_LAM_SAMPLES,
    )
    if bounds is None:
        bounds = _periodic_shell_bounds_from_points(sampled["points"])
    for _, surf in sampled["surfaces"]:
        ax.plot_surface(
            surf[:, :, 0],
            surf[:, :, 1],
            surf[:, :, 2],
            color=SHELL_RENDER_COLOR,
            alpha=SHELL_RENDER_ALPHA,
            linewidth=0.0,
            antialiased=False,
            shade=False,
        )
    for rod, pts in sampled["rod_lines"]:
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], lw=2.0, color=rods_template[rod].get("color", None))
    for _, _, pts in sampled["shell_lines"]:
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color="0.45", alpha=0.28, lw=0.8)
    ax.set_title(title)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    _set_axis_bounds(ax, bounds)
    return sampled, {"surfaces": sampled["surfaces"], "points": sampled["points"]}, bounds


def make_periodic_shell_matplotlib_figure(env: dict, q: np.ndarray, title: str, x_nodes: np.ndarray, rods_template: list[dict], bounds=None):
    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_subplot(111, projection="3d")
    _draw_periodic_shell_on_axis(ax, env, q, title, x_nodes, rods_template, bounds=bounds)
    fig.tight_layout()
    return fig, ax


def show_periodic_shell_animation(env: dict, result: dict, x_nodes: np.ndarray, rods_template: list[dict], every: int = 1, max_frames: int = 80, interval_ms: int = 240):
    from matplotlib.animation import FuncAnimation
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    state_indices = env["route_c_dynamic_animation_state_indices"](result, every=every, max_frames=max_frames)
    if not state_indices:
        return None, None
    frames_data = []
    for idx in state_indices:
        state = result["states"][idx]
        sampled = _periodic_shell_sampled_geometry(
            env,
            state["q"],
            x_nodes,
            rods_template,
            x_samples=ANIMATION_X_SAMPLES,
            lam_samples=ANIMATION_LAM_SAMPLES,
        )
        frames_data.append((idx, sampled))
    bounds = _periodic_shell_bounds_from_points(np.vstack([sampled["points"] for _, sampled in frames_data]))

    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_subplot(111, projection="3d")
    first_sampled = frames_data[0][1]
    surface_artists = []
    for _, surf in first_sampled["surfaces"]:
        artist = Poly3DCollection(
            _surface_quads(surf),
            facecolors=SHELL_RENDER_COLOR,
            edgecolors="none",
            linewidths=0.0,
            alpha=SHELL_RENDER_ALPHA,
        )
        ax.add_collection3d(artist)
        surface_artists.append(artist)
    rod_artists = [
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], lw=2.0, color=rods_template[rod].get("color", ROD_RENDER_COLOR))[0]
        for rod, pts in first_sampled["rod_lines"]
    ]
    shell_artists = [
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color="0.45", alpha=0.25, lw=0.65)[0]
        for _, _, pts in first_sampled["shell_lines"]
    ]
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    _set_axis_bounds(ax, bounds)

    def update(frame_i):
        idx, sampled = frames_data[frame_i]
        state = result["states"][idx]
        subtitle = (
            f"Route C closed cylindrical shell: step {state['step']}, "
            f"lambda={state['lambda']:.3f}, "
            f"||Rdyn||={state.get('total_residual', state.get('dynamic_residual', np.nan)):.2e}, "
            f"||Rstatic||={state.get('quasi_residual', np.nan):.2e}, "
            f"||v||={state.get('velocity_norm', np.nan):.2e}"
        )
        for artist, (_, surf) in zip(surface_artists, sampled["surfaces"]):
            artist.set_verts(_surface_quads(surf))
        for artist, (_, pts) in zip(rod_artists, sampled["rod_lines"]):
            _set_line3d(artist, pts)
        for artist, (_, _, pts) in zip(shell_artists, sampled["shell_lines"]):
            _set_line3d(artist, pts)
        ax.set_title(subtitle)
        return [*surface_artists, *rod_artists, *shell_artists]

    update(0)
    anim = FuncAnimation(fig, update, frames=len(state_indices), interval=int(interval_ms), blit=False, repeat=True)
    fig._route_c_animation = anim
    return fig, anim


def show_interactive_periodic_outputs(env: dict, result: dict, q0: np.ndarray, q_plot: np.ndarray, x_nodes: np.ndarray, rods_template: list[dict], animation_every: int = 1, animation_max_frames: int = 80, animation_duration_ms: int = 240):
    make_periodic_shell_matplotlib_figure(
        env,
        q0,
        title=f"Closed cylindrical shell preview: {len(rods_template)} rods / {len(x_nodes) - 1} sections",
        x_nodes=x_nodes,
        rods_template=rods_template,
    )
    fig_hist, _ = env["plot_route_c_dynamic_history"](result)
    fig_hist.canvas.manager.set_window_title("Route C convergence history") if hasattr(fig_hist.canvas, "manager") else None
    make_periodic_shell_matplotlib_figure(
        env,
        q_plot,
        title=f"Closed cylindrical shell final shape: {len(rods_template)} rods / {len(x_nodes) - 1} sections",
        x_nodes=x_nodes,
        rods_template=rods_template,
    )
    show_periodic_shell_animation(
        env,
        result,
        x_nodes=x_nodes,
        rods_template=rods_template,
        every=animation_every,
        max_frames=animation_max_frames,
        interval_ms=animation_duration_ms,
    )
    plt.show()


def show_last_run_interactive():
    if LAST_RUN_CONTEXT is None:
        raise RuntimeError("No Route C cylinder run has been executed yet.")
    show_interactive_periodic_outputs(
        LAST_RUN_CONTEXT["env"],
        LAST_RUN_CONTEXT["result"],
        LAST_RUN_CONTEXT["q0"],
        LAST_RUN_CONTEXT["q_plot"],
        LAST_RUN_CONTEXT["x_nodes"],
        LAST_RUN_CONTEXT["rods_template"],
        animation_every=LAST_RUN_CONTEXT["animation_every"],
        animation_max_frames=LAST_RUN_CONTEXT["animation_max_frames"],
        animation_duration_ms=LAST_RUN_CONTEXT["animation_duration_ms"],
    )

def solve_route_c_implicit_newmark_dynamics_adaptive(
    env: dict,
    q_initial,
    endpoint_loads,
    *,
    target_lambda=1.0,
    dt=0.04,
    ramp_steps=80,
    hold_steps=80,
    newton_max_iter=12,
    tol=1e-7,
    static_tol=1e-5,
    velocity_tol=1e-5,
    regularization=1e-8,
    mass_damping=4.0,
    identity_damping=0.0,
    max_step_norm=0.35,
    line_search_trials=8,
    store_every=1,
    max_total_steps=None,
    velocity_decay=1.0,
    kinetic_damping=False,
    external_mode="follower",
    tangent_mode="full",
    beta=0.25,
    gamma=0.5,
    convective_inertia=False,
    convective_mode="lagged",
    convective_zdot=True,
    convective_ad=True,
    fully_fd_eps=1e-6,
    verbose=True,
    min_dt_ratio=1.0 / 32.0,
    max_step_retries=5,
    kinetic_growth_limit=1.6,
    velocity_growth_limit=1.35,
    static_growth_limit=1.6,
):
    q = np.asarray(q_initial, dtype=float).reshape(-1).copy()
    v = np.zeros_like(q)
    a = np.zeros_like(q)
    dt = float(dt)
    beta = float(beta)
    gamma = float(gamma)
    target_lambda = float(target_lambda)
    ramp_steps = int(ramp_steps)
    hold_steps = int(hold_steps)
    planned_steps = max(1, ramp_steps + hold_steps)
    total_steps = planned_steps if max_total_steps is None else max(1, int(max_total_steps))
    if total_steps < ramp_steps:
        total_steps = ramp_steps
    velocity_decay = float(velocity_decay)
    kinetic_damping = bool(kinetic_damping)
    convective_inertia = bool(convective_inertia)
    convective_mode = str(convective_mode).lower()
    if convective_mode not in ("lagged", "implicit", "fully_fd"):
        raise ValueError("convective_mode must be 'lagged', 'implicit', or 'fully_fd'.")
    if convective_mode == "fully_fd":
        convective_inertia = True
    min_dt = dt * float(min_dt_ratio)
    max_step_retries = max(0, int(max_step_retries))
    fdead = env["route_c_demo_dead_load_generalized_force"](q_initial, endpoint_loads)
    history = []
    states = [{
        "step": 0,
        "time": 0.0,
        "lambda": 0.0,
        "q": q.copy(),
        "v": v.copy(),
        "a": a.copy(),
        "total_residual": 0.0,
        "dynamic_residual": 0.0,
        "static_residual": 0.0,
        "quasi_residual": 0.0,
        "velocity_norm": 0.0,
        "acceleration_norm": 0.0,
        "kinetic": 0.0,
        "dt": dt,
    }]
    wall0 = time.perf_counter()
    failed_step = None
    relaxed = False
    tangent_time = 0.0
    mass_time = 0.0
    kinetic_resets = 0
    adaptive_retries = 0
    prev_prev_step_kinetic = -np.inf
    prev_step_kinetic = 0.0
    completed_steps = 0
    current_time = 0.0
    prev_quasi_residual = 0.0
    prev_velocity_norm = 0.0

    for step in range(1, total_steps + 1):
        lam = target_lambda * min(1.0, step / max(1, ramp_steps))
        q_prev = q.copy()
        v_prev = v.copy()
        a_prev = a.copy()
        retry = 0
        step_converged = False
        accepted_info = None

        while retry <= max_step_retries:
            dt_step = dt / (2 ** retry)
            if dt_step < min_dt:
                break
            inv_beta_dt2 = 1.0 / (beta * dt_step * dt_step)
            gamma_over_beta_dt = gamma / (beta * dt_step)
            q_new = q_prev + dt_step * v_prev + 0.5 * dt_step * dt_step * a_prev
            if convective_inertia and convective_mode == "lagged":
                c_lagged, c_z_lagged, c_ad_lagged = env["route_c_demo_convective_inertia_force"](
                    q_prev,
                    v_prev,
                    include_zdot=convective_zdot,
                    include_ad=convective_ad,
                    return_parts=True,
                )
            else:
                c_lagged = np.zeros_like(q)
                c_z_lagged = np.zeros_like(q)
                c_ad_lagged = np.zeros_like(q)

            def acc_vel_from_q(q_candidate):
                q_candidate = np.asarray(q_candidate, dtype=float).reshape(-1)
                acc = (q_candidate - q_prev - dt_step * v_prev - dt_step * dt_step * (0.5 - beta) * a_prev) * inv_beta_dt2
                vel = v_prev + dt_step * ((1.0 - gamma) * a_prev + gamma * acc)
                return acc, vel

            def convective_force_only(q_candidate, vel_candidate):
                if not convective_inertia:
                    return np.zeros_like(q)
                if convective_mode == "lagged":
                    return c_lagged
                return env["route_c_demo_convective_inertia_force"](
                    q_candidate,
                    vel_candidate,
                    include_zdot=convective_zdot,
                    include_ad=convective_ad,
                    return_parts=False,
                )

            def dynamic_residual_only(q_candidate):
                acc, vel_loc = acc_vel_from_q(q_candidate)
                Mloc = env["route_c_demo_mass_matrix"](q_candidate)
                Dloc = env["route_c_dynamic_damping_matrix"](Mloc, mass_damping=mass_damping, identity_damping=identity_damping)
                fext_loc = env["route_c_demo_external_force_for_solve"](
                    q_candidate,
                    lam,
                    fdead_target=fdead,
                    endpoint_loads=endpoint_loads,
                    external_mode=external_mode,
                )
                cconv = convective_force_only(q_candidate, vel_loc)
                return Mloc @ acc + cconv + Dloc @ vel_loc + env["route_c_demo_internal_force"](q_candidate) - fext_loc

            newton_failed = False
            for it in range(int(newton_max_iter)):
                iter_t0 = time.perf_counter()
                t0 = time.perf_counter()
                fint, Kint, _, _ = env["_route_c_demo_internal_force_tangent_for_solve"](
                    q_new,
                    return_parts=False,
                    tangent_mode=tangent_mode,
                )
                fext, Kext = env["route_c_demo_external_force_tangent_for_solve"](
                    q_new,
                    lam,
                    fdead_target=fdead,
                    endpoint_loads=endpoint_loads,
                    external_mode=external_mode,
                )
                tangent_dt = time.perf_counter() - t0
                tangent_time += tangent_dt
                acc, vel_loc = acc_vel_from_q(q_new)
                t_mass_iter = time.perf_counter()
                Mq_iter = env["route_c_demo_mass_matrix"](q_new)
                Dq_iter = env["route_c_dynamic_damping_matrix"](Mq_iter, mass_damping=mass_damping, identity_damping=identity_damping)
                mass_time += time.perf_counter() - t_mass_iter
                if convective_inertia and convective_mode == "implicit":
                    cconv, c_z, c_ad = env["route_c_demo_convective_inertia_force"](
                        q_new,
                        vel_loc,
                        include_zdot=convective_zdot,
                        include_ad=convective_ad,
                        return_parts=True,
                    )
                elif convective_mode == "fully_fd":
                    cconv, c_z, c_ad = env["route_c_demo_convective_inertia_force"](
                        q_new,
                        vel_loc,
                        include_zdot=convective_zdot,
                        include_ad=convective_ad,
                        return_parts=True,
                    )
                elif convective_inertia:
                    cconv, c_z, c_ad = c_lagged, c_z_lagged, c_ad_lagged
                else:
                    cconv = c_z = c_ad = np.zeros_like(q)
                Rdyn = Mq_iter @ acc + cconv + Dq_iter @ vel_loc + fint - fext
                Rstatic = fint - fext
                dyn_norm = float(np.linalg.norm(Rdyn))
                quasi_norm = float(np.linalg.norm(Rstatic))
                vel_norm = float(np.linalg.norm(vel_loc))
                acc_norm = float(np.linalg.norm(acc))
                kinetic = float(0.5 * vel_loc @ (Mq_iter @ vel_loc))
                conv_norm = float(np.linalg.norm(cconv))
                conv_z_norm = float(np.linalg.norm(c_z))
                conv_ad_norm = float(np.linalg.norm(c_ad))
                history.append({
                    "step": step,
                    "iter": it,
                    "time": current_time + dt_step,
                    "lambda": float(lam),
                    "total_residual": dyn_norm,
                    "dynamic_residual": dyn_norm,
                    "static_residual": quasi_norm,
                    "quasi_residual": quasi_norm,
                    "velocity_norm": vel_norm,
                    "acceleration_norm": acc_norm,
                    "convective_norm": conv_norm,
                    "convective_z_norm": conv_z_norm,
                    "convective_ad_norm": conv_ad_norm,
                    "kinetic": kinetic,
                    "alpha": 0.0,
                    "raw_dq_norm": 0.0,
                    "used_dq_norm": 0.0,
                    "tangent_s": tangent_dt,
                    "iter_s": 0.0,
                    "dt": dt_step,
                    "retry": retry,
                })
                if verbose:
                    conv_text = f", ||c||={conv_norm:.6e}" if convective_inertia else ""
                    print(
                        f"Route C Newmark step {step:03d}/{total_steps}, retry {retry}, iter {it:02d}, "
                        f"lambda={lam:.6f}, ||Rdyn||={dyn_norm:.6e}, "
                        f"||Rstatic||={quasi_norm:.6e}, ||v||={vel_norm:.6e}, "
                        f"||a||={acc_norm:.6e}{conv_text}, dt={dt_step:.3e}, tangent={tangent_dt:.3f}s",
                        flush=True,
                    )
                if dyn_norm < tol:
                    history[-1]["iter_s"] = time.perf_counter() - iter_t0
                    break

                if convective_mode == "fully_fd":
                    Kdyn = env["route_c_centered_jacobian"](dynamic_residual_only, q_new, eps=fully_fd_eps)
                    Kdyn = Kdyn + float(regularization) * np.eye(q.size)
                else:
                    Kdyn = (
                        Kint
                        - Kext
                        + inv_beta_dt2 * Mq_iter
                        + gamma_over_beta_dt * Dq_iter
                        + float(regularization) * np.eye(q.size)
                    )
                try:
                    dq = scipy_solve(Kdyn, -Rdyn, assume_a="gen", check_finite=False)
                    solve_method = "solve"
                except Exception:
                    dq = np.linalg.lstsq(Kdyn, -Rdyn, rcond=None)[0]
                    solve_method = "lstsq"
                raw_norm = float(np.linalg.norm(dq))
                if max_step_norm is not None and raw_norm > float(max_step_norm):
                    dq *= float(max_step_norm) / raw_norm
                    solve_method += "+clip"
                used_norm = float(np.linalg.norm(dq))

                best_q = None
                best_norm = np.inf
                best_alpha = 0.0
                alpha = 1.0
                trials = 0
                while alpha >= 1e-8 and trials < int(line_search_trials):
                    trials += 1
                    q_trial = q_new + alpha * dq
                    trial_norm = float(np.linalg.norm(dynamic_residual_only(q_trial)))
                    if np.isfinite(trial_norm) and trial_norm < best_norm:
                        best_norm = trial_norm
                        best_q = q_trial
                        best_alpha = alpha
                    if np.isfinite(trial_norm) and trial_norm < dyn_norm:
                        break
                    alpha *= 0.5
                if best_q is None or best_norm >= dyn_norm:
                    newton_failed = True
                    if verbose:
                        print(
                            f"    Newmark line search failed; retry with smaller dt. "
                            f"best ||Rdyn||={best_norm:.6e}, method={solve_method}",
                            flush=True,
                        )
                    history[-1]["iter_s"] = time.perf_counter() - iter_t0
                    break
                q_new = best_q
                history[-1]["alpha"] = float(best_alpha)
                history[-1]["raw_dq_norm"] = raw_norm
                history[-1]["used_dq_norm"] = used_norm
                history[-1]["trial_dynamic_residual"] = float(best_norm)
                history[-1]["solve_method"] = solve_method
                history[-1]["iter_s"] = time.perf_counter() - iter_t0
                if verbose:
                    print(
                        f"    accept Newmark Newton alpha={best_alpha:.3e}, "
                        f"trial ||Rdyn||={best_norm:.6e}, raw ||dq||={raw_norm:.3e}, used ||dq||={used_norm:.3e}",
                        flush=True,
                    )

            if newton_failed:
                retry += 1
                adaptive_retries += 1
                continue

            acc, vel_loc = acc_vel_from_q(q_new)
            fext_now = env["route_c_demo_external_force_for_solve"](
                q_new,
                lam,
                fdead_target=fdead,
                endpoint_loads=endpoint_loads,
                external_mode=external_mode,
            )
            quasi_residual = float(np.linalg.norm(env["route_c_demo_internal_force"](q_new) - fext_now))
            dyn_residual = float(history[-1].get("dynamic_residual", 0.0)) if history else 0.0
            vel_norm = float(np.linalg.norm(vel_loc))
            acc_norm = float(np.linalg.norm(acc))
            Mq_step = env["route_c_demo_mass_matrix"](q_new)
            step_kinetic = float(0.5 * vel_loc @ (Mq_step @ vel_loc))
            excessive_growth = False
            if step > 1:
                if prev_velocity_norm > 1e-12 and vel_norm > velocity_growth_limit * max(prev_velocity_norm, 1e-12):
                    excessive_growth = True
                if prev_quasi_residual > 1e-12 and quasi_residual > static_growth_limit * max(prev_quasi_residual, 1e-12):
                    excessive_growth = True
                if prev_step_kinetic > 1e-12 and step_kinetic > kinetic_growth_limit * max(prev_step_kinetic, 1e-12):
                    excessive_growth = True
            if excessive_growth and retry < max_step_retries and dt_step > min_dt:
                if verbose:
                    print(
                        f"    reject accepted state due to growth: "
                        f"||Rstatic||={quasi_residual:.6e}, ||v||={vel_norm:.6e}, kinetic={step_kinetic:.6e}; "
                        f"retry with dt={0.5 * dt_step:.3e}",
                        flush=True,
                    )
                retry += 1
                adaptive_retries += 1
                continue

            accepted_info = (q_new, vel_loc, acc, dt_step, dyn_residual, quasi_residual, vel_norm, acc_norm, step_kinetic)
            step_converged = True
            break

        if not step_converged or accepted_info is None:
            failed_step = step
            break

        q, v, a, dt_used, accepted_dynamic_residual, quasi_residual, velocity_norm, acceleration_norm, step_kinetic = accepted_info
        raw_velocity_norm = velocity_norm
        raw_acceleration_norm = acceleration_norm
        kinetic_reset = False
        if step > ramp_steps and kinetic_damping and step_kinetic < prev_step_kinetic and prev_step_kinetic > prev_prev_step_kinetic:
            v = np.zeros_like(v)
            a = np.zeros_like(a)
            step_kinetic = 0.0
            kinetic_reset = True
            kinetic_resets += 1
        if step > ramp_steps and velocity_decay < 1.0:
            v *= velocity_decay
            a *= velocity_decay
            step_kinetic *= velocity_decay * velocity_decay
        prev_prev_step_kinetic, prev_step_kinetic = prev_step_kinetic, step_kinetic
        prev_quasi_residual = quasi_residual
        prev_velocity_norm = float(np.linalg.norm(v))
        completed_steps = step
        current_time += dt_used
        if store_every and (step % int(store_every) == 0 or step == total_steps or kinetic_reset):
            states.append({
                "step": step,
                "time": current_time,
                "lambda": float(lam),
                "q": q.copy(),
                "v": v.copy(),
                "a": a.copy(),
                "total_residual": accepted_dynamic_residual,
                "dynamic_residual": accepted_dynamic_residual,
                "static_residual": quasi_residual,
                "quasi_residual": quasi_residual,
                "velocity_norm": float(np.linalg.norm(v)),
                "raw_velocity_norm": raw_velocity_norm,
                "acceleration_norm": float(np.linalg.norm(a)),
                "raw_acceleration_norm": raw_acceleration_norm,
                "kinetic": step_kinetic,
                "kinetic_reset": kinetic_reset,
                "dt": dt_used,
            })
        if verbose:
            reset_text = ", kinetic reset" if kinetic_reset else ""
            print(
                f"Route C Newmark accepted step {step:03d}: lambda={lam:.6f}, "
                f"||Rdyn||={accepted_dynamic_residual:.6e}, ||Rstatic||={quasi_residual:.6e}, "
                f"||v||={float(np.linalg.norm(v)):.6e}, ||a||={float(np.linalg.norm(a)):.6e}, "
                f"dt={dt_used:.3e}, kinetic={step_kinetic:.6e}{reset_text}, wall={time.perf_counter() - wall0:.3f}s",
                flush=True,
            )
        if step > ramp_steps and quasi_residual < static_tol and float(np.linalg.norm(v)) < velocity_tol:
            relaxed = True
            break

    final_lambda = float(history[-1]["lambda"] if history else 0.0)
    final_fext = env["route_c_demo_external_force_for_solve"](
        q,
        final_lambda,
        fdead_target=fdead,
        endpoint_loads=endpoint_loads,
        external_mode=external_mode,
    )
    final_quasi = float(np.linalg.norm(env["route_c_demo_internal_force"](q) - final_fext))
    return {
        "q": q,
        "v": v,
        "a": a,
        "loads": endpoint_loads,
        "history": history,
        "states": states,
        "converged": failed_step is None,
        "relaxed": bool(relaxed),
        "failed_step": failed_step,
        "lambda": final_lambda,
        "total_residual": float(history[-1].get("total_residual", 0.0) if history else 0.0),
        "dynamic_residual": float(history[-1].get("dynamic_residual", 0.0) if history else 0.0),
        "static_residual": final_quasi,
        "quasi_residual": final_quasi,
        "velocity_norm": float(np.linalg.norm(v)),
        "acceleration_norm": float(np.linalg.norm(a)),
        "wall_time": time.perf_counter() - wall0,
        "tangent_time": tangent_time,
        "mass_time": mass_time,
        "dt": dt,
        "planned_steps": int(planned_steps),
        "max_total_steps": int(total_steps),
        "completed_steps": int(completed_steps),
        "kinetic_resets": int(kinetic_resets),
        "adaptive_retries": int(adaptive_retries),
        "velocity_decay": float(velocity_decay),
        "kinetic_damping": bool(kinetic_damping),
        "integrator": "newmark_adaptive",
        "newmark_beta": beta,
        "newmark_gamma": gamma,
        "convective_inertia": bool(convective_inertia),
        "convective_mode": convective_mode,
        "convective_zdot": bool(convective_zdot),
        "convective_ad": bool(convective_ad),
    }


def run_case(args: argparse.Namespace) -> dict:
    env = load_route_c_dynamic_environment()
    install_periodic_cylinder_backend(env)
    convective_inertia = bool(getattr(args, "convective_inertia", False))
    convective_mode = str(getattr(args, "convective_mode", "lagged"))
    convective_zdot = bool(getattr(args, "convective_zdot", True))
    convective_ad = bool(getattr(args, "convective_ad", True))
    fully_fd_eps = float(getattr(args, "fully_fd_eps", 1e-6))
    gravity_enabled = bool(getattr(args, "gravity_enabled", False))
    gravity = np.array([
        float(getattr(args, "gx", 0.0)),
        float(getattr(args, "gy", 0.0)),
        float(getattr(args, "gz", -9.81)),
    ], dtype=float)
    gravity_scale = float(getattr(args, "gravity_scale", 1.0))
    gravity_ramp_with_load = bool(getattr(args, "gravity_ramp_with_load", False))
    q0 = install_cylindrical_model(
        env,
        n_rods=args.n_rods,
        n_sections=args.n_sections,
        radius=args.radius,
        length=args.length,
    )
    env["ROUTE_C_GRAVITY_ENABLED"] = gravity_enabled
    env["ROUTE_C_GRAVITY"] = gravity
    env["ROUTE_C_GRAVITY_SCALE"] = gravity_scale
    env["ROUTE_C_GRAVITY_RAMP_WITH_LOAD"] = gravity_ramp_with_load
    reference_info = install_gauss_reference_internal_model(env, q0)
    loads = env["route_c_dynamic_endpoint_wrench_loads"](
        force=np.array([args.fx, args.fy, args.fz], dtype=float),
        moment=np.array([args.mx, args.my, args.mz], dtype=float),
        rod_indices=tuple(int(i) for i in args.rod_indices.split(",") if i.strip()) if args.rod_indices else (0,),
        frame=args.frame,
        wrench_is_total=not args.per_rod_wrench,
    )
    extra_specs = getattr(args, "extra_point_loads", None)
    if extra_specs:
        loads = list(loads) + make_point_loads_from_specs(
            env,
            extra_specs,
            n_sections=int(args.n_sections),
        )
    f_endpoint = env["route_c_demo_dead_load_generalized_force"](q0, loads)
    initial_internal_force_norm = float(np.linalg.norm(env["route_c_demo_internal_force"](q0)))

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    wrench_tag = (
        f"Fx{args.fx:g}_Fy{args.fy:g}_Fz{args.fz:g}_"
        f"Mx{args.mx:g}_My{args.my:g}_Mz{args.mz:g}"
    ).replace(".", "p").replace("-", "m")
    run_tag = "" if not args.run_tag else f"_{args.run_tag.replace('.', 'p').replace('-', 'm')}"
    stem = f"cylinder_{args.n_rods}rod_{args.n_sections}sec_R{args.radius:g}_L{args.length:g}_{wrench_tag}{run_tag}".replace(".", "p").replace("-", "m")

    preview_path = out_dir / f"{stem}_preview.png"
    plot_periodic_shell(
        env,
        q0,
        preview_path,
        title=f"Closed cylindrical shell preview: {args.n_rods} rods / {args.n_sections} sections",
        x_nodes=env["route_c_demo_x_nodes"](),
        rods_template=env["route_c_demo_rods_template"](),
        gauss_points=env["route_c_demo_gauss_points"](),
    )

    t0 = time.perf_counter()
    solve_kwargs = dict(
        target_lambda=args.target_lambda,
        dt=args.dt,
        ramp_steps=args.ramp_steps,
        hold_steps=args.hold_steps,
        newton_max_iter=args.newton_max_iter,
        tol=args.tol,
        static_tol=args.static_tol,
        velocity_tol=args.velocity_tol,
        regularization=args.regularization,
        mass_damping=args.mass_damping,
        identity_damping=args.identity_damping,
        max_step_norm=args.max_step_norm,
        line_search_trials=args.line_search_trials,
        store_every=args.store_every,
        max_total_steps=args.max_total_steps,
        velocity_decay=args.velocity_decay,
        kinetic_damping=args.kinetic_damping,
        external_mode="follower",
        tangent_mode=args.tangent_mode,
        convective_inertia=convective_inertia,
        convective_mode=convective_mode,
        convective_zdot=convective_zdot,
        convective_ad=convective_ad,
        fully_fd_eps=fully_fd_eps,
        verbose=args.verbose_progress,
    )
    if args.integrator == "newmark":
        result = solve_route_c_implicit_newmark_dynamics_adaptive(
            env,
            q0,
            loads,
            beta=args.newmark_beta,
            gamma=args.newmark_gamma,
            **solve_kwargs,
        )
    else:
        result = env["solve_route_c_dynamic_relaxation"](q0, loads, **solve_kwargs)
    polish = None
    q_plot = result["q"]
    if args.static_polish:
        polish = env["route_c_dynamic_static_polish"](
            result["q"],
            loads,
            lam=args.target_lambda,
            fdead_target=f_endpoint,
            max_iter=args.static_polish_max_iter,
            tol=args.static_polish_tol,
            regularization=args.regularization,
            max_step_norm=args.max_step_norm,
            external_mode="follower",
            tangent_mode=args.tangent_mode,
            verbose=args.verbose_progress,
        )
        q_plot = polish["q"]
    wall_s = time.perf_counter() - t0

    history_path = out_dir / f"{stem}_history.png"
    shape_path = out_dir / f"{stem}_shape.png"
    animation_path = out_dir / f"{stem}_dynamic.gif"
    fig, _ = env["plot_route_c_dynamic_history"](result)
    fig.savefig(history_path, dpi=180)
    plt.close(fig)
    plot_periodic_shell(
        env,
        q_plot,
        shape_path,
        title=f"Closed cylindrical shell final shape: {args.n_rods} rods / {args.n_sections} sections",
        x_nodes=env["route_c_demo_x_nodes"](),
        rods_template=env["route_c_demo_rods_template"](),
        gauss_points=env["route_c_demo_gauss_points"](),
    )
    if args.save_animation:
        save_periodic_shell_animation_gif(
            env,
            result,
            path=animation_path,
            x_nodes=env["route_c_demo_x_nodes"](),
            rods_template=env["route_c_demo_rods_template"](),
            every=args.animation_every,
            max_frames=args.animation_max_frames,
            duration_ms=args.animation_duration_ms,
            title="Route C closed cylindrical shell",
        )
    global LAST_RUN_CONTEXT
    LAST_RUN_CONTEXT = {
        "env": env,
        "result": result,
        "q0": q0,
        "q_plot": q_plot,
        "x_nodes": env["route_c_demo_x_nodes"](),
        "rods_template": env["route_c_demo_rods_template"](),
        "preview_path": preview_path,
        "history_path": history_path,
        "shape_path": shape_path,
        "animation_path": animation_path if args.save_animation else None,
        "animation_every": args.animation_every,
        "animation_max_frames": args.animation_max_frames,
        "animation_duration_ms": args.animation_duration_ms,
    }

    payload = {
        "n_rods": int(args.n_rods),
        "n_sections": int(args.n_sections),
        "radius": float(args.radius),
        "length": float(args.length),
        "closed_periodic": True,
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
        "initial_internal_force_norm": initial_internal_force_norm,
        "f_endpoint_norm": float(np.linalg.norm(f_endpoint)),
        "integrator": args.integrator,
        "convective_inertia": convective_inertia,
        "convective_mode": convective_mode,
        "convective_zdot": convective_zdot,
        "convective_ad": convective_ad,
        "fully_fd_eps": fully_fd_eps,
        "gravity_enabled": gravity_enabled,
        "gravity": gravity.tolist(),
        "gravity_scale": gravity_scale,
        "gravity_ramp_with_load": gravity_ramp_with_load,
        "target_lambda": float(args.target_lambda),
        "converged_time_steps": bool(result["converged"]),
        "relaxed_static_state": bool(result["relaxed"]),
        "failed_step": result["failed_step"],
        "lambda": float(result["lambda"]),
        "total_residual": float(result.get("total_residual", result["dynamic_residual"])),
        "dynamic_residual": float(result["dynamic_residual"]),
        "static_residual_before_polish": float(result.get("static_residual", result["quasi_residual"])),
        "final_static_residual": float(polish["residual"]) if polish is not None else float(result.get("static_residual", result["quasi_residual"])),
        "final_state_source": "static_polish" if polish is not None else "dynamic",
        "velocity_norm": float(result["velocity_norm"]),
        "acceleration_norm": None if result.get("acceleration_norm") is None else float(result["acceleration_norm"]),
        "completed_steps": int(result.get("completed_steps", 0)),
        "adaptive_retries": int(result.get("adaptive_retries", 0)),
        "history_len": len(result.get("history", [])),
        "wall_s": float(wall_s),
        "rod_endpoint_response": rod_endpoint_response(env, q_plot, q_ref=q0),
        "rod_response_history": dynamic_rod_response_history(env, result, q_ref=q0),
        "static_polish": None if polish is None else {
            "converged": bool(polish["converged"]),
            "residual": float(polish["residual"]),
            "best_residual": float(polish["best_residual"]),
            "history_len": len(polish["history"]),
            "wall_s": float(polish["wall_time"]),
        },
        "plots": {
            "preview": str(preview_path),
            "history": str(history_path),
            "shape": str(shape_path),
            "animation": str(animation_path) if args.save_animation else None,
        },
    }
    result_path = out_dir / f"{stem}_result.json"
    result_path.write_text(json.dumps(payload, indent=2))
    summary = {
        "result_json": str(result_path),
        "plots": payload["plots"],
        "initial_internal_force_norm": payload["initial_internal_force_norm"],
        "total_residual": payload["total_residual"],
        "static_residual_before_polish": payload["static_residual_before_polish"],
        "final_static_residual": payload["final_static_residual"],
        "wall_s": payload["wall_s"],
        "adaptive_retries": payload["adaptive_retries"],
    }
    print(json.dumps(payload if args.full_json else summary, indent=2))
    if args.show_plots:
        show_last_run_interactive()
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-rods", type=int, default=6)
    parser.add_argument("--n-sections", type=int, default=6)
    parser.add_argument("--radius", type=float, default=0.2)
    parser.add_argument("--length", type=float, default=1.0)
    parser.add_argument("--fx", type=float, default=0.0)
    parser.add_argument("--fy", type=float, default=0.0)
    parser.add_argument("--fz", type=float, default=-0.01)
    parser.add_argument("--mx", type=float, default=0.0)
    parser.add_argument("--my", type=float, default=0.0)
    parser.add_argument("--mz", type=float, default=0.0)
    parser.add_argument("--frame", choices=["world", "body", "base"], default="base")
    parser.add_argument("--rod-indices", default="0")
    parser.add_argument("--per-rod-wrench", action="store_true")
    parser.add_argument("--extra-point-loads", default=None, help="JSON list of extra point-load specs with rod/section/xi/frame/force/moment.")
    parser.add_argument("--target-lambda", type=float, default=1.0)
    parser.add_argument("--integrator", choices=["euler", "newmark"], default="newmark")
    parser.add_argument("--newmark-beta", type=float, default=0.25)
    parser.add_argument("--newmark-gamma", type=float, default=0.5)
    parser.add_argument("--dt", type=float, default=0.04)
    parser.add_argument("--ramp-steps", type=int, default=8)
    parser.add_argument("--hold-steps", type=int, default=8)
    parser.add_argument("--max-total-steps", type=int, default=24)
    parser.add_argument("--newton-max-iter", type=int, default=8)
    parser.add_argument("--tol", type=float, default=1e-7)
    parser.add_argument("--static-tol", type=float, default=1e-5)
    parser.add_argument("--velocity-tol", type=float, default=1e-5)
    parser.add_argument("--regularization", type=float, default=1e-8)
    parser.add_argument("--mass-damping", type=float, default=10.0)
    parser.add_argument("--identity-damping", type=float, default=0.0)
    parser.add_argument("--max-step-norm", type=float, default=0.35)
    parser.add_argument("--line-search-trials", type=int, default=8)
    parser.add_argument("--store-every", type=int, default=1)
    parser.add_argument("--velocity-decay", type=float, default=0.92)
    parser.add_argument("--kinetic-damping", action="store_true")
    parser.add_argument("--tangent-mode", choices=["full", "kmat", "material"], default="full")
    parser.add_argument("--convective-inertia", action="store_true")
    parser.add_argument("--convective-mode", choices=["lagged", "implicit", "fully_fd"], default="lagged")
    parser.add_argument("--no-convective-zdot", dest="convective_zdot", action="store_false")
    parser.add_argument("--no-convective-ad", dest="convective_ad", action="store_false")
    parser.set_defaults(convective_zdot=True, convective_ad=True)
    parser.add_argument("--fully-fd-eps", type=float, default=1e-6)
    parser.add_argument("--gravity", dest="gravity_enabled", action="store_true")
    parser.add_argument("--gx", type=float, default=0.0)
    parser.add_argument("--gy", type=float, default=0.0)
    parser.add_argument("--gz", type=float, default=-9.81)
    parser.add_argument("--gravity-scale", type=float, default=1.0)
    parser.add_argument("--gravity-ramp-with-load", action="store_true")
    parser.add_argument("--static-polish", action="store_true")
    parser.add_argument("--static-polish-max-iter", type=int, default=20)
    parser.add_argument("--static-polish-tol", type=float, default=1e-7)
    parser.add_argument("--no-animation", dest="save_animation", action="store_false")
    parser.set_defaults(save_animation=True)
    parser.add_argument("--animation-every", type=int, default=1)
    parser.add_argument("--animation-max-frames", type=int, default=24)
    parser.add_argument("--animation-duration-ms", type=int, default=120)
    parser.add_argument("--verbose-progress", action="store_true")
    parser.add_argument("--no-show-plots", dest="show_plots", action="store_false")
    parser.set_defaults(show_plots=True)
    parser.add_argument("--output-dir", default=str(PACKAGE_ROOT / "outputs"))
    parser.add_argument("--run-tag", default="")
    parser.add_argument("--full-json", action="store_true")
    args = parser.parse_args()
    run_case(args)


if __name__ == "__main__":
    main()
