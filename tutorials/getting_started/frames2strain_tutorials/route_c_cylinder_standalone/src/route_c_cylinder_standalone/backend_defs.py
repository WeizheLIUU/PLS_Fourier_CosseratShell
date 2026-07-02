"""Standalone Route C backend definitions for the closed cylindrical shell demo.

This module contains only the analytic multi-rod/multi-section Route C pieces
used by the standalone cylinder runner: PCS reconstruction, Taylor1 zeta
propagation, internal force/tangent assembly, analytic follower endpoint loads,
and the simplified implicit dynamics solvers.
"""

from __future__ import annotations

import time
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm, solve as scipy_solve


@dataclass
class PointLoad:
    """Local point/wrench load container used by the standalone demo."""

    rod: int
    section: int
    xi: float = 1.0
    frame: str = "world"
    wrench: object = None
    force: object = (0.0, 0.0, 0.0)
    moment: object = (0.0, 0.0, 0.0)

    def __post_init__(self):
        self.rod = int(self.rod)
        self.section = int(self.section)
        self.xi = float(self.xi)
        self.frame = str(self.frame).lower()
        if self.frame == "local":
            self.frame = "body"
        if self.frame in ("rod", "rod_base"):
            self.frame = "base"
        if self.frame not in ("world", "body", "base"):
            raise ValueError("PointLoad.frame must be 'world', 'body/local', or 'base/rod_base'.")
        if self.wrench is not None:
            w = np.asarray(self.wrench, dtype=float).reshape(6)
            self.moment = w[:3]
            self.force = w[3:]
            self.wrench = w
        else:
            self.force = np.asarray(self.force, dtype=float).reshape(3)
            self.moment = np.asarray(self.moment, dtype=float).reshape(3)
            self.wrench = np.hstack([self.moment, self.force])

def hat(v):
    """三维向量 v -> so(3) 反对称矩阵。"""
    v = np.asarray(v, dtype=float).reshape(3)
    return np.array([
        [0.0, -v[2], v[1]],
        [v[2], 0.0, -v[0]],
        [-v[1], v[0], 0.0],
    ])

def se3_hat(xi):
    """六维 strain xi=[kappa, Gamma] -> se(3) 矩阵。"""
    xi = np.asarray(xi, dtype=float).reshape(6)
    kappa = xi[:3]
    Gamma = xi[3:]

    Xi = np.zeros((4, 4))
    Xi[:3, :3] = hat(kappa)
    Xi[:3, 3] = Gamma
    return Xi

def se3_exp_from_xi(xi, x):
    """直接用矩阵指数计算 exp(x * hat(xi))。"""
    return expm(x * se3_hat(xi))

def make_transform(R, r):
    """由 R 和 r 组装齐次变换 g。"""
    g = np.eye(4)
    g[:3, :3] = np.asarray(R, dtype=float).reshape(3, 3)
    g[:3, 3] = np.asarray(r, dtype=float).reshape(3)
    return g

def vee(W):
    """so(3) 反对称矩阵 -> 三维向量。"""
    return np.array([W[2, 1], W[0, 2], W[1, 0]], dtype=float)

def so3_exp(w):
    """Rodrigues 公式，返回 Exp(hat(w))。"""
    w = np.asarray(w, dtype=float).reshape(3)
    th = np.linalg.norm(w)
    W = hat(w)
    if th < 1e-10:
        return np.eye(3) + W + 0.5 * W @ W
    A = np.sin(th) / th
    B = (1.0 - np.cos(th)) / (th * th)
    return np.eye(3) + A * W + B * W @ W

def so3_log(R):
    """返回 Log(R) 的 vee 向量。"""
    R = np.asarray(R, dtype=float).reshape(3, 3)
    c = 0.5 * (np.trace(R) - 1.0)
    c = float(np.clip(c, -1.0, 1.0))
    th = np.arccos(c)
    if th < 1e-10:
        return vee(0.5 * (R - R.T))
    return vee(th / (2.0 * np.sin(th)) * (R - R.T))

def so3_right_jacobian(w):
    """J_r(w), 满足 Exp(w)^T dExp(w)=hat(J_r(w) dw)。"""
    w = np.asarray(w, dtype=float).reshape(3)
    th = np.linalg.norm(w)
    W = hat(w)
    if th < 1e-10:
        return np.eye(3) - 0.5 * W + (1.0 / 6.0) * W @ W
    A = (1.0 - np.cos(th)) / (th * th)
    B = (th - np.sin(th)) / (th**3)
    return np.eye(3) - A * W + B * W @ W

def so3_right_jacobian_inv(w):
    """J_r(w) 的逆。"""
    w = np.asarray(w, dtype=float).reshape(3)
    th = np.linalg.norm(w)
    W = hat(w)
    if th < 1e-10:
        return np.eye(3) + 0.5 * W + (1.0 / 12.0) * W @ W
    c = np.cos(th)
    s = np.sin(th)
    coef = 1.0 / (th * th) - (1.0 + c) / (2.0 * th * s)
    return np.eye(3) + 0.5 * W + coef * W @ W

def make_H_6parameter_physical(E, nu, t, alpha_s=5.0 / 6.0, alpha_t=0.70):
    G = E / (2.0 * (1.0 + nu))
    C = E * t / (1.0 - nu * nu)
    D = E * t**3 / (12.0 * (1.0 - nu * nu))
    K_m = C * np.diag([1.0, 1.0, 0.5 * (1.0 - nu), alpha_t * 0.5 * (1.0 - nu)])
    K_m[0, 1] = K_m[1, 0] = C * nu
    K_b = D * np.diag([1.0, 1.0, 0.5 * (1.0 - nu), alpha_t * 0.5 * (1.0 - nu)])
    K_b[0, 1] = K_b[1, 0] = D * nu
    K_s = alpha_s * G * t * np.eye(2)
    K_d = alpha_t * D * (1.0 - nu) * np.eye(2)

    M_m = np.zeros((4, 12))
    M_m[0, 3] = 1.0
    M_m[1, 10] = 1.0
    M_m[2, 4] = 1.0
    M_m[2, 9] = 1.0
    M_m[3, 4] = 1.0
    M_m[3, 9] = -1.0

    M_b = np.zeros((4, 12))
    M_b[0, 1] = -1.0
    M_b[1, 6] = 1.0
    M_b[2, 0] = 1.0
    M_b[2, 7] = -1.0
    M_b[3, 0] = 1.0
    M_b[3, 7] = 1.0

    M_s = np.zeros((2, 12))
    M_s[0, 5] = 1.0
    M_s[1, 11] = 1.0
    M_d = np.zeros((2, 12))
    M_d[0, 2] = 1.0
    M_d[1, 8] = 1.0

    H = M_m.T @ K_m @ M_m + M_b.T @ K_b @ M_b + M_s.T @ K_s @ M_s + M_d.T @ K_d @ M_d
    return 0.5 * (H + H.T)

def ad_se3(xi):
    xi = np.asarray(xi, dtype=float).reshape(6)
    w = xi[:3]
    v = xi[3:]
    A = np.zeros((6, 6))
    A[:3, :3] = hat(w)
    A[3:, :3] = hat(v)
    A[3:, 3:] = hat(w)
    return A

def right_jacobian_se3(xi):
    """SE(3) right Jacobian by the convergent Bernoulli/ad series used in the Python example."""
    xi = np.asarray(xi, dtype=float).reshape(6)
    A = ad_se3(xi)
    J = np.eye(6)
    term = np.eye(6)
    sign = -1.0
    fact = 1.0
    for n in range(1, 13):
        term = term @ A
        fact *= n + 1
        J += sign * term / fact
        sign *= -1.0
    return J

def d_right_jacobian_so3(w, dw):
    """Directional derivative D J_r(w)[dw]."""
    w = np.asarray(w, dtype=float).reshape(3)
    dw = np.asarray(dw, dtype=float).reshape(3)
    W = hat(w)
    dW = hat(dw)
    th = np.linalg.norm(w)
    if th < 1e-8:
        return -0.5 * dW + (1.0 / 6.0) * (W @ dW + dW @ W)
    c = np.cos(th)
    s = np.sin(th)
    dth = float(w @ dw) / th
    A = (1.0 - c) / (th * th)
    B = (th - s) / (th**3)
    dA_dth = (th * s - 2.0 * (1.0 - c)) / (th**3)
    dB_dth = (th * (1.0 - c) - 3.0 * (th - s)) / (th**4)
    dA = dA_dth * dth
    dB = dB_dth * dth
    return -dA * W - A * dW + dB * (W @ W) + B * (W @ dW + dW @ W)

def d_right_jacobian_inv_so3(w, dw):
    """Directional derivative D J_r(w)^{-1}[dw]."""
    w = np.asarray(w, dtype=float).reshape(3)
    dw = np.asarray(dw, dtype=float).reshape(3)
    W = hat(w)
    dW = hat(dw)
    th = np.linalg.norm(w)
    if th < 1e-8:
        return 0.5 * dW + (1.0 / 12.0) * (W @ dW + dW @ W)
    c = np.cos(th)
    s = np.sin(th)
    dth = float(w @ dw) / th
    coef = 1.0 / (th * th) - (1.0 + c) / (2.0 * th * s)
    num = 1.0 + c
    den = 2.0 * th * s
    dnum = -s
    dden = 2.0 * (s + th * c)
    dg = (dnum * den - num * dden) / (den * den)
    dcoef_dth = -2.0 / (th**3) - dg
    dcoef = dcoef_dth * dth
    return 0.5 * dW + dcoef * (W @ W) + coef * (W @ dW + dW @ W)

def route_c_multisection_nodes(n_sections, L_value=None):
    """Uniform section nodes on [0, L]."""
    L_total = L if L_value is None else float(L_value)
    return np.linspace(0.0, L_total, int(n_sections) + 1)

def route_c_multisection_count(x_nodes):
    x_nodes = np.asarray(x_nodes, dtype=float).reshape(-1)
    if x_nodes.size < 2:
        raise ValueError("x_nodes must contain at least two nodes.")
    if np.any(np.diff(x_nodes) <= 0.0):
        raise ValueError("x_nodes must be strictly increasing.")
    return x_nodes.size - 1

def route_c_multisection_infer_n_rods(q, x_nodes, n_rods=None, rods_template=None):
    """Infer/check the rod count encoded in q."""
    q = np.asarray(q, dtype=float).reshape(-1)
    n_sections = route_c_multisection_count(x_nodes)
    block = n_sections * 6
    if q.size % block != 0:
        raise ValueError(f"q size {q.size} is not divisible by 6*Ns={block}.")
    inferred = q.size // block
    if n_rods is None:
        n_rods = inferred
    n_rods = int(n_rods)
    if inferred != n_rods:
        raise ValueError(f"q encodes {inferred} rods, but n_rods={n_rods}.")
    if rods_template is not None and len(rods_template) < n_rods:
        raise ValueError(f"rods_template has {len(rods_template)} rods, expected at least {n_rods}.")
    if n_rods < 2:
        raise ValueError("Route C shell strips need at least two rods.")
    return n_rods

def pack_q_multisection_from_rods(rods_template, n_sections):
    """Repeat each rod's current xi into all sections."""
    n_sections = int(n_sections)
    q_sections = np.zeros((len(rods_template), n_sections, 6))
    for a, rod in enumerate(rods_template):
        q_sections[a, :, :] = np.asarray(rod["xi"], dtype=float).reshape(6)
    return q_sections.reshape(-1)

def unpack_q_multisection(q, x_nodes, n_rods=None, rods_template=None):
    """Return q as an array with shape (n_rods, Ns, 6)."""
    q = np.asarray(q, dtype=float).reshape(-1)
    n_sections = route_c_multisection_count(x_nodes)
    n_rods = route_c_multisection_infer_n_rods(q, x_nodes, n_rods=n_rods, rods_template=rods_template)
    return q.reshape(n_rods, n_sections, 6)

def route_c_multisection_dof_index(rod_index, section_index, component, x_nodes):
    n_sections = route_c_multisection_count(x_nodes)
    return (int(rod_index) * n_sections + int(section_index)) * 6 + int(component)

def route_c_multisection_find_section(x_query, x_nodes):
    """Find section k and local coordinate s for a global X1 coordinate."""
    x_nodes = np.asarray(x_nodes, dtype=float).reshape(-1)
    x = float(x_query)
    tol = 1e-12 * max(1.0, abs(x_nodes[-1] - x_nodes[0]))
    if x < x_nodes[0] - tol or x > x_nodes[-1] + tol:
        raise ValueError(f"x={x} is outside [{x_nodes[0]}, {x_nodes[-1]}].")
    if x >= x_nodes[-1] - tol:
        k = x_nodes.size - 2
    else:
        k = int(np.searchsorted(x_nodes, x, side="right") - 1)
        k = max(0, min(k, x_nodes.size - 2))
    return k, x - x_nodes[k]

def route_c_multisection_rod_start_poses(q, x_nodes, rods_template=None, n_rods=None):
    """Recursively compute every rod section start/end transform."""
    rods_template = rods if rods_template is None else rods_template
    q_sections = unpack_q_multisection(q, x_nodes, n_rods=n_rods, rods_template=rods_template)
    n_rods, n_sections, _ = q_sections.shape
    starts = [[None for _ in range(n_sections)] for _ in range(n_rods)]
    ends = [[None for _ in range(n_sections)] for _ in range(n_rods)]

    for a in range(n_rods):
        g_start = np.asarray(rods_template[a]["g_b"], dtype=float).reshape(4, 4).copy()
        for k in range(n_sections):
            Lk = float(x_nodes[k + 1] - x_nodes[k])
            starts[a][k] = g_start.copy()
            g_end = g_start @ se3_exp_from_xi(q_sections[a, k], Lk)
            ends[a][k] = g_end.copy()
            g_start = g_end
    return starts, ends

def route_c_multisection_make_assembly_cache(q, x_nodes, rods_template=None, n_rods=None):
    """Per-q cache reused inside one multi-section internal assembly."""
    rods_template = rods if rods_template is None else rods_template
    q = np.asarray(q, dtype=float).reshape(-1)
    x_nodes = np.asarray(x_nodes, dtype=float).reshape(-1)
    q_sections = unpack_q_multisection(q, x_nodes, n_rods=n_rods, rods_template=rods_template)
    n_rods, n_sections, _ = q_sections.shape
    pose_starts, pose_ends = route_c_multisection_rod_start_poses(
        q, x_nodes, rods_template=rods_template, n_rods=n_rods
    )
    return {
        "q_sections": q_sections,
        "n_rods": n_rods,
        "n_sections": n_sections,
        "rod_pose_starts": pose_starts,
        "rod_pose_ends": pose_ends,
        "taylor1_second_traces": {},
        "exact_zeta_traces": {},
    }

def route_c_multisection_rod_state_at_x(q, x_query, rod_index, x_nodes, rods_template=None, starts=None, q_sections=None):
    """Rod state at global x for a multi-section PCS rod."""
    rods_template = rods if rods_template is None else rods_template
    if q_sections is None:
        q_sections = unpack_q_multisection(q, x_nodes, rods_template=rods_template)
    k, s = route_c_multisection_find_section(x_query, x_nodes)
    if starts is None:
        starts, _ = route_c_multisection_rod_start_poses(q, x_nodes, rods_template=rods_template)
    a = int(rod_index)
    g = starts[a][k] @ se3_exp_from_xi(q_sections[a, k], s)
    return {
        "rod": a,
        "section": k,
        "s": s,
        "g": g,
        "R": g[:3, :3],
        "r": g[:3, 3],
        "xi": q_sections[a, k],
    }

def route_c_multisection_strip_width(rods_template, strip_index, default_width=None):
    """Reference width of one transverse strip between adjacent rod bases."""
    rods_template = rods if rods_template is None else rods_template
    strip = int(strip_index)
    if strip < 0 or strip + 1 >= len(rods_template):
        raise ValueError(f"strip_index={strip} is outside [0, {len(rods_template) - 2}].")
    r0 = np.asarray(rods_template[strip]["g_b"], dtype=float)[:3, 3]
    r1 = np.asarray(rods_template[strip + 1]["g_b"], dtype=float)[:3, 3]
    width = float(np.linalg.norm(r1 - r0))
    if width <= 0.0:
        if default_width is None:
            raise ValueError("Adjacent rod bases have zero strip width.")
        width = float(default_width)
    return width

def route_c_multisection_strip_widths(rods_template, n_rods=None):
    rods_template = rods if rods_template is None else rods_template
    n = len(rods_template) if n_rods is None else int(n_rods)
    return np.array([route_c_multisection_strip_width(rods_template, s) for s in range(n - 1)], dtype=float)

def route_c_multisection_shell_state_at_xy(q, x_query, y_query, x_nodes, strip_index=0, rods_template=None, assembly_cache=None):
    """Current shell configuration for one strip between rods strip_index and strip_index+1."""
    rods_template = rods if rods_template is None else rods_template
    if assembly_cache is None:
        n_rods = route_c_multisection_infer_n_rods(q, x_nodes, rods_template=rods_template)
        starts, _ = route_c_multisection_rod_start_poses(q, x_nodes, rods_template=rods_template, n_rods=n_rods)
        q_sections = None
    else:
        n_rods = assembly_cache["n_rods"]
        starts = assembly_cache["rod_pose_starts"]
        q_sections = assembly_cache["q_sections"]
    strip = int(strip_index)
    if strip < 0 or strip >= n_rods - 1:
        raise ValueError(f"strip_index={strip} is outside [0, {n_rods - 2}].")

    state_cache = None if assembly_cache is None else assembly_cache.setdefault("rod_state_at_x", {})

    def _rod_state_cached(rod_idx):
        if state_cache is None:
            return route_c_multisection_rod_state_at_x(
                q, x_query, rod_idx, x_nodes, rods_template=rods_template, starts=starts, q_sections=q_sections
            )
        key = (int(rod_idx), float(x_query))
        if key not in state_cache:
            state_cache[key] = route_c_multisection_rod_state_at_x(
                q, x_query, rod_idx, x_nodes, rods_template=rods_template, starts=starts, q_sections=q_sections
            )
        return state_cache[key]

    st0 = _rod_state_cached(strip)
    st1 = _rod_state_cached(strip + 1)
    if st0["section"] != st1["section"]:
        raise RuntimeError("Boundary rods must use aligned sections.")

    h_strip = route_c_multisection_strip_width(rods_template, strip)
    lam = float(y_query) / h_strip
    theta = so3_log(st0["R"].T @ st1["R"])
    R = st0["R"] @ so3_exp(lam * theta)
    r = (1.0 - lam) * st0["r"] + lam * st1["r"]
    g = make_transform(R, r)
    return {
        "strip_index": strip,
        "rod_pair": (strip, strip + 1),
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

def route_c_multisection_shell_strain_at_xy(q, x_query, y_query, x_nodes, strip_index=0, rods_template=None, assembly_cache=None):
    """Analytic PCS shell strain inside the active section and strip."""
    state = route_c_multisection_shell_state_at_xy(
        q, x_query, y_query, x_nodes, strip_index=strip_index, rods_template=rods_template, assembly_cache=assembly_cache
    )
    R = state["R"]
    lam = state["lambda"]
    st0 = state["rod0_state"]
    st1 = state["rod1_state"]
    R0, R1 = st0["R"], st1["R"]
    r0, r1 = st0["r"], st1["r"]
    xi0 = st0["xi"]
    xi1 = st1["xi"]
    k0, G0 = xi0[:3], xi0[3:]
    k1, G1 = xi1[:3], xi1[3:]

    A = R0.T @ R1
    theta = so3_log(A)
    Srot = so3_exp(lam * theta)
    theta_s = so3_right_jacobian_inv(theta) @ (k1 - A.T @ k0)

    kappa_1 = Srot.T @ k0 + so3_right_jacobian(lam * theta) @ (lam * theta_s)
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

def make_multisection_gauss_points_2x2(x_nodes, n_rods=2, h_value=None):
    """2x2 Gauss points in every strip and every longitudinal section."""
    n_rods = int(n_rods)
    if h_value is None:
        h_values = np.full(n_rods - 1, float(h))
    else:
        h_arr = np.asarray(h_value, dtype=float).reshape(-1)
        h_values = np.full(n_rods - 1, float(h_arr[0])) if h_arr.size == 1 else h_arr
    if h_values.size != n_rods - 1:
        raise ValueError("h_value must be scalar or contain one width per strip.")
    x_nodes = np.asarray(x_nodes, dtype=float).reshape(-1)
    abscissae = np.array([-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)])
    points = []
    for strip in range(n_rods - 1):
        h_local = float(h_values[strip])
        for k in range(route_c_multisection_count(x_nodes)):
            Lk = float(x_nodes[k + 1] - x_nodes[k])
            for s_hat in abscissae:
                for t_hat in abscissae:
                    s = 0.5 * Lk * (1.0 + s_hat)
                    y = 0.5 * h_local * (1.0 + t_hat)
                    points.append({
                        "strip_index": strip,
                        "rod_pair": (strip, strip + 1),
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

def route_c_multisection_Xi_at_gauss(q, gp, x_nodes, rods_template=None, assembly_cache=None):
    return route_c_multisection_shell_strain_at_xy(
        q,
        gp["x"],
        gp["y"],
        x_nodes,
        strip_index=gp.get("strip_index", 0),
        rods_template=rods_template,
        assembly_cache=assembly_cache,
    )["Xi"]

def route_c_multisection_rod_zeta_trace_exact(q, rod_index, x_nodes):
    """Exact section start/end zeta sensitivities for one PCS rod."""
    q = np.asarray(q, dtype=float).reshape(-1)
    q_sections = unpack_q_multisection(q, x_nodes)
    n_rods, n_sections, _ = q_sections.shape
    a = int(rod_index)
    if a < 0 or a >= n_rods:
        raise ValueError(f"rod_index={a} is outside [0, {n_rods - 1}].")
    zeta_start = np.zeros((q.size, 6))
    starts = []
    ends = []

    for k in range(n_sections):
        starts.append(zeta_start.copy())
        Lk = float(x_nodes[k + 1] - x_nodes[k])
        xi = q_sections[a, k]
        A = ad_se3(xi)
        dxi = _route_c_multisection_dxi_rows(a, k, q.size, x_nodes)
        P = expm(-Lk * A)
        Jloc = Lk * right_jacobian_se3(Lk * xi)
        zeta_end = zeta_start @ P.T + dxi @ Jloc.T
        ends.append(zeta_end.copy())
        zeta_start = zeta_end
    return starts, ends

def route_c_multisection_rod_zeta_exact(q, x_query, rod_index, x_nodes, trace_starts=None, q_sections=None):
    """Exact zeta_i(s) rows for all generalized dofs at one rod point."""
    q = np.asarray(q, dtype=float).reshape(-1)
    if q_sections is None:
        q_sections = unpack_q_multisection(q, x_nodes)
    k, s = route_c_multisection_find_section(x_query, x_nodes)
    if trace_starts is None:
        starts, _ = route_c_multisection_rod_zeta_trace_exact(q, rod_index, x_nodes)
    else:
        starts = trace_starts
    a = int(rod_index)
    xi = q_sections[a, k]
    A = ad_se3(xi)
    dxi = _route_c_multisection_dxi_rows(a, k, q.size, x_nodes)
    P = expm(-s * A)
    Jloc = s * right_jacobian_se3(s * xi)
    zeta = starts[k] @ P.T + dxi @ Jloc.T
    dzeta_ds = dxi - zeta @ A.T
    return {
        "rod": a,
        "section": k,
        "s": s,
        "zeta_start": starts[k],
        "zeta": zeta,
        "dzeta_ds": dzeta_ds,
    }

def route_c_multisection_jacobian_Xi_analytic(q, gp, x_nodes, rods_template=None, assembly_cache=None):
    """Analytic Bpcs=dXiPCS/dq for multi-rod/multi-section PCS reconstruction."""
    q = np.asarray(q, dtype=float).reshape(-1)
    state = route_c_multisection_shell_strain_at_xy(
        q,
        gp["x"],
        gp["y"],
        x_nodes,
        strip_index=gp.get("strip_index", 0),
        rods_template=rods_template,
        assembly_cache=assembly_cache,
    )
    lam = float(state["lambda"])
    section = int(state["section"])
    rod_left, rod_right = state["rod_pair"]
    st0 = state["rod0_state"]
    st1 = state["rod1_state"]
    R0, R1 = st0["R"], st1["R"]
    r0, r1 = st0["r"], st1["r"]
    xi0, xi1 = st0["xi"], st1["xi"]
    k0, G0 = xi0[:3], xi0[3:]
    k1, G1 = xi1[:3], xi1[3:]

    if assembly_cache is None:
        z0 = route_c_multisection_rod_zeta_exact(q, gp["x"], rod_left, x_nodes)["zeta"]
        z1 = route_c_multisection_rod_zeta_exact(q, gp["x"], rod_right, x_nodes)["zeta"]
    else:
        exact_traces = assembly_cache["exact_zeta_traces"]
        if rod_left not in exact_traces:
            exact_traces[rod_left] = route_c_multisection_rod_zeta_trace_exact(q, rod_left, x_nodes)
        if rod_right not in exact_traces:
            exact_traces[rod_right] = route_c_multisection_rod_zeta_trace_exact(q, rod_right, x_nodes)
        z0 = route_c_multisection_rod_zeta_exact(
            q, gp["x"], rod_left, x_nodes, trace_starts=exact_traces[rod_left][0], q_sections=assembly_cache["q_sections"]
        )["zeta"]
        z1 = route_c_multisection_rod_zeta_exact(
            q, gp["x"], rod_right, x_nodes, trace_starts=exact_traces[rod_right][0], q_sections=assembly_cache["q_sections"]
        )["zeta"]
    dxi0_rows = _route_c_multisection_dxi_rows(rod_left, section, q.size, x_nodes)
    dxi1_rows = _route_c_multisection_dxi_rows(rod_right, section, q.size, x_nodes)

    C = R0.T @ R1
    theta = so3_log(C)
    Arot = so3_exp(lam * theta)
    At = Arot.T
    P = so3_right_jacobian_inv(theta)
    Jlam = so3_right_jacobian(lam * theta)
    rel_kappa = k1 - C.T @ k0
    rel_kappa_theta = P @ rel_kappa
    m = (1.0 - lam) * G0 + lam * (C @ G1)
    h_strip = float(state["h_strip"])
    n = R0.T @ (r1 - r0) / h_strip
    R0t_dr = R0.T @ (r1 - r0)

    B = np.zeros((12, q.size))
    active = route_c_multisection_active_dofs_for_rods((rod_left, rod_right), route_c_multisection_count(x_nodes))
    for j in active:
        omega0, rho0 = z0[j, :3], z0[j, 3:]
        omega1, rho1 = z1[j, :3], z1[j, 3:]
        dxi0 = dxi0_rows[j]
        dxi1 = dxi1_rows[j]
        dk0, dG0 = dxi0[:3], dxi0[3:]
        dk1, dG1 = dxi1[:3], dxi1[3:]

        c = omega1 - C.T @ omega0
        dtheta = P @ c
        eta = Jlam @ (lam * dtheta)
        dP = d_right_jacobian_inv_so3(theta, dtheta)
        dJlam = d_right_jacobian_so3(lam * theta, lam * dtheta)
        d_rel_kappa = dk1 + _route_c_cross3(c, C.T @ k0) - C.T @ dk0

        delta_kappa_1 = (
            -_route_c_cross3(eta, At @ k0)
            + At @ dk0
            + lam * (dJlam @ rel_kappa_theta + Jlam @ (dP @ rel_kappa + P @ d_rel_kappa))
        )

        dm = (1.0 - lam) * dG0 + lam * (C @ _route_c_cross3(c, G1) + C @ dG1)
        delta_Gamma_1 = -_route_c_cross3(eta, At @ m) + At @ dm
        delta_kappa_2 = dtheta / h_strip
        dn = (-_route_c_cross3(omega0, R0t_dr) + C @ rho1 - rho0) / h_strip
        delta_Gamma_2 = -_route_c_cross3(eta, At @ n) + At @ dn

        B[:, j] = np.r_[delta_kappa_1, delta_Gamma_1, delta_kappa_2, delta_Gamma_2]
    return B

def _route_c_multisection_dxi_rows(rod_index, section_index, q_size, x_nodes):
    """Rows mapping each generalized dof to local delta xi in one rod section."""
    rows = np.zeros((q_size, 6))
    n_sections = route_c_multisection_count(x_nodes)
    base = (int(rod_index) * n_sections + int(section_index)) * 6
    rows[base:base + 6, :] = np.eye(6)
    return rows

def route_c_multisection_rod_zeta_trace_taylor1(q, rod_index, x_nodes):
    """Section start/end zeta sensitivities for one boundary rod using Taylor1 propagation."""
    q = np.asarray(q, dtype=float).reshape(-1)
    q_sections = unpack_q_multisection(q, x_nodes)
    n_rods, n_sections, _ = q_sections.shape
    a = int(rod_index)
    if a < 0 or a >= n_rods:
        raise ValueError(f"rod_index={a} is outside [0, {n_rods - 1}].")
    eye6 = np.eye(6)
    zeta_start = np.zeros((q.size, 6))
    starts = []
    ends = []

    for k in range(n_sections):
        starts.append(zeta_start.copy())
        Lk = float(x_nodes[k + 1] - x_nodes[k])
        A = ad_se3(q_sections[a, k])
        dxi = _route_c_multisection_dxi_rows(a, k, q.size, x_nodes)
        M = eye6 - Lk * A
        N = Lk * eye6 - 0.5 * Lk * Lk * A
        zeta_end = zeta_start @ M.T + dxi @ N.T
        ends.append(zeta_end.copy())
        zeta_start = zeta_end
    return starts, ends

def route_c_multisection_rod_zeta_taylor1(q, x_query, rod_index, x_nodes):
    """zeta_i(s) and dzeta_i/ds rows for all generalized dofs at one rod point."""
    q = np.asarray(q, dtype=float).reshape(-1)
    q_sections = unpack_q_multisection(q, x_nodes)
    k, s = route_c_multisection_find_section(x_query, x_nodes)
    starts, _ = route_c_multisection_rod_zeta_trace_taylor1(q, rod_index, x_nodes)
    a = int(rod_index)
    zeta_start = starts[k]
    A = ad_se3(q_sections[a, k])
    dxi = _route_c_multisection_dxi_rows(a, k, q.size, x_nodes)
    eye6 = np.eye(6)
    M = eye6 - s * A
    N = s * eye6 - 0.5 * s * s * A
    zeta = zeta_start @ M.T + dxi @ N.T
    # Differentiate the truncated Taylor1 field itself.  For Ns=1 and
    # zeta_start=0 this reproduces the single-section Taylor1 formula exactly:
    # dzeta/ds = dxi - s ad_xi dxi.
    dzeta_ds = -zeta_start @ A.T + dxi - s * (dxi @ A.T)
    return {
        "rod": a,
        "section": k,
        "s": s,
        "zeta_start": zeta_start,
        "zeta": zeta,
        "dzeta_ds": dzeta_ds,
    }

def _route_c_multisection_ad_basis():
    if "_ROUTE_C_AD_BASIS" not in globals():
        _ROUTE_C_AD_BASIS = []
        for c in range(6):
            e = np.zeros(6)
            e[c] = 1.0
            _ROUTE_C_AD_BASIS.append(ad_se3(e))
        globals()["_ROUTE_C_AD_BASIS"] = _ROUTE_C_AD_BASIS
    return globals()["_ROUTE_C_AD_BASIS"]

def _route_c_multisection_dA_list_for_section(rod_index, section_index, q_size, x_nodes):
    """Derivative of ad(xi_{rod,section}) with respect to every generalized dof."""
    zero = np.zeros((6, 6))
    out = [zero] * int(q_size)
    n_sections = route_c_multisection_count(x_nodes)
    base = (int(rod_index) * n_sections + int(section_index)) * 6
    basis = _route_c_multisection_ad_basis()
    for c in range(6):
        out[base + c] = basis[c]
    return out

def _route_c_multisection_section_dof_indices(rod_index, section_index, x_nodes):
    n_sections = route_c_multisection_count(x_nodes)
    base = (int(rod_index) * n_sections + int(section_index)) * 6
    return np.arange(base, base + 6, dtype=int)

def route_c_multisection_rod_zeta_taylor1_second_trace(q, rod_index, x_nodes):
    """Taylor1 zeta start/end plus Z_ij=start/end sensitivities for one rod."""
    q = np.asarray(q, dtype=float).reshape(-1)
    q_sections = unpack_q_multisection(q, x_nodes)
    n_rods, n_sections, _ = q_sections.shape
    a = int(rod_index)
    if a < 0 or a >= n_rods:
        raise ValueError(f"rod_index={a} is outside [0, {n_rods - 1}].")

    eye6 = np.eye(6)
    zeta_start = np.zeros((q.size, 6))
    Z_start = np.zeros((q.size, q.size, 6))
    zeta_starts = []
    zeta_ends = []
    Z_starts = []
    Z_ends = []

    for k in range(n_sections):
        zeta_starts.append(zeta_start.copy())
        Z_starts.append(Z_start.copy())
        Lk = float(x_nodes[k + 1] - x_nodes[k])
        A = ad_se3(q_sections[a, k])
        dxi = _route_c_multisection_dxi_rows(a, k, q.size, x_nodes)
        dA = _route_c_multisection_dA_list_for_section(a, k, q.size, x_nodes)
        M = eye6 - Lk * A
        N = Lk * eye6 - 0.5 * Lk * Lk * A
        zeta_end = zeta_start @ M.T + dxi @ N.T
        Z_end = _route_c_matmul_last6(Z_start, M.T)
        for local_c, j in enumerate(_route_c_multisection_section_dof_indices(a, k, x_nodes)):
            dAj = dA[j]
            dM = -Lk * dAj
            dN = -0.5 * Lk * Lk * dAj
            Z_end[:, j, :] += zeta_start @ dM.T + dxi @ dN.T
        zeta_ends.append(zeta_end.copy())
        Z_ends.append(Z_end.copy())
        zeta_start = zeta_end
        Z_start = Z_end

    return zeta_starts, zeta_ends, Z_starts, Z_ends

def route_c_multisection_rod_zeta_taylor1_second(q, x_query, rod_index, x_nodes, second_trace=None, q_sections=None):
    """Taylor1 zeta_i, dzeta_i/ds, Z_ij and dZ_ij/ds at one rod point."""
    q = np.asarray(q, dtype=float).reshape(-1)
    if q_sections is None:
        q_sections = unpack_q_multisection(q, x_nodes)
    k, s = route_c_multisection_find_section(x_query, x_nodes)
    if second_trace is None:
        zeta_starts, _, Z_starts, _ = route_c_multisection_rod_zeta_taylor1_second_trace(q, rod_index, x_nodes)
    else:
        zeta_starts, _, Z_starts, _ = second_trace
    a = int(rod_index)
    zeta_start = zeta_starts[k]
    Z_start = Z_starts[k]
    A = ad_se3(q_sections[a, k])
    dxi = _route_c_multisection_dxi_rows(a, k, q.size, x_nodes)
    dA = _route_c_multisection_dA_list_for_section(a, k, q.size, x_nodes)
    eye6 = np.eye(6)
    M = eye6 - s * A
    N = s * eye6 - 0.5 * s * s * A
    zeta = zeta_start @ M.T + dxi @ N.T
    dzeta_ds = -zeta_start @ A.T + dxi - s * (dxi @ A.T)

    Z = _route_c_matmul_last6(Z_start, M.T)
    dZ_ds = _route_c_matmul_last6(Z_start, -A.T)
    for local_c, j in enumerate(_route_c_multisection_section_dof_indices(a, k, x_nodes)):
        dAj = dA[j]
        dM = -s * dAj
        dN = -0.5 * s * s * dAj
        Z[:, j, :] += zeta_start @ dM.T + dxi @ dN.T
        dZ_ds[:, j, :] += -zeta_start @ dAj.T - s * (dxi @ dAj.T)

    return {
        "rod": a,
        "section": k,
        "s": s,
        "zeta_start": zeta_start,
        "zeta": zeta,
        "dzeta_ds": dzeta_ds,
        "Z": Z,
        "dZ_ds": dZ_ds,
    }

def route_c_multisection_zeta_taylor1_cache(q, gp, x_nodes, rods_template=None, xi0_shell=None, assembly_cache=None, need_Bpcs=True):
    """Gauss-point Route C cache with continuous multi-section zeta propagation."""
    q = np.asarray(q, dtype=float).reshape(-1)
    strip = int(gp.get("strip_index", 0))
    state = route_c_multisection_shell_strain_at_xy(
        q, gp["x"], gp["y"], x_nodes, strip_index=strip, rods_template=rods_template, assembly_cache=assembly_cache
    )
    lam = float(state["lambda"])
    rod_left, rod_right = state["rod_pair"]
    xi_pcs = state["Xi"]
    xi_ref = Xi0 if xi0_shell is None else np.asarray(xi0_shell, dtype=float).reshape(12)
    S = H @ (xi_pcs - xi_ref)
    if need_Bpcs:
        Bpcs = route_c_multisection_jacobian_Xi_analytic(
            q, gp, x_nodes, rods_template=rods_template, assembly_cache=assembly_cache
        )
    else:
        Bpcs = None

    if assembly_cache is None:
        d0 = route_c_multisection_rod_zeta_taylor1_second(q, gp["x"], rod_left, x_nodes)
        d1 = route_c_multisection_rod_zeta_taylor1_second(q, gp["x"], rod_right, x_nodes)
    else:
        traces = assembly_cache["taylor1_second_traces"]
        if rod_left not in traces:
            traces[rod_left] = route_c_multisection_rod_zeta_taylor1_second_trace(q, rod_left, x_nodes)
        if rod_right not in traces:
            traces[rod_right] = route_c_multisection_rod_zeta_taylor1_second_trace(q, rod_right, x_nodes)
        d0 = route_c_multisection_rod_zeta_taylor1_second(
            q, gp["x"], rod_left, x_nodes, second_trace=traces[rod_left], q_sections=assembly_cache["q_sections"]
        )
        d1 = route_c_multisection_rod_zeta_taylor1_second(
            q, gp["x"], rod_right, x_nodes, second_trace=traces[rod_right], q_sections=assembly_cache["q_sections"]
        )
    zeta = (1.0 - lam) * d0["zeta"] + lam * d1["zeta"]
    dzeta_dx1 = (1.0 - lam) * d0["dzeta_ds"] + lam * d1["dzeta_ds"]
    h_strip = float(state["h_strip"])
    dzeta_dx2 = (d1["zeta"] - d0["zeta"]) / h_strip
    Z = (1.0 - lam) * d0["Z"] + lam * d1["Z"]
    dZ_dx1 = (1.0 - lam) * d0["dZ_ds"] + lam * d1["dZ_ds"]
    dZ_dx2 = (d1["Z"] - d0["Z"]) / h_strip

    A_xi1 = ad_se3(state["xi1"])
    A_xi2 = ad_se3(state["xi2"])
    Bzeta = np.zeros((12, q.size))
    Bzeta[:6, :] = (dzeta_dx1 + zeta @ A_xi1.T).T
    Bzeta[6:, :] = (dzeta_dx2 + zeta @ A_xi2.T).T

    return {
        "strip_index": strip,
        "rod_pair": (rod_left, rod_right),
        "section": state["section"],
        "x": float(gp["x"]),
        "s_local": state["s"],
        "lam": lam,
        "xi_pcs": xi_pcs,
        "xi1_pcs": state["xi1"],
        "xi2_pcs": state["xi2"],
        "S": S,
        "S1": S[:6],
        "S2": S[6:],
        "Bpcs": Bpcs,
        "Bzeta": Bzeta,
        "zeta": zeta,
        "dzeta_dx1": dzeta_dx1,
        "dzeta_dx2": dzeta_dx2,
        "Z": Z,
        "dZ_dx1": dZ_dx1,
        "dZ_dx2": dZ_dx2,
        "A_xi1": A_xi1,
        "A_xi2": A_xi2,
        "Ad_Bpcs1": [ad_se3(Bpcs[:6, j]) for j in range(q.size)] if need_Bpcs else None,
        "Ad_Bpcs2": [ad_se3(Bpcs[6:, j]) for j in range(q.size)] if need_Bpcs else None,
        "rod_left_zeta_start": d0["zeta_start"],
        "rod_right_zeta_start": d1["zeta_start"],
    }

def route_c_adT_rows_times_vector(xi_rows, S):
    """Rows of ad_se3(xi)^T @ S without per-column Python ad_se3 calls."""
    xi_rows = np.asarray(xi_rows, dtype=float).reshape(-1, 6)
    S = np.asarray(S, dtype=float).reshape(6)
    w = xi_rows[:, :3]
    v = xi_rows[:, 3:]
    a = S[:3]
    b = S[3:]
    top = np.cross(a.reshape(1, 3), w) + np.cross(b.reshape(1, 3), v)
    bottom = np.cross(b.reshape(1, 3), w)
    return np.hstack([top, bottom])

def route_c_multisection_active_dofs_for_rods(rod_indices, n_sections):
    idx = []
    for rod in rod_indices:
        start = int(rod) * int(n_sections) * 6
        idx.extend(range(start, start + int(n_sections) * 6))
    return np.asarray(idx, dtype=int)

def _route_c_matmul_last6(arr, M):
    """Apply a 6x6 matrix on the last axis of an (..., 6) array."""
    arr = np.asarray(arr, dtype=float)
    return (arr.reshape(-1, 6) @ np.asarray(M, dtype=float)).reshape(arr.shape)

def _route_c_contract_last6(arr, v):
    """Contract the last axis of an (..., 6) array with a 6-vector."""
    arr = np.asarray(arr, dtype=float)
    return (arr.reshape(-1, 6) @ np.asarray(v, dtype=float).reshape(6)).reshape(arr.shape[:-1])

def _route_c_cross3(a, b):
    """Low-overhead cross product for two length-3 vectors inside scalar loops."""
    return np.array([
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ], dtype=float)

def route_c_multisection_Kgeo_from_cache_vectorized(cache):
    """Vectorized Kgeo contribution for one multi-section Route C Gauss cache."""
    S1 = cache["S1"]
    S2 = cache["S2"]
    zeta = cache["zeta"]
    Z = cache["Z"]
    dZ_dx1 = cache["dZ_dx1"]
    dZ_dx2 = cache["dZ_dx2"]
    Bpcs = cache["Bpcs"]

    term_dZ1 = np.einsum("a,ija->ij", S1, dZ_dx1, optimize=False)
    term_dZ2 = np.einsum("a,ija->ij", S2, dZ_dx2, optimize=False)
    term_AZ1 = np.einsum("a,ija->ij", cache["A_xi1"].T @ S1, Z, optimize=False)
    term_AZ2 = np.einsum("a,ija->ij", cache["A_xi2"].T @ S2, Z, optimize=False)

    adj_B1 = route_c_adT_rows_times_vector(Bpcs[:6, :].T, S1)
    adj_B2 = route_c_adT_rows_times_vector(Bpcs[6:, :].T, S2)
    term_adB1 = zeta @ adj_B1.T
    term_adB2 = zeta @ adj_B2.T

    return term_dZ1 + term_dZ2 + term_AZ1 + term_AZ2 + term_adB1 + term_adB2




def _route_c_local_active_key(active_global):
    return tuple(int(i) for i in np.asarray(active_global, dtype=int).reshape(-1))

def _route_c_local_position_map(active_global):
    return {int(g): i for i, g in enumerate(np.asarray(active_global, dtype=int).reshape(-1))}

def _route_c_local_section_dof_indices(rod_index, section_index, x_nodes, active_pos):
    globals_idx = _route_c_multisection_section_dof_indices(rod_index, section_index, x_nodes)
    return np.array([active_pos[int(g)] for g in globals_idx], dtype=int)

def _route_c_local_dxi_rows(local_section_idx, active_size):
    rows = np.zeros((int(active_size), 6))
    rows[np.asarray(local_section_idx, dtype=int), np.arange(6)] = 1.0
    return rows

def route_c_multisection_rod_zeta_trace_taylor1_local(q, rod_index, x_nodes, active_global, q_sections=None):
    """Taylor1 zeta start/end rows restricted to the active strip DOFs."""
    q = np.asarray(q, dtype=float).reshape(-1)
    if q_sections is None:
        q_sections = unpack_q_multisection(q, x_nodes)
    _, n_sections, _ = q_sections.shape
    active_global = np.asarray(active_global, dtype=int).reshape(-1)
    active_pos = _route_c_local_position_map(active_global)
    m = active_global.size
    a = int(rod_index)
    eye6 = np.eye(6)
    zeta_start = np.zeros((m, 6))
    starts = []
    ends = []

    for k in range(n_sections):
        starts.append(zeta_start.copy())
        Lk = float(x_nodes[k + 1] - x_nodes[k])
        A = ad_se3(q_sections[a, k])
        sec_local = _route_c_local_section_dof_indices(a, k, x_nodes, active_pos)
        dxi = _route_c_local_dxi_rows(sec_local, m)
        M = eye6 - Lk * A
        N = Lk * eye6 - 0.5 * Lk * Lk * A
        zeta_end = zeta_start @ M.T + dxi @ N.T
        ends.append(zeta_end.copy())
        zeta_start = zeta_end
    return starts, ends

def route_c_multisection_rod_zeta_taylor1_local(q, x_query, rod_index, x_nodes, active_global, trace_starts=None, q_sections=None):
    """Taylor1 zeta_i and dzeta_i/ds restricted to active strip DOFs."""
    q = np.asarray(q, dtype=float).reshape(-1)
    if q_sections is None:
        q_sections = unpack_q_multisection(q, x_nodes)
    k, s = route_c_multisection_find_section(x_query, x_nodes)
    if trace_starts is None:
        trace_starts, _ = route_c_multisection_rod_zeta_trace_taylor1_local(
            q, rod_index, x_nodes, active_global, q_sections=q_sections
        )
    active_global = np.asarray(active_global, dtype=int).reshape(-1)
    active_pos = _route_c_local_position_map(active_global)
    m = active_global.size
    a = int(rod_index)
    zeta_start = trace_starts[k]
    A = ad_se3(q_sections[a, k])
    sec_local = _route_c_local_section_dof_indices(a, k, x_nodes, active_pos)
    dxi = _route_c_local_dxi_rows(sec_local, m)
    eye6 = np.eye(6)
    M = eye6 - s * A
    N = s * eye6 - 0.5 * s * s * A
    zeta = zeta_start @ M.T + dxi @ N.T
    dzeta_ds = -zeta_start @ A.T + dxi - s * (dxi @ A.T)
    return {
        "rod": a,
        "section": k,
        "s": s,
        "zeta_start": zeta_start,
        "zeta": zeta,
        "dzeta_ds": dzeta_ds,
    }

def route_c_multisection_rod_zeta_trace_exact_local(q, rod_index, x_nodes, active_global, q_sections=None):
    """Exact rod zeta start/end rows restricted to the active strip DOFs."""
    q = np.asarray(q, dtype=float).reshape(-1)
    if q_sections is None:
        q_sections = unpack_q_multisection(q, x_nodes)
    _, n_sections, _ = q_sections.shape
    active_global = np.asarray(active_global, dtype=int).reshape(-1)
    active_pos = _route_c_local_position_map(active_global)
    m = active_global.size
    a = int(rod_index)
    zeta_start = np.zeros((m, 6))
    starts = []
    ends = []

    for k in range(n_sections):
        starts.append(zeta_start.copy())
        Lk = float(x_nodes[k + 1] - x_nodes[k])
        xi = q_sections[a, k]
        A = ad_se3(xi)
        sec_local = _route_c_local_section_dof_indices(a, k, x_nodes, active_pos)
        dxi = _route_c_local_dxi_rows(sec_local, m)
        P = expm(-Lk * A)
        Jloc = Lk * right_jacobian_se3(Lk * xi)
        zeta_end = zeta_start @ P.T + dxi @ Jloc.T
        ends.append(zeta_end.copy())
        zeta_start = zeta_end
    return starts, ends

def route_c_multisection_rod_zeta_exact_local(q, x_query, rod_index, x_nodes, active_global, trace_starts=None, q_sections=None):
    """Exact rod zeta_i rows restricted to the active strip DOFs."""
    q = np.asarray(q, dtype=float).reshape(-1)
    if q_sections is None:
        q_sections = unpack_q_multisection(q, x_nodes)
    k, s = route_c_multisection_find_section(x_query, x_nodes)
    if trace_starts is None:
        trace_starts, _ = route_c_multisection_rod_zeta_trace_exact_local(
            q, rod_index, x_nodes, active_global, q_sections=q_sections
        )
    active_global = np.asarray(active_global, dtype=int).reshape(-1)
    active_pos = _route_c_local_position_map(active_global)
    m = active_global.size
    a = int(rod_index)
    xi = q_sections[a, k]
    A = ad_se3(xi)
    sec_local = _route_c_local_section_dof_indices(a, k, x_nodes, active_pos)
    dxi = _route_c_local_dxi_rows(sec_local, m)
    P = expm(-s * A)
    Jloc = s * right_jacobian_se3(s * xi)
    zeta = trace_starts[k] @ P.T + dxi @ Jloc.T
    dzeta_ds = dxi - zeta @ A.T
    return {
        "rod": a,
        "section": k,
        "s": s,
        "zeta_start": trace_starts[k],
        "zeta": zeta,
        "dzeta_ds": dzeta_ds,
    }

def route_c_multisection_rod_zeta_taylor1_second_trace_local(q, rod_index, x_nodes, active_global, q_sections=None):
    """Taylor1 zeta and Z_ij traces restricted to active strip DOFs."""
    q = np.asarray(q, dtype=float).reshape(-1)
    if q_sections is None:
        q_sections = unpack_q_multisection(q, x_nodes)
    _, n_sections, _ = q_sections.shape
    active_global = np.asarray(active_global, dtype=int).reshape(-1)
    active_pos = _route_c_local_position_map(active_global)
    m = active_global.size
    a = int(rod_index)
    eye6 = np.eye(6)
    basis = _route_c_multisection_ad_basis()
    zeta_start = np.zeros((m, 6))
    Z_start = np.zeros((m, m, 6))
    zeta_starts = []
    zeta_ends = []
    Z_starts = []
    Z_ends = []

    for k in range(n_sections):
        zeta_starts.append(zeta_start.copy())
        Z_starts.append(Z_start.copy())
        Lk = float(x_nodes[k + 1] - x_nodes[k])
        A = ad_se3(q_sections[a, k])
        sec_local = _route_c_local_section_dof_indices(a, k, x_nodes, active_pos)
        dxi = _route_c_local_dxi_rows(sec_local, m)
        M = eye6 - Lk * A
        N = Lk * eye6 - 0.5 * Lk * Lk * A
        zeta_end = zeta_start @ M.T + dxi @ N.T
        Z_end = _route_c_matmul_last6(Z_start, M.T)
        for c, loc_j in enumerate(sec_local):
            dAj = basis[c]
            dM = -Lk * dAj
            dN = -0.5 * Lk * Lk * dAj
            Z_end[:, loc_j, :] += zeta_start @ dM.T + dxi @ dN.T
        zeta_ends.append(zeta_end.copy())
        Z_ends.append(Z_end.copy())
        zeta_start = zeta_end
        Z_start = Z_end
    return zeta_starts, zeta_ends, Z_starts, Z_ends

def route_c_multisection_rod_zeta_taylor1_second_local(q, x_query, rod_index, x_nodes, active_global, second_trace=None, q_sections=None):
    """Taylor1 zeta_i, dzeta_i/ds, Z_ij and dZ_ij/ds restricted to active strip DOFs."""
    q = np.asarray(q, dtype=float).reshape(-1)
    if q_sections is None:
        q_sections = unpack_q_multisection(q, x_nodes)
    k, s = route_c_multisection_find_section(x_query, x_nodes)
    if second_trace is None:
        zeta_starts, _, Z_starts, _ = route_c_multisection_rod_zeta_taylor1_second_trace_local(
            q, rod_index, x_nodes, active_global, q_sections=q_sections
        )
    else:
        zeta_starts, _, Z_starts, _ = second_trace
    active_global = np.asarray(active_global, dtype=int).reshape(-1)
    active_pos = _route_c_local_position_map(active_global)
    m = active_global.size
    a = int(rod_index)
    zeta_start = zeta_starts[k]
    Z_start = Z_starts[k]
    A = ad_se3(q_sections[a, k])
    sec_local = _route_c_local_section_dof_indices(a, k, x_nodes, active_pos)
    dxi = _route_c_local_dxi_rows(sec_local, m)
    eye6 = np.eye(6)
    basis = _route_c_multisection_ad_basis()
    M = eye6 - s * A
    N = s * eye6 - 0.5 * s * s * A
    zeta = zeta_start @ M.T + dxi @ N.T
    dzeta_ds = -zeta_start @ A.T + dxi - s * (dxi @ A.T)

    Z = _route_c_matmul_last6(Z_start, M.T)
    dZ_ds = _route_c_matmul_last6(Z_start, -A.T)
    for c, loc_j in enumerate(sec_local):
        dAj = basis[c]
        dM = -s * dAj
        dN = -0.5 * s * s * dAj
        Z[:, loc_j, :] += zeta_start @ dM.T + dxi @ dN.T
        dZ_ds[:, loc_j, :] += -zeta_start @ dAj.T - s * (dxi @ dAj.T)

    return {
        "rod": a,
        "section": k,
        "s": s,
        "zeta_start": zeta_start,
        "zeta": zeta,
        "dzeta_ds": dzeta_ds,
        "Z": Z,
        "dZ_ds": dZ_ds,
    }

def route_c_multisection_jacobian_Xi_analytic_local(q, gp, x_nodes, rods_template=None, assembly_cache=None, active_global=None, state=None):
    """Analytic Bpcs restricted to the active strip DOF block."""
    q = np.asarray(q, dtype=float).reshape(-1)
    if state is None:
        state = route_c_multisection_shell_strain_at_xy(
            q,
            gp["x"],
            gp["y"],
            x_nodes,
            strip_index=gp.get("strip_index", 0),
            rods_template=rods_template,
            assembly_cache=assembly_cache,
        )
    lam = float(state["lambda"])
    section = int(state["section"])
    rod_left, rod_right = state["rod_pair"]
    n_sections = route_c_multisection_count(x_nodes)
    if active_global is None:
        active_global = route_c_multisection_active_dofs_for_rods((rod_left, rod_right), n_sections)
    active_global = np.asarray(active_global, dtype=int).reshape(-1)
    active_pos = _route_c_local_position_map(active_global)
    active_key = _route_c_local_active_key(active_global)
    q_sections = assembly_cache["q_sections"] if assembly_cache is not None else unpack_q_multisection(q, x_nodes)

    st0 = state["rod0_state"]
    st1 = state["rod1_state"]
    R0, R1 = st0["R"], st1["R"]
    r0, r1 = st0["r"], st1["r"]
    xi0, xi1 = st0["xi"], st1["xi"]
    k0, G0 = xi0[:3], xi0[3:]
    k1, G1 = xi1[:3], xi1[3:]

    if assembly_cache is None:
        starts0, _ = route_c_multisection_rod_zeta_trace_exact_local(q, rod_left, x_nodes, active_global, q_sections=q_sections)
        starts1, _ = route_c_multisection_rod_zeta_trace_exact_local(q, rod_right, x_nodes, active_global, q_sections=q_sections)
    else:
        traces = assembly_cache.setdefault("exact_zeta_traces_local", {})
        key0 = (int(rod_left), active_key)
        key1 = (int(rod_right), active_key)
        if key0 not in traces:
            traces[key0] = route_c_multisection_rod_zeta_trace_exact_local(
                q, rod_left, x_nodes, active_global, q_sections=q_sections
            )
        if key1 not in traces:
            traces[key1] = route_c_multisection_rod_zeta_trace_exact_local(
                q, rod_right, x_nodes, active_global, q_sections=q_sections
            )
        starts0 = traces[key0][0]
        starts1 = traces[key1][0]
    z0 = route_c_multisection_rod_zeta_exact_local(
        q, gp["x"], rod_left, x_nodes, active_global, trace_starts=starts0, q_sections=q_sections
    )["zeta"]
    z1 = route_c_multisection_rod_zeta_exact_local(
        q, gp["x"], rod_right, x_nodes, active_global, trace_starts=starts1, q_sections=q_sections
    )["zeta"]
    sec0 = _route_c_local_section_dof_indices(rod_left, section, x_nodes, active_pos)
    sec1 = _route_c_local_section_dof_indices(rod_right, section, x_nodes, active_pos)
    dxi0_rows = _route_c_local_dxi_rows(sec0, active_global.size)
    dxi1_rows = _route_c_local_dxi_rows(sec1, active_global.size)

    C = R0.T @ R1
    theta = so3_log(C)
    Arot = so3_exp(lam * theta)
    At = Arot.T
    P = so3_right_jacobian_inv(theta)
    Jlam = so3_right_jacobian(lam * theta)
    rel_kappa = k1 - C.T @ k0
    rel_kappa_theta = P @ rel_kappa
    mvec = (1.0 - lam) * G0 + lam * (C @ G1)
    h_strip = float(state["h_strip"])
    nvec = R0.T @ (r1 - r0) / h_strip
    R0t_dr = R0.T @ (r1 - r0)

    B = np.zeros((12, active_global.size))
    for jj in range(active_global.size):
        omega0, rho0 = z0[jj, :3], z0[jj, 3:]
        omega1, rho1 = z1[jj, :3], z1[jj, 3:]
        dxi0 = dxi0_rows[jj]
        dxi1 = dxi1_rows[jj]
        dk0, dG0 = dxi0[:3], dxi0[3:]
        dk1, dG1 = dxi1[:3], dxi1[3:]

        c = omega1 - C.T @ omega0
        dtheta = P @ c
        eta = Jlam @ (lam * dtheta)
        dP = d_right_jacobian_inv_so3(theta, dtheta)
        dJlam = d_right_jacobian_so3(lam * theta, lam * dtheta)
        d_rel_kappa = dk1 + _route_c_cross3(c, C.T @ k0) - C.T @ dk0

        delta_kappa_1 = (
            -_route_c_cross3(eta, At @ k0)
            + At @ dk0
            + lam * (dJlam @ rel_kappa_theta + Jlam @ (dP @ rel_kappa + P @ d_rel_kappa))
        )
        dm = (1.0 - lam) * dG0 + lam * (C @ _route_c_cross3(c, G1) + C @ dG1)
        delta_Gamma_1 = -_route_c_cross3(eta, At @ mvec) + At @ dm
        delta_kappa_2 = dtheta / h_strip
        dn = (-_route_c_cross3(omega0, R0t_dr) + C @ rho1 - rho0) / h_strip
        delta_Gamma_2 = -_route_c_cross3(eta, At @ nvec) + At @ dn
        B[:, jj] = np.r_[delta_kappa_1, delta_Gamma_1, delta_kappa_2, delta_Gamma_2]
    return B

def route_c_multisection_zeta_taylor1_cache_local(
    q,
    gp,
    x_nodes,
    rods_template=None,
    xi0_shell=None,
    assembly_cache=None,
    need_Bpcs=True,
    need_second=True,
):
    """Gauss Route C cache restricted to the current strip's active DOF block."""
    q = np.asarray(q, dtype=float).reshape(-1)
    strip = int(gp.get("strip_index", 0))
    state = route_c_multisection_shell_strain_at_xy(
        q, gp["x"], gp["y"], x_nodes, strip_index=strip, rods_template=rods_template, assembly_cache=assembly_cache
    )
    lam = float(state["lambda"])
    rod_left, rod_right = state["rod_pair"]
    n_sections = route_c_multisection_count(x_nodes)
    if assembly_cache is not None:
        active_blocks = assembly_cache.setdefault("active_strip_blocks", {})
        block_key = (int(rod_left), int(rod_right))
        if block_key not in active_blocks:
            active = route_c_multisection_active_dofs_for_rods((rod_left, rod_right), n_sections)
            active_blocks[block_key] = (active, _route_c_local_active_key(active), np.ix_(active, active))
        active_global, active_key, active_ix = active_blocks[block_key]
    else:
        active_global = route_c_multisection_active_dofs_for_rods((rod_left, rod_right), n_sections)
        active_key = _route_c_local_active_key(active_global)
        active_ix = np.ix_(active_global, active_global)
    q_sections = assembly_cache["q_sections"] if assembly_cache is not None else unpack_q_multisection(q, x_nodes)

    xi_pcs = state["Xi"]
    xi_ref = Xi0 if xi0_shell is None else np.asarray(xi0_shell, dtype=float).reshape(12)
    S = H @ (xi_pcs - xi_ref)
    Bpcs = route_c_multisection_jacobian_Xi_analytic_local(
        q, gp, x_nodes, rods_template=rods_template, assembly_cache=assembly_cache, active_global=active_global, state=state
    ) if need_Bpcs else None

    if assembly_cache is None:
        if need_second:
            trace0 = route_c_multisection_rod_zeta_taylor1_second_trace_local(
                q, rod_left, x_nodes, active_global, q_sections=q_sections
            )
            trace1 = route_c_multisection_rod_zeta_taylor1_second_trace_local(
                q, rod_right, x_nodes, active_global, q_sections=q_sections
            )
        else:
            trace0 = route_c_multisection_rod_zeta_trace_taylor1_local(
                q, rod_left, x_nodes, active_global, q_sections=q_sections
            )
            trace1 = route_c_multisection_rod_zeta_trace_taylor1_local(
                q, rod_right, x_nodes, active_global, q_sections=q_sections
            )
    else:
        if need_second:
            traces = assembly_cache.setdefault("taylor1_second_traces_local", {})
            key0 = (int(rod_left), active_key)
            key1 = (int(rod_right), active_key)
            if key0 not in traces:
                traces[key0] = route_c_multisection_rod_zeta_taylor1_second_trace_local(
                    q, rod_left, x_nodes, active_global, q_sections=q_sections
                )
            if key1 not in traces:
                traces[key1] = route_c_multisection_rod_zeta_taylor1_second_trace_local(
                    q, rod_right, x_nodes, active_global, q_sections=q_sections
                )
            trace0 = traces[key0]
            trace1 = traces[key1]
        else:
            traces = assembly_cache.setdefault("taylor1_traces_local", {})
            key0 = (int(rod_left), active_key)
            key1 = (int(rod_right), active_key)
            if key0 not in traces:
                traces[key0] = route_c_multisection_rod_zeta_trace_taylor1_local(
                    q, rod_left, x_nodes, active_global, q_sections=q_sections
                )
            if key1 not in traces:
                traces[key1] = route_c_multisection_rod_zeta_trace_taylor1_local(
                    q, rod_right, x_nodes, active_global, q_sections=q_sections
                )
            trace0 = traces[key0]
            trace1 = traces[key1]

    x_key = float(gp["x"])
    if need_second:
        if assembly_cache is None:
            d0 = route_c_multisection_rod_zeta_taylor1_second_local(
                q, gp["x"], rod_left, x_nodes, active_global, second_trace=trace0, q_sections=q_sections
            )
            d1 = route_c_multisection_rod_zeta_taylor1_second_local(
                q, gp["x"], rod_right, x_nodes, active_global, second_trace=trace1, q_sections=q_sections
            )
        else:
            values = assembly_cache.setdefault("taylor1_second_values_local", {})
            key0 = (int(rod_left), active_key, x_key)
            key1 = (int(rod_right), active_key, x_key)
            if key0 not in values:
                values[key0] = route_c_multisection_rod_zeta_taylor1_second_local(
                    q, gp["x"], rod_left, x_nodes, active_global, second_trace=trace0, q_sections=q_sections
                )
            if key1 not in values:
                values[key1] = route_c_multisection_rod_zeta_taylor1_second_local(
                    q, gp["x"], rod_right, x_nodes, active_global, second_trace=trace1, q_sections=q_sections
                )
            d0 = values[key0]
            d1 = values[key1]
    else:
        if assembly_cache is None:
            d0 = route_c_multisection_rod_zeta_taylor1_local(
                q, gp["x"], rod_left, x_nodes, active_global, trace_starts=trace0[0], q_sections=q_sections
            )
            d1 = route_c_multisection_rod_zeta_taylor1_local(
                q, gp["x"], rod_right, x_nodes, active_global, trace_starts=trace1[0], q_sections=q_sections
            )
        else:
            values = assembly_cache.setdefault("taylor1_values_local", {})
            key0 = (int(rod_left), active_key, x_key)
            key1 = (int(rod_right), active_key, x_key)
            if key0 not in values:
                values[key0] = route_c_multisection_rod_zeta_taylor1_local(
                    q, gp["x"], rod_left, x_nodes, active_global, trace_starts=trace0[0], q_sections=q_sections
                )
            if key1 not in values:
                values[key1] = route_c_multisection_rod_zeta_taylor1_local(
                    q, gp["x"], rod_right, x_nodes, active_global, trace_starts=trace1[0], q_sections=q_sections
                )
            d0 = values[key0]
            d1 = values[key1]

    zeta = (1.0 - lam) * d0["zeta"] + lam * d1["zeta"]
    dzeta_dx1 = (1.0 - lam) * d0["dzeta_ds"] + lam * d1["dzeta_ds"]
    h_strip = float(state["h_strip"])
    dzeta_dx2 = (d1["zeta"] - d0["zeta"]) / h_strip
    A_xi1 = ad_se3(state["xi1"])
    A_xi2 = ad_se3(state["xi2"])
    Bzeta = np.zeros((12, active_global.size))
    Bzeta[:6, :] = (dzeta_dx1 + zeta @ A_xi1.T).T
    Bzeta[6:, :] = (dzeta_dx2 + zeta @ A_xi2.T).T

    out = {
        "active_global": active_global,
        "active_ix": active_ix,
        "strip_index": strip,
        "rod_pair": (rod_left, rod_right),
        "section": state["section"],
        "x": float(gp["x"]),
        "s_local": state["s"],
        "lam": lam,
        "xi_pcs": xi_pcs,
        "xi1_pcs": state["xi1"],
        "xi2_pcs": state["xi2"],
        "S": S,
        "S1": S[:6],
        "S2": S[6:],
        "Bpcs": Bpcs,
        "Bzeta": Bzeta,
        "zeta": zeta,
        "R": state["R"],
        "dzeta_dx1": dzeta_dx1,
        "dzeta_dx2": dzeta_dx2,
        "A_xi1": A_xi1,
        "A_xi2": A_xi2,
        "rod_left_zeta_start": d0["zeta_start"],
        "rod_right_zeta_start": d1["zeta_start"],
    }
    if need_second:
        Z = (1.0 - lam) * d0["Z"] + lam * d1["Z"]
        dZ_dx1 = (1.0 - lam) * d0["dZ_ds"] + lam * d1["dZ_ds"]
        dZ_dx2 = (d1["Z"] - d0["Z"]) / h_strip
        out.update({"Z": Z, "dZ_dx1": dZ_dx1, "dZ_dx2": dZ_dx2})
    return out

def route_c_multisection_internal_force_tangent_analytic(q, x_nodes, rods_template=None, gauss_points=None, xi0_shell=None, return_parts=True, tangent_mode="full"):
    """Assemble Route C internal force/tangent using local active strip blocks."""
    q = np.asarray(q, dtype=float).reshape(-1)
    n_rods = route_c_multisection_infer_n_rods(q, x_nodes, rods_template=rods_template)
    if gauss_points is None:
        gauss_points = make_multisection_gauss_points_2x2(x_nodes, n_rods=n_rods)
    tangent_mode = str(tangent_mode).lower()
    if tangent_mode not in ("full", "kmat", "material"):
        raise ValueError("tangent_mode must be 'full' or 'kmat/material'.")
    use_kgeo = tangent_mode == "full"
    assembly_cache = route_c_multisection_make_assembly_cache(q, x_nodes, rods_template=rods_template, n_rods=n_rods)
    f = np.zeros_like(q)
    if return_parts:
        Kmat = np.zeros((q.size, q.size))
        Kgeo = np.zeros((q.size, q.size))
    else:
        Kint = np.zeros((q.size, q.size))
    for gp in gauss_points:
        cache = route_c_multisection_zeta_taylor1_cache_local(
            q, gp, x_nodes, rods_template=rods_template, xi0_shell=xi0_shell, assembly_cache=assembly_cache,
            need_Bpcs=True, need_second=use_kgeo,
        )
        w = gp["weight"]
        active = cache["active_global"]
        active_ix = cache.get("active_ix", np.ix_(active, active))
        Bzeta = cache["Bzeta"]
        Bpcs = cache["Bpcs"]
        f[active] += w * (Bzeta.T @ cache["S"])
        Kmat_loc = w * (Bzeta.T @ H @ Bpcs)
        Kgeo_loc = w * route_c_multisection_Kgeo_from_cache_vectorized(cache) if use_kgeo else None
        if return_parts:
            Kmat[active_ix] += Kmat_loc
            if use_kgeo:
                Kgeo[active_ix] += Kgeo_loc
        else:
            Kint[active_ix] += Kmat_loc + (Kgeo_loc if use_kgeo else 0.0)
    if return_parts:
        Kint = Kmat + Kgeo
        return f, Kint, Kmat, Kgeo
    return f, Kint, None, None

def route_c_multisection_internal_tangent_analytic(q, x_nodes, rods_template=None, gauss_points=None, xi0_shell=None):
    """Analytic internal tangent for the multi-section Route C Taylor1-zeta residual."""
    _, Kint, Kmat, Kgeo = route_c_multisection_internal_force_tangent_analytic(
        q, x_nodes, rods_template=rods_template, gauss_points=gauss_points, xi0_shell=xi0_shell
    )
    return Kint, Kmat, Kgeo

def route_c_multisection_internal_force(q, x_nodes, rods_template=None, gauss_points=None, xi0_shell=None):
    """Multi-rod/multi-section internal force using local active strip blocks."""
    q = np.asarray(q, dtype=float).reshape(-1)
    n_rods = route_c_multisection_infer_n_rods(q, x_nodes, rods_template=rods_template)
    if gauss_points is None:
        gauss_points = make_multisection_gauss_points_2x2(x_nodes, n_rods=n_rods)
    assembly_cache = route_c_multisection_make_assembly_cache(q, x_nodes, rods_template=rods_template, n_rods=n_rods)
    f = np.zeros_like(q)
    for gp in gauss_points:
        cache = route_c_multisection_zeta_taylor1_cache_local(
            q, gp, x_nodes, rods_template=rods_template, xi0_shell=xi0_shell, assembly_cache=assembly_cache,
            need_Bpcs=False, need_second=False,
        )
        active = cache["active_global"]
        f[active] += gp["weight"] * (cache["Bzeta"].T @ cache["S"])
    return f

def route_c_demo_load_x(load):
    x_nodes = route_c_demo_x_nodes()
    section = int(load.section)
    if section < 0 or section >= route_c_multisection_count(x_nodes):
        raise ValueError(f"load.section={section} is outside the demo section range.")
    return float(x_nodes[section] + np.clip(load.xi, 0.0, 1.0) * (x_nodes[section + 1] - x_nodes[section]))

def route_c_demo_load_pose_from_q(q, load):
    st = route_c_multisection_rod_state_at_x(
        q,
        route_c_demo_load_x(load),
        load.rod,
        route_c_demo_x_nodes(),
        rods_template=route_c_demo_rods_template(),
    )
    return st["R"], st["r"]

def route_c_demo_rod_base_pose_by_index(rod_index):
    g_base = np.asarray(route_c_demo_rods_template()[int(rod_index)]["g_b"], dtype=float).reshape(4, 4)
    return g_base[:3, :3], g_base[:3, 3]

def route_c_demo_rod_base_pose_from_q(q, load):
    return route_c_demo_rod_base_pose_by_index(load.rod)

def route_c_demo_internal_force(q):
    return route_c_multisection_internal_force(
        q,
        route_c_demo_x_nodes(),
        rods_template=route_c_demo_rods_template(),
        gauss_points=route_c_demo_gauss_points(),
    )


def route_c_demo_internal_force_tangent(q, return_parts=True, tangent_mode=None):
    q = np.asarray(q, dtype=float).reshape(-1)
    if tangent_mode is None:
        tangent_mode = globals().get("ROUTE_C_INTERNAL_TANGENT_MODE", "full")
    try:
        return route_c_multisection_internal_force_tangent_analytic(
            q,
            route_c_demo_x_nodes(),
            rods_template=route_c_demo_rods_template(),
            gauss_points=route_c_demo_gauss_points(),
            return_parts=return_parts,
            tangent_mode=tangent_mode,
        )
    except TypeError as exc:
        if "tangent_mode" not in str(exc):
            raise
        if not globals().get("_ROUTE_C_TANGENT_MODE_FALLBACK_WARNED", False):
            print(
                "WARNING: live route_c_multisection_internal_force_tangent_analytic does not accept tangent_mode; "
                "using the older full tangent. Reload the standalone Route C backend to enable kmat mode."
            )
            globals()["_ROUTE_C_TANGENT_MODE_FALLBACK_WARNED"] = True
        return route_c_multisection_internal_force_tangent_analytic(
            q,
            route_c_demo_x_nodes(),
            rods_template=route_c_demo_rods_template(),
            gauss_points=route_c_demo_gauss_points(),
            return_parts=return_parts,
        )

def route_c_make_point_load_compatible(rod, section, xi=1.0, frame="world", force=None, moment=None, wrench=None):
    """Create a PointLoad with world/body/base endpoint wrench frames."""
    frame = str(frame).lower()
    if frame == "local":
        frame = "body"
    if frame in ("rod", "rod_base"):
        frame = "base"
    if frame not in ("world", "body", "base"):
        raise ValueError("PointLoad.frame must be 'world', 'body/local', or 'base/rod_base'.")
    force_arr = np.zeros(3) if force is None else np.asarray(force, dtype=float).reshape(3)
    moment_arr = np.zeros(3) if moment is None else np.asarray(moment, dtype=float).reshape(3)
    if wrench is not None:
        wrench_arr = np.asarray(wrench, dtype=float).reshape(6)
        moment_arr = wrench_arr[:3].copy()
        force_arr = wrench_arr[3:].copy()
    else:
        wrench_arr = np.hstack([moment_arr, force_arr])
    try:
        return PointLoad(
            rod=int(rod), section=int(section), xi=float(xi), frame=frame,
            force=force_arr.copy(), moment=moment_arr.copy(), wrench=wrench_arr.copy(),
        )
    except ValueError:
        class _RouteCPointLoad:
            pass
        load = _RouteCPointLoad()
        load.rod = int(rod)
        load.section = int(section)
        load.xi = float(xi)
        load.frame = frame
        load.force = force_arr.copy()
        load.moment = moment_arr.copy()
        load.wrench = wrench_arr.copy()
        return load

def route_c_demo_right_edge_point_wrench_loads(force, moment=None, rod_indices=None, frame="world"):
    """Endpoint point-wrench loads for selected rods in the current demo model."""
    n_rods = route_c_demo_n_rods()
    n_sections = route_c_multisection_count(route_c_demo_x_nodes())
    if rod_indices is None:
        rod_indices = tuple(range(n_rods))
    force = np.asarray(force, dtype=float).reshape(3)
    moment = np.zeros(3) if moment is None else np.asarray(moment, dtype=float).reshape(3)
    frame = str(frame).lower()
    if frame == "local":
        frame = "body"
    if frame in ("rod", "rod_base"):
        frame = "base"
    if frame not in ("world", "body", "base"):
        raise ValueError("ROUTE_C_RIGHT_EDGE_WRENCH_FRAME must be 'world', 'body/local', or 'base/rod_base'.")
    return [
        route_c_make_point_load_compatible(
            rod=int(rod_index),
            section=n_sections - 1,
            xi=1.0,
            frame=frame,
            force=force.copy(),
            moment=moment.copy(),
        )
        for rod_index in rod_indices
    ]

def route_c_selected_load_rod_indices(rod_indices=None):
    """Normalize selected endpoint rods for the active demo model."""
    if rod_indices is None:
        return tuple(range(route_c_demo_n_rods()))
    if isinstance(rod_indices, str):
        text = rod_indices.strip()
        if text.lower() in ("", "all", "none"):
            return tuple(range(route_c_demo_n_rods()))
        return tuple(int(part.strip()) for part in text.split(",") if part.strip())
    return tuple(int(i) for i in rod_indices)

def route_c_dynamic_endpoint_wrench_loads(force, moment=None, rod_indices=None, frame="base", wrench_is_total=True):
    """Endpoint wrench loads for the selected rods in the active model."""
    selected = route_c_selected_load_rod_indices(rod_indices)
    divisor = len(selected) if bool(wrench_is_total) else 1
    force_per = np.asarray(force, dtype=float).reshape(3) / divisor
    moment_per = np.zeros(3) if moment is None else np.asarray(moment, dtype=float).reshape(3) / divisor
    return route_c_demo_right_edge_point_wrench_loads(
        force=force_per,
        moment=moment_per,
        rod_indices=selected,
        frame=frame,
    )

def route_c_demo_adjoint_SE3_from_pose(R, r):
    """Ad_g with twist ordering [omega, v], V_parent = Ad_g V_body."""
    R = np.asarray(R, dtype=float).reshape(3, 3)
    r = np.asarray(r, dtype=float).reshape(3)
    Ad = np.zeros((6, 6))
    Ad[:3, :3] = R
    Ad[3:, :3] = hat(r) @ R
    Ad[3:, 3:] = R
    return Ad

def route_c_demo_load_point_wrench_in_rod_base(q_ref, load):
    """Endpoint point wrench expressed about this rod's own base origin.

    world/body inputs are interpreted as a force plus free couple applied at the
    endpoint.  The wrench is first moved to the loaded rod base, then the
    generalized force uses Ad_{g_base^{-1} g_endpoint}^T to pair with endpoint
    body zeta.  frame="base" means the input wrench is already about this rod's
    own base origin and expressed in that rod-base frame.
    """
    R_base, r_base = route_c_demo_rod_base_pose_from_q(q_ref, load)
    R_load, r_load = route_c_demo_load_pose_from_q(q_ref, load)
    force = np.asarray(load.force, dtype=float).reshape(3)
    moment = np.asarray(load.moment, dtype=float).reshape(3)

    if load.frame == "base":
        return np.hstack([moment, force])
    if load.frame == "world":
        force_world = force
        moment_world = moment
    elif load.frame == "body":
        force_world = R_load @ force
        moment_world = R_load @ moment
    else:
        raise ValueError(f"unknown PointLoad.frame={load.frame!r}")

    lever_world = r_load - r_base
    force_base = R_base.T @ force_world
    moment_base = R_base.T @ (moment_world + np.cross(lever_world, force_world))
    return np.hstack([moment_base, force_base])

def route_c_demo_load_point_wrench_in_endpoint_body_via_rod_base(q_ref, load):
    """Endpoint body wrench obtained through this rod's own base-frame Ad transform."""
    wrench_base = route_c_demo_load_point_wrench_in_rod_base(q_ref, load)
    R_base, r_base = route_c_demo_rod_base_pose_from_q(q_ref, load)
    R_load, r_load = route_c_demo_load_pose_from_q(q_ref, load)
    R_rel = R_base.T @ R_load
    r_rel = R_base.T @ (r_load - r_base)
    return route_c_demo_adjoint_SE3_from_pose(R_rel, r_rel).T @ wrench_base

def route_c_demo_dead_load_generalized_force(q_ref, loads):
    """Reference generalized force at q_ref, using analytic endpoint zeta.

    Each point wrench is transmitted through its own loaded rod base:
        W_body = Ad_{g_base^{-1} g_endpoint}^T W_base,
        f_q += B_zeta_endpoint^T W_body.
    The internal force/tangent remain analytic throughout this path.
    """
    q_ref = np.asarray(q_ref, dtype=float).reshape(-1)
    x_nodes = route_c_demo_x_nodes()
    fdead = np.zeros_like(q_ref)
    for load in loads:
        x_load = x_nodes[int(load.section)] + float(load.xi) * (x_nodes[int(load.section) + 1] - x_nodes[int(load.section)])
        zeta_rows = route_c_multisection_rod_zeta_taylor1(
            q_ref, x_load, int(load.rod), x_nodes
        )["zeta"]
        wrench_body = route_c_demo_load_point_wrench_in_endpoint_body_via_rod_base(q_ref, load)
        fdead += zeta_rows @ wrench_body
    return fdead

def route_c_demo_endpoint_body_wrench_and_derivative_rows(q, load, pose_zeta_rows):
    """Return endpoint body wrench and analytic rows dW_body/dq_j for one load.

    frame="body": follower wrench fixed in endpoint body frame.
    frame="base": wrench fixed in this rod's base frame, transported by Ad_rel.T.
    frame="world": world-direction endpoint point force/free couple, reassembled at current q.
    """
    q = np.asarray(q, dtype=float).reshape(-1)
    pose_zeta_rows = np.asarray(pose_zeta_rows, dtype=float).reshape(-1, 6)
    m = pose_zeta_rows.shape[0]
    force = np.asarray(load.force, dtype=float).reshape(3)
    moment = np.asarray(load.moment, dtype=float).reshape(3)

    if load.frame == "body":
        wrench_body = np.hstack([moment, force])
        dW_rows = np.zeros((m, 6))
        return wrench_body, dW_rows

    if load.frame == "base":
        wrench_body = route_c_demo_load_point_wrench_in_endpoint_body_via_rod_base(q, load)
        dW_rows = np.vstack([ad_se3(pose_zeta_rows[j]).T @ wrench_body for j in range(m)])
        return wrench_body, dW_rows

    if load.frame == "world":
        R_load, _ = route_c_demo_load_pose_from_q(q, load)
        moment_body = R_load.T @ moment
        force_body = R_load.T @ force
        wrench_body = np.hstack([moment_body, force_body])
        omega_rows = pose_zeta_rows[:, :3]
        dW_rows = np.zeros((m, 6))
        # d(R.T a) = -hat(omega) R.T a = hat(R.T a) omega for right/body perturbations.
        dW_rows[:, :3] = omega_rows @ hat(moment_body).T
        dW_rows[:, 3:] = omega_rows @ hat(force_body).T
        return wrench_body, dW_rows

    raise ValueError(f"unknown PointLoad.frame={load.frame!r}")

def route_c_demo_follower_load_force(q, loads):
    """Analytic follower endpoint generalized force only.

    This is used by line search and final residual checks so they do not pay for
    the follower load tangent repeatedly.
    """
    q = np.asarray(q, dtype=float).reshape(-1)
    x_nodes = route_c_demo_x_nodes()
    n_sections = route_c_multisection_count(x_nodes)
    fext = np.zeros_like(q)
    q_sections = unpack_q_multisection(q, x_nodes)
    traces = {}
    active_blocks = {}
    for load in loads:
        rod = int(load.rod)
        if rod not in active_blocks:
            active_blocks[rod] = route_c_multisection_active_dofs_for_rods((rod,), n_sections)
        active = active_blocks[rod]
        x_load = x_nodes[int(load.section)] + float(load.xi) * (x_nodes[int(load.section) + 1] - x_nodes[int(load.section)])
        if rod not in traces:
            traces[rod] = route_c_multisection_rod_zeta_trace_taylor1_local(
                q, rod, x_nodes, active, q_sections=q_sections
            )
        zeta_rows = route_c_multisection_rod_zeta_taylor1_local(
            q, x_load, rod, x_nodes, active, trace_starts=traces[rod][0], q_sections=q_sections
        )["zeta"]
        wrench_body = route_c_demo_load_point_wrench_in_endpoint_body_via_rod_base(q, load)
        fext[active] += zeta_rows @ wrench_body
    return fext

def route_c_demo_follower_load_force_tangent(q, loads):
    """Analytic follower endpoint generalized force and tangent.

    fext_i = zeta_i(q)^T W_body(q)
    Kext_ij = Z_ij(q)^T W_body(q) + zeta_i(q)^T dW_body_j(q)
    """
    q = np.asarray(q, dtype=float).reshape(-1)
    x_nodes = route_c_demo_x_nodes()
    n_sections = route_c_multisection_count(x_nodes)
    fext = np.zeros_like(q)
    Kext = np.zeros((q.size, q.size))
    second_traces = {}
    exact_traces = {}
    q_sections = unpack_q_multisection(q, x_nodes)
    active_blocks = {}
    for load in loads:
        rod = int(load.rod)
        if rod not in active_blocks:
            active = route_c_multisection_active_dofs_for_rods((rod,), n_sections)
            active_blocks[rod] = (active, np.ix_(active, active))
        active, active_ix = active_blocks[rod]
        x_load = x_nodes[int(load.section)] + float(load.xi) * (x_nodes[int(load.section) + 1] - x_nodes[int(load.section)])
        if rod not in second_traces:
            second_traces[rod] = route_c_multisection_rod_zeta_taylor1_second_trace_local(
                q, rod, x_nodes, active, q_sections=q_sections
            )
        data = route_c_multisection_rod_zeta_taylor1_second_local(
            q, x_load, rod, x_nodes, active, second_trace=second_traces[rod], q_sections=q_sections
        )
        zeta_rows = data["zeta"]
        Z = data["Z"]
        if rod not in exact_traces:
            exact_traces[rod] = route_c_multisection_rod_zeta_trace_exact_local(
                q, rod, x_nodes, active, q_sections=q_sections
            )[0]
        pose_zeta_rows = route_c_multisection_rod_zeta_exact_local(
            q, x_load, rod, x_nodes, active, trace_starts=exact_traces[rod], q_sections=q_sections
        )["zeta"]
        wrench_body, dW_rows = route_c_demo_endpoint_body_wrench_and_derivative_rows(q, load, pose_zeta_rows)
        fext[active] += zeta_rows @ wrench_body
        Kext[active_ix] += np.tensordot(Z, wrench_body, axes=([2], [0])) + zeta_rows @ dW_rows.T
    return fext, Kext

def route_c_demo_external_force_for_solve(q, scale, fdead_target=None, endpoint_loads=None, external_mode=None):
    mode = globals().get("ROUTE_C_EXTERNAL_LOAD_MODE", "follower") if external_mode is None else str(external_mode).lower()
    if endpoint_loads is not None and mode == "follower":
        fext = float(scale) * route_c_demo_follower_load_force(q, endpoint_loads)
    else:
        if fdead_target is None:
            raise ValueError("fdead_target is required for constant external load mode.")
        fext = float(scale) * np.asarray(fdead_target, dtype=float).reshape(q.shape)
    if globals().get("ROUTE_C_GRAVITY_ENABLED", False):
        g_scale = float(globals().get("ROUTE_C_GRAVITY_SCALE", 1.0))
        if globals().get("ROUTE_C_GRAVITY_RAMP_WITH_LOAD", False):
            g_scale *= float(scale)
        fext = fext + g_scale * route_c_demo_gravity_force(q)
    return fext

def route_c_demo_external_force_tangent_for_solve(q, scale, fdead_target=None, endpoint_loads=None, external_mode=None):
    mode = globals().get("ROUTE_C_EXTERNAL_LOAD_MODE", "follower") if external_mode is None else str(external_mode).lower()
    if endpoint_loads is not None and mode == "follower":
        fext, Kext = route_c_demo_follower_load_force_tangent(q, endpoint_loads)
        fext = float(scale) * fext
        Kext = float(scale) * Kext
    else:
        if fdead_target is None:
            raise ValueError("fdead_target is required for constant external load mode.")
        fext = float(scale) * np.asarray(fdead_target, dtype=float).reshape(q.shape)
        Kext = np.zeros((q.size, q.size))
    if globals().get("ROUTE_C_GRAVITY_ENABLED", False):
        g_scale = float(globals().get("ROUTE_C_GRAVITY_SCALE", 1.0))
        if globals().get("ROUTE_C_GRAVITY_RAMP_WITH_LOAD", False):
            g_scale *= float(scale)
        fgrav, Kgrav = route_c_demo_gravity_force_tangent(q)
        fext = fext + g_scale * fgrav
        Kext = Kext + g_scale * Kgrav
    return fext, Kext

def _route_c_demo_internal_force_tangent_for_solve(q, return_parts=False, tangent_mode=None):
    """Compatibility wrapper around the active internal force/tangent implementation."""
    mode = globals().get("ROUTE_C_INTERNAL_TANGENT_MODE", "full") if tangent_mode is None else str(tangent_mode).lower()
    try:
        return route_c_demo_internal_force_tangent(q, return_parts=return_parts, tangent_mode=mode)
    except TypeError as exc:
        if "tangent_mode" not in str(exc):
            raise
        if not globals().get("_ROUTE_C_TANGENT_MODE_FALLBACK_WARNED", False):
            print(
                "WARNING: live route_c_demo_internal_force_tangent does not accept tangent_mode; "
                "falling back to the older full tangent. Reload the standalone Route C backend "
                "to enable ROUTE_C_INTERNAL_TANGENT_MODE='kmat'."
            )
            globals()["_ROUTE_C_TANGENT_MODE_FALLBACK_WARNED"] = True
        q = np.asarray(q, dtype=float).reshape(-1)
        return route_c_multisection_internal_force_tangent_analytic(
            q,
            route_c_demo_x_nodes(),
            rods_template=route_c_demo_rods_template(),
            gauss_points=route_c_demo_gauss_points(),
            return_parts=return_parts,
        )

def route_c_shell_area_inertia_matrix(density=1.0, thickness=None, drilling_alpha=0.05, mass_scale=1.0):
    """6x6 area inertia in [omega, v] order for zeta-based dynamics."""
    thickness = globals().get("t_shell", 0.01) if thickness is None else float(thickness)
    density = float(density)
    drilling_alpha = float(drilling_alpha)
    mass_scale = float(mass_scale)
    J = density * thickness ** 3 / 12.0 * np.diag([1.0, 1.0, drilling_alpha])
    m = density * thickness * np.eye(3)
    M6 = np.zeros((6, 6))
    M6[:3, :3] = J
    M6[3:, 3:] = m
    return mass_scale * M6

def route_c_multisection_zeta_mass_matrix(q, x_nodes, rods_template=None, gauss_points=None,
                                          density=1.0, thickness=None, drilling_alpha=0.05,
                                          mass_scale=1.0, lumped=True, mass_floor=0.0):
    """Assemble Mq = sum_g w_g Z_g.T M_area Z_g from the Taylor1 zeta displacement rows."""
    q = np.asarray(q, dtype=float).reshape(-1)
    n_rods = route_c_multisection_infer_n_rods(q, x_nodes, rods_template=rods_template)
    if gauss_points is None:
        gauss_points = make_multisection_gauss_points_2x2(x_nodes, n_rods=n_rods)
    M6 = route_c_shell_area_inertia_matrix(
        density=density,
        thickness=thickness,
        drilling_alpha=drilling_alpha,
        mass_scale=mass_scale,
    )
    assembly_cache = route_c_multisection_make_assembly_cache(q, x_nodes, rods_template=rods_template, n_rods=n_rods)
    Mq = np.zeros((q.size, q.size))
    for gp in gauss_points:
        cache = route_c_multisection_zeta_taylor1_cache_local(
            q,
            gp,
            x_nodes,
            rods_template=rods_template,
            assembly_cache=assembly_cache,
            need_Bpcs=False,
            need_second=False,
        )
        active = cache["active_global"]
        zeta_rows = cache["zeta"]
        Mloc = float(gp["weight"]) * (zeta_rows @ M6 @ zeta_rows.T)
        Mq[cache.get("active_ix", np.ix_(active, active))] += Mloc
    Mq = 0.5 * (Mq + Mq.T)
    if lumped:
        diag = np.sum(np.abs(Mq), axis=1)
        Mq = np.diag(diag)
    if mass_floor and float(mass_floor) > 0.0:
        Mq = Mq + float(mass_floor) * np.eye(q.size)
    return Mq

def route_c_demo_mass_matrix(q, density=None, thickness=None, drilling_alpha=None,
                             mass_scale=None, lumped=None, mass_floor=None):
    return route_c_multisection_zeta_mass_matrix(
        q,
        route_c_demo_x_nodes(),
        rods_template=route_c_demo_rods_template(),
        gauss_points=route_c_demo_gauss_points(),
        density=ROUTE_C_DYN_DENSITY if density is None else density,
        thickness=ROUTE_C_DYN_THICKNESS if thickness is None else thickness,
        drilling_alpha=ROUTE_C_DYN_DRILLING_ALPHA if drilling_alpha is None else drilling_alpha,
        mass_scale=ROUTE_C_DYN_MASS_SCALE if mass_scale is None else mass_scale,
        lumped=ROUTE_C_DYN_LUMPED_MASS if lumped is None else lumped,
        mass_floor=ROUTE_C_DYN_MASS_FLOOR if mass_floor is None else mass_floor,
    )

def route_c_multisection_gravity_force_tangent(q, x_nodes, rods_template=None, gauss_points=None,
                                               gravity=(0.0, 0.0, -9.81), density=1.0,
                                               thickness=None, mass_scale=1.0,
                                               return_tangent=True):
    """Assemble distributed gravity as a world-fixed acceleration.

    At each shell Gauss point the world acceleration is converted to the local
    body frame, then projected by the same zeta rows used by the mass matrix:
        f_g += w Z^T [0, rho h R^T g_world].
    """
    q = np.asarray(q, dtype=float).reshape(-1)
    gravity = np.asarray(gravity, dtype=float).reshape(3)
    n_rods = route_c_multisection_infer_n_rods(q, x_nodes, rods_template=rods_template)
    if gauss_points is None:
        gauss_points = make_multisection_gauss_points_2x2(x_nodes, n_rods=n_rods)
    thickness = globals().get("t_shell", 0.01) if thickness is None else float(thickness)
    mass_area = float(density) * thickness * float(mass_scale)
    assembly_cache = route_c_multisection_make_assembly_cache(q, x_nodes, rods_template=rods_template, n_rods=n_rods)
    fgrav = np.zeros_like(q)
    Kgrav = np.zeros((q.size, q.size)) if return_tangent else None
    for gp in gauss_points:
        cache = route_c_multisection_zeta_taylor1_cache_local(
            q,
            gp,
            x_nodes,
            rods_template=rods_template,
            assembly_cache=assembly_cache,
            need_Bpcs=False,
            need_second=return_tangent,
        )
        active = cache["active_global"]
        active_ix = cache.get("active_ix", np.ix_(active, active))
        zeta_rows = cache["zeta"]
        force_body = mass_area * (cache["R"].T @ gravity)
        wrench_body = np.zeros(6)
        wrench_body[3:] = force_body
        w = float(gp["weight"])
        fgrav[active] += w * (zeta_rows @ wrench_body)
        if return_tangent:
            Z = cache["Z"]
            omega_rows = zeta_rows[:, :3]
            dW_rows = np.zeros_like(zeta_rows)
            # d(R.T g) = -hat(omega) R.T g = hat(R.T g) omega.
            dW_rows[:, 3:] = omega_rows @ hat(force_body).T
            Kgrav[active_ix] += w * (
                np.tensordot(Z, wrench_body, axes=([2], [0]))
                + zeta_rows @ dW_rows.T
            )
    if return_tangent:
        return fgrav, Kgrav
    return fgrav

def route_c_demo_gravity_force(q, gravity=None, density=None, thickness=None, mass_scale=None):
    g = ROUTE_C_GRAVITY if gravity is None else gravity
    return route_c_multisection_gravity_force_tangent(
        q,
        route_c_demo_x_nodes(),
        rods_template=route_c_demo_rods_template(),
        gauss_points=route_c_demo_gauss_points(),
        gravity=g,
        density=ROUTE_C_DYN_DENSITY if density is None else density,
        thickness=ROUTE_C_DYN_THICKNESS if thickness is None else thickness,
        mass_scale=ROUTE_C_DYN_MASS_SCALE if mass_scale is None else mass_scale,
        return_tangent=False,
    )

def route_c_demo_gravity_force_tangent(q, gravity=None, density=None, thickness=None, mass_scale=None):
    g = ROUTE_C_GRAVITY if gravity is None else gravity
    return route_c_multisection_gravity_force_tangent(
        q,
        route_c_demo_x_nodes(),
        rods_template=route_c_demo_rods_template(),
        gauss_points=route_c_demo_gauss_points(),
        gravity=g,
        density=ROUTE_C_DYN_DENSITY if density is None else density,
        thickness=ROUTE_C_DYN_THICKNESS if thickness is None else thickness,
        mass_scale=ROUTE_C_DYN_MASS_SCALE if mass_scale is None else mass_scale,
        return_tangent=True,
    )

def route_c_multisection_convective_inertia_force(q, qdot, x_nodes, rods_template=None, gauss_points=None,
                                                  density=1.0, thickness=None, drilling_alpha=0.05,
                                                  mass_scale=1.0, include_zdot=True, include_ad=True,
                                                  return_parts=False):
    """Assemble c_Z + c_ad from zeta-based body velocities.

    At each Gauss point, zeta_rows has one row per active generalized
    coordinate and represents Z_g^T.  The local body velocity is
    eta_g = zeta_rows.T @ qdot_active.
    """
    q = np.asarray(q, dtype=float).reshape(-1)
    qdot = np.asarray(qdot, dtype=float).reshape(q.shape)
    n_rods = route_c_multisection_infer_n_rods(q, x_nodes, rods_template=rods_template)
    if gauss_points is None:
        gauss_points = make_multisection_gauss_points_2x2(x_nodes, n_rods=n_rods)
    M6 = route_c_shell_area_inertia_matrix(
        density=density,
        thickness=thickness,
        drilling_alpha=drilling_alpha,
        mass_scale=mass_scale,
    )
    assembly_cache = route_c_multisection_make_assembly_cache(q, x_nodes, rods_template=rods_template, n_rods=n_rods)
    c = np.zeros_like(q)
    c_z = np.zeros_like(q)
    c_ad = np.zeros_like(q)
    need_second = bool(include_zdot)
    for gp in gauss_points:
        cache = route_c_multisection_zeta_taylor1_cache_local(
            q,
            gp,
            x_nodes,
            rods_template=rods_template,
            assembly_cache=assembly_cache,
            need_Bpcs=False,
            need_second=need_second,
        )
        active = np.asarray(cache["active_global"], dtype=int).reshape(-1)
        qdot_active = qdot[active]
        zeta_rows = cache["zeta"]
        eta = zeta_rows.T @ qdot_active
        local_z = np.zeros(active.size)
        local_ad = np.zeros(active.size)
        if include_zdot:
            a_z = np.einsum("i,j,ijc->c", qdot_active, qdot_active, cache["Z"], optimize=False)
            local_z = zeta_rows @ (M6 @ a_z)
        if include_ad:
            local_ad = -zeta_rows @ (ad_se3(eta).T @ (M6 @ eta))
        weight = float(gp["weight"])
        c[active] += weight * (local_z + local_ad)
        if return_parts:
            c_z[active] += weight * local_z
            c_ad[active] += weight * local_ad
    if return_parts:
        return c, c_z, c_ad
    return c

def route_c_demo_convective_inertia_force(q, qdot, density=None, thickness=None, drilling_alpha=None,
                                          mass_scale=None, include_zdot=True, include_ad=True,
                                          return_parts=False):
    return route_c_multisection_convective_inertia_force(
        q,
        qdot,
        route_c_demo_x_nodes(),
        rods_template=route_c_demo_rods_template(),
        gauss_points=route_c_demo_gauss_points(),
        density=ROUTE_C_DYN_DENSITY if density is None else density,
        thickness=ROUTE_C_DYN_THICKNESS if thickness is None else thickness,
        drilling_alpha=ROUTE_C_DYN_DRILLING_ALPHA if drilling_alpha is None else drilling_alpha,
        mass_scale=ROUTE_C_DYN_MASS_SCALE if mass_scale is None else mass_scale,
        include_zdot=include_zdot,
        include_ad=include_ad,
        return_parts=return_parts,
    )

def route_c_dynamic_damping_matrix(Mq, mass_damping=4.0, identity_damping=0.0):
    Mq = np.asarray(Mq, dtype=float)
    return float(mass_damping) * Mq + float(identity_damping) * np.eye(Mq.shape[0])

def route_c_centered_jacobian(fun, x, eps=1e-6):
    """Centered-difference Jacobian for experimental fully consistent dynamics."""
    x = np.asarray(x, dtype=float).reshape(-1)
    f0 = np.asarray(fun(x), dtype=float).reshape(-1)
    J = np.zeros((f0.size, x.size))
    eps = float(eps)
    for j in range(x.size):
        h = eps * max(1.0, abs(float(x[j])))
        dx = np.zeros_like(x)
        dx[j] = h
        J[:, j] = (np.asarray(fun(x + dx), dtype=float).reshape(-1) - np.asarray(fun(x - dx), dtype=float).reshape(-1)) / (2.0 * h)
    return J

def solve_route_c_implicit_dynamics(q_initial, endpoint_loads, target_lambda=1.0, dt=0.04,
                                    ramp_steps=80, hold_steps=80, newton_max_iter=12,
                                    tol=1e-7, static_tol=1e-5, velocity_tol=1e-5,
                                    regularization=1e-8, mass_damping=4.0, identity_damping=0.0,
                                    max_step_norm=0.35, line_search_trials=8, store_every=1,
                                    max_total_steps=None, velocity_decay=1.0, kinetic_damping=False,
                                    external_mode="follower", tangent_mode="full",
                                    convective_inertia=False, convective_mode="lagged",
                                    convective_zdot=True, convective_ad=True,
                                    fully_fd_eps=1e-6,
                                    verbose=True):
    """Implicit Euler dynamics / dynamic relaxation solved by Newton.

    The dynamic tangent is Kint - Kext + M/dt^2 + D/dt.  M is frozen at the
    beginning of every time step.  Optional convective inertia adds
    c_Z + c_ad to the residual without using numerical differentiation.
    """
    q = np.asarray(q_initial, dtype=float).reshape(-1).copy()
    v = np.zeros_like(q)
    dt = float(dt)
    target_lambda = float(target_lambda)
    ramp_steps = int(ramp_steps)
    hold_steps = int(hold_steps)
    planned_steps = max(1, ramp_steps + hold_steps)
    total_steps = planned_steps if max_total_steps is None else max(1, int(max_total_steps))
    if total_steps < ramp_steps:
        total_steps = ramp_steps
    velocity_decay = float(velocity_decay)
    if velocity_decay < 0.0 or velocity_decay > 1.0:
        raise ValueError("velocity_decay must be in [0, 1].")
    kinetic_damping = bool(kinetic_damping)
    convective_inertia = bool(convective_inertia)
    convective_mode = str(convective_mode).lower()
    if convective_mode not in ("lagged", "implicit", "fully_fd"):
        raise ValueError("convective_mode must be 'lagged', 'implicit', or 'fully_fd'.")
    if convective_mode == "fully_fd":
        convective_inertia = True
    fdead = route_c_demo_dead_load_generalized_force(q_initial, endpoint_loads)
    history = []
    states = [{"step": 0, "time": 0.0, "lambda": 0.0, "q": q.copy(), "v": v.copy(), "total_residual": 0.0, "dynamic_residual": 0.0, "static_residual": 0.0, "quasi_residual": 0.0, "velocity_norm": 0.0}]
    wall0 = time.perf_counter()
    failed_step = None
    relaxed = False
    tangent_time = 0.0
    mass_time = 0.0
    kinetic_resets = 0
    prev_prev_step_kinetic = -np.inf
    prev_step_kinetic = 0.0
    completed_steps = 0

    for step in range(1, total_steps + 1):
        lam = target_lambda * min(1.0, step / max(1, ramp_steps))
        q_prev = q.copy()
        v_prev = v.copy()
        q_new = q_prev + dt * v_prev
        if convective_inertia and convective_mode == "lagged":
            c_lagged, c_z_lagged, c_ad_lagged = route_c_demo_convective_inertia_force(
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
        step_converged = False
        it = -1

        def convective_force_only(q_candidate, vel_candidate):
            if not convective_inertia:
                return np.zeros_like(q)
            if convective_mode == "lagged":
                return c_lagged
            return route_c_demo_convective_inertia_force(
                q_candidate,
                vel_candidate,
                include_zdot=convective_zdot,
                include_ad=convective_ad,
                return_parts=False,
            )

        def dynamic_residual_only(q_candidate):
            q_candidate = np.asarray(q_candidate, dtype=float).reshape(-1)
            acc = (q_candidate - q_prev - dt * v_prev) / (dt * dt)
            vel = (q_candidate - q_prev) / dt
            Mloc = route_c_demo_mass_matrix(q_candidate)
            Dloc = route_c_dynamic_damping_matrix(Mloc, mass_damping=mass_damping, identity_damping=identity_damping)
            fext = route_c_demo_external_force_for_solve(
                q_candidate,
                lam,
                fdead_target=fdead,
                endpoint_loads=endpoint_loads,
                external_mode=external_mode,
            )
            cconv = convective_force_only(q_candidate, vel)
            return Mloc @ acc + cconv + Dloc @ vel + route_c_demo_internal_force(q_candidate) - fext

        for it in range(int(newton_max_iter)):
            iter_t0 = time.perf_counter()
            t0 = time.perf_counter()
            fint, Kint, _, _ = _route_c_demo_internal_force_tangent_for_solve(
                q_new,
                return_parts=False,
                tangent_mode=tangent_mode,
            )
            fext, Kext = route_c_demo_external_force_tangent_for_solve(
                q_new,
                lam,
                fdead_target=fdead,
                endpoint_loads=endpoint_loads,
                external_mode=external_mode,
            )
            tangent_dt = time.perf_counter() - t0
            tangent_time += tangent_dt
            acc = (q_new - q_prev - dt * v_prev) / (dt * dt)
            vel = (q_new - q_prev) / dt
            Mq_iter = route_c_demo_mass_matrix(q_new)
            Dq_iter = route_c_dynamic_damping_matrix(Mq_iter, mass_damping=mass_damping, identity_damping=identity_damping)
            if convective_inertia and convective_mode == "implicit":
                cconv, c_z, c_ad = route_c_demo_convective_inertia_force(
                    q_new,
                    vel,
                    include_zdot=convective_zdot,
                    include_ad=convective_ad,
                    return_parts=True,
                )
            elif convective_mode == "fully_fd":
                cconv, c_z, c_ad = route_c_demo_convective_inertia_force(
                    q_new,
                    vel,
                    include_zdot=convective_zdot,
                    include_ad=convective_ad,
                    return_parts=True,
                )
            elif convective_inertia:
                cconv, c_z, c_ad = c_lagged, c_z_lagged, c_ad_lagged
            else:
                cconv = c_z = c_ad = np.zeros_like(q)
            Rdyn = Mq_iter @ acc + cconv + Dq_iter @ vel + fint - fext
            Rstatic = fint - fext
            dyn_norm = float(np.linalg.norm(Rdyn))
            quasi_norm = float(np.linalg.norm(Rstatic))
            vel_norm = float(np.linalg.norm(vel))
            kinetic = float(0.5 * vel @ (Mq_iter @ vel))
            conv_norm = float(np.linalg.norm(cconv))
            conv_z_norm = float(np.linalg.norm(c_z))
            conv_ad_norm = float(np.linalg.norm(c_ad))
            history.append({
                "step": step,
                "iter": it,
                "time": step * dt,
                "lambda": float(lam),
                "total_residual": dyn_norm,
                "dynamic_residual": dyn_norm,
                "static_residual": quasi_norm,
                "quasi_residual": quasi_norm,
                "velocity_norm": vel_norm,
                "convective_norm": conv_norm,
                "convective_z_norm": conv_z_norm,
                "convective_ad_norm": conv_ad_norm,
                "kinetic": kinetic,
                "alpha": 0.0,
                "raw_dq_norm": 0.0,
                "used_dq_norm": 0.0,
                "tangent_s": tangent_dt,
                "iter_s": 0.0,
            })
            if verbose:
                conv_text = f", ||c||={conv_norm:.6e}" if convective_inertia else ""
                print(
                    f"Route C dynamic step {step:03d}/{total_steps}, iter {it:02d}, "
                    f"lambda={lam:.6f}, ||Rdyn||={dyn_norm:.6e}, "
                    f"||Rstatic||={quasi_norm:.6e}, ||v||={vel_norm:.6e}{conv_text}, "
                    f"tangent={tangent_dt:.3f}s",
                    flush=True,
                )
            if dyn_norm < tol:
                step_converged = True
                history[-1]["iter_s"] = time.perf_counter() - iter_t0
                break

            if convective_mode == "fully_fd":
                Kdyn = route_c_centered_jacobian(dynamic_residual_only, q_new, eps=fully_fd_eps)
                Kdyn = Kdyn + float(regularization) * np.eye(q.size)
            else:
                Kdyn = Kint - Kext + Mq_iter / (dt * dt) + Dq_iter / dt + float(regularization) * np.eye(q.size)
            try:
                dq = scipy_solve(Kdyn, -Rdyn, assume_a="gen", check_finite=False)
                solve_method = "solve"
            except np.linalg.LinAlgError:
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
                R_trial = dynamic_residual_only(q_trial)
                trial_norm = float(np.linalg.norm(R_trial))
                if np.isfinite(trial_norm) and trial_norm < best_norm:
                    best_norm = trial_norm
                    best_q = q_trial
                    best_alpha = alpha
                if np.isfinite(trial_norm) and trial_norm < dyn_norm:
                    break
                alpha *= 0.5
            if best_q is None or best_norm >= dyn_norm:
                if verbose:
                    print(
                        f"    dynamic line search failed after {trials} trials; "
                        f"best ||Rdyn||={best_norm:.6e}, method={solve_method}",
                        flush=True,
                    )
                failed_step = step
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
                    f"    accept dynamic Newton alpha={best_alpha:.3e}, "
                    f"trial ||Rdyn||={best_norm:.6e}, raw ||dq||={raw_norm:.3e}, used ||dq||={used_norm:.3e}",
                    flush=True,
                )

        if failed_step is not None:
            q = q_new
            v = (q - q_prev) / dt
            break
        if not step_converged:
            failed_step = step
            q = q_new
            v = (q - q_prev) / dt
            break

        q = q_new
        v = (q - q_prev) / dt
        raw_velocity_norm = float(np.linalg.norm(v))
        Mq_step = route_c_demo_mass_matrix(q)
        step_kinetic = float(0.5 * v @ (Mq_step @ v))
        kinetic_reset = False
        if step > ramp_steps and kinetic_damping and step_kinetic < prev_step_kinetic and prev_step_kinetic > prev_prev_step_kinetic:
            v = np.zeros_like(v)
            step_kinetic = 0.0
            kinetic_reset = True
            kinetic_resets += 1
        if step > ramp_steps and velocity_decay < 1.0:
            v *= velocity_decay
            step_kinetic *= velocity_decay * velocity_decay
        prev_prev_step_kinetic, prev_step_kinetic = prev_step_kinetic, step_kinetic
        completed_steps = step
        fext_now = route_c_demo_external_force_for_solve(
            q,
            lam,
            fdead_target=fdead,
            endpoint_loads=endpoint_loads,
            external_mode=external_mode,
        )
        quasi_residual = float(np.linalg.norm(route_c_demo_internal_force(q) - fext_now))
        accepted_dynamic_residual = float(history[-1].get("total_residual", history[-1].get("dynamic_residual", np.nan))) if history else np.nan
        velocity_norm = float(np.linalg.norm(v))
        if store_every and (step % int(store_every) == 0 or step == total_steps or kinetic_reset):
            states.append({
                "step": step,
                "time": step * dt,
                "lambda": float(lam),
                "q": q.copy(),
                "v": v.copy(),
                "total_residual": accepted_dynamic_residual,
                "dynamic_residual": accepted_dynamic_residual,
                "static_residual": quasi_residual,
                "quasi_residual": quasi_residual,
                "velocity_norm": velocity_norm,
                "raw_velocity_norm": raw_velocity_norm,
                "kinetic": step_kinetic,
                "kinetic_reset": kinetic_reset,
            })
        if verbose:
            reset_text = ", kinetic reset" if kinetic_reset else ""
            print(
                f"Route C dynamic accepted step {step:03d}: lambda={lam:.6f}, "
                f"||Rdyn||={accepted_dynamic_residual:.6e}, ||Rstatic||={quasi_residual:.6e}, "
                f"||v||={velocity_norm:.6e}, "
                f"kinetic={step_kinetic:.6e}{reset_text}, wall={time.perf_counter() - wall0:.3f}s",
                flush=True,
            )
        if step > ramp_steps and quasi_residual < static_tol and velocity_norm < velocity_tol:
            relaxed = True
            break

    final_lambda = float(lam if history else 0.0)
    final_fext = route_c_demo_external_force_for_solve(
        q,
        final_lambda,
        fdead_target=fdead,
        endpoint_loads=endpoint_loads,
        external_mode=external_mode,
    )
    final_quasi = float(np.linalg.norm(route_c_demo_internal_force(q) - final_fext))
    return {
        "q": q,
        "v": v,
        "loads": endpoint_loads,
        "history": history,
        "states": states,
        "converged": failed_step is None,
        "relaxed": bool(relaxed),
        "failed_step": failed_step,
        "lambda": final_lambda,
        "total_residual": float(history[-1].get("total_residual", history[-1].get("dynamic_residual", 0.0)) if history else 0.0),
        "dynamic_residual": float(history[-1].get("dynamic_residual", history[-1].get("total_residual", 0.0)) if history else 0.0),
        "static_residual": final_quasi,
        "quasi_residual": final_quasi,
        "velocity_norm": float(np.linalg.norm(v)),
        "wall_time": time.perf_counter() - wall0,
        "tangent_time": tangent_time,
        "mass_time": mass_time,
        "dt": dt,
        "planned_steps": int(planned_steps),
        "max_total_steps": int(total_steps),
        "completed_steps": int(completed_steps),
        "kinetic_resets": int(kinetic_resets),
        "velocity_decay": float(velocity_decay),
        "kinetic_damping": bool(kinetic_damping),
        "convective_inertia": bool(convective_inertia),
        "convective_mode": convective_mode,
        "convective_zdot": bool(convective_zdot),
        "convective_ad": bool(convective_ad),
    }

def route_c_dynamic_static_polish(q_initial, endpoint_loads, lam=1.0, fdead_target=None,
                                  max_iter=30, tol=1e-7, regularization=1e-8,
                                  max_step_norm=0.35, external_mode="follower",
                                  tangent_mode="full", verbose=True):
    """Strict fixed-load Newton polish after dynamic relaxation.

    This is useful when dynamics jumps through a load-control fold and lands near
    a stable post-jump branch.  It still uses analytic Kint and analytic Kext.
    """
    q = np.asarray(q_initial, dtype=float).reshape(-1).copy()
    lam = float(lam)
    if fdead_target is None:
        fdead_target = route_c_demo_dead_load_generalized_force(q, endpoint_loads)
    history = []
    best_q = q.copy()
    best_residual = np.inf
    wall0 = time.perf_counter()
    tangent_time = 0.0
    for it in range(int(max_iter)):
        t0 = time.perf_counter()
        fint, Kint, _, _ = _route_c_demo_internal_force_tangent_for_solve(
            q, return_parts=False, tangent_mode=tangent_mode
        )
        fext, Kext = route_c_demo_external_force_tangent_for_solve(
            q, lam, fdead_target=fdead_target, endpoint_loads=endpoint_loads, external_mode=external_mode
        )
        tangent_dt = time.perf_counter() - t0
        tangent_time += tangent_dt
        R = fint - fext
        Rnorm = float(np.linalg.norm(R))
        if Rnorm < best_residual:
            best_residual = Rnorm
            best_q = q.copy()
        history.append({"iter": it, "residual": Rnorm, "alpha": 0.0, "tangent_s": tangent_dt})
        if verbose:
            print(f"Route C dynamic static-polish iter {it:02d}, lambda={lam:.6f}, ||R||={Rnorm:.6e}, tangent={tangent_dt:.3f}s", flush=True)
        if Rnorm < tol:
            return {
                "q": q,
                "converged": True,
                "residual": Rnorm,
                "best_q": best_q,
                "best_residual": best_residual,
                "history": history,
                "wall_time": time.perf_counter() - wall0,
                "tangent_time": tangent_time,
            }
        K = Kint - Kext + float(regularization) * np.eye(q.size)
        try:
            dq = scipy_solve(K, -R, assume_a="gen", check_finite=False)
            solve_method = "solve"
        except np.linalg.LinAlgError:
            dq = np.linalg.lstsq(K, -R, rcond=None)[0]
            solve_method = "lstsq"
        raw_norm = float(np.linalg.norm(dq))
        if max_step_norm is not None and raw_norm > float(max_step_norm):
            dq *= float(max_step_norm) / raw_norm
            solve_method += "+clip"
        used_norm = float(np.linalg.norm(dq))
        alpha = 1.0
        accepted = False
        trial_best_q = None
        trial_best_norm = np.inf
        trial_best_alpha = 0.0
        while alpha >= 1e-8:
            q_trial = q + alpha * dq
            fext_trial = route_c_demo_external_force_for_solve(
                q_trial, lam, fdead_target=fdead_target, endpoint_loads=endpoint_loads, external_mode=external_mode
            )
            trial_norm = float(np.linalg.norm(route_c_demo_internal_force(q_trial) - fext_trial))
            if np.isfinite(trial_norm) and trial_norm < trial_best_norm:
                trial_best_norm = trial_norm
                trial_best_q = q_trial
                trial_best_alpha = alpha
            if np.isfinite(trial_norm) and trial_norm < Rnorm:
                accepted = True
                break
            alpha *= 0.5
        history[-1].update({
            "raw_dq_norm": raw_norm,
            "used_dq_norm": used_norm,
            "solve_method": solve_method,
            "trial_residual": trial_best_norm,
            "alpha": trial_best_alpha,
        })
        if not accepted or trial_best_q is None:
            if verbose:
                print(f"    static-polish failed descent, best ||R||={trial_best_norm:.6e}", flush=True)
            break
        q = trial_best_q
    return {
        "q": best_q,
        "converged": False,
        "residual": best_residual,
        "best_q": best_q,
        "best_residual": best_residual,
        "history": history,
        "wall_time": time.perf_counter() - wall0,
        "tangent_time": tangent_time,
    }

def solve_route_c_implicit_newmark_dynamics(q_initial, endpoint_loads, target_lambda=1.0, dt=0.04,
                                            ramp_steps=80, hold_steps=80, newton_max_iter=12,
                                            tol=1e-7, static_tol=1e-5, velocity_tol=1e-5,
                                            regularization=1e-8, mass_damping=4.0, identity_damping=0.0,
                                            max_step_norm=0.35, line_search_trials=8, store_every=1,
                                            max_total_steps=None, velocity_decay=1.0, kinetic_damping=False,
                                            external_mode="follower", tangent_mode="full",
                                            beta=0.25, gamma=0.5,
                                            convective_inertia=False, convective_mode="lagged",
                                            convective_zdot=True, convective_ad=True,
                                            fully_fd_eps=1e-6,
                                            verbose=True):
    """Newton-solved implicit Newmark dynamics.

    Unknown is q_{n+1}.  With Newmark parameters beta/gamma,
    a(q) = (q - q_n - dt v_n - dt^2(1/2-beta)a_n)/(beta dt^2)
    v(q) = v_n + dt((1-gamma)a_n + gamma a(q)).

    The Newton matrix is Kint - Kext + M/(beta dt^2) + gamma D/(beta dt),
    with M frozen at q_n.  Optional convective inertia adds c_Z + c_ad to
    the residual without numerical differentiation.
    """
    q = np.asarray(q_initial, dtype=float).reshape(-1).copy()
    v = np.zeros_like(q)
    a = np.zeros_like(q)
    dt = float(dt)
    beta = float(beta)
    gamma = float(gamma)
    if beta <= 0.0 or gamma <= 0.0:
        raise ValueError("Newmark beta and gamma must be positive.")
    target_lambda = float(target_lambda)
    ramp_steps = int(ramp_steps)
    hold_steps = int(hold_steps)
    planned_steps = max(1, ramp_steps + hold_steps)
    total_steps = planned_steps if max_total_steps is None else max(1, int(max_total_steps))
    if total_steps < ramp_steps:
        total_steps = ramp_steps
    velocity_decay = float(velocity_decay)
    if velocity_decay < 0.0 or velocity_decay > 1.0:
        raise ValueError("velocity_decay must be in [0, 1].")
    kinetic_damping = bool(kinetic_damping)
    convective_inertia = bool(convective_inertia)
    convective_mode = str(convective_mode).lower()
    if convective_mode not in ("lagged", "implicit", "fully_fd"):
        raise ValueError("convective_mode must be 'lagged', 'implicit', or 'fully_fd'.")
    if convective_mode == "fully_fd":
        convective_inertia = True
    fdead = route_c_demo_dead_load_generalized_force(q_initial, endpoint_loads)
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
    }]
    wall0 = time.perf_counter()
    failed_step = None
    relaxed = False
    tangent_time = 0.0
    mass_time = 0.0
    kinetic_resets = 0
    prev_prev_step_kinetic = -np.inf
    prev_step_kinetic = 0.0
    completed_steps = 0

    inv_beta_dt2 = 1.0 / (beta * dt * dt)
    gamma_over_beta_dt = gamma / (beta * dt)

    for step in range(1, total_steps + 1):
        lam = target_lambda * min(1.0, step / max(1, ramp_steps))
        q_prev = q.copy()
        v_prev = v.copy()
        a_prev = a.copy()
        q_new = q_prev + dt * v_prev + 0.5 * dt * dt * a_prev
        if convective_inertia and convective_mode == "lagged":
            c_lagged, c_z_lagged, c_ad_lagged = route_c_demo_convective_inertia_force(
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
        step_converged = False
        it = -1

        def acc_vel_from_q(q_candidate):
            q_candidate = np.asarray(q_candidate, dtype=float).reshape(-1)
            acc = (q_candidate - q_prev - dt * v_prev - dt * dt * (0.5 - beta) * a_prev) * inv_beta_dt2
            vel = v_prev + dt * ((1.0 - gamma) * a_prev + gamma * acc)
            return acc, vel

        def convective_force_only(q_candidate, vel_candidate):
            if not convective_inertia:
                return np.zeros_like(q)
            if convective_mode == "lagged":
                return c_lagged
            return route_c_demo_convective_inertia_force(
                q_candidate,
                vel_candidate,
                include_zdot=convective_zdot,
                include_ad=convective_ad,
                return_parts=False,
            )

        def dynamic_residual_only(q_candidate):
            q_candidate = np.asarray(q_candidate, dtype=float).reshape(-1)
            acc, vel = acc_vel_from_q(q_candidate)
            Mloc = route_c_demo_mass_matrix(q_candidate)
            Dloc = route_c_dynamic_damping_matrix(Mloc, mass_damping=mass_damping, identity_damping=identity_damping)
            fext = route_c_demo_external_force_for_solve(
                q_candidate,
                lam,
                fdead_target=fdead,
                endpoint_loads=endpoint_loads,
                external_mode=external_mode,
            )
            cconv = convective_force_only(q_candidate, vel)
            return Mloc @ acc + cconv + Dloc @ vel + route_c_demo_internal_force(q_candidate) - fext

        for it in range(int(newton_max_iter)):
            iter_t0 = time.perf_counter()
            t0 = time.perf_counter()
            fint, Kint, _, _ = _route_c_demo_internal_force_tangent_for_solve(
                q_new,
                return_parts=False,
                tangent_mode=tangent_mode,
            )
            fext, Kext = route_c_demo_external_force_tangent_for_solve(
                q_new,
                lam,
                fdead_target=fdead,
                endpoint_loads=endpoint_loads,
                external_mode=external_mode,
            )
            tangent_dt = time.perf_counter() - t0
            tangent_time += tangent_dt
            acc, vel = acc_vel_from_q(q_new)
            Mq_iter = route_c_demo_mass_matrix(q_new)
            Dq_iter = route_c_dynamic_damping_matrix(Mq_iter, mass_damping=mass_damping, identity_damping=identity_damping)
            if convective_inertia and convective_mode == "implicit":
                cconv, c_z, c_ad = route_c_demo_convective_inertia_force(
                    q_new,
                    vel,
                    include_zdot=convective_zdot,
                    include_ad=convective_ad,
                    return_parts=True,
                )
            elif convective_mode == "fully_fd":
                cconv, c_z, c_ad = route_c_demo_convective_inertia_force(
                    q_new,
                    vel,
                    include_zdot=convective_zdot,
                    include_ad=convective_ad,
                    return_parts=True,
                )
            elif convective_inertia:
                cconv, c_z, c_ad = c_lagged, c_z_lagged, c_ad_lagged
            else:
                cconv = c_z = c_ad = np.zeros_like(q)
            Rdyn = Mq_iter @ acc + cconv + Dq_iter @ vel + fint - fext
            Rstatic = fint - fext
            dyn_norm = float(np.linalg.norm(Rdyn))
            quasi_norm = float(np.linalg.norm(Rstatic))
            vel_norm = float(np.linalg.norm(vel))
            acc_norm = float(np.linalg.norm(acc))
            kinetic = float(0.5 * vel @ (Mq_iter @ vel))
            conv_norm = float(np.linalg.norm(cconv))
            conv_z_norm = float(np.linalg.norm(c_z))
            conv_ad_norm = float(np.linalg.norm(c_ad))
            history.append({
                "step": step,
                "iter": it,
                "time": step * dt,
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
            })
            if verbose:
                conv_text = f", ||c||={conv_norm:.6e}" if convective_inertia else ""
                print(
                    f"Route C Newmark step {step:03d}/{total_steps}, iter {it:02d}, "
                    f"lambda={lam:.6f}, ||Rdyn||={dyn_norm:.6e}, "
                    f"||Rstatic||={quasi_norm:.6e}, ||v||={vel_norm:.6e}, "
                    f"||a||={acc_norm:.6e}{conv_text}, tangent={tangent_dt:.3f}s",
                    flush=True,
                )
            if dyn_norm < tol:
                step_converged = True
                history[-1]["iter_s"] = time.perf_counter() - iter_t0
                break

            if convective_mode == "fully_fd":
                Kdyn = route_c_centered_jacobian(dynamic_residual_only, q_new, eps=fully_fd_eps)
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
            except np.linalg.LinAlgError:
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
                R_trial = dynamic_residual_only(q_trial)
                trial_norm = float(np.linalg.norm(R_trial))
                if np.isfinite(trial_norm) and trial_norm < best_norm:
                    best_norm = trial_norm
                    best_q = q_trial
                    best_alpha = alpha
                if np.isfinite(trial_norm) and trial_norm < dyn_norm:
                    break
                alpha *= 0.5
            if best_q is None or best_norm >= dyn_norm:
                if verbose:
                    print(
                        f"    Newmark line search failed after {trials} trials; "
                        f"best ||Rdyn||={best_norm:.6e}, method={solve_method}",
                        flush=True,
                    )
                failed_step = step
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

        if failed_step is not None:
            q = q_new
            a, v = acc_vel_from_q(q)
            break
        if not step_converged:
            failed_step = step
            q = q_new
            a, v = acc_vel_from_q(q)
            break

        q = q_new
        a, v = acc_vel_from_q(q)
        raw_velocity_norm = float(np.linalg.norm(v))
        raw_acceleration_norm = float(np.linalg.norm(a))
        Mq_step = route_c_demo_mass_matrix(q)
        step_kinetic = float(0.5 * v @ (Mq_step @ v))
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
        completed_steps = step
        fext_now = route_c_demo_external_force_for_solve(
            q,
            lam,
            fdead_target=fdead,
            endpoint_loads=endpoint_loads,
            external_mode=external_mode,
        )
        quasi_residual = float(np.linalg.norm(route_c_demo_internal_force(q) - fext_now))
        accepted_dynamic_residual = float(history[-1].get("total_residual", history[-1].get("dynamic_residual", np.nan))) if history else np.nan
        velocity_norm = float(np.linalg.norm(v))
        acceleration_norm = float(np.linalg.norm(a))
        if store_every and (step % int(store_every) == 0 or step == total_steps or kinetic_reset):
            states.append({
                "step": step,
                "time": step * dt,
                "lambda": float(lam),
                "q": q.copy(),
                "v": v.copy(),
                "a": a.copy(),
                "total_residual": accepted_dynamic_residual,
                "dynamic_residual": accepted_dynamic_residual,
                "static_residual": quasi_residual,
                "quasi_residual": quasi_residual,
                "velocity_norm": velocity_norm,
                "raw_velocity_norm": raw_velocity_norm,
                "acceleration_norm": acceleration_norm,
                "raw_acceleration_norm": raw_acceleration_norm,
                "kinetic": step_kinetic,
                "kinetic_reset": kinetic_reset,
            })
        if verbose:
            reset_text = ", kinetic reset" if kinetic_reset else ""
            print(
                f"Route C Newmark accepted step {step:03d}: lambda={lam:.6f}, "
                f"||Rdyn||={accepted_dynamic_residual:.6e}, ||Rstatic||={quasi_residual:.6e}, "
                f"||v||={velocity_norm:.6e}, ||a||={acceleration_norm:.6e}, "
                f"kinetic={step_kinetic:.6e}{reset_text}, wall={time.perf_counter() - wall0:.3f}s",
                flush=True,
            )
        if step > ramp_steps and quasi_residual < static_tol and velocity_norm < velocity_tol:
            relaxed = True
            break

    final_lambda = float(lam if history else 0.0)
    final_fext = route_c_demo_external_force_for_solve(
        q,
        final_lambda,
        fdead_target=fdead,
        endpoint_loads=endpoint_loads,
        external_mode=external_mode,
    )
    final_quasi = float(np.linalg.norm(route_c_demo_internal_force(q) - final_fext))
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
        "total_residual": float(history[-1].get("total_residual", history[-1].get("dynamic_residual", 0.0)) if history else 0.0),
        "dynamic_residual": float(history[-1].get("dynamic_residual", history[-1].get("total_residual", 0.0)) if history else 0.0),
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
        "velocity_decay": float(velocity_decay),
        "kinetic_damping": bool(kinetic_damping),
        "integrator": "newmark",
        "newmark_beta": beta,
        "newmark_gamma": gamma,
        "convective_inertia": bool(convective_inertia),
        "convective_mode": convective_mode,
        "convective_zdot": bool(convective_zdot),
        "convective_ad": bool(convective_ad),
    }

def solve_route_c_dynamic_relaxation(q_initial, endpoint_loads, **kwargs):
    """Alias for the simplified implicit dynamics solver used as dynamic relaxation."""
    return solve_route_c_implicit_dynamics(q_initial, endpoint_loads, **kwargs)

def plot_route_c_dynamic_history(result, title="Route C implicit dynamics / dynamic relaxation"):
    hist = result["history"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
    if hist:
        x = np.arange(len(hist))
        axes[0].semilogy(x, [max(row.get("total_residual", row.get("dynamic_residual", 0.0)), 1e-16) for row in hist], marker="o", ms=2, label="total dynamic residual")
        axes[0].semilogy(x, [max(row.get("static_residual", row.get("quasi_residual", 0.0)), 1e-16) for row in hist], marker="s", ms=2, label="static residual")
        axes[0].set_xlabel("Newton record")
        axes[0].set_ylabel("residual norm")
        axes[0].grid(True, which="both", alpha=0.25)
        axes[0].legend()
        axes[1].semilogy(x, [max(row["velocity_norm"], 1e-16) for row in hist], marker="o", ms=2, label="||v||")
        axes[1].semilogy(x, [max(row["kinetic"], 1e-16) for row in hist], marker="s", ms=2, label="kinetic")
        axes[1].set_xlabel("Newton record")
        axes[1].grid(True, which="both", alpha=0.25)
        axes[1].legend()
        axes[2].plot(x, [row["lambda"] for row in hist], marker="o", ms=2)
        axes[2].set_xlabel("Newton record")
        axes[2].set_ylabel("load factor lambda")
        axes[2].grid(True, alpha=0.25)
    fig.suptitle(title)
    plt.tight_layout()
    return fig, axes

def route_c_dynamic_animation_state_indices(result, every=1, max_frames=60):
    states = list(result.get("states", []))
    if not states:
        return []
    every = max(1, int(every))
    idx = list(range(0, len(states), every))
    if idx[-1] != len(states) - 1:
        idx.append(len(states) - 1)
    max_frames = max(2, int(max_frames))
    if len(idx) > max_frames:
        keep = np.linspace(0, len(idx) - 1, max_frames).round().astype(int)
        idx = [idx[i] for i in keep]
        idx = sorted(set(idx))
        if idx[-1] != len(states) - 1:
            idx.append(len(states) - 1)
    return idx



# Standalone defaults. The cylinder runner overwrites the demo-model accessors
# after constructing the requested rod ring and section grid.
L = 1.0
h = 1.0
rods = []

Xi0 = np.array([
    0.0, 0.0, 0.0,
    1.0, 0.0, 0.0,
    0.0, 0.0, 0.0,
    0.0, 1.0, 0.0,
], dtype=float)

E = 2.0e4
nu = 0.30
t_shell = 0.01
alpha_s = 5.0 / 6.0
alpha_t = 0.70
H = make_H_6parameter_physical(E, nu, t_shell, alpha_s=alpha_s, alpha_t=alpha_t)

ROUTE_C_EXTERNAL_LOAD_MODE = "follower"
ROUTE_C_INTERNAL_TANGENT_MODE = "full"

ROUTE_C_DYN_DENSITY = 1.0
ROUTE_C_DYN_THICKNESS = t_shell
ROUTE_C_DYN_DRILLING_ALPHA = 0.05
ROUTE_C_DYN_MASS_SCALE = 80.0
ROUTE_C_DYN_LUMPED_MASS = True
ROUTE_C_DYN_MASS_FLOOR = 1e-8
ROUTE_C_GRAVITY_ENABLED = False
ROUTE_C_GRAVITY = np.array([0.0, 0.0, -9.81], dtype=float)
ROUTE_C_GRAVITY_SCALE = 1.0
ROUTE_C_GRAVITY_RAMP_WITH_LOAD = False
