"""Pure NumPy speed patches for the Route C multi-section backend."""

from __future__ import annotations

import numpy as np


def _hat3_batch(v: np.ndarray) -> np.ndarray:
    """Batch 3-vector hat map, returning shape (..., 3, 3)."""
    v = np.asarray(v, dtype=float)
    out = np.zeros(v.shape[:-1] + (3, 3), dtype=float)
    out[..., 0, 1] = -v[..., 2]
    out[..., 0, 2] = v[..., 1]
    out[..., 1, 0] = v[..., 2]
    out[..., 1, 2] = -v[..., 0]
    out[..., 2, 0] = -v[..., 1]
    out[..., 2, 1] = v[..., 0]
    return out


def _cross_rows_const(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Row-wise cross(a_i, b) for a fixed 3-vector b."""
    a = np.asarray(a, dtype=float).reshape(-1, 3)
    b = np.asarray(b, dtype=float).reshape(3)
    out = np.empty_like(a)
    out[:, 0] = a[:, 1] * b[2] - a[:, 2] * b[1]
    out[:, 1] = a[:, 2] * b[0] - a[:, 0] * b[2]
    out[:, 2] = a[:, 0] * b[1] - a[:, 1] * b[0]
    return out


def _cross_const_rows(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Row-wise cross(a, b_i) for a fixed 3-vector a."""
    a = np.asarray(a, dtype=float).reshape(3)
    b = np.asarray(b, dtype=float).reshape(-1, 3)
    out = np.empty_like(b)
    out[:, 0] = a[1] * b[:, 2] - a[2] * b[:, 1]
    out[:, 1] = a[2] * b[:, 0] - a[0] * b[:, 2]
    out[:, 2] = a[0] * b[:, 1] - a[1] * b[:, 0]
    return out


def _d_right_jacobian_so3_batch(w: np.ndarray, dw_rows: np.ndarray) -> np.ndarray:
    """Rows of D J_r(w)[dw] for one fixed w and many dw rows."""
    w = np.asarray(w, dtype=float).reshape(3)
    dw_rows = np.asarray(dw_rows, dtype=float).reshape(-1, 3)
    W = _hat3_batch(w)
    dW = _hat3_batch(dw_rows)
    th = float(np.linalg.norm(w))
    if th < 1e-8:
        return -0.5 * dW + (1.0 / 6.0) * (
            np.matmul(W, dW) + np.matmul(dW, W)
        )
    c = float(np.cos(th))
    s = float(np.sin(th))
    dth = (dw_rows @ w) / th
    A = (1.0 - c) / (th * th)
    B = (th - s) / (th ** 3)
    dA_dth = (th * s - 2.0 * (1.0 - c)) / (th ** 3)
    dB_dth = (th * (1.0 - c) - 3.0 * (th - s)) / (th ** 4)
    dA = dA_dth * dth
    dB = dB_dth * dth
    WW = W @ W
    return (
        -dA[:, None, None] * W
        - A * dW
        + dB[:, None, None] * WW
        + B * (np.matmul(W, dW) + np.matmul(dW, W))
    )


def _d_right_jacobian_inv_so3_batch(w: np.ndarray, dw_rows: np.ndarray) -> np.ndarray:
    """Rows of D J_r(w)^-1[dw] for one fixed w and many dw rows."""
    w = np.asarray(w, dtype=float).reshape(3)
    dw_rows = np.asarray(dw_rows, dtype=float).reshape(-1, 3)
    W = _hat3_batch(w)
    dW = _hat3_batch(dw_rows)
    th = float(np.linalg.norm(w))
    if th < 1e-8:
        return 0.5 * dW + (1.0 / 12.0) * (
            np.matmul(W, dW) + np.matmul(dW, W)
        )
    c = float(np.cos(th))
    s = float(np.sin(th))
    dth = (dw_rows @ w) / th
    coef = 1.0 / (th * th) - (1.0 + c) / (2.0 * th * s)
    num = 1.0 + c
    den = 2.0 * th * s
    dnum = -s
    dden = 2.0 * (s + th * c)
    dg = (dnum * den - num * dden) / (den * den)
    dcoef_dth = -2.0 / (th ** 3) - dg
    dcoef = dcoef_dth * dth
    return (
        0.5 * dW
        + dcoef[:, None, None] * (W @ W)
        + coef * (np.matmul(W, dW) + np.matmul(dW, W))
    )


def install_fast_route_c_kint(env: dict) -> None:
    """Install vectorized Bpcs assembly into a loaded Route C namespace."""
    def route_c_adT_rows_times_vector_fast(xi_rows, S):
        xi_rows = np.asarray(xi_rows, dtype=float).reshape(-1, 6)
        S = np.asarray(S, dtype=float).reshape(6)
        w = xi_rows[:, :3]
        v = xi_rows[:, 3:]
        a = S[:3]
        b = S[3:]
        top = _cross_const_rows(a, w) + _cross_const_rows(b, v)
        bottom = _cross_const_rows(b, w)
        return np.hstack([top, bottom])

    def route_c_multisection_jacobian_Xi_analytic_local_fast(
        q,
        gp,
        x_nodes,
        rods_template=None,
        assembly_cache=None,
        active_global=None,
        state=None,
    ):
        q = np.asarray(q, dtype=float).reshape(-1)
        if state is None:
            state = env["route_c_multisection_shell_strain_at_xy"](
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
        n_sections = env["route_c_multisection_count"](x_nodes)
        if active_global is None:
            active_global = env["route_c_multisection_active_dofs_for_rods"](
                (rod_left, rod_right), n_sections
            )
        active_global = np.asarray(active_global, dtype=int).reshape(-1)
        active_pos = env["_route_c_local_position_map"](active_global)
        active_key = env["_route_c_local_active_key"](active_global)
        q_sections = (
            assembly_cache["q_sections"]
            if assembly_cache is not None
            else env["unpack_q_multisection"](q, x_nodes)
        )

        st0 = state["rod0_state"]
        st1 = state["rod1_state"]
        R0, R1 = st0["R"], st1["R"]
        r0, r1 = st0["r"], st1["r"]
        xi0, xi1 = st0["xi"], st1["xi"]
        k0, G0 = xi0[:3], xi0[3:]
        k1, G1 = xi1[:3], xi1[3:]

        if assembly_cache is None:
            starts0, _ = env["route_c_multisection_rod_zeta_trace_exact_local"](
                q, rod_left, x_nodes, active_global, q_sections=q_sections
            )
            starts1, _ = env["route_c_multisection_rod_zeta_trace_exact_local"](
                q, rod_right, x_nodes, active_global, q_sections=q_sections
            )
        else:
            traces = assembly_cache.setdefault("exact_zeta_traces_local", {})
            key0 = (int(rod_left), active_key)
            key1 = (int(rod_right), active_key)
            if key0 not in traces:
                traces[key0] = env["route_c_multisection_rod_zeta_trace_exact_local"](
                    q, rod_left, x_nodes, active_global, q_sections=q_sections
                )
            if key1 not in traces:
                traces[key1] = env["route_c_multisection_rod_zeta_trace_exact_local"](
                    q, rod_right, x_nodes, active_global, q_sections=q_sections
                )
            starts0 = traces[key0][0]
            starts1 = traces[key1][0]

        if assembly_cache is None:
            z0 = env["route_c_multisection_rod_zeta_exact_local"](
                q, gp["x"], rod_left, x_nodes, active_global,
                trace_starts=starts0, q_sections=q_sections
            )["zeta"]
            z1 = env["route_c_multisection_rod_zeta_exact_local"](
                q, gp["x"], rod_right, x_nodes, active_global,
                trace_starts=starts1, q_sections=q_sections
            )["zeta"]
        else:
            values = assembly_cache.setdefault("exact_zeta_values_local", {})
            x_key = float(gp["x"])
            val_key0 = (int(rod_left), active_key, x_key)
            val_key1 = (int(rod_right), active_key, x_key)
            if val_key0 not in values:
                values[val_key0] = env["route_c_multisection_rod_zeta_exact_local"](
                    q, gp["x"], rod_left, x_nodes, active_global,
                    trace_starts=starts0, q_sections=q_sections
                )["zeta"]
            if val_key1 not in values:
                values[val_key1] = env["route_c_multisection_rod_zeta_exact_local"](
                    q, gp["x"], rod_right, x_nodes, active_global,
                    trace_starts=starts1, q_sections=q_sections
                )["zeta"]
            z0 = values[val_key0]
            z1 = values[val_key1]
        sec0 = env["_route_c_local_section_dof_indices"](
            rod_left, section, x_nodes, active_pos
        )
        sec1 = env["_route_c_local_section_dof_indices"](
            rod_right, section, x_nodes, active_pos
        )
        m = active_global.size
        dxi0_rows = env["_route_c_local_dxi_rows"](sec0, m)
        dxi1_rows = env["_route_c_local_dxi_rows"](sec1, m)

        C = R0.T @ R1
        Ct = C.T
        theta = env["so3_log"](C)
        Arot = env["so3_exp"](lam * theta)
        At = Arot.T
        P = env["so3_right_jacobian_inv"](theta)
        Jlam = env["so3_right_jacobian"](lam * theta)
        rel_kappa = k1 - Ct @ k0
        rel_kappa_theta = P @ rel_kappa
        mvec = (1.0 - lam) * G0 + lam * (C @ G1)
        h_strip = float(state["h_strip"])
        nvec = R0.T @ (r1 - r0) / h_strip
        R0t_dr = R0.T @ (r1 - r0)

        omega0, rho0 = z0[:, :3], z0[:, 3:]
        omega1, rho1 = z1[:, :3], z1[:, 3:]
        dk0, dG0 = dxi0_rows[:, :3], dxi0_rows[:, 3:]
        dk1, dG1 = dxi1_rows[:, :3], dxi1_rows[:, 3:]

        c_rows = omega1 - omega0 @ C
        dtheta_rows = c_rows @ P.T
        eta_rows = dtheta_rows @ (lam * Jlam.T)

        dP_rows = _d_right_jacobian_inv_so3_batch(theta, dtheta_rows)
        dJ_rows = _d_right_jacobian_so3_batch(lam * theta, lam * dtheta_rows)
        d_rel_kappa = dk1 + _cross_rows_const(c_rows, Ct @ k0) - dk0 @ C

        dP_rel = np.einsum("nij,j->ni", dP_rows, rel_kappa, optimize=False)
        dJ_rel_theta = np.einsum(
            "nij,j->ni", dJ_rows, rel_kappa_theta, optimize=False
        )
        rel_term = dJ_rel_theta + (dP_rel + d_rel_kappa @ P.T) @ Jlam.T
        delta_kappa_1 = (
            -_cross_rows_const(eta_rows, At @ k0)
            + dk0 @ At.T
            + lam * rel_term
        )

        dm = (
            (1.0 - lam) * dG0
            + lam * (_cross_rows_const(c_rows, G1) @ C.T + dG1 @ C.T)
        )
        delta_Gamma_1 = -_cross_rows_const(eta_rows, At @ mvec) + dm @ At.T
        delta_kappa_2 = dtheta_rows / h_strip
        dn = (-_cross_rows_const(omega0, R0t_dr) + rho1 @ C.T - rho0) / h_strip
        delta_Gamma_2 = -_cross_rows_const(eta_rows, At @ nvec) + dn @ At.T

        B = np.empty((12, m), dtype=float)
        B[:3, :] = delta_kappa_1.T
        B[3:6, :] = delta_Gamma_1.T
        B[6:9, :] = delta_kappa_2.T
        B[9:12, :] = delta_Gamma_2.T
        return B

    original = env.get("route_c_multisection_jacobian_Xi_analytic_local")
    if original is not None and "route_c_multisection_jacobian_Xi_analytic_local_reference" not in env:
        env["route_c_multisection_jacobian_Xi_analytic_local_reference"] = original
    env["route_c_multisection_jacobian_Xi_analytic_local"] = (
        route_c_multisection_jacobian_Xi_analytic_local_fast
    )
    original_adT = env.get("route_c_adT_rows_times_vector")
    if original_adT is not None and "route_c_adT_rows_times_vector_reference" not in env:
        env["route_c_adT_rows_times_vector_reference"] = original_adT
    env["route_c_adT_rows_times_vector"] = route_c_adT_rows_times_vector_fast
    env["ROUTE_C_FAST_KINT_PATCH"] = "vectorized_Bpcs_v1"
