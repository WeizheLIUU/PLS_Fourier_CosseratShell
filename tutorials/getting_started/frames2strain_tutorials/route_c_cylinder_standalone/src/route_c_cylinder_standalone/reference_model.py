"""Stress-free Gauss-point reference model for the standalone cylinder demo."""

from __future__ import annotations

import numpy as np

def reference_xi_at_gauss(env: dict, q_ref: np.ndarray) -> list[np.ndarray]:
    x_nodes = env["route_c_demo_x_nodes"]()
    rods_template = env["route_c_demo_rods_template"]()
    assembly_cache = env["route_c_multisection_make_assembly_cache"](
        q_ref, x_nodes, rods_template=rods_template, n_rods=env["route_c_demo_n_rods"]()
    )
    out = []
    for gp in env["route_c_demo_gauss_points"]():
        out.append(np.asarray(env["route_c_multisection_Xi_at_gauss"](
            q_ref, gp, x_nodes, rods_template=rods_template, assembly_cache=assembly_cache
        ), dtype=float).reshape(12))
    return out


def install_gauss_reference_internal_model(env: dict, q_ref: np.ndarray) -> dict:
    """Use Xi(q_ref, gp) as the reference strain for each Gauss point."""
    x_nodes = env["route_c_demo_x_nodes"]()
    rods_template = env["route_c_demo_rods_template"]()
    gauss_points = env["route_c_demo_gauss_points"]()
    xi_ref_by_gp = reference_xi_at_gauss(env, q_ref)
    H = env["H"]
    cache_fn = env.get(
        "route_c_multisection_zeta_taylor1_cache_local",
        env["route_c_multisection_zeta_taylor1_cache"],
    )

    def internal_force_tangent(q, return_parts=True, tangent_mode=None):
        q = np.asarray(q, dtype=float).reshape(-1)
        mode = env.get("ROUTE_C_INTERNAL_TANGENT_MODE", "full") if tangent_mode is None else str(tangent_mode).lower()
        if mode not in ("full", "kmat", "material"):
            raise ValueError("tangent_mode must be 'full' or 'kmat/material'.")
        use_kgeo = mode == "full"
        n_rods = env["route_c_demo_n_rods"]()
        assembly_cache = env["route_c_multisection_make_assembly_cache"](
            q, x_nodes, rods_template=rods_template, n_rods=n_rods
        )
        f = np.zeros_like(q)
        if return_parts:
            Kmat = np.zeros((q.size, q.size))
            Kgeo = np.zeros((q.size, q.size))
        else:
            Kint = np.zeros((q.size, q.size))
        for gp, xi_ref in zip(gauss_points, xi_ref_by_gp):
            cache = cache_fn(
                q,
                gp,
                x_nodes,
                rods_template=rods_template,
                xi0_shell=xi_ref,
                assembly_cache=assembly_cache,
                need_Bpcs=True,
                need_second=use_kgeo,
            )
            w = float(gp["weight"])
            Bzeta = cache["Bzeta"]
            Bpcs = cache["Bpcs"]
            active = cache.get("active_global", None)
            if active is None or Bzeta.shape[1] == q.size:
                f += w * (Bzeta.T @ cache["S"])
                Kmat_loc = w * (Bzeta.T @ H @ Bpcs)
                Kgeo_loc = w * env["route_c_multisection_Kgeo_from_cache_vectorized"](cache) if use_kgeo else 0.0
                if return_parts:
                    Kmat += Kmat_loc
                    if use_kgeo:
                        Kgeo += Kgeo_loc
                else:
                    Kint += Kmat_loc + Kgeo_loc
            else:
                active = np.asarray(active, dtype=int).reshape(-1)
                aix = cache.get("active_ix", np.ix_(active, active))
                f[active] += w * (Bzeta.T @ cache["S"])
                Kmat_loc = w * (Bzeta.T @ H @ Bpcs)
                Kgeo_loc = w * env["route_c_multisection_Kgeo_from_cache_vectorized"](cache) if use_kgeo else 0.0
                if return_parts:
                    Kmat[aix] += Kmat_loc
                    if use_kgeo:
                        Kgeo[aix] += Kgeo_loc
                else:
                    Kint[aix] += Kmat_loc + Kgeo_loc
        if return_parts:
            Kint = Kmat + Kgeo
            return f, Kint, Kmat, Kgeo
        return f, Kint, None, None

    def internal_force(q):
        q = np.asarray(q, dtype=float).reshape(-1)
        n_rods = env["route_c_demo_n_rods"]()
        assembly_cache = env["route_c_multisection_make_assembly_cache"](
            q, x_nodes, rods_template=rods_template, n_rods=n_rods
        )
        f = np.zeros_like(q)
        for gp, xi_ref in zip(gauss_points, xi_ref_by_gp):
            cache = cache_fn(
                q,
                gp,
                x_nodes,
                rods_template=rods_template,
                xi0_shell=xi_ref,
                assembly_cache=assembly_cache,
                need_Bpcs=False,
                need_second=False,
            )
            active = cache.get("active_global", None)
            if active is None or cache["Bzeta"].shape[1] == q.size:
                f += float(gp["weight"]) * (cache["Bzeta"].T @ cache["S"])
            else:
                active = np.asarray(active, dtype=int).reshape(-1)
                f[active] += float(gp["weight"]) * (cache["Bzeta"].T @ cache["S"])
        return f

    def internal_tangent(q):
        _, Kint, Kmat, Kgeo = internal_force_tangent(q, return_parts=True)
        return Kint, Kmat, Kgeo

    env["route_c_demo_internal_force"] = internal_force
    env["route_c_demo_internal_tangent"] = internal_tangent
    env["route_c_demo_internal_force_tangent"] = internal_force_tangent
    env["ROUTE_C_PATCH_REFERENCE_XI_BY_GP"] = xi_ref_by_gp
    return {
        "mode": "initial",
        "max_reference_xi_norm": float(max(np.linalg.norm(xi) for xi in xi_ref_by_gp)),
        "min_reference_xi_norm": float(min(np.linalg.norm(xi) for xi in xi_ref_by_gp)),
    }

