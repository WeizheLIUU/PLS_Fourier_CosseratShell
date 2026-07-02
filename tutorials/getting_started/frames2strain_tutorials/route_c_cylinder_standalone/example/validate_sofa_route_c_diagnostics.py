#!/usr/bin/env python3
"""Compare the SOFA Route-C components against the standalone Python formulas."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve()
ROUTE_C_ROOT = HERE.parents[1]
REPO_ROOT = HERE.parents[7]
BUILD_LIB = REPO_ROOT / "build" / "lib"
PACKAGE_SRC = ROUTE_C_ROOT / "src"

if str(PACKAGE_SRC) not in sys.path:
    sys.path.insert(0, str(PACKAGE_SRC))

import Sofa
import Sofa.Simulation
import SofaRuntime

from route_c_cylinder_standalone.backend_loader import load_route_c_dynamic_environment
from route_c_cylinder_standalone.cylinder_demo import (
    install_cylindrical_model,
    install_periodic_cylinder_backend,
)
from route_c_cylinder_standalone.reference_model import install_gauss_reference_internal_model


N_RODS = 6
N_SECTIONS = 6
RADIUS = 0.05
LENGTH = 1.0
LOAD_FORCE = np.array([0.0, 0.0, -0.02], dtype=float)
LOAD_MOMENT = np.zeros(3)
LOAD_FRAME = "base"
LOAD_SCALE = 1.0
GRAVITY = np.array([0.0, 0.0, -9.81], dtype=float)
DENSITY = 1.0
THICKNESS = 0.01
DRILLING_ALPHA = 0.05
MASS_SCALE = 80.0
LUMPED_MASS = True
MASS_FLOOR = 1.0e-8
TOL = 2.0e-8


def _vec6_list(values: np.ndarray) -> list[list[float]]:
    return np.asarray(values, dtype=float).reshape(-1, 6).tolist()


def _component_vector(component, name: str) -> np.ndarray:
    data = component.findData(name)
    if data is None:
        raise RuntimeError(f"missing Data {name!r} on {component.getName()}")
    return np.asarray(list(data.value), dtype=float)


def _component_scalar(component, name: str) -> float:
    data = component.findData(name)
    if data is None:
        raise RuntimeError(f"missing Data {name!r} on {component.getName()}")
    return float(data.value)


def _reference_energy(env: dict, q: np.ndarray) -> float:
    x_nodes = env["route_c_demo_x_nodes"]()
    rods_template = env["route_c_demo_rods_template"]()
    gauss_points = env["route_c_demo_gauss_points"]()
    xi_ref_by_gp = env["ROUTE_C_PATCH_REFERENCE_XI_BY_GP"]
    cache_fn = env.get(
        "route_c_multisection_zeta_taylor1_cache_local",
        env["route_c_multisection_zeta_taylor1_cache"],
    )
    assembly_cache = env["route_c_multisection_make_assembly_cache"](
        q, x_nodes, rods_template=rods_template, n_rods=env["route_c_demo_n_rods"]()
    )
    energy = 0.0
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
        strain = np.asarray(cache["xi_pcs"], dtype=float).reshape(12) - np.asarray(xi_ref, dtype=float).reshape(12)
        energy += 0.5 * float(gp["weight"]) * float(strain @ np.asarray(cache["S"], dtype=float).reshape(12))
    return float(energy)


def _make_sofa_scene(q_ref: np.ndarray, q_test: np.ndarray, qdot: np.ndarray):
    if BUILD_LIB.exists():
        SofaRuntime.PluginRepository.addFirstPath(str(BUILD_LIB))
    for plugin in (
        "Sofa.Component.StateContainer",
        "Sofa.Component.Mass",
        "Cosserat",
    ):
        SofaRuntime.importPlugin(plugin)

    root = Sofa.Core.Node("root")
    root.gravity = GRAVITY.tolist()
    node = root.addChild("route_c_q")
    node.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=_vec6_list(q_test),
        rest_position=_vec6_list(q_ref),
        velocity=_vec6_list(qdot),
    )
    shell = node.addObject(
        "RouteCShellHookeLawForceField",
        template="Vec6d",
        name="route_c_shell_force",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=RADIUS,
        youngModulus=2.0e4,
        poissonRatio=0.30,
        shellThickness=THICKNESS,
        shearCorrection=5.0 / 6.0,
        drillingCorrection=0.70,
        useGeometricStiffness=True,
        enableDiagnostics=True,
    )
    mass = node.addObject(
        "RouteCZetaMass",
        template="Vec6d",
        name="route_c_zeta_mass",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=RADIUS,
        density=DENSITY,
        shellThickness=THICKNESS,
        drillingAlpha=DRILLING_ALPHA,
        massScale=MASS_SCALE,
        lumped=LUMPED_MASS,
        massFloor=MASS_FLOOR,
        enableGravity=True,
        useContextGravity=False,
        gravity=GRAVITY.tolist(),
        useGravityTangent=True,
        enableConvectiveInertia=True,
        includeZDot=True,
        includeAd=True,
        enableDiagnostics=True,
    )
    wrench = node.addObject(
        "RouteCPointWrenchForceField",
        template="Vec6d",
        name="route_c_point_wrench",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=RADIUS,
        rods=list(range(N_RODS)),
        section=N_SECTIONS - 1,
        xi=1.0,
        force=LOAD_FORCE.tolist(),
        moment=LOAD_MOMENT.tolist(),
        frame=LOAD_FRAME,
        mode="follower",
        scale=LOAD_SCALE,
        wrenchIsTotal=True,
        useFollowerTangent=True,
        enableDiagnostics=True,
    )
    Sofa.Simulation.init(root)
    return root, shell, mass, wrench


def _check(name: str, cpp: np.ndarray | float, py: np.ndarray | float, failures: list[str]) -> None:
    cpp_arr = np.asarray(cpp, dtype=float)
    py_arr = np.asarray(py, dtype=float)
    err = float(np.max(np.abs(cpp_arr - py_arr))) if cpp_arr.size else 0.0
    print(f"{name:24s} max_abs_err={err:.6e}")
    if err > TOL:
        failures.append(f"{name}: {err:.6e}")


def main() -> int:
    env = load_route_c_dynamic_environment()
    install_periodic_cylinder_backend(env)
    q_ref = install_cylindrical_model(env, N_RODS, N_SECTIONS, RADIUS, LENGTH)
    env["ROUTE_C_DYN_DENSITY"] = DENSITY
    env["ROUTE_C_DYN_THICKNESS"] = THICKNESS
    env["ROUTE_C_DYN_DRILLING_ALPHA"] = DRILLING_ALPHA
    env["ROUTE_C_DYN_MASS_SCALE"] = MASS_SCALE
    env["ROUTE_C_DYN_LUMPED_MASS"] = LUMPED_MASS
    env["ROUTE_C_DYN_MASS_FLOOR"] = MASS_FLOOR
    env["ROUTE_C_GRAVITY"] = GRAVITY.copy()
    install_gauss_reference_internal_model(env, q_ref)

    idx = np.arange(q_ref.size, dtype=float)
    q_test = q_ref + 1.0e-3 * np.sin(0.37 * idx) + 6.0e-4 * np.cos(0.11 * idx)
    qdot = 8.0e-3 * np.cos(0.19 * idx) - 5.0e-3 * np.sin(0.07 * idx)

    loads = env["route_c_dynamic_endpoint_wrench_loads"](
        force=LOAD_FORCE,
        moment=LOAD_MOMENT,
        rod_indices=tuple(range(N_RODS)),
        frame=LOAD_FRAME,
        wrench_is_total=True,
    )

    root, shell, mass, wrench = _make_sofa_scene(q_ref, q_test, qdot)
    dof = q_ref.size

    fint_cpp = _component_vector(shell, "lastInternalResidual")
    kint_cpp = _component_vector(shell, "lastTangentMatrix").reshape(dof, dof)
    energy_cpp = _component_scalar(shell, "lastEnergy")
    mass_cpp = _component_vector(mass, "lastMassMatrix").reshape(dof, dof)
    fgrav_cpp = _component_vector(mass, "lastGravityForce")
    kgrav_cpp = _component_vector(mass, "lastGravityTangent").reshape(dof, dof)
    conv_cpp = _component_vector(mass, "lastConvectiveInertia")
    fext_cpp = _component_vector(wrench, "lastExternalForce")
    kext_cpp = _component_vector(wrench, "lastExternalTangent").reshape(dof, dof)

    fint_py, kint_py, _, _ = env["route_c_demo_internal_force_tangent"](
        q_test, return_parts=True, tangent_mode="full"
    )
    energy_py = _reference_energy(env, q_test)
    mass_py = env["route_c_demo_mass_matrix"](q_test)
    fgrav_py, kgrav_py = env["route_c_demo_gravity_force_tangent"](q_test, gravity=GRAVITY)
    conv_py = env["route_c_demo_convective_inertia_force"](
        q_test, qdot, include_zdot=True, include_ad=True
    )
    fext_py, kext_py = env["route_c_demo_follower_load_force_tangent"](q_test, loads)
    fext_py *= LOAD_SCALE
    kext_py *= LOAD_SCALE

    failures: list[str] = []
    _check("shell force", fint_cpp, fint_py, failures)
    _check("shell tangent", kint_cpp, kint_py, failures)
    _check("shell energy", energy_cpp, energy_py, failures)
    _check("zeta mass", mass_cpp, mass_py, failures)
    _check("zeta gravity force", fgrav_cpp, fgrav_py, failures)
    _check("zeta gravity tangent", kgrav_cpp, kgrav_py, failures)
    _check("zeta convective", conv_cpp, conv_py, failures)
    _check("point wrench force", fext_cpp, fext_py, failures)
    _check("point wrench tangent", kext_cpp, kext_py, failures)

    Sofa.Simulation.unload(root)
    if failures:
        print("FAILED Route-C SOFA/Python diagnostic comparison:")
        for failure in failures:
            print(f"  {failure}")
        return 1
    print("Route-C SOFA/Python diagnostic comparison passed.")
    return 0


if __name__ == "__main__":
    exit_code = main()
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(exit_code)
