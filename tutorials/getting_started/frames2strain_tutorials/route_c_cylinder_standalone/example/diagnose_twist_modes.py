#!/usr/bin/env python3
"""Diagnose circumferential soft modes of the Route-C shell under twist."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import scipy.linalg as la


HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import Sofa
import Sofa.Core
import Sofa.Simulation
import SofaRuntime

import sofa_route_c_shell_common as scene


def _vec6_list(values: np.ndarray) -> list[list[float]]:
    return np.asarray(values, dtype=float).reshape(-1, 6).tolist()


def _component_vector(component, name: str) -> np.ndarray:
    data = component.findData(name)
    if data is None:
        raise RuntimeError(f"missing Data {name!r} on {component.getName()}")
    return np.asarray(list(data.value), dtype=float)


def _ring_mode_summary(vector: np.ndarray, n_rods: int, n_sections: int):
    mode = vector.reshape(n_rods, n_sections, 6)

    component_energy = np.sum(mode * mode, axis=(0, 1))
    component_energy /= max(float(np.sum(component_energy)), 1.0e-300)

    rod_blocks = mode.reshape(n_rods, -1)
    fft = np.fft.fft(rod_blocks, axis=0)
    spectral_energy = np.sum(np.abs(fft) ** 2, axis=1).real

    ring_energy = []
    for k in range(n_rods // 2 + 1):
        if k == 0 or (n_rods % 2 == 0 and k == n_rods // 2):
            ring_energy.append(spectral_energy[k])
        else:
            ring_energy.append(spectral_energy[k] + spectral_energy[n_rods - k])
    ring_energy = np.asarray(ring_energy, dtype=float)
    ring_energy /= max(float(np.sum(ring_energy)), 1.0e-300)

    return int(np.argmax(ring_energy)), ring_energy, component_energy


def _selection_basis(n_rods: int, n_sections: int, mode: str) -> np.ndarray:
    dof = n_rods * n_sections * 6
    columns = []

    def idx(rod: int, section: int, component: int) -> int:
        return (rod * n_sections + section) * 6 + component

    for section in range(n_sections):
        for component in range(6):
            if mode == "remove_all_kx" and component == 0:
                continue
            if mode == "kx_axisymmetric_only" and component == 0:
                column = np.zeros(dof)
                for rod in range(n_rods):
                    column[idx(rod, section, component)] = 1.0 / np.sqrt(n_rods)
                columns.append(column)
                continue
            if mode == "all_axisymmetric_only":
                column = np.zeros(dof)
                for rod in range(n_rods):
                    column[idx(rod, section, component)] = 1.0 / np.sqrt(n_rods)
                columns.append(column)
                continue
            for rod in range(n_rods):
                column = np.zeros(dof)
                column[idx(rod, section, component)] = 1.0
                columns.append(column)

    return np.column_stack(columns)


def _lowest_eigenvalues(K: np.ndarray, M: np.ndarray, count: int) -> np.ndarray:
    mass_eigs = np.linalg.eigvalsh(M)
    if mass_eigs[0] <= 0.0:
        M = M + np.eye(M.shape[0]) * (abs(float(mass_eigs[0])) + 1.0e-12)
    count = min(max(1, count), K.shape[0])
    return la.eigh(K, M, subset_by_index=[0, count - 1], eigvals_only=True)


def _configure_scene(moment: float, n_rods: int, n_sections: int) -> None:
    scene.N_RODS = n_rods
    scene.N_SECTIONS = n_sections
    scene.TRANSVERSE_REFINEMENT = 1
    scene.LOAD_FORCE = [0.0, 0.0, 0.0]
    scene.LOAD_MOMENT = [moment, 0.0, 0.0]
    scene.LOAD_TARGET = "shell"
    scene.FRAME_LOAD_BACKEND = "mapping"
    scene.LOAD_MOMENT_APPLICATION = "frame_moment"
    scene.LOAD_FRAME = "base"
    scene.LOAD_MODE = "constant"
    scene.LOAD_RAMP_STEPS = 200
    scene.GRAVITY_ENABLED = False


def _current_scene_q(moment: float, steps: int, n_rods: int, n_sections: int) -> np.ndarray:
    _configure_scene(moment, n_rods, n_sections)
    root = Sofa.Core.Node("root")
    scene.createScene(root)
    Sofa.Simulation.init(root)

    for _ in range(steps):
        Sofa.Simulation.animate(root, scene.TIME_STEP)

    q = np.asarray(root.solver.shell_q.q.position.value, dtype=float).reshape(-1, 6)
    Sofa.Simulation.unload(root)
    return q


def _modal_analysis(q: np.ndarray, label: str, n_rods: int, n_sections: int, modes: int,
                    subspace_check: bool) -> None:
    for plugin in ("Sofa.Component.StateContainer", "Sofa.Component.Mass", "Cosserat"):
        SofaRuntime.importPlugin(plugin)

    root = Sofa.Core.Node("qroot")
    node = root.addChild("qnode")
    q0 = np.asarray(scene._shell_q_rest_positions(), dtype=float)
    node.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=_vec6_list(q),
        rest_position=_vec6_list(q0),
    )
    shell = node.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_force",
        nRods=n_rods,
        nSections=n_sections,
        length=scene.LENGTH,
        radius=scene.RADIUS,
        geometryMode=scene.SHELL_GEOMETRY,
        width=scene.SHELL_WIDTH,
        basePositions=scene.CUSTOM_BASE_POSITIONS,
        closed=scene._effective_shell_closed(),
        youngModulus=scene._shell_young_modulus(),
        poissonRatio=scene.SHELL_POISSON_RATIO,
        shellThickness=scene.SHELL_THICKNESS,
        shearCorrection=scene.SHELL_SHEAR_CORRECTION,
        drillingCorrection=scene.SHELL_DRILLING_CORRECTION,
        useGeometricStiffness=scene.SHELL_GEOMETRIC_STIFFNESS,
        enableDiagnostics=True,
    )
    mass = node.addObject(
        "CosseratMass",
        template="Vec6d",
        name="mass",
        nRods=n_rods,
        nSections=n_sections,
        length=scene.LENGTH,
        radius=scene.RADIUS,
        geometryMode=scene.SHELL_GEOMETRY,
        width=scene.SHELL_WIDTH,
        basePositions=scene.CUSTOM_BASE_POSITIONS,
        closed=scene._effective_shell_closed(),
        density=scene.MASS_DENSITY,
        shellThickness=scene.MASS_THICKNESS,
        drillingAlpha=scene.MASS_DRILLING_ALPHA,
        massScale=scene._mass_scale(),
        enableGravity=False,
        enableConvectiveInertia=False,
        enableDiagnostics=True,
    )
    Sofa.Simulation.init(root)

    dof = n_rods * n_sections * 6
    K = _component_vector(shell, "lastTangentMatrix").reshape(dof, dof)
    M = _component_vector(mass, "lastMassMatrix").reshape(dof, dof)
    K = 0.5 * (K + K.T)
    M = 0.5 * (M + M.T)

    mass_eigs = np.linalg.eigvalsh(M)
    if mass_eigs[0] <= 0.0:
        M = M + np.eye(dof) * (abs(float(mass_eigs[0])) + 1.0e-12)

    count = min(max(1, modes), dof)
    eigvals, eigvecs = la.eigh(K, M, subset_by_index=[0, count - 1])

    q_blocks = q.reshape(n_rods, n_sections, 6)
    q_asym = max(float(np.linalg.norm(q_blocks[r] - q_blocks[0])) for r in range(n_rods))
    print(f"\n{label}")
    print(f"  q_asym={q_asym:.6e}")
    print(f"  mass_eig_min={mass_eigs[0]:.6e} mass_eig_max={mass_eigs[-1]:.6e}")
    print("  lowest_lambda=" + " ".join(f"{v:.6e}" for v in eigvals[: min(8, count)]))

    for i in range(min(count, 8)):
        k, ring, comp = _ring_mode_summary(eigvecs[:, i], n_rods, n_sections)
        print(
            f"  mode {i:02d}: lambda={eigvals[i]: .6e} "
            f"k={k} ring={np.round(ring, 3).tolist()} "
            f"comp[kx,ky,kz,vx,vy,vz]={np.round(comp, 3).tolist()}"
        )

    if subspace_check:
        print("  projected subspace lowest eigenvalues:")
        for mode in ("kx_axisymmetric_only", "remove_all_kx", "all_axisymmetric_only"):
            P = _selection_basis(n_rods, n_sections, mode)
            values = _lowest_eigenvalues(P.T @ K @ P, P.T @ M @ P, min(8, modes))
            print(f"    {mode:24s} dim={P.shape[1]:4d} "
                  + " ".join(f"{value:.6e}" for value in values))

    Sofa.Simulation.unload(root)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--moment", type=float, default=1.0)
    parser.add_argument("--steps", type=int, default=500)
    parser.add_argument("--n-rods", type=int, default=6)
    parser.add_argument("--n-sections", type=int, default=8)
    parser.add_argument("--modes", type=int, default=8)
    parser.add_argument(
        "--symmetric-average",
        action="store_true",
        help="Also analyze the ring-averaged q state from the same run.",
    )
    parser.add_argument(
        "--subspace-check",
        action="store_true",
        help="Also solve projected eigenproblems for kx and axisymmetric selection matrices.",
    )
    args = parser.parse_args()

    q = _current_scene_q(args.moment, args.steps, args.n_rods, args.n_sections)
    _modal_analysis(q, f"actual q, moment={args.moment:g}, steps={args.steps}",
                    args.n_rods, args.n_sections, args.modes, args.subspace_check)

    if args.symmetric_average:
        q_blocks = q.reshape(args.n_rods, args.n_sections, 6)
        q_sym = np.repeat(q_blocks.mean(axis=0, keepdims=True), args.n_rods, axis=0)
        _modal_analysis(q_sym.reshape(-1, 6), "ring-averaged symmetric q",
                        args.n_rods, args.n_sections, args.modes, args.subspace_check)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
