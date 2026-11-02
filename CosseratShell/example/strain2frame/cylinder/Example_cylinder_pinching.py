"""cylinder_pinching: native SOFA scene for its individual paper-video clip.

Parameters are explicit and match the saved native recording; SI units.
Open paused with SOFA 26.06 Qt, then press Animate. No trajectory playback.
"""

import sys
from pathlib import Path

sys.path.insert(
    0,
    str(
        next(
            parent
            for parent in Path(__file__).resolve().parents
            if (parent / "shell_scene").is_dir()
        )
    ),
)

from shell_scene.mc.components import (
    setup,
    add_shell_states,
    add_shell_elasticity,
    add_shell_observation,
    add_shell_inertia,
    add_frames,
)
from shell_scene.mc.native_scenes import shell_configuration


PARAMETERS = {
    "name": "cylinder_end_pinching",
    "geometry": "closed_cylinder",
    "loading": "force",
    "load_pattern": "opposed_radial",
    "L": 0.2,
    "radius": 0.05,
    "h": 0.002,
    "E": 1000000.0,
    "nu": 0.3,
    "nx": 6,
    "axial_degree": 1,
    "modes": 6,
    "ypanels": 8,
    "gauss": 4,
    "sub": 2,
    "force_N": 0.1,
    "load_selector": 3,
    "ramp_duration": 3.0,
    "time_step": 0.02,
    "time_step_tangent": "material",
    "inertia_model": "native_lumped",
    "rayleigh_mass": 2.0,
    "rayleigh_stiffness": 0.02,
    "assembly_threads": 2,
    "blas_threads": 1,
    "show_frames": True,
    "frame_scale": 0.005,
    "visual": True,
}


def createScene(root):
    PARAMETERS["scene_file"] = __file__
    root.animate = False
    import Sofa.Core

    p = PARAMETERS
    solver = setup(
        root,
        dt=p["time_step"],
        rayleigh_mass=p["rayleigh_mass"],
        rayleigh_stiffness=p["rayleigh_stiffness"],
        blas_threads=p["blas_threads"],
    )
    config = shell_configuration(p)
    shell = add_shell_states(solver, config)
    add_shell_elasticity(shell, config)
    add_shell_observation(shell, config)
    add_shell_inertia(shell, config)
    node, frames, _ = add_frames(
        shell.node,
        shell.base_node,
        shell.q,
        shell.base,
        shell.elastic,
        "pinching",
        points=[[p["L"], 0.0], [p["L"], 3.141592653589793 * p["radius"]]],
        show=p.get("show_frames", True),
        geometric_stiffness=False,
    )
    frames.showObjectScale = p["frame_scale"]
    force = node.addObject(
        "ConstantForceField",
        name="forces",
        template="Rigid3d",
        indices=[0, 1],
        forces=[[0.0] * 6, [0.0] * 6],
    )

    class Ramp(Sofa.Core.Controller):
        def __init__(self):
            super().__init__(name="pinching_command")

        def onAnimateBeginEvent(self, event):
            u = min(
                1.0,
                (float(root.time.value) + float(root.dt.value)) / p["ramp_duration"],
            )
            value = p["force_N"] * u * u * (3 - 2 * u)
            force.forces.value = [[0, 0, -value, 0, 0, 0], [0, 0, value, 0, 0, 0]]

        def onResetEvent(self, event):
            force.forces.value = [[0.0] * 6, [0.0] * 6]

    root.addObject(Ramp())
    if p["visual"]:
        from shell_scene.mc.native_visuals import add_load_arrows

        add_load_arrows(root, frames, force, length=0.04)
    root.animate = False
    return root
