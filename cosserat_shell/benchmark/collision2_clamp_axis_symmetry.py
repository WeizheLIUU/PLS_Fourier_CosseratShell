"""Shared no-contact symmetry test for the collision2 plate discretization."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import json
import math
import sys

import Sofa

import Example_plate_sphere_with_collision2 as collision2


REPORT_EVERY = 250
TEST_YOUNG_MODULUS = 1.0e9
TEST_RAYLEIGH_MASS = 10.0


class ClampAxisRecorder(Sofa.Core.Controller):
    def __init__(self, frame_mos, boundary, steps, configuration):
        super().__init__()
        self.frame_mos = frame_mos
        self.boundary = boundary
        self.steps = int(steps)
        self.configuration = configuration
        self.step = 0

    def _result(self):
        positions = [frames.position.value for frames in self.frame_mos]
        velocities = [frames.velocity.value for frames in self.frame_mos]
        z = [[float(pose[2]) for pose in rod] for rod in positions]
        velocity_inf = max(
            math.sqrt(sum(float(value) * float(value) for value in twist))
            for rod in velocities
            for twist in rod
        )
        if self.boundary == "left":
            boundary_z = [z[rod][0] for rod in range(len(z))]
        else:
            boundary_z = list(z[0])
        return {
            "case": self.boundary,
            "step": self.step,
            "configuration": self.configuration,
            "velocityInf": velocity_inf,
            "centerZ": z[len(z) // 2][len(z[0]) // 2],
            "minZ": min(min(row) for row in z),
            "maxZ": max(max(row) for row in z),
            "boundaryZDrift": max(abs(value) for value in boundary_z),
            "z": z,
        }

    def onAnimateEndEvent(self, _event):
        self.step += 1
        if self.step % REPORT_EVERY == 0:
            result = self._result()
            print(
                "[ClampAxisProgress] case=%s step=%d centerZ=%.9g minZ=%.9g velocityInf=%.9g"
                % (
                    result["case"],
                    result["step"],
                    result["centerZ"],
                    result["minZ"],
                    result["velocityInf"],
                )
            )
        if self.step == self.steps:
            print("[ClampAxisResult] " + json.dumps(self._result(), separators=(",", ":")))


def _configure(boundary, n_rods, n_sections, time_step):
    if boundary not in ("left", "bottom"):
        raise ValueError("boundary must be 'left' or 'bottom'")

    # Preserve the collision2 plate, material, PCS and SE(3) interpolation.
    collision2.COLLISION_PIPELINE_ENABLED = False
    collision2.SPHERE_ENABLED = False
    collision2.SHELL_COLLISION_ENABLED = False
    collision2.ROD_COLLISION_ENABLED = False
    collision2.FLOOR_ENABLED = False
    collision2.MOUSE_ATTACH_ENABLED = False
    collision2.N_RODS = int(n_rods)
    collision2.N_SECTIONS = int(n_sections)
    # Reuse the scene's gravity, damping, mass and integration model.  The
    # requested modulus is explicit because the scene default is too soft for
    # the no-contact gravity verification at dt=0.01.
    collision2.TIME_STEP = float(time_step)
    collision2.SHELL_YOUNG_MODULUS = TEST_YOUNG_MODULUS
    collision2.PLATE_YOUNG_MODULUS = TEST_YOUNG_MODULUS
    collision2.RAYLEIGH_MASS = TEST_RAYLEIGH_MASS
    collision2.LOAD_FORCE = [0.0, 0.0, 0.0]
    collision2.LOAD_MOMENT = [0.0, 0.0, 0.0]
    collision2.CLAMP_BASE = boundary == "left"
    collision2.CLAMP_TIP = False

    # These values are derived at import time in collision2 and must track
    # the selected boundary condition.
    collision2.SHELL_DYNAMIC_BASE_STATES = not collision2.CLAMP_BASE
    collision2.SHELL_USE_BASE_STATES_IN_ASSEMBLY = (
        collision2.SHELL_BASE_STATES_ARE_INDEPENDENT and not collision2.CLAMP_BASE
    )
    collision2.SHELL_ASSEMBLE_BASE_FRAME_FORCES = (
        collision2.SHELL_BASE_STATES_ARE_INDEPENDENT
        and not collision2.USE_FRAME0_AS_BASE
        and not collision2.CLAMP_BASE
    )
    collision2.SHELL_ASSEMBLE_BASE_FRAME_TANGENT = collision2.SHELL_ASSEMBLE_BASE_FRAME_FORCES
    collision2.SHELL_ASSEMBLE_BASE_FRAME_MASS = collision2.SHELL_ASSEMBLE_BASE_FRAME_FORCES


def create_scene(root, boundary, n_rods=21, n_sections=20, steps=500, time_step=0.01):
    _configure(boundary, n_rods, n_sections, time_step)
    collision2.createScene(root)
    solver = root.getChild("solver")
    frame_mos = []
    for rod in range(collision2._n_rods()):
        frame_node = (
            solver.getChild(f"rod_{rod}_strain")
            .getChild("base")
            .getChild("frames")
        )
        frame_mos.append(frame_node.getObject("FramesMO"))

    if boundary == "bottom":
        # The lower material edge is rod 0.  All of its mapped frames are
        # constrained, then Strain2RigidCosseratMapping maps the constraint
        # to its q and G_0 parents analytically.
        (
            solver.getChild("rod_0_strain")
            .getChild("base")
            .getChild("frames")
            .addObject(
                "FixedLagrangianConstraint",
                template="Rigid3d",
                name="bottom_edge_constraint",
                indices=list(range(collision2.N_SECTIONS + 1)),
            )
        )

    solver.addObject(
        ClampAxisRecorder(
            frame_mos=frame_mos,
            boundary=boundary,
            steps=steps,
            configuration={
                "nRods": int(n_rods),
                "nSections": int(n_sections),
                "dt": collision2.TIME_STEP,
                "gravity": collision2.GRAVITY,
                "youngModulus": collision2.PLATE_YOUNG_MODULUS,
                "rayleighMass": collision2.RAYLEIGH_MASS,
            },
        )
    )
    return root


def _argument(name, default):
    prefix = f"--{name}="
    for raw_argument in sys.argv:
        for argument in raw_argument.split():
            if argument.startswith(prefix):
                return argument[len(prefix):]
    return default


def create_convergence_scene(root):
    return create_scene(
        root,
        boundary=_argument("boundary", "left"),
        n_rods=int(_argument("rods", "11")),
        n_sections=int(_argument("sections", "10")),
        steps=int(_argument("steps", "500")),
        time_step=float(_argument("dt", "0.01")),
    )
