"""No-contact gravity convergence test for left and lower clamp boundaries.

The batch runner supplies ``--boundary``, ``--rods``, ``--sections``, and
``--steps`` through runSofa's ``--argv`` option. With no arguments, the scene
uses the coarse left-clamped case.
"""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
from collision2_clamp_axis_symmetry import create_convergence_scene


def createScene(root):
    return create_convergence_scene(root)
