"""No-contact gravity drop: lower edge clamped, collision2 discretization."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
from collision2_clamp_axis_symmetry import create_scene


def createScene(root):
    return create_scene(root, "bottom")
