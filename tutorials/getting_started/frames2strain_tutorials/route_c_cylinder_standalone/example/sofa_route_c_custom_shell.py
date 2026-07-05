"""Custom-layout Route-C Cosserat shell scene."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import sofa_route_c_shell_common as scene


scene.SHELL_GEOMETRY = "custom"
scene.SHELL_CLOSED = False
scene.SHELL_WIDTH = 2.0 * scene.RADIUS
scene.CUSTOM_BASE_POSITIONS = [
    0.0, -0.05, 0.0,
    0.0, -0.03, 0.035,
    0.0, 0.0, 0.05,
    0.0, 0.03, 0.035,
    0.0, 0.05, 0.0,
    0.0, 0.03, -0.035,
]


def createScene(root):
    return scene.createScene(root)
