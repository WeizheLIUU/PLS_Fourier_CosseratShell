"""Cylinder Route-C Cosserat shell scene."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import sofa_route_c_shell_common as scene


scene.SHELL_GEOMETRY = "cylinder"
scene.SHELL_CLOSED = True
scene.SHELL_WIDTH = 2.0 * scene.RADIUS
scene.CUSTOM_BASE_POSITIONS = []


def createScene(root):
    return scene.createScene(root)
