"""Irregular semi-cylinder gravity dynamics performance scene.

This is a real SOFA scene.  The shared builder uses the current shell
forcefield, CosseratMass, frame-to-strain mappings, and EulerImplicitSolver.
"""

import sys
from pathlib import Path as _ShellRootPath

sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))

from shell_scene.performance import create_performance_scene
from shell_scene.performance_cases import make_performance_case


def createScene(root):
    return create_performance_scene(root, make_performance_case("semi_cylinder"))

