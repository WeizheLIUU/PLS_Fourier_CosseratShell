"""Dynamic branch for the plate-gravity solver comparison."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
from pathlib import Path

from plate_gravity_comparison_common import build_scene


OUTPUT = Path(__file__).resolve().parent / "benchmark_outputs/plate_gravity_dynamic_static/dynamic.json"


def createScene(root):
    return build_scene(root, "dynamic", OUTPUT, max_steps=2500)
