"""Full Figure 4 collision2 run: alpha_s=0.8 on the 10 x 80 mesh."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
from pathlib import Path

import Example_benchmark_slit_annular_plate_collision2 as scene


# Figure-4 mesh notation: 10 radial strips x 80 circumferential sections.
scene.N_RODS = 11
scene.N_SECTIONS = 80
scene.benchmark.N_RODS = scene.N_RODS
scene.benchmark.N_SECTIONS = scene.N_SECTIONS
scene.SHEAR_CORRECTION = 0.8
scene.DRILLING_CORRECTION = 0.70

output = Path(__file__).resolve().parent / "benchmark_outputs/slit_annular_plate"
scene.OUTPUT_JSON = output / "slit_annular_plate_collision2_shear080_10x80_results.json"
scene.RESTART_JSON = output / "slit_annular_plate_collision2_shear080_10x80_restart.json"


def createScene(root):
    return scene.createScene(root)
