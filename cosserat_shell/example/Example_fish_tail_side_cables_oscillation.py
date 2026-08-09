"""Fish-tail Cosserat shell with automatic four-cable side oscillation.

This is the automatic counterpart of
``Example_fish_tail_side_cables_cosserat_shell.py``. The latter is reserved
for manual keyboard displacement commands.
"""

import math
import sys
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parent))

import Example_fish_tail_cosserat_shell as fish_tail


LEFT_CABLE_FREQUENCY = 1.5
RIGHT_CABLE_FREQUENCY = 1.5
LEFT_ROD = 0
RIGHT_ROD = fish_tail.N_RODS - 1

fish_tail.ENABLE_AUTOMATIC_CABLE_OSCILLATION = True
fish_tail.CABLE_SIGNED_DIFFERENTIAL = True
fish_tail.CABLE_MAX_VARIATION = (
    1.25
    * 2.0
    * math.pi
    * max(LEFT_CABLE_FREQUENCY, RIGHT_CABLE_FREQUENCY)
    * fish_tail.CABLE_OSCILLATION_AMPLITUDE
    * fish_tail.TIME_STEP
)
fish_tail.CABLE_CONFIG = (
    (LEFT_ROD, "left_side_cable_minus_z", -1.0, 1.0, LEFT_CABLE_FREQUENCY),
    (LEFT_ROD, "left_side_cable_plus_z", 1.0, -1.0, LEFT_CABLE_FREQUENCY),
    (RIGHT_ROD, "right_side_cable_minus_z", -1.0, 1.0, RIGHT_CABLE_FREQUENCY),
    (RIGHT_ROD, "right_side_cable_plus_z", 1.0, -1.0, RIGHT_CABLE_FREQUENCY),
)


def createScene(root):
    fish_tail.createScene(root)
    print(
        "Automatic side-cable oscillation: "
        f"left={LEFT_CABLE_FREQUENCY:.3f} Hz, "
        f"right={RIGHT_CABLE_FREQUENCY:.3f} Hz."
    )
    return root
