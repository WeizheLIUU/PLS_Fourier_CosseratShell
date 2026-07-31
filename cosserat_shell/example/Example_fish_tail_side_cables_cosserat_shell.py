"""Fish-tail Cosserat shell with four independently timed side cables.

This scene reuses the fish-tail mechanics and places an antagonistic cable pair
on each outer rod.  The left and right pairs have independently configurable
frequencies.
"""

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import Example_fish_tail_cosserat_shell as fish_tail


# Independent cable frequencies for the two side rods.
LEFT_CABLE_FREQUENCY = 2
RIGHT_CABLE_FREQUENCY = 2

# One motor per rod: one tendon shortens exactly as much as the opposing
# tendon is paid out.  The variation limit includes a 25% margin over the
# largest sinusoidal command increment at the configured frequencies.
fish_tail.CABLE_SIGNED_DIFFERENTIAL = True
fish_tail.CABLE_MAX_VARIATION = (
    1.25
    * 2.0
    * math.pi
    * max(LEFT_CABLE_FREQUENCY, RIGHT_CABLE_FREQUENCY)
    * fish_tail.CABLE_OSCILLATION_AMPLITUDE
    * fish_tail.TIME_STEP
)

LEFT_ROD = 0
RIGHT_ROD = fish_tail.N_RODS - 1

# Entry: (rod index, cable name, local-Z side, phase sign, frequency).
# Each outer rod has two cables at +/- local Z.  The opposite phase signs
# provide differential actuation within each pair; the two pair frequencies
# can be configured independently above.
fish_tail.CABLE_CONFIG = (
    (LEFT_ROD, "left_side_cable_minus_z", -1.0, 1.0, LEFT_CABLE_FREQUENCY),
    (LEFT_ROD, "left_side_cable_plus_z", 1.0, -1.0, LEFT_CABLE_FREQUENCY),
    (RIGHT_ROD, "right_side_cable_minus_z", -1.0, 1.0, RIGHT_CABLE_FREQUENCY),
    (RIGHT_ROD, "right_side_cable_plus_z", 1.0, -1.0, RIGHT_CABLE_FREQUENCY),
)


def createScene(root):
    fish_tail.createScene(root)
    print(
        f"Four side cables: two on rods {LEFT_ROD} and {RIGHT_ROD}; "
        f"frequencies={LEFT_CABLE_FREQUENCY} Hz and {RIGHT_CABLE_FREQUENCY} Hz."
    )
    return root
