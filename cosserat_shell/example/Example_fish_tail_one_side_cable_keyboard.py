"""Fish-tail Cosserat shell with one keyboard-controlled cable pair.

This scene is independent of ROS and physical motors. With the runSofa viewer
focused, hold Q or A to drive the two opposing cables on rod 0.

Controls:
    Q: shorten minus-Z while paying out plus-Z
    A: pay out minus-Z while shortening plus-Z
"""

import sys
from pathlib import Path

import Sofa


sys.path.insert(0, str(Path(__file__).resolve().parent))

import Example_fish_tail_cosserat_shell as fish_tail


CONTROLLED_ROD = 0
REFERENCE_CABLE_STEP = 0.0005
CABLE_MAX_SHORTENING = 0.025
MINUS_CABLE = "one_side_cable_minus_z"
PLUS_CABLE = "one_side_cable_plus_z"
CABLE_STEP = REFERENCE_CABLE_STEP * (
    fish_tail.SHELL_REFERENCE_MASS_KG
    / (fish_tail.SHELL_TARGET_MASS_KG + fish_tail.GUIDE_DISK_TOTAL_MASS_KG)
) ** 0.5

fish_tail.ENABLE_AUTOMATIC_CABLE_OSCILLATION = False
fish_tail.CABLE_SIGNED_DIFFERENTIAL = True
fish_tail.CABLE_MAX_VARIATION = CABLE_STEP
fish_tail.CABLE_CONFIG = (
    (CONTROLLED_ROD, MINUS_CABLE, -1.0, 1.0, 0.0),
    (CONTROLLED_ROD, PLUS_CABLE, 1.0, 1.0, 0.0),
)


class OneSideCableController(Sofa.Core.Controller):
    """Apply equal-and-opposite displacement to the differential cable pair."""

    def __init__(self, minus_cable, plus_cable):
        super().__init__()
        self.name = "OneSideCableController"
        self.minus_cable = minus_cable
        self.plus_cable = plus_cable
        self.direction = 0.0
        self.command = 0.0
        for cable in (minus_cable, plus_cable):
            cable.findData("valueType").value = "displacement"
            cable.findData("value").value = [0.0]

    def onKeypressedEvent(self, event):
        key = event["key"].lower()
        if key == "q":
            self.direction = 1.0
        elif key == "a":
            self.direction = -1.0

    def onKeyreleasedEvent(self, event):
        if event["key"].lower() in ("q", "a"):
            self.direction = 0.0

    def onAnimateBeginEvent(self, _event):
        if self.direction == 0.0:
            return
        self.command = max(
            -CABLE_MAX_SHORTENING,
            min(
                CABLE_MAX_SHORTENING,
                self.command + self.direction * CABLE_STEP,
            ),
        )
        self.minus_cable.findData("value").value = [self.command]
        self.plus_cable.findData("value").value = [-self.command]


def _cable(root, name):
    return (
        root.getChild("solver")
        .getChild(f"rod_{CONTROLLED_ROD}")
        .getChild("frames")
        .getChild(name)
        .getObject("cable_constraint")
    )


def createScene(root):
    fish_tail.createScene(root)
    root.addObject(
        OneSideCableController(
            _cable(root, MINUS_CABLE),
            _cable(root, PLUS_CABLE),
        )
    )
    print(
        "Keyboard differential cable test: Q shortens minus-Z and pays out "
        "plus-Z; A reverses both displacements."
    )
    print(
        f"Controlled rod={CONTROLLED_ROD}; step={1.0e3 * CABLE_STEP:.3f} mm/step; "
        f"signed range=[-{1.0e3 * CABLE_MAX_SHORTENING:.1f}, "
        f"+{1.0e3 * CABLE_MAX_SHORTENING:.1f}] mm."
    )
    return root
