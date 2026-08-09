"""Manually controlled fish-tail Cosserat shell with four side cables.

Each opposing pair uses a true differential command: one cable winds in while
the other pays out by the same amount. This scene is intentionally separate
from the force-driven identification scenes.

Controls while a runSofa viewer has keyboard focus:
    Q/A: differential shortening of the rod 0 cable pair
    W/S: differential shortening of the rod 8 cable pair
"""

import sys
from pathlib import Path

import Sofa


sys.path.insert(0, str(Path(__file__).resolve().parent))

import Example_fish_tail_cosserat_shell as fish_tail


LEFT_ROD = 0
RIGHT_ROD = fish_tail.N_RODS - 1
CABLE_STEP = 0.0005
CABLE_MAX_SHORTENING = 0.025

# The base scene creates exactly these four cable paths.  Frequencies are zero
# because this scene is exclusively keyboard-driven.
fish_tail.ENABLE_AUTOMATIC_CABLE_OSCILLATION = False
fish_tail.CABLE_SIGNED_DIFFERENTIAL = True
fish_tail.CABLE_MAX_VARIATION = CABLE_STEP
fish_tail.CABLE_CONFIG = (
    (LEFT_ROD, "left_side_cable_minus_z", -1.0, 1.0, 0.0),
    (LEFT_ROD, "left_side_cable_plus_z", 1.0, 1.0, 0.0),
    (RIGHT_ROD, "right_side_cable_minus_z", -1.0, 1.0, 0.0),
    (RIGHT_ROD, "right_side_cable_plus_z", 1.0, 1.0, 0.0),
)


class FishTailSideCableController(Sofa.Core.Controller):
    """Differentially control two opposing cable pairs with four keys."""

    def __init__(self, cables):
        super().__init__()
        self.name = "FishTailSideCableController"
        self.cables = cables
        self.direction = {"left": 0.0, "right": 0.0}
        self.command = {"left": 0.0, "right": 0.0}
        for cable in cables.values():
            cable.findData("valueType").value = "displacement"
            cable.findData("value").value = [0.0]

    def onKeypressedEvent(self, event):
        key = event["key"].lower()
        bindings = {
            "q": ("left", 1.0),
            "a": ("left", -1.0),
            "w": ("right", 1.0),
            "s": ("right", -1.0),
        }
        if key in bindings:
            cable, direction = bindings[key]
            self.direction[cable] = direction

    def onKeyreleasedEvent(self, event):
        key = event["key"].lower()
        bindings = {
            "q": "left", "a": "left",
            "w": "right", "s": "right",
        }
        if key in bindings:
            self.direction[bindings[key]] = 0.0

    def onAnimateBeginEvent(self, _event):
        pairs = {
            "left": ("left_side_cable_minus_z", "left_side_cable_plus_z"),
            "right": ("right_side_cable_minus_z", "right_side_cable_plus_z"),
        }
        for pair, direction in self.direction.items():
            if direction == 0.0:
                continue
            self.command[pair] = max(
                -CABLE_MAX_SHORTENING,
                min(CABLE_MAX_SHORTENING, self.command[pair] + direction * CABLE_STEP),
            )
            minus_z, plus_z = pairs[pair]
            self.cables[minus_z].findData("value").value = [self.command[pair]]
            self.cables[plus_z].findData("value").value = [-self.command[pair]]


def _side_cables(root):
    solver = root.getChild("solver")
    cable_locations = {
        "left_side_cable_minus_z": (LEFT_ROD, "left_side_cable_minus_z"),
        "left_side_cable_plus_z": (LEFT_ROD, "left_side_cable_plus_z"),
        "right_side_cable_minus_z": (RIGHT_ROD, "right_side_cable_minus_z"),
        "right_side_cable_plus_z": (RIGHT_ROD, "right_side_cable_plus_z"),
    }
    return {
        name: solver.getChild(f"rod_{rod}").getChild("frames").getChild(node).getObject("cable_constraint")
        for name, (rod, node) in cable_locations.items()
    }


def createScene(root):
    fish_tail.createScene(root)
    root.addObject(FishTailSideCableController(_side_cables(root)))
    print("Manual differential controls: Q/A rod 0 cable pair; W/S rod 8 cable pair.")
    print(f"Per-pair differential step={1.0e3 * CABLE_STEP:.3f} mm, range=[-{1.0e3 * CABLE_MAX_SHORTENING:.1f}, +{1.0e3 * CABLE_MAX_SHORTENING:.1f}] mm.")
    return root
