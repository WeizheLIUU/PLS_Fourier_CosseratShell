"""Fish-tail scene that follows the simulation clock shared with an XM430."""

import json
import sys
import time
from pathlib import Path

import Sofa


EXAMPLE_DIR = Path(__file__).resolve().parent
MOTOR_DIR = EXAMPLE_DIR.parents[2] / "Motor"
MOTOR_STATE_FILE = MOTOR_DIR / "fish_tail_motor_sync_state.json"
SOFA_CLOCK_FILE = MOTOR_DIR / "fish_tail_sofa_clock_state.json"
STATE_TIMEOUT_S = 3.0

sys.path.insert(0, str(EXAMPLE_DIR))
sys.path.insert(0, str(MOTOR_DIR))

import Example_fish_tail_cosserat_shell as fish_tail
from motor_cycle_profile import MOTOR_PEAK_ANGLE_RAD, normalized_motor_angle


LEFT_ROD = 0
RIGHT_ROD = fish_tail.N_RODS - 1
SPOOL_EFFECTIVE_RADIUS_M = fish_tail.CABLE_OSCILLATION_AMPLITUDE / MOTOR_PEAK_ANGLE_RAD

fish_tail.ENABLE_AUTOMATIC_CABLE_OSCILLATION = False
fish_tail.CABLE_SIGNED_DIFFERENTIAL = True
fish_tail.CABLE_MAX_VARIATION = 0.001
fish_tail.CABLE_CONFIG = (
    (LEFT_ROD, "left_side_cable_minus_z", -1.0, 1.0, 0.0),
    (LEFT_ROD, "left_side_cable_plus_z", 1.0, 1.0, 0.0),
    (RIGHT_ROD, "right_side_cable_minus_z", -1.0, 1.0, 0.0),
    (RIGHT_ROD, "right_side_cable_plus_z", 1.0, 1.0, 0.0),
)


def _write_json(path, value):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value), encoding="ascii")
    temporary.replace(path)


class ExternalMotorCableController(Sofa.Core.Controller):
    """Drive cable displacement by SOFA time and publish that clock to motor."""

    def __init__(self, root, cables):
        super().__init__()
        self.name = "ExternalMotorCableController"
        self.root = root
        self.cables = cables
        self.motor_active = False
        self.start_simulation_time = None
        for cable in cables.values():
            cable.findData("valueType").value = "displacement"
            cable.findData("value").value = [0.0]

    @staticmethod
    def _motor_is_active():
        try:
            state = json.loads(MOTOR_STATE_FILE.read_text(encoding="ascii"))
        except (OSError, ValueError, TypeError):
            return False
        return (
            state.get("protocol") == "fish_tail_motor_sync_v2"
            and bool(state.get("active"))
            and time.time() - float(state.get("heartbeat_wall_time_s", 0.0)) <= STATE_TIMEOUT_S
        )

    def _set_pair(self, minus_z, plus_z, signed_shortening):
        self.cables[minus_z].findData("value").value = [signed_shortening]
        self.cables[plus_z].findData("value").value = [-signed_shortening]

    def _set_all_zero(self):
        for cable in self.cables.values():
            cable.findData("value").value = [0.0]

    def _publish_clock(self, simulation_elapsed):
        _write_json(
            SOFA_CLOCK_FILE,
            {
                "protocol": "fish_tail_sofa_clock_v1",
                "active": True,
                "simulation_elapsed_s": simulation_elapsed,
                "wall_time_s": time.time(),
            },
        )

    def onAnimateBeginEvent(self, _event):
        if not self._motor_is_active():
            self._set_all_zero()
            self.motor_active = False
            self.start_simulation_time = None
            return

        simulation_time = float(self.root.time.value)
        if not self.motor_active:
            self.start_simulation_time = simulation_time
            print("Motor state detected: synchronized cable actuation started.")
        simulation_elapsed = simulation_time - self.start_simulation_time
        shortening = SPOOL_EFFECTIVE_RADIUS_M * MOTOR_PEAK_ANGLE_RAD * normalized_motor_angle(simulation_elapsed)
        self._set_pair("left_side_cable_minus_z", "left_side_cable_plus_z", shortening)
        self._set_pair("right_side_cable_minus_z", "right_side_cable_plus_z", shortening)
        self._publish_clock(simulation_elapsed)
        self.motor_active = True


def _side_cables(root):
    solver = root.getChild("solver")
    locations = {
        "left_side_cable_minus_z": (LEFT_ROD, "left_side_cable_minus_z"),
        "left_side_cable_plus_z": (LEFT_ROD, "left_side_cable_plus_z"),
        "right_side_cable_minus_z": (RIGHT_ROD, "right_side_cable_minus_z"),
        "right_side_cable_plus_z": (RIGHT_ROD, "right_side_cable_plus_z"),
    }
    return {
        name: solver.getChild(f"rod_{rod}").getChild("frames").getChild(node).getObject("cable_constraint")
        for name, (rod, node) in locations.items()
    }


def createScene(root):
    fish_tail.createScene(root)
    root.addObject(ExternalMotorCableController(root, _side_cables(root)))
    print("Cable commands are zero until cycle_90_time_sofa_sync.py is running.")
    return root
