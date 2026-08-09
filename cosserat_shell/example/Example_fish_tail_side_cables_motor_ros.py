"""Fish-tail scene synchronized to an external motor through ROS 2 topics."""

import sys
import time
from pathlib import Path

import Sofa
import rclpy
from rclpy.node import Node
from std_msgs.msg import Bool, Float64MultiArray


EXAMPLE_DIR = Path(__file__).resolve().parent
MOTOR_DIR = EXAMPLE_DIR.parents[2] / "Motor"
sys.path.insert(0, str(EXAMPLE_DIR))
sys.path.insert(0, str(MOTOR_DIR))

import Example_fish_tail_cosserat_shell as fish_tail
from motor_cycle_profile import MOTOR_PEAK_ANGLE_RAD, normalized_motor_angle


LEFT_ROD = 0
RIGHT_ROD = fish_tail.N_RODS - 1
SPOOL_EFFECTIVE_RADIUS_M = fish_tail.CABLE_OSCILLATION_AMPLITUDE / MOTOR_PEAK_ANGLE_RAD
MOTOR_TIMEOUT_S = 3.0

fish_tail.ENABLE_AUTOMATIC_CABLE_OSCILLATION = False
fish_tail.CABLE_SIGNED_DIFFERENTIAL = True
fish_tail.CABLE_MAX_VARIATION = 0.001
fish_tail.CABLE_CONFIG = (
    (LEFT_ROD, "left_side_cable_minus_z", -1.0, 1.0, 0.0),
    (LEFT_ROD, "left_side_cable_plus_z", 1.0, 1.0, 0.0),
    (RIGHT_ROD, "right_side_cable_minus_z", -1.0, 1.0, 0.0),
    (RIGHT_ROD, "right_side_cable_plus_z", 1.0, 1.0, 0.0),
)


class SofaClockNode(Node):
    def __init__(self):
        super().__init__("cosserat_fish_tail_sofa")
        self.clock_publisher = self.create_publisher(Float64MultiArray, "/cosserat_fish_tail/simulation_clock", 10)
        self.create_subscription(Bool, "/cosserat_fish_tail/motor_active", self._active_callback, 10)
        self.motor_active = False
        self.last_motor_message_time = 0.0

    def _active_callback(self, message):
        self.motor_active = bool(message.data)
        self.last_motor_message_time = time.monotonic()

    def active(self):
        return self.motor_active and time.monotonic() - self.last_motor_message_time <= MOTOR_TIMEOUT_S

    def publish_clock(self, simulation_elapsed):
        message = Float64MultiArray()
        message.data = [float(simulation_elapsed), time.time()]
        self.clock_publisher.publish(message)


class RosMotorCableController(Sofa.Core.Controller):
    """Apply cable displacement from SOFA time only while the motor is active."""

    def __init__(self, root, cables, ros_node):
        super().__init__()
        self.name = "RosMotorCableController"
        self.root = root
        self.cables = cables
        self.ros_node = ros_node
        self.start_simulation_time = None
        self.was_active = False
        for cable in cables.values():
            cable.findData("valueType").value = "displacement"
            cable.findData("value").value = [0.0]

    def _set_pair(self, minus_z, plus_z, signed_shortening):
        self.cables[minus_z].findData("value").value = [signed_shortening]
        self.cables[plus_z].findData("value").value = [-signed_shortening]

    def _set_all_zero(self):
        for cable in self.cables.values():
            cable.findData("value").value = [0.0]

    def onAnimateBeginEvent(self, _event):
        rclpy.spin_once(self.ros_node, timeout_sec=0.0)
        if not self.ros_node.active():
            self._set_all_zero()
            self.was_active = False
            self.start_simulation_time = None
            return

        simulation_time = float(self.root.time.value)
        if not self.was_active:
            self.start_simulation_time = simulation_time
            print("ROS motor active: synchronized cable actuation started.")
        simulation_elapsed = simulation_time - self.start_simulation_time
        shortening = SPOOL_EFFECTIVE_RADIUS_M * MOTOR_PEAK_ANGLE_RAD * normalized_motor_angle(simulation_elapsed)
        self._set_pair("left_side_cable_minus_z", "left_side_cable_plus_z", shortening)
        self._set_pair("right_side_cable_minus_z", "right_side_cable_plus_z", shortening)
        self.ros_node.publish_clock(simulation_elapsed)
        self.was_active = True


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
    if not rclpy.ok():
        rclpy.init(args=None)
    ros_node = SofaClockNode()
    fish_tail.createScene(root)
    root.addObject(RosMotorCableController(root, _side_cables(root), ros_node))
    print("ROS scene loaded: cable commands remain zero until the motor node starts.")
    return root
