"""ROS samples to native SoftRobots cables; no mechanics or serial operations.

Hardware mode subscribes only to encoder feedback. A stale sample is held and
marked stale; it is never replaced by a GUI target or an invented zero.
"""

import atexit
import math
import time

import Sofa.Core
import rclpy
from rclpy.context import Context
from rclpy.executors import SingleThreadedExecutor
from rclpy.node import Node
from std_msgs.msg import Float64

from .cable_mapping import map_angle_to_cables
from .motor_config import MOTOR_1, MOTOR_2, COMMAND_TIMEOUT_S


class MotorSamples:
    """Finite, bounded, latest-value input, with explicit freshness."""

    def __init__(self, timeout=COMMAND_TIMEOUT_S):
        if timeout <= 0 or not math.isfinite(timeout):
            raise ValueError("Feedback timeout must be finite and positive")
        self.timeout = timeout
        self.reset()

    def reset(self):
        self.angles = {1: 0.0, 2: 0.0}
        self.received_at = {1: None, 2: None}
        self.received = {1: 0, 2: 0}
        self.rejected = 0
        self.limited = {1: False, 2: False}

    def accept(self, motor_id, angle, now=None):
        if motor_id not in self.angles:
            raise ValueError("Expected Motor 1 or Motor 2")
        if not math.isfinite(float(angle)):
            self.rejected += 1
            return False
        _, _, limited = map_angle_to_cables(angle)
        # Keep the observed angle for diagnostics; conversion clamps travel.
        self.angles[motor_id] = float(angle)
        self.limited[motor_id] = limited
        self.received_at[motor_id] = time.monotonic() if now is None else now
        self.received[motor_id] += 1
        return True

    def status(self, motor_id, now=None):
        stamp = self.received_at[motor_id]
        if stamp is None:
            return "waiting"
        now = time.monotonic() if now is None else now
        return "stale" if now - stamp > self.timeout else "live"

    def travels(self):
        # Mapping order in add_fish_actuation: L-, L+, R-, R+.
        left = map_angle_to_cables(self.angles[MOTOR_2.DXL_ID])[:2]
        right = map_angle_to_cables(self.angles[MOTOR_1.DXL_ID])[:2]
        return (*left, *right)


class RosCableController(Sofa.Core.Controller):
    def __init__(
        self,
        cables,
        *,
        mode="simulation",
        timeout=COMMAND_TIMEOUT_S,
        edge_indices=(0, 1),
    ):
        super().__init__(name="ros_cables")
        edge_indices = tuple(edge_indices)
        if edge_indices not in ((0,), (1,), (0, 1)):
            raise ValueError("Expected lower (0), upper (1), or both (0, 1) edges")
        if mode not in ("simulation", "hardware") or len(cables) != 2 * len(
            edge_indices
        ):
            raise ValueError(
                "Expected two cables per selected edge and simulation/hardware mode"
            )
        self.mode = mode
        self.cables = cables
        self.travel_indices = tuple(
            2 * edge + side for edge in edge_indices for side in (0, 1)
        )
        self.motor_ids = tuple(2 if edge == 0 else 1 for edge in edge_indices)
        self.samples = MotorSamples(timeout)
        self.ros_context = Context()
        rclpy.init(args=[], context=self.ros_context)
        self.ros_node = Node("cosserat_shell_cable_" + mode, context=self.ros_context)
        self.executor = SingleThreadedExecutor(context=self.ros_context)
        self.executor.add_node(self.ros_node)
        self.closed = False
        self.last_status = None
        self.topics = []
        for config in (MOTOR_1, MOTOR_2):
            if config.DXL_ID not in self.motor_ids:
                continue
            topic = (
                config.SIMULATION_ANGLE_TOPIC
                if mode == "simulation"
                else config.ACTUAL_ANGLE_TOPIC
            )
            self.topics.append(topic)
            self.ros_node.create_subscription(
                Float64,
                topic,
                lambda message, motor_id=config.DXL_ID: self.samples.accept(
                    motor_id, message.data
                ),
                1,
            )
        for cable in cables:
            cable.maxPositiveDisp = MOTOR_1.MAXIMUM_CABLE_SHORTENING_M
            cable.maxNegativeDisp = MOTOR_1.MAXIMUM_CABLE_SHORTENING_M
            cable.value.value = [0.0]
        atexit.register(self.close)

    def poll(self):
        if not self.closed:
            for _ in range(4):
                self.executor.spin_once(timeout_sec=0.0)

    def onAnimateBeginEvent(self, _event):
        self.poll()
        travels = self.samples.travels()
        for cable, index in zip(self.cables, self.travel_indices):
            cable.value.value = [travels[index]]
        status = tuple(self.samples.status(i) for i in self.motor_ids)
        if status != self.last_status:
            active = ", ".join(
                f"Motor {i}={state}" for i, state in zip(self.motor_ids, status)
            )
            print(
                f"[Cosserat motor interface] {self.mode}: {active}; stale input holds the last cable travel.",
                flush=True,
            )
            self.last_status = status

    def reset_input(self):
        # Discard queued pre-reset samples; wait for a new publication.
        self.poll()
        self.samples.reset()
        self.last_status = None
        for cable in self.cables:
            cable.value.value = [0.0]

    def close(self):
        if self.closed:
            return
        self.closed = True
        self.executor.shutdown()
        self.ros_node.destroy_node()
        self.ros_context.shutdown()
        atexit.unregister(self.close)

    def onScriptEvent(self, event):
        if event["event_name"] == "cosserat_external_control_reset":
            self.reset_input()
        elif event["event_name"] == "cosserat_external_control_close":
            self.close()


def add_ros_cable_control(
    root,
    shell,
    *,
    mode="simulation",
    timeout=COMMAND_TIMEOUT_S,
    edge_indices=(0, 1),
):
    controller = RosCableController(
        shell.cables, mode=mode, timeout=timeout, edge_indices=edge_indices
    )
    root.addObject(controller)
    root.addObject(
        "CosseratExternalControlLifecycle", name="external_control_lifecycle"
    )
    return controller
