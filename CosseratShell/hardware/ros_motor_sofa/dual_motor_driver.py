"""Safely control Dynamixel IDs 1 and 2 on one shared bus."""

from __future__ import annotations

import json
import math
import os
import statistics
import time
from dataclasses import dataclass
from pathlib import Path

import rclpy
from dynamixel_sdk import COMM_SUCCESS, PacketHandler, PortHandler
from rclpy.node import Node
from std_msgs.msg import Bool, Float64, String

try:
    from .motor_config import MOTOR_1 as motor_1, MOTOR_2 as motor_2
except ImportError:  # Direct script entry.
    from motor_config import MOTOR_1 as motor_1, MOTOR_2 as motor_2


ADDR_DRIVE_MODE = 10
ADDR_OPERATING_MODE = 11
ADDR_TORQUE_ENABLE = 64
ADDR_GOAL_POSITION = 116
ADDR_PROFILE_ACCELERATION = 108
ADDR_PROFILE_VELOCITY = 112
ADDR_PRESENT_POSITION = 132
TORQUE_OFF = 0
TORQUE_ON = 1
EXTENDED_POSITION_MODE = 4
TIME_BASED_PROFILE = 0x04
try:
    from .motor_config import CALIBRATION_FILE
except ImportError:
    from motor_config import CALIBRATION_FILE
ZERO_SAMPLE_COUNT = 7
ZERO_SAMPLE_INTERVAL_S = 0.02
ZERO_MAX_SPREAD_COUNTS = 3


@dataclass
class MotorState:
    config: object
    zero_encoder_count: int
    command_angle_rad: float = 0.0
    goal_angle_rad: float = 0.0
    last_command_time: float | None = None
    last_goal_count: int | None = None
    torque_enabled: bool = False
    torque_off_confirmed: bool = False
    range_warning_active: bool = False


class SafeDualDynamixelMotor(Node):
    """Read and protect two XM430 motors through one serial port."""

    def __init__(self):
        super().__init__("safe_dynamixel_dual_motor")
        zero_counts = self._load_zero_counts()
        self.states = (
            MotorState(motor_1, zero_counts[motor_1.DXL_ID]),
            MotorState(motor_2, zero_counts[motor_2.DXL_ID]),
        )
        self.actual_publishers = {
            state.config.DXL_ID: self.create_publisher(
                Float64, state.config.ACTUAL_ANGLE_TOPIC, 10
            )
            for state in self.states
        }
        self.status_publisher = self.create_publisher(
            String, "/fish_tail/dual_motor/status", 10
        )
        self.zero_result_publishers = {
            state.config.DXL_ID: self.create_publisher(
                String, state.config.ZERO_RESULT_TOPIC, 10
            )
            for state in self.states
        }
        self.port = PortHandler(motor_1.DEVICE_NAME)
        self.packet = PacketHandler(motor_1.PROTOCOL_VERSION)
        self.port_open = False
        self.emergency_stopped = False
        self.last_stop_attempt = -math.inf
        self.last_update_time = time.monotonic()

        for state in self.states:
            self.create_subscription(
                Float64,
                state.config.COMMAND_ANGLE_TOPIC,
                lambda message, motor_state=state: self._command_callback(
                    motor_state, message
                ),
                10,
            )
            self.create_subscription(
                Bool,
                state.config.ENABLE_TOPIC,
                lambda message, motor_state=state: self._enable_callback(
                    motor_state, message
                ),
                10,
            )
            self.create_subscription(
                Bool, state.config.EMERGENCY_STOP_TOPIC, self._emergency_callback, 10
            )
            self.create_subscription(
                Bool,
                state.config.SET_ZERO_TOPIC,
                lambda message, motor_state=state: self._set_zero_callback(
                    motor_state, message
                ),
                10,
            )

        try:
            self._open_and_configure()
        except Exception:
            self.close()
            self.destroy_node()
            raise
        self.create_timer(0.02, self._update)

    def _status(self, text):
        message = String()
        message.data = text
        self.status_publisher.publish(message)
        self.get_logger().info(text)

    @staticmethod
    def _load_zero_counts():
        defaults = {
            motor_1.DXL_ID: motor_1.ZERO_ENCODER_COUNT,
            motor_2.DXL_ID: motor_2.ZERO_ENCODER_COUNT,
        }
        if (
            "COSSERAT_MOTOR_CALIBRATION_FILE" in os.environ
            and not CALIBRATION_FILE.is_file()
        ):
            raise RuntimeError(
                f"Explicit calibration file does not exist: {CALIBRATION_FILE}"
            )
        if CALIBRATION_FILE.exists():
            try:
                payload = json.loads(CALIBRATION_FILE.read_text(encoding="utf-8"))
                stored = payload["zero_encoder_counts"]
                defaults = {motor_id: stored[str(motor_id)] for motor_id in defaults}
            except (
                OSError,
                KeyError,
                TypeError,
                ValueError,
                json.JSONDecodeError,
            ) as error:
                raise RuntimeError(
                    f"Invalid zero calibration file {CALIBRATION_FILE}: {error}"
                ) from error
        for motor_id, value in defaults.items():
            if isinstance(value, bool) or not isinstance(value, int):
                raise RuntimeError(
                    f"Motor ID={motor_id} has no valid integer zero calibration."
                )
        return defaults

    def _persist_zero_counts(self, replacement_id, replacement_zero):
        zero_counts = {
            str(state.config.DXL_ID): (
                replacement_zero
                if state.config.DXL_ID == replacement_id
                else state.zero_encoder_count
            )
            for state in self.states
        }
        payload = {"version": 1, "zero_encoder_counts": zero_counts}
        temporary = CALIBRATION_FILE.with_suffix(".json.tmp")
        temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        os.replace(temporary, CALIBRATION_FILE)

    def _publish_zero_result(self, state, text):
        message = String()
        message.data = text
        self.zero_result_publishers[state.config.DXL_ID].publish(message)
        self._status(text)

    def _check_result(self, result, error):
        if result != COMM_SUCCESS:
            raise RuntimeError(self.packet.getTxRxResult(result))
        if error:
            raise RuntimeError(self.packet.getRxPacketError(error))

    def _write1(self, motor_id, address, value):
        result, error = self.packet.write1ByteTxRx(self.port, motor_id, address, value)
        self._check_result(result, error)

    def _write4(self, motor_id, address, value):
        result, error = self.packet.write4ByteTxRx(
            self.port, motor_id, address, int(value) & 0xFFFFFFFF
        )
        self._check_result(result, error)

    def _read4_signed(self, motor_id, address):
        value, result, error = self.packet.read4ByteTxRx(self.port, motor_id, address)
        self._check_result(result, error)
        return value - 2**32 if value >= 2**31 else value

    def _read_torque_enabled(self, motor_id):
        value, result, error = self.packet.read1ByteTxRx(
            self.port, motor_id, ADDR_TORQUE_ENABLE
        )
        self._check_result(result, error)
        if value not in (TORQUE_OFF, TORQUE_ON):
            raise RuntimeError(
                f"ID={motor_id} returned an invalid torque state: {value}"
            )
        return value == TORQUE_ON

    @staticmethod
    def _angle_to_offset(state, angle_rad):
        return round(
            angle_rad * state.config.ENCODER_COUNTS_PER_REVOLUTION / (2.0 * math.pi)
        )

    @staticmethod
    def _offset_to_angle(state, offset):
        return 2.0 * math.pi * offset / state.config.ENCODER_COUNTS_PER_REVOLUTION

    @staticmethod
    def _clamp_angle(state, angle_rad):
        limit = state.config.CABLE_MAXIMUM_ANGLE_RAD
        return max(-limit, min(limit, float(angle_rad)))

    def _open_and_configure(self):
        if motor_1.DEVICE_NAME != motor_2.DEVICE_NAME:
            raise RuntimeError("Both motors must use the same Dynamixel bus.")
        if not self.port.openPort():
            raise RuntimeError(f"Cannot open serial port {motor_1.DEVICE_NAME}")
        self.port_open = True
        if not self.port.setBaudRate(motor_1.BAUD_RATE):
            raise RuntimeError(f"Cannot set baud rate {motor_1.BAUD_RATE}")

        for state in self.states:
            motor_id = state.config.DXL_ID
            self._write1(motor_id, ADDR_TORQUE_ENABLE, TORQUE_OFF)
            state.torque_off_confirmed = True
            self._write1(motor_id, ADDR_DRIVE_MODE, TIME_BASED_PROFILE)
            self._write1(motor_id, ADDR_OPERATING_MODE, EXTENDED_POSITION_MODE)
            self._write4(
                motor_id,
                ADDR_PROFILE_ACCELERATION,
                state.config.SAFE_ACCELERATION_TIME_MS,
            )
            self._write4(
                motor_id, ADDR_PROFILE_VELOCITY, state.config.SAFE_MOVE_TIME_MS
            )
        self._status(
            "Both motors connected; torque is off on both. Waiting for individual enable=True requests."
        )

    def _command_callback(self, state, message):
        requested = float(message.data)
        if not math.isfinite(requested):
            self._emergency_stop_all("Non-finite motor target rejected.")
            return
        state.command_angle_rad = self._clamp_angle(state, requested)
        state.last_command_time = time.monotonic()

    def _set_zero_callback(self, state, message):
        if not message.data:
            return
        motor_id = state.config.DXL_ID
        if state.torque_enabled:
            self._publish_zero_result(
                state, f"Motor {motor_id}: disable the motor before setting zero."
            )
            return
        if self.emergency_stopped:
            self._publish_zero_result(
                state,
                f"Motor {motor_id}: restart the safety node after an emergency stop.",
            )
            return
        try:
            if self._read_torque_enabled(motor_id):
                self._publish_zero_result(
                    state,
                    f"Motor {motor_id}: hardware torque is on; disable before setting zero.",
                )
                return
            state.torque_off_confirmed = True
            samples = []
            for index in range(ZERO_SAMPLE_COUNT):
                samples.append(self._read4_signed(motor_id, ADDR_PRESENT_POSITION))
                if index + 1 < ZERO_SAMPLE_COUNT:
                    time.sleep(ZERO_SAMPLE_INTERVAL_S)
            spread = max(samples) - min(samples)
            if spread > ZERO_MAX_SPREAD_COUNTS:
                self._publish_zero_result(
                    state,
                    f"Motor {motor_id}: zero rejected because the encoder is moving "
                    f"(spread={spread} counts).",
                )
                return
            new_zero = round(statistics.median(samples))
            self._persist_zero_counts(motor_id, new_zero)
            state.zero_encoder_count = new_zero
            state.command_angle_rad = 0.0
            state.goal_angle_rad = 0.0
            state.last_command_time = None
            state.last_goal_count = new_zero
            state.range_warning_active = False
            self._publish_actual(state, 0.0)
            limit = state.config.CABLE_MAXIMUM_ENCODER_OFFSET
            self._publish_zero_result(
                state,
                f"Motor {motor_id}: current position saved as zero ({new_zero} counts); "
                f"safe range=[{new_zero - limit}, {new_zero + limit}].",
            )
        except Exception as error:
            self._publish_zero_result(
                state, f"Motor {motor_id}: failed to set zero: {error}"
            )

    def _enable_callback(self, state, message):
        if not message.data:
            self._disable_motor(
                state, f"ID={state.config.DXL_ID} received enable=False; torque is off."
            )
            return
        if self.emergency_stopped:
            self._status(
                "Enable rejected: emergency stop is latched. Check the mechanism and restart the node."
            )
            return
        try:
            present = self._read4_signed(state.config.DXL_ID, ADDR_PRESENT_POSITION)
            offset = present - state.zero_encoder_count
            if (
                abs(offset)
                > state.config.CABLE_MAXIMUM_ENCODER_OFFSET
                + state.config.ENCODER_LIMIT_MARGIN_COUNTS
            ):
                self._status(
                    f"ID={state.config.DXL_ID} enable rejected: encoder={present}, "
                    f"saved zero={state.zero_encoder_count}, offset={offset} counts. "
                    "Keep the motor disabled, confirm the mechanical reference position, then set zero manually."
                )
                return
            state.goal_angle_rad = self._offset_to_angle(state, offset)
            state.command_angle_rad = state.goal_angle_rad
            state.last_goal_count = present
            self._write4(state.config.DXL_ID, ADDR_GOAL_POSITION, present)
            state.torque_off_confirmed = False
            self._write1(state.config.DXL_ID, ADDR_TORQUE_ENABLE, TORQUE_ON)
            state.torque_enabled = True
            self._status(
                f"ID={state.config.DXL_ID} enabled with the target initialized to the current position."
            )
        except Exception as error:
            self._emergency_stop_all(f"ID={state.config.DXL_ID} enable failed: {error}")

    def _emergency_callback(self, message):
        if message.data:
            self._emergency_stop_all("ROS emergency-stop request received.")

    def _disable_motor(self, state, status):
        confirmed = False
        if self.port_open:
            try:
                self._write1(state.config.DXL_ID, ADDR_TORQUE_ENABLE, TORQUE_OFF)
                confirmed = True
            except Exception as error:
                self.get_logger().error(
                    f"ID={state.config.DXL_ID} torque-off request failed: {error}"
                )
        # Stop software goal updates even if the bus cannot acknowledge the
        # request. This flag is not proof of the physical torque state.
        state.torque_enabled = False
        state.torque_off_confirmed = confirmed
        if confirmed:
            self._status(status)
        else:
            self._status(
                f"ID={state.config.DXL_ID} software enable cleared; "
                "torque-off acknowledgement missing; hardware torque state is unknown."
            )
        return confirmed

    def _emergency_stop_all(self, reason):
        if self.emergency_stopped:
            return
        self.emergency_stopped = True
        self.last_stop_attempt = time.monotonic()
        for state in self.states:
            self._disable_motor(state, f"Emergency stop: {reason}")

    def _publish_actual(self, state, actual_angle):
        message = Float64()
        message.data = actual_angle
        self.actual_publishers[state.config.DXL_ID].publish(message)

    def _update(self):
        now = time.monotonic()
        dt = max(0.0, now - self.last_update_time)
        self.last_update_time = now
        try:
            # Latch the stop, but retry unacknowledged torque-off requests at a
            # bounded rate. Successful stops are not rewritten every timer tick.
            if self.emergency_stopped and now - self.last_stop_attempt >= 0.5:
                self.last_stop_attempt = now
                for state in self.states:
                    if not state.torque_off_confirmed:
                        self._disable_motor(
                            state,
                            f"Emergency-stop retry: ID={state.config.DXL_ID} torque is off.",
                        )
            for state in self.states:
                present = self._read4_signed(state.config.DXL_ID, ADDR_PRESENT_POSITION)
                offset = present - state.zero_encoder_count
                actual = self._offset_to_angle(state, offset)
                self._publish_actual(state, actual)
                if (
                    abs(offset)
                    > state.config.CABLE_MAXIMUM_ENCODER_OFFSET
                    + state.config.ENCODER_LIMIT_MARGIN_COUNTS
                ):
                    if state.torque_enabled:
                        self._emergency_stop_all(
                            f"ID={state.config.DXL_ID} live encoder is outside the safety range: "
                            f"encoder={present}, zero={state.zero_encoder_count}, "
                            f"offset={offset} counts. "
                        )
                        return
                    if not state.range_warning_active and not self.emergency_stopped:
                        self._status(
                            f"ID={state.config.DXL_ID} is disabled; zero reference needs confirmation: "
                            f"encoder={present}, saved zero={state.zero_encoder_count}, "
                            f"offset={offset} counts. Enable is blocked; "
                            "confirm the mechanical reference position, then click Set Current as Zero."
                        )
                    state.range_warning_active = True
                    continue
                state.range_warning_active = False
                if not state.torque_enabled or self.emergency_stopped:
                    continue

                if (
                    state.last_command_time is None
                    or now - state.last_command_time > state.config.COMMAND_TIMEOUT_S
                ):
                    state.goal_angle_rad = actual
                else:
                    maximum_increment = state.config.MAXIMUM_SETPOINT_RATE_RAD_S * dt
                    error = state.command_angle_rad - state.goal_angle_rad
                    state.goal_angle_rad += max(
                        -maximum_increment, min(maximum_increment, error)
                    )
                    state.goal_angle_rad = self._clamp_angle(
                        state, state.goal_angle_rad
                    )

                goal_count = state.zero_encoder_count + self._angle_to_offset(
                    state, state.goal_angle_rad
                )
                if state.last_goal_count != goal_count:
                    self._write4(state.config.DXL_ID, ADDR_GOAL_POSITION, goal_count)
                    state.last_goal_count = goal_count
        except Exception as error:
            self._emergency_stop_all(f"Motor communication or control error: {error}")

    def close(self):
        for state in self.states:
            self._disable_motor(
                state, f"Node shutdown: ID={state.config.DXL_ID} torque is off."
            )
        if self.port_open:
            self.port.closePort()
            self.port_open = False


def main():
    rclpy.init()
    node = None
    try:
        node = SafeDualDynamixelMotor()
        rclpy.spin(node)
    except KeyboardInterrupt:
        pass
    finally:
        if node is not None:
            node.close()
            node.destroy_node()
        if rclpy.ok():
            rclpy.shutdown()


if __name__ == "__main__":
    main()
