"""Shared hardware, safety, and ROS configuration for both motors."""

from __future__ import annotations

import math
import os
from pathlib import Path
from dataclasses import dataclass


DEVICE_NAME = os.environ.get("COSSERAT_MOTOR_DEVICE", "/dev/ttyUSB0")
CALIBRATION_FILE = Path(
    os.environ.get(
        "COSSERAT_MOTOR_CALIBRATION_FILE",
        str(Path(__file__).with_name("motor_zero_calibration.json")),
    )
).expanduser()
BAUD_RATE = 57600
PROTOCOL_VERSION = 2.0
ENCODER_COUNTS_PER_REVOLUTION = 4096
SPOOL_EFFECTIVE_RADIUS_M = 0.020
MAXIMUM_CABLE_SHORTENING_M = 0.025
SAFE_MOVE_TIME_MS = 5
SAFE_ACCELERATION_TIME_MS = 1
MAXIMUM_SETPOINT_RATE_RAD_S = 2.0
COMMAND_TIMEOUT_S = 0.5
ENCODER_LIMIT_MARGIN_COUNTS = 3


@dataclass(frozen=True)
class MotorConfig:
    """Per-motor identity and fallback zero with shared derived settings."""

    DXL_ID: int
    ZERO_ENCODER_COUNT: int

    DEVICE_NAME = DEVICE_NAME
    BAUD_RATE = BAUD_RATE
    PROTOCOL_VERSION = PROTOCOL_VERSION
    ENCODER_COUNTS_PER_REVOLUTION = ENCODER_COUNTS_PER_REVOLUTION
    SPOOL_EFFECTIVE_RADIUS_M = SPOOL_EFFECTIVE_RADIUS_M
    MAXIMUM_CABLE_SHORTENING_M = MAXIMUM_CABLE_SHORTENING_M
    SAFE_MOVE_TIME_MS = SAFE_MOVE_TIME_MS
    SAFE_ACCELERATION_TIME_MS = SAFE_ACCELERATION_TIME_MS
    MAXIMUM_SETPOINT_RATE_RAD_S = MAXIMUM_SETPOINT_RATE_RAD_S
    COMMAND_TIMEOUT_S = COMMAND_TIMEOUT_S
    ENCODER_LIMIT_MARGIN_COUNTS = ENCODER_LIMIT_MARGIN_COUNTS

    @property
    def CABLE_MAXIMUM_ANGLE_RAD(self):
        return self.MAXIMUM_CABLE_SHORTENING_M / self.SPOOL_EFFECTIVE_RADIUS_M

    @property
    def CABLE_MAXIMUM_ENCODER_OFFSET(self):
        return math.floor(
            self.CABLE_MAXIMUM_ANGLE_RAD
            * self.ENCODER_COUNTS_PER_REVOLUTION
            / (2.0 * math.pi)
        )

    @property
    def topic_prefix(self):
        return f"/fish_tail/motor_{self.DXL_ID}"

    @property
    def ACTUAL_ANGLE_TOPIC(self):
        return f"{self.topic_prefix}/actual_angle_rad"

    @property
    def COMMAND_ANGLE_TOPIC(self):
        return f"{self.topic_prefix}/command_angle_rad"

    @property
    def SIMULATION_ANGLE_TOPIC(self):
        """GUI target angle used by SOFA-only scenes without motor hardware."""
        return f"{self.topic_prefix}/simulation_angle_rad"

    @property
    def ENABLE_TOPIC(self):
        return f"{self.topic_prefix}/enable"

    @property
    def EMERGENCY_STOP_TOPIC(self):
        return f"{self.topic_prefix}/emergency_stop"

    @property
    def STATUS_TOPIC(self):
        return f"{self.topic_prefix}/status"

    @property
    def SET_ZERO_TOPIC(self):
        return f"{self.topic_prefix}/set_current_as_zero"

    @property
    def ZERO_RESULT_TOPIC(self):
        return f"{self.topic_prefix}/zero_result"


# These values are used only when motor_zero_calibration.json is absent.
MOTOR_1 = MotorConfig(DXL_ID=1, ZERO_ENCODER_COUNT=1955)
MOTOR_2 = MotorConfig(DXL_ID=2, ZERO_ENCODER_COUNT=3665)
MOTORS = (MOTOR_1, MOTOR_2)
