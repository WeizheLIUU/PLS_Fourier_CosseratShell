"""Control physical motors and publish matching SOFA-only target commands."""

from __future__ import annotations

import argparse
import math
import time
import tkinter as tk
from tkinter import ttk

import rclpy
from rclpy.node import Node
from std_msgs.msg import Bool, Float64, String

try:
    from .cable_mapping import POSITIVE_ANGLE_WINDING_SIGN, map_angle_to_cables
except ImportError:
    from cable_mapping import POSITIVE_ANGLE_WINDING_SIGN, map_angle_to_cables
try:
    from .motor_config import MOTOR_1 as motor_1, MOTOR_2 as motor_2
except ImportError:  # Direct script entry.
    from motor_config import MOTOR_1 as motor_1, MOTOR_2 as motor_2


ANGLE_STEP_DEG = 1.0
# Publish at 100 Hz so a 30--50 FPS SOFA scene receives a fresh sinusoidal
# target on nearly every animation step instead of holding each target for
# several steps.
PUBLISH_PERIOD_MS = 10
LONG_PRESS_DELAY_MS = 350
LONG_PRESS_REPEAT_MS = 50
MAXIMUM_OSCILLATION_FREQUENCY_HZ = 5.0
# Display Motor 2 on the left and Motor 1 on the right. Physical IDs and ROS
# topics remain unchanged.
GUI_MOTOR_ORDER = (motor_2, motor_1)
DEFAULT_MODE = "simulation"  # Direct launch: no hardware command publishers.


class DualMotorCommandInterface(Node):
    def __init__(self, mode="simulation"):
        if mode not in ("simulation", "hardware"):
            raise ValueError("mode must be simulation or hardware")
        super().__init__("cosserat_shell_motor_gui")
        self.mode = mode
        self.configs = (motor_1, motor_2)
        self.command_publishers = {}
        self.enable_publishers = {}
        self.stop_publishers = {}
        self.zero_publishers = {}
        self.simulation_publishers = {}
        self.actual_angles = {c.DXL_ID: 0.0 for c in self.configs}
        self.actual_received = {c.DXL_ID: False for c in self.configs}
        self.actual_times = {c.DXL_ID: None for c in self.configs}
        self.latest_zero_result = ""
        for config in self.configs:
            motor_id = config.DXL_ID
            if mode == "simulation":
                self.simulation_publishers[motor_id] = self.create_publisher(
                    Float64, config.SIMULATION_ANGLE_TOPIC, 1
                )
            else:
                for table, msg_type, topic in (
                    (self.command_publishers, Float64, config.COMMAND_ANGLE_TOPIC),
                    (self.enable_publishers, Bool, config.ENABLE_TOPIC),
                    (self.stop_publishers, Bool, config.EMERGENCY_STOP_TOPIC),
                    (self.zero_publishers, Bool, config.SET_ZERO_TOPIC),
                ):
                    table[motor_id] = self.create_publisher(msg_type, topic, 10)
                self.create_subscription(
                    Float64,
                    config.ACTUAL_ANGLE_TOPIC,
                    lambda message, motor_id=motor_id: self._actual_callback(
                        motor_id, message
                    ),
                    1,
                )
                self.create_subscription(
                    String, config.ZERO_RESULT_TOPIC, self._zero_result_callback, 10
                )

    def _require_hardware(self):
        if self.mode != "hardware":
            raise RuntimeError("Hardware publishing is disabled in simulation mode")

    def _actual_callback(self, motor_id, message):
        if not math.isfinite(message.data):
            return
        self.actual_times[motor_id] = time.monotonic()
        self.actual_angles[motor_id] = float(message.data)
        self.actual_received[motor_id] = True

    def _zero_result_callback(self, message):
        self.latest_zero_result = str(message.data)

    def publish_command(self, motor_id, angle_rad):
        self._require_hardware()
        message = Float64()
        if not math.isfinite(angle_rad):
            raise ValueError("Motor angle must be finite")
        message.data = float(angle_rad)
        self.command_publishers[motor_id].publish(message)

    def publish_simulation_command(self, motor_id, angle_rad):
        if self.mode != "simulation":
            raise RuntimeError(
                "Simulation target publishing is disabled in hardware mode"
            )
        message = Float64()
        if not math.isfinite(angle_rad):
            raise ValueError("Motor angle must be finite")
        message.data = float(angle_rad)
        self.simulation_publishers[motor_id].publish(message)

    def publish_enable(self, motor_id, enabled):
        self._require_hardware()
        message = Bool()
        message.data = bool(enabled)
        self.enable_publishers[motor_id].publish(message)

    def publish_emergency_stop_all(self):
        self._require_hardware()
        for motor_id, publisher in self.stop_publishers.items():
            message = Bool()
            message.data = True
            publisher.publish(message)

    def publish_set_current_as_zero(self, motor_id):
        self._require_hardware()
        message = Bool()
        message.data = True
        self.zero_publishers[motor_id].publish(message)


class DualMotorCommandGui:
    def __init__(self, window, ros_node):
        self.window = window
        self.ros_node = ros_node
        self.configs = GUI_MOTOR_ORDER
        self.command_deg = {
            config.DXL_ID: tk.DoubleVar(value=0.0) for config in self.configs
        }
        self.command_text = {config.DXL_ID: tk.StringVar() for config in self.configs}
        self.actual_text = {config.DXL_ID: tk.StringVar() for config in self.configs}
        self.enable_text = {
            config.DXL_ID: tk.StringVar(value="Disabled") for config in self.configs
        }
        self.cable_mm = {
            config.DXL_ID: tk.StringVar(value="0.0") for config in self.configs
        }
        self.oscillation_amplitude_mm = {
            config.DXL_ID: tk.StringVar(value="1.0") for config in self.configs
        }
        self.oscillation_frequency_hz = {
            config.DXL_ID: tk.StringVar(value="0.2") for config in self.configs
        }
        self.enabled = {config.DXL_ID: False for config in self.configs}
        self.sliders = {}
        self.cable_entries = {}
        self.repeat_jobs = {}
        self.emergency_stopped = False
        self.oscillation_running = False
        self.oscillation_start_time = 0.0
        self.oscillation_parameters = {}
        self.last_zero_result = ""
        self.status_text = tk.StringVar(
            value=(
                "SIMULATION ONLY — " if ros_node.mode == "simulation" else "HARDWARE — "
            )
            + "Enter cable travel (mm), then Apply Cable Travel."
        )

        window.title(
            "Cosserat Shell | "
            + (
                "SIMULATION ONLY"
                if ros_node.mode == "simulation"
                else "HARDWARE / encoder feedback"
            )
        )
        window.resizable(False, False)
        content = ttk.Frame(window, padding=16)
        content.grid(row=0, column=0, sticky="nsew")

        for column, config in enumerate(self.configs):
            panel = ttk.LabelFrame(content, text=f"Motor {config.DXL_ID}", padding=12)
            panel.grid(
                row=0, column=column, padx=(0, 10) if column == 0 else 0, sticky="nsew"
            )
            self._build_motor_panel(panel, config)

        cable_panel = ttk.LabelFrame(
            content, text="Measured Cable Travel / Command Input", padding=12
        )
        cable_panel.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(12, 0))
        for column, config in enumerate(self.configs):
            label_column = 2 * column
            ttk.Label(
                cable_panel, text=f"Motor {config.DXL_ID} cable travel (mm)"
            ).grid(row=0, column=label_column, sticky="w")
            entry = ttk.Entry(
                cable_panel,
                textvariable=self.cable_mm[config.DXL_ID],
                width=12,
            )
            entry.grid(row=0, column=label_column + 1, padx=(8, 18))
            self.cable_entries[config.DXL_ID] = entry
        ttk.Button(
            cable_panel, text="Apply Cable Travel", command=self.set_from_cable_strokes
        ).grid(row=0, column=4)
        ttk.Label(
            cable_panel,
            text="Positive: minus_z; negative: plus_z; range: -25 to +25 mm",
        ).grid(row=1, column=0, columnspan=5, pady=(8, 0), sticky="w")

        oscillation_panel = ttk.LabelFrame(
            content, text="Periodic Oscillation", padding=12
        )
        oscillation_panel.grid(row=2, column=0, columnspan=2, sticky="ew", pady=(12, 0))
        for column, config in enumerate(self.configs):
            motor_id = config.DXL_ID
            motor_panel = ttk.Frame(oscillation_panel)
            motor_panel.grid(row=0, column=column, padx=(0, 24), sticky="w")
            ttk.Label(motor_panel, text=f"Motor {motor_id}").grid(
                row=0, column=0, columnspan=2, sticky="w"
            )
            ttk.Label(motor_panel, text="Amplitude (mm)").grid(
                row=1, column=0, sticky="w", pady=(5, 0)
            )
            ttk.Entry(
                motor_panel,
                textvariable=self.oscillation_amplitude_mm[motor_id],
                width=9,
            ).grid(row=1, column=1, padx=(7, 0), pady=(5, 0))
            ttk.Label(motor_panel, text="Frequency (Hz)").grid(
                row=2, column=0, sticky="w", pady=(5, 0)
            )
            ttk.Entry(
                motor_panel,
                textvariable=self.oscillation_frequency_hz[motor_id],
                width=9,
            ).grid(row=2, column=1, padx=(7, 0), pady=(5, 0))

        button_panel = ttk.Frame(oscillation_panel)
        button_panel.grid(row=0, column=2, sticky="s")
        ttk.Button(
            button_panel,
            text="Start Oscillation",
            command=self.start_oscillation,
            width=24,
        ).grid(row=0, column=0, pady=2)
        ttk.Button(
            button_panel,
            text="Stop and Hold",
            command=self.stop_oscillation,
            width=24,
        ).grid(row=1, column=0, pady=2)
        ttk.Button(
            button_panel,
            text="Stop and Return to Zero",
            command=self.stop_and_return_to_zero,
            width=24,
        ).grid(row=2, column=0, pady=2)
        ttk.Label(
            oscillation_panel,
            text="s(t) = A sin(2 pi f t); equal frequencies start in phase.",
        ).grid(row=1, column=0, columnspan=3, pady=(8, 0), sticky="w")

        ttk.Label(content, textvariable=self.status_text, width=82, anchor="w").grid(
            row=3, column=0, columnspan=2, pady=(10, 0)
        )
        ttk.Button(
            content,
            text=(
                "Stop Simulation"
                if ros_node.mode == "simulation"
                else "Emergency Stop Both Motors"
            ),
            command=self.emergency_stop,
        ).grid(row=4, column=0, columnspan=2, pady=(10, 0))

        window.protocol("WM_DELETE_WINDOW", self.close)
        self.update_tick()

    def _build_motor_panel(self, panel, config):
        motor_id = config.DXL_ID
        limit_deg = math.degrees(config.CABLE_MAXIMUM_ANGLE_RAD)
        ttk.Label(
            panel, textvariable=self.actual_text[motor_id], width=34, anchor="center"
        ).grid(row=0, column=0, columnspan=3, pady=(0, 8))
        minus_button = ttk.Button(panel, text="−", width=7)
        minus_button.grid(row=1, column=0, padx=3)
        self._bind_repeating_button(minus_button, motor_id, -ANGLE_STEP_DEG, "minus")
        ttk.Label(
            panel, textvariable=self.command_text[motor_id], width=24, anchor="center"
        ).grid(row=1, column=1, padx=3)
        plus_button = ttk.Button(panel, text="+", width=7)
        plus_button.grid(row=1, column=2, padx=3)
        self._bind_repeating_button(plus_button, motor_id, ANGLE_STEP_DEG, "plus")
        ttk.Button(
            panel,
            text="Set Target to Zero",
            command=lambda: self.set_manual_command(motor_id, 0.0),
            width=24,
        ).grid(row=2, column=0, columnspan=3, pady=(7, 7))
        slider = ttk.Scale(
            panel,
            from_=-limit_deg,
            to=limit_deg,
            orient="horizontal",
            command=lambda value: self._slider_changed(motor_id, value),
            variable=self.command_deg[motor_id],
            length=260,
        )
        slider.grid(row=3, column=0, columnspan=3, pady=(0, 9))
        self.sliders[motor_id] = slider
        ttk.Button(
            panel,
            text="Set Current as Zero",
            state="normal" if self.ros_node.mode == "hardware" else "disabled",
            command=lambda: self.set_current_as_zero(motor_id),
            width=20,
        ).grid(row=4, column=0, columnspan=3, pady=(0, 8))
        ttk.Button(
            panel,
            text="Enable / Disable",
            state="normal" if self.ros_node.mode == "hardware" else "disabled",
            command=lambda: self.toggle_enable(motor_id),
        ).grid(row=5, column=0, columnspan=2, padx=3)
        ttk.Label(
            panel, textvariable=self.enable_text[motor_id], width=11, anchor="center"
        ).grid(row=5, column=2, padx=3)

    def change_command(self, motor_id, increment_deg):
        self.stop_oscillation(update_status=False)
        self.set_command(
            motor_id, float(self.command_deg[motor_id].get()) + increment_deg
        )

    def set_manual_command(self, motor_id, angle_deg):
        self.stop_oscillation(update_status=False)
        self.set_command(motor_id, angle_deg)

    def _slider_changed(self, motor_id, value):
        self.stop_oscillation(update_status=False)
        self.set_command(motor_id, float(value))

    def _bind_repeating_button(self, button, motor_id, increment_deg, name):
        key = (motor_id, name)
        button.bind(
            "<ButtonPress-1>",
            lambda _event: self._start_button_repeat(key, motor_id, increment_deg),
        )
        button.bind("<ButtonRelease-1>", lambda _event: self._stop_button_repeat(key))
        button.bind("<Leave>", lambda _event: self._stop_button_repeat(key))

    def _start_button_repeat(self, key, motor_id, increment_deg):
        self._stop_button_repeat(key)
        self.change_command(motor_id, increment_deg)
        self.repeat_jobs[key] = self.window.after(
            LONG_PRESS_DELAY_MS,
            lambda: self._repeat_button_command(key, motor_id, increment_deg),
        )

    def _repeat_button_command(self, key, motor_id, increment_deg):
        self.change_command(motor_id, increment_deg)
        self.repeat_jobs[key] = self.window.after(
            LONG_PRESS_REPEAT_MS,
            lambda: self._repeat_button_command(key, motor_id, increment_deg),
        )

    def _stop_button_repeat(self, key):
        job = self.repeat_jobs.pop(key, None)
        if job is not None:
            self.window.after_cancel(job)

    def set_command(self, motor_id, angle_deg):
        if not math.isfinite(float(angle_deg)):
            self.status_text.set("Target must be finite; command unchanged.")
            return
        config = next(config for config in self.configs if config.DXL_ID == motor_id)
        limit_deg = math.degrees(config.CABLE_MAXIMUM_ANGLE_RAD)
        bounded = max(-limit_deg, min(limit_deg, float(angle_deg)))
        self.command_deg[motor_id].set(bounded)

    def set_from_cable_strokes(self):
        self.stop_oscillation(update_status=False)
        changes = []
        for config in self.configs:
            motor_id = config.DXL_ID
            try:
                requested_mm = float(self.cable_mm[motor_id].get())
            except ValueError:
                self.status_text.set(
                    f"Motor {motor_id} cable travel is not a valid number."
                )
                return
            if not math.isfinite(requested_mm):
                self.status_text.set("Cable travel must be finite; command unchanged.")
                return
            limit_mm = 1.0e3 * config.MAXIMUM_CABLE_SHORTENING_M
            bounded_mm = max(-limit_mm, min(limit_mm, requested_mm))
            angle_deg = math.degrees(
                1.0e-3
                * bounded_mm
                / (POSITIVE_ANGLE_WINDING_SIGN * config.SPOOL_EFFECTIVE_RADIUS_M)
            )
            self.set_command(motor_id, angle_deg)
            self.cable_mm[motor_id].set(f"{bounded_mm:.3f}")
            changes.append(
                f"ID {motor_id}: {bounded_mm:+.3f} mm -> {angle_deg:+.3f} deg"
            )
        self.window.focus_set()
        self.status_text.set("; ".join(changes))

    def start_oscillation(self):
        parameters = {}
        warnings = []
        for config in self.configs:
            motor_id = config.DXL_ID
            try:
                amplitude_mm = float(self.oscillation_amplitude_mm[motor_id].get())
                frequency_hz = float(self.oscillation_frequency_hz[motor_id].get())
            except ValueError:
                self.status_text.set(
                    f"Motor {motor_id}: amplitude and frequency must be numbers."
                )
                return
            limit_mm = 1.0e3 * config.MAXIMUM_CABLE_SHORTENING_M
            if not math.isfinite(amplitude_mm) or not math.isfinite(frequency_hz):
                self.status_text.set("Amplitude and frequency must be finite.")
                return
            if amplitude_mm < 0.0 or amplitude_mm > limit_mm:
                self.status_text.set(
                    f"Motor {motor_id}: amplitude must be between 0 and {limit_mm:.1f} mm."
                )
                return
            if frequency_hz < 0.0 or frequency_hz > MAXIMUM_OSCILLATION_FREQUENCY_HZ:
                self.status_text.set(
                    f"Motor {motor_id}: frequency must be between 0 and "
                    f"{MAXIMUM_OSCILLATION_FREQUENCY_HZ:.1f} Hz."
                )
                return
            amplitude_angle_rad = (
                1.0e-3 * amplitude_mm / config.SPOOL_EFFECTIVE_RADIUS_M
            )
            peak_rate = 2.0 * math.pi * frequency_hz * amplitude_angle_rad
            if peak_rate > config.MAXIMUM_SETPOINT_RATE_RAD_S:
                warnings.append(
                    f"ID {motor_id} requests {peak_rate:.2f} rad/s; hardware is limited "
                    f"to {config.MAXIMUM_SETPOINT_RATE_RAD_S:.2f} rad/s"
                )
            parameters[motor_id] = (amplitude_mm, frequency_hz)

        self.oscillation_parameters = parameters
        self.oscillation_start_time = time.monotonic()
        self.oscillation_running = True
        if warnings:
            self.status_text.set("Oscillation started. Warning: " + "; ".join(warnings))
        else:
            self.status_text.set("Periodic oscillation started for both motors.")

    def stop_oscillation(self, update_status=True):
        was_running = self.oscillation_running
        self.oscillation_running = False
        if update_status:
            self.status_text.set(
                "Oscillation stopped; both motors hold their current targets."
                if was_running
                else "Oscillation is already stopped."
            )

    def stop_and_return_to_zero(self):
        self.stop_oscillation(update_status=False)
        for config in self.configs:
            self.set_command(config.DXL_ID, 0.0)
        self.status_text.set("Oscillation stopped; both targets are returning to zero.")

    def _update_oscillation_targets(self):
        if not self.oscillation_running:
            return
        elapsed = time.monotonic() - self.oscillation_start_time
        for config in self.configs:
            motor_id = config.DXL_ID
            amplitude_mm, frequency_hz = self.oscillation_parameters[motor_id]
            cable_mm = amplitude_mm * math.sin(2.0 * math.pi * frequency_hz * elapsed)
            angle_deg = math.degrees(
                1.0e-3
                * cable_mm
                / (POSITIVE_ANGLE_WINDING_SIGN * config.SPOOL_EFFECTIVE_RADIUS_M)
            )
            self.set_command(motor_id, angle_deg)

    def toggle_enable(self, motor_id):
        if self.ros_node.mode != "hardware":
            return
        if self.emergency_stopped:
            return
        self.enabled[motor_id] = not self.enabled[motor_id]
        self.ros_node.publish_enable(motor_id, self.enabled[motor_id])
        self.enable_text[motor_id].set(
            "Enabled" if self.enabled[motor_id] else "Disabled"
        )

    def set_current_as_zero(self, motor_id):
        if self.ros_node.mode != "hardware":
            return
        self.stop_oscillation(update_status=False)
        if self.emergency_stopped:
            self.status_text.set(
                "Restart the motor safety node before changing zero after an emergency stop."
            )
            return
        if self.enabled[motor_id]:
            self.status_text.set(
                f"Motor {motor_id}: disable the motor before setting current position as zero."
            )
            return
        self.set_command(motor_id, 0.0)
        self.cable_mm[motor_id].set("0.000")
        self.ros_node.publish_set_current_as_zero(motor_id)
        self.status_text.set(f"Motor {motor_id}: zero calibration request sent.")

    def emergency_stop(self):
        self.stop_oscillation(update_status=False)
        if self.ros_node.mode == "simulation":
            self.status_text.set("Simulation paused at current cable targets.")
            return
        self.ros_node.publish_emergency_stop_all()
        for motor_id in self.enabled:
            self.enabled[motor_id] = False
            self.enable_text[motor_id].set("E-stop")
        self.emergency_stopped = True
        self.status_text.set(
            "Emergency stop sent. Restart the dual-motor node before enabling again."
        )

    def update_tick(self):
        # Two feedback topics may be ready during one GUI refresh. Drain both
        # latest samples instead of carrying stale values to the next refresh.
        for _ in range(4):
            rclpy.spin_once(self.ros_node, timeout_sec=0.0)
        self._update_oscillation_targets()
        if self.ros_node.latest_zero_result != self.last_zero_result:
            self.last_zero_result = self.ros_node.latest_zero_result
            if self.last_zero_result:
                self.status_text.set(self.last_zero_result)
        for config in self.configs:
            motor_id = config.DXL_ID
            target_rad = math.radians(float(self.command_deg[motor_id].get()))
            actual_rad = self.ros_node.actual_angles[motor_id]
            stamp = self.ros_node.actual_times[motor_id]
            fresh = (
                stamp is not None
                and time.monotonic() - stamp <= config.COMMAND_TIMEOUT_S
            )
            display_angle_rad = (
                actual_rad if self.ros_node.actual_received[motor_id] else target_rad
            )
            cable_minus, cable_plus, _ = map_angle_to_cables(display_angle_rad)
            actual_signed_mm = 0.5e3 * (cable_minus - cable_plus)
            self.command_text[motor_id].set(
                f"Target {self.command_deg[motor_id].get():+.2f} deg"
            )
            if self.ros_node.actual_received[motor_id]:
                self.actual_text[motor_id].set(
                    f"{'Measured' if fresh else 'STALE feedback'} {math.degrees(actual_rad):+.2f} deg   ({actual_rad:+.6f} rad)"
                )
            else:
                self.actual_text[motor_id].set(
                    f"Simulation target {math.degrees(target_rad):+.2f} deg"
                    if self.ros_node.mode == "simulation"
                    else "Waiting for encoder feedback"
                )
            if self.window.focus_get() is not self.cable_entries[motor_id]:
                self.cable_mm[motor_id].set(f"{actual_signed_mm:+.3f}")
            if self.enabled[motor_id] and not self.emergency_stopped:
                self.ros_node.publish_command(motor_id, target_rad)
            if self.ros_node.mode == "simulation":
                self.ros_node.publish_simulation_command(motor_id, target_rad)
        self.window.after(PUBLISH_PERIOD_MS, self.update_tick)

    def close(self):
        for key in tuple(self.repeat_jobs):
            self._stop_button_repeat(key)
        if self.ros_node.mode == "hardware":
            for motor_id in self.enabled:
                self.ros_node.publish_enable(motor_id, False)
        self.ros_node.destroy_node()
        rclpy.shutdown()
        self.window.destroy()


def main(mode=None):
    """Launch the existing sofa2-style GUI; entry files choose the mode."""
    if mode is None:
        # Retain compatibility with the old interface. The documented direct
        # entry files require no arguments or wrapper scripts.
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument(
            "--mode", choices=("simulation", "hardware"), default=DEFAULT_MODE
        )
        mode = parser.parse_args().mode
    if mode not in ("simulation", "hardware"):
        raise ValueError("mode must be simulation or hardware")
    rclpy.init(args=[])
    window = tk.Tk()
    DualMotorCommandGui(window, DualMotorCommandInterface(mode))
    window.mainloop()


if __name__ == "__main__":
    main()
