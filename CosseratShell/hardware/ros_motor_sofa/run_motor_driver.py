#!/usr/bin/env python3
"""Prepare ROS and dialout access, then start the dual-motor safety node."""

from __future__ import annotations

import argparse
import getpass
import grp
import os
import shlex
import sys
from pathlib import Path


THIS_FILE = Path(__file__).resolve()
THIS_DIRECTORY = THIS_FILE.parent
ROS_SETUP = Path(os.environ.get("COSSERAT_ROS_SETUP", "/opt/ros/humble/setup.bash"))
try:
    from .motor_config import DEVICE_NAME
except ImportError:
    from motor_config import DEVICE_NAME
SERIAL_DEVICE = Path(DEVICE_NAME)
MOTOR_NODE = THIS_DIRECTORY / "dual_motor_driver.py"
REEXEC_GUARD = "COS_DUAL_MOTOR_DIALOUT_READY"


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Load ROS 2, activate dialout access and start the dual-motor node"
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Check the environment only; do not access the serial port or start the motor node.",
    )
    return parser.parse_args()


def command_text(command):
    return shlex.join(str(part) for part in command)


def validate_files():
    missing = [path for path in (ROS_SETUP, MOTOR_NODE) if not path.exists()]
    if missing:
        raise RuntimeError("Missing files: " + ", ".join(str(path) for path in missing))


def reexec_with_ros_environment(arguments):
    command = [sys.executable, str(THIS_FILE), *arguments]
    shell_command = (
        f"source {shlex.quote(str(ROS_SETUP))} && exec {command_text(command)}"
    )
    os.execv("/bin/bash", ["bash", "-lc", shell_command])


def user_is_persistent_dialout_member():
    user = getpass.getuser()
    group = grp.getgrnam("dialout")
    return user in group.gr_mem or os.getgid() == group.gr_gid


def serial_access_is_ready():
    return SERIAL_DEVICE.exists() and os.access(SERIAL_DEVICE, os.R_OK | os.W_OK)


def reexec_with_dialout(arguments):
    if not SERIAL_DEVICE.exists():
        raise RuntimeError(
            f"{SERIAL_DEVICE} does not exist. Check the U2D2, USB cable and motor power supply."
        )
    if not user_is_persistent_dialout_member():
        raise RuntimeError(
            "The current user is not a persistent dialout member. Run once: "
            "sudo usermod -aG dialout $USER"
        )
    if os.environ.get(REEXEC_GUARD) == "1":
        raise RuntimeError(
            f"Cannot read/write after activating dialout: {SERIAL_DEVICE}."
        )

    command = [sys.executable, str(THIS_FILE), *arguments]
    shell_command = f"export {REEXEC_GUARD}=1; exec {command_text(command)}"
    os.execvp("sg", ["sg", "dialout", "-c", shell_command])


def start_motor_node():
    print(
        "ROS 2 and serial permissions are ready. Starting the dual-motor safety node."
    )
    print("Both motors remain disabled at startup. Press Ctrl+C to shut down.")
    os.execv(sys.executable, [sys.executable, str(MOTOR_NODE)])


def main():
    arguments = parse_arguments()
    validate_files()
    forwarded_arguments = ["--dry-run"] if arguments.dry_run else []

    if arguments.dry_run:
        print("Environment checks passed; no serial access or motor node startup.")
        print("Target node: " + command_text([sys.executable, str(MOTOR_NODE)]))
        return

    if os.environ.get("ROS_DISTRO") != "humble":
        reexec_with_ros_environment(forwarded_arguments)
    if not serial_access_is_ready():
        reexec_with_dialout(forwarded_arguments)
    start_motor_node()


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        pass
    except Exception as error:
        print(f"Startup failed: {error}", file=sys.stderr)
        raise SystemExit(1)
