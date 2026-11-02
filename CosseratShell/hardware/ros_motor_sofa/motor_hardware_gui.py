"""Explicit hardware GUI entry, retaining the migrated sofa2 controls.

This GUI communicates over ROS only. It starts disabled and opens no serial
device; the separately started driver is the sole owner of the motor port.
"""

try:
    from .motor_control_gui import main
except ImportError:
    from motor_control_gui import main


if __name__ == "__main__":
    main(mode="hardware")
