"""Shared direction and travel-limit mapping for a dual-track spool."""

import math


try:
    from .motor_config import SPOOL_EFFECTIVE_RADIUS_M, MAXIMUM_CABLE_SHORTENING_M
except ImportError:
    from motor_config import SPOOL_EFFECTIVE_RADIUS_M, MAXIMUM_CABLE_SHORTENING_M
# +1 winds side_cable_minus_z for a positive ROS angle; -1 swaps the pair.
POSITIVE_ANGLE_WINDING_SIGN = 1.0


def maximum_safe_angle_rad():
    """Return the maximum angle allowed by the cable travel limit."""
    return MAXIMUM_CABLE_SHORTENING_M / SPOOL_EFFECTIVE_RADIUS_M


def map_angle_to_cables(angle_rad):
    """Map a signed motor angle to equal-and-opposite differential travels."""
    angle_rad = float(angle_rad)
    if not math.isfinite(angle_rad):
        raise ValueError("Motor angle must be finite")
    winding_angle = POSITIVE_ANGLE_WINDING_SIGN * angle_rad
    requested_shortening = SPOOL_EFFECTIVE_RADIUS_M * winding_angle
    cable_minus = max(
        -MAXIMUM_CABLE_SHORTENING_M,
        min(MAXIMUM_CABLE_SHORTENING_M, requested_shortening),
    )
    cable_plus = -cable_minus
    limited = abs(requested_shortening) > MAXIMUM_CABLE_SHORTENING_M
    return cable_minus, cable_plus, limited


def degrees_to_radians(angle_deg):
    return math.radians(float(angle_deg))
