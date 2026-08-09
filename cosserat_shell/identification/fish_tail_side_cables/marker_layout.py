"""Sensor layout shared by the SOFA scene, CSV generator, and fitter."""

# Fixed laboratory registration markers.
REFERENCE_MARKERS = {
    "R0_root_lower": (-0.020, -0.055, 0.000),
    "R1_root_upper": (-0.020, 0.055, 0.000),
    "R2_root_normal": (-0.020, 0.000, 0.030),
}

# (rod index, PCS frame index, RGBA color).
SHELL_MARKERS = {
    "M0_lower_root": (0, 1, (0.10, 0.35, 0.95, 1.0)),
    "M1_lower_mid": (0, 4, (0.10, 0.35, 0.95, 1.0)),
    "M2_lower_tip": (0, 8, (0.10, 0.35, 0.95, 1.0)),
    "M3_lower_inner_tip": (2, 8, (0.10, 0.65, 0.85, 1.0)),
    "M4_center_quarter": (4, 2, (0.95, 0.55, 0.05, 1.0)),
    "M5_center_mid": (4, 4, (0.95, 0.55, 0.05, 1.0)),
    "M6_center_tip": (4, 8, (0.95, 0.35, 0.05, 1.0)),
    "M7_upper_inner_tip": (6, 8, (0.10, 0.70, 0.35, 1.0)),
    "M8_upper_mid": (8, 4, (0.75, 0.10, 0.25, 1.0)),
    "M9_upper_tip": (8, 8, (0.75, 0.10, 0.25, 1.0)),
}
