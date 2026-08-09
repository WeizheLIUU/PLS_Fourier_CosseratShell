"""Named experimental protocols for the four side-cable fish tail.

Each non-negative entry is the physical hanging mass attached to one cable.
The scene converts it to a commanded tension with ``T = force_scale * m * g``.
"""

from __future__ import annotations

from copy import deepcopy


CABLE_NAMES = (
    "left_side_cable_minus_z",
    "left_side_cable_plus_z",
    "right_side_cable_minus_z",
    "right_side_cable_plus_z",
)


def _masses(**values):
    result = {name: 0.0 for name in CABLE_NAMES}
    result.update(values)
    return result


# The first five scenes establish the minimum identification set.  The two
# additional scenes make axial/membrane and damping validation observable.
CASES = {
    "01_gravity_baseline": {
        "title": "Gravity baseline",
        "description": "No cable load; checks specimen mass, reference registration, and sag.",
        "cable_masses_kg": _masses(),
    },
    "02_left_minus_z_single": {
        "title": "Left outer rod, -Z cable",
        "description": "Single-cable bending of the lower outer rod.",
        "cable_masses_kg": _masses(left_side_cable_minus_z=0.020),
    },
    "03_left_plus_z_single": {
        "title": "Left outer rod, +Z cable",
        "description": "Opposite single-cable bending; validates the left pair symmetry.",
        "cable_masses_kg": _masses(left_side_cable_plus_z=0.020),
    },
    "04_right_minus_z_single": {
        "title": "Right outer rod, -Z cable",
        "description": "Single-cable bending of the upper outer rod.",
        "cable_masses_kg": _masses(right_side_cable_minus_z=0.020),
    },
    "05_right_plus_z_single": {
        "title": "Right outer rod, +Z cable",
        "description": "Opposite single-cable bending; validates the right pair symmetry.",
        "cable_masses_kg": _masses(right_side_cable_plus_z=0.020),
    },
    "06_pair_cotension": {
        "title": "Antagonistic-pair co-tension",
        "description": "Equal loads on both cables of the left rod; checks axial/membrane coupling.",
        "cable_masses_kg": _masses(
            left_side_cable_minus_z=0.020,
            left_side_cable_plus_z=0.020,
        ),
    },
    "07_bilateral_differential": {
        "title": "Bilateral differential pull",
        "description": "Opposite-side loads on the two outer rods; validates coupled tail bending/twist.",
        "cable_masses_kg": _masses(
            left_side_cable_minus_z=0.020,
            right_side_cable_plus_z=0.020,
        ),
    },
    "08_left_step_release": {
        "title": "Left cable step and release",
        "description": "Transient test for Rayleigh damping; do not use its final state for static fitting.",
        "cable_masses_kg": _masses(left_side_cable_minus_z=0.020),
        "release_step": 700,
    },
}


def case_config(name: str) -> dict:
    """Return an independent mutable configuration for a named protocol."""
    if name not in CASES:
        raise KeyError(f"Unknown fish-tail side-cable case '{name}'")
    config = deepcopy(CASES[name])
    config["name"] = name
    return config
