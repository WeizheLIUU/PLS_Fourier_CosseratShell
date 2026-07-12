"""Shell constitutive energy and continuum mass assembly."""

from .builders import add_shell_mass, add_shell_material


def material_value(geometry, *, cylinder, plate):
    return plate if geometry.mode == "plate" else cylinder


def shell_frame_mass_per_rod(geometry, mass):
    """Total continuum shell mass represented by one rod's frame gravity load."""
    if geometry.n_rods <= 0:
        return 0.0
    scale = material_value(geometry, cylinder=mass.cylinder_scale, plate=mass.plate_scale)
    total_mass = mass.density * mass.thickness * scale * geometry.length * geometry.cross_section_measure()
    return total_mass / geometry.n_rods


def shell_frame_gravity_parameters(geometry, mass, rod_index):
    """Return per-rod mass and optional consistent axial gravity weights."""
    equal_mass = shell_frame_mass_per_rod(geometry, mass)
    if not mass.consistent_frame_gravity or geometry.n_rods <= 1:
        return equal_mass, None

    if geometry.is_closed or geometry.mode == "cylinder":
        transverse_weights = [1.0] * geometry.n_rods
    else:
        distances = [
            sum(
                (geometry.rod_base_position(i + 1)[axis] - geometry.rod_base_position(i)[axis]) ** 2
                for axis in range(3)
            ) ** 0.5
            for i in range(geometry.n_rods - 1)
        ]
        transverse_weights = [0.0] * geometry.n_rods
        transverse_weights[0] = 0.5 * distances[0]
        transverse_weights[-1] = 0.5 * distances[-1]
        for i in range(1, geometry.n_rods - 1):
            transverse_weights[i] = 0.5 * (distances[i - 1] + distances[i])

    transverse_sum = sum(transverse_weights)
    if transverse_sum <= 0.0:
        rod_mass = equal_mass
    else:
        rod_mass = equal_mass * geometry.n_rods * transverse_weights[rod_index] / transverse_sum

    axial_weights = [1.0] * (geometry.sections + 1)
    if geometry.sections >= 1:
        axial_weights[0] = 0.5
        axial_weights[-1] = 0.5
    return rod_mass, axial_weights


__all__ = [
    "add_shell_mass",
    "add_shell_material",
    "material_value",
    "shell_frame_gravity_parameters",
    "shell_frame_mass_per_rod",
]
