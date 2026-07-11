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


__all__ = ["add_shell_mass", "add_shell_material", "material_value", "shell_frame_mass_per_rod"]
