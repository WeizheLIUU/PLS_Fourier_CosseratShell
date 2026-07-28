"""Parameter profiles for the dynamics performance benchmark.

The profiles intentionally mirror existing shell examples:

* plate: regular open plate under gravity;
* cylinder: closed cylindrical shell under gravity;
* semi_cylinder: irregular custom rod layout;
* complex_wing: tapered, swept custom wing layout.

Only the recorder is new.  The shell kinematics, forcefield, mass, gravity
path, and implicit solver are the same component families used by the examples.
"""

from shell_scene.geometry import ShellGeometry
from shell_scene.parameters import GeometryParameters
from shell_scene.wing import WingGeometryParameters, WingShellGeometry


def _common(name, geometry, young_modulus, mass_scale, gravity, rayleigh_mass, rayleigh_stiffness):
    return {
        "name": name,
        "geometry": geometry,
        "young_modulus": young_modulus,
        "poisson_ratio": 0.30,
        "thickness": 0.01,
        "shear_correction": 5.0 / 6.0,
        "drilling_correction": 0.70,
        "density": 1.0,
        "mass_thickness": 0.01,
        "mass_scale": mass_scale,
        "drilling_alpha": 1.0,
        "dt": 0.01,
        "gravity": tuple(gravity),
        "rayleigh_mass": rayleigh_mass,
        "rayleigh_stiffness": rayleigh_stiffness,
        "clamp_stiffness": 1.0e10,
        "assembly_threads": 8,
        "assembly_min_gauss_points": 64,
        "min_steps": 100,
        "velocity_tolerance": 5.0e-4,
        "increment_tolerance": 5.0e-6,
        "stable_window": 40,
        "checkpoint_interval": 25,
        "max_steps": 1200,
    }


def make_performance_case(name):
    """Return one complete profile used by a runnable benchmark scene."""
    key = str(name).lower()
    if key == "plate":
        geometry = ShellGeometry(GeometryParameters(
            rods=8, sections=8, transverse_refinement=1,
            radius=0.10, rod_radius=0.002, mode="plate", closed=False,
            width=0.20, length=0.40, samples_per_strip=2, samples_per_section=2,
        ))
        return _common("plate", geometry, 2.0e6, 1.0, (0.0, 0.0, -98.0), 0.05, 0.05)

    if key == "cylinder":
        geometry = ShellGeometry(GeometryParameters(
            rods=8, sections=10, transverse_refinement=1,
            radius=0.05, rod_radius=0.005, mode="cylinder", closed=True,
            width=0.10, length=1.0, samples_per_strip=2, samples_per_section=2,
        ))
        profile = _common("cylinder", geometry, 5.0e4, 8.0, (0.0, 0.0, -40.0), 0.10, 0.05)
        profile["shear_correction"] = 0.10
        return profile

    if key == "semi_cylinder":
        geometry = ShellGeometry(GeometryParameters(
            rods=5, sections=8, transverse_refinement=1,
            radius=0.05, rod_radius=0.005, mode="custom", closed=False,
            width=0.10, length=0.30,
            base_positions=(
                0.0, -0.10, 0.0,
                0.0, -0.05, -0.01,
                0.0, 0.0, -0.04,
                0.0, 0.05, -0.08,
                0.0, 0.10, -0.10,
            ),
            samples_per_strip=2, samples_per_section=2,
        ))
        return _common("semi_cylinder", geometry, 2.0e5, 20.0, (0.0, 0.0, -10.0), 0.05, 0.05)

    if key == "complex_wing":
        geometry = WingShellGeometry(WingGeometryParameters(
            rods=8, sections=8, transverse_refinement=1,
            radius=0.10, rod_radius=0.002, mode="custom", closed=False,
            width=0.20, length=0.40, layout_enabled=True, layout_preset="fan",
            root_y=-0.10, span=0.28, root_chord=0.20,
            tip_chord=0.084, leading_edge_sweep=0.045, dihedral=0.012,
            taper_exponent=0.85, span_distribution_exponent=1.15,
            samples_per_strip=2, samples_per_section=2,
        ))
        return _common("complex_wing", geometry, 2.0e6, 1.0, (0.0, 0.0, -98.0), 0.05, 0.05)

    raise ValueError(f"unknown dynamics performance case: {name}")

