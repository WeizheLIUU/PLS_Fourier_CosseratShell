"""Small, explicit parameter groups shared by shell scene files."""

from dataclasses import dataclass


@dataclass(frozen=True)
class GeometryParameters:
    rods: int
    sections: int
    transverse_refinement: int
    radius: float
    rod_radius: float
    mode: str
    closed: bool
    width: float
    length: float
    base_positions: tuple[float, ...] = ()
    samples_per_strip: int = 1
    samples_per_section: int = 1


@dataclass(frozen=True)
class DynamicsParameters:
    time_step: float
    first_order_relaxation: bool
    rayleigh_mass: float
    rayleigh_stiffness: float
    gravity: tuple[float, float, float]


@dataclass(frozen=True)
class MassParameters:
    density: float
    thickness: float
    drilling_alpha: float
    cylinder_scale: float
    plate_scale: float
    consistent_frame_gravity: bool = False
    consistent_shell_gravity: bool = False

    def __post_init__(self):
        if self.consistent_frame_gravity and self.consistent_shell_gravity:
            raise ValueError("frame gravity and shell Gauss gravity are mutually exclusive")


@dataclass(frozen=True)
class MaterialParameters:
    cylinder_young_modulus: float
    plate_young_modulus: float
    poisson_ratio: float
    thickness: float
    shear_correction: float
    drilling_correction: float
    constitutive_model: str = "six_parameter"


@dataclass(frozen=True)
class BoundaryParameters:
    clamp_base: bool
    clamp_stiffness: float
    mouse_button: str
    mouse_stiffness: float
    mouse_arrow_size: float
    clamp_tip: bool = False


@dataclass(frozen=True)
class AssemblyParameters:
    parallel: bool = True
    parallel_threads: int = 0
    parallel_min_gauss_points: int = 64


@dataclass(frozen=True)
class LoadParameters:
    force: tuple[float, float, float]
    moment: tuple[float, float, float]
    target: str = "frame"
    moment_application: str = "frame_moment"
    frame: str = "base"
    mode: str = "constant"
    scale: float = 1.0
    wrench_is_total: bool = True
    arrow_size: float = 0.02
    ramp_steps: int = 1
    ramp_profile: str = "linear"
    follower_tangent: bool = True


@dataclass(frozen=True)
class VisualParameters:
    show_rigid_frames: bool
    show_rod_centerlines: bool
    rigid_frame_scale: float
    rod_line_width: float
    color_quantity: str = "energyDensity"
    color_range: tuple[float, float] = (0.0, 0.5)
    color_alpha: float = 0.65
    color_samples_per_section: int = 6
    color_samples_per_strip: int = 6
    draw_forcefield_colors: bool = True
