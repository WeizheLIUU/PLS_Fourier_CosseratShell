"""Explicit parameter groups shared by the Cosserat shell scenes.

The scene files deliberately keep these values near ``createScene`` instead of
spreading individual constants through helper functions.  A parameter object is
only configuration: it does not create a SOFA component and it does not contain
simulation state.  Builders convert it to SOFA data fields when the scene graph
is assembled.

The distinction is important when reproducing a result.  Geometry and material
parameters define the physical model, while visual sampling and solver settings
define how that model is displayed or integrated.  Changing the first group can
change the result; changing only visual sampling must not.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class GeometryParameters:
    """Reference layout shared by mechanics, mappings, visual, and collision.

    ``rods`` and ``sections`` determine the mechanical PCS resolution.  The two
    ``samples`` fields only determine mapped surface resolution.  ``base_positions``
    is a flat ``x,y,z`` list with three values per effective rod; an empty tuple
    selects the built-in plate/cylinder layout.
    """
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
    """Time integration and root gravity settings for a scene."""
    time_step: float
    first_order_relaxation: bool
    rayleigh_mass: float
    rayleigh_stiffness: float
    gravity: tuple[float, float, float]


@dataclass(frozen=True)
class MassParameters:
    """Continuum shell mass and the two mutually exclusive gravity paths.

    ``consistent_shell_gravity`` uses the shell Gauss-point mass component.
    ``consistent_frame_gravity`` is an explicit comparison path that distributes
    equivalent body gravity to Rigid3d frames.  Enabling both would double count
    gravity and is rejected in ``__post_init__``.
    """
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
    """Six-parameter shell constitutive inputs."""
    cylinder_young_modulus: float
    plate_young_modulus: float
    poisson_ratio: float
    thickness: float
    shear_correction: float
    drilling_correction: float
    constitutive_model: str = "six_parameter"


@dataclass(frozen=True)
class BoundaryParameters:
    """Clamping and mouse-attachment settings used by interactive scenes."""
    clamp_base: bool
    clamp_stiffness: float
    mouse_button: str
    mouse_stiffness: float
    mouse_arrow_size: float
    clamp_tip: bool = False


@dataclass(frozen=True)
class AssemblyParameters:
    """Optional parallel assembly settings for forcefield construction."""
    parallel: bool = True
    parallel_threads: int = 0
    parallel_min_gauss_points: int = 64


@dataclass(frozen=True)
class LoadParameters:
    """External load description before it is converted to a SOFA component.

    ``target='frame'`` means a native Rigid3d wrench and is the standard path.
    Other targets are retained for historical comparison scenes.  ``ramp_steps``
    controls load activation over animation steps, not mechanical resolution.
    """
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
    """Visualization-only switches and energy-overlay sampling settings."""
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
