"""SOFA dynamics performance benchmark support.

The benchmark uses the same analytical shell mechanics as the examples.  It
only adds a controller that records step wall time and tip motion.

The module is imported by the three benchmark scenes in this directory.  It is
not a second shell formulation and it does not replace the SOFA solver.
"""

import json
import math
import time
from pathlib import Path

import Sofa

from .builders import add_linear_solver, add_required_plugins

PERFORMANCE_OUTPUT_DIR = (
    Path(__file__).resolve().parents[1]
    / "benchmark"
    / "benchmark_outputs"
    / "dynamics_performance"
)


def _curv_abs(geometry, rod_index):
    """Return section boundaries for both ShellGeometry and WingShellGeometry."""
    try:
        return geometry.curv_abs(rod_index)
    except TypeError:
        return geometry.curv_abs()


def _rod_lengths(geometry):
    method = getattr(geometry, "rod_lengths", None)
    return list(method()) if callable(method) else None


def _geometry_attributes(geometry):
    attributes = {
        "nRods": geometry.n_rods,
        "nSections": geometry.sections,
        "length": geometry.length,
        "radius": geometry.radius,
        "geometryMode": geometry.mode,
        "width": geometry.width,
        "basePositions": list(geometry.base_positions),
        "closed": geometry.is_closed,
    }
    lengths = _rod_lengths(geometry)
    if lengths is not None:
        attributes["rodLengths"] = lengths
    return attributes


def _xyz(data):
    value = data.value if hasattr(data, "value") else data
    if hasattr(value, "tolist"):
        value = value.tolist()
    point = value[-1]
    return [float(point[index]) for index in range(3)]


def _norm(vector):
    return math.sqrt(sum(float(value) * float(value) for value in vector))


def _profile_summary(profile):
    geometry = profile["geometry"]
    return {
        "case": profile["name"],
        "geometry": {
            "mode": geometry.mode,
            "rods": geometry.n_rods,
            "sections": geometry.sections,
            "closed": geometry.is_closed,
            "length": geometry.length,
            "width": geometry.width,
            "radius": geometry.radius,
        },
        "material": {
            "young_modulus": profile["young_modulus"],
            "poisson_ratio": profile["poisson_ratio"],
            "thickness": profile["thickness"],
            "shear_correction": profile["shear_correction"],
            "drilling_correction": profile["drilling_correction"],
        },
        "mass": {
            "density": profile["density"],
            "thickness": profile["mass_thickness"],
            "mass_scale": profile["mass_scale"],
            "drilling_alpha": profile["drilling_alpha"],
        },
        "dynamics": {
            "dt": profile["dt"],
            "gravity": list(profile["gravity"]),
            "rayleigh_mass": profile["rayleigh_mass"],
            "rayleigh_stiffness": profile["rayleigh_stiffness"],
        },
    }


class DynamicsPerformanceRecorder(Sofa.Core.Controller):
    """Record mechanics timing and tip motion for one SOFA run.

    The recorder is attached to the root node and receives animation begin/end
    events.  Step timing covers the SOFA animation step between those events.
    JSON checkpoint writes happen after the step timing has been sampled.
    """

    def __init__(
        self,
        root,
        tip_mo,
        profile,
        output_path,
        max_steps,
        *args,
        **kwargs,
    ):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        self.listening.value = True
        self.root = root
        self.tip_mo = tip_mo
        self.profile = profile
        self.output_path = Path(output_path)
        self.max_steps = int(max_steps)
        self.step = 0
        self.step_start = None
        self.run_start = None
        self.previous_position = None
        self.step_wall_times = []
        self.simulation_times = []
        self.tip_positions = []
        self.tip_speeds = []
        self.tip_increments = []
        self.written_steps = 0

    def onAnimateBeginEvent(self, _event):
        now = time.perf_counter()
        if self.run_start is None:
            self.run_start = now
        self.step_start = now

    def onAnimateEndEvent(self, _event):
        if self.step_start is None:
            return

        now = time.perf_counter()
        self.step += 1
        step_wall = now - self.step_start
        position = _xyz(self.tip_mo.position)
        velocity = _xyz(self.tip_mo.velocity)
        increment = (
            _norm([position[i] - self.previous_position[i] for i in range(3)])
            if self.previous_position is not None
            else float("inf")
        )
        speed = _norm(velocity)
        self.previous_position = list(position)

        self.step_wall_times.append(step_wall)
        self.simulation_times.append(self.step * float(self.profile["dt"]))
        self.tip_positions.append(position)
        self.tip_speeds.append(speed)
        self.tip_increments.append(increment)

        if self.step % 25 == 0 or self.step >= self.max_steps:
            self._write()

    def _write(self):
        measured = self.step_wall_times
        payload = {
            **_profile_summary(self.profile),
            "completed_steps": self.step,
            "max_steps": self.max_steps,
            "step_wall_ms": {
                "mean": 1000.0 * sum(measured) / len(measured) if measured else 0.0,
            },
            "tip_position": self.tip_positions[-1] if self.tip_positions else None,
            "tip_velocity": self.tip_speeds[-1] if self.tip_speeds else None,
            "trajectory": {
                "simulation_time": self.simulation_times,
                "tip_position": self.tip_positions,
                "tip_speed": self.tip_speeds,
                "tip_increment": self.tip_increments,
                "step_wall_ms": [1000.0 * value for value in self.step_wall_times],
            },
        }
        self.output_path.parent.mkdir(parents=True, exist_ok=True)
        self.output_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        self.written_steps = self.step


def _add_rod_chain(solver, geometry, profile):
    rod_strain_paths = []
    frame_mos = []
    curvatures = []
    for rod in range(geometry.n_rods):
        rod_node = solver.addChild(f"rod_{rod}")
        frames = geometry.rod_frame_positions(rod)
        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[frames[0]],
            showObject=False,
            tags="NoPicking",
        )
        base_node.addObject(
            "RestShapeSpringsForceField",
            template="Rigid3d",
            name="base_clamp",
            mstate="@base_mo",
            points=[0],
            external_points=[0],
            stiffness=profile["clamp_stiffness"],
            angularStiffness=profile["clamp_stiffness"],
        )

        frame_node = rod_node.addChild("frames")
        frame_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=frames,
            showObject=False,
            tags="NoPicking",
        )
        frame_node.addObject(
            "RestShapeSpringsForceField",
            template="Rigid3d",
            name="frame_base_clamp",
            mstate="@FramesMO",
            points=[0],
            external_points=[0],
            stiffness=profile["clamp_stiffness"],
            angularStiffness=profile["clamp_stiffness"],
        )
        frame_mos.append(frame_mo)

        strain_node = frame_node.addChild("strain")
        rod_q = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="q_rod",
            position=[
                [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
                for _ in range(geometry.sections)
            ],
            tags="NoPicking",
        )
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            name="frames_to_strain",
            input1=frame_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_q.getLinkPath(),
            curv_abs_input=_curv_abs(geometry, rod),
            curv_abs_output=_curv_abs(geometry, rod),
            radius=getattr(geometry, "rod_radius", 0.005),
        )
        rod_strain_paths.append(rod_q.getLinkPath())
        curvatures.append(_curv_abs(geometry, rod))

    return rod_strain_paths, frame_mos, curvatures


def create_performance_scene(root, profile):
    """Build one complete dynamic SOFA scene from a performance profile."""
    geometry = profile["geometry"]
    add_required_plugins(root)
    root.gravity = list(profile["gravity"])
    root.dt = profile["dt"]
    root.addObject(
        "VisualStyle",
        displayFlags="hideVisualModels hideBehaviorModels hideCollisionModels hideMechanicalMappings",
    )
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1.0e-6, maxIterations=500)

    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        name="time_integrator",
        firstOrder=False,
        rayleighMass=profile["rayleigh_mass"],
        rayleighStiffness=profile["rayleigh_stiffness"],
    )
    add_linear_solver(solver)
    solver.addObject("GenericConstraintCorrection")

    rod_strain_paths, frame_mos, _ = _add_rod_chain(solver, geometry, profile)
    shell_q = solver.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=geometry.shell_q_rest_positions(),
        tags="NoPicking",
    )
    shell_q.addObject(
        "StrainAssemblyMapping",
        name="assemble_rod_strains",
        input=" ".join(rod_strain_paths),
        output=shell_q_mo.getLinkPath(),
    )

    component_geometry = _geometry_attributes(geometry)
    shell_q.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_force",
        **component_geometry,
        youngModulus=profile["young_modulus"],
        poissonRatio=profile["poisson_ratio"],
        shellThickness=profile["thickness"],
        shearCorrection=profile["shear_correction"],
        drillingCorrection=profile["drilling_correction"],
        parallelAssembly=True,
        parallelAssemblyThreads=profile["assembly_threads"],
        parallelAssemblyMinGaussPoints=profile["assembly_min_gauss_points"],
    )
    shell_q.addObject(
        "CosseratMass",
        template="Vec6d",
        name="shell_mass",
        **component_geometry,
        density=profile["density"],
        shellThickness=profile["mass_thickness"],
        drillingAlpha=profile["drilling_alpha"],
        massScale=profile["mass_scale"],
        enableConsistentGravity=True,
        enableConvectiveInertia=True,
        includeZDot=True,
        includeAd=True,
        parallelAssembly=True,
        parallelAssemblyThreads=profile["assembly_threads"],
        parallelAssemblyMinGaussPoints=profile["assembly_min_gauss_points"],
    )

    surface = solver.addChild("surface")
    surface.addObject(
        "MeshTopology",
        name="surface_topology",
        quads=geometry.surface_quads(),
    )
    surface_mo = surface.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="surface_points",
        position=geometry.surface_positions(),
        showObject=False,
        tags="NoPicking",
    )
    surface.addObject(
        "ShellGaussPointMapping",
        template="Vec6d,Vec3d",
        name="shell_surface_mapping",
        input=shell_q_mo.getLinkPath(),
        output=surface_mo.getLinkPath(),
        **component_geometry,
        samplesPerStrip=geometry.samples_per_strip,
        samplesPerSection=geometry.samples_per_section,
        drawPoints=False,
    )
    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel",
        name="surface_visual",
        quads="@../surface_topology.quads",
        color=[0.18, 0.55, 0.95, 0.35],
    )
    visual.addObject("IdentityMapping", input="@../surface_points", output="@surface_visual")

    output_path = PERFORMANCE_OUTPUT_DIR / f"{profile['name']}.json"
    root.addObject(
        DynamicsPerformanceRecorder(
            root,
            frame_mos[-1],
            profile,
            output_path,
            max_steps=profile["max_steps"],
        )
    )
    return root
