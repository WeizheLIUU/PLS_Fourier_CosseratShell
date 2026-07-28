"""Shared Route-C Cosserat shell scene using the 0-order PCS rod model."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import math

import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.geometry import ShellGeometry
from shell_scene.loads import (
    LoadRampController,
    add_sofa_frame_load,
    frame_load_wrench_from_geometry,
    uses_frame_mapping,
    uses_ramp,
    uses_shell_wrench,
)
from shell_scene.mechanics import material_value
from shell_scene.parameters import (
    AssemblyParameters,
    BoundaryParameters,
    DynamicsParameters,
    GeometryParameters,
    LoadParameters,
    MassParameters,
    MaterialParameters,
    VisualParameters,
)


GEOMETRY = ShellGeometry(GeometryParameters(
    rods=8, sections=10, transverse_refinement=1, radius=0.05, rod_radius=0.005,
    mode="cylinder", closed=True, width=0.10, length=1.0, samples_per_strip=2, samples_per_section=2,
))
DYNAMICS = DynamicsParameters(
    time_step=0.01, first_order_relaxation=False, rayleigh_mass=0.1,
    rayleigh_stiffness=0.1, gravity=(0.0, 0.0, 0.0),
)
MASS = MassParameters(
    density=1.0,
    thickness=0.01,
    drilling_alpha=1.0,
    cylinder_scale=80.0,
    plate_scale=20.0,
    consistent_shell_gravity=True,  # options: True = shell Gauss gravity; False = disabled
)
MATERIAL = MaterialParameters(
    cylinder_young_modulus=1.0e5, plate_young_modulus=2.0e5, poisson_ratio=0.8,
    thickness=0.01, shear_correction=5.0 / 6.0, drilling_correction=0.7,
    constitutive_model="six_parameter",  # options: "six_parameter", "legacy"
)
BOUNDARY = BoundaryParameters(
    clamp_base=True, clamp_stiffness=1.0e10, mouse_button="Left", mouse_stiffness=300.0, mouse_arrow_size=0.01,
)
LOAD = LoadParameters(force=(-20.0, 0.0, 0.0), moment=(0.0, 0.0, 0.0), target="frame", ramp_steps=50)
VISUAL = VisualParameters(
    show_rigid_frames=True, show_rod_centerlines=True, rigid_frame_scale=0.02, rod_line_width=0.01,
)
ASSEMBLY = AssemblyParameters(parallel_threads=8)


class BucklingDiagnostic(Sofa.Core.Controller):
    """Read-only report separating global drift from a buckling mode."""

    def __init__(self, frame_states):
        super().__init__()
        self.frame_states = frame_states
        self.step = 0

    def onAnimateEndEvent(self, _event):
        self.step += 1
        if self.step % 10 != 0:
            return

        section_centers = []
        section_radii = []
        for section in range(GEOMETRY.sections + 1):
            points = [
                list(state.position.value[section][:3])
                for state in self.frame_states
            ]
            center = [
                sum(point[axis] for point in points) / len(points)
                for axis in range(3)
            ]
            radius = sum(
                math.sqrt(
                    (point[1] - center[1]) ** 2
                    + (point[2] - center[2]) ** 2
                )
                for point in points
            ) / len(points)
            section_centers.append(center)
            section_radii.append(radius)

        base = section_centers[0]
        tip = section_centers[-1]
        lateral_tip = math.sqrt(
            (tip[1] - base[1]) ** 2 + (tip[2] - base[2]) ** 2
        )
        centerline_bend = 0.0
        for section, center in enumerate(section_centers):
            alpha = section / GEOMETRY.sections
            straight = [
                (1.0 - alpha) * base[axis] + alpha * tip[axis]
                for axis in range(3)
            ]
            deviation = math.sqrt(
                (center[1] - straight[1]) ** 2
                + (center[2] - straight[2]) ** 2
            )
            centerline_bend = max(centerline_bend, deviation)
        radius_change = max(section_radii) - min(section_radii)
        print(
            f"[buckling] step={self.step:04d} "
            f"tip_lateral={lateral_tip:.6e} "
            f"centerline_bend={centerline_bend:.6e} "
            f"radius_range={radius_change:.6e}"
        )


def createScene(root):
    add_required_plugins(root)
    root.gravity = DYNAMICS.gravity
    root.dt = DYNAMICS.time_step
    root.addObject("BackgroundSetting", color="0.3 0.3 0.3 0")
    root.addObject(
        "AttachBodyButtonSetting",
        button=BOUNDARY.mouse_button,
        stiffness=BOUNDARY.mouse_stiffness,
        arrowSize=BOUNDARY.mouse_arrow_size,
    )
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1e-6, maxIterations=500)

    root.addObject("CollisionPipeline", depth=6)
    root.addObject("ParallelBruteForceBroadPhase")
    root.addObject("ParallelBVHNarrowPhase")
    root.addObject("NewProximityIntersection", alarmDistance=3, contactDistance=2)
    root.addObject(
        "RuleBasedContactManager",
        responseParams="mu=0.0 stiffness=1000",
        response="FrictionContactConstraint",
        rules="default",
    )
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels hideMechanicalMappings hideCollisionModels",
    )

    solver = root.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        name="time_integrator",
        firstOrder=DYNAMICS.first_order_relaxation,
        rayleighMass=DYNAMICS.rayleigh_mass,
        rayleighStiffness=DYNAMICS.rayleigh_stiffness,
    )
    add_linear_solver(solver)
    solver.addObject("GenericConstraintCorrection")

    rod_state_paths = []
    frame_loads = []
    frame_states = []
    for rod in range(GEOMETRY.n_rods):
        rod_node = solver.addChild(f"rod_{rod}_strain")
        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[GEOMETRY.rod_frame_positions(rod)[0]],
            showObject=False,
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
            tags="NoPicking",
        )
        if BOUNDARY.clamp_base:
            base_node.addObject(
                "RestShapeSpringsForceField",
                name="base_spring",
                stiffness=BOUNDARY.clamp_stiffness,
                angularStiffness=BOUNDARY.clamp_stiffness,
                external_points=[0],
                mstate="@base_mo",
                points=[0],
                template="Rigid3d",
            )

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=GEOMETRY.rod_frame_positions(rod),
            showObject="1" if VISUAL.show_rigid_frames else "0",
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
        )
        frame_states.append(frames_mo)
        if BOUNDARY.clamp_base:
            frame_node.addObject(
                "RestShapeSpringsForceField",
                name="frame_base_spring",
                stiffness=BOUNDARY.clamp_stiffness,
                angularStiffness=BOUNDARY.clamp_stiffness,
                external_points=[0],
                mstate="@FramesMO",
                points=[0],
                template="Rigid3d",
            )

        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(GEOMETRY.sections)],
            tags="NoPicking",
        )
        rod_state_paths.append(rod_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            curv_abs_input=GEOMETRY.curv_abs(),
            curv_abs_output=GEOMETRY.curv_abs(),
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
            debug=0,
            radius=GEOMETRY.rod_radius,
            color=[0.0, 0.8, 0.25, 0.8],
        )
        if uses_frame_mapping(LOAD):
            target_wrench = frame_load_wrench_from_geometry(LOAD, GEOMETRY, rod)
            frame_load = add_sofa_frame_load(
                frame_node,
                index=GEOMETRY.sections,
                wrench=[0.0] * 6 if uses_ramp(LOAD) else target_wrench,
                name="tip_frame_load",
                arrow_size=LOAD.arrow_size,
            )
            frame_loads.append((frame_load, target_wrench))

    shell_q = solver.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=GEOMETRY.shell_q_rest_positions(),
        tags="NoPicking",
    )
    shell_q.addObject(
        "StrainAssemblyMapping",
        input=" ".join(rod_state_paths),
        output=shell_q_mo.getLinkPath(),
    )

    shell_q.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_force",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=GEOMETRY.is_closed,
        youngModulus=material_value(GEOMETRY, cylinder=MATERIAL.cylinder_young_modulus, plate=MATERIAL.plate_young_modulus),
        poissonRatio=MATERIAL.poisson_ratio,
        shellThickness=MATERIAL.thickness,
        shearCorrection=MATERIAL.shear_correction,
        drillingCorrection=MATERIAL.drilling_correction,
    )

    shell_q.addObject(
        "CosseratMass",
        template="Vec6d",
        name="cosserat_mass",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=GEOMETRY.is_closed,
        density=MASS.density,
        shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha,
        massScale=material_value(GEOMETRY, cylinder=MASS.cylinder_scale, plate=MASS.plate_scale),
        enableConsistentGravity=MASS.consistent_shell_gravity,
    )

    shell_point_wrench = None
    if uses_shell_wrench(LOAD):
        shell_point_wrench = shell_q.addObject(
            "ShellPointWrenchForceField",
            template="Vec6d",
            name="shell_point_wrench",
            nRods=GEOMETRY.n_rods,
            nSections=GEOMETRY.sections,
            length=GEOMETRY.length,
            radius=GEOMETRY.radius,
            geometryMode=GEOMETRY.mode,
            width=GEOMETRY.width,
            basePositions=GEOMETRY.base_positions,
            closed=GEOMETRY.is_closed,
            rods=list(range(GEOMETRY.n_rods)),
            section=GEOMETRY.sections - 1,
            xi=1.0,
            force=LOAD.force,
            moment=LOAD.moment,
            momentApplication=LOAD.moment_application,
            frame=LOAD.frame,
            mode=LOAD.mode,
            scale=0.0 if uses_ramp(LOAD) else LOAD.scale,
            wrenchIsTotal=LOAD.wrench_is_total,
            useFollowerTangent=LOAD.follower_tangent,
            cacheTangentOnForce=LOAD.follower_tangent,
        )

    if uses_ramp(LOAD):
        solver.addObject(
            LoadRampController(
                name="load_ramp_controller",
                frameLoads=frame_loads,
                shellPointWrench=shell_point_wrench,
                targetScale=LOAD.scale,
                steps=LOAD.ramp_steps,
                profile=LOAD.ramp_profile,
            )
        )

    root.addObject(BucklingDiagnostic(frame_states))

    shell = solver.addChild("shell_surface")
    shell.addObject("MeshTopology", name="shell_topology", quads=GEOMETRY.surface_quads())
    shell_mo = shell.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_points",
        position=GEOMETRY.surface_positions(),
        showObject=False,
        showObjectScale=0.1,
        tags="NoPicking",
    )
    shell.addObject(
        "ShellGaussPointMapping",
        template="Vec6d,Vec3d",
        input=shell_q_mo.getLinkPath(),
        output=shell_mo.getLinkPath(),
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        samplesPerStrip=GEOMETRY.samples_per_strip,
        samplesPerSection=GEOMETRY.samples_per_section,
        closed=GEOMETRY.is_closed,
        drawPoints=False,
    )
    shell_visual = shell.addChild("visual")
    shell_visual.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        quads="@../shell_topology.quads",
        color=[0.18, 0.55, 0.95, 0.55],
        material=(
            "Default Diffuse 1 0.18 0.55 0.95 0.55 "
            "Ambient 1 0.04 0.08 0.12 1 "
            "Specular 0 0.7 0.8 0.9 1 "
            "Emissive 0 0 0 0 1 Shininess 0 35"
        ),
    )
    shell_visual.addObject("IdentityMapping", input="@../shell_points", output="@Visual")

    # Keep the undeformed overlay outside the solver tree.  Its points are
    # visual-only and must not become massless mechanical DOFs.
    reference = root.addChild("reference_configuration")
    reference.addObject(
        "MeshTopology",
        name="reference_topology",
        quads=GEOMETRY.surface_quads(),
    )
    reference_points = reference.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="reference_points",
        position=GEOMETRY.surface_positions(),
        showObject=False,
        tags="NoPicking",
    )
    reference_visual = reference.addChild("visual")
    reference_visual.addObject(
        "OglModel",
        template="Vec3d",
        name="reference_visual",
        quads="@../reference_topology.quads",
        color=[0.75, 0.75, 0.75, 0.22],
    )
    reference_visual.addObject(
        "IdentityMapping",
        input=reference_points.getLinkPath(),
        output="@reference_visual",
    )

    return root
