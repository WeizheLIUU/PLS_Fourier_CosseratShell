"""Shared Route-C Cosserat shell scene using the 0-order PCS rod model."""

import math

import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.geometry import ShellGeometry
from shell_scene.loads import LoadRampController, uses_ramp, uses_shell_wrench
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
    time_step=0.01, first_order_relaxation=False, rayleigh_mass=0.3,
    rayleigh_stiffness=0.3, gravity=(0.0, 0.0, 0.0),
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
LOAD = LoadParameters(force=(-100.0, 0.0, 0.0), moment=(0.0, 0.0, 0.0), target="shell", ramp_steps=50)
VISUAL = VisualParameters(
    show_rigid_frames=True, show_rod_centerlines=True, rigid_frame_scale=0.02, rod_line_width=0.01,
)
ASSEMBLY = AssemblyParameters(parallel_threads=8)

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
        constitutiveModel=MATERIAL.constitutive_model,
        parallelAssembly=ASSEMBLY.parallel,
        parallelAssemblyThreads=ASSEMBLY.parallel_threads,
        parallelAssemblyMinGaussPoints=ASSEMBLY.parallel_min_gauss_points,
        drawStrainEnergy=VISUAL.draw_forcefield_colors,
        drawColorQuantity=VISUAL.color_quantity,
        drawAutoRange=True,
        drawEnergyMin=VISUAL.color_range[0],
        drawEnergyMax=VISUAL.color_range[1],
        drawOverlayAlpha=VISUAL.color_alpha,
        drawSamplesPerSection=VISUAL.color_samples_per_section,
        drawSamplesPerStrip=VISUAL.color_samples_per_strip,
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
        parallelAssembly=ASSEMBLY.parallel,
        parallelAssemblyThreads=ASSEMBLY.parallel_threads,
        parallelAssemblyMinGaussPoints=ASSEMBLY.parallel_min_gauss_points,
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
                frameLoads=[],
                shellPointWrench=shell_point_wrench,
                targetScale=LOAD.scale,
                steps=LOAD.ramp_steps,
                profile=LOAD.ramp_profile,
            )
        )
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
        drawPointSize=0.1,
        color=[0.2, 0.6, 1.0, 0.8],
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

    return root
