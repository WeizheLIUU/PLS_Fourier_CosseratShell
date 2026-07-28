"""Gravity-only Cosserat shell scene using frame-to-strain coupling."""

import sys
from pathlib import Path as _ShellRootPath
sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))
import Sofa

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.mechanics import material_value
from shell_scene.parameters import (
    BoundaryParameters,
    DynamicsParameters,
    MassParameters,
    MaterialParameters,
    VisualParameters,
)
from shell_scene.wing import WingGeometryParameters, WingShellGeometry


GEOMETRY = WingShellGeometry(WingGeometryParameters(
    rods=8,
    sections=8,
    transverse_refinement=1,
    radius=0.1,
    rod_radius=0.002,
    mode="custom",
    closed=False,
    width=0.2,
    length=0.4,
    layout_enabled=True,
    layout_preset="fan",
    root_y=-0.10,
    span=0.28,
    root_chord=0.2,
    tip_chord=0.42 * 0.2,
    leading_edge_sweep=0.045,
    dihedral=0.012,
    taper_exponent=0.85,
    span_distribution_exponent=1.15,
    samples_per_strip=2,
    samples_per_section=2,
))
DYNAMICS = DynamicsParameters(
    time_step=0.01,
    first_order_relaxation=False,
    rayleigh_mass=0.05,
    rayleigh_stiffness=0.05,
    gravity=(0.0, 0.0, -98),
)
MASS = MassParameters(density=1.0, thickness=0.01, drilling_alpha=1.0, cylinder_scale=80.0, plate_scale=1.0,
                      consistent_shell_gravity=True)  # options: True = shell Gauss gravity; False = disabled
MATERIAL = MaterialParameters(
    cylinder_young_modulus=2.0e6,
    plate_young_modulus=2.0e6,
    poisson_ratio=0.3,
    thickness=0.01,
    shear_correction=5.0 / 6.0,
    drilling_correction=0.7,
    constitutive_model="six_parameter",  # options: "six_parameter", "legacy"
)
BOUNDARY = BoundaryParameters(
    clamp_base=True,
    clamp_stiffness=1.0e10,
    mouse_button="Left",
    mouse_stiffness=300.0,
    mouse_arrow_size=0.01,
)
BASE = {
    "states_are_independent": True,
    "clamp_stiffness": 1.0e10,
    "assemble_forces": False,
    "assemble_tangent": False,
    "assemble_mass": False,
}
VISUAL = VisualParameters(
    show_rigid_frames=True,
    show_rod_centerlines=True,
    rigid_frame_scale=0.01,
    rod_line_width=0.01,
)
def createScene(root):
    add_required_plugins(root)
    root.gravity = DYNAMICS.gravity
    root.dt = DYNAMICS.time_step
    root.addObject("BackgroundSetting", color="1 1 1 0")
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
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels hideMechanicalMappings hideCollisionModels")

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
    base_state_paths = []

    mass_scale = material_value(GEOMETRY, cylinder=MASS.cylinder_scale, plate=MASS.plate_scale)

    for rod in range(GEOMETRY.n_rods):
        rod_node = solver.addChild(f"rod_{rod}_strain")

        base_node = rod_node.addChild("base")
        base_rest_pose = GEOMETRY.rod_frame_positions(rod)[0]
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[base_rest_pose],
            showObject=False,
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
            tags="NoPicking",
        )
        base_state_paths.append(base_mo.getLinkPath())
        if BOUNDARY.clamp_base:
            base_node.addObject(
                "RestShapeSpringsForceField",
                name="base_spring",
                stiffness=BASE["clamp_stiffness"],
                angularStiffness=BASE["clamp_stiffness"],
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
                stiffness=BASE["clamp_stiffness"],
                angularStiffness=BASE["clamp_stiffness"],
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
            curv_abs_input=GEOMETRY.curv_abs(rod),
            curv_abs_output=GEOMETRY.curv_abs(rod),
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
    shell_q.addObject("StrainAssemblyMapping", input=" ".join(rod_state_paths), output=shell_q_mo.getLinkPath())

    shell_q.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_force",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        rodLengths=GEOMETRY.rod_lengths(),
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
        useBaseFrameStatesInAssembly=BASE["states_are_independent"],
        baseFrameStatesAreIndependent=BASE["states_are_independent"],
        assembleBaseFrameForces=BASE["assemble_forces"],
        assembleBaseFrameTangent=BASE["assemble_tangent"],
        baseFrameStates=" ".join(base_state_paths),
    )
    shell_q.addObject(
        "CosseratMass",
        template="Vec6d",
        name="cosserat_mass",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        rodLengths=GEOMETRY.rod_lengths(),
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=GEOMETRY.is_closed,
        density=MASS.density,
        shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha,
        massScale=mass_scale,
        enableConsistentGravity=MASS.consistent_shell_gravity,
        useBaseFrameStatesInAssembly=BASE["states_are_independent"],
        baseFrameStatesAreIndependent=BASE["states_are_independent"],
        assembleBaseFrameMass=BASE["assemble_mass"],
        baseFrameStates=" ".join(base_state_paths),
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
        baseFrameStates=" ".join(base_state_paths),
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        rodLengths=GEOMETRY.rod_lengths(),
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
    return root
