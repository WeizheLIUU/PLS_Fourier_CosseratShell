"""TPU 95A rectangular Cosserat shell plate in SI units.

Geometry:
    X1: length direction, 0 <= X1 <= 0.15 m
    X2: width direction, 0 <= X2 <= 0.08 m
    X3: thickness direction, reference midsurface at X3 = 0

The complete left edge X1 = 0 is clamped.  Gravity is the only external
load in this scene, so the example is suitable for checking the measured
TPU plate geometry and the dynamic settling response.
"""

import sys
from pathlib import Path

import Sofa

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from shell_scene.builders import add_linear_solver, add_required_plugins
from shell_scene.geometry import ShellGeometry
from shell_scene.parameters import (
    BoundaryParameters,
    DynamicsParameters,
    GeometryParameters,
    MassParameters,
    MaterialParameters,
    VisualParameters,
)


# -----------------------------------------------------------------------------
# Physical model: SI units (m, kg, s, Pa)
# -----------------------------------------------------------------------------
N_RODS = 8
N_SECTIONS = 8

SAMPLES_PER_STRIP = 2
SAMPLES_PER_SECTION = 2

LENGTH = 0.150
WIDTH = 0.10
THICKNESS = 0.002

YOUNG_MODULUS = 26.0e6
POISSON_RATIO = 0.48
DENSITY = 1220.0

TIME_STEP = 0.01
GRAVITY = (0.0, 0.0, -9.8)
RAYLEIGH_MASS = 0.05
RAYLEIGH_STIFFNESS = 0.05

SHEAR_CORRECTION = 5 / 6.0
DRILLING_CORRECTION = 0.7
DRILLING_ALPHA = 1
CLAMP_STIFFNESS = 1.0e10

# Constant force applied to the tip of the first rod boundary:
# X1=LENGTH, X2=-WIDTH/2.  The force is mapped back to the shell strains.
FIRST_ROD_BOUNDARY_FORCE = (0.0, 0.0, -0.3)


def _plate_base_positions():
    """Return rod bases on X1=0, uniformly distributed over the width."""
    return tuple(
        coordinate
        for rod in range(N_RODS)
        for coordinate in (
            0.0,
            -0.5 * WIDTH + WIDTH * rod / (N_RODS - 1),
            0.0,
        )
    )


GEOMETRY = ShellGeometry(GeometryParameters(
    rods=N_RODS,
    sections=N_SECTIONS,
    transverse_refinement=1,
    radius=0.5 * WIDTH,
    rod_radius=0.001,
    mode="plate",
    closed=False,
    width=WIDTH,
    length=LENGTH,
    base_positions=_plate_base_positions(),
    samples_per_strip=SAMPLES_PER_STRIP,
    samples_per_section=SAMPLES_PER_SECTION,
))

DYNAMICS = DynamicsParameters(
    time_step=TIME_STEP,
    first_order_relaxation=False,
    rayleigh_mass=RAYLEIGH_MASS,
    rayleigh_stiffness=RAYLEIGH_STIFFNESS,
    gravity=GRAVITY,
)

MATERIAL = MaterialParameters(
    cylinder_young_modulus=YOUNG_MODULUS,
    plate_young_modulus=YOUNG_MODULUS,
    poisson_ratio=POISSON_RATIO,
    thickness=THICKNESS,
    shear_correction=SHEAR_CORRECTION,
    drilling_correction=DRILLING_CORRECTION,
    constitutive_model="six_parameter",
)

MASS = MassParameters(
    density=DENSITY,
    thickness=THICKNESS,
    drilling_alpha=DRILLING_ALPHA,
    cylinder_scale=1.0,
    plate_scale=1.0,
    consistent_shell_gravity=True,
)

BOUNDARY = BoundaryParameters(
    clamp_base=True,
    clamp_stiffness=CLAMP_STIFFNESS,
    mouse_button="Left",
    mouse_stiffness=300.0,
    mouse_arrow_size=0.01,
)

VISUAL = VisualParameters(
    show_rigid_frames=False,
    show_rod_centerlines=False,
    rigid_frame_scale=0.004,
    rod_line_width=0.001,
)


def createScene(root):
    add_required_plugins(root)
    root.addObject(
        "RequiredPlugin",
        name="mechanical_load",
        pluginName="Sofa.Component.MechanicalLoad",
    )
    root.gravity = DYNAMICS.gravity
    root.dt = DYNAMICS.time_step
    root.addObject("BackgroundSetting", color="0.12 0.12 0.14 1")
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver", tolerance=1.0e-6, maxIterations=500)
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels showBehaviorModels hideMechanicalMappings hideCollisionModels",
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

    rod_states = []
    frame_states = []
    base_states = []
    rods = solver.addChild("rods")

    for rod in range(GEOMETRY.n_rods):
        rod_node = rods.addChild(f"rod_{rod}")
        base_pose = GEOMETRY.rod_frame_positions(rod)[0]

        base_node = rod_node.addChild("base")
        base_mo = base_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="base_mo",
            position=[base_pose],
            showObject=False,
            tags="NoPicking",
        )
        base_states.append(base_mo.getLinkPath())
        base_node.addObject(
            "RestShapeSpringsForceField",
            template="Rigid3d",
            name="base_clamp",
            stiffness=BOUNDARY.clamp_stiffness,
            angularStiffness=BOUNDARY.clamp_stiffness,
            external_points=[0],
            mstate=base_mo.getLinkPath(),
            points=[0],
        )

        frame_node = rod_node.addChild("frames")
        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=GEOMETRY.rod_frame_positions(rod),
            showObject=VISUAL.show_rigid_frames,
            showIndices=False,
            showObjectScale=VISUAL.rigid_frame_scale,
        )
        frame_states.append(frames_mo.getLinkPath())
        frame_node.addObject(
            "RestShapeSpringsForceField",
            template="Rigid3d",
            name="frame_base_clamp",
            stiffness=BOUNDARY.clamp_stiffness,
            angularStiffness=BOUNDARY.clamp_stiffness,
            external_points=[0],
            mstate=frames_mo.getLinkPath(),
            points=[0],
        )
        if rod == 0:
            frame_node.addObject(
                "ConstantForceField",
                template="Rigid3d",
                name="first_rod_boundary_constant_force",
                indices=[N_SECTIONS],
                forces=[[
                    FIRST_ROD_BOUNDARY_FORCE[0],
                    FIRST_ROD_BOUNDARY_FORCE[1],
                    FIRST_ROD_BOUNDARY_FORCE[2],
                    0.0,
                    0.0,
                    0.0,
                ]],
                showArrowSize=0.004,
            )

        strain_node = frame_node.addChild("strain")
        rod_mo = strain_node.addObject(
            "MechanicalObject",
            template="Vec6d",
            name="cosserat_state",
            position=GEOMETRY.shell_q_rest_positions()[:N_SECTIONS],
            tags="NoPicking",
        )
        rod_states.append(rod_mo.getLinkPath())
        strain_node.addObject(
            "Frames2StrainCosseratMapping",
            name="frames_to_strain_mapping",
            input1=frames_mo.getLinkPath(),
            input2=base_mo.getLinkPath(),
            output=rod_mo.getLinkPath(),
            curv_abs_input=GEOMETRY.curv_abs(),
            curv_abs_output=GEOMETRY.curv_abs(),
            radius=GEOMETRY.rod_radius,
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
        name="assemble_rod_strains",
        input=" ".join(rod_states),
        output=shell_q_mo.getLinkPath(),
    )

    common_shell = dict(
        template="Vec6d",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        radius=GEOMETRY.radius,
        geometryMode="plate",
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=False,
    )
    shell_q.addObject(
        "ShellHookeLawForceField",
        name="tpu95a_shell_forcefield",
        youngModulus=MATERIAL.plate_young_modulus,
        poissonRatio=MATERIAL.poisson_ratio,
        shellThickness=MATERIAL.thickness,
        shearCorrection=MATERIAL.shear_correction,
        drillingCorrection=MATERIAL.drilling_correction,
        **common_shell,
    )
    shell_q.addObject(
        "CosseratMass",
        name="tpu95a_shell_mass",
        density=MASS.density,
        shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha,
        massScale=MASS.plate_scale,
        enableConsistentGravity=True,
        **common_shell,
    )

    surface = solver.addChild("shell_surface")
    surface.addObject(
        "MeshTopology",
        name="surface_topology",
        quads=GEOMETRY.surface_quads(),
    )
    surface_mo = surface.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="surface_points",
        position=GEOMETRY.surface_positions(),
        showObject=False,
        tags="NoPicking",
    )
    surface.addObject(
        "ShellFrameMapping",
        name="frame_to_surface",
        template="Rigid3d,Vec3d",
        input=" ".join(frame_states),
        output=surface_mo.getLinkPath(),
        samplesPerStrip=GEOMETRY.samples_per_strip,
        samplesPerSection=GEOMETRY.samples_per_section,
        closed=False,
    )
    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel",
        template="Vec3d",
        name="tpu95a_visual",
        quads="@../surface_topology.quads",
        color=[0.12, 0.48, 0.90, 0.82],
    )
    visual.addObject("IdentityMapping", input=surface_mo.getLinkPath(), output="@tpu95a_visual")

    print("TPU 95A Cosserat shell plate")
    print(f"SI units: L={LENGTH} m, W={WIDTH} m, t={THICKNESS} m")
    print(f"Material: E={YOUNG_MODULUS:.6g} Pa, nu={POISSON_RATIO}, rho={DENSITY} kg/m^3")
    print(f"Discretization: rods={N_RODS}, sections={N_SECTIONS}; X1=0 is fully clamped")
    print(f"First-rod boundary force: {FIRST_ROD_BOUNDARY_FORCE} N total")
    return root
