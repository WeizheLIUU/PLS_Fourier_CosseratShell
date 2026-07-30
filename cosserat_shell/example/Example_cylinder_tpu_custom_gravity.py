"""Closed Cosserat cylindrical shell with a fixed base and SI gravity.

The shell is represented by closed PCS rods placed on the midsurface.  The
outer and inner radii define the physical thickness; the mechanics uses the
mid-surface radius and the same thickness in both the constitutive law and the
continuum shell mass.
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
# Physical data: SI units (m, kg, s, Pa)
# -----------------------------------------------------------------------------
LENGTH = 0.30
OUTER_RADIUS = 0.0135
INNER_RADIUS = 0.015
MID_RADIUS = 0.01425
THICKNESS = 0.003

YOUNG_MODULUS = 1.0e6
POISSON_RATIO = 0.45
DENSITY = 1100.0

N_RODS = 8
N_SECTIONS = 8
SAMPLES_PER_STRIP = 2
SAMPLES_PER_SECTION = 2

TIME_STEP = 0.01
GRAVITY = (0.0, 0.0, -9.81)
RAYLEIGH_MASS = 0.05
RAYLEIGH_STIFFNESS = 0.05

SHEAR_CORRECTION = 5.0 / 6.0
DRILLING_CORRECTION = 0.7
DRILLING_ALPHA = 1.0
CLAMP_STIFFNESS = 1.0e10

# One cable on the outer surface of rod_0.  At rod_0, +Y is the outward radial
# direction, so this path lies at the outer radius.
CABLE_OUTER_OFFSET = 0.5 * THICKNESS
CABLE_MAX_DISPLACEMENT = 0.05
CABLE_DISPLACEMENT_STEP = 0.0002


def _cylinder_base_positions():
    """Return the closed circular rod layout on the reference midsurface."""
    import math

    return tuple(
        coordinate
        for rod in range(N_RODS)
        for coordinate in (
            0.0,
            MID_RADIUS * math.cos(2.0 * math.pi * rod / N_RODS),
            MID_RADIUS * math.sin(2.0 * math.pi * rod / N_RODS),
        )
    )


GEOMETRY = ShellGeometry(GeometryParameters(
    rods=N_RODS,
    sections=N_SECTIONS,
    transverse_refinement=1,
    radius=MID_RADIUS,
    rod_radius=0.001,
    mode="cylinder",
    closed=True,
    width=2.0 * 3.141592653589793 * MID_RADIUS,
    length=LENGTH,
    base_positions=_cylinder_base_positions(),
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
    rigid_frame_scale=0.002,
    rod_line_width=0.001,
    color_quantity="strainNorm",
)


class CylinderCableController(Sofa.Core.Controller):
    """Pull and release the single outer cable on rod_0."""

    def __init__(self, cable):
        super().__init__()
        self.name = "CylinderCableController"
        self.cable = cable
        self.command = 0.0
        self.direction = 0.0

    def _set_cable(self):
        self.cable.findData("valueType").value = "displacement"
        self.cable.findData("value").value = [self.command]

    def onKeypressedEvent(self, event):
        key = event["key"].lower()
        if key in ("q", "close"):
            self.direction = 1.0
        elif key in ("a", "open"):
            self.direction = -1.0

    def onKeyreleasedEvent(self, event):
        if event["key"].lower() in ("q", "close", "a", "open"):
            self.direction = 0.0

    def onAnimateBeginEvent(self, _event):
        if self.direction == 0.0:
            return
        self.command = max(
            0.0,
            min(CABLE_MAX_DISPLACEMENT, self.command + self.direction * CABLE_DISPLACEMENT_STEP),
        )
        self._set_cable()


def add_cylinder_cable(frame_node, frames_mo, base_mo, rod_index, name, offset_y):
    """Attach a cable path to all rod frames with a radial offset."""
    frame_positions = GEOMETRY.rod_frame_positions(rod_index)
    frame_indices = list(range(GEOMETRY.sections + 1))
    cable_positions = [
        [pose[0], pose[1] + offset_y, pose[2]]
        for pose in frame_positions
    ]

    cable_node = frame_node.addChild(name)
    cable_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="cable_points",
        position=cable_positions,
        showObject=True,
        showObjectScale=0.0008,
        tags="NoPicking",
    )
    cable_node.addObject(
        "RigidMapping",
        input=frames_mo.getLinkPath(),
        rigidIndexPerPoint=frame_indices,
        globalToLocalCoords=True,
        mapForces=True,
    )

    pull_node = cable_node.addChild("pull_point")
    pull_mo = pull_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="pull_mo",
        position=[[
            frame_positions[0][0],
            frame_positions[0][1] + offset_y,
            frame_positions[0][2],
        ]],
        showObject=True,
        showObjectScale=0.001,
        tags="NoPicking",
    )
    pull_node.addObject(
        "RigidMapping",
        input=base_mo.getLinkPath(),
        index=0,
        globalToLocalCoords=True,
    )

    return cable_node.addObject(
        "CableConstraint",
        template="Vec3d",
        name="cable_constraint",
        indices=frame_indices,
        pullPoint=pull_mo.position.getLinkPath(),
        maxPositiveDisp=CABLE_MAX_DISPLACEMENT,
        maxNegativeDisp=CABLE_MAX_DISPLACEMENT,
        maxDispVariation=CABLE_DISPLACEMENT_STEP,
        minForce=0.0,
        valueType="displacement",
        value=[0.0],
    )


def createScene(root):
    add_required_plugins(root)
    root.addObject("RequiredPlugin", name="plugin_SoftRobots", pluginName="SoftRobots")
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

    frame_states = []
    rod_states = []
    outer_cable = None
    for rod in range(GEOMETRY.n_rods):
        rod_node = solver.addChild(f"rod_{rod}")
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
            outer_cable = add_cylinder_cable(
                frame_node,
                frames_mo,
                base_mo,
                rod,
                "outer_cable",
                CABLE_OUTER_OFFSET,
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

    component_geometry = dict(
        template="Vec6d",
        nRods=GEOMETRY.n_rods,
        nSections=GEOMETRY.sections,
        length=GEOMETRY.length,
        radius=GEOMETRY.radius,
        geometryMode=GEOMETRY.mode,
        width=GEOMETRY.width,
        basePositions=GEOMETRY.base_positions,
        closed=GEOMETRY.is_closed,
    )
    shell_q.addObject(
        "ShellHookeLawForceField",
        name="cylinder_shell_forcefield",
        youngModulus=MATERIAL.cylinder_young_modulus,
        poissonRatio=MATERIAL.poisson_ratio,
        shellThickness=MATERIAL.thickness,
        shearCorrection=MATERIAL.shear_correction,
        drillingCorrection=MATERIAL.drilling_correction,
        **component_geometry,
    )
    shell_q.addObject(
        "CosseratMass",
        name="cylinder_shell_mass",
        density=MASS.density,
        shellThickness=MASS.thickness,
        drillingAlpha=MASS.drilling_alpha,
        massScale=MASS.cylinder_scale,
        enableConsistentGravity=True,
        **component_geometry,
    )

    surface = solver.addChild("shell_surface")
    surface.addObject("MeshTopology", name="surface_topology", quads=GEOMETRY.surface_quads())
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
        closed=True,
        drawShell=False,
    )
    visual = surface.addChild("visual")
    visual.addObject(
        "OglModel",
        template="Vec3d",
        name="cylinder_visual",
        quads="@../surface_topology.quads",
        color=[0.12, 0.48, 0.90, 0.82],
    )
    visual.addObject("IdentityMapping", input=surface_mo.getLinkPath(), output="@cylinder_visual")

    if outer_cable is not None:
        root.addObject(CylinderCableController(outer_cable))

    print("Closed Cosserat cylinder shell")
    print(f"SI units: L={LENGTH} m, Ri={INNER_RADIUS} m, Ro={OUTER_RADIUS} m, t={THICKNESS} m")
    print(f"Midsurface radius: {MID_RADIUS} m")
    print(f"Material: E={YOUNG_MODULUS:.6g} Pa, nu={POISSON_RATIO}, rho={DENSITY} kg/m^3")
    print(f"Discretization: rods={N_RODS}, sections={N_SECTIONS}; all bases clamped")
    print(f"Gravity: {GRAVITY}")
    print("Rod 0 outer cable: hold Q to pull and A to release")
    return root
