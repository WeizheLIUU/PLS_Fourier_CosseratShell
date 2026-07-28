# Python Scene API and SOFA Assembly

This document is the code-level guide for the Python scenes in
cosserat_shell. It explains which Python module owns each responsibility, how the
SOFA mechanical states are connected, and how to write a new scene without
duplicating shell kinematics. The mathematical derivation is in
COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md.

The examples below are SOFA Python 3 scenes. They must be loaded with the
compiled Cosserat plugin; they are not standalone NumPy approximations.

## 1. Directory responsibilities

~~~text
cosserat_shell/
├── shell_scene/
│   ├── parameters.py   dataclasses for geometry, material, mass, loads, solver
│   ├── geometry.py     rod frames, PCS layout, surface topology
│   ├── builders.py     plugins, solvers, forcefield, mass, visual builders
│   ├── mechanics.py    shell/frame mass and gravity bookkeeping
│   ├── loads.py        native frame wrenches and load ramps
│   ├── collision.py    shell collision mesh and floor builders
│   ├── sphere.py       rigid-sphere reference mesh helpers
│   └── wing.py         custom wing layout and base motion helpers
├── example/            directly runnable interactive scenes
├── benchmark/          SOFA benchmarks, runners, plots, saved outputs
├── getting_started/    small scenes exposing one mechanism at a time
└── doc/                theory, API, testing, and benchmark documentation
~~~

A scene may specialize a boundary condition for a benchmark, but its mechanical
chain should remain the same: Rigid3d frames, analytical frame-to-strain
mapping, strain assembly, shell force/mass, and mapped output.

## 2. Importing the shared package

A scene under example or benchmark uses the following path bootstrap:

~~~python
import sys
from pathlib import Path as _ShellRootPath

sys.path.insert(0, str(_ShellRootPath(__file__).resolve().parents[1]))

import Sofa
from shell_scene.geometry import ShellGeometry
from shell_scene.parameters import GeometryParameters
~~~

parents[1] is the cosserat_shell directory. This makes imports independent of the
directory from which runSofa was launched. Do not import from the old
tutorials/Cosserat_shell path.

## 3. Parameter groups

The dataclasses in shell_scene.parameters keep scene inputs explicit and
separate. They are converted to SOFA component attributes during createScene.

### Geometry

~~~python
GEOMETRY = GeometryParameters(
    rods=5,
    sections=8,
    transverse_refinement=1,
    radius=0.05,
    rod_radius=0.005,
    mode="plate",
    closed=False,
    width=0.20,
    length=0.30,
    base_positions=(),
    samples_per_strip=2,
    samples_per_section=2,
)
~~~

Meaning of the resolution parameters:

* sections is the mechanical PCS resolution along each rod;
* samples_per_section only densifies mapped surface output;
* samples_per_strip only densifies mapped surface output;
* rods controls the number of axial Cosserat rods;
* closed adds the seam strip between the last and first rod;
* base_positions defines a custom transverse layout and contains
  3 * n_rods values.

Visual sampling does not add mechanical degrees of freedom. To resolve a physical
curvature or membrane mode, increase sections or rods.

### Material and mass

~~~python
MATERIAL = MaterialParameters(
    cylinder_young_modulus=2.0e5,
    plate_young_modulus=2.0e5,
    poisson_ratio=0.30,
    thickness=0.01,
    shear_correction=5.0 / 6.0,
    drilling_correction=0.70,
    constitutive_model="six_parameter",
)

MASS = MassParameters(
    density=1.0,
    thickness=0.01,
    drilling_alpha=1.0,
    cylinder_scale=80.0,
    plate_scale=1.0,
    consistent_shell_gravity=True,
    consistent_frame_gravity=False,
)
~~~

shear_correction changes transverse shear stiffness and
drilling_correction changes the normal-curvature/drilling-like stiffness. Both
are constitutive parameters and change the physical model.

The normal dynamic path is CosseratMass with
consistent_shell_gravity=True. It uses the shell Gauss-point inertia
representation for mass, gravity, and convective inertia. The optional
consistent_frame_gravity path adds ShellFrameGravityForceField to Rigid3d
frames. Do not enable both gravity paths in one scene.

### Dynamics, boundary, and loads

~~~python
DYNAMICS = DynamicsParameters(
    time_step=0.01,
    first_order_relaxation=False,
    rayleigh_mass=0.05,
    rayleigh_stiffness=0.05,
    gravity=(0.0, 0.0, -9.81),
)

BOUNDARY = BoundaryParameters(
    clamp_base=True,
    clamp_stiffness=1.0e10,
    mouse_button="Left",
    mouse_stiffness=300.0,
    mouse_arrow_size=0.01,
)

LOAD = LoadParameters(
    force=(0.0, 0.0, -1.0),
    moment=(0.0, 0.5, 0.0),
    target="frame",
    frame="base",
    ramp_steps=50,
)
~~~

A Rigid3d wrench is ordered as [Fx, Fy, Fz, Mx, My, Mz]. Native frame loads
are preferred for interactive forces and benchmark loads.

## 4. Mechanical state ownership

| State | SOFA template | Role | Independent shell mechanics |
|---|---|---|---|
| FramesMO | Rigid3d | rod frame positions and rotations | no, mapped input |
| q_rod | Vec6d | PCS strain of one rod | no, mapped input |
| shell_q | Vec6d | assembled shell strain state | yes |
| shell_points | Vec3d | visual/collision surface output | no |

base_mo is an independent Rigid3d anchor passed as input2 to
Frames2StrainCosseratMapping. It is not a duplicate of FramesMO[0]. A clamped
base constrains the corresponding base/frame states consistently. A free base
must be a real mechanical state; do not leave an unrelated massless duplicate.

## 5. Canonical mapping graph

~~~text
rod_i/frames/FramesMO (Rigid3d)
          + rod_i/base/base_mo (Rigid3d)
                         |
                         v
             Frames2StrainCosseratMapping
                         |
                         v
rod_i/frames/strain/q_rod (Vec6d, PCS)
                         |
                         v
                 StrainAssemblyMapping
                         |
                         v
shell_q/q (Vec6d, shell state)
             |                       |
             v                       v
 ShellHookeLawForceField       CosseratMass
             |                       |
             +-----------+-----------+
                         v
                  SOFA implicit solver
~~~

Surface output uses one of two mappings:

~~~text
FramesMO -----------------------> ShellFrameMapping -> shell_points
shell_q + optional base states --> ShellGaussPointMapping -> shell_points
~~~

ShellFrameMapping reconstructs surface points directly from frame states. It is
useful for collision and frame-driven output. ShellGaussPointMapping reconstructs
the surface from the shell state and follows the shell strain/Gauss kinematics.
Neither output mapping receives an independent mass or forcefield.

## 6. Building a rod

~~~python
rod_node = solver.addChild("rod_0")

base_node = rod_node.addChild("base")
base_mo = base_node.addObject(
    "MechanicalObject", template="Rigid3d", name="base_mo",
    position=[GEOMETRY.rod_frame_positions(0)[0]], tags="NoPicking",
)

frame_node = rod_node.addChild("frames")
frames_mo = frame_node.addObject(
    "MechanicalObject", template="Rigid3d", name="FramesMO",
    position=GEOMETRY.rod_frame_positions(0),
)

strain_node = frame_node.addChild("strain")
rod_q = strain_node.addObject(
    "MechanicalObject", template="Vec6d", name="q_rod",
    position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
              for _ in range(GEOMETRY.sections)],
)
strain_node.addObject(
    "Frames2StrainCosseratMapping",
    input1=frames_mo.getLinkPath(),
    input2=base_mo.getLinkPath(),
    output=rod_q.getLinkPath(),
    curv_abs_input=GEOMETRY.curv_abs(),
    curv_abs_output=GEOMETRY.curv_abs(),
    radius=GEOMETRY.rod_radius,
)
~~~

For PCS section k, the analytical mapping computes

$$
q_k = \frac{1}{L_k}
\log\left(g_k^{-1}g_{k+1}\right)^\vee.
$$

The mapping also implements applyJT. Therefore a force placed on a frame can be
transferred back to the strain state and then to shell_q without a custom
finite-difference load map.

After all rods are created, assemble their strain states:

~~~python
shell_q = solver.addChild("shell_q")
shell_mo = shell_q.addObject(
    "MechanicalObject", template="Vec6d", name="q",
    position=GEOMETRY.shell_q_rest_positions(), tags="NoPicking",
)
shell_q.addObject(
    "StrainAssemblyMapping",
    input=" ".join(rod_q_paths),
    output=shell_mo.getLinkPath(),
)
~~~

The input order is part of the state layout. Keep it rod-major and
section-major everywhere.

## 7. Adding shell force and mass

Attach both components to shell_q, never to the visual or collision node:

~~~python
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
    basePositions=list(GEOMETRY.base_positions),
    closed=GEOMETRY.is_closed,
    youngModulus=YOUNG_MODULUS,
    poissonRatio=POISSON_RATIO,
    shellThickness=THICKNESS,
    shearCorrection=5.0 / 6.0,
    drillingCorrection=0.70,
)

shell_q.addObject(
    "CosseratMass",
    template="Vec6d",
    name="shell_mass",
    nRods=GEOMETRY.n_rods,
    nSections=GEOMETRY.sections,
    length=GEOMETRY.length,
    radius=GEOMETRY.radius,
    geometryMode=GEOMETRY.mode,
    width=GEOMETRY.width,
    basePositions=list(GEOMETRY.base_positions),
    closed=GEOMETRY.is_closed,
    density=DENSITY,
    shellThickness=THICKNESS,
    drillingAlpha=1.0,
    massScale=MASS_SCALE,
    enableConsistentGravity=True,
)
~~~

ShellHookeLawForceField evaluates shell strain, reference strain, elastic
residual, and the configured tangent. CosseratMass evaluates the
configuration-dependent shell inertia and dynamic terms. UniformMass on
shell_points is incorrect because shell_points are mapped output points.

## 8. Surface visual and collision mapping

~~~python
surface = solver.addChild("shell_surface")
surface.addObject("MeshTopology", name="topology",
                  quads=GEOMETRY.surface_quads())
points = surface.addObject(
    "MechanicalObject", template="Vec3d", name="points",
    position=GEOMETRY.surface_positions(), tags="NoPicking",
)
surface.addObject(
    "ShellFrameMapping",
    template="Rigid3d,Vec3d",
    input=" ".join(frame_paths),
    output=points.getLinkPath(),
    samplesPerStrip=GEOMETRY.samples_per_strip,
    samplesPerSection=GEOMETRY.samples_per_section,
    closed=GEOMETRY.is_closed,
)
visual = surface.addChild("visual")
visual.addObject("OglModel", name="surface_visual",
                 quads="@../topology.quads")
visual.addObject("IdentityMapping", input="@../points",
                 output="@surface_visual")
~~~

The collision helper uses one axial cell per PCS section and one transverse cell
per adjacent rod strip. Each cell has four frame-patch corner points and two
triangles. ShellFrameMapping maps those points from the Rigid3d frames. The
collision model is therefore not an independent elastic shell.

~~~python
add_shell_collision(
    shell_node,
    geometry=GEOMETRY,
    frame_paths=frame_paths,
    group=2,
    triangle=True,
    line=False,
    point=False,
    self_collision=True,
)
~~~

The helper can checkerboard the diagonals of neighboring cells. This changes
collision tessellation only; it does not change shell energy or mass. A floor
created with add_static_triangle_floor has its own static mechanical state,
topology, collision model, and visual model.

The contact-force transfer is a transpose-Jacobian operation. If a mapped
collision point is $x_c(q)=\mathcal P_c(q)$, then

$$
\delta x_c=J_c(q)\,\delta q,
\qquad
Q_c=J_c(q)^T f_c.
$$

The implementation factors this as

$$
J_c=J_{c\leftarrow f}J_{f\leftarrow q},
\qquad
w_f=J_{c\leftarrow f}^T f_c,
\qquad
Q_c=J_{f\leftarrow q}^T w_f.
$$

`ShellFrameMapping::applyJT` performs the first transfer from collision-point
forces to the adjacent Rigid3d frame wrenches. The frame-to-strain mapping
performs the second transpose transfer to the reduced shell coordinates. A
point force at local lever arm $\rho$ contributes the frame wrench

$$
w_f=\begin{bmatrix}f_f\\\rho\times f_f+m_f\end{bmatrix}.
$$

This is why the collision surface must be mapped to the same frame state that
drives the shell. A visual mesh alone can be rendered but cannot receive a
physical reaction. Gravity uses the same work-conjugate projection at the
shell Gauss points; with quadrature weight $w_\gamma$ and surface mass density
$\rho h$,

$$
Q_{\mathrm{gra}}
=\sum_\gamma J_{x_\gamma q}^T
\left(w_\gamma\rho h\,g\right).
$$

Consequently, gravity is distributed by shell mass and the current kinematic
Jacobian, rather than by assigning duplicate uniform masses to displayed
frames or collision vertices.

## 9. Native frame load

~~~python
from shell_scene.loads import add_sofa_frame_load

add_sofa_frame_load(
    frame_node,
    index=GEOMETRY.sections,
    wrench=[0.0, 0.0, -1.0, 0.0, 0.5, 0.0],
    name="tip_wrench",
    arrow_size=0.02,
)
~~~

SOFA evaluates this ConstantForceField on the Rigid3d frame state. The mapping
transpose transfers the wrench to rod strain and shell states. This is the
recommended path for external loads.

ShellPointWrenchForceField remains only for historical comparison. Do not add it
when the same physical load is already applied through ConstantForceField.

## 10. Solver and contact assembly

~~~python
root.gravity = DYNAMICS.gravity
root.dt = DYNAMICS.time_step
root.addObject("FreeMotionAnimationLoop")
root.addObject("NNCGConstraintSolver", tolerance=1.0e-6, maxIterations=500)

solver = root.addChild("solver")
solver.addObject(
    "EulerImplicitSolver",
    firstOrder=DYNAMICS.first_order_relaxation,
    rayleighMass=DYNAMICS.rayleigh_mass,
    rayleighStiffness=DYNAMICS.rayleigh_stiffness,
)
solver.addObject("EigenSparseLU", template="CompressedRowSparseMatrixd")
solver.addObject("GenericConstraintCorrection")
~~~

For contact, add these root components and at least one collision model per
participating object:

~~~python
root.addObject("CollisionPipeline", depth=6)
root.addObject("ParallelBruteForceBroadPhase")
root.addObject("ParallelBVHNarrowPhase")
root.addObject("NewProximityIntersection",
              alarmDistance=0.01, contactDistance=0.005)
root.addObject(
    "RuleBasedContactManager",
    responseParams="mu=0.5 stiffness=1000",
    response="FrictionContactConstraint",
    rules="default",
)
~~~

A visible collision mesh without a collision model produces no contact. Check
collision groups and mapping links before changing shell stiffness.

## 11. New-scene checklist

1. Define geometry, material, mass, dynamics, and boundary parameter groups.
2. Add RequiredPlugin objects, gravity, dt, animation loop, and solver.
3. Create one base and one FramesMO state for every rod.
4. Add one Frames2StrainCosseratMapping per rod.
5. Assemble all rod strain states into one shell Vec6d state.
6. Attach one ShellHookeLawForceField and one CosseratMass to that state.
7. Map visual output with ShellFrameMapping or ShellGaussPointMapping.
8. Add frame loads or collision models only after the mechanical chain loads.
9. Run Python syntax validation and SOFA batch mode before interactive use.
10. Record scene, plugin revision, parameters, and output files with every result.
