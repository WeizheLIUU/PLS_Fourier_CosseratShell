"""Native Compatible--Fourier shell graph, using SOFA components throughout.

No ctypes library or Python optimizer is used by this module. The optional
controller writes SoftRobots cable commands only; all states are integrated by
EulerImplicitSolver and the SOFA constraint loop.
"""

from dataclasses import dataclass, field
from math import cos, pi, sin

from shell_scene.solvers import add_shell_solver


@dataclass
class Shell:
    node: object
    q: object
    elastic: object
    base_node: object
    base: object
    frames_node: object
    frames: object
    quadrature: object
    cables: list
    fast_projection: bool = True
    visual: bool = True
    cable_frame_sources: dict = field(default_factory=dict)


def add_required_plugins(root, *, blas_threads=1):
    import SofaRuntime
    from shell_scene.runtime import configure_blas_threads

    SofaRuntime.importPlugin("CosseratShell")
    SofaRuntime.importPlugin("SoftRobots")
    configure_blas_threads(blas_threads)
    root.addObject(
        "RequiredPlugin",
        pluginName=[
            "CosseratShell",
            "SoftRobots",
            "Sofa.Component.AnimationLoop",
            "Sofa.Component.StateContainer",
            "Sofa.Component.ODESolver.Backward",
            "Sofa.Component.LinearSolver.Direct",
            "Sofa.Component.Constraint.Lagrangian.Solver",
            "Sofa.Component.Constraint.Lagrangian.Correction",
            "Sofa.Component.Constraint.Lagrangian.Model",
            "Sofa.Component.Constraint.Projective",
            "Sofa.Component.Mapping.NonLinear",
            "Sofa.Component.Mapping.Linear",
            "Sofa.Component.Mass",
            "Sofa.Component.Visual",
            "Sofa.GL.Component.Rendering3D",
            "Sofa.Component.Topology.Container.Constant",
            "Sofa.Component.Topology.Container.Dynamic",
            "Sofa.Component.MechanicalLoad",
        ],
    )


def add_scene_environment(root):
    root.addObject("FreeMotionAnimationLoop")
    constraints = root.addObject(
        "NNCGConstraintSolver", tolerance=1e-9, maxIterations=1000
    )
    root.addObject(
        "CosseratConstraintReset", constraintSolver=constraints.getLinkPath()
    )
    root.addObject("DefaultVisualManagerLoop")
    root.addObject(
        "OglSceneFrame",
        name="world_axes",
        style="Arrows",
        alignment="BottomRight",
        viewportSize=120,
    )
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels showBehaviorModels hideMechanicalMappings",
    )
    root.addObject(
        "InteractiveCamera", position=[0.45, -0.40, 0.35], lookAt=[0.10, 0.04, 0]
    )


def setup(
    root,
    dt=0.02,
    gravity=(0, 0, 0),
    rayleigh_stiffness=0.002,
    rayleigh_mass=0.0,
    linear_solver="CosseratBlockCholeskySolver",
    linear_solver_options=None,
    blas_threads=1,
):
    add_required_plugins(root, blas_threads=blas_threads)
    root.dt = dt
    root.gravity = list(gravity)
    add_scene_environment(root)
    node = root.addChild("solver")
    node.addObject(
        "EulerImplicitSolver",
        name="integrator",
        firstOrder=False,
        rayleighMass=rayleigh_mass,
        rayleighStiffness=rayleigh_stiffness,
    )
    add_shell_solver(node, linear_solver, **(linear_solver_options or {}))
    node.addObject("GenericConstraintCorrection")
    return node


def add_frames(
    shell_node,
    base_node,
    q,
    base,
    elastic,
    name,
    points=None,
    *,
    quadrature=False,
    base_offset=(0, 0, 0),
    show=False,
    pickable=False,
    geometric_stiffness=None,
):
    node = shell_node.addChild(name)
    base_node.addChild(node)
    frames = node.addObject(
        "MechanicalObject",
        name="frames",
        template="Rigid3d",
        tags="" if pickable else "NoPicking",
        showObject=show,
        showObjectScale=0.009,
    )
    mapping = node.addObject(
        "CompatibleShellMapping",
        name="mapping",
        input1=q.getLinkPath(),
        input2=base.getLinkPath(),
        output=frames.getLinkPath(),
        shell=elastic.getLinkPath(),
        points=points or [],
        quadraturePoints=quadrature,
        baseOffset=list(base_offset),
        geometricStiffness=(
            not quadrature if geometric_stiffness is None else geometric_stiffness
        ),
        applyRestPosition=True,
    )
    return node, frames, mapping


def add_surface(frames_node, frames, rows, columns):
    """Simple native display: rigid material frames map directly to OglModel.

    The surface has no MechanicalObject, mass, collision or force mapping.
    Mechanical interaction remains attached to material frames/cable guides.
    """
    surface = frames_node.addChild("surface")
    triangles = []
    for j in range(rows - 1):
        for i in range(columns - 1):
            a = j * columns + i
            triangles.extend(
                [[a, a + 1, a + columns], [a + 1, a + columns + 1, a + columns]]
            )
    visual = surface.addChild("visual")
    view = visual.addObject(
        "OglModel",
        name="sheet",
        position=[[0.0, 0.0, 0.0]] * (rows * columns),
        triangles=triangles,
        color=[0.18, 0.55, 0.95, 1],
    )
    visual.addObject(
        "RigidMapping",
        input=frames.getLinkPath(),
        output=view.getLinkPath(),
        rigidIndexPerPoint=list(range(rows * columns)),
        globalToLocalCoords=False,
        applyRestPosition=True,
        mapForces=False,
        mapConstraints=False,
        mapMasses=False,
        mapMatrices=False,
    )


@dataclass
class ShellConfiguration:
    """Physical geometry, material and resolution; independent of file locations."""

    geometry: str = "plate"
    nx: int = 4
    axial_degree: int = 1
    modes: int = 3
    panels: int = 4
    gauss: int = 4
    sub: int = 2
    length: float = 0.2
    width: float = 0.08
    radius: float = 0.05
    thickness: float = 0.002
    young_modulus: float = 1000000.0
    poisson_ratio: float = 0.3
    shear_correction: float = 5.0 / 6.0
    drilling_correction: float = 0.7
    density: int = 1000
    tip_width: float = 0.18
    center_shortening: float = 0.45
    notch_sigma: float = 0.034
    clamp_cut: float = 0.001
    free_base: bool = False
    mapped_mass: bool = True
    inertia_model: str = "native_lumped"
    fluid: bool = False
    visual: bool = True
    fast_projection: bool = True
    assembly_threads: int = 1
    time_step_tangent: str = "exact"
    transverse_basis: str = "fourier"
    transverse_degree: int = 4
    transverse_cells: int = 4
    transverse_gauss: int = 0
    periodic: bool = False
    reference_primary_strain: tuple[float, ...] = (0, 0, 0, 1, 0, 0)
    reference_root_strain: tuple[float, ...] = (0, 0, 0, 0, 1, 0)
    reference_strain_modes: list[list[float]] | None = None
    body_mass: float = 0.3
    body_axes: tuple[float, ...] = (0.16, 0.055, 0.035)
    base_pose: tuple[float, ...] = (0, 0, 0, 0, 0, 0, 1)
    base_offset: tuple[float, ...] = (0, 0, 0)


def add_shell_states(solver, p):
    """Independent strain coordinates and a fixed or massive free base."""
    if p.transverse_basis not in ("fourier", "quadratic", "legendre", "cubic_bspline"):
        raise ValueError("Unknown transverse_basis")
    if p.transverse_basis != "fourier" and p.geometry != "plate":
        raise ValueError("Open polynomial bases currently support plates only")
    if p.transverse_basis == "legendre" and (not 1 <= p.transverse_degree <= 16):
        raise ValueError("Legendre degree must be between 1 and 16")
    if p.transverse_basis == "cubic_bspline" and (
        p.transverse_cells < 1 or p.panels % p.transverse_cells
    ):
        raise ValueError(
            "Cubic spline integration panels must align with knot intervals"
        )
    if p.axial_degree != 1:
        raise ValueError("The public shell uses axial_degree=1 (PLS)")
    transverse_coefficients = {
        "fourier": 2 * p.modes + 1,
        "quadratic": 3,
        "legendre": p.transverse_degree + 1,
        "cubic_bspline": p.transverse_cells + 3,
    }[p.transverse_basis]
    base_node = solver.addChild("base")
    base = base_node.addObject(
        "MechanicalObject",
        name="dofs",
        template="Rigid3d",
        position=[list(p.base_pose)],
        tags="" if p.free_base else "NoPicking",
        showObject=True,
        showObjectScale=0.02,
    )
    if p.free_base:
        (a, b, c) = p.body_axes
        inertia = [(b * b + c * c) / 5, (a * a + c * c) / 5, (a * a + b * b) / 5]
        base_node.addObject(
            "UniformMass",
            name="body_mass",
            template="Rigid3d",
            vertexMass=" ".join(
                map(
                    str,
                    [
                        p.body_mass,
                        4 * pi * a * b * c / 3,
                        *[
                            inertia[i] if i == j else 0
                            for i in range(3)
                            for j in range(3)
                        ],
                    ],
                )
            ),
        )
    else:
        base_node.addObject("FixedProjectiveConstraint", indices=[0])
    node = solver.addChild("shell")
    q = node.addObject(
        "MechanicalObject",
        name="q",
        template="Vec6d",
        tags="NoPicking",
        position=[[0.0] * 6] * ((p.axial_degree * p.nx + 1) * transverse_coefficients),
    )
    return Shell(
        node,
        q,
        None,
        base_node,
        base,
        None,
        None,
        None,
        [],
        p.fast_projection,
        p.visual,
    )


def add_shell_elasticity(shell, p):
    """Full six-parameter C6 force field on the primary strain state."""
    node = shell.node
    elastic = node.addObject(
        "CompatibleShellForceField",
        name="elastic",
        initializeState=True,
        geometry=p.geometry,
        periodic=p.periodic,
        referencePrimaryStrain=list(p.reference_primary_strain),
        referenceRootStrain=list(p.reference_root_strain),
        referenceStrainModes=(
            p.reference_strain_modes if p.reference_strain_modes is not None else []
        ),
        transverseBasis=p.transverse_basis,
        transverseDegree=p.transverse_degree,
        transverseCells=p.transverse_cells,
        transverseGauss=p.transverse_gauss,
        nx=p.nx,
        axialDegree=p.axial_degree,
        modes=p.modes,
        panels=p.panels,
        gauss=p.gauss,
        sub=p.sub,
        assemblyThreads=p.assembly_threads,
        length=p.length,
        width=p.width,
        radius=p.radius,
        thickness=p.thickness,
        tipWidth=p.tip_width,
        centerShortening=p.center_shortening,
        notchSigma=p.notch_sigma,
        clampCut=p.clamp_cut,
        youngModulus=p.young_modulus,
        poissonRatio=p.poisson_ratio,
        shearCorrection=p.shear_correction,
        drillingCorrection=p.drilling_correction,
        timeStepTangent=p.time_step_tangent,
    )
    shell.elastic = elastic
    return elastic


def add_shell_observation(shell, p):
    """Dependent Rigid3 material frames, surface and native SOFA mappings."""
    (node, q, base_node, base, elastic) = (
        shell.node,
        shell.q,
        shell.base_node,
        shell.base,
        shell.elastic,
    )
    physical_width = (
        p.radius * (2 * pi if p.geometry == "closed_cylinder" else pi)
        if "cylinder" in p.geometry
        else 2 * pi * p.radius if p.geometry == "spherical_patch" else p.width
    )
    (rows, columns) = (9, 2 * p.nx + 1)
    points = [
        [p.length * (i / (columns - 1)), physical_width * (j / (rows - 1))]
        for j in range(rows)
        for i in range(columns)
    ]
    (fn, frames, _) = add_frames(
        node,
        base_node,
        q,
        base,
        elastic,
        "material_frames",
        points,
        base_offset=p.base_offset,
        show=p.visual,
        pickable=True,
        # Match the chosen elastic step approximation for native mouse loads:
        # material mode keeps J.T f and J.T K_mouse J, without the indefinite
        # force-contracted mapping Hessian. Exact/static mode retains it.
        # Cable-frame prestress mappings are configured separately.
        geometric_stiffness=p.time_step_tangent == "exact",
    )
    if p.visual:
        add_surface(fn, frames, rows, columns)
    (shell.frames_node, shell.frames) = (fn, frames)
    return fn


def add_shell_inertia(shell, p):
    """Native DiagonalMass at physical quadrature frames, mapped by SOFA."""
    if p.inertia_model != "native_lumped" or not p.mapped_mass:
        raise ValueError("Use native_lumped inertia with mapped_mass=True")
    node, q, base_node, base, elastic = (
        shell.node,
        shell.q,
        shell.base_node,
        shell.base,
        shell.elastic,
    )
    quadrature, frames, mapping = add_frames(
        node,
        base_node,
        q,
        base,
        elastic,
        "quadrature",
        quadrature=True,
        base_offset=p.base_offset,
    )
    if p.fast_projection:
        quadrature.addObject(
            "CompatibleShellMatrixProjection",
            name="matrix_projection",
            mapping=mapping.getLinkPath(),
        )
    properties = quadrature.addObject(
        "CompatibleShellMassProperties",
        name="mass_properties",
        mapping=mapping.getLinkPath(),
        density=p.density,
    )
    count = p.nx * p.gauss * p.panels * (p.transverse_gauss or p.gauss)
    topology = quadrature.addObject(
        "PointSetTopologyContainer",
        name="mass_topology",
        nbPoints=count,
    )
    quadrature.addObject(
        "DiagonalMass",
        name="mass",
        template="Rigid3d,Rigid3d",
        mstate=frames.getLinkPath(),
        vertexMass=properties.getLinkPath() + ".vertexMass",
        topology=topology.getLinkPath(),
        geometryState=frames.getLinkPath(),
    )
    if p.fluid:
        quadrature.addObject(
            "CompatibleShellFluidForceField",
            name="water",
            mapping=mapping.getLinkPath(),
        )
    shell.quadrature = quadrature
    return quadrature


def add_shell(solver, **parameters):
    """Compatibility composition; public scenes expose its four component stages."""
    p = ShellConfiguration(**parameters)
    shell = add_shell_states(solver, p)
    add_shell_elasticity(shell, p)
    add_shell_observation(shell, p)
    add_shell_inertia(shell, p)
    return shell


def add_cable(
    shell, *, name, y, length=0.2, guides=9, offset=0.008, base_offset=(0, 0, 0)
):
    points = [[length * (i / (guides - 1)), y] for i in range(guides)]
    node, frames, mapping = add_frames(
        shell.node,
        shell.base_node,
        shell.q,
        shell.base,
        shell.elastic,
        name + "_frames",
        points,
        base_offset=base_offset,
    )
    # Visual guide plates can use the cable's existing material frames. They
    # must not reconstruct the same curve and its Jacobian a second time.
    key = (tuple(map(tuple, points)), tuple(base_offset))
    shell.cable_frame_sources.setdefault(key, (node, frames))
    if shell.fast_projection:
        node.addObject(
            "CompatibleShellMatrixProjection",
            name="frame_matrix_projection",
            mapping=mapping.getLinkPath(),
        )
    route = node.addChild("route")
    offsets = [offset] * guides if isinstance(offset, (float, int)) else offset
    dofs = route.addObject(
        "MechanicalObject",
        name="guides",
        template="Vec3d",
        tags="NoPicking",
        position=[[0, 0, z] for z in offsets],
    )
    rigid_mapping = route.addObject(
        "RigidMapping",
        input=frames.getLinkPath(),
        output=dofs.getLinkPath(),
        rigidIndexPerPoint=list(range(guides)),
        globalToLocalCoords=False,
        applyRestPosition=True,
        geometricStiffness="Exact",
    )
    if shell.fast_projection:
        route.addObject(
            "CompatibleShellMatrixProjection",
            name="route_matrix_projection",
            mapping=mapping.getLinkPath(),
            childMapping=rigid_mapping.getLinkPath(),
        )
    cable = route.addObject(
        "CableConstraint",
        name="cable",
        template="Vec3d",
        indices=list(range(guides)),
        hasPullPoint=False,
        valueType="displacement",
        value=[0],
        minForce=0.0,
        maxPositiveDisp=0.03,
        maxNegativeDisp=0.03,
    )
    route.addObject(
        "CableConstraintForceTransfer",
        name="force_transfer",
        cable=cable.getLinkPath(),
        frameMapping=mapping.getLinkPath(),
        guideMapping=rigid_mapping.getLinkPath(),
    )
    route.addObject(
        "CableConstraintTangentForceField",
        name="route_tangent",
        indices=list(range(guides)),
        tension="@cable.force",
    )
    if shell.visual:
        view = route.addChild("visual")
        model = view.addObject(
            "OglModel",
            name="cable_line",
            position=[[0.0, 0.0, 0.0]] * guides,
            edges=[[i, i + 1] for i in range(guides - 1)],
            lineWidth=3.0,
            color=(
                [0.95, 0.4, 0.06, 1.0]
                if len(shell.cables) % 2 == 0
                else [0.62, 0.18, 0.71, 1.0]
            ),
        )
        view.addObject(
            "IdentityMapping", input=dofs.getLinkPath(), output=model.getLinkPath()
        )
    # Both endpoints are mapped to the robot. There is no fixed world pullPoint.
    shell.cables.append(cable)
    return cable


def cable_commands(root, cables, amplitude=0.001, frequency=0.5, startup=1.0):
    import Sofa.Core

    class Commands(Sofa.Core.Controller):
        def __init__(self):
            super().__init__(name="cable_commands")

        def onAnimateBeginEvent(self, event):
            t = float(root.time.value) + float(root.dt.value)
            phase = min(t / startup, 1) if startup > 0 else 1
            envelope = phase * phase * (3 - 2 * phase)
            travel = amplitude * envelope * sin(2 * pi * frequency * t)
            for i, cable in enumerate(cables):
                cable.value.value = [travel if i % 2 == 0 else -travel]

        def onResetEvent(self, event):
            for cable in cables:
                cable.value.value = [0.0]

    root.addObject(Commands())
