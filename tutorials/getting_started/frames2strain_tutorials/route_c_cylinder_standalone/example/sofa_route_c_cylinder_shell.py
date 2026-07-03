"""SOFA Cosserat shell driven by Frames2Strain Cosserat rods."""

import math


N_RODS = 8
N_SECTIONS = 12
RADIUS = 0.05
SHELL_GEOMETRY = "cylinder"  # options: "cylinder", "plate", "custom"
SHELL_CLOSED = True          # options: True closed loop, False open strip chain; plate is forced open
SHELL_WIDTH = 2.0 * RADIUS   # used when SHELL_GEOMETRY = "plate"
CUSTOM_BASE_POSITIONS = []   # custom flat list: [x0,y0,z0, x1,y1,z1, ...], length = 3*N_RODS
LENGTH = 1
STABLE_INTERACTIVE = True  # options: True safer large interactive deformation, False faster/less damped
TIME_STEP = 0.01  # large interactive bends need smaller implicit steps
SAMPLES_PER_STRIP = 2
SAMPLES_PER_SECTION = 1
SHOW_RIGID_FRAMES = True
RIGID_FRAME_SCALE = 0.02
ROD_VISUAL_LINE_WIDTH = 4.0
CLAMP_BASE = True  # True cantilever plate; False removes the root frame constraints
LOAD_FORCE = [0.0, 0.0, -0.0]
LOAD_MOMENT = [0.0, 0.0, 0.0]
LOAD_FRAME = "base"
LOAD_MODE = "follower"
LOAD_SCALE = 1.0
GRAVITY_ENABLED = True  # options: False no-load/no-drift test, True apply distributed shell gravity
GRAVITY = [0.0, 0.0, -10]
MASS_DENSITY = 1.0
MASS_THICKNESS = 0.01
MASS_DRILLING_ALPHA = 0.2
MASS_SCALE = 80.0
PLATE_MASS_SCALE = 20.0
MASS_LUMPED = False
MASS_BLOCK_ASSEMBLY = True  # exact full zeta M(q) block assembly; set False for old dense fallback
MASS_LUMPING_MODE = "rowSumAbs"  # only used when MASS_LUMPED=True; exact zeta mass uses MASS_LUMPED=False
MASS_NUMERICAL_EPS = 0.0

SHELL_YOUNG_MODULUS = 2.0e5
PLATE_YOUNG_MODULUS = 2.0e7  # lower is faster/softer; raise if the plate folds too much
SHELL_POISSON_RATIO = 0.3
SHELL_THICKNESS = 0.01
SHELL_SHEAR_CORRECTION = 5.0 / 6.0
SHELL_DRILLING_CORRECTION = 1

SHELL_TIME_INTEGRATOR = "implicit"  # options: "implicit" stable default, "explicit" fastest but needs small dt
SHELL_STIFFNESS_MODEL = "nonlinear" # options: "updated_linear", "linear", "nonlinear"
SHELL_MASS_MODEL = "zeta"           # options: "zeta" full changing M(q), "diagonal" faster approximate q-space mass
SHELL_IMPLICIT_PRESET = "strict"    # options: "strict" stable solve, "fast" looser interactive implicit
SHELL_GEOMETRIC_STIFFNESS = True    # options: True exact tangent, False faster approximate tangent/residual unchanged
UPDATED_LINEARIZATION_REFRESH_STEPS = 1  # 0 freezes the first updated tangent; most stable for large interactive bends
UPDATED_LINEARIZATION_REFRESH_THRESHOLD = 0.0  # 0 disables threshold refresh; set 0.03/0.05 for more frequent tangent updates

MASS_MODEL = SHELL_MASS_MODEL.lower()
DIAGONAL_STRAIN_MASS = MASS_MODEL in ("diagonal", "diag", "fast")
DIAGONAL_ANGULAR_MASS = 1.0e-4
DIAGONAL_LINEAR_MASS = 1.0e-3
SHELL_MODEL = SHELL_STIFFNESS_MODEL.lower()
REFERENCE_LINEARIZED_SHELL = SHELL_MODEL in ("linear", "linearized", "first_order", "first-order")
UPDATED_LINEARIZED_SHELL = SHELL_MODEL in ("updated_linear", "updated-linear", "moving_linear", "taylor", "taylor1")
LINEARIZED_SHELL = REFERENCE_LINEARIZED_SHELL or UPDATED_LINEARIZED_SHELL
UPDATED_GRAVITY_LINEARIZATION = UPDATED_LINEARIZED_SHELL
CONVECTIVE_INERTIA = True
CONVECTIVE_ZDOT = True
CONVECTIVE_AD = True
TIME_INTEGRATOR = SHELL_TIME_INTEGRATOR.lower()
IMPLICIT_MODE = TIME_INTEGRATOR not in ("explicit", "forward", "euler_explicit")
IMPLICIT_PRESET = SHELL_IMPLICIT_PRESET.lower()
ACTIVE_GRAVITY = GRAVITY_ENABLED
LINEAR_SOLVER = "cg"
CG_ITERATIONS = 25
CG_TOLERANCE = 1.0e-6 if IMPLICIT_PRESET == "fast" else 1.0e-6
CG_THRESHOLD = 1.0e-9 if IMPLICIT_PRESET == "fast" else 1.0e-9
CG_WARM_START = False
CG_TEMPLATE = "CompressedRowSparseMatrixMat6x6d"  # options: "CompressedRowSparseMatrixMat6x6d" Vec6 block sparse, "CompressedRowSparseMatrixd" scalar sparse
IMPLICIT_FIRST_ORDER = False
IMPLICIT_RAYLEIGH_MASS = 0.02 if STABLE_INTERACTIVE else 0.0  # mild velocity damping; helps prevent interactive blow-up
IMPLICIT_RAYLEIGH_STIFFNESS = 0.0  # stiffness damping is very strong for the plate E value and can make it look slow
GRAVITY_TANGENT = IMPLICIT_PRESET != "fast"
CONSTANT_GRAVITY_FORCE = REFERENCE_LINEARIZED_SHELL  # updated_linear/nonlinear large rotations reproject gravity every step
LOAD_TANGENT = IMPLICIT_PRESET != "fast"
CACHE_TANGENT_ON_FORCE = IMPLICIT_MODE  # exact cache: avoid duplicate nonlinear tangent assembly in implicit solves
CACHE_GRAVITY_TANGENT_ON_FORCE = IMPLICIT_MODE and GRAVITY_TANGENT  # exact cache for gravity tangent reuse
PARALLEL_SHELL_ASSEMBLY = IMPLICIT_MODE and not REFERENCE_LINEARIZED_SHELL  # nonlinear or refreshed Taylor assembly
PARALLEL_MASS_ASSEMBLY = MASS_MODEL == "zeta"  # exact zeta mass/gravity assembly; formulas unchanged
PARALLEL_ASSEMBLY_THREADS = 8  # options: 0 auto capped at 8, or set 4/8/12/16 manually
PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS = 64  # avoid thread overhead on tiny shells


def _has_point_wrench():
    return LOAD_SCALE != 0.0 and any(abs(v) > 0.0 for v in LOAD_FORCE + LOAD_MOMENT)


def _curv_abs():
    return [LENGTH * i / N_SECTIONS for i in range(N_SECTIONS + 1)]


def _geometry_mode():
    mode = SHELL_GEOMETRY.lower()
    return "plate" if mode in ("plate", "flat", "plane") else mode


def _effective_shell_closed():
    return SHELL_CLOSED and _geometry_mode() != "plate"


def _shell_young_modulus():
    return PLATE_YOUNG_MODULUS if _geometry_mode() == "plate" else SHELL_YOUNG_MODULUS


def _mass_scale():
    return PLATE_MASS_SCALE if _geometry_mode() == "plate" else MASS_SCALE


def _strip_count():
    return N_RODS if _effective_shell_closed() else max(0, N_RODS - 1)


def _rod_base_position(rod_index):
    if len(CUSTOM_BASE_POSITIONS) >= 3 * N_RODS:
        i = 3 * rod_index
        return [
            CUSTOM_BASE_POSITIONS[i + 0],
            CUSTOM_BASE_POSITIONS[i + 1],
            CUSTOM_BASE_POSITIONS[i + 2],
        ]

    if _geometry_mode() == "plate":
        t = 0.5 if N_RODS <= 1 else rod_index / (N_RODS - 1)
        return [0.0, (t - 0.5) * SHELL_WIDTH, 0.0]

    phi = 2.0 * math.pi * rod_index / N_RODS
    return [0.0, RADIUS * math.cos(phi), RADIUS * math.sin(phi)]


def _rod_frame_positions(rod_index):
    x0, y, z = _rod_base_position(rod_index)
    return [[x0 + LENGTH * i / N_SECTIONS, y, z, 0.0, 0.0, 0.0, 1.0] for i in range(N_SECTIONS + 1)]


def _rod_visual_positions(rod_index):
    frames = _rod_frame_positions(rod_index)
    points = []
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    for axial_sample in range(axial_count):
        section = min(axial_sample // SAMPLES_PER_SECTION, N_SECTIONS - 1)
        alpha = 1.0 if axial_sample == axial_count - 1 else (axial_sample % SAMPLES_PER_SECTION) / SAMPLES_PER_SECTION
        p0 = frames[section]
        p1 = frames[section + 1]
        points.append([(1.0 - alpha) * p0[c] + alpha * p1[c] for c in range(3)])
    return points


def _rod_visual_edges():
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    return [[i, i + 1] for i in range(axial_count - 1)]


def _shell_positions():
    points = []
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    for strip in range(_strip_count()):
        left = _rod_frame_positions(strip)
        right = _rod_frame_positions((strip + 1) % N_RODS if _effective_shell_closed() else strip + 1)
        for axial_sample in range(axial_count):
            section = min(axial_sample // SAMPLES_PER_SECTION, N_SECTIONS - 1)
            alpha = 1.0 if axial_sample == axial_count - 1 else (axial_sample % SAMPLES_PER_SECTION) / SAMPLES_PER_SECTION
            for j in range(SAMPLES_PER_STRIP + 1):
                lam = j / SAMPLES_PER_STRIP
                p0a = left[section]
                p0b = left[section + 1]
                p1a = right[section]
                p1b = right[section + 1]
                p0 = [(1.0 - alpha) * p0a[c] + alpha * p0b[c] for c in range(3)]
                p1 = [(1.0 - alpha) * p1a[c] + alpha * p1b[c] for c in range(3)]
                points.append([
                    (1.0 - lam) * p0[0] + lam * p1[0],
                    (1.0 - lam) * p0[1] + lam * p1[1],
                    (1.0 - lam) * p0[2] + lam * p1[2],
                ])
    return points


def _shell_quads():
    quads = []
    cross_count = SAMPLES_PER_STRIP + 1
    axial_count = N_SECTIONS * SAMPLES_PER_SECTION + 1
    strip_block = axial_count * cross_count
    for strip in range(_strip_count()):
        base = strip * strip_block
        for axial in range(axial_count - 1):
            for j in range(SAMPLES_PER_STRIP):
                a = base + axial * cross_count + j
                b = a + 1
                c = base + (axial + 1) * cross_count + j + 1
                d = base + (axial + 1) * cross_count + j
                quads.append([a, b, c, d])
    return quads


def _add_required_plugins(root):
    for plugin in [
        "Sofa.Component.AnimationLoop",
        "Sofa.Component.Collision.Detection.Algorithm",
        "Sofa.Component.Collision.Detection.Intersection",
        "Sofa.Component.Collision.Response.Contact",
        "Sofa.Component.Constraint.Lagrangian.Correction",
        "Sofa.Component.Constraint.Lagrangian.Model",
        "Sofa.Component.Constraint.Lagrangian.Solver",
        "Sofa.Component.Constraint.Projective",
        "Sofa.Component.Mapping.Linear",
        "Sofa.Component.LinearSolver.Direct",
        "Sofa.Component.LinearSolver.Iterative",
        "Sofa.Component.LinearSystem",
        "Sofa.Component.Mass",
        "Sofa.Component.ODESolver.Backward",
        "Sofa.Component.ODESolver.Forward",
        "Sofa.Component.SolidMechanics.Spring",
        "Sofa.Component.StateContainer",
        "Sofa.Component.Setting",
        "Sofa.Component.Topology.Container.Constant",
        "Sofa.Component.Visual",
        "Sofa.GL.Component.Rendering3D",
        "Cosserat",
        "MultiThreading",
    ]:
        root.addObject("RequiredPlugin", name=f"plugin_{plugin.replace('.', '_')}", pluginName=plugin)


def _add_linear_solver(parent, use_sparse_template):
    if LINEAR_SOLVER in ("ldl", "sparse_ldl", "direct"):
        parent.addObject("SparseLDLSolver", name="linear_solver", template="CompressedRowSparseMatrixd")
        return

    linear_system = None
    if use_sparse_template and CG_TEMPLATE:
        linear_system = parent.addObject(
            "MatrixLinearSystem",
            name="linearSystem",
            template=CG_TEMPLATE,
        )
    kwargs = {
        "name": "linear_solver",
        "iterations": CG_ITERATIONS,
        "tolerance": CG_TOLERANCE,
        "threshold": CG_THRESHOLD,
        "warmStart": CG_WARM_START,
    }
    if linear_system is not None:
        kwargs["linearSystem"] = "@linearSystem"
    if use_sparse_template and CG_TEMPLATE:
        kwargs["template"] = CG_TEMPLATE
    parent.addObject("CGLinearSolver", **kwargs)


def _add_frames2strain_rod(parent, rod_index):
    frames = _rod_frame_positions(rod_index)
    curv_abs = _curv_abs()

    base = parent.addChild(f"rod_{rod_index}_base")
    base_mo = base.addObject(
        "MechanicalObject",
        template="Rigid3d",
        name="base_mo",
        position=frames[0],
        showObject=SHOW_RIGID_FRAMES,
        showObjectScale=RIGID_FRAME_SCALE,
    )
    if CLAMP_BASE:
        base.addObject(
            "RestShapeSpringsForceField",
            name="base_spring",
            stiffness=1.0e10,
            angularStiffness=1.0e10,
            external_points="0",
            mstate="@base_mo",
            points="0",
            template="Rigid3d",
        )

    frame_node = parent.addChild(f"rod_{rod_index}_frames")
    frames_mo = frame_node.addObject(
        "MechanicalObject",
        template="Rigid3d",
        name="FramesMO",
        position=frames,
        showObject=SHOW_RIGID_FRAMES,
        showObjectScale=RIGID_FRAME_SCALE,
    )
    if CLAMP_BASE:
        frame_node.addObject("FixedProjectiveConstraint", indices="0")

    strain_node = frame_node.addChild("strain")
    strain_mo = strain_node.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="cosserat_state",
        position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_SECTIONS)],
    )
    strain_node.addObject(
        "Frames2StrainCosseratMapping",
        curv_abs_input=curv_abs,
        curv_abs_output=curv_abs,
        input1=frames_mo.getLinkPath(),
        input2=base_mo.getLinkPath(),
        output=strain_mo.getLinkPath(),
        radius=0.005,
        color=[0.0, 0.8, 0.25, 0.8],
    )

    visual_node = frame_node.addChild("rod_visual")
    visual_node.addObject("MeshTopology", name="rod_topology", edges=_rod_visual_edges())
    visual_points = visual_node.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="rod_points",
        position=_rod_visual_positions(rod_index),
        showObject=False,
    )
    visual_node.addObject(
        "RodCenterlineMapping",
        template="Vec6d,Vec3d",
        input=strain_mo.getLinkPath(),
        output=visual_points.getLinkPath(),
        rodIndex=rod_index,
        nRods=N_RODS,
        length=LENGTH,
        radius=RADIUS,
        geometryMode=SHELL_GEOMETRY,
        width=SHELL_WIDTH,
        basePositions=CUSTOM_BASE_POSITIONS,
        samplesPerSection=SAMPLES_PER_SECTION,
        drawLine=False,
        color=[0.05, 0.85, 0.25, 1.0],
    )
    visual_model = visual_node.addChild("visual")
    visual_model.addObject(
        "OglModel",
        template="Vec3d",
        name="Visual",
        edges="@../rod_topology.edges",
        color=[0.05, 0.85, 0.25, 1.0],
        lineWidth=ROD_VISUAL_LINE_WIDTH,
    )
    visual_model.addObject("IdentityMapping", input="@../rod_points", output="@Visual")

    return frames_mo, strain_mo


def createScene(root):
    _add_required_plugins(root)
    root.gravity = GRAVITY if ACTIVE_GRAVITY else [0.0, 0.0, 0.0]
    root.dt = TIME_STEP
    # root.addObject("DefaultAnimationLoop")
    # --- Global settings ---
    root.addObject('BackgroundSetting', color='0.3 0.3 0.3 0')
    # root.addObject('Camera',fixedLookAt=1)

    root.addObject('FreeMotionAnimationLoop')
    root.addObject('NNCGConstraintSolver', tolerance=1e-6, maxIterations=500)

    # --- Collision pipeline ---
    root.addObject('CollisionPipeline', depth=6)
    root.addObject('ParallelBruteForceBroadPhase')
    root.addObject('ParallelBVHNarrowPhase')
    root.addObject('NewProximityIntersection', alarmDistance=3, contactDistance=2)
    root.addObject('RuleBasedContactManager',
                    responseParams='mu=0.0 stiffness=1000',
                    response='FrictionContactConstraint', rules='default')


    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels showBehaviorModels hideMechanicalMappings hideCollisionModels",
    )

    solver = root.addChild("solver")
    if TIME_INTEGRATOR in ("explicit", "forward", "euler_explicit"):
        solver.addObject("EulerExplicitSolver", name="time_integrator")
        _add_linear_solver(solver, use_sparse_template=False)
        solver.addObject('GenericConstraintCorrection')

    else:
        solver.addObject(
            "EulerImplicitSolver",
            firstOrder=IMPLICIT_FIRST_ORDER,
            rayleighMass=IMPLICIT_RAYLEIGH_MASS,
            rayleighStiffness=IMPLICIT_RAYLEIGH_STIFFNESS,
        )
        _add_linear_solver(solver, use_sparse_template=True)
        solver.addObject('GenericConstraintCorrection')

    rods = [_add_frames2strain_rod(solver, i) for i in range(N_RODS)]
    rod_strains = [strain for _, strain in rods]

    shell_q = solver.addChild("shell_q")
    shell_q_mo = shell_q.addObject(
        "MechanicalObject",
        template="Vec6d",
        name="q",
        position=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0] for _ in range(N_RODS * N_SECTIONS)],
    )
    shell_q.addObject(
        "StrainAssemblyMapping",
        template="Vec6d",
        input=" ".join(strain.getLinkPath() for strain in rod_strains),
        output=shell_q_mo.getLinkPath(),
    )
    shell_q.addObject(
        "ShellHookeLawForceField",
        template="Vec6d",
        name="shell_force",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=RADIUS,
        geometryMode=SHELL_GEOMETRY,
        width=SHELL_WIDTH,
        basePositions=CUSTOM_BASE_POSITIONS,
        closed=_effective_shell_closed(),
        youngModulus=_shell_young_modulus(),
        poissonRatio=SHELL_POISSON_RATIO,
        shellThickness=SHELL_THICKNESS,
        shearCorrection=SHELL_SHEAR_CORRECTION,
        drillingCorrection=SHELL_DRILLING_CORRECTION,
        useGeometricStiffness=SHELL_GEOMETRIC_STIFFNESS,
        cacheTangentOnForce=CACHE_TANGENT_ON_FORCE,
        parallelAssembly=PARALLEL_SHELL_ASSEMBLY,
        parallelAssemblyThreads=PARALLEL_ASSEMBLY_THREADS,
        parallelAssemblyMinGaussPoints=PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS,
        useLinearizedStiffness=REFERENCE_LINEARIZED_SHELL,
        useUpdatedLinearization=UPDATED_LINEARIZED_SHELL,
        updatedLinearizationRefreshSteps=UPDATED_LINEARIZATION_REFRESH_STEPS,
        updatedLinearizationRefreshThreshold=UPDATED_LINEARIZATION_REFRESH_THRESHOLD,
    )
    shell_q.addObject(
        "CosseratMass",
        template="Vec6d",
        name="cosserat_mass",
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=RADIUS,
        geometryMode=SHELL_GEOMETRY,
        width=SHELL_WIDTH,
        basePositions=CUSTOM_BASE_POSITIONS,
        closed=_effective_shell_closed(),
        density=MASS_DENSITY,
        shellThickness=MASS_THICKNESS,
        drillingAlpha=MASS_DRILLING_ALPHA,
        massScale=_mass_scale(),
        lumped=MASS_LUMPED,
        useBlockMassAssembly=MASS_BLOCK_ASSEMBLY,
        lumpingMode=MASS_LUMPING_MODE,
        massFloor=MASS_NUMERICAL_EPS,
        useDiagonalStrainMass=DIAGONAL_STRAIN_MASS,
        diagonalAngularMass=DIAGONAL_ANGULAR_MASS,
        diagonalLinearMass=DIAGONAL_LINEAR_MASS,
        enableGravity=ACTIVE_GRAVITY,
        useContextGravity=False,
        gravity=GRAVITY,
        useGravityTangent=GRAVITY_TANGENT,
        cacheGravityTangentOnForce=CACHE_GRAVITY_TANGENT_ON_FORCE,
        useConstantGravityForce=CONSTANT_GRAVITY_FORCE,
        useUpdatedGravityLinearization=UPDATED_GRAVITY_LINEARIZATION,
        updatedGravityLinearizationRefreshSteps=UPDATED_LINEARIZATION_REFRESH_STEPS,
        updatedGravityLinearizationRefreshThreshold=UPDATED_LINEARIZATION_REFRESH_THRESHOLD,
        enableConvectiveInertia=CONVECTIVE_INERTIA and not DIAGONAL_STRAIN_MASS,
        includeZDot=CONVECTIVE_ZDOT,
        includeAd=CONVECTIVE_AD,
        parallelAssembly=PARALLEL_MASS_ASSEMBLY,
        parallelAssemblyThreads=PARALLEL_ASSEMBLY_THREADS,
        parallelAssemblyMinGaussPoints=PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS,
    )
    if _has_point_wrench():
        shell_q.addObject(
            "ShellPointWrenchForceField",
            template="Vec6d",
            name="shell_point_wrench",
            nRods=N_RODS,
            nSections=N_SECTIONS,
            length=LENGTH,
            radius=RADIUS,
            geometryMode=SHELL_GEOMETRY,
            width=SHELL_WIDTH,
            basePositions=CUSTOM_BASE_POSITIONS,
            closed=_effective_shell_closed(),
            rods=list(range(N_RODS)),
            section=N_SECTIONS - 1,
            xi=1.0,
            force=LOAD_FORCE,
            moment=LOAD_MOMENT,
            frame=LOAD_FRAME,
            mode=LOAD_MODE,
            scale=LOAD_SCALE,
            wrenchIsTotal=True,
            useFollowerTangent=LOAD_TANGENT,
            cacheTangentOnForce=CACHE_TANGENT_ON_FORCE and LOAD_TANGENT,
        )

    shell = solver.addChild("shell_surface")
    shell.addObject("MeshTopology", name="shell_topology", quads=_shell_quads())
    shell_mo = shell.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="shell_points",
        position=_shell_positions(),
        showObject=False,
        showObjectScale=0.1,
    )
    shell.addObject(
        "ShellGaussPointMapping",
        template="Vec6d,Vec3d",
        input=shell_q_mo.getLinkPath(),
        output=shell_mo.getLinkPath(),
        nRods=N_RODS,
        nSections=N_SECTIONS,
        length=LENGTH,
        radius=RADIUS,
        geometryMode=SHELL_GEOMETRY,
        width=SHELL_WIDTH,
        basePositions=CUSTOM_BASE_POSITIONS,
        samplesPerStrip=SAMPLES_PER_STRIP,
        samplesPerSection=SAMPLES_PER_SECTION,
        closed=_effective_shell_closed(),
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
