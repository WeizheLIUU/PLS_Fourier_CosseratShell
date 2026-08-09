"""Small SOFA component builders used by shell scenes.

These functions do not hide the mechanical graph.  They create named SOFA
objects and return the created object when a caller needs its link path.  A scene
may still add a component directly when a benchmark needs a special boundary
condition, but the common plugin list, solver, forcefield, and mass setup belongs
here so that examples remain consistent.
"""


REQUIRED_PLUGINS = (
    "Sofa.Component.AnimationLoop",
    "Sofa.Component.Collision.Detection.Algorithm",
    "Sofa.Component.Collision.Detection.Intersection",
    "Sofa.Component.Collision.Geometry",
    "Sofa.Component.Collision.Response.Contact",
    "Sofa.Component.Constraint.Lagrangian.Correction",
    "Sofa.Component.Constraint.Lagrangian.Model",
    "Sofa.Component.Constraint.Lagrangian.Solver",
    "Sofa.Component.Constraint.Projective",
    "Sofa.Component.IO.Mesh",
    "Sofa.Component.Mapping.Linear",
    "Sofa.Component.Mapping.NonLinear",
    "Sofa.Component.LinearSolver.Direct",
    "Sofa.Component.Mass",
    "Sofa.Component.MechanicalLoad",
    "Sofa.Component.ODESolver.Backward",
    "Sofa.Component.SolidMechanics.Spring",
    "Sofa.Component.StateContainer",
    "Sofa.Component.Setting",
    "Sofa.Component.Topology.Container.Constant",
    "Sofa.Component.Topology.Container.Dynamic",
    "Sofa.Component.Visual",
    "Sofa.GL.Component.Rendering3D",
    "Sofa.GUI.Component",
    "Cosserat",
    "MultiThreading",
)


def add_required_plugins(root, plugins=REQUIRED_PLUGINS):
    """Add one ``RequiredPlugin`` object per plugin name to ``root``."""
    for plugin in plugins:
        root.addObject(
            "RequiredPlugin",
            name=f"plugin_{plugin.replace('.', '_')}",
            pluginName=plugin,
        )


def add_linear_solver(parent):
    """Add Eigen sparse LU with deterministic cached mapped-matrix assembly."""
    linear_system = parent.addObject(
        "CosseratMatrixLinearSystem",
        name="linear_system",
    )
    return parent.addObject(
        "EigenSparseLU",
        name="linear_solver",
        template="CompressedRowSparseMatrixd",
        linearSystem=linear_system.getLinkPath(),
    )


def add_solver(parent, *, dt, first_order, rayleigh_mass, rayleigh_stiffness,
               constraint_tolerance=1.0e-6, constraint_iterations=500):
    """Create FreeMotion, NNCG, Euler implicit, LU, and constraint correction.

    The returned child is the node that should receive mechanical states and
    forcefields.  ``first_order`` is passed to SOFA's EulerImplicitSolver; it is
    not a constitutive-model switch.
    """
    parent.addObject("FreeMotionAnimationLoop")
    parent.addObject(
        "NNCGConstraintSolver",
        tolerance=constraint_tolerance,
        maxIterations=constraint_iterations,
    )
    solver = parent.addChild("solver")
    solver.addObject(
        "EulerImplicitSolver",
        name="time_integrator",
        firstOrder=first_order,
        rayleighMass=rayleigh_mass,
        rayleighStiffness=rayleigh_stiffness,
    )
    add_linear_solver(solver)
    solver.addObject("GenericConstraintCorrection")
    parent.dt = dt
    return solver


def add_collision_pipeline(root, *, enabled, alarm_distance, contact_distance,
                           friction=0.0, stiffness=1000.0):
    """Create the root collision pipeline when ``enabled`` is true."""
    if not enabled:
        return
    root.addObject("CollisionPipeline", depth=6)
    root.addObject("ParallelBruteForceBroadPhase")
    root.addObject("ParallelBVHNarrowPhase")
    root.addObject(
        "NewProximityIntersection",
        alarmDistance=alarm_distance,
        contactDistance=contact_distance,
    )
    root.addObject(
        "RuleBasedContactManager",
        responseParams=f"mu={friction} stiffness={stiffness}",
        response="FrictionContactConstraint",
        rules="default",
    )


def add_visual_style(root, *, show_mappings=False):
    """Set a minimal visual style without changing mechanical behavior."""
    flags = "showVisualModels"
    if not show_mappings:
        flags += " hideMechanicalMappings"
    root.addObject("VisualStyle", displayFlags=flags)


def _parameter(source, name, default=None):
    if isinstance(source, dict):
        return source.get(name, default)
    return getattr(source, name, default)


def _geometry_kwargs(geometry):
    """Return the common C++ geometry fields from a geometry object or dict."""
    values = {
        "nRods": _parameter(geometry, "n_rods"),
        "nSections": _parameter(geometry, "sections", _parameter(geometry, "n_sections")),
        "length": _parameter(geometry, "length"),
        "radius": _parameter(geometry, "radius"),
        "geometryMode": _parameter(geometry, "mode"),
        "width": _parameter(geometry, "width"),
        "basePositions": _parameter(geometry, "base_positions", ()),
        "closed": _parameter(geometry, "is_closed", _parameter(geometry, "closed")),
    }
    rod_lengths = getattr(geometry, "rod_lengths", None)
    if callable(rod_lengths):
        values["rodLengths"] = rod_lengths()
    elif isinstance(geometry, dict) and geometry.get("rod_lengths"):
        values["rodLengths"] = geometry["rod_lengths"]
    return values


def _young_modulus(geometry, material):
    direct = _parameter(material, "young_modulus")
    if direct is not None:
        return direct
    if _parameter(geometry, "mode") == "plate":
        return _parameter(material, "plate_young_modulus")
    return _parameter(material, "cylinder_young_modulus")


def _mass_scale(geometry, mass):
    direct = _parameter(mass, "scale")
    if direct is not None:
        return direct
    if _parameter(geometry, "mode") == "plate":
        return _parameter(mass, "plate_scale")
    return _parameter(mass, "cylinder_scale")


def add_shell_material(parent, *, geometry, material, name="shell_force", **extra):
    """Attach ``ShellHookeLawForceField`` to a shell ``Vec6d`` state.

    ``geometry`` and ``material`` are normalized dictionaries in this low-level
    helper.  ``extra`` is intentionally forwarded for documented diagnostics such
    as benchmark-specific tangent options; it must not contain a second geometry
    or material attribute.
    """
    parameters = {
        **_geometry_kwargs(geometry),
        "youngModulus": _young_modulus(geometry, material),
        "poissonRatio": _parameter(material, "poisson_ratio"),
        "shellThickness": _parameter(material, "thickness"),
        "shearCorrection": _parameter(material, "shear_correction"),
        "drillingCorrection": _parameter(material, "drilling_correction"),
        **extra,
    }
    constitutive_model = _parameter(material, "constitutive_model", "six_parameter")
    if constitutive_model != "six_parameter":
        parameters["constitutiveModel"] = constitutive_model
    return parent.addObject("ShellHookeLawForceField", template="Vec6d", name=name, **parameters)


def add_shell_mass(parent, *, geometry, mass, name="cosserat_mass", **extra):
    """Attach ``CosseratMass`` to a shell ``Vec6d`` state.

    This is the continuum shell mass path.  It must not be combined with a
    ``UniformMass`` on mapped visual/collision points.  ``extra`` is forwarded to
    the component for explicit, scene-level options.
    """
    return parent.addObject(
        "CosseratMass",
        template="Vec6d",
        name=name,
        **_geometry_kwargs(geometry),
        density=_parameter(mass, "density"),
        shellThickness=_parameter(mass, "thickness"),
        drillingAlpha=_parameter(mass, "drilling_alpha"),
        massScale=_mass_scale(geometry, mass),
        enableConsistentGravity=_parameter(mass, "consistent_shell_gravity", True),
        **extra,
    )


def add_shell_gauss_mapping(parent, *, input_state, output_state, geometry,
                            name="shell_mapping", **extra):
    """Map the assembled shell strain state to sampled surface points."""
    return parent.addObject(
        "ShellGaussPointMapping",
        template="Vec6d,Vec3d",
        name=name,
        input=input_state.getLinkPath(),
        output=output_state.getLinkPath(),
        **_geometry_kwargs(geometry),
        samplesPerStrip=_parameter(geometry, "samples_per_strip", 1),
        samplesPerSection=_parameter(geometry, "samples_per_section", 1),
        **extra,
    )


def add_shell_frame_mapping(parent, *, frame_states, output_state, geometry,
                            name="frame_to_surface", **extra):
    """Map rod ``Rigid3d`` frames to visual or collision surface points."""
    return parent.addObject(
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        name=name,
        input=" ".join(
            state.getLinkPath() if hasattr(state, "getLinkPath") else str(state)
            for state in frame_states
        ),
        output=output_state.getLinkPath(),
        samplesPerStrip=_parameter(geometry, "samples_per_strip", 1),
        samplesPerSection=_parameter(geometry, "samples_per_section", 1),
        closed=_parameter(geometry, "is_closed", _parameter(geometry, "closed")),
        **extra,
    )
