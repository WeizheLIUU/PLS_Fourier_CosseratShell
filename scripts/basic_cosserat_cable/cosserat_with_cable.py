# -*- coding: utf-8 -*-
"""
Standalone uniform Cosserat rod with four keyboard-controlled cables.

Run:
  ~/sofa/build/bin/runSofa basic_cosserat_cable/cosserat_with_cable.py

Controls:
  1 / 2 : advance / retract base along X
  + / - : twist base around X
  3 / 4 : pull +Y / -Y cable pair
  5 / 6 : pull +Z / -Z cable pair
"""

import math
import os
import sys

import Sofa  # noqa: F401

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if THIS_DIR not in sys.path:
    sys.path.insert(0, THIS_DIR)

from cosserat.CosseratBase import CosseratBase
from useful.params import (
    BeamGeometryParameters,
    BeamPhysicsParameters,
    Parameters,
    SimulationParameters,
)


SIMULATION_DT = 0.01
GRAVITY = [0.0, -0.0, 0.0]
SOLVER_RAYLEIGH_STIFFNESS = 0.15
SOLVER_RAYLEIGH_MASS = 0.08
CONSTRAINT_TOLERANCE = 1e-6
CONSTRAINT_MAX_ITERATIONS = 200

ROD_LENGTH = 400.0
ROD_RADIUS = 8.0
ROD_SECTIONS = 20
ROD_FRAMES = 20
ROD_MASS = 0.02
ROD_YOUNG = 2000.0
ROD_POISSON = 0.38
ROD_COLLISION_RADIUS_FACTOR = 1.0
ROD_COLLISION_STRIDE = 1

BASE_SPEED = 0.25
BASE_ROT_SPEED = 0.01
BASE_MIN_X = -20.0
BASE_MAX_X = 380.0

CABLE_OFFSET_RADIUS_FACTOR = 1.0
CABLE_PULL_RADIUS_FACTOR = 1.5
CABLE_MAX_DISP = 150.0
CABLE_SPEED = 0.05
CABLE_MAX_DISP_VARIATION = 0.05
CABLE_BASELINE_PRETENSION = 0.0
CABLE_START_FRAME = 0

CABLE_LAYOUT = (
    {
        "name": "CablePlusY",
        "label": "+Y",
        "offset_y": ROD_RADIUS * CABLE_OFFSET_RADIUS_FACTOR,
        "offset_z": 0.0,
        "key": "3",
        "axis": 2,
        "sign": 1.0,
    },
    {
        "name": "CableMinusY",
        "label": "-Y",
        "offset_y": -ROD_RADIUS * CABLE_OFFSET_RADIUS_FACTOR,
        "offset_z": 0.0,
        "key": "4",
        "axis": 2,
        "sign": -1.0,
    },
    {
        "name": "CablePlusZ",
        "label": "+Z",
        "offset_y": 0.0,
        "offset_z": ROD_RADIUS * CABLE_OFFSET_RADIUS_FACTOR,
        "key": "5",
        "axis": 1,
        "sign": 1.0,
    },
    {
        "name": "CableMinusZ",
        "label": "-Z",
        "offset_y": 0.0,
        "offset_z": -ROD_RADIUS * CABLE_OFFSET_RADIUS_FACTOR,
        "key": "6",
        "axis": 1,
        "sign": -1.0,
    },
)


class BaseTwistKeyboardController(Sofa.Core.Controller):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.name = "BaseTwistKeyboardController"
        self.rigidBaseMO = kwargs["rigidBaseMO"]
        self.speed = float(kwargs.get("speed", BASE_SPEED))
        self.rot_speed = float(kwargs.get("rot_speed", BASE_ROT_SPEED))
        self.min_x = float(kwargs.get("min_x", BASE_MIN_X))
        self.max_x = float(kwargs.get("max_x", BASE_MAX_X))
        self._dir = 0
        self._rot = 0
        try:
            pose = list(self.rigidBaseMO.position.value[0])
        except Exception:
            pose = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]
        self._pos_x = float(pose[0])
        self._base_y = float(pose[1])
        self._base_z = float(pose[2])
        self._angle = 0.0

    def onKeypressedEvent(self, event):
        key = event["key"]
        if key == "1":
            self._dir = 1
        elif key == "2":
            self._dir = -1
        elif key in ("+", "="):
            self._rot = 1
        elif key in ("-", "_"):
            self._rot = -1

    def onKeyreleasedEvent(self, event):
        key = event["key"]
        if key in ("1", "2"):
            self._dir = 0
        elif key in ("+", "=", "-", "_"):
            self._rot = 0

    def onAnimateBeginEvent(self, event):
        if self._dir == 0 and self._rot == 0:
            return
        if self._dir != 0:
            self._pos_x += self._dir * self.speed
            self._pos_x = max(self.min_x, min(self.max_x, self._pos_x))
        if self._rot != 0:
            self._angle += self._rot * self.rot_speed
        half = 0.5 * self._angle
        pose = [
            self._pos_x,
            self._base_y,
            self._base_z,
            math.sin(half),
            0.0,
            0.0,
            math.cos(half),
        ]
        self.rigidBaseMO.position.value = [pose]
        self.rigidBaseMO.rest_position.value = [pose]
        self.rigidBaseMO.velocity.value = [[0.0] * 6]
        print(f"[Base] x={self._pos_x:.1f} rot={math.degrees(self._angle):.1f}deg")


class MultiCableDisplacementController(Sofa.Core.Controller):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.name = "MultiCableDisplacementController"
        self.step = float(kwargs.get("step", CABLE_SPEED))
        self.max_disp = float(kwargs.get("max_disp", CABLE_MAX_DISP))
        self.controls = []
        self.active_key = None
        self.values = {}
        for item in kwargs["cables"]:
            axis = int(item["axis"])
            self.values.setdefault(axis, 0.0)
            self.controls.append({
                "label": item["label"],
                "cable": item["cable"],
                "key": item["key"],
                "axis": axis,
                "sign": float(item["sign"]),
            })

    def onKeypressedEvent(self, event):
        key = event["key"]
        for control in self.controls:
            if key == control["key"]:
                self.active_key = control["key"]
                break

    def onKeyreleasedEvent(self, event):
        if event["key"] == self.active_key:
            self.active_key = None

    def onAnimateBeginEvent(self, event):
        active = next(
            (control for control in self.controls
             if control["key"] == self.active_key),
            None)
        if active is None:
            return

        axis = active["axis"]
        old_value = self.values[axis]
        value = old_value + active["sign"] * self.step
        self.values[axis] = max(-self.max_disp, min(self.max_disp, value))
        if abs(self.values[axis] - old_value) <= 1e-12:
            return

        for control in self.controls:
            actual = (
                CABLE_BASELINE_PRETENSION
                + control["sign"] * self.values[control["axis"]]
            )
            control["cable"].findData("value").value = [actual]
        print(
            f"[Cable active {active['label']}] "
            f"Y differential={self.values.get(2, 0.0):.3f}, "
            f"Z differential={self.values.get(1, 0.0):.3f}")


def build_rod(solver_node, *,
              length=ROD_LENGTH,
              radius=ROD_RADIUS,
              nb_section=ROD_SECTIONS,
              nb_frames=ROD_FRAMES,
              mass=ROD_MASS,
              young=ROD_YOUNG,
              poisson=ROD_POISSON,
              rayleigh_stiffness=SOLVER_RAYLEIGH_STIFFNESS,
              rayleigh_mass=SOLVER_RAYLEIGH_MASS,
              init_pos=None,
              init_rot=None,
              name="rod"):
    geo = BeamGeometryParameters(
        init_pos=init_pos or [0.0, 0.0, 0.0],
        init_rot=init_rot or [0.0, 0.0, 0.0, 1.0],
        beamLength=length,
        nbSection=nb_section,
        nbFrames=nb_frames,
        buildCollisionModel=0,
    )
    phy = BeamPhysicsParameters(
        beamMass=mass,
        youngModulus=young,
        poissonRatio=poisson,
        useInertia=False,
        beamRadius=radius,
        innerRadius=0.0,
        beamLength=length,
    )
    simu = SimulationParameters(
        rayleighStiffness=rayleigh_stiffness,
        rayleighMass=rayleigh_mass,
    )
    params = Parameters(
        beamGeoParams=geo,
        beamPhysicsParams=phy,
        simuParams=simu,
    )
    rod = solver_node.addChild(
        CosseratBase(parent=solver_node, params=params,
                     name=name, attachingToLink="0"))
    rod.addCollisionModel(
        stride=ROD_COLLISION_STRIDE,
        radius=radius * ROD_COLLISION_RADIUS_FACTOR,
        group="2")

    framesMO = rod.cosseratFrame.getObject("FramesMO")
    rigidBaseMO = rod.rigidBaseNode.getObject("RigidBaseMO")
    return rod, rigidBaseMO, framesMO, geo


def build_fixed_base(rod):
    rod.rigidBaseNode.addObject(
        "FixedProjectiveConstraint", template="Rigid3d", indices=[0])


def build_bending_cable(rod, framesMO, *,
                        name,
                        start_frame=CABLE_START_FRAME,
                        nb_frames=ROD_FRAMES,
                        rod_length=ROD_LENGTH,
                        offset_y=0.0,
                        offset_z=0.0,
                        max_disp=CABLE_MAX_DISP):
    first_frame = max(0, min(int(start_frame), int(nb_frames)))
    frame_indices = list(range(first_frame, int(nb_frames) + 1))
    step = float(rod_length) / float(nb_frames)

    try:
        base_pose = list(rod.rigidBaseNode.getObject("RigidBaseMO").position.value[0])
    except Exception:
        base_pose = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]

    xs = [i * step for i in frame_indices]
    points = [[base_pose[0] + x, base_pose[1] + offset_y, base_pose[2] + offset_z]
              for x in xs]

    cable = rod.cosseratFrame.addChild(name)
    cable.addObject("MechanicalObject",
                    name="cablePoints",
                    template="Vec3d",
                    position=points,
                    showObject=True,
                    showObjectScale=2)
    cable.addObject("RigidMapping",
                    input=framesMO.getLinkPath(),
                    rigidIndexPerPoint=frame_indices,
                    globalToLocalCoords=True,
                    mapForces=True)

    pull_ref = cable.addChild("PullPoint")
    pull_mo = pull_ref.addObject(
        "MechanicalObject",
        name="pullMO",
        template="Vec3d",
        position=[[0.0,
                   offset_y * CABLE_PULL_RADIUS_FACTOR,
                   offset_z * CABLE_PULL_RADIUS_FACTOR]],
        showObject=True,
        showObjectScale=3)
    pull_ref.addObject("RigidMapping",
                       input=rod.rigidBaseNode.getObject("RigidBaseMO").getLinkPath(),
                       index=0,
                       globalToLocalCoords=False)

    constraint = cable.addObject(
        "CableConstraint",
        name="cable",
        template="Vec3d",
        indices=list(range(len(frame_indices))),
        pullPoint=pull_mo.position.getLinkPath(),
        maxPositiveDisp=max_disp,
        maxNegativeDisp=max_disp,
        maxDispVariation=CABLE_MAX_DISP_VARIATION,
        minForce=0,
        value=[CABLE_BASELINE_PRETENSION])
    return constraint, frame_indices


def build_bending_cables(rod, framesMO):
    cables = []
    frame_indices_by_label = {}
    for spec in CABLE_LAYOUT:
        cable, frame_indices = build_bending_cable(
            rod,
            framesMO,
            name=spec["name"],
            offset_y=spec["offset_y"],
            offset_z=spec["offset_z"],
            max_disp=CABLE_MAX_DISP)
        cables.append({
            "label": spec["label"],
            "cable": cable,
            "key": spec["key"],
            "axis": spec["axis"],
            "sign": spec["sign"],
        })
        frame_indices_by_label[spec["label"]] = frame_indices
    return cables, frame_indices_by_label


def createScene(root):
    for plugin in (
        "SoftRobots",
        "Cosserat",
        "Sofa.Component.AnimationLoop",
        "Sofa.Component.Constraint.Lagrangian.Correction",
        "Sofa.Component.Constraint.Lagrangian.Solver",
        "Sofa.Component.Constraint.Projective",
        "Sofa.Component.LinearSolver.Direct",
        "Sofa.Component.Mapping.Linear",
        "Sofa.Component.Mapping.NonLinear",
        "Sofa.Component.Mass",
        "Sofa.Component.ODESolver.Backward",
        "Sofa.Component.Setting",
        "Sofa.Component.SolidMechanics.Spring",
        "Sofa.Component.StateContainer",
        "Sofa.Component.Topology.Container.Dynamic",
        "Sofa.Component.Collision.Geometry",
        "Sofa.Component.Visual",
        "Sofa.GL.Component.Rendering3D",
    ):
        root.addObject("RequiredPlugin", name=plugin)

    root.addObject("VisualStyle",
                   displayFlags="showBehaviorModels showMechanicalMappings")
    root.addObject("BackgroundSetting", color="0.3 0.3 0.3 1")
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("NNCGConstraintSolver")
    root.gravity = GRAVITY
    root.dt = SIMULATION_DT

    solver = root.addChild("SolverNode")
    solver.addObject("EulerImplicitSolver",
                     rayleighStiffness=SOLVER_RAYLEIGH_STIFFNESS,
                     rayleighMass=SOLVER_RAYLEIGH_MASS)
    solver.addObject("SparseLDLSolver",
                     template="CompressedRowSparseMatrixd")
    solver.addObject("GenericConstraintCorrection")

    rod, rigidBaseMO, framesMO, _ = build_rod(solver)
    build_fixed_base(rod)
    cable_controls, _ = build_bending_cables(rod, framesMO)

    root.addObject(BaseTwistKeyboardController(
        rigidBaseMO=rigidBaseMO,
        speed=BASE_SPEED,
        rot_speed=BASE_ROT_SPEED,
        min_x=BASE_MIN_X,
        max_x=BASE_MAX_X))
    root.addObject(MultiCableDisplacementController(
        cables=cable_controls,
        step=CABLE_SPEED,
        max_disp=CABLE_MAX_DISP))

    print("Uniform Cosserat rod + four cables")
    print(
        f"  Rod    : L={ROD_LENGTH}mm R={ROD_RADIUS}mm "
        f"sections={ROD_SECTIONS} frames={ROD_FRAMES}")
    print("  Base   : 1/2 translate, +/- twist")
    print("  Cables : 3/4 Y pair, 5/6 Z pair")
    return root
