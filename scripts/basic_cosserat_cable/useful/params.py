from dataclasses import dataclass, field
from typing import List


@dataclass
class BeamGeometryParameters:
    beamLength: float = 1.0
    nbSection: int = 5
    nbFrames: int = 30
    buildCollisionModel: int = 0
    init_pos: List[float] = field(default_factory=lambda: [0.0, 0.0, 0.0])
    init_rot: List[float] = field(default_factory=lambda: [0.0, 0.0, 0.0, 1.0])
    show_frames_object: bool = True
    show_frames_indices: bool = False
    showRigidBaseObject: int = 1


@dataclass
class BeamPhysicsParameters:
    youngModulus: float = 1.205e8
    poissonRatio: float = 0.3
    useInertia: bool = False
    GI: float = 1.5708
    GA: float = 3.1416e4
    EI: float = 0.7854
    EA: float = 3.1416e4
    beamMass: float = 1.0
    beamRadius: float = 0.01
    innerRadius: float = 0.0
    beamLength: float = 1.0
    beamShape: str = "circular"
    length_Y: float = 0.1
    length_Z: float = 0.1


@dataclass
class SimulationParameters:
    rayleighStiffness: float = 0.2
    rayleighMass: float = 0.1
    firstOrder: bool = False


@dataclass
class VisualParameters:
    showObject: int = 1
    showObjectScale: float = 1.0
    showObjectColor: List[float] = field(
        default_factory=lambda: [1.0, 0.0, 0.0, 1.0])


@dataclass
class ContactParameters:
    responseParams: str = "mu=0.0"
    response: str = "FrictionContactConstraint"
    alarmDistance: float = 0.05
    contactDistance: float = 0.01
    isMultithreading: bool = False
    tolerance: float = 1.0e-8
    maxIterations: int = 100
    epsilon: float = 1.0e-6


@dataclass
class Parameters:
    beamPhysicsParams: BeamPhysicsParameters = field(
        default_factory=BeamPhysicsParameters)
    simuParams: SimulationParameters = field(default_factory=SimulationParameters)
    contactParams: ContactParameters = field(default_factory=ContactParameters)
    beamGeoParams: BeamGeometryParameters = field(
        default_factory=BeamGeometryParameters)
    visualParams: VisualParameters = field(default_factory=VisualParameters)
