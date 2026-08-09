"""Numerical consistency check for ShellFrameMapping::applyJ.

Run with:
    build/bin/runSofa -g batch -n 0 external/Cosserat/tests/TestShellFrameMapping.py
"""

import math

import Sofa
import Sofa.Core
import Sofa.Simulation


def _quaternion(axis, angle):
    norm = math.sqrt(sum(value * value for value in axis))
    if norm == 0.0:
        return [0.0, 0.0, 0.0, 1.0]
    scale = math.sin(0.5 * angle) / norm
    return [axis[0] * scale, axis[1] * scale, axis[2] * scale, math.cos(0.5 * angle)]


def _quaternion_product(a, b):
    ax, ay, az, aw = a
    bx, by, bz, bw = b
    return [
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
        aw * bw - ax * bx - ay * by - az * bz,
    ]


POSES = [
    ([0.15, -0.22, 0.31], _quaternion([1.0, 2.0, -0.5], 0.37)),
    ([0.91, 0.08, 0.54], _quaternion([-0.2, 1.0, 1.7], -0.62)),
    ([0.12, 0.73, -0.14], _quaternion([0.7, -1.3, 0.2], 0.48)),
    ([1.04, 0.92, 0.28], _quaternion([1.1, 0.1, -0.8], 0.71)),
]
VELOCITIES = [
    [0.13, -0.07, 0.19, 0.21, -0.11, 0.09],
    [-0.16, 0.24, 0.05, -0.17, 0.14, 0.08],
    [0.09, 0.03, -0.12, 0.06, 0.18, -0.16],
    [-0.04, -0.15, 0.22, 0.12, -0.07, 0.20],
]


def _mapped_values(perturbation):
    root = Sofa.Core.Node("mapping_test")
    root.addObject("RequiredPlugin", pluginName="Cosserat")
    root.addObject("RequiredPlugin", pluginName="Sofa.Component.StateContainer")

    paths = []
    for rod in range(2):
        node = root.addChild(f"rod_{rod}")
        positions = []
        for local in range(2):
            index = 2 * rod + local
            center, rotation = POSES[index]
            velocity = VELOCITIES[index]
            omega = velocity[3:]
            angle = perturbation * math.sqrt(sum(value * value for value in omega))
            q = _quaternion_product(_quaternion(omega, angle), rotation)
            positions.append(
                [center[i] + perturbation * velocity[i] for i in range(3)] + q
            )
        frames = node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="frames",
            position=positions,
            velocity=VELOCITIES[2 * rod : 2 * rod + 2],
        )
        paths.append(frames.getLinkPath())

    surface = root.addChild("surface")
    points = surface.addObject(
        "MechanicalObject",
        template="Vec3d",
        name="points",
        position=[[0.0, 0.0, 0.0] for _ in range(9)],
    )
    surface.addObject(
        "ShellFrameMapping",
        template="Rigid3d,Vec3d",
        input=" ".join(paths),
        output=points.getLinkPath(),
        samplesPerStrip=2,
        samplesPerSection=2,
        closed=False,
    )
    Sofa.Simulation.init(root)
    positions = [list(value) for value in points.position.value]
    velocities = [list(value) for value in points.velocity.value]
    Sofa.Simulation.unload(root)
    return positions, velocities


def _verify_jacobian():
    epsilon = 1.0e-7
    positions0, mapped_velocity = _mapped_values(0.0)
    positions1, _ = _mapped_values(epsilon)
    errors = []
    for point in range(len(positions0)):
        finite_difference = [
            (positions1[point][axis] - positions0[point][axis]) / epsilon
            for axis in range(3)
        ]
        errors.append(
            math.sqrt(
                sum(
                    (finite_difference[axis] - mapped_velocity[point][axis]) ** 2
                    for axis in range(3)
                )
            )
        )
    maximum = max(errors)
    print(f"ShellFrameMapping applyJ maximum error: {maximum:.3e}")
    if maximum > 1.0e-6:
        raise RuntimeError(f"ShellFrameMapping Jacobian check failed: {maximum:.3e}")


_verify_jacobian()


def createScene(root):
    root.addObject("DefaultAnimationLoop")
    return root
