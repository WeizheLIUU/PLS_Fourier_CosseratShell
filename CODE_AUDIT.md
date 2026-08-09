# Cosserat Plugin Code Audit

## Scope

This audit covers the Cosserat rod plugin and the rod-family Cosserat shell in
`/home/weizliu/sofa3/external/Cosserat`. The SOFA source tree in
`/home/weizliu/sofa3/src` is treated as read-only and was not modified.

## SOFA compatibility baseline

The parent source tree reports SOFA `26.12.99` and is currently at commit
`2a278d891fe68ae5a835259bd62a2844df1670a1`. The plugin configures and builds
against that source tree with SofaPython3, STLIB, SoftRobots, and the current
SOFA component packages.

The plugin uses the current external-module entry points and ObjectFactory
registration. Public component names and Data/Link names were not renamed.
Python shell scenes continue to load through SofaPython3.

## Reference-metric correction

The shell force and mass paths now use one normalized axial material coordinate
for adjacent rods of unequal length. At each Gauss point, the reference
covariant basis defines a fixed parameter-to-material transformation and the
reference area Jacobian. The same transformation and area measure are used by
elastic energy, internal force, material tangent, mass, convective inertia, and
consistent gravity.

This is an intentional formulation correction for unequal-length or skew rod
layouts. It changes numerical results for those geometries. Equal-length,
orthogonal rectangular strips reduce to the previous formulation within
floating-point tolerance. The existing material tangent remains
`B^T H B`; a full geometric Hessian was not introduced.

## Build and warnings

The `Cosserat` target builds successfully with GCC and the configured warning
flags. The build still reports pre-existing signed/unsigned comparison warnings
in `Strain2RigidCosseratMapping.inl`. They were not changed because they are
outside this formulation port and do not establish a behavior-preserving defect.

SOFA reports that `Sofa.Component.Mapping.MappedMatrix` is deprecated. Current
shell scenes still use the compatible mapping-matrix path, so it remains enabled
until an equivalent, validated replacement is available.

CMake also reports development-policy warnings from the fetched SofaPython3
project. Those warnings originate outside this plugin.

## Tests

Fast tests cover plugin/component loading, rod and shell construction,
`ShellFrameMapping`, local SE(3) operations, `applyJ`, and `applyJT` virtual-work
consistency. All five fast tests pass.

Regression tests cover shell energy/residual/tangent consistency, shell mass and
convective/gravity recurrences, and the unequal-rod reference metric. All three
regression tests pass.

Representative runtime checks also pass:

| Scene | Steps | Result |
|---|---:|---|
| Fish-tail unequal-rod shell | 200 | passed |
| Open plate under gravity | 50 | passed |
| Closed cylinder under gravity | 50 | passed |

The plate and cylinder scenes emit an existing warning because they instantiate
a collision pipeline without collision models. This does not stop simulation
but should be cleaned separately only after confirming scene compatibility.

## Documentation cleanup

The shell identification and physical-experiment directory was removed from the
SOFA3 plugin as requested. Historical implementation plans, debug summaries,
and WIP duplicate tutorials were also removed. Maintained documentation uses
English and SOFA3 paths. The canonical shell derivation is
`cosserat_shell/COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md`.

## Remaining issues intentionally untouched

- Full geometric stiffness and full dynamic Newton tangents are not implemented.
- The deprecated mapped-matrix dependency remains in active scenes.
- Pre-existing mapping index warnings remain.
- Large benchmark continuations, contact studies, and performance measurements
  remain manual tests.
- Mathematical changes outside the reference-metric correction were not made.
