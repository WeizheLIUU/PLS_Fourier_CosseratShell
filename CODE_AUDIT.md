# Cosserat Plugin Code Audit

## Scope and safety rule

This audit covers the Cosserat rod and rod-family Cosserat shell plugin. The
governing equations, SE(3)/SO(3) operations, interpolation, Jacobians, mapping
callbacks, force and wrench propagation, force-field and mass assembly,
integration schemes, solver settings, and scene physical parameters were treated
as immutable.

The repository was already substantially modified before this audit. Those
changes were preserved. The audit started from branch
`feature_rod_based_shell_experiment` at commit `fc2c99b` with a dirty worktree.

## Detected SOFA version

The parent source tree reports SOFA `26.06.99` in
`/home/weizliu/sofa2/src/CMakeLists.txt`. The plugin uses the current SOFA plugin
entry points:

- `initExternalModule()`
- `registerObjects(sofa::core::ObjectFactory*)`
- module metadata functions

Component registration through `ObjectRegistrationData` remains compatible with
this SOFA version. Plugin loading through `RequiredPlugin` was verified.

## Compatibility changes applied

- Replaced the deprecated `sofa::core::behavior::Constraint` alias with its
  behaviorally identical current name, `LagrangianConstraint`, in
  `CosseratNeedleSlidingConstraint`.
- Removed an unused include of the deprecated constraint header from
  `PointsManager`.
- Removed unused deprecated `BaseConstraint` includes from `ProjectionEngine`
  and `CosseratSlidingConstraint`.
- Replaced deprecated `TBoundingBox` construction with `BoundingBox` while
  preserving the same six extrema.
- Removed an unused parameter name from the empty
  `LegendrePolynomialsMapping::draw` callback.
- Removed an unused standard-library include from plugin initialization.
- Declared `Sofa.GL` as required and linked it exactly once. Several mapping
  implementations unconditionally include `sofa/gl/template.h`, so treating GL
  as optional allowed configuration to proceed to a later compile failure.

No public component name or Data/Link name was changed.

## CMake audit

The active top-level `CMakeLists.txt` now provides:

- target-local warning options (`-Wall -Wextra -Wpedantic`, or `/W4` on MSVC);
- no global `-Werror` and no clang-tidy integration;
- explicit fast and regression test targets;
- optional legacy/research tests, disabled by default;
- clang-format and clang-format-check targets when the tool is available;
- an explicit required `Sofa.GL` dependency matching the headers used by the
  compiled mapping sources.

The file `src/Cosserat/CMakeLists.txt` is an inactive legacy build description. It
references old SOFA packages such as `SofaFramework` and is not included by the
active build. It was intentionally left unchanged because deleting or reviving it
would be a broader packaging decision.

## Data and Link audit

The shell mappings already define safe visualization defaults, including
`drawPoints=false` and `drawShell=false`. Geometry, topology, discretization,
material, mass, and closed/open-shell parameters remain explicit. In particular,
the existing `closed=true` C++ default was not changed because changing it would
alter scenes that omit the field.

No Python scene interface was removed or renamed.

## Compiler warnings

The following warnings were fixed without changing computation:

- deprecated constraint aliases/headers;
- deprecated bounding-box type;
- one empty-callback unused parameter;
- one unused include.

The following warnings or code-quality findings remain intentionally untouched:

- `CosseratInternalActuation.inl` contains a set-but-unused matrix in experimental
  mathematical code. Removing it was considered potentially unsafe.
- Existing sign-comparison warnings occur in mapping loops. Changing index types
  was not considered sufficiently risk-free for this audit.
- Existing constructor-initialization-order warnings occur in
  `BaseCosseratMapping`; reordering state initialization was left untouched.
- A deprecated cross-size `Vec` conversion is instantiated through
  `DiscreteCosseratMapping` and SOFA's `RigidDeriv` assignment. Rewriting that
  conversion could alter component ordering and was not attempted.
- Some legacy/debug paths still use `std::cout`. They are not part of the shell
  numerical hot path and were not mass-edited.

Warnings emitted from SOFA, SoftRobots, SofaPython3, Qt, or fetched dependencies
are outside this plugin audit.

## Suspected numerical issue reported, not fixed

The local `SE3::computeIsApprox` can report false near the identity even when the
composed rotation matrix and translation satisfy an absolute `1e-11` check. The
likely source is a relative quaternion coefficient comparison against exact zero
components. Group composition, inverse action, and exp/log tests pass when checked
with direct matrix/vector tolerances. Per the audit constraints, the implementation
was not changed.

## Test coverage

Fast tests cover:

- plugin loading and component registration;
- basic rod component construction;
- open, closed, and custom shell construction;
- `ShellGaussPointMapping` output indexing;
- `ShellFrameMapping` open/closed indexing;
- `ShellFrameMapping::applyJ` and `applyJT` virtual work;
- an existing numerical `ShellFrameMapping` Jacobian check;
- local SE(3) exp/log, inverse, composition, and action;
- one small rod scene and one small shell scene.

Regression tests cover:

- shell energy, residual, and tangent consistency;
- Cosserat mass recurrence, gravity, and convective terms;
- coupled mass trajectory regression;
- coupled shell Hooke-law trajectory regression.

Force-field finite-difference expansion beyond the existing regression coverage is
documented in `tests/manual/ForceFieldDerivativeTODO.md`; no algorithm was changed
to make an incomplete test pass.

## Baseline and verification status

Before cleanup, the plugin built successfully and the representative rod and shell
scenes loaded successfully. Recorded baseline numerical errors were:

| Check | Baseline error | Post-cleanup error |
|---|---:|---:|
| ShellFrameMapping applyJ | `2.304e-09` | `2.304e-09` |
| Shell energy | `0` | `0` |
| Shell residual | `1.943e-16` | `1.943e-16` |
| Shell tangent | `2.665e-15` | `2.665e-15` |
| Convective recurrence | `4.235e-21` | `4.235e-21` |
| Gravity recurrence | `2.776e-17` | `2.776e-17` |
| Mass recurrence | `0` | `0` |
| Coupled mass trajectory | `6.256e-11` | `6.256e-11` |
| Coupled Hooke trajectory | `2.290e-10` | `2.290e-10` |

Post-cleanup fast and regression tests pass. The same representative scenes load,
and the numerical regression values are identical to the recorded baseline values
shown above. No intentional numerical output change was made.

A clean parent-SOFA configure was also performed in an isolated `/tmp` build
directory. It exposed the previously inconsistent `Sofa.GL` declaration: the
source includes GL headers unconditionally, while CMake had searched for GL
quietly. The dependency is now explicit. The clean verification therefore
requires a parent SOFA configuration with `Sofa.GL` enabled, as does the existing
working build. This isolated configure/build was an audit check only; normal
plugin development continues to use the existing parent `build` directory and
does not require rebuilding SOFA from scratch.

## CI status

GitHub Actions now configures and builds with strict warnings, runs the fast suite,
runs the selected regression suite, and checks clang-format on the audited C++
file set. It does not run every tutorial or benchmark and does not use clang-tidy.

## Remaining engineering issues

- The inactive legacy CMake file should eventually be removed or brought under a
  separately reviewed packaging migration.
- The legacy C++ test target is disabled because its source references an obsolete
  mapping API.
- The Python LieGroups module currently exposes several class names as `None` in
  this build; local Lie-group behavior is therefore tested in C++.
- Full force-field finite-difference coverage remains manual/TODO because expanding
  it safely requires agreeing on perturbation conventions and tolerances.
- A repository-wide format pass was intentionally avoided: it would create a large,
  hard-to-review diff across mathematical code. Formatting enforcement is scoped
  to audited C++ files added by this cleanup.
