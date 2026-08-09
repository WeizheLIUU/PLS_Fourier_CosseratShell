# Testing the Cosserat Plugin

## Configure and build

From the parent SOFA repository:

```bash
cd /home/weizliu/sofa2
cmake -S src -B build \
  -DCOSSERAT_BUILD_TESTS=ON \
  -DCOSSERAT_BUILD_EXTENDED_TESTS=OFF \
  -DCOSSERAT_BUILD_LEGACY_CPP_TESTS=OFF \
  -DCOSSERAT_BUILD_BENCHMARKS=OFF \
  -DCOSSERAT_ENABLE_STRICT_WARNINGS=ON
cmake --build build --target Cosserat -j2
```

The test CTest directory in an in-tree SOFA build is
`build/external_directories/Cosserat/tests`.

These commands reuse the existing SOFA build. A separate clean build is useful
for release or compatibility auditing, but it is not required for normal plugin
development and does not need to replace or erase the working `build` directory.

## Fast tests

Run the normal CI suite with:

```bash
cmake --build build --target Cosserat_fast_tests
```

Equivalent direct CTest command:

```bash
ctest --test-dir build/external_directories/Cosserat/tests \
  --label-regex fast --output-on-failure
```

The suite contains:

| Test | Validation |
|---|---|
| `Cosserat.Fast.Cpp` | Open/closed `ShellFrameMapping` indexing, applyJ/applyJT virtual work, local SE(3) operations |
| `Cosserat.Fast.ComponentRegistration` | Plugin loading; rod, open shell, closed shell, custom shell, force field, mass, and `ShellGaussPointMapping` construction/indexing |
| `Cosserat.Fast.ShellFrameMappingJacobian` | Numerical derivative check of `ShellFrameMapping::applyJ` |
| `Cosserat.Fast.RodScene` | Representative Cosserat rod tutorial loads and advances one step |
| `Cosserat.Fast.ShellScene` | Representative Cosserat shell tutorial loads and advances one step |

These tests are intentionally small and do not run every example.

## Regression tests

Run the selected numerical regressions with:

```bash
cmake --build build --target Cosserat_regression_tests
```

Equivalent direct CTest command:

```bash
ctest --test-dir build/external_directories/Cosserat/tests \
  --label-regex regression --output-on-failure
```

The selected regressions are:

| Test | Validation |
|---|---|
| `Cosserat.Regression.ShellHookeLaw` | Shell energy, residual, and addDForce/tangent consistency |
| `Cosserat.Regression.CosseratMass` | Mass recurrence, convective contribution, and gravity recurrence |
| `Cosserat.Regression.CoupledMass` | Three-step coupled mass trajectory |
| `Cosserat.Regression.CoupledShellHookeLaw` | Three-step coupled shell force-field trajectory |

The regression scenes use their existing tolerances. They are not benchmark
replacements and do not retune any physical parameter.

## Formatting

If `clang-format` is installed when CMake configures the plugin:

```bash
cmake --build build --target Cosserat_format_check
```

To apply formatting to the audited file set:

```bash
cmake --build build --target Cosserat_format
```

Only plugin-owned audited C++ files are listed. Third-party, SOFA, fetched, and
generated sources are excluded.

## Heavy and manual tests

Large tutorial scenes, contact examples, cable-actuated scenes, full benchmark
continuations, plotting scripts, and performance measurements are manual. They are
not run by normal CI.

Representative manual commands are:

```bash
cd /home/weizliu/sofa2
./build/bin/runSofa \
  external/Cosserat/tutorials/getting_started/tutorial_06_collision_and_contact.py

./build/bin/runSofa \
  external/Cosserat/cosserat_shell/example/Example_plate_sphere_with_collision2.py
```

Benchmark-specific run and plotting instructions remain with the benchmark files
under `cosserat_shell/benchmark`. Run them explicitly only when validating a paper
result or changing a benchmark workflow.

## Legacy and research tests

The larger Lie-group research suite can be configured with:

```bash
cmake -S src -B build -DCOSSERAT_BUILD_EXTENDED_TESTS=ON
```

The pre-audit legacy C++ test can be requested with
`-DCOSSERAT_BUILD_LEGACY_CPP_TESTS=ON`, but it currently references an obsolete
mapping API and is not part of CI.

## Adding a test safely

1. Use a minimal state and deterministic values.
2. Do not change the implementation to accommodate the test.
3. Compare mapping derivatives through finite differences or virtual work only
   when the perturbation convention is unambiguous.
4. Put short construction/consistency tests under `tests/fast`.
5. Label representative numerical trajectories `regression`.
6. Keep expensive scenes and publication benchmarks manual.
7. If a safe test cannot be completed without changing formulation, document the
   missing test and required convention instead of changing the algorithm.
