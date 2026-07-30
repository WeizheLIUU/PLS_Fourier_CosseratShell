# Cosserat Shell Documentation

This directory contains the documentation and visual evidence for the SOFA
Cosserat shell implementation.

## Core Documentation

- [Theory and SOFA implementation](../COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md)
- [Project context](../PROJECT_CONTEXT.md)
- [Python scene API and component assembly](PYTHON_SCENE_API.md)
- [SOFA testing and reproducibility](SOFA_TESTING.md)
- [Benchmark validation](BENCHMARK_VALIDATION.md)
- [Getting-started tutorials](../getting_started/README.md)
- [Single-gripper cable identification](../identification/README_zh.md)

## Benchmark Sources and Results

| Test | SOFA scene | Result |
|---|---|---|
| Cantilever end moment | [`Example_benchmark_cantilever_end_moment.py`](../benchmark/Example_benchmark_cantilever_end_moment.py) | [`cantilever_end_moment_sze_comparison.png`](../benchmark/benchmark_outputs/cantilever_end_moment/cantilever_end_moment_sze_comparison.png) |
| Cantilever end shear | [`Example_benchmark_cantilever_end_shear.py`](../benchmark/Example_benchmark_cantilever_end_shear.py) | [`cantilever_end_shear_sze_comparison.png`](../benchmark/benchmark_outputs/cantilever_end_shear/cantilever_end_shear_sze_comparison.png) |
| Pinched semi-cylinder | [`Example_benchmark_pinched_semi_cylinder.py`](../benchmark/Example_benchmark_pinched_semi_cylinder.py) | [`Figure_8b_pinched_semi_cylinder.png`](../benchmark/benchmark_outputs/pinched_semi_cylinder/Figure_8b_pinched_semi_cylinder.png) |
| Slit annular plate | [`Example_benchmark_slit_annular_plate.py`](../benchmark/Example_benchmark_slit_annular_plate.py) | [`Figure_4b_slit_annular_plate_collision2_comparison.png`](../benchmark/benchmark_outputs/slit_annular_plate/Figure_4b_slit_annular_plate_collision2_comparison.png) |
| Dynamics performance | [`run_dynamics_performance.py`](../benchmark/run_dynamics_performance.py) | 1200-step average timing |

### Cantilever Moment

![Cantilever end moment](../benchmark/benchmark_outputs/cantilever_end_moment/cantilever_end_moment_sze_comparison.png)

### Cantilever Shear

![Cantilever end shear](../benchmark/benchmark_outputs/cantilever_end_shear/cantilever_end_shear_sze_comparison.png)

### Pinched Semi-Cylinder

![Pinched semi-cylinder](../benchmark/benchmark_outputs/pinched_semi_cylinder/Figure_8b_pinched_semi_cylinder.png)

### Slit Annular Plate

![Slit annular plate](../benchmark/benchmark_outputs/slit_annular_plate/Figure_4b_slit_annular_plate_collision2_comparison.png)

### Shell Visual Evidence

![Mapped shell collision](figures/collision.png)

![Shell deformation field](figures/deformation.png)

### Dynamics Performance

The performance cases use the normal dynamic shell pipeline and are measured
with `dt=0.01 s` under gravity. Plate, cylinder, and complex custom-wing cases
are recorded separately for 1200 steps. The reported value is the average
SOFA animation-step time over the complete run.

The saved numerical results are in
[`benchmark_outputs/dynamics_performance/`](../benchmark/benchmark_outputs/dynamics_performance/).
Each JSON file contains the geometry and material parameters, step-time
statistics, endpoint state, and the recorded trajectory.

Run one case at a time to avoid cross-case memory effects:

```bash
cd /home/weizliu/sofa2
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case plate
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case cylinder
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case complex_wing
```

The measured isolated-process results are:

| Case | Rods | Sections | Average step over 1200 steps |
|---|---:|---:|---:|
| Plate | 8 | 8 | 18.169 ms |
| Cylinder | 8 | 8 | 21.148 ms |
| Complex wing | 8 | 8 | 18.520 ms |

These values are batch-mode dynamics measurements and exclude interactive
viewer rendering.

## SOFA Batch Tests

Run these from `/home/weizliu/sofa2` with the SOFA build that contains
`libCosserat.so`:

```bash
# Load a regular open-plate shell scene.
build/bin/runSofa -g batch -n 1 \
  external/Cosserat/cosserat_shell/example/Example_plate_gravity.py

# Load a large-rotation benchmark scene.
build/bin/runSofa -g batch -n 1 \
  external/Cosserat/cosserat_shell/benchmark/Example_benchmark_cantilever_end_moment.py

# Load a collision-capable shell scene.
build/bin/runSofa -g batch -n 1 \
  external/Cosserat/cosserat_shell/example/Example_plate_sphere_with_collision.py
```

The dynamic/static comparison is driven by a Python runner, but both branches
are SOFA scenes and the final positions are written by SOFA controllers:

```bash
python3 external/Cosserat/cosserat_shell/benchmark/compare_plate_gravity_dynamic_static.py
```

Use `--reuse-results` to regenerate the comparison plot without rerunning the
SOFA scenes:

```bash
python3 external/Cosserat/cosserat_shell/benchmark/compare_plate_gravity_dynamic_static.py \
  --reuse-results
```

## Single-Gripper Identification

The identification workflow is a separate one-shell experiment with four
antagonistic cables, seven visibly marked and mapped markers, cable-force
equivalents of hanging weights, and dynamic settling windows. It does not
modify the existing two-jaw gripper example. See [the Chinese protocol](../identification/README_zh.md) and run:

```bash
build/bin/runSofa \
  external/Cosserat/cosserat_shell/identification/Example_single_gripper_identification.py
```

Set `auto_protocol` to `true` in `identification/active_config.json` for the
repeatable ramp-settle-record protocol. Set `cable_weights.left_mass` and
`cable_weights.right_mass` to the physical hanging masses; the scene applies
the equivalent tensions through `CableConstraint` with `valueType="force"`.
The gray spheres are visual hanging-point indicators, not independent dynamic
mass DOFs. The scene writes CSV trajectories and a JSON summary under
`identification/outputs/`. Stable configurations are used for shell/material
parameters; density and damping require transient measurements and are not
claimed to be identifiable from a final pose alone.

## Python Syntax Test

```bash
find external/Cosserat/cosserat_shell/example \
     external/Cosserat/cosserat_shell/benchmark \
     external/Cosserat/cosserat_shell/getting_started \
     -maxdepth 1 -type f -name '*.py' -print0 \
  | xargs -0 python3 -m py_compile
```

For the detailed state graph, component attributes, native frame loads, mapped
collision construction, and validation levels, see [Python Scene API and SOFA
Assembly](PYTHON_SCENE_API.md) and [SOFA Testing and
Reproducibility](SOFA_TESTING.md).
