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

## Benchmark Sources and Results

| Test | SOFA scene | Result |
|---|---|---|
| Cantilever end moment | [`Example_benchmark_cantilever_end_moment.py`](../benchmark/Example_benchmark_cantilever_end_moment.py) | [`cantilever_end_moment_sze_comparison.png`](../benchmark/benchmark_outputs/cantilever_end_moment/cantilever_end_moment_sze_comparison.png) |
| Cantilever end shear | [`Example_benchmark_cantilever_end_shear.py`](../benchmark/Example_benchmark_cantilever_end_shear.py) | [`cantilever_end_shear_sze_comparison.png`](../benchmark/benchmark_outputs/cantilever_end_shear/cantilever_end_shear_sze_comparison.png) |
| Pinched semi-cylinder | [`Example_benchmark_pinched_semi_cylinder.py`](../benchmark/Example_benchmark_pinched_semi_cylinder.py) | [`Figure_8b_pinched_semi_cylinder.png`](../benchmark/benchmark_outputs/pinched_semi_cylinder/Figure_8b_pinched_semi_cylinder.png) |
| Slit annular plate | [`Example_benchmark_slit_annular_plate.py`](../benchmark/Example_benchmark_slit_annular_plate.py) | [`Figure_4b_slit_annular_plate_collision2_comparison.png`](../benchmark/benchmark_outputs/slit_annular_plate/Figure_4b_slit_annular_plate_collision2_comparison.png) |
| Dynamics performance | [`run_dynamics_performance.py`](../benchmark/run_dynamics_performance.py) | [`dynamics_performance_summary.png`](../benchmark/benchmark_outputs/dynamics_performance/dynamics_performance_summary.png) |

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
with `dt=0.01 s` under gravity. Plate, cylinder, semi-cylinder, and complex
custom-wing cases are recorded separately. The plot reports median SOFA step
time, simulation-to-wall-time ratio, time to the settling criterion, and the
tip trajectory.

![Dynamics performance summary](../benchmark/benchmark_outputs/dynamics_performance/dynamics_performance_summary.png)

The saved numerical results are in
[`benchmark_outputs/dynamics_performance/`](../benchmark/benchmark_outputs/dynamics_performance/).
Each JSON file contains the geometry and material parameters, step-time
statistics, real-time factor, convergence status, endpoint state, and the
recorded trajectory.

Run one case at a time to avoid cross-case memory effects:

```bash
cd /home/weizliu/sofa2
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case plate
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case cylinder
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case semi_cylinder
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case complex_wing
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --reuse-results
```

The measured isolated-process results are:

| Case | Median step | P95 step | Real-time factor | Settled |
|---|---:|---:|---:|---|
| Plate | 18.220 ms | 19.226 ms | 0.423 | yes |
| Cylinder | 31.828 ms | 33.117 ms | 0.270 | yes |
| Semi-cylinder | 11.106 ms | 11.774 ms | 0.616 | yes |
| Complex wing | 18.384 ms | 19.369 ms | 0.420 | yes |

These values are batch-mode dynamics measurements and exclude interactive
viewer rendering. With `dt=0.01 s`, one-to-one real time requires about
`10 ms/step`; the semi-cylinder is closest to that target, while the more
expensive cases remain slower than real time.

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
