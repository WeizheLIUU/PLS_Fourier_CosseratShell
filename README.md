# Cosserat Shell 

This repository contains a rod-based Cosserat shell implementation.
The shell is assembled from several Cosserat rods arranged along the transverse
direction. Each rod is represented by `Rigid3d` frames and piecewise-constant
Cosserat strain states. Adjacent rods define shell strips, which are integrated
at shell Gauss points.

The implementation supports open plates, custom rod layouts, semi-cylinders,
and closed cylindrical shells. It provides analytical geometry, force, mass,
mapping, gravity, collision, and visualization components for SOFA scenes.


![Shell deformation field](cosserat_shell/doc/figures/deformation.png)

## Repository Layout

```text
Cosserat/
├── src/Cosserat/       C++ SOFA plugin implementation
├── cosserat_shell/     Complete Cosserat shell Python package and docs
│   ├── shell_scene/    Shared Python scene library
│   ├── example/        Directly runnable shell scenes
│   ├── benchmark/      Benchmark scenes, runners, plots, and outputs
│   ├── getting_started/ Minimal shell tutorials
│   └── doc/            Validation and benchmark documentation
├── scripts/             Cable and standalone utilities
├── examples/            Existing rod and Lie-group examples
└── tests/               Plugin and Python tests
```

## Shell Components

- `ShellHookeLawForceField`: shell elastic energy, internal force, and tangent
  assembly at Gauss points.
- `CosseratMass`: configuration-dependent shell mass, inertia, consistent
  gravity, and convective inertia contributions.
- `Frames2StrainCosseratMapping`: analytical frame-to-strain conversion.
- `Strain2RigidCosseratMapping`: strain-to-frame rod reconstruction.
- `ShellFrameMapping`: frame-based surface interpolation for open and custom
  shell layouts.
- `ShellGaussPointMapping`: shell surface reconstruction from shell states.
- Shell collision mappings and collision helpers for triangle, line, and point
  collision models.

The shell does not use `BeamHookeLawForceField` as its constitutive model. The
rod frames provide the mechanical state, while shell energy and inertia are
assembled from the interpolated strip kinematics.

## Run an Example

Use the SOFA binary from the build directory:

```bash
cd /home/weizliu/sofa2/build
./bin/runSofa ../external/Cosserat/cosserat_shell/example/Example_plate_gravity.py
```

Other useful scenes include:

```text
cosserat_shell/example/Example_cylinder_gravity.py
cosserat_shell/example/Example_cylinder_twist.py
cosserat_shell/example/Example_plate_wings.py
cosserat_shell/example/Example_plate_sphere_with_collision.py
cosserat_shell/example/Example_Paper_airplane_with_cable.py
cosserat_shell/example/Example_shell_gripper_with_cable.py
cosserat_shell/example/Example_vine_robot.py
```

## Run a Benchmark

```bash
cd /home/weizliu/sofa2/build
./bin/runSofa ../external/Cosserat/cosserat_shell/benchmark/Example_benchmark_cantilever_end_moment.py
```

Benchmark scripts and their saved data are located in `cosserat_shell/benchmark/`. The
dynamic/static plate-gravity comparison can be reproduced with:

```bash
cd /home/weizliu/sofa2
python3 external/Cosserat/cosserat_shell/benchmark/compare_plate_gravity_dynamic_static.py
```

Saved figures and JSON files are written to:

```text
cosserat_shell/benchmark/benchmark_outputs/
```

The dynamics performance benchmark runs each case in a separate `runSofa`
process, so one scene cannot retain memory or state from another scene:

```bash
cd /home/weizliu/sofa2
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case plate
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case cylinder
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case semi_cylinder
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case complex_wing
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --reuse-results
```

The last command only aggregates the saved JSON files and regenerates the
summary figure. It does not rerun SOFA.

## Documentation

- `cosserat_shell/COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md`: shell kinematics,
  constitutive law, dynamics, SOFA integration, mappings, and collision.
- `cosserat_shell/doc/PYTHON_SCENE_API.md`: detailed scene-writing instructions,
  mechanical-state ownership, mapping graphs, loads, collision, and component snippets.
- `cosserat_shell/doc/SOFA_TESTING.md`: executable SOFA batch tests, benchmark commands,
  collision diagnostics, and reproducibility records.
- `cosserat_shell/getting_started/`: minimal tutorials for geometry, strain, energy, and
  dynamics.
- `cosserat_shell/doc/BENCHMARK_VALIDATION.md`: benchmark setup, reference data, and
  comparison procedures.
- `cosserat_shell/PROJECT_CONTEXT.md`: project-level implementation context for continued
  development and manuscript work.

## Build and Test

Build the plugin from the main SOFA build directory, then verify that the
plugin is available as `libCosserat.so`. Python scene syntax can be checked
without launching SOFA:

```bash
find external/Cosserat/cosserat_shell/example external/Cosserat/cosserat_shell/benchmark \
     external/Cosserat/cosserat_shell/getting_started -maxdepth 1 -type f -name '*.py' -print0 \
  | xargs -0 python3 -m py_compile
```

The analytical shell implementation is intended to preserve the physical
model when changing scene resolution, visualization sampling, or solver
settings. Benchmark results should therefore be compared using the same
geometry, material parameters, boundary conditions, and load path.

## Validation Results

The repository contains saved SOFA benchmark results. The following figures
are generated from the scenes and plotting scripts in
`cosserat_shell/benchmark/`.

### Cantilever End Moment

![Cantilever end-moment comparison](cosserat_shell/benchmark/benchmark_outputs/cantilever_end_moment/cantilever_end_moment_sze_comparison.png)

### Cantilever End Shear

![Cantilever end-shear comparison](cosserat_shell/benchmark/benchmark_outputs/cantilever_end_shear/cantilever_end_shear_sze_comparison.png)


### Slit Annular Plate

<p align="center">
  <img src="cosserat_shell/benchmark/benchmark_outputs/slit_annular_plate/Figure_4b_slit_annular_plate_collision2_comparison.png" width="49%">
  <img src="cosserat_shell/benchmark/benchmark_outputs/slit_annular_plate/slit.png" width="49%">
</p>

### Shell Collision Demo


![Mapped shell collision](cosserat_shell/doc/figures/collision.png)





The corresponding scene sources are:

- [Basic plate gravity scene](cosserat_shell/example/Example_plate_gravity.py)
- [Cantilever moment benchmark](cosserat_shell/benchmark/Example_benchmark_cantilever_end_moment.py)
- [Cantilever shear benchmark](cosserat_shell/benchmark/Example_benchmark_cantilever_end_shear.py)
- [Slit annular plate benchmark](cosserat_shell/benchmark/Example_benchmark_slit_annular_plate.py)
- [Dynamic/static comparison runner](cosserat_shell/benchmark/compare_plate_gravity_dynamic_static.py)

The Python syntax check is separate from the SOFA load test:

```bash
find external/Cosserat/cosserat_shell/example \
     external/Cosserat/cosserat_shell/benchmark \
     external/Cosserat/cosserat_shell/getting_started \
     -maxdepth 1 -type f -name '*.py' -print0 \
  | xargs -0 python3 -m py_compile
```
