# Cosserat Shell Getting Started

These tutorials introduce the rod-based Cosserat shell in a short, runnable
sequence. The complete theory and SOFA implementation notes are in
`../COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md`.

| Tutorial | Topic | Scene |
|---|---|---|
| 01 | Plate discretization and visualization | `tutorial_01_plate_discretization_and_visualization.py` |
| 02 | Frame-to-strain mapping and elastic energy | `tutorial_02_strain_and_elastic_energy.py` |
| 03 | Consistent mass, gravity, and dynamics | `tutorial_03_gravity_and_dynamics.py` |
| 04 | Native frame loads | `../benchmark/Example_benchmark_cantilever_end_shear.py` |
| 05 | Triangle collision and contact response | `../example/Example_plate_sphere_with_collision.py` |
| 06 | Semi-cylinder and closed-cylinder geometry | `../example/Example_cylinder_gravity.py` |
| 07 | Custom plate layouts and wing geometry | `../example/Example_plate_wings.py` |
| 08 | Cable actuation | `../example/Example_Paper_airplane_with_cable.py` |
| 09 | Vine and eversion robot | `../example/Example_vine_robot.py` |
| 10 | Benchmark validation and convergence | `../doc/BENCHMARK_VALIDATION.md` |

Run a tutorial from the SOFA build directory:

```bash
cd /home/weizliu/sofa3/build
./bin/runSofa ../external/Cosserat/cosserat_shell/getting_started/tutorial_03_gravity_and_dynamics.py
```

The tutorials are real SOFA scenes. For the complete code pattern, state
ownership, mapping links, force/mass placement, collision construction, and
batch validation, read [Python Scene API and SOFA Assembly](../doc/PYTHON_SCENE_API.md)
and [SOFA Testing and Reproducibility](../doc/SOFA_TESTING.md).
