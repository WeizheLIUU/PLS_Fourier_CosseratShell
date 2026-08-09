# SOFA Testing and Reproducibility

This document defines validation levels for the Cosserat shell package. A Python
syntax check is not a SOFA test, and a one-step SOFA load is not a long-horizon
stability proof.

## 1. Prerequisites

Build the plugin first. The expected files are:

~~~text
/home/weizliu/sofa3/build/lib/libCosserat.so
/home/weizliu/sofa3/build/bin/runSofa
~~~

Run commands from /home/weizliu/sofa3.

## 2. Level 0: Python syntax

~~~bash
cd /home/weizliu/sofa3
find external/Cosserat/cosserat_shell/example external/Cosserat/cosserat_shell/benchmark external/Cosserat/cosserat_shell/getting_started -maxdepth 1 -type f -name '*.py' -print0 | xargs -0 python3 -m py_compile
~~~

Expected result: exit code 0 and no output. This checks Python syntax only; it
does not validate SOFA component names, links, or attributes.

## 3. Level 1: SOFA batch scene loading

Use the SOFA executable from the build directory:

~~~bash
cd /home/weizliu/sofa3
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/getting_started/tutorial_01_plate_discretization_and_visualization.py
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/getting_started/tutorial_02_strain_and_elastic_energy.py
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/getting_started/tutorial_03_gravity_and_dynamics.py
~~~

The batch command loads the scene and advances one animation step without
opening the interactive viewer. A successful test has exit code 0, loads
libCosserat.so, and has no Python exception or incomplete-scene message.

These messages are normally harmless:

* a camera is created automatically;
* a collision pipeline has no active collision model in a gravity-only scene.

These messages indicate failure:

* Unable to completely load the scene;
* Python exception;
* Unknown Attribute(s);
* missing plugin or missing component;
* nonzero runSofa exit code.

## 4. Level 2: representative examples

~~~bash
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/example/Example_plate_gravity.py
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/example/Example_cylinder_gravity.py
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/example/Example_cylinder_compression.py
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/example/Example_plate_sphere_with_collision.py
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/example/Example_Paper_airplane_with_cable.py
~~~

These cover an open plate, a closed cylinder, native frame loading, mapped
triangle contact, and cable coupling. Run the gripper and vine scenes
interactively as well because keyboard/controller behavior is not exercised by
one batch step.

## 5. Level 3: benchmark scenes and plots

These are real SOFA scenes, not offline approximations:

~~~bash
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/benchmark/Example_benchmark_cantilever_end_moment.py
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/benchmark/Example_benchmark_cantilever_end_shear.py
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/benchmark/Example_benchmark_pinched_semi_cylinder.py
build/bin/runSofa -g batch -n 1 external/Cosserat/cosserat_shell/benchmark/Example_benchmark_slit_annular_plate.py
~~~

The saved-data runners and plotting scripts are:

~~~bash
python3 external/Cosserat/cosserat_shell/benchmark/run_benchmark_cantilever_end_moment.py
python3 external/Cosserat/cosserat_shell/benchmark/run_benchmark_cantilever_end_shear.py
python3 external/Cosserat/cosserat_shell/benchmark/plot_benchmark_figures_2b_3b.py
python3 external/Cosserat/cosserat_shell/benchmark/plot_benchmark_figures_4_8.py
~~~

Outputs are written under
external/Cosserat/cosserat_shell/benchmark/benchmark_outputs/.

Keep geometry, material, load normalization, boundary conditions, reference
configuration, and resolution identical when comparing with published data.

## 6. Dynamic/static gravity comparison

~~~bash
python3 external/Cosserat/cosserat_shell/benchmark/compare_plate_gravity_dynamic_static.py
~~~

The output directory contains dynamic.json, static.json, comparison.json, and
comparison.png. To regenerate only the plot from saved SOFA results:

~~~bash
python3 external/Cosserat/cosserat_shell/benchmark/compare_plate_gravity_dynamic_static.py --reuse-results
~~~

This reports endpoint position error. It does not prove identical transient
trajectories. A transient study must also save velocity, kinetic energy, elastic
energy, and endpoint position at every recorded step.

## 7. Dynamics performance

The performance benchmark measures the actual SOFA dynamic scenes rather than
an offline model. The three cases are plate, closed cylinder, and custom
complex wing. Each case is launched by the runner as an independent
`build/bin/runSofa` process. This is intentional: it prevents a previous case
from retaining SOFA objects, allocations, or controller state while the next
case is measured.

Run them one by one:

~~~bash
cd /home/weizliu/sofa3
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case plate
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case cylinder
python3 external/Cosserat/cosserat_shell/benchmark/run_dynamics_performance.py --case complex_wing
~~~

The output directory is
`external/Cosserat/cosserat_shell/benchmark/benchmark_outputs/dynamics_performance/`.
The current isolated-process measurements at `dt=0.01 s` are the average
animation-step times over exactly 1200 steps:

~~~text
case            rods   sections   average over 1200 steps
plate           8      8          18.169 ms/step
cylinder        8      8          21.148 ms/step
complex-wing    8      8          18.520 ms/step
~~~

Batch timing excludes interactive viewer rendering.

## 8. Collision diagnostics

For a contact scene, inspect these items in order:

1. Root collision pipeline, broad phase, narrow phase, intersection, and response.
2. Shell collision mechanical object and at least one collision model.
3. ShellFrameMapping link from frames to collision points.
4. Compatible collision groups.
5. alarmDistance larger than contactDistance.
6. A physical floor or sphere collision model, not only a visual mesh.

Use showCollisionModels in VisualStyle for interactive inspection. If the visual
shell moves but collision points do not, inspect mapping links before changing
shell stiffness. A visible mesh with no collision response usually means that a
collision model or response manager is missing.

## 9. Reproducibility record

Record these fields with every benchmark result:

~~~text
SOFA source tree:
SOFA executable:
Cosserat library:
Scene:
Git revision:
Geometry:
Material:
Mass and gravity mode:
Time step:
Animation loop and constraint solver:
Linear solver:
Number of accepted steps:
Output JSON or CSV:
Output figure:
~~~

This keeps every figure connected to the exact scene and parameters that
generated it.
