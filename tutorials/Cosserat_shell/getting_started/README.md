# Cosserat Shell Getting Started

本目录是 rod-based Cosserat shell 的入门路径。Tutorial 01--03 是最小、独立、可直接运行的 scene；后续课程直接使用 `../example/` 中已经维护和验证的完整 scene，避免复制同一套复杂力学代码。

| 教程 | 主题 | 可运行场景 |
|---|---|---|
| 01 | 平板离散和 visual mesh | `tutorial_01_plate_discretization_and_visualization.py` |
| 02 | frame-to-strain 与弹性能 | `tutorial_02_strain_and_elastic_energy.py` |
| 03 | 一致质量、重力与动力学 | `tutorial_03_gravity_and_dynamics.py` |
| 04 | 边界条件与原生 frame 外力 | `../example/Example_benchmark_cantilever_end_shear.py` |
| 05 | 三角形碰撞和接触力回传 | `../example/Example_plate_sphere_with_collision.py` |
| 06 | 半圆柱和闭合圆柱 | `../example/Example_cylinder_gravity.py` |
| 07 | 任意平板布局与翼面 | `../example/Example_plate_wings.py` |
| 08 | cable actuation | `../example/Example_Paper_airplane_with_cable.py` |
| 09 | vine / eversion robot | `../example/Example_vine_robot.py` |
| 10 | benchmark、收敛与性能 | `../doc/BENCHMARK_VALIDATION.md` |

所有 scene 从 build 目录运行，例如：

```bash
cd /home/weizliu/sofa2/build
./bin/runSofa ../external/Cosserat/tutorials/Cosserat_shell/getting_started/tutorial_03_gravity_and_dynamics.py
```
