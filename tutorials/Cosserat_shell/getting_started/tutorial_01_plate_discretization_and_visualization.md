# Tutorial 01: 平板离散与可视化

本教程构建一个静态的开放 Cosserat shell 平板。场景不包含重力、质量、接触、外力、应变状态或弹性能；目标只是确认 shell 的离散方式、frame 排列和表面映射。

运行：

```bash
cd /home/weizliu/sofa2/build
./bin/runSofa ../external/Cosserat/tutorials/Cosserat_shell/getting_started/tutorial_01_plate_discretization_and_visualization.py
```

## 1. 从 Cosserat rod 到 Cosserat shell

一根 Cosserat rod 沿轴向坐标 $X^1$ 离散。shell 则由 $N_r$ 根平行 rod 沿横向坐标 $X^2$ 排列：

$$
g_a(X^1) = \begin{bmatrix}R_a(X^1) & r_a(X^1)\\0&1\end{bmatrix},
\qquad a=0,\ldots,N_r-1.
$$

本例的 $N_r=5$ 根 rod 沿 $y$ 方向均匀排列，每根 rod 有 $N_s=4$ 个轴向 section。每个 rod 因而有 $N_s+1=5$ 个 `Rigid3d` frame。

$$
X^1_j = j\frac{L}{N_s},
\qquad
X^2_a = -\frac{W}{2}+a\frac{W}{N_r-1}.
$$

每个 frame 采用 SOFA 的刚体 pose：

```python
[x, y, z, qx, qy, qz, qw]
```

此处所有 frame 的姿态都是单位四元数，因此参考构型是平板。

## 2. section、frame 与 surface sample 的区别

| 名称 | 本例数量 | 用途 |
|---|---:|---|
| rod | 5 | 横向离散；相邻两根 rod 形成一个 strip |
| section | 每 rod 4 | 后续力学模型中的轴向 PCS 单元 |
| frame | 每 rod 5 | section 边界的 `Rigid3d` 状态 |
| surface sample | 每 section 3 个轴向 sample、每 strip 2 个横向 sample | 仅用于 visual mesh |

改变 `SAMPLES_PER_SECTION` 或 `SAMPLES_PER_STRIP` 只会加密显示网格，不会增加后续弹性模型的自由度。增加力学分辨率应修改 `N_SECTIONS` 或 `N_RODS`。

## 3. ShellFrameMapping

`ShellFrameMapping` 以所有 rod 的 `FramesMO` 作为输入，以 `Vec3d` surface points 作为输出。对一个 strip 内的左右 rod frame，映射先沿 $X^1$ 做 PCS-compatible 的 frame 插值，再沿横向参数 $\lambda\in[0,1]$ 插值中心线位置：

$$
r(X^1,\lambda)=(1-\lambda)r_a(X^1)+\lambda r_{a+1}(X^1).
$$

这一步生成显示表面；后续教程会复用同一个 mapping 来生成三角形碰撞模型，并通过其 $J^T$ 将接触力回传至 frame。

本教程的场景图是：

```text
root
|- rods
|  |- rod_0/FramesMO
|  |- ...
|  `- rod_4/FramesMO
`- shell_surface
   |- topology
   |- points (Vec3d)
   |- frame_to_surface (ShellFrameMapping)
   `- visual/plate (OglModel)
```

## 4. 观察与练习

1. 将 `N_RODS` 从 `5` 改为 `3`，观察 strip 数如何变化。
2. 将 `N_SECTIONS` 从 `4` 改为 `8`，观察 frame 数和轴向网格如何变化。
3. 只改变 `SAMPLES_PER_SECTION`，确认视觉变细但 rod/frame 数不变。
4. 将 `closed=False` 改成 `True` 不应直接用于本平板；闭合 seam 和圆柱参考构型将在 Tutorial 06 单独说明。

下一课将把这些 `Rigid3d` frame 通过 `Frames2StrainCosseratMapping` 转为 rod strain，并通过 `StrainAssemblyMapping` 组装成 shell 的应变状态。
