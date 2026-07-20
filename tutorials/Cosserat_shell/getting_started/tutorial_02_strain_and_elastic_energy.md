# Tutorial 02: 从 frame 到 shell 应变与弹性能

本教程在 Tutorial 01 的静态平板上加入完整的弹性数据流，但仍不加入质量、重力、接触或外力。因此运行后构型不应变化，`ShellHookeLawForceField` 显示的颜色应为均匀的零应变颜色。

运行：

```bash
cd /home/weizliu/sofa2/build
./bin/runSofa ../external/Cosserat/tutorials/Cosserat_shell/getting_started/tutorial_02_strain_and_elastic_energy.py
```

## 1. 两级 strain 坐标

SOFA 中可交互的自由度是每根 rod 的 `Rigid3d` frame。`Frames2StrainCosseratMapping` 从相邻 frame 的相对位姿得到每个轴向 section 的 rod strain：

$$
\xi_{a,k} = \frac{1}{L_k}\log\left(g_{a,k}^{-1}g_{a,k+1}\right)^\vee.
$$

其中 $a$ 是 rod 编号，$k$ 是 section 编号，$L_k$ 为 section 长度。对于本教程的直平板，参考值是

$$
\xi^0_{a,k}=(0,0,0,1,0,0)^T.
$$

`StrainAssemblyMapping` 将所有 rod 的 section strain 拼接为 shell force field 的状态：

$$
q_{\mathrm{shell}}=
\begin{bmatrix}
q_{0,0}\\ \cdots\\q_{0,N_s-1}\\q_{1,0}\\\cdots\\q_{N_r-1,N_s-1}
\end{bmatrix}.
$$

场景中的数据流为：

```text
FramesMO (Rigid3d, each rod)
        |
        v
Frames2StrainCosseratMapping
        |
        v
q_rod (Vec6d, each rod)
        |
        v
StrainAssemblyMapping
        |
        v
q (Vec6d, shell)
        |
        v
ShellHookeLawForceField
```

力使用映射的转置自动回传：

$$
f_{\mathrm{frame}}
=J_{\mathrm{F2S}}^T
J_{\mathrm{assembly}}^T
f_{\mathrm{shell}}.
$$

因此后续在 frame 或由碰撞表面施加的外力，都与同一组 shell 弹性能耦合。

## 2. Shell strain 与能量

每个 Gauss 点的六参数 shell strain 写为

$$
\Xi_g=
\begin{bmatrix}
\kappa_1\\\Gamma_1\\\kappa_2\\\Gamma_2
\end{bmatrix}_g
\in\mathbb{R}^{12}.
$$

其中 $\kappa_\alpha$ 是 director curvature，$\Gamma_\alpha$ 是剪切与膜应变项。力场保存参考状态 $\Xi_{0,g}$，并计算

$$
\Delta\Xi_g=\Xi_g-\Xi_{0,g},
$$

$$
E_{\mathrm{elastic}}
=\frac12\sum_g w_g\Delta\Xi_g^T H\Delta\Xi_g.
$$

`ShellHookeLawForceField` 根据 $E$、$\nu$、$t$、$k_s$ 与 $\alpha_t$ 构造六参数壳本构矩阵 $H$。本例使用 `geometryMode="plate"`，横向 rod 间距由 `WIDTH` 和 `N_RODS` 给定。

当前构型与参考构型相同，故应满足

$$
\Delta\Xi_g=0,
\qquad E_{\mathrm{elastic}}=0,
\qquad f_{\mathrm{int}}=0.
$$

## 3. 关键代码

每根 rod 的 frame 被转换为 strain：

```python
strain_node.addObject(
    "Frames2StrainCosseratMapping",
    input1=frames_mo.getLinkPath(),
    input2=base_mo.getLinkPath(),
    output=rod_strain.getLinkPath(),
)
```

然后所有 rod strain 被组装并送入壳力场：

```python
shell.addObject("StrainAssemblyMapping", input=" ".join(rod_strain_paths), output=shell_q.getLinkPath())
shell.addObject("ShellHookeLawForceField", geometryMode="plate", ...)
```

## 4. 练习

1. 把 `YOUNG_MODULUS` 改为不同值。当前无外力，构型仍不动；Tutorial 03 加入重力后才会看到刚度差异。
2. 将一根 rod 的某个 `rod_frames()` 中间 frame 的 $z$ 坐标手动改为非零。它会成为新的参考构型，因此本教程中仍无初始弹力。
3. 比较 `N_RODS=3` 和 `N_RODS=7`。该参数增加横向力学离散；仅增加 `SAMPLES_PER_STRIP` 不会。

下一课将加入 `CosseratMass`、一致的壳 Gauss 点重力和隐式时间积分，使这个平板在重力下产生真实动力学形变。
