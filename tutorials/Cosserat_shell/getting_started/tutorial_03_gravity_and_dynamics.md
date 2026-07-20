# Tutorial 03: 壳质量、重力与二阶动力学

本教程在 Tutorial 02 的弹性链路上加入 `CosseratMass` 和 `EulerImplicitSolver`。每根 rod 的 base 与第一个 frame 被固定，平板仅受到 `root.gravity` 的重力作用。

运行：

```bash
cd /home/weizliu/sofa2/build
./bin/runSofa ../external/Cosserat/tutorials/Cosserat_shell/getting_started/tutorial_03_gravity_and_dynamics.py
```

## 1. 动力学方程

shell 的广义坐标仍是所有 rod section strain 组装后的 $q$。在当前构型下，`CosseratMass` 在 shell Gauss 点计算：

$$
\eta_g=Z_g(q)\dot q,
$$

$$
T=\frac12\sum_g w_g\eta_g^T\mathcal{M}_g\eta_g,
$$

$$
M(q)=\sum_gw_gZ_g^T\mathcal{M}_gZ_g.
$$

完整的连续质量模型进入离散方程：

$$
M(q)\ddot q+c_Z(q,\dot q)+c_{ad}(q,\dot q)+D\dot q+f_{\mathrm{int}}(q)=f_g(q).
$$

其中 $f_{\mathrm{int}}$ 来自 `ShellHookeLawForceField`，$c_Z+c_{ad}$ 是构型相关质量和 Lie algebra 导致的 convective inertia。默认 `CosseratMass` 保留这些项。

## 2. 一致的 shell 重力

本例不添加 `UniformMass`，也不在 frame 上加 `ConstantForceField`。唯一的重力入口是：

```python
root.gravity = [0.0, 0.0, -9.81]
...
shell.addObject("CosseratMass", enableConsistentGravity=True, ...)
```

`CosseratMass` 从 SOFA context 读取 `root.gravity`，并在与惯性矩阵相同的 Gauss 点、面积惯性和 $Z_g$ Jacobian 下组装：

$$
f_g(q)=\sum_gw_gZ_g^Tf_g^{\mathrm{spatial}}.
$$

因此重力与 $M(q)$ 使用相同的连续壳质量分布，不会发生 frame 重力和 shell 重力重复计算。

## 3. 时间积分与阻尼

本例使用：

```python
EulerImplicitSolver(firstOrder=False, rayleighMass=0.02, rayleighStiffness=0.0)
```

`firstOrder=False` 表示二阶动力学更新，而非静态松弛。Rayleigh 阻尼为

$$
D=\alpha M+\beta K,
$$

其中 $\alpha=\texttt{RAYLEIGH\_MASS}$，$\beta=\texttt{RAYLEIGH\_STIFFNESS}$。将两者设为零可观察自由振荡；适度的 $\alpha$ 使系统逐渐收敛到重力平衡构型。

SOFA 的 `EulerImplicitSolver` 每一时间步在当前构型计算力和局部线性化，并进行一次线性求解更新。它不是每步完整 Newton 迭代到静力平衡，因此 $\Delta t$、阻尼和非线性程度会共同影响稳定性。

## 4. 固定端

`base_mo` 和 `FramesMO[0]` 都以高刚度 `RestShapeSpringsForceField` 固定：

```python
stiffness=CLAMP_STIFFNESS
angularStiffness=CLAMP_STIFFNESS
```

两者必须同时约束。`Frames2StrainCosseratMapping` 用 base pose 和相邻 frame 定义首个 section；若二者的平移或旋转边界不一致，首段会出现非物理耦合。

## 5. 练习

1. 把 `RAYLEIGH_MASS` 设为 `0.0`，观察平板在重力平衡附近的振荡。
2. 将 `TIME_STEP` 从 `0.005` 增大到 `0.01`，比较稳定性与速度。
3. 增大 `THICKNESS` 或 `YOUNG_MODULUS`，观察重力挠度减小。
4. 将 `MASS_SCALE` 改为 `2.0`。静态平衡会因重力质量同步放大而基本保持相同，但瞬态惯性和振荡频率会改变。

下一课将专门讨论边界条件、base frame 的角色，以及如何在 shell frame 上施加 SOFA 原生外力和力矩。
