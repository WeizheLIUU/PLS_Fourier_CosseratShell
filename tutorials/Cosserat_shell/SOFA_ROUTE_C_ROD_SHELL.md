# SOFA Cosserat Rod-Shell Route-C 历史归档

> **历史归档说明**：本文记录早期 Route-C 原型，部分 scene 路径、配置名和重力说明已经过时。当前实现的权威文档是
> [`COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md`](COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md)。
> 当前默认本构为 `constitutive_model="six_parameter"`，当前默认重力为
> `consistent_shell_gravity=True`，由 `CosseratMass` 使用与 $M(q)$ 一致的 Gauss 积分装配。
> 不要根据本文旧的 `GRAVITY_TARGET`、Route-C 或独立 zeta 重力开关配置新 scene。

本文档记录当前已经保留的 0 阶 PCS rod-shell 模型：数学形式、残差和切线、质量和惯性项、C++ 实现路径，以及它如何和 SOFA 里的新版 Cosserat rod `Frames2StrainCosseratMapping` 配合。

当前主 scene:

```text
external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/sofa_route_c_cylinder_shell.py
```

公共 scene 配置:

```text
external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/sofa_route_c_shell_common.py
```

当前核心 C++ 组件:

```text
external/Cosserat/src/Cosserat/forcefield/standard/ShellHookeLawForceField.cpp
external/Cosserat/src/Cosserat/mass/CosseratMass.cpp
external/Cosserat/src/Cosserat/forcefield/standard/ShellPointWrenchForceField.cpp
external/Cosserat/src/Cosserat/mapping/ShellGaussPointMapping.inl
external/Cosserat/src/Cosserat/mapping/StrainAssemblyMapping.inl
external/Cosserat/src/Cosserat/mapping/Frames2StrainCosseratMapping.inl
```

## 1. 当前模型的定位

当前模型不是单根 beam 的 `BeamHookeLawForceField`，而是把多根 Cosserat rod 的 section strain 拼成一个 shell 广义坐标，然后在 shell 条带 Gauss 点上计算壳能量。

力学链路是：

```text
Rigid3d rod frames
  -> Frames2StrainCosseratMapping
Vec6d rod section strain
  -> StrainAssemblyMapping
global shell q
  -> ShellHookeLawForceField
  -> CosseratMass
  -> ShellPointWrenchForceField
```

显示链路是：

```text
global shell q
  -> ShellGaussPointMapping
Vec3d shell surface points
  -> OglModel
```

所以 `ShellHookeLawForceField` 和 `CosseratMass` 作用在 shell 的 `Vec6d` strain state 上；SOFA 再通过 mapping 的 `applyJT` 把力传回每根 rod 的 frame。鼠标交互和 `ConstantForceField` 这类 SOFA 外力可以作用在 frame 上，再通过 `Frames2StrainCosseratMapping` 进入 shell 广义坐标。

## 2. 广义坐标

设 rod 数量为

$$
N_r,
$$

每根 rod 的轴向 section 数为

$$
N_s.
$$

当前公共 scene 默认是：

$$
N_r = 6,\qquad N_s = 12.
$$

每根 rod 的每个 section 使用一个常应变向量：

$$
q_{a,k}
=
\xi_{a,k}
=
\begin{bmatrix}
\kappa_{a,k} \\
\Gamma_{a,k}
\end{bmatrix}
\in \mathbb{R}^6,
$$

其中

$$
\kappa_{a,k}\in\mathbb{R}^3
$$

是曲率和扭转分量，

$$
\Gamma_{a,k}\in\mathbb{R}^3
$$

是平移 strain、剪切和伸长分量。

全局 shell 坐标按 rod-major、section-major 拼接：

$$
q =
\begin{bmatrix}
q_{0,0} \\
q_{0,1} \\
\vdots \\
q_{0,N_s-1} \\
q_{1,0} \\
\vdots \\
q_{N_r-1,N_s-1}
\end{bmatrix}
\in \mathbb{R}^{6N_rN_s}.
$$

C++ 里的标量索引是：

$$
\operatorname{idx}(a,k,c)=6(aN_s+k)+c,
\qquad c=0,\ldots,5.
$$

scene 里每根 rod 的初始 section strain 是：

$$
\xi_0 =
\begin{bmatrix}
0 & 0 & 0 & 1 & 0 & 0
\end{bmatrix}^T.
$$

这表示 rod 的切向默认沿局部/全局轴向方向。

## 3. PCS rod 重建

每根 rod 使用 piecewise constant strain。第 \(a\) 根 rod 的第 \(k\) 个 section 长度为

$$
L_k=x_{k+1}-x_k.
$$

section 左端位姿为

$$
g_{a,k}=
\begin{bmatrix}
R_{a,k} & r_{a,k}\\
0 & 1
\end{bmatrix}
\in SE(3).
$$

section 内局部坐标 \(s\in[0,L_k]\) 的位姿为：

$$
g_a(x_k+s)
=
g_{a,k}\exp(s\widehat{\xi}_{a,k}).
$$

其中

$$
\widehat{\xi}
=
\begin{bmatrix}
\widehat{\kappa} & \Gamma \\
0 & 0
\end{bmatrix}.
$$

这部分在 SOFA 里由 `Frames2StrainCosseratMapping` 从 `Rigid3d` frames 反算出 strain，再由 shell 组件在 Gauss 点上重建 rod 状态。`ShellHookeLawForceField.cpp` 中的 `buildExactPointStepCache()` 和 `shellStrain()` 使用这一套 PCS/SE(3) 重建。

## 4. 壳条带几何

相邻两根 rod 构成一个 shell strip。第 \(s\) 个 strip 连接：

$$
(a_0,a_1)=
\begin{cases}
(s,s+1), & s<N_r-1,\\
(N_r-1,0), & \text{closed shell}.
\end{cases}
$$

strip 宽度由参考构型中相邻 rod base 的距离给出：

$$
h_s=\|r_{a_1}^0-r_{a_0}^0\|.
$$

当前支持三类 base geometry：

```text
cylinder
plate
custom
```

它们由 `SHELL_GEOMETRY`、`SHELL_WIDTH`、`RADIUS`、`CUSTOM_BASE_POSITIONS` 控制。圆柱、平板、自定义形状只改变 rod base 的参考位置；核心 strain、能量、质量公式不换。

## 5. 横向插值

在某个 Gauss 点轴向位置 \(x\)，相邻两根 rod 的状态为：

$$
g_0=(R_0,r_0),\qquad g_1=(R_1,r_1).
$$

横向归一化坐标为：

$$
\lambda\in[0,1].
$$

位置采用线性插值：

$$
r_\lambda=(1-\lambda)r_0+\lambda r_1.
$$

旋转采用 \(SO(3)\) 测地线插值：

$$
A=R_0^TR_1,
$$

$$
\theta=\log(A),
$$

$$
S_\lambda=\exp(\lambda\widehat{\theta}),
$$

$$
R_\lambda=R_0S_\lambda.
$$

C++ 对应：

```text
ShellHookeLawForceField.cpp::shellStrain()
ShellGaussPointMapping.inl::apply()
```

这意味着 shell 可视化点和力学 Gauss 点使用同一类横向几何插值；rod 中心线仍保持 PCS rod 的重建方式。

## 6. 壳 strain 定义

每个 Gauss 点的 shell strain 写成两个方向的 Cosserat strain：

$$
\Xi =
\begin{bmatrix}
\xi_1 \\
\xi_2
\end{bmatrix}
\in\mathbb{R}^{12},
$$

其中 \(\xi_1\) 是轴向方向 strain，\(\xi_2\) 是横向 strip 方向 strain。

设左右 rod 的 section strain 为：

$$
\xi_0=
\begin{bmatrix}
\kappa_0\\
\Gamma_0
\end{bmatrix},
\qquad
\xi_1^r=
\begin{bmatrix}
\kappa_1^r\\
\Gamma_1^r
\end{bmatrix}.
$$

为了避免和 shell 的 \(\xi_1\) 混淆，右 rod 的 strain 在这里记作 \(\xi_1^r\)。

横向曲率和平移 strain 为：

$$
\kappa_2=\frac{\theta}{h_s},
$$

$$
\Gamma_2=R_\lambda^T\frac{r_1-r_0}{h_s}.
$$

轴向旋转 strain 使用相对旋转的右雅可比：

$$
\theta_s
=
J_r(\theta)^{-1}
\left(\kappa_1^r-A^T\kappa_0\right).
$$

轴向曲率为：

$$
\kappa_1
=
S_\lambda^T\kappa_0
+
J_r(\lambda\theta)\left(\lambda\theta_s\right).
$$

轴向平移 strain 为：

$$
\Gamma_1
=
R_\lambda^T
\left((1-\lambda)R_0\Gamma_0+\lambda R_1\Gamma_1^r\right).
$$

于是：

$$
\xi_1=
\begin{bmatrix}
\kappa_1\\
\Gamma_1
\end{bmatrix},
\qquad
\xi_2=
\begin{bmatrix}
\kappa_2\\
\Gamma_2
\end{bmatrix},
\qquad
\Xi=
\begin{bmatrix}
\xi_1\\
\xi_2
\end{bmatrix}.
$$

参考应变 \(\Xi_0\) 在 `reinit()` 时由参考构型同样计算得到。也就是说圆柱初始构型、平板初始构型或自定义初始构型本身都是无应力参考构型。

## 7. Hooke shell 能量

当前 shell 弹性能量在每个 Gauss 点写成：

$$
E_g
=
\frac12
\left(\Xi_g-\Xi_{0,g}\right)^T
H
\left(\Xi_g-\Xi_{0,g}\right).
$$

总能量为：

$$
E(q)
=
\sum_g w_g E_g
=
\frac12
\sum_g
w_g
\Delta\Xi_g^T H\Delta\Xi_g,
$$

其中

$$
\Delta\Xi_g=\Xi_g(q)-\Xi_{0,g}.
$$

材料矩阵 \(H\in\mathbb{R}^{12\times 12}\) 由 `makeH()` 构造。代码先构造 membrane、bending、shear、drilling 四部分：

$$
H
=
M_m^TK_mM_m
+
M_b^TK_bM_b
+
M_s^TK_sM_s
+
M_d^TK_dM_d.
$$

其中

$$
G=\frac{E}{2(1+\nu)},
$$

$$
C=\frac{Et}{1-\nu^2},
$$

$$
D=\frac{Et^3}{12(1-\nu^2)}.
$$

membrane stiffness:

$$
K_m
=
C
\begin{bmatrix}
1 & \nu & 0 & 0\\
\nu & 1 & 0 & 0\\
0 & 0 & \frac12(1-\nu) & 0\\
0 & 0 & 0 & \alpha_T\frac12(1-\nu)
\end{bmatrix}.
$$

bending stiffness:

$$
K_b
=
D
\begin{bmatrix}
1 & \nu & 0 & 0\\
\nu & 1 & 0 & 0\\
0 & 0 & \frac12(1-\nu) & 0\\
0 & 0 & 0 & \alpha_T\frac12(1-\nu)
\end{bmatrix}.
$$

shear stiffness:

$$
K_s=\alpha_SGtI_2.
$$

drilling stiffness:

$$
K_d=\alpha_TD(1-\nu)I_2.
$$

这里 \(E\) 是 Young modulus，\(\nu\) 是 Poisson ratio，\(t\) 是 shell thickness，\(\alpha_S\) 是 shear correction，\(\alpha_T\) 是 drilling correction。

当前 scene 里对应：

```python
SHELL_YOUNG_MODULUS = 2.0e5
SHELL_POISSON_RATIO = 0.3
SHELL_THICKNESS = 0.01
SHELL_SHEAR_CORRECTION = 5.0 / 6.0
SHELL_DRILLING_CORRECTION = 1
```

## 8. 当前保留的弹性残差和切线

当前稳定模型在 scene 中开启：

```python
SHELL_ENERGY_GRADIENT_RESIDUAL = True
```

对应 C++ data:

```cpp
useEnergyGradientResidual
```

这个模式下，残差直接由能量对 PCS strain 的一阶导数得到。定义：

$$
S_g=H\Delta\Xi_g,
$$

$$
B_{\mathrm{pcs},g}
=
\frac{\partial\Xi_g}{\partial q}.
$$

则单个 Gauss 点的内力残差为：

$$
R_g
=
w_g B_{\mathrm{pcs},g}^T S_g.
$$

总残差为：

$$
R(q)=\sum_g R_g.
$$

当前隐式切线使用 material Hessian：

$$
K_{\mathrm{mat}}(q)
=
\sum_g
w_g
B_{\mathrm{pcs},g}^T
H
B_{\mathrm{pcs},g}.
$$

这就是 C++ 中当前主要路径：

```text
ShellHookeLawForceField.cpp::addCompactForce()
ShellHookeLawForceField.cpp::addCompactMaterialTangentToBlocks()
```

当前模式下旧的 zeta 几何刚度不会加入：

```cpp
if (needGeometric && !useEnergyGradientResidual)
    addCompactGeometricTangentToBlocks(...);
```

原因是旧的几何刚度是为旧 zeta 残差写的。如果把旧 \(K_{\mathrm{geo}}\) 加到当前能量梯度残差上，会造成残差和切线不一致，容易产生非物理负模态。

完整一致的二阶切线理论上应该是：

$$
K_{\mathrm{exact}}
=
\sum_g
w_g
\left(
B_{\mathrm{pcs},g}^T H B_{\mathrm{pcs},g}
+
\sum_{i=1}^{12}
S_{g,i}
\frac{\partial^2\Xi_{g,i}}{\partial q^2}
\right).
$$

当前模型只保留第一项：

$$
K \approx K_{\mathrm{mat}}.
$$

这不是把物理能量线性化成常数，也不是冻结 \(q=q_0\)。残差仍然使用当前构型的非线性 \(\Xi(q)\)：

$$
R(q)=\sum_g w_g B_{\mathrm{pcs}}(q)^T H(\Xi(q)-\Xi_0).
$$

只是切线没有加入精确的二阶几何 Hessian 项。

## 9. 旧 zeta 弹性路径为什么保留但不用作默认

代码里仍保留旧路径，便于诊断和对比：

```cpp
useEnergyGradientResidual = false
```

旧残差近似是：

$$
R_\zeta
=
B_\zeta^T S.
$$

旧 material tangent 不是纯 zeta，而是混合了 \(B_\zeta\) 和 \(B_{\mathrm{pcs}}\)：

$$
K_{\mathrm{old,mat}}
\sim
B_\zeta^T H B_{\mathrm{pcs}}.
$$

旧几何刚度也是按这条 zeta 路径推导的。这个路径速度快，但残差不严格等于当前能量 \(E(q)\) 的梯度。在一些 twist/moment 测试里会出现假负模态，所以当前运行模型不再采用它。

## 10. 质量矩阵

质量组件是：

```text
CosseratMass
```

对应代码：

```text
external/Cosserat/src/Cosserat/mass/CosseratMass.cpp
```

它使用 zeta 投影质量，而不是对角质量。约定 Gauss 点处 body twist 为：

$$
\eta_g=\zeta_g(q)^T\dot q.
$$

这里 \(\zeta_g\) 的代码矩阵维度是：

$$
\zeta_g\in\mathbb{R}^{n_q\times 6}.
$$

局部 6 维质量惯性矩阵为：

$$
M_6.
$$

则动能为：

$$
T
=
\frac12
\sum_g
w_g
\eta_g^T M_6\eta_g.
$$

代入 \(\eta_g=\zeta_g^T\dot q\)，得到广义质量：

$$
M(q)
=
\sum_g
w_g
\zeta_g M_6\zeta_g^T.
$$

所以：

$$
T=\frac12\dot q^T M(q)\dot q.
$$

`CosseratMass` 当前会随着 \(q\) 更新质量矩阵，不是 frozen mass，也不是 diagonal mass。

scene 中相关参数是：

```python
MASS_DENSITY = 1.0
MASS_THICKNESS = 0.01
MASS_DRILLING_ALPHA = 1
MASS_SCALE = 80.0
```

其中 `MASS_SCALE` 是整体缩放，用来匹配当前 shell 模型的时间尺度和稳定性。它改变动力学质量尺度，因此是物理参数的一部分，不是数值求解器参数。

## 11. zeta 的当前近似

当前质量和外载荷投影里的 \(\zeta\) 使用 Taylor1 传播。

轴向 PCS section 内：

$$
\zeta(x_k+s)
\approx
\text{Taylor1}\left(q_{a,0},\ldots,q_{a,k};s\right).
$$

横向 strip 上：

$$
\zeta_{\mathrm{shell}}
=
(1-\lambda)\zeta_{\mathrm{left}}
+
\lambda\zeta_{\mathrm{right}}.
$$

对应函数包括：

```text
CosseratMass.cpp::zetaTaylor1LocalAtX()
CosseratMass.cpp::zetaTaylor1RodAtX()
CosseratMass.cpp::zetaTaylor1DirectionalLocalAtX()
ShellPointWrenchForceField.cpp::zetaTaylor1LocalAtX()
```

也就是说：当前弹性残差使用 \(B_{\mathrm{pcs}}\) 以保证能量梯度一致；质量、重力、点载荷和对流惯性仍使用 zeta 投影，因为这些项本质上是从空间/body wrench 或 body twist 投影到广义坐标。

## 12. 对流惯性项

当前模型可以开启：

```python
CONVECTIVE_INERTIA = True
CONVECTIVE_ZDOT = True
CONVECTIVE_AD = True
```

连续形式可以理解为：

$$
\eta=\zeta(q)^T\dot q.
$$

时间导数中包含：

$$
\dot\eta
=
\zeta^T\ddot q
+
\dot\zeta^T\dot q.
$$

因此 zeta 变化带来的惯性项为：

$$
c_Z
=
\sum_g
w_g
\zeta_g
M_6
\left(\dot\zeta_g^T\dot q\right).
$$

Lie algebra 的 body twist 还带来：

$$
c_{\mathrm{ad}}
=
-
\sum_g
w_g
\zeta_g
\operatorname{ad}_{\eta_g}^T
M_6\eta_g.
$$

代码中正向诊断量是：

$$
c(q,\dot q)=c_Z+c_{\mathrm{ad}}.
$$

在 SOFA `addForce()` 里它作为惯性项移到右端力里，所以代码执行：

```cpp
force -= convective;
```

也就是说当前动力学形式可以写成：

$$
M(q)\ddot q
+
c(q,\dot q)
+
D\dot q
+
R_{\mathrm{elastic}}(q)
=
F_{\mathrm{ext}}.
$$

其中 \(D\dot q\) 主要来自 SOFA `EulerImplicitSolver` 的 Rayleigh damping。

## 13. 重力

scene 里有两个重力通道：

```python
GRAVITY_TARGET = "sofa_frame"  # options: "cosserat", "sofa_frame", "both"
```

当使用 `cosserat` 时，`CosseratMass` 把分布重力通过 zeta 投影到 shell q：

$$
F_g
=
\sum_g
w_g
\zeta_g f_{g,\mathrm{body}}.
$$

当使用 `sofa_frame` 时，root gravity 作用在 SOFA frame/mass 系统上，再通过已有 mapping 进入 rod/shell 体系。当前公共 scene 默认是：

```python
GRAVITY_ENABLED = True
GRAVITY_TARGET = "sofa_frame"
GRAVITY = [0.0, 0.0, -40]
```

如果要验证纯 Cosserat zeta 重力，可以改成：

```python
GRAVITY_TARGET = "cosserat"
```

如果两个都开：

```python
GRAVITY_TARGET = "both"
```

那就是两个重力通道同时生效，不适合做单项验证。

## 14. 外力和 moment

当前 shell 点载荷组件是：

```text
ShellPointWrenchForceField
```

它把指定的 force/moment 作为 wrench 投影到 shell q。scene 中相关设置：

```python
LOAD_FORCE = [...]
LOAD_MOMENT = [...]
LOAD_TARGET = "shell"
LOAD_MOMENT_APPLICATION = "frame_moment"
LOAD_FRAME = "base"
LOAD_MODE = "constant"
LOAD_WRENCH_IS_TOTAL = True
```

当 `LOAD_TARGET = "shell"` 时，使用 `ShellPointWrenchForceField`。当 `LOAD_TARGET` 指向 `frame` 且 `FRAME_LOAD_BACKEND = "mapping"` 时，scene 使用 SOFA 原生 `ConstantForceField<Rigid3d>` 作用在 rod frame 上，再通过 mapping 传到 strain。

当前推荐用 frame 外力做交互测试，因为它和 SOFA 鼠标交互是同一条 frame/mapping 机制。shell wrench 更适合做公式诊断和固定载荷回归测试。

## 15. SOFA 求解结构

当前 scene 使用：

```text
FreeMotionAnimationLoop
NNCGConstraintSolver
EulerImplicitSolver
EigenSparseLU
GenericConstraintCorrection
```

scene 片段：

```python
root.addObject("FreeMotionAnimationLoop")
root.addObject("NNCGConstraintSolver", tolerance=1e-6, maxIterations=500)

solver.addObject(
    "EulerImplicitSolver",
    firstOrder=FIRST_ORDER_RELAXATION,
    rayleighMass=RAYLEIGH_MASS,
    rayleighStiffness=RAYLEIGH_STIFFNESS,
)
solver.addObject("EigenSparseLU", template="CompressedRowSparseMatrixd")
solver.addObject("GenericConstraintCorrection")
```

当前我们不再通过切换 CG/SVD 或 solver preset 来解决模型问题。LU 是当前主要路径。

`FIRST_ORDER_RELAXATION = False` 表示二阶动力学；如果改成 `True`，行为更像静态/阻尼松弛，会更快停住，但不再是同样的动力学响应。

## 16. 并行和缓存

当前 shell 和 mass 都支持 Gauss 点并行装配：

```python
PARALLEL_SHELL_ASSEMBLY = True
PARALLEL_MASS_ASSEMBLY = True
PARALLEL_ASSEMBLY_THREADS = 8
PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS = 64
```

含义是：Gauss 点数量达到阈值后，把 Gauss 点区间拆成多个 task，每个 task 装配自己的局部 force/tangent/mass，然后归并。

Gauss 点总数大致是：

$$
N_g = N_{\mathrm{strip}}N_sN_{g,x}N_{g,\lambda}.
$$

当前每个 section/strip 上使用两个轴向 Gauss 点和两个横向 Gauss 点，所以：

$$
N_g \approx N_{\mathrm{strip}}N_s\cdot 4.
$$

例如 \(N_r=6,N_s=12\) 且 closed shell 时：

$$
N_g=6\cdot 12\cdot 4=288.
$$

这时 `PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS = 64` 会启用并行。若 section 更少，阈值太低可能造成线程开销大于收益；若 section 更多，可以保持 64 或略增。

## 17. 可视化和交互

shell 表面由：

```text
ShellGaussPointMapping
```

从 shell q 映射到 `Vec3d` 点云，再交给 `OglModel` 显示。它只是可视化 mapping，不承载主要力学 DOF。

真正可交互的是 rod frame：

```text
MechanicalObject<Rigid3d>
```

通过：

```text
Frames2StrainCosseratMapping
```

和 shell q 建立力学耦合。鼠标交互时，应尽量选 rod frame/rod centerline，而不是 shell visual surface。visual 点即使能被显示，也不一定是可施加力的力学点。

相关显示参数：

```python
SHOW_RIGID_FRAMES = True
SHOW_ROD_CENTERLINES = True
RIGID_FRAME_SCALE = 0.008
ROD_VISUAL_LINE_WIDTH = 0.01
SAMPLES_PER_STRIP = 2
SAMPLES_PER_SECTION = 2
```

这些参数只改变显示密度和显示尺寸，不改变力学公式。

## 18. 代码实现地图

弹性内力、能量、切线：

```text
ShellHookeLawForceField.h
ShellHookeLawForceField.cpp
```

关键函数：

```text
makeH()
shellStrain()
jacobianXiAnalyticCompact()
addCompactForce()
addCompactMaterialTangentToBlocks()
addForce()
addDForce()
addKToMatrix()
getPotentialEnergy()
```

质量、重力、对流惯性：

```text
CosseratMass.h
CosseratMass.cpp
```

关键函数：

```text
assembleMassCached()
addMDx()
accFromF()
assembleGravityCached()
assembleConvectiveInertia()
zetaTaylor1LocalAtX()
zetaTaylor1RodAtX()
zetaTaylor1DirectionalLocalAtX()
```

点力和 moment：

```text
ShellPointWrenchForceField.h
ShellPointWrenchForceField.cpp
```

多 rod strain 拼接：

```text
StrainAssemblyMapping.h
StrainAssemblyMapping.inl
```

新版 rod frame 到 strain：

```text
Frames2StrainCosseratMapping.h
Frames2StrainCosseratMapping.inl
```

shell surface 显示：

```text
ShellGaussPointMapping.h
ShellGaussPointMapping.inl
```

组件注册：

```text
external/Cosserat/src/Cosserat/initCosserat.cpp
```

## 19. 如何运行

先构建 Cosserat plugin：

```bash
cmake --build build --target Cosserat -j 8
```

运行当前圆柱 shell scene：

```bash
./build/bin/runSofa external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/sofa_route_c_cylinder_shell.py
```

如果 `runSofa` 不在这个路径，用你本机 SOFA build 目录下实际的 `runSofa`。

常用调参位置：

```text
external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/sofa_route_c_shell_common.py
```

关键参数：

```python
N_RODS = 6
N_SECTIONS = 12
TIME_STEP = 0.01
FIRST_ORDER_RELAXATION = False
RAYLEIGH_MASS = 0.05
RAYLEIGH_STIFFNESS = 0.05
SHELL_ENERGY_GRADIENT_RESIDUAL = True
CONVECTIVE_INERTIA = True
CONVECTIVE_ZDOT = True
CONVECTIVE_AD = True
```

## 20. 如何验证

基础公式诊断：

```bash
python external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/validate_sofa_route_c_diagnostics.py
```

这个脚本用于比较 SOFA C++ 和 Python 原型中的 force/tangent/energy/mass/gravity/convective/point wrench 数值。注意：它默认仍可覆盖旧诊断路径，具体要看脚本里是否显式设置 `useEnergyGradientResidual`。验证当前 scene 的运行稳定性，最好直接跑 scene 的长步数测试或在 `runSofa` 里观察。

twist/moment 模态诊断：

```bash
python external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/diagnose_twist_modes.py
```

需要检查的量：

```text
lowest eigenvalues
finite-difference energy curvature
residual-energy directional consistency
center drift
max |q|
ms/step
```

当前已经验证过的稳定方向是：开启 `SHELL_ENERGY_GRADIENT_RESIDUAL=True` 后，moment 测试中旧路径出现的假负刚度模态明显减少，长时间接近平衡时不再出现旧 zeta 弹性路径那种残差/能量不一致导致的突然漂移。

## 21. 当前模型的边界

当前模型保留的是运行效果较好的版本，但它仍有明确边界：

1. 弹性残差是当前构型非线性的能量梯度：

$$
R(q)=\sum_g w_g B_{\mathrm{pcs}}(q)^T H(\Xi(q)-\Xi_0).
$$

2. 弹性切线目前是 material tangent：

$$
K(q)=\sum_g w_g B_{\mathrm{pcs}}(q)^T H B_{\mathrm{pcs}}(q).
$$

3. 完整二阶几何 Hessian：

$$
\sum_g w_g\sum_i S_i\frac{\partial^2\Xi_i}{\partial q^2}
$$

当前没有实现。

4. 质量、重力、外力和对流惯性仍使用 zeta Taylor1 投影。
5. 当前稳定性主要来自残差和能量一致，而不是 solver trick、mass floor、diagonal mass、CG 或冻结线性模型。
6. `Frames2StrainCosseratMapping` 的 Jacobian 必须随当前构型每步重算；不能使用 `areJacobiansConstant=True` 冻结 mapping Jacobian，否则隐式矩阵不再对应当前构型，大变形和生长场景中容易导致 LU 矩阵数值失效。
7. 如果遇到极大扭转、极大拉伸或非常大的瞬时交互力，仍可能需要更完整的一致二阶切线、载荷步控制或更细 section 才能继续提高鲁棒性。

## 22. 当前推荐配置

当前推荐保留：

```python
SHELL_ENERGY_GRADIENT_RESIDUAL = True
FIRST_ORDER_RELAXATION = False
CONVECTIVE_INERTIA = True
CONVECTIVE_ZDOT = True
CONVECTIVE_AD = True
PARALLEL_SHELL_ASSEMBLY = True
PARALLEL_MASS_ASSEMBLY = True
```

当前不推荐回到：

```python
SHELL_ENERGY_GRADIENT_RESIDUAL = False
```

除非只是为了和旧 Python/zeta 诊断做数值对照。

当前也不建议为了稳定性改成 diagonal mass、mass floor、material-only fake preset 或 CG solver 路径，因为这些会改变当前希望保留的动力学模型或求解结构。

## 23. SOFA 中的动力学平衡方程

当前模型的自由度是 rod/shell 的 strain 坐标：

$$
q =
\begin{bmatrix}
\xi_0\\
\xi_1\\
\cdots\\
\xi_{n-1}
\end{bmatrix},
\qquad
\xi_i =
\begin{bmatrix}
\kappa_x & \kappa_y & \kappa_z & \epsilon_x & \epsilon_y & \epsilon_z
\end{bmatrix}^T.
$$

其中前三个分量是角 strain，后三个分量是平移 strain。动力学残差可以写成：

$$
\mathcal{R}_{dyn}(q,\dot q,\ddot q)
=
M(q)\ddot q
+ c(q,\dot q)
+ D(q,\dot q)\dot q
+ R_{el}(q)
- f_{ext}(q,t)
=0.
$$

这里：

$$
M(q)\ddot q
$$

是惯性项，

$$
c(q,\dot q)
$$

是由构型相关质量矩阵带来的 convective / Coriolis-like 项，

$$
D(q,\dot q)\dot q
$$

是阻尼项，当前主要交给 SOFA 的 Rayleigh damping 或 solver 机制处理，

$$
R_{el}(q)
=
\frac{\partial E_{el}}{\partial q}
$$

是弹性能量梯度，也就是内力残差，

$$
f_{ext}
$$

是重力、鼠标交互、外部力、约束反力等外力。

SOFA 里的 `ForceField::addForce` 不是直接加残差，而是给右端力向量加力。因此当前代码采用的符号是：

$$
f_{sofa}
=
f_{ext}
- R_{el}(q)
- c(q,\dot q)
- D(q,\dot q)\dot q.
$$

然后 SOFA 的质量模块负责求解：

$$
M(q)\ddot q = f_{sofa}.
$$

所以从残差形式看：

$$
M(q)\ddot q
+ R_{el}(q)
+ c(q,\dot q)
+ D(q,\dot q)\dot q
- f_{ext}
=0.
$$

这和 `addForce` 里的符号是一致的：弹性内力和 convective 惯性都是负号加入 SOFA force vector。

## 24. `ShellHookeLawForceField` 的能量、内力和切线

当前 shell elastic energy 在 Gauss 点上积分：

$$
E_{el}(q)
=
\frac12
\sum_g
w_g
\Delta\Xi_g(q)^T
H_g
\Delta\Xi_g(q),
$$

其中：

$$
\Delta\Xi_g(q)
=
\Xi_g(q)-\Xi_{g,0},
$$

$$
H_g
$$

是 shell material stiffness，包含 stretching、bending、shear、twist 等材料刚度。

当前推荐路径 `SHELL_ENERGY_GRADIENT_RESIDUAL=True` 使用能量梯度作为残差：

$$
R_{el}(q)
=
\frac{\partial E_{el}}{\partial q}
=
\sum_g
w_g
B_g(q)^T
H_g
\Delta\Xi_g(q),
$$

其中：

$$
B_g(q)
=
\frac{\partial \Xi_g(q)}{\partial q}.
$$

在 C++ 的 `addForce` 里，SOFA 需要的是力，不是残差，所以写入：

$$
f
\mathrel{+}=
-R_{el}(q).
$$

对应代码逻辑是：

```cpp
vec6ToDerivSubtract(f[i], fi, 1.0);
```

这里 `fi` 是对应自由度上的弹性残差块。

当前切线使用 material tangent：

$$
K_{mat}(q)
=
\sum_g
w_g
B_g(q)^T
H_g
B_g(q).
$$

严格的完整 Hessian 应该是：

$$
K_{full}(q)
=
\frac{\partial R_{el}}{\partial q}
=
\sum_g
w_g
B_g^T H_g B_g
+
\sum_g
w_g
\sum_a
\left(H_g\Delta\Xi_g\right)_a
\frac{\partial^2 \Xi_{g,a}}{\partial q^2}.
$$

第二项就是几何刚度 / geometric Hessian：

$$
K_{geo}(q)
=
\sum_g
w_g
\sum_a
\left(H_g\Delta\Xi_g\right)_a
\frac{\partial^2 \Xi_{g,a}}{\partial q^2}.
$$

当前稳定版本保留的是：

$$
K(q)\approx K_{mat}(q),
$$

也就是残差是非线性完整能量梯度，但切线只使用一阶 material 部分。这样不会改变 `addForce` 里的物理内力，只影响 Newton/implicit 求解时使用的线性化矩阵。

这里需要特别区分“残差线性化”和“切线线性化”。

当前推荐模型不是把残差线性化成：

$$
R_{lin}(q;q_0)
=
R(q_0)
+
K(q_0)(q-q_0),
$$

也不是在参考构型附近直接使用：

$$
R_{lin}(q)
=
K(q_0)(q-q_0).
$$

如果这样做，内力会变成冻结在 \(q_0\) 附近的线性弹簧模型，大变形时能量和几何都会明显改变。

当前实际做的是：

$$
R_{el}(q)
=
\sum_g
w_g
B_g(q)^T
H_g
\Delta\Xi_g(q),
$$

其中：

$$
B_g(q)
=
\frac{\partial \Xi_g(q)}{\partial q},
\qquad
\Delta\Xi_g(q)
=
\Xi_g(q)-\Xi_{g,0}.
$$

也就是说，`addForce` 每一步都用当前构型 \(q\) 重新计算：

$$
\Xi_g(q),
\qquad
B_g(q),
\qquad
\Delta\Xi_g(q),
$$

所以残差仍然是非线性的当前构型残差。

被近似的是这个残差的导数。完整导数应该是：

$$
\frac{\partial R_{el}}{\partial q}
=
\sum_g
w_g
B_g(q)^T H_g B_g(q)
+
\sum_g
w_g
\sum_a
\left(H_g\Delta\Xi_g(q)\right)_a
\frac{\partial^2\Xi_{g,a}(q)}{\partial q^2}.
$$

当前一阶切线只保留第一项：

$$
K_{1st}(q)
=
\sum_g
w_g
B_g(q)^T H_g B_g(q),
$$

丢掉二阶几何 Hessian：

$$
K_{geo}(q)
=
\sum_g
w_g
\sum_a
\left(H_g\Delta\Xi_g(q)\right)_a
\frac{\partial^2\Xi_{g,a}(q)}{\partial q^2}.
$$

所以当前模型可以概括为：

$$
\boxed{
\text{residual is nonlinear, tangent is first-order/material approximation}
}
$$

也就是：

$$
\boxed{
R(q)\ \text{不冻结、不线性化；}
\qquad
K(q)\approx K_{1st}(q)
}
$$

这也是为什么它比完整二阶 Hessian 便宜，同时又不是纯线性模型。

SOFA 的 `addDForce` 计算：

$$
\delta f
=
-k_{factor} K(q)\delta q.
$$

对应代码逻辑是：

```cpp
df += -kFactor * K * dx;
```

`addKToMatrix` 加入全局矩阵时也是同一个符号：

$$
A
\mathrel{+}=
-k_{factor} K(q).
$$

`CACHE_TANGENT_ON_FORCE=True` 的含义是：如果同一步里 `addForce` 已经组装过切线，那么 `addDForce` 或 `addKToMatrix` 可以复用这个切线缓存，避免重复计算。它不改变公式，只改变计算顺序和速度。

## 25. `CosseratMass` 的质量矩阵、eta 和 convective 项

每个 Gauss 点处，局部 twist velocity 写成：

$$
\eta_g
=
\zeta_g(q)^T \dot q.
$$

其中：

$$
\eta_g =
\begin{bmatrix}
\omega_g\\
v_g
\end{bmatrix}
\in \mathbb{R}^6,
$$

$$
\zeta_g(q)
$$

是从 strain velocity 到 Gauss 点 body velocity 的投影矩阵。这里的 zeta 是当前 mass / inertia 模块使用的核心中间量。

局部 6x6 惯性矩阵写成：

$$
\mathcal{M}_6
=
\begin{bmatrix}
J_x & 0 & 0 & 0 & 0 & 0\\
0 & J_y & 0 & 0 & 0 & 0\\
0 & 0 & J_z & 0 & 0 & 0\\
0 & 0 & 0 & m & 0 & 0\\
0 & 0 & 0 & 0 & m & 0\\
0 & 0 & 0 & 0 & 0 & m
\end{bmatrix}.
$$

对于当前 shell-thickness 近似，代码中等价于：

$$
m=\rho h,
\qquad
J \sim \frac{\rho h^3}{12},
$$

然后根据 drilling 方向做一个系数缩放。

全局质量矩阵为：

$$
M(q)
=
\sum_g
w_g
\zeta_g(q)
\mathcal{M}_6
\zeta_g(q)^T.
$$

所以 `addMDx` 做的是：

$$
y
\mathrel{+}=
\alpha M(q)x.
$$

`addMToMatrix` 做的是：

$$
A
\mathrel{+}=
m_{factor}M(q).
$$

`accFromF` 做的是：

$$
\ddot q
=
M(q)^{-1}f.
$$

由于质量矩阵依赖构型，完整惯性不只是：

$$
M(q)\ddot q.
$$

还需要 convective / Coriolis-like 项。当前代码里写成：

$$
c(q,\dot q)
=
c_{\dot\zeta}(q,\dot q)
+
c_{ad}(q,\dot q).
$$

第一部分来自 zeta 随时间变化：

$$
c_{\dot\zeta}
=
\sum_g
w_g
\zeta_g
\mathcal{M}_6
\dot\zeta_g^T
\dot q.
$$

第二部分来自 SE(3) body velocity 的伴随项：

$$
c_{ad}
=
-
\sum_g
w_g
\zeta_g
\operatorname{ad}_{\eta_g}^T
\mathcal{M}_6
\eta_g.
$$

其中：

$$
\eta_g = \zeta_g^T\dot q.
$$

因此：

$$
c(q,\dot q)
=
\sum_g
w_g
\zeta_g
\left(
\mathcal{M}_6\dot\zeta_g^T\dot q
-
\operatorname{ad}_{\eta_g}^T\mathcal{M}_6\eta_g
\right).
$$

在 SOFA `addForce` 里，这个量按惯性残差的符号加入：

$$
f
\mathrel{+}=
-c(q,\dot q).
$$

所以开启：

```python
CONVECTIVE_INERTIA = True
CONVECTIVE_ZDOT = True
CONVECTIVE_AD = True
```

时，残差中包含：

$$
M(q)\ddot q + c(q,\dot q).
$$

关闭 `CONVECTIVE_INERTIA` 时，相当于残差里不再计算：

$$
c(q,\dot q).
$$

但质量矩阵：

$$
M(q)
=
\sum_g w_g\zeta_g\mathcal{M}_6\zeta_g^T
$$

仍然保留。

## 26. SOFA mapping 的 `apply`、`applyJ`、`applyJT`

SOFA mapping 的数学形式是：

$$
y = \varphi(x).
$$

其中 `x` 是 parent mechanical state，`y` 是 child mechanical state。

`apply` 计算位置映射：

$$
y = \varphi(x).
$$

`applyJ` 计算速度或微分映射：

$$
\delta y
=
J_\varphi(x)\delta x,
\qquad
J_\varphi(x)
=
\frac{\partial \varphi}{\partial x}.
$$

`applyJT` 计算力的反向传递：

$$
f_x
\mathrel{+}=
J_\varphi(x)^T f_y.
$$

这是虚功一致性：

$$
\delta W
=
f_y^T\delta y
=
f_y^T J_\varphi\delta x
=
\left(J_\varphi^T f_y\right)^T\delta x.
$$

因此如果 shell forcefield 在 strain 坐标上给出力：

$$
f_q,
$$

mapping 会把它传回 frame：

$$
f_{frame}
\mathrel{+}=
J_{frame\rightarrow strain}^T f_q.
$$

这就是为什么 frame 上的鼠标交互、外力、约束可以和 strain-space shell forcefield 耦合。

`applyDJT` 对应 mapping 自身的二阶几何项：

$$
\delta\left(J_\varphi^T f_y\right)
=
J_\varphi^T\delta f_y
+
\left(\frac{\partial J_\varphi^T}{\partial x}\delta x\right)f_y.
$$

第二项是 mapping geometric stiffness：

$$
K_{map,geo}\delta x
=
\left(\frac{\partial J_\varphi^T}{\partial x}\delta x\right)f_y.
$$

当前相关 mapping 主要提供 `apply`、`applyJ`、`applyJT`，没有把完整 `applyDJT` 二阶项作为主要稳定来源。因此当前稳定性主要依赖 forcefield 的能量梯度一致性和 solver 的隐式积分，而不是 mapping 的完整二阶 Hessian。

## 27. `Frames2StrainCosseratMapping` 的公式

这个 mapping 的作用是从一串 Cosserat frame 计算每个 section 的 strain。设相邻两个 frame 是：

$$
g_i\in SE(3),
\qquad
g_{i+1}\in SE(3).
$$

section 长度是：

$$
\Delta s_i.
$$

相对位姿为：

$$
g_{rel,i}
=
g_i^{-1}g_{i+1}.
$$

离散 Cosserat strain 定义为：

$$
\xi_i
=
\frac{1}{\Delta s_i}
\log\left(g_i^{-1}g_{i+1}\right).
$$

也就是：

$$
\exp(\Delta s_i\xi_i)
=
g_i^{-1}g_{i+1}.
$$

这就是 `apply` 的核心公式。

对速度线性化时，记：

$$
\Omega_i
=
\Delta s_i\xi_i
=
\log(g_i^{-1}g_{i+1}).
$$

frame 的局部 twist velocity 记为：

$$
\eta_i,
\qquad
\eta_{i+1}.
$$

代码中先把 SOFA 的 global rigid velocity 投影到局部 frame：

$$
\eta_i
=
P(g_i)^T v_i^{global},
\qquad
\eta_{i+1}
=
P(g_{i+1})^T v_{i+1}^{global}.
$$

这里：

$$
P(g)
$$

是由 frame rotation 生成的 6x6 投影矩阵。

`Frames2StrainCosseratMapping::applyJ` 使用：

$$
\dot\xi_i
=
J_i^{left}\eta_i
+
J_i^{right}\eta_{i+1}.
$$

其中代码里的形式是：

$$
J_i^{right}
=
\frac{1}{\Delta s_i}
\operatorname{dexp}^{-1}_{-\Omega_i},
$$

$$
J_i^{left}
=
-
\frac{1}{\Delta s_i}
\operatorname{dexp}^{-1}_{-\Omega_i}
\operatorname{Ad}_{\exp(-\Omega_i)}.
$$

这里：

$$
\operatorname{dexp}^{-1}_{\Omega}
$$

是 Lie group 指数映射的 inverse tangent operator，代码里对应：

```cpp
computeInverseTangentOperator(-Omega)
```

而：

$$
\operatorname{Ad}_{g}
$$

是 SE(3) adjoint matrix，代码里对应：

```cpp
AdSE3(exp(-Omega))
```

所以 `applyJ` 的矩阵形式是：

$$
\delta\xi_i
=
J_i^{left}\delta x_i
+
J_i^{right}\delta x_{i+1}.
$$

`applyJT` 则按虚功转置传力。若 section strain 上有力：

$$
\lambda_i,
$$

那么相邻两个 frame 得到：

$$
f_i^{local}
\mathrel{+}=
\left(J_i^{left}\right)^T\lambda_i,
$$

$$
f_{i+1}^{local}
\mathrel{+}=
\left(J_i^{right}\right)^T\lambda_i.
$$

再从 local force 转回 SOFA global rigid force：

$$
f_i^{global}
\mathrel{+}=
P(g_i) f_i^{local},
$$

$$
f_{i+1}^{global}
\mathrel{+}=
P(g_{i+1}) f_{i+1}^{local}.
$$

这就是 shell strain forcefield 能够把力反馈到 rod frame 的原因。

## 28. `StrainAssemblyMapping`、`Strain2RigidCosseratMapping` 和 `DiscreteCosseratMapping`

### 28.1 `StrainAssemblyMapping`

这个 mapping 只是把多根 rod 的 strain 坐标拼成一个 shell 坐标。设第 \(r\) 根 rod 的 strain 是：

$$
q^{(r)}
=
\begin{bmatrix}
\xi^{(r)}_0\\
\xi^{(r)}_1\\
\cdots
\end{bmatrix}.
$$

全局 shell strain 是：

$$
q
=
A
\begin{bmatrix}
q^{(0)}\\
q^{(1)}\\
\cdots\\
q^{(N_r-1)}
\end{bmatrix}.
$$

这里 \(A\) 本质上是一个选择/拼接矩阵，没有改变物理量，只是重新排列自由度。

`applyJ` 是：

$$
\delta q
=
A
\begin{bmatrix}
\delta q^{(0)}\\
\delta q^{(1)}\\
\cdots
\end{bmatrix}.
$$

`applyJT` 是：

$$
\begin{bmatrix}
f^{(0)}\\
f^{(1)}\\
\cdots
\end{bmatrix}
\mathrel{+}=
A^T f_q.
$$

所以 shell forcefield 算出来的全局 strain force 会被拆回每根 rod。

### 28.2 `Strain2RigidCosseratMapping`

这个 mapping 是从 strain 积分得到 frame。对于一个 section：

$$
g_{i+1}
=
g_i
\exp(\Delta s_i\xi_i).
$$

section 内部任意位置 \(s\in[0,\Delta s_i]\) 的 frame 是：

$$
g_i(s)
=
g_i
\exp(s\xi_i).
$$

所以它和 `Frames2StrainCosseratMapping` 是反方向：

$$
\text{Strain2Rigid:}\quad
\xi_i \rightarrow g_i,g_{i+1},
$$

$$
\text{Frames2Strain:}\quad
g_i,g_{i+1}\rightarrow \xi_i.
$$

它的 `applyJ` 是对：

$$
g_{i+1}(q)
=
g_i(q)\exp(\Delta s_i\xi_i)
$$

做一阶微分：

$$
\delta g
=
J_{strain\rightarrow frame}\delta q.
$$

它的 `applyJT` 是：

$$
f_q
\mathrel{+}=
J_{strain\rightarrow frame}^T f_{frame}.
$$

如果外力直接施加在 frame 上，`applyJT` 会把它转成 strain 坐标上的广义力。

### 28.3 `DiscreteCosseratMapping`

`DiscreteCosseratMapping` 也是 strain 到 frame 的离散积分映射，核心思想仍然是：

$$
g_{i+1}
=
g_i
\exp(\Delta s_i\xi_i).
$$

它更偏旧版离散 Cosserat rod 的组织方式。当前这套 shell-coupled scene 更重要的是：

$$
\text{frame interaction}
\xrightarrow{\text{Frames2Strain}}
\text{strain state}
\xrightarrow{\text{ShellHookeLawForceField / CosseratMass}}
\text{shell force and inertia}
\xrightarrow{\text{applyJT}}
\text{frame force}.
$$

因此，如果要让鼠标、外力、约束在 frame 上生效，关键不是 visual point，而是 frame mechanical object 和 `Frames2StrainCosseratMapping` 的 `applyJ/applyJT` 链路必须完整。

## 29. base free 时真正要改的是什么

这个结论很重要：`base free` 不是改 shell strain 定义，也不是在 shell forcefield 里随意补一个 base force。要改的是从广义坐标到 rod 构型的映射。

fixed base 时，第 \(a\) 根 rod 的构型写成：

$$
g_a(X)
=
g_{a,0}^{ref}F_a(X;q_a),
$$

其中：

$$
F_a(X;q_a)
=
\mathcal{P}\exp
\left(
\int_0^X
\widehat{\xi_a^r(\sigma)}
\,d\sigma
\right).
$$

PCS section 内：

$$
F_a(x_k+s;q_a)
=
\prod_{m=0}^{k-1}
\exp(L_m\widehat{\xi}_{a,m})
\exp(s\widehat{\xi}_{a,k}).
$$

如果 base 自由，base pose 本身必须成为自由变量：

$$
G_a\in SE(3).
$$

于是：

$$
\boxed{
g_a(X)
=
G_aF_a(X;q_a).
}
$$

固定 base 只是特殊情况：

$$
G_a=g_{a,0}^{ref}.
$$

广义坐标也从 strain-only：

$$
q=(q_0,q_1,\ldots)
$$

变成：

$$
\boxed{
Q=(G_0,G_1,\ldots,G_{N_r-1},q_0,q_1,\ldots,q_{N_r-1}).
}
$$

对 \(SE(3)\) base 变量不能用普通加法扰动，而应使用右扰动：

$$
\delta G_a
=
G_a\widehat{\beta_a},
\qquad
\beta_a
=
(G_a^{-1}\delta G_a)^\vee.
$$

因此：

$$
\boxed{
\delta Q
=
\begin{bmatrix}
\beta_0\\
\beta_1\\
\vdots\\
\delta q
\end{bmatrix}.
}
$$

对 rod 右平凡化虚位移：

$$
\widehat{\zeta_a(X)}
=
g_a(X)^{-1}\delta g_a(X).
$$

由 \(g_a(X)=G_aF_a(X)\) 得：

$$
g_a^{-1}\delta g_a
=
F_a^{-1}(G_a^{-1}\delta G_a)F_a
+
F_a^{-1}\delta F_a.
$$

所以：

$$
\boxed{
\zeta_a(X)
=
\operatorname{Ad}_{F_a(X)^{-1}}\beta_a
+
\zeta_a^{strain}(X).
}
$$

fixed base 时：

$$
\beta_a=0,
\qquad
\zeta_a(0)=0.
$$

free base 时：

$$
\boxed{
\zeta_a(0)=\beta_a.
}
$$

也就是说，rod 虚位移 ODE 本身不变：

$$
\frac{\partial \zeta_a}{\partial X}
=
\delta\xi_a^r
-
\operatorname{ad}_{\xi_a^r}\zeta_a,
$$

变的是初值。

对单个 PCS section，若：

$$
\xi_a^r=\xi_a,
\qquad
\delta\xi_a^r=\delta\xi_a
$$

为常量，则：

$$
\boxed{
\zeta_a(X)
=
\exp(-X\operatorname{ad}_{\xi_a})\beta_a
+
XJ_r^{SE(3)}(X\xi_a)\delta\xi_a.
}
$$

Taylor1 下：

$$
\boxed{
\zeta_a(X)
\approx
(I-X\operatorname{ad}_{\xi_a})\beta_a
+
X\delta\xi_a
-
\frac{X^2}{2}\operatorname{ad}_{\xi_a}\delta\xi_a.
}
$$

因此，free base 后并不是把旧的 \(q\) 模型简单松开，而是多了 base contribution：

$$
\boxed{
\zeta_a^{base}(X)
=
\operatorname{Ad}_{F_a(X)^{-1}}\beta_a.
}
$$

### shell strain 仍然不变

相邻两根 rod 的横向插值仍然是：

$$
r_\lambda
=
(1-\lambda)r_0+\lambda r_1,
$$

$$
A=R_0^TR_1,
\qquad
\theta=\log A,
$$

$$
R_\lambda
=
R_0\exp(\lambda\widehat{\theta}).
$$

所以：

$$
g_\lambda
=
\begin{bmatrix}
R_\lambda&r_\lambda\\
0&1
\end{bmatrix}.
$$

shell strain 定义仍然是：

$$
\boxed{
\xi_1
=
\left(
g_\lambda^{-1}
\frac{\partial g_\lambda}{\partial X^1}
\right)^\vee,
\qquad
\xi_2
=
\left(
g_\lambda^{-1}
\frac{\partial g_\lambda}{\partial X^2}
\right)^\vee.
}
$$

区别只是：

$$
\Xi_g(q)
\quad\longrightarrow\quad
\Xi_g(G_0,G_1,q_0,q_1).
$$

能量仍然是：

$$
\boxed{
E(Q)
=
\frac12
\sum_g
w_g
\Delta\Xi_g(Q)^T
H
\Delta\Xi_g(Q).
}
$$

其中参考 strain 必须由参考构型 \(Q_0\) 计算：

$$
\Xi_{0,g}
=
\Xi_g(Q_0),
\qquad
Q=Q_0
\Rightarrow
\Delta\Xi_g=0.
$$

### residual 和 tangent 的扩展形式

free base 后：

$$
\delta\Xi_g
=
B_{\beta,g}\beta
+
B_{q,g}\delta q.
$$

记：

$$
\boxed{
B_{Q,g}
=
\begin{bmatrix}
B_{\beta,g} & B_{q,g}
\end{bmatrix}.
}
$$

则弹性残差为：

$$
\boxed{
R_Q
=
\sum_g
w_g
B_{Q,g}^T
H
\Delta\Xi_g.
}
$$

拆开：

$$
\boxed{
R_\beta
=
\sum_g
w_g
B_{\beta,g}^T
H
\Delta\Xi_g,
\qquad
R_q
=
\sum_g
w_g
B_{q,g}^T
H
\Delta\Xi_g.
}
$$

material tangent 相应扩展成：

$$
\boxed{
K_{QQ}^{mat}
=
\sum_g
w_g
B_{Q,g}^T
H
B_{Q,g}.
}
$$

也就是：

$$
K_{QQ}^{mat}
=
\begin{bmatrix}
K_{\beta\beta} & K_{\beta q}\\
K_{q\beta} & K_{qq}
\end{bmatrix}.
$$

完整 Hessian 仍然还有：

$$
K_{geo}
=
\sum_g
w_g
\sum_i
S_{g,i}
\frac{\partial^2\Xi_{g,i}}{\partial Q^2}.
$$

如果继续采用当前 material tangent approximation，则只保留：

$$
K_{QQ}
\approx
K_{QQ}^{mat}.
$$

### 公共 base 和每根 rod 独立 base 不一样

如果整个 shell 只有一个公共刚体 base：

$$
G_a=G_BG_a^0,
$$

则：

$$
g_a(X)
=
G_BG_a^0F_a(X;q_a).
$$

因为 \(G_B\) 不依赖 \(X^1,X^2\)，所以：

$$
g_\lambda^{-1}\partial_\alpha g_\lambda
=
(g_\lambda^{local})^{-1}
\partial_\alpha g_\lambda^{local}.
$$

于是：

$$
\boxed{
\Xi_g(G_B,q)=\Xi_g(q),
\qquad
\frac{\partial\Xi_g}{\partial G_B}=0.
}
$$

这说明公共刚体 base 不应该从 shell 弹性能量里获得恢复力：

$$
\boxed{
R_{G_B}^{elastic}=0.
}
$$

公共 base 的运动应该由质量、重力、接触、外力、约束和阻尼决定，而不是由弹性项固定。

如果每根 rod 的 base 独立：

$$
G_a\neq G_b,
$$

相邻 rod 的相对 base 会改变：

$$
R_0^TR_1,
\qquad
r_1-r_0.
$$

因此：

$$
\boxed{
\frac{\partial\Xi_g}{\partial G_a}\neq0.
}
$$

这时才必须装配 \(R_\beta\)、\(K_{\beta q}\)、\(K_{\beta\beta}\) 等 base block。

### 对当前 SOFA 实现的结论

当前推荐主链路仍然是：

$$
g_{frame}
\xrightarrow{\text{Frames2Strain}}
q_{strain}
\xrightarrow{\text{StrainAssembly}}
q_{shell}
\xrightarrow{\text{ShellHookeLawForceField / CosseratMass}}
f_{shell}
\xrightarrow{\text{StrainAssembly}^T}
f_{strain}
\xrightarrow{\text{Frames2Strain}^T}
f_{frame}.
$$

因此：

1. `Frames2StrainCosseratMapping` 已经负责把 frame/base 的运动映射到 strain，也通过 `applyJT` 把 shell force 传回 frame/base。
2. `ShellHookeLawForceField` 的主模型应保持在 q 上，不能同时打开一套不一致的手写 base elastic force。
3. 公共 base 模式下，弹性 base residual 理论上为零；不应该打开 `assembleBaseFrameForces` 来让公共 base 获得弹性恢复力。
4. 每根 rod 独立 base 是另一个模型：必须把 \(B_{\beta,g}\) 和 base mass/inertia/tangent 全部一致装配，否则会出现软模态、重复力或缺失力。
5. `useBaseFrameStatesInAssembly` 可以用于让显示/诊断读取动态 base，但它不等价于“free base 弹性模型已经完整实现”。
6. `baseFrameStatesAreIndependent` 是 C++ 里的安全门槛：只有它为 `True` 时，`assembleBaseFrameForces`、`assembleBaseFrameTangent` 和 `assembleBaseFrameMass` 才会把 linked base states 当作独立 per-rod \(G_a\) 装配；公共 base 或由公共 base 映射出来的 per-rod base 必须保持为 `False`。

这也是为什么当前稳定 scene 默认保持：

```python
SHELL_USE_BASE_STATES_IN_ASSEMBLY = False
SHELL_ASSEMBLE_BASE_FRAME_FORCES = False
SHELL_ASSEMBLE_BASE_FRAME_TANGENT = False
SHELL_ASSEMBLE_BASE_FRAME_MASS = False
```

如果后续要做真正的 per-rod free base shell，应按本节的 \(Q=(G_a,q_a)\) 形式重写为一致的 multi-state 模型，而不是在 strain-only forcefield 外侧临时补力。

## 30. 当前 C++ 代码和公式的对应关系

主要对应关系如下：

```text
ShellHookeLawForceField::addForce
    f += -R_el(q)

ShellHookeLawForceField::addDForce
    df += -kFactor K(q)dq

ShellHookeLawForceField::addKToMatrix
    A += -kFactor K(q)

CosseratMass::addMDx
    y += factor M(q)x

CosseratMass::addMToMatrix
    A += mFactor M(q)

CosseratMass::accFromF
    a = M(q)^(-1)f

CosseratMass::addForce
    f += f_gravity - c(q,dq)

Frames2StrainCosseratMapping::apply
    xi_i = log(g_i^(-1)g_{i+1}) / ds_i

Frames2StrainCosseratMapping::applyJ
    dxi_i = J_left eta_i + J_right eta_{i+1}

Frames2StrainCosseratMapping::applyJT
    f_frame += J^T f_strain

StrainAssemblyMapping::apply
    q_shell = concat(q_rod_0, q_rod_1, ...)

StrainAssemblyMapping::applyJ
    dq_shell = concat(dq_rod_0, dq_rod_1, ...)

StrainAssemblyMapping::applyJT
    f_rod += scatter(f_shell)
```

所以当前完整耦合链路是：

$$
g_{frame}
\xrightarrow{\text{Frames2Strain}}
q_{strain}
\xrightarrow{\text{StrainAssembly}}
q_{shell}
\xrightarrow{\text{ForceField/Mass}}
f_{shell}
\xrightarrow{\text{StrainAssembly}^T}
f_{strain}
\xrightarrow{\text{Frames2Strain}^T}
f_{frame}.
$$

这条链路也是后续做碰撞、鼠标拖拽、frame 外力、constraint correction 时必须保留的核心结构。
