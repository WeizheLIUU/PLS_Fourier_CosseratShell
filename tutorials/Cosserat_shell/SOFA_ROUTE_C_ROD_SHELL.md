# SOFA Cosserat Rod-Shell 当前模型说明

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

6. 如果遇到极大扭转、极大拉伸或非常大的瞬时交互力，仍可能需要更完整的一致二阶切线、载荷步控制或更细 section 才能继续提高鲁棒性。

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
