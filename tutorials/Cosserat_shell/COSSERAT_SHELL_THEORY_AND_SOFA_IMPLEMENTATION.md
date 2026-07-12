# Cosserat Shell：理论、离散化与 SOFA 实现

本文说明当前仓库里的 rod-based Cosserat shell 实现。
内容按“连续模型 -> PCS/Gauss 离散 -> SOFA 组件图 -> C++ 代码”展开。

这里的 shell 不是 `BeamHookeLawForceField`，而是由多根轴向 Cosserat rod 组成的二维壳。
rod 提供广义坐标，shell 的能量与惯性则在相邻 rods 之间的 strip 上积分。

## 0. 当前默认配置与模式选择

本文以当前 example 的默认配置为准：

```python
MASS = MassParameters(
    density=1.0,
    thickness=0.01,
    drilling_alpha=1.0,
    cylinder_scale=80.0,
    plate_scale=1.0,
    consistent_shell_gravity=True,  # options: True = shell Gauss gravity; False = disabled
)

MATERIAL = MaterialParameters(
    cylinder_young_modulus=2.0e5,
    plate_young_modulus=2.0e5,
    poisson_ratio=0.3,
    thickness=0.01,
    shear_correction=5.0 / 6.0,
    drilling_correction=0.7,
    constitutive_model="six_parameter",  # options: "six_parameter", "legacy"
)
```

### 0.1 本构模式

| Python 选项 | C++ `ShellHookeLawForceField` | 含义 |
|---|---|---|
| `"six_parameter"` | `constitutiveModel="six_parameter"` | 当前默认。采用完整 6-parameter shell 材料矩阵。 |
| `"legacy"` | `constitutiveModel="legacy"` | 保留的旧材料矩阵，用于和历史结果比较。 |

切换本构只改变材料矩阵 $H$：

$$
E(q)=\frac12\sum_g w_g\,\Delta\Xi_g(q)^T H\,\Delta\Xi_g(q).
$$

它不改变 PCS 自由度、Gauss 点、几何插值、残差定义、质量矩阵、convective 项、mapping 或求解器。由于两种 $H$ 的剪切和反对称曲率系数不同，数值响应不应被理解为完全等价。

### 0.2 重力模式

| Python 选项 | 实际行为 |
|---|---|
| `consistent_shell_gravity=True` | `CosseratMass` 读取 `root.gravity`，使用与 $M(q)$ 相同的 shell Gauss 点、$\zeta_g$ 和面积惯量装配广义重力。当前默认。 |
| `consistent_shell_gravity=False` | 关闭 `CosseratMass` 的重力贡献；惯性矩阵和 convective 项仍然保留。 |

一致重力为

$$
f_g(q)=
\sum_{g}
w_g\,Z_g(q)^T\mathcal M_A
\begin{bmatrix}
0\\R_g(q)^Tg
\end{bmatrix},
$$

而质量矩阵为

$$
M(q)=\sum_g w_g\,Z_g(q)^T\mathcal M_AZ_g(q).
$$

因此默认重力与惯性使用同一个连续质量模型。`False` **只表示关闭该重力通道**，不会自动创建 `UniformMass`，也不会自动切换到 `ShellFrameGravityForceField`。

如果专门比较 frame gravity，必须显式关闭 shell Gauss gravity，再显式创建 `ShellFrameGravityForceField`：

```python
MASS = MassParameters(
    # ...
    consistent_frame_gravity=True,
    consistent_shell_gravity=False,
)
```

并由 scene 调用 frame gravity builder。只修改布尔值、但没有创建对应 component，不会产生 frame gravity。两条重力路径不得同时开启，否则会重复施加重力。

### 0.3 `root.gravity` 的作用

```python
DYNAMICS = DynamicsParameters(
    # ...
    gravity=(0.0, 0.0, -9.81),
)

root.gravity = DYNAMICS.gravity
```

`CosseratMass` 在每次 `addForce()` 中读取当前 `root.gravity`，所以运行时修改 root gravity 后无需重新创建质量组件。若设置

```python
gravity=(0.0, 0.0, 0.0)
```

则即使 `consistent_shell_gravity=True`，重力广义力仍为零，但 $M(q)$ 与 convective 惯性项继续参与动力学。

### 0.4 旧式大场景变量

尚未重构为参数类的历史 scene 使用等价变量：

```python
SHELL_CONSTITUTIVE_MODEL = "six_parameter"  # options: "six_parameter", "legacy"
SHELL_CONSISTENT_GRAVITY = True  # options: True = shell Gauss gravity; False = disabled
```

它们最终分别传给：

```python
constitutiveModel=SHELL_CONSTITUTIVE_MODEL
enableConsistentGravity=SHELL_CONSISTENT_GRAVITY
```

推荐新 scene 使用 `MaterialParameters` 和 `MassParameters`，避免同一选项在多个位置重复定义。

### 0.5 惯性运动学模式

`CosseratMass` 保留两种可比较的惯性运动学：

```python
MASS = MassParameters(
    # ...
    inertia_kinematics="taylor1_zeta",  # options: "taylor1_zeta", "exact_recursive"
)
```

| 选项 | 含义 | 当前建议 |
|---|---|---|
| `"taylor1_zeta"` | 原有 Taylor1 紧凑 $Z$ block，实现便宜。 | 默认，用于当前 8 rods × 16 sections 场景。 |
| `"exact_recursive"` | 使用精确 $SE(3)$ 指数、Adjoint、右 Jacobian及其方向导数递推 $Z$ 与 $\dot Z$。 | 实验/精度对照。 |

精确递推在一段上的速度更新为

$$
\eta_{k+1}
=
\operatorname{Ad}_{\exp(-L_k\widehat\xi_k)}\eta_k
+L_kJ_r^{SE(3)}(L_k\xi_k)\dot\xi_k.
$$

令

$$
A_k=\operatorname{Ad}_{\exp(-L_k\widehat\xi_k)},
\qquad
B_k=L_kJ_r^{SE(3)}(L_k\xi_k),
$$

则在 $\ddot q=0$ 的方向导数中

$$
\dot\eta_{k+1}
=A_k\dot\eta_k+\dot A_k\eta_k+\dot B_k\dot\xi_k,
$$

$$
\dot A_k=-\operatorname{ad}_{B_k\dot\xi_k}A_k,
\qquad
\dot B_k=L_k\,D J_r^{SE(3)}[L_k\dot\xi_k].
$$

这条路径同时用于 $M(q)$、$c_Z$、$c_{ad}$ 和 Gauss 一致重力，避免在同一个动力学方程里混用 Taylor1 质量和精确 convective 项。由于当前使用 LU，`addMToMatrix()` 仍必须装配显式局部质量 block；因此“递推”不等于整个隐式求解过程完全 matrix-free。

当前验证结果如下：

- 递推 $\eta$ 对 Gauss 点位姿有限差分的相对误差约 $5.1\times10^{-9}$；
- 递推 $\dot Z\dot q$ 对方向有限差分的相对误差约 $3.9\times10^{-7}$；
- 实际 compression 形变状态满足 $\|q-q_0\|_2\approx10.83$、最大曲率范数约 $2.59$；该状态下两种 $M$ 的相对差约 $5.15\times10^{-9}$；
- 8 rods × 16 sections、120 steps：Taylor1 约 $55.91\,\mathrm{ms/step}$，精确递推约 $57.15\,\mathrm{ms/step}$；
- 精确模式慢约 $2.2\%$，并未带来加速；1000 steps 未出现崩溃或非有限状态。

因此当前结论是：精确递推更严格，但在 16 sections 下 Taylor1 已非常接近精确结果，且更快。默认保持 `"taylor1_zeta"`；只有 section 较长、单段转动很大或需要精确惯性对照时才建议启用 `"exact_recursive"`。

专用对比场景为：

```text
tutorials/Cosserat_shell/example/Example_inertia_modes_comparison.py
```

默认会同时创建两个几何相同、横向错开的**开放不规则预弯曲壳面**：蓝色使用 `taylor1_zeta`，橙色使用 `exact_recursive`。它不是闭合圆柱；横向 rod 分布带非均匀波纹，轴向中心线预弯曲并带横向扭曲。两者使用相同的重力、材料、质量、边界和时间积分参数，一端固定，Rayleigh 阻尼为零，因此会在重力下明显振荡。直接可视化运行：

```sh
build/bin/runSofa external/Cosserat/tutorials/Cosserat_shell/example/Example_inertia_modes_comparison.py
```

公平比较单 shell 速度时，必须分别运行，避免双 shell 的线程竞争影响结果：

```sh
COS_INERTIA_COMPARE_MODE=taylor1_zeta \
build/bin/runSofa -g batch -n 120 \
external/Cosserat/tutorials/Cosserat_shell/example/Example_inertia_modes_comparison.py

COS_INERTIA_COMPARE_MODE=exact_recursive \
build/bin/runSofa -g batch -n 120 \
external/Cosserat/tutorials/Cosserat_shell/example/Example_inertia_modes_comparison.py
```

controller 每 20 步打印 wall time、$q$ RMS、速度 RMS、去除显示平移后的表面位置 RMS 以及相对误差。数据分别写入：

```text
/tmp/cosserat_inertia_modes_both.csv
/tmp/cosserat_inertia_modes_taylor1_zeta.csv
/tmp/cosserat_inertia_modes_exact_recursive.csv
```

当前开放不规则壳测试中，双 shell 约 $98$--$102\,\mathrm{ms/step}$。速度误差 RMS 在前 40 步由约 $5.34$ 变化到 $5.80$，随后继续随振荡变化；200 步内状态保持有限。单 shell 120 步测试中，Taylor1 约 $56.14\,\mathrm{ms/step}$，精确递推约 $62.54\,\mathrm{ms/step}$，精确模式在该高曲率不规则构型上慢约 $11.4\%$。

## 1. 模型范围与坐标

材料域记为

$$
\Omega=[0,L]\times[0,W],
$$

其中 $X^1$ 是轴向坐标，$X^2$ 是横向坐标。壳体构型是 $SE(3)$ 上的场：

$$
g(X^1,X^2)=
\begin{bmatrix}
R(X^1,X^2) & r(X^1,X^2)\\
0 & 1
\end{bmatrix}.
$$

这里 $r\in\mathbb{R}^3$ 是位置，$R\in SO(3)$ 是局部 director frame。这个模型允许横向剪切和 drilling-like 转动，因此它属于 Cosserat / Reissner--Mindlin 型壳，而不是纯 Kirchhoff--Love 壳。

两个体应变场定义为

$$
\xi_\alpha=
\left(g^{-1}\partial_\alpha g\right)^\vee
=
\begin{bmatrix}
\kappa_\alpha\\\Gamma_\alpha
\end{bmatrix}\in\mathbb{R}^6,
\qquad \alpha\in\{1,2\}.
$$

12 维壳应变写成

$$
\Xi=
\begin{bmatrix}\xi_1\\\xi_2\end{bmatrix}
=
\begin{bmatrix}
\kappa_1\\\Gamma_1\\\kappa_2\\\Gamma_2
\end{bmatrix}\in\mathbb{R}^{12}.
$$

全文统一采用 angular-first 约定：

$$
\xi=\begin{bmatrix}\omega\\v\end{bmatrix},\qquad
\operatorname{ad}_{\xi}=
\begin{bmatrix}
\widehat\omega&0\\
\widehat v&\widehat\omega
\end{bmatrix}.
$$

对任意向量 $a$，$\widehat a b=a\times b$。

## 2. 基于 rod 的 PCS 广义坐标

设有 $N_r$ 根轴向 rod，每根 rod 有 $N_s$ 个轴向 section。第 $a$ 根 rod 的第 $k$ 个 section 上应变为分段常值：

$$
q_{a,k}=\xi_{a,k}=
\begin{bmatrix}\kappa_{a,k}\\\Gamma_{a,k}\end{bmatrix}
\in\mathbb{R}^6.
$$

全局 shell 状态按 rod-major、section-major 排列：

$$
q=
\begin{bmatrix}
q_{0,0}&\cdots&q_{0,N_s-1}&q_{1,0}&\cdots&q_{N_r-1,N_s-1}
\end{bmatrix}^T.
$$

因此标量应变自由度总数为

$$
n_q=6N_rN_s.
$$

对第 $a$ 根 rod、第 $k$ 个 section、以及局部轴向坐标 $s\in[0,L_{a,k}]$，

$$
g_a(x_k+s)=g_{a,k}\exp\!\left(s\widehat\xi_{a,k}\right),
$$

$$
g_{a,k+1}=g_{a,k}\exp\!\left(L_{a,k}\widehat\xi_{a,k}\right).
$$

这就是零阶 PCS 假设：section 内应变保持常值，而 pose 通过精确的 $SE(3)$ 指数映射变化。

当前实现支持独立的 `rodLengths`，所以 $L_{a,k}$ 可以按 rod 改变。初始 base pose 由 `geometryMode = cylinder | plate | custom` 生成。对于圆柱或闭合 custom strip，会把 base frame 旋转到 local $x$ 轴沿轴向、local $y$ 轴沿横向 chord 的方向，避免把曲率 strip 全部投影到同一个全局横向方向上。

## 3. 壳 strip 的插值

一条 strip 连接相邻 rods $a_0$ 和 $a_1$。闭合壳时，

$$
(a_0,a_1)=(N_r-1,0)
$$

是 seam strip。开板时只有 $N_r-1$ 条 strip。

在某个轴向点上，两根 rod 重建出的 pose 为

$$
g_0=(R_0,r_0),\qquad g_1=(R_1,r_1).
$$

令 $\lambda\in[0,1]$ 为横向坐标，$h$ 为参考 strip 宽度。位置采用仿射插值：

$$
r_\lambda=(1-\lambda)r_0+\lambda r_1.
$$

旋转采用 $SO(3)$ 上的测地线插值：

$$
C=R_0^TR_1,\qquad \theta=\log C,
$$

$$
S_\lambda=\exp(\lambda\widehat\theta),\qquad
R_\lambda=R_0S_\lambda.
$$

于是壳的 Gauss 点 pose 为

$$
g_\lambda=
\begin{bmatrix}R_\lambda&r_\lambda\\0&1\end{bmatrix}.
$$

能量力场用这套插值重建 Gauss 点 pose。仓库里有两条不同的 surface mapping，不能混淆：

* `ShellGaussPointMapping` 从 strain 状态重建采样点。当前它的 `applyJ` 返回零，`applyJT` 也是空的，所以它只是显示/诊断映射，不是交互映射。
* `ShellFrameMapping` 从 frame 中心线映射到采样表面，并且有 `applyJ` 和 `applyJT`。示例中的碰撞和基于 frame 的交互用的是它。它在几何上对相邻 frame center 进行仿射插值，但它本身不是第二套独立的壳能量离散。

物理壳能量始终从 rod PCS pose 和上面的 director geodesic 插值计算，而不是从渲染网格计算。

## 4. 离散壳应变

横向应变直接由两根 rod 计算：

$$
\kappa_2=\frac{\theta}{h},
$$

$$
\Gamma_2=R_\lambda^T\frac{r_1-r_0}{h}.
$$

对于轴向应变，定义 $SO(3)$ 的右雅可比 $J_r$，并设

$$
\theta_{,1}=J_r(\theta)^{-1}
\left(\kappa_1^r-C^T\kappa_0\right),
$$

其中 $\kappa_0$ 和 $\kappa_1^r$ 分别是左侧 rod 和右侧 rod 的 curvature。当前实现使用

$$
\kappa_1=S_\lambda^T\kappa_0+
J_r(\lambda\theta)\left(\lambda\theta_{,1}\right),
$$

$$
m=(1-\lambda)\Gamma_0+
\lambda C\Gamma_1^r,
$$

$$
\Gamma_1=S_\lambda^T m.
$$

在一个 Gauss 点 $g$ 上，参考应变 $\Xi_{0,g}$ 通过 rest state 预先算好。因此即便是弯曲圆柱或任意自定义截面，参考构型也是无应力的：

$$
\Delta\Xi_g(q)=\Xi_g(q)-\Xi_{0,g},
\qquad
\Delta\Xi_g(q_0)=0.
$$

## 5. 壳的弹性能与材料矩阵

离散弹性能为

$$
E_{\mathrm{int}}(q)=
\frac12\sum_g w_g\,
\Delta\Xi_g(q)^T H\,\Delta\Xi_g(q),
$$

其中 $w_g$ 包含轴向 Gauss 权重、横向 Gauss 权重、section 宽度和截面度量。

材料矩阵组装为

$$
H=M_m^TK_mM_m+M_b^TK_bM_b+M_s^TK_sM_s+M_d^TK_dM_d.
$$

材料标量为

$$
G=\frac{E}{2(1+\nu)},\qquad
C=\frac{Et}{1-\nu^2},\qquad
D=\frac{Et^3}{12(1-\nu^2)}.
$$

membrane 和 bending block 采用各向同性平面应力形式

$$
K_m=C\,\operatorname{diag}\left(1,1,\frac{1-\nu}{2},
\alpha_t\frac{1-\nu}{2}\right),
$$

$$
K_b=D\,\operatorname{diag}\left(1,1,\frac{1-\nu}{2},
\alpha_t\frac{1-\nu}{2}\right),
$$

其中 normal coupling 项为

$$
(K_m)_{12}=(K_m)_{21}=C\nu,
\qquad
(K_b)_{12}=(K_b)_{21}=D\nu.
$$

剪切与 drilling block 为

$$
K_s=\alpha_sGtI_2,
\qquad
K_d=\alpha_tD(1-\nu)I_2.
$$

以上是 `constitutiveModel="legacy"` 的原始实现。设置

```python
constitutiveModel="six_parameter"
```

后，材料矩阵严格采用 Python 6-parameter shell 能量：

$$
K_s=\alpha_sC(1-\nu)I_2=2\alpha_sGtI_2,
$$

$$
K_m^{44}=C\frac{1-\nu}{2},
\qquad
K_b^{44}=D\frac{1-\nu}{2},
$$

$$
K_d=\alpha_tD(1-\nu)I_2.
$$

也就是说，`six_parameter` 中 $\alpha_t$ 只修正 $(\kappa_1^3,\kappa_2^3)$ 法向曲率，不再缩放膜和弯曲的反对称模态；横向剪切刚度是 `legacy` 的两倍。`ShellConstitutive.h::makeShellMaterialMatrix()` 根据 `constitutiveModel` 组装对应的 $H$。两种模式使用完全相同的 $\Xi$ 顺序、selector、残差和切线装配，仅材料系数不同。

注意 membrane normal 分量在两种模式中都通过 $\nu$ 耦合；是否能看到明显的径向变化，还取决于 rod 状态是否能激发对应的横向形变模态。

## 6. 虚位移、zeta 与应变 Jacobian

右平凡化虚位移定义为

$$
\zeta=(g^{-1}\delta g)^\vee.
$$

对单根 rod 的一个 section，有

$$
\partial_1\zeta=\delta\xi-\operatorname{ad}_{\xi}\zeta.
$$

当 rod base 固定时，$\zeta(0)=0$。精确的 section 贡献可以用 $SE(3)$ 右雅可比表达。当前的快速 PCS trace 使用一阶 Taylor 运输：

$$
\zeta(s)\approx
s\,\delta\xi-
\frac{s^2}{2}\operatorname{ad}_{\xi}\delta\xi.
$$

同样的递推会沿着前面的 sections 继续传播。对每个 Gauss 点，它会得到一个矩阵 $Z_g$，满足

$$
\eta_g=Z_g(q)\dot q,
$$

以及一个应变 Jacobian $B_g$，满足

$$
\delta\Xi_g=B_g\,\delta q.
$$

共享实现放在 `ShellAssemblyCommon.h` 中：

```text
buildTaylor1LocalTrace()
buildTaylor1RodTrace()
buildTaylor1SecondLocalTrace()
buildTaylor1SecondRodTrace()
evaluateTaylor1Local()
evaluateTaylor1Rod()
```

这些函数被 `ShellHookeLawForceField` 和 `CosseratMass` 共同使用，两者不再各自维护一份重复的 PCS 递推。

## 7. 内力与切线

定义 Gauss 点上的应力型结果量

$$
S_g=H\Delta\Xi_g.
$$

能量梯度残差为

$$
f_{\mathrm{int}}(q)=
\frac{\partial E_{\mathrm{int}}}{\partial q}
=\sum_gw_gB_g^TS_g.
$$

材料项切线为

$$
K_{\mathrm{mat}}=
\sum_gw_gB_g^THB_g.
$$

完整的非线性 Hessian 还包含

$$
K_{\mathrm{geo}}=
\sum_gw_g\sum_{i=1}^{12}
S_{g,i}\frac{\partial^2\Xi_{g,i}}{\partial q^2}.
$$

该 component 固定使用能量梯度残差及其材料切线，不再提供 zeta 残差或几何刚度开关。它不是包含所有二阶项的完整 Newton Hessian。

这一区分很重要：残差可以是非线性且物理正确的，但隐式切线仍可以是受控近似。

## 8. 壳惯性、convective 项与质量矩阵

在 shell 点上，体速度为

$$
\eta=(g^{-1}\dot g)^\vee=Z(q)\dot q.
$$

`CosseratMass` 使用的面积惯量为

$$
\mathcal M_A=
\operatorname{diag}
\left(
\frac{\rho t^3}{12},
\frac{\rho t^3}{12},
\alpha_d\frac{\rho t^3}{12},
\rho t,\rho t,\rho t
\right)m_s,
$$

其中 $m_s$ 是 `massScale`，$\alpha_d$ 是 `drillingAlpha`。

因此

$$
T(q,\dot q)=\frac12\int_\Omega\eta^T\mathcal M_A\eta\,dA,
$$

$$
M(q)=\sum_gw_gZ_g^T\mathcal M_AZ_g.
$$

当前的 convective 向量由两部分组成：

$$
c(q,\dot q)=
\sum_gw_gZ_g^T
\left[
\mathcal M_A\dot Z_g\dot q
-\operatorname{ad}_{\eta_g}^T\mathcal M_A\eta_g
\right].
$$

因此，shell 组件在 strain 空间中表示的动力学为

$$
\boxed{
M(q)\ddot q+c(q,\dot q)+f_{\mathrm{int}}(q)
=f_{\mathrm{ext}}.
}
$$

这些开关的含义非常明确：

* `enableConvectiveInertia=false`：不加入 $c$。
* `includeZDot=false`：省略 $\mathcal M_A\dot Z\dot q$。
* `includeAd=false`：省略 $-\operatorname{ad}_{\eta}^T\mathcal M_A\eta$。

它们不改变弹性能，只改变惯性模型。

## 9. 外载与重力

优先使用 frame 外力，因为 frame 是 SOFA 里的交互状态。frame wrench 可以通过

```text
Rigid3d frames -> Frames2StrainCosseratMapping
             -> rod strain -> StrainAssemblyMapping -> shell q.
```

虚功满足

$$
\delta W=f_{\mathrm{frame}}^T\delta x_{\mathrm{frame}}
=f_q^T\delta q,
$$

因此 mapping 的转置正是在做

$$
f_{\mathrm{parent}}=J^Tf_{\mathrm{child}}.
$$

`ShellPointWrenchForceField` 则是 shell 侧的另一种写法，适合直接指定 strip、轴向位置和横向位置的载荷。

重力有两种互斥路径。`ShellFrameGravityForceField` 把 $m_i g$ 分配到选定的 `Rigid3d` frames 上；`CosseratMass(enableConsistentGravity=true)` 则使用和惯性矩阵完全相同的 shell Gauss 点、面积惯量以及 $\zeta$ Jacobian 直接装配广义重力：

$$
f_{g,i}=m_i g.
$$

$$
a_{g,b}^{(g)}=
\begin{bmatrix}
0\\
R_g^Tg
\end{bmatrix},
\qquad
f_g(q)=\sum_g w_g\zeta_g(q)\mathcal M_Aa_{g,b}^{(g)}.
$$

两种实现都会在每次 `addForce()` 中读取当前 `root.gravity`，并且都不会用对角 frame mass 替换 shell 的 $M(q)$。同一 scene 只能启用其中一种，否则重力会重复。

## 10. Base state

对于固定 base，$g_a(0)$ 是预定义参考 pose，因此

$$
\zeta_a(0)=0.
$$

默认 shell 模型采用这种只在 strain 空间求解的形式。若需要每根 rod 都有独立 base pose，可启用额外的 `Rigid3d` base state：

$$
g_a(X^1)=G_aF_a(X^1;q_a).
$$

这时 base 的虚扭转会成为额外变量。只有当下面这些开关同时为真时，组件才会组装直接的 base 残差和质量块：

```text
useBaseFrameStatesInAssembly = true
baseFrameStatesAreIndependent = true
assembleBaseFrameForces / assembleBaseFrameMass = true
```

公共 base 是一个刚体模态。它不应该从 shell strain 能量里得到弹性 base residual，因为公共左乘不会改变 $g^{-1}\partial_\alpha g$。

## 11. SOFA 组件图

标准机械图如下：

```text
Rigid3d rod frames + Rigid3d base
  -> Frames2StrainCosseratMapping
Vec6d strain state of each rod
  -> StrainAssemblyMapping
global Vec6d shell state q
  -> ShellHookeLawForceField
  -> CosseratMass

Rigid3d rod frames
  -> ShellFrameMapping -> collision / interactive sampled surface

global Vec6d shell state q
  -> ShellGaussPointMapping -> diagnostic sampled surface only
```

这些 mapping 的职责不同：

| 组件 | 方向 | 作用 |
| --- | --- | --- |
| `Frames2StrainCosseratMapping` | frames -> rod strain | 机械交互桥梁 |
| `StrainAssemblyMapping` | rod strains -> global $q$ | 拼接与转置拆分 |
| `ShellFrameMapping` | frames -> surface points | 碰撞/交互表面；有 `applyJ` 和 `applyJT` |
| `ShellGaussPointMapping` | $q$ -> surface points | 仅诊断几何；当前 `applyJ=0`，`applyJT=0` |

`Frames2StrainCosseratMapping::applyJ` 把 frame 速度映射到 strain 速度；`applyJT` 把 shell/strain 力返回到 frame。因此，鼠标或 SOFA 力只要施加在有效的 rod frame 上，就会进入同一套广义方程。

## 12. `ShellHookeLawForceField` 的 SOFA 调用

`ShellHookeLawForceField` 实现了：

* `addForce`：计算 $f_{\mathrm{int}}$，并写入 SOFA 力 $f_{\mathrm{SOFA}}=-f_{\mathrm{int}}$。
* `addDForce`：对位移增量施加可用切线。
* `addKToMatrix`：把刚度项插入隐式系统矩阵。
* `getPotentialEnergy`：返回 $E_{\mathrm{int}}$。

`CosseratMass` 实现了：

* `addMDx`：施加 $M(q)\,dx$。
* `addMToMatrix`：把 $M(q)$ 插入 SOFA 系统矩阵。
* `addForce`：在启用 convective 惯性时加入负的 convective 贡献。
* `getKineticEnergy`：返回 $\frac12\dot q^TM(q)\dot q$。

在一次隐式 Euler 步里，SOFA 会在当前线性化状态下评估各个力组件，收集 $M$、damping 和 stiffness，解一次线性化系统，然后更新位置和速度。它并不等同于每个时间步都做一次完整 Newton 收敛。Rayleigh 阻尼由 SOFA 通过

$$
B=\alpha_M M+\alpha_KK
$$

提供。

## 13. C++ 文件映射

```text
src/Cosserat/utils/ShellKinematics.h
    SE(3)/SO(3)、PCS pose 重建、参考 base 几何
src/Cosserat/utils/ShellConstitutive.h
    shell 材料矩阵 H
src/Cosserat/utils/ShellSO3Differential.h
    SO(3) right Jacobian 及其导数
src/Cosserat/utils/ShellAssemblyCommon.h
    共享 PCS zeta trace、base I/O、dense block assembly

src/Cosserat/forcefield/standard/ShellHookeLawForceField*.inl
    配置、Xi/B 构造、残差、切线、base block
src/Cosserat/mass/CosseratMass*.inl
    M(q)、convective 项、ZDot、可选 base mass block
src/Cosserat/forcefield/standard/ShellFrameGravityForceField.cpp
    `root.gravity` 分配到交互 frames
src/Cosserat/forcefield/standard/ShellPointWrenchForceField.cpp
    shell-point 力/力矩加载
src/Cosserat/mapping/ShellGaussPointMapping.inl
    采样表面/碰撞几何
```

## 14. 当前精度与局限

1. 轴向 rod strain 仍然是 PCS，不是更高阶的 strain 插值。
2. surface pose 重建使用的是精确 section $SE(3)$ 指数，但快速共享 zeta 运输只是一阶 Taylor 形式。
3. 材料切线是可用的，但默认 energy-gradient 路径没有把所有非线性 kinematic 项的二阶导数都完整装配出来。
4. 独立 free base 是可选的，需要显式 base flags。公共 free base 是刚体模态，不是弹性 strain。
5. 碰撞由 SOFA 在 free motion 之后处理，不属于 shell 弹性能。
6. vine pressure mapping 是单独的实验机制；它目前没有完整的 `applyJT` 力回传，因此还不是完全虚功一致的 pressure-shell growth 耦合。

## 15. 推荐的验证顺序

1. 先关闭重力和外载：此时 $\Delta\Xi=0$，初始构型的内力应为零。
2. 对闭合圆柱施加对称轴向拉伸/压缩载荷，检查 $\varepsilon_{11}$、$\varepsilon_{22}$ 和平均半径。
3. 对单边 clamp 的 plate 做重力测试。
4. 检查自由接触的 plate-on-sphere 场景。
5. 只有在专门的 base-coupling 测试里才启用独立 base assembly。
6. 最后再打开碰撞。

## 16. 连续模型：从运动学到弱形式

这一节给出离散实现所遵循的连续推导。它有助于判断某一项到底是物理项、数值线性化，还是单纯的 SOFA 接口细节。

### 16.1 构型、速度与虚位移

构型是 $g(X^1,X^2,t)\in SE(3)$。定义体速度和右平凡化虚位移：

$$
\eta=(g^{-1}\dot g)^\vee,
\qquad
\zeta=(g^{-1}\delta g)^\vee.
$$

二者都采用 angular-first 的 6 维形式：

$$
\eta=
\begin{bmatrix}\omega\\v\end{bmatrix},
\qquad
\zeta=
\begin{bmatrix}\delta\theta\\\delta u\end{bmatrix}.
$$

轴向和横向体应变为

$$
\xi_\alpha=(g^{-1}\partial_\alpha g)^\vee,
\qquad \alpha=1,2.
$$

基本兼容关系是

$$
\delta\xi_\alpha
=
\partial_\alpha\zeta+
\operatorname{ad}_{\xi_\alpha}\zeta,
$$

$$
\delta\eta
=
\dot\zeta+\operatorname{ad}_{\eta}\zeta,
$$

沿着轴向 rod 也可写成

$$
\partial_1\zeta
=
\delta\xi_1-
\operatorname{ad}_{\xi_1}\zeta.
$$

最后这个 ODE 就是把 perturbation 从 rod base 运输到内部 PCS Gauss 点所使用的形式。它是一个 *body* 变量，不能直接用世界坐标下的位置差和四元数差来替代。

### 16.2 弹性虚功

设本构应变结果量为

$$
S=H(\Xi-\Xi_0)
=
\begin{bmatrix}S_1\\S_2\end{bmatrix},
\qquad S_\alpha\in\mathbb{R}^6.
$$

内虚功为

$$
\delta E_{\rm int}
=
\int_\Omega
S_1^T\delta\xi_1+S_2^T\delta\xi_2\,dA.
$$

代入兼容关系后得到

$$
\delta E_{\rm int}
=
\int_\Omega
\sum_{\alpha=1}^2
S_\alpha^T
\left(
\partial_\alpha\zeta+
\operatorname{ad}_{\xi_\alpha}\zeta
\right)dA.
$$

再做分部积分，就得到内部平衡项和边界 wrench 项。体形式下的内部结果量为

$$
f_{\rm int}^{\rm cont}
=
\sum_{\alpha=1}^2
\left(
-\partial_\alpha S_\alpha+
\operatorname{ad}_{\xi_\alpha}^T S_\alpha
\right).
$$

离散代码并不会显式组装这个强形式 PDE。它保留弱形式，并插入离散应变 Jacobian $B_g$。对于任意 strip 几何，这比直接写强形式更稳妥。

### 16.3 动能虚功与 convective 项

面积惯量密度记为 $\mathcal M_A$，动能为

$$
T=
\frac12\int_\Omega \eta^T\mathcal M_A\eta\,dA.
$$

定义体动量 $\mu=\mathcal M_A\eta$。利用 $\delta\eta=\dot\zeta+\operatorname{ad}_\eta\zeta$ 并对时间积分，可得到体惯性残差

$$
\dot\mu-
\operatorname{ad}_\eta^T\mu.
$$

第二项中的负号不是任意的阻尼项，而是 Lie-group 版本的科氏/离心项。它来自体速度而不是笛卡尔速度。

离散后，$\eta=Z(q)\dot q$，并且

$$
\dot\eta=Z(q)\ddot q+\dot Z(q,\dot q)\dot q.
$$

再乘上 $Z^T$，得到

$$
M(q)\ddot q+c(q,\dot q)+f_{\rm int}(q)=f_{\rm ext},
$$

其中

$$
M(q)=\sum_gw_gZ_g^T\mathcal M_AZ_g,
$$

$$
c(q,\dot q)=
\sum_gw_gZ_g^T
\left[
\mathcal M_A\dot Z_g\dot q
-
\operatorname{ad}_{\eta_g}^T\mathcal M_A\eta_g
\right].
$$

在 SOFA 的力号约定下，`CosseratMass::addForce` 会把 $-c$ 加到力向量里，求解器再按标准运动方程符号约定把它移到左端。

### 16.4 当前离散模型到底线性化了什么

每个时间步，$M(q)$ 都是在当前构型下评估的，因此它不是初始构型的替代物，也不是对角近似。convective 力也会在启用时用当前的 $q$ 和 $\dot q$ 计算。

但当前 `CosseratMass::addDForce` 为空。因此隐式线性系统里并没有加入

$$
\frac{\partial c}{\partial q}\delta q+
\frac{\partial c}{\partial\dot q}\delta\dot q.
$$

所以这是一种半线性化的隐式动力学步：非线性惯性力存在于 residual 里，但它的 tangent 没有被组装。这是 Newton 矩阵的数值近似，而不是把 $c$ 从物理残差里删掉。

## 17. frame、strain 与 shell state 的精确角色

这里有三层不同的坐标。把它们混在一起，最容易对 mass、gravity、picking 和 force transfer 产生错误判断。

### 17.1 frame 层：SOFA `Rigid3d`

对一根 rod，设 base pose 为 $g_b$，后续 frame poses 为

$$
g_1,g_2,\ldots,g_{N_s}.
$$

`Frames2StrainCosseratMapping::apply` 会对第 $i$ 个 section（长度 $\ell_i$）计算

$$
g_{i-1,i}=g_{i-1}^{-1}g_i,
$$

$$
q_i=\xi_i=
\frac{1}{\ell_i}
\log(g_{i-1,i})^\vee.
$$

对于 $i=1$，$g_{i-1}$ 就是 base state；更后面的 sections 则以前一个 frame 为基准。也就是说 frame 不只是“可视化点”，它们是对 PCS strain 状态的一种冗余但物理上有用的交互表示。

若有显式 base frame，只是输入布局变化，不改变 $\xi_i$ 的定义。局部 base pose offset 会先与 base `Rigid3d` pose 复合，再形成相对变换。

### 17.2 `Frames2StrainCosseratMapping` 的速度 Jacobian

设

$$
\Omega_i=\ell_i\xi_i.
$$

代码会构造一个逆 $SE(3)$ 微分，这里在 component 约定下记为 $T^{-1}(-\Omega_i)$。体应变速度是双端点形式：

$$
\dot\xi_i=J_{i,a}\eta_a+J_{i,b}\eta_b,
$$

$$
J_{i,b}=
\frac{1}{\ell_i}T^{-1}(-\Omega_i),
$$

$$
J_{i,a}=
-\frac{1}{\ell_i}T^{-1}(-\Omega_i)
\operatorname{Ad}_{\exp(-\Omega_i)}.
$$

这里 $\eta_a$ 和 $\eta_b$ 是左右端点 twists，并且都要在各自 body frame 下表示。C++ 实现会先投影 SOFA 的 world `Rigid3d` velocities，再应用这些矩阵。

对于 section wrench $f_{\xi_i}$，`applyJT` 对同一个局部映射做精确转置：

$$
f_a\mathrel{+}=J_{i,a}^Tf_{\xi_i},
$$

$$
f_b\mathrel{+}=J_{i,b}^Tf_{\xi_i}.
$$

这就是虚功恒等式

$$
f_{\xi_i}^T\dot\xi_i
=
f_a^T\eta_a+f_b^T\eta_b.
$$

也因此，SOFA 鼠标交互只要作用在有效 frame 上，就可以影响 shell。

### 17.3 strain assembly 层

每根 rod 的局部向量为

$$
q^{(a)}=
\begin{bmatrix}
\xi_{a,0}\\\vdots\\\xi_{a,N_s-1}
\end{bmatrix}.
$$

`StrainAssemblyMapping` 通过拼接形成全局力场状态：

$$
q=
\begin{bmatrix}
q^{(0)}\\q^{(1)}\\\vdots\\q^{(N_r-1)}
\end{bmatrix}.
$$

它的位置和速度 Jacobian 是一个 block permutation / identity matrix，

$$
J_A=
\begin{bmatrix}I&0&\cdots\\0&I&\cdots\\\vdots\end{bmatrix},
$$

其转置只负责把 generalized force block 拆回所属 rod，不引入任何物理项和近似。

### 17.4 surface mapping 层及其对交互的影响

`ShellFrameMapping` 用两条相邻 frame centerline 采样一条 strip。对轴向样本 $a\in[0,1]$ 和横向样本 $\lambda\in[0,1]$，显示/碰撞位置为

$$
p_0=(1-a)r_{0,k}+ar_{0,k+1},
$$

$$
p_1=(1-a)r_{1,k}+ar_{1,k+1},
$$

$$
p=(1-\lambda)p_0+\lambda p_1.
$$

它的 `applyJ` 把 frame 速度映射到点速度，也包含偏移点的刚体速度；`applyJT` 则使用相同的插值权重和刚体力矩臂，把点力分回四个父 frame 条目。所以它是碰撞模型正确回传接触力的合适映射。

`ShellGaussPointMapping` 则从 shell strain state 重建位置。当前它显式保持

$$
J_{\rm ShellGauss}=0,
\qquad
J_{\rm ShellGauss}^T=0.
$$

它可以用于诊断或被动显示，但不能作为唯一挂在交互 / 碰撞 `MechanicalObject` 下的 mapping，因为它的子节点力回不到 $q$。

## 18. `ShellHookeLawForceField` 中的离散组装

### 18.1 Gauss 积分与索引

对每个 strip $s$、轴向 section $k$、轴向积分点 $i$ 和横向积分点 $j$，定义一个 Gauss 点

$$
g=(s,k,i,j).
$$

总能量是这些点的和。典型的积分权重形式为

$$
w_g=w_i^{(1)}w_j^{(2)}J_{s,k},
$$

其中 $J_{s,k}$ 含 section 长度度量和参考 strip 宽度。权重的具体存储方式属于实现细节，但所有弹性和惯性项都使用同一套点顺序和度量约定。

在一个点上，组装过程如下：

```text
1. 读取当前 rod PCS strains q[a][k]。
2. 在轴向 Gauss 坐标处重建左右 rod poses。
3. 插值 strip pose 并计算 Xi_g。
4. 减去缓存的参考 Xi0_g。
5. 计算材料结果量 S_g = H_g (Xi_g - Xi0_g)。
6. 构造 B_g = d Xi_g / d q。
7. 累加能量、残差以及需要的切线块。
```

参考值不会通过一个通用平板公式推断，而是由 scene 的 rest state 用同一套离散运动学评估得到。这也是为什么弯曲圆柱或任意自定义截面仍然可以在参考构型下保持零弹性力。

### 18.2 SOFA 中 residual 的符号

数学上，

$$
r_{\rm int}=\frac{\partial E_{\rm int}}{\partial q}
=
\sum_gw_gB_g^TH_g(\Xi_g-\Xi_{0,g}).
$$

但 SOFA ForceField 书写的是物理力，而不是正的 energy residual。因此 component 会写成

$$
f_{\rm SOFA}^{\rm shell}=-r_{\rm int}.
$$

这就是 `ShellHookeLawForceField::addForce` 里出现 `vec6ToDerivSubtract(...)` 的原因。只要沿弹性方向施加正位移，就应该得到一个恢复方向的 SOFA 力。

### 18.3 切线的不同版本

材料切线为

$$
K_{\rm mat}=\sum_gw_gB_g^TH_gB_g.
$$

对于完整的非线性能量 residual，精确 Newton 切线还应包含

$$
K_{\rm exact}=K_{\rm mat}+K_{\rm geo},
$$

$$
K_{\rm geo}=
\sum_gw_g
\sum_{m=1}^{12}
\left[H_g(\Xi_g-\Xi_{0,g})\right]_m
\frac{\partial^2\Xi_{g,m}}{\partial q^2}.
$$

`addDForce` 在 SOFA 中的符号是

$$
\delta f_{\rm SOFA}=-K\,\delta q.
$$

SOFA 传入的 `kFactorIncludingRayleighDamping(...)` 会在隐式积分器组装线性系统时乘上这一项。相关开关的含义如下：

| 数据项 | 含义 | 不表示 |
| --- | --- | --- |
| `cacheTangentOnForce` | 当 `addForce` 已经有当前状态时，顺便计算/缓存切线 | 改变 residual 或材料定律 |

这个缓存只是性能优化。状态一变就会失效，它不是初始刚度近似。

### 18.4 SOFA 回调对应的代码路径

`ShellHookeLawForceField` 提供两种接口风格，因为 SOFA 同时使用单状态和多向量 visitor。

| 回调 | 组件动作 |
| --- | --- |
| `addForce` | 校验 $6N_rN_s$ 个 strain 条目，组装/缓存，写入 $-r_{\rm int}$，并可选写入诊断量 |
| `addDForce` | 恢复或组装切线，并乘以 `dx`，写入 $-K\,dx$ |
| `addKToMatrix` | 将刚度贡献加入全局隐式矩阵 |
| `getPotentialEnergy` | 由相同的 Gauss 点能量密度计算 $E_{\rm int}$ |
| `draw` | 只有在 `showForceFields` 打开时才绘制 overlay；它不会改变力学 |

## 19. `CosseratMass`：详细惯性与 SOFA 调用

### 19.1 面惯量与物理单位

对密度为 $\rho$、厚度为 $t$ 的壳，单位面积上的平动惯量是 $\rho t$，两个面内 director bending 惯量是 $\rho t^3/12$。组件使用

$$
\mathcal M_A=
\operatorname{diag}
\left(
I_\omega,I_\omega,\alpha_dI_\omega,
\rho t,\rho t,\rho t
\right)m_s,
$$

$$
I_\omega=\frac{\rho t^3}{12}.
$$

`drillingAlpha=\alpha_d` 只控制第三个角向惯量，不是物理膜刚度或弯曲刚度的替代。`massScale=m_s` 会缩放整个面积惯量，通常应保持为 1，除非确实需要模型尺度转换。

### 19.2 从 rod DOF 到 Gauss 点速度

对一个虚广义增量 $\delta q$，共享的 PCS trace 给出

$$
\zeta_g=Z_g\delta q.
$$

把 $\delta q$ 换成 $\dot q$，就得到惯性组装使用的体速度：

$$
\eta_g=Z_g\dot q.
$$

这不是从对角 frame mass 中单独插值出来的速度。`CosseratMass` 真正做的是通过 $Z_g$ 积分 shell 的面积速度场。`Rigid3d` frame 速度的作用，是供 `Frames2StrainCosseratMapping` 生成 $\dot q$；但 shell 惯性仍然是上面的 $M(q)$。

### 19.3 SOFA mass API

| 回调 | 数学操作 |
| --- | --- |
| `addMDx` | $f\mathrel{+}=M(q)\,dx$ |
| `addMToMatrix` | 将当前 $M(q)$ block 加入 SOFA 系统矩阵 |
| `accFromF` | 在使用该 API 时，用 LDLT 求解 $M(q)a=f$ |
| `getKineticEnergy` | 返回 $\frac12\dot q^TM(q)\dot q$ |
| `addForce` | 在启用 convective 惯性时加入 $-c(q,\dot q)$ |
| `addDForce` | 当前没有 convective-force 的切线项 |

当前 shell 实现使用的 dense matrix 在物理上确实是 dense 的，因为一个 strain DOF 会改变其 rod 上所有下游 pose，因此会影响很多 Gauss 点。不能在不改模型的前提下把它偷偷当作 diagonal。

### 19.4 Rayleigh 阻尼

SOFA 的 Rayleigh 系数通过

$$
C_R=\alpha_M M+\alpha_KK
$$

进入线性化系统。它们不直接改变连续的存储能量 $E_{\rm int}$ 或动能 $T$。在标准 backward-Euler 工作流中，SOFA 会在构建 MBK 系统时使用这些矩阵因子；shell 组件负责提供 $M$ 和 $K$。

## 20. 载荷、重力、接触与交互

### 20.1 frame wrench 与 shell-point wrench

作用在 rod frame 上的力或力矩是世界坐标下的 `Rigid3d` wrench，它首先进入 rod-frame 机械状态。mapping 的转置随后给出

$$
f_{\rm frame}
\xrightarrow{J_{F\to\xi}^T}
f_{\rm rod\ strain}
\xrightarrow{J_A^T}
f_q.
$$

`ShellPointWrenchForceField` 则是根据指定 strip 位置直接构造广义载荷。两种方式都必须满足同一个虚功条件

$$
\delta W=f_q^T\delta q.
$$

它们只是在“用户把载荷施加在哪里”这一点上不同，而不改变 shell 的平衡方程。

### 20.2 通过 `ShellFrameGravityForceField` 施加重力

这个 component 明确是一个 **force-only** 的重力实现：

$$
f_i=m_i g,
\qquad
\sum_i m_i=m_{\rm total}.
$$

`totalMass` 以及可选的归一化 `massWeights` 决定重力在选中 frame indices 上的分配。它读取 `root.gravity`，不额外添加 frame mass matrix，`addDForce` 为零，`addKToMatrix` 也为零。其势能为

$$
V_g=-\sum_i m_i g^Tr_i.
$$

因此，可以也应该在使用 `CosseratMass` 作为全部惯性来源的同时，仍然采用 frame-based gravity。这和给 frame 直接挂一个 `UniformMass` 完全不同。重力分配是连续重力积分的近似，所以 frame 权重应与每个 frame 所代表的 shell area 一致。

### 20.3 通过 `CosseratMass` 施加 Gauss 一致重力

设置

```python
enableConsistentGravity=True
```

后，`CosseratMass` 在质量矩阵所用的每个 Gauss 点计算

$$
a_{g,b}=\begin{bmatrix}0&R_g^Tg\end{bmatrix}^T,
$$

并装配

$$
f_g=\sum_gw_g\zeta_g\mathcal M_Aa_{g,b}.
$$

这里的 $w_g$、$\zeta_g$、$\mathcal M_A$、$\rho$、$h$ 和 `massScale` 与 $M(q)$ 及 convective 项共用同一实现。该路径直接作用于 shell strain 自由度，因此启用时不能再创建 `ShellFrameGravityForceField`。`lastGravityForce` 可在 `enableDiagnostics=true` 时输出最近一次装配的广义重力。

### 20.4 碰撞力的传递路径

要让接触力真正作用到 shell，需要在带有非零转置的 mapping 下放置 collision surface：

```text
collision point force
  -> ShellFrameMapping::applyJT
  -> Rigid3d frame wrench
  -> Frames2StrainCosseratMapping::applyJT
  -> rod strain force
  -> StrainAssemblyMapping::applyJT
  -> shell generalized force
```

这是一个 mapping / constraint 路径，不是 $E_{\rm int}$ 里的新项。SOFA 的碰撞响应是在 free motion 之后求解的，其约束修正取决于所选的 collision pipeline 和 solver。

`ShellGaussPointMapping` 目前不能代替这条链路，因为它的转置是空的。它只能安全用于显示。

## 21. ForceField overlay 与渲染网格

SOFA 中启用 `showForceFields` 时看到的彩色 shell，来自 `ShellHookeLawForceField::draw`，不是 scene 里的 `OglModel`。

对每个显示采样点，它会根据 `drawColorQuantity = strainNorm | energyDensity` 计算

$$
s_g=\|\Xi_g-\Xi_{0,g}\|,
$$

或者

$$
s_g=\frac12(\Xi_g-\Xi_{0,g})^TH(\Xi_g-\Xi_{0,g}).
$$

PCS strain 在 axial sections 之间本来就是不连续的。如果直接每个 section 画一个常量颜色，就会出现块状分层。因此 overlay 会做 **仅用于显示的节点恢复**：

$$
s_i^{\rm node}=
\frac12
\left(s_{i^-}+s_{i^+}\right)
$$

对内部 section 界面做平均，其中 $i^-$ 和 $i^+$ 是左右两侧的一侧极限。在 section $k$ 内，设局部坐标为 $a\in[0,1]$，则显示值为

$$
s_{\rm draw}(a)=(1-a)s_k^{\rm node}+a s_{k+1}^{\rm node}.
$$

这样会让颜色场看起来连续。但它不会修改 $\Xi$、$H$、$B$、$M$、$c$、force、tangent，或者求解器真正使用的任何 Gauss 点值。可选的采样数只影响渲染密度。

scene 里的 `OglModel`、collision mesh 和 ForceField overlay 是三个不同对象。overlay 变平滑，并不表示 mechanical PCS strain 变成了高阶，也不表示 collision mesh 被细化了。

## 22. 实际调试与数值检查

### 22.1 参考状态检查

在没有重力和外载时，在场景 rest state 评估组装值。期望结果为

$$
\Delta\Xi_g=0,
\qquad
E_{\rm int}=0,
\qquad
r_{\rm int}=0
$$

到浮点误差范围内。如果一个弯曲圆柱在参考构型下就有非零弹性能，通常问题出在参考 pose、seam 方向或 rest strain 布局不一致，而不是缺少阻尼。

### 22.2 弹性 residual 的方向导数检查

对一个随机归一化扰动 $d$，比较

$$
\frac{E(q+\varepsilon d)-E(q-\varepsilon d)}{2\varepsilon}
$$

和

$$
d^Tr_{\rm int}(q).
$$

相对误差应随着 $\varepsilon$ 下降，直到浮点消减开始占主导。这个测试检查 residual 和 energy 的一致性，不涉及近似 tangent 是否完整。

对 tangent，比较

$$
\frac{r_{\rm int}(q+\varepsilon d)-r_{\rm int}(q-\varepsilon d)}{2\varepsilon}
$$

和 $K d$。如果只启用了 material tangent，那么第二个测试出现差异是可以预期的；它反映的是被省略的 geometric Hessian 项。

### 22.3 动量和重力的 sanity check

只有 internal forces 时，映射后的 frame wrench 总和不应出现无法解释的外部合力。启用 `ShellFrameGravityForceField` 后，应验证

$$
\sum_i f_i=m_{\rm total}g.
$$

如果 frame gravity 和 shell inertia 给出的振荡行为不同，不要直接得出 `CosseratMass` 被替换掉了这样的结论。应先检查重力权重、边界条件、阻尼，以及重力载荷是 frame quadrature 近似，而 $M(q)$ 是 shell Gauss 积分这一事实。

### 22.4 稳定的隐式步能证明什么

一个能够稳定运行的 scene，只能说明当前的时间步长、阻尼、线性求解器和线性化方式彼此兼容。它不能证明下面这些都一定正确：

* 反力一定正确；
* tangent 一定是完整 Newton Hessian；
* 碰撞网格一定通过非零转置 mapping 把力回传；
* frame 可视化一定与 Gauss 点 shell state 完全一致。

这些都需要前面的单独检查。
