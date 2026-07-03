# Route-C Cosserat Rod Shell: Formula, C++ Components, and SOFA Coupling

本文档说明当前 `Cosserat` plugin 中新增的 Route-C rod-shell 实现：从数学公式到 C++ 组件，再到 SOFA scene 如何和新版 Cosserat rod 耦合。

对应 scene:

```text
external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/sofa_route_c_cylinder_shell.py
```

对应验证脚本:

```text
external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/validate_sofa_route_c_diagnostics.py
```

## 1. 当前实现的目标

当前代码把 `route_c_cylinder_standalone` Python 原型中的 cylindrical shell 模型搬到 SOFA C++ 组件里，并让它接在新版 Cosserat rod 的 `Frames2StrainCosseratMapping` 后面。

简单说：

```text
Rigid3d rod frames
  -> Frames2StrainCosseratMapping
Vec6d rod strain
  -> RouteCStrainAssemblyMapping
global Route-C q
  -> RouteCShellHookeLawForceField
  -> RouteCZetaMass
  -> RouteCPointWrenchForceField
```

同时为了显示 shell 表面，还有一条 visual branch:

```text
Rigid3d rod frames
  -> RouteCCylinderShellMapping
Vec3d shell points
  -> OglModel
```

这个实现不使用 `BeamHookeLawForceField`。`BeamHookeLawForceField` 是 Cosserat beam 自己的 section Hooke law；当前 Route-C shell 的内能由 `RouteCShellHookeLawForceField` 单独计算。

## 2. 新增文件总览

### Mapping

```text
external/Cosserat/src/Cosserat/mapping/RouteCStrainAssemblyMapping.h
external/Cosserat/src/Cosserat/mapping/RouteCStrainAssemblyMapping.inl
external/Cosserat/src/Cosserat/mapping/RouteCStrainAssemblyMapping.cpp

external/Cosserat/src/Cosserat/mapping/RouteCCylinderShellMapping.h
external/Cosserat/src/Cosserat/mapping/RouteCCylinderShellMapping.inl
external/Cosserat/src/Cosserat/mapping/RouteCCylinderShellMapping.cpp
```

### ForceField

```text
external/Cosserat/src/Cosserat/forcefield/standard/RouteCShellHookeLawForceField.h
external/Cosserat/src/Cosserat/forcefield/standard/RouteCShellHookeLawForceField.cpp

external/Cosserat/src/Cosserat/forcefield/standard/RouteCPointWrenchForceField.h
external/Cosserat/src/Cosserat/forcefield/standard/RouteCPointWrenchForceField.cpp
```

### Mass

```text
external/Cosserat/src/Cosserat/mass/RouteCZetaMass.h
external/Cosserat/src/Cosserat/mass/RouteCZetaMass.cpp
```

### 注册

```text
external/Cosserat/src/Cosserat/initCosserat.cpp
```

在 `registerObjects()` 中注册：

```cpp
registerRouteCStrainAssemblyMapping(factory);
registerRouteCCylinderShellMapping(factory);
registerRouteCShellHookeLawForceField(factory);
registerRouteCPointWrenchForceField(factory);
registerRouteCZetaMass(factory);
```

所以 Python scene 中加载：

```python
root.addObject("RequiredPlugin", pluginName="Cosserat")
```

后就可以直接创建这些组件。

## 3. 当前 scene 的默认模式

当前 scene 文件顶部显式写了快速模式：

```python
ROUTE_C_TIME_INTEGRATOR = "explicit"
ROUTE_C_SHELL_MODEL = "linear"
ROUTE_C_MASS_MODEL = "diagonal"
```

含义是：

- `explicit`: 使用 `EulerExplicitSolver`，但仍保留 `CGLinearSolver` 以满足 mapped mass 的求解需求。
- `linear`: shell stiffness 使用 reference q 处的一阶线性化。
- `diagonal`: mass 使用 q-space 常量对角质量，不走 zeta mass projection。

如果要回到更接近 Python 原型的完整模型，可以在 scene 顶部改成：

```python
ROUTE_C_TIME_INTEGRATOR = "implicit"
ROUTE_C_SHELL_MODEL = "nonlinear"
ROUTE_C_MASS_MODEL = "zeta"
```

注意：验证脚本默认验证的是完整 nonlinear shell + zeta mass 公式，不验证快速近似模型。

## 4. 全局状态 q 的定义

设：

$$
N_r = \text{number of rods}, \qquad N_s = \text{number of sections per rod}
$$

当前 scene 中：

$$
N_r = 6, \qquad N_s = 6
$$

每根 rod 的每个 section 用一个 `Vec6d` strain 表示：

$$
q_{a,k} = \xi_{a,k}
=
\begin{bmatrix}
\kappa_{a,k} \\
\Gamma_{a,k}
\end{bmatrix}
\in \mathbb{R}^6
$$

其中：

$$
\kappa_{a,k} \in \mathbb{R}^3
$$

是 angular strain / curvature，

$$
\Gamma_{a,k} \in \mathbb{R}^3
$$

是 translational strain。

全局 Route-C q 按 rod-major、section-major 排列：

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
\in \mathbb{R}^{6N_rN_s}
$$

C++ 中对应的线性 index 是：

$$
\text{index}(a,k,c) = 6(aN_s+k)+c
$$

其中：

$$
a = \text{rod index}, \qquad k = \text{section index}, \qquad c = 0,\ldots,5
$$

## 5. 和新版 Cosserat rod 的耦合方式

### 5.1 Rod frames 到 strain

新版 rod 本身在 scene 里仍然使用 `Rigid3d` frames：

```python
FramesMO = MechanicalObject(template="Rigid3d")
```

每根 rod 通过已有组件：

```python
Frames2StrainCosseratMapping(...)
```

输出 `Vec6d` strain:

```python
cosserat_state = MechanicalObject(template="Vec6d")
```

这个步骤属于原 Cosserat plugin 的新版 rod formulation。Route-C shell 不直接修改 `Frames2StrainCosseratMapping`，而是把它的输出作为 shell 的 q 输入。

### 5.2 多根 rod strain 拼成 Route-C q

新增 `RouteCStrainAssemblyMapping` 把 6 根 rod 的 strain state 拼接成一个全局 q：

```python
RouteCStrainAssemblyMapping(
    template="Vec6d",
    input=" ".join(strain.getLinkPath() for strain in rod_strains),
    output=route_c_q_mo.getLinkPath(),
)
```

对应 C++ 类：

```cpp
template<class T>
class RouteCStrainAssemblyMapping : public sofa::core::MultiMapping<T, T>
```

这个 mapping 的数学形式就是：

$$
q = A
\begin{bmatrix}
q^{(0)} \\
q^{(1)} \\
\vdots \\
q^{(N_r-1)}
\end{bmatrix}
$$

这里的 $A$ 实际上只是拼接和重排；当前实现中没有数值混合。

### 5.3 Force 如何回传到 rod

Route-C shell 的 forcefield 都作用在：

```text
solver/route_c_shell_q/q
```

SOFA 反向传播 force 时：

```text
RouteCShellHookeLawForceField / RouteCZetaMass / RouteCPointWrenchForceField
  -> force on global q
  -> RouteCStrainAssemblyMapping::applyJT
  -> split force back to each rod strain state
  -> Frames2StrainCosseratMapping::applyJT
  -> force on Rigid3d rod frames
```

所以物理上 shell force 最终仍然作用到 Cosserat rod frames 上。这个耦合依靠 SOFA 的 mapping chain 完成。

### 5.4 和原 Cosserat plugin 组件的关系

原 Cosserat plugin 里已有多种 rod 相关组件。Route-C 没有替换这些组件，而是在新版 `Frames2StrainCosseratMapping` 的 strain 输出之后增加 shell energy、zeta mass、外载和可视化 mapping。

当前 Route-C standalone demo 的主链路是：

```text
Rigid3d rod frames
  -> Frames2StrainCosseratMapping
  -> Vec6d strain per rod
  -> RouteCStrainAssemblyMapping
  -> global Route-C q
  -> RouteCShellHookeLawForceField / RouteCZetaMass / RouteCPointWrenchForceField
```

对 force 来说，反向链路是：

$$
f_{\text{frames}}
=
J_{\text{frames}\to\epsilon}^{T}
A^{T}
f_q
$$

其中：

$$
f_q
=
f_q^{\text{shell}}
+ f_q^{\text{mass/gravity}}
+ f_q^{\text{load}}
$$

如果 scene 里同时打开原 Cosserat rod 的材料或驱动组件，那么每个 strain section 上的总力可以理解为：

$$
f_{\epsilon,k}^{\text{total}}
=
f_{\epsilon,k}^{\text{rod}}
+ f_{\epsilon,k}^{\text{actuation}}
+ A_k^T f_q^{\text{Route-C}}
$$

这里 $A_k^T$ 是 `RouteCStrainAssemblyMapping::applyJT()` 对第 $k$ 个 section 的 force 拆分。

#### Frames2StrainCosseratMapping

`Frames2StrainCosseratMapping` 是当前 demo 直接使用的新版 rod 组件。它把相邻 `Rigid3d` frames 的相对运动转成 piecewise strain：

$$
\epsilon_k =
\begin{bmatrix}
\kappa_k \\
\Gamma_k
\end{bmatrix}
\in \mathbb{R}^6
$$

Route-C 组件只读取这个输出，不在内部重新定义 rod frame 自由度。因此 SOFA 仍然负责：

$$
\delta \epsilon = J_{\epsilon x}\delta x
$$

以及反向力传播：

$$
f_x = J_{\epsilon x}^{T} f_{\epsilon}
$$

这里 $x$ 是 `Rigid3d` frame 坐标，$\epsilon$ 是 `Vec6d` strain。

#### HookeSeratPCSForceField

`HookeSeratPCSForceField` 属于原 Cosserat rod 自身的 constitutive force field。它通常描述单根 rod 的内部 Hooke 能量：

$$
E_{\text{rod}}
=
\frac12
\sum_k
(\epsilon_k-\epsilon_{0,k})^T
K_{\text{rod},k}
(\epsilon_k-\epsilon_{0,k})
$$

它的作用对象是 rod strain，不是 cylinder shell strip。Route-C shell 的能量是跨 rod、跨圆周 strip 的二维 shell 能量：

$$
E_{\text{shell}}
=
\frac12
\sum_{e,g}
w_g A_e
(\Xi_{e,g}-\Xi_{e,g}^{0})^T
H
(\Xi_{e,g}-\Xi_{e,g}^{0})
$$

所以当前实现没有把 shell stiffness 塞进 `HookeSeratPCSForceField`，而是单独写成：

```cpp
RouteCShellHookeLawForceField
```

这样做的原因是 shell 的 $\Xi$ 同时依赖两根相邻 rods：

$$
\Xi_{e,g}
=
\Xi(q_{a,k},q_{a,k+1},q_{b,k},q_{b,k+1})
$$

而普通 rod Hooke forcefield 主要是单根 rod、单 section 的内部刚度。把跨 rod 的 shell coupling 放到独立 forcefield 中更直接，也更接近原 Python prototype。

#### BeamHookeLawForceField

`BeamHookeLawForceField` 不用于当前 Route-C shell demo。它可以用于普通 beam/rod 内部弹性，但我们的 shell stiffness 来自 `RouteCShellHookeLawForceField`。因此当前路线是：

$$
E_{\text{total}}
=
E_{\text{shell}}
+ E_{\text{load}}
+ T_{\text{zeta}}
$$

如果用户额外启用 rod 本体 Hooke 材料，则总势能变成：

$$
E_{\text{total}}
=
E_{\text{rod}}
+ E_{\text{shell}}
+ E_{\text{load}}
$$

但这不是当前 standalone demo 的默认选择。

#### CosseratInternalActuation

`CosseratInternalActuation` 是原 Cosserat plugin 的 rod 内部驱动组件。它可以和 Route-C shell 同时存在，因为它们最终都作用在 rod strain/frame 自由度上。

如果内部驱动给出一个 actuation strain 或 actuation wrench，可抽象写成：

$$
f_{\epsilon,k}^{\text{actuation}}
=
g(\epsilon_k, u_k)
$$

Route-C shell 不需要知道 $u_k$ 的具体含义；SOFA 会把两个组件的 force 累加：

$$
f_{\epsilon,k}^{\text{total}}
=
f_{\epsilon,k}^{\text{actuation}}
+ A_k^T f_q^{\text{shell}}
$$

所以后续如果要做主动 rod-shell，可以在同一套 scene 里增加 `CosseratInternalActuation`，不需要改 shell forcefield 的数学结构。

#### DiscreteCosseratMapping

`DiscreteCosseratMapping` 是原 Cosserat examples 中常见的 rod mapping，用于把 Cosserat 参数映射到离散 frames 或几何点。当前 Route-C demo 使用的是 `Frames2StrainCosseratMapping` 这条新版链路，所以 `DiscreteCosseratMapping` 没有放在当前 scene 主链路里。

如果未来改成传统链路：

```text
strain/control DOFs
  -> DiscreteCosseratMapping
  -> Rigid3d frames
```

那么 Route-C shell 需要重新选择挂载位置。当前实现选择在 `Frames2StrainCosseratMapping` 后面取 strain，是为了直接复用：

$$
q = \epsilon
$$

而不是从 frames 或控制点重新估算 strain。

#### Strain2RigidCosseratMapping

`Strain2RigidCosseratMapping` 的方向和当前 Route-C demo 使用的 `Frames2StrainCosseratMapping` 相反。它通常从 strain 生成 rigid frames：

$$
\epsilon \longrightarrow x_{\text{frames}}
$$

当前 demo 是：

$$
x_{\text{frames}} \longrightarrow \epsilon \longrightarrow q_{\text{Route-C}}
$$

因此 `Strain2RigidCosseratMapping` 不是当前 scene 的直接依赖。若以后希望 Route-C 的 primary DOF 直接是 strain，而不是 rigid frames，可以考虑：

```text
Route-C q / strain DOFs
  -> Strain2RigidCosseratMapping
  -> Rigid3d visualization/collision frames
```

那样 shell forcefield 可以直接作用在 primary strain DOF 上，mapping 链会更短；但约束、边界条件和可视化节点需要重新组织。

## 6. Rod kinematics used by Route-C formulas

Route-C C++ 组件内部把每根 rod 的 strain q 当作 piecewise constant strain。设 rod $a$ 在 section $k$ 的局部坐标为：

$$
s \in [0,L_k]
$$

其中：

$$
L_k = x_{k+1} - x_k
$$

该 section 内 pose 用 $SE(3)$ 指数映射积分：

$$
g_a(x_k+s)
=
g^{\text{start}}_{a,k}
\operatorname{Exp}_{SE(3)}(s\hat{\xi}_{a,k})
$$

其中：

$$
g =
\begin{bmatrix}
R & r \\
0 & 1
\end{bmatrix}
$$

C++ 对应函数：

```cpp
se3Exp()
rodStartPoses()
rodStateAtX()
```

`rodStartPoses()` 从 rod base 开始逐 section 积分，得到每个 section 起点的 $g^{\text{start}}_{a,k}$。

## 7. Shell strip geometry

圆柱 shell 由相邻两根 rods 之间的 strip 构成。

`geometryMode="plate"` 时，shell 必须是 open strip chain。代码会强制：

$$
\text{closed}_{\text{effective}} = \text{False}
$$

也就是说，不会添加最后一根 rod 到第一根 rod 的 closing strip。否则平板会被错误地闭合成一个重叠/自交的 shell band，重力下容易出现向后翻转、非物理弯曲甚至数值崩溃。

这件事同时在 Python scene 和 C++ 组件中处理：

```python
closed=_effective_shell_closed()
```

其中：

$$
\text{closed}_{\text{effective}}
=
\text{closed}
\land
\left(\text{geometryMode} \neq \text{"plate"}\right)
$$

因此即使 scene 顶部保留 `SHELL_CLOSED = True` 作为圆柱默认值，只要 `SHELL_GEOMETRY = "plate"`，`ShellHookeLawForceField`、`CosseratMass`、`ShellGaussPointMapping` 和 `ShellPointWrenchForceField` 都会按 open strip chain 使用。

对 strip 上一个 Gauss point，设左 rod pose 为：

$$
g_L = (R_L,r_L)
$$

右 rod pose 为：

$$
g_R = (R_R,r_R)
$$

横向插值坐标：

$$
\lambda \in [0,1]
$$

strip 宽度：

$$
h = \|r_R^0 - r_L^0\|
$$

相对旋转：

$$
C = R_L^T R_R
$$

旋转向量：

$$
\theta = \log(C)
$$

横向插值旋转：

$$
A_\lambda = \exp(\lambda \hat{\theta})
$$

shell Gauss point 的旋转和位置是：

$$
R = R_L A_\lambda
$$

$$
r = (1-\lambda)r_L + \lambda r_R
$$

C++ 对应函数：

```cpp
shellStrain()
so3Log()
so3Exp()
```

## 8. Shell strain Xi 的构造

Route-C shell 在每个 Gauss point 上构造 12 维 shell strain：

$$
\Xi =
\begin{bmatrix}
\xi_1 \\
\xi_2
\end{bmatrix}
\in \mathbb{R}^{12}
$$

其中：

$$
\xi_1 =
\begin{bmatrix}
\kappa_1 \\
\Gamma_1
\end{bmatrix}
,\qquad
\xi_2 =
\begin{bmatrix}
\kappa_2 \\
\Gamma_2
\end{bmatrix}
$$

左、右 rod 当前 section 的 strain 分别是：

$$
\xi_L =
\begin{bmatrix}
\kappa_L \\
\Gamma_L
\end{bmatrix},
\qquad
\xi_R =
\begin{bmatrix}
\kappa_R \\
\Gamma_R
\end{bmatrix}
$$

令 $J_r(\cdot)$ 是 $SO(3)$ right Jacobian，$J_r^{-1}(\cdot)$ 是其逆。代码中对应：

```cpp
so3RightJacobian()
so3RightJacobianInv()
```

先计算：

$$
\theta_s =
J_r^{-1}(\theta)
\left(
\kappa_R - C^T \kappa_L
\right)
$$

轴向曲率项：

$$
\kappa_1
=
A_\lambda^T \kappa_L
+
J_r(\lambda\theta)
\left(
\lambda\theta_s
\right)
$$

轴向平移 strain：

$$
\Gamma_1
=
R^T
\left[
(1-\lambda)R_L\Gamma_L
+
\lambda R_R\Gamma_R
\right]
$$

横向曲率项：

$$
\kappa_2 = \frac{\theta}{h}
$$

横向平移 strain：

$$
\Gamma_2
=
R^T
\frac{r_R-r_L}{h}
$$

C++ 对应函数：

```cpp
RouteCShellHookeLawForceField::Impl::shellStrain()
```

这个函数输出：

```cpp
ShellState::xi1
ShellState::xi2
ShellState::Xi
```

## 9. Reference strain

初始化时，C++ 会在 rest q 上计算每个 Gauss point 的 reference strain：

$$
\Xi_{\text{ref},g} = \Xi_g(q_0)
$$

其中：

$$
q_0 = \text{rest q}
$$

C++ 对应：

```cpp
RouteCShellHookeLawForceField::Impl::buildReference()
```

`init()` 和 `reinit()` 中都会调用它。

## 10. Shell Hooke material matrix H

shell energy 使用 12 维材料矩阵：

$$
H \in \mathbb{R}^{12\times 12}
$$

C++ 中由：

```cpp
makeH(E, nu, t, alphaS, alphaT)
```

构造。

参数：

$$
E = \text{Young modulus}
$$

$$
\nu = \text{Poisson ratio}
$$

$$
t = \text{shell thickness}
$$

$$
\alpha_s = \text{shear correction}
$$

$$
\alpha_t = \text{drilling correction}
$$

代码中先构造：

$$
G = \frac{E}{2(1+\nu)}
$$

$$
C_m = \frac{Et}{1-\nu^2}
$$

$$
D_b = \frac{Et^3}{12(1-\nu^2)}
$$

然后用选择矩阵 $M_m,M_b,M_s,M_d$ 把 membrane、bending、shear、drilling 项投影到 12 维 strain 空间：

$$
H
=
M_m^T K_m M_m
+
M_b^T K_b M_b
+
M_s^T K_s M_s
+
M_d^T K_d M_d
$$

最后做对称化：

$$
H \leftarrow \frac{1}{2}(H+H^T)
$$

C++ 对应：

```cpp
Mat12d makeH(...)
```

## 11. Nonlinear shell energy, residual, tangent

完整 nonlinear shell energy:

$$
E(q)
=
\frac{1}{2}
\sum_g
w_g
\left(
\Xi_g(q)-\Xi_{\text{ref},g}
\right)^T
H
\left(
\Xi_g(q)-\Xi_{\text{ref},g}
\right)
$$

其中 $g$ 遍历所有 shell Gauss points。

定义 stress-like 量：

$$
S_g
=
H
\left(
\Xi_g(q)-\Xi_{\text{ref},g}
\right)
$$

代码里叫：

```cpp
Vec12d S
```

generalized internal residual:

$$
r(q)
=
\frac{\partial E}{\partial q}
$$

代码里通过 zeta/Taylor 路径计算：

$$
r(q)
=
\sum_g
w_g
B_{\zeta,g}^T
S_g
$$

C++ 对应：

```cpp
buildCacheFirst()
addForceOnly()
```

material tangent:

$$
K_{\text{mat}}(q)
=
\sum_g
w_g
B_{\zeta,g}^T
H
B_{\text{pcs},g}
$$

geometric tangent:

$$
K_{\text{geo}}(q)
=
\sum_g
w_g
K_{\text{geo},g}(S_g,q)
$$

总 tangent:

$$
K(q)
=
K_{\text{mat}}(q)
+
K_{\text{geo}}(q)
$$

C++ 对应：

```cpp
buildCacheSecond()
jacobianXiAnalyticLocal()
kgeoFromCache()
addForceAndTangent()
```

### Bzeta 和 Bpcs 的含义

`Bzeta` 是沿 Python 原型 Taylor1 zeta 推导出来的 generalized force projection，用于 residual。

`Bpcs` 是 analytic derivative：

$$
B_{\text{pcs}}
=
\frac{\partial \Xi}{\partial q}
$$

用于 material tangent。

代码里二者都保留，是为了和 Python 原型的 residual/tangent 保持一致。

## 12. SOFA force 符号

Python 公式里的 internal residual 是：

$$
r(q) = \frac{\partial E}{\partial q}
$$

但 SOFA forcefield 写入的是力：

$$
f_{\text{SOFA}} = -r(q)
$$

所以 C++ 中：

```cpp
vec6ToDerivSubtract(...)
```

对应：

$$
f_{\text{SOFA}} \mathrel{+}= -r(q)
$$

微分力：

$$
\delta f_{\text{SOFA}}
=
-K(q)\delta q
$$

C++ 对应：

```cpp
RouteCShellHookeLawForceField::addDForce()
RouteCShellHookeLawForceField::addKToMatrix()
```

## 13. Shell 一阶线性化模式

当前主 scene 的默认是 moving Taylor 一阶线性化：

```python
SHELL_STIFFNESS_MODEL = "updated_linear"
UPDATED_LINEARIZATION_REFRESH_STEPS = 5
UPDATED_LINEARIZATION_REFRESH_THRESHOLD = 0.05
```

它不是旧的固定 \(q_0\) 线性化，而是围绕不断刷新的当前展开点 \(\bar q\) 做一阶 Taylor。完整精确模型仍然可以手动打开：

```python
SHELL_STIFFNESS_MODEL = "nonlinear"
```

旧的 reference 线性化只适合小变形预览：

```python
SHELL_STIFFNESS_MODEL = "linear"
```

这会设置：

```cpp
d_useLinearizedStiffness = true
```

### 13.1 完整模型

完整 nonlinear 模型每步都重新计算：

$$
\Xi_g(q),\quad B_{\zeta,g}(q),\quad B_{\text{pcs},g}(q),\quad K_{\text{geo},g}(q)
$$

因此：

$$
r(q) = \sum_g w_g B_{\zeta,g}(q)^T S_g(q)
$$

$$
K(q) = K_{\text{mat}}(q) + K_{\text{geo}}(q)
$$

### 13.2 Moving Taylor 一阶线性化

moving Taylor 模型选择一个当前附近的展开点：

$$
\bar q
$$

在这个点上装配一次完整 nonlinear residual 和 tangent：

$$
\bar r = r(\bar q)
$$

$$
\bar K = K(\bar q)
$$

然后在若干步内使用一阶 Taylor：

$$
\Delta q = q-\bar q
$$

$$
r_{\text{upd-lin}}(q)
\approx
\bar r + \bar K \Delta q
$$

能量使用二阶一致形式：

$$
E_{\text{upd-lin}}(q)
\approx
E(\bar q)
+
\bar r^T\Delta q
+
\frac12
\Delta q^T
\bar K
\Delta q
$$

切线为：

$$
K_{\text{upd-lin}} = \bar K
$$

当以下任一条件满足时刷新 \(\bar q\)：

$$
\text{age} \ge \text{UPDATED\_LINEARIZATION\_REFRESH\_STEPS}
$$

或：

$$
\|q-\bar q\|_\infty
\ge
\text{UPDATED\_LINEARIZATION\_REFRESH\_THRESHOLD}
$$

当前默认：

$$
\text{UPDATED\_LINEARIZATION\_REFRESH\_STEPS}=5
$$

$$
\text{UPDATED\_LINEARIZATION\_REFRESH\_THRESHOLD}=0.05
$$

同样的 moving Taylor 思路也用于 distributed gravity generalized force：

$$
g_q(q)
\approx
g_q(\bar q)
+
G_q(\bar q)
(q-\bar q)
$$

其中 \(G_q(\bar q)\) 是当前实现已有的 analytic gravity tangent。这样不是把重力冻结在初始构型，而是在当前局部邻域内近似。

### 13.2.1 Shell energy/tangent 的 C++ 精确加速

`ShellHookeLawForceField` 的 shell energy / residual / tangent 仍然使用同一套 Gauss 公式：

$$
E(q)
=
\sum_g
\frac12
w_g
\Delta \Xi_g(q)^T
H
\Delta \Xi_g(q)
$$

$$
r(q)
=
\sum_g
w_g
B_{\zeta,g}(q)^T
H
\Delta \Xi_g(q)
$$

$$
K(q)
=
\sum_g
w_g
\left[
B_{\zeta,g}(q)^T
H
B_{\text{pcs},g}(q)
+
K_{\text{geo},g}(q)
\right]
$$

现在 C++ 的加速点不是改公式，而是减少重复计算：

```cpp
buildRodPointCache(q, starts)
buildExactPointStepCache(q)
multiplyTangentByRodBlocks(K, dx)
addTangentRodBlocksToMatrix(...)
```

每个 Gauss 点原来会重复计算 rod 中间位姿：

$$
g_a(x_g)
=
g_a(x_i)
\exp(\xi_{a,i}s_g)
$$

现在同一 step 内按 rod / section / Gauss 轴向点缓存：

$$
\{g_a(s_g)\}_{a,i,g_s}
$$

exact \(B_{\text{pcs}}\) 里需要的局部步长：

$$
P_a(s_g)=\operatorname{Ad}_{\exp(-s_g\xi_{a,i})}
$$

$$
J_a(s_g)=s_g J_r(s_g\xi_{a,i})
$$

也改成 step 级缓存，而不是每个 strip 的每个 Gauss 点重复求。另一个优化是去掉稀疏 \(d\xi\) 矩阵的反复分配。数学上原来做：

$$
\zeta_{\text{end}}
=
\zeta_{\text{start}}M^T
+
D_{\xi}N^T
$$

其中 \(D_{\xi}\in\mathbb{R}^{m\times 6}\) 只有 6 个非零项。现在 C++ 直接把 \(N\) 的列加到对应自由度行：

```cpp
addLocalDxiNT(...)
```

因此结果逐分量相同，但少了大量小矩阵分配。

最后，全局 shell tangent 按 rod block 写入和乘法。因为每个 strip 只连接相邻两根 rod，所以：

$$
K
\equiv
\{K_{aa}, K_{ab}\}_{\text{rod self / strip cross blocks}}
$$

`addDForce` 中不再做完整 dense 乘法：

$$
\delta f
=
K\delta q
$$

而是做：

$$
(\delta f)_a
=
K_{aa}\delta q_a
+
\sum_{b\in\mathcal{N}(a)}
K_{ab}\delta q_b
$$

`addKToMatrix` 也只写这些 self/cross blocks。这个优化是 exact block pattern，不是 diagonal mass，也不是冻结刚度。

对完整 `SHELL_STIFFNESS_MODEL="nonlinear"`，6 rods / 8 sections 的当前实测结果是：

```text
baseline nonlinear exact tangent     ~114 ms/step
compact exact nonlinear path          ~58--63 ms/step
```

当前 compact exact nonlinear path 包括：

```text
global tangent self/cross block 写入和 K*dq block 乘法
Gauss 点 rod pose cache
exact zeta point-step cache
SO(3) right-Jacobian 方向导数 cache
compact prefix-row local kernel
compact 几何刚度左右 block 存储
per-rod compact trace cache
CosseratMass zeta block mass 的 rod-local first trace
8 worker parallel assembly
```

这些都是 exact 优化：没有使用 material-only tangent，没有改 diagonal mass，也没有冻结 \(M(q)\) 或 \(K(q)\)。完整 nonlinear 的剩余主要耗时仍在每个 Gauss 点的局部解析导数：

$$
B_{\text{pcs},g}(q)
$$

以及几何刚度：

$$
K_{\text{geo},g}(q)
$$

其中 `jacobianXiAnalyticCompact(...)` 仍然逐列形成 \(B_{\text{pcs}}\)，`kgeoFromCompactCache(...)` 仍然要组装二阶 zeta 几何项。若坚持完整 nonlinear residual 和完整 analytic tangent，再往下提速需要继续把这些局部小矩阵 kernel 做成更固定尺寸的手写 block kernel，或者进一步推导更紧的闭式局部 Hessian。仅靠线程数、全局 block 写入、或 solver tolerance 不能稳定达到 \(2\times\)。

### 13.3 Reference q0 线性化模型

旧 `linear` 模型只在 reference q 处计算一次 tangent：

$$
q_0 = \text{rest q}
$$

$$
K_0 = K(q_0)
$$

由于 reference 下：

$$
\Xi_g(q_0)-\Xi_{\text{ref},g}=0
$$

所以 stress-like 量为零：

$$
S_g(q_0)=0
$$

因此 reference 处的 geometric stiffness 为零，当前实现缓存的是 reference 处 material tangent：

$$
K_0 \approx K_{\text{mat}}(q_0)
$$

之后每步使用：

$$
\Delta q = q-q_0
$$

$$
r_{\text{lin}}(q) = K_0\Delta q
$$

$$
E_{\text{lin}}(q)
=
\frac{1}{2}
\Delta q^T K_0 \Delta q
$$

$$
K_{\text{lin}} = K_0
$$

SOFA 写入：

$$
f_{\text{SOFA}} = -K_0(q-q_0)
$$

$$
\delta f_{\text{SOFA}} = -K_0\delta q
$$

C++ 对应：

```cpp
ShellHookeLawForceField::Impl::buildReference()
ShellHookeLawForceField::Impl::assembleLinearized()
ShellHookeLawForceField::Impl::assembleCached()
```

### 13.4 线性化的意义

线性化后，不再每步做所有 Gauss point 的 nonlinear shell 装配，而是在展开点附近复用 \(\bar K\)。速度会提高。

代价是：它仍然是局部近似，不等价于每步完整 nonlinear shell energy。`updated_linear` 的误差由刷新步数和阈值控制。旧的 `linear` 固定在 \(q_0\)，对 open plate/cantilever 这种会发生大转角的例子会破坏横向膜/剪切约束的几何一致性，表现为相邻 rods 的 3D 间距逐步散开，因此不再作为 plate 默认。

## 14. 连续域 zeta 动力学推导

这一节先写连续域形式，再说明 C++ 里怎么离散。这里的目标是解释完整 zeta 动力学里的：

$$
M(q),\qquad
\eta,\qquad
c_Z,\qquad
c_{\operatorname{ad}}
$$

以及它们和“科氏力/离心力/陀螺项”之间的关系。

### 14.1 连续 shell 点的 body velocity

设 shell 的连续积分域为：

$$
\Omega
$$

其中一个材料点记为：

$$
X \in \Omega
$$

当前构型由 generalized strain coordinates \(q\) 决定：

$$
g(X,q) \in SE(3)
$$

在 body frame 下，该点的 twist / body velocity 定义为：

$$
\eta(X,q,\dot q)
=
\left(
g^{-1}\dot g
\right)^\vee
\in \mathbb{R}^{6}
$$

代码采用的 6 维顺序是：

$$
\eta
=
\begin{bmatrix}
\omega \\
v
\end{bmatrix}
$$

其中：

$$
\omega \in \mathbb{R}^3
$$

是 body angular velocity，

$$
v \in \mathbb{R}^3
$$

是 body translational velocity。

zeta 投影矩阵把 generalized velocity 投影成这个局部 body velocity：

$$
\eta(X,q,\dot q)
=
Z_\zeta(X,q)^T
\dot q_a
$$

这里：

$$
Z_\zeta(X,q) \in \mathbb{R}^{m\times 6}
$$

$$
\dot q_a \in \mathbb{R}^{m}
$$

\(m\) 是当前 shell strip 上参与该 Gauss point 的 active DOF 数量。C++ 里 `zeta` 矩阵就是这个 \(Z_\zeta\)。

### 14.2 连续 kinetic energy 和 mass operator

每单位面积的 6x6 inertia 写成：

$$
M_6
=
\operatorname{diag}
\left(
J,\,
J,\,
\alpha_d J,\,
m,\,
m,\,
m
\right)
$$

其中：

$$
J = \frac{\rho t^3}{12}
$$

$$
m = \rho t
$$

如果 scene 里使用 `massScale`，实际代码使用的是：

$$
M_6
\leftarrow
\text{massScale}\,M_6
$$

连续 kinetic energy 为：

$$
T(q,\dot q)
=
\frac{1}{2}
\int_\Omega
\eta(X,q,\dot q)^T
M_6
\eta(X,q,\dot q)
\,dA
$$

代入：

$$
\eta = Z_\zeta^T \dot q_a
$$

得到：

$$
T(q,\dot q)
=
\frac{1}{2}
\dot q^T
M(q)
\dot q
$$

其中连续域 zeta mass operator 是：

$$
M(q)
=
\int_\Omega
Z_\zeta(X,q)
M_6
Z_\zeta(X,q)^T
\,dA
$$

所以 \(M\) 不是常量。只要 \(Z_\zeta(X,q)\) 随当前构型 \(q\) 变，质量矩阵就随 \(q\) 变：

$$
M = M(q)
$$

### 14.3 body-frame 惯性 wrench

对 body-frame twist，局部惯性项不是只有：

$$
M_6 \dot \eta
$$

还会出现 Lie algebra 的 coadjoint 项。代码使用的局部惯性 wrench 形式是：

$$
W_{\operatorname{in}}
=
M_6\dot \eta
-
\operatorname{ad}_{\eta}^{T}
M_6\eta
$$

其中：

$$
\operatorname{ad}_{\eta}
=
\begin{bmatrix}
\widehat{\omega} & 0 \\
\widehat{v} & \widehat{\omega}
\end{bmatrix}
$$

这个

$$
-
\operatorname{ad}_{\eta}^{T}
M_6\eta
$$

就是 body-frame 下的陀螺 / 科氏 / 离心类速度二次项。严格说它不是简单的线性 \(C\dot q\)，而是一个关于 \(\dot q\) 的二次 generalized force。

### 14.4 \(\dot \eta\) 展开和 \(c_Z\)

因为：

$$
\eta
=
Z_\zeta(q)^T
\dot q_a
$$

对时间求导：

$$
\dot \eta
=
Z_\zeta(q)^T
\ddot q_a
+
\dot Z_\zeta(q,\dot q)^T
\dot q_a
$$

其中：

$$
\dot Z_\zeta(q,\dot q)
=
D_q Z_\zeta(q)[\dot q]
$$

第一项给出质量矩阵：

$$
\int_\Omega
Z_\zeta
M_6
Z_\zeta^T
\ddot q
\,dA
=
M(q)\ddot q
$$

第二项给出 zeta 的 convective 项：

$$
c_Z(q,\dot q)
=
\int_\Omega
Z_\zeta
M_6
\left(
\dot Z_\zeta^T
\dot q_a
\right)
\,dA
$$

如果显式写 Hessian contraction，则第 \(i\) 个 body 分量可以写为：

$$
(a_Z)_i
=
\dot q_a^T
Z_i
\dot q_a
$$

其中 \(Z_i\) 是 \(Z_\zeta\) 第 \(i\) 个 body 分量对 \(q\) 的二阶导数张量切片。优化后的 C++ 不显式构造这些 \(Z_i\)，而是直接传播：

$$
\dot Z_\zeta
=
D_q Z_\zeta(q)[\dot q]
$$

再计算：

$$
a_Z
=
\dot Z_\zeta^T
\dot q_a
$$

这两个写法是等价的。

### 14.5 \(c_{\operatorname{ad}}\) 和完整 generalized inertia

把 body-frame coadjoint 项投影回 generalized coordinates：

$$
c_{\operatorname{ad}}(q,\dot q)
=
-
\int_\Omega
Z_\zeta
\operatorname{ad}_{\eta}^{T}
M_6
\eta
\,dA
$$

因此完整 zeta 惯性残差是：

$$
r_{\operatorname{inertia}}
=
M(q)\ddot q
+
c_Z(q,\dot q)
+
c_{\operatorname{ad}}(q,\dot q)
$$

代码中：

$$
c(q,\dot q)
=
c_Z
+
c_{\operatorname{ad}}
$$

这就是 `convective inertia`。它包含科氏/离心/陀螺类速度二次项，但因为 \(Z_\zeta(q)\) 也随构型变化，所以不只是一项普通刚体 Coriolis。

### 14.6 连续域动力学平衡方程

连续域通过虚功投影到 generalized coordinates 后，当前模型对应的动力学形式是：

$$
M(q)\ddot q
+
c_Z(q,\dot q)
+
c_{\operatorname{ad}}(q,\dot q)
+
D\dot q
+
f_{\operatorname{int}}(q)
=
f_{\operatorname{ext}}(q)
+
f_g(q)
$$

其中：

$$
f_{\operatorname{int}}(q)
=
\frac{\partial U(q)}{\partial q}
$$

来自 shell elastic energy。若使用完整 nonlinear shell：

$$
f_{\operatorname{int}}(q)
\text{ 是 nonlinear residual}
$$

若使用线性化 shell：

$$
f_{\operatorname{int}}(q)
\approx
K_0(q-q_0)
$$

阻尼项 \(D\dot q\) 由 SOFA 的 Rayleigh damping / solver damping 设置决定；如果对应参数为零，则这个项为零。

平板模式下，`zeta` 质量和 convective inertia 会同时保留：

$$
M(q) \neq \text{constant}
$$

$$
c(q,\dot q) \neq 0
$$

但当前实现只把 convective inertia 放入 residual，没有把完整的 convective tangent 放入 implicit system。因此在 `dt=0.01`、重力和大变形振荡下，这个速度二次项相当于强非线性显式项，可能产生数值能量增长。当前 scene 对

```python
SHELL_GEOMETRY = "plate"
SHELL_MASS_MODEL = "zeta"
CONVECTIVE_INERTIA = True
SHELL_TIME_INTEGRATOR = "implicit"
```

默认不加 SOFA Rayleigh damping：

```python
IMPLICIT_RAYLEIGH_MASS = 0.0
IMPLICIT_RAYLEIGH_STIFFNESS = 0.0
```

也就是实际传给 `EulerImplicitSolver` 的值为：

$$
\alpha_{\text{used}}
=
0
$$

$$
\beta_{\text{used}}
=
0
$$

原因是 plate 默认刚度 \(E_{\text{plate}}=2\times 10^7\)，若再给 `rayleighStiffness=0.01`，刚度比例阻尼会非常大，视觉上会像“重力下落很慢”。如果后续确实需要耗散，应该从很小的值开始，例如 \(10^{-4}\sim 10^{-3}\)，而不是直接用 \(0.01\)。

### 14.7.1 平板为什么还会翻转

如果平板拓扑已经是 open strip chain，但可视化里仍然向下落很多然后翻过去，通常不是 closing strip 问题，而是默认 demo 参数太软、太重。原来的量级近似是：

$$
E = 2\times 10^5
$$

$$
\text{massScale} = 80
$$

这对长度为 \(1\)、宽度为 \(0.1\)、厚度为 \(0.01\) 的悬臂平板很软。重力加载后最大 strain 很快超过小变形范围，一阶线性化 stiffness 只会继续按初始切线拉回，不能正确描述大转角构型，所以视觉上会出现“落下、回卷、翻转”。

当前 scene 对 `geometryMode="plate"` 使用单独默认值，适配当前 demo 中接近真实重力的量级：

```python
TIME_STEP = 0.01
GRAVITY = [0, 0, -10]
SHELL_STIFFNESS_MODEL = "updated_linear"
UPDATED_LINEARIZATION_REFRESH_STEPS = 5
UPDATED_LINEARIZATION_REFRESH_THRESHOLD = 0.05
PLATE_YOUNG_MODULUS = 2.0e7
PLATE_MASS_SCALE = 20.0
MASS_LUMPED = False
MASS_LUMPING_MODE = "rowSumAbs"
MASS_NUMERICAL_EPS = 0.0
IMPLICIT_RAYLEIGH_MASS = 0.0
IMPLICIT_RAYLEIGH_STIFFNESS = 0.0
CONSTANT_GRAVITY_FORCE = REFERENCE_LINEARIZED_SHELL
UPDATED_GRAVITY_LINEARIZATION = UPDATED_LINEARIZED_SHELL
```

对应：

$$
E_{\text{plate}} = 2\times 10^7
$$

$$
\text{massScale}_{\text{plate}} = 20
$$

默认 `MASS_LUMPED=False`，也就是使用完整 zeta 质量：

$$
M(q)
=
\int_\Omega
Z_\zeta(q,x)^T
\mathcal{M}
Z_\zeta(q,x)
dA
$$

这才是当前模型对应的物理质量。`MASS_LUMPING_MODE` 只在手动把 `MASS_LUMPED=True` 时生效，是加速近似，不是默认物理模型。若把重力改小，例如：

```python
GRAVITY = [0, 0, -1]
```

可以把平板 Young 降回大约：

```python
PLATE_YOUNG_MODULUS = 2.0e6
```

否则在小重力下板会显得偏硬。

当前 implicit 模式的 SOFA Rayleigh damping 默认使用：

```python
IMPLICIT_RAYLEIGH_MASS = 0.0
IMPLICIT_RAYLEIGH_STIFFNESS = 0.0
```

阻尼越大，下弯/振荡越慢，越容易看起来“不下落”。如果需要阻尼，优先只加很小的 Rayleigh damping。如果 GUI 里看起来慢，还要区分两件事：物理位移慢，还是每个 SOFA step 计算慢。当前 C++ 已加入 shell tangent block 写入/乘法、Gauss 点位姿缓存、exact Jacobian 局部步长缓存、SO(3) Jacobian 导数缓存、compact nonlinear 局部列循环、几何刚度 block 存储、zeta mass block assembly。当前 scene 的 6 rods / 6 sections cylinder、`dt=0.01`、`UPDATED_LINEARIZATION_REFRESH_STEPS=5` 在无 GUI SofaPython benchmark 中约为：

$$
37\text{ ms/step}
$$

如果每步都刷新 moving Taylor 中心：

```python
UPDATED_LINEARIZATION_REFRESH_STEPS = 1
```

同一测试约为：

$$
55\text{ ms/step}
$$

完整 `nonlinear` 仍然会更慢，因为每个 step 都要重新装配完整 shell residual/tangent。现在的完整 nonlinear、完整 geometric tangent、完整 zeta mass 设置下，6 rods / 8 sections cylinder、8 worker、无 GUI SofaPython benchmark 大约为：

$$
58\text{--}63\text{ ms/step}
$$

这个结果没有使用 material-only tangent，没有改 diagonal mass，也没有关闭 gravity tangent。具体数值会随 CPU 负载、是否打开 GUI、碰撞管线和线性求解器设置变化。

并行参数当前推荐：

```python
PARALLEL_ASSEMBLY_THREADS = 8
PARALLEL_ASSEMBLY_MIN_GAUSS_POINTS = 64
```

对 6 rods / 8 sections，实测 8 个 worker 通常比 12/16 个更稳，4 个明显偏慢，因为每次 Gauss-point 装配都要创建任务并归并局部矩阵，线程过多会被调度、归并和缓存竞争抵消。`PARALLEL_MASS_ASSEMBLY=True` 对完整 zeta mass 有实际收益；关闭后同一测试从约 \(49\text{ ms/step}\) 变为约 \(58\text{ ms/step}\)。`CONVECTIVE_INERTIA=False` 只能小幅提速，不建议为了这点速度关闭完整动力学。

如果想让悬臂板物理上更软、更快下弯，可以调：

```python
PLATE_YOUNG_MODULUS = 1.5e7
```

或增大重力/面密度参数。不要用 `linear` shell 来追求这个效果；`linear` 只适合小变形预览。

如果只是想让 GUI 播放更快，可以调大时间步，但要重新检查稳定性。当前测试里 `dt=0.02` 会在长时间运行后进入 NaN，不建议作为完整 nonlinear zeta plate 的默认值。`dt=0.015` 能跑更久，但已经更接近不稳定边界。

```python
TIME_STEP = 0.015
```

继续降低 Young 或增大时间步都会更接近回卷翻转/数值不稳定。

如果希望整个板像自由体一样按 \(z(t)=\frac12gt^2\) 落下，而不是左端固定后弯曲，不能只看当前 strain-shell scene。当前 demo 的力学主变量是 rod strain / shell strain，不是一个带完整整体平移自由度的独立壳面片。`CLAMP_BASE=False` 只会移除根部夹持约束，不会自动变成正确自由落体面片。

当前 scene 中控制夹持的是：

```python
CLAMP_BASE = True
```

所以它是悬臂板：左端固定，重力作用后主要表现为弯曲，不是刚体自由落体。如果后续要做真正自由掉落的壳，需要额外引入整体平移/表面节点自由度及其质量，然后再把 Cosserat strain shell 与这些自由度耦合。

rod 和 rod 之间的距离在翻转后看起来变小，常见原因有三个。第一，悬臂大转角回卷后，从相机方向看宽度投影会变小；这不是实际 3D 距离一定缩小。第二，如果 \(E\) 太低，横向膜/剪切应变也会变大，真实 rod 间距会发生变化。第三，如果使用 `SHELL_STIFFNESS_MODEL="linear"`，大转角下几何非线性缺失，open plate 的相邻 rods 会真实散开。使用当前 nonlinear 配置 \(g=-10,E=2\times 10^7\) 的 120-step 测试中，相邻 rod 的 3D 间距保持在约：

$$
0.019999 \sim 0.020001
$$

也就是基本保持原始 strip 宽度 \(0.02\)。

也可以把速度二次项形式上写成：

$$
C(q,\dot q)\dot q
$$

但这个 \(C\) 不是唯一的。当前代码没有显式构造 \(C\) 矩阵，而是直接装配向量：

$$
c(q,\dot q)
=
c_Z(q,\dot q)
+
c_{\operatorname{ad}}(q,\dot q)
$$

### 14.7 SOFA 中的符号约定

SOFA 的 `Mass::addMToMatrix()` / `addMDx()` 负责：

$$
M(q)\ddot q
$$

`CosseratMass::addForce()` 负责把 gravity 和 convective inertia 作为 force 写入 SOFA 残差。代码符号是：

$$
f_{\text{SOFA}}
\mathrel{+}=
f_g
-
c
$$

也就是说，移到标准动力学方程左边后就是：

$$
M(q)\ddot q
+
c
+
f_{\operatorname{int}}
=
f_{\operatorname{ext}}
+
f_g
$$

当前隐式切线里没有完整加入：

$$
\frac{\partial c}{\partial q},
\qquad
\frac{\partial c}{\partial \dot q}
$$

也就是说，残差里有完整 \(c_Z+c_{\operatorname{ad}}\)，但求解切线对它采用 quasi-Newton 处理。

## 15. RouteCZetaMass: zeta mass 公式

完整 zeta mass 模式由：

```python
ROUTE_C_MASS_MODEL = "zeta"
```

触发。

每个 Gauss point 上，q 的小扰动通过 zeta 投影到局部 twist variation：

$$
\delta g = g\hat{\zeta}
$$

代码里 `zeta` 是矩阵：

$$
Z_\zeta \in \mathbb{R}^{m\times 6}
$$

其中 $m$ 是当前 active DOF 数量。对 active generalized velocity：

$$
\dot q_a \in \mathbb{R}^{m}
$$

局部 body velocity：

$$
\eta = Z_\zeta^T \dot q_a
$$

### 15.1 面密度惯性矩阵

C++ 中每个 Gauss point 使用 6x6 area inertia:

$$
M_6 =
\text{massScale}
\cdot
\operatorname{diag}
\left(
J,\,
J,\,
\alpha_d J,\,
m,\,
m,\,
m
\right)
$$

其中：

$$
J = \frac{\rho t^3}{12}
$$

$$
m = \rho t
$$

代码对应：

```cpp
RouteCZetaMass::Impl::areaInertiaMatrix()
```

### 15.2 Mass matrix

完整 zeta mass:

$$
M(q)
=
\sum_g
w_g
Z_{\zeta,g}
M_6
Z_{\zeta,g}^T
$$

C++ 对应：

```cpp
RouteCZetaMass::Impl::assembleMass()
```

在当前 C++ 实现里，`M_6` 是对角阵，所以装配时不再显式形成
`Z_{\zeta,g} M_6 Z_{\zeta,g}^T` 的三个矩阵乘法，而是直接累加：

$$
(M(q))_{ij}
\mathrel{+}=
w_g
\sum_{c=1}^{6}
m_c
Z_{\zeta,g,ic}
Z_{\zeta,g,jc}
$$

这里没有改变完整 zeta mass 公式，只是减少临时矩阵和乘法开销。

如果手动设置 `MASS_LUMPED=True`，C++ 支持两种 lumping：

```python
lumpingMode="diagonal"
lumpingMode="rowSumAbs"
```

`rowSumAbs` 是 Python 原型中的 conservative row-sum absolute lumping：

$$
M_{\text{lump},ii}
=
\sum_j
|M_{ij}|
$$

这在闭合圆柱里通常还能接受，但在开口平板上会把 off-diagonal coupling 也计入对角质量，等效质量偏大，动态会显得太慢。

另一种可选近似是：

```python
lumpingMode="diagonal"
```

对应：

$$
M_{\text{lump},ii}
=
M_{ii}
$$

这个也不是完整物理质量，只是比 `rowSumAbs` 不那么容易把平板质量放大。当前 scene 默认不启用 lumping：

```python
MASS_LUMPED = False
```

再加一个很小的 numerical eps，避免某些自由度质量为零：

$$
M_{\text{lump},ii}
\leftarrow
M_{\text{lump},ii}
+
m_{\epsilon}
$$

当前优化后的 C++ 在完整 zeta mass 和 `lumped=True` 两种模式下都仍然每步使用当前构型 `q`。为了避免先形成完整全局 dense `M(q)`，代码把贡献分成 rod self blocks 和 strip cross blocks：

$$
M(q)
\equiv
\{M_{aa}(q), M_{ab}(q)\}_{\text{rod/strip blocks}}
$$

然后在这些小 block 上做同一个 row-sum absolute lumping：

$$
M_{\text{lump},ii}(q)
=
\sum_{j \in \text{same rod block}}
|M_{ij}(q)|
+
\sum_{j \in \text{neighbor strip blocks}}
|M_{ij}(q)|
$$

所以它不是 frozen mass，也不是 q-space 人工对角阵；`M_{\text{lump}}` 仍然随 `q` 更新。

当 scene 使用默认完整质量：

```python
MASS_LUMPED = False
MASS_BLOCK_ASSEMBLY = True
```

C++ 也直接用这些 blocks 做：

$$
M(q)\delta q
$$

和 SOFA 质量矩阵写入，而不是先把所有 strip 贡献归并成完整 dense 矩阵。数学上仍然是同一个 \(M(q)\)，只是利用了每个 strip 只连接相邻 rod 的稀疏块结构。

## 16. Diagonal q-space mass 快速模式

当前 fast scene 使用：

```python
ROUTE_C_MASS_MODEL = "diagonal"
```

这会设置：

```cpp
d_useDiagonalStrainMass = true
```

此时不再做 zeta mass projection，而是在 q 空间直接定义常量对角质量：

$$
M_{\text{diag}}
=
\operatorname{diag}
\left(
\underbrace{
m_\theta,m_\theta,m_\theta,
m_\ell,m_\ell,m_\ell
}_{\text{one Vec6d section}}
,\ldots
\right)
+
m_{\epsilon}I
$$

其中 scene 当前默认：

$$
m_\theta = 10^{-4}
$$

$$
m_\ell = 10^{-3}
$$

C++ 对应：

```cpp
RouteCZetaMass::Impl::diagonalStrainMassVector()
RouteCZetaMass::Impl::diagonalStrainMassMatrix()
```

在这个模式下：

$$
M\dot x
$$

变成逐元素乘法，

$$
a = M^{-1}f
$$

变成逐元素除法。

代码对应：

```cpp
RouteCZetaMass::addMDx()
RouteCZetaMass::accFromF()
RouteCZetaMass::addMToMatrix()
RouteCZetaMass::getKineticEnergy()
```

注意：这个 mass 不再是 shell 面密度通过 zeta 投影得到的物理质量，而是用于快速仿真的 q-space 近似质量。

## 17. Gravity 和 convective inertia

### 17.1 Gravity

完整 zeta 模式下，body-frame gravity wrench:

$$
W_g =
\begin{bmatrix}
0 \\
R^T \rho t\,\text{massScale}\,g
\end{bmatrix}
$$

generalized gravity force:

$$
f_g
=
\sum_g
w_g
Z_{\zeta,g}
W_g
$$

C++ 对应：

```cpp
RouteCZetaMass::Impl::assembleGravity()
```

SOFA 符号：

$$
f_{\text{SOFA}} \mathrel{+}= f_g
$$

### 17.2 Convective inertia

完整 zeta 模式下，代码保留 Python 原型的两项：

$$
c = c_Z + c_{\operatorname{ad}}
$$

其中：

$$
\eta = Z_\zeta^T \dot q_a
$$

zeta second derivative 项可以写成：

$$
(a_Z)_i
=
\dot q_a^T
Z_i
\dot q_a
$$

优化后的 C++ 不再为每个 Gauss 点显式构造所有 \(Z_i\) 矩阵。它沿速度方向传播 zeta 的方向导数：

$$
\dot Z_\zeta
=
D Z_\zeta(q)[\dot q]
$$

然后直接计算等价 contraction：

$$
a_Z
=
\dot Z_\zeta^T
\dot q_a
$$

这与上面的
\(\dot q_a^T Z_i \dot q_a\)
逐分量相同，但避免了每个 Gauss 点构造 6 个大 Hessian block。

$$
c_Z
=
Z_\zeta
M_6
a_Z
$$

Lie algebra ad 项：

$$
c_{\operatorname{ad}}
=
-
Z_\zeta
\operatorname{ad}_{\eta}^T
M_6
\eta
$$

C++ 对应：

```cpp
RouteCZetaMass::Impl::assembleConvectiveInertia()
```

SOFA 中作为惯性残差写入时符号为负：

$$
f_{\text{SOFA}}
\mathrel{+}=
-c
$$

在 `ROUTE_C_MASS_MODEL = "diagonal"` 时，convective zeta inertia 返回零，因为 q-space diagonal mass 和 zeta convective inertia 不是同一套动力学模型。

## 18. RouteCPointWrenchForceField

该组件把端点 wrench 投影到全局 q。

载荷：

$$
W =
\begin{bmatrix}
M \\
F
\end{bmatrix}
\in \mathbb{R}^6
$$

其中：

$$
M = \text{moment}
$$

$$
F = \text{force}
$$

在 follower mode 下，wrench 会随当前 body/base/world frame 转换。generalized force 基本形式是：

$$
f_{\text{ext}}
=
Z_\zeta W
$$

如果 `wrenchIsTotal=True`，输入 force/moment 被当作所有 selected rods 的总载荷；否则每根 rod 使用相同载荷。

C++ 对应：

```cpp
RouteCPointWrenchForceField::Impl::assemble()
RouteCPointWrenchForceField::addForce()
RouteCPointWrenchForceField::addDForce()
RouteCPointWrenchForceField::addKToMatrix()
```

SOFA 符号：

$$
f_{\text{SOFA}}
\mathrel{+}=
f_{\text{ext}}
$$

## 19. RouteCStrainAssemblyMapping 的 C++ 逻辑

文件：

```text
external/Cosserat/src/Cosserat/mapping/RouteCStrainAssemblyMapping.*
```

类：

```cpp
RouteCStrainAssemblyMapping<sofa::defaulttype::Vec6Types>
```

### apply()

数学上是拼接：

$$
q =
\operatorname{concat}
\left(
q^{(0)},q^{(1)},\ldots,q^{(N_r-1)}
\right)
$$

C++:

```cpp
RouteCStrainAssemblyMapping::apply()
```

逐 input 复制到 output。

### applyJ()

速度同样拼接：

$$
\dot q =
\operatorname{concat}
\left(
\dot q^{(0)},\dot q^{(1)},\ldots,\dot q^{(N_r-1)}
\right)
$$

### applyJT()

force 反向拆分：

$$
f^{(a)}
=
f_q[\text{offset}_a:\text{offset}_{a+1}]
$$

这是 Route-C force 回传到每根 rod strain state 的关键。

## 20. RouteCCylinderShellMapping 的 C++ 逻辑

文件：

```text
external/Cosserat/src/Cosserat/mapping/RouteCCylinderShellMapping.*
```

类：

```cpp
RouteCCylinderShellMapping<Rigid3Types, Vec3Types>
```

它只负责 visual shell surface，不负责 shell 能量。

对 strip 上点：

$$
p_{i,j}
=
(1-\lambda_j)p_{L,i}
+
\lambda_j p_{R,i}
$$

其中 $i$ 是 axial frame index，$j$ 是 transverse sample index。

`apply()`:

$$
p_{\text{shell}} = \text{linear interpolation of rod frame centers}
$$

`applyJ()`:

$$
v_{\text{shell}}
=
(1-\lambda)v_L+\lambda v_R
$$

`applyJT()`:

$$
f_L \mathrel{+}= (1-\lambda)f_{\text{shell}}
$$

$$
f_R \mathrel{+}= \lambda f_{\text{shell}}
$$

当前 scene 中真正显示面片的是：

```python
OglModel(quads="@../shell_topology.quads")
IdentityMapping(input="@../shell_points", output="@Visual")
```

## 21. SOFA scene 节点结构

scene 关键结构：

```text
root
  solver
    rod_0_base
      base_mo
      RestShapeSpringsForceField
    rod_0_frames
      FramesMO
      FixedProjectiveConstraint
      strain
        cosserat_state
        Frames2StrainCosseratMapping
    ...
    rod_5_frames
      ...
    route_c_shell_q
      q
      RouteCStrainAssemblyMapping
      RouteCShellHookeLawForceField
      RouteCZetaMass
      RouteCPointWrenchForceField
    route_c_shell
      shell_topology
      shell_points
      RouteCCylinderShellMapping
      visual
        OglModel
        IdentityMapping
```

## 22. SOFA 回调和公式的对应关系

### RouteCShellHookeLawForceField

| SOFA/C++ 回调 | 数学含义 |
| --- | --- |
| `init()` | 读参数，建立 $\Xi_{\text{ref}}$，必要时建立 $K_0$ |
| `reinit()` | 参数变化后重建 reference 数据 |
| `addForce()` | 写入 $-r(q)$ 或 $-K_0(q-q_0)$ |
| `addDForce()` | 写入 $-K(q)\delta q$ 或 $-K_0\delta q$ |
| `addKToMatrix()` | 把 stiffness 写入 SOFA global matrix |
| `getPotentialEnergy()` | 返回 $E(q)$ 或 $E_{\text{lin}}(q)$ |

### RouteCZetaMass

| SOFA/C++ 回调 | 数学含义 |
| --- | --- |
| `addMDx()` | $f \mathrel{+}= M dx$ |
| `accFromF()` | $a=M^{-1}f$ |
| `addForce()` | 加 gravity，减 convective inertia |
| `addDForce()` | gravity tangent |
| `addMToMatrix()` | mass matrix assembly |
| `getKineticEnergy()` | $\frac12 v^TMv$ |

### RouteCPointWrenchForceField

| SOFA/C++ 回调 | 数学含义 |
| --- | --- |
| `addForce()` | $f_{\text{SOFA}}\mathrel{+}=f_{\text{ext}}$ |
| `addDForce()` | follower load tangent |
| `addKToMatrix()` | follower tangent matrix assembly |

## 23. 为什么要有 diagnostics

三个物理组件都有 diagnostic Data：

```text
RouteCShellHookeLawForceField:
  lastInternalResidual
  lastTangentMatrix
  lastEnergy

RouteCZetaMass:
  lastMassMatrix
  lastGravityForce
  lastGravityTangent
  lastConvectiveInertia

RouteCPointWrenchForceField:
  lastExternalForce
  lastExternalTangent
```

验证脚本会创建一个小 SOFA scene，把 `enableDiagnostics=True` 打开，然后读取这些 Data，与 standalone Python 公式比较。

运行：

```bash
cd /home/weizliu/sofa2
PYTHONPATH=/home/weizliu/sofa2/build/lib/python3/site-packages \
LD_LIBRARY_PATH=/home/weizliu/sofa2/build/lib \
python3 external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/validate_sofa_route_c_diagnostics.py
```

这个验证针对完整 nonlinear shell + zeta mass 公式。快速模式是可选近似，不用这个脚本衡量物理等价。

## 24. 编译和运行

编译：

```bash
cd /home/weizliu/sofa2/build
ninja Cosserat
```

运行当前 fast scene：

```bash
cd /home/weizliu/sofa2/build
./bin/runSofa -g qt -l SofaPython3 -l Cosserat ../external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/sofa_route_c_cylinder_shell.py
```

当前 scene 顶部模式是：

```python
ROUTE_C_TIME_INTEGRATOR = "explicit"
ROUTE_C_SHELL_MODEL = "linear"
ROUTE_C_MASS_MODEL = "diagonal"
```

## 25. 当前 fast mode 和完整模型的区别

完整模型：

$$
E(q)
=
\frac12
\sum_g
w_g
(\Xi_g(q)-\Xi_{\text{ref},g})^T
H
(\Xi_g(q)-\Xi_{\text{ref},g})
$$

$$
M(q)
=
\sum_g
w_g
Z_{\zeta,g}
M_6
Z_{\zeta,g}^T
$$

fast mode:

$$
E_{\text{lin}}(q)
=
\frac12
(q-q_0)^T
K_0
(q-q_0)
$$

$$
M_{\text{diag}}
=
\operatorname{diag}
(m_\theta,m_\theta,m_\theta,m_\ell,m_\ell,m_\ell,\ldots)
$$

所以 fast mode 速度快得多，但它是控制/交互/优化用的近似模型，不是完整 Python Route-C dynamics 的严格等价实现。

## 26. 读代码时的主线

如果要从公式追到 C++，建议按这个顺序看：

1. `sofa_route_c_cylinder_shell.py`
   看 scene 如何建立 rod、q、forcefield、mass、visual。

2. `RouteCStrainAssemblyMapping.inl`
   看多根 rod strain 如何拼成 q，以及 force 如何拆回去。

3. `RouteCShellHookeLawForceField.cpp`
   看 `shellStrain()`、`makeH()`、`assemble()`、`assembleLinearized()`。

4. `RouteCZetaMass.cpp`
   看 `assembleMass()`、`diagonalStrainMassVector()`、`assembleGravity()`、`assembleConvectiveInertia()`。

5. `RouteCPointWrenchForceField.cpp`
   看 endpoint wrench 如何通过 zeta projection 作用到 q。

6. `RouteCCylinderShellMapping.inl`
   看 rod frames 如何生成 visual shell surface。
