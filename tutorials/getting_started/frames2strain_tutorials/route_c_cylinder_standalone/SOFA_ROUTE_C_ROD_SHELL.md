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

当前 fast scene 使用：

```python
ROUTE_C_SHELL_MODEL = "linear"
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

### 13.2 线性化模型

线性化模型只在 reference q 处计算一次 tangent：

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
RouteCShellHookeLawForceField::Impl::buildReference()
RouteCShellHookeLawForceField::Impl::assembleLinearized()
RouteCShellHookeLawForceField::Impl::assembleCached()
```

### 13.3 线性化的意义

线性化后，不再每步做所有 Gauss point 的 nonlinear shell 装配，而是复用常量矩阵 $K_0$。速度会明显提高。

代价是：大变形下它不再等价于完整 Route-C nonlinear shell energy，只是 reference 附近的小变形近似。

## 14. RouteCZetaMass: zeta mass 公式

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

### 14.1 面密度惯性矩阵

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

### 14.2 Mass matrix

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

如果 `lumped=True`，C++ 采用 Python 原型中的 row-sum absolute lumping：

$$
M_{\text{lump},ii}
=
\sum_j
|M_{ij}|
$$

再加 mass floor:

$$
M_{\text{lump},ii}
\leftarrow
M_{\text{lump},ii}
+
m_{\text{floor}}
$$

## 15. Diagonal q-space mass 快速模式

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
m_{\text{floor}}I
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

## 16. Gravity 和 convective inertia

### 16.1 Gravity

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

### 16.2 Convective inertia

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

## 17. RouteCPointWrenchForceField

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

## 18. RouteCStrainAssemblyMapping 的 C++ 逻辑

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

## 19. RouteCCylinderShellMapping 的 C++ 逻辑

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

## 20. SOFA scene 节点结构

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

## 21. SOFA 回调和公式的对应关系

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

## 22. 为什么要有 diagnostics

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

## 23. 编译和运行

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

## 24. 当前 fast mode 和完整模型的区别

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

## 25. 读代码时的主线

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
