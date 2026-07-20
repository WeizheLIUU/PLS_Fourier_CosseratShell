# Basic Cosserat Cable：代码与力学原理

本文档解释目录 `external/Cosserat/scripts/basic_cosserat_cable/` 中示例的完整实现。目标场景是一根均匀的 Cosserat rod，rod 周围布置四根 cable，通过键盘控制 cable 的位移，并通过 SOFA 的约束求解器把 cable 的反力传回 rod。

相关源码：

- 主场景：[cosserat_with_cable.py](cosserat_with_cable.py)
- rod prefab：[cosserat/CosseratBase.py](cosserat/CosseratBase.py)
- 几何参数：[useful/geometry.py](useful/geometry.py)
- 参数数据类：[useful/params.py](useful/params.py)
- 碰撞辅助函数：[useful/utils.py](useful/utils.py)

---

## 1. 这个例子到底实现了什么

场景包含一根沿全局 `X` 方向放置的 Cosserat rod：

```text
base ------------------------------------------------------- tip
       cable +Y        cable -Y
       cable +Z        cable -Z
```

四根 cable 的路径分别位于 rod 中心线的四个方向：

```text
CablePlusY   : y = +R
CableMinusY  : y = -R
CablePlusZ   : z = +R
CableMinusZ  : z = -R
```

其中 `R` 是 `ROD_RADIUS`。当同一方向的一对 cable 采用相反的位移时，就形成差速驱动：

- `3 / 4` 控制 `+Y/-Y` cable 对，主要产生一个方向的弯曲；
- `5 / 6` 控制 `+Z/-Z` cable 对，产生另一个方向的弯曲；
- `1 / 2` 移动 base；
- `+ / -` 让 base 绕 `X` 轴旋转。

这里的 cable 不是一个独立的弹簧，也不是 Python 直接给 frame 施加位移。它是一个 SOFA `CableConstraint`，通过约束求解器计算反力，再通过 `RigidMapping` 和 `DiscreteCosseratMapping` 传回 rod 的机械自由度。

---

## 2. 连续 Cosserat rod 的数学模型

### 2.1 构型

用材料坐标 `s` 表示 rod 的轴向位置，`s in [0,L]`。每个截面的刚体构型写成：

$$
g(s)=
\begin{bmatrix}
R(s) & r(s)\\
0 & 1
\end{bmatrix}\in SE(3),
$$

其中：

- `r(s) in R^3` 是截面中心位置；
- `R(s) in SO(3)` 是截面方向。

Cosserat 应变是一个六维 twist：

$$
\xi(s)=
\begin{bmatrix}
\kappa(s)\\
\Gamma(s)
\end{bmatrix},
$$

其中：

- `kappa` 是曲率和扭转；
- `Gamma` 是轴向伸长和剪切。

连续运动学方程为：

$$
\frac{\partial g}{\partial s}=g\widehat{\xi},
$$

或者拆成平移与转动形式：

$$
\frac{\partial r}{\partial s}=R\Gamma,
$$

$$
\frac{\partial R}{\partial s}=R\widehat{\kappa}.
$$

这里的帽算子把向量转换成反对称矩阵：

$$
\widehat{\kappa}=
\begin{bmatrix}
0&-\kappa_3&\kappa_2\\
\kappa_3&0&-\kappa_1\\
-\kappa_2&\kappa_1&0
\end{bmatrix}.
$$

### 2.2 离散化

示例中：

```python
ROD_SECTIONS = 20
ROD_FRAMES = 20
```

`nbSection` 和 `nbFrames` 是两个不同的概念：

- `nbSection`：力学上使用的 rod section 数量；
- `nbFrames`：输出和可视化的 rigid frame 数量。

如果每个 section 内的应变视为常量，则第 `i` 个 section 中有：

$$
g(s_{i+1})=g(s_i)\exp\left(\Delta s_i\widehat{\xi_i}\right).
$$

因此，从 base frame `G_b` 和离散 section 状态 `q_i` 可以重建所有 frame：

$$
g_i=\mathcal{F}_i(G_b,q_0,q_1,\ldots,q_{i-1}).
$$

在本例中，`CosseratBase` 使用 Cosserat 插件中的 `DiscreteCosseratMapping` 完成这个重建，而不是在 Python 中手写指数映射。

---

## 3. SOFA 中的自由度和映射关系

这是理解这个示例最重要的部分。

### 3.1 Base 的 `Rigid3d` 自由度

`CosseratBase._addRigidBaseNode()` 创建：

```python
rigid_base = self.addChild("rigidBase")
rigid_base.addObject(
    "MechanicalObject",
    template="Rigid3d",
    name="RigidBaseMO",
    position=positions,
)
```

它表示 rod 的入口 frame：

$$
G_b=(R_b,r_b)\in SE(3).
$$

`Rigid3d` 每个点有 6 个刚体自由度：

- 3 个平移自由度；
- 3 个旋转自由度。

注意：base frame 不是一个只用于显示的点。它是真正参与 `DiscreteCosseratMapping` 的输入，也是 cable pull point 的参考机械状态。

### 3.2 Cosserat coordinate 的 `Vec3d` 自由度

`CosseratBase._addCosseratCoordinate()` 创建：

```python
coord.addObject(
    "MechanicalObject",
    template="Vec3d",
    name="cosseratCoordinateMO",
    position=bendingStates,
)
```

每一个 section 对应一个 `Vec3d` bending state。它不是 `FramesMO` 的复制品，而是 Cosserat rod 的 section 状态，由 `BeamHookeLawForceField` 计算弹性内力。

本例中：

```python
useInertia=False
```

因此 `BeamHookeLawForceField` 使用 `youngModulus`、`poissonRatio`、半径和截面形状计算刚度，而不使用显式的 `EI`、`EA`、`GI`、`GA` 参数组。

### 3.3 `FramesMO` 是映射输出

`CosseratBase._addCosseratFrame()` 创建：

```python
frames_mo = frame_node.addObject(
    "MechanicalObject",
    template="Rigid3d",
    name="FramesMO",
    position=framesF,
)
```

随后添加：

```python
frame_node.addObject(
    "DiscreteCosseratMapping",
    input1=self.cosseratCoordinateNode.cosseratCoordinateMO.getLinkPath(),
    input2=self.rigidBaseNode.RigidBaseMO.getLinkPath(),
    output=frames_mo.getLinkPath(),
)
```

因此逻辑关系是：

$$
\text{base frame}+\text{Cosserat coordinates}
\xrightarrow{\text{DiscreteCosseratMapping}}
\text{FramesMO}.
$$

`FramesMO` 可以被可视化、碰撞或 cable 使用，但在这个结构中它不是一组与 Cosserat coordinate 完全独立的物理 rod 自由度。它是映射后的 frame state。

### 3.4 力的反向传递

映射不仅负责正向位置更新，也负责反向力传递。若：

$$
x_f=\Phi(q),
$$

则映射 Jacobian 为：

$$
J_\Phi=\frac{\partial x_f}{\partial q}.
$$

frame 上的力通过虚功一致性传回输入自由度：

$$
\delta W=f_f^T\delta x_f
=f_f^TJ_\Phi\delta q
=\left(J_\Phi^Tf_f\right)^T\delta q.
$$

所以：

$$
f_q=J_\Phi^Tf_f.
$$

这就是 cable 产生的力最终能够进入 Cosserat rod 弹性方程的原因。

---

## 4. `CosseratBase.py` 逐段解释

### 4.1 Prefab 参数

`CosseratBase` 继承 `Sofa.Prefab`，作用是把一整套 rod 子树封装成一个可复用对象：

```python
class CosseratBase(Sofa.Prefab):
```

构造时它依次创建：

```text
CosseratBase
├── rigidBase
│   ├── RigidBaseMO
│   └── cosseratInSofaFrameNode
│       ├── FramesMO
│       ├── UniformMass
│       ├── DiscreteCosseratMapping
│       └── cables...
└── cosseratCoordinate
    ├── cosseratCoordinateMO
    └── BeamHookeLawForceField
```

这种结构与 Cosserat rod 的物理分层一致：base 是刚体入口，coordinate 是 rod section 状态，frame 是重建后的截面姿态。

### 4.2 Base spring 与固定约束

`CosseratBase` 支持通过 `attachingToLink` 添加：

```python
RestShapeSpringsForceField
```

但是主场景的 `build_rod()` 使用：

```python
attachingToLink="0"
```

因此 prefab 内部不会自动添加 base spring。随后主场景显式调用：

```python
build_fixed_base(rod)
```

并添加：

```python
rod.rigidBaseNode.addObject(
    "FixedProjectiveConstraint",
    template="Rigid3d",
    indices=[0],
)
```

这表示 base 在 SOFA 约束层面被固定。需要注意，示例中的 `BaseTwistKeyboardController` 仍然直接修改 base 的 position/rest position，因此它实际上是在移动被 prescribed 的 base，而不是通过一个自由 base 受力运动。

### 4.3 `BeamHookeLawForceField`

当 `useInertia=False` 时，代码传入：

```python
BeamHookeLawForceField(
    youngModulus=phy.youngModulus,
    poissonRatio=phy.poissonRatio,
    radius=self.radius,
    length=listOfSectionsLength,
)
```

它负责根据 section 状态计算 rod 的弹性恢复力：

$$
f_{\text{elastic}}=-\frac{\partial E_{\text{rod}}}{\partial q}.
$$

这里的 rod constitutive model 是 Cosserat plugin 自己的 beam model，不是当前 Cosserat shell 中的 `ShellHookeLawForceField`。

### 4.4 `UniformMass`

frame node 上添加：

```python
frame_node.addObject(
    "UniformMass",
    totalMass=self.beamMass,
)
```

这意味着本例使用的是 SOFA frame 上的均匀总质量。它不是 shell Gauss 点质量，也不是 `CosseratMass`。

因此本例的动力学质量近似为：

$$
M_{\text{rod}}=M_{\text{FramesMO}}^{\text{uniform}}.
$$

这适合演示 Cosserat rod 与 cable 的耦合，但不能直接当作 shell 的一致质量模型使用。

---

## 5. 几何生成代码

### 5.1 section 坐标

`calculate_beam_parameters()` 生成：

```python
length_s = total_length / nb_sections
section_lengths = [length_s] * nb_sections
bending_state = [[0.0, 0.0, 0.0] for _ in range(nb_sections)]
```

所以本例初始 rod 是直的、无初始弯曲：

$$
q_i^0=(0,0,0).
$$

`curv_abs_inputS` 是 section 端点的材料坐标：

$$
s_i=i\frac{L}{N_s},
\qquad i=0,1,\ldots,N_s.
$$

### 5.2 frame 坐标

`calculate_frame_parameters()` 生成 `nbFrames+1` 个 frame：

```python
frames_f.append([
    s + x,
    y,
    z,
    0.0, 0.0, 0.0, 1.0,
])
```

最后四个数是单位四元数：

$$
q=(0,0,0,1).
$$

`curv_abs_outputF` 是 frame 的轴向采样位置，供 `DiscreteCosseratMapping` 使用。

### 5.3 frame 数和 section 数不必相等

虽然默认代码使用：

```python
ROD_SECTIONS = 20
ROD_FRAMES = 20
```

但数学上不要求两者相等：

- section 数决定本构和 rod state 的离散精度；
- frame 数决定 frame 重建和 cable 采样的精度。

如果 frame 数太少，cable 路径的空间离散误差会变大；如果 section 数太少，rod 曲率离散误差会变大。

---

## 6. Cable 的几何和映射

### 6.1 Cable 点的位置

`build_bending_cable()` 对每个 cable 使用一个固定的局部偏移：

```python
offset_y = ±ROD_RADIUS
offset_z = ±ROD_RADIUS
```

对 frame `i`，cable 的局部截面偏移为：

$$
\rho_c=
\begin{bmatrix}
0\\d_y\\d_z
\end{bmatrix}.
$$

如果 frame 构型是 `(R_i,r_i)`，那么 cable 点的全局位置为：

$$
p_i^c=r_i+R_i\rho_c.
$$

代码中的初始点是：

```python
points = [
    [base_x + x, base_y + offset_y, base_z + offset_z]
    for x in xs
]
```

之后 `RigidMapping` 根据真实 frame 姿态实时更新这些点。

### 6.2 `RigidMapping`

代码：

```python
cable.addObject(
    "RigidMapping",
    input=framesMO.getLinkPath(),
    rigidIndexPerPoint=frame_indices,
    globalToLocalCoords=True,
    mapForces=True,
)
```

它实现两件事：

1. 正向位置映射：frame 移动时，cable 点跟着 frame 移动；
2. 反向力映射：cable 约束产生的点力和力矩传回对应 frame。

对一个刚体 frame，局部点 `rho` 的速度满足：

$$
\dot p_i^c=\dot r_i+\omega_i\times(R_i\rho_c).
$$

因此 cable 点的 Jacobian 可以写成：

$$
J_i^c=
\begin{bmatrix}
I & -[R_i\rho_c]_{\times}
\end{bmatrix}.
$$

如果 cable 点受到力 `f_i`，它对 frame 的广义 wrench 为：

$$
w_i=
\begin{bmatrix}
f_i\\
(R_i\rho_c)\times f_i
\end{bmatrix}.
$$

这就是为什么 cable 偏离中心线：

$$
d_y\neq0\quad\text{或}\quad d_z\neq0
$$

时，会产生弯曲力矩，而不仅仅是轴向力。

### 6.3 Pull point

代码额外创建：

```python
pull_ref = cable.addChild("PullPoint")
pull_mo = pull_ref.addObject("MechanicalObject", ...)
pull_ref.addObject(
    "RigidMapping",
    input=RigidBaseMO.getLinkPath(),
    index=0,
    globalToLocalCoords=False,
)
```

pull point 的局部位置为：

$$
\rho_p=
\begin{bmatrix}
0\\
d_y\,\alpha_p\\
d_z\,\alpha_p
\end{bmatrix},
\qquad
\alpha_p=1.5.
$$

所以：

$$
p_p=r_b+R_b\rho_p.
$$

pull point 绑定在 base，而普通 cable 点绑定在 rod 的 frame 序列。这样，cable 的一端跟随 rod 路径，另一端由 base 处的 pull point 定义。

---

## 7. `CableConstraint` 的作用

### 7.1 约束变量

代码：

```python
cable.addObject(
    "CableConstraint",
    indices=list(range(len(frame_indices))),
    pullPoint=pull_mo.position.getLinkPath(),
    maxPositiveDisp=max_disp,
    maxNegativeDisp=max_disp,
    maxDispVariation=CABLE_MAX_DISP_VARIATION,
    minForce=0,
    value=[CABLE_BASELINE_PRETENSION],
)
```

`CableConstraint` 的默认 `valueType` 是 `displacement`。因此 `value` 表示 cable 目标位移，而不是直接施加的恒定力。

可以把 cable 的几何长度抽象写成：

$$
\ell_c(x)=\sum_i\left\|p_{i+1}^c-p_i^c\right\|,
$$

并写出一个标量约束：

$$
C_c(x)=\ell_c(x)-\ell_{c,0}-\delta_c=0,
$$

其中：

- `ell_c,0` 是初始 cable 长度；
- `delta_c` 是 `CableConstraint.value` 给出的目标位移；
- `x` 是所有 frame、base 和 cable 映射自由度。

约束 Jacobian 为：

$$
J_c=\frac{\partial C_c}{\partial x}.
$$

SOFA 约束求解器求出拉格朗日乘子 `lambda_c`：

$$
f_c=J_c^T\lambda_c.
$$

因此 cable 的拉力不是 Python 代码直接算出来的，而是由约束求解器为了满足目标位移而计算出来的。

### 7.2 位移控制和力控制的区别

本例是：

```python
valueType="displacement"
```

它的含义是：

$$
\delta_c\text{ 已知，}\qquad \lambda_c\text{ 由求解器求出}.
$$

如果改成 `valueType="force"`，则是：

$$
\lambda_c\text{ 或目标力已知，}\qquad \delta_c\text{ 由系统响应决定}.
$$

本示例使用位移控制，所以它更像理想的 cable actuator，而不是通过力传感器闭环控制的真实执行器。

### 7.3 `minForce=0` 的意义

`minForce=0` 表示不允许约束反力低于零，意图是表示 cable 只能拉、不能推。实际使用时还应注意：

- 位移控制的边界条件、`maxPositiveDisp` 和 `maxNegativeDisp` 会影响约束响应；
- 如果需要严格的单向张力 cable，应同时检查求解器对 force bound 的处理；
- 不要把 cable 的负 displacement 自动理解为“压缩 cable”，它通常只是放松或改变目标长度。

---

## 8. 四根 cable 如何形成差速驱动

### 8.1 配置表

`CABLE_LAYOUT` 中每根 cable 的核心字段是：

```python
{
    "label": "+Y",
    "key": "3",
    "axis": 2,
    "sign": 1.0,
}
```

这里的 `axis` 不是直接访问位置向量的坐标，而是 controller 内部的通道编号：

- `axis=2`：Y cable pair 的差分命令；
- `axis=1`：Z cable pair 的差分命令。

### 8.2 controller 内部变量

```python
self.values = {
    2: 0.0,
    1: 0.0,
}
```

Y 通道的命令记为 `u_Y`，Z 通道的命令记为 `u_Z`。每根 cable 的目标位移为：

- `delta_0` 是 `CABLE_BASELINE_PRETENSION`；
- `s_c` 是该 cable 的 `sign`，取 `+1` 或 `-1`；
- `u_a` 是对应轴向通道的差分命令。

对于 Y cable 对：

$$
\delta_{+Y}=\delta_0+u_Y,
$$

$$
\delta_{-Y}=\delta_0-u_Y.
$$

对于 Z cable 对：

$$
\delta_{+Z}=\delta_0+u_Z,
$$

$$
\delta_{-Z}=\delta_0-u_Z.
$$

这样，一根 cable 收紧的同时，另一根 cable 放松，产生差动弯矩。

### 8.3 按键处理流程

按下按键时，`MultiCableDisplacementController.onKeypressedEvent()` 只记录 active key：

```python
self.active_key = control["key"]
```

每个仿真步开始时：

```python
value = old_value + active["sign"] * self.step
```

然后更新所有 cable：

```python
actual = baseline + sign * channel_value
cable.findData("value").value = [actual]
```

所以按键不是一次性跳变，而是每个 animate step 改变：

$$
u^{n+1}=u^n+s\,\Delta u.
$$

松开按键后，controller 停止更新，最后一个 cable 位移命令保持不变。

---

## 9. Base 移动和 base 扭转

### 9.1 平移

`BaseTwistKeyboardController` 用：

```python
1 -> _dir = 1
2 -> _dir = -1
```

每一步更新：

$$
x_b^{n+1}=\operatorname{clamp}\left(x_b^n+s\,v_b,x_{\min},x_{\max}\right).
$$

当前限制是：

```python
BASE_MIN_X = -20.0
BASE_MAX_X = 380.0
BASE_SPEED = 0.25
```

### 9.2 绕 X 轴旋转

controller 累加角度：

$$
\theta^{n+1}=\theta^n+s\,\Delta\theta.
$$

然后用绕 X 轴的四元数：

$$
q_x(\theta)=
\left[
\sin\frac{\theta}{2},
0,
0,
\cos\frac{\theta}{2}
\right].
$$

代码为：

```python
half = 0.5 * self._angle
pose = [
    self._pos_x,
    self._base_y,
    self._base_z,
    math.sin(half),
    0.0,
    0.0,
    math.cos(half),
]
```

### 9.3 这个 base controller 不是外力

controller 修改的是：

```python
rigidBaseMO.position.value
rigidBaseMO.rest_position.value
rigidBaseMO.velocity.value
```

它不是 `ConstantForceField`，也不是 `CableConstraint`。因此：

- `1/2` 是 prescribed base translation；
- `+/-` 是 prescribed base rotation；
- base 的运动不由 base 的惯性自然响应得到；
- 如果想研究真实 base 动力学，应去掉直接 position 写入，改成给 base 施加力/力矩或使用目标约束。

---

## 10. SOFA 求解流程

主场景创建：

```python
root.addObject("FreeMotionAnimationLoop")
root.addObject("NNCGConstraintSolver")
```

solver node 中创建：

```python
solver.addObject("EulerImplicitSolver", ...)
solver.addObject("SparseLDLSolver", ...)
solver.addObject("GenericConstraintCorrection")
```

每个时间步大致执行：

1. controller 更新 cable target 或 base pose；
2. `DiscreteCosseratMapping` 更新 `FramesMO`；
3. `RigidMapping` 更新 cable points 和 pull point；
4. rod force field 计算弹性内力；
5. `CableConstraint` 建立约束 Jacobian；
6. `GenericConstraintCorrection` 将约束通过 mapping 投影到输入自由度；
7. `NNCGConstraintSolver` 求约束反力；
8. `SparseLDLSolver` 求 Euler implicit 线性系统；
9. 根据 mapping 的转置关系把 cable 反力传回 frame、base 和 Cosserat coordinate；
10. 更新下一步的 rod 构型。

可以把系统抽象写成：

$$
M\ddot q+C\dot q+f_{\mathrm{int}}(q)
=f_{\mathrm{ext}}+J_c(q)^T\lambda_c.
$$

同时满足 cable 约束：

$$
C_c(q)=0.
$$

对于位移控制 cable，`C_c` 的目标值由 controller 更新，`lambda_c` 由约束求解器计算。

---

## 11. 碰撞模型实际做了什么

`build_rod()` 最后调用：

```python
rod.addCollisionModel(
    stride=ROD_COLLISION_STRIDE,
    radius=radius * ROD_COLLISION_RADIUS_FACTOR,
    group="2",
)
```

它调用 `CosseratBase.addCollisionModel()`，再调用 `useful.utils.addEdgeCollision()`。

### 11.1 拓扑

首先生成相邻 frame 的 edge：

```python
edges = [[0, 1], [1, 2], ..., [N-1, N]]
```

然后创建：

```python
EdgeSetTopologyContainer
EdgeSetTopologyModifier
MechanicalObject
IdentityMapping
```

### 11.2 实际的碰撞 primitive

当 `stride == 1` 时，代码添加：

```python
SphereCollisionModel(
    group="2",
    radius=radius,
)
```

所以这个 basic scene 默认是每个 frame 一个 sphere collision model。虽然它创建了 edge topology，但没有添加 `LineCollisionModel`。

当 `stride > 1` 时，代码通过 `SubsetMapping` 选出稀疏 frame，再只给稀疏点添加 sphere collision model。

### 11.3 一个重要限制

当前 `cosserat_with_cable.py` 创建了 rod 的 collision model，但主场景没有显式添加：

```python
CollisionPipeline
BroadPhase
NarrowPhase
Intersection
ContactManager
```

因此这个脚本主要演示 cable 和 Cosserat rod；碰撞模型对象存在，但若场景中没有完整的 SOFA collision pipeline，就不能把它当作已经完成接触响应的碰撞场景。要做实际碰撞，需要在 root 增加完整 collision pipeline 和 contact response。

---

## 12. 关键参数解释

### Rod 参数

```python
ROD_LENGTH = 400.0
ROD_RADIUS = 8.0
ROD_SECTIONS = 20
ROD_FRAMES = 20
ROD_MASS = 0.02
ROD_YOUNG = 2000.0
ROD_POISSON = 0.38
```

- `ROD_LENGTH`：rod 长度；
- `ROD_RADIUS`：圆截面半径；
- `ROD_SECTIONS`：本构 section 数；
- `ROD_FRAMES`：映射 frame 数；
- `ROD_MASS`：frame node 上 `UniformMass` 的总质量；
- `ROD_YOUNG`、`ROD_POISSON`：BeamHookeLawForceField 的材料参数。

### Cable 参数

```python
CABLE_OFFSET_RADIUS_FACTOR = 1.0
CABLE_PULL_RADIUS_FACTOR = 1.5
CABLE_MAX_DISP = 150.0
CABLE_SPEED = 0.05
CABLE_MAX_DISP_VARIATION = 0.05
```

- `CABLE_OFFSET_RADIUS_FACTOR`：cable 相对于中心线的偏移半径；
- `CABLE_PULL_RADIUS_FACTOR`：base pull point 的偏移比例；
- `CABLE_MAX_DISP`：位移上下限；
- `CABLE_SPEED`：每个仿真步的 command 增量；
- `CABLE_MAX_DISP_VARIATION`：每个约束求解步允许的最大 command 变化。

### 阻尼和时间步

```python
SIMULATION_DT = 0.01
SOLVER_RAYLEIGH_STIFFNESS = 0.15
SOLVER_RAYLEIGH_MASS = 0.08
```

Euler implicit 的 Rayleigh 阻尼可以抽象写成：

$$
C_R=\alpha M+\beta K,
$$

其中：

- `rayleighMass` 对应质量比例项；
- `rayleighStiffness` 对应刚度比例项。

---

## 13. 运行方式

从 SOFA 工程目录运行：

```bash
cd /home/weizliu/sofa2
build/bin/runSofa external/Cosserat/scripts/basic_cosserat_cable/cosserat_with_cable.py
```

也可以在批处理模式检查场景是否能够加载：

```bash
cd /home/weizliu/sofa2
build/bin/runSofa -g batch -n 10 \
  external/Cosserat/scripts/basic_cosserat_cable/cosserat_with_cable.py
```

键盘操作：


| 按键 | 作用                 |
| ---- | -------------------- |
| `1`  | base 沿`+X` 移动     |
| `2`  | base 沿`-X` 移动     |
| `+`  | base 绕`+X` 扭转     |
| `-`  | base 绕`-X` 扭转     |
| `3`  | 增加`+Y/-Y` 差分命令 |
| `4`  | 减小`+Y/-Y` 差分命令 |
| `5`  | 增加`+Z/-Z` 差分命令 |
| `6`  | 减小`+Z/-Z` 差分命令 |

需要持续按住 cable 按键，因为 controller 在 `onAnimateBeginEvent()` 中逐步更新 command。

---

## 14. 如何改成两侧 cable、三根 cable 或 shell cable

### 14.1 增加一根 cable

增加一个 `CABLE_LAYOUT` 项，并设置：

```python
{
    "name": "CableCustom",
    "label": "custom",
    "offset_y": 0.0,
    "offset_z": ROD_RADIUS,
    "key": "7",
    "axis": 3,
    "sign": 1.0,
}
```

同时要确认 `MultiCableDisplacementController` 的 `axis` 有对应通道值。更稳妥的设计是把 `axis` 改成明确的字符串，例如 `"z"`，避免 `1`、`2` 这种数字含义不直观。

### 14.2 只让 cable 作用在中间一段

设置：

```python
CABLE_START_FRAME = 5
```

这样 cable 只绑定 frame `5` 到最后一个 frame。它不会作用于 base 到 frame 4 的区域。

### 14.3 用力控制而不是位移控制

将：

```python
valueType="displacement"
```

改为：

```python
valueType="force"
```

并重新解释 `value` 为目标 cable force。此时不再是“指定收紧量”，而是“指定拉力”，系统形变由材料、边界和动态状态共同决定。

### 14.4 让 base 真正自由

当前示例调用了：

```python
FixedProjectiveConstraint(indices=[0])
```

如果要让 base 自由，需要去掉这个约束，同时保证 base 有质量、没有未连接的自由节点，并通过外力、重力、弹簧或 cable 约束定义它的运动。不能只删除固定约束而不检查系统的刚体零模态。

---

## 15. 与当前 Cosserat shell 的区别

这个 basic example 和 Cosserat shell 不是同一个力学模型：


| 内容       | Basic Cosserat cable        | Cosserat shell                                             |
| ---------- | --------------------------- | ---------------------------------------------------------- |
| 结构       | 一根 rod                    | 多根 rod 通过横向插值形成 shell                            |
| rod 状态   | `Vec3d` section coordinate  | frame/strain assembly 与 shell 状态                        |
| frame 映射 | `DiscreteCosseratMapping`   | `Frames2StrainCosseratMapping`、`StrainAssemblyMapping` 等 |
| 内力       | `BeamHookeLawForceField`    | `ShellHookeLawForceField`                                  |
| 质量       | frame 上`UniformMass`       | shell 自己的`CosseratMass` 或一致 shell 质量               |
| cable      | `RigidMapping` 到 rod frame | 可映射到 shell frame 或 shell surface                      |
| 碰撞       | 默认是 frame sphere         | 可使用 shell triangle collision                            |

可以复用的是 cable 的建模思想：

$$
\text{frame}\rightarrow\text{cable point}\rightarrow\text{CableConstraint}
$$

以及反向力路径：

$$
f_{\text{cable}}
\xrightarrow{J_{\text{RigidMapping}}^T}
f_{\text{frame}}
\xrightarrow{J_{\text{CosseratMapping}}^T}
f_{\text{rod}}.
$$

不能直接把本例的 `UniformMass`、`BeamHookeLawForceField` 或 `DiscreteCosseratMapping` 当作 shell 的质量、shell 本构或 shell 横向映射。

---

## 16. 常见问题和诊断方法

### 问题 1：按 cable 键后 rod 不动

检查：

1. 是否在 GUI 窗口中按键；
2. 是否持续按住按键；
3. `CableConstraint.value` 是否在变化；
4. `CableConstraint` 是否处于 Valid 状态；
5. `GenericConstraintCorrection` 是否存在；
6. cable 的 `RigidMapping` 是否设置了 `mapForces=True`；
7. rod base 是否被固定、rod force field 是否有效。

### 问题 2：只有一侧弯曲

首先检查 cable 的局部偏移和 sign：

$$
\rho_{+Y}=(0,+R,0),
\qquad
\rho_{-Y}=(0,-R,0).
$$

然后检查：

```python
delta_plus  = baseline + (+1) * u
delta_minus = baseline + (-1) * u
```

如果两根 cable 的 offset 相同，或两个 sign 相同，就不会形成对称差动驱动。

### 问题 3：base 一动就回去

这是因为 base 仍受 `FixedProjectiveConstraint` 或 `RestShapeSpringsForceField` 约束。检查：

```python
build_fixed_base(rod)
```

以及 `CosseratBase` 的 `attachingToLink` 参数。

### 问题 4：cable 点显示了但没有力学效果

可视化点本身不是约束。必须同时存在：

```text
MechanicalObject
RigidMapping
CableConstraint
```

只显示一条线，或者只创建 `MechanicalObject`，不会给 rod 施加 cable 反力。

### 问题 5：碰撞模型显示但没有碰撞

本示例只创建了 rod 的 sphere collision model，没有完整 collision pipeline。需要补充：

```text
CollisionPipeline
BroadPhase
NarrowPhase
Intersection
ContactManager
ConstraintCorrection
```

否则 collision model 可能只是可视化或注册对象，不会产生有效接触响应。

---

## 17. 一句话总结

这个示例的核心链路是：

$$
\boxed{
\text{Cosserat coordinates}+\text{base frame}
\rightarrow
\text{DiscreteCosseratMapping}
\rightarrow
\text{rigid frames}
\rightarrow
\text{RigidMapping cable points}
\rightarrow
\text{CableConstraint}
\rightarrow
J^T\lambda
\rightarrow
\text{rod frame/coordinate forces}
}
$$

键盘 controller 只负责更新 base pose 或 cable 的目标位移；真正的 cable 反力由 SOFA 约束求解器计算，真正的 rod 弹性力由 `BeamHookeLawForceField` 计算，frame 与 Cosserat coordinate 之间的几何和力传递由 `DiscreteCosseratMapping` 完成。
