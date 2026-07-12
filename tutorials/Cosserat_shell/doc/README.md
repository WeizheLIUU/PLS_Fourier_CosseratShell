# Cosserat Shell 文档索引

- [经典静力 Benchmark 验证](BENCHMARK_VALIDATION.md)：Sze-Liu-Lo 端剪力与端力矩算例、公式、SOFA 实现、误差和运行方法。
- [Route C 闭合圆柱壳 standalone 示例说明](#route-c-闭合圆柱壳-standalone-示例说明)

# Route C 闭合圆柱壳 standalone 示例说明

本文档说明 `route_c_cylinder_standalone` 示例的模型、公式、代码结构和运行方式。这个示例把多根沿轴向布置的 Cosserat 杆作为圆柱壳的母线，再用周期条带把相邻杆连接成闭合圆柱面。项目是自包含的，只依赖本目录源码和常用科学计算包。

## 1. 目录结构

- `src/route_c_cylinder_standalone/backend_defs.py`：Route C 后端核心定义，包括 Lie 群工具、PCS 杆重建、内力/切线、外力、质量、重力、对流惯性和动力学求解器。
- `src/route_c_cylinder_standalone/cylinder_demo.py`：闭合圆柱壳装配、周期条带几何、绘图、动画和 `run_case` 主流程。
- `src/route_c_cylinder_standalone/reference_model.py`：把初始圆柱形状的 Gauss 点应变设为无应力参考应变。
- `src/route_c_cylinder_standalone/fast_route_c_kint.py`：若干 NumPy 向量化加速补丁。
- `example/run_closed_cylinder.py`：动态松弛/隐式动力学示例入口。
- `example/run_closed_cylinder_static.py`：静力载荷步控制示例入口。
- `outputs/`：运行后生成的 PNG、GIF 和 JSON 结果。

## 2. 安装与运行

在本目录下执行：

```bash
python -m pip install -e .
```

需要的 Python 包是：

```text
numpy
scipy
matplotlib
Pillow
```

动态示例：

```bash
python example/run_closed_cylinder.py
```

静力示例：

```bash
python example/run_closed_cylinder_static.py
```

无图形界面运行：

```bash
MPLBACKEND=Agg python example/run_closed_cylinder.py
```

或者在示例脚本中设置：

```python
ROUTE_C_CYL_SHOW_PLOTS = False
```

运行后通常会保存：

- 初始圆柱壳预览图；
- 收敛历史图；
- 最终形状图；
- 动态脚本对应的 GIF 动画；
- JSON 结果文件。

## 3. 符号约定

广义坐标记为

```math
q \in \mathbb{R}^{6 N_r N_s},
```

其中 `N_r` 是杆数量，`N_s` 是轴向分段数。每根杆每个分段使用一个常应变向量

```math
\xi =
\begin{bmatrix}
\kappa \\
\Gamma
\end{bmatrix}
\in \mathbb{R}^6,
\qquad
\kappa \in \mathbb{R}^3,\quad \Gamma \in \mathbb{R}^3.
```

这里代码采用 `[omega, v]` 或 `[kappa, Gamma]` 的六维顺序：前三个分量是旋转/曲率，后三个分量是平移/剪切伸长。

三维反对称矩阵定义为：

```math
\widehat a =
\begin{bmatrix}
0 & -a_3 & a_2 \\
a_3 & 0 & -a_1 \\
-a_2 & a_1 & 0
\end{bmatrix},
\qquad
\widehat a b = a \times b.
```

六维应变对应的 `se(3)` 矩阵是：

```math
\widehat \xi =
\begin{bmatrix}
\widehat \kappa & \Gamma \\
0 & 0
\end{bmatrix}.
```

刚体位姿写为

```math
g =
\begin{bmatrix}
R & r \\
0 & 1
\end{bmatrix},
\qquad
R \in SO(3),\quad r \in \mathbb{R}^3.
```

## 4. 杆的 PCS 重建

每根杆在每个轴向分段内使用常应变近似。若第 `k` 个分段左端位姿为 `g_k`，分段内局部坐标为 `s`，则杆位姿由指数映射给出：

```math
g(x_k+s) = g_k \exp(s \widehat{\xi_k}),
\qquad 0 \le s \le L_k.
```

其中

```math
L_k = x_{k+1} - x_k.
```

这个形式就是 piecewise constant strain, PCS。代码中对应 `se3_hat`、`se3_exp_from_xi`、`route_c_multisection_rod_state_at_x` 等函数。

## 5. 闭合圆柱壳几何

初始圆柱壳由 `N_r` 根轴向杆围成。第 `a` 根杆的初始角度为

```math
\phi_a = \frac{2\pi a}{N_r},
\qquad a = 0,1,\dots,N_r-1.
```

初始杆基点为

```math
r_a^0 =
\begin{bmatrix}
0 \\
R_c \cos\phi_a \\
R_c \sin\phi_a
\end{bmatrix},
```

其中 `R_c` 是圆柱半径。默认初始杆应变为

```math
\xi_0 =
\begin{bmatrix}
0 & 0 & 0 & 1 & 0 & 0
\end{bmatrix}^T,
```

即杆沿全局 `x` 方向伸展。

周期条带 `s` 连接第 `s` 根杆和第 `(s+1) mod N_r` 根杆：

```math
(a_0, a_1) = (s, (s+1) \bmod N_r).
```

条带宽度由初始相邻杆基点距离给出：

```math
h_s = \|r_{a_1}^0 - r_{a_0}^0\|.
```

这一步把开口条带链改为周期环。闭合不是通过额外约束实现的，而是通过最后一个条带直接连接最后一根杆和第一根杆实现的。

## 6. 条带面插值

在某个轴向位置 `x`，相邻两根杆的状态分别是

```math
g_0(x) = (R_0(x), r_0(x)), \qquad
g_1(x) = (R_1(x), r_1(x)).
```

条带横向坐标记为 `y`，归一化坐标为

```math
\lambda = \frac{y}{h_s}, \qquad 0 \le \lambda \le 1.
```

位置使用线性插值：

```math
r(x,\lambda) = (1-\lambda) r_0(x) + \lambda r_1(x).
```

旋转使用 SO(3) 测地线插值。先定义相对旋转

```math
A = R_0^T R_1,
\qquad
\theta = \log(A) \in \mathbb{R}^3.
```

然后

```math
R(x,\lambda) = R_0(x) \exp(\lambda \widehat \theta).
```

代码中对应 `shell_state_periodic`。

## 7. 壳应变定义

条带面有两个方向的六维应变：

```math
\xi_1 =
\begin{bmatrix}
\kappa_1 \\
\Gamma_1
\end{bmatrix},
\qquad
\xi_2 =
\begin{bmatrix}
\kappa_2 \\
\Gamma_2
\end{bmatrix}.
```

总壳应变向量为

```math
\Xi =
\begin{bmatrix}
\kappa_1 \\
\Gamma_1 \\
\kappa_2 \\
\Gamma_2
\end{bmatrix}
\in \mathbb{R}^{12}.
```

设两根杆在 `x` 处的杆应变分别是

```math
\xi_0 =
\begin{bmatrix}
\kappa_0 \\
\Gamma_0
\end{bmatrix},
\qquad
\xi_1^{rod} =
\begin{bmatrix}
\kappa_1^{rod} \\
\Gamma_1^{rod}
\end{bmatrix}.
```

为了避免和壳方向应变混淆，下面把右杆曲率写为 `\kappa_R`、右杆平移应变写为 `\Gamma_R`：

```math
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
\end{bmatrix}.
```

相对旋转仍为

```math
A = R_L^T R_R,
\qquad
\theta = \log(A),
\qquad
S(\lambda)=\exp(\lambda \widehat \theta).
```

代码使用 SO(3) 右雅可比及其逆：

```math
J_r(\theta)
= I
- \frac{1-\cos\|\theta\|}{\|\theta\|^2}\widehat\theta
+ \frac{\|\theta\|-\sin\|\theta\|}{\|\theta\|^3}\widehat\theta^2,
```

```math
J_r(\theta)^{-1}
= I
+ \frac{1}{2}\widehat\theta
+ \left(
\frac{1}{\|\theta\|^2}
- \frac{1+\cos\|\theta\|}{2\|\theta\|\sin\|\theta\|}
\right)\widehat\theta^2.
```

当 `||theta||` 很小时，代码使用泰勒展开以避免数值奇异。

轴向旋转应变：

```math
\theta_s
= J_r(\theta)^{-1}(\kappa_R - A^T \kappa_L),
```

```math
\kappa_1
= S(\lambda)^T \kappa_L
+ J_r(\lambda\theta)(\lambda \theta_s).
```

轴向平移应变：

```math
\Gamma_1
= R(x,\lambda)^T
\left(
(1-\lambda) R_L \Gamma_L
+ \lambda R_R \Gamma_R
\right).
```

横向旋转应变：

```math
\kappa_2 = \frac{\theta}{h_s}.
```

横向平移应变：

```math
\Gamma_2 = \frac{R(x,\lambda)^T(r_R-r_L)}{h_s}.
```

最终：

```math
\Xi(q,x,\lambda,s)
=
\begin{bmatrix}
\kappa_1 \\
\Gamma_1 \\
\kappa_2 \\
\Gamma_2
\end{bmatrix}.
```

代码中对应 `shell_strain_periodic`。

## 8. 无应力参考应变

初始圆柱面本身已经有几何曲率。如果直接把 `Xi=0` 作为参考，会把初始圆柱误认为有应变。这里采用 Gauss 点参考模型：

```math
\Xi_0^g = \Xi(q_0, x_g, \lambda_g, s_g),
```

其中 `q_0` 是初始圆柱构型，`g` 表示某个 Gauss 积分点。

每个 Gauss 点的弹性应变为

```math
e_g(q) = \Xi_g(q) - \Xi_0^g.
```

因此初始构型的内力接近零：

```math
f_{int}(q_0) \approx 0.
```

代码中对应 `install_gauss_reference_internal_model`。

## 9. 材料矩阵和应力

壳的 12 维应变通过线性本构矩阵 `H` 得到广义应力：

```math
S_g = H e_g.
```

内能密度写为：

```math
\psi_g(q)
= \frac{1}{2} e_g(q)^T H e_g(q).
```

`backend_defs.py` 中 `make_H_6parameter_physical(E, nu, t, alpha_s, alpha_t)` 组装 `H`。主要刚度包括膜刚度、弯曲刚度、剪切刚度和 drilling 相关稳定项。

膜刚度尺度：

```math
C = \frac{E t}{1-\nu^2}.
```

弯曲刚度尺度：

```math
D = \frac{E t^3}{12(1-\nu^2)}.
```

剪切模量：

```math
G = \frac{E}{2(1+\nu)}.
```

剪切刚度尺度：

```math
K_s = \alpha_s G t I_2.
```

其中 `E` 是杨氏模量，`\nu` 是泊松比，`t` 是壳厚度。

## 10. Gauss 积分

每个条带、每个轴向分段采用 `2 x 2` Gauss 积分。标准 Gauss 点为

```math
\hat s,\hat t \in
\left\{
-\frac{1}{\sqrt 3},
+\frac{1}{\sqrt 3}
\right\}.
```

映射到轴向分段：

```math
x_g = x_k + \frac{L_k}{2}(1+\hat s).
```

映射到条带横向坐标：

```math
y_g = \frac{h_s}{2}(1+\hat t),
\qquad
\lambda_g = \frac{y_g}{h_s}.
```

积分权重：

```math
w_g = \frac{L_k h_s}{4}.
```

于是总弹性能近似为：

```math
\Pi_{int}(q)
= \sum_g w_g \frac{1}{2} e_g(q)^T H e_g(q).
```

## 11. 内力与切线刚度

定义应变对广义坐标的一阶导数：

```math
B_g(q) = \frac{\partial \Xi_g}{\partial q}.
```

代码中常见的 `Bzeta` / `Bpcs` 是 Route C 推导里的不同形式投影，最终用于组装内力和切线。

内力为内能对 `q` 的导数：

```math
f_{int}(q)
= \frac{\partial \Pi_{int}}{\partial q}
= \sum_g w_g B_g(q)^T S_g(q).
```

材料切线：

```math
K_{mat}(q)
= \sum_g w_g B_g(q)^T H B_g(q).
```

几何切线来自 `B_g(q)` 随 `q` 变化的二阶项：

```math
K_{geo,ij}(q)
= \sum_g w_g
\left[
\frac{\partial^2 \Xi_g}{\partial q_i \partial q_j}
\right]^T
S_g.
```

完整内力切线：

```math
K_{int}(q) = K_{mat}(q) + K_{geo}(q).
```

示例参数 `ROUTE_C_CYL_TANGENT_MODE` 可选择：

- 当前实现固定使用 `Kmat` 材料切线。

## 12. 外力和随动载荷

端点载荷以六维 wrench 表示：

```math
W =
\begin{bmatrix}
M \\
F
\end{bmatrix},
```

其中 `M` 是力矩，`F` 是力。载荷可定义在：

- `world`：全局坐标；
- `body` / `local`：加载点局部坐标；
- `base` / `rod_base`：对应杆基坐标。

如果载荷作用点在第 `a` 根杆第 `k` 段的局部比例位置 `\xi_p`，则

```math
x_p = x_k + \xi_p (x_{k+1}-x_k).
```

设加载点的位姿扰动雅可比为 `Z_p`。广义外力基本形式是：

```math
f_{ext}(q) = Z_p(q)^T W_{body}(q).
```

多个载荷时累加：

```math
f_{ext}(q)
= \sum_p Z_p(q)^T W_{body,p}(q).
```

载荷因子 `lambda` 作用为：

```math
f_{ext}^{load}(q,\lambda)
= \lambda f_{ext}(q).
```

随动载荷切线写为：

```math
K_{ext,ij}
=
\frac{\partial f_{ext,i}}{\partial q_j}
=
Z_{ij}^T W_{body}
+ Z_i^T \frac{\partial W_{body}}{\partial q_j}.
```

其中 `Z_ij` 是加载点位姿雅可比的二阶项。代码中对应 `route_c_demo_follower_load_force_tangent`。

## 13. 重力

重力作为世界坐标下的分布加速度加入。每个 Gauss 点先把世界重力转到当前局部体坐标：

```math
f_g^{body} = \rho t R_g^T g_{world}.
```

对应六维体 wrench：

```math
W_g^{grav}
=
\begin{bmatrix}
0 \\
f_g^{body}
\end{bmatrix}.
```

广义重力为：

```math
f_{grav}(q)
= \sum_g w_g Z_g(q)^T
\begin{bmatrix}
0 \\
\rho t R_g^T g_{world}
\end{bmatrix}.
```

如果启用 `ROUTE_C_CYL_GRAVITY_RAMP_WITH_LOAD=True`，重力也乘以载荷因子；否则重力在整个动态过程里按全量施加。

## 14. 质量矩阵

质量矩阵使用与壳面积一致的 zeta 投影路径，不使用人工对角伪质量。每个 Gauss 点的面积惯性矩阵为

```math
M_6 =
\begin{bmatrix}
J & 0 \\
0 & m I_3
\end{bmatrix},
```

其中

```math
J = \frac{\rho t^3}{12}
\operatorname{diag}(1,1,\alpha_d),
\qquad
m = \rho t.
```

`\alpha_d` 是 drilling 方向的转动惯性缩放。设 `Z_g` 把广义速度映射到 Gauss 点体速度：

```math
\eta_g = Z_g(q) \dot q.
```

则一致质量矩阵为：

```math
M(q)
= \sum_g w_g Z_g(q)^T M_6 Z_g(q).
```

代码默认可对质量矩阵做 lumping：

```math
M_{lumped,ii} = \sum_j |M_{ij}|.
```

对应 `route_c_multisection_zeta_mass_matrix` 和 `route_c_demo_mass_matrix`。

## 15. 阻尼

阻尼矩阵采用质量比例阻尼加单位阵阻尼：

```math
D(q) = \alpha_m M(q) + \alpha_I I.
```

其中

- `alpha_m = ROUTE_C_CYL_MASS_DAMPING`；
- `alpha_I = ROUTE_C_CYL_IDENTITY_DAMPING`。

## 16. 对流惯性项

当 `ROUTE_C_CYL_CONVECTIVE_INERTIA=True` 时，代码加入 zeta 基运动学的对流惯性项：

```math
c(q,\dot q) = c_Z(q,\dot q) + c_{ad}(q,\dot q).
```

Gauss 点体速度为：

```math
\eta_g = Z_g(q)\dot q.
```

如果 `Z_g` 随 `q` 变化，速度相关的附加加速度项为：

```math
a_{Z,g}
= \dot Z_g(q,\dot q)\dot q
= \sum_{i,j}
\dot q_i \dot q_j
\frac{\partial Z_{g,j}}{\partial q_i}.
```

于是

```math
c_Z
= \sum_g w_g Z_g^T M_6 a_{Z,g}.
```

`SE(3)` 的体坐标惯性项写为：

```math
c_{ad}
= -\sum_g w_g Z_g^T
\operatorname{ad}_{\eta_g}^T
M_6 \eta_g.
```

其中对六维向量 `eta=[omega, v]`，

```math
\operatorname{ad}_{\eta}
=
\begin{bmatrix}
\widehat\omega & 0 \\
\widehat v & \widehat\omega
\end{bmatrix}.
```

`ROUTE_C_CYL_CONVECTIVE_MODE` 有三种：

- `"lagged"`：每个时间步开始时冻结 `c`，稳健但不是完全隐式；
- `"implicit"`：在 Newton 当前迭代点评估 `M(q)`、`D(q)` 和 `c(q,\dot q)`，但切线仍用近似形式；
- `"fully_fd"`：对完整动态残差做中心差分切线，适合小规模校验，计算很慢。

## 17. 静力平衡方程

静力问题求解：

```math
R_{static}(q,\lambda)
= f_{int}(q) - f_{ext}(q,\lambda) = 0.
```

Newton 线性化为：

```math
\left[
K_{int}(q) - K_{ext}(q,\lambda) + \epsilon I
\right]\Delta q
= -R_{static}(q,\lambda),
```

其中 `epsilon` 是正则化参数。更新时使用步长裁剪和回溯线搜索：

```math
q_{new} = q + \alpha \Delta q,
\qquad
\alpha \in \{1, 1/2, 1/4, \dots\}.
```

线搜索接受条件是试探残差下降：

```math
\|R_{static}(q+\alpha\Delta q,\lambda)\|
<
\|R_{static}(q,\lambda)\|.
```

静力脚本使用多载荷步：

```math
\lambda_i = \lambda_{target}\frac{i}{N_{step}},
\qquad i=1,\dots,N_{step}.
```

如果 `ROUTE_C_CYL_LOAD_HISTORY="step"`，则直接一步加载到目标载荷。

## 18. 隐式 Euler 动态松弛

动态松弛求解的连续形式可写为：

```math
M(q)\ddot q
+ c(q,\dot q)
+ D(q)\dot q
+ f_{int}(q)
- f_{ext}(q,\lambda)
= 0.
```

隐式 Euler 离散中，未知量是 `q_{n+1}`。速度和加速度近似为：

```math
v_{n+1}
= \frac{q_{n+1}-q_n}{\Delta t},
```

```math
a_{n+1}
= \frac{q_{n+1}-q_n-\Delta t v_n}{\Delta t^2}.
```

动态残差为：

```math
R_{dyn}(q_{n+1})
= M(q_{n+1}) a_{n+1}
+ c(q_{n+1},v_{n+1})
+ D(q_{n+1}) v_{n+1}
+ f_{int}(q_{n+1})
- f_{ext}(q_{n+1},\lambda_{n+1}).
```

默认近似 Newton 切线为：

```math
K_{dyn}
= K_{int}
- K_{ext}
+ \frac{1}{\Delta t^2}M
+ \frac{1}{\Delta t}D
+ \epsilon I.
```

当 `convective_mode="fully_fd"` 时，`Kdyn` 改用完整残差的中心差分：

```math
(K_{dyn})_{:,j}
\approx
\frac{
R_{dyn}(q+h_j e_j)
- R_{dyn}(q-h_j e_j)
}{2h_j}.
```

## 19. Newmark 动力学

当 `ROUTE_C_CYL_INTEGRATOR="newmark"` 时，未知量仍是 `q_{n+1}`。Newmark 公式为：

```math
a_{n+1}(q)
=
\frac{
q - q_n - \Delta t v_n
- \Delta t^2(1/2-\beta)a_n
}{
\beta \Delta t^2
},
```

```math
v_{n+1}(q)
=
v_n
+ \Delta t\left[
(1-\gamma)a_n + \gamma a_{n+1}(q)
\right].
```

动态残差：

```math
R_{dyn}(q)
=
M(q)a_{n+1}(q)
+ c(q,v_{n+1}(q))
+ D(q)v_{n+1}(q)
+ f_{int}(q)
- f_{ext}(q,\lambda_{n+1}).
```

近似 Newton 切线：

```math
K_{dyn}
=
K_{int}
- K_{ext}
+ \frac{1}{\beta \Delta t^2}M
+ \frac{\gamma}{\beta \Delta t}D
+ \epsilon I.
```

`c(q,v)` 的导数通常不进入这个近似切线；如果需要校验，可用 `"fully_fd"` 让程序对完整残差做数值切线。

`cylinder_demo.py` 中还提供了自适应 Newmark 版本。若线搜索失败或动能、速度、静力残差增长过快，会缩小时间步重试：

```math
\Delta t_{trial} = \frac{\Delta t}{2^r},
\qquad r=0,1,\dots,r_{max}.
```

## 20. 动态松弛停止准则

动态过程除了要求每个时间步 Newton 动态残差下降，还用准静态残差判断是否已经松弛到平衡：

```math
R_{quasi}(q)
= f_{int}(q) - f_{ext}(q,\lambda).
```

保持阶段中，如果

```math
\|R_{quasi}\| < \texttt{static\_tol},
\qquad
\|v\| < \texttt{velocity\_tol},
```

则认为动态松弛达到静态平衡附近。

可选的 kinetic damping 会在动能出现局部峰值后清零速度：

```math
T = \frac{1}{2}v^T M v.
```

这有助于把动力学过程用作求静态平衡的阻尼迭代。

## 21. 结果字段说明

`run_case` 返回并保存的 JSON 中常见字段包括：

- `q`：最终广义坐标；
- `lambda`：最终载荷因子；
- `total_residual` / `dynamic_residual`：最终动态残差；
- `final_static_residual` / `quasi_residual`：最终准静态残差；
- `converged_time_steps`：完成的时间步数；
- `relaxed_static_state`：是否满足静态松弛判据；
- `loads`：实际施加的载荷列表；
- `rod_endpoint_response`：各杆末端位移、转角等响应；
- `rod_response_history`：保存状态对应的响应历史；
- `history`：Newton 迭代残差、步长、切线耗时等信息。

## 22. 主要参数

动态脚本 `example/run_closed_cylinder.py` 中常用参数：

- `ROUTE_C_CYL_N_RODS`：圆周方向杆数量；
- `ROUTE_C_CYL_N_SECTIONS`：轴向分段数；
- `ROUTE_C_CYL_RADIUS`：圆柱半径；
- `ROUTE_C_CYL_LENGTH`：圆柱长度；
- `ROUTE_C_CYL_FORCE`：端点力；
- `ROUTE_C_CYL_MOMENT`：端点力矩；
- `ROUTE_C_CYL_WRENCH_FRAME`：载荷坐标系；
- `ROUTE_C_CYL_LOAD_ROD_INDICES`：施加载荷的杆编号，或 `"all"`；
- `ROUTE_C_CYL_PER_ROD_WRENCH`：载荷是否按每根杆解释；
- `ROUTE_C_CYL_EXTRA_POINT_LOADS`：额外点载荷；
- `ROUTE_C_CYL_TARGET_LAMBDA`：目标载荷因子；
- `ROUTE_C_CYL_LOAD_HISTORY`：`"ramp"` 或 `"step"`；
- `ROUTE_C_CYL_INTEGRATOR`：`"euler"` 或 `"newmark"`；
- `ROUTE_C_CYL_DT`：时间步长；
- `ROUTE_C_CYL_RAMP_STEPS`：加载步数；
- `ROUTE_C_CYL_HOLD_STEPS`：保持阶段步数；
- `ROUTE_C_CYL_NEWTON_MAX_ITER`：每步 Newton 最大迭代次数；
- `ROUTE_C_CYL_TOL`：动态残差收敛阈值；
- `ROUTE_C_CYL_STATIC_TOL`：准静态残差阈值；
- `ROUTE_C_CYL_VELOCITY_TOL`：速度阈值；
- `ROUTE_C_CYL_REGULARIZATION`：Newton 矩阵正则化；
- `ROUTE_C_CYL_MASS_DAMPING`：质量比例阻尼；
- `ROUTE_C_CYL_IDENTITY_DAMPING`：单位阵阻尼；
- `ROUTE_C_CYL_MAX_STEP_NORM`：Newton 增量范数上限；
- `ROUTE_C_CYL_LINE_SEARCH_TRIALS`：线搜索次数；
- `ROUTE_C_CYL_TANGENT_MODE`：`"full"` 或 `"kmat"`；
- `ROUTE_C_CYL_CONVECTIVE_INERTIA`：是否启用对流惯性；
- `ROUTE_C_CYL_CONVECTIVE_MODE`：`"lagged"`、`"implicit"` 或 `"fully_fd"`；
- `ROUTE_C_CYL_GRAVITY_ENABLED`：是否启用重力；
- `ROUTE_C_CYL_GRAVITY`：重力向量；
- `ROUTE_C_CYL_GRAVITY_SCALE`：重力缩放；
- `ROUTE_C_CYL_SAVE_ANIMATION`：是否保存 GIF；
- `ROUTE_C_CYL_OUTPUT_DIR`：输出目录。

静力脚本 `example/run_closed_cylinder_static.py` 还包括：

- `ROUTE_C_CYL_STATIC_LOAD_STEPS`：静力载荷步数量；
- `ROUTE_C_CYL_STATIC_MAX_ITER`：每个载荷步最大 Newton 次数；
- `ROUTE_C_CYL_STATIC_REGULARIZATION_MAX`：正则化尝试上限。

## 23. 典型修改方式

改变圆柱离散密度：

```python
ROUTE_C_CYL_N_RODS = 12
ROUTE_C_CYL_N_SECTIONS = 8
```

施加总端部力到所有杆：

```python
ROUTE_C_CYL_FORCE = np.array([0.0, 0.0, -1.0], dtype=float)
ROUTE_C_CYL_LOAD_ROD_INDICES = "all"
ROUTE_C_CYL_PER_ROD_WRENCH = False
```

这里 `PER_ROD_WRENCH=False` 表示 `FORCE` 是总载荷，程序会除以被加载杆数量。

给某一根杆中点加点载荷：

```python
ROUTE_C_CYL_EXTRA_POINT_LOADS = [
    {
        "rod": 2,
        "section": 2,
        "xi": 0.5,
        "frame": "base",
        "force": [0.0, 0.0, -0.2],
        "moment": [0.0, 0.0, 0.0],
    },
]
```

使用更稳健但更慢的完整数值动态切线：

```python
ROUTE_C_CYL_CONVECTIVE_INERTIA = True
ROUTE_C_CYL_CONVECTIVE_MODE = "fully_fd"
ROUTE_C_CYL_FULLY_FD_EPS = 1e-6
```

这个设置只建议小杆数、小分段数校验时使用。

## 24. 实现流程总结

动态脚本的主流程是：

1. `load_route_c_dynamic_environment()` 载入 standalone 后端。
2. `install_periodic_cylinder_backend(env)` 把开口条带的壳状态函数替换为周期圆柱版本。
3. `install_cylindrical_model(...)` 生成初始圆柱杆模板、轴向节点、周期 Gauss 点和初始坐标 `q0`。
4. `install_gauss_reference_internal_model(env, q0)` 记录每个 Gauss 点的初始应变作为无应力参考。
5. 根据脚本参数生成端点载荷和额外点载荷。
6. 组装内力、外力、质量、阻尼、重力和可选对流惯性。
7. 使用隐式 Euler 或 Newmark 做动态松弛，或使用静力脚本做载荷步 Newton。
8. 保存历史图、最终形状、动画和 JSON 响应。

核心平衡关系可以概括为：

```math
f_{int}(q) - f_{ext}(q,\lambda) = 0
```

或带动态松弛：

```math
M(q)\ddot q
+ c(q,\dot q)
+ D(q)\dot q
+ f_{int}(q)
- f_{ext}(q,\lambda)
= 0.
```

这个示例的重点是：闭合拓扑直接体现在条带装配中，初始圆柱应变作为逐 Gauss 点参考态扣除，内力和随动外力尽量使用解析一阶/二阶导数，动态求解器再用隐式残差和线搜索保证数值稳健性。
