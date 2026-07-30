# 单夹爪 Cosserat Shell 动力学辨识方案

本目录提供面向实体实验的单夹爪 Cosserat shell 辨识流程。场景包含一个开口平板壳体、四根对立布置的 cable 和七个映射 marker。原有的双夹爪交互示例不被修改。

## 1. 实验对象

四根 cable 的布置是每侧一对 antagonistic cable：

| 位置 | cable | 作用 |
|---|---|---|
| 左侧 | left_positive | 左侧正向偏置 cable |
| 左侧 | left_negative | 左侧反向偏置 cable |
| 右侧 | right_positive | 右侧正向偏置 cable |
| 右侧 | right_negative | 右侧反向偏置 cable |

每一侧用一个有符号命令表示差速驱动。设左右指令为 \(u_L,u_R\)，场景实际施加：

$$
u_{L+}=\max(u_L,0),\qquad
u_{L-}=\max(-u_L,0),
$$

$$
u_{R+}=\max(u_R,0),\qquad
u_{R-}=\max(-u_R,0).
$$

这符合 cable 只能拉、不能推的物理约束。同一侧不会同时主动拉动两个相反 cable。当前 CableConstraint 是理想单向位移约束，不是 cable 弹性本体模型，所以 cable 杨氏模量、线密度和预紧力不能仅凭稳定构型独立辨识。若实验需要这些参数，必须测 cable 张力，或在 SOFA 中增加具有弹性和质量的 cable 模型。

## 2. 文件和默认几何

~~~text
identification/
├── Example_single_gripper_identification.py
├── active_config.json
├── fit_parameters.py
├── README_zh.md
└── outputs/
~~~

只修改 active_config.json 中的材料、阻尼、质量和 cable 指令比例。砝码质量填写在
`cable_weights` 中；场景把它换算成 cable 张力，而不是创建一个额外的自由质量
DOF。默认几何为：

| 参数 | 值 |
|---|---:|
| rod 数 | 5 |
| PCS section 数 | 8 |
| shell 长度 | 0.30 m |
| shell 宽度 | 0.20 m |
| shell 厚度 | 0.01 m |
| cable 横向偏置 | 0.008 m |
| 时间步长 | 0.01 s |
| 重力 | \((0,0,-9.81)\,\mathrm{m/s^2}\) |

实体实验中应测量长度、宽度、厚度、rod 间距和 cable 偏置，不要通过拟合随意替代几何测量。实物若为平板或薄片，CABLE_OFFSET 应是 cable 中心线到对应 frame 中心线的实际法向距离。

## 3. Marker 布置

场景显示七个结构 marker。它们不是额外的力学自由度，而是通过 RigidMapping 从 Cosserat frame 映射出来的观测点。场景启动时会打印每个 marker 的 rod、section 和参考坐标。

| marker | 位置 | 用途 |
|---|---|---|
| M0_base | 中间 rod，第 0 section | 基座注册 |
| M1_left_mid | 左边界 rod，中部 | 左侧弯曲 |
| M2_left_tip | 左边界 rod，tip | 左侧末端位移 |
| M3_center_mid | 中间 rod，中部 | 中面参考 |
| M4_center_tip | 中间 rod，tip | 中心末端位移 |
| M5_right_mid | 右边界 rod，中部 | 右侧弯曲 |
| M6_right_tip | 右边界 rod，tip | 右侧末端位移 |

实体实验建议使用：

1. 至少 7 个可被运动捕捉系统识别的结构 marker；
2. 基座增加一个刚性 marker cluster；
3. 最好在基座放置 3 个不共线 marker，用于注册三维基座坐标系；
4. 左右 tip marker 安装在实际 cable 作用的同一 section 或端部 frame 上；
5. 记录相机坐标到 SOFA 坐标的刚体变换，不要直接混用两个坐标系。

只用一个 M0_base 只能注册位置，不能可靠地注册基座姿态。基座 cluster 不作为 shell 辨识点，但用于消除实验安装误差。

实验位置观测写为

$$
y_{m,k}^{\mathrm{exp}}=
\begin{bmatrix}r_{m,k}\\ \vartheta_{m,k}\end{bmatrix},
$$

第一版可只使用三维位置 \(r_{m,k}\)。若设备能稳定输出姿态，再将 frame 姿态加入目标函数。

## 4. SOFA 力学链路

场景复用 Cosserat shell 插件已有组件：

~~~text
Rigid3d frame states
        │
        ├─ Frames2StrainCosseratMapping
        ▼
rod strain states
        │
        ├─ StrainAssemblyMapping
        ▼
shell generalized strain q
        │
        ├─ ShellHookeLawForceField
        └─ CosseratMass
~~~

shell surface 和 marker 都从 frame state 通过 mapping 得到，因此它们与力学 frame 同步，不是独立的视觉轨迹。

若 \(q_f\) 是 frame 广义坐标，cable 局部约束力是 \(f_c\)，则 cable 对 frame 的广义力为

$$
Q_f=J_c^T f_c,\qquad
J_c=\frac{\partial x_c}{\partial q_f}.
$$

RigidMapping 负责 cable 点和 frame 的位置、速度以及力映射；CableConstraint 负责单向约束求解。若实验记录了 cable 张力 \(T_c\)，拟合时应优先使用张力数据，而不是把所有差异都归因于 shell 材料。

砝码在实体实验中挂在 cable 的 pull point 上。对于只关心动力学稳定后构型的辨识，
场景采用悬挂砝码的准静态等效：砝码质量直接换算为 cable 的恒定拉力，并通过
`CableConstraint` 施加到 cable。这样不会引入一个没有滑轮、导向和连接拓扑的独立
质量自由度，也不会把砝码错误地直接施加到 shell tip：

$$
T_{\mathrm{cable}}=m_{\mathrm{weight}}\,\lVert \mathbf g\rVert,
\qquad
\texttt{CableConstraint.valueType}=\texttt{force}.
$$

代码中的灰色小球只用于显示 cable 的砝码挂接位置，并通过 `RigidMapping` 跟随
对应 base frame；它不是承载动力学质量的独立物体。真正进入 shell 的力是
`CableConstraint` 的张力，再由 cable 的 `RigidMapping` 映射到 frame，最后由
SOFA 的映射转置作用到 shell 自由度。shell 惯性和 shell 自身重力仍由
`CosseratMass` 计算。砝码质量应包含挂钩和连接件，不能只填写砝码标称值。

这个等效适用于本辨识目标：比较动力学稳定后的构型。若以后要辨识砝码的摆动、
滑轮摩擦、绳长变化或释放瞬间的惯性，则需要另外建立真实的滑轮/导向和动态砝码
模型，不能继续把 `T=mg` 当作完整瞬态模型。

## 5. 动态稳定构型 protocol

本方案不调用独立静力学求解器。每个工况按以下顺序运行：

1. 在多个动力学时间步内将 cable 位移或等效砝码张力逐步 ramp 到目标值；
2. 用 SOFA Euler implicit 继续积分；
3. 等待 marker 速度足够小；
4. 在连续窗口中记录 marker、frame、cable 位移和可用的 cable 约束力；
5. 用窗口均值作为稳定构型，用标准差表示残余振动和测量噪声。

记录窗口 \(W\) 的均值和方差为

$$
\bar y_m=\frac{1}{|W|}\sum_{k\in W}y_{m,k},
\qquad
\sigma_m^2=\frac{1}{|W|-1}
\sum_{k\in W}\left(y_{m,k}-\bar y_m\right)^2.
$$

可用最近 \(N_v\) 步速度定义稳定条件：

$$
v_{\mathrm{rms}}=
\left(\frac{1}{N_v}\sum_{k=1}^{N_v}\|v_{m,k}\|^2\right)^{1/2}
<\varepsilon_v.
$$

第一轮实验建议 \(N_v=50\)，\(\varepsilon_v\) 根据 marker 定位噪声设置。不要只判断某一个时间步的速度，否则瞬时过零可能被误判为稳定。

## 6. 实验流程

### 阶段 A：几何和质量标定

1. 不通电、不挂砝码，记录完全伸直的初始构型；
2. 测量 shell 长度、宽度、厚度、rod 间距、cable 偏置和端点位置；
3. 测量空载总质量、挂钩质量和每个砝码质量；
4. 用基座 marker cluster 建立实验坐标系；
5. 在 active_config.json 中固定实测几何和质量。

### 阶段 B：空载动态基线

四根 cable 命令保持零，记录释放后的自由衰减。该阶段用于检查重力方向、坐标注册、shell 总质量、惯性响应和 Rayleigh damping。稳定构型不能区分质量和阻尼：质量由加速度和频率决定，阻尼由衰减率和 settling time 决定。

### 阶段 C：单 cable

依次只驱动一个 cable，其余 cable 保持零：

1. left_positive；
2. left_negative；
3. right_positive；
4. right_negative。

每根 cable 至少做 \(0,5,10,15,20\,\mathrm{mm}\) 五个位移水平，每个水平都执行 ramp、settle 和 record。该阶段主要识别弯曲刚度、cable 作用线、偏置距离和 motor 位移比例。

### 阶段 D：双边组合

同向实验：

$$
(u_L,u_R)=(u,u)
$$

用于检查左右对称性和整体弯曲；对立实验：

$$
(u_L,u_R)=(u,-u)
$$

用于激发扭转、横向耦合和 drilling 响应。若正负方向不对称，先检查 cable 预紧、摩擦、安装偏置和坐标注册，不要马上修改材料参数。

### 阶段 E：砝码

砝码应直接挂在 cable 的 pull point 上，而不是固定在 shell tip。仿真中不创建独立
动力学砝码，而是对相应 cable 使用 force mode。依次做：

1. 左 tip 挂 \(5,10,20\,\mathrm{g}\)，右侧为零；
2. 右 tip 挂 \(5,10,20\,\mathrm{g}\)，左侧为零；
3. 两侧同时挂相同砝码。

仿真中设置 `cable_weights.left_mass` 和 `cable_weights.right_mass`，控制器每个
时间步把它们转换为 `CableConstraint` 的 force value：

$$
T_L=m_L\lVert\mathbf g\rVert,
\qquad
T_R=m_R\lVert\mathbf g\rVert.
$$

每个工况建议重复至少 3 次。若左右各有一对相反 cable，则同一侧只激活与命令
符号相符的那一根 cable，另一根 cable 的 force 设置为零；这保持了 cable 只能
拉不能推的约束。

## 6.1 实体实验的传感器和安装

推荐的主测量系统是光学运动捕捉，而不是只用一只普通 RGB 相机：

| 测量量 | 推荐设备 | 推荐指标 | 用途 |
|---|---|---:|---|
| shell 构型 | 6 相机光学 motion-capture + 反光球 marker | 100--200 Hz，位置噪声尽量小于 0.2 mm | 直接得到 3D marker 轨迹 |
| cable 张力 | 每根 cable 一个 inline load cell | 采样至少 200 Hz，量程约为最大张力的 2--3 倍 | 测真实 \(T_c\)，避免把滑轮摩擦误认为材料刚度 |
| cable 位移/长度 | 电机编码器或线性位移传感器 | 分辨率约 0.1 mm，至少 100 Hz | 得到 cable 实际收放量 |
| 砝码质量 | 电子秤 | 分辨率至少 0.1 g | 标定 \(m\)，包含挂钩和连接件 |

如果暂时没有专业 motion-capture，可用双目相机或多相机加 AprilTag/圆形
marker 做验证，但必须先用标定板得到相机内参、外参和三维重建误差。单目相机
不能可靠地给出本实验所需的三维弯曲和扭转。IMU 可以作为高速运动的辅助测量，
不建议用它替代光学 marker，因为积分漂移会污染稳定构型。

实体模型建议使用以下 marker 数量：

1. 壳体结构 marker：至少 7 个，对应场景里的 `M0_base`--`M6_right_tip`；
2. 基座刚体 cluster：在 `M0_base` 附近再放 2 个不共线 marker，因此基座姿态
   一共由 3 个 marker 注册；这两个附加 marker 不需要作为 shell 自由度；
3. cable 作用点 marker：每根 cable 的实际导向/连接位置各 1 个，共 4 个，
   用于检查 cable 偏置和 pull point 是否与仿真一致。

因此推荐总数为 \(7+2+4=13\) 个物理 marker；最低可运行配置是场景的 7 个结构
marker 加上基座额外 2 个 marker，即 9 个。四个 cable 作用点 marker 可不参与
材料拟合，但建议保留，因为它能直接发现左右安装不对称。

安装规则：

- marker 不能贴在会局部剥离或起皱的薄膜边缘；应贴在 frame 对应的刚性小区域；
- `M1/M2`、`M3/M4`、`M5/M6` 分别尽量与场景的左、中、右 rod 和 section 对齐；
- 基座 cluster 必须固定在同一个刚性安装件上；
- cable load cell 应安装在 cable 与砝码/导向之间的受力路径上，不能安装在一个
  不承受同一根 cable 张力的旁路结构上；
- 所有设备使用同一个硬件触发或记录同步脉冲，时间戳误差应明显小于一个 SOFA
时间步 \(dt=0.01\,\mathrm{s}\)。

## 6.2 现实实验怎么做

### 第一步：零载和坐标标定

1. 不挂砝码、不拉 cable，保持 gripper 在初始姿态；
2. 采集至少 5 s 的静止 marker 数据，计算每个 marker 的均值和标准差；
3. 记录基座 cluster 的三维坐标，并把实验坐标系注册到 SOFA 的 base frame；
4. 测量 shell 的长度、宽度、厚度、rod 间距、四根 cable 的偏置和连接点；
5. 记录空载质量、挂钩质量、每个砝码质量以及 load-cell 零偏。

### 第二步：单 cable 位移实验

依次只收紧一根 cable，其他三根保持松弛或明确的零预紧。建议位移水平为
\(0,5,10,15,20\,\mathrm{mm}\)，每个水平按“ramp 2 s、继续运动 3--5 s、稳定
记录 3 s”的流程执行。每个水平重复 3 次，并记录 marker、cable 长度和张力。

### 第三步：砝码实验

砝码应通过 cable 悬挂并沿导向方向运动，而不是直接粘在 shell 上。左右两侧
分别做 \(5,10,20\,\mathrm{g}\) 单边工况，再做两侧相同质量和两侧不同质量工况。
每次挂上砝码后等待运动稳定，再记录至少 3 s。若有 load cell，以实测平均张力
作为辨识输入；若没有 load cell，第一版才使用
\(T=m\lVert\mathbf g\rVert\)，并在报告中注明忽略滑轮摩擦。

### 第四步：双 cable 对立实验

同一侧的 positive/negative cable 不同时施加正张力。左右两侧用相反 cable
组合产生差速弯曲和扭转。该组数据主要用于验证 cable 作用线、横向耦合和
drilling 参数，不能只用它来拟合 Young's modulus。

## 6.3 你需要交给我的数据

每个工况至少提供一个 CSV 和一个元数据 JSON。CSV 推荐包含：

```text
time_s,trial_id,
left_positive_length_m,left_negative_length_m,
right_positive_length_m,right_negative_length_m,
left_positive_force_N,left_negative_force_N,
right_positive_force_N,right_negative_force_N,
M0_base_x,M0_base_y,M0_base_z,
M1_left_mid_x,M1_left_mid_y,M1_left_mid_z,
M2_left_tip_x,M2_left_tip_y,M2_left_tip_z,
M3_center_mid_x,M3_center_mid_y,M3_center_mid_z,
M4_center_tip_x,M4_center_tip_y,M4_center_tip_z,
M5_right_mid_x,M5_right_mid_y,M5_right_mid_z,
M6_right_tip_x,M6_right_tip_y,M6_right_tip_z
```

推荐同时提供：

- `marker_names` 与每个 marker 的安装说明；
- 相机坐标到基座坐标的刚体变换；
- 每个砝码和挂钩的质量；
- cable 直径、长度、材料和初始预紧；
- cable 导向轮数量、直径和是否存在明显摩擦；
- SOFA 时间步对应的实验采样率；
- 每个 trial 的 cable 命令、砝码质量、开始时间和结束时间；
- load-cell 的量程、零偏和校准系数；
- 一段空载基线数据和一段重复实验数据。

如果没有 load cell，也请提供砝码实际质量和滑轮布置照片/尺寸；我会先用
\(T=mg\) 跑辨识，再用左右上拉与下放实验估计摩擦造成的张力差。不要只发最终
几个 marker 坐标，必须保留完整时间序列，否则无法区分刚度误差、阻尼误差和
坐标注册误差。

收到数据后，辨识顺序是：

1. 用空载基线校正坐标、重力方向和初始构型；
2. 用单 cable 工况拟合 cable 偏置、位移比例和主要弯曲刚度；
3. 用砝码工况拟合/验证张力到构型的关系；
4. 用双边对立工况辨识横向耦合和 drilling 敏感参数；
5. 用未参与拟合的重复工况做最终验证，并输出 marker 误差、张力误差和稳定
   窗口统计。

## 7. 参数辨识策略

稳定构型适合拟合：

- \(E\)、\(\nu\)；
- shear_correction；
- drilling_correction，仅在扭转数据对其敏感时拟合；
- shell 厚度 \(t\)，若没有可靠实测值；
- cable 偏置和位移比例；
- 有张力传感器时的 cable 预紧和弹性参数。

shell 能量写为

$$
E_{\mathrm{shell}}(q;\theta_m)
=\frac12\sum_g w_g
\Delta\Xi_g(q)^T H(\theta_m)\Delta\Xi_g(q).
$$

对工况集合 \(\mathcal T\)，稳定构型目标函数为

$$
\min_{\theta}J(\theta)
=\sum_{t\in\mathcal T}\sum_m
\left\|W_m
\left(\bar y_{m,t}^{\mathrm{sim}}(\theta)
-\bar y_{m,t}^{\mathrm{exp}}\right)\right\|_2^2.
$$

仅用稳定构型不能独立辨识 density、转动惯量、Rayleigh mass damping、Rayleigh stiffness damping 和 cable 质量。它们必须利用完整瞬态序列、固有频率、峰值过冲、衰减包络和 settling time 拟合：

$$
J_{\mathrm{dyn}}=
\sum_k\|W_v(v_k^{\mathrm{sim}}-v_k^{\mathrm{exp}})\|_2^2
+\lambda_T(T_{\mathrm{settle}}^{\mathrm{sim}}
-T_{\mathrm{settle}}^{\mathrm{exp}})^2.
$$

先用空载和单 cable 数据辨识，再用双边和砝码工况做独立验证。不要用同一组数据同时拟合和宣称验证。

## 8. 运行方式

交互运行：

~~~bash
cd /home/weizliu/sofa2
build/bin/runSofa \
  external/Cosserat/cosserat_shell/identification/Example_single_gripper_identification.py
~~~

键盘：Q/A 控制左侧正/反向，U/J 控制右侧正/反向，1/2 分别给左右 cable 增加 5 g 砝码，0 清除砝码，P 开始自动 protocol，R 重置。

自动运行前把 active_config.json 中的 auto_protocol 改为 true，并设置 output_name：

~~~bash
cd /home/weizliu/sofa2
build/bin/runSofa -g batch -n 7600 \
  external/Cosserat/cosserat_shell/identification/Example_single_gripper_identification.py
~~~

输出为 identification/outputs/<output_name>_timeseries.csv 和 identification/outputs/<output_name>_summary.json。自动协议包括 baseline、四个单 cable、双边同向、双边反向和 cable 砝码工况；每个工况包括 100 步 ramp、300 步 settle、100 步 record、100 步 release 和 300 步 reset。

## 9. 参数拟合脚本

实验 summary JSON 需要包含 trial_marker_means，格式与 SOFA 输出相同。运行：

~~~bash
python3 external/Cosserat/cosserat_shell/identification/fit_parameters.py \
  --experiment /path/to/experiment_summary.json \
  --fit young_modulus shear_correction drilling_correction cable_scale \
  --steps 7600 --max-evals 20 \
  --output external/Cosserat/cosserat_shell/identification/outputs/fit_result.json
~~~

脚本每次候选参数都启动独立的 build/bin/runSofa 进程，结束后恢复 active_config.json。它只拟合对稳定构型敏感的参数；质量和阻尼应由另外的瞬态拟合完成。

## 10. 验收检查

至少检查：

1. baseline 左右 marker 的对称误差；
2. 单 cable 正负方向是否产生符号相反的位移；
3. bilateral same 是否产生预期整体弯曲；
4. bilateral opposite 是否产生扭转而无非物理横向漂移；
5. cable 砝码增加时位移和 cable 张力是否单调；
6. 稳定窗口标准差是否小于 marker 定位噪声；
7. 拟合后未参与拟合的双边和 cable 砝码工况是否仍然正确。

最后一项是必要的泛化检查。只拟合一个 cable 和一个砝码工况，不能证明整个单夹爪模型已经被辨识。
