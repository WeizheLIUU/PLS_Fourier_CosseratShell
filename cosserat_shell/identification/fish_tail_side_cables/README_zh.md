# 鱼尾两侧四缆索 Cosserat shell 辨识

## 目标

本目录是尾侧缆索鱼尾的独立辨识包，不修改旧的 `identification/fish_tail` 中心 rod 双缆索实验。四条缆索分别位于 rod 0 与 rod 8 的局部 $-Z/+Z$ 侧。所有缆索使用 SOFA `CableConstraint` 的 **force** 模式，不直接移动 frame 或 cable 位移。

实物中砝码经低摩擦定滑轮拉 cable，仿真输入为

$$
T_j=s_Tm_jg+T_0,
\qquad g=9.80665\ \mathrm{m/s^2},
$$

其中 $m_j$ 是第 $j$ 条 cable 的砝码质量，$s_T$ 是待校准的有效传力尺度，$T_0$ 为可选预紧力。砝码不会加入壳体质量。cable 产生的力经 `RigidMapping`、`Frames2StrainCosseratMapping` 和 `StrainAssemblyMapping` 的转置传回 shell strain 自由度，因此形变仍完全由 Cosserat shell 的动力学产生。

## 场景与实验序列

以下八个文件均可直接用 `build/bin/runSofa` 打开。前五个是最低辨识集，后面三个用于增强可观测性和独立验证。

| 场景 | 砝码配置 | 作用 | 用于静态拟合 |
|---|---|---|---|
| `01_gravity_baseline.py` | 全部 0 g | 零载参考、重力 sag 与相机配准 | 是，baseline |
| `02_left_minus_z_single.py` | rod 0，$-Z$ cable 20 g | 下侧单 cable 弯曲 | 是 |
| `03_left_plus_z_single.py` | rod 0，$+Z$ cable 20 g | 左侧反向弯曲、对称性 | 是 |
| `04_right_minus_z_single.py` | rod 8，$-Z$ cable 20 g | 上侧单 cable 弯曲 | 是 |
| `05_right_plus_z_single.py` | rod 8，$+Z$ cable 20 g | 右侧反向弯曲、对称性 | 是 |
| `06_pair_cotension.py` | rod 0 两条 cable 各 20 g | 共同拉紧、轴向/膜耦合 | 建议验证 |
| `07_bilateral_differential.py` | 左 $-Z$、右 $+Z$ 各 20 g | 全尾耦合弯曲与扭转 | 留作 hold-out 验证 |
| `08_left_step_release.py` | 左 $-Z$ 20 g，第 700 步卸载 | 阻尼与动态响应 | 否 |

20 g 只是安全起点。真实实验建议每一单 cable 做 $5,10,20,30$ g 四级载荷，每个工况从无载独立初态开始，至少三次重复。拟合只使用部分载荷大小，保留至少一组载荷与第 7 组作为完全独立的验证数据。

## Marker、传感器和记录量

场景中可见三枚黑色固定 marker `R0--R2`，以及十枚随 shell frame 运动的彩色 marker `M0--M9`。`R0--R2` 固定在夹具上，用于将相机/OptiTrack 坐标刚体配准到模型坐标；移动 marker 映射到相应 rod 的 PCS frame，`mapForces=False`，没有质量、刚度或外力，因此不会改变物理模型。

推荐 OptiTrack/Vicon：3--4 mm 反光球、至少六台相机、100 Hz 以上。预算有限可使用标定后的同步双目系统和 ArUco/AprilTag；单目系统不应作为三维辨识主数据。每条 cable 最好串联 0--5 N 拉力传感器。没有传感器时，滑轮摩擦和路径损失由拟合的 $s_T$ 吸收。

每个实验样本应记录：

1. `trial_id`、`repeat_id`、`time_s`；
2. 四条 cable 的砝码质量；可用时同步记录实际张力；
3. `R0--R2` 和 `M0--M9` 的三维位置，统一用 m；
4. 试件编号、温度、打印方向、加载方向和滑轮/导向条件。

创建 CSV 模板：

```bash
cd /home/weizliu/sofa2
python3 external/Cosserat/cosserat_shell/identification/fish_tail_side_cables/make_data_template.py
```

运行时控制台每 `print_stride`（默认 100）步输出四条命令张力和全部移动 marker 的世界坐标，并持续生成：

```text
outputs/<case>_timeseries.csv
outputs/<case>_summary.json
```

`summary.json` 的 `settled_marker_means_m` 是最后 `settled_window` 个记录点的均值；静态辨识用该均值，阻尼辨识使用完整时间序列。

## 实物操作

1. 刚性夹持整条 root edge，夹具不能转动。
2. 在夹具上固定三个非共线的 `R0--R2`；在 scene 启动日志中会打印它们以及 `M0--M9` 的设计坐标。
3. 在对应 frame 处安装轻量 marker，尽量使 marker 球心落在 SOFA 显示球心位置，避免支架质量和偏心。
4. 每条 cable 经独立低摩擦滑轮连接砝码，避免 cable 与导向盘边缘摩擦。
5. 缓慢接入砝码，等待 marker 速度进入相机噪声带后记录至少 1 s。只有 `08_left_step_release.py` 用于快速阶跃/卸载。

## 运行 SOFA

```bash
cd /home/weizliu/sofa2
build/bin/runSofa \
  external/Cosserat/cosserat_shell/identification/fish_tail_side_cables/02_left_minus_z_single.py
```

批处理记录 2000 步：

```bash
build/bin/runSofa -g batch -n 2000 \
  external/Cosserat/cosserat_shell/identification/fish_tail_side_cables/02_left_minus_z_single.py
```

按顺序运行全部稳定构型工况：

```bash
python3 external/Cosserat/cosserat_shell/identification/fish_tail_side_cables/run_protocol.py \
  --steps 2000
```

编辑 `active_config.json` 可设定任意四条砝码、材料和阻尼，然后运行公共 scene：

```bash
build/bin/runSofa \
  external/Cosserat/cosserat_shell/identification/fish_tail_side_cables/side_cable_identification_scene.py
```

## 参数拟合

实验 CSV 至少需要 `01_gravity_baseline` 和两组非零单 cable trial。默认拟合有效杨氏模量 $E$ 和 cable 传力尺度 $s_T$：

```bash
python3 external/Cosserat/cosserat_shell/identification/fish_tail_side_cables/fit_parameters.py \
  --experiment /absolute/path/to/measurements.csv \
  --fit young_modulus force_scale \
  --steps 2000 --max-evals 12
```

拟合器先由 `R0--R2` 作刚体配准，再比较相对于 gravity baseline 的 marker 位移：

$$
\theta^*=\arg\min_\theta\frac12\sum_{k,i}
\left\|
\frac{
\left(p^{\mathrm{sim}}_{k,i}(\theta)-p^{\mathrm{sim}}_{0,i}(\theta)\right)-
\left(p^{\mathrm{exp}}_{k,i}-p^{\mathrm{exp}}_{0,i}\right)}{\sigma}
\right\|_2^2.
$$

其中 $sigma$ 是 marker 的位置噪声标准差，默认 0.5 mm。密度应由试件质量/体积直接测量，不应从最终稳定构型拟合；Rayleigh 阻尼应仅用 `08_left_step_release` 的完整轨迹拟合；泊松比建议由材料试验给定。只有增加独立横向或扭转载荷后，才应开放拟合 shear/drilling correction。
