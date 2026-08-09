# 鱼尾 Cosserat Shell 双 Cable 实物辨识

## 1. 目标与边界

该目录用于辨识 `Example_fish_tail_cosserat_shell.py` 的干式结构与线缆参数。仿真对象是一片根部完全固定的 TPU 鱼尾，内部只有中心 rod 上的两根对置 cable。砝码不挂在 shell 端点，而是经过低摩擦滑轮直接给 cable 施加张力：

$$
T=m_w g,
\qquad g=9.80665\ \mathrm{m/s^2}.
$$

场景不直接移动 frame，也不使用弹簧代替 cable。`CableConstraint` 把给定张力转换为沿整条 cable 路径的广义力，随后经 `RigidMapping^T`、`Frames2StrainCosseratMapping^T` 和 `StrainAssemblyMapping^T` 返回 shell 的应变自由度。

这套实验可以辨识或校准：

1. 有效杨氏模量 $E$；
2. cable 张力/路径的有效尺度 $s_T$ 和必要时的预紧力 $T_0$；
3. 使用瞬态数据时的 Rayleigh 阻尼参数；
4. 独立横向或扭转载荷存在时的 shear/drilling 有效系数。

只靠两根对称 cable 的平面弯曲，不能可靠地同时辨识 $E$、$\nu$、shear correction 和 drilling correction。密度也不应从最终静止形状拟合，而应由实物质量和体积直接测量。当前模型不含流体力，因此该实验验证的是干式结构/线缆动力学，不是推进效率或水动力系数。

## 2. 几何与坐标

所有 base 位于直线 $x=z=0$，沿 $y$ 均匀排列；末端向两侧展开，形成无预应力的扇形参考构型。单位为 m：

| rod | base $(x,y,z)$ | tip $(x,y,z)$ | 长度 |
|---:|---:|---:|---:|
| 0 | $(0,-0.0550,0)$ | $(0.199918,-0.0900,0)$ | 0.202959 |
| 1 | $(0,-0.04125,0)$ | $(0.198252,-0.0675,0)$ | 0.199982 |
| 2 | $(0,-0.0275,0)$ | $(0.184387,-0.0450,0)$ | 0.185216 |
| 3 | $(0,-0.01375,0)$ | $(0.141917,-0.0225,0)$ | 0.142186 |
| 4 | $(0,0,0)$ | $(0.110000,0,0)$ | 0.110000 |
| 5 | $(0,0.01375,0)$ | $(0.141917,0.0225,0)$ | 0.142186 |
| 6 | $(0,0.0275,0)$ | $(0.184387,0.0450,0)$ | 0.185216 |
| 7 | $(0,0.04125,0)$ | $(0.198252,0.0675,0)$ | 0.199982 |
| 8 | $(0,0.0550,0)$ | $(0.199918,0.0900,0)$ | 0.202959 |

中心 rod 的 cable 导向盘半径由根部 10 mm 线性减小到末端 5 mm。两条 cable 位于局部 $+Z$ 和 $-Z$，因此构成同一 rod 的对置差动驱动。

## 3. Marker 与传感器

推荐使用 OptiTrack/Vicon 的 3--4 mm 反光球和至少六台相机，动态采样频率不低于 100 Hz。预算有限时可使用两台硬件同步、完成内外参标定的相机与小型 ArUco/AprilTag，但需要报告三维重建重复精度。单目视频不能提供本文拟合所需的可靠三维轨迹。

使用三枚固定在夹具上的配准 marker：

| marker | 坐标 m | 用途 |
|---|---:|---|
| R0 | $(-0.020,-0.055,0)$ | 根部下侧基准 |
| R1 | $(-0.020,0.055,0)$ | 根部上侧基准 |
| R2 | $(-0.020,0,0.030)$ | 提供非共线法向基准 |

使用九枚随鱼尾运动的 marker：

| marker | rod/frame | 参考坐标 m |
|---|---:|---:|
| M0 | 0/4 | $(0.099959,-0.090,0)$ |
| M1 | 0/8 | $(0.199918,-0.090,0)$ |
| M2 | 2/8 | $(0.184387,-0.045,0)$ |
| M3 | 4/2 | $(0.027500,0,0)$ |
| M4 | 4/4 | $(0.055000,0,0)$ |
| M5 | 4/8 | $(0.110000,0,0)$ |
| M6 | 6/8 | $(0.184387,0.045,0)$ |
| M7 | 8/4 | $(0.099959,0.090,0)$ |
| M8 | 8/8 | $(0.199918,0.090,0)$ |

scene 中这些 marker 是由 `RigidMapping` 映射到对应 frame 的可视化/观测点，`mapForces=False`，因此它们没有质量和刚度，也不会改变模型。

## 4. 实物装置

1. 打印鱼尾并记录打印方向、层高、填充方式和后处理。
2. 用刚性夹具完全固定直线 root edge，不允许夹具随载荷转动。
3. 两根 cable 穿过每个中心导向盘，分别位于局部 $+Z/-Z$。
4. cable 经过低摩擦定滑轮垂直向下连接砝码。记录滑轮半径、轴承和 cable 直径。
5. 最好在每根 cable 串联 0--5 N 小型拉力传感器。没有传感器时使用 $T=mg$，但滑轮摩擦会被吸收到待辨识的 `force_scale` 中。
6. 称量打印件质量，测量厚度至少九处；用这些值设置 `density` 和 `thickness`，不要把二者与 $E$ 一起盲拟合。

## 5. 加载试验

每个 load case 从无载、静止的独立初态开始，至少重复三次：

| 组别 | 左 cable 砝码 | 右 cable 砝码 | 识别作用 |
|---|---:|---:|---|
| baseline | 0 g | 0 g | 参考形状和配准 |
| L5/L10/L20/L30 | 5/10/20/30 g | 0 g | 一侧弯曲、$E$ 与 cable scale |
| R5/R10/R20/R30 | 0 g | 5/10/20/30 g | 对称性和未建模偏差 |
| B10/B20 | 10/20 g | 10/20 g | 共同预紧与轴向耦合 |

砝码在 1--2 s 内缓慢接入，随后记录到 marker 速度和位置变化进入测量噪声带。最终构型取最后一段稳定窗口的均值，不取单帧。为了辨识阻尼，再做 L20 和 R20 的阶跃加载/卸载，连续记录不少于 5 s 的 100--200 Hz 轨迹。

如需辨识 shear/drilling correction，增加一个独立测试：在上侧 lobe 的 M8 附近施加已知 $Y$ 向或偏心 $Z$ 向砝码，使横向剪切或扭转被单独激发。该数据只用于这些参数，不能继续用同一批数据宣称独立验证。

## 6. 数据记录

每一行至少记录：

- `trial_id`、时间戳、左右砝码质量；
- R0--R2 和 M0--M8 的三维位置，单位统一为 m；
- 可用时记录两根 cable 的实测张力；
- 试件编号、重复编号、温度和加载方向。

模板为 `data_template.csv`。不要先对 marker 轨迹做任意平滑；保留原始数据，并把滤波参数写入单独的处理记录。

## 7. 运行 SOFA 场景

编辑 `active_config.json` 中的左右砝码质量后运行：

```bash
cd /home/weizliu/sofa2
build/bin/runSofa \
  external/Cosserat/cosserat_shell/identification/fish_tail/Example_fish_tail_identification.py
```

批量记录 2000 步：

```bash
build/bin/runSofa -g batch -n 2000 \
  external/Cosserat/cosserat_shell/identification/fish_tail/Example_fish_tail_identification.py
```

输出位于 `outputs/<output_name>_timeseries.csv` 和 `outputs/<output_name>_summary.json`。场景从 `root.gravity` 读取壳体重力，cable 张力则由 `left_mass_kg/right_mass_kg` 计算，不会把砝码质量错误地加到 shell mass 中。

## 8. 参数拟合

获得包含 baseline 和至少两种非零载荷的实验 CSV 后运行：

```bash
python3 external/Cosserat/cosserat_shell/identification/fish_tail/fit_parameters.py \
  --experiment /absolute/path/to/fish_tail_measurements.csv \
  --fit young_modulus force_scale \
  --steps 2000 \
  --max-evals 12
```

脚本对每个 trial 启动独立 SOFA 进程，通过 R0--R2 做刚体配准，并比较 baseline-subtracted 位移：

$$
r_{i,k}(\theta)=
\frac{
\left[p_{i,k}^{\mathrm{sim}}(\theta)-p_{i,0}^{\mathrm{sim}}(\theta)\right]
-
\left[p_{i,k}^{\mathrm{exp}}-p_{i,0}^{\mathrm{exp}}\right]
}{\sigma_i}.
$$

参数由有界最小二乘求解：

$$
\theta^*=\arg\min_{\theta_{\min}\leq\theta\leq\theta_{\max}}
\frac12\sum_{i,k}\|r_{i,k}(\theta)\|_2^2.
$$

默认只拟合 `young_modulus` 和 `force_scale`。这是因为二者能被单侧/双侧稳定构型直接激发。阻尼需用完整时间序列另行拟合；$\nu$ 建议由材料试验给定；shear/drilling 必须加入独立横向或扭转载荷后再开放。

## 9. 验证而不是重复拟合

至少保留一种砝码大小和一次完整动态过程不参与拟合。报告：

$$
e_{\mathrm{RMS}}=
\sqrt{\frac{1}{N_mN_t}\sum_{i,k}
\|p_{i,k}^{\mathrm{sim}}-p_{i,k}^{\mathrm{exp}}\|_2^2},
$$

以及最大 marker 误差、tip 轨迹误差、左右加载对称性、重复试验标准差和参数置信区间。只有 hold-out 数据上的误差才能作为模型验证结果；拟合数据误差只能称为校准残差。
