# Cosserat Shell 经典静力 Benchmark 验证

本文记录当前 rod-based Cosserat shell 与 Sze、Liu、Lo 经典几何非线性壳 benchmark 的对比。

验证目标不是只观察变形图是否相似，而是使用论文给出的材料、几何、边界条件和离散参考数据，逐载荷点比较端点位移。

参考文献：

> K. Y. Sze, X. H. Liu, S. H. Lo, *Popular benchmark problems for geometric nonlinear analysis of shells*, Finite Elements in Analysis and Design 40 (2004), 1551-1569.

本地论文文件：

```text
example/benchmark_outputs/cantilever_end_moment/bench.pdf
```

## 1. 已完成的验证范围

目前完成两个左端固支、右端加载的开放悬臂条带算例：

1. 论文 3.1 节：端剪力悬臂条带，对应 Figure 2b 和 Table 2a。
2. 论文 3.2 节：端力矩悬臂条带，对应 Figure 3b 和 Table 3a。

这两个算例不包含闭合圆柱、碰撞、接触或屈曲路径跟踪，适合优先验证：

- 左端固支边界；
- 大转动客观性；
- PCS 杆重建；
- 壳弯曲刚度；
- `Frames2StrainCosseratMapping` 的力回传；
- 静力载荷续接；
- 不同 section 数下的结果一致性。

## 2. 公共材料和截面参数

两个算例均采用各向同性线弹性材料：

$$
E=1.2\times10^6,
\qquad
\nu=0,
$$

条带宽度和厚度为：

$$
b=1,
\qquad
h=0.1.
$$

截面惯性矩为：

$$
I=\frac{bh^3}{12}=\frac{1\times0.1^3}{12}.
$$

对应弯曲刚度：

$$
EI=100.
$$

当前离散使用三根沿长度方向的 Cosserat rods。相邻 rods 之间形成两个开放 strips，不闭合首尾 strip。

每根 rod 使用 PCS 离散：

$$
g_k(s)=g_k(0)\exp\left(s\widehat{\xi_k}\right),
\qquad 0\le s\le L_k.
$$

## 3. 左端边界条件

论文中的左端为完全固支边界。SOFA 场景中：

- `base_mo` 保存每根 rod 的参考基座；
- 每根 rod 的 `FramesMO[0]` 使用 `FixedProjectiveConstraint`；
- 六个刚体分量均被固定，包括三维平移和三维旋转。

数学上：

$$
\delta r(0)=0,
\qquad
\delta\theta(0)=0.
$$

因此左端不是只固定位置而放开转角，也不是用低刚度罚弹簧近似固支。

## 4. 静力求解方式

最终静力平衡方程是：

$$
R(q,\lambda)
=
f_{\mathrm{int}}(q)-\lambda f_{\mathrm{ext}}(q)=0.
$$

其中 $\lambda$ 是载荷因子。场景使用平滑加载：

$$
s=\min\left(1,\frac{n}{N_{\mathrm{ramp}}}\right),
$$

$$
\lambda(s)=s^2(3-2s).
$$

加载完成后保持最终载荷，使一阶隐式松弛继续收敛。这个过程只改变到达平衡点的数值路径，不改变最终材料参数、外力或静力平衡方程。

最终收敛检查使用最近若干步的 tip 位移变化：

$$
\frac{\max_j\|x_{\mathrm{tip}}^{n-j}-x_{\mathrm{tip}}^n\|}{L}
<2\times10^{-7}.
$$

## 5. Benchmark 1：悬臂端剪力

### 5.1 参数

论文参数为：

$$
L=10,
\qquad
P_{\max}=4.
$$

比较 20 个均匀载荷点：

$$
\frac{P}{P_{\max}}
\in
\{0.05,0.10,\ldots,1.00\}.
$$

论文参考数据来自 Table 2a 的 `16 x 1 S4R` 结果。

### 5.2 外力在 SOFA 中的施加

端剪力通过 SOFA 原生 `ConstantForceField<Rigid3d>` 施加到三根 rods 的末端 frames：

$$
F_a=\frac{P}{N_r}e_z,
\qquad a=1,\ldots,N_r.
$$

frame 上的力通过 mapping 的转置雅可比回传：

$$
f_q=J_{\mathrm{frame}\leftarrow q}^{T}f_{\mathrm{frame}}.
$$

完整传递链为：

$$
f_{\mathrm{frame}}
\xrightarrow{\ J^T\ }
f_{\mathrm{rod\ strain}}
\xrightarrow{\ \mathrm{StrainAssembly}^T\ }
f_{\mathrm{shell}}.
$$

验证过程中曾尝试用 `ShellPointWrenchForceField` 直接装配端剪力。该路径满载竖向位移约为 `5.02`，明显偏离论文的 `6.698`。改用 frame 原生外力后得到 `6.68238`。

因此本 benchmark 使用 frame 外力路径。这个结果也说明：验证本构时必须先保证外力的作用点、坐标系和 $J^T$ 映射与论文边界条件一致。

### 5.3 位移和误差定义

初始 tip 坐标为 $(L,0,0)$。数值结果使用：

$$
-U_{\mathrm{tip}}=L-x_{\mathrm{tip}},
$$

$$
W_{\mathrm{tip}}=-z_{\mathrm{tip}}.
$$

与 S4R 数据的联合相对误差定义为：

$$
e_{\mathrm{tip}}
=
\frac{
\sqrt{
(-U_h+U_{\mathrm{S4R}})^2
+(W_h-W_{\mathrm{S4R}})^2
}
}{
\sqrt{
U_{\mathrm{S4R}}^2+W_{\mathrm{S4R}}^2
}
}.
$$

### 5.4 结果

20 个载荷点的统计：

| 指标 | 结果 |
|---|---:|
| 最大联合端点差异 | 0.321% |
| 平均联合端点差异 | 0.261% |
| 满载联合端点差异 | 0.232% |

满载结果：

| 数据 | $-U_{\mathrm{tip}}$ | $W_{\mathrm{tip}}$ |
|---|---:|---:|
| Sze S4R | 3.286 | 6.698 |
| Cosserat shell，8 sections | 3.27857 | 6.68238 |

关键载荷点另外使用 16 sections 复核，所有运行均满足静力收敛判据。

### 5.5 输出

- `example/benchmark_outputs/cantilever_end_shear/cantilever_end_shear_sze_comparison.csv`
- `example/benchmark_outputs/cantilever_end_shear/cantilever_end_shear_sze_comparison.png`
- `example/benchmark_outputs/cantilever_end_shear/Figure_2b_end_shear.png`
- `example/benchmark_outputs/cantilever_end_shear/Figure_2b_end_shear.pdf`

Figure 2b 风格图以 tip 位移为横轴，以 $P/P_{\max}$ 为纵轴，并在同一张图中显示 $-U_{\mathrm{tip}}$ 和 $W_{\mathrm{tip}}$。

![端剪力 Figure 2b 对比](../example/benchmark_outputs/cantilever_end_shear/Figure_2b_end_shear.png)

## 6. Benchmark 2：悬臂端力矩

### 6.1 参数和解析解

论文参数为：

$$
L=12,
$$

$$
M_0=\frac{EI}{L}=\frac{25}{3},
$$

$$
M_{\max}=2\pi M_0=\frac{50\pi}{3}.
$$

在纯端力矩下，条带形成常曲率圆弧：

$$
\kappa=\frac{M}{EI}.
$$

弧长坐标 $s$ 处的解析中心线为：

$$
x(s)=\frac{\sin(\kappa s)}{\kappa},
$$

$$
z(s)=\frac{\cos(\kappa s)-1}{\kappa}.
$$

tip 位移为：

$$
-U_{\mathrm{tip}}
=
L-\frac{\sin(\kappa L)}{\kappa},
$$

$$
W_{\mathrm{tip}}
=
\frac{1-\cos(\kappa L)}{\kappa}.
$$

当 $M=M_{\max}$ 时：

$$
\kappa L=2\pi,
$$

条带卷成完整圆，tip 回到左端附近。

### 6.2 外力矩

总端力矩均匀分配到各 rods：

$$
M_a=\frac{M}{N_r}e_y.
$$

载荷使用固定基坐标系中的自由力偶，不附加偏心力。

### 6.3 对比对象

同时比较：

1. 上述圆弧解析解；
2. 论文 Table 3a 的 `16 x 1 S4R` 数据；
3. 当前 Cosserat shell 的 8-section 数据；
4. 关键载荷下的 16-section 复核。

20 个载荷点为：

$$
\frac{M}{M_{\max}}
\in
\{0.05,0.10,\ldots,1.00\}.
$$

### 6.4 结果

以解析圆弧为参考：

| 模型 | 最大端点相对误差 | 平均端点相对误差 |
|---|---:|---:|
| Cosserat shell，8 sections | 0.00275% | 0.00143% |
| Sze S4R，16 x 1 | 0.0956% | 0.0621% |

完整卷曲时，8-section 中心线相对解析误差约为：

$$
4.33\times10^{-5}.
$$

端力矩问题在每个 PCS section 内本身就是常曲率，因此较少 sections 已能准确表达解析圆弧。这也是该问题中 8 sections 已经非常精确的原因。

### 6.5 输出

- `example/benchmark_outputs/cantilever_end_moment/cantilever_end_moment_sze_comparison.csv`
- `example/benchmark_outputs/cantilever_end_moment/cantilever_end_moment_sze_comparison.png`
- `example/benchmark_outputs/cantilever_end_moment/Figure_3b_end_moment.png`
- `example/benchmark_outputs/cantilever_end_moment/Figure_3b_end_moment.pdf`

Figure 3b 风格图以缩放后的 tip 位移为横轴，以 $M/M_{\max}$ 为纵轴，同时显示解析解、S4R 和 Cosserat 结果。

![端力矩 Figure 3b 对比](../example/benchmark_outputs/cantilever_end_moment/Figure_3b_end_moment.png)

## 7. 代码与运行方式

端剪力可视化 scene：

```text
example/Example_benchmark_cantilever_end_shear.py
```

端力矩可视化 scene：

```text
example/Example_benchmark_cantilever_end_moment.py
```

批量测试脚本：

```text
example/run_benchmark_cantilever_end_shear.py
example/run_benchmark_cantilever_end_moment.py
```

论文 Figure 2b/3b 风格绘图脚本：

```text
example/plot_benchmark_figures_2b_3b.py
```

运行可视化：

```bash
cd /home/weizliu/sofa2
./build/bin/runSofa \
  external/Cosserat/tutorials/Cosserat_shell/example/Example_benchmark_cantilever_end_shear.py
```

```bash
./build/bin/runSofa \
  external/Cosserat/tutorials/Cosserat_shell/example/Example_benchmark_cantilever_end_moment.py
```

重新计算端剪力数据：

```bash
MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/tutorials/Cosserat_shell/example/run_benchmark_cantilever_end_shear.py
```

重新计算端力矩数据：

```bash
MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/tutorials/Cosserat_shell/example/run_benchmark_cantilever_end_moment.py
```

仅重新绘制 Figure 2b 和 Figure 3b：

```bash
MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/tutorials/Cosserat_shell/example/plot_benchmark_figures_2b_3b.py
```

## 8. 当前结论

根据已完成的数据，可以得出：

1. 当前模型能够准确表达开放悬臂条带的纯弯曲大转动。
2. PCS/SE(3) 重建在从小转动到完整一圈的范围内保持客观和稳定。
3. 当前弯曲刚度与论文参数一致。
4. SOFA frame 外力经过 mapping 的 $J^T$ 回传后，端剪力响应与 S4R 数据吻合。
5. 8-section 与 16-section 的关键结果一致，当前轴向离散已足以描述这两个问题。

在这两个 benchmark 的范围内，可以认为当前模型结果基本正确。

## 9. 尚未被这两个算例证明的内容

这两个悬臂算例不能单独证明整个 shell 模型对所有问题都正确。它们尚未充分验证：

- 非零泊松比下的轴向与横向膜应变耦合；
- 双曲率壳；
- 横向膜主导响应；
- 圆柱截面椭圆化；
- 膜锁死和剪切锁死；
- 自由刚体运动下的质量、重力和 convective 惯性；
- 接触、自碰撞和屈曲后路径；
- 极限点和 snap-through；
- 需要 arc-length/Riks 方法的后屈曲问题。

因此严谨表述应为：

> 当前 rod-based Cosserat shell 对左端固支开放悬臂条带的几何非线性端力矩和端剪力响应，与经典解析解及 Sze-Liu-Lo S4R 参考数据具有良好一致性。

不应仅凭这两个算例宣称所有平板、圆柱壳、碰撞和动力学问题均已验证。

## 10. 纯静力多步测试

下面三个场景完全使用 `StaticSolver + NewtonRaphsonSolver`。它们不创建
`CosseratMass`、`UniformMass` 或 Euler 时间积分器，因此没有惯性、速度、
加速度和动力学回弹。每个 SOFA animation step 只代表一个载荷步：

- [Example_benchmark_cantilever_end_moment_static.py](../example/Example_benchmark_cantilever_end_moment_static.py)
  ：经典悬臂端力矩；
- [Example_benchmark_static_cantilever_shear.py](../example/Example_benchmark_static_cantilever_shear.py)
  ：Sze-Liu-Lo 悬臂端剪力的小变形 Timoshenko 对照；
- [Example_benchmark_static_twist.py](../example/Example_benchmark_static_twist.py)
  ：开口矩形薄条 Saint-Venant 纯扭转对照；
- [Example_benchmark_static_cylinder_compression.py](../example/Example_benchmark_static_cylinder_compression.py)
  ：闭合圆柱轴向压缩和静力失稳扫描。

例如运行端剪力：

```bash
cd /home/weizliu/sofa2
COS_SHEAR_STATIC_LOAD_STEPS=20 \
build/bin/runSofa -g batch -n 20 \
external/Cosserat/tutorials/Cosserat_shell/example/Example_benchmark_static_cantilever_shear.py
```

圆柱压缩默认使用总压缩力 `2`，用于稳定的预屈曲测试：

```bash
COS_CYL_STATIC_LOAD_STEPS=20 \
build/bin/runSofa -g batch -n 20 \
external/Cosserat/tutorials/Cosserat_shell/example/Example_benchmark_static_cylinder_compression.py
```

原始动态场景中的大载荷可以显式复现：

```bash
COS_CYL_STATIC_FORCE=100 COS_CYL_STATIC_LOAD_STEPS=20 \
build/bin/runSofa -g batch -n 20 \
external/Cosserat/tutorials/Cosserat_shell/example/Example_benchmark_static_cylinder_compression.py
```

### 10.1 实测结果

当前构建上的结果如下：

| 算例 | 载荷 | 结果 |
|---|---:|---|
| 悬臂端剪力 | `0.01` | 每一步 `ConvergedAbsoluteResidual`，中心线相对误差 `7.92e-6` |
| 开口条带纯扭转 | `0.05 rad` 参考转角 | 数值转角 `0.04520 rad`，相对误差约 `9.59%` |
| 闭合圆柱压缩 | 总力 `2` | 每一步收敛，tip 轴向位置 `0.993796` |
| 闭合圆柱压缩 | 总力 `5` | 后半段 Newton 未收敛并进入大变形分支 |
| 闭合圆柱压缩 | 总力 `10` | 数值发散 |

圆柱的 `5` 和 `10` 载荷结果不能称为“回弹”。纯静力模型没有时间变量，
所以不存在惯性回弹；这里反映的是静力平衡路径失去收敛，可能对应屈曲/后屈曲
分支，也可能暴露出圆柱闭合 seam、本构或切线的问题。需要 arc-length 或
后屈曲专用路径跟踪后，才能判断其物理临界载荷。

扭转结果与薄矩形 Saint-Venant 公式存在约 `9.6%` 差异，说明当前 shell 的
有效扭转刚度与经典薄壁截面近似并不完全相同。这个算例暂时应作为诊断测试，
不能用来证明 drilling/扭转刚度已经完全正确。
