# 鱼尾 Cosserat shell 重力构型辨识

## 1. 目的

本目录使用实物鱼尾在重力作用下的稳定构型，比较并辨识 Cosserat shell 的等效杨氏模量 $E$ 与密度参数 $\rho$。辨识场景不包含 cable、CableConstraint、碰撞或外部拉力，只保留：

- 前 3 mm 位于夹具内，因此可变形域从夹具出口开始；
- 壳体的 Cosserat Gauss 点质量与一致重力；
- 两个外侧 rod 上总计 4 g 的实体导向延伸件质量；
- 固定 base、Euler implicit 动力学和 Rayleigh 阻尼；
- 9 rods、每根 8 个 PCS sections 的实物参考几何。

Rayleigh 阻尼只用于更快到达平衡，不改变最终静态平衡构型。

## 2. Marker 与 SOFA frame 对应

QTM/SOFA 显示编号从 0 开始。局部实验坐标系定义为：

$$
\mathbf{o}=\bar{\mathbf p}_2,
\qquad
\mathbf e_X=
\frac{\bar{\mathbf p}_0-\bar{\mathbf p}_2}
{\|\bar{\mathbf p}_0-\bar{\mathbf p}_2\|}.
$$

令从 marker 3 指向 marker 0 的方向为 $\mathbf v_Y$，去除其在 $\mathbf e_X$ 上的分量后得到

$$
\mathbf e_Y=
\frac{\mathbf v_Y-(\mathbf v_Y\cdot\mathbf e_X)\mathbf e_X}
{\|\mathbf v_Y-(\mathbf v_Y\cdot\mathbf e_X)\mathbf e_X\|},
\qquad
\mathbf e_Z=\mathbf e_X\times\mathbf e_Y.
$$

因此 QTM 点转换为局部坐标的公式是

$$
\mathbf p^{\mathrm{local}}=
\begin{bmatrix}
\mathbf e_X^T\\
\mathbf e_Y^T\\
\mathbf e_Z^T
\end{bmatrix}
(\mathbf p^{\mathrm{QTM}}-\mathbf o).
$$

实物点与模型点的对应关系为：

| 实物 marker | 含义 | SOFA 对应 |
|---|---|---|
| 0 | 上侧 outer rod 的 base，向 rod 前方偏 1 mm | rod 8, frame 0 |
| 3 | 下侧 outer rod 的 base，向 rod 前方偏 1 mm | rod 0, frame 0 |
| 4 | 上侧第五个 disque，沿 rod 后退 2 mm | rod 8, frame 4 |
| 7 | 下侧第五个 disque，沿 rod 后退 2 mm | rod 0, frame 4 |
| 1 | 上侧 outer rod 末端 | rod 8, frame 8 |
| 6 | 下侧 outer rod 末端 | rod 0, frame 8 |
| 5 | 中间 rod 末端 | rod 4, frame 8 |

这里第五个 disque 对应 `frame[4]`，因为 base 上的 disque 是第一个，而 Python/SOFA 索引从 0 开始。

## 3. 为什么比较 base-relative 位移

每个目标点使用

$$
\Delta\mathbf r_i=\mathbf r_i-\mathbf r_{\mathrm{base}(i)}
$$

而不是直接比较 QTM 世界坐标。这样可以消除 mocap 与 SOFA 之间的全局平移，并避免把 base marker 在打印件边缘的轻微内缩误差错误地归入材料参数。

优化残差为

$$
\mathbf e_i(E,\rho)=
\Delta\mathbf r_i^{\mathrm{SOFA}}(E,\rho)
-\Delta\mathbf r_i^{\mathrm{measured}},
$$

目标函数为五个点、三个坐标分量的均方根误差：

$$
\operatorname{RMSE}(E,\rho)=
\sqrt{\frac{1}{15}\sum_{i=1}^{5}\|\mathbf e_i(E,\rho)\|^2}.
$$

## 4. $E$ 与 $\rho$ 的可辨识性

忽略固定附加质量时，静态平衡可写为

$$
E\,\widetilde{\mathbf f}_{\mathrm{int}}(\mathbf q)
=\rho\,\widetilde{\mathbf f}_{g}(\mathbf q).
$$

因此单个重力静态构型主要决定比值

$$
\frac{\rho}{E},
$$

而不能唯一分离 $E$ 和 $\rho$。当前模型中的 4 g 固定导向延伸件质量使方程变为

$$
E\,\widetilde{\mathbf f}_{\mathrm{int}}(\mathbf q)
=\rho\,\widetilde{\mathbf f}_{g,\mathrm{shell}}(\mathbf q)
+\mathbf f_{g,\mathrm{guide}},
$$

因而提供了弱的参数分离，但 $\rho$ 仍然对先验敏感。工程上更可靠的做法是独立测量总质量并固定 $\rho$，再利用重力构型辨识 $E$。动态轨迹或多种附加质量实验可以进一步独立辨识质量参数。

## 5. 当前结果

使用 $\rho$ 的 1090 kg/m³ 先验并联合拟合得到：

$$
E=16.678\ \mathrm{MPa},
\qquad
\rho=1111.83\ \mathrm{kg/m^3},
\qquad
\frac{\rho}{E}=6.6664\times10^{-5}.
$$

1600 步独立复核结果：

| 指标 | 数值 |
|---|---:|
| 三维坐标总体 RMSE | 1.641 mm |
| 上侧 tip 点误差 | 0.765 mm |
| 下侧 tip 点误差 | 3.076 mm |
| 中间 tip 点误差 | 3.042 mm |
| 上侧第五 disque 点误差 | 4.060 mm |
| 下侧第五 disque 点误差 | 2.152 mm |
| 最后 2 s 窗口最大点位变化 | $2.51\times10^{-5}$ mm |
| 拟合参数对应的总活动质量 | 45.46 g |

固定 $\rho=1090$ kg/m³ 时得到 $E=16.385$ MPa，RMSE 为 1.642 mm，几乎相同。这进一步说明本实验最可靠地辨识的是 $\rho/E$。

比较图位于 `outputs/gravity_fit_comparison.png`，详细坐标位于 `outputs/best_fit_summary.json`。

## 6. 使用方法

重新从 QTM CSV 生成目标点：

```bash
cd /home/weizliu/sofa2
python3 external/Cosserat/cosserat_shell/identification/fish_tail_gravity/prepare_measured_targets.py
```

打开已辨识参数的可视化场景：

```bash
cd /home/weizliu/sofa2
./build/bin/runSofa \
  external/Cosserat/cosserat_shell/identification/fish_tail_gravity/Example_fish_tail_gravity_identification.py
```

彩色小点是映射到 SOFA frames 的模拟点，洋红色大点是实测目标位置。

固定密度、只辨识 $E$：

```bash
python3 external/Cosserat/cosserat_shell/identification/fish_tail_gravity/fit_parameters.py \
  --steps 800 --max-evals 6 --density-prior 1090
```

联合辨识 $E$ 和 $\rho$：

```bash
python3 external/Cosserat/cosserat_shell/identification/fish_tail_gravity/fit_parameters.py \
  --steps 800 --max-evals 6 --fit-density \
  --density-prior 1090 --density-prior-sigma 100 \
  --output external/Cosserat/cosserat_shell/identification/fish_tail_gravity/outputs/fit_result_joint.json
```

`active_config.json` 当前保存联合拟合参数，可直接修改重力、阻尼、$E$、$\rho$ 和附加质量。
