



# Cosserat Shell Benchmark Validation

This document records benchmark configurations, reference data, and numerical
comparison procedures for the rod-based Cosserat shell.

For the exact SOFA batch commands and failure diagnostics, see
[SOFA Testing and Reproducibility](SOFA_TESTING.md). For scene construction and
component links, see [Python Scene API and SOFA Assembly](PYTHON_SCENE_API.md).

The benchmark suite targets large rotations, shell bending, membrane coupling,
load continuation, and mesh convergence. Results are stored in
`../benchmark/benchmark_outputs/`.

> K. Y. Sze, X. H. Liu, S. H. Lo, *Popular benchmark problems for geometric nonlinear analysis of shells*, Finite Elements in Analysis and Design 40 (2004), 1551-1569.

## Reproducible SOFA Scenes

The benchmark cases are implemented as SOFA Python scenes. They use the
compiled `libCosserat.so` plugin and can be loaded directly in batch mode:

```bash
cd /home/weizliu/sofa2
build/bin/runSofa -g batch -n 1 \
  external/Cosserat/cosserat_shell/benchmark/Example_benchmark_cantilever_end_moment.py

build/bin/runSofa -g batch -n 1 \
  external/Cosserat/cosserat_shell/benchmark/Example_benchmark_cantilever_end_shear.py

build/bin/runSofa -g batch -n 1 \
  external/Cosserat/cosserat_shell/benchmark/Example_benchmark_pinched_semi_cylinder.py

build/bin/runSofa -g batch -n 1 \
  external/Cosserat/cosserat_shell/benchmark/Example_benchmark_slit_annular_plate.py
```

The associated batch runners and plotting scripts are in the same directory:

```bash
python3 external/Cosserat/cosserat_shell/benchmark/run_benchmark_cantilever_end_moment.py
python3 external/Cosserat/cosserat_shell/benchmark/run_benchmark_cantilever_end_shear.py
python3 external/Cosserat/cosserat_shell/benchmark/plot_benchmark_figures_2b_3b.py
python3 external/Cosserat/cosserat_shell/benchmark/plot_benchmark_figures_4_8.py
```

## Saved Figures

### End Moment

![End-moment benchmark](../benchmark/benchmark_outputs/cantilever_end_moment/cantilever_end_moment_sze_comparison.png)

### End Shear

![End-shear benchmark](../benchmark/benchmark_outputs/cantilever_end_shear/cantilever_end_shear_sze_comparison.png)

### Pinched Semi-Cylinder

![Pinched semi-cylinder benchmark](../benchmark/benchmark_outputs/pinched_semi_cylinder/Figure_8b_pinched_semi_cylinder.png)

### Slit Annular Plate

![Slit annular plate benchmark](../benchmark/benchmark_outputs/slit_annular_plate/Figure_4b_slit_annular_plate_collision2_comparison.png)


```text
benchmark/benchmark_outputs/cantilever_end_moment/bench.pdf
```








$$
E=1.2\times10^6,
\qquad
\nu=0,
$$


$$
b=1,
\qquad
h=0.1.
$$


$$
I=\frac{bh^3}{12}=\frac{1\times0.1^3}{12}.
$$


$$
EI=100.
$$



$$
g_k(s)=g_k(0)\exp\left(s\widehat{\xi_k}\right),
\qquad 0\le s\le L_k.
$$





$$
\delta r(0)=0,
\qquad
\delta\theta(0)=0.
$$




$$
R(q,\lambda)
=
f_{\mathrm{int}}(q)-\lambda f_{\mathrm{ext}}(q)=0.
$$


$$
s=\min\left(1,\frac{n}{N_{\mathrm{ramp}}}\right),
$$

$$
\lambda(s)=s^2(3-2s).
$$



$$
\frac{\max_j\|x_{\mathrm{tip}}^{n-j}-x_{\mathrm{tip}}^n\|}{L}
<2\times10^{-7}.
$$




$$
L=10,
\qquad
P_{\max}=4.
$$


$$
\frac{P}{P_{\max}}
\in
\{0.05,0.10,\ldots,1.00\}.
$$




$$
F_a=\frac{P}{N_r}e_z,
\qquad a=1,\ldots,N_r.
$$


$$
f_q=J_{\mathrm{frame}\leftarrow q}^{T}f_{\mathrm{frame}}.
$$


$$
f_{\mathrm{frame}}
\xrightarrow{\ J^T\ }
f_{\mathrm{rod\ strain}}
\xrightarrow{\ \mathrm{StrainAssembly}^T\ }
f_{\mathrm{shell}}.
$$





$$
-U_{\mathrm{tip}}=L-x_{\mathrm{tip}},
$$

$$
W_{\mathrm{tip}}=-z_{\mathrm{tip}}.
$$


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



|---|---:|


|---|---:|---:|
| Sze S4R | 3.286 | 6.698 |
| Cosserat shell，8 sections | 3.27857 | 6.68238 |



- `benchmark/benchmark_outputs/cantilever_end_shear/cantilever_end_shear_sze_comparison.csv`
- `benchmark/benchmark_outputs/cantilever_end_shear/cantilever_end_shear_sze_comparison.png`
- `benchmark/benchmark_outputs/cantilever_end_shear/Figure_2b_end_shear.png`
- `benchmark/benchmark_outputs/cantilever_end_shear/Figure_2b_end_shear.pdf`






$$
L=12,
$$

$$
M_0=\frac{EI}{L}=\frac{25}{3},
$$

$$
M_{\max}=2\pi M_0=\frac{50\pi}{3}.
$$


$$
\kappa=\frac{M}{EI}.
$$


$$
x(s)=\frac{\sin(\kappa s)}{\kappa},
$$

$$
z(s)=\frac{\cos(\kappa s)-1}{\kappa}.
$$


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


$$
\kappa L=2\pi,
$$




$$
M_a=\frac{M}{N_r}e_y.
$$






$$
\frac{M}{M_{\max}}
\in
\{0.05,0.10,\ldots,1.00\}.
$$



|---|---:|---:|
| Cosserat shell，8 sections | 0.00275% | 0.00143% |
| Sze S4R，16 x 1 | 0.0956% | 0.0621% |


$$
4.33\times10^{-5}.
$$



- `benchmark/benchmark_outputs/cantilever_end_moment/cantilever_end_moment_sze_comparison.csv`
- `benchmark/benchmark_outputs/cantilever_end_moment/cantilever_end_moment_sze_comparison.png`
- `benchmark/benchmark_outputs/cantilever_end_moment/Figure_3b_end_moment.png`
- `benchmark/benchmark_outputs/cantilever_end_moment/Figure_3b_end_moment.pdf`





```text
benchmark/Example_benchmark_cantilever_end_shear.py
```


```text
benchmark/Example_benchmark_cantilever_end_moment.py
```


```text
benchmark/run_benchmark_cantilever_end_shear.py
benchmark/run_benchmark_cantilever_end_moment.py
```


```text
benchmark/plot_benchmark_figures_2b_3b.py
```


```bash
cd /home/weizliu/sofa2
./build/bin/runSofa \
  external/Cosserat/cosserat_shell/benchmark/Example_benchmark_cantilever_end_shear.py
```

```bash
./build/bin/runSofa \
  external/Cosserat/cosserat_shell/benchmark/Example_benchmark_cantilever_end_moment.py
```


```bash
MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/cosserat_shell/benchmark/run_benchmark_cantilever_end_shear.py
```


```bash
MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/cosserat_shell/benchmark/run_benchmark_cantilever_end_moment.py
```


```bash
MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/cosserat_shell/benchmark/plot_benchmark_figures_2b_3b.py
```













- [Example_benchmark_cantilever_end_moment_static.py](../benchmark/Example_benchmark_cantilever_end_moment_static.py)
- [Example_benchmark_static_cantilever_shear.py](../benchmark/Example_benchmark_static_cantilever_shear.py)
- [Example_benchmark_static_twist.py](../benchmark/Example_benchmark_static_twist.py)
- [Example_benchmark_static_cylinder_compression.py](../benchmark/Example_benchmark_static_cylinder_compression.py)


```bash
cd /home/weizliu/sofa2
COS_SHEAR_STATIC_LOAD_STEPS=20 \
build/bin/runSofa -g batch -n 20 \
external/Cosserat/cosserat_shell/benchmark/Example_benchmark_static_cantilever_shear.py
```


```bash
COS_CYL_STATIC_LOAD_STEPS=20 \
build/bin/runSofa -g batch -n 20 \
external/Cosserat/cosserat_shell/benchmark/Example_benchmark_static_cylinder_compression.py
```


```bash
COS_CYL_STATIC_FORCE=100 COS_CYL_STATIC_LOAD_STEPS=20 \
build/bin/runSofa -g batch -n 20 \
external/Cosserat/cosserat_shell/benchmark/Example_benchmark_static_cylinder_compression.py
```



|---|---:|---|
