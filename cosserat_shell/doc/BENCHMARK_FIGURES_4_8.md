# Sze--Liu--Lo Figure 4 and Figure 8

These two scenes reproduce the geometry and reference data printed in the
local benchmark PDF:

`benchmark/benchmark_outputs/cantilever_end_moment/bench.pdf`

## Figure 4: slit annular plate

The reference structure is an annular plate with an open slit seam. It is not
a quarter annulus. The implementation makes one complete turn while keeping
the two coincident seam edges as distinct material boundaries:

$$
\theta \in [-\pi,\,\pi],
\qquad
R_i=6,
\qquad
R_o=10,
$$

so the swept angle is \(360^\circ\). The seam is open in the topology even
though its two spatial edges coincide.
Twenty-one circumferential Cosserat rods create twenty radial strips, and
each rod has 20 sections along the circumferential direction. The rod bases lie on
one slit edge and are clamped. The last frame of each rod lies on the other
slit edge and receives the native SOFA `ConstantForceField` load. The
trapezoidal radial weights satisfy

$$
\sum_i w_i = R_o-R_i,
$$

so the total applied force is (P(R_o-R_i)), consistent with a line-load
density (P).

The frame directors are ordered as

$$
\mathbf d_1=\mathbf t_\theta,
\qquad
\mathbf d_2=\mathbf e_r,
\qquad
\mathbf d_3=\mathbf d_1\times\mathbf d_2,
$$

which matches the radial strip direction used by the shell transverse
kinematics. The visual surface is the same `ShellFrameMapping` state used by
the benchmark output, with a quadrilateral topology of 20 radial strips and
40 sampled circumferential intervals.

The Figure 4 curve is generated only from load levels whose SOFA Newton
status is `ConvergedAbsoluteResidual` or `ConvergedEquilibrium`. Each accepted
continuation state is written immediately; the result JSON exposes `complete`
so an interrupted high-load continuation cannot be mistaken for a full
load--deflection curve. The plotting script intentionally does not read the
early fixed-step dynamic output, because those states are not static equilibria.

## Figure 8: pinched semi-cylinder

The scene currently validates only the isotropic branch. It uses 16
circumferential strips and 16 longitudinal sections. The laminate curves in
the paper are not claimed because an orthotropic laminate constitutive law is
not enabled in this scene.

## Run and plot

```sh
build/bin/runSofa -a -g batch -n 5000 \
  external/Cosserat/cosserat_shell/benchmark/Example_benchmark_slit_annular_plate_static.py

build/bin/runSofa -a -g batch -n 500 \
  external/Cosserat/cosserat_shell/benchmark/Example_benchmark_pinched_semi_cylinder.py

python3 external/Cosserat/cosserat_shell/benchmark/plot_benchmark_figures_4_8.py
```

The plotting script writes the load--deflection curve, a separate relative
error panel over the common reference range, the final mapped surface figure,
CSV reference tables, and
`benchmark_outputs/benchmark_comparison_summary.json`.

The summary reports interpolated relative errors against the tabulated S4R
reference. It must be read together with the boundary-condition and
constitutive limitations above; a visual similarity alone is not a benchmark
pass.

## Verified Figure 4 result

The strict continuation in
`slit_annular_plate_static_linesearch_20x20_results.json` contains all 52
accepted load levels,

$$
0.0125 \le P/P_{\max} \le 1.0,
$$

and has `complete: true`.  Each reported point reached either
`ConvergedAbsoluteResidual` or `ConvergedEquilibrium`; no missing reference
points are interpolated into the Cosserat-shell curve.  The continuation uses
the native `StaticSolver` and Newton line search, with the absolute residual
threshold set to \(10^{-2}\).

Linear interpolation of the tabulated S4R curve at the accepted Cosserat load
levels gives

$$
\begin{array}{c|ccc}
& \text{mean relative error} & \text{maximum relative error}
& \text{error at }P/P_{\max}=1\\
\hline
W_A & 6.73\% & 12.59\% & 12.59\%\\
W_B & 5.42\% & 10.18\% & 10.18\%
\end{array}.
$$

Thus the complete load--deflection trend and the final deformed surface are
now reproducible, but this 20x20 PCS discretization is **not** yet a
mesh-converged replacement for the paper's 10x80 S4R reference at high load.
The force residual is evaluated from the nonlinear shell energy; the current
Newton matrix retains the material term \(B^T H B\) and omits the geometric
Hessian.  This does not alter the equilibrium residual, but it makes the
continuation significantly slower and warrants a refined-mesh study before
claiming a full quantitative benchmark pass.

## Effective shear calibration study

`Example_benchmark_slit_annular_plate_shear_calibrated.py` is intentionally a
separate study.  It keeps \(E\), \(\nu\), \(h\), geometry, load, and boundary
conditions unchanged, but uses

$$
\alpha_s = 0.1,
\qquad
\alpha_t = 0.7.
$$

At \(P/P_{\max}=0.3\), the independent continuation gives

$$
(W_A,W_B)=(8.096,10.965),
$$

against the S4R table values \((8.340,11.213)\), or errors of \(2.93\%\) and
\(2.21\%\).  The completed 40-point continuation through \(P/P_{\max}=1\)
has mean errors of \(4.35\%\) and \(3.42\%\), and final-load errors of
\(8.75\%\) and \(6.95\%\), respectively.  The three-way comparison is
written as `Figure_4b_slit_annular_plate_shear_calibrated.pdf/png`.

This is an **effective model calibration**, not a claim that
\(\alpha_s=0.1\) is the universal physical shear-correction factor for every
shell or every mesh.  The original \(\alpha_s=5/6\) scenario remains intact
for an uncalibrated reference.

### 10x80 mesh check

`Example_benchmark_slit_annular_plate_shear_calibrated_10x80.py` uses eleven
rods to form ten radial strips and 80 PCS sections around the circumference.
Its accepted continuation prefix through \(P/P_{\max}=0.3\) gives

$$
(W_A,W_B)=(8.31047,11.18227),
$$

with corresponding reference values \((8.340,11.213)\).  The relative errors
are therefore \(0.35\%\) and \(0.27\%\).  The associated figure,
`Figure_4b_slit_annular_plate_mesh_refinement_low_load.pdf/png`, deliberately
shows only \(P/P_{\max}\le0.3\): the high-load 10x80 continuation has not yet
been computed and is not represented as completed data.

The existing Figure 8 output remains a diagnostic scene only: its current
isotropic result is not within the S4R reference scale and must not be cited
as a validated benchmark result.
