# High-Order Route-C Shell Notes

This note records the tested path for improving large-twist behavior beyond the current
piecewise-constant strain shell.

## Current Limitation

The current mechanical state is

$$
q \in \mathbb{R}^{6 N_r N_s},
$$

with one Vec6 strain per rod and section. Inside a section,

$$
g_i(s)=g_i(0)\exp(\xi_i s),
$$

so each section has constant Cosserat strain. Across a shell strip, the current shell pose is reconstructed from the two neighboring rod poses:

$$
R(s,\lambda)=R_0(s)\exp\left(\lambda\log(R_0(s)^T R_1(s))\right),
$$

$$
r(s,\lambda)=(1-\lambda)r_0(s)+\lambda r_1(s).
$$

This is fast, but large twist can need localized axial strain variation and transverse ovalization/wrinkling. Those modes are under-resolved by a small number of constant PCS sections and rods.

## Tested Axial High-Order Projection

The practical route is to keep the trusted constant-PCS evaluator on a virtual refined grid and introduce high-order coordinates through a projection:

$$
q_v = P q_h,
$$

where:

$$
q_h = \text{high-order axial coefficients},
$$

$$
q_v = \text{virtual constant-PCS section strains}.
$$

Then the internal force and tangent are:

$$
f_h = P^T f_v(q_v),
$$

$$
K_h = P^T K_v(q_v) P.
$$

This preserves the existing shell energy formula while changing the axial strain space.

For linear strain per section:

$$
\xi(s)=a_0 + a_1 t,
$$

and for quadratic strain:

$$
\xi(s)=a_0 + a_1 t + a_2 \frac{3t^2-1}{2},
$$

with:

$$
t \in [-1,1].
$$

## Prototype Results

Script:

```bash
PYTHONPATH=external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/src \
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_route_c_high_order_projection.py
```

Force-only Python prototype results for 6 rods, 8 control sections, rerun on this build:

| model | high DOFs | virtual DOFs | fit rel | fit max | force assembly |
| --- | ---: | ---: | ---: | ---: | ---: |
| constant PCS 8 | 288 | 288 | 0.195985 | 1.26861 | 0.100s |
| free constant PCS 16 | 576 | 576 | 0.0992004 | 0.709175 | 0.237s |
| linear coeff 8 to 24 | 576 | 864 | 0.0774549 | 0.521006 | 0.358s |
| quadratic coeff 8 to 24 | 864 | 864 | 0.066497 | 0.45607 | 0.341s |

Interpretation:

$$
\text{linear high-order axial strain improves the target twist fit beyond free 16 constant PCS at the same high DOF count}.
$$

The Python force-only time is not acceptable for interactive simulation, but the projection cost itself is tiny. The expensive part is evaluating the virtual model in Python. A C++ implementation can avoid dense projection and use block-local accumulation.

## Transverse Mid-DOF Direction

The current real transverse DOF path is to increase rods:

$$
N_r=6 \rightarrow N_r=12.
$$

That adds true independent mid-strip rod states. It is physically meaningful but expensive. The interpolation-capacity probe showed:

| rods | transverse relative error |
| ---: | ---: |
| 6 | 0.372457 |
| 12 | 0.157296 |
| 24 | 0.0351235 |

So transverse mid DOFs are useful, but the C++ model needs a performance path for larger rod counts.

## Refinement Test Results

The refinement probe is:

```bash
SOFA_ROOT=/home/weizliu/sofa2/build \
SOFAPYTHON3_ROOT=/home/weizliu/sofa2/build \
PYTHONPATH=/home/weizliu/sofa2/build/lib/python3/site-packages \
LD_LIBRARY_PATH=/home/weizliu/sofa2/build/lib \
ROUTE_C_REFINEMENT_MOMENT_X=1.0 \
ROUTE_C_REFINEMENT_STEPS=10 \
ROUTE_C_REFINEMENT_CONFIGS=6x8,6x16,6x24,12x8,12x16,12x24 \
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_route_c_refinement.py
```

Results for the current nonlinear zeta model, implicit solver, no relaxation, no gravity:

| rods x sections | stable | qmax | tip y | tip z | mean step |
| --- | --- | ---: | ---: | ---: | ---: |
| 6 x 8 | yes | 1.00255 | 0.0494115 | 0.0101257 | 0.048s |
| 6 x 16 | yes | 1.00416 | 0.0490421 | 0.0119272 | 0.210s |
| 6 x 24 | yes | 1.46884 | 0.0488804 | 0.0126470 | 0.585s |
| 12 x 8 | yes | 1.00260 | 0.0494644 | 0.00945839 | 0.199s |
| 12 x 16 | yes | 1.04474 | 0.0491662 | 0.0110028 | 0.760s |
| 12 x 24 | yes | 1.52674 | 0.0490532 | 0.0116093 | 1.629s |

This confirms that simply increasing real constant-PCS resolution can improve representation and stay stable for this load, but it is too expensive to be the main solution. Going from 6 x 8 to 6 x 16 costs about 4.4x per step, and 12 x 24 is more than 30x slower.

Interpolation-only capacity also improves as expected:

| sections | constant rel | linear rel | quadratic rel |
| ---: | ---: | ---: | ---: |
| 4 | 0.302679 | 0.139123 | 0.0799297 |
| 8 | 0.184760 | 0.0585439 | 0.0207239 |
| 16 | 0.0969924 | 0.0184391 | 0.00262294 |
| 32 | 0.0499232 | 0.00468755 | 0.000363537 |

For transverse interpolation:

| rods | transverse rel |
| ---: | ---: |
| 6 | 0.372457 |
| 12 | 0.157296 |
| 24 | 0.0351235 |
| 48 | 0.0105706 |

Conclusion:

$$
\text{extra axial order and extra transverse rods both improve approximation capacity.}
$$

But only transverse refinement is currently stable in the full SOFA nonlinear scene at moderate-to-large moment without extra high-order stabilization.

## Important Zeta/Mass Consistency Issue

For true high-order axial strain, zeta should not remain the old constant-section zeta evaluated on the parent section.

Current constant PCS assumption:

$$
\xi(s)=q_s,\qquad s\in[s_i,s_{i+1}].
$$

The current C++ zeta path uses this in functions such as `zetaTaylor1LocalAtGauss` and `zetaTaylor1LocalAtX`:

$$
A=\operatorname{ad}_{\xi_i},
$$

$$
M(s)=I-sA,
$$

$$
N(s)=sI-\frac12s^2A,
$$

and then:

$$
\zeta(s)=\zeta_i M(s)^T + B_i N(s)^T.
$$

For high-order strain:

$$
\xi(s)=a_0+a_1t+a_2P_2(t),
$$

where:

$$
P_2(t)=\frac{3t^2-1}{2}.
$$

Then zeta must be evaluated with the same high-order field at each Gauss point:

$$
A(s)=\operatorname{ad}_{\xi(s)}.
$$

The local Jacobian contribution is no longer one constant-section matrix `N`. It must become modal contributions:

$$
\zeta(s_g)=\zeta_i M(s_g)^T+\sum_k B_{i,k}N_k(s_g)^T,
$$

where:

$$
B_{i,k}=\frac{\partial \xi}{\partial a_k},
$$

and:

$$
N_k(s_g)
\approx
\int_0^{s_g} b_k(u)
\left[
I-\int_u^{s_g}\operatorname{ad}_{\xi(v)}\,dv
\right]du.
$$

Here:

$$
b_0(u)=1,\qquad b_1(u)=t(u),\qquad b_2(u)=P_2(t(u)).
$$

The same change is required in `CosseratMass`, because the exact zeta mass, gravity tangent, and convective term all use zeta:

$$
M_q(q)=\int \zeta(q)^T M_6 \zeta(q)\,dA\,ds,
$$

$$
\eta=\zeta(q)^T\dot q.
$$

Therefore the current implementation:

```text
high-order coefficients -> HighOrderAxialStrainMapping -> virtual constant PCS sections
```

is only a piecewise-constant approximation of a high-order strain field. It is useful for probing approximation capacity, but it does not yet give a mathematically native high-order zeta/M formulation.

This likely explains why the current virtual high-order scene improves interpolation capacity but becomes unstable under larger moment loads: the high-order coordinates are projected to child constant sections, while the zeta/mass and tangent logic still see a refined PCS grid rather than true high-order modal coordinates.

### Regularization Probe

A diagnostic force field was added:

```text
HighOrderStrainGradientForceField
```

Source:

```text
external/Cosserat/src/Cosserat/forcefield/standard/HighOrderStrainGradientForceField.h
external/Cosserat/src/Cosserat/forcefield/standard/HighOrderStrainGradientForceField.cpp
```

It can penalize high-order modal strain and section endpoint jumps:

$$
E_g=
\frac12\sum_{r,s}
\left(
k_1\|a_1\|^2+k_2\|a_2\|^2
\right),
$$

$$
E_j=
\frac12 k_j\sum_{r,s}
\left\|
\xi_s(t=1)-\xi_{s+1}(t=-1)
\right\|^2.
$$

Scene switches:

```python
HIGH_ORDER_GRADIENT_STIFFNESS = 0.0
HIGH_ORDER_JUMP_STIFFNESS = 0.0
```

Benchmark environment switches:

```bash
ROUTE_C_BENCH_HIGH_ORDER_GRADIENT=...
ROUTE_C_BENCH_HIGH_ORDER_JUMP=...
```

Test result:

For `moment_x=1.0`, `AXIAL_STRAIN_ORDER=1`, `AXIAL_VIRTUAL_SUBSECTIONS=2`, no relaxation, the high-order scene still diverged across tested modal/jump stiffnesses. This means simple regularization is not enough. The native high-order zeta/mass path is required for the final large-twist model.

## Native High-Order Taylor Kernel

The first reusable C++ piece for native high-order zeta is:

```text
external/Cosserat/src/Cosserat/utils/HighOrderAxialTaylor.h
```

It provides closed-form moments:

$$
I_k(s)=\int_0^s b_k(u)\,du,
$$

and:

$$
C_{kl}(s)=\int_0^s b_k(u)\int_u^s b_l(v)\,dv\,du.
$$

These moments give the Taylor1 modal transport:

$$
M(s)=I-\operatorname{ad}_{\int_0^s \xi(v)\,dv},
$$

$$
N_k(s)=I_k(s)I-\operatorname{ad}_{\sum_l C_{kl}(s)a_l}.
$$

For order 0 this reduces exactly to the current constant-PCS formula:

$$
M(s)=I-s\operatorname{ad}_{a_0},
$$

$$
N_0(s)=sI-\frac12s^2\operatorname{ad}_{a_0}.
$$

Formula probe:

```bash
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_high_order_axial_taylor.py
```

Observed:

```text
max_err,7.22500126e-07
constant_order_reduction,ok
high_order_taylor_moments,ok
```

The implementation now uses this kernel in two native C++ paths:

```text
ShellHookeLawForceField.cpp
CosseratMass.cpp
```

`ShellHookeLawForceField` has a native residual path and a first native tangent assembly path for `axialStrainOrder > 0`.
`CosseratMass` now has native modal zeta/mass/gravity/convective paths for `axialStrainOrder > 0`.
The remaining major native gap is replacing the current Taylor1 modal shell tangent with an exact/high-accuracy SE(3) modal Jacobian.

## Native Shell Layout Smoke

`ShellHookeLawForceField` now exposes:

```python
axialStrainOrder = 0
```

with:

$$
\text{coeffCount}=\text{axialStrainOrder}+1.
$$

The native state layout is:

$$
((rN_s+s)\,\text{coeffCount}+k)\rightarrow \text{Vec6}.
$$

For `axialStrainOrder=0`, this is exactly the old PCS layout. For order 1/2, the force field can now accept the parent high-order state directly and allocate residual/tangent storage with the correct modal size.

Smoke probe:

```bash
SOFA_ROOT=/home/weizliu/sofa2/build \
SOFAPYTHON3_ROOT=/home/weizliu/sofa2/build \
PYTHONPATH=/home/weizliu/sofa2/build/lib/python3/site-packages \
LD_LIBRARY_PATH=/home/weizliu/sofa2/build/lib \
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_sofa_native_high_order_shell_layout.py
```

Observed:

```text
order,ok,entries,expected_entries,last_dofs,expected_scalars,energy,residual_norm
0,True,48,48,288,288,0,0
1,True,96,96,576,576,0,0
2,True,144,144,864,864,0,0
linear_perturb,True,96,96,576,576,0.00372202609,3.61513701
```

The `linear_perturb` row sets a nonzero `a_1` coefficient and confirms the native shell force residual sees high-order strain coefficients. This is still a force/residual smoke path; the full implicit tangent for high-order `a_1/a_2` remains a separate implementation item.

## Native Shell Tangent Smoke

The native high-order shell force now also assembles a tangent matrix for `axialStrainOrder > 0`.
The tangent uses exact modal SE(3) pose columns for the shell-strain Jacobian:

$$
J_k(s)=I_k(s)\,J_r\left(\int_0^s \xi(u)\,du\right),
$$

where \(I_k(s)\) is the integral of the axial basis function and \(J_r\) is the SE(3) right Jacobian. This matches the current native high-order pose update:

$$
g(s)=g_0\exp\left(\int_0^s\xi(u)\,du\right).
$$

Probe:

```bash
SOFA_ROOT=/home/weizliu/sofa2/build \
SOFAPYTHON3_ROOT=/home/weizliu/sofa2/build \
PYTHONPATH=/home/weizliu/sofa2/build/lib/python3/site-packages \
LD_LIBRARY_PATH=/home/weizliu/sofa2/build/lib \
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_sofa_native_high_order_shell_tangent.py
```

Observed:

```text
case,geometric,dofs,residual_norm,fd_norm,kd_norm,rel_error
all,False,72,0,5681.43887,5681.43887,1.72697884e-09
a0,False,72,0,7726.28004,7726.28004,5.57066444e-10
a1,False,72,0,762.198351,762.198351,4.78631493e-09
all,True,72,0,5681.43887,5681.43887,1.72697884e-09
a0,True,72,0,7726.28004,7726.28004,5.57066444e-10
a1,True,72,0,762.198351,762.198351,4.78631493e-09
```

This probe uses a nonzero high-order rest configuration, then checks the tangent against a centered finite difference around that rest state. The split rows verify that both the old constant coefficient block `a0` and the new high-order block `a1` are consistent with the assembled internal force.

## Native Mass Layout And Zeta Smoke

`CosseratMass` now also exposes:

```python
axialStrainOrder = 0
```

with the same state layout:

$$
((rN_s+s)\,\text{coeffCount}+k)\rightarrow \text{Vec6}.
$$

For `axialStrainOrder > 0`, `CosseratMass` evaluates the Gauss-point zeta columns with the modal blocks:

$$
\zeta(s)=
\begin{bmatrix}
N_0(s) & N_1(s) & N_2(s)
\end{bmatrix}.
$$

The block mass uses:

$$
M_q
=
\int_\Omega
\zeta(s,y)\,M_6\,\zeta(s,y)^T\,dA.
$$

The distributed gravity residual uses the same modal zeta:

$$
f_g
=
\int_\Omega
\zeta(s,y)\,w_g(s,y)\,dA.
$$

The convective inertia diagnostic uses:

$$
c
=
\int_\Omega
\zeta M_6 \dot{\zeta}^T\dot{q}\,dA
-
\int_\Omega
\zeta\,\operatorname{ad}_{\eta}^{T}M_6\eta\,dA,
$$

where:

$$
\eta=\zeta^T\dot{q}.
$$

Smoke probe:

```bash
SOFA_ROOT=/home/weizliu/sofa2/build \
SOFAPYTHON3_ROOT=/home/weizliu/sofa2/build \
PYTHONPATH=/home/weizliu/sofa2/build/lib/python3/site-packages \
LD_LIBRARY_PATH=/home/weizliu/sofa2/build/lib \
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_sofa_native_high_order_mass_layout.py
```

Observed:

```text
case,ok,last_dofs,expected_scalars,mass_norm,gravity_norm,gravity_tangent_norm,convective_norm
order_0,True,288,288,0.00687457133,0.209924441,0.0596128792,0
order_1,True,576,576,0.00688388595,0.210083403,0.0607525688,0
order_2,True,864,864,0.00688394056,0.210083416,0.0608004136,0
linear_perturb,True,576,576,0.00688404507,0.210086607,0.0607533972,5.0818945e-08
```

The `linear_perturb` row confirms that a nonzero `a_1` changes the native mass, gravity, gravity tangent, and convective diagnostic values. This verifies that the mass path is no longer using only constant-section `a_0` zeta columns.

## C++ Implementation Status

There are currently two C++ paths.

### Virtual-Subsection Probe Path

The first probe path is:

```text
HighOrderAxialStrainMapping
```

Source files:

```text
external/Cosserat/src/Cosserat/mapping/HighOrderAxialStrainMapping.h
external/Cosserat/src/Cosserat/mapping/HighOrderAxialStrainMapping.inl
external/Cosserat/src/Cosserat/mapping/HighOrderAxialStrainMapping.cpp
```

It maps high-order parent strain coefficients to virtual constant-PCS child sections:

$$
q_v = P q_h.
$$

Then existing SOFA mapping mechanics return forces and tangents to the parent state:

$$
f_h = P^T f_v,
$$

$$
K_h = P^T K_v P.
$$

This means existing `ShellHookeLawForceField`, `CosseratMass`, gravity, and convective inertia can be attached to the virtual child state without modifying their equations.

Smoke test:

```bash
SOFA_ROOT=/home/weizliu/sofa2/build \
SOFA_PLUGIN_PATH=/home/weizliu/sofa2/build/lib \
PYTHONPATH=build/lib/python3/site-packages \
LD_LIBRARY_PATH=build/lib \
ROUTE_C_VIRTUAL_SUBSECTIONS=2 \
ROUTE_C_PROBE_STEPS=10 \
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_sofa_high_order_mapping_scene.py
```

Observed for order 1, 8 control sections, 16 virtual sections:

| quantity | value |
| --- | ---: |
| control DOFs | 96 Vec6 entries |
| virtual DOFs | 96 Vec6 entries |
| stable probe steps | 10 |
| step time | roughly 0.17-0.35 s/step |

For 3 virtual subsections, the same smoke path also runs, but is slower, roughly 0.5-1.0 s/step in this unconstrained probe.

This path is useful for feasibility tests because the existing constant-PCS force/mass components remain unchanged. It is not the final target because it increases the number of virtual sections and does not give the fastest native high-order assembly.

### Native High-Order Path

The native path now has these pieces:

```text
external/Cosserat/src/Cosserat/utils/HighOrderAxialTaylor.h
external/Cosserat/src/Cosserat/forcefield/standard/ShellHookeLawForceField.cpp
external/Cosserat/src/Cosserat/mass/CosseratMass.cpp
```

The native state is:

$$
q_{r,s,k}\in\mathbb{R}^6,
$$

with:

$$
k=0,\ldots,p,\qquad p=\text{axialStrainOrder}.
$$

For a section:

$$
\xi(s)=\sum_{k=0}^{p}\phi_k(s)q_{r,s,k}.
$$

Current native status:

1. `ShellHookeLawForceField` accepts the modal state layout.
2. Its force-only residual sees `a_1/a_2`.
3. It now assembles a native modal tangent consistent with the current high-order internal force at the smoke-probe level.
4. `CosseratMass` accepts the modal state layout.
5. `CosseratMass` uses modal `M/N_k` in mass, gravity, gravity tangent, and convective diagnostics.
6. `axialStrainOrder=0` keeps the old PCS behavior.

Remaining native production path:

1. Switch the main scene from the virtual-subsection high-order path to the native `axialStrainOrder` path behind an explicit option.
2. Benchmark native high-order mass/force against virtual-subsection and constant-PCS baselines.
3. Test large-twist stability with native axial order 1/2 and transverse real middle rods.
4. Keep transverse real middle DOFs as actual additional rods/strain states, then optimize assembly blocks and parallelism.

If an intermediate projection remains useful, it should be local block projection rather than dense global matrices:

$$
f_h \mathrel{+}= P_e^T f_v,
$$

$$
K_h \mathrel{+}= P_e^T K_v P_e.
$$

The final large-twist solver is not complete until the native shell tangent and main native scene are both verified.

## Main Scene Integration

The main runSofa scene now exposes experimental high-order and transverse-refinement switches:

```python
TRANSVERSE_REFINEMENT = 1
AXIAL_STRAIN_ORDER = 0
AXIAL_HIGH_ORDER_MODE = "virtual"
AXIAL_VIRTUAL_SUBSECTIONS = 2
```

File:

```text
external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/sofa_route_c_cylinder_shell.py
```

Default behavior is unchanged:

$$
\text{AXIAL\_STRAIN\_ORDER}=0
$$

For axial high-order tests there are two modes:

```python
AXIAL_HIGH_ORDER_MODE = "virtual"
```

uses:

$$
q_h \xrightarrow{\text{HighOrderAxialStrainMapping}} q_v
$$

and then attaches the old constant-section force/mass to \(q_v\).

```python
AXIAL_HIGH_ORDER_MODE = "native"
```

uses the direct modal state:

$$
q_{r,s,k}=\{a_0,a_1,a_2\}
$$

and attaches `ShellHookeLawForceField`, `CosseratMass`, `ShellGaussPointMapping`, and `ShellPointWrenchForceField` directly to that state with:

```python
axialStrainOrder = AXIAL_STRAIN_ORDER
```

`ShellPointWrenchForceField` now accepts the same native modal layout:

$$
\text{entry}(r,s,k) = ((r\,n_s+s)(p+1)+k),
\qquad p=\text{axialStrainOrder}.
$$

For `p=0` this is exactly the old constant-section point-wrench behavior. For `p=1` or `p=2`, the external generalized force is assembled against the modal pose Jacobian:

$$
f_q = \zeta(q)^T w,
$$

where the local modal columns use:

$$
\delta \bar{\xi}(s)=I_k(s)\,\delta a_k,
$$

and the exact pose derivative uses:

$$
J_k(s)=I_k(s)\,J_r(\bar{\xi}(s)).
$$

The follower-load tangent still uses the same Taylor-1 second-zeta approximation as the old point-wrench path, but the rows and columns are now laid out over all active `a0/a1/a2` coefficients.

Native main-scene smoke probe:

```bash
SOFA_ROOT=/home/weizliu/sofa2/build \
SOFAPYTHON3_ROOT=/home/weizliu/sofa2/build \
PYTHONPATH=/home/weizliu/sofa2/build/lib/python3/site-packages \
LD_LIBRARY_PATH=/home/weizliu/sofa2/build/lib \
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_route_c_native_high_order_scene.py
```

Observed:

```text
native_scene,ok,q_entries,point_entries 96 306
```

Native point-wrench smoke probe:

```bash
PYTHONPATH=/home/weizliu/sofa2/build/lib/python3/site-packages \
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_sofa_native_high_order_point_wrench.py
```

Observed:

```text
native_point_wrench ok dofs 144 expected 144 force_norm 0.14435279 tangent_norm 0.0777545601
```

uses the existing `Frames2StrainCosseratMapping -> StrainAssemblyMapping -> ShellHookeLawForceField` path.

High-order mode:

$$
\text{AXIAL\_STRAIN\_ORDER}=1 \text{ or } 2
$$

uses a shell-primary state:

$$
q_h \xrightarrow{\text{HighOrderAxialStrainMapping}} q_v.
$$

The existing shell force, zeta mass, gravity, convective inertia, point wrench, and shell visualization are attached to the virtual state `q_v`. This keeps the equations consistent through SOFA mapping.

Important limitation:

The current `Frames2StrainCosseratMapping` only produces one constant Vec6 strain per section. It does not produce the extra high-order coefficients. Therefore high-order mode is currently shell-primary and should use strain-space loads such as:

```python
LOAD_TARGET = "strain"
```

not native frame loads.

Transverse real DOF refinement:

```python
TRANSVERSE_REFINEMENT = 2
```

turns:

$$
N_r = 6
$$

into:

$$
N_r^\star = 12.
$$

These are real rod/shell DOFs, not extra visualization samples.

Smoke tests performed:

| case | result |
| --- | --- |
| high-order main scene, order 1, virtual subsections 2, 5 implicit steps | stable, about 0.10-0.17 s/step |
| native high-order main scene, order 1, direct a0/a1 state, small point moment | stable in smoke |
| native high-order point-wrench diagnostic | passed |
| transverse refinement 2, 12 real rods, 3 implicit steps | stable, about 0.12-0.18 s/step |
| original Route-C diagnostic comparison | passed |

Full main-scene benchmark:

```bash
SOFA_ROOT=/home/weizliu/sofa2/build \
SOFAPYTHON3_ROOT=/home/weizliu/sofa2/build \
PYTHONPATH=/home/weizliu/sofa2/build/lib/python3/site-packages \
LD_LIBRARY_PATH=/home/weizliu/sofa2/build/lib \
ROUTE_C_BENCH_STEPS=10 \
ROUTE_C_BENCH_MOMENT_X=1.0 \
ROUTE_C_BENCH_RELAXATION=off \
python3 -u external/Cosserat/tutorials/getting_started/frames2strain_tutorials/route_c_cylinder_standalone/example/probe_route_c_main_scene_high_order_benchmark.py
```

| case | stable | steps | mean step | note |
| --- | --- | ---: | ---: | --- |
| pcs_6x8 | yes | 10 | 0.059s | baseline |
| axial_linear_6x8_to16 | no | 4 | 0.189s | virtual high-order; qmax exploded |
| axial_linear_native_6x8 | smoke yes | 2 | 0.560s | direct a0/a1; functionally connected, still too slow |
| transverse_12x8 | yes | 10 | 0.241s | true middle transverse rods |
| axial_linear_transverse_12x8_to16 | no | 5 | 0.393s | virtual high-order + transverse; qmax exploded |
| axial_linear_native_transverse_12x8 | smoke yes | 2 | 1.176s | direct a0/a1 + transverse; functionally connected, still too slow |

Load sweep for the same high-order main scene:

| moment x | pcs_6x8 | axial linear 6x8 to 16 | transverse 12x8 | axial + transverse |
| ---: | --- | --- | --- | --- |
| 0.05 | stable | stable | stable | stable |
| 0.2 | stable | stable | stable | stable |
| 0.5 | stable | unstable for 6 rods, stable for 12 rods in this 10-step test | stable | stable |
| 0.8 | stable | unstable | stable | unstable |
| 1.0 | stable | unstable | stable | unstable |

The virtual high-order axial mapping improves the strain space, but it has extra high-order modes that become poorly conditioned under larger moment loads. The native high-order force/mass/load path is now connected and gives the right state layout for the final model, but the first native implementation is slower than the optimized PCS/virtual path. The next required step is structural optimization of the native modal shell tangent/mass assembly, not more virtual subsection refinement.
