# Cosserat Shell Project Context

> This file is the handoff context for this project and its future paper. Read it before
> changing C++ code, interpreting a scene, or drafting a manuscript. It summarizes the
> current model and evidence; it deliberately links to the existing detailed documents
> rather than maintaining a second, diverging theory manual.

## Scope and Non-Negotiable Rules

This is a rod-based six-parameter Cosserat shell in the SOFA Cosserat plugin. It is not a
collection of independent beam force fields and it is not a triangle-shell FEM. Multiple
axial Cosserat rods discretize a two-dimensional material surface; elastic energy, mass and
inertia are integrated on strips between adjacent rods.

The material coordinates are

$$
\Omega=[0,L]\times[0,W],
$$

where \(X^1\) is axial and \(X^2\) is transverse. The configuration is

$$
g(X^1,X^2)=\begin{bmatrix}R(X^1,X^2)&r(X^1,X^2)\\0&1\end{bmatrix}\in SE(3).
$$

The Lie algebra convention is angular-first:

$$
\xi=\begin{bmatrix}\omega\\v\end{bmatrix},\qquad
\operatorname{ad}_{\xi}=\begin{bmatrix}\widehat\omega&0\\\widehat v&\widehat\omega\end{bmatrix}.
$$

The following are deliberate properties of the current model:

1. \(M(q)\) is a shell Gauss-point, non-diagonal, configuration-dependent mass matrix. Do
   not replace it by a diagonal, frame `UniformMass`, or frozen \(M(q_0)\) unless explicitly
   studying a different model.
2. The current physical transverse interpolation is `se3_geodesic`. ForceField, mass,
   reference strain and mappings must use the same mode.
3. Visual and collision meshes are mapped surfaces, not independent elastic bodies. Never
   attach an independent mass or spring to them.
4. SOFA `EulerImplicitSolver` assembles one local linearization per time step. It is not a
   complete nonlinear Newton solve of the dynamics.
5. Prefer native SOFA frame wrenches (`ConstantForceField<Rigid3d>`) for loads and moments.
   Their mapping transpose transfers the generalized load into shell coordinates.

## Authoritative Documents

Use these existing files as the single source for detailed derivations. The links are
relative to this directory.

| Need | Source |
|---|---|
| Complete mathematical derivation, implementation, dynamics, mappings, collision and validation | [COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md](COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md) |
| Python scene API, state ownership, component snippets, and mapping graph | [doc/PYTHON_SCENE_API.md](doc/PYTHON_SCENE_API.md) |
| Executable SOFA tests and reproducibility checklist | [doc/SOFA_TESTING.md](doc/SOFA_TESTING.md) |
| End-moment and end-shear benchmark evidence | [doc/BENCHMARK_VALIDATION.md](doc/BENCHMARK_VALIDATION.md) |
| Slit-annular plate and semi-cylinder evidence | [doc/BENCHMARK_FIGURES_4_8.md](doc/BENCHMARK_FIGURES_4_8.md) |
| Minimal tutorial scenes | [getting_started/README.md](getting_started/README.md) |
| Python scene parameter/building utilities | [example/shell_scene/](example/shell_scene/) |

These Markdown files are internal implementation records. A manuscript must cite the original
literature, not these local documents.

## Rod PCS Degrees of Freedom

For rod \(a\) and section \(k\), the primary sectional strain is

$$
q_{a,k}=\xi_{a,k}=\begin{bmatrix}\kappa_{a,k}\\\Gamma_{a,k}\end{bmatrix}\in\mathbb R^6.
$$

The first three entries are angular strain/curvature; the last three are extension and
shear. The global shell state has rod-major, section-major layout:

$$
q\in\mathbb R^{6N_rN_s}.
$$

Within a PCS section,

$$
g_a(x_k+s)=g_{a,k}\exp\left(s\widehat\xi_{a,k}\right),\qquad
g_{a,k+1}=g_{a,k}\exp\left(L_{a,k}\widehat\xi_{a,k}\right).
$$

PCS is zero-order only in strain. Pose reconstruction is an exact \(SE(3)\) exponential
within each section, not a linear position interpolation. The current model contains no
first- or second-order axial strain mode; increase `N_SECTIONS` for axial refinement.

For a physical PCS topology, each rod can have an independent `Rigid3d` base \(G_a\):

$$
g_a(X^1)=G_aF_a(X^1;q_a).
$$

A clamped base fixes \(G_a\); a free base promotes it to a mechanical variable. A common
free base has six rigid-body zero modes and should not produce elastic energy. Do not alias
`base_mo` and `FramesMO[0]`; this causes invalid multi-mapping input aliasing.

## Shell Strains and Current Transverse Interpolation

The two Cosserat shell strains are

$$
\xi_\alpha=\left(g^{-1}\partial_\alpha g\right)^\vee
=\begin{bmatrix}\kappa_\alpha\\\Gamma_\alpha\end{bmatrix},\qquad
\Xi=\begin{bmatrix}\xi_1\\\xi_2\end{bmatrix}\in\mathbb R^{12}.
$$

For adjacent rod poses \(g_0,g_1\) at the same \(X^1\), set

$$
\lambda=X^2/h\in[0,1],\qquad \zeta=\log(g_0^{-1}g_1)^\vee.
$$

The current standard is the full \(SE(3)\) geodesic:

$$
\boxed{g_\lambda=g_0\exp(\lambda\widehat\zeta),\qquad \xi_2=\zeta/h.}
$$

This is not an artificial scale. It includes finite-rotation/translation screw coupling and
changes \(\Xi\), \(B\), internal force, \(M\), gravity projection and convective inertia.

The historical `affine` comparison path is different:

$$
r_\lambda=(1-\lambda)r_0+\lambda r_1,
$$

$$
R_\lambda=R_0\exp\left(\lambda\log(R_0^TR_1)\right),\qquad
\Gamma_2=R_\lambda^T(r_1-r_0)/h.
$$

It may be used only for controlled historical comparison. Changing either interpolation mode
requires recomputing reference strain \(\Xi_0\) with that same mode; otherwise the reference
geometry has false strain and false energy. Open geometries use strips \((a,a+1)\); a closed
cylinder also uses the seam strip \((N_r-1,0)\), without adding a rigid seam constraint.

## Elastic Energy, Residual and Tangent

At every strip/section/Gauss point, the code computes current \(\Xi_g(q)\) and reference
\(\Xi_{0,g}\). The reference state must satisfy

$$
\Delta\Xi_g=\Xi_g-\Xi_{0,g}=0,\qquad E_{\rm int}=0,\qquad r_{\rm int}=0.
$$

The discrete energy is

$$
E_{\rm int}(q)=\frac12\sum_gw_g\Delta\Xi_g^TH\Delta\Xi_g.
$$

The default `six_parameter` constitutive model uses the isotropic constants

$$
C=Et/(1-\nu^2),\qquad D=Et^3/[12(1-\nu^2)].
$$

`shearCorrection=\alpha_s` changes transverse shear stiffness and
`drillingCorrection=\alpha_t` changes normal-curvature/drilling-like stiffness. They are
material parameters, not solver stabilizers. The `legacy` model changes only \(H\), not
kinematics, mass, collision or mappings.

With \(B_g=\partial\Xi_g/\partial q\) and \(S_g=H\Delta\Xi_g\), the mathematical elastic
residual is

$$
\boxed{r_{\rm int}=\sum_gw_gB_g^TS_g.}
$$

SOFA stores the restoring force instead:

$$
f^{\rm SOFA}_{\rm elastic}=-r_{\rm int}.
$$

The currently assembled usable tangent is the material part

$$
K_{\rm mat}=\sum_gw_gB_g^THB_g.
$$

The complete nonlinear energy Hessian additionally contains

$$
K_{\rm geo}=\sum_gw_g\sum_{i=1}^{12}[H\Delta\Xi_g]_i\,
\frac{\partial^2\Xi_{g,i}}{\partial q^2}.
$$

The default path does not assemble all of \(K_{\rm geo}\). `cacheTangentOnForce` only
caches a current-state tangent for performance; it neither freezes a Jacobian nor changes
the residual or physics.

## Mass, Convective Inertia and Gravity

Gauss-point body velocity is

$$
\eta_g=(g_g^{-1}\dot g_g)^\vee=Z_g(q)\dot q.
$$

The shell area inertia is

$$
\mathcal M_A=m_s\operatorname{diag}\left(
\rho t^3/12,\rho t^3/12,\alpha_d\rho t^3/12,\rho t,\rho t,\rho t\right).
$$

Hence

$$
T=\frac12\sum_gw_g\eta_g^T\mathcal M_A\eta_g,
$$

$$
\boxed{M(q)=\sum_gw_gZ_g(q)^T\mathcal M_AZ_g(q).}
$$

`CosseratMass` supplies `addMDx`, `addMToMatrix`, `getKineticEnergy` and, when enabled,
convective force. It is a shell-area mass integrated through \(Z_g\), not a rod mass or a
frame diagonal mass. The implementation uses an exact \(SE(3)\) recurrence, not the removed
Taylor1 inertia branch.

Because \(Z_g\) depends on configuration, the convective residual is

$$
\boxed{c(q,\dot q)=\sum_gw_gZ_g^T\left[
\mathcal M_A\dot Z_g\dot q-\operatorname{ad}_{\eta_g}^T\mathcal M_A\eta_g\right].}
$$

It combines \(c_Z\) and the Lie-body transport term \(c_{ad}\). SOFA receives
\(-c(q,\dot q)\) from `CosseratMass::addForce`. The residual is present when convective
inertia is enabled, but the complete \(\partial c/\partial q\) and
\(\partial c/\partial\dot q\) tangents are not currently assembled.

Gravity always reads `root.gravity` and has two mutually exclusive options:

1. **Consistent shell gravity (recommended for physical dynamics):**
   \(f_g=\sum_gw_gZ_g^T\mathcal M_A[0,R_g^Tg]^T\), enabled through
   `CosseratMass(enableConsistentGravity=True)`. It uses exactly the same Gauss rule and
   inertia as \(M(q)\).
2. **Frame quadrature gravity:** `ShellFrameGravityForceField` applies \(f_i=m_ig\) to
   selected frames. It creates force/potential only, not a frame mass matrix.

Never enable both gravity paths. Never attach `UniformMass` only to create gravity: that
would add an unwanted second inertia model.

## SOFA Mechanical State and Mapping Chain

There are several representations and they must not be confused:

```text
base G_a + global shell strain q
  -> Strain2RigidCosseratMapping
  -> mapped Rigid3d rod frames
  -> ShellFrameMapping
  -> visual/collision Vec3d surface

global shell strain q
  -> ShellHookeLawForceField + CosseratMass
  -> ShellGaussPointMapping (diagnostic geometry only)
```

The alternative frame-primary path is

```text
Rigid3d frames -> Frames2StrainCosseratMapping -> rod strain
              -> StrainAssemblyMapping -> global shell q.
```

`Frames2StrainCosseratMapping` uses

$$
\xi_i=\ell_i^{-1}\log(g_{i-1}^{-1}g_i)^\vee,
$$

and its transpose force mapping preserves virtual work. `Strain2RigidCosseratMapping` is
the opposite physical PCS reconstruction from \((G_a,q_a)\) to frames. These are two
choices of primary DOFs; do not turn the same states into independent mechanical variables.

`ShellGaussPointMapping` can display/diagnose shell samples, but currently has
\(J=0\) and \(J^T=0\). It is therefore not suitable as the only mouse-picking or collision
mapping. Use `ShellFrameMapping` for interactive/collision surface mechanics.

## Relation to the Native SOFA Cosserat-Rod Plugin

The shell reuses the kinematics and SOFA mapping conventions of the native Cosserat rod
plugin, but it replaces a rod-only constitutive energy with a two-dimensional strip energy.

| Native component | Role in a rod scene | Role or status in this shell |
|---|---|---|
| `Strain2RigidCosseratMapping` | Forward PCS reconstruction from base pose plus strain to `Rigid3d` frames | Used when the shell is driven by the physical PCS state \((G_a,q_a)\). It is the correct bridge from shell DOFs to frame interaction. |
| `Frames2StrainCosseratMapping` | Reverse geometric map from adjacent frames to section strain | Used for frame-primary topologies and transpose force/constraint transfer. The definition is \(\xi_i=\ell_i^{-1}\log(g_{i-1}^{-1}g_i)^\vee\). |
| `StrainAssemblyMapping` | Concatenates/splits local rod strain blocks | Forms the global shell vector \(q\) on which the shell energy and mass operate. It is a block identity/permutation, not a new physical model. |
| `DiscreteCosseratMapping` / `DiscreteDynamicCosseratMapping` | Existing discrete rod mappings | Useful reference implementations, but not the primary shell surface or shell-energy mapping. |
| `HookeSeratPCSForceField` or `BeamHookeLawForceField` | One-dimensional rod constitutive energy | Do **not** add to the same shell strain state unless intentionally modeling extra stiffeners. `ShellHookeLawForceField` already provides the shell membrane, shear, bending and drilling-like energy. |
| `CosseratInternalActuation` | Prescribed/actuated rod strain mechanisms | Can be used to drive a rod state, but it is not the shell constitutive law. Any active-strain or cable coupling must be checked for virtual-work consistency with the shell energy and mass. |

The important distinction is therefore:

$$
\text{native rod mappings provide kinematics and interaction};\qquad
\text{ShellHookeLawForceField and CosseratMass provide shell physics}.
$$

In particular, `ShellFrameMapping` is not a replacement for `Strain2RigidCosseratMapping`.
The former maps already reconstructed rod frames to a sampled surface for collision/visualization;
the latter determines the actual rod-frame poses from the shell's mechanical coordinates.

## Collision and Analytic Force Transfer

`ShellFrameMapping` samples a strip between two adjacent rods. For axial coordinate
\(\alpha\) and transverse coordinate \(\lambda\), it uses axial frame-pose interpolation

$$
g_a(\alpha)=g_{a,k}\exp\left[\alpha\log(g_{a,k}^{-1}g_{a,k+1})\right],
$$

then

$$
p_a(\alpha,\lambda)=(1-\lambda)r_a(\alpha)+\lambda r_{a+1}(\alpha).
$$

`applyJ` uses analytic pose-log/right-Jacobian derivatives, not runtime finite differences:

$$
\dot p=J_pv_{\rm frame}.
$$

For a collision/contact point force, `applyJT` returns the virtual-work-consistent frame
wrench

$$
\boxed{w_{\rm frame}=J_p^Tf_p.}
$$

This contains moments caused by frame rotation as well as forces. The constraint/force path is

```text
collision point -> ShellFrameMapping^T -> frame wrench
                -> frame/strain mapping^T -> rod strain
                -> StrainAssemblyMapping^T -> global shell q.
```

`TriangleCollisionModel` provides geometric broad/narrow-phase contact tests. Its mesh
sampling refines contact geometry but does not increase mechanical DOFs or PCS order.
`NNCGConstraintSolver` and `GenericConstraintCorrection` solve non-penetration/friction via
constraints, not by adding shell penalty springs. For friction, \(\|\lambda_t\|\le\mu\lambda_n\).

## Dynamic Equation and Euler Implicit Limitation

The physically meaningful dynamic residual is

$$
\boxed{R_{\rm dyn}=M(q)\ddot q+c(q,\dot q)+B_R\dot q+f_{\rm int}(q)-f_g(q)-f_{\rm ext}(q)=0.}
$$

Rayleigh damping is \(B_R=\alpha_MM+\alpha_KK\). Exact backward Euler would solve a
nonlinear residual in \(q_{n+1}\):

$$
R_{n+1}=M(q_{n+1})\frac{q_{n+1}-q_n-\Delta t\dot q_n}{\Delta t^2}
+c\left(q_{n+1},\frac{q_{n+1}-q_n}{\Delta t}\right)
+B_R\frac{q_{n+1}-q_n}{\Delta t}+f_{\rm int}(q_{n+1})-f_{\rm ext}(q_{n+1})=0.
$$

Complete Newton would iterate \(K_{\rm Newton}\Delta q=-R_{n+1}\) and include mass,
convective, geometric-stiffness and follower-load derivatives. Current `EulerImplicitSolver`
instead assembles one local system approximately of the form

$$
A\Delta x=b,\qquad A\approx M/\Delta t^2+B_R/\Delta t+K_{\rm mat}.
$$

It does evaluate current force residuals, current non-diagonal \(M(q)\), and current
convective force. It does not perform a full time-step Newton iteration or assemble the full
dynamic tangent. Repeated damped dynamics can approach equilibrium, but should not be reported
as a fully converged static nonlinear solve. Use `StaticSolver + NewtonRaphsonSolver` with load
continuation when static equilibrium is the stated objective.

## Code Map and Rebuild Command

```text
src/Cosserat/utils/ShellKinematics.h                 SE(3), PCS and base geometry
src/Cosserat/utils/ShellConstitutive.h                six-parameter and legacy H
src/Cosserat/utils/ShellAssemblyCommon.h              zeta traces and assembly helpers
src/Cosserat/forcefield/standard/ShellHookeLawForceField.*  energy/residual/tangent
src/Cosserat/mass/CosseratMass.*                      M, convective terms and gravity
src/Cosserat/mapping/Strain2RigidCosseratMapping.*    PCS strain to frames
src/Cosserat/mapping/Frames2StrainCosseratMapping.*   frames to strain
src/Cosserat/mapping/StrainAssemblyMapping.*          local rods to global q
src/Cosserat/mapping/ShellFrameMapping.*              visual/collision mapping and J/JT
src/Cosserat/mapping/ShellGaussPointMapping.*         diagnostic Gauss samples
```

After C++ edits:

```sh
cd /home/weizliu/sofa2/build && ninja
cd /home/weizliu/sofa2
./build/bin/runSofa external/Cosserat/cosserat_shell/example/Example_cylinder_gravity.py
```

## Validation Status and Paper-Safe Claims

### Completed, paper-usable evidence

1. **Sze--Liu--Lo end moment, open cantilever.** With left clamp, \(E=1.2\times10^6\),
   \(\nu=0\), width 1, thickness 0.1 and \(L=12\), the maximum end moment produces a full
   circular arc. Eight PCS sections give maximum/mean tip errors of `0.00275% / 0.00143%`
   against the analytical circular arc. This is the strongest current large-rotation test.
2. **Sze--Liu--Lo end shear, open cantilever.** Native SOFA frame loads give maximum/mean
   joint tip differences of `0.321% / 0.261%` against S4R reference data. This supports the
   external wrench mapping path.

See [doc/BENCHMARK_VALIDATION.md](doc/BENCHMARK_VALIDATION.md) and the Figure 2b/3b outputs.

### Figure 4 slit annular plate: completed calibrated path

The geometry is a 360-degree annular plate with an open seam, \(R_i=6\), \(R_o=10\), not a
quarter annulus. The uncalibrated completed 20x20 case (\(\alpha_s=5/6\)) has A/B
mean errors `6.73% / 5.42%` and maximum errors `12.59% / 10.18%`. It is not a mesh-converged
full quantitative pass.

The final calibrated run uses ten radial strips and 80 circumferential PCS sections with
\(\alpha_s=0.8\) and \(\alpha_t=0.7\), without changing \(E,\nu,t\), geometry, load, or
boundary conditions. All 52 requested continuation states were accepted over
\(P/P_{\max}=0.0125\ldots1\). The S4R relative errors are:

| Quantity | Point A | Point B |
|---|---:|---:|
| Mean error over complete accepted range | 0.6763% | 0.5203% |
| Maximum/final error | 1.3019% | 1.0237% |

The authoritative files are
`benchmark/benchmark_outputs/slit_annular_plate/slit_annular_plate_collision2_shear080_10x80_results.json`
and its comparison JSON/plot generated by
`benchmark/plot_slit_annular_collision2_comparison.py`.  This is a
discretization-specific effective calibration, not evidence that
\(\alpha_s=0.8\) is a universal material shear correction.

### Not yet validated; do not overclaim

* Figure 8 quantitative agreement and shell-wide mesh-convergence rates.
* Poisson coupling, elliptic cross-section deformation, locking and mesh-convergence rates.
* Free-base large deformation/contact/post-buckling paths.
* Self-contact, friction, cable, vine growth and gripper quantitative validation.
* Full consistent dynamic Newton tangent, arc-length/Riks or snap-through tracking.

### Fish-tail identification assets

The dry structural identification workflow is in
`identification/fish_tail/`.  It contains a two-cable force-driven scene,
three fixed registration markers, nine mapped shell markers, a measured-data
CSV template, and a bounded least-squares driver.  These are an experimental
protocol and software path, not physical validation data.  The equilibrium
objective fits only parameters excited by the load cases (by default \(E\) and
cable force scale); density is measured directly, damping requires transient
data, and transverse/drilling parameters require an independent off-axis test.

## Reproducible Commands

```sh
cd /home/weizliu/sofa2

./build/bin/runSofa external/Cosserat/cosserat_shell/example/Example_plate_gravity.py
./build/bin/runSofa external/Cosserat/cosserat_shell/example/Example_cylinder_gravity.py
./build/bin/runSofa external/Cosserat/cosserat_shell/example/Example_cylinder_twist.py

MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/cosserat_shell/benchmark/run_benchmark_cantilever_end_moment.py
MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/cosserat_shell/benchmark/run_benchmark_cantilever_end_shear.py
MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/cosserat_shell/benchmark/plot_benchmark_figures_2b_3b.py
MPLCONFIGDIR=/tmp/matplotlib-cosserat-benchmark \
python3 external/Cosserat/cosserat_shell/benchmark/plot_benchmark_figures_4_8.py
```

Recommended diagnostics: reference-state zero energy/force; end moment; end shear; cylinder
tension/compression with \(\varepsilon_{11}\), \(\varepsilon_{22}\) and radius logging; gravity
mass/force balance; a symmetric frame-load test without collision; finally contact and friction.

## Paper-Skill Commands

The following skills are installed in `~/.codex/skills/`. Formal `$skill-name` invocation needs
a restarted/new Codex session. Always provide this file and prohibit fabricated evidence.

### Literature matrix and IEEE BibTeX

```text
$academic-research-suite
Read external/Cosserat/PROJECT_CONTEXT.md first, then use
external/Cosserat/COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md as the sole theory source. Build a 2020-2026
literature matrix for rod-based Cosserat shells, geometrically exact rods, six-parameter shells,
soft continuum robots, shell contact, and benchmark validation. Prioritize IEEE Transactions on
Robotics, IEEE Robotics and Automation Letters, IEEE/ASME Transactions on Mechatronics, IJRR,
and CMAME. Verify DOI and venue for every paper, state direct relevance and limitations, output
IEEE BibTeX, and save the matrix under external/Cosserat/paper/notes/.
Do not fabricate citations.
```

### TRO/RAL/T-MECH outline and claim-evidence matrix

```text
$sci-writing
Read external/Cosserat/cosserat_shell/PROJECT_CONTEXT.md and
external/Cosserat/cosserat_shell/COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md,
dynamics, and benchmark documents. Propose a conservative IEEE TRO-style paper outline and
LaTeX section scaffold. Separate completed evidence from limitations. Do not claim full Figure 4
mesh convergence, full dynamic Newton consistency, or unvalidated contact/cable behavior.
Create a claim-evidence matrix before drafting prose.
```

### Methods, figures, audit and response

```text
$engineering-writing
Read PROJECT_CONTEXT.md and COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md. Draft a concise
IEEE Transactions Methods section covering PCS rods, SE(3)-geodesic transverse interpolation,
six-parameter energy, consistent mass/convective inertia, SOFA mappings, and analytic collision
force transfer. Use only documented facts and mark incomplete tangents explicitly.
```

```text
$engineering-figure-table
Read PROJECT_CONTEXT.md, doc/BENCHMARK_VALIDATION.md and doc/BENCHMARK_FIGURES_4_8.md. Produce
IEEE-quality captions and a figure-to-claim matrix. Check units, legends, mesh labels and all
claims. Treat the recorded 10x80 Figure 4 path as complete but calibration-specific.
```

```text
$engineering-paper-auditor
Audit the manuscript against PROJECT_CONTEXT.md. List unsupported claims, missing convergence
studies, incomplete dynamic-tangent caveats and citations requiring verification. Do not turn a
limitation into a fact.
```

```text
$engineering-validation
Validate the final IEEE TRO/RAL/T-MECH draft for claim-evidence traceability, equations, units,
figure/table references, reproducibility commands, citation completeness and overclaiming.
Return blocking issues first.
```

```text
$engineering-response
Using the manuscript, reviewer comments and PROJECT_CONTEXT.md, draft a point-by-point response.
Distinguish completed work from planned work; never invent experiments, mesh studies or numbers.
```

## Handoff Checklist

- [ ] Confirm transverse interpolation and recompute \(\Xi_0\) with the same mode.
- [ ] Use exactly one gravity path.
- [ ] State whether a result is transient dynamics, relaxed dynamics or static Newton equilibrium.
- [ ] Identify whether loads are frame wrenches or shell-point wrenches and state their frame.
- [ ] Use `ShellFrameMapping`, not `ShellGaussPointMapping`, for collision/picking force transfer.
- [ ] Report only benchmark ranges actually completed in the result JSON.
- [ ] Verify figures, units, mesh labels, DOI and venue before submission.
