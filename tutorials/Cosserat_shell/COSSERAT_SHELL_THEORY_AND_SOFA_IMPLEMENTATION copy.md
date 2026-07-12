# [Archived] Cosserat Shell: Theory, Discretization, and SOFA Implementation

> **Archived duplicate.** This file is retained only as an older English snapshot and is
> not synchronized with the current C++ and Python interfaces. Use the Chinese authoritative
> document [`COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md`](COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md).
> In particular, current examples use `constitutive_model="six_parameter"` and
> `consistent_shell_gravity=True`; gravity is assembled by `CosseratMass` with the same
> Gauss quadrature and area inertia as the configuration-dependent mass matrix.

This document describes the current rod-based Cosserat shell in this repository.
It starts with the continuous model, then derives the PCS/Gauss discretization,
and finally maps every term to the SOFA component graph and C++ implementation.

The shell is not `BeamHookeLawForceField`.  It is a two-dimensional shell built
from several axial Cosserat rods.  The rods provide the generalized coordinates;
the shell energy and inertia are integrated on strips between neighbouring rods.

## 1. Model Scope and Coordinates

Let the material domain be

$$
\Omega=[0,L]\times[0,W],
$$

with axial coordinate $X^1$ and transverse coordinate $X^2$.  The shell
configuration is a field in $SE(3)$,

$$
g(X^1,X^2)=
\begin{bmatrix}
R(X^1,X^2) & r(X^1,X^2)\\
0 & 1
\end{bmatrix}.
$$

Here $r\in\mathbb{R}^3$ is the shell position and $R\in SO(3)$ is the local
director frame.  The director frame permits transverse shear and a drilling-like
rotation; it is therefore a Cosserat/Reissner--Mindlin-type shell, not a pure
Kirchhoff--Love shell.

The two body strain fields are

$$
\xi_\alpha=
\left(g^{-1}\partial_\alpha g\right)^\vee
=
\begin{bmatrix}
\kappa_\alpha\\\Gamma_\alpha
\end{bmatrix}\in\mathbb{R}^6,
\qquad \alpha\in\{1,2\}.
$$

The 12-component shell strain is

$$
\Xi=
\begin{bmatrix}\xi_1\\\xi_2\end{bmatrix}
=
\begin{bmatrix}
\kappa_1\\\Gamma_1\\\kappa_2\\\Gamma_2
\end{bmatrix}\in\mathbb{R}^{12}.
$$

The angular-first convention is used everywhere:

$$
\xi=\begin{bmatrix}\omega\\v\end{bmatrix},\qquad
\operatorname{ad}_{\xi}=
\begin{bmatrix}
\widehat\omega&0\\
\widehat v&\widehat\omega
\end{bmatrix}.
$$

For a vector $a$, $\widehat a b=a\times b$.

## 2. Rod-Based PCS Generalized Coordinates

There are $N_r$ axial rods and $N_s$ axial sections per rod.  Rod $a$ has
piecewise-constant strain on section $k$:

$$
q_{a,k}=\xi_{a,k}=
\begin{bmatrix}\kappa_{a,k}\\\Gamma_{a,k}\end{bmatrix}
\in\mathbb{R}^6.
$$

The global shell state is rod-major and section-major:

$$
q=
\begin{bmatrix}
q_{0,0}&\cdots&q_{0,N_s-1}&q_{1,0}&\cdots&q_{N_r-1,N_s-1}
\end{bmatrix}^T.
$$

Thus the number of scalar strain DOFs is

$$
n_q=6N_rN_s.
$$

For rod $a$, section $k$, and local axial coordinate $s\in[0,L_{a,k}]$,

$$
g_a(x_k+s)=g_{a,k}\exp\!\left(s\widehat\xi_{a,k}\right),
$$

$$
g_{a,k+1}=g_{a,k}\exp\!\left(L_{a,k}\widehat\xi_{a,k}\right).
$$

This is the zero-order PCS assumption: strain is constant in a section,
while pose varies through the exact $SE(3)$ exponential.

The current implementation supports independent `rodLengths`; therefore
$L_{a,k}$ can depend on the rod.  The local base poses are generated from
`geometryMode = cylinder | plate | custom`.  For a cylinder/custom closed strip,
the base frame is rotated so local $x$ follows the axial direction and local $y$
follows the transverse chord.  This avoids projecting all curved strips into one
global transverse direction.

## 3. Shell Strip Interpolation

One strip connects neighbouring rods $a_0$ and $a_1$.  For a closed shell,

$$
(a_0,a_1)=(N_r-1,0)
$$

is the seam strip.  For an open plate there are only $N_r-1$ strips.

At an axial point, let the two reconstructed rod poses be

$$
g_0=(R_0,r_0),\qquad g_1=(R_1,r_1).
$$

Let $\lambda\in[0,1]$ be the transverse coordinate and $h$ be the reference
strip width.  Position uses affine interpolation:

$$
r_\lambda=(1-\lambda)r_0+\lambda r_1.
$$

Rotation uses the $SO(3)$ geodesic:

$$
C=R_0^TR_1,\qquad \theta=\log C,
$$

$$
S_\lambda=\exp(\lambda\widehat\theta),\qquad
R_\lambda=R_0S_\lambda.
$$

The shell Gauss-point pose is then

$$
g_\lambda=
\begin{bmatrix}R_\lambda&r_\lambda\\0&1\end{bmatrix}.
$$

The energy force field reconstructs the Gauss-point pose with this interpolation.
There are two separate surface mappings in the repository and they must not be
confused:

* `ShellGaussPointMapping` reconstructs sampled positions from the strain
  state.  In the current implementation its `applyJ` returns zero and its
  `applyJT` is empty; it is a display/diagnostic mapping, not an interaction
  mapping.
* `CylinderShellFrameMapping` maps frame centers to a sampled surface and has
  both `applyJ` and `applyJT`.  The examples use this mapping for collision and
  frame-based interaction.  Its surface position interpolation is affine in
  neighboring frame centers, so it is kinematically compatible with the frame
  graph but is not a second independent shell energy discretization.

The physical shell energy is always evaluated from the rod PCS poses and the
geodesic director interpolation above, not from either render mesh.

## 4. Discrete Shell Strains

The transverse strain is evaluated directly from the two rods:

$$
\kappa_2=\frac{\theta}{h},
$$

$$
\Gamma_2=R_\lambda^T\frac{r_1-r_0}{h}.
$$

For the axial strain, define the $SO(3)$ right Jacobian $J_r$ and

$$
\theta_{,1}=J_r(\theta)^{-1}
\left(\kappa_1^r-C^T\kappa_0\right),
$$

where $\kappa_0$ and $\kappa_1^r$ are the curvatures of the left and right rod.
Then the current implementation uses

$$
\kappa_1=S_\lambda^T\kappa_0+
J_r(\lambda\theta)\left(\lambda\theta_{,1}\right),
$$

$$
m=(1-\lambda)\Gamma_0+
\lambda C\Gamma_1^r,
$$

$$
\Gamma_1=S_\lambda^T m.
$$

At a Gauss point $g$ the reference strain $\Xi_{0,g}$ is computed once from the
rest strain state.  Therefore the rest configuration is stress free even for a
curved cylinder or an arbitrary custom cross section:

$$
\Delta\Xi_g(q)=\Xi_g(q)-\Xi_{0,g},
\qquad
\Delta\Xi_g(q_0)=0.
$$

## 5. Shell Elastic Energy and Material Matrix

The discrete elastic energy is

$$
E_{\mathrm{int}}(q)=
\frac12\sum_g w_g\,
\Delta\Xi_g(q)^T H\,\Delta\Xi_g(q),
$$

where $w_g$ contains axial Gauss weight, transverse Gauss weight, strip width,
and section measure.

The material matrix is assembled as

$$
H=M_m^TK_mM_m+M_b^TK_bM_b+M_s^TK_sM_s+M_d^TK_dM_d.
$$

The material scales are

$$
G=\frac{E}{2(1+\nu)},\qquad
C=\frac{Et}{1-\nu^2},\qquad
D=\frac{Et^3}{12(1-\nu^2)}.
$$

The membrane and bending blocks use the isotropic plane-stress form

$$
K_m=C\,\operatorname{diag}\left(1,1,\frac{1-\nu}{2},
\alpha_t\frac{1-\nu}{2}\right),
$$

$$
K_b=D\,\operatorname{diag}\left(1,1,\frac{1-\nu}{2},
\alpha_t\frac{1-\nu}{2}\right),
$$

with the normal coupling entries

$$
(K_m)_{12}=(K_m)_{21}=C\nu,
\qquad
(K_b)_{12}=(K_b)_{21}=D\nu.
$$

The shear and drilling blocks are

$$
K_s=\alpha_sGtI_2,
\qquad
K_d=\alpha_tD(1-\nu)I_2.
$$

`ShellConstitutive.h::makeShellMaterialMatrix()` contains these exact blocks
and the selector matrices.  In particular, membrane normal components couple
through $\nu$; this is the Poisson mechanism.  Whether visible radial change
is large still depends on whether the rod state can realize the corresponding
transverse deformation mode.

## 6. Virtual Displacement, zeta, and the Strain Jacobian

Use the right-trivialized virtual displacement

$$
\zeta=(g^{-1}\delta g)^\vee.
$$

For one rod section it satisfies

$$
\partial_1\zeta=\delta\xi-\operatorname{ad}_{\xi}\zeta.
$$

With a clamped rod base, $\zeta(0)=0$.  The exact section contribution is
expressible with the $SE(3)$ right Jacobian.  The current fast PCS trace uses
the first-order Taylor transport

$$
\zeta(s)\approx
s\,\delta\xi-
\frac{s^2}{2}\operatorname{ad}_{\xi}\delta\xi.
$$

The same recurrence is propagated through preceding sections.  For each Gauss
point it produces a matrix $Z_g$ such that

$$
\eta_g=Z_g(q)\dot q,
$$

and a strain Jacobian $B_g$ such that

$$
\delta\Xi_g=B_g\,\delta q.
$$

The shared implementation is in `ShellAssemblyCommon.h`:

```text
buildTaylor1LocalTrace()
buildTaylor1RodTrace()
buildTaylor1SecondLocalTrace()
buildTaylor1SecondRodTrace()
evaluateTaylor1Local()
evaluateTaylor1Rod()
```

These are shared by `ShellHookeLawForceField` and `CosseratMass`; the two
components no longer maintain separate copies of the same PCS recurrence.

## 7. Internal Force and Tangent

Define the Gauss-point stress-like resultant

$$
S_g=H\Delta\Xi_g.
$$

The energy-gradient residual is

$$
f_{\mathrm{int}}(q)=
\frac{\partial E_{\mathrm{int}}}{\partial q}
=\sum_gw_gB_g^TS_g.
$$

The material part of the tangent is

$$
K_{\mathrm{mat}}=
\sum_gw_gB_g^THB_g.
$$

The formal exact Hessian also contains

$$
K_{\mathrm{geo}}=
\sum_gw_g\sum_{i=1}^{12}
S_{g,i}\frac{\partial^2\Xi_{g,i}}{\partial q^2}.
$$

In the component:

* `useEnergyGradientResidual=true` uses $B_g^TH\Delta\Xi_g$.
* `useGeometricStiffness=true` enables the available zeta-based geometric
  contribution on the zeta residual/tangent path.
* The default energy-gradient path uses its matching material tangent; it is
  not a full Newton Hessian with every $K_{\mathrm{geo}}$ term.

This distinction matters: the residual can be nonlinear and physically based
while the implicit tangent remains a controlled approximation.

## 8. Shell Inertia, Convective Term, and Mass Matrix

At a shell point, body velocity is

$$
\eta=(g^{-1}\dot g)^\vee=Z(q)\dot q.
$$

The area inertia used by `CosseratMass` is

$$
\mathcal M_A=
\operatorname{diag}
\left(
\frac{\rho t^3}{12},
\frac{\rho t^3}{12},
\alpha_d\frac{\rho t^3}{12},
\rho t,\rho t,\rho t
\right)m_s,
$$

where $m_s$ is `massScale` and $\alpha_d$ is `drillingAlpha`.

Thus

$$
T(q,\dot q)=\frac12\int_\Omega\eta^T\mathcal M_A\eta\,dA,
$$

$$
M(q)=\sum_gw_gZ_g^T\mathcal M_AZ_g.
$$

The current convective vector is assembled from two terms:

$$
c(q,\dot q)=
\sum_gw_gZ_g^T
\left[
\mathcal M_A\dot Z_g\dot q
-\operatorname{ad}_{\eta_g}^T\mathcal M_A\eta_g
\right].
$$

Therefore the strain-space dynamics represented by the shell components is

$$
\boxed{
M(q)\ddot q+c(q,\dot q)+f_{\mathrm{int}}(q)
=f_{\mathrm{ext}}.
}
$$

The switches have exact meanings:

* `enableConvectiveInertia=false`: do not add $c$.
* `includeZDot=false`: omit $\mathcal M_A\dot Z\dot q$.
* `includeAd=false`: omit
  $-\operatorname{ad}_{\eta}^T\mathcal M_A\eta$.

They do not change the elastic energy; they change the inertial model.

## 9. External Loads and Gravity

External frame forces are preferred because frames are the interaction states
used by SOFA.  A frame wrench can be mapped through

```text
Rigid3d frames -> Frames2StrainCosseratMapping
             -> rod strain -> StrainAssemblyMapping -> shell q.
```

By virtual work,

$$
\delta W=f_{\mathrm{frame}}^T\delta x_{\mathrm{frame}}
=f_q^T\delta q,
$$

so mapping transpose operations perform

$$
f_{\mathrm{parent}}=J^Tf_{\mathrm{child}}.
$$

`ShellPointWrenchForceField` is the shell-side alternative when a load is
specified directly by a strip, axial coordinate, and transverse coordinate.

Gravity is intentionally separate from `CosseratMass`.  The current scenes use
`ShellFrameGravityForceField`, which reads `root.gravity` and distributes
$m_i g$ to selected `Rigid3d` frames.  It adds no independent frame mass.
Continuum inertia remains solely in `CosseratMass`:

$$
f_{g,i}=m_i g.
$$

This avoids replacing the shell $M(q)$ with a diagonal frame mass merely to
obtain gravity.

## 10. Base States

For a fixed base, $g_a(0)$ is a prescribed reference pose and

$$
\zeta_a(0)=0.
$$

The default shell model uses this strain-only formulation.  Optional linked
`Rigid3d` base states can be used when each rod has an independent base pose
$G_a$:

$$
g_a(X^1)=G_aF_a(X^1;q_a).
$$

Then base virtual twists become additional variables.  The components only
assemble direct base residual/mass blocks when all of the following are true:

```text
useBaseFrameStatesInAssembly = true
baseFrameStatesAreIndependent = true
assembleBaseFrameForces / assembleBaseFrameMass = true
```

A single common base is a rigid body mode.  It must not receive an elastic
base residual from the shell strain energy, because a common left multiplication
does not change $g^{-1}\partial_\alpha g$.

## 11. SOFA Component Graph

The standard mechanical graph is

```text
Rigid3d rod frames + Rigid3d base
  -> Frames2StrainCosseratMapping
Vec6d strain state of each rod
  -> StrainAssemblyMapping
global Vec6d shell state q
  -> ShellHookeLawForceField
  -> CosseratMass

Rigid3d rod frames
  -> CylinderShellFrameMapping -> collision / interactive sampled surface

global Vec6d shell state q
  -> ShellGaussPointMapping -> diagnostic sampled surface only
```

The mappings have different roles:

| Component | Direction | Role |
| --- | --- | --- |
| `Frames2StrainCosseratMapping` | frames -> rod strain | mechanical interaction bridge |
| `StrainAssemblyMapping` | rod strains -> global $q$ | concatenation and transpose force split |
| `CylinderShellFrameMapping` | frames -> surface points | collision/interactive surface; has `applyJ` and `applyJT` |
| `ShellGaussPointMapping` | $q$ -> surface points | diagnostic geometry only; current `applyJ=0`, `applyJT=0` |

`Frames2StrainCosseratMapping::applyJ` maps frame velocity to strain velocity.
Its `applyJT` maps shell/strain force back to frames.  Consequently, a mouse
or SOFA force applied to an actual rod frame enters the same generalized
equations as a shell load.

## 12. SOFA ForceField and Mass Calls

`ShellHookeLawForceField` implements:

* `addForce`: computes $f_{\mathrm{int}}$ and writes SOFA force
  $f_{\mathrm{SOFA}}=-f_{\mathrm{int}}$.
* `addDForce`: applies the available tangent to a displacement increment.
* `addKToMatrix`: inserts the stiffness contribution in the implicit system.
* `getPotentialEnergy`: returns $E_{\mathrm{int}}$.

`CosseratMass` implements:

* `addMDx`: applies $M(q)\,dx$.
* `addMToMatrix`: inserts $M(q)$ in the SOFA system matrix.
* `addForce`: adds the negative convective contribution, i.e. the SOFA force
  contribution associated with $-c(q,\dot q)$.
* `getKineticEnergy`: returns $\frac12\dot q^TM(q)\dot q$.

At one implicit Euler step SOFA evaluates force components at the current
linearization state, gathers $M$, damping, and stiffness contributions, solves
one linearized system, and updates position and velocity.  It is not equivalent
to running a full Newton loop to convergence at every time step.  Rayleigh
damping is supplied by SOFA through

$$
B=\alpha_M M+\alpha_KK.
$$

## 13. C++ File Map

```text
src/Cosserat/utils/ShellKinematics.h
    SE(3)/SO(3), PCS pose reconstruction, reference base geometry
src/Cosserat/utils/ShellConstitutive.h
    shell material matrix H
src/Cosserat/utils/ShellSO3Differential.h
    SO(3) right Jacobian and derivatives
src/Cosserat/utils/ShellAssemblyCommon.h
    shared PCS zeta traces, base I/O, dense block assembly

src/Cosserat/forcefield/standard/ShellHookeLawForceField*.inl
    configuration, Xi/B construction, residual, tangent, base blocks
src/Cosserat/mass/CosseratMass*.inl
    M(q), convective terms, ZDot, optional base mass blocks
src/Cosserat/forcefield/standard/ShellFrameGravityForceField.cpp
    root.gravity distributed to interaction frames
src/Cosserat/forcefield/standard/ShellPointWrenchForceField.cpp
    shell-point force/wrench loading
src/Cosserat/mapping/ShellGaussPointMapping.inl
    sampled surface/collision geometry
```

## 14. Current Accuracy and Limitations

1. Axial rod strain is PCS, not higher-order strain interpolation.
2. Surface pose reconstruction uses exact section $SE(3)$ exponentials, but
   the fast shared zeta transport is first-order Taylor in the local section
   coordinate.
3. The material tangent is available.  The full second derivative of every
   nonlinear kinematic term is not universally assembled on the default
   energy-gradient path.
4. Free independent rod bases are optional and require the explicit base flags
   above.  A common free base is a rigid-body mode, not elastic strain.
5. Collision is handled by SOFA after the free-motion mechanical solve; its
   constraints are not part of the shell elastic energy.
6. The vine pressure mapping is a separate experimental mechanism.  Its frame
   mapping currently has no `applyJT` force back-propagation, so it is not a
   fully virtual-work-consistent pressure--shell growth coupling.

## 15. Recommended Validation Order

1. Start with no gravity and no external load: $\Delta\Xi=0$ and internal force
   should be zero in the reference configuration.
2. Apply a symmetric axial tension/compression load to a closed cylinder;
   inspect $\varepsilon_{11}$, $\varepsilon_{22}$, and mean radius.
3. Check a plate with one clamped edge under gravity.
4. Check the free/contact plate-on-sphere scene.
5. Enable independent base assembly only in a dedicated base-coupling test.
6. Enable collision last, after the unconstrained dynamic response is correct.

## 16. Continuous Model: From Kinematics to the Weak Form

This section gives the derivation that the discrete implementation follows.
It is useful for deciding whether a term is a physical model term, a numerical
linearization, or only a SOFA interface detail.

### 16.1 Configuration, velocity, and virtual displacement

The configuration is $g(X^1,X^2,t)\in SE(3)$.  Define the body velocity and
right-trivialized virtual displacement by

$$
\eta=(g^{-1}\dot g)^\vee,
\qquad
\zeta=(g^{-1}\delta g)^\vee.
$$

They are both six-vectors in the angular-first convention:

$$
\eta=
\begin{bmatrix}\omega\\v\end{bmatrix},
\qquad
\zeta=
\begin{bmatrix}\delta\theta\\\delta u\end{bmatrix}.
$$

The axial and transverse body strains are

$$
\xi_\alpha=(g^{-1}\partial_\alpha g)^\vee,
\qquad \alpha=1,2.
$$

The basic compatibility identities are

$$
\delta\xi_\alpha
=
\partial_\alpha\zeta+
\operatorname{ad}_{\xi_\alpha}\zeta,
$$

$$
\delta\eta
=
\dot\zeta+\operatorname{ad}_{\eta}\zeta,
$$

and equivalently along an axial rod,

$$
\partial_1\zeta
=
\delta\xi_1-
\operatorname{ad}_{\xi_1}\zeta.
$$

The final form is the ODE used to transport a perturbation from a rod base to
an interior PCS Gauss point.  It is important that this is a *body* variable:
one must not replace it by a naive world-coordinate difference of frame
translations and quaternions.

### 16.2 Elastic virtual work

Let the constitutive strain resultant be

$$
S=H(\Xi-\Xi_0)
=
\begin{bmatrix}S_1\\S_2\end{bmatrix},
\qquad S_\alpha\in\mathbb{R}^6.
$$

The internal virtual work is

$$
\delta E_{\rm int}
=
\int_\Omega
S_1^T\delta\xi_1+S_2^T\delta\xi_2\,dA.
$$

Substitution of the compatibility relation gives

$$
\delta E_{\rm int}
=
\int_\Omega
\sum_{\alpha=1}^2
S_\alpha^T
\left(
\partial_\alpha\zeta+
\operatorname{ad}_{\xi_\alpha}\zeta
\right)dA.
$$

After integration by parts, this has an interior equilibrium contribution and
a boundary wrench contribution.  In body form the interior resultant is

$$
f_{\rm int}^{\rm cont}
=
\sum_{\alpha=1}^2
\left(
-\partial_\alpha S_\alpha+
\operatorname{ad}_{\xi_\alpha}^T S_\alpha
\right).
$$

The discrete code does not explicitly form this strong PDE.  Instead it keeps
the weak form and inserts the discrete strain Jacobian $B_g$, which is the more
reliable route for a rod-based shell with arbitrary strip geometry.

### 16.3 Kinetic virtual work and the convective term

The area inertia density is denoted by $\mathcal M_A$, and the kinetic energy is

$$
T=
\frac12\int_\Omega \eta^T\mathcal M_A\eta\,dA.
$$

Define the body momentum $\mu=\mathcal M_A\eta$.  Using
$\delta\eta=\dot\zeta+\operatorname{ad}_\eta\zeta$ and integrating in time
produces the body inertial residual

$$
\dot\mu-
\operatorname{ad}_\eta^T\mu.
$$

The minus sign in the second term is not an optional damping term: it is the
Lie-group analogue of the Coriolis/centrifugal contribution.  It comes from
using body velocity rather than a Cartesian velocity vector.

After spatial discretization, $\eta=Z(q)\dot q$ and

$$
\dot\eta=Z(q)\ddot q+\dot Z(q,\dot q)\dot q.
$$

Projection by $Z^T$ then gives

$$
M(q)\ddot q+c(q,\dot q)+f_{\rm int}(q)=f_{\rm ext},
$$

with

$$
M(q)=\sum_gw_gZ_g^T\mathcal M_AZ_g,
$$

$$
c(q,\dot q)=
\sum_gw_gZ_g^T
\left[
\mathcal M_A\dot Z_g\dot q
-
\operatorname{ad}_{\eta_g}^T\mathcal M_A\eta_g
\right].
$$

In the SOFA force convention `CosseratMass::addForce` contributes $-c$ to the
force vector.  The solver subsequently moves it to the left-hand side through
the usual equation-of-motion sign convention.

### 16.4 What the current discrete model does and does not linearize

At every time step, $M(q)$ is evaluated at the current configuration.  It is
therefore not an initial-configuration or diagonal surrogate.  The convective
force is also evaluated from the current $q$ and $\dot q$ when enabled.

However, the current `CosseratMass::addDForce` is empty.  Consequently the
implicit linear system does **not** include the derivative

$$
\frac{\partial c}{\partial q}\delta q+
\frac{\partial c}{\partial\dot q}\delta\dot q.
$$

This is a semi-linearized implicit dynamics step: the nonlinear inertial force
is present in the residual, while its tangent is not assembled.  This is a
numerical approximation to the Newton matrix, not a deletion of $c$ from the
physical residual.

## 17. Exact Role of the Frame, Strain, and Shell States

There are three different coordinate layers.  Confusing them leads directly to
incorrect assumptions about mass, gravity, picking, and force transfer.

### 17.1 Frame layer: SOFA `Rigid3d`

For one rod, let the base pose be $g_b$ and the downstream frame poses be

$$
g_1,g_2,\ldots,g_{N_s}.
$$

`Frames2StrainCosseratMapping::apply` computes, for section $i$ of length
$\ell_i$,

$$
g_{i-1,i}=g_{i-1}^{-1}g_i,
$$

$$
q_i=\xi_i=
\frac{1}{\ell_i}
\log(g_{i-1,i})^\vee.
$$

For $i=1$, $g_{i-1}$ is the base state; for later sections it is the preceding
frame.  Thus the frames are not merely visual markers.  They are a redundant
but physically useful interaction representation of the PCS strain state.

An explicit base frame changes only the input layout.  It does not change the
definition of $\xi_i$.  A local base pose offset is first composed with the
base Rigid3d pose before the relative transform is formed.

### 17.2 Velocity Jacobian of `Frames2StrainCosseratMapping`

Let

$$
\Omega_i=\ell_i\xi_i.
$$

The code constructs an inverse $SE(3)$ differential, written below as
$T^{-1}(-\Omega_i)$ in the component's convention.  The body strain velocity
has the two-frame form

$$
\dot\xi_i=J_{i,a}\eta_a+J_{i,b}\eta_b,
$$

$$
J_{i,b}=
\frac{1}{\ell_i}T^{-1}(-\Omega_i),
$$

$$
J_{i,a}=
-\frac{1}{\ell_i}T^{-1}(-\Omega_i)
\operatorname{Ad}_{\exp(-\Omega_i)}.
$$

Here $\eta_a$ and $\eta_b$ are the left and right endpoint twists expressed
in their appropriate body frames.  The C++ implementation projects SOFA's
world `Rigid3d` velocities before applying these matrices.

For a section wrench $f_{\xi_i}$, `applyJT` applies the exact transpose of the
same local map:

$$
f_a\mathrel{+}=J_{i,a}^Tf_{\xi_i},
\qquad
f_b\mathrel{+}=J_{i,b}^Tf_{\xi_i}.
$$

This is the virtual-work identity

$$
f_{\xi_i}^T\dot\xi_i
=
f_a^T\eta_a+f_b^T\eta_b.
$$

It is why a SOFA mouse interaction on a valid frame can affect the shell.

### 17.3 Strain assembly layer

Each rod mapping produces a local vector

$$
q^{(a)}=
\begin{bmatrix}
\xi_{a,0}\\\vdots\\\xi_{a,N_s-1}
\end{bmatrix}.
$$

`StrainAssemblyMapping` forms the global force-field state by concatenation:

$$
q=
\begin{bmatrix}
q^{(0)}\\q^{(1)}\\\vdots\\q^{(N_r-1)}
\end{bmatrix}.
$$

Its position and velocity Jacobian is a block permutation/identity matrix,

$$
J_A=
\begin{bmatrix}I&0&\cdots\\0&I&\cdots\\\vdots\end{bmatrix},
$$

and its transpose only splits generalized force blocks back to their owning
rod.  It adds no physics and no approximation.

### 17.4 Surface mapping layer and its interaction consequences

`CylinderShellFrameMapping` samples a strip using the two neighboring frame
centerlines.  For an axial sample $a\in[0,1]$ and transverse sample
$\lambda\in[0,1]$, its displayed/collision position is

$$
p_0=(1-a)r_{0,k}+ar_{0,k+1},
$$

$$
p_1=(1-a)r_{1,k}+ar_{1,k+1},
$$

$$
p=(1-\lambda)p_0+\lambda p_1.
$$

Its `applyJ` maps frame velocities to point velocities, including the rigid
velocity of offset points.  Its `applyJT` distributes a point force back to the
four parent frame entries using the same interpolation weights and rigid moment
arms.  This is the appropriate mapping for a collision model that must return
contact forces to the rods.

`ShellGaussPointMapping` instead takes the shell strain state and reconstructs
positions from the shell kinematics.  At present it deliberately has

$$
J_{\rm ShellGauss}=0,
\qquad
J_{\rm ShellGauss}^T=0.
$$

It can be used for diagnostics or passive display, but it must not be the only
mapping under an interactive/collision `MechanicalObject`, because its child
forces cannot travel back to $q$.

## 18. Discrete Assembly in `ShellHookeLawForceField`

### 18.1 Gauss quadrature and indexing

For each strip $s$, axial section $k$, axial quadrature point $i$, and
transverse quadrature point $j$, define one Gauss point

$$
g=(s,k,i,j).
$$

The total energy is a sum over all these points.  A typical quadrature weight
has the form

$$
w_g=w_i^{(1)}w_j^{(2)}J_{s,k},
$$

where $J_{s,k}$ contains the section length measure and the reference strip
width.  The exact storage of the weight is an implementation detail, but every
elastic and inertial term uses the same point ordering and measure convention.

At a point the assembly performs the following operations:

```text
1. Read current rod PCS strains q[a][k].
2. Reconstruct left/right rod poses at the axial Gauss coordinate.
3. Interpolate the strip pose and evaluate Xi_g.
4. Subtract the cached reference Xi0_g.
5. Evaluate the material resultant S_g = H_g (Xi_g - Xi0_g).
6. Build B_g = d Xi_g / d q.
7. Accumulate energy, residual, and requested tangent blocks.
```

The reference value is never inferred from a generic flat plate formula.  It
is evaluated by the same discrete kinematics from the scene's rest state.  This
is why a cylinder or custom cross section can start with zero elastic force.

### 18.2 Residual sign in SOFA

Mathematically,

$$
r_{\rm int}=\frac{\partial E_{\rm int}}{\partial q}
=
\sum_gw_gB_g^TH_g(\Xi_g-\Xi_{0,g}).
$$

SOFA ForceFields write physical force, not the positive energy residual.
Therefore the component writes

$$
f_{\rm SOFA}^{\rm shell}=-r_{\rm int}.
$$

This explains the `vec6ToDerivSubtract(...)` calls in
`ShellHookeLawForceField::addForce`.  A positive displacement in an elastic
direction must produce a restoring SOFA force.

### 18.3 Tangent variants

The material tangent is

$$
K_{\rm mat}=\sum_gw_gB_g^TH_gB_g.
$$

For the full nonlinear energy residual, the exact Newton tangent would be

$$
K_{\rm exact}=K_{\rm mat}+K_{\rm geo},
$$

$$
K_{\rm geo}=
\sum_gw_g
\sum_{m=1}^{12}
\left[H_g(\Xi_g-\Xi_{0,g})\right]_m
\frac{\partial^2\Xi_{g,m}}{\partial q^2}.
$$

`addDForce` has the SOFA sign

$$
\delta f_{\rm SOFA}=-K\,\delta q.
$$

The `kFactorIncludingRayleighDamping(...)` supplied by SOFA multiplies this
contribution when it is inserted into an implicit integrator's linear system.
The flags mean:

| Data field | Meaning | Does not mean |
| --- | --- | --- |
| `useEnergyGradientResidual` | use $B^TH\Delta\Xi$ as the internal residual | that every second derivative is present |
| `useGeometricStiffness` | request the available zeta-based geometric contribution where supported | freezing the current geometry |
| `cacheTangentOnForce` | compute/cache a tangent when `addForce` already has the current state | changing the residual or material law |

The cache is a performance optimization.  It is invalidated when the input
state/configuration changes; it is not an initial-stiffness approximation.

### 18.4 Exact code path by SOFA callback

`ShellHookeLawForceField` exposes two interface styles because SOFA uses both
single-state and multi-vector visitors.

| Callback | Component action |
| --- | --- |
| `addForce` | validate $6N_rN_s$ strain entries, assemble/cache, write $-r_{\rm int}$, optionally write diagnostics |
| `addDForce` | recover or assemble the tangent, multiply it by `dx`, write $-K\,dx$ |
| `addKToMatrix` | make the stiffness available to the global implicit matrix assembly |
| `getPotentialEnergy` | evaluate $E_{\rm int}$ from the same Gauss-point energy density |
| `draw` | render an overlay only when `showForceFields` is enabled; it never modifies mechanics |

## 19. `CosseratMass`: Detailed Inertia and SOFA Calls

### 19.1 Area inertia and physical units

For a shell with density $\rho$ and thickness $t$, translational inertia per
area is $\rho t$.  The two in-plane director bending inertias are
$\rho t^3/12$.  The component uses

$$
\mathcal M_A=
\operatorname{diag}
\left(
I_\omega,I_\omega,\alpha_dI_\omega,
\rho t,\rho t,\rho t
\right)m_s,
$$

$$
I_\omega=\frac{\rho t^3}{12}.
$$

`drillingAlpha=\alpha_d` controls only the third angular inertia.  It is not a
replacement for a physical membrane or bending stiffness.  `massScale=m_s`
scales the entire area inertia and should normally be one unless a deliberate
model-scale conversion is required.

### 19.2 From rod DOFs to a Gauss-point velocity

For a virtual generalized increment $\delta q$ the shared PCS trace produces

$$
\zeta_g=Z_g\delta q.
$$

Replacing $\delta q$ by $\dot q$ gives the body velocity used by mass assembly:

$$
\eta_g=Z_g\dot q.
$$

This is not a velocity independently interpolated from a diagonal frame mass.
The `CosseratMass` code integrates the shell area velocity field through $Z_g$.
The `Rigid3d` frame velocities are needed by `Frames2StrainCosseratMapping` to
produce $\dot q$, but the shell inertia is still the $M(q)$ above.

### 19.3 SOFA mass API

| Callback | Mathematical operation |
| --- | --- |
| `addMDx` | $f\mathrel{+}=M(q)\,dx$ |
| `addMToMatrix` | add the current $M(q)$ block to SOFA's system matrix |
| `accFromF` | solve $M(q)a=f$ using LDLT for the strain state when this API is used |
| `getKineticEnergy` | return $\frac12\dot q^TM(q)\dot q$ |
| `addForce` | add $-c(q,\dot q)$ when convective inertia is enabled |
| `addDForce` | currently no convective-force tangent contribution |

The dense matrix used in the current shell implementation is physically dense
because a strain DOF changes every downstream pose on its rod and therefore can
affect many Gauss points.  It is not valid to silently treat this matrix as
diagonal without changing the model.

### 19.4 Rayleigh damping

SOFA's Rayleigh coefficients enter the linearized system through

$$
C_R=\alpha_M M+\alpha_KK.
$$

They do not directly alter the continuous stored energy $E_{\rm int}$ or the
kinetic energy $T$.  In the standard backward-Euler workflow, SOFA applies the
associated matrix factors while building the MBK system; the shell components
provide $M$ and $K$ to that process.

## 20. Loads, Gravity, Contact, and Interaction

### 20.1 Frame wrench versus shell-point wrench

A force or moment on a rod frame is a world-frame `Rigid3d` wrench.  It enters
the rod-frame mechanical state first.  Mapping transposes then yield

$$
f_{\rm frame}
\xrightarrow{J_{F\to\xi}^T}
f_{\rm rod\ strain}
\xrightarrow{J_A^T}
f_q.
$$

The `ShellPointWrenchForceField` instead constructs a generalized load from a
specified strip location.  Both methods must satisfy the same virtual-work
condition

$$
\delta W=f_q^T\delta q.
$$

They differ only in where the user specifies the load, not in the target shell
equilibrium equation.

### 20.2 Gravity through `ShellFrameGravityForceField`

This component is deliberately a **force-only** gravity representation:

$$
f_i=m_i g,
\qquad
\sum_i m_i=m_{\rm total}.
$$

`totalMass` and optional normalized `massWeights` decide the gravity load
distribution over selected frame indices.  It reads `root.gravity`, adds no
frame mass matrix, has zero `addDForce`, and has zero `addKToMatrix`.  Its
potential energy is

$$
V_g=-\sum_i m_i g^Tr_i.
$$

Therefore it is possible, and intentional, to use frame-based gravity while
using `CosseratMass` for all inertia.  This is not the same as attaching a
`UniformMass` to the frames.  The load distribution is an approximation to the
continuum gravity integral, so the frame weights should be chosen consistently
with the shell area represented by each frame.

### 20.3 Collision force route

For contact forces to affect the shell, use a collision surface under a mapping
with a nonzero transpose:

```text
collision point force
  -> CylinderShellFrameMapping::applyJT
  -> Rigid3d frame wrench
  -> Frames2StrainCosseratMapping::applyJT
  -> rod strain force
  -> StrainAssemblyMapping::applyJT
  -> shell generalized force
```

This is a mapping/constraint route; it is not a new term in
$E_{\rm int}$.  SOFA's collision response is solved after free motion, and its
constraint correction depends on the selected collision pipeline and solver.

`ShellGaussPointMapping` cannot currently be substituted into this chain,
because its transpose is empty.  It is safe for display only.

## 21. ForceField Overlay and Render Meshes

The colored shell shown when the SOFA `showForceFields` flag is enabled comes
from `ShellHookeLawForceField::draw`, not from the scene's `OglModel`.

For each display sample it evaluates either

$$
s_g=\|\Xi_g-\Xi_{0,g}\|,
$$

or

$$
s_g=\frac12(\Xi_g-\Xi_{0,g})^TH(\Xi_g-\Xi_{0,g}),
$$

according to `drawColorQuantity = strainNorm | energyDensity`.

PCS strain is discontinuous between axial sections.  Directly drawing one
constant color per section makes an artificial block pattern.  The overlay
therefore performs **display-only nodal recovery**:

$$
s_i^{\rm node}=
\frac12
\left(s_{i^-}+s_{i^+}\right)
$$

at an interior section interface, where $i^-$ and $i^+$ are the two one-sided
limits.  In section $k$, with local coordinate $a\in[0,1]$, the displayed
scalar is

$$
s_{\rm draw}(a)=(1-a)s_k^{\rm node}+a s_{k+1}^{\rm node}.
$$

This creates a visually continuous color field.  It does **not** modify
$\Xi$, $H$, $B$, $M$, $c$, force, tangent, or any Gauss-point value used by the
solver.  The optional display sampling counts only control render density.

The scene `OglModel`, collision mesh, and ForceField overlay are three separate
objects.  A smooth overlay never implies that the mechanical PCS strain is
high-order or that the collision mesh has been refined.

## 22. Practical Debugging and Quantitative Checks

### 22.1 Reference-state check

With no gravity or external load, evaluate the assembled values at the scene
rest state.  The expected results are

$$
\Delta\Xi_g=0,
\qquad
E_{\rm int}=0,
\qquad
r_{\rm int}=0
$$

to floating-point tolerance.  If a curved cylinder has nonzero rest energy,
the likely error is an inconsistent reference pose, seam orientation, or rest
strain layout, not a missing damping term.

### 22.2 Directional derivative check for the elastic residual

For a random normalized perturbation $d$, compare

$$
\frac{E(q+\varepsilon d)-E(q-\varepsilon d)}{2\varepsilon}
$$

with

$$
d^Tr_{\rm int}(q).
$$

The relative discrepancy should decrease with $\varepsilon$ until floating
point cancellation dominates.  This tests the residual against energy without
making any assertion about the approximate tangent.

For the tangent, compare

$$
\frac{r_{\rm int}(q+\varepsilon d)-r_{\rm int}(q-\varepsilon d)}{2\varepsilon}
$$

with $K d$.  A discrepancy in this second test can be expected when only the
material tangent is enabled; it measures the omitted geometric Hessian terms.

### 22.3 Momentum and gravity sanity checks

With internal forces only, the sum of mapped frame wrenches should have no
unexplained external resultant.  With `ShellFrameGravityForceField`, verify

$$
\sum_i f_i=m_{\rm total}g.
$$

If frame gravity and shell inertia give qualitatively different oscillations,
do not conclude that `CosseratMass` has been replaced.  Check the gravity
weights, boundary conditions, damping, and the fact that the gravity load is a
frame quadrature approximation whereas $M(q)$ is a shell Gauss integral.

### 22.4 What a stable implicit step proves

A scene that runs without divergence proves only that the selected time step,
damping, linear solver, and current linearization are numerically compatible.
It does not prove that:

* the reaction force is correct,
* the tangent is a full Newton Hessian,
* the collision mesh feeds forces through a nonzero transpose mapping, or
* a frame visual coincides with a Gauss-point shell state.

These properties require the separate checks above.
