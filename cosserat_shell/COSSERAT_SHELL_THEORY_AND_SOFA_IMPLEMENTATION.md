# Rod-Family Cosserat Shell: Theory and SOFA Implementation

This document is the canonical mathematical and implementation reference for
the Cosserat shell distributed with this plugin. It describes the formulation
implemented in `ShellHookeLawForceField`, `CosseratMass`, and
`ShellFrameMapping`. Scene-level usage is documented separately in
[Python Scene API and SOFA Assembly](doc/PYTHON_SCENE_API.md), while executable
checks are listed in [SOFA Testing and Reproducibility](doc/SOFA_TESTING.md).

## 1. Scope and assumptions

The model is a rod-family reduction of a six-parameter Cosserat shell. The
middle surface carries a position and an independent director rotation,

$$
r(X^1,X^2,t)\in\mathbb R^3,
\qquad
R(X^1,X^2,t)\in SO(3),
$$

collected into

$$
g(X^1,X^2,t)=
\begin{bmatrix}
R&r\\
0&1
\end{bmatrix}\in SE(3).
$$

The implementation supports finite translations and rotations. The supplied
constitutive law is linear in the shell strain relative to the reference
configuration. It is therefore a geometrically nonlinear, materially linear
model, not a hyperelastic or viscoelastic material model.

The current implementation assumes:

1. corresponding normalized stations on neighboring rods describe the same
   transverse material line;
2. the reference surface is regular at every integration point;
3. neighboring rods preserve their material ordering and do not cross in the
   reference configuration;
4. relative rotations remain away from the branch singularity of the
   principal $SO(3)$ logarithm at $\pi$;
5. the constitutive response is isotropic in the local orthonormal material
   plane unless a strip-specific material extension is provided.

## 2. Rod strain coordinates

Rod $a$ is divided into $N_s$ piecewise-constant-strain sections. In section
$k$, its body strain is

$$
\xi_{a,k}=
\begin{bmatrix}
\kappa_{a,k}\\
\Gamma_{a,k}
\end{bmatrix}\in\mathbb R^6.
$$

With section coordinate $s\in[0,L_{a,k}]$, the pose is reconstructed exactly
for constant strain:

$$
g_a(s_k+s)=g_{a,k}\exp\!\left(s\widehat\xi_{a,k}\right),
$$

$$
g_{a,k+1}=g_{a,k}\exp\!\left(L_{a,k}\widehat\xi_{a,k}\right).
$$

All rod section strains are assembled into the shell generalized coordinate
$q$. PCS is the active discretization in the current scenes. The formulation
can accommodate another axial strain basis, but such a basis must provide the
same pose, velocity-Jacobian, and variation interfaces.

## 3. Material correspondence for unequal rod lengths

Using one dimensional arc-length coordinate on two rods of different lengths
causes either mismatched material stations or extrapolation beyond the shorter
rod. The shell instead uses a common normalized coordinate

$$
u\in[0,1],
\qquad
s_a(u)=uL_a,
\qquad
s_b(u)=uL_b.
$$

Consequently, the body derivative with respect to $u$ is

$$
\eta_a^u
=
\left(g_a^{-1}\frac{\partial g_a}{\partial u}\right)^\vee
=L_a\xi_a,
$$

and similarly $\eta_b^u=L_b\xi_b$. The general form is

$$
s_a=\phi_a(u),
\qquad
\eta_a^u=\phi_a'(u)\xi_a.
$$

The present implementation uses the linear correspondence
$\phi_a(u)=uL_a$. This is appropriate when equal normalized frame indices are
intended to represent equal material fractions from base to tip.

## 4. Analytical transverse $SE(3)$ reconstruction

At a fixed $u$, define the relative pose and its logarithm by

$$
\Delta g=g_a^{-1}g_b,
\qquad
\chi=\log(\Delta g)^\vee.
$$

The complete strip pose is

$$
\boxed{
g(u,\lambda)
=g_a(u)\exp\!\left(\lambda\widehat\chi(u)\right),
\qquad \lambda\in[0,1].
}
$$

This interpolation recovers both bounding rods and treats translation and
rotation as one group-valued configuration. No affine translation branch or
finite-difference derivative is used.

The right-trivialized derivative of the relative logarithm is

$$
\boxed{
\chi_{,u}
=
\left(J_r^{SE(3)}(\chi)\right)^{-1}
\left(
\eta_b^u-
\operatorname{Ad}_{\Delta g^{-1}}\eta_a^u
\right).
}
$$

Direct differentiation of the strip pose gives the two parameter-coordinate
shell strains

$$
\boxed{
\xi_u
=
\operatorname{Ad}_{\exp(-\lambda\widehat\chi)}\eta_a^u
+J_r^{SE(3)}(\lambda\chi)\lambda\chi_{,u},
}
$$

$$
\boxed{\xi_\lambda=\chi.}
$$

These expressions are analytical consequences of the selected $SE(3)$
surface reconstruction.

## 5. Reference metric and material directions

The coordinates $(u,\lambda)$ are dimensionless and are generally neither
orthogonal nor isometric for tapered, skewed, curved, or unequal-length rod
families. The reference world-space tangents are

$$
A_u=R_0(\xi_{u,0})_v,
\qquad
A_\lambda=R_0(\xi_{\lambda,0})_v,
$$

where $(\cdot)_v$ denotes the translational part of an $se(3)$ vector. Define
an orthonormal reference material frame by

$$
t_1=\frac{A_u}{\|A_u\|},
\qquad
n_0=\frac{A_u\times A_\lambda}{\|A_u\times A_\lambda\|},
\qquad
t_2=n_0\times t_1.
$$

The coordinate matrix is

$$
C_0=
\begin{bmatrix}
A_u\cdot t_1&A_\lambda\cdot t_1\\
A_u\cdot t_2&A_\lambda\cdot t_2
\end{bmatrix},
$$

and satisfies

$$
a_0=C_0^TC_0,
$$

where $a_0$ is the reference first fundamental form. The physical material
components are

$$
\boxed{
\begin{bmatrix}\xi_1&\xi_2\end{bmatrix}
=
\begin{bmatrix}\xi_u&\xi_\lambda\end{bmatrix}C_0^{-1}.
}
$$

For the stacked 12-vector, define

$$
\Xi_m=T_g\Xi_p,
\qquad
T_g=C_0^{-T}\otimes I_6.
$$

The reference area Jacobian is

$$
\boxed{J_{0,g}=\|A_u\times A_\lambda\|.}
$$

For a uniform PCS partition and a $2\times2$ Gauss rule, the stored point
weight is

$$
\boxed{w_g=\frac{J_{0,g}}{4N_s}.}
$$

Both $T_g$ and $J_{0,g}$ are evaluated from the reference configuration and
remain fixed during a total-Lagrangian simulation.

## 6. Constitutive matrix on irregular patches

The matrix $H$ is a material tensor expressed in the local orthonormal
material directions. It depends on material and thickness parameters, not on
element skewness:

$$
H=H(E,\nu,t,\alpha_s,\alpha_d).
$$

Geometry enters by transforming strain and area. Equivalently, the effective
constitutive matrix in parameter coordinates is

$$
\boxed{H_g^{\mathrm{param}}=T_g^THT_g.}
$$

The implementation applies $T_g$ to both $\Xi$ and its Jacobian and therefore
must not transform $H$ a second time. Doing so would count the metric twice.
For anisotropic materials, the material directions and a possibly
Gauss-point-dependent material matrix must additionally be supplied.

## 7. Elastic energy, internal force, and tangent

The reference strain is computed with the same reconstruction and metric:

$$
\Delta\Xi_g(q)=\Xi_g(q)-\Xi_{0,g},
\qquad
\Delta\Xi_g(q_0)=0.
$$

The elastic energy is

$$
\boxed{
E(q)=\frac12\sum_gw_g
\Delta\Xi_g^TH\Delta\Xi_g.
}
$$

With

$$
B_g(q)=\frac{\partial\Xi_g}{\partial q},
$$

the positive internal residual and SOFA internal force are

$$
r_{\mathrm{int}}(q)
=\sum_gw_gB_g^TH\Delta\Xi_g,
$$

$$
f_{\mathrm{int}}(q)=-r_{\mathrm{int}}(q).
$$

`addForce()` evaluates this energy-consistent residual analytically. The
currently assembled tangent is

$$
\boxed{
K_{\mathrm{mat}}(q)=\sum_gw_gB_g(q)^THB_g(q).
}
$$

It is updated at the current configuration; it is not a frozen reference
stiffness. It does not include the second strain derivative

$$
K_{\mathrm{geo}}
=\sum_gw_g\sum_i
\left(H\Delta\Xi_g\right)_i
\frac{\partial^2\Xi_{g,i}}{\partial q^2}.
$$

Thus `addDForce()` and `addKToMatrix()` use a current material tangent rather
than the complete Hessian. This is a documented solver approximation and is
separate from the reference-metric correction.

## 8. Kinetic energy and configuration-dependent mass

Let the Gauss-point body velocity be

$$
\eta_g=Z_g(q)\dot q.
$$

With the shell area inertia $\mathcal M_A$, the kinetic energy is

$$
T(q,\dot q)
=\frac12\sum_gw_g\eta_g^T\mathcal M_A\eta_g,
$$

which gives

$$
\boxed{
M(q)=\sum_gw_gZ_g^T\mathcal M_AZ_g.
}
$$

The mass uses the same reference weights $w_g$ as the elastic energy. It is
configuration dependent through $Z_g(q)$ and is not frozen or diagonally
lumped.

The convective inertia contains both the change of the kinematic Jacobian and
the body-frame coadjoint term:

$$
c_Z
=\sum_gw_gZ_g^T\mathcal M_A\dot Z_g\dot q,
$$

$$
c_{\mathrm{ad}}
=-\sum_gw_gZ_g^T
\operatorname{ad}_{\eta_g}^T\mathcal M_A\eta_g.
$$

The reduced dynamics are

$$
\boxed{
M(q)\ddot q+c_Z(q,\dot q)+c_{\mathrm{ad}}(q,\dot q)
+d(q,\dot q)+r_{\mathrm{int}}(q)=Q_{\mathrm{ext}}.
}
$$

## 9. Consistent gravity

For world gravity $g_w$, the body-frame acceleration at a Gauss point is

$$
a_g^b=
\begin{bmatrix}
0\\R_g^Tg_w
\end{bmatrix}.
$$

The consistent generalized gravity is

$$
\boxed{
Q_g(q)=\sum_gw_gZ_g(q)^T\mathcal M_Aa_g^b.
}
$$

It uses the same $Z_g$, area inertia, and reference quadrature as the mass.
Scene authors must not add an independent frame `UniformMass` gravity for the
same shell material when consistent shell gravity is enabled.

## 10. Frame, visual, load, and collision mappings

The mechanical chain is

```text
Rigid frame states
    -> Frames2StrainCosseratMapping
rod strain states
    -> StrainAssemblyMapping
shell generalized strain q
    -> ShellHookeLawForceField and CosseratMass
```

`ShellFrameMapping` reconstructs world-space surface points from the rod frame
states for visualization, picking, and collision. It does not create an
independent deformable body.

For a mapped point position $p_c(q)$,

$$
\delta p_c=J_c(q)\delta q.
$$

World-space forces and contact reactions are transferred by the transpose
mapping,

$$
\boxed{Q_c=J_c^Tf_c,}
$$

which preserves virtual work:

$$
\boxed{
\delta q^TQ_c=\delta p_c^Tf_c.
}
$$

The collision mapping uses the same analytical surface reconstruction as the
visual mapping. Open shells connect adjacent rods only; closed shells also
connect the last rod to the first. Collision topology refinement changes the
contact discretization but does not add mechanical shell degrees of freedom.

## 11. SOFA implicit time step

SOFA's Euler implicit solver performs one linearization at the current state
for each time step. In the usual notation, the assembled increment system has
the form

$$
\boxed{
\left(M+hB+h^2K\right)\Delta v
=h\left(f_{\mathrm{ext}}-f_{\mathrm{int}}\right)-h^2Kv_n,
}
$$

subject to SOFA's sign conventions for force derivatives and Rayleigh terms.
The shell contributes its force through `addForce()`, its stiffness action
through `addDForce()` or `addKToMatrix()`, and its mass and convective terms
through `CosseratMass`.

This is not a fully converged Newton solve inside each time step. Large time
steps or large within-step configuration changes can therefore produce
linearization error even when the underlying force residual is energy
consistent.

## 12. Implementation map

| Mathematical responsibility | Main implementation |
|---|---|
| $SE(3)$ operations and rod reconstruction | `src/Cosserat/utils/ShellKinematics.h` |
| Reference metric $T_g,J_{0,g}$ | `src/Cosserat/utils/ShellAssemblyCommon.h` |
| Material matrix $H$ | `src/Cosserat/utils/ShellConstitutive.h` |
| Shell energy and residual assembly | `ShellHookeLawForceFieldAssembly.inl` |
| Analytical strain Jacobian $B_g$ | `ShellHookeLawForceFieldKinematics.inl` |
| Material tangent | `ShellHookeLawForceFieldTangent.inl` |
| Mass, convective inertia, gravity | `src/Cosserat/mass/CosseratMass*.inl` |
| Surface and collision mapping | `src/Cosserat/mapping/ShellFrameMapping.*` |

## 13. Validation

The focused automated checks include:

- plugin loading and component registration;
- open and closed shell indexing;
- `ShellFrameMapping::applyJ` consistency;
- `applyJ`/`applyJT` virtual-work consistency;
- $SE(3)$ exponential/logarithm consistency;
- reference zero energy and zero residual for unequal rod lengths;
- finite-difference energy-gradient agreement in a deformed unequal-rod state;
- reference material-tangent agreement;
- mass, convective inertia, and consistent-gravity regression values;
- representative plate, cylinder, and custom shell scenes.

The unequal-rod regression is intentionally deformed before checking the
energy derivative. The complete residual Hessian is not asserted away from the
reference state because the implemented tangent deliberately omits
$K_{\mathrm{geo}}$.

## 14. Known limitations

- PCS produces section-wise constant axial strain and corresponding derivative
  discontinuities at section boundaries.
- The linear normalized correspondence $s_a=uL_a$ must match the intended
  material layout. A nonuniform physical correspondence requires
  $s_a=\phi_a(u)$.
- The supplied constitutive model does not include hyperelasticity,
  viscoelasticity, plasticity, or hysteresis.
- Cable-guide friction, fluid loading, and quantitative self-contact
  validation are outside the current model.
- The implicit solver uses one current-state linearization per step, and the
  shell tangent does not include the complete geometric Hessian.

