





# Cosserat Shell Theory and SOFA Implementation

This document collects the equations and implementation notes for the
rod-based Cosserat shell. The shell uses frame-based rod states, analytical
SE(3) interpolation, Gauss-point shell energy, configuration-dependent mass,
and SOFA implicit integration.

## How to use this document

This file is the theory and implementation reference. For writing or modifying
Python scenes, read [Python Scene API and SOFA Assembly](doc/PYTHON_SCENE_API.md).
For executable scene checks and benchmark commands, read
[SOFA Testing and Reproducibility](doc/SOFA_TESTING.md). The benchmark figures and
scene-to-result mapping are indexed in [Benchmark Validation](doc/BENCHMARK_VALIDATION.md).

The implementation order is:

1. define the reference rod geometry and material parameters;
2. create Rigid3d base/frame states;
3. map neighboring frames to PCS strain with
   Frames2StrainCosseratMapping;
4. assemble all rod strains into the shell Vec6d state;
5. attach ShellHookeLawForceField and CosseratMass to that state;
6. map the shell to visual/collision points;
7. let SOFA EulerImplicitSolver assemble and solve the current time-step system.

This order is also the order used by the tested tutorial scenes. A mapped visual
or collision state is not an additional deformable body and must not receive an
independent UniformMass or shell forcefield.

The localized prose previously stored in this file has been removed. Equations,
code excerpts, and implementation records are retained below.

```python
MASS = MassParameters(
    density=1.0,
    thickness=0.01,
    drilling_alpha=1.0,
    cylinder_scale=80.0,
    plate_scale=1.0,
    consistent_shell_gravity=True,  # options: True = shell Gauss gravity; False = disabled
)

MATERIAL = MaterialParameters(
    cylinder_young_modulus=2.0e5,
    plate_young_modulus=2.0e5,
    poisson_ratio=0.3,
    thickness=0.01,
    shear_correction=5.0 / 6.0,
    drilling_correction=0.7,
    constitutive_model="six_parameter",  # options: "six_parameter", "legacy"
)
```



| ----------------- | ----------------------------------- | ----------------------------------------------- |


$$
E(q)=\frac12\sum_g w_g\,\Delta\Xi_g(q)^T H\,\Delta\Xi_g(q).
$$




| -------------------------------- | --------------------------------------------------------------------------------------------------------------------- |


$$
f_g(q)=
\sum_{g}
w_g\,Z_g(q)^T\mathcal M_A
\begin{bmatrix}
0\\R_g(q)^Tg
\end{bmatrix},
$$


$$
M(q)=\sum_g w_g\,Z_g(q)^T\mathcal M_AZ_g(q).
$$



```python
MASS = MassParameters(
    # ...
    consistent_frame_gravity=True,
    consistent_shell_gravity=False,
)
```



```python
DYNAMICS = DynamicsParameters(
    # ...
    gravity=(0.0, 0.0, -9.81),
)

root.gravity = DYNAMICS.gravity
```


```python
gravity=(0.0, 0.0, 0.0)
```




```python
SHELL_CONSTITUTIVE_MODEL = "six_parameter"  # options: "six_parameter", "legacy"
SHELL_CONSISTENT_GRAVITY = True  # options: True = shell Gauss gravity; False = disabled
```


```python
constitutiveModel=SHELL_CONSTITUTIVE_MODEL
enableConsistentGravity=SHELL_CONSISTENT_GRAVITY
```





$$
\eta_{k+1}
=
\operatorname{Ad}_{\exp(-L_k\widehat\xi_k)}\eta_k
+L_kJ_r^{SE(3)}(L_k\xi_k)\dot\xi_k.
$$


$$
A_k=\operatorname{Ad}_{\exp(-L_k\widehat\xi_k)},
\qquad
B_k=L_kJ_r^{SE(3)}(L_k\xi_k),
$$


$$
\dot\eta_{k+1}
=A_k\dot\eta_k+\dot A_k\eta_k+\dot B_k\dot\xi_k,
$$

$$
\dot A_k=-\operatorname{ad}_{B_k\dot\xi_k}A_k,
\qquad
\dot B_k=L_k\,D J_r^{SE(3)}[L_k\dot\xi_k].
$$



$$
A_k=\operatorname{Ad}_{\exp(-L_k\widehat\xi_k)},\qquad
B_k=L_kJ_r^{SE(3)}(L_k\xi_k),
$$


$$
\eta_{k+1}=A_k\eta_k+B_k\dot\xi_k.
$$


$$
\dot\eta_{k+1}=A_k\dot\eta_k+\dot A_k\eta_k+\dot B_k\dot\xi_k,
$$



```text
example/Example_inertia_modes_comparison.py
```


```sh
build/bin/runSofa external/Cosserat/cosserat_shell/example/Example_inertia_modes_comparison.py
```


```text
/tmp/cosserat_inertia_modes.csv
```




$$
\Omega=[0,L]\times[0,W],
$$


$$
g(X^1,X^2)=
\begin{bmatrix}
R(X^1,X^2) & r(X^1,X^2)\\
0 & 1
\end{bmatrix}.
$$



$$
\xi_\alpha=
\left(g^{-1}\partial_\alpha g\right)^\vee
=
\begin{bmatrix}
\kappa_\alpha\\\Gamma_\alpha
\end{bmatrix}\in\mathbb{R}^6,
\qquad \alpha\in\{1,2\}.
$$


$$
\Xi=
\begin{bmatrix}\xi_1\\\xi_2\end{bmatrix}
=
\begin{bmatrix}
\kappa_1\\\Gamma_1\\\kappa_2\\\Gamma_2
\end{bmatrix}\in\mathbb{R}^{12}.
$$


$$
\xi=\begin{bmatrix}\omega\\v\end{bmatrix},\qquad
\operatorname{ad}_{\xi}=
\begin{bmatrix}
\widehat\omega&0\\
\widehat v&\widehat\omega
\end{bmatrix}.
$$




$$
q_{a,k}=\xi_{a,k}=
\begin{bmatrix}\kappa_{a,k}\\\Gamma_{a,k}\end{bmatrix}
\in\mathbb{R}^6.
$$


$$
q=
\begin{bmatrix}
q_{0,0}&\cdots&q_{0,N_s-1}&q_{1,0}&\cdots&q_{N_r-1,N_s-1}
\end{bmatrix}^T.
$$


$$
n_q=6N_rN_s.
$$


$$
g_a(x_k+s)=g_{a,k}\exp\!\left(s\widehat\xi_{a,k}\right),
$$

$$
g_{a,k+1}=g_{a,k}\exp\!\left(L_{a,k}\widehat\xi_{a,k}\right).
$$





$$
(a_0,a_1)=(N_r-1,0)
$$



$$
g_0=(R_0,r_0),\qquad g_1=(R_1,r_1).
$$


$$
r_\lambda=(1-\lambda)r_0+\lambda r_1.
$$


$$
C=R_0^TR_1,\qquad \theta=\log C,
$$

$$
S_\lambda=\exp(\lambda\widehat\theta),\qquad
R_\lambda=R_0S_\lambda.
$$


$$
g_\lambda=
\begin{bmatrix}R_\lambda&r_\lambda\\0&1\end{bmatrix}.
$$






$$
\kappa_2=\frac{\theta}{h},
$$

$$
\Gamma_2=R_\lambda^T\frac{r_1-r_0}{h}.
$$


$$
\theta_{,1}=J_r(\theta)^{-1}
\left(\kappa_1^r-C^T\kappa_0\right),
$$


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


$$
\Delta\Xi_g(q)=\Xi_g(q)-\Xi_{0,g},
\qquad
\Delta\Xi_g(q_0)=0.
$$



$$
E_{\mathrm{int}}(q)=
\frac12\sum_g w_g\,
\Delta\Xi_g(q)^T H\,\Delta\Xi_g(q),
$$



$$
H=M_m^TK_mM_m+M_b^TK_bM_b+M_s^TK_sM_s+M_d^TK_dM_d.
$$


$$
G=\frac{E}{2(1+\nu)},\qquad
C=\frac{Et}{1-\nu^2},\qquad
D=\frac{Et^3}{12(1-\nu^2)}.
$$


$$
K_m=C\,\operatorname{diag}\left(1,1,\frac{1-\nu}{2},
\alpha_t\frac{1-\nu}{2}\right),
$$

$$
K_b=D\,\operatorname{diag}\left(1,1,\frac{1-\nu}{2},
\alpha_t\frac{1-\nu}{2}\right),
$$


$$
(K_m)_{12}=(K_m)_{21}=C\nu,
\qquad
(K_b)_{12}=(K_b)_{21}=D\nu.
$$


$$
K_s=\alpha_sGtI_2,
\qquad
K_d=\alpha_tD(1-\nu)I_2.
$$


```python
constitutiveModel="six_parameter"
```


$$
K_s=\alpha_sC(1-\nu)I_2=2\alpha_sGtI_2,
$$

$$
K_m^{44}=C\frac{1-\nu}{2},
\qquad
K_b^{44}=D\frac{1-\nu}{2},
$$

$$
K_d=\alpha_tD(1-\nu)I_2.
$$





$$
\zeta=(g^{-1}\delta g)^\vee.
$$


$$
\partial_1\zeta=\delta\xi-\operatorname{ad}_{\xi}\zeta.
$$


$$
\zeta(s)=Z(s)\,\delta q,
\qquad
Z(s)=Z(0)\operatorname{Ad}_{\exp(-s\widehat\xi)}^{T}
       +\text{section-local }J_r^{SE(3)}\text{ contribution}.
$$


$$
\eta_g=Z_g(q)\dot q,
$$


$$
\delta\Xi_g=B_g\,\delta q.
$$




$$
S_g=H\Delta\Xi_g.
$$


$$
f_{\mathrm{int}}(q)=
\frac{\partial E_{\mathrm{int}}}{\partial q}
=\sum_gw_gB_g^TS_g.
$$


$$
K_{\mathrm{mat}}=
\sum_gw_gB_g^THB_g.
$$


$$
K_{\mathrm{geo}}=
\sum_gw_g\sum_{i=1}^{12}
S_{g,i}\frac{\partial^2\Xi_{g,i}}{\partial q^2}.
$$





$$
\eta=(g^{-1}\dot g)^\vee=Z(q)\dot q.
$$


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



$$
T(q,\dot q)=\frac12\int_\Omega\eta^T\mathcal M_A\eta\,dA,
$$

$$
M(q)=\sum_gw_gZ_g^T\mathcal M_AZ_g.
$$


$$
c(q,\dot q)=
\sum_gw_gZ_g^T
\left[
\mathcal M_A\dot Z_g\dot q
-\operatorname{ad}_{\eta_g}^T\mathcal M_A\eta_g
\right].
$$


$$
\boxed{
M(q)\ddot q+c(q,\dot q)+f_{\mathrm{int}}(q)
=f_{\mathrm{ext}}.
}
$$






```text
Rigid3d frames -> Frames2StrainCosseratMapping
             -> rod strain -> StrainAssemblyMapping -> shell q.
```


$$
\delta W=f_{\mathrm{frame}}^T\delta x_{\mathrm{frame}}
=f_q^T\delta q,
$$


$$
f_{\mathrm{parent}}=J^Tf_{\mathrm{child}}.
$$



$$
f_{g,i}=m_i g.
$$

$$
a_{g,b}^{(g)}=
\begin{bmatrix}
0\\
R_g^Tg
\end{bmatrix},
\qquad
f_g(q)=\sum_g w_g\zeta_g(q)\mathcal M_Aa_{g,b}^{(g)}.
$$


## 10. Base state


$$
\zeta_a(0)=0.
$$


$$
R(q)=\frac{\partial E(q,G^0)}{\partial q},
\qquad
M(q)=\sum_g w_g Z_g(q)^T\mathcal M_AZ_g(q).
$$


$$
g_a(X^1)=G_aF_a(X^1;q_a).
$$


$$
\zeta_g=Z_g\,\delta q+J_{G,g}\,\beta,
\qquad
\eta_g=Z_g\dot q+J_{G,g}\nu_G.
$$


$$
R_Q=
\begin{bmatrix}R_G\\R_q\end{bmatrix}
=
\sum_g w_g
\begin{bmatrix}J_{G,g}^T\\Z_g^T\end{bmatrix}
S_g,
$$

$$
M_Q=
\sum_g w_g
\begin{bmatrix}J_{G,g}^T\\Z_g^T\end{bmatrix}
\mathcal M_A
\begin{bmatrix}J_{G,g}&Z_g\end{bmatrix}.
$$


```text
useBaseFrameStatesInAssembly = true
baseFrameStatesAreIndependent = true
assembleBaseFrameForces / assembleBaseFrameMass = true
```





$$
c_a(Q)=
\begin{bmatrix}
r_a(L)-r_a^0(L)\\
\log\!\left(R_a(L)R_a^0(L)^T\right)
\end{bmatrix}.
$$


$$
J_{c,a}=\frac{\partial c_a}{\partial Q}.
$$


$$
M_Q\ddot Q+C_Q(Q,\dot Q)+R_Q(Q)=F_{\mathrm{ext}}+J_c^T\lambda,
\qquad c(Q)=0.
$$


$$
J_c\,\delta Q=0,
$$






```text
global Vec6d shell state q + independent Rigid3d bases G_a
  -> Strain2RigidCosseratMapping (physical PCS mode)
mapped Rigid3d rod frames
  -> ShellFrameMapping -> collision / sampled surface

global Vec6d shell state q
  -> ShellHookeLawForceField
  -> CosseratMass

global Vec6d shell state q
  -> ShellGaussPointMapping -> diagnostic sampled surface only
```



| ------------------------------ | ------------------------ | ------------------------------------------------------------------- |








$$
B=\alpha_M M+\alpha_KK
$$



```text
src/Cosserat/utils/ShellKinematics.h
src/Cosserat/utils/ShellConstitutive.h
src/Cosserat/utils/ShellSO3Differential.h
src/Cosserat/utils/ShellAssemblyCommon.h

src/Cosserat/forcefield/standard/ShellHookeLawForceField*.inl
src/Cosserat/mass/CosseratMass*.inl
src/Cosserat/forcefield/standard/ShellFrameGravityForceField.cpp
src/Cosserat/forcefield/standard/ShellPointWrenchForceField.cpp
src/Cosserat/mapping/ShellGaussPointMapping.inl
```









$$
\eta=(g^{-1}\dot g)^\vee,
\qquad
\zeta=(g^{-1}\delta g)^\vee.
$$


$$
\eta=
\begin{bmatrix}\omega\\v\end{bmatrix},
\qquad
\zeta=
\begin{bmatrix}\delta\theta\\\delta u\end{bmatrix}.
$$


$$
\xi_\alpha=(g^{-1}\partial_\alpha g)^\vee,
\qquad \alpha=1,2.
$$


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


$$
\partial_1\zeta
=
\delta\xi_1-
\operatorname{ad}_{\xi_1}\zeta.
$$




$$
S=H(\Xi-\Xi_0)
=
\begin{bmatrix}S_1\\S_2\end{bmatrix},
\qquad S_\alpha\in\mathbb{R}^6.
$$


$$
\delta E_{\rm int}
=
\int_\Omega
S_1^T\delta\xi_1+S_2^T\delta\xi_2\,dA.
$$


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


$$
f_{\rm int}^{\rm cont}
=
\sum_{\alpha=1}^2
\left(
-\partial_\alpha S_\alpha+
\operatorname{ad}_{\xi_\alpha}^T S_\alpha
\right).
$$




$$
T=
\frac12\int_\Omega \eta^T\mathcal M_A\eta\,dA.
$$


$$
\dot\mu-
\operatorname{ad}_\eta^T\mu.
$$



$$
\dot\eta=Z(q)\ddot q+\dot Z(q,\dot q)\dot q.
$$


$$
M(q)\ddot q+c(q,\dot q)+f_{\rm int}(q)=f_{\rm ext},
$$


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





$$
\frac{\partial c}{\partial q}\delta q+
\frac{\partial c}{\partial\dot q}\delta\dot q.
$$






$$
g_1,g_2,\ldots,g_{N_s}.
$$


$$
g_{i-1,i}=g_{i-1}^{-1}g_i,
$$

$$
q_i=\xi_i=
\frac{1}{\ell_i}
\log(g_{i-1,i})^\vee.
$$





$$
\Omega_i=\ell_i\xi_i.
$$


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



$$
f_a\mathrel{+}=J_{i,a}^Tf_{\xi_i},
$$

$$
f_b\mathrel{+}=J_{i,b}^Tf_{\xi_i}.
$$


$$
f_{\xi_i}^T\dot\xi_i
=
f_a^T\eta_a+f_b^T\eta_b.
$$




$$
q^{(a)}=
\begin{bmatrix}
\xi_{a,0}\\\vdots\\\xi_{a,N_s-1}
\end{bmatrix}.
$$


$$
q=
\begin{bmatrix}
q^{(0)}\\q^{(1)}\\\vdots\\q^{(N_r-1)}
\end{bmatrix}.
$$


$$
J_A=
\begin{bmatrix}I&0&\cdots\\0&I&\cdots\\\vdots\end{bmatrix},
$$




$$
p_0=(1-a)r_{0,k}+ar_{0,k+1},
$$

$$
p_1=(1-a)r_{1,k}+ar_{1,k+1},
$$

$$
p=(1-\lambda)p_0+\lambda p_1.
$$



$$
J_{\rm ShellGauss}=0,
\qquad
J_{\rm ShellGauss}^T=0.
$$





$$
g=(s,k,i,j).
$$


$$
w_g=w_i^{(1)}w_j^{(2)}J_{s,k},
$$



```text
```




$$
r_{\rm int}=\frac{\partial E_{\rm int}}{\partial q}
=
\sum_gw_gB_g^TH_g(\Xi_g-\Xi_{0,g}).
$$


$$
f_{\rm SOFA}^{\rm shell}=-r_{\rm int}.
$$




$$
K_{\rm mat}=\sum_gw_gB_g^TH_gB_g.
$$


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


$$
\delta f_{\rm SOFA}=-K\,\delta q.
$$



| --------------------- | ------------------------------------------------ | ------------------------ |





| -------------------- | ------------------------------------------------------------------------------ |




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




$$
\zeta_g=Z_g\delta q.
$$


$$
\eta_g=Z_g\dot q.
$$


### 19.3 SOFA mass API


| ------------------ | ------------------------------------------ |
| `addMDx`           | $f\mathrel{+}=M(q)\,dx$                    |




$$
C_R=\alpha_M M+\alpha_KK
$$





$$
f_{\rm frame}
\xrightarrow{J_{F\to\xi}^T}
f_{\rm rod\ strain}
\xrightarrow{J_A^T}
f_q.
$$


$$
\delta W=f_q^T\delta q.
$$




$$
f_i=m_i g,
\qquad
\sum_i m_i=m_{\rm total}.
$$


$$
V_g=-\sum_i m_i g^Tr_i.
$$




```python
enableConsistentGravity=True
```


$$
a_{g,b}=\begin{bmatrix}0&R_g^Tg\end{bmatrix}^T,
$$


$$
f_g=\sum_gw_g\zeta_g\mathcal M_Aa_{g,b}.
$$




```text
collision point force
  -> ShellFrameMapping::applyJT
  -> Rigid3d frame wrench
  -> Frames2StrainCosseratMapping::applyJT
  -> rod strain force
  -> StrainAssemblyMapping::applyJT
  -> shell generalized force
```






$$
s_g=\|\Xi_g-\Xi_{0,g}\|,
$$


$$
s_g=\frac12(\Xi_g-\Xi_{0,g})^TH(\Xi_g-\Xi_{0,g}).
$$


$$
s_i^{\rm node}=
\frac12
\left(s_{i^-}+s_{i^+}\right)
$$


$$
s_{\rm draw}(a)=(1-a)s_k^{\rm node}+a s_{k+1}^{\rm node}.
$$






$$
\Delta\Xi_g=0,
\qquad
E_{\rm int}=0,
\qquad
r_{\rm int}=0
$$




$$
\frac{E(q+\varepsilon d)-E(q-\varepsilon d)}{2\varepsilon}
$$


$$
d^Tr_{\rm int}(q).
$$



$$
\frac{r_{\rm int}(q+\varepsilon d)-r_{\rm int}(q-\varepsilon d)}{2\varepsilon}
$$




$$
\sum_i f_i=m_{\rm total}g.
$$














```text
Rigid3d FramesMO
  -> Frames2StrainCosseratMapping
  -> rod Vec6d strain
  -> StrainAssemblyMapping
  -> shell Vec6d q
  -> ShellHookeLawForceField + CosseratMass
```


```text
Rigid3d FramesMO
  -> ShellFrameMapping
  -> Vec3d sampled surface points
  -> MeshTopology + TriangleCollisionModel
```




$$
x\in[0,L],\qquad \lambda\in[0,1]
$$



$$
x=X_k+\alpha L_k,
\qquad 0\leq\alpha\leq1.
$$


$$
g_{a,k},\quad g_{a,k+1},\quad
g_{a+1,k},\quad g_{a+1,k+1}.
$$


$$
g_a(x)=g_{a,k}
\exp\left[
\alpha\log\left(g_{a,k}^{-1}g_{a,k+1}\right)
\right],
$$

$$
g_{a+1}(x)=g_{a+1,k}
\exp\left[
\alpha\log\left(g_{a+1,k}^{-1}g_{a+1,k+1}\right)
\right].
$$


$$
r_a(x)=\operatorname{trans}\bigl(g_a(x)\bigr),
\qquad
r_{a+1}(x)=\operatorname{trans}\bigl(g_{a+1}(x)\bigr).
$$


$$
\boxed{
p_{a}(x,\lambda)
=(1-\lambda)r_a(x)+\lambda r_{a+1}(x).
}
$$


$$
(a,a+1)=(N_r-1,0).
$$




$$
g(\alpha)=g_0\exp\left(\alpha\log(g_0^{-1}g_1)\right).
$$




$$
v_i=
\begin{bmatrix}
u_i\\\omega_i
\end{bmatrix}\in\mathbb{R}^6.
$$


$$
\dot p=J_p(q_{\rm frame})\,v_{\rm frame}.
$$


$$
\dot p=J_0(a,b,\alpha)v_0+J_1(a,b,\alpha)v_1.
$$



$$
\dot p_a(x,\lambda)
=(1-\lambda)\dot r_a(x)+\lambda\dot r_{a+1}(x).
$$




$$
f_p^T\delta p
=w_{\rm frame}^T\delta q_{\rm frame}.
$$


$$
\delta p=J_p\delta q_{\rm frame},
$$


$$
\boxed{
w_{\rm frame}=J_p^Tf_p.
}
$$



$$
w_{\rm left}=(1-\lambda)J_{\rm left}^Tf_p,
$$

$$
w_{\rm right}=\lambda J_{\rm right}^Tf_p
$$


$$
w_k=J_k^Tf_p,
\qquad
w_{k+1}=J_{k+1}^Tf_p.
$$


$$
w_i=
\begin{bmatrix}
f_i\\m_i
\end{bmatrix},
$$



$$
\boxed{
\delta W_{\rm point}
=f_p^T\delta p
=\sum_i\left(f_i^T\delta r_i+m_i^T\delta\theta_i\right).
}
$$



$$
\phi_n(q)=n^T\left(p_B(q)-p_A(q)\right)-d_0.
$$


$$
\phi_n\geq0,
\qquad
\lambda_n\geq0,
\qquad
\lambda_n\phi_n=0.
$$


$$
J_n\dot q\geq0.
$$


$$
J_n=
\frac{\partial\phi_n}{\partial q}
=n^T\left(J_B-J_A\right).
$$


```text
ShellFrameMapping constraint applyJT
 -> frame constraint rows
 -> Frames2StrainCosseratMapping constraint applyJT
 -> rod-strain constraint rows
 -> StrainAssemblyMapping constraint applyJT
 -> shell q constraint rows
```



$$
\|\lambda_t\|\leq\mu\lambda_n.
$$






```python
samplesPerSection
samplesPerStrip
```


$$
N_{\rm surface}
\sim N_{\rm strips}
(N_s\,n_{\rm axial}+1)
(n_{\rm transverse}+1).
$$


$$
N_{\rm rod},\qquad N_{\rm sections},\qquad \dim q.
$$


### 24.8 self-collision






$$
q\mapsto p_g(q).
$$


$$
\boxed{
\quad
}
$$










$$
g_0=(R_0,r_0),\qquad g_1=(R_1,r_1),
$$


$$
\lambda=\frac{X^2}{h},\qquad 0\leq\lambda\leq1.
$$





~~~text
transverseInterpolation = "affine"
~~~


$$
C=R_0^TR_1,\qquad
\theta=\log(C)^\vee,
$$

$$
r_\lambda^{\mathrm{aff}}
=(1-\lambda)r_0+\lambda r_1,
$$

$$
R_\lambda^{\mathrm{aff}}
=R_0\exp(\lambda\widehat\theta).
$$


$$
\kappa_2^{\mathrm{aff}}=\frac{\theta}{h},
$$

$$
\Gamma_2^{\mathrm{aff}}
=
\left(R_\lambda^{\mathrm{aff}}\right)^T
\frac{r_1-r_0}{h},
$$

$$
\boxed{
\xi_2^{\mathrm{aff}}
=
\begin{bmatrix}
\theta/h\\
\left(R_0\exp(\lambda\widehat\theta)\right)^T(r_1-r_0)/h
\end{bmatrix}.
}
$$





~~~text
transverseInterpolation = "se3_geodesic"
~~~


$$
\Delta g=g_0^{-1}g_1,\qquad
\zeta=\log(\Delta g)^\vee\in\mathbb{R}^6.
$$


$$
\boxed{
g_\lambda^{\mathrm{se3}}
=g_0\exp(\lambda\widehat\zeta).
}
$$


$$
\left(g_\lambda^{\mathrm{se3}}\right)^{-1}
\frac{\partial g_\lambda^{\mathrm{se3}}}{\partial X^2}
=\frac{\widehat\zeta}{h},
$$


$$
\boxed{
\xi_2^{\mathrm{se3}}=\frac{\zeta}{h}.
}
$$




$$
E=\sum_g\frac12w_g
\Delta\Xi_g^TH_g\Delta\Xi_g,
\qquad
\Delta\Xi_g=\Xi_g-\Xi_{0,g}.
$$


$$
B_g=\frac{\partial\Xi_g}{\partial q}
$$


$$
r_{\mathrm{int}}
=\sum_gw_gB_g^TH_g\Delta\Xi_g
$$


$$
f_{\mathrm{int}}=-r_{\mathrm{int}}.
$$




$$
\eta_g=Z_g(q)\dot q,
$$


$$
M(q)=\sum_gw_gZ_g^TM_AZ_g.
$$


$$
Z_g^{\mathrm{aff}}
=(1-\lambda)Z_{0,g}+\lambda Z_{1,g}.
$$


$$
A_-=\operatorname{Ad}_{\exp(-\widehat\zeta_g)},
$$

$$
A_\lambda
=\operatorname{Ad}_{\exp(-\lambda\widehat\zeta_g)},
$$

$$
T_\lambda
=
\lambda J_r^{SE(3)}(\lambda\zeta_g)
\left(J_r^{SE(3)}(\zeta_g)\right)^{-1},
$$


$$
L_\lambda=A_\lambda-T_\lambda A_-,
\qquad
R_\lambda=T_\lambda,
$$

$$
\boxed{
Z_g^{\mathrm{se3}}
=L_\lambda Z_{0,g}+R_\lambda Z_{1,g}.
}
$$


$$
M(q)\ddot q+c_Z(q,\dot q),
$$


$$
c_Z
=\sum_gw_gZ_g^TM_A\dot Z_g\dot q.
$$




| ----------------------- | ------------------------------ | ----------------------------------- |





~~~python
TRANSVERSE_INTERPOLATION = "affine"
~~~


~~~python
TRANSVERSE_INTERPOLATION = "se3_geodesic"
~~~

