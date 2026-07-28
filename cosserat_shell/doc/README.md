







# Cosserat Shell Documentation

This directory contains validation notes and benchmark documentation for the
SOFA Cosserat shell package.

- [Theory and SOFA implementation](../COSSERAT_SHELL_THEORY_AND_SOFA_IMPLEMENTATION.md)
- [Benchmark validation](BENCHMARK_VALIDATION.md)

```bash
python -m pip install -e .
```


```text
numpy
scipy
matplotlib
Pillow
```


```bash
python example/run_closed_cylinder.py
```


```bash
python example/run_closed_cylinder_static.py
```


```bash
MPLBACKEND=Agg python example/run_closed_cylinder.py
```


```python
ROUTE_C_CYL_SHOW_PLOTS = False
```





```math
q \in \mathbb{R}^{6 N_r N_s},
```


```math
\xi =
\begin{bmatrix}
\kappa \\
\Gamma
\end{bmatrix}
\in \mathbb{R}^6,
\qquad
\kappa \in \mathbb{R}^3,\quad \Gamma \in \mathbb{R}^3.
```



```math
\widehat a =
\begin{bmatrix}
0 & -a_3 & a_2 \\
a_3 & 0 & -a_1 \\
-a_2 & a_1 & 0
\end{bmatrix},
\qquad
\widehat a b = a \times b.
```


```math
\widehat \xi =
\begin{bmatrix}
\widehat \kappa & \Gamma \\
0 & 0
\end{bmatrix}.
```


```math
g =
\begin{bmatrix}
R & r \\
0 & 1
\end{bmatrix},
\qquad
R \in SO(3),\quad r \in \mathbb{R}^3.
```



```math
g(x_k+s) = g_k \exp(s \widehat{\xi_k}),
\qquad 0 \le s \le L_k.
```


```math
L_k = x_{k+1} - x_k.
```




```math
\phi_a = \frac{2\pi a}{N_r},
\qquad a = 0,1,\dots,N_r-1.
```


```math
r_a^0 =
\begin{bmatrix}
0 \\
R_c \cos\phi_a \\
R_c \sin\phi_a
\end{bmatrix},
```


```math
\xi_0 =
\begin{bmatrix}
0 & 0 & 0 & 1 & 0 & 0
\end{bmatrix}^T,
```



```math
(a_0, a_1) = (s, (s+1) \bmod N_r).
```


```math
h_s = \|r_{a_1}^0 - r_{a_0}^0\|.
```




```math
g_0(x) = (R_0(x), r_0(x)), \qquad
g_1(x) = (R_1(x), r_1(x)).
```


```math
\lambda = \frac{y}{h_s}, \qquad 0 \le \lambda \le 1.
```


```math
r(x,\lambda) = (1-\lambda) r_0(x) + \lambda r_1(x).
```


```math
A = R_0^T R_1,
\qquad
\theta = \log(A) \in \mathbb{R}^3.
```


```math
R(x,\lambda) = R_0(x) \exp(\lambda \widehat \theta).
```




```math
\xi_1 =
\begin{bmatrix}
\kappa_1 \\
\Gamma_1
\end{bmatrix},
\qquad
\xi_2 =
\begin{bmatrix}
\kappa_2 \\
\Gamma_2
\end{bmatrix}.
```


```math
\Xi =
\begin{bmatrix}
\kappa_1 \\
\Gamma_1 \\
\kappa_2 \\
\Gamma_2
\end{bmatrix}
\in \mathbb{R}^{12}.
```


```math
\xi_0 =
\begin{bmatrix}
\kappa_0 \\
\Gamma_0
\end{bmatrix},
\qquad
\xi_1^{rod} =
\begin{bmatrix}
\kappa_1^{rod} \\
\Gamma_1^{rod}
\end{bmatrix}.
```


```math
\xi_L =
\begin{bmatrix}
\kappa_L \\
\Gamma_L
\end{bmatrix},
\qquad
\xi_R =
\begin{bmatrix}
\kappa_R \\
\Gamma_R
\end{bmatrix}.
```


```math
A = R_L^T R_R,
\qquad
\theta = \log(A),
\qquad
S(\lambda)=\exp(\lambda \widehat \theta).
```


```math
J_r(\theta)
= I
- \frac{1-\cos\|\theta\|}{\|\theta\|^2}\widehat\theta
+ \frac{\|\theta\|-\sin\|\theta\|}{\|\theta\|^3}\widehat\theta^2,
```

```math
J_r(\theta)^{-1}
= I
+ \frac{1}{2}\widehat\theta
+ \left(
\frac{1}{\|\theta\|^2}
- \frac{1+\cos\|\theta\|}{2\|\theta\|\sin\|\theta\|}
\right)\widehat\theta^2.
```



```math
\theta_s
= J_r(\theta)^{-1}(\kappa_R - A^T \kappa_L),
```

```math
\kappa_1
= S(\lambda)^T \kappa_L
+ J_r(\lambda\theta)(\lambda \theta_s).
```


```math
\Gamma_1
= R(x,\lambda)^T
\left(
(1-\lambda) R_L \Gamma_L
+ \lambda R_R \Gamma_R
\right).
```


```math
\kappa_2 = \frac{\theta}{h_s}.
```


```math
\Gamma_2 = \frac{R(x,\lambda)^T(r_R-r_L)}{h_s}.
```


```math
\Xi(q,x,\lambda,s)
=
\begin{bmatrix}
\kappa_1 \\
\Gamma_1 \\
\kappa_2 \\
\Gamma_2
\end{bmatrix}.
```




```math
\Xi_0^g = \Xi(q_0, x_g, \lambda_g, s_g),
```



```math
e_g(q) = \Xi_g(q) - \Xi_0^g.
```


```math
f_{int}(q_0) \approx 0.
```




```math
S_g = H e_g.
```


```math
\psi_g(q)
= \frac{1}{2} e_g(q)^T H e_g(q).
```



```math
C = \frac{E t}{1-\nu^2}.
```


```math
D = \frac{E t^3}{12(1-\nu^2)}.
```


```math
G = \frac{E}{2(1+\nu)}.
```


```math
K_s = \alpha_s G t I_2.
```




```math
\hat s,\hat t \in
\left\{
-\frac{1}{\sqrt 3},
+\frac{1}{\sqrt 3}
\right\}.
```


```math
x_g = x_k + \frac{L_k}{2}(1+\hat s).
```


```math
y_g = \frac{h_s}{2}(1+\hat t),
\qquad
\lambda_g = \frac{y_g}{h_s}.
```


```math
w_g = \frac{L_k h_s}{4}.
```


```math
\Pi_{int}(q)
= \sum_g w_g \frac{1}{2} e_g(q)^T H e_g(q).
```



```math
B_g(q) = \frac{\partial \Xi_g}{\partial q}.
```



```math
f_{int}(q)
= \frac{\partial \Pi_{int}}{\partial q}
= \sum_g w_g B_g(q)^T S_g(q).
```


```math
K_{mat}(q)
= \sum_g w_g B_g(q)^T H B_g(q).
```


```math
K_{geo,ij}(q)
= \sum_g w_g
\left[
\frac{\partial^2 \Xi_g}{\partial q_i \partial q_j}
\right]^T
S_g.
```


```math
K_{int}(q) = K_{mat}(q) + K_{geo}(q).
```





```math
W =
\begin{bmatrix}
M \\
F
\end{bmatrix},
```




```math
x_p = x_k + \xi_p (x_{k+1}-x_k).
```


```math
f_{ext}(q) = Z_p(q)^T W_{body}(q).
```


```math
f_{ext}(q)
= \sum_p Z_p(q)^T W_{body,p}(q).
```


```math
f_{ext}^{load}(q,\lambda)
= \lambda f_{ext}(q).
```


```math
K_{ext,ij}
=
\frac{\partial f_{ext,i}}{\partial q_j}
=
Z_{ij}^T W_{body}
+ Z_i^T \frac{\partial W_{body}}{\partial q_j}.
```




```math
f_g^{body} = \rho t R_g^T g_{world}.
```


```math
W_g^{grav}
=
\begin{bmatrix}
0 \\
f_g^{body}
\end{bmatrix}.
```


```math
f_{grav}(q)
= \sum_g w_g Z_g(q)^T
\begin{bmatrix}
0 \\
\rho t R_g^T g_{world}
\end{bmatrix}.
```




```math
M_6 =
\begin{bmatrix}
J & 0 \\
0 & m I_3
\end{bmatrix},
```


```math
J = \frac{\rho t^3}{12}
\operatorname{diag}(1,1,\alpha_d),
\qquad
m = \rho t.
```


```math
\eta_g = Z_g(q) \dot q.
```


```math
M(q)
= \sum_g w_g Z_g(q)^T M_6 Z_g(q).
```


```math
M_{lumped,ii} = \sum_j |M_{ij}|.
```




```math
D(q) = \alpha_m M(q) + \alpha_I I.
```


- `alpha_m = ROUTE_C_CYL_MASS_DAMPING`；



```math
c(q,\dot q) = c_Z(q,\dot q) + c_{ad}(q,\dot q).
```


```math
\eta_g = Z_g(q)\dot q.
```


```math
a_{Z,g}
= \dot Z_g(q,\dot q)\dot q
= \sum_{i,j}
\dot q_i \dot q_j
\frac{\partial Z_{g,j}}{\partial q_i}.
```


```math
c_Z
= \sum_g w_g Z_g^T M_6 a_{Z,g}.
```


```math
c_{ad}
= -\sum_g w_g Z_g^T
\operatorname{ad}_{\eta_g}^T
M_6 \eta_g.
```


```math
\operatorname{ad}_{\eta}
=
\begin{bmatrix}
\widehat\omega & 0 \\
\widehat v & \widehat\omega
\end{bmatrix}.
```





```math
R_{static}(q,\lambda)
= f_{int}(q) - f_{ext}(q,\lambda) = 0.
```


```math
\left[
K_{int}(q) - K_{ext}(q,\lambda) + \epsilon I
\right]\Delta q
= -R_{static}(q,\lambda),
```


```math
q_{new} = q + \alpha \Delta q,
\qquad
\alpha \in \{1, 1/2, 1/4, \dots\}.
```


```math
\|R_{static}(q+\alpha\Delta q,\lambda)\|
<
\|R_{static}(q,\lambda)\|.
```


```math
\lambda_i = \lambda_{target}\frac{i}{N_{step}},
\qquad i=1,\dots,N_{step}.
```




```math
M(q)\ddot q
+ c(q,\dot q)
+ D(q)\dot q
+ f_{int}(q)
- f_{ext}(q,\lambda)
= 0.
```


```math
v_{n+1}
= \frac{q_{n+1}-q_n}{\Delta t},
```

```math
a_{n+1}
= \frac{q_{n+1}-q_n-\Delta t v_n}{\Delta t^2}.
```


```math
R_{dyn}(q_{n+1})
= M(q_{n+1}) a_{n+1}
+ c(q_{n+1},v_{n+1})
+ D(q_{n+1}) v_{n+1}
+ f_{int}(q_{n+1})
- f_{ext}(q_{n+1},\lambda_{n+1}).
```


```math
K_{dyn}
= K_{int}
- K_{ext}
+ \frac{1}{\Delta t^2}M
+ \frac{1}{\Delta t}D
+ \epsilon I.
```


```math
(K_{dyn})_{:,j}
\approx
\frac{
R_{dyn}(q+h_j e_j)
- R_{dyn}(q-h_j e_j)
}{2h_j}.
```



```math
a_{n+1}(q)
=
\frac{
q - q_n - \Delta t v_n
- \Delta t^2(1/2-\beta)a_n
}{
\beta \Delta t^2
},
```

```math
v_{n+1}(q)
=
v_n
+ \Delta t\left[
(1-\gamma)a_n + \gamma a_{n+1}(q)
\right].
```


```math
R_{dyn}(q)
=
M(q)a_{n+1}(q)
+ c(q,v_{n+1}(q))
+ D(q)v_{n+1}(q)
+ f_{int}(q)
- f_{ext}(q,\lambda_{n+1}).
```


```math
K_{dyn}
=
K_{int}
- K_{ext}
+ \frac{1}{\beta \Delta t^2}M
+ \frac{\gamma}{\beta \Delta t}D
+ \epsilon I.
```



```math
\Delta t_{trial} = \frac{\Delta t}{2^r},
\qquad r=0,1,\dots,r_{max}.
```



```math
R_{quasi}(q)
= f_{int}(q) - f_{ext}(q,\lambda).
```


```math
\|R_{quasi}\| < \texttt{static\_tol},
\qquad
\|v\| < \texttt{velocity\_tol},
```



```math
T = \frac{1}{2}v^T M v.
```












```python
ROUTE_C_CYL_N_RODS = 12
ROUTE_C_CYL_N_SECTIONS = 8
```


```python
ROUTE_C_CYL_FORCE = np.array([0.0, 0.0, -1.0], dtype=float)
ROUTE_C_CYL_LOAD_ROD_INDICES = "all"
ROUTE_C_CYL_PER_ROD_WRENCH = False
```



```python
ROUTE_C_CYL_EXTRA_POINT_LOADS = [
    {
        "rod": 2,
        "section": 2,
        "xi": 0.5,
        "frame": "base",
        "force": [0.0, 0.0, -0.2],
        "moment": [0.0, 0.0, 0.0],
    },
]
```


```python
ROUTE_C_CYL_CONVECTIVE_INERTIA = True
ROUTE_C_CYL_CONVECTIVE_MODE = "fully_fd"
ROUTE_C_CYL_FULLY_FD_EPS = 1e-6
```






```math
f_{int}(q) - f_{ext}(q,\lambda) = 0
```


```math
M(q)\ddot q
+ c(q,\dot q)
+ D(q)\dot q
+ f_{int}(q)
- f_{ext}(q,\lambda)
= 0.
```
