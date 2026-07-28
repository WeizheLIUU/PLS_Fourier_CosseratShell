

# Tutorial 03: Mass, Gravity, and Dynamics

This tutorial adds `CosseratMass`, root gravity, Rayleigh damping, and SOFA's
implicit Euler dynamics to the elastic shell chain.

```bash
cd /home/weizliu/sofa2/build
./bin/runSofa ../external/Cosserat/cosserat_shell/getting_started/tutorial_03_gravity_and_dynamics.py
```



$$
\eta_g=Z_g(q)\dot q,
$$

$$
T=\frac12\sum_g w_g\eta_g^T\mathcal{M}_g\eta_g,
$$

$$
M(q)=\sum_gw_gZ_g^T\mathcal{M}_gZ_g.
$$


$$
M(q)\ddot q+c_Z(q,\dot q)+c_{ad}(q,\dot q)+D\dot q+f_{\mathrm{int}}(q)=f_g(q).
$$




```python
root.gravity = [0.0, 0.0, -9.81]
...
shell.addObject("CosseratMass", enableConsistentGravity=True, ...)
```


$$
f_g(q)=\sum_gw_gZ_g^Tf_g^{\mathrm{spatial}}.
$$




```python
EulerImplicitSolver(firstOrder=False, rayleighMass=0.02, rayleighStiffness=0.0)
```


$$
D=\alpha M+\beta K,
$$





```python
stiffness=CLAMP_STIFFNESS
angularStiffness=CLAMP_STIFFNESS
```



