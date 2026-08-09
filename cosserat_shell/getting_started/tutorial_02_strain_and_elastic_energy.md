

# Tutorial 02: Frame-to-Strain Mapping and Elastic Energy

This tutorial adds the analytical frame-to-strain mapping and shell elastic
energy to the plate from Tutorial 01. The reference configuration remains
stress-free and no dynamic loading is applied.

```bash
cd /home/weizliu/sofa3/build
./bin/runSofa ../external/Cosserat/cosserat_shell/getting_started/tutorial_02_strain_and_elastic_energy.py
```



$$
\xi_{a,k} = \frac{1}{L_k}\log\left(g_{a,k}^{-1}g_{a,k+1}\right)^\vee.
$$


$$
\xi^0_{a,k}=(0,0,0,1,0,0)^T.
$$


$$
q_{\mathrm{shell}}=
\begin{bmatrix}
q_{0,0}\\ \cdots\\q_{0,N_s-1}\\q_{1,0}\\\cdots\\q_{N_r-1,N_s-1}
\end{bmatrix}.
$$


```text
FramesMO (Rigid3d, each rod)
        |
        v
Frames2StrainCosseratMapping
        |
        v
q_rod (Vec6d, each rod)
        |
        v
StrainAssemblyMapping
        |
        v
q (Vec6d, shell)
        |
        v
ShellHookeLawForceField
```


$$
f_{\mathrm{frame}}
=J_{\mathrm{F2S}}^T
J_{\mathrm{assembly}}^T
f_{\mathrm{shell}}.
$$




$$
\Xi_g=
\begin{bmatrix}
\kappa_1\\\Gamma_1\\\kappa_2\\\Gamma_2
\end{bmatrix}_g
\in\mathbb{R}^{12}.
$$


$$
\Delta\Xi_g=\Xi_g-\Xi_{0,g},
$$

$$
E_{\mathrm{elastic}}
=\frac12\sum_g w_g\Delta\Xi_g^T H\Delta\Xi_g.
$$



$$
\Delta\Xi_g=0,
\qquad E_{\mathrm{elastic}}=0,
\qquad f_{\mathrm{int}}=0.
$$



```python
strain_node.addObject(
    "Frames2StrainCosseratMapping",
    input1=frames_mo.getLinkPath(),
    input2=base_mo.getLinkPath(),
    output=rod_strain.getLinkPath(),
)
```


```python
shell.addObject("StrainAssemblyMapping", input=" ".join(rod_strain_paths), output=shell_q.getLinkPath())
shell.addObject("ShellHookeLawForceField", geometryMode="plate", ...)
```


