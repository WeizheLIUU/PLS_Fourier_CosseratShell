

# Tutorial 01: Plate Discretization and Visualization

This tutorial constructs an open Cosserat shell plate and visualizes its rod
frames and surface interpolation. It does not include gravity, mass, contact,
or external loading.

```bash
cd /home/weizliu/sofa3/build
./bin/runSofa ../external/Cosserat/cosserat_shell/getting_started/tutorial_01_plate_discretization_and_visualization.py
```



$$
g_a(X^1) = \begin{bmatrix}R_a(X^1) & r_a(X^1)\\0&1\end{bmatrix},
\qquad a=0,\ldots,N_r-1.
$$


$$
X^1_j = j\frac{L}{N_s},
\qquad
X^2_a = -\frac{W}{2}+a\frac{W}{N_r-1}.
$$


```python
[x, y, z, qx, qy, qz, qw]
```



|---|---:|---|


## 3. ShellFrameMapping


$$
r(X^1,\lambda)=(1-\lambda)r_a(X^1)+\lambda r_{a+1}(X^1).
$$



```text
root
|- rods
|  |- rod_0/FramesMO
|  |- ...
|  `- rod_4/FramesMO
`- shell_surface
   |- topology
   |- points (Vec3d)
   |- frame_to_surface (ShellFrameMapping)
   `- visual/plate (OglModel)
```


