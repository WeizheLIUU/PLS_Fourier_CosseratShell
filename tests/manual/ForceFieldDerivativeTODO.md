# ForceField Derivative Test Status

`ShellHookeLawForceField` currently exposes and assembles the material tangent used by the
plugin. A finite-difference derivative of the complete nonlinear residual would also contain
the geometric Hessian terms that are intentionally outside the current formulation.

For that reason, this audit does not add a test that incorrectly requires the material tangent
to equal the complete residual derivative. The automatic regression tests instead verify:

- the stored energy and internal residual;
- the assembled tangent applied to a fixed direction;
- the coupled three-step trajectory of `addForce` and `addDForce` through SOFA.

A future complete-residual derivative test requires an explicit formulation decision. It must
not be introduced as an engineering cleanup.
