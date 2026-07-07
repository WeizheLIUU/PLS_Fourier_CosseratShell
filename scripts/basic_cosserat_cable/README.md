# Basic Cosserat Cable Scene

Standalone SOFA scene containing one uniform Cosserat rod and four keyboard
controlled cables.

Run from the project root:

```sh
~/sofa/build/bin/runSofa basic_cosserat_cable/cosserat_with_cable.py
```

Controls:

- `1` / `2`: move the base along X
- `+` / `-`: twist the base around X
- `3` / `4`: differential pull for the Y cable pair
- `5` / `6`: differential pull for the Z cable pair

This folder carries its own minimal `cosserat/` and `useful/` Python packages,
so the scene is self contained.
