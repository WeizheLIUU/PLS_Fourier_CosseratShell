# Cosserat Shell

Compatible Cosserat shells via longitudinal PLS and transverse Fourier strain
parameterization, with Maurer–Cartan-compatible reconstruction of the transverse
strain. The plugin provides SOFA force fields, mappings, inertia and a Cholesky
linear solver, with tendon-driven fish-tail examples.

## Build

Use the following versions and plugins:

- **SOFA 26.06.00**.
- **SofaPython3**, branch `v26.06`, for Python scenes.
- **SoftRobots**, branch `v26.06`, for cable actuation.
- **Sofa.Qt**, built against SOFA 26.06, for the native Qt GUI.
- **Cosserat**, branch `painless/frames2strain-decouple`, when using the rod plugin alongside CosseratShell (optional).

Place this repository at `ext/CosseratShell` inside your SOFA workspace.
The commands below are relative to that workspace root and use `build_26.06`
as the build-directory name. 
The build requires C++20 and CMake 3.22 or newer. Configure in CMake-GUI:

1. Select the SOFA source and a separate build directory.
2. Add the absolute path to this plugin to `SOFA_EXTERNAL_DIRECTORIES`; add the Cosserat plugin path too if used.
3. Enable SofaPython3, SoftRobots and the native Qt GUI; Configure and Generate.
4. Build with Ninja. From the workspace root:

```text
ninja -C build_26.06
```

The plugin and shared library are named **CosseratShell**. Python dependencies
are listed in [requirements.txt](requirements.txt). LP64 BLAS/LAPACK is optional;
Eigen supplies the same Cholesky algorithm when LAPACK is unavailable. Reconfigure
and compile on a new computer rather than copying an existing build directory.

## Run

Every example below is a complete Python scene with an explicit `createScene(root)`.
Run its command from your SOFA workspace root. The native SOFA Qt interface opens paused;
click **Animate** to start. Edit `PARAMETERS` at the top of the scene to change
geometry, material, loads or discretization. All examples use **dt = 0.02 s**.
Ordinary simulations require no ROS or connected motors.

Examples have animated GIF previews linked to complete videos; the six fish-tail cases share one
compact video. Videos show the current scenes
solved by SOFA and rendered using its native Qt viewer. Playback is 1× except for
the 70-second free-fish simulation, shown at 1.5×. Preview images and videos use a
fixed view within each clip; the free-fish view follows the body.
Orange arrows indicate applied load directions (or prescribed rotation for the
twist example). A distributed edge load is represented by its resultant.
Gravity uses a fixed direction indicator, separate from the deforming surface.
The world-coordinate arrows use red for X, green for Y and blue for Z; small
triads on the surface are the reconstructed material frames.

## Plate deformations

### Plate: gravity

Gravity g: distributed body load (-Z). Simulated duration: 10 s.

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/plate/Example_plate_gravity.py
```

[![Plate: gravity](docs/images/plate_gravity.gif)](videos/scenes/plate_gravity.mp4)

[Watch video](videos/scenes/plate_gravity.mp4)

### Plate: bending

Force F: transverse free-edge loading (-Z). Simulated duration: 10 s.

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/plate/Example_plate_bending.py
```

[![Plate: bending](docs/images/plate_bending.gif)](videos/scenes/plate_bending.mp4)

[Watch video](videos/scenes/plate_bending.mp4)

### Plate: stretching

Force F: axial free-edge loading (+X). Simulated duration: 10 s.

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/plate/Example_plate_tension.py
```

[![Plate: stretching](docs/images/plate_tension.gif)](videos/scenes/plate_tension.mp4)

[Watch video](videos/scenes/plate_tension.mp4)

### Plate: corner loading

Force F: localized free-corner loading (-Z). Simulated duration: 10 s.

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/plate/Example_plate_corner.py
```

[![Plate: corner loading](docs/images/plate_corner.gif)](videos/scenes/plate_corner.mp4)

[Watch video](videos/scenes/plate_corner.mp4)

### Plate: 180-degree twist

Prescribed free-edge rotation: 0 to 180 degrees about +X. Simulated duration: 10 s.

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/plate/Example_plate_twist180.py
```

[![Plate: 180-degree twist](docs/images/plate_twist180.gif)](videos/scenes/plate_twist180.mp4)

[Watch video](videos/scenes/plate_twist180.mp4)

## Cylindrical shells

### Cylinder: bending

Force F: transverse free-end loading (+Z). Simulated duration: 10 s.

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/cylinder/Example_cylinder_bending.py
```

[![Cylinder: bending](docs/images/cylinder_bending.gif)](videos/scenes/cylinder_bending.mp4)

[Watch video](videos/scenes/cylinder_bending.mp4)

### Cylinder: end pinching

Opposed forces F: radial pinching at the free end (+Z / -Z). Simulated duration: 10 s.

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/cylinder/Example_cylinder_pinching.py
```

[![Cylinder: end pinching](docs/images/cylinder_pinching.gif)](videos/scenes/cylinder_pinching.mp4)

[Watch video](videos/scenes/cylinder_pinching.mp4)

### Half-cylinder: bending

Force F: transverse free-end loading (+Z). Simulated duration: 10 s.

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/cylinder/Example_half_cylinder_bending.py
```

[![Half-cylinder: bending](docs/images/half_cylinder_bending.gif)](videos/scenes/half_cylinder_bending.mp4)

[Watch video](videos/scenes/half_cylinder_bending.mp4)

## Fish-tail examples

Upper, lower and bilateral cable actuation (top row), and three bare-shell
loading cases (bottom row). The synchronized overview shows the first 10 s of
each simulation at 1× speed.

[![Fish-tail examples](docs/images/fish_tail.gif)](videos/scenes/fish_tail.mp4)

[Watch video](videos/scenes/fish_tail.mp4)

<details>
<summary>Run a fish-tail scene</summary>

Fixed fish tail: upper cables

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/fish_tail/Example_fixed_upper.py
```

Fixed fish tail: lower cables

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/fish_tail/Example_fixed_lower.py
```

Fixed fish tail: both cable pairs

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/fish_tail/Example_fixed_both.py
```

Bare fish tail: two corner loads

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/fish_tail/Example_fish_fem_validation.py
```

Bare fish tail: single corner load

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/fish_tail/Example_fish_fem_single_corner.py
```

Bare fish tail: opposite corner loads

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/fish_tail/Example_fish_fem_opposite_corners.py
```

</details>

## Free swimming

### Free fish: synchronized tail actuation

Synchronous upper/lower cables | Green: normal drag; orange: friction; purple: opposite water force (arrow scales are separate). Simulated duration: 70 s.

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/fish_tail/Example_swimming.py
```

[![Free fish: synchronized tail actuation](docs/images/fish_swimming.gif)](videos/scenes/fish_swimming.mp4)

[Watch video](videos/scenes/fish_swimming.mp4)

## Prototype experiments

Four separate recordings show upper, lower, bilateral and independent manual tendon actuation,
with the physical TPU tail and simulation visible together. All four clips
play at **2.5× speed**, with the full HD frame preserved.

### Upper cable actuation

[![Upper cable actuation](docs/images/experiment_upper.gif)](videos/experiments/upper.mp4)

### Lower cable actuation

[![Lower cable actuation](docs/images/experiment_lower.gif)](videos/experiments/lower.mp4)

### Bilateral cable actuation

[![Bilateral cable actuation](docs/images/experiment_both.gif)](videos/experiments/both.mp4)

### Independent manual tendon control

[![Independent manual tendon control](docs/images/experiment_manual.gif)](videos/experiments/manual.mp4)

## Interactive fish-tail control

The two interactive scenes use separate ROS 2 control programs. Install ROS 2
Humble with `rclpy` and `std_msgs`, and Tk for the GUI. The hardware driver also
requires the Dynamixel SDK. ROS is optional for all other examples.

### Simulation control GUI

Start the control GUI in one terminal:

```text
python3 ext/CosseratShell/CosseratShell/hardware/ros_motor_sofa/motor_control_gui.py
```

Start its SOFA scene in another:

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/fish_tail/Example_fish_gui.py
```

Click **Animate**, then use **Apply Cable Travel** or **Start Oscillation** in
the control GUI. Motor 1 controls the upper cable pair; Motor 2 the lower pair.
This GUI mode publishes simulation inputs only and does not open a serial port.

### Motor feedback

With the physical setup connected and externally powered, the operator starts
these three programs in separate terminals, in the order shown:

```text
python3 ext/CosseratShell/CosseratShell/hardware/ros_motor_sofa/run_motor_driver.py
```

```text
python3 ext/CosseratShell/CosseratShell/hardware/ros_motor_sofa/motor_hardware_gui.py
```

```text
./build_26.06/bin/runSofa ext/CosseratShell/CosseratShell/example/strain2frame/fish_tail/Example_fish_motor_feedback.py
```

The driver starts with torque disabled. Confirm the mechanical reference before
enabling a motor; **Set Current as Zero** records its reference while disabled,
whereas **Set Target to Zero** requests motion. Begin direction checks at ±1 mm.
Existing travel limits, emergency stop and communication timeouts remain active.
SOFA follows measured encoder feedback; starting a scene does not connect to the
serial port, enable torque or launch the driver.

Edit the effective spool radius, serial device and motor configuration in
`CosseratShell/hardware/ros_motor_sofa/motor_config.py`. The saved zero file is
specific to the physical assembly and must be confirmed after remounting.

## Source layout

- `src/Cosserat/`: SOFA components and compatible-shell/Lie-group kernels.
- `src/Cosserat/solver/`: the Cholesky linear solver.
- `src/Cosserat/linearsystem/`: matrix assembly and mapping projection.
- `CosseratShell/shell_scene/`: reusable scene assembly.
- `CosseratShell/example/strain2frame/`: the 15 simulation examples, robot helpers
  and two ROS input scenes.
- `CosseratShell/hardware/ros_motor_sofa/`: independent motor/GUI programs.
- `docs/images/` and `videos/`: simulation and experimental media.

`distribution_manifest.json` explicitly lists the files used for source export
and installation. Movies are supplied as separate example media; they are not
required to compile or run a scene. The plugin uses native SOFA integration,
constraints and Qt controls, without changes to SOFA or dependency source.
