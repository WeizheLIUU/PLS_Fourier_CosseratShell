"""Load protocol only; native SOFA components solve the bare-tail mechanics."""


def add_tip_force_ramp(root, load, parameters):
    import Sofa.Core

    class TipForceRamp(Sofa.Core.Controller):
        def onAnimateBeginEvent(self, event):
            time = float(root.time.value) + float(root.dt.value)
            s = min(1.0, time / parameters["ramp_duration_s"])
            scale = s * s * (3.0 - 2.0 * s)
            load.forces.value = [
                [0, 0, -scale * parameters[key], 0, 0, 0]
                for key in ("lower_tip_force_N", "upper_tip_force_N")
            ]

    root.addObject(TipForceRamp(name="tip_force_ramp"))
