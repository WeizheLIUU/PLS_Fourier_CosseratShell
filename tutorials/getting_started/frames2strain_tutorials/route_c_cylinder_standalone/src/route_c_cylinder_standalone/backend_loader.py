"""Route C standalone backend loader."""

from __future__ import annotations

import importlib


def load_route_c_dynamic_environment(*, fast_kint: bool = True) -> dict:
    """Return the live globals dict for the standalone Route C backend."""
    from . import backend_defs

    backend = importlib.reload(backend_defs)
    env = backend.__dict__
    if fast_kint:
        from .fast_route_c_kint import install_fast_route_c_kint

        install_fast_route_c_kint(env)
    return env
