"""Sze-Liu-Lo cantilever benchmark under a transverse tip force."""

import os

os.environ.setdefault("COS_BENCHMARK_KIND", "end_shear")

from Example_benchmark_cantilever_end_moment import createScene  # noqa: E402,F401
