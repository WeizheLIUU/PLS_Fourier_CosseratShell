"""Explicit runtime settings for direct runSofa launches.

Shell assembly has its own assembly_threads setting. BLAS workers are a separate
process-wide setting; small dense shell products should not start another worker
team inside each assembly task. This configures library execution, not mechanics.
"""

_blas_policy = None


def configure_blas_threads(threads=1):
    """Set the loaded BLAS libraries' worker count for this SOFA process.

    Call after loading the Cosserat library so its LP64 BLAS is included, along
    with NumPy/SciPy libraries already loaded by the Python scene. A scene reload
    reapplies the policy. It does not depend on shell environment variables.
    """
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("blas_threads must be a positive integer")

    from threadpoolctl import threadpool_limits

    global _blas_policy
    _blas_policy = threadpool_limits(limits=threads, user_api="blas")
