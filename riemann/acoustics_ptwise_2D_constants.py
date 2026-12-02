"""Deprecated: use acoustics_2D_ptwise_constants, whose name matches the solver module."""
import warnings

warnings.warn("clawpack.riemann.acoustics_ptwise_2D_constants is deprecated; "
              "use clawpack.riemann.acoustics_2D_ptwise_constants instead.",
              DeprecationWarning, stacklevel=2)

from .acoustics_2D_ptwise_constants import *  # noqa: E402,F401,F403
