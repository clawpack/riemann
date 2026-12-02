"""Deprecated: use mhd_roe_1D_constants, whose name matches the solver module."""
import warnings

warnings.warn("clawpack.riemann.mhd_1D_constants is deprecated; "
              "use clawpack.riemann.mhd_roe_1D_constants instead.",
              DeprecationWarning, stacklevel=2)

from .mhd_roe_1D_constants import *  # noqa: E402,F401,F403
