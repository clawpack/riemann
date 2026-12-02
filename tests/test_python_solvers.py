"""Tests for the pure-Python Riemann solvers in clawpack.riemann."""

import numpy as np
import pytest

from clawpack.riemann import nonlinear_elasticity_1D_py as ne

NUM_RP = 5


def _elasticity_inputs():
    rng = np.random.default_rng(20261202)
    q_l = rng.random((2, NUM_RP))
    q_r = rng.random((2, NUM_RP))
    # aux rows: density, bulk modulus (K = K1), K2; keep them positive
    aux = rng.random((3, NUM_RP)) + 0.5
    return q_l, q_r, aux


@pytest.mark.parametrize("problem_data", [
    {"stress_relation": "exponential"},
    {"stress_relation": "quadratic"},
    {},  # missing key defaults to 'exponential'
], ids=["exponential", "quadratic", "default"])
def test_nonlinear_elasticity_known_stress_relations(problem_data):
    q_l, q_r, aux = _elasticity_inputs()
    fwave, s, amdq, apdq = ne.nonlinear_elasticity_1D(q_l, q_r, aux, aux,
                                                      problem_data)
    for name, arr in [("fwave", fwave), ("s", s), ("amdq", amdq),
                      ("apdq", apdq)]:
        assert np.all(np.isfinite(arr)), name


def test_nonlinear_elasticity_unknown_stress_relation_raises():
    q_l, q_r, aux = _elasticity_inputs()
    with pytest.raises(ValueError, match="stress_relation"):
        ne.nonlinear_elasticity_1D(q_l, q_r, aux, aux,
                                   {"stress_relation": "linear"})
