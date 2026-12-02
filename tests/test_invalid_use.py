"""Solvers stop with an error message when used in a way they don't support,
instead of returning outputs that were never set.

A Fortran STOP ends the whole process, so each call runs in a subprocess.
"""

import subprocess
import sys
import textwrap

import pytest

DUMMY_RPT2 = ["kpp_2D", "shallow_hlle_2D", "euler_hlle_2D",
              "euler_hlle_with_walls_2D"]


def _run(code):
    return subprocess.run([sys.executable, "-c", textwrap.dedent(code)],
                          capture_output=True, text=True, timeout=60)


@pytest.mark.parametrize("name", DUMMY_RPT2)
def test_dummy_transverse_solver_stops(name):
    """These solvers have no transverse solver (rpt2_dummy.f90).  Calling
    rpt2 must stop the run rather than return bmasdq/bpasdq unset."""
    result = _run(f"""
        import numpy as np
        from clawpack.riemann import {name} as m
        n, mbc = 8, 2            # f2py infers meqn and maux from the arrays
        q = np.ones((4, n), order='F')
        aux = np.ones((1, n), order='F')
        m.rpt2(1, 1, n - 2*mbc, 2, mbc, n - 2*mbc, q, q, aux, aux, aux, q)
        print('returned')
        """)
    assert result.returncode != 0, result.stdout
    assert "returned" not in result.stdout
    assert "Dummy transverse Riemann solver called" in result.stdout


def test_psystem_rejects_unknown_linearity():
    """psystem_2D reads the stress-strain relation from aux(3,:); a value
    other than 1, 2 or 3 must stop the run."""
    result = _run("""
        import numpy as np
        from clawpack.riemann import psystem_2D as m
        n, mbc = 8, 2
        q = np.full((3, n), 0.1, order='F')
        aux = np.ones((3, n), order='F')
        aux[2, :] = 4.0          # no such stress-strain relation
        m.rpn2(1, n - 2*mbc, 2, mbc, n - 2*mbc, q, q, aux, aux)
        print('returned')
        """)
    assert result.returncode != 0, result.stdout
    assert "returned" not in result.stdout
    assert "unknown linearity_mat" in result.stdout


@pytest.mark.parametrize("linearity", [1, 2, 3])
def test_psystem_accepts_known_linearity(linearity):
    result = _run(f"""
        import numpy as np
        from clawpack.riemann import psystem_2D as m
        n, mbc = 8, 2
        q = np.full((3, n), 0.1, order='F')
        aux = np.ones((3, n), order='F')
        aux[2, :] = {linearity}
        m.rpn2(1, n - 2*mbc, 2, mbc, n - 2*mbc, q, q, aux, aux)
        print('returned')
        """)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "returned" in result.stdout
