"""Property tests for transverse Riemann solvers (rpt2).

A transverse solver splits a fluctuation ``asdq`` into parts moving in the
two transverse directions, ``bmasdq + bpasdq = B asdq``, where ``B`` is a
linearization of the Jacobian of the transverse flux.  For a uniform state
any consistent linearization equals the exact Jacobian, which these tests
compute by finite differences of the flux in tests/solvers.py.
"""

import numpy as np
import pytest

import rp_harness as rh
from solvers import BY_NAME

TOL = 1e-10
SEED = 20261202

# Registered 2D solvers whose transverse solver is tested here.
TRANSVERSE = ["acoustics_2D", "euler_4wave_2D", "shallow_bathymetry_fwave_2D",
              "shallow_roe_with_efix_2D", "sw_aug_2D"]

CASES = [pytest.param(name, ixy, imp, id=f"{name}-ixy{ixy}-imp{imp}")
         for name in TRANSVERSE for ixy in (1, 2) for imp in (1, 2)]


def _setup(name, seed=SEED):
    solver = BY_NAME[name]
    module = rh.load(solver.name)
    solver.set_params(module)
    rng = np.random.default_rng(seed)
    q = solver.states(rng, rh.NUM_TOTAL)
    aux = solver.aux(rng, rh.NUM_TOTAL) if solver.aux else None
    asdq = rng.standard_normal(q.shape)
    return solver, module, q, aux, asdq


def _jacobian(flux, q, direction, eps=1e-7):
    """Jacobian of flux(., direction) at the state q (shape (meqn,))."""
    meqn = q.size
    jac = np.empty((meqn, meqn))
    for k in range(meqn):
        dq = np.zeros(meqn)
        dq[k] = eps * max(1.0, abs(q[k]))
        fp = flux((q + dq)[:, None], direction)[:, 0]
        fm = flux((q - dq)[:, None], direction)[:, 0]
        jac[:, k] = (fp - fm) / (2 * dq[k])
    return jac


@pytest.mark.parametrize("name, ixy, imp", CASES)
def test_uniform_state_gives_jacobian(name, ixy, imp):
    """For a uniform state, bmasdq + bpasdq = B asdq with B the exact
    Jacobian of the flux in the transverse direction."""
    solver, module, q, aux, asdq = _setup(name)
    q = np.repeat(q[:, :1], q.shape[1], axis=1)
    if aux is not None:
        aux = np.repeat(aux[:, :1], aux.shape[1], axis=1)
    bm, bp = rh.transverse_raw(module, q, q, asdq, solver.mwaves, ixy, imp,
                               aux=aux)
    jac = _jacobian(solver.flux, q[:, 0], 3 - ixy)
    rh.assert_close(rh.at_interfaces(bm + bp),
                    rh.at_interfaces(jac @ asdq), 1e-6, "bmasdq + bpasdq")


@pytest.mark.parametrize("name, ixy, imp", CASES)
def test_result_depends_only_on_neighboring_cells(name, ixy, imp):
    """Changing one cell changes only the two interfaces next to it."""
    solver, module, q, aux, asdq = _setup(name)
    bm1, bp1 = rh.transverse_raw(module, q, q, asdq, solver.mwaves, ixy, imp,
                                 aux=aux)
    j = rh.NUM_TOTAL // 2
    q2 = q.copy()
    q2[:, j] *= 1.1
    bm2, bp2 = rh.transverse_raw(module, q2, q2, asdq, solver.mwaves, ixy,
                                 imp, aux=aux)
    diff = (np.any(rh.at_interfaces(bm1) != rh.at_interfaces(bm2), axis=0)
            | np.any(rh.at_interfaces(bp1) != rh.at_interfaces(bp2), axis=0))
    changed = set((np.nonzero(diff)[0] + 1).tolist())  # interface indices
    assert changed <= {j, j + 1}, f"interfaces changed: {sorted(changed)}"


@pytest.mark.parametrize("name, ixy, imp", CASES)
def test_outputs_do_not_depend_on_previous_contents(name, ixy, imp):
    """bmasdq/bpasdq are fully set on every call.  Clawpack's flux2 calls
    rpt2 twice with the same arrays, so a solver that only adds to them
    would mix the two calls."""
    solver, module, q, aux, asdq = _setup(name)
    fresh = rh.transverse_raw(module, q, q, asdq, solver.mwaves, ixy, imp,
                              aux=aux, fill=0.0)
    reused = rh.transverse_raw(module, q, q, asdq, solver.mwaves, ixy, imp,
                               aux=aux, fill=np.nan)
    for a, b, what in zip(fresh, reused, ("bmasdq", "bpasdq")):
        rh.assert_close(rh.at_interfaces(b), rh.at_interfaces(a), TOL, what)
