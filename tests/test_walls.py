"""Internal walls in euler_hlle_with_walls_2D.

The solver treats a cell with aux(1) = 0 as solid and one with aux(1) = 1 as
fluid.  At an interface between a fluid cell and a solid cell it replaces the
solid cell's state with the mirror image of the fluid state: same density,
tangential momentum and energy, normal momentum negated.  This is the
reflecting (solid-wall) boundary condition of LeVeque (2002), Finite Volume
Methods for Hyperbolic Problems, Ch. 7.

The tests check that

* at a fluid|solid interface the outputs are those of the same solver with no
  walls, applied to the fluid state and its mirror image (so the solid cell's
  own state has no effect), and at a fluid|fluid interface they are those of
  the solver with no walls;
* no mass, tangential momentum or energy crosses a wall: those components of
  the interface flux are zero.  By symmetry the exact solution of the mirrored
  Riemann problem has zero normal velocity at the interface, so the flux
  there is (0, p, 0, 0) in (density, normal momentum, tangential momentum,
  energy).

Interfaces between two solid cells are not checked: the solver does nothing
special there.
"""

import numpy as np
import pytest

import rp_harness as rh
from solvers import BY_NAME, f_euler

SOLVER = BY_NAME["euler_hlle_with_walls_2D"]
TOL = 1e-12
SEED = 20261202

# 1 = fluid, 0 = solid.  Repeating this pattern gives fluid|fluid,
# fluid|solid, solid|fluid and solid|solid interfaces.
PATTERN = [1, 1, 0, 1, 0, 0]


def _setup():
    module = rh.load(SOLVER.name)
    SOLVER.set_params(module)
    q = SOLVER.states(np.random.default_rng(SEED), rh.NUM_TOTAL)
    reps = -(-rh.NUM_TOTAL // len(PATTERN))
    aux = np.tile(PATTERN, reps)[:rh.NUM_TOTAL].astype(float)[np.newaxis, :]
    return module, q, aux


def _solve(module, q_left, q_right, aux, ixy):
    """Solve with copies: the solver may overwrite ql and qr (intent inout)."""
    return rh.solve(module, SOLVER.fname, np.array(q_left, order="F"),
                    np.array(q_right, order="F"), SOLVER.mwaves, aux=aux,
                    ixy=ixy)


def _mirror(q, ixy):
    m = q.copy()
    m[ixy] = -m[ixy]            # normal momentum (row 1 for x, row 2 for y)
    return m


def _interfaces(aux):
    """Interface indices j (between cells j-1 and j) of each kind."""
    left, right = aux[0, :-1], aux[0, 1:]
    j = np.arange(1, aux.shape[1])
    return {"fluid_fluid": j[(left == 1) & (right == 1)],
            "solid_fluid": j[(left == 0) & (right == 1)],
            "fluid_solid": j[(left == 1) & (right == 0)]}


@pytest.mark.parametrize("ixy", [1, 2])
def test_wall_uses_mirror_state(ixy):
    module, q, aux = _setup()
    out = _solve(module, q, q, aux, ixy)
    kinds = _interfaces(aux)
    assert all(len(j) for j in kinds.values())

    # Reference: the solver with no walls, given the states it should see.
    # The left state of interface j is qr[:, j-1], the right state ql[:, j].
    qr_mirrored = q.copy()
    ql_mirrored = q.copy()
    for j in kinds["solid_fluid"]:
        qr_mirrored[:, j - 1] = _mirror(q[:, j], ixy)
    for j in kinds["fluid_solid"]:
        ql_mirrored[:, j] = _mirror(q[:, j - 1], ixy)
    # A column can be the solid cell of one interface and the fluid cell of
    # the next, so each kind of interface gets its own reference solve.
    no_walls = np.ones_like(aux)
    for kind, ql, qr in [("solid_fluid", q, qr_mirrored),
                         ("fluid_solid", ql_mirrored, q),
                         ("fluid_fluid", q, q)]:
        expected = _solve(module, ql, qr, no_walls, ixy)
        j = kinds[kind]
        for key in ("s", "wave", "amdq", "apdq"):
            rh.assert_close(out[key][..., j], expected[key][..., j], TOL,
                            f"ixy={ixy} {kind} {key}")


@pytest.mark.parametrize("ixy", [1, 2])
def test_no_flux_through_wall(ixy):
    module, q, aux = _setup()
    out = _solve(module, q, q, aux, ixy)
    kinds = _interfaces(aux)
    mv = 3 - ixy                # tangential momentum row
    zero_rows = [0, mv, 3]      # density, tangential momentum, energy
    f = f_euler(q, ixy)

    # Interface flux from the fluid side: F = f(q_j) - apdq for a wall on the
    # left, F = f(q_{j-1}) + amdq for a wall on the right.
    j = kinds["solid_fluid"]
    flux = f[:, j] - out["apdq"][:, j]
    rh.assert_close(flux[zero_rows], 0 * flux[zero_rows], TOL,
                    f"ixy={ixy} wall on the left")
    j = kinds["fluid_solid"]
    flux = f[:, j - 1] + out["amdq"][:, j]
    rh.assert_close(flux[zero_rows], 0 * flux[zero_rows], TOL,
                    f"ixy={ixy} wall on the right")
