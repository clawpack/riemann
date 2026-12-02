# Riemann Solver Repository

See the main [clawpack/clawpack repository](https://github.com/clawpack/clawpack)
 README for more links.  

See the [Documentation](https://www.clawpack.org/)
for more details and installation instructions.


This repository is a centralized location for all Clawpack-compatible Riemann
solvers.  If you have developed a Riemann solver that is not already here,
please send it to us or issue a pull request.  The format for Riemann solvers
has changed significantly since Clawpack 4.3, but if you have a 4.3-style solver,
send it along and we will update it.

# Adding a Riemann solver

To make things concrete, suppose you are adding a 2D elasticity solver, with
Fortran files `src/rpn2_vc_elasticity.f90` and `src/rpt2_vc_elasticity.f90`.
To make it importable in PyClaw as `clawpack.riemann.vc_elasticity_2D`:

1. Start the normal solver with a header comment giving its sizes and field
   names. Field names must be valid Python identifiers, numbered from 1:
```
! waves: 4
! equations: 5
! aux fields: 5

! Conserved quantities:
!       1 sigma_11
!       ...

! Auxiliary variables:
!       1 density
!       ...
```
2. Add `vc_elasticity` to `riemann_2D` in `riemann/meson.build`. (Use
   `special_extensions` instead if the module is built from other files, for
   example `rpt2_dummy.f90`.)
3. Add `from . import vc_elasticity_2D` to the `try` block in
   `riemann/__init__.py`.
4. Rebuild, then run `python riemann/write_constants.py` to generate
   `riemann/vc_elasticity_2D_constants.py` from the header. Add that file to
   `python_sources` in `riemann/meson.build` and
   `from . import vc_elasticity_2D_constants` to `riemann/__init__.py`.
5. Add `vc_elasticity_2D` entries to `num_eqn`, `num_waves` and `fwave`
   (`True` for an f-wave solver, `False` otherwise) in `riemann/static.py`.
   PyClaw uses these to set up the solver.
6. Register the solver in `tests/solvers.py`: add a `Solver` entry so the
   property tests check it, or add it to `NOT_COVERED` with the reason. Then
   run `pytest tests` (see `tests/README.md`).

If you are adding a Python solver, put it in a file such as
`riemann/vc_elasticity_2D_py.py`. Assuming it contains a function
`vc_elasticity_2D`:

1. Add the file to `python_sources` in `riemann/meson.build`.
2. Add `from . import vc_elasticity_2D_py` to `riemann/__init__.py`.
3. Add entries for `vc_elasticity_2D` (the function name) to `num_eqn`,
   `num_waves` and `fwave` in `riemann/static.py`.

**Links**
 - [Documentation for Riemann solvers](https://www.clawpack.org/contents.html#riemann)
