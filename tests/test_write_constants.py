"""Tests for riemann/write_constants.py, which generates the
<solver>_constants.py modules from the Fortran solver headers."""

import os

import pytest

from clawpack.riemann import write_constants as wc


def test_constants_modules_are_up_to_date():
    """Every constants module equals what write_constants.py generates from
    its solver's header.  To fix a failure, edit the header and run
    `python riemann/write_constants.py`."""
    expected, _ = wc.generate()
    stale = [os.path.basename(path) for path, text in expected.items()
             if not os.path.exists(path) or open(path).read() != text]
    assert not stale, f"out of date: {stale}"


@pytest.mark.parametrize("module, source", [
    ("acoustics_1D", "rp1_acoustics.f90"),
    ("euler_mapgrid_3D", "rpn3_euler_mapgrid.f90"),
    ("acoustics_2D_ptwise", "rpn2_acoustics_ptwise.f90"),
])
def test_source_file_name(module, source):
    assert wc.source_file(module) == source


GOOD = """\
! waves: 2
! equations: 2
! aux fields: 1

! Conserved quantities:
!       1 pressure
!       2 velocity

! Auxiliary variables:
!       1 impedance

! Split the jump in q into waves:
"""


def test_parse_header(tmp_path):
    path = tmp_path / "rp1_x.f90"
    path.write_text(GOOD)
    info = wc.parse_header(str(path))
    assert info == {"num_waves": 2, "num_eqn": 2, "num_aux": 1,
                    "q": ["pressure", "velocity"], "aux": ["impedance"]}
    assert wc.module_text(info) == (
        "num_waves = 2\nnum_eqn   = 2\nnum_aux   = 1\n\n"
        "# Conserved quantities\npressure = 0\nvelocity = 1\n\n"
        "# Auxiliary variables\nimpedance = 0\n")


@pytest.mark.parametrize("old, new, message", [
    ("1 pressure", "1 specific volume", "not a Python identifier"),
    ("2 velocity", "3 velocity", "field number 3, expected 2"),
    ("! waves: 2\n", "", 'no "waves:" line'),
    ("! equations: 2", "! equations: 3", "but 2 conserved quantities"),
    ("! aux fields: 1", "! aux fields: 2", "but 1 auxiliary variables"),
])
def test_parse_header_rejects_bad_headers(tmp_path, old, new, message):
    path = tmp_path / "rp1_x.f90"
    assert old in GOOD
    path.write_text(GOOD.replace(old, new))
    with pytest.raises(ValueError, match=message):
        wc.parse_header(str(path))


def test_file_without_header_is_ignored(tmp_path):
    path = tmp_path / "rp1_x.f90"
    path.write_text("! Riemann solver for the shallow water equations:\n")
    assert wc.parse_header(str(path)) is None
