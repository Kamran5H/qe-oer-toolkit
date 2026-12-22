from pathlib import Path

import pytest

from qe_oer.pwoutput import parse_pw_output
from qe_oer.units import RY_TO_EV

DATA = Path(__file__).parent / "data"


def test_scf_converged():
    r = parse_pw_output(DATA / "scf_converged.out")
    assert r.version == "7.3.1"
    assert r.natoms == 2
    assert r.energies_ry == [-331.12345678]
    assert r.final_energy_ry == -331.12345678
    assert r.final_energy_ev == pytest.approx(-331.12345678 * RY_TO_EV)
    assert r.total_magnetization == 2.00 and r.absolute_magnetization == 2.06
    assert r.status == "scf-converged"


def test_relax_converged_uses_final_energy():
    r = parse_pw_output(DATA / "relax_converged.out")
    assert r.relax_converged
    assert r.final_energy_ry == -2650.41
    assert r.total_forces == [0.02, 0.0008]
    assert r.scf_cycles_converged == 2
    assert r.status == "relax-converged"


def test_time_limited_relax_is_not_reported_as_converged():
    r = parse_pw_output(DATA / "relax_timelimit.out")
    assert r.time_limited and not r.relax_converged
    assert r.status == "stopped-at-time-limit"
    assert r.final_energy_ry == -2650.38
    assert r.total_magnetization == 7.98


def test_failed_scf():
    r = parse_pw_output(DATA / "scf_failed.out")
    assert r.scf_failed
    assert r.final_energy_ry is None
    assert r.status == "scf-not-converged"
