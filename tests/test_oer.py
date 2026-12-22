import json
from pathlib import Path

import pytest

from qe_oer.oer import oer_from_dG, oer_from_energies

ROOT = Path(__file__).resolve().parents[1]


def test_ideal_catalyst_has_zero_overpotential():
    r = oer_from_dG(1.23, 2.46, 3.69)
    assert r.steps == pytest.approx([1.23] * 4)
    assert r.overpotential == pytest.approx(0.0)


def test_steps_always_sum_to_4_92():
    r = oer_from_dG(0.8, 2.3, 3.6)
    assert sum(r.steps) == pytest.approx(4.92)
    assert r.steps == pytest.approx([0.8, 1.5, 1.3, 1.32])
    assert r.limiting_step == 2
    assert r.overpotential == pytest.approx(1.5 - 1.23)


def test_illustrative_example_by_hand():
    data = json.loads((ROOT / "examples" / "oer_illustrative.json").read_text())
    r = oer_from_energies(data["energies_ev"])
    # Built so that dG(*OH) = 0.90, dG(*O) = 2.40, dG(*OOH) = 4.10 eV.
    assert r.dG_ads["OH"] == pytest.approx(0.90)
    assert r.dG_ads["O"] == pytest.approx(2.40)
    assert r.dG_ads["OOH"] == pytest.approx(4.10)
    assert r.steps == pytest.approx([0.90, 1.50, 1.70, 0.82])
    assert r.limiting_step == 3
    assert r.overpotential == pytest.approx(0.47)


def test_scaling_relation_when_ooh_missing():
    e = {"slab": -100.0, "OH": -110.0, "O": -104.0, "H2O": -14.0, "H2": -6.8}
    r = oer_from_energies(e, use_scaling_for_ooh=True)
    assert r.dG_ads["OOH"] == pytest.approx(r.dG_ads["OH"] + 3.2)
    assert any("scaling" in n for n in r.notes)


def test_custom_corrections_and_errors():
    e = {"slab": -100.0, "OH": -110.0, "O": -104.0, "OOH": -114.0, "H2O": -14.0, "H2": -6.8}
    base = oer_from_energies(e)
    zero = oer_from_energies(e, {"OH": 0.0, "O": 0.0, "OOH": 0.0})
    assert base.dG_ads["OH"] - zero.dG_ads["OH"] == pytest.approx(0.35)
    with pytest.raises(KeyError):
        oer_from_energies({"slab": 1.0})
    with pytest.raises(KeyError):
        oer_from_energies(e, {"OOOH": 1.0})
