import copy
import json
from pathlib import Path

import pytest

from qe_oer.pwinput import SpecError, build_pw_input, fortran_value

ROOT = Path(__file__).resolve().parents[1]
SPEC = json.loads((ROOT / "examples" / "nio_001_slab.json").read_text())


def test_fortran_values():
    assert fortran_value(True) == ".true."
    assert fortran_value(False) == ".false."
    assert fortran_value(3) == "3"
    assert fortran_value(60.0) == "60.0"
    assert fortran_value(1e-7) == "1d-07"
    assert fortran_value("relax") == "'relax'"


def test_example_deck_has_counts_cards_and_fixed_layers():
    text = build_pw_input(SPEC)
    assert "  nat = 8" in text and "  ntyp = 2" in text
    assert "  starting_magnetization(1) = 0.5" in text
    assert "starting_magnetization = " not in text
    assert "CELL_PARAMETERS angstrom" in text
    assert "K_POINTS automatic\n  8 8 1 0 0 0" in text
    assert "HUBBARD ortho-atomic\n  U Ni-3d 6.0" in text
    positions = text.split("ATOMIC_POSITIONS angstrom\n")[1].split("\n\n")[0].splitlines()
    assert len(positions) == 8
    fixed = [line for line in positions if line.endswith("0 0 0")]
    assert len(fixed) == 4  # the two bottom layers (z < 3.0 A)
    assert text.index("&CONTROL") < text.index("&SYSTEM") < text.index("&ELECTRONS") < text.index("&IONS")


def test_relax_without_ions_gets_an_ions_namelist():
    spec = copy.deepcopy(SPEC)
    spec.pop("ions")
    assert "&IONS\n/" in build_pw_input(spec)


@pytest.mark.parametrize(
    "mutate, message",
    [
        (lambda s: s["atomic_positions"]["atoms"].append(["Fe", 0, 0, 9]), "not declared"),
        (lambda s: s["system"].__setitem__("nat", 5), "nat"),
        (lambda s: s["hubbard"]["U"].__setitem__("Co-3d", 3.0), "unknown species"),
        (lambda s: s["k_points"].__setitem__("grid", [0, 4, 1]), "positive"),
        (lambda s: s["species"].append(["Ni", 58.69, "x.UPF"]), "twice"),
        (lambda s: s.pop("cell_parameters"), "cell_parameters"),
        (lambda s: s["system"].__setitem__("starting_magnetization", {"Fe": 1.0}), "unknown species"),
    ],
)
def test_bad_specs_fail_loudly(mutate, message):
    spec = copy.deepcopy(SPEC)
    mutate(spec)
    with pytest.raises(SpecError, match=message):
        build_pw_input(spec)
