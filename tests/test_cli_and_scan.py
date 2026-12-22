import json
import shutil
from pathlib import Path

import pytest

from qe_oer.cli import main
from qe_oer.convergence import summarize

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(__file__).parent / "data"


def test_make_input_cli(tmp_path, capsys):
    out = tmp_path / "pw.in"
    assert main(["make-input", str(ROOT / "examples" / "nio_001_slab.json"), "-o", str(out)]) == 0
    assert "HUBBARD ortho-atomic" in out.read_text()


def test_parse_cli_json(capsys):
    assert main(["parse", str(DATA / "relax_converged.out"), "--json"]) == 0
    rows = json.loads(capsys.readouterr().out)
    assert rows[0]["status"] == "relax-converged"


def test_oer_cli_with_plot(tmp_path, capsys):
    pytest.importorskip("matplotlib")
    png = tmp_path / "oer.png"
    assert main(["oer", str(ROOT / "examples" / "oer_illustrative.json"), "--plot", str(png)]) == 0
    out = capsys.readouterr().out
    assert "Theoretical overpotential = 0.470 V" in out
    assert png.stat().st_size > 10_000


def test_scan_writes_decks(tmp_path):
    spec = str(ROOT / "examples" / "nio_001_slab.json")
    assert main(["scan", spec, str(tmp_path / "ecut"), "--ecut", "40", "50", "--dual", "8"]) == 0
    deck = (tmp_path / "ecut" / "ecut_50.in").read_text()
    assert "ecutwfc = 50.0" in deck and "ecutrho = 400.0" in deck and "calculation = 'scf'" in deck
    assert main(["scan", spec, str(tmp_path / "k"), "--kgrid", "4x4x1"]) == 0
    assert "  4 4 1 0 0 0" in (tmp_path / "k" / "k_4x4x1.in").read_text()


def test_convergence_summary(tmp_path):
    a = tmp_path / "a.out"
    b = tmp_path / "b.out"
    shutil.copy(DATA / "scf_converged.out", a)
    b.write_text((DATA / "scf_converged.out").read_text().replace("-331.12345678", "-331.12360378"))
    rows = summarize([a, b], tolerance_mev_per_atom=1.0)
    # 0.000147 Ry over 2 atoms = 1.0 meV/atom
    assert rows[0][2] == pytest.approx(0.000147 * 13.605693122994 * 1000 / 2)
    assert rows[1][2] == 0.0 and rows[1][3]


def test_bad_spec_returns_error_code(tmp_path, capsys):
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({"species": []}))
    assert main(["make-input", str(bad)]) == 2
    assert "error:" in capsys.readouterr().err
