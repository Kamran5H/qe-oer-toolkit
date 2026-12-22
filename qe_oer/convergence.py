"""Cutoff and k-point convergence scans built on :mod:`qe_oer.pwinput`."""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

from .pwinput import build_pw_input
from .pwoutput import parse_pw_output
from .units import RY_TO_EV


def make_cutoff_scan(base: Dict, ecuts: Iterable[float], dual: float, outdir: str | Path) -> List[Path]:
    """Write one scf deck per ``ecutwfc``; ``ecutrho = dual * ecutwfc``."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    written = []
    for ecut in ecuts:
        spec = copy.deepcopy(base)
        spec["control"]["calculation"] = "scf"
        spec["control"]["prefix"] = f"{spec['control'].get('prefix', 'pwscf')}_ecut{ecut:g}"
        spec["system"]["ecutwfc"] = float(ecut)
        spec["system"]["ecutrho"] = float(ecut) * float(dual)
        path = out / f"ecut_{ecut:g}.in"
        path.write_text(build_pw_input(spec), encoding="utf-8")
        written.append(path)
    return written


def make_kpoint_scan(base: Dict, grids: Iterable[Sequence[int]], outdir: str | Path) -> List[Path]:
    """Write one scf deck per Monkhorst-Pack grid."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    written = []
    for grid in grids:
        spec = copy.deepcopy(base)
        tag = "x".join(str(int(g)) for g in grid)
        spec["control"]["calculation"] = "scf"
        spec["control"]["prefix"] = f"{spec['control'].get('prefix', 'pwscf')}_k{tag}"
        spec["k_points"] = {"mode": "automatic", "grid": [int(g) for g in grid],
                            "shift": spec.get("k_points", {}).get("shift", [0, 0, 0])}
        path = out / f"k_{tag}.in"
        path.write_text(build_pw_input(spec), encoding="utf-8")
        written.append(path)
    return written


def summarize(outputs: Sequence[str | Path], tolerance_mev_per_atom: float = 1.0) -> List[Tuple[str, float, float, bool]]:
    """Energy of each output relative to the last one (taken as the reference).

    Returns ``(file, energy_eV, |dE| meV/atom, converged)`` tuples in the order
    given; order the outputs from the cheapest to the most accurate setting.
    """
    results = [parse_pw_output(p) for p in outputs]
    for r in results:
        if r.final_energy_ry is None or not r.natoms:
            raise ValueError(f"{r.path}: no converged energy or atom count found")
    ref = results[-1]
    rows = []
    for r in results:
        diff = abs(r.final_energy_ry - ref.final_energy_ry) * RY_TO_EV * 1000.0 / r.natoms
        rows.append((r.path, r.final_energy_ry * RY_TO_EV, diff, diff <= tolerance_mev_per_atom))
    return rows
