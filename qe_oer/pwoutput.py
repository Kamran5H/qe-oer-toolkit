"""Read the results that matter from a pw.x output file.

Works on finished, crashed and still-running outputs: it reports what the file
actually contains and says how the run ended, so a time-limited relaxation is
never mistaken for a converged one.
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import List, Optional

from .units import RY_TO_EV

_FLOAT = r"[-+]?\d+\.\d*(?:[eEdD][-+]?\d+)?"
RE_VERSION = re.compile(r"Program PWSCF v\.(\S+) starts")
RE_NAT = re.compile(r"number of atoms/cell\s*=\s*(\d+)")
RE_ETOT = re.compile(rf"^!\s+total energy\s+=\s+({_FLOAT})\s+Ry", re.M)
RE_FINAL = re.compile(rf"^\s*Final (?:energy|enthalpy)\s+=\s+({_FLOAT})\s+Ry", re.M)
RE_TOTMAG = re.compile(rf"total magnetization\s+=\s+({_FLOAT})\s+Bohr mag/cell")
RE_ABSMAG = re.compile(rf"absolute magnetization\s+=\s+({_FLOAT})\s+Bohr mag/cell")
RE_SCF_OK = re.compile(r"convergence has been achieved in\s+(\d+)\s+iterations")
RE_SCF_FAIL = re.compile(r"convergence NOT achieved after\s+(\d+)\s+iterations")
RE_FORCE = re.compile(rf"Total force\s+=\s+({_FLOAT})")
RE_BFGS_OK = re.compile(r"bfgs converged in\s+(\d+)\s+scf cycles and\s+(\d+)\s+bfgs steps")
RE_CALC = re.compile(r"calculation\s*=\s*'([^']+)'")


def _f(text: str) -> float:
    return float(text.replace("d", "e").replace("D", "e"))


@dataclass
class PWResult:
    path: str
    version: Optional[str] = None
    natoms: Optional[int] = None
    energies_ry: List[float] = field(default_factory=list)
    final_energy_ry: Optional[float] = None
    total_magnetization: Optional[float] = None
    absolute_magnetization: Optional[float] = None
    scf_cycles_converged: int = 0
    scf_failed: bool = False
    total_forces: List[float] = field(default_factory=list)
    relax_converged: bool = False
    time_limited: bool = False
    job_done: bool = False

    @property
    def final_energy_ev(self) -> Optional[float]:
        return None if self.final_energy_ry is None else self.final_energy_ry * RY_TO_EV

    @property
    def status(self) -> str:
        """One word on how the run ended."""
        if self.relax_converged:
            return "relax-converged"
        if self.scf_failed:
            return "scf-not-converged"
        if self.time_limited:
            return "stopped-at-time-limit"
        if self.job_done and self.energies_ry and not self.total_forces:
            return "scf-converged"
        if self.job_done and self.energies_ry:
            return "finished-not-relaxed"
        if self.energies_ry:
            return "incomplete"
        return "no-energy"

    def to_dict(self) -> dict:
        data = asdict(self)
        data["final_energy_ev"] = self.final_energy_ev
        data["status"] = self.status
        return data


def parse_pw_output(path: str | Path) -> PWResult:
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    return parse_pw_text(text, str(path))


def parse_pw_text(text: str, path: str = "<text>") -> PWResult:
    res = PWResult(path=path)
    if m := RE_VERSION.search(text):
        res.version = m.group(1)
    if m := RE_NAT.search(text):
        res.natoms = int(m.group(1))
    res.energies_ry = [_f(x) for x in RE_ETOT.findall(text)]
    finals = RE_FINAL.findall(text)
    res.relax_converged = bool(RE_BFGS_OK.search(text)) and "End of BFGS Geometry Optimization" in text
    if finals and res.relax_converged:
        res.final_energy_ry = _f(finals[-1])
    elif res.energies_ry:
        res.final_energy_ry = res.energies_ry[-1]
    if mags := RE_TOTMAG.findall(text):
        res.total_magnetization = _f(mags[-1])
    if mags := RE_ABSMAG.findall(text):
        res.absolute_magnetization = _f(mags[-1])
    res.scf_cycles_converged = len(RE_SCF_OK.findall(text))
    res.scf_failed = bool(RE_SCF_FAIL.search(text))
    res.total_forces = [_f(x) for x in RE_FORCE.findall(text)]
    res.time_limited = "Maximum CPU time exceeded" in text
    res.job_done = "JOB DONE." in text
    return res
