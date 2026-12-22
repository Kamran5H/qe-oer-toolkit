"""Oxygen evolution reaction (OER) free energies with the computational hydrogen electrode.

Four proton-coupled electron transfers on one active site (*):

    1.  H2O + *    ->  *OH  + (H+ + e-)
    2.  *OH        ->  *O   + (H+ + e-)
    3.  *O  + H2O  ->  *OOH + (H+ + e-)
    4.  *OOH       ->  *    + O2 + (H+ + e-)

Adsorption free energies are referenced to H2O and H2 (Norskov et al.,
J. Phys. Chem. B 108, 17886 (2004)); step 4 uses the experimental 4.92 eV for
2 H2O -> O2 + 2 H2 instead of the poorly described DFT O2 molecule. The
theoretical overpotential is max(dG_i)/e - 1.23 V (Rossmeisl et al.,
J. Electroanal. Chem. 607, 83 (2007); Man et al., ChemCatChem 3, 1159 (2011)).

The default zero-point and entropy corrections (dZPE - TdS: *OH 0.35, *O 0.05,
*OOH 0.40 eV) are the commonly used values from Man et al. (2011). Pass your
own when you have computed vibrational frequencies.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional

from .units import DG_WATER_SPLITTING, E_OER_EQ

DEFAULT_CORRECTIONS = {"OH": 0.35, "O": 0.05, "OOH": 0.40}
#: Universal scaling relation dG(*OOH) ~ dG(*OH) + 3.2 eV (Man et al. 2011).
OOH_OH_SCALING = 3.2
STEP_LABELS = ["* -> *OH", "*OH -> *O", "*O -> *OOH", "*OOH -> * + O2"]


@dataclass
class OERResult:
    dG_ads: Dict[str, float]
    steps: List[float]
    overpotential: float
    limiting_step: int
    limiting_potential: float
    notes: List[str] = field(default_factory=list)

    def summary(self) -> str:
        lines = ["Adsorption free energies (eV, vs H2O/H2):"]
        for key in ("OH", "O", "OOH"):
            lines.append(f"  dG(*{key}) = {self.dG_ads[key]:.3f}")
        lines.append("Reaction steps at U = 0 V (eV):")
        for i, (label, val) in enumerate(zip(STEP_LABELS, self.steps), start=1):
            mark = "  <- limiting" if i == self.limiting_step else ""
            lines.append(f"  {i}. {label:<16} {val:7.3f}{mark}")
        lines.append(f"Limiting potential U_L = {self.limiting_potential:.3f} V")
        lines.append(f"Theoretical overpotential = {self.overpotential:.3f} V")
        lines.extend(f"Note: {n}" for n in self.notes)
        return "\n".join(lines)


def adsorption_energies(e_slab: float, e_oh: float, e_o: float, e_ooh: Optional[float],
                        e_h2o: float, e_h2: float) -> Dict[str, Optional[float]]:
    """DFT adsorption energies (eV) referenced to H2O and H2."""
    out: Dict[str, Optional[float]] = {
        "OH": e_oh - e_slab - (e_h2o - 0.5 * e_h2),
        "O": e_o - e_slab - (e_h2o - e_h2),
        "OOH": None,
    }
    if e_ooh is not None:
        out["OOH"] = e_ooh - e_slab - (2.0 * e_h2o - 1.5 * e_h2)
    return out


def oer_from_dG(dG_oh: float, dG_o: float, dG_ooh: float, notes: Optional[List[str]] = None) -> OERResult:
    steps = [dG_oh, dG_o - dG_oh, dG_ooh - dG_o, DG_WATER_SPLITTING - dG_ooh]
    worst = max(range(4), key=lambda i: steps[i])
    return OERResult(
        dG_ads={"OH": dG_oh, "O": dG_o, "OOH": dG_ooh},
        steps=steps,
        overpotential=steps[worst] - E_OER_EQ,
        limiting_step=worst + 1,
        limiting_potential=steps[worst],
        notes=list(notes or []),
    )


def oer_from_energies(energies: Dict[str, float], corrections: Optional[Dict[str, float]] = None,
                      use_scaling_for_ooh: bool = False) -> OERResult:
    """Compute OER free energies from total energies in eV.

    ``energies`` needs keys ``slab``, ``OH``, ``O``, ``H2O``, ``H2`` and, unless
    ``use_scaling_for_ooh`` is true, ``OOH``. All values are DFT total energies
    from the same settings (cutoffs, pseudopotentials, U, dispersion).
    """
    required = ["slab", "OH", "O", "H2O", "H2"] + ([] if use_scaling_for_ooh else ["OOH"])
    missing = [k for k in required if k not in energies]
    if missing:
        raise KeyError(f"missing energies: {', '.join(missing)}")
    corr = dict(DEFAULT_CORRECTIONS)
    notes: List[str] = []
    if corrections:
        unknown = set(corrections) - set(corr)
        if unknown:
            raise KeyError(f"unknown correction keys: {', '.join(sorted(unknown))}")
        corr.update(corrections)
    else:
        notes.append("used default dZPE - TdS corrections (Man et al. 2011)")
    dE = adsorption_energies(energies["slab"], energies["OH"], energies["O"], energies.get("OOH"),
                             energies["H2O"], energies["H2"])
    dG_oh = dE["OH"] + corr["OH"]
    dG_o = dE["O"] + corr["O"]
    if use_scaling_for_ooh or dE["OOH"] is None:
        dG_ooh = dG_oh + OOH_OH_SCALING
        notes.append("dG(*OOH) estimated from the scaling relation dG(*OH) + 3.2 eV, not computed")
    else:
        dG_ooh = dE["OOH"] + corr["OOH"]
    return oer_from_dG(dG_oh, dG_o, dG_ooh, notes)
