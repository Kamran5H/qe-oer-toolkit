"""Build pw.x input decks from a plain JSON/dict specification.

The generator fills in ``nat`` and ``ntyp``, maps per-species settings such as
``starting_magnetization`` onto species indices, writes the QE >= 7.1
``HUBBARD`` card, and can fix the bottom layers of a slab. It checks the
specification before writing anything, so a typo fails loudly instead of
producing a deck that pw.x rejects hours later in a queue.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Sequence

NAMELIST_ORDER = ("control", "system", "electrons", "ions", "cell")
# Per-species keys that pw.x indexes as key(i) with i the ATOMIC_SPECIES order.
PER_SPECIES_KEYS = {
    "starting_magnetization",
    "starting_charge",
    "angle1",
    "angle2",
}
HUBBARD_PROJECTORS = {"atomic", "ortho-atomic", "norm-atomic", "wf", "pseudo"}


class SpecError(ValueError):
    """Raised when an input specification is inconsistent."""


def load_spec(path: str | Path) -> Dict[str, Any]:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def fortran_value(value: Any) -> str:
    """Format a Python value the way a Fortran namelist expects it."""
    if isinstance(value, bool):
        return ".true." if value else ".false."
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        text = repr(value)
        return text.replace("e", "d") if "e" in text else text
    if isinstance(value, str):
        if value.startswith(".") and value.endswith(".") and value.lower() in (".true.", ".false."):
            return value
        return "'" + value.replace("'", "''") + "'"
    raise SpecError(f"unsupported namelist value {value!r} ({type(value).__name__})")


def _species_labels(spec: Dict[str, Any]) -> List[str]:
    species = spec.get("species")
    if not species:
        raise SpecError("'species' must list [label, mass, pseudopotential] entries")
    labels = []
    for entry in species:
        if len(entry) != 3:
            raise SpecError(f"species entry {entry!r} must be [label, mass, pseudopotential]")
        label, mass, pseudo = entry
        if not isinstance(mass, (int, float)) or mass <= 0:
            raise SpecError(f"species {label!r} needs a positive mass")
        if not str(pseudo).strip():
            raise SpecError(f"species {label!r} needs a pseudopotential file name")
        if label in labels:
            raise SpecError(f"species {label!r} is listed twice")
        labels.append(label)
    return labels


def _atoms(spec: Dict[str, Any], labels: Sequence[str]) -> List[list]:
    block = spec.get("atomic_positions")
    if not block or not block.get("atoms"):
        raise SpecError("'atomic_positions' needs 'units' and a non-empty 'atoms' list")
    atoms = []
    for atom in block["atoms"]:
        if len(atom) not in (4, 7):
            raise SpecError(f"atom {atom!r} must be [label, x, y, z] or [label, x, y, z, fx, fy, fz]")
        if atom[0] not in labels:
            raise SpecError(f"atom label {atom[0]!r} is not declared in 'species'")
        atoms.append(list(atom))
    fix_below = spec.get("fix_below")
    if fix_below is not None:
        if block.get("units", "").lower() != "angstrom":
            raise SpecError("'fix_below' needs atomic_positions in angstrom")
        atoms = [atom[:4] + [0, 0, 0] if float(atom[3]) < float(fix_below) else atom for atom in atoms]
    return atoms


def _namelists(spec: Dict[str, Any], labels: Sequence[str], nat: int) -> Dict[str, Dict[str, Any]]:
    out: Dict[str, Dict[str, Any]] = {}
    for name in NAMELIST_ORDER:
        if name in spec:
            out[name] = dict(spec[name])
    if "control" not in out or "system" not in out or "electrons" not in out:
        raise SpecError("'control', 'system' and 'electrons' namelists are required")
    system = out["system"]
    for key, expected in (("nat", nat), ("ntyp", len(labels))):
        if key in system and system[key] != expected:
            raise SpecError(f"system.{key} = {system[key]} but the structure has {expected}")
        system[key] = expected
    # Expand {"Ni": 0.5} style per-species settings into key(i) entries.
    for name, block in out.items():
        for key in list(block):
            if key in PER_SPECIES_KEYS and isinstance(block[key], dict):
                mapping = block.pop(key)
                for label, val in mapping.items():
                    if label not in labels:
                        raise SpecError(f"{name}.{key} names unknown species {label!r}")
                    block[f"{key}({labels.index(label) + 1})"] = val
    calc = out["control"].get("calculation", "scf")
    if calc in ("relax", "md", "vc-relax", "vc-md") and "ions" not in out:
        out["ions"] = {}
    if calc in ("vc-relax", "vc-md") and "cell" not in out:
        out["cell"] = {}
    return out


def _hubbard_card(spec: Dict[str, Any], labels: Sequence[str]) -> List[str]:
    hub = spec.get("hubbard")
    if not hub:
        return []
    projector = hub.get("projector", "ortho-atomic")
    if projector not in HUBBARD_PROJECTORS:
        raise SpecError(f"unknown Hubbard projector {projector!r}")
    lines = [f"HUBBARD {projector}"]
    for kind in ("U", "J0", "V"):
        for manifold, value in hub.get(kind, {}).items():
            species = manifold.split("-")[0]
            if species not in labels:
                raise SpecError(f"Hubbard {kind} entry {manifold!r} names unknown species {species!r}")
            if "-" not in manifold:
                raise SpecError(f"Hubbard manifold {manifold!r} must look like 'Ni-3d'")
            lines.append(f"  {kind} {manifold} {float(value)}")
    if len(lines) == 1:
        raise SpecError("'hubbard' is present but has no U/J0/V values")
    return lines


def _k_points(spec: Dict[str, Any]) -> List[str]:
    kp = spec.get("k_points", {"mode": "gamma"})
    mode = kp.get("mode", "automatic")
    if mode == "gamma":
        return ["K_POINTS gamma"]
    if mode == "automatic":
        grid = kp.get("grid")
        shift = kp.get("shift", [0, 0, 0])
        if not grid or len(grid) != 3 or any(int(g) < 1 for g in grid):
            raise SpecError("k_points.grid must be three positive integers")
        if len(shift) != 3 or any(s not in (0, 1) for s in shift):
            raise SpecError("k_points.shift must be three values of 0 or 1")
        return ["K_POINTS automatic", "  " + " ".join(str(int(v)) for v in list(grid) + list(shift))]
    raise SpecError(f"unsupported k_points mode {mode!r} (use 'automatic' or 'gamma')")


def build_pw_input(spec: Dict[str, Any]) -> str:
    """Return the text of a pw.x input deck for ``spec``."""
    labels = _species_labels(spec)
    atoms = _atoms(spec, labels)
    namelists = _namelists(spec, labels, len(atoms))
    lines: List[str] = []
    for name, block in namelists.items():
        lines.append(f"&{name.upper()}")
        for key, value in block.items():
            lines.append(f"  {key} = {fortran_value(value)}")
        lines.append("/")
    lines.append("")
    lines.append("ATOMIC_SPECIES")
    for label, mass, pseudo in spec["species"]:
        lines.append(f"  {label} {float(mass)} {pseudo}")
    lines.append("")
    ibrav = namelists["system"].get("ibrav")
    if ibrav == 0:
        cell = spec.get("cell_parameters")
        if not cell or len(cell.get("vectors", [])) != 3:
            raise SpecError("ibrav = 0 needs 'cell_parameters' with three vectors")
        lines.append(f"CELL_PARAMETERS {cell.get('units', 'angstrom')}")
        for vec in cell["vectors"]:
            if len(vec) != 3:
                raise SpecError("each cell vector needs three components")
            lines.append("  " + "  ".join(f"{float(c):.10f}" for c in vec))
        lines.append("")
    elif ibrav is None:
        raise SpecError("system.ibrav is required")
    lines.append(f"ATOMIC_POSITIONS {spec['atomic_positions'].get('units', 'angstrom')}")
    for atom in atoms:
        coords = "  ".join(f"{float(c):.10f}" for c in atom[1:4])
        flags = "" if len(atom) == 4 else "  " + " ".join(str(int(f)) for f in atom[4:])
        lines.append(f"  {atom[0]}  {coords}{flags}")
    lines.append("")
    lines.extend(_k_points(spec))
    hubbard = _hubbard_card(spec, labels)
    if hubbard:
        lines.append("")
        lines.extend(hubbard)
    return "\n".join(lines) + "\n"
