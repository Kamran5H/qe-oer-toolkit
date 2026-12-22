"""Command line entry point: ``qe-oer <command>`` or ``python -m qe_oer <command>``."""

from __future__ import annotations

import argparse
import json
import sys
from typing import List, Optional

from .convergence import make_cutoff_scan, make_kpoint_scan, summarize
from .oer import oer_from_energies
from .pwinput import SpecError, build_pw_input, load_spec
from .pwoutput import parse_pw_output


def _make_input(args) -> int:
    text = build_pw_input(load_spec(args.spec))
    if args.output:
        with open(args.output, "w", encoding="utf-8") as fh:
            fh.write(text)
        print(f"wrote {args.output}")
    else:
        sys.stdout.write(text)
    return 0


def _parse(args) -> int:
    rows = [parse_pw_output(p) for p in args.outputs]
    if args.json:
        print(json.dumps([r.to_dict() for r in rows], indent=2))
        return 0
    for r in rows:
        energy = "n/a" if r.final_energy_ev is None else f"{r.final_energy_ev:.6f} eV"
        mag = "n/a" if r.total_magnetization is None else f"{r.total_magnetization:.2f}"
        force = f"{r.total_forces[-1]:.4f}" if r.total_forces else "n/a"
        print(f"{r.path}: {r.status}; E = {energy}; total mag = {mag} muB; last total force = {force} Ry/bohr")
    return 0


def _oer(args) -> int:
    data = load_spec(args.energies)
    energies = data["energies_ev"]
    result = oer_from_energies(energies, data.get("corrections"), args.scaling_ooh or "OOH" not in energies)
    print(result.summary())
    if args.plot:
        from .plot import plot_free_energy

        plot_free_energy(result, args.plot, title=data.get("title"))
        print(f"wrote {args.plot}")
    return 0


def _scan(args) -> int:
    base = load_spec(args.spec)
    if args.ecut:
        files = make_cutoff_scan(base, args.ecut, args.dual, args.outdir)
    else:
        grids = [[int(x) for x in g.split("x")] for g in args.kgrid]
        files = make_kpoint_scan(base, grids, args.outdir)
    for f in files:
        print(f"wrote {f}")
    return 0


def _summary(args) -> int:
    for path, energy, diff, ok in summarize(args.outputs, args.tol):
        print(f"{path}: E = {energy:.6f} eV; |dE| = {diff:.3f} meV/atom vs last; {'converged' if ok else 'not converged'}")
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(prog="qe-oer", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("make-input", help="write a pw.x deck from a JSON spec")
    p.add_argument("spec")
    p.add_argument("-o", "--output")
    p.set_defaults(func=_make_input)

    p = sub.add_parser("parse", help="summarise pw.x output files")
    p.add_argument("outputs", nargs="+")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_parse)

    p = sub.add_parser("oer", help="OER free energies and overpotential from total energies")
    p.add_argument("energies", help="JSON with 'energies_ev' (and optional 'corrections', 'title')")
    p.add_argument("--plot", help="save a free-energy diagram (PNG/PDF/SVG)")
    p.add_argument("--scaling-ooh", action="store_true", help="estimate *OOH from the scaling relation")
    p.set_defaults(func=_oer)

    p = sub.add_parser("scan", help="write cutoff or k-point convergence decks")
    p.add_argument("spec")
    p.add_argument("outdir")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--ecut", type=float, nargs="+", help="ecutwfc values in Ry")
    g.add_argument("--kgrid", nargs="+", help="grids such as 2x2x1 4x4x1")
    p.add_argument("--dual", type=float, default=8.0, help="ecutrho / ecutwfc (8 suits PAW/USPP)")
    p.set_defaults(func=_scan)

    p = sub.add_parser("converge", help="compare scan outputs against the last (most accurate) one")
    p.add_argument("outputs", nargs="+")
    p.add_argument("--tol", type=float, default=1.0, help="tolerance in meV/atom")
    p.set_defaults(func=_summary)

    args = ap.parse_args(argv)
    try:
        return args.func(args)
    except (SpecError, KeyError, ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
