# QE OER Toolkit

Tested Python helpers for **Quantum ESPRESSO (pw.x)** slab calculations and **oxygen evolution reaction (OER)** free-energy analysis with the computational hydrogen electrode.

It covers the routine parts of a DFT+U electrocatalysis project:

- **Write pw.x decks** from a JSON spec: `nat`/`ntyp` filled in, per-species `starting_magnetization`, the QE ≥ 7.1 `HUBBARD` card, and bottom slab layers fixed by height. Typos fail before you queue a job.
- **Read pw.x outputs**: final energy, total and absolute magnetisation, total force, and how the run ended (relaxed, SCF converged, SCF failed, or stopped at the time limit). A time-limited relaxation is never reported as converged.
- **Compute OER free energies**: ΔG of \*OH, \*O and \*OOH, the four step energies, the limiting step, the limiting potential and the theoretical overpotential.
- **Plot the free-energy diagram** at 0 V, 1.23 V and the limiting potential.
- **Run convergence scans**: write cutoff or k-point decks and compare the energies in meV/atom.

No dependencies except Python ≥ 3.11; matplotlib is optional and only used for plots.

![Illustrative OER free-energy diagram](examples/oer_illustrative.png)

*The diagram uses made-up energies from `examples/oer_illustrative.json` to show the output.*

## Install

```sh
git clone https://github.com/Kamran5H/qe-oer-toolkit.git
cd qe-oer-toolkit
python -m pip install ".[plot]"
```

This installs the `qe-oer` command. Without installing, run `python -m qe_oer` from the repository folder instead.

## Quick start

```sh
# 1. Write a pw.x deck (here, a demonstration NiO(001) slab with DFT+U and D3)
qe-oer make-input examples/nio_001_slab.json -o nio001.in

# 2. Run it with your own Quantum ESPRESSO installation
mpirun -np 4 pw.x -in nio001.in > nio001.out

# 3. Check how each run ended
qe-oer parse nio001.out

# 4. OER analysis from your total energies (eV), with a diagram
qe-oer oer examples/oer_illustrative.json --plot oer.png
```

Output of step 4 on the illustrative file:

```text
Adsorption free energies (eV, vs H2O/H2):
  dG(*OH) = 0.900
  dG(*O) = 2.400
  dG(*OOH) = 4.100
Reaction steps at U = 0 V (eV):
  1. * -> *OH           0.900
  2. *OH -> *O          1.500
  3. *O -> *OOH         1.700  <- limiting
  4. *OOH -> * + O2     0.820
Limiting potential U_L = 1.700 V
Theoretical overpotential = 0.470 V
Note: used default dZPE - TdS corrections (Man et al. 2011)
```

## The input spec

A spec is plain JSON. Namelists use pw.x keyword names; the toolkit adds `nat` and `ntyp`.

```json
{
  "control": {"calculation": "relax", "prefix": "slab", "pseudo_dir": "./pseudo"},
  "system": {"ibrav": 0, "ecutwfc": 60.0, "ecutrho": 480.0, "nspin": 2,
             "starting_magnetization": {"Ni": 0.5}},
  "electrons": {"conv_thr": 1e-7},
  "species": [["Ni", 58.6934, "Ni.pbe-spn-kjpaw_psl.1.0.0.UPF"], ["O", 15.9994, "O.pbe-n-kjpaw_psl.1.0.0.UPF"]],
  "cell_parameters": {"units": "angstrom", "vectors": [[2.95, 0, 0], [0, 2.95, 0], [0, 0, 26.0]]},
  "atomic_positions": {"units": "angstrom", "atoms": [["Ni", 0, 0, 0], ["O", 1.475, 1.475, 0]]},
  "fix_below": 3.0,
  "k_points": {"mode": "automatic", "grid": [8, 8, 1], "shift": [0, 0, 0]},
  "hubbard": {"projector": "ortho-atomic", "U": {"Ni-3d": 6.0}}
}
```

- `starting_magnetization`, `starting_charge`, `angle1` and `angle2` can be given per species name; they become `key(i)` in species order.
- `fix_below` (Å) adds `0 0 0` to every atom below that height, to freeze the bottom of a slab.
- `hubbard` writes the QE ≥ 7.1 card (`U`, `J0` or `V` entries). For older QE versions, use the legacy `lda_plus_u` keywords in `system` instead.

## OER model

Four proton-coupled electron transfers on one site:

| Step | Reaction |
| :-- | :-- |
| 1 | H₂O + \* → \*OH + (H⁺ + e⁻) |
| 2 | \*OH → \*O + (H⁺ + e⁻) |
| 3 | \*O + H₂O → \*OOH + (H⁺ + e⁻) |
| 4 | \*OOH → \* + O₂ + (H⁺ + e⁻) |

Adsorption energies are referenced to H₂O and H₂, so ΔG(\*OH) = E(\*OH) − E(\*) − [E(H₂O) − ½E(H₂)] + (ΔZPE − TΔS), and likewise for \*O and \*OOH. Step 4 uses the experimental 4.92 eV for 2 H₂O → O₂ + 2 H₂, which avoids the DFT error of the O₂ molecule. The theoretical overpotential is max(ΔGᵢ)/e − 1.23 V.

The energies file needs `slab`, `OH`, `O`, `OOH`, `H2O` and `H2` total energies in eV, all from identical settings. Default ΔZPE − TΔS corrections are 0.35, 0.05 and 0.40 eV for \*OH, \*O and \*OOH (Man et al. 2011); pass your own from vibrational calculations with `"corrections": {"OH": ..., "O": ..., "OOH": ...}`. If \*OOH is missing or will not stay bound, `--scaling-ooh` estimates it as ΔG(\*OH) + 3.2 eV and says so in the output.

## Convergence scans

```sh
qe-oer scan examples/nio_001_slab.json ecut_scan --ecut 40 50 60 70 --dual 8
qe-oer scan examples/nio_001_slab.json k_scan --kgrid 4x4x1 6x6x1 8x8x1
# run the decks, then compare each against the last (most accurate) one:
qe-oer converge ecut_scan/ecut_40.out ecut_scan/ecut_50.out ecut_scan/ecut_60.out ecut_scan/ecut_70.out --tol 1
```

## Python API

```python
from qe_oer import build_pw_input, parse_pw_output, oer_from_energies

run = parse_pw_output("slab_OH.out")
print(run.status, run.final_energy_ev, run.total_magnetization)

result = oer_from_energies({"slab": -1.0e4, "OH": -10010.285, "O": -10005.10,
                            "OOH": -10014.585, "H2O": -14.22, "H2": -6.77})
print(result.summary())
```

## Tests

```sh
python -m pip install ".[dev]"
python -m pytest
```

The tests cover deck generation and validation, output parsing (including time-limited and failed runs), the OER arithmetic checked by hand, the CLI and the convergence summary. They run on every push in GitHub Actions on Python 3.11 and 3.13.

## References

- J. K. Nørskov et al., *J. Phys. Chem. B* **108**, 17886 (2004): computational hydrogen electrode.
- J. Rossmeisl, Z.-W. Qu, H. Zhu, G.-J. Kroes, J. K. Nørskov, *J. Electroanal. Chem.* **607**, 83 (2007): OER on oxide surfaces.
- I. C. Man et al., *ChemCatChem* **3**, 1159 (2011): universal scaling and standard corrections.
- P. Giannozzi et al., *J. Phys.: Condens. Matter* **29**, 465901 (2017): Quantum ESPRESSO.

## Author

Muhammad Kamran Ashraf, MPhil Chemistry, Quaid-i-Azam University, Islamabad. I use these tools in my spin-polarised DFT+U work on metal–organic framework electrocatalysts.

[Portfolio](https://kamranashraf.is-a.dev/) · [ORCID](https://orcid.org/0009-0003-2997-2954) · [LinkedIn](https://www.linkedin.com/in/kamran-ashraf-762a21363/)

## Licence

MIT, see [LICENSE](LICENSE).
