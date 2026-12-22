"""Small, tested helpers for Quantum ESPRESSO (pw.x) slab work and OER free-energy analysis."""

from .oer import OERResult, oer_from_energies
from .pwinput import build_pw_input, load_spec
from .pwoutput import PWResult, parse_pw_output
from .units import RY_TO_EV

__all__ = [
    "RY_TO_EV",
    "build_pw_input",
    "load_spec",
    "PWResult",
    "parse_pw_output",
    "OERResult",
    "oer_from_energies",
]

__version__ = "1.0.0"
