"""Free-energy diagram for the four OER steps (needs matplotlib)."""

from __future__ import annotations

from itertools import cycle
from typing import Iterable, Optional

from .oer import OERResult
from .units import E_OER_EQ

STATES = ["*", "*OH", "*O", "*OOH", "* + O2"]


def plot_free_energy(result: OERResult, path: str, potentials: Optional[Iterable[float]] = None,
                     title: Optional[str] = None) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if potentials is None:
        potentials = (0.0, E_OER_EQ, result.limiting_potential)
    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=200)
    for U, style in zip(potentials, cycle(("-", "--", ":", "-."))):
        levels = [0.0]
        for step in result.steps:
            levels.append(levels[-1] + step - U)
        for i, g in enumerate(levels):
            ax.plot([i - 0.3, i + 0.3], [g, g], style, color="black", lw=2)
            if i:
                ax.plot([i - 0.7, i - 0.3], [levels[i - 1], g], style, color="grey", lw=0.8)
        ax.plot([], [], style, color="black", label=f"U = {U:.2f} V")
    ax.set_xticks(range(len(STATES)), STATES)
    ax.set_ylabel("Free energy (eV)")
    ax.set_xlabel("Reaction coordinate")
    ax.legend(frameon=False)
    ax.set_title(title or f"OER, theoretical overpotential {result.overpotential:.2f} V")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path
