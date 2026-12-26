"""Draw the two README figures."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from entmassey import EntanglementDGA, TransferredStructure
from entmassey.states import from_terms

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED, GRID, BLUE = "#191919", "#666666", "#e4e4e4", "#257de0"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": INK,
        "axes.labelcolor": MUTED,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.edgecolor": GRID,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def weight_sweep():
    weights = np.linspace(0, 1, 101)[1:-1]
    norms = []
    for x in weights:
        a, b = np.sqrt((1 - x) / 3), np.sqrt(x)
        state = from_terms({"000": a, "011": a, "101": a, "122": b}, (2, 3, 3))
        norms.append(TransferredStructure(EntanglementDGA(*state)).norm(3))
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.plot(weights, norms, color=BLUE, lw=2)
    mid = norms[int(np.argmin(abs(weights - 0.25)))]
    ax.plot([0.25], [mid], "o", ms=8, color=BLUE, mec="white", mew=2)
    ax.annotate("equal weights", (0.25, mid), (10, 10), textcoords="offset points")
    ax.set(xlabel=r"probability of $|122\rangle$", ylabel=r"$\|m_3\|$", xlim=(0, 1))
    ax.set_ylim(0, max(norms) * 1.2)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_title(r"$m_3$ along the family through the example state", loc="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "weight_sweep.png", dpi=160)
    return norms


def scan():
    data = json.loads((ROOT / "results" / "scan.json").read_text())
    names = list(data)[::-1]
    share = [100 * data[n]["nontrivial"] / data[n]["tested"] for n in names]
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.barh(names, share, color=BLUE, height=0.55)
    for i, (n, s) in enumerate(zip(names, share)):
        label = f"{data[n]['nontrivial']} of {data[n]['tested']}"
        ax.annotate(label, (s, i), (6, 0), textcoords="offset points", va="center")
    ax.set(xlabel="states with nontrivial $[m_3]$ (%)", xlim=(0, max(share) * 1.3))
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.set_title("Where the obstruction appears, by local dimensions", loc="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "scan.png", dpi=160)


if __name__ == "__main__":
    values = weight_sweep()
    print(
        "sweep: min %.4f max %.4f first %.4f last %.4f"
        % (min(values), max(values), values[0], values[-1])
    )
    scan()
