"""Scan families of states for a nontrivial m_3 and write results/scan.json."""

import json
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np

from entmassey import EntanglementDGA, TransferredStructure, m3_obstruction
from entmassey.states import from_terms, random_state

OUT = Path(__file__).resolve().parents[1] / "results" / "scan.json"


def flat_states(dims, sizes):
    """Equal-weight superpositions of basis kets, one of them |0...0>."""
    kets = ["".join(map(str, k)) for k in product(*map(range, dims))]
    for size in sizes:
        for rest in combinations(kets[1:], size - 1):
            terms = (kets[0],) + rest
            yield terms, from_terms(terms, dims)


def random_states(dims, count, seed, support=None):
    rng = np.random.default_rng(seed)
    for _ in range(count):
        psi, _ = random_state(dims, rng)
        if support:
            mask = np.zeros(psi.size)
            mask[rng.choice(psi.size, rng.integers(2, support + 1), replace=False)] = 1
            psi = psi * mask
        yield None, (psi, dims)


FAMILIES = {
    "2x2x2, equal weight, all": lambda: flat_states((2, 2, 2), range(2, 9)),
    "2x2x2, random": lambda: random_states((2, 2, 2), 1000, 0),
    "2x2x2x2, equal weight, up to 6 terms": lambda: flat_states((2, 2, 2, 2), range(2, 7)),
    "2x2x2x2, random sparse": lambda: random_states((2, 2, 2, 2), 1000, 1, support=8),
    "2x2x3, equal weight, all": lambda: flat_states((2, 2, 3), range(2, 13)),
    "2x2x4, equal weight, up to 6 terms": lambda: flat_states((2, 2, 4), range(2, 7)),
    "2x3x3, equal weight, 4 terms": lambda: flat_states((2, 3, 3), [4]),
    "3x3x3, equal weight, 3 terms": lambda: flat_states((3, 3, 3), [3]),
    "3x3x3, equal weight, 4 terms": lambda: flat_states((3, 3, 3), [4]),
}


def main():
    results = {}
    for name, make in FAMILIES.items():
        start, row = time.time(), {"tested": 0, "removable": 0, "nontrivial": 0, "examples": []}
        for terms, state in make():
            ts = TransferredStructure(EntanglementDGA(*state))
            row["tested"] += 1
            if ts.norm(3) < 1e-8:
                continue
            if m3_obstruction(ts).nontrivial:
                row["nontrivial"] += 1
                if terms and len(row["examples"]) < 5:
                    row["examples"].append(list(terms))
            else:
                row["removable"] += 1
        results[name] = row
        print(f"{name}: {row} ({time.time() - start:.0f}s)", flush=True)
    OUT.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
