"""Exhaustive check of equal-weight 2x3x3 states: what separates m_3 = 0 from m_3 != 0?

A state is a 3-partite hypergraph with one hyperedge per ket. States are taken up to relabelling
and must have full local ranks. Writes results/matched_pairs.json. Takes about 30 seconds.
"""

import json
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np
import sympy as sp

from entmassey import EntanglementDGA, TransferredStructure, m3_obstruction
from entmassey.states import from_terms

OUT = Path(__file__).resolve().parents[1] / "results" / "matched_pairs.json"
DIMS = (2, 3, 3)
KETS = list(product(*map(range, DIMS)))
X, Y = sp.symbols("x y")


def relabellings():
    index = {k: i for i, k in enumerate(KETS)}
    out = []
    for a, b, c in product(*(list(permutations(range(d))) for d in DIMS)):
        out.append([index[a[i], b[j], c[k]] for i, j, k in KETS])
        out.append([index[a[i], b[k], c[j]] for i, j, k in KETS])  # swap parties B and C
    return np.array(out)


def classes():
    perms = relabellings()
    for size in range(3, len(KETS) + 1):
        seen = set()
        for rest in combinations(range(1, len(KETS)), size - 1):
            terms = (0,) + rest  # some relabelling moves a ket to 000
            if terms in seen:
                continue
            seen.update(t for t in map(tuple, np.sort(perms[:, terms], axis=1)) if t[0] == 0)
            yield [KETS[i] for i in terms]


def pencil_type(kets):
    """Jordan structure of x M_0 + y M_1, where (M_a)_{bc} are the amplitudes."""
    m = [sp.zeros(3, 3), sp.zeros(3, 3)]
    for a, b, c in kets:
        m[a][b, c] = 1
    det = sp.expand((X * m[0] + Y * m[1]).det())
    if det == 0:
        return "singular"
    for factor, multiplicity in sp.factor_list(det)[1]:
        if multiplicity > 1:
            at_root = factor.coeff(Y) * m[0] - factor.coeff(X) * m[1]
            return "diagonalisable" if 3 - at_root.rank() == multiplicity else "Jordan block"
    return "distinct roots"


def entangled_pairs(psi):
    """Pairs whose reduced state has a negative partial transpose."""
    t, out = psi.reshape(DIMS), []
    for a, b in combinations(range(3), 2):
        m = np.transpose(t, (a, b, 3 - a - b))
        rho = np.einsum("abk,cdk->adcb", m, m.conj())
        if np.linalg.eigvalsh(rho.reshape(DIMS[a] * DIMS[b], -1))[0] < -1e-9:
            out.append("ABC"[a] + "ABC"[b])
    return out


def main():
    total, table = 0, Counter()
    examples = {}
    for kets in classes():
        psi, _ = from_terms(["".join(map(str, k)) for k in kets], DIMS)
        t = psi.reshape(DIMS)
        if any(
            np.linalg.matrix_rank(np.moveaxis(t, a, 0).reshape(d, -1)) < d
            for a, d in enumerate(DIMS)
        ):
            continue
        total += 1
        ts = TransferredStructure(EntanglementDGA(psi, DIMS))
        if (ts.betti[1], ts.betti[2]) != (8, 7) or ts.norm(2) > 1e-8:
            continue
        if len(entangled_pairs(psi)) < 3:
            continue
        nontrivial = ts.norm(3) > 1e-8 and m3_obstruction(ts).nontrivial
        key = f"{pencil_type(kets)}, m3 {'nonzero' if nontrivial else 'zero'}"
        table[key] += 1
        examples.setdefault(key, ["".join(map(str, k)) for k in kets])
    result = {"classes with full local ranks": total, "stratum": dict(table), "examples": examples}
    print(json.dumps(result, indent=2))
    OUT.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
