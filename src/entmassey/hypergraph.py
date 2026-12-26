"""Pure states of hypergraphs, after Quinta and Andre, arXiv:2610.33160.

Each hyperedge e contributes a GHZ state on its vertices. Every other vertex holds a flag |e0>,
and labels of different hyperedges are orthogonal at every vertex.
"""

from __future__ import annotations

from itertools import combinations
from math import comb

import numpy as np


def _check(edges, n):
    edges = [frozenset(e) for e in edges]
    if not edges or len(set(edges)) != len(edges):
        raise ValueError("need a nonempty list of distinct hyperedges")
    if any(len(e) < 2 or not e <= set(range(n)) for e in edges):
        raise ValueError("hyperedges are subsets of range(n) with at least two vertices")
    return edges


def hypergraph_state(edges, n, amplitudes=None):
    """The state |g>. `amplitudes` optionally gives a nonzero pair (+, -) for each hyperedge."""
    edges = _check(edges, n)
    if amplitudes is None:
        amplitudes = [(1.0, 1.0)] * len(edges)
    labels = [{} for _ in range(n)]
    terms = []
    for index, (edge, pair) in enumerate(zip(edges, amplitudes, strict=True)):
        for sign, amplitude in enumerate(pair):
            ket = []
            for v in range(n):
                name = (index, sign if v in edge else "flag")
                ket.append(labels[v].setdefault(name, len(labels[v])))
            terms.append((tuple(ket), amplitude))
    dims = tuple(len(x) for x in labels)
    psi = np.zeros(dims, dtype=complex)
    for ket, amplitude in terms:
        psi[ket] = amplitude
    return psi.ravel() / np.linalg.norm(psi), dims


def hypergraph_betti(edges, n):
    """Betti numbers of |g> for n >= 3, in the convention of `TransferredStructure.betti`.

    Proved in docs/hypergraph_states.md. H^1 includes the class of u.
    """
    if n < 3:
        raise ValueError("the formula needs n >= 3")
    edges = _check(edges, n)
    full = int(frozenset(range(n)) in edges)

    def rank(e, subset):
        return 1 if not e & subset or e <= subset else 2

    betti = {}
    for k in range(1, n):
        betti[k] = 2 * full * comb(n, k)
        for subset in map(frozenset, combinations(range(n), k)):
            ranks = [rank(e, subset) for e in edges]
            betti[k] += sum(ranks) ** 2 - sum(r * r for r in ranks)
    betti[1] += len(edges) + full
    betti[n - 1] += len(edges) - 1 + full
    betti[n] = 0
    return betti
