from itertools import combinations, permutations

import numpy as np
import pytest

from entmassey import (
    EntanglementDGA,
    ExactThreeParty,
    TransferredStructure,
    hypergraph_betti,
    hypergraph_state,
    m3_obstruction,
)
from entmassey.states import from_terms, ghz

TRIVIAL = ("000", "001", "012", "100", "120")
NONTRIVIAL = ("000", "001", "010", "100", "122")


def hypergraphs(n, max_edges):
    """Hypergraphs with at most max_edges hyperedges, one per relabelling class."""
    subsets = [e for k in range(2, n + 1) for e in combinations(range(n), k)]
    seen = set()
    for m in range(1, max_edges + 1):
        for g in combinations(subsets, m):
            key = min(
                tuple(sorted(tuple(sorted(p[v] for v in e)) for e in g))
                for p in permutations(range(n))
            )
            if key not in seen:
                seen.add(key)
                yield g


@pytest.mark.parametrize("n, max_edges", [(3, 4), (4, 2)])
def test_betti_formula_with_random_amplitudes(n, max_edges):
    rng = np.random.default_rng(0)
    for g in hypergraphs(n, max_edges):
        size = (len(g), 2)
        amplitudes = rng.uniform(0.5, 1.5, size) * np.exp(2j * np.pi * rng.random(size))
        state = hypergraph_state(g, n, amplitudes)
        assert TransferredStructure(EntanglementDGA(*state)).betti == hypergraph_betti(g, n)


def test_single_hyperedge_is_ghz():
    psi, dims = hypergraph_state([(0, 1, 2)], 3)
    assert dims == (2, 2, 2)
    assert np.allclose(psi, ghz(3)[0])


@pytest.mark.parametrize("g", [[(0, 1), (0, 2)], [(0, 1, 2), (0, 1)]])
def test_link_states_have_no_m3(g):
    ts = TransferredStructure(EntanglementDGA(*hypergraph_state(g, 3)))
    assert ts.norm(2) > 1 and ts.norm(3) < 1e-10


def test_betti_numbers_do_not_determine_the_hypergraph():
    # two non-isomorphic trees on six vertices with degrees (3, 2, 2, 1, 1, 1)
    long_leg = [(0, 1), (0, 2), (0, 3), (3, 4), (4, 5)]
    two_legs = [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5)]
    assert hypergraph_betti(long_leg, 6) == hypergraph_betti(two_legs, 6)


def test_massey_products_separate_a_matched_pair():
    counts = []
    for terms in (TRIVIAL, NONTRIVIAL):
        x = ExactThreeParty(terms, (2, 3, 3))
        assert x.betti == {1: 8, 2: 7}
        assert x.cup_products_vanish()
        classes = x.closed
        counts.append(
            sum(
                not x.massey(a, b, c).is_zero_matrix
                for a in classes
                for b in classes
                for c in classes
            )
        )
    assert counts == [0, 64]


def test_matched_pair_has_equal_one_party_spectra():
    spectra = []
    for terms in (TRIVIAL, NONTRIVIAL):
        psi, dims = from_terms(terms, (2, 3, 3))
        t = psi.reshape(dims)
        spectra.append(
            [
                np.linalg.svd(np.moveaxis(t, a, 0).reshape(dims[a], -1), compute_uv=False)
                for a in range(3)
            ]
        )
    for s, t in zip(*spectra, strict=True):
        assert np.allclose(s, t)


@pytest.mark.parametrize("weights", [(1, 0, 1, 1, 1), (1, 0.7, 1, 1.5, 1), (0.6, 1.1, 0.8, 0.8, 2)])
def test_w_class_family_is_not_formal(weights):
    kets = ("000", "100", "101", "110", "022")
    state = from_terms(dict(zip(kets, weights, strict=True)), (2, 3, 3))
    ts = TransferredStructure(EntanglementDGA(*state))
    assert ts.betti == {1: 8, 2: 7, 3: 0}
    assert ts.norm(2) < 1e-10
    assert m3_obstruction(ts).nontrivial
