from math import comb

import numpy as np
import pytest

from entmassey import EntanglementDGA, TransferredStructure, m3_obstruction
from entmassey.states import from_terms, ghz, massey_state, random_state, w


def reduced_betti(ts, n):
    # the literature quotients H^1 by the class of u = d(1)
    return [ts.betti[p] - (p == 1) for p in range(1, n)]


def random_unitary(d, rng):
    q, r = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
    return q * (np.diag(r) / np.abs(np.diag(r)))


@pytest.mark.parametrize(
    "state",
    [ghz(4), w(4), massey_state(), from_terms(["0000", "0112", "1011", "1220"])],
)
def test_dga_axioms(state):
    assert max(EntanglementDGA(*state).axiom_defects().values()) < 1e-10


def test_dga_axioms_random_complex_state():
    state = random_state((2, 3, 2), np.random.default_rng(0))
    assert max(EntanglementDGA(*state).axiom_defects().values()) < 1e-10


@pytest.mark.parametrize("n", [3, 4, 5])
def test_ghz_betti_numbers(n):
    expected = [2 * n + 1] + [2 * comb(n, m) for m in range(2, n - 1)] + [2 * n + 1]
    ts = TransferredStructure(EntanglementDGA(*ghz(n)))
    assert reduced_betti(ts, n) == expected
    assert ts.norm(3) < 1e-10 and ts.norm(4) < 1e-10


@pytest.mark.parametrize("n", [3, 4, 5])
def test_w_betti_numbers(n):
    ts = TransferredStructure(EntanglementDGA(*w(n)))
    assert reduced_betti(ts, n) == [3] + [0] * (n - 3) + [3]
    assert ts.norm(3) < 1e-10 and ts.norm(4) < 1e-10


def test_product_state_has_no_cohomology():
    ts = TransferredStructure(EntanglementDGA(*from_terms(["000"], (2, 2, 2))))
    assert reduced_betti(ts, 3) == [0, 0]


def test_massey_state_is_not_formal():
    ts = TransferredStructure(EntanglementDGA(*massey_state()))
    assert ts.betti == {1: 8, 2: 7, 3: 0}
    assert ts.norm(2) < 1e-10
    assert m3_obstruction(ts).nontrivial


def test_m3_norm_is_a_local_unitary_invariant():
    rng = np.random.default_rng(1)
    psi, dims = massey_state()
    u = np.eye(1)
    for d in dims:
        u = np.kron(u, random_unitary(d, rng))
    before = TransferredStructure(EntanglementDGA(psi, dims)).norm(3)
    after = TransferredStructure(EntanglementDGA(u @ psi, dims)).norm(3)
    assert before > 0.1
    assert after == pytest.approx(before, abs=1e-9)


def test_rejects_bad_input():
    with pytest.raises(ValueError):
        EntanglementDGA(np.ones(5), (2, 2))
