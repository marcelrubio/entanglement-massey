import sympy as sp

from entmassey import ExactThreeParty
from entmassey.states import MASSEY_TERMS


def unit(d, i, j):
    m = sp.zeros(d, d)
    m[i, j] = 1
    return m


def test_hand_computation():
    """The argument of docs/theory.md, step by step, over Q."""
    x = ExactThreeParty(MASSEY_TERMS, (2, 3, 3))
    alpha = x.form({(0,): unit(2, 0, 1), (1,): unit(3, 0, 1), (2,): unit(3, 1, 0)})
    beta = x.form({(1,): unit(3, 1, 2)})
    sigma = x.form({(1,): -unit(3, 0, 2)})
    assert x.is_closed(alpha) and x.is_closed(beta)

    ba = x.vec(x.wedge(beta, alpha), [(0, 1), (0, 2), (1, 2)])
    assert not ba.is_zero_matrix
    assert x.d1 * x.vec(sigma, [(0,), (1,), (2,)]) == ba
    assert x.vec(x.wedge(alpha, alpha), [(0, 1), (0, 2), (1, 2)]).is_zero_matrix

    ket00, ket12 = sp.zeros(6, 1), sp.zeros(6, 1)
    ket00[0], ket12[5] = 1, 1
    expected = x.form({(0, 1): ket00 * ket12.T})
    assert x.class_of(x.wedge(sigma, alpha)) == x.class_of(expected)
    assert not x.class_of(expected).is_zero_matrix
    assert x.massey(beta, alpha, alpha) == x.class_of(expected)


def test_all_cup_products_vanish():
    x = ExactThreeParty(MASSEY_TERMS, (2, 3, 3))
    assert x.betti == {1: 8, 2: 7}
    assert x.cup_products_vanish()


def test_w_state_has_no_massey_products():
    x = ExactThreeParty(["001", "010", "100"], (2, 2, 2))
    assert x.cup_products_vanish()
    for a in x.closed:
        for b in x.closed:
            for c in x.closed:
                assert x.massey(a, b, c).is_zero_matrix
