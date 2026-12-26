"""Pure states used in the examples."""

from __future__ import annotations

import numpy as np


def from_terms(terms, dims=None):
    """State from {"000": amplitude, ...} or a list of equal-weight kets."""
    if not isinstance(terms, dict):
        terms = {t: 1.0 for t in terms}
    kets = [tuple(int(c) for c in t) for t in terms]
    if dims is None:
        dims = tuple(max(k[i] for k in kets) + 1 for i in range(len(kets[0])))
    psi = np.zeros(dims, dtype=complex)
    for ket, amp in zip(kets, terms.values()):
        psi[ket] += amp
    return psi.ravel() / np.linalg.norm(psi), tuple(dims)


def ghz(n, d=2):
    return from_terms([str(k) * n for k in range(d)], (d,) * n)


def w(n):
    return from_terms(["0" * i + "1" + "0" * (n - i - 1) for i in range(n)], (2,) * n)


def random_state(dims, rng):
    size = int(np.prod(dims))
    psi = rng.normal(size=size) + 1j * rng.normal(size=size)
    return psi / np.linalg.norm(psi), tuple(dims)


MASSEY_TERMS = ("000", "011", "101", "122")


def massey_state():
    """(|000> + |011> + |101> + |122>)/2: zero cup products on H^1, nonzero Massey product."""
    return from_terms(MASSEY_TERMS, (2, 3, 3))
