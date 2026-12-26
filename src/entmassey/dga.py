"""Finite-dimensional dg algebras given by structure constants."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class FiniteDGA:
    """Non-unital dg algebra concentrated in degrees 1..top.

    dims[p]   dimension of A^p
    d[p]      matrix of d: A^p -> A^{p+1}
    mu[p, q]  tensor (k, i, j) of the product A^p x A^q -> A^{p+q}
    """

    dims: dict[int, int]
    d: dict[int, np.ndarray]
    mu: dict[tuple[int, int], np.ndarray]

    @property
    def top(self) -> int:
        return max(self.dims)

    def product(self, p, q, a, b):
        return np.einsum("kij,i,j->k", self.mu[p, q], a, b, optimize=True)

    def axiom_defects(self, seed: int = 0) -> dict[str, float]:
        """Largest violation of each dg algebra axiom on random elements."""
        rng = np.random.default_rng(seed)
        out = {"d_squared": 0.0, "leibniz": 0.0, "associativity": 0.0, "commutativity": 0.0}

        def hit(key, x):
            if x.size:
                out[key] = max(out[key], float(np.abs(x).max()))

        def rand(p):
            return rng.normal(size=self.dims[p])

        for p in range(1, self.top - 1):
            hit("d_squared", self.d[p + 1] @ self.d[p])
        for p, q in self.mu:
            a, b = rand(p), rand(q)
            ab = self.product(p, q, a, b)
            hit("commutativity", ab - (-1) ** (p * q) * self.product(q, p, b, a))
            if p + q < self.top:
                rhs = self.product(p + 1, q, self.d[p] @ a, b)
                rhs = rhs + (-1) ** p * self.product(p, q + 1, a, self.d[q] @ b)
                hit("leibniz", self.d[p + q] @ ab - rhs)
            for r in range(1, self.top - p - q + 1):
                c = rand(r)
                left = self.product(p + q, r, ab, c)
                hit("associativity", left - self.product(p, q + r, a, self.product(q, r, b, c)))
        return out


def exterior_dga(n: int, differential: dict[int, dict[tuple[int, int], float]]) -> FiniteDGA:
    """Positive part of (Lambda(x_0..x_{n-1}), d), with d x_k = sum c x_i x_j.

    These are Chevalley-Eilenberg algebras of nilpotent Lie algebras when d^2 = 0.
    """
    from itertools import combinations

    basis = {p: list(combinations(range(n), p)) for p in range(1, n + 1)}
    index = {p: {b: i for i, b in enumerate(basis[p])} for p in basis}

    def mult(a, b):
        if set(a) & set(b):
            return 0, ()
        sign = (-1) ** sum(x > y for x in a for y in b)
        return sign, tuple(sorted(a + b))

    dims = {p: len(basis[p]) for p in basis}
    mu = {}
    for p in basis:
        for q in basis:
            if p + q > n:
                continue
            m = np.zeros((dims[p + q], dims[p], dims[q]))
            for i, a in enumerate(basis[p]):
                for j, b in enumerate(basis[q]):
                    s, c = mult(a, b)
                    if s:
                        m[index[p + q][c], i, j] = s
            mu[p, q] = m
    d = {p: np.zeros((dims.get(p + 1, 0), dims[p])) for p in basis}
    for p in range(1, n):
        for i, a in enumerate(basis[p]):
            for pos, k in enumerate(a):
                for pair, c in differential.get(k, {}).items():
                    s1, left = mult(a[:pos], pair)
                    if not s1:
                        continue
                    s2, full = mult(left, a[pos + 1 :])
                    if s2:
                        d[p][index[p + 1][full], i] += (-1) ** pos * s1 * s2 * c
    return FiniteDGA(dims, d, mu)
