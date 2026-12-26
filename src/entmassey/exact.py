"""Exact rational check for three parties, independent of the floating-point code."""

from __future__ import annotations

from itertools import combinations, product

import sympy as sp

SINGLES = [(0,), (1,), (2,)]
PAIRS = [(0, 1), (0, 2), (1, 2)]


class ExactThreeParty:
    """Entanglement dg algebra over Q for a real rational three-party state.

    Uses non-orthonormal support bases V_I and stores an operator A as V_I^T A V_I, so that
    no square roots appear.
    """

    def __init__(self, terms, dims):
        if not isinstance(terms, dict):
            terms = {t: 1 for t in terms}
        self.dims = dims
        psi = {tuple(int(c) for c in t): sp.Rational(a) for t, a in terms.items()}
        self.V = {I: self._support(psi, I) for I in SINGLES + PAIRS}
        kets = product(*map(range, dims))
        self.V[0, 1, 2] = sp.Matrix([psi.get(k, 0) for k in kets])
        self._embed = {}
        for I, J in product(self.V, repeat=2):
            if not set(I) & set(J):
                self._embed[I, J] = self._embedding(I, J)

        u = {I: self.V[I].T * self.V[I] for I in SINGLES}
        self.d1 = self._matrix(u, SINGLES, PAIRS)
        self.d2 = self._matrix(u, PAIRS, [(0, 1, 2)])
        assert (self.d2 * self.d1).is_zero_matrix
        self.closed = [self.unvec(v, SINGLES) for v in self.d1.nullspace()]
        # x is exact iff annihilated by every row of `functionals`
        self.functionals = sp.Matrix.hstack(*self.d1.T.nullspace()).T
        pivots = self.d1.rref()[1]
        basis = self.d1[:, list(pivots)]
        self._pivots, self._solve = pivots, (basis.T * basis).inv() * basis.T

    @property
    def betti(self):
        """Dimensions of H^1 (closed 1-forms, u included) and H^2."""
        h2 = self.d2.cols - self.d2.rank() - self.d1.rank()
        return {1: len(self.closed), 2: h2}

    def _support(self, psi, I):
        kets = list(product(*(range(self.dims[i]) for i in I)))
        columns = {}
        for ket, amp in psi.items():
            rest = tuple(ket[j] for j in range(3) if j not in I)
            col = columns.setdefault(rest, [0] * len(kets))
            col[kets.index(tuple(ket[i] for i in I))] += amp
        return sp.Matrix.hstack(*sp.Matrix(list(columns.values())).T.columnspace())

    def _embedding(self, I, J):
        """K = I u J and C with V_K = (V_I (x) V_J) C, tensor factors reordered."""
        seq, K = I + J, tuple(sorted(I + J))
        rows = list(product(*(range(self.dims[x]) for x in seq)))
        sorted_kets = {k: n for n, k in enumerate(product(*(range(self.dims[x]) for x in K)))}
        order = [sorted_kets[tuple(r[seq.index(x)] for x in K)] for r in rows]
        target = self.V[K].extract(order, list(range(self.V[K].cols)))
        frame = sp.kronecker_product(self.V[I], self.V[J])
        c = (frame.T * frame).inv() * frame.T * target
        assert frame * c == target
        return K, c

    def wedge(self, a, b):
        out = {}
        for I, x in a.items():
            for J, y in b.items():
                if set(I) & set(J):
                    continue
                K, c = self._embed[I, J]
                sign = (-1) ** sum(p > q for p, q in combinations(I + J, 2))
                term = sign * c.T * sp.kronecker_product(x, y) * c
                out[K] = out[K] + term if K in out else term
        return out

    def vec(self, form, subsets):
        entries = []
        for I in subsets:
            r = self.V[I].cols
            entries += list(form.get(I, sp.zeros(r, r)))
        return sp.Matrix(entries)

    def unvec(self, v, subsets):
        out, pos = {}, 0
        for I in subsets:
            r = self.V[I].cols
            out[I] = sp.Matrix(r, r, list(v[pos : pos + r * r]))
            pos += r * r
        return out

    def _matrix(self, u, source, target):
        size = sum(self.V[I].cols ** 2 for I in source)
        cols = []
        for i in range(size):
            e = sp.zeros(size, 1)
            e[i] = 1
            cols.append(self.vec(self.wedge(u, self.unvec(e, source)), target))
        return sp.Matrix.hstack(*cols)

    def form(self, components):
        """One- or two-form from {subset: matrix on the full local space}."""
        return {I: self.V[I].T * sp.Matrix(op) * self.V[I] for I, op in components.items()}

    def is_closed(self, one_form):
        return (self.d1 * self.vec(one_form, SINGLES)).is_zero_matrix

    def class_of(self, two_form):
        """Coordinates of a closed 2-form modulo exact ones; zero iff exact."""
        return self.functionals * self.vec(two_form, PAIRS)

    def primitive(self, two_form):
        target = self.vec(two_form, PAIRS)
        coeff = self._solve * target
        s = sp.zeros(self.d1.cols, 1)
        for k, p in enumerate(self._pivots):
            s[p] = coeff[k]
        if self.d1 * s != target:
            raise ValueError("form is not exact")
        return self.unvec(s, SINGLES)

    def cup_products_vanish(self):
        """True if every product H^1 x H^1 -> H^2 is zero."""
        pairs = product(self.closed, repeat=2)
        return all(self.class_of(self.wedge(a, b)).is_zero_matrix for a, b in pairs)

    def massey(self, a, b, c):
        """Class of (s ^ c + a ^ t) with ds = a ^ b and dt = b ^ c, for closed 1-forms."""
        s, t = self.primitive(self.wedge(a, b)), self.primitive(self.wedge(b, c))
        rep = self.vec(self.wedge(s, c), PAIRS) + self.vec(self.wedge(a, t), PAIRS)
        assert (self.d2 * rep).is_zero_matrix
        return self.functionals * rep
