"""Homotopy transfer of a dg algebra onto its cohomology."""

from __future__ import annotations

from itertools import product

import numpy as np

from .dga import FiniteDGA

TOL = 1e-9


def _kernel(m):
    if m.shape[0] == 0 or m.shape[1] == 0:
        return np.eye(m.shape[1], dtype=complex)
    _, s, vh = np.linalg.svd(m)
    return vh[int((s > TOL).sum()) :].conj().T


def _image(m):
    if m.shape[0] == 0 or m.shape[1] == 0:
        return np.zeros((m.shape[0], 0), dtype=complex)
    u, s, _ = np.linalg.svd(m, full_matrices=False)
    return u[:, s > TOL]


class TransferredStructure:
    """Minimal A-infinity structure on H(A), from the Hodge contraction.

    Everything is stored in the bar convention: b_n = products on the suspension sH,
    all of degree +1, where the only signs are Koszul signs. With |sa| = |a| - 1,
        b_1(sa) = s(da),   b_2(sa, sb) = (-1)^|a| s(ab).
    The transferred b_n agrees with m_n up to sign, so norms and vanishing are the same.
    """

    def __init__(self, dga: FiniteDGA):
        self.dga = dga
        self.include, self.homotopy = {}, {}
        for p in range(1, dga.top + 1):
            exact = _image(dga.d[p - 1]) if p > 1 else np.zeros((dga.dims[p], 0))
            closed = _kernel(dga.d[p])
            self.include[p] = _image(closed - exact @ (exact.conj().T @ closed))
            if p > 1:
                # b_1 h + h b_1 = i p - 1
                self.homotopy[p] = -np.linalg.pinv(dga.d[p - 1], rcond=TOL)
        self.betti = {p: m.shape[1] for p, m in self.include.items()}
        self._lam, self._f = {}, {}

    def _morphism(self, degs):
        """Component f_n: H^{degs} -> A of the A-infinity quasi-isomorphism."""
        if len(degs) == 1:
            return self.include[degs[0]]
        if degs not in self._f:
            out = sum(degs) - len(degs) + 1
            lam = self._lambda(degs)
            self._f[degs] = None if lam is None else np.tensordot(self.homotopy[out + 1], lam, 1)
        return self._f[degs]

    def _lambda(self, degs):
        """lambda_n = sum_{k+l=n} b_2(f_k, f_l), landing in A^{sum(degs) - n + 2}."""
        if degs in self._lam:
            return self._lam[degs]
        n, out = len(degs), sum(degs) - len(degs) + 2
        total = None
        if out <= self.dga.top:
            for k in range(1, n):
                p, q = sum(degs[:k]) - k + 1, sum(degs[k:]) - (n - k) + 1
                left, right = self._morphism(degs[:k]), self._morphism(degs[k:])
                if left is None or right is None:
                    continue
                term = np.tensordot(self.dga.mu[p, q], left, (1, 0))
                term = np.moveaxis(term, 1, -1)
                term = (-1) ** p * np.tensordot(term, right, (-1, 0))
                total = term if total is None else total + term
        self._lam[degs] = total
        return total

    def b(self, degs) -> np.ndarray | None:
        """Transferred b_n on H^{p_1} x ... x H^{p_n}; None if the target degree is too high."""
        lam = self._lambda(tuple(degs))
        if lam is None:
            return None
        out = sum(degs) - len(degs) + 2
        return np.tensordot(self.include[out].conj().T, lam, 1)

    def degrees(self, n):
        """Input degrees on which b_n can be nonzero."""
        live = [p for p, b in self.betti.items() if b]
        for degs in product(live, repeat=n):
            if self.betti.get(sum(degs) - n + 2, 0):
                yield degs

    def norm(self, n) -> float:
        """Hilbert-Schmidt norm of m_n, summed over all input degrees."""
        tensors = [self.b(degs) for degs in self.degrees(n)]
        return float(np.sqrt(sum(np.linalg.norm(t) ** 2 for t in tensors if t is not None)))

    def stasheff_defect(self, n, seed=0) -> float:
        """Violation of the arity-n A-infinity relation on random inputs."""
        rng = np.random.default_rng(seed)
        worst = 0.0

        def apply(degs, vecs):
            t = self.b(degs)
            if t is None:
                return None
            for v in reversed(vecs):
                t = t @ v
            return t

        live = [p for p, b in self.betti.items() if b]
        for degs in product(live, repeat=n):
            if not self.betti.get(sum(degs) - n + 3, 0):
                continue
            xs = [rng.normal(size=self.betti[p]) for p in degs]
            total = 0
            for s in range(2, n):
                for r in range(n - s + 1):
                    inner = apply(degs[r : r + s], xs[r : r + s])
                    if inner is None:
                        continue
                    mid = sum(degs[r : r + s]) - s + 2
                    outer = apply(degs[:r] + (mid,) + degs[r + s :], xs[:r] + [inner] + xs[r + s :])
                    if outer is not None:
                        total = total + (-1) ** (sum(degs[:r]) - r) * outer
            if not np.isscalar(total):
                worst = max(worst, float(np.abs(total).max()))
        return worst
