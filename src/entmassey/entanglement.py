"""Entanglement dg algebra of a multipartite pure state."""

from __future__ import annotations

from itertools import combinations

import numpy as np

from .dga import FiniteDGA

TOL = 1e-9


class EntanglementDGA(FiniteDGA):
    """Omega^k = direct sum over |I| = k of End(supp rho_I), for k >= 1.

    A k-form is stored as the concatenation of its components, each written as a
    matrix in an orthonormal basis `support[I]` of supp rho_I.
    """

    def __init__(self, psi, local_dims):
        local_dims = tuple(int(x) for x in local_dims)
        n = len(local_dims)
        psi = np.asarray(psi, dtype=complex).ravel()
        if n < 2:
            raise ValueError("need at least two parties")
        if psi.size != np.prod(local_dims):
            raise ValueError("state size does not match the local dimensions")
        if np.linalg.norm(psi) < TOL:
            raise ValueError("the zero vector is not a state")
        tensor = (psi / np.linalg.norm(psi)).reshape(local_dims)

        self.n, self.local_dims = n, local_dims
        self.subsets = {k: list(combinations(range(n), k)) for k in range(1, n + 1)}
        self.support, self.slices = {}, {}
        dims = {}
        for k, subs in self.subsets.items():
            pos = 0
            for I in subs:
                rest = tuple(j for j in range(n) if j not in I)
                rows = int(np.prod([local_dims[i] for i in I]))
                u, s, _ = np.linalg.svd(
                    np.transpose(tensor, I + rest).reshape(rows, -1), full_matrices=False
                )
                self.support[I] = u[:, s > TOL]
                size = self.support[I].shape[1] ** 2
                self.slices[I] = slice(pos, pos + size)
                pos += size
            dims[k] = pos

        self.dims = dims
        mu = {(p, q): self._wedge(p, q) for p in range(1, n) for q in range(1, n - p + 1)}
        # u is the tuple of local identities; d = p * (u ^ -) in degree p, as in arXiv:2410.12529
        self.u = np.concatenate(
            [np.eye(self.support[I].shape[1], dtype=complex).ravel() for I in self.subsets[1]]
        )
        d = {p: p * np.einsum("kij,i->kj", mu[1, p], self.u) for p in range(1, n)}
        d[n] = np.zeros((0, dims[n]), dtype=complex)
        super().__init__(dims, d, mu)

    def _wedge(self, p, q):
        out = np.zeros((self.dims[p + q], self.dims[p], self.dims[q]), dtype=complex)
        for I in self.subsets[p]:
            for J in self.subsets[q]:
                if set(I) & set(J):
                    continue
                seq, K = I + J, tuple(sorted(I + J))
                sign = (-1) ** sum(a > b for a, b in combinations(seq, 2))
                a, b, c = self.support[I], self.support[J], self.support[K]
                ra, rb, rc = a.shape[1], b.shape[1], c.shape[1]
                w = np.kron(a, b).reshape([self.local_dims[x] for x in seq] + [ra, rb])
                axes = [seq.index(x) for x in K] + [p + q, p + q + 1]
                w = np.transpose(w, axes).reshape(c.shape[0], ra, rb)
                # overlap of supp rho_K with supp rho_I (x) supp rho_J
                v = np.einsum("xk,xab->kab", c.conj(), w)
                block = np.einsum("kac,lbd->klabcd", v, v.conj()).reshape(rc**2, ra**2, rb**2)
                out[self.slices[K], self.slices[I], self.slices[J]] += sign * block
        return out

    def form(self, components) -> np.ndarray:
        """Build a k-form from {subset: operator on the full local space}."""
        k = len(next(iter(components)))
        vec = np.zeros(self.dims[k], dtype=complex)
        for I, op in components.items():
            v = self.support[I]
            vec[self.slices[I]] = (v.conj().T @ np.asarray(op) @ v).ravel()
        return vec

    def component(self, vec, I) -> np.ndarray:
        """Component I of a form, as an operator on the full local space."""
        v = self.support[I]
        r = v.shape[1]
        return v @ np.asarray(vec)[self.slices[I]].reshape(r, r) @ v.conj().T
