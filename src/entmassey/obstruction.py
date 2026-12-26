"""Can m_3 be gauged away by a change of A-infinity coordinates?"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import bmat, coo_matrix
from scipy.sparse.linalg import lsqr

from .transfer import TransferredStructure


@dataclass
class M3Obstruction:
    norm: float
    residual: float

    @property
    def nontrivial(self) -> bool:
        """True if [m_3] is nonzero in Hochschild cohomology, so the algebra is not formal."""
        return self.residual > 1e-6


def m3_obstruction(ts: TransferredStructure) -> M3Obstruction:
    """Distance from b_3 to the coboundaries of f: sH (x) sH -> sH of degree 0,

    (delta f)(x,y,z) = b_2(f(x,y),z) + b_2(x,f(y,z)) - f(b_2(x,y),z) - (-1)^|x| f(x,b_2(y,z)).
    """
    betti = ts.betti
    offset, size = {}, 0
    for p in betti:
        for q in betti:
            block = betti[p] * betti[q] * betti.get(p + q - 1, 0)
            if block:
                offset[p, q] = size
                size += block

    def var(p, q, k, i, j):
        return offset[p, q] + (k * betti[p] + i) * betti[q] + j

    rows, cols, vals, rhs, start = [], [], [], [], 0

    def add(r, c, v):
        r, c = np.broadcast_arrays(r, c)
        rows.append(r.ravel())
        cols.append(c.ravel())
        vals.append(np.full(r.size, v, dtype=complex))

    def entries(degs):
        t = ts.b(degs)
        if t is None:
            return
        for idx in np.argwhere(np.abs(t) > 1e-11):
            yield tuple(idx), t[tuple(idx)]

    for p, q, r in ts.degrees(3):
        target = ts.b((p, q, r))
        if target is None:
            continue
        nk, ni, nj, nl = target.shape
        K, I, J, L = np.arange(nk), np.arange(ni), np.arange(nj), np.arange(nl)

        def row(k, i, j, l, base=start, ni=ni, nj=nj, nl=nl):
            return base + ((k * ni + i) * nj + j) * nl + l

        if (p, q) in offset:
            for (k, m, l), c in entries((p + q - 1, r)):
                add(row(k, I[:, None], J, l), var(p, q, m, I[:, None], J), c)
        if (q, r) in offset:
            for (k, i, m), c in entries((p, q + r - 1)):
                add(row(k, i, J[:, None], L), var(q, r, m, J[:, None], L), c)
        if (p + q, r) in offset:
            for (m, i, j), c in entries((p, q)):
                add(row(K[:, None], i, j, L), var(p + q, r, K[:, None], m, L), -c)
        if (p, q + r) in offset:
            for (m, j, l), c in entries((q, r)):
                sign = -((-1) ** (p - 1))
                add(row(K[:, None], I, j, l), var(p, q + r, K[:, None], I, m), sign * c)
        rhs.append(target.ravel())
        start += target.size

    if not rhs:
        return M3Obstruction(0.0, 0.0)
    y = np.concatenate(rhs)
    norm = float(np.linalg.norm(y))
    if norm < 1e-9 or not rows:
        return M3Obstruction(norm, norm)
    a = coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(start, size)
    ).tocsr()
    # lsqr on the real form of the complex least-squares problem
    real = bmat([[a.real, -a.imag], [a.imag, a.real]]).tocsr()
    yr = np.concatenate([y.real, y.imag])
    x = lsqr(real, yr, atol=1e-13, btol=1e-13, iter_lim=20000)[0]
    return M3Obstruction(norm, float(np.linalg.norm(real @ x - yr)))
