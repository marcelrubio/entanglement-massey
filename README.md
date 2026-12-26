# entanglement-massey

**Homotopy transfer and Massey products for the entanglement cohomology of multipartite pure states.**

A multipartite pure state has a dg algebra built from operators on the supports of its reduced density matrices ([Mainiero](https://arxiv.org/abs/1901.02011), [Ferko et al.](https://arxiv.org/abs/2410.12529)). Its cohomology detects entanglement. This package computes the higher products $m_3, m_4,\dots$ that homotopy transfer puts on that cohomology.

## Main example

$$|\psi\rangle=\tfrac12\big(|000\rangle+|011\rangle+|101\rangle+|122\rangle\big)\in\mathbb C^2\otimes\mathbb C^3\otimes\mathbb C^3$$

All cup products $H^1\times H^1\to H^2$ vanish, but there is a **nonzero triple Massey product**, so the entanglement dg algebra of this state is not formal. The Borromean rings behave the same way: pairwise products vanish and a ternary one survives.

The proof fits on a page: see [docs/theory.md](docs/theory.md). It is also checked over $\mathbb Q$ by a separate implementation.

| State | $\dim H^1,\dim H^2,\dots$ | $\lVert m_2\rVert$ | $\lVert m_3\rVert$ |
|---|---|---|---|
| GHZ, 3 qubits | 7, 7 | 3.464 | 0 |
| W, 3 qubits | 3, 3 | 0 | 0 |
| **example** | 7, 7 | **0** | **1.732** |

Dimensions follow the literature, which removes the class of $d(1)$ from $H^1$. The code keeps it, so `betti[1]` is larger by one.

## Install

```bash
git clone https://github.com/marcelrubio/entanglement-massey
cd entanglement-massey
pip install -e ".[dev,examples]"
pytest
```

## Use

```python
from entmassey import EntanglementDGA, TransferredStructure, m3_obstruction
from entmassey.states import from_terms

psi, dims = from_terms(["000", "011", "101", "122"])
ts = TransferredStructure(EntanglementDGA(psi, dims))

ts.betti             # {1: 8, 2: 7, 3: 0}
ts.norm(3)           # 1.7320...
m3_obstruction(ts)   # residual > 0: m_3 cannot be gauged away
```

The transfer engine accepts any finite-dimensional dg algebra, for example the Chevalley–Eilenberg algebra of the Heisenberg Lie algebra:

```python
from entmassey import exterior_dga

ts = TransferredStructure(exterior_dga(3, {2: {(0, 1): 1.0}}))   # dx_2 = x_0 x_1
```

A worked version is in [notebooks/massey_example.ipynb](notebooks/massey_example.ipynb).

## Where it appears

![Share of states with nontrivial m_3, by family](figures/scan.png)

No tested state with local dimensions $2\times2\times2$, $2\times2\times2\times2$, $2\times2\times3$ or $2\times2\times4$ has a nontrivial $m_3$. The smallest examples found are $2\times3\times3$. This is a scan of specific families, not a proof. Equal-weight families contain only superpositions that include $|0\cdots0\rangle$.

![Norm of m_3 as the weight of |122> varies](figures/weight_sweep.png)

The product survives when the weight of $|122\rangle$ changes. It does not tend to zero with that weight, because the construction sees the supports of the marginals.

Reproduce both with `python scripts/scan.py` and `python scripts/make_figures.py`.

## How it is checked

- The dg algebra axioms hold to machine precision on named and random states.
- Betti numbers match the [published formulas](https://arxiv.org/abs/2512.19889) for GHZ and W with 3 to 5 qubits.
- The transfer engine satisfies the $A_\infty$ relations through arity 5 on an algebra with nonzero $m_3$ and $m_4$, and finds the classical Massey product of the Heisenberg nilmanifold.
- $\lVert m_3\rVert$ is unchanged by random local unitaries.
- The main example is verified in exact rational arithmetic.

## Limits

- Dense tensors: memory grows quickly with the number of parties, local ranks and arity. Three or four small systems are comfortable; $m_5$ of the three-qutrit GHZ state already needs several gigabytes.
- `m3_obstruction` tests only $m_3$. A trivial $m_3$ does not prove formality.
- The operational meaning of these products is open. See the questions in [docs/theory.md](docs/theory.md).

## Licence

MIT
