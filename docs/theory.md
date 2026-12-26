# Theory notes

## 1. The entanglement dg algebra

Let $|\psi\rangle\in\mathcal H_1\otimes\cdots\otimes\mathcal H_n$ be a pure state. For $I\subseteq\{1,\dots,n\}$ let $\rho_I$ be the reduced state and $s_I$ the projector onto $\operatorname{supp}\rho_I$. Following Mainiero [1] and Ferko et al. [2], set

$$\Omega^k=\bigoplus_{|I|=k}\operatorname{End}(\operatorname{supp}\rho_I),\qquad k\ge1.$$

The product and differential are

$$(\omega\wedge\eta)_K=\sum_{I\sqcup J=K}\operatorname{sgn}(I,J)\,s_K(\omega_I\otimes\eta_J)s_K,\qquad d\omega=k\,(u\wedge\omega)\ \text{ for }\omega\in\Omega^k,$$

where $u=(\mathbb 1_1,\dots,\mathbb 1_n)$ is the tuple of local identities and $\operatorname{sgn}(I,J)$ is the sign of the permutation sorting $(I,J)$.

- **Associativity** holds because $\operatorname{supp}\rho_K\subseteq\operatorname{supp}\rho_I\otimes\operatorname{supp}\rho_J$.
- **Leibniz** holds because $u\wedge\omega=(-1)^k\omega\wedge u$, so the factors $p$ and $q$ add up to $p+q$.
- $u\wedge u=0$ gives $d^2=0$.

**Degree zero.** The literature starts the complex with $d^0\lambda=\lambda u$. That map is not compatible with the Leibniz rule for the unit $1\in\mathbb C$, so we use the non-unital algebra $\Omega^{\ge1}$. The only effect on cohomology is that our $H^1$ has one extra class $[u]$. Since $u\wedge\omega=\tfrac1k\,d\omega$ for $\omega\in\Omega^k$, this class multiplies to zero with everything.

## 2. Homotopy transfer

Take harmonic representatives $i:H\to\Omega$, the projection $p$, and the homotopy $h=-d^+$ (Moore–Penrose inverse), so $dh+hd=ip-1$. Work on the suspension $sH$, with

$$b_1(sa)=s(da),\qquad b_2(sa,sb)=(-1)^{|a|}s(ab).$$

All $b_n$ then have degree $+1$, and the transferred structure is given recursively, with no further signs, by

$$f_1=i,\qquad \lambda_n=\sum_{k+l=n}b_2(f_k\otimes f_l),\qquad f_n=h\lambda_n,\qquad b_n^H=p\,\lambda_n .$$

This is the sum over binary trees of [3, §10.3]. The tests verify the $A_\infty$ relations through arity 5 on a filiform nilpotent Lie algebra with nonzero $m_3$ and $m_4$.

**Invariance.** Local unitaries act by isometric automorphisms of $\Omega$, so $\|m_n\|$ is a local unitary invariant.

**Gauge.** $m_3$ itself depends on the contraction, but its class modulo the Hochschild coboundaries of maps $f:sH\otimes sH\to sH$ does not. `m3_obstruction` computes the least-squares distance from $m_3$ to these coboundaries. If it is nonzero, $\Omega$ is not formal.

## 3. A nonzero Massey product

Let

$$|\psi\rangle=\tfrac12\big(|000\rangle+|011\rangle+|101\rangle+|122\rangle\big)\in\mathbb C^2\otimes\mathbb C^3\otimes\mathbb C^3$$

with parties $A,B,C$. The pair supports are

$$\begin{aligned}
AB:&\ |00\rangle,\ |01\rangle+|10\rangle,\ |12\rangle\\
AC:&\ |00\rangle+|11\rangle,\ |01\rangle,\ |12\rangle\\
BC:&\ |00\rangle+|11\rangle,\ |01\rangle+|22\rangle
\end{aligned}$$

and the single-party supports are the full spaces. Write $E_{ij}=|i\rangle\langle j|$ and define 1-forms

$$\alpha=(E_{01},\,E_{01},\,E_{10}),\qquad \beta=(0,\,E_{12},\,0).$$

**Proposition.** $\alpha$ and $\beta$ are closed, $\langle\beta,\alpha,\alpha\rangle$ is defined, and it does not contain $0$. In particular $\Omega$ is not formal.

*Proof.* For a 1-form, $(d\omega)_{XY}$ is the compression of $\mathbb 1\otimes\omega_Y-\omega_X\otimes\mathbb 1$ to $\operatorname{supp}\rho_{XY}$.

*Closedness.* On $AB$, $\mathbb 1\otimes E_{01}$ and $E_{01}\otimes\mathbb 1$ both send $|01\rangle+|10\rangle$ to $|00\rangle$. On $|12\rangle$ the first gives $0$ and the second gives $|02\rangle$, which is orthogonal to the support. On $AC$, both $\mathbb 1\otimes E_{10}$ and $E_{01}\otimes\mathbb 1$ send $|00\rangle+|11\rangle$ to $|01\rangle$. On $BC$ they do the same, and both annihilate $|01\rangle+|22\rangle$. The remaining terms vanish or leave the support, so $d\alpha=0$. For $\beta$, $\mathbb 1\otimes E_{12}$ sends $|12\rangle$ to $|11\rangle$ on $AB$, and $E_{12}\otimes\mathbb 1$ sends $|01\rangle+|22\rangle$ to $|12\rangle$ on $BC$. Both are orthogonal to the supports, so $d\beta=0$.

*Defining system.* $\alpha\wedge\alpha=0$ by graded commutativity. The only surviving component of $\beta\wedge\alpha$ is

$$(\beta\wedge\alpha)_{AB}=-s_{AB}\,(E_{01}\otimes E_{12})\,s_{AB}=-\tfrac12\big(|01\rangle+|10\rangle\big)\langle12| .$$

Let $\sigma=(0,-E_{02},0)$. On $AB$, $-\mathbb 1\otimes E_{02}$ sends $|12\rangle$ to $-|10\rangle$, whose projection is $-\tfrac12(|01\rangle+|10\rangle)$. On $BC$, $E_{02}\otimes\mathbb 1$ sends $|01\rangle+|22\rangle$ to $|02\rangle$, which is orthogonal to the support. Hence $d\sigma=\beta\wedge\alpha$, and

$$\langle\beta,\alpha,\alpha\rangle\ni[\sigma\wedge\alpha],\qquad \sigma\wedge\alpha=|00\rangle\langle12|_{AB}.$$

*Non-triviality.* Consider the functional $\varphi(X)=\langle00|X_{AB}|12\rangle$, so $\varphi(\sigma\wedge\alpha)=1$. Both kets lie in $\operatorname{supp}\rho_{AB}$, so compression does not affect these matrix elements.

- On exact forms, $\varphi(d\omega)=\langle0|1\rangle\langle0|\omega_B|2\rangle-\langle0|\omega_A|1\rangle\langle0|2\rangle=0$.
- For any 1-form $\eta$, $\varphi(\beta\wedge\eta)=-\langle0|\eta_A|1\rangle\langle0|E_{12}|2\rangle=0$.
- For any closed 1-form $\eta$, $\varphi(\eta\wedge\alpha)=-\langle0|\eta_B|2\rangle$. The matrix element of $(d\eta)_{AB}=0$ between $|01\rangle+|10\rangle$ and $|12\rangle$ is exactly $\langle0|\eta_B|2\rangle$, so this vanishes.

So $\varphi$ is $1$ on every element of $\langle\beta,\alpha,\alpha\rangle$, including the indeterminacy $\beta\wedge H^1+H^1\wedge\alpha$. $\blacksquare$

`tests/test_exact.py` repeats this computation over $\mathbb Q$. It also checks that *all* cup products $H^1\times H^1\to H^2$ vanish for this state.

## 4. What is and is not claimed

- **Proved:** the proposition above.
- **Computed exactly:** all cup products of the example vanish, and its Betti numbers are $(8,7)$, or $(7,7)$ after removing $[u]$. These are the Betti numbers of the three-qubit GHZ state.
- **Computed numerically:** no nontrivial $m_3$ in the qubit, $2\times2\times3$ and $2\times2\times4$ families listed in `results/scan.json`. This is evidence, not a proof.
- **Not claimed:** any operational meaning of $m_3$, or formality of GHZ and W. For those, only $m_3$ to $m_5$ (three-qubit GHZ, four-qubit GHZ and W) were computed, and all vanish.

The structure depends on the state through the supports of its marginals, so $\|m_3\|$ need not be continuous. In the family of `figures/weight_sweep.png` it stays near $1.6$ as the weight of $|122\rangle$ tends to $0$, although it is zero for the three-term limit.

## 5. Open questions

1. Is $m_3$ trivial for every multi-qubit state?
2. Which correlation does $\langle\beta,\alpha,\alpha\rangle$ detect? Partial answer, with a conjecture, in [hypergraph_states.md](hypergraph_states.md), section 4.

Answered in [hypergraph_states.md](hypergraph_states.md):

- $m_3$ separates states with the same Betti numbers, isomorphic (zero) cup product rings and the same entangled pairs.
- Qubit GHZ and W states are formal for every $n\ge3$.

## References

1. T. Mainiero, *Homological Tools for the Quantum Mechanic*, [arXiv:1901.02011](https://arxiv.org/abs/1901.02011).
2. C. Ferko, E. Iyer, K. Mossayebi, G. Sanfey, *A Hodge Theory for Entanglement Cohomology*, [arXiv:2410.12529](https://arxiv.org/abs/2410.12529).
3. J.-L. Loday, B. Vallette, *Algebraic Operads*, Springer, 2012.
4. *Entanglement cohomology for GHZ and W states*, [arXiv:2512.19889](https://arxiv.org/abs/2512.19889).
