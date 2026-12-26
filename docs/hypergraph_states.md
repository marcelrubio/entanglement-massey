# Hypergraph states and what $m_3$ detects

Notation is that of [theory.md](theory.md). In particular $\Omega=\Omega^{\ge1}$ is non-unital and $H^1$ contains $[u]$. Parties are $V=\{1,\dots,n\}$ with $n\ge3$.

**Results**

| Statement | Status |
|---|---|
| Every hypergraph state of [1] is formal, so all its Massey products vanish | proved, section 2 |
| Closed formula for its Betti numbers | proved, section 2 |
| Qubit GHZ and W states are formal | proved, section 2 (W for $n\ge4$ uses the Betti numbers of [2]) |
| A continuous family built from W-class states has a nonzero Massey product | proved, section 3 |
| $m_3$ separates two states that agree on Betti numbers, cup products, entangled pairs and one-party spectra | exact computation, section 4 |
| Within one stratum of $2\times3\times3$, $m_3\ne0$ exactly when the pencil has a Jordan block | conjecture, section 4 |

## 1. The states

Let $g=(V,E)$ be a hypergraph whose hyperedges have at least two vertices. Following Quinta and André [1],

$$|g\rangle=\sum_{e\in E}\big(p_e|e^+\rangle_e+q_e|e^-\rangle_e\big)\otimes|e^0\rangle_{V\setminus e},\qquad p_e,q_e\neq0,$$

up to normalisation. Labels of different hyperedges are orthogonal at **every** vertex. In [1] all amplitudes are equal. Nothing below needs that, or needs $g$ to be connected.

For $I\subsetneq V$ the support of $\rho_I$ is an orthogonal sum $\bigoplus_eW_e(I)$, where $W_e(I)$ has dimension

$$r_e(I)=\begin{cases}2&\text{if } e \text{ meets both } I \text{ and } V\setminus I,\\1&\text{otherwise.}\end{cases}$$

If $e$ is split by $I$, a basis is $|\pm_I\rangle$. If $e\subseteq I$, the line is spanned by $p_e|{+_I}\rangle+q_e|{-_I}\rangle$. If $e\cap I=\emptyset$, it is spanned by the flags.

## 2. Hypergraph states are formal

**Theorem 1.** For $n\ge3$ the dg algebra $\Omega$ of $|g\rangle$ is formal. Let $\varepsilon=1$ if $V\in E$ and $0$ otherwise. Then $\beta_n=0$ and, for $1\le k\le n-1$,

$$\beta_k=\sum_{e\ne e'}\sum_{|I|=k}r_e(I)\,r_{e'}(I)+2\varepsilon\binom nk+\delta_{k,1}\big(|E|+\varepsilon\big)+\delta_{k,n-1}\big(|E|-1+\varepsilon\big),$$

where the first sum is over ordered pairs.

*Step 1: remove the top degree.* This works for any state. $\Omega^n=\mathbb C$, and $d:\Omega^{n-1}\to\Omega^n$ is onto. Choose a line $C\subset\Omega^{n-1}$ with $dC=\Omega^n$. Every element of $\Omega$ has degree at least 1, so $C\oplus\Omega^n$ is a dg ideal, and it is acyclic. Hence $\Omega\to\Omega/(C\oplus\Omega^n)=B/C$ is a quasi-isomorphism, where $B=\Omega/\Omega^n$.

*Step 2: blocks.* For $|I|<n$, $\operatorname{End}(\operatorname{supp}\rho_I)=\bigoplus_{e,e'}\operatorname{Hom}(W_{e'}(I),W_e(I))$. Since $W_e(I\sqcup J)\subseteq W_e(I)\otimes W_e(J)$, products in $B$ respect this decomposition, so $B=\prod_{e,e'}A_{ee'}$ as dg algebras.

*Step 3: $e\neq e'$.* The labels of $e$ and $e'$ are orthogonal at each vertex, so $u$ has no component in $A_{ee'}$, and $d=0$ there.

*Step 4: $e=e'\neq V$.* Split $A_{ee}$ into three subcomplexes.

- *Off-diagonal part*, spanned by $|\pm_I\rangle\langle\mp_I|$ with $e$ split by $I$. Adding a vertex of $e$ gives $0$, because $\langle+|-\rangle=0$ at that vertex. For fixed $T=I\cap e$ what is left is the augmented cochain complex of the simplex on $V\setminus e\neq\emptyset$, which is acyclic.
- *Weighted antisymmetric part*, spanned by $\operatorname{diag}(q_e,-p_e)$-type elements on split $I$, normalised to map to $0$ once $e\subseteq K$. It is a tensor product with the same augmented complex, so it is acyclic.
- *Constants* $1_I$. These form the cochains of the boundary of a simplex. Their cohomology is spanned by $u_e$ in degree 1 and by any single $y_e=1_{I_0}$ with $|I_0|=n-1$ in degree $n-1$.

(For the second item, $\operatorname{diag}(x_+,x_-)$ compresses to $(|p_e|^2x_++|q_e|^2x_-)/(|p_e|^2+|q_e|^2)$ when $e\subseteq K$; the antisymmetric part is the kernel of this functional.)

In $B$ we have $u_e^2=0$ and $u_ey_e=0$, so $G_{ee}=\langle u_e,y_e\rangle$ is a subalgebra with zero differential, and $G_{ee}\hookrightarrow A_{ee}$ is a quasi-isomorphism.

*Step 5: $e=e'=V$.* Now $e$ is split by every $I$ of size $1,\dots,n-1$. All $|\pm_I\rangle\langle\mp_I|$ are closed and none is exact. The diagonal part is two copies of the constants, one for each sign, with classes $x_\pm$ in degree 1 and $y_\pm$ in degree $n-1$. The products $|{+_I}\rangle\langle{-_I}|\wedge|{+_J}\rangle\langle{-_J}|=\pm|{+_K}\rangle\langle{-_K}|$ stay in this span. All other products vanish in $B$, because $\langle+|-\rangle=0$ and $x_\pm^2=0$. So these elements again span a subalgebra $G_{VV}$ with zero differential, quasi-isomorphic to $A_{VV}$.

*Step 6: conclusion.* Put $G=\prod_{e\ne e'}A_{ee'}\times\prod_eG_{ee}\subseteq B$. It has zero differential, and $G\hookrightarrow B$ is a quasi-isomorphism. The differential of $\Omega$ sends $y_e$ (or $y_+$ if $e=V$) to a nonzero multiple of a block weight, so we may take $C$ to be the line it spans, which lies in $G$. Comparing $0\to C\to G\to G/C\to0$ with $0\to C\to B\to B/C\to0$ shows that $G/C\hookrightarrow B/C$ is a quasi-isomorphism. Therefore

$$\Omega\ \xrightarrow{\ \sim\ }\ B/C\ \xleftarrow{\ \sim\ }\ G/C,$$

and $G/C$ has zero differential. So $\Omega$ is formal, and counting dimensions of $G/C$ gives the formula. $\blacksquare$

**Consequences**

- *GHZ.* $E=\{V\}$ shows that the $n$-qubit GHZ state is formal. The formula gives $\beta_1-1=\beta_{n-1}=2n+1$ and $\beta_k=2\binom nk$ in between, as in [2].
- *Borromean rings.* In [1] the Borromean link corresponds to GHZ. All Massey products of that state vanish, so this dg algebra does not see the Borromean pattern through a Massey product. Mainiero [3] suggested that higher structures might detect it. His suggestion concerned a dg *module*, which is not covered here.
- *What Betti numbers see.* The formula depends only on $n$, the sizes $|e|$ and the pairwise intersections $|e\cap e'|$. Different link classes can therefore share all Betti numbers. For example, the two trees on six vertices with degrees $(3,2,2,1,1,1)$ do.
- *Where Massey products must come from.* Flags at every party force formality. A nonzero Massey product needs components that are not fully flagged. Section 3 leaves out one flag.

**Proposition 2.** The $n$-qubit W state is formal for every $n\ge3$.

*Proof.* For $n\ge4$, $H$ is nonzero only in degrees $1$ and $n-1$ [2]. If all $k\ge3$ inputs of $m_k$ lie in $H^1$, the output lies in $H^2=0$. If one input lies in $H^{n-1}$ and the rest in $H^1$, the output lies in $H^n=0$; more inputs from $H^{n-1}$ only raise the degree. So every $m_k$ with $k\ge3$ vanishes.

For $n=3$, the closed 1-forms are the symmetric tuples $(X,X,X)$, spanned by $X=\mathbb 1,E_{01},E_{10},E_{11}$ (the dimension is 4). On each pair, $X\wedge Y$ is the compression of $X\otimes Y-Y\otimes X$ to a subspace of the symmetric space, which is zero. So the closed 1-forms, together with representatives of $H^2$, form a subalgebra of $B/C$ with zero differential and the full cohomology. $\blacksquare$

## 3. A family with a nonzero Massey product

Take a W-class three-qubit state and add one ket that is flagged by $|2\rangle$ at $B$ and $C$ but **not** at $A$:

$$|\psi\rangle=\lambda_0|000\rangle+\lambda_1|100\rangle+\lambda_2|101\rangle+\lambda_3|110\rangle+q|022\rangle .$$

**Proposition 3.** If $\lambda_0,\lambda_2,\lambda_3,q$ are nonzero, with $\lambda_1$ arbitrary and all amplitudes real, then $\Omega$ is not formal.

The first four terms are the normal form of a W-class state under local unitaries [4], and phases can be absorbed into local bases. So this covers every W-class $|w\rangle$ with an added term $q\,|a\rangle|22\rangle$, where $a$ is the unique direction for which $\langle a|w\rangle$ has rank one. The state of theory.md is the case $\lambda_1=0$, all other amplitudes equal, with $A$ relabelled.

*Proof.* The supports are

$$\begin{aligned}
AB:&\ |10\rangle,\ v=\lambda_0|00\rangle+\lambda_3|11\rangle,\ |02\rangle\\
AC:&\ |10\rangle,\ \lambda_0|00\rangle+\lambda_2|11\rangle,\ |02\rangle\\
BC:&\ \lambda_0|00\rangle+q|22\rangle,\ \lambda_1|00\rangle+\lambda_2|01\rangle+\lambda_3|10\rangle
\end{aligned}$$

Let $\alpha=\big(E_{10},\tfrac{\lambda_0}{\lambda_3}E_{01},\tfrac{\lambda_0}{\lambda_2}E_{01}\big)$ and $\beta=(0,E_{12},0)$.

*Closed.* On $AB$, both terms of $d\alpha$ send $v$ to $\lambda_0|10\rangle$, and $|02\rangle\mapsto|12\rangle$ is orthogonal to the support. $AC$ is the same. On $BC$, both terms send the second vector to $\lambda_0|00\rangle$ and kill the first. For $\beta$, the images $|01\rangle$ on $AB$ and $|12\rangle$ on $BC$ are orthogonal to the supports.

*Defining system.* $\alpha\wedge\alpha=0$. The product $\beta\wedge\alpha$ lives on $AB$, where it sends $|02\rangle$ to the projection of $-|11\rangle$, that is $-\lambda_3v/\|v\|^2$. This equals $d\sigma$ for $\sigma=(0,-\tfrac{\lambda_3}{\lambda_0}E_{02},0)$, so

$$\langle\beta,\alpha,\alpha\rangle\ni[\sigma\wedge\alpha],\qquad\sigma\wedge\alpha=\tfrac{\lambda_3}{\lambda_0}\,|10\rangle\langle02|_{AB}.$$

*Nontrivial.* Let $\varphi(X)=\langle10|X_{AB}|02\rangle$; both kets lie in the support.

- $\varphi(d\omega)=0$, because $\langle1|0\rangle=\langle0|2\rangle=0$.
- $\varphi(\beta\wedge\eta)=-\langle1|\eta_A|0\rangle\langle0|E_{12}|2\rangle=0$.
- For closed $\eta$, $\varphi(\eta\wedge\alpha)=-\langle0|\eta_B|2\rangle$. The matrix element of $(d\eta)_{AB}=0$ between $v$ and $|02\rangle$ is $\lambda_0\langle0|\eta_B|2\rangle$, so this vanishes.

Hence $\varphi=\lambda_3/\lambda_0\neq0$ on the whole of $\langle\beta,\alpha,\alpha\rangle$. $\blacksquare$

## 4. What $m_3$ detects

**A matched pair.** Consider the equal-weight states on $2\times3\times3$

$$|T\rangle:\ 000,\,001,\,012,\,100,\,120\qquad\qquad|N\rangle:\ 000,\,001,\,010,\,100,\,122 .$$

The following are exact computations.

| | $T$ | $N$ |
|---|---|---|
| Betti numbers $(\beta_1,\beta_2)$ | $(8,7)$ | $(8,7)$ |
| Cup products on $H^1$ | all zero | all zero |
| Entangled pairs | $AB,AC,BC$ | $AB,AC,BC$ |
| Characteristic polynomial of $5\rho_A$ | $x^2-5x+5$ | the same |
| Characteristic polynomial of $5\rho_B$ and of $5\rho_C$ | $x^3-5x^2+6x-2$ | the same |
| Nonzero Massey triples of basis classes | $0$ of $512$ | $64$ of $512$ |

So the two states have the same link class in the sense of [1] and the same entanglement entropy across every cut, and $m_3$ tells them apart. The cup products vanish, so triple products have no indeterminacy.

**What differs.** Write a $2\times3\times3$ state as a pencil $xM_0+yM_1$ of $3\times3$ matrices, with $A$ indexing the two matrices. Its Kronecker form classifies states under local invertible maps. For both states the determinant is a double root times a simple root, but

- $T$ has two $1\times1$ blocks at the double root. Up to local invertible maps, a Bell pair on $BC$ plus one ket.
- $N$ has a $2\times2$ **Jordan block**. Up to local invertible maps, a W state plus one ket.

**Conjecture.** Let $|\psi\rangle$ be a $2\times3\times3$ state with full local ranks, $(\beta_1,\beta_2)=(8,7)$, zero cup products and all three pairs entangled. Then $m_3\neq0$ if and only if the pencil has a Jordan block.

*Evidence.* `scripts/matched_pairs.py` checks every equal-weight state with full local ranks, up to relabelling. There are 1763 classes. In this stratum, 71 have two $1\times1$ blocks and $m_3=0$, and 26 have a Jordan block and $m_3\neq0$. Proposition 3 proves $m_3\neq0$ for a continuous family with a Jordan block. Equal-weight states are special, so this is not a proof.

**Cautions**

- The Betti numbers and $m_3$ of this complex are invariant under local unitaries but **not** under local invertible maps. A generic state with a Jordan block has Betti numbers $(4,3)$ and $m_3=0$. The conjecture is about the stratum, not about whole classes.
- `m3_obstruction` is unstable near this stratum. An error of $10^{-8}$ in the state leaves cup products of about that size, and the least-squares fit uses them with huge coefficients to cancel $m_3$. If the residual is $0$ but `norm(3)` is not, check the size of `norm(2)`.

## References

1. G. M. Quinta, R. André, *Genuinely multipartite entangled qudits: one rule to link them all*, [arXiv:2610.33160](https://arxiv.org/abs/2610.33160).
2. C. Ferko, K. Furuya, *Entanglement cohomology for GHZ and W states*, [arXiv:2512.19889](https://arxiv.org/abs/2512.19889).
3. T. Mainiero, *Homological Tools for the Quantum Mechanic*, [arXiv:1901.02011](https://arxiv.org/abs/1901.02011), section 1.3.
4. A. Acín et al., *Generalized Schmidt decomposition and classification of three-quantum-bit states*, [arXiv:quant-ph/0003050](https://arxiv.org/abs/quant-ph/0003050).
