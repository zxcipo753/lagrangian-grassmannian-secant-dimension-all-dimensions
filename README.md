# Secant Dimensions of Complex Lagrangian Grassmannians

Qian Peng and Peiwei Wu · December 30, 2026  
Corresponding author: [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py)

## The dimension formula

Let $X_n=\mathrm{LG}(n,2n)$ in its minimal embedding over $\mathbb C$.
The order $r$ counts points in the secant construction. Put

$$
s_n=1+\binom{n+1}{2},\qquad
N_n=\binom{2n}{n}-\binom{2n}{n-2}=C_{n+1}.
$$

For every $n\ge 3$ and $r\ge 1$ the affine cone has dimension

$$
\dim\widehat{\sigma_r(X_n)}=
\begin{cases}
32 & (n,r)=(4,3),\\
40 & (n,r)=(4,4),\\
\min\{N_n,rs_n\} & \text{otherwise}.
\end{cases}
$$

The projective dimension is one less. The first filling order is
$\lceil N_n/s_n\rceil$, except that it is five for $n=4$.

This proves [Boralevi and Buczyński, Conjecture 1.2](https://arxiv.org/abs/1006.1925v2).
Their Theorem 1.1 gives projective dimensions 31 and 39. The third
secant has defect one. At order four the parameter defect of their
Definition 3.1 is $4\cdot11-40=4$, and the ambient codimension is
$42-40=2$. Section 2 proves the upper bounds on a dense family and
specifies a signed integral $40\times40$ tangent minor of determinant
$-96$.

## How the proof works

At $n=13$ the $29\,070$ tangents must account for every ambient
direction. After a hyperbolic pair is split off, one component falls
short by 38 dimensions. Ten pairs and one triple of points lift
$10\cdot3+8=38$ relations into this component. A second cut produces
individually movable lines. The proof reserves these lines until the
larger subspaces have been inserted.

The geometric arguments, generic-rank assertions and uniform estimates
are proved in the paper. The construction is related to two works of
Qian Peng and Peiwei Wu, both dated December 30, 2026.

- [Secant Dimensions of Complex Spinor Varieties](https://github.com/zxcipo753/spinor-variety-secant-dimension-all-dimensions),
  commit [`fa4537f`](https://github.com/zxcipo753/spinor-variety-secant-dimension-all-dimensions/commit/fa4537f).
- [Secants of Chow varieties of split forms and the quadratic exception](https://doi.org/10.5281/zenodo.25801263).

## Reproducing the checks

Run from this directory with Python 3.8 or later and Tectonic.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
tectonic -X compile main.tex
~~~

Check the distributed files before recompiling, since a new PDF may have
a different creation timestamp. The verifier uses only the Python
standard library and reads no external data. Its assertions must be
enabled.

| Range | What the program checks |
|---|---|
| $n=3,4$ | Signed tangent matrices modulo 101 and the integral minor at $(4,4)$. |
| $5\le n\le9$ | For each dimension, one binary matrix certifies both critical ranks. The construction uses integer symmetric graphs with fixed seeds. |
| $10\le n\le19$ | All 18 distinct critical orders, the six lists of subspaces, and every required insertion inequality. The smallest tested margin is seven. |
| $n\ge20$ | Nonnegative forward differences of the cleared polynomials used in Section 7. Further numerical examples check individual allocations. |

The program also checks sample signed lifts and projections for
$10\le n\le20$. The proof for arbitrary dimensions is in Sections 3–7.
For $10\le n\le19$ the program checks counts and inequalities without
constructing the full tangent matrices.

A successful run ends with

~~~text
PASS: exact finite checks and uniform bounds verified (affine rank 40 at n=4, r=4).
~~~
