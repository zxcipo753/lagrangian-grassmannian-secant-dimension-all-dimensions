# Secant Dimensions of Complex Lagrangian Grassmannians

Peiwei Wu and Qian Peng · December 30, 2026 · Version 1.0.1  
Corresponding author Qian Peng · [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Verification program](verify.py)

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

For $n\ge5$ and $1\le r<\lfloor N_n/s_n\rfloor$, a general point of
$\sigma_r(X_n)$ lies in the span of a unique unordered set of $r$
points of $X_n$. This follows from the dimension formula and
[Massarenti and Mella's criterion](https://doi.org/10.1215/00127094-2023-0072).
At the floor itself the dimension count gives finiteness and leaves
the number of decompositions undetermined.

## How the proof works

For $n=13$, the $29\,070$ tangents must span every ambient direction.
After a symplectic pair is split off, two consecutive choices for
the number of planes projecting onto the pair leave a deficit of 38
or a surplus of 39 in one component. Ten pairs and one triple of
points recover $10\cdot3+8=38$ directions from relations in another
component. A second splitting produces lines that move independently.
Setting them aside leaves room to prove independence of the larger
subspaces.

The two related papers below develop the restriction argument for
split forms and the construction with pairs and triples for spinors.
The dates link to the records used in the paper.

- [Secants of Chow varieties of split forms and the quadratic exception](https://doi.org/10.5281/zenodo.25801263)
  ([30 December 2026](https://zenodo.org/records/25801264)).
- [Secant Dimensions of Complex Spinor Varieties](https://doi.org/10.5281/zenodo.25804035)
  ([30 December 2026](https://zenodo.org/records/25804036)).

The [Baur–Draisma–de Graaf project](https://github.com/Brian141421/BDdGLeanFormalization-release)
reports a result for ordinary Grassmannians in the full exterior
power. The dimension proof here treats isotropic planes in the
primitive subspace and uses no rank claim from that project.

## Reproducing the calculations

The verifier requires Python 3.8 or later, with assertions enabled.
It uses the standard library and reads no external data.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
~~~

The proof uses the binary ranks for $5\le n\le9$ and the integer
allocations for $10\le n\le19$. The latter use the 365 independent
tangents from $n=9$ at $n=10$. The geometric arguments and the
uniform estimates for $n\ge20$ are proved in the paper.

| Range | What the program checks |
|---|---|
| $n=3,4$ | Signed tangent matrices modulo 101 and the integral minor at $(4,4)$. |
| $5\le n\le9$ | For each dimension, one binary matrix certifies both critical ranks. The construction uses integer symmetric graphs with fixed seeds. |
| $10\le n\le19$ | All 18 distinct critical orders, the six lists of subspaces, and every required insertion inequality. The smallest tested margin is seven. |
| $n\ge20$ | Nonnegative forward differences of the cleared polynomials used in Section 7. Further numerical examples check individual allocations. |

The program also checks sample signed lifts and projections for
$10\le n\le20$. For $10\le n\le19$ the program checks counts and
inequalities without constructing the full tangent matrices.

A successful run ends with

~~~text
PASS: exact finite checks and uniform bounds verified (affine rank 40 at n=4, r=4).
~~~
