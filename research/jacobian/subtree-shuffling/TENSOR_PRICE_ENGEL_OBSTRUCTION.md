# Local tensor prices and cubic Engel cancellations

The cubic inverse problem asks whether a particular **sum** of tree
contractions vanishes. The local spectral prices of the multiplication
tensor, even together with its coefficient support and the exact Jacobian
nilpotency index, do not determine the vanishing of individual contractions
or of that sum. The two retained benchmarks give this obstruction at
inverse degrees \(29\) and \(207\).

## The applicable spectral comparison

For a characteristic-zero field \(K\) and a finite-dimensional
\(K\)-space \(V\), write a symmetric ternary multiplication tensor as
\(\mu\in V\otimes(V^*)^{\otimes3}\), with \(H(x)=\mu(x,x,x)\).
Then \(JH(a)b=3\mu(b,a,a)\). A planar ternary tree \(T\) with \(k\)
internal vertices gives a multilinear map \(M_T\) on \(2k+1\) leaf
arguments by composing copies of \(\mu\) along its edges. The degree
\(2k+1\) inverse polynomial is the sum of \(M_T(x,\ldots,x)\) over the
planar trees at that grade. The length-\(p\) shuffle sums vanish when
\((JH)^p=0\). The unresolved rational test is whether the weighted inverse
vector belongs to the relation span. [Bisi et al., Lemma 3.3 and
Theorem 1.4](https://doi.org/10.1112/jlms.70416).
[Inverse-degree equivalence](SUBTREE_SHUFFLE_AND_INVERSE_DEGREE.md#inverse-degree-interpretation).

In the Euclidean-price theorem, each finite positive-diameter placement
of tensor legs uses a positive multiple of the logarithm of a spectral
point. Local linear maps can only decrease that point, so invertible
local maps preserve it. Tensor products add prices, and a contraction
has an upper bound from the supplied tensors and wires. The addition
bound in equation (2.3) is also an upper bound. Strict comparison in
Lemma 2.2 assumes a strict inequality at **every** spectral point for
two nonzero tensors on a fixed party set, and yields restrictions
between tensor powers with a bounded direct-sum factor.
[OpenAI, Theorem 1.1 and §§2.1–2.4, pinned
preprint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf).

## Equal local prices and support with different inverse degrees

**Proposition.** Suppose a homogeneous cubic \(H\colon K^n\to K^n\)
has exact Jacobian nilpotency index \(p\ge2\) and \(I-H\) is a polynomial
automorphism of inverse degree \(D>3^{p-1}\). There are two homogeneous
cubic maps in dimension \(2n+p\), both of exact Jacobian nilpotency
index \(p\), whose multiplication tensors have the same prices at every
placement and the same coefficient support, with inverse degrees
\(D\) and \(3^{p-1}\).

Let \(C_p(z)=(0,z_0^3,\ldots,z_{p-2}^3)\) on \(K^p\). Its Jacobian
has just the subdiagonal \(3z_j^2\) for \(0\le j\le p-2\). The
\((p-1)\)-st power has the entry \(3^{p-1}\prod_{j=0}^{p-2}z_j^2\)
and the \(p\)-th power is zero. Its inverse recursion is
\(G_0=z_0\) and \(G_{j+1}=z_{j+1}+G_j^3\). On the \(z_0\)-axis the
last coordinate is \(z_0^{3^{p-1}}\), and the recursion bounds the
ordinary degree by \(3^{p-1}\).

In the same coordinates \((x,y,z)\) for both maps, put
\[
H_\pm(x,y,z)=\left(\tfrac12H(x+y),\ \pm\tfrac12H(x+y),\ C_p(z)\right).
\]
Changing from \(+\) to \(-\) applies the invertible output map
\(\operatorname{diag}(I_n,-I_n,I_p)\) to the polarized multiplication
tensor and leaves its three input legs alone. This preserves all
local spectral values, including when several legs share one site.
The tensors have the same support in these coordinates, and their
coefficients differ only by signs.

Conjugate both maps using \(u=x+y,\ v=x-y\). Their expressions are
\[
\widetilde H_+(u,v,z)=(H(u),0,C_p(z)),\qquad
\widetilde H_-(u,v,z)=(0,H(u),C_p(z)).
\]
On the first two blocks the Jacobian of the minus map squares to
zero. Both maps have exact index \(p\) because of \(C_p\), and the plus
map has the original Jacobian of \(H\) on the \(u\)-block. The inverse
on the first two blocks is \(((I-H)^{-1}(u),v)\) for the plus map and
\((u,v+H(u))\) for the minus map. The \(z\)-block contributes inverse
degree \(3^{p-1}\) to each. Invertible linear conjugation preserves
ordinary degree, giving the asserted pair.

The length of every wire, bond dimension and local gate price can
therefore agree for the two instances of the same tree. In the minus
map, a multiplication on the \((u,v)\)-block has zero \(u\)-component
and depends on the \(u\)-components of its arguments only. Hence each
tree with at least two internal vertices vanishes on this block because
some internal vertex receives an internal child's output. In the original
\((x,y)\)-coordinates this is the cancellation between the
two output blocks. On the chain block, the weights \(3^j\) on \(z_j\)
add at each multiplication. Every tree with more than
\(3^{p-1}\) leaves therefore vanishes on the chain block as well.
At degree \(D\) some tree of the plus map survives, since their summed
diagonal evaluations give a nonzero inverse term. The same tree of
the minus map vanishes as a multilinear map.

## Exact benchmarks at the original top degree

| Exact index \(p\) | Original witness | Pair dimension | Plus inverse degree | Minus inverse degree |
| --- | --- | ---: | ---: | ---: |
| 3 | [48-variable cube-zero map](CUBIC_CUBE_ZERO_SHARP48.md) | 99 | 29 | 9 |
| 4 | [58-variable index-four map](CUBIC_INDEX_FOUR_SYZYGY58.md) | 120 | 207 | 27 |

The original witnesses are graded by positive weights with unique
weight-one input \(x_0\) and unique degree-maximizing output of weight
\(D\). The weights add at each multiplication, so a tree with \(D\)
leaves can have only the coefficient with all leaf inputs \(e_0\)
and that maximal-weight output. Its tensor is either zero or a
nonzero multiple of \(e_{\rm top}\otimes(e_0^*)^{\otimes D}\).
The same holds for the sum over all planar trees of that grade.
The cube-zero witness has coefficient
\(c=8803690708443294969/95329784685296\) in its top inverse term.
The index-four witness has coefficient \(-2c^7\). The literal
rational checkers verify these two coefficients and exact nilpotency
indices. [Cube-zero checker](verify_cubic_cube_zero_sharp48.py).
[Index-four checker](verify_cubic_index_four_syzygy58.py).

At each benchmark grade there is also a zero tree on the original
witness. The ternary comb with \(k=(D-1)/2\) internal vertices and
two leaves off the spine at each vertex evaluates at \(e_0\) to
\(L_{e_0}^k(e_0)=0\), since \(k\ge p\). The weight argument makes
the entire multilinear tensor of that comb zero. In contrast,
every surviving tree and the nonzero sum have price \(0\) at
every placement, since each is rank one. The zero tensor has
price \(-\infty\). Thus the output prices detect zero once the
contraction or sum is known, and no positive price lower bound
is available on these nonzero top coefficients.

## A polarized cancellation in the cube-zero benchmark

Let \(A=JH(e_0)\), \(C=JH(e_1)\) and
\(B=JH(e_0+e_1)-A-C\) for the 48-variable map. Then
\[
JH(te_0+se_1)=t^2A+tsB+s^2C.
\]
The following are the contributions to the \(t^4s^2\) coefficient of
\(JH(te_0+se_1)^3 e_0\). They can be reproduced by differentiating
each [literal cubic term](cubic_cube_zero_sharp48.json), retaining
the quadratic monomials \(x_0^2,x_0x_1,x_1^2\) in the Jacobian to
form \(A,B,C\), and applying each matrix word to \(e_0\).

| Matrix word | Value on \(e_0\) |
| --- | --- |
| \(A^2C\) | \(27e_6\) |
| \(AB^2\) | \(-108e_6\) |
| \(ACA\) | \(27e_7\) |
| \(BAB\) | \(0\) |
| \(B^2A\) | \(108e_8\) |
| \(CA^2\) | \(81e_6-27e_7-108e_8\) |

The six vectors sum to zero. This is the length-three Engel
polarization on a comb with four off-spine inputs \(e_0\) and two
off-spine inputs \(e_1\), grouped according to the quadratic terms
at its three vertices. Each nonzero vector has price zero. The
ordinary-sum upper bound allows a nonzero output at that same price,
even though the actual sum cancels.

## What the index-four test still needs

An invariant of uncontracted gate tensors and wire costs loses the
identification of the output space with the input space used by
every composition. A method using prices would need a construction
that retains that identification and controls the actual signed
shuffle sums. If a grade relation matrix \(R\) and weighted column
\(u\) are put directly on two sites a distance \(d>0\) apart, the
price is \(d\log_2\) of ordinary matrix rank, because a rank-\(r\)
matrix is mutually restrictable with a wire of dimension \(r\).
Comparing the prices of \(R\) and \([R\mid u]\) is exactly the
existing rank test. A smaller price comparison would need its own
proof that it detects this augmented rank difference. In particular,
the grade-\(104\) test and the finite weighted interval for a ceiling
of \(207\) remain open.
[Exact obligations](INDEX_FOUR_FINITE_WEIGHTED_TEST.md#the-grade-104-membership-problem).
