# The approximation threshold for MAX-k-CUT at one Gaussian correlation

For a fixed integer \(k\ge3\), set \(a=-1/(k-1)\) and define
\[
 B_k=\sup_{d,f} \big(1-S_a(f)\big),\qquad
 S_x(f)=\Pr[f(X)=f(Y)],\quad \operatorname{Cov}(X,Y)=xI_d,
 \tag{K1}
\]
over ordinary measurable \(k\)-label partitions in every finite
Gaussian dimension. Marginals are standard and jointly Gaussian.
There is no balance constraint. Let \(T_k\) be the regular central
simplex, realized by the largest of \(k\) independent Gaussian scores.
Write \(P_k(x)=S_x(T_k)\) and \(\alpha_k=1-P_k(a)\).

**Theorem (one-correlation threshold).** For every fixed \(k\ge3\)
and every fixed \(\epsilon>0\), there is a deterministic polynomial-time
\((B_k-\epsilon)\)-approximation for nonnegative rational edge weights.
It is NP-hard to distinguish instances with optimum cut fraction at
least \(1-\epsilon\) from those with optimum at most \(B_k+\epsilon\)
for sufficiently small positive \(\epsilon\), even on simple unweighted
graphs. Thus approximation above \(B_k\) by any fixed positive amount
is NP-hard. The hardness statement imports the Unique Games theorem
below. No separation of complexity classes is assumed in the reduction.

**Corollary (large alphabets).** For every fixed
\(k\ge\lceil e^{160}\rceil\),
\[
 \boxed{B_k=\alpha_k=1-P_k\big(-1/(k-1)\big).}              \tag{K2}
\]
The usual Frieze–Jerrum rounding attains this ratio up to arbitrary
precision. This uses the [reduced cutoff](NEGATIVE_VOTING_REDUCED_CUTOFF.md).
Using just the [earlier Gaussian result](NEGATIVE_VOTING_INTERVAL.md)
gives the same conclusion for \(k\ge\lceil e^{3000}\rceil\). Pad
irrelevant coordinates in dimensions below \(k-1\). These are
fixed-alphabet claims with potentially very large constants.

## Audit of the inputs

* [Isaksson–Mossel, Theorem 1.13](https://arxiv.org/pdf/0903.3362v3)
  states the approximation conclusion under their simplex conjecture and
  UGC. We use Theorem 7.1 and the verifier from Appendix A.4, Lemmas
  A.7–A.8, directly. Theorem 7.1 includes \(a\), accepts simplex-valued
  test functions with small low-degree influences, and provides an
  ordinary Gaussian partition in dimension \(N(k-1)\) with stability
  within any prescribed error for \(N\) input coordinates. A comparison
  restricted to equal masses would miss some tests.
* [García-Soriano–Miyauchi, Theorem 4.8](https://arxiv.org/pdf/2609.35453)
  locates the minimum Frieze–Jerrum ratio at \(a\) for every \(k\ge3\).
  The power-series argument works for each candidate partition in
  (K1). We give it below, so we need no optimality premise for the
  rounding step. Tightness for a particular rounding rule by itself
  would leave the computational lower bound to prove.
* [OpenAI, The Unique Games Theorem, Theorem 1.1](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-Unique-Games-Theorem-September-23-2026/paper.pdf)
  supplies a deterministic polynomial reduction from 3SAT, for any
  fixed completeness loss and soundness in \((0,1/2)\), to explicit
  simple bipartite unweighted translation games over a fixed
  \(\mathbb F_2^s\). The alphabet size indexes the long code. Its
  characteristic places no restriction on the number of colours.
  This imports the theorem as stated. The underlying proof and its
  formalization have not been independently replayed here.
* The [positive-correlation counterexample, p. 3](https://arxiv.org/pdf/2612.31389)
  explicitly separates the negative MAX-k-CUT question. Only one
  negative correlation enters (K1). The argument uses no plurality
  extremal assertion at positive correlations.

## Algorithm and the endpoint

For total edge weight one use unit SDP vectors \(v_i\) with
\(x_{ij}=\langle v_i,v_j\rangle\ge a\) and maximize the weighted sum of
\(D(x_{ij})=(1-x_{ij})/(1-a)\). Simplex vectors for a discrete cut give
that cut's value. With a single shared matrix \(G\) of independent
standard normals, assign label \(f(Gv_i)\). Its edge value is
\(1-S_{x_{ij}}(f)\).

Write \(S_x(f)=\sum_{j\ge0} w_jx^j\) by Hermite projection.
The \(w_j\) are the total squared level norms over colours, nonnegative
and summing to one. Each \((1-x^j)/(1-x)\) is nondecreasing on
\([-1/2,1)\). For \(j=0,1\) it is constant. Otherwise its derivative
has numerator \(1-jx^{j-1}+(j-1)x^j\), nonnegative for \(x\ge0\)
by convexity of \(x^j\) there. For negative \(x\) even \(j\) is
immediate, and odd \(j\ge3\) costs at most
\(j2^{1-j}+(j-1)2^{-j}\le1\). Summing proves
\[
 1-S_x(f)\ge (1-S_a(f))D(x),\qquad a\le x\le1.             \tag{K3}
\]
This covers arbitrary partitions, including potential improvements
over \(T_k\). At \(x=1\) both sides vanish. The argument excludes
\(k=2\), where the feasible interval extends below \(-1/2\).

Here are implementation details for fixed accuracy. A partition
within any positive tolerance of (K1) can be replaced by one on
finitely many rational polyhedral cells, by Gaussian measure
approximation. Changing labels on measure \(\delta\) costs at most
\(2\delta\) at any correlation. The finite prescription below also
makes the choice effective. The SDP admits polynomial additive
accuracy by standard weak semidefinite optimization. In the affine
space with diagonal one the identity has a relative Frobenius ball
of radius \(|a|/2\) in the feasible body, which lies in a ball of
radius \(2n\) for \(n\) vertices. PSD and linear separation work over
rationals. Factor a rational feasible approximate optimum by
\(LDL^T\), approximating the square roots to obtain rational vectors
of Euclidean error at most \(\delta\). For any fixed nonconstant
affine test of the rounding, normalize its normal to length one.
The old test has Gaussian density bounded by one and the change has
second moment at most \(\delta^2\). The sign changes with probability
at most \(2\sqrt\delta+\delta\). A union bound over the fixed tests
allows arbitrarily small additive loss. Constant tests use the chosen
tie rule throughout.

For a deterministic choice expose the \(N\) entries of \(G\) one by
one. Given a prefix, a single edge depends on at most \(2d\) jointly
Gaussian scalar projections with rational covariance. Factor by
\(LDL^T\), omitting zero pivots, to integrate in at most \(2d\)
independent coordinates. Approximate each normal by an equally weighted
rational quantile grid with CDF error \(\lambda\). This takes
\(O(1/\lambda)\) points using midpoint quantiles approximated to
\(O(\lambda)\) by bisection and standard normal integration. For example
truncate at \(O(\sqrt{\log(1/\lambda)})\) and integrate the exponential
Taylor series there with remainder below the tolerance. Along each
coordinate the section of any edge test is a union of a bounded
number of intervals and possible boundary points. Thus replacing one
coordinate costs \(O_f(\lambda)\) uniformly in all other coordinates,
including degenerate sections. The grid comparisons at these conditional
integrals are signs of algebraic numbers of bounded degree with polynomial
bit size (only a fixed number of square roots). The same section
estimate on the next exposed entry implies that some grid value
preserves the current expected cut up to \(O_f(\lambda)\). Evaluate
each candidate by the edge integrals above and take the best estimate.
The total loss is \(O_f(N\lambda)\), so inverse polynomial \(\lambda\)
suffices. All additive losses can be allocated within
\(\epsilon(1-1/k)\), since the optimum is at least \(1-1/k\) by
independent labels. Zero total weight is trivial.

## The verifier with arbitrary degrees

Fix small \(\xi>0\). Use Theorem 7.1 with error \(\xi/4\) and
correlation \(a\) to choose degree \(D\ge1\) and influence threshold
\(\tau>0\). Take a Unique Games instance with completeness loss
\(\eta\) and soundness \(\delta<\xi\tau/(2D)\). We may decrease
\(\tau\) to be at most one. Index its alphabet by \([M]\), orient
each constraint as a permutation \(\pi_{vw}\) from right labels to
left labels, and remove isolated vertices.

Choose a left vertex \(v\) with probability proportional to degree
and two independent uniform neighbours \(w,w'\) given \(v\). Draw
\(x\) uniformly from \([k]^M\), and at each coordinate independently
draw \(y_j\) uniformly among the other \(k-1\) symbols. The channel
has eigenvalue \(a\) on mean-zero functions. Write
\((P_{vw}x)_i=x_{\pi_{vw}(i)}\). Place an edge between
\((w,P_{vw}x)\) and \((w',P_{vw'}y)\) of weight the probability
of the test. Aggregate repeated unordered edges. The graph is
loopless even when \(w=w'\), by simplicity of the outer game and
\(x\ne y\). All probabilities are rational and enumeration is
polynomial for fixed \(M,k\).

The dictatorship at each right vertex reads its assigned coordinate.
Both tested constraints hold with probability at least \(1-2\eta\)
by the edge-uniform marginals. On that event the outputs differ.
Conversely let \(f_w:[k]^M\to\{e_1,\ldots,e_k\}\) be any cut and
\(g_v=\mathbb E_{w\mid v} f_w\circ P_{vw}\). The acceptance is
\(1-\mathbb E_v S_a(g_v)\) for discrete product noise. If it exceeds
\(B_k+\xi\), left mass at least \(\xi/2\) has stability below
\(1-B_k-\xi/2\), since individual cut probabilities are at most one.
Each such \(v\) has a coordinate \(j_v\) of influence through degree
\(D\) greater than \(\tau\), or Gaussian replacement would contradict
(K1).

Choose \(j_v\) on those vertices and arbitrary labels elsewhere.
On the right independently choose label \(i\) with probability
\(\operatorname{Inf}_i^{\le D}(f_w)/D\), allocating leftover mass
arbitrarily. Here the influences sum squared norms over all output
coordinates. Summing over input coordinates counts each Fourier
term at most \(D\) times, so this is feasible. By convexity of squared
norms, the expected influence at \(\pi_{vw}^{-1}(j_v)\) given a
good \(v\) is at least the influence of \(g_v\) at \(j_v\).
The resulting expected satisfied edge fraction is at least
\(\xi\tau/(2D)\), contradicting soundness. This proves the weighted
gap. The choices of \(D,\tau\) precede the choice of outer alphabet.

## Simple unweighted graphs

For \(m\) positive edges of weights \(w_e\) summing to one, replace
each vertex by \(\mathbb F_q^2\), with \(q\) a sufficiently large
prime polynomial in \(m\) and the inverse error (Bertrand's postulate
and trial division suffice). Orient each edge once. Join \((b_1,b_2)\)
to \((c_1,c_2)\) across its two clouds exactly when
\[
 b_2+c_2-b_1c_1\in\{0,\ldots,\lfloor qw_e\rfloor-1\}\pmod q.
\]
Density is \(d_e=\lfloor qw_e\rfloor/q\). The adjacency matrix of
this pair minus \(d_e\) times the all-ones matrix has operator norm
at most \(q^{3/2}\). In the unitary Fourier basis of the second
coordinate the zero frequency cancels, and each other frequency
maps to its negative via a \(q\)-by-\(q\) Fourier matrix of norm
\(\sqrt q\) times a character sum of modulus at most \(q\).

For any colouring let the original vertices independently sample
from their cloud colour frequencies. For each edge, counting same
colours using this norm bound and Cauchy–Schwarz over colour classes
costs at most \(q^{3/2}q^2/q^4=1/\sqrt q\) in units of \(q^4\).
Total weight rounding costs at most \(m/q\), and the edge count
in these units lies in \([1-m/q,1]\). Thus the new optimum is at
most \((\mathrm{OPT}+m/\sqrt q)/(1-m/q)\) and at least
\(\mathrm{OPT}-m/q\) by monochromatic clouds. Taking
\(\eta,\xi,m/\sqrt q\) sufficiently small proves the stated promise.
For hardness of any ratio \(B_k+\epsilon\), use a smaller promise
error \(\zeta\) with \((B_k+\epsilon)(1-\zeta)>B_k+\zeta\).
The NP-hardness statement concerns the gap problem. Excluding a
randomized algorithm by it would require the corresponding randomized
complexity assumption.

## A finite approximation to the remaining optimizer

**Proposition.** In dimension \(d\ge 100\), choose a finite Euclidean
\(1/d\)-net of the unit sphere made of rational unit vectors and
partition by greatest inner product with these vectors. Let \(C_{k,d}\)
be the greatest Gaussian disagreement at \(a\) over all colourings of
these cones. Then
\[
 C_{k,d}\le B_k\le C_{k,d}+40/d .                           \tag{K4}
\]
This uses just one free-mass objective. For related dimension
reduction preserving more statistics see
[Ghazi–Kamath–Raghavendra](https://arxiv.org/pdf/1708.03808).
No dimension theorem for exact minimizers is assumed.

Indeed write \(U=X/|X|,\ V=Y/|Y|\) for \(d\)-dimensional inputs at
correlation \(a\), and \(h=U\cdot V\). The Hermite expansion of
\(x/|x|\) has total mass one, only odd degrees and degree-one mass
\((\mathbb E|X|)^2/d\ge1-1/d\) by Gaussian Poincaré. Thus
\(|\mathbb Eh-a|\le1/(2d)\). Also
\(\mathbb E|X||Y|/d\ge(\mathbb E|X|)^2/d\) by the even expansion of
the norm. With \(Z=|X||Y|/d\),
\[
 \mathbb E(1-Z)^2\le(2+2a^2)/d,\qquad
 \mathbb E(Zh-a)^2=(1+a^2)/d .
\]
These follow by expanding Gaussian fourth moments. Since \(|h|\le1\),
the squared triangle bound gives \(\mathbb E(h-a)^2\le7.5/d\).
Replace \(U,V\) by their nearest net points, giving inner product \(H\)
with \(|H-h|\le2/d\). Then \(|\mathbb EH-a|\le2.5/d\) and
\(\mathbb E(H-a)^2\le(\sqrt{7.5/d}+2/d)^2\le8.7/d\).

For any candidate \(f\) in any dimension, colour the net by \(f(GU_j)\)
using the same Gaussian matrix for all net points \(U_j\). Average
collision is \(\mathbb E S_H(f)\). On \([-1,1]\),
\[
 |S_x(f)-S_a(f)-S'_a(f)(x-a)|\le4(x-a)^2,\quad |S'_a(f)|\le1.
\]
For \(x^j\) the second divided difference at \(x,a,a\) is bounded
by \(\sum_{l\ge0}(l+1)|a|^l\le4\), and the derivative at \(a\)
by \(j2^{1-j}\le1\). Sum with the nonnegative weights. Some
colouring therefore loses at most \((2.5+4\cdot8.7)/d<40/d\).
Take the supremum to get (K4). Rational sphere points are dense by
stereographic projection. A finite cover can be found by enumeration
and real polynomial feasibility. Cone pair probabilities are computable
to arbitrary absolute precision by the same fixed-dimensional grids as
above. The search is finite and very large.

## The four-colour question

For \(k=4\), [Table 3 of García-Soriano–Miyauchi](https://arxiv.org/pdf/2609.35453)
encloses \(\alpha_4\) between \(0.857487\) and \(0.857488\). Together
with the [spherical cap comparison (SC1)](FOUR_CUT_CAPS.md) this gives
\[
 0.857487\le\alpha_4\le B_4\le0.859695 .
\]
The same comparison excludes all possible improvements with
centroid rank at most two and even a band of width 0.1 about
any plane in the three-dimensional span of the normalized centroids.
This restriction does not bound the number of input coordinates.
The [two exact comparisons (FO1–FO3)](FOUR_CUT_ORBITS.md) exclude
balanced winners of homogeneous linear scores and every rule whose
odd part is equivariant under permutations of four tetrahedral scores
in some frame, with any additional inputs fixed by the permutations.
A general competitor can still have an asymmetric odd part.
The equality \(B_4=\alpha_4\) is equivalent to global tetrahedral
minimality at \(-1/3\). Any strict Gaussian counterexample gives a
strictly better polynomial approximation by (K3), without mixing
rounding schemes. By [the local theorem (N1)](TETRAHEDRAL_NEGATIVE_PAIRED_LOCAL.md)
every such counterexample stays a dimension-independent positive
distance from the tetrahedron. The [fixed-dimensional minimizer
argument](NEGATIVE_VOTING_MINIMIZERS.md) permits restricting a search
for counterexamples to ordinary minimizing partitions. By
[convex rigidity (FC2)](FOUR_CUT_CONVEX.md), any such improving
minimizer must have a nonconvex cell and change labels on a set
of positive measure under every fixed contraction toward zero.
Neither local minimality nor a finite evaluation of (K4) proves global equality.
