# Reversing the unknot band via strong inversions

Let \(J\subset S^3\) have a strong inversion \(h\) and quotient tangle
\(T\) in the preferred framing. Thus \(\tau(\infty)=U\) is the unknot,
and \(\Sigma_2(\tau(p/q))=S^3_{p/q}(J)\). Put \(L=\tau(0)\).
The question is whether a **nontrivial** \(J\) can give
\(V_L(t)=-t^{1/2}-t^{-1/2}\), with \(V_U=1\).

The following criterion uses the symmetric Alexander polynomial of the
**lift** \(J\), normalized by \(\Delta_J(1)=1\), and Watson's relatively
bigraded invariant \(\varkappa(J,h)\) over \(\mathbb F_2\). Form its
integer graded Euler polynomial
\[
 S(t)=\sum_{u,q}(-1)^u t^{q/2}
          \dim_{\mathbb F_2}\varkappa^{u,q}(J,h).
\]
Here \(u\) is homological degree, \(q\) is the usual doubled quantum
degree relative to the Jones exponent, and we translate the gradings to
use integral \(u,q/2\). The latter is possible by pairing with an odd
integer filling, a knot. Write \(\doteq\) for equality up to
\(\pm t^m\) with \(m\in\mathbb Z\), and set
\[
 d=|S(-1)|,\quad H(t)=1+t+t^2,\qquad
 C_d(t)=H(t)\frac{1-(-t)^d}{1+t}.
\]

**Criterion.** In the band orientation,
\[
 V_L=-t^{1/2}-t^{-1/2}
 \quad\Longleftrightarrow\quad
 \Delta_J''(1)=0\quad\text{and}\quad S(t)\doteq C_d(t). \tag{1}
\]
For \(d=0\) the Euler condition is \(S=0\) and by itself suffices.
For \(d>0\) the required span in \(t\) is \(d+1\).
In particular, nonvanishing of the vector space is a different test
from the Euler condition. For a nontrivial lift satisfying (1) we also
obtain \(\dim\varkappa>d\).

**Search result.** The 84 prime knot types through nine crossings in
KnotInfo leave nine possibilities after the Alexander test. All 15 of
their tabulated strong inversions fail the Euler test, using the published
Khovanov computations of Kotelskiy, Watson and Zibrowius (KWZ). This
bound is on the crossing number of the prime lift, with no bound on
the branch diagrams. There is also a product obstruction below for
arbitrarily many concatenated quotient tangles.

## The lift and the normalization

We use [Watson, Proposition 9 and Theorem 1](https://arxiv.org/pdf/1311.1085)
and [KWZ, §1, pp. 225–226](https://msp.org/obs/2022/5-1/obs-v5-n1-p10-p.pdf)
for the quotient correspondence, surgery convention and detection of
the unknot by vanishing of \(\varkappa\). The meridional filling joins the
two ends on each side. The zero filling closes straight across from
left to right. It has determinant zero by its cover, so cannot be a knot.
There are just two arcs, and hence each runs between the two sides,
with the zero filling closing each to itself. Orient them oppositely
along the tangle, as induced by the meridional unknot. This is the band
orientation on \(L\). The existence of an orientation giving the unlink
polynomial suffices. In fact \(V'_L(1)=-3\operatorname{lk}(L)\) in our
convention, by differentiating the skein relation at a mixed crossing
and changing such crossings to split the components. The split value
has derivative zero since \(V_K(1)=1,V'_K(1)=0\) for knots, also by the
skein relation and crossing changes. Thus the linking number must vanish,
and reversing one component then leaves writhe and Jones value unchanged.

The [oriented band argument](EKT_BAND_HOMOLOGY.md#from-an-oriented-band-to-a-jones-counterexample)
explains both directions of the reduction. A nontrivial lift cannot have
a split \(L\). Indeed the split-band theorem used there gives a sphere
meeting the band in one spanning arc and both components are unknots.
The outside tangle then has a separating disk and each arc is trivial
in its ball, so it is rational. Its branched cover is a solid torus,
forcing \(J=U\). Conversely the standard strong inversion of the unknot
gives the trivial tangle in the preferred framing, hence split \(L\).
Thus a nontrivial \(J\) passing (1) would yield a counterexample of
unknotting number one and infinitely many distinct unit-Jones knots
by full twists. An unknotting-number-one counterexample supplies such
a pair via its smoothing and the meridional unknot filling.

Use [Kauffman's bracket, Theorem 2.8](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/kauffmanjones.pdf),
with \(r=A^{-2}\), \(t=r^2\), \(\delta=-r-r^{-1}\), and one circle
evaluated as 1. Multiply the bracket vector of \(T\) by
\((-A^3)^{-w_\infty}\) using the writhe of the meridional diagram.
Write this vector as \(a I+b E\), where \(I\) goes straight through
and \(E\) pairs on each side. The two closures give
\[
   a+\delta b=1,\qquad V_L=\delta a+b,\qquad
   V_L-\delta=\frac{\delta^2-1}{\delta}(a-1).                 \tag{2}
\]
In particular the target is \(a=1\). These identities are rational
function identities before evaluation. The coefficient \(a\) lies in
\(\mathbb Z[t^{\pm1}]\). Indeed it is Laurent in \(A\), and solving
(2) gives \(a=(\delta V_L-1)/(\delta^2-1)\) rational in \(t\) since
the two-component Jones exponents are half-odd-integral. Invariance
under \(A\mapsto iA\) leaves only powers divisible by four.
As \(\delta^2-1=H(t)/t\), (2) gives
\[
    -r V_L=\frac{H(t)a(t)+t}{1+t}.
\]
The left side vanishes at \(-1\) by the zero determinant. Thus the
numerator has a double zero there, equivalently
\[
                         a(-1)=1,\qquad a'(-1)=0.            \tag{3}
\]

## Casson information at the neighboring knot

Use the full twist \(K_+\) with positive crossing at the band, whose
change to negative cancels the pair and gives \(U\). The smoothing
is \(L\), and the cover of \(K_+\) is surgery of slope \(1/2\) or
\(-1/2\) on \(J\). The normalized skein relation and (2) give
\[
 V_{K_+}-1=t(r-r^{-1})(V_L-\delta)
         =-\frac{(t-1)H(t)}{1+t}(a-1).
\]
It follows from (3) that \(V_{K_+}(-1)=1\) and
\(V'_{K_+}(-1)=a''(-1)\).

In fact \(\sigma(K_+)=0\). One crossing change gives
\(|\sigma|\le2\). To see this, use Seifert surfaces from the same
oriented smoothing disks and bands on the two diagrams. The changed
band differs by a full twist, which changes the symmetrized Seifert
form by a rank-at-most-one matrix (twice the signed product of the
two traversal numbers of that band). Also the symmetric normalized
Alexander polynomial has value \(1\bmod 4\) at \(-1\), by pairing
opposite exponents. Its absolute value there is the determinant 1.
For a genus \(g\) Seifert matrix \(B\), this value is
\((-1)^g\det(B+B^T)\), of sign \((-1)^{\sigma/2}\) by inertia.
Consequently \(4\mid\sigma\), proving the claim.

Apply [Mullins's formula as stated by Greene and Watson, Theorem 13](https://arxiv.org/pdf/1106.5559#page=6)
to **the neighboring knot**. The formula requires nonzero determinant,
which rules out using \(L\) itself. In the Walker normalization it gives
\[
  \lambda(\Sigma_2(K_+))=
  -\frac{V'_{K_+}(-1)}{6V_{K_+}(-1)}+\frac{\sigma(K_+)}4.
\]
Use [Ni and Zhang, equation (6.2)](https://arxiv.org/pdf/1607.05685#page=22)
for the matching normalization
\(\lambda(S^3_{p/q}(J))=-s(q,p)+(q/p)\Delta_J''(1)\).
Here \(p=1,\ q=\pm2\) and the Dedekind sum is empty. This gives
\[
             |a''(-1)|=12|\Delta_J''(1)|.                  \tag{4}
\]
The absolute value avoids a sign choice for the lifted twist. The
calculation for \(+1\) surgery in
[Ravelomanana, proof of Corollary 5.9](https://arxiv.org/pdf/1505.00238#page=21)
motivates the test. We need the rational slope in (4), with no cosmetic
surgery assumption. Equivalently, the Alexander test asks that the
quadratic Conway coefficient \(a_2(J)=\Delta_J''(1)/2\) vanish.

## Extracting the relative Euler polynomial

For clarity, count integer twists \(n\) so that adding one positive
braid crossing to parallel oriented strands increases \(n\). Reflect
slope coordinates if needed, and denote by \(k\) the signed integer for
which the rational summand pairs as the \((2,n-k)\) torus link.
Only \(|k|\) will occur in the test. The reduced Khovanov coefficients
are in \(\mathbb F_2\) throughout. The pairing facts we use are as follows.

* [KWZ, Theorem 3.1, Example 2.2 and Lemma 3.6](https://msp.org/obs/2022/5-1/obs-v5-n1-p10-p.pdf)
  give one rational component \(r_1(k)\) and special components
  \(s_{2n_i}(\infty)\). The special part paired with the integer filling
  is Watson's invariant up to grading shifts. In the proof of Lemma 3.6
  the resolution maps preserve the component splitting and are
  isomorphisms on the special part. This uses the unknot meridional
  closure. We impose no conjecture on the lengths of special components.
* [The geometric pairing theorem, Theorem 1.9 and Example 6.6](https://arxiv.org/pdf/1910.14584)
  gives a bigraded pairing up to grading shifts. Thus the rational
  part contributes, up to a single overall shift, the reduced Khovanov
  homology of the standard rational pairing. Indeed \(r_1(k)\) itself
  comes from a rational tangle, and integer twist subtraction leaves
  the two-braid closure with \(n-k\) twists. The integer grading shift
  in homological degree may introduce a sign in the Euler polynomial.
* [Watson, §§1–3, especially the positive crossing sequence and Lemma 13](https://arxiv.org/pdf/1311.1085)
  gives the grading behavior of positive resolutions. The map from
  \(n+1\) to \(n\) preserves homological degree and lowers the Jones
  exponent by \(1/2\) when the parallel orientation is used. It is the
  projection to the braid smoothing. In the usual grading of a state
  the extra positive crossing raises the quantum grading of that
  smoothing by one. The special summand therefore stays in bounded
  Jones degrees after multiplication by \(t^{-n/2}\). This bound uses
  the isomorphisms on that summand, not a dimension comparison alone.

For a direct trace calculation take \(n\) large, positive and odd.
Normalize the closure of the product with the \(n\)-crossing braid by
\((-A^3)^{-w_\infty-n}\), then multiply by \((-r)^{1-n}\). Denote
the resulting polynomial by \(B_n\). The parallel orientation on \(T\)
has fixed writhe \(w_\parallel\), so this differs from the ordinary
Jones polynomial by \((-r)^{1-n}(-A^3)^{w_\parallel-w_\infty}\),
a monomial with fixed shift apart from \(t^{-n/2}\).
In the two-strand bracket algebra \(E^2=\delta E\). The projections
\(I-E/\delta,E/\delta\) have closure weights
\(\delta-1/\delta,1/\delta\). On them the normalized vector of \(T\)
acts by \(a,1\), and the positive crossing \(-r(I+rE)\) acts by
\(-r,(-r)(-t)\). Consequently
\[
  B_n=\frac{H(t)a(t)+t(-t)^n}{1+t},\qquad
  P_n=\frac{H(t)+t(-t)^n}{1+t}                              \tag{5}
\]
where \(P_n\) is the corresponding two-braid calculation with \(T=I\).

The special contribution \(S_n\) to \(B_n\) is a signed shift of \(S\)
with bounded support as \(n\) grows. The rational contribution is
\(u_nP_{n-k}\) for a signed monomial \(u_n\), by the graded pairing.
The equality
\[
      H a+t(-t)^n=(1+t)S_n+u_n(H+t(-t)^{n-k})
\]
fixes that monomial without assuming any absolute grading on the
multicurve. For large \(n\) the highest term on the left has degree
\(n+1\) and coefficient \((-1)^n\). On the right it must come from the
highest term of the shifted rational part, since the special term has
bounded degree. Matching the two gives \(u_n=(-t)^k\). Subtracting the
moving term proves the identity
\[
                 S(t)\doteq H(t)\frac{a(t)-(-t)^k}{1+t}.   \tag{6}
\]
All exponents after the normalization are integral up to a common
shift, as seen also from the odd knot fillings. Mirroring the whole
calculation replaces \(t\) by \(t^{-1}\), which preserves the target
condition since \(C_d(t^{-1})\doteq C_d(t)\) for \(d>0\).

## Recovering the shift and proving the criterion

By (3), evaluation of the right side of (6) at \(-1\) gives \(k\).
Hence \(d=|k|\). If \(a=1\), (4) and (6) give the right side of (1)
since passing from \(k\) to \(-k\) changes the target by a signed unit.
If \(k=0\), (6) says exactly that \(S=0\) is equivalent to \(a=1\).

Now let \(k\ne0\) and assume both tests on the right of (1). Cancel
the common factor in (6) over the rational function field. For some
\(u(t)=\pm t^m\) we get
\[
           a-1=(u-1)(1-(-t)^k).
\]
The second factor has a simple zero at \(-1\). Equations (3) and (4)
give a zero of order at least three for \(a-1\), or identical vanishing.
Thus \(u(-1)=1\) and \(u'(-1)=0\), forcing \(m=0,\ u=1\).
This proves (1). For \(d>0\), the numerator of \(C_d\) has span
\(d+2\), giving the asserted span after division.

## What nonzero stable homology would have to do

If \(J\ne U\) passes (1), then it admits no nonzero integral L-space
surgery. Indeed the alternating nonzero coefficients of its Alexander
polynomial in that case would start with \(+1\) at positive top exponent
\(g(J)>0\), by [Krcatovich, Corollary 1.2, Remark 1.3 and (5)](https://arxiv.org/pdf/1408.3886).
Then \(\Delta_J''(1)/2\) is the alternating sum of the squares of the
strictly decreasing positive exponents, starting positively. Pairing
consecutive terms gives a strictly positive result.

For \(n\) large of the sign of \(k\) (either sign for zero), the KWZ
dimension formula after Counterexample 3.8 gives
\[
       \dim\widetilde{\mathrm{Kh}}(\tau(n))=
       \dim\varkappa+|n-k|=\dim\varkappa+|n|-d .
\]
Here the rational torus link has \(|n-k|>0\) generators in homology.
The [Ozsváth–Szabó rank inequality, Corollary 1.2](https://arxiv.org/pdf/math/0309170)
bounds this dimension below by the hat Floer rank of the cover, strictly
larger than \(|n|\) in the absence of an L-space surgery. Thus
\(\dim\varkappa>d\). In particular a candidate cannot have all stable
generators on a single diagonal, or even on diagonals of just one parity,
since the absolute diagonal Euler characteristic is \(d\).

The Euler test is compatible with nonzero **abstract** bigraded spaces.
For example two copies of the four-dimensional block of KWZ Definition
2.4 separated by one homological degree at the same quantum degrees
give \(S=0\) and rank eight. For \(d=4\), one block gives
\(C_4=(1+t^2)(1-t^3)\) up to shift, and one can add a cancelling pair.
The actual trefoil has a single block and \(|k|=4\), but fails the
Alexander test. These examples explain the distinction between an
Euler identity and realization by a nontrivial quotient tangle.

## Concatenation cannot hide a failing factor

Concatenate any finite list of preferred tangles along matching end
pairs, without inserting crossings. The meridional closure is a
connected sum of their meridional unknots. Its writhe is the sum of
the corresponding writhes. Thus the normalized vectors multiply in
the two-strand algebra. The product has cap eigenvalue 1 and through
coefficient \(a=\prod_i a_i\). It again satisfies (3), so by the
zero-closure formula its straight closure has determinant zero. This
is the preferred framing, since among integer fillings of a knot in
\(S^3\) only the zero slope has infinite first homology.

If \(a=1\), every \(a_i\) is a Laurent unit. But (3) for that factor
forces such a unit to be 1. The converse follows by multiplication.
Thus even when the quadratic Alexander tests cancel in a sum, this
construction passes the Jones test exactly when **every** factor
passes. This statement concerns the specified concatenation, without
assuming a classification of involutions on composite knots.

## Finite search and replay

[The checker](verify_strong_inversions.py) retains all the input words
and the 15 relevant grading grids. It uses no network, floating point,
or third-party Python packages. From the repository root run

~~~sh
python3 research/jones-unknot/verify_strong_inversions.py
~~~

**Alexander screen.** We took the 84 prime entries \(3_1\) through
\(9_{49}\) from the [KnotInfo complete workbook](https://knotinfo.org/homelinks/database_download.php),
columns A, AS and BU (name, braid notation and Conway vector).
The unzipped input workbook had SHA-256
`fd0d3a520226a02305bf3a7f077ccfef0c1daff35dbe67033e6f13daf4b93b48`.
The computation uses only the braid words to select the survivors.
For each \(n\)-strand word it checks the one-cycle condition and
recomputes \(a_2\) by [the Burau determinant formula, Kohli, Definitions
1.1–1.2](https://arxiv.org/pdf/1506.05912). Conjugating the unreduced
block by \(D^{-1}(\cdot)D\), \(D_{ii}=t^{(i-1)/2}\), gives
\(\left(\begin{smallmatrix}1-t&t\\1&0\end{smallmatrix}\right)\).
Quotient by the all-ones vector by subtracting the last coordinate.
For reduced matrix \(M\), the determinant \(\det(I-M)\) divided by
\(1+t+\cdots+t^{n-1}\) is the Alexander polynomial up to a unit.
At \(1\) the numerator is \(n\) by the single cycle. With \(x=t-1\)
the ratio is therefore
\[
           1+m x+\left(\binom m2+a_2\right)x^2+O(x^3)
\]
for the residual power \(t^m\) of the symmetric polynomial. This
justifies the truncated integer computation. All 84 results agree
with the supplied Conway coefficients. The controls include both
trefoils, the figure eight, trivial closures and a rejected link.

**Stable screen.** For the nine survivors, we used
[KWZ, Table 1, Theorem 3.2 and §4, pp. 239–243](https://msp.org/obs/2022/5-1/obs-v5-n1-p10-p.pdf).
The published PDF had SHA-256
`d2caeb262f7f6934f4cca484ba6ae374d59d7cd9ed772a7dadec22632245b6cb`.
Every box in these grids represents a shifted copy of their block
with quantum gradings \(-5,-1,1,5\) and fixed diagonal. With the
upper left as origin, a box in column \(i\) and row \(j\) downwards
contributes
\[
      (-1)^i t^{i-j}(1+t^2-t^3-t^5)
\]
times its multiplicity, up to a common signed shift. Indeed KWZ use
\(\delta_{\rm Kh}=q/2-u\), and the block has relative homological
degrees \(0,2,3,5\). The checker sums *before* taking spans. It checks
the box sums and the absolute evaluations at \(-1\) against the two
numerical columns of Table 1. Where there are two inversions, the
spans below are in KWZ order.

| Lift | \(d\) | Required \(S\) or span | Observed spans |
| --- | ---: | --- | --- |
| \(8_2\) | 8 | 9 | 10, 12 |
| \(8_{14}\) | 4 | 5 | 14, 17 |
| \(8_{21}\) | 4 | 5 | 11, 11 |
| \(9_8\) | 4 | 5 | 13, 20 |
| \(9_{25}\) | 4 | 5 | 15 |
| \(9_{26}\) | 4 | 5 | 15, 17 |
| \(9_{27}\) | 0 | zero polynomial | 17, 15 |
| \(9_{41}\) | 0 | zero polynomial | 19 |
| \(9_{44}\) | 0 | zero polynomial | 12 |

Internal replay with Python 3.12.3 gave 84 closures, nine zero
coefficients and 15 excluded grids. Mirror images obey the same tests.
This calculation relies on the table identifications and published
multicurve computations. It does not recompute the tangle complexes.
There has been no independent replay, formal verification or external
review of the new argument.

## Remaining question

For a nontrivial lift, can \(S=0\) actually occur? In the other branch,
can a lift with \(\Delta_J''(1)=0\) and \(d>0\) realize the exact
signed translate \(C_d\) with stable rank greater than \(d\)?
By (1) and the band equivalence, excluding both branches without a
crossing bound would prove Jones detection for unknotting number one.
The finite search and the product obstruction leave that problem open.
