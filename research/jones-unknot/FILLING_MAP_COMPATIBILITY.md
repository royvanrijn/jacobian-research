# Can one set of maps carry a nonzero Floer slope?

Use the [preferred framing and absolute gradings](RATIONAL_HOPF_MAPS.md).
Write \(k,\lambda\) for the rational slopes in reduced Khovanov
and tangle Floer homology respectively, \(S\) for the integer Watson
Euler polynomial, and \(v=\Upsilon(1)\). Work over \(\mathbb F_2\)
for homology. We distinguish two realizations.

* **Geometric.** Every nonzero \(\lambda\in4\mathbb Z\) occurs with
  \(k=0\), zero straight linking number, \(\Delta_J''(1)=0\) for the
  lift, the entire rational rank and absolute concordance laws, and
  the actual Hopf and equivariant systems. Even the Jones Taylor
  coefficients at 1 through any prescribed finite order can agree
  simultaneously with the straight tangle in every rational filling.
  These examples have \(S\ne0\).
* **Algebraic.** With those very same Floer targets one can impose
  \(S=0\) exactly on a single formal Bar–Natan complex. All its
  extra generators disappear under a test-independent filtered
  differential. This works with the precise reduced Nahm page degrees,
  with all of Huang's coefficient truncations, and separately with
  the reverse-saddle curvature and split limit. The construction
  below specifies the maps and the compatibility it establishes.

Thus these constraints admit nonzero slope at arbitrarily large
ranks. Realization by **one genuine diagram** with \(S=0\) remains
open. In particular we do not identify a branch knot's Floer group
with an equivariant group of its cover.

## One actual exterior

For an oriented knot \(C\), cut it open and take two parallel copies
with zero framing. Denote the resulting double tangle by \(T_C\).
The meridional caps close a strip to an unknot. The straight link
bounds an annulus with Seifert matrix \([0]\) and has determinant
zero, giving the preferred framing. Its linking number is zero.
By [Zibrowius, Theorem 1.7, Proposition 1.14, Theorem 6.1 and Remark 6.2](https://arxiv.org/pdf/2212.08501#page=27)
the lift is \(J=C\#r(C)\), with \(r\) denoting orientation reversal,
and
\[
             \lambda=4\tau(C),\qquad k=2\vartheta_2(C).
\]
The term \(|2t+1-4\tau(C)|\) in the positive cable convention of
Proposition 1.14 fixes the Floer sign. Only the vanishing of \(k\)
will matter. The special contribution \(B\) at denominator one is
four times the sum of the torsion lengths of \(HFK^-(C)\).

A convenient companion is
\[
       C_0=T_{3,4}\ \#\ (-T_{2,3})^{\#2}\ \#\ (4_1)^{\#7},
\]
with minus denoting the concordance inverse. Its data are
\[
\begin{array}{c|rrr}
 &\tau&\vartheta_2&a_2\\ \hline
 T_{3,4}&3&8&5\\
 -T_{2,3}&-1&-4&1\\
 4_1&0&0&-1\\ \hline
 C_0&1&0&0
\end{array}
\]
Use [Lewark–Zibrowius, Theorem 1.2 and Table 1](https://arxiv.org/pdf/2208.13612#page=2)
for the second column of invariants. For the first use
[Ozsváth–Stipsicz–Szabó, Propositions 1.6, 1.8–1.9, Corollary 1.12 and Theorem 1.15](https://arxiv.org/pdf/1407.1795v3#page=4).
The initial torus slopes are minus the top Alexander exponents.
The figure-eight is amphicheiral, as is also seen by swapping the
two braid generators and cycling the word \((ab^{-1})^2\).
The quadratic coefficients add by multiplication of normalized
Alexander polynomials and are unchanged by mirror. The polynomials
are \((t^4+1+t^{-4})/(t+1+t^{-1})\), \(t+ t^{-1}-1\), and
\(3-t-t^{-1}\), respectively, by the
[braid determinant calculation](Y2_TANGLES.md#a-braid-index-restriction)
on \((ab)^4,a^3 b,(ab^{-1})^2\).

Take \(|m|\) copies of \(C_0\), mirror for \(m<0\), and allow an
additional ribbon summand of quadratic coefficient zero. For
\(m\ne0\) this gives \(\lambda=4m,\ k=0,\ a_2(J)=2a_2(C)=0\).
In particular the [absolute laws (2)–(4)](RATIONAL_HOPF_MAPS.md#absolute-diagonals-throughout-the-rational-family)
apply with their actual gradings. For example, when \(m>0\),
every \(K(1/(2j))\), \(j>0\), has \(\tau=1,v=-1\), and every
\(K(-1/(2j))\) has \(\tau=v=0\). The mod-two Rasmussen invariant
of **both** families is zero. Indeed these satellites are the
twisted band patterns with winding zero,
wrapping at most two and unknotted value on the unknot. Apply
[Lewark–Zibrowius, Theorem 1.1](https://arxiv.org/pdf/2208.13612#page=1)
at \(\vartheta_2=0\) when the wrapping is two. Wrapping zero
already gives the value on the unknot.

The [reconstruction theorem](https://arxiv.org/pdf/2612.18303#page=3)
now uses one exterior with the six reference groups at
\(0,\infty,\pm1/2,\pm2\) and sixteen Hopf maps on the four arrows
\[
              -1/2\longrightarrow\infty\longrightarrow1/2,
       \qquad 2\longrightarrow0\longrightarrow-2 .
\]
They give relative \(\delta\) for all tests. They also give the relative Maslov and total Alexander gradings
when \(p+q\) is odd in the normalized chart. The parallel orientation can be treated by
renormalizing the chart on the same exterior. The cone formula
does not determine an Alexander-filtered complex, as noted in
§5.4. The actual knots here supply the absolute information, without
a choice of translation at each filling to manufacture (2).

The Watson Euler condition fails for a specific reason. Doubling a
connected sum concatenates the double tangles. By the
[through coefficient product](STRONG_INVERSION_JONES.md#concatenation-cannot-hide-a-failing-factor)
a unit through coefficient forces that of every factor to be 1.
Already a trefoil factor has lift with \(a_2=2\), contradicting
[the Casson test (4)](STRONG_INVERSION_JONES.md#casson-information-at-the-neighboring-knot).
Since \(k=0\), it follows that \(S\ne0\). In fact
\[
 S(t)\doteq V_{K(1)}(t)-1
       = (1+t+t^2)\frac{a(t)-1}{1+t} ,                            \tag{5}
\]
where \(a\) is the through coefficient and \(\doteq\) permits a
signed monomial. Use equations (5)–(6) of the
[stable calculation](STRONG_INVERSION_JONES.md#extracting-the-relative-euler-polynomial).
The two writhe normalizations agree since the linking number is zero.

## Arbitrary finite Taylor order

Fix \(d\ge2\). We can choose the ribbon summand so that
\[
                a(e^h)=1+O(h^{d+1}).
\]
Here is the finite type argument, including why it applies to the
framing. On companions take the coefficients through degree \(d\)
of \(\log a_{T_C}(e^h)\) over \(\mathbb Q\). The constant term of
\(a\) in \(h\) is 1 by (5), and the coefficients of the logarithm
are additive by concatenation. The coefficient of degree \(i\) is
a Vassiliev invariant of order at most \(i\).

Indeed the Jones skein rule at \(t=e^h\) makes a local crossing
difference divisible by \(h\) as a linear combination of local
tangles. At each independent companion crossing take a ball
containing its two parallel bundles and reserve a short interval
on one bundle for a framing correction. In a blackboard double
changing the companion crossing changes writhe by two. Compensate
by the opposite change of two full twists in this interval, using a
fixed correction for the initial writhe elsewhere. The two local
pictures have the same endpoints and differ by crossing changes
and isotopy, since the four bundle crossings can be switched and
each full twist removed by one switch. Thus each independent
difference still contributes a factor \(h\) in a disjoint region.
This proves the order bound for \(V_{K(1)}\), hence for \(a\) by
(5), since \(1+t+t^2\) is nonzero at 1. Products have order at
most the sum of the orders by expanding iterated differences,
giving the bound for the logarithm.

Use [Ng, Theorem 3.2](https://arxiv.org/pdf/q-alg/9502017#page=12)
with the [addendum, Lemmas A–C](https://arxiv.org/pdf/math/0310074).
For clarity the starting sum already has all additive invariants
through order two zero. The only possible symbol at order two
is on the interleaving two-chord diagram, since an isolated chord
vanishes by a kink. The Conway \(a_2\) takes value one on this
diagram by two skein smoothings, which leave one component.
Order one vanishes in the same way, and additive constants are
zero. At each next order Ng's Lemma B expresses the remaining
values simultaneously by an integral combination of chord diagrams.
Split diagrams vanish for additive symbols. Lemma A supplies a
ribbon knot with the opposite values and all lower additive
values zero. Sum these ribbon knots through order \(d\). They
preserve \(a_2=0\) and both concordance homomorphisms. This proves
the Taylor claim.

The cap coefficient \((1-a)/(-e^{h/2}-e^{-h/2})\) has the same
vanishing order as \(a-1\). Hence the complete normalized bracket
agrees through degree \(d\) with that of two straight strands.
In every closure the contribution of the tangle to the writhe is
unchanged upon reversing a strand since mixed signs sum to zero.
Thus the Jones expansions agree simultaneously for all rational
fillings, including links. The order can be chosen arbitrarily high
before constructing the companion. Equation (5) still gives a
nonzero polynomial.

In particular both knots at tests \(\pm1\) have \(a_2=0\),
determinant one and a band to the unknot. They are nontrivial
since their ranks are \(N\pm1\), \(N=B+|\lambda|\ge4\).
The [band bound](BAND_FLOER.md) gives \(8\mid N\) and \(N\ge16\).
Since \(k=0\), comparison with reduced Khovanov rank \(R+1\)
gives \(N\le R\) as there. Arbitrarily large ranks at each fixed
\(m,d\) are possible. Before applying Ng's construction,
add any number of copies of the slice knot of quadratic coefficient zero
\((4_1\# T_{2,3})\#-(4_1\# T_{2,3})\).
The companion determinant grows at least by a factor \(15^2\)
per copy, since all other factors have positive integral determinant.
This bounds the companion hat rank below, and hence forces \(B\)
to grow by [Zibrowius, Corollary 1.13](https://arxiv.org/pdf/2212.08501#page=7).

## A single algebraic correction for all tests

Start from one of the preceding exteriors with \(d\ge3\).
Use \(u,j\) for homological degree and half the quantum degree.
The [ordinary quiver](GEOMETRIC_SPLITTING.md#from-an-actual-diagram-to-a-curved-differential)
has vertices \(\bullet,\circ\), saddle \(s\), loop \(D\),
\(sD=Ds=0\), and \(G=D+s^2\). Write \(Y\) for the actual
Bar–Natan complex and \(K(Y)\) for its reduced cone of \(G\).
Its rational summand is the slope-zero rational object up to
translation. Fix the stable Euler representative by pairing its
special summand with the straight vertex, using one common
translation to make \(u,j\) integral.

The polynomial
\[
             P(t)=(1-t^3)(1+t^2)(1-t)(1-t^2)^2                     \tag{6}
\]
divides \(S\) in the integral Laurent ring. The first factor follows
from the [two-generator factor](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths).
At 1 we have order at least four by (5). At \(-1\) we have order
at least two since \(a(-1)=1\), \(a'(-1)=a''(-1)=0\) by the
[meridional and Casson identities (3)–(4)](STRONG_INVERSION_JONES.md#casson-information-at-the-neighboring-knot)
and \(a_2(J)=0\). Division in (5) costs one order. Finally \(V_{K(1)}(i)=\pm1\) by [Murakami's evaluation,
Lickorish–Millett, Theorem 1](https://web.math.ucsb.edu/~millett/Papers/1986Millett6LickorishCommMathHelv.pdf#page=2).
The negative sign would make \((i-1)^3\) divide 2 in the Gaussian
integers, impossible by norms. Thus \(S\) also vanishes at \(i,-i\).
These root multiplicities give (6) by monic division.

Let \(F\) be the [two-row length-four special](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths)
called \(F_2\) there. Use it now as an **ordinary** complex. Each
row has arrows \(s,D,s^2,D,s\) from a straight end through four
cap positions to a straight end. The two vertical arrows are \(D\)
at the ends. Take the block
\[
                 W=\bigoplus_{a,b\in\{0,1\}} F[3a+3b,2a+2b]
\]
where the shift is in \((u,j)\). Keep the two middle copies
separate. Three different operations on
this same block are important.

1. For the ordinary differential, the meridian pairing is
   contractible. The cone of \(G\) on \(F\) splits as two copies
   separated by \((1,1)\), by the [explicit homotopies](ZERO_WATSON_EULER.md#formal-cancellation-before-geometric-realization).
   Thus \(K(W)\) consists of eight length-four specials, contributing
   stable Euler polynomial \(P\) up to a signed monomial, and stable
   rank 32. Each independent copy direction gives a factor \(1-t^2\).
2. In the reverse-saddle deformation, reverse each horizontal \(D\)
   by an identity of order one. Its anticommutator with the ordinary
   differential gives \(D\) on the four cap positions, with no cross
   terms since the other horizontal arrows run from targets of
   \(D\) to sources of \(D\) or to the ends, or from the left end.
   Then add the backward identities from \(a=1\) to \(a=0\) at
   each fixed \(b\) in order two.
   Their bidegree \((-3,-2)\) is precisely the required shift. Their sum
   commutes with the internal operators, so in characteristic two
   the square remains \(D_\circ\). The forward identity in \(a\) contracts
   the whole deformed block in grading \(u-2j\). This preserves the
   split limit even before setting \(G=0\). In the ordinary straight
   specialization \(s=0,D=1\), the two vertical maps pair the ends.
3. For the spectral sequences below use the **forward** identity
   from \(b=0\) to \(b=1\) at each fixed \(a\). Its filtration jump
   is three. It commutes with the reverse-saddle deformation,
   including the backwards arrows, because it acts in a separate
   direction. This is the reason for using both factors \(1-t^2\).

Expand \(-S/P\) in signed monomials with repetitions. For each
term append a translate of \(W\) to \(Y\), shifting \(j\) for the
power and \(u\) for the sign, compensating for the common monomial
in item 1. Call the result \(Y'\). The vertex quantum parities
can be aligned by choosing the common origin of each \(F\) on
a straight end. Its reduced specials then pair with the straight
vertex in the same quantum coset as those of \(Y\). The remaining
shifts of \(j\) are integral. The new rank is positive and the
integer stable Euler polynomial is exactly zero. Adding two more
blocks separated by \((1,0)\) increases rank by 64 without changing
this conclusion.

In fact the special contribution now has zero Euler polynomial
against **every bounded finite test**. For the special summand of
\(K(Y')\), take the column of signed generator polynomials at the
two vertices. Pairing from the two vertex tests multiplies this
column by the path matrix
\[
  \frac1{1-t^{-1}}
  \begin{pmatrix}
  1+t^{-1}& t^{-1/2}\\
  t^{-1/2}&1+t^{-1}
  \end{pmatrix}.
\]
Indeed at equal vertices the paths are the identity and positive
powers of \(D,s^2\) separately, at distinct ones the odd powers
of \(s\). Series are bounded above in quantum degree, finite in
each degree. The two output Euler sums vanish by the construction
and meridional acyclicity. The matrix is invertible over
\(\mathbb Q(t^{1/2})\), so the column is zero. Any test gives a
linear combination of its two outputs, with dualized test shifts.
The homology is finite by the [cone argument](ZERO_WATSON_EULER.md#formal-cancellation-before-geometric-realization).
This leaves just the straight rational object with one common shift.
It can be normalized once using the meridional unknot because the
specials vanish in that pairing.

## Compatibility with the two spectral sequences

Here is the precise algebraic assertion. Retain the genuine pointed
Floer groups, their gradings, all sixteen reconstruction maps and
the actual filtered knot complexes supplying the absolute invariants.
Retain also the equivariant complexes of the double covers and their
skein triangles. Change the reduced Khovanov input to the one from
\(Y'\), using mirrored tests and the dual block when the convention
requires the mirror. Both spectral sequences admit this added
summand with unchanged abutment. We assert compatibility of the
extra summand with maps of the test complexes and changes of
coefficient truncation. No comparison map between the two Floer
theories is assumed.

For a bounded test \(X\) the extra pairing for one block is
\(C_X\oplus C_X[3,2]\), where \(C_X\) contains both \(a\)-copies at \(b=0\).
One can use a finite complex for \(C_X\). Indeed the reduced cone
computes the quotient of the ordinary morphism complex by \(G\)
up to a fixed shift, since multiplication is termwise injective
over \(\mathbb F_2[G]\). Projection to this quotient is natural
under precomposition. On the two copies with internal differential
\(d_1\) put
\[
        \partial=\begin{pmatrix}d_1&0\\1&d_1\end{pmatrix}.
\]
Filter by increasing homological degree of the arrows, that is,
use the decreasing filtration by \(u\ge a\). The diagonal terms
increase \(u\) by one, the other entry by three. Thus the added
\(E^2\) term is the required pair of homologies, \(d_2=0\), and
\(d_3\) is the identity onto the translated copy. This follows
also by lifting a cycle of \(d_1\) in the first copy. The pair is
zero on \(E^4\). The contraction lowers filtration index by three,
so the added term is visible on the earlier pages. Every test
chain map acts identically on the two copies and commutes with
this added arrow. This works also for maps in cones on the test
side. Dualizing simply exchanges the order of the copies up to
a common translation.

* [Nahm, v1, Corollary 11.17 and Remark 11.18](https://arxiv.org/pdf/2505.01914v1#page=52)
  starts with reduced Khovanov homology of the mirror and converges
  for knots to the branch knot's hat knot Floer group. The required
  \((u,2j)\) degree on page \(k\) is \((k,2k-2)\), with even
  differentials zero. The added arrow has exactly \((3,4)\),
  decreases \(j-u\) by one and preserves \(j\bmod2\). Direct sum
  with the genuine spectral sequence therefore keeps its relative
  diagonal and Alexander parity and its actual absolute target.
* [Huang, v1, Theorems 1.2–1.4 and §5](https://arxiv.org/pdf/2609.38117#page=2)
  uses a marked point away from the crossing ball. The equivariant
  cone is on hat complexes of the **double branched covers**.
  Dualization and the Borel construction give the exact sequence
  over \(\mathbb F_2[[q]]\). At every truncation \(q^l=0\) the
  \(E^2\) term is reduced Khovanov homology tensored with the
  coefficient ring. Take the extra complex above as a cochain
  summand, equivalently take its dual before Huang's dualization,
  with trivial involution. Since \(1+\iota=0\), the Borel
  differential adds no \(q\) term. Extend by scalars and include
  the \(q\)-power filtration from [the proof of Theorem 1.4](https://arxiv.org/pdf/2609.38117#page=24).
  On the abstract added term take index \(u\) plus the exponent of
  \(q\). Each coefficient copy has the same cancellation. The unfiltered
  contraction is equivariant and commutes with every truncation.
  Projection back to the genuine complex is an equivariant
  quasi-isomorphism. The cover targets and their exact sequences
  can thus be kept unchanged.

This is a construction of compatible algebraic data at the indicated
levels. It supplies neither a geometric cube for the enlarged input
nor a proof that a diagram could give its specific deck action.
In particular the argument does not assert naturality of the
original spectral sequences for arbitrary cobordisms. A geometric
argument forcing \(\lambda=0\) must use more than the displayed
ranks, graded reconstruction, absolute filling laws, and availability
of the stated spectral sequences. The outstanding test is to
force [rank two in (1)](RATIONAL_HOPF_MAPS.md#one-row-of-the-reconstruction)
from exact Watson cancellation for an actual tangle.

## Finite algebra check

Run the [checker](verify_filling_maps.py) from the repository root.

~~~sh
python3 research/jones-unknot/verify_filling_maps.py
~~~

Internal replay with Python 3.12.3 checked the 48 ordinary generators
over the two-vertex path algebra in characteristic two. The degrees,
homotopy for \(G\), curvature, commutation and contractions agreed.
Reusing the spectral direction for the backwards arrows instead
would give an extra identity in the square. The 32 stable degrees
gave (6) over the integers. This finite check concerns the added
block only. There has been no independent replay, formal verification
or external review.
