# Sylvester relations and strict factorial inequalities at diffuse contacts

Fix a finite ordinary core \(C\), adjacent orders \(n,N=n+1\) with
\(n\ge2\), and an integer added signed gap \(h\). Consider a positive
physical Gaussian contact \((q_*,v_*)\) of this core at these orders and
gap, as in the [finite exception theorem](MULTIVARIATE_DIFFUSE_PHYSICAL_EXCEPTION_POINTS.md).
The tail may have arbitrary finite multiplicities, heights and nonzero
integer signed gaps. Its shared rows become diffuse when the maximum
relative gap tends to zero.

With the exact rational tail coordinates \(X\) of the
[prime-height theorem](MULTIVARIATE_DIFFUSE_CLOCK_PRIME_HEIGHT.md), form
the maximal minors of the first subresultant map for
\[
 G_n(X,z)=\sum_{k=0}^n b_{n,k}X_{n,k}z^k,\qquad
 G_N(X,\Lambda^h z)=\sum_{k=0}^N b_{N,k}X_{N,k}(\Lambda^h z)^k,
 \qquad \Lambda=N/n.
\]
Here \(b_{j,k}\) are the exact core coefficients, and
\(X_{n,0}=X_{n,1}=X_{N,0}=1\). The map sends \((U,V)\) to
\(G_n U+G_N(\Lambda^h z)V\), with multipliers of degrees at most
\(N-2,n-2\), respectively, and output of degree at most \(n+N-2\).
When the parents have full degrees, the maximal minors vanish exactly
when the gcd has degree at least two. In fact, for \(G_n=HA\) and
\(G_N(\Lambda^h z)=HB\) with \((A,B)=1\), every kernel vector is
\((BT,-AT)\). A nonzero \(T\) obeys the bounds exactly when \(\deg H\ge2\).
Combine like monomials in \(X\) and omit identically zero minors.
Write \(\mathscr P\) for the resulting collection.

## A bounded radical criterion and a factorial character test

Suppose an ordinary collision sequence approaches this contact with
diffuseness tending to zero. Assume that the exact \(X\) lie in the units
of a fixed finite prime set \(\mathcal S\). The same conclusions hold if,
for a fixed \(\mathcal S\) and \(B\), every ratio of two monomials from
the same support in \(\mathscr P\) satisfies condition (5) of the
[prime-height theorem](MULTIVARIATE_DIFFUSE_CLOCK_PRIME_HEIGHT.md#a-height-version-allowing-arbitrarily-many-outside-primes),
using the maximum support size of these minors, or three if smaller.

Put
\[
 a=N\lfloor n^2/4\rfloor,\quad b=n\lfloor N^2/4\rfloor,\qquad
 E=(N-1)a+(n-1)b,\qquad V=(n-1)N.
\]
There is an integer \(1\le d\le EV\) such that
\[
              (q_*^2)^d,\ (q_*v_*)^d\in\mathbb Q_{>0}.
\]
In the fixed-unit case both powers are \(\mathcal S\)-units. In
particular, \([\mathbb Q(q_*,v_*):\mathbb Q]\le 2EV\).
At terminal \(15\) these two bounds are \(3{,}993{,}990\) and
\(7{,}987{,}980\), respectively. A positive conjugate of either \(q_*\)
or \(v_*\) different from the clock itself rules out the sequence.

There is a further finite test at the given algebraic contact. For
each polynomial \(P=\sum_a c_aX^a\) in \(\mathscr P\), enumerate the
partitions of its term list into minimal zero-sum blocks, using the
exact algebraic term values at
\[
 X_*=\Psi(q_*,v_*),\qquad
 \Psi_{n,k}=q_*^{Nk(1-k)},\qquad
 \Psi_{N,k}=q_*^{k(N-nk)}v_*^k .
\]
In each combination of partitions, require that all ratios
\(X_*^{a-a_0}\) from a block be rational, with \(a_0\) a chosen anchor
in the block. In the fixed-unit case require that they be
\(\mathcal S\)-units. Let \(L\) be the rational span of all their
exponent differences \(a-a_0\) across the minors. Reject the
combination if \(L\) meets the convex hull of the strict factorial
characters below, where the characters are viewed as vectors in the
exponent space of the free coordinates of \(X\).

If every combination is rejected, there is a uniform ordinary
exclusion neighborhood of this contact in the stated prime or height
class, for this fixed core, pair of orders and signed gap. The tests
are finite exact arithmetic at the algebraic reference. The
diffuseness tolerance obtained by the subspace theorem is
existential. The character test can reject a partition even when its
clock powers satisfy the rationality tests.

## Fixing the monomial ratios by the subspace theorem

The common argument normalization in the definition of \(X\) takes
the ordinary pair to the displayed \(G_n,G_N\) up to nonzero scalar
multipliers. The even moment is strictly positive on the real axis,
so an ordinary collision has at least two common roots counted with
multiplicity. Thus all minors in \(\mathscr P\) vanish.

At each member of the sequence, partition the evaluated terms of
each minor into minimal nonempty zero subsums. Pass to a subsequence
with the same partitions. For each block, divide by the negative of
its anchor term. The remaining monomial ratios solve a fixed
nondegenerate unit equation, so all of them are constant after
another subsequence, by [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604).
In the height version the proof under (5) in the prime-height
theorem applies to any fixed polynomial support. It uses
Theorem 2.1 of the same source, grouping constant-ratio classes in
a minimal block and inducting on the support size. There are finitely
many minors and blocks, so a single subsequence works. The constants
are the limiting ratios on \(X_*\) since all coordinates stay
nonzero. A proper subsum in a block remains nonzero in the limit
because its ratio to the anchor term is constant. These are therefore
among the exact minimal partitions used by the test.

For context, [Rocks, Corollary 2.6 and Section 3](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf)
use slope separation for coprimality and apply resultant and Newton
polygon arguments to ordinary factorial families. The present
comparison instead freezes character values on the entire
rank-deficiency locus. [Corvaja and Zannier, Theorem 3](https://numdam.org/item/10.1016/j.ansens.2004.09.003.pdf)
handle analytic values at unit points under a fixed finite set of
places and a height bound in terms of local size. That theorem does
not supply such control for the unrestricted factorial tails here.

## Clock weights of the minors

The pullback of the common zero set of \(\mathscr P\) by \(\Psi\)
to the complex clock torus is finite. At every such point the two
reference polynomials have a common factor of degree at least two,
because their degrees and leading coefficients are preserved.
Two distinct common roots give a common off-diagonal root quotient.
A repeated common root gives a common quotient \(1\) from two
distinct root indices, using multiplicity. Therefore the
[one-variable angular eliminant](MULTIVARIATE_DIFFUSE_CLOCK_PRIME_HEIGHT.md#the-two-eliminants-in-rational-coordinates)
vanishes at \(q\). It is nonzero by specialization to the endpoint
binomials at \(q=0\). For each nonzero \(q\), the physical resultant
as a polynomial in \(v\) has nonzero constant term, by its root
product, and gives only finitely many \(v\).

For each exponent vector \(e\) define the weight
\(\omega(e)=(Q(e),V(e))\) by \(\Psi(q,v)^e=q^{Q(e)}v^{V(e)}\).
The within-block differences have weights of rank two. Otherwise
there is an integer vector \((i,j)\ne(0,0)\) perpendicular to
all these weights. The whole curve \((q_*s^i,v_*s^j)\) for
\(s\in\mathbb C^\times\) would preserve every within-block ratio,
so every minor would still vanish there. This contradicts
finiteness on the clock torus.

For the support bounds, take the transpose of the matrix
of the first subresultant map, so its rows are polynomial shifts.
In a maximal minor, every nonzero determinant term satisfies
\(\sum k=\sum \text{column indices}-\sum\text{row shifts}\).
This is constant within a minor. The clock exponent \(V(e)\) equals
the sum of the upper indices, hence \(|\Delta V|\le V=(n-1)N\). The raw Gaussian
clock exponent is
\[
     \sum_{\rm lower} Nk(n-k)+\sum_{\rm upper} nk(N-k),
\]
where the factor \(n\) in the upper summand is the lower order.
This nonnegative exponent is at most \(E\), by the row counts. It differs from \(Q\) by the fixed
\(N(n-1)\sum k\), so \(|\Delta Q|\le E\). The lower weights \(Nk(1-k)\) are even, and the upper
weights satisfy \(k(N-nk)\equiv k\bmod 2\) by \(N-n=1\).
Thus \(\Delta Q\equiv\Delta V\bmod 2\). These bounds apply after monomial
combination because each combined term comes from an original
determinant term and its weight is unchanged by combination.

Use \(t=q^2,u=qv\), so the within-block weights in these
coordinates are \(((\Delta Q-\Delta V)/2,\Delta V)\).
For two independent weights their determinant has nonzero
absolute value \(d\le EV\). The two fixed rational monomial
values give \(t_*^d,u_*^d\) rational by integer elimination, and
preserve \(\mathcal S\)-units in the unit case. The two equations
in \(t,u\) have exactly \(d\) complex solutions on the torus by
integer Smith normal form. Each has two preimages in \(q,v\).
The field-degree bound follows by counting the joint conjugates.
Also \(q_*^{2d},v_*^{2d}\) are rational, so each clock has exactly
one positive root of its resulting power equation.

## Strict factorial characters

Put \(f_{j,k}=\log X_{j,k}\), including the entries fixed to one,
and \(D_{j,k}=f_{j,k+1}-2f_{j,k}+f_{j,k-1}\). The following
integer characters, evaluated linearly on \(f\), are strictly
positive for every nonempty unequal shared tail and vanish at
\(\log\Psi(q,v)\) for positive \(q,v\).

- Every forward even difference \(\Delta^{2r}f_{j,k}\) with
  \(2r\ge4\) and \(0\le k\le j-2r\).
- Every \(D_{j,k}+D_{j,j-k}-D_{j,l}-D_{j,j-l}\) for
  \(1\le k,l<j\) and \(|k-j/2|>|l-j/2|\).
- For \(n\ge4\) and \(1\le k<n\), every cross-order difference
  \(N(D_{N,1}+D_{N,N-1})-n(D_{n,k}+D_{n,n-k})\).

For the first assertion the changes from constant and common
argument normalizations are affine in \(k\). An individual row
with signed gap \(d_i\ne0\) contributes the forward difference
of \(\log\Gamma(ja_i+kd_i+1)\). Iterating the integral formula for
a forward difference expresses this contribution as an integral
of its positive derivative of order \(2r\) on the grid interval.
Indeed the even derivative in the Gamma argument \(x=ja_i+kd_i\)
is \((2r-1)!\sum_{\ell\ge1}(x+\ell)^{-2r}\) and the chain factor
\(d_i^{2r}\) is positive.

For the symmetric second differences, work rowwise with midpoint
\(m_i=(a_i+b_i)/2\). If \(T\) has triangular density \(1-|t|\)
on \([-1,1]\), the centered second difference integrates the
second derivative at \(k+T\). The trigamma integral followed
by rescaling its integration variable gives
\[
 jD_{j,k}^{(i)}
   =d_i^2\int_0^\infty e^{-m_i u}\frac{u/j}{e^{u/j}-1}
              \mathbb E\exp[-d_i u((k+T)/j-1/2)]\,du .
\]
The representation follows by integrating the geometric series
for \(1/(e^{u/j}-1)\) termwise. In a symmetric pair of indices the
average of the two exponential expectations is
\(\cosh(d_i u(k/j-1/2))\,\mathbb E\cosh(d_i u T/j)\).
It strictly increases with \(|k-j/2|\) for \(u>0\). This proves the
within-order assertion and bounds the lower-order symmetric pair
by its edge pair \(k=1\). Compare the two edge pairs with the same
\(T\): for \(j\ge4\), \(1/2-(1+T)/j\) is nonnegative and increases
with \(j\). The cosh factor therefore increases from the lower
to the upper order. The factor \(x/(e^x-1)\) strictly decreases
for \(x>0\), making the upper integral strictly larger. Summing
over the rows proves the cross-order inequality.

At the Gaussian clock, \(f_{j,k}\) is quadratic in \(k\) and
\(jD_{j,k}=2nN(-\log q)\) for both orders. Each displayed
character therefore vanishes there. An exponent vector in \(L\)
annihilates \(f-\log X_*\) exactly along the fixed-ratio subsequence.
If one such vector is also a convex combination of the displayed
characters, it is zero at \(\log X_*\) and strictly positive
on \(f\), a contradiction. Span and convex hull intersection
can be tested with rational linear constraints on the combination
weights. If all exact partitions are ruled out, failure of
uniform exclusion would give a sequence of the kind just
excluded, by taking shrinking neighborhoods and diffuseness
bounds tending to zero.

## One minor excludes generic wide cores in the stated height class

For \(n\ge4\), use the particular first subresultant minor \(P\)
that deletes output coefficient \(n\). There is a dense rational
Zariski open of the common-quadratic coefficient locus on which
the whole support of \(P\) is one minimal zero-sum block. On this
open the factorial character test always rejects the partition.

Here is the consequence for ordinary cores. Fix \(n\ge4\), \(h\),
any initial fixed core and \(r\ge n+N+3\) appended core groups
with fixed positive multiplicities and fixed nonzero integer signed
gaps. Vary their smaller exponents independently.
Off a proper rational algebraic subset of these base vectors,
every positive physical Gaussian contact for the resulting ordinary
core at \(n,N,h\) is excluded for sufficiently diffuse tails in
the prime or height class above. In the height version it suffices
to impose condition (5) on the support of \(P\) alone. For any one
such core and fixed height parameters, the positive contacts at
this pair and twist form a finite list, so the exclusions apply
simultaneously in neighborhoods of the whole list.

To prove this, use indeterminate coefficients \(F_k,G_k\) of
binary forms of degrees \(n,N\). The truncated Sylvester map is
homogeneous in the two form variables. Its noninjectivity locus
is the common-quadratic locus, by the same kernel calculation in
the homogeneous polynomial ring. It includes pairs with a zero
parent, since every nonzero form in this range has a quadratic
divisor over an algebraically closed field. The locus is irreducible
of codimension two: it is parametrized by \((H,A,B)\mapsto(HA,HB)\)
with \(\deg H=2,\deg A=n-2,\deg B=N-2\), and at gcd exactly two the
only redundancy is one common scaling. The maximal-minor ideal
has height two in the regular coefficient ring, so the
[Hilbert–Burch theorem](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1974.1/ICM1974.1.ocr.pdf#page=361)
gives a length-two free resolution of the quotient. The quotient
is Cohen–Macaulay and has no embedded primes. At a gcd of degree
two with no root at infinity, the map has one-dimensional
kernel generated by \((B,-A)\) and cokernel identified with
remainders modulo \(H\). Eliminating an invertible block, the two
remaining entries have linear part \((B\,\delta F-A\,\delta G)
\bmod H\). This ranges over the full cokernel because \((A,B)=1\)
and variations of both parents realize arbitrary residues.
The maximal-minor ideal is therefore generically reduced.
Together with irreducibility and unmixedness this proves that it
is prime.

All the minors have bidegree \((N-1,n-1)\) in the two parents.
They have distinct weighted degrees for the weights \(k\) on
\(F_k,G_k\), since each deleted output column gives a different
sum of the retained column indices. Consequently the component
of the ideal at the bidegree and weighted degree of \(P\) is
spanned by \(P\) itself. No nonempty proper sub-sum of \(P\) of
that degree can vanish identically on the common-quadratic locus.
Deleting the finitely many proper zero-subsums leaves the stated
open. Specializing the normalizing coordinates \(X_{n,0},X_{n,1},
X_{N,0}\) to one does not merge monomials. The free exponents
and weighted degree determine the exponent at index \((n,1)\),
and the bidegree determines those at \((n,0),(N,0)\).

The support of \(P\) contains differences realizing
\(D_{n,s}\) for \(1\le s<n\). For \(1\le s\le n-2\), consider
the upper monomial \(G_0^sG_N^{n-1-s}\). Let \(S\) be the
upper shifts using \(G_0\). If \(S\ne\{0,\ldots,s-1\}\), then
some \(r\ge s\) in \(S\) leaves output \(r+N\) to a lower
shift, forcing a lower index of at least \(s+2\). For the
monomials with indices at most \(s+1\) used next, \(S\) is
therefore fixed. The remaining columns for the lower block
are \(s,\ldots,n-1,N,\ldots,N+s-1\). Matching them in
increasing order to the lower shifts gives
\(F_s^{n-s}F_{s+1}^s\). Swapping two adjacent columns in the
first block replaces \(F_s^2\) by \(F_{s-1}F_{s+1}\).
The resulting monomial has nonzero coefficient. The sorted
assignment uniquely minimizes the sum of squared lower
indices. Each swap removing an inversion in adjacent rows
decreases that sum by at least two, as the columns differ
by at least one. The swapped monomial increases the sum by
exactly two, so all assignments producing it are single swaps
with the same sign.

For \(s'=n-1\), take \(s=n-2\) in the same upper monomial
and swap in the second block, which has length \(s\ge2\).
This replaces \(F_{s+1}^2\) by \(F_s F_{s+2}\). All lower
indices in the two target monomials are at least \(s\).
If \(S\ne\{0,\ldots,s-1\}\), a missing \(G_0\) shift \(r<s\)
would leave output \(r\) to a lower shift, giving an index
less than \(s\). The sign argument applies again. Thus the
one block of \(P\) alone forces the three differences at
centers \(1,2,3\) to be fixed, hence also the strict
character \(\Delta^4 f_{n,0}=D_{n,1}-2D_{n,2}+D_{n,3}\).
This uses only the height condition for \(P\).

Finally the [wide-core coefficient rank argument](MULTIVARIATE_GENERIC_TRANSVERSE_QUADRATIC_DIFFUSE_CONTACTS.md#rank-charts-with-two-free-gaussian-parameters)
applies on the open of bases where the sampled rising factors
are nonzero. In the full-rank chart the normalized two-parent
coefficient map is a submersion in the bases. At fixed \(q,v\)
in the complex torus, the Gaussian and physical scalings are
coordinatewise units and preserve this property. In the
dominant unit-gap chart, fix the at most two nondominant
bases. After reversing both parents if needed, the image of
the remaining bases is locally the hypersurface on which
the ratio of the two top successive coefficient ratios is
fixed. Varying the relative physical argument scale \(v\)
multiplies this ratio by \(v\), or by \(v^{-1}\) in reversed
coordinates, and supplies the transverse derivative. Thus
the map from bases and clocks is submersive in this chart
too. The excluded rank-defect bases have codimension at
least three in both cases.

The bad subset of the common-quadratic locus has codimension
at least three, also after normalizing the constant coefficients
to one by the two scalar actions. Its inverse image off rank
defect has dimension at most \(r+2-3=r-1\). The closure of its
projection to the bases is a proper rational algebraic subset.
This proves the claimed generic exclusion. The statement
allows the possibility that a core has no positive physical
contact.

## Unrestricted positive-contact boundary

The unrestricted positive-contact problem still allows the prime
height on these monomial ratios to escape every fixed prime set.
The [interior persistence theorem](MULTIVARIATE_DIFFUSE_INTERIOR_CONTACT_PERSISTENCE.md)
also permits arbitrarily small ordinary residuals and arbitrary
finite-precision local data at a sign-changing interior contact.
The test here uses exact relations and an explicit height
hypothesis. It leaves unrestricted nonlifting and the global
finite reduction open.
