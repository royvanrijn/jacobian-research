# The exact linear 16-Selmer threshold at 431

There is a rounding effect in the [largest surviving subspace](HECKE_OVERLAPPING_CUBES.md#the-arithmetic-law).
Write \(n\) for the dimension after the first pairing. The transition
occurs at
\[
             \theta(n)=\frac{\sqrt{24n+49}-9}{2}.
\]
Away from equality the largest dimension is its floor with probability
tending to one. At equality the number of spaces attaining that dimension
has a Poisson limit. In particular a nontrivial probability of dropping
one dimension persists along an infinite sequence of ambient dimensions.

## The arithmetic statement

Use \(A=[1,-1,1,-9,-8]^{(-17447)}\). An admissible prime is one
modulo eight, a nonzero square at \(431,73,79,239,743\), with
\(X^3-X-8\) irreducible modulo the prime. Take a uniform squarefree
product of \(k\) such primes up to \(X\), either imposing first
pairing zero at every prime (population \(\mathcal P\)) or allowing
both colours (\(\mathcal U_0\)). Let \(k\to\infty\) with
\(k\le C\log\log X\) for any fixed \(C>0\). In the prime squareclass
space let \(K=\ker B_1\) for the first lifting bit. Use
\[
 n=k\quad(\mathcal P),\qquad n=k-1\quad(\mathcal U_0).
\]
In the latter case \(\dim K=n\) except with probability \(o(1)\).

Call \(W\le K\) successful if for **every** \(x\in W\) the image of
\(8\operatorname{Sel}_{16}(A_x)\) is the common residual plane,
where \(A_x\) is the twist by the corresponding subproduct.
Supports can overlap. Let \(N_d\) count successful \(d\)-spaces and
\(M_3\) be the largest successful dimension. These statistics concern
lifting the plane, with no rank-zero requirement.

**Theorem (Exact 16-Selmer threshold).**
Put \(d=\lfloor\theta(n)\rfloor\) and
\(\mu=\prod_{i\ge1}(1-2^{-i})^{-1}=3.4627466\ldots\).

* If \(d^2+9d+8<6n\), then \(M_3=d\) with probability \(1-o(1)\).
* If \(d^2+9d+8=6n\), then \(N_d\) tends in total variation to
  \(\operatorname{Poisson}(\mu)\). The probabilities of \(M_3=d\)
  and \(M_3=d-1\) tend respectively to \(1-e^{-\mu}\) and
  \(e^{-\mu}=0.03134355\ldots\). With high probability the successful
  \(d\)-spaces together form a direct sum.

Both statements apply along the indicated subsequences. Equality
occurs for \(n=(d+1)(d+8)/6\), \(d\equiv1,2\bmod3\).
For a uniform product up to \(X\) without fixing the number of primes,
one can use the observed \(k\) and the same two probability rules,
with \(o(1)\) error in total variation for the joint law of \(k,M_3\).
This last assertion is an average over the actual count law.
In fact, writing \(m_X=\delta\log\log X\) with \(\delta=1/384\)
or \(1/192\), respectively, and \(Z_0\) standard normal,
\[
 M_3=\lfloor\theta(n)\rfloor\quad\text{with probability }1-o(1),
 \qquad
 d_{\rm TV}\!\left(\mathcal L(M_3),
 \mathcal L\!\left(\left\lfloor\sqrt{6m_X}-\tfrac92+
             \sqrt{3/2}\,Z_0\right\rfloor\right)\right)\to0 .
\]
The Poisson exception matters when the prime count is fixed at
a critical size. Those sizes have vanishing total mass in the
unrestricted count.

**Idea of proof.** Write \(m_t(d)=\sum_{i=1}^t\binom di\) and
\[
 g(d)=m_2(d)+m_3(d)=\frac{d^3+3d^2+8d}{6}.
\]
A typical fixed space costs \(g(d)\) independent binary conditions.
There are \({n\brack d}_2\sim\mu\,2^{d(n-d)}\) choices, by counting
ordered bases. Equating the two exponents gives the stated root.
The issue is whether atypical spaces change the answer. Losing a
whole direction to small primes can lose about \(d^2/2\) cubic tests,
more than the entropy cost of forcing that direction. We recover
the mixed tests by taking a difference along the small primes **before**
averaging over two large ones. At the threshold we count direct sums
and their first failures of independence. This avoids a moment
assumption about large clusters.

For comparison, [Cohen–Tal, p. 681 and footnote 2](https://drops.dagstuhl.de/storage/00lipics/lipics-vol040-approx-random2015/LIPIcs.APPROX-RANDOM.2015.680/LIPIcs.APPROX-RANDOM.2015.680.pdf#page=2)
give the one-space count for an ordinary random polynomial.
[Chen–Greenhill, Theorem 1.1](https://arxiv.org/pdf/1805.03778#page=4)
give a Poisson theorem for patterns in independent point samples
with fixed size parameters. Here the dimension grows, the
individual points are dependent, and the third test is available
only on the zeros of the second. We give the counting proof below.

## Reading the cubic on a quadric

Write \(Q=B_2|_K\). By [overlap reciprocity, (1)](HECKE_OVERLAPPING_CUBES.md#reciprocity-on-every-subspace)
this is a zero-constant quadratic. There is a zero-constant Boolean
cubic \(P\) (degree at most three) such that on \(Z=\{Q=0\}\)
\[
                 B_3(x)=P(x)+\widetilde Q(x)/2\bmod2,           \tag{1}
\]
where \(\widetilde Q\) lifts the squarefree coefficients of \(Q\)
to zero and one. Indeed \(a/4\bmod4\) exists on \(K\), reduces to
\(Q\), and has zero fourth differences modulo four by the character
formula for \(a\). Hence its squarefree expansion modulo four has
degree at most three. Subtract \(\widetilde Q\) and divide by two.
The origin lifts at every stage. We never define \(B_3\) off \(Z\).
On any linear space in \(Z\), \(B_3\) is itself a zero-constant
cubic by the same reciprocity theorem.

The next fact allows simultaneous tests on any fixed number of
spaces, even if they do not fit inside a single successful space.

**Lemma (Deleting a fibre of the quadric).**
Suppose the polar rank of \(Q\) is at least 18. Fix \(s=2\) or
\(3\) coordinate positions \(J\). On \(Z\), a cubic vanishing
outside the fibre \(x_i=1\ (i\in J)\) agrees with
\[
                         x_J L(x),\qquad x_J=\prod_{i\in J}x_i,
               \qquad \deg L\le 3-s .
\]

**Proof.** Multiply the cubic by \(1+Q\) in the Boolean ring.
The product, of degree at most five, is supported on that fibre
on the entire cube. It equals \(x_J R\) with \(R\) on the other
variables of degree at most \(5-s\). For the restricted quadratic
\(q\) on the fibre, \(qR=0\) and the polar rank is at least
\(18-2s\). We claim \(R=(1+q)L\) with the indicated degree.

The graded ring of Boolean degree is exterior. Multiplication by
the top form \(\omega=\sum_{i=1}^r u_i v_i\) of \(q\) in symplectic
coordinates is a differential, exact in degrees below \(r\).
Indeed each pair contributes the two-term isomorphism
\(1\mapsto u_iv_i\) and the two isolated degree-one classes
\(u_i,v_i\). Tensoring, every summand containing such an isomorphism
is contractible, and radical variables only raise degrees.
The top term of \(R\) is killed by \(\omega\). Its degree is
below \(r\), so subtract \((1+q)\) times a lift of a preimage
two degrees lower. This keeps \(qR=0\) and decreases degree.
In degrees zero and one the kernel is zero. This proves the claim
and the assertion on \(Z\). \(\square\)

## Which prime averages are needed

Use increasing prime positions. In the two-colour case take the
first colour-one prime as pivot and use the basis
\(w_i=e_i+B_1(p_i)e_{\rm pivot}\) from
[the pivot law](HECKE_SELMER_ORIGIN.md#removing-the-first-bit-restriction).
In the first-zero case use \(w_i=e_i\). In these coordinates
a nonpivot prime occurs exactly when its coordinate is one.

Put \(L_X=\log\log X\) and \(\eta=12(1+L_X/k)\log k\).
Call positions with \(\log\log p\le\eta\) small, the others tail,
and those with \(\log\log p>2\eta\) late. The intermediate tail
positions are called middle. Use only samples having \(O_C(\log k)\)
small and middle positions in total (a sufficiently large fixed
multiple), with a small pivot if needed. These size and colour
cuts have probability \(1-o(1)\). Indeed \(\eta=o(L_X)\) and
in the [distinguished-prime count](HECKE_SHUFFLED_GRAPH.md#a-distinguished-prime)
the independent harmonic draws have expected count
\(O_C(\log k)\) below the second cut and expected count
\(\gg\log k\) of colour-one primes below the first cut in
\(\mathcal U_0\). Use the two fixed prime densities, binomial
tails, the bounded reweighting there and at most one completion
prime. Write \(H\) for the small coordinate space, omitting the pivot.

Require also that

1. the polar form on the tail has rank at least \(n/3\),
2. each nonzero \(u\in H\) pairs nontrivially with more than
   two tail coordinate vectors.

These events hold with probability \(1-o(1)\). For the second,
[the full polar law](HECKE_SELMER_ORIGIN.md#the-exact-size-of-a-largest-surviving-subspace)
and its pivot version suffice despite the size ordering. Test the
permutation-invariant event that **some** nonzero word of weight
\(O_C(\log k)\) has polar image of weight \(O_C(\log k)\).
In a uniform alternating matrix a fixed such image is uniform
in the perpendicular hyperplane. The union bound costs
\(2^{-n+O_C(\log^2 k)}\). The rank assertion follows likewise from
the tight nullity and deletion of \(O_C(\log k)\) rows and columns.
Denote the conjunction of all cuts by \(\mathcal G\).
We estimate probabilities **on** this common event, discarding
its complement just once.

For a fixed size split, first colours and pivot we will use the
following cancellations with the original sample denominator.
Bounded weights omitting at least one active prime each are allowed.
All constants can be decreased to give error \(\exp(-c k^6)\).

* A second sign on two active tail positions in its support,
  or a third sign on three active tail positions in its support,
  extended by zero when unavailable, has this saving. This is
  [the uniform face estimate (8)](HECKE_GROWING_PAIRINGS.md#uniform-estimate-on-a-face)
  with one block, since the minimum active log size exceeds
  \(e^\eta\ge k^{12}\). The pivot, even if present, is inactive.
* For **two late** positions \(i,j\), take \(x\) supported on the
  tail with \(x_i=x_j=1\), and \(0\ne u\in H\). The same saving
  holds for
  \[
       {\bf1}_{Q(x)=Q(x+u)=0}(-1)^{B_3(x)+B_3(x+u)}.           \tag{2}
  \]
  The second estimate is proved next. All claims about signs
  with indicators mean zero extension.

### The mixed difference

Freeze all but the two primes \(p,q\) in late positions, on
dyadic scales \(P_0\le R_0\). Denote the actual squareclass of
\(u\) by \(D\). It is nontrivial, supported on small primes,
and \(\log D=O_C(e^\eta\log k)\). Let \(a\) be the inactive
multiplier of \(x\), including the pivot if required. The four
twists given by \(x,x+u\) and their copies after replacing \(p\) by
\(p'\) form a square with directions \(D,pp'\). For \(p\ne p'\)
these are independent, and \(p,p'\) have the same first colour.
Each twist lies in the first kernel. Write \(z=apq\) and
\(z'=ap'q\) as squareclasses.

Let \(R_D\) be the restriction from \(\mathbb Q(\sqrt D)\).
On the twist by \(z\) its first form is the pullback by coordinate
sum of \(Q(z)+Q(Dz)\), in plane-bit notation. This is
[(2) of higher reciprocity](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height)
at height two. The coordinate sum is onto. On equality of the bits
the whole two-Selmer space of \(R_D\) lifts, and we may evaluate
its second form on two fixed preimages of the plane basis. Write
this bit as \(C(z)\). The spaces and preimages are common by
local vanishing. If both bits are zero then \(C(z)\) is precisely
the exponent in (2), by the same identity at height three.

Expand the last zero test **before Cauchy–Schwarz**. Formula (2)
is the average over \(\epsilon=0,1\) of
\[
             {\bf1}_{Q(z)=Q(Dz)}(-1)^{C(z)+\epsilon Q(z)}.      \tag{3}
\]
The two terms cancel when both bits are one. Apply Cauchy–Schwarz
separately for each \(\epsilon\), dropping the \(q\)-only weight and
duplicating \(p\). Off the diagonal the same \(\epsilon\) occurs
on both copies. Both indicators are first-form tests on \(R_D\).
On these indicators, \(C(z)+C(z')\) is a first form on the double
restriction with directions \(D,pp'\), evaluated on preimages
of the two chosen inputs. This is (2) of higher reciprocity again,
now applied to the two twists of \(R_D\) at height two. Likewise
\(Q(z)+Q(z')\) is a first form on the single restriction for \(pp'\).
If the two indicators can never hold the term is zero. Otherwise
surjectivity follows at one such twist, and fixed lifts work
throughout the sum. No first-form test for \(Q(z)=0\) alone
was asserted.

Here are the uniformity details for this reduction.

* The relevant first forms, with twists by \(p\) or \(p'\) absorbed
  into the base, depend on \(q\) through bounded-degree fields
  ramified only at the original places, \(D,p,p'\) and possibly
  the pivot. Keep the inactive multiplier in the moving twist
  \(aq\). First-form changes are additive over the admissible
  primes, including shared ramification by
  [the local coboundary calculation](HECKE_OVERLAPPING_CUBES.md#reciprocity-on-every-subspace).
  Thus \(a\) affects only constants. For clarity about growing
  support of \(D\), only boundedly many fixed inputs are used,
  each on at most four copies of the residual module. Their
  cocycles, actions and cup primitives have bounded targets.
  Primitives can be cleared of extraneous odd ramification as in
  [the first-form calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
  For each evaluation the product of the local signs at the
  defining primes is **one** quadratic character of \(q\).
  Indeed each term there is a fixed local character paired with
  the class of the unit \(q\). Only the product need be adjoined.
  The log discriminant is \(O(1+\log D+\log P_0+e^\eta)=O(\log P_0)\)
  by tameness and the fixed degree.
* For inertia \(g_D\) at any nonpivot prime of \(D\) and inertia
  \(g_p\) at \(p\), use the translation
  \([ [g_p,[g_D,h]],h']\) of Theorem H. Here \(h,h'\) fix the
  residual and quadratic fields and evaluate dually on the two
  residual plane classes with Weil pairing one. They exist by
  [the residual evaluation argument](HECKE_PRIME_DEPTH.md#the-limits-of-prime-labels).
  Indeed the two different inertia operators interchange their
  own coordinates. The product of their differences on the double
  restriction is diagonal after coordinate sum, and on every
  shorter list it is zero. The final commutator fixes the input
  cocycles and quadratic labels and changes the cup primitive on
  the double restriction by the wedge of the two evaluations.
  The projected inputs give the original basis. Thus it reverses
  just the double sign, fixing both indicators, the extra sign and
  the first colour of \(q\). This is the calculation of
  \((**)\) in Theorem H, requiring only one private inertia in
  each direction. It works also when \(a\) and \(D\) share the pivot.
* The reversing element is central in the simultaneous governing
  field since it fixes actions and cocycles and translates the
  primitives. Every contributing irreducible character sees
  inertia at \(p\), as killing that inertia kills the commutator.
  The [faithful quotient estimate](HECKE_GROWING_PAIRINGS.md#the-saving-in-a-box)
  therefore applies verbatim with fixed degree and discriminant
  at most \((2P_0)^B\) for a fixed \(B\). Explicitly,
  [Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
  with sufficiently small fixed parameter exclude at most
  \(O(P_0^{1/4})\) fields, each accounting for boundedly many
  \(p\)'s in this box. The remaining endpoint sums at scale
  \(R_0\ge P_0\) save \(\exp(-c\sqrt{\log R_0})\) relatively,
  since the endpoint exceeds any fixed power of the log
  discriminant. Ordering and product cutoffs leave an interval.
  Diagonals cost \(O(\log(2P_0)/P_0)\) before taking roots.
  Summing boxes costs \(O_C(k^2)\) in trivial mass by the
  [product count](HECKE_GROWING_PAIRINGS.md#counting-products).
  As \(\log P_0\gg e^{2\eta}\), this proves the required saving.

## Restrictions to a list of spaces

Use \(\mathcal B_t(V)\) for Boolean polynomials of degree at most
\(t\) vanishing at zero. For any fixed number of \(d\)-spaces
\(W_i\) in the \(n\) coordinates, put \(U=\sum W_i\),
\(D_0=\dim U\), and set
\[
 r_t=\operatorname{rank}\big(\mathcal B_t(K)\longrightarrow
                         \bigoplus_i\mathcal B_t(W_i)\big).
\]
Here \(d\asymp\sqrt n\). For the given size and colour split let
\(b\) be the dimension in \(U\) of the span of words of **tail**
weight at most two, including words supported on the small positions.
Write \(l=\log k\).

**Proposition (Joint restriction estimate).**
On each such stratum \(S_0\) satisfying the size and pivot cuts,
the probability of joint success and \(\mathcal G\cap S_0\) is at most
\[
 \Pr(S_0)\,2^{-r_2-r_3+O_C(D_0 l^2+l b^2+l^3)}
                         +O(\exp(-c' k^6)).                    \tag{4}
\]
For \(b=0\) omit the loss in (4). For a direct sum with \(b=0\)
one has the sharper equality
\[
  2^{-r_2-r_3}\big(\Pr(\mathcal G\cap S_0)
                    +O(2^{-\Omega(n^2)}\Pr(S_0))\big)
           +O(\exp(-c' k^6)).                                  \tag{5}
\]
Constants may depend on the fixed number of spaces. Errors are
absolute, with the original denominator.

**Proof.** First fix the entire table of \(Q\), regular as in
\(\mathcal G\) and zero on each \(W_i\). Take a Fourier character
of the tuple of third bits on the spaces. Represent it by a linear
combination of point evaluations. Write \(\lambda\) for its induced
functional on ambient zero-constant cubics. By (1), changing the
point expression while preserving its functional on cubics
restricted to \(Z\) introduces only a known sign depending on \(Q\).

If \(\lambda(x_i x_j x_s)=1\) for distinct tail positions, the
fibre lemma represents the character by **one** inside evaluation
and evaluations outside. Indeed on the kernel of restriction to
the outside, its functional agrees with evaluation at any inside
zero. An inside zero exists since the restricted quadratic has
nonzero polar rank. Any functional killing this kernel extends
from the outside values by linear algebra. The outside signs
each omit an active prime, as do the entries testing the prescribed
\(Q\) by evaluating it at singletons and pairs. Use the triple
estimate. Individual signs outside may be extended by one when
unavailable, since the table test ensures availability.

Now assume all these triple values vanish. For distinct late \(i,j\)
with \(\lambda(x_i x_j)=0\), put
\[
        u=(\lambda(x_i x_j x_s))_{s\ {\rm small}}\in H.
\]
If \(u\ne0\), the character can be represented by the two inside
evaluations in (2) and outside evaluations. In fact choose \(x\)
on the tail with \(x_i=x_j=1\) and
\[
                  Q(x)=0,\qquad {\rm pol}_Q(x,u)=Q(u).
\]
The latter affine constraint is soluble after fixing \(i,j\) by
the second regularity cut. On that slice the polar rank drops by
at most six, so a zero exists. On \(x_ix_j\) times an affine
linear form the sum of evaluations at \(x,x+u\) is precisely
\(\lambda\), since the tail triple values and the pair value
vanish. Apply the fibre lemma again. In testing the prescribed
\(Q\) omit the \(ij\) coefficient, the only one involving both
active primes. The condition \(Q(x)=0\) in (2) forces its prescribed
value once the others agree. Hence all remaining weights are
legal in (2). This proves cancellation in this case too.

We count the functionals left over. A functional from the list
is a sum of evaluations on \(U\). For distinct tail \(i,j\) the
word \((\lambda(x_i x_j x_s))_s\) lies in \(U\) and is supported
on the tail only at \(i,j\). Both entries equal
\(\lambda(x_i x_j)\) by idempotence. The union \(E\) of tail
supports of all words of tail weight at most two in \(U\) has
size at most \(2b\), by taking a basis. Consequently the tail
pair values vanish outside pairs inside \(E\). For a late pair
outside those pairs the mixed cubic values with one small
coordinate vanish by (2). Thus only the following data are needed.

* Pure tail triples vanish, and tail pairs and their mixed
  values with one small position inside the exceptional list
  take \(O((1+l)b^2)\) bits.
* Cubics involving at least two small or middle positions take
  \(O_C(l^2 D_0+l^3)\) bits. For each fixed two positions the
  remaining linear factor need only be read on \(U\).
  This includes the mixed cases with a middle endpoint.
  Singles and pairs with a small endpoint cost \(O_C((1+l)D_0+l^2)\)
  including all singleton values.

If \(b=0\) the only remaining functional is zero. Indeed the
tail coordinates still span \(U^\vee\) after deleting any two.
Expand a product of three linear factors one factor at a time,
avoiding repeats, using idempotence first to raise shorter
monomials to three factors. All restrictions are thus spanned by
distinct tail triples.

Fourier inversion gives the upper factor \(2^{-r_3}\) times
the stated loss since the fraction of characters inducing zero
is \(2^{-r_3}\). To obtain (5) we need that every character
inducing zero contributes with **positive** sign. We need no compatibility of the
carry on arbitrary lists. For direct sums there is no issue, since \(r_3\)
is then the full sum of dimensions.

Finally, on \(S_0\) the off-diagonal tail coefficients of \(Q\)
may be replaced by independent fair bits with the other coefficients
retained. In any Walsh character involving one of those coefficients
only the evaluation on that pair uses both active primes.
Apply the estimate for a second sign on two tail primes. Summing over the \(2^{O(k^2)}\)
tables and characters still leaves error \(O(\exp(-c' k^6))\).
The rank of their restrictions is at least \(r_2-O_C((1+l)D_0+l^2)\)
by counting the omitted monomials as before. For \(b=0\) it is
\(r_2\) by the factor expansion, so passage has probability
\(2^{-r_2}\) regardless of the retained values. The cut on small
words against the tail depends only on retained entries. The
tail rank cut costs \(2^{-\Omega(n^2)}\) even after the
\(O(n)\) restriction conditions. Indeed on a tail of size \(N\)
a fixed \(s\)-dimensional subspace of the radical costs
\(s(N-s)+\binom s2\) bits, against at most \(\mu 2^{s(N-s)}\)
choices. Take \(s=\lfloor n/2\rfloor\). This proves (4) and (5)
after summing the third-bit estimates over \(Q\). \(\square\)

## Counting dependencies

We give details of the critical window, since a two-space estimate
alone does not imply a Poisson limit. Use \(d=\theta(n)+O(1)\)
in what follows. Write
\[
             \nu={n\brack d}_2\,2^{-g(d)} .
\]
For \(m\ge1\) fixed let \(I_m\) count ordered tuples of \(m\)
successful spaces in direct sum. Set \(I_0=1\). Work throughout
under the sample conditional on \(\mathcal G\).

First, the losses in (4) disappear on averaging over the orientations
of any fixed list under \({\rm GL}_n(\mathbb F_2)\). The span is
uniform of dimension \(D_0\le(m+1)d\), with ranks unchanged.
The chance of \(b\ge t\) is at most
\[
          2^{-t(n-D_0-O_C(\log k))}\,O(1),\qquad 1\le t\le D_0.
                                                               \tag{6}
\]
Indeed there are \(2^{O_C(\log k)}\) candidate short words
including arbitrary small coordinates. Count independent lists of
\(t\) of them and multiply by the probability of containing a
fixed \(t\)-space, at most \(\mu 2^{-t(n-D_0)}\).
For \(b\ge1\) the loss exponent in (4) is \(o(nb)\) uniformly.
Thus the total exceptional contribution is negligible relative
to \(2^{-r_2-r_3}\). This averaging is purely over the subspaces,
not a symmetry imposed on the arithmetic. For each size and
colour stratum we may count the same list of subspaces in its
own coordinates. Summing uses \(\sum\Pr(S_0)\le1\) for the
exceptional term and \(\sum\Pr(\mathcal G\cap S_0)=1-o(1)\) for
the main term. All additive errors remain negligible after
\(2^{O_m(k^2)}\) choices.

Independent uniform \(d\)-spaces are in direct sum with probability
\(1-o(1)\) by a union bound for intersection with the preceding
span. On such lists the ranks add, since a polynomial on one
summand extends by projection, vanishing on all others. Consequently
\[
                     \mathbb E I_m=(1+o(1))\nu^m.              \tag{7}
\]

### The first dependent space

Fix \(m\) spaces \(W_i\) in direct sum \(U_0\) and add a distinct
\(d\)-space \(W\). Put
\[
      a=\dim(W\cap U_0),\quad a_i=\dim(W\cap W_i),\quad
      t=a-\sum a_i .
\]
The loss in \(r_2+r_3\) from \((m+1)g(d)\) is at most
\[
                          2t+\sum_i g(a_i).                   \tag{8}
\]
For degree one the loss is \(a\). On the graded piece of degree
\(s\ge2\) the dual restriction maps are exterior inclusions.
The intersection of \(\bigwedge^s W\) with
\(\bigoplus_i\bigwedge^s W_i\) is exactly
\(\bigoplus_i\bigwedge^s(W\cap W_i)\). To check this contract a
tensor by any linear functional killing \(W\). The components of
the result lie in independent summands because \(s-1\ge1\).
Each component therefore vanishes separately. In a basis extending
\(W\), vanishing of every such contraction says that the tensor
belongs to \(\bigwedge^s W\). Apply this to each component, then
use a basis adapted to the two spaces. Summing the graded ranks
gives a lower bound for the actual rank by lifting independent
vectors degree by degree. This proves (8). Equality can fail,
since higher monomials can impose linear conditions after restriction.

For a uniform \(W\), the probability of this intersection pattern
is at most a constant depending on \(m\) times
\[
  2^{\sum_i a_i(d-a_i)-(\sum_i a_i)(n-d)
                            -t(n-(m+1)d)}.                    \tag{9}
\]
Choose the indicated intersections in each summand. In the quotient
by their sum choose \(t\) more dimensions in the image of \(U_0\),
in at most \(\mu 2^{tmd}\) ways. The resulting \(a\)-space must
lie in \(W\), costing at most \(\mu 2^{-a(n-d)}\).

Suppose now \(d\le\theta(n)\). Write
\(\Delta=n-d-g(d)/d\ge0\). Multiplying (9) by two to the power
(8), each \(a_i\) contributes exponent
\[
       -a_i\left(\Delta+\frac{(d-a_i)(d+a_i-3)}6\right).
\]
Since \(W\) is distinct, \(a_i\le d-1\), and every positive
\(a_i\) thus saves \(\Omega(d^2)\). Positive \(t\) saves
\(\Omega(n)\) as well. There are only polynomially many patterns.
Average over orientations as in (6) within each pattern. Hence
\[
       \mathbb E\big[(N_d-m) I_m-I_{m+1}\big]=o(\nu^{m+1}).
                                                               \tag{10}
\]
The random variable on the left counts precisely the first
dependent extensions and is nonnegative.

### Finishing the proof

Above \(\theta\), \(\nu\to0\) since
\(n-d-g(d)/d\) is an integral multiple of \(1/6\).
Apply (7) for \(m=1\) at the first integer strictly above.
Success is hereditary. At the last integer strictly below,
\(\nu\to\infty\), and (7), (10) at \(m=1\) give
\(\mathbb E[N_d(N_d-1)]\sim\nu^2\). Thus a space exists with
high probability.

At equality \(\nu\to\mu\). For \(0\le s\le1\) put
\(G_m(s)=\mathbb E[I_m s^{N_d-m}]\), setting terms with
\(N_d<m\) to zero. Then \(G_m(1)\to\mu^m\) and
\[
             0\le G'_m(s)-G_{m+1}(s)\le o(1)
\]
uniformly for fixed \(m\), by (10), with equality of the two
functions for \(m=0\). Integrate back from one, iterating \(r\)
times. The error after the terms of order \(0,\ldots,r-1\)
has limit superior at most \(\mu^r(1-s)^r/r!\) by (7).
Letting \(r\to\infty\) gives \(G_0(s)\to e^{\mu(s-1)}\).
Tightness follows from (7), and uniqueness of power series gives
convergence of point masses, hence total variation. With \(N_d\)
bounded, any failure of directness gives a first dependent
extension of bounded size. Use (10) and then tightness.
Removing the common conditioning costs \(o(1)\) on these events.
We do not infer convergence of unconditioned moments from that step.

For variable \(k\) use the
[typical product count](HECKE_GROWING_PAIRINGS.md#typical-conductors-and-the-meaning-of-a-cube)
to restrict to \(k\sim\delta L_X\) in probability with \(\delta=1/384\)
or \(1/192\), respectively. The estimates are uniform along every
sequence in this range.

### When only the conductor is bounded

For completeness the prime count in the last assertion has
\((k-m_X)/\sqrt{m_X}\Rightarrow Z_0\). Here is a proof using
only the same product estimates. Bias a product \(m\le X\) by
\(\log m/\log X\), costing \(o(1)\) in total variation by the
lower count \(\gg X e^{m_X}/\log X\) and discarding \(m<X^{1-\epsilon}\)
for each fixed \(\epsilon>0\). Distinguish a prime with weights
\(\log q\) and call the remaining product \(D\). Relative to
independent inclusion of each eligible \(p\le X\) with probability
\(1/(p+1)\), the law of \(D\) has weight proportional to
\[
             W(D)=\frac{D}{X}
               \sum_{\substack{q\le X/D\\q\nmid D}}\log q ,
\]
where the sum uses eligible primes. The reference mass of \(D\)
is proportional to \(1/D\). Thus \(W\) is bounded and has mean
bounded below by the lower count and
\(\prod_{p\le X}(1+1/p)\asymp e^{m_X}\) on these primes.
For \(v=\log D/\log X\le1-\epsilon\) the weight is uniformly
\(\delta+o(1)\) by the fixed-field prime theorem, since the
omitted log sum is at most \(\log D\). For \(v>1\) it vanishes.
The independent probability of \(|v-1|\le\epsilon\) for
\(0<\epsilon<1/2\) is \(O(\epsilon+1/\log X)\). Weight the
indicator by \(2v\), single out one prime and sum
\((\log p)/p\) over an interval of log length \(2\epsilon\log X\)
after fixing the remaining product. In summing first over that
product one may drop the exclusion of \(p\) since all terms are
nonnegative.

Put \(Y=X^{1/(\log\log X)^2}\). The expected contribution to
\(v\) from \(p\le Y\) is \(O((\log\log X)^{-2})\). By the boundary
estimate and Markov's inequality, \(W(D)\) differs in mean absolute
value by \(o(1)\) from \(\delta\) times the indicator that the
product of the primes above \(Y\) is at most \(X\). This last
weight is independent of the smaller primes. The expected number
above \(Y\) is \(O(1+\log\log\log X)\), also after bounded
reweighting with mean bounded below. Below \(Y\) the sum of
independent indicators has mean and variance
\(m_X+O(1+\log\log\log X)\). Its centred normalised characteristic
function tends to \(e^{-t^2/2}\) by Taylor expansion of the
logarithms, with total cubic error \(O_t(m_X^{-1/2})\).
Adding the larger primes and the distinguished prime changes the
normalised count by \(o_{\Pr}(1)\). This proves the claimed limit.

Consequently \(\theta(n)-(\sqrt{6m_X}-9/2)\) tends to a centred
normal of variance \(3/2\) by Taylor expansion, even allowing the
pivot. Its distribution functions converge uniformly by continuity.
In a fixed bounded window about the moving centre, the finitely
many integer atoms therefore have total mass \(o(1)\) and the
probabilities of the unit intervals converge uniformly to the
corresponding Gaussian probabilities. Tightness controls the
rest. This proves both the disappearance of exact ties and the
rounded law in total variation. \(\square\)

## Finite controls and scope

The [checker](hecke-slice-profiles/replay/check_exact_sixteen.py)
uses only Python 3. Its Python 3.12.3 run checked 32 fibre deletions,
including the obstruction when a prescribed difference cannot fit
inside the fibre. With two fixed disjoint three-spaces in seven
dimensions it checked all 11,811 choices of a third three-space.
The graded loss bound was strict in 21,406 of the 23,622 single-degree
tests. It also checked 27,120 dual tests annihilating the tail
triples on three-spaces in six dimensions.

For scale, the table is a second, purely combinatorial control.
In the model of independent uniform zero-constant quadratic and cubic
polynomials, the mean is exactly \(\nu\) and the relative second
factorial moment is
\[
 \frac{\mathbb E[N_d(N_d-1)]}{\nu^2}
 =\frac{\sum_{a=0}^{d-1}{d\brack a}_2{n-d\brack d-a}_2
                 2^{(d-a)^2+g(a)}}{{n\brack d}_2}.
\]
Indeed the two restrictions agree on the intersection and are
otherwise free by an adapted basis. Choose the intersection and
the image in the quotient, then a graph into the first space
modulo the intersection. The checker uses integer counts and
rational division before rounding.

| \(n\) | \(d\) | Mean | Relative second factorial moment |
|---:|---:|---:|---:|
| 10 | 4 | 3.203391 | 2.313432 |
| 13 | 5 | 3.342975 | 1.596915 |
| 20 | 7 | 3.435348 | 1.049628 |
| 24 | 8 | 3.449185 | 1.011835 |
| 33 | 10 | 3.459366 | 1.000366 |
| 38 | 11 | 3.461056 | 1.000046 |

In particular the first two critical sizes have substantial
overlap effects even in this control. The table gives no finite
conductor predictions. The arithmetic result uses the written
mixed comparison and the orientation count. It neither samples
individual prime twists nor requires an individual prime spin law.
