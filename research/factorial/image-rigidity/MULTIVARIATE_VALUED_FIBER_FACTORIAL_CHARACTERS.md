# Valued coefficient fibers and sparse strict factorial characters

Consider the two ordinary moment polynomials at orders \(n,N=n+1\)
and a prime \(p\). A common factor would supply two distinct common
roots over \(\overline{\mathbb Q}_p\): the strictly positive even moment
excludes real common roots, and one can embed the field of a nonreal
root and its distinct conjugate. The
[valued-pair test](MULTIVARIATE_VALUED_ROOT_PAIRS.md)
asks whether any coefficient lift of the prescribed valuations can
have these two roots. The
[moving-prime character test](MULTIVARIATE_DIFFUSE_SUBRESULTANT_ESCAPE_HEIGHT.md#combining-binomial-faces-into-a-strict-factorial-character)
takes a different next step. It combines binomial congruences from
vanishing subresultants into a congruence for a strict factorial
character. The support of the character places a limitation on that
step when the input consists of coefficient valuations.

## A support obstruction for every feasible valued pair

Fix \(p\), two finite rational coefficient arrays of valuations,
and Laurent monomial exponents \(e_{j,k}\in\mathbb Z\) with
\[
  \sum_k e_{j,k}=0\quad(j=n,N),\qquad \sum_{j,k}k e_{j,k}=0.
\]
These conditions make the monomial invariant under separate
parent scalars and a common variable rescaling, as required for the
common first-coefficient chart. Fixed nonzero core multipliers
in its definition only multiply it by a constant.

Suppose the valuation arrays permit any lift with two distinct
common roots. If the monomial has at least five nonzero exponents
in either parent, its residue cannot be forced to a constant by
the valuations and the existence of the two common roots.
Here one can assume the monomial has valuation zero, since
otherwise a unit congruence is unavailable. Even its image in the
residue field is infinite. At a given lift the following stronger
condition is necessary for constancy. Partition the coefficient
positions in each parent into classes of proportional coordinate
forms on the reduced two-root evaluation kernel defined below.
The exponent sum in each class must be zero. In particular four
nonzero positions in one parent must split into two opposite
equal-magnitude pairs.

To prove this fix one feasible lift and two actual common roots
\(x\ne y\). Vary one parent with these roots held fixed, keeping
the other parent unchanged. Write each coefficient as \(\pi_k U_k\),
where \(v_p(\pi_k)\) is its prescribed valuation and \(U_k\) is a unit.
The exact kernel equations in the \(U_k\) have columns
\(\pi_k(x^k,y^k)^\mathsf{t}\). Their rank is two: the constant and
linear columns are independent. Invert a pair of columns of minimum
finite determinant valuation; the two pivot columns become the
identity and all other entries are integral by Cramer's rule.
The reduction is the kernel \(L\) of a rank-two linear system.
Every vector of \(L\) with nonzero coordinates lifts to an exact
kernel vector of units. One can first lift the free coordinates
and then solve for the pivots. The given feasible lift shows that
none of the coordinate forms is identically zero on \(L\).

The reduced monomial is a constant times \(\prod_k L_k^{e_{j,k}}\),
with \(L_k\) the coordinate linear forms on \(L\). The coordinate
ring of \(L\) is a polynomial ring over the algebraically closed
residue field. Unique factorization makes this rational function
constant exactly when the exponents sum to zero in each proportional
class. The open set of vectors with no zero coordinates is dense.
A class with \(b\) coordinates uses \(b-1\) independent linear
relations. Relations from distinct classes have disjoint supports.
Since the codimension is two, all nonsingleton classes are either
one class of size two or three, or two classes of size two. This
proves the support obstruction. A nonconstant function on the
given open set takes infinitely many values, so no nonzero
residual polynomial of the monomial can vanish everywhere either.
When using the normalized chart, rescale both polynomials after a
variation to restore the normalized coordinates. The scalings
preserve the monomial, the given normalized valuations, and the
common-root condition.

An even log difference of order \(r\ge4\) has at least five
nonzero slots in its full coefficient chart. The old symmetric
cross-order character with the two upper edge second differences
also has six nonzero upper slots when \(N\ge5\).
For these characters, any positive-depth binomial-menu certificate
using exact equations of the common-factor locus could occur only
at a prime where the valued-pair test already excludes all lifts.
Indeed such a certificate would give a constant residue for a
nonzero power of the monomial on every exact lift. This argument
applies to any collection of vanishing equations for the locus,
regardless of the number of captured moving primes.

## A finite bound on the extra depth from a unit box

Fix a feasible lift with its prescribed first \(L_0\ge1\) digits
of every coefficient unit. Let \(e\) fail the proportional-class
test for one of the parents at its two fixed roots. Put
\[
     B_e=\max\left(\sum_k(e_{j,k})_+,\sum_k(-e_{j,k})_+\right)
\]
for that parent. There is a second lift with the same valuations,
the same \(L_0\) digits and the same two roots before renormalization,
for which the quotient of the two monomial values differs from one
at valuation at most \(B_e L_0\). Thus a congruence of this monomial
that holds for every two-root lift in that unit box cannot force
agreement at any depth greater than \(B_e L_0\). For a fourth
forward log difference this bound is \(8L_0\); for order \(r\) it
is \(2^{r-1}L_0\).

In the integral kernel choose a direction \(V\) so that the residues
of \(V_k/U_k\) are nonzero and distinct between proportional classes.
They are necessarily equal within a class, and the other equalities
can be avoided over the infinite residue field. For the perturbed
coefficient vector \(U+\xi V\), the quotient of its monomial value
by the original one is
\(\prod_k(1+\xi V_k/U_k)^{e_{j,k}}\).
The difference between its numerator and denominator is a
polynomial of degree at most \(B_e\) with integral coefficients
and zero constant term. Its reduction as a polynomial is nonzero
by the class condition. Thus some coefficient of degree
\(1\le d\le B_e\) is a unit. Set \(\xi=p^{L_0}\varepsilon\) with
\(\varepsilon\) a unit. Choose its residue to avoid cancellation
between all terms of least valuation. The evaluated numerator
difference has valuation at most \(d L_0\), and the denominator
is a unit. The perturbation preserves every prescribed digit.
If the common-coordinate chart has to be restored, its scalings
differ from the original by units congruent to one through the
same depth, so those digits are preserved there too.

## A strict cross-order character with four positions per parent

Let \(f_{j,k}=\log X_{j,k}\) in the rational tail normalization.
At each order choose two admissible radii \(0<a_j<b_j\le j/2\),
meaning \(j/2\pm a_j,j/2\pm b_j\) are all integers. Set
\[
  T_j=f_{j,j/2-b_j}+f_{j,j/2+b_j}
                    -f_{j,j/2-a_j}-f_{j,j/2+a_j}.
\]
Suppose \(a_N/N\ge a_n/n\) and \(b_N/N\ge b_n/n\).
Then for every nonempty unequal ordinary shared tail,
\[
   E=\frac{N}{b_N^2-a_N^2}T_N-\frac{n}{b_n^2-a_n^2}T_n>0.       \tag{1}
\]
It is identically zero on the Gaussian clock chart. For bounded
strength \(W\) and \(\eta\le1/2\) it is \(O_{n,N}(W\eta)\),
or more precisely \(O_{n,N}(Z+B_4)\) with the midpoint
statistics of the
[matched expansion](MULTIVARIATE_POSITIVE_DIFFUSE_EXCEPTION_SIGNED_JETS.md).
Multiplying by a fixed positive integer makes the exponents
integral without increasing either support. Admissible radii
exist at every \(n\ge4\). For even \(n\) one may take
\((a_n,b_n)=(1,2)\), \((a_N,b_N)=(3/2,5/2)\).
For odd \(n\) one may take \((a_n,b_n)=(1/2,3/2)\),
\((a_N,b_N)=(1,2)\).

It suffices to work on one row with midpoint \(m\) and signed
gap \(d\ne0\), because the expression is insensitive to an
affine change of \(f_{j,k}\) in \(k\). Write \(B(x)=x/(e^x-1)\) and
\[
  S_{A,B_0}(t)=
   \frac{2(\cosh(B_0 t)-\cosh(A t))}{(B_0^2-A^2)t^2},
     \qquad 0<A<B_0\le 1/2,
\]
with value \(1\) at \(t=0\). The trigamma integral, integrated
twice and then paired symmetrically in \(k\), gives
\[
  \frac{j T_j}{b_j^2-a_j^2}
   = d^2 \int_0^\infty e^{-m u} B(u/j)\,
                  S_{a_j/j,b_j/j}(du)\,du .
\]
Indeed the paired second primitive has integral
\(2 e^{-m u}(\cosh(b_jdu/j)-\cosh(a_jdu/j))/
  [u(e^{u/j}-1)]\), and the constant and linear terms cancel.
The expansion of \(S\) has nonnegative coefficients in
\(A^2,B_0^2,t^2\), using
\((B_0^{2r}-A^{2r})/(B_0^2-A^2)
 =\sum_{l=0}^{r-1} B_0^{2(r-1-l)}A^{2l}\).
The factor \(B(u/N)>B(u/n)>0\) for \(u>0\), and the paired
\(S\)-factor is nondecreasing in both radii. This proves strict
positivity. The Gaussian log multipliers are quadratic in the
coefficient index, with \(jT_j/(b_j^2-a_j^2)=W\);
the bias and normalization terms are affine and cancel.

For the upper bound, \(B(u/N)-B(u/n)=O_{n,N}(u)\), since the
derivative is bounded on each fixed compact interval and
\(0<B<1\). Also \(S_{A,B_0}(du)=1+O(d^2u^2 e^{|d|u/2})\)
for the fixed radii, by the cosh expansion. In the difference
of the integrals use \(m-|d|/2\ge m/2\).
This bounds the row by \(O_{n,N}(d^2/m^2+d^4/m^3)\).
Summing and using \(Z\le W\eta,\ B_4\le W\eta^2\) gives the claim.

## An equal-slope pattern where the support gate can pass

This pattern describes the extra local information needed for a
sparse character. It does not assert a frequency of the pattern
among ordinary factorial ramps.

Suppose for both actual parents the four positions in (1)
form the minimum face at the same slope, with all off-face
coefficients at least \(\delta>0\) higher in the face weighting.
Pair the left outer and left inner positions, and do the same
on the right. Let two exact common roots there be \(x,xu\),
where the residue of \(u\) has order \(r>1\), necessarily prime
to \(p\). Suppose \(r\mid b_j-a_j\) in each degree and the two
pairs lie in distinct classes modulo \(r\).
Write \(\lambda=v_p(u^r-1)>0\), allowing infinity.
If \(\zeta\) is the lift of the residue of \(u\) with
\(\zeta^r=1\), the difference \(u-\zeta\) has valuation
\(\lambda\) by the geometric-sum factorization and \(p\nmid r\).
At the first root separate the two binomial subsums on this
face. At the second root, modulo depth \(\lambda\), the weight
of each subsum is multiplied by one of two distinct \(r\)-th
roots of unity. Both sums are therefore zero modulo
depth \(\min(\delta,\lambda)\), after dividing by the face
scale. The ratio of the two outer coefficients to the two
inner coefficients in each parent is \(1\) modulo that depth:
the binomial equations give inverse powers of \(x^{b_j-a_j}\)
and their signs cancel. This ratio has valuation zero
by the affine relation of the four face ordinates.

At terminal fifteen take \((a_{14},b_{14})=(1,4)\)
and \((a_{15},b_{15})=(5/2,11/2)\).
The scaled radii increase and the integral log character is
\(120E=75T_{15}-112T_{14}\). The support positions are
\(3,6,8,11\) and \(2,5,10,13\), with two distinct paired classes
modulo three at both orders.

For example, over \(\mathbb F_{17}\) the face polynomials
\(z^3(1-z^3)(1+z^5)\) and \(z^2(1-z^3)(1+z^8)\)
have exactly the three simple shared nonzero roots of \(z^3-1\).
Thus the paired support passes the proportional-class condition
in both parents, with opposite exponents in each pair.
If the other coefficients have valuation \(1\), zero is the
only shared root valuation. Actual lifts with \(1\) and a
primitive cube root as common roots exist: use the rank-two
pivots to lift the displayed residue coefficients, with off-face
coefficients of valuation \(1\). For actual units matching these
faces, any two distinct shared exact roots reduce to distinct
roots of \(z^3-1\), since each shared residue is simple.
Their ratio consequently has residue of order three.

If \(e\) is the integral exponent obtained from (1), the
local conclusion for the tail character \(Y=X^e\) is
\[
       Y\equiv C^{-1}\pmod{p^{\min(\delta,\lambda)}} ,
\]
where \(C\) is the same invariant of the full fixed core
moment coefficients, including the binomial factors.
The twist and the common argument scaling disappear by
the affine invariance in each order. The core constant
must be retained. At good primes put \(\delta_p=\min(\delta,\lambda)\) and
let \(D\) be the reduced denominator of \(Y\). For any
finite set of such primes, the product of the charged
prime powers divides the reduced numerator of \(CY-1\).
This numerator is nonzero for sufficiently diffuse tails
if \(C\ne1\), and is always nonzero for \(C=1\) by (1).
The resulting inequality is
\[
  \sum_p\delta_p\log p+\mathbf1_{\{C=1\}}\log(1/\eta)
                         \le \log D+O(1).
\]
In either case depth also depends on how closely the
root ratio approaches the relevant \(r\)-th root of unity.
For unrestricted ordinary tails it remains to produce
sufficient compatible faces, local root-ratio depths and
matching core constants.


## Frozen terminal-fifteen comparison

The [exact scan](verify_multivariate_sparse_character_faces.py) checks
each shared slope in the 20,662 prime/profile combinations on the
[frozen 324 profiles](multivariate_tropical_sylvester_verification.json).
There are 72 shared-slope cases with exactly four support slots in
each parent. Ten have symmetric supports at both orders. Two have
the ordered scaled radii of (1). In each of those two cases the
sets of prime-to-\(p\) residue orders splitting both positive and
negative slots into the required pairs are disjoint between orders.
The particular pair of faces above occurs zero times. This comparison
covers full four-term faces. It leaves configurations with further
valuation levels and configurations with no such prescribed pattern
outside the count.

From the repository root, replay with Python 3.12.3 and the standard
library.

~~~sh
python3 research/factorial/image-rigidity/verify_multivariate_sparse_character_faces.py
~~~
