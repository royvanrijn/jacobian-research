# Counting abc triples by proximity to the diagonal

Write \(z=a/c\), where \(a,b,c>0,\ a+b=c,\ (a,b)=1\), and put
\(L(z)=\operatorname{rad}(abc)\). Each rational \(0<z<1\) gives
exactly one such ordered triple. The two sources of amplification are
**shared primes** and **proximity of the fractions**. Truncation pays
for a prime only once. An additional divisor measures how tightly the
fractions cluster even when the supports are disjoint.

The geometric input here is [OpenAI, Theorem A (1.1), p. 2,
proof at the end of §11](sources/openai-vojta-2026-12-11.pdf#page=2)
in the December 11 preprint. We apply the stated truncated Vojta
inequality to explicit blowups. This goes beyond the
[marked product inequality](ERDOS_943_TRUNCATED_VOJTA.md)
on the original product. The deductions are internal written proofs
using that imported theorem. They have no independent or formal review
here. The [two-coordinate argument](SQUAREFULL_TWO_FACTOR_TAIL.md#one-determinant-in-two-coordinates)
uses only the rational product inequality and has a weaker conclusion.

## The counting estimate

Let \(X\ge2,\ B\ge1\), and let \(F\) be a positive squarefree integer.
Put \(L_F=L/(L,F)\). For fixed \(m\ge2\) and every \(\epsilon>0\),
\[
 \#\{z:c\le X,\ L_F(z)\le Bc\}
 \ll_{m,\epsilon} X^\epsilon (F B^m)^{1/(m-1)}.                  \tag{1}
\]
Only dimension \(m\) is used. In particular for every fixed \(A\ge0\),
uniformly in \(F\le X^A\),
\[
 \boxed{\quad \#\{z:c\le X,\ L_F(z)\le Bc\}
           \ll_{A,\epsilon} B X^\epsilon .\quad}                \tag{2}
\]
For \(F=1\) this gives a subpower count at the unit budget including
equality, and the expected upper exponent above it. Already the
surface case of (1) suffices for the unit budget. The
[rational proof](#the-surface-estimate-using-only-rational-fractions)
recovers this case under either of two weaker inputs. The set of primes
we omit can depend on \(X\) but must be fixed across the rows.

For a local version put \(x=\min(z,1-z)\). In either half of the line
restrict \(x\) to any subinterval of \([u,2u]\cap(0,1/2]\) of length
\(s u\), with \(0<u\le1/2\). The right side of (1) can be replaced by
\[
 O_{m,\epsilon}\!\left(1+s X^\epsilon (F B^m)^{1/(m-1)}\right). \tag{3}
\]
The scale \(u\) is essential near a mark. We first prove the estimate
on the half with \(z=x\). The involution \(z\mapsto1-z\) gives the other.

## A blowup of the marked product

Take \(P=(\mathbf P^1)^m\) with boundary \(D\) given by
\(0,1,\infty\) in each slot. Write \(\mathcal A=\mathcal O(1,\ldots,1)\).
Then \(K_P+D\sim\mathcal A\). Let \(\Delta\) be the small diagonal.

1. Blow up the three disjoint points \((t,\ldots,t)\) for
   \(t=0,1,\infty\). Include the exceptional divisors in the reduced
   boundary \(D_1\) on \(P_1\). Each point lies on exactly \(m\)
   transverse components, so the change in \(K+D\) has coefficient
   \((m-1)+1-m=0\). The new boundary has simple normal crossings.
2. The strict transform \(\Delta_1\) now meets \(D_1\) transversely.
   Indeed at a corner use the same local parameter \(t_i\) at the
   corresponding mark in each factor. In the chart
   \(t_1,\ v_i=t_i/t_1\ (i>1)\), the diagonal has \(v_i=1\)
   and the only boundary there is \(t_1=0\).
   Blow up \(\Delta_1\) and add its exceptional divisor \(E\) to the
   strict transform of \(D_1\). For \(m=2\) use the identity and
   add \(E=\Delta_1\) itself. Denote the resulting pair by \((Y,D_Y)\)
   and the composite map by \(\pi\).

The centre in step 2 has codimension \(m-1\) and is contained in no
boundary component. In the displayed coordinates we blow up
\(v_i-1=0\) for all \(i>1\), independently of \(t_1\). Away from
the corners we use coordinate differences. These charts give simple
normal crossings and
\[
 K_Y+D_Y\sim\pi^*\mathcal A+(m-1)E.                                   \tag{4}
\]
Indeed in a blowup chart of codimension \(k\) the pulled-back volume
form gains \(k-1\) powers of the exceptional parameter, since the
other \(k-1\) transverse parameters are its multiples. Step 2 adds
one more from the reduced boundary. Blowing up the corners first
avoids an unjustified normal-crossings assumption at a marked collision.

Apply Theorem A with field \(\mathbb Q\), degree one, just the real
place excluded and big bundle \(\pi^*\mathcal A\) (pull back all sections
under a birational morphism). The variety is smooth, integral and
projective. The model comes from the same blowups over the integers,
allowing finitely many fixed omissions. Use the ordinary product
height for \(\pi^*\mathcal A\). For \(y\) above a tuple of rational points
off the boundary and the diagonal put \(S=\sum_i\log c_i\).
The discriminant term vanishes. For any rational \(\rho>0\), outside
a fixed proper closed set, (4) gives
\[
 (1-\rho)S+(m-1)h_E(y)
     \le N^{(1)}(D_Y,y)+O_{m,\rho}(1).                          \tag{5}
\]

Here is the accounting for the new primes. Write \(h_E\) as
\(\lambda_{E,\infty}+\sum_p\lambda_{E,p}\) up to \(O(1)\).
Use the model metric at finite places, so a contact of order \(j\)
contributes \(j\log p\ge0\). Equivalently pull back the effective
Cartier divisor by the integral section at \(p\) and take the order
of its local equation. This is the finite part of the Weil height
of its canonical section. One can omit a fixed finite set of places
in the lower bound since their local functions are bounded below.
At primes where the base tuple meets \(D\), the entire truncated
charge is already covered by \(\log\operatorname{lcm}_i L(z_i)\).
Every other contact with \(D_Y\) must be on \(E\), where its charge
is at most \(\lambda_{E,p}\). Thus
\[
 N^{(1)}(D_Y,y)\le
 \log\operatorname{lcm}_i L(z_i)+\sum_p\lambda_{E,p}(y)+O_m(1).
\]
Since \(m-1\ge1\), even deleting all the remaining finite terms gives
\[
 (m-1)\lambda_{E,\infty}(y)
 \le \log\frac{\operatorname{lcm}_i L(z_i)}{\prod_i c_i}
     +\rho S+O_{m,\rho}(1).                                    \tag{6}
\]
This is the extra term absent from amplification on the unmodified
product. For \(m\ge3\) one could omit \(E\) from the boundary instead.
That gives the simpler coefficient \(m-2\), still sufficient for (2).

## Packing the real interval

In a tuple in the interval of (3) set
\(\delta=\max_{i>1}|z_i-z_1|/z_1\le s\). In the first chart over zero
we have \(1/2\le v_i\le2\). Choose an index attaining the maximum
and use \(v_i-1\) as the exceptional parameter in the second chart.
The remaining ratios of differences have modulus at most one.
These coordinates stay in a compact part of a fixed chart, including
as \(u\to0\), so
\(\lambda_{E,\infty}\ge\log(1/\delta)-O_m(1)\).
For \(m=2\) the same equation defines the added divisor.
As \(\operatorname{lcm} L(z_i)\le F\prod_i L_F(z_i)\), (6) implies
\[
 \delta\gg_{m,\rho}(F B^m X^{m\rho})^{-1/(m-1)}.              \tag{7}
\]

The exceptional set is chosen before the interval, \(F,B,X\) or
the points. Its image under the proper birational map, together
with the boundary and the diagonal, is proper by dimension.
In the affine chart choose one nonzero polynomial vanishing there.
Any set of more than its maximum individual degree contains a tuple
in its Cartesian power escaping the polynomial, by successive
univariate interpolation. The tuple may have repeated entries, but
cannot be constant. Consequently each interval of length a sufficiently
small fixed multiple of \(u\) times the right side of (7) contains
only boundedly many points. Subdivision proves (3) with
\(m\rho/(m-1)<\epsilon\). Sum the \(O(\log X)\) dyadic intervals
since \(x\ge1/X\), reducing the allowance first, to prove (1).
For (2) we may assume \(B\le X^2\) by the trivial count. Choose
\(m\) with \((A+2)/(m-1)<\epsilon/2\), then use (1) with
\(\epsilon/2\). This order of choices requires no uniformity in dimension.

## The surface estimate using only rational fractions

There is a second proof of (1) at \(m=2\), using just
\(\mathrm V_2\) on two ordinary three-marked lines. In particular
this input alone gives \(N_1(X)\ll_\epsilon X^\epsilon\).
Sharp four-term \(abc\) also suffices for the count. The following
argument needs no geometric height comparison on a blowup.

The difficulty with two ratios is that a high common power in
the denominator role survives the cancellation of the determinant.
We move the denominator to a new letter. A finite list of maps
gives different possible double roots. Their common factors on
a pair of rows all divide the same original determinant.

Take \(u\le z,z'\le 2u,\ z,z'\le1/2\) and \(z\ne z'\).
Write \(\delta=|z-z'|/u\). For an integer \(n\ge2\) put
\[
  t=\phi_n(z)=\frac{(n+1)^{n+1}}{n^n} z^n(1-z).
\]
Its unique interior maximum is 1 at \(n/(n+1)>1/2\). On our
interval \(t\asymp_n u^n,\ 1-t\gg_n1\) and
\(|t-t'|\ll_n u^n\delta\) by differentiation. Use the primitive
positive triple \(A+B_0=C\) associated to \(t=A/C\), obtained from
\[
 \widetilde A=(n+1)^{n+1}a^n b,\qquad
 \widetilde C=n^n c^{n+1},\qquad
 \widetilde B=\widetilde C-\widetilde A=(a-nb)^2 P_n(a,b).
\]
The content divides \(n^n(n+1)^{n+1}\) since \((ab,c)=1\).
The factorization follows from the value and first derivative at
\(a=nb\), by monic division in \(a\). Thus \(P_n\) is integral
homogeneous of degree \(n-1\). With
\(\ell=|a-nb|>0,\ T=\ell |P_n(a,b)|\) we have
\(B_0\mid \ell T,\ \ell\mid T,\ T\ll_n c^n,\ C\asymp_n c^{n+1}\).

Compare
\[
 s=\frac{A B'_0}{A' B_0},\qquad r=\frac{C B'_0}{C' B_0}.
\]
As in the [determinant calculation](SQUAREFULL_TWO_FACTOR_TAIL.md#one-determinant-in-two-coordinates),
let \(g=(B_0,B'_0)\) and \(G=(A,A')g(C,C')\), with parentheses
denoting gcd. Then the product of reduced heights is
\(\gg_n (CC')^2 u^n/(Gg)\). The joint marked radical is at most
\[
 \ll_n \operatorname{lcm}(L,L')\,\operatorname{rad}(TT')
             \frac{CC'|t-t'|}{G}.
\]
Indeed every marked prime before taking ratios is in the constant,
the original supports or \(TT'\). The determinant divided by \(G\)
covers every other prime. The map from \(t,t'\) to \(s,r\)
is birational since \(s/r=t/t'\) and \(1/r=(1-t)/(1-t')\).
Composition with the two nonconstant polynomials is dominant.
The product inequality, inverting coordinates as necessary, therefore
gives off a fixed polynomial
\[
  1\ll_{n,\eta} X^\eta\delta
   \frac{\operatorname{lcm}(L,L')}{cc'}
   \frac{g\operatorname{rad}(TT')}{(cc')^n}                     \tag{9}
\]
for any fixed \(\eta>0\). Both heights are \(O_n(X^{2n+2})\),
so we choose the tolerance after \(n,\eta\).

The critical cancellation is
\[
             g\operatorname{rad}(TT')\le TT'(\ell,\ell').
\]
At a prime dividing both \(T,T'\) write their orders as \(v,v'\)
and those of \(\ell,\ell'\) as \(h,h'\). The order of \(g\)
is at most \(\min(v+h,v'+h')\le\max(v,v')+\min(h,h')\).
Since \(\min(v,v')\ge1\) this pays also for the radical.
At a prime dividing only one \(T\), the gcd is a unit.
Thus the last fraction in (9) is \(O_n((\ell,\ell'))\).

Now take \(n=2,\ldots,M+1\) with \(M\) fixed. Write
\(d_n=(|a-nb|,|a'-nb'|)\). Each \(d_n\) divides
\(|ab'-a'b|\le X^2\), and \((d_n,d_j)\mid |n-j|\)
for \(n\ne j\) by \((a,b)=1\). Hence
\[
 \prod_n d_n\le \operatorname{lcm}_n d_n\prod_{n<j}(d_n,d_j)
               \ll_M X^2 .
\]
Use the product of all exceptional polynomials, including the
diagonal. Outside it we may choose \(n\) separately for each pair,
with \(d_n\ll_M X^{2/M}\). Choosing \(2/M+\eta<\epsilon\) gives
\[
  1\ll_\epsilon X^\epsilon\delta\,
                   \frac{\operatorname{lcm}(L,L')}{cc'}.        \tag{10}
\]
In particular \(\delta\gg_\epsilon X^{-\epsilon}/(F B^2)\)
under the hypotheses of (1). Interpolation and subdivision as
above prove (3) and (1) at \(m=2\). The choice of \(M\) raises
the degrees of fixed maps, never the number of coordinates.

For **sharp four-term \(abc\)** use the same pairs. In a finite
pool color primes independently with three colors separately for
each \(n\). Keep a row when for every \(n\) its primes in
\(A,B_0,C\) have the assigned three distinct role colors. The
[divisor bound and coloring](ERDOS_943_RADICAL_AMPLIFICATION.md#what-the-telescope-preserves)
retain a proportion \(\gg_{M,\nu}X^{-\nu}\) for any \(\nu>0\),
as all products have polynomial size and the list is fixed.
For a pair of kept rows the reduced numerator of \(s\) and
denominator of \(r\) are coprime. Indeed the only possible common
role is \(B_0\), and its powers have already cancelled to
\(B'_0/g\) and \(B_0/g\). Both ratios exceed 1 or both are below 1
by monotonicity. Thus [Loveday’s telescope](ERDOS_943_RADICAL_AMPLIFICATION.md#what-the-telescope-preserves)
has full height, unit content and a dominant chart. It gives (9)
on the retained set off a fixed polynomial. Absorb the thinning
loss in epsilon for (1) (and in the local count allow a factor
\(X^\nu\) also on its constant term). This argument does not assert
(10) for every off-exception pair under the four-term input.

For comparison, [Ellenberg, Theorem 3 and Lemma 4](sources/ellenberg-congruence-abc.pdf#page=2)
uses polynomial changes of a single triple to impose congruences
with controlled radical cost. Here the choice among distinct
double roots controls a gcd between two triples. In the square-full
application (10) directly gives the right side of the
[pair bound](SQUAREFULL_TWO_FACTOR_TAIL.md#one-determinant-in-two-coordinates)
with \(u/K^2\) replacing \(u^{2/3}/K^{4/3}\), by the identity (8)
there. The factor \(B^2\) still gives \(X/W\) at full height with
interior ratios and no valuation loss.

## Radical exponents and powerful numbers

* For \(F=1\), \(1<\lambda\le3\), take \(B=X^{\lambda-1}\).
  This gives \(N_\lambda(X)\ll_{\lambda,\epsilon}
  X^{\lambda-1+\epsilon}\) with either inequality at the cutoff
  \(L=c^\lambda\). For \(0<\lambda\le1\) take \(B=1\).
  The unit estimate alone makes no finiteness assertion.
* For separate bounds \(\operatorname{rad}(q_i)\le q_i^{\alpha_i}\)
  on \((q_1,q_2,q_3)=(a,b,c)\), put \(\sigma=\sum_i\alpha_i\)
  with \(0<\alpha_i\le1\). Use \(L\le c^\sigma\) to obtain the
  upper exponent \(\max(0,\sigma-1)\) up to epsilon. Conversely
  for \(\sigma>1\) [Kane, Theorem 1 and §2.1](sources/kane-abc-restricted-radicals-2015.pdf#page=2)
  supplies the lower exponent \(\sigma-1\). His signed nonzero
  relation becomes a positive one by a global sign and permutation,
  carrying the exponents with their letters. Thus the matching lower
  bound here is for his signed count, or the union over allocations
  of exponents.
* The dependence on \(B\) is sharp even in \(X/2<c\le X\) for
  \(16\le B\le X^2\), \(F=1\) and large \(X\). If \(B\le X\)
  let \(D\) be the smallest power of two at least \(2X/B\).
  Then \(B/4<X/D\le B/2\). Take \(a=1,\ c=Dn\) with
  \(X/(2D)<n\le X/D\). There are \(\gg B\) such integers and
  \(L/c\le\operatorname{rad}(c)(c-1)/c<2n\le B\).
  For \(X\le B\le X^2\) take \(1\le a\le M=\max(1,\lfloor B/(2X)\rfloor)\)
  and \(X/2<c\le X\). Then \(a<c,\ L/c\le ab<B\).
  The noncoprime pairs number at most
  \(\sum_{2\le n\le M}(M/n)(X/(2n)+1)\), leaving
  \(\gg MX\gg B\) coprime pairs since \(\sum_{n\ge2}n^{-2}<1\).
  Taking \(B=(X/2)^{\lambda-1}\) proves the matching lower exponent
  for \(L<c^\lambda\) without a lattice theorem. Thus for every fixed
  \(1<\lambda\le3\), \(N_\lambda(X)=X^{\lambda-1+o(1)}\).
  No asymptotic constant or exact order up to constants is asserted.
* Take fixed fullness orders \(s_i\ge2\). For primitive terms
  \(q_i=u_i n_i>0\), \(n_i\) \(s_i\)-full and fixed positive integer
  coefficients \(u_i\), omit \(F=\operatorname{rad}(\prod u_i)\).
  If all \(q_i\le X\), nonemptiness implies \(F\le X^3\).
  Then \(L_F\le\prod n_i^{1/s_i}\le c^{\sum 1/s_i}\).
  The count is \(O_\epsilon(X^{\max(0,\sum 1/s_i-1)+\epsilon})\)
  uniformly in the coefficients, including signs after rearrangement.
  In particular the primitive cube-full count is subpower. The
  primitivity here is on the three terms. The estimate does not
  control arbitrary common multiples at the same rate.

For the square-full application write \(H=d^2w\) for the least
representative of a primitive triple and \(W\) for the product of
its squarefree cube factors. The [radical identity](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#the-tail-in-dimension-four)
gives \(L/w\le\sqrt{H/W}\). Each reduced point determines one least
representative. Thus (2) with \(F=1\) gives
\[
 \mathcal L_{>Z}(X)\ll_\epsilon X^\epsilon\sqrt{X/Z}
                    \qquad(1\le Z\le X).                       \tag{8}
\]
In the [balanced boxes](SQUAREFULL_TWO_FACTOR_TAIL.md#measured-occupancy-of-balanced-fibres)
with \(X=T^5,\ y_i\asymp T\) we have \(W\asymp X^{3/5}\), giving
\(O_\epsilon(X^{1/5+\epsilon})\) even without restricting the roots.
This is an upper bound. The numerical slope supplies no lower bound.
For primitive roots with maximum cube factor \(>V\), sum (8) at
\(X/b^3,V/b\) over the [multipliers](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#least-representatives-and-their-multipliers).
There are \(X^{o(1)}\) choices for \(f\mid d\) per least representative.
For \(V/b<1\) use (2) with \(B=\sqrt{X/b^3}\), which only decreases
the majorant. Thus for \(1\le V\le X^{1/3}\) the bound is
\(X^{o(1)}\sqrt{X/V}\sum_{b\le X^{1/3}}1/b\).
At \(V=X^{1/7}\) this recovers the \(3/7+\epsilon\) tail exponent
without a pointwise representation theorem. The
[tail transfer](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#theorem-on-square-full-triples)
then gives the same absolute vector error exponents \(3/7\) for
\(P,Q\) and unrestricted two-term error exponent \(7/16\), each
up to epsilon. One can even keep the dimension fixed.
For \(1\le Z\le X\), dimension three of (1) gives \(X^\epsilon (X/Z)^{3/4}\). Above
\(W=X^{3/7}\) this is \(O_\epsilon(X^{3/7+\epsilon})\).
Below the cutoff the [conic estimate](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#the-tail-in-dimension-four) costs at most
\(O_\epsilon(X^\epsilon(X^{3/7}+\sqrt{X/\max(1,Z)}))\)
for \(W>Z\). The extra \(X^{3/7}\) term also sums over multipliers
since \(\sum_b b^{-9/7}<\infty\). Thus the same final rates
already follow from the three-dimensional blowup and the conic bound.

## Comparison and scope

[McKinnon, Theorem 3.1](https://www.math.uwaterloo.ca/~dmckinno/Papers/Vojtabm.pdf#page=5)
uses proximity to the diagonal for repulsion on varieties of nonnegative
Kodaira dimension, with hypotheses on subvarieties of the square.
The unmarked projective line does not have that property. Here the
log canonical class of the marked line is positive, the truncated
prime count remains in (6), and interpolation handles the exceptional
set on a finite grid. This also explains the connection with
[Chey Loveday’s independent telescope and the product proof](ERDOS_943_RADICAL_AMPLIFICATION.md).
The telescope alone gives no diagonal height.

[Kane, Conjecture 2 and Theorems 1–2](sources/kane-abc-restricted-radicals-2015.pdf#page=1)
formulate the separate radical version of Mazur's question.
His upper bound includes an \(X^{1+\epsilon}\) term.
[Bernert, Browning, Lichtman and Teräväinen, §1](sources/bernert-browning-lichtman-teravainen-2410.12234v2.pdf#page=2)
discuss the total radical version and give different analytic
bounds. Our proof of the full exponent uses the geometric input in (5).
No priority claim or independent verification of that input is made.

## Local checks

At a finite prime the order of the diagonal ideal before blowing up
is the minimum order of the minors \(\Delta_{ij}=a_i c_j-a_j c_i\).
In a chart where a homogeneous coordinate is a unit for every row
this is the minimum order of the coordinate differences. If all rows
reduce to the same mark, choose the parameter vanishing there.
The first blowup divides the differences by the parameter of smallest
order. More explicitly, on the blowup chart selected by that
parameter, the pullback of the ideal of differences is generated
by its products with the differences of the normalized parameters.
The latter differences generate the strict diagonal ideal. Thus the product of prime powers of contact with \(E\) equals
\[
  \frac{\gcd_{i<j}|\Delta_{ij}|}
       {(\gcd_i a_i)(\gcd_i b_i)(\gcd_i c_i)}
\]
for a nonconstant tuple. This also follows from the pullback of the
diagonal ideal, which gains one factor of the corner divisor.
A prime dividing the denominator can still occur in the quotient.
Such overlaps are harmless in (6).

Run `python3 -B research/arithmetic/verify_abc_diagonal.py` at the
repository root with assertions enabled. The [checker](verify_abc_diagonal.py)
uses only integer arithmetic and the Python 3.12.3 standard library.
For each subset of 2, 3 or 4 distinct fractions of denominator at
most 10, it compares that quotient to a separate computation in a
local chart modulo \(p^{v+1}\) where \(v\) is the order of the minors'
gcd. In the internal run all 465, 4,495 and 31,465 checks agreed.
There were respectively 78, 67 and 46 subsets with a prime of
contact also in the marked support, and 238, 136 and 68 with a
fresh prime. For all 252,405 unordered distinct pairs through
denominator 48 the checker also tested the heights, support cover,
inverse map and valuation compensation in the
[two-coordinate proof](SQUAREFULL_TWO_FACTOR_TAIL.md#one-determinant-in-two-coordinates).
In 902 pairs \(G>\operatorname{rad}(G)^3\). These checks concern
the identities, not the height inequality or the asymptotic estimates.

The same run compared every unordered pair with \(z\le1/2\) and
denominators at most 20 for \(2\le n\le7\). Among 12,096 map
comparisons there were 251 with \(g\operatorname{rad}(TT')>TT'\).
The bound with \((\ell,\ell')\) always held, as did the lcm test
across the six choices. The 1,926 role-compatible comparisons all
had unit telescope content and full product height. For example
at \(n=2\), the map satisfies \(4c^3-27a^2b=(a-2b)^2(4a+b)\).
