# The two-factor problem for square-full triples

[Quadratic norm spacing](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#spacing-for-two-square-terms-and-a-varying-cube)
and [averaged amplification](ERDOS_943_RADICAL_AMPLIFICATION.md#charging-only-the-primes-that-occur)
reduce the two-factor problem to counting isolated solutions in
a restricted range. Comparing two transformed fractions further
[restricts the problem](#the-critical-window-for-two-factors) to
products of cube factors near the square root of the height.
**The power saving on this remaining family
is open.** There is an obstruction even to using all subfamilies
and all probability weights in the average. A construction below
locates the missing information in the additive equation at the
specified height.

Use only the two-coordinate case \(\mathrm V_2\) of the
[joint radical theorem](ERDOS_943_TRUNCATED_VOJTA.md#the-shared-radical-divisor-estimate)
among product inequalities. We retain the classical conic box
estimate and the quadratic 3-torsion mean. None of the pointwise
subpower estimates in unbounded dimension enter the reduction.

## The remaining family

Use [least representatives](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#least-representatives-and-their-multipliers)
of primitive triples \(q_1+q_2=q_3=w\). Write
\[
 q_i=d_i b_i^3 r_i^2,\quad y_i=d_i b_i,\quad d=d_1d_2d_3,\quad
 a_i=d^2q_i=x_i^2y_i^3,\quad x_i=(d/d_i)r_i.
\]
Here \(d_i\) collects the primes of valuation one in \(q_i\),
\(b_i\) those of odd valuation at least three. In particular
\(W=\prod y_i\) is squarefree. Put \(H=d^2w\le X\),
\(L=\operatorname{rad}(q_1q_2q_3)\), and for each permutation
\((i,j,k)\) set
\[
       I_k=y_i y_j d_k r_k,\qquad
       G_2(B)=\frac{(L/w)^2}{B}\quad (B\mid L).
\]
Fix \(0<\eta<1/200\). Let \(F_\eta(X)\) be the largest size of
a family of these least representatives satisfying the following tests.

1. \(W\ge X^{1/2-\eta}\) and all three \(I_k\ge X^{1/2-\eta}\).
2. Every \(B\mid L\) with \(B\le X^{1/2-\eta}\) has
   \(G_2(B)>X^{-\eta}\).
3. For any two different members,
   \[
        (L,L')\le X^\eta (L/w)(L'/w').                         \tag{1}
   \]

**Reduction.** For \(0<\rho<1/2\), \(X\ge2,\ Z>0\), the number
of least representatives with \(W>Z\) satisfies
\[
 \mathcal L_{>Z}(X)\ll_{\eta,\rho}
 X^{1/2-\eta+\rho}
 +\sqrt X\max(1,Z)^{-1/2+\rho}+ F_\eta(X).                       \tag{2}
\]
For each fixed \(\eta\) in this range, a power saving over
\(\sqrt X\) for \(F_\eta\) is equivalent under the stated inputs to
the [tail hypothesis](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#theorem-on-square-full-triples)
\(\mathrm T(v,\sigma)\) for some \(0<v<1/6,\ \sigma>0\).
All savings allow an arbitrary epsilon in the exponent.

The three tests already force
\[
 \begin{split}
 W &< X^{3/5+6\eta/5},\\
 y_k &\ge X^{-4\eta/5} W^{1/5} d_k^{4/5},\qquad
 y_k>W^2 X^{-1-2\eta}\quad(k=1,2,3).
 \end{split}                                                    \tag{3}
\]
In each dyadic box, in **all three orientations**, at most one
point occurs per fixed norm data, residual ideal, cube-root ideal
class and unit coset once \(X\) is large. Thus a better separation
between two points in the same part alone cannot finish the count.

## The three choices of norm

Partition \(y_i,d_i,r_i,q_i\) into dyadic intervals, each of
the form \([T,2T)\). On \(W\ge X^{1/2-\eta}\) every \(y_i y_j>1\),
since one cube factor alone is at most \(X^{1/3}\). Use (5) of the
[norm argument](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#spacing-for-two-square-terms-and-a-varying-cube)
with \(s=y_i,\ t=y_j\) and the remaining slot \(k\) carrying the
varying cube. Any signs from permuting the equation are allowed.
The ordering there was used only when summing. The two costs in
this box are
\[
 \#\mathrm{box}\ll_\varepsilon X^\varepsilon
 \left(I_k+\sqrt{a_k/W}\right)                                  \tag{4}
\]
using sizes at any point in a nonempty box. Indeed \(s,t\) cost
\(O_\varepsilon(X^\varepsilon st)\) including the sum of
\(h_3(\mathbb Q(\sqrt{\pm st}))\) by
[Davenport–Heilbronn, Theorem 2](sources/bst-2013-davenport-heilbronn.pdf#page=2).
There are divisor choices for \(d_i,d_j\) and \(O(d_k r_k)\)
choices for \(d_k,r_k\). The identity
\[
 I_k\frac{b_k}{b_i b_j\sqrt{y_i y_j}}
   =\frac{y_k r_k d_i d_j}{\sqrt{y_i y_j}}=\sqrt{a_k/W}           \tag{5}
\]
gives the second term. Since it is at most \(X^{1/4+\eta/2}\),
the union of boxes meeting \(I_k<X^{1/2-\eta}\) for any
\(k\) costs \(O_{\eta,\rho}(X^{1/2-\eta+\rho})\).

For a surviving box, (5) bounds
\(b_k/(b_i b_j\sqrt{y_i y_j})\) by \(O(X^{-1/4+3\eta/2})\).
Fix \(s,t,d_i,d_j,d_k,r_k\), both signs and the parity of \(b_k\).
Within one ideal and unit part the comparison element
\(\gamma=(l+j_0\sqrt D)/2\) of the norm proof would give
\[
 \frac{|\gamma-\bar\gamma|}{\sqrt{bb'}}
     \ge \frac{b_i b_j\sqrt{y_i y_j}}{6\sqrt{bb'}}
     \gg X^{1/4-3\eta/2}
\]
for different solutions, with \(b,b'\) the odd parts of the two
values of \(b_k\). In an imaginary field the left side is at most 2.
In a real field,
\[
   \left|\frac{\alpha}{\bar\alpha}\right|
        =\frac{(\sqrt{q_i}+\sqrt{q_j})^2}{q_k}.
\]
Thus two such absolute ratios in the box differ by a factor
at most 4, even under near cancellation. Since
\((\gamma/\bar\gamma)^3=(\alpha/\bar\alpha)/(\alpha'/\bar\alpha')\)
and \(N\gamma>0\), the left side is bounded here as well.
This proves isolation. The use of the \(q_i\)-intervals in the
real case avoids losing a logarithm to the full range of the unit.

To get the first lower bound on \(y_k\), note that
\[
 I_i\le\frac{\sqrt X\, W d_i}{y_i^{5/2}d_jd_k},\qquad
 I_i I_j\le\frac{X y_k^{5/2}}{\sqrt W\,d_k^2}.
\]
Apply test 1 to both factors. Retaining the \(d_i\) in this
calculation is necessary when the primitive triple needs a large
common square to make its entries square-full.

## The two-factor comparison

For each \(B\le X^{1/2-\eta}\), the
[shared-divisor estimate](ERDOS_943_TRUNCATED_VOJTA.md#the-shared-radical-divisor-estimate)
with \(m=2\) costs \(O_\eta(1)\) rows violating test 2 at that
\(B\). For any \(k\) put \(B_k=\operatorname{rad}(a_k)\mid L\).
As in the [four-factor reduction](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#the-tail-in-dimension-four),
\[
 B_k\le\sqrt{X/y_k},\qquad \frac{L}{wB_k}\le\sqrt{y_k/W},\qquad
 G_2(B_k)\le\frac{\sqrt{Xy_k}}{W}.
\]
The lower bound just proved gives \(y_k\ge X^{1/10-\eta}\),
so \(B_k\) is affordable in test 2. Hence \(y_k>W^2 X^{-1-2\eta}\).
Multiply over \(k\) to finish (3).

To impose test 3 we use the exceptional polynomial directly.
For a pair violating (1),
\[
       \operatorname{lcm}(L,L')<X^{-\eta}ww'.
\]
For \(X\) large this contradicts \(\mathrm V_2\) with tolerance
\(\eta/4\) unless the two distinct reduced fractions \(q_1/w,q'_1/w'\)
lie on its fixed polynomial. Remove the finitely many first
coordinates on which the polynomial vanishes identically in
the second. A reduced fraction determines the least representative.
In the remaining graph of violating pairs every vertex has bounded
degree by the univariate root bound. Greedy coloring partitions the
vertices into \(O_\eta(1)\) families satisfying (1). Bounded \(X\)
is absorbed by the constants.

The [conic box sum](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#the-tail-in-dimension-four)
on \(Z<W<X^{1/2-\eta}\) gives the first two terms of (2) without
any height inequality. Together with (4), the cost of test 2
and the coloring, this proves (2). If
\(F_\eta(X)\ll_\varepsilon X^{1/2-\lambda+\varepsilon}\)
with \(\lambda>0\), use the same multiplier sum with
\(V=X^{1/7}\), applying (2) at \(X/b^3,\ Z=V/b\).
The error series converges since
\(3(1/2-\min(\eta,\lambda))>1\), and the volume term gives
\(X^{3/7+O(\rho)}\) including the divisor allowance. This proves
\(\mathrm T(1/7,\min(\eta,\lambda))\). Conversely, suppose
\(\mathrm T(v,\sigma)\) holds. Every least representative has
primitive roots. Those with \(\max y_i>X^v\) are counted by the
tail. The rest have \(W\le X^{3v}\), so the conic estimate on
\(X^{1/2-\eta}\le W\le X^{3v}\) costs
\(O_\varepsilon(X^\varepsilon(X^{3v}+X^{1/4+\eta/2}))\).
Both exponents are below \(1/2\), giving the converse.

## One determinant in two coordinates

There is a way to count isolated points using only \(\mathrm V_2\).
Use the notation of (2) and put
\[
  z=q_1/w,\qquad J=\frac{\prod_i y_i r_i}{L}\in\mathbb N,\qquad
  \frac{LJ}{w}=\sqrt{\frac{H z(1-z)}{W}}.                        \tag{8}
\]
Indeed \(y_i r_i=d_i\sqrt{q_i/y_i}\). The integer \(J\) measures
the loss in bounding radicals by the available square and cube roots.

**Pair bound.** For \(1\le U\le X,\ Z>0,\ K\ge1,\ 0<u\le1/2\),
the number of least representatives with
\[
 H\le U,\qquad W\ge Z,\qquad J\ge K,\qquad
                   u\le\min(z,1-z)\le 2u
\]
is
\[
 \ll_\epsilon 1+ X^\epsilon\frac{U u^{2/3}}{Z K^{4/3}}.         \tag{9}
\]
In particular the full balanced range \(W\asymp X^{3/5}\) costs
\(O_\epsilon(X^{2/5+\epsilon})\), below the square-root threshold.
This uses neither a class-group mean nor a conjecture on random
occupancy. The sharper [geometric bound](ABC_RADICAL_COUNTING_BY_DIAGONAL_REPULSION.md#radical-exponents-and-powerful-numbers)
uses additional input.

**Proof.** Compare two distinct rows, using primes on symbols
to denote the second row. Set
\[
  \Delta=|q_1w'-q'_1w|=ww'|z-z'|,\quad
  g_i=(q_i,q_i'),\quad G=g_1g_2g_3,\quad
  M_{ik}=\max(q_iq'_k,q'_iq_k).
\]
For each denominator role \(k\) compare both remaining roles
\(i,j\) via
\[
       f_{ik}=\frac{q_i q'_k}{q'_i q_k},\qquad f_{jk}=\frac{q_j q'_k}{q'_j q_k}.
\]
All three absolute two-by-two minors equal \(\Delta\) by addition.
The gcd in \(f_{ik}\) is exactly \(g_i g_k\) by coprimality within
each row. The three \(g_i\) are pairwise coprime and each divides
\(\Delta\). The two reduced heights thus have product
\(M_{ik} M_{jk}/(G g_k)\). Every marked prime outside \(LL'\)
divides \(\Delta/G\). In particular the joint radical is at most
\[
             \frac{LL'}{\operatorname{rad}(G)}\,\frac{\Delta}{G}.
\]
The shared determinant is counted once. It is here that the
additive equation restores information lost in the original average.

The two new coordinates depend dominantly on \(z,z'\).
For \(k=3\) they are \(s=z/z'\) and \(t=(1-z)/(1-z')\),
with inverse \(z'=(1-t)/(s-t),\ z=sz'\). Changing the denominator
permutes the normalized ratios of the three letters and divides
by a new one, an invertible monomial change. Invert individual
coordinates as necessary to put them in \((0,1)\). This preserves
the heights and supports. All these finitely many pullbacks of
the exceptional polynomial are nonzero after clearing denominators.
Multiply them and the diagonal equation. Outside its zero set,
\(\mathrm V_2\) gives simultaneously
\[
  \frac{M_{ik} M_{jk}}{G g_k}
    \ll_\epsilon X^\epsilon \frac{LL'}{\operatorname{rad}(G)}
                           \frac{\Delta}{G},
\]
since each height is at most \(X^2\). Multiply over the three
choices of \(k\) and take a cube root. The product of the three
\(M_{ik}\) over unordered pairs is at least
\(\prod_i q_i q_i'=(ww')^3 z(1-z)z'(1-z')\). It follows that
\[
 |z-z'|\gg_\epsilon X^{-\epsilon}\frac{ww'}{LL'}
     [z(1-z)z'(1-z')]^{2/3}\frac{\operatorname{rad}(G)}{G^{1/3}} .
\]

It would be wrong simply to drop the last factor. In fact
\(G/\operatorname{rad}(G)^3\le JJ'\). At a prime of exponent
\(e\) in \(G\) both matching letters have valuation at least
\(e\). A valuation \(n\ge1\) contributes
\(\max(0,\lfloor n/2\rfloor-1)\) to the valuation of \(J\)
in its row. Twice this contribution at \(e\) is at least \(e-3\).
For instance two valuations five give equality at this prime.
Substituting (8) now yields
\[
 |z-z'|\gg_\epsilon X^{-\epsilon}
 \sqrt{\frac{WW'}{HH'}}(JJ')^{2/3}[z(1-z)z'(1-z')]^{1/6}.     \tag{10}
\]
On each half of the stated range this gives spacing
\(\gg_\epsilon X^{-\epsilon}(Z/U)K^{4/3}u^{1/3}\)
off the fixed polynomial. Any interval shorter than this contains
boundedly many fractions by interpolation on its Cartesian square.
The two intervals have length at most \(u\) each. This proves (9).

### The critical window for two factors

Together with the conic estimate below \(W=\sqrt X\), (9) gives
\(\mathcal L_{>0}(X)\ll_\epsilon X^{1/2+\epsilon}\) and hence
\(Q(X),A(X)\ll_\epsilon X^{1/2+\epsilon}\). Indeed dyadic intervals
of \(\min(z,1-z)\ge 1/X\) cost only logarithms. For \(Q\) sum over
the multipliers \(fb^3\) as in (2), and for \(A\) sum over common
squares. The first series converges and the second costs at most
a logarithm.

For fixed \(0<\eta<1/200\) restrict \(F_\eta\) further to
\[
 W<X^{1/2+2\eta},\qquad H>X^{1-2\eta},\qquad
 \min(z,1-z)>X^{-3\eta},\qquad J<X^{2\eta}.                    \tag{11}
\]
Write \(F_\eta^*\) for the corresponding maximum. The lower bound
\(W\ge X^{1/2-\eta}\) still holds. By (9), failures of the four
tests in (11) cost exponents at most \(1/2-2\eta,\ 1/2-\eta,\
1/2-\eta,\ 1/2-5\eta/3\), respectively, up to epsilon.
Thus (2) holds with \(F_\eta^*\) in place of \(F_\eta\) and so
does the equivalence with a power-saving tail. In particular
the nonadditive model (7) lies outside this remaining window.

This identifies the loss of this method. In dyadic ranges at
\(H\asymp X,\ W\asymp\sqrt X,\ z(1-z)\asymp1,\ J=1\),
the additive term in the conic sum costs \(W\) and the spacing
estimate costs \(X/W\). Both allow \(\sqrt X\) points. For
\(d=1,\ y_i\) of exponent \(1/6\) and squarefree roots \(r_i\)
of exponent \(1/4\) on disjoint supports, the projected counts
\(I_k\) have exponent \(7/12\), and the ratio \(L/w\) has exponent
\(1/4\). Even charging a divisor just below the affordable limit
cannot give a strict saving at these sizes. This is a calculation
of the bounds, without asserting a family of solutions. A saving
in (11) from \(\mathrm V_2\) alone remains open. The
[diagonal blowup](ABC_RADICAL_COUNTING_BY_DIAGONAL_REPULSION.md#the-counting-estimate)
in dimension three has exponent \(3/2\) on the relative radical
budget, enough to cross this threshold.

## Why reweighting cannot supply the missing saving

For any probabilities \(\pi_z\) on a family passing test 3 put
\(f_p=\sum_{z:p\mid L_z}\pi_z\) and
\(\ell_z=\log_X(L_z/w_z)\). Then
\[
 \sum_p f_p^2\log_X p - 2\sum_z\pi_z\ell_z
   \le \eta + 2\sum_z\pi_z^2.                                  \tag{6}
\]
Indeed the left side is the expectation, on two independent
draws, of \(\log_X(L_z,L_{z'})-\ell_z-\ell_{z'}\), where the
parentheses denote gcd. Off the diagonal use (1), and on the
diagonal use \(\log_X(w_z^2/L_z)\le2\). This is exactly the
quantity in the [two-coordinate average](ERDOS_943_RADICAL_AMPLIFICATION.md#charging-only-the-primes-that-occur),
up to the factor two. For weights with a large atom, that same
atom can charge the exceptional diagonal. For diffuse weights
the diagonal term is negligible. The tolerance \(\eta\) can be
taken arbitrarily small in the reduction. In particular every
subpool still has the same obstruction. This calculation concerns
the original marked fractions. It says nothing about a new use
of the equation to produce different fractions.

## A family that passes the size and overlap tests

The obstruction persists above \(X^{1/2}\) even with local
conditions. The following **integer labels do not solve the
additive equation**. They demonstrate the limitation of the
listed inequalities. In particular the norm cardinality bounds
can hold with every projected fibre a singleton. No claim is
made that the prescribed labels give the norm identities.

Put \(\theta=1/80\). For every sufficiently large \(X\) and
any one prescribed integer \(1\le M\le X^\theta\), we construct
\[
                \gg X^{21/40}/(\log X)^3                       \tag{7}
\]
rows with the following properties.

* Each consists of six distinct primes \(p_1<p_2<p_3<r_1<r_2<r_3\)
  of size \(\asymp X^{1/5}\), with
  \(q_1=p_1^3r_1^2,\ q_2=p_2^3r_2^2,\ q_3=2p_3^3r_3^2\).
  The terms are pairwise coprime. Form the usual data from the
  factorization, so \(d_3=d=2,\ d_1=d_2=1,\ H=4q_3\le X\).
  The sums agree modulo \(M\), and
  \(0<q_3-q_1-q_2\ll X^{1-\theta}\).
* For any fixed \(\eta\) as above they obey tests 1–3,
  and any three of the six primes, even without their roles,
  specify at most one row.
* Each row admits a primitive exact equation
  \(q_1m_1^2+q_2m_2^2=q_3m_3^2\) with positive integers \(m_i\)
  coprime to \(2\prod p_j r_j\). But every such solution has
  \(\max m_i\gg X^{\theta/2}\). Thus even the existence of exact
  solutions after adjoining new squares does not enforce the
  height needed here.

**Construction.** Use primes \(17\bmod 24\) in
\([X^{1/5}/4,X^{1/5}/2]\). The
[fixed-modulus prime number theorem, Theorem 2.1](../foundations/extended-geometry/sources/soprounov_pnt_arithmetic_progressions.pdf#page=1)
gives \(\gg X^{1/5}/\log X\) choices. Split the interval into
\(\lceil X^\theta\rceil\) equal pieces and split by residue modulo
\(M\). One cell contains
\(N\gg X^{1/5-2\theta}/\log X\) primes. This uses no distribution
theorem with growing modulus.

Color each pair by its Legendre symbol, symmetric by reciprocity.
There are \(\gg N^6\) monochromatic six-sets. Indeed every
252-set contains one, by the elementary Ramsey recursion
\(R(s,t)\le R(s-1,t)+R(s,t-1)\) obtained by splitting the neighbors
of one vertex by color, with \(R(1,t)=R(s,1)=1\).
Double count the containing 252-sets. Greedily select a six-set
and discard all those meeting it in at least three primes.
Each selection removes \(O(N^3)\) candidates. This gives
\(\gg N^3\) rows and proves (7).

The order forces \(q_3>2\max(q_1,q_2)\). The common interval
and residue give the asserted real and modular errors.
We have \(W\asymp I_i\asymp X^{3/5}\),
\(L/w\asymp X^{1/5}\) with \(w=q_3\).
A divisor of \(L\) costing at most \(X^{1/2-\eta}\) uses at most
two large primes, so it is \(O(X^{2/5})\), just at the comparison
threshold. Two different rows also share at most two large primes.
This gives tests 1–3. In fact (1) holds with a constant in place
of \(X^\eta\), so the \(\eta\) term of (6) becomes \(O(1/\log X)\).
Fixing \(y_i,y_j,r_k\) in any orientation fixes three large primes.
Thus there is no packing of multiple solutions **inside** a norm
fibre to exploit in this example.

**Solubility and height.** The conic in the \(m_i\) is rationally
equivalent by diagonal scaling to the form with coefficients
\(p_1,p_2,-2p_3\). These are squarefree, pairwise coprime and
of mixed signs. At each odd coefficient prime the negative
product of the other coefficients is a square modulo that prime.
Indeed \(-1,2\) are squares there and the two Legendre symbols
agree. The condition at 2 is automatic. Apply
[Legendre's theorem, Pollack, Theorem 4.11, p. 135](https://www.pollack-math.net/NABDofficial.pdf#page=148).

There are local points with all \(m_i\) units at each of the
six primes. At such a prime the two other terms cancel for
suitable unit residues by the same symbol calculation. Set
the remaining variable to one and lift at a nonzero derivative.
At 2 take \(m_i=(r_i\sqrt{p_i^3})^{-1}\), since \(p_i\equiv1\bmod8\).
A smooth conic with a rational point is parametrized by the
lines through that point. On this projective parameter line
simultaneous approximation in finitely many local open sets
follows by the Chinese remainder theorem after choosing finite
coordinates and clearing denominators. Thus a primitive integral
representative has all coordinates units at the indicated primes.
Take absolute values. At other primes primitivity precludes a
common prime of any two terms by the equation.

Finally \(q_1,q_2,q_3/2\) differ by relative \(O(X^{-\theta})\).
Since \(q_3/2\) is strictly largest, every lift satisfies
\[
  1\le m_1^2+m_2^2-2m_3^2
       \ll X^{-\theta}\max_i m_i^2.
\]
In particular its height is \(\gg X^{1+\theta}\). The missing
step is to bound the number of **occupied** projected fibres at
height \(X\), using the equation with its actual roots. Neither
solubility at unrestricted height nor separation within each
fibre provides that estimate.

## Exact controls

Run the [checker](verify_squarefull_norm_spacing.py) from the root with
`python3 -B research/arithmetic/verify_squarefull_norm_spacing.py`
and assertions enabled. The internal run used Python 3.12.3 and
PARI/GP 2.15.4 via `gp -q -f`. All inputs are in the file.

For the norm tests, take coprime squarefree \(s,t\le8,\ st>1\)
and also \((1,23),(1,229)\), all \(d_1\mid s,d_2\mid t\),
\(r_1,r_2\le60\), and both signs. Filter for primitive data with
\(d_3\in\{1,2,3,5,6,7\},\ r_3\le6,\ b_3\le300\). Add the four
explicit examples at \(D=\pm5\) from the norm argument. There
were 569 samples in 378 batches over 28 fields. The program
checks the ideal factorization, uses `bnfcertify` on each class and
unit calculation at field level, and compares the predicted
partition against exact roots of \(x^3-\alpha/\alpha'\) in the
field. For every root it tests the integral comparison ideal,
norm, coefficient identity and divisibility. It checks the
algebraic distance identity in both signatures without using
floating-point angles.

* 136 selected ideals were nonprincipal. There were 24 even
  \(b_3\), 47 overlaps of the odd part with \(r_3\), and 177
  negative norms.
* Among pairs with matching fixed data and residual ideal, 6
  failed the class test, 91 more failed the unit test and the
  remaining 63 imaginary and 32 real pairs had cube roots.
  In 16 pairs all three roots lay in the field. There were
  58 comparisons with odd \(j\) and 14 with nontrivial
  \(b_1b_2/(b_1b_2,3)\).
* Deliberately omitting the class test, omitting the unit test,
  demanding divisibility also by 3, or forbidding odd \(j\)
  each triggered an exact check failure.

For the packing control, the 104 primes \(17\bmod24\) in
\([100000,110000]\) gave 129,716 monochromatic six-sets and 759
greedily retained rows. The checker verifies the symbol conditions,
additive congruence modulo 24, strict real mismatch, uniqueness
of the three-prime projections and the pair-frequency identity.
These are finite controls. They do not prove the uniform estimates,
the class-group mean, or a bound on actual occupied fibres.

## Measured occupancy of balanced fibres

The [scan](squarefull_balanced_scan.cpp) counts **actual additive**
least representatives at \(X=T^5\) with all three \(y_i\) and
all three reduced roots \(r_i\) in \((T/h,T]\). It includes
\(d>1\), without imposing tests 1–3 beforehand. The main window
uses \(h=8\). The narrower windows use \(h=4,2\). These are boxes
at eleven scales, not an enumeration of all heights and shapes.

A candidate in orientation \(k\) specifies
\((y_i,y_j,d_i,d_j,d_k,r_k)\) with the other two slots in index
order. For each fixed ordered \(d_1,d_2,d_3\) take the separate
projections of the three allowed single-term lists below, and
require \(y_i,y_j,r_k\) pairwise coprime. This denominator counts
potential data before testing simultaneous completion. It does
not count separate choices of ideal class, unit, parity or dyadic
subinterval. **Every occupied candidate occurred once** in each
orientation and window, even after dropping \(d_i,d_j\) from
the key. The two summand orders are counted separately.

| \(T\) | Occupied | Candidates | Occupied with \(d=1\) | Test 1 at \(\eta=1/250\) | Possible test 1 at own height |
|---:|---:|---:|---:|---:|---:|
| 32 | 14 | 23,844 | 0 | 0 | 0 |
| 48 | 18 | 89,852 | 4 | 0 | 4 |
| 64 | 16 | 215,300 | 2 | 0 | 2 |
| 96 | 32 | 872,166 | 10 | 2 | 10 |
| 128 | 50 | 2,066,146 | 14 | 0 | 20 |
| 192 | 62 | 6,989,312 | 22 | 6 | 36 |
| 256 | 84 | 17,536,688 | 20 | 6 | 34 |
| 384 | 118 | 59,215,740 | 30 | 20 | 82 |
| 512 | 154 | 147,524,508 | 32 | 36 | 110 |
| 768 | 280 | 497,010,528 | 54 | 70 | 202 |
| 1024 | 428 | 1,188,830,734 | 98 | 166 | 334 |

The overlapping windows contain 482 different triples up to
interchange of the summands. In the same scale order, \(h=4\)
gave \(0,2,0,6,8,4,2,12,14,30,38\) ordered solutions. The strict
dyadic box \(h=2\) was empty throughout. At \(T=1024\) the
\(h=8\) occupied fraction is about \(3.60\cdot10^{-7}\).
The appropriate growth check uses the count itself. Between
\(T=128\) and \(1024\) it grew by a factor \(428/50=8.56\)
against \(8^{5/2}\simeq181\) for the square-root benchmark.
The corresponding log slope in \(X\) is about \(0.207\), rising
to \(0.295\) on the last doubling. Both are below \(1/2\), the
threshold for a saving of more than \(1/10\) from \(X^{3/5}\).
The variation and empty narrow boxes preclude a stable exponent
inference.

**None passed both tests 1 and 2, even allowing any height
cutoff and admissible tolerance.** Put \(m=\min(W,I_1,I_2,I_3)\).
The last column counts rows with \(m^{200}\ge H^{99}\), necessary
for test 1 at any \(X'\ge H\) and \(0<\eta<1/200\).
For these rows the checker takes the largest \(B\mid L\) with
\(B^{200}\le H^{99}\). It is affordable at every such cutoff.
If test 1 holds then \((X')^\eta\le m^{1/99}\). Exact integer
comparison on every candidate in the last column gave
\[
  (X')^\eta G_2(B)\le m^{1/99} L^2/(w^2B)<7/20.
\]
Thus test 2 fails before any comparison between rows. These
data measure the unfiltered saving but give no nonempty sample
of the remaining family in (2). The numerical check is not a
proof of a uniform bound or evidence that the family is empty
at all scales.

### Reproducing the scan

Run `python3 -B research/arithmetic/verify_squarefull_occupancy.py`
from the repository root with assertions enabled. The
[driver](verify_squarefull_occupancy.py) uses the standard library,
GCC and OpenMP. The internal run used Python 3.12.3, GCC 13.3.0
and ten threads. The C++ scanner uses signed 64-bit integers for
terms and unsigned wraparound only for its lookup filter. The
driver uses unbounded integers for the power comparisons.

For each slot put \(e=d_i,\ f=d/e\). Enumerate squarefree
\(y\) divisible by \(e\), with \((y,f)=1\), and \(r\) coprime
to \(d\), in the indicated intervals. The height constraint is
\(f^2y^3r^2\le X\), and the list contains \(q=y^3r^2/e^2\).
Consequently \(f^2\le X/(T/h+1)^5\). Each \(e\) divides another
slot's \(f\), and \(d^2\) is the product of the three \(f\)'s.
These give finite exhaustive loops on the squarefree \(d\) and
its ordered allocations, up to summand order. The scanner joins
two lists by addition or subtraction, searches the third by
exact equality after a bit filter and checks coprimality. These
conditions recover precisely the least representatives in the
box. The driver counts the candidate keys separately with bit
intersections. At \(T=32,48\) it also builds the square-full
entries \(x^2y^3\) directly, adds them and recovers the reduced
data from the common square. Both complete solution sets agreed.
