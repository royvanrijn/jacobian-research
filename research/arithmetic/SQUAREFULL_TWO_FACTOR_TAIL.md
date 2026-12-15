# The two-factor problem for square-full triples

[Quadratic norm spacing](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#spacing-for-two-square-terms-and-a-varying-cube)
and [averaged amplification](ERDOS_943_RADICAL_AMPLIFICATION.md#charging-only-the-primes-that-occur)
reduce the two-factor problem to counting isolated solutions in
a restricted range. Comparing two transformed fractions further
[restricts the problem](#the-critical-window-for-two-factors) to
products of cube factors near the square root of the height.
[Keeping prime powers in the determinant](#charging-the-radical-of-the-remaining-determinant)
forces dense sets of replacements in all three orientations with
almost all of each normalized short gap supported on new primes.
The [crossed sum estimate](#a-crossed-sum-from-two-fractions)
counts three linked sums and excludes extra triangles from the
remaining family after thinning.
[Reconstruction modulo a cube](#reconstruction-from-an-incomplete-list-of-cube-factors)
bounds the common square and the
[change of marks](#two-lines-with-different-rational-marks)
extends this exclusion to every pair of rows, even with
different targets. Any prescribed fixed nonsingular bilinear
form must then carry at least \(X^{1/4-o(1)}\) in new primes
of valuation one on every distinct pair.
The [test for a square quotient](#detecting-the-square-left-by-reconstruction)
reduces the tail to one signed sum over characters whose conductors
retain a large product of prime cubes. The
[Fourier identity](#fourier-self-duality-of-the-last-digit)
shows why termwise absolute completion still costs a full
direction per occupied tuple at a prime cube.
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

### Charging the radical of the remaining determinant

There is a stronger pair test under \(\mathrm V_2\). It applies to
**arbitrary positive primitive triples** with denominators at most
\(X\). Keep the notation \(g_i,G,\Delta\)
of the proof of (9) in this file, computed on the original rows. Put
\[
   E=\Delta/G,\qquad
   R(D)=\prod_{\substack{p\mid D\\p\nmid LL'}}p,\qquad
   K(D)=D/R(D)\quad(D\ge1).
\]
Here \(R,K\) depend on the pair. For \(z,z'\) in the same half and
\(u\le\min(z,1-z),\min(z',1-z')\le 2u\), off a fixed exceptional
polynomial depending only on \(\epsilon>0\),
\[
 \boxed{\quad \frac{|z-z'|}{u}
     \gg_\epsilon X^{-\epsilon}
             \frac{ww'}{\operatorname{lcm}(L,L')}\,K(E) .\quad}     \tag{12}
\]
In particular the full cost of every residual power of an old prime
survives. At a new prime only the first copy is free.

We give the extra argument needed after the
[moving double root proof](ABC_RADICAL_COUNTING_BY_DIAGONAL_REPULSION.md#the-surface-estimate-using-only-rational-fractions).
Reflect both rows if necessary and write \(z=a/c,\ b=c-a,\ c=w\).
Use its maps \(\phi_n\), \(2\le n\le M+1\), and its primitive letters
\(A+B_0=C\) and \(T\). Write
\[
 D_n=|AC'-A'C|,\quad
 g_n=(B_0,B'_0),\quad G_n=(A,A')g_n(C,C'),\quad
 E_n=D_n/G_n,\quad h_n=(\Delta,g_n).
\]
The radical of the two ratios there is bounded by
\(\ll_n\operatorname{lcm}(L,L')\operatorname{rad}(TT')R(E_n)\).
Indeed any prime outside the indicated old and auxiliary supports
and the fixed constants must come from the determinant after division
by \(G_n\). Thus (9) of that proof holds with the right side divided
by \(K(E_n)\). Its last fraction is
\(O_n((|a-nb|,|a'-nb'|))=O_n(h_n)\), since this gcd divides
\(\Delta\) and divides both unreduced middle letters, whose contents
are bounded.

We claim that \(E\mid C_n g_n E_n\) for a fixed positive integer
\(C_n\). For clarity, before removing contents use letters
\((a^n b,c^{n+1})\) in the determinant. With
\(a_0=(a,a'), b_0=(b,b'), c_0=(c,c')\), we have
\[
 E\,a_0^n b_0 c_0^{n+1}\mid
               a^n b(c')^{n+1}-(a')^n b'c^{n+1}.
\]
In fact divide \(a,a'\) by \(a_0\), \(b,b'\) by \(b_0\), and
\(c,c'\) by \(c_0\). The two cross differences of the divided
letters against the divided denominators equal up to sign
\(\Delta/(a_0 c_0)\) and \(\Delta/(b_0 c_0)\), both multiples
of \(E\). Take the first congruence to the \(n\)-th power and
multiply by the second. Restoring the fixed coefficients and
removing contents costs bounded factors, and
\((A,A')(C,C')\mid (n+1)^{n+1}n^n a_0^n b_0 c_0^{n+1}\)
by coprimality within rows. This proves the claim. Hence
\(E/(E,E_n)\le C_n h_n\), and
\[
             K(E)\le C_n h_n K(E_n)
\]
by monotonicity under divisibility, with the original supports
used in both functions.

It remains to make \(h_n\) small. Controlling only the common
double root would miss the other roots. Any **three** of the
homogeneous forms
\[
        n^n c^{n+1}-(n+1)^{n+1} a^n(c-a)
\]
have no common projective zero over \(\mathbb C\). There is none
at infinity or at 0 or 1. At any other common zero \(t=a/c\)
the affine function \(x\log|t|+\log|1-t|\) would equal
\(x\log x-(x+1)\log(x+1)\) at three positive integers, impossible
since the latter has second derivative \(1/(x(x+1))>0\).
On both affine charts the univariate gcd is therefore 1. Clearing
denominators in Bézout identities and homogenizing bounds the gcd
of the three values at coprime \(a,c\) by a constant. In particular
the gcd of any three \(h_n\)'s is bounded. All \(h_n\mid\Delta\),
so
\[
 \prod_n h_n\le \Delta^2\prod_{i<j<k}(h_i,h_j,h_k)\ll_M X^4 .
\]
At each prime the two largest orders cost at most twice its order
in \(\Delta\), and every further order is paid by a triple with
those two. Choose \(n\) with \(h_n\ll_M X^{4/M}\). Combining the
two losses \(h_n\) with the height tolerance, choosing \(8/M\)
and then the tolerance sufficiently small, proves (12).
All the exceptional pullbacks are the same dominant maps as
in the linked proof, with a finite product taken before selection.
No moving exceptional degree is needed at a fixed tolerance.

### Simultaneous replacements at the critical scale

Here is a necessary configuration for failure of every power saving
in (11). It involves actual differences at the original height.
The \(o(1)\)'s below are uniform along one sequence \(X\to\infty\).
A size \(X^{o(1)}\) in a two-sided estimate allows a subpower
loss in either direction.

If no \(\mathrm T(v,\sigma)\) holds, there are families of
\(X^{1/2+o(1)}\) distinct least representatives, with
\[
   y_k=X^{\beta_k+o(1)},\quad d_k=X^{\lambda_k+o(1)},\quad
   \sum_k\beta_k=1/2,\quad \beta_k\ge 1/10+4\lambda_k/5,\quad
   H=X^{1+o(1)},\quad z(1-z)=X^{o(1)},\quad J=X^{o(1)}.          \tag{13}
\]
In each orientation \(k\) put \(F_k=d_i d_j\) and fix as vertex
the full entry \(a_k\) and the ordered \(d_1,d_2,d_3\). All of
the following properties hold **in the same family**.

* There are \(X^{1/2-\beta_k/2+o(1)}\) occupied vertices of type
  \(k\), each with \(X^{\beta_k/2+o(1)}\) rows. Thus the relevant
  multiplicities grow by a fixed power in every orientation.
* Each row belongs to a group of unboundedly many rows at its
  vertex. For any two different members put
  \[
       m=\frac{|q_i-q'_i|}{F_k}=\frac{|q_j-q'_j|}{F_k},
               \qquad S_k=\frac{w}{F_k\sqrt{y_k}} .
  \]
  Then \(m\) is a positive integer and
  \[
       m=S_k X^{o(1)},\qquad R(m)=S_k X^{o(1)},\qquad
       \frac{(L,L')}{\operatorname{rad}(a_k)}=X^{o(1)}.          \tag{14}
  \]
  Equivalently the full gap is \(d^2 F_k m\), with the forced
  common factors stripped before testing its radical.
* Each row also belongs to an unbounded group, without fixing
  a vertex, in which every distinct pair satisfies
  \[
      |z-z'|=X^{-1/2+o(1)},\qquad
      (L,L')=X^{o(1)},\qquad R(\Delta)=ww' X^{-1/2+o(1)}.       \tag{15}
  \]

**Proof.** By (2) and (11) choose tolerances tending to zero and
arbitrarily large heights with cardinality at least \(X^{1/2-o(1)}\).
For each fixed tolerance first restrict to one half, a dyadic
interval for the distance to the nearest mark and dyadic boxes
for the variables. Avoid the exceptional polynomial of (12) on
every distinct pair by the bounded-degree coloring used for (1).
The losses are subpower by taking the height sufficiently large
at each step, including for the constants in (12). Take a convergent
subsequence of exponents. Equations (3), (9), (11) give (13) and
the upper count. In particular \(q_k,w=X^{1+o(1)}/d^2\). In this
family (8) and (12) give on every distinct pair
\[
  |z-z'|\ge X^{-1/2-o(1)}(L,L')K(E).                            \tag{16}
\]

At a vertex, \(t=q_k\) is fixed. Every prime of
\(\operatorname{rad}(a_k)\) is common to both supports, and
\[
   \operatorname{rad}(a_k)= F_k\operatorname{rad}(q_k)
           = X^{1/2-\beta_k/2+o(1)}.
\]
Indeed \(F_k\) is coprime to \(q_k\), and
\(F_k y_k r_k=\sqrt{a_k/y_k}\) with the radical loss at most \(J\).
Consequently (16) gives at most \(X^{\beta_k/2+o(1)}\) rows per
vertex. The number of possible vertices is at most
\(X^{1/2-\beta_k/2+o(1)}\) by summing
\(\sqrt X/y_k^{3/2}\) over the dyadic range of \(y_k\), since
\(d^2\mid a_k\) leaves only divisor choices.

For simultaneous lower bounds, subdivide the \(z\)-interval
\((0,1)\) at each vertex into bins of length at most
\(X^{-\beta_k/2+\theta}\), using equal subdivisions rounded up
in number. Make one further partition globally with length at
most \(X^{-1/2+\theta}\). Here \(\theta>0\) tends to zero slowly
enough to dominate all the preceding exponent errors, with
\(X^\theta\to\infty\). Each of the four partitions has at most
\(X^{1/2-\theta+o(\theta)}\) cells. Repeatedly delete all rows
of any nonempty cell with fewer than \(X^{\theta/3}\) remaining
rows, and do the same for any vertex with fewer than
\(X^{\beta_k/2-\theta}\) rows. Each cell or vertex is charged at
most once, so the total deleted is \(o(\#\mathrm{family})\).
This gives the first assertion and the groups for the other two.

In a surviving vertex bin, (16) now gives
\[
     |z-z'|=X^{-\beta_k/2+o(1)},\quad
     (L,L')/\operatorname{rad}(a_k)=X^{o(1)},\quad K(E)=X^{o(1)}.
\]
Both \(d_i,d_j\) divide the common absolute difference and are
coprime. Also \(\Delta=t|q_i-q'_i|\) in every orientation.
It follows that \(m=ww'|z-z'|/(t F_k)=S_k X^{o(1)}\).
Write \(g_l=(q_l,q'_l)\). Then
\(E=m/(g_i g_j/F_k)\). The radical of \(g_i g_j/F_k\)
is at most \((L,L')/\operatorname{rad}(a_k)\), because the
valuation-one primes were removed exactly and the other letters
are coprime to \(t\). Moreover
\(g_i g_j/F_k\le\operatorname{rad}(g_i g_j/F_k)^3 JJ'\)
by the valuation check following (9). Thus \(m/E=X^{o(1)}\),
proving (14). In a global bin (16) gives the spacing, the common
support bound and \(K(E)=X^{o(1)}\) directly. Now
\(G\le(L,L')^3 JJ'\), proving (15).

The restriction is stable under taking smaller groups. For example,
if in one orientation every vertex bin of width
\(X^{-\beta_k/2+\theta}\) requires some pair with
\(m/R(m)>X^{c}\) in every sufficiently large subset for a fixed
\(c>0\), it cannot support the groups above as \(\theta\to0\).
The missing step is to force such a violation, or otherwise rule
out simultaneous occupancy. Simply summing the vertex estimates
multiplies \(X^{1/2-\beta_k/2}\) by \(X^{\beta_k/2}\) in each
orientation and recovers the same square root. No density of
prime factors of differences has been assumed.

The gap test alone permits long arithmetic progressions. In the
balanced model with \(d=1,\ \beta_k=1/6\), take a prime \(P\),
\(X=P^{12/11}\), and \(\lfloor P^{1/11}\rfloor\) consecutive
multiples of \(P\). For any pair the difference \(m=jP\) has
\(R(m)\ge P=X^{11/12}\) against any prescribed old supports
avoiding \(P\), so \(m/R(m)\le j\) at every distance. The set
has size \(X^{1/12+o(1)}\) within an interval of length \(X\).
This example concerns a list of positions only. It supplies neither
square-full entries nor the other two orientations. Ruling out
(14) requires information about which positions can occur.

### Arithmetic progressions of possible replacements

For the **actual groups** of (14), a progression of at most
\(X^{1/100}\) positions contains only \(O(1)\) of the values
of \(q_i\), for either varying letter \(i\). The step is arbitrary.
The same is true of the full entries, since the scale is fixed.
Thus even a progression much longer than the guaranteed group
cannot explain that group. We use only \(\mathrm V_2\) here.

Set \(\lambda=\sum_l\lambda_l\). From (13),
\(\lambda\le1/4\) and \(\beta_i-\lambda_i\ge1/20\).
The positive integers \(v=q_i/d_i\) have sizes and radicals
\[
  v=X^{h+o(1)},\qquad h=1-2\lambda-\lambda_i\ge1/4,\qquad
  \operatorname{rad}(v)\le X^{(h-\beta_i+\lambda_i)/2+o(1)}.
\]
Use \(v=b_i^3 r_i^2\) for the last bound. Two distinct such
integers in the group have gcd \(X^{o(1)}\) by the bound on
\(g_i g_j/F_k\) in the proof of (14).

Use the [two endpoint construction](ERDOS_943_RADICAL_AMPLIFICATION.md#only-one-input-bounded)
on the values \(v\) in the progression. Take the extreme occupied
indices as \(0,D\) after translation, \(D\le X^\theta\),
\(\theta=1/100\). For each interior occupied index \(j\) use
\[
       z_j=\frac{(D-j)v_0}{D v_j},\qquad
       1-z_j=\frac{j v_D}{D v_j}.
\]
These fractions are distinct by their odds. Their reduced heights
are at least \(X^{h-\theta-o(1)}\), since the gcd of numerator
and denominator is at most \(D(D-j)(v_0,v_j)\).
For two interior indices, possibly equal, their joint radical
is bounded by the product of the radicals of at most four values
and the five index factors. It is at most
\[
       X^{2h-2(\beta_i-\lambda_i)+5\theta+o(1)} .
\]
This is strictly below the height product even with a small fixed
tolerance, since \(7\theta<2(\beta_i-\lambda_i)\). The full
Cartesian square therefore lies on one fixed nonzero polynomial
and interpolation bounds its side. With only the general square-full
radical exponent \(1/2\) the margin disappears. Here the residual
cube factors give the strict inequality. An unbounded group still
need not contain many points of any one such progression.


There is an important dependency check on one tempting shortcut.
The four variables \(t,u_1,u_2,u_3\) for representations with a
common target and forms \(t,u_j,t-u_j\) give the homogeneous
chart of **three** marked ratios \(u_j/t\). Indeed in OpenAI's
[derivation of the joint bound](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/JointRadicalBound.lean#L205-L225)
the frame has index set \(\mathrm{Option}(\iota)\) and the forms
have index set \(\mathrm{Option}(\iota\times\mathrm{Bool})\).
For three indices these are exactly four and seven. Importing
that linear forms inequality would restore the three-coordinate
input at this step.

### A crossed sum from two fractions

Suppose
\[
   U+B=T=V+C,\qquad F=U+V,\qquad
   (U,T)=(V,T)=(U,V)=1,                                         \tag{17}
\]
with positive integers \(U,B,V,C,T\) and \(T\le X\).
This combines the first summand of one representation with the
second summand of the other, when the two ordered pairs are
\((U,B),(C,V)\). Write
\[
 \mathcal R=\operatorname{rad}(TUBVC),\qquad
 R_0(N)=\prod_{\substack{p\mid N\\p\nmid\mathcal R}}p .
\]
Under \(\mathrm V_2\), for each \(\epsilon>0\), outside one fixed
proper algebraic set in \((U/T,V/T)\),
\[
                \mathcal R R_0(F)
           \gg_\epsilon X^{-\epsilon} T^2 F.                    \tag{18}
\]
There is no lower bound on the sizes of the individual summands.
In particular, small \(F/T\) makes the test against six square-full
entries stronger.

The two fractions to compare are
\[
                  s=\frac{T^2}{V^2},\qquad r=\frac{TF}{BV}.
\]
The two new differences factor through the *same* sum,
\[
                 T^2-V^2=C(T+V),\qquad TF-BV=U(T+V).
\]
The first fraction is reduced. In the second the content is
\(g=(B,F)\), since \((T,BV)=(F,V)=1\). Also \(g\mid T+V\).
The height product is \(T^3 F/g\) and the joint radical divides
\[
            \mathcal R R_0(F)\,(T+V)/g .
\]
Indeed every prime outside the six letters must divide the
second reduced difference if it divides the first difference,
as \(g\) is supported on the six letters. Equivalently, every
prime of \(T+V\) removed by dividing by \(g\) is already paid.
This cancellation is needed even for primitive representations.

For \(x=U/T,\ y=V/T\), we have \(s=1/y^2\) and
\(r=(x+y)/(y(1-x))\), with \(x=y(r-1)/(ry+1)\). Hence the map
is dominant. Invert both fractions to enter \((0,1)\). Their
heights are \(O(X^2)\), so the pulled-back product bound with
sufficiently small tolerance proves (18) by \(T+V\le 2T\).
In the other orientation one could square \(U/V\), but that
would spend the height of the smaller summands when both are
short.

### A square-root count for three linked sums

Under \(\mathrm V_2\), the number of ordered configurations (17)
with **all six letters square-full** is
\[
                         O_\epsilon(X^{1/2+\epsilon}).          \tag{19}
\]
This includes the diagonal \((U,B)=(C,V)\) when applicable.
The full unbounded-dimension pointwise estimate would bound even
the number of pairs before testing the crossed sum. Here the
sixth letter is essential to the argument. For a nondiagonal
example, all three sums
\[
  2209+41472=43681=36481+7200,\qquad 2209+7200=9409
\]
are primitive. Here \(41472=2\cdot144^2\) and
\(7200=2\cdot60^2\) are square-full, and the other four
entries are squares. The diagonal already supplies
\(\gg\sqrt X\) configurations from primitive Pythagorean
triples. Indeed take coprime \(m>n>0\) of opposite parity with
\(m^2+n^2\le\sqrt X\), and square the three Pythagorean entries.
For a direct lower bound use \(m\) even in \((R,2R]\), \(n\)
odd in \((0,R]\), \(R=\lfloor X^{1/4}/3\rfloor\).
Of the \(R^2/4+O(R)\) choices the ones with a common odd divisor
cost at most \((R^2/4)\sum_{j\ge3} j^{-2}+O(R\log(2R))\)
by summing over odd divisors at most \(R\). The sum is below
one and \(m,n\) are recovered from the hypotenuse and odd leg.
Thus the exponent in (19) is sharp with the diagonal included.
[Joint primitivity alone](#removing-all-pairwise-primitivity-assumptions)
gives the same exponent. We give the short proof first because
its two fractions also work for signed crossed sums.

More generally take any ordered pairwise coprime squarefree
\(d_1,d_2,d_3\) and \(d=d_1d_2d_3\). Require \(d^2T\le X\)
and assign labels \(d_1,d_2,d_3\) respectively to
\[
                   (U,C),\qquad (B,V),\qquad (T,F).
\]
The label of a letter \(n\) must be exactly the product \(e_n\)
of its valuation-one primes. Then (19) holds **summed over the
labels**. This counts triangles of least representatives with
matching labels. For general square-full triples with different
common multipliers no such identification is being made.

To prove this, write \(n=e_n b_n^3 r_n^2\) as in the least
representative construction and put \(\mathcal B=\prod_n b_n\)
over the six occurrences, including repeats. Away from the
primes of \(d\) the radical of a letter divides \(b_n r_n\).
Consequently
\[
 \mathcal R R_0(F)\le d\prod_n b_n r_n
       =\sqrt{\frac{T U B V C F}{\mathcal B}} .
\]
The cancellation uses \(\prod_n e_n=d^2\).
Off the polynomial, squaring (18) with a smaller tolerance gives
\[
       \mathcal B\frac{T}{U}\ll_\epsilon X^\epsilon,\qquad
       \mathcal B\frac{T}{V}\ll_\epsilon X^\epsilon,\qquad
       \mathcal B\frac{T}{B},\
       \mathcal B\frac{T}{C}\ll_\epsilon X^\epsilon.             \tag{20}
\]
Indeed \(\mathcal B T^3 F\ll X^\epsilon U B V C\), and
\(U,V\le F\), while \(U,B,V,C\le T\). This forces both
small residual cube factors and comparable sizes up to subpower
losses for this part of the count.

There are \(O(\sqrt X)\) choices for the square-full target
\(d^2T\) by summing \(\sqrt X/y^{3/2}\) over its cube factor.
It leaves divisor choices for \(d\) and its labels. By (20)
the four \(b\)'s of the two representations cost \(X^{o(1)}\)
in the sense of an arbitrary exponent allowance, taking the
tolerance sufficiently small at the start. Fixing them gives at
most \(X^{o(1)}\) representations. To see this for
\(A l^2+D m^2=T\), the two terms being coprime, \(l/m\)
is one of \(O(2^{\omega(T)})\) square roots of \(-D/A\bmod T\).
In the same residue class \(T\mid lm'-l'm\), while each
cross product is positive and less than or equal to \(T\).
The determinant vanishes and the fixed sum fixes the scale.

On the exceptional polynomial each first row allows boundedly
many second rows, except at finitely many first coordinates.
Indeed each root in \(V/T\) fixes \(V,C\), and a fixed
\(U/T\) in lowest terms fixes the entire first row, its labels
and \(T\). The latter exceptions have bounded size. All first
rows together cost \(O_\epsilon(X^{1/2+\epsilon})\) by the
[conic and pair estimate](#the-critical-window-for-two-factors).
This last argument still allows the exceptional rows to
contribute at the square-root scale. In particular (20) holds
only outside the exceptional polynomial.

### Removing all pairwise primitivity assumptions

Under \(\mathrm V_2\), (19) holds for all six positive square-full
letters subject only to
\[
           U+B=T=V+C\le X,\quad F=U+V,\quad (T,U,V)=1.
\]
For example \(1944+81=2025=800+1225\) and \(1944+800=2744\)
have three pairwise gcds \(81,25,8\) among \(T,U,V\).
The diagonal lower bound still applies. There is also a version
[allowing a common scale](#what-a-common-scale-costs).

First consider the radical inequality, without square-fullness.
Set
\[
   l=(T,U),\quad k=(T,V),\quad j=(U,V),\qquad G_0=lkj.
\]
These gcds are pairwise coprime. Off a fixed proper algebraic set
in \(U/T,V/T\) per tolerance, we claim
\[
        T^2 F\ll_\epsilon X^\epsilon G_0\operatorname{rad}(TUBVCF).
                                                                    \tag{23}
\]
When \(k=1\) even the original two fractions suffice. The second
content is \(ljg_*\) with \(g_*=(B/l,F/j)\mid T+V\). Cancel
\(l\) between \(T,B\) and \(j\) between \(F,V\) to see this.
Since \(lj\mid U\), the extra support costs only \((T+V)/g_*\)
as in (18). But for \(k>1\) the first height already loses
\(k^2\). The following comparison treats the three gcds together.

**A global form of (12).** For \(0<z'<z<1\) replace the left
side of (12) by
\[
                  \delta=\frac{z-z'}{z(1-z')}.
\]
This holds without a dyadic restriction, with a possibly different
fixed exceptional polynomial. Indeed use the same maps \(\phi_n\)
without reflection. Discard at most two indices to ensure
\(1-\phi_n(z),1-\phi_n(z')\gg_M1\) for the others, using disjoint
neighborhoods of their distinct maxima. The product estimate for
the \(h_n\)'s still gives \(h_n\ll_M X^{4/(M-2)}\) for some
remaining index, using \(M>2\). For \(t=\phi_n(z),t'=\phi_n(z')\),
\[
 \frac{|t-t'|}{\max(t,t')}
 \le n\frac{z-z'}z+\frac{z-z'}{1-z'}\le(n+1)\delta .
\]
In fact after dividing both values by the coefficient of \(z^n(1-z)\) in \(\phi_n\)
times \(z^n(1-z')\), they become \((1-z)/(1-z')\) and
\((z'/z)^n\), whose relative difference is at most one minus
the smaller. In the proof of (12) the two heights now have product
\(\gg_M (CC')^2\max(t,t')/(G_n g_n)\), and
\(D_n=CC'|t-t'|\). Thus the same cancellation of \(G_n\) and
the determinant gives
\(cc' K(E_n)\ll_{M,\eta} X^\eta\delta\operatorname{lcm}(L,L')h_n\).
Use \(K(E)\ll_M h_n K(E_n)\) and take \(8/(M-2)+\eta<\epsilon\).
This explains the uniformity near different marks.

**The two triples of differences of squares.** Assume \(U>V\),
interchanging the two representations if necessary. Include
\(U=V\) in the exceptional set. Put
\[
 P=T^2-U^2,\quad Q=U^2-V^2,\quad S=T^2-V^2,\qquad D=(P,Q).
\]
Use the two rows
\[
       (P,Q,S)/D,\qquad (V^2P,T^2Q,U^2S)/(D G_0^2).
\]
They are primitive. At a prime dividing just two of \(T,U,V\),
say \(T,U\), the differences \(Q,S\) are units and \(P\)
contains \(l^2\). The second content there has exactly the order
of \(l^2\). The other pairs are identical by permutation. At
primes dividing at most one entry the extra content is trivial,
since if one entry vanishes modulo the prime, the other two
are units and two differences are units. In particular \((D,G_0)=1\).

Write \(\Delta_*,G_*\) for the determinant and product of matching
gcds of these two primitive rows. Then
\[
 \Delta_*=\frac{PQS}{D^2 G_0^2},\qquad
 G_*=\frac{PQS}{D^3 G_0^2},\qquad E_*=\Delta_*/G_*=D.
\]
For example the first matching gcd is \(P/(Dl^2)\) because
\(V^2/(k^2j^2)\) is integral and coprime to \(l\).
The two fractions are \(z=P/S,\ z'=zV^2/U^2\).
They determine \(V^2/U^2=z'/z\) and
\(U^2/T^2=(1-z)/(1-z')\), so the map is dominant.
Here \(\delta=S/T^2\). The global estimate with heights bounded
by \(X^4\), reducing its tolerance, yields
\[
 \frac{T^2 U^2 S}{G_0^2}
  \ll_\epsilon X^\epsilon D\,\operatorname{lcm}(L,L') R(D).
\]
The residual determinant is essential. Ordinary product heights
alone would leave \(D^2\) on the right in place of \(D R(D)\).

Set \(N=TUBVCF\) and \(A=(T+U)(T+V)(U-V)\).
Every prime in \(\operatorname{lcm}(L,L') R(D)\) divides \(NA\).
Moreover
\[
                  D\operatorname{rad}(NA)\le 2A\operatorname{rad}(N).
\]
For odd \(p^e\Vert D\), the three entries are units congruent
up to signs modulo \(p^e\). Unless \(p^e\) divides \(T+U\)
or \(T+V\), we have \(U\equiv T\equiv V\bmod p^e\). If \(p\nmid N\),
all three auxiliary factors vanish, paying also for the radical.
At 2 all three entries are odd if \(2\mid D\). For \(e\ge3\)
the signs are determined modulo \(2^{e-1}\), since of a sum
and difference of two odd integers one has order exactly one.
For \(e\le2\) evenness suffices. This proves the estimate.
We can also cancel one power of \(G_0\). In \(A\), the three
factors contain \(l,k,j\) respectively, on old support coprime
to \(D\). The same proof therefore gives the stronger bound
\(D\operatorname{rad}(NA)\le 2(A/G_0)\operatorname{rad}(N)\).
Finally
\[
   \frac{T^2 U^2 S}{A}
    =\frac{T^2 U^2(T-V)}{(T+U)(U-V)}
    \ge T^2 U/2\ge T^2 F/4
\]
since \(U(T-V)\ge T(U-V)\). This proves (23).

### What a common scale costs

For arbitrary positive square-full letters write
\(m=(T,U,V)\), and divide **all six** by \(m\). In this
paragraph \(T,U,V,B,C,F\) denote the divided letters, so
\(mT\le X\). Define \(G_0,N\) as in (23), and let
\[
    Z_0=\prod_{p:\ v_p(N)<2+2v_p(G_0),\ p\mid N}p.
\]
For every \(Z\ge1\) the number of ordered configurations with
\(Z_0\le Z\) is
\[
                \ll_\epsilon X^{1/2+\epsilon} Z^{1/3}.           \tag{24}
\]
In particular \(m=1\) suffices for the square-root exponent,
as does square-fullness of all six divided letters. Matching
valuation-one labels in (17) also have \(Z_0=1\).

Indeed if \(p^e\Vert G_0\), three letters contain \(p^e\),
so \(v_p(N)-2-2e\ge e-2\). At every prime of \(N\) the
deficit is at most one, and can occur only at a single
valuation one away from \(G_0\), or three valuations one
at a prime of \(G_0\) with no further contribution. Thus
\(Z_0\mid\operatorname{rad}(m)\). For each divided letter \(n\)
let \(b(n)\) be the product of primes **outside** \(mG_0\)
at which it has odd valuation. Such valuations are at least
three. The same local calculation gives
\[
 \prod_n b(n)\le\frac{Z_0 N}{(G_0\operatorname{rad}(N))^2}
                 \ll_\epsilon Z X^\epsilon
\]
off the polynomial, by (23) and \(N\le T^4 F^2\).
This isolates the cost of primes exposed by division. In
particular, square-fullness before division cannot be used to
discard \(Z_0\). For example the full data \((T,U,V)=(108,36,36)\)
and \((144,108,108)\) before division both have \(m=36\).
At 3 their divided data give respectively a single valuation
one and three valuations one, both with \(Z_0>1\).

Choose the cheapest completion in the following table, using
the product of the two indicated \(b\)'s. The three pairs
partition the six letters, so the cost is
\(\ll_\epsilon Z^{1/3} X^\epsilon\).

| Known row | Two letters to determine | Equation |
|---|---|---|
| \(U+B=T\) | \(V,F\) | \(F-V=U\) |
| \(V+C=T\) | \(U,B\) | \(U+B=T\) |
| \(U+V=F\) | \(T,C\) | \(T-C=V\) |

Count the **full** known row by \(A(2X)\ll_\epsilon X^{1/2+\epsilon}\)
from the [two-factor count](#the-critical-window-for-two-factors).
There are divisor choices for \(m\). Two of \(T,U,V\) are
now known, so all three factors of \(G_0\) have only divisor
choices. Enumerate the two \(b\)'s by their product bound,
with a logarithmic loss absorbed in epsilon (one can cap their
product at \(4X^2\)). They determine the squarefree parts of
the two missing letters up to divisor choices on \(mG_0\).
Their gcd divides the known right side. Divide by it to make
the two terms coprime, adjusting squarefree parts by parity.

The modular root argument after (20) handles a sum. For a
difference \(A_1 x^2-A_2 y^2=M>0\), split \(y\) dyadically
and fix the root \(x/y\bmod M\), with one class if \(M=1\).
In a common class \(M\mid xy'-x'y\), but
\[
  |xy'-x'y|=\frac{M|y'^2-y^2|}{A_1(xy'+x'y)}
       \le \frac{M|y'^2-y^2|}{2yy'}< M .
\]
Thus the solutions agree. The last letter is fixed by addition.
All divisor and dyadic losses are absorbed by reducing tolerances.

On the exceptional polynomial, fix the full row \(mU+mB=mT\)
first. Except at finitely many values of \(U/T\), there are
boundedly many \(V/T\), each determining the rest. On the
finitely many vertical lines count the full second row first
and use the given \(U/T\). Both counts are covered by \(A(X)\).
This proves (24), including \(U=V\). Removing \(Z^{1/3}\)
for unrestricted common scales remains open by this argument.

### Induced matchings in every direction

The family in (13)–(15) can be required to have an additional
property on **each entire vertex**, beyond its small bins.
Hold the labelled entry \(a_k\) fixed. Write the signed equation
as \(U+B=T\), where \(T=q_k\) and \(U,B\) are the other two
reduced entries with fixed signs. For a different row at that
vertex write \(C+V=T\), with \(V\) in the role of \(B\).
Then
\[
 R_0(U+V)\ge X^{1-2\lambda-\beta_k/2-o(1)},\qquad
                 d^2|U+V|\ \text{is not square-full}.          \tag{21}
\]
Thus, among the left and right entries at this vertex, the
only pairs producing a square-full absolute signed sum are the
original matched pairs. The forbidden third value need not
belong to any of the selected dictionaries. In particular,
in the three-partite graph with one vertex per labelled entry
and three edges per row, every triangle is one of the selected
rows. Any other triangle would cross two rows meeting at one
vertex and its opposite edge would supply the forbidden sum.

First color primes independently with three colors, retaining a
row if every prime of \(q_i\) has color \(i\) for all \(i\).
The expected retained proportion is at least \(X^{-o(1)}\) by
the divisor bound, as in the
[role coloring argument](ABC_OCCURRENCE_INDUCED_ADDITIVE_MATCHINGS.md#extracting-an-exact-induced-matching-under-all-three-caps).
This ensures \((U,V)=1\) even for a crossed pair. Use (17)–(18)
with signed inputs, retaining the exact lower bound on the
heights
\[
  \max(T,|V|)^2\max(|TF|,|BV|)/g,\qquad F=U+V .
\]
The common extra factor is \(|T+V|/g\). Negative rational
coordinates or those above 1 are brought into \((0,1)\) by a
fixed permutation of the three marks on each of finitely many
charts. These preserve the support and change the height by
at most a factor of two. Degenerate
coordinates are excluded. In this application \(|U|,|V|,T,|B|,|C|\)
are \(X^{h+o(1)}\) with \(h=1-2\lambda\ge1/2\),
so \(U=\pm V\) and \(T=\pm V\) are impossible by coprimality.
Since \(|BV|=X^{2h+o(1)}\), the product of heights is at least
\(X^{4h-o(1)}/g\). The extra support is at most \(X^{h+o(1)}/g\).
Hence \(\mathcal R R_0(F)\ge X^{3h-o(1)}\).
But
\[
 \mathcal R=\operatorname{lcm}(L,L')
       \le LL'/\operatorname{rad}(a_k)
       \le X^{2h+\beta_k/2+o(1)}
\]
by (8) and the vertex calculation. This proves the radical
bound off the exceptional set. Since \(\beta_k\le 3/10<h\),
it exceeds \(\sqrt{|F|}\) by a fixed power. All primes of \(d\)
already divide \(\mathcal R\), so square-fullness after
multiplication by \(d^2\) is impossible.

For the simultaneous assertion, make the coloring and the
exceptional-set deletions **before** the pruning in (13)–(15).
Each change of orientation from the two original fractions to
\((U/T,V/T)\) is a product of invertible fractional linear
maps. Pull back all the exceptional polynomials, include their
transposes, and use the same bounded-degree graph coloring as
for (1), with the diagonal of identical rows ignored. The
number of colors is fixed at each tolerance. Taking the heights
large enough at successive tolerances preserves the exponent
and the entire pruning proof. This order matters, since a
thinning after pruning could destroy a short group.

### Other forms in the crossed entries

For any fixed finite list of squarefree integral homogeneous
binary forms \(P\) of positive degrees \(m\), nonzero at
\((0,1),(1,0),(1,1)\), the same family can satisfy
\[
      P(U,V)\ne0,\qquad
      R_0(P(U,V))\ge X^{m h-\beta_k/2-o(1)}                    \tag{22}
\]
for every crossed pair as above. Here radicals use absolute
values. In particular **any fixed finite list of nonzero
integer weights** on the two signed inputs is allowed in
the square-full exclusion, including opposite weights. The
equal and opposite case uses the separate factor \(U-V\)
below. The conclusion concerns different rows.

Use a polynomial \(f\in\mathbb Q[z]\) of degree \(D\) with
critical values in \(\{0,1\}\), mapping the roots of \(P(z,1)\)
and \(0,1\) to \(0,1\). This is the rational-line case of
[Belyi's theorem with prescribed marks, Vojta, Theorem 31.1](sources/vojta-diophantine-approximation-nevanlinna-cime.pdf#page=107).
For completeness, start with the finite Galois-stable set of
finite marks. If it has \(r>0\) irrational elements, compose
with the monic product of their linear factors and replace the
set by its image together with all finite critical values of
that polynomial. The new set has at most \(r-1\) irrational
elements. Once all are rational, send the extremes to 0 and 1
by an affine map (a singleton can just be sent to 0). For any interior point \(a/(a+b)\), with
positive integers \(a,b\), use \(z^a(1-z)^b\) divided by its
maximum on \([0,1]\). This maps both endpoints to 0 and the
chosen point to 1, reducing the size and keeping all previous
critical values among the tracked marks. This gives \(f\).
The two fibres of \(0,1\) together contain \(D+1\) distinct
finite roots, since their total multiplicity loss is the
degree \(D-1\) of the derivative.

Apply \(\mathrm V_2\) to
\[
               f(U/V),\qquad \frac{BV}{CU}.
\]
The chart is dominant. Before \(f\), \(s=x/y\) and
\(r=(1-x)/(s(1-y))\) recover
\(y=(1-rs)/(s(1-r))\) and \(x=sy\).
Include failures of the charts and the finitely many forbidden
values of \(U/V\) among the exceptional polynomials. The first
height is \(X^{Dh+o(1)}\) by coprimality, since the denominator
of a degree \(D\) polynomial at \(U/V\) is \(|V|^D\) up to
bounded factors. The second height is \(X^{2h+o(1)}/g_0\),
where \(g_0=(B,C)\mid U-V\). Its difference has numerator
\(T(V-U)/g_0\). The two supports together cost at most
\[
 \ll_f \mathcal R\,\frac{|U-V|}{g_0}\,
             R_0(P(U,V))\,X^{(D-1-m)h+o(1)} .
\]
Indeed the \(D+1\) roots account for the two letters \(U,U-V\),
the \(m\) roots of \(P\), and a remaining rational form of
degree \(D-1-m\) after clearing fixed denominators. The factor
removed from \(U-V\) has old support. Comparing proves (22).
For \(U-V\) itself simply use \(f(z)=z\), retaining
\(R_0(U-V)\) in place of \(|U-V|/g_0\). Here \(g_0=1\)
by the role coloring. This gives (22) for \(U-V\) as well.
A constant multiple cannot remove any primes, and
\(mh-\beta_k/2>mh/2\), proving the exclusion even after the
fixed weights and the common square.

These are restrictions on occupancy. Triangle exclusion alone
does not give a contradiction by elementary degree counting.
In the balanced case the three parts each have size
\(X^{5/12+o(1)}\), whereas the number of selected rows is
\(X^{1/2+o(1)}\), far below the product of two part sizes.
Proving a power saving for the remaining families is open.

### Reconstruction from an incomplete list of cube factors

There is a way to strengthen (21) to **all pairs of rows**,
including pairs with different targets. First we bound the
common square. Then we charge a determinant after changing the
three marks on one line. The final conclusion applies to every
fixed nonsingular bilinear form.

Write
\[
 c_i=\beta_i-\lambda_i,\qquad
 S=\sum_i c_i=\tfrac12-\lambda,\qquad
 h=2S,\qquad \rho_i=S-(3c_i+\lambda_i)/2 .
\]
Thus \(b_i=X^{c_i+o(1)},\ r_i=X^{\rho_i+o(1)}\) and
\(q_i=X^{h+o(1)}\). The norm projections and (13) give
\[
   \tfrac1{10}-\tfrac15\lambda_i\le c_i
         \le \tfrac15-\tfrac25\lambda-\tfrac15\lambda_i .
\]
For the upper bound use \(I_i=W r_i/b_i\ge X^{1/2-o(1)}\)
from test 1.

Fix just \(y_i,y_k,b_j\) with \(i,j,k\) different. The divisors
\(d_i,d_k\) have subpower cost. The unrecorded \(d_j\) is the
important omission. For suitable fixed signs the equation gives
\[
        (r_i/r_k)^2\equiv \pm d_k b_k^3/(d_i b_i^3)
                                      \pmod {b_j^3}.
\]
All indicated factors are units by primitivity. There are
\(X^{o(1)}\) possible residues by the square-root bound. In
each class the reduced fractions in the dyadic box have
separation at least \(b_j^3/O(X^{2\rho_k+o(1)})\) by the
integer determinant. Their range has length at most
\(X^{\rho_i-\rho_k+o(1)}\). Each fraction determines both
roots by coprimality, then \(q_j\) and thus the entire row.
This is the rational reconstruction step behind the
[power graph codegree estimate](POWERFUL_SUM_GRAPHS.md#codegrees-for-any-omitted-exponent),
here using a modulus known before the last label is fixed.

The row exponent is therefore at most
\[
 \tfrac12-\lambda_j+
        \max(0,\rho_i+\rho_k-3c_j).
\]
In particular
\[
 \lambda_j>0\ \Longrightarrow\
      3c_j+\lambda_j\le\tfrac12-2\lambda,\qquad
                     \boxed{\lambda\le 1/12}.                    \tag{25}
\]
Indeed the first inequality follows on inserting the \(\rho\)'s.
It cannot hold at three positive indices, since summing would
give \(3/2-2\lambda\le 3/2-6\lambda\). If two indices are
positive and the remaining one is \(k\), summing gives
\(3c_k\ge 1/2+2\lambda\). The norm upper bound gives
\(\lambda\le1/32\). With only one positive index the lower
bound on \(c_j\) gives \(\lambda\le1/12\).
Thus the valuation-one labels can grow by fixed powers in at
most two roles. In particular \(h\ge5/6\).

The same argument permits an arbitrary divisor of \(b_j\)
as modulus base, still recording \(y_i,y_k\). For any fixed
\(\xi>0\) the rows admitting such a divisor of exponent \(t\)
with
\[
     t\le \beta_j-\xi,\qquad 2t\ge \rho_i+\rho_k-\beta_j+\xi
\]
cost at most \(X^{1/2-\xi+o(1)}\). Indeed dyadically count
the divisor in place of \(b_j\), giving exponent
\(1/2-\beta_j+t+\max(0,\rho_i+\rho_k-3t)\).
There is no need to specify a completion to \(b_j\).
This also tests the case \(d=1\) when the cube scales are
unequal. In the equal-scale case \(c_j=\beta_j=1/6\) for
all \(j\), the two divisor requirements are incompatible.

### Two lines with different rational marks

Let \(P=(a,w)\), \(Q=(a',w')\) represent two reduced fractions
in \((0,1)\) with denominators at most \(X\). Write
\(n_0(P)=a,\ n_1(P)=w-a,\ n_\infty(P)=w\), and similarly
for \(Q\). Put \(\mathcal L=\operatorname{lcm}(L,L')\),
where the supports are the original three-letter radicals.
Let \(M\) be any fixed nonsingular integral two-by-two matrix
acting on the projective line, and put
\[
 D=|\det(MP,Q)|,\qquad
 G_M=\prod_{\substack{i,j\in\{0,1,\infty\}\\M(i)=j}}
             (n_i(P),n_j(Q)),\qquad
 R_0(D)=\prod_{p\mid D,\ p\nmid\mathcal L}p .
\]
The product \(G_M\) divides \(D\) by reducing the two columns at
each matched mark. Define its real counterpart
\[
 C_M=\min\left(\{1\}\cup
   \left\{\max\left(\frac{n_i(P)}{w},\frac{n_j(Q)}{w'}\right):
                                          M(i)=j\right\}\right).
\]
Under \(\mathrm V_2\), off a fixed proper algebraic set per
\(M,\epsilon\), we have \(D\ne0\) and
\[
 \boxed{\quad \mathcal L\,G_M R_0(D)
           \gg_{M,\epsilon} X^{-\epsilon}C_M(ww')^2 .\quad}       \tag{26}
\]
Thus only coincidences **between marked points** require a gcd
price or a loss at the real place. If no marks match, \(C_M=G_M=1\).
Replacing a mark on just one line in (12) without accounting
for the new primes would give no such conclusion.

**Common map.** Choose a rational function \(f\) of degree \(n\)
whose critical values lie among the three marks and which takes
both triples \(M(\{0,1,\infty\})\) and \(\{0,1,\infty\}\) to
those marks. We can arrange \(f(MP),f(Q)\in(0,1)\) using a finite
list. In fact start with \(t\mapsto 1/(t-\tau)\), choosing
\(\tau\) among three fixed rational numbers separated by more than
two and outside both triples. Some choice is at distance at least
one from both finite inputs. Include the transformed marks and
\(-1,1\) in the rational interval construction in the proof of
(22). This maps the whole interval between its extreme points into
\([0,1]\). Exclude the finitely many preimages of the marks and
the coincidence of the two outputs. Both coordinate maps are
nonconstant, so all exceptional pullbacks are proper.

In homogeneous coordinates the reduced union of the three fibres
of \(f\) has degree \(n+2\) by the root count in (22) and the
single pole. Its squarefree equation is a product of distinct
primitive homogeneous irreducible forms over the integers.
After substitution of \(MP\) or \(Q\), remove the three original
linear factors on that line. Call the remaining integral forms
\(A(P)\), \(B(Q)\) of degree \(n-1\), clearing fixed constants.
The heights of the two output fractions are
\(\asymp_M w^n,(w')^n\) respectively. Indeed the two defining
homogeneous forms have no common projective zero, so Bézout on
both affine charts bounds the content at a primitive pair, and
compactness gives the real lower bound. The map list is fixed.

Let \(\widetilde L\) be the joint radical of the output rows
and \(\widetilde E\) their determinant divided by the product of
matching gcds, as for (12). Put
\(\widetilde K=\widetilde E/
 \prod_{p\mid\widetilde E,\ p\nmid\widetilde L}p\).
Use the global version of (12) in the proof of (23), with
\(u=f(MP),v=f(Q)\) and
\(\delta=|u-v|/(\max(u,v)(1-\min(u,v)))\).
After reducing the tolerance this gives
\[
 (ww')^n\widetilde K\ll_{M,\epsilon} X^\epsilon\delta\widetilde L .
\]
The two comparisons needed to finish are
\[
 \begin{split}
 \frac{\widetilde L}{\widetilde K}\frac{D}{G_M}
       &\ll_M \mathcal L\,|A(P)B(Q)|\, R_0(D),\\
 C_M\delta\,\frac{|A(P)B(Q)|}{(ww')^{n-1}}
       &\ll_M \frac{D}{ww'} .                                   \tag{27}
 \end{split}
\]
Multiplying and cancelling \(D\) proves (26).

**Real verification of (27).** The coordinate
\(t\mapsto 1/(t-\tau)\) puts the two inputs in a fixed bounded
interval, with distance comparable to \(D/(ww')\). Indeed
their homogeneous norms are comparable to \(w,w'\) and the
chosen denominators in this chart are comparable to those
norms by the separation from \(\tau\). If the two chart points
are separated by a fixed positive distance, use \(\delta\le1\).
For nearby points away from preimages of 0 and 1, use the
bounded derivative. It remains to consider a neighborhood of a
common preimage \(\alpha\) of either endpoint. Let \(s\) be
the larger distance to \(\alpha\) and \(r\) its multiplicity.
Then the denominator in \(\delta\) is \(\gg_M s^r\) and the
derivative on the intervening segment is \(O_M(s^{r-1})\).
Thus the loss is at most \(1/s\). If \(\alpha\) is an original
mark on both sides, \(C_M\ll_M s\), by the two linear forms
defining the marks. Otherwise at least one normalized auxiliary
form vanishes there and is \(O_M(s)\). This proves the second
comparison. It is important to keep the real factor. For the
identity map on both lines at \(1/w,2/w\) with \(w\) odd,
\(\delta\) tends to \(1/2\) while \(D/(ww')=1/w\).
This example concerns the real comparison, independently of
any exceptional polynomial in the height estimate.

**Local verification of (27).** Use orders at a prime \(p\),
writing \(d=v_p(D)\). We first work away from a fixed finite set
of primes. Exclude divisors of the fixed contents and determinant,
and primes of bad reduction of the defining forms or of common
zeros of distinct fibre factors (controlled by their resultants).
The unreduced output rows are then primitive at \(p\), and
\(\widetilde L\) has precisely the support of
\(\mathcal L A(P)B(Q)\). If \(d=0\) this suffices.

For \(d>0\) the two inputs \(MP,Q\) to the common map agree
projectively modulo \(p^d\). Normalize by a common unit coordinate.
The output determinant has order at least \(d\). If the common
reduction misses the fibres, there is no matching output gcd,
so \(\widetilde K\) pays at least \(d-1\) and \(R_0(D)\) pays one.

Otherwise let \(H\) be the unique fibre factor at the reduction,
of multiplicity \(r\) in the vanishing output letter. Write
\(m=\min(v_p H(MP),v_p H(Q))\). The output determinant has order
at least \(d+(r-1)m\). Indeed in this chart the vanishing letter
is \(H^r\) times a unit. The difference of the two \(H\)'s is
divisible by \(p^d\), and subtraction of the powers supplies
\(r-1\) further factors of order at least \(m\). Differences
of all other polynomial factors have order at least \(d\).
The matching output gcd has order \(rm\). Thus \(\widetilde K\)
pays at least \(d-m\), as \(p\mid\widetilde L\). If \(H\)
is an original mark on both sides, \(G_M\) pays \(m\).
If original on one side only, the other auxiliary form pays
\(m\) and the old radical pays for \(\widetilde L\).
If original on neither side, the two auxiliary forms together
pay \(2m\ge m+1\).

At each excluded prime the same estimates hold up to bounded
additive errors in orders. Here are details to cover unbounded
contact even at those primes. The content of \(MP\) divides
\(|\det M|\). Make both inputs primitive locally, changing
\(d\) and the factor orders by bounded amounts. For large \(d\)
normalize by the same unit coordinate. Bézout on this chart
bounds the smaller order of any two distinct factors at either
input. If the matching output gcd has bounded order, the
determinant estimate of order at least \(d-O_M(1)\) suffices.
Otherwise one factor in its common letter has large order at
both inputs, since the two evaluations agree modulo \(p^{d-O_M(1)}\)
and all other factors have bounded order. More precisely choose
the threshold above all pairwise Bézout bounds and take the
normalized contact above that threshold. A factor over the
threshold at either input is then over it at both. Apply the
same subtraction to that factor. The other factors, the
contents and all three radical indicators cost \(O_M(1)\).
The term \(m\) is still paid by \(G_M\) or by at least one
auxiliary factor up to a bounded error. Bounded \(d\) needs no
estimate. This proves (27).

### Induced matchings after changing the target

The family from (13)–(15) can be required to satisfy the following
for every **distinct pair of rows**, with no target or label
held fixed. Fix any finite list of nonsingular integral matrices
\(M\). For the primitive columns \(P=(q_1,w),Q=(q'_1,w')\),
we can require simultaneously
\[
 D\ne0,\qquad
 R_0(D)\ \ge\ X^{1/8-o(1)}\sqrt{D/G_M},\qquad
 \prod_{\substack{p\parallel D\\p\nmid LL'}}p
                    \ge X^{1/4-o(1)}.                            \tag{28}
\]
Every nonsingular bilinear form in two binary columns occurs
as such a determinant. A product of single letters shows why
singular forms cannot be included.

Avoid the fixed exceptional sets from (26) before the same
pruning as for (21), including the transposes. We have
\[
 \frac{\sqrt{G_M}}{(L,L')}\le X^{S/2+o(1)}.
\]
Indeed \((L,L')\) contains \(\operatorname{rad}(G_M)\).
An order \(e\ge3\) in a matching gcd costs \(e-2\) in
\(G_M/\operatorname{rad}(G_M)^2\). This is at most
\(\mathbf1_{a\ {\rm odd}}+2(\lfloor a/2\rfloor-1)\) for
the order \(a\ge e\) in the corresponding first-row letter.
Each first-row role is used at most once, so the total cost
is at most \(b_1b_2b_3 J^2\). By (13) every
normalized letter is \(X^{-o(1)}\), so \(C_M\ge X^{-o(1)}\).
Use (8), (13), \(D\ll_M ww'\),
and (26) to obtain
\[
 \frac{R_0(D)}{\sqrt{D/G_M}}
    \ge X^{h-1/2-o(1)}\frac{(L,L')}{\sqrt{G_M}}
    \ge X^{1/4-3\lambda/2-o(1)} .
\]
Now use (25). Outside \(LL'\) every repeated prime in \(R_0(D)\)
has its square in \(D/G_M\). Thus the valuation-one product
is at least \(R_0(D)^2/(D/G_M)\), proving (28).

There is also a counting statement before any exceptional
pairs are removed. Given a fixed \(\delta>0\) and a fixed
finite list, in **any** collection of \(N\) distinct least
representatives satisfying the uniform estimates (13) with
\(\lambda\le1/12\), only \(O_{\delta,\text{list}}(N)\) ordered
pairs can have \(D=0\) or valuation-one product below
\(X^{1/4-\delta}\) for some form on the list, once \(X\) is
large enough. Indeed take a sufficiently small fixed tolerance
in (26). Every such pair is a zero of a fixed nonzero
polynomial in the two fractions. Apart from boundedly many
vertical fibres there are boundedly many choices of the second
fraction for each first fraction. Each fraction determines its
least representative. This gives linear cost even if we keep
all exceptional rows. For the form with the square-full
diagonal below, the linear order cannot be improved when
counting that diagonal.

For the additive interpretation choose any permutation \(i,j,k\).
For any fixed nonzero integer weights \(u,v\), the integer
\[
             |u\,a_i a'_k+v\,a'_j a_k|                            \tag{29}
\]
is nonzero and has at least \(X^{1/4-o(1)}\) in valuation-one
primes outside the two rows. Indeed the divided expression in
\(q,q'\) is a nonsingular bilinear form. In the two bases
\((q_i,q_k),(q'_j,q'_k)\) its matrix has off-diagonal entries
\(u,v\) and zero diagonal. Both changes of basis are unimodular.
The extra factor \(d^2(d')^2\) is supported on \(LL'\).
The assertion holds simultaneously for any prescribed finite
list of weights. A multiplier making (29) square-full would
itself have to contain all these new primes.

For \(k=3\) and \(u=v=1\), form a matrix with entries
\(a_1 a'_3+a'_2 a_3\) indexed by the rows. Its square-full
entries are **exactly the diagonal**, where they equal
\(a_3^2\). This is the induced matching after clearing the
two denominators separately. The same holds for sums lifted
to the least common target, since going to the product target
only multiplies by the gcd of the targets, on old support.

The difference version is stronger than excluding crossed
sums. Taking \(M\) to be the identity gives the ordinary
determinant of the two rows. Even at a single reduced vertex
\(q_k=q'_k\) without the other labels fixed, it implies the same
valuation-one lower bound for \(|q_i-q'_i|\), since the extra
factor \(q_k\) is on old support. Thus a pair of rows cannot
be joined by any of these square-full completions.

The counting gap persists. At \(d=1,\ \beta_i=1/6,\ \rho_i=1/4\)
the incomplete-label bound costs exactly \(X^{1/2+o(1)}\)
and reaches the determinant threshold \(r_i r_k\) of exponent
\(3c_j\). The matrix supplies just one square-full entry per
row, and its other entries can have size up to \(2X^2\).
A contradiction would follow from forcing even one distinct
pair violating (28) for a fixed finite list in every family
of critical size. No such inverse theorem is proved here.

## Detecting the square left by reconstruction

The power-saving tail has an equivalent formulation involving
only characters of large conductor. At the equal scales, with
\(d_l=1\) and the omitted cube label a prime \(p\), **only
primitive characters modulo \(p^3\)** remain. Their combined contribution can also be written
without characters, as a signed difference between two divisibility
tests. The estimate for that difference is open.

The key is to use two different moduli. One enforces divisibility by
the cube. A second, much shorter modulus tests the quotient for
squareness. For a character induced from a smaller divisor of the
first modulus, the two unknown roots have more room to vary. This
gives cancellation in the second test even on very narrow lattices.

[Heath-Brown, §§2, 4 and 6](sources/heath-brown-squarefull-2601.07817v1.pdf#page=18)
also starts from divisibility by a cube. He varies both roots and
both labels on linear sections and applies a square sieve to
binary quintics. His Lemma 2.2 requires odd degree at least three
and no repeated factor. Here the two labels are fixed, the form
is quadratic and the full congruence can leave a single primitive
direction. Instead we estimate the contributions from smaller
moduli before trying to count squares. Compare the
[visible-fraction character calculation](ERDOS_943_VISIBLE_FRACTION_ENERGY_AND_MODULAR_CUSP.md#2-removing-the-diagonal-before-estimating)
for a different kernel problem. Here the cutoff is on the
**conductor**, independently of the character order.

### Boxes and the two moduli

Fix \(0<\nu<1/100\) and \(0<\eta<\nu^2/100\).
Use dyadic intervals \([D_l,2D_l),[B_l,2B_l),[R_l,2R_l)\)
for \(d_l,b_l,r_l\), respectively, with lower endpoints powers
of two at least one. Put
\[
 D_*=\prod_l D_l,\quad W_*=\prod_l D_l B_l,\quad
 C_l=D_l B_l^3,\qquad
 X^{1/2-\eta}\le W_*\le X^{1/2+\eta},\qquad
 D_*^2 \max_l C_l R_l^2\le X .                                \tag{30}
\]
Choose \(j\) maximizing \(C_l\), breaking ties by index.
Denote the remaining indices by \(i,k\) in increasing order.
For every choice of the six labels with \(\prod_l d_lb_l\)
squarefree, put
\[
 A=d_i b_i^3,\qquad B=d_k b_k^3,\qquad M=d_j b_j^3,\qquad
 T=\epsilon_i A r^2+\epsilon_k B s^2 .
\]
The signs solve \(q_1+q_2=q_3\) for \(q_j=T\), so use
\(T=Ar^2+Bs^2\) if \(j=3\), and \(T=Bs^2-Ar^2\) otherwise. Take \(r,s\) in the \(R_i,R_k\) intervals,
with
\[
 (r,s)=(r,BM)=(s,AM)=1,\qquad M R_j^2\le T<4M R_j^2 .
\]
These are the **base pairs**, before requiring \(M\mid T\).
For a divisible pair the remaining test is exactly whether
\(n=T/M\) is a square. Let \(N\) count the square hits summed
over the labels in this box. Write \(P=R_iR_k\). Then
\[
 C_j\ge W_*/D_*^{2/3},\qquad
 \frac{P}{M}\le\frac{X}{D_* W_*^{3/2} C_j^{1/2}}
           \le X^{2\eta},\qquad
 R_j\le\frac{\sqrt X}{D_*\sqrt{C_j}} .                        \tag{31}
\]
Indeed \(\prod C_l=W_*^3/D_*^2\). Thus the number of divisible
base pairs over the whole box is at most \(X^{1/2+3\eta+o(1)}\).
For each label tuple use the unit square roots and primitive
fraction spacing of (25) with modulus \(M\), costing
\(X^{o(1)}(1+P/M)\). This choice of orientation works even when
the three scales differ.

For \(f\mid M\) define the real weight
\[
  \Pi_f(T;M)=\frac{1}{\varphi(M)}
       \sum_{\substack{e\mid f\\e\mid T}}\mu(f/e)\varphi(e).
                                                               \tag{32}
\]
Then \(\sum_{f\mid M}\Pi_f(T;M)=\mathbf1_{M\mid T}\).
More precisely, \(\Pi_f\) is the sum of the characters modulo
\(M\) of exact conductor \(f\), evaluated at
\(-\epsilon_i A r^2/(\epsilon_k B s^2)\) and divided by
\(\varphi(M)\). All inputs are units. Orthogonality on the
characters induced from \(e\), followed by Möbius inversion,
gives (32). In particular the weight can be negative.

For each label tuple take
\[
 Y=R_j^{1/2}X^\nu,\qquad
 \mathcal M=\{1\le m\le Y:\ m\ \text{odd squarefree},\
                                    (m,ABM)=1\},\qquad
 K(T)=\frac1Y\sum_{m\in\mathcal M}\left(\frac{TM}{m}\right),
\]
using Jacobi symbols with value one at modulus one. Define
\[
 \mathcal H=\sum_{\rm labels}\ \sum_{\rm base\ pairs}
           K(T)\sum_{\substack{f\mid M\\ f>M/(YX^{2\nu})}}
                  \Pi_f(T;M).                                  \tag{33}
\]
No square testing or divisibility by \(M\) occurs in the
definition of the base pairs. In particular use \(TM\) even
where the quotient is not integral.

**Square detection theorem.** Uniformly in (30), for some
\(\gamma=\gamma(\nu)>0\),
\[
 X^{-o(1)}N-O_\nu(X^{1/2-\gamma})\le\mathcal H
                       \le N+O_\nu(X^{1/2-\gamma}).             \tag{34}
\]
This comparison uses no product height inequality. With
\(\mathrm V_2\) and the classical conic box estimate, the
existence of a tail \(\mathrm T(v,\sigma)\)
is equivalent to a **one-sided** bound
\(\mathcal H\le C X^{1/2-\delta}\) for some \(\delta>0\) in all
boxes (30), for any one fixed admissible \(\nu,\eta\).

We may set \(\mathcal H=0\) in boxes with \(D_j>X^\nu\),
as proved below. In every remaining box all cube-free conductors
are below the cutoff. In the equal-scale case \(d_l=1\),
\(B_l=X^{1/6+o(1)}\), \(R_l=X^{1/4+o(1)}\), the displayed
threshold alone is \(X^{3/8-3\nu+o(1)}\). For \(M=p^3\)
in these boxes the inner sum is exactly
\[
      \Pi_{p^3}(T;p^3)=\mathbf1_{p^3\mid T}
                            -p^{-1}\mathbf1_{p^2\mid T}.        \tag{35}
\]
On \(p^2\mid T\) this equals
\(p^{-1}\sum_{h=1}^{p-1}e_p(hT/p^2)\), where
\(e_p(x)=\exp(2\pi i x/p)\). The outstanding cancellation
is in the last base-\(p\) digit, averaged across label tuples.
The subtracted term in (35), summed with \(K\), already saves
a power by (37).

### Proof of the square detection theorem

**Detecting squares at the full modulus.** If \(M\mid T\) then
\((TM/m)=(n/m)\) in Jacobi notation. For \(n\) square, the
average is between \(X^{-o(1)}\) and one. Indeed for
\(F=2ABMn\), the number of squarefree \(m\le Y\) coprime to \(F\)
is
\[
 Y\frac{\varphi(F)}F\prod_{p\nmid F}(1-p^{-2})
                         +O(\sqrt Y\,\tau(F)).
\]
Expand squarefreeness by \(\sum_{a^2\mid m}\mu(a)\), count the
remaining coprime integers by inclusion and exclusion, and
bound the tail of \(\sum a^{-2}\).

For a nonsquare write \(n=2^b e z^2\) with \(b=0,1\) and
\(e\) odd squarefree. On each odd residue class modulo 8,
quadratic reciprocity expresses the symbol as a fixed sign
times \((m/e)\) with the extra restriction \((m,z)=1\).
If \(e>1\) this is a primitive character of squarefree
conductor \(e\) in the variable \(m\). Use
[Burgess's interval bound, Heath-Brown (1)](https://arxiv.org/pdf/1203.5219#page=1).
With integer \(l=\lceil 1/\nu\rceil\) it gives
\[
  |K(T)|\ll_{\nu,\epsilon}
   X^\epsilon Y^{-1/l}e^{(l+1)/(4l^2)} .
\]
Indeed after squarefree expansion and inclusion and exclusion
for \((m,ABMz)=1\), put \(m=[a^2,d]u\), where brackets mean
lcm and \(d\mid ABMz\). Multipliers divisible by a prime of
\(e\) contribute zero. For the others the class of \(u\bmod8\)
becomes an ordinary character interval by inverting 8 modulo
\(e\). Use \([a^2,d]\ge a^2\) and \(\sum a^{-2+2/l}<\infty\).
The divisor cost and the character-bound epsilon are absorbed
in \(X^\epsilon\). If \(e=1\), then \(b=1\). The nonprincipal
character modulo 8 sums to \(O(1)\) on each unrestricted interval
after removing the multipliers, giving
\(O(X^{o(1)}Y^{-1/2})\) in the average.
As \(e\le4R_j^2\le4X\), the first bound saves at least
\(X^{\nu^2/3}\) for small enough epsilon and large \(X\).
Thus the full sum with all \(f\mid M\) satisfies (34), by (31).

**Cancellation at a smaller divisor.** For any \(e\mid M\)
write \(D=P/e\). For fixed labels and any allowed \(m\) we claim
\[
 \left|\sum_{\substack{\rm base\ pairs\\ e\mid T}}
                   \left(\frac{TM}{m}\right)\right|
     \ll X^{o(1)}\left(1+\frac Dm+\sqrt{Dm}\right).            \tag{36}
\]
There are \(X^{o(1)}\) slopes \(r\equiv t s\bmod e\), by the
unit quadratic congruence. Each defines a lattice of determinant
\(e\). After scaling the coordinates by \(1/R_i,1/R_k\)
the determinant is \(1/D\). Use a shortest vector and a
completing basis vector reduced along it, so their angle has
sine at least \(\sqrt3/2\). In fact a shortest vector is
primitive in the lattice and the projection of the second
along it can be made at most half the first length. In this
basis the two integer parameters satisfy
\[
 |u|\le U,\quad |v|\le V,\qquad U\ge V,\quad UV\asymp D,
\]
by taking suitable constant multiples of the reciprocal lengths.
If \(V<1\), primitivity allows only \(u=\pm1,\ v=0\).
The same two possibilities cover the central line for any \(V\).

Write the original vector as \(u g+v h\) in the unscaled
basis. Primitivity is equivalent to \((u,v)=1\) once the unit
restrictions at primes of \(M\) hold, since the determinant is
\(\pm e\). For fixed \(v\ne0\) the box and the two bounds on \(T\)
cut out a bounded number of intervals in \(u\). The unit and
coprimality conditions remove residue classes at primes dividing
\(ABMv\). Inclusion and exclusion gives \(X^{o(1)}\) progressions
with steps supported on those primes. An identically forbidden
line is simply empty.

Set \(m_0=m/(m,v)\). At a prime of \((m,v)\), since \(u\)
must be a unit, the symbol is constant, possibly zero. Remove
these factors **before** expanding the coprimality conditions.
The steps of the resulting progressions are prime to \(m_0\).
At every \(p\mid m_0\) the discriminant of \(T\) as a polynomial
in \(u\) is
\(-4\epsilon_i\epsilon_k AB e^2 v^2\ne0\bmod p\).
This holds also after an invertible linear change up to a
unit square. A linear polynomial is allowed.

For clarity, the complete sum of the Legendre symbol of this
polynomial has absolute value at most one. For a genuine
quadratic, complete the square and count
\(y^2=x^2-c\), \(c\ne0\), by \((x-y)(x+y)=c\).
At a nonzero additive frequency \(a\), the same parametrization
turns the sum, up to a unit phase and sign, into
\(\sum_{t\ne0} e_p(a(t+c/t)/2)\), with \(e_p(z)=\exp(2\pi i z/p)\)
and division by 2 taken in the field. Its absolute value is at most
\(2\sqrt p\) by the [Weil bound as stated on p. 44 of
Heath-Brown](sources/heath-brown-d3-progressions-1986.pdf#page=9).
For a linear polynomial use the quadratic Gauss sum of
absolute value \(\sqrt p\), obtained by squaring and summing
over the ratio of the two arguments. CRT and Fourier completion
now give \(O(X^{o(1)}(U/m_0+\sqrt{m_0}))\) per progression.
Indeed full periods cost at most one each, and for the remaining
interval the sum of absolute normalized Fourier coefficients
is \(O(\log(2m_0))\) by a geometric progression. This includes
\(m_0=1\) trivially. Finally
\(\sum_{1\le |v|\le V}(m,v)\le2V\tau(m)\) and \(V\ll\sqrt D\).
This proves (36), including the possible long thin boxes.

**Removing the smaller conductors.** Average (36) over \(m\)
and use (32). For each \(f\mid M\) the absolute contribution
per fixed label tuple is at most
\[
 X^{o(1)}\left(\frac fM+\frac{P}{MY}
                          +\frac{\sqrt{P fY}}M\right).          \tag{37}
\]
Indeed \(\sum_{m\le Y}1/m\ll\log(2Y)\), and a term with
\(e\mid f\) carries weight at most \(X^{o(1)}e/M\).
For \(f\le M/(YX^{2\nu})\) this costs \(X^{-\nu+2\eta+o(1)}\)
by (31). There are at most \(O(X^{1/2+\eta})\) label tuples
and \(X^{o(1)}\) divisors per tuple. This proves (34), for
example with \(\gamma=\nu^2/5\).

**Large valuation-one labels.** We may set \(\mathcal H=0\)
in boxes with \(D_j>X^\nu\), retaining (34). Indeed omit
\(d_j\) in the count of divisible base pairs, as in (25).
For each choice of the other five labels and of the two roots
there are at most \(\tau(T)\) choices for this divisor. Using
\(b_j^3\) in the spacing bound gives a total of at most
\[
 X^{1/2+\eta+o(1)}
       \left(D_j^{-1}+\frac{P}{C_j}\right)
 \ll X^{1/2+3\eta-2\nu/3+o(1)}
\]
by the stronger \(P/C_j\le X^{2\eta}D_*^{-2/3}\) from (31).
In all other boxes,
\[
 \frac{b_j}{Y X^{2\nu}}\gg
 X^{-1/4-10\nu/3}D_*^{1/2} C_j^{7/12}
 \ge X^{1/24-7\eta/12-10\nu/3}D_*^{1/9}.
\]
This tends to infinity, so \(M/b_j=d_j b_j^2\) is below the
cutoff. In fact for each remaining conductor \(f\), the product
of the primes of \(b_j\) occurring to exponent three in \(f\)
is at least \(b_j/(YX^{2\nu})\). Every omitted third power costs
its prime in \(M/f\). In particular each remaining character has order
at least this product, so bounded orders disappear for large
\(X\). On the kernel of reduction from \(p^3\) to \(p^2\), of order \(p\), a character
of conductor divisible by \(p^3\) is nontrivial.

**Returning to the tail.** A square hit gives a primitive
additive triple by setting \(r_j=\sqrt{T/M}\). Its product of
odd-valuation labels is exactly \(\prod_l d_lb_l\).
The actual valuation-one product divides \(\prod_l d_l\), with
possible strict divisibility if a root shares a prime with its
\(d_l\). The least representative therefore has height at most
\(2^{12}X\) by (30). There are only divisor-many encodings per
least representative, since the odd-valuation labels are fixed
and specifying their splits determines the roots.

If \(\mathrm T(v,\sigma)\) holds, the representatives with
\(\max y_l>(2^{12}X)^v\) already have a power saving.
For the others \(W\le(2^{12}X)^{3v}\), while \(W\ge
X^{1/2-\eta}\), so the conic estimate in the converse of (2)
saves a power as well. Hence \(N\) and then \(\mathcal H\)
have upper bounds with a power saving. Conversely a one-sided
saving for \(\mathcal H\) gives one for \(N\) by (34). For
\(X^{1/2-\eta/4}\le W\le X^{1/2+\eta/4}\) every least
representative of height at most \(X\) lies in one of (30)
for large \(X\), using its canonical encoding. The dyadic
rounding in \(W_*\) costs at most \(2^6\), and there are only
\(O((1+\log X)^9)\) boxes. Above this window use (9) with
\(K=1\) and sum over dyadic distances from the endpoints,
giving \(O_\epsilon(X^{1/2-\eta/4+\epsilon})\). Below the
window use the [conic box sum](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#the-tail-in-dimension-four)
as in (2). Thus for some \(\delta'>0\), which can be taken
less than \(1/6\), and any sufficiently small \(\rho>0\),
\[
 \mathcal L_{>Z}(X)\ll_\rho X^{1/2-\delta'}+
                   \sqrt X\max(1,Z)^{-1/2+\rho}.
\]
As in (2), sum at \(X/b^3,\ Z=X^{1/7}/b\) over the
[least-representative multipliers](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#least-representatives-and-their-multipliers).
The two series are majorized by \(\sum b^{-3/2+3\delta'}\)
and \(\sum b^{-1-\rho}\), respectively, up to the divisor
allowance. This gives a power-saving tail at \(v=1/7\).
This route avoids the quadratic 3-torsion mean because (30)
retains all shapes of the three labels in the critical window.

### A sufficient test arbitrarily close to the full conductor

There is a second option if only sufficiency is desired.
Keep the convention of discarding \(D_j>X^\nu\). In (33) use
\(Y_0=X^\nu\) in place of \(Y\) in the cutoff and replace
\(K(T)\) by
\[
   \frac1{|\mathcal P|^2}\sum_{\substack{p,q\in\mathcal P\\p\ne q}}
             \left(\frac{TM}{pq}\right),\qquad
   \mathcal P=\{p\le \sqrt{Y_0}:p\text{ odd prime},\ p\nmid ABM\}.
                                                               \tag{38}
\]
A one-sided power saving for this new sum restricted to
\(f>M X^{-3\nu}\) suffices for the tail. The proof needs
neither Burgess nor the Weil bound. Indeed \(|\mathcal P|=X^{\nu/2+o(1)}\)
by the elementary Chebyshev lower bound, since only \(O(\log X)\)
primes are excluded. For example \(\binom{2n}{n}\ge 4^n/(2n+1)\)
and each prime power contributed by a single prime is at most
\(2n\) by the factorial formula. Restoring the diagonal in (38)
gives a nonnegative square, \(1-o(1)\) on square hits. Removing
it costs at most \(1/|\mathcal P|\) per divisible pair. The
average of \(1/(pq)\) is at most
\(O((1+\log Y_0)^2/|\mathcal P|^2)=X^{-\nu+o(1)}\).

Here the complete periods in the proof of (36) suffice.
On each progression bound the remaining interval by its length
\(m_0\) instead of completing it at nonzero frequencies.
The count of \(y^2=x^2-c\) and the vanishing complete sum
for a linear polynomial give the full-period bound directly.
This gives \(X^{o(1)}(1+D/m+\sqrt D\,m)\) in place of (36).
Thus for each discarded \(f\le M X^{-3\nu}\), (32) gives a
cost per label tuple of at most
\[
 X^{o(1)}\left(\frac fM+\frac{P}{M Y_0}
                          +\frac{\sqrt{P f}\,Y_0}M\right)
 \le X^{-\nu/2+\eta+o(1)} .
\]
This still saves a power after summing over all label tuples.
The restored diagonal costs \(X^{1/2+3\eta-\nu/2+o(1)}\)
by (31). The large-\(D_j\) count and the transfer above use
neither character bound. This proves sufficiency. We have no
matching bound on false positives in this shorter test.

**The remaining problem.** In (35) the average over the
congruence modulo \(p^2\) has about \(p\) times the available
area of the one modulo \(p^3\). At the latter modulus
\(D=R_iR_k/p^3=X^{o(1)}\) at equal scales. The central line
of (36) can already cost one direction, and the term
\(\sqrt{Dm}\) gives no improvement either. The subtraction
in (35) is forced by character orthogonality. After inserting
\(K\), its second term is already small. Bounding absolute
values separately on the few remaining directions therefore
loses precisely the cancellation needed across label tuples.
Neither (34) nor (38) proves that cancellation.

### Fourier self-duality of the last digit

There is a structural obstruction to estimating (35) by
ordinary completion followed by absolute values. The last-digit
weight, **including** the Jacobi test, is its own finite Fourier
transform when frequencies are indexed by the determinant.
We give the general identity because it explains both the prime
cubes and the auxiliary squarefree moduli.

For \(Q\ge2\) put \(e_Q(t)=\exp(2\pi i t/Q)\) and
\[
  \mathcal F_Q F(y)=Q^{-1}\sum_{x\bmod Q} F(x)e_Q(\det(x,y)),
                \qquad x,y\in(\mathbb Z/Q)^2 .
\]
First let \(Q=p^a\). Support \(F\) on primitive vectors
(at least one unit coordinate), constant on their unit multiples.
Identify the resulting values with a function on projective
directions. Assume that for \(a=1\) its sum over directions
is zero. For \(a\ge2\) assume that the sum over each fibre of
reduction to directions modulo \(p^{a-1}\) is zero. Then
\[
                       \mathcal F_Q F=F .                       \tag{39}
\]
Indeed each direction \(z\) contributes its value times
\[
          \mathbf1_{p^a\mid\det(z,y)}
                 -p^{-1}\mathbf1_{p^{a-1}\mid\det(z,y)}
\]
by subtracting the multiples of \(p\) from a full additive sum.
The second term sums to zero. For primitive \(y\) the first
picks out exactly its direction, by solving with a unit
coordinate. For imprimitive \(y\) it also sums to zero, since
it is constant on each fibre. This includes \(y=0\). Products
of such functions for coprime prime powers satisfy (39) by
CRT. The unit factors in the additive characters merely
rescale the frequency in each component.

**Application.** Let \(L\) be an odd product of distinct prime
powers \(p^a\) with \(a\ge2\), and \(m\) odd and squarefree,
\((L,m)=1\). Take \((AB,Lm)=(M,m)=1\), and write \(x=(r,s)\)
and \(T(x)=\epsilon_i A r^2+\epsilon_k B s^2\) as in (30).
For \(Q=Lm>1\), (39) holds for
\[
 F(x)=\left(\frac{M T(x)}m\right)
 \prod_{p^a\parallel L}\mathbf1_{p\nmid rs}
       \left(\mathbf1_{p^a\mid T(x)}
                   -p^{-1}\mathbf1_{p^{a-1}\mid T(x)}\right).   \tag{40}
\]
At \(p^a\parallel L\), directions with a nonunit coordinate
give zero. On the other directions use \(r/s\). Each root
modulo \(p^{a-1}\) lifts in exactly one of the \(p\) directions
since the derivative is a unit. This gives the required zero
sum on that fibre. At \(p\mid m\), sum the quadratic symbol
over \((t,1)\) for \(t\bmod p\) and include \((1,0)\).
The affine sum is minus the symbol of the leading coefficient
by the count in (36), cancelled by the point at infinity.
Keeping the axes here matters. Removing them from the sum of
the symbol of \(r^2+s^2\) over all vectors modulo 5 leaves
\(-8\), whereas (39) would force zero at the zero frequency.

For \(M=p^3\), \(p\) odd, take \(L=M\). This gives exactly
the periodic factor of (35) times one Jacobi test on the
required units. In general take \(L\) to be the product of
the **odd** prime cubes of \(M\) retained in \(f\). The divisor
formula (32) factors by CRT, so (40) is the corresponding
factor of the summand, with the other local weights separate.
For (38), \(M/L\le8d_j(M/f)^3\ll X^{10\nu}\) in the surviving
boxes. Indeed each missing odd cube costs at least its prime
in \(M/f\). No self-duality of the other local weights, the
coprimality restrictions or the height cutoff is asserted.

Compare the scalar averaging in
[Heath-Brown (2.5)–(2.7)](sources/heath-brown-squarefull-2601.07817v1.pdf#page=7).
Odd degree there introduces a quadratic character of the scalar.
Here the scalar action is trivial and the vanishing sums over
lifts give an identity. The
[homogeneous cone calculation](ABC_MODULAR_FALSE_INCIDENCES.md#dictionaries-and-the-homogeneous-cone-fourier-estimate)
also sums along projective directions, in three variables over
a field.

**The cost of absolute values.** Let \(w\ge0\) be any weight on
the integer rectangle for \(r,s\), of mass \(W_0\). In the
completion
\[
 \sum_x w(x)F(x)=\frac1Q\sum_{y\bmod Q} F(y)
                      \sum_x w(x)e_Q(\det(y,x)),                \tag{41}
\]
suppose the rectangle contains even one \(x_0\) with
\(F(x_0)\ne0\), and \(Q\ge12P\) with \(P=R_iR_k\).
Then the right side with absolute values **around each
frequency term** is at least
\[
                 X^{-o(1)} |F(x_0)|\, W_0/P                     \tag{42}
\]
for \(Q\) of polynomial size in \(X\).

Indeed use the frequencies \(y=kx_0\) for
\(1\le k\le Q/(12P)\), \((k,Q)=1\). They are distinct since
\(x_0\) is primitive locally everywhere, and \(F(y)=F(x_0)\).
There are at least \((Q/P)X^{-o(1)}\) such \(k\). Use
inclusion and exclusion with error \(O(\tau(Q))\) when the
main term dominates and \(k=1\) otherwise. For any \(x\)
in the rectangle,
\(\left|\det(x_0,x)\right|\le3P\). The full range of these
determinants as \(x\) varies has length at most \(4P\).
The phases thus lie on an arc of length at most \(2\pi/3\).
Projecting onto its midpoint gives at least \(W_0/2\) in
absolute value. Equation (39) gives (41) directly, and summing
these terms proves (42).

For example take \(M=L=p^3\) at equal scales and a test modulus
\(m\) of fixed positive exponent. Then \(Q/P\) grows by a power.
An actual square hit coprime to \(m\) in its quotient gives
\(|F(x_0)|=1-1/p\). For a full rectangle \(W_0=P\), so
even a single such direction costs at least \(X^{-o(1)}\)
under termwise absolute completion. This explains why a change
to the dual side alone supplies no uniform power saving per
occupied label tuple. There may still be cancellation between
frequencies or between labels. The lower bound is for the
absolute majorant, with no assertion that many tuples are
occupied.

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

For (39)–(40) the [determinant checker](verify_abc_diagonal.py)
uses \(T=r^2-s^2,\ M=L\) and
\[
 (L,m)=(1,3),(1,5),(1,15),(9,1),(27,1),(27,5),(27,7),
              (125,1),(125,3),(225,1).
\]
After clearing the prime denominators it accumulates the
polynomial of the phase residues at every frequency up to unit
scaling. It subtracts the predicted constant and checks exact
division by the cyclotomic polynomial. All 261,890 frequencies
in 2,716 orbits passed, including 18,044 nonzero weights.
The test also checks the failure after removing the axes at 5.
These are finite controls of the identity only.

For (30)–(38) the [same checker](verify_abc_diagonal.py) uses
all \(1\le d_l\le4,\ 1\le b_l\le7,\ 1\le r,s\le18\), with
squarefree label product, \(M\ge\max(A,B)\), the two signs
\(Ar^2\pm Bs^2\ge M\) and the displayed coprimalities.
It checks Möbius inversion on every divisor of \(M\) and
(35) for prime cubes. Of 9,785 tests over 14 moduli, 525 had a
negative full-conductor weight. Of 720 divisible pairs, 69
gave squares, including 28 differences and 17 nonminimal
encodings. Jacobi symbols were compared at every allowed
\(3\le m\le31\), and the least multiplier and \(W\) were
checked by factorization. For (36), all binary quadratic forms
of nonzero discriminant modulo \(3,5,7,11,13\) gave the exact
zero-frequency sums on 35,320 quadratic, 3,316 linear and
3,650 singular slices. This tests the finite identities. It
does not test Burgess, Weil or the required cancellation in (33).

For (25) the [determinant checker](verify_abc_diagonal.py) tests
every primitive row through denominator 240, each omitted role
and every divisor of its residual cube factor. Among 56,973
tests, 4,344 used a modulus base above one and 2,486 of those
also had \(d_j>1\). It checks the unit congruence and every
determinant within each recorded residue.

For (27) it compares all ordered pairs of primitive rows through
denominator 22 using \(M(z)=-z,z-1,2z-1\) and
\(f(t)=4t^2(1-t^2)\). The quadratic fibre factor \(1-2t^2\)
is doubled. Skip zero inputs and coincident outputs. All 65,988
comparisons satisfied divisibility of the first right side in
(27) by its left side with the displayed integral factors in
the code and no extra constant. The real inequality passed
with constant 64 using exact integer arithmetic. Of these, 28,120 had \(G_M>1\), 37,876 had
a common auxiliary prime, and 26,342 had \(\widetilde K>1\).
Dropping \(\widetilde K\) failed this divisibility test 11,930
times. On input pairs \(1/w,2/w\) for odd \(3\le w\le 511\),
the identity chart was also checked with and without the real
factor. These finite checks do not prove the uniform comparison
or test the imported height inequality.

For (17)–(22) the same determinant checker tests both rational
comparisons using integer arithmetic, with \(2\le T\le40\),
\(1\le |U|,|V|\le40\), the three coprimalities in (17)
and \(U\ne -V,\ T\ne -V\). It skips the second chart for
\(U=V\) and uses \(f(z)=z^2\) otherwise. In 67,710 signed cases
the first chart required \(g>1\) on 23,810, including the need
to remove old support. There were 33,816 opposite-sign inputs.
For positive (17), 2,630 cases had \(F>T\) and 489 cases had
matching labels. The labelled radical inequality was tested also
on the nondiagonal example following (19). For \(k=1\) the checker
also forms the square-full integers through 4000 by their
valuations and joins all positive representations for \(T\le2000\)
with \((V,T)=1\) and square-full \(F\). Of 86 configurations,
two had \(l>1\), 27 had \(j>1\), and one had both. It checks
the content and the local radical bound retaining a factor
\(p^{1/6}\) per odd valuation. At \(p^e\Vert lj\), three
orders at least \(e\ge2\) give
\(3(e/2-\mathbf1_{e\ {\rm odd}}/6)\ge e+1\).

For (23) the checker uses all \(1\le V<U<T\le72\) with
\((T,U,V)=1\). Among 50,227 cases, 28,135 had \(D>1\) and
365 had all three pairwise gcds greater than one. The bound
\(D R(D)\operatorname{lcm}(L,L')G_0\le 2A\operatorname{rad}(N)\)
passed throughout, whereas replacing \(D R(D)\) by \(D^2\)
failed 3,653 times. This tests that particular cancellation,
without ruling out a different proof. For (24) it enumerates
all 840 ordered square-full configurations with full target
at most 2500. There were 740 with \(m>1\), 78 with \(Z_0>1\),
48 single and 30 triple deficit incidences, and two with
\(m=1\) and all three pairwise gcds nontrivial. These computations
verify identities and inequalities on finite inputs only.

For (12) and (14) run the
[determinant checker](verify_abc_diagonal.py) with
`python3 -B research/arithmetic/verify_abc_diagonal.py`.
The internal Python 3.12.3 run used the same 12,096 map
comparisons as the [local checks](ABC_RADICAL_COUNTING_BY_DIAGONAL_REPULSION.md#local-checks).
For \(E/(E,E_n)\), 1,361 losses exceeded one and 1,162 did
not divide \((n^n(n+1)^{n+1})^2\) alone. All divided that
constant times \(h_n\). The check also tests the three-way gcd
bound before bounding the triple gcds by constants. For primitive
triples through denominator 48, all 61 unordered pairs at matching
vertices satisfied the exact gap identities. There were 18 with
\(F_k>1\) and 16 with \(m/E>1\). These checks concern integer
identities only.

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
