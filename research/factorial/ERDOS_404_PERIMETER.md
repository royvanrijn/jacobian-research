# Last digits from overlapping factorial relations

At a fixed multiple of \(257^{19}\), take the twenty layers just
before the boundary. Within **each prescribed eight-digit class**,
more than 47% of the predecessor labels have at least fifteen last
digits, more than 10% have at least forty, and the mean exceeds 58.
These bounds use the [same signed vectors](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#the-factorial-calculation)
as the [earlier bound of fifteen on more than one label in 1,720](ERDOS_404_FIBRE_DEFECTS.md#factorial-witnesses-at-depth-nineteen).

The method charges every relation against the positions it uses.
Many relations can share a position. We prove a differential inequality
for the number of different lifts, with the count capped separately
at each label. The inequalities for **all** the caps cooperate.
Only the proof uses integer coefficients. Every counted witness is
binary.

There is also a test at a [first failed depth](#a-first-failure-starting-at-nineteen).
One primitive character would have to see small total phase energy
on a specified set of more than 85% of the window, without assuming
any fine palette. We do not exclude that character. A prescribed
label can still be deficient and uniform lifting is proved only
[through eighteen](ERDOS_404_DEPTH18_UNIFORM.md).

## One use of every physical site

Let \(p\) be prime, \(G=\mathbb Z/(pq)\), \(H=qG\) and
\(\pi:G\to\mathbb Z/q\). Let \(T\) cover modulo \(q\) and have
independent additional sites of weights \(w_1,\ldots,w_l\in G\).
Thus all the sets
\[
 A_U=T+\sum_{i\in U}\{0,w_i\},\qquad U\subseteq [l],
\]
are legal. Write \(A_y\) for the part of a set \(A\) over \(y\),
and \(n_y=|(A_{[l]})_y|\). A further independent payment set \(P\)
will be used only after these additions. In particular no random
choice in this argument changes the boundary or the requested target.

We use directed edge boundaries as in
[Lev, Theorem 2](https://arxiv.org/pdf/1709.05539#page=3).
That theorem assumes independence of the generators in the sense of
a direct sum of their cyclic subgroups. Here independence means only
that the physical assignments can be made together. The following
comparison works precisely with arithmetic relations between them.

**Lemma (Growth by the sum of translation increments).**
Let \(C\) be a translation-invariant, increasing, submodular set
function. Thus the gain from adjoining a fixed set decreases weakly
when the starting set increases. Put
\[
 g_v(A)=C(A\cup(A+v))-C(A).
\]
Choose \(U\) by including each site independently with probability
\(t\). Then
\[
 \frac{d}{dt}\mathbb E C(A_U)\ \ge\ \mathbb E\sum_i g_{w_i}(A_U),
 \qquad
 g_{\sum_i c_iw_i}(A)\le\sum_i |c_i|g_{w_i}(A)
 \quad(c_i\in\mathbb Z).                                      \tag{1}
\]

**Proof.** Give the sites separate inclusion probabilities and
differentiate the resulting multilinear polynomial on the diagonal.
The derivative is the sum of the expected \(g_{w_i}(A_{U\setminus\{i\}})\).
After including \(i\), one more shift would add just \(A+2w_i\)
to \(A\cup(A+w_i)\). Its gain is at most that from adding it to
\(A+w_i\) alone. This proves the first inequality. Also
\(g_{-v}=g_v\). In going from \(A\) to \(A\cup(A+v+z)\) first
adjoin \(A+v\), then charge the second addition relative to \(A+v\).
This gives \(g_{v+z}\le g_v+g_z\), as needed. \(\square\)

## Simultaneous bounds at all caps

A path is an integer vector \(c\) with
\(\sum_i c_iw_i=qv\), \(v\ne0\bmod p\). Give it weight \(\beta_c\ge0\).
Use finitely many paths and impose
\[
 \sum_c\beta_c|c_i|\le1\quad\text{for each }i .
\]
A balanced mass \(L\) means that, after splitting each path equally
between its two orientations, each nonzero \(v\) has weight
\(L/(p-1)\). Excess weight may be discarded. One can therefore
use \((p-1)/2\) times the minimum mass of an unsigned direction
for odd \(p\).

For caps \(1\le s\le p\) define, on nonnegative integers,
\[
 m_s(n)=\max(0,\min(n,s-n)),\qquad
 f_s(n)=\frac{m_s(n)(p-m_s(n))}{p-1}.
\]
Define a matrix \(R\) on indices \(1,\ldots,p\) by
\[
 R_{sj}=[s=j]+2f_s(j)-f_s(j-1)-f_s(j+1).
\]
Let \(d_s^0=s-1\). Put
\[
 D_s(L)=e^{-L}\sum_{a=0}^{p-2}\frac{L^a}{a!}(R^a d^0)_s .
\]

**Theorem (Capped deficits from fractionally weighted paths).**
With the above hypotheses,
\[
 \frac1q\sum_y(s-n_y)_+\le D_s(L),\qquad
 \Pr_y(n_y\ge k)\ge 1-\frac{D_s(L)}{s-k+1}\quad(1\le k\le s).   \tag{2}
\]
If a target of label \(b\) is missed after adding \(P\), then
simultaneously for all \(s\)
\[
 \frac1q\sum_y(s-p+|P_{b-y}|)_+\le D_s(L).                       \tag{3}
\]
The bounds apply within any coset of a subgroup of the label group
containing the projected shifts, using its size and reflecting the
corresponding payment labels. In (2) one can even use any upper
bound on the vector of mean initial deficits in place of \(d^0\),
with first entry zero.

**Proof.** Use \(C_s(A)=\sum_y\min(s,|A_y|)\) in (1). These functions
are submodular by diminishing returns within each fibre. Charge the
paths against the site increments. It follows that
\[
 \sum_i g_{w_i}(A)\ge\frac{L}{p-1}\sum_{v\ne0}g_{qv}(A)
                  \ge L\sum_y f_s(|A_y|).                       \tag{4}
\]
For the last inequality, identify one fibre of size \(n<s\) with
\(B\subset\mathbb F_p\). Its gain under shift \(v\) equals
\(\min(s-n,|(B+v)\setminus B|)\). The second argument counts
representations of \(v\) by \(B^c-B\) and is at most \(n\).
When \(m=m_s(n)>0\), apply
[Pollard's theorem in Alon, Theorem 3.1](https://web.math.princeton.edu/~nalon/PDFS/carry1.pdf#page=3)
with truncation \(m\le\min(n,p-n)\), sets \(B^c,-B\), modulus
\(p\). All differences of distinct elements in the second set are
units. The sum of the truncated counts is at least \(m(p-m)\).
The shift zero contributes zero. The cases \(m=0\) are immediate.

Let \(h_s(t)=\mathbb E C_s(A_U)/q\). Second differences give
\[
 f_s(n)=\sum_{j=1}^p(R-I)_{sj}\min(j,n).
\]
Indeed both sides vanish at zero and their first differences agree
by telescoping. Thus \(h'\ge L(R-I)h\). On \(0,\ldots,s\), \(f_s\)
is concave since \(m_s\) is concave there and \(x(p-x)\) is
increasing and concave up to \(p/2\). For \(s\ge2\) the diagonal
of \(R\) is zero since \(f_s(s-1)=1\). Row one is the first
coordinate vector. Thus \(R\) is nonnegative, lower triangular and
strictly lower on vectors with first entry zero. Also \(R\) fixes
the vector \((s)_{s=1}^p\), by setting \(n=p\) in the identity.

The deficits \(d_s(t)=s-h_s(t)\) have \(d_1=0\) and satisfy
\(d'\le L(R-I)d\). Multiply by \(e^{Lt}\) and integrate in order of
increasing cap. Each integration introduces a factor \(LR\) and
the usual consecutive factorial denominator. Since \(R^{p-1}\)
annihilates vectors with first entry zero, at \(t=1\) this gives
the stated finite sum. We have \(d_s(0)\le s-1\) by coverage.
Counting deficits of at least \(s-k+1\) proves the probability
bound. A missing target forces \(n_y+|P_{b-y}|\le p\) by reflection
in the actual target in \(G\). This gives (3) including label carries.
The proof restricts to the indicated cosets without change.
\(\square\)

For \(s=2\) the singleton fraction is at most \(e^{-L}\).
At \(s=p\) the estimate counts every missing output. In particular
if independent payments reach a fraction \(\alpha>0\) of the
**whole** predecessor group, \(D_p(L)<\alpha\) suffices for
all targets. For fixed \(p\), \(D_p(L)=O_p((1+L)^{p-2}e^{-L})\).
A projection onto fewer digits alone gives no such density.

## Integer certificate at depth nineteen

**Theorem (Last-digit counts in the twelve and twenty layer windows).**
Let \(p=257,\ p^{19}\mid N>0\). For a window of \(Jp\) sites just
before \(N\) use \((N-Jp)!\) units and count lifts from precision
\(J+17\) to \(J+18\). Each lower bound below is strict within
**every** class of the stated low digits, at this same boundary.
The mean number of lifts is greater than \(11/2\) at \(J=12\) and
greater than \(58\) at \(J=20\).

| Layers \(J\) | Low digits | Lifts at least \(k\) | Cap \(s\) | Fraction greater than |
|---:|---:|---:|---:|---:|
| 12 | 2 | 2 | 2 | 82% |
| 12 | 2 | 4 | 8 | 17% |
| 12 | 2 | 5 | 16 | 5% |
| 12 | 2 | 6 | 53 | 0.6% |
| 20 | 8 | 2 | 2 | 99.4% |
| 20 | 8 | 11 | 20 | 57% |
| 20 | 8 | 15 | 32 | 47% |
| 20 | 8 | 30 | 106 | 19% |
| 20 | 8 | 40 | 162 | 10% |
| 20 | 8 | 50 | 249 | 4.5% |
| 20 | 8 | 59 | 257 | 0.1% |

**Proof.** Use the [verified site allocation and guards](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#the-factorial-calculation).
The depth-eighteen cover leaves 496 nonanchors in layers 9 and 10
free, with layer \(j\) beginning at \(N-jp\). The longer window
first uses the nine ordinary anchors in each of layers 13 through
20 and keeps a second disjoint list paying one digit in each of
these layers unused. The remaining 238 sites per such layer join
the 496. This gives respectively 496 or 2,400 sites, disjoint
from the chosen predecessor cover.

In layer \(j\) the [stored vectors](erdos404_depth19_virtual.txt)
have local value \(v p^{j+17}\bmod p^{j+18}\) at zero, with
derivative divisible by \(p^{j-1}\). Since \(j+18\le38\), evaluation
at \(N\) preserves the congruence, even for higher valuations.
In the window units the common valuation becomes \(J+17\).
The unit multiplying \(v\) is
\[
             \prod_{d=jp}^{Jp-1}\frac{-d}{p^{v_p(d)}}\bmod p ,
\]
since every factor \(N-d\) has the displayed specialized unit.
It is essential to combine the directions **after** this conversion.

The [path weights](erdos404_depth19_perimeter.txt) have denominator
one million. The two sections start with \(J\), followed by one line
per old group giving its layer, zero-based group and one numerator
per vector in the original order. The search maximized equal mass
on the 128 signs by linear programming, then rounded down. Only
the following integer checks of feasibility enter the proof.

| \(J\) | Paths listed | Largest site charge in millionths | Least sign mass in millionths | \(L\) used |
|---:|---:|---:|---:|---:|
| 12 | 506 | 999,946 | 13,709 | \(7/4\) |
| 20 | 1,689 | 999,958 | 40,137 | \(5137/1000\) |

In each case 128 times the least mass exceeds the stated \(L\).
Apply (2). In twelve layers all extra weights preserve the first
two digits. In twenty layers first average over all labels. For
each cap separately choose an eight-digit class whose mean deficit
is at most that average. One fixed payment on the spare anchor lists
translates the entire class bijectively to any prescribed eight-digit
class, transporting every lift along with its label. Thus every cap
inequality holds there for the full support. Different caps need
not use the same subfamily. In particular (3) can use any of them
if further payments are disjoint from all these sites. \(\square\)

Run from the root with Python 3.10+ and the standard library.

~~~sh
python3 research/factorial/verify_erdos404_perimeter.py
~~~

The [checker](verify_erdos404_perimeter.py) reuses the
[group and derivative checks](verify_erdos404_depth19_virtual.py).
It evaluates the numerator of \(D_s\) with the integer matrix
\((p-1)R\), dividing by the degree \(p-2\) Taylor sum for \(e^L\)
in place of \(e^L\). This rounds the deficits **up**. It compares
the resulting fractions by integer arithmetic. The small-prime
exhaustion through 11 tests (4) separately as a regression check.

## A spectral bound without a fine palette

We can also use (1) without first finding integer relations. Now
assume \(q\) is a power of \(p\). For each site choose probabilities
\(\gamma_{im}\) on positive integers \(m\), with finite support.
Define
\[
 \lambda=\min_{\substack{a\bmod pq\\p\nmid a}}
 \sum_i\sum_m\gamma_{im}\frac{2}{m}
             \sin^2\!\left(\frac{\pi a m w_i}{pq}\right).
\]
The cost of testing the \(m\)-fold phase is linear in \(m\).

**Theorem (A primitive frequency forced by a missed payment).**
For \(0<u<1\),
\[
 \frac1q\sum_y\frac{u^{n_y}-u^p}{u-u^p}
       \le \exp\left(-\frac{p-1}{p}(1-u)\lambda\right).          \tag{5}
\]
If a further independent payment reaches a fraction \(\alpha>0\)
of the labels and a target is missing, then
\[
 \frac{p-1}{p}(1-u)\lambda\le
 \log(1/\alpha)+(p-2)\log(1/u)+\log(1/(1-u)).                    \tag{6}
\]
All logarithms are natural. In particular use \(\alpha=1/q\)
for just the zero payment.

**Proof.** Use the [space of allowed digit sets](ERDOS_404_FIBRE_DEFECTS.md#pulling-back-sets-of-allowed-digits).
For \(A\) meeting each fibre, let \(X(A)\) consist of pairs
\((y,F)\) with \(A_y\subseteq F\subsetneq\pi^{-1}(y)\), of mass
\(u^{|F|}(1-u)^{p-|F|}\). Translation carries the set \(F\) and its
label together. It preserves mass. Write \(Z(A)=\sum_y(u^{|A_y|}-u^p)\)
for the mass of \(X(A)\). The function \(C=-Z\) is increasing and
submodular by its decreasing one-point gains, with the same formula
on sets with empty fibres. For \(f=1_{X(A)}\),
\[
 g_v(A)=\tfrac12\|f-\tau_v f\|_2^2
\]
in the weighted space, since adjoining \(A+v\) intersects \(X(A)\)
with its translate. Thus (1) bounds the sum of increments below
by the quadratic form with multipliers in the definition of
\(\lambda\), using \(g_{mw_i}\le m g_{w_i}\). To see this directly,
diagonalize translation by one, a unitary of order dividing \(pq\).
On its eigenspace of eigenvalue \(\exp(2\pi i a/(pq))\), the
multiplier for \(g_v\) is \(2\sin^2(\pi av/(pq))\).
Averaging over \(H\) projects onto exactly the modes with \(p\mid a\).
Consequently
\[
 \sum_i g_{w_i}(A)\ge\lambda\|f-\mathbb E_{h\in H}\tau_hf\|_2^2
                    =\frac{\lambda}{p}\sum_{h\in H}g_h(A).
\]
Every nonzero \(h\in H\) adds at least one point to a nonempty
proper fibre when taking its union with its shift, since \(h\)
generates \(H\). Thus \(g_h(A)\ge(1-u)Z(A)\). Apply (1) and
integrate the differential inequality for \(\mathbb E Z(A_U)\),
starting at most at \(q(u-u^p)\). This proves (5). Under failure,
each of the reflected payment labels has \(n_y\le p-1\).
Bounding their contribution below by
\(\alpha u^{p-2}(1-u)\) gives (6). \(\square\)

For example, write \(B\) for the right side of (6) multiplied
by \(p/((p-1)(1-u))\). At each site give equal mass to
\(m=2^j\) for \(0\le j\le k\).
Then one primitive \(a\) satisfies
\[
       \sum_i\|a w_i/(pq)\|\le (k+1)B/2 + l\,2^{-k-2}.           \tag{7}
\]
Here the norm is distance to the nearest integer. For a distance
\(x\ge 2^{-k-2}\), some such \(m\) has \(1/4\le mx\le1/2\);
its summand before averaging is at least \(1/m\ge2x\).
Smaller distances give the last term. Thus a payment of inverse
polynomial density with polynomially many sites forces total
absolute distance \(O_p((\log r)^2)\) at a failed lift, taking
\(u=1/2,\ k=\lceil\log_2(2+l)\rceil\). This implication requires
density in the actual label group. It allows a different character
for a different choice of test probabilities.

## A first failure starting at nineteen

**Proposition (A low-energy obstruction on most of one factorial window).**
Fix \(p=257\). Use width caps
\[
 U_j=pj\ (1\le j\le18),\qquad U_j=p^2\,128^{j-19}\ (j\ge19).
\]
Use the [all-divisible covers through fifteen](ERDOS_404_DEPTH15_UNIFORM.md)
and [sixteen](ERDOS_404_DEPTH16_UNIFORM.md),
[seventeen](ERDOS_404_DEPTH17_UNIFORM.md) and
[eighteen](ERDOS_404_DEPTH18_UNIFORM.md) for the base.
For each \(r\ge19\) choose the greatest multiple \(W\le U_r\) of
\(p\) for which \(N-W\) is strictly inside no interval
\([Y-U_j,Y)\) with \(N-W<Y<N,\ j=v_p(Y)\ge2\).
This width depends only on \(r\). Set
\[
 A=N-W,\qquad D=J(W-1),\qquad q=p^{D+r-1},
 \qquad J(n)=v_p(n!).
\]
From \([A,N)\) exclude the last \(U_{r-1}\) sites, all the displayed
interior intervals and the nine ordinary anchor offsets in every
layer. Call the remaining site set \(I\).

Suppose \(r\) is the first depth at which these windows fail to
cover all residues modulo \(pq\) at some \(N>0\) divisible by \(p^r\),
in \(A!\) units. At **that boundary**, \(|I|>0.85 W\) and some
\(p\nmid a\) satisfies
\[
 \boxed{\quad
   \sum_{n\in I}\sin^2\!\left(\frac{\pi a\, n!}{pq\, A!}\right)
                 <0.019 W .\quad}                                \tag{8}
\]
For a first failure at large depth the coefficient can be replaced
by \(p\log p/(2(p-1)^2)+o(1)\), less than \(0.011\) eventually.
There is no restriction on the excess valuation of \(N\).

**Proof.** We have \(U_r<p^r\) and \(v_p(N-d)=v_p(d)\) at
\(0<d\le U_r\). In particular all interior jumps have depth below
\(r\). The sum \(\sum_{j\ge2}U_j/p^j<0.008\), by the geometric
series with ratio \(128/p\) in the tail. Among all \(U_r/p\)
possible widths, the number unsafe is at most
\(\sum_{j\ge2}(U_r/p^j)(U_j/p)\), by spacing of the endpoints
and alignment. Thus \(W\ge0.98U_r\). At the chosen width the
total length of excluded interior intervals is at most \(0.008W\).
Since \(U_{r-1}/U_r\le18/p\),
\[
 |I|\ge (1-9/p)(W-U_{r-1}-0.008W)>0.85W .
\]
The common layer alignment justifies removing the anchor fraction
after removing the intervals.

Use the earlier depth-\((r-1)\) window at this same \(N\).
Its actual width is at most \(U_{r-1}\). From its left endpoint
partition backwards to \(A\). At a layer end \(Y\) of depth one
take the preceding layer, using only the nine anchors. At a deeper
end take its earlier cover of width at most \(U_j\). Safety prevents
overrun. In forward order each interior piece starting at \(Z\)
pays \(J(Y)-J(Z)\) digits after division into \(Z!\) units,
including the unit conversion. The terminal piece pays through
\(J(N-1)-J(A)+r-1=D+r-1\) in the full window. This uses precisely
the all-divisible induction hypothesis, including when \(v_p(N)>r\).
The resulting \(T\) covers modulo \(q\), disjoint from \(I\).
The nine offsets are listed and tested in the
[depth-nineteen allocation](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#the-factorial-calculation).

Use (6) with only \(m=1,\ \alpha=1/q,\ u=1/8\).
The minimum of the left sum in (8) divided by \(W\) is at most
\[
 \frac{p}{2(p-1)(1-u)}
 \left[\left(\frac1{256}+\frac{19}{0.98p^2}\right)\log p+
 \frac{255\log 8+\log(8/7)}{0.98p^2}\right]<0.019 .
\]
Indeed \(D\le W/256,\ r/W\le19/(0.98p^2)\).
The last comparison already holds with logarithms replaced by
\(5.55,2.08,0.14\), respectively, upper bounds verified by the
positive exponential series through degree 20. Taking \(u=1/W\)
instead gives the asymptotic assertion. \(\square\)

### What the estimate still needs

Excluding (8) uniformly from depth nineteen would imply the
all-divisible induction in these caps. To force the initial \(1!\), below \(p\)
the nine anchors already pay \(-1\) modulo \(p\) without using
index 1. For a higher finite precision partition the indices
backwards from a positive multiple \(N=p^r\), using the above
terminal cover and descending to the first ordinary layer. At
each earlier endpoint \(Y\) of depth \(j\ge2\) the width is
strictly less than \(p^j\le Y\), so the first layer stays free.
Ordinary layers after the first pay one digit each. Forward payment
therefore gives sums containing \(1!\) of arbitrarily high valuation.
A subsequential limit of their binary choices has zero \(p\)-adic
sum by divisibility of the tails, and positivity precludes a
finite support.

The bound (8) is a necessary condition for a first failure.
Even a character realizing it would leave open whether the target
can be paid. The finite path calculation controls the distribution
of lift counts in much shorter windows. It neither rules out (8)
nor guarantees 257 lifts at every prescribed label. A bound that
starts at a larger cutoff would also require the intervening depths.
