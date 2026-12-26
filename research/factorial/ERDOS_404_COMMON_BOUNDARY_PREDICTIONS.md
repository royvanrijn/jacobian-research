# Reconstructing the same boundary from many factorial frequencies

At \(p=257\) a sufficiently small phase error determines **both**
the next boundary digits and the next frequency digits, across an
interior jump of **any** depth \(g\). It suffices to inspect \(O_p(g)\)
sites and allow error of order \(g^{-3}\) in squared distance.
The test uses the two competing boundary values exactly. This gives
two consequences.

* In a window of width \(W\) in the binary induction, a failed lift
  would force \(\gg W^{9/25}\) distinct frequency paths to predict
  the same boundary digits at every step outside **one common set**
  of \(o(W)\) digits. These include signed combinations of the
  matched frequencies. The combinations need not themselves have
  large Fourier coefficients.
* Under the earlier covers, the exponent in the
  [boundary search](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#testing-the-early-boundary-digits-on-a-shorter-interval)
  for *all* potential failed boundaries drops from
  \(O_p(W^{99/100}\log^3 W)\) to \(O_p(W^{385/512}\log^4 W)\).
  The corresponding search restricted to an initial string can
  be much shorter.

The first assertion concerns one prescribed \(N\) and a missed
target, subject to the earlier covers. It leaves open whether the
predictions can agree this often. A sparse exception set may still
contain the obstruction to [Erdős #404](ERDOS_404_FACTORIAL_SUMS.md).

[Wang and collaborators, version 11, Part XXI](https://isitsolved.com/journal/2612.01935/erdos-404-v11-simultaneous-fourier-peaks-subexponential)
describe reconstruction from exceptional rows. Their peak result
uses \(p\ge2^{100}\) and \(H\ge100\), and their adjacent-row
exclusion extends the row depth from \(2H\) to \(2H+2R\).
We use the idea of comparing two putative lifts. Here the number
of adjacent sites varies with the actual jump. The argument below
does not use their formalization or assume a fixed maximum jump.

## An integer combination detecting a difference

Write \(J(m)=v_p(m!)\) and \(\|x\|\) for distance to the nearest
integer. The same notation applies to \(\mathbb Q_p/\mathbb Z_p\)
via the identification with rational classes modulo one of
\(p\)-power order. At a positive jump depth \(g\) put
\[
 h=1+\lceil\log_p g\rceil,\qquad L=L_g=p^h,\qquad
                  pg\le L\le \min(p^2g,p^g).
\]
For \(v_p(Y_1)=v_p(Y_2)=g\) use the ring
\[
 \mathcal R=\mathbb Z_p[X]/((X-Y_1)(X-Y_2)),\qquad
 F_i(X)=\prod_{k=1}^i(X-L+k),\quad 0\le i\le L .
\]
This includes \(Y_1=Y_2\). At \(X=Y\), \(F_i\) is the
factorial weight at site \(Y-L+i\) in \((Y-L)!\) units.
Write \(B=F_L=XC\), \(C=F_{L-1}\).
Multiplication by a polynomial \(D\) in the ring has determinant
\(D(Y_1)D(Y_2)\), as seen in the basis \(1,X-Y_1\).
Thus \(C\) and \(F_{L-p}\) generate the same ideal, since all
the intervening factors are units.

**Lemma (Detecting a character at two centers).**
If a nonzero additive character \(f:\mathcal R\to\mathbb Q_p/\mathbb Z_p\)
vanishes on \(B\mathcal R\), then for some signed integers \(c_i\)
\[
 \left\|f\left(\sum_{i<L}c_iF_i\right)\right\|\ge 1/3,\qquad
             \sum_{i<L}c_i^2\le p^{13}g^3.                       \tag{1}
\]
The coefficients here are only a test on phases.

First prove the weaker squared bound \(4p^8g^6\) for all \(g\).
If \(f\) vanishes on \(X\mathcal R\) then it factors through
\(\mathcal R/(X)=\mathbb Z_p/(Y_1Y_2)\). The integers \(F_i(0)\)
have alternating signs and magnitudes
\((L-1)!/(L-1-i)!\). The [mixed-radix construction](ERDOS_404_TERMINAL_MASK_DIAMETER.md#a-short-terminal-interval)
with digits of the corresponding signs and absolute values at most
\(L\) gives the integers from zero through \((L-1)!-1\).
Indeed the successive radices are \(L-1,L-2,\ldots,1\).
Here \((L-1)!\ge p^{2g}\) by grouping the factors of \((pg-1)!\)
into \(g\) consecutive groups, each containing at least \(p-1\)
factors. Thus we can reach a character value of distance at least
\(1/3\), since a nontrivial cyclic image contains such a value.
The squared cost is at most \(L^3\le p^6g^3\), sufficient for
both bounds.

Otherwise \(f_X(D)=f(XD)\) is nonzero and vanishes on
\(F_{L-p}\mathcal R\). Take the first positive multiple \(i\) of
\(p\) such that it vanishes on \(F_i\mathcal R\). Then \(i\le L-p\)
and
\[
 j=v_p(Y_1-L+i)=v_p(Y_2-L+i)=v_p(L-i),\qquad 1\le j<h .
\]
On \(F_{i-p}\mathcal R\) the induced character is nonzero and the
last layer has just one nonunit factor, \(X-L+i\).
The quotient by this factor is cyclic of order \(p^{2j}\) by
substitution \(X=L-i\). Hence some multiple of \(F_{i-p}\) by
an integer in \([0,p^{2j})\) has \(f_X\)-value of distance at
least \(1/3\). Multiplying back by \(X\) uses the identity
\[
                  XF_k=(L-k-1)F_k+F_{k+1}.                         \tag{2}
\]
This costs at most \((L+1)^2p^{4j}\le4p^8g^6\) in squared norm,
since \(p^j\le p g\). This proves the weak bound.

Now at that same \(i\), take the entire interval of length \(L_j\)
ending there. It fits since \(p^j\mid i\) and \(L_j\le p^j\).
Translate the variable to \(X'=X-L+i\), so the new centers
both have valuation \(j\). Apply the weak bound to the character
\(D\mapsto f_X(F_{i-L_j}D)\) in this translated ring.
It is nonzero by the choice of \(i\), and vanishes on the ideal
of the shorter product. The output combination for \(f_X\) in
the original basis has squared norm at most \(4p^8j^6\).
Multiplication by \(X\) now costs a factor at most \(L+1\)
in Euclidean norm by (2), and all sites still fit since \(i\le L-p\).
Use \(j^6\le64^{j-1}\le p^{j-1}\le g\), from \(j\le2^{j-1}\).
The new squared cost is at most \(16p^{12}g^3\le p^{13}g^3\).
This proves (1).

## A deterministic prediction at any interior jump

Use a width \(T=p^c\), \(p^r\mid N>0\), \(c<t\le r\).
The character has order \(p^{D_T+t}\), where \(D_T=J(T-1)\).
Read whole layers from the right, with the last layer already read.
At \(Y=N-l\), \(p\mid l,\ 0<l<T\), use the incoming state
\[
             u=t+J(l-1),\qquad (N,\beta)\bmod p^u .
\]
Here \(\beta\) is the local unit numerator in \(Y!\) units.
Indeed the order of the character on the suffix is \(p^u\) by
\(v_p(N-i)=v_p(i)\) for \(0<i<T\). In particular
\(g=v_p(Y)=v_p(l)<c\). Adding the next layer increases \(u\)
by \(g\). The interval of length \(L_g\) ending at \(Y\) fits
since \(p^g\mid Y-(N-T)\), and \(Y>N-T\).

Inspect that whole interval. Put \(d=g+J(L_g-1)\), its precision
before the suffix. A descendant state \((N',\alpha)\bmod p^{u+d}\)
has \(N'\equiv N\bmod p^u\), \(Y'=N'-l\), and
\[
           \alpha B(Y')/p^d=\beta\bmod p^u .                     \tag{3}
\]
Conversely each such lift gives a consistent state, ignoring for
this test any further restrictions on \(N'\). All intervening
states follow from the same multiplication rule. There are exactly
\(p^{2d}\) choices, since \(B(Y')/p^d\) is a unit.
Define the squared error on this interval by
\[
   \Delta(Y',\alpha)=\sum_{i<L_g}
       \left\|\frac{\alpha F_i(Y')}{p^{u+d}}\right\|^2,\qquad
                \lambda_g=\frac{1}{36p^{13}g^3}.
\]

**Proposition (Unique prediction of the boundary and frequency).**
At most one descendant in (3) has \(\Delta<\lambda_g\).
Given the incoming state, finding that descendant or certifying
its absence takes polynomial time in \(T+r\), with \(p\) fixed.

Suppose two distinct descendants have centers \(Y_1,Y_2\) and
numerators \(\alpha_1,\alpha_2\). Use their ring from (1).
The functional
\[
 f(D)=\frac{\alpha_1D(Y_1)-\alpha_2D(Y_2)}{p^{u+d}}\bmod\mathbb Z_p
\]
is nonzero by testing \(1\), then \(X\) if the numerators agree.
It vanishes on \(B\mathcal R\) since \(Y_1\equiv Y_2\bmod p^u\)
and (3) fixes the incoming numerator. Thus (1) and Cauchy–Schwarz
give
\[
 \frac13\le \sqrt{p^{13}g^3}
       \left(\sqrt{\Delta(Y_1,\alpha_1)}
                         +\sqrt{\Delta(Y_2,\alpha_2)}\right).
\]
This excludes two small errors. The search uses exact rational
comparisons and \(p^{2d}=p^{O_p(g)}=\operatorname{poly}_p(T)\)
since \(g<c\). This two-center comparison is exact even if the
incoming precision is shorter than twice the added precision.

Call the first \(g\) new digits of the predicted \(N'\), together
with the numerator pulled forward to \(Y-p\), the prediction
at \(Y\). It may be undefined. The look ahead into earlier layers
is only for testing. A binary mask is never required to contain
multiple copies of a site.

## The cost of the exceptions

For a path let \(E\) bound the sum of squared distances to integers
of the individual phases on the window, or just on its nonterminal
layers. All local errors use exactly these phases by (3).
A prediction can fail only at a window with
\(\Delta\ge\lambda_g\). The \(L_g\)-windows are aligned powers
of \(p\), so any two are disjoint or nested.
The maximal failing windows are disjoint and satisfy
\[
           \sum_{\rm maximal}g^{-3}\le36p^{13}E .               \tag{4}
\]
A whole such window uses \(d=O_p(g)\) digits on each axis.

**Theorem (Listing the paths from their exceptional intervals).**
Given the incoming state at the terminal layer's left end, the
number of possible full pairs of boundary and numerator at energy
at most \(E\), \(E\ge1\), is at most
\[
                   p^{O_p(E\log^4(2+T/E))}.                     \tag{5}
\]
They can be listed in this time times a polynomial in \(T+r\)
for an integer budget \(1\le E\le T\). For larger budgets one
can simply count all pairs. The same bound applies if one stops
at a layer cut with the same window and energy hypothesis on
the full path.

Here are explicit coding and search rules. Take
\(G=\lceil 2\log_p(2+T/E)\rceil\). Transmit both strings of
lift choices through all windows of depth greater than \(G\).
Their positions depend only on offsets. They cost at most
\[
               O_p\left(T\sum_{g>G}g p^{-g}\right)=O_p(E)
\]
digits, using the \(T/p^g\) bound on the number of endpoints.
For the remaining exceptional windows transmit the locations of
the maximal ones of depth at most \(G\) and both strings of choices
through them. By (4) there are at most \(36p^{13}EG^3\)
locations, and the sum of their depths is at most
\(36p^{13}EG^4\). Specifying the locations as a subset costs
\(O_p(EG^4)\) digits. Indeed, for \(s\) up to half of \(T\),
the sum of the binomial coefficients through \(s\) is at most
\((eT/s)^s\) for \(s\ge1\). Take the integer upper bound for
the size, or use \(T\) bits if that bound exceeds \(T/2\).

Within all transmitted intervals read the actual successive lift
choices, with \(p^{2g}\) options at a single step of depth \(g\).
Everywhere else compute the prediction and advance just one
layer. Even if its look ahead overlaps a later transmitted interval,
the actual path is among the tested descendants and has small
error there. Thus it is uniquely recovered. Enumerate these codes,
reject inconsistent paths and check the energy at the end.
Repeated outputs may be removed by sorting. This proves (5).

### Consequence for the all-boundary search

Use the binary induction with \(R=19\cdot2^i,\ R\le r<2R\),
\(a=\lfloor R/2\rfloor,\ W=p^a\). Fix \(r\le v\le v+m\le J(W-1)+r\)
and prescribe the low \(v\) digits of \(N\) including divisibility
by \(p^r\). Assume the [all-divisible covers through depth \(a\)](ERDOS_404_INTERIOR_MASS.md#law-induction-and-scale).
For sufficiently large \(a\), a superset of the possible failures
projected onto the next \(m\) digits has size at most
\[
       p^{O_p(B_*\log^4(2+(v+m)/B_*))},\qquad
                 B_*=r+(v+m)^{385/512}.                         \tag{6}
\]
The time bound is the same up to a polynomial in \(v+m\).
One can take the better of this and
[the earlier bound (12)](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#testing-the-early-boundary-digits-on-a-shorter-interval).

Indeed take \(T=p^c\) the least power with \(J(T-1)\ge v+m\),
capped at \(W\). The shorter-window proof there, through its
amplitude threshold, shows that failure forces at least one
frequency of order \(p^{D_T+t}\), \(c<t\le r\), with amplitude
under the full binary law at least
\(p^{-4(r+\lceil T^{385/512}\rceil)}\).
By the [empty mask and singleton bound](ERDOS_404_FREQUENCY_TREE.md#a-searchable-spectrum-at-the-actual-boundary)
this gives energy \(O_p(B_*)\) as \(T=O_p(v+m)\).
Explicitly if \(\delta=1/(p^3 2^{29})\), the absolute amplitude
is at most \(\exp(-2\delta^2\sum\sin^2(\pi\theta_i))\) for the
individual phases \(\theta_i\), and
\(4\|\theta_i\|^2\le\sin^2(\pi\theta_i)\).
One may use the integer budget
\(p\delta^{-2}(r+\lceil T^{385/512}\rceil)\), capped at \(T\).

For each \(t\), the initial boundary is fixed modulo \(p^t\) and
there are at most \(p^t\) initial numerators. Complete a path at
precision \(D_T+t\) by at most \(r-t\) further boundary digits,
checking the prescribed prefix and projecting. This gives (6)
using (5), even when the prescribed digits are all zero.

## Distinct unit frequencies from signs

We need an anti-concentration bound in a cyclic group of prime
power order. The integer analogue is the Sárközy–Szemerédi
theorem, as stated in [Nguyen and Vu, Theorem 1.2](https://arxiv.org/pdf/1004.3967v2#page=2).
Its integer hypothesis would not justify reduction of all signed
sums modulo a power of 257. We give the needed version using
Fourier level sets.

**Lemma (A sign sum of distinct units).**
Let \(M=p^b,\ b\ge1\), let \(z_1,\ldots,z_k\) be distinct units
modulo \(M\), and take independent fair signs \(\sigma_i\).
Every atom of \(\sum_i\sigma_i z_i\bmod M\) has probability
\(O(k^{-3/2}+1/M)\).

For \(s\bmod M\) write
\(D(s)=\sum_i\|2s z_i/M\|^2\).
Fourier inversion bounds every atom by
\(M^{-1}\sum_s\exp(-2D(s))\), using
\(|\cos(\pi x)|\le \exp(-2\|x\|^2)\).
For \(1\le l\le k/100\) let \(S=\{s:D(s)\le l\}\) and
\(h=\lfloor\sqrt{k/(100l)}\rfloor\). Then \(D\le k/100\)
throughout \(hS\), the \(h\)-fold sumset, by the triangle
inequality for \(\sqrt D\). In particular
\[
      \operatorname{Re}\sum_i e^{2\pi i\,2s z_i/M}\ge k/2
                       \quad(s\in hS).
\]
Thus \(|hS|\le4M/k\) by orthogonality and distinctness.
Also \(hS\) has trivial stabilizer. Otherwise it contains a
nontrivial subgroup since it contains zero. Every summand
has zero average on that subgroup, since \(2z_i\) is a unit.
This contradicts the displayed inequality.
By [Kneser's theorem, DeVos, Theorem 1](https://arxiv.org/pdf/1303.3539),
\(|hS|\ge h(|S|-1)+1\). Each earlier sumset has trivial stabilizer
too, since a period persists under addition. Therefore
\[
              |S|/M\le 1/M+O(\sqrt l/k^{3/2}).
\]
Sum with weights \(\exp(-2(l-1))\) for integral \(l\) through
\(\lfloor k/100\rfloor\), bounding the rest by
\(\exp(-2\lfloor k/100\rfloor)\). This proves the lemma.

## Many predictions on the same boundary

Use the binary schedule above, now with the earlier all-divisible
binary covers through \(s=R-1\). The verified base is
[through eighteen](ERDOS_404_DEPTH18_UNIFORM.md). Let
\[
 P=p^{\lceil a/2\rceil},\quad X=N-2P,\quad
 F=J(W-1)+r,\quad \xi=385/512,\quad k=\lfloor W^{6/25}\rfloor .
\]
An incoming state at \(X\) uses the \(X!\) units and the precision
\(u_0=t+J(2P-1)\) of the suffix at order \(p^{J(W-1)+t}\).

**Theorem (Simultaneous reconstruction at a prescribed failure).**
Suppose any one target modulo \(p^F\) is missed on \([N-W,N)\)
in \((N-W)!\) units for some positive \(p^r\)-divisible \(N\).
For all sufficiently large \(a\), there is a common \(s<t\le r\)
and a choice of \(k\) matched paths at that order with distinct
incoming numerators at \(X\). On the earlier part \([N-W,X)\)
the following is necessary.

There is one set of exceptional layers, of combined jump length
\[
          O_p\bigl(W^{385/512+6/25}\log^5 W\bigr)=o(W),           \tag{7}
\]
outside which all the chosen paths give the same prediction of
the new boundary digits. Moreover at least a quarter of the
\(2^k\) signed combinations of the paths have unit numerator and
give this very prediction at **every** unexceptional layer.
They supply \(\gg k^{3/2}\gg W^{9/25}\) different unit states at
\(X\) which remain distinct as we move left. In all cases the
predictions are the actual boundary digits and the predicted
numerator is the actual continuation of the corresponding path.

**Proof.** By the [matched path theorem (6)](ERDOS_404_INTERIOR_MASS.md#the-fine-shell-at-a-prescribed-failure)
there are more than \(W^{129/512}\) frequencies, distinct modulo
\(p^{r+J(2P-1)}\), with total sine-squared energy \(O_p(W^\xi)\)
each. There are \(r-s=O_p(\log W)\) possible orders. Since
\(6/25<129/512\), retain \(k\) at one order. Divide their
numerators by \(p^{r-t}\) and pass to \(X!\) units by multiplying
by the same unit. This gives distinct unit numerators \(z_i\)
modulo \(p^{u_0}\). At any earlier cut the restriction back to
\(X\) recovers them by (3).

For site \(n\) let \(\theta_{in}\) be the centered phase in
turns on path \(i\), and \(A_n=\sum_{i=1}^k\theta_{in}^2\).
Thus \(\sum_n A_n=O_p(k W^\xi)\).
For random signs, with probability at least \(3/4\) one has
simultaneously
\[
             \Big|\sum_i\sigma_i\theta_{in}\Big|^2
                      \le 2\log(8W)\,A_n\qquad\text{for all }n.   \tag{8}
\]
Indeed the exponential moment at argument \(z\) is at most
\(\exp(z^2 A_n/2)\) by \(\cosh x\le\exp(x^2/2)\).
Optimizing the two tails gives failure probability at most
\(1/(4W)\) per site. The zero-variance case is automatic.
Independently of this bound, at least half the signs give a unit
sum modulo \(p\), by fixing all but the first sign. Hence at
least a quarter satisfy both requirements. By the sign lemma
and \(p^{u_0}\gg k^{3/2}\) these give the claimed number of
distinct states. The signed combinations here are operations on
characters only. All selected originals use the actual disjoint
payment and spare pool of the matched path theorem.

Declare an endpoint \(Y\le X\) exceptional if
\[
        2\log(8W)\sum_{Y-L_g\le n<Y}A_n\ \ge\ \lambda_g,
                      \qquad g=v_p(Y).
\]
Only right endpoints of layers in \([N-W,X)\) are tested.
The left sides bound the error on each original path and each
selected signed combination, by (8) and reduction modulo one.
On every unexceptional layer apply the unique prediction to
each incoming state. Equation (3) is linear in the numerators
at fixed boundary, so each signed path has a valid extension
along that same boundary. The predictions must agree there.
For the maximal exceptional intervals the argument of (4)
gives \(\sum g^{-3}=O_p(k W^\xi\log W)\).
Each costs \(O_p(g)\) digits and \(g\le a\), proving (7).
This completes the proof.

### Scope of the test

The prediction uses the incoming numerator and the boundary
digits already read. It does not read the proposed next digit.
At a step with unequal or undefined predictions at least one path
pays a local error. To exclude failure it would suffice to force
more such steps, weighted by jump length, than (7) permits for
every possible matched collection. The theorem does not show
this. For example negating a path preserves its local errors and
its boundary predictions. The sign count controls coincidences of
numerators, without proving any independence of their predictions.
A proof for all sufficiently large depths would still need a
finite bridge from eighteen. No conclusion of infinite
divisibility follows.

## Why testing only the deep jumps cannot work

The following example uses the genuine factorial weights at two
boundaries. It extends the small-height observation behind the
[two-frequency test](ERDOS_404_FRACTAL_UNCERTAINTY_TRIAL.md#the-two-frequency-test-at-the-resultant-scale)
to a sequence of tests with the same frequencies throughout.

**Proposition (Simultaneous agreement at all deep interior jumps).**
Take the schedule and cut \(X\) above, with either \(N=p^r\) or
\(N>0\) divisible by \(p^F\). Fix \(s<t\le r\). Prescribe any
\(k\) unit numerators at \(X\). For all large \(a\), they have
full frequency extensions giving the correct, common boundary
predictions at every interior layer end \(Y\) with
\[
 N-W<Y<X,\qquad v_p(Y)\ge b,\qquad
             b=\lceil\log_p(4p^3 r^2)\rceil .                   \tag{9}
\]
The extensions also work for every signed combination with unit
numerator. No assumption on earlier covers is needed. The price
is that this construction gives no small-error guarantee in the
gaps between the tested intervals.

Indeed put \(B=p^b\) and \(H=p\lfloor B/(2p^2r)\rfloor\). For
large \(a\), both \(N-W\) and \(X\) are multiples of \(B\), and
\[
        2\max_{g\le a}L_g\le H\le B/(2pr).
\]
Process \(Y=X-B,X-2B,\ldots,N-W+B\) in order, extending each path
to the cut \(Z=Y-H\). Denote the previous cut by \(Z'\), initially
\(X\). The distance \(Z'-Z\) is at least \(B\), so the additional
precision \(d=J(Z')-J(Z)\) is at least \(B/p\). If the old
precision is \(u\), the next numerator in \(Z!\) units is prescribed
only modulo \(p^u\) by multiplying back through the unit part of
\(Z'!/Z!\), as in (3). Choose its least nonnegative representative
\(\alpha<p^u\), now at precision \(u+d\).

For each \(0\le i<H\), the weight \((Z+i)!/Z!\) has an integer
representative of magnitude at most \(p^{ri}\) modulo \(p^{u+d}\).
At the first boundary use the actual factors, each at most \(p^r\).
At the other use the factors with \(N\) replaced by zero,
since \(u+d\le F\) and the distances are at most \(W<p^r\).
Hence on the whole strip \([Z,Y)\) every individual phase has
distance at most
\[
                      p^{rH-d}\le p^{-B/(2p)} .
\]
This estimate persists on extending to any earlier cut, by the
restriction rule for frequencies. A signed combination costs at
most a factor \(k\) in distance. Even \(H k^2 p^{-B/p}\) is
smaller than \(\lambda_a\) for large \(a\), since \(B\gg_p r^2\)
and \(\log k=O_p(r)\). Thus every tested interval in the last
half of the strip, including the one ending at \(Y\), passes
the unique prediction test. Finish the paths arbitrarily to
\(N-W\). This proves (9).

These are extensions of arbitrary incoming numerators, with no
claim about their matched Fourier amplitudes. The conclusion
prevents an exclusion using only the selected steps and the
incoming numerators. It leaves the global error bound on each
path and the signed matching at the prescribed target available
for a stronger argument.

## Exact checks

Run the [integer checks](verify_erdos404_common_boundary_predictions.py)
from the repository root with Python 3.12.

    python3 research/factorial/verify_erdos404_common_boundary_predictions.py

The checker exhausts the \(257^2\) simultaneous lifts at one
ordinary step with incoming precision 512. The only low-error
pair has new boundary digit zero and numerator one. At a depth-two
step with \(t=r=4\), it compares two different boundary lifts
through 66,049 sites. It finds an active earlier layer at offset
65,535 and checks the signed combination in (2) against direct
factorial evaluation. It also checks the exponent margins and a
small sign distribution with opposite pairs. These are regression
tests. The growing-depth statements are proved analytically.
