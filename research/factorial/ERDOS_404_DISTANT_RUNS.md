# Distant factorial runs and the exceptional choices of their common units

At \(p=257\) consider the exact recurrence before a prescribed
multiple of \(p^r\). Two runs of length
\(m\sim\sqrt W/\log W\) may now be separated by as much as
\(W/\sqrt{\log W}\). This exceeds the length of the uninterrupted
pieces in the [construction with broken links](ERDOS_404_BROKEN_LINKS.md#placement-of-the-cuts).
We obtain two bounds.

* At almost every pair of starts the fraction of lifts passing
  **both** distance tests is at most \(W^{-(0.74-o(1))m}\) at
  the exponent \(0.37\). The lifts use the same digits for both
  runs. The count is at the left run, with the intervening
  frequency digits included in the state.
* Choose \(k=\lfloor W^\theta\rfloor\) pairs in advance,
  \(0.13<\theta\le 0.5\). Allow a common change of unit within
  each pair, affecting only the last \(o(W)\) digits. For at
  most a fraction
  \[
                 W^{-(2(\theta-0.13)-o(1))km}                    \tag{1}
  \]
  of these vectors can **any** divisible boundary and fine
  frequency satisfy the absolute distance budget for failure.
  Under the earlier covering hypothesis this bounds the fraction
  of vectors that can miss any binary target at any boundary.
  At \(\theta=1/2\) it gives \(\exp(-(0.74-o(1))W)\).

The second bound takes a union over all boundary values. It
gives a necessary restriction at a single missed target even
if the boundary has been chosen exceptionally. For the genuine
factorials the vector is prescribed. We do not exclude that
vector from the exceptional set.

## Normalization and choices of sites

Use the [polynomial schedule](ERDOS_404_RECIPROCAL_DEFICIT.md#a-legal-allocation-chosen-at-the-prescribed-boundary).
Take \(R\) in the cubing sequence starting at 19, \(s=R-1\),
\(R\le r<R^3\), \(a=\lceil9\log_p R\rceil\), \(W=p^a\).
For \(p^r\mid N>0\) put
\[
 A=N-W,\quad J(i)=v_p(i!),\quad D=J(W-1),\quad F=D+r,\quad
 Q=p^F,\qquad w_i=i!/A!\quad(A\le i<N).
\]
Throughout the proof \(\log\) without a base is natural.
For \(s<t\le r\) take a unit \(z\bmod p^{D+t}\).
The phases \(x_i=z w_i/p^{D+t}\bmod1\) have exact denominators
\(p^{u_i(t)}\) with \(u_i(t)=t+J(N-1-i)\). This holds for
all higher valuations of \(N\) because \(a<r\).
Write \(\|x\|\) for circular distance in turns.

Let \(S=p^{\lceil\log_p a\rceil+2}\) and take \(B_0\) to be
the smallest power of \(p\) at least \(\max(S,pa^9)\). Put
\[
 m=B_0\left\lfloor\frac{\sqrt W}{B_0\log W}\right\rfloor,\quad
 G=\left\lceil\frac{W}{(\log W)^{1/4}}\right\rceil,\quad
 K=\lfloor W^{0.371}\rfloor .
\]
Use two runs \([n,n+m)\), \([n+T,n+T+m)\) in the first
half \([A,A+\lfloor W/2\rfloor)\), where
\[
                     W^{3/4}\le T\le W/\sqrt{\log W}.           \tag{2}
\]
Set \(u=u_n(t)\), \(g=G-(r-t)\). Then \(g\sim G\),
\(u-g=u_n(r)-G>0\), and
\[
 v_p(w_{n+T}/w_n)=O_p(T+a)=o(g),\qquad
                   m^2\log W=o(g).                              \tag{3}
\]
Indeed \(u\gg_p W\) on this half and we count multiples of
each \(p\)-power in the gap.

Above any prescribed unit prefix modulo \(p^{u-g}\), lift \(z\)
uniformly through \(u\) digits. The joint vector of phases on the
two runs, allowing also multiplication on the second run by any
fixed unit \(\eta\), has the form of a fixed translation plus
\[
 \frac{v}{p^g}
 \left((U_i(N))_{i<m},\ (\eta B(N)V_i(N))_{i<m}\right),\qquad
 v\bmod p^g\ \text{uniform},                                    \tag{4}
\]
where the subscripts start at zero and, writing \(b=N-n\),
\[
 U_i(X)=\prod_{j=1}^i(X-b+j),\quad B=U_T,\quad
 V_i(X)=\prod_{j=1}^i(X-b+T+j).
\]
The initial factorial unit permutes \(v\). In particular (4)
keeps the intervening product exactly, with its valuation.

## Relations across a long gap

Consider integer relations with coefficient bound \(2K\),
\[
 P=\sum_{i<m}c_iU_i,\qquad H=\sum_{i<m}e_iV_i,\qquad
                  P(N)+\eta B(N)H(N)=0\bmod p^g.                 \tag{5}
\]
We will use the cancellation of the long product in the
[two-run determinant argument](ERDOS_404_OVERLAPPING_RUNS.md#eliminating-the-gap).
For the second step we use the rational interpolation idea of
[Huxley, Section 2, Lemma 2.1](https://www.impan.pl/shop/en/publication/transaction/download/product/83110).
Here the degrees grow. We use integer-valued polynomials, extra
unknowns and a comparison with the translate by one to get
a height estimate. All the interpolation bounds follow below.

**Lemma (Sparse leading positions at nearly linear separations).**
For each prescribed \(N,W\) there is one interval of \(o(W)\)
left starts to discard. Outside it, uniformly in (2), \(t\) and
the choice of the fixed unit \(\eta\), neither component of a
nonzero relation (5) vanishes, and there are only \(o(m)\)
distinct leading indices of \(P\) among those relations.
Consequently the number of relations with coefficient bound
\(K\) is \(W^{o(m)}\).

**Proof.** There is one complex point \(\xi\) at which every
comparison determinant \(P H'-P'H\) of relations on the same
pair with the same unit and order vanishes. Single nonzero
components of relations with the other component zero vanish
there too. Indeed collect all such nonzero polynomials over
all pairs, units and orders. Each has degree at most \(2m\),
is bounded by \(\max(W,|X|)^{(2+o(1))m}\) at complex \(X\),
and at \(N\) is divisible by \(p^{(1-o(1))G}\). The loss for
a single \(H\) is at most \(v_p(B(N))\) by (3). In the
determinant \(\eta B(N)\) cancels without division.
The common point proof in the cited argument applies since
\(G/(m^2\log W)\to\infty\). Explicitly the multiplicative
height \(M_W(f)=|\operatorname{lc}(f)|\prod_\zeta\max(W,|\zeta|)\)
over the roots with multiplicity is bounded by the maximum
modulus on the circle. An irreducible factor \(f\) of any
one collected polynomial then has
\(v_p(f(N))>3m\log_p M_W(f)\), by weighted averaging over
factors including content. It cannot be constant. Every
resultant against \(f\) has valuation at least the smaller
of the two evaluation valuations, exceeding the logarithm
base \(p\) of the upper bound \(M_W(f)^{(2+o(1))m}\) for its
magnitude. Use \(\log_p M_W(f)\le(2+o(1))m\log_p W\) here.
Thus any root of \(f\) works. If there are no polynomials to
collect take \(\xi=0\).

Discard starts with \(Z=|\xi-b|< W/(\log W)^{1/4}\).
Then \(T/Z\le(\log W)^{-1/4}\) and both runs have factors
of modulus between \(Z/2\) and \(2Z\) at \(\xi\). If the last
nonzero coefficient of \(P\) is \(c_j\), a geometric series
gives
\[
                     P(\xi)/U_j(\xi)=c_j+O(K/Z),                \tag{6}
\]
and similarly for \(H\). Thus there can be no single-component
relation. All nonzero relations on a given pair with fixed
unit and order have the same nonzero ratio \(P(\xi)/H(\xi)\).

### From a dense set of positions to an approximate geometric progression

Suppose along a subsequence some such pair has at least
\(\delta m\) different leading positions in the first component,
for a fixed \(\delta>0\). Set
\[
 L=\lceil 20\log W/\log\log W\rceil,\qquad d=2000 L,\qquad
 n_* = d+L+1,\qquad J_*=\lceil 2000 n_*/\delta\rceil .
\]
All are \(o(\log W)\). Partition the first component into
intervals of \(J_*\) indices. One whole interval has at least
\(\delta J_*/2\) positions for large \(W\). Choose one relation
per such position. Write its leading indices as \(j_0+h,k_h\),
with \(j_0\) the least chosen first index.

We have \(k_h=k_0+h\). By the common ratio and (6) the
modulus of
\[
       \frac{U_{j_0+h}(\xi)/U_{j_0}(\xi)}
            {V_{k_h}(\xi)/V_{k_0}(\xi)}
\]
lies between \((5K)^{-2}\) and \((5K)^2\). The factor bounds
first give \(|k_h-k_0|=O(J_*+1)\). A mismatch of increments
now costs at least \(Z\exp(-O(J_*+1))\) in the ratio or
its inverse, greater than \((5K)^2\).

Let \(a_h,b_h\) denote the two leading coefficients and set
\(u_0=\xi-b+j_0,\ v_0=\xi-b+T+k_0\). Exchange the two
components and \(u_0,v_0\) if necessary to have
\(|a_0|\le |b_0|\). Write \(\rho=v_0/u_0\). Since \(T\gg m\)
with \(T/m\to\infty\),
\[
          |\rho-1|\asymp T/Z,\qquad |\rho-1|\le 4T/Z .
\]
The common ratio gives, for a fixed \(0<|\lambda|\le2\),
\[
 \frac{a_h+O(K/Z)}{b_h+O(K/Z)}
      =\lambda\prod_{j=1}^h\frac{v_0+j}{u_0+j}.
\]
The bound at zero gives the stated size of \(\lambda\).
After extracting \(\rho^h\), the remaining product is
\(1+O(J_*^2T/Z^2)\), since the ratio at each step divided by
\(\rho\) differs from one by \(O(jT/Z^2)\). Hence
\[
                 |a_h-\lambda\rho^h b_h|
                         \le K W^{o(1)}/Z.                      \tag{7}
\]
Factors \(\exp(O_\delta(J_*))\) are always \(W^{o(1)}\).

### Integer interpolation and the shift by one

Split \(\max(|a_h|,|b_h|)\) into bands
\([W^{j/1000},W^{(j+1)/1000})\) for integers \(0\le j<372\).
One band contains at least \(n_*\) positions. Use exactly
\(n_*\) of them and let \(H_*\le W^{0.372}\) be the upper
endpoint. We construct polynomials \(A_*,C_*\) of degrees
at most \(d\) with integer coefficients in the basis
\(\binom{x}{i}\), each coefficient of magnitude at most
\(H_* W^{0.001}\), satisfying
\[
                      b_h A_*(h)=a_h C_*(h)                     \tag{8}
\]
at these positions. Neither polynomial will be zero.

Indeed there are \(v=2d+2\) unknown integers and the matrix
entries are at most \(H_* 2^{J_*}\) in magnitude. Map all
coefficient vectors from \(\{0,\ldots,B_*\}^v\) to the left
sides minus the right sides of (8), using
\(B_*=\lfloor H_* W^{0.001}\rfloor\).
There are at most \((1+2v H_* 2^{J_*}B_*)^{n_*}\) images.
This is less than \((B_*+1)^v\) eventually, since
\(n_* /(v-n_*)=2001/1999+o(1)\) and
\(0.372(2001/1999-1)<0.001\).
Take a nonzero difference. If one polynomial vanishes identically
the other has more roots than its degree and must also vanish.

At each selected position the vector of the two evaluations
is a scalar multiple of \((a_h,b_h)\) by a factor at most
\(W^{0.002+o(1)}\) in magnitude, using the lower endpoint
of the band and the binomial basis bound. Therefore
\[
            |A_*(h)-\lambda\rho^h C_*(h)|
                          \le K W^{0.002+o(1)}/Z .               \tag{9}
\]
We extend (9) to all integers \(0\le h\le 2d+1\).
First replace \(\rho^h\) by
\[
                P_L(h)=\sum_{j=0}^L \binom h j(\rho-1)^j .
\]
For \(0\le h\le J_*\) the error is at most
\(2^{J_*}(4T/Z)^{L+1}\le W^{o(1)}/Z^2\).
Indeed \(\log(Z/(4T))\ge(\log\log W)/4-O(1)\) and
\(\log Z\le\log(Z/(4T))+\log(4W)\). This also treats arbitrarily
large \(Z\). Now \(A_*-\lambda P_L C_*\) has degree less than
\(n_*\). Interpolate from the selected positions. In increasing
order, position \(i\) starting at zero has Lagrange denominator
at least \(i!(n_*-1-i)!\) in absolute value. The total amplification
for arguments in \([0,J_*]\) is at most
\((2J_*)^{n_*-1}/(n_*-1)!=W^{o(1)}\).
Undo the replacement, using
\(|C_*(h)|\le H_* W^{0.001+o(1)}\). This proves the extension.

Finally form the polynomial
\[
              A_*(x+1)C_*(x)-\rho A_*(x)C_*(x+1).
\]
At integers \(0,\ldots,2d\) the two approximations (9) cancel
the geometric terms. Its magnitude is at most
\[
               K H_* W^{0.003+o(1)}/Z
                             \le W^{0.746+o(1)}/Z.
\]
Write \(i,j\) for the actual degrees of \(A_*,C_*\). Taking
the forward difference of order \(i+j\) at zero costs at most
\(2^{2d}=W^{o(1)}\). Its exact value is \(1-\rho\) times
\(\binom{i+j}{i}\) times the two nonzero integer leading
binomial coefficients. Its magnitude is therefore at least
\(|1-\rho|\gg T/Z\), impossible by (2).

This proves uniform sparsity. Restrict a relation of height \(K\)
to the coordinates of the first component that occur as leading
positions at height \(2K\). The difference of two relations with
the same restriction cannot have a leading position or be a
nonzero single component. Thus the restriction is injective
and the count is \((2K+1)^{o(m)}=W^{o(m)}\). \(\square\)

## Distance tests at a prescribed prefix

**Theorem (Two distant runs tested on the same lift).**
Let \(V=W^{\gamma+o(1)}\) with \(0<\gamma\le0.37\). Require
the sum of distances to zero on each run in (4) to be at most
\(m/V\). Outside the interval of discarded starts, above
every unit prefix modulo \(p^{u-g}\), the joint fraction is at
most
\[
                            W^{-(2\gamma-o(1))m}.               \tag{10}
\]
The bound holds for every fixed translation in (4). It also
holds for the fraction of states through \(u_{n+m}(t)\)
admitting a common continuation through \(u\). In the latter
count the state is taken just after the **left** run. The
digits between the two runs are already in it.

**Proof.** By summation over \(v\), a nonnegative trigonometric
polynomial of coordinate degrees at most \(K\) averages in (4)
to at most \(W^{o(m)}\) times its integral on the torus. Each
Fourier coefficient is bounded by the integral and only the
relations of height \(K\) contribute. Apply the
[grid argument](ERDOS_404_OVERLAPPING_RUNS.md#cost-of-a-second-pass-in-the-same-frequency-digits)
with \(b_*=\lceil V\rceil\). For completeness, on each run
the absolute centered grid indices after nearest rounding sum
to at most \(3m\), giving at most \(2^m\binom{4m}m\) boxes.
The function
\[
       \left|b_*^{-1}\sum_{h=0}^{b_*-1}\exp(2\pi i h x)\right|^2
\]
is at least \(4/\pi^2\) within \(1/(2b_*)\) of zero and has
integral \(1/b_*\). Multiplying translates at the box centers
bounds each box probability by
\(W^{o(m)}(\pi^2/(4b_*))^{2m}\). This proves (10).
The loss to count states admitting extensions is at most
\(p^{u-u_{n+m}(t)}=\exp(O_p(m+a))\), absorbed in (10).
\(\square\)

In particular, at a missed genuine target under the
[absolute distance theorem's hypotheses](ERDOS_404_RECIPROCAL_DEFICIT.md#moving-from-free-sites-to-all-sites),
take disjoint consecutive runs of length \(m\) on the first
half and any allowed grid separation \(T\). For \(1-o(1)\)
of those pairs a single legal spectrum gives mass
\(\ge 1/2-o(1)\) to the joint event of (10) at the left
cut with \(\gamma=0.37\). Indeed, take the total distance
budget \(E=W^{0.63+o(1)}\) for the half of that spectrum and
\(V=W/(E\log W)\). For each character in this half at most
\(O(1/\log W)\) of the runs exceed \(m/V\), and each run is
used at most twice. Average over those characters and discard
pairs losing more than \(1/\sqrt{\log W}\) of the mass, as
well as the exceptional starts. The law is common to all
separations. This statement concerns the joint law of order
and state, without asserting a lower mass on every prefix.

## Counting exceptional choices of the units across all boundaries

Fix \(0.13<\theta\le1/2\), \(k=\lfloor W^\theta\rfloor\).
Choose \(k\) pairs satisfying (2) by offsets from \(A\).
Require all \(2k\) runs to be disjoint, aligned to \(B_0\),
with the left starts mutually spaced by at least \(W/(10k)\).
Such choices exist. For example take
\(b_0=B_0\lfloor W/(8k B_0)\rfloor\), left starts \(A+2j b_0\)
for \(0\le j<k\), and a common separation equal to the nearest
odd multiple of \(b_0\) to \(W/(2\sqrt{\log W})\). Here
\(b_0\gg m\) and \(b_0=o(W/\sqrt{\log W})\).

For each pair \(j\) with left start \(n_j\) let
\[
           \Lambda_j=1+p^{u_{n_j}(r)-G}v_j,\qquad
                   0\le v_j<p^G.                                \tag{11}
\]
Multiply the weights of **both** runs by \(\Lambda_j\) modulo
\(Q\). Use unchanged weights elsewhere. Each vector \(v\)
is fixed in advance and uses the same offsets and multipliers
at every boundary, since \(u_{n_j}(r)\) depends only on the
offset. The changed weights still agree through \(F-G\) digits,
by \(v_p(w_i)=F-u_i(r)\) and monotonicity. Only the steps
entering and leaving selected runs can change. All steps within
them retain their actual ratios.

**Theorem (Simultaneous restriction on unit choices).**
For any prescribed \(E=W^{0.63+o(1)}\), the fraction of vectors
\(v\) in (11) admitting even one \(p^r\)-divisible boundary and
one fine frequency with
\[
                  \sum_{i=A}^{N-1}\|x'_i\|\le E                 \tag{12}
\]
is at most (1). Here \(x'_i\) are the phases with the indicated
multipliers. This assertion requires no earlier covers.

Under the binary covering hypothesis through \(s\) at the
polynomial caps, the same bound (1) holds for the fraction
of vectors for which **any** \(p^r\)-divisible boundary misses
**any** target modulo \(Q\) in the modified binary problem.
Consequently all remaining vectors work simultaneously for all
these boundaries and targets. This is a result about the family
of unit choices. The original weights correspond to \(v=0\).

**Proof.** First ignore all phases on the selected runs. We
bound the number of possible **unmodified** phase paths meeting
the remaining distance budget. We claim that their entire list,
including the order, can be fixed independently of \(v\) and
has size at most
\[
                    p^{O_p(r+km+E a^5)} .                       \tag{13}
\]
We give the coding details because using a uniform lift in
place of a prescribed incoming state between the runs would
not justify (1).

Read the original recurrence from right to left in \(p\)-site
layers. Use the
[joint prediction of boundary and numerator](ERDOS_404_COMMON_BOUNDARY_PREDICTIONS.md#a-deterministic-prediction-at-any-interior-jump)
for \(W=p^a\), valid since \(t>s\ge a\). Transmit \(t\) and
the two initial residues modulo \(p^t\) at \(N-p\), at cost
\(O_p(r)\) digits. At an interior jump \(Y=N-l\) of depth
\(j=v_p(l)\), the incoming state is the boundary and the
local unit numerator in \(Y!\) units modulo \(p^{t+J(l-1)}\).
There are at most \(p^{2j}\) joint lifts across that layer.
If the sum of squared distances on the
\(L_j=p^{1+\lceil\log_p j\rceil}\le p^2 a\) sites just before
\(Y\) is below \(1/(36p^{13}j^3)\), the prediction determines
the lift uniquely from this state.

Transmit the lift at every jump whose look ahead intersects
a selected run, whether or not its error is small. The total
cost is \(O_p(km)\), by summing the jump depths on \(2k\)
intervals of length \(m+O_p(a)\) and using (3)'s count of
multiples. For the other windows squared distance sums are
bounded in aggregate by \(O_p(a E)\), since any site occurs
in \(O_p(a)\) windows and squared distance is at most distance.
There are therefore \(O_p(a^4 E)\) windows where the prediction
threshold is not met. Transmit their positions and lifts,
using \(O_p(a)\) digits each. Everywhere else the prediction
applies. These instructions recover the unmodified path,
including the digits across all selected runs. In particular
the terminal state of the reconstruction specifies \(N,z\)
modulo \(p^{D+t}\), enough to evaluate the path. This proves
(13) by counting the codes. We may choose one actual boundary
representative for each realized code.

For each listed path choose the \(v_j\) independently and
uniformly. On its \(j\)-th pair the variation of the phases is
exactly (4) with \(\eta=1\). Indeed the order removes \(r-t\)
of the \(G\) digits and the starting numerator is a unit.
This calculation is for a **fixed** path. Its transformations
on distinct pairs are independent even though the same \(z\)
and the same boundary occur everywhere.

Set \(V=km/(E\log W)=W^{\theta-0.13+o(1)}\). If (12) holds,
at most \(k/\log W\) pairs have a run exceeding \(m/V\).
The interval removed in the sparse leading positions lemma
costs \(o(k)\) further pairs by the spacing condition. For
all remaining pairs apply (10). Allowing \(2^k\) choices of
which pairs to keep gives for this path an upper bound
\[
                2^k W^{-(2(\theta-0.13)-o(1))m(k-o(k))}.
\]
The logarithm of (13) is \(o(km\log W)\), since \(r<W^{1/3}\)
and \(km=W^{1/2+\theta+o(1)}\). A union bound proves (1).

### Checking the earlier-cover implication

We verify the absolute distance budget for these changes. We
use the [payment argument between cuts](ERDOS_404_BROKEN_LINKS.md#checking-the-physical-payments)
only for the transfer of unit-scaled blocks. The last-depth
and extra divisibility assumptions of the modified example
there were needed to *manufacture a miss*. Here we start
from a miss and leave the terminal part unchanged.

In the [allocation with common charges](ERDOS_404_RECIPROCAL_DEFICIT.md#a-legal-allocation-chosen-at-the-prescribed-boundary)
the last \(p^{\lceil a/3\rceil}\) sites, including the earlier
cover through \(s\), are untouched. On the preceding sites
force an additional mark on the cell ending at each interior
run cut, leaving the starting endpoint alone. Every marked
interval has length a power of \(p\) dividing \(B_0\) for
large \(a\). Indeed the cell length is \(S\)
and a cap exceeding it has length a power of \(p\) at most
\(pa^9\). The interval is aligned to its own length.
No marked interval can straddle a multiple of \(B_0\), so
each cut stays a block boundary when keeping maximal marked
intervals. Each remaining greedy block also lies within a
single constant multiplier. The added cost in the count of
pieces and common excluded sites is \(O_p(k B_0)\), absorbed
by \(W^{0.63+o(1)}\).

Consequently every payment piece keeps its full projected
coverage or its normalized collision bound, by unit multiplication.
Payments still concatenate with their actual units. The same
disjoint allocation bounds hold for each permitted template
assignment, with the original common digit charges on the
unscaled pieces. For the fixed template 7 used to list small
phases, split at the at most \(4k\) added cuts. Its normalized
collision bound through the interior precision costs at most
\(p^{(4k+1)a+\sum b_i}\), using the original charges \(b_i\)
on each piece after the first \(a\) digits, then multiplying
the bounds. This extra logarithmic cost is again negligible.

These are precisely the inputs used in the
[selection of a common spectrum](ERDOS_404_BROKEN_LINKS.md#checking-the-common-spectrum).
The reciprocal deficit gives small total distance on free
sites, the template 7 list has logarithmic size at most
\(W^{0.63+o(1)}\), and choosing the payment templates by chunk
retains a fixed fraction of every larger distance sum before
deducting common exceptions. Those steps use the bounded
chunk sizes and disjointness and are unchanged by multiplying
every weight within a piece by a unit. Thus a miss implies
(12) for a uniform budget \(E=W^{0.63+o(1)}\). The first
assertion applies. \(\square\)

## A single adjustable step at higher valuations

**Corollary (One step at a range of highly divisible boundaries).**
Fix \(0.63<\sigma<1\). Take
\(m_0=B_0\lfloor W^\sigma/B_0\rfloor\) and
\(g_0=\lceil(m_0+2)\log_p W\rceil\).
Restrict to all \(N>0\) with \(p^{g_0}\mid N\).
Change only the ratio at \(A+m_0\) by a unit factor
\[
             \big(1+p^{F-g_0-r}v\big)^{-1}\pmod Q,\qquad
                   0\le v<p^{g_0+r}.
\]
That is, keep the prefix unchanged and multiply the whole
remaining suffix by this factor. With the earlier covers as
above, the fraction of these values \(v\) permitting a miss
anywhere in this boundary family is at most
\[
                       W^{-(\sigma-0.63-o(1))m_0}.              \tag{14}
\]
Again the ratio at \(v=0\) is prescribed in the original problem.

**Proof.** Multiply the whole modified list by the inverse of
the displayed factor. This permutes targets and frequencies
and leaves only a change on the first \(m_0\) terms, by
\(1+p^{D-g_0}v\). The payment and distance argument uses
just one additional cut. Ignore that prefix when listing
unmodified paths. The cost in (13) becomes
\(p^{O_p(r+m_0+E a^5)}\) since the prefix can be transmitted
in full, with \(E=W^{0.63+o(1)}\) as before.

On that prefix, random \(v\) gives a lift of length \(g_0+t\)
at order \(p^{D+t}\). There is no nonzero relation of height
\(K\) on this lift. Indeed, by
[regularity at extra divisibility](ERDOS_404_LINKED_INTERVALS.md#a-short-relation-test-uniform-in-the-start),
reduction through \(g_0\) digits evaluates the relation at
zero. Its last nonzero term dominates its predecessors, and
its magnitude is below \(m_0 K W^{m_0-1}<p^{g_0}\).
Use the one-run grid argument with \(V=m_0/E\). Since
\(\sigma-0.63<0.37\), the coordinate degrees fit within
\(K\), giving the bound in (14) for a fixed path. The path
count costs \(\exp(o(m_0\log W))\), proving (14). \(\square\)

## The prescribed products

There is a direct interpretation of the test on the genuine
weights. In a code of (13), the local numerator at the right
run is the one at the left run multiplied by
\(B(N)/p^{v_p(B(N))}\), reduced to the right precision.
For each pair form the set of \(v_j\) for which both tests
succeed on that code. Except at the discarded starts its
density is at most \(W^{-(2(\theta-0.13)-o(1))m}\).
A genuine miss forces **one code** for which almost all of
these small sets contain **zero**. Thus success of the genuine
induction would follow from excluding this specific incidence
for all admissible codes and bridging any finite gap after
[depth eighteen](ERDOS_404_DEPTH18_UNIFORM.md).

The count alone cannot exclude it. In particular the long
product cancels in the comparison determinants. Their sparsity
estimate even allows an arbitrary fixed relative unit on the
second run. The actual value of the product is still needed
in the translations of (4) when checking membership of zero.
The exceptional fraction (1) does not give a probability
bound for that deterministic membership.
