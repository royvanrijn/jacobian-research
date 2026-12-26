# Recovering blocks of boundary digits from sparse matched spectra

Suppose a binary lift misses a prescribed target at a prescribed
multiple of \(257^r\). At a cut where the list of large matched
coefficients is short, a single matched path must have exponentially
small phases at almost every remaining spare site. Two consecutive
factorials then read a block of the actual boundary by centered
integer lifting and one modular division.

The length of a readable block can exceed the number of corrupt
observations. In this range one can predict from right to left by
majority, without being told which sites are corrupt. This gives
a restriction on an individual boundary even when its valuation
is greater than \(r\). It does not show that the predictions fail.

## Setting and available observations

Use the [polynomial caps and payment law](ERDOS_404_POSITIVE_FILTER_CUT.md#the-physical-allocation).
In particular \(p=257,\ J(i)=v_p(i!),\ R_0=19,\ R_{j+1}=R_j^3\)
and \(R=R_j\le r<R^3\). Assume the binary covers through \(s=R-1\)
at every divisible boundary in their specified caps \(U_d\).
The [finite base](ERDOS_404_DEPTH18_UNIFORM.md) ends at eighteen.
Take \(N>0,\ p^r\mid N\) and write
\[
 a=\lceil9\log_p R\rceil,\quad W=p^a,\quad A=N-W,\quad
 P=p^{\lceil a/3\rceil},\quad X=N-2P,\quad w_n=n!/A!,
 \quad D=J(W-1),\quad Q=p^{D+r}.
\]
All estimates are for sufficiently large \(a\). Positions are
specified by their distances from \(N\). Each layer has \(p\)
sites beginning at a multiple of \(p\).

**Lemma (Frequent spare pairs).** One can take the law of the
[exposed pairs proposition](ERDOS_404_POSITIVE_FILTER_CUT.md#the-physical-allocation)
with an enlarged pool of spare pairs \(n,n+1\) in \([A,X)\).
Every interval of \(T\) whole layers there contains at least
\(T/2-O_p(a^{10})\) pool pairs. The location of these pairs
can be determined from the low boundary digits known at \(X\).

**Proof.** In unmarked blocks retain the earlier construction.
Each such block is a positive multiple of
\(S=p^{\lceil\log_p a\rceil+2}\) sites long and loses only its
first \(S/p\) sites. Intersecting with the specified interval,
these startups cost at most \(T/p+O(S)\) layers in total, allowing
two partial blocks.

In each maximal marked piece pay backwards in the sense of the
[cap placement](ERDOS_404_MATCHED_FREQUENCY_PATHS.md#a-pool-and-a-single-law-for-every-suffix).
More precisely, reserve a cap for the last jump, then do the
same up to its left endpoint, continuing until the piece is
exhausted. Pay the resulting labels in forward order. The piece
has length \(\max(S,U_j)\) at its final jump of depth \(j\).
Its left cut is aligned to this length, a power of \(p\) dividing
the final endpoint. Every interior cap fits since its depth
\(d\) has \(p^d\) dividing the distance from the left cut.
For jumps of depth one use only offsets \(2,\ldots,11\) in
the preceding layer. Their normalized residues \(i!\bmod257\)
give the whole digit by subset sums, as checked below.
Leave \(0,1\) spare on these layers. Choose one such mask per
label uniformly on the piece as before. No Fourier bound used
a damping estimate on marked pieces.

Caps of depth at least two meeting the interval cost at most
\[
 T\sum_{d=2}^{a}U_d/p^d+O_p\left(\sum_{d=2}^{a}U_d\right)
                    < T/100+O_p(a^{10})
\]
layers. Indeed their endpoints are spaced by at least \(p^d\)
at depth \(d\), and \(U_d\le p^d\). Use \(U_d=pd\) through
eighteen and \(U_d\le\min(pd^9,p^{d/2})\) afterwards.
This proves the count. One can also avoid computing the
partition when choosing probes. Take all layer starts outside
the first \(S/p\) positions in **every** aligned \(S\)-cell
and outside every possible interior cap of depth at least two
in \((A,X]\). This smaller pool has the same lower bound,
by the same two counts. We use this deterministic pool below.
The alignments and interior depths follow from \(p^r\mid N\)
and \(a<r\). The original damping pairs and all estimates for
the law remain valid.

## A common exceptional set from signed removal

Fix the law \(\lambda\) just constructed. Increase the bound
\(H=W^{0.63+o(1)}\) if necessary to have \(H\ge W^{0.63}\).
Use \(e(x)=\exp(2\pi i x)\) and \(\|x\|\) for circular distance
to zero. For the prescribed target \(y\) and a layer cut
\(A\le B\le X\) use the [matched coefficients](ERDOS_404_POSITIVE_FILTER_CUT.md#a-test-at-every-cut-of-the-same-target)
\[
 \Phi_B(v)=\sum_{k\equiv v\bmod p^{b(B)},\ k\bmod Q}
       e(-ky/Q)\widehat\lambda(k),\qquad b(B)=r+J(N-1-B).
\]
List the classes \(v\bmod p^{b(B)}\) with \(p^{r-s}\nmid v\)
and \(|\Phi_B(v)|>p^{-4H}\). Write \(m\) for the list size
and \(I\) for all sites of the deterministic pool in \([B,X)\).
If \(y\) is missed, the list is nonempty. Every class on it
extends to a full frequency \(k\) with matched magnitude
above \(p^{-12H}\) at every earlier layer cut through \(A\).

**Lemma (A common set of tiny phases).** Suppose \(y\) is
missed. Give the listed classes positive integer budgets \(L_v\)
with \(\sum_v L_v<H\). Some nonempty sublist \(\mathcal V\)
has a set \(E\subseteq I\) of fewer than \(|\mathcal V|\)
sites such that
\[
           \|v w_n/Q\|<p^{-L_v}
           \qquad(v\in\mathcal V,\ n\in I\setminus E).          \tag{1}
\]
Every extension of a listed class has the same phases there.

**Proof.** Join each class to all sites where its displayed
inequality fails. A matching covering the list would allow
one [signed factor](ERDOS_404_SPARSE_PHASE.md#from-phases-to-a-list-of-frequency-classes)
per class on its assigned site. For \(z=e(vw_n/Q)\) the factor
\[
                   (\delta_{w_n}-z\delta_0)/(1-z)
\]
has mass one, kills this class and has variation at most
\(p^{L_v}\) by \(|1-z|\ge4\|vw_n/Q\|\). Here all pool weights
are divisible by \(Q/p^{b(B)}\). The product under convolution
is supported on legal pool masks and has variation below \(p^H\).
For every such shift \(x\), failure gives
\[
                0=1+\sum_{p^{r-s}\nmid v}\Phi_B(v)e(vx/Q).
\]
The absolute mass of the unlisted terms is at most \(p^{-H}\)
by the sum of square roots bound for the law. Integrating the
identity against the complex product would therefore leave
one plus a term of modulus strictly less than one. This is
impossible. The alternating path argument for a maximum matching
now gives a sublist with fewer neighbors than classes. Its
neighborhood is \(E\). All sites in a factor are physical
alternatives, and complex coefficients enter only the proof.

## Reading an entire block

Take \(L_v=L\) in (1), with \(mL<H\), \(L\to\infty\) and
\(L=o(P)\). Choose one of the resulting classes and a matched
extension \(k\). Write \(t=r-v_p(k)\), so \(s<t\le r\).
For any integer \(1\le l\le p^{\lfloor L/4\rfloor}\) with
\(p\nmid l\) define the local state at a layer cut \(Y\le X\) by
\[
 u_Y=t+J(N-1-Y),\qquad
 \beta_Y=\frac{lk}{p^{r-t}}\frac{w_Y}{p^{J(Y)-J(A)}}
                      \pmod {p^{u_Y}}.
\]
The state records \(N,\beta_Y\bmod p^{u_Y}\), with \(Y\)
specified by its distance from \(N\). The numerator is a unit.
We have \(u_Y\ge J(2P-1)\gg_p P\), so all these unit states
are distinct even at \(X\). Only the source \(k\) is asserted
to have matched mass.

**Lemma (Two-site reconstruction across a jump interval).**
Let \(B\le n<Y\le X\) be layer cuts. Suppose the pool pair
at \(n\) avoids \(E\), \(d=J(Y)-J(n)\) and \(d+a\le L/2\).
Then the state at \(Y\) determines the actual state at \(n\)
by two centered lifts and a unit division. It also determines
every intervening layer state.

**Proof.** Put \(v=u_Y-a\) and
\[
                 T=\prod_{j=n+1}^Y (j/p^{v_p(j)}).
\]
The incoming state determines \(T\bmod p^v\). Indeed the
factor of largest valuation loses at most \(a\) known digits
and all divided factors are integral. The cost in precision
is the maximum valuation, independent of the sum \(d\).
Since \(u_n=u_Y+d\), the incoming state gives both
\[
                   \beta_n=\beta_Y/T,\qquad
                   (n+1)\beta_n\pmod {p^v}.
\]
The phases of the two sites at frequency \(lk\) are the
corresponding quotients by \(p^{u_n}\) modulo one. By (1)
their distances are less than \(p^{-3L/4}\). Thus the centered
numerators at full precision have magnitudes below
\(p^{u_n-3L/4}<p^v/2\) for large \(L\). Centering the **known**
residues modulo \(p^v\) already gives those two signed integers.
Taking their ratio modulo \(p^{u_n}\) recovers \(n+1\), hence
\(N\) at the new precision. For \(n\le Z\le Y\) the unit product
from \(n\) to \(Z\) loses at most \(J(Z)-J(n)=u_n-u_Z\)
digits. It therefore transports the recovered numerator to
every intervening cut. This proof includes \(p^{r+1}\mid N\).

## Voting without the exceptional positions

**Theorem (Block prediction at a sparse cut).** Suppose the
prescribed lift fails. At any cut with \(m\le W^\kappa\) take
\[
  0<\kappa,\quad 0<\ell<1/3,\quad \kappa+\ell<0.63,\quad
  L=\lfloor W^\ell\rfloor,\quad T_0=\lfloor L/(8a)\rfloor .
\]
From a single matched source there are
\((1-1/p)p^{\lfloor L/4\rfloor}\) distinct unit states at \(X\)
which all predict the same new boundary digits on \([B,X)\)
by the following rule. Use consecutive blocks of \(T_0\) layers
starting at the right. Stop when fewer than two blocks remain
at the left. The number of attempted blocks requiring the actual continuation
as extra input is at most \(8m/T_0\), on one set common to all
states. In particular the total length in digits charged for the
unread and exceptional blocks is \(O(a m+L)\).

If \(\kappa<\ell\), no attempted block requires extra information.
For example \(0.31,0.315\) work for \(\kappa,\ell\). For
\(0.365,0.26\), at most \(W^{0.105+o(1)}\) attempted blocks require
extra information and the total charged length is at most
\(W^{0.365+o(1)}\). These estimates concern the sparse side of
the [one-change argument](ERDOS_404_POSITIVE_FILTER_CUT.md#one-change-of-family).
The dense side can still use the damping pairs there.

**Proof.** The exponents allow (1) with common budget \(L\).
To read the block ending at \(Y\), take all deterministic
pool pairs in the **next** block to its left. Each pair attempts
reconstruction followed by transport to the cut between the blocks. The
readable range condition holds since \(d+a\le 2aT_0+a\le L/2\).
A vote is for the joint state, including the boundary digits.
An invalid outcome counts as a failed vote. Use the strict majority if it exists.

There are at least \(T_0/2-O_p(a^{10})\ge T_0/4\) voters.
If fewer than \(T_0/8\) of their pairs meet \(E\), the strict
majority is correct simultaneously for every stated multiple
by the reconstruction lemma. The voting sets at successive
steps are disjoint, proving the bound on bad blocks. Supply
the true joint continuation there before proceeding. No test
for detecting a wrong majority is assumed. The unread left
end costs at most \(2aT_0\) digits, and the other charges cost
at most \(8am\). When \(m=o(T_0)\), all attempted steps are
correct with no information on the locations in \(E\).

One may take the first cut from \(A\) where \(m\le W^\kappa\).
If there is none, the dense argument runs to \(X\). Otherwise
apply this theorem on the right, and use the distinct matched
paths at the preceding cut on the left, charging the crossing
layer as before. If the sparse cut is at \(A\), only the sparse
argument is needed.

## Scope of the test

At a given sparse cut one can falsify the necessary condition by
finding an assignment as in the proof of (1), or by excluding
the majority continuations for all candidate sources. The
large set of multiples is highly correlated. A single successful
prediction can account for many of them. The estimates give no
exclusion yet for arbitrary boundaries or for the possibility
that the lists remain large everywhere. The terminal strip
\([X,N)\) supplies initial data, and the proof assumes all earlier
covers through \(s\). The all-depth lift remains open.

Run the [integer checks](verify_erdos404_phase_bands.py) from
the repository root.

    python3 research/factorial/verify_erdos404_phase_bands.py

They check the ordinary anchor set, signed removal on legal masks,
the loss of precision at a depth-two interior jump, recovery in
the presence of an incorrect vote, and the exponent choices.
They do not construct a global failed target.
