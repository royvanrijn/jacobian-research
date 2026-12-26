# Positive filters at a movable cut in a factorial window

At \(p=257\), assume the earlier binary covers in the
[polynomial schedule](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps).
Fix **one** positive \(p^r\)-divisible boundary and **one** target.
A failed lift in width \(W\) would force the following structure.

* One payment law projects exactly uniformly onto the coarse group.
  It leaves two spare sites in every layer outside
  \(W^{0.63+o(1)}\) sites. A separate pair measures the phases.
* At **each** layer cut, either many distinct frequency classes have
  appreciable signed mass after matching, or one such class has small
  total circular distance on the **whole remaining spare pool**.
  The latter bound is on the sum of distances, with no squaring.
* One may split the window into two consecutive intervals. Except
  on jumps of total length \(O_p(W^{0.995+o(1)})\), each interval
  has at least \(W^{0.5475-o(1)}\) distinct states predicting the
  actual new boundary digits. Either interval may be empty. The
  states can change at the split, but each family stays distinct
  throughout its own interval.

More generally the state exponent can approach \(0.555\) from
below. The previous [square-root estimate](ERDOS_404_KLOOSTERMAN_JUMP.md#consequences-at-one-target)
has a single family throughout. The new estimate strengthens the
number of required predictions on long intervals at the price of
one possible change of family. Neither bound excludes agreement.

## The physical allocation

Use \(J(n)=v_p(n!)\), \(R_0=19,\ R_{i+1}=R_i^3\),
\(R=R_i,\ R\le r<R^3,\ a=\lceil9\log_p R\rceil,\ W=p^a\),
\(s=R-1\). Through \(s\) assume all-label binary coverage at every
positive multiple of \(p^d\), at depth \(d\), in the caps \(U_d=pd\)
for \(1\le d\le18\), and \(U_d=p^{\lceil9\log_p R_j\rceil}\) for
\(R_j\le d<R_{j+1}\). The [base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md)
supplies the initial cases. As usual the precision in a cap at \(Z\)
is \(J(Z-1)-J(Z-U_d)+d\) in \((Z-U_d)!\) units.

Fix \(p^r\mid N,\ N>0\), and set
\[
 A=N-W,\quad w_n=n!/A!,\quad D=J(W-1),\quad F=D+r,\quad
 Q=p^F,\quad q=p^{D+s},\quad h=r-s.
\]
Use \(A\le n<N\), and \(Z\) below for the random sum of the \(w_n\).
All interior valuations use \(v_p(N-l)=v_p(l)\) for \(0<l\le W\),
since \(a<r\). Put \(P=p^{\lceil a/3\rceil}\), \(X=N-2P\).
We have \(U_s\le P\), \(r<P\) and \(P=O_p(W^{1/3})\).
A layer starts at a multiple \(n\) of \(p\) and has sites
\(n,\ldots,n+p-1\).

Write \(e(t)=\exp(2\pi i t)\), \(\|t\|\) for distance to an integer,
and \(\widehat\lambda(k)=\mathbb E_\lambda e(kZ/Q)\).
All asymptotic statements are for large \(a\).

**Proposition (A uniform coarse law with two exposed pairs).**
There are a law \(\lambda\) on legal binary masks, a set of
usable layers in \([A,X)\), and a bound \(H=W^{0.63+o(1)}\),
independent of the target, with the following properties.

1. \(Z\bmod q\) is uniform. At most \(H\) physical sites in
   \([A,N)\) are outside the usable layers.
2. In each usable layer offsets \(0,1\) are free in every mask,
   so all subsets of the resulting pool \(\mathcal P\) may be
   added. Offsets \(2,3\) form a second set \(\mathcal D\)
   of independent fair bits independent of all other choices.
3. At the full precision,
\[
  \sum_{k\bmod Q}|\widehat\lambda(k)|^{1/2}\le p^H,\qquad
  |\widehat\lambda(k)|\le
          \exp\left(-2\sum_{n\in\mathcal D}\|kw_n/Q\|^2\right).   \tag{1}
\]

**Proof.** Partition \([A,X)\) as in the
[interior payment proof](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
using the [improved sliding costs (6)](ERDOS_404_KLOOSTERMAN_JUMP.md#three-choices-of-the-sliding-cut).
Here \(S=p^{\lceil\log_p a\rceil+2}\mid X\), since \(S\mid P\)
eventually. The partition has at most \(W^{0.63+o(1)}\) pieces.
The marked pieces have total length \(W^{0.63+o(1)}\) or less,
and each has a binary cover. Every remaining block consists of
whole \(S\)-cells with total sliding cost at most
\(\epsilon=p^{-3H_0}/8\), where
\(1\le H_0=O_p(a^{59/64}\log^2(2a))=o(a)\)
is the [startup bound](ERDOS_404_INTERIOR_MASS.md#from-digit-costs-to-a-uniform-probability).
Indeed marking at \(\epsilon/2\), enlarging a mark to its aligned
cap of length \(O_p(a^9)\) if needed and partitioning the remaining
runs greedily costs only \(p^{o(a)}\) in the count.

Use the [eight templates indexed from zero](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#the-finite-third-coordinate).
In an unmarked block keep **all** sites in its first \(S/p\)
positions for payment. Beyond those positions use only templates
2 and 3 for payment. This restricted set covers the block through
its entire precision \(d\). In fact under the full law on the
startup and just these two template laws afterwards, through
precision \(a\) the normalized probability of every label is still
at least \(p^{-H_0}\). The startup already reaches that precision.
Both payment templates run uninterrupted through the block.
For each one write \(C_i=p^i\Pr(V=V'\bmod p^i)\) for the normalized
collision of its sum in the block's initial factorial units. The
startup and continuation estimates give
\[
                C_d-C_a\le p^{H_0}(\exp(\epsilon)-1).
\]
Cauchy–Schwarz on the two templates therefore bounds the absolute
Fourier tail above precision \(a\) by \(2p^{H_0}\epsilon\).
This is less than \(p^{-H_0}/2\), proving the claim without any
restriction on the later bits of other templates.

On every piece use a uniform choice of one payment mask per label
at the piece's full precision. On \([X,N)\) do the same through
\(J(N-1)-J(X)+s\), using the
[terminal placement](ERDOS_404_POLYNOMIAL_WINDOWS.md#many-paths-after-matching-at-the-prescribed-target).
This uses just one earlier terminal cover. These choices are
independent. Paying from left to right gives a uniform distribution
modulo \(q\), since each new label is uniform after conditioning
on the earlier choices and multiplying by a unit.

Make all layers beyond the startup in unmarked blocks usable.
Both excluded length and the number of pieces are \(W^{0.63+o(1)}\)
or less, including \(2P\) at the terminal end. On each usable
layer add independent copies of templates \(4,5,6,7\) and fair
bits at offsets \(2,3\), independently of the payments. These
offsets belong to templates \(0,1\) respectively. Leave all
other unused sites at zero. This preserves uniformity modulo
\(q\) and leaves the pool untouched.

For any one of the four added templates on the usable part
of a block its normalized collision through the local precision
is at most \(p^{a+\epsilon}\) by the sliding bound on **subintervals**
and \(C_i/C_{i-1}\le p\) on its first \(a\) digits.
The omitted parts use at most \(W^{0.63+o(1)}\) digits altogether,
since each interior jump costs at most \(a\), and \(r<P\).
Charge those digits trivially. Normalized collisions multiply
as upper bounds on concatenation. Indeed a coincidence first
requires the lower match, and at any prescribed difference the
collision in the independent next block is at most that at zero
by Cauchy–Schwarz. Thus each template's squared amplitudes sum
to at most \(p^H\), increasing \(H\) within the stated bound.
Hölder with four equal exponents proves the first inequality
of (1). The fair bits give the second since
\(|\cos(\pi t)|\le\exp(-2\|t\|^2)\).

## Removing a list without a large coefficient

For a group of pool sites \(I\) put \(L_I(k)=\sum_{n\in I}\|kw_n/Q\|\).
[Nguyen and Vu, Theorem 2.5](https://people.math.osu.edu/nguyen.1261/cikk/classification.pdf)
bounds a sum of circular norms for an incomplete sequence
modulo a prime after a dilation and the removal of exceptional
terms. Our modulus is a prime power, and the frequencies here
are from a prescribed target. We use a direct allocation in
which the sites assigned to different frequencies can depend
on the entire list.

**Lemma (Simultaneous positive removal from total widths).**
For any list of \(m\ge1\) frequencies with \(L_I(k)\ge m\)
at each frequency, one probability law on subsets of \(I\)
annihilates the list. Its mass and total variation are both one.

**Proof.** In each of the \(m\) rows sort sites by nonincreasing
distance for that frequency. Form groups of \(m\) consecutive
sites, dropping the incomplete last group. All full groups
across the rows have distinct representatives. Indeed any
collection of \(l\) groups has \(ml\) incidences and each site
occurs at most \(m\) times, so the union has at least \(l\)
sites. To see sufficiency, take a maximum matching and follow
alternating edges from any unmatched group. Every reached site
must be matched, or the matching augments. Its matched group
is reached too, contradicting the union bound on the reached
groups.

For each row the representative of each full group has distance
at least the average of the next group with zero padding.
Including also the final partial group in this comparison, the
representatives in this row have total distance at least
\((L_I(k)-m/2)/m\ge1/2\). Apply the
[positive phase-width construction](ERDOS_404_BINARY_PREDECESSOR.md#removing-selected-frequencies-with-positive-laws)
on that row. Start with the negative centered phases selected
and toggle each bit once. The phase moves forward by steps
at most \(1/2\) turn. The starting point and the two bracketing
the first half-turn have no circular gap larger than half a
turn. Their convex hull contains zero, giving a probability
on at most three masks. Take the product of these laws on
the disjoint representatives. No phase denominator enters
the cost.

## A test at every cut of the same target

Use the law of (1). For each layer cut \(B\) from \(A\)
through \(X\) put
\[
 b(B)=F-J(B)+J(A)=r+J(N-1-B),\qquad I_B=\mathcal P\cap[B,X).
\]
Call a frequency fine when \(p^h\nmid k\). For fine \(v\bmod p^{b(B)}\)
set
\[
 \Phi_B(v)=\sum_{k\equiv v\bmod p^{b(B)},\ k\bmod Q}
                  e(-ky/Q)\widehat\lambda(k),\qquad
 \mathcal R_B=\{v:|\Phi_B(v)|>p^{-4H}\}.
\]
These are signed sums at the actual target \(y\). Orthogonality
first imposes \(Z=y\bmod p^{F-b(B)}\), with normalization by
the probability of that event, which is exactly \(p^{b(B)-F}\).
The values add under refinement towards \(A\). Call an extension
of \(v\) to \(k\bmod Q\) matched down to \(B\) if
\[
       |\Phi_C(k\bmod p^{b(C)})|>p^{-12H}
                    \quad\text{for all layer cuts } A\le C\le B .
\]

**Theorem (A wide spectrum or a narrow phase at every cut).**
If the target \(y\) is missed by the binary masks, then
\(\mathcal R_B\ne\varnothing\) at every cut. Every \(v\in\mathcal R_B\)
has a matched extension \(k\) with
\[
                   \sum_{n\in\mathcal D}\|kw_n/Q\|^2
                           \le 6H\log p .                         \tag{2}
\]
Moreover for \(m_B=|\mathcal R_B|\),
\[
                  \min_{v\in\mathcal R_B} L_{I_B}(v)<m_B .         \tag{3}
\]
The width is well-defined on the residue class. Thus the
reverse weak inequality at **one** cut would suffice for the
prescribed target.

**Proof.** Since \(q\) is the order of the coarse group and
\(Z\) is uniform there, all nonconstant coarse amplitudes vanish.
Every subset of \(I_B\) can be used with every mask of the law.
For each such shift \(x\), inversion at \(y-x\) therefore gives
\[
               0=1+\sum_{v\ {\rm fine}}\Phi_B(v)e(vx/Q).
\]
Every shift is divisible by \(p^{F-b(B)}\), as required for
the grouping. By (1) and subadditivity of the square root,
\(\sum_v|\Phi_B(v)|^{1/2}\le p^H\). The absolute mass outside
\(\mathcal R_B\) is at most \(p^{-H}<1\), so the list is nonempty.
If all listed widths were at least \(m_B\), average the identity
against the positive law in the lemma. The remaining mass cannot
cancel one, proving (3).

At any one cut the nodes of absolute value at most \(p^{-12H}\)
have total absolute mass at most \(p^{-5H}\). If every path
from \(v\) to a full frequency encountered such a node, sum over
the first encounters. By additivity,
\(|\Phi_B(v)|\le (W+1)p^{-5H}<p^{-4H}\) for large \(a\).
This gives a matched extension. At \(A\) it has absolute
amplitude greater than \(p^{-12H}\), so (1) gives (2).

The proof uses the same law at all cuts, regardless of which
list one attempts to remove. It never removes the union of
different lists with different laws. The strict comparison
in (3) is a necessary condition under failure. A small width
at a class need not itself prevent positive removal.

## Reading two sites per layer

For the common prediction below we need the two-center test
using only the two offsets that are actually controlled.
At an interior end \(Y\) with \(g=v_p(Y)\ge1\) write
\(L_g=p^{1+\lceil\log_p g\rceil}\). On \([Y-L_g,Y)\) keep offsets
\(\eta,\eta+1\) in each layer for either \(\eta=0\) or \(\eta=2\).
Use the [two-center notation](ERDOS_404_COMMON_BOUNDARY_PREDICTIONS.md#an-integer-combination-detecting-a-difference).
Thus \(L=L_g,\ F_i(T)=\prod_{j=1}^i(T-L+j)\), and for any two
candidate centers of valuation \(g\) use the ring
\(\mathcal R=\mathbb Z_p[T]/((T-Y_1)(T-Y_2))\).

**Lemma (Prediction from either adjacent pair).**
A nonzero character on \(\mathcal R\) trivial on \(F_L\mathcal R\)
has a test of distance at least \(1/3\) using only the indicated
offsets and integer coefficients of squared norm at most
\[
                        C_g=(p^2g)^{2p+4}.
\]
Consequently in the [unique prediction test](ERDOS_404_COMMON_BOUNDARY_PREDICTIONS.md#a-deterministic-prediction-at-any-interior-jump)
one may test only these sites, with squared-distance threshold
\(1/(36C_g)\) and strict inequality.

**Proof.** Write \(f\) for the character. If \(f\) kills
\(T\mathcal R\), it factors through substitution at zero
modulo \(p^{2g}\). The first tested value \(F_\eta(0)\)
is a unit there. For \(g=1\) multiply it by an integer
below \(p^2\) to reach distance at least \(1/3\).
For \(g\ge2\) the ratios between the successive
\(F_{ip+\eta}(0)\) are signed integers of absolute value
at most \(L^p\). The product of their absolute values through
the first tested site in the last layer is at least
\(2^{L-p}\ge p^{2g}\). Indeed each factor in the underlying
product is at least \(p-\eta\), and \(L\ge pg,\ p=257\).
Successive integer divisions with these radices, correcting
the signs of the coefficients, give every multiple of
\(F_\eta(0)\) with multiplier in \([0,p^{2g})\).
The squared cost is at most \(L^{2p+1}\le C_g\).

Otherwise \(f_T(D)=f(TD)\) is nonzero and is trivial on
\(F_{L-p}\mathcal R\), since the last factors before \(T\)
are units. Take the first positive multiple \(i\) of \(p\)
where \(f_T\) kills \(F_i\mathcal R\). On \(F_{i-p}\mathcal R\)
it factors through the quotient by \(T-L+i\), cyclic of
order \(p^{2j}\) with \(j=v_p(L-i)<1+\lceil\log_p g\rceil\).
Indeed \(v_p(Y_l-L+i)=j\) for both centers. The value
\(F_{i-p+\eta}\) still generates this additive quotient,
as the extra factors are units at \(T=L-i\).
Some multiplier below \(p^{2j}\) detects \(f_T\) there.
Use \(TF_k=(L-k-1)F_k+F_{k+1}\) with \(k=i-p+\eta\).
This uses just the two offsets and costs at most
\((L+1)^2p^{4j}\le C_g\) since \(p^j\le pg,\ L\le p^2g\).

For uniqueness subtract the two candidate phase functionals
as in the cited test. This difference kills \(F_L\mathcal R\)
by the common incoming state. It is nonzero for different
descendants by evaluating on \(1,T\). The coefficient bound
and Cauchy–Schwarz exclude two errors both below \(1/(36C_g)\).
No large integer coefficient is used on a physical mask.

## One change of family

Use the prediction convention of the two-center test. At order
\(p^{D+t}\), \(s<t\le r\), the state at \(Y\) consists of
\(N\) and the unit numerator in \(Y!\) units modulo
\(p^{t+J(N-1-Y)}\). A prediction supplies the next \(g=v_p(Y)\)
digits of \(N\) and the local numerator at \(Y-p\), using only
the incoming state and the small-error test on the earlier
interval. At an exceptional step the actual continuation can
be supplied separately.

**Theorem (More than square-root many predictions with one change of family).**
Fix \(0<\kappa<0.37\). If a target is missed, there is a cut
\(B\in[A,X]\) and a single exceptional set of layer ends in
\((A,X]\) of total jump length
\[
                        W^{0.63+\kappa+o(1)}\quad\text{or less}.   \tag{4}
\]
On each of the two intervals \([A,B),[B,X)\) of positive length
there are at least \(W^{3\kappa/2-o(1)}\) distinct unit states
at its right cut that stay distinct through the interval. Within
that family every state predicts the **same actual** new boundary
digits at each nonexceptional layer end, and its own actual next
numerator. The families may use different orders.

On the first interval the states come from signed combinations
of matched paths using (2). On the second they come from small
positive multiples of one matched path using (3). Only the source
paths are required to have signed mass. The possible terminal
strip \([X,N)\) has just \(O_p(P)\) digits, also within (4)
if charged in full. For \(\kappa=0.365\) the two exponents
in the statement are \(0.995\) and \(0.5475\).
For a power saving in (4) and more than a square root of
states take \(1/3<\kappa<0.37\).

**Proof.** Put \(K=\lfloor W^\kappa\rfloor\). Starting at \(A\)
move the cut right one layer at a time until the first \(B_0\)
with \(m_{B_0}\le K\). If there is no such cut, take \(B=X\)
and use \(K\) matched paths from distinct classes at \(X\)
on the first interval. In the crossing case take
\(B=\max(A,B_0-p)\). If \(B>A\), take \(K\) matched paths
from distinct classes at \(B\) for the first family.
Charge the layer ending at \(B_0\) as exceptional if
\(B_0>A\). The second family comes from \(B_0\) and uses
the actual lifts across that charged layer. If \(B_0=A\),
only the second family is used. There is no monotonicity
assumption on the list sizes.

For the first family write \(k_i\) for the chosen full
frequencies, \(t_i=r-v_p(k_i)\), \(t=\max t_i\).
In the units at \(B\), after division by \(p^{r-t}\) and
multiplication by the common factorial unit, the \(K\)
numerators are distinct modulo \(p^{t+J(N-1-B)}\).
At least one is a unit. Independent fair signs on these
numerators give maximum atom \(O_p((a/K)^{3/2})\)
by the [mixed-order argument](ERDOS_404_POLYNOMIAL_WINDOWS.md#signed-predictions-at-different-orders).
Indeed \(5a\) distinct valuations already give atom at most
\(2^{-5a}\), and otherwise some valuation has at least \(K/(5a)\)
terms. After division by the common power in that group the
order is at least \(p^{J(2P-1)}\gg K^{3/2}\), as needed for
the distinct-unit bound.

Let \(\theta_{in}\) be the centered phase of path \(i\) at
site \(n\), and \(A_n=\sum_i\theta_{in}^2\) for
\(n\in\mathcal D\). Thus \(\sum A_n\le 6KH\log p\).
The same exponential moment bound for signs gives probability
at least \(3/4\) that at every measured site the squared
signed real sum is at most \(2\log(8W)A_n\). At least half the
signs have a unit sum by conditioning off one unit. Their
intersection has probability at least \(1/4\), giving the
claimed count. These states use the offset pair \(2,3\).

For the second family take the narrow class at \(B_0\)
and one matched extension \(k\). Then
\[
        \sum_{n\in I_{B_0}}\|kw_n/Q\|< m_{B_0}\le K .
\]
Use the multiples \(lk\) for \(1\le l\le J_*=\lceil K^{3/2}\rceil\),
\(p\nmid l\). Their order is unchanged, and the states are
distinct even at \(X\), since \(p^{J(2P-1)}\gg J_*\).
On the pair \(0,1\) their squared distances are simultaneously
at most \(J_*\|kw_n/Q\|\), by reduction modulo one. The total
of this common majorant on \(I_{B_0}\) is at most \(J_* K\).
Using distances before squaring here allows a larger family
of multiples.

For both families the recurrence for the numerators is linear
at the fixed boundary. A state at an earlier cut determines its
restriction back to the right, so distinct states stay distinct.
For each layer end use the detector on its own interval of
length \(L_g\). Charge any detector crossing the split or
touching an unusable layer or the charged crossing layer.
These cost \(O_p((H+1)a^2)\) in jump length, since \(g\le a\)
and \(L_g\le p^2 a\). At all other ends charge the detector
if the sum of its common majorant is at least \(1/(36C_g)\).
Each site belongs to \(O_p(a)\) detector intervals, so their
total charged jump length is at most
\[
           O_p\big(a^2 C_a(KH\log W+K^{5/2})\big).
\]
Here \(C_a=(p^2a)^{2p+4}\) is the coefficient bound from the
pair lemma and grows polynomially in \(a\). Since
\(5\kappa/2<0.63+\kappa\), these charges fit (4).
At every remaining end the actual extension has strictly
small error for the relevant pair. The pair lemma proves
uniqueness and hence the common prediction.

## The gap

The positive removal lemma also gives an alternative to
contradicting simultaneous predictions. At the actual target
it would suffice to find a cut where the large signed classes
can all be assigned disjoint groups of width at least \(1/2\).
Testing (3) is one way to do that. On the other hand, even
many states can agree at isolated jumps. The new necessary
conditions concern long intervals with actual intermediate
continuations. They give no contradiction yet, and an
asymptotic exclusion would still require the finite bridge
from depth eighteen.

## Exact checks

Run the [integer checks](verify_erdos404_positive_filter_cut.py)
from the repository root with Python 3.

    python3 research/factorial/verify_erdos404_positive_filter_cut.py

They check the sorted-group assignment, the half-turn geometry,
the two different pairs on actual factorial layers, the signed
grouping under exact matching, and the exponent arithmetic.
These finite tests are separate from the asymptotic proofs.
