# Angular compatibility at the noise length for fragmented sections

Work on \(\mathbb R/\mathbb Z\) with its probability measure. Let \(F=(F_i)\) and
\(G=(G_i)\) be two ordinary three-colorings, with width vectors \(p,q\).
Use \(k(t)=e^{\kappa\cos(2\pi t)}/I_0(\kappa)\), \(k_0=k(0)\), and
\(\ell=(4\pi\sqrt\kappa)^{-1}\). Assume \(\kappa\ge1\) and that each of the
six widths is at least \(\eta\ge16\ell\). Define the pair deficit
\[
  A_\kappa(F,G)=\sum_i\left[
      \langle 1_{I_{p_i}},k*1_{I_{q_i}}\rangle
       -\langle 1_{F_i},k*1_{G_i}\rangle\right],
\]
where \(I_p\) is the interval of width \(p\) centered at zero. Each
summand is nonnegative by circular rearrangement.

The following bounds hold for the same two ordinary colorings.

* For arbitrary fragmented sections, \( |p-q|\le10^{-8}\ell\) implies
  \[
                   A_\kappa(F,G)\ge \frac{k_0}{4096}|p-q|^2.       \tag{FS1}
  \]
* If both colorings are consecutive arcs, then
  \[
                   A_\kappa(F,G)\ge
                     \frac{k_0}{2560}\min\bigl(|p-q|^2,\ell^2\bigr).   \tag{FS2}
  \]
  The interval order and rotation may vary between sections.
* For every fixed \(0<b<1/24\), elementary ordinary colorings with
  \(p=(1/3,1/3,1/3)\), \(q=(1/3+4b,1/3-2b,1/3-2b)\) satisfy
  \[
                   A_\kappa(F,G)\le k_0 e^{-8\kappa b^2} .         \tag{FS3}
  \]
  This demonstrates that fragmentation across nearby radii must be
  controlled to obtain a saturated angular comparison at large width
  changes.

The comparisons use the full von Mises kernel. They may be integrated
against the exact Gaussian radial law on any set of pairs that meets
their width and shape hypotheses. On other pairs circular rearrangement
gives the nonnegative deficit. The elementary normalizations used below
are \(\sqrt\kappa<k_0<6\sqrt\kappa\). The lower bound follows from
\(1-\cos(2\pi t)\ge8t^2\) on the centered period. For the upper bound
integrate over \(|t|\le1/(2\pi\sqrt\kappa)\) using
\(1-\cos(2\pi t)\le2\pi^2t^2\).

## Quadratic self loss after fitting the arc

For a measurable set \(B\) of width \(p\in[\eta,1-\eta]\), put
\[
 \Delta_B=\min_h |B\mathbin{\triangle}(I_p+h)|,\qquad
 L(B)=\langle1_{I_p},k*1_{I_p}\rangle
                -\langle1_B,k*1_B\rangle .
\]
When \(\Delta_B\le\ell/8\), a fitted arc \(I\) of width \(p\) gives
\[
        E_B=|B\mathbin{\triangle} I|\le 2\Delta_B,\qquad
        L(B)\ge k_0 E_B^2/16 .                                   \tag{FS4}
\]
To construct it, rotate a minimizing comparison arc to have center
zero, and write \(H_+=[0,1/2]\), \(H_-=[-1/2,0]\) for the two
semicircles. Shift the comparison arc by
\(h=|B\cap H_+|-p/2\). The two endpoints stay in their respective
semicircles, and the shifted arc has the same mass as \(B\) in
each semicircle. The fit changes the arc by \(2|h|\le\Delta_B\).
Write \(e=1_B-1_I\), and let \(a_H\) be the fitted endpoint in
\(H\). Thus \(\int_H e=0\) for the two semicircles.

Here is the endpoint calculation for a second arc \(J\) of width
in \([\eta,1-\eta]\). Suppose its center is within \(\ell\) of the
original center of \(I\), and that each of its endpoints is within
\(\ell\) of the matched fitted endpoint of \(I\).
For \(a_H\) in the right semicircle, the score \(k*1_J\)
has negative derivative on the length-\(2\ell\) interval about \(a_H\).
Its derivative there has magnitude at least \(k_0/2\). The near
endpoint contributes at least \(k_0 e^{-1/2}\), since its distance
is at most \(2\ell\), and the other endpoint contributes at most
\(k_0 e^{-8\kappa(14\ell)^2}\). On the left semicircle the sign
reverses. The score is decreasing in circular distance from the
center of \(J\), since the derivative of a convolution with a
centered interval is a difference of two endpoint values of \(k\).
On \(H\) the only departures from a monotone distance coordinate
are within \(\ell\) of the two ends of the semicircle.
At those ends the distance is at most \(\ell\) or at least
\(1/2-\ell\), respectively. The distances in the two endpoint
tubes lie strictly between these bounds.
Consequently the score differences retain the correct sign and
the saturated lower slope bound over the whole semicircle. Using
its fitted endpoint value as the constant in \(\int_H e=0\) gives
\[
 R_B(J)=-\langle e,k*1_J\rangle
   \ge \tfrac12 k_0 \sum_H\int_H |e(x)|
                                      \min\bigl(|x-a_H|,\ell\bigr)\,dx
   \ge k_0 E_B^2/16 .                                           \tag{FS5}
\]
In the last bound split each semicircle at its endpoint. The four
pieces have mismatch masses \(e_1,\ldots,e_4\), totaling
\(E_B\le\ell/4\). Since the mismatch density is at most one, the
minimal weighted integral on each piece is at least \(e_j^2/2\).
The sum of these four squares is at least \(E_B^2/4\).

The kernel variation obeys
\[
 |k(x-y)-k(a_H-y)|\le k_0\min(1,|x-a_H|/\ell).
\]
In fact \( |k'(t)|\le4\pi^2\kappa |t| k_0 e^{-8\kappa t^2}
\le \pi^2\sqrt\kappa k_0\le k_0/\ell\) on the centered period.
The kernel range supplies the other bound. For any error
\(e'\) of norm \(E'\le\ell/4\), subtracting this constant kernel
on each \(H\) gives
\[
 |\langle e,k*e'\rangle|
 \le (k_0 E'/\ell)\sum_H\int_H |e(x)|\min(|x-a_H|,\ell)\,dx
 \le R_B(J)/2 .                                                 \tag{FS6}
\]
For \(J=I,\ e'=e\), the exact expansion
\(L(B)=2R_B(I)-\langle e,k*e\rangle\) now proves (FS4).

The small-mismatch estimate also upgrades (NC5) to a quadratic
bound with saturation throughout the stated width range:
\[
  L(B)\ge \frac{k_0}{16}
      \min\left(\Delta_B^2,\frac{\ell^2}{12\pi^2\,160^4}\right).
\]
For \(\Delta_B\le\ell/8\) this is (FS4). For larger mismatch use
(NC5) with \(\ell/160\) in its minimum and compare \(\sqrt\kappa\)
with \(k_0\) using \(k_0<6\sqrt\kappa\).
[Algebraic inverse bound (NC5)](THREE_CELL_NOISE_SCALE_ANGULAR_COHERENCE.md#an-algebraic-inverse-estimate-for-angular-rearrangement)

## Small width changes with arbitrary fragmentation

Put \(\delta=|p-q|\). The case \(\delta=0\) follows directly
from circular rearrangement. Suppose \(\delta\le10^{-8}\ell\)
and \(A_\kappa<k_0\delta^2/4096\). The kernel \(k\) is positive
semidefinite by its nonnegative Fourier coefficients.
Polarizing the pair deficit and keeping the nonnegative norm of the
actual difference gives
\[
               \sum_i [L(F_i)+L(G_i)]
                     \le 2A_\kappa+k_0\delta^2 <2k_0\delta^2 .   \tag{FS7}
\]
The term \(k_0\delta^2\) bounds the sum of squared kernel norms
of the differences of the centered arcs. Their symmetric
differences have measures \(|p_i-q_i|\).

If one of the six \(\Delta_B\) were at least \(\ell/8\), the
[short-kernel inverse estimate (NC5)](THREE_CELL_NOISE_SCALE_ANGULAR_COHERENCE.md#an-algebraic-inverse-estimate-for-angular-rearrangement)
would give \(L(B)\ge \frac12\kappa^{3/2}(\ell/160)^4\).
This is greater than \(2\cdot10^{-16} k_0\ell^2\), because the
ratio is at least \(1/(192\pi^2 160^4)\). This contradicts (FS7).
Thus fit intervals \(I_i,J_i\) by (FS4) on all six sections.
Their mismatches \(E_i,E'_i\) are less than \(12\delta\)
by (FS4), (FS7), and \(\Delta_B\le E_B\).

The paired centers of \(I_i,J_i\) are within \(\ell/2\).
Indeed the interval pairing \(M(h)\) is nonincreasing with
the absolute center shift on \([0,1/2]\). This follows by
differentiating as a difference of endpoint scores of
\(k*1_{I_{q_i}}\), which is symmetric and decreasing in
distance to its midpoint. For \(|h|\le\ell/2\) the negative
second derivative is the sum of the two kernel values at
\(h\pm(p_i-q_i)/2\) minus those at \(h\pm(p_i+q_i)/2\).
The first two distances are at most \(\ell\) and the last
two are at least \(15\ell\). Thus \(-M''\ge k_0\).
A shift at least \(\ell/2\) would therefore cost
at least \(k_0\ell^2/8\). Replacing the intervals by the
actual sets costs at most \(24\delta\) in the comparison,
by Markov contraction and the six mismatch bounds.
Since \(k_0\ell>1/(4\pi)\), this would give a single-label
deficit larger than the assumed bound for \(A_\kappa\).
All three paired shifts \(s_i\) thus have signed lifts in
\((-\ell/2,\ell/2)\).

In particular the hypotheses of (FS5) hold for \(I_i,J_i\)
in both directions. Each fitted center is within \(\ell/16\) of
the corresponding center used to define its two semicircles.
The endpoint differences between the fits are at most
\(\ell/2+\delta/2<\ell\). Expanding the pairing of the same
two sets around the two fitted intervals and using (FS5)
and (FS6) gives
\[
       A_\kappa\ge
          \tfrac12 k_0\sum_i s_i^2
             +\tfrac1{32} k_0\sum_i(E_i^2+{E'_i}^2).            \tag{FS8}
\]

The two collections of fitted intervals have the same cyclic
order of centers. Indeed two fitted intervals in one collection
have overlap at most half the sum of their mismatches,
since the corresponding actual sets are disjoint and the
lengths are preserved. No interval contains another, since
each length is at least \(\eta\) and the mismatch is less
than \(12\delta\). Their circular center distance is therefore
at least half the sum of their widths minus that overlap.
These distances are greater than \(\eta/2\), so the small
center shifts preserve the cyclic order.

In this order write the successive center gaps of the first
collection as \((p_i+p_{i+1})/2+\gamma_i\), and those of the
second as \((q_i+q_{i+1})/2+\gamma'_i\). Both \(\gamma\) vectors
sum to zero. Each negative gap correction is bounded by the
corresponding overlap, so the sum of its negative parts is
at most \(\sum_i E_i\), and \(|\gamma|^2\le2(\sum_i E_i)^2\).
The same holds for the second fit. Subtract the gap formulas
using the signed lifts \(s_i\). Since \(\sum_i(q_i-p_i)=0\), this gives
\[
 \begin{split}
 \delta^2&\le8\sum_i(s_{i+1}-s_i)^2+8|\gamma'-\gamma|^2\\
           &\le24\sum_i s_i^2+96\sum_i(E_i^2+{E'_i}^2).
 \end{split}
\]
Combining with (FS8) gives \(A_\kappa\ge k_0\delta^2/3072\),
contradicting the smaller bound. This proves (FS1).

## Consecutive arcs at unrestricted width changes

Use the truncated kernel \(k_\ell(t)=(k(t)-k(\ell))_+\).
Circular rearrangement for the remainder
\(\min(k(t),k(\ell))\) shows that the full deficit is at least
the deficit for \(k_\ell\).
On \([-\ell/2,\ell/2]\) one has \(k_\ell>k_0/40\).
Indeed \(k(\ell)\ge k_0 e^{-1/8}\) and
\(\cos(\pi\ell)-\cos(2\pi\ell)\ge6\ell^2\), so evaluating the
kernel difference at \(\ell/2\) gives this bound.

If one label has overlap less than \(\eta/2\) between the two
unshifted colorings, then its overlap under a shift at most
\(\ell\) is at most \(\eta/2+\ell\). The independently aligned
overlap is at least \(\eta-\ell\). This yields an integrated
single-label deficit at least \(k_0\ell\eta/160\), using
\([- \ell/2,\ell/2]\). The other labels have nonnegative
integrated deficits for the truncated kernel.

Otherwise each common label overlap has measure at least
\(\eta/2\). An intersection of two arcs has at most two
components. A component of length at least \(\eta/4\) therefore
contains a common interior point at distance greater than
\(\ell\) from both sets of endpoints. The three chosen points
give the same cyclic order and provide fixed cuts for
all shifts in \([-\ell,\ell]\). Let \(d_1,d_2,d_3\) be
the signed displacements of the matching lifted endpoints.
At shift \(t\) the mismatch probability between the two
partitions is \(\sum_i |d_i-t|\). For the independently aligned
arcs the summed half symmetric difference is
\(\frac12\sum_i(|t+(p_i-q_i)/2|+|t-(p_i-q_i)/2|)\).
These formulas follow by counting the two endpoint strips
between successive common points.

Set \(U(c)=\int k_\ell(t)|c-t|\,dt\). This function is even
and convex with \(U''=2k_\ell\). Put \(m=k_0/20\).
The angular pair deficit for the truncated kernel equals
\[
 \sum_i U(d_i)-\sum_i U((d_i-d_{i-1})/2)
  =\tfrac12\sum_i\bigl[U(d_i)+U(-d_{i-1})
                                -2U((d_i-d_{i-1})/2)\bigr].
\]
The independent alignment uses \(d_i-d_{i-1}=q_i-p_i\)
under the corresponding choice of sign and indexing.
If all \(|d_i|\le\ell/2\), strong convexity on the central
interval bounds this expression below by
\((m/8)\sum_i(d_i+d_{i-1})^2\ge(m/24)|p-q|^2\).

If some \(|d_i|\ge\ell/2\), negate the three numbers if needed
so \(d_i\ge\ell/2\). If at least one of the other two is
nonnegative, the interval joining \(d_i\) to its negative
contains \([0,\ell/2]\). If the two are negative and one is
at most \(-\ell/4\), their Jensen interval contains a central
one-sided segment of length \(\ell/4\).
If both are in \((-\ell/4,0)\), the interval joining \(d_i\)
to the negative of either contains \([\ell/4,\ell/2]\).
The orientation of the cycle causes no restriction, since
\(U\) is even and each unordered pair appears once. A Jensen
gap for any interval containing a subinterval \([a,b]\)
on which \(U''\ge m\) is at least \(m(b-a)^2/4\).
This follows from the integral formula for the gap with
tent weight \(\min(t-x,y-t)\) on the full interval \([x,y]\).
Thus the pair deficit is at least \(m\ell^2/128\).
Combining the cases proves (FS2).

## A fragmented saturation obstruction

For (FS3) take \(F\) to be the three consecutive thirds.
Keep \(G_2,G_3\) by trimming a length \(b\) from each end
of \(F_2,F_3\), and assign the complement to \(G_1\).
This is an ordinary coloring with the stated widths.
For every \(|t|\le b\), the shifted \(G_2,G_3\) remain
inside \(F_2,F_3\), and the shifted \(G_1\) contains \(F_1\).
The label overlap is then the smaller width for each pair,
which is also exactly the independently aligned overlap.
Thus only \(|t|>b\) contributes. The sum of the actual
overlaps is nonnegative and the sum of aligned overlaps
is at most one, so the full pair deficit is at most
\(\int_{|t|>b}k(t)\,dt\le k_0 e^{-8\kappa b^2}\).

For fixed \(b\) this rules out a universal algebraic lower
bound at large width changes over arbitrary fragmented
colorings. In particular it rules out extending (FS2) to that class.
The example also occurs within one balanced Gaussian partition.
Assign the three cyclic relabelings of the trimmed coloring on
three disjoint annuli of equal Gaussian mass, and use the
one-third coloring on the other radii. The average widths are
exactly one third, and a pair of radii sees the stated obstruction.
The obstruction concerns the individual pair comparison.
An actual maximizer still has the integrated fragmentation
budget (CP1), which couples sections at different radii.
[Fragmentation budget](THREE_CELL_CONSECUTIVE_ARC_PHASE_LOSS.md#a-quadratic-fragmentation-budget-for-actual-maximizers)
