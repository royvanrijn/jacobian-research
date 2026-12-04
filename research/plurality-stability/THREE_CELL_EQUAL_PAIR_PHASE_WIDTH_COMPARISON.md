# Directed equal-pair phase comparison

Outside the arbitrary core \(B_{9\cdot10^{-6}\sqrt{1-r^2}}\),
assume the circular widths of two fixed labels agree. Write the
remaining width as \(t\), and assume \(m_0\le t\le1/2\).
There is no angular shape assumption.

The directed slabs below establish strict comparison unless the
partition is a centered regular simplex up to its usual symmetries:

| Rate slab | Lower bound \(m_0\) |
| --- | ---: |
| \([.8999,.9001]\) | \(41/200\) |
| \([.9027,.9028]\) | \(21/100\) |

## A shared angular anchor

Let \(p,q\) be circular mass vectors for two actual three-label
partitions of the circle. Put \(a_i=\sin(\pi p_i)/\pi\),
\(b_i=\sin(\pi q_i)/\pi\), and write \(u_i,v_i\in\mathbb R^2\)
for their first angular moments. Define
\[
  \Delta(p,q)=\sum_i a_i b_i-\sum_i u_i\cdot v_i,\qquad
  D_i(q)=b_i^2-|v_i|^2 .
\]
These actual moments sum to zero on each slice.
The following comparisons remain useful when one cap vanishes.
The paid cap slack is part of the same good profile's
good–good angular interaction.

### General thin label with two substantial neighbors

Suppose \(p_1\le1/50\) and \(p_2,p_3\ge1/5\), and all \(q_i\ge1/4\).
Then
\[
 \Delta(p,q)+\tfrac14D_1(q)
 \ge \frac{\sqrt2-1}{8\pi}(a_2+a_3)
       -\frac{2-1/\sqrt2}{2\pi}p_1
 >\frac1{500}.                                               \tag{PA1}
\]
To see this, closure gives the identity
\[
 \sum_i u_i\cdot v_i
    =\frac12(u_2-u_3)\cdot(v_2-v_3)+\frac32u_1\cdot v_1 .
\]
Since \(b_i\in[1/(\sqrt2\pi),1/\pi]\), the bound
\(|v_2-v_3|^2\le2b_2^2+2b_3^2-b_1^2+D_1(q)\) yields
\[
 b_2+b_3-|v_2-v_3|
 \ \ge\ \frac\pi4\big[b_1^2-(b_2-b_3)^2-D_1(q)\big].
\]
This follows by dividing the squared-distance deficit by its
denominator, which is at most \(4/\pi\); a negative bracket gives
the bound trivially. Now use \(|a_2-a_3|\le p_1\),
\(a_1\le p_1\), and \(|u_2-u_3|\le a_2+a_3\).
Also \(b_1^2-(b_2-b_3)^2\ge(\sqrt2-1)/\pi^2\), and
\((\pi/8)(a_2+a_3)\le1/4\).
The positive remainder exceeds \(1/500\) since
\(a_2+a_3\ge2\sin(\pi/5)/\pi\).

If \(p_1=0,\ p_2=p_3=1/2\) and \(q=p_*\), the pair-only deficit
\(\Delta\) can vanish. Use semicircles for \(p\)'s present labels
and two centered antipodal arcs of length \(2\pi/3\) for the same
two labels of \(q\). The leftover third label of \(q\) is the union
of the two intervening gaps and has first moment zero.
Thus the cap slack in (PA1) accounts for a real loss on a
second pair of slices.

Let \(G\) be good radii and \(B\) radii of this mixed thin-label
type, allowing the identity of the thin label to vary.
Use the first angular coefficient \(V(x,y)\) of the standard
monotone cosine extraction in (ER3)/(GAC1), and write
\(V_E(y)=\int_E V(x,y)\,dx\).
On \(G\times G\), the exact weighted square identity (DG27)
implies a total deficit at least
\((1/\sqrt2)\int_G V_G(y)\sum_i D_i(q(y))\,dy\),
because all cap ratios are at least \(1/\sqrt2\).
Use half of this cost to absorb the angular anchor charge in
both orders of the mixed comparison. It is enough that
\(V_B\le V_G/\sqrt2\) on the good anchors used in the test.
In that case (PA1) yields a positive mixed charge
\((1/250)\int_{B\times G}V(x,y)\,dx\,dy\), retaining half of the
good–good angular deficit for the known center comparison.
One may restrict the good anchors to any measurable subset
where the pointwise condition holds.

### Exact saturation on the two-equal-label branch

Suppose \(p=(t,(1-t)/2,(1-t)/2)\) and
\(q=(s,(1-s)/2,(1-s)/2)\), with \(t,s\in[0,1/2]\).
Then
\[
 \Delta(p,q)+\frac12\big(D_1(p)+D_1(q)\big)
 \ge 4a_2 b_2\sin^2\bigl(\pi(t-s)/4\bigr)
 \ge \frac3{40}\|p-q\|^2.                                  \tag{PA2}
\]
If further \(t\le1/4\le s\), the \(D_1(p)\) term may be
deleted, and the final constant may be replaced by \(1/10\).

For the proof use the orthogonal centered label directions
\((2,-1,-1)/\sqrt6,(0,1,-1)/\sqrt2\).
At fixed angular Gram matrices \(U,V\), the maximum possible
first-mode pairing over orientations is the matrix fidelity
\(\operatorname{tr}\sqrt{U^{1/2}VU^{1/2}}\).
This follows from the singular value decomposition. Its joint
concavity follows from its variational representation
\(\inf_{M\succ0}
[\operatorname{tr}(MU)+\operatorname{tr}(M^{-1}V)]/2\).
This formula extends to semidefinite matrices by adding a positive
multiple of the identity and then taking the limit.
The norm caps are linear Gram constraints.
Simultaneously averaging the two Gram matrices under swapping
labels 2 and 3 cannot decrease the fidelity plus the specified
linear squared-length terms. Thus for an upper bound it suffices
to optimize diagonal Gram matrices in the two displayed directions.
This relaxation permits all actual moment triples.

Write \(a'_1,a'_2=a'_3\) and \(b'_1,b'_2=b'_3\) for their
actual lengths after symmetrization. At fixed first lengths, the
fidelity is nondecreasing in the two secondary lengths, so use
\(a'_2=a_2,\ b'_2=b_2\). The corresponding Gram eigenvalues are
\(((3/2)(a'_1)^2,\,2a_2^2-(a'_1)^2/2)\) and the analogous
\(b\) amounts. Put \(X=a'_1/(2a_2)\), \(Y=b'_1/(2b_2)\).
The fidelity is
\[
 2a_2b_2\left[3XY+\sqrt{1-X^2}\sqrt{1-Y^2}\right],
\]
where \(X\le\sin(\pi t/2)\), \(Y\le\sin(\pi s/2)\).
Adding one half of each first squared length makes this expression
nondecreasing in both coordinates. For the \(X\) derivative,
discard \(3Y\) and bound the negative part by
\(2\sqrt2 a_2b_2 X\le4a_2^2 X\), since \(b_2/a_2\le\sqrt2\).
The extra squared-length term contributes \(4a_2^2X\).
The argument for \(Y\) is symmetric. Consequently the upper
bound is attained at two capped lengths. Subtract their fidelity
from the aligned arc product to obtain the first bound of (PA2).
For the stronger one-sided claim, pay the \(Y\) slack first.
With \(Y\ge\sin(\pi/8)\) now fixed and \(X\le\sin(\pi/8)\),
the unpenalized \(X\) derivative is nonnegative, since
\(3\sin(\pi/8)>\tan(\pi/8)\).

For the squared-deficit comparisons use
\[
 \sin\bigl(\pi|t-s|/4\bigr)\ge
                  2\sin(\pi/8)|t-s|,
 \qquad
 \|p-q\|^2=\tfrac32(t-s)^2.
\]
In the general branch \(a_2 b_2\ge1/(2\pi^2)\).
In the stronger branch it is at least
\(\cos(\pi/8)/(\sqrt2\pi^2)\).
These give the stated constants.

If \(t,s\ge m>0\), then both first cap ratios are at least
\(\eta=\sin(\pi m)\).
The first-mode square identity gives
\(2\Delta\ge\eta(D_1(p)+D_1(q))\). Inserting in (PA2) proves
the direct uniform bound
\[
        \Delta(p,q)\ge
           \frac{3\sin(\pi m)}{40(1+\sin(\pi m))}\|p-q\|^2 .
\]
Thus one may retain half of the first-mode deficit in the core
anchor comparison and spend the other half on an additive
negative Taylor kernel proportional to \(\kappa e^{-\kappa}\).
The directed comparison below uses this loss on every pair of
radii of the hybrid ordinary partition.

## Phase loss in the directed radial kernel

Indeed all three widths lie between \(m_0\) and \(1/2\),
and the absolute difference of each pair of matched widths is at
most \(1/2-m_0\). Use that difference in the original negative
Taylor kernel of the wider width-cube proof.

Let the reference template in the core be the anchor simplex
from (ER3). First compare the ordinary hybrid partition which
equals the actual partition outside the core and the anchor
inside it. On every radius its widths satisfy the two-equal-label
hypothesis, also in the core where \(t=1/3\).
For \(m_0\ge1/5\), three quarters of the first-mode deficit in
(PA2) and the following cap-ratio argument is at least
\(\gamma\|p-q\|^2\), where \(\gamma=1/50\).
This is checked from
\((9/160)\sin(\pi m_0)/(1+\sin(\pi m_0))>1/50\).
Apply the angular splitting to the hybrid partition on all pairs
of radii, including mixed-core pairs. The retained quarter of the
angular deficit includes the exterior anchor contribution \(E_G/4\).
The other part precisely adds \(4\gamma\kappa e^{-\kappa}\)
to the negative Taylor kernel \(N^-\) in the wider width comparison.

The new positive row contribution uses
\[
  \int rxy\,e^{-rxy}\,d\nu(y)
     = rx\left((1+r^2x^2)\sqrt{\frac\pi2}e^{r^2x^2/2}
                         \operatorname{erfc}(rx/\sqrt2)-rx\right).
\]
For \(x\) on a radial panel, a lower bound on the added
contribution divided by \(xe^{a^2x^2/2}\) takes \(r=\ell\) in
the prefactor after dividing by \(x\). Use \(r=u\) and the upper
panel endpoint in the integral \(\int y e^{-rxy}\,d\nu(y)\)
and the upper endpoint in the last decaying factor.
Ignore the added positive term in the row tail.
The operator uses the frozen rate \(\ell\) for this new kernel,
with difference in norm bounded by
\(4\gamma(u-\ell)\int x^2d\omega(x)\);
indeed \(|(1-z)e^{-z}|\le1\) for \(z\ge0\).
The two-strip squared tail bound replaces its previous numerator
eight by nine, using \(2(2+4\gamma/e)^2<9\).

After the same unitary spatial rescaling, the new compact
kernel term divided by \(4\gamma\) equals
\(rxy e^{-rxy-\tau(x^2+y^2)/2}\).
The absolute value of each pure second derivative is at most
\[
  e^{-\tau(x^2+y^2)/4}
  \left[\frac{8r^2}{e\tau}+\frac{4r}{e}
                  +\frac{\tau}{e}+\frac{4\tau}{e^2}\right]
      \le6 e^{-\tau(x-y)^2/8}.
\]
It follows from differentiating \(ze^{-z}\) twice and using
\(z e^{-z}\le1/e\), \(|(1-z)e^{-z}|\le1\) and
\(|(z-2)e^{-z}|\le2\). The squared exponential envelope integrates
as in the main proof with \(\sqrt{4\pi/\tau}\) replacing
\(\sqrt{2\pi/\tau}\).
The remaining interpolation and rank correction are unchanged.

Restore the actual central assignment using the same pre-Young
(ER4) identity. Out of the retained \(h^2E_G/4\) for the hybrid
partition spend \(h^2E_G/8\) in Young's inequality for
\(740q_0m\sqrt{E_G}\). This changes the accompanying central
coefficient to \(2(740q_0)^2\).
The other terms of the wider width-cube central comparison
are unchanged. Their sum with the new coefficient remains
at least one below the central regret coefficient for
\(q_0\le9\cdot10^{-6}\).
The endpoint norm bounds are \(<2499/2500\) on both slabs,
so \(\epsilon=1/2500\) is still available.
Strictness follows from \(H=E_G=m=0\) as in the main proof.

## Replay

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_equal_pair_phase_width_cube.py \
      --low 0.8999 --high 0.9001 --width 41/200 --pieces 8 --panels 2300
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_equal_pair_phase_width_cube.py \
      --low 0.9027 --high 0.9028 --width 21/100 --pieces 8 --panels 2300


[Wider width-cube comparison](THREE_CELL_WIDER_WIDTH_CUBE.md)
