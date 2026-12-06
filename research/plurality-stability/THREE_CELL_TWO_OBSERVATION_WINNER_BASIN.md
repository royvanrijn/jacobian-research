# Two-observation winner bounds and a larger dilation basin

Let \(A\) be an ordinary balanced planar three-cell Gaussian noise-stability
maximizer at \(r\in[.90,.91]\), and let \(T\) be any centered regular simplex.
Each of the following conditions forces \(A\) to be a simplex, up to rotation,
relabelling and null sets:

* \(D=\gamma_2(A\ne T)\le 6\cdot10^{-4}\).
* The dilation energy \(\mathcal A_b\) of (DC1) satisfies \(\mathcal A_b\le 1.5\cdot10^{-7}\).
* \(A\) ties \(T\), \(S_q(A)\le S_q(T)\) at \(q=129r/125\), and the cyclic
  smoothed-score defect of (UA1) satisfies \(b\le 5.37\cdot10^{-6}\).

The first condition increases the distance from \(4\cdot10^{-4}\).
The second replaces the previous chart-free cap \(2.5\cdot10^{-8}\).
The third replaces \(2.18\cdot10^{-6}\) under the same upper-anchor
hypothesis. These are restrictions on candidates on the stated band.
A candidate with larger dilation energy and cyclic defect still requires
another comparison. The first-moment estimate and the nonconical error
both use the same median conical copy of the actual maximizer.

The stacked Hermite probe reports formal dilation energy
\(1.1072432\cdot10^{-7}\) with enclosure radius \(4.16\cdot10^{-15}\)
from its root and shape replay. This scale is inside the new cap for
actual maximizers. The Hermite probe and the pair-kernel obstruction
are relaxed fields, so they cannot themselves be compared by the
ordinary trace argument. The larger cap does not bound the energies
of arbitrary actual candidates by their formal witness values.
[Stacked Hermite replay](THREE_CELL_REWEIGHT_STACKED_PROBE.md)
[Pair-kernel obstruction](THREE_CELL_DILATION_PAIR_MOMENT_OBSTRUCTION.md)

## Eliminate prices using two winner observations

Write \(e_i=1_{A_i}-1_{T_i}\), \(g=e_i-e_j\), and
\(\Delta_T=T_r(1_{T_i}-1_{T_j})\).
By balance \(g\) has mean zero and the masses of its positive and
negative parts are each at most \(D\). If a point \(x\in T_i\)
has winner \(j\) and a point \(y\in T_i\) has winner \(i\), evaluate the
two winner inequalities and subtract to eliminate the price difference.
With \(M_r\) relative to \(\gamma_2\), this gives
\[
 \Delta_T(x)\le \Delta_T(y)+D\operatorname{osc}_{z\in\mathbb R^2}
                   [M_r(x,z)-M_r(y,z)].                           \tag{WB1}
\]
Use any representatives of winner observations on which the adjusted
score law holds. Each reference phase loses Gaussian mass at most \(D/2\),
so any subset of \(T_i\) of mass \(>D/2\) contains a positive mass of
persistent winners.

In \(ij\) ray coordinates \((u,v)\), restrict to \(x\in B_{.05}\) with
both coordinates nonnegative. Put \(\sigma_u=\sqrt{1-u^2}\), \(a=.90\)
and \(b_+=.91\). For \(y=(z,t)\) on an anchor panel with
\(z\in[z_-,z_+]\), \(0\le t\le h_* =.006\), \(z_-\ge.05\), let
\(d_*=\sqrt{z_+^2+.05^2}/\sigma_{b_+}\). Then \(|x-y|/\sigma_r\le d_*\).
Complete the square in the Mehler kernel. The two centers have
standardized separation \(|x-y|/\sigma_r\), a common Gaussian factor in
the perpendicular coordinate and respective amplitudes
\(\exp(|x|^2/2)/\sigma_r^2\), \(\exp(|y|^2/2)/\sigma_r^2\).
A positive extremum of the first kernel minus the second can be sought
on the half-line from the first center pointing away from the second.
Reflection through the first center only decreases the subtracted
Gaussian there. Reverse the centers for a negative extremum. This
bounds the oscillation by \(\Omega\), the sum of the following two
suprema divided by \(\sigma_{b_+}^2\):
\[
\begin{split}
 \sup_{s\ge0}\left[e^{.05^2/2-s^2/2}
                   -e^{z_-^2/2-(s+d_*)^2/2}\right],\\
 \sup_{s\ge0}\left[e^{(z_+^2+h_*^2)/2-s^2/2}
                   -e^{-(s+d_*)^2/2}\right].
\end{split}
\]
The right sides use the positive exponential at the left endpoint
and the subtracted exponential at the right endpoint on panels of
length \(1/1000\) up to \(s=5\). Beyond \(5\) drop the subtracted term.

For the reference contrast on the same anchor panel,
\(\Delta_T(z,t)\le k t\). The two boundary terms on the \(ij\) ray in
the reference normal derivative have projection one, and the other
two terms have projection \(1/2\). The exact Gaussian ray gradient
gives the following upper bound on the derivative:
\[
 k=\frac{b_+}{\sigma_{b_+}}\left[
     2\phi(0)\Phi\!\left(\frac{b_+z_+}{\sigma_{b_+}}\right)
   + \phi\!\left(\frac{a(\sqrt3 z_- -h_*)}{2\sigma_a}\right)
     \Phi\!\left(\frac{a(-z_-+\sqrt3 h_*)}{2\sigma_a}\right)\right].
\]
The last Gaussian distribution argument is negative throughout.
[Reference ray gradient](THREE_CELL_SHARED_TRANSLATION_PRESSURE.md)

For \(C=14.2\), retain height \(((C-\Omega)/k)_+D\) in the panel.
The retained panels of width \(1/100\) from \(z=.05\) to \(1.60\) have
heights \(<h_*\) and total Gaussian mass \(>.52086D\), by the
one-dimensional directed integration. Every point in the retained
strip lies in \(T_i\). A persistent observation there in (WB1) gives
\(\Delta_T(x)\le14.2D\) for any proposed forward transfer in \(B_{.05}\).

## Global geometry of the enlarged distance basin

Use the proof of the [larger winner basin](THREE_CELL_LARGER_WINNER_BASIN.md)
with the following changes. The compact source mask ends at radius
\(13/4\). The third cone has offset \(7/8\), while the other cone
geometries stay the same. Their required source probabilities are
\(>.505\). The price bound remains \(15.61D\). The posterior envelope
at \(13/4\) is \(<.24833\). These establish the complete spectator
halfspace \(z\ge 40D\) with the same slab propagation starting at
\(z=3.1\), since \(3.1/(13/4)<\cos(\pi/12)\).

For forward transfers at radii from \(\sqrt{1-r^2}/20\) to \(.05\),
replace the separate price and score bound by (WB1). The reference
contrast at angular distance at least \(13/40\) is larger than
\(14.2D\) by more than \(7.76\cdot10^{-5}\). The original backward
contrast comparison in this inner range still has margin \(>.0019\).
From radius \(.05\) to \(13/4\), the same forward contrast test uses the
minimum of the kernel supremum and the sharp posterior estimate for
the pair score. The spectator halfspaces exclude backward transfers
there because \(.05/2>40D\). Beyond \(13/4\), the pure cones and the
spectator halfspaces imply the \(13/40\) cap as before. In particular
the cap excludes the spectator in each pair window even at radii
where the projection is less than \(40D\), since such a transfer
would have angular distance at least \(2\pi/3-13/40\) from its own ray.

The central reflection derivative margin remains \(>.127\); use
the same binary polarization on the whole plane. This gives
three consecutive arcs on all circles of radius at least
\(\sqrt{1-r^2}/20\) with angular displacements bounded by \(13/40\).
The common rotation in the wide polar comparison is \(<.0013\)
and the displacements after rotation stay \(<\pi/6\).
The strict wide polar comparison therefore proves the distance
basin. [Relative wide polar comparison](THREE_CELL_WIDE_POLAR_COMPARISON.md)

## A first-harmonic estimate for the actual conical mismatch

Suppose now that \(\mathcal A_b\le1.5\cdot10^{-7}\). Let \(B\) be the
median-radius conical copy from (DC1), and put \(\kappa=.000295\), so
\(d(A,B)<\kappa\). Let \(p_i\), \(q_i=\sin(\pi p_i)/\pi\), \(m_i\)
and \(I_i\) be its angular quotas, optimal first-moment lengths, first
moments and first-moment-centered arcs as in (DC2)–(DC4).
Let \(B^p\) denote any consecutive cone with widths \(p_i\) in the
circular order of the \(I_i\). The DC7 quota and stability argument gives
\[
 \sum_i(q_i^2-|m_i|^2)\le U=(2\kappa+.38\kappa^2)/.4 .
\]
The lower bound \(.4\) on the DC2 extraction is replayed on the enlarged
quota cube. Put \(q_*=\sin(\pi(1/3-\kappa))/\pi\). For every label
\(|m_i|\ge\sqrt{q_*^2-U}>0\), so write \(u_i=m_i/|m_i|\).

Set \(s_i=\mu(E_i\triangle I_i)/2\) for the circular label sets \(E_i\)
of \(B\). Applying DC3 successively with coefficients \(.67,1.47,1.488\)
gives \(\sum_i s_i\le S_*=\sqrt{3U/1.488}\). For the second and third
coefficients use \(4q_i^2 \cos(\pi s_i)(1-\cos(\pi s_i))\) and the upper
bound on \(s_i\) from the preceding coefficient. The center separation
argument from DC4 applies because \(2(1/3-\kappa)-2S_*>1/2\).
In particular, each adjacent gap is in \((\pi/2,\pi)\) and the three
fitted arcs have no triple overlap. The sum of adjacent overlaps is
at most \(S_*\) by disjointness of the actual label sets. By comparing
adjacent center gaps with those of a consecutive cone of the same
widths, the relative phases of the three centers have range at most
\(E_*=2\pi S_*\).

Rotate \(B^p\) to maximize the first-harmonic score
\(\sum_i u_i\cdot m(B_i^p)\). The maximizing rotation is the direction
of the positive weighted sum of the three unit relative phases with
weights \(q_i\). It lies in their shorter arc and leaves each phase
error of magnitude at most \(E_*\). The derivative of the score at
this rotation is the sum of the signed differences of adjacent
\(u_i\cdot(\cos\theta,\sin\theta)\) at their common endpoints.
It vanishes, so three constant prices can be chosen to cancel
these differences simultaneously.

In sector \(i\), compare its priced score with its cyclic neighbor
\(j\) at inward angular distance \(v\) from their shared endpoint.
Write \(\alpha,\beta\) for the positive distances from that
endpoint to the two fitted directions on their respective sides.
The contrast is exactly
\[
 4\sin(v/2)\sin((\alpha+\beta)/2)\cos((\alpha-\beta-v)/2).
\]
The formula holds in either orientation, after measuring inward into
\(i\). Setting \(s_*=\sin(\pi(1/3-\kappa)-E_*/2)\) and
\(h=\pi\kappa+E_*\), the contrast is at least
\(4 s_*\sin(v/2)\cos(h+v/2)\), since the range of phase differences is
at most \(E_*\) and each phase error has magnitude at most \(E_*\).
The cosine is positive for \(v\le V=2\pi(1/3+\kappa)\).
Set \(\delta=1/4\) and
\(\ell=4s_*\sin(\delta/2)\cos(h+\delta/2)/\delta\).
The lower bound is \(\ge \ell\min(v,\delta)\). Up to \(\delta\),
this follows from monotonicity of \(\sin(v/2)/v\) and of
\(\cos(h+v/2)\). On \([\delta,V]\), the logarithm of their
positive product (without the divisor \(v\)) is concave, and
its value at \(V\) exceeds its value at \(\delta\).
Every other label is a cyclic neighbor, proving the winner claim
for \(B^p\).

The price terms cancel in the comparison to \(B\) because the
quotas agree. The score gain of \(B^p\) is at most
\(\sum_i(q_i-|m_i|)\le U/(q_*+\sqrt{q_*^2-U})\).
For \(d_1=d(B,B^p)\), the gain is at least
\[
       \ell\int_0^\delta (d_1-3v/\pi)_+\,dv.
\]
Indeed the circular probability within angle \(v\) of the three
boundaries is at most \(3v/\pi\). The directed gain upper bound is
less than \(3\ell\delta^2/(2\pi)\), so \(d_1<3\delta/\pi\), and
the integral is \(\ell\pi d_1^2/6\). Correcting the quotas as in
(DC1) gives the bound
\[
 d(B,\operatorname{Orb}T)\le
 \kappa+\sqrt{\frac{6U}{\pi\ell(q_*+\sqrt{q_*^2-U})}}
 < .061623 .                                                     \tag{WB2}
\]
This controls the actual consecutive-cone mismatch rather than
adding three independent overlap repairs.

## A finite trace at the larger dilation cap

Use the DC7 angular-density witness on the circle \(c=1.17\), with
pair windows \(|\sin(\theta-\arg u)|\le .33\) on the outgoing ray
side. Insert (WB2) for the conical mismatch, \(d(A,B)<\kappa\) for
the nonconical error and the actual price-oscillation bound from
the quota endpoints. The three inequalities in DC7 pass on the
full rate band. The spectator floor margin is \(>.0359\), the
pure-winner margin outside the windows \(>.01637\), and the adjusted
pair derivative margin on a window \(>.00876\). Thus the circle, and
nearby regular circular traces, have exactly three consecutive arcs.
Formula (DC1) for a trace with radius just above \(c\)
bounds the actual label distance by
\[
 2c^{-2}\sqrt{\mathcal A_b/.90}<.000596462<.0006.
\]
Use the enlarged distance basin. [Finite trace and angular-density estimates](THREE_CELL_DILATION_CONICAL_ENTRY.md)

Under the single upper anchor at \(q=129r/125\), (UA4) bounds
\(\mathcal A_b\) by \(5170 b^2\) plus the two explicit tails. The
same directed check, evaluated at \(b=5.37\cdot10^{-6}\), places this
upper bound strictly below \(1.5\cdot10^{-7}\). At a hypothetical
rightmost contact the required upper anchor is automatic. This leaves
the branch with \(b>5.37\cdot10^{-6}\) open. Upper-anchor spectral
marginals alone cannot close it, by the moderate-defect obstruction
in the same argument.
[Upper-anchor comparison and obstruction](THREE_CELL_UPPER_ANCHOR_DILATION.md)

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_two_observation_winner_basin.py
~~~

The checker uses 120-bit Arb balls, the existing cone quadrature and
spectral bound, and explicit copies of the input parameters that
change in this proof. The inherited checker modules remain unmodified.
[Directed verifier](check_three_cell_two_observation_winner_basin.py)
