# Conditional moments in the central-shift bootstrap

Let \(p,q\) be independent radial mass profiles under the tilted
probability measure \(\mu_1\). Write \(Z=p-p_*\), \(Z'=q-p_*\),
\(\mu=\mathbb E Z\), \(V=\mathbb E|Z-\mu|^2\), and
\(\ell(p)=\min(1/4,\min_i p_i)\).
The earlier central-shift bootstrap retains two separate Taylor
remainders of the aligned-arc comparison. The following comparison
keeps the conditional-mean contrast in both remainders.
[Central Taylor gains](THREE_CELL_CENTRAL_SHIFT_BOOTSTRAP.md)

## Marked-pair moments

Set \(b=1/4\). Mark a draw independently with probability \(\ell(p)/b\).
One can thin these marks independently to attain any probability
\(g\in[0,\mathbb E\ell/b]\). Denote the retained conditional marking
probability at \(p\) by \(w(p)\), so \(bw(p)\le\ell(p)\).
For \(b\le c\le2b\), put \(m_c(s)=\min(c,\min_i s_i)\). Then
\[
 m_c(p+q)\ \ge\
 b[w(p)+w(q)]-(2b-c)w(p)w(q).                       \tag{CC1}
\]
The right side is at most \(\ell(p)+\ell(q)\), and is increasing
in both marking probabilities with maximum \(c\). It is the
conditional expectation of a weight equal to \(c\) for two marks,
\(b\) for one mark, and zero otherwise.

Suppose \(0<g<1\), put \(h=1-g\), and write \(m_G,m_B\) and
\(V_G,V_B\) for the conditional means and total variances of \(Z\)
with and without a mark. Put \(\delta=m_G-m_B\).
The variance decomposition and mean identities are
\[
 V=gV_G+hV_B+gh|\delta|^2,\qquad
 m_G=\mu+h\delta,\qquad m_B=\mu-g\delta .
\]
By independence the contribution from (CC1) to
\(L_c=\mathbb E[m_c(p+q)|Z+Z'|^2]\) is
\[
 2g(cg+bh)V_G+2bghV_B
       +4cg^2|\mu+h\delta|^2+2bgh|2\mu+(1-2g)\delta|^2.       \tag{CC2}
\]
For \(c=b=1/4\), the variance coefficients are \(g/2,gh/2\),
and the three mean terms after expansion are
\[
 \frac{gh(g^2+h^2)}2|\delta|^2
       +2gh^2\langle\mu,\delta\rangle+g(2-g)|\mu|^2 .
\]
Setting \(t=\sqrt{gh}|\delta|\le\sqrt V\) gives
\[
 L_b\ge
 \frac g2V+\frac{h(1-2g)}2t^2
       -2\sqrt{gh^3}|\mu|t+g(2-g)|\mu|^2 .                   \tag{CC3}
\]
Minimizing the \(t^2\) term and the cross term separately gives
the coefficient \(\min(g,g^2+h^2)/2\) of \(V\), the cross term
\(-2\sqrt{gh^3}|\mu|\sqrt V\), and the unchanged mean square.
For \(g=1/2\) and \(\mu=0\) this gives \(L_b\ge V/4\), compared
with \(V/6\) in (CS2).

For \(V>0\) use \(x=t/\sqrt V\), \(y=|\mu|/\sqrt V\). The
variance coefficients in (CC2) are at least \(2bg\) times those
in \(V-t^2\). Expand the means, use Cauchy–Schwarz on the cross
term, and complete the square. With \(A=4g(cg+2bh)\),
\(D=2bg\), \(K=2bcg/(cg+2bh)\), and
\(u=4\sqrt{gh}[b+(c-2b)g]/A\), the bound becomes
\[
       \frac{L_c}{V}\ \ge\ D+(K-D)x^2+A(y-ux)^2,
       \qquad 0\le x\le1 .                                  \tag{CC4}
\]
Here \(K\le D\). At \(c=b\) the unconstrained optimum \(x=1,y=u\)
recovers \(K=g/[2(2-g)]\). For fixed \(y\) the minimizer at
\(c=b\) is \(x=1\) if \(g\ge1/2\). If \(0<g<1/2\), it is
\(\min(1,2\sqrt{gh}\,y/(1-2g))\), giving the interior value
\(g/2-g^2 y^2/(1-2g)\) or the endpoint
\(K+g(2-g)(y-u)^2\). Independent upper bounds on \(V\)
and \(|\mu|\) alone cannot improve \(K\). Scaling \(V\) and
\(|\mu|\) down together preserves the minimizing ratio.

If \(g=0\), keep the old nonnegative marked-pair contribution.
For \(g=1\) the two-mark formula is \(L_c\ge c(2V+4|\mu|^2)\),
which implies (CC4) with \(x=0\), \(u=0\), and \(A=4c\).
If \(V=0\), the losses proportional to \(V\) require no normalization.

## A higher positive Taylor coefficient

Use the remainder \(R_a\) and the sharp coefficient \(P_\sharp\)
of (SP2). The positive Taylor remainder obeys
\[
 \mathscr P_a(p+q)\ \ge\
    \frac{31\pi}{1000}\,a\,m_{1/2}(p+q)|Z+Z'|^2
    \qquad(a\ge0).                                           \tag{CC5}
\]
Set \(L=2/3\), \(m=m_{1/2}(p+q)\), and \(d_0=L-m\).
The derivative of the equalized one-negative coefficient \(P_t\)
in (UC1) is at least \(a\pi\int_0^1 v(1-v)\sin\theta\,e^{a\cos\theta}\,dv\),
where \(\theta=\pi(L-tv)\). The derivative of \(R_a(-t)\) is
at least twice the same expression. Apply \(e^{a\cos\theta}\ge
1+a\cos\theta\). Denote by \(S(t)\) and \(C(t)\) the integrals of
\(v(1-v)\sin\theta\) and \(v(1-v)\sin\theta\cos\theta\), respectively.
Then
\[
 C(t)=\tfrac12\sin(4\pi/3-\pi t)I(t),\qquad
 I(t)=\frac{\sin(\pi t)-\pi t\cos(\pi t)}{2(\pi t)^3}
     =\int_0^1 v(1-v)\cos(2\pi t(v-1/2))\,dv .
\]
The integral defining \(I\) decreases on \([0,L]\), where
\(I(0)=1/6\) and \(I(L)>1/10\). The negative contribution to
\(\int_{d_0}^L C(t)\,dt\) is at most
\(\pi/864\), by bounding \(-\sin(4\pi/3-\pi t)\) by
\(\pi(1/3-t)\) on \([1/6,1/3]\). If \(d_0\le1/3\), the
positive contribution on \([1/2,L]\) is at least \(1/240\).
For \(d_0>1/3\) the integrand is nonnegative. Hence the
integrated cosine correction is nonnegative.

The function \(S\) is concave in \(t\), since the sine argument
lies in \([0,2\pi/3]\). Its values at \(1/6\) and \(L\) exceed
\(129/1000\). At \(1/6\) the formula
\(S(1/6)=\cos(\pi/12)I(1/12)\) gives the lower bound
\((2+\sqrt3)/24\). At \(L\) use \(S(L)=(\sqrt3/2)I(1/3)\).
For one negative displacement its magnitude is at most
\(d_0\), so the gap from \(P_\sharp\) is at least
\((129/1000)a\pi m\) before the factor \(1/4\) in \(\mathscr P_a\).

For two negative displacements and \(m\ge1/3\), the positive
displacement is at most \(2d_0\le2/3\). The negative share of
the squared norm is at most \(1/2\), so the full coefficient is
at most \((R_a(-d_0)+e^{-a/2})/2\). Comparing with
\((R_a(-L)+e^{-a/2})/2\) gives the same gap
\((129/1000)a\pi m\). For \(0<m\le1/3\), the two-negative
argument in (UC1) gives a gap of at least
\((2/3)a\pi\int_{d_0}^L S(t)\,dt+21a/800\), with nonnegative
integrated cosine correction. The average
\[
 J(d_0)=\frac1{L-d_0}\int_{d_0}^L S(t)\,dt
\]
is concave as an average of the concave function
\(S(d_0+(L-d_0)v)\) in \(v\in[0,1]\). Direct integration gives
\(J(1/3)=135/(8\pi^3)-9\sqrt3/(4\pi^2)>149/1000\) and
\(J(L)=S(L)>129/1000\). The gap divided by \(a\pi m\) is
therefore at least
\[
       43/500+m/25+21/(800\pi m).
\]
This decreases on \((0,1/3]\), and at \(1/3\) exceeds \(31/250\).
The constant inequalities follow from \(3.1415926<\pi<3.1415927\)
and \(1.7320508<\sqrt3<1.7320509\). At \(a=0\) or \(m=0\)
the claim follows from (SP2). This proves (CC5).
[Sharp positive arc bound](THREE_CELL_SHARP_POSITIVE_ARC_ENVELOPE.md)
[Undamped Taylor estimate](THREE_CELL_UNDAMPED_CENTRAL_VARIANCE.md)

## Coupled variance gain

Let \(R=\mathbb E|Z|^2\). The ordinary balance condition, by the
tilted density calculation of (SV9), gives
\[
 R=(1+y^2)V,\qquad
 y^2\le\chi=\frac{\pi(1-\rho^2)^2}{2\sqrt{1-2\rho^2}}-1 .
                                                               \tag{CC6}
\]
At fixed \(y\), available upper bounds \(R\le M,\ |\mu|\le m_*\)
give \(R\le R_{\max}(y)=\min(M,m_*^2(1+y^{-2}))\) for \(y>0\)
and \(|\mu|\le\min(m_*,y\sqrt{M/(1+y^2)})\).
The variance cap \(V\le M\) by itself gives no upper bound for
the normalized mean \(y\).

The negative Taylor remainder supplies the maximum of
\[
 q_1=\frac43-2\sqrt{2/3}|\mu|+2|\mu|^2-3R,\qquad
 q_2+\frac98 h x^2,\qquad q_2=\frac23-R+2bg .                 \tag{CC7}
\]
The second alternative uses (UC5) with \(\ell\) replaced by \(bw\).
Indeed \(1-|p|^2\ge 4bw-6(bw)^2\ge(4-6b)bw\). In (UC5) the
weighted dispersion divided by \(V\) is \(bgV_G/V+bhx^2\),
and the squared covariance divided by \(V\) is \(b^2ghx^2\).
Keeping the latter and the contrast term of the dispersion gives
\(6b(1-b)hx^2=(9/8)hx^2\). This estimate uses the negative Taylor
remainder. The penalty (CC4) uses the positive Taylor remainder.
The first-angular deficit remains available. At each bootstrap step
the combined gain replaces the preceding variance gain.

The normalized coefficient for the positive Taylor remainder is
\(\eta_c[D+(K-D)x^2+A(y-ux)^2]\), with
\(\eta_{1/4}=21\pi^3/1024\) by (UC1) and
\(\eta_{1/2}=31\pi^3/1000\) by (CC5). The checker maximizes the
resulting lower bound with (CS3). Thinning attains the certified
lower mark probability exactly, even when the gain depends on
\(g\) nonmonotonically.

The scalar cover divides \([0,\sqrt\chi]\) into intervals with
directed endpoints. On each interval the lower endpoint bounds
\(R_{\max}\) above, and the upper endpoint bounds \(|\mu|\) above.
The quartic coefficients decrease with these upper bounds in the
checked range \(m_*<\sqrt{2/3}/2\). Once the lower quartic
coefficients are fixed, the switch between the two alternatives
of (CC7) is at \(x=\sqrt{(q_1-q_2)/(9h/8)}\) if \(q_1>q_2\)
and \(h>0\). On either side, minimizing (CC4) over the interval
in \(y\) uses the squared distance of \(ux\) to that interval.
It is a piecewise quadratic in \(x\). The checker encloses the
breakpoints, overlaps the quartic branches at their switch, and
bounds the quadratic by the endpoint and admissible vertex values.
Where a directed distance breakpoint is uncertain, dropping the
distance gives a lower bound.

The resulting bound uses the same signed clipping, trial mean
projection, moment and centrality tables, and radial reserve as
the central-shift bootstrap. The quadratic central mass dual
(CM2)–(CM4) affords a separate way to enlarge the admissible
thinned probability \(g\), and (CM5)–(CM7) retain more
information in the upper raw moment.
[Tilted mean and scalar bootstrap](THREE_CELL_SHARP_VARIANCE_ABSORPTION.md)
[Quadratic central mass dual](THREE_CELL_CENTRAL_MASS_DUAL.md)

## Bounds retaining the radial density

Write \(dJ=J'_m\,d\nu\), \(W=d\mu_1/dJ\le B\), and decompose
\(Z=A_0 v\phi+r\) with \(\|\phi\|_J=1\),
\(\langle r,v\phi\rangle_J=0\) and
\(\|r\|_J^2\le A_0^2 H^2\). For any \(\lambda>B\), define
\(S_\lambda=\int\phi^2/(\lambda-W)\,dJ\). Then
\[
  \mathbb E_{\mu_1}|Z|^2
       \le A_0^2\left[\lambda(1+H^2)-S_\lambda^{-1}\right].
                                                               \tag{CC8}
\]
Indeed, put \(Y=A_0 v\phi\), subtract \(\lambda|Z-Y|^2\)
and \(2\sigma\langle Z-Y,Y\rangle\) from \(W|Z|^2\)
pointwise, and complete the square in \(Z\). The resulting
upper expression is \([(\lambda-\sigma)^2/(\lambda-W)+
2\sigma-\lambda]|Y|^2\). Integration cancels the last pairing
and bounds the residual cost by \(\lambda A_0^2H^2\).
Minimization in \(\sigma\) gives (CC8).

Let \(Z_*=\Pi_{\Delta_3-p_*}(Y)\) and
\(\|Z-Z_*\|_J^2\le A_0^2\tau\), the budget after the signed
projection cost. Completing the square around \(Z_*\) and
using \(|Z|^2\le 2/3\) give
\[
 \mathbb E_{\mu_1}|Z|^2
 \le \lambda A_0^2\tau
   +\int \min\left(\frac23,\frac{\lambda}{\lambda-W}|Z_*|^2\right)
       d\mu_1 .                                               \tag{CC9}
\]
In each radial panel, nonexpansiveness
\(|Z_*|\le|Y|\) gives an upper moment bound after multiplying
by the directed upper value of \(\lambda/(\lambda-W)\).
The purity bound \(2/3\) gives a separate upper bound without
this multiplier. The smaller of their integrals on each panel
is still an upper bound. The outer tail can use \(2/3\) alone.

In (CC8) the checker bounds
\(S_\lambda=\lambda^{-1}(1+\int \phi^2/(\lambda-W)\,d\mu_1)\)
from above. It uses upper \(W\) values on the same radial panels
and bounds the raw tail by its previous bound divided by
\(\lambda-B\). Increasing \(S_\lambda\) increases the right
side of (CC8). The five choices of \(\lambda/B\) are
\(9/8,5/4,3/2,2,3\), rounded up to bound a rational
multiple of the directed upper bound \(B\). The checker
minimizes both moment bounds with the existing raw-moment cap.

The refined clipping stage searches a larger set of rational
shifts in (SS1). Its derivative estimate chooses the next trial
shift. At each selected shift, rejection uses only a directed
lower bound on the value in (SS1). The search need not find
the best shift for any rejection to be valid.
[Shifted clipping inequality](THREE_CELL_SIGNED_SHIFT_BOOTSTRAP.md)

## Matched point tests

At \(\rho=17/25\), the tests below use the original 16 direction
bins, 32 amplitude bins, 1,200 clip panels and 4,096 raw panels.
The bootstrap begins at \(12/25=0.48\). Values shown for gain
bounds are rounded for comparison. The exact decisions are made
before rounding.

| Gain calculation | First gain lower bound | Result at \(17/25\) |
| --- | ---: | --- |
| CS3 | 0.473691 | Initial update stalls |
| CC4 and CC6 with the original cap and quartic loss | 0.492328 | Passes in 18 advances |
| CC5 with the unconditional marked bound \(K\) | 0.517306 | Passes in 8 advances |
| CC4–CC7 | 0.517306 | Passes in 8 advances |

The full conditional calculation lowers the final operator upper
bound at this point from \(1.964140\) in the preceding row to
\(1.951744\). At \(683/1000\) with 32 directions, 64 amplitudes,
2,400 clip panels and 6,144 raw panels, CS3 stalls at the seed.
CC4 and CC6 under the original cap pass the seed and exhaust the
24-stage budget. The new cap passes in 10 advances and the full
gain passes in 9. These point comparisons isolate the change in
the inequalities at identical numerical resolution.

The matched point calculations use the
[conditional checker](check_three_cell_conditional_central_shift_bootstrap.py),
with equal start and stop and the point option. The CS3 row uses
the quarter cap, zero normalized-mean subdivisions and no quartic
contrast. The second row uses eight subdivisions at the quarter
cap and no quartic contrast. The third uses the half cap and zero
subdivisions. The last uses the half cap, eight subdivisions and
the quartic contrast.

## The remaining bootstrap obstruction

Point tests at \(0.689\), \(0.690\), and \(0.700\), with 96
directions, 192 amplitudes, 16 mean subdivisions, 4,800 clip
panels, and 10,240 raw panels, return first gain lower bounds
of about \(0.45994,\ 0.42216,\ 0.21665\) against the seed \(0.48\).
The limiting amplitude bin at \(0.690\) has a raw moment bound
of about \(0.29069\), a tilted mean bound of \(0.16750\), and a
central mass bound of \(0.01171\). At \(0.700\) the limiting raw
moment bound is about \(0.45002\) and its central mass bound is
zero. Its full reported gain is the central quartic alternative
\(2/3-R\) with \(R\) set to the upper bound. These failures
occur at the gain update preceding a final operator comparison.

For a separate test, let \(s\) be the same-label statistic of
(SV1) divided by \(V\), and let \(q\ge0\) be a lower quartic
coefficient from (CC7). The old positive same-label coefficient
and the larger of the two lower quartic coefficients give
\[
  \inf_{s\ge0}\left[\frac{96}{25}s+\max(q,1/2-4s)\right]
       = \max(q,12/25+q/25).
\]
Using this bound alongside the conditional gain gives a strict
first advance at all three points in a separate probe. The
stages then stall near \(0.4972,\ 0.4962,\ 0.4885\), respectively.
A larger seed by itself therefore leaves a variance absorption
shortfall in these tests.

## Shifted projected references

For \(\eta>-1\), let \(\lambda=1+\eta\) and
\(Z_\eta=\Pi_{\Delta_3-p_*}(\lambda A_0v\phi)\). Orthogonality
of the original residual and the projection inequality give
\[
 \|Z-Z_\eta\|_J^2
 \le A_0^2\big[H^2+\eta^2-\lambda^2 I_2(\lambda A_0)\big],
                                                               \tag{CC10}
\]
where \(A'^2 I_2(A')\) is the squared clipping distance of
\(A'v\phi\). Indeed \(\|Z-\lambda A_0v\phi\|_J^2=
\|r\|_J^2+\eta^2A_0^2\), and projection subtracts its squared
distance without increasing the residual to \(Z\).

On an amplitude interval \([A_-,A_+]\), the existing lower
clipping table at \(\lambda A_-\) supplies the expense throughout
the bin, by monotonicity of \(I_2\). If the resulting upper
residual budget in (CC10) is \(A_0^2\tau_\eta\), use
amplitude \(\lambda A_+\) and scaled budget
\(\tau_\eta/\lambda^2\) in (CC9). The same budget gives the
central mass bound (CS5) around \(Z_\eta\), with the upper tilted
residual ratio \(\sqrt{B\tau_\eta}/\lambda\) when the amplitude
is scaled by \(\lambda\). Each shift gives simultaneously
valid moment and mass bounds for the original profile. They
can be minimized for the raw moment and maximized for the
central mass over any finite set of shifts.

Using (CC10) in (CC9) alone improves the three first-gain bounds
above to about \(0.47483,\ 0.43667,\ 0.23106\), which still fall
below the seed. Using it also in (CS5) recovers central mass that
the original residual bound loses on the larger-amplitude bins.

With the shifted bounds on both the moment and central mass, the
finer directed point test at \(0.690\) passes in 13 advances.
At \(0.692\) the gain is still increasing at the 24-stage limit.
A separate longer point run stalls at gain \(1.8038\) with the
degree-192 upper norm bound \(2.00837\), although the finite
Rayleigh lower bound is \(1.97445\). At the attained gain a
224-mode directed terminal test gives an upper bound of
\(1.980785\). The spectral tail is the active loss in that
point calculation. The longer calculation and higher tail
order were tested at the point only.
The first gain lower bounds at \(0.695,\ 0.6975,\ 0.700\) are
about \(0.41497,\ 0.31015,\ 0.23843\). At \(0.700\) the limiting
bin still permits a raw moment of \(0.42841\) while its central
mass lower bound is only about \(0.000045\). The improvement moves
the limiting bin, and the large central estimates on previously
limiting bins alone do not control the new worst case.

The proof of (CC5) also leaves higher radial powers available.
In its notation, \(C(t)\ge1/40\) on \([1/2,L]\). For
\(d_0\ge1/3\), this interval overlaps \([d_0,L]\) in length
at least \(m/2\), giving an integrated cosine term of at least
\(m/80\). For \(d_0\le1/3\), integrating the sine in \(C(t)\)
on \([1/3,L]\) with \(I(t)>1/10\) gives a net bound of
\(1/(40\pi)-\pi/864>1/240\ge m/120\). Thus the integrated
cosine term is at least \(m/120\) in every case. On the overlap
of \([1/2,L]\) with \([d_0,L]\), whose length is at least \(m/3\), and \(3/4\le v\le7/8\), one has
\(\sin\theta\ge1/4\), \(\cos\theta\ge1/2\), and
\(v(1-v)\ge7/64\). Keeping the exponential remainder after
the tangent, and using the \(2/3\) two-negative factor and the
\(1/4\) Taylor normalization, adds to (CC5) the lower bound
\[
 m|Z+Z'|^2
 \left[\frac{\pi a^2}{720}
       +\frac{7\pi a}{36864}(e^{a/2}-1-a/2)\right].
\]
Since \(a\) is proportional to the product of the two radii,
these higher powers admit their own tilted radial measures.
For a higher tilted probability measure \(\mu_j\), its density
relative to \(\mu_1\) increases with radius. A certified
\(\int\ell\,d\mu_1\ge e\) therefore gives
\(\int\ell\,d\mu_j\ge\mu_j([0,r_e])/4\), where
\(\mu_1([0,r_e])=4e\). This follows by placing the allowed
mass of \(0\le\ell\le1/4\) on the lowest relative density.
The current checker uses only the first radial power.

Beyond \(1/\sqrt2\), the current tilted \(L^2\) density bound
(CC6) also ceases to be finite.

## Directed correlation cover

The adjoining receipts cover \([339/500,69/100]\) by 760
rational slabs. The largest stored upper bound for the full operator
norm is \(1.9989918426991835<1999/1000\). The checkers retain the
\(10^{-5}\) preliminary radial reserve and verify the full norm
after accounting for the Hermite tail. The original 242-slab
receipt through \(339/500\) reproduced byte for byte before
running this extension.
[Original directed receipt](three_cell_central_shift_bootstrap_verification.json)

| Added correlation interval | Accepted slabs | Largest operator upper bound | Receipt |
| --- | ---: | ---: | --- |
| 339/500–683/1000 | 257 | 1.9988763805891472 | [JSON](three_cell_conditional_central_shift_through_683_verification.json) |
| 683/1000–1369/2000 | 48 | 1.9985979880448372 | [JSON](three_cell_weighted_conditional_central_shift_683_6845_verification.json) |
| 1369/2000–137/200 | 32 | 1.997906152603095 | [JSON](three_cell_weighted_conditional_central_shift_6845_685_verification.json) |
| 137/200–1373/2000 | 96 | 1.998658619486881 | [JSON](three_cell_weighted_conditional_central_shift_685_6865_verification.json) |
| 1373/2000–11/16 | 133 | 1.998910523638598 | [JSON](three_cell_weighted_conditional_central_shift_6865_6875_verification.json) |
| 11/16–86/125 | 93 | 1.9988439398095463 | [JSON](three_cell_weighted_conditional_central_shift_6875_688_verification.json) |
| 86/125–2753/4000 | 8 | 1.995466335671175 | [JSON](three_cell_shifted_reference_central_shift_688_68825_verification.json) |
| 2753/4000–689/1000 | 38 | 1.9989918426991835 | [JSON](three_cell_shifted_reference_central_shift_68825_689_verification.json) |
| 689/1000–69/100 | 55 | 1.9986285138083681 | [JSON](three_cell_shifted_reference_central_shift_689_690_verification.json) |

The directed runs use Python 3.12.3, python-flint 0.9.0,
NumPy 1.26.4 and 110-bit Arb arithmetic in the canonical
checkout. Each receipt records the exact checker source hashes.
The worker count can be reduced for replay.
[Conditional checker](check_three_cell_conditional_central_shift_bootstrap.py)
[Weighted checker](check_three_cell_weighted_conditional_central_shift.py)
[Shifted-reference checker](check_three_cell_shifted_reference_central_shift.py)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_conditional_central_shift_bootstrap.py \
  --start 339/500 --stop 683/1000 --width 1/32000 --workers 12 \
  --directions 32 --amplitude-bins 64 --mean-subdivisions 8 \
  --clip-panels 2400 --raw-panels 6144

OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_weighted_conditional_central_shift.py \
  --start 683/1000 --stop 1369/2000 --width 1/32000 --workers 12 \
  --directions 32 --amplitude-bins 64 --mean-subdivisions 8 \
  --clip-panels 2400 --raw-panels 6144 --shift-search adaptive

OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_weighted_conditional_central_shift.py \
  --start 1369/2000 --stop 137/200 --width 1/64000 --workers 12 \
  --directions 64 --amplitude-bins 128 --mean-subdivisions 16 \
  --clip-panels 3600 --raw-panels 8192 --shift-search adaptive

OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_weighted_conditional_central_shift.py \
  --start 137/200 --stop 1373/2000 --width 1/64000 --workers 12 \
  --directions 64 --amplitude-bins 128 --mean-subdivisions 16 \
  --clip-panels 3600 --raw-panels 8192 --shift-search adaptive

OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_weighted_conditional_central_shift.py \
  --start 1373/2000 --stop 11/16 --width 1/128000 --workers 12 \
  --directions 64 --amplitude-bins 128 --mean-subdivisions 16 \
  --clip-panels 3600 --raw-panels 8192 --shift-search adaptive

OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_weighted_conditional_central_shift.py \
  --start 11/16 --stop 86/125 --width 1/128000 --workers 12 \
  --directions 96 --amplitude-bins 192 --mean-subdivisions 16 \
  --clip-panels 4800 --raw-panels 10240 --shift-search adaptive

OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_shifted_reference_central_shift.py \
  --start 86/125 --stop 2753/4000 --width 1/32000 --workers 12 \
  --directions 32 --amplitude-bins 64 --mean-subdivisions 8 \
  --clip-panels 2400 --raw-panels 6144 --shift-search adaptive

OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_shifted_reference_central_shift.py \
  --start 2753/4000 --stop 689/1000 --width 1/32000 --workers 12 \
  --directions 32 --amplitude-bins 64 --mean-subdivisions 8 \
  --clip-panels 2400 --raw-panels 6144 --shift-search adaptive

OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_shifted_reference_central_shift.py \
  --start 689/1000 --stop 69/100 --width 1/32000 --workers 12 \
  --directions 64 --amplitude-bins 128 --mean-subdivisions 8 \
  --clip-panels 3600 --raw-panels 8192 --shift-search adaptive
~~~


By the preceding direct interval and fixed-mass dimension reduction,
the regular simplex is the unique balanced Gaussian three-cell
maximizer for \(0<\rho\le 69/100\) in every dimension \(d\ge2\),
up to rotation, relabelling and null sets. The strict reserved
radial bound and full first-angular deficit also give the same
planar transfer margin as the previous bootstrap and a positive
unevaluated right neighborhood.
[Planar transfer and endpoint continuation](THREE_CELL_CENTRAL_SHIFT_BOOTSTRAP.md)

For each fixed \(0<\rho\le 69/100\) and \(\varepsilon>0\), there
are \(D\) and \(\tau>0\), independent of the number of voters,
such that every balanced ternary rule with all degree-at-most-\(D\)
influences bounded by \(\tau\) has retain-and-resample stability
at most the limiting plurality stability plus \(\varepsilon\).
Use Theorem 7.1 for transfer and Lemma 7.3 for the plurality limit.
[Isaksson–Mossel](https://arxiv.org/pdf/0903.3362)
