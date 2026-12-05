# Radial propagation of the simplex phase

Fix \(r\in[.90,.91]\) and a balanced ordinary planar partition
\(f=1_A\) with \(S_r(f)\ge S_r(T)\). Let \(P\) be the orthogonal average
under simultaneous rotation by \(120^\circ\) and matching cyclic
permutation of the labels. Put \(F=Pf\), \(H=f-F\), and
\(b=\|T_{\sqrt r}H\|_2\). For some centered labeled simplex \(T_*\) in
the orientation of \(P\),
\[
 \gamma_2(A\ne T_*)\le 35b+170000b^2+1.2\cdot10^{-9}.            \tag{RP1}
\]
Every actual maximizer with \(b\le1.08\cdot10^{-5}\) is therefore
the simplex, by the strict \(4\cdot10^{-4}\) winner basin. The
distance estimate itself holds for any challenger with the stated
value assumption.
[Strict winner basin on the band](THREE_CELL_LARGER_WINNER_BASIN.md)

The analytic comparison also gives global quadratic control by the
cyclic deficit on every compact subinterval of \((0,1)\), as proved
below.

## A first angular anchor

The three circular widths of \(F\) are \(1/3\).
Circular rearrangement and orthogonality give
\(0\le D:=S_r(T)-S_r(F)\le b^2\).
Use \(d=1-r^2\), the radius \(R=|x|\), and angle measure
\(d\theta/(2\pi)\).
With \(\omega=e^{2\pi i/3}\), the scalar code
\(u=\sum_i\omega^i F_i\) is in the positive cyclic character.
Let \(A(R)\) be its Fourier coefficient at angular frequency one.
Write
\[
 c_1=\frac{3\sqrt3}{2\pi},\quad
 \sigma_r=\frac{d}{1+3r/16},\quad
 k_r=\frac{\pi r d}{6(1+3r/16)^3},\quad
 d\mu(R)=\sqrt{\frac2\pi}\sigma_r^{-3/2}R^2e^{-R^2/(2\sigma_r)}\,dR .
\]
The two-mode equal-width extraction gives
\[
 k_r\left(c_1^2-\left|\int A(R)\,d\mu(R)\right|^2\right)\le D .
                                                               \tag{RP2}
\]
For the normalization, the two-mode relation is
\(\Delta_2\ge-(3/4)\Delta_1\) at widths \(1/3\), valid for
fractional slices by (TME1). The derivative minorant of
\(e^{az}\) at \(z=-3/16\) therefore gives the lower loss
\(a e^{-3a/16}\Delta_1\) at \(a=rRS/d\). The three label
first-mode pairings sum to
\(\frac13\operatorname{Re}(A(R)\overline{A(S)})\), since their
first coefficients equal \(A(R)/3\) times the conjugate label
roots. Each pairing loss is nonnegative by the circular
first-mode cap. Now \(RS\le(R^2+S^2)/2\) gives the separated
radial density, with scale \(\sigma_r\) in \(t=R^2/2\).
The resulting coefficient is
\(2r\Gamma(3/2)^2\sigma_r^3/(3d^2)=k_r\).
[Two-mode extraction (PA4)](THREE_CELL_PHYSICAL_ORBIT_ANGULAR_MIXING.md#pa4-optimized-two-mode-extraction-with-the-same-chirality-merges)
[Density form of the two-moment bound (TME1)](THREE_CELL_SHARP_TWO_MODE_ENERGY.md#tme1-the-exact-energy-of-the-first-two-fourier-moments)

Rotate the reference simplex to match the phase of \(\int A\,d\mu\),
choosing any phase if the mean is zero, and call it \(T_*\). Put
\(m(R)=c_1-\operatorname{Re}(e^{-i\vartheta}A(R))\), where
\(e^{i\vartheta}\) is the aligned coefficient phase. By (RP2),
\(\int m\,d\mu\le b^2/(k_r c_1)\). Write
\(\delta(R)=\int[1-F_R\cdot T_*]\,d\theta/(2\pi)\). This is
also the actual ordinary angular disagreement of \(f_R\) with
\(T_*\), because the reference is invariant under \(P\).
Transfer to an angular label other than its reference winner
at depth \(s\) from the nearer sector edge loses at least
\(\sqrt3\sin s\) in the real first coefficient. The depth
\(s\) is uniform on \([0,\pi/3]\). Filling the lowest-depth
set of mass \(\delta(R)\) minimizes this loss and gives
\[
 m(R)\ge\frac{3\sqrt3}\pi
        \left[1-\cos\left(\frac{\pi\delta(R)}3\right)\right]
      \ge c_1\delta(R)^2,\qquad
 \int\delta(R)^2\,d\mu\le \frac{b^2}{k_r c_1^2}.            \tag{RP3}
\]
The last pointwise inequality uses the chord bound for
\(\sin u\) on \(0\le u\le\pi/6\).

## The full angular kernel pays outward growth

Let \(K_a\) denote circular convolution by \(e^{a\cos\theta}\)
with normalized angular measure, and write \(S_a^*= \langle
T_*,K_aT_*\rangle\) for the corresponding angular self-pairing.
For a fractional cyclic slice \(f_R^*=F_R\), let
\[
 \ell_a(F_R)=\langle T_*-F_R,K_aT_*\rangle,\qquad
 a_R=\frac{rR^2}{d},\quad a_{RS}=\frac{rRS}{d},\qquad
 q(R)=\sqrt{\frac{e^{-a_R}}{a_R}\ell_{a_R}(F_R)} .
\]
Define \(q\) arbitrarily at \(R=0\). Angular self-rearrangement
gives
\(\langle F_R-T_*,K_a(F_R-T_*)\rangle\le2\ell_a(F_R)\).
The Fourier coefficients of \(K_a\) are nonnegative by its
power series in the two functions \(e^{i\theta},e^{-i\theta}\),
so Cauchy–Schwarz in this quadratic form gives
\[
 S_a^*-\langle F_R,K_a F_S\rangle
   \ge\left(\sqrt{\ell_a(F_R)}-\sqrt{\ell_a(F_S)}\right)^2 .
                                                               \tag{RP4}
\]

For a transfer between reference labels \(i,j\), measure the
angle \(u\) into the sector \(i\) from its boundary with \(j\).
In the sector \(i\) we have \(u\in[0,2\pi/3]\), and the angular
score difference of \(i,j\) at that point is
\[
 G_a(u)=\frac{1}{2\pi}\int_0^{2\pi/3}
     e^{a\cos(u-v)}
         [1-e^{-2a\sin u\sin v}]\,dv.
\]
Reflection in the pair line gives this formula. It shows
\(e^{-a}G_a(u)/a\) is nonincreasing in \(a\), since the
integrand after normalization is a product of the
nonincreasing factors \(e^{-a(1-\cos(u-v))}\) and
\((1-e^{-2a\sin u\sin v})/a\).
It is bounded above by \((3/(2\pi))\sin u\).
The corresponding real first-coefficient gap is
\(\sqrt3\sin u\). Integrating the transfer comparison gives
\[
 q(R)^2\le\frac{\sqrt3}{2\pi}\,m(R),\qquad
 \int q(R)^2\,d\mu\le\frac{b^2}{3k_r}.                         \tag{RP5}
\]
For \(R\le S\), \(a_R\le a_{RS}\le a_S\).
Transfer monotonicity gives
\( e^{-a_{RS}}\ell_{a_{RS}}(F_R)\le a_{RS}q(R)^2\) and
\( e^{-a_{RS}}\ell_{a_{RS}}(F_S)\ge a_{RS}q(S)^2\).
Thus (RP4) at \(a=a_{RS}\) bounds the loss below by
\(a_{RS} e^{a_{RS}}(q(S)-q(R))_+^2\).
The radial Lebesgue density for the resulting integral is
\[
 C_r(R,S)=\frac{rR^2S^2}{d^2}
       \exp\left[-\frac{(R-S)^2}{2d}-\frac{RS}{1+r}\right].
\]
In particular,
\[
 2\int_{R<S} C_r(R,S)(q(S)-q(R))_+^2\,dR\,dS\le b^2 .
                                                               \tag{RP6}
\]
The factor two is from symmetry of the original pair loss.
No extra budget is inferred by adding (RP5) to (RP6).

For adjacent panels \(I_{j-1},I_j\) of common length \(l\),
set \(Q_j=(l^{-1}\int_{I_j}q^2\,dR)^{1/2}\).
If \(C_j>0\) is a lower bound of \(C_r\) on their rectangle,
let \(e_j=2\int_{I_{j-1}\times I_j}C_r(R,S)(q(S)-q(R))_+^2\,dR\,dS\).
The rectangles are disjoint up to null sets. The triangle inequality
in the two uniform panel laws gives
\(Q_j\le Q_{j-1}+\sqrt{e_j/(2C_j l^2)}\).
Cauchy–Schwarz over the increments and (RP6) give
\[
 Q_j\le Q_0+b\left(\sum_{i=1}^j(2C_i l^2)^{-1}\right)^{1/2}.
 \tag{RP7}
\]
The complete radial pair kernel puts the cost
\(\exp[-RS/(1+r)]\) on nearby panels.

## Conversion to ordinary disagreement

At each reference angle the largest competing angular
score belongs to the nearest competing bisector.
Indeed the convolution of an arc with \(e^{a\cos\theta}\)
is decreasing with circular distance from its center, by
differentiating its two endpoints. Thus the smallest pair
gap at depth \(u\in[0,\pi/3]\) is \(G_a(u)\). Put
\(A=2\pi/3\). Rearranging the reflected integrals gives
\[
 e^{-a}G_a(u)=\frac{1}{2\pi}
 \left[2\int_0^u e^{-a(1-\cos v)}\,dv
       -\int_{A-u}^{A+u}e^{-a(1-\cos v)}\,dv\right].
\]
In the first integral use \(1-\cos v\le v^2/2\) and
\(e^{-z}\ge1-z\) to get at least
\((5/6)\min(u,1/\sqrt a)\). The second integral is at most
\(2u e^{-a/2}\). For \(a\ge6\),
\(u e^{-a/2}\le (\pi/3)\sqrt6\,e^{-3}\min(u,1/\sqrt a)\).
Hence \(e^{-a}G_a(u)\ge .22\min(u,1/\sqrt a)\).
As in (RP3) minimize over the disagreement by filling the
lowest-angle depths first. If
\(\delta(R)\le3/(\pi\sqrt{a_R})\), the integral of the
truncated depth on this set is \(\pi\delta(R)^2/6\).
Otherwise it is
\(\delta(R)/\sqrt{a_R}-3/(2\pi a_R)\ge
\delta(R)/(2\sqrt{a_R})\).
On \(R\ge1.15\) we have \(a_R>6\) uniformly, so both cases give
\[
 \delta(R)\le
   \sqrt{\frac{6a_R}{.22\pi}}\,q(R)
           +\frac{2}{.22}a_R^{3/2}q(R)^2 .                  \tag{RP8}
\]

For a panel on which \(a_R\ge6\), write \(w(R)=R e^{-R^2/2}\),
\(w_j=\sup_{I_j}w\), \(m_j=\int_{I_j}w\,dR\), and
\(\bar a_j=\sup_{I_j,r}a_R\). For (RP8) the integrated linear
coefficient is at most \(\sqrt{l w_j m_j}\sqrt{6\bar a_j/(.22\pi)}\),
and the integrated quadratic coefficient is at most
\(2 l w_j\bar a_j^{3/2}/.22\).

Below the start \(R_0>0\) of the radial panels, use (RP3) and
Cauchy–Schwarz, which bound this part by
\[
 \frac{b}{c_1\sqrt{k_r}}
 \left[\sqrt{\frac\pi2}\,\sigma_r^{3/2}
       \int_0^{R_0}e^{(1/(2\sigma_r)-1)R^2}\,dR\right]^{1/2}.
\]
The directed replay on \([.90,.91]\) encloses this integrand on 100
panels, using the smaller \(\sigma_r\) in the exponent and the larger
value in the prefactor.

## Global quadratic control on any compact correlation interval

Let \(I=[r_-,r_+]\subset(0,1)\). For every ordinary balanced \(f\)
and \(r\in I\) there is a labeled centered simplex \(T_*\) with
\[
 \gamma_2(A\ne T_*)^2
       \le C_I\bigl(S_r(T)-S_r(Pf)\bigr),\qquad C_I<\infty .
 \tag{RP9}
\]
Indeed the proof of (RP2)–(RP8) uses the cyclic deficit
\(D=S_r(T)-S_r(Pf)\ge0\), and the estimates there hold for all \(r\)
with \(b\) replaced by \(\sqrt D\). Choose \(R_0\ge1\) so large
that \(r_- R_0^2/(1-r_-^2)\ge6\) and take all unit panels with left
radii \(R_0+j\), \(j\ge0\). Since \(\delta\le1\), on a large-radius
slice the two cases proving (RP8) also give
\[
 \delta(R)\le q(R)\max\left\{
             \sqrt{\frac{6a_R}{.22\pi}},\sqrt{\frac{2a_R^{3/2}}{.22}}
                         \right\}.
\]
In the quadratic case this uses \(\min(1,x^2)\le x\) for \(x\ge0\).
The displayed coefficient is at most \(c_I(1+R)^{3/2}\).
The density in (RP5) has a positive uniform lower bound on
the first panel of this chain, so \(Q_0\le c_I\sqrt D\).
For its \(j\)-th adjacent transition the product rectangle
has \(|R-S|\le2\) and \(RS\le(R_0+j+1)^2\); hence
\(C_j\ge c'_I e^{-(R_0+j+1)^2/(1+r_-)}\) with \(c'_I>0\).
Equation (RP7) gives
\[
 Q_j\le c''_I\,\sqrt D(1+\sqrt j)\,
                   e^{(R_0+j+1)^2/(2(1+r_-))}.
\]
Multiplying by the radial density on the panel and integrating
the linear estimate for \(\delta\) is summable: the exponent
\(-(R_0+j)^2/2+(R_0+j+1)^2/(2(1+r_-))\) has strictly negative
quadratic coefficient. The bounded part below \(R_0\) is also
at most a constant times \(\sqrt D\) by the tilted integral.
This proves (RP9) after squaring.

## Directed comparison on the band

First strengthen the linear contribution in (RP8) when the circular
disagreement is small. Put \(c=1/4\). For \(a\ge6\) and depth
\(u\le c/\sqrt a\), retain the Taylor integral through the full short
depth to obtain
\[
 e^{-a}G_a(u)\ge k(a)\,u,\qquad
 k(a)=\frac{1-c^2/6-e^{-a/2}}\pi.
\]
If \(\delta(R)\le3c/(\pi\sqrt{a_R})\), the rearranged depth
integral is supported in this short range, so
\(a_R q(R)^2\ge k(a_R)\pi\delta(R)^2/6\).
Otherwise use the two truncated-depth cases of (RP8).
If \(\delta(R)\le3/(\pi\sqrt{a_R})\), the quadratic
bound there implies
\(a_Rq(R)^2\ge .22 c\,\delta(R)/(2\sqrt{a_R})\).
If \(\delta(R)\) exceeds that limit, the other case gives
the same inequality, even with \(c\) replaced by one.
Both cases together give
\[
 \delta(R)\le
   \sqrt{\frac{6a_R}{\pi k(a_R)}}\,q(R)
          +\frac{2a_R^{3/2}}{.22c}\,q(R)^2\qquad (a_R\ge6).
                                                               \tag{RP10}
\]

Use 23 panels \(I_j=[.44+.26j,.70+.26j]\) with \(0\le j<23\)
and common width \(l=.26\). Their union extends through \(6.42\).
Use the tilted estimate (RP3) below \(1.22=\inf I_3\) and
the trivial bound on the Gaussian tail past \(6.42\).
For \(j\ge3\), \(a_R>6\) throughout \(I_j\), and (RP10)
gives an integrated cost of at most
\(\alpha_j Q_j+\chi_j Q_j^2\), where
\[
 \alpha_j=\sqrt{\frac{6l w_j m_j\bar a_j}{\pi k(\underline a_j)}},
 \qquad
 \chi_j=\frac{2l w_j\bar a_j^{3/2}}{.22c}.
\]
The definitions of \(Q_j,w_j,m_j,\bar a_j\) are the same
as above with these new panels. Here \(\underline a_j\)
is \(r=.90\), \(R=\inf I_j\) in \(a_R\).
Set \(\alpha_j=\chi_j=0\) on the first three panels.

For any \(i<j\), let
\(W_{ij}=2l^2\inf_{I_i\times I_j,r} C_r(R,S)\), or any
positive lower bound on that expression. The product
panel argument in (RP7) gives
\(Q_j-Q_i\le \sqrt{e_{ij}/W_{ij}}\), where \(e_{ij}\)
is the term of (RP6) in this ordered panel rectangle,
including the factor two. All such rectangles have
disjoint interiors and \(\sum_{i<j}e_{ij}\le b^2\).
A directed lower bound on \(W_{ij}\) uses the smaller
rate, larger \(d\), and both left radii in the prefactor.
In the exponent use the smaller \(d\) and smaller \(1+r\),
and maximize the resulting quadratic exponent over the
four rectangle corners. This corner test is valid by
separate convexity in the two radii.
From (RP5) one also has
\(\sum_j 3 k_r l\,v_j Q_j^2\le b^2\), where
\(v_j\) is any positive lower bound on the tilted radial
density in the panel. Compute \(v_j\) with the larger
\(\sigma_r\) in the prefactor, the smaller in its exponent,
and then the smaller of the two panel endpoint values;
the resulting function has no interior minimum.

Let \(f_{ij}\ge0\), \(i<j\), be forward routing amounts, and
let \(s_j\) be the portion of the linear demand for panel
\(j\) supplied by its tilted anchor. Require the exact
conservation identity
\[
 \alpha_j=s_j+\sum_{i<j}f_{ij}-\sum_{i>j}f_{ji}.
\]
Then \(\sum_j\alpha_jQ_j=\sum_j s_jQ_j+
\sum_{i<j}f_{ij}(Q_j-Q_i)\). The two energy bounds and
Cauchy–Schwarz give
\[
 \sum_j\alpha_jQ_j\le b
 \left[
   \left(\sum_j\frac{s_j^2}{3k_r l v_j}\right)^{1/2}
     + \left(\sum_{i<j}\frac{f_{ij}^2}{W_{ij}}\right)^{1/2}
 \right].
                                                               \tag{RP11}
\]
An adjacent chain suffices for the separately quadratic
\(\sum_j\chi_jQ_j^2\) by (RP7). This use of both bounds
only estimates two terms of the distance and does not
sum their energy budgets.

The input contains nonnegative integer routing proportions
with common denominator \(10^9\). The replay starts at the
last panel and works in reverse order. At panel \(j\) it
distributes its own demand plus all already routed demands
from later panels to the earlier panels according to these
proportions. The remaining fraction uses the anchor at
\(j\). For panels \(j\ge5\) all demand is routed to earlier
panels, and anchors are used only on the first five panels.
This construction enforces the conservation identity
exactly for the real demands defined above. A floating
panel calculation proposed the proportions; the directed
estimate needs no approximation guarantee for that
calculation. With the low-radius tilted integral bounded as
before, the resulting total linear coefficient is less
than \(35\), the coefficient from the quadratic panel
bound is less than \(170000\), and \(e^{-6.42^2/2}<1.2
\cdot10^{-9}\). At \(b=1.08\cdot10^{-5}\) the sum of
these upper bounds is strictly less than \(4\cdot10^{-4}\).

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_phase_propagation.py

[Directed panel bounds](check_three_cell_radial_phase_propagation.py)
· [Rational routing proportions](three_cell_radial_phase_flow.json)
