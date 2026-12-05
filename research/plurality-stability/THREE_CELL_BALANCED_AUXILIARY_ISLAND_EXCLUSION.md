# Balanced auxiliary exchanges exclude isolated label islands

Let \(A\) be an actual balanced planar three-cell maximizing
partition for \(r\in[22/25,39/40]\), and set \(s=\sqrt{1-r^2}\).
Take a measurable subset \(S\subset A_i\cap B_1\) whose Gaussian
mass satisfies \(0<m\le1/50\). The proof first treats \(m\ge1/10000\)
and then removes this lower cutoff below. Write \(B=A_i\setminus S\).
Then \(S\) cannot be separated from \(B\) by the condition
\[
 |y-rx|\ge3s
 \qquad\text{for almost every }(x,y)\in S\times(B\setminus E),
 \quad \gamma_2(E)\le m/400 .
                                                               \tag{NG1}
\]
Here \(E\subset B\) is arbitrary. In particular a radial annulus
\([R_1,R_2]\) of width at least \(3s\), with \(R_1\le1\), cannot
have an enclosed mass \(m=\gamma_2(A_i\cap B_{R_1})\) in the stated
interval and contain at most \(m/400\) mass of label \(i\).
The rival labels may be arbitrarily mixed throughout the annulus.
This comparison uses neither an adjusted score price nor coarse
proximity to a simplex.

## An exactly balanced two-state competitor

Use \(C(U,V)=\langle1_U,T_r1_V\rangle_{\gamma_2}\),
\(L(U)=C(U,U^c)\), \(L=L(S)\), and \(C=C(S,B)\).
For a label \(j\ne i\), set \(C_j=C(S,A_j)\),
\(D_i=L(A_i)\) and \(D_{jk}=C(A_j,A_k)\), where \(k\) is
the remaining label. Ordinary balance gives
\[
 C_j+C_k=L-C,\qquad
 C(A_i,A_j)+C(A_i,A_k)=D_i.
\]

Attach an independent Gaussian coordinate with correlated pair
\((Z,Z')\) at rate \(r\). Set
\[
 \lambda=\frac{3m}{1+3m},\quad \alpha=1-\lambda,\quad
 H=\{z>a\}\ {\rm with}\ \overline\Phi(a)=\lambda,\quad
 G=H^c,\qquad K=\mathbb P_r(Z\in G,Z'\in H).
\]
The three-dimensional starting cylinder has the same maximum
value as the planar partition, by the existence of maximizers
and the dimension reduction in
[Heilman–Tarter, Theorem 1.9](https://doi.org/10.1017/fms.2021.56).
In the gate \(G\), recolor all of \(S\) from \(i\) to \(j\).
In the gate \(H\), recolor all of \(A_j\) from \(j\) to \(i\).
Other assignments stay fixed. The resulting partition is exactly
balanced because both transferred masses equal \(\alpha m=\lambda/3\).
Neither recoloring is infinitesimal.

Write \(\Delta_j\) for the gain. The exact ordered-pair expansion is
\[
 \frac{\Delta_j}{2}
    =\alpha(C_j-C)+\lambda C(A_i,A_j)
             -K[C(S,S)+C(A_j,A_j)+2C_j].                    \tag{NG2}
\]
For example, the exchange reduces agreement for the pair
types \(S,S\) and \(A_j,A_j\) by \(2K\), and for \(S,B\)
by \(\alpha\), when each type is read in either endpoint order.
It increases agreement for \(S,A_j\) by
\(\alpha+\lambda-2K\) and for \(B,A_j\) by \(\lambda\).
The other type contributions are zero. The checker independently
enumerates the sixteen ordered physical type pairs and the four
ordered gate pairs, retaining the exact coefficients of
\(\alpha,\lambda,K\).

Since each gain is nonpositive, sum (NG2) over the two
rivals and divide by \(\alpha\). If \(h=K/\lambda\),
the resulting necessary condition is
\[
 L-3C\ \le\
  3m\left[h\left(2m-2C+\frac23-D_i-2D_{jk}\right)-D_i\right].
                                                               \tag{NG3}
\]
Indeed \(C(S,S)=m-L\), and the sum of the two rival
self-agreement contributions is \(2/3-D_i-2D_{jk}\).
This exact inequality retains only physical agreement and a
scalar halfspace gate interaction. It does not depend on the
particular moat geometry in (NG1).

## Directed evaluation throughout the band

By the Mehler density completed square, for \(x\in B_1\) and
any \(y\),
\[
 M_r(x,y)=\frac{e^{|x|^2/2}}{s^2}
             e^{-|ry-x|^2/(2s^2)}\le \frac{e^{1/2}}{s^2}.
\]
Thus \(L/m\ge1-m e^{1/2}/s^2\). Condition (NG1) gives
\[
 C/m\ \le\ e^{-9/2}+\gamma_2(E)/m,
\]
by the two-dimensional Gaussian radial tail and the second marginal
for the exceptional part. [Borell’s inequality](https://ems.press/content/serial-article-files/32017#page=3) gives
\(D_i\ge L(H_{1/3})\), where \(H_{1/3}\) is a Gaussian halfspace
of mass \(1/3\). All discarded terms \(-2C\) and \(-2D_{jk}\)
in the right side of (NG3) have the favorable sign.

For a Gaussian halfspace of mass \(p=\overline\Phi(a)\), the
binary cut is
\[
 L_r(H_p)=\frac1{2\pi}\int_0^{\arccos r}
                  \exp\left[-\frac{a^2}{1+\cos\theta}\right]d\theta.
                                                               \tag{NG4}
\]
To verify it, the bivariate Gaussian density \(\phi_r\) satisfies
\(\partial_r\phi_r=\partial_x\partial_y\phi_r\), by direct
differentiation. Integrating over the equal upper tails yields
\(\partial_r C_r(H_p,H_p)=\phi_r(a,a)\).
As \(r\) increases to one the self-agreement tends to \(p\),
so integrate the derivative and use \(u=\cos\theta\).

In the certificate, an upper bound for \(h=L_r(H_\lambda)/\lambda\)
on each slab is its value at the smallest rate and smallest
gate mass. Monotonicity in \(r\) follows from (NG4). For the mass
monotonicity, let \(X\) be standard normal conditioned on \(X>a\).
The residual \(X-a\) decreases stochastically when \(a\) increases:
its upper tail at \(v\ge0\) is
\(\overline\Phi(a+v)/\overline\Phi(a)\), which decreases by the
increasing Gaussian hazard. To see the hazard increase here,
differentiate \(\phi(a)/\overline\Phi(a)\); the sign is positive
because Mills' upper bound gives \(\phi(a)/\overline\Phi(a)>a\)
for \(a>0\). The conditional score event in the gate cut is
\(r(X-a)+sZ<(1-r)a\), so its probability \(h\) increases
with \(a\). All gate thresholds in this calculation are positive.

For the upper gate value, use the lower threshold enclosure
from bisection and a left Riemann sum over 24 equal angle intervals.
The integrand in (NG4) is decreasing. For \(D_i\), use the largest
correlation in the slab, the upper threshold \(431/1000\) for the
mass \(1/3\) normal quantile, and the smallest value of the
angular integrand on the integration interval. The upper threshold
is checked directly with the error function. Together these
quantities bound, in the indicated directions,
\[
 1-\frac{m e^{1/2}}{1-r^2}
 -3\left[h\left(2m+\frac23-L_r(H_{1/3})\right)
                        -L_r(H_{1/3})\right]
 -3e^{-9/2}.
                                                               \tag{NG5}
\]
The directed margin is strictly greater than \(1/100\) on
the full rate and mass rectangle. The exceptional part in (NG1)
costs at most \(3/400\) in (NG5), leaving a strict contradiction
to (NG3).

## Replay

Run the accompanying checker with the repository's Arb-enabled
Python environment. It checks all 16 ordered physical type pairs
symbolically and 18,905 slabs with 100-bit Arb ball arithmetic.
The exact slab widths are \(1/1000\) for \(r\) and \(1/10000\)
for \(m\), with shared endpoints included in both neighbors.
The checker asserts a gap greater than \(1/100\) on each slab.
The smallest observed lower-gap ball is approximately
\(0.01222160647\) before the \(3/400\) exceptional-mass charge.

    .venv/bin/python -B research/plurality-stability/check_three_cell_balanced_auxiliary_islands.py


## A noise-scale moat exclusion up to correlation one

Fix \(39/40\le r<1\). With the same mass range
\(1/10000\le m\le1/50\) and \(S\subset A_i\cap B_{1/2}\),
maximality forbids
\[
 |y-rx|\ge6s
 \quad\text{for a.e. }(x,y)\in S\times(B\setminus E),
                             \qquad \gamma_2(E)\le L/200.  \tag{NG6}
\]
The annular interpretation of (NG1) applies at \(R_1\le1/2\),
with this larger moat and the relative exceptional-mass tolerance.
No lower cutoff on \(1-r\) is imposed.

Use the same exact necessary condition (NG3). The
[widened-kernel estimate (FI3)](THREE_CELL_FINITE_LABEL_ISLAND.md#relative-interaction-across-a-gap)
now bounds the far interaction by \(8\exp(1/20-6)L<.021L\).
The second marginal handles the exceptional mass. Thus (NG6)
gives \(1-3C/L>.922\).

For a stronger own-cut floor when \(s\) is small relative to
the size of \(S\), write \(z=s/\sqrt m\).
Set \(s_0=s/\sqrt{1.05}\) and \(a_0=\sqrt{|S|/\pi}\).
By
\[
 |y-rx|^2\le 1.05|y-x|^2+21(1-r)^2|x|^2,
\]
the conditional density on \(S\) is at least
\((20/21)e^{-21/(8\cdot79)}\) times the centered Gaussian kernel
of deviation \(s_0\). Here \((1-r)/(1+r)\le1/79\) and
\(|x|\le1/2\). The marginal density on \(S\) is at least
\((2\pi)^{-1}e^{-1/8}\), and \(|S|\ge 2\pi m\).
As in (FI4), use rearrangement to the Euclidean disk of radius
\(a_0\). At depth \(a_0 u\) in that disk, a displacement in the
outward direction of at least \(a_0 u\) suffices to leave it.
The disk cut divided by its area is therefore at least
\[
 Q(a_0/s_0),\qquad Q(b)=2\int_0^1(1-u)\overline\Phi(bu)\,du.
\]
Also \(a_0\le\sqrt{2e^{1/8}m}\), by the same marginal bound.
Since \(Q\) decreases and
\(\sqrt{2e^{1/8}(21/20)}<1.543\), this proves
\[
                  L/m\ge .812\,Q(1.543/z).
\]
The one-dimensional formula
\[
 Q(b)=\overline\Phi(b)+\frac{2\phi(0)-\phi(b)}{b}
                           -\frac{\Phi(b)-1/2}{b^2}
\]
follows by integrating the two moments of \(\overline\Phi\)
by parts. The normalized quantity \(Q(1.543/z)/z\) decreases
in \(z\), since \(bQ(b)=2\int_0^b(1-t/b)\overline\Phi(t)\,dt\)
increases in \(b\). At \(z=63/50\) the checked value
\(.812 Q(1.543/z)/z\) exceeds \(.224\).

For \(63/50\le z\le4\), the completed-square Mehler bound on
\(B_{1/2}\) gives
\[
                  L/(m z)\ge (1-1.134/z^2)/z>.224 .
\]
The function on the right has only an interior maximum, so its
two endpoint checks suffice. If \(z>4\), the same Mehler
bound gives \(L/m>.929\). Consequently
\[
 L/(s\sqrt m)>.224\quad (z\le4),\qquad
 L/m>.929\quad (z>4).
\]

For the gate expense, (NG4) and \(\arccos r\le s/r\) give
\(h/s\le \phi(a)/(r\lambda\sqrt{2\pi})\). The factor
\[
 \sqrt m\,\phi(a)/\lambda=\phi(a)/\sqrt{3\lambda(1-\lambda)}
\]
increases with \(m\) throughout our mass range. In fact its
logarithmic derivative in \(a\) is
\[
 -a+\tfrac12\phi(a)\big(\lambda^{-1}-(1-\lambda)^{-1}\big)<0,
\]
by Mills' lower bound
\(\phi(a)/\lambda\le a+1/a\) and \(a>1\).
The checked endpoint bounds for \(\sqrt m h/s\) are \(.094\)
at \(m=1/100\) and \(.117\) at \(m=1/50\).
Also \(D_i/s>.144\) by Borell and (NG4), since
\(\arccos r\ge s\) and the mass \(1/3\) threshold is below
\(431/1000\). Discard the favorable terms \(-2C,-2D_{jk}\)
in the right side of (NG3). After dividing by \(s\sqrt m\)
that right side is less than
\[
   3(1/50+2/3)\cdot .094\quad(m\le1/100),\qquad
   3(1/25+2/3)\cdot .117-3(.144)/10\quad(m\ge1/100).
\]
Both are below \(.205\), while \(L-3C\) divided by the same
scale exceeds \(.922\cdot .224>.205\) when \(z\le4\).

When \(z>4\), the gate threshold is below \(3.44\) since
\(m\ge1/10000\). Mills and \(s\le\sqrt{1-(39/40)^2}\) give
\(h<.342\) directly. Thus the right side of (NG3) divided
by \(m\) is below \(3(1/25+2/3)\cdot .342<.726\), while the
left side on that scale exceeds \(.922\cdot .929>.726\).
This contradiction proves (NG6). The checker verifies the
finitely many scalar bounds in this extension. No correlation
subdivision is used for \(39/40\le r<1\).


## Ruling out very small enclosed masses

The conclusions (NG1) and (NG6) hold for the entire range
\(0<m\le1/50\). To remove the lower mass cutoff, use an
independent bound on the actual maximizing prices.

Let \(D_T=1-S_r(T)\) for the regular simplex and
\(D_{\rm bin}=\arccos(r)/\pi\) for the balanced binary
halfspace. Conditional on the shorter angular separation
\(a\in[0,\pi]\) of the Gaussian pair, the starting angle
is uniform by common rotational invariance. A binary
disagreement crosses exactly one of its two boundary rays,
so its conditional probability is \(a/\pi\). For the simplex
its three ray-crossing events cover all disagreements and
each has conditional probability \(a/(2\pi)\).
Consequently \(D_T\le3D_{\rm bin}/2\).

Apply the volume-price support inequality
[(VV8)](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#strong-convexity-across-positive-masses)
at the actual balanced maximizer and move to masses
\((0,1/2,1/2)\), with zero mass in label \(i\).
The inequality extends to these boundary quotas by taking
interior quotas \((t,(1-t)/2,(1-t)/2)\) with \(t\downarrow0\).
Recoloring the label of mass \(t\) in two equal pieces gives
an admissible binary partition and changes stability by at
most \(2t\). This supplies the upper limit on the values
needed in (VV8). The two-label optimal value at the boundary
is \(1-D_{\rm bin}\), by Borell. The mass displacement has
coordinates \((-1/3,1/6,1/6)\), squared norm \(1/6\),
and price term \(-\beta_i\), since the prices sum to zero.
Thus
\[
 1-D_{\rm bin}\ \ge\ S_r(A)-\beta_i+(1-r)/6,\qquad
 \beta_i\ \ge\ -D_{\rm bin}/2+(1-r)/6>-1/12
\]
on \(r\ge22/25\). The same estimate gives \(\beta_i>-s\), since
\(\arccos(r)\le s/r\) and \(2\pi r>1\). The last displayed inequality uses
\(22/25>\cos(\pi/6)\). The pointwise winner equations give,
on \(A_i\),
\[
 U_i-\beta_i\ \ge\ \tfrac12\sum_{j\ne i}(U_j-\beta_j)
          =\tfrac12(1-U_i+\beta_i),
 \qquad U_i\ge1/3+\beta_i>1/4 .
\]

In the rate band of (NG1) and for \(m<1/10000\), the
Mehler bound on \(B_1\) and the tail across the gap give,
at almost every \(x\in S\),
\[
 U_i(x)\le \frac{(1+1/400)e^{1/2}m}{1-r^2}+e^{-9/2}
           <.015 ,
\]
using \(r\le39/40\). This contradicts the preceding winner
lower bound. In the high-rate band, the \(z\le4\) part of
(NG6) remains valid all the way to \(m>0\), since the two
upper bounds for \(\sqrt m h/s\) used only \(a>1\) and
monotonicity toward the larger mass endpoints.
If \(z>4\), use \(m/s^2<1/16\) and
\(\gamma_2(E)\le L/200\le m/200\). The corresponding bound is
\[
 U_i(x)\le \frac{(1+1/200)e^{1/8}}{16}+e^{-18}<.072 .
\]
This handles every positive mass below the original cutoff.

## Propagation from a full score tie

Assume \(0<s\le1/100\) and let \(p\in B_{1/4}\) be any point
where all three adjusted scores tie. Put \(c=rp\) and
\(m_i(R)=\gamma_2(A_i\cap B_R(c))\). For all three labels and
\(2s\le R\le1/5\),
\[
 \sqrt{m_i(R)}\ge\frac{R}{14000},\qquad
 \frac{\gamma_2(A_i\cap[B_{R+7s}(c)\setminus B_R(c)])}
      {\gamma_2(B_{R+7s}(c)\setminus B_R(c))}
       >4\cdot 10^{-9}.                                       \tag{NG7}
\]
This gives label presence on every such annulus about the
tie's conditional source center. It does not require the tie
to be the apex of an existing interface chart.

At the tie, \(U_i(p)=1/3+\beta_i\) since the adjusted scores sum
to one. The price bound above gives \(U_i(p)>1/3-s\).
Using the planar Gaussian tail beyond two standard deviations,
\[
 \int_{A_i\cap B_{2s}(c)}
       \frac1{2\pi s^2}e^{-|y-c|^2/(2s^2)}\,dy
              >1/3-s-e^{-2}.
\]
The conditional density is at most \((2\pi s^2)^{-1}\), and
the standard planar Gaussian density in the ball is at least
\((2\pi)^{-1}e^{-1/8}\), as \(B_{2s}(c)\subset B_{1/2}\).
It follows that \(m_i(2s)>s^2/8\).

For \(2s\le R\le1/5\), the choice \(S=A_i\cap B_R(c)\)
satisfies \(S\subset B_{1/2}\) and \(0<m_i(R)\le R^2/2\le1/50\).
For \(x\in S\) and \(y\notin B_{R+7s}(c)\),
\[
      |y-rx|\ge R+7s-rR-(1-r)|c|\ge 6s .
\]
Thus (NG6) forces more than \(L/200\) of label \(i\) in the
annulus. Here \(s/\sqrt{m_i(R)}\le\sqrt8<4\), so the proof
of (NG6) gives \(L>.224s\sqrt{m_i(R)}\). In particular
\[
     m_i(R+7s)> m_i(R)+.00112s\sqrt{m_i(R)}.
\]
Taking square roots and using \(\sqrt{m_i(R)}\ge s/\sqrt8\)
shows that each step of \(7s\) increases \(\sqrt{m_i(R)}\) by
more than \(s/2000\). Iterate from \(2s\) up to the last
complete step below a given \(R\) and use monotonicity in
\(R\). The initial value \(s/\sqrt8\) absorbs the first
\(2s\) and the unused step of length less than \(7s\), yielding
\(\sqrt{m_i(R)}\ge R/14000\). Therefore the annular label
mass exceeds \(8\cdot10^{-8}sR\), while the annular Gaussian
mass is at most \(7sR+(49/2)s^2\le(77/4)sR\).
This proves (NG7).
