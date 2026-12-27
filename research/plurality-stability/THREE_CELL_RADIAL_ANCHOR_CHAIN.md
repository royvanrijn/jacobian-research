# Radial paths through arbitrary three-cell width violations

Let \(A\) be an ordinary measurable balanced Gaussian partition into
three cells in the plane, \(P\) the regular tripod, and put
\[
  .93\le r<1,\quad d=1-r^2,\quad h=\sqrt d,\quad
  x=|X_{\rm plane}|/\sqrt2,\quad X=x/h,\quad d\nu=2xe^{-x^2}dx.
\]
Write \(z(x)\) for the vector of circular fractions minus
\(\mathbf1/3\), with Euclidean norm. Call a radius good if
\(|z(x)|\le .007h\). Put
\[
 B=\{x\le5:x\text{ is not good}\},\qquad
 L=\max(8,\sqrt{\log(10^6/d)/.26}).
\]
Assume all radii below \(Lh\) in the disk \(x\le5\) are good.
All conditions on sets of radii are up to null sets. Either
of the following suffices for \(S_r(A)<S_r(P)\) unless \(A\)
is a regular tripod up to symmetries and null sets.

1. In every interval of length \(h\), the length of \(B\) is at
   most \(.05h\).
2. Suppose \(h\le.2\). Cover \(B\) by disjoint intervals
   \([b,b+w]\subset[0,5]\) with
   \[
        b\ge30h,\qquad w\le .012b,\qquad
        [b-1.5h,b]\text{ good}.                              \tag{1}
   \]
   No conditions inside the covering intervals are needed.

Both tests allow arbitrary widths beyond 5 and arbitrary angular
fragmentation everywhere. At \(r=.98\) the first permits .00994
exceptional length per noise length beyond \(Lh<1.62\), with a
tighter width tolerance than [CWF](THREE_CELL_CLIPPED_WIDTH_FLOW.md).
The second matters closer to one. In particular only a vanishing
fraction of the radii needs testing there. Start with a good disk
of radius \(\max(30,L)h\), take intervals of full allowed length
separated by good strips of length \(1.5h\), and truncate at 5.
The starting radii increase at least geometrically. The total
length where width control is requested is \(O(h\log(1/h))\).
Even a single-label circle is allowed everywhere else.

The argument gives the more general integral test (8). It measures
how far a width violation can propagate along a progression before
meeting a good radius. No stationarity is needed. It remains open
whether maximizers must satisfy the central condition and enough
of this radial comparison.

## HAP1. Keep the angular cost of the projection error

Use the notation of [CWF1–CWF3](THREE_CELL_CLIPPED_WIDTH_FLOW.md)
for the radial law \(K_x\), reversible pair measure \(\omega\),
actual normalized conditional gain \(G\), and surrogate \(G_0\).
Here
\[
 a=2rxy/d,\quad \rho_a=e^{-a}I_0(a),\quad
 K_x(dy)=2(y/h)e^{-(y/h-rX)^2}\rho_a\,dy/h,\quad
 d\omega=d\nu(x)K_x(dy).
\]
Use **one projection everywhere** with
\[
 \delta=.014h,\qquad Z=\Pi_{\delta/2}z,\qquad p=z-Z .
\]
Keep the larger parameter \(\delta\) in [RWF3 (6)](THREE_CELL_RELATIVE_WIDTH_FLOW.md#rwf3-change-the-gaussian-scale-before-estimating-the-loss)
defining \(G_0\) at \(Z\), including division by \(I_0(a)\).
Write \(D_v=|v(x)-v(y)|\). On comparable pairs
\(\min(x,y)\ge.4\max(x,y)\) put
\[
 C=\begin{cases}
 .10\sqrt a\,D_p^2&\sqrt a D_z\le1,\\
 .33D_p&\sqrt a D_z>1.
 \end{cases}                                                \tag{2}
\]
Set \(C=0\) otherwise. Write \(E_i,E_o\) for the integrals of
\(X^{-1}|p|^2d\nu\) on \([0,5]\) and its complement, respectively.
With \(N,c_h\) as in CWF2,
\[
 \int(G-G_0+C)d\omega
      \le 1.561(E_i+E_o)+.0002dN/c_h.                       \tag{3}
\]

Here are the changes needed in the angular and tail estimates.
Pairs with both \(p=0\) already satisfy the comparison. Otherwise
a largest deviation \(H=\max(|z(x)|,|z(y)|)\) is at \(X\ge L\)
after exchanging endpoints if necessary. Indeed \(5/h\ge L\)
by \(h\le.368\) and monotonicity of \(h^2\log(10^6/h^2)\).
On comparable pairs \(a\ge47,\ \sqrt a\ge.86\max(x,y)/h\).
The CWF1 bounds \(.39\le\sqrt a\,\rho_a\le.41\) and
\(\int_0^{2/3}v e^{-a(1-\cos\pi v)}dv\le.105/a\) hold here.
For the upper bounds split the angle at \(1/2,1\), using the
lower bounds \(.489t^2,.458t^2,.45\) on \(1-\cos t\).
On the middle interval bound the zeroth moment by twice the
first, extending the Gaussian tail. The lower bound is unchanged.

If \(H\le\delta\) and \(a\delta^2\le.01\), apply RWF3 (6)
to the actual slices too. The projection inequality
\(D_z^2-D_Z^2\ge D_p^2\) and \(J/e^a\ge e^{-.79}\)
pay (2), since \(\sqrt a D_z\le.2\). Otherwise use the
centered-arc bound of CWF1. In its units before division by
\(4\rho_a\), reserve at most
\((4/3)e^{-79a\delta^2}D_Z^2\) from \(D_z^2m(\sqrt aD_z)\),
where \(m\) is the triangular Gaussian average there.
If \(a\delta^2\ge.01\), the fraction consumed is at most
\((4/3)e^{-(79-\pi^2/3)a\delta^2}<.70\), as in CWF1.
For \(H>\delta\) there is a separate estimate
\[
       D_Z\le\min(2D_z/3,\delta).
\]
Indeed for fixed norms the squared ratio of distances is
fractional linear in the cosine of the angle. At opposite
directions the ratio of distances is at most
\(\delta/(\delta+\delta/2)\), and on the same ray at most
\(1/2\), with zero differences immediate. Thus by Jensen up
to \(D_z=1.5\delta\) and monotonicity of \(t^2m(t)\) thereafter
the fraction is at most \(16/27\). As in CWF1, use \(m(1)>.58\)
for small jumps. For large jumps use \(tm(t)\ge m(1)\) and
the absolute reserve \(16/(3\cdot79\exp(1)a)\). This proves
the charge (2) in both cases.

For \(H>.25\) the positive part on comparable pairs costs
\(.67(|p(x)|^2+|p(y)|^2)/\sqrt a\) by CWF1, hence at most
\(1.56(E_i+E_o)\) in total. For \(H\le.25\) it costs at most
\(H^2e^{-.3a}/\rho_a\), including in the RWF3 case since its
reflected coefficient \(B(t)\le1\). On noncomparable pairs
use \(2.34H^2/\rho_a\) as in CWF2. With \(b_0=.93-.4\),
the integral of \(1/\rho_a\) there in \(K_x\) is at most
\(4e^{-b_0^2X^2}\) by the same two Gaussian tails. On the
whole row the integral of \(e^{-.3a}/\rho_a\) is at most
\[
 (1+2\sqrt\pi X)e^{-.51r^2X^2}\le e^{-b_0^2X^2}
\]
by completing the square. Charging a largest endpoint in both
orders gives at most \(42\int_{X\ge L}e^{-b_0^2X^2}
(|p|^2+|Z|^2)d\nu\). For \(p\) use
\(42Xe^{-b_0^2X^2}<.001\). For \(Z\) use
\(s-1\le158(.014)^2<.032\) and
\(e^{-(b_0^2-.032d)X^2}\le10^{-6}d\) in the density ratio
to \(dN/c_h\). This proves (3).

## HAP2. Separate radial drift and the cost still available

Take \(\lambda=.16\) if \(h\le.2\), and \(.32\) otherwise.
On comparable pairs set
\[
 W=C-\frac\lambda2\operatorname{sgn}(x-y)(|p(x)|^2-|p(y)|^2)
      +\frac{\lambda^2}{.8\sqrt a}(|p(x)|^2+|p(y)|^2),       \tag{4}
\]
and zero elsewhere. Then \(W\ge0\). For large jumps use
\(|p|\le\sqrt{2/3}<.817\). For small jumps complete the
square as in CWF2. The last term integrates to at most
\((\lambda^2/.344)(E_i+E_o)\). For \(p(x)\ne0\) the mean
of the signed test on comparable pairs satisfies
\[
 \int_{\rm comparable}\operatorname{sgn}(x-y)K_x(dy)
 \ge .52\min(hx,1)-.57/X .
\]
Indeed the error in CWF2 with cutoff .4 is at most
\(1/(\sqrt\pi X)+4e^{-(.93X)^2}+2e^{-b_0^2X^2}\).
No radii are deleted. For \(x>5\) the drift is at least
\(.46\min(hx,1)\).

Put \(n=\sqrt\pi/2\), \(M=\int_B x\,d\nu/n\le1\) and
\[
 T(x)=1.561+\lambda^2/.344+.57\lambda+3.05M
               -.52\lambda\min(x^2,X).
\]
With \(Q\) from CWF3 the actual gain satisfies
\[
 S_r(A)-S_r(P)\le
 -.019Q/c_h-.10 E_o+
 \int_B T(x)|p|^2\,d\nu/X-\int W\,d\omega .                 \tag{5}
\]
To see this use CWF3 (8)–(9) for \(Z\), with
\(\xi=.65,\ \Lambda=.593\) by the RWF4 trace check for .014.
Those bounds on the surrogate only use the norm bound and its
mean. Here the entire balance error comes from \(p\), so
\[
 N_e=\frac{|\int p\,d\nu|^2}{4n\sqrt s}
 \le\frac{1.01nM E_i+101(8\cdot10^{-11})E_o}{4nh}
\]
by weighted Cauchy–Schwarz. The error in (3) uses
\(N\le2Q/(.23d)+2N_e\). This leaves more than .019 of \(Q\)
and costs at most \(3.05M E_i+10^{-6}E_o\) after division
by \(c_h\). Integrate (4) by reversibility. Outside the disk
\(\min(x^2,X)\ge25\) for the smaller multiplier and at least
\(5/.368\) otherwise. This gives (5). In particular
\(T<4.79\) for \(h\le.2\).

## HAP3. Local returns

If \(x\in B\) and \(p(y)=0\) on a comparable pair, then
\(W\ge.243|p(x)|^2\) by either line of (2) and \(X\ge8\).
Both orders contribute. Under the first test \(M<.112\).
Indeed the density \(2x^2e^{-x^2}/n\) is unimodal, and its
upper sum on bins of length \(h\) exceeds its integral by at
most twice \(h\) times its maximum. Each interval level set
meets bins of total length at most its length plus \(2h\).
Thus \(M\le.05(1+4h/(en))\).

The window \(|y-rx|\le2h\) is comparable and misses at most
\(e^{-4}\) of the row by the planar Gaussian tail. Inside,
the density is at most \(.70/h\) by HAP1. Thus the loss from
the tail and \(B\) is below .16. For \(x\le5-2h\) this gives
at least .84 probability of a good comparable radius.
For \(x>5-2h\), \(x>4,\ X>11\), so the lower-radius probability
is at least half by the full drift estimate before deleting
noncomparable radii. Thus the corresponding probability is
at least .34. Since \(T(x)<2.40-.52\lambda\min(x^2,X)\),
in both cases twice .243 times this probability times \(X\)
strictly exceeds \(T(x)\) by a uniform margin. Equation (5)
forces \(E_i=E_o=Q=0\) for any competitive partition.
Then \(p=0,\ N_e=0,\ N=0\), giving equal widths and
[tripod rigidity](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions).

## HAP4. Average over paths of different step lengths

Let \(h\le.2\), and assume \(B\subset[30h,5]\).
For each \(0<l\le1.5\), group the points of \(B\) on every
arithmetic progression of step \(lh\) into maximal consecutive
runs. For \(x\in B\) let \(m_l(x)\) be the number of points of
its run and \(Y_l(x)\) its first radius divided by \(h\).
These are measurable by finite tests for fixed \(l\), or countable
tests jointly, using Borel representatives. Null changes do not
affect the integrals by translation and Fubini. Put
\[
 P_B(x)=1.06\int_0^{1.5} e^{-\max(l,.52)^2}
       \left[.323\frac{Y_l(x)}{m_l(x)}-.49\right]_+dl .
\]
Then
\[
                \int W\,d\omega\ge
             \int_B P_B(x)|p(x)|^2\,d\nu/X .                  \tag{6}
\]

Fix one run of length \(m\), starting at \(hY\). Attach the
immediately preceding point, where \(p=0\). For any prefix of
\(j\) steps write \(v\) for the final norm of \(p\). The sum of
the \(D_p\) along the prefix is at least \(v\). Put
\(\alpha=.33/.817\). On each large jump \(C\ge\alpha vD_p\).
On each small jump
\[
 C\ge.086Y D_p^2\ge\alpha vD_p-\alpha^2v^2/(4\cdot.086Y).
\]
Since the drift in (4) telescopes exactly on this increasing
path, the sum of \(W\) over the **entire** run, counting an edge
at its larger endpoint, satisfies
\[
       \sum W\ \ge\ [ .323-.49m/Y]_+ v^2 .                   \tag{7}
\]
Indeed \(\alpha-.08>.323,\ \alpha^2/.344<.49\), and every
unused edge has nonnegative cost. Average (7) over the \(m\)
choices of terminal point. Weighting each edge by the Gaussian
factor of its larger endpoint still works with the terminal
Gaussian on each right side, since each prefix precedes its
terminal point. More explicitly, on the left use
\(x e^{-x^2}\ge hY e^{-x_j^2}\) on every edge up to \(x_j\).
This gives
\[
 \sum_{x\ {\rm in\ run}}x e^{-x^2} W(x,x-lh)
 \ge h\sum_{x\ {\rm in\ run}} e^{-x^2}
                   [.323Y/m-.49]_+ |p(x)|^2 .
\]
Sum disjoint runs and integrate the starting phase in
\([0,lh)\) to obtain the corresponding Lebesgue integrals
over \(B\). For \(y=x-lh\), \(x\in B\), the radial density
times \(h\) is at least
\[
 .39\sqrt{2y/(rx)}e^{-(l-hx/(1+r))^2}
       \ge .53e^{-\max(l,.52)^2}
\]
because \(y/x\ge.95,\ hx/(1+r)\le.52\).
Integrating in \(l\) with both orders of the pair proves (6).
This counts each edge at most once per order, even when it
helps many terminal points.

Consequently any competitive partition with \(E_i>0\) must have
\[
        \int_B (P_B-T)|p|^2\,d\nu/X\le0.                     \tag{8}
\]
In (1), a run cannot cross the good strip. With \(\epsilon=.012\)
this gives \(m\le1+\lfloor\epsilon Y/l\rfloor\) and \(Y\ge30\).
For \(n_l=1+\lfloor30\epsilon/l\rfloor\),
\[
 \frac Ym\ge
  \min\left(\frac{30}{n_l},\frac{n_l l}{(n_l+1)\epsilon}\right).
\]
The two candidates are the starting value and the first downward
jump of \(Y/(1+\lfloor\epsilon Y/l\rfloor)\). Later jump values
increase. The infimum is nondecreasing in \(l\). On intervals
of length .001 use its left endpoint and the Gaussian's right
endpoint, omitting the first interval. This gives
\(P_B>4.97>4.79>T\). Equation (5) now finishes as in HAP3.

## Replay and scope

Run [the directed checker](check_three_cell_radial_anchor_chain.py)
with python-flint and assertions enabled. It imports the
[RWF trace check](check_three_cell_relative_width_flow.py).
The checks concern scalar bounds, including the integral lower
sum. In (8) the excess is weighted by its actual squared size.
A large value of \(P_B\) on most radii alone need not suffice
if the excess is concentrated in long runs. In particular a
single broad annulus can evade the path test. The central
hypothesis and this possibility still prevent an unrestricted
interval conclusion.
