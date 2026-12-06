# Radial switching bounds for arbitrary fixed palettes

Let \(A\) be an ordinary balanced planar three-cell Gaussian partition,
and suppose its circular width vector is a permutation of the same
triple \((a,b,c)\), with \(a\ge b\ge c\ge0\), at almost every radius.
The assignment of widths to labels may vary measurably with radius.
There is no restriction on the angular assignment on each circle.
Write
\[
 V=(a-1/3)^2+(b-1/3)^2+(c-1/3)^2,\qquad \theta=\arccos r.
\]

For each row of the table, every such partition with \(V>0\) has
\(S_r(T)-S_r(A)>\theta V/800\). The bound also holds for the sum of
the independently aligned arc stabilities.

| Correlations \(r\) | Smallest width \(c\) |
| --- | ---: |
| \([.892,1)\) | \(1/8\) or larger |
| \([.92,1)\) | \(1/10\) or larger |
| \([.95,1)\) | \(3/40\) or larger |
| \([.99,1)\) | \(3/100\) or larger |
| \([.999,1)\) | \(1/100\) or larger |

On the entire interval \(0<\theta\le 1/(2\cdot 10^6)\), the comparison
is strict for every unequal fixed palette, including zero widths.
If \(V=0\), the equal-width comparison gives equality only for the
regular simplex up to rotation, relabelling and null sets.
[Equal-width angular comparison](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md).

## Polarization across radial switches

Let \(X,Y\) be an \(r\)-correlated Gaussian pair and write \(R=|X|\),
\(S=|Y|\). Condition on \(R,S\). The relative angle in turns has density
\(k_\kappa(z)=e^{\kappa\cos(2\pi z)}/I_0(\kappa)\), where
\(\kappa=rRS/(1-r^2)\). The common angle is uniform. Let \(I_p\) be the
indicator of the centered arc of width \(p\). Circular rearrangement
bounds the ordinary angular interaction by the sum of the three
centered-arc interactions. If \(S_r^{\rm arc}\) denotes the resulting
integral, polarization gives
\[
 S_r^{\rm arc}-S_r(T)
 =G_r(a,b,c)
  -\frac12\mathbb E_{R,S}\sum_i
      \|I_{p_i(R)}-I_{p_i(S)}\|_{k_\kappa}^{\,2},
 \qquad
 G_r(a,b,c)=\sum_{p\in\{a,b,c\}}\mathbb E_{R,S}
            \bigl(\|I_p\|_{k_\kappa}^2-\|I_{1/3}\|_{k_\kappa}^2\bigr).
 \tag{FP1}
\]
Indeed the two self sums both use the same widths \((a,b,c)\) at
each ordered pair of radii. The angular Fourier coefficients of
\(k_\kappa\) are nonnegative by the product exponential expansion.
The angular degree zero term alone bounds the squared norm in (FP1)
from below by \((p_i(R)-p_i(S))^2\).

Let \(d=a-b,\ e=b-c\). Mark the top and bottom label at each radius,
using any measurable consistent convention at repeated widths.
Let \(u_i,v_i\) be the Gaussian probabilities that \(i\) gets the
top and bottom marks. Both triples sum to one, and
\[
 du_i-ev_i=(d-e)/3,\qquad u_i+v_i\le1 .
\]
There is a top radial indicator and a disjoint bottom radial indicator
for each \(i\). For any pair of radii, the squared width difference
in label \(i\) is at least \(d^2\) times the top indicator disagreement
plus \(e^2\) times the bottom indicator disagreement. This includes
a top-to-bottom switch, whose squared cost is \((d+e)^2\).

For a radial binary marker of Gaussian mass \(m\), let \(N_m(s)\)
be its disagreement at correlation \(s\). Its nonconstant Hermite
degrees start at two, so \(N_m(s)\ge2(1-s^2)m(1-m)\) for \(0<s<1\).
Along a Gaussian path \(X_j=X_0\cos(j\theta)+Z\sin(j\theta)\) with
independent standard \(X_0,Z\), a final disagreement requires a
disagreement on at least one of the \(q\) steps. Thus
\[
 N_m(r)\ge\frac{2\sin^2(q\theta)}q\,m(1-m)
             > 2\gamma\theta\,m(1-m),
 \qquad\gamma=\frac{173}{250},
 \tag{FP2}
\]
for \(r\ge223/250\) and a nonconstant marker. Take \(q\) nearest to
\(1.17/\theta\), giving \(q\theta\in[.935,1.405]\). The function
\(\sin^2 y/y\) is increasing and then decreasing on \((0,\pi/2)\),
as follows by differentiating and using that \(\tan y-2y\) has
strictly increasing derivative. Its values at both endpoints
exceed \(\gamma\). The same monotonicity on the increasing part
bounds \((1-r^2)/\theta\) by its value at the lower rate in each
row of the table.

## The coupled top and bottom budget

Put \(A_{\max}=\max(d,e)>0\) and \(\tau=\min(d,e)/A_{\max}\).
By (FP2), the switch term in (FP1) is at least
\(\gamma\theta L_2\), where
\[
 L_2=d^2\sum_i u_i(1-u_i)+e^2\sum_i v_i(1-v_i).
\]
If \(d\ge e\), the balance equation gives
\(u_i=(1-\tau)/3+\tau v_i\), and hence
\(v_i\le C_\tau=(2+\tau)/(3(1+\tau))\). The analogous equations
swap \(u\) and \(v\) when the lower gap is larger. Since
\(C_\tau\ge1/2\), the sum of squares of the constrained triple
is at most \(C_\tau^2+(1-C_\tau)^2\), by convexity on the
capped simplex. This yields
\[
 L_2\ \ge\ A_{\max}^2\,\ell(\tau),\qquad
 \ell(\tau)=\frac23\left[1+\tau^2\left(
                    \frac13+\frac{2\tau}{3(1+\tau)^2}\right)\right].
 \tag{FP3}
\]
The right hand side is at least \(V/2\). Indeed
\(V=(2/3)A_{\max}^2(1+\tau+\tau^2)\), and subtracting half of it
leaves \(A_{\max}^2(1-\tau)
[1-\tau^2(1-\tau)/(3(1+\tau)^2)]/3\).

For the angle part, the unconditional relative-angle density against
Haar measure is \((1-r^2)F(r\cos(2\pi z))\), where
\[
 F(s)=\frac{1}{1-s^2}
       +\frac{s(\pi/2+\arcsin s)}{(1-s^2)^{3/2}}.
\]
To see this, rescale both radii by \(\sqrt{1-r^2}\) in the joint
Mehler density. The remaining integral is the derivative in \(s\)
of \(\int_{x,y>0} e^{-(x^2+y^2)/2+sxy}\,dx\,dy
=(\pi/2+\arcsin s)/\sqrt{1-s^2}\), obtained by polar integration
in the quadrant. This representation also proves \(F\) is
strictly increasing. With both widths equal to \(p\), the
angular overlap at distance \(z\in[0,1/2]\) is
\(p-\min(z,p,1-p)\). Its unconditional mean as a function
of \(p\) has second derivative \(2(1-r^2)F(r\cos(2\pi p))\).
The three linear Taylor terms at \(1/3\) sum to zero. For
all \(r\ge r_0\) this gives
\[
 \begin{split}
 G_r(a,b,c)&\le (1-r^2)\sum_{p\in\{a,b,c\}}(p-1/3)^2Q_{r_0}(p),\\
 Q_{r_0}(p)&=2\int_0^1(1-t)F\!\left(\max\{\cos(2\pi x),
                   r_0\cos(2\pi x)\}\right)dt,\quad
 x=1/3+t(p-1/3).
 \end{split}
 \tag{FP4}
\]
The directed checker verifies that the weighted sum in (FP4)
is below \(K A_{\max}^2\ell(\tau)\) with the following constants.

| Minimum rate \(r_0\) | Width floor | \(K\) | Upper bound on \((1-r_0^2)/\arccos r_0\) |
| --- | ---: | ---: | ---: |
| .892 | \(1/8\) | \(79/50\) | \(109/250\) |
| .92 | \(1/10\) | \(9/5\) | \(191/500\) |
| .95 | \(3/40\) | \(11/5\) | \(77/250\) |
| .99 | \(3/100\) | \(23/5\) | \(141/1000\) |
| .999 | \(1/100\) | \(13\) | \(9/200\) |

For a width floor \(c_0\), subdivide the exact width range
\([c_0,1-2c_0]\) into 2000 intervals. On each, enclose \(Q_{r_0}\)
on 512 intervals in \(t\), using the maximum cosine over the
rectangle and the exact integral of \(2(1-t)\) on that interval.
Parameterize each of the two gap orderings by \(\tau\in[0,1]\)
and \(\zeta\in[0,1]\), where \(\zeta\) is the fraction of the
largest admissible amplitude \(A_{\max}\) given the width floor.
The centered width slopes divided by \(A_{\max}\) are affine in
\(\tau\); relative to the smallest slope they are monotone quotients
of affine functions. Thus the endpoints of a parameter box
enclose the width ranges used for the \(Q_{r_0}\) lookups and
upper-bound the squared slopes. The increasing function \(\ell\)
uses its lower endpoint. This proves coverage on both closed
parameter squares, including the zero-amplitude point of the
normalized inequality. In every row \(\gamma-K(1-r_0^2)/\arccos r_0
>1/400\). Equations (FP1)–(FP4) give the asserted gap.

## Uniform comparison even with zero widths at high correlation

Write \(F_*(x)=F(\max\{\cos(2\pi x),(223/250)\cos(2\pi x)\})\).
For \(0<x\le1/2\),
\[
 F_*(x)\le \frac{1}{15x^3}.
 \tag{FP5}
\]
On \(x\le1/4\), use \(\sin(2\pi x)\ge4x\) to bound \(x^3F_*(x)\)
by \((1+\pi)/64\). On \([1/4,3/8]\) use \(F_*(x)\le1\).
On \([3/8,1/2]\) use \(F_*(x)\le F(-(223/250)/\sqrt2)<1/2\).
The directed constants include the last bound. The distance from
\(1/3+t(p-1/3)\) to the nearest integer is at least
\((1-t)/3+t\min(p,1-p)\), by concavity of that distance on \([0,1]\).
For a positive palette floor \(c\), (FP5) and
\[
 2\int_0^1 \frac{1-t}{((1-t)/3+tc)^3}\,dt=\frac9c
\]
give \(G_r\le(1-r^2)3V/(5c)\). Since \(L_2\ge V/2\),
this alone proves the comparison when \(\theta\le c/2\).
In particular it covers \(c\ge1/1000\) in the stated high-rate interval.

Consider now \(c\le1/1000\). If \(1-a^2-b^2-c^2\le17/200\),
the [radial agreement comparison](THREE_CELL_RADIAL_AGREEMENT_ROTATION.md)
already gives the result. Otherwise \(a<.96\), since
\(1-(.96)^2<17/200\), so \(b>.039\) and the shorter widths of the
top and middle arcs are both greater than .039. The mean angular
distance in turns is exactly \(\theta/(2\pi)\): the probability
that a line through the origin separates the pair is both
\(2\) times this mean and \(\theta/\pi\), by rotation invariance
and the Gaussian sign formula. The overlap identity then gives
\(G_r\le\theta/(2\pi)+\Pr(z>.039)\). Indeed the smallest arc costs
at most \(z\) in the comparison to three equal arcs, and the two
other terms can cost at most \(2z\) on the tail \(z>.039\).
By (FP5) the tail is at most \((1-r^2)/(15(.039)^3)\).
For \(\theta\le1/(2\cdot10^6)\), this proves \(G_r<.160\theta\).

To keep a larger switch cost at high correlation, define
\(L_1=d\sum_i u_i(1-u_i)+e\sum_i v_i(1-v_i)\). The same balance
calculation as in (FP3) yields the lower bound
\[
 \frac{L_1}{A_{\max}}\ge
 \frac23+\frac{\tau}{2}-\frac{\tau^2}{6}
      -\frac{\tau(1-\tau)^2}{18(1+\tau)}
 \ \ge\ \frac{2+\tau}{3}.
\]
The last difference is
\(\tau(1-\tau)/6-\tau(1-\tau)^2/(18(1+\tau))\ge0\).
In either gap ordering \(A_{\max}(2+\tau)/3\ge1/3-c\).
Discard whichever gap is below \(1/16\). At most one is discarded
because \(a-c\ge(1-3c)/2\). The resulting \(L_{1,\mathrm{ret}}\)
is at least \(1/3-c-2/(3\cdot 16)\).

If both physical radii are at least \(160\theta\), then the mean
distance in the conditional von Mises kernel is at most
\(\pi\exp(1/2)/(8\sqrt\kappa)<.7/160\). For the first bound,
integrate \(z e^{-8\kappa z^2}\) after using
\(1-\cos(2\pi z)\ge8z^2\), and lower-bound the normalizing
integral on \(|z|\le1/(2\pi\sqrt\kappa)\). For the second,
\(\sqrt\kappa\ge160\sqrt r\). The difference of two nested
centered arcs is, up to sign, an indicator of the two strips
between their endpoints. Its translation by distance \(z\)
causes at most \(4z\) symmetric difference. The squared kernel
norm is therefore at least \(|p-q|-2\mathbb E[z\mid R,S]\).
Whenever a retained threshold is crossed, \(|p-q|\ge1/16\).
On these pairs the squared norm is at least \(6/7\) of the
sum of the retained gaps crossed by this label.

The probability that either radius is below \(160\theta\) is
at most \((160\theta)^2\). Half the sum of the retained crossed
gaps at any pair of radii is at most one by the width triangle.
Thus the switch term in (FP1), using (FP2) on every retained
threshold, is at least
\[
 \frac67\Big(\gamma\theta L_{1,\mathrm{ret}}-(160\theta)^2\Big)
       > .161\theta .
 \tag{FP6}
\]
The strict gap follows also in this last case. The exact
formula (FP1) does not bound the same self term by a fixed
palette when the unordered widths themselves change with radius.

[Directed palette comparison and constants](check_three_cell_fixed_palette_high_rate.py)

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_fixed_palette_high_rate.py
~~~


## Continuously varying widths away from the origin

Let \(p(R)\) be any balanced width law with \(p_i(R)\ge1/12\) almost
everywhere. Set \(V_p=\int |p-p_*|^2\,d\nu\), where
\(d\nu(R)=R e^{-R^2/2}\,dR\) and \(p_*=(1,1,1)/3\). For
\(0<\theta\le1/100\), put \(L_\theta=1+\log(2/\theta)\). If
\[
  \int_{R<20\theta\sqrt{\log(1/\theta)}}
          |p(R)-p_*|^2\,d\nu(R)
     \le \frac{\theta}{50000 L_\theta}\,V_p ,
 \tag{FP7}
\]
then the aligned-arc gain relative to \(T\) is at most
\(-\theta V_p/(10000 L_\theta)\). Thus the comparison is strict
for every nonconstant profile satisfying (FP7). Widths can vary
continuously, jump, or fragment arbitrarily outside the small core.

For the proof use polarization (FP1) with a varying palette.
Its first term is now
\[
 \mathbb E_{R,S}\sum_i
    \bigl(\|I_{p_i(R)}\|_{k_\kappa}^2-\|I_{1/3}\|_{k_\kappa}^2\bigr).
 \tag{FP8}
\]
This follows from exchangeability of \(R,S\). The identity does
not replace \(p(R)\) by a different width law.

First bound the second term of (FP1) for arbitrary widths. Write
\(\eta=\min(1,\kappa^{-1/2})\). For any pair of widths \(p,q\),
let \(b=|p-q|\), so that the difference of the centered arc
indicators is, up to sign, an indicator of two strips of length
\(b/2\). On shifts of length at most \(b/4\) each strip overlaps
itself in length at least \(b/4\). On \(|z|\le\eta/(2\pi)\),
\[
 k_\kappa(z)\ge \frac{3}{5\eta}.
\]
For \(\kappa\le1\) use the normalizing upper bound \(I_0(\kappa)
\le e^\kappa\) and \(1-\cos(2\pi z)\le2\pi^2z^2\).
For \(\kappa\ge1\) use the same local cosine estimate and
\(I_0(\kappa)\le e^\kappa\sqrt{\pi/(8\kappa)}\), by the global
bound \(1-\cos(2\pi z)\ge8z^2\) on the centered period. Consequently
\[
 \|I_p-I_q\|_{k_\kappa}^2
  \ge \frac{3b}{5\eta}\min\bigl(b/4,\eta/(2\pi)\bigr)
  \ge \frac9{100}\frac{b^2}{b+\eta}.
 \tag{FP9}
\]

Use a Gaussian rotation chain with step \(\theta\) and
\(q=\lfloor\pi/(2\theta)\rfloor\) steps. Its endpoint correlation
\(s\) lies in \([0,\sin\theta]\). On paths having at least
one endpoint radius at least \(1/2\), choose a unit vector
in the direction of that endpoint. The projection of the path
on that vector is a sinusoid with amplitude at least \(1/2\).
Thus the path radii obey
\(R_j\ge \frac12|\sin(j\theta-\varphi)|\) for some \(\varphi\).
If \(\eta_j\) is the scale from (FP9) for step \(j\), then
\[
 \eta_j\le\min(1,\theta/R_{j-1})+\min(1,\theta/R_j).
\]
Use \(\sin\theta/\sqrt r\le2\theta\), the arithmetic-geometric
mean bound, and truncation at one. For
\(d_j=\operatorname{dist}(j\theta,\varphi+\pi\mathbb Z)\), the
terms in the resulting sum over \(j\) are at most
\(\min(1,\pi\theta/d_j)\). At most two zeros of the sinusoid
can be nearest to points in the interval of length \(q\theta\).
For each zero there are at most four grid points in each
distance band \([m\theta,(m+1)\theta)\). This yields
\[
 1+\sum_{j=1}^q \eta_j
 \le 1+16\bigl[1+\pi(1+\log(2/\theta))\bigr]\le100L_\theta .
\]
For each label let \(b_j=|p_i(R_j)-p_i(R_{j-1})|\) and
\(b_{\rm end}=|p_i(R_q)-p_i(R_0)|\). Cauchy–Schwarz and
\(\sum b_j\ge b_{\rm end}\) give
\[
 \sum_j\frac{b_j^2}{b_j+\eta_j}
 \ge \frac{b_{\rm end}^2}{b_{\rm end}+\sum_j \eta_j}
 \ge \frac{b_{\rm end}^2}{100L_\theta}
\]
on the same good paths. The expectation of the sum of endpoint
squared differences over all paths is at least \(2(1-s^2)V_p\),
since the nonconstant radial Hermite degrees start at two.
Conditional on one endpoint, the other has probability at most
\(1/(8(1-s^2))\) of lying in the disk of radius \(1/2\), by the
maximum Gaussian density. The endpoint energy on paths with
both endpoints there is at most \(V_p/[2(1-s^2)]\), using
\(|u-v|^2\le2(|u|^2+|v|^2)\) for the centered widths.
The good-path endpoint energy therefore exceeds \(7V_p/5\)
for \(V_p>0\). All step pairs have the original \(r\)-correlated
law, and \(q\le2/\theta\). Summing (FP9) and dividing by \(2q\)
shows that the switch term in (FP1) is at least
\[
                       \frac{\theta}{4000L_\theta}V_p.     \tag{FP10}
\]

It remains to bound (FP8). Conditional on \(X\) of radius \(R\),
the angle density of \(Y\) relative to Haar measure at relative
angle \(z\) equals
\[
 \int_0^\infty y\exp\!\left(
          -[y^2+\mu^2-2y\mu\cos(2\pi z)]/2\right)dy,
 \qquad \mu=\frac{rR}{\sqrt{1-r^2}} .
\]
This formula comes from the conditional Gaussian density in polar
coordinates. For \(z\in[1/12,11/12]\), completing the square when
the cosine is nonnegative gives an upper bound
\((1+3\mu)e^{-\mu^2/8}\), since \(|\sin(2\pi z)|\ge1/2\) on
the nonnegative-cosine part. When the cosine is negative the
integrand gives the stronger upper bound \(e^{-\mu^2/2}\).
The common bound is at most \(5\) for all \(\mu\), and at most
\(7e^{-\mu^2/16}\), by maximizing the linear part times the
remaining Gaussian. Outside the core in (FP7), it is at most
\(7\theta^{24}\) since \(r\ge.99\).

Use these density bounds in the angular self Taylor comparison
at \(1/3\), now conditional on the source radius. The allowed
intervals between \(1/3\) and the true widths stay between
\(1/12\) and \(11/12\), and the linear terms cancel at each radius.
Thus (FP8) is at most \(5\) times the core variance plus
\(7\theta^{24}V_p\). Under (FP7) the first charge is at most
\(\theta V_p/(10000L_\theta)\), and \(7\theta^{24}\le
\theta/(20000L_\theta)\) on \(0<\theta\le1/100\).
Together with (FP10) this proves the claimed relative deficit.
The remaining profiles may carry a larger fraction of their
width variance in the shrinking core.

## A radial switching bound without a logarithmic loss

Put \(h=\sqrt{1-r^2}\), and assume \(0<h\le1/100\).
For every measurable width law \(p(R)\in\Delta_3\) let
\(V_{\rm rad}=\sum_i\operatorname{Var}_{\nu}(p_i)\).
The switching term in (FP1), also defined for variable palettes
in (FP8), obeys
\[
 \frac12\mathbb E_{R,S}\sum_i
     \|I_{p_i(R)}-I_{p_i(S)}\|_{k_\kappa}^2
             \ \ge\ \frac{h}{16000000} V_{\rm rad}.             \tag{FP11}
\]
The bound applies to all radial width distributions, with no width
floor or regularity restriction. Its order \(h\) is sharp for fixed
nonconstant width profiles. The estimate (FP10) can give a larger
numerical coefficient at a given rate.

For a scalar function \(u:[0,\infty)\to[0,1]\), put
\[
 \begin{split}
 \eta(R,S)&=\min(1,h/\sqrt{rRS}),\\
 \mathcal E(u)&=\mathbb E
 \frac{|u(R)-u(S)|^2}{|u(R)-u(S)|+\eta(R,S)} .
 \end{split}
\]
We prove \(\operatorname{Var}_{\nu}(u)\le700000\mathcal E(u)/h\).
By (FP9) this implies (FP11), since
\((9/200)/700000>1/16000000\).

Set \(l=h/2\), \(m=\lfloor2/(hl)\rfloor\) and
\(I_j=[jl,(j+1)l)\) for \(0\le j<m\).
Let \(\mu_j=\nu(I_j)\), \(u_j=\mathbb E[u\mid I_j]\),
and let \(C=[0,ml)\). Conditional on \(R\in I_j\), the radial
law of \(S\) dominates \(1/500\) times \(\nu\) normalized on
\(I_j\), and also \(1/500\) times \(\nu\) normalized on \(I_{j+1}\)
when that interval is in \(C\).
To check this, the conditional radial density is
\[
 \frac{S}{h^2}e^{-(S^2+r^2R^2)/(2h^2)}I_0(rRS/h^2).
\]
For \(j\ge1\), use \(I_0(a)\ge e^{a-1/2}/(\pi\sqrt{1+a})\)
by retaining angular distances at most \(1/\sqrt{1+a}\).
Here \(RS\ge h^2/4\), \(S/R\ge1/2\), and
\(|S-rR|/h\le 1+2/(1+r)\le2.001\).
The density therefore exceeds \(e^{-2.51}/(\pi\sqrt{10}h)>1/(130h)\).
On either target interval the logarithmic derivative of the
Rayleigh density lies between \(-2/h\) and \(2/h\). Its conditional
supremum is thus at most \(1/[l(1-e^{-1})]<1.6/l\), by
integrating the exponential lower bound about its maximum.
This proves the claimed minorization. For \(j=0\) the displayed
density is at least \(S e^{-5/8}/h^2\) by \(I_0\ge1\).
Both target intervals have Gaussian mass at least \(h^2/9\),
which proves the same claim there.

The within-cell terms of \(\mathcal E(u)\) pay the conditional
variances, since the width difference and \(\eta\) are at most
one. On \(I_j\times I_{j+1}\), we have \(\eta\le3/(j+1)\).
For \(j\le2\) this follows from \(\eta\le1\); for \(j\ge3\)
use \(\eta\le2/(j\sqrt r)\).
For \(b_j=|u_{j+1}-u_j|\) write
\(\Psi_j(b)=b^2/(b+3/(j+1))\).
Its even extension is convex, so conditional Jensen gives
\[
 500\mathcal E(u)\ge
 \sum_{j=0}^{m-1}\mu_j\operatorname{Var}(u\mid I_j)
       +\sum_{j=0}^{m-2}\mu_j\Psi_j(b_j).                      \tag{FP12}
\]
For an increment \(b_j\le1/(j+1)\) the cost \(\Psi_j(b_j)\)
is at least \((j+1)b_j^2/4\). For larger increments it is
at least \(b_j/4\).

Anchor the chain at \(j_0=\lfloor1/l\rfloor\).
The difference \(|u_i-u_{j_0}|\) is at most the sum of the increments
on the path, and at most one. If \(S_i,B_i\) are the two path sums
over small and large increments, respectively, then
\(|u_i-u_{j_0}|^2\le2S_i^2+2B_i\).
The contribution \(\sum_i\mu_i B_i\) is at most
\((2/l)\sum_{\rm large}\mu_j b_j\).
Indeed the cumulative endpoint mass on the left of edge \(j<j_0\)
is at most \((j+1)^2l^2/2\), and
\(\mu_j\ge(j+1)l^2/4\).
On the right the tail mass after edge \(j\) is at most
\(e^{-((j+1)l)^2/2}\), whereas \(\mu_j\) is at least
\(j l^2\) times this tail bound. These give the asserted ratio
\(2/l\) on both sides.

For the contributions of small increments use the positive
conductances \(c_j=(j+1)\mu_j\). The squared sum of increments on
each path, averaged over endpoints, is at most \(4B\) times its
conductance-weighted square sum. Here \(B\) is the maximum over
edges of the cumulative endpoint mass beyond that edge times the
resistance from the anchor through it, where resistance of edge
\(j\) is \(c_j^{-1}\). For completeness, on a one-sided chain
enumerated outward from the anchor write
\(V_j=\sum_{i\le j}c_i^{-1}\). Cauchy--Schwarz bounds the squared
sum of increments through edge \(j\) by
\(2\sqrt{V_j}\sum_{i\le j}c_i b_i^2\sqrt{V_i}\).
The cumulative mass \(M_j\) from endpoint \(j\) outward obeys
\(M_jV_j\le B\). Summation by parts gives
\(\sum_{j\ge i}\mu_{\rm end,j}\sqrt{V_j}\le2B/\sqrt{V_i}\),
using \(\int_{\sqrt{V_i}}^\infty x^{-2}dx\) for the residual sum.
This proves the stated inequality, with large increments set to zero.

For a left edge \(j<j_0\) use
\(c_k\ge e^{-1/2}(k+1)^2 l^2/2\). The cumulative mass
times resistance is at most
\[
 e^{1/2}\left[1+(j+1)(1-(j+1)/j_0)\right]\le1/l
\]
by bounding the decreasing sum of \((k+1)^{-2}\) with its
integral after the first term. On the right
\(c_k\ge .99\,((k+1)l)^2 e^{-((k+1)l)^2/2}\).
Here \((k+1)l\ge1\). Comparing exponents to the last edge,
the resistance times the endpoint tail mass is at most
\(1/[.99(1-e^{-l})]\le1.1/l\), by summing a geometric series.
Combining the two Hardy bounds with the large increment bound
gives
\[
 \sum_i\mu_i|u_i-u_{j_0}|^2
 \le \frac{36}{l}\sum_j\mu_j\Psi_j(b_j).
\]
Thus (FP12) gives
\(N_C:=\int_C |u-u_{j_0}|^2d\nu\le36000\mathcal E(u)/h\).

Finally the Rayleigh tail \(F=C^c\) admits a direct Gaussian
Schur bound independent of the width profile. The radial
Ornstein--Uhlenbeck operator \(T_r\) obeys
\[
 \frac{T_r e^{R^2/4}}{e^{R^2/4}}
 =\frac2{1+r^2}\exp\left(-\frac{h^2R^2}{4(1+r^2)}\right)
 \le5/8\quad(R\in F),
\]
since \(hR\ge2-h^2/2\).
Consequently the restriction \(1_F T_r1_F\) has norm at most
\(5/8\), by the Schur test. Put \(v=u-u_{j_0}\) and
\(N_F=\int_F v^2\,d\nu\). The positive semidefinite OU form
bounds the cross term between \(v1_C\) and \(v1_F\)
by \(\sqrt{(5/8)N_C N_F}\). Also
\(\mathcal E(u)\ge\|v\|_2^2-\langle v,T_r v\rangle\) by
\(|u(R)-u(S)|+\eta\le2\). Thus
\(\mathcal E(u)\ge(3/16)N_F-(10/3)N_C\), by Young's inequality.
It follows that
\(\operatorname{Var}(u)\le N_C+N_F\le19N_C+6\mathcal E(u)
\le700000\mathcal E(u)/h\), as claimed.

The order in (FP11) cannot be improved for all width laws.
For example choose a fixed nonconstant balanced width law
constant on each side of \(R=1\). The switch integrand is zero
unless \(R,S\) straddle one, and is bounded by the summed
absolute width differences by convolution contraction.
Write the correlated pair as \(X=aZ+bY,\ X'=aZ-bY\)
with independent planar standard Gaussians \(Z,Y\),
\(a^2=(1+r)/2,\ b^2=(1-r)/2\).
Condition on \(Y\). Straddling requires
\(\bigl|a|Z|-1\bigr|\le b|Y|\), of conditional probability
at most \(4b|Y|\) by the bounded Rayleigh density.
Averaging gives an \(O(h)\) upper bound.

In (FP7), for \(\theta\le1/100\) and the same width floor,
one may instead require core variance at most
\(hV_p/(2\cdot10^8)\). The positive term is at most five times
this variance plus \(7\theta^{24}V_p\), as above.
Together with (FP11) this gives a strict deficit of at least
\(hV_p/(4\cdot10^7)\) for nonconstant widths.
