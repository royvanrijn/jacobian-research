# A finite radial cutoff for the compatible width comparison

The cost of cutting off the angular comparison at a finite radius
is concentrated near its boundary. The first three even Hermite
modes put little mass there. For the other modes we use part of
their spectral gap and spend the remaining Dirichlet form on an
exponential weight that drops abruptly outside the cutoff. This
pays for arbitrary widths in the exterior.

## RC1. A conditional interval through .98

Consider any ordinary balanced measurable Gaussian partition \(A\)
into three cells in the plane. Write \(P\) for the regular simplex,
\(x=|X|/\sqrt2,\ d\nu=2xe^{-x^2}dx,\ w=\min(1,x)\), and let
\(z\) be the vector of circular label fractions minus \((1,1,1)/3\).

**For every \(.93\le r\le .98\)** it suffices that
\[
 \left|\{x\in[0,5]: |z(x)|>1/20000\}\right|\le 10^{-6}.          \tag{1}
\]
The outer bars denote Lebesgue length in \(x\), the inner bars
Euclidean norm. Then \(S_r(A)<S_r(P)\) unless \(A\) is a regular
simplex up to the usual symmetries and null sets. All angular
fragmentation is allowed. In particular a label can disappear on
an entire central disk of scaled radius \(10^{-6}\). A sufficient
scalar condition is \(\int |z|^2d\nu\le3\cdot10^{-25}\).
Indeed if the exceptional length exceeds \(10^{-6}\), at least
\(.99\cdot10^{-6}\) remains above \(10^{-8}\), where the radial
density up to 5 exceeds \(1.38\cdot10^{-10}\) by its endpoint values.

More generally for \(.93\le r<1\) set
\[
 d=1-r^2,\quad h=\sqrt d,\quad T=\max(5,.99/h),\quad C=[0,T].
\]
Remove any measurable \(B\subset C\) of length at most \(.00325h^5\).
Write \(G=C\setminus B,\ J=(T,\infty),\ H=B\cup J\).
Assume \(|z|\le\min(.00005,.0013d)\) almost everywhere on \(G\).
With \(E_H=\int_H w|z|^2d\nu\) we obtain
\[
 S_r(P)-S_r(A)\ \ge\ .04h\int_G x |z|^2d\nu+.004 E_H .          \tag{2}
\]
Through .98 we have \(h>.1989\), giving (1).

At .98 the [width trace test](THREE_CELL_WIDTH_TRACE.md) used
\(T>57\) and a growing exponential weight on the exceptional set.
Here the Gaussian mass beyond 5 is \(e^{-25}\). The earlier
[.96 and .97 core tests](THREE_CELL_HIGH_RATE_COMPATIBLE_CORE_BASIN.md)
permit larger width deviations at those individual rates. This
comparison gives no automatic entry for all maximizers. For example
the balanced partition into radial thirds violates (1).

## RC2. The cost of stopping at T

Use the notation of [WT2–WT4](THREE_CELL_WIDTH_TRACE.md) with the
new \(G,H\). In particular
\[
 f=xz1_G,\quad d\mu=e^{-x^2}dx,\quad N=\|f\|_\mu^2,\quad
 N_0=\|\Pi_0 f\|_\mu^2,\quad
 \mathcal E=\langle f,(I-P_r)f\rangle_\mu ,
\]
where \(\Pi_0\) projects onto constants and \(P_r\) is the
one-dimensional even Gaussian noise operator. Normalize gains
by multiplying by \(c_h=3h/(8\sqrt\pi)\).
We will show
\[
 c_h(S_r(A)-S_r(P))\le
 (1-r+.108d)N-.747\mathcal E+.003dN_0
 +\int_C V|f|^2d\mu-.005c_h E_H .                                \tag{3}
\]
Here \(V=10^{-6}d\) for \(x<1\). On \(1\le x\le T\) set
\[
 \beta=\frac2{2-d},\quad q=\frac{T-x}{h},\quad
 a=\frac{T-rx}{h},\quad b=\frac{T-\beta rx}{h\sqrt\beta},\quad
 V=\frac r2\operatorname{erfc}(a)+\frac{h e^{-a^2}}{2\sqrt\pi x}
   +\frac{3h}{4\sqrt\pi x}\beta e^{-\beta dx^2/4-b^2}.
                                                                    \tag{4}
\]

### Good pairs and the missing quadratic

By WT2, WT3 (7) and the first inequality of WT3 (8), the full
compatible quadratic at \(z1_G\) costs at most
\((1-r)N-.75\mathcal E\) after normalization. The cubic error
costs at most \((3/8)109(.0013d)N<.054dN\).
The fourth-order error costs at most \(.003(\mathcal E+dN_0)\).
Indeed both \(|z|\) and \(x|z|\) are bounded on \(G\) by
\(.0024h\), since \(hT\le1.84\). Substitute this bound in
the WT4 amplitude calculation, giving the factor
\((21/8)64(.0024)^2(2+.5+.14)\). These steps use only the
good-pair estimate and the full quadratic, before any WT3 tail
bounds.

The full quadratic includes a negative mixed term. Its removal
costs the following multiplier on \(|f|^2d\mu\) for \(x\in G\),
including both orders,
\[
 \frac{1}{\sqrt\pi h x}\int_H y e^{-(y-rx)^2/d}
                          (1-e^{-3rxy/d})\,dy.                   \tag{5}
\]
On \(B\) this is below \(.009d\). For \(x\le1\) use
\(1-e^{-u}\le u\) and
\(y^2 e^{-(y-rx)^2/d}\le1.5\), since the maximum occurs at
\(y\le rx+h/\sqrt2\) and, for \(rx\le1\), is bounded by the
maximum for center 1 at \(y\le1+d/2\).
For \(x\ge1\) bound \((y/x)e^{-(y-rx)^2/d}\) by \(1+h\).
On \(J\) and \(x\ge1\), integrate with the parenthesis replaced
by one to obtain the first two terms of (4). For \(x<1\),
\((y-rx)^2\ge8+.32y^2\) on \(J\). The linear bound gives
\(3e^{-8/d}/(4\cdot .32^{3/2})<10^{-6}d\).

### Arbitrary pairs meeting H

Apply [BWP1 (2)](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md#the-two-tails)
with radial kernel
\(R=d^{-1}e^{-r^2(x^2+y^2)/d}I_0(2rxy/d)\).
The diagonal at \(x\in H\) includes its entire row. On \(B\)
it pays at least \(.114w(x)\) by [SD2](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md).
For \(t=r^2x^2/d\le1/2\) keep the degree-one contribution
\(3e^{-t}\sqrt t/(2\pi^{3/2})\), and above use monotonicity at
\(1/2\). On \(J\) it pays at least .86. Indeed for \(y\ge4\)
the concentration \(k=2rxy/d\) exceeds 274. The first-moment
bound in BWP1 gives diagonal at least
\(R(1-3\pi/(4\cdot1.18\sqrt k))\), and the row mass above 4
is at least \(1-\operatorname{erfc}(.65/h)/2\) by projection.

For the product on pairs in \((G\cup J)^2\) meeting \(J\)
with both radii at least 1, use the BWP1 tilted square.
The row at \(x\in J\) costs at most
\(\beta e^{-\beta dx^2/4}<.8\). The maximum bound at \(T\)
occurs at \(h=.198\) by differentiating on the two branches.
At \(x\in G\) the tilted law has mean vector of length
\(\beta rx\) and coordinate variance \(\beta d/2\).
Reaching \(J\) requires a centered displacement of length at
least \(T-\beta rx\). Its probability is bounded by \(e^{-b^2}\).
Converting the row from \(d\nu\) to the normalized charge on
\(|f|^2d\mu\) gives the final term of (4).

The remaining products are bounded by twice the integral of
\(R|z(x)||z(y)|\) against \(\nu^2\) on
\[
       (B\times[0,\infty))\ \cup\ (J\times[0,1]).
\]
In the energy norm with weight \(w\,d\nu\), the squared
Hilbert–Schmidt integral on this set is below \(.02d\).
Indeed the squared kernel density against \(dx\,dy\) is bounded by
\[
       \frac4{h^4}(1+|x-y|) e^{-1.86(x-y)^2/d}.                 \tag{6}
\]
To see this use \(e^{-k}I_0(k)\le\min(1,1/\sqrt k)\)
by \(1-\cos\theta\ge2\theta^2/\pi^2\) on \([0,\pi]\).
The other factors are \(\max(1,x)\max(1,y)\le
\max(1,xy)+|x-y|\) and the squared Gaussian factor with exponent
\(-2r(x-y)^2/d-(1-r)^2(x^2+y^2)/d\).
Integrating (6) on the first strip gives at most
\(4|B|h^{-3}(\sqrt{\pi/1.86}+h/1.86)<.0199d\).
On the second strip \(1.86(x-y)^2\ge14+.55x^2\), giving
at most \(4h^{-4}e^{-14/d}<.0001d\) by integration.

Before normalization these products thus cost at most
\[
 2\sqrt{.02d E_H(2N+E_H)}
       \le .07E_H+.286d(2N+E_H).
\]
The diagonal retains \(.005 E_H\) and
\(.572c_h d N<.045dN\). Adding \(.054+.009+.045\)
proves (3).

## RC3. Paying a boundary charge with the high modes

For every \(f\) supported in \(C\) in the even half-line space,
\[
 .747\mathcal E-\int_C V|f|^2d\mu\ \ge\ .65dN-.747dN_0.          \tag{7}
\]
Split \(f=l+u\) orthogonally into the even Hermite degrees
\(0,2,4\) and all higher degrees. The energy splits exactly.
On \(l\) use the gap \(d\) off constants. On \(u\) apply
the gap \(1-r^6\) to .36 of its energy. For the other .64 use
\[
 m(x)=1+.05 e^{x^2/2}(1_C(x)+.04\,1_J(x)),\qquad
 \langle u,(I-P_r)u\rangle_\mu
 \ge \int (1-P_rm/m)|u|^2d\mu .
\]
This follows from the weighted two-square inequality and reversibility.
Only pointwise finiteness of the row and a bounded ratio are
needed. The folded one-dimensional Gaussian tilt of \(e^{y^2/2}\)
has multiplier \(\sqrt\beta e^{-\beta dx^2/4}\) relative to
\(e^{x^2/2}\), mean before folding \(\beta rx\), and variance
\(\beta d/2\). Its probability of \(J\) is at least
\(\operatorname{erfc}(b)/2\) by the positive tail. Thus on \(C\)
the drift \(1-P_rm/m\) is bounded below by
\[
 j(x)=\frac{1-\sqrt\beta e^{-\beta dx^2/4}
                       (1-.48\operatorname{erfc}(b))}
                  {1+20e^{-x^2/2}} .
\]
On \(J\) the drift is at least \(-27\) and \(u=-l\) there.

The following pointwise inequality is central to (7),
\[
 .747\{.36(1-r^6)+.64 j(x)\}-1.05 V(x)\ \ge\ .65d
                         \qquad(0\le x\le T).                   \tag{8}
\]
Here are the bounds and the finite interval reduction.

* Everywhere \(j\ge-.081d\). For \(x\ge1\) use
  \(\log\sqrt\beta\le\beta d/4\). Below 1 the prefactor is
  less than .15 and \(\sqrt\beta-1\le.54d\).
  For \(1\le x\le T\),
  \(V\le .61 e^{-a^2}+.17 e^{-q^2/\beta}\) by
  \(\operatorname{erfc}(a)\le e^{-a^2}\).
  On \(x\le .75T\) this gives \(V\le .001d\), using
  \(q\ge5/(4h)\) where \(x\ge1\). These estimates give (8)
  since \((1-r^6)/d=1+r^2+r^4\).
* Above \(.75T\) we have \(x\ge3.75,\ hx\ge.75(.99)\).
  The numerator of \(j\) exceeds .09 and the reciprocal
  denominator exceeds .975. This suffices when \(q\ge3\).
* On the remaining strip use \(0\le h\le .368,\ 0\le q\le3\).
  In (4) and (8) use \(hx=\max(5h,.99)-dq\),
  \(a=q+hx/(1+r)\) and
  \(b=(q+hx\,d/((1+r)^2(2-d)))/\sqrt\beta\).
  Use \(h/x=d/(hx)\) and .975 for the reciprocal denominator
  of \(j\). The check covers the entire rectangle with these
  substitutions, even where only the preceding bullets are needed.
  The denominator \(hx\) is positive throughout. The
  [directed checker](check_three_cell_radial_cutoff.py)
  starts with widths .001 and .05, splitting at the exact
  branch \(h=.198\), and bisects both coordinates on undecided
  boxes. It verifies strict positivity of the difference on
  22,119 terminal boxes. The substitutions avoid division by
  zero at the limiting edge \(h=0\).

### Leakage from the low degrees

Since \(|f|^2\le1.05|u|^2+21|l|^2\), it remains to pay for
\(21\int_C V|l|^2d\mu+27\int_J |l|^2d\mu\).
Pointwise Cauchy–Schwarz in the low Hermite space gives
\[
 |l(x)|^2\le \frac2{\sqrt\pi}
 \left[1+\frac{(2x^2-1)^2}2+
             \frac{(4x^4-12x^2+3)^2}{24}\right]\|l\|_\mu^2
 \le 300000\left(\frac{\max(T,x)}5\right)^8\|l\|_\mu^2 .
\]
For \(x\ge T\), the logarithmic derivative of \(x^8e^{-x^2}\)
is at most \(-8\). On \(1\le x\le T\) complete the squares in
\(x^2+a^2=T^2+(x-rT)^2/d\) and in
\(x^2+q^2/\beta\), whose minimum is \(T^2/(1+\beta d)\).
Consequently
\[
 \int_1^T V\,d\mu
 \le \sqrt\pi h e^{-T^2}
       (.61+.17\sqrt\beta e^{\beta dT^2})
 <8\sqrt\pi h e^{-T^2}.
\]
Using \(dT^2\ge .99^2,\ hT\le1.84\) and the decrease of
\(T^{10}e^{-T^2}\) for \(T\ge5\), the total leakage is below
\(.02d\|l\|_\mu^2\) for nonzero \(l\). This leaves more than
\(.65d\|l\|_\mu^2-.747dN_0\) on the low degrees. Together with
(8) and the nonnegative high-mode norm term outside \(C\),
this proves (7).

## RC4. Balance and equality

Balance gives \(2\int f d\mu=-\int_H z\,d\nu\), so
\[
 N_0\le \frac{E_H}{2\sqrt\pi}\int_H d\nu/w
 \le \frac{.00005 E_H}{2\sqrt\pi}
\]
by \(2|B|+e^{-25}<.00005\). Combining (3) and (7), the normalized
gain is at most
\[
 -.02dN+.75dN_0-.005c_h E_H
 \le -.02dN-.004c_h E_H ,
\]
using \(1/(1+r)+.108+.02<.65\) and \(d/c_h=8\sqrt\pi h/3\).
Since \(2N=\int_G x |z|^2d\nu\), this implies (2). For
\(N=E_H=0\) use [equal-width rigidity](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions).

Run the scalar and boundary checks from this directory with
Python and python-flint, assertions enabled,

    python3 check_three_cell_radial_cutoff.py

The replay checks numerical inequalities in the analytic proof.
The high-mode estimate uses the same radial function at both ends
of every pair. It does not impose a Hermite truncation on the
partition. The test leaves profiles with substantial exceptional
length inside the cutoff open.
