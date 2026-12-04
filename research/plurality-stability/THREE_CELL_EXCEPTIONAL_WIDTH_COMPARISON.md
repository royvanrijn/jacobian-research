# Exceptional widths by separate concavity and a mixed kernel

Fix a rate in the certified (WC1)–(WC3) band
\([0.8985,0.9028]\), and use the same normalized radial coordinate
\(x=R/\sqrt{1-r^2}\), \(h=\sqrt{1-r^2}\) and
\(d\nu=x e^{-x^2/2}\,dx\). Assume \(0<q_0\le4\cdot10^{-6}\).
Let \(B\subset[q_0,\infty)\) be a measurable exceptional set.
Outside \(B\) and the central disk assume each circular mass is at
least \(1/4\). Angles can be arbitrary on every radius, and widths
can be arbitrary on \(B\). Set \(z=p-(1/3,1/3,1/3)\) on the exterior
of the core and zero in its interior, and \(u=1_{B^c}z,\ w=1_Bz\).
The full profile is balanced after including the actual core
assignment.

## Separate concavity with a quantitative one-sided loss

Write \(p_*=(1/3,1/3,1/3)\) and
\[
  \Phi_\kappa(s,t)
  =\{F_\kappa(\pi(s+t))-F_\kappa(\pi(s-t))\}/(2\pi^2),
  \qquad \Psi_\kappa(p,q)=\sum_i\Phi_\kappa(p_i,q_i).
\]
Here \(F_\kappa\) is the function in (WC1).
Separate differentiation gives
\[
 2\partial_{ss}\Phi_\kappa
  =e^{\kappa\cos\pi(s+t)}-e^{\kappa\cos\pi(s-t)}\le0,\qquad
 2\partial_{st}\Phi_\kappa
  =e^{\kappa\cos\pi(s+t)}+e^{\kappa\cos\pi(s-t)}.
\]
Use the exact increment
\[
 \Psi_\kappa(p,q)-\Psi_\kappa(p_*,q)
  =A_\kappa(p)
   +\sum_i\int_{1/3}^{p_i}\int_{1/3}^{q_i}
                             \partial_{st}\Phi_\kappa(s,t)\,dt\,ds,
 \quad A_\kappa(p)=\Psi_\kappa(p,p_*)-\Psi_\kappa(p_*,p_*).
                                                               \tag{EW1}
\]
The increment retains the exact good-radius contribution.

In \(A_\kappa\), the Taylor linear parts vanish by \(\sum_i z_i=0\).
On \(0\le\theta\le1/2\), the sum argument
\(2\pi/3+\theta\pi z_i\) lies in \([\pi/2,\pi]\) and the difference
has cosine at least \(1-2\pi^2\theta^2/9\).
Separate concavity allows deleting the remainder of the Taylor
integral. It follows that
\[
 A_\kappa(p)\le-\frac14 D_*(\kappa)\|p-p_*\|^2,\quad
 D_*(\kappa)=2\int_0^{1/2}(1-\theta)
       \left(e^{\kappa(1-2\pi^2\theta^2/9)}-1\right)d\theta
 \ge \frac{e^\kappa-1}{3\sqrt{1+\kappa}}.                    \tag{EW2}
\]
For the last bound keep \(\theta\le(3/10)/\sqrt{1+\kappa}\).
For \(a\in[0,1]\), \(e^{a\kappa}-1\ge a e^{-(1-a)\kappa}(e^\kappa-1)\)
by integrating the exponential derivative. The remaining factor
\((51/100)(1-\pi^2/50)e^{-\pi^2/50}\) strictly exceeds \(1/3\).

For \(\kappa=rxy\), the full one-sided row \(\int D_*(rxy)d\nu(y)\)
is bounded below by
\[
 D_B(x)=
 \begin{cases}
 r\sqrt{\pi/2}\,x/3, &x<2,\\
 \max\{r\sqrt{\pi/2}\,x/3,\ e^{r^2x^2/2}/8\}, &x\ge2.
 \end{cases}
\]
For the first bound use \((e^\kappa-1)/\sqrt{1+\kappa}\ge\kappa\),
from the quadratic Taylor lower estimate and
\(1+\kappa/2\ge\sqrt{1+\kappa}\).
For the second, integrate on \([rx,rx+1]\). There
\(e^{rxy}-1\ge (19/20)e^{rxy}\),
\(y/\sqrt{1+rxy}\ge7/10\), and
\(e^{-(y-rx)^2/2}>3/5\). Their product divided by three exceeds
\(1/8\).

For one good and one exceptional width vector, the absolute
rectangular term of (EW1) is bounded by
\[
 \frac12(e^\kappa+e^{\kappa/\sqrt2})\|p-p_*\|\|q-p_*\|.
\]
Indeed \(s\in[0,1]\) and \(t\in[1/4,1/2]\) throughout the
rectangle, so \(\cos(\pi(s+t))\le1/\sqrt2\).
For two exceptional vectors use the bound
\(e^\kappa\|p-p_*\|\|q-p_*\|\).
Both comparisons apply when some masses vanish.

## Mixed block certificate

Let \(\underline D\) be the lower row from (WC2) on the rate's
slab. Initially set \(D_G=\underline D\),
\(d\omega_G=d\nu/D_G\), \(d\omega_B=d\nu/D_B\),
\(H_G^2=\int D_G\|u\|^2d\nu\), and \(H_B^2=\int D_B\|w\|^2d\nu\).
Let \(A_B,C_B\) be the Hilbert–Schmidt norms of, respectively,
\((e^{rxy}+e^{rxy/\sqrt2})/2\) on
\(B\times B^c\) with product measure \(\omega_B\otimes\omega_G\),
and \(e^{rxy}\) on \(B^2\) with product measure
\(\omega_B\otimes\omega_B\). Write
\(J_B=\|1_Be^{r^2x^2/2}\|_{\omega_B}\).

Apply (WC1)–(WC2) to \(p_*+u\), replacing the widths by \(p_*\)
only when constructing this comparison envelope. In the actual
envelope, (EW1) contributes a new negative squared row from each
exceptional endpoint. Its two mixed rectangle contributions cost
at most \(2h^2 A_B H_GH_B\) and the exceptional–exceptional block
costs at most \(h^2 C_B H_B^2\).
The ordinary Gaussian imbalance of the clipped profile equals
\(a^{\rm mass}-h^2\int w b_r\,d\nu\). Thus the signed rank correction
in (WC2) costs at most
\(\|a^{\rm mass}\|H_G+h^2 J_BH_GH_B\).
The same bad profile controls the interaction and this balance term.

Use the actual exterior anchor and the pre-Young (ER4) estimates
as in (WC3). These apply to all widths of an ordinary partition.
Here \(E_z\le3H_G^2+6H_B^2\) by the two linear row lower bounds,
and \(\|b_\nu\|\le H_G+2H_B\), because the two probe norms are
bounded by one and two, respectively.
The central mass satisfies \(\|a^{\rm mass}\|\le\sqrt2m\).
Thus the terms linear in central mismatch are at most
\(4.3mH_G+5.7mH_B+740q_0m\sqrt{E_G}\).
Use Young with coefficients \(2\epsilon h^2/5\),
\(h^2/16\) and \(h^2/2\), respectively, where
\(\epsilon=1/4000\).
The central regret coefficient is greater than the sum
\(2+6r q_0^2+5(4.3)^2/(8\epsilon)+4(5.7)^2+740^2q_0^2/2+1\)
throughout \(q_0\le4\cdot10^{-6}\).
Consequently
\[
 \begin{split}
 S_r(A)-S_r(T)\le h^2\big[
   -(\epsilon/10)H_G^2-(7/16-C_B)H_B^2
               +(2A_B+J_B)H_GH_B\big]
       -h^2E_G/2-m^2/h^2.                                  \tag{EW3}
 \end{split}
\]
This proves strict comparison unless \(A\) is a simplex
if \(C_B\le1/8\) and \(2A_B+J_B\le1/200\).
Indeed the quadratic form is strictly negative definite,
and equality of all four omitted quantities reduces to the (WC3)
anchor rigidity. When \(H_G=0\) the mixed condition is unnecessary.

For instance if \(B\subset[q_0,2]\) and \(M=\omega_B(B)\), then
\(A_B^2\le110M,\ J_B^2\le28M,\ C_B\le39M\).
The first follows from the full Gaussian upper measure for \(\omega_G\),
completing the square in the \(\omega_G\) variable and using
\(r\le.91\), \(a>.84\), \(1+a^2>1.7\). The others follow directly
from the bounded support. Since \(M\le3|B|\), where \(|B|\) denotes
Lebesgue length, the mixed conditions hold for \(|B|\le10^{-8}\).
If the widths equal \(p_*\) on \(B^c\), the same proof allows
\(|B|\le1/1000\) for \(B\subset[q_0,2]\). In this last case one can
instead allow all of \(B\subset[35,\infty)\) with no length bound.
Indeed
\[
 C_B\le8\int_{35}^\infty \exp[-(1-r)^2x^2/2]\,dx<1/8
\]
by the exact exponent in \(D_B\) and \(2xy\le x^2+y^2\).
In both \(H_G=0\) examples all width variation may lie in \(B\).

## A strengthened good row without rerunning the operator certificate

There is a mixed-block version with no prescribed support bound on
\(B\). In (WC1) for the clipped profile \(p_*+u\) retain the
additional nonnegative difference gain obtained by replacing
\(N_r=e^{\alpha\kappa}\) in the negative Taylor term by
\[
 N_{\rm exact}(\kappa)
     =2\int_0^1(1-\theta)e^{\kappa\cos(\pi\theta/4)}\,d\theta.
\]
The entire integral bounds every good difference argument because
its magnitude is at most \(\pi/4\).
Keeping \(\theta\le1/\sqrt{1+\kappa}\) gives
\(N_{\rm exact}\ge e^{-\pi^2/32}e^\kappa/\sqrt{1+\kappa}\).
For \(\kappa\ge100\), the upper estimate
\(\sqrt{1+\kappa}e^{-(1-\alpha)\kappa}<1/10\) is decreasing.
Therefore
\(N_{\rm exact}-e^{\alpha\kappa}
 \ge e^\kappa/(2\sqrt{1+\kappa})\)
in that range.

Keep these extra gains for the two ordered copies of
\[
 x\ge L=28,\qquad bx\le y\le bx+1/x,\qquad b=79/100 .
\]
They are disjoint because \(y<x\). On these pairs \(\kappa\ge100\),
and \(y\le rx\). Use
\(\|u(x)-u(y)\|^2\ge\|u(x)\|^2/2-\|u(y)\|^2\)
after first lower bounding the nonnegative difference energy
kernel. The outward term yields a gain at least
\[
 \frac{h^2}{10}\int_{x\ge28} x^{-1}e^{\beta_r x^2}\|u(x)\|^2d\nu(x),
 \qquad \beta_r=rb-b^2/2 ,
\]
using \(y/\sqrt{1+rxy}\ge9/10\) and
\(rxy-y^2/2\ge\beta_r x^2\).
For the inward cost express \(x=y/b-\delta\),
\(0\le\delta\le1/(b x)\) and \(y\delta\le2\). The exponent
\(rxy-x^2/2\le\gamma_r y^2+1\), where
\(\gamma_r=r/b-1/(2b^2)\).
The possible \(x\) form a set of length at most \(1/(bL)<1\)
and \(x/\sqrt{1+rxy}\le1/\sqrt{r b}<6/5\).
After the coefficient \(1/4\) in the negative term, the inward
cost relative to the old row is at most
\[
 \sup_{y\ge bL}\frac{e^{(\gamma_r-a^2/2)y^2}}{as\,y}
 \le \frac{e^{-(21/1000)(bL)^2}}{bL}<\epsilon/100 .
\]
Here \(a=\alpha\ell\), \(\ell\) is the slab lower endpoint and
\(s=\sqrt{\pi/2}\). All bounds use the full certified band.
No subregion of positive energy was subtracted twice.

Now define
\[
 D_G=\underline D+1_{x\ge28} x^{-1}e^{\beta_r x^2}.
\]
The stronger conclusion (EW3) holds with
\(\epsilon/20\) and the norm defined by this \(D_G\).
To see this, first keep the original (EW3) old good norm
when making the central comparison. Subtract the new tail gain
and add the inward cost as above. The resulting two negative
coefficients each dominate \(\epsilon/20\). Also the old good norm
is bounded above by the new one in all the favorable estimates
on the signed mass and central terms. The mixed kernel estimates
now use this new \(D_G\) from the start. In this version it
suffices that \(C_B\le1/8\) and \(2A_B+J_B\le1/300\).

As one simple uniform consequence, arbitrarily located exceptional
sets with \(|B|\le10^{-23}\) satisfy the strengthened conditions.
In fact the \(\omega_B\) density is at most
\(20e^{-(1+r^2)x^2/2}\) everywhere, using both lower rows above.
The good density is bounded by \(e^{-Ay^2/2}\) for \(y<28\) and
by \(y^2e^{-(1+2\beta_r)y^2/2}\) for \(y\ge28\).
Complete the square in \(x\) by replacing
\(2rxy-(1+r^2)x^2/2\) by \(2r^2y^2/(1+r^2)\).
The exponent coefficient on \(y<28\) is below \(1/25\).
On the tail it is at most \(-3/1000\), since
\[
 \frac12+\beta_r-\frac{2r^2}{1+r^2} \ge 3/1000.
\]
This expression decreases throughout the band, as seen by
differentiating. The resulting overall bound is
\(A_B^2\le20(28e^{32}+3000)|B|<5\cdot10^{16}|B|\).
Also \(J_B^2\le20|B|\), and
\(C_B\le20|B|\) by \(2xy\le x^2+y^2\).
The weighted norms can be much smaller than these worst-case
length estimates. Bounding the exceptional set for arbitrary
noise-stability maximizers remains open.

## No restrictions on widths in the far tail

For the strengthened \(D_G\) in (EW3), allow the entire exceptional
tail \([100,\infty)\), in normalized radius \(R/h\), together with
any compact exceptional set \(B_0\subset[q_0,2]\) of Lebesgue length
at most \(3\cdot10^{-9}\). All other exterior widths must obey the
original cube condition. The actual angular sets remain arbitrary.

Here are bounds for \(A_B\) on the tail. For \(y\le28\), finish the
square in \(x\) in the Gaussian majorant from the strengthened
(EW3). Its center \(2ry/(1+r^2)\) is at most 28 and its quadratic
coefficient is at least \(9/10\). The coefficient in \(y\) is
less than \(1/25\). This part of \(A_B^2\) is bounded by
\[
  560e^{32}\int_{100}^\infty e^{-.9(x-28)^2}\,dx .
\]
For \(y\ge28\) finish the square in \(y\), whose center is
\(2rx/(1+2\beta_r)\le(11/10)x\). The Gaussian zeroth moment over
the whole line is less than two and the variance is below one.
Thus integrating the \(y^2\) factor costs at most \(3(1+x^2)\).
The reserve in the \(x\) exponent is at least \(3/1000\):
the reserve in the \(y\) exponent from (EW3) is multiplied by
\((1+r^2)/(1+2\beta_r)\ge1\). This part of \(A_B^2\) is bounded by
\[
 60\int_{100}^\infty(1+x^2)e^{-.003x^2}\,dx .
\]
Add the compact contribution \(110\omega_B(B_0)\), using the
original good row to bound it. The estimate for \(J_B^2\)
also adds a compact contribution \(28\omega_B(B_0)\),
plus \(\int_{100}^\infty20e^{-(1-r^2)x^2/2}\,dx\).
For \(C_B\), the global bound from the strengthened (EW3) is
\(20\int_B e^{-(1-r)^2x^2/2}\,dx\).
The ensuing numerical scalar checks prove
\(2A_B+J_B<1/300\) and \(C_B<1/8\).



## An improved central interval with relative Gaussian width balance

Let \(B\subset[q_0,L]\) and define
\[
 \chi_B=\frac{\|\int_B w b_r \,d\nu\|}{H_B},\qquad
 Z_B=\|1_B(b_r-1)\|_{\omega_B}.
\]
Take \(\chi_B=0\) when \(H_B=0\).
The ordinary Gaussian imbalance of the bad widths is exactly
\(h^2\int_B wb_r\,d\nu\).
Use the original good row and split the exact mixed derivative
in (EW1) into \(1+(\partial_{st}\Phi_\kappa-1)\).
The remainder has absolute value at most \(e^\kappa-1\).
The constant rectangular terms use
\(b_B=\int_B w\,d\nu\), with
\(\|b_B\|\le(\chi_B+Z_B)H_B\).
The full two constant mixed contributions are bounded by
\(2(\chi_B+Z_B)H_BH_G\), since the good probe norm is below one.
The bad–bad constant contributes at most
\((\chi_B+Z_B)^2H_B^2\).
The bad part of the signed balance correction costs
\(\chi_B H_BH_G\).
Thus take the two coefficients in (EW3) to be
\[
 C_{\rm eff}=\widehat C_B+(\chi_B+Z_B)^2,\qquad
 M_{\rm eff}=2\widehat A_B+3\chi_B+2Z_B ,
\]
where \(\widehat A_B,\widehat C_B\) use the kernel
\(e^{rxy}-1\) on the mixed and bad–bad blocks.

For \(L\le.018\), use \(e^{rxy}-1\le rxy e^{rLy}\) on \(B\times B^c\).
The integral \(\int_B x^2d\omega_B\) is at most \(L^3\)
by the linear bad row and \(r\sqrt{\pi/2}>1\).
Completing the square with the global Gaussian
upper measure of \(\omega_G\) gives
\(\int y^2e^{2rLy}\,d\omega_G<6/5\). Since \((6/5)r^2<1\),
this yields \(\widehat A_B\le L^{3/2}\).
The total bad measure is at most \(3L\).
Using \(e^{rL^2}-1\le L^2\) and \(e^{r^2L^2/2}-1\le L^2\)
gives \(\widehat C_B\le3L^3\) and \(Z_B\le L^2\sqrt{3L}\).
Consequently \(C_{\rm eff}<1/8\) and \(M_{\rm eff}<1/200\)
when \(L=0.015,\ \chi_B\le1/2500\) or when
\(L=0.018,\ \chi_B=0\).
This permits arbitrary widths throughout the corresponding inner
exceptional region subject to the stated relative balance.

## Affine width interpolation can lower the best possible stability

Let \(B\) be any balanced planar partition whose label is constant
on almost every centered circle. In particular \(p^B(x)\) is a
simplex vertex at almost every radius. For \(0<\lambda<1\) prescribe
the circular masses
\[
             p^\lambda=(1-\lambda)p_*+\lambda p^B .
\]
For every fixed \(0<r<1\), every ordinary partition \(A\) with these
masses has strictly smaller stability than \(B\) when \(\lambda\)
is sufficiently close to one. The choice of angular sets is
unrestricted, including when it depends on \(\lambda\).

Put \(q=S_r(B)-1/3>0\). Positivity is strict since the
Ornstein–Uhlenbeck operator is strictly positive on every
nonzero mean-zero indicator difference. Radial Gaussian
projection commutes with the noise operator. Thus the
\(m=0\) term of the exact polar expansion (GAC14) for \(A\)
is \(1/3+\lambda^2 q\), because the radial projection is
exactly \(p^\lambda\).
For \(m\ne0\), the absolute angular coefficient of a set of
circular mass \(p_i^\lambda\) is at most
\(\min(p_i^\lambda,1-p_i^\lambda)\). This follows by integrating
over the set or its complement, since the nonzero mode has
zero full-circle integral. At each radius the majority label
therefore has coefficient of absolute value at most
\(2(1-\lambda)/3\), and each of the two others at most
\((1-\lambda)/3\). Jensen bounds the squared sum of the three
coefficients after expectation in each polar tilt by
\(2(1-\lambda)^2/3\).
For degree \(n\), (GAC14) has at most \(n+1\) angular modes
and each factorial ratio is at most one. Hence all nonradial
terms are bounded above by
\[
 \frac23(1-\lambda)^2(1-r^2)\sum_{n\ge0}(n+1)r^n
           = \frac{2(1+r)}{3(1-r)}(1-\lambda)^2 .
\]
It follows uniformly over all angular arrangements that
\[
  S_r(A)-S_r(B)\le
   -2q(1-\lambda)+\left(q+\frac{2(1+r)}{3(1-r)}\right)(1-\lambda)^2 .
 \tag{EW4}
\]
The right side is strictly negative for all small positive
\(1-\lambda\). This obstructs a comparison that requires
monotonicity of the best stability under affine interpolation
of arbitrary circular widths toward \(p_*\). A comparison for
actual maximizing partitions would need additional hypotheses.

[Exact polar expansion and normalization](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac6-positive-polar-features-with-an-explicit-compatibility-hierarchy)

## Scalar replay

From the canonical checkout

    .venv/bin/python -Bu research/plurality-stability/check_three_cell_exceptional_width.py

This runs only exact and Arb scalar comparisons.
The operator input is the existing certified slabs of (WC2).


[Interior circular-mass comparison](THREE_CELL_WIDTH_CUBE_COMPARISON.md)
