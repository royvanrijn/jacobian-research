# The relative comparison with wide inner tubes and cutoff radius nine

Use the fitted chart, exact signed strips, coarse distance and
exterior confinement of [(R16)](THREE_CELL_NEAR_ONE_RELATIVE_ERROR_BUDGET.md)
at a cutoff radius \(R\ge9\). Assume \(e\le10^{-18}\), \(eR\le1/100\),
the post-gauge junction displacement and inner slope satisfy
\[
 |p|,\operatorname{Lip}(h_C)\le\delta
                    \le2\cdot10^{-17}(9/R)^4 ,
\]
and annular heights and slopes satisfy \(H,\Lambda\le10^{-14}\).
Use exterior aperture \(1/16\) and angle cutoff derivative
\(|\vartheta'|\le8/(5R)\). Under these hypotheses
\[
             N_\rho(A)-N_\rho(T)\ge (E_C+E_O)/512 .          \tag{R17}
\]
At \(R=9\) the conditional noise requirement is
\(\rho\ge1-5\cdot10^{-37}\). At the former radius \(500\),
the same noise requirement permits post-gauge tolerance
\(2\cdot10^{-24}\).
The wider angular aperture below applies only to the inner
deformation. The exterior comparison uses the narrower
geometric confinement.

For actual maximizers, the [effective exterior
argument](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
obtains this confinement directly from sufficiently small coarse
distance and the winner equations. The [coarse localization
bound](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)
supplies an explicit noise length for that distance.
The [composed near-one theorem](THREE_CELL_NEAR_ONE_NUMERIC_THRESHOLD.md)
verifies all the chart inputs at an explicit noise cutoff.

## Wide angular tubes and Taylor bound

Use pure tube \(|t|/r\le1/2\) and outer tube \(|t|/r\le1\)
in (R1), with \(r>0\). The three angular supports are disjoint.
For \(t\ge0\), the nonincident supporting line bounding the upper
incident sector is at distance \((\sqrt3r+t)/2\ge t\) in
the outer tube. Thus the exact distance from \(x\) to another label
is \(|t|\). In particular gluing endpoints have depth at least \(r/2\).
A pure endpoint \(x\) and a different-label \(y\) outside that pure
tube are separated by at least \(r/\sqrt5\). For \(t_x\ge0\), a
spectator \(y\) is across the nonincident supporting line. An
opposite incident \(y\) either has \(r_y\le0\) or
\(t_y\le-r_y/2\). The distance from \(x\) to the latter halfspace
is \((r/2+t_x)/\sqrt{1+1/4}\ge r/\sqrt5\). Reflect for \(t_x<0\).

Choose the even cutoff with transition \(1-3v^2+2v^3\)
for \(v=2|t|/r-1\) on the gluing range. Its derivative in
\(t/r\) has norm at most 3. It is \(C^1\), which suffices for
the Lipschitz deformation and smooth approximation in (R1).
It follows that \(|j|\le3\delta\), \(\operatorname{Lip}V\le5\delta\)
(the radial derivative is at most \(4\delta\) and the normal
derivative at most \(3\delta\)), and \(|\xi|\le5\delta|z|\).
The exact cutoff gives \(h_C=-p\cdot n\) for \(r\ge2R+|p|\),
so \(h_C\) is constant past \(3R\). Since \(h_C(0)=0\), this
gives \(|m|\le2.2R\delta\). Segment integration across the disjoint
supports gives the global Lipschitz estimate. In this calculation
\(R\ge9\), \(eR\le1/100\), and \(\delta\le1/(100R^2)\).

Here are explicit improved polynomial bounds for (R2).
Set \(X=|w|/R\), \(Y=|z|\), \(x=X+1/1000\), and write
\(A=m\cdot(w+\lambda m)/a^2+\xi\cdot(z+\lambda\xi)\) and
\(B=|m|^2/a^2+|\xi|^2\). The length of \((w+\lambda m)/a^2\)
divided by \(R\) is at most \(1.15x\). The norm of
\((z+\lambda\xi)/R\) is at most \(0.112Y\).
Hence
\[
 |A|\le \delta R^2 P,\qquad
 |A|^2+3B\le R^2 Q(|m|^2+|\xi|^2),\qquad
 P=3x+.063Y^2,\quad Q=2x^2+.013Y^2+.043 .
\]
For the last bound, first apply Cauchy–Schwarz to \(A\)
and use \(3(8/7)/9^2<.043\). The area factors of (R2)
bound the full third derivative, after omitting the density, by
\[
 \delta R^4\big((2P+1)Q(|m|^2+|\xi|^2)+P|j(x)j(y)|\big).
\]
Indeed their product is below two, the coefficient in the second
derivative term is at most \(19\delta\), and the last term is
\(6|j(x)j(y)||A|\). The Gaussian density, including the normalizations other than
\(e^{-2}\), is at most
\[
 \frac3{100}\exp\left(-\left(\frac1{2a^2}-.01/R^2\right)|w|^2
                         -.49Y^2\right).
\]
The midpoint uses \((.026/R)|w|\le .01X^2+.017\) and
\(\exp(.017)/(4\pi^2(7/8))<.03\).
The difference argument has length at least \((1-5\delta)Y\).
The suprema of \(x^k e^{-3X^2/100}\) for \(k=1,2,3\) are
below \(3,13,80\), and those of \(Y^k e^{-.14Y^2}\) for
\(k=2,4\) are below \(3,30\).
Expanding \((2P+1)Q\) gives a bound \(1000\) with these weights.
Thus the third derivative is bounded by
\[
 32\delta R^4 e^{-2}
 \exp(-A_0|w|^2-.35|z|^2)(|m|^2+|\xi|^2+|j(x)j(y)|),
 \qquad A_0=\frac1{2a^2}-.04/R^2 .
\]
For the \(p\) part keep the three crossing strips of midpoint
weight at most \(9e|z|\). Their integrated factor is at most
\(150e\). For a nonzero endpoint \(V(x)\), use
\(A_0|x+ez/2|^2+.35|z|^2\ge(.5-.05/R^2)|x|^2+.34|z|^2\)
and relative displacement \(|z|\ge |t|/e\) for different labels.
Integration in \(z\) and \(t\) costs at most
\((\pi/.34)^{3/2}e<29e\).
Relative to \(\nu\), the radial factor costs at most \(1.6(2\pi)\).
up to \(3R\) this follows by the exponent bound .45, and beyond
\(3R\) compare the integrated tails using Mills' bound and
the constant height. Combining these estimates with
\(|m|^2\le2|p|^2+|V(x)|^2+|V(y)|^2\)
gives an integrated bound \(800G\).

For pure-tube differences keep the normal integral bound \(3e^2\)
from (R1). Where \(h(r)-h(s)\ne0\), the tangential midpoint square
is at most \(18R^2+(r-s)^2/2\), since one of the parameters
is at most \(3R\). Comparing with the tangential kernel at
noise length \(2e\) costs constant exponent at most
\((.04/R^2+e^2)18R^2<.722\). The difference exponent absorbs
the cost involving \((r-s)^2\). The density prefactor
reciprocal is below \(13e\). Extending the height by zero and
using the OU degree comparison as in (R1) bounds this part
by \(650 e^{-1}\sum_k\mathcal D_\rho(h_k^0)\).
For noncommon pure-tube pairs, symmetry and
\(|V(y)-V(x)|^2\le2|V(x)|^2+2|V(y)|^2\) give the bound
\[
 \frac{8\pi}{.35}e^{-2}\sum_k\int_0^\infty
 r\exp(-.07r^2/e^2)h_k(r)^2\,dr\ \le 400Z ,
 \qquad
 Z=e^{-1}\sum_k\int_0^\infty
 \exp(-r^2/(16e^2))h_k(r)^2\,dr .
\]
This uses separation \(r/\sqrt5\), normal support length \(2r\)
and the supremum of \(v\exp(-.0075v^2)\).
For two gluing endpoints, \(|z|\ge\max(r,s)/(2e)\), so the
factor \(\exp(-.35|z|^2)\) thus supplies
\(\exp[-(7/160)(r^2+s^2)/e^2]\).
Monotonicity of the cutoff gives \(\int |j|\,dt=2|h(r)|\).
The resulting \(4e^{-2}\) times a squared weighted \(L^1\) term
is at most \(70Z\) by Cauchy–Schwarz, since
\(12\int_0^\infty\exp(-v^2/40)\,dv<70\).
Taylor's remainder factor \(1/6\) gives
\[
 \big|N_\rho(C)-N_\rho(T)-\rho\,\mathfrak q_\rho(f_C)\big|
 \le 5000\delta R^4\left(G+e^{-1}\sum_k\mathcal D_\rho(h_k^0)+Z\right).
\]
The row conversion (R4) keeps coefficient 5 for this \(Z\).
In its proof, the \(M_{-1}\) row is
\(c_\rho\Phi(-\rho r/\sigma)\), and
\(\Phi(-\rho r/\sigma)\le \frac12\exp(-r^2/(16e^2))\).
The same bound \((.086)Z\) on its quadratic term follows
using \(\nu\le dr/(2\pi)\).

## Anchored chain with the narrower junction weight

Retain \(D_\pm\) and the normalized conditional mean \(a_h\)
on the fixed physical interval \([0,1]\) from R16.
Use the same \(D_+\le600E_+\) and \(D_-\le1000E_-\).
For the chain of equal cells use \(\ell\ge.99e\), available with
\(n=\lceil1/e\rceil\). For the standard component \(u\), the
sum of the cell variances and adjacent squared mean differences
is at most \(D_+\) by counting the two orders of each adjacent
pair and the cell squares. Their corresponding coefficient
is \(2(\ell/e)^2>1\).
In cell \(j\) the junction weight is at most \(w_j=\exp(-j^2/17)\).
Since \(|\mu_j-\mu_0|^2\le jD_+\) for its means,
\(Z_{[0,1]}(u-\mu_0)\le12D_+\).
The normalized conditional density defining \(a_h\) is at most
\(e^{-1}\exp(-r^2/(2e^2))\), with cell upper weights
\(\exp(-j^2/3)\). Jensen gives \(|a_h-\mu_0|^2\le6D_+\).
Here \(\sum_{j\ge1}jw_j<10\), \(\sum_{j\ge1}je^{-j^2/3}<2\).
Since \(Z_{[0,1]}(1)<4\), the standard contribution is at most
\(80D_++8|a_h|^2\).

For the sign coordinate \(v\), use \(v/r\) and write \(\nu_j\)
for its means. On cells \(j\ge1\) and their successive rectangles
the coefficient \(\min(rs/e^2,1)rs\) is at least
\((.99)^4e^2j^2\). Counting both orders and each square bounds
\(\sum_{j\ge1}j^2(\operatorname{Var}_j+|\nu_{j+1}-\nu_j|^2)\)
by \(D_-/e^2\). Thus \(|\nu_j-\nu_1|^2\le2D_-/e^2\).
The 0-to-1 rectangle has coefficient at least \((.99)^2r^2\)
when \(r\in I_0\). Its two orders control
\(e^{-1}\int_{I_0}|v-r\nu_1|^2\) by \(D_-\).
Use \(r\le(j+1)e\) on cell \(j\),
\(\sup_{j\ge1}(j+1)^2/j^2\le4\), and
\(\sum_{j\ge1}(j+1)^2w_j<60\). This yields
\(Z_{[0,1]}(v-r\nu_1)\le125D_-\).
Average \(\nu_j\) on cells wholly in \([1/2,1]\), whose total
length is at least .4. Then
\(|\nu_1|^2\le4 D_-/e^2+20\|v\|_{L^2([0,1])}^2\).
The moment \(Z_{[0,1]}(r)<29e^2\) gives
\[
 Z_{[0,1]}(v)\le500D_-+1200e^2\|v\|_{L^2([0,1])}^2 .
\]
As in R16 the latter squared norm costs at most \(11\|f_C\|_\nu^2\).
Thus \(Z_{[0,1]}\le6\cdot10^5 E_C+8|a_h|^2\).
The unchanged displacement estimate
\(G\le10^5 E_C+4e|a_h|^2\) uses only the normalized mean
and the standard unweighted difference chain.

The mean and price argument of R16 still gives
\[
 |a_h|^2\le (4\cdot10^{16}e+100e^3)G
      +3200(\delta^4+e^2\delta^2)Z_{[0,1]}
      +3\cdot10^{16}\exp(-.1/e^2)d^2 .
\]
The Cauchy–Schwarz integral in its score estimate now has
\(\exp[-(15/16)x^2](1+x+x^2)^2\), with integral below 10.
The price bumps and regret estimates in R16 are unchanged.
Insert the mean bound into
\(Z_{[0,1]}+G\le7\cdot10^5E_C+12|a_h|^2\).
For \(e\le10^{-18}\) and \(\delta\le10^{-5}\), the absorption
coefficient is below .481, giving
\[
 Z_{[0,1]}+G\le1.35\cdot10^6 E_C+
            7\cdot10^{17}\exp(-.1/e^2)d^2 .
\]
Use the unchanged
\(d^2\le10^5e^{-2}G+2\cdot10^4e^{-2}R^{-2}E_O\) to
absorb the new \(G\) term. Here
\(7\cdot10^{22}e^{-2}\exp(-.1/e^2)<.001\).
The outer coefficient becomes at most
\(2\cdot10^{22}\exp(-1/(32e^2))\) by
\(e^{-2}\exp[-(.1-1/32)/e^2]\le1\).
The Gaussian comparison beyond one gives
\(Z_{(1,\infty)}\le7e^{-2}\exp(-1/(32e^2))G\le G\).
Consequently,
\[
 G+Z\le2.8\cdot10^6 E_C+4\cdot10^{22}\exp(-1/(32e^2))E_O.
\]

## Small exterior radius

In the range \(R\ge9,\ e\le10^{-18},\ eR\le1/100\), the interval constant in
(CT1) can be increased to \(6/25\). For a short interval of
length at most \(\sigma\), keep the whole interval in the product
density bound \(\exp(-1/2)/\sigma\).
For a longer interval containing zero, each conditional mean
\(\rho x\) for \(x\) in the interval belongs to it. Its conditional
probability is at least \(\Phi(1)-1/2\).
For a longer one-sided interval \([a,b]\), \(a\ge0\), if
\(a\sigma\ge1\) the initial length-\(\sigma\) block retains
Gaussian mass fraction at least \(1-\exp(-1)\).
The short-interval density bound gives coefficient
\(\exp(-1/2)(1-\exp(-1))^2>6/25\) on \(d^2/e\).
If \(a\sigma<1\), restrict the first endpoint to the first
ten units in \([a,b]\). This retains mass fraction at least
\(1-\exp(-10)\), since \(\phi(x+10)\le e^{-10}\phi(x)\) for
\(x\ge0\). The conditional standardized drift of such \(x\)
is at most \((1+10\sigma)/(1+\rho)<.503\).
If its conditional mean belongs to the interval, the previous
inside-mean bound applies. Otherwise it lies below the interval
and the probability of the interval is at least
\(\Phi(1.503)-\Phi(.503)\).
The product with the retained mass fraction exceeds \(6/25\).
Negative intervals follow by reflection.

The drift expectation in (CT3) on \(s\ge R\) is at least
\(.39eR\), since \(2\Phi(eR/(2a))-1\ge \phi(.005)eR\).
Retain the near and far pieces \(\mathcal B_{\rm near}\),
\(\mathcal B_{\rm far}\) separately in Cauchy–Schwarz.
With \(z=\mathcal B/(eV)\) and \(t=\mathcal B_{\rm near}/(eV)\)
this gives \(\sqrt t+(z-t)/2\ge.39R\), where \(0\le t\le z\).
If \(z<1\) the maximum is \(\sqrt z\), impossible for \(R\ge9\).
If \(z\ge1\) the maximum is \((z+1)/2\), so
\(z\ge.78R-1\ge6.02\). The diagonal bound in (QJ5)
is \(4eV/(\pi a)\le1.28eV\) for these noise lengths.
Consequently the binary deficit is at least
\(.005\mathcal B+.13eV\).

For compression, let \(u=-\log\lambda_1(R)\).
The formula in (CT10) and the logarithm inequality give
\[
 e^2R^2\left(\tfrac18-\frac1{4\rho R^2}\right)
 \le u\le\frac{e^2R^2}{8a^2}<\frac1{40000}.
\]
It follows from \(1-\exp(-u)\ge u(1-u/2)\) that
\(1-\lambda_1(R)\ge e^2R^2/9\).
Use the two averaged binary merges and weight \(1/50\) on
compression. The profile energy, \(e(V_0+V_1)\), sorting
and third-label energy, and \(e^2R^2 L_O\) retain coefficients
at least \(.00245,.0509,.98,1/450\), respectively.
Here the compression penalty is at most \(.64e(V_0+V_1)\),
and \(L_O\le2\sum L_H\) as in (QJ5).
For the mixed and reference errors the same (QJ5) bounds
give \(18000\exp(-R^2/(12\sigma^2))\le e\sigma/10000\).
This follows from \(\exp(-x)\le2/x^2\) for \(e\le10^{-18}\)
and \(R\ge9\). The cost on the \(e(V_0+V_1)\) coefficient
is at most \(1/4000\), and the sorting cost at most \(1/10000\).
Retain these exterior coefficients individually.

## Annular cutoff and the final budget

Take a smooth angle cutoff with
\(|\vartheta'|\le8/(5R)\). For example smooth a constant density
on a middle interval of length \(0.99R\) by a positive mollifier
supported in its remaining margin and normalize its integral
to \(\pi/2\). All annular estimates of R16 using \(|\vartheta'|\le2/R\)
remain valid. For the leading IMS term the squared coefficient
variation is now at most \((8/5)^2|s-t|^2/R^2\). The exact
conditional squared increment on the annulus is at most \(1.001e^2\).
The normal pair density is at most
\(1/(2\pi\cdot .9999e)\).
For the inner height the shifted tangential weights obey
\(\phi(r+p\cdot\tau)/\phi(r)\le1.0001\), and converting to
\(\nu\) costs \(1/\phi(0)\).
For the outer height,
\(|\Phi(u)-1/2|\ge.9999\phi(0)|u|\), by \(H\le10^{-15}\).
On the transition the two exterior merge profiles agree,
since the graph is binary. Charge the annular squared height
of the outer graph to \(V_{\rm merge}\), the sum of the two
outer squared profiles over all tubes. Using
\(g^2=(\chi g)^2+(\psi g)^2\), the quadratic cutoff therefore
costs at most
\[
                     \frac{1.03 E_C+2.6\,e V_{\rm merge}}{R^2}.
\]
Keeping this term separate from the other exterior energies
is needed at \(R=9\).

The remaining annular estimates of (R16) use the same local
bounds for \(R\ge9\). In the core near-diagonal comparison
\(2(12\pi+46/R^2)<80\), and the summed near energies still
satisfy \(160+48/R^2<161\) and \(18+72/R^2<19\).
The exterior-to-core balance estimate uses
\(840\gamma_1([R,\infty))\).
The separated-rectangle argument uses \(H\le R/80\),
so its separation remains \(R/20\).
Using \(\exp(-x)\le6/x^3\) for the tails, the stated
Taylor allowance in the core coefficient is below .0111,
and all other costs, aside from the explicit quadratic
cutoffs and the counted exterior absorptions, are below
\(10^{-6}\) in each energy coefficient.
The bounds use the worst cutoff \(R=9\) at fixed \(\delta R^4\). The core coefficient exceeds \(1/512\) using \(\rho/32\)
and the inner portion of the cutoff. The smallest exterior
coefficient is the regret reserve \(1/450\), which also
exceeds \(1/512\) after the remaining errors. This proves (R17).

If \(e\le10^{-19}\), the same anchored absorption gives
\(G+Z\le2\cdot10^6 E_C+2\cdot10^{22}\exp(-1/(32e^2))E_O\).
For this noise range we may increase the post-gauge
\(\delta\) to \(4\cdot10^{-17}(9/R)^4\) and \(H,\Lambda\)
to \(10^{-13}\). The core Taylor cost is then below \(.01575\).
The final core coefficient is greater than \(.00278\) and
the exterior coefficient is greater than \(.00222\),
so (R17) remains valid.

For local orientation, the jet estimate of (R16) on
a freely fitted radius-eleven noise window with area mismatch,
price and Gaussian-law tolerance \(10^{-21}\) each gives
\(\eta_{\rm jet}<4\cdot10^{-21}\).
The normal angular error is then below \(5.2\cdot10^{-18}\)
relative to that pose. This is a local fit target. The
alignment of the fitted axes and the exterior chart still
have to be verified uniformly for arbitrary maximizers.

[Directed scalar checks](check_three_cell_wide_chart.py)
