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

## Exact binary splitting for the relative tripod comparison

A binary graph has an exact disagreement formula with a diagonal
term and a positive rectangle integral. This controls the nonlinear
cost on each pure arm. The terms involving the other two arms are
localized to the junction by Gaussian separation. The same
decomposition controls the price through the translation derivative.

Let \(1/2\le\rho<1\), \(e=\sqrt{2(1-\rho)}\), \(\sigma^2=1-\rho^2\),
and \(a^2=(1+\rho)/2\). Write \(p_\rho\) for the joint density of a
pair of correlated standard scalar Gaussians and \(K_\rho\) for the
corresponding joint planar density. Normalize
\(\mathcal D_\rho(g)=\langle g,(I-T_\rho)g\rangle_{\gamma_1}\).
The reference \(T\) is the central planar tripod. Use the signed-strip
chart of [(R1)](THREE_CELL_NEAR_ONE_EXACT.md#relative-taylor-remainder-for-a-clipped-moving-tripod),
with translated apex \(p\) and ray graphs
\(p+r\tau_k+h_k(r)n_k\), \(r\ge0\). Assume \(h_k(0)=0\),
\(\operatorname{Lip}(h_k)\le L\le 1/10\), and \(h_k\) is constant
for \(r\ge R\). The three \(\tau_k\) are the outward rays and the
normals \(n_k\) are cyclic. Put \(H=\max_k\|h_k\|_\infty\), assume
\(H,|p|\le1/10\), and suppose \(R\ge1,\ eR\le1,\ |p|R\le1\).
Extend each \(h_k\) by zero to \(r<0\).

### The exact graph identity

Set
\[
 F_\rho(b,c)=\Phi(b)+\Phi(c)-2\Phi_\rho(b,c),
 \qquad G_\rho(b)=F_\rho(b,b).
\]
For the binary graph of height \(g(s)\) over the tangential coordinate,
\[
 N_\rho(\{t<g(s)\})-N_\rho(\{t<0\})
 =\int [G_\rho(g(s))-G_\rho(0)]d\gamma_1(s)
 +\iint p_\rho(s,t)\int_{I(s,t)^2}p_\rho(u,v)\,du\,dv\,ds\,dt,
\]
where \(I(s,t)\) is the unoriented interval between \(g(s)\) and \(g(t)\). Indeed the mixed derivative of \(F_\rho\) is \(-2p_\rho(b,c)\), and \(F_\rho(b,c)=F_\rho(c,b)\). Integrating it over \([b,c]^2\) gives
\(F_\rho(b,c)-(G_\rho(b)+G_\rho(c))/2=\int_{[b,c]^2}p_\rho\).
The marginal integral then gives the first term. Also
\[
 G_\rho'(b)=-4\phi(b)\big[\Phi((1-\rho)b/\sigma)-1/2\big].
\]
The bound \(|\Phi(u)-1/2|\le\phi(0)|u|\) gives
\(G_\rho(b)-G_\rho(0)\ge -\phi(0)^2e^2 b^2/\sigma\).
This is its quadratic term at zero. The difference of the quartic remainders between \(b+c\) and \(b\) is bounded by \(C e (|b|+|c|)^2(|b|\,|c|+c^2)\) for \(|b|+|c|\le1\). This follows by the same derivative formula, \(|e^{-x^2/2}-1|\le x^2/2\), and \((1-\rho)/\sigma\le e\).

In the centered case \(g=h^0\), let
\[
 \eta=\frac{\exp[-H^2/(1+\rho)-(8/9)e^2L^2R^2]}{(1+2L^2)^{3/2}} .
\]
Then the second displayed term in the graph identity is at least \(2p_\rho(0,0)\eta\mathcal D_\rho(h^0)\). For \(u,v\in I(s,t)\), the normal density is at least \(p_\rho(0,0)\exp[-H^2/(1+\rho)-L^2(s-t)^2/(2e^2)]\). Set \(\rho'=1-(1-\rho)/(1+2L^2)\). Wherever \(h^0(s)\ne h^0(t)\), \((s+t)^2\le8R^2+2(s-t)^2\) since one variable has norm at most \(R\) or the signs differ. The coefficient by which the midpoint exponent increases when comparing \(p_\rho\) to \(p_{\rho'}\) is
\((\rho'-\rho)/(4(1+\rho)(1+\rho'))\le e^2L^2/9\).
This is absorbed using the displayed inequality and the increased difference exponent in \(p_{\rho'}\), because \(2e^2/9\le1/(2e^2)\). The ratio of normalization factors is at least \((1+2L^2)^{-1/2}\). On each Hermite degree \(j\ge1\),
\((1-(\rho')^j)/(1-\rho^j)\ge1/(1+2L^2)\).
Integration gives the assertion.

For a shifted graph \(g(s)=p_n+h^0(s-p_\tau)\), compare against the constant graph \(p_n\). The same proof, after shifting tangential variables, gives
\[
 N_\rho(g)-N_\rho(p_n)
 \ge \mathcal B_2(h,p_n)
 -C\epsilon\, e^{-1}\mathcal D_\rho(h^0)
 -C\epsilon\,e(\|h^0\|_{\gamma_1}^2+|p|^2),
\]
where
\[
 \epsilon=(|p|+H)^2+|p|(R+e)+L^2(1+e^2 R^2),
 \qquad
 \mathcal B_2(h,p_n)=2p_\rho(0,0)\mathcal D_\rho(h^0)
 -\frac{\phi(0)^2e^2}{\sigma}\int_{0}^{\infty}
            [h^2+2p_n h]\,d\gamma_1 .
\]
Here the extra tangential factor is
\(\exp[-(p_\tau(s+t)+p_\tau^2)/(1+\rho)]\).
On differing heights, use \(|s+t|\le2R+|s-t|\), then
\[
 |p_\tau||s-t|\le \frac{|p|e}{2}(1+(s-t)^2/e^2).
\]
In the preceding kernel argument choose instead \(\rho'=1-(1-\rho)/(1+2L^2+2|p|e)\). Now the midpoint exponent change is bounded by \(e^2(L^2+|p|e)/9\) and the difference exponent absorbs it in the same way. The extra midpoint constant \(e^3 |p|R^2\) is \(O(|p|R)\) when \(eR\le1\), as in (R17). For the diagonal term use the derivative estimate above and compare shifted tangential marginal to the original. The factor \(|\phi(s+p_\tau)-\phi(s)|\) is bounded by \(C |p|(1+|s|)\exp(|p||s|)\phi(s)\). Integrating against \(|h|^2+|p||h|\) on \([0,R]\) costs \(C|p|(1+R)(\|h\|_{\gamma_1}^2+|p|^2)\). On \([R,\infty)\) the height is constant, and the same comparison follows from the Gaussian tail quotient, bounded by \(C|p|(1+R)\) when \(|p|R\le1\). This proves the claimed variant with \(\epsilon+|p|\) in place of \(\epsilon\), even at \(R<1\). Throughout one may assume \(R\ge1\).

### Splitting into rays

Let \(U\) have the stated graph chart globally. Use \(T_p=p+T\) as intermediate reference. In ray coordinates relative to \(p\), write \(f_k=1_{\{t<h_k^0(r)\}}-1_{\{t<0\}}\), and \(v_k=e_{i(k)}-e_{j(k)}\) with \(i(k)\) on the negative normal side. The support of \(f_k\) is a signed strip between normals \(0\) and \(h_k(r)\), with \(r>0\). The supports are disjoint, since \(|h_k(r)|\le Lr\) and the angle between rays is \(120^\circ\). Therefore \(1_U-1_{T_p}=\sum_k v_k f_k\). Let \(d_k^p\) be the contrast of the two flat halfspaces through \(p\) minus the contrast of the two corresponding cells of \(T_p\). It is \(\pm1\) on the spectator wedge and zero elsewhere. The wedge is in \(r\le0\), and \(d_k^p\) is odd under reflection in the full pair line. The exact feature expansion gives
\[
 \begin{split}
 N_\rho(U)-N_\rho(T)
 ={}&N_\rho(T_p)-N_\rho(T)+\sum_k[N_\rho(g_k)-N_\rho(p\cdot n_k)]\\
 &+2\sum_k\langle f_k,T_\rho d_k^p\rangle_{\gamma_2}
 -\sum_{k\ne j}\langle v_k,v_j\rangle
                 \langle f_k,T_\rho f_j\rangle_{\gamma_2}.
 \end{split}
\]
The last sum is ordered. This uses the exact stability expansion in the signed transfer \(1_U-1_{T_p}\), and cancellation of the self-ray term with the binary graph identity.

Use \(Z=e^{-1}\sum_k\int_0^\infty e^{-r^2/(50000e^2)}h_k(r)^2\,dr\)
as in (R16), and write \(G=e(|p|^2+\sum_k\|h_k^0\|_{\gamma_1}^2)\).
The squared norms of the positive-ray heights differ from the
normalizations in (R16) by the fixed factor \(\phi(0)\). The spectator score in the local coordinates is
\[
 D_p(r,t)=D_0\left(r-\frac{1-\rho}{\rho}p_\tau,\ t-\frac{1-\rho}{\rho}p_n\right),
 \qquad
 D_0=T_\rho d_k^0 .
\]
For \(r\ge0\), \(|p|\le1/10\), and up to third order, every normal derivative of \(D_0\) at the displayed shifted radial coordinate is bounded by \(C_j e^{-j}\exp(-c r^2/e^2)\). This follows from the conditional Gaussian derivative formula. The event that the spectator is possible requires the independent tangential innovation to be at most \(-\rho r/\sigma+(1-\rho)p_\tau/\sigma\). Mixed radial and normal derivatives have the same type of bound at
the sum of their orders, by Cauchy–Schwarz against the Gaussian tail
in the tangential innovation. The threshold of this innovation in
absolute value is bounded below by
\((r/(2e)-1/10)_+\) whenever the bound is positive. Its squared value
is at least \(r^2/(8e^2)-1/100\), so the exponent \(1/32\) is
available before absorbing polynomial factors. This leaves ample
room for the weight in \(Z\). Since \(D_0(\cdot,0)=\partial_{tt}D_0(\cdot,0)=0\), subtracting
\(\partial_tD_0(r,0)[t-(1-\rho)p_n/\rho]\) costs at most
\[
 C e^{-c r^2/e^2}\left[
 |p|(|t|+e^2|p|)+e^{-3}(|t|+e^2|p|)^3
 \right].
\]
Integrate this for the oriented strip \(0<t<h(r)\), allowing negative heights, using \(|h(r)|\le Lr\). Terms \(|p|h^2\) and \(e^{-3}h^4\) cost \(C(e|p|+L^2)Z\). Terms linear in \(|h|\) are bounded by Cauchy–Schwarz, using \(\int \exp(-c r^2/e^2)|h|\,dr\le Ce Z^{1/2}\), and charged to \(Z+G\). Replacing \(\phi(r+p_\tau)\phi(t+p_n)\) in the linear score term by \(\phi(r)\phi(0)\) costs an additional \(C[(|p|+H)^2+e|p|](Z+G)\), by the Gaussian density formula and the same localization. Thus the spectator term is its quadratic part up to \(C[(|p|+H)^2+e|p|+L^2](Z+G)\). At \(p=0\) its error is \(CL^2Z\).

For different rays, \(|r\tau_k-s\tau_j|^2\ge r^2+s^2\). On the two signed strips the length of the difference stays at least \((1-\sqrt2L)(r^2+s^2)^{1/2}\). Interpolating from the two reference rays to the two shifted strip points, the absolute kernel difference is bounded by
\[
 C e^{-2}(L+|p|^2+e|p|)\exp[-c(r^2+s^2)/e^2].
\]
Indeed the difference exponent only sees the strip displacements. The midpoint exponent additionally sees \(p\), and its resulting polynomial factor is controlled by \(|p|^2+e|p|+L\) after using part of the Gaussian separation. Integrate over the two normal coordinates and apply the same weighted Cauchy–Schwarz bound. The cross-terms therefore differ from their quadratic parts by at most \(C(L+|p|^2+e|p|)Z\).

For the translation contribution \(N_\rho(T_p)-N_\rho(T)\), translating both endpoints changes only the independent midpoint density, never the displacement density. Its derivative at \(p=0\) vanishes by the tripod rotations. For fixed displacement \(ez\), differing reference labels confine the midpoint to the union of three strips of widths at most \(e|z|\). Integrating the midpoint third derivative by Gaussian domination therefore costs \(Ce|p|^3\). All quadratic terms in the decomposition sum to \(\rho\mathfrak q_\rho(h+p\cdot n)\), either by differentiation of the displayed formula or the existing smooth-approximation argument for (R1).

It follows that for \(R\ge1,\ eR\le1,\ |p|R\le1\), the nonlinear core relative lower bound holds with an absolute constant:
\[
 N_\rho(U)-N_\rho(T)
 \ge \rho\mathfrak q_\rho(h+p\cdot n)
 -C\left[
   \epsilon e^{-1}\sum_k\mathcal D_\rho(h_k^0)
   +(\epsilon+|p|)G
   +(\epsilon+L)Z\right].                                      \tag{R18}
\]
The pure binary term has quadratic errors in height and slope when \(p=0\). A term linear in the slope remains in the localized junction error. The radius now enters through \(\epsilon\), through the product \(|p|R\) and the bounded factor \(1+e^2 R^2\).

### Prices from the midpoint derivative

For a balanced stationary partition \(A\), use prices \(\beta_i\)
in the functional \(S_\rho-2\sum_i\beta_i\gamma_2(A_i)\) and
normalize \(\sum_i\beta_i=0\). Put
\(\mathbf C v=(\int_{A_i}x\cdot v\,d\gamma_2)_i\).
The translation mass derivative is \(-\mathbf C v\). The
independent Gaussian midpoint and displacement therefore give
\[
 2\beta\cdot\mathbf C v
 =\left.\frac{d}{d\lambda}N_\rho(A+\lambda v)\right|_{\lambda=0}
 =-a^{-2}\iint(q_A-q_T)(x,y)\,v\cdot\frac{x+y}{2}\,
        d\Gamma_\rho(x,y).                                     \tag{R19}
\]
The term for the reference is zero by its rotational symmetry.
Here \(\Gamma_\rho\) denotes the joint planar Gaussian law.
To use the stationarity equation for this noncompact vector field,
multiply \(v\) by smooth cutoffs on balls increasing to the plane.
The first variations converge by Gaussian domination, since the
vector fields and their derivatives are uniformly bounded and the
derivative of the fixed-\(\rho\) joint Gaussian is polynomial
times the density.

For a fitted chart \(U\), the absolute translation derivative is at most
\[
 C\left[e|p|+(e+L)\sum_k\|h_k^0\|_{\gamma_1}\right].
\]
In each exact binary term the diagonal contributions use
\(G_\rho'\) and \(G_\rho''\), which are respectively \(O(e|b|)\)
and \(O(e)\) at the small chart heights. A tangential
derivative of its positive interaction integral inserts
\(-(s+t+2p_\tau)/(1+\rho)\) after shifting the coordinates.
A normal derivative moves the whole rectangle, inserting
\(-(u+v+2p_n)/(1+\rho)\) in its density when \(u,v\) range
over the unshifted rectangle. Bound the rectangular density
by \(p_\rho(0,0)\le C/e\). Use one factor
\(|h^0(s)-h^0(t)|\le L|s-t|\), and bound the other by
\(|h^0(s)|+|h^0(t)|\). Cauchy–Schwarz against the tangential
Gaussian law gives the claimed \(CL\|h_k^0\|_{\gamma_1}\) bound,
since the centered tangential midpoint has bounded second
moment and is independent of the difference, whose second
moment is \(e^2\). The shifted \(L^2\) norms are bounded by the
unshifted ones using \(|p|R\le1\) and constancy on the tails.

For the spectator term the price derivative of \(D_p\) costs
\(Ce\exp(-c r^2/e^2)\), since \((1-\rho)/\rho\) multiplies the
conditional score derivative. Keep the shifted tangential
Gaussian density in integrating against \(|h|\). For the
density derivative use
\(|D_p(r,t)|\le Ce^{-1}(|t|+e^2|p|)\exp(-c r^2/e^2)\)
and \(|h(r)|\le Lr\); the density contributes an additional
factor \(C(r+|p|)\). Both costs are within
\(C(e+L)\|h^0\|_{\gamma_1}\) by Gaussian Cauchy–Schwarz.

For the derivative of a cross-strip term, insert the
midpoint and retain the first endpoint's marginal Gaussian
density. The conditional kernel has bound
\(Ce^{-2}\exp(-c(r^2+s^2)/e^2)\) because
\[
 |s\tau_j-\rho r\tau_k|^2\ge s^2+\rho^2r^2
\]
on distinct rays. The normal perturbations cost at most
\(\sqrt2 L(s^2+\rho^2r^2)^{1/2}\) in this distance, and the
shift \((1-\rho)p\) costs only an absolute factor in the
Gaussian bound. The midpoint insertion costs \(C(e+|p|)\)
after using part of this exponential. Integrate with
\(|h_j(s)|\le Ls\) on the other ray and use Cauchy–Schwarz
with the retained marginal density on the first. The result
is at most \(CL(e+|p|)\sqrt e\|h_k^0\|_{\gamma_1}\).
The reference translation derivative is \(O(e|p|)\) by the
midpoint-strip argument. This proves the chart derivative bound.

For \(A\) and a clipped core \(U\) of (R7), the difference
between their translation derivatives has absolute value at most
\[
 C\int_{\{A\ne U\}}(1+|x|)\,d\gamma_2(x).
\]
A disagreement pair can change only when an endpoint lies in this set. The conditional Gaussian first moment has linear growth, which gives the claim. In the actual clipping setup this error can be charged to \(E_O\). In the transition annulus, each \(A\)-to-\(U\) strip has length \((1-\chi)|g|\le\psi |g|\), and since \(|g|\le1/10\) its normal Gaussian mass is at most twice that of the corresponding \(O\)-to-\(T\) strip. Beyond the transition the two defect sets coincide. The tubes satisfy \(|x|\le C(1+r)\) for \(r\ge R\). For a normal fiber set of Gaussian mass \(m(r)\) on which \(O\ne T\), the simplex score margin bound of (P14) gives regret at least \(c\,m(r)^2\) after integrating in the normal coordinate. Indeed
\(\min(|t|/\sigma,1)\ge\min(|t|,1)\), and a sublevel set \(\{|t|\le u\}\) has mass at most \(2\phi(0)u\) for \(0\le u<1\). Integrate its complementary mass over, for instance, \(0\le u\le m(r)/2\). The score kernel bound applies to each changed label including the spectator, because (P14) bounds the gap between the winning label and the largest of the other scores. Weighted Cauchy–Schwarz now gives the exterior estimate
\[
 \left(\int_{\{A\ne U\}}(1+|x|)\,d\gamma_2(x)\right)^2
 \le C\left(\int_R^\infty(1+r)^2\,d\gamma_1(r)\right)L_O .
\]
If \(E_O\) is defined as in (R7), this contributes at most
\(C R^{-2}\int_R^\infty(1+r)^2d\gamma_1(r)\,E_O\) to \(e^2|\beta|^2\).

Finally the centroid map of the central tripod has both singular values equal to \(3/(4\sqrt\pi)\), by directly integrating its sector centroids. If \(d=\gamma_2\{A\ne T\}\), its translation mass derivative differs from that map by at most \(\sqrt{2d}\) in operator norm. For every unit \(v\), use
\[
 \left|\int (1_A-1_T)(x\cdot v)\,d\gamma_2\right|
 \le\sqrt{\int|1_A-1_T|^2d\gamma_2}\sqrt{\int(x\cdot v)^2d\gamma_2}
 =\sqrt{2d}.
\]
Thus the condition \(d\le10^{-8}\) in the existing chart theorem is ample for the pressure identity. In combination, at a balanced stationary comparison with the clipped chart and \(G=e(|p|^2+\sum\|h_k\|_{\gamma_1}^2)\),
\[
 e^2|\beta|^2
 \le C\bigl[e(e^2+L^2)G
 +R^{-2}\Big(\int_R^\infty(1+r)^2d\gamma_1(r)\Big)E_O\bigr].
                                                               \tag{R20}
\]
The next estimate combines (R18) and (R20) with the triple-tie
mean bound for the relative comparison.

## Pressure-based anchoring of the junction

Assume the balanced stationary fitted chart and its clipping in (R7), with
\(R\ge9\), \(eR\le1/100\), \(e\le1/100\), and
\(\gamma_2(A\ne T)\le10^{-8}\) in the chosen gauge. Denote the clipped
core by \(U\). Write \(L=\max_k\operatorname{Lip}(h_{C,k})\) and
\(\delta=\max(L,|p|)\). Assume the chart heights are at most \(1/10\),
including the annular graph heights, with \(\delta\le1/100\) and
\(|p|(3R)\le1\). Use
\[
 G=e(|p|^2+\|h_C\|_\nu^2),\quad
 Z=e^{-1}\sum_k\int_0^\infty e^{-r^2/(16e^2)}h_{C,k}(r)^2\,dr,\quad
 \tau_R=R^{-2}\int_R^\infty(1+r)^2\,d\gamma_1(r).
\]
Here \(\nu(dr)=\phi(0)\,d\gamma_1(r)\) on the positive half-line and
\(Z_0\) denotes the contribution from \([0,1]\).

In this range (R18) holds with this \(Z\) and the constant-tail
radius \(3R\). In its spectator estimate the tangential innovation
threshold is at least \((.99r/e-.01)_+\). Gaussian Cauchy–Schwarz
for each derivative of order at most three gives a factor bounded by
a constant times \(\exp(-r^2/(10e^2))\). In the cross-strip estimate
the squared distance in noise units is at least
\((1-\sqrt2/10)^2(r^2+s^2)/e^2\). The derivatives of the midpoint
and displacement factors leave the same \(1/10\) coefficient in each
radial square after polynomial factors are absorbed. These exponents
suffice for all the weighted strip integrals with \(Z\), including
terms linear in \(|h_C|\) by Cauchy–Schwarz.

In this normalization an explicit form of (R20) is
\[
 e^2|\beta|^2\le10^6\left[e(e^2+L^2)G+\tau_R E_O\right].
                                                               \tag{R21}
\]
To see this, first bound the translation derivative of \(U\) in
the exact ray splitting. Shifted positive-ray \(L^2(\gamma_1)\)
norms of \(h_C\) are at most twice their unshifted values.
On \([0,3R]\) the Gaussian density ratio is at most \(\exp(1)\).
Past \(3R\) the height is constant, and the shifted tail ratio is
less than four by integrating
\(\phi(x)/\overline\Phi(x)\le x+1\) for \(x\ge1\).
In a binary term, \(|G_\rho''(b)|\le e\) for \(|b|\le1/5\)
follows by differentiating
\(G_\rho'(b)=2\phi(b)[1-2\Phi((1-\rho)b/\sigma)]\).
The diagonal term costs at most \(3e\|h_C^0\|_{\gamma_1}\)
per ray. In the rectangle term the joint normal density is at
most \(1/(5e)\). Its translation derivative in conjunction with
tangential translation inserts a multiplier bounded by
\(2|m'|+1\), where \(m'\) is the centered tangential midpoint.
Use one height increment bounded by \(L|s-t|\), the other by
\(|h_C^0(s)|+|h_C^0(t)|\), and midpoint–difference independence.
The square mean of \((2|m'|+1)|s-t|\) is at most \(9e^2\).
The combined diagonal and rectangle estimates give
\(4(e+L)\|h_C^0\|_{\gamma_1}\) per ray.

For the spectator term, put \(E_r=\exp(-r^2/(10e^2))\).
The first derivative conditional formula gives
\[
 |D_p(r,t)|\le 2e^{-1}(|t|+e^2|p|)E_r,\qquad
 |\partial_p D_p(r,t)|\le 2e E_r.
\]
The translated marginal derivative inserts a multiplier of magnitude
at most \(r+1/5\). On the strip, \(|t|\le Lr\) and
\((r+1/5)(Lr/e+e|p|)E_r\le2L+e\), by maximizing the
linear and quadratic polynomials against \(E_r\).
Integrating the two derivative contributions, including the factor
two in the ray splitting, costs at most
\(40(e+L)\|h_C^0\|_{\gamma_1}\) per ray.
For a cross term the conditional kernel is bounded by
\((5e^2)^{-1}\exp(-(r^2+s^2)/(4e^2))\).
Indeed the unperturbed conditional displacement has length at
least \(\sqrt{s^2+\rho^2r^2}\), the two graph increments cost
at most \(\sqrt2/10\) times this length, and the common shift
costs at most \((1-\rho)|p|\).
The midpoint derivative inserts at most \(4(r+s+|p|)\).
Retain half the separation exponent and use
\[
 \sup_{r,s\ge0}(r+s)e^{-(r^2+s^2)/(8e^2)}\le2e,\qquad
 \int_0^\infty Ls e^{-s^2/(8e^2)}\,ds=4e^2L.
\]
For each first ray there are two ordered cross terms. Summed
over the first rays their cost is at most
\(8L\sum_k\|h_{C,k}^0\|_{\gamma_1}\).

For the translated reference \(T_p\), differing reference labels
restrict the midpoint for a fixed displacement \(ez\) to three
strips, each of width at most \(e|z|\). The directional second
derivative of the translated midpoint density is bounded by
\(2(1+|w+p|^2)\phi_{a,2}(w+p)\). Its integral on a full line
parallel to a strip is at most three. The first derivative
vanishes at \(p=0\) by rotation, so the reference translation
derivative has norm at most \(13e|p|\).
Combining the chart estimates gives an upper bound
\(20e|p|+64(e+L)\sum_k\|h_{C,k}^0\|_{\gamma_1}\).
Its square is bounded by \(80000(e^2+L^2)G/e\), using
\(\sum_k\|h_{C,k}^0\|_{\gamma_1}\le3\|h_C\|_\nu\).

For the exterior part, the conditional first moment of the
midpoint and the two endpoint orders in (R19) bound the
translation derivative difference by
\(3\int_{\{A\ne U\}}(1+|x|)\,d\gamma_2(x)\).
The normal mismatch mass between \(A\) and \(U\) is at most
\(2m(r)\) on a tube fiber, with \(m(r)\) the normal Gaussian
mass of \(O\ne T\) there. Also \(|x|\le2r\) on these fibers.
The reflection argument in the proof of (P14) gives the margin
\(\min(|t|/\sigma,1)/100\) in the tube. For an explicit constant,
restrict the innovation to the ball of radius \(1/3\) about the
unit sector bisector. Its Gaussian mass is at least
\(\exp(-8/9)/18\) and its inward normal component to either
sector line is larger than \(1/2\). Its contribution is at least
\((1-e^{-.99})\exp(-8/9)/18>1/100\) times the indicated
truncated distance. The distance to the alternative pair line,
when the competing label is the spectator, is no smaller than
\(|t|\) in these tubes. The normal Gaussian mass at depth less
than \(m(r)/(4\phi(0))\) is at most \(m(r)/2\).
Thus \(L_O\ge\sum_k\int m(r)^2\,d\gamma_1(r)/320\).
Cauchy–Schwarz now bounds the squared exterior derivative error
by \(138240\int_R^\infty(1+r)^2\,d\gamma_1(r)\,L_O\).
The translation mass derivative has smallest singular value above
\(2/5\) by (R19) and the coarse distance assumption.
Squaring the sum of the core and exterior derivatives, and using
\(e^2R^2L_O\le E_O\), proves (R21).

The triple-tie argument and the narrow-weight chain preceding
(R17), before the old pressure estimate, give
\[
 \begin{split}
 G+Z_0&\le7\cdot10^5 E_C+12|a_h|^2,\\
 |a_h|^2&\le100e^2|\beta|^2+100e^3 G
   +3200(\delta^4+e^2\delta^2)Z_0
   +600e^{-2}\exp(-2/(3e^2))d^2,
 \end{split}
\]
where \(d=\gamma_2(A\ne T_p)\). The chain only needs cells
of length at least \(.99e\) and the stated two-point kernel and
Gaussian density bounds on \([0,1]\), which hold for \(e\le1/100\).
In the triple-tie estimate the normalized mean has mass
normalizer at least \(.49\), and the ratio of the two conditional
Gaussian densities on the local strip differs from one by at most
\(4(|p|r+\delta^2(r/e)^2+e^2|p|^2)\).
For \(|x-p|\ge1\), the conditional density at \(p\) relative to
the Gaussian marginal is bounded by
\(2e^{-2}\exp(-1/(3e^2))\). The two estimates therefore apply
in the present range.

The mismatch in this score tail satisfies
\[
 d^2\le 3G/e+7680E_O/(eR)^2 .
\]
For \(U\) against \(T_p\), integrate the signed-strip lengths
against \(\phi(0)\phi(r+p\cdot\tau_k)\). Cauchy–Schwarz with
\(\int_{\mathbb R}\phi(r+b)^2/\phi(r)\,dr=\exp(b^2)\) bounds
the squared mismatch by \(3\phi(0)\exp(|p|^2)\|h_C\|_\nu^2\).
For \(A\) against \(U\) the mismatch is at most twice that of
\(O\) against \(T\). The union of the three supporting-line
strips of depth at most \(u\) has mass at most \(6\phi(0)u\).
Choosing \(u=\gamma_2(O\ne T)/(12\phi(0))\) in the same margin
bound yields \(\gamma_2(O\ne T)^2\le960L_O\). Squaring the
triangle inequality gives the displayed bound.

Define
\[
\begin{split}
 A_0={}&\max\left\{1200[10^6e(e^2+L^2)+e^3]
    +21600 e^{-3}\exp(-2/(3e^2)),\
        38400(\delta^4+e^2\delta^2)\right\},\\
 B_0={}&1200\cdot10^6\tau_R
       +55296000 e^{-4} R^{-2}\exp(-2/(3e^2)),\\
 C_0={}&7e^{-2}\exp(-1/(32e^2)).
\end{split}
\]
If \(A_0<1\), insertion and the Gaussian weight comparison on
\([1,\infty)\) give
\[
              G+Z\le
      \frac{1+C_0}{1-A_0}(7\cdot10^5 E_C+B_0 E_O).
                                                               \tag{R22}
\]
In particular, \(e\le1/2000\) and \(\delta\le10^{-4}\), under the
other hypotheses above, yield
\[
                  G+Z\le 8.4\cdot10^5 E_C+3\cdot10^{-10}E_O .
\]
For these estimates, \(A_0<.157\) and
\(\tau_R\le \tau_9<1.5\cdot10^{-19}\), by the Gaussian tail
bound \(\overline\Phi(R)\le\phi(R)/R\). The remaining exponential
terms are bounded using \(\exp(-x)\le 720/x^6\).

Using the row conversion (R4), the nonlinear core cost in (R18)
is at most \(C[5\epsilon E_C+(6\epsilon+\max(|p|,L))(G+Z)]\).
Equation (R22) inserts this cost directly in the core and exterior
reserves. The pressure term in the denominator is now of order
\(e^3+eL^2\). The bound at \(e=1/2000\) concerns this anchoring
step. The enlarged noise range still requires quantitative final
comparison bounds and uniform entry into the fitted chart.
