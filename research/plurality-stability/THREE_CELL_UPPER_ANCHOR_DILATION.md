# Upper anchors and a common angular loss for the dilation test

Let \(f=1_A\) be an ordinary balanced planar maximizing three-partition at \(r\in[.90,.91]\) which ties the simplex \(T\). Assume \(S_q(A)\le S_q(T)\) for every \(q>r\), as at a hypothetical rightmost contact. With the cyclic projection \(P\), set \(F=Pf,\ H=f-F\), and \(B=S_r(H)=b^2\). The partition must be the simplex whenever
\[
                            b\le 2.18\cdot10^{-6}.               \tag{UA1}
\]
The condition needs no measured spectrum, volume prices or graph information. It uses upper anchors conditional on the rightmost-contact hypothesis. At a single fixed rate, only the upper bound at \(q=(129/125)r\) is needed. The established optimality intervals are unaffected.

## Identical angular loss at two rates

Use the positive measure \(\mu_r\) of (PD4) from angular integration by parts. The disintegration of the Gaussian pair law has independent standard planar midpoint and displacement vectors
\[
 Z=\frac{X+Y'}{\sqrt{2(1+r)}},\qquad V=\frac{X-Y'}{\sqrt{2(1-r)}}.
\]
Write \(x=|Z|^2/2,\ y=|V|^2/2\) and put \(d_r=1-r^2\). The marginal density bound from (PD4) and contact give
\[
 \mu_r(1)=B,\qquad d\mu_r(x,y)\le
              \frac{4r}{1+r}y e^{-x-y}\,dx\,dy.
\]
For \(0<q<1\) set
\[
 K_{r,q}=\frac qr\left(\frac{d_r}{1-q^2}\right)^2,\qquad
 A_{r,q}=\frac{q-r}{1+q},\qquad D_{r,q}=\frac{q-r}{1-q}.
\]
The same measure gives the exact comparison
\[
 S_q(T)-S_q(F)=K_{r,q}\int e^{A_{r,q}x-D_{r,q}y}\,d\mu_r.          \tag{UA2}
\]
Indeed the cumulative angular deficit \(\Delta_{|X|,|Y'|}(c)\) depends only on the partitions. At either rate the remaining kernel factor in its integral is the derivative with respect to \(c\) of the physical pair density. The ratio of pair densities is \(d_r/(1-q^2)\) times the displayed exponential. Differentiation in \(c\) multiplies the ratio by \(q d_r/[r(1-q^2)]\). The endpoints with a zero radius have zero pair mass. [Definition of the positive angular measure](THREE_CELL_DILATION_PAIR_DISPLACEMENT.md)

The \(P\) decomposition is orthogonal at every rate. Thus \(S_q(H)\le K_{r,q}\int e^{A_{r,q}x-D_{r,q}y}\,d\mu_r\) at each upper anchor. This formula applies at a lower anchor whenever simplex optimality is separately known there, since \(A\) is balanced.

Here is an explicit consequence for the original Hermite moment \(Y=\sum_{n\ge1} n^2r^nW_n(H)\). Suppose \(q>r\), and put \(A=A_{r,q}, D=D_{r,q}\) and \(c_{\rm eff}=r(1-q)^2/(1+r)\). For \(0<B\le c_{\rm eff}\), optimizing the exponential against the density cap gives
\[
 \frac{S_q(H)}B\le\frac{K_{r,q}}{1-A}
                              \left(\frac{c_{\rm eff}}B\right)^A.   \tag{UA3}
\]
The maximizer of the density-cap problem places its mass on \(A x-Dy\ge z\). Indeed subtract its saturated density from that of any competitor and compare the weight with \(e^z\). For \(z\ge0\), integrating this half-plane against the cap gives mass \(c_{\rm eff} e^{-z/A}\), since \(A/(A+D)=(1-q)/2\). The weighted integral on the same half-plane is \(c_{\rm eff}e^{-(1-A)z/A}/(1-A)\). This proves (UA3). A direct spectral conversion is
\[
 Y\le \frac{4e^{-2}}{\log^2(q/r)}S_q(H),
\]
by maximizing \(t^2(q/r)^{-t}\) over \(t\ge0\). For each fixed \(r\), take \(q-r=2(1+r)/\log(1/B)\) when \(B\) is sufficiently small. Then \(q<1\), \(K_{r,q}\to1\), \(A\log(c_{\rm eff}/B)\to 2\), and \(\log(q/r)\log(1/B)\to2(1+r)/r\). Thus the limit superior of \(Y/[B\log^2(1/B)]\) from this upper bound is at most \(r^2/(1+r)^2\).

## One constraint for the two dilation terms

The directed comparison keeps the two dilation terms in the same \(\mu_r\) integral. Put \(c_d=2+.90+1/.90\), and choose \(\lambda=129/125\), \(q=\lambda r\), \(\alpha=-680,\ \eta=660\). The integer inequality
\[
                             n^2\le\alpha+\eta\lambda^n,\qquad n\ge1,
\]
is checked through \(110\). Afterwards both \(\alpha/n^2\) and \(\lambda^n/n^2\) are increasing, using \(110\log\lambda>2\). Hermite positivity and (CDE6) give \(\mathscr D_r(H)\le c_dY\le c_d(\alpha B+\eta S_q(H))\). The expression in the last parentheses is nonnegative by the integer inequality. The upper anchor at \(q\) and (UA2) preserve the inequality.

In the notation of (PD6) one has \(\mathscr D_r(F)=-\int A_r\,d\mu_r\). To avoid confusing that polynomial with the exponential coefficient \(A_{r,q}\), write the following polynomial upper bound on \(-A_r\):
\[
 U_r(x,y)=3-L_+x-L_-y+r(y^2-x^2)+\frac{4r^2}{d_r}xy,\qquad
 L_\pm=\frac{1+5r^2\mp5r}{1\mp r}.
\]
This follows from the exact formula before (PD6) by \((Z\cdot V)^2\le4xy\). Hence the full dilation scalar at the actual partition satisfies
\[
 \mathcal A_b=\mathscr D_r(F)+\mathscr D_r(H)
 \le\int\left[U_r(x,y)+c_d\alpha+
       c_d\eta K_{r,q}e^{A_{r,q}x-D_{r,q}y}\right]d\mu_r.           \tag{UA4}
\]
The polynomial and exponential terms favor different fractional displacement \(p=y/(x+y)\). Set \(\xi=x+y\) and \(p_0=1/25\). At \(p\le p_0\) the quadratic coefficient of \(U_r\) on the ray is nonpositive. Indeed
\[
 \frac{\operatorname{coeff}_{\xi^2}U_r}{r}
 =2p-1+\frac{4r}{d_r}p(1-p)
 \le 2p_0-1+\frac{4\cdot .91}{d_{.91}}p_0(1-p_0)<0 .
\]
The linear coefficient is negative, so \(U_r\) decreases along these rays. At \(p\ge p_0\), the exponential in (UA4) is nonincreasing along rays, because \(p_0>(1-\lambda\cdot .90)/2\ge A_{r,q}/(A_{r,q}+D_{r,q})\).

The checker bounds the bracket in (UA4) by \(5170\) on \(\xi\le27,\ p\le p_0\) and on \(\xi\le37,\ p\ge p_0\). It uses the two rate endpoints in the following directions. Both \(L_\pm\) increase on \([.90,.91]\); \(r^2/d_r\) also increases. The positive \(y^2\) term uses \(r=.91\) and the negative \(x^2\) term uses \(r=.90\). For \(q=\lambda r\), \(K_{r,q},A_{r,q}\) and \(D_{r,q}\) increase with \(r\) by their explicit formulas. Thus the exponential upper bound uses \(K_+=K_{.91,\lambda\cdot.91}\), \(A_+=A_{.91,\lambda\cdot.91}\), and \(D_-=D_{.90,\lambda\cdot.90}\). With independent rational bisections in \((\xi,p)\), the two checks use 88 and 46 cells.

Above the high-displacement cutoff \(L=37\), the bracket's excess over \(5170\) is at most \(\mathcal K(\xi^2-L^2)\), where \(\mathcal K=.91^2/d_{.91}+d_{.91}/4\). Indeed the exponential is nonincreasing, the polynomial linear coefficient is negative, and its quadratic coefficient is at most \(\mathcal K\) by (PD6). The \(p\) marginal of the cap is bounded by \(\xi^2e^{-\xi}\,d\xi\) using \(4r/(1+r)<2\). The integrated error is at most
\[
                       \mathcal K e^{-L}(2L^3+10L^2+24L+24).
\]
Above the low-displacement cutoff \(L=27\), the polynomial is nonincreasing. The exponential increment is bounded by \(A_+(\xi-L)e^{A_+\xi}\). The cap in these coordinates is at most \(c p\xi^2e^{-\xi}d\xi\,dp\), with \(c=4\cdot.91/(1+.91)\). Thus the integrated error on this region is at most
\[
 c_d\eta K_+ c\,\frac{p_0^2}{2}\,A_+e^{-tL}
           \left(\frac{L^2}{t^2}+\frac{4L}{t^3}+\frac{6}{t^4}\right),
 \qquad t=1-A_+ .
\]
Adding both errors to \(5170B\) gives \(\mathcal A_b<2.494358\cdot10^{-8}\) at \(b=2.18\cdot10^{-6}\), and for all smaller \(b\). This verifies the strict entry comparison (DC7) and proves (UA1). [Chart-free dilation entry](THREE_CELL_DILATION_CONICAL_ENTRY.md#retaining-the-angular-density-in-the-score-comparison)

## The exact contact slope in the same measure

Differentiate (UA2) at \(q=r\). If the contact satisfies
\(S'_r(A)\le S'_r(T)\), this gives
\[
 \sum_{n\ge1} n r^nW_n(H)
 \le
 \int\left[1+\frac{4r^2}{1-r^2}
             +\frac{r}{1+r}x-\frac{r}{1-r}y\right]\,d\mu_r .
                                                               \tag{UA5}
\]
Differentiation under the integral is justified by the exponential
cap and a small compact rate neighborhood of \(r\). Thus a majorant
\(n^2\le\alpha+\beta n+\eta\lambda^n\) with \(\beta,\eta\ge0\)
can use the contact slope and the upper anchor in a single integrand.
In a numerical pilot with the two replay cutoffs, rates
\(.90,.905,.91\) and a grid in the two displacement ranges, the best
tested one-anchor ratio was \(\lambda=1.032\). The fitted slope
multiplier was zero there. This is a grid optimization, with the
directed result still given by (UA4).

## Moderate defect with every rate anchor and the exact endpoint mass

The marginal problem obtained by keeping (UA2), the (PD4) cap and a
nonnegative residual spectrum allows moderate symmetry defect even
with every comparison rate \(0<q<1\). This remains true if one enforces
the exact limits at zero and one and the one-sided slope at \(r\).
The construction uses no degree-one residual weight.

Fix \(r\in[.90,.91]\) and take \(B=.06\) and \(W_2(H)=B/r^2\),
with all other residual weights zero. Let \(\mu_r/B\) be the law
of \(x=E+J,\ y\) independent, where \(E\) is unit exponential
and \(y\) has Gamma law of shape two and scale one. Put
\[
 m_0=2+1/r,\qquad d_c=\frac{6r+4}{2r+1},\qquad
 d_0=7/2,\qquad a_*=(1-r)/2 .
\]
Take \(J=d\) with probability \(m_0/d\) and zero otherwise, where
\(d\in(d_c,d_0)\) will be chosen below. These are valid weights
since \(d_c-m_0=(2r^2-1)/(r(2r+1))>0\). The density cap follows from
\[
 B\left[1+\frac{m_0}{d}(e^d-1)\right]
 \le B\left[1+\frac{2+1/.90}{d_0}(e^{d_0}-1)\right]
 <\frac{4r}{1+r}.
\]
The ratio \((e^d-1)/d=\int_0^1e^{ds}\,ds\) is increasing.
The unsmoothed residual mass is \(B/r^2<2/3\).

For \(A=A_{r,q}\) and \(D=D_{r,q}\), direct integration gives
\[
 K_{r,q}\int e^{Ax-Dy}\,d\mu_r/B=(q/r)(1-A)\mathbb E e^{AJ}.
\]
The condition that this dominate the pure degree-two
spectrum at \(q\) is \(F_d(A)\ge0\), where
\[
           F_d(A)=1+\frac{m_0}{d}(e^{dA}-1)
                     -\frac{1+A/r}{(1-A)^2},
           \qquad -r\le A\le a_* .
\]
For every allowable \(d\), \(F_d(0)=F_d'(0)=0\). The second
derivative has the sign of
\[
 \Theta_d(A)=
 \log\frac{d(2r+1)e^{dA}(1-A)^4}{6r+4+2A}.
\]
This is strictly concave since
\(\Theta_d''=-4/(1-A)^2+4/(6r+4+2A)^2<0\);
the two denominators are positive and \(6r+4+2A>1-A\).
At \(d=d_c\) one has \(\Theta_d(0)=0\) and
\(\Theta_d'(0)=d_c-4-2/(6r+4)<0\), so \(F_{d_c}(a_*)<0\).
At \(d=d_0\) one has \(\Theta_d(a_*)>0\), by the
directed inequality at \(A=1/20\): the numerator decreases
and the denominator increases on \([0,1/20]\).
Also \(\Theta_{d_0}(0)>0\), giving \(F_{d_0}(a_*)>0\).
Because \((e^{da_*}-1)/d\) is strictly increasing in \(d\),
there is exactly one \(d\) strictly between these endpoints
with \(F_d(a_*)=0\).

For this \(d\), strict concavity and \(\Theta_d(0)>0\) imply
that \(F_d\) is convex on an interval about zero and concave
on each of the two remaining intervals, if present.
It is nonnegative on the convex interval by its zero value
and slope at zero. It is nonnegative on the two concave
parts by the endpoint checks \(F_d(-r)=\mathbb E e^{-rJ}>0\)
and \(F_d(a_*)=0\). This proves every unchanged-scale anchor.
The slope inequality at \(q=r\) holds with equality.
At \(q\downarrow0\) the transported deficit tends to zero
as required by balance; at \(q\uparrow1\) it is exactly
\(B/r^2\), as required by ordinary Parseval mass and the
cyclic orthogonal splitting. Here both endpoint formulas
follow by limits from the displayed Laplace calculation.

This is feasibility of marginal data for the comparison,
with \(\sqrt B=\sqrt{.06}\). The actual angular loss must be
the circular rearrangement deficit of the same ordinary
partition whose noncyclic part has the indicated spectrum.
One concrete omitted condition is the exact label covariance
on each three-point orbit. If \(R\) rotates space and \(L\)
cycles the labels so that \(F(x)=\frac13\sum_{j=0}^2
L^{-j}f(R^j x)\), it is
\[
  \frac13\sum_{j=0}^2
    [L^{-j}H(R^j x)][L^{-j}H(R^j x)]^{\mathsf T}
    =\operatorname{diag}(F(x))-F(x)F(x)^{\mathsf T}.
                                                               \tag{UA6}
\]
Indeed each transported label is a unit coordinate vector.
Averaging its outer product gives \(\operatorname{diag}(F)\),
and centering by \(F\) gives (UA6). In particular all \(H_i\)
are bounded by \(2/3\) in absolute value, which already
rejects a nonzero pure quadratic residual as an actual
labeling. An exclusion of large defect would have to
enforce angular and spectral realization together, or use
further maximizing constraints, such as a balanced
finite replacement involving both fields. Lower and upper
anchors, slope, the density cap and the endpoint masses
alone cannot bound the defect by (UA1).

The localized radial trace and the exact low-degree restrictions
exclude this specific product law for ordinary partitions. They also
identify which additional joint feasibility conditions remain open.
[Radial trace and shared spectrum](THREE_CELL_CYCLIC_RADIAL_TRACE.md)
· [Quantized residual head](THREE_CELL_CYCLIC_RESIDUAL_LATTICE.md)

## Replay

    .venv/bin/python -B research/plurality-stability/check_three_cell_upper_anchor_dilation.py

The checker encloses the spectral majorant, the two bounded ray ranges, their elementary tail integrals, and the moderate-\(B\) obstruction. The qualitative input is the cumulative circular rearrangement in the preceding positive-measure comparison. [Circular rearrangement, Heilman, Lemma 6.1 and its proof](https://www.stevenheilman.org/~heilman/papers/corthreev3.pdf#page=30)
