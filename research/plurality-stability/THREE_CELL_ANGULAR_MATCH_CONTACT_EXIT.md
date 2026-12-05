# Angular-matched latent tilts give a quadratic cyclic contact slope bound

Let \(f=1_A\) be an ordinary balanced planar stationary winner with prices \(\beta\), at \(0<r<1\). Suppose \(S_r(A)=S_r(T)\). Let \(P\) denote simultaneous spatial \(120^\circ\) rotation and cyclic label averaging relative to the reference simplex. Put \(F=P f\), \(R=f-F\), \(h=T_{\sqrt r}R\), \(b=\|h\|_2\), and \(d_i=\int(2-|x|^2)f_i\,d\gamma_2\). Let \(D_s=S_s(T)-S_s(A)\) and \(d_r=1-r^2\). Use \(\sigma\) for the least singular value of the actual centroid map from the plane to the centered label plane, when it has full rank.

The centered difference-matched latent tilt gives the cyclic slope estimate (CL5) of order \(b\). Matching the angular kernel instead gives the exact identity below, and leads to a slope estimate of order \(b^2\log(1/b)\). The hypotheses are ordinary stationarity, balance and contact at the base rate.

## Positive rearrangement loss along the angular-matched path

For \(0<s<1\) set
\[
  \lambda(s)^2=\frac{r(1-s^2)}{s d_r}.
\]
Thus \(\lambda(r)=1\). Under \(r\)-correlated \(X,Y\), conditional on their physical radii, let \(g(|X|,|Y|)\) be the difference of the corresponding conditional agreement probabilities of the simplex and of the fractional assignment \(F\). Because \(F\) has all three circular means \(1/3\), circular rearrangement at each radial pair gives \(0\le g\le1\). The conditional angular density is proportional to \(\exp(r|X||Y|\cos(\theta_X-\theta_Y)/d_r)\). In the \(s\)-pair density for \(\lambda(s)F\), changing both endpoints back to the original coordinates preserves this exact angular concentration. The likelihood ratio is purely radial:
\[
 K_s^\lambda/K_r
       =C(s)\exp\big(k(s)U\big),\quad
 U=|X|^2+|Y|^2,\quad
 C(s)=\frac{r^2(1-s^2)}{s^2d_r},\quad
 k(s)=\frac{1-r/s}{2d_r}.
\]
Since centered scaling leaves the simplex unchanged, this proves the exact representation
\[
 J(s):=S_s(T)-S_s(\lambda(s)F)
          =C(s)\mathbb E_r[g e^{k(s)U}].
\]
In particular orthogonality at contact gives \(\mathbb E_r g=J(r)=b^2\). Differentiating at \(r\) gives
\[
 2r d_r J'(r)=\mathbb E_r[(U-4)g].
\]
Dominated differentiation on a neighborhood of \(r\) follows directly from \(|g|\le1\) and local Gaussian exponential integrability. This is stronger than treating the nonnegative \(J\) as an arbitrary scalar function at its small value \(b^2\).

## Exact signed contact condition

For \(b>0\) define the following shared quantities:
\[
 U_g=\mathbb E_r[U g]/b^2,\qquad
 U_h=\int |z|^2|h(z)|^2\,d\gamma_2(z)/b^2,\qquad
 N_h=r\,\partial_r S_r(R)/b^2.
\]
Here \(S_r(R)=\langle R,T_r R\rangle\) is the quadratic stability of the vector residual. The last expression is its conditional Hermite mean degree. The first is also a shared ordinary quadratic probe because
\[
 \mathbb E_r[U g]=
  2\sum_i\langle |x|^2 1_{T_i},T_r1_{T_i}\rangle
  -2\sum_i\langle |x|^2 F_i,T_rF_i\rangle .
\]
Its first term equals \(4S_r(T)+2r d_r S'_r(T)\) by the same angular-matched derivative identity applied to the conical simplex alone.

At every \(s\), the actual and cyclically averaged paths differ in stability by \(G(s)=S_s(\lambda(s)R)\), since the cyclic projection commutes with radial scaling and \(T_s\). For general centered scaling, conditioning a correlated pair on its common Gaussian gives
\[
 G(s)=\int |T_{\sqrt q}R(z)|^2\,dN(0,vI)(z),\qquad
 q=1-\frac{1-s}{\lambda(s)^2}
   =1-\frac{s d_r}{r(1+s)},\qquad
 v=\frac{s}{\lambda(s)^2 q}.
\]
Use this identity locally near \(r\), where \(q>0\) and \(v>0\). At \(r\), \(q=r,\ v=1\) and differentiation yields
\[
 q'(r)=-\frac{1-r}{r(1+r)},\qquad
 v'(r)=\frac{1+r^2}{r^2d_r},\qquad
 G'(r)=q'(r) S'_r(R)+\frac{v'(r)}2
                  \int (|z|^2-2)|h(z)|^2d\gamma_2.
\]
The boundedness of \(R\) gives domination for these derivatives.

The affine matched scale satisfies
\(\lambda'(r)=-(1+r^2)/(2r d_r)\). Ordinary pressure-adjusted stationarity gives the dilation derivative \(\partial_\lambda S_r(\lambda A)|_1=2\beta\cdot d\). This follows by the first variation or by cutoffs and Gaussian density differentiation. Thus \(J'(r)=D'_r+G'(r)+(1+r^2)\beta\cdot d/(r d_r)\), and exactly
\[
 \boxed{
 \frac{2r d_r}{b^2}D'_r
   = U_g-4+\frac{2(1-r)^2}{r}N_h
       -\frac{1+r^2}{r}(U_h-2)
       -\frac{2(1+r^2)}{b^2}\beta\cdot d .}                   \tag{AM1}
\]
This keeps both ordered radial energies and the actual pressure sign in one constraint. A negative right side excludes a right-contact maximizer. For example throughout \([.90,.91]\) the joint conditions
\(U_g\le4.1,\ U_h\ge2.1,\ N_h\le4,\ \beta\cdot d\ge0\)
imply that the right side is at most \(-1/90\), using \((1+r^2)/r\ge2\) and \(2(1-r)^2/r\le1/45\). These joint moment conditions restrict the exclusion to the indicated class of contacts. The pressure condition holds in particular at zero radial mass flux.

## Absolute bound throughout the middle band

On \([.90,.91]\) any full-rank actual contact satisfies
\[
              |D'_r|\le
           31 b^2\log(5/b^2)+\frac{28b^2}{\sigma}.            \tag{AM2}
\]
At \(b=0\) the limiting value is zero. This uses only the norm of the cyclic score residual and the actual centroid singular value. The details are as follows.

First write \(U=(1+r)|Z|^2+(1-r)|W|^2\) with independent standard planar \(Z,W\). For the nonnegative density \(g/b^2\), its entropy is at most \(\log(1/b^2)\) because \(g\le1\). The exponential moment at \(t=3/[8(1+r)]\) is less than \(5\) by this Gaussian decomposition. Jensen's inequality for the moved density gives \(U_g\le t^{-1}\log(5/b^2)\). The lower bound \(U_g\ge0\) handles the opposite sign, so
\(|J'(r)|\le 17 b^2\log(5/b^2)\). Here \(1/(2r d_r t)=4/[3r(1-r)]<17\), and \(b^2\le2/3\).

Since \(u\) and \(Pu\) are probability-valued, \(|h|^2\le2\). Under the planar Gaussian, the bathtub upper bound for
\(\int(|z|^2-2)|h|^2\) is \(2b^2\log(2/b^2)\), attained by the upper radial tail of mass \(b^2/2\) with density two. The lower bound is \(-2b^2\). The variance part of \(|G'|\) is therefore at most \(13.2 b^2\log(5/b^2)\), since \(v'(r)<13.2\).

Let \(a_n\) be the degree-\(n\) weights of the partition residual \(R\), so \(\sum_n a_n\le2/3\) and \(\sum_n r^n a_n=b^2\). Jensen applied to the discrete law \(r^n a_n/b^2\) gives
\[
 N_h\le \frac{\log((2/3)/b^2)}{\log(1/r)} .
\]
Thus \(|q'|S'_r(R)\le.7b^2\log(5/b^2)\); a directed check uses
\(|q'|/(r\log(1/r))\le .1/[.9^2\cdot1.9\cdot\log(100/91)]<.7\).

Finally TP1 yields \(|\beta|\le b/(\sqrt r\,\sigma)\), because the cyclically invariant score square has zero Gaussian linear moment and the remaining integrand is \(h\cdot(u+Pu)\) with \(|u+Pu|\le2\). The radial weighted quotas of \(P f\) all agree. The unit-norm radial Hermite \(|x|^2/2-1\) has degree two, so \(|d|\le2b/r\). With the coefficient \((1+r^2)/(r d_r)\) this gives a pressure contribution below \(28b^2/\sigma\). The stated bound adds the three error terms and rounds their sum up to \(31\).

At \(b=0\), \(F=f\) by injectivity of Gaussian smoothing, hence the assignment has equal circular widths and is the simplex by the strict equal-width comparison. Alternatively all the displayed derivatives vanish. With \(b=10^{-3}\) and \(\sigma\ge.4\), (AM2) gives an explicit slope bound below \(5.5\cdot10^{-4}\), versus the leading order \(\sqrt{500}\,b\) from the earlier estimate. A bound on the dilation energy for larger cyclic defects remains open.

## Replay

The proof of all uniform numerical bounds uses elementary monotonicity and the accompanying exact decimal Arb assertions.

    .venv/bin/python -B research/plurality-stability/check_three_cell_angular_match_contact_exit.py
