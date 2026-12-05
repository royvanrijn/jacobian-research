# Exact price-adjusted gluing for arbitrary microscopic cores

Let \(A\) be an actual balanced planar maximizing partition at
correlation \(r\), let \(T\) be a centered labeled regular simplex,
and suppose \(\gamma_2(A\ne T)\le10^{-8}\).
Put \(e=\sqrt{2(1-r)}\) and \(h=\sqrt{1-r^2}\). Fix \(R\ge1\)
and assume \(eR^2<10^{-12}\) and
\(e^2R^6\le(30\,000\,000\,000)^{-1}\). Write
\[
  D=B_{eR}(0),\qquad
  d_{\rm in}=(1_A-1_T)1_D,\quad
  d_{\rm out}=(1_A-1_T)1_{D^c},\quad
  m=e^{-2}|\{A\ne T\}\cap D|.
\]
Let \(\beta\) be the centered stationary prices with convention
\(DS_r=2\beta\cdot D\boldsymbol\gamma\). For a label transfer
from \(i=T(x)\) to \(j=A(x)\), define the one-sided exterior bias
\[
 \Lambda=\operatorname*{ess\,sup}_{x\in D,\ A(x)\ne T(x)}
       \left[(T_r d_{\rm out})_j(x)-(T_r d_{\rm out})_i(x)
                                  -(\beta_j-\beta_i)\right]_+ .
\]
Then, with \(\kappa_R=(8\,000\,000R^3)^{-1}\),
\[
     \sqrt{\mathcal J(U_e)}\le4\Lambda/\sqrt{\kappa_R},
     \qquad m\le4\Lambda/\kappa_R,                         \tag{PG1}
\]
Here \(U_e(z)\) is the partition equal to \(A(ez)\) on \(B_R\)
and to the centered tripod outside, and \(\mathcal J\) is its
relative Euclidean unit-kernel cut. The right side is zero if the transfer set is empty. The core
can be arbitrary. The exact Gaussian weighted comparison keeps
the price and the exterior interaction in the same term.

## Proof by an ordinary replacement and exact repair

Let \(U\) agree with \(A\) on \(D\) and with \(T\) on \(D^c\).
Consider replacing \(A\) by \(B\), where \(B\) agrees with \(T\)
on \(D\) and with \(A\) on \(D^c\). Expanding the quadratic
stability for these ordinary partitions gives
\[
 S_r(B)-S_r(A)=S_r(T)-S_r(U)
                         -2\langle d_{\rm in},T_r d_{\rm out}\rangle.
\]
Use the Gaussian repair estimate in the proof of
[(VN7)](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#price-adjusted-second-order-repair-of-a-microscopic-replacement),
before its conversion to unweighted coordinates. If
\(a^2=1-e^2/4\) and \(\phi_a^{(2)}\) is the planar centered
Gaussian density of variance \(a^2\), that estimate gives
\[
 S_r(B)-S_r(A)\le
            -2\langle d_{\rm in},\beta\rangle
                +1.5\cdot10^{23}e^5\phi_a^{(2)}(0)^2m^2.
\]
In fact the VN7 proof establishes the signed price and quadratic
repair terms for the exact kernel, then divides the physical gain
by \(e^2\phi_a^{(2)}(0)\) and adds the flattening cost only
for its Euclidean statement. The assumptions on \(A,e,R\) here
imply all its hypotheses with physical center zero and some sufficiently small \(M>0\). The change in
Gaussian label mass is exactly \(-\int d_{\rm in}\,d\gamma_2\).

The estimate preceding
[(QJ15)](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#an-explicit-gaussian-cutoff-for-bounded-noise-scale-defects)
retains the Euclidean cut itself. If \(c_0=1/(2\pi)\), it gives
\[
 e^{-2}(S_r(T)-S_r(U))
 \ge c_0(1-2800e^2 R^3)\mathcal J(U_e)
                         -5606c_0^2 e^2R^3m^2.
\]
Use the polynomial pinned bound \(\mathcal J(U_e)\ge\kappa_Rm^2\).
The loss in the coefficient inside \(c_0\) is at most
\[
       2800e^2R^3+5606 c_0\,8\,000\,000\,e^2R^6
          \le\frac{2800}{30\,000\,000\,000}
             +\frac{5606\cdot8\,000\,000}
                         {6\cdot30\,000\,000\,000}<\frac14.
\]
Here \(R\ge1\) and \(c_0<1/6\).
The quadratic repair cost after division by \(e^2\) is at most
\(6\cdot10^{-15}R^{-6}m^2\), since \(\phi_a^{(2)}(0)<1/5\)
and \(e^3R^6\le10^{-36}\). It is less than
\(\mathcal J(U_e)/(8\pi)\). Finally
\[
 2\langle d_{\rm in},T_r d_{\rm out}-\beta\rangle
     \le 2\Lambda\gamma_2(\{A\ne T\}\cap D)
     \le e^2\Lambda m/\pi.
\]
Thus \(\mathcal J(U_e)\le4\Lambda m\).
Use \(m\le\sqrt{\mathcal J(U_e)/\kappa_R}\) to get (PG1).

An integrated version follows from the same proof. If \(\Pi(z)\)
is the maximum nonnegative pair bias over all label pairs at
\(x=ez\), then
\[
 \mathcal J(U_e)\le4
         \int_{\{z\in B_R:A(ez)\ne T(ez)\}}\Pi(z)\,dz .
\]
In particular \(m\le(4\|\Pi\|_{L^p(B_R)}/\kappa_R)^{p/(p+1)}\)
for \(1\le p<\infty\), by Hölder's inequality.
The [pose-relative comparison](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md)
also bounds the mismatch of \(A(e\,\cdot)\) on any observation
ball \(B_M\) with \(1\le M\le R\) from a translated tripod by
\(1460M^2\sqrt{\mathcal J(U_e)}\).
Its bound from (PG1) scales as \(R^{3/2}\Lambda\) for fixed \(M\).

## Eliminate prices using exterior binary ties

For every unordered pair \(i,j\), suppose an exact actual adjusted
tie \(x_{ij}\) of those scores is available, with
\[
              r|x_{ij}|-eR\ge dh,\qquad
              \exp(-d^2/2)\le\pi\kappa_R/64 .
\]
The mass bound uses only the score equality at the anchor.
Set \(H_{ij}=(T_r d_{\rm out})_j-(T_r d_{\rm out})_i\) and
\(g_{ij}=(T_r1_T)_j-(T_r1_T)_i\). Define the signed exterior
oscillation, including the reference score at the anchor, by
\[
 W=\max_{i<j}\sup_{x\in D}
        |H_{ij}(x)-H_{ij}(x_{ij})-g_{ij}(x_{ij})|.
\]
Then
\[
                             m\le8W/\kappa_R .             \tag{PG2}
\]
Indeed the adjusted tie yields
\[
 \beta_j-\beta_i
    =H_{ij}(x_{ij})+g_{ij}(x_{ij})
         +(T_r d_{\rm in})_j(x_{ij})-(T_r d_{\rm in})_i(x_{ij}).
\]
The magnitude of the last contrast is at most
\[
            \frac{e^2}{\pi h^2}\exp(-d^2/2)\,m
                \le\frac2\pi\exp(-d^2/2)\,m
                \le\kappa_Rm/32 .
\]
This follows from the pointwise conditional density bound on \(D\),
and the bound two on the contrast of the transfer coordinates.
Use \(\Lambda\le W+\kappa_Rm/32\) in (PG1) and absorb.
For estimating \(W\) one may use
\[
 |g_{ij}(x_{ij})|
         \le \frac{r}{h}\operatorname{dist}(x_{ij},\Pi_{ij}),
\]
where \(\Pi_{ij}\) is the full reference pair line. Reflection
gives exact equality of the two reference scores on that line,
and every directional derivative of their contrast is bounded
by \((r/h)\mathbb E|Z|\le r/h\) using the derivative of the
Gaussian density and \(|1_{T_i}-1_{T_j}|\le1\).

At \(R=5\), \(e<4\cdot10^{-14}\), (PG1) gives \(m<1/2000\)
when \(\Lambda<1.25\cdot10^{-13}\). Alternatively \(d=7\) and
\(W<6.25\cdot10^{-14}\) suffice in (PG2). The resulting fit
enters the
[fitted-tripod junction test](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#a-unique-nondegenerate-tie-from-a-volume-neutral-fit)
without any hypothesis on the topology of the incoming core.
These conclusions are conditional on the exterior score entry.

## A difference from unsigned annular occupancy

Take an exterior subset near the interior of a reference pair ray,
away from the third phase. On both sides of that ray swap the two
labels on reflected strips of the same height \(b\). This is an
ordinary balanced test profile because Gaussian reflection preserves
the two strip masses. In tangential and normal coordinates the
transfer contrast is odd in the normal coordinate, with magnitude
two on the two strips. For any conditional mean normal component
\(v_0\),
\[
 \left|\int_0^b
       [\phi_h(v-v_0)-\phi_h(-v-v_0)]\,dv\right|
          \le b^2\|\phi'_h\|_\infty
          =\phi(1)b^2/h^2.
\]
Thus the smoothed contrast is uniformly of order \((b/h)^2\),
while on a sufficiently long strip the unsigned occupancy seen
at a conditional center on the ray is of order \(b/h\) as
\(b/h\to0\). For arbitrary balanced profiles, the signed and unsigned exterior
quantities can therefore have different orders in the strip height.
