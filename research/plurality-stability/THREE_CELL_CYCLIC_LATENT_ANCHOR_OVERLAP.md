# Latent density tilts and cyclic overlap at contact

Fix \(0<r<1\), let \(f\) be an ordinary balanced planar partition, and put \(u=T_{\sqrt r}f\). The field \(u\) is the same probability-valued score field that occurs in the [shared translation pressure identity](THREE_CELL_SHARED_TRANSLATION_PRESSURE.md) and in the conditional score Gram. Both the quota and stability of a finite affine rescaling at a different correlation can be computed using only this field.

## Exact latent density change

For \(0<s<1\), set \(\lambda^2=(1-s)/(1-r)\) and \(B_i=\lambda A_i+b\). Define the latent Gaussian law
\[
 \nu_{s,b}=N\left(-\frac b{\lambda\sqrt r},\,v I\right),
 \qquad v=\frac{s(1-r)}{r(1-s)} .
\]
Then simultaneously
\[
                 \gamma_2(B_i)=\int u_i\,d\nu_{s,b},\qquad
                 S_s(B)=\int |u|^2\,d\nu_{s,b}.                \tag{CL1}
\]
To see this, condition the original \(s\)-correlated pair on the common standard Gaussian in its two independent private-noise representations. After the substitution \(x\mapsto(x-b)/\lambda\), the private noise has variance \(1-r\), and the common part is \(\sqrt r\) times a Gaussian of law \(\nu_{s,b}\). The conditional score of each endpoint is therefore \(u_i\). Independence of the private noises gives the score square. The same calculation applies to fractional assignments and formal \(L^2\) templates whenever the tilted norms converge. Unlike a midpoint-pair moment, this change acts on a one-point latent score square.

For \(b=0\) the density relative to \(\gamma_2\) is
\[
 W(z)=v^{-1}\exp\left(-\tfrac12(v^{-1}-1)|z|^2\right).
\]
For \(s<r\) it is bounded with
\[
 \kappa:=\|W-1\|_2=\frac{1-v}{\sqrt{v(2-v)}},\qquad
 \|W-1\|_\infty=\max(1,v^{-1}-1).
\]
The first formula follows by direct radial Gaussian integration of \(W^2\). For the change \(b=(1-\lambda^2)p/\lambda\) used in the matched difference tilt, the corresponding normalized likelihood ratio is \(C(a,\sqrt r\,p)\exp(a|z-\sqrt r\,p|^2)\), with \(a=(s-r)/(2s(1-r))\) and \(C(a,w)=(1-2a)\exp[-a|w|^2/(1-2a)]\).

## The cyclic projection pays no quota correction

Let \(G\) be the joint operation of rotating the plane by \(120^\circ\) and cycling the labels with the same orientation as the reference simplex. Let \(P=(I+G+G^2)/3\) be its orthogonal projection. It commutes with the Gaussian operator and any radial multiplication, and both \(P f\) and \(P u\) are simplex-valued. At each radius, the three circular widths of \(P f\) agree and sum to one. Indeed rotation preserves angular measure and the label cycle averages the three widths. This property survives every centered scaling.

Circular rearrangement therefore bounds the stability of the centered rescaling of \(P f\) by that of the regular simplex, at **every** \(0<s<1\). This only uses the one-label rearrangement with equal-width centered arcs. For fractional circular slices, one can either use its relaxed formulation or rearrange both functions first and then apply the bathtub inequality against the other decreasing rearranged slice, keeping its mean fixed. Each optimal slice is an arc of mass \(1/3\), and their agreement sum is the reference simplex. Consequently
\[
             \int W |Pu|^2\,d\gamma_2\le S_s(T).               \tag{CL2}
\]
No premise of global simplex optimality at the selected \(s\) enters this particular centered cyclic test.

Let \(U\) be any equivariant reference score template, with label sum one and finite indicated square integrals. Put
\[
 a=\|Pu-U\|_2,\qquad b=\|(I-P)u\|_2,\qquad
 \eta=\|U-T_{\sqrt r}1_T\|_2,
\]
and suppose \(A\) ties the simplex at \(r\). Set
\[
 \Delta_{r,s}(U)=
   [\textstyle\int W|U|^2-S_s(T)]-[\|U\|_2^2-S_r(T)] .
\]
Writing \(h=Pu-U\), the base contact gives
\(\|U+h\|_2^2=S_r(T)-b^2\), and (CL2) gives
\(\int W|U+h|^2\le S_s(T)\). Subtracting these relations proves
\[
 \Delta_{r,s}(U)
   \le b^2-2\langle(W-1)U,h\rangle
                -\int(W-1)|h|^2.
\]
In particular, at every \(s<r\),
\[
 \boxed{\quad
   \Delta_{r,s}(U)\le b^2+a^2+
       2\left(\sqrt{2/3}\,\kappa+
                   \max(1,v^{-1}-1)\eta\right)a .
 \quad}                                                       \tag{CL3}
\]
The factor \(\sqrt{2/3}\) comes from centering the reference score in the label plane and using its pointwise probability-vector bound. The same centering leaves the \(h\) pairing unchanged. The coefficient of the symmetry-breaking squared norm is exactly one, independent of global price regularity. Neither approximation of the \(r\)-score winner nor linear quota repair is needed.

This bound tests an actual assignment using its cyclic score component and its orthogonal complement simultaneously. The exact inequality with the signed \((W-1)\) terms can also be used with shared residual probes in place of its norm bound.

## Directed actual-overlap exclusions

Use either retained formal template \(U=T_{\sqrt r}F\) from RW1 or RW5. Their formal base stability equals \(S_r(T)\) exactly, so \(\Delta_{r,s}(U)\) is their centered deformed stability excess at \(s\). The existing exact scalar coefficient dilation formula DT5 gives that excess by a finite Hermite sum. Because (CL2) is a conditional equal-width anchor, the choice of \(s\) does not depend on coverage of the lower global interval.

The replay uses 256 directed correlation slabs covering \([.90,.91]\), with the full \(\tau\in[7,8]\) parameter bracket for RW5. For each formal template the exact squared scaled coefficients are retained as a favorable lower term when available. It gives the following strict lower bounds on the formal gain and upper bounds on the right side of (CL3) on the indicated actual remainder boxes.

| Formal template | Centered test \(s\) | Allowed equivariant residual \(a\) | Allowed breaking residual \(b\) | Formal gain lower bound | Actual remainder charge upper bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| RW1 | .884 | \(10^{-7}\) | \(6.6\cdot10^{-4}\) | \(4.81536\cdot10^{-7}\) | \(4.77123\cdot10^{-7}\) |
| RW5 | .793 | \(10^{-8}\) | \(2.9\cdot10^{-4}\) | \(1.02716\cdot10^{-7}\) | \(9.70431\cdot10^{-8}\) |

Thus the whole corresponding box of **actual balanced contact assignments**, measured in the shared smoothed norm, is impossible. The symmetry-breaking radii are larger than the formal score perturbation sizes, bounded respectively by \(1.142\cdot10^{-4}\) and \(3.330\cdot10^{-5}\). The much smaller invariant error tolerance remains essential in this certificate. The templates and boxes do not exhaust the actual contact candidates, and the argument does not assert unrestricted correlation coverage beyond the previous result. No centroid inverse, finite price bound or chart is part of the proof.

## Stronger exclusion independent of the symmetry-breaking norm

The two formal templates have a positive centered tilted gain by themselves. In this case apply (CL2) directly rather than subtracting the base contact. For a general simplex-valued assignment \(f\), let \(a=\|P T_{\sqrt r}f-U\|_2\). The weighted square of \(P T_{\sqrt r}f-U\) is nonnegative, so
\[
  \int W|U|^2-S_s(T)\le
       2\|W(U-p_*)\|_2\,a .
\]
This test does not require that \(f\) be balanced, stationary or tied with the simplex. The cyclic average is balanced regardless. Since \(W\le1/v\) for the lower test \(s<r\), the conical reference and (CL1) give
\[
 \|W(U-p_*)\|_2
   \le \sqrt{\frac{S_s(T)-1/3}{v}}+\frac{\eta}{v}.
\]
In fact the reference squared norm with one factor of \(W\) is exactly \(S_s(T)-1/3\), because rescaling a cone centered at zero keeps the cone. The checker verifies the following stronger disjointness of ordinary or fractional assignments from the projected templates, independent of \(b\).

| Formal template | Excluded \(\|P T_{\sqrt r}f-U\|_2\) | Direct remainder charge upper bound | Positive gap lower bound |
| --- | ---: | ---: | ---: |
| RW1 | \(\le3.1\cdot10^{-7}\) | \(4.746681\cdot10^{-7}\) | \(6.86852\cdot10^{-9}\) |
| RW5 | \(\le5\cdot10^{-8}\) | \(9.843270\cdot10^{-8}\) | \(4.28376\cdot10^{-9}\) |

The two-error inequality (CL3) retains its separate use for general templates whose base value need not tie and whose direct tilted gain can be nonpositive.

## A slope bound near cyclic symmetry

Let \(f=1_A\) be an actual ordinary balanced planar global maximizer tying the regular simplex at \(r\in[.90,.91]\). Use the cyclic projection \(P\), score \(u=T_{\sqrt r}f\), and matched centered scale \(\lambda(s)^2=(1-s)/(1-r)\) as above. Put \(b=\|(I-P)u\|_2\), let \(\sigma\) be the least singular value of the actual centroid map from the plane onto the centered label plane, and let \(D_s=S_s(T)-S_s(A)\). If \(0<b\le1/10\), then
\[
 |D'_r|\le
  \sqrt{500}\,b
   +\frac{b^2\log(2/b^2)}{r(1-r)}
   +\frac{2b^2}{\sigma r^{3/2}(1-r)} .                         \tag{CL5}
\]
At \(b=0\) the derivative is zero. This condition makes no assumption on a reference chart or on the radial mass flux.

Let \(J(s)=S_s(T)-S_s(\lambda(s)P f)\). Equal-width circular rearrangement gives \(J(s)\ge0\) for every \(s\), and at \(r\) orthogonal projection gives \(J(r)=b^2\). The conditional score square \(K=|Pu|^2\) is in \([1/3,1]\). Write \(A(v)=\int K\,dN(0,vI)\), where \(v=s(1-r)/(r(1-s))\). Both variance derivative formulas are obtained by differentiating the Gaussian density at fixed \(K\). Put \(t=|Z|^2/2\) for standard planar \(Z\), so \(t\) has unit exponential law. The first and second logarithmic-density multipliers in the **density derivatives** are \((t-1)/v\) and \(2L_2(t)/v^2\), respectively, where \(L_2(t)=1-2t+t^2/2\). Both have zero mean, and their \(L^2\) norms are \(1/v\) and \(2/v^2\). Subtracting \(2/3\) from \(K\) gives
\[
 |A'(v)|\le 1/(3v),\qquad |A''(v)|\le 2/(3v^2).
\]
Since \(v'/v=1/[s(1-s)]\) and \(v''/v=2/[s(1-s)^2]\), it follows that
\[
 |J''(s)|\le S_s''(T)+\frac{2}{3s^2(1-s)^2}+\frac{2}{3s(1-s)^2}<250
                   \quad (.89\le s\le .92).
\]
For the last inequality, both rational terms increase on the interval and are bounded at \(.92\), where their sum is below \(237\). The explicit simplex formula gives \(0\le S_s''(T)<9\), by bounding \(\arccos(-s)\le\pi\), \(\arccos(s/2)\le\pi/2\) in its second derivative and taking the largest correlation in each remaining positive term. Taylor comparison on either side of \(r\) at displacement \(b/\sqrt{125}\) therefore gives \(|J'(r)|\le\sqrt{500}\,b\); both rates remain in the stated interval when \(b\le1/10\).

To compare this with the ordinary fixed-partition slope, put \(h=(I-P)u\) and \(d_i=\int(2-|x|^2)f_i\,d\gamma\). The changing scale satisfies \(\lambda'(r)=-1/(2(1-r))\), and the pressure-adjusted first variation under a dilation gives \(\partial_\lambda S_r(\lambda A)|_1=2\beta\cdot d\). All formulas also follow by directly differentiating the Gaussian densities against the fixed indicator. Thus
\[
 \left.\frac{d}{ds} S_s(\lambda(s)A)\right|_r
                   =S'_r(A)-\beta\cdot d/(1-r).
\]
The two latent score squares for the full and projected assignments differ, for every centered variance, by \(\int |h|^2W_v\,d\gamma\), as radial multiplication commutes with the cyclic projection. Consequently
\[
 J'(r)=D'_r+\frac{\beta\cdot d}{1-r}
                +\frac{\int (|z|^2-2)|h(z)|^2\,d\gamma(z)}{2r(1-r)}.
\]
Both \(u\) and \(Pu\) are probability-valued, so \(|h|^2\le2\). For any such nonnegative function with integral \(b^2\), the radial weighted moment in this display is at most \(2b^2\log(2/b^2)\). The elementary bathtub principle maximizes it by setting the function to two on the upper radial tail of mass \(b^2/2\). Its lower bound is \(-2b^2\). In the stated range the logarithm dominates one.

Finally TP1 and rotational invariance of \(|Pu|^2\) give
\[
 B_A^{\mathsf T}\beta=\frac{1}{2\sqrt r}\int z\,h\cdot(u+Pu)\,d\gamma,
 \qquad |\beta|\le b/(\sqrt r\,\sigma).
\]
Bound the directional pairing by Cauchy–Schwarz and \(|u+Pu|\le2\). Also the radial means of \(Pf\) are all equal and the degree-two radial Hermite \(t-1\) has unit norm. Since smoothing at \(\sqrt r\) multiplies that degree by \(r\), \(|d|\le2b/r\). These estimates prove (CL5).

The result does not imply a small absolute slope for a candidate with a large symmetry-breaking component or ill-conditioned centroid map.
## Replay

From the repository root using the existing Arb-enabled environment:

    .venv/bin/python -B research/plurality-stability/check_three_cell_cyclic_latent_anchor_overlap.py

The checker reproduces its exact Hermite coefficients from the recorded RW1 and RW5 polynomials and uses the existing post-dilation expression DT5. It reads no optimized inputs. Its numerical search over test rates has no role in the directed assertions.
