# A midpoint comparison for a Gaussian tripod with a displaced vertex

Let \(T\) denote the regular centered tripod. For a balanced planar
Gaussian three-cell global maximizer \(A\) write \(S'_r(A)\) for
the correlation derivative with the cells held fixed.

**MJ1.** Suppose \(.999\le r<1\) and the jump network of \(A\)
consists of three simple proper arms from a single vertex, one of
each pair type, together with a possibly empty locally finite
family of simple proper two-ended binary curves. Assume all
curves have fixed labels on their two sides, and are disjoint
except for the common vertex of the arms. Then
\[
             S'_r(A)>S'_r(T)
\]
unless \(A\) is the regular centered tripod up to symmetries and
null sets. In particular every nonsimplex maximizer at a right
contact in this band has a disconnected strict winner set by
[the connected winner classification](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md).

The [origin comparison OA1](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md)
allows additional interfaces and all positive correlations when
the arms start at zero. [UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md)
allows extra binary components and very small displacement on a
wider correlation band. Here the vertex may be arbitrarily far
from zero. The main new estimate is **MJ2**, a comparison of the
junction terms alone for \(.9335\le r<1\). It leaves an average
of perimeters of deformed networks. Estimating the changes of
cell mass in this average is where we restrict the band and the
topology. We have no exclusion for general disconnected winners.

## The midpoint curves

Put
\[
 \delta=1-r,\quad b=1+r,\quad h=\sqrt{\delta b},\quad
 \sigma=\sqrt{b/2},\quad \epsilon=\sqrt{\delta/b},
 \quad f=(2\pi)^{-1/2},\quad P_*=3f/2 .
\]
Write \(\phi_\sigma(x)=(2\pi\sigma^2)^{-1}\exp(-|x|^2/b)\)
for the planar density of \(\gamma_\sigma=N(0,\sigma^2 I)\).
Parametrize the arms by arclength \(x_i(s)\), \(s\ge0\), starting
at the common vertex \(p\). In this note \(i\) indexes arms when
used with \(x_i\). For \(t\ge0\) put
\[
 m_i(s,t)=\tfrac12[x_i(s+t)+x_i(s-t)]\quad(s\ge t),
 \qquad y_i(t)=m_i(t,t)-p .
\]
Complete each midpoint curve by the straight link from \(p\)
to \(p+y_i(t)\). Allow intersections and count lengths with
multiplicity. Let \(P_t\) be \(\sigma\) times the total
\(\phi_\sigma\)-weighted length of the completed curves. Set
\[
 G_t=\sigma\sum_i\int_t^\infty \phi_\sigma(m_i(s,t))
                     (1-|\partial_s m_i(s,t)|)\,ds\ge0.
\]
Use the probability law \(t=\sqrt\delta\,u\) with density
\(2e^{-u^2}/\sqrt\pi\) for \(u\ge0\). Define
\[
 \alpha=p/\sqrt b,\quad a=|\alpha|,\quad
 w_i(u)=y_i(\sqrt\delta\,u)/\sqrt\delta,\quad
 L=\int_0^\infty e^{-(1+\epsilon^2)u^2}
                   \sum_i (u-|w_i(u)|)\,du .
\]
These \(w_i\) are 1-Lipschitz and vanish at zero.

For every extra two-ended curve take the same midpoint formula
with \(s\in\mathbb R\), also in the integral defining \(G_t\).
Include its length in \(P_t\). These curves have no links and
never enter \(L\).

**MJ2.** For \(.9335\le r<1\), let \(\mathcal E_r\) denote
the [unoriented interaction JT4](THREE_CELL_COUPLED_TRANSLATION_TEST.md#a-lower-bound-using-unoriented-interface-measures)
on the three arms and any extra two-ended curves. Then
\[
 \frac{h}{2f}(\mathcal E_r-S'_r(T))\ \ge
            \mathbb E[P_t+G_t]-P_*+J,\qquad
 J=\frac{\delta}{\pi^2 h f}
 \begin{cases}
    e^{-a^2}(.06 a^2+L/2),& a\le1.5,\\
    .25,&a>1.5 .
 \end{cases}                                                     \tag{1}
\]
This only uses the arclength parametrizations. No mass or score
assumption is needed. The centered regular rays give equality.

Indeed the joint Gaussian density against ordinary arclength is
\[
 \frac1{4\pi^2 h^2}
 \exp\left(-\frac{|(x+y)/2|^2}{b}-\frac{|x-y|^2}{4\delta}\right).
\]
On each arm use parameters \(s+t,s-t\), \(s\ge t\ge0\),
including the reverse order. For two-ended curves take
\(s\in\mathbb R\) instead for each \(t\ge0\), and read the
corresponding inner integrals below with this domain.
The chord has length at most \(2t\).
The diagonal weight is two. Thus the diagonal terms of \(h\mathcal E_r\)
dominate
\[
 \frac{2}{\pi^2 h}\int_0^\infty e^{-t^2/\delta}
       \sum_i\int_t^\infty e^{-|m_i(s,t)|^2/b}\,ds\,dt.
\]
This equals \(2f\,\mathbb E[P_t+G_t]\) less the link cost
\(2\delta M/(\pi^2 h)\), where
\[
 M=\sum_i\int_0^\infty e^{-u^2}
       \int_0^{|w_i(u)|}e^{-|\alpha+\epsilon s n_i(u)|^2}\,ds\,du,
 \qquad n_i(u)=w_i(u)/|w_i(u)|
\]
with arbitrary unit \(n_i\) at zero. Discard all nonnegative
cross terms involving any extra curve. For different arms the
ordered weight is \(1/2\). Taking arclengths \(2\sqrt\delta\,u\)
and \(2\sqrt\delta\,v\) gives the cross contribution exactly as
\(2\delta X/(\pi^2 h)\), where
\[
 X=\tfrac14\sum_{i\ne j}\iint_{(0,\infty)^2}
 e^{-|\alpha+\epsilon(w_i(u)+w_j(v))|^2-|w_i(u)-w_j(v)|^2}\,du\,dv.
\]
For \(T\) the diagonals attain equality, \(P_t=P_*,G_t=0\),
and \(\mathcal E_r(T)=S'_r(T)\) by the simplex normal identity.
Write \(M_0,X_0\) for its values. It suffices to bound the
excess \((M_0-X_0)-(M-X)\).

## The link cost and the different-arm interaction

Write \(c=1+\epsilon^2,\ d=1-\epsilon^2\), so
\(\epsilon<.186,\ \epsilon^2<.0346\). The reference cross kernel is
\(K(u,v)=\exp[-c(u^2+v^2)-duv]\). We have
\[
 M_0-X_0\ge \tfrac32(1-\epsilon^2/3)-\pi/(2\sqrt3)>.575.
\]
For \(M_0\) use \(e^{-\epsilon^2 s^2}\ge1-\epsilon^2 s^2\).
For \(X_0\) use \(K\le e^{-u^2-v^2-uv}\), whose quadrant
integral is \(\pi/(3\sqrt3)\) by \(v=zu\).
If \(a>1.5\), use
\(|\alpha+\epsilon s n_i|^2\ge 3a^2/4-3\epsilon^2s^2\).
This gives \(M\le 1.5 e^{-3a^2/4}/(1-3\epsilon^2)<.32\)
as needed.

Suppose \(a\le1.5\). Put \(S(u)=\sum_i w_i(u)\) and
\(D(u)=\sum_i(u^2-|w_i(u)|^2)\). The link estimate is
\[
 e^{a^2}M\le M_0-L/2
   -\epsilon\,\alpha\cdot\int_0^\infty e^{-cu^2}A(u)S(u)\,du
   +\epsilon^2 a^2\left(\frac{.75}{(1-.0346)^2}
                               +\frac{2(1.27)9}{8}\right),
 \quad A(u)=\frac{e^{\epsilon^2u^2}-1}{\epsilon^2u}.           \tag{2}
\]
Expand \(e^{-2\epsilon s\alpha\cdot n_i}\) through first order.
The Taylor remainder is at most \(2\epsilon^2a^2s^2 e^{.56u}\).
Use \(.56u\le u^2/3+.236\), \(e^{.236}<1.27\) and
\(\int_0^\infty u^3 e^{-2u^2/3}du=9/8\).
The constant term saves at least \(L\) from the missing
lengths. The linear coefficient multiplying \(w_i(u)\) inside
the integral with weight \(e^{-u^2}\) uses
\(B(z)=(1-e^{-\epsilon^2 z^2})/(\epsilon^2 z)\) at
\(z=|w_i(u)|\). Since \(B'(z)=2e^{-\epsilon^2 z^2}-B(z)/z\)
and \(e^{-\epsilon^2z^2}\le B(z)/z\le1\), it is 1-Lipschitz.
Replacing it by \(B(u)\) costs at most
\[
 \epsilon a u(u-z)\le \tfrac12e^{-\epsilon^2 u^2}(u-z)
                  +\tfrac12\epsilon^2 a^2 u^3 e^{\epsilon^2u^2}.
\]
This proves (2).

For the cross estimate put
\[
 G(u)=\int_0^\infty e^{-cv^2-duv}\,dv,\qquad
 F(u)=\int_0^\infty (v/u)e^{-cv^2-duv}\,dv .
\]
Then
\[
 e^{a^2}X\ge X_0+\frac d6\int_0^\infty e^{-cu^2}F(u)|S(u)|^2\,du
               -2\epsilon\,\alpha\cdot\int_0^\infty
                              e^{-cu^2}G(u)S(u)\,du .           \tag{3}
\]
To see this take \(v\ge u>0\) and \(k=v/u\).
The chord inequality gives
\[
 |w_i(v)-k w_i(u)|^2\le(k-1)(v^2-|w_i(v)|^2),
\]
as in [OA4](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#a-pointwise-arclength-comparison).
For \(U=\sqrt k S(u),V=S(v)/\sqrt k\), use
\(U\cdot V\ge(|U|^2+|V|^2)/6-|U-V|^2/3\), which follows
by expanding \(|U+V|^2\). Thus
\[
 S(u)\cdot S(v)\ge (k|S(u)|^2+k^{-1}|S(v)|^2)/6-D(v).
\]
In the six exponents relative to \(K\), after removing
\(-a^2\) and the linear shift, the sum is
\[
 2c(D(u)+D(v))+2d\left(S(u)\cdot S(v)
                     +\sum_i(uv-w_i(u)\cdot w_i(v))\right).
\]
The summands after the scalar product are nonnegative and
\(c\ge d\). Use the same estimate with roles reversed for \(u>v\).
Applying \(e^z\ge 1+z\) and integrating proves (3).

For completeness the scalar integral needed to absorb the combined
linear term satisfies
\[
 \int_0^\infty e^{-cu^2}\frac{(A(u)-2G(u))^2}{F(u)}\,du<7.    \tag{4}
\]
Write \(I_j=\int_0^\infty v^j e^{-cv^2-duv}\,dv\), so
\(G=I_0\) and \(uF=I_1\).
Integration by parts gives \(1=duG+2cI_1\),
\(G=duI_1+2cI_2\). Both successive moment ratios decrease
with \(u\) by Cauchy–Schwarz. Evaluation at zero therefore gives
\[
 G\ge (u+1.15)^{-1},\qquad 1/F\le u(u+1.15)(u+1.81).
\]
Also \(G^2\le2I_1\), by filling the interval closest to zero
at density one. For \(u\le1\) we have \(0\le A\le4G\) since
\(A\le u e^{\epsilon^2u^2}\). The integral there is at most
\(\int_0^1 8u e^{-u^2}du<2.53\).
For \(u\ge1\), \(A\ge u\ge G\), so this part is at most
\[
 \int_0^\infty e^{-.9654u^2}u^3(u+1.15)(u+1.81)\,du<4.4
\]
by the Gaussian moments of orders three through five.

Completing the square in (2)–(3) with (4) costs at most
\(7\epsilon^2 a^2/(4d/6)\). Adding the error in (2) gives
a total less than \(.51a^2\) for \(a>0\), and zero at zero.
Since \(e^{a^2}-1\ge a^2\), this proves
\[
 M_0-X_0-(M-X)\ge e^{-a^2}(.06 a^2+L/2).
\]
Together with the large-displacement bound this proves MJ2.

## A partition carried by the midpoint curves

We now assume the network hypothesis of MJ1, with \(\delta\le.001\).
The completed curves carry a three-label partition \(B_t\) with
\(B_0=A\) and \(\sigma P_{\gamma_\sigma}(B_t)\le P_t\), even
if the completed curves cross one another. We give details since
the motion of this partition is used to control its masses.

Number the three labels at the vertex modulo three so that
crossing any oriented arm from right to left adds one. Orient
all arms outward and orient each two-ended curve to give the
same increment for its fixed pair of labels.
At time \(t\), away from the completed curves,
use the same crossing rule with oriented multiplicity. Fix the
additive constant by the homotopy from time zero. Equivalently,
at a point off the original and final curves add to the original
label the signed winding contributions of the swept strips,
with signs chosen so their boundaries are the final curves minus
the original curves. This prescription is local on any fixed disk.
Indeed the motion at parameter \(s\) and time \(v\in[0,t]\)
uses \(m_i(s,v)\) for \(s\ge v\) and
\(p+(s/v)y_i(v)\) for \(s\le v\). The latter is defined by
continuity at zero. Use \(m_i(s,v)\) on all of \(\mathbb R\)
for two-ended curves. These parametrizations are Lipschitz since
\(|y_i(v)|\le v,\ |y_i'(v)|\le1\). Their distance to \(x_i(s)\)
is at most \(2t\), so truncating at sufficiently large \(s\)
puts the terminal edges of the strips outside the disk by
properness. Truncate at both ends for a two-ended curve, and at
the vertex the edges are constant at \(p\). Only finitely many
curves can reach the disk during the motion by local finiteness
and the displacement bound. Further truncation changes no winding
there, since the added strips miss the disk. Across a regular
original arc missing the final curves the
winding increment cancels the original jump by the choice of
orientations. This also extends the label through \(p\) if
needed, since a punctured disk is connected. Thus modulo three the label extends locally constantly
off the final curves. The perimeter upper bound follows from
their locally finite length, counting each boundary at most
once in partition perimeter. For example, on compact subdisks
slicing along lines in two independent directions gives local
finite perimeter by the line intersection bound and coarea.
The reduced boundary is contained in the curve union and its
Gaussian length is bounded by the summed lengths. Properness
and [polynomial length growth](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#polynomial-growth-of-the-network)
ensure finite weighted length at fixed \(t\).

Where the label changes, at least one swept strip covers the
point, since otherwise its boundary has winding zero there.
Consequently the weighted area formula bounds the changed
mass using the absolute Jacobians. Away from the links,
\[
 |\partial_s m_i|^2+|\partial_v m_i|^2=1,\qquad
 |\partial_v m_i|^2\le2(1-|\partial_s m_i|).
\]
Cauchy–Schwarz on the moving curves bounds this portion of
\(\gamma_\sigma(B_t\ne A)\) by
\[
           \sigma^{-1}\int_0^t\sqrt{2P_v G_v}\,dv.             \tag{5}
\]
For a link use the swept map \(p+\lambda y_i(v)\),
\(0\le\lambda\le1\), with Jacobian
\(\lambda|\det(y_i(v),y_i'(v))|\). Denote the sum of these
three swept \(\gamma_\sigma\)-areas, with multiplicity, by
\(D_t^{\rm link}\). We will need
\[
        \mathbb E[1_{\{t\le R\sqrt\delta\}}(D_t^{\rm link})^2]
                \le .0025 J,\quad
          R=\sqrt{2\log(10^7/\delta^{3/2})}.                    \tag{6}
\]
When \(a>1.5\), use \(D_t^{\rm link}\le3t^2/(8\pi\sigma^2)\),
\(\mathbb E t^4=3\delta^2/4\) and
\(\delta/(\pi^2hf)>.179\sqrt\delta\), proving (6).

For \(a\le1.5\), put \(l_i(v)=v-|y_i(v)|\), nondecreasing
with \(l_i(0)=0\). Then
\(|\det(y_i,y_i')|\le v\sqrt{2l_i'}\) almost everywhere
by resolving \(y_i'\) along the radius. The inequality also
holds where \(y_i=0\). Along the links the exponential in
\(\phi_\sigma\) is at most \(e^{-a^2/2+t^2/b}\).
Cauchy–Schwarz over the arms and times thus gives
\[
 (D_t^{\rm link})^2
       \le \frac{e^{-a^2+2t^2/b}}{8\pi^2\sigma^4}\,
                                 t^3\sum_i l_i(t).
\]
Substitute \(t=\sqrt\delta\,u\) and use the definition of \(L\).
The left side of (6) is at most
\(.015 e^{-a^2}\delta^2 R^3 e^{3\epsilon^2R^2}L\).
Since \(J\ge .0895\sqrt\delta e^{-a^2}L\), this proves (6).
Here \(\delta^{3/2}R^3\) and \(\epsilon^2R^2\) increase up to
\(\delta=.001\), where \(R<7.28\) and
\(e^{\epsilon^2R^2}<1.028\).

## Quotas at two Gaussian scales

For any ordinary planar three-cell partition \(B\), denote by
\(q,\tilde q\) the Euclidean distances of its vectors of masses
under \(\gamma_\sigma,\gamma_1\) respectively from
\((1/3,1/3,1/3)\). We claim
\[
 H=\sigma P_{\gamma_\sigma}(B)-P_*+9q^2\ge0,\qquad
                  .937 q\le\tilde q+.036\sqrt H.            \tag{7}
\]
Apply Gaussian perimeter estimates to \(B/\sigma\). For \(q<1/12\)
the first assertion follows from
[CPV (3)](THREE_CELL_CENTROID_PENALTY.md#mass-and-perimeter-bounds),
which gives a debit at most \(3q^2\) by comparison to a translated
tripod at the prescribed masses. For \(1/12\le q\le.16\) use
half the sum of the three binary isoperimetric bounds, as in the
same proof. All masses lie between .20 and .47, so the Gaussian
profile \(I\) has \(I''=-1/I\ge-5\) there. This gives
\(P\ge1.5(.3635)-1.25q^2\ge P_*-9q^2\), writing
\(P=\sigma P_{\gamma_\sigma}(B)\).
For \(q>.16\) use \(I(z)\ge1.5 z(1-z)\), giving
\(P\ge.5-.75q^2\). Indeed the second derivative of the
difference increases from negative to positive on \((0,1/2)\),
its first derivative tends to infinity at zero and vanishes
at \(1/2\), and the difference is nonnegative at both ends.
These perimeter inputs use
[Milman–Neeman, Theorem 1.1](https://arxiv.org/abs/1805.10961).

By [CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and the
[polar support bound in RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer)
there is a centered regular tripod frame with linear score regret
\(L_1\) on \(B/\sigma\) satisfying
\[
 L_1\le 14\,\frac{200}{11}(H+3q^2).
\]
Here the three linear coefficients are the unit bisectors
divided by \(\sqrt3\). The polar estimate uses only the centroid
matrix and the support inequality, so it allows unequal masses.
Let \(d(s)\) be the fraction of angles at radius \(s\) where
the label differs from this frame. At a wrong label the loss
is at least \(s\sin z\), with \(z\) the angular distance to
the nearest ray. This distance is uniform on \([0,\pi/3]\)
under uniform angle. Using \(\sin z\ge .8z\) and filling the
smallest distances first gives
\[
              L_1\ge .4\,\mathbb E_s[s\,d(s)^2],
              \qquad d\Pr(s)=s e^{-s^2/2}\,ds .
\]
Changing back to the original Gaussian masses multiplies density
on \(B/\sigma\) by \(1+\rho(s)=\sigma^2 e^{\delta s^2/4}\).
Each tripod cell integrates \(\rho\) to zero. Hence
\[
 |q-\tilde q|\le\sqrt2\,\mathbb E_s[|\rho|d(s)]
             \le\sqrt{5 L_1\,\mathbb E_s[\rho^2/s]}
             \le36\delta\sqrt{H+3q^2}.
\]
Indeed \(|\rho|\le\delta(1/2+s^2/4)e^{\delta s^2/4}\) and
\(\int_0^\infty(1/2+s^2/4)^2e^{-.999s^2/2}ds<1\) by Gaussian
moments. This proves (7).

## Absorbing the mass errors at a contact

Use \(q_t,\tilde q_t\) for the corresponding distances of \(B_t\).
Put \(H_t=P_t-P_*+9q_t^2\), which dominates the quantity \(H\)
in (7) for this partition. Write an overbar for expectation in
\(t\) and \(\|\cdot\|_2\) for the associated probability norm.
Using \(P_v\le P_*+H_v\), the motion bound (5) is at most
\[
 D_t^1+D_t^2,\qquad
 D_t^1=\frac{\sqrt{2P_*}}\sigma\int_0^t\sqrt{G_v}\,dv,
 \qquad
 D_t^2=\frac1{\sqrt2\sigma}\int_0^t(H_v+G_v)\,dv .
\]
Both \(H_t,G_t\) are integrable by (1). Cauchy–Schwarz and
integration in \(t\) give
\[
 \|D^1\|_2^2\le P_*\delta\,\overline G/\sigma^2
                          \le .00061\,\overline G,\qquad
 \|\min(1/\sqrt3,D^2)\|_2^2\le \overline{D^2}/\sqrt3
                   \le .0116\,(\overline H+\overline G).
\]
For the first bound the integral of \(t\) times the density
from \(v\) to infinity is \(\delta/2\) times the density at \(v\).
For the second, the tail probability at \(v\) is at most
\(\sqrt{\pi\delta}/2\) times that density, by shifting the
integration variable by \(v\).

Since \(A\) is balanced, \(\tilde q_t\le\sqrt2\,\gamma_1(B_t\ne A)\).
On the disk of radius \(R\) the density ratio
\(d\gamma_1/d\gamma_\sigma\le e^{\epsilon^2R^2}<1.028\).
The exterior mass is \(e^{-R^2/2}=10^{-7}\delta^{3/2}\).
For \(t>R\sqrt\delta\) bound the disagreement by one, at
probability at most \(e^{-R^2}\). Equations (5)–(7) now give
\[
 \begin{split}
 .937\|q_t\|_2\le {}&
 \sqrt2(1.028)\left[(\sqrt{.00061}+\sqrt{.0116})
               \sqrt{\overline H+\overline G}
                              +\sqrt{.0025J}\right]\\
 &+.036\sqrt{\overline H}+2\sqrt2\,10^{-7}\delta^{3/2}.
 \end{split}
\]
Here \(D_t^2\) may be clipped at \(1/\sqrt3\) in the mass
bound since \(\tilde q_t\le\sqrt{2/3}\) for any three masses.
After division by .937 the two coefficients
of \(\sqrt{\overline H+\overline G},\sqrt J\) are at most
.245 and .078. Their squared sum is below .067. Squaring
with \((x+y)^2\le1.1x^2+11y^2\) for the last tail term yields
\[
       9\,\overline{q_t^2}
             \le .664(\overline H+\overline G+J)
                          +10^{-11}\delta^3 .
\]
By (1) we conclude
\[
           \frac{h}{2f}(\mathcal E_r(A)-S'_r(T))
                             \ge -10^{-11}\delta^3 .            \tag{8}
\]
This is the only truncation loss in the comparison. At a
nonsimplex maximizer [AW2](THREE_CELL_AFFINE_WITNESS_COST.md)
gives
\[
 \frac h{2f}(S'_r(A)-\mathcal E_r(A))
          > \frac{5\cdot10^{-11}}{2f}\,\delta h^4
          > 2\cdot10^{-10}\delta^3 .
\]
Together these prove MJ1. No tie assumption was used for the
strict derivative inequality. At a right contact the opposite
one-sided slope inequality holds, so the connected case is excluded
throughout this band. Multiple vertices or closed components can
change both the coloring and its initial quotas. Applying the
three-arm lower bound to selected pieces of such a network
alone does not justify (5) for its actual cells.
