# Local phase clearing by balanced island exclusion

Let \(A\) be an actual balanced planar three-cell maximizing
partition, \(39/40\le r<1\), and \(s=\sqrt{1-r^2}\).
For a physical region \(B\), retain the ordered label cut
\[
 N_r^i(A;B)=
 \mathbb P_r\{X,Y\in B,\ 1_{A_i}(X)\ne1_{A_i}(Y)\}.
\]
Suppose \(R\ge120s\), \(B_{3R}(p)\subset B_{1/2}\), and some label
\(i\) satisfies
\[
 \gamma_2(A_i\cap B_{3R}(p))\le R^2/8000,\qquad
                   N_r^i(A;B_{3R}(p))<sR/20000.            \tag{NCW1}
\]
Then the strict winner \(i\) is absent from \(B_R(p)\).
This is a local clearing criterion with no interface or connectedness
hypothesis. It excludes a wrong-label component even when the
component touches arbitrarily close parts of the same label.

There is an effective way to obtain both inequalities from centered
simplex proximity. Let \(\delta=\gamma_2(A\ne T)\), where \(T\) is a
centered labeled regular simplex, and put
\[
 \ell=\sqrt\delta+s\sqrt{8\log(1/s)},\qquad R=4\cdot10^6\ell .
\]
If \(B_{3R}(p)\subset B_{1/2}\) and its distance from the reference
cell \(T_i\) exceeds \(\ell\), then the actual label \(i\) is
absent from \(B_R(p)\). Exact pure regions follow away from all
reference rays, and along a reference ray away from the core
this clears the spectator while retaining its two adjacent labels.
Representing the actual binary interface by a graph requires an
additional argument.

## The chain forced by a positive label

Use the strict winner representative of \(A\), which agrees with its
ordinary cells up to null sets. The adjusted pair-score differences
are real analytic and cannot vanish identically, since the OU
operator is injective and the indicators have equal positive masses. The prices
satisfy \(\beta_i>-1/12\) by the
[volume-price comparison for small islands](THREE_CELL_BALANCED_AUXILIARY_ISLAND_EXCLUSION.md#ruling-out-very-small-enclosed-masses).
Thus \(U_i=T_r1_{A_i}>1/4\) on the strict winner set of
label \(i\).

Join points in that open winner set when their distance is
less than \(7s\), and consider the equivalence classes under
finite chains of these joins. These classes are relatively open
and countable. In fact each is open in the plane because
the containing strict winner set is open, and nonempty open
sets have positive Gaussian mass. If a class \(S\) that meets
\(B_R(p)\) were contained in \(B_{3R}(p)\), then its mass would
be positive and at most \(R^2/8000<1/50\). For almost every
\(x\in S\) and \(y\in A_i\setminus S\), their distance is at least
\(7s\); using \(|x|\le1/2\) gives \(|y-rx|>6s\).
The [balanced auxiliary island exclusion (NG6)](THREE_CELL_BALANCED_AUXILIARY_ISLAND_EXCLUSION.md#a-noise-scale-moat-exclusion-up-to-correlation-one)
rules out this class. Hence any chosen strict winner in
\(B_R(p)\) has a \(7s\)-step chain in the same label to an
endpoint outside \(B_{3R}(p)\).

For centers \(t_j=R+12s+24js\) up to \(2R-12s\), choose the
first point \(x_j\) on this chain whose radius about \(p\) reaches
\(t_j\). Its radius \(\rho_j\) belongs to \([t_j,t_j+7s)\).
The \(2s\)-ball about \(x_j\), and about any point on the
same circle, stays inside the band of radii \([t_j-2s,t_j+9s]\).
These bands are disjoint, lie in \(B_{3R}(p)\), and number at
least \(R/(30s)\) since \(R\ge120s\).

At \(x_j\) the conditional probability of leaving \(B_{2s}(x_j)\)
is less than \(e^{-(19/10)^2/2}<1/6\).
Indeed the center \(rx_j\) differs from \(x_j\) by
\((1-r)|x_j|<s/10\). The conditional Gaussian density is at
most \(1/(2\pi s^2)\). The score lower bound therefore shows
\[
                |A_i\cap B_{2s}(x_j)|>s^2/2,
\]
where bars denote Euclidean area. This is the only use
of the pointwise winner equation in the chain estimate.

Call a band good when its Euclidean area of label \(i\) is
at most \(Rs/12\). The density \(\phi_2\) is greater than
\(1/8\) on \(B_{1/2}\), so the total label area in all the bands
is at most \(R^2/1000\) by (NCW1).
Fewer than \(12R/(1000s)\) bands can be bad, leaving at least
\(R/(50s)\) good bands. If \(q\) is uniform on the circle
of radius \(\rho_j\) about \(p\), a fixed point belongs to
\(B_{2s}(q)\) with probability at most \(s/\rho_j\).
Indeed the allowed angular interval has half-length at most
\(\arcsin(2s/\rho_j)\), and \(\arcsin(u)\le\pi u/2\).
Averaging the area's indicator in a good band gives
\[
       \mathbb E_q |A_i\cap B_{2s}(q)|\le s^2/12.
\]
At \(x_j\) this area exceeds \(s^2/2\).
Continuity of ball translations now gives a ball \(D\) with
center on that circle having label \(i\) area exactly \(s^2/4\).

For every \(x\in A_i\cap D\), the ball of radius \(s\) centered
halfway between \(x\) and the center of \(D\) lies in \(D\)
and is within distance \(2s\) of \(x\).
It contains more than \(2.8s^2\) area of other labels.
For all such pairs \(|y-rx|\le2.1s\), so their joint density
is greater than \(1/(560s^2)\). This uses
\(\phi_2(x)>1/8\), \(e^{-2.1^2/2}>1/10\), and \(2\pi<7\).
Both ordered endpoint contributions count. Thus each good
band contributes more than \(s^2/400\) to the cut in (NCW1).
Summing over \(R/(50s)\) disjoint bands gives the contradiction.

## A signed midpoint comparison localizes the raw cut

Set \(e=\sqrt{2(1-r)}\). For the Gaussian pair,
\(W=Y-X\sim N(0,e^2I_2)\) is independent of
\(M=(X+Y)/2\sim N(0,(1+r)I_2/2)\).
Let \(D_0\) be a convex region at distance greater than
\(\ell>0\) from the reference cell \(T_k\).
For each ray separating \(T_i,T_j\), orient its unit normal
\(n\) from \(i\) to \(j\) and use its outward unit tangent \(v\).
Choose the three pairs in cyclic order, giving a distinct
label \(i\) for each ray. Let \(\eta_e(M)\) be the product
of two piecewise linear cutoffs: in the tangential coordinate
it is zero below \(2\ell\) and one above \(3\ell\); in the
absolute normal coordinate it is one up to \(\ell/2\) and
zero above \(\ell\). Each cutoff lies in \([0,1]\).
The products have Lipschitz bound \(3/\ell\) and disjoint
supports. The two products incident to label \(k\) vanish
on \(D_0\), since their rays belong to the closure of \(T_k\).

For an indicator vector \(F\), use the symmetric signed contrast
\[
 J_e(F)=\tfrac12\mathbb E\big[
       \eta_e(M)\operatorname{sgn}(n\cdot W)
              ((F_i-F_j)(X)-(F_i-F_j)(Y))\big].
\]
The residual of the disagreement indicator after subtracting
the three signed integrands is pointwise nonnegative.
If both endpoints lie in \(D_0\), then their midpoint also
lies there. At most the pair excluding \(k\) contributes.
For any disagreement between \(k\) and another label, its
contrast difference has magnitude one, so the residual is
at least \(1/2\). Consequently
\[
 \tfrac12 N_r^k(A;D_0)\le (1-S_r(A))-\sum_e J_e(A).
\]
For \(T\), on \(|W|\le\ell\), any midpoint in a cutoff support
has both endpoints within the binary sectors of its ray.
The signed test there is nonnegative. Moreover any pair
with different simplex labels, \(|W|\le\ell\), and
\(|M|\ge4\ell\) crosses a ray whose cutoff is one:
the midpoint's normal coordinate has absolute value at
most \(\ell/2\), and its tangential coordinate exceeds
\(3\ell\). Thus the signed test equals one on such a pair.

For a crossed ray with \(|M|<4\ell\), the tangential
coordinate lies in \([-4\ell,4\ell]\) and the absolute
normal coordinate is at most \(|n\cdot W|/2\).
The independent midpoint coordinates have density bounded
by one and are independent of \(W\). The probability of
this event is at most \(8\ell\,\mathbb E|n\cdot W|\)
per ray. On \(|W|>\ell\) the residual disagreement minus
signed calibration is at most two. It follows that
\[
 1-S_r(T)-\sum_e J_e(T)
                    \le24\ell e+2\exp[-\ell^2/(2e^2)] .
\]

It remains to compare the tests for \(A\) with those for \(T\).
Interchanging \(X,Y\) makes the sign in the integrand odd,
so the difference of each test is
\[
 \int [(1_{A_i}-1_{A_j})-(1_{T_i}-1_{T_j})](x)
         \mathbb E[\eta_e(M)\operatorname{sgn}(n\cdot W)\mid X=x]
           \,d\gamma_2(x).
\]
Conditional on \(X=x\), \(W=-(1-r)x+sZ\). First hold the
cutoff at its value at \(x\); the absolute conditional
mean of the sign is at most \(s|x|\) by the one-dimensional
normal density bound. The cutoff variation costs at most
\[
 \frac3{2\ell}\mathbb E[|W|\mid X=x]
                  \le\frac{3s^2}{2\ell}|x|+\frac{3s}{\ell}
\]
using \(\mathbb E|Z|\le2\).
The sum of absolute changes in the three pair contrasts
is four times the mismatch indicator. Since
\(\int_{\{A\ne T\}}|x|\,d\gamma_2\le\sqrt{2\delta}\),
maximality \(S_r(A)\ge S_r(T)\) now gives
\[
 \frac{N_r^k(A;D_0)}{2s}
 \le 48\ell+
       \frac{2\exp[-\ell^2/(2e^2)]}{s}
       +4\left(1+\frac{3s}{2\ell}\right)\sqrt{2\delta}
       +\frac{12\delta}{\ell}.                              \tag{NCW2}
\]
Here \(e\le2s\) was used on the first term.

For \(\ell=\sqrt\delta+s\sqrt{8\log(1/s)}\), we have
\(e^2\le2s^2\), \(\ell\ge s\), and the right side is at
most \(80\ell\). The exponential term, in particular, is
at most \(2s\). Take \(D_0=B_{3R}(p)\) and
\(R=4\cdot10^6\ell\), so \(160\ell<R/20000\).
This gives the label cut hypothesis in (NCW1). The reference
cell \(T_k\) is absent from \(D_0\), so the actual mass of
\(k\) there is at most \(\delta\le R^2/8000\).
Applying (NCW1) clears the label \(k\) from \(B_R(p)\).

## Pointwise width entry on a shrinking annulus

Write \(w=3R+\ell\) for the tube width in the composed estimate.
For physical radii \(u\) with \(18w\le u<1/2-3R\), the actual
circular widths all belong to \([1/4,\,5/12]\) for almost every
\(u\). Indeed the confinement puts all mismatch on that circle
within distance \(w\) of the three reference rays. Each ray
can contribute at most \(2\arcsin(w/u)\) in radians, because
\(u>w\) makes the backward half of its supporting line
irrelevant. The assignments within these strips can have arbitrary angular shape. Using \(\arcsin(v)\le\pi v/2\), the total angular mismatch
fraction is at most \(3w/(2u)\le1/12\). This bounds the change
of each label width from \(1/3\).

At every point \(x\), at least one of the three reference sectors
is at distance at least \(\sqrt3\,|x|/2\): among the three sector
bisectors one makes angle at least \(120^\circ\) with \(x\),
so even its nearest bounding ray is at angle at least \(60^\circ\).
For \(4R\le |x|<1/2-3R\), that sector is farther than \(\ell\)
from \(B_{3R}(x)\). Thus no junction with all three strict
winning phases can occur in a neighborhood of \(x\).
On any reference ray in this range, the two sectors incident
to it may both remain and the spectator is absent from \(B_R(x)\).

## A local cut lower bound at every interface

A sufficiently small cut alone forces purity. Under the same
scale and location hypotheses \(R\ge120s\) and
\(D=B_{3R}(p)\subset B_{1/2}\), let
\(N_r(A;D)=\Pr_r\{X,Y\in D,\ A(X)\ne A(Y)\}\) be the total
ordered cut. If
\[
                        N_r(A;D)<\frac{sR}{3\cdot10^6},         \tag{NCW4}
\]
then \(A\) is constant almost everywhere in \(B_R(p)\).
Equivalently, if two different strict winning labels occur in
\(B_R(p)\), its concentric triple-radius disk has normalized
cut at least \(R/(3\cdot10^6)\). This needs neither a reference
orientation nor a prior bound on the mass of either label.

To prove this, take \(n=\lceil6R/s\rceil\le7R/s\).
For \(x,y\in D\), let \(z=(y-x)/n\) and \(x_j=x+jz\).
The segment stays in \(D\) and every step has length
at most \(s\). For label indicator \(f_i=1_{A_i}\), integrate
the scalar triangle inequality along the chain. For each
step the change of variables \((x,y)\mapsto(x_j,z)\) has
inverse Jacobian \(n^2\), and its image is contained in the
set of \((u,z)\) with \(u,u+z\in D,\ |z|\le s\). Thus
\[
 \iint_{D^2}|f_i(x)-f_i(y)|\,dx\,dy
 \le n^3\iint_{D^2,\ |x-y|\le s}|f_i(x)-f_i(y)|\,dx\,dy .
\]
On these latter pairs \(|y-rx|\le1.1s\) and the Gaussian
pair density exceeds \(1/(120s^2)\), since
\(\phi_2(x)>1/8,\ 2\pi<7,\ e^{-1.1^2/2}>1/2\).
Consequently, if \(a_i=|A_i\cap D|\),
\[
                2a_i(|D|-a_i)\le 41160 \frac{R^3}{s}N_r(A;D).
\]
When \(a_i\le|D|/2\), use \(|D|=9\pi R^2>27R^2\)
and \(\gamma_2(A_i\cap D)\le a_i/(2\pi)\) to conclude
\(\gamma_2(A_i\cap D)\le255(R/s)N_r(A;D)\).
At least two labels have \(a_i\le|D|/2\).
Under (NCW4) each has mass below \(R^2/8000\)
and satisfies the cut hypothesis in (NCW1) because each
individual label cut is bounded above by the total.
Applying (NCW1) to both labels leaves a single phase on \(B_R(p)\).

In particular, with the midpoint disagreement measure
\(\mu_s(B)=s^{-1}\Pr_r\{(X+Y)/2\in B,\ A(X)\ne A(Y)\}\),
one has \(\mu_s(B_{3R}(p))\ge R/(3\cdot10^6)\) whenever
two strict winners occur in \(B_R(p)\). Convexity of the
observation disk puts the midpoint of every counted pair
inside it. At a fixed mesoscale this converts any local
upper cut bound below the displayed fraction into exact
phase exclusion, even if an unwanted component was not
recognized in the original comparison.
