# A nearby triple cluster forces a thin bounded component

Let \(V_i\) be three real \(C^2\) scores whose strict winners
carry an ordinary planar three-cell partition up to null sets.
Let \(H>0\) bound the operator norm of the Hessian of every
pair contrast \(F_{ij}=V_i-V_j\) on the chart described below.
Suppose \(p,q\) are distinct genuine triple junctions at distance
\(\delta\), and each of the three pair gradients at \(p\) has norm
at least \(c>0\). Assume \(H\delta\le c/64\).
Use coordinates \((s,t)\) with \(p=(0,0)\), \(q=(\delta,0)\);
the Hessian bound is needed only on
\([0,\delta]\times[-2\delta,2\delta]\).

If there is a third genuine triple junction strictly between
the endpoint projections in this rectangle, the label whose
transverse derivative at \(p\) is the middle one has a bounded
strict-winner component of ordinary Lebesgue area at most
\[
                        \frac{H\delta^3}{3c}.               \tag{JL1}
\]
In particular this holds for any three distinct genuine triple
junctions of diameter \(\delta\) by choosing a diameter pair
as \(p,q\). The same conclusion holds for two transverse
junctions \(p,q\) of the same index in any one fixed orientation
of the physical and label planes.

To prove this, let \(e=(q-p)/\delta\) and let \(n\) be the
unit coordinate vector in the \(t\) direction. The two endpoint
equalities and Taylor's formula give
\[
 |\partial_e F_{ij}(p)|\le H\delta/2,\qquad
 |\partial_n F_{ij}(p)|\ge\sqrt{c^2-(H\delta/2)^2}>3c/4 .
\]
Thus the three \(\partial_nV_i(p)\) are strictly ordered.
Write their labels as \(L,M,U\) in increasing order.
The distance from \(p\) to any point of the rectangle is
less than \(3\delta\), so the derivatives of the three ordered
contrasts \(V_U-V_L,\ V_M-V_L,\ V_U-V_M\) are all at least
\(c/2\) in the \(t\) direction throughout the rectangle.

For each such contrast the equalities \(F(0,0)=F(\delta,0)=0\)
and the bound on \(\partial^2_s F\) give by linear interpolation
\[
             |F(s,0)|\le \frac H2 s(\delta-s).
\]
For example, the functions \(F(s,0)\pm Hs(\delta-s)/2\)
are respectively concave and convex for the plus and minus
choices, and vanish at the endpoints. Strict transverse
monotonicity then supplies unique equality graphs throughout
\([0,\delta]\), all contained in
\[
                  |t|\le (H/c)s(\delta-s).                  \tag{JL2}
\]
These bounds lie strictly inside the vertical interval of
the rectangle. The graphs are continuous up to the endpoints
and \(C^2\) in its interior by the implicit function theorem.

Let \(t=\gamma(s)\) be the equality graph for \(U,L\), and
set \(Q(s)=V_M(s,\gamma(s))-V_L(s,\gamma(s))\).
The label \(M\) wins inside the rectangle at a given \(s\)
exactly when \(Q(s)>0\) and \(t\) lies strictly between
the \(M,L\) and \(U,M\) equality graphs, in that order.
Indeed one of these two contrasts increases and the other
one must have negative sign for the middle label to win.
At \(t=\gamma(s)\) their values are \(Q(s)\) and \(-Q(s)\).
The claim follows from their strict transverse monotonicity.

A third genuine tie in the rectangle with interior \(s\)
lies on \(\gamma\). Genuine means there are strict wins of
\(M\) arbitrarily close, so \(Q\) is positive somewhere in
\((0,\delta)\). When the diameter pair is chosen among three
distinct points, the third projects strictly between the
endpoints, since otherwise its distance to one endpoint
would exceed \(\delta\). It has \(|t|\le\delta\).
For the same-index two-junction case, along \(\gamma\) the
Jacobian determinant of the ordered score map
\((V_M-V_L,V_U-V_L)\) is
\(\partial_t(V_U-V_L)Q'(s)\).
The same fixed orientation change applies at both endpoints,
so \(Q'(0)\) and \(Q'(\delta)\) have the same nonzero sign.
One of the two inward sides of the interval then has \(Q>0\).

Choose a connected component \((a,b)\) of the set
\(\{s\in(0,\delta):Q(s)>0\}\). Both endpoints have \(Q=0\),
including when one is an endpoint of the whole chart interval.
The closed region between the two middle-label wall graphs
over \([a,b]\) is contained in the rectangle and the two
graphs meet at each endpoint. Its interior lens is open
and connected. Its entire boundary consists of non-strict
wins of \(M\), including the two endpoints, since there is
an actual tied score on every graph. Hence the lens is both
open and closed relative to \(O_M\), and is a global bounded
component of that strict-winner set. A path in \(O_M\) cannot
leave it across a chart side. At either endpoint there are
strict \(M\) points approaching from inside the lens and
strict \(U,L\) points approaching from opposite transverse
sides, by the strict ordering of the contrast derivatives.
Thus both endpoints are genuine triple junctions.
The lens width is at most \(2(H/c)s(\delta-s)\); integrating
over \([0,\delta]\) yields (JL1).

### A contracted source outside the lens

For an actual balanced maximizer on a compact positive
correlation band, let \(D,m_0>0\) be any uniform source
radius and positive area threshold as in (PP2).
In a central compact disk with the stated maximal-tie
gradient separation, \(c\) can be the uniform lower bound
there. That estimate includes dormant maximal ties and
so remains valid through collision limits. A finite explicit
Hessian upper bound valid everywhere is
\[
                    H=\frac{2u^2}{1-u^2},
\]
where \(u<1\) is the upper correlation endpoint. Indeed for
a unit direction \(v\), a directional second derivative of
\(T_r(1_{A_i}-1_{A_j})\) has magnitude at most
\(r^2\mathbb E|Z^2-1|/(1-r^2)\le2r^2/(1-r^2)\), with \(Z\)
a scalar standard Gaussian. Taking the supremum over \(v\)
gives the Hessian operator norm.

For either lens endpoint \(z\), the middle label must have
area at least \(m_0\) in \(B_D(rz)\). Subtracting the entire
lens leaves at least
\[
     m_0-\frac{H\delta^3}{3c}
\]
of that label in the contracted ball outside the lens. For
\(\delta\le(3cm_0/(2H))^{1/3}\) this is at least \(m_0/2\).
Consequently a cluster satisfying either junction condition
cannot be supported by this one middle-label component in
either contracted ball. This excludes isolated small clusters
with the indicated third-phase absence outside the lens.
No orientation change or connectedness of the entire network
is assumed. The estimate alone permits an external component
of the middle label to recur at the contracted scale.

[Gradient separation at every maximal tie](THREE_CELL_CENTRAL_INTERFACE_COMPACTNESS.md#uniform-separation-at-every-maximal-tie)
[Contractive phase recurrence, PP2](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#contractive-recentering-and-isolated-ends)
