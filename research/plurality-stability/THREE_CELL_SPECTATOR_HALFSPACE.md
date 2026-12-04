# Automatic spectator exclusion in a forward halfspace

Let \(A\) be a balanced ordinary planar partition that assigns
the winners of \(T_r1_{A_i}-\beta_i\), with centered prices.
Let \(T\) be any centered regular simplex orientation and put
\(D=\gamma_2(A\ne T)\). Assume
\[
             r\in[.90,.95],\quad 0<D\le3/200000.
\]
Write \((z,t)\) for orthonormal coordinates on an outgoing ray
of the reference pair \(i,j\), oriented with \(t>0\) into \(T_i\).
The remaining label \(k\) is never an adjusted-score winner at
a point with \(z\ge60D\). This is a pointwise score statement.
It applies to each of the three pair rays in the same orientation.
In particular, (CY7)'s reverse angular condition is automatic.
Indeed the source \(F_{ik}\) has assigned label \(k\) and its
\(ij\) projection is at most \(60D\). The source \(F_{kj}\)
already has \(ij\) projection at most zero because it lies in
\(T_k\). Apply this in each cyclic order.

The case \(D=0\) is already the reference partition. Outside
the triangle \(\{x:x\cdot\tau_e\le60D\ \text{for all three
outgoing reference directions }\tau_e\}\) there are no triple
score ties. The triangle lies in \(B_{120D}\), because some
outgoing direction has projection at least \(|x|/2\).
Every \(ij\) interface lies in
\[
      z\ge-120D,\qquad |t|\le (z+120D)/\sqrt3.
\]
Indeed each of its two labels is a score winner there.
The halfspace exclusions for the two other outgoing rays give
\(-z/2+\sqrt3\,t/2\le60D\) and
\(-z/2-\sqrt3\,t/2\le60D\), respectively.
The claim gives binary support in the forward halfspaces.
The contraction below gives exactly one genuine triple on the
whole plane. The binary exterior also constrains circular interfaces.
[Global polar chart](THREE_CELL_GLOBAL_POLAR_CHART.md)

## Compact spectator seed

Write \(a=.90\), \(b=.95\), \(\sigma_u=\sqrt{1-u^2}\),
\(D_0=3/200000\), and \(P=26D\).
By (BW1)–(BW2) each contrast price is bounded in
absolute value by \(P\), and the positive signed score error
for a single label is at most \(D\,e^{|x|^2/2}/(2\sigma_b^2)\).
The latter uses exact balance, which bounds the Gaussian
incoming transfer mass to that label by \(D/2\).
A score winner has raw score at least \(1/3-2P/3\).
For this, the maximum adjusted score is at least \(1/3\),
and each centered price is at least \(-2P/3\).

The reference spectator is the wedge \(z\le-|t|/\sqrt3\).
Its raw score at \(x=(z,t)\) is
\[
  \mathbb E\Phi\!\left(-rz/\sigma_r-
                 |Z+rt/\sigma_r|/\sqrt3\right),
       \qquad Z\sim N(0,1).
\]
The law of \(|Z+m|\) is stochastically increasing in \(|m|\),
as follows by differentiating its symmetric interval probabilities.
The reference score is therefore no larger than its value at
\((z,0)\), and decreases with \(z\).
At \((0,0)\) it equals \(1/3\). Compare to \((60D,0)\)
and integrate the difference of the two distribution functions
over \(|Z|\le1\). The drop is at least
\[
 60D\,\frac{a}{\sigma_a}
       \phi\left(\frac{60bD_0}{\sigma_b}+\frac1{\sqrt3}\right)
                 \Pr(|Z|\le1).
\]
At \(|x|\le1\) this exceeds the possible score error
\(D e^{1/2}/(2\sigma_b^2)\) plus \(2P/3\)
by more than \(2.72D\). Thus the spectator loses throughout
the unit disk when \(z\ge60D\).

At \(1\le |x|\le18/5\) and \(z\ge0\), the larger inward
distance toward the complement of the spectator wedge is at least
\((\sqrt3\,z+|t|)/2\ge |x|/2\).
The spectator reference score is at most
\(\overline\Phi(a/(2\sigma_a))\), since the entire wedge lies
behind that more distant pair line. Adding the maximum
single-label error on \(B_{18/5}\) gives less than \(.202\),
below the actual winner floor. We have excluded the spectator
in \(B_{18/5}\) for all \(z\ge60D\).

## A pure ball seed and its propagation as a full ball

Put \(B=21/20\). Take a unit direction \(\omega\) in a reference
sector whose angle from either bounding ray is at least
\(30^\circ\). It has inward projection at least \(1/2\) along
both sector normals. For every \(R\in[27/10,3]\)
the closed ball \(B_B(R\omega)\) has this sector's label as
strict adjusted-score winner.

For this, every point \(y\) in such a ball has distance
\(d\ge R/2-B\ge .30\) to both bounding lines, measured
inward. Its larger distance to the two lines is at least
\(\sqrt3|y|/2\), by the sector angles.
If the smaller distance is \(d_{\min}\) and the larger is
\(d_{\max}\), union bounding the two failed conditions for
the reference source label gives all its pair contrasts the
lower bound
\[
 1-2\overline\Phi(r d_{\min}/\sigma_r)
      -\overline\Phi(r d_{\max}/\sigma_r).
\]
Each opposing reference cell lies behind its corresponding
pair line. Its own conditional probability is at most the
tail at that distance, which is bounded above by the tail
at the smaller distance. On \(|y|\le79/20\) use the
depth lower bound \(.30\) and the radius lower bound
\(27/10-B\). This beats \(P+D e^{|y|^2/2}/\sigma_b^2\)
by more than \(.086\) at the worst \(D_0\).

For \(|y|\ge79/20\) write \(y=R\omega+w\), \(|w|\le B\).
Then
\[
 w\cdot\omega\ge\frac{(79/20)^2-R^2-B^2}{2R}
          \ge u_0=\frac{(79/20)^2-3^2-B^2}{6}>0.
\]
The first lower bound decreases in \(R\in[27/10,3]\).
For either inward unit normal \(n\), \(n\cdot\omega\ge1/2\),
so
\[
 n\cdot y\ge27/20+u_0/2-(\sqrt3/2)\sqrt{B^2-u_0^2}.
\]
This follows by decomposing \(w\) along \(\omega\) and its
orthogonal complement. With this depth, radius at least \(79/20\)
in the favorable Gaussian tail, and \(|y|\le3+B\) in the score
error, the winning margin is greater than \(.433\).

If \(B_B(q)\) has a pure label, then \(B_B(q/r)\) has that
same strict winner at every point. Indeed for any
\(x\in B_B(q/r)\) the conditional center \(rx\) is within
\(rB\) of \(q\). Under \(N(rx,\sigma_r^2 I_2)\) the mass of
\(B_B(q)\) is minimized at a center distance \(rB\),
by isotropy and the monotonicity of the one-dimensional
symmetric interval probability, after conditioning on
the perpendicular coordinate. Write \(P_r\) for this minimum.
The directed check gives \(P_r>.5025\) throughout the band.
Thus the pair score margin after price adjustment is at least
\(2P_r-1-26D_0>0\). This proves the full ball propagation,
including at its boundary.

For the retention check put \(L=B^2/(2\sigma_r^2)\) and
\(m=r^2B^2/(2\sigma_r^2)\). The radial Gaussian integral
gives
\[
 P_r=\sum_{j\ge0}e^{-m}\frac{m^j}{j!}
      \left(1-e^{-L}\sum_{\ell=0}^j L^\ell/\ell!\right).
\]
For example, expand the angular exponential density after
translation of a planar standard Gaussian and integrate the
even powers. The angular integral is the power series
\(\sum_{j\ge0}(m u)^j/(j!)^2\), where \(u\) is the
squared normalized output radius divided by two.
Integration against \(e^{-u}\,du\) on \([0,L]\) gives
the displayed formula. The probability increases in \(L\)
and decreases in \(m\). The bracket decreases in \(j\),
and the Poisson law with parameter \(m\) increases
stochastically in \(m\). For each interval of length \(1/5000\)
in \(r\), use \(L\) at the left endpoint and \(m\) at the
right endpoint, then retain degrees \(j\le25\).
Every omitted term is nonnegative.

Base balls on each eligible direction have centers at every
radius in \([27/10,3]\). Repeated propagation supplies a pure
ball at every larger center on that direction. In fact for
each such radius \(s\) there is an integer \(n\ge0\) with
\(r^ns\in[27/10,(27/10)/r]\subseteq[27/10,3]\).
For \(60D\le z\le31/10\) and \(|x|>18/5\), the angle
from the outgoing \(ij\) ray lies between
\(\arccos((31/10)/(18/5))>30^\circ\) and \(90^\circ\)
on either side, since \(z\ge0\).
Its direction is therefore an eligible one in the neighboring
sector, and its own center belongs to a propagated pure ball.
Together with the compact seed this excludes label \(k\)
on the entire infinite slab \(60D\le z\le31/10\).

## Advancing the spectator slab without a radial cutoff

Suppose \(k\) is excluded almost everywhere on the whole
slab \(60D\le z\le Z_0\), where \(Z_0\ge31/10\).
At any observation \(Z_0\le z\le Z_0+1/100\),
the raw score of \(k\) is bounded by the conditional
probability of leaving the old slab. Uniformly for those \(z\)
this is at most
\[
 \Phi\!\left(\frac{60D-r Z_0}{\sigma_r}\right)+
 \overline\Phi\!\left(\frac{(1-r)Z_0-r/100}{\sigma_r}\right).
\]
Both terms decrease as \(Z_0\) grows.
At \(Z_0=31/10\), the first term decreases in \(r\),
and the second increases in \(r\), by differentiation
of their standardized thresholds.
Using \(D=D_0\) and opposite endpoints in the two terms
gives a joint upper bound below \(.321\).
This is below the winner floor for every \(D\le D_0\).
The exclusion extends by another \(1/100\), so induction
gives the claimed whole-halfspace result.

The bound on the positive spectator sources in (CY7) now holds
on the full halfspace. The forward corridor and mass conditions
remain separate.

## A single triple in the whole plane

Let \(F(x)\) be the actual adjusted pair map of the contrasts
\(1,3\) and \(2,3\), and \(J_0\) the reference Jacobian at the
origin. The lower singular value of \(J_0\) is at least
\(j_0=3a/(4\sqrt\pi\,\sigma_a)\), by the regular sector
centroids. The norm of the reference pair-map Hessian is
at most \(2b^2/\sigma_b^2\). Indeed the directional Gaussian
second derivative multiplies the bounded reference contrast
by \(r^2/\sigma_r^2\) times
\((u\cdot Z)(v\cdot Z)-u\cdot v\), whose squared expectation
is at most two for unit directions \(u,v\). Combine the
two contrast coordinates in Euclidean norm.

For a signed contrast error \(C\) the unit directional
derivative is bounded at \(|x|\le c\) by
\[
  \frac{2D e^{c^2/2}}{\sigma_b^2}
                   \left(c+\frac{e^{-1/2}}{\sigma_b}\right).
\]
The conditional Mehler kernel relative to Gaussian measure
is \(\sigma_r^{-2}\exp(|x|^2/2-r^2|y-x/r|^2/(2\sigma_r^2))\).
Its derivative inserts the signed projection of
\(x+(r/\sigma_r^2)(y-x/r)\); bounding the latter factor
against its Gaussian gives the estimate since
\(\int |C|\,d\gamma_2\le2D\).
For \(c=1/100\), the reference Hessian bound and two signed
derivative bounds make the map \(x\mapsto x-J_0^{-1}F(x)\)
Lipschitz with constant less than \(.22\) on the closed ball.
Its displacement at zero is bounded by
\(\sqrt2D(26+\sigma_b^{-2})/j_0<.00089\) by (BW1)–(BW2).
It contracts the ball into itself and has a unique fixed
point. The pair map has rank two there, so all three strict
winner regions abut this point. Every other triple would
have to lie in the triangle in \(B_{120D}\subset B_c\),
which is already covered by the contraction.

[Balanced winner scores and price bounds](THREE_CELL_BALANCED_WINNER_DEPTH.md)
· [Directed replay](check_three_cell_spectator_halfspace.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_spectator_halfspace.py
~~~
