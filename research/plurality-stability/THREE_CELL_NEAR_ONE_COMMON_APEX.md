# A single genuine junction on bounded regions near one

For each fixed \(M\ge1\), at sufficiently high positive correlation
any actual balanced planar three-cell maximizer has exactly one
genuine triple junction in \(B_M\) and no binary loops contained there. In the shrinking triangle selected in the
[binary collar network comparison](THREE_CELL_BINARY_COLLAR_NETWORK.md#selecting-the-three-tagged-cuts-near-the-center),
its essential interface consists of exactly three arcs from that
junction to the three boundary tags. In particular there are no
interior cycle components, additional junctions or tag changes on
these arcs. The correlation threshold may depend on the bounded region.

The proof uses coarse convergence to the simplex, the local
Euclidean minimizing classifications, and balanced island clearing.
The embedded graph conclusions follow before the final relative
Gaussian comparison. The additional input is convergence of local
noise energies of
mesoscopic minimizing blow-ups. Without this input, an actual
junction could carry a label of vanishing area in its limiting
window.

Write \(e=\sqrt{2(1-r)}\) and \(s=\sqrt{1-r^2}\), so \(s/e\to1\).
Along any sequence \(r_n\uparrow1\) align coarse simplex fits.
Their Gaussian mismatch tends to zero by the near-one coarse
compactness result. The actual center points used below remain in
a bounded physical disk. The
[uniform local replacement transfer](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md#transfer-to-actual-gaussian-maximizers)
then applies. In particular, at positions \(x_n+q_n x\), for
\(q_n\to0\) and \(q_n\ge e_n\), the label profiles are almost
minimizers on every fixed comparison ball of the Euclidean cut
with Gaussian deviation \(\delta_n=e_n/q_n\), normalized by
\(1/\delta_n\). The errors tend to zero on every such ball.
Indeed the physical volume differences are \(O(q_n^2)\),
remote volume repair costs \(O(e_n q_n^2)\), and normalization
uses \(e_n q_n\). On fixed scaled regions the midpoint weight
can be flattened as in that transfer. It is not necessary to
control the original interfaces there.

For \(q_n=e_n\), local limits are ordinary free-volume
unit-Gaussian cut minimizers, and the microscopic classification
gives a constant phase, a binary halfplane or a regular tripod.
For \(q_n/e_n\to\infty\), the mesoscopic compactness and
comparison give these same models for the free-volume perimeter
limit. These are the two
[local minimizing classifications](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md).
In the perimeter case the applicable primary classification is
Theorems 4.2 and 4.5 of [Novaga, Paolini and Tortorelli](https://arxiv.org/pdf/2312.13709).
Each nonempty phase of the free-volume minimizing limit has infinite
area by the volume-growth argument in the mesoscopic test.
In both cases we pass to strong label \(L^1_{\rm loc}\) convergence.
For fixed noise deviation this follows by purification of the
weak limit as in the microscopic test.

## Mesoscopic energy convergence and persistence of true ties

Here \(\delta_n\downarrow0\) and \(u_n\to U\) locally in label
\(L^1\). Use \(J_\delta(f;B_R)\) for the normalized Euclidean
cut on pairs with at least one endpoint in \(B_R\), as in the
mesoscopic test. For a fixed \(R>0\) and \(\eta>0\), compare
to the partition equal to \(U\) in \(B_t\) and \(u_n\)
outside it, with \(t\in[R,R+\eta]\).
The excess of its energy on those pairs over \(J_{\delta_n}(U;B_t)\)
is bounded by the interactions from the inside to mismatched
outside endpoints, counted in both orders. Average over \(t\).
For a pair \((x,y)\) the range of radii on which it crosses
has length at most \(|x-y|\). For the outside endpoint in
\(B_{R+2\eta}\), integrate the other endpoint using
\[
  \delta_n^{-1}\int G_{\delta_n}(x-y)|x-y|\,dx=\mathbb E|Z|,
  \qquad Z\sim N(0,I_2).
\]
The averaged error from this part is at most \(2\mathbb E|Z|\)
times \(\|u_n-U\|_{L^1(B_{R+2\eta})}/\eta\).
For the outside endpoint beyond \(B_{R+2\eta}\), its distance
from the inside point is at least \(\eta\). This part is at most
\(2|B_{R+\eta}|\delta_n^{-1}e^{-\eta^2/(2\delta_n^2)}\).
Both errors tend to zero. Choose a good radius for each \(n\)
and use almost minimality. By nonnegativity and nesting of the
one-endpoint cuts,
\[
               J_{\delta_n}(u_n;B_R)
                 \le J_{\delta_n}(U;B_{R+\eta})+o(1).
\]
The cut of the limiting model converges to
\(\sqrt{2/\pi}\mathcal P(U;B_{R+\eta})\), where
\(\mathcal P\) counts each interface once.
For these models this follows directly by integrating the
strips swept by each line or ray at a fixed displacement:
the strip width is the absolute normal displacement.
The ray endpoint contributes quadratic area, and the
normalized displacement has a Gaussian first moment.
No sphere has positive interface measure here.
Let \(\eta\) tend to zero. Combining with the usual localized
directional lower bound of the mesoscopic test gives
\[
            J_{\delta_n}(u_n;B_R)
                  \longrightarrow \sqrt{2/\pi}\,\mathcal P(U;B_R).
                                                               \tag{CA1}
\]
The same proof works for balls centered elsewhere.

For an individual label \(i\), let \(J_{\delta_n}^i\) be the
corresponding binary cut of its indicator. The half-sum of
these three cuts is \(J_{\delta_n}\). The localized
directional lower bound applies to each of the other
two labels separately. Thus when \(U_i\) is absent from
\(B_R\), (CA1) gives \(J_{\delta_n}^i(u_n;B_R)\to0\).
The conclusion also shows convergence of the local
nonnegative cut measures placed at the pair midpoint
to \(\sqrt{2/\pi}\) times interface length. To see this,
for a midpoint ball of radius \(R\) sandwich its
measure by the one-endpoint cuts at \(R-\eta\) and
\(R+\eta\), apart from pairs whose displacement
exceeds \(\eta\). Their restricted tails are \(o(1)\),
using the finite measure of the bounded midpoint or
endpoint ball and the Gaussian displacement tail.
Apply (CA1) and let \(\eta\) tend to zero.
Convergence on these balls and local boundedness give
convergence against compactly supported continuous tests.

Suppose now that \(q_n/e_n\to\infty\), \(x_n\to0\), and
that for each \(n\) there is an actual point of the closure
of strict label \(i\) with scaled position tending to \(z\).
Then \(z\) lies in the support of \(U_i\).
Otherwise take a fixed small ball \(B_{3R}(z)\) missing the
limiting label. In its physical copy the mass of \(A_i\)
is \(o(q_n^2)\). The ordered raw label-\(i\) cut with both
physical endpoints in that ball is \(o(e_nq_n)\), by the
vanishing of \(J_{\delta_n}^i\). Indeed the physical cut
after division by \(e_n q_n\) is the flat normalized kernel
times the bounded Gaussian midpoint density, and the
two-endpoint cut is bounded by the one-endpoint one.
Its radius \(R q_n\) is much larger than \(s_n\), and its
physical comparison ball lies in \(B_{1/2}\).
All hypotheses of
[label clearing (NCW1)](THREE_CELL_LOCAL_PHASE_CLEARING.md)
therefore hold for large \(n\). This excludes strict label
\(i\) from \(B_{R q_n}(x_n+q_n z)\), which contradicts the
given strict-winner support points. In particular, every
mesoscopic limit point of genuine triple junctions belongs
to the support of all three labels, and every mesoscopic
limit point of an actual \(i,j\) arc belongs to both
corresponding model supports.

## Uniqueness of the actual central triple

By the composed phase clearing, every genuine triple in
\(B_{1/4}\) belongs to a shrinking central disk. Existence
of one follows from the connected tagged network in the
shrinking triangle. If uniqueness failed along a sequence
\(r_n\uparrow1\), let \(p_n\ne p_n'\) be two genuine
triples in \(B_{1/4}\), and put \(d_n=|p_n-p_n'|\).
Both locations tend to zero.

First suppose \(d_n/e_n\) remains bounded along a subsequence.
Blow up at \(p_n\) by \(e_n\). The adjusted score maps
converge in \(C^1\) on fixed balls to the Gaussian scores
of the microscopic model. Indeed in scaled coordinates the
conditional center is \(r_n x-(1-r_n)p_n/e_n\), the
deviation is \(s_n/e_n\), and the centered prices tend to
zero. Strong local label convergence and Gaussian derivative
tails give the assertion. The limiting scores tie in all
three labels at the origin. A constant or binary halfplane
cannot have this tie since at least one score vanishes and
their sum is one. The tripod model has just one triple tie,
at its apex. For each of its pairs the full equality set is
the supporting line, by the strict convolution sign under
the reflection exchanging the two sectors. On that line the
normal derivative is strictly nonzero, by differentiating
the odd two-side convolution against the positive Gaussian
kernel. At the apex two independent pair normals therefore
give an invertible derivative for the map of two score
differences.

After passing to a limit of the scaled positions of \(p_n'\),
the triple equality forces that position to be the same apex.
The actual two-difference maps are injective in a fixed small
scaled neighborhood of the apex for all sufficiently large
\(n\). To verify this, let \(M\) be the invertible limiting
derivative at the apex, and choose a convex ball where the
operator norm of each actual derivative minus \(M\) is
strictly below the smallest singular value of \(M\).
The fundamental theorem of calculus along a segment gives
the claimed injectivity. This contradicts the two distinct
actual zeros in that ball.

In the other case pass to a subsequence with \(d_n/e_n\to\infty\)
and blow up at \(p_n\) by \(d_n\). The second scaled position
converges to a unit vector. By persistence, both it and the
origin belong to the supports of all three labels of the
limiting perimeter model. None of the three permitted models
has two such points. This is the second contradiction.

## Removing central binary loops

With one genuine triple and the three tagged crossings in the
shrinking triangle, parity puts all three boundary edges in
one graph component. Its only interior vertex is trivalent:
valence four and the three leaves would have odd total degree.
Thus this component consists of the three edges joining the
central junction to the boundary. All other components of
the finite interior graph are embedded, regular binary loops.

If such a loop \(C_n\) persisted along a sequence
\(r_n\uparrow1\), choose a point \(x_n\in C_n\) and let
\(d_n\) be its diameter. Both \(x_n\) and \(d_n\) tend to zero
by the shrinking triangle. Fix its pair tag \(i,j\) along a
subsequence. If \(d_n/e_n\) is bounded, use the microscopic
limit at \(x_n\). The two limiting scores must tie maximally
at the origin. Hence the pairs are the two labels of a
halfplane or two labels of a tripod. The corresponding limiting
equality set is a line, with nonzero normal derivative at
each of its points. These statements follow for a halfplane
from its scalar normal Gaussian cumulative function, and for
the tripod from reflection as above. On a fixed compact
scaled ball containing the hypothesized loops, score
convergence puts every loop point in a thin strip about
that equality line, where the normal derivative has fixed
strict sign. Each normal line can have at most one zero
in this convex strip inside the ball. A simple closed curve
cannot have this property. This rules out the bounded ratio.

For \(d_n/e_n\to\infty\), rescale at \(x_n\) by \(d_n\)
and extract a Hausdorff limit of \(C_n\). It is compact,
connected and has diameter one. Persistence of each
incident label puts it in the intersection of the supports
of \(U_i\) and \(U_j\). For the classified model this
intersection is a line or an incident tripod ray.
Consequently the loop limit contains a nondegenerate interval
in such a line or ray. Choose a closed subinterval of positive
length strictly inside its projection and avoiding the model
apex. Choose a fixed neighborhood of this interval on which
the model is the binary halfplane. Persistence, or directly
(NCW1) and a finite ball cover, clears the spectator throughout
a smaller fixed neighborhood for large \(n\). In fact
energy and mass convergence provide clearing on fixed balls
compactly contained in the binary-model region, and a
finite cover gives the uniform statement. Hence at every
actual tie sufficiently near the subinterval, (BP1) gives
a unique local graph of slope at most \(1/100\) in its own
normal frame in the noise square of half-width \(8\).
Its required support radius is a fixed multiple of \(e_n\),
and is available since \(d_n/e_n\to\infty\).

In scaled coordinates of this binary neighborhood, let \(n\)
be the normal from model \(i\) to model \(j\). Choose a smooth
nonnegative cutoff \(\eta\) equal to one around the
subinterval with support in the binary-model neighborhood,
and put \(g_n=1_{u_{n,i}}-1_{u_{n,j}}\). Consider the
normalized nonnegative signed residual
\[
 \frac1{\delta_n}\iint G_{\delta_n}(y-x)\eta((x+y)/2)
 \left[
  1_{\{u_n(x)\ne u_n(y)\}}
       -\tfrac12\operatorname{sgn}(n\cdot(y-x))(g_n(x)-g_n(y))
 \right]dx\,dy.                                               \tag{CA2}
\]
It tends to zero. The first term converges by (CA1) and the
subsequent midpoint-measure observation. For the second,
swap endpoints and subtract \(\eta(x)\) from the conditional
midpoint weight: the flat Gaussian sign has mean zero.
The resulting normalized coefficient of \(g_n(x)\) is
bounded by \(\operatorname{Lip}(\eta)\mathbb E|Z|/2\),
with uniformly vanishing integrable tails outside the
cutoff neighborhood as \(\delta_n\to0\).
Thus the signed term can be evaluated on the model in the
limit. Its signed calibration is exact on the model when
both endpoints remain in the binary region, and the
remaining pairs have vanishing Gaussian tail. This proves
the stated convergence of (CA2).

On the other hand, at each regular transverse section
within the chosen interval, the closed loop has oriented
crossing sum zero, with at least one crossing and therefore
a reverse crossing. Existence follows since the projections
of the loops cover the fixed subinterval for all large
\(n\), by their Hausdorff convergence. Their intersecting
points lie in the cutoff-one neighborhood for these
sections. The [local reverse-crossing test (BCN1)](THREE_CELL_BINARY_COLLAR_NETWORK.md#a-uniform-charge-for-each-reverse-crossing)
uses two small balls within the unique local noise graph.
For the Euclidean kernel it gives a lower bound
\(c\delta_n^2\) for the unnormalized residual, with a
fixed \(c>0\). Use the
flat Gaussian pair density rather than the physical
Gaussian marginal. Pack sections separated by
\(4\delta_n\), using the fact that nonregular sections
have measure zero. The resulting pair regions are disjoint.
There are at least \(c'/\delta_n\) chosen sections for
some fixed \(c'>0\), so (CA2) is bounded below by \(cc'>0\).
This contradiction removes every extra central loop.


## Phase clearing on any fixed bounded physical disk

The restriction to \(B_{1/2}\) in the earlier clearing estimate
can be removed with constants depending on a fixed \(M\ge1\).
Here is a version that suffices for the compactness arguments.
Let
\[
 c_M=e^{-M^2}/30,\quad Z_M=4e^{M^2/4},\quad
 \Lambda_M=10(1+M),\quad
 m_*=\min\{10^{-4},(c_M/(36Z_M))^4\}.
\]
For \(r\ge9/10\), a nonnull \(S\subset A_i\cap B_M\)
of Gaussian mass \(m\le m_*\) cannot have
\(|y-rx|\ge\Lambda_M s\) on its entire own-label recurrence
\(S\times(A_i\setminus S)\), up to null sets. This uses only
the existing exact auxiliary exchange (NG3) and has no
proximity hypothesis.

To verify it, let \(z=s/\sqrt m\).
If \(z\ge Z_M\), the completed-square Mehler bound and
the separation give \(U_i\le1/16+\exp(-\Lambda_M^2/2)<1/4\)
on \(S\). This contradicts the actual winner lower bound
\(U_i>1/4\) from volume-price support. If \(z<Z_M\), the
[relative widened-kernel and local cut bounds (FI3), (FI4)](THREE_CELL_FINITE_LABEL_ISLAND.md#relative-interaction-across-a-gap)
give \(3C<L/4\) and \(L\ge c_M m\min(1,z)\), with \(C,L\)
the same-label interaction and own cut used in (NG3).
Drop the favorable terms there to bound its right-hand side
by \(3mh\), where \(h\) is the relative cut of the auxiliary
halfspace of mass \(\lambda=3m/(1+3m)\).
Writing \(a=\overline\Phi^{-1}(\lambda)>1\), the halfspace
integral (NG4), \(\arccos r\le s/r\) and Mills' inequality
give \(h\le s(a+1/a)\).
Also \(\lambda\ge m\), and the elementary Gaussian exponential
tail gives \(a\le\sqrt{2\log(1/m)}\).
Since \(\log(1/m)\le m^{-1/2}\), this yields
\(\sqrt m(a+1/a)\le3m^{1/4}\). Consequently
\[
 3mh\le 9 Z_M m^{1/4}m\min(1,z)
              \le (c_M/4)m\min(1,z).
\]
This contradicts \(L-3C>3L/4\).

For a local clearing criterion put
\[
 H=M+2,\quad D=\Lambda_M+M+1,\quad P=D+H,\quad
 \phi_M=(2\pi)^{-1}e^{-M^2/2},\qquad
 b_M=\frac{\phi_M}{64HP},\quad
 k_M=\frac{\phi_M e^{-(2H+M)^2/2}}{64\pi P}.
\]
If \(B_{3R}(p)\subset B_M\), \(R\ge8Ps\), and
\[
 \gamma_2(A_i\cap B_{3R}(p))\le\min(m_*,b_M R^2),\qquad
                    N_r^i(A;B_{3R}(p))<k_M sR,                \tag{CA3}
\]
then strict label \(i\) is absent from \(B_R(p)\).
Here are the changes in the proof of (NCW1).
Take classes of strict own-label points connected by joins
shorter than \(Ds\). A class staying in \(B_{3R}(p)\)
would satisfy the forbidden own-label separation, since
\((1-r)|x|\le Ms\). A chain leaving the ball therefore
exists. Use radial sampling targets
\(R+2Ps+4Pjs\) up to \(2R-2Ps\). The first chain point
crossing a target lies within \(Ds\) in radius, so the
balls of radius \(Hs\) on its circle stay within the
corresponding disjoint band of radius \(Ps\) about the
target. There are at least \(R/(8Ps)\) bands.

At the selected winner point the probability of leaving
its ball of radius \(Hs\) is at most \(\exp(-2)\), since
the conditional drift is at most \(Ms\). The score floor
\(1/4\) and conditional density at most \(1/(2\pi s^2)\)
give more than \(s^2/2\) area of label \(i\) in that ball.
Call a band good when its total label-\(i\) area is at most
\(Rs/(4H)\). At most \(R/(16Ps)\) bands are bad, by
the mass bound in (CA3) and the density lower bound
\(\phi_M\). Angularly averaging balls on a good band's
chosen circle gives mean label area at most \(s^2/8\):
the angular proportion of centers within \(Hs\) of
any point is at most \(Hs/(2R)\), by the same arcsine bound
as in (NCW1). Continuity therefore gives a ball with
label-\(i\) area exactly \(s^2/4\) and other-label area
at least \(s^2\). On ordered pairs in that ball the
joint density is at least
\(\phi_M e^{-(2H+M)^2/2}/(2\pi s^2)\).
The contribution of the two orders of pairs connecting
its two parts is at least
\(\phi_M e^{-(2H+M)^2/2}s^2/(4\pi)\).
Summing over \(R/(16Ps)\) good bands contradicts (CA3).

## Matching the three arms on any fixed physical scale

For each fixed \(M\), for all sufficiently high correlations
there is one genuine triple junction in the actual maximizing
network throughout \(B_M\), and no compact binary loop contained
in \(B_M\). The thresholds here are permitted to depend on \(M\).
In fact the tagged central tripod can be carried to a triangular
transversal enclosing any prescribed fixed \(B_M\).

First, the persistence argument after (CA1) applies to any
sequence of bounded physical centers by using (CA3) on a
slightly larger physical disk. At the macroscopic scale, use
coarse ordinary convergence to \(T\) and the symmetric signed
bound (NCW2), whose cutoff computation has no physical radius
restriction. In any fixed convex ball away from the closed
reference cell \(T_i\), these give \(i\)-mass \(o(1)\) and
ordered label cut \(o(s)\). Applying (CA3) on a larger ball
still missing \(T_i\) gives exact exclusion of \(i\) in
the smaller ball for sufficiently high rates.
Thus any bounded sequence of true triple points has its
macroscopic limit in the common support of the three
reference phases, namely the origin. The preceding
two-scale proof now excludes two distinct triples in any
fixed \(B_M\).

Likewise, suppose binary loops contained in \(B_M\) persist.
If their diameters tend to zero, the two-scale loop proof
above applies about their bounded centers with the enlarged
clearing (CA3). If their diameters stay bounded below,
extract a macroscopic Hausdorff limit.
The exact spectator exclusion on fixed balls away from
a reference phase puts this limit in the appropriate reference
pair ray. Its diameter is positive. Choose a compact
nondegenerate interval in that ray and away from the origin.
Its fixed neighborhood has a cleared spectator, so (BP1)
applies there for sufficiently high rates. Every regular
section through the projected interior subinterval of this loop
has a reverse crossing. The reverse-crossing packing for
(BCN1), now using the positive compact lower bound on
the physical Gaussian density instead of \(1/8\), forces
a signed residual bounded below by \(c(M)s>0\).
This contradicts the global \(o(s)\) bound of (NCW2).

Finally, on any fixed physical annulus the composed clearing
uses the same signed bound \(N_r^i/s\le160\ell\) and
(CA3). Taking \(R=C_M\ell\) with \(C_M\) sufficiently
large depending on a containing physical disk clears each
spectator on the reference ray corridor and gives exact
lateral pure phases off a tube of width \(3R+\ell\).
All hypotheses of (CA3) hold for this choice as \(r\to1\):
\(\ell\ge s\), the local absent-label mass is at most
\(\delta\le\ell^2\), and the fixed cap \(m_*\) is positive.
The reverse-crossing section bound in the binary collar
network gives an exceptional set of length \(O_M(\ell)\)
along each ray. Thus the same three-side triangle
construction can be made with inradius in any fixed
positive compact interval, in particular larger than \(M\).
Its interior graph has one genuine triple, no binary
loops, and one boundary hit per pair, hence consists
of the three tags from the common apex. This provides
the topological match to any exterior radial arms that
start inside a fixed physical ball. Uniform control up to a radius tending to infinity with the
correlation remains open.


## The same apex at all bounded scales

Let \(p(A)\) be the unique central genuine triple supplied by
the common-apex result at sufficiently high correlation, and write
\(e=\sqrt{2(1-r)}\). Fix \(M,L>0\). As \(r\) tends to one, uniformly
over actual balanced planar maximizers and \(e\le q\le M\), the
partition \(A(p(A)+q\,\cdot)\) on \(B_L\) approaches in label
\(L^1\) the set of regular tripods with apex zero. The orientation
in this statement can depend on the scale. In addition
\[
  \sigma_{\min}\!\left(
  e\,D(V_1-V_3,V_2-V_3)\big|_{p(A)}
    \right)>1/3
\]
for all sufficiently high correlations. In particular the actual
central junction is transverse.

For the scale statement argue by a violating sequence. If
\(q_n/e_n\) is bounded, pass to a limit of those ratios and
use the microscopic compactness at \(p(A_n)\) and its true
triple equality. The limiting tripod at the origin is fixed
by any positive dilation. If \(q_n/e_n\to\infty\) and
\(q_n\to0\), use the mesoscopic model and persistence of all
three strict labels at \(p(A_n)\). Its apex must again be
at the origin. Finally, if \(q_n\) is bounded away from zero,
coarse simplex convergence on bounded physical disks and
\(p(A_n)\to0\) give the conclusion directly.
These alternatives exhaust subsequences.

For the derivative statement use the \(C^1\) score
convergence in the microscopic blow-up. At its tripod
apex, each score gradient is
\(\sqrt3/(2\sqrt{2\pi})\) times the unit sector bisector,
by the first radial moment of the planar Gaussian.
The two row differences have equal length
\(3/(2\sqrt{2\pi})\) and angle \(60^\circ\), so their
smallest singular value is \(3/(4\sqrt\pi)>1/3\).
Rotations, reflections and relabeling do not change this
singular value. A violating sequence would contradict
the derivative convergence.
