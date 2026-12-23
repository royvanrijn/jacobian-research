# Two exact tetrahedral comparisons for four labels

For jointly standard Gaussian inputs with cross covariance \(\rho I\)
write \(S_\rho(f,g)=\mathbb E\langle f(X),g(Y)\rangle\) and
\(S_\rho(f)=S_\rho(f,f)\). Identify ordinary labels with the four
coordinate vectors. The regular rule \(T\) returns the largest coordinate
on \(E=\{x\in\mathbb R^4:\sum x_i=0\}\). Projecting four independent
standard Gaussian scores onto \(E\) preserves the winner. Write
\(P_4(\rho)=S_\rho(T)\). All classifications are up to null sets.

**Theorem (balanced linear scores, FO1).** In any finite dimension let
\(f\) return the almost surely unique largest of four homogeneous linear
scores, each winning with probability \(1/4\). Then
\[
 S_{-r}(f)\ge P_4(-r),\qquad S_r(f)\le P_4(r)
 \qquad(0<r<1).
\]
Equality in either comparison requires the regular rule, up to orthogonal
coordinates, unused dimensions and relabelling.

**Theorem (permutation symmetry, FO2).** Let \(f,g:E\to\Delta_4\) be
measurable and equivariant under coordinate permutations, so that
\(f(\pi x)=\pi f(x)\) and likewise for \(g\). Then
\[
 S_{-r}(f,g)\ge P_4(-r)\qquad(0<r\le 1/3).
\]
Equality requires that both rules take the maximum, or both the minimum.
The same comparison holds with extra Gaussian coordinates of any finite
dimension held fixed under the permutations, with the same equality cases.
The two rules can be different, nonlinear and dependent on the radius.

**Corollary (asymmetry required for improvement, FO3).** In any isometric
splitting \(E\oplus U\), average an arbitrary measurable fractional rule
\(f\) over simultaneous permutations of the four scores and labels, giving
\[
 F(x,u)=\frac1{24}\sum_{\pi\in S_4}\pi^{-1}f(\pi x,u),\qquad h=f-F .
\]
For \(0<r\le1/3\), write \(H_j=\|\operatorname{Proj}_j h\|_2^2\) for the
total Hermite weight in degree \(j\) in all coordinates and labels. Then
\[
 S_{-r}(f)-P_4(-r)
 \ \ge\ \sum_{j\ {\rm even}} r^j H_j-\sum_{j\ {\rm odd}}r^j H_j .
 \tag{FO4}
\]
In particular it suffices that the odd part of \(f\) under full input
negation be equivariant. This permits unequal masses. A strict improvement
requires strictly greater weighted odd than even energy in the residual
in **every** frame, even after padding the input by unused coordinates.

These restrictions apply to the [four-colour endpoint](MAX_K_CUT_THRESHOLD.md).
Neither balance of a linear rule nor permutation symmetry follows from
the [rank restriction on the centroids](FOUR_CUT_CAPS.md). The unrestricted
problem remains open.

## A deformation of the four linear scores

Subtract their common mean vector and use only the span of their coefficient
vectors. Every vector is an exposed vertex since its winning probability
is positive. The dimension is at most three and at least two.

In dimension three the four vertices form a tetrahedron. At a vertex the
probability of winning is
\[
 \frac12-\frac{\theta_1+\theta_2+\theta_3}{4\pi},
\]
where the angles are those of the incident faces at that vertex. Expand
the product of the three half-space indicators in signs. Odd moments
vanish and two signs disagree with probability their normals' angle
divided by \(\pi\). Thus the sum of face angles at each vertex is \(\pi\).
Opposite edges have equal lengths, the characterization in
[Katsuura, Lemma 5](https://heldermann-verlag.de/jgg/jgg25/j25h2kat2.pdf).
Here is a direct proof. Unfold the three other faces outwards from \(ABC\)
and call the images of \(D\) across \(BC,CA,AB\) respectively
\(D_1,D_2,D_3\). The angle sum at \(A\) puts the rays to \(D_2,D_3\)
opposite each other. Both lengths equal \(AD\), so \(A\) is the
midpoint of \(D_2D_3\). Similarly \(B,C\) are the other two midpoints.
Thus \(AB=|D_1D_2|/2=CD\), and cyclically.

Index the vertices by \(s\in\{\pm1\}^3\) with \(s_1s_2s_3=1\).
Their centred coefficient vectors have the form \(\sum_i s_i v_i\)
by the orthogonality of the sign columns. Opposite edges have lengths
\(2|v_i+v_j|\) and \(2|v_i-v_j|\). Hence the \(v_i\) are orthogonal,
and in suitable coordinates the scores are
\[
                   \sum_i s_i w_i X_i,\qquad w_i>0 .
\]
Equal weights give \(T\). For example this treats the entire family
\(s_1 X_1+s_2 X_2+\lambda s_1s_2 X_3\), \(\lambda>0\).

Move from weights one to the prescribed weights along \(w_i^t\) for
\(0\le t\le1\). If the input sign product is positive, the winner always
uses all three signs. Otherwise it flips the sign with the smallest
\(w_i^t|X_i|\). The lower envelope of three affine functions of \(t\)
after taking logs has finitely many switches. At a switch from \(i\)
to \(j\) one has \(w_i>w_j\).

Condition on \(X\) at such a switch with \(0<t<1\). By changing an even
number of coordinate signs in both inputs we can take all the \(X_l\)
negative. Put \(Z_l=w_l^t Y_l\), \(D=Z_i-Z_j\), \(L=Z_i+Z_j\), with \(k\)
the third index. The scores on the second side for the old and new labels
are \(D-Z_k,-D-Z_k\). The best of the other two is \(|L|+Z_k\). Thus the
conditional probability of an old-label match minus that of a new-label
match equals
\[
 \mathbb E[\operatorname{sign}(D)\,
           {\bf1}_{\{|D|-2Z_k\ge |L|\}}\mid X].
\]
The conditional means of \(Z_i,Z_j\) coincide by the tie. Thus \(D\)
is centred, and conditionally on \(D=d\), \(L\) is normal with constant
positive variance and mean
\[
 m+c d,\qquad m=-2\rho w_i^t|X_i|,\qquad
 c=\frac{w_i^{2t}-w_j^{2t}}{w_i^{2t}+w_j^{2t}}>0.
\]
At negative correlation and \(d>0\), \(|m+cd|>|m-cd|\). The probability
of a centred interval of positive finite radius for a normal of fixed
variance strictly decreases with absolute mean, by differentiating its
integral. Pair \(d\) with \(-d\). Since \(Z_k\) is independent of
\((D,L)\) given \(X\) and has full support, the difference displayed
above is strictly negative. Positive correlation reverses it.

Telescope the collision indicator along the path. Endpoint ties, triple
switches and simultaneous switches of \(X,Y\) have probability zero
by absolute continuity of the joint log magnitudes. Each switch time
of \(X\) is fixed on conditioning on \(X\), so the calculation applies
to each summand, and similarly for \(Y\). Unequal weights give a switch
on an open set of positive measure, by taking the third magnitude large
and the other two in ratio strictly between their two tie ratios.
This proves both strict signs.

In dimension two all normal cones have angle \(\pi/2\) by balance.
Up to labels the winner is the pair of quadrant signs. It is the
almost sure limit for weights \((1,1,\lambda)\) as \(\lambda\downarrow0\).
The switch proof is monotone along this entire ray (use
\(\lambda=e^{-t}\), \(t\ge0\)). The strict gap at any fixed positive
time persists in the limit. This proves FO1.

## Comparing two permutation orbits

First consider ordinary equivariant rules on \(E\). Write
\(\sigma=\sqrt{1-r^2}\). On substituting \(X=\sigma a x\),
\(Y=\sigma b y\), the Gaussian law is the product of two independent
standard laws on \(E\) multiplied by
\[
                 \sigma^3 e^{-z x\cdot y},\qquad z=rab ,
\]
where \(a,b\) are independent \(\chi_3\) radii and \(x,y\) are unit
directions before tilting. Average each direction over permutations and
overall sign. Representatives are in increasing order with first gap at
least last gap, by reversing order and sign if necessary. Ties and
ambiguous representatives form null sets. Index coordinates from 0 to 3.

For fixed representatives let \(p,q\) be the labels at
\(\sigma a x,-\sigma a x\), and \(u,v\) those at
\(\sigma b y,-\sigma b y\). Define \(C=C(p,q,u,v)\) as \(1/24\) times
\[
 \sum_{\pi(p)=u} e^{-z x\cdot y_\pi}+
 \sum_{\pi(q)=v} e^{-z x\cdot y_\pi}+
 \sum_{\pi(p)=v} e^{ z x\cdot y_\pi}+
 \sum_{\pi(q)=u} e^{ z x\cdot y_\pi},\qquad
 (y_\pi)_i=y_{\pi(i)}.
\]
For each of four sign choices, exactly six of the 24 relative permutations
match the labels. Hence the collision integral is
\(\sigma^3\mathbb E C/4\), with expectation over the independent
representatives and radii. The minimum-coordinate rule has
\(C_*=C(0,3,0,3)\), identical to the maximum-coordinate value.
Write \(R_x=x_3-x_0\) and similarly \(R_y\). Both are at least one since
the empirical coordinate variance is \(1/4\) and at most range squared
over four.

Whenever \(p\ne q\) or \(u\ne v\), we have
\[
 C-C_* \ \ge\ \frac{z e^{-z}}3
   \big[R_x R_y-(x_p-x_q)(y_u-y_v)\big].                 \tag{FO5}
\]
To see this, the mean of the 24 exponents in \(C\) is
\(-z(x_p-x_q)(y_u-y_v)/3\), since the mean dot product for
\(\pi(p)=u\) is \(4x_p y_u/3\). Subtract the linear function
\(e^{-z}t\) from \(e^t\). On \([-z,z]\) the remainder is increasing
and convex. It suffices to compare its sums.

Here is the finite verification, with no sampling of directions.
Write \(x=Bc/4,\ y=Bd/4\) with
\[
 B=\begin{pmatrix}
 -3&-2&-4\\1&-2&0\\1&2&0\\1&2&4
 \end{pmatrix}.
\]
The entries of \(c\) are first gap minus last gap, middle gap, last gap,
all nonnegative, and likewise for \(d\). The exponents are
\(z c^\top M d/4\) with integer \(M=\pm B^\top B_\pi/4\) and rows
of \(B_\pi\) in order \(\pi(0),\ldots,\pi(3)\).
For 238 of the 240 quadruples a bijection pairs every baseline matrix
with an entrywise larger or equal candidate. For \((0,1,0,1)\) and its
simultaneous reversal, the candidate multisets coincide. In the first
ordering use baseline terms 7 and 23 and candidate terms 7 and 12,
numbering from zero in the displayed sum with lexicographic permutations
in each block. Candidate 12 dominates both baseline terms and the
candidate sum dominates their sum. For two real numbers, increasing
the maximum and the sum cannot decrease the sum of an increasing convex
function. This follows by raising the smaller entry if needed to
equalize sums on the lower side and then using convexity, or directly
by splitting into the cases where the smaller entry rises or falls.
The other 22 terms match individually. The [checker](check_four_cut_orbits.py)
verifies all these comparisons and the linear means. This proves FO5.

## When both rules repeat the label at opposite points

If \(p=q,\ u=v\), the exponents have mean zero, so \(C\ge1\).
We will use
\[
             C_*\le B_*(z)=\frac79 e^{-3z/5}+\frac29 e^{3z/5}.
                                                               \tag{FO6}
\]
Let \(D\) denote a uniformly sampled baseline exponent divided by \(z\).
We need three bounds
\[
 D\le3/5,\quad \mathbb ED=-R_x R_y/3\le-1/3,\quad
                       \mathbb E(D+3/5)^2\le 8/25 .
\]

First, every \(D\) is minus a dot product of two centred unit vectors
with a common minimum index, after possible sign changes. Such a dot
product is at least \(-1/\sqrt3\). To prove this minimize on that compact
pair of cones intersected with unit spheres, fixing the minimum index.
At a negative minimum \(-c\) one has \(0<c<1\), since opposite nonconstant
vectors cannot share a minimum. Write the vectors as centred versions of
nonnegative \(w,u\) with a common zero. Vary any positive \(w_i\) in
both directions, recentering and normalizing. Stationarity gives
\(y_i+c x_i=0\). Similarly \(x_i+c y_i=0\) for positive \(u_i\).
Thus where both entries are positive the centred coordinates both vanish.
Delete all such indices, retaining centred unit vectors in dimension
\(n\le4\) and a common minimum index. The shifted vectors there have
disjoint nonempty supports of sizes \(m,l\) with \(m+l\le n-1\).
Cauchy–Schwarz gives
\[
 c\le\sqrt{\frac{ml}{(n-m)(n-l)}}\le1/\sqrt3 ,
\]
since the squared norm after centring a vector of mass \(s\) on \(m\)
indices is at least \(s^2(1/m-1/n)\), and the centred dot product is
minus the product of masses divided by \(n\).

For the second moment put \(A=2(x_0^2+x_3^2)/3\) and define \(A'\)
from \(y\). Conditioning on \(\pi(i)=j\), the components on the centred
coordinate axes have squared lengths \(4x_i^2/3,4y_j^2/3\). The remaining
two-dimensional components have dot product of mean zero and mean
square half the product of their squared norms under the six permutations.
Indeed the covariance of the permuted residual has constant diagonal
and constant off-diagonal entries on the remaining three coordinates
and kills the constant vector. Averaging over the four extreme pairs gives
\[
             \mathbb E D^2=AA'+(1-A)(1-A')/2.
\]
We have \(1/3\le A\le2/3\) by \(R_x\ge1\) and the unit norm.
Also \(|x_0+x_3|\le R_x/2\) by centring and order, so
\(3A=R_x^2+(x_0+x_3)^2\le5R_x^2/4\).
Consequently \(R_x\ge L(A)=1+(A-5/12)_+\), using the chord of
\(\sqrt{12A/5}\) from \(5/12\) to \(2/3\). Now
\[
 AA'+(1-A)(1-A')/2-\tfrac25 L(A)L(A')\le -1/25.
\]
This is bilinear on each rectangle cut at \(5/12\), with largest
corner value \(-9/160\) at \(A=A'=5/12\). Adding \(9/25\) proves
the shifted moment bound.

Majorize \(e^{zt}\) for \(t\le3/5\) by its tangent at \(-3/5\) plus
\(Q(t+3/5)^2\), choosing \(Q\) for equality at \(3/5\).
The integral Taylor remainder divided by the squared increment is
positive and increasing in \(t\). Apply the two moment bounds. A law
with masses \(7/9,2/9\) at \(-3/5,3/5\) meets both bounds with equality,
proving FO6.

## Paying for the exceptional pairs by averaging the radii

Write \(I={\bf1}_{p=q}, J={\bf1}_{u=v}\) and put
\[
 g_0(z)=z(2-z)_+/14,\qquad
 H(z)=\tfrac29(e^{3z/5}-e^{6/5})_+.
\]
For every quadruple
\[
           C-C_*\ge (I+J)g_0(z)-IJ H(z).                \tag{FO7}
\]
With no repetition or only one, use FO5 and
\(3(2-z)e^z\le3e<14\) on \([0,2]\). With two, use FO6. Indeed
\(B_*(2)<1\) since \(1<e^{6/5}<7/2\), and
\(B_*''\ge2\sqrt{14}/25>2/7\). Thus
\(1-B_*(z)-z(2-z)/7\) is concave and nonnegative on \([0,2]\).
For \(z\ge2\) drop the decrease of the first exponential from its value
at 2 to get \(B_*(z)-1\le H(z)\).

Charge the negative term in FO7 to the smaller radius, using
\(IJ\le I\) on \(a\le b\) and \(IJ\le J\) on \(b<a\). For every \(a>0\)
we claim
\[
 \int_0^\infty b^2 e^{-b^2/2}g_0(rab)\,db
  >\int_a^\infty b^2 e^{-b^2/2}H(rab)\,db .               \tag{FO8}
\]
This suffices since the factor \(I\) depends on the first input alone,
and likewise for \(J\). The common normalizing constant cancels.
The ratio \(g_0(z)/z\) is nonincreasing and \(H(z)/z\) nondecreasing by
convexity of \(H\) and \(H(0)=0\), so we need only \(r=1/3\).
For \(a<\sqrt6\) the right integral has zero integrand below \(\sqrt6\).
The same scaling comparison in \(a\) therefore reduces to \(a\ge\sqrt6\).

Set \(s=a^2\ge6\). Substitute \(b=6t/a\) on the left. By Jensen
the result is
\[
 \frac{864}{14a^3}\int_0^1 t^3(1-t)e^{-18t^2/s}\,dt
 \ \ge\ \frac{864}{280a^3}e^{-60/(7s)}
 \ >\ 3a^{-3}e^{-9/s},
\]
using mean \(3/7\) for \(t^2\) under this normalized weight.
On the right the positive part is redundant. Integration by parts gives
\[
 \int_a^\infty b^2e^{-b^2/2+vb}\,db
 =(a+v)e^{-a^2/2+va}+(1+v^2)e^{v^2/2}
                  \int_{a-v}^\infty e^{-t^2/2}\,dt .
\]
Bound the last integral at lower endpoint \(w>0\) by
\(e^{-w^2/2}\) times \(1/w\) above and \(w/(1+w^2)\) below, by one
integration by parts. Use the upper bound at \(v=a/5\) and the lower
at \(v=0\) for the subtracted term. After multiplying by
\((9/2)a^3 e^{9/s}\), it suffices that
\[
 \frac54s(s+1)e^{9/s-3s/10}
 -s^2(1+1/(s+1))e^{9/s+6/5-s/2}<27/2.                 \tag{FO9}
\]
For \(s\ge16\) the first term decreases by logarithmic differentiation
and is less than 13 at 16. For \(6\le s\le16\) the checker bounds the
difference by 13 on 320 intervals of width \(1/32\), taking separate
endpoints for each positive factor in the two products. For \(e^{-t}\)
it reciprocates the Taylor sum for \(e^t\) through degree 32 with
remainder between zero and \(t^{33}/(33!(1-t/34))\), \(0\le t\le7\).
All arithmetic is rational. This proves FO8.

## Equality, extra inputs and the residual

Averaging FO7 and applying FO8 gives strict inequality if either rule
repeats a label on a positive proportion of opposite pairs. Otherwise
FO5 applies almost everywhere. Distinct ordered coordinates force equality
only when both rules choose the two extremes in the same orientation.
The two representatives and radii are independent before tilting, so the
orientation must be constant almost surely.

For fractional rules, draw an independent uniform seed for each side.
On each permutation orbit sample the label on its sorted representative
by cumulative probabilities with that side's seed and transport it by
the permutation. This gives measurable equivariant ordinary rules for
each seed off the null set of ties. Bilinearity gives the desired bound
on averaging. Equality for almost every pair of independent seeds again
forces one common orientation. For additional Gaussian coordinates,
condition on both auxiliary inputs. They are jointly independent of
the pair on \(E\). Their joint law is equivalent to product measure,
so equality has the same characterization. This proves FO2.

Finally the permutation average is an orthogonal projection commuting
with Gaussian noise. Thus the cross terms of \(F,h\) vanish. The Hermite
expansion of \(S_{-r}(h)\) and FO2 give FO4. If the odd part is
equivariant then \(h\) is even and its entire contribution is nonnegative,
strictly positive unless \(h=0\). For example a rule that uses the
maximum outside a centred ball and a single fixed label inside satisfies
this hypothesis with unequal masses. This proves FO3. The obstruction
to using this projection for arbitrary rules is exactly the possible
negative contribution of the odd degrees.

## Verification

Run [check_four_cut_orbits.py](check_four_cut_orbits.py) with Python 3.12
and the standard library. The checker verifies the matrix comparisons in
FO5, the endpoint at 2 in FO7 and the scalar inequalities in FO9.
It includes a negative control for individual matching with two repeated
labels. The reduction from all measurable rules with the stated symmetry
is analytic. This is an internal check, without independent replay,
formal verification or external review.
