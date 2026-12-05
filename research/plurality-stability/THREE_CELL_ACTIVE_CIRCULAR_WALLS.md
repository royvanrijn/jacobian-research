# Instability of a circular wall with a nearly full active pair

Let \(9/10\le r\le97/100\) and \(1/4\le R^2/2\le2\). Use
\(u=1-e^{-R^2/2}\) as the Gaussian radial mass coordinate. For a
balanced planar maximizer write \(U_i=T_r1_{A_i}\) and
\(V_i=U_i-\beta_i\), with the fixed stationary prices \(\beta_i\).

A measure of at least \(1-1/700\) of the circle of radius \(R\)
cannot have an active \(i,j\) tie with \(i\) winning immediately
inward, \(j\) immediately outward, and nonzero radial contrast
derivative. This allows arbitrary other labels or ties on the
remainder of the circle. An alternative sufficient description
of the active angles is
\[
 V_i=V_j>V_k,\qquad
 \partial_u(V_i-V_j)<0
\]
on the circle. One may also include active angles with a third
tie if the same two labels are strict in a small open half
collar on either side of the circle.

Consequently any discontinuity in a circular width has both
one-sided values at most \(1-1/700\) in the stated radial window.
There also exists a uniform positive separation, independent
of the maximizer and \(r\) on this compact band, between two
radii where the same label has widths at least \(1-1/1400\)
and at most \(1/1400\), respectively. The separation is in
ordinary physical radius and concerns almost-everywhere
representatives of the widths.

## An angularly localized balanced variation

Let \(E\) be the open active-angle set of the claimed orientation
and let \(m=\sigma(E)\), \(\eta=1-m\), where \(\sigma\) is the
probability law on the circle. For a real smooth function \(f\)
supported compactly in \(E\) with \(\int f\,d\sigma=0\),
replace the local \(i,j\) wall \(u=u_0\) by
\(u=u_0+\epsilon f(\theta)\). The original labeling agrees with
the specified two local half collars on a uniform small
collar of the compact support of \(f\). The label masses are
preserved exactly because Gaussian measure is \(du\,d\sigma\).
The second coefficient of the average of the two signs of
the stability change must therefore be nonpositive:
\[
 Q(f)=\int A(\theta)f(\theta)^2\,d\sigma(\theta)
        +2\langle f,Kf\rangle_\sigma\le0,\qquad
 A(\theta)=\partial_u(U_i-U_j)(u_0,\theta).
 \tag{ACW1}
\]
Here \(K\) has kernel \(M_r(R\theta,R\vartheta)\) on the circle.
The formula follows by expanding the gain for the two transferred
strips, or by integrating its linear score term to second order
in the displacement and taking the kernel limit in the
quadratic term. The eigenvalues of \(K\) are the nonnegative
\(b_n(R,R)=W(R,R)I_n(rR^2/(1-r^2))\). In particular
\(K\psi=b_1\psi\) for the cosine and sine. Their normalized
squared norms sum to one.

Extend the displayed algebraic \(Q\) to all bounded functions
on the circle, without treating those extensions as admissible
variations. The comparison used in the centered circular
instability proof gives
\[
 Q(\cos)+Q(\sin)=\int A\,d\sigma+2b_1>1/10.                 \tag{ACW2}
\]
Its derivative estimate applies to any original source contrast
\(1_{A_i}-1_{A_j}\), with no collar hypothesis. To see the
specific point, set \(d=1-r^2,\ k=rR/d\) and
\(H(S)=S e^{-S^2/(2d)}I_1(kS)\). The derivative in receiver
radius \(R\) of the conditional radial density is exactly
\(-r e^{-r^2R^2/(2d)}H'(S)/d\). The angular average of the
source contrast takes values in \([-1,1]\), so the averaged
contrast derivative in \(u\) is bounded in absolute value
by \(2rb_1\sup H/H(R)\), using
\(\int |H'|=2\sup H\) and \(du/dR=Re^{-R^2/2}\).
The comparison and directed bounds in
[the circular collar proof](THREE_CELL_ROBUST_CIRCULAR_COLLARS.md)
give (ACW2) and \(b_1<7\) on this range. Also \(|A|<12\):
the contrast spatial derivative is at most
\((r/\sqrt d)\sqrt{2/\pi}<3.2\), and
\(du/dR>1/3.7\) throughout \([\sqrt{1/2},2]\).

Now for each of the cosine and sine take
\(f_\psi=1_E(\psi-m^{-1}\int_E\psi\,d\sigma)\).
These are limits in \(L^2(\sigma)\) of the admissible smooth
zero-mean tests. For example approximate in \(L^2\) by smooth
compactly supported functions in \(E\) and correct their integrals
with a single fixed smooth unit-integral test supported inside \(E\).
Thus (ACW1) applies to \(f_\psi\) by continuity. The map from
\(\psi\) to \(f_\psi\) is orthogonal projection. Writing
\(c=m^{-1}\int_E(\cos,\sin)\,d\sigma\), one has
\(|c|\le\eta/m\) and
\[
 \sum_\psi\|f_\psi-\psi\|_2^2=\eta+m|c|^2
                         \le\frac{\eta}{1-\eta}.
\]
Positive semidefiniteness of \(K\), the eigenvalue identity,
and orthogonal projection give
\(\langle f_\psi,Kf_\psi\rangle\ge
 b_1\|\psi\|_2^2-2b_1\|f_\psi-\psi\|_2^2\).
Also the \(L^1\) difference between \(\sum_\psi f_\psi^2\)
and \(1\) is at most \(\eta+2m|c|+m|c|^2\).
It follows that
\[
 \sum_\psi Q(f_\psi)>
 \frac1{10}
  -12\left(3\eta+\frac{\eta^2}{1-\eta}\right)
  -28\frac{\eta}{1-\eta}>0 \qquad(\eta\le1/700).
\]
The two admissible nonpositive coefficients in (ACW1) contradict
this bound.

## Consequences for one-sided widths and radial separation

Pair contrasts are real analytic. On the fixed circle, any
pair equality that is not identical has only finitely many
angular zeros. At a maximal tie, the gradients of the tied
scores differ on the entire indicated radial window by
[central interface regularity](THREE_CELL_CENTRAL_INTERFACE_COMPACTNESS.md).
Its radius \(R_*(r)>2\) on the band: even the lower bounds
\(2(1+r)/(1-r)\ge38\) and \(1-\log 2>1/4\) suffice for
\(R_*^2>4\).

If no pair involving label \(i\) is identically tied on the
circle, outside finitely many angles that label either wins
strictly or is strictly below a winner. Its width therefore has
matching limits from both sides by dominated convergence at
typical radii. If precisely one pair involving \(i\) is
identically tied there, write it as \(i,j\). On the set on
which they beat the spectator, their nonzero contrast gradients
are radial. Consequently each fixed angle in this set locally
has one of the two \(i,j\) radial orientations; outside its
closure the spectator wins on both sides. Except at finitely
many angles, these possibilities exhaust the circle. Both
one-sided limits exist, and a one-sided width greater than
\(1-1/700\) puts an oriented active pair on too much of the
circle by (ACW1)–(ACW2). If all three scores tie identically,
their three radial slopes are pairwise distinct and have
unchanging order around the circle. The top and bottom slopes
then give a fully active pair of opposite radial winners,
also forbidden. In this case the two strict labeled half
collars follow directly from the radial slope ordering.

For the uniform separation, suppose by contradiction that
there are sequences of actual balanced maximizers \(A^{(n)}\),
rates in the band, and typical radii \(R_n,S_n\) in the window
with \(|R_n-S_n|\to0\), where label \(i\) occupies at least
\(1-1/1400\) of one circle and at most \(1/1400\) of the other.
Pass to a subsequence so that the rates converge, the radii
converge to a common \(R\), the same radius ordering holds for
all \(n\), and the actual maximizers converge strongly to a
maximizer at the limiting rate. Their scores and first
derivatives converge locally uniformly under the kernel.
Centered prices may be taken to converge as well, since all
price differences are bounded by one. The winner inequalities
pass to the limit almost everywhere. These are the compactness
properties used in the central-interface result.

Using the strict winner representatives at typical radii,
let \(B_n\) be the angles where \(i\) wins at the first
circle and does not win at the second. Its circular measure
is at least \(1-1/700\). At every angle in \(\limsup B_n\),
label \(i\) is tied for the maximal score at the limiting
circle. Otherwise the locally uniform scores exclude its
win at one of the two radii along all sufficiently large
indices. By analyticity, one pair involving \(i\) is
identically tied on the limit circle, since \(\limsup B_n\)
has measure at least \(1-1/700\). The full triple-tie case
has already been excluded. For the remaining full pair
\(i,j\), exclude the finitely many angles where the spectator
ties. At each angle of \(\limsup B_n\) the pair strictly
beats the spectator, and its nonzero radial derivative has
the orientation corresponding to the common order of
\(R_n,S_n\). Indeed the signs at the two radii for infinitely
many \(n\), and locally uniform convergence of the derivative,
exclude the opposite sign by monotonicity on the shrinking
interval. The consistently oriented active angles therefore
have measure at least \(1-1/700\), a contradiction.

A small circular width can still occur. These bounds restrict
nearby almost-pure sources and quantify the necessary angular
leakage for a circular wall.


## An analytic extension up to correlation one

On \(97/100\le r<1\), the same oriented active circular wall
is excluded when its angular measure is at least
\(1-(1-r)/200\), for the same range \(1/4\le R^2/2\le2\).
Consequently any width jump in this range has both one-sided
values below \(1-(1-r)/200\). The radial separation conclusion
also holds on each compact subinterval of \(97/100\le r<1\),
using half the smallest permitted angular leakage on the
subinterval as the width tolerance.

Use the
[Amos bounds in Hornik and Grün, Theorem 3 and the final displayed bounds before Section 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4047631/)
with order zero:
\[
 \frac{1/2+\sqrt{a^2+1/4}}{a}\le\frac{I_0(a)}{I_1(a)}
                     \le\frac{1/2+\sqrt{a^2+9/4}}{a}.
\]
Put \(\tau=1-r\), \(v=R^2\), \(a=rv/d\), and
\(B=(rI_0(a)/I_1(a)-1)/\tau\). Since \(\sqrt{1+z}\le1+z/2\),
\[
 -1+\frac{1+r}{2v}\ \le B\ \le
 -1+\frac{1+r}{2v}+\frac{9\tau(1+r)^2}{8r v^2}.
\]
For \(B\le0\), \(\sqrt v|B|\le2-(1+r)/4\le1.5075\).
For \(B\ge0\), the right-hand bound for \(\sqrt v B\)
decreases with \(v\). At \(v=1/2\) it is at most
\(\sqrt 2(1/2+9(3/100)/(97/100))<1.11\).
Thus the exponent in the circular comparison satisfies
\(E=\tau v B^2/[2(1+r)]<3\tau/5\). The untruncated sum
in (ACW2) is at least \(2b_1(1-re^E)> .78\tau b_1\),
using \(1-re^E\ge1-e^{-2\tau/5}>.39\tau\).

Also \(a\ge8\). The lower ratio bound for \(I_1/I_0\)
gives \(I_1/I_0>9/10\). The elementary integral bound
\(I_0(a)\ge e^{-1/2}e^a/(\pi\sqrt{1+a})\) follows by
integrating the exponential on angles of absolute value
at most \(1/\sqrt{1+a}\), using
\(\cos\theta\ge1-\theta^2/2\). Since \(1+a\le 9a/8\)
and \(rR^2\le4\), these estimates give
\[
 b_1=\frac{e^{rR^2/(1+r)}}d\,e^{-a}I_1(a)
 \ge \frac{(9/10)e^{-1/2}\sqrt{8/9}}{2\pi\sqrt d}
 >\frac1{15\sqrt d}.
\]
The bound \(du/dR>1/3.7\) and the score gradient bound
give \(|A|<3/\sqrt d\le45b_1\). The same angular projection
therefore loses less than \(140\eta b_1\) if \(\eta\le1/1000\).
For \(\eta\le\tau/200\) the loss is at most
\(.70\tau b_1\), strictly below the untruncated margin.
Central interface regularity and compactness apply on any
closed subinterval of this correlation range as before.
