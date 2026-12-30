# The derivative cost of three affine intersection witnesses

Let \(A\) be a balanced planar Gaussian three-cell global maximizer at
\(.9335\le r<1\). Put \(h=\sqrt{1-r^2}\), \(\theta=\arccos r\),
\(f=\phi(0)\), and let \(T\) be the regular centered tripod.
Write \(\gamma\) for standard Gaussian measure in the plane.

For each unordered pair \(e=ij\), let \(\tau_e\) be the largest mass
of two positive measures \(\mu_i\le\gamma|_{A_i}\),
\(\mu_j\le\gamma|_{A_j}\) of equal mass and equal first moment.
Their difference annihilates all affine functions. Take this maximum
separately on each pair. With the unoriented surface interaction
\(\mathcal E_r\) of [JT4](THREE_CELL_COUPLED_TRANSLATION_TEST.md#a-lower-bound-using-unoriented-interface-measures),
we obtain
\[
 S'_r(A)-\mathcal E_r(A)\ \ge \frac{1-r}{3600h}\sum_e\tau_e^2 .                             \tag{AW1}
\]
The derivative fixes the partition. For every nonsimplex maximizer,
even without a derivative comparison, we also obtain
\[
 S'_r(A)-\mathcal E_r(A)>5\cdot10^{-11}(1-r)h^3 .              \tag{AW2}
\]
These estimates quantify a necessary loss of unoriented interaction
at a right contact. The remaining comparison with \(S'_r(T)\) is open.

## From four points to maximal matched mass

Let \(U_i=T_r1_{A_i}\). By
[full centroid rank](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible)
the differences \(U_i-U_j\) are nonconstant, since their first
moments are \(r\) times the corresponding centroid differences.
All affine price ties are therefore null by analyticity. For clarity,
the adjusted winner rule follows by minimizing
\(\int\max_i(U_i-\beta_i)d\gamma\) on the centered price plane.
The objective is coercive since it dominates \(-\min_i\beta_i\).
The null ties give differentiability, so the resulting winner cells
are balanced. They maximize the linear objective \(\int U_{A(x)}d\gamma\)
over balanced assignments. Any strict improvement on \(A\) would
increase stability, since the quadratic remainder on the change of
indicators is nonnegative by Mehler factorization. Hence \(A\)
agrees almost everywhere with the strict adjusted winners, which we
use as representatives.

A separating line modulo null sets separates the two open winners
everywhere. Conversely, disjoint open convex hulls admit such a line.
An intersection therefore witnesses inseparability. Express a common
point by two finite convex combinations. This gives a positive
dependence among the signed lifts \(\pm(1,x)\) in \(\mathbb R^3\).
Normalize the sum of coefficients to two. With more than four points
one can vary the coefficients preserving both the dependence and
this sum until one coefficient vanishes, by linear dependence in
dimension four. Repeat. Each side has total weight one.

If disks of radius \(s>0\) about these at most four points stay in
their respective cells and in \(B_R\), replace each point by the
uniform probability on its disk. The barycenters still match. Each
mixture has Lebesgue density at most \(1/(\pi s^2)\), even with
overlaps. Thus
\[
                  \tau_e\ge \tfrac12s^2 e^{-R^2/2}.
\]
A separating line forces \(\tau_e=0\) by integrating its signed
distance. In particular the [one-pair theorem](THREE_CELL_SEPARATED_COMMON_LEVEL.md)
makes all three numbers positive for a nonsimplex maximizer.

Here is an exact alternative to selecting the disks. Put
\(s_e=1_{A_i}-1_{A_j}\). Then
\[
  2\tau_e=\inf_{\ell\ \mathrm{affine}}
       \int_{A_i\cup A_j}(1-s_e\ell)_+\,d\gamma .              \tag{AW3}
\]
Integration against matched submeasures proves the lower bound on
the infimum. For separated cells take increasing multiples of the
separator with the appropriate sign and use dominated convergence.
Otherwise the continuous function
\(\int_{A_i\cup A_j}(-s_e\ell)_+\,d\gamma\) has strictly positive
minimum on the unit sphere of affine coefficients. Thus the objective
is coercive. Every constant costs at least \(2/3\), whereas at zero
the derivative along the linear function with coefficient
\(\int xs_e\,d\gamma\) is strictly negative. At a nonconstant
minimizer both margin lines are null, so differentiation in every
affine direction shows that the restrictions to
\(A_i\cap\{\ell<1\}\) and \(A_j\cap\{\ell>-1\}\) have matching mass
and first moment. Their summed mass equals the objective. This also
proves attainment in the definition of \(\tau_e\).

Thresholding such an \(\ell\) at a uniform level in \((-1,1)\)
has expected pair classification error at most \(\tau_e\), by the
pointwise truncated linear probabilities. Thus a cut exists with
error at most \(\tau_e\), also in the separated case. The three
pairs need no common choice of submeasures in (AW1).

## Removing the score-gradient weight

Orient tags cyclically. Use the notation of JT4, with \(N\) pointing
from \(i\) to \(j\), \(q=(e_i-e_j)/\sqrt2\) in the centered label
plane, \(d=\sqrt2q\), Gaussian arclength \(\nu\) on the tagged
interfaces and \(p_e=\nu(\Sigma_e)\). Here \(P=\sum p_e\) counts
length once. Let
\[
 H=\int qq^\top d\nu,\qquad B=\left(\int Nq^\top d\nu\right)H^{-1},
 \qquad D=\int |N-Bq|^2\,d\nu .
\]
All tags have positive length by
[complete adjacency](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#complete-adjacency).
The least squares map \(B\) is invertible by full centroid rank and
\(B^{-1}\) equals the flux correction \(L\) of JT4. The same normal
fit occurs in [CN1](THREE_CELL_CONDITIONAL_NORMALS.md#variational-reduction-for-cn1).

In fact \(\|B\|_{\rm op}\le2\). For any two different tags \(e,g\)
let \(B_{eg}\) interpolate their unit label vectors to their respective
mean normals. Inverting the two-column input matrix costs \(\sqrt2\)
in operator norm, since the dot product is \(-1/2\). The output matrix
has norm at most \(\sqrt2\). Now \(B\) is the average of these three
maps with weights proportional to \(p_ep_g\). Indeed, expand the
numerator after multiplying by \(\operatorname{adj}H\), linear in
\(H\) in dimension two. The square terms vanish and the cross term
for each unordered pair equals \(B_{eg}\) times its two-tag determinant
\(3p_ep_g/4\). These determinants sum to \(\det H\).

Set \(u=|N-Bq|^2\le9\), \(a=|\nabla T_r s_e|\) on tag \(e\),
\(X=\int au\,d\nu\) and \(\Delta=S'_r(A)-\mathcal E_r(A)\).
JT4 gives \(X\le4r\Delta/(1-r)\). To pass to \(D\) we use a
different weight, the row sum
\[
 b(x)=q(x)\cdot Kq(x)=2\int_{\Sigma_e}M_r(x,y)\,d\nu(y)
           +\tfrac12\int_{\Sigma\setminus\Sigma_e}M_r(x,y)\,d\nu(y)
\]
where \(K\) has kernel \(d(x)\cdot d(y)\,M_r(x,y)\) and \(M_r\)
is the Mehler density relative to \(\gamma\).

**Uniform lower bound.** At a regular interface the two tied
adjusted winners have common adjusted value at least \(1/3\)
because prices are centered. By
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region)
and \(1-S_r(T)\le3\theta/(2\pi)\), each of the two tied cells has raw conditional mass at
least \(1/3-\theta/(2\pi)>1/4\), hence also below \(3/4\).
Under \(y=rx+hz\), the Gaussian length in the \(z\)-plane of each
tag is \(h\int_{\Sigma_e} M_r(x,y)\,d\nu(y)\). So \(hb\) is the
length of the current tag plus half the sum of the perimeters
of the two corresponding cells in that plane. Each perimeter
exceeds \(.30\) by Gaussian isoperimetry, since
\(\Phi(.7)>.75\) and \(\phi(.7)>.30\). Here and below we use
[Milman–Neeman, Theorem 1.1](https://arxiv.org/abs/1805.10961)
for two or three cells in dimension two. Perimeters in this
rescaling are finite since \(M_r(x,\cdot)\) is bounded for fixed
\(x\) and \(P<\infty\).

Apply Cauchy–Schwarz for the positive semidefinite form
\(Q^{(1)}(v)=\int a|v|^2d\nu-r\langle v,Kv\rangle\), summed over
coordinates, to \(q,uq\). By [G17](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#negative-index-and-the-higher-hermite-blocks-at-a-maximizer)
and positivity of \(K\), these bounded tests have form values
\(r\Delta\) and at most \(9X\), respectively. Their mixed term
is \(X-r\int ub\,d\nu\). Consequently
\[
 .30rD/h\le X+3\sqrt{r\Delta X}
       \le(4+6\sqrt{1-r})\,r\Delta/(1-r),
 \qquad \Delta\ge \frac{1-r}{20h}D .                           \tag{AW4}
\]
This step needs no pointwise lower bound on \(a\).

## The ordinary normal error controls all three matched masses

We prove
\[
                 \sum_e\tau_e^2\le180D.                       \tag{AW5}
\]
For \(D\ge1/400\) use \(\tau_e\le1/3\). Otherwise put
\(v=\max_e\big||Bq_e|-1\big|\), \(I=\phi(\Phi^{-1}(2/3))>.36\).
All scalar estimates on \(\Phi,\phi\) here follow, for example,
by integrating or evaluating the alternating series for
\(e^{-t^2/2}\) through degrees six and eight on \([0,.7]\)
and using \(3.14159<\pi<3.14160\). In particular
\(\Phi(.431)>2/3\).

For any affine \(s\) with unit gradient and measures matched on a
pair at mass \(\tau_e\), we will use
\[
 \int(-s)_+\,d\mu_i+\int s_+\,d\mu_j
    =\tfrac12\int |s|\,d(\mu_i+\mu_j)\ge \tau_e^2/(2f).         \tag{AW6}
\]
Indeed the projection of the sum has density at most \(f\) and
mass \(2\tau_e\). Filling the interval nearest zero minimizes the
absolute moment.

**A short interface.** If \(v>1/6\), a tag \(ij\) attaining it has
\(p_{ij}<36D\). For either incident cell take the unit direction
pointing inward according to \(Bq\) on its other tag. On this other
tag the inward normal loses at most \(2|N-Bq|^2\) in projection,
by normalizing \(Bq\) and using the triangle inequality. On \(ij\)
the loss is at most two. By Gaussian divergence and binary
isoperimetry the centroid projected on that direction is at least
\(I-2p_{ij}-2D\ge I-74D\). For the mass-\(1/3\) upper halfspace in
that direction the projected centroid is \(I\). The difference is
the integral of absolute signed distance on the symmetric difference,
as the two masses agree. It dominates (AW6) for this cell paired
with either other cell, using signed distance positive inside the
halfspace. The two incident cells cover all three pairs. This gives
\(\sum_e\tau_e^2\le 3\cdot148 f D<180D\) when \(D>0\).

**Three comparable fitted lengths.** If \(v\le1/6\), write \(B=Q|B|\)
with \(Q\) orthogonal. Then \(\|B-Q\|_{\rm op}\le9v/4\).
Indeed the quadratic form of \(B^\top B-I_2\) on each \(q_e\)
has absolute value at most \(13v/6\). Its value on any unit vector
\(w\) is the sum of those three values with coefficients
\((1+2\cos(2\angle(w,q_e)))/3\), by expanding in the constant and
second angular harmonics. The coefficients sum to one, each is
at least \(-1/3\), and at most one is negative. Thus
\(\|B^\top B-I_2\|\le65v/18\), giving the asserted polar estimate
on division by \(1+\sqrt{1-65/108}\).

Use the three linear scores \(g_i(x)=-x\cdot Q\pi_\Lambda e_i/\sqrt2\),
where \(\pi_\Lambda\) projects onto the label plane. They define a
regular tripod. Put \(L_0=\int(\max_i g_i-g_{A(x)})d\gamma\).
Gaussian divergence gives \(\int g_{A(x)}d\gamma=\int N\cdot Qq\,d\nu\).
Applied to the tripod it gives \(\int\max_i g_i\,d\gamma=P_*=3f/2\).
By least squares orthogonality,
\[
  P-P_*+L_0=\tfrac12\int |N-Qq|^2d\nu
             \le D/2+(81/32)Pv^2 .
\]
Thus \(P\le(.599+D/2)/(1-81/(32\cdot36))<.648\). Each tag
has \(p_e\ge2I-P>.072\) by adding its two incident perimeters,
so \(v^2\le D/.072\). As \(P\ge P_*\) by the balanced Gaussian
multi-bubble theorem, \(L_0\le24D\). For each pair, the regret
dominates (AW6) with \(s=g_i-g_j\). This proves (AW5), and (AW4)
now gives (AW1).

## A uniform scale for the residual

Suppose \(D\le10^{-9}h^4\). In the short-interface case the
symmetric difference with each of the two halfspaces has mass
at most \(2\sqrt{74fD}\), by the same density bound on signed
distance. Their sum is less than \(.005h\), impossible by
[the two-halfspace exclusion TH1](THREE_CELL_TWO_HALFSPACE_EXCLUSION.md).

In the other case the region within distance \(t\) of the three
score tie lines has mass at most \(6ft\). Off it, each wrong label
costs at least \(t\). Integrating over \(t\) gives
\(L_0\ge d^2/(12f)\) for disagreement mass \(d\) with this tripod.
Hence \(d\le\sqrt{288fD}<.0004h^2\). By
[Gaussian distance isolation (1)](THREE_CELL_GAUSSIAN_DISTANCE.md)
this forces the simplex. This proves (AW2) by (AW4).

## What remains at a right contact

For a nonsimplex maximizer with \(S'_r(A)\le S'_r(T)\), (AW1)–(AW2)
apply also with \(S'_r(T)\) in place of \(S'_r(A)\) on the left.
In particular the lower bound
\(\mathcal E_r(A)\ge S'_r(T)-5\cdot10^{-11}(1-r)h^3\)
would suffice to exclude it. We have no such lower bound on arbitrary
networks. The strict positive gap in (AW2) alone is compatible with
the derivative comparison. At the centered tripod \(B\) is an
isometry, \(D=\tau_e=0\) for all tags and (AW1) is equality.

## Explicit finite arms at a right contact

For example, (AW2) gives the following effective version of
[OA8](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#arcs-close-to-the-origin-and-endpoint-implications).
Under \(S'_r(A)\le S'_r(T)\), suppose each tag contains an embedded
rectifiable arc of ordinary length at least
\[
             L=\sqrt{2\log(10^{12}/h^6)}
\]
starting at distance at most \(\delta=10^{-12}h^8\) from zero.
Then \(A\) is the tripod. The three starts may differ.              **AW7**

Indeed restrict each tag to its first \(L\) units of arclength.
After subtracting each start, the sum of interactions at any
\(s,t\in[0,L]\) dominates its tripod counterpart by
[OA3–OA5](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#a-pointwise-arclength-comparison).
Restoring the starts increases the negative log of each kernel
by at most \(2\delta(1+s+t)/h^2\), by expanding OA3 and using
\(\delta\le1\). This gives a common multiplicative lower bound.
Each reference kernel against ordinary arclength is bounded by the
standard bivariate normal density of correlation \(r\) divided by
\(2\pi h\), since \(s,t\ge0\). The ordered weights sum to nine.
Using \(1-e^{-x}\le x\), the union bound on the omitted tails
and \(\mathbb E Z_+=f\) for a standard scalar normal gives
\[
 S'_r(T)-\mathcal E_r(A)\le
 \frac9{2\pi h}\left(2\Phi(-L)+\frac{2\delta}{h^2}(1+2f)\right)
       <10^{-11} h^5.
\]
Here \(2\Phi(-L)\le e^{-L^2/2}\) by the Gaussian tail integral
and \(L>1\). This contradicts (AW2) for a nonsimplex maximizer,
since \(1-r\ge h^2/2\).

## The open separation implication

The missing statement is that at every
\(.9335<r<1-8.82\cdot10^{-16}\), **every** balanced planar global
maximizer has \(\min_e\tau_e=0\). By (AW3) and the open-winner
argument this is exactly affine separation of a pair. It would
give the unrestricted comparison on that interval. Indeed by
[Heilman–Tarter, Lemma 2.3 and Theorem 1.9](https://arxiv.org/abs/2011.05583)
a maximizer exists in each finite \(d\ge2\) and every maximizer
reduces to at most two coordinates. Its planar representative
is again maximizing, since any better planar comparison could
be extended cylindrically. Apply separation there and then the
[one-pair theorem](THREE_CELL_SEPARATED_COMMON_LEVEL.md). Conversely
the regular tripod has all three pairs separated. The
[covered intervals](THREE_CELL_COVERAGE.md) already give this outside
the indicated gap.

The [simultaneous cut test](THREE_CELL_APPROXIMATE_PAIR_CUTS.md)
excludes uniformly tiny total classification error, while
[FS1](THREE_CELL_FINITE_SITE_EDITS.md) shows that sufficiently
localized recolorings around the point witnesses strictly lose.
Neither rules out a competing maximizer with substantial witnesses
and a smaller unoriented interaction.
