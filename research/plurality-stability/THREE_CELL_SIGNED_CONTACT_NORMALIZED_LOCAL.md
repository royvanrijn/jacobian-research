# Quantitative local geometry for the three-quarter signed search

At \(r=3/4\) and \(\eta=1/3\), let \(R_1\) be the aligned
first-moment regret, \(s^2=L_K(A;T)\) the signed score regret,
and \(Z\) the vector of transfer Hermite coefficients with the
degree-one weight \(1/2\) and degree-two weight \(3/16\) absorbed
in its squared norm. For every ordinary balanced planar partition
with \(0<s\le 1/40000\),
\[
 \frac{\|Z\|}{s}<\frac{141}{100}<\sqrt2.
\]
In particular the signed local radius in \(R_1\) is at least
\(1/6400000000\). A nonsimplex right-contact search can retain only
\(R_1>1/6400000000\). The proof sharpens the constants of the normal
projection argument using only its planar interface blocks.
[Signed comparison and planar bounds, SC1–SC4](THREE_CELL_SIGNED_CONTACT_TEST.md) ·
[Normal projection and aligned regret, SLR2–SLR4](THREE_CELL_SIGNED_CONTACT_LOCAL_RADIUS.md)

## A sharper local cutoff

Use the cyclic pair rays and normal coordinates \((t,z)\) of (SLR2).
For each directed transfer \(h_{ij}=1_{T_i\cap A_j}\), \(t\ge0\),
\(z\ge-t/\sqrt3\), and (SLR2) gives
\[
  \sum_{i\ne j}\int \min(t,1)h_{ij}\,d\gamma_2\le128 s^2.
\]
Retain \(|x|\le9,\ t\le H=1/2,\ z\ge0\), project along \(t\),
and divide the mass by \(s\) to produce the signed ray speeds \(f\).

### The score across a wider normal strip

Let \(D(A,B)\) be the ordinary pair gap in (CT2), where
\(A=ut,\ B=uz,\ u=3/\sqrt7\). The signed gap equals
\(D-c(A D_A+B D_B)\), with \(c=16/21\).
For \(B\ge0\), (CT2) gives
\[
 D_A(A,B)=2\phi(A)\Phi(B)+\frac1{\sqrt3}
                      \mathbb E\phi(B+|V|/\sqrt3),
 \qquad V\sim N(A,1),
\]
and \(D_{AA}\le0\) as in (CT3).
The density of \(|V|\) at \(v>0\) is
\(2\phi(v)e^{-A^2/2}\cosh(Av)\). In the expectation for
\(D_A\) the integrand is nonnegative, and in its \(B\)-derivative
it is nonpositive when \(B\ge0\). Thus
\[
 D_A(A,B)\ge e^{-A^2/2}D_A(0,B),
 \qquad D_{AB}(A,B)\le e^{-A^2/2}D_{AB}(0,B).
\]
The term involving \(\phi(A)\) has exactly this scaling in
both inequalities. Differentiate the signed gap in \(t\) and use
\(1-c>0,\ D_{AA}\le0,\ B\ge0\). If \(a_K(z)\) is its normal slope
at \(t=0\), the derivative is bounded below by
\(e^{-u^2t^2/2}a_K(z)\). Integration gives
\[
 K(1_{T_i}-1_{T_j})(t,z)
 \ge a_K(z)t(1-u^2t^2/6)
 \qquad (t\ge0,\ z\ge0).
\]
For \(t\le H\) the right-hand side is at least
\((53/56)a_K(z)t\). The filling argument for (SLR4) gives
\[
                         \|f\|_{a_K}^2\le112/53 .
\]
For all \(t\ge0,\ z\ge0\), the integral bound, using \(t=1\)
if \(t>1\), also gives a signed gap at least
\(\min(t,1)/41\), since \(a_K>1/32\) and \(11/448>1/41\).
On \(z<0\), the concavity proof of (CT3) gives \(uG'\le G\)
rather than \(uG'\le(5/4)G\). With the ordinary lower bound
of (SLR2), the signed gap is at least \((5/112)\min(t,1)\)
there. In particular \(\min(t,1)/41\) is valid on both sides.
[Ordinary pair-score derivative bounds, CT2–CT3](THREE_CELL_CORRELATION_CONTACT.md#pointwise-score-growth)

On the thin part \(z<0,\ t\le1/100\), the signed gap is
at least \(t/8\). To check this, write \(U\) for the ordinary
gap. The signed gap is odd in \(t\), and its third normal
derivative is
\[
 (1-3c)\partial_t^3 U-c(t\partial_t+z\partial_z)\partial_t^3 U .
\]
Gaussian derivative bounds give absolute values at most
\(u^j\sqrt{j!}\) for each partial derivative of order \(j\),
below \(15/4\) at order three and \(17/2\) at order four.
The displayed derivative has magnitude less than \(64\)
for \(|t|\le1/100,\ |z|\le9\), so the signed gap is at least
\(a_K(z)t-64t^3/6\).
The slope formula (SC3) holds for every real \(z\) by analyticity.
With \(v=uz\in[-1/80,0]\) its function \(b\) satisfies
\(0<b'(v)<1/2\), \(b(v)>9/16-1/160=89/160\), using its derivative
formula and \(3/8<\phi(0)<1/2\).
Consequently \(a_K(z)>(5/21)(89/160)\) there. Subtracting
\(64(1/100)^2/6\) leaves more than \(1/8\).

### Constraint projection and discarded transfers

Let \(I_j=\int_0^\infty z^j/a_K(z)\,d\nu(z)\).
The existing directed intervals give \(7/5<I_0<1.411\),
\(I_1<1.031\), \(1<I_2<1.172\), and \(I_4<3.084\).
Let \(\mathcal M\) be the weighted map from speeds to \(Z\).
Its squared operator norm is at most its squared
Hilbert–Schmidt norm,
\[
 3\left(\frac3{16}I_4+\frac58 I_2+\frac38 I_0\right)<25/4.
\]
Indeed the squared norm of the weighted degree-one and degree-two
transfer vector \(D_e(x)\) for an oriented pair \(e\) is
\[
             \|D_e(x)\|^2=\frac3{16}|x|^4+\frac58|x|^2+\frac38.
\]
This follows by summing the squares of the normalized Hermites,
and using the squared length two of the difference of the label
vectors. The Hilbert–Schmidt formula integrates it at \(x=(0,z)\)
over each of the three rays with weight \(a_K^{-1}d\nu\).
[Directed reciprocal row moments](three_cell_signed_contact_interface_verification.json)

Project \(f\) orthogonally in \(L^2(a_K\,d\nu)\) onto the exact
balance and rotation constraints, obtaining \(g\).
The balancing representers are \(c_i/a_K\) with \(\sum_i c_i=0\).
The rotation representer is \(z/a_K\) on every ray. These
representers are mutually orthogonal between the two kinds
of constraints. The original, full transfers have zero
constraint defect. Projection on each ray preserves \(1,z\), so
only discarded mass contributes a constraint correction.

For each ray \(e\) with tangent \(\tau_e\) and label difference
\(d_e\), use the symmetric-matrix representation of the quadratic
Hermite block, with Frobenius norm. Set
\[
 \begin{split}
 U_e&=\frac1{I_0}\int \frac{D_e(z\tau_e)}{a_K(z)}\,d\nu(z),\qquad
 \bar U=\tfrac13\sum_e U_e,\\
 V&=\frac1{3I_2}\sum_e\int \frac{zD_e(z\tau_e)}{a_K(z)}\,d\nu(z).
 \end{split}
\]
The moment error per unit of deleted, oriented mass before the
factor \(1/s\) is the vector \(D_e(x)-U_e+\bar U-zV\), since the
constraint defect of the retained speeds is the negative of the
deleted defect. The projection formula for \(\mathcal M\) gives
\(\|V\|\le (5/2)/\sqrt{3I_2}<3/2\). At the origin, the constant
quadratic part cancels exactly, and
\[
 \|D_e(0)-U_e+\bar U\|^2
   = \tfrac12(I_1/I_0)^2+\tfrac9{64}(I_2/I_0)^2 < (5/8)^2 .
\]
For this formula the centered vectors in the families
\(d_e\otimes\tau_e\) and \(d_e\otimes\tau_e\tau_e^{\mathsf T}\)
have squared norms \(1\) and \(3/2\), respectively.
Their inner products before centering follow from
\(d_e\cdot d_j=-1\), \(\tau_e\cdot\tau_j=-1/2\) for \(e\ne j\).
Because
\(\|D_e(x)-D_e(0)\|^2=|x|^2+(3/16)|x|^4\), the deleted error
per unit is at most
\[
                 \frac58+\frac52 |x|+\frac7{16}|x|^2 .          \tag{NLC1}
\]
This is at most \(3(1+|x|^2)\) globally. It is below \(59\) in
the core \(|x|\le9\), and at most \(2/3\) in the thin wedge
\(z<0,\ t\le1/100\) since \(|x|\le(2/\sqrt3)t\).

The exterior error \(|x|>9\), after division by \(s\), is
less than \(1/1000\). For \(t\ge1\), Cauchy–Schwarz bounds it
by \(3\sqrt{128\cdot6\cdot7060e^{-81/2}}\); the radial squared
norm excess above \(81\) is exponential of mean two. For
\(t<1\), use \(|z|>8\) and the fibre mass estimate
\(\sum_{ij}\int m_{ij}(z)^2\phi(z)\,dz\le256s^2\) from
(SLR3). Its bound is
\(3\sqrt{256\cdot6\int_{|z|>8}(2+z^2)^2\phi(z)\,dz}\).
Integration by parts bounds the last integral by
\(2\phi(8)(8^3+7\cdot8+11/8)\).
The elementary bounds \(e^{-81/2}<2^{-57}\), \(\phi(8)<2^{-46}\)
suffice for the stated sum.

For the remaining errors use a single score budget \(s^2\).
On deleted core points with \(t>H\) the error-to-score
ratio is at most \(59\cdot 82=4838\).
On \(z<0,\ 1/100<t\le H\), (NLC1) gives a bound \(66t\),
so the ratio is at most \(66\cdot112/5<4838\).
The retained moment displacement has squared norm
\(t^2[1+(3/8)(z^2+t^2/2)]\), hence norm at most \(6t\), giving
ratio at most \(6\cdot1792/53<4838\).
For the thin wedge take \(d=2s^{2/3}<1/100\).
When \(d\le t\le1/100\), its error-to-score ratio is at most
\(16/(3d)\). When \(t<d\), its six directed pieces have
total Gaussian area at most \(d^2/3\), by their wedge geometry
and the maximum planar Gaussian density. The error after
division by \(s\) from these last pieces is at most
\((2/9)d^2/s=(8/9)s^{1/3}\).
Summing the exterior and using the single score budget for
the disjoint remaining regions gives
\[
 \left\|\frac{Z}{s}-\mathcal M(g)\right\|
 \le \frac1{1000}+\frac89s^{1/3}
              +\max\{4838s,\tfrac83s^{1/3}\}<\frac3{20}
 \qquad (0<s\le1/40000).
\]
Here \(s^{1/3}<3/100\) at the endpoint.
The planar norm bound from (SC4) gives
\(\|\mathcal M(g)\|\le\sqrt{3/4}\|g\|_{a_K}
\le\sqrt{84/53}<63/50\). This proves \(\|Z\|/s<141/100\).

The alignment identity in (SLR2) gives \(s^2\le4R_1\), so
\(R_1\le 1/6400000000\) implies \(s\le1/40000\). The case
\(R_1=0\) is the reference partition up to null sets since
every transfer would have to be on a zero-gap ray.

## Bounded normalized coordinates

Set \(\delta=\sqrt{R_1}\) and let \(B=\begin{pmatrix}a&b\\ b&d\end{pmatrix}\)
be the gauge matrix of the three labelled centroids. Write
\(\kappa=\sqrt{3/(8\pi)}\) and express the two shape coordinates
as
\[
 a=\kappa-\frac{\delta^2}{3\kappa}+\delta p,\qquad
 d=\kappa-\frac{\delta^2}{3\kappa}-\delta p,\qquad
 b=\delta q.
\]
The labelled centroids have \(\|B_A-B_*\|_F^2
=(3/2)\|B-\kappa I\|_F^2\le2R_1\) by the balanced first-moment
maximum. In the new coordinates this is
\[
                 p^2+q^2+\frac{\delta^2}{9\kappa^2}\le\frac23.
\]
For each label its entire degree-two transfer vector divided by
\(\delta\) has norm at most \(8/\sqrt3\). To see this, test against
any unit degree-two polynomial \(P\) in the normalized Hermite
basis. Let \(E_1=\sum_{ij}\int t h_{ij}\,d\gamma_2=R_1/\ell\),
where \(\ell=\sqrt{9/(8\pi)}\). Each fibre mass satisfies
\(m(z)^2\le2\phi(0)\int t h_{ij}(t,z)\phi(t)\,dt\) by filling
smallest normal distances. In each pair chart
\(\int P(0,z)^2\phi(z)\,dz\le1\) and
\(|P(t,z)-P(0,z)|\le t\sqrt{z^2+t^2/2}\).
Cauchy–Schwarz over the four transfers touching the fixed label
bounds the contributions of \(P(0,z)\) and of this displacement
by \(\sqrt{8\phi(0) E_1}\) each. For the displacement use
\(\int_{t\ge0} t(z^2+t^2/2)\,d\gamma_2=2\phi(0)\).
Then \(\phi(0)/\ell=2/3\) gives the claimed norm bound.
Applying the fibre mass inequality to all six transfers also bounds
the mismatch divided by \(\delta\) by \(\sqrt8\).

For anchors at or below \(3/4\), the ordinary pair-score upper bound
in (CT2) gives \(L_a\le4\delta^2\). At \(r=3/4\) this also
bounds \(L_K\) by (SLR2), and (CT3) bounds
\(0\le rL_r'\le(80/7)\delta^2\). The normalized boxes thus have
bounded shape, quadratic-Hermite and loss coordinates all the
way to the local threshold \(\delta=1/80000\).
[Pointwise score bounds, CT2–CT3](THREE_CELL_CORRELATION_CONTACT.md#pointwise-score-growth)

The normalized bounds constrain the moment body. A box still
requires a directed priced-assignment witness or another valid
exclusion. In particular these bounds supply no signed exclusion
throughout the remaining finite scales.
