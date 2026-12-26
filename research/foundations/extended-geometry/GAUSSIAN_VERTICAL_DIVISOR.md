# A necessary divisor for eventual Gaussian moment vanishing

Let \(P\) be a nonconstant complex polynomial in three independent
standard Gaussian coordinates. Put \(H=\sum x_i^2/2\) and
\(\omega=dx_1\wedge dx_2\wedge dx_3\). All expectations are formal
Wick contractions.

**Theorem VD.** If the positive moments of \(P\) vanish eventually,
there is a prime divisor on a smooth projective birational model
of \(\mathbb P^3\) such that
\[
  \operatorname{ord} P>0,\qquad
  \operatorname{ord} H\ge0,\qquad
  \operatorname{ord}\omega\le-1.                              \tag{1}
\]
In particular its center is at infinity.

The [joint volume obstruction JV](GAUSSIAN_JOINT_VOLUME_OBSTRUCTION.md)
requires finite volume for simultaneous bounds on \(P,H\). Here poles
over finite \(H\) are permitted on divisors where \(P\) does not vanish
identically. The strict inequality for the order of \(P\) in (1)
matters even for supports of small degree.

## Allowing poles away from the zero components

Resolve \((P,H)\) as in JV. In the last principalization also
include the inverse image of the hyperplane at infinity in the product
ideal. Thus all the indicated divisors have simultaneous normal
crossings. Use [Bierstone–Milman, Theorem 1.10](https://arxiv.org/abs/alg-geom/9508005v2)
on the two smooth projective ambient spaces. Remove \(P=\infty\)
to get a proper map to the \(P\)-line. Let \(D\) be the reduced pole
divisor of \(H\), and \(E\) the union of boundary components not
contained in \(D\) or in the zero fiber of \(P\).
If (1) fails on this model then \(\omega\) has poles only in
\(D\cup E\). Indeed over affine space its pullback is regular.

Use the left connection \(\mathcal O(*(D+E))e\) with
\(\partial e=-(\partial H)e\). Here are the details needed to
extend the graph calculation of JV. Locally put
\(P=u\prod z_i^{a_i}\), and near \(D\) put \(H=v\prod z_i^{-d_i}\)
with unit factors. Off \(D\) set all \(d_i=0\) and keep \(H\)
as a regular function. Write \(y_1,\ldots,y_l\) for the subset of
coordinates defining \(E\). Their \(a_i,d_i\) are all zero.
Take as generator \(e_*=(y_1\cdots y_l)^{-1}e\), and in the graph
module use \(w_*=e_*\delta(s-P)\) and \(b=-\partial_s s\).

For every monomial \(z^m\) with integral exponents on the \(y\)'s
and nonnegative exponents elsewhere, \(W=z^m w_*\) still satisfies
JV (3) at any index with \(d_j>0\). Thus
\(\mathcal D[b]W\) contains all \(H^kW,\ k\ge0\), near \(D\).
In a \(y_i\) coordinate differentiation of \(W\) gives the term
\((m_{y_i}-1)y_i^{-1}W\) and terms from the two unit factors,
namely
\[
               ((\partial_{y_i} u/u)b-\partial_{y_i}H)W .
\]
The latter belong to \(\mathcal D[b]W\), since \(\partial_{y_i}H\)
is regular off \(D\) and is a regular multiple of \(H\) near \(D\).
Starting at exponent zero, successive differentiations allow all
negative \(y_i\)-powers. Together with powers of \(H\) this supplies
all pole orders. Before graph embedding the same proof without
\(b\) proves cyclicity and hence coherence.

To compute a graph \(b\)-polynomial start with \(Pw_*\).
As in JV, powers of \(H\) followed by regular multiplication remove
all factors with \(d_i>0\). For each remaining \(a_i>0\), the coordinate
is outside \(E\), so peeling its \(r\)-th power by differentiation
still gives the factor \(r+a_i b\). Consequently
\[
 \prod_{i:\ d_i=0}\prod_{r=1}^{a_i}(r+a_i b)\ w_*
                 \in\mathcal D[b]Pw_*
                 \subset V^1\mathcal D_{Y\times\mathbb A^1}w_* ,
\]
where \(Y\) denotes the resolved finite-\(P\) locus.
[Chen–Dirks–Mustaţă, Definition 5.5, Theorem 5.11(ii) and Corollary 5.15](https://arxiv.org/pdf/2402.07816v1)
give a filtration and strictly positive index. All the above
operators used to generate pole orders preserve this index.
In particular the meromorphic top form times the graph generator
of the original twist has positive index.

The projection is proper on the graph support, so Theorem 8.1 of
the same source gives positive index for its degree-zero direct
image class. The [formal period argument in JV](GAUSSIAN_JOINT_VOLUME_OBSTRUCTION.md#the-formal-period-and-the-exceptional-image)
applies verbatim. Indeed the additional poles are off the open
affine isomorphism locus used there. Every transformed relation
holds on the formal Wick period by injectivity across codimension
two in degree three. A nonzero polynomial period would map the
class nontrivially to the point module, impossible at positive index.
Its constant coefficient is one. This proves VD.

## Reading the divisor by differentiation

Use additive orders and put
\[
       \ell(\eta)=\operatorname{ord}\eta+1
\]
for a top differential, with order \(+\infty\) for zero. In local
coordinates take the logarithmic differential of a uniformizer and
ordinary differentials along the divisor as basis. A differential
\(du\) has coefficients of order at least \(\operatorname{ord}u\)
in this basis, and \(d\log u\) has coefficients of order at least zero.
Thus wedge products give lower bounds for \(\ell\) by addition.
For the divisor in (1), \(\ell(\omega)\le0\).
These estimates are unchanged in meaning after a finite extension:
at a divisor above it the logarithmic order of a pulled-back top
form is multiplied by the ramification index. To see this, write
the old uniformizer as a unit times the new uniformizer to that
power. The tangential residue extension is separable in characteristic
zero, so the determinant of the logarithmic change is a unit.
One can therefore take roots of coordinates and normalize all
orders by the same positive factor.

For instance if \(\ell(d\log V\wedge dU\wedge dh)\le0\), then
\[
 \operatorname{ord}(\partial_U F)\ge\operatorname{ord}F
                          +\operatorname{ord}h,\qquad
 \operatorname{ord}(\partial_h F)\ge\operatorname{ord}F
                          +\operatorname{ord}U
\]
in these coordinates. Wedge \(dF\) with the other two differentials
and divide by the indicated top form. Analogous inequalities with
a logarithmic derivative follow by using \(d\log U\). These apply
to rational functions and to algebraic coordinate extensions
where the differential identities are taken in the function field.
