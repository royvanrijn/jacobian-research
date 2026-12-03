# Joint Hermite head bounds for antipodal right contacts

The first-moment bound for a nearly radial antipodal average gives
explicit parity reserves at a hypothetical rightmost contact. Keeping
the second Hermite weight extends these restrictions. A directed
cover of the joint support directions excludes candidates with
even angular energy at most \(1/30000\) through \(7/8\), and at
most \(1/10000000\) through \(879/1000\).

[Antipodal first-moment bound (AP2)](THREE_CELL_ANTIPODAL_CENTROID_RESERVE.md)

## The joint degree-one and degree-two right-contact condition

The first-moment reserve (AP2) extends to higher correlations by
keeping the quadratic head rather than eliminating it. At a right
contact,
\[
 2r W_1(A)+r^2 W_2(A)\ \ge\
 C(r):=3(S_r(T)-1/3)-rS'_r(T).
\]
This follows by expanding the absolute spectrum since the
coefficient \(3-m\) of each degree \(m\ge3\) is nonpositive.
The radial part of the second Hermite weight is less than
\(R_{2,*}=216369/10^6\) by [the radial second-degree cap (JR10)](THREE_CELL_JOINT_RADIAL_DUAL.md).
Its remaining part is at most \(\delta_{\rm even}\), because
each degree-two Hermite mode belongs to the even subspace and
the radial projection commutes with the number operator. Hence
\[
 2W_1(A) \ge
 \frac{3(S_r(T)-1/3)}r-S'_r(T)
                 -r\big(R_{2,*}+\delta_{\rm even}\big).
\]
The right side is strictly decreasing in \(r\) for each fixed
\(\delta_{\rm even}\). Its Hermite expansion has constant term
\(2W_1(T)\), linear coefficient
\(W_2(T)-R_{2,*}-\delta_{\rm even}<0\), and nonpositive remaining
coefficients. The value \(W_2(T)=9/(16\pi^2)\) follows from the sector centered
on the first axis, whose centered quadratic matrix is
\(\operatorname{diag}(\sqrt3/(4\pi),-\sqrt3/(4\pi))\). The three
sectors contribute equally. Thus an upper bound on
\(\delta_{\rm even}\) valid for a proposed candidate is excluded
through an entire correlation prefix whenever the scalar
comparison with (AP2) holds at its right endpoint.

Using the exact simplex correlation formula and directed Arb
arithmetic gives the following endpoint tests. The last column
bounds the positive margin in the inequality with the original
multipliers \(2r,r^2\).
\[
\begin{array}{c|c|c}
\text{maximal }r &\text{forbidden }\delta_{\rm even}
                 &\text{strict lower margin}\\ \hline
4/5     &\le1/2000   &0.0023387\\
81/100  &\le1/4000   &0.0067590\\
41/50   &\le1/8000   &0.0039700\\
33/40   &\le1/16000  &0.0022996\\
827/1000&\le1/16000  &0.0000881\\
207/250 &\le1/32000  &0.0008574\\
829/1000&\le1/64000  &0.0007030\\
83/100  &\le1/128000 &0.0000600
\end{array}
\]
The checker evaluates the orientation and radial-head constants
with directed Arb arithmetic and verifies each endpoint margin.

[Directed checker](check_three_cell_antipodal_joint_head.py)

### Joint optimization of the two sharp heads in the radial-even class

The two head maxima in the preceding comparison need not use the
same radial types. A small dual retains that information exactly
for \(\delta_{\rm even}=0\). Put \(t=R^2/2\) and use the exponential
measure \(d\nu(t)=e^{-t}dt\). For a pure type \(i\) put \(p_i=e_i\);
for the binary type \(e=\{i,j\}\) put \(p_e=(e_i+e_j)/2\).
Let \(Q\) be a \(3\)-by-\(2\) matrix with centered columns and
\(\lambda\in\mathbf1^\perp\). For \(\|Q\|_{\rm F}^2+|\lambda|^2=1\)
define the six costs
\[
 \begin{split}
 \ell_i(t)&=r\, (t-1)\lambda\cdot p_i,\\
 \ell_e(t)&=r\,(t-1)\lambda\cdot p_e
       +\sqrt{2r}\,|Q^{\mathsf T}d_e|\sqrt{2t}/\pi .
 \end{split}
\]
The radial degree-two moment vector is
\(\int(t-1)p(t)d\nu(t)\), since \(t-1\) is the
unit radial degree-two Hermite. At each binary radius, the linear
first-Hermite objective is maximized by a semicircle whose direction
is \(Q^{\mathsf T}d_e\), by the same argument as for (AP1).
For a pure radius the first-Hermite objective is zero.
It follows by ordinary norm duality, exchanging the two suprema, that
the sharp upper bound for
\(\sqrt{2rW_1+r^2 W_2}\) in this class is
\[
 \sup_{\|Q\|_{\rm F}^2+|\lambda|^2=1}
 \inf_{\beta\in\mathbf1^\perp}
       \int \max_{j=1,\ldots,6}
                    \big\{\ell_j(t)+\beta\cdot(p_j-v)\big\}\,d\nu(t),
             \qquad v=(1/3,1/3,1/3).
\]
Indeed the \(p\)-mean \(v\) is an interior point of the feasible
ordinary label-mass simplex, since the pure types alone realize
all masses. The linear assignment value as a function of its
two independent margins is finite concave when fractional
types are admitted, and so has a supergradient at \(v\).
This gives exact price duality. Fractional radial selections
can be purified for these finite integrals: on a positive
measure set of nonordinary choices at least two fixed types
have uniformly positive weights. Choose a bounded nonzero
sign-changing perturbation supported there and orthogonal to
all finitely many constraint and objective test functions.
This contradicts extremality in the weak-star compact set of
fractional solutions with its optimum fixed. Thus retaining
ordinary radial types gives the same optimum. Each pairwise
difference in the maximum is quadratic in \(\sqrt t\);
once the breakpoints are known the integral uses only
exponential and incomplete-gamma tail integrals. Fixed prices
are valid for upper enclosures irrespective of dual attainment.

For an exact limitation of the two-degree test, consider the pure
inner disk of mass \(1/3\) with opposite halfplanes on its complement.
This profile has
\(W_2=(2/3)\log^2(3/2)\), since its vector of radial quadratic
moments consists of two equal contributions from the outer part
and the compensating contribution from the inner disk.
The directed evaluation at \(r=0.88\) places this actual
profile above the joint degree-two necessary threshold.
This check concerns only the low-degree test.


## A complete cover of the joint support directions

For a fixed endpoint \(b\in(0,1)\), define
\(H_b(A)=\sqrt{2bW_1(A)+b^2W_2(A)}\).
The replay below checks \(H_b(A)<h_b\) for every balanced
partition with radial antipodal average, using the exact support
formula above.

To cover the \(Q\)-part of the support direction, note that the
cyclic edge vectors \(d_1,d_2,d_3\) sum to zero and that any two
span the centered label plane. Thus the vectors \(Q^{\mathsf T}d_j\)
can be any three planar vectors summing to zero. Their lengths
\(c_j=|Q^{\mathsf T}d_j|\) are exactly the triples of nonnegative
lengths obeying the triangle inequalities, including degenerate
triangles. Their squared sum is \(3\|Q\|_{\rm F}^2\), since
\(\sum_j d_jd_j^{\mathsf T}\) is three times the projection onto
the centered label plane. The support depends only on these lengths
and on \(\lambda\). Label symmetry permits sorting \(c_1\ge c_2\ge c_3\).
Every sorted triple in the triangle cone has the form
\[
  (c_1,c_2,c_3)=(a+2u+2v,\ a+u+2v,\ u+2v),
       \qquad a,u,v\ge0.
\]
Indeed \(a=c_2-c_3\), \(u=c_1-c_2\) and
\(v=(c_2+c_3-c_1)/2\).
Write \(\lambda=(x,y,-x-y)\). Splitting the signs of \(x,y\)
gives four simplicial cones with the standard five coordinate
rays in \((a,u,v,|x|,|y|)\). The norm on directions is
\[
          \|D\|^2=(c_1^2+c_2^2+c_3^2)/3+|\lambda|^2 .
\]
An exact midpoint split of two generator rays covers the original
cone by its two children, each replacing one of those rays by their
midpoint. To verify the cover directly, write a point as a
nonnegative combination of the old rays. If the coefficient of the
first split ray is at least the second, keep their coefficient
difference on the first ray and use twice the smaller
coefficient on the midpoint. The other inequality
gives the second child. This is a union statement and needs no
triangulation or measure hypothesis at cone boundaries.

For normalized generators \(e_1,\ldots,e_5\) of a terminal cone,
let \(w\) be the unit direction of \(\sum_j e_j\). The replay
gives an upper bound \(M\) on their five support values and a
positive lower bound \(\alpha\) on all \(w\cdot e_j\), in the
norm's inner product. Every unit direction in this cone is a
normalized convex combination of the \(e_j\). Its support is
at most \(M/\alpha\) by the sublinearity of the support function
and the lower bound on the norm of the convex combination
obtained by testing against \(w\). The checker requires
\(M<\alpha h_b\) on every terminal cone.

Each generator's support upper bound uses a dyadic price.
The checker integrates the resulting maximum of six polynomials
in \(z=\sqrt t\). It encloses every pairwise intersection using
directed quadratic roots. On each root-free interval the
ordering is constant, and a midpoint interval test retains
every possible winner. Integrals use the exact tails
\[
 \int_{z^2}^\infty t e^{-t}\,dt=(1+z^2)e^{-z^2},\qquad
 \int_{z^2}^\infty \sqrt t\,e^{-t}\,dt
    =ze^{-z^2}+\tfrac{\sqrt\pi}{2}\operatorname{erfc}(z),
 \qquad \int_{z^2}^\infty e^{-t}\,dt=e^{-z^2}.
\]
Inside a root enclosure the coordinatewise maximum of
polynomial coefficients gives an upper bound, since the
monomials are nonnegative. Beyond \(z=10\) the checker bounds
\(z\) by \(z^2\) and uses the absolute coefficient bounds.
The proposal of prices and split directions uses ordinary
floating point. Rational splits, every support upper bound
and full coverage of the four cones are checked independently
of those proposals. The receipt contains all terminal directions
and their prices, and a complete split tree for each orthant.

### Passing from exact radial even parts to a parity reserve

Let \(\delta=\|(I-P_{\rm rad})f^+\|_2^2\).
The dominant-type rounding in (AP2) changes a set of mass
\(q\le4\delta\). It produces an ordinary partition \(A_0\) with
radial antipodal types and total positive label-mass imbalance
at most \(q\). Balance can be restored while keeping that
radial type property. Choose an excessive donor label \(i\)
and a deficient recipient \(j\). On selected radii transfer the
whole \(i\)-portion of the circle to \(j\). At each radius
its Gaussian angular mass is \(0,1/2,\) or \(1\), so the
nonatomic radial measure lets us transfer the exact smaller
of the excess and deficiency. A pure radius remains pure. On a
binary radius the transfer either changes its binary type or
makes it pure. Iterate until balance. Each transfer removes
one excess or one deficit. Donors are never recipients, and
recipients are never overloaded, so the total changed mass
between \(A_0\) and the repaired partition \(A_1\) is at most \(q\).

Pure repairs contribute no centroid change. The Gaussian mass
of binary radii changed in the repair is at most \(2q\), since
each such radius loses at least one half-circle label. If one
binary label changes, the centroid matrix difference at that
radius has norm at most \(\sqrt2 R/\pi\) by the hemisphere
bound. If both change, they are two distinct donors and must
go to the single deficient label. The change is then the negative
of the original pair's centroid matrix, with the same bound.
Consequently the total centroid error between \(A\) and \(A_1\)
is at most
\[
        E_1(q)=\sqrt2\{J(q)+J(2q)/\pi\}.
\]
The two partitions differ on a set of mass at most \(2q\).
For \(2q<e^{-2}\) the highest values of \(|t-1|\) on a set
of that mass are attained on the upper tail \(t\ge-\log(2q)>2\).
By the rearrangement bound, the radial quadratic moment
error in the label plane is at most
\[
        E_2(q)=-\sqrt2(2q)\log(2q).
\]
Finally the squared norm of the nonradial degree-two head of
\(A\) is at most \(\delta\), and the corresponding head of
\(A_1\) is zero. The radial quadratic direction is orthogonal
to all other degree-two modes. The triangle inequality in
the joint head therefore gives
\[
 H_b(A)
 \le h_b+\sqrt{\,2b E_1(q)^2+b^2(E_2(q)^2+\delta)\,}.
\]
All added terms are increasing in \(q\) and \(\delta\) in
the displayed small-mass range.

The endpoint comparison extends to all smaller correlations.
The quantity \(2W_1(A)+rW_2(A)\) is increasing in \(r\).
By its Hermite expansion, \(C(r)/r\) extends continuously to
\(2W_1(T)=9/(4\pi)\) at zero and is concave on \([0,b]\).
Indeed its only terms above degree one are
\(-\sum_{m\ge4}(m-3)r^{m-1}W_m(T)\).
For the two endpoints below the value \(C(b)/b\) is
strictly below \(9/(4\pi)\), as the checker verifies.
Thus a strict upper bound \(H_b(A)^2<C(b)\) excludes
the same parity class at every right-contact correlation \(r\le b\).

\[
\begin{array}{c|c|c|c|c}
 b& h_b&\text{cone leaves}&\text{forbidden }\delta
      &\text{strict lower joint-head margin}\\ \hline
 7/8      & 1391/2000&5523&\le1/30000    &0.0004770\\
 879/1000 & 2789/4000&6022&\le1/10000000 &0.0001167
\end{array}
\]

[Directed support checker](check_three_cell_antipodal_joint_support.py) ·
[Cover at \(7/8\)](three_cell_antipodal_joint_support_875_verification.txt.xz) ·
[Cover at \(879/1000\)](three_cell_antipodal_joint_support_879_verification.txt.xz)
