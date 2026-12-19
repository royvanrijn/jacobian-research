# Balanced support restrictions for ternary Gaussian moments

Take \(W,Z,T\) as in the
[sparse classification](THREE_REAL_GMC_MINIMAL_FAILURES.md).
Write \(P=\sum_{s=(i,j,k)}c_sW^iZ^jT^k\) with all displayed
coefficients nonzero. Put \(q_s=i-j,\ d_s=(i+j+k)/2\).
A balanced distribution is a probability vector on the support with
\(\sum p_s q_s=0\). Its projected coordinates are
\[
    u=\sum p_s i=\sum p_s j,\qquad v=\sum p_s k,\qquad
    D=u+v/2=\sum p_s d_s.
\]
Use the whole convex set of such distributions. Its vertices are the
neutral atoms and the unique balanced distributions on opposite pairs,
by the two linear constraints. Thus all extrema below are finite tests
on the support. A strict sign support has no balanced distributions and
is safe by the bounded charge of every fixed marker.

## A common minimum

**Proposition BS1.** If the minima of \(u\) and \(v\) are attained
at the same balanced distribution, some \(b\ge1\) satisfies
\(\mathbb E(P^{bp})\ne0\) for every sufficiently large rational prime
\(p\). This allows arbitrarily many terms and arbitrary degree.

**Proof.** Denote the two rational minima by \(u_*,v_*\).
Take a common denominator \(L\) and form the Laurent polynomial
\[
 F=\sum c_s X^{L(i-u_*)}Y^{L(j-u_*)}H^{L(k-v_*)}.
\]
It is nonzero and the origin is in its Newton polytope. By the
[Laurent constant-term criterion and finite-type reduction](../../moments/vanishing/LAURENT_AND_BINARY_GAUSSIAN_VANISHING_EQUIVALENCES.md),
applied to \(F^{2L}\), some power \(F^b\) with \(2L\mid b\)
has nonzero constant coefficient \(C\). Here \(a=bu_*, h=bv_*\)
are integers and \(h\) is even. This gives a nonzero coefficient at
\((a,a,h)\) in \(P^b\).

In the Wick sum for \(P^{bp}\) every contributing monomial has
exponents \((A,A,H')\) with \(A\ge pa,\ H'\ge ph\) even in the last
coordinate. Divide by \((pa)!\,(ph-1)!!\). Both factorial ratios
are integers. Reduce in a finite residue field at \(p\) retaining
\(C\ne0\), possible at every sufficiently large prime by the
finite-type reduction above. Frobenius leaves only exponents divisible
by \(p\). If \(A>pa\) the first ratio then contains a multiple of \(p\).
If \(H'>ph\) the second contains \(p(h+1)\), since \(p\) is odd
and \(H'\ge p(h+2)\). The remaining term is \(C^p\ne0\).

This adapts [Long's prime-index argument](https://raw.githubusercontent.com/octonion/mathematics/2f1ba8ae5d3d282141aca2285326a2d31ce20cd2/gmc/gmc2_stronger_arbitrary_torus.tex)
to a simultaneous minimum. In particular it applies if either
\(i+j\) or \(k\) is affine in the charge on the support.
A minimum of their sum alone does not justify division by both
factorials.

## A unique maximizing pair

**Theorem BS2.** Suppose the maximum of \(D\) among balanced
distributions is attained uniquely on a pair with charges of opposite
signs. Then \(\mathbb E(P^m)\ne0\) for infinitely many positive
integers \(m\).

We give the analytic argument in detail because a single leading
monomial in a moment at a varying order need not dominate the whole
sum. The fixed-phase comparison is
[Pemantle–Wilson, Theorem 4.1](https://arxiv.org/pdf/0903.3585).
Here lower powers move the critical points. We include the required
uniform local estimate and address cancellation between their values.

**Proof.** If all sufficiently large moments vanish, they do so for
some algebraic choice of nonzero coefficients with the same support.
Indeed the ideal of those moment equations in the Laurent coefficient
ring over \(\overline{\mathbb Q}\) is proper by the given complex
solution. Apply the weak Nullstellensatz. We can therefore work with
algebraic coefficients.

Let the charges be \(q,-r\) with \(q,r>0\), let \(N=q+r\), and
denote the maximizing coordinates by \(\alpha,\beta\).
The line through the two points in the charge-height plane gives
\[
 d_s+\lambda q_s\le D_*=\alpha+\beta/2 ,
\]
with equality exactly on these two terms. Indeed any further term on
or above the line can be balanced against an endpoint, or used alone
at charge zero. Choose \(B\ge1\) clearing the denominators of the
gaps and put \(\epsilon=m^{-1/B}\).
Scale \(P\) and act by \(W\mapsto zW,\ Z\mapsto z^{-1}Z\) to make
both selected coefficients one. These operations preserve vanishing.

In polar coordinates \(WZ=m u,\ T=\sqrt m\,t\), integrate in \(u\ge0\),
\(t\in\mathbb R\) and angle \(\theta\). At each \(u,t\) the angular
average is a Laurent constant term. Thus one may set
\(W=\sqrt{mu}\,m^\lambda z,\ Z=\sqrt{mu}\,m^{-\lambda}/z\)
on **any** circle \(z=R e^{i\theta}\), even with radius and angular
origin depending on \(u,t\). Up to the positive common factor
\(m^{mD_*+3/2}/(2\pi)^{3/2}\) the integral is that of \(G_\epsilon^m\)
against \(du\,dt\,d\theta\), where
\[
 G_\epsilon=e^{-u-t^2/2}\sum_s c_s
     u^{(i+j)/2}t^k z^{q_s}
      \epsilon^{B(D_*-d_s-\lambda q_s)}.                         \tag{1}
\]
For \(u>0,\ t\ne0\), write \(A_+,A_-\) for the absolute radial
monomials of the two selected terms, omitting the Gaussian.
Minimize \(A_+R^q+A_-R^{-r}\) by
\(q A_+ R^q=r A_-R^{-r}\). With the Gaussian restored this minimum is
\[
      L(u,t)=C e^{-u-t^2/2}u^\alpha |t|^\beta
\]
for a positive algebraic \(C\). The formula extends to the boundary
as an infimum, including when a term vanishes. We have \(\alpha>0\).
The maximum \(M>0\) occurs only at
\(u=\alpha,\ t=\pm\sqrt\beta\), with just \(t=0\) when \(\beta=0\).
In the latter case neither selected term contains \(T\).

Near these points the minimizing radius is a real analytic function
which extends holomorphically to a neighborhood, with the sign of
\(t\) fixed if necessary. At each radial maximum there are exactly
\(N\) angular points of equality in the triangle inequality. Center
the angle at each in turn. On that neighborhood
\[
 G_0=\zeta L(u,t)\left((r/N)e^{iq\theta}
                             +(q/N)e^{-ir\theta}\right),
                 \qquad \zeta^{2N}=1 .                           \tag{2}
\]
The Hessian of \(\log(G_0/(\zeta M))\) is negative diagonal at its
critical point, with entries \(-1/\alpha,-2,-qr\), replacing \(-2\)
by \(-1\) when \(\beta=0\).

The rest of the integral is exponentially smaller than \(M^m\).
For clarity, take fixed small radial neighborhoods and there use the
minimizing radius. Outside small boxes around equality points the
strict gap persists on compact sets by continuity. On the compact
radial complement each point admits a finite positive radius with
the limiting triangle bound strictly below \(M\), by the infimum
formula. A finite cover and a measurable choice among these radii
give a uniform gap for small \(\epsilon\). On the unbounded tail take
radius one. A fixed Gaussian times a polynomial dominates (1) there,
is integrable, and has arbitrarily small supremum far out. This also
justifies the exponential estimate for the tail.

### Moving the critical points

In each box write \(\phi=\log(G_\epsilon/(\zeta M))\) with branch
zero at the original maximum for \(\epsilon=0\).
The analytic implicit function theorem gives a critical point
\(s(\epsilon)\) near the old center. The Taylor coefficients of
\(f(\epsilon)=\phi(s(\epsilon),\epsilon)\), with \(f(0)=0\), are
algebraic. In fact (1) divided by \(\zeta M\) has an algebraic Taylor
series at the center. The constant exponential cancels, the radii
are rational powers of nonvanishing monomials, and the angular
phases in (2) are roots of unity. Solving for the critical point at
successive orders uses the invertible algebraic Hessian.

Translate each box by \(s(\epsilon)-s(0)\) in complex coordinates.
The side integrals are exponentially small by the strict gap on
the faces and Cauchy's theorem applied one coordinate at a time.
On the translated real box the real part of
\(\phi(s(\epsilon)+x,\epsilon)-f(\epsilon)\) is at most
\(-c|x|^2\) for fixed \(c>0\), by the Hessian and a uniform cubic
remainder on sufficiently small boxes. Scaling \(x\) by \(m^{-1/2}\)
and applying dominated convergence therefore gives a contribution
\[
       (\zeta M)^m m^{-3/2}\exp(m f(m^{-1/B}))(C_0+o(1)),         \tag{3}
\]
up to the exponentially small errors. The same \(C_0>0\) occurs
in every box by (2). The possible complex movement is absorbed in
the exponential, so replacing a moving point by its limit before
taking the \(m\)-th power would be unjustified.

### Why some large powers survive

Take \(m\) divisible by \(2N\). For each box expand
\[
      m f(m^{-1/B})=\sum_{j=1}^{B-1} c_j m^{1-j/B}+c_B+o(1).
\]
Keep the lexicographically largest vector of real parts through
\(B-1\). After removing its common real exponential, the other
vectors contribute \(o(1)\). Group retained boxes by the imaginary
parts through \(B-1\). In each group the coefficient
\(C_0\sum\exp(c_B)\) is nonzero by
[Lindemann–Weierstrass](https://isa-afp.org/entries/Hermite_Lindemann.html),
since the \(c_B\) are algebraic and repeated values have positive
integer multiplicities. Equivalently take a rational basis of the
span of these exponents, clear denominators, and use algebraic
independence of the exponentials of the scaled basis elements.

Distinct groups have asymptotically orthogonal phases on this
progression. Indeed after writing \(m=2N n\), the difference \(g(n)\)
is a real sum of powers with largest surviving exponent \(0<a<1\).
On \([X,2X]\) the derivative has magnitude comparable to \(X^{a-1}\)
and the second derivative is \(O(X^{a-2})\). Replacing the sum of
\(e^{ig(n)}\) by an integral costs \(O(1+X^a)\), by integrating
the derivative on each unit interval. Integration by parts bounds
the integral by \(O(X^{1-a})\). The normalized mean square of the
grouped sum thus tends to the positive sum of squared coefficient
moduli. This contradicts eventual vanishing, including when there
is only one group. This proves BS2.

## Neutral terms and the remaining support problem

**Proposition BS3.** Suppose all nonzero charges have the same sign,
allowing also an entirely neutral phase. Let \(P_0\) be the sum of
the neutral terms, a polynomial in \(U=WZ,T\). Purity and safety
of \(P\) are respectively equivalent to purity and safety of \(P_0\)
for independent \(U\) of exponential law with mean one and \(T\)
standard normal, with markers in \(\mathbb C[U,T]\).
If \(P_0\ne0\) is pure, its highest total degree in the original
coordinates is attained at least twice and some term has lower degree.

**Proof.** Pure moments only see \(P_0\), as do moments against
neutral markers. In the converse direction expand with \(j\) factors
of \(P-P_0\). For each fixed marker, \(j\) is bounded by the largest
absolute marker charge. For each such \(j\) project its product with
the marker to charge zero and use safety for \(P_0^{m-j}\).
The asserted laws follow from polar coordinates.

If \(P_0\) is homogeneous of degree \(d\), on the unit sphere its
value is the nonzero polynomial \(H(t)=P_0((1-t^2)/2,t)\).
Nonvanishing follows by radial scaling, and \(t\) on this sphere
is uniform on \([-1,1]\). Each moment is its normalized interval moment times a
positive radial moment. Apply
[Müger–Tuset, Theorem 2.1](https://arxiv.org/pdf/1910.12148)
after affine change of interval.

If instead there is a unique highest term \(U^iT^k\), normalize
its coefficient to one. The algebraic specialization and the moving
critical point calculation (3) apply with no angular variable.
For \(i>0\) use the density \(e^{-u-t^2/2}\) after scaling as in
(1), so the limiting integrand before taking the power is
\(e^{-u-t^2/2}u^it^k\). The maxima of its modulus are at
\(u=i,\ t=\pm\sqrt k\), coalescing to the single point \(t=0\)
when \(k=0\). Their log Hessians have entries \(-1/i\) and \(-2\)
(or \(-1\) at zero). Use \(m^{-1}\) in place of \(m^{-3/2}\)
in (3). For \(i=0\) and \(k>0\) use scaled Cartesian coordinates
in all three variables. The first two coordinates at the maxima are
zero and their log Hessian is \(-I_2\). In both calculations \(B=2\),
the two signs give phases \(\pm1\), and the same tail bound and
mean-square proof on even \(m\) apply. A nonzero constant is immediate.
This rules out purity for a unique highest term.

### Consequences for four terms in arbitrary degree

By [SQ3](THREE_REAL_GMC_MINIMAL_FAILURES.md) a failure with at most
four terms must have degree at least five. BS1–BS3 leave the following
two tests. Deciding both, keeping the term counts separate, decides
the unrestricted four-term problem. A three-term neutral failure would
also give an exactly four-term failure by adding \(W\) in BS3.

* In the neutral law of BS3, test three or four terms, with a tie
  for highest degree \(2i+k\), a lower term and no common minimum of
  \(i,k\). A failure there is already a ternary failure. Conversely
  any failure with only one nonzero sign gives such a neutral failure
  after dropping the charged terms. The neutral part itself would
  have degree at least five by the bounded sparse theorem.
* With both signs present, the minima of \(u,v\) must be disjoint.
  At the top of the balanced slice either a neutral atom is maximizing
  or at least two distinct opposite pairs are maximizing. These
  alternatives include ties. Test the positive pure equations and
  mixed markers on these remaining supports, of size at most four
  and degree at least five.

For example, a necessary tie when all charges are nonzero forces at
least three terms on a common supporting line of the points
\((q_s,d_s)\), counted with their original multiplicities. This is a
linear restriction on the exponents. A tie alone gives no purity or
failure conclusion. The shear \(Z+WT-W^3/2\) has such a tie and
is safe. Long's quartic has both neutral and opposite maximizing
distributions, with disjoint radial minima, and fails.
