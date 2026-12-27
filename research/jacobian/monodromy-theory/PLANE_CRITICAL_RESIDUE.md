# A residue test on a single level of a plane polynomial

For a plane polynomial \(P\) with a polynomial Jacobian companion,
the restriction of \(y\,dx\) to **each** level of \(P\) is exact.
It follows that the coefficient of \(x^{-1}\) in every expansion of
\(y\) on such a level is zero. This applies to special levels too.
It gives an obstruction using a finite initial polynomial, even
without finding a parametrization of the level or a companion.

Compare [Chau, Theorem A](https://eudml.org/serve/262821/accessibleLayeredPdf/0)
on the number of poles of the companion on one level. The test here
does not count those poles. It also works when the companion has a pole
along the branch being tested.

## The weighted equation

**Theorem PlaneCriticalResidue.**
Over \(\mathbb C\), consider the equation \(J_{x,y}(P,Q)=G\) with
\(P\) nonconstant, \(G\ne0\) polynomial and \(Q\) sought polynomial.
Choose \(A\in\mathbb C[x,y]\) with \(A_y=G\). Use any chart
\[
            x=z^{-n},\qquad y=B(z)+z^\ell v,\qquad
       n\ge1,\quad \ell\in\mathbb Z,\quad B\in\mathbb C((z)).
\]
Write \(\widetilde H=H(z^{-n},B+z^\ell v)\) and take order in \(z\)
with \(v\) indeterminate. Assume
\[
       \ell+\operatorname{ord}_z\widetilde G\ge n,\qquad
       R(v)=[z^n]\widetilde A .
\]
For \(c\in\mathbb C\), let \(p_c(v)\ne0\) be the coefficient at the
lowest power of \(z\) in \(\widetilde P-c\). A necessary condition is
\[
                     p_c(b)=0\quad\Longrightarrow\quad R(b)=0.       \tag{1}
\]
Equivalently the squarefree part of \(p_c\) divides \(R\).
The latter polynomial is independent of the choice of \(A\), since a
polynomial in \(x\) has no term \(z^n\). At equality in the order
hypothesis its derivative is the leading polynomial of \(\widetilde G\).

Indeed if a companion exists, \(P\,dQ+A\,dx=dH\) for a polynomial
\(H\), by closedness and termwise polynomial integration. On \(P=c\)
this gives \(A\,dx=d(H-cQ)\). Each root \(b\) of \(p_c\) lifts, after
allowing fractional powers, to a solution \(v=b+o(1)\) of the level
equation. For clarity, factor the polynomial in \(v\) over a finite
splitting extension of \(\mathbb C((z))\). Use a uniformizer \(u\)
there with \(z=u^e\). Such a parameter is obtained by taking an
\(e\)-th root of the unit in the expression for \(z\) in a local
parameter, since the residue field is \(\mathbb C\) and the
characteristic is zero. In the product of linear factors, normalize
each factor to minimum coefficient order zero. Factors with a polar
root reduce to constants, and the others reduce to the linear factors
at the limiting roots. Their product up to scalar is \(p_c\). This
argument includes multiple roots and drops in degree.

Now \(\partial_v\widetilde A=z^\ell\widetilde G\) starts at order
at least \(n\). All earlier coefficients of \(\widetilde A\) are
constant in \(v\), so the coefficient at \(z^n\) after inserting the
lift is exactly \(R(b)\). The residue of \(A\,dx\) in \(u\) is
\(-enR(b)\), zero by exactness. This proves (1).

If \(P\) is a submersion with every fibre irreducible, failure of (1)
forces a nonzero selected period coefficient of \(G\omega\) in the
[finite vertical test](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-finite-test-for-the-polynomial-jacobian-equation),
where \(dP\wedge\omega=dx\wedge dy\). This conclusion follows by
contraposition. The residue above is on a level of \(P\) and uses
\(A\,dx\). It need not itself be a residue of \(G\omega\), or locate
the exceptional value at which the period test fails.

## The critical coefficient for a Keller pair

**Corollary PlaneCriticalMonomial.**
Suppose \(J(P,Q)=1\) and write
\[
          x=z^{-n},\qquad y=B_{<n}(z)+z^n v,
\]
where the Laurent polynomial \(B_{<n}\) has exponents strictly less
than \(n\). For every \(c\), the leading polynomial of
\(\widetilde P-c\) is a **single monomial** in \(v\), possibly
constant. The same holds for any first component obtained by a
polynomial target automorphism, after constant rescaling of the
companion.

Indeed take \(G=1,\ A=y,\ \ell=n\), giving \(R(v)=v\). The only
allowed root is zero. In particular at order zero the coefficient
of a bounded \(\widetilde P\) must be constant, since one can
subtract any \(c\). For \(n=1,B_{<1}=0\) this says that the highest
part of \(P-c\) for weights \((1,-1)\) is a monomial. The statement
applies after an arbitrary choice of polynomial source coordinates
and keeps the entire specified part of a fractional expansion for
\(n>1\).

A useful consequence is that if \(P\) stays bounded on **one** arc
\(y=B_{<n}+b z^n+o(z^n)\) with \(b\ne0\), then it is bounded with
the same limit \(c\) on the **whole** disk
\(y=B_{<n}+z^n v\) for integral \(v\). Indeed the order of \(P-c\)
at the chosen arc equals its order for indeterminate \(v\), since
the leading monomial does not vanish at \(b\). That order is positive.
All these statements hold for formal arcs, allowing fractional
exponents in the remainder.

## Boundedness along one shifted hyperbola

**Theorem PlaneHyperbolaInversion.**
Suppose \(J(P,Q)\) is a nonzero constant in polynomial source
coordinates \(x,y\). Let \(Y\in\mathbb C[x]\) and \(b\ne0\).
If \(P\) has finite limit \(c\) at \(x=\infty\) along one arc
\[
                   y=Y(x)+b/x+o(1/x),
\]
the pair is invertible. No restriction is placed on \(Q\) along the
arc, on degrees, or on irreducibility of levels.

Take \(n=1,\ B_{<1}=Y(1/z)\). The disk conclusion at \(v=0\) makes
the polynomial \(P(x,Y(x))\) identically \(c\). After subtracting
\(Y\) from the second coordinate the map therefore takes a line
into a line. On this source line the derivative of the other component
is a nonzero constant, since its product with the transverse derivative
of the first is a nonzero constant up to sign. Thus the restriction
is injective. Apply [Gwoździewicz, Theorem 1.1](../../hessian/hc4-triangular-graphs/sources/gwozdziewicz-alg-geom-9305008v1.pdf).

For a submersion \(P\) with all fibres irreducible this gives a time
period obstruction without the one-line theorem. Unless
\(P=c+a(y-Y(x))\), \(a\in\mathbb C^\times\), we have
\(P(x,Y(x))\not\equiv c\) by smoothness and irreducibility. Thus
\(\widetilde P-c\) on the whole disk has order at most zero, whereas
it has positive order on the specified arc. Its leading polynomial
has a root at \(b\ne0\), violating (1). In particular there is no
generic rational primitive by
[PlaneTimePrimitive](PLANE_PERIODS_AT_INFINITY.md#reduction-to-one-differential).
For instance \(P=y-Y(x)\) shows why the coordinate exception is needed.

This covers **every** polynomial in \(z,w\) in the reciprocal chart
\[
 z=1/x,\qquad w=x^\ell y+R_0(x),\qquad
 \ell\ge2,\qquad \deg R_0<\ell,\qquad [x^{\ell-1}]R_0\ne0
\]
that is also polynomial in \(x,y\). Fix \(w=0\) to obtain the arc,
with \(b=-[x^{\ell-1}]R_0\). The restriction at \(z=0\) can be
constant or nonconstant. This removes the shifted-power requirement
in the nonzero-coefficient case of the
[cyclic calculation](PLANE_MIXED_CYCLIC_PERIODS.md#a-plane-application-with-a-moving-critical-value).

For a direct check on its odd-power examples take
\(w=x^2y+(\zeta-1)x,\ V=xy+\zeta-w^2,\ P=(w^2+1-V^k)/w\),
where \(\zeta^k=1,\ \zeta\ne1,\ k\ge3\) odd. At \(x=1/z,\ y=zv\)
one has \(w=(v+\zeta-1)/z\) and the leading polynomial is
\((v+\zeta-1)^{2k-1}\), with forbidden root \(1-\zeta\).
This detects the obstruction without computing any covering curve.

## A limitation at finite target values

At a prime of the finite target normalization where both outputs
are bounded, the same polynomial primitive already forces
\([z^n]y=0\) when \(x=z^{-n}\), by the residue along a general
transversal. Thus a direct application of the nonzero-coefficient
criterion on that transversal cannot finish the conjecture.

**Corollary PlaneSimplePolarPrime.**
There is nevertheless a restriction when \(x\) has a simple pole.
In the notation of the
[polar chart calculation](PLANE_RATIONAL_PENCIL_DESCENT.md#valuations-on-the-finite-normalization),
if the index over the target is \(m\), after subtracting a polynomial
in \(x\) the expansion must be
\[
                 y=\sum_{i=2}^{m} b_i z^i+z^{m+1}v,
                    \qquad \text{some } b_i\ne0 .
\]
Indeed \(x=1/z\), the first varying coefficient occurs at \(m+1\)
by the area order, and the coefficient at one vanishes by the residue.
If every displayed \(b_i\) vanished, setting \(v=0\) would make both
components bounded on the entire straightened line at infinity, hence
constant on it. This contradicts the Jacobian. In particular a prime
unramified over the target cannot have a simple pole in any polynomial
source coordinate.
