# Boundary symmetry and intermediate fields of a plane Keller map

Let \(J_{x,y}(P,Q)\in\mathbb C^\times\), with
\(F=\mathbb C(P,Q)\subset L=\mathbb C(x,y)\). Call this finite extension
primitive if it has no strict intermediate field. We use formal substitutions
\[
 x=X(u),\qquad y=B(u)+C(u)v,\qquad
 X,B,C\in\mathbb C((u)),\quad X'C\ne0 .
\]
They embed \(L\) in \(\mathbb C(v)((u))\). Require that the restriction of
the order in \(u\) to \(L^\times\) have group \(\mathbb Z\).
This condition excludes artificial ramification by base change. Suppose
\[
 (P,Q)=\sum_{i\ge0}u^i R_i(v),\quad R_0=(p,q),\quad
 J_{u,v}(P,Q)=u^{m-1}a(u),\quad m>1,\quad a(0)\ne0
\]
with polynomial rows, \(a\in\mathbb C[[u]]\) and \(d=\deg p\ge1\).
The Jacobian has this form whenever \(X'C\) has order \(m-1\).
The chart is affine in the parameter on each source line. Compare
[Chau, Lemma 5](../affine-complements/sources/global-boundary-topology/chau-2003-two-remarks.pdf)
for the role of dicritical series. His coverage of the nonproper set
by images does not supply the degree or immersion hypotheses below.

## A field detected by the family of lines

**Theorem PlaneLineImageField.**
If the two series have support in
\(b\mathbb Z\) for any \(b>1\), then there is a field
\[
                 F\subsetneq E\subsetneq L
\]
generated over \(F\) by rational functions of \(x\). The valuation of
every nonzero element of \(E\) is a multiple of \(b\).

Over \(\mathbb C(x)\) take the implicit relation of \(P(x,y),Q(x,y)\)
as polynomials in \(y\). Its ideal in two indeterminates is prime of
height one, since at least one polynomial is nonconstant in \(y\).
Normalize an irreducible generator by setting a specified nonzero
coefficient to one. Write \(K\subset\mathbb C(x)\) for the field generated
over \(\mathbb C\) by its coefficients. It contains a nonconstant element,
since a constant relation would contradict the Jacobian. Extension to
\(\mathbb C((u))\) preserves the kernel by flatness, and \(y=B+Cv\)
is an invertible affine substitution over that field. Acting on the
coefficient field by \(u\mapsto\zeta_b u\) for a primitive root fixes
both parametrizing polynomials. It therefore fixes the normalized generator
by uniqueness. Thus \(E=FK\) lies in \(\mathbb C(v)((u^b))\), proving
the upper strict inclusion by the value group.

Here is an elementary argument for the other inclusion. If
\(F\cap\mathbb C(x)\ne\mathbb C\), write a nonconstant element as a ratio
of coprime target polynomials. Their pullbacks are coprime because the
common target zero set is finite and a Keller map has finite fibres
(the tangent spaces of fibres are zero). Comparing reduced fractions
in \(\mathbb C[x,y]\) gives a nonconstant polynomial
\(h(x)=H(P,Q)\). Choose one of least positive degree. If its degree
exceeds one, take a critical point \(c\). Each irreducible factor of
\(H-H(P(c,0),Q(c,0))\) pulls back to a nonconstant polynomial in
\(x\), by factorization of \(h(x)-h(c)\). Thus minimality forces the
target difference to be irreducible, with multiplicity one. But its
pullback vanishes at least twice on \(x=c\). The chain rule and the
invertible Jacobian force the image of this line into the finite
singular locus of that irreducible plane curve, impossible. Hence
\(x\in\mathbb C[P,Q]\). Differentiating \(x=H(P,Q)\) gives both
\(P_y,Q_y\in\mathbb C[P,Q]\), so this algebra is stable under
\(\partial_y\). Starting with an element of positive \(y\)-degree,
differentiate until the result is \(A(x)y+D(x)\) with \(A\ne0\).
Then \(y\in F\), contradicting \(E\ne L\). This proves \(K\not\subset F\).

The theorem does not promote a formal rotation to a rational automorphism
of \(L\). The intermediate field is stable under \(J(r(x),-)\) for any
\(r\in K\). Indeed for any two elements of \(E\), their Jacobian is in
\(E\) by extending the coordinate derivations of \(F\) through the
separable extension and multiplying the resulting determinant by
\(J(P,Q)\). The [polynomial replica theorem](../../hessian/hc4-triangular-graphs/REPLICA_DEGREE_AND_SOURCE_DERIVATIVE_FIELD_RECONSTRUCTION.md)
requires a polynomial multiplier. The [rational pencil theorem](PLANE_RATIONAL_PENCIL_DESCENT.md)
supplies a polynomial generator for this coefficient field and gives
a smaller plane Keller counterexample in the full-symmetry case at a
pole of \(x\).

## The space of first corrections

**Lemma PlaneBoundaryCorrectionSpace.**
Set \(D=\deg_y P\),
\(\ell=D-d,\ g=\gcd(p',q')\) monic, \(G=\deg g\), and
\(T=(p',q')/g\). There is a formal normalization preserving the chart
type in which \(a=1\) and every \(R_i=(A_i,B_i)\) for \(i>0\) has
\([v^d]A_i=[v^{d-1}]A_i=0\). Take the first nonzero \(R_k\)
with index outside \(b\mathbb Z\), for any divisor \(b>1\) of \(m\).
Then
\[
 R_k=H T,\qquad \deg H\le G+1+\ell .
\]
The two normalization equations cut the multiplier space to dimension
\(G+\ell\). Other conditions can reduce it further. If \(q\) is
nonconstant one can replace \(\ell\) by
\(\min(\ell,\deg_y Q-\deg q)\).

Indeed use \(v\mapsto \alpha(u)v+\beta(u)\), initially the identity.
At each positive order the two new coefficients act on the two prescribed
slots by a triangular matrix with diagonal \(d[v^d]p\). This recursion
works even if higher powers of \(v\) occur at positive orders. The density
is multiplied by \(\alpha\). Use a new uniformizer \(s\) satisfying
\(s^m=m\int_0^u t^{m-1}a(t)\alpha(t)\,dt\), choosing a root of the
nonzero leading constant. It has order one and is formally invertible.
Both operations preserve the value group, the transverse degree bounds
and the family of lines. Rename \(s\) as \(u\).

The coefficient of \(u^{k-1}\) in the Jacobian is
\(k\det(R_k,R_0')\), since two earlier indices in \(b\mathbb Z\)
cannot sum to \(k\). It vanishes. Coprimality gives the claimed polynomial
multiplier and the transverse degrees give its bound. The two slots
are independent already on the subspace generated by \(H=g,vg\),
as seen from \(p',vp'\). In particular when \(\ell=0\) the normalized
multipliers identify with \(\mathbb C[v]/(g)\) by reduction. In general
the remaining \(\ell\) parameters record the polynomial part of \(H/g\)
above degree one. The bound concerns a first correction, not the
dimension of the entire solution variety.

**Corollary PlaneImmersedPrimitiveExclusion.**
If \(g=1\) and
\(\ell=0\), the extension cannot be primitive. The same holds if
the second transverse degree is retained with \(q\) nonconstant.
Indeed the lemma with \(b=m\) leaves no first correction, so the field
theorem applies in the normalized chart.

## A second constraint and ordinary cusps

**Theorem PlaneBoundaryCuspSymmetry.**
Suppose \(G>0\) and set
\(W=\det(T,T')\). In the normalization let \(r\) be the first positive
index with \(R_r\ne0\). Then \(2r\le m\), \(R_r=H T\), and
\[
              r H^2 W\equiv {\bf1}_{2r=m}\pmod g .             \tag{1}
\]
Indeed if all entries before \(m/2\) and at \(m/2\) vanish, the
Jacobian coefficient at \(m-1\) is divisible by \(g\), impossible.
At order \(2r-1\) the two terms are
\(2r\det(R_{2r},R_0')+r\det(R_r,R_r')\), giving (1).

In the strict case \(2r<m\), require
\[
 D_*=\prod_{\xi:g(\xi)=0}
 (v-\xi)^{\lceil\max(0,\mathrm{ord}_\xi g-\mathrm{ord}_\xi W)/2\rceil}
 \ \mid\ H
\]
with zero exponent when \(W=0\) identically. This cuts the bound
to \(G+\ell-\deg D_*\), because the two independent normalizing
directions remain in the multiples of \(D_*\). At equality \(2r=m\),
\(W,H\) are units modulo \(g\). There are exactly two square-root
choices per distinct root for the residue of \(H\), even at multiple
roots, by lifting each digit with nonzero derivative. For each choice
the ambient normalized affine space has dimension \(\ell\).

There is an additional degree test when \(e=\deg q>0,\ e\ne d\).
Write \(\ell_Q=\deg_y Q-e\). Then
\[
    2(\deg H-G-1)\le\max(\ell,\ell_Q).
\]
In fact \(\deg W=d+e-3-2G\) by its leading coefficient.
The other term in the order \(2r-1\) equation has degree at most
\(d+e-1+\max(\ell,\ell_Q)\), which also bounds the constant right side.

Suppose now that \(\ell=0\), \(g\) is squarefree and
\(\gcd(g,W)=1\). These last two conditions mean that each finite
zero of the velocity is an ordinary cusp of the parametrized branch.
Then \(D_*=g\), so \(m=2r\). In fact **all indices are multiples of
\(r\)**. If \(r>1\), let \(k\) be the first exception. The lemma gives
\(R_k=K T\). At index \(k+r\) the only pairs of positive indices
contributing are \(k,r\) and \(r,k\). Earlier indices are multiples
of \(r\), and an index greater than \(k\) would leave less than \(r\).
Reducing modulo \(g\) gives \((k+r)HKW=0\) there. Thus \(g\mid K\)
and normalization forces \(K=0\). This proves the assertion.
Consequently a primitive cover in this cusp case requires **\(m=2\)**.
All arguments with zero loss work as well with the improved minimum
in the lemma.

The local pair \((v^2+u,v^3+3uv/2)\) has Jacobian \(3u/2\).
It explains why the last argument stops at two. It is an example of
the chart equations only. For positive loss or higher cusps the
congruence leaves genuine possible corrections. Neither the existence
of a suitable chart on every primitive cover nor the exclusion of
all imprimitive covers has been proved here.
