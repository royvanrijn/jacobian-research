# Rational weights and an example beyond all level residues

A pole of the base density at one suitably chosen value rules out
every nontrivial cyclic character of a separated rational weight.
We apply this to polynomial submersions for which **all** residues
of \(y\,dx\) vanish on **every** level. Even a nonzero polynomial
multiple in \(x\) of the time form cannot be generically exact.

## A separated rational weight

**Theorem PlaneSeparatedRationalWeights.**
Keep the notation of the
[mixed cyclic calculation](PLANE_MIXED_CYCLIC_PERIODS.md#combining-all-terms-of-one-character).
Thus \(K\) is a complex curve field, \(Z\in K\) nonconstant,
\(D=d/dZ,\ t=Z+U^k,\ k\ge2\). Suppose \(b\in K\) has a pole at a
point over a finite \(c\) such that \(c-Z\) is not a \(p\)-th power in
\(K\) for any prime \(p\mid k\). For instance, a simple point in the
same fibre suffices for the power condition. For \(L\in\mathbb C(U)\)
let
\[
           dt\wedge\eta=b L(U)\,dU\wedge dZ .
\]
Then \(\eta\) is rationally exact on the generic fibre if and only if
\[
     L(U)=U^{k-1}p(U^k),\qquad p\in\mathbb C[T],
     \qquad Z^j b\,dZ\text{ is exact in }K
                         \quad (0\le j\le\deg p).
\]
The moment list is empty for \(L=0\). In particular no nonzero rational
weight with order of growth strictly below \(k-1\) at infinity works.

At the specified point of pole order \(h>0\), let \(e\) be the order
of \(Z-c\). In a local parameter \(w\) with \(w^e=Z-c\), applying
\(D\) to a polar function increases its pole order by \(e\). Hence
\(b,Db,D^2b,\ldots\) are linearly independent over the constants, and
any nonzero finite constant combination still has a pole there.

At a pole \(U=u_0\ne0\) of order \(j\) in \(L\), the differential on
the generic curve is \(-bL(U)dU\). The points over \(u_0\) are
unramified for the \(U\)-projection, since \(Z=t-u_0^k\) is generic.
The residue is a constant combination of the first \(j\) functions
above evaluated at such a point of the base curve. Its coefficient of
\(D^{j-1}b\) is the highest polar coefficient of \(L\) times
\((-ku_0^{k-1})^{j-1}/(j-1)!\), nonzero. Evaluation at the generic
point embeds \(K\) in an algebraic extension of \(\mathbb C(t)\).
Thus this residue is nonzero. It remains to consider Laurent polynomials.

Project to cyclic characters. For the invariant part write
\(L_0=U^{k-1}\sum_i l_i U^{ki}\), allowing negative indices.
Downstairs the form is
\(\sum_i l_i (t-Z)^i b\,dZ/k\). Exactness upstairs implies exactness
downstairs by averaging a primitive. If \(-j<0\) is the smallest
index, the residue at \(Z=t\) again involves \(D^{j-1}b\) with
nonzero coefficient and only lower derivatives besides. It cannot
vanish. For polynomial indices exactness reduces to that of every
coefficient in \(t\), by the invariant calculation in the linked
proof. For \(p\ne0\), expansion of \(p(t-Z)\) gives a triangular
system spanning the listed moments since the leading coefficient
and the binomial coefficients are nonzero.

For a nontrivial character write the weight as
\(\sum_{i=I}^M l_i U^{a-1+ki}\) with \(1\le a<k\) and
\(l_I l_M\ne0\). Set \(\alpha=a/k,\ \lambda=M+\alpha\).
Here \(I,M\) can be negative. Integration by parts as in
PlaneMixedCyclicPeriod gives, modulo rational exact forms,
\[
   \eta_a\equiv\frac1k B U^{a-k+kM}dZ,\qquad
   B=\sum_{i=I}^M\frac{l_i\,D^{M-i}b}
                           {\prod_{j=i}^{M-1}(\alpha+j)} .
\]
There are no zero denominators. In particular \(B\) has a pole at
the chosen point. A primitive would require \(R\in K(t)\) with
\[
                         (t-Z)DR-\lambda R=B .
\]
The pole calculation in the linked proof holds unchanged for **every
nonintegral** \(\lambda\). Explicitly, a moving finite pole is impossible
by the highest pole term, including the multiplier \(j-\lambda\) at
\(t=Z\). A constant pole at \(t=c'\) requires a root of \(c'-Z\) of
degree the denominator of \(\lambda\). Thus \(c'\ne c\). Subtracting
the solutions obtained from \((c'-Z)^{-\lambda}/(t-c')\) and its
successive formal derivatives in \(c'\) removes those poles and changes
\(B\) only by functions regular above \(c\). Finally a polynomial in
\(t-Z\) for \(R\) requires the adjusted right side to be polynomial
in \(Z\), by the same terminating recurrence with factors
\(\lambda+i\ne0\). The pole of \(B\) forbids this. This eliminates
every nontrivial character and proves the criterion.

## Smooth plane fibres with zero action residues

**Theorem PlaneAllLevelResidueControl.**
Let \(q\ge3,\ m\ge2,\ N=mq\). Put
\[
 X=x^m,\quad w=1+X^{q-1}+X^q y,\qquad
           P=\frac{1-w^q}{qX^q}+\frac{w}{X}.
\]
This is a polynomial submersion with every fibre irreducible. On
the normalization of the completion of every level, all residues of
\(y\,dx\) vanish. Nevertheless for every nonzero \(g\in\mathbb C[x]\)
the time differential \(g(x)\omega\) is not rationally exact on the
generic level. In particular \(J(P,Q)=g(x)\) has no polynomial solution.
For \((q,m)\ne(3,2)\) the unweighted time differential is nonzero
holomorphic on **every** completed level.

These are the [higher-power examples](PLANE_PERIODS_UNDER_SUBSTITUTION.md#examples-in-every-higher-power).
For a direct verification, expansion cancels the simple pole in \(X\)
and gives \(P|_{x=0}=-y\) since \(q\ge3\). On \(x\ne0\) put \(u=w/X\).
Then
\[
  qP=x^{-N}-u^q+qu,\qquad y=x^{-m(q-1)}u-x^{-N}-x^{-m}.
\]
The derivative at fixed \(u\) is nonzero. On each level \(P=t_0\)
the polynomial \(h(u)=u^q-qu+qt_0\) has a simple root. Indeed its
critical points are simple with distinct values and at most one
double root can occur. Thus \(x^{-N}=h(u)\) is irreducible by
Eisenstein at a simple root with variable \(1/x\). The line \(x=0\)
adds one smooth point and no component.

A branch over finite nonzero \(x\) stays in the chart, since \(u\)
cannot have a pole there. At \(x=0\) all \(q\) roots of the equation
for \(w\) reduce to distinct \(q\)-th roots of unity. Each lifts to a
series in \(x^m\), so \(x\) is a local parameter and
\(y=(w-1-X^{q-1})/X^q\) has no \(x^{-1}\) term. At a pole of \(x\),
\(u\) stays finite and \(y=O(x^{-m})\), so \(y\,dx\) is regular.
This proves the assertion about all residues. In particular the
unweighted initial polynomial test of
[PlaneCriticalResidue](PLANE_CRITICAL_RESIDUE.md#the-weighted-equation)
cannot detect these examples, even after polynomial source changes.
Indeed that test uses only these residues. A change of polynomial
area coordinates changes the primitive by a nonzero constant factor
and an exact polynomial differential, by closedness on the plane.

In the coordinates \(U=1/x,\ u\) we have
\[
             qP=U^N+Z,\qquad Z=-u^q+qu,\qquad
             dx\wedge dy=-U^{m(q-1)-2}dU\wedge du .
\]
Take \(K=\mathbb C(u)\), \(b=1/Z'(u)\) and
\(L=-q U^{m(q-1)-2}g(1/U)\) for \(d(qP)\wedge g\omega\).
Every critical point of \(Z\) gives a pole of \(b\) above a value
with a simple point in the same fibre. The growth degree of \(L\)
is at most \(m(q-1)-2<N-1\). The preceding theorem applies.

Finally \(\omega=-x^{m+1}du/m\) on the levels. At \(x=0\) the pole
of \(u=w/x^m\) has order \(m\), giving regularity of the form.
At a root of \(h\) of multiplicity \(d=1,2\), the order of the form
is
\[
                 \frac{N-(m+1)d}{\gcd(N,d)}-1 .
\]
This follows by taking out the local unit in \(x^{-N}=h(u)\).
The numerator is positive except at \(d=2,\ (q,m)=(3,2)\), where the
form has simple poles. Elsewhere regularity follows on the affine
chart. A nonzero holomorphic differential on a complete curve has no
rational primitive. Thus even the simultaneous vanishing of the level
residues of \(y\,dx\) and of \(\omega\) does not suffice for exactness.
