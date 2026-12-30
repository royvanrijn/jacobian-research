# Algebraic primitives and triangular systems in the actual Gaussian image

Over a number field a regular Gaussian period cannot be transcendental
if its minimal differential system becomes triangular on a finite
algebraic cover. The key distinction is between one column of functions
and a fundamental matrix. To handle one column we first trivialize the
rank-one factors on a cover, then integrate its entries in order. The
arithmetic of the original moments rules out transcendental primitives
at each step.

Let \(K\) be a characteristic-zero field, \(D=d/dt\), and \(C\) a
nonsingular rational symmetric covariance. For a polynomial phase
\(P\in K[X_1,\ldots,X_n]\), use formal Wick expectation and put
\[
  \Phi_Q=\sum_{m\ge0}\mathbb E_C[QP^m]\,t^m/m!,
  \qquad V=\operatorname{span}_{K(t)}\{\Phi_Q:Q\in K[X]\}
  \subset K((t)).
\]
Here \(D\Phi_Q=\Phi_{PQ}\). A submodule means a \(D\)-stable vector
subspace of this actual image. Global regularity means regular singular
at every point of the projective line, including infinity.

**Theorem 1 (Algebraic derivatives).** For \(h\in V\) and \(j\ge1\),
if \(D^j h\) is algebraic over \(K(t)\), then
\[
                       h\in K(t,D^j h).
\]
Thus adjoining the primitive costs no further field extension. This
extends the [rational derivative case](GAUSSIAN_LOGARITHM_EXCLUSION_AND_RATIONAL_PRIMITIVES.md#4-every-actual-gaussian-rational-primitive-is-rational).

**Theorem 2 (Triangular systems).** Suppose \(K\) is a number field
and \(W\subset V\) is globally regular. If \(W\) has a full flag of
differential submodules after some finite algebraic extension of
\(K(t)\), every element of \(W\) is algebraic over \(K(t)\).
Over an arbitrary characteristic-zero field the same conclusion holds
if the graded lines of such a flag become trivial on a further finite
extension.

Both results use classical inputs. The general \(p\)-curvature assertion
in [Saha's survey, §9](https://drive.google.com/file/d/1nDNHbssd7UH2sUpFBiCtylaklH9fvTDu/view)
is needed only for the separate conditional test at the end.

## Arithmetic of one branch

The coefficient property used here is that all coefficients of a Laurent
series belong to one finitely generated \(\mathbb Z\)-subalgebra of its
coefficient field. Over number fields this is \(S\)-integrality for some
finite \(S\). Rational time factors preserve it after adjoining their
coefficients and the inverse of the leading nonzero denominator
coefficient at zero.

For every nonzero globally regular submodule the
[regular-core theorem, §4](GAUSSIAN_G_FUNCTIONS_AND_GLOBAL_REGULAR_CORE.md)
forces the selected critical action \(\psi\) to vanish. Consequently
[critical normalization, §2](CRITICAL_NORMALIZATION_AND_RANK_ONE_ARITHMETIC.md)
gives the coefficient property for every finite list in \(V\).
If factoring the covariance requires a finite extension, take a basis
of that extension over \(K\) beginning with one. Adjoin the coordinates
of the finitely many ring generators and the basis multiplication
constants to \(\mathbb Z\). First coordinates then put the original
coefficients in a finitely generated subring of \(K\).
Over a number field one can multiply a basis of \(W\) by a common
power of \(t\) to get strict G-functions by
[§§1 and 5 of the regular-core theorem](GAUSSIAN_G_FUNCTIONS_AND_GLOBAL_REGULAR_CORE.md#5-exact-regular-core-description-over-number-fields).
No condition on convergence of the other markers is needed here.

**Lemma (Primitive on the selected curve).** If \(f\in K((u))\) has
the coefficient property and \(a=df/du\) is algebraic over \(K(u)\),
then \(f\in K(u,a)\).

Use [André, §§3.1–3.2, Corollary 4.3.4 and §7.1.3](https://doi.org/10.1515/9783110198133.1.55)
(pp. 64–65, 68 and 82). An extension of two trivial connections on a
smooth geometrically connected variety in characteristic zero becomes
trivial on a finite étale cover if its \(p\)-curvatures vanish on all
closed fibres of a finitely generated model after localization.
For the number-field differential formulation see also Proposition 6.2.1.
This is the classical additive case.

Indeed \(K\) is relatively algebraically closed in \(K((u))\) by
differentiation. Thus \(K(u,a)\) is a regular function field, with an
absolutely irreducible plane equation for \(a\). On a smooth affine open
where \(u\) is étale and \(a\) regular take the extension of trivial
lines given by \(y_1'=a y_2,\ y_2'=0\). Spread the equation and this
open over a finite enlargement of the coefficient ring of \(f\).
Preserve the degrees, separability in the second variable and absolute
irreducibility. For the last condition homogenize to fixed total degree
and avoid the closed images of the projective multiplication maps for
all proper degree splits. As in the
[branch reduction argument](CRITICAL_NORMALIZATION_AND_RANK_ONE_ARITHMETIC.md#3-a-reduction-lemma-forcing-the-critical-action-to-be-rational),
the reduced equation at **each** remaining closed point \(v\) gives a
field embedding into \(\kappa(v)((u))\) via the reduced series for \(a\).

In characteristic \(p\), \(\partial=d/du\) satisfies \(\partial^p=0\)
in that Laurent field. Thus \(\partial^{p-1}\bar a=0\) in the reduced
function field. This is the only possible off-diagonal curvature entry
up to sign, as is seen by differentiating \(y_1'=a y_2\) another
\(p-1\) times. The diagonal entries vanish because the graded lines are trivial.
Since \(\partial\) generates the tangent line, curvature
vanishes on the open. André's theorem supplies a primitive on a finite
cover by taking a horizontal vector with second coordinate one. The
normalized field trace gives a primitive in \(K(u,a)\), because trace
commutes with derivation in characteristic zero. The difference from
\(f\) is constant in \(K((u))\), proving the lemma.

## Proof of Theorem 1 and an elliptic example

Put \(E=K(t,D^j h)\). The span of derivatives of orders at least \(j\)
lies in the differential field \(E\). As a differential module \(E\)
becomes trivial over a finite normal closure by the separable splitting
into its embeddings. Its differential subspaces are then constant
subspaces, as one sees by differentiating a row-reduced basis. Adjoining
the lower derivatives in descending order adds at most one trivial line
at each step. The resulting cyclic module is regular. Explicitly, on
the cover its strictly triangular system has a lattice stable under the
local Euler derivative. Scale successive basis elements by sufficiently
large powers of a uniformizer to clear poles in the preceding rows.
Intersect with the module downstairs to descend the lattice, since the
downstairs Euler derivative lifts to a unit times the upstairs one at
each ramified place. This applies at infinity as well.

For \(h\ne0\) we now have the coefficient property. Apply the lemma to
\(D^{j-1}h\), then to each preceding derivative, all in \(V\). Each
field obtained is contained in \(E\). The zero case is immediate.

For example, the standard Gaussian phase
\(P=(X_1^2+2X_2^2+3X_3^2)/2\) has unit
\[
           g(t)=((1-t)(1-2t)(1-3t))^{-1/2}
\]
by the three binomial expansions of the even Wick moments. Yet **no**
polynomial Gaussian phase as above realizes a primitive of \(g\) in its
actual image. Such a primitive would lie on \(y^2=(1-t)(1-2t)(1-3t)\).
There \(dt/y\) is nonzero and regular, using \(y\) as parameter at the
three simple roots and orders \(-2,-3\) for \(t,y\) at infinity.
A rational primitive on this smooth projective curve could have no pole
and would therefore be constant.

## Proof of Theorem 2

We first treat the number-field case. Let \(Y\) be a column consisting
of a basis of \(W\ne0\), scaled as above, and \(Y'=G Y\).
The entries remain independent over \(\overline{\mathbb Q}(t)\).
To see this, clear denominators and expand the finitely many coefficients in a
constant-field basis over \(K\). Put
\[
  G_0=I,\qquad G_{n+1}=G_n'+G_nG,\qquad H_n=q^nG_n
\]
with \(q\) a common polynomial denominator for \(G\). Use
[Chudnovsky in Lepetit, Definition 13 and Theorem 14](https://arxiv.org/pdf/2109.10239v1)
(pp. 27–28, proof §2.2.2). For this independent column of strict
G-functions the coefficients of all \(H_n/n!\), \(n\le N\), have a
common integer denominator \(d_N\le C_0^{N+1}\). Multiplying a minimal
denominator \(q\) by a fixed scalar to clear its coefficients changes
the bound by at most another exponential factor.

Let \(S\) consist of the finitely many bad rational primes and every \(p\)
at which \(G_p\) is nonnilpotent at **some** place over \(p\). Then
\[
                         \sum_{p\in S}\frac{\log p}{p}<\infty .
\]
This distinction from mere density zero matters. Compare the proof
of Lepetit's Proposition 27, p. 54. Directly, the row operator
\(R(b)=b'+bG\) has \(R^p\) linear over the reduced rational function
field by Leibniz and \(D^p=0\). Its matrix on rows is \(G_p\), hence
\(G_{mp}=G_p^m\) after reduction. For each such good \(p\le N\) with
a nonnilpotent reduction, take \(m=\lfloor N/p\rfloor\). Some coefficient
of \(H_{mp}\) is a unit at that place. Thus \(p^m\mid d_N\), since
\(v_p((mp)!)\ge m\). Summing and using \(m\ge N/(2p)\) gives the bound.

Realize the given algebraic extension on a smooth curve over a finite
extension of constants. Shrink to a nonempty open étale over the
\(t\)-line, with the triangularizing basis and its inverse regular.
These data and the flag spread over a localization of the integers
of the constant field. Outside finitely many additional primes
\(D^p=0\) still holds on the separable cover, so \(R^p\) base changes
and preserves the flag. Enlarge \(S\) by these finitely many primes. At every place over \(p\notin S\) it induces
a nilpotent operator on each line, necessarily zero. A rank-one
equation \(z'=b z\) gives the flat multiplicative bundle of nonzero
solutions. In direction \(D\) its horizontal lift acts on the fibre
coordinate by \(z\mapsto bz\), so the vanishing just proved is exactly
zero curvature of that bundle.

Apply [Bost, Theorem 2.9 and §3.4](https://numdam.org/item/10.1007/s10240-001-8191-3.pdf)
(pp. 178, 189, after (3.4)). The group \(\mathbb G_m\) is solvable,
the base is smooth and connected over a number field, and §3.4 permits
the displayed summable set of omitted rational primes. The diagonal
systems become trivial on a common finite cover, taking a component of
the fibre product. This is where the arithmetic bound on \(S\) is used.

We now have the hypothesis of the arbitrary-field case. Choose a place
over \(t=0\) on the final curve. After finite constant extension its
completed field has a parameter \(u\) with \(t=u^e\) by extracting an
\(e\)-th root of the unit in the uniformizer expansion. In this branch
all algebraic gauge entries and their inverses have the coefficient
property. Indeed, after clearing Laurent poles in an algebraic series
\(b\), choose a polynomial equation \(F(u,b)=0\) with
\(s=\operatorname{ord}_u F_b(u,b)<\infty\). Write \(b=b_{<N}+u^N c\)
with \(N>s\). Dividing the substituted equation by \(u^{N+s}\) gives
a polynomial equation for \(c\) with derivative a unit at zero.
Its coefficient recursion inverts just that leading derivative.

The transformed actual column \(Z\) therefore has the coefficient
property, and in a suitable ordering \(dZ_i/du\) is an algebraic
linear combination of earlier entries. Starting with constants,
the primitive lemma proves every entry algebraic. Invert the gauge
and use transitivity of algebraicity over \(K(t)\). This argument
never requires that evaluating the functions on a cover preserve
their linear independence.

**Corollary (Rank two).** For a globally regular \(W\) of dimension
two over \(K(t)\), with \(K\) a number field, any basis \(f,g\) consists
either of two algebraic functions or of two algebraically independent
functions over \(K(t)\).

Indeed if the transcendence degree is one, the kernel of evaluation at
\((f,g)\) in \(K(t)[X,Y]\) is a height-one prime generated by \(P_0\).
Extend the derivation to the variables by the linear system of the
basis. It preserves the kernel and total degree filtration, so
\(DP_0=bP_0\) with \(b\in K(t)\). The highest homogeneous part obeys
the same equation. Split that binary form into linear factors over a
finite extension. For every distinct factor \(L\) of multiplicity
\(m>0\), logarithmic differentiation shows \(L\mid DL\): the term
\(m\,DL/L\) is the only possible pole along \(L=0\). The corresponding
line in the abstract module is stable. Theorem 2 now contradicts
transcendence degree one.

## Partial solution matrices and the remaining case

**Proposition (Curvature rank test).** For a number-field system
\(Y'=GY\) of rank \(r\), suppose \(k\) Laurent solution columns with
the coefficient property form a matrix of rank \(k\) over \(K((t))\).
At every sufficiently large rational prime and every place above it,
\(\operatorname{rank}G_p\le r-k\). If the system preserves a rational
nondegenerate symmetric pairing, the rank is even. In particular
\(k=r-1\) then suffices for zero curvature.

A nonzero coefficient of one nonzero minor survives outside finitely
many primes. The reduced columns lie in the kernel of \(G_p\) by
\(D^p=0\). This gives the bound and recovers the full-basis argument
of [André, Proposition 5.3.3](https://doi.org/10.1515/9783110198133.1.55).
For a pairing matrix \(B=B^t\) with \(B'+G^tB+BG=0\), use formal
indeterminates \(v,w\) with \(v'=Gv,\ w'=Gw\). Applying \(D^p\) to
\(v^tBw\) gives \(G_p^t B+B G_p=0\). Thus \(B G_p\) is alternating
in odd characteristic and has even rank. The symmetry assumption is
essential. For \(G=A/(1-t)\) with \(A\) the elementary matrix
\(E_{12}\) of size two, the first coordinate vector is a constant
solution but \(G_p=(p-1)!A/(1-t)^p\) has rank one at every prime.

**Conditional consequence.** Assume only the number-field formal
solution [clause of the GLn challenge](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L35722-L35747)
at revision `9924a353b78b`. In either zero-curvature case above, every
formal Laurent solution over \(K\) is algebraic. For a given solution
multiply by \(t^m\) to remove its pole, replacing \(G\) by \(G+mI/t\).
This rational gauge conjugates \(R^p\) after reduction. Clear denominators
to write the new system as \(qY'=AY\) with integral polynomial data.
Vanishing over every residue field above each large unramified \(p\)
gives coefficientwise divisibility of \(H_p\) by \(p\), since the
prime ideals above \(p\) are distinct factors of \((p)\). The clause
allows the center zero even when \(q(0)=0\). Divide back by \(t^m\).
This application has no local Lean replay or full dependency audit.

For a proposed transcendental Gaussian example over a number field,
first isolate its minimal cyclic system and test for a flag after
finite pullback. If this fails, seek additional solutions of **that
same system** with a surviving minor. The entries of one column may
be independent functions while giving only \(k=1\). The unrestricted
higher-rank realization question remains open.
