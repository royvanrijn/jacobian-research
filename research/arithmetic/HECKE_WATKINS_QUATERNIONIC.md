# Watkins divisibility for cyclic cubic two-division

**Theorem (Cyclic cubic bound).**

Let \(E/\mathbf Q\) have cyclic cubic two-division field, \(m_E\)
its least modular degree, \(s(E)=\dim_{\mathbf F_2}\operatorname{Sel}_2(E)\)
and \(\ell\) the number of primes ramified in that field. With the
modularity and deformation inputs below,
\[
                 v_2(m_E)\ge s(E)+\ell-1\ge\operatorname{rank}E(\mathbf Q).
\]
In the remaining split cases \(e=8,\ n_2=5,6\) we obtain
\[
             v_2(m_E)\ge d+u-2\ge s(E)+u-1,                    \tag{Q}
\]
where \(u\) counts all odd additive primes and \(d\) is the
dimension of the unrestricted cohomology used in
[(J)](HECKE_WATKINS_WILD_TWO.md#cyclic-cubic-image).

We need a volume divisible by four. The ramified self-twist
makes a trace count twice. Its quotient has generically reduced
special fibre. There a single dependence among the four
differentials will give the other factor of two.

Which four coordinates should we use? If the off-diagonal entries
see all four tangent directions, they suffice. Otherwise we must
detect a scalar direction. We will show that inertia already sees
it, and use just the trace of \(BC\). The same coordinates work on both components.
Where Frobenius has distinct roots, we can move it while
fixing inertia. On the cone all three matrices commute.
There we use the fact that their common orbit contracts
to the identity.

This is an internal argument. It uses the same FM preprint,
local Langlands, Hecke and differential comparisons as (J), and
uses the fixed-determinant calculation below. Independent review of these inputs and
of the argument is outstanding.

There are two different quadratic operations. The **ramified
self-twist** within one Weil extension gives a free quadratic
algebra. Passing to its base removes the generic doubling of the
special fibre. There one can divide a suitable volume form by 2.
Returning through the quadratic algebra gives a second division.
The **unramified twist** changes the Weil extension. Its sign
variable contributes a third power in the global determinant and
accounts for the sign of each Whittaker coefficient.

In particular the two extensions do not give a new characteristic-zero
tangent. We construct a primitive fourth vector at one sign by
splitting off three conjugations, and work with both possible ranks
of its plane projection. This avoids having to identify the precise
Kummer intersection or a canonical matrix lattice over the trace base.

## Finding the ramified self-twist

**Lemma (Quaternionic self-twist).**

On the auxiliary Tate module of an elliptic curve over \(\mathbf Q_2\) with inertia of
order eight, the character of (Tw) fixes each Weil extension
with the given determinant. Its square class is a ramified
unit. At split two-division it is the derivative class at
the isolated root.

For a curve over \(\mathbf Q\) the [monodromy comparison](HECKE_WATKINS_ADDITIVE.md#monodromy-in-the-retained-charts)
identifies the three-adic and dyadic Weil representations at 2
after the same dualization. Inertia is irreducible, so a power of
Frobenius centralizing it is scalar. The comparison therefore
identifies the entire Weil extension. Only the resulting self-twist
character is used in the dyadic deformation ring.

For \(e=8\), the four lines of \(E[3]\) give a twist
fixing each Weil extension separately. On the three-adic Tate
module, reduction is faithful on the inertia image of order
eight since the kernel is pro-three. On the four lines
\(\mathrm{PGL}_2(\mathbf F_3)=S_4\), with sign given by determinant.
Inertia has determinant one and contains \(-I\), the only
involution in \(\mathrm{SL}_2\). Its projective image is
therefore the four-group of double transpositions. A Frobenius
lift is odd, so it fixes just one of these three involutions
under conjugation. Call it \(u\). Inertia fixes it too.
The two lifts in the inertia image differ by sign, so either
lift \(U\) satisfies for every Weil element \(g\)
\[
               gUg^{-1}=\eta(g)U,\qquad \eta(g)\in\{\pm1\}.
\]
Thus \(U\) intertwines the twist by \(\eta\). Dualizing
preserves the identity since \(\eta^2=1\), as does passage
to the other extension by unramified twist.

The orbits of \(u\) form two pairs. Write \(\delta\) for the
sign of the action on the two pairs. Then
\(\eta=\delta\,\mathrm{sgn}\). Indeed in the centralizer of
\(u\) in \(S_4\), of order eight, the elements commuting with
the lift modulo three come from \(\mathbf F_9^\times\), since the
lift squares to \(-I\). Projectively these form a cyclic group
of order four. A generator is odd and swaps the pairs.
The other two double transpositions are even and swap them.
This proves the identity and shows that \(\eta\) is ramified.

Write \(y^2=x^3+Ax+B_0\) and let \(p,q\) be the products
of the abscissae in the two pairs. The sum \(p+q\) belongs
to the ground field since the partition is stable. For
Serre's resolvent [p. 305](sources/serre-1972-galois-torsion.pdf#page=48), factor the three-division
quartic by these pairs. The tangent condition \(x(2P)=x(P)\)
gives
\[
  3(X^2-tX+p)(X^2+tX+q)
      =3X^4+6AX^2+12B_0 X-A^2 .
\]
Put \(d=2A-3(p+q)\). Comparing coefficients gives
\[
  d+4A=-3t^2,\qquad 9(p-q)^2=d^2-4Ad+16A^2 .
\]
Multiplying and using \(t(p-q)=4B_0\) gives
\(d^3=-64A^3-432B_0^2=\Delta\).
After removing the common power of two from \(d,4A\),
the quadratic form is odd. Thus \(p-q\ne0\) and detects \(\delta\). The permutation sign cuts out
\(\mathbf Q_2(\sqrt{-3})\) by the Weil pairing. Thus \(\eta\) has square class
\[
             -3(d^2-4Ad+16A^2).                                  \tag{Tw}
\]
It is a ramified unit class, either \(-1\) or \(-5\), since
5 gives the unramified quadratic extension.

Use the ramified self-twist \(\eta\) of (Tw). In the split
case it is exactly the third square class \(z\) in (L).
Indeed at depth one we may take the cubic
\((x+a)(x^2-1)\) with \(a\) even. Quadratic twists preserve
the projective action and the derivative classes. Now
\(z=a^2-1,\ A=-1-a^2/3,\ \Delta=64z^2\), so
\(d/4\equiv1\bmod8\). Dividing (Tw) by 16 gives \(7\) or
\(3\) modulo eight according as \(a^2\equiv0\) or \(4\),
exactly \(z\). At quadratic residue we use only that the
class is \(-1\) or \(-5\).

This computes the character without assuming an inducing field.
Compare [Dembélé–Freitas–Voight, Proposition 6.5.1](https://jvoight.github.io/articles/inertial-types-042325.pdf#page=27),
which starts with induction from a field of conductor exponent two.

## The framed ring and the two special-fibre components

Use the notation of the [wild calculation](HECKE_WATKINS_WILD_TWO.md).
Take trivial local residue, fixed cyclotomic determinant and weights
\(0,1\). Untwist exponent six locally to five throughout the local
proof. This preserves the framed problem up to isomorphism, the
saturated tangent in cocycle coordinates, and the conjugation action.
Use the ramified self-twist \(\eta\) of (Tw) above.

Let \(R\) be the reduced flat framed closure for the extension
of the elliptic point over a finite **unramified** coefficient DVR
\(O\) with residue field \(k\) containing \(\mathbf F_4\).
The sign is defined over the ground field since the elliptic packet
is rational. Use [Kisin, Corollary 2.7.7 and Theorem 3.3.8](https://doi.org/10.1090/S0894-0347-07-00576-0)
as in the [trace disk argument](HECKE_WATKINS_TAME_TWO.md#from-the-compact-modules-to-trace-disks).
The generic ring is smooth of relative dimension four in the
completed deformation sense. The determinant accounts for one
unramified parameter, split off locally by its square root.
Specifying the extension selects open and closed generic components.
In the [strict comparison](HECKE_WATKINS_STRICT.md#a-strict-comparison-using-a-canonical-class)
we give the trace argument. On the period module, one geometric
Frobenius lift has nonzero trace \(t_E\) at the elliptic point since
the inertia matrices span the matrix algebra. Its trace \(t\)
over the generic ring satisfies \(t^2=t_E^2\) and the two
idempotents are \((1\pm t/t_E)/2\). This only uses the ring after
inverting 2.

### Cycle comparison

Use (Pair) in [Appendix A](../../unpublished/watkins/watkins.pdf#page=122).
The whole exponent-five cycle is twice the whole exponent-three
cycle. At each exponent the two signs specialize identically
by unramified twisting. Cancelling two gives length two on
each component for the chosen sign. The following two other
derivations are conditional on the [stronger inputs](../../unpublished/watkins/README.md#why-the-old-multiplicity-input-is-dispensable).

The [numerical calculation](HECKE_WATKINS_STRICT.md#numerical-calculation)
gives the needed comparison directly. Use [Emerton–Gee, (8.3.4) and §8.5](https://www.math.uchicago.edu/~emerton/pdffiles/moduli.pdf#page=216).
The support is confined to the two reduced components at three.
Their weights under the determinant cover are eight and six.
The two signs cancel the degree of the cover. At five the
compact class doubles, so the two one-sign lengths satisfy
\(8r+6s=2(8+6)\), forcing \(r=s=2\).

Alternatively apply the [fixed-determinant cycle calculation](HECKE_WATKINS_STRICT.md#the-geometric-comparison)
at the trivial representation. It uses [Emerton–Gee, (8.3.2) and §8.5](https://www.math.uchicago.edu/~emerton/pdffiles/moduli.pdf#page=218)
with [Tung v3](sources/tung-1908.06174v3.pdf) for the last numerical
cases. The common quadratic cover preserves all linear relations
among compact classes. Here the multiplicities at exponent five
are twice those at exponent three.

Indeed both exponents are twist minimal by the nonintegral single
upper break \(n/2-1\), since a character has integral break.
With \(I=K_0(2),\ K=\mathrm{GL}_2(\mathbf Z_2)\) and \(H\) the
edge normalizer including the centre, compactly induce from \(H\)
and use the restriction of the inducing representation to \(I\)
induced up to \(K\). Use [the vertex and edge argument](HECKE_WATKINS_STRICT.md#the-compact-type-on-the-tree)
to identify the compact type and
[Loeffler–Weinstein, Theorem 3.3, Proposition 3.4, Theorems 3.5–6 and proof on p. 8](https://math.stanford.edu/~conrad/JLseminar/refs/LW.pdf#page=8)
for the inducing representation.

For \(n=2m-1\) the inducing space has the upper unipotent characters
of conductor \(2^{m-1}\) once each, hence dimensions one and two
respectively. Equivalently, inducing its restriction from \(ZI\)
back to \(H\) gives the two extensions, so by reciprocity the
induced compact type detects just these two packets with multiplicity
one at fixed central character. Unramified twisting removes the
central uniformizer restriction. The pro-2 group \(I\) has only
trivial simple reductions. Induction therefore gives one and two
copies of the permutation representation on three letters in the
Grothendieck group. Enlarging coefficients to split types does not
change the comparison, using the residue fibre over a uniformizer.

The two signs have identical reductions as framed quotients by
unramified twisting. Their cycles add in the inertial closure:
the injection into the product has cokernel killed by a power of
2, whose kernel and cokernel under multiplication by 2 have equal
length at the generic vertical points. Thus with \(R_3\) the
single-sign ring [(R)](HECKE_WATKINS_WILD_TWO.md#the-framed-closure-and-its-top-tor-index),
\[
                         Z(R/2)=2 Z(R_3/2).                     \tag{1}
\]
The support of \(R_3/2\) has two parts, each generically reduced.

* Where the Frobenius trace is nonzero, \(q\) is invertible.
  Diagonalize \(X\) after separable extension in (R). Its roots
  are distinct since \(r\bmod2=S\). The trace equations make
  \(Y\) off-diagonal and its entries have product zero. The
  nonzero \(Y\) locus is dense there, with the two choices of
  axis interchanged as necessary. The equations have full rank
  there. The pseudo is an unramified pair, and inertia acts by
  upper unipotents in a common ordering, by the
  [special-fibre argument](HECKE_WATKINS_WILD_TWO.md#the-global-bound-at-split-exceptional-two).
  Inertia is generically nontrivial since otherwise the matrices
  would be generated by Frobenius alone, giving dimension at most three.
* At zero Frobenius trace the four-dimensional part is the
  common nilpotent cone \(D_3\), reduced at its generic point by
  [(V)](HECKE_WATKINS_WILD_TWO.md#flatness-and-the-special-fibre)
  on the nonzero \(Z\) locus. Intrinsically, on three minimal
  pro-2 generators the matrices are \(1+b_iN\) for one nonzero
  square-zero matrix \(N\). Indeed the trace test forces this,
  and the full locus is irreducible of dimension four by the
  parametrization of \(D_3\). Consequently all three amplitudes
  are generically independent once the nilpotent line is normalized.

The rings have pure special fibres in the sense of minimal primes
by flatness, generic equidimensionality and catenarity. No assertion
about embedded primes is needed.

## Three generators

Choose \(B,C,F\) over \(-1,5,2\) in arithmetic reciprocity, also
writing the same letters for their matrices. Thus
\[
  \det B=-1,\quad \det C\equiv1\bmod4,\quad\det F=1,\qquad
                  \eta(B)=-1,\quad\eta(C)=1 .
\]
Here \(B,C\) lie in inertia. The three elements generate
the maximal pro-two quotient by Kummer theory and the
Frattini quotient, for any such lifts. Indeed they are
dual to the square classes \(-1,2,5\) by the Hilbert symbol.
In these coordinates the cup product of two continuous additive
characters is
\[
             \langle b,v\rangle
                =b_Bv_B+b_Cv_F+b_Fv_C .                         \tag{2}
\]
Indeed \((-1,-1)_2=(2,5)_2=-1\) and all the other
unordered pairs give \(1\). We write the invariant additively
and extend scalars to \(k\).

## The integral self-twist quotient

Write \(\epsilon(g)=(1-\eta(g))/2\), \(x=B_{11}\) in the global
slicing basis of (J), and \(P=R^{\eta}\) for the fixed subring
under twisting. The notation denotes invariance under the
involution, with no division by two understood. We have
\[
                 R=P\oplus xP=P[X]/(X^2-x^2).                    \tag{3}
\]
Indeed \(x\) is an odd unit for the involution. Use as even
generators the entries of \(g/x^{\epsilon(g)}\) on the three
generators and \(x^2\). The closed subalgebra they generate is a
complete Noetherian quotient of a power series ring, and adjoining
\(x\) as in (3) surjects by completeness. Independence follows
by applying the involution and using torsion freeness. This
also identifies the fixed subring. Everything respects diagonal
conjugation weights.

For evenness alone this argument works also at quadratic
residue at five. Use an upper triangular residual frame so
\(B_{11}\) remains a unit. At each generic point of \(P/2\)
the residue field is the same
as that upstairs. The possible extension is purely inseparable
of degree at most two. On the common nilpotent cone \(C-I\)
recovers the common line. On the distinct locus the common line
is a Frobenius eigenline, hence separable over the lower field
(use the normalized Frobenius). It is defined upstairs by the
nontrivial inertia, so descends. Trivial inertia would leave
only Frobenius, giving dimension at most three. Knowing the
line recovers \(x\) since \(B\) acts by 1 there.
Over each lower prime the quadratic equation is purely
inseparable, so there is just one upper prime. Localizing gives
a free rank-two extension of Artin rings. With identical residue
fields the upper length is twice the lower length.

Return to split residue. The upper length is two by (1).
Thus every generic point of \(P/2\) has length **one**.
The vertical height-one rings of \(P\) are DVRs with uniformizer 2.

### Which generator detects a scalar tangent?

Consider an integral fixed-determinant tangent at \(\rho_E\).
Since the residual representation is trivial, a scalar reduction
has the form \(v(g)I\) for an additive character \(v\) with values
in \(k\). We claim
\[
           v(B)=0,\qquad v(F)=b_F v(C)=c_F v(C).                 \tag{4}
\]
Here we temporarily use the binary root axes of [(L)](HECKE_WATKINS_WILD_TWO.md#the-order-and-the-three-conjugation-directions). Write
\(D_g=(\rho_E(g)-I)/2\) and reduce its entries to \(k\). The upper and
lower off-diagonals \(b_g,c_g\) and
\(t_g=\operatorname{tr}(D_g)\bmod 2\) are additive, since
\(D_{gh}=D_g+D_h+2D_gD_h\). The determinant gives
\((t_B,t_C,t_F)=(1,0,0)\), and \(b_C=c_C=1\) since the first
two classes in (L) have odd valuation at depth one.

Write the trace-zero cocycle of the lift as
\[
 Z_g=d\rho(g)\rho_E(g)^{-1}=s_g I+2Y_g,\qquad
 s_g=(Z_g)_{11},\quad \operatorname{tr}Y_g=-s_g .
\]
Expanding the adjoint action gives
\[
 Z_{gh}\equiv Z_g+Z_h+4(D_gY_h-Y_hD_g)\pmod8 .
\]
In particular \(s\bmod4\) is additive. Since \(B\) has order two
in the abelianization, \(v(B)=0\).

For the upper entry use \(M=(O/4)(1)\). Indeed
\(\chi_{\rm cyc}(g)=1+2t_g\bmod4\). Writing
\(y_g=(Y_g)_{12}\bmod4\) gives
\[
         y_{gh}=y_g+\chi_{\rm cyc}(g)y_h+2b_gv(h).
\]
Here doubling identifies \(k\) with \(2M\), using any lift.
By Kummer theory \(\bar y\) lifts to a cocycle \(u\) in
\(M\). In each coefficient coordinate the map on classes
is passage from fourth-power to square classes, and the
residual action is trivial. Write \(y=u+2w\). Cancelling
\(u\) gives
\(w_{gh}=w_g+w_h+b_gv(h)\), so \(b\cup v=0\).
The lower entry gives \(c\cup v=0\) in the same way.
Now (2) gives (4).

Thus every nonzero scalar reduction has \(v(C)\ne0\).
If the self-twist has class \(-5\), then \(z=3\) and the first two
have product 5, so \(b_F+c_F=1\) and there is no such direction.
The argument applies to the saturated lattice since its elements
are integral tangents satisfying the cocycle and determinant
identities. Scalar reduction is independent of the frame.

### The half-trace on the cone

Return to the slicing basis and put
\[
 T=\operatorname{tr}(BC)/x\in P,\qquad
 \alpha=\operatorname{tr}(BC)/2=x(T/2)\in R[1/2].
\]
Here \(\eta(BC)=-1\). Both inertia matrices are unipotent
on a common line on both parts of the reduced fibre. Thus
\(T\) vanishes in each vertical residue field of \(P\).

Lift parameters modulo two to give a finite map
\(A=O[[t_1,\ldots,t_4]]\to P\). Since \(P\) is reduced and
each component dominates by dimension, \(P_*=P\otimes_A A_{(2)}\)
is free over the DVR. By (3) its reduction is a product of
the vertical residue fields. Thus \(T/2\in P_*\). Its characteristic
polynomial has coefficients in \(A_{(2)}\) by freeness and in
\(A[1/2]\) by normality and integrality there. Their intersection
is \(A\). Thus \(\alpha\) is integral over \(R\), without assuming
\(T/2\in P\).

At the generic point of the common cone write \(K\) for the
common residue field in (3), \(r=\overline{T/2}\),
\(x_0=\bar x\) and \(H=x_0r\). We claim
\[
                         H\in k.                                 \tag{5}
\]

Parametrize the cone with a scale variable \(z\),
\[
 B=I+zbN_l,\quad C=I+zcN_l,\quad F=I+zfN_l,\quad
 N_l=g_l E_{12}g_l^{-1},\quad
 g_l=\begin{pmatrix}1&0\\l&1\end{pmatrix}.
\]
This embeds the completed cone ring in \(L[[z]]\) for
\(L=k(l,b,c,f)\) by dominance and separation of homogeneous
degrees in \(z\). By integrality \(H\in L[[z]]\).

Clear denominators in \(u\alpha=v\) with \(u,v\in R\) and
\(u\) nonzero on the cone, using \(T/2\in P_*\). Formal
conjugation near the identity acts on \(R\) by density of
coefficient points. It preserves this equality with the same
\(\alpha\) since \(2\alpha\) is a trace and 2 is regular.
Reduce coefficientwise at the generic point. The conjugated
denominator is a unit there by its constant term, so the ratio
remains \(H\). Now \(g_l\operatorname{diag}(1+U,1)g_l^{-1}\)
scales \(z\) by \(1+U\). Thus \(H\) is constant in \(z\)
since \((1+U)^j\ne1\) for \(j>0\). At \(z=0\) its monic
equation specializes over \(k\), so this element of \(L\)
belongs to \(k\), proving (5).

Thus \(dH=0\) in \(K\) itself. For \(w=\overline{B_{12}/x}\) we have
\[
 x_0^{-1}=1+lw,\qquad l=\frac{\bar C_{21}}{\bar C_{11}-1}.
\]
Indeed \(x_0=1+zbl\) and \(z,c,l\) are nonzero.
Thus \(r=H(1+lw)\) gives
\[
        dr\wedge dw\wedge d\bar C_{21}\wedge d\bar C_{11}=0
                          \quad\text{in }\Omega^4_{K/k}.          \tag{6}
\]
This computation uses the parametrization only for identities
of field elements. No separability of its field extension is
needed.

## The fourth direction and a weight-zero form

**Proposition (Quaternionic volume form).**

At the split elliptic section there is an integral canonical class
of conjugation weight zero evaluating on the saturated four-space
with valuation \(-2\). The two-sign marked problem has such a
class with valuation \(-3\).

*Proof.* Write \(\mathcal T\) for the lattice cut out on the
ambient integral tangent by the generic tangent equations of
\(R\). It is free of rank four by generic smoothness and saturated
by construction. We use nine variables, three entries of each
generator with the remaining diagonal entry solved by determinant.
The three weights on each are \(0,1,-1\). There are three integral
vectors
\[
           g\longmapsto [X,(\rho_E(g)-I)/2],\qquad
                   X=E_{11},E_{12},E_{21},
\]
independent modulo two by [(F)](HECKE_WATKINS_WILD_TWO.md#the-order-and-the-three-conjugation-directions).
A unit minor splits off their span. We never need to compute
the fourth vector.

Put \(W=\mathcal T/2\) and project by \(p\) to all the
off-diagonals. In the slicing basis coefficient conjugation
interchanges the two lists up to units on \(W\), since the
elliptic representation and its sign descend and the axes are
conjugate. On matrix variations
at the identity, normalizing \(g\) by \(x^{\epsilon(g)}\)
does not change the off-diagonal entries.

**Both divisions in one trace.** Suppose
\(\Omega=du_1\wedge\cdots\wedge du_4\) with \(u_i\in P[1/2]\)
regular at all vertical height-one primes of \(P\). We claim
\[
 \bigwedge_i d\bar u_i=0\ \text{at every vertical generic point}
                   \quad\Longrightarrow\quad
                    \Omega/4\in\omega_R.                         \tag{7}
\]
We pull the form back to \(R[1/2]\). The \(t_i\) only test
integrality, so we need no independence on \(W\).

Choose the \(t_i\) with \(d\bar t_i\) a basis in every such
field. Indeed start with parameters \(z_i\) modulo two and power
series generators \(y_j\) in the maximal ideal of \(P\). Take
\(t_i=z_i^2+\sum_j z_1^{2n_{ij}}y_j\) with \(n_{ij}>0\).
They generate the ideal of the four squares by Nakayama.
Grouping over squares shows that \(d\bar y_j\) span. The
dimension is four since finite extension from
\(\operatorname{Frac}k[[\bar z_1,\ldots,\bar z_4]]\) preserves
the degree over squares. Thus each differential determinant is
a nonzero polynomial in the coefficients. The powers of
\(\bar z_1^2\) form a common infinite set, so we can avoid all
zeros at once.

Hence \(P_*/2\) is finite separable over \(\operatorname{Frac}(A/2)\).
Lift a primitive element of this product over an infinite field.
Its powers lift a basis and the derivative of its characteristic polynomial is a unit.
Thus \(P_*\) is étale and the coordinate derivations extend,
reducing to the dual basis. They respect formal differentiation
since one denominator clears their values on finite \(A\)-module
generators, hence on \(P\), giving continuity by the product rule.

Write \(\Omega=J\,dt_1\wedge\cdots\wedge dt_4\) generically.
The \(u_i\) belong to \(P_*\) by localization at its maximal
ideals, so the determinant \(J\) lies in \(2P_*\) by the
hypothesis. By finite duality in the [trace lemma](HECKE_WATKINS_STRICT.md#trace-and-division-of-a-volume-form) the
functional for \(\Omega/4\) is, over \(\operatorname{Frac} A\),
\[
 a+xb\longmapsto
 \tfrac14\operatorname{Tr}_{R/A}\big(J(a+xb)\big)
       =\operatorname{Tr}_{P/A}\big((J/2)a\big),\qquad a,b\in P.
\]
The right side lies in \(A_{(2)}\) by freeness. On the smooth
generic fibre the form is regular. Thus finite duality over
\(A[1/2]\) gives a functional valued there even if \(J\)
has poles at ramification.
Intersecting gives (7). The class has the weight of the form
since \(\omega_R\) is 2-torsion free by finite duality.

**Four plane directions.** If \(\dim pW=4\), take
\[
              d(B_{12}/x),\quad d(B_{21}/x)
\]
and complete them on \(W\) by the off-diagonal differentials
of normalized generators, one of each weight. Indeed the first
two are independent by conjugation since
\(\operatorname{tr}((B_E-I)/2)\) is odd. On their two-dimensional
common kernel the opposite lists span together and have equal
rank by conjugacy. Thus one from each can be chosen independently.
Write \(\Omega\) for the wedge of all four. It has weight zero
and unit value at the elliptic point. On every reduced vertical
component the first two differentials are dependent. In fact
\(B-I\) is a square-zero matrix and the ratio of its off-diagonals
is a square in the common residue field, by the determinant.
If one entry vanishes identically the conclusion is immediate.
By (7), \(\Omega/4\) is integral with valuation \(-2\).

**Three plane directions.** Otherwise the three conjugations
together with a nonzero scalar cocycle \(vI\) span \(W\). Indeed the
kernel of projection consists of scalars by trace zero.
By (4) we can normalize \(v(C)=1\). Take
\[
 \Omega=d(T/2)\wedge d(B_{12}/x)\wedge dC_{21}\wedge dC_{11}.
                                                                    \tag{8}
\]
The weight is zero. At the cone the test in (7) is exactly (6).

At distinct roots conjugate by \(1+\varepsilon B/x\) with
\(\varepsilon^2=0\). Since \(B/x\) is invariant this induces
a derivation of \(P\). It fixes \(B,x,\operatorname{tr}(BC)\)
and hence \(T/2\) in the DVR. On reduction it fixes \(C\)
by the common inertia line. If \(\bar B=I\) the second row
vanishes. Otherwise the residue derivation is nonzero since
a nonscalar unipotent cannot commute with normalized Frobenius
with distinct roots. All four rows kill it, so are dependent.

At the elliptic point \(dT/2\) is integral on \(\mathcal T\)
and reduces to zero on the conjugations. Indeed the trace of
\(BC\) is zero modulo four since \(BC\equiv I\bmod2\) and its
determinant is \(-1\) modulo four. The derivative of the
normalizing unit therefore drops out, and
\[
             \frac12 d\operatorname{tr}(BC)
                 =\operatorname{tr}\big(Z_{BC}(\rho_E(BC)-I)/2\big)
\]
has reduction \(v(B)+v(C)=1\) on the scalar vector.

On conjugations the three remaining rows of (8) are independent. In fact
\(D_C=(\rho_E(C)-I)/2\bmod2\) has trace zero and in the binary
root axes both off-diagonals equal 1 by [(L)](HECKE_WATKINS_WILD_TWO.md#stable-lattices-at-split-two):
the two classes have odd valuation. Thus it has just one
eigenline, binary, and both off-diagonals are nonzero in the
slicing basis. The \(C_{21}\) row reads a nonzero multiple of
\(\operatorname{tr} X\). With that set to zero the \(B_{12}/x\)
row reads \(X_{12}\), and then \(C_{11}\) reads a nonzero
multiple of \(X_{21}\), by the commutator formula. Thus (8)
has unit value on the four vectors. Again (7) gives an integral
class of valuation \(-2\).

Finally take the marked two-sign algebra
\[
                 R[a]/(a^2-1),\qquad
                 g\longmapsto a^{\nu(g)}\rho(g),                 \tag{9}
\]
where \(\nu\) is unramified parity. Its image in \(R\times R\)
is exactly the pairs agreeing modulo two, by interpolation.
The quotient by this image is \(R/2\), so the marked order
has one factor of two relative to the product (elementary
divisors \(1,2\) over \(R\)). The same calculation holds after
scalar extension of any fixed family matrix order by this mark:
the group generators differ by marked units. The derivative at
\(a=1\) is 2. Thus the saturated tangent has \(da=0\) and
adjunction gives the claimed valuation \(-3\).
\(\square\)

## What the unmarked joint order measures

For a separate saturation test, keep the same framed base \(R\)
with ordinary diagonal scalars in the product. Let \(L\) be
the \(R\)-order spanned by the group matrices and \(L_i\) the
span at unramified parity \(i\). Thus \(L=L_0+L_1\) and
\(L_1=L_0 F\). The joint image **without** adjoining the sign is
\[
  J=\{(u+v,u-v):u\in L_0,\ v\in L_1\},\qquad
  (L\times L)/J \simeq L/2(L_0\cap L_1).                         \tag{10}
\]
Indeed the parity spans multiply with addition of subscripts.
The first projection is surjective, and the second projection
of its kernel is \(2(L_0\cap L_1)\). After inverting two, \(L_0\)
is full: at every coefficient point restriction to the unramified
quadratic extension remains absolutely irreducible by WD inertia.
Use the matrix algebra criterion and Nakayama at all maximal
ideals of the generic ring. Thus the product is the saturation
inside \(L\times L\). Adjoining the sign replaces both parity
spans by \(L\). The distinction already matters on elliptic sections.

More precisely, specialize the matrices first and take their image
orders over \(\mathbf Z_2\). With \(h=uv\bmod8\) in the root
notation of [(L)](HECKE_WATKINS_WILD_TWO.md#stable-lattices-at-split-two),
we get
\[
\begin{array}{c|c|c|c}
 h & (L\times L)/J & [L\times L:J] & [L\times L:J[a]]\\ \hline
 1,5 &(\mathbf Z/2)^4 & 2^4 &2^4\\
 3,7 &(\mathbf Z/2)^2\oplus(\mathbf Z/4)^2 &2^6 &2^4 .
\end{array}
\]
Here \(a=(1,-1)\). Indeed in the binary root axes the even
subgroup has equal off-diagonal characters on the divided
matrices. The first two classes in (L) agree on this subgroup
and are nontrivial there by their odd valuation. Their common
restriction and the trace character are independent by testing
\(C,B\). Thus for \(M=M_2(\mathbf Z_2)\),
\[
 L_0=\mathbf Z_2 I+2\{D\in M:D_{12}\equiv D_{21}\pmod2\}.
\]
As in [(O)](HECKE_WATKINS_WILD_TWO.md#the-order-and-the-three-conjugation-directions),
products of the doubled lifts supply \(4M\). For \(h=1,5\)
the two characters agree everywhere and \(L_0=L=L_1\).
Otherwise they differ by the unramified character, so \(L_0\)
has index two in \(L=\mathbf Z_2I+2M\), and \(F\notin L_0\).
Right multiplication by \(F\) preserves \(L\) bijectively.
Hence \(L_0,L_1\) are distinct index-two sublattices with
intersection of index four containing \(2L\). This proves the
table from (10). All these image orders are unchanged by scalar
quadratic twists. The table concerns specialization, without
assuming that intersections commute with base change. Neither
a maximal overorder on a trace surface nor the exact top Tor
image is required for (Q).

## Global comparison

*Proof of the theorem.* Use \(V=E[2]\), \(\mathcal S\) the bad
primes and infinity, \(d=\dim H^1(G_{\mathbf Q,\mathcal S},V)\),
and \(r\) odd multiplicative primes. Each of these has split
residue. The real mod-four class in the
[cyclic proof](HECKE_WATKINS_CYCLIC.md#which-class-directions-and-which-products)
gives \(s(E)\le d-1\) and the diagonal orbit has entry ideal
\((2)\). The cyclic field is unramified at 2 and ramifies at
some odd additive prime, so \(u\ge\ell\ge1\).

Use the [proof of (J)](HECKE_WATKINS_WILD_TWO.md#cyclic-cubic-image)
with the local ring (9), transported to the type of \(E\).
It is a framed quotient at fixed mark by untwisting. Its
reduced special-fibre points have exactly the unramified
semisimple pair and invariant line needed there by (1). Thus
the same rank-one lifting, marked FM propagation and scalar-block
exclusion give finite invariants \(A_0\). On the generic fibre
dyadic irreducibility excludes reducible global points.
For the non-CM hypothesis use the **global** quadratic coset
test: an induced trace would vanish on a quadratic coset
containing elements of nonzero residual cubic trace by
disjointness. Quaternionic inertia alone would not exclude CM.
All the hypotheses for the generic comparison in (J) now hold:
potentially crystalline infinitesimals by Kisin, FM modularity,
local compatibility, odd new signs and depletion, and the same
adjoint vanishing. Thus only the diagonal orbit survives, the
generic invariant algebra consists of packet fields with the
elliptic packet once, and full Hecke operators land in the
torsion-free image. The unramified twist is distinct, and the
sign mark accounts for either parity of \(j-h_i\) in (W).
The [integral cusp lemma (I)](HECKE_WATKINS_WILD_TWO.md#an-integral-functional-for-both-signs)
applies with \(\epsilon=0\) since the cubic field is disjoint
from \(\mathbf Q(i)\).

Use the [integral functional](HECKE_WATKINS_CYCLIC.md#the-integral-functional)
with \(\Omega/4\) from (7) as the dyadic class. There are nine local variables of
total weight zero and codimension five before the mark. On a
homogeneous resolution the class kills the image from degree six,
even if the resolution continues. On the product use (C4) with
the middle exponent on each odd cone. Leave \((a-1)(a+1)\) in
the Koszul cut. With \(b\) ambient variables the sum of codimension
and cut length is \(b-1\) by (C2), using the same relative
dimension four and the same one-mark matching. Taking weight zero
and using (C3) gives an integral functional \(\Lambda:A_0\to O\)
by finiteness. Adjunction on the smooth generic section evaluates
the local class without any equality with a Tor index.

Use the rectangular matrix of [(L2)](HECKE_WATKINS_WILD_TWO.md#cyclic-cubic-image)
at fixed sign, now with five saturated local rows, and write
\(j_0\) for the minimum valuation of maximal minors. The
fixed-sign local cost on all cocycles is at most \(9-4=5\).
The \(d\) plane classes, \(r+u+2\) scalars and \(r\) odd marks
therefore leave binary nullity at least
\(d+r+u+2+r-5-3r=d+u-r-3\) after the odd rows.
There is one excess column, so \(j_0\ge d+u-r-4\).
The two divisions in (7), the sign
row and the orbit correction give
\[
 -v_2\Lambda(e_E)=j_0+2+1+\sum_{p\ \mathrm{odd\ mult.}} a(p)-1
                     \ \ge\ d+u-2
\]
since every odd pivot has depth at least one. The sign is
counted once, equivalently by the last adjunction of (9).
This proves (Q) by (I).

The [dyadic triples](HECKE_WATKINS_WILD_TWO.md#exact-support-of-the-local-triples)
leave only [semistable two up to twist or cubic inertia and its
twists](HECKE_WATKINS_CYCLIC.md), the [inert bound](HECKE_WATKINS_WILD_TWO.md#global-consequences-and-remaining-rows)
and [split defect 24](HECKE_WATKINS_WILD_TWO.md#cyclic-cubic-image).
Each gives at least \(s(E)+\ell-1\). Kummer theory and absence
of rational two-torsion finish the rank assertion.
\(\square\)
