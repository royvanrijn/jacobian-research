# A bounded dual test at infinity for the plane time class

When every residue of a differential vanishes, its **local primitives**
still have coefficients that can detect a period. We pair them against
low degree polynomial multiples of the time form. A single bound works
for all pole orders of the differential under test. The singularities of
the projective plane model at infinity are unrestricted.

There are two applications to the plane Jacobian question.

* A nonzero pairing on an ordinary level gives a functional on the
  twisted volume quotient by taking successive derivatives on that
  level. This also works for the [family with several poles](PLANE_MULTIPLE_POLE_PERIODS.md).
* Interpolating a possible primitive instead gives a matrix linear in
  the level parameter. Its transpose gives a second, purely polynomial
  obstruction. At an exceptional level this obstruction can work even
  when **every** derivative period on that level vanishes.

## A bounded residue pairing

Let \(p(x,y)\) be irreducible of total degree \(n\ge2\), monic of
degree \(n\) in \(y\), with smooth affine curve \(U=(p=0)\) over
\(\mathbb C\). A generic linear choice and scaling suffice. Write
\(C\) for the smooth completion, \(g\) for its genus and \(S=C-U\)
for its \(q\) points at infinity. Put
\[
  \omega=-dx/p_y=dy/p_x,\qquad
  D=n-2+\left\lfloor(2g-2+q)/n\right\rfloor .
\]
This form generates the regular differentials on \(U\).
For \(g=0\) the second kind quotient is zero, so below we take \(g>0\).

**Theorem PlaneBoundedBoundaryDual.**
Suppose \(\alpha\) is regular on
\(U\) and has zero residues. At each \(v\in S\) take a local Laurent
primitive \(F_v\) of \(\alpha\). For polynomials \(H\) of degree at most
\(D\) form
\[
   R(H)=(\operatorname{Res}_v H\omega)_{v\in S},\qquad
   L(H)=\sum_{v\in S}\operatorname{Res}_v(F_v H\omega).
\]
Then \(\alpha\) is rationally exact if and only if \(L\) vanishes on
\(\ker R\). In particular one may always use \(2n-4\) in place of
\(D\). The rank of \(R\) is \(q-1\), already in degree \(n-2\).

The pairing on \(\ker R\) is the usual second kind cup product,
as in [Gajović and Müller, (2.3)](https://pure.mpg.de/rest/items/item_3591991_1/component/file_3591992/content?download=true).
The issue here is whether the bounded polynomial tests suffice.
Compare [Scheiblechner, Theorem 10](https://arxiv.org/pdf/1112.2489)
on degrees of ambient representatives on smooth affine hypersurfaces.
Our degree measures the **coefficient of the time form**. We give the
argument without assuming a degree bound for ambient representatives.

### Proof by interpolation

An actual primitive has no affine poles. Taking its expansions as
\(F_v\) gives \(L=0\) by the residue theorem. Changing their constants
adds a linear combination of rows of \(R\). Conversely, vanishing on
\(\ker R\) permits choosing these constants so \(L=0\) on the entire
test space.

At \(v\) take \(x=u^{-e_v}\), absorbing a unit in the local parameter.
The map \(x\) has degree \(n\), finite on the affine part with all
points over infinity in \(S\). Thus \(\sum e_v=n\), and \(q\le n\).
Write \(y_i\) for the \(n\) Laurent series in fractional powers of
\(x^{-1}\), listing every rotation of every branch. They are distinct
by separability, and \(y_i=O(x)\) since \(p\) has total degree \(n\)
and is monic. Here big O refers to the largest exponent of \(x\).
Use the same rotations for \(F_i\). Interpolate
\[
    T(x,Y)=\sum_i \frac{F_i}{p_y(x,y_i)}\frac{p(x,Y)}{Y-y_i}.
\]
Its coefficients are Laurent series in \(x^{-1}\) with integral
exponents, by invariance under the rotations. Write \(T=Q+T_-\) by
taking the polynomial part in \(x\) coefficientwise.

For \(0\le j<n\), set \(M_j=\sum_i F_i y_i^j/p_y(x,y_i)\).
The test \(H=x^l y^j\) gives \([x^{-1-l}]M_j=0\) for \(0\le l\le D-j\).
Indeed the residue of \(-dx\) times a series at \(v\) is \(e_v\)
times its \(x^{-1}\) coefficient, exactly the sum over rotations.
Writing \(p=\sum p_a(x)Y^a\), we have
\[
  [Y^k]T=\sum_{j=0}^{n-1-k}p_{k+1+j} M_j,\qquad
              \deg p_{k+1+j}\le n-1-k-j .
\]
Thus \([Y^k]T_-=O(x^{n-3-D-k})\). Only the negative tail of \(M_j\)
can contribute, and it starts at most at \(j-D-2\), also for
\(j=D+1\). These are all the indices needed since \(D\ge n-2\).
Consequently
\[
                F_i-Q(x,y_i)=O(x^{-h}),\qquad h=D-n+3 .
\]
The differential \(\alpha-dQ\) is regular on the affine part and
has order at least \(h e_v-1\) at each \(v\). The sum of these lower
bounds is \(hn-q>2g-2\), impossible for a nonzero differential.
This proves sufficiency. The same proof works with any larger cutoff.
The plane genus bound \(2g\le(n-1)(n-2)\) and \(q\le n\) give
\(D\le2n-4\).

For the rank assertion take \(F_v\) constant at each \(v\) and the
cutoff \(n-2\). If the resulting \(L\) vanishes, the polynomial part
\(Q\) tends to \(F_v\) at each point, since \(h=1\). It is regular on
the complete curve, hence constant. This identifies the sole row
relation up to scale. This rank argument works also in genus zero.

In particular the proof uses only a finite number of coefficients of
local expansions. It does not require the branches to be unramified.
The argument also works over the algebraic closure of a characteristic
zero generic level field. A rational primitive over a finite extension
of the constants descends by normalized trace.

### Sharpness for smooth affine curves

**Example PlaneFermatDual.**
For \(p=y^n+x^n-1\), \(n\ge3\), the
nonzero holomorphic form \(\omega\) cannot be detected below \(2n-4\).
All \(n\) branches at infinity have \(x\) of pole order one and
\(y\sim c x,\ c^n=-1\). The form has order \(n-3\) and its local
primitive with zero constant has order \(n-2\) there. Thus all smaller
tests give zero. For \(H=x^{n-2}y^{n-2}\), the differential \(H\omega\)
is \(-x^{n-2}dx/(ny)\), whose expansion starts at \(x^{n-3}dx\)
and descends in steps of \(n\). Its residues vanish. The primitive
starts with \(x^{2-n}/(n(n-2)c^{n-1})\), so the sum of the \(n\)
residues of the products is \(-1/(n(n-2))\). This checks the sign and
shows sharpness for the curve theorem. The Fermat pencil has a critical
point, so this is not a sharpness assertion for submersions.

## A functional on the twisted quotient from one ordinary level

Let \(P\) be a complex polynomial submersion with every fibre
irreducible. Fix a level \(c\) in the bundle of marked curves
[over the ordinary base](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#the-model-and-the-loops).
Use \(p=P-c\), after a fixed choice of frame and scaling as above.
A linear functional \(\ell\) on regular differentials modulo exact
ones on this fibre can be specified by a residue, or by the preceding
pairing on second kind forms, extended linearly. Explicitly one can
first subtract a fixed linear lift of the residue vector using the
rank assertion, then pair. Such tests separate the entire quotient.
Include individual residue tests also in genus zero.

Choose a polynomial vector field \(X\) with \(X(P)=1\) and put
\[
      D_X G=\operatorname{div}(GX),\qquad
      \mathcal B_\ell(G)=\sum_{k\ge0}
       \ell((D_X^kG)\omega|_c)\,s^{-k-1}
       \pmod{\mathbb C(s)} .
\]
Use the vector space \(E=\mathbb C((s^{-1}))/\mathbb C(s)\)
over \(K=\mathbb C(s)\). The quotient here is by the **whole rational
function space**, not just the polynomial part.

**Theorem PlaneFibreDualLift.**
These formulas extend \(K\)-linearly
to functionals with values in \(E\) on
\[
 W_P=K[x,y]/\big((\partial_x-sP_x)K[x,y]+(\partial_y-sP_y)K[x,y]\big).
\]
Taking a basis of fibre functionals gives an injection of \(W_P\)
into \(E^{2g+q-1}\). In particular a nonzero boundary test for
\(\omega\) on this one level gives a normalized twisted dual over \(K\).

**Proof.** Each coefficient factors through
\(M=\mathbb C[x,y]/J(P,\mathbb C[x,y])\), since \(D_X\) induces the
operator \(D\) on \(M\) in [PlaneTwistedVolume](PLANE_TWISTED_VOLUME.md#differentiation-and-its-torsion).
Index shift gives \(\mathcal B_\ell(D_XG)=s\mathcal B_\ell(G)\) in
\(E\). Hence the map factors through the stated localization
\(K\otimes_{\mathbb C[D]}M=W_P\).

The integration map from affine differential classes into the dual
of complex homology is injective by path integration and meromorphic
extension at the punctures. Both dimensions are \(2g+q-1\), by the
[dimension calculation](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-finite-test-for-the-polynomial-jacobian-equation).
Thus \(\ell\) is integration over a fixed complex linear combination
of loops. Transport this cycle over a disk about \(c\). The displayed
coefficients are the successive derivatives at \(c\) of the period
germ, with no factorials, by the flow of \(X\).

Suppose **all** the Laurent series for a basis are rational.
Multiplying by their denominators gives eventual constant coefficient
recurrences. Thus, for each basis period, some nonzero constant
coefficient differential operator applied to the germ has polynomial
Taylor expansion. Taking further derivatives annihilates it. All these
periods extend single-valuedly to the entire plane. Since the cycles
span, integration of \(G\omega\) on each ordinary level is a
monodromy-invariant functional on its full homology. By the
[coinvariant argument](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#no-trivial-quotient)
it is zero. Hence \(G\omega\) is generically exact by the
[finite vertical theorem](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-finite-test-for-the-polynomial-jacobian-equation)
and \([G]=0\) in \(W_P\). This proves injectivity since every class
in the localization has the form \([G]/p(s)\), \(p\ne0\).

For the normalization, if any coefficient at any index is nonzero
then \([G]\ne0\) since every coefficient factors through \(M\), which
injects into its localization. Thus the **vector** of series is nonzero
in the target. On its span send that vector to \(1\), and extend
\(K\)-linearly to the image by a choice of basis. This produces a
scalar functional taking \([G]\) to \(1\). With \(G=1\) its monomial
values give [the normalized moment recurrence](PLANE_TWISTED_VOLUME.md#a-finite-polynomial-system-in-one-variable).
The series construction gives the vector explicitly. It does not
specify a canonical rational projection. A scalar functional can also
be built successively on monomials by assigning zero on each new
independent direction and enforcing the relation otherwise. Each
finite dependence test over \(K\) uses the time matrix with simultaneous
right sides, taking the common bound for their linear combinations.

It would be wrong to conclude that the **particular** coordinate
with a nonzero constant-index coefficient survives the rational
quotient. A single cycle can have a nonzero constant period, as in
[the residue control](PLANE_MULTIPLE_POLE_PERIODS.md#one-period-can-be-constant).
For a second kind input the test at index zero can use the bounded
pairings alone. The higher coefficients and the injectivity proof
above use the full affine dual.

## A matrix linear in the fibre parameter

Use the same submersion hypotheses and \(n=\deg P=\deg_y P\ge2\),
with \(P\) monic. In this section \(t\) is the fibre value, distinct
from the twist \(s\). Define complex vector spaces
\[
 V=\langle x^i y^j:0<i+j\le n+1,\ 0\le j<n\rangle,\qquad
 U_0=\langle x^i y^j:i+j\le 2n-1,\ 0\le j<n\rangle
\]
with nonnegative exponents. For \(R\in V\) divide by \(P\) in \(y\)
to define \(A,B:V\to U_0\) by
\[
       J(P,R)= A R + P\,B R,\qquad \deg_y AR<n.
\]
Indeed the total degree before division is at most \(2n-1\).
Monic division never increases it and \(\deg BR\le n-1\).
In particular both terms are already reduced in \(y\). Let
\(b=\operatorname{rank} B\le n(n+1)/2\) and \(e=1\in U_0\).

**Theorem PlaneCompanionPencil.**
The following conditions are
equivalent.

1. \([1]=0\) in \(W_P\).
2. \(e\) belongs to the image of \(A+tB\) over \(\mathbb C(t)\).
3. At **one arbitrarily prescribed** \(c\in\mathbb C\), including a
   finite value with degeneration at infinity, there are
   \(R_0,\ldots,R_b\in V\) with
   \[
        (A+cB)R_0=e,\qquad (A+cB)R_i=-BR_{i-1}\quad(1\le i\le b).
   \]

If these hold then the solution in (2) is polynomial of degree at most
\(b\) in \(t\). Substituting \(t=P\) gives a companion of total degree
at most \(nb+n+1\). If they fail, a polynomial row \(\lambda(t)\) of
degree at most \(b\) satisfies
\[
              \lambda(t)(A+tB)=0,\qquad \lambda(t)e\ne0.
\]
These rows test the bounded primitive problem. They need not annihilate
arbitrarily high degree derivatives on a single exceptional fibre.

### Bounding a reduced primitive

By PlaneTwistedVolume it suffices to study exactness on the generic
level. If a primitive exists it is regular on the affine part and
has a unique representative of \(y\)-degree less than \(n\), up to a
constant for the choice of primitive. We bound its total degree **in
the two source variables**, treating the level parameter as a scalar.

Over the algebraic closure of \(\mathbb C(t)\) take the same expansions
as in the interpolation proof, now for \(P(x,y_i)=t\).
Differentiate coefficients in \(t\), holding the powers of \(x\)
fixed. The derivation extends uniquely to algebraic coefficients in
characteristic zero. We get
\[
                  1/P_y(x,y_i)=\partial_t y_i=O(x^\beta)
\]
for a common \(\beta<1\). Indeed the coefficient of \(x\) in \(y_i\)
is either zero or a root of the constant leading equation
\(P_n(1,Y)=0\), so its derivative vanishes. The expansions have
discrete exponents. A primitive \(F_i\) of \(-dx/P_y(x,y_i)\) has
growth \(O(x^{\max(0,1+\beta)})\), since a logarithmic term is
excluded by exactness. In Lagrange interpolation the coefficient of
\(Y^k\) in \((P(x,Y)-t)/(Y-y_i)\) grows at most as \(x^{n-1-k}\).
Hence the reduced representative has total degree at most
\[
       \left\lfloor n-1+\beta+\max(0,1+\beta)\right\rfloor
           \ \le\ n+1 .                                             \tag{1}
\]
The bound concerns the actual polynomial representative, not the
individual rational summands. In particular \(\beta<0\) permits
replacing \(n+1\) by \(n-1\) in \(V\). If the bound is negative no
primitive exists. Constants can always be removed.

On the generic level, differentiation of an element of \(V\) now gives
exactly \((A+tB)R\) times \(\omega\). This proves the equivalence of
(1) and (2) in the theorem, including sufficiency without any
interpolation hypothesis on the computed solution.

### Lifting through a fixed level and the dual rows

For every finite \(c\), \(A+cB\) is injective. Its kernel would
give functions with zero differential on the smooth irreducible
affine level, hence constants, which cannot occur in \(V\) by
uniqueness of the monic remainder. Thus if (2) holds the unique
solution has no finite pole, by inverting a nonzero maximal minor
locally at each \(c\). Each minor has degree at most \(b\) by
multilinearity, since any \(b+1\) columns from \(B\) are dependent.
The same applies after adjoining \(e\). Cramer's rule gives the claimed
polynomial degree and the solution gives (3) by Taylor expansion.
Substitution of \(P\) for \(t\) commutes with the Jacobian derivation
\(J(P,-)\), proving the companion bound.

Conversely (3) forces every maximal augmented minor of size
\(\dim V+1\) to vanish modulo \((t-c)^{b+1}\) by subtracting the
indicated truncated column combination. The degree bound makes each
identically zero, proving (2). If (2) fails, choose such a nonzero
minor and take the signed cofactors of its final column, extended
by zero on the other rows. This gives \(\lambda(t)\) as stated.
Equivalently, one can start with the row at degree zero and solve the
transpose coefficient recurrence. The cofactor argument guarantees
the cutoff even for singular \(B\).

### The remaining uniform assertion

By [PlaneTwistedReduction](PLANE_TWISTED_VOLUME.md#the-universal-question)
complex JC(2) is equivalent to the following open assertion.

> For every noncoordinate \(P\) under the submersion and irreducibility
> hypotheses above, there is a row of degree at most \(\operatorname{rank}B\)
> annihilating \(A+tB\) but not \(e\).

For a coordinate the time form is exact. The same row test must
therefore fail for every coordinate. The interpolation and determinant
bounds give no general reason for the required augmented minor to be
nonzero. Even full column rank at every finite level, proved above for
all \(P\) in scope, does not decide the augmentation.
