# Weyl division index and the degree of the centre map

For a unital endomorphism \(\phi\) of the polynomial Weyl algebra
\(A=A_n(k)\) over a characteristic-zero field, write \(Q=\operatorname{Frac} A\)
and \(E=\phi(Q)\). Use \([p_i,x_j]=\delta_{ij}\). The index here measures
the dimension of a division ring over the image division ring. It does
not measure polynomial degree or module finiteness before localization.

## Preserving the whole basis under reduction

**Theorem W1 (index specialization).** After choosing a finitely generated
integral \(\mathbb Z\)-algebra of definition in \(k\) and localizing it
once, every closed-point reduction is injective. The generic field
degree of its polynomial map on the Weyl centre is exactly
\[
                       [Q:E]_r=[Q:E]_\ell .
\]
In particular these degrees are constant on that open set.

The positive-characteristic comparison in
[Lauritzen–Thomsen, arXiv:1508.02499v1](sources/lauritzen-thomsen-1508.02499v1.pdf),
Lemma 4.1, uses equal absolute ranks over the two centres to detect
birationality. The point here is to carry a basis of **any** relative
rank to the reduction. Spreading only formulas for spanning would give
just an upper bound. The extra identities below recover every basis
coefficient.

Both dimensions are finite. Indeed if the generator degrees are at most
\(d\), any \(m\) right independent elements can be put in \(A\) by a
common left denominator. Let their maximum degree be \(b\). Their
products on the right by \(\phi(A_{\le t})\) form a direct sum in
\(A_{\le b+dt}\) for the Bernstein filtration. Simplicity gives
injectivity in characteristic zero, so
\(m\binom{t+2n}{2n}\le\binom{b+dt+2n}{2n}\), giving \(m\le d^{2n}\).
The other side is identical with the factors reversed. This is the
argument of Proposition 4.2 of the same paper.

The right \(E\)-span of \(A\) contains \(1\), is stable under left
multiplication by \(A\), and is finite dimensional. Every nonzero such
multiplier is injective and hence bijective on the span, so the span is
all of \(Q\). Choose a right basis \(b_1=1,\ldots,b_N\) in \(A\).
Identify the coefficient ring \(E\) with \(Q\) via \(\phi\), and let
\(M_g\in\operatorname{Mat}_N(Q)\) represent left multiplication by
each standard generator \(g\) on columns. With \(e_i\) the standard
columns, the following are finitely many identities.
\[
 \begin{aligned}
 g b_j&=\sum_i b_i\,\phi((M_g)_{ij}),\\
 [M_g,M_{g'}]&=[g,g'] I,\\
 b_i(M)e_1&=e_i,\qquad \phi(g)(M)e_1=e_1 g .
 \end{aligned}                                                    \tag{1}
\]
Evaluation at \(M\) uses the indicated PBW polynomials, including the
polynomial \(\phi(g)\) in the last identity.

Take a finite model of all the displayed data, including the original
Weyl relations on the images. Every identity of fractions here requires
only finitely many Ore common multiples. For instance, for two right
denominators \(b,d\) choose nonzero \(u,v\) with \(bu=dv\) for addition,
and to move \(b^{-1}c\) past a numerator \(c\ne0\) use \(bu=cv\).
Record these polynomial equalities, and for each denominator or required
nonzero factor invert one nonzero scalar PBW coefficient. Include the
same witnesses for the fractions after applying \(\phi\). Zero
numerators can be recorded as such. This finite procedure spreads (1)
without assuming a specialization map on the whole division ring.

At any closed point, write \(A',Q',\phi'\) for the reductions and
their fraction construction. The matrices define a representation
\(\rho:A'\to\operatorname{Mat}_N(Q')\). The last identity implies
\(\rho(\phi'(a))e_1=e_1 a\) for every \(a\in A'\), by multiplication
and addition. This proves injectivity and permits extension of
\(\phi'\) to \(Q'\). Clear a common right denominator in a putative
dependence to obtain
\(\sum b_i'\phi'(a_i)=0\), \(a_i\in A'\). Applying \(\rho\) and
evaluating at \(e_1\) gives \(\sum e_i a_i=0\). Thus all coefficients
vanish. The first line of (1) makes the span stable under the generators,
and the finite-dimensional inverse argument proves spanning. The right
index is still \(N\). Apply this same construction to the opposite
algebras to preserve the left index on a common localization.

In characteristic \(p\) the centre \(C\) is the polynomial ring in
the \(2n\) generator \(p\)-th powers, and \(Q'\) has dimension
\(p^{2n}\) over its fraction field \(F\), by the PBW basis with
exponents below \(p\) and central localization. The reduction preserves
the centre and its Poisson bracket by Lauritzen–Thomsen, Theorem 1.7
and Propositions 1.11–1.12. Here the model is torsion-free over
\(\mathbb Z\). In the bracket formula one divides the commutator of
lifts by \(p\) before reducing modulo \(p\) and then at the closed
point. Applying the model endomorphism commutes with this operation,
giving \(\{\phi'(f),\phi'(g)\}=\phi'(\{f,g\})\) for central inputs.
In particular the coordinate brackets have their original constant
values. Counting over \(\phi'(F)\) along the two towers now gives
\[
 p^{2n}[F:\phi'(F)]=[Q':\phi'(Q')]_r\, p^{2n}
                   =[Q':\phi'(Q')]_\ell\,p^{2n}.
\]
This proves W1, including equality of the original indices since the
localized model has closed points. It concerns images of endomorphisms,
a special case of the broader index symmetry in
[the division-ring comparison](QUANTUM_DIVISION_AND_COMPLETION.md).

## Transfer with the same number of sheets

**Theorem W2 (exact degree transfer).** For \(n=1\) there is a complex
plane Keller map of Jacobian one whose generic field degree equals the
division index \(N\) of \(\phi\). The two component degrees may be taken
equal to the respective Bernstein degrees of the generator images.
In particular every proper rank-one polynomial Weyl endomorphism has
index at least five.

Retain a nonzero top coefficient of each generator image in the model.
The two centre polynomials have the asserted degrees since the top
Bernstein symbol of a \(p\)-th power is the \(p\)-th power of the
top symbol, and the central variables have degree \(p\). Their
Jacobian is one by W1. Extending the finite residue fields to their
algebraic closures preserves the generic degree. For example, a basis
of the function field extension remains a basis after restricting to
a nonempty target open on which the coordinate algebra is finite free
and extending constants. Such an open is obtained by clearing the
denominators in equations of integrality for the two coordinates and
then in the basis expressions of finitely many module generators.

For clarity, exact degree is a finite condition here. Over an
algebraically closed field a polynomial map of Jacobian one has generic
degree \(N\) precisely when some fibre contains \(N\) distinct points
and no fibre contains \(N+1\). On a finite free open the fibres are
reduced of that degree by the Jacobian identity. Conversely, any
distinct points in one fibre lift to distinct solutions over the
fraction field of the formal power series ring in two independent
target increments. At each order solve with the invertible Jacobian
at the original point. This embeds the target function field and the
lifted points lie in its generic fibre, so their number cannot exceed
the degree.

Use coefficient variables of the given degrees. Equality of images
and pairwise distinctness for a fixed number of points are polynomial
conditions with auxiliary variables, using
\(u(x_i-x_j)+v(y_i-y_j)=1\) separately for each pair. Projecting
and taking the difference of the two existence conditions gives a
constructible set over \(\mathbb Z\) by Chevalley's theorem. The
Jacobian and exact degrees are constructible as well. The model
supplies points in unbounded characteristics since it is of finite
type and its image contains the generic point of \(\operatorname{Spec}
\mathbb Z\). Thus the constructible image of the combined conditions
contains the generic point too. A nonempty characteristic-zero fibre
has a point over \(\overline{\mathbb Q}\), hence over \(\mathbb C\).
This does not prescribe the individual coefficients of the Keller map.

If \(N\le4\), the [plane inversion theorem through four sheets](../../jacobian/monodromy-theory/COTANGENT_MONODROMY_TRANSFER.md#low-generic-degrees-and-the-a_4-exclusion)
forces \(N=1\). Lauritzen–Thomsen, Theorem 4.3, then gives a Weyl
automorphism over the original characteristic-zero field. Their proof
spreads rational inverse expressions, uses birational inversion on the
reduced centres and the PBW basis to obtain reduced automorphisms, and
lifts the bounded inverse equations by Proposition 3.4. No conjectural
exclusion at five sheets is used. More generally, each proved plane
generic-degree exclusion transfers to that exact rank-one division
index. This is a one-way implication.

## A coordinate in rank two

**Corollary W3 (coordinate descent).** A proper polynomial rank-two
Weyl endomorphism of index at most four cannot carry a Weyl coordinate
to a Weyl coordinate, even after arbitrary polynomial Weyl automorphisms
on either side. Here a Weyl coordinate means an automorphic image of
a standard generator.

After the two changes it would fix \(x_1\). Write \(C=k(x_1)\),
\(L=\operatorname{Frac} A_1(C)\) on the second pair. Both second
images commute with \(x_1\), so lie in \(k[x_1]\otimes A_1(k)\) by
PBW differentiation in \(p_1\). They induce a polynomial rank-one
endomorphism over \(C\), with image division ring \(W\subset L\).
The remaining image has the form \(D=p_1+H\), \(H\in L\), by the
same differentiation. Commuting with \(D\) preserves \(L\) and
\(W\), acting on \(C\) as differentiation and killing the second
images.

The full index is the right index \([L:W]_r\). Indeed the full division
rings are the fractions of \(L[D;\operatorname{ad}D]\) and
\(W[D;\operatorname{ad}D]\). The degree in \(p_1\) proves independence
of powers of \(D\) over \(L\). A right \(W\)-basis of \(L\) stays
independent over the smaller fraction ring by clearing right
denominators and comparing coefficients of powers of \(D\). Its right
span over that ring contains \(1\) and is stable under left multiplication
by \(L\) and by \(D\), using \(Db=bD+[D,b]\). The inverse argument of
W1 proves spanning. This argument also applies with a rational
transverse coordinate whenever these Ore presentations hold.

Now W2 forces index one for the second pair and hence for the full map.
Theorem 4.3 in rank two contradicts properness. This argument uses a
coordinate pair of polynomial charts. A reducible first image such as
\(x(2-3xq)\) does not meet the coordinate hypothesis.

## Where the planar Jacobian question enters

**Proposition W4 (all images of order at most one).** Over a
characteristic-zero field, surjectivity of every rank-two endomorphism
whose four generator images all have differential order at most one
is equivalent to \(JC_2\) over that field. In fact a linear symplectic
change of the four input generators makes the two position images
multiplication operators. The same equivalence holds at equal maximum
Bernstein and plane degree cutoffs.

[Petkov, Hexagon 2612.01605v1, Theorem 1.5](https://hexagonmath.org/pdf/2612.01605v1)
assumes the two position images already have order zero. To remove
this assumption, write the four operators in left coefficient order as
\(V_i+b_i\), with \(V_i\) polynomial vector fields on the position
plane and \(b_i\) polynomials. Since all brackets are scalar, the
vector fields commute and the matrix
\[
                       (V_i b_j-V_j b_i)_{ij}
\]
is the invertible alternating commutator matrix. Over the rational
position field the matrix \((V_i b_j)\) has rank at most the dimension
of the span of the \(V_i\). Hence that span has dimension two. Choose
two independent fields. In the expression of any other field in this
basis, commutation with the two basis fields kills both rational
coefficients under both derivations. The two coordinate derivatives
then kill them too, so both coefficients are constants.

The kernel of the vector-field map on the four-dimensional constant
generator space therefore has dimension two. It is isotropic since
multiplication operators commute, so it is Lagrangian. Take it as
the position half of a symplectic basis. The
[positional classification](IDENTITY_LIFTS_AND_UNBOUNDED_INVERSES.md#converse-for-assignments-preserving-the-multiplication-algebra)
now identifies surjectivity with invertibility of a plane Keller map.
The basis change preserves maximum Bernstein degree, and every plane
Keller map has an exact cotangent assignment of the same degree. This
proves both implications. The argument does not assert existence or
nonexistence of a proper map in this class.
