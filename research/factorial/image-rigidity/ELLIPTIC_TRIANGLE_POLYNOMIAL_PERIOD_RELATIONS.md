# Polynomial relations for the elliptic triangle and its edges

Put \(k=\overline{\mathbb Q}\). For real algebraic \(A>0\) and \(c>1/4\), set
\[
 T=\{(X,Y):-1/2\le X\le 1/2,\ |Y|\le 1/2-X\},\qquad
 q=AY^2-X^3+3cX .
\]
The three oriented straight edges are the fixed faces. At a fixed
\(\xi\in k^\times\), write \(I(P)=\int_T P e^{\xi q}\,dX\,dY\) for
\(P\in k[X,Y]\), \(M_0=I(1)\), and \(M_1=I(X)\). The boundary value field
\(K_\partial\) is generated over \(k\) by all the polynomially marked edge
values and the vertex exponentials.

## Theorem: Algebraic independence over the boundary field

If \(A\ne3\), then \(M_0,M_1\) are algebraically independent over
\(K_\partial\) for every nonzero algebraic \(\xi\). The shape parameters
\(A,c\) have no dyadic restrictions in this statement.

Use the actual-column criterion from [Paper V, Theorem 4.3](sources/long-le-blanc-2612.00057v1.pdf), followed by the regular-point specialization in its Section 12.
The triangle has the polynomial square parametrization
\(X=t-1/2,\ Y=(1-t)(2w-1)\) with positive Jacobian \(2(1-t)\) in its interior.
The collapsed square face contributes zero as a one-chain and has only the
apex as its image. The class (W) has weights \(2,3\) and rank two.
The critical points \((\pm\sqrt c,0)\) are Morse with values
\(\pm2c^{3/2}\). These give the two distinct ordered differences
\(\pm4c^{3/2}\), so Proposition 7.2 supplies the homogeneous
\(\mathrm{SL}_2\) subgroup.

The sloping edges have the same phase
\[
 g(X)=-X^3+AX^2+(3c-A)X+A/4 .
\]
Writing \(X=u+A/3\) gives \(g(X)=-u^3+3\widetilde c u+\text{constant}\),
where
\[
 \widetilde c=c-A/3+A^2/9
             =c-1/4+(A-3/2)^2/9>0 .
\]
Its nonzero critical-value differences are \(\pm4\widetilde c^{3/2}\).
They agree with the interior differences exactly when \(A=3\) in the stated
range. The vertical edge is quadratic and has just one critical value.
Thus for \(A\ne3\) the face test in Proposition 9.4 and Corollary 9.5
excludes the interior adjoint module from the tensor category of the
boundary system.

For actual detection, let \(z\) be the deformation parameter and use the
[direct vertical-edge argument](../../../unpublished/elliptic-factorial-moments/main.tex)
in Lemma 7 (`lem:ind` in the LaTeX source). In its notation the full boundary span is
\(\mathcal D=\mathcal B+k(z)F\), where \(F\) is the vertical Gaussian period.
The proof that the actual interior column is nonzero modulo this span
works over \(\mathbb C(z)\). The growth argument for \(F\notin\mathcal B\)
uses only real positivity of \(A\) and \(c>1/4\), and the rational
coefficient pole argument for \(M_0(z)\notin\mathcal D\) uses only
\(-2c^{3/2}<1/8-3c/2<0\). They use no valuation hypothesis. Thus this
direct proof supplies condition 3 of Theorem 4.3 for the deformed phases.
For \(A=c=1\), Paper V already proves the relative claim in Corollary 14.3.

The eight-component system and its E-function estimates in the same
source give a system with its only possible finite pole at zero.
Specialized edge reduction involves only powers of \(1/z\), so the
boundary vector generates the full face field at each \(\xi\ne0\).
Apply the Siegel–Shidlovskii theorem as stated in
[Beukers, Theorem 1.1](https://arxiv.org/html/math/0405549v1) to the boundary vector and to the combined vector. Paper V's argument in
Section 12 shows that the difference of the numerical transcendence
degrees is two, which is exactly the claimed relative independence.

## Theorem: Polynomial normal form at one scale

Under the same hypotheses, every polynomial numerical relation
over \(k\) among finitely many of the values \(I(P)\), marked edge integrals
and vertex exponentials follows from linearity, polynomial twisted Stokes
on \(T\), the formal compact affine-line relations of Paper III on the
boundary, and multiplication.

More precisely, let \(\mathcal A_\partial\) be the subalgebra generated
by the specified boundary symbols in the ambient formal compact
affine-line algebra of [Paper III, Definition 1.1 and Theorem 1.2](https://hexagonmath.org/pdf/2611.00738v1).
A pulled-back polynomial one-form on an affine edge gives a polynomial
marker and algebraic endpoints. Line relations may be proved in that
ambient algebra, including its permitted changes of variables. Its
evaluation on \(\mathcal A_\partial\) is injective, with image the boundary
value ring and fraction field \(K_\partial\).

Set \(h=1/\xi\), \(D_X=h\partial_X+3(c-X^2)\) and
\(D_Y=h\partial_Y+2AY\). First eliminate positive \(Y\)-degree using \(D_Y\),
then eliminate \(X\)-degrees at least two using \(D_X\). These leading-term
eliminations give
\[
 P=a_P+b_P X+D_X R_P+D_Y S_P,\qquad
 I(P)=a_PM_0+b_PM_1+h\int_{\partial T}e^{\xi q}(R_P\,dY-S_P\,dX).
\]
The second identity is twisted Stokes on the original chain and retains
the oriented boundary. Both eliminations are polynomial and work at
every allowed scale. Any two certificates give the same reduced
expression after boundary formal relations: their difference evaluates
to zero, so the interior coefficients vanish by relative independence
and the remaining boundary term vanishes by Paper III.

Write \(C_P\in\mathcal A_\partial\) for the boundary term. In a polynomial
relation replace each \(I(P)\) by \(C_P+a_PU_0+b_PU_1\). This gives a
polynomial in \(\mathcal A_\partial[U_0,U_1]\), whose evaluation at
\((M_0,M_1)\) is injective by the previous claim. If the original relation
vanishes, each reduced coefficient vanishes in \(\mathcal A_\partial\).
This gives a presentation by the displayed Stokes identities and the
boundary rules, and identifies the numerical algebra with a polynomial
ring in two variables over the boundary value ring. The same argument
applies to any compact polynomial two-chain for which Paper V verifies
relative algebraic independence: the edge maps are polynomial, and
its Laurent Stokes representatives give the corresponding polynomial
ring with the rank of the interior module.

For a finite packet of marks \(P_1,\ldots,P_N\), over the **value field**
\(K_\partial\) the relation ideal is generated by
\[
 \sum_j v_j\bigl(Z_j-C_{P_j}(\xi)\bigr),\qquad
 \sum_j v_ja_{P_j}=\sum_j v_jb_{P_j}=0 .
\]
Indeed translation by the boundary constants and an invertible linear
change of the \(Z_j\) reduce the map to a projection onto independent
linear forms in \(U_0,U_1\). In particular the relative transcendence
degree is the rank of the rows \((a_{P_j},b_{P_j})\).

For the original \(A=c=1\), the marks \(1,\ell\), where
\(\ell=(1-2X-2Y)/4\), have independent rows, so \(J_0,J_1\) generate the
interior polynomial ring over the boundary ring. Each individual
\(J_k=I(\ell^k)\) is transcendental over \(K_\partial\) by the
[all-index resultant](../../../unpublished/elliptic-factorial-moments/main.tex).
For an example of a dependent subpacket, the unscaled marks \(4\ell\)
and \(16\ell^2\) have rows \((1,-2)\) and \((5-2h,-4)\). At \(\xi=2/3\)
the second row is twice the first, so \(J_2-\tfrac12J_1\) is a boundary
value, with its expression given by the same twisted Stokes identity.

## Theorem: Joint comparison at several scales

For finitely many triples \((A_i,c_i,\xi_i)\) in the ranges above, let
\[
  \delta_i=4\xi_i c_i^{3/2},\qquad
  \epsilon_i=4\xi_i(c_i-A_i/3+A_i^2/9)^{3/2}.
\]
Suppose \(\delta_i\ne\pm\delta_j\) for \(i\ne j\) and
\(\delta_i\ne\pm\epsilon_j\) for all \(i,j\).
Then the two interior values from each triple are jointly algebraically
independent over the field of all their marked edge values and vertex
exponentials. The polynomial presentation above holds for their union,
with two interior variables per triple and the common formal boundary
ring. In particular this covers the original \(A=c=1\) at any finite
set of distinct positive rational scales. There
\(\epsilon_j/\delta_j=7\sqrt 7/27\) is irrational.

For the proof use a common deformation variable \(z\), with phase
\(\xi_i q_i\) for the \(i\)-th system, and specialize at \(z=1\).
Let \(H_i\) be its rank-two homogeneous interior module. Its adjoint
has exponential parts with coefficients \(0,\pm\delta_i\) at infinity.
Fix \(i\), and use a joint auxiliary system formed from the closed
boundary systems of all triples and the actual interior columns of
all triples other than \(i\) with their forcing. Let \(N^{(i)}\) be the
\(\mathbb C(z)\)-span of its actual functions. Its differential module
before taking actual solutions is block triangular. Its diagonal
modules are endpoint exponentials and the constant, the rank-one
vertical blocks, the rank-two sloping blocks, and the rank-two
\(H_j\) for \(j\ne i\).

Here the argument of [Paper V, Proposition 9.4](sources/long-le-blanc-2612.00057v1.pdf)
applies to the enlarged auxiliary category as follows. If
\(\operatorname{End}_0(H_i)\) were in that category, the auxiliary
Galois group would surject onto its projective group \(\mathrm{PGL}_2\).
The unipotent radical acts trivially on this quotient. The joint
semisimplification has a faithful representation in the product of the
general linear groups on the simple constituents of the diagonal
modules. In its reductive Lie algebra, the quotient onto
\(\mathfrak{sl}_2\) comes from one simple ideal. This ideal is invariant
under the full group, since it is the unique simple ideal mapping
nontrivially to the quotient. Project it to the endomorphisms of a
simple constituent on which it acts nontrivially. Such a constituent
exists by faithfulness, and it has rank two because a rank-one factor
cannot detect a simple ideal. The projection is equivariant for the
full group and identifies the three-dimensional ideal with the
trace-free endomorphisms of that constituent. Thus the interior
adjoint and that constituent's adjoint would be isomorphic as
differential modules.

A rank-two constituent must be an entire rank-two diagonal block.
For a sloping block its exponential parts are the critical values of
the scaled cubic by the one-variable face calculation of Paper V,
Section 9. For \(H_j\) they are the critical values of the scaled
interior phase. The respective adjoint differences are therefore
\(\pm\epsilon_j\) or \(\pm\delta_j\). Formal exponential parts are
invariant under isomorphism by Paper V, Corollary 9.3. The two
noncollision conditions exclude both possibilities.

The \(i\)-th actual interior column is nonzero modulo its own boundary
span by the vertical-edge proof above, so that its span together with
its own boundary, modulo that boundary, is the irreducible module
\(H_i\). If its entries were all in \(N^{(i)}\), that quotient and hence
its adjoint would be in the auxiliary tensor category. This contradicts
the exclusion just proved. Theorem 4.3 now gives algebraic independence
of the \(i\)-th pair over the field generated by all the boundary
functions and all the other interior columns. Applying this for each
\(i\) gives joint independence over the boundary field. To see the
last implication, any nonzero relation would have one using a
minimal nonempty subset of columns. Its coefficients as a polynomial
in one such column cannot all vanish on the other columns by minimality.

The auxiliary vectors and the combined vector are again E-function
vectors, with their only possible finite system pole at zero. At
\(z=1\) the Siegel–Shidlovskii theorem transfers the difference of the combined and
boundary transcendence degrees, now twice the number of triples.
Each edge belongs to Paper III's same ambient formal algebra after
absorbing its scale into its phase. Applying the Stokes substitution
to the whole family then proves the stated joint presentation.

## Further scope

Paper III is an elementary polynomial presentation theorem for its compact
affine-line algebra. The proof here extends that presentation to the
specified two-dimensional packet and to unions satisfying explicit noncollision
conditions. Paper V v3 uses a different joint-column argument in
[Theorem 13.1](https://hexagonmath.org/pdf/2612.00057v3) for two chains
with the same phase. At the resonant shape \(A=3\), the slope phase in
\(u=X-1\) is \(-u^3+3cu+3c-1/4\). For the slope marks \(1,u\) the
homogeneous matrix has the same off-diagonal entries as the interior
matrix. Its two diagonal entries exceed the interior ones by
\(3c-1/4+1/(2z)\), from the one-variable Stokes reduction. The two
homogeneous systems therefore differ by a rank-one twist and have
isomorphic adjoints. To determine relations there one must use the
actual forcing, which includes the vertical Gaussian period.

The higher transverse powers proposed in “Scan Research Gaps” are a
separate test of the method. For the unperturbed phase
\(X-X^d/d+2Y^r\) with even \(r>2\), the interior critical points
have \(Y=0\) and a zero \(YY\) Hessian entry. The Morse input of Paper V
therefore fails. A perturbation that splits the critical points would
need a new comparison and a proof that it survives the degenerate
specialization. The original [Kontsevich–Zagier conjecture and its
exponential extension](https://www.ihes.fr/~maxim/TEXTS/Periods.pdf)
also include ordinary periods at zero phase and noncompact exponential
periods. Numerical comparison for those broader settings needs
additional arithmetic input.
