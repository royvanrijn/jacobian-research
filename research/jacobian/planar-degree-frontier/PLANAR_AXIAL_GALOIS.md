# Galois restrictions on the axial roots in partial degrees (16,24)

Take a hypothetical noninvertible characteristic-zero planar Keller
pair of partial degrees \(16,24\). Write \(A\) for an algebraic
monic representative of the squarefree factor in \(h=A^{28}\),
and \(r=2s=\deg A\). We have \(s\ge6\) by the
[ten-root exclusion](PLANAR_SCALAR_RAMIFICATION.md).
The [tree correspondence](PLANAR_AXIAL_TREE_CLASSES.md#counting-the-axial-covers)
gives finitely many affine classes at each \(r\).
Algebraic representatives exist by centering and fixing one
nonzero coefficient below the leading one, leaving only finitely
many choices over the algebraic closure. The resulting finite
system is over \(\mathbb Q\). One may change to any such
representative and then renormalize the Keller outputs.

Let \(N\) be the field of the five normalized scalar classes,
and \(f_i\) the five nonzero leading coefficients from the
[scalar scaling formulas](PLANAR_DERIVATIVE_CLASSES.md#the-field-of-the-moment-ratios).
Fix a primitive seventeenth root of unity \(\zeta\). Define the
constant field
\[
  \mathcal L=N\big(\mu_5,\zeta,(f_i/f_1)^{1/17}:1\le i\le5\big).
\]
Write \(k=\mathbb Q(\text{coefficients of }A)\) and
\(K=k(\mu_5,\text{all roots of }A)\).

**Theorem PlanarAxialGaloisRestriction.**
The group of the splitting field of \(A\) over \(k\mathcal L\)
cannot be doubly transitive on its roots. In particular the
Galois group of \(A\) over \(k\) cannot contain the alternating
group on the \(r\) roots.

**Theorem PlanarAxialFieldRestriction.**
At least one of the following must hold.
1. \([K(\zeta):K]<16\).
2. Some \(f_i/f_j\), \(i\ne j\), is a seventeenth power
   in \(KN(\zeta)\).

In particular if the first alternative fails, then
\(17\mid[K:\mathbb Q]\) and every place of \(K\) above \(5441\)
has residue degree divisible by seventeen. These constraints
are necessary for every root count. No assertion that arbitrary
axial fields avoid both alternatives is used.

The two proofs use the same obstruction. When the residue
equations separate the scalar data, either a small group of
roots supports a nontrivial Vandermonde relation or two equal
groups force a single Laurent parameter. The latter case
violates ramification on the double cover. For the group
theorem it suffices to separate the data over a small field
of definition of an invariant subspace.

## The residue subspace

Embed the algebraic data into \(\mathbb C\). At each root \(a\)
put \(d_a=A'(a)\). By [residue compatibility](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#compatibility-between-different-high-roots),
\(C_a^5d_a\) is a nonzero constant. Divide all \(C_a\) by
one fifth root of this constant to obtain algebraic numbers
\(c_a\) satisfying \(c_a^5=1/d_a\).
Consider the complex vector space
\[
    \mathcal W=\left\{v:\ \sum_a a^j c_a v_a/d_a=0
                       \quad(0\le j\le s-2)\right\}.
\]
It has dimension \(s+1\) and every nonzero vector in it
has support of size at least \(s\), by the Vandermonde matrix
on the distinct roots. It contains the vector of scalar moments
after division by any common nonzero factor.

Specifically, choose \(\rho_i^{17}=f_i/f_1\) with \(\rho_1=1\),
and write \(m_i\in N^\times\) for the five representative
moments. Put \(\nu_i=m_i\rho_i^{21}\).
The scaling rule gives one vector \(v\in\mathcal W\) with
\[
             v_a=\nu_{i(a)}\zeta^{j(a)},\qquad 0\le j(a)<17 .
\]
Indeed the seventeenth powers of the local scales are a common
multiple of the \(f_i\). Take out a common scale, then raise
to the twenty-first power to obtain the displayed expression.
This determines the normalized scalar polynomials within each
group of fixed \((i(a),j(a))\), since seventeen is prime to
twenty-one. All coordinates of \(v\) lie in \(\mathcal L\).

## Separation at a second prime

The [checker](verify_scalar_separation.py) gives five solutions
over \(\mathbb F_{5441}\) in the gauge of the
[five scalar lifts](PLANAR_TWO_ROOT_LAURENT_MATCHING.md#matching-the-middle-coefficient).
It checks the equation
\(EF+2tEF'-3tE'F=1\), the degrees and normalizations,
and rank seventeen of the coefficient Jacobian at each point.
The degree-17 coefficient is identically zero. Thus all five
lift to \(\mathbb Q_{5441}\) by successive linear solves.
They exhaust the fixed gauge by the scalar count. In the
order of the checker the residues of \(f_i^{320}\) are
\[
                   1190,\quad2670,\quad2609,\quad5126,\quad3340 .
\]
They are distinct and \(5441-1=17\cdot320\). Consequently
\(N(\zeta)\) embeds into \(\mathbb Q_{5441}\), and no quotient
of different \(f_i\)'s is a seventeenth power in \(N(\zeta)\).
The field \(N\) is Galois, so the same test works at every
place above this prime, allowing permutation of the lifts.

Call a number field \(D\) suitable for the following argument
if
\[
 [D(\zeta):D]=16,\qquad
 f_i/f_j\notin (DN(\zeta)^\times)^{17}\quad(i\ne j).            \tag{1}
\]
The second condition holds whenever \(17\nmid[D:\mathbb Q]\).
Indeed \(DN(\zeta)/N(\zeta)\) has degree dividing
\([D:\mathbb Q]\) since \(N(\zeta)/\mathbb Q\) is Galois.
A field extension of degree prime to seventeen cannot make
such a quotient a seventeenth power, by the norm.
It also holds if just one place of \(D\) over \(5441\) has
residue degree \(e\) prime to seventeen. Adjoining \(N(\zeta)\)
does not enlarge the completion there. In the residue field
the character values above are raised to
\(1+5441+\cdots+5441^{e-1}\equiv e\bmod17\) and stay distinct.

For such \(D\), the only \(D\)-linear relations among the
85 entries \(\nu_i\zeta^j\) are the five sums over all phases
of a fixed \(i\) and their linear combinations.
In fact the \(\nu_i\) are linearly independent over
\(DN(\zeta)\). They are eigenvectors in the splitting field
of the seventeenth roots, with distinct characters because
their ratios have seventeenth powers
\((m_i/m_l)^{17}(f_i/f_l)^{21}\) which are not seventeenth
powers in the base for \(i\ne l\). Use the
[character independence argument](PLANAR_DERIVATIVE_CLASSES.md#separating-the-residue-sums).
Within each class the minimal polynomial of \(\zeta\) over \(D\)
is \(1+X+\cdots+X^{16}\) by (1).

## Why separated groups are impossible

Suppose \(v\) belongs to a complex subspace
\(\mathcal U\subseteq\mathcal W\) defined by linear equations
over a field \(D\) satisfying (1). Applying a \(D\)-linear
functional on the span of the 85 entries to every coordinate
of \(v\) preserves the equations for \(\mathcal U\).

If all seventeen phases of some class occur, take the
functional giving \(1,-1\) on the two least frequent phases
and zero on everything else. It respects all five sums. Its
nonzero vector is supported on at most \(2r/17<s\) roots,
impossible. Thus each occurring class has an absent phase.
For any occurring entry we can now give it value one and
its absent phase value minus one, and give every other entry
value zero. This puts each group indicator in \(\mathcal W\).
Every group has size at least \(s\). One group is impossible
by the [nonconstant moment theorem](PLANAR_SCALAR_RAMIFICATION.md).
Only two groups of size \(s\) remain.

Write \(A=B E\) for the monic factors on the two groups.
Since the indicator of the first belongs to \(\mathcal W\),
the \(s-1\) moment rows on its \(s\) roots give
\(c_a/d_a\) proportional to \(1/B'(a)\) there. The second
group gives the same conclusion with the factors exchanged.
For nonzero constants \(\lambda,\mu\) this means
\[
      C_a=\lambda E(a)\ (B(a)=0),\qquad
      C_a=\mu B(a)\ (E(a)=0).
\]
In particular \(T=\lambda E+\mu B\) has degree at most \(s\)
and interpolates all \(C_a\).

Use [the double-cover chart](PLANAR_SCALAR_RAMIFICATION.md#a-single-function-on-the-double-cover)
with this \(T\). On \(S^2=A\) put
\[
                  \eta_1=\lambda E/S,\qquad \eta_2=\mu B/S .
\]
Their product is \(\lambda\mu\). Each has simple poles on
its own group and simple zeros on the other. They are regular
and nonzero over infinity. In the parameter \(w=S/C_a\) on
group \(i\), \(\eta_i=w^{-1}+O(w)\) with odd powers only.
The substituted \(P\) has expansion
\[
               w^{-2}p_i^*+w^{-1}U_a+V_a+O(w)
\]
where the monic scalar polynomial \(p_i^*\) is common to
the group. The even part of \(P\) minus
\(\eta_1^2 p_1^*+\eta_2^2 p_2^*\) is regular everywhere
coefficientwise in \(z\), hence constant on the curve.
Within each group, the \(V_a\)'s thus agree modulo multiples
of the common \(p_i^*\). The same four-column rank argument
as in the double-cover chart applies separately to the two
groups. It gives \(U_a=U_i^*\) on group \(i\). Subtracting
\(\sum_i(\eta_i^2 p_i^*+\eta_i U_i^*)\) now leaves a polynomial
in \(z\) constant on the curve.

It follows that \(P\) is Laurent polynomial in \(\eta_1\)
with polynomial coefficients in \(z\). The function \(\eta_1\)
has degree \(s\) on the double cover of genus \(s-1\), hence
ramification degree \(4s-4\). Its simple zeros and poles
are unramified. The two points over infinity account for
at most \(2s-2\). At a remaining ramification point over a
finite \(y\) off \(A=0\) the \(y\)-derivative of \(P\) at
fixed \(z\) vanishes identically in \(z\). Taking a root of
\(P_z\) contradicts the nonzero bracket there, as in the
one-group argument.

We have proved that **no subspace of \(\mathcal W\) defined
over a field satisfying (1) can contain \(v\)**.

## Restriction on the field of the roots

If neither alternative in the field theorem holds, \(K\)
satisfies (1). Adjoining all \(c_a\) to \(K\) has degree
a power of five since \(\mu_5\subset K\). It preserves the
cyclotomic degree sixteen by coprimality. It also preserves
the second condition by the norm argument after adjoining
\(N(\zeta)\). But \(\mathcal W\) itself is defined over
\(K(c_a:A(a)=0)\), and contains \(v\). This contradiction
proves the field theorem, including its numerical consequences
by the second-prime calculation.

## Restriction on the permutation group

Suppose the group over \(k\mathcal L\) is doubly transitive.
Extend the splitting field by the \(c_a\). This is still Galois
over \(k\mathcal L\) because it contains \(\mu_5\) and all the
roots of the conjugate binomials. Each automorphism \(\sigma\)
acts by
\[
                 \sigma(c_a)=\epsilon_{\sigma,a}c_{\sigma a},
                       \qquad \epsilon_{\sigma,a}\in\mu_5 .
\]
The matrices \(T_\sigma e_a=\epsilon_{\sigma,a}e_{\sigma a}\)
form a unitary representation, since \(\mu_5\) is fixed.
Applying \(\sigma\) to the moment equations and using that
it fixes \(v_a\) gives \(T_\sigma v\in\mathcal W\).
Thus the complex span of these vectors is an invariant
subspace \(\mathcal U\) contained in \(\mathcal W\).

We give the field-of-definition calculation explicitly.
For comparison, [Iverson and Mixon, Lemma 1.1](https://arxiv.org/pdf/1806.09037v3)
uses double transitivity for the equal-angle property of
complex lines. Here the actual fifth roots in the monomial
matrices control the field of a projection, without any
assumption that the projected coordinate lines are distinct.

Let \(\Pi\) be the orthogonal projection onto \(\mathcal U\).
It commutes with the \(T_\sigma\). Hence its diagonal is the
constant \(\alpha=\dim\mathcal U/r\), strictly between zero
and one. Its off-diagonal entries are all fifth-root multiples
of one another by transitivity on ordered distinct pairs.
They cannot vanish since a scalar projection is zero or the
identity. As \(\Pi\) is Hermitian, an entry and its conjugate
have ratio in \(\mu_5\). Multiplying by an appropriate fifth
root makes the entry real, since squaring permutes \(\mu_5\).
Write
\[
           \Pi=\alpha I+\beta W,\qquad \beta\in\mathbb R^\times,
\]
where \(W\) has diagonal zero and off-diagonal entries in
\(\mu_5\). Idempotence gives
\[
   \beta^2=\frac{\alpha(1-\alpha)}{r-1},\qquad
   (1-2\alpha)W_{ij}=\beta(W^2)_{ij}\quad(i\ne j).
\]

If \(\alpha\ne1/2\), these equations put \(\Pi\) over
\(\mathbb Q(\mu_5)\). If \(\alpha=1/2\), they put \(\Pi\)
over \(\mathbb Q(\mu_5,\sqrt{r-1})\), and each off-diagonal
entry of \(W^2\) is a vanishing sum of \(r-2\) fifth roots.
Thus \(5\mid r-2\) by the fifth cyclotomic polynomial.

In either case this field \(D\) has degree dividing eight
and intersects \(\mathbb Q(\zeta)\) only in \(\mathbb Q\).
Indeed a nontrivial intersection would contain the unique
quadratic subfield \(\mathbb Q(\sqrt{17})\) of the cyclic
degree-sixteen field. The only possible quadratic subfields
of \(D\) are generated by square roots of \(5,r-1,5(r-1)\),
using the unique quadratic subfield of \(\mathbb Q(\mu_5)\).
In the second case \(r-1\equiv1\bmod5\) excludes square
classes \(17\) and \(85\) for \(r-1\), since \(17\) is a
nonsquare modulo five. Thus \(D\) satisfies (1). The defining
equations \(\Pi x=x\) contradict the subspace obstruction.

Finally, \(\mathcal L/\mathbb Q\) is Galois. It is generated
by the Galois field \(N\), roots of unity and the seventeenth
roots of all leading-coefficient ratios. Its group has an
abelian normal subgroup over the compositum of \(N\) and the
cyclotomic fields, and the quotient embeds into a product of
a subgroup of \(S_5\) and an abelian group. No subgroup of
this group has a simple quotient isomorphic to \(A_r\)
for \(r\ge12\). Indeed any map onto such a group would kill
the abelian normal subgroup and then the kernel of projection
to \(S_5\), which would leave a group of order at most 120.
If the group over \(k\) contains \(A_r\), the normal subgroup
remaining after adjoining \(\mathcal L\) therefore still
contains \(A_r\), by simplicity. This gives double transitivity,
a contradiction. The theorem concerns the Galois action on the
roots of the axial polynomial, distinct from the monodromy of
the rational map \(U^2/A^5\).

## Replay

Run `python3 verify_scalar_separation.py` in this directory.
The internal replay used Python 3.12.3, SymPy 1.14.0 and
python-flint 0.9.0. All five simple points and the distinct
power residues are checked by direct substitution and matrix
rank. The points can be obtained from the degree-35 first block
of the [Laurent calculation](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md#excluding-both-exact-laurent-polygon-systems)
by setting the penultimate coefficient of the monic septic to
one. The other steps are written proofs.
