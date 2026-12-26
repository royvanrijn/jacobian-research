# Interpolation of conjugate scalar moments in partial degrees (16,24)

Suppose a characteristic-zero planar Keller pair of partial degrees
\(16,24\) is noninvertible. Use the
[axial normalization and scalar fields](PLANAR_AXIAL_GALOIS.md).
Thus \(A\) is an algebraic monic representative of the squarefree
factor in \(h=A^{28}\), of degree \(r=2s\ge12\). Put
\[
  k=\mathbb Q(\text{coefficients of } A),\qquad
  K=k(\mu_5,\text{roots of }A),\qquad \zeta=\zeta_{17}.
\]
Write \(N\) for the field of the five normalized scalar classes,
\(f_i\) for their nonzero leading coefficients and
\(\mathcal L=N(\mu_5,\zeta,(f_i/f_1)^{1/17}:1\le i\le5)\).
Let \(F_4\) denote the unique quartic subfield of \(\mathbb Q(\zeta)\).

**Theorem PlanarAxialQuarticField.**
At least one of the following holds.

1. \(F_4\subset K\).
2. Some \(f_i/f_j\), \(i\ne j\), is a seventeenth power in
   \(KN(\zeta)\). This requires \(17\mid[K:\mathbb Q]\) and
   \(17\) dividing every residue degree in \(K\) above \(5441\).
   It is impossible if \(K/\mathbb Q\) is abelian.

If the second alternative fails and \(e=[K(\zeta):K]\) is
\(4\) or \(2\), the scalar data at all roots belong to one
normalized class. At least \(2(e-1)\) distinct phases must occur.
For \(e=4\), the three most frequent phases together occur at
most \(s\) times.

**Theorem PlanarAxialPermutationRank.**
Let \(G\) be the Galois group acting on the roots of \(A\)
over \(k\mathcal L\). If it is transitive, its rank (number of
orbits on ordered pairs of roots, including the diagonal) is
at least four, and at least five when \(5\nmid r\).
If \(17\nmid r\), then \(G\) contains no \(r\)-cycle, even
without a rank assumption.

More generally, in the fifth-root representation defined below,
every subgroup of order prime to seventeen has a repeated
irreducible constituent over \(\mathbb C\). In particular this
holds for the whole representation when \(r=12,14,16\).
These are necessary conditions. They do not exhaust the axial
covers or prove the unrestricted partial-degree bound.

The extra obstruction beyond the
[quadratic field test](PLANAR_AXIAL_GALOIS.md#restriction-on-the-field-of-the-roots)
comes from eight conjugates of a seventeenth root of unity.
Two rows of three interpolants give minors vanishing on all
\(2s\) roots. The degree bound permits a constant multiple
of \(A\) in each minor. A relation between the minors eliminates
even those constants.

## Residues over a field of definition

At a root \(a\) put \(d_a=A'(a)\). Recall the choices
\(c_a^5=1/d_a\) and
\(\nu_i=m_i\rho_i^{21}\) where \(\rho_i^{17}=f_i/f_1\) and
\(m_i\ne0\) is the corresponding scalar moment. There is a vector
\[
    v_a=\nu_{i(a)}t_a,\qquad t_a=\zeta^{j(a)}
\]
in the [residue subspace](PLANAR_AXIAL_GALOIS.md#the-residue-subspace)
\[
 \mathcal W=\{x\in\mathbb C^r:\ \sum_a a^j c_a x_a/d_a=0
                                      \text{ for }0\le j\le s-2\}.
\]
Equivalently \(x\in\mathcal W\) precisely when \(c_a x_a\)
interpolates in degree at most \(s\), by expansion of the
interpolant divided by \(A\) at infinity.

Let \(D\) be a number field and let
\(v\in\mathcal U\subseteq\mathcal W\) with \(\mathcal U\) a
complex linear subspace defined by equations over \(D\).
Suppose
\[
 e=[D(\zeta):D]\ge2,\qquad
 f_i/f_j\notin(DN(\zeta)^\times)^{17}\quad(i\ne j).             \tag{1}
\]
We prove that \(e\le4\), together with the phase restrictions
of the field theorem.

The \(\nu_i\) are independent over \(DN(\zeta)\) by the
[distinct characters of the radical extension](PLANAR_AXIAL_GALOIS.md#separation-at-a-second-prime).
This uses only the nonpower condition. Write
\(H=\operatorname{Gal}(D(\zeta)/D)\subseteq(\mathbb Z/17)^\times\).
On the direct sum of the spaces \(\nu_i D(\zeta)\) we may
project to any one summand, divide by \(\nu_i\), and apply any
\(u\in H\). These maps are \(D\)-linear. Applied entrywise to
\(v\), they give in \(\mathcal U\) all vectors
\[
                (\mathbf 1_{i(a)=i} t_a^u)_a.                 \tag{2}
\]
No automorphism moving roots of \(A\) is needed here.

By interpolation every nonzero vector in \(\mathcal W\) has at
least \(s\) nonzero entries. On any given set of \(s\) entries
the subspace of vectors supported there has dimension one,
since the interpolant must vanish on the complementary \(s\)
roots. Two occurring classes would therefore have \(s\) roots
each. As \(1,-1\in H\), (2) forces \(t_a^2\) constant on each
class, and hence \(t_a\) constant there. Both group indicators
belong to \(\mathcal W\), which is impossible by the
[two-group ramification argument](PLANAR_AXIAL_GALOIS.md#why-separated-groups-are-impossible).
That argument needs only the two indicators and constant scalar
data on each group. Thus exactly one class occurs.

Let \(b\) be the number of distinct phases in this class.
If \(b=1\), the [nonconstant moment theorem](PLANAR_SCALAR_RAMIFICATION.md)
gives a contradiction. If \(b=2\), the two powers \(1,-1\)
separate the two indicators, again impossible. Thus \(b\ge3\).

## The three minors

Suppose \(e\ge8\). Then \(H\) contains
\(H_0=\langle 2\rangle=\{\pm1,\pm2,\pm4,\pm8\}\) modulo 17.
For \(u\in H_0\) let \(P_u\) be the polynomial of degree at most
\(s\) taking values \(c_a t_a^u\) at the roots of \(A\).
For \(d\in H_0\) consider
\[
        \begin{pmatrix}
          P_{-2d}&P_d&P_{-d}\\
          P_d&P_{4d}&P_{2d}
        \end{pmatrix}.                                      \tag{3}
\]
At \(a\) the second row is \(t_a^{3d}\) times the first.
Every minor thus equals a constant times \(A\), including the
possibility of zero.

The first row consists of three linearly independent polynomials.
Indeed, divide its evaluations by \(c_a t_a^{-2d}\) to get
\(1,x^3,x\) with \(x=t_a^d\). There are at least three distinct
such \(x\). A nonzero polynomial in this span vanishing at
three of them would be cubic with those three roots summing
to zero. This is impossible by the seventeenth cyclotomic
polynomial, since the sum has three terms. This instance of
the Fourier minor property can also be read from
[Chebotarev's theorem in Tao, Lemma 1.3](https://arxiv.org/pdf/math/0308286v6).

The alternating sum of the three first-row entries times their
complementary minors vanishes by a determinant with a repeated
row. Divide by \(A\). Independence forces the three constants
to vanish. In particular
\[
                    P_d^2=P_{-2d}P_{4d}\qquad(d\in H_0).
\]
At any finite point take the maximum order of vanishing among
the eight nonzero polynomials. If attained at \(d\), it is also
attained at \(-2d\) and \(4d\) by this equality. Since
\(-2=2^5\bmod17\) generates \(H_0\), all eight orders agree.
This holds at every point, so all eight polynomials are
proportional, contradicting independence. This proves \(e\le4\).

For \(e=2,4\), if \(b\le e\) all group indicators belong to
\(\mathcal U\) by the invertible Fourier minor on any \(b\)
frequencies in \(H\), already impossible. Here and below the
minor property follows directly by dividing the alternant
\(\det(X_i^{u_j})\) by the Vandermonde, with distinct exponents
represented in \([0,16]\). The quotient is an integral polynomial
and at all ones has value
\(\prod_{j<l}(u_l-u_j)/(l-j)\), by expanding in \(X_i-1\)
and taking the first nonzero homogeneous part. This is a unit
modulo 17. Evaluation at distinct seventeenth roots reduces
to this value modulo \(1-\zeta\), so the determinant is nonzero
in characteristic zero.

When \(b>e\), a nonzero combination of the \(e\) rows (2) can
be chosen to vanish on the \(e-1\) most frequent phases. It
remains nonzero on every other phase by the same minor property.
Thus the top \(e-1\) frequencies together account for at most
\(s\) roots, whereas their count is at least \(2s(e-1)/b\).
This gives \(b\ge2(e-1)\).

## Applying the field test

Adjoining the \(c_a\) to \(K\) has degree a power of five.
It does not change \([K(\zeta):K]\), a power of two, or make
a nonpower in \(KN(\zeta)\) a seventeenth power, by taking
norms. Use \(D=K(c_a:A(a)=0)\) and \(\mathcal U=\mathcal W\).
In the absence of the radical alternative, the argument above
forces \([K(\zeta):K]\le4\), which is equivalent to
\(F_4\subset K\) by cyclicity. The divisibility tests in the
radical alternative follow from the
[split prime 5441](PLANAR_AXIAL_GALOIS.md#separation-at-a-second-prime).

In fact **any** abelian number field \(D/\mathbb Q\) satisfies
the nonpower condition in (1). For \(f=f_i/f_j\), \(i\ne j\),
the calculation at \(5441\) gives a nonpower over \(N(\zeta)\).
If a seventeenth root \(\alpha\) of \(f\) lay in \(DN(\zeta)\),
the splitting field \(N(\zeta,\alpha)\) would be abelian over
\(N\), by restriction from the compositum with an abelian
extension of \(\mathbb Q\). But over \(N(\zeta)\) it has the
nontrivial translation \(\tau:\alpha\mapsto\zeta\alpha\),
since the nontrivial Galois group embeds into the group of
order seventeen. Also \(\zeta\notin N\), since \(16\) does not
divide \(120\) and \([N:\mathbb Q]\mid120\). A lift \(\sigma\)
of a nonidentity automorphism \(\zeta\mapsto\zeta^u\) over \(N\)
satisfies \(\sigma\tau\sigma^{-1}=\tau^u\ne\tau\), a contradiction.

## Multiplicity and the field of a projection

Take the splitting field of \(A\) over \(k\mathcal L\) and
adjoin all \(c_a\). The Galois group acts by the
[unitary monomial matrices](PLANAR_AXIAL_GALOIS.md#restriction-on-the-permutation-group)
\[
      T_\sigma e_a=\epsilon_{\sigma,a}e_{\sigma a},\qquad
      \epsilon_{\sigma,a}=\sigma(c_a)/c_{\sigma a}\in\mu_5 .
\]
Write \(\Gamma\) for the matrix group. It maps onto \(G\)
with diagonal kernel of exponent dividing five. In particular
\(17\nmid|\Gamma|\) if \(r<17\). Each \(T_\sigma v\) belongs
to \(\mathcal W\), by conjugating the residue equations over
\(k\mathcal L\).

For any subgroup \(B\le\Gamma\), the span
\(\mathcal U=\langle Bv\rangle_{\mathbb C}\) is invariant,
contains \(v\) and lies in \(\mathcal W\). Suppose the
representation of \(B\) has no repeated irreducible constituent.
Then \(\mathcal U\) is the sum of some of these constituents.
This follows by complete reducibility and Schur's lemma, or
by observing that the orthogonal projection commuting with
\(B\) acts by a scalar zero or one on each constituent.

Let \(D\) be generated by \(\mu_5\) and the entries of all
the individual constituent projections. Then
\[
                       D\subseteq\mathbb Q(\mu_{5|B|}).
\]
Indeed for an irreducible character \(\chi\) the projection is
\[
             \frac{\chi(1)}{|B|}\sum_{T\in B}\chi(T^{-1})T .
\]
The sum commutes with \(B\). Taking its scaled trace on each
constituent gives the claim by character orthogonality, which
also follows by averaging the group action on the space of
linear maps between two irreducibles and taking the trace.
Each character value is a sum of \(|B|\)-th roots of unity.
The projection onto \(\mathcal U\) is defined over \(D\).
For comparison, [Iverson and Mixon, Section 1.1.2](https://arxiv.org/pdf/1806.09037v3)
discuss projections from primitive idempotents in commutative
association schemes. Here the entries of the group matrices
also include the fifth roots.

As \(D\) is abelian, the field test for \(\mathcal U\) forces
\(F_4\subset D\). This is impossible when \(17\nmid |B|\),
since the two cyclotomic fields of coprime conductors have
trivial intersection by multiplicativity of Euler's function.
This proves the assertion about subgroups. In particular a lift
of an \(r\)-cycle is cyclic on any coordinate basis vector
and its \(r\)-th power is scalar in \(\mu_5\). Its eigenvalues
are distinct, so the cyclic subgroup has no repeated constituent.
Its order divides \(5r\), proving the full-cycle exclusion.

There is a second consequence even when \(17\mid |B|\).
The group \(\operatorname{Gal}(D/\mathbb Q(\mu_5))\) acts
faithfully on the individual projections, preserving their
ranks. Indeed entrywise conjugation fixes \(B\) and permutes
the primitive idempotents of its commutant. In the present
multiplicity-free situation these are exactly the individual
projections. Equivalently they are the nonzero projections
in the commutant that admit no nontrivial decomposition into
orthogonal projections. All idempotents of this commutant are
sums of individual ones. Faithfulness follows from the definition
of \(D\). The group maps onto the cyclic group of order four
of \(F_4\mathbb Q(\mu_5)/\mathbb Q(\mu_5)\).
It must thus have an element with permutation order divisible
by four. In particular **at least four constituents must have
the same dimension**, since some cycle has length divisible by four.

## The small ranks

Assume \(G\) transitive of rank \(l\) and take \(B=\Gamma\).
The complex commutant has dimension
\[
                    \sum_i m_i^2\le l ,
\]
where \(m_i\) here denote constituent multiplicities. Equality
on the left is Schur's lemma. The inequality follows because
each entry of a commuting matrix determines the entries on its
whole ordered-pair orbit up to specified factors in \(\mu_5\),
by \(T M T^{-1}=M\). Some orbits may be forced to vanish.

For \(l\le3\) all multiplicities are one with at most three
constituents, already excluded. For \(l=4\) there must be
either four distinct constituents of equal dimension or just
one constituent with multiplicity two. Both possibilities have
commutant dimension four and no invariant line, since \(r\ge12\).

In this equality case every orbit permits a nonzero entry.
On each orbit choose the representative entry to be one and
propagate it by conjugation. This is consistent because that
orbit permits a nonzero value, and different orbits impose
independent conditions. We obtain a commuting matrix \(M\)
with all entries in \(\mu_5\). Modulo \(1-\zeta_5\) it becomes
the all-ones matrix. Hence its characteristic polynomial reduces
to
\[
                           X^{r-1}(X-r).
\]
If \(5\nmid r\), the root \(r\) is simple modulo five, so
\(M\) has a simple eigenvalue in characteristic zero. For
example, factor the monic polynomial over a number field and
reduce its integral roots at a place above \(1-\zeta_5\).
Exactly one root counted with multiplicity reduces to \(r\).
The corresponding complex eigenspace is an invariant line.
This contradiction proves the rank assertion.
