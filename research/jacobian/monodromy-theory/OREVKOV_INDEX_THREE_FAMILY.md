# The family of G and H, and the profile at twenty-seven sheets

The [rulings for G and H](OREVKOV_TWENTY_ONE_RULINGS.md) are two
members of one family. Through 120 sheets it has forty-one labels.
Each reduces in the same way to a pair of polynomials on a Hirzebruch
chart. The polynomial lemma is a separate exact calculation for each
member. It is done for G and H there and for one further member here.

**Theorem (the profile at twenty-seven sheets).** No complex plane
Orevkov map has as its actual boundary data the label
\[
\begin{aligned}
 &(n,m,d_H,n_1,m_1,n_2,m_2)=(2,1,1,1,27,1,5),\\
 &(d_R,d_D,d_2,d_Q)=(9,13,4,85),\qquad
 (i_D,k_R,k_D,i_Q,k_Q,i_2,k_2,i_\Lambda)=(1,3,2,5,22,1,1,2).
\end{aligned}
\]

The geometric reduction is a written argument, which repeats that of
G. The lemma is an exact computer calculation. This is an internal
result, with no independent replay or external review.

## The labels

Use the notation of the [finite calculation](OREVKOV_SMALL_BOUNDARY_DATA.md).
Consider the labels with
\[
 n=2,\qquad m=d_H=1,\qquad n_1=n_2=1,\qquad i_D=i_2=1,\qquad k_2=1
\]
that pass the coprimality tests. Through \(N=120\) there are forty-one.
The first is \(S(1)\) at nine sheets. All have \(k_R=3\). Put
\[
 k_D=3a-1,\qquad d_D=3n_0+1 .
\]
Then
\[
 d_R=n_0(3a-1)+a,\qquad d_2=3a+1,\qquad t_Q=d_Q/i_Q=(3a+1)n_0+a,
 \qquad N=3d_R .
\]
The forty-one pairs \((a,n_0)\) are distinct, with \(1\le a\le10\).
G is \((1,3)\), H is \((2,1)\), \(S(1)\) is \((1,1)\), E at fifteen
sheets is \((1,2)\) and the label of the theorem is \((1,4)\). The
members with \(a=1\) are the family \(N=6j+3\) of
[Adachi IV, Section 6.4](sources/adachi-2612.01169v1.pdf), with
\(j=n_0\).

## The reduction

**Proposition (uniform reduction).** Let an Orevkov map have one of
the forty-one labels as its actual data, with parameters \((a,n_0)\).
Then there are polynomials
\[
 P=xy^3+\cdots,\qquad Q=x^ay^{3a-1}+\cdots
\]
of degrees \(3,\ 3a-1\) in \(y\) and weighted degrees \(d_D,\ d_R\)
for the weights \(\operatorname{wt}(x,y)=(1,n_0)\), with coprime
leading polynomials in \(Y=y/x^{n_0}\), such that \(J(P,Q)\) satisfies
condition (1) of the [branch at infinity](OREVKOV_TWENTY_ONE_RULINGS.md#the-branch-at-infinity)
with \((\mu,\nu)=(d_2,t_Q)\). In particular its constant term is not
zero.

*Proof.* Follow the argument for G and H. The hypotheses on indices
used there are the ones displayed above, and \(d_H+n=3<d_D\).

*Fans.* The first interior ray of the cone from \(w=(d_D,d_R)\) to
\(b=(0,-1)\) is \((3,k_D)\), since \(3d_R-k_Dd_D=1\). The others are
\((2,2a-1)\) and \((1,a-1)\). So the arm is \(A_1,A_2,A_3\) with
squares \(-(n_0+1),-2,-2\). The connector and the outer twig are the
minimal subdivisions of the cones from \((1,0)\) to \((d_2,t_Q)\) in
the lattice \(i_Q\mid j\) and from \((d_2,d_Q)\) to \((0,1)\). The
divisors of \(P\) and \(Q\) give \(T^2=V^2=-1\), the branch at \(T\)
toward \(V\) has determinant one and the tree without \(B\) has
determinant \(-3\).

*Contraction.* The curve \(V\), the connector and the twig contract
to a smooth point. On the resulting surface \(Z\) the boundary is
\(T\cup A_1\cup A_2\cup A_3\cup B\), with \(T^2=0\), \(BT=\mu=d_2\)
and \(BA_i=0\). The branch of \(B\) at \(T\) has multiplicity \(\mu\)
equal to its intersection number with \(T\). Its multiplicities at
the infinitely near points are those of the Euclidean algorithm for
\((\mu,\nu)\). They do not increase along the branch. So \(\mu\)
occurs \(\lfloor\nu/\mu\rfloor\) times and the next one is the
remainder. By the [reading of the exponent](OREVKOV_TWENTY_ONE_RULINGS.md#the-surface-with-five-boundary-curves)
given for G and H, which needs no free centres, the first exponent
not divisible by \(\mu\) is \(\nu\). Since \(\gcd(\mu,\nu)=1\) and
\(\nu>\mu\) there is one characteristic pair \((\mu,\nu)\). Adjunction
holds on \(T\) and the arm, the boundary of \(Z\) is unimodular, the
arithmetic genus of \(B\) equals the delta invariant of that branch,
and \(B^2=a\) on the surface with normal crossings.

*Ruling.* The arm has the same squares \(-2,-2\) after \(A_1\) as in
G and H. So the [analysis of the fibre](OREVKOV_TWENTY_ONE_RULINGS.md#the-ruling)
through \(A_2,A_3\) applies verbatim, with its three trees. The
result is \(\mathbb F_{n_0}\) with negative section \(A_1\).

*Shape.* The pole orders of \(P,Q\) are \((d_D,d_R)\) on \(T\) and
\((3,k_D)\) on \(A_1\). The class of \(B\) is \(\mu A_1+\nu T\) and
\(BA_1=\nu-n_0\mu=a\). The top coefficients in \(y\) are
\(\alpha x^k,\ \delta x^l\) with \(k\le1\), \(l\le a\), and the top
coefficient of the Jacobian, \((k_Dk-3l)\alpha\delta x^{k+l-1}\), has
degree \(a\) exactly. Hence \((k,l)=(1,a)\). The leading polynomials
are coprime because \(P^{d_R}/Q^{d_D}\) restricts to the degree \(N\)
map on \(T\) and \(3d_R=N\). The branch gives condition (1) as
before. \(\square\)

The [checker](verify_orevkov_index_three_family.py) verifies each
numerical statement of this proof for each of the forty-one labels.

So every member leads to one question about polynomials.

**Question (the constant term).** For which \((a,n_0)\) do the
conditions of the proposition below the Newton segment force the
constant term of \(J(P,Q)\) to vanish?

A positive answer excludes the label. For \(a=1\) the Jacobian is
\(-xy^4+r(y)\) with \(\deg r\le3\), and the question is whether
\(r(0)=0\).

## The lemma at \(a=1,\ n_0=4\)

**Lemma (no constant term at thirteen and nine).** Over \(\mathbb C\),
let \(P=xy^3+\cdots\) and \(Q=xy^2+\cdots\) have degrees \(3,2\) in
\(y\) and weighted degrees \(13,9\) for the weights \((1,4)\), with
coprime leading polynomials in \(Y=y/x^4\). If the coefficients of
\(J(P,Q)\) below the Newton segment of \(Y^4=s^{17}\) vanish, then the
constant term of \(J(P,Q)\) is zero.

*Proof by exact calculation.* Normalize as for G. Remove the term
\(xy^2\) of \(P\) by \(P\mapsto P-\lambda Q\) and scale \(y\). With
\(p=Y^3+p_2Y^2+\cdots\), the chart \(p_2=0\) gives only the common
root. In the chart \(p_2=1\) the solutions of the top conditions are
conjugate over a quadratic field. The remaining conditions are 40
equations in 38 unknowns over that field. Adjoining \(1-z\beta_0\)
gives the unit ideal. Without that generator the ideal is proper.
\(\square\)

*Proof of the theorem.* The label is the member \((1,4)\). Apply the
proposition and the lemma. \(\square\)

The exclusions of [G and H](OREVKOV_TWENTY_ONE_RULINGS.md) are the
cases \((1,3)\) and \((2,1)\) of the question. The members \((1,1)\)
and \((1,2)\) are \(S(1)\) and E, which have other exclusions and are
not treated here.

## Scope

* The count tables of the [finite calculation](OREVKOV_SMALL_BOUNDARY_DATA.md#the-new-counts)
  are not changed here. They remain upper bounds. The label at
  twenty-seven lies in each of its final lists. The conditional floor
  is not affected. The label at twenty-four has \(n_1=2\) and is not
  of this type. It is excluded by [another ruling](OREVKOV_TWENTY_FOUR_RULING.md),
  and the two labels at twenty-five have \(d_H=2\).
* The question is open for the other thirty-six labels. The next ones
  are \((1,5)\) and \((3,1)\) at thirty-three sheets and \((2,2)\) at
  thirty-six.
* For \(a=1\) a uniform answer in \(n_0\) is related to the conjecture
  \(\mu_1=\mu_2=0\) of
  [Valqui, Guccione and Guccione, Section 3.5](https://arxiv.org/abs/1310.8249).
  They report that their computer did not finish the case
  corresponding to \(n_0=4\). As explained [for G](OREVKOV_TWENTY_ONE_RULINGS.md#relation-to-the-literature),
  the comparison with their normal form runs in one direction only.
  We found no later paper that settles the family. A search that
  finds nothing does not establish novelty.

## Calculation

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_orevkov_index_three_family.py
~~~

The checker enumerates the forty-one labels and verifies for each the
parametrization, the partitions, the three subdivisions and their
squares, \(T^2=V^2=-1\), the principal divisors, the two determinants,
the contraction, the multiplicities of the branch, adjunction,
unimodularity, rationality of \(B\), the class of \(B\) and the
exponents \((1,a)\). It then builds the equations for \((1,4)\) with
the functions of the [checker for G and H](verify_orevkov_twenty_one_rulings.py),
solves the top degree in both charts and runs Singular for the unit
ideal and for the proper ideal. The whole run took about seven
minutes. The option `--quick` omits it.
