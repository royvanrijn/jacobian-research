# Scalar level raising and the Selmer ranks of individual forms

At the same squarefree level, fixing every Atkin–Lehner sign and even
the connected line at two leaves **unbounded** variation in the
residual Selmer dimension. The examples below all reduce to the
representation of \(E=[1,0,0,0,-1]\) at 431. Two primes already
suffice for a difference. At \(431\cdot41\cdot61\) we get 0 and 1,
and at \(431\cdot61\cdot3837469\) we get 0 and 2.

We work with eigenpoints, so the place above two is part of the data.
Dimensions are over the respective residue fields. Compare lines over
a common algebraic closure, using the residual isomorphism unique up
to scalar. At different places fix embeddings to label the three
nonzero binary points. We give existence by lifting specified local
matrices through the integral comparison. We do not identify global
coefficient fields or claim ranks of rational points.

## The local condition

**Theorem (Scalar toric conditions).**
Keep the base, newness, ordinary
and maximal real multiplication conventions of
[Theorem F](HECKE_PRIME_DEPTH.md#selmer-ranks-with-scalar-restriction-at-two).
Allow also newly Steinberg primes \(q\) at which residual Frobenius
is identity, with either \(U_q=-W_q=\pm1\). Retain \(U=+1\)
at any added transvection primes. Write \(T=T_\lambda A\) for the
covariant lattice, \(\pi\) for a uniformiser, \(e=v_\pi(2)\),
\(V_k=T/\pi T=V\otimes k\). For tame inertia and Frobenius put
\[
 P=\rho(\tau_q)-I,\qquad M=U_q^{-1}\rho(F_q)-I,\qquad
 n=\min v_\pi(P_{ij}).
\]
Choose Frobenius over the uniformiser by local reciprocity. Write
\((y,x)\) for evaluations of a residual class at \(F_q,\tau_q\).
The residual toric line \(L\) is the image of the first nonzero
divided reduction of \(M\), or of \(P\), or of their concatenation.
The local Kummer condition is
\[
 \begin{array}{c|c}
 U_q=+1\ \text{or}\ n<e & y,x\in L\\
 U_q=-1,\ n\ge e & x=\overline{P/2}\,y .
 \end{array}                                                    \tag{1}
\]
In particular a sign and a line need not specify the condition.
When \(U_q=-1,\ n>e\) it is unramified. Frobenius alone recovers
the line to precision \(\pi^{1+e v_2(q-1)}\), since
\(\operatorname{tr}M=q-1\).

Use (1) away from two together with the other conditions of Theorem F.
With \([5]V_k\) at two let the dimension be \(b\). With
\([5]V_k+[-1]V_k\) the image under projection onto the second
summand is a line \(D\) over \(k\). Then
\[
 \dim_k\operatorname{Sel}_\lambda(A)=b+\mathbf1_{W_A=D}.
 \tag{2}
\]
Both \(b\) and \(D\) now use individual local data.

*Proof.* The saturated toric sublattice and the unramified quotient
give an integral basis in which
\[
 P=\begin{pmatrix}0&c\\0&0\end{pmatrix},\qquad
 \rho(F_q)=\begin{pmatrix}qU_q&a\\0&U_q\end{pmatrix}.
\]
Steinberg inertia gives \(c\ne0\), and residual triviality gives
\(n>0\). This proves the line assertions. The split calculation
in [Le Hung–Li, Lemma 6.6(3)](https://arxiv.org/abs/1501.01344)
has a distinguished residual invariant line at a transvection.
Here all residual lines are stable. Moreover their
[Assumption 2.1(4)](https://arxiv.org/pdf/1501.01344#page=4)
excludes the dyadic case of interest.

At this odd prime a pro-\(q\) open subgroup makes the Kummer
calculation one on the finite primary torsion. For a representative
\(z\in T[1/2]\) of an invariant in \(T[1/2]/T\) use the lift
\(z/\pi\). Its boundary reads \(((\rho(F_q)-I)z,Pz)\bmod\pi\).
The restrictions on \(z_2\) are exactly integrality of \(cz_2\)
and \((U_q-1)z_2\). The first coordinate of the Frobenius value
is arbitrary by varying \(z_1\), since \(qU_q-1\ne0\). This proves
both rows, including the equality case \(n=e\). The two conditions
are self-dual. In the first row all pairings on the line vanish.
In the second row the matrix is trace zero, hence self-adjoint
for the alternating form on the plane, and its image is isotropic.
These facts kill the cross terms and the possible ramified
self-symbol term. Both conditions have dimension two.

At two the connected condition is \([5]V_k+[-1]W_A\), with
\(W_A\) the first divided image of \(\rho(\tau_{-1})-I\).
The duality count of Theorem F works over \(k\) by composing the
perfect pairing with the field trace. The strict and relaxed
structures are dual and differ in dimension by one globally
(the intermediate connected condition is self-dual and differs
from strict by one locally). Projection has kernel the strict group.
This proves (2). In particular one must allow \(D\) to move together
with the odd local conditions.

## Obtaining forms from local matrices

We specialise to 431, adding \(l\) distinct completely split primes
\(q\equiv1\bmod4\) in the residual splitting field. We describe
the leading equations used in the two constructions below. All
matrices are in a common residual frame. Put
\[
 K=\mathbb Q[y]/(y^3-y-8),\quad \eta=6y-13,\quad
 N(v)=\sum v_i n_i=
 \begin{pmatrix}v_3&v_1+v_3\\v_2+v_3&v_3\end{pmatrix}.
\]
Here \(P_1,P_2,P_3=(1,0),(0,1),(1,1)\) correspond to the even
triples \(011,101,110\) and \(n_i\) is the nonzero binary square-zero
matrix with image \(P_i\). The map from triples modulo constants
to the plane is \(p(v)=(v_1+v_3,v_2+v_3)\). It reads the two
off-diagonal entries of \(N\). At two use roots \(24,13,27\bmod32\)
in that order. For each \(q\) order the roots and take generators
\(z_{qi}\) of its three primes, square at the ramified prime over
431, first dyadic entry \(1\bmod4\). The unit \(\eta\) is fundamental,
has norm \(-1\) and is square there, while \(-1\) is nonsquare
there. The two normalisations are possible by these units.
Write \(\epsilon,\gamma\) for triples of local bits against \(-1,2\)
at two (residues \(3\bmod4\) and \(3,5\bmod8\), respectively).
Write \(R_q\) for the three nonsquare bits after removing powers of
the uniformiser \(q\). Extend these readings linearly to formal sums
\[
 Z=s\eta+\sum x_{qi}z_{qi}.
\]

Fix the added signs \(U_q=(-1)^{i_q}\). Use \(u=U_{431}+1\),
the unit coordinate \(s\), the triples \(x_q\), and the change in
ordinary mark from \(E\). Divide these parameters and 2 by a common
element of least valuation and reduce. Use the same letters for
\(s,x_q\), write \(h,r\) for the divided \(u,2\), and absorb a
scalar translation in the divided mark \(t\). If the least valuation
is \(e\), divide by 2, giving \(r=1\) and \(h=(1+U_{431})/2\).
Otherwise \(h=r=0\) and the coordinates are projective. With
\(O_q=(\rho_E(F_q)-I)/2\bmod2\), the required matrices are
\[
 \begin{split}
 H&=r\,\operatorname{diag}(1,0)+hI+N(\epsilon Z),&
 J&=B+tI,\quad B=N(\gamma Z),\\
 P_q&=N(x_q),&
 M_q&=r(O_q+i_q I)+N(R_q Z).
 \end{split}                                                    \tag{3}
\]
Use all two-row minors of \([H\ J]\) and of each \([P_q\ M_q]\).
These are the initial matrices of the **integral** restrictions.
In particular \(H\) and \(J\) come from
\(\rho(\tau_{-1})-I,\rho(F_2)-\alpha I\).
For \(r=1\), \(H\) is a projector once its determinant vanishes.
The remaining condition says \((I+H)BH=0\), with \(t\) then
unique, since \(B\) has trace zero. For \(r=0\), \(H\ne0\),
use \(\operatorname{tr}(HB)=0\) instead, by putting \(H\) in
nilpotent normal form. If \(H=0\), a scalar shift of \(B\) with
zero determinant always exists over the algebraic closure.
A projective point supported just on \(t\) is impossible.

**Proposition (Lifting isolated directions).**
For the above 431
problem, suppose \(H\) in (3) spans the four matrix coordinates
as linear forms including \(r,h\). An isolated geometric solution
with \(H\ne0\) at \(r=1\), or an isolated projective solution with
\(H\ne0\) at \(r=h=0\), occurs on a simultaneous-new eigenpoint.
In the second case either original sign can be prescribed. In the
first case the sign is given by \(h\). Nonzero matrix pairs give
the actual lines by (1) and (2).

*Proof.* We include the lifting step because a necessary tangent
condition alone gives no newform. Use the
[parameter construction (5)](HECKE_SCALAR_RAISES.md#lifting-parameters-from-the-old-quotient)
and [simultaneous new quotient](HECKE_SCALAR_RAISES.md#changing-several-conditions).
At 431 no extra ambient variables are needed. Indeed the three
tangents are the sign, the unit and the ordinary mark. The first
two give \(I,n_1\) on dyadic inertia and the third is read by the
mark. Thus the framed dyadic coordinates already surject, and any
extra ambient variables in the parameter construction can be
eliminated by their graph equations. Equivalently use the
[three-class presentation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex)
at 431. After eliminating traces the ambient regular ring has
\(7+6l\) variables over \(\mathbb Z_2\) for fixed added signs.
Its local equations are the indicated minors. The new local
ring before fixing a sign is a tensor product with the sign ring,
so the same global parameter cut after fixing signs is finite flat
by the parameter argument there.

There are \(4+3l\) lifted global equations. They have independent
linear parts. Before fixing the signs, set all added inertia to zero.
On that old quotient the four base equations have independent
linear parts since the base has embedding dimension three and
the local minors have no linear terms. The other \(3l\) equations
specify the three free Frobenius entries at each prime in terms
of the base. The old quadratic for each new mark has no linear
term modulo two at the scalar point (the first trace variation
vanishes by determinant). These old equations can be chosen
independent of the added marks to first order. They lift through
(5), hence remain independent after fixing those marks. Formal
elimination leaves \(3+3l\) variables over \(\mathbb Z_2\) and
only the local minors, now in power series.

To see the coordinates on this regular ambient ring, use the
[trace-zero row argument](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex).
Conjugation permutes the \(n_i\). Shapiro and Kummer give square
classes in \(K\) modulo the discriminant, the ambiguity of an
infinitesimal change of basis. The level trace removes the
ramified valuation at 431, and the discriminant removes the simple
one. Finite flatness gives units at two. Each added prime allows
three valuation bits. Since \(K\) has class number one, a basis
for this upper bound is \(-1,\eta,z_{qi}\). The class of \(-1\)
is measured by \(u\) at the ramified prime, and the valuation
triples are measured by the inertia matrices. The ordinary mark
adds at most one dimension. The count just obtained gives equality,
so we can use these coordinates, choosing the unit row by a
linear combination of good traces shifted from \(E\). Indeed
all trace rows detect the underlying tangent by absolute
irreducibility. Use the exact \(u\) and lift the remaining
coordinates to the ambient ring.

The constant terms in the linear calculation can be taken from
\(E\bmod4\). Either added sign satisfies the old root equation
there since \(\det(F_q-I)\) is divisible by four. Thus \(E\) with
these marks is a point modulo four, including the new equations
\(U_q^2=1\). The \(E\)-values of the shifted parameters vanish.
Local evaluations at residual identity are unaffected by a basis
change. The \(-1\) row contributes \(I\) on dyadic inertia and
zero on the other displayed arguments. For the constants at two
and at \(q\), apply the Kummer map to the three two-torsion points
with abscissae \(a_i=(y_i^2-1)/4\). Column \(i\) of the divided
matrix in even triples has off-index entries the bits of
\(a_i-a_j\) for \(j\ne i\), with the remaining entry determined
by even sum. Indeed the functions \(X-a_j\) have divisor
\(2(P_j)-2(O)\) and give the pairings of the half-point cocycle
with \(P_j\). This gives the displayed dyadic projector, a scalar
at dyadic Frobenius and \(O_q\) at the odd primes. This proves
(3), as in the
[first derivative calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P6.tex).

For precision about the original sign, in the eliminated ambient
ring \(u^2-2u\) is a combination of the minors by the tame
coinvariant line at 431. The coefficient of \(\det H\) is a unit
by comparing \(u^2\) in degree two. The coefficient of \(\det J\)
has zero constant by comparing the square of the mark variable.
The four mixed coefficients have zero constants by comparing the
mark times the four independent entries of \(H\). Here and below
the undivided matrices are meant in ambient identities. No odd
minor uses the mark to first order.

Set \(u=0\) or \(2\). In the first chart substitute 2 times the
new variables for the remaining parameters. In a projective chart
use a nonzero parameter as scale \(a\), substitute \(a\) times
the ratios for the others and impose \(2=ar\) with \(r\) a
variable. Divide the matrices by the scale and the identity by
its square before taking the special fibre. Complete at the
chosen point over an unramified extension containing its coordinates.
These regular ambient charts have dimension \(3+3l\) including
the scale. Impose the odd minors. Using a pivot in divided \(H\),
require just the two columns of divided \(J\) to be proportional to
that pivot column. Then \(\det J=0\) and the mixed minors are
multiples of \(\det H\). The divided identity forces \(\det H=0\)
since its coefficient remains a unit. Thus only two equations
are needed at two.

Each odd determinantal condition costs at most three dimensions,
even at a zero matrix. For instance adjoin eight generic entries
per prime, impose rank at most one on each generic matrix (the
rank-one cone has dimension five), then specialise by eight
equations per prime. The completed quotient has dimension at least
one. Its fibre at scale zero is isolated by hypothesis, so some
component survives inversion of the scale. In the projective
chart it cannot have \(2=0\) generically, since the original
mod-two ring is Artinian and the chosen scale is an original
parameter. Equivalently the chart is finite over the coefficient
DVR because every prime above two contains the scale and its
scale-zero fibre is finite. We get a characteristic-zero point,
and the integral comparison gives the required form. With all
odd pairs nonzero, three pivot equations per odd prime suffice,
so the chart is a finite flat complete intersection. In the
first chart its rank equals the local length of (3) with fixed
\(h\). Its generic points are reduced since after inverting 2 the
coordinates are determined by the original finite Hecke order
and that order is generically reduced.

## The line and rank computation

There is a small global calculation for any of the examples here.
Use variables \(s,x_q\) **afresh** in (3), with each \(x_q\) an
even triple, and put \(h=r=0\). Read the off-diagonal pairs of
\(H,P_q,M_q\) as the dyadic \([-1]\) coefficient and the two
odd components \(x,y\), respectively. Require the first to lie
in the actual connected line and impose (1) with the actual
matrices of the form. Take the nullity over its residue field.

Indeed \(V\) is the even summand of the permutation triples.
Projecting square classes to it removes the rational summand.
At 431 an unramified class has trivial valuation at the ramified
prime by restriction to the inertia square, and projection removes
the simple valuation via the rational prime. Equivalently a
norm-one class then has even simple valuation as well. At two we
want unit classes. Outside the indicated primes require even
valuations. Thus by class number one the unit and the two independent
valuation bits per added prime give a basis. For the norm, the
rational sign can be corrected by \(-1\), which disappears under
projection. The real local cohomology vanishes by transvection.
This proves the calculation, including extension to nonbinary
lines. For a solution at \(r=0\) used below all added \(P_q\)
are nonzero, so \(n<e\). At \(r=1\) use the actual leading \(P_q\)
as \(\overline{P/2}\).

**Theorem (The first two scalar primes).**
At 431 times the indicated
set the following are the exact sets of possible residual Selmer
dimensions. Signs in this note are **\(U\)** in level order beginning
with 431. Negate every sign for the Atkin–Lehner convention.

| Added primes | \(U\) | Dimensions | \(U\) | Dimensions |
|---|---|---|---|---|
| 41 | −+ | 0,1 | ++ | 1 |
| 41 | −− | 1 | +− | 0,1,2 |
| 61 | −+ | 0,1,2 | ++ | 1 |
| 61 | −− | 1 | +− | 0,1 |
| 41,61 | −++ | 1 | +++ | 0,1,2 |
| 41,61 | −+− | 0,1 | ++− | 1 |
| 41,61 | −−+ | 0,1 | +−+ | 1 |
| 41,61 | −−− | 1 | +−− | 0,1,2 |

Here are all individual single-raise pairs \((W_A,L_q)\) up to
simultaneous coefficient Frobenius. Numbers \(1,2,3\) denote
the lines of \(P_i\). The notation \(x_j\) denotes the slope
with binary polynomial mask \(j\) in the field specified by
the subscript on the pair. For instance \(7\) means a root
\(\zeta\) of \(X^2+X+1\), and \(x_3\) there means slope
\(1+\zeta\). The pair in the last column occurs in every sign row.

| Prime | \(U\) | Other pairs | Common pair |
|---|---|---|---|
| 41 | −+ | \((3,3),(1,2)\) | \((2,2)\) |
| 41 | ++ | \((x_9,x_{13})_{55}\) | \((2,2)\) |
| 41 | −− | \((x_{12},x_{57})_{97}\) | \((2,2)\) |
| 41 | +− | \((1,3),(3,1),(x_3,x_3)_7\) | \((2,2)\) |
| 61 | −+ | \((1,3),(2,x_3)_7\) | \((3,x_3)_7\) |
| 61 | ++ | \((2,3)\) | \((3,x_3)_7\) |
| 61 | −− | \((2,2),(2,1),(1,3)\) | \((3,x_3)_7\) |
| 61 | +− | \((2,3)\) | \((3,x_3)_7\) |

At \(1\,077\,931\) take \(U=(+,-,-)\).
Here are two particular forms specified by their reduction data,
with a common choice of \(\zeta\). Write \(L(t)=\langle(1,t)\rangle\).
Both have \(W_A=L(\zeta)\).

| \(r\) | \(s\) | \(x_{41}\) | \(x_{61}\) | \(L_{41},L_{61}\) | Dimension |
|---|---|---|---|---|---|
| 1 | 1 | \((0,0,\zeta^2)\) | \((\zeta,0,0)\) | \(3,1\) | 0 |
| 0 | \(\zeta^2\) | \((1,\zeta^2,\zeta)\) | \((\zeta^2,\zeta,1)\) | \(L(\zeta^2),L(\zeta^2)\) | 1 |

The [checker](hecke-slice-profiles/replay/check_scalar_selmer.py)
prints the joint triples by sign, with **two undecided entries**
specified below. Each row describes individual eigenpoints lifting
the indicated data, without counting conjugates or lifts. The two
ranks just displayed use separate local conditions even though the
residual representations, signs and connected lines agree.

*Proof and replay.* Use ordered roots \(7,11,23\) at 41 and
\(12,19,30\) at 61. The checker supplies the generators, certifies
the class and unit inputs and evaluates (3). For example \(O_{41}=n_2\)
and \(O_{61}=I+n_3\). The inertia entries span as required in the
proposition (besides the two diagonal directions one gets \(n_1\)
and either \(n_2\) or \(n_3\)). In the projective case the second
coordinate at 41 for the single raise, or the last at 61 whenever
present, cannot vanish, by the dimension-zero homogeneous
complement calculation. Normalise that coordinate to one.
The three possibilities for \(x_q\) in level order are
\[
 (010),\qquad(\zeta^2,\zeta,1),\qquad
 (1,\zeta^2,\zeta),(\zeta^2,\zeta,1)
\]
for the single 41, single 61 and joint level respectively. The
corresponding \(s\) are \(0,0,\zeta^2\). For \(r=1\) at fixed
\(h\) the affine lengths are 6 at 61, \(26+2i_{61}\) at the joint
level, and 6 for negative added sign at 41. At 41 with positive
added sign the length is 2 for \(h=0\).

For \(h=1,U_{41}=+1\) there is one affine line
\(s=0,x_{41}=(0,b,0)\), and a disjoint length-five locus with
third coordinate nonzero. The line and its projective limit give
the same lines \(W_A=L_{41}=2\) and dimension one, including at
\(b=0\) where \(M_{41}=n_2\). The pair actually occurs on the
elliptic newform 17671b1. This avoids needing a count of the
other characteristic-zero points on this sign space.

Here are three direct checks with individual integral Tate modules.
The equations come from [Cremona's tables](https://johncremona.github.io/ecdata/).
Only the equations are used. The checker verifies the conductors,
the signs and the identity of the two-division field using the
abscissa \(a\) below. Modularity gives the corresponding newform.

| Curve | Coefficients | \(8a\) | \(U\) | \(W_A,L_q\) | Dimension |
|---|---|---|---|---|---|
| 17671a1 | \(1,1,0,8,-37\) | \(7y^2-3y-8\) | −+ | 3,3 | 0 |
| 17671b1 | \(1,1,0,13,-32\) | \(7y^2-5y-8\) | ++ | 2,2 | 1 |
| 26291a1 | \(1,0,0,358,-26101\) | \(-13y^2+119y+8\) | −− | 2,2 | 1 |

For the connected line use the same half-point calculation at
\(-1\) as in (3). At the added prime exactly two abscissae coincide
modulo \(q\). Their difference has valuation one by the discriminant
valuation two. In the half-point calculation tame inertia reads the
valuation parity, so its divided image is the line of the third
point. This gives \(n=e=1\), including the nonsplit example where
the second row of (1) is essential.

For the other rows all the solutions are isolated and \(H\ne0\).
The checker decomposes the leading ideals into minimal primes,
changes to lexicographic bases on the finite reduced components
and evaluates the matrices in their residue fields. In output
order the columns before the arrow are chart, field modulus mask,
\(s,h,x_{41},x_{61}\) with absent triples zero. Those after it
are \(W_A,L_q\) and the dimension. The two rows with a zero
leading pair at an added prime are as follows.

* At \(+ - +\), \(r=s=1,\ x_{41}=100,\ x_{61}=000\), we have
  \(W_A=3,L_{41}=1\). The connected and 41 conditions kill the
  global unit and both 41 valuation coordinates. On the two
  remaining coordinates at 61 the two local readings coincide
  and give an isomorphism to the plane. Every possible \(L_{61}\)
  therefore gives dimension one.
* At \(- - -\), \(r=s=1,\ x_{41}=000,\ x_{61}=100\), we have
  \(W_A=2,L_{61}=1\). Here \(P_{41}/2\) reduces to zero and
  the condition is unramified, again giving dimension one.

The first matrices do not determine the missing \(L_q\) in these
rows. One can use \(M_q\) through \(4\pi\) at 61 or \(8\pi\)
at 41 by the trace bound. No higher matrix reading is assumed
in the tables.

### Bounds on the two undecided lines

One further consequence of the integral equations is accessible
without computing their quadratic coefficients. The missing
\(L_{61}\) is **binary**. In the other row either \(L_{41}=2\),
or \(M_{41}\) is divisible by four. In this last case a nonzero
reduction of \(M_{41}/4\) gives a line over \(\mathbb F_4\).
Here \(M_q\) denotes the undivided operator.

To see this use the \(r=1\) chart. Write \(x_{41}=(a,b,c)\),
\(x_{61}=(d,l,f)\) for its scaled coordinates in the valuation
ring. The matrix entries after division by two are the affine
expressions (3) plus twice integral series. The same holds for
the preservation equation after eliminating the mark by a pivot.
The error divided by two evaluates residually in \(\mathbb F_2\)
at either of the two binary points, since the ambient elimination
and the pivot are defined over \(\mathbb Z_2\). The mark residue
itself is binary by uniqueness.

For the missing 61 line use deviations
\[
 T=s-1,\qquad A=a-1+c,\qquad B'=b+c,\qquad d,l,f.
\]
Let \(\mu\) be the minimum of their valuations and \(e\).
We can omit the remaining variable \(c\) because changing the
41 triple by a constant triple affects only the 41 inertia
matrix in (3). Its effect there is scalar. In computing the
mixed minors with the 41 Frobenius matrix it multiplies entries
already vanishing to order \(\mu\). Thus these minors, and
preservation at two, can be read after division by an element
of valuation \(\mu\) (use 2 for \(\mu=e\)). Denote divided
residues by the same letters. The bottom row of the first
41 Frobenius variation must vanish since the pivot is \(n_1\).
Preservation of \(P_3\) for the residual exchange matrix is
stationary to first order in the line, since that matrix has
a repeated eigenvalue. Consequently the three equations are
\[
 T=0,\qquad A+d+f=0,\qquad T+A+B'=0
\]
up to additive binary constants when \(\mu=e\). For the last
equation one can just sum the two off-diagonal variations of
the dyadic Frobenius. The 61 Frobenius variation therefore has
the form
\[
 C+(l+f)(I+n_2)
\]
with \(C=0\) below \(e\), and binary \(C\) of trace one at
\(e\), by \((61-1)/4=15\). Below \(e\), zero determinant forces
\(l=f\). The 61 inertia variation is then \(fI+(d+f)n_1\),
so \(f=0\) and necessarily \(d\ne0\) by minimality. The line
is \(P_1\). At \(e\) put \(t=l+f\). The determinant equation
is \(t^2+(1+C_{12})t+\det C=0\). If \(C_{12}=0\), the two
binary diagonal entries differ and \(\det C=0\). Otherwise
the middle term vanishes. Either way \(t\) is binary, and
trace one supplies a nonzero matrix.

For the missing 41 line take all deviations
\(T=s-1,a,b,c,D=d-1,l,f\) in the minimum with \(e\).
The corresponding divided equations from (3) are
\[
 l+f=0,\qquad T+l+f=0,\qquad D+l+b+c=f,\qquad
 a+c=0,
\]
again up to binary constants at \(e\). Indeed the first is the
61 inertia determinant, the next two equate the bottom rows of
the variations of the two matrices reducing to \(n_1\), and
the last is preservation at \(P_2\) by the repeated-root
dyadic matrix. Below \(e\) the 41 inertia variation becomes
\(cI+(b+c)n_2\) and the Frobenius variation is
\((b+c+f)(I+n_1)\). Their determinants force \(c=0,\ b=f\ne0\),
giving \(P_2\). At \(e\) we get a binary constant matrix plus
a multiple of \(I+n_1\) for \(M_{41}/4\). Since \(I+n_1\) is
invertible the determinant gives a monic quadratic for that
multiple. This proves the claimed bound whenever the reduction
is nonzero. Its trace is zero since \(41-1=40\), so the argument
at 61 cannot exclude one more division here.

## Repeating a difference

**Theorem (Unbounded Selmer gaps with fixed signs).**
For every
\(k\ge1\) there are infinitely many squarefree levels with base
431 and \(2k\) added scalar primes, carrying two congruent new
eigenpoints with \(U_{431}=+1\), every added \(U=-1\) and
connected line \(P_2\), one of Selmer dimension zero and the
other of dimension at least \(k\). At
\(431\cdot61\cdot3837469=100890897479\) the same choices give
dimensions zero and two.

*Proof.* First we give a prescription that leaves the self-readings
of each new prime free. Compare
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
on prescribing localisations of global classes. Here both the
dyadic rows and the mutual readings of several generators matter.

Take primes with the data of 61. They split completely in the
normal closure of \(K\), are \(5\bmod8\), have \(O_q=I+n_3\),
\(R_q(\eta)=110\) and the three generators have respective dyadic
residues \(553,553,555\) and norm signs \(-,-,+\). Prescribe
Frobenius equal to that at a fixed place over 61 in the compositum
of the 4-division field, the eighth cyclotomic field, the normal
closures of the ray field of \(K\) of modulus \(8\) times the
ramified prime over 431 times the real place, and of
\(K(\sqrt\eta)\). Order the roots by this place. Equal ray classes
give generators with the stated residues, signs and square
condition at 431. The compositum is unramified at every previous
added prime.

For target \(i\) and source \(j\) take the three columns of
\(R_{q_i}(z_{q_j,t})\), \(1\le t\le3\). For distinct primes we
may prescribe this matrix arbitrarily with all row and column
sums zero. Indeed over the preceding fixed compositum adjoin
square roots of all conjugates of all previously chosen generators.
The action on their signs is additive. At a previous prime inertia
changes exactly the entries of a permutation matrix, by the
valuations of the three generators under the three embeddings,
and vanishes on all other blocks. Conjugate primes give all six
permutations since the normal closure has group \(S_3\).
Their binary span contains every matrix with zero row and column
sums (subtracting permutations gives every two-by-two rectangle).
Any initial lift of the desired Frobenius has row and column
sums all equal: the product over embeddings is \(\pm q_j\)
and the product over generators is \(q_j\) times a unit.
The dyadic residues of the product
divided by \(q_j\) are \(111\) modulo eight, whereas
the only nonsquare norm-positive unit class \(-\eta\) reads
\(573\). Thus the extra unit is square.
The common sum can be toggled by one permutation. Chebotarev
therefore realises all the requested matrices simultaneously.

In the opposite direction the matrices are transposes by quadratic
reciprocity in \(K\). The ramified level contributions vanish,
and the dyadic Hilbert contribution from the last coordinate of
the first two generator types cancels the real contribution.
The same reasoning applies to two distinct generators at the
same prime, with the uniformiser stripped off. The diagonal is
unconstrained by this argument. Column sums for the self matrix
are zero by the norm and \(-1\) square locally. Symmetry gives
zero row sums too. Via \(p\) on the even triples the dot product
becomes the alternating plane pairing \(\langle\ ,\ \rangle\).
Thus the mutual maps on the plane can be arbitrary \(C,C^*\)
and each self map is one of the eight self-adjoint \(R\).
The projection determines the whole matrix with sums zero.

Group the primes into pairs, with zero interactions between
different pairs. For now suppose the two self maps within a pair
are equal to \(R\). Use the table below. A matrix mask has bits
in column order \(11,21,12,22\) starting at the low bit. Put
\(C_{11}=C_{22}=R,C_{12}=C,C_{21}=C^*\) within this pair.
The labels \(a,b\) are vectors \(P_a,P_b\) for the second point.
The last column is a finite quotient length used only for isolation.

| \(R\) | \(C\) | \(a,b\) | Length |
|---|---|---|---|
| 0 | 1 | 2,1 | 4 |
| 2 | 0 | 1,1 | 4 |
| 4 | 0 | 2,2 | 4 |
| 6 | 0 | 1,1 | 16 |
| 9 | 7 | 2,1 | 2 |
| 11 | 9 | 1,1 | 2 |
| 13 | 9 | 2,2 | 2 |
| 15 | 6 | 1,2 | 6 |

To obtain each required pair, use leaves of a binary tree of
depth eight, one depth for each possible \(R\). For two leaves
prescribe the ordered mutual map from right to left by the row
at their first split. Choose the primes successively as above.
Colour each leaf by its actual self map. If no pair works, at
the first split one child lacks the first colour. Continue inside
that child, discarding one colour at every step. This leaves an
uncoloured leaf, a contradiction. Keep a successful pair and
repeat, making the cross maps to all earlier retained pairs zero.
The last tree can use arbitrarily large primes.

We explain why these prescriptions give forms. Work at \(r=h=1\).
Set \(v_i=p(x_i),\ m_i=\sum_t x_{it}\) and
\[
 N_0(v)=\begin{pmatrix}v_1+v_2&v_1\\v_2&v_1+v_2\end{pmatrix},
 \qquad Q(v)=v_1^2+v_1v_2+v_2^2.
\]
Then \(P_i^{\rm mat}=m_iI+N_0(v_i)\) and
\[
 M_i=I+N_0(w_i),\qquad w_i=(1+s)P_3+\sum_j C_{ij}v_j .
\]
Write \(D'=\sum_i(v_{i1}+v_{i2})\). We have
\(H=\operatorname{diag}(0,1)+s n_1+D'n_3\) and \(B=s n_2\)
up to a scalar. Near \(s=D'=0\) the determinant gives
\(D'(1+s)=0\), then preservation of the image gives \(s^3=0\).
On reduced points we are left with
\[
 Q(w_i)=1,\qquad v_i=m_i w_i.
\]
Indeed \(M_i\) is a nonzero trace-zero nilpotent there and every
trace-zero matrix with image in that line is a multiple of it.
The multiple is \(m_i\) by the unique decomposition into scalar
and \(N_0\) parts. For each pair the four equations
\(Q(w_i)=1,\ \langle v_i,w_i\rangle=0\), at \(s=0\), in the
four entries of the two \(v_i\) give the lengths tabulated above
by polynomial division. In particular there is no moving component.
Take all \(v_i=0\) for the first point and the table vectors
for the second. In the first case \(w_i=P_3,m_i=0\), and in
the second \(w_i=v_i,m_i=1\). Each pair contributes zero to
\(D'\). Both points lift by the proposition, with \(W_A=P_2\).

Finally, at the first point all added conditions are unramified
and the unit fails the connected test. At the second point put
\(a_i=v_i\), and write the ramified Selmer readings as \(t_i a_i\)
and the unit coefficient as \(z\). Since \(\overline{P_i^{\rm mat}/2}\)
in undivided notation is the binary nilpotent with image \(a_i\),
(1) and the connected condition read
\[
 (I+B')t=zd,\qquad z=d^t t,\qquad
 B'_{ij}=\langle a_i,C_{ij}a_j\rangle,\quad
 d_i=\langle a_i,P_3\rangle .
\]
Here \(d\) is all ones. The two-by-two blocks of \(B'\) are
the exchange matrix for \(R=0,9\) and the identity otherwise.
With \(j>0\) identity blocks one has \(z=0\) and dimension
\(k+j-1\), since the last equation cuts one dimension. With
only exchanges the sum on each pair equals \(z\), giving
\(z=kz\) and dimension \(k+(k\bmod2)\). At 61 and 3837469 the ordered roots at the
second prime are \(1178043,3692197,2804698\). The readings give
\(R=9,C=7\), hence \(d=(1,1)^t\) and the only equation is
\(t_1+t_2=z\). This proves the claimed difference.

## Replay

From the repository root run

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_scalar_selmer.py
~~~

Python 3.12.3, PARI/GP 2.15.4 and Singular 4.3.2 were used.
The script imports the common field setup of
[the connected-line checker](hecke-slice-profiles/replay/check_selmer_line.py).
The local field calculations, ideal decompositions, residue-field
eliminations and eight small polynomial cuts are internal checks.
The passage to newforms and the infinite construction use the
proofs above.
