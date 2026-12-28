# Odd-degree isogeny and one Selmer size

Let \(E,A\) be elliptic curves over a number field \(K\). For a
squareclass \(u\in K^\times/K^{\times2}\) put
\[
 m_h(B^u)=\log_2|\operatorname{Sel}_{2^h}(B^u/K)|.
\]
Write \(N_h\) for \(2^h\)-Selmer near-companionship. On each common
quadratic twist this requires maps from the two Selmer groups to a
common group, with kernels and cokernels of bounded order. The bound
can depend on the pair, field and height, and must be uniform in \(u\).
See [Mazur–Rubin, arXiv v2, Definition 7.11 and Theorem 7.12](https://arxiv.org/pdf/1203.0620#page=16).

**Theorem (Uniform odd-degree isogeny test).**

For a positive integer \(d\) take
\[
 a=\operatorname{ack}(6,11),\qquad B_d=(ad)^a,\qquad
 b(d)=\lfloor\log_4 B_d\rfloor
\]
in Mathlib's Ackermann convention. If \([K:\mathbb Q]\le d\), then
for each \(h\ge b(d)\),
\[
 N_h \quad\Longleftrightarrow\quad
 \text{there is a }K\text{-isogeny }E\longrightarrow A
 \text{ of odd degree}.
\]
In this range **each** isomorphism at \(2^{h+1}\) is induced at
\(2^{h+1-b(d)}\) by such an isogeny. The height is sufficient and
extremely large. No residual image hypothesis is imposed.

**Theorem (One size without an image restriction).**

Over every number field and at every fixed \(h\ge1\),
\[
 \sup_u |m_h(E^u)-m_h(A^u)|<\infty
 \quad\Longleftrightarrow\quad N_h
 \quad\Longleftrightarrow\quad E[2^{h+1}]\simeq A[2^{h+1}]
 \quad\text{as }G_K\text{-modules}.
\]
Thus one bounded logarithmic difference also suffices at the uniform
height. When the test holds in that range the two twisted groups
are actually isomorphic at **every** two-power height.

The first theorem uses the existing near-companion criterion alone on
the Selmer side. The second requires a separate argument. A difference
in one layer need not survive summation. We either keep a large subspace
lifting on one curve, or compare **two** choices for the very last
pairing after fixing all earlier choices. In the latter case the
change in the sum detects the change of that one rank.

## Lifting through the graph quotient

**Proposition (Uniform loss for a prescribed torsion map).**

Assume \([K:\mathbb Q]\le d\). For any \(n\ge1\) and equivariant
\(f:E[n]\to A[n]\), there is a divisor \(t\mid n\)
with \(t^2\le B_d\) such that the restriction to \(E[m]\), \(m\mid n\),
comes from a \(K\)-homomorphism precisely for \(m\mid n/t\).

*Proof.* Form \(Z_f=(E\times A)/\{(x,-f(x)):x\in E[n]\}\).
This is an extension of \(E\) by \(A\), via \([(x,y)]\mapsto nx\).
Take \(t\) to be the order of its class, one for a split extension.
[Pineda Montoya, v1, Lemma 4.1, Proposition 4.2 and Theorem 4.3, pp. 23–25](https://hexagonmath.org/pdf/2612.02301v1#page=24)
give the restriction test and, with absolute discriminants for the
trace on first rational homology,
\[
                 t^2\ \bigm|\ \frac{\Delta_K(Z_f)}{\Delta_K(E\times A)} .
\]
These results allow common simple factors. In the Kummer sequence (4.1)
\(t\) is the order of \(f\) modulo restrictions of actual maps. A lift
of \(tf\) kills \(E[t]\), so descends through \([t]\) to a lift at
\(n/t\). Conversely a lift at \(m\) composed with \([n/m]\) lifts
\((n/m)f\). The two factors of \(t\) in (4.7) arise from pullback
by the identity of \(E\) and pushout by the identity of \(A\) in
the two lattice indices, even when \(E=A\).

The [ground-field arithmetic input (1)](HECKE_UNIFORM_KUMMER_EXPONENT.md#the-arithmetic-input)
bounds the **regular** trace discriminant \(D(\operatorname{End}_K Z_f)\)
by \(B_d\). To compare the ratios, conjugate by the quotient isogeny.
This puts both orders inside the same rational endomorphism algebra
and identifies their rational homology representations. On any two
full lattices there, for either fixed nondegenerate trace pairing,
the ratio of absolute determinants is the square of the same absolute
change-of-basis determinant. The homology pairing is nondegenerate
by §4.2 of the cited paper, and the regular one by the nonzero
discriminant in (1). Consequently
\[
 t^2\le\frac{\Delta_K(Z_f)}{\Delta_K(E\times A)}
 =\frac{D(\operatorname{End}_K Z_f)}{D(\operatorname{End}_K(E\times A))}
 \le B_d.
\]
The denominator is a positive integer. This avoids any assumption on
the trace multiplicities for isogenous or CM factors. \(\square\)

*Proof of the uniform test.* [Near-companionship without an image
restriction](HECKE_REDUCIBLE_HIGHER_SELMER.md) gives a marking \(f\)
at \(n=2^{h+1}\). Since \(t\) is a power of two, \(t\mid 2^{b(d)}\).
The proposition lifts the prescribed restriction at
\(2^{h+1-b(d)}\ge2\). The lift is nonzero and hence an isogeny.
Its kernel contains no element of order two, so its degree is odd
in characteristic zero. In reverse, twist an odd-degree isogeny and
its dual together. Their composites act as multiplication by the odd
degree on both Selmer groups by functoriality of the local Kummer maps.
This is invertible at every two-power level. \(\square\)

For example, over \(\mathbb Q\) take
\[
 E:y^2=x^3+x^2+x,\qquad A:v^2=z^3-2z^2-3z .
\]
The map \(z=x+1+1/x,\ v=y(1-1/x^2)\) satisfies the second equation.
It extends to the smooth projective curves, sends the origin to the
origin and has degree two since the pole divisor of \(z\) on \(E\)
is twice the origin plus twice \((0,0)\). Hence it is a two-isogeny.
The quadratic \(x^2+x+1\) is irreducible, whereas \(A\) has all three
roots rational. There is no odd-degree isogeny and \(N_h\) fails
even at height one.

## How to change only the last rank

We use the notation and proofs of [higher separation](HECKE_REDUCIBLE_HIGHER_SELMER.md),
abbreviated below as H, and the [reciprocal arrays](HECKE_REDUCIBLE_SELMER.md#realising-the-reciprocal-arrays),
abbreviated as R. For \(D_i=\operatorname{Sel}_{2^i}\), write
\(F_i\subseteq D_1\) for its image under reduction and \(f_i=\dim F_i\).
The \(F_i\) decrease, the alternating pairing \(b_i\) on \(F_i\)
has radical \(F_{i+1}\), and
\[
             m_j=\sum_{i=1}^j f_i+O_j(1).                         \tag{1}
\]
Indeed the kernel of reduction on \(D_i\) is the image of \(D_{i-1}\),
whose map has kernel of order at most four, as in H. We count the
initial graph as step 1 and taking the radical of \(b_{i-1}\) as
step \(i\). Use the [successive translations lemma](HECKE_REDUCIBLE_HIGHER_SELMER.md#moving-pairings-with-bounded-losses)
for **both curves** with \(h-1\) auxiliary primes from the outset.
All estimates allow errors bounded for fixed curves, local protections
and \(h\), independently of the size of the prime list.

Inertia at the common split primes \(P\) gives coordinates
\((u,v)\in L\oplus L\), \(L=\mathbf F_2^P\), for each curve in
its own residual basis. There is a bounded-dimensional kernel at
every step by the old-class bound in R and the bounded number of
auxiliary primes. As in H we use model subspaces agreeing with the
actual images up to bounded codimension on both sides. One can
transfer a form to a model by a section on the intersection and
alternating extension. Changing the section or extension affects
rank by \(O(1)\). Restriction to codimension \(c\) loses at most
\(2c\) in rank and gives radicals close in the same sense. Thus
through a fixed number of steps we may compute on the models.

At each pairing step we may add, simultaneously on both curves,
\[
 T_S((u,v),(u',v'))= S(u,v')+S(v,u')                              \tag{2}
\]
for any symmetric bilinear form \(S\) on \(L\), up to bounded rank.
Indeed take \(g=1\) in H (1). The off-diagonal entries are free,
and one outer square matches any diagonal, costing rank at most two
in (2). All choices below are made after reading the reference form
at the current prefix. They require no control over references
above a different prefix.

**Lemma (Variation after a fixed prefix).**

Suppose at step \(j<h\) the model on one side contains \(r\) vectors
\((u_i,v_i)\) with all \(2r\) columns independent in \(L\), where
\(r\) can be arbitrarily large. Suppose the other model has all its
inertia values in a single line of its residual plane. Then the
absolute difference of \(m_h\) is unbounded on the resulting twists.

*Proof.* Every subspace on the line side remains on that line,
up to the allowed errors. The restriction of (2) there is zero.
We first show how to keep arbitrarily many independent pairs of
columns in the radical on the first side.

Extend the current reference form \(b\) there to an alternating form
on \(L\oplus L\). In the \(r\)-space spanned by the given vectors,
choose independent \(x_i=(u_i,v_i)\) successively so that
\[
                    b(x_i,Rx_j)=0\qquad(i\ne j,\ R\in M_2(\mathbf F_2)).
\]
Here \(R\) acts on the two coordinates. Each earlier choice costs at
most eight linear conditions for the two orders, so we can take at
least \(\lfloor r/9\rfloor\) vectors. Independent combinations retain
independence of all their columns. Prescribe
\[
 S(u_i,w)=b(x_i,(0,w)),\qquad S(v_i,w)=b(x_i,(w,0))\qquad(w\in L).
\]
Mutual symmetry holds by the conditions with matrix units, and on
one pair it says \(b(x_i,x_i)=0\). Complete symmetrically in a basis.
Now every \(x_i\) is in the radical of \(b+T_S\) on the model.
Bounded losses discard at most boundedly many dimensions of their
span. Iterate until the final pairing \(b_{h-1}\), including this
construction at that pairing.

Keep \(2q\) of the last vectors, with \(q\) arbitrarily large.
Compare this last choice with adding also \(T_{S'}\), where
\(S'=\sum_{a=1}^q \ell_a\otimes\ell_a\). Choose the linear
functionals so that
\[
 (u,v)\longmapsto ((\ell_a(u),\ell_a(v)))_{a=1}^q
\]
takes the \(2q\) vectors to the standard basis of the target.
This is possible by column independence. The added form has rank
\(2q\) already on those radical vectors and is the pullback of a
symplectic form on the target. Its kernel complements their span
on the model. The old form vanishes against that span. Hence rank
increases by exactly \(2q\) on the model, up to \(O(1)\) on the
actual spaces. The other rank changes by \(O(1)\). Earlier dimensions
on each curve agree up to \(O(1)\) between these two leaves because
their prefix is identical. By (1) the two signed size differences
therefore differ by \(2q+O(1)\) in absolute value. At least one has
absolute value at least \(q-O(1)\). \(\square\)

## Proof of the one-size theorem

The marking gives \(N_h\) by Mazur–Rubin, and the two maps in the
definition bound the ratio of orders in either direction by \(C^2\)
for a kernel and cokernel bound \(C\). For necessity, the
[full-image](HECKE_FREY_MAZUR_TWISTS.md#one-size-at-one-height)
and [cyclic cubic](HECKE_CYCLIC_CUBIC_SELMER.md) theorems handle
either residual module irreducible. At \(h=1\) use the
[four-torsion criterion](HECKE_REDUCIBLE_SELMER.md). Hence suppose
\(h>1\) and both modules reducible. We prove the contrapositive.

### Different residual modules

Their division fields differ since any nontrivial reducible action
at two is a transvection determined up to conjugacy by its quadratic
field. Label the curves so \(A\) has quadratic field. Use an even
number \(n\) of primes splitting on both four-torsions and killing
all old residual cocycles, in the construction of R. We claim the
two step 1 models can be taken to be the entire plane at every prime
for \(E\) and the first coordinate alone for \(A\).

Here are the simultaneous choices. Enlarge the old set \(S_0\) to
detect old classes for both modules and for the trivial scalar
module, as in the [localisation proof](HECKE_FREY_MAZUR_TWISTS.md#smaller-images-for-quadratic-twists).
For each prime the second column of R is zero locally at \(S_0\)
by the vanishing old evaluations and the perfect pairing with the
chosen complement. In a quadratic module its second coordinate is
a scalar character, since the nonidentity matrix is \(I+e_{12}\).
For the trivial module use the scalar construction of R. These scalar
characters agree for the two curves. Their difference has zero
inertia at the new prime, is unramified outside \(S_0\), and vanishes
locally throughout \(S_0\). Thus the scalar array, including its
diagonal with common Frobenius lifts, is shared.

For each earlier prime, conjugates of its inertia allow changes of
the scalar bit and the upper entries for the quadratic modules.
The available vectors are \((1,\epsilon_A)\) or
\((1,\epsilon_E,\epsilon_A)\), with all bit patterns in the last
positions since the two quadratic fields, when both present, are
distinct. They span. These elements fix the old data, the two
four-torsions and the other earlier columns. Chebotarev and
reciprocity as in R therefore allow zero scalar off-diagonals and
arbitrary alternating upper arrays independently. The diagonals of
the upper arrays are zero by R (4). Use the common local twist bits
to cancel the scalar diagonal and one extra ray-class prime as in R.
Take the upper array zero for \(E\) when present and a sum of disjoint
swaps for \(A\). The claimed kernels follow from R (2)–(3). The
first contains \(n/2\) independent pairs of columns, so the lemma
at \(j=1\) applies.

### The first differing level

Let the last agreement be at \(2^k\), \(1\le k\le h\), so the
marking fails at \(2^{k+1}\). If \(k=h\), bounded differences of
\(m_{h-1}\) follow from the common marking by Mazur–Rubin. Now H's
higher separation theorem and (1) suffice. Suppose \(k<h\).
We still have
\[
             m_{k-1}(E^u)-m_{k-1}(A^u)=O(1)                       \tag{3}
\]
with \(m_0=0\). Two useful outcomes at step \(k\) are the following.

* One dimension is unbounded and the other bounded. Then (1), (3)
  and monotonicity of the \(F_i\) give the conclusion.
* One space contains arbitrarily many independent pairs of columns
  and the other has values on a single line. Apply the lemma with
  \(j=k\).

We use the models of H through step \(k\) in the longer tree. They
are valid for every continuation up to bounded errors. In particular
the common strict lifts and identities H (5) at step \(k\) are read
on a reference continuation at the prefix before that step. The
auxiliary supports outside the initial list still have bounded size.
The prescribed translations on \(E\) act identically on \(A\)
through this step since the residual modules are identified.

### Full endomorphism algebra or the first graph

First suppose the reductions \(W_k\) of endomorphisms through
\(2^k\) fill \(M_2(\mathbf F_2)\). The action through \(2^k\) is
scalar by H (3) and the following paragraph there. Write both next
digits as
\[
          \rho_B(g)=a(g)I+2^k B_B(g)\pmod {2^{k+1}},
          \qquad B=E,A,
\]
using the upper-left entry of \(\rho_E(g)\) for \(a(g)\) on both
sides. It is multiplicative modulo \(2^{k+1}\) since products of
off-diagonal entries vanish there. Thus the binary readings are
additive, and the traces agree by the determinant. Disagreement
means that no one conjugation matches all readings.

At \(k=1\) use R (2) directly. For \(k>1\) keep the entire inertia
space through step \(k-1\) as in H, using zero whenever the
endomorphism algebra stays full. At step \(k\) use H (8) on this
whole space with \(B_E\), and hence with \(B_A\) on the partner
by H (5). Indeed the commutator is \([B_E,T]\), and the difference
is \(B_A+B_E\). The rank-bounded symmetry correction is common.
We obtain exactly the tests of R (2) with the common trace bit
\(t\). The trace now need only be additive. It need not describe
splitting of \(-1\).

We give the details ensuring the required kernel shapes. Repeat
each test as in [R, How to repeat a block](HECKE_REDUCIBLE_SELMER.md#how-to-repeat-a-block).
A balanced vector has zero trace-weighted sum of its entries.
Balanced solutions in one copy extend by zero, and an invertible
diagonal block leaves the entire repeated operator invertible.

1. For a trace-zero colour, test one vertex with each scalar shift.
   Distinct nullities give either an invertible side or nullities
   two and one. In the latter case the smaller space lies on one
   line and the larger is the whole plane in each copy. Pair
   different copies to obtain independent columns.
2. For trace one, a determinant discrepancy gives an invertible
   side and a balanced solution on the other by the two-vertex
   projection test of R.
3. If all these tests agree, the [conjugation argument of R](HECKE_REDUCIBLE_SELMER.md#full-rational-two-torsion)
   leaves only the discrepancy \(P_0,P_0+I\) on an odd colour with
   a common even reading \(N=e_{12}\), up to simultaneous scalar
   shifts, where \(P_0=\operatorname{diag}(0,1)\). Indeed the even
   readings modulo scalars align by permuting the three nonzero
   nilpotents, and the two nullities determine their scalar parts.
   Adding an even nilpotent to an odd matrix tests the opposite
   off-diagonal entry by the change of determinant. Two independent
   even directions therefore determine both off-diagonals. Add even
   readings to get both zero. If the diagonals still differ, the
   \(P_0,P_0+I,N\) test below applies.
   With just \(N\) available, a lower-left one determines the upper
   entry by the determinant and conjugation by \(I+N\) adjusts the
   diagonal. For lower-left zero that conjugation adjusts the upper
   entry. With no even direction one odd conjugacy suffices.
   Agreement on the even subgroup and one odd element propagates
   by additivity.
4. Use R (5). Its larger kernel has all
   \((x,x,(P_0+I)x)\), with \(x\) arbitrary. Taking \(x=(1,1)^t\)
   gives independent columns within each copy. On interchange the
   constraint is \(Nx=0\), so \(x\) lies on the first line and the
   other two entries do too. The solutions on both sides are
   balanced. Hence no new solutions outside that line arise on
   repetition, by induction over the blocks.

It remains at \(k=1\) to check the quadratic residual case. Use
[R (3) and its quadratic-field tests](HECKE_REDUCIBLE_SELMER.md#quadratic-two-division-field).
The even one-vertex and swap tests give the following refinement.
If exactly one of \(c,c'\) is one, the side with zero lower entry
can be taken as the reference by using the corresponding free scalar
shift and alternating array. On two equal even vertices set the
scalar array zero on the triangular side and choose its upper
alternating array zero or the swap. That side is singular. On the other
side the lower block is \(I\) and
elimination gives the chosen upper array plus a scalar matrix.
Choose zero for scalar one and the swap for scalar zero. Thus one
side is invertible. If \(c=c'=0\) but the readings differ, the
one-vertex test with zero reference array gives an invertible
partner or, for a nonzero upper difference alone, a full plane
against the first line.
For \(c=c'=1\) unequal determinants give the invertible comparison.

Otherwise the alignment in R gives \(c=c'\) everywhere and constant
differences \(d,z\) on the odd coset after conjugation. The odd
\(c=1,z=1\) test has an invertible side. In the odd \(c=0,d=1\)
four-vertex test the larger side has the balanced solutions
\(u=(a,a,b,b),\ v=(0,f,f,0)\), giving independent columns for
\(a=f=1,b=0\). The other side has \(v=0\) even after repetition.
Indeed inductively the earlier blocks contribute zero to the bottom
equations and a constant vector to the top equations. The bottom
forces \(v=(a,a,b,b)\), and the differences in rows \(1,2\) and
\(3,4\) of the top equations still force \(b=a=0\). This proves
the line condition. In the absence of these discrepancies the final
conjugations and coboundary correction of R give a marking, excluded
by hypothesis.

### A remaining plane of endomorphisms

Let \(k\ge2,\ \dim W_k=2\), and put \(W=W_k\).
We strengthen H's rectangular comparison. A rank difference alone
would give no control of subsequent terms in (1). We will realise
a square array whose kernels on one side are zero or lie on the
same line, with the other side large enough for one of the two
outcomes above.

Use free copies of \(W\) in two families as in H (12), with the
\(2r\) underlying columns of all \(r\) generators independent.
For each parameter \((\lambda,f)\) there the two blocks \(P,P'\)
are bilinear forms on \(W\times W\). Fix the nondegenerate alternating
form \(\epsilon\) on this binary plane and write
\[
        P(R,S)=\epsilon(CR,S),\qquad P'(R,S)=\epsilon(C'R,S).
\]
Here \(C,C'\) are linear operators on the space \(W\). The common
operators for \(f=0\) are exactly multiplication by \(W\).
Indeed the adjoint of multiplication by \(T\) is multiplication by
\(T^*\). To see this, take a nonscalar generator \(T\) and use
Cayley–Hamilton in the basis \(I,T\). The regular action has the
same trace and determinant as \(T\) on the original plane.
The forms \(\epsilon(aR,S)=\epsilon(a S^* R,I)\), \(a\in W\),
therefore exhaust the \(\lambda\)'s.

The two labelled lists \(C,C'\) cannot be simultaneously similar.
A similarity \(L\) would satisfy \(P'(LR,LS)=P(R,S)\), since every
invertible binary plane map preserves \(\epsilon\). The common
multiplication operators force \(L\) to be multiplication by a unit
\(s\in W\). Putting \(R=I,S=s^*\) gives \(LS=I\) and hence
\(f(\partial_k s+Zs)=0\) for all \(f\) killing \(\mathcal D_k\)
by H (12). This is the forbidden H (4).

Take the unital algebra of pairs generated by \((C,C')\), with
coordinate projections onto two subalgebras of \(M_2(\mathbf F_2)\).
We claim it contains either a pair with different invertibility or,
after exchange, a pair \((0,J)\) where \(J\) is nonzero nilpotent
and the entire second algebra preserves \(\ker J\).

To prove the claim, if both projections are injective, the two image
algebras are isomorphic by a map fixing the common multiplication
plane. This isomorphism is implemented by conjugation, as follows.

* In dimension two the map is the identity. In dimension four take
  the images of the matrix units, choose a nonzero vector in the
  image of the first projector and apply the image of \(e_{21}\)
  for the second basis vector.
* Every three-dimensional unital subalgebra is triangular in some
  basis. Indeed its orthogonal complement for \(\operatorname{tr}(XY)\)
  is a line stable under multiplication by the algebra on both sides.
  Its generator cannot be invertible, so its image is an invariant
  line. Dimension gives the whole triangular algebra. In triangular
  bases the unique nonzero nilpotent \(N\) must be fixed. The image
  of \(e_{11}\) multiplies \(N\) to \(N\) on the left and zero on
  the right, so it is \(e_{11}\) or \(e_{11}+N\). Conjugation by
  \(I+N\) effects the second choice.

This would give simultaneous similarity. Thus, after exchange,
some \((0,J)\) with \(J\ne0\) occurs. If invertibilities always
agree, \(J\) is singular and \(I+J\) invertible, so \(J\) is
nilpotent of rank one. For every second coordinate \(D\) the pair
\((0,DJ)\) also occurs, so \(\operatorname{tr}(DJ)=0\). In a basis
with \(J=N\) this kills the lower-left entry of every \(D\), proving
the claim.

Here is how to use this algebra calculation with only **linear**
blocks at step \(k\). Express the separating pair as a sum of words
in the generators. Starting from a variable \(x\in W\), compute
each word by new variables and equations \(y+Cz=0\) for successive
letters, where \(z\) is the preceding variable. Add the equation
that the sum of the outputs vanishes, using \(x\) for an empty word.
This square array uses only sums of allowed blocks, including the
common identity. With the new variables first, it has shape
\[
             \begin{pmatrix}U&B\\ D&F\end{pmatrix}
\]
with \(U\) unit triangular and Schur complement \(F+DU^{-1}B\)
equal to the selected word sum. This holds for both coordinates.
The kernel projects isomorphically to the kernel of that sum via
\(x\). The kernel of the adjoint for the direct sum of \(\epsilon\)'s
does the same for the adjoint sum. These are precisely the two
parts of the radical of the symmetric form with this cross array
and zero within-family blocks.

An invertibility discrepancy therefore suffices by repeating the
array. In the other case the first kernel has \(x\) arbitrary.
Taking \(x=I\) on each separate copy gives independent pairs of
columns, because their components in the distinguished generators
are the identity and all generator columns were independent. On
the second side the sum and its adjoint have kernel \(\ker J\).
Every letter and its adjoint preserve that line, the latter by
the binary adjugate formula. Triangular substitution, also in the
adjoint system, keeps **all** entries on this line of \(W\).
The line is an ideal for multiplication by \(W\). Its nonzero
matrix in the original residual plane is singular, since otherwise
the ideal contains a unit. Thus every inertia value on that side
lies in the image of this one rank-one matrix. H (12) supplies the
whole repeated array with bounded total error. The variation lemma
applies.

### Only scalars remain

Let \(W_k=\mathbf F_2 I\). Use [H, Scalar algebra](HECKE_REDUCIBLE_HIGHER_SELMER.md#scalar-algebra)
with even \(r\) arbitrarily large. Just before step \(k\) the model
is \(X\oplus Y'\) with \(\dim X=r,\ \dim Y'\le r\). In H (9) or
(11) there is at most one extra vector per generator. Write
\(Y'=Y_0\oplus Y_1\) for a nonsingular summand of the common
restriction and its radical. The choice of the two cross matrices
in H has the following consequences, writing \(a_i=\dim Y_i\).

* On \(E\) the form is zero on \(X\), has zero cross terms with
  \(Y_1\), and the cross matrix with \(Y_0\) has zero Schur
  correction. Hence its radical is \(X'\oplus Y_1\), where \(X'\)
  is the graph over \(X\) of a linear map to \(Y_0\).
* On \(A\) the form is nonsingular already on \(X\oplus Y_0\).
  Thus \(f_k(E^u)=r+a_1+O(1)\) and \(f_k(A^u)\le a_1+O(1)\).

Keep the entire graph \(X'\) lifting on \(E\) for the remaining
steps. Indeed H (6)–(7) provide arbitrary alternating entries on
\(X\) and arbitrary cross entries against \(Y'\), with zero change
on \(Y'\times Y'\), up to bounded rank. For (9) use the independent
columns there, and for (11) use the functionals on the old plane
copies, evaluating on the nonzero \(T+\lambda I\) or its adjoint.
This freedom persists on \(X'\oplus Y''\) for any \(Y''\subseteq Y_1\).
First prescribe the cross entries against \(Y''\), extending by zero
on \(Y_0\), then prescribe the entries on \(X\) to get the required
restriction on the graph. Kill the reference on \(X'\) and all its
cross entries. The next radical again has that form with a smaller
\(Y''\), up to bounded errors. This uses only the reference on \(E\)
after step \(k\).

Consequently \(f_i(E^u)\ge r-O(1)\) while
\(f_i(A^u)\le a_1+O(1)\le r+O(1)\) for \(k<i\le h\).
The gap at \(k\) is at least \(r-O(1)\) and every later contribution
is bounded below by \(-O(1)\). Equations (1) and (3) finish the proof
of the one-size theorem. \(\square\)

## Checks and review scope

The [binary checker](hecke-slice-profiles/replay/check_reducible_selmer.py)
was run internally from the repository root with CPython 3.12.3 and
the standard library.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_reducible_selmer.py
~~~

In addition to the earlier block and commutator checks, it found
46 distinct subalgebras of \(M_2(\mathbf F_2)^2\) containing a common
diagonal copy of a unital plane and having matching invertibility on
every pair. Starting from the seven planes, it adjoins every possible
next pair and closes under sums and products, discarding algebras as
soon as invertibility differs. Of the 46, the 27 without simultaneous
conjugacy passed the invariant-line test. For the last rank change it
checked all \(64^2\) pairs of alternating four-dimensional diagonal
blocks with zero cross block, two specified independent column pairs
and \(q=1\). These are supplementary controls on binary algebra.

Both proofs are internal. In particular specialist review should check
the simultaneous version of the translation lemma, the common scalar
characters for different residual fields, the two radicals of the
linearised array, the persistence of the graph in the scalar case,
and the discriminant ratio with common factors. No independent review,
external Lean replay, formalisation of the deductions, density estimate
or optimality claim is made.
