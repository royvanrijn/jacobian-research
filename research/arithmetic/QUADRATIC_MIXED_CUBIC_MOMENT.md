# Cubic fields at discriminants \(D\) and \(8D\)

Let \(\mathcal D(X)\) consist of squarefree \(1<D\le X\) with
\(D\equiv1\bmod4\). Write \(h(D)=|\mathrm{Cl}(\mathbf Q(\sqrt D))[3]|\),
\(M(D)=(h(D)-1)/2\), \(A=M(D)\), \(B=M(8D)\), and let \(\mathbf E_X\)
denote uniform averaging on this set. By class field theory \(M\)
counts cubic fields of the indicated fundamental discriminant
([Bhargava–Varma, Proposition 35, maximal case](sources/bhargava-varma-1401.5875v1.pdf#page=25)).
The [biquadratic decomposition](QUADRATIC_TORSION_FIELD_COUNTS.md#biquadratic-3-torsion-summed-by-field-discriminant)
gives \(h(D)h(8D)\) for the size of the three-torsion over
\(\mathbf Q(\sqrt2,\sqrt D)\), since \(\mathbf Q(\sqrt2)\) has class
number one. Thus the mixed bound
\[
              \limsup_X\mathbf E_X AB<1/6                         \tag{1}
\]
is equivalent to a limsup below \(7/3\) for this biquadratic mean.
The [unitary average](QUADRATIC_UNITARY_AVERAGE.md#the-matching-lower-bound)
gives the exact mixed limit \(1/36\) and biquadratic mean \(16/9\)
using the preprint inputs below. The discrepancy criterion then gives
lower density at least \(25/252\) in each direction \(A>0,B=0\)
and \(B>0,A=0\). The [fixed multiplier extension](QUADRATIC_UNITARY_AVERAGE.md#fixed-positive-multipliers)
uses the fundamental discriminant of the partner field.
These are internal written arguments. Independent review and the
all-plane comparison remain open.

## What the two margins imply

Both \(\mathbf E_X A,\mathbf E_X B\to1/6\) by
[Bhargava–Varma, Corollary 4 and §5.4](sources/bhargava-varma-1401.5875v1.pdf#page=3).
At two, \(D\) is odd, and \(8D\) ranges precisely over the fundamental
discriminants \(8\bmod32\) up to \(8X\), omitting 8. Indeed the
condition on the odd part is \(1\bmod4\). These are positive-density
local specifications. [Pagano's bound](sources/pagano-quadratic-3-torsion-second-moment-2026-12-03.pdf#page=2)
and Cauchy–Schwarz give \(\mathbf E_X AB=O(1)\).

Using the more precise **preprint input**
[Bhargava, v1, Corollary 29(i)](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=55)
gives
\[
 \mathbf E_X A^2,\mathbf E_X B^2\to7/36,\qquad
 \mathbf E_X A(A-1),\mathbf E_X B(B-1)\to1/36.
\]
Indeed the respective second moments of \(h\) are \(22/9\).
The resulting upper bound \(7/36\) misses (1) by \(1/36\).
Identical margins cannot suffice, as the coupling \(B=A\) shows.
Corollary 30 of that paper compares the reflected field of
squareclass \(-3D\), for which the ranks satisfy a pointwise dichotomy.
It gives no such identity for \(2D\).

**Proposition (A discrepancy criterion).**

With the stated inputs, (1) is equivalent to
\(\liminf_X\mathbf E_X(A-B)^2>1/18\). It suffices that the upper
density of rank pairs \((1,1)\) be less than \(7/54\). If the left
side of (1) is \(c<1/6\), the lower density of \(A>0,B=0\) is at
least \((1/6-c)^2/(7/36)\), also with the roles reversed.

*Proof.* Expand the square. For \(a,b\in\{0,1,4,13,\ldots\}\),
\[
 ab\le\mathbf1_{a=b=1}+\tfrac23(a(a-1)+b(b-1)).
\]
When both are at least four, use \(a^2\le4a(a-1)/3\) and the analogous
bound for \(b\). The other cases are immediate. The excess contributes
at most \(1/27+o(1)\). Finally \(A\mathbf1_{B=0}\ge A-AB\), so
Cauchy–Schwarz proves the assertion. Positivity alone uses just the
bounded second moment of Pagano. \(\square\)

For \(A_k={r_3(D)\brack k}_3\), the Gaussian binomial counting
\(k\)-planes, the required comparison is with **one** partner line:
\[
 \liminf_X\mathbf E_X[A_k(1-B)]>0.                               \tag{2}
\]
It implies infinitely many rank pairs \((\ge k,0)\), since any finite
set contributes \(o(1)\). A bounded second moment of \(A_k\) also
gives positive lower density. Replacing \(B\) by the number of partner
\(k\)-planes would allow partner rank \(k-1\). Even a positive **finite**
sum of \(A_k(1-B)\) suffices for existence at that \(k\). For \(k=2\),
\(A_2=A(A-1)/12\) by counting ordered distinct lines, and the known
marginal mean is \(1/432\). Neither its mixed comparison nor the
all-\(k\) assertion follows from the margins.

## Transferring the mark in the second-moment method

The next reduction allows the cubic field and the marked class to
belong to different discriminants. We use Theorem 4 of
[Bhargava, §§2–4](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=8)
as an imported short-vector estimate. The matrix count in his
Theorem 6 is **not** assumed for the new space.

Set \(\Delta=8D,\ K=\mathbf Q(\sqrt\Delta)\). A lift is a pair
\((J,\alpha)\) with \(J^3=(\alpha)\) modulo
\((J,\alpha)\mapsto(tJ,t^3\alpha)\). There are \(3h(\Delta)\)
lifts by units modulo cubes. Fix a representative of each. Its
lattice \(L=\alpha^{1/3}J^{-1}\subset\mathbf R^2\) uses real cube
roots in both embeddings and has covolume \(\sqrt\Delta\).
A primitive vector \(w=\alpha^{1/3}z\) gives
\[
 \beta=w^3=\alpha z^3=(y+c\sqrt\Delta)/2,\qquad
 x=w_1w_2,\qquad y^2=4x^3+\Delta c^2.                             \tag{3}
\]
Here \(x,c,y\) are integers because \((\beta)=(zJ)^3\) and
\(|x|=N(zJ)\). The ideal \(zJ\) is integral and not contained in
\(p\mathcal O_K\) for any rational prime, precisely by primitivity.
Conversely these ideal conditions recover the lift and the mark
uniquely from \(\beta\), since a real field has no nontrivial cube
roots of unity.

Choose any nonzero nonnegative smooth compactly supported weight \(W\)
in the positive quadrant. Normalize it by
\[
 \zeta(2)^{-1}\int_{\mathbf R^2} W(uv,u^3-v^3)\,du\,dv=1.
\]
The pullback is compactly supported since the product and difference
of cubes bound both variables on this region. Write
\[
 T_R(X)=\mathbf E_X A\sum_L R^{-2}\!
    \sum_{w\in L_{\rm prim}}
      W\left(\frac{x}{R^2\sqrt\Delta},\frac{c}{R^3\Delta^{1/4}}\right).
\]

**Theorem (Mixed removal of a primitive mark).**

\[
 \limsup_{X\to\infty}
 \left|T_R(X)-\mathbf E_X[A(3h(8D)-1)]\right|\ll_W R^{-2/3}
 \quad(R\ge1).                                                    \tag{4}
\]
In particular (1) is equivalent to
\(\lim_{R\to\infty}\limsup_{X\to\infty} T_R(X)<4/3\).
The unitary argument gives \(T_R(X)\to1/2\) for each fixed \(R\).

*Proof.* The identity lattice contributes zero for fixed \(R\) and
large \(\Delta\), since a nonrational integer has embeddings separated
by at least \(\sqrt\Delta\), and rational marks have \(c=0\).
For a nonidentity lattice put
\(s=\min(1,\Delta^{-1/4}\ell_\infty(L))\), with \(\ell_\infty\)
the first minimum. On the normalized covolume-one lattice its
weighted primitive count differs from 1 by
\[
                    O_W(\min(1,R^{-1}s^{-3/2})).                  \tag{5}
\]
For clarity, primitive vectors in a ball of radius \(O(R)\) number
\(O(1+R^2)\) by the disjoint triangles between successive directions.
For \(Rs\ge1\) apply Möbius inversion at scales \(U=R/n\) up to
\(n\ll R/s\). At \(U\ge1/s\) integrate over centered reduced cells of
diameter \(O(1/s)\). Taylor's linear term integrates to zero, giving
total error \(O_W(s^{-2})\) from \(O_W(U^2)\) cells. At smaller scales
only boundedly many rows parallel to the shortest vector occur, giving
\(O_W(1+U/s)\), including the integral. The omitted integral tail is
\(O_W(Rs)\). Thus the normalized error is
\(O_W((1+\log(1/s))/(Rs))\), proving (5) as in Bhargava's Theorem 5.

We need a short-vector bound with the **other** multiplicity \(A\).
On \(Y^4\le\Delta<2Y^4\) let \(N_\Delta(u)\) count nonidentity lifts
with \(s\le u\), \(0<u<1\). Theorem 4, (5) in Bhargava gives
\[
 \sum_\Delta (h(\Delta)-1)N_\Delta(u)
        \ll Y^4(u^2+Y^{-\eta})                                  \tag{6}
\]
for some \(\eta>0\), rescaling \(u\) by \(2^{1/4}\) and using the
ordinary second moment when that exceeds 1. This loses the entire
\(h=1\) contribution. We supply the missing estimate
\(\sum_\Delta N_\Delta(u)\ll u^2Y^4\) directly on this dyadic family.

Mark a shortest vector. It is primitive, and \(c=0\) would make
\(\beta\) rational with cube ideal, hence a rational cube by quadratic
ramification indices, giving the identity lift. Choose the sign so
\(1\le c\ll u^3Y\). Each \(x,y,c\) determines \(\Delta\) and at most
one marked lift. We have \(|x|\ll u^2Y^2\). For fixed \(c\), the number
of admissible residue pairs \(x,y\bmod c^2\) is \(O(c^2)\), as follows.

* At \(p^e\Vert c\), \(p\) odd, unit solutions of \(y^2=4x^3\bmod p^{2e}\)
  number \(\varphi(p^{2e})\) by the parameter \(y/(2x)\).
  If \(p\mid x\), then \(\beta\in p\mathcal O_K\), so primitivity
  forces ramification and \(v_p(x)=1\). The equation (3) then forces
  \(e=1\) and \(p^2\mid y\). This adds at most \(p\) pairs, keeping
  the bound \(p^{2e}\).
* For even \(c\), ramification at 2 and primitivity give \(v_2(x)\le1\).
  If \(v_2(x)=1\) and \(e\ge2\), the right side of (3) has
  valuation five, impossible. At \(e=1\) cancellation is possible
  and all 16 residue pairs modulo four cost a bounded factor.
  Each odd \(x\) allows at most eight residues of \(y\)
  modulo \(2^{2e}\), by dividing by four and counting odd square roots.

Put \(V=(cY^2)^{2/3}\). For \(|x|\ll V\), \(|y|\ll cY^2\).
Both interval lengths are \(\gg c^2\) at the indicated scales, because
\(c\ll Y\). Counting by the residues costs
\(O(VY^2/c)=O(Y^{10/3}c^{-1/3})\). For larger \(|x|\asymp H\)
only positive \(x\) occur, and for each such \(x\) the two \(y\)-intervals
have lengths \(O(c^2Y^4/H^{3/2})\). Sum the allowed numbers of residues
of \(y\) over an \(x\)-interval of length \(O(H)\) to get \(O(H)\),
since \(H\gg c^2\). Each residue costs \(O(1+Y^4/H^{3/2})\),
with 1 absorbed since \(H\ll Y^2\). Summing the resulting
\(O(Y^4/\sqrt H)\) geometrically gives the same bound as before.
Summing up to \(c\ll u^3Y\) proves the missing estimate.

Now \(N_\Delta^2\le3h(\Delta) N_\Delta\). By (6), the extra estimate
and Cauchy–Schwarz with \(\sum A^2\ll Y^4\),
\[
 \sum_\Delta A N_\Delta(u)\ll Y^4(u+Y^{-\eta/2}).
\]
At \(u=1\) use the ordinary second moments. Split (5) at \(s=R^{-2/3}\)
and sum dyadically above it. This costs \(O_W(Y^4(R^{-2/3}+Y^{-\eta/2}))\).
Summing dyadic discriminant intervals and dividing by
\(\#\mathcal D(X)\asymp X\) proves (4), shrinking \(\eta\) if necessary.
Finally \(A(3h(8D)-1)=2A+6AB\). \(\square\)

## The twisted rational orbits

**Proposition (A Hermitian realization).**

In \(T_R\) take each cubic field once, with a fixed integral index form
\(F\) of discriminant \(D\). Put \(L_0=\mathbf Q(\sqrt2)\),
\(\lambda=\sqrt2\) and \(Z^*=\overline Z^{\,t}\) over \(L_0\).
For a fixed \(c>0\), count pairs \(U,V\) of traceless matrices of
size three over \(L_0\), modulo simultaneous \(\mathrm{PGL}_3(L_0)\)
conjugacy, subject to the following tests.

1. Both are self-adjoint for a common nonsingular Hermitian form.
   Their span is totally isotropic for \(-\operatorname{Tr}(Z^2)/2\),
   and \(c\det(sU+tV)=F(s,t)\).
2. Put \(x=-2c^2\operatorname{Tr}(U^2V^2)\),
   \(y=-2\lambda c^3\det[U,V]\). Require \(x>0\) and
   \((y+c\sqrt{8D})/2\) to generate the cube of a primitive integral
   ideal in \(K\), in the sense following (3).

These rational orbits with the indicated arithmetic tests give exactly
the terms with \(x,c>0\) for the chosen field, one per marked lift.
Thus their weighted count with (4) gives an equivalent target. No
integral conjugacy statement is needed for this identity.

*Proof.* By [Bhargava, Lemma 9](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=12),
over an algebraic closure, the pairs with given \(F,c\) and invariants
\[
  x_0=-c^2\operatorname{Tr}(U^2V^2),\qquad y_0=-c^3\det[U,V]
\]
form a \(\mathrm{PGL}_3\)-torsor on \(y_0^2=4x_0^3+Dc^2\).
Here \(D\ne0\). Transposing both matrices preserves \(F,x_0\) and
negates \(y_0\). Thus self-adjointness gives rational \(x=2x_0\),
\(y=2\lambda y_0\), satisfying (3). Conversely take a mark as in (3)
with \(x,c>0\), and set \(x_0=x/2,\ y_0=y/(2\lambda)\). This solves
the torsor equation. In the compositum the two norm generators satisfy
\[
           (y_0+c\sqrt D)/2=\beta/\lambda^3.                       \tag{7}
\]

Here is the obstruction calculation for rationality over \(L_0\).
The torsor has a class in \(\mathrm{Br}(L_0)[3]\) by the boundary for
\(\mathrm{GL}_3\to\mathrm{PGL}_3\) and Hilbert 90 (taking determinants
kills the scalar cocycle cubed). Galois conjugation changes \(y_0\) to
\(-y_0\). Transposition identifies the torsors via inverse transpose
on the group, which inverts the central scalar cocycle. Hence the class
is anti-invariant. At a nonsplit place its invariant is therefore
zero, since the local invariant is fixed by field automorphisms and
2 and 3 are coprime. This includes the place over 2. At a split finite
place \(p\), \(\lambda\) is a unit in \(\mathbf Q_p\), and (7)
preserves the primitive cube ideal condition in the quadratic algebra.
Bhargava's Proposition 10 applies over \(\mathbf Q_p\) since \(F\) is
integral of locally fundamental discriminant, \(c\in\mathbf Z_p\)
is nonzero and \(x_0\ne0\). It supplies a point. The real places have
no Brauer three-torsion. By [Milne, III.2.1 and VII.7.1](sources/milne-cft403.pdf)
the class vanishes.

Choose an \(L_0\)-point. The pair \((U^*,V^*)\) has the same invariants,
so equals \((H U H^{-1},H V H^{-1})\) for a unique projective \(H\).
Uniqueness gives descent of the conjugator from the algebraic closure.
Applying the involution twice gives \(H^*=aH\) with \(a\bar a=1\).
Scalar rescaling by Hilbert 90 makes \(H\) Hermitian. The same trivial
stabilizer gives a single rational orbit. The inverse from (3) recovers
the mark and proves the assertion. \(\square\)

## One projective unitary group

**Proposition (Similarity and the trace form).**

One can require self-adjointness for the fixed antidiagonal matrix
\(J\) with entries 1 and replace projective linear conjugacy in the
preceding proposition by \(H(\mathbf Q)\), where
\[
  H=\mathrm{PGU}(J),\qquad
  H(\mathbf Q)=\{g\in\mathrm{GL}_3(L_0):g^*Jg\in\mathbf Q^\times J\}
                    /L_0^\times .
\]
This is the quasi-split group, with the flag of the first line
inside its perpendicular. Its real group is \(\mathrm{PGL}_3(\mathbf R)\).

*Proof.* The odd-dimensional local observation in
[Harris, §1](https://webusers.imj-prg.fr/~michael.harris/SatoTate/notes/unitarygroups.pdf)
applies. His global discussion assumes a totally imaginary extension.
Use [Gross, §3 and Theorem 3.1](https://abel.math.harvard.edu/~gross/preprints/incoherent.pdf#page=6)
for general quadratic extensions of number fields. For a Hermitian
matrix \(H_1\) set \(a=\det J/\det H_1\). The determinant ratio
of \(aH_1\) to \(J\) is \(a^2=N(a)\). At finite nonsplit places
rank and determinant modulo norms classify, including at two.
At every split place, including infinity, there is just one class.
Global uniqueness gives the required isometry. Equivalently, the
six-variable rational form \(H_1(v,v)\) has signature \((3,3)\),
so Meyer's isotropy theorem splits off a Hermitian hyperbolic plane,
and rescaling normalizes the remaining line.

For a pair in the torsor any two compatible Hermitian forms differ
by a rational scalar, since their ratio centralizes the pair and is
therefore scalar by Lemma 9 (the ordinary simultaneous centralizer
consists of scalars). Thus every conjugator between fixed-form pairs
is a similitude. The displayed projective quotient on rational points
uses Hilbert 90 for the restriction of scalars of the multiplicative
group. The action is free.

In the coordinates \(a,b,r,s\in\mathbf Q\), \(z,w\in L_0\),
\[
 Z=\begin{pmatrix}
 a+b\lambda & z & r\\
 w & -2a &\bar z\\
 s &\bar w & a-b\lambda
 \end{pmatrix},\qquad
 q(Z)=-3a^2-2b^2-rs-\mathrm{Tr}_{L_0/\mathbf Q}(zw).
\]
The cross terms give three hyperbolic planes over \(\mathbf Q\).
Thus the exact Witt decomposition is
\(\mathbb H^3\perp\langle-3,-2\rangle\), of index three,
signature \((3,5)\) and determinant square class \(-6\).
The binary summand is negative definite. In the displayed integral
coordinates the polar determinant is \(-1536\), since the trace
pairing has determinant 8. This differs from the split matrix
determinant class \(-3\). \(\square\)

The [weighted lattice calculation](QUADRATIC_UNITARY_AVERAGE.md#the-local-lattices-and-their-weights)
uses finitely many local types after an iterated cutoff on the level.
An inert prime dividing the moving squarefree part contributes
\(p^3+1\) in graph weight, compared with \(p^3-1\) for a split prime.
The [cusp estimates](QUADRATIC_UNITARY_AVERAGE.md#short-vectors)
and [mass calculation](QUADRATIC_UNITARY_AVERAGE.md#the-constant)
give \(\limsup_X T_R(X)\le1/2\) for each fixed \(R\).
The [conductor sieve](QUADRATIC_UNITARY_AVERAGE.md#removing-large-conductor-primes)
recovers the matching lower bound after imposing auxiliary splitting
conditions on the compact average.

## Exact finite test

For \(X=10^8\) the [enumerator](hecke-slice-profiles/replay/three_selmer_mixed.cpp)
gives the following counts. Rows are \(r_3(D)\), columns \(r_3(8D)\).

| Rank | 0 | 1 | 2 | 3 |
|---:|---:|---:|---:|---:|
| 0 | 14739134 | 2560196 | 26844 | 12 |
| 1 | 2494973 | 412446 | 3730 | 0 |
| 2 | 23234 | 3620 | 17 | 0 |
| 3 | 5 | 1 | 0 | 0 |

All other cells vanish. The size is 20264212, the sums of \(A,B\)
are 3018711 and 3098783 and the mixed sum is 442131. The mixed
mean is about 0.02182. Exactly 2518212 pairs have \(A>0,B=0\).
The respective sums of \(A_k,A_k B\) are \(26949,3701\) for \(k=2\)
and \(6,1\) for \(k=3\). The first \(D\)'s with rank pairs
\((1,0),(2,0),(3,0)\) are \(229,32009,39345017\).
These computations do not give a limiting density or an error term.

Here are the coverage details. Use
[Bhargava–Shankar–Tsimerman, Theorem 9 and Propositions 10–12](sources/bst-2013-davenport-heilbronn.pdf#page=8)
on integral binary cubics \(aS^3+bS^2T+cST^2+dT^3\).
A fundamental discriminant forces maximality by the index-square
formula (at two a quotient by four in the even family is \(2\bmod4\)).
The irreducible forms have trivial stabilizer since the cubic field is
non-Galois. The determinant twist on substitutions can be absorbed by
\(-I\). Use the positive Hessian with coefficients
\[
 P=b^2-3ac,\quad Q=bc-9ad,\quad R=c^2-3bd,\quad
 4PR-Q^2=3\delta,\qquad |Q|\le P\le R ,
\]
where \(\delta\) is the cubic discriminant. Positivity follows by
factoring the cubic over the reals into three distinct linear forms
and changing variables to \(ST(S-T)\) up to scalar.

A reducible form of this discriminant has a primitive linear factor
and quadratic cofactor with resultant of absolute value 1 (the same
square-divisor test). Move the linear factor to \(S\) and normalize
to \(S(aS^2+bST+T^2)\), \(b=0,1\) by a sign and a shear. Its Hessian
represents 1 along \(S=0\), uniquely up to sign since completing the
square gives \(3\delta S^2/4+(T+bS/2)^2\) and \(\delta\ge5\).
In reduced coordinates the first basis vector is shortest, so the
leading cubic coefficient is zero. Conversely such a zero implies
reducibility. The search thus uses \(a>0\).

For completeness, a reduced basis is obtained by taking a shortest
primitive vector and adjusting a completing vector by shears to
\(|Q|\le P\). In such coordinates a vector with second coordinate of
absolute value at least two has norm at least \(3P\) by completing
the square. The shortest vectors are just the first pair of signs if
\(P<R\), and both axes if \(P=R,\ |Q|<P\). The simultaneous equality
would give square discriminant. For each first vector there are two
orientations and one reduced shear per orientation, with two shears at
\(|Q|=P\). Thus after the sign choice \(a>0\) there are two forms
per orbit in the interior, four at either boundary. We give them
weights two and one respectively, then divide by four. Pairing \(b\)
and \(-b\) uses \(T\mapsto-T\), including the sign of \(d\).

Finally \(P^2\le\delta\le8X\) and
\[
 (2bP-3aQ)^2+27a^2\delta=4P^3 .
\]
Thus \(729a^4\le16(8X)\), \(a\le65\) and
\(|b|\le\sqrt P+3a/2<270\). The \(c,d\) loops cover \(0<P<29000\)
and \(|Q|\le P\), testing the inequalities again after integer
division. All intermediates fit signed 64 bits, using
\(|c|<25000,\ |d|<760000\) and the displayed bounds. The unsigned
16-bit weight counters are guarded on each addition. Each final weight
is checked to be \(2(3^r-1)\), so \(r\le9\), sufficient also for the
64-bit moment totals. As small checks, \(S^3-4ST^2+T^3\) gives the
irreducible discriminant 229, and 5 and 40 are below the minimum
allowed by \(27a^2\delta\le4P^3\) together with reduction.

Replay from the repository root with GCC 13.3.0 on 64-bit Ubuntu.

```sh
mkdir -p .scratch
g++ -std=c++17 -O3 research/arithmetic/hecke-slice-profiles/replay/three_selmer_mixed.cpp -o .scratch/three_selmer_mixed
.scratch/three_selmer_mixed
```

The count is an internal integer replay. The imported December preprint
results above are used at their stated scopes, without independent
verification of their proofs. No conclusion about [unbounded doubling gaps](HECKE_THREE_SELMER_QUADRATIC_CLASS_GROUPS.md#the-single-pair-and-the-split-case-of-mazur-rubin)
is claimed.
