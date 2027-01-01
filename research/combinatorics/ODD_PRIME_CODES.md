# Odd-prime codes from modular symbols

Fix an odd prime \(\ell\) and put \(k=\mathbb F_\ell\). For this
alphabet a single weight-two form suffices for the constructions
below. The arithmetic reading is a **Kurihara number**, a weighted
sum of modular symbols of that form indexed by a squarefree conductor.
It need not be a Fourier coefficient. Keeping the underlying
class instead gives [one signed localization per coordinate](ODD_PRIME_ORIENTATION.md#one-localization)
for all linear codes, with no affine restriction.

* One moving prime gives the uniform law on any labelled linear
  code with two sums per coordinate and one common denominator.
  The prime is restricted to an affine chart of relative density
  \(1-1/\ell\).
* Several moving primes and affine restrictions on normalized
  columns give every map between finite powers of \(k\). Two sums
  per coordinate and a shared denominator again suffice.
* The exact minimum \(m(h,\ell)\) for \(h\ge3\) holds for the
  signed Pfaffian with freely chosen coordinate units. The unit
  convention matters even for ternary codes of dimension three.
  The two-sum model has a different cost question.

The starting point is the [binary construction](../../unpublished/universal-binary-codes/main.tex),
Theorems 1.1 and 2.1. In odd characteristic the determinant of an
alternating matrix is a **square**. A vanishing test alone cannot
give the proposed alphabet. The arithmetic input that retains the
value of the square is [Kurihara and Sakamoto, Theorem 3.1](https://arxiv.org/pdf/2612.45776v1#page=15),
in the 29 December 2026 preprint. We derive the simultaneous
determinant identity from its rank-zero recurrences below. All
assertions using that input depend on the cited theorem.

## An alternating matrix for cyclic twists

Let \(E/\mathbb Q\) have good reduction at \(\ell\), surjective
action on \(V=E[\ell]\), and \(\operatorname{Sel}_\ell(E)=0\).
Let \(\Sigma\) consist of \(\ell\) and the finite bad primes.
We use good primes \(r\notin\Sigma\) with **nonidentity unipotent**
Frobenius on \(V\). Equivalently \(r\equiv1\bmod\ell\) and
\(E(\mathbb F_r)/\ell\) has dimension one. Complete splitting in
\(\mathbb Q(V)\) would give dimension two.

**Theorem (Cyclic twist graph).** There is a positive-density set
\(\mathcal P\) of these primes and, after choices of local bases, an
alternating matrix \(A\) on it over \(k\). For every nonempty even
finite \(U\subset\mathcal P\) there is a Dirichlet character
\(\chi_U\) of order \(\ell\) and conductor \(\prod_{r\in U}r\) with
\[
  \operatorname{Sel}_{\pi}(E^{\chi_U}/\mathbb Q)
      \simeq\ker A[U],\qquad \pi=1-\zeta_\ell .
\]
Here \(E^\chi\) is the dimension \(\ell-1\) kernel of the norm from
the restriction of scalars over the cyclic field cut out by \(\chi\)
to \(E\). The isogeny is taken in its cyclotomic action. For any
\(m\) fixed vertices the new column, up to simultaneous nonzero
scalar, has the law of a uniform vector of \(k^m\) up to scalar.
Bases can even be chosen once so every specified column has relative
natural density \(\ell^{-m}\). This last convention uses a residue
label and does not assert uniformity after fixing that label.

### Local and global conditions

**Proof.** Write \(K=\mathbb Q(V)\) and
\(D=K(s^{1/\ell}:s\in\Sigma)\), which contains \(\mu_\ell\) by the
Weil pairing. Choose a lift \(\sigma\in\operatorname{Gal}(D/\mathbb Q)\)
of one nonidentity unipotent matrix. Use the primes of this conjugacy
class, omitting a finite set as needed. This has positive natural
density by [Chebotarev, Theorem 3.1](../arithmetic/sources/lenstra-chebotarev-density-notes.pdf).
At each such \(r\) choose a place above it with arithmetic Frobenius
exactly \(\sigma\). Reduction at that place identifies \(\mu_\ell\)
with the order-\(\ell\) subgroup modulo \(r\). The character
\(\chi_r(a)=a^{(r-1)/\ell}\) in that identification satisfies
\[
             \chi_r(s)=\sigma(s^{1/\ell})/s^{1/\ell}
                    \quad(s\in\Sigma).
\]
Thus these values are constant in \(r\). Use exponent \(+1\)
at half the vertices of \(U\) and \(-1\) at the others and multiply
the characters. The product is ramified exactly at \(U\), locally
trivial at \(\Sigma\) and even at infinity. No disjointness of the
two original fields in the compositum is needed, including at three.

We use [Klagsbrun, Mazur and Rubin](../arithmetic/sources/klagsbrun-mazur-rubin-disparity-1111.2321v4.pdf),
Theorem 3.1, Lemmas 3.4 and 3.7, Theorem 3.9, Definitions 5.1 and
5.3, Lemmas 5.2 and 5.4 and Proposition 5.9 with its proof. Here
is the specialization. The Weil pairing gives a **symmetric** local
Tate pairing on degree-one cohomology. The Kummer conditions are
Lagrangian and the global sum of local pairings vanishes. The
\(\pi\)-torsion of the norm kernel identifies with \(V\). At \(r\)
the local space is a hyperbolic plane with unramified line \(L_r\)
and a unique transverse isotropic line \(M_r\). Ramification of
the character switches \(L_r\) to \(M_r\). Away from \(U\) the
conditions are unchanged, by local triviality at the exceptional
places and good unramified reduction everywhere else.

Choose generators \(e_r\in L_r,\ f_r\in M_r\) pairing to one.
Switch just the condition at \(r\) as an abstract Selmer structure.
The new group injects into \(M_r\) by base vanishing and has odd
dimension by Theorem 3.9. Hence it has one class \(c_r\) with
localization \(f_r\). On relaxing a finite set of primes these
classes form a basis, since subtracting their multiples to cancel
the transverse components leaves a base class. Define
\[
          \operatorname{loc}_i c_j=A_{ij} e_i+[i=j] f_i .
\]
The diagonal vanishes. Pairing \(c_i,c_j\) globally gives
\(A_{ij}+A_{ji}=0\) for distinct indices. The switched conditions
on a linear combination impose exactly the matrix kernel. This
proves the asserted twist formula.

### Uniformity and the scalar choice

Here is a version that also applies to independent base Selmer
classes before assuming base vanishing. For any independent
\(c_1,\ldots,c_m\in H^1(\mathbb Q,V)\) unramified outside a finite
set, the simultaneous unramified evaluations at a new prime of the
specified class are uniform on the quotient by common scaling.
In particular the zero vector has mass \(\ell^{-m}\) and each
projective point has mass \((\ell-1)\ell^{-m}\).

In fact \(-I\) lifts to a central element acting trivially on
\(D_0=\mathbb Q(\mu_\ell,s^{1/\ell}:s\in\Sigma)\). It fixes
\(K\cap D_0\) since the group of this intersection over
\(\mathbb Q(\mu_\ell)\) is an \(\ell\)-group. Thus \((-I,1)\)
exists in the compositum. The first cohomology of
\(\operatorname{Gal}(D/\mathbb Q)\) on \(V\) vanishes. Evaluating
a cocycle on the two orders of multiplication by this central
element expresses it as a coboundary since \(-2\) is invertible.
Consequently restriction to \(G_D\) preserves independence.
The joint image there is all \(V^m\). A proper submodule would
be killed by a nonzero equivariant map to \(V\), since \(V^m\) is
a sum of simple modules, and this map is given by scalar coefficients
since the full linear group has scalar centralizer.

The field cut out by the cocycles and \(D\) therefore has every
tuple of lifts above each element in the selected class. Projecting
to \(V/(\sigma-1)V\) independently in each coordinate gives uniform
vectors in a common one-space to the power \(m\). Under conjugation,
coboundaries disappear in coinvariants and the one-space changes
by a common isomorphism. The zero vector and each projective point
are therefore conjugacy-invariant events, so the counts give the
claimed natural densities. For the graph take the independent
classes of the fixed vertices. Evaluations give a row, hence also
a column up to sign.

For a concrete convention on rational primes, choose an auxiliary
prime \(t\equiv1\bmod(\ell-1)\) outside \(\Sigma\), omit it from
\(\mathcal P\), and fix a surjection
\((\mathbb Z/t)^\times\to k^\times\) of groups. It is only a
labelling modulus. The fields above for the \(c_i\) of graph
vertices are unramified at \(t\), whereas \(\mathbb Q(\zeta_t)\)
is totally ramified there. Thus the label of \(r\bmod t\) is
uniform and independent of the projective event by Chebotarev.
Choose bases in increasing order of the primes. Scale \(e_r\)
so that the first nonzero \(A_{ri}\) with \(i<r\) equals that label,
and scale \(f_r\) dually. If none exists take any dual bases. For
each fixed initial segment this rule lifts its projective vectors
to uniform vectors, since a nonzero vector on the segment has
its first nonzero entry there. Marginalizing proves the law for
any fixed finite subset. In particular every finite ordered
alternating matrix occurs by successive choices. The rule is
independent of the code. Without this convention the projective
law alone suffices for the modular-symbol constructions.

## A determinant identity for one weight-two form

Let \(f_E\) be the normalized newform associated to \(E\).
Assume \(\ell>2\) is good, the full \(\ell\)-adic image is
\(\mathrm{GL}_2(\mathbb Z_\ell)\), \(E(\mathbb Q_\ell)[\ell]=0\),
and \(L(E,1)/\Omega_E^+\) is an \(\ell\)-adic unit. For a finite
set \(U\) of the nonidentity unipotent primes write
\(n=\prod_{r\in U}r\). Fix a generator at each residue field and
let \(\lambda_r:\mathbb F_r^\times\to k\) be the homomorphism to
the additive group sending that generator to one. Use the
normalizations in [Kurihara and Sakamoto, §3.1, (7)–(8)](https://arxiv.org/pdf/2612.45776v1#page=15),
\[
 \delta_U=\sum_{a\in(\mathbb Z/n)^\times}
 \left[\frac an\right]^+_E\prod_{r\in U}\lambda_r(a),\qquad
 [x]^+_E=\frac{\operatorname{Re}(2\pi i\int_{i\infty}^{x} f_E(z)\,dz)}
                   {\Omega_E^+}\pmod\ell .
\]
Here the period is the integral over the real locus as in that
source. In particular \(\delta_\varnothing=L(E,1)/\Omega_E^+\bmod\ell\).
Simply reducing an order-\(\ell\) character modulo \(1-\zeta_\ell\)
would make every nonzero character value one. The weights above
retain the first-order information at each prime.

**Theorem (Simultaneous modular-symbol identity).** The base
\(\ell\)-Selmer group vanishes. For the matrix above there are
units \(d_i\in k^\times\), one per prime independent of the set, with
\[
       \delta_U=\delta_\varnothing\left(\prod_{i\in U}d_i\right)
                      \det A[U].                                      \tag{1}
\]
The identity holds even outside the chosen Frobenius subclass if
the graph is formed on all the indicated unipotent primes. On the
subclass and for nonempty even sets it detects vanishing of the
cyclic-twist \(\pi\)-Selmer group. No comparison with an
order-\(\ell\) twisted central value is required.

**Proof.** Apply [Kurihara and Sakamoto, §§1.3–1.4, 2.1 and Theorem 3.1](https://arxiv.org/pdf/2612.45776v1#page=9)
at exponent \(N=1\). Their primes have exactly the stated
conditions and their finite structure is classical. Their transverse
space is the self-annihilating kernel of restriction to
\(\mathbb Q_i(\mu_i)\), hence the unique \(M_i\). Their theorem
gives a rank-zero system with associated numbers \(\delta_U\).
The extra multiplier in that theorem is
\(\#E(\mathbb Q_\ell)[\ell^\infty]=1\). The theorem uses full
adic surjectivity. We do not use their later main-conjecture
criterion or assume ordinarity.

Use the class of \(f_i\) as basis of the singular quotient
\(C_i=H^1(\mathbb Q_i,V)/L_i\). Let \(\partial_i\) take this
coordinate and let \(\phi_i\) be projection onto \(L_i\) along
\(M_i\) followed by the finite–singular isomorphism to \(C_i\).
This composite is denoted by \(\varphi_i\) in the source.
Trivialize the factor \(C_i^*\) of \(\kappa_{S,i}\) by evaluation
at the chosen basis. The system gives classes relaxed at \(i\),
transverse at \(S\), finite elsewhere, with
\[
 \partial_i\kappa_{S,i}=\delta_S,\quad
 \partial_j\kappa_{S,i}=\phi_j\kappa_{S\setminus\{j\},i}\ (j\in S),
 \qquad -\phi_i\kappa_{S,i}=\delta_{S\cup\{i\}} .
\]
For \(S=\varnothing\) the first coordinate is a unit. Reciprocity
with a base Selmer class forces that class to localize to zero at
every such \(i\). A nonzero class would have a nonzero evaluation
by the one-class argument in the uniformity proof, a contradiction.

We can now use the basis \(c_j\). Write \(B_{ij}=-\phi_i(c_j)\).
Thus \(B=\operatorname{diag}(d_i)A\) with \(d_i=-\phi_i(e_i)\)
in local notation. For \(i\in U\) let \(z(U,i)\) be the column of
singular coordinates of \(\kappa_{U\setminus\{i\},i}\) on \(U\).
The recurrences give
\[
 z_i=\delta_{U\setminus\{i\}},\qquad
 z_j=-B_{j,U\setminus\{j\}}z(U\setminus\{j\},i)\quad(j\ne i),
 \qquad \delta_U=(B[U]z(U,i))_i.
\]
Inductively \(z(U,i)=\delta_\varnothing\operatorname{adj}(B[U])e_i^{\rm std}\),
where the last vector is the coordinate unit. The diagonal component
is the preceding determinant. For \(j\ne i\), replace column \(j\)
of \(B[U]\) by \(e_i^{\rm std}\), move row and column \(j\) together
to the last position and expand the bordered determinant. The
result is exactly the second recurrence. The convention for the
empty determinant is one. Multiplying by \(B[U]\) proves (1),
including for singular matrices.

One may absorb all \(d_i\) at once by replacing the weight
\(\lambda_i\) by \(d_i^{-1}\lambda_i\) in the sums. These weights
again come from generators, by lifting \(d_i\) to a unit modulo
\(i-1\) using the Chinese remainder theorem. The scaling is fixed
per vertex. We keep the original weights explicit below.

### Curves for every odd prime

**Proposition (Two levels suffice).** Use the following single
curve for the indicated alphabet, independently of the code and
its dimension. It satisfies all hypotheses of (1).

| \(\ell\) | Cremona label | Weierstrass coefficients | \(N_E\) | \(t\) | Point of order \(t\) |
| --- | --- | --- | ---: | ---: | --- |
| odd, other than 5 and 11 | [11a1](https://www.lmfdb.org/EllipticCurve/Q/11/a/2) | \([0,-1,1,-10,-20]\) | 11 | 5 | \((5,5)\) |
| 5 or 11 | [17a1](https://www.lmfdb.org/EllipticCurve/Q/17/a/3) | \([1,-1,1,-1,-14]\) | 17 | 4 | \((7,13)\) |

**Proof.** Both curves are semistable, with minimal discriminant
\(-N_E^t\), \(\#E(\mathbb F_2)=t\) and \(L(E,1)/\Omega_E^+=1/t\).
The [finite checks](replay/check_odd_symbols.py) are detailed below.
The point reduces with order \(t\) at \(\ell\). Since the number of
points over \(\mathbb F_\ell\) is at most \(2\ell+1<t\ell\),
it is prime to \(\ell\). The kernel of good reduction over
\(\mathbb Q_\ell\) is torsion-free by the formal logarithm on
\(\ell\mathbb Z_\ell\) for odd \(\ell\). This checks the local
factor in Theorem 3.1.

Apply [Serre, Proposition 21, printed p. 306](../arithmetic/sources/serre-1972-galois-torsion.pdf#page=49).
The bad valuation of \(j\) is \(-t\), prime to \(\ell\). If the
residual image were proper, the point count at two would be
divisible by \(\ell\), impossible. For full adic surjectivity,
use [Tate uniformization](../arithmetic/sources/tate-nonarchimedean-uniformization.pdf)
at the multiplicative prime, after at most an unramified quadratic
extension. The Tate parameter has valuation \(t\). Over the maximal
unramified extension the roots of unity of order \(\ell^a\) are
present and adjoining an \(\ell^a\)-th root of the parameter has
degree \(\ell^a\) by valuation. Hence inertia contains the full
upper unitriangular group on the Tate module. A conjugate moves
its fixed line to a line independent modulo \(\ell\). In the
basis of these two lines we have both full root subgroups, which
generate \(\mathrm{SL}_2(\mathbb Z_\ell)\) by elementary elimination.
The cyclotomic determinant gives every unit. This proves the claim.

### A ternary computation

Run from the root with SageMath 10.9 and assertions enabled.

    sage -python research/combinatorics/replay/check_odd_symbols.py

The checker evaluates the two plus symbols at zero and the rational
L-ratios. Both curves have connected real locus. The normalization
uses Sage's rational period comparison. Its bound on the Manin
constant of the optimal quotient holds by [Česnavičius, Theorem
2.11](../arithmetic/sources/cesnavicius-manin-semistable.pdf)
since the levels are squarefree. The two calls can share
normalization data. For 11a1 at
\(\ell=3\) the trace at three is \(-1\), so this example is ordinary.
Take primes \(67,79,97,103\) with respective generators \(2,3,5,5\).
Their groups of points modulo three have dimension one. In pair
order \(12,13,14,23,24,34\) direct summation gives
\[
  \delta_\varnothing=2,\qquad
  (\delta_{ij})=(2,0,0,0,1,1),\qquad
  \delta_{1234}=1\quad(n=52882363).
\]
Only the matching \(12|34\) can contribute. The check is therefore
\(\delta_\varnothing\delta_{1234}=\delta_{12}\delta_{34}\) with
both sides nonzero. This tests the determinant formula on unipotent
primes, without claiming that the four primes belong to a single
chosen subclass for the local character restrictions.

For the four-prime sum the checker adds integrals on continued
fraction edges, starting with \(\infty\to0\). Negating both endpoints
preserves the real part and permits determinant one. Matrices with
proportional bottom rows modulo 11 differ on the left by
\(\Gamma_0(11)\). For a bottom row \((x,y)\) with \(x\ne0\bmod11\)
use \(\left(\begin{smallmatrix}0&-1\\1&r\end{smallmatrix}\right)\)
with \(r=y/x\bmod11\). This gives \([1/r]^+_E-[0]^+_E\), interpreting
\(1/0\) as infinity. When \(x=0\) use the identity. The resulting
path sums agree with Sage on all 43452 unit fractions at the six
pair levels. The weights and symbols are even, so the four-prime
loop doubles a half sum with 4978688 nonzero-weight terms. This is
a finite internal check of the displayed case.

## One moving vertex and the price of a scalar

Let \(q\) be an odd prime power. Fix an alternating matrix \(A\)
on an ordered set \(F\), and a uniform random column
\(X\in\mathbb F_q^F\). For any odd subset \(S\) in the induced
order, append the moving vertex last and take
\[
 b_S(X)=\operatorname{Pf}\begin{pmatrix}
 A[S]&X_S\\ -X_S^{\mathsf T}&0
 \end{pmatrix}.
\]
Fix a subgroup \(C\le\mathbb F_q^\times\). A coordinate may read
\(c b_S\) with \(c\in C\) fixed before seeing \(X\). Include zero
coordinates among the required readings. Let \(N_C(h,q)\) be the
least size of a single \(F\) with one \(A\) realizing the uniform
law on every labelled linear code of dimension at most \(h\) and
arbitrary length. This is a finite-field problem. For \(q=\ell\)
the cyclic twist graph with labelled bases realizes the matrices
and the column law. A single-coefficient application would require
a compatible signed Pfaffian identity.

**Theorem (Scalar costs).** Put \(d=[\mathbb F_q^\times:C]\).
For \(d=1\) and \(h\ge3\), \(N_C(h,q)=m(h,q)\), achievable with
\(|S|+1\le 2h\). This equality holds also for \(h=2\) except at
\(q=3\), where \(N_C(2,3)=5\) and \(m(2,3)=4\).
For \(d>1\), put \(k=\lceil\log_2 d\rceil\). For \(h\ge2\),
\[
 m(h,q)\le N_C(h,q)\le m(h,q)+k+1.
\]
The upper bound is exact for \(h=2,3\).

**Proof.** Write \(S=\{i_1,\ldots,i_s\}\) in order. The Pfaffian
expansion gives \(b_S=w_S^{\mathsf T}X\), where \(w_S\) vanishes
off \(S\) and
\[
 (w_S)_{i_j}=(-1)^{j+1}\operatorname{Pf} A[S\setminus\{i_j\}].
\]
Replacing the last column by any column of \(A[S]\) makes the
Pfaffian vanish by alternation, so \(A[S]w_S|_S=0\). The row is
nonzero exactly for nullity one. Indeed a nonzero cofactor Pfaffian
gives rank \(s-1\). Conversely deleting any index nonzero on the
kernel line restricts the form to a complement of the radical,
where it is nonsingular.

As in [the binary proof](THETA_UNIVERSAL_POOLS.md), universality
amounts to the available rows containing some entire \(h\)-space
\(W\), including zero. For necessity request the code generated by
every column in \(\mathbb F_q^h\). The basis columns give independent
rows and every other row must be the prescribed linear combination
since every \(X\) occurs. Conversely those basis readings are
uniform, and any generator matrix can be padded to height \(h\).

Parametrize \(W\) by a linear isomorphism \(u\mapsto w(u)\).
Let \(I\) be the vertices where \(w_i\) is nonzero as a functional.
Put \(f_i=w_i\) on \(I\) and \(f_i=(Aw)_i\) elsewhere. On \(I\)
the functional \((Aw)_i\) vanishes identically since it vanishes
whenever \(w_i(u)\ne0\), a spanning set. For \(u\ne0\), if a
subset \(S\) represents the line of \(w(u)\), the forms \(f_i\)
indexed by \(G=I\mathbin{\triangle}S\) span \(u^\perp\). Indeed
all annihilate \(u\). Any vector \(z\) they annihilate has \(w(z)\)
supported on \(S\) and \(Aw(z)\) zero there, whence \(z\in\langle
u\rangle\) by the kernel line. Thus the nonzero projective columns
form a strong blocking set, meaning that the points in each
hyperplane span it. Its minimum size is \(m(h,q)\) by
[Alon, Bishnoi, Das and Neri, Theorem 2.8](https://arxiv.org/pdf/2305.15297#page=5).
Indeed a minimal linear code requires that support containment
between nonzero words imply proportionality. Evaluation gives
support containment for \(z\) inside that for \(u\) precisely when \(z\) annihilates
all the columns in \(u^\perp\). Thus the shortest length of a
minimal code of dimension \(h\) is the same minimum, since zero
and repeated projective columns may be deleted.

Take a smallest strong blocking set and change coordinates to include
the standard basis. Make the first \(h\) vertices mutually
nonadjacent and use representatives of the remaining points as
columns on these vertices. For \(u\ne0\), write \(T=\operatorname{supp}u\).
Projecting the points of the set in \(u^\perp\) onto \(T\) gives a
spanning set of \(u_T^\perp\). The included basis points there
project to zero. Choose \(|T|-1\) other points restricting to a basis
\(D\) of this hyperplane. The alternating block
\[
 \begin{pmatrix}0&D\\-D^{\mathsf T}&B\end{pmatrix}
\]
has kernel generated by \((u_T,0)\), realizing the desired line
with \(2|T|\) vertices including the moving one. When \(d=1\) all
scalars are free. Three nonadjacent basis vertices give zero, or
for \(h=2,\ q\ge5\) take three nonadjacent helpers from the \(q-1\)
available.

At \(h=2,\ q=3\), adding a third helper suffices. In a pool of
size four the four projective forms \(f_i\) must be distinct.
For two active vertices every helper joins both, so there is no
zero triple. For three active vertices the alternating active
block annihilates a plane and hence vanishes. An input avoiding
the three active kernels needs the whole active triple, which
only reads zero. With four active vertices every triple is the
support of some required nonzero row. No triple can then supply
zero, and singletons never do.

For \(d>1\) append a disconnected ordered block on \(0,\ldots,k\).
Take \(g\) generating \(\mathbb F_q^\times\) and use upper entries
\(B_{ij}=\lambda_j/\lambda_i\) where \(\lambda_0=1\) and
\(\lambda_{j+1}/\lambda_j=g^{2^j}\). On an even subset
\(i_1<\cdots<i_{2r}\) the Pfaffian is
\[
    \prod_{a=1}^r\lambda_{i_{2a}}/\lambda_{i_{2a-1}} .
\]
Subtract \(\lambda_{i_2}/\lambda_{i_1}\) times the second row
from the first and perform the same column operation. This clears
the first row beyond its second entry and preserves the Pfaffian.
Induction gives the formula. The intervals
\([i_{2a-1},i_{2a})\) can be the runs of any binary mask on the
\(k\) unit intervals, so the products run through every coset
modulo \(C\). Including the corresponding even subset multiplies
an old reading by this scalar. Pairing the moving vertex into the
new block would leave an odd component unmatched, and crossing
an even block incurs no sign. Two old basis vertices and one new
vertex give zero.

For sharpness let \(z\) be the number of zero forms \(f_i\).
If \(n=|F|\le m(h,q)+k\) then \(z\le k\). For each \(u\ne0\)
we need at least \(d\) different sets \(S\) realizing its line.
Each has \(G=I\mathbin{\triangle}S\) of the same parity, supported
on the forms vanishing on \(u\), and spanning \(u^\perp\). If the
hyperplane contains exactly \(h-1\) nonzero forms counted with
multiplicity, all are forced, giving at most
\(\max(1,2^{z-1})<d\) choices.

At \(h=2\) such a projective point exists since \(m(2,q)=q+1\)
and \(q+1+k<2(q+1)\). At \(h=3\) the sides of a triangle give
\(m(3,q)\le3q\). Choose a missing projective point, possible since
\(3q+k<q^2+q+1\). Among its \(q+1\) lines take one with least
nonzero multiplicity \(t\). Then
\[
  2\le t\le (3q+k-z)/(q+1)<4.
\]
The case \(t=2\) was excluded. If \(t=3\) then \(z\le k-3\).
Even ignoring spanning, fixed parity permits at most
\(2^{t+z-1}\le2^{k-1}<d\) subsets. This proves sharpness.

For example, \(m(3,3)=9\). The complement of a double blocking
set has no three collinear. Five such points would meet each line
in zero or two points, since the four lines through each selected
point already join it to the other four. Counting through an
outside point gives an even total, a contradiction. A triangle
attains nine. Thus the ternary cost in dimension three is nine
with coordinate scales and eleven without them.

## Reading linear codes by polarization

For any finite ordered alternating matrix in odd characteristic,
\(\det A=\operatorname{Pf}(A)^2\) in even size and the determinant
is zero in odd size. For instance, expand the Pfaffian as a signed
sum of perfect matchings. It is alternating and multilinear in the
vectors defining the Gram matrix of an alternating form, hence
transforms by the determinant under a basis change. Splitting off
hyperbolic planes and the radical proves the identity. In particular
a four-vertex reading is the square of
\(A_{12}A_{34}-A_{13}A_{24}+A_{14}A_{23}\).
The cycle expansion of the determinant includes cross terms from
this square. Even a single uniformly distributed symbol is impossible
from the normalized determinant alone. For raw sums in (1), any
two nonzero readings with the same moving prime have ratio in a
fixed square class, since its local multiplier cancels. Fixed
coordinate units do not remove this obstruction to a uniform pair.

**Theorem (Linear codes from one moving prime).** For every odd
prime \(\ell\) and \(h\ge1\) a pool of \(m(h+1,\ell)\) fixed primes
suffices for all labelled linear codes over \(k\) of dimension at
most \(h\), with one common moving prime. Use two Kurihara numbers
per coordinate and one shared nonzero Kurihara number, all from
the one form chosen above. Each conductor has at most \(2(h+1)\)
prime factors. On a common input event of relative density
\(1-1/\ell\) in \(\mathcal P\), a code of dimension \(b\) has every
word with relative density \(\ell^{-b}\). No output is tested.

**Proof.** Use the blocking set construction with \(h+1\) basis
vertices numbered from zero. The first \(h+1\) entries of the
moving column are denoted by \(Y,X_1,\ldots,X_h\). Use the event
\(Y\ne0\), equivalently \(\delta_{\{0,r\}}\ne0\) for the moving
prime \(r\), writing 0 for the anchor vertex. The projective law
alone makes \(x=X/Y\) uniform on \(k^h\) in relative density.
For an odd fixed subset \(S\) put
\[
             D_S(r)=\delta_{S\cup\{r\}}/\prod_{i\in S}d_i .
\]
Then \(D_S(r)=\delta_\varnothing d_r b_S^2\). For any linear form
\(L\) on the input, choose fixed sets and units with
\[
         b_{S_+}=a_+(Y+L(X)),\qquad b_{S_-}=a_-(Y-L(X)).
\]
Both target forms are nonzero even for \(L=0\), so no zero subset
is needed in dimension two. Every fixed set exists by the kernel
line construction, with each \(a_\pm\) known from its cofactor row.
Now
\[
       L(x)=\frac{a_+^{-2}D_{S_+}(r)-a_-^{-2}D_{S_-}(r)}
                       {4D_{\{0\}}(r)} .                              \tag{2}
\]
All moving scalars cancel. In particular neither a basis of \(L_r\)
nor a choice of sign of a square root at \(r\) is needed. Use the
generator columns as the forms \(L\) and count fibres. The pool
and event were chosen before the code. The auxiliary modulus used
to exhibit a uniform signed graph contributes no vertex to (2).

For example at three the ordered pair of normalized squares
\(((1+x)^2,(1-x)^2)\) is \((1,1),(1,0),(0,1)\) for \(x=0,1,2\).
Their difference recovers the symbol. In the model of one moving
prime, a shared nonzero denominator and fixed scalar multiples of
individual ratios, a single ratio per coordinate is insufficient
even in dimension one, by the square-class obstruction.

## Reading arbitrary maps

**Theorem (Finite maps).** For every odd prime \(\ell\), every
function \(k^a\to k^b\) is realized on uniform input by two
Kurihara numbers per output and one common denominator from the
same form. One may impose affine equations on the columns in a
fixed affine chart. In particular every subset of \(k^b\) of
cardinality \(\ell^a\) occurs with the uniform law.

**Proof.** First express each coordinate \(F\) as a polynomial,
using the point indicators \(\prod_i(1-(x_i-u_i)^{\ell-1})\).
Represent \(F+1\) and \(F-1\) as determinants with affine entries.
Here is a direct construction. In a directed acyclic graph use a
separate path for each monomial from a common source to a common
sink, with edge labels the factors of the term and its coefficient.
Use intermediate vertices to keep paths separate. In a topological
order, the strictly upper triangular weight matrix \(T\) gives
\((I-T)^{-1}_{s,t}\) equal to the sum of path weights. Border
\(I-T\) on the right by \(e_t\), below by \(-e_s^{\mathsf T}\)
and at the corner by zero. Its determinant is the desired sum by
the Schur complement. Pad with identity blocks to a common order
\(d\ge1\).

Take a fixed independent set of row vertices large enough for
disjoint blocks of \(d\) rows for every determinant and for one
identity block \(I_0\). Include a separate anchor row and extra
rows to record all \(a\) input symbols in the first column. Use
\(d\) distinct moving primes \(J\). In each column require a
nonzero anchor \(Y_j\) and divide the remaining entries by it.
The normalized columns are independent uniform vectors in the
density limit. Indeed for any prescribed tuple multiply the
individual column counts and discard coincidences, of density zero
as each bound grows. If \(m\) denotes the total number of rows,
prescribe all \((m-1)d\) normalized entries by the affine labels
above, using zero for spare entries. This parametrization is
injective because the inputs themselves occur. The restriction
has relative density
\[
        (1-1/\ell)^d \ell^{-((m-1)d-a)}
\]
among the distinct moving tuples. These are affine constraints
on **ratios**. With the fixed residue labelling of the graph one
can alternatively impose \(Y_j=1\) for each column. Then every
restriction is affine on the raw cross entries and the density
is \(\ell^{-(md-a)}\). Similarly (2) admits the single affine
constraint \(Y=1\) at density \(1/\ell\).

For a selected block \(I\) let \(M_I\) be its normalized square.
Since the fixed vertices have no mutual edges, every matching
uses only cross edges. Thus its Pfaffian is, up to sign,
\(\det(M_I)\prod_{j\in J}Y_j\), regardless of moving edges.
By (1),
\[
 \frac{\delta_{I\cup J}/\prod_{i\in I}d_i}
      {\delta_{I_0\cup J}/\prod_{i\in I_0}d_i}
                 =\det(M_I)^2.
\]
Subtract the two ratios for \(F+1,F-1\) and divide by four.
Taking a bijection onto the desired support proves the last claim.
All fixed units can be prescribed in the setup. The construction
bounds neither prime heights nor the work of summing the symbols.

## The single Fourier coefficient question

**Proposition (Integral-weight obstruction).** Let \(f\) be one
classical integral-weight modular form of fixed level and character
with coefficients in a number field. Let \(D\) be the dimension
of its Hecke span. Take any list of fixed positive integers \(n_i\)
and a common moving prime \(r\) avoiding them and the level.
Even with arbitrary nonzero fixed row factors and a common moving
factor, reductions of \(a_{n_i r}(f)\) at a fixed finite place,
when the scaled entries are integral there, span at most \(D\)
dimensions. This applies also to division by powers of the residue
characteristic depending on the row. For a normalized eigenform
the bound is one.

**Proof.** The coefficient of index \(n_i\) in \(T_r f\) is
\(a_{n_i r}(f)\) by [Diamond and Im, Proposition 3.4.3](https://wstein.org/edu/Fall2003/252/references/diamond-im/Diamond-Im-Modular_forms_and_modular_curves.pdf).
All columns are therefore images of vectors in a fixed \(D\)-space.
Every minor of size \(D+1\) vanishes in characteristic zero and
still vanishes after row and column scaling. Reduce these zero
minors where the entries are integral. This proves the bound, also
on any restriction of the moving primes. Scalars may be taken in
the completion, since the minor identities hold there first.

The bound applies to the integral-weight target of a Shimura lift.
On the half-integral-weight side the Hecke relation is at \(r^2\),
so this argument does not bound readings at squarefree multiples
by \(r\). A signed single-coefficient identity on that side, or
another construction outside the rank obstruction, remains open
here. The [orientation criterion](ODD_PRIME_ORIENTATION.md#a-single-coefficient-criterion)
separates agreement on pairs and quadruples, compatibility on larger
sets and balance of the moving scalar. The
[ternary obstructions](ODD_PRIME_ORIENTATION.md#two-weight-three-halves-tests)
rule out specific comparisons for the forms at levels 44 and 108.
The optimal pool for the two-sum model of (2) is also open.
An individual determinant or Selmer vanishing test supplies no sign.
No statement about entire Tate–Shafarevich groups follows from the
dimensions in this note alone.
