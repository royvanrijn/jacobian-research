# An explicit rank-one progression in Zheng’s quartic K3 pencil

Put \(c=(27/256)^7\) and write
\[
 S(t)\colon F=-x^4+x^3y+y^3z+z^3w-ctw^4=0\quad\text{in }\mathbf P^3.
\]
This is [Zheng, 2612.07734v1, (1.1)](https://hexagonmath.org/pdf/2612.07734v1).
His Lemma 4.1 controls bounded-degree specializations outside a finite
ineffective set. We verify its desired K3 group conclusion directly on a
congruence class. Nothing here decides membership in the exceptional set
he chooses for the **two** pencils.

**Theorem ZQ1 (two good fibres).**
Let \(t=a/b\) in lowest terms, with
\(\gcd(b,35)=1\) and \(a+3b\equiv0\bmod35\). Then \(S(t)/\mathbf Q\)
is a smooth K3 surface of geometric Picard number one. Its transcendental
rational Hodge structure \(T\) has dimension 21, endomorphism field
\(\mathbf Q\) and Hodge group \(\mathrm{SO}(T)\) for cup product.

This includes \(t=-3\), every integer \(-3+35k\), and every \(t=1-m^2\)
with \(m\) integral at 5 and 7 and \(m^2\equiv4\bmod35\). For integers
the last condition is \(m\equiv 2,12,23,33\bmod35\).

**Theorem ZQ2 (trace separation).**
The four parameters
\(-3,-143,-528,-1088\) have pairwise zero rational Hodge Hom on \(T\).
In fact there are 17 mutually separated congruence classes of \(m\)
and a computable infinite sequence with every pair separated, all in
the square subfamily of ZQ1. Here separation of classes means any two
members from different classes. It makes no assertion within one class.

**Corollary ZQ3 (conditional cycles).**
Assume the quartic determinant,
product and Chow lifting inputs of Zheng v1 specified [below](#products-and-compatible-cycles).
Every finite product of ZQ1 surfaces, allowing repetitions, satisfies
the rational Hodge conjecture, the Tate conjecture in all codimensions
for every \(\ell\) and cohomological semisimplicity over every number
field. For the entire square subfamily above there is one compatible
system over \(\mathbf Q\) of graded rational Chow representatives of
the Hodge rings, respecting pullback and pushforward for coordinate
projections, permutations and diagonals. On the separated sequence
only hyperplanes, diagonals between copies of the same surface and
pullbacks of its determinant generator on the 21st power are needed.

## Two reductions

In characteristics other than 2 and 3, the derivatives at \(w=0\)
force \(z=y=x=0\). At \(w=1\), if \(x=0\) the derivatives force
\(y=z=t=0\). Otherwise they give successively
\(y=4x/3,\ z=-3x/16,\ x=-3^6/2^{14},\ z^3=4ct\), hence \(t=1\).
Thus the displayed integral models at 5 and 7 have smooth special
fibres at \(t=2,4\), respectively. They are flat quartic hypersurfaces
(the defining polynomial is primitive), so give good reduction.
Smooth quartics are K3 surfaces by adjunction and the hypersurface
exact sequence. These reductions are shared by every parameter in ZQ1.

Use geometric Frobenius \(F_p\) on untwisted second cohomology and
\(A=F_p/p\) on the twist. For \(q=p^r\) set
\[
 u_r=\#S(\mathbf F_q)-1-q-q^2.
\]
By the trace formula this is the untwisted primitive trace. The
[exact computation](#computing-the-traces) gives the following data.

| \(r\) | \(p=5\) | \(p=7\) |
|---:|---:|---:|
| 1 | 0 | 0 |
| 2 | 0 | 0 |
| 3 | −150 | −735 |
| 4 | 500 | 2744 |
| 5 | 12500 | 36015 |
| 6 | 26250 | 280917 |
| 7 | −153125 | 5411854 |
| 8 | −937500 | 941192 |
| 9 | −6000000 | 118943139 |
| 10 | 65625000 | 1305315655 |
| 11 | 17187500 | −14267882475 |

On **full** \(H^2(1)\), Newton's recursion from \(a_0=1\) is
\[
 k a_k=-\sum_{i=1}^k a_{k-i}(1+u_i/p^i).
\]
The middle coefficient \(a_{11}\) of \(\det(1-UA)\) is \(2/5,2\)
respectively. Orthogonality makes the coefficients reciprocal up to
\(\det A=\pm1\), so the nonzero middle coefficient forces the plus
sign. In particular we need no input about the arithmetic determinant.
The result is
\[
 \det(1-UA)=(1-U)^2 Q_p(U)/p,
 \qquad [U^{20-i}]Q_p=[U^i]Q_p .
\]

| \(p\) | coefficients of \(Q_p\), degrees 0 through 10 | \(Q_p(1)\) | \(Q_p(-1)\) |
|---:|---|---:|---:|
| 5 | 5, 5, 5, 7, 6, 2, 1, 2, 2, 4, 3 | 81 | 1 |
| 7 | 7, 7, 7, 12, 10, 7, 6, −2, −4, −7, −14 | 72 | 4 |

Neither \(Q_p\) has a root of unity. The checker divides by all 41
cyclotomic polynomials with \(\varphi(n)\le20\). Indeed
\(n\le 2\varphi(n)^2\) by multiplying the prime-power inequalities
(only \(2^1\) needs the factor 2), so \(n\le800\) suffices. For each
retained \(n\), all divisors were retained as well.

Every divisor class is defined over some finite extension. Its
Frobenius orbit therefore spans a space with root-of-unity eigenvalues
on the twist. Conversely the eigenvalue 1 has a two-dimensional
eigenspace, since the hyperplane splits off and the remaining 1 is
simple. The Tate theorem for divisors on K3 surfaces over finite fields
of characteristic at least 5 gives geometric Picard rank **two** at both
primes. See [Charles, Corollary 2](https://arxiv.org/pdf/1206.4002)
and [Madapusi Pera, Theorem 1 and §5.12](sources/madapusi-pera-1301.6326v3.pdf).

### Discriminants by an alternating form

One can recover the square classes without identifying any divisors
other than the hyperplane. Fix any \(\ell\ne p\). Write \(N\) for the
geometric Néron–Severi space over \(\mathbf Q_\ell\), and \(W=N^\perp\).
The full pairing has determinant class \(-1\) by smooth proper base
change to characteristic zero, comparison and the unimodular K3 lattice
of signature \((3,19)\). The Hodge index theorem makes \(N\)
nondegenerate. On \(W\), \(D=A-A^{-1}\) is skew-adjoint and invertible,
since neither sign is an eigenvalue there. Consequently the pairing
\((v,w)\mapsto (Dv,w)\) has square determinant (a Pfaffian squared).
As \(\dim W=20\) and \(\det(A|_W)=1\),
\[
 \det D=\det(1-A|_W)\det(1+A|_W)=Q_p(1)Q_p(-1)/p^2 .
\]
Thus \(\operatorname{disc}N\equiv -Q_p(1)Q_p(-1)\) modulo local
squares. The same holds over \(\mathbf Q\). The ratio is positive by
signature \((1,1)\), and all valuations away from \(p\) are even.
The only remaining possible nonsquare class \(p\) is nonsquare at
\(\ell=3\) for \(p=5\) and at \(\ell=5\) for \(p=7\).
The resulting signed classes are **\(-1\) and \(-2\)**.

### Rank and Hodge group

Apply [van Luijk, proof of Theorem 3.1 and Remarks 2–3](https://arxiv.org/pdf/math/0506416v2#page=4).
Specialization preserves intersections and injects on rational divisor
classes by nondegeneracy and smooth proper base change. Rank two in
characteristic zero would give an isomorphism of rational intersection
spaces with both reductions, contradicting their different discriminants.
The hyperplane supplies rank one.

The transcendental part is now primitive. It is simple, since any
proper summand missing the period line would consist of rational
\((1,1)\)-classes, and polarized Hodge structures split. By Zarhin,
as recalled in [Charles, §2.2](https://arxiv.org/pdf/1111.4117),
\(E=\operatorname{End}_{\rm Hdg}(T)\) is totally real or CM.
Its degree divides 21, excluding CM and making \(\dim_E T\) odd.
[Charles, Theorem 1(2), pp. 2–3](https://arxiv.org/pdf/1111.4117#page=3)
applies at either good place by the finite-field Tate theorem. It gives
\(2\ge 1+[E:\mathbf Q]\). Hence \(E=\mathbf Q\) and Zarhin's
Theorem 2.2.1, in the form of
[van Geemen, Theorem 2.8](https://arxiv.org/pdf/math/0609839#page=8),
gives \(\mathrm{Hg}(T)=\mathrm{SO}(T)\). This proves ZQ1.

## Separating the transcendental Hodge structures

A single trace mismatch needs a descent argument. Use the
[Galois action on Hodge maps in the K3 recognition proof](K3_FREY_MAZUR.md#the-galois-action-on-hodge-maps).
Over \(\overline{\mathbf Q}\) the primitive motives for absolute Hodge
cycles belong to the abelian category generated by motives of abelian
varieties, by [Madapusi Pera, Proposition 4.6(3)](sources/madapusi-pera-1301.6326v3.pdf#page=17)
after choosing orientations. His §1.1, Proposition 1.2 and Theorem 1.3
give full faithfulness of Betti realization here and compatibility of
conjugation with étale realization. One may extend primitive maps by
zero on the hyperplane. The primitive projectors are rational over
\(\mathbf Q\).

A nonzero rational Hodge map between two such \(T\)'s is an
isomorphism by simplicity and spans the Hom space by ZQ1.
Its adjoint times itself is a nonzero scalar, so it is a similitude.
Galois conjugation preserves the line and the multiplier, hence acts
by a sign. At any common good prime, taking traces at a geometric
Frobenius lift in a realization away from that prime forces
\[
 u_1(S(t))^2=u_1(S(t'))^2.
\]
This uses just the descent step of recognition. The density-one
criterion for **compatible** maps alone would not exclude a twist.
As a further consequence of [uniform lifting and recurrence](K3_FREY_MAZUR.md),
a pair separated here cannot have isomorphic full residual modules
over a number field \(K\) at any \(\ell>C([K:\mathbf Q])\) in that
theorem. Such an isomorphism would lift and restrict to an isomorphism
on \(T\). This last deduction uses the internal uniform theorem.

At \(p=37\), for \(m\equiv\pm j\) and \(j=2,3,\ldots,18\) in order,
direct counting gives
\[
 (-8,53,-33,27,34,15,22,12,18,5,-1,-7,-20,3,23,21,-17).
\]
The absolute values are distinct. Impose \(m^2\equiv4\bmod35\)
as well. Each choice of \(j\) gives infinitely many solutions by
the Chinese remainder theorem, even with \(m\equiv2\bmod35\).
The four examples use \(m=2,12,23,33\), giving \(j=2,12,14,4\).

### An infinite sequence using good primes only

For a prime \(p\ge109\), let \(n=p-1\). Modulo \(p\) the trace
\(u_1\) at good \(t\) equals
\[
 H_p(t)=[(xyzw)^n] F^n .
\]
Indeed the affine cone has \(1+(p-1)\#S(\mathbf F_p)\) points.
Summing \(1-F^n\) on \(\mathbf F_p^4\) kills every monomial except
ones with all four exponents positive multiples of \(n\), leaving
only the one displayed, with a minus sign. Thus \(H_p=\#S-1\bmod p\).

If \(e\) is the multiplicity of the last monomial, those of the
other four in reverse order are
\[
 d=n-4e,\quad k=n-3d,\quad b=n-3k,\quad j=(n-3b)/4 .
\]
These integers are nonnegative exactly for
\(20n/108\le e\le21n/108\). Each such \(e\) contributes one nonzero
coefficient \((-1)^j(-c)^e n!/(j!b!k!d!e!)\) at \(t^e\).
The interval has length at least one, so \(H_p^2\) is nonconstant
of degree at most \(7n/18<(p-3)/2\). The \((p-3)/2\) distinct good
values \(1-j^2\), \(2\le j\le(p-1)/2\), cannot all have the same
squared trace modulo \(p\).

Take the successive primes \(p_i\ge109\). Let \(b_i\) be the least
\(j\ge3\) in that range with
\(H_{p_i}(1-j^2)^2\ne H_{p_i}(-3)^2\) in \(\mathbf F_{p_i}\).
Define \(m_i\) as the least positive simultaneous solution of
\[
 m_i\equiv2\pmod{35p_i},\qquad m_i\equiv b_h\pmod{p_h}\quad(h<i).
\]
The first four are \(2,403412,7045327,2066386142\).
Every later surface has good reduction at \(p_i\) and a different
squared trace there from \(S(1-m_i^2)\). This proves ZQ2 for the
entire sequence, with no exceptional indices.

## Products and compatible cycles

Here the inputs from **Zheng v1** are conditional. For a single
surface, only the algebraicity of the determinant line from Theorem B
is needed for the Hodge assertion on all powers. Indeed Künneth
reduces to primitive tensors, since the ambient classes are algebraic.
The orthogonal invariant theorem for \(\mathrm{SO}_{21}\) gives products
and permutations of inverse pairings and volume tensors. The inverse
pairing is the primitive part of the diagonal, obtained by subtracting
\(\frac14\sum_{i=0}^2 h^i\times h^{2-i}\) with \(h\) the hyperplane.
Theorem B and Remark 3.2 supply the missing line on \(S^{21}\)
in codimension 21 over \(\mathbf Q(\sqrt{1-t})\). A reflection fixes
the generators from smaller powers and negates this line.

For mixed products use the quartic case of Zheng's (4.1), Lemma 4.2,
Proposition 4.3 and §4.3. The hypotheses at the start of §6 are
precisely full individual special orthogonal groups and a condition
on pairs of distinct **cubics**, vacuous here. ZQ1 supplies the first
hypothesis for every finite list. The joint connected group has one
factor for each Hodge linkage class. The intertwiners needed to move
primitive tensors between linked quartics are algebraic over the
algebraic closure by the isometry argument in Proposition 4.3.
Thus determinants and pairings suffice after these identifications.
Equation (4.1) identifies the connected invariants with the Hodge
invariants after scalar extension. Transfer from a common finite
extension realizes invariants for the full Galois group over the
base field. Reductivity of the identity component and averaging over
the finite component group give semisimplicity, as in §4.3.

Finally apply Zheng's Theorem 7.1 with the §6 field \(L\). For the
square subfamily \(1-t=m^2\), this field is \(\mathbf Q\) over
\(\mathbf Q\). Following §7.4 (proof of Theorem D),
choose one representative and orientation per linkage class, and
one lifted isometry from it to each other member. Enlarge any finite
list by its representatives. On two finite lists the sections agree
on the overlap by faithfulness on the union with these same choices.
This gives simultaneous sections. ZQ2 removes all links between
distinct members of the separated sequence, so Corollary 7.4 gives
the stated generators there. We use neither an effective version
of Theorem A nor a claim that the original exclusions in D are empty.

## Computing the traces

From the repository root run

```sh
python3 research/arithmetic/verify_zheng_quartic.py
```

The [checker](verify_zheng_quartic.py) uses the standard library,
integer arithmetic and exact fractions. It takes no external data
or seed. Here is the full reduction behind the computation, a
specialization of the Artin–Hasse method of Dwork (compare
[Chen, §2.4](https://arxiv.org/pdf/2003.12868)). In particular the
boundary of the projective torus must contribute.

### Splitting the additive character

Write \(H(X)=\sum_{j\ge0}X^{p^j}/p^j\) and
\(E(X)=\exp H(X)=\sum a_m X^m\). The coefficients are \(p\)-integral
by the product
\[
 E(X)=\prod_{p\nmid d,\ d\ge1}(1-X^d)^{-\mu(d)/d}
\]
(take formal logarithms and use the binomial series with
\(p\)-integral exponents). Differentiating gives
\(m a_m=\sum_{p^j\le m}a_{m-p^j}\), starting at 1.

Choose \(B=p\eta\) and \(\pi^{p-1}=B\) so \(H(\pi)/\pi=0\).
The equation for \(\eta\) has first terms
\[
 1+\eta+p^{p-1}\eta^{p+1}
 +\sum_{j\ge3}p^{L_j-j}\eta^{L_j}=0,
 \qquad L_j=(p^j-1)/(p-1).
\]
There is a unique solution reducing to \(-1\), by contraction.
For \(p=5,7\) and precision \(K\le14\), the displayed tail vanishes
modulo \(p^K\). The checker iterates the resulting fixed point map
\(K\) times and verifies the congruence.

For a Teichmüller lift \([a]\) of \(a\in\mathbf F_q\), including
\([0]=0\), the product
\(\prod_{i=0}^{r-1} E(\pi[a]^{p^i})\) is the additive character
\(E(\pi)^{\operatorname{Tr}(a)}\). Indeed before specialization at
\(\pi\), its formal logarithm in \(X\) is
\(H(X)\sum_i[a]^{p^i}\). Its \(p\)-th power therefore evaluates
to 1, since \(pH(X)\) is inside the convergence radius of the
exponential on \(|X|_p\le|\pi|_p\) (each term has valuation at least
\(1+1/(p-1)\)). The same holds for \(E(\pi)\), which is
\(1+\pi\bmod\pi^2\) and hence primitive. Comparison modulo
\(\pi^2\) distinguishes its powers and gives the asserted trace.

### A closed-walk sum

For \(\psi\) this additive character, orthogonality gives
\[
 \frac1{q-1}\sum_{\lambda\in\mathbf F_q^\times}
          \sum_{X\in\mathbf F_q^4}\psi(\lambda F(X))
 =\frac{q(1+(q-1)\#S(\mathbf F_q))-q^4}{q-1}=q u_r .
\]
Use \(F\) at \(t=-3\). Write \(M\) for the matrix of its five
exponent columns and \(C=(-1,1,1,1,[3c])\) for the lifted coefficients.
The last lift modulo \(p^K\) is the \(p^K\)-th power of any integral
lift of its residue, by separating the principal unit.

Expand the splitting products with multiplicities
\(m_i\in\mathbf Z_{\ge0}^5\) for the \(r\) successive powers of \(p\).
Put \(d_i=M m_i\), and use \(|\,\cdot\,|\) for coordinate sum.
The coordinate sums over Teichmüller representatives vanish unless
\(\sum_i p^i d_i\) is divisible componentwise by \(q-1\).
Each positive exponent then contributes \(q-1\), each zero exponent
\(q\). The average over \(\lambda\) further requires
\(\sum_i p^i|m_i|\) divisible by \(q-1\).

Equivalently we have a unique cyclic tuple with
\[
 d_i=pv_{i+1}-v_i,\qquad v_i\in\mathbf Z_{\ge0}^4,\qquad
 h(v_i)=|v_i|/4\in\mathbf Z .
\]
Indeed \(v_i=\sum_{j=0}^{r-1}p^j d_{i+j}/(q-1)\) with cyclic
subscripts. Rotation preserves divisibility since \(p\) is a unit
modulo \(q-1\), and \(|d_i|=4|m_i|\). Thus the vertices lie in
the real cone of \(M\) and have a common coordinate support of size
\(s\). Conversely the displayed equations imply both divisibilities.

Traverse a walk in reverse cyclic order. For an edge from \(u\)
to \(v\), sum
\[
 L(pu-v)=\sum_{Mm=pu-v}\prod_{j=1}^5 a_{m_j} C_j^{m_j}.
\]
The total omitted \(\pi\)-power on a closed walk is
\(\pi^{\sum_i |m_i|}=B^{\sum_i h(v_i)}\), so use edge weight
\(B^{h(v)}L(pu-v)\). Multiply each length-\(r\) trace by
\((q-1)^s q^{4-s}\) and sum over \(s\). The zero vertex alone gives
\(q^4\). Mixing different support sets of equal size in the matrix
causes no extra walks since \(v\le pu\) coordinatewise.

For a target \((x,y,z,w)\) the possible last multiplicities satisfy
\[
 \max(0,27w-9z,27w-9z+3y-x)\le108e
 \le\min(27w,27w-9z+3y).
\]
Indeed the other multiplicities are successively
\(w-4e,\ z-3(w-4e),\ y-3(z-3(w-4e))\) and \( (x-3m_2)/4\).
The last division is exact when the coordinate sum is divisible by
4. Nonempty real interval tests cone membership. Enumerating integer
\(e\) evaluates the coefficient.

### Precision and return paths

Take \(R=11\), \(g=3\) at 5 and \(g=2\) at 7, \(K=R+g\).
Compute \(q u_r\) modulo \(p^{2r+g}\). The Weil bound
\(|u_r|\le21q\) and \(p^g>42\) give unique centered recovery.
For nonempty support the valuation of each term is at least
\(r(4-s)+\sum_i h(v_i)\). Each height is at least one, so each
individual height is at most \((s-3)r+g\) for a surviving term.
This gives the vertex limits \(K\) for \(s=4\), \(g+s-3\) otherwise.
Every edge uses total multiplicity at most \(pK\).

Order by height, then lexicographically. For walks with given least
vertex of height \(h_0\), remove \(B^{h_0}\) from every edge.
The necessary precision for the remaining sum at length \(r\) is
\(g+(s-2-h_0)r\) digits. Use its maximum over \(1\le r\le R\) and
skip nonpositive precisions. Partial path weights can be discarded
when the next height increment \(h(v)-h_0\) brings their valuation
to this maximum. No subsequent step has negative valuation.

Let \(f(Z)\) count weighted first returns to the least vertex,
with all intermediate vertices strictly later. Path propagation
computes its coefficients through \(R\). The contribution to the
trace series for walks visiting this vertex is \(Zf'(Z)/(1-f(Z))\).
Indeed the ratio of \(\det(1-ZL')\) for the remaining weighted
matrix including that vertex to the determinant after deleting it
is \(1-f(Z)\) by the Schur complement. Take the negative logarithmic
derivative times \(Z\). This counts based walks even with periodic
returns. Coefficient recursion involves no division by a possible
nonunit. Finally restore \(B^{rh_0}\) and the support factor.

### Checks and limits

The internal run on CPython 3.12.3 reproduced both tables, the
17 traces at 37 and the four sequence terms. For \(r=1,2,3\) the
checker independently counts affine solutions by matching the values
of \(x^3(y-x)\) and \(ct-y^3z-z^3\) for each \(y\). It checks the
degree-two and degree-three field polynomials for roots. At infinity
\(y=1\) gives \(z=x^4-x^3\) and \(y=0\) gives one point, accounting
for \(q+1\). At 37 a direct three-variable loop also agrees with
the coefficient formula modulo 37. An internal negative test adding
one to the last trace at 5 was rejected by the polynomial check.

Independent replay and mathematical review remain open, particularly
the walk truncation, the lattice comparison and descent on the Hom
line. The underlying determinant construction in Zheng and its
prerequisites have not been independently established here. ZQ1 and
trace separation use no such construction.
