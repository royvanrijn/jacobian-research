# Optimal growth of Brauer invariants of a fixed K3 surface

Let \(X/K\) be a smooth projective K3 surface over a number field. Write
\(B=\operatorname{Br}(\bar X)\), choose a complex embedding and put
\[
 N=\operatorname{NS}(\bar X),\quad T=N^\perp\subset H^2(X(\mathbb C),\mathbb Z(1)),
 \quad V=T_{\mathbb Q},\quad t=22-\operatorname{rk}N.
\]
Let \(E=\operatorname{End}_{\rm Hdg}(V)\) be the **full** Hodge endomorphism
field and \(m=\dim_E V\). For real \(D\ge1\) set
\[
 M_K(D)=\max_{[L:K]\le D}|B^{G_L}|,\qquad
 \beta_{\rm Br}(X)=\inf\{b:\ \forall\varepsilon>0,\quad
 M_K(D)\ll_{X/K,\varepsilon}D^{b+\varepsilon}\}.
\]
Extensions need not be Galois. Finiteness of the maximum follows below.

**Theorem (Fixed-surface growth).**

There is a positive finite constant \(C_{X/K}\) such that, as \(D\to\infty\),
\[
 M_K(D)\sim C_{X/K}D^\beta(\log\log D)^\eta,\qquad
 \beta_{\rm Br}(X)=\beta=\frac{t}{\dim\operatorname{MT}(V)}.
 \tag{1}
\]

| Endomorphisms | Range | \(\beta\) | \(\eta\) |
|---|---|---|---|
| \(E\) totally real, including \(\mathbb Q\) | \(m\ge3\) | \(2/(m-1)\) | \(0\) |
| \(E\) CM with maximal real subfield \(F\) | \(m\ge1\) | \(2/m\) | \(1/m\) |

Here the maximum ranges over all extensions of degree **at most** the
budget. The equivalence need not describe the invariants over a
particular field of that degree.

For a Hodge-generic surface of geometric Picard rank one, \(E=\mathbb Q\),
\(m=21\) and \(M_K(D)\sim C_{X/K}D^{1/10}\). Picard rank alone is not
the input. For example, with \(t=21\), a cubic endomorphism field would
give \(m=7\) and exponent \(1/3\). A K3 of CM **type** has \(m=1\)
and growth \(C_{X/K}D^2\log\log D\). A CM endomorphism field can also
occur with \(m>1\), when the full unitary group matters.

The proof first finds the cost of fixing a subspace, then charges this
cost separately at every torsion depth. Equality at a positive depth
requires whole factors. The exact orders of the finite groups on the
first layer determine whether these equality cases yield a logarithmic
gain. The last step accounts for the Galois action outside the connected
group and gives the constant in (10). For the arithmetic quotient,
(11)–(13) below give the same asymptotic with a possibly smaller
constant. The two constants can differ by a factor of 64.

[Le Fourn–Lombardo–Zywina, v2](sources/le-fourn-lombardo-zywina-2208.02345v2.pdf)
define the pointwise stabilizer slope in §1.1. Their Proposition 3.5
already reduces its characteristic-zero optimization to isotypic sums,
and Proposition 5.7 gives the fixed-prime index estimate for a linear
group scheme of finite generic slope. Their Theorem 1.1 concerns
abelian-variety torsion under Mumford–Tate. We use their strategy,
giving the ranks, equality cases, exceptional-prime argument and
first-layer constants here. A bounded loss per prime would suffice
for the infimum but would discard the distinction in (1).

## Pointwise stabilizers

Put \(F=E\) in the totally real case. For the classification we use
Zarhin's description as stated in the proof of Proposition 6.2 of
[Cadoret–Moonen, author version, pp. 14–15](sources/cadoret-moonen-integral-adelic-mt.pdf#page=14).
The twist gives weight zero. The Hodge index theorem polarizes the
transcendental part, with the appropriate sign. It is simple since the
extreme Hodge lines have multiplicity one, and any complementary
rational summand of type \((0,0)\) would be algebraic by Lefschetz
\((1,1)\). Hence \(E\) is totally real or CM. The Mumford–Tate group
\(G\) is \(\operatorname{Res}_{F/\mathbb Q}G_0\), where
\(G_0=\operatorname{SO}_E(V,\Psi)\) or \(\operatorname{U}_{E/F}(V,\Psi)\),
respectively. The trace of the symmetric or Hermitian form \(\Psi\)
gives the polarization. In the first case \(m\ge3\). Indeed the extreme
lines occur together at one real embedding, and at \(m=2\) the split
\(\mathrm{SO}_2\) factors would give two commuting diagonal parameters
per embedding, contradicting the dimension of the full commutant \(E\).
Write
\[
 d=\dim_F G_0,\qquad
 (n,d)=(m,m(m-1)/2)\ \text{or}\ (2m,m^2),\qquad
 \alpha=d/n=1/\beta.
\]

**Proposition (Ranks and equality).**

For the representation over a splitting field of characteristic zero
or odd characteristic with the same split factors, let \(c(W)\) be
the rank of \(\mathfrak g\to\operatorname{Hom}(W,V)\) by restriction.
Then \(c(W)\ge\alpha\dim W\). Equality holds precisely for sums of whole
orthogonal factors or whole paired unitary factors, including the empty
sum. Otherwise the excess is at least \(1/2\).

In one orthogonal factor of dimension \(m\), let \(r=\dim W\).
The form identifies skew endomorphisms killing \(W\) with alternating
forms on \(V/W\), even if \(W\) meets its orthogonal complement. Thus
\[
 c(W)=\binom m2-\binom{m-r}2=\frac{r(2m-r-1)}2,\qquad
 c(W)-\alpha r=\frac{r(m-r)}2.                                     \tag{2}
\]
In dimension 21 a line costs 20 dimensions, a 10-plane costs 155
and the entire space costs 210. A totally isotropic plane incurs the
same cost as any plane of its dimension.

One split unitary factor is \(\mathrm{GL}(U)\) acting on \(U\oplus U^*\)
by the standard and dual actions. Write \(A,B'\) for the projections
of \(W\), of dimensions \(a,b\). The kernel consists of maps
\(U/A\to(B')^\perp\subset U\). Thus
\[
 c(W)=m(a+b)-ab,\qquad
 c(W)-\tfrac m2(a+b)=\tfrac12\big[a(m-b)+b(m-a)\big].               \tag{3}
\]
The right hand side vanishes only at \((0,0),(m,m)\).
Also \(\dim W\le a+b\). The pairing between the projections creates
no further saving. For a product of factors the ranks add on the
projections, whose dimensions sum to at least \(\dim W\), with equality
only for the direct sum. The excess is half-integral, giving the asserted
gap. These ranks are also the algebraic codimensions of pointwise
stabilizers. Near the identity the Cayley transform identifies
them with the indicated linear kernels in odd or zero characteristic.
Ranks and dimensions can be checked after scalar extension.

## From the geometric group to a product of local groups

Unimodularity, primitivity of \(T\), comparison and the Kummer sequence
give the equivariant identifications
\[
 \Lambda=T^\vee,\quad \Lambda_\ell=\Lambda\otimes\mathbb Z_\ell,\qquad
 B[\ell^\infty]=(\Lambda_\ell\otimes\mathbb Q_\ell)/\Lambda_\ell .
 \tag{4}
\]
See [Orr–Skorobogatov–Zarhin, v3, (21)–(22)](sources/orr-skorobogatov-zarhin-1809.01440v3.pdf#page=29).
The map from cohomology pairs against \(T\), with kernel \(N\).
At level \(\ell^j\) use division by \(\ell^j\), compatibly with the
torsion inclusions. Rationally identify the dual with \(V\) by the
polarization, keeping the actual dual lattice at every prime.

Write \(\Gamma\) for the image of \(G_K\) on this adelic lattice and
\[
 P=\prod_\ell P_\ell,\quad
 P_\ell=G(\mathbb Q_\ell)\cap\mathrm{GL}(\Lambda_\ell),\qquad
 \Gamma^0=\Gamma\cap P,\quad h=[\Gamma:\Gamma^0].
\]
Theorem 6.6 of [Cadoret–Moonen, pp. 16–17](sources/cadoret-moonen-integral-adelic-mt.pdf#page=16)
applies unconditionally over a number field to **twisted** \(H^2\).
A finite-index subgroup of the image is open in the integral
Mumford–Tate group. The algebraic summand is trivial for that group.
The full lattice and \(N\oplus T\) are commensurable, and so are
\(T\) and its dual in \(V\). Stabilizers of commensurable lattices are
commensurable since the intermediate lattices at bounded index form a
finite set. Consequently \(h<\infty\) and \(\Gamma^0\) is open in \(P\).
Let \(K^0\) be the fixed field of its preimage. Thus \([K^0:K]=h\).

For a finite subgroup \(H\subset B\) and a compact group \(J\) acting
on \(B\), let \(I_J(H)=[J:J_{(H)}]\) denote the index for fixing every
element of \(H\). The field fixed by the preimage of \(\Gamma_{(H)}\)
has degree \(I_\Gamma(H)\) and is the smallest field over which \(H\)
is fixed. Hence maximizing the size of finite \(H\) with index at most
\(D\) suffices. Once these sizes are bounded, the same bound holds for
all invariants because every finitely generated torsion subgroup is
finite.

Choose a finite set \(S\) of rational primes, enlarged as needed, with
\[
 \Gamma^0=\Gamma_S\times\prod_{\ell\notin S}P_\ell,\qquad
 [\textstyle\prod_{\ell\in S}P_\ell:\Gamma_S]<\infty .                \tag{5}
\]
Indeed an open subgroup contains an identity neighborhood unrestricted
off a finite set. Put 2, field ramification, lattice denominators and
form discriminants in \(S\). More explicitly choose an \(E\)-basis of
\(V\), exclude the index primes comparing \(\Lambda\) with the free
\(\mathcal O_E\)-lattice in this basis, and exclude all primes where
\(\Psi\) or its inverse has nonintegral entries. Then off \(S\),
\(P_\ell=\prod_{v\mid\ell}P_v\) over places of \(F\). These are the
integral isometry groups with special determinant in the orthogonal
case, with unramified or split quadratic algebra in the unitary case.
For a split place the action is on a module and its dual. Write
\(q_v=\#k_v\). No independence of fields generated by parts of \(H\)
has been assumed.

## Unequal depths at good primes

**Lemma (Cost of a flag).**

Let \(\ell\notin S\). Write \(H_\ell\) for the primary part of \(H\).
By elementary divisors it is generated in (4) by \(x_i/\ell^{e_i}\)
for a basis \(x_1,\ldots,x_t\) of \(\Lambda_\ell\) with
\(e_1\ge\cdots\ge e_t\ge0\). Put
\[
 W_j=\langle\bar x_i:e_i\ge j\rangle_{\mathbb F_\ell},\quad
 r_j=\dim W_j,\qquad |H_\ell|=\ell^{\sum_{j\ge1}r_j}.
\]
Let \(R_\ell\) be the product of the residue groups \(G_0(k_v)\), using
the indicated integral models. Then
\[
 I_{P_\ell}(H_\ell)\ \ge\
 [R_\ell:(R_\ell)_{(W_1)}]\,\ell^{\sum_{j\ge2}c(W_j)}.                \tag{6}
\]
Here and below \(c\) uses the entire restricted representation, split
over an algebraic closure for the calculation.

Reduction onto \(R_\ell\) is surjective. A lift of an isometry with
form error \(\ell^i B_0\) for Gram matrix \(J\) can be corrected on
the right by \(1-\ell^i J^{-1}B_0/2\) modulo \(\ell^{i+1}\) and the
corrections iterated. The adjoint uses conjugation for Hermitian forms.
Orthogonal determinant one follows from its residue since \(\ell\)
is odd. For \(\mathrm{GL}\) lift invertible matrices directly. Likewise
the quotient of congruence kernels at depths \(i,i+1\), \(i\ge1\),
is the whole residue Lie algebra via \(1+\ell^i A\mapsto\bar A\).
Fixing \(H_\ell\) forces \(\bar A\) to kill \(W_{i+1}\).
Multiplying the indices in the filtration gives (6), without assuming
the stabilizer itself lifts smoothly.

For **any** \(W\) in the residue representation the first factor
satisfies
\[
 [R_\ell:(R_\ell)_{(W)}]\ge (1-O_t(1/\ell))\,\ell^{c(W)}.
\]
To see this, choose a linear complement \(C\) to the kernel of restriction
in the residue Lie algebra. For \(A\in C\) set
\(g_A=(1+A)(1-A)^{-1}\) whenever defined. It is an isometry, in the
special group in the orthogonal case by skew adjointness. In the split
unitary case take the transform in the paired representation. The
restriction \(g_A|_W\) determines \(A\) if
\[
 C\longrightarrow\operatorname{Hom}(W,\Lambda_\ell/\ell\Lambda_\ell),
 \qquad B_0\longmapsto B_0(1+g_A)|_W
\]
is injective, since \(A(1+g_A)=g_A-1\). A maximal minor is nonzero
at \(A=0\). Clearing denominators and multiplying by \(\det(1-A)\)
gives a polynomial nonzero at zero of degree bounded in terms of \(t\).
A nonzero polynomial of degree \(b\) in \(c>0\) variables has at most
\(b\ell^{c-1}\) zeros by induction in the last variable. This gives
the bound, with \(c=0\) immediate.

When \(c(W_1)=\alpha r_1\), the equality case descends to a sum of
whole \(v\)-blocks, since residue Frobenius permutes their absolute
factors in orbits indexed by \(v\). The first index is then exactly
\(\prod_{v\ {\rm selected}}q_v^d a_v\), where
\(a_v=|G_0(k_v)|/q_v^d\). In particular full level \(k\ge1\) on a
single \(v\)-block has size \(q_v^{kn}\) and index \(a_v q_v^{kd}\).
Here full level means all vectors in the block killed by \(\ell^k\).

For example when \(E=\mathbb Q\), adding (2) over the
flag gives an explicit cost for unequal elementary divisors,
\[
 \sum_{j\ge1}c(W_j)=\sum_{i=1}^m(m-i)e_i
 =\frac{m-1}{2}\sum_i e_i+\frac12\sum_{i<k}(e_i-e_k).
\]
Indeed increasing the layer rank from \(i-1\) to \(i\) adds \(m-i\).
For \(m=21\) the first term is \(10\log_\ell|H_\ell|\), and the
second vanishes precisely when all 21 exponents agree, counting zeros.

### The finite factors

For \(q=q_v\) the normalized orders are
\[
\begin{array}{ll}
 \mathrm{SO}_{2s+1} & \prod_{i=1}^{s}(1-q^{-2i}),\\
 \mathrm{SO}_{2s}^{\pm} & (1\mp q^{-s})\prod_{i=1}^{s-1}(1-q^{-2i}),\\
 \mathrm{GL}_m & \prod_{i=1}^m(1-q^{-i}),\\
 \mathrm U_m\ \text{over the quadratic field} &
 \prod_{i=1}^m(1-(-1)^i q^{-i}).
\end{array}
\]
For clarity, count ordered independent columns for \(\mathrm{GL}\).
Over the quadratic residue extension one can orthonormalize by norm
surjectivity. If \(u_j\) counts norm-one vectors in dimension \(j\),
the last coordinate has \(q+1\) choices except when its norm must be
zero, giving \(u_j=(q+1)q^{2j-2}-q u_{j-1}\), \(u_0=0\).
Thus \(u_j=q^{j-1}(q^j-(-1)^j)\), and orthonormal bases give the product.

For an orthogonal space of dimension \(j\ge3\), a nonzero isotropic
vector exists by diagonalizing three coordinates and intersecting two
translated, scaled sets of squares of size \((q+1)/2\). Split off a
hyperbolic plane. Counting zeros, including zero, in \(xy+Q'(z)\)
gives \(z_j=qz_{j-2}+(q-1)q^{j-2}\). For a nonzero isotropic first
vector a partner with pairing one and norm zero has \(q^{j-2}\) choices
(the complementary coordinates are free and the remaining coefficient
is forced). The special group is transitive on these pairs. Indeed
replace each pair by its sum and difference, orthogonal vectors with
prescribed nonzero norms. Equal-norm nonisotropic vectors can be matched
by reflection in their difference, or by reflection in their sum and
then in the target if the difference is isotropic. Repeat in the
orthogonal complement and adjust determinant by a reflection in the
remaining space. The order therefore recurs by the multiplier
\((z_j-1)q^{j-2}\). Start from \(z_1=1\), \(z_2=2q-1\) or \(1\)
and special group orders \(1,q-1,q+1\) in dimension one, split two
and nonsplit two, respectively. In dimension two the split group scales
two isotropic axes inversely, and an anisotropic form is a scaled
quadratic norm, whose norm-one multipliers exhaust the special group
by fixing the image of 1. Substitution gives the two displayed
orthogonal orders, with \(+\) denoting split even dimension.

Enlarge \(S\) past a fixed threshold. When \(W_1\) is not an equality
case its excess of at least \(1/2\) absorbs the first-layer loss,
and all later excesses are nonnegative. Thus
\[
 \frac{|H_\ell|}{I_{P_\ell}(H_\ell)^\beta}
 \le \prod_{v\mid\ell}\max(1,a_v^{-\beta}).                          \tag{7}
\]
Equality is attainable by taking full level one on precisely the
favorable blocks \(a_v<1\). For the upper bound we may omit all
unselected factors if \(W_1\) is an equality case and use 1 otherwise.
This refinement will bound the product with an index budget.
The orthogonal factors satisfy \(a_v=1+O_m(q_v^{-2})\), since even
dimension starts at four. For the unitary group the split factors
are \(1-q_v^{-1}+O_m(q_v^{-2})\) and the inert factors are
\(1+q_v^{-1}+O_m(q_v^{-2})\).

## The finitely many exceptional primes

**Lemma (Integral cost at a fixed prime).**

At any fixed \(\ell\), including 2, we have
\(I_{P_\ell}(H_\ell)\gg_{X,\ell}|H_\ell|^\alpha\).
Here is a version that also detects a strict improvement. Take a sequence
of elementary divisor bases converging in \(\mathrm{GL}_t(\mathbb Z_\ell)\)
and assume the first \(k\) exponents tend to infinity and all others
stay bounded. Let \(R_i\) be the characteristic-zero restriction rank
on the first \(i\) **limiting** basis vectors and \(R_0=0\). Then along
the tail of this sequence
\[
 \log_\ell I_{P_\ell}(H_\ell)\ge
 \sum_{i=1}^k (R_i-R_{i-1})e_i-O(1).                                \tag{8}
\]

Put \(\mathcal L=\mathfrak g(\mathbb Q_\ell)\cap
\operatorname{End}(\Lambda_\ell)\), \(s\ge2\) and \(u=v_\ell(2)\).
Cayley bijects \(\ell^s\mathcal L\) onto the congruence subgroup of
\(P_\ell\) of depth \(s+u\), with inverse \((g-1)(g+1)^{-1}\).
Indeed the inverse is skew adjoint, \(E\)-linear and divisible by
\(\ell^s\), and the forward map preserves the form and the required
determinant. The identity
\[
 g_A-g_B=2(1-A)^{-1}(A-B)(1-B)^{-1}
\]
identifies congruence modulo \(\ell^j\) in the domain with congruence
modulo \(\ell^{j+u}\) in the image for \(j\ge s\). Thus proportions
can be counted additively by reducing sufficiently deep. Fixing
\(H_\ell\) is equivalent to \(2Ax_i\in\ell^{e_i}\Lambda_\ell\) for
all \(i\), since \(g_A-1=(1-A)^{-1}2A\).

On \(\mathcal L\) take the coordinate rows of \(A\mapsto Ax_i\)
in order at the limiting basis. Select rows greedily over
\(\mathbb Q_\ell\), keeping \(R_i-R_{i-1}\) new rows at step \(i\le k\).
Complete to a square matrix with integral coordinate rows. The
determinant is nonzero and its valuation stays constant sufficiently
near the limit. On \(\ell^s\mathcal L\) the image thus has bounded
index in the ambient coordinate lattice. Each selected coordinate
must be divisible by \(\ell^{\max(0,e_i-u)}\), so the index cost is
at least their product of moduli divided by that bounded index.
Restricting to the congruence subgroup gives a lower bound for the
index in \(P_\ell\). This proves (8).

Summation by parts uses \(R_i\ge\alpha i\) and the decreasing \(e_i\)
to give the claimed bound. If a uniform constant for this prime
failed, take a sequence with \(I_{P_\ell}/|H_\ell|^\alpha\to0\).
Compactness of the basis space and successive subsequences of the
finitely many exponents give exactly the situation of (8), a contradiction.
This handles nonmaximal orders and failure of integral splitting
without a good-reduction assumption at these primes.

## Maximizing with a degree budget

We first work over \(K^0\). Define
\[
 C_S=\sup_{H_S}\frac{|H_S|}{I_{\Gamma_S}(H_S)^\beta},\qquad
 A(y)=\prod_{\substack{v\nmid S\\q_v\le y}}\max(1,a_v^{-\beta}),
 \qquad A_*=\lim_{y\to\infty}\frac{A(y)}{(\log y)^\eta}.             \tag{9}
\]
Here \(v\nmid S\) excludes places over \(S\) and \(H_S\) ranges over
finite subgroups supported on \(S\). We have \(1\le C_S<\infty\)
by (8), the product over \(S\) and the finite index in (5). Indeed
passing from a group to a subgroup of index \(J\) reduces any orbit
size by at most \(J\). This allows all dependencies among these primes.

In the orthogonal case \(A_*\in(0,\infty)\) by absolute convergence.
In the unitary case only split places contribute after our enlargement
of \(S\). Apply [Garcia–Lee, v4, Theorem 1 (B1)–(B2), §2.4](sources/garcia-lee-2007.10313v4.pdf)
to the **CM field \(E\)**, of degree at least two. The sum of reciprocal
prime ideal norms through \(y\) is \(\log\log y+c_E+o(1)\).
A split \(v\) contributes twice \(1/q_v\), an inert one contributes
\(1/q_v^2\) if \(q_v^2\le y\), and the ramified set is finite.
The inert sum converges. Consequently
\[
 \log A(y)=\beta\sum_{\substack{v\nmid S,\ q_v\le y\\v\ {\rm split}}}
                 q_v^{-1}+c'+o(1)
           =\tfrac{\beta}{2}\log\log y+c''+o(1).
\]
This proves existence and positivity of \(A_*\), with \(\eta=\beta/2\)
in this case. In particular there are split places over infinitely
many distinct rational primes.

Take \(I_{\Gamma^0}(H)\le D\). The primary decomposition and (5)
give an exact product of indices. By (7) only selected favorable
places at equality first layers need be counted for an upper bound.
For these places \(\sum\log q_v\ll\log D\), since each selected
block costs at least \(a_v q_v^d\ge q_v^{d/2}\) in (6). The sum of
\(1/q_v\) over selected \(q_v>\log D\) is therefore
\(O(1/\log\log D)\). Thus
\[
 |H|\le (1+o(1))C_S A(\log D)D^\beta .
\]
This bounds all finite subgroups for bounded budget by taking a larger
fixed budget if necessary, proving finiteness also over \(K\) since
\(I_{\Gamma^0}\le I_\Gamma\).

For the matching lower bound fix a finite \(H_S\) with ratio arbitrarily
close to \(C_S\). Take full level one on every favorable block with
\[
 q_v\le y=\frac{\log D}{(\log\log D)^2}.
\]
The logarithm of the cost is \(O_{X,H_S}(1+y\log y)=o(\log D)\),
using only the bounded number of places above any rational prime.
The ratio of size to cost raised to \(\beta\) gains exactly \(A(y)\),
and \(\log y\sim\log\log D\).

To spend the remaining budget, reserve two good places \(v_1,v_2\)
over distinct rational primes with \(a_{v_i}<1\), already selected
for large \(D\). In the orthogonal case all good places work. Indeed
even in nonsplit dimension \(2s\ge4\) the first two factors satisfy
\((1+q^{-s})(1-q^{-2})\le1-q^{-4}\). In the unitary case use split
places. Each subsequent
depth step multiplies cost by \(q_{v_i}^d\) at unchanged ratio.
Their logarithms \(a=d\log q_{v_1}, b=d\log q_{v_2}\) have irrational
ratio. For any fixed \(\epsilon>0\), finitely many nonnegative multiples
of \(a\) modulo \(b\) have cyclic gaps below \(\epsilon\). Indeed
pigeonholing gives a positive multiple within \(\epsilon\) of zero
on the circle, and its multiples traverse the circle in steps of
that size in one direction. For every sufficiently large remaining
log budget \(R\), take a preceding residue and then add multiples of
\(b\) to reach \([R-\epsilon,R]\). Thus cost at most \(D\) and at
least \(e^{-\epsilon}D\) is attainable. Let the fixed losses tend to
zero after taking the lower limit. This proves
\[
 M_{K^0}(D)\sim C_S A_* D^\beta(\log\log D)^\eta .
\]
In particular even without identifying the component action,
\(M_{K^0}(D/h)\le M_K(D)\le M_{K^0}(D)\) proves the stated exponents
and sharp orders.

## Which components can fix a large subgroup?

**Proposition (Cost outside the Mumford–Tate group).**

If the pointwise stabilizer of \(H\) in \(\Gamma\) meets
\(\Gamma\setminus\Gamma^0\), then
\[
 I_{\Gamma^0}(H)\gg_{X/K}|H|^{\alpha+1/(4t)}.
\]
Consequently for large budgets every maximizing field contains \(K^0\), and
\[
 M_K(D)=M_{K^0}(D/h)\quad\text{for all sufficiently large }D,\qquad
 C_{X/K}=h^{-\beta} C_S A_* .                                      \tag{10}
\]

First we justify the simultaneous description of a component at all
primes. Over \(\bar K\) the twisted second motive is in the category
generated by abelian varieties for absolute Hodge cycles. Indeed choose
an oriented primitive polarization there and apply
[Madapusi Pera, v3, Proposition 4.6(3)](sources/madapusi-pera-1301.6326v3.pdf#page=17)
to the primitive part, adding back the algebraic line. The projector
off \(N\) is defined by the intersection pairing on divisor classes.
By [§1.1, Proposition 1.2 and Theorem 1.3](sources/madapusi-pera-1301.6326v3.pdf#page=5)
the Betti realization over the algebraically closed field is fully
faithful here. In particular rational Hodge tensors in tensor powers
of \(V\) and its dual are absolute Hodge morphisms. Their conjugates
are again rational Hodge tensors whose realizations are the Galois
translates at **every** prime, since the transcendental projector is
Galois invariant. No algebraicity of all these tensors is required.

Consequently any \(\sigma\in\Gamma\) acts by a single automorphism
\(\tau\) of \(E\) by conjugation. If \(\tau=1\), the action preserves
\(\Psi\) at every prime by the trace identity applied with all
\(E\)-multiples in one argument and nondegeneracy of the field trace.
In the unitary case this already gives \(\sigma\in\Gamma^0\). In the
orthogonal case the \(E\)-determinants are a **single** sign. To see
this, choose an \(E\)-basis and take the \(E\)-valued determinant form
on \(V^m\). Its rational coordinate forms are Hodge tensors, being
invariant under \(G\). Precomposing them by \(\sigma\) gives simultaneous
rational tensors by the preceding paragraph, applied to the inverse
action on forms. Evaluating at the chosen basis gives one element of
\(E\) inducing all local determinants. Its square is one in the field.
Thus an element outside \(\Gamma^0\) either has \(\tau\ne1\) or has
determinant \(-1\) at every orthogonal factor. In particular each
local projection of such an element acts nontrivially on every
whole absolute block. The set of these elements is compact since
\(\Gamma^0\) is closed of finite index.

For \(\tau\ne1\) the permutation of embeddings of \(E\) has no fixed
embedding. At a good prime the maps
\(\mathcal O_E/\ell\to\overline{\mathbb F}_\ell\) are the reductions
of embeddings \(E\to\overline{\mathbb Q}_\ell\), bijectively by
unramifiedness. Hence the permutation still has no fixed point.
Thus no nonzero sum of whole factors can be fixed pointwise,
even when two dual summands are interchanged within a pair. The sign
case has the same exclusion in odd characteristic. If such a \(\sigma\)
fixes \(H\), each \(W_j\) is pointwise fixed by its reduction. Hence
every positive \(r_j\) costs at least \(\alpha r_j+1/2\). Enlarge \(S\)
once more so the first-layer factor \(1-O_t(1/\ell)\) is at least
\(\ell^{-1/4}\). Equation (6) gives the desired exponent since
\(r_j\le t\).

At a fixed exceptional prime, if the strengthened inequality failed,
take the subsequence used in (8) and also take a convergent subsequence
of the corresponding fixing elements outside \(\Gamma^0\). The limit
is still outside and fixes the first \(k\) limiting vectors exactly.
No nonzero prefix can be a sum of whole factors after scalar extension,
by the same embedding or determinant argument in characteristic zero.
Thus \(R_i\ge\alpha i+1/2\ge(\alpha+1/(2t))i\) for \(1\le i\le k\).
Equation (8) and summation by parts contradict failure. Multiply the
local bounds using (5), absorbing the fixed index at \(S\).

If \(L\) misses \(K^0\), the image of \(G_L\) contains such an element.
The resulting power \(1/(\alpha+1/(4t))<\beta\) is negligible compared
with the lower bound from \(K^0\). This proves (10) and (1). The
constant is expressed in terms of the image, without an algorithm for
finding it. The infimum follows since \((\log\log D)^\eta=D^{o(1)}\)
and any smaller exponent fails for some positive \(\varepsilon\).

## Descent and uniformity

**Theorem (Arithmetic transcendental quotient).**

Write \(\mathcal A(L)\) for the image of \(\operatorname{Br}(X_L)\) in
\(B\), isomorphic to \(\operatorname{Br}(X_L)/\operatorname{Br}_1(X_L)\),
and put \(A_K(D)=\max_{[L:K]\le D}|\mathcal A(L)|\). Then
\[
 A_K(D)\sim C^{\rm ar}_{X/K}D^\beta(\log\log D)^\eta,\qquad
 C^{\rm ar}_{X/K}=h^{-\beta}C^{\rm ar}_S A_* .                       \tag{11}
\]
Every maximizing field contains \(K^0\) for all sufficiently large \(D\).
For \(\delta_0=\exp(N^\vee/N)\) the ratio of the arithmetic to the
geometric constant lies in \([\delta_0^{-t},1]\). Its \(b\)-th power
is rational, where \(b\) is the denominator of \(\beta\).

By [Colliot-Thélène–Skorobogatov, v2, Proposition 5.1](sources/colliot-thelene-skorobogatov-1106.6312v2.pdf#page=26),
\(B^{G_L}/\mathcal A(L)\) has exponent dividing \(\delta_0\) and
order dividing \(\delta_0^t\). Their cohomological injectivity hypothesis
holds over every number field \(L\), and the geometric lattice stays
the same. This gives \(\delta_0^{-t}M_K(D)\le A_K(D)\le M_K(D)\)
for every \(D\). Include all prime divisors of \(\delta_0\) in \(S\).
At each prime outside \(S\), every invariant primary class descends.

### Normalizing the gains already used

For a finite subgroup \(H\subset B\) put
\[
  \mathcal P(H)=\{\ell\notin S:H_\ell\ne0\},\qquad
  g_\ell=\prod_{v\mid\ell}\max(1,a_v^{-\beta}).
\]
Define
\[
 C^{\rm ar}_S=\sup_{\substack{L/K^0\ \mathrm{finite}\\H\subset\mathcal A(L)}}
    \frac{|H|}{[L:K^0]^\beta\prod_{\ell\in\mathcal P(H)}g_\ell}.
\tag{12}
\]
We charge the full gain at a rational prime even if \(H\) uses only
part of one block above it. This lets us omit that prime altogether
when extending \(L\).

The trivial subgroup over \(K^0\) gives \(C^{\rm ar}_S\ge1\).
Since \(I_{\Gamma^0}(H)\le[L:K^0]\), the index factorization in
(5) and the good-prime estimate (7) give
\(C^{\rm ar}_S\le C_S\). For \([L:K^0]\le D\) we have
\[
 \sum_{\ell\in\mathcal P(H)}\ \sum_{v\mid\ell}\log q_v
 \le [F:\mathbb Q]\log|H|\ll_{X/K}\log D
\]
by (1), since each such \(\ell\) divides \(|H|\).
Only \(O(\log D/\log\log D)\) of these places have \(q_v>\log D\),
each contributing \(O(1/\log D)\) to the logarithm of the product.
Taking \(H=\mathcal A(L)\) in (12) therefore gives
\[
 A_{K^0}(D)\le(1+o(1))C^{\rm ar}_S D^\beta A(\log D).
\]

Conversely fix a pair \(L,H\) with ratio at least
\(e^{-\varepsilon}C^{\rm ar}_S\). Set \(D'=D/[L:K^0]\) and
\(y=\log D'/(\log\log D')^2\). Use the lower construction in
the degree argument following (9) with budget \(D'\), trivial exceptional
subgroup and all primes in \(\mathcal P(H)\) omitted. Write \(U\)
for the new subgroup and \(L_U/K^0\) for its pointwise fixing field.
For all sufficiently large \(D\),
\[
 e^{-\varepsilon}D'\le [L_U:K^0]\le D',\qquad
 \frac{|U|}{[L_U:K^0]^\beta}
       =\frac{A(y)}{\prod_{\ell\in\mathcal P(H)}g_\ell}.
\]
Indeed every omitted favorable place eventually lies below the cutoff,
and two favorable places over distinct remaining primes still suffice
for the depth adjustment.

Restriction preserves \(H\) inside \(B\), and \(U\) descends over
\(L_U\) by the choice of \(S\). Their orders are coprime. Thus
\[
 H\oplus U\subset\mathcal A(LL_U),\qquad
 [LL_U:K^0]\le[L:K^0][L_U:K^0]\le D.
\]
Only the product of the degrees needs to approach \(D\). Any overlap
between the fields can only reduce the degree required. Multiplying
the two size bounds cancels the omitted gains and gives
\[
 A_{K^0}(D)\ge e^{-(1+\beta)\varepsilon} C^{\rm ar}_S D^\beta A(y).
\]
With \(L,H\) fixed, \(\log y\sim\log\log D\). Take the lower limit
and then let \(\varepsilon\) tend to zero. This proves the asymptotic
over \(K^0\). The component estimate gives the same strict
power loss as before for fields missing \(K^0\), since their arithmetic
images lie in their geometric invariants. Hence eventually
\(A_K(D)=A_{K^0}(D/h)\), proving (11).

### An attained maximum at the exceptional primes

We can eliminate the varying fields from (12). Write
\[
 Y_\ell=H^2_{\text{ét}}(X_{\bar K},\mathbb Z_\ell(1))
       \otimes_{\mathbb Z_\ell}(\mathbb Q_\ell/\mathbb Z_\ell),\qquad
 Y=\bigoplus_\ell Y_\ell,\qquad Y_S=\bigoplus_{\ell\in S}Y_\ell .
\]
By (4) we have an exact sequence
\(0\to N\otimes(\mathbb Q/\mathbb Z)\to Y\xrightarrow{\pi}B\to0\).
The criterion we need is
\[
                   \mathcal A(L)=\pi(Y^{G_L}).
\]
Indeed, \(\mathcal A(L)\) is the kernel of the Hochschild–Serre
differential \(d_2^{0,2}:B^{G_L}\to H^2(L,N)\)
by [Proposition 1.3(ii)](sources/colliot-thelene-skorobogatov-1106.6312v2.pdf#page=10). The geometric Picard group equals
the torsion-free \(N\), geometric units are constant and the possible
further obstruction vanishes since \(H^3(L,\bar K^\times)=0\).
As \(B\) is divisible by (4), [Corollary 3.4 with (11) of the same paper](sources/colliot-thelene-skorobogatov-1106.6312v2.pdf#page=19)
identifies this differential up to sign with the composite
\[
 B^{G_L}\longrightarrow H^1(L,N\otimes(\mathbb Q/\mathbb Z))
               \longrightarrow H^2(L,N)
\]
of the connecting maps for the above sequence and for
\(0\to N\to N\otimes\mathbb Q\to N\otimes(\mathbb Q/\mathbb Z)\to0\).
The second map is an isomorphism by averaging over finite quotients
on the discrete rational module \(N\otimes\mathbb Q\). Exactness at
\(B^{G_L}\) gives the lift criterion, allowing lifts of larger order.

Let \(\Delta\) be the finite image of \(G_{K^0}\) on \(N\).
The joint image on \(N\) and \(B\) is open in \(\Delta\times P\)
since it is closed, projects onto the open subgroup \(\Gamma^0\)
and \(\Delta\) is finite. Enlarge \(S\) so the joint image is
\[
             \Omega_S\times\prod_{\ell\notin S}P_\ell,\qquad
             \Omega_S\subset\Delta\times\prod_{\ell\in S}P_\ell .
\]
Use this \(S\) in both constant formulas. The action on \(Y_S\)
factors through \(\Omega_S\). Indeed the actions on \(N\) and on the
dual transcendental lattices determine the action on rational
cohomology, hence on the original integral cohomology lattice.
We claim that
\[
 C^{\rm ar}_S=\max_{U\subset Y_S\ \mathrm{finite}}
           \frac{|\pi U|}{I_{\Omega_S}(U)^\beta}.
\tag{13}
\]
For each \(U\), its pointwise fixing field over \(K^0\) gives a pair
in (12) with \(H=\pi U\) by the lift criterion.
Conversely, for any pair in (12), lift generators of \(H_S\)
to fixed elements of \(Y_S\) using the lift criterion and primary
decomposition. They generate a finite subgroup \(U\) with \(\pi U=H_S\).
The product description of the joint image gives
\[
 [L:K^0]\ge I_{\Omega_S}(U)
               \prod_{\ell\in\mathcal P(H)} I_{P_\ell}(H_\ell).
\]
Now (7) gives the reverse inequality for the suprema.

For the geometric supremum in (9) take \(U\) in the
\(S\)-primary part of \(B\) and use \(\pi=1\). In either problem
the ambient group \(R=\Omega_S\) or \(\Gamma_S\) contains an open
subgroup \(J=\prod_{\ell\in S}J_\ell\) with each \(J_\ell\) a deep
principal congruence subgroup of \(P_\ell\). In \(\Omega_S\) take
the identity on \(N\). The quotient
\[
 \frac{I_R(U)}{I_J(U)}
    =\frac{[R:J]}{[R_{(U)}:R_{(U)}\cap J]}
\]
takes only finitely many values, as the denominator is at most
\([R:J]\). Each \(J_\ell\) acts trivially on the other primary parts,
so for \(J\) the ratio factors into
\[
           \frac{|\pi U_\ell|}{I_{J_\ell}(U_\ell)^\beta}
                  \in \ell^{(1/b)\mathbb Z}\qquad(\ell\in S),
\]
since \(J_\ell\) is pro-\(\ell\) and \(b\) is the denominator of \(\beta\).
Fixing \(U_\ell\) fixes its image, so (8) and
finite index bound each factor above. Whenever the original ratio
is at least one, all factors are therefore bounded away from zero
as well. Each lies in a discrete set in that range. Only finitely
many such ratios occur, and both problems admit the value one.
Both maxima are attained, and their \(b\)-th powers are rational.
The factor \(h^{-\beta}A_*\) cancels in the ratio of the two leading
constants by (10) and (11).
This gives no effective bound on the depths of the maximizing groups.

### Sharpness on the Fermat quartic

Let \(X\) be the surface \(\sum_{i=0}^3 x_i^4=0\) over
\(K=\mathbb Q(\mu_8)\). Gvirtz and Skorobogatov
[v2, Lemma 3.1, (21)–(24) and p. 24](sources/gvirtz-skorobogatov-1905.11869v2.pdf#page=22) give
\(T=\langle8\rangle\oplus\langle8\rangle\) and trivial action on
\(N\). For every finite \(L/K\), represent a fixed element of \(Y_\ell\)
in rational cohomology and subtract its \(N\otimes\mathbb Q_\ell\) component.
That component is fixed and its class maps to zero. The remaining
class belongs to \((V\otimes\mathbb Q_\ell)/T_\ell\) by primitivity of
\(T_\ell=T\otimes\mathbb Z_\ell\). Conversely fixed classes there give fixed
lifts. Since \(T^\vee=\tfrac18 T\), the map to
\((V\otimes\mathbb Q_\ell)/T_\ell^\vee\) becomes multiplication by 8 on
\(B[\ell^\infty]\) after identifying the source by division by 8.
Its kernel across the primes is \(B[8]\), fixed pointwise because
\(T^\vee/T\simeq N^\vee/N\) equivariantly by unimodularity.
Thus the lift criterion gives
\[
       \mathcal A(L)=8B^{G_L},\qquad
       A_K(D)=M_K(D)/64\quad(D\ge1).
\]
Here \(t=2\) and \(\delta_0=8\), so the lower comparison is sharp.

We can also evaluate both constants. With \(\gamma\) denoting
Euler's constant, they are
\[
 C^{\rm ar}_{X/K}=\frac{\pi e^\gamma}{8}
       \prod_{p\equiv3\bmod 4}(1-p^{-2}),\qquad
 C_{X/K}=64 C^{\rm ar}_{X/K}.
\tag{14}
\]
Indeed, put \(k=\mathbb Q(i)\) and \(\mathcal O_\ell=\mathbb Z[i]\otimes\mathbb Z_\ell\).
Multiplying a coordinate by \(i\) gives the Gaussian action on
\(T\simeq\mathbb Z[i]\) in their (22). Hence \(E=k\), \(m=1\)
and \(G_K\) acts by norm-one units, so \(h=1\).
We claim the image is the full product of the norm-one unit groups
of \(\mathcal O_\ell\), subject only to \(u_2\equiv1\bmod 8\).
The latter condition follows from the fixed kernel \(B[8]\).

To see surjectivity, prescribe such units \(u_\ell\) at finitely many
primes including 2. At odd primes write \(u=z/\bar z\) with \(z\)
a local unit. Take \(z=1+u\) unless \(u\equiv-1\bmod\ell\), when
\(z=i(1-u)\) works. In the split case the two coordinates are
reciprocal, so the test applies to both. At 2 take \(z=(1+u)/2\),
which is \(1\bmod4\). By the Chinese remainder theorem approximate
these units arbitrarily closely by one \(a\in\mathbb Z[i]\) with
\(a\equiv1\bmod4\). Factor \(a\) into primary Gaussian primes, those
congruent to \(1\bmod(1+i)^3\). There is no residual unit, since \(a\)
is itself primary and only the unit 1 is primary.
For each prime factor \(\varpi\), choose a Frobenius element
over \(k\) in the convention of [their Proposition 3.2](sources/gvirtz-skorobogatov-1905.11869v2.pdf#page=24).
It acts by \(\varpi/\bar\varpi\) at all prescribed primes since
\(a\) is a unit there. The product of these elements with multiplicity acts by
\(a/\bar a\) and fixes \(\mu_8\), since \(a\bar a\equiv1\bmod8\).
Inverting the Frobenius convention just inverts all these products
and gives the same subgroup. Density and compactness prove the claim.

At an odd prime, fixing a vector of exact order \(\ell^j\) forces
\(u\equiv1\bmod\ell^j\). A primitive coordinate is a unit in the
inert case, and in the split case one unit coordinate suffices.
Thus the optimal local ratio for \(\beta=2\) is
\((1-1/\ell)^{-2}\) at split primes and 1 at inert primes, by
the full-level orders. At 2 the units in the image are precisely
\[
 u(r)=\frac{1+4ir}{1-4ir},\qquad r\in\mathbb Z_2,
\]
as follows by dividing the above \(z\) by its real part.
The difference \(u(r)-u(s)\) is \(8(r-s)\) times a unit.
Thus a unit fixing an element of exact order \(2^j\) fixes all
of level \(j\), at index \(2^{\max(0,j-3)}\). The best ratio is 64,
attained for every \(j\ge3\).
Consequently (10) gives \(C_{X/K}\) as 64 times
the limit of the product of split gains up to \(y\) divided by
\(\log y\). The Dedekind zeta residue of \(k\) is \(\pi/4\)
by the class number formula, since \(\mathbb Z[i]\) is Euclidean and has
four units.
In the inverse Mertens product [Garcia–Lee, (1) and Theorem 1 (C1)–(C2), §2.6](sources/garcia-lee-2007.10313v4.pdf#page=2)
remove the ramified factor 2 and the inert factors
\((1-p^{-2})^{-1}\) for \(p^2\le y\). This gives (14).

## Uniformity

**Corollary (Rank-one uniformity criterion).**

For geometric Picard rank one and \(E=\mathbb Q\), suppose on a family
that \(|\operatorname{disc}N|\le B_0\) and
\([P:\Gamma\cap P]\le J_0\). Then for every member and \(D\ge1\),
\[
 M_K(D)\asymp_{B_0,J_0}D^{1/10}.
\]
Indeed \(P_\ell\) is equally the special orthogonal stabilizer of
\(T_\ell\) or its dual. Its index cost for any \(H\) is at most
\(J_0 I_\Gamma(H)\). The determinant of \(T\) has absolute value
\(|\operatorname{disc}N|\) by primitive unimodular gluing (both
discriminant groups identify with \(H^2/(N\oplus T)\) in the twisted
lattice). Outside a fixed finite set (6)–(7) are uniform, and the
orthogonal order factors are uniformly summable. At each remaining
prime there are only finitely many integral isometry types. Indeed
the symmetric integral Gram matrices with bounded determinant valuation
form a compact set. For \(J'\) sufficiently close to \(J\),
\(J^{-1}J'\) has an integral \(J\)-self-adjoint square root congruent
to 1, by the binomial series about 1 (entries of \(J^{-1}J'-1\)
in \(\ell^3\mathbb Z_\ell\) suffice even at 2). Thus isometry classes
are open there. Apply (8) for each type. For the lower bound take full
levels at a single fixed good prime. The image is orthogonal there,
so their degrees are bounded by twice the special group orders. These
upper bounds grow by the fixed factor \(\ell^{210}\). Bounded
budgets are covered by the trivial subgroup. The arithmetic comparison
is uniform too.

**Corollary (Bounded ground-field degree).**

For every \(b\ge1\), all number fields \([K:\mathbb Q]\le b\) and
all K3 surfaces \(X/K\) of geometric Picard rank one with
\(E=\mathbb Q\), the two maxima satisfy, uniformly for \(D\ge1\),
\[
 \max_{[L:K]\le D}|\operatorname{Br}(X_L)/\operatorname{Br}_1(X_L)|
 \ \asymp_b\ M_K(D)\ \asymp_b\ D^{1/10}.
\]
Indeed the [degree-only discriminant estimate](UNIFORM_K3_BRAUER.md)
supplies \(B_0(b)\). The [uniform residual and adelic image theorem,
(1)](K3_UNIFORM_IMAGE.md) supplies \(J_0(b)\) for the joint index in
the product of the stabilizers of \(T_\ell\). By duality this is exactly
the product used in the criterion. Separate bounded local indices would
not by themselves give this conclusion.

This deduction uses both internal uniformity arguments, including their
endomorphism-ring input. The small-prime depths are existential, so
this gives no numerical uniform constant or uniform rate of convergence
in (1). The fixed-surface proof uses neither family bound.

## Review scope

This is an internal written argument. Independent review should test
the component action on determinant tensors, the compactness argument
for bad primes, equality in the split unitary calculation and the
two-prime approximation. For descent, check the support normalization
in (12), invariant lifts, attainment in (13) and the Fermat example (14). No numerical experiment,
formal verification, independent review or priority claim is used.
