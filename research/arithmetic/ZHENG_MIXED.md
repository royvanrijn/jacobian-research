# An explicit mixed progression in Zheng’s two pencils

The same two reductions work for both pencils. Keep 5 and replace 7 by
13. The useful auxiliary coefficient field for the cubic is
\(\mathbf Q_{17}\). At 5 the primitive Frobenius generates a field of
degree 22 over it. At 13 there is an eigenline over the coefficient
field itself. Both facts persist under **every positive power** of
Frobenius. This forces the rational Hodge endomorphisms to be scalars.

Use [Zheng, Hexagon 2612.07734v1, (1.1)–(1.2)](https://hexagonmath.org/pdf/2612.07734v1#page=2)
over \(\mathbf Q\), with \(t\) the same parameter in both equations,
\[
\begin{aligned}
 S(t)&:\quad -x_1^4+x_1^3x_2+x_2^3x_3+x_3^3w=(27/256)^7t w^4,\\
 X(t)&:\quad -x_1^3+\sum_{i=1}^4 x_i^2x_{i+1}+x_5^2w=(4/27)^{11}t w^3 .
\end{aligned}
\]
For \(Y=S,X\) let \(2b=\dim Y\) and \(V_Y=H^{2b}_{\rm prim}(Y,\mathbf Q)(b)\)
for the hyperplane polarization, of ranks 21 and 22 respectively.

**Theorem ZM1 (individual groups).**
For every rational \(t\) integral at 5 and 13 with
\(t\equiv-3\bmod 65\), both members are smooth. Each \(V_Y\) has
endomorphism algebra \(\mathbf Q\) and Hodge group \(\mathrm{SO}(V_Y)\).
The geometric Picard number of \(S(t)\) is one and the rational
degree-four Hodge classes of \(X(t)\) are spanned by the squared
hyperplane. In particular \(X(-3)\) is an explicit example.

**Theorem ZM2 (mixed groups).**
Take **all** primes
\[
 p>5,\qquad p\equiv 2,5,8,11\pmod {13},\qquad
 t_p=\frac{12p^2}{(p^2+3)^2}.
\]
For any finite list of distinct members of
\(\{S(t_p),X(t_p)\}_p\) the joint Hodge group on their normalized
primitive spaces is the product of their special orthogonal groups.
For every \(\ell\) the whole Zariski closure of the Galois image over
\(\mathbf Q\) is its scalar extension to \(\mathbf Q_\ell\).
Distinct members have zero Hodge Hom on these spaces. In particular
the K3 surfaces are pairwise non-isogenous. There are no further
exclusions. The single class \(p\equiv11\bmod13\) already gives
infinitely many primes by Dirichlet's theorem, starting with
\(t_{11}=363/3844\).

**Corollary ZM3 (compatible cycles, conditional on Zheng’s Chow inputs).**
Assume the results specified in [Compatible representatives](#compatible-representatives).
For all finite products of the ZM2 members, allowing repetitions,
there is one compatible system over \(\mathbf Q\) of graded rational
Chow representatives for the Hodge rings. Hyperplanes, diagonals between
copies of the same member and pullbacks of the determinant generators
on \(S^{21}\) and \(X^{22}\) generate the images. After scalar extension
to \(\mathbf Q_\ell\) their cycle classes identify those rings with the
Tate rings over \(\mathbf Q\) for every \(\ell\).

This gives the conclusions of
[Theorem D(ii)](https://hexagonmath.org/pdf/2612.07734v1#page=4)
on the indicated classes, with the cycle dependence recorded separately.
We do not determine Zheng's chosen exceptional set. ZM1 and ZM2 use
neither his bounded-degree specialization theorem nor his cycle theorems.

## Why these reductions work

The identities
\[
 1-t_p=\left(\frac{p^2-3}{p^2+3}\right)^2,\qquad
 3t_p=\left(\frac{6p}{p^2+3}\right)^2
\]
make both determinant characters trivial. They also prevent using
[the earlier mod-35 certificate](ZHENG_QUARTIC.md).
At \(t=-3\bmod7\), \(3t(1-t)=6\bmod7\) is nonsquare. For a unit
index modulo 7 the only finite value is 6, where the quartic primitive
polynomial has a factor \((1+U)^2\) in addition to the forced root 1.
At 5 every unit index gives \(t_p=2\). At 13 the four displayed
residues give \(t_p=10\) with unit denominator. These are precisely
the solutions there, as is also seen from
\(t_p+3=3(p^2+1)(p^2+9)/(p^2+3)^2\).

### Smooth models and determinant characters

We detail the primes in [Zheng, Proposition 2.1](https://hexagonmath.org/pdf/2612.07734v1#page=6).
Let \(d\) be the degree, \(e=d-1,\ n=2b+2\), and put \(x_n=w\).
In a chain of length \(m\) with end terms \(a x_1^d+\lambda x_m^d\)
and intervening terms \(x_i^e x_{i+1}\), denote the resultant of the
ordered partials by \(R_m(a,\lambda)\), with \(Q_m=R_m(0,\lambda)\).
Then \(Q_0=1,\ R_1=d(a+\lambda)\). For \(m\ge2,\ a\ne0\),
\[
 R_m(a,\lambda)= Q_{m-1}^{e-1}(da)^{e^{m-1}}
 R_{m-1}\left(\frac{(-e)^e}{d^d a^e},\lambda\right),\qquad
 Q_m=(-e)^{e^{m-1}}Q_{m-1}^{e-1}Q_{m-2}^e .
\]
Indeed factor the first partial as \(x_1^{e-1}(da x_1+e x_2)\).
Eliminating \(x_1\) on the linear factor substitutes the indicated new
leading coefficient, with no chain rule term since the first partial
vanishes. At \(a=0\) eliminate \(x_2\) instead. Swapping the variables
introduces \((-1)^{e^{m-1}}\) and the remaining system splits off
\(x_1^e\). Starting at \(a=-1\), write \(c_i\) for the successive leading
coefficients, \(c_0=-1\). Then \(c_{n-1}\) is the displayed right-hand
constant, \(\lambda=-c_{n-1}t\), and all \(c_i\) are units away from
2 and 3. Thus the families are smooth proper over
\(\mathbf Z[1/6,t,1/t,1/(1-t)]\), by the resultant criterion.
The special fibres at 5 and 13 are shared by all the parameters in ZM1.

Modulo squares the quartic resultant is
\(-c_1 c_2 c_3(1-t)\equiv1-t\), using \(c_2=-c_1^{-2}, c_3=c_1^7\).
For the cubic \(Q_m\equiv3\lambda\) for \(m\ge1\), so the resultant
is \((3\lambda)^5\,3(c_5+\lambda)\equiv-t(1-t)\).
[Saito, Definition 2.2 and Theorem 3.5](https://arxiv.org/pdf/1110.1717)
multiply these resultants by \(4^{-20}\) and \(-3^{-21}\) respectively
for the determinant on twisted middle cohomology. The ambient line is
fixed. Thus the two primitive determinant characters correspond to
\(1-t\) and \(3t(1-t)\) over \(\mathbf Q\).

## The four Frobenius certificates

Write \(s=5,13\) for the reduction prime, \(q=s^r\) and
\[
 u_r=\frac{\#Y(\mathbf F_q)-\#\mathbf P^{2b}(\mathbf F_q)}{q^{b-1}} .
\]
By weak Lefschetz and the trace formula this is the trace of the
\(r\)-th power of geometric Frobenius on the primitive space twisted
by \(b-1\). It is rational and an algebraic integer in these cases
by the [calculation below](#exact-trace-calculation). The trace on the
weight-zero space is \(u_r/q\). Put \(A_s\) for its Frobenius.

| \(r\) | \(S,5\) | \(S,13\) | \(X,5\) | \(X,13\) |
|---:|---:|---:|---:|---:|
|1|0|0|0|0|
|2|0|338|0|338|
|3|−150|2028|150|−507|
|4|500|162578|1000|39546|
|5|12500|856830|−6250|1285245|
|6|26250|22163336|82500|5283785|
|7|−153125|496418741|87500|140348754|
|8|−937500|−3195347558|−250000|2365136410|
|9|−6000000|−20533245486|−328125|12974462592|
|10|65625000|−93244296262|6250000|498787961633|
|11|17187500|−2718830493093|−64453125|−9287094258585|

For \(s\det(1-UA_s)=\sum a_i U^i\), start at \(a_0=s\) and use
\(k a_k=-\sum_{j=1}^k a_{k-j}u_j/s^j\).
Orthogonality gives reciprocity up to sign. For the cubic \(a_{11}\ne0\)
forces the plus sign. For the quartic \(a_{11}=-a_{10}\ne0\) forces
the minus sign. Thus the polynomial is \((1-U)P(U)\) for \(S\) and
\(P(U)\) for \(X\), with the following reciprocal \(P\).

| member, \(s\) | coefficients of \(P\) from constant through middle | \(P(1),P(-1)\) | \(D\bmod2347\) |
|---|---|---|---:|
| \(S,5\) | 5, 5, 5, 7, 6, 2, 1, 2, 2, 4, 3 | 81, 1 | 1036 |
| \(S,13\) | 13, 13, 0, −4, −16, −18, −11, −16, 6, 27, 24 | 12, 4 | 466 |
| \(X,5\) | 5, 0, 0, −2, −2, 2, −4, 0, 0, 1, 2, −1 | 3, 1 | 1535 |
| \(X,13\) | 13, 0, −13, 1, 2, −10, 0, 5, −4, 1, 3, 7 | 3, 1 | 1981 |

### Passing to arbitrary powers

For distinct roots \(\alpha,\beta\) of \(P\),
\([\mathbf Q(\alpha,\beta):\mathbf Q]\le22\cdot21=462\).
If their ratio is a root of unity of order \(m\), then
\(\varphi(m)\le462\). Hence \(m\) divides
\[
 L=\prod_{\lambda\ {\rm prime}\le463}
       \lambda^{\#\{a\ge1:\lambda^{a-1}(\lambda-1)\le462\}} .
\]
The checker verifies squarefreeness modulo 2347. In the power basis
of \(\mathbf F_{2347}[U]/P\), the determinant \(D\) of the vectors
\(1,U^L,\ldots,U^{(\deg P-1)L}\) is in the last column. All leading
coefficients are units there. Thus the vectors are also independent
over \(\mathbf Q\), and evaluation at the roots shows their \(L\)-th
powers are distinct. This excludes every such ratio. By reciprocity
and the two nonzero evaluations, a torsion root would give a distinct
inverse with torsion ratio. Hence **no** \(P\) has a torsion root.

### Hodge endomorphisms and the two local structures

For the primitive spaces and their direct sums the connected
\(\ell\)-adic algebraic monodromy group is the Mumford–Tate group
extended to \(\mathbf Q_\ell\), which in weight zero is the extended
Hodge group. We use [Commelin, Theorem 10.3 and Remark 10.4(iii)–(iv)](https://content.algebraicgeometry.nl/2019-6/2019-6-028.pdf#page=26).
The category there contains the motives of K3 surfaces and cubic
fourfolds over our number field and is closed under Tate twists,
direct sums and summands. The projectors removing ambient cohomology
use only hyperplanes and the diagonal. In particular, some positive
power of each good Frobenius at \(s\ne\ell\) fixes all rational Hodge
classes and commutes with the entire Hodge endomorphism algebra over
\(\mathbf Q_\ell\), since the component group is finite.

For **the cubic**, use \(\ell=17\). Modulo 17 the polynomial at 5
has gcd 1 with \(U^{17^i}-U\) for each \(1\le i\le11\). This proves
irreducibility in degree 22, hence irreducibility over \(\mathbf Q_{17}\).
The polynomial at 13 has simple roots 11 and 14 modulo 17, lifting by
Hensel. The eigenvalues are the reciprocals of the roots, or equivalently
the same set by reciprocity. By the power test the centralizer of
every positive power at 5 is the field \(\mathbf Q_{17}[A_5]\).
Indeed its 22 eigenvalues are still distinct, so the powers generate
the same algebra and the representation is one-dimensional over it.
At 13 a lifted eigenline stays a simple eigenline under all powers.

Consequently
\(E_{17}=\operatorname{End}_{\rm Hdg}(V_X)\otimes\mathbf Q_{17}\)
embeds as a unital subalgebra of a field, hence is itself a field by
finite dimensionality. Its action on the eigenline at 13 gives a
unital map \(E_{17}\to\mathbf Q_{17}\), necessarily injective. This
proves \(E_{17}=\mathbf Q_{17}\). The absence of primitive Hodge
classes also follows directly from the absence of torsion roots.
Compare [Addington–Auel, Proposition 2.1](https://arxiv.org/pdf/1703.05923#page=4),
which bounds the algebraic rank by torsion eigenvalues. The extra
centralizer comparison here is needed to control endomorphisms.

For **the quartic**, also take \(\ell=17\). There is precisely one
torsion eigenvalue on the primitive space at each reduction, a simple
1. If there is a nonzero rational primitive Hodge class, its line
must be the same fixed line for both Frobenii in the common realization.
The line is nondegenerate by the polarization. On its orthogonal
complement \(W\) of dimension 20 the invertible operator
\(A_s-A_s^{-1}\) is skew-adjoint. Composing with the pairing gives
a nondegenerate alternating form, whose determinant is a square.
As \(\det(A_s|_W)=1\), the square class of the pairing on \(W\) is
\[
 \det(A_s-A_s^{-1}|_W)\equiv P(1)P(-1)/s^2 .
\]
The table gives classes 1 and 3, incompatible since 3 is nonsquare
modulo 17. This uses the alternating form argument of
[ZQ1](ZHENG_QUARTIC.md#discriminants-by-an-alternating-form) directly
on the common primitive realization. The hyperplane therefore supplies
the entire geometric Picard rank.

Both structures, twisted back to weight two, have \(h^{2,0}=1\)
(by adjunction for the K3 and the degree-zero Jacobian ring piece for
the cubic). They are simple since any complementary Hodge summand
missing that line would consist of Hodge classes. For the quartic
\(E=\operatorname{End}_{\rm Hdg}(V_S)\) acts faithfully on the period
line by simplicity, so is a number field of degree dividing 21. The
adjoint involution is trivial since its order divides two and a
nontrivial involution gives even degree. Over \(\overline{\mathbf Q}_{17}\)
the eigenspaces for the embeddings of \(E\) are thus mutually orthogonal
and nondegenerate, each of odd dimension \(21/[E:\mathbf Q]\).
A power of \(A_5\) commuting with \(E\) preserves each space and must
have a sign eigenvalue on each by orthogonality. There is only one,
counted with multiplicity. Therefore \(E=\mathbf Q\).

Finally apply Zarhin's theorem for simple polarized Hodge structures
of K3 type, [van Geemen, Theorem 2.8](https://arxiv.org/pdf/math/0609839#page=8)
with endomorphism field \(\mathbf Q\). Tate twists and changing the
sign of the form for polarization do not alter the special orthogonal
groups. This proves ZM1.

## Inertia at every indexing prime

We make the finite set in [Zheng, §§5.1 and 5.3](https://hexagonmath.org/pdf/2612.07734v1#page=14)
explicit for the needed comparison. Use the 2-adic realization.
The smooth integral models above work away from 2 and 3. It remains
to check that the **linear** geometric local orders are units there.

### Geometric orders

Write the signed terms of each equation, with the right side moved
to the left, as \(z_0,\ldots,z_n\). The primitive relation vectors are
\[
 \gamma_S=(27,-36,12,-4,1),\qquad
 \gamma_X=(32,-48,24,-12,6,-3,1).
\]
On the projective torus the coordinates identify the open hypersurface
with
\[
 \sum z_i=0,\qquad \prod z_i^{\gamma_i}=t\prod\gamma_i^{\gamma_i}.
\]
Indeed the exponent sums and the weighted sums of exponent columns
vanish, and the two products of constants are \((27/256)^7\) and
\(-(4/27)^{11}\). After setting \(w=1\) and dividing by the last
monomial, the kernel of the monomial map satisfies
\(x_1^d=1,\ x_{i+1}=x_i^{-e},\ x_{n-1}^e=1\). It is trivial since
\(\gcd(d,e)=1\). The image torus has codimension one and the relation
is primitive. This is the torus identification of Zheng §2.2.

For the geometric calculation we can use
[Abdelraouf–Gugiatti, Theorems 1.1–1.2, (2)–(4) and §3.1](https://arxiv.org/pdf/2602.14204v1).
The entries are nonzero, of gcd one and sum zero, with no opposite
pair. The open fibres have positive even dimension \(2b\), so the
monodromy hypothesis in Theorem 1.1 holds by Theorem 1.2.
The top weight piece in degree \(2b\) of compactly supported primitive
cohomology is hypergeometric. Dually this describes the lowest weight
of ordinary cohomology. Removing ambient torus classes does not change
this weight since those classes have weight \(4b\) (their §2.2.3 and
Remark 2.11). This lowest weight is the image of the smooth projective
compactification \(Y\) by the weight filtration, or dually use the
compact support sequence and weights \(\le2b-1\) on the preceding
boundary group. The hyperplane restricts to zero on the torus.
The ranks below exhaust the primitive dimensions, so restriction
identifies the whole primitive local system. All maps here are natural
on the base, and duality just inverts the spectra used below.

Cancel common entries between the multisets of roots of unity of
orders dividing positive entries and those of orders dividing the
absolute negative entries. By (2) and (20) of that paper the remaining
lists give the spectra at zero and infinity up to inversion. With
\(\Lambda_0=\{1\},\ \Lambda_i=\mu_{e^i}\setminus\mu_{e^{i-1}}\)
for \(i>0\), these are
\[
 \{1\}\sqcup\bigsqcup_{1\le i<n,\ i\ {\rm odd}}\Lambda_i,
 \qquad
 (\mu_d\setminus\{1\})\cdot
 \bigsqcup_{0\le i<n-1,\ i\ {\rm even}}\Lambda_i .
\]
They have distinct entries and size 21 or 22. At one the
pseudoreflection is an orthogonal reflection (its determinant is
\(-1\) by the two lists). The linear and projective orders coincide.
At zero use 1 and a primitive root of order \(e^{n-1}\), and at
infinity vary each factor separately, using 1 and a primitive root
of order \(e^{n-2}\) in the second factor. Thus at \(0,1,\infty\)
the orders are \(27,2,36\) for \(S\) and \(32,2,48\) for \(X\).
Étale comparison gives these same orders on geometric inertia.

### Specialization and independence

At a closed point of any puncture section over an indexing prime
\(p>5\), let \(z\) be a local equation of the section in the strict
henselization of \(\mathbf P^1_{\mathbf Z[1/6]}\). If the linear order
is \(m\), adjoining \(y^m=z\) gives a regular strictly henselian
local ring with parameters \(p,y\), since \(p\nmid m\).
At each finite level of a stable 2-adic lattice, pull the trivializing
cover back to the punctured chart and normalize. This is finite by
excellence and étale away from \(y=0\). At the generic point of
\(y=0\) the \(m\)-th power kills geometric inertia, so it is unramified
there as well. Apply [purity of the branch locus](https://stacks.math.columbia.edu/tag/0BMB)
componentwise. The normalization is normal, finite dominant of the
same dimension over a regular local surface and unramified in
codimension one. The cover therefore extends étale and splits.
Consequently local monodromy factors through the cyclic cover, with
action determined at the generic point of the section. On the strict
henselian trait of the specialization, a unit has an \(m\)-th root.
If \(v\) is the contact order, a tame generator acts by the \(v\)-th
power up to choice of generator, giving projective order
\(m/\gcd(m,v)\) after passing to the limit. Away from the sections
smooth proper base change gives order one. No other vertical primes
have been suppressed.

For indexing primes \(p>p'\), \(v_p(t_p)=2\).
Since \(0<(p')^2+3<p^2\), \(v_p(t_{p'})\) is 0 or \(-2\).
In the unit case \(v_p(1-t_{p'})\) is even. This yields exactly
[Zheng’s comparison in §7.4](https://hexagonmath.org/pdf/2612.07734v1#page=22).

| parameter at \(p\) | projective order for \(S\) | projective order for \(X\) |
|---|---:|---:|
| \(t_p\) | 27 | 16 |
| \(t_{p'}\), unit | 1 | 1 |
| \(t_{p'}\), pole | 18 | 24 |

For completeness, as in Zheng Lemma 4.2 and Proposition 4.3, the joint
Hodge group is connected and surjects onto each individual group.
Over \(\mathbf C\) its Lie algebra has zero radical since the latter
maps to zero in each simple factor. Exactly one simple ideal surjects
onto each factor, and does so isomorphically. A common ideal would
have to identify factors of the same type, since \(B_{10}\) and
\(D_{11}\) differ. Automorphisms of either type preserve the vector
representation, including the diagram involution in \(D_{11}\).
Such an identification gives a one-dimensional intertwiner space,
also over \(\mathbf Q\) by linear equations. Conversely a Hodge map
is an intertwiner. Any nonzero one is invertible by simplicity.

Commelin identifies the same line over \(\mathbf Q_2\) for the connected
algebraic Galois group. Its normality makes the full Galois action
preserve the line, so the two projective representations would be
isomorphic. The table excludes this within each type. Thus the joint
Hodge group has the dimension of the product and equals it. Since the
two determinant characters split, the full Galois image lies in this
product over each \(\mathbf Q_\ell\), where its closure already contains
the product as identity component. This proves ZM2.

## Compatible representatives

For ZM3 use [Zheng v1, Theorem B and Remark 3.2](https://hexagonmath.org/pdf/2612.07734v1#page=9)
and the [Chow lifting results of §7](https://hexagonmath.org/pdf/2612.07734v1#page=19),
Theorem 7.1 and Corollary 7.4. We treat these inputs as assumptions in
the same sense as [ZQ3](ZHENG_QUARTIC.md#products-and-compatible-cycles).
The hypotheses at the start of §6 are full individual groups and no
links between distinct cubics. ZM1 and ZM2 supply them, even though
the sufficient square-class test (1.4) fails for every pair of cubics.
The field \(L\) of §6 is \(\mathbf Q\) by the two squares, and no
distinct members of either kind are linked.

In particular, choose one orientation generator per member in the
alternating primitive Chow line of codimension \(b\dim V_Y\) on
\(Y^{\dim V_Y}\). For each product \(Z\) let \(R(Z)\) be the rational
subring generated by the pullbacks of these cycles, hyperplanes and
same-member diagonals. The inverse primitive pairing is represented by
\(\Delta_Y-d^{-1}\sum_{a=0}^{2b}H^{2b-a}\times H^a\).
Orthogonal invariant theory accounts for all Hodge tensors by pairings
and orientations. The essential extra assertion of §7 is faithfulness
in Chow and compatibility with multiplication and trace. Under these
inputs the class map on \(R(Z)\) is an isomorphism onto the Hodge
ring and after extension to \(\mathbf Q_\ell\) onto the Tate ring.
Its inverse is unique on this subring. For two finite lists, work in
their union with the same generators. The inverses agree on the
overlap and commute with pullback and pushforward for coordinate
projections, permutations and diagonals by Theorem 7.1. This gives
the simultaneous system.

The checker establishes no algebraicity of volume tensors. In particular
the geometric inputs to Zheng’s Theorem B include
[his Dwork preprint, Propositions 10.1 and 14.1 and Theorem 16.1](https://hexagonmath.org/pdf/2612.04681v1).
The statements concern Kimura finite-dimensionality for at most one
affine relation, the pure hypergeometric summand and its algebraic
determinant in the infinite orthogonal case. The compatible sections
above depend on the cited Chow results, without an independent proof
of that construction here.

## Exact trace calculation

Run from the root with CPython 3.12.3, standard library only.

```sh
python3 research/arithmetic/verify_zheng_mixed.py
```

The [checker](verify_zheng_mixed.py) computes all four columns and
also checks the obstruction at 7. We give the reduction in detail
because ignoring the coordinate boundary, or computing only a single
Frobenius trace, would not justify the certificates. The method sums
Gauss products by a matrix on intervals. Its size depends on the
precision and the small relation vector, even at \(q=13^{11}\).

### From the affine cone to one character index

Write \(N=q-1\), \(\gamma=\gamma_Y\), and \([\,]\) for Teichmüller
lift. Let \(C=[t\prod\gamma_i^{\gamma_i}]\). On an integral lift of
a nonzero residue modulo \(s\), raising to \(s^K\) gives the Teichmüller
lift modulo \(s^K\), by the principal unit filtration.
For a nontrivial additive character \(\psi\) of \(\mathbf F_q\) obtained
by trace, the average over \(\lambda\ne0\) of
\(\sum_{x\in\mathbf F_q^n}\psi(\lambda F(x))\) is
\[
 \frac{q(1+N\#Y)-q^n}{N}=q^b u_r .
\]
For \(0\le m<N\) put \(G(m)=\sum_{y\ne0}[y]^{-m}\psi(y)\).
On the whole field the multiplicative Fourier expansion of \(\psi(y)\)
has constant term 1, terms \(G(m)[y]^m/N\) for \(0<m<N\), and term
\(-q[y]^N/N\). Indeed \(G(0)=-1\).

Expand for each monomial. Averaging over \(\lambda\) requires zero
total exponent modulo \(N\). Summing variables requires that the
exponent matrix times the multiplicity column vanish modulo \(N\).
The solutions are precisely the residues \(\gamma_i k\bmod N\)
for \(0\le k<N\). From the last monomial index \(k\), the \(w\)
equation forces the preceding index \(-dk\), and each preceding
chain index is then forced by multiplication by \(-e\). The sum
condition gives the first index. This uses no division modulo \(N\).

When \(z\) of these residues are zero, at each such position choose
exponent 0 or \(N\). Write \(a\) for the number of chosen \(N\)'s,
\(l=n+1-z+a\) for the number of active positions and \(m\) for the
number of adjacent pairs of positions with at least one active.
These pairs are the variables of positive exponent. The factor
multiplying the product of nontrivial Gauss sums and \(C^k/N\) is
\[
 \sum_{\rm choices}(-q)^a(q-1)^{m+1-l}q^{n-m}
       =(-1)^z q^{\lfloor z/2\rfloor}.
\]
For \(z=0\) this is immediate. Otherwise \(x=k/N\) belongs to the
finite set
\(B=\{j/|\gamma_i|:0\le j\le|\gamma_i|\}\).
For each pattern the checker tests this polynomial identity at
\(n+2\) integers. The exponents are nonnegative and total degree
is \(a+1-l+n=z\le n+1\).

Put \(h(x)=\sum_i\{\gamma_i x\}\), an integer, and
\(g(x)=\prod_i\Gamma_s(\{\gamma_i x\})\), with fractional parts
in \([0,1)\). Write \(x_i=\{s^i x\}\).
By [Robert, Theorem 4 (Gross–Koblitz)](https://www.numdam.org/article/RSMUP_2001__105__157_0.pdf#page=13),
\(-G(m)\) is the product over cyclic digit rotations of the gamma
values at the rotated residues divided by \(N\), times \(\pi\)
to the digit sum, with \(\pi^{s-1}=-s\). The sum of the rotated
fractions is the digit sum divided by \(s-1\), by summing place
values. The zero pattern persists on rotation, and \(\Gamma_s(0)=1\).
Since \(n+1\) is odd, the signs combine to give
\[
 u_r=-\frac1N\sum_{k=0}^{N-1} C^k q^{\lfloor z/2\rfloor}
 \prod_{i=0}^{r-1}(-1)^{h(x_i)}s^{h(x_i)-b}g(x_i).                 \tag{1}
\]
The possible negative exponents at endpoints are absorbed by the
displayed \(q\)-power. Indeed the adjacent heights are \(h(x)+z_+\)
and \(h(x)+z_-\), where \(z_\pm\) count the zero positions of either
sign in \(\gamma\). The checker verifies \(|z_+-z_-|\le1\) and that
all open heights are at least \(b\), using cyclic adjacency at zero.
Thus (1) is \(s\)-integral. Its rational denominator divides \(q^{b-1}\),
so \(u_r\) is integral. By the Weil bounds \(|u_r|\le22q\).

### Interval matrix and the endpoint correction

Use one polynomial variable \(X\) per interval between consecutive
points of \(B\). For each target interval \(J\) and digit \(0\le d<s\),
\((J+d)/s\) lies in a single interval \(I\) since multiplication by
\(s\) modulo one permutes the endpoints modulo one. Let
\(c_j=\lfloor\gamma_j y\rfloor\) on \(J\), \(h=-\sum c_j\).
Add to output component \(I\) the following operator on input \(f_J\),
with \(Y=sX-d\),
\[
 C^d(-1)^h s^{h-b}
       \prod_j\Gamma_s(\gamma_j Y-c_j)\, f_J(Y).                 \tag{2}
\]
The matrix is denoted by \(T\). The finite precision justification for
using polynomials is below.

A length-\(r\) closed sequence of branches has a unique real periodic
point in the closed initial interval, by contracting inverse branches.
The forward composite is \(X\mapsto qX-k\), where \(k\) is the integer
with the successive digits. Its fixed point is \(x=k/N\). Also
\(C^{\sum d_i}=C^k\) since \(C^{s-1}=1\). If the product weight
is \(W(X)\), the trace of the composite is \(W(x)/(1-q)\) to the
working precision. In the translated basis \((X-x)^j\) its diagonal
is \(W(x)q^j\), with a negligible geometric tail. This translation
is integral at \(s\).

Interior periodic points give one itinerary each. At a periodic endpoint
there are two, staying on the left or on the right, since each branch
is increasing and carries its chosen side into that same side. At zero
use both 0 and 1, with digit strings all zero and all \(s-1\).
There are no other itineraries, as each open inverse branch lies in a
unique interval and every periodic orbit meeting an endpoint consists
of endpoints. A fractional part zero becomes 1 on the left for a
positive \(\gamma_j\) and on the right for a negative one. Because
\(\Gamma_s(1)=-1\), this change multiplies the weight by \(s\)
per changed position per step. The two itineraries give factors
\(q^{z_+}\) and \(q^{z_-}\) instead of \(q^{\lfloor z/2\rfloor}\).
The smaller exponent is exactly \(\lfloor z/2\rfloor\).
Since \(1-q=-N\), the correct formula is therefore
\[
 u_r=\operatorname{tr}(T^r)+\frac1N
 \sum_{\substack{x\in B,\ 0\le x<1\\Nx\in\mathbf Z}}
 C^{Nx}\prod_{i=0}^{r-1}
 (-1)^{h(x_i)}s^{h(x_i)+\lceil z/2\rceil-b}g(x_i).              \tag{3}
\]

### Polynomial precision

Take \(R=11\), \(g_0=3\) at 5 and 2 at 7 and 13, \(K=R+g_0\),
\(D=2K\). The centered residue modulo \(s^{r+g_0}\) determines
\(u_r\) since \(s^{g_0}>44\). We explain the truncation modulo \(s^K\)
in (2) and (3).

For \(G(X)=\Gamma_s(sX+c)\), \(c\) an integer,
\[
 G(X+1)=R_c(X)G(X),\qquad
 R_c(X)=-\prod_{\substack{0\le i<s\\s\nmid c+i}}(sX+c+i).
\]
The constant of \(R_c-1\) is divisible by \(s\) by Wilson's theorem.
The degree \(i\) coefficient for \(1\le i<s-1\) is divisible by
\(s^{i+1}\) since the nonzero residues give \(Z^{s-1}-1\) modulo \(s\).
The top coefficient is divisible by \(s^{s-1}\).
Thus for \(0\le i\le s-1\), every value of
\(\Delta^i(R_c-1)\) on \(\mathbf Z_s\) has valuation at least
\((i+1)(s-1)/s\), using forward differences. Higher differences vanish.

Apply the finite difference product rule to
\(\Delta^jG=\Delta^{j-1}((R_c-1)G)\). Induction gives valuation
at least \(j(s-1)/s\) at every argument. This bound holds also
for \(G(aX)\) with signed integral \(a\), since a difference of step
\(a\) is a signed sum of translates of a unit-step difference,
and for products by the same product rule. In particular it holds
for the gamma product in (2). For any such function \(H\), Newton
interpolation in the falling factorial basis has coefficients
\(\Delta^jH(0)/j!\) of valuation at least
\[
 j\left(\frac{s-1}s-\frac1{s-1}\right)\ge j/2 .
\]
The series agrees on nonnegative integers by finite interpolation
and hence on \(\mathbf Z_s\) by continuity. This proves that degrees
\(\ge D\) can be discarded modulo \(s^K\). The checker takes \(D\)
extra digits on integer gamma values for all divisions by \(j!\).
At endpoints it uses \(c\in\{0,\ldots,s-1\}\) and evaluates the
polynomial at \((x-c)/s\) with \(x\) known modulo \(s^{K+1}\).

In ordinary powers the degree \(i\) coefficient still has valuation
at least \(i/2\). Multiplying by any \((sX-d)^k\) preserves the bound,
so the outputs of (2) have zero coefficients from degree \(D\) on
modulo \(s^K\), even before truncating. This proves validity under
composition and integral translation of the composite, as used in
the trace argument. The geometric tail there starts at \(q^D\).

### Computing the matrix traces

Order rows and columns together by increasing minimum row valuation
\(a\), capped at \(K\). For a closed walk with a given least vertex
of cost \(a\), every transition has a factor \(s^a\). Divide it out
and work to
\[
 g_0+\max(1-a,R(1-a))
\]
digits, the maximum required for the scaled traces. Nonpositive
precisions contribute zero. This uses at most the available \(K-a\)
digits. Propagate paths from this vertex through strictly later vertices
until first return, recording their weights in \(f(Z)\) through
degree \(R\). The generating function of based walks with that least
vertex is \(Zf'(Z)/(1-f(Z))\). Indeed deleting it from the remaining
matrix changes the determinant by the Schur complement factor
\(1-f(Z)\), and taking the negative logarithmic derivative times
\(Z\) gives the trace difference. Restore the factor \(s^{ra}\)
at length \(r\). This is the same first-return identity as in
[the quartic calculation](ZHENG_QUARTIC.md#precision-and-return-paths).

## Checks and limits

The internal run reproduced both tables, including all four power
determinants, the mod-17 tests and the extra factor at 7. For 5 in
degrees 1–3 and 13 in degrees 1–2, the checker separately counts
points on the entire affine cone. It tabulates the distribution of
the prefix sum with fixed last coordinate, appends each next coordinate
by translating the sum by \(x_i^e x_{i+1}\), then tests the final
right-hand side. The field polynomials of degrees two and three are
checked for absence of roots. Negative tests rejected an increment
to the last cubic trace at 5 and the reducible polynomial \(U^{22}+1\)
in the irreducibility test.

As a second internal calculation, from this directory run
```sh
python3 -c 'from verify_zheng_quartic import primitive_traces as f
for p in (5,13): print(p, f(p))'
```
The [Artin–Hasse code](verify_zheng_quartic.py) agreed at every
degree through 11. At 13 its omitted splitting terms start with
valuation \(1+13+13^2-3=180\), well above 13, and the same vertex
bounds apply with \(g=2\). Both calculations use \(t=-3\).

Independent replay and mathematical review remain open, particularly
for the boundary correction, polynomial precision and the two
specialization arguments. The preprint Chow inputs in ZM3 require
a separate audit. No integral cycle assertion or effective enumeration
of all exceptional parameters is made.
