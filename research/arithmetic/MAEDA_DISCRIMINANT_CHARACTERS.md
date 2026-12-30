# Discriminant characters of Maeda block fields

Let \(d=2^m,\ m\ge2,\ k=12d+4\), and \(f=\det(X-T_2\mid S_k(1))\).
Write \(A\) for the rational cuspidal Hecke algebra. By
[M32](MAEDA_PAIR_TRACES.md#from-edges-to-integers), \(T_2\) has distinct
eigenvalues, all real, and the Galois group \(G\) contains a transposition
from inertia at two. Thus it suffices to prove transitivity and exclude
proper systems of \(q\) blocks of size \(b=d/q\), where \(q,b\ge2\).
In the transitive case \(A\) is a field and such systems correspond to
intermediate fields \(B\) of degree \(q\). The action on blocks is the
action on the embeddings of \(B\).

There are two different uses of small primes here.

* For one weight, an odd number of primes of **the same three cycle
  lengths** can certify all block sizes at once. Each prime separately
  allows every size. The contradiction comes from multiplying the
  forced signs (M44, M47).
* As the weight varies, we can prescribe residue-degree-one places at
  a sparse set of primes. On one unbounded sequence of exponents \(m\),
  every quadratic subfield must have discriminant greater than
  \(\exp(c\sqrt{\log m})\) for an absolute \(c>0\). Every fixed field
  of degree greater than one is eventually excluded, even with square
  discriminant (M45–M46).

**Full symmetry for infinitely many weights remains open.** The second
result allows varying fields and does not establish transitivity. Neither
argument uses an upper bound on the normalization exponent in
[M40](MAEDA_INTERMEDIATE_ORDERS.md#how-much-ramification-must-move-blocks).

## First test the quadratic fields

Let \(r_p\) be the corank of the integral Hecke trace matrix modulo \(p\),
and \(\rho_p\) the deficit in the number of inertia orbits on the \(d\)
roots. By [M36](MAEDA_INTERMEDIATE_ORDERS.md#the-exact-denominator-and-its-two-sources),
\(r_p\ge\rho_p\) and a ramified prime of \(B\) has \(\rho_p\ge b\).
Inertia at two acts trivially on blocks. A singleton root at two fixes
a block under decomposition, so a quadratic \(B\) splits there.

For \(q=2\) start with all nonempty products \(\delta\) of distinct
odd primes with \(r_p\ge d/2\), retaining \(\delta\equiv1\bmod8\).
These are the positive fundamental discriminants passing just those
tests. Trim the list as follows.

1. For a ramified prime, inertia must interchange the two blocks. Every
   inertia orbit upstairs then has even length. As inertia preserves
   every residue, \(f\bmod p\) must be a square. One can use the same
   test on any integral Hecke operator.
2. At a prime unramified in \(B\), **any odd cycle** of a Frobenius
   lift forces splitting. Even when \(f\bmod p\) has repeated factors,
   a factor of odd degree and odd multiplicity suffices. The roots
   above its residue orbit form an invariant set of odd size. More
   generally a place upstairs of residue degree one forces splitting
   by the tower law.
3. At a squarefree reduction, inertness is possible for the cyclic
   action exactly when every cycle is even. Split action is possible
   exactly when a submultiset of the lengths sums to \(d/2\). Alternate
   along each cycle in the first case, and group whole cycles in the
   second. If both tests fail, reject the block size.

Apply these conditions to **one** \(\delta\). This is the method of
[Elsenhans–Klüners, Lemma 2.1 and §§2.3–2.5](https://arxiv.org/pdf/1907.13383),
with the trace support, real place and dyadic action specified here.
For \(q>2\) the sign field may lie only in the normal closure. A fixed
block is compatible with a swap of two others.

## The full character test

**Proposition M42 (Squareclasses and induced permutations).**
For any proper block size \(b\) put \(P_b=\{p>2:r_p\ge b\}\).
One may substitute any proven upper list of odd ramification primes.
Before the other tests the complete list from this support and the
real and dyadic inertia conditions is
\[
  \delta(x)=\prod_{p\in P_b}p^{x_p},\qquad x\in\mathbf F_2^{P_b},
  \qquad \sum_{p\equiv3\bmod4}x_p=0.                         \tag{75}
\]
For \(q=2\) impose the extra conditions above. For a known action of
inertia \(I_p\), enumerate the partitions into \(q\) equal blocks stable
under its generators. Record for each partition whether any generator
moves blocks and whether any induces an odd permutation. An empty list
excludes the size. At odd \(p\) the second bit must equal \(x_p\)
(extend by zeros). Require at least one moving inertia somewhere.

For a permutation with cycle multiset \(L\), the possible block cycle
types are precisely the multisets of integers \(t_C\) obtained by
partitioning the labelled cycles into nonempty packets \(C\) with
\[
            t_C=\frac{\sum_{a\in C} a}{b}\in\mathbb Z,
            \qquad t_C\mid a\quad(a\in C).                    \tag{76}
\]
For a good auxiliary prime \(\ell\) take the degrees of the distinct
factors of a squarefree reduction of \(f\). Require
\[
       \prod_{p\in P_b}(\ell/p)^{x_p}
          \ \in\ \{(-1)^{q-\#\{C\}}:\text{admissible packets}\}.
                                                                  \tag{77}
\]
Here \((\ell/p)\) is a Legendre symbol. Remove \(\ell\) from the support
first if necessary. A singleton sign gives one affine equation over
\(\mathbf F_2\), both signs give no equation, and an empty set is fatal.
The same vector must satisfy every row. At two use \((2/p)\) and the
dyadic action. With full decomposition data test all generators on the
**same local partition**. The resulting list is exact for the specified
local tests. Its members need not be realized by global fields.

*Proof.* The determinant of the embedding matrix of an integral basis
of \(B\) squares to \(D_B\), the positive field discriminant. Its
Galois character is the block sign. Hence \(\delta\) represents
\(D_B\) modulo squares. At odd \(p\) the sign is ramified exactly for
odd valuation, by the square root of a unit or of a uniformizer times
a unit. At two an unramified odd squareclass is \(1\) or \(5\bmod8\),
giving (75). Indeed odd squares are exactly \(1\bmod8\) among units,
and \(\mathbf Q_2(\sqrt5)\) is unramified by \(X^2-X-1\).
Some inertia must move blocks since otherwise \(D_B=1\), impossible by
[the volume argument in M41](MAEDA_INTERMEDIATE_ORDERS.md#weight-388-by-exclusion-of-ramification).

If local decomposition is available at an odd \(p\), take a Frobenius
lift fixing \(\sqrt p\), possible by adjusting by inertia. Its sign
must be \((u/p)\), \(u=\delta/p^{x_p}\). For a different lift multiply
by its sign on \(\sqrt p\) raised to \(x_p\), computed in the local
compositum. All ramified quadratic characters at odd \(p\) agree on inertia,
since square roots of units are unramified. Thus this sign and the
inertia bit determine the local character.
Use \((u/p)\) also at primes where blocks ramify but the sign does not.
At an unramified auxiliary prime quadratic reciprocity and (75) give
(77), including the supplementary law at two.

A cycle of \(t\) blocks accounts for \(bt\) points, and each cycle above
it has length divisible by \(t\). Conversely distribute each of these
cycles cyclically among \(t\) boxes. This proves (76), the clustering
criterion of [Araújo et al., Theorem 2.5](https://arxiv.org/pdf/1611.06450).
Keeping the packet sizes gives the displayed signs. Compare
[Elsenhans–Klüners, Algorithm 42, steps 1–4](https://arxiv.org/pdf/1610.06837),
which uses discriminants after determining generating subfields.

At two more explicitly, [M32](MAEDA_PAIR_TRACES.md#from-edges-to-integers)
gives two singletons, one ramified pair and \(d/2-2\) ordinary pairs.
The singletons must share a fixed block by parity. Every type
\(1^{q-2u}2^u\) for \(0\le u\le q/2-1\) occurs locally. Use \(bu\)
ordinary pairs across the exchanged blocks and pack the remaining
pairs and the two singletons in the fixed blocks. The inequality
\(bu\le d/2-b\) leaves room for the ramified pair. Consequently either
sign at two is possible for \(q\ge4\). \(\square\)

## When the discriminant is a square

**Proposition M43 (Even inertia and trace reciprocity).**
For \(\delta=1\) every ramification prime must have
\(r_p\ge\rho_p\ge2b\). In addition the following product must equal one.
For each odd prime restrict the block action of the local decomposition
group to a Sylow two-subgroup \(P\). On each \(P\)-orbit let \(e_i\)
be the size of an orbit of \(P\cap I_p\) and \(f_i\) their number.
Set \(r=\sum_i(e_i-1)f_i\), separately at each prime. Then \(r\)
is even and
\[
       \prod_{p>2}
       \left[(-1/p)^{r/2}
          \prod_i (-1)^{f_i-1}(e_i/p)^{f_i}\right]=1.          \tag{78}
\]
Unramified primes contribute one. This test uses the same local choices
as M42. For example, a sole ramified prime \(p\equiv3\bmod4\) with
two identical ramified quadratic factors and otherwise split factors
passes the local determinant test but fails (78).

*Proof.* An inertia action of orbit deficit one consists of a single
swap and identities, impossible on the blocks. Above each orbit there
are at most \(b\) inertia orbits, proving the doubled threshold.

Use the Hasse invariants of \(\operatorname{Tr}_{B/\mathbf Q}(x^2)\).
We give the calculation to handle wild inertia as well. Compare the
tame calculation in [Mantilla-Soler, proof of Lemma 2.1 and Definition
2.4](https://arxiv.org/pdf/1308.2187).

For clarity, on a diagonal form take the product over unordered pairs
of entries of the following symmetric bimultiplicative symbols. At odd
residue size \(Q\), with uniformizer \(\pi\), use
\[
 (\pi^a u,\pi^c v)=(-1)^{ac(Q-1)/2}
                    [\bar u]^c[\bar v]^a
\]
where brackets denote the residue quadratic character on units.
At two with \(\pi=2\) use the sign of exponent
\((u-1)(v-1)/4+a(v^2-1)/8+c(u^2-1)/8\).
These formulas suffice without a classification theorem. They are
trivial on squares and satisfy \((x,-x)=(x,1-x)=1\) where defined.
For the second identity reduce negative valuations by inversion, and
interchange \(x,1-x\) if needed. At odd residue size it is immediate
for two units or for positive valuation. At two let \(x=2^a u\),
\(a>0\). For \(a=1\) the exponent is
\(-u(u-1)/2+(u^2-u)/2\), for \(a=2\) both terms are even and for
\(a\ge3\) the second unit is \(1\bmod8\).

Thus replacing entries \(x,y\) by \(x+y,xy/(x+y)\) preserves the
product, by applying the identity to \(x/(x+y)\). This proves basis
independence. Indeed rescale the nonzero coordinates of any proposed
first vector into the basis, then add the corresponding orthogonal
vectors by these binary steps. Order them with nonzero partial norms
by removing a last term different from the nonzero total recursively
in characteristic zero. Continue on the orthogonal complement.
For a positive rational diagonalization the product over all finite
primes is one by quadratic reciprocity on distinct prime generators,
its supplement at two and the formula on equal generators.

At two the trace form is a sum of unit lines \(\langle1\rangle\)
and \(u\) copies of \(\langle2,10\rangle\) from the unramified
quadratics. Its invariant is \((-1)^u=1\) since the sign is trivial
and \((5,5)_2=1\). At odd \(p\), extend scalars to the fixed field
of \(P\) in the local splitting field. Both ramification index and
residue degree of this extension are odd. The displayed odd formula
on rational entries is unchanged, since replacing \(p\) by a unit
times an odd power of \(\pi\) introduces the unit twice in the cross
terms. The local factors now have indices \(e_i,f_i\), by restriction
of embeddings, and degrees powers of two.

On each factor the trace dual lies in \(\pi^{-1}\) times its integer
ring. Otherwise as a fractional ideal it would contain \(\pi^{-1}\)
with nonintegral trace. The residue trace pairing is \(e_i\) times
the finite-field trace pairing on the residue quotient, by filtering
by powers of a local uniformizer. It has rank \(f_i\), with determinant
symbol \((-1)^{f_i-1}(e_i/p)^{f_i}\) by the embedding determinant and
residue Frobenius. Splitting off unit-norm lines by orthogonalization
leaves \(r\) lines of valuation one, since the dual has the stated bound
and two is a unit. Thus \(r\) is even by the square determinant.
The product of the unit parts on these \(r\) lines has the same
quadratic symbol as the determinant of the unit summand. In the pair
formula the unit summand interacts with \(r\) lines, contributing one.
The scaled lines contribute \((-1/p)^{\binom r2}\) times that common
symbol to power \(r-1\). This gives (78), also for \(r=0\). \(\square\)

### Why trivial signs cannot simply be discarded

Even the dyadic action has totally real imprimitive models with
square block discriminant in **every** degree \(q=2^a\ge4\).
Here is a field construction for block size two. It makes no claim
of realizing the Hecke polynomial.

Put \(r=q-1\). Take a prime \(l\) splitting completely in
\(\mathbf Q(\zeta_r,2^{1/r})\) by [Chebotarev, Theorem 3.1](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3),
avoiding \(2r\). The cyclic degree-\(r\) subfield \(C\) of
\(\mathbf Q(\zeta_l)\) is totally real since \(r\) is odd, and
two splits since \(2\) is an \(r\)-th power modulo \(l\).
Choose a totally positive \(\gamma\in C\) of valuation one at one
place above a completely split odd prime and valuation zero at the
others. Congruences modulo the squares of these primes and modulo
8, with \(\gamma\equiv1\bmod8\), suffice after adding a large
positive rational integer multiple of the modulus. Its conjugates
are independent modulo squares by their valuations.

Adjoining all their square roots gives
\(\mathbf F_2^r\rtimes C_r\) with cyclic shift. Indeed a product
of the preceding roots would have to give any new square class
already killed, by the simultaneous eigenbasis of square-root
monomials for the independent sign changes. Thus each adjunction
doubles the degree and the cyclic permutation of the chosen roots
extends the generator. Map the \(i\)-th basis vector to \(g^i\)
for a generator \(g\) of \(\mathbf F_q^\times\). The kernel is
stable, giving the affine quotient
\(\mathbf F_q\rtimes\mathbf F_q^\times\) on \(q\) points. Take
\(B\) fixed by a point stabilizer in this quotient extension.
Its group is doubly transitive and even, since nonzero translations
are products of \(q/2\) swaps and the complement has odd order.
All fields so far are real and completely split at two.

Choose totally positive \(\lambda\in B\) with dyadic squareclasses
\(1,2,5,\ldots,5\) by the same approximation, now modulo 16.
Then \(B(\sqrt\lambda)\) has two singletons, one ramified pair and
\(q-2\) unramified quadratic pairs at two, exactly the permutation
data of M32. The closure group contains one inertia swap and hence
all independent pair swaps by conjugacy. Thus it is the full wreath
product with this affine block group. A quadratic subfield of the
degree-\(2q\) field would give two blocks, fixed individually by
all pair swaps. That would give a two-block quotient of the primitive
affine action, impossible. This leaves an actual higher field
invisible to the quadratic-subfield test and to any demand for
nontrivial block sign.

## One relation for every degree

**Theorem M44 (A common sign obstruction).**
Let \(m\ge5\), \(h=d/8\), and let \(P\) be a finite set of odd
primes containing all possible odd ramification primes for every \(b\). For instance take the odd prime
divisors of the gcd of the trace determinant with any one cofactor.
Use only auxiliary primes outside \(P\cup\{2\}\) of squarefree reduction.
The following criterion is equivalent to \(G=S_d\).

* There is a prime of type \((4h,4h)\).
* For some odd number of distinct primes \(\ell_i\) of type
  \((h,2h,5h)\), the product \(\prod_i\ell_i\) is a square modulo
  every \(p\in P\).

The forward construction of a certificate from \(S_d\) works for
any finite \(P\). The sufficient direction only needs the indicated
upper list. In particular it needs no assumption on the squarefreeness
of the rest of the trace determinant.

*Proof.* The only common subset sums are \(0,d\), proving transitivity.
For the half type the block types are \((q)\) and \((q/2,q/2)\).
For the triple they are exactly
\[
    (q)\quad(q\le h),\qquad (h/b,2h/b,5h/b)\quad(b\le h).       \tag{79}
\]
Indeed two packets would pair \(ih,jh\) with distinct \(i,j\) in
\(\{1,2,5\}\). Equation (76) would force
\((i+j)/\gcd(i,j)\mid b\), impossible for \(3,6,7\).
The one- and three-packet conditions follow from (76) and all relevant
divisors being powers of two. At least one applies since \(q>h\)
implies \(b\le4\le h\). Each has sign \(-1\), eliminating the trivial
character too. Multiplying (77) gives \(-1=1\). This proves primitivity
and hence full symmetry by M32.

Conversely, take the compositum of the splitting field with
\(\mathbf Q(\zeta_{\prod_{p\in P}p})\). Their intersection is abelian
over \(\mathbf Q\) and unramified at two. In \(S_d\) the transpositions
are conjugate and generate, so the only nontrivial abelian quotient
is sign, ramified at two by M32. Thus the fields are disjoint.
[Chebotarev, Theorem 3.1](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)
supplies either shape even with trivial cyclotomic image, avoiding the
finitely many bad primes. One triple prime then suffices. This direction
gives no independent control of the shapes as \(m\) grows. \(\square\)

A full \(d\)-cycle would also give transitivity and force a negative
sign simultaneously by (76). In M44 every observed permutation
individually admits all the block sizes. The product test can use any
relation between forced rows whose right sides multiply to \(-1\),
including the row for \(-1\) in (75). If one uses only the triple rows,
the existence of the stated odd relation is exactly inconsistency of
their equations on the full exponent space, by linear algebra.

## A residue-degree-one place uniform in the prime

The next step supplies actual local information at many odd primes
without asking for a squarefree reduction. The relevant comparison
is [Coleman, Theorem B3.4](https://wstein.org/people/coleman/papers/p-adic_banach_spaces.pdf)
for fixed \(p\), or [Wan, Lemmas 2.3, 2.4 and 3.1](https://webapps.math.uci.edu/~dwan/gm.dvi),
where the Newton lower bound involves the dimensions in weights
\(16+j(p-1)\). We need a precision independent of \(p\). We get this
by using an annihilating polynomial at weight 16 whose degree stays
bounded even when the new space grows.

**Lemma M45 (Uniform comparison with weight 16).**
Let \(p\ge5\) be prime and \(w\ge16\) satisfy
\(w\equiv16\bmod (p-1)p^{240}\). The \(U_p\) slopes strictly below 9
on \(S_w(\Gamma_0(p))\), with multiplicity, agree with those at 16.
If \(w=k\) in our family, \(A\) has a local factor at \(p\) of residue
degree one.

### Integral matrices and their low rows

Put \(n=w-2\). Use ordinary right cocycles for
\(\Gamma=\Gamma_0(p)/\{\pm1\}\) with degree \(n\) polynomial
coefficients. In even degree cocycles kill the central involution.
Over characteristic zero use moment coordinates \(\mu_i=\mu(z^i)\)
for \(0\le i\le n\), representing the homogeneous polynomial
\(\mu((X+zY)^n)\). This is an isomorphism by binomial expansion.
Use the lattice of **integral moments**. For
\(g=\left(\begin{smallmatrix}a&b'\\c&e\end{smallmatrix}\right)\)
the right substitution has output
\[
             (\mu|g)_j=\mu((a+cz)^{n-j}(b'+ez)^j).              \tag{80}
\]
No inverse binomial coefficients occur on this lattice.

Use the Hecke-equivariant comparison
\[
 H^1(\Gamma,V_n)_{\mathbf C}\simeq
 M_w(\Gamma_0(p))\oplus\overline{S_w(\Gamma_0(p))}
\]
of [Sahu, arXiv:2410.20385v1, Theorem 1.1, (1.2), (2.2)–(2.3),
§2.3.1, (4.3) and Proposition 4.3](https://arxiv.org/pdf/2410.20385v1).
Here \(V_n\) denotes the rational polynomial representation. The
cusp comparison is Theorem 5.7 and the complement follows by restriction
to cusp stabilizers in §6. The determinant convention matters.
The left representatives \(\beta_i=\left(\begin{smallmatrix}1&i\\0&p\end{smallmatrix}\right)\),
\(0\le i<p\), give \(p^{-1}\sum_i f((\tau+i)/p)\) on forms.
Indeed right multiplication by a group element permutes these cosets,
as is seen from their distinct kernels modulo \(p\) and the upper
triangular reduction of the group. Explicitly write
\(\beta_i g=g_i\beta_{j(i)}\) by choosing \(j(i)\) so the second
entry of the top row after right translation by \(-j(i)\) is divisible
by \(p\). The resulting \(g_i\) has bottom left divisible by \(p\).
On cocycles \(C(gh)=C(g)|h+C(h)\) the action is
\(\sum_i C(g_i)|\beta_{j(i)}\). These identities concern rational
matrices, so characteristic polynomials and annihilators descend
before taking \(p\)-adic valuations.

Here is a way to use matrices on unrestricted tuples, as in
[the cochain argument of KRG4](KRW_VERY_GENERIC.md).
The group \(\Gamma\) is a free product of a finitely generated free
group and cyclic groups of orders 2 or 3. Recall the presentation
\(\mathrm{PSL}_2(\mathbf Z)=C_2*C_3\) by inversion and inversion
after translation. Generation follows by the Euclidean algorithm.
For freeness, inversion takes the negative half-line to the positive
one and either nonidentity power of \(x\mapsto-1/(x+1)\) takes the
positive half-line into a proper subset of the negative one. A cyclically
reduced alternating word starting with inversion therefore shrinks
the positive half-line strictly, and length one is immediate.
The subgroup description follows by taking the finite graph of its
right cosets \(\Gamma g\) with edges of the two generators. In detail,
use the presentation complex with these vertices, generator edges
and the order-two and order-three relations at every vertex. Its
based loops present the subgroup by reading words. Each nontrivial
generator orbit is a polygon filled by its order relation, so eliminate
one edge and all duplicate cyclic relations. Fixed loops retain only
their own order relation. Contract a spanning tree of the remaining
graph, giving the asserted presentation.

Cocycles are now tuples of generator values subject only to the
norm-zero condition on each finite factor. Project onto these tuples
by \(1-(1+g+\cdots+g^{a-1})/a\) at each generator of order \(a\).
Apply the cocycle formula after this projection, expanding each \(g_i\)
in fixed words, independent of \(w\). The resulting operator \(C_n\)
on all tuples has image in cocycles and acts there by \(U_p\).
Its entries are sums with \(p\)-integral coefficients independent of
\(n\) of actions (80) for matrices \(\gamma\beta_j\) with
\(\gamma\in\Gamma_0(p)\). Hence \(p\nmid a\) and \(p\mid c,e\).
Input column \(i\) is divisible by \(p^i\). For \(j\le14\), the
extra factor \((a+cz)^{w-16}\) is \(1\bmod p^{240}\) coefficientwise
by Fermat and successive \(p\)-th powering. Grouping all indices
through 14 first gives
\[
 C_n=\begin{pmatrix} C_{14}&0\\ L&H\end{pmatrix}+R,\qquad
  v_p(L)\ge0,\quad v_p(H)\ge15,\quad v_p(R)\ge240,              \tag{81}
\]
entrywise, with the bottom rows of \(R\) zero.

### A bound independent of the dimension

There are three parts to the spectrum of \(C_n\).

* The quotient by cocycles has zero operator. On coboundaries the
  action is \(\sum_i|\beta_i\), directly by cancellation in the
  coset formula. This copy of \(V_n\) is faithful as a space of
  coboundaries because the two opposite unipotents in the group
  have no common invariant for \(n>0\). Equation (80) gives a
  triangular matrix with diagonal \(p,p^2,\ldots,p^{n+1}\).
* In \(M_w\) the Eisenstein quotient has roots \(1,p^{w-1}\).
  There are two cusps, represented by infinity and zero, distinguished
  by divisibility of the reduced denominator by \(p\) (complete the
  primitive column to a matrix using Bézout). The series \(E_w(z)\)
  and \(E_w(pz)\) span a stable complement by their independent
  pairs of constant terms, since the Fricke involution exchanges
  them with factors \(p^{\pm w/2}\). The eigenvalues follow from
  the divisor sums.
* Cusp slopes occur twice since Fourier conjugation preserves the
  space and \(U_p\). On the old space each normalized level-one Hecke eigenform
  and its \(p\)-translate give the polynomial
  \(X^2-a_pX+p^{w-1}\) by Fourier extraction. The two copies are
  independent. A level-one form supported on multiples of \(p\)
  is invariant by translation by \(1/p\) and by its conjugate under
  inversion. Upper translation by \(p\), lower translation by
  \(-1/p\), then upper translation by \(p\) give the antidiagonal
  matrix with entries \(p,-1/p\). Composing with inversion gives
  the diagonal scaling and hence invariance by arbitrarily small
  translations, impossible for a nonzero cusp form.
  On the quotient by old forms \(U_p^2=p^{w-2}\). Indeed for the
  determinant-normalized Fricke slash \(W_p\) the level trace of
  \(F|W_p\) is \(F|W_p+p^{1-w/2}U_p F\), using representatives
  \(1,ST^j\) with \(S\) inversion and \(T\) translation by one.
  The trace is old, \(W_p\) preserves the old space and \(W_p^2=1\).

Write \(a_p\) now for the coefficient of \(\Delta E_4\), the sole
normalized form of level one and weight 16. The filtration therefore
gives an integral monic annihilator of \(C_{14}\) of degree 22,
\[
 F(X)=X\prod_{i=1}^{15}(X-p^i)
 (X-1)(X-p^{15})(X^2-p^{14})(X^2-a_pX+p^{15}).                  \tag{82}
\]
Both cusp copies are killed by the same product. No bound on a
change of eigenbasis is required.

Use on \(\mathbf Q_p(T)\) the Gauss valuation
\(v(\sum a_iT^i)=\min_i(v_p(a_i)+i\alpha)\) for \(0\le\alpha\le9\),
extended by quotients. The inverse of \(TI-C_{14}\) has valuation
at least \(-22\alpha\) by the polynomial divided difference of
\(F\) and \(v(F(T))\le22\alpha\). The inverse of \(TI-H\) has
valuation at least \(-\alpha\), since \(H/T\) has positive valuation.
Block inversion bounds the inverse for the triangular matrix in (81)
below by \(-23\alpha\). Multiplying by \(R\) therefore gives strictly
positive valuation, even at 9. The determinant ratio for \(TI-C_n\)
and the triangular comparison is a unit congruent to one. Thus their
characteristic polynomials have equal Gauss valuations throughout
this interval. The slopes of these piecewise linear functions count
roots of valuation above the parameter, by factorization. The extra
high block has only valuations at least 15, and the zero roots on
the tuple quotient can have different multiplicities. More precisely,
subtract \(\alpha\) times each matrix dimension from its Gauss
valuation. The result is the sum of \(\min(v_p(\lambda)-\alpha,0)\)
over its roots \(\lambda\), so the high block and all zero roots
drop out. The low slopes agree. Removing the known coboundary and
Eisenstein contributions and dividing the cusp multiplicities by two
proves the comparison.

### Which slope gives the place?

Put \(s=v_p(a_p)\), allowing infinity. At weight 16 the quotient by
old cusp forms has slope 7. If \(s<7\) take the simple old slope \(s\).
If \(s=7\) take the simple slope 8. If \(s\ge8\) take the two roots
of slope \(15/2\). These assertions follow from the quadratic in (82).
At \(k\ge52\) the new quotient has slope above 9, so the selected
roots come from level one. Each old quadratic has at most one such
low root since the two valuations sum to \(k-1\).

In the simple case the root lies in \(\mathbf Q_p\). In the last
case each root has degree at least two by its valuation and at most
two by the total multiplicity, hence generates a totally ramified
quadratic and is simple. In either case its eigenline is defined over
the root field, since it is a one-dimensional kernel on the old space,
using a rational level-one basis and its translates at \(pz\). The commuting
\(T_2\) acts by a scalar in that field, equal to a level-one \(T_2\) eigenvalue. This gives
a residue-degree-one factor of \(A=\mathbf Q[X]/f\). \(\square\)

## Simultaneous exclusions on an unbounded sequence

**Theorem M46 (Moving discriminants).**
There are absolute \(c,c'>0\) and an unbounded sequence of exponents
\(m\) with the following properties. They apply to any field
\(B\ne\mathbf Q\) embedding unitally in \(A\), whether or not \(A\)
is a field. Write \(q=[B:\mathbf Q]\) and
\(R_B=\prod_{p\mid D_B}p\).

1. If \(q=2\), then \(D_B>\exp(c\sqrt{\log m})\).
2. In every degree, with \(N=4q!\),
   \[
                   c'\log m < (6N R_B)^{310N}.                 \tag{83}
   \]
   In particular the ramification support escapes every fixed finite
   set in bounded degree, including for fields of trivial sign.
   The minimum field discriminant tends to infinity, with the empty
   minimum taken as infinity.

These lower bounds concern the fields themselves. A sign field in
the normal closure need not embed in \(A\), so part 1 does not
automatically bound the conductor of a higher block sign.

*Proof.* For \(p\ge5\), \(p\not\equiv1\bmod8\), let
\(t_p=p^{240}(p-1)_{\rm odd}\). If \(\varphi(t_p)\mid m\), then
\(2^m\equiv1\bmod t_p\), and \(k-16=12(2^m-1)\) is divisible by
\((p-1)p^{240}\). By M45 a prime of \(B\) above \(p\) must have
residue degree one. Imposing this costs at most \(241\log p\) in
\(\log m\) by taking common multiples. For quadratic fields it forces
splitting at every such unramified prime.

### Selecting few primes

For an integer \(Y\) sufficiently large consider every positive
squarefree \(1<D\le Y\) with \(D\equiv1\bmod8\). The characters
\(\chi_D=(\cdot/D)\) are distinct primitive quadratic characters
by the Chinese remainder theorem. We can hit every one with value
\(-1\) at some prime in a **common list of \(O(\log Y)\) primes**
\(p\ge5,\ p\equiv3\bmod4,\ p\le Y^{O(1)}\).

Indeed let \(\mathcal P\) be those primes through \(Z=Y^3\)
and \(H=\#\mathcal P\gg Z/\log Z\) by Chebotarev for \(\mathbf Q(i)\)
and the elementary Chebyshev lower bound. For the latter, each prime
power contribution to \(\binom{2n}n\) has exponent increment at most
one, so \(4^n/(2n+1)\le(2n)^{\pi(2n)}\).
Call a character exceptional if fewer than \(H/4\) of these primes
give \(-1\). As there are at most \(\log_2Y\) zeros per character,
each exceptional sum over \(\mathcal P\) is at least \(H/3\).
If there are \(J\) exceptions, Cauchy–Schwarz gives
\[
  J^2 H/9\le \sum_{n\le Z}
       \left|\sum_{D\ {\rm exceptional}}\chi_D(n)\right|^2
       \le JZ+J^2Y^2 .
\]
Each off-diagonal product has zero sum over a period of length at most
\(Y^2\), since a prime dividing only one conductor gives a nontrivial
local character. Thus \(J=O(\log Y)\).

For each exception use [Pollack, Definition 1.3 and Theorem
1.4](https://www.pollack-math.net/generalsplit6.pdf#page=3)
on the group generated by \(\chi_D,\psi=\chi_{-4},\chi_{-3}\),
with products taken in primitive characters. The exponent is two
and conductor \(f_0=\operatorname{lcm}(4D,3)\le12D\). The form
\((1-\chi_D)(1-\psi)\) has principal coefficient one, length four,
and positive and negative weights both \(4D\). Thus some prime
\(p\nmid f_0\) with nonzero value satisfies
\(p\ll_\epsilon D^{1/4+\epsilon}\). This forces both signs negative
and avoids 3. We need only polynomial size. Alternatively the
effective prime bound below applied to the quadratic field suffices.

For the other characters, \(j=\lceil 5\log Y\rceil\) independent
uniform choices from \(\mathcal P\) leave at most
\(Y(3/4)^j<1\) missed characters in expectation. Equivalently, choose
a prime hitting at least a quarter of those still missed at each
step by averaging. This proves the assertion.

Take \(X=\lfloor(\log Y)^2\rfloor\). Adjoin to our list all
\(5\le p\le X\) with \(p\not\equiv1\bmod8\). Let \(m\) be the lcm
of \(Y\) and the numbers \(\varphi(t_p)\) for the resulting list.
Then \(m\ge Y\) and \(\log m=O((\log Y)^2)\), since
\(\sum_{p\le X}\log p=O(X)\) as in M40. Every embedded field is
totally real. In degree two it splits at two by the singleton in M32,
so \(D_B\) would be one of the tested discriminants if \(D_B\le Y\).
Every test prime with value \(-1\) contradicts residue degree one.
This proves part 1 after choosing \(c\) small enough.

### Derangements for the higher fields

Let \(L\) be the compositum of the normal closure of \(B\) with
\(\mathbf Q(\zeta_{12})\), of degree \(n\le N\). Some element of
the normal closure group fixes no embedding of \(B\), since the
average number fixed is one by transitivity and the identity fixes
\(q>1\). Its action can be combined with complex conjugation on
\(\mathbf Q(i)\) since the normal closure is real. Lift to \(L\).
By [Kadiri–Wong, Theorem 1](https://arxiv.org/pdf/2105.14181#page=1)
there is an unramified rational prime \(p\le |D_L|^{310}\)
with this conjugacy class. It avoids 2 and 3, is \(3\bmod4\), and
has no degree-one place in \(B\). Thus \(p>X\).

The extension \(L\) is unramified outside \(6R_B\), since unramified
local extensions remain unramified under conjugacy and compositum.
At a prime \(l\) a local degree \(a\) divides \(n\) by normality.
Its trace dual is contained in \(l^{-1-v_l(n)}\) times the integer
ring, since otherwise it contains \(l^{-1-v_l(n)}\) with nonintegral
trace. This bounds the local contribution by \(a(1+v_l(n))\).
Consequently \(|D_L|\le(6nR_B)^n\), proving (83).
Finally \(\sqrt{D_B}\ge q^q/q!\) by the same volume argument as M41,
so unbounded degrees cannot supply a bounded discriminant. \(\square\)

A direct sufficient condition for the quadratic exclusion on this
sequence is therefore
\(\log\prod_{p\in P_{d/2}}p=o(\sqrt{\log m})\), allowing all
the ramification deletions of M42. More generally the bound applies
to the largest surviving product, which may be much smaller than
the product of the support. No such uniform upper estimate is used
or established here.

## Exact sign certificates

**Proposition M47 (Weights 388 and 772).**
The following data certify \(S_{32}\) and \(S_{64}\) by M44.
At 772, for each \(q\ge4\), every proper subset of the seven triple
rows admits a character under the corank and congruence tests (75).
The entire set admits none.

| \(k\) | \((4h,4h)\) | primes of type \((h,2h,5h)\) |
|---|---:|---|
| 388 | 751 | 34693, 89057, 112019 |
| 772 | 50527 | 255209, 391613, 675959, 1681307, 2073937, 2334187, 2382559 |

Both weights are within [Ghitza–McAndrew, Theorem 1.5](https://arxiv.org/pdf/1207.3480).
The example measures the effect of requiring simultaneous signs.

*Proof by exact calculation.* The [checker](check_maeda_characters.py)
reconstructs the integral Fourier operators, trace matrix, cofactor gcd
and certified residual factorizations by [the M41 procedures](check_maeda_intermediate.py)
using [the unit triangular basis](check_maeda_projectors.py).
It checks the entire gcd by multiplication of prime powers and computes
coranks by reduction of the full trace matrix. At 388 the prime list
is that of M41. At 772 the exact odd lists \(P_b\) in (75) are as follows.

| \(b\) | primes |
|---|---|
| 32 | \(3,5,7,11,13,17,19,23\) |
| 16 | preceding row and \(29,31,37,41,43,59,193,257\) |
| 8 and 4 | also \(97\) |
| 2 | also \(47,67,73,103,107\) |

For a separate quadratic calculation at 772 the square reduction test
leaves \(3,5,7,17\), so the complete nontrivial list after splitting
at two is \(17,105,1785\). The root \(9\bmod11\) has multiplicity
seven and \(8\bmod19\) has multiplicity five. Both primes must split.
Their character values in list order are \((-,-,+)\) and \((+,-,-)\).
This already excludes all three candidates without any lifting.

In the table below the half prime always gives both \((q)\) and
\((q/2,q/2)\). The counts start with **only** (75) and at \(q=2\)
the extra row for two, including the zero vector throughout if feasible.
The next counts impose the first six and then all seven negative signs.

| \(b\) at 772 | possible triple projections | initial | six | seven |
|---|---|---:|---:|---:|
| 2 | \((4,8,20)\) | 2097152 | 32768 | 0 |
| 4 | \((2,4,10)\) | 65536 | 1024 | 0 |
| 8 | \((8),(1,2,5)\) | 65536 | 1024 | 0 |
| 16 | \((4)\) | 32768 | 512 | 0 |
| 32 | \((2)\) | 64 | 2 | 0 |

For example at \(b=8\) either put all cycles above one 8-cycle
or separate them above cycles of lengths \(1,2,5\). A pair of
cycles cannot be a packet by (79). Both signs are negative.
The checker enumerates every packet containing the last labelled
cycle and recurses on the complement, so each cycle partition is
visited once. Binary elimination counts the solutions and checks
all seven omissions for \(q\ge4\). Independently of these counts,
Euler's criterion on the product of the listed triple primes gives
\(+1\) at every odd cofactor prime at each weight, proving the two
exclusions. At 388 the initial counts in increasing \(b\) are
\(2048,512,512,16\) and all four drop to zero. This calculation
deliberately uses only coranks for the odd support. With the fuller
local information in M41 no field survives even before imposing
these auxiliary signs. \(\square\)

### Replay and remaining obligation

From the repository root with CPython 3.12.3, python-flint 0.9.0
and FLINT 3.6.0 run

    .venv/bin/python research/arithmetic/check_maeda_characters.py
    .venv/bin/python research/arithmetic/check_maeda_intermediate.py

The internal runs recovered the data above and the original local
lifts of M41. Controls include impossible and ambiguous packets,
inconsistent rows and a deleted factor from each square relation.
There is no independent replay, formal verification or external review.

For an unbounded sequence it remains to obtain transitivity and
the sign contradictions for the same weights. One precise target
is the half and triple data of M44, with no bound on the number of
triple primes. A weaker sufficient approach can use arbitrary shapes
with no common proper subset sum and eliminate every block size
by M42–M43. M46 only removes small discriminants. It gives no
uniform control of the rest of (75) or of the required shapes.
