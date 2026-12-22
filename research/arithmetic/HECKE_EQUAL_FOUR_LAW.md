# The equal-four law and the last denominator

Put \(E=[1,-1,1,-9,-8]\), \(T=E^{(-17447\cdot19417)}\).
Use the [equal-four family](HECKE_EQUAL_FOUR.md) with \(r\)
labelled disjoint blocks of **any fixed size \(s\ge2\)**. Order the
\(rs\) distinct primes by product at most \(Y\), with any fixed
partition of the increasing positions or all labelled partitions.
Use the [admissible primes](HECKE_PAIRING_CUBES.md#the-family-and-the-meaning-of-probability)
\(\mathcal U_0\) excluding 19417. Thus each prime is one modulo eight,
a nonzero square at \(431,73,79,239,743\), with \(X^3-X-8\)
irreducible. Write \(u_i\) for the block products, \(F\) for the
field of their square roots and \(X=\Sha(T/F)[2^\infty]\).

Let \(\mathcal C\) require the **complete marked rational lifting
history** at every vertex of this cube. The common binary plane
survives the first pairing, the second is nonzero and the next
space is zero. This includes the origin. On a plane these are
exactly the histories with rational rank zero and rational primary
group \(C_4^2\), where \(C_m=\mathbb Z/m\). The
[calculation at 19417](HECKE_PRIME_PAIRING.md#the-local-obstruction-at-19417)
gives the origin. This conditioning does not include Selmer lifts
chosen as actual cocycles, auxiliary twists or proper subfield
modules.

Write \(G=\operatorname{Gal}(F/\mathbb Q)\), \(\Lambda=\mathbb Z_2[G]\),
\(g_i\) for the sign change of just root \(i\), \(t_i=1-g_i\)
and \(t_I=\prod_{i\in I}t_i\). On \(\mathcal C\) the
[integral relation](HECKE_EQUAL_FOUR.md#one-relation-determines-the-integral-action)
gives \(X=(\Lambda/(f))^2\), with augmentation normalised to four.
For \(f=\sum f_I t_I\) put \(p_{ij}=f_{ij}/2\bmod2\),
\(q_{ijk}=f_{ijk}\bmod2\). These bits do not depend on the generator.

**Theorem (Conditional pair and triple law).**
Put \(m=r+\binom r2\), \(M=\binom r2+\binom r3\).
For every fixed \(r,s\) as above and every word \(v\),
\[
 \Pr_Y(\mathcal C)\longrightarrow 2^{-r-m},\qquad
 \Pr_Y((p,q)=v\mid\mathcal C)\longrightarrow 2^{-M}.             \tag{1}
\]
If all primes are individually required to have zero first change,
omit the first factor \(2^{-r}\). The conditional law is unchanged.

At degree four the two [biquadratic groups](HECKE_EQUAL_FOUR.md#the-first-ambiguity-is-biquadratic)
therefore have probability \(1/2\) each. At degree eight all sixteen
words have probability \(1/16\). There is one further test for
the exponent.

**Theorem (Octic law).**
For \(r=3\), when \(p=q=0\) the bit
\(h=f_{123}/2\bmod2\) is intrinsic and conditionally fair in the
limit. The following are the full limiting elementary-divisor
distributions on \(\mathcal C\).

| Degree | Condition | \(X\) | Probability |
|---:|---|---|---:|
| 4 | \(p=0\) | \(C_4^8\) | \(1/2\) |
| 4 | \(p=1\) | \(C_2^2\oplus C_4^4\oplus C_8^2\) | \(1/2\) |
| 8 | \(q=1\) | \(C_4^{12}\oplus C_{16}^2\) | \(1/2\) |
| 8 | \(q=0,\ p\ne0\) | \(C_2^4\oplus C_4^8\oplus C_8^4\) | \(7/16\) |
| 8 | \(q=p=0,\ h=1\) | \(C_2^2\oplus C_4^{12}\oplus C_8^2\) | \(1/32\) |
| 8 | \(q=p=0,\ h=0\) | \(C_4^{16}\) | \(1/32\) |

The argument below uses the weighted estimates of the 431 project.
It upgrades [positive lower proportion](HECKE_EQUAL_FOUR.md#realising-the-bits-by-twists)
in two ways. A finite matrix suffices even if an auxiliary
rational twist has positive rank. Also we can choose auxiliary
directions **after** matching the lower data. Partitioning by the
choice will cost no density. This second point is essential even
at degree four.

## A finite matrix at all the characters

**Lemma (Two relaxed primes).**
On any finite cube of admissible directions, including extra
directions, suppose all rational first bits vanish. There is an
element \(a\in(\mathbb Z/64)[G]\), using the enlarged group, with
the following properties.

* For a rational character \(\chi\) surviving to height \(j\),
  \(2\le j\le4\), \(\chi(a)\) is divisible by \(2^j\) and its
  quotient modulo two is \(B_j(\chi)\).
* Projecting onto any equal-four face gives an associate of
  its \(f\) modulo 64.

No finiteness hypothesis on the other faces is used.

**Proof.**
Choose two good test primes splitting completely in the enlarged
multiquadratic field. Require Frobenius on \(T[64]\) conjugate to
the unipotent matrix with upper entry one and require the two
unramified residual evaluations to be coordinates on the common
Selmer plane. Here are details of compatibility. The discriminant at 431 has valuation one and the reduction
is multiplicative. Over an unramified extension its nonsingular
special fibre is a split torus. Its points of order 64 lift
to points of the same order over an unramified extension by
smooth lifting and unique division by 64 in the formal group.
Inertia therefore fixes a primitive vector and has determinant
one by the Weil pairing. It acts nontrivially modulo two, since
the quadratic sign field has discriminant \(-431\). Thus an
inertia element has unit upper entry, which can be scaled to
one. It fixes the multiquadratic field. The two
[vertex classes](HECKE_PRIME_DEPTH.md#the-cycle-at-431)
are ramified separately at 73 and 239. On the Tate module
inertia at either of these acts by scalars, since the original
curve has good reduction there. A commutator with an element
acting by a three-cycle on \(V=T[2]\) thus fixes \(T[64]\) and
the multiquadratic field. On the two cocycles its evaluation is
zero on the other coordinate and \(1-\sigma\) times the nonzero
inertia value on this one, for a three-cycle \(\sigma\).
Conjugates span the full binary plane in that coordinate.
Multiplying the element at 431 by such elements prescribes both
evaluations in \(V/(\mathrm{Frob}-1)V\). Apply Chebotarev to the
joint finite field. All the indicated requirements are invariant
under conjugacy.

At either prime and any \(m\le6\), local \(H^1(T[2^m])\) is free
of rank two over \(\mathbb Z/2^m\). The unramified line is the
Frobenius cokernel and the inertia quotient the kernel of
\(\mathrm{Frob}-\ell\), where \(\ell\equiv1\bmod64\) is the
prime. Both are free lines by the chosen matrix. The first is
the Kummer condition. Take a generator and a complementary
generator dual to it for local Tate duality, transporting these
choices to the split places and the twists. They can be used
compatibly at all precisions by taking Frobenius and tame inertia
values in the unramified module. The local form from the Weil
pairing is symmetric and the unramified line is isotropic.

Relax the Kummer conditions at these primes, keeping the others,
over the enlarged field. Projection onto the **unramified
coordinates** is an isomorphism. First check injectivity modulo
two. Over the rationals the two original Selmer classes already
span the unramified coordinates. By reciprocity they force both
complementary coordinates of any relaxed class to vanish.
Thus the relaxed space there is the original plane. Upstairs
a nonzero kernel would have a nonzero invariant, since \(G\)
is a two-group. This descends to a rational relaxed class by
inflation–restriction. Indeed there are no global invariants
on \(V\), the original places split, all added three-cycle
places have zero local cohomology and elsewhere the unramified
test descends on inertia. This contradicts rational injectivity.

At precision \(2^m\) a nonzero kernel would contain an element
of order two. Such an element comes from the binary relaxed
space by the Kummer sequences and absence of global two-torsion.
At the relaxed places inclusion multiplies the coordinates by
\(2^{m-1}\), proving injectivity. Finally the image of relaxed
localisation is its own orthogonal complement in the sum of
the test planes. Indeed prescribe a tuple there and use
[finite Poitou–Tate duality, (3.7)](https://arxiv.org/pdf/2103.08530v3#page=13)
with zero conditions there and self-dual Kummer conditions
elsewhere. The dual Selmer group is precisely the relaxed space.
This gives the required order, proving surjectivity.

At precision 64 the complementary coordinates are consequently
a two by two matrix \(L\) on the unramified coordinates over the
group ring. It reduces at all lower precisions. Its signed
specialisation is exactly the rational matrix for that character.
Indeed the rational relaxed space has the same graph description
by the preceding argument. Restrict its classes, using the twist
isomorphism. Their split coordinates are signed diagonal vectors.
The group ring acts on these by evaluation, and the coordinate
at the identity recovers the original vector. This argument
does not divide by the group order.

Write \(L_\chi\) for a rational matrix. Its kernel at precision
\(2^j\) is \(2^j\)-Selmer. Full survival to height \(j\) gives
two lifts with independent reductions, so \(2^j\mid L_\chi\).
The kernel of \(L_\chi/2^j\bmod2\) is exactly the next surviving
space. By alternation and the [lifting rule](HECKE_PAIRING_CUBES.md#the-family-and-the-meaning-of-probability)
this matrix is either zero or invertible. Moreover its diagonal
is zero. Orthogonality of the local graph gives
\[
 L_\chi+L_\chi^t+L_\chi^t C L_\chi=0\pmod {64}
\]
for the form \(C\) on the complementary generators. The diagonal
implies the assertion since \(2j\ge j+2\) and \(j+2\le6\).
Hence either off-diagonal entry reads exactly the bit in the lemma.

On an equal-four face, the same restriction argument identifies
the projected matrix with that of the smaller field. Its kernel
is \(X[64]\). The dual cokernel presentation (transpose with
group inversion, which fixes every element) therefore presents
\((\Lambda/(f,64))^2\) by the integral action and perfect
Cassels–Tate duality on \(X\). Both standard generators form a
minimal pair, since their reductions give a basis. Any generating
pair of this free rank-two module over \(\Lambda/(f,64)\)
is a basis. Thus every entry is a multiple of \(f\) modulo 64.
At augmentation an off-diagonal entry has valuation two, so the
multiplier is a unit. Take \(a=L_{12}\). \(\square\)

Write \(a=\sum a_D t_D\). For any face surviving to height \(j\)
throughout, integral Boolean differencing gives
\[
  \partial_D B_j = 2^{|D|-j}a_D\bmod2,\qquad |D|\le j,          \tag{2}
\]
with the coefficient taken after specialisation to that face.
All required divisions are exact. This recovers the
[three-face identities](HECKE_EQUAL_FOUR.md#recovering-the-bits-on-three-auxiliary-faces)
and the [one-height-higher identity](HECKE_PROPER_SUBFIELDS.md#reading-the-missing-bit-one-height-higher)
through height four without a tail deletion. It also works
in any binary basis, including directions sharing prime factors.

## Removing the auxiliary conditions

We spell out the two estimates from the existing argument that
we use. In the [one-subset estimate](HECKE_PAIRING_CUBES.md#the-estimate-on-one-subset)
take a set \(I\) of moving blocks and \(|I|\le j\le s|I|\).
The sign of the sum of the \(j\)-th bits on **an odd list**
of fixed admissible translates twisted by \(u_I\), extended by
zero unless all the listed planes survive through \(j\), has
mean \(o(1)\) against bounded products of weights each omitting
one block of \(I\). Individual prime weights are allowed for
\(j\ge2\). Use [the odd-list proof](HECKE_EQUAL_FOUR.md#the-weighted-input),
which uses the simultaneous translation in Theorem H. For
\(j=4\) the same proof takes four active primes. We also use
the first-pairing change on a fixed restriction of scalars as a
sum of finite prime labels. This is the
[coboundary version](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height)
of [Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
at old three-cycle primes. The primes in the fixed translates
are excluded from the moving blocks, a cost \(o(1)\) in product
order by the fixed-prime-factor count.

First signs are additive changes, so testing them on the \(r\)
blocks costs \(2^{-r}\), or one with the individual restriction.
On that event \(B_2\) is a quadratic polynomial by (2).
The second tests on the singles and pairs are jointly fair by
removing pairs first and singles second with the height-two
estimate, retaining the first labels. For a required bit \(b\)
use half the survival indicator plus \((-1)^b/2\) times the
zero-extended sign. This proves the first assertion of (1) and
allows any prescribed quadratic with constant one.

Fix a space \(H\) of \(2r+4\) disjoint auxiliary directions
with zero first changes and
\[
                 B_2(T^x)=1+Q(x),\qquad x\in H ,
\]
where the polar form of \(Q\) is nonsingular. The last paragraph
provides it, for instance with \(Q=\sum x_{2i-1}x_{2i}\).
On \(\mathcal C\), the mixed polar terms between \(H\) and
the moving directions are individual-block data. In fact for
each fixed \(x\) the height-two difference at \(x\) is a first
form on the restriction of scalars from \(\mathbb Q(\sqrt x)\)
by [quadratic comparison (2)](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height).
Its change is a sum of individual prime labels. We may partition
by these labels before averaging. There are finitely many cells
for fixed \(H,r,s\).

The kernel on \(H\) of all mixed terms has codimension at most
\(r\). On it the polar rank is at least four. Thus we can choose
\(b,c\) in the kernel with
\[
                   Q(b)=Q(c)=Q(b+c)=1 .
\]
Indeed on two symplectic planes one either already has such a
plane or has two hyperbolic planes. In the latter case take
\(b=e_1+f_1,\ c=e_1+e_2+f_2\) in hyperbolic bases.
Choose the first suitable pair in a fixed ordering for each
cell. The three nonzero parallel faces now all survive to three.
Writing \(B^x_j(I)=B_j(T^{x+u_I})\) in additive square-class
notation, (2) gives
\[
 q_{ijk}=\partial_{ijk} B^b_3,\qquad
 p_{ij}=\partial_{ij}(B^b_3+B^c_3+B^{b+c}_3).                 \tag{3}
\]
Indeed changing an auxiliary sign changes a triple coefficient
by a multiple of two. The mixed second difference in \(b,c\)
changes a pair coefficient by a multiple of four.

For a nonconstant Fourier character of (3) with a selected
triple, its full triple vertex gives one third sign. All other
factors omit a block of the triple or are individual prime
weights. In the absence of triples a selected pair gives three
third signs. The second test on this pair is exactly survival
of those three vertices on the retained first and mixed labels.
Absorb it in the zero extension. All other factors again have
the required omissions. The height-three estimate applies even
for \(s=2\). Summing over the finite partition gives \(o(1)\)
before division by \(\Pr_Y(\mathcal C)\), proving (1).
In particular no choice of auxiliary labels is counted more
often because it admits many planes. \(\square\)

## The octic bit missed by the cubic polynomial

We prove the second theorem. The issue occurs on
\(\mathcal Z=\mathcal C\cap\{p=q=0\}\). A choice of auxiliary
plane useful for (3) need not have vanished third forms.
We will find three parallel faces where they do vanish, using
only tests on **proper** subsets of the three moving blocks to
choose the plane. Throughout this proof auxiliary spaces are
fixed before \(Y\) grows.

### Fixed directions and a variable kernel

Take \(H\) now of dimension 16 with nonsingular polar form as
above, and fix \(x_0\in H\) with \(Q(x_0)=1\).
We can adjoin a fixed space \(V_0\) of \(3l\) more disjoint
directions, for any integer \(l\), so that
\[
 \begin{split}
 B_1&=0,\quad B_2(T^{x+v})=1+Q(x) \quad (x\in H,\ v\in V_0),\\
 B_3(T^{x_0+v})&=B_3(T^{x_0})+
               \sum_{j=1}^l v_{3j-2}v_{3j-1}v_{3j}.            \tag{4}
 \end{split}
\]
For this fixed construction alone take four primes per new
direction. Make all first changes and mixed terms with \(H\)
zero by requiring zero sums of the fixed first-form labels.
These have positive limiting probability, since four independent
copies of a finite label can agree. On the \(x_0\) face require
the second tests zero, then the displayed third polynomial.
Apply the one-subset estimate in decreasing subset size.
At each size remove the third indicator first, leaving its
survival requirement, then remove the second if needed. On
triples, second survival follows from the quadratic law. On
pairs and singles the zero extension includes the second test
at that vertex. The lower tests on smaller subsets and the
individual labels are allowed weights. This gives positive
probability by the triangular relation between polynomial
coefficients and vertex values. The quadratic law gives the
first line throughout.

For a moving tuple in \(\mathcal Z\), kill the three mixed
second polar terms with the moving directions on \(H\oplus V_0\).
On the resulting space, the three functions
\[
            x\longmapsto a_{ij}^{\,x}/2\bmod2,\qquad i<j,
\]
are linear. Here \(a_D^{\,x}\) is the coefficient in the moving
variables after setting the auxiliary character to \(x\).
Indeed the constant is zero by \(p=0\), and terms with two
auxiliary indices cost four. Kill these three functions too.
On the remaining subspace of \(H\) the polar rank is at least
\(16-12=4\). Choose \(b_0,c_0\) there with \(Q\) one on all
three nonzero combinations. In \(V_0\) let \(C_0\) denote
the kernel of the three mixed second terms and \(C\subset C_0\)
the smaller common kernel, of codimension at most six in \(V_0\).
The three cosets
\[
        b_0+C,\quad c_0+C,\quad b_0+c_0+C
\]
all have second bit zero throughout their moving cubes. Their
third polynomials on the moving cube have no pair coefficients,
by the linear tests, and no triple coefficient by \(q=0\).
It remains to kill the constants and three singletons on
each of these cosets.

For each of \(x=b_0,c_0,b_0+c_0\), the constant function in
question is \(v\mapsto B_3(T^{x+v})\) on \(C\). It is cubic
with the same degree-three part as (4) restricted to \(C\).
This follows from (2) since terms involving another auxiliary
index disappear modulo two at degree three. The three singleton
functions are
\[
               v\longmapsto a_i^{\,x+v}/4\bmod2 .
\]
They are quadratic with polar forms independent of \(x\).
To see this take a basis of \(C\) and use (2), now on the
combined surviving face. The coefficients with two directions
of \(C\) and one moving direction are independent modulo two
of translation. Select \(x_*\in H\) with \(Q(x_*)=1\) in the
kernel of the three mixed second terms, using only the lower
labels. Such a choice exists by the rank bound. These polars
may therefore be computed at \(x_*\) on
the larger space \(C_0\), using just that one moving direction.

### Why the three polar forms have large rank

Here one needs more than positive probability of previous
prescriptions. Conditional on the fixed first and mixed second
labels, the three polars on \(C_0\) are independent uniform
alternating forms in the limit, in the following precise sense.
Use the first-pairing changes described below as their proxies
before imposing \(\mathcal Z\). They agree on \(\mathcal Z\).
We only need the unconditional probability of a low-rank exception
with the first and mixed labels fixed, so we never assume their
law after further conditioning.

Fix a possible \(C_0\) and a basis. For every two basis vectors
\(v,w\), take the restriction of scalars of \(T^{x_*}\) from
the biquadratic field of these directions. The original square
survives through three. By twice applying
[the difference identity](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height),
the first form on this restriction, pulled back to a pair of
lifts of a basis under coordinate sum, reads
\(\partial_{vw}B_3\) on the square. Its **change** on twisting
by \(u_i\) is precisely the desired polar entry. Indeed on
\(\mathcal Z\) that translated square also survives through
three. The two successive coordinate sums are onto. The
identity needs only independent square classes, as the same
two sum-and-difference isogenies apply to any basis. These
first changes are sums of single-prime labels even off the
survival event.

For clarity, the following verifies the independence assertion
using the [nested commutator calculation in Theorem H](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Take the joint finite field of the first changes, including
the original plane and the one-direction restrictions for the
mixed labels. Inertia at the distinct fixed primes spans the
translation group dual to \(H\oplus V_0\), since the original
fixed blocks are disjoint. Thus for the chosen basis there are
elements \(\tau_v,\tau_w\) acting trivially on the original
two-torsion and flipping just the indicated coordinates, extending
the basis to all fixed directions. They can be products of
inertias. Choose \(h,h'\) fixing all these roots and the residual
field with arbitrary evaluations on the original plane. The
two vertex inertias and their conjugates give these evaluations
as in the relaxed-prime argument.

On a restriction with permutation module \(V[J]\), the evaluation
of a cocycle \(z\) on \([\tau_w,[\tau_v,h]]\) is
\((\tau_w-1)(\tau_v-1)z(h)\), with \(V=T[2]\).
Here the bracket order is chosen for the indicated left action.
This vanishes on all modules in the list except the selected
two-direction module. There it is the constant vector of value
\((\pi z)(h)\), for coordinate sum \(\pi\).
Commuting once more with \(h'\) kills all the input cocycles
and fixes all quadratic labels. In the cup primitive the change
for \(z,z'\) is
\[
 e((\pi z)(h),(\pi z')(h'))+e((\pi z)(h'),(\pi z')(h)),
\]
using the binary Weil pairing \(e\). This follows by expanding
the coboundary on the last commutator, as both entries act
trivially on the module. It can be made one. Thus this
permutation of the Frobenius elements flips exactly the selected
entry, keeping all the lower labels. The coboundary corrections
at the old places are quadratic labels too. This is the
[prime translation argument](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
at two restriction indices. Chebotarev and the fixed-label product
count give joint uniformity. This works for each cell of the
finite partition by the lower labels defining \(C_0\), which
involves no two-direction labels. Only the **values** of the
lower first-form changes and the quadratic labels are fixed,
not Frobenius elements in a larger field.

For a uniform alternating matrix in dimension \(n\), the expected
kernel size is \(1+(2^n-1)2^{1-n}<3\). Apply this to all seven
nonzero combinations. Restriction to \(C\) loses at most six
more in rank. Consequently except for proportion \(o_l(1)\)
in upper limit as \(Y\to\infty\), every nonzero combination
on \(C\) has rank at least \(l\), even if the last three
linear conditions defining \(C\) depend on the forms. This
estimate also holds on intersecting with \(\mathcal Z\), whose
probability tends to a fixed positive number.

### Finding the faces without revealing the last vertex

Choose \(v,w\) uniformly in \(C\). On the three translates
\(b=b_0+v,\ c=c_0+w,\ b+c\) test the twelve conditions
just described. Their common zero density is \(2^{-12}+o_l(1)\)
on the high-rank event. For a character using only singleton
conditions the quadratic polar on \(C^2\) has at least one
nonzero block of rank at least \(l\). Indeed if the combinations
on the three faces are \(L,M,N\), its blocks are
\(L+N,N,N,M+N\). The binary quadratic bias bound follows by
squaring the mean and averaging differences.

For any character using a constant condition, the cubic part
has in each group of six coordinates the same nonzero cubic
\[
  \alpha v_1v_2v_3+\beta w_1w_2w_3+
                  \gamma(v_1+w_1)(v_2+w_2)(v_3+w_3).
\]
Its third difference is a nonzero trilinear form. On the full
space the eighth power of the bias is at most \(\theta^l\)
for some absolute \(\theta<1\), by three applications of
Cauchy–Schwarz. Indeed the mean of the third difference sign
factors into \(l\) copies, each nonnegative by averaging the
last variable, and strictly less than one. This ignores arbitrary
terms of degree at most two. The bound on bias loses at most
\(2^{12}\) on \(C^2\), by expanding its indicator into linear
characters. This proves the claimed density. In particular a
suitable pair exists for all sufficiently large \(l\) off the
stated exception.

The construction so far proves coverage. For the actual partition
do **not** condition on the matrices used to prove coverage.
Take the first independent pair \(b,c\) in the entire fixed space
for which the three auxiliary faces have first three bits zero
on every proper subset of the moving indices. These tests are
products of bounded proper-subset weights, with finite expansion
of the earlier failed choices. At the full vertex impose survival
through height four on all three faces. This is equivalent,
on the chosen cell with \(\mathcal C\), to imposing \(\mathcal Z\).
In one direction (3) gives \(p=q=0\). Conversely first and
second bits extend by degree. On each face the remaining third
difference is \(q\) by (2). The event \(\mathcal C\) itself
can be tested on proper subsets by degree, retaining the first
tests.

On this event (2) reads
\[
             h=\partial_{123}(B_4^b+B_4^c+B_4^{b+c}).
\]
Indeed the three auxiliary coefficients are even, and their sum
agrees with the original triple coefficient modulo four. On the
original face the lower coefficients are multiples of four,
so the bit survives a change by a unit. The height-four estimate
applies at the full vertex since \(3\le4\le3s\), with the
survival indicators absorbed into the sign. Thus the imbalance
on the covered set tends to zero for fixed \(l\). Now let \(l\)
increase. Coverage and (1) prove conditional fairness on
\(\mathcal Z\).

Finally one can normalise the octic relation to
\[
     4+2\sum p_{ij}t_{ij}+c\,t_{123},\qquad 0\le c<4.
\]
Kill linear terms by multiplying by \(1+z t_i\), then adjust
pairs by \(1+z t_{ij}\), then the triple by \(1+z t_{123}\).
In each step the coefficient changes by \(z\) times the
character value with exactly those negative signs, four times
a unit. Earlier coefficients are unchanged. Here \(c\bmod2=q\),
and for \(p=q=0\), \(c/2=h\). The
[checker](hecke-slice-profiles/replay/check_equal_four_law.py)
computes the Smith valuations in all 32 cases using
\(t_I t_J=2^{|I\cap J|}t_{I\cup J}\). It gives the table after
doubling the multiplicities. This does not assign a distribution
to the higher digit of \(c\) in the cases where it makes no
difference to the table. \(\square\)

## A random polynomial and its inverse

The order of limits below is \(Y\to\infty\) for each fixed
\(r,s\), then \(r\to\infty\). We also give the corresponding
statement for a random polynomial model without a prime cutoff.

Use Boolean character coordinates \(z_i=t_i/2\) and
\(U=f/4=1+\sum c_I z_I\), normalised at zero. Thus
\(v_2(c_I)\ge\max(1,|I|-2)\). The model chooses independent
fair bits for the pairs and triples of \((U-1)/2\bmod2\).
A simple version sets
\[
                  U=1+2\sum p_{ij}z_{ij}+2\sum q_{ijk}z_{ijk}.
\]
Allow **any** remaining coefficients and higher digits satisfying
the bounds, even as functions of these bits. The simple version
alone loses the octic exceptional case. We will not assume a
Haar distribution on the higher digits.

Write \(U^{-1}=\sum d_I z_I\), and set
\[
 L_r=\max_I\{|I|-v_2(d_I)\}=\log_2\exp X-2,\qquad
 D_r=\max_{k\ge0}\{\min(2k,r-k)-v_2(k!)\}.
\]
The first formula for \(L_r\) is the definition in the model.
The [inverse calculation](HECKE_EQUAL_FOUR.md#how-large-can-the-denominator-be)
gives the equality for \(X\) and the upper bound \(L_r\le D_r\).
Equivalently the least group-basis valuation of \(1/f\) is
\(-2-L_r\).

**Theorem (Fluctuations at the sharp bound).**
Let \(J_r=\mathbf1_{D_r>D_{r-1}}\), with \(D_0=0\). In the
model, uniformly over the allowed remaining digits, the total
variation distance satisfies
\[
     d_{\rm TV}\big(\mathcal L(D_r-L_r),
                       \operatorname{Bernoulli}(J_r/2)\big)=o(1).
                                                                    \tag{5}
\]
The same conclusion holds for the arithmetic distribution
conditional on \(\mathcal C\), with \(\limsup_{Y\to\infty}\)
on the left before taking \(r\to\infty\).
In particular the probability of attaining the sharp maximum is
\(1-J_r/2+o(1)\). With probability tending to one the exponent
is the maximum or half of it, and
\(\log_2\exp X=2+r/3+O(\log(r+2))\) with that probability.
All fixed positive moments of the deficit differ from \(J_r/2\)
by \(o(1)\). In particular its variance is \(J_r/4+o(1)\).
There is no single limiting maximum probability. In the first
\(R\) dimensions its average tends to \(5/6\).

The main issue is cancellation in the parity of partitions into
triples. We give the random exterior-algebra argument in detail.
It uses only the top coefficients of the random polynomial.

## Random partitions into triples

For an \(n\)-dimensional binary space \(V\) take a uniform
\(q\in\bigwedge^3 V\). Define \(\gamma_k(q)\in\bigwedge^{3k}V\)
by summing over unordered partitions of each \(3k\)-set into
triples the products of the corresponding \(q\)-coefficients.
Put \(\gamma_0=1\). This is intrinsic. For a sum of decomposable
trivectors take the coefficient of \(t^k\) in the exterior
product of \(1+tq_i\). Splitting a decomposable term in one
slot does not change it since the new terms share two slots.
Expanding into coordinate triples and cancelling repeated terms
proves the assertion. This also proves functoriality under
projection and
\[
  \iota_x\gamma_k(q)=(\iota_x q)\wedge\gamma_{k-1}(q),
                  \qquad x\in V^* .                             \tag{6}
\]

**Lemma (Random triple partitions).**
For any fixed \(d\ge1\), in dimension \(3k+d\) the probability
that \(\gamma_k=0\) tends to zero. In dimension \(3k\) the
single bit tends to a fair bit.

**Proof.**
Let \(T_{k,d}\) denote the vanishing probability. Expose one
new variable \(v\), writing \(q=q'+v\wedge B\) with
\(B\) an independent uniform bivector on \(V/\langle v\rangle\)
in a chosen splitting. Then
\[
 \gamma_k(q)=\gamma_k(q')+v\wedge B\wedge\gamma_{k-1}(q').
\]
If \(\gamma_{k-1}(q')\ne0\), the map on \(B\) has rank at
least \(\binom{d+2}2\), by taking pairs complementary to one
nonzero coordinate and projecting to its extensions. Hence
\[
 T_{k,d}\le T_{k-1,d+2}+2^{-\binom{d+2}2}
          \le\sum_{j\ge0}2^{-\binom{d+2+2j}2}.                 \tag{7}
\]
This handles large slack. To get a limit of zero at *fixed*
positive slack we prove
\[
                T_{k,d}\le T_{k-1,d+3}+o_k(1).                 \tag{8}
\]

Use the dual \(\phi\in\bigwedge^{d+3}V^*\) of
\(\gamma_{k-1}(q)\) in the volume pairing. On \(\gamma_k=0\),
(6) implies that every contraction of \(\phi\) down to degree
two belongs to
\[
       K=\ker(\bigwedge^2 V^*\longrightarrow V,\ z\mapsto\iota_z q).
\]
Indeed contract \(\phi\) by \(\iota_xq\) and test against all
remaining arguments. We need the following two facts.

* For any fixed \(b\), with probability tending to one, all
  subspaces \(U\subset V^*\) of dimension \(a\le b\) satisfy
  \(\dim K_U\le a\), where \(K_U=K\cap\bigwedge^2 U\).
  The number with equality is bounded in probability. For a
  fixed \(U\) and a fixed \(h\)-space of bivectors in it, the
  \(n-a\) outside coordinates give \(h(n-a)\) independent
  conditions. The number of choices of \(U\) is at most
  \(C_b2^{a(n-a)}\), with boundedly many choices inside it.
  Apply the union bound at \(h=a+1\) and the first moment at
  \(h=a\).
* Under the dimension inequalities through \(b\), no nonzero
  alternating tensor \(\psi\) of degree \(D\ge4\), supported
  on a space of dimension at most \(b\), has all its bivector
  contractions in \(K\). Here support means the smallest
  subspace whose exterior power contains the tensor.

To prove the second fact, work inside the support. Call a
subspace tight when equality holds. Sums and intersections
of tight spaces are tight by the dimension formula, since
\(K_{U\cap W}=K_U\cap K_W\) and \(K_U+K_W\subseteq K_{U+W}\).
In particular \(K_{U+W}=K_U+K_W\). Every nonzero contraction
down to a trivector has tight support. Its single contractions
span a space of dimension exactly the support dimension and
are in \(K\). The support of any contraction of degree at
least three is the sum of those trivector supports, hence is
tight, with its \(K\)-space generated by its bivector contractions.

Choose a nonzero trivector contraction and one of its contracting
arguments \(x\), possible since \(D\ge4\). Inside that trivector
support choose a minimal nonzero tight space \(W\). Thus
\(W\subset U_x=\operatorname{supp}(\iota_x\psi)\) and \(x\)
annihilates \(W\). Choose \(y\) nonzero on \(W\).
Both \(U_y,U_{x+y}\) meet \(W\) trivially by tightness and
minimality, since each lies in the kernel of its argument.
But
\[
  0\ne K_W\subseteq K_{U_x}\subseteq
             \bigwedge^2 U_y+\bigwedge^2 U_{x+y}
\]
by linearity of contraction and the generation just proved.
The last space meets \(\bigwedge^2 W\) trivially. Indeed
antisymmetrise into the tensor square and project the first
slot modulo \(U_y\) and the second modulo \(U_{x+y}\).
Both projections are injective on \(W\), also in characteristic
two. This contradiction proves the fact.


Now take \(v\) uniform nonzero independently of \(q\). In the
one-variable exposure the dual of \(\gamma_{k-1}(q')\) is
\(\iota_v\phi\). If the map on \(B\) has rank greater than \(b\),
the probability of \(\gamma_k=0\) in this case is at most \(2^{-b}\).
Otherwise the span of the degree-two contractions of
\(\iota_v\phi\) has dimension at most \(b\), by transposing
the map. On \(\gamma_k=0\) those bivectors belong to \(K\).
Since \(d+2\ge3\), every trivector contraction then has support
of dimension at most \(b\), necessarily tight on the good
event of the first fact.

Fix a tolerance \(\epsilon>0\). Outside an event of probability
at most \(\epsilon+o(1)\), the sum \(U\) of all tight spaces of
dimension at most \(b\) has dimension bounded by a constant
\(B=B(b,\epsilon)\). Thus every such low-rank \(v\) satisfies
\(\iota_v\phi\in\bigwedge^{d+2}U\). This last condition is linear
in \(v\). If a fraction at least \(\epsilon\) of nonzero vectors
satisfy it, its solution space has bounded codimension
\(c\le\lceil\log_2(1/\epsilon)\rceil+1\).
The rank of \(v\mapsto\iota_v\phi\) is therefore at most
\(c+\binom B{d+2}\). This rank is exactly the dimension of
the support of \(\phi\), since the kernel is the annihilator
of that support. Impose the first fact also up to this
fixed larger bound. The second fact forces \(\phi=0\). Thus
\(\Pr(\gamma_k=0,\phi\ne0)\le2^{-b}+2\epsilon+o(1)\).
Letting \(b\) increase and \(\epsilon\) decrease proves (8).
Iterate (8) any fixed number of times, then use (7) and let
the number increase. This proves positive slack. At slack zero
the single bit is linear in \(B\), nonconstant unless
\(\gamma_{k-1}(q')=0\) at slack two. \(\square\)

## Attaining the bound

**Proof of the fluctuations theorem.**
Put \(A(k)=2k-v_2(k!)=k+s_2(k)\) and
\(b(k)=k+v_2(k!)\), where \(s_2\) counts binary ones.
The candidate at \(k\) is \(\min(A(k),r-b(k))\).
Since \(b\) increases strictly, a strict increase of \(D_r\)
has a unique optimiser and is of size one. It occurs at
\(r=3k\) or \(3k-1\). Indeed if \(r>3k\) the same candidate
worked earlier, and if \(r\le3k-2\), \(k-1\) worked earlier.
In either case \(A(k)>\max_{i<k} A(i)\) at a jump at \(3k\),
and a jump at \(3k-1\) is always followed by one at \(3k\).

Recall the bound in the [geometric-series argument](HECKE_EQUAL_FOUR.md#how-large-can-the-denominator-be).
The contribution to \(d_I\) using exactly \(k\) distinct nonconstant
monomials has valuation at least the sum of their valuations plus
\(v_2(k!)\). For \(k\) terms all of valuation one the contribution
for a fixed set of monomials has valuation **exactly** \(b(k)\),
including repeated multiplicities in the expansion. Thus at a
jump only the full coordinate can attain the bound. There must
be \(k\) terms each of valuation one, each of degree at most
three. At \(3k\) the parity of the surviving contributions is
exactly \(\gamma_k(q)\). At \(3k-1\) it is
\[
           [p\wedge\gamma_{k-1}(q)]_{\rm full}+R(q),
\]
where \(R\) counts modulo two the sets of \(k\) triples covering
the coordinates with one overlap. A singleton cannot occur.
The first term is a nonconstant linear form on the independent
pair bits except when \(\gamma_{k-1}=0\) at slack two. Hence
either jump has maximum probability \(1/2+o(1)\).
The proof is about coefficients of an inverse, distinct from
the zero counts in [Hou's criterion for equality in Ax's bound](https://doi.org/10.4064/aa8405-7-2016).

Away from a jump the latest jump was at \(3k\). Success on
any \(3k\)-subset already attains the bound by specialisation.
Use the lemma at slack one on just \(3k+1\) directions. This
gives success with probability \(1-o(1)\), regardless of the
length of the plateau. The latest such \(k\) goes to infinity.

Finally at a jump, if the preceding dimension was on a plateau
then it already attains \(D_r-1\) with high probability. The only
other case is consecutive jumps at \(3k-1,3k\) since every
\(3k-2\) is a plateau. On the \(3k\) sets of size \(3k-1\) the
vector of tests has linear part \(p\mapsto p\wedge\gamma_{k-1}\).
Its rank is the support dimension of the dual trivector of
\(\gamma_{k-1}\). This tends to infinity in probability. Indeed
if its support has dimension at most \(b\), a random nonzero
vector contracts it to zero with probability at least
\((2^{3k-b}-1)/(2^{3k}-1)\). The unconditional probability of
this is the vanishing probability at slack two by projection.
Thus the chance of failing every test tends to zero, even
with the offsets \(R\). This proves (5). Every exceptional event
used in the argument depends only on the pair and triple bits.
Equation (1) therefore transfers the bounds to the stated iterated
arithmetic limit without assuming any law for the higher digits.
For the moments, take \(3\le a\le D_r\) and the last jump of
the form \(3k\le r-a+2\). Its value is at least \(D_r-a+1\),
since at most one unpaired jump precedes that cutoff and each
subsequent step adds at most one. If there is no such jump,
\(D_r<a\). Thus a deficit at least \(a\) forces \(\gamma_k=0\)
with slack at least \(a-2\). By (7) its probability is at most
\(\sum_{j\ge0}2^{-\binom{a+2j}2}\), also in upper limit in
the arithmetic family. This summable tail with arbitrary fixed
polynomial weights proves convergence of the moments.

Finally \(\sum_{r\le R}J_r=D_R=R/3+O(\log(R+2))\), proving the
averaged assertion. \(\square\)

For exact finite maximum probabilities at jumps,
at \(3k\) it is \((1-T_{k-1,2})/2\), by exposure. At \(3k-1\)
it is \((1-T_{k-1,2})/2+\Pr(\gamma_{k-1}=0,R=1)\), with \(q\)
in dimension \(3k-1\). For arbitrary fixed dimension the inverse
test uses all relevant digits, and the maximum event on a plateau
need not be inferred just from the success of one smaller face.

## Scope and replay

Use Python 3 from the repository root.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_equal_four_law.py

The checker tests the two tables, inverse denominators at small
jumps and the exterior identities in the proof. Its random tensors
are finite tests of algebra, not samples of arithmetic fields.
The probability statements use the internal weighted pairing
theorems. Neither the finite tests nor positivity in the original
construction prove conditional uniformity by themselves.

The order of limits matters. No error uniform in \(r\) is supplied
by the fixed-list prime estimates. Unlabelled fields with arbitrary
overlapping supports, one-prime directions without enough active
positions, and a simultaneous growth rate \(r=r(Y)\) are outside
the distribution statement.
