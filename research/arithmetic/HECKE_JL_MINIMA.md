# Minimum Jacquet–Langlands isogenies at two

The polarisation inherited from the modular Jacobian has degree valuation
622 on the binary packet at 431. The minimum in the same direction is
**578**. Even the elementary divisors can change between two isogenies
of minimum valuation.

## The six directions

Use the [integral transfer theorem](HECKE_INTEGRAL_JL.md#transfer-with-one-ramified-prime-held-fixed)
and its notation for the binary system of \(X^3-X-8\). Write \(O\) for the
simultaneous-new optimal quotient of \(J_0(1077931)\) at 41 and 61,
\(D=O^\vee\) for its dual embedded in the modular Jacobian and \(H\)
for the Shimura Jacobian of discriminant 2501 and level 431. Use the
Steinberg normalisation of the two new marks. Throughout,
\(\mu(X,Y)\) minimises the **contribution of this maximal ideal**
to \(v_2(\deg f)\) over rational Hecke-equivariant isogenies
\(f:X\to Y\). This is an integral lattice question. There need not be
a rational abelian subvariety cut out by this binary idempotent.

**Theorem (Minimum degrees on the 431 packet).**
The directed minima, with source down the left, are
\[
\begin{array}{c|rrr}
 &O&D&H\\\hline
 O&0&544&302\\
 D&578&0&798\\
 H&798&302&0
\end{array}
\]
The following are elementary divisors of **one** minimum kernel per
arrow. Entry \(a_i\) in the list, starting at \(i=1\), means
\(2a_i\) copies of \(\mathbb Z/2^i\) in the geometric kernel. The last
two columns count copies of the residual two-dimensional representation
in the Hecke top and the maximal-ideal torsion of that kernel.

| Map | Coefficient multiplicities \(a_i\) | Top | Torsion |
|---|---|---:|---:|
| \(O\to H\) | 10, 12, 8, 8, 5, 1, 3, 0, 1 | 6 | 10 |
| \(H\to D\) | 10, 12, 8, 8, 5, 1, 3, 0, 1 | 10 | 6 |
| \(O\to D\) | 30, 4, 42, 2, 10, 6, 2 | 16 | 16 |
| \(H\to O\) | 14, 38, 24, 27, 12, 2, 3, 2, 1, 0, 1 | 2 | 8 |
| \(D\to H\) | 14, 38, 24, 27, 12, 2, 3, 2, 1, 0, 1 | 8 | 2 |
| \(D\to O\) | 22, 20, 28, 1, 2, 13, 1, 4, 0, 0, 0, 1 | 2 | 2 |

A second minimum \(O\to H\) has list \(10,12,8,9,3,2,3,0,1\).
The sums \(\sum i a_i\) agree, but even the abstract groups differ.
None of the six off-diagonal minima is a scalar similitude for the
natural polarisations.

Here is a finite presentation including extensions of Hecke and Galois
modules. Let \(E\) be the rank-288 new order and \(\rho\) its two-dimensional
marked Galois representation. For an arrow \(XY\) take the corresponding
matrices \(F,T_l^Y\) from the [certificate below](#replay).
On columns put
\[
 C_{XY}=(\mathbb Z/2^{17})^{288}/\operatorname{im} F,\qquad
 T_l[v]=[T_l^Yv],\qquad
 K_{XY}=\rho\otimes_E C_{XY}.                                      \tag{1}
\]
Thus a Galois matrix acts on two copies of the displayed finite quotient
by its four entries in \(E\). This also specifies the action without
a choice of frame. For example, at a good odd prime its trace acts by
the Hecke operator and its determinant by the cyclotomic character.
The listed operators generate \(E\). In (1) the representation is the
one from integral transfer, not an arbitrary extension of the residual
constituents. Dual arrows \(Y^\vee\to X^\vee\) can be taken to have
Cartier dual kernels.

### Reduction to one determinant

We give the general argument first. Allow any even number \(s\) of
split scalar primes in place of 41 and 61, all transferred, with the
base hypotheses of integral transfer. Write \(W=W(k)\), \(f_0=[k:\mathbb F_2]\),
\(B=E[1/2]\) and \(n=\operatorname{rank}_W E\). All constituents in this
packet are new also at the fixed prime by inertia. Thus \(B\) is a product
of fields. The three covariant Tate lattices are \(\rho\otimes_E M_X\).
Each \(M_X\) becomes free of rank one over \(B\). Integral matrix units
from the residual basis of four Galois elements identify the full
Hecke and Galois map space with
\[
 \operatorname{Hom}_E(M_X,M_Y)=(M_Y:M_X)
       =\{a\in B:aM_X\subset M_Y\}=:L.
\]
We have chosen generic trivialisations here. The kernel on geometric
two-power torsion is the Tate cokernel, by applying the rational
inverse to the target lattice. Therefore the minimum is
\[
 \mu(X,Y)=2f_0\min_{a\in L\cap B^\times}\ell_W(M_Y/aM_X).             \tag{2}
\]
The factor two comes from the two matrix units. The finite calculation
below proves the numbers in the theorem. The following argument explains
why the minimum has the stated rational meaning.

### Rational realisation

Fix a rational Hecke-equivariant isogeny between the two varieties
up to a denominator, using the [rational correspondence and the old
translates](HECKE_INTEGRAL_JL.md#proof-orders-and-character-groups).
For the dual one can use the restriction of the modular polarisation
and its rational inverse. Away from the transferred primes, identify
adjoint actions using Fricke where necessary. On the chosen summand the
ratio of any requested local map to this reference is a scalar in
\(B^\times\). On every other two-adic summand prescribe the ratio one,
first choosing the reference integral. The global rational Hecke
algebra is dense in its scalar extension to \(\mathbb Q_2\), by
approximating coordinates in a rational basis. The simultaneous
approximant can be taken invertible, and its composite integral on
the full Tate lattice.

If two maps \(F,F'\) differ by a map into \(2^{a+1}M_Y\), where
\(2^a\) kills the cokernel of \(F\), then
\(F'=F(1+2U)\) with \(U\) integral. Their images coincide. Thus the
approximation preserves the entire local cokernel. It also preserves
the kernel subgroup on torsion, by writing \(F'=(1+2V)F\) instead.
To clear denominators of the rational morphism, write it as
\(g/(2^b m)\) with \(m\) odd. Integrality means \(g\) kills all
\(2^b\)-torsion. In characteristic zero this holds on the finite
group scheme, so \(g\) factors over \(\mathbb Q\) through
\([2^b]\) on the source. Multiplication by \(m\) now gives a genuine
isogeny without changing the two-primary kernel. Arbitrarily accurate
approximation and exact kernel realisation are what is needed here.
An arbitrary exact two-adic scalar need not itself be rational.

More generally, on the full varieties the global minimum is the sum
of the local minima taken **in the completed rational Hecke-equivariant
Hom space**. This space decomposes by the Hecke idempotents. Simultaneous
approximation in a rational basis and the same division argument apply.
On the 431 summand the scalar argument above already exhausts the
integral Galois maps. No other maximal ideals have been included in
the numerical table. For example one can attain 578 on the indicated
packet while preserving the original polarisation kernel at every
other maximal ideal. The total degree valuation then drops by 44.

### Polarisation test

The [polarisation calculation](HECKE_INTEGRAL_JL.md#the-two-pairings)
gives \(p_D=622\), the local valuation of the restricted polarisation
\(D\to O\). Use its inverse times an integer clearing it for the dual
polarisation on \(O\), and the principal one on \(H\). Thus
\(p_O\equiv-622\bmod576\), \(p_H=0\). The rank here is the **Tate**
rank. A scalar similitude must satisfy
\[
  2\mu(X,Y)+p_Y-p_X\equiv0\pmod{576}.
\]
The left sides for \(OH,OD,HO,DO\) are respectively \(74,28,398,488\)
modulo 576. Duality gives the other two. This obstruction also holds
for rational scalar multipliers. It does not exclude Hecke-valued
pullbacks. For the actual adjoints, identify \(M_D=M_O^\vee\) with
the evaluation pairing and use the unimodular monodromy Gram matrix
\(G_H\) on \(M_H\). The dual matrices of \(OH\) and \(HO\) are
\(F^tG_H\) and \(G_H^{-1}F^t\) respectively, up to the common sign
convention on the alternating pairing. Pullback from \(H\) is given
by \(F^tG_HF\) on coefficients. These assertions follow by factoring
off the determinant pairing of \(\rho\).

## The degree for any number of scalar primes

**Theorem (Valuation formula and growth).**
Keep the hypotheses of (2). Let \(\widetilde E=\prod_i R_i\) be the
normalisation with ramification indices \(e_i\), residue degrees
\(f_i\) over \(W\) and uniformiser valuations \(v_i\). Put
\(d_i=\min_{a\in L}v_i(a_i)\), and let \(c_X\) be the valuation of
the determinant of a basis of \(M_X\) in a common rational basis.
Set
\[
 b=c_X-c_Y+\sum_i f_i d_i,\qquad
 g_t=\min_{a\in L/2^t L}\sum_i f_i
        \min\{v_i(a_i)-d_i,t e_i\}.
\]
Use any lift and take \(v_i(0)=\infty\). Then \(b\ge0\), and for
each integer \(t\ge1\)
\[
 b+g_t\ \le\ \frac{\mu(X,Y)}{2 f_0}\
       \le\ b+g_t+\min\{n,g_t/t\}.                                 \tag{3}
\]
In particular \(t=s\) gives a finite arithmetic asymptotic with
relative error at most \(1/s\) for \(s>0\). A strict upper error
below one gives the exact answer by integrality. The simpler
bounds \(b\le\mu/(2f_0)\le b+n\) need no enumeration.

For the 431 family let
\(t_O=2,\ t_H=2^{s+1},\ t_D=2\cdot3^s\). For all distinct objects,
\[
 \frac{\mu(X,Y)}{2}\ \ge\ 2^s
 \max\left\{t_Y-t_X,\ \left\lceil
            \frac{t_X-t_Y}{3+3s}\right\rceil\right\}.               \tag{4}
\]
Thus the degree valuation grows at least as fast as \(4^s/s\)
in both directions between \(O,H\), and \(6^s/s\) in all directions
involving \(D\). The denominators \(s\) can be removed in the
directions of increasing top. These bounds concern the valuation,
so the resulting bounds on the degree itself are doubly exponential.
They hold for every choice of the split primes. The arithmetic
quantity in (3) can depend on the primes. We have no matching upper
bound in terms of \(s\) alone.

### Proof of the valuation formula

The determinant of multiplication by \(a\) on \(B\) is its norm,
so the length in (2) is \(c_X-c_Y+\sum f_i v_i(a_i)\).
The simultaneous sum of the separate minima need not be attainable
over the residue field. To see \(b\ge0\), write the integral matrix
of the map in variables for a \(W\)-basis of \(L\). Divide each
coordinate linear form in \(R_i\) by a uniformiser to power \(d_i\).
Its norm polynomial is primitive. Indeed over a sufficiently large
unramified extension of \(W\) the reductions of all conjugates of
this linear form can simultaneously be made nonzero by avoiding
finitely many proper hyperplanes. The determinant polynomial is a
unit times \(2^b\) times the product of those primitive polynomials,
and is integral. This proves the assertion.

Take a representative of a minimising residue class for \(g_t\)
and add \(2^t\) times a Haar random vector in \(L\). Only branches
at their cap can change the sum. In any one branch condition on
all coefficients except one with valuation \(d_i\). The probability
of at least \(j\) extra uniformiser powers is at most
\(|k|^{-\lceil j/e_i\rceil}\), by the one remaining scalar congruence
over \(W\). The expected excess on that branch is at most
\(f_i e_i/(|k|-1)\), including its weight. These bounds add without
independence. The sum of \(f_i e_i\) on the capped branches is
at most both \(n\) and \(g_t/t\). A generic lift avoids all zero
coordinates with probability one. This proves (3). Taking a random
element of all of \(L\) gives the simpler bound.

### Proof of the uniform lower bound

By [sign freeness](HECKE_INTEGRAL_JL.md#simultaneous-signs) both
coefficient lattices are free over \(W[C_2^s]\). A matrix over this
group ring has determinant valuation over \(W\) equal to the sum
of the determinant valuations at the \(2^s\) signs, by rational
diagonalisation. The sign specialisations are integral and keep
exactly the same tops since all signs coincide in the residue field.
On each sign let \(R\) denote the specialised order. Its maximal
ideal has at most \(1+3+3s\) generators. Indeed the [all-old
quotient](HECKE_SCALAR_RAISES.md#the-all-old-injection) is generated
over the base by the marks, which are now fixed. Its image after
specialisation is a quotient of the base of embedding dimension
three modulo two. To lift back add the three entries of each
traceless inertia difference, and include 2.

For an inclusion of length \(l\) the target top exceeds the source
top by at most \(l\). In the other direction filter the cokernel
by simple factors. A submodule of colength one in a module with
\(t\) generators needs at most \(t-1+\dim_k\mathfrak m_R/\mathfrak m_R^2\)
generators, by adapting one generator to the residue quotient.
Hence the source top exceeds the target top by at most \((3+3s)l\).
Apply both inequalities at every sign. This proves (4). Infinitely
many choices for each even \(s\) are supplied by complete splitting
in the fixed residual field.

### A check using inertia

For the forward directions the constant term in (3) also has a
description without normalising a Hom lattice. Let \(J=\prod I_q\)
be the product of the inertia entry ideals, viewed on the new order.
In the coordinates of the restricted polarisation \(M_D=JM_O\).
For \(O\to D\), the projection of the Hom lattice to \(R_i\) generates
exactly \(JR_i\). Multiplication by \(J\) supplies one inclusion
and extending the lattice containment to \(R_i\) gives the other.
Consequently
\[
 b_{OD}=\sum_i f_i v_i(J)-\sum_q\ell_W\Phi_q,\qquad
 b_{OD}=2 b_{OH}.
\]
Here the first formula uses the [component length
identity](HECKE_INTEGRAL_JL.md#component-groups-and-the-modular-polarisation-length).
For the second, the minimum valuation on each branch adds under
composition \(O\to H\to D\). To see equality, any two vectors of
\(C_q=\operatorname{coker}[P_q\ M_q]\) pair into \(I_q\) by the
symmetric matrix \(\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)P_q\).
The pair kills the defining columns since \(P_q^2=P_q M_q=0\).
Its entries generate \(I_q\). Tensor these pairings over the primes.
Insertion of a tensor gives a map \(M_O\to M_H\), and pairing with
a tensor gives \(M_H\to JM_O\). The composites generate the
branch minimum ideal, proving additivity. The two summands have
equal \(b\) by duality, since the determinant polynomials are
identified by transposition and invertible basis changes. Numerically
\(b_{OD}=264\) and the component sum is 311, so the weighted inertia
sum is 575. The actual forward minima have \(544<302+302\).
A factorisation through \(H\) costs extra even though the separate
branch bounds add.

## Proof of the numerical minima

### Two integral inputs

We compute the two coefficient lattices independently at the level
of definite divisors. Their identification with Tate modules uses
[the character quotient at 431](HECKE_INTEGRAL_JL.md#proof-orders-and-character-groups).
For \(O\) take functions on the 93312 classes with two flags in
definite discriminant 431. Functions give the transpose of the
divisor action. Duality and Fricke identify this with the full
coefficient lattice before taking the quotient. More explicitly,
the dual of the degree-zero group is functions modulo constants,
constants disappear upon localisation, and the full polarisation
identifies the adjoint action with the original after Fricke.
Use the quotient by the **images** of both \(U_q^2-1\).
The [rank calculation](HECKE_INTEGRAL_JL.md#the-rank-calculation)
gives the saturated joint image rank 200 in the rank-488 block.
Take transposes for \(D\).

For \(H\) use the definite algebra of discriminant \(d=1077931\)
and maximal level. Write \(i^2=-11,\ j^2=-d,\ ij=-ji\).
The symbol is ramified at all three odd divisors of \(d\) since
their residues modulo 11 are \(8,6,2\), all nonsquares. At 2 the
odd unit symbol is split, and reciprocity gives splitting at 11.
In the basis
\[
 1,\quad R=(1+i)/2,\quad j,\quad U=(11+5i+11j+ij)/22
\]
direct multiplication gives an order with trace Gram determinant
of absolute value \(d^2\), hence maximal. The mass
\(40\cdot60\cdot430/12=86000\) counts classes since all weights are
one, as in [the two pairings](HECKE_INTEGRAL_JL.md#the-two-pairings).
We find that many distinct classes by closing under 3-neighbours.
Thus completeness does not require an assumed mixing time.

Here are details of the class test in the
[definite enumerator](hecke-slice-profiles/replay/jl_definite.cpp).
Store the Gram matrix of twice the norm divided by the ideal norm,
and right actions of \(R,j\). Floating point operations only choose
unimodular changes of basis. For every shortest vector \(x\) of an
ideal \(I\) form the integral right ideal
\(\bar x I/\operatorname{nrd}(I)\). Left scaling of \(I,x\)
cancels, and equality of any such ideals implies equivalence.
The least row Hermite form therefore determines the class. The
coordinate search is exhaustive by
\(x_i^2\le G_{00}(G^{-1})_{ii}\) and \(\det G=d^2\).
Inner products of \(x,xi,xj,xij\) with the basis recover the
four coordinates by orthogonality.

At an unramified prime \(l\) the module \(I/lI\) is the regular
matrix module. Find a rank-two right multiplication image, a plane
of matrices with a common row space of dimension one. Each line in
this plane generates a distinct minimal right ideal, since its column
space determines that ideal. Use \(1,R,j,Rj\) as algebra basis
except at 11 where \(1,R,U,RU\) works. At the two discriminant
primes take the image of right multiplication by \(j\), the radical,
giving the unique neighbour. This is the ramified uniformiser
operator with the Steinberg root convention. For a lifted basis
change \(A\) divide the transformed Gram matrix by \(l\) and
conjugate the two action matrices. The resulting matrices use the
same function convention as on the modular side. On this set the
dot product identifies functions and divisors.

On functions the successive binary nullities of \(T_3+1\) are
\[
 192,340,420,480,512,536,552,552\qquad\text{and}\qquad
 96,192,236,272,280,288,288.
\]
The second summand already has the required rank by rational
transfer. For the first take the \(T_5+1\) primary part as well.
The complementary image is obtained by powering \(T_5-1\) to
\(2^{15}\), enough to kill its nilpotent part modulo \(2^{30}\)
since \(552\cdot30<2^{15}\).
The [lifting code](hecke-slice-profiles/replay/jl_lift.cpp)
solves \(AX=XH_0\) for \(A=T_3+1\) with fixed pivot rows of \(X\).
The linearisation on each successive bit is triangular in columns
after adapting to the binary kernel filtration. The induced \(A\)
is invertible on the complement, so the solution is unique.
The checker verifies the final restrictions on **every row** at
30 bits for the primes
\[
 3,5,2,7,41,61,13,17,23,11,19,29,31,37,43.
\]
The independent monomials evaluated on the two generators of
\(M_O\) give a \(W\)-basis of \(E\) by the unit minor and rank
288. Thus linear combinations and their multiplication are
available without computing the large coefficient fields.

### Computing all maps

For a coefficient lattice \(M\) put \(B_M(v)=(a_j v)_j\) in
columns for that monomial basis. Use a vector \(v\) cyclic over
the fraction field. The binary Smith algorithm verifies the
following values for the fixed test vectors of the checker.

| \(M\) | \(v_2\det B_M(v)\) | largest Smith exponent \(k_M\) |
|---|---:|---:|
| \(O\) | 75 | 6 |
| \(H\) | 219 | 8 |
| \(D\) | 380 | 13 |

In the direction \(M\to N\), a map is determined by \(w=Fv\)
and satisfies \(FB_M(v)=B_N(w)\). Let \(P=2^{k_M} B_M(v)^{-1}\).
For each top generator \(m_i\), use \(Pm_i\) as coefficients in
the monomial basis, acting on \(N\) by a matrix \(Z_i\).
The map is integral exactly when
\[
              Z_i w\equiv0\pmod{2^{k_M}} \quad\text{for all }i.
\]
Indeed the generic map is automatically \(E\)-linear and these
vectors generate the source by Nakayama. The routine **colon**
solves this full system one binary layer at a time, returning a
basis \(K\) of the allowed values of \(w\). At each step lift a
basis of the binary kernel and double the complementary columns.
This is the whole inverse image. Write \(w=Ky\). The Smith
inverse is checked by \(PB_M(v)=2^{k_M}I\bmod 2^{30}\), hence
is known to at least \(30-k_M\) bits, enough for the entire
congruence system. For the proposed minimisers the direct test
\(FB_M(v)=B_N(Ky)\bmod 2^{30}\) gives the actual map to at
least 17 bits. All nontrivial exponents are at most 12.
The output target and map at 17 bits therefore suffice for (1).

### Excluding smaller determinants

In (2) choose the above vectors to trivialise source and target.
If \(c_M=v_2\det B_M(v)\) and similarly for \(N\), the length is
\[
 c_N-c_M+\sum f_i v_i\big((B_N(v_N)^{-1}Ky)_i\big).                 \tag{5}
\]
To evaluate the minima in (5) we compute the normalisation by
the radical idealiser chain. For context see [Nebe, §2](https://arxiv.org/pdf/math/0310191).
No symmetry hypothesis on the order is needed here. If \(S\)
is the current order with radical \(J_S\), replace it by
\((J_S:J_S)\). This lies in \(\tfrac12 J_S\) since \(2\in J_S\).
If \(S\) is not normal, take the least \(a>0\) such that
\(J_S^a\widetilde E\subset S\). It exists since a power of \(J_S\)
lies in \(2S\). The inclusion is then into \(J_S\) by contraction
of the radical under an integral extension. So
\(J_S^{a-1}\widetilde E\) supplies a new multiplier. This proves
the stopping test.

Modulo two the radical is the kernel of a sufficiently high Frobenius
power. In coordinates adapted to this kernel, a candidate \(b/2\)
with \(b\in J_S\) must send the radical basis into \(J_S\).
Test the products of \(b\) with that basis modulo two in the
radical coordinates and modulo four in the complementary ones.
The doubled complementary generators of \(J_S\) impose no
further condition. The successive index logarithms are
\[
 27,108,198,244,255,23,30,22,10,11,14.
\]
Each step loses at most two bits of the multiplication table, leaving
eight. The coordinate map from \(E\) into the normalisation uses
only integral operations. The Frobenius-fixed subspace modulo two
splits the algebra into 60 factors. Lift its primitive idempotents
by three applications of \(x\mapsto3x^2-2x^3\). On each factor the
successive radical powers modulo two give \(e_i\) layers of
dimension \(f_i\). A radical element of multiplication rank
\((e_i-1)f_i\) is a uniformiser when \(e_i>1\).
Choose coordinates adapted to its successive images. After each
\(e_i\) digits one divides by two, so no high-precision approximation
to a uniformiser is required. After clearing and cancelling common
powers of two in \(B_N(v_N)^{-1}K\) the code verifies that at least
eight bits are available and that each digit requested lies within
them.

On each branch take the first nonzero residue map on **all**
columns of \(y\). Each branch which vanishes for a particular
\(y\) costs at least its residue degree above the separate minima.
Enumerate just the joint binary image of these first maps. If a
profile could still improve on the witness, write its exact inverse
image as \(y_0+J'\mathbb Z_2^{288}\) by lifting the binary kernel
and doubling complementary columns. The next digits on the
vanishing branches are now affine binary maps in the free
parameters. Enumerate their joint image too. The table gives
the entire lower-bound calculation in coefficient lengths.

| Direction | Separate minima \(b\) | First rank | Least first excess | Profiles still below witness | Next ranks on those profiles | Least further excess | Witness |
|---|---:|---:|---:|---:|---|---:|---:|
| \(OH\) | 132 | 4 | 18 | 1 | 11 | 1 | 151 |
| \(OD\) | 264 | 9 | 6 | 2 | 1, 2 | 2 | 272 |
| \(HO\) | 396 | 16 | 2 | 4 | 0, 0, 0, 0 | 2 | 399 |
| \(DO\) | 288 | 8 | 1 | 0 | — | — | 289 |

In the third row the four cheapest profiles all cost at least
\(396+2+2=400\). The optimum instead uses a first excess of
three. Duality supplies the other arrows. To obtain the last two
columns of the kernel table, take the target modulo the image and
all shifted operators, and intersect the binary kernel of the map
with the common kernel of the source shifts. For the second
calculation use \(C_{XY}[2]\simeq\ker(F\bmod 2)\).
This completes the proof.

## Replay

From the [replay directory](hecke-slice-profiles/replay) run

~~~sh
python3 check_jl_minima.py
~~~

An optional empty directory argument retains the matrices. For
example, OH.npz contains the column map, the operator indices, the
target operators in that order and the full coefficient Smith list
including units. OH2.npz is the alternative adding coordinate 244
to the first witness. The sparse supports are in the checker.
The [preparation step](hecke-slice-profiles/replay/jl_prepare.py)
reuses the [flag construction](hecke-slice-profiles/replay/check_integral_jl.py)
and [binary elimination](hecke-slice-profiles/replay/integral_jl.cpp).
The [matrix product](hecke-slice-profiles/replay/jl_mul.cpp) uses
unsigned arithmetic modulo \(2^{32}\). The [main checker](hecke-slice-profiles/replay/check_jl_minima.py)
does the precision checks, normalisation, simultaneous minimum test
and kernel computation. Internal replay used little-endian Linux,
Sage 10.9, GCC 13.3 with M4RI and OpenMP, Python 3 and NumPy 1.26.4.
It does not independently verify integral transfer or compute the
other residual packets.
