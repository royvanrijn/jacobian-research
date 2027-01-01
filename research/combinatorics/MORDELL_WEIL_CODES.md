# Reed–Muller codes in the Mordell–Weil lattice of the odd twists

At four primes the eight generators have the extended Hamming code
as their halving code. They generate a sublattice of **index 32**.
There is one more factor of two beyond the sixteen half-sum cosets.
It comes from a signed sum of all eight generators divided by four.

At five primes even allowing arbitrary odd coefficients in place of
those signs need not give an eighth. We give an exact test for each
level, including a ten-bit obstruction at five primes. It can change
with the curve while the complete matrices of first pairings stay
fixed. Its row sums are determined by the even twists. On one
five-prime pool both indices, \(2^{16}\) and \(2^{17}\), occur.

## The construction and the octic field

Let \(A/\mathbb Q\) be an elliptic curve, \(V=A[2]\) of image \(S_3\),
and let \(p_1,\ldots,p_m\), \(m\ge1\), be distinct good transposition
primes, all \(1\bmod4\). Write
\[
 A_T=A^{(\prod_{i\in T}p_i)},\quad B=A_{\{1\}},\quad
 K_m=\mathbb Q(\sqrt{p_1p_i}:2\le i\le m),\quad
 n=m-1,\qquad N=2^n .
\]
We use the following hypotheses of the complete-matrix construction.

* The base two-Selmer group is zero. At places outside the pool
  the twists have the same binary Kummer conditions. Where
  \(K_m/\mathbb Q\) is locally nontrivial outside the pool, assume
  restriction detects local Kummer membership for \(B\).
* On each support the marked two-Selmer space has basis
  \(a_i,\ i\in T\), the singleton classes in \(H^1(\mathbb Q,V)\).
  Each is ramified at its own prime, locally zero at the other
  vertices. The first Cassels–Tate matrix in this basis has zeros
  down the diagonal and ones everywhere else. Only the odd
  supports are needed for the lattice calculation.

In particular this is the [431 rank dichotomy](../arithmetic/HECKE_RANK_DICHOTOMY.md#statements)
on its selected infinite list, with \(A=E^{(d)}\). At two and
the primes of \(d\) every vertex is locally square, and at 431
the even products are square. At 431 a nonsquare unit twist
preserves the binary condition by odd multiplicative valuation.
The same hypotheses include the [height construction](../arithmetic/HECKE_PFAFFIANS_HEIGHT.md#1-the-moving-form)
on a pool with zero changes on every support and all pair bits one,
and the [431 construction](ARITHMETIC_INTERLACE.md#one-matrix-for-the-whole-family)
with \(A=[1,-1,1,-9,-8]^{(-q)}\) under the same conditions. The
height construction uses vertices in one progression modulo the
squarefree bad part, \(1\bmod840\), and square at any further
fixed switch where needed. Thus the even products split there and
at infinity. The 431 case splits at 431. At a three-cycle prime the
residual local cohomology vanishes. At good unramified places, including
two, use the norm and formal trace argument of
[Theorem 5](ARITHMETIC_INTERLACE.md#passing-to-the-field-of-even-products).
In detail the unramified quadratic norm is onto on the finite reduction
group by surjectivity of Frobenius minus one over the algebraic closure
and counting, and on the formal group by the surjective residue traces.
Local duality gives injective restriction on the Weil–Châtelet group.
The [signed local comparisons](THETA_THREE_CYCLES.md#the-local-conditions)
and [height comparisons](../arithmetic/HECKE_PFAFFIANS_HEIGHT.md#local-comparison)
give the binary conditions. Checking offsets on even supports alone,
as in the numerical octic example for the rank-zero curve, would
leave a hypothesis here unchecked.

For odd \(T\) take a generator \(P_T\) on \(A_T(\mathbb Q)\) and
transport it to \(B(K_m)\), using compatible square roots. Here \(P_T\) denotes a
point, where the rank dichotomy used that symbol for a product of primes. The sign
of each generator is free. To deduce rank one we use the project's
[accepted Selmer converse, Theorem 1.1 at two](../arithmetic/sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3).
It may be replaced throughout by the rank-one hypothesis on these twists.

Identify the odd supports with
\[
 \mathcal O=\{x\in\mathbb F_2^m:\ \textstyle\sum_i x_i=1\}
\]
by their incidence vectors. Use \(x_2,\ldots,x_m\) as free bits, and
write \(P(a)=\sum_T a_T P_T\) for integral coefficients. Here
\(\mathrm{RM}(r,n)\) means evaluations of binary polynomials of degree
at most \(r\), with zero code for \(r<0\). Put
\[
 M=B(K_m),\quad L=\sum_{T\in\mathcal O}\mathbb Z P_T,\quad
 C_k=\{\bar a:\ a\in\mathbb Z^N,\ P(a)\in 2^k M\},\qquad k\ge1 .
\]
Thus a word in \(C_k\) has **some** integral lift divisible at level
\(k\). For the literal test use \(a_T=0,1\) themselves. These tests
coincide for \(k=1\).

**Theorem 1 (Halves and the four-prime lattice).**
The group \(M\) is free of rank \(N\) and
\[
 C_1=\{c:\ \textstyle\sum_T c_T x(T)=0\}
     =\mathrm{RM}(m-3,m-1),\qquad C_2=\mathrm{RM}(m-4,m-1).
                                                               \tag{1}
\]
At \(m=4\), \(C_1\) consists of the empty set, the fourteen affine
planes and the whole cube, with weight enumerator \(1+14z^4+z^8\).
For instance \(\{1,2,3,123\}\) gives a half. After suitable sign
choices one has exactly
\[
 M = L+\sum_{c\in C_1}\mathbb Z\,P(c)/2+\mathbb Z\,P(\mathbf1)/4,
 \quad M/L\simeq C_4^{\rm cyc}\oplus(C_2^{\rm cyc})^3,\quad
 \operatorname{Reg}(M)=2^{-10}\prod_{T\in\mathcal O}\widehat h(P_T),
                                                               \tag{2}
\]
where \(C_d^{\rm cyc}=\mathbb Z/d\mathbb Z\). Use the absolute height
pairing with diagonal \(\widehat h\) throughout. The only possible
nonempty literal quarter is the whole cube. Exactly sixteen of the
256 sign patterns admit it. No nonempty binary sum admits an eighth.

### The rational marks and the fixed space

The matrix on an odd support has radical the line of all ones.
This is the image of four-Selmer. Every subsequent alternating
pairing on this line vanishes, so the line survives indefinitely by
the [lifting rule](../arithmetic/HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group).
There is no rational two-torsion. The finite-level Selmer groups
therefore identify with the subgroups killed by the corresponding
powers of two in full primary Selmer. Its corank is one since it
is cofinitely generated and this stable image has dimension one.
The converse applies to each rational elliptic curve with these full
Kummer conditions. A primitive generator has nonzero binary Kummer
class and lifts at all levels, hence
\[
                         \delta_2(P_T)=\sum_{i\in T}a_i             \tag{3}
\]
on its rational twist.

The independent even products give degree \(N\). The characters of
\(\Gamma=\operatorname{Gal}(K_m/\mathbb Q)\) are indexed here by
\(T\triangle\{1\}\). The corresponding integral eigengroup is exactly
the image of \(A_T(\mathbb Q)\) by twist descent. Summing the signed
trace operators gives \(N\) times the identity, so \(NM\subseteq L\).
The residual image over \(K_m\) still contains a three-cycle. There
is no two-torsion. To exclude odd torsion on any odd rational twist,
take \(i\in T\). Over the ramified quadratic extension at \(p_i\)
use the good curve \(A\). An anti-invariant point reduces to a point
killed by two. An odd torsion point would thus be in the formal
group, which is torsion-free here. Indeed the formal logarithm is
injective for normalized \(p_i\)-valuation greater than \(1/(p_i-1)\):
in the integral invariant differential the integrated term of degree
\(d\ge2\) has valuation at least \(d v-v_{p_i}(d)>v\) at valuation
\(v\) in that range. Here \(v\ge1/2\) and \(p_i\ge5\).
Signed traces now exclude odd torsion upstairs as well. This proves
the rank and freeness statements.

Restriction on \(H^1(\mathbb Q,V)\) identifies it with
\(H^1(K_m,V)^\Gamma\) since \(V^{G_{K_m}}=0\).
The Kummer map embeds \((M/2M)^\Gamma\) in this space. Any descended
class from it satisfies the base conditions away from the pool.
Subtract singleton classes to kill inertia at the pool primes.
Indeed at a good odd transposition prime the inertia value is in
the one-dimensional Frobenius fixed space of \(V\), and the singleton
uses its nonzero value. This leaves a base Selmer class, hence zero.
Conversely all \(m\) independent classes occur by (3) on the singletons.
In particular
\[
                  (M/2M)^\Gamma=\langle \bar P_{\{i\}}:1\le i\le m\rangle .
                                                               \tag{4}
\]
Naturality and (3) give the first kernel in (1). The checks \(x_i\)
span all affine functions since their sum is one. The orthogonal
of \(\mathrm{RM}(s,n)\) is \(\mathrm{RM}(n-s-1,n)\) for \(0\le s\le n\):
products of degree below \(n\) sum to zero and the squarefree
monomial counts give complementary dimensions. For \(s\ge n\)
the checks span everything.

### The higher bound and its first equality

For \(i\ge2\) let \(g_i\) flip \(\sqrt{p_1p_i}\) only. Then
\((1-g_i)P(a)=2P(x_i a)\). Applying products of these operators
to a level \(k\) lift shows that multiplication of its parity word
by any monomial of degree at most \(k-1\) lands in \(C_1\).
Consequently
\[
                        C_k\subseteq \mathrm{RM}(n-k-1,n).        \tag{5}
\]
This also proves \(2^h M\subseteq L\) for \(h=\max(0,n-1)\).
Otherwise clearing the minimal power of two in a denominator
would give a nonzero word beyond (5).

For \(c\in\mathrm{RM}(n-3,n)\) take \(Q=P(c)/2\).
Every \((1-g_i)Q=P(x_i c)\) is in \(2M\), so (4) supplies an
integral \(b\) supported on singletons with \(Q-P(b)\in2M\).
This gives a quarter of \(P(c-2b)\) and proves (1).

At \(m=4\) this argument applied to \(\mathbf1\) changes signs on
some singletons. Any further sign changes on a word \(b\) preserve
the quarter exactly when \(P(b)\) admits a half, giving the count.
The exponent bound is four. The half layer has dimension four and
the quarter layer one, which proves (2) by subtracting the quarter
when the numerator is odd, then using the half layer. In the chosen
orientation an integral basis is given by the evaluations of
\(1/4,\ x_i/2\ (2\le i\le4),\ x_ix_j\ (2\le i<j\le4),\ x_2x_3x_4\)
in the \(P_T\) coordinates. The unscaled monomial matrix is unimodular
by subset inversion. The height matrix in the original coordinates is
diagonal by Galois invariance and distinct characters. Quadratic
twist transport preserves absolute canonical heights, as is also
seen from their limit definition since the change of \(x\)-coordinate
has bounded height error. The index is \(4\cdot2^3\), giving the
regulator by squaring the determinant of the basis change. No
equality of the eight heights has been assumed.

## A finite matrix for every division

Here is a way to compute the entire integral lattice from the separate
rational twists. It takes one scalar per incidence \(i\in T\), known
only modulo \(2^h\). The data do not require a basis over \(K_m\),
or any divisibility decisions on sums. The joint division field can
be large. For \(h=0\) the answer is \(M=L\).

Choose \(\sigma\in G_{\mathbb Q}\) fixing all \(\sqrt{p_i}\)
and acting by a three-cycle on \(V\). This is possible since the
multiquadratic quotient kills the commutator subgroup of \(S_3\).
For each \(i\) take inertia \(\tau_i\) at \(p_i\) reversing
\(\sqrt{p_i}\). Identify the geometric torsion of every twist with
that of \(A\). Let \(R_T\) be the unique \(\sigma\)-fixed point of
\(A_T\) with \(2^hR_T=P_T\) in rational-twist notation. It exists
since \(\sigma-1\) is invertible on the torsion modulo two, hence at
every precision. Form
\[
 u_{iT}=\lambda_i\big(\tau_i R_T-R_T\big)\in\mathbb Z/2^h,
                                                               \tag{6}
\]
with the action taken **on \(A_T\)**. Here \(\lambda_i\) is a
linear functional on \(A[2^h]\) whose reduction on \(V\), via
multiplication by \(2^{h-1}\), takes value one on \(a_i(\tau_i)\).
Inertia fixes \(V\), so this last evaluation is unambiguous.
Use the same functional across the row. For \(i\notin T\) the
entry is zero by good reduction and étaleness of division by
\(2^h\) at this odd prime. For \(i\in T\) it is odd by (3).
One can use the finite Galois closure of the individual division
fibres, torsion and square roots to make all these choices.

**Theorem 2 (Integral basis and regulator).**
Let \(D\) have rows
\[
 \big((-1)^{s\cdot x(T)}u_{iT}\big)_T,\qquad
                  1\le i\le m,\quad s\in\mathbb F_2^m,\ s_1=0,
                                                               \tag{7}
\]
using integer representatives, and append \(2^h I_N\). For any
integral vector \(a\), including literal binary coefficients,
\[
                 P(a)\in 2^k M\iff Da=0\bmod 2^k\qquad (1\le k\le h).
                                                               \tag{8}
\]
For \(k>h\) first require \(2^{k-h}\mid a\) componentwise and then
apply (8) at \(h\) to the quotient. For odd divisors simply test all
coefficients.

Take a Smith reduction \(UDW=\operatorname{diag}(s_1',\ldots,s_N')\)
with zero rows suppressed and unimodular changes. Put
\(H=\operatorname{diag}(\widehat h(P_T))\) and
\(Z=W\operatorname{diag}(1/s_j')\). In the \(P_T\) coordinates,
\[
 \boxed{\quad M=Z\mathbb Z^N,\quad \mathrm{Gram}=Z^t H Z,\quad
 M/L\simeq\bigoplus_j\mathbb Z/s_j'\mathbb Z,\quad
 [M:L]=\prod_j s_j',\quad
 \operatorname{Reg}(M)=\frac{\prod_T\widehat h(P_T)}{(\prod_j s_j')^2}.\quad} \tag{9}
\]
The reductions of the columns of \(W\) for which \(2^k\mid s_j'\)
span \(C_k\). Thus the multiplicity of \(2^k\) for \(k\ge1\)
is \(\dim C_k-\dim C_{k+1}\), and the index is
\(2^{\sum_{k\ge1}\dim C_k}\). For a height convention multiplying
absolute heights by \([K_m:\mathbb Q]\), multiply (9)'s regulator
by \(N^N\).

**Proof.** For any \(Q\in M\) denote its unique \(\sigma\)-fixed
\(2^h\)-division point on \(B\) by \(r(Q)\), an additive choice.
Let \(\gamma_i=\tau_i|_{K_m}\). Each
\[
            Q\longmapsto
            \lambda_i\big(\tau_i r(Q)-r(\gamma_i Q)\big)
\]
is an additive functional on \(M\) modulo \(2^h\). On \(P_T\) it is
(6) up to the sign of the transport under \(\tau_i\), namely
\((-1)^{x_i(T)+\mathbf1_{i=1}}\). This sign is constant on the
nonzero part of the row. Composing with all \(\gamma\in\Gamma\)
therefore gives (7) up to row signs.

Modulo two the common kernel of the translated functionals on
\(M/2M\) is \(\Gamma\)-stable. If nonzero it has a nonzero fixed
vector, by counting orbits of a two-group on its nonzero elements.
But on (4) the untransformed functionals are the dual coordinate
basis. Thus the kernel vanishes. If all values vanish modulo \(2^k\),
first write \(Q=2Q'\) by this binary assertion. The values on \(Q'\)
vanish modulo \(2^{k-1}\), proving (8) by induction. In the other
direction divisibility forces the congruences by additivity.
The denominator bound proves the assertion for \(k>h\), and \(M/L\)
is two-primary. Hence in rational coordinates \(M\) consists exactly
of vectors \(z\) with \(Dz\) integral. Smith reduction proves all
the formulas, including independence from the auxiliary choices.

One can test equality of the whole filtration in one step. For
\(n\ge2\) it holds precisely when **some all-odd vector** passes
(8) at \(k=n-1\). Indeed (5) leaves only the constant line there.
From such a lift, applying products of \(1-g_i\) gives lifts of
every monomial of degree at most \(n-k-1\) at level \(k\).
Equivalently this is the equality case of
\[
 \log_2[M:L]\le \sum_{d=0}^{n-2}(n-1-d)\binom nd
                     =(n-2)2^{n-1}+1 .
\]
For \(n=0,1\) the index is one.

### Literal sums and carries

For \(J\subseteq[m]\) put \(x_J=\prod_{j\in J}x_j\).
Equivalently, at precision \(k\) require
\[
        \sum_{T\ni i} a_T u_{iT} x_J(T)=0\bmod 2^{k-|J|}
                         \qquad(|J|<k,\ 1\le i\le m).              \tag{10}
\]
Indeed \(2^{|J|}x_J\) is a product of differences of sign characters.
The missing first sign is minus the product of all others.
Conversely expand the signs as products of \(1-2x_j\).

In particular a literal binary \(c\) admits a quarter exactly when
\[
       c\in\mathrm{RM}(n-3,n),\qquad
       \sum_{T\ni i} c_T u_{iT}=0\bmod4\quad\text{for all }i.     \tag{11}
\]
For \(h<2\) take just the zero word. At \(m=4\), the singleton signs
to reverse are precisely those with \(\sum_{T\ni i}u_{iT}=2\bmod4\).
For \(m\ge6\) no orientation makes all the words of \(C_2\) literal
quarters. If it did, then for any two of them \(c,d\), the identity
\(c+d-(c\mathbin{\rm xor}d)=2cd\) over the integers would imply
\(cd\in C_1\). Choose two monomials of degree at most \(n-3\) whose
union has size \(n-1\). Their product violates (1). This is the carry
condition of [Kositwattanarerk–Oggier, Theorem 1](https://arxiv.org/pdf/1308.6175#page=7)
in this setting. That theorem addresses lattice closure of a code
formula. [Qiu, Lemma 1.3](https://arxiv.org/pdf/1003.4393#page=5)
identifies a single quadratic index with a norm image. Neither
calculation supplies the simultaneous row values (6).

## The first obstruction independent of generator signs

Assume \(m\ge5\). On the incidences define binary \(f_i(T)\) by
\(u_{iT}=1+2f_i(T)\bmod4\). For \(c\in\mathrm{RM}(n-4,n)\) set
\[
       \Omega_{ij}(c)=
            \sum_{T\supseteq\{i,j\}}c_T(f_i(T)+f_j(T)),\qquad i<j .
                                                               \tag{12}
\]
Changing any generator sign affects both summands together.
In fact (12) is independent of all choices in (6). A change of
\(\sigma\) changes the binary representatives (3) by coboundaries
of sums of singleton corrections, since the normalized cocycles
are additive. Lifting those corrections to four-torsion changes
the second digit at \(\tau_i\) by a linear function of the support
(inertia acts by minus one there). Any remaining binary coboundary
vanishes on inertia. At a fixed place all inertia
reversing the root give the same four-Kummer value, by the
unramified action and unramified division on the good model over
the ramified quadratic extension.

For a change of functional write that inertia value as
\(v_T=v_0+w_T\) with \(2v_0=a_i(\tau_i)\) and \(w_T\in V\).
Take a Frobenius lift \(t\) at this place. Conjugating inertia
by \(t\) preserves the value, so the four-Kummer cocycle \(F_T\)
gives
\[
        (1-t)w_T=2F_T(t)-(1-t_T)v_0 ,
\]
where \(t_T\) is the action on the twisted four-torsion. The
right side is affine in the support bits by (3) on normalized
representatives and the single twist sign on \(v_0\).
The kernel of \(1-t\) on \(V\) is the line of \(a_i(\tau_i)\).
The two residual functionals agree on that line. Hence their
difference on \(w_T\) is affine, and the change evaluated at
\(v_0\) contributes only a constant to the digit.

Conjugating the place by \(g\)
transports the cocycle value by the action of \(g\), plus twice
the cocycle at \(g\) by the ramified sign. The twist sign in the
transport is linear in the support, as is the doubled cocycle.
After identifying the residual fixed vector this again changes
the digit by at most an affine function. All these terms disappear
against \(c x_i x_j\) by the degree bound.

**Theorem 3 (Eighths).**
The corrected layer \(C_3\) is exactly the
kernel of (12) on \(\mathrm{RM}(n-4,n)\). For literal eighths apply
(10) with \(k=3\). At \(m=5\), write \(\omega=\Omega(\mathbf1)\).
The two cases are
\[
\begin{array}{c|c|c|c}
 & M/L & [M:L]&\operatorname{Reg}(M)/\prod_T\widehat h(P_T)\\\hline
 \omega\ne0 & (\mathbb Z/4)^5\oplus(\mathbb Z/2)^6 & 2^{16}&2^{-32}\\
 \omega=0 & \mathbb Z/8\oplus(\mathbb Z/4)^4\oplus(\mathbb Z/2)^6
                       & 2^{17}&2^{-34}
\end{array}                                                     \tag{13}
\]
Thus the corrected filtration at five primes is the proposed
Reed–Muller filtration exactly in the second case.
At five primes there is an orientation making **all** affine
words literal quarters exactly when \(\omega=0\). There are then
32 such orientations. Either all 32 also give a literal all-sixteen
eighth or none do. Test the five row sums modulo eight on any one
of the 32 to decide.

**Proof.** Write \(a=c+2b+4d\) using binary vectors. The tests
with \(|J|=2\) in (10), together with the lower-degree parity tests,
hold by (5) for any candidate \(c\in\mathrm{RM}(n-4,n)\).
For \(|J|=1\) we must solve
\[
 \langle b,x_i x_j\rangle =
       \frac{\sum_T c_T x_i(T)x_j(T)}2
                  +\sum_{T\ni i} c_T f_i(T)x_j(T)\pmod2          \tag{14}
\]
including \(j=i\), with the numerator counted over the integers.
Symmetry of the right side is (12). The only other relations on
these functions are generated by
\(\sum_{j\ne i}x_i x_j=0\). Indeed these \(m\) star relations have
rank \(m-1\) since the only dependence uses all vertices. The
diagonal and unordered pair functions span all quadratics including
affine functions, of dimension \(1+n+\binom n2\), which accounts
for every relation. In each star sum the \(f_i\) term vanishes.
The remaining term is
\(\sum_T c_T x_i(T)(|T|-1)/2\), zero modulo two because on odd
supports \((|T|-1)/2\equiv\binom{|T|}{2}\), of degree at most two.
Thus (12) suffices for \(b\). The remaining tests with \(J\)
empty hold modulo four by the diagonal of (14). Correct them
modulo eight with \(d\) on the singletons independently. This
proves the criterion. At five primes the first two dimensions are
eleven and five, the third is zero or one and there are no higher
ones. Now use (9).

For the orientation assertion every affine word on the four-cube
has weight divisible by four on each hyperplane \(x_i=1\).
Thus (11) reduces to the linear tests
\(\sum_T c_T x_i(T) f_i(T)=0\), taking \(f_i=0\) off incidences.
Test the affine basis \(c=x_j\) for \(1\le j\le5\). Flipping
signs on \(b\) then asks for exactly (14) at \(c=\mathbf1\),
since the counts before division by two there are four or eight.
The map on \(b\) has rank eleven by the quadratic dimension, so
the solutions when nonempty form a coset of
\(\mathrm{RM}(1,4)\) of size 32. For these orientations all tests
(10) for the all-sixteen eighth with nonempty \(J\) already hold.
Only the five sums with \(J\) empty remain. Changing to another
such orientation alters the point by twice a literal affine sum,
hence by an element of \(8M\). Conversely any orientation giving
that eighth satisfies the tests with \(|J|=1\), hence gives all
the literal quarters.

## The even twists and the two indices at five primes

**Theorem 4 (Arithmetic of the obstruction).**
In the 431 construction
take a pool of five with zero offsets on all supports. Vary
\(q\in\mathcal Q_-\) as in the
[joint law](ARITHMETIC_INTERLACE.md#one-matrix-for-the-whole-family)
and condition on the complete first graph. Write \(R\) for the matrix
of the **even** twists in [Theorem 7, (23)](ARITHMETIC_INTERLACE.md#eleven-groups-in-degree-sixteen).
The graph \(\omega\) of the odd twists is uniform in relative
natural density on the 32 graphs satisfying
\[
       \sum_{i<j}\omega_{ij}=0,\qquad
                   \omega\mathbf1=R\mathbf1                         \tag{15}
\]
over \(\mathbb F_2\). Thus the index \(2^{17}\) has conditional
probability \(1/32\) when \(R\mathbf1=0\) and zero otherwise.
**Both indices occur on the same fixed pool** for infinitely many
base labels each, by taking a pool with \(R=0\).

There are also infinite lists satisfying the progressions and
complete matrices of the rank dichotomy with \(\omega\ne0\) on
the first five vertices. On every larger prefix of those lists
(5) is strict at \(k=3\). The density above is for a fixed pool,
before requiring its vertices to be one modulo a moving prime.

### Reading a row of the even matrix from odd points

Use \(E=[1,-1,1,-9,-8]\), \(A=E^{(-q)}\), where \(q\nmid862\)
is prime, \(q\equiv3\bmod4\) and \(X^3-X-8\) is irreducible
modulo \(q\). These labels preserve all the base binary Kummer
conditions by the [signed theorem](THETA_THREE_CYCLES.md#signed-three-cycle-twists).
The matrix \(R\) is fixed on the pool, by the
[binary interpretation (29)](ARITHMETIC_INTERLACE.md#why-the-choices-disappear)
before \(q\) is chosen.

We use the [skew lift (3)](../arithmetic/HECKE_EVEN_SECOND.md#a-skew-lift-of-the-first-matrices)
simultaneously on **both** parities. We give the details needed
for this extension and the use of nonradical columns. Normalize
the \(a_i\) to vanish at \(\sigma\) in (6). On the entire slice
\(i\in T\), take local eight-Kummer lifts \(F_{i,v}^T\) quadrupling
to \(a_i\) exactly. At another vertex use the twisted coboundary of
a fixed lift of a local trivialization. At \(i\) only the unit bit
varies, and at two, 431, \(q\), infinity and all other places there
is at most one local twist bit. Use a single choice per possibility,
unramified at remaining good places. Thus \(2F_{i,v}^T\) is affine
in the membership bits with increments in \(V\).

There are global four-torsion cocycles \(X_i^T\) doubling to \(a_i\)
with errors \(X_i^T-2F_{i,v}^T\) representing binary Kummer classes
on the base, affine with the same type of increments. Indeed use
[compatible lifts with local errors](../arithmetic/HECKE_EVEN_SECOND.md#compatible-lifts-with-local-errors)
at the singleton and at its unit neighbours. Local lifts kill the
global obstruction by Poitou–Tate and base vanishing, and the same
duality adjusts the differences modulo the base conditions.
Interpolate on the full slice since the differential changes by
the relative sign character cupped with \(a_i\). At each switched
vertex the unramified error bit is the corresponding first matrix
entry by pairing with its singleton.

Write \(W_T/4\) for (3) of the skew lift, obtained from
\(2f_i^T=X_i^T\) in eight-torsion and the cups
\(F_{j,v}^T\smile_8 f_i^T\) with primitives for
\(a_j\smile_2 df_i^T\). The
[diagonal argument](../arithmetic/HECKE_EVEN_SECOND.md#the-diagonal-before-restriction)
uses only the base Kummer property of the errors, so \(W_T\)
is skew with zero diagonal and reduces to the complete matrix.
For \(J\) the skew matrix with ones above the diagonal, write
\(W_T=J[T]+2Q_T\bmod4\). Each binary \(Q_{ij}(T)\) has degree
at most two on the full slice containing \(i,j\). Indeed in the
[degree argument](../arithmetic/HECKE_EVEN_SECOND.md#degree-and-the-carry)
lift the affine increments to four-torsion. Sign polynomials,
local lifts and these cochains all have coefficients of degree
\(l\) divisible by \(2^l\) in eight-torsion or in the scalar
ring as appropriate. Thus third differences vanish also for
the cups. Interpolate the primitives from weight at most two
to get the same vanishing after local invariants. This works
with the three independent extra bits. Hence
\[
 R_{ij}=\sum_{T\supseteq ij,\ |T|\ {\rm even}}Q_{ij}(T)
       =\sum_{T\supseteq ij,\ |T|\ {\rm odd}}Q_{ij}(T),             \tag{16}
\]
since the total over all eight inputs vanishes. The first equality
uses the skew lift version of (23).

For odd \(T\), the four-Kummer class of \(P_T\) is represented by
\(X_b=\sum_{i\in T}b_iX_i^T\) with \(b_i=1+2s_i(T)\). Indeed the sum
with all coefficients one lies in four-Selmer by cancellation
of the errors. Its difference from the point class doubles to
zero. By the Kummer sequences the kernel on four-Selmer is the
image of two-Selmer, spanned here by the \(a_i\). Locally this
follows by halving a local point with zero binary class, with
any ambiguity from local two-torsion itself Kummer. Moreover
\[
                              W_T b=0\bmod4.                      \tag{17}
\]
To see this first compute \(b^t W_T\) against **each** column
\(j\). Replace the corresponding combination of the \(f_i^T\)
by a global eight-Kummer cocycle of \(P_T\) doubling exactly to
\(X_b\), lifting a coboundary if necessary. A change by a
\(V\)-cochain changes the primitive by its cup with \(a_j\)
in the same order as in the defining cup, up to a global Brauer
class with total invariant zero. Now use zero primitive and
local Kummer isotropy. Skew symmetry proves (17).

The normalized four-Kummer representative from (6) differs from
\(X_b\) by a coboundary in \(V\), since their doubles agree exactly
and \(V^{G_{\mathbb Q}}=0\). This difference vanishes on inertia
at \(i\). There \(X_l^T\) equals \(2F_{l,i}^T\) since the error is
unramified. For \(l\ne i\) this value is constant in \(V\) on the
slice containing \(i,l\), by the fixed local trivialization and
the ramified sign. For \(l=i\) it depends on at most the unit bit
and reads as odd. Consequently \(f_i(T)\) of (12) differs from
\(s_i(T)\) by an affine function on \(i\in T\).

Expanding (17) shows, modulo affine functions on the odd plane
containing \(i,j\),
\[
            f_i(T)+f_j(T)=\sum_{l\in T}(Q_{il}(T)+Q_{jl}(T)).
\]
Indeed the binary complete matrix sends \(s\) to
\(s+(\sum_l s_l)\mathbf1\), and the difference of the \(i,j\)
entries of \(J[T]\mathbf1/2\) is affine by counting the earlier
labels. Sum this equation over the plane, killing affine functions,
then over \(j\ne i\). At each \(T\ni i\) the \(i\)-row occurs
\(|T|-1\) times, and the remaining row sums add to the \(i\)-row
sum by alternation. Equation (16) gives the second part of (15).
The first follows directly from (12), since each \(f_i(T)\) is
counted \(|T|-1\) times.

### A pairing which reads a sum of second digits

Fix \(i,j\) and take as parents the four odd sets containing
both labels, all with the same base. Each vertex occurs an even
number of times. Use common torsion coordinates, inertia and
\(\sigma\) in (6) at precision four throughout the comparison.

Use two identical blocks of these four parents in a product \(P\).
Let \(\mathbf e=(1,1,1,1)\) and take the self-dual length-eight code
\[
  D_0=\{(w,w):w\cdot\mathbf e=0\}
                   +\langle(\mathbf e,0)\rangle .
\]
Indeed the generators are mutually orthogonal and the dimension is
four. Define \(\phi:P\to J=P/(V\otimes D_0)\), and let
\(\psi\phi=2\). The dual quotient is the same under the product
polarisation since the kernel is its own Weil orthogonal. Explicitly
\(\ker(\psi^\vee)=\ker(\phi)^\perp\) on \(P[2]\) by isogeny duality,
so \(\psi^\vee\) identifies with \(\phi\) and the adjoint of \(\phi\)
is \(\psi\). Use the resulting perfect binary pairing on \(W=J[2]\).
The [quotient calculation (3)](../arithmetic/HECKE_SHARED_PLANES.md#proof-of-the-vertex-test)
gives
\[
 0\to U=V^8/(V\otimes D_0)\xrightarrow{\phi} W
          \xrightarrow{\psi}V\otimes D_0\to0,\qquad
 e_W((g-1)Z,Z')=\sum_{\alpha=1}^8 d_\alpha(g)
               e_V((\psi Z)_\alpha,(\psi Z')_\alpha)              \tag{18}
\]
for \(g\) fixing \(V\), where \(d_\alpha\) are the parent twist
bits. Indeed lift \(Z\) by \(\phi\) from a half of \(\psi Z\).
The common action minus identity on those halves factors through
one linear map on \(V\), hence disappears modulo \(V\otimes D_0\).
The signs give \((g-1)Z=\phi((d_\alpha(g)(\psi Z)_\alpha)_\alpha)\).
Use adjunction to obtain (18). A common quadratic twist leaves \(W\)
and these maps unchanged.

Write \(x_T=\sum_{\ell\in T}a_\ell\), and \(y=a_i+a_j\). The
tuples \(\boldsymbol x=(x_T)_T\) on both blocks and
\(\boldsymbol y=(y\mathbf e,0)\) lie in \(V\otimes D_0\) as
cocycles. We use two classes in \(\operatorname{Sel}_2(J)\).

1. On each parent take the four-Kummer cocycle \(F_T\) of its
   generator, arranged so that \(2F_T=x_T\) exactly. Then
   \(X_*=\phi((F_T)_T)\) maps to \(\boldsymbol x\) under \(\psi\).
   It is a point class. Indeed if \(R\) is the tuple of quarters,
   \(2\phi R\) is rational since its coboundary vanishes, and
   \(\phi R\) is its half. Consequently \(X_*\) pairs to zero
   with every two-Selmer class.
2. There is a class \(Y\) mapping to \(\boldsymbol y\). Here the
   individual \(y\)'s need **not** lift to four-Selmer. On each
   first-block parent choose local four-Kummer lifts of \(y\).
   As in [compatible lifts with local errors](../arithmetic/HECKE_EVEN_SECOND.md#compatible-lifts-with-local-errors),
   there is a global four-torsion cocycle lifting \(y\) whose
   differences from the local lifts have classes in the binary
   Kummer spaces of \(E\). In fact local lifts put the global
   obstruction in the everywhere locally trivial \(H^2(V)\),
   zero by [Poitou–Tate (3.6)](../arithmetic/sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=13)
   and base vanishing. After matching representatives, correct
   the local differences modulo base conditions by (3.7) and the
   same vanishing. At a switched vertex \(l\) the error on its
   unramified line equals the first pairing of \(y\) with \(a_l\).
   Indeed [Definition 3.2](../arithmetic/sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=11)
   permits zero primitive for a global cocycle lift. Base
   isotropy and the zero cross-localizations leave only \(l\),
   where the two transverse lines pair perfectly. The complete
   matrix takes \(y\) to \(y\), so the only failures of the parent
   conditions are the same unramified generator at \(i,j\) on
   all four parents. They disappear under \(\phi\) by
   \((\mathbf e,0)\in D_0\). Applying \(\phi\) to the global lifts
   with zeros in the second block gives \(Y\). The local four-Kummer
   lifts map to two-Kummer by the same halves argument as in 1,
   and any remaining binary Kummer errors also map to Kummer.

With the normalization at \(\sigma\), (6) at precision four
gives \(F_T\) with \(2F_T=x_T\) exactly, by uniqueness of the
normalized cocycle. Reducing the functional of (6) on \(V\)
gives a map denoted by \(\bar\lambda_i\).
Changing the lift of this functional adds a constant to all
\(f_i(T)\) in the row, which cancels on four parents.

Here is the kernel computation we will need. On \(\operatorname{Sel}_2(J)\)
the kernel of \(\psi\) is generated by images under \(\phi\) of
parent two-Selmer classes. A kernel class lifts uniquely in
\(H^1(U)\) since \(V\otimes D_0\) has no rational invariants.
Locally this lift is a projection of parent Kummer data.
Indeed for a local point \(a\) representing the class, \(\psi a=2b'\)
on \(P\), so \(a-\phi b'\in\ker\psi\) lifts from a local point of
\(P[2]\) by the split projection onto \(U\). Any further ambiguity
comes from an invariant in \(V\otimes D_0\), whose boundary is the
projection of its parent Kummer class, by taking a half. Thus away
from the vertices the \(U\)-coordinates satisfy base conditions.
At a vertex the inertia comes only from parents containing it.
Subtract images of the corresponding singleton classes on those
parents. The remaining unramified coordinates satisfy base conditions
there too, hence vanish globally.

For such a kernel class \(\phi c\), set \(c_\Sigma\) equal to the sum
of its first four parent classes in \(H^1(V)\). This sum factors
through \(U\) by self-duality. By [naturality, Theorem 1.3(ii) and
Example 1.4](../arithmetic/sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5),
\[
 C_J(\phi c,Y)=\sum_{T\ {\rm first\ block}} C_T(c_T,y)
       =\bar\lambda_i c_\Sigma(\tau_i)+\bar\lambda_j c_\Sigma(\tau_j).
                                                               \tag{19}
\]
Here \(C_J,C_T\) denote first pairings, read in binary. The last
equality uses the complete matrices and separate ramification.
If two point tuples are compared with the same projection, the
difference in \(U\) is represented by their differences of
four-torsion cocycles, now \(V\)-valued coordinatewise. Individual
differences need not be cocycles, but the projected tuple is.
Thus (19) reads the change of
\[
                \eta=\sum_{T\ {\rm first\ block}}(f_i(T)+f_j(T)).
                                                               \tag{20}
\]
Indeed at either inertia the two values being subtracted have
the same double and taking their difference reads exactly the
difference of second digits.

### Varying the common three-cycle prime

For a fixed five-set refine to a reduced progression fixing all
old square labels, including at two and 431. Use any reference
prime \(q_0\) giving the complete matrix. Such primes exist in
each compatible refinement by the signed theorem. All the
two-Selmer conditions on \(W\) remain fixed. At the two moving
primes local cohomology vanishes by (18), as both outer modules
are sums of \(V\)'s, and elsewhere use equal local twists at old
places and good unramified conditions. Take \(X=X_*(q_0)\) and
\(Y\) at the reference. For every other complete prime the
difference \(X_*(q)+X\) is a kernel class. Equations (19)–(20)
and the point property give
\[
                \omega_{ij}(q)+\omega_{ij}(q_0)= C_{J(q)}(X,Y).
                                                               \tag{21}
\]

We recall the precise Frobenius rule used here. For fixed
common classes \(X,Y\) locally zero at the two varying primes,
the [local comparison (5)–(6)](../arithmetic/HECKE_SHA_PROGRAMMING.md#the-local-comparison)
writes the change as the sum of evaluations at the two Frobenii of
\[
       \gamma(t)+e_W(P_0,Y(t)),\quad (t-1)P_0=X(t),\qquad
                            d\gamma=X\smile_{e_W}Y.              \tag{22}
\]
The ratio of twists splits at the old places. The primitive
exists by local Kummer isotropy and Brauer injectivity, and can be
made unramified outside the old places by subtracting quadratic
characters. In [Morgan–Smith (8.4)](https://arxiv.org/pdf/2206.13403#page=35)
use the diagonal and sum sequence for the two twists. The global
cochain \((X,0)\) has differential the diagonal of \(\chi\smile X\)
for the relative twist character \(\chi\). Use \(\chi\smile\gamma\)
as correction. At a varying prime use the local coboundary of
\((P_0,0)\), leaving the ramified character paired with the
unramified character of value (22). At a split place the global
lift works, and at remaining places unramified lifts give zero.
This accounts also for the bad reference prime, outside the direct
hypotheses of [Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10).
Formula (22) is independent of the solution since \(Y(t)\) lies
in \((t-1)W\), and conjugation by \(g\) transports \(P_0\) to
\(gP_0+X(g)\).

For distinct labels \(r,l,a\) in the five-set take inertia \(g_r\)
switching \(p_r\), and elements \(h_l,h_a\) each a product of two
conjugates of inertia at the indicated prime. Such products fix the
actions on the parent torsion and all quadratic characters. We
can arrange evaluations supported at \(l,a\) respectively with
values pairing to one: conjugation ranges over the three nonzero
residual vectors, and sums of two of them give every vector. Put
\[
                      u=[g_r,h_l],\quad v=h_a,\quad z=[u,v].
\]
Both \(u,v\) fix \(W\), so \(z\) fixes all \(W\)-cocycles and
actions. Multiplication of Frobenius by \(z\) changes (22) by
\(e_W(X(u),Y(v))+e_W(X(v),Y(u))\), by the primitive equation.
On the original elliptic curves this is zero since \(u\) has zero
residual evaluations. Thus the complete pair table is preserved.
On \(W\), commuting with \(g_r\) applies \(g_r-1\) to each value
at \(h_l\). By (18) the change on edge \(ij\) is
\[
          \sum_{T\supseteq\{i,j,r\}}
          \big(\mathbf1_{l\in T}\mathbf1_{a\in\{i,j\}}+
               \mathbf1_{a\in T}\mathbf1_{l\in\{i,j\}}\big).
\]
There are an odd number of odd supersets of a specified set of
four or five labels, and an even number for smaller sets. Hence
this toggles precisely the four edges between \(\{l,a\}\) and
the two labels outside \(\{r,l,a\}\).

All data factor through one finite Galois quotient by continuity.
The four-cycles span a space of dimension five. They lie in the
even-edge part of the six-dimensional cycle space of \(K_5\).
Triangles through one fixed vertex are a basis of that cycle
space by their opposite edges, and sums of two such triangles
sharing an edge generate its even part by connectedness.
Thus each pattern has the same frequency as its 31 nontrivial
translates by [Chebotarev, Theorem 3.1](../arithmetic/sources/lenstra-chebotarev-density-notes.pdf#page=3)
on the conjugacy-invariant tests. The translates exhaust (15), as
two solutions differ by an even-edge cycle. The complete graph
has positive relative density in each compatible refinement by
the joint law. Removing the refinements gives the same distribution.
The [prescription of \(R\)](ARITHMETIC_INTERLACE.md#prescribing-all-ten-entries-of-r)
provides the pool with \(R=0\).

### Keeping the tower progressions

We now impose the [rank dichotomy progressions (1)](../arithmetic/HECKE_RANK_DICHOTOMY.md#statements)
from the outset. Fix the nonsquare residue 13 modulo 431. Use finitely
many candidate bases \(d=-q\) as above, all \(q>7\) and
\(q\equiv7\bmod8\). Require each vertex to be one modulo 840, every
candidate prime and every earlier vertex. We record two details of
the simultaneous choice.

* At each new vertex we can keep all cross-localizations zero and
  all insertions zero, and prescribe the vector of new pair bits
  for each candidate **relative** to one reference candidate,
  independently. Use [Lemma 3, (7)–(10)](../arithmetic/HECKE_RANK_DICHOTOMY.md#a-joint-prime-choice)
  with the characters of \(d_0 d_j\) for all nonreference labels,
  alongside the earlier prime characters. Their independence over
  the residual field follows by the valuation at the private prime
  of each \(d_j\) and at each vertex. The singleton classes are
  common already by the signed theorem. In the proof of that lemma
  one can use the union of the old places for all labels. At a
  candidate prime residual cohomology is zero. The same commutator
  choices toggle the old-pair insertion bits and then translate
  the rows for the different characters independently. In particular
  all requirements just listed are finite Frobenius tests. They
  depend, beyond the abelian data, on \(V\)-cocycles, primitives
  of pairs of such cocycles, and cochains with differential
  \(\chi\smile a_i\). This is also the mechanism of the
  [difference row](../arithmetic/HECKE_TWO_HEIGHT.md#2-simultaneous-comparison).
* With \(k\) old vertices already complete for all remaining
  candidates, group them into \(2^k\) equally large groups,
  prescribing each possible relative row once, constant within
  that group. Make the reference a member of the zero group.
  Whatever the absolute reference row, one group has the all-one
  row. Keep that group. This costs a factor \(2^k\) and can be
  repeated through any fixed number of vertices.

At the fifth choice also prescribe \(R\) to have just one edge.
Indeed the [proof of Theorem 7](ARITHMETIC_INTERLACE.md#prescribing-all-ten-entries-of-r)
uses just these vertex congruences at eight, 431 and earlier
vertices, nonadjacency and zero insertions on \(E\). Insertions
agree for \(E\) and the labels by the signed theorem. The extra
congruences and relative rows here do not interfere. Both sorts of
translations used there are triple commutators of elements fixing
the residual action. They preserve all abelian data and all
\(V\)-cocycles. They also preserve the primitives and the cochains
for the relative rows, by (10) of Lemma 3 since the inner
commutator has zero character and singleton values. Take one
finite quotient for the union of the tests. Thus (15) forces a
nonzero obstruction whatever group gets the all-one row.

Start with \(2^{0+1+2+3+4}\cdot64\) labels to leave 64 candidates
at this point. For each further vertex prescribe its
relative rows on the first five in 32 groups of two, covering
all words. On all intervening vertices prescribe that the two
members of each pair differ on every new edge. Keep building on
all 64 labels without thinning for now. Infinitely many new
vertices have all-one prefix rows in the same pair of labels.
On that subsequence colour tail edges by the bit of the first
member. Infinite Ramsey gives a monochromatic infinite subsequence
and the second member gives the opposite colour throughout. Choose
the member with colour one and retain the five original vertices
and this tail. The progressions and zero insertions survive deletion,
so this proves the infinite-list assertion.

Finally on any larger prefix use the indicator of the original
five-set of labels, meaning all odd supports contained in it.
This is the product of \(1+x_l\) for the \(m-5\) excluded labels,
in \(\mathrm{RM}(n-4,n)\). Keeping the torsion choices compatible,
its (12) entry at the original nonzero edge is still one. Thus the
failure persists.

## Finite checks and scope

The formula (9) is an input-dependent answer at arbitrary depth.
It does not require the higher digits to be uniform, or assert
which Smith lists occur as the primes vary. The existence of both
indices uses a fixed pool and varying base. We have not proved
that the larger index occurs with all the additional progressions
of the infinite list. No numerical generators or height
approximations are assumed.

Run from the repository root

~~~sh
python3 research/combinatorics/replay/check_mordell_weil_codes.py
~~~

The [checker](replay/check_mordell_weil_codes.py) includes functions
**divides**, **basis** and **omega** taking the matrix (6), with
zero off incidences and columns in increasing odd-mask order.
The basis routine diagonalizes modulo the denominator bound using
least-valuation pivots, scaling rows only by units. Column swaps and
additions are lifted integrally, so the resulting change of variables
is unimodular.

An internal run with Python 3.12.3 checked all 256 binary words at
four primes, the 256 sign patterns for each of sixteen syndromes and
one full enumeration modulo four against the returned basis. At five
primes elimination on the forty formal second digits checked rank nine
for (12) and that its kernel solves (14). The two Smith rows were
tested on formal inputs, and the four-cycle translations had rank five.
The 32 simultaneous quarter orientations were enumerated on a
zero second-digit input, with both outcomes of the last row test
on changing one third digit.
For (15)–(17) the checker used the origin and the seventy monomial
basis elements of the quadratic arrays on the ten three-bit slices.
These checks do not realize a prescribed digit table arithmetically
or verify the Selmer and prime-selection arguments.
