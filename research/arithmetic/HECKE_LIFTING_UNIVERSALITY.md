# A universality law for the 431 lifting pairings

One typical product of primes contains **every allowed lifting
pattern** on smaller cubes, all the way up to the sharp leading
dimension. At the fourth pairing, for example, put \(d_*\) equal
to the largest integer with \(d^3+2d^2+47d+46\le24n\), where
\(n\) is the dimension after the first pairing. With high probability
every pattern allowed by (1) on \(d_*-1\) directions occurs among
the subproducts. Already the all-surviving pattern on \(d_*+1\)
directions is absent. The [simultaneous realization theorem](#every-allowed-history-in-one-arithmetic-sample)
gives the result at all fixed heights.

On a cube of twists, some points stop at four, some at eight, and
some continue. The model that gives the whole sequence is
one **integer polynomial**, read up to its first nonzero binary digit
at each point. Carries matter. For every fixed height we can observe
this law on a subspace of logarithmic codimension. Two consequences
hold on the **entire** cube, including the small primes. They give
the fluctuations in the number stopping at each stage and the exact
threshold for the largest space surviving that stage.

## The experiment and the law

Use \(A=[1,-1,1,-9,-8]^{(-17447)}\) and the [431 plane](HECKE_OVERLAPPING_CUBES.md#the-family-and-the-meaning-of-survival).
Choose a uniform squarefree product up to \(X\) of \(k\) primes,
\(k\to\infty\), \(k\le C\log\log X\) with \(C\) fixed. The primes are
\(1\bmod8\), nonzero squares at \(431,73,79,239,743\), with
\(X^3-X-8\) irreducible. Use either this set or its subset on which
the first pairing is zero. In the first case take the kernel \(K\)
of the first bit and in the second take the whole space \(K\).
Write \(n=\dim K\), respectively \(k-1\) with high probability or
\(k\). An element \(x\) specifies the subproduct twisting \(A\).
Every point of \(K\) starts with the same residual plane lifting to
four-Selmer. Write \(Z_2=K\). At \(x\in Z_t\) the alternating
pairing has one bit \(B_t(x)\), with \(Z_{t+1}\) its zeros in \(Z_t\).
The origin survives indefinitely. The history through \(J\) consists
of the sets \(Z_2,\ldots,Z_{J+1}\), equivalently all bits where defined.

In dimension \(d\) choose independent coefficients in
\[
 S(x)=\sum_{\varnothing\ne I\subseteq[d]} s_I x_I
       \pmod {2^{J-1}},\qquad x_I=\prod_{i\in I}x_i,\qquad
 s_I\ \text{uniform in }2^{(|I|-2)_+}\mathbb Z/2^{J-1}.        \tag{1}
\]
Use ordinary integer arithmetic on zero-one coordinates. Put
\(Z_t=\{S=0\bmod 2^{t-2}\}\) and read \(B_t=S/2^{t-2}\bmod2\)
there. For example, at height four an earlier quadratic and cubic
give a carry on the surviving set, to which one adds a fresh quartic
of degree **at most** four. Outside that set no fourth bit is observed.
This convention avoids choosing values for unavailable pairings.

**Theorem (Universality at fixed height).**
Fix \(J\ge2\). In the basis of increasing prime positions, omit
the first colour-one pivot when needed, adding it to every other
colour-one position. Choose a subspace \(W\le K\) of codimension
\(o(n)\) such that every nonzero word uses at least \(J\) tail
positions, as defined below. The choice and its basis may depend
on the first colours and the size cuts. Then the **joint history**
on \(W\) has total variation distance \(o(1)\) from (1) in
dimension \(\dim W\). This holds conditionally on those initial
data in mean, with the corresponding model for each dimension.
One can take codimension \(O_{C,J}(\log n)\), keeping every prime
available in some direction. One can also count by product alone,
using the observed prime count.

More precisely, at step \(3\le t\le J\), condition on the **whole**
earlier history on \(K\) in addition to the initial data. On histories
of total probability \(1-o(1)\), choose any compatible weighted lift
\(S_0\) as in (1). On \(W\cap Z_t\) the next table is within
\(\exp(-k^{J+1})\) in total variation of
\[
    \left.\left(S_0/2^{t-2}+P_t\right)\right|_{W\cap Z_t}
       \bmod2,\qquad
    P_t\ \text{uniform of degree at most }t,\quad P_t(0)=0.    \tag{2}
\]
Here \(W\) may even be selected from the earlier history. One may
add to the conditioning the available step-\(t\) bits at **all**
points of tail weight below \(t\), with the same typical-history
qualification. A prescription on a subset of \(W\cap Z_t\) has
model probability zero if inconsistent with (2), and otherwise
\(2^{-r}\), where \(r\) is the binary rank of the nonconstant
monomials through degree \(t\) evaluated there.

This extends the [uniform coefficients on fully surviving cubes](HECKE_PAIRING_CUBES.md#the-distribution-in-product-order)
to partial survival. It does not assert a fair joint law in the
original prime coordinates. Already a singleton at height two
involves the [individual spin problem](HECKE_PRIME_SPIN.md).

## How much of the carry is determined?

By [integral overlap reciprocity (1)](HECKE_OVERLAPPING_CUBES.md#reciprocity-on-every-subspace)
the arithmetic history has a lift of the form (1), without any
randomness assertion. Take \(S=a/4\). Each difference costs a
factor two before division by four. The origin contributes zero
at the precision used here. The coefficient divisibilities in (1)
are invariant under linear substitution. Indeed a parity has
integer coefficients divisible in degree \(b\) by \(2^{b-1}\),
by expanding the product of signs. Products and reduction
\(x_i^2=x_i\) give the assertion. Translation also works if a
constant is allowed. Uniform measure projects to uniform measure
under restriction to linear subspaces, by extension along a
linear projection. Conditional on the entire previous **coefficient**
precision, (1) adds a fresh \(P_t\) at step \(t\). We must show
what survives when only earlier **zeros** are known.

Write \(\mathcal B_s\) for the zero-constant Boolean polynomials
of degree at most \(s\). The polar rank below is that of
\(Q=S\bmod2\). A sufficient rank throughout the algebra argument
is \(8(2^J+J)\). We make no attempt to minimize it.

**Lemma (Carry and fibre).**
Suppose the polar rank meets this bound. For \(3\le t\le J\)
the coset in (2) on \(Z_t\) is the same for all weighted lifts of
the earlier history. For \(2\le t\le J\), if a polynomial of degree
at most \(s\le t\) on \(Z_t\) vanishes outside the all-ones fibre
of \(b\le t\) coordinates, then on \(Z_t\) it equals the product
of those coordinates times a polynomial of degree at most \(s-b\).
A negative bound means zero. Here a polynomial on a subset means
a restriction.

**Proof.** Set \(M=2^{t-2}\), \(D=2(M-1)\) and let
\(C_i=\binom S{2^{i-2}}\bmod2\) for \(2\le i<t\). These functions
are defined everywhere and give the binary digits by expansion of
\((1+z)^S\) over the binary field. Use nonnegative coefficient
representatives. The integral polynomial \(\binom S m\) has
coefficients in degree \(b\) divisible by \(2^{(b-2m)_+}\).
Indeed expand the binomial of a sum. For a monomial of degree
\(d\) with coefficient \(c\), selecting \(v\ge1\) copies contributes
\(\binom cv\), with valuation at least
\(d-2-v_2(v)\ge d-2v\). Equality at the largest possible degree
modulo two requires distinct disjoint quadratic terms, each taken
once. This is also the [matching calculation for the count bit](HECKE_EIGHT_COUNT.md#a-finite-count-congruence-at-every-height).

The graded algebra of Boolean degree is exterior. Take symplectic
coordinates for the polar form, with \(R\) pairs \(u_a,v_a\)
and possibly radical variables. Write \(\omega_m\) for the
elementary symmetric sum of degree \(m\) in the pairs \(u_av_a\).
The top of \(C_i\) is \(\omega_{2^{i-2}}\) in degree \(2^{i-1}\).
The indicator \(I=\prod_{i=2}^{t-1}(1+C_i)\) of \(Z_t\) has top
\(\omega_{M-1}\) in degree \(D\). The coefficient is odd because
the binary digits are distinct. These descriptions also apply
on a coordinate fibre, where the polar rank drops by at most \(2b\).

Here are the two exterior calculations we need. Fix the single
variables from the pairs with just one member present, and fix
the radical variables present. In the remaining \(N\) pairs the
basis in pair degree \(a\) is indexed by \(a\)-subsets. Multiplication
by \(\omega_m\) is the up-inclusion to \(a+m\). Use
[Bier's basis, Plaza–Xiang, Theorem 8 and §2.2](https://bpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/09/10.1007_s10801-017-0791-1-187zi2i.pdf#page=7).
A basis vector is the sum of all \(a\)-sets containing a fixed
ballot set \(B=\{b_1<\cdots<b_h\}\), \(b_i\ge2i,\ h\le a\).
The same index at \(a+m\) gets multiplier
\(\binom{a-h+m}m\) by counting intermediate sets. For completeness
the basis follows by induction on \(N\). Below the middle, separate
sets containing the last point. Columns avoiding it give the
basis on the rows avoiding it, and columns using it give the
basis on the remaining rows. For \(N=2a\) the first block is
on \(N-1\) points at size \(a\). Complement those rows. Containment
becomes disjointness, the sum modulo two of the containment columns
over all subsets of \(B\). These are ballot, giving a triangular
change from size \(a-1\). This proves the middle step too, starting
at size zero. All degrees used here are below the middle or at it.
Indeed total degrees up to \(2D+2t\) suffice, and the number of
singles plus twice the target pair degree is at most that total,
less than the number of symplectic pairs even on the fibre.

The multiplier is odd exactly when \(a-h\) and \(m\) have disjoint
one-bits, by binary expansion. Thus in the degrees used here

* the kernel of multiplication by \(\omega_{M-1}\) is the sum
  of the images of the \(\omega_{2^{i-2}}\), \(2\le i<t\).
  A killed index has some such bit set in \(a-h\), so subtracting
  that bit gives its preimage.
* the common kernel of those individual multipliers is the image
  of \(\omega_{M-1}\). Now all those bits are set.

Consequently any Boolean polynomial of degree at most \(s\le t\)
vanishing on \(Z_t\) is a sum \(\sum C_i L_i\) with
\(\deg L_i\le s-2^{i-1}\). Multiply by \(I\) and apply the first
kernel assertion to its leading term, then subtract the indicated
multiples and descend in degree. Dually any polynomial of degree
at most \(D+t\) supported on \(Z_t\) equals \(I L\) with
\(\deg L\le\deg(I L)-D\) for a nonzero product, by applying the
second assertion to its leading term. Both arguments work on a
fibre. For the fibre claim multiply the given polynomial by \(I\).
It is supported on the fibre even in the full cube, so factors as
the coordinate product times a polynomial on the remaining variables
of degree at most \(D+s-b\). That polynomial is supported on
the surviving part of the fibre. The dual assertion there proves
the claim. For \(t=2\) this is just Boolean factorization.

Finally let \(S'\) be another lift and \(E=S'-S\). It is even
everywhere and zero modulo \(M\) on \(Z_t\). For \(s=3,\ldots,t-1\)
suppose \(2^{s-2}\mid E\) everywhere. Then \(E/2^{s-2}\bmod2\)
has degree at most \(s\), by the coefficient divisibilities and
integer Boolean inversion. It vanishes on \(Z_t\). Use the first
assertion just proved and subtract from \(E\)
\[
                 2^{s-2}\sum_{i=2}^{t-1}
                     \binom S{2^{i-2}}\widetilde L_i .
\]
Tildes lift binary coefficients to integers. This subtraction
preserves the divisibilities by the binomial estimate. On \(Z_t\)
it is zero even modulo \(2M\), since the binomial is divisible
by \(2^{t-i}\) and a term can occur only for \(s>i\).
It raises the global divisibility by one step. At the end
\(E/M\bmod2\) is of degree at most \(t\), is zero at the origin
and gives the difference of the two proposed next bits on \(Z_t\).
This proves the lemma. \(\square\)

## From prime averages to a joint history

Take \(L=\log\log X\) and \(\eta= (4J+16)(1+L/k)\log k\).
Call positions with \(\log\log p\le\eta\) small, the others tail.
Call positions past \(2\eta\) late. The initial data specify these
three ranges and the first colours in increasing order. As in the
[size cuts for the cubic](HECKE_EXACT_SIXTEEN.md#which-prime-averages-are-needed),
all but \(O_{C,J}(\log k)\) positions are late, with a small pivot
when needed, except with probability \(o(1)\). Indeed the cutoffs
are \(o(L)\) and the harmonic sample has \(O_{C,J}(\log k)\)
expected positions below the second cut and \(\gg_J\log k\)
expected colour-one positions below the first cut in the two-colour
case. The bounded reweighting and single completion prime there
give the same conclusion here. A pivot permits identifying the
other \(n\) coordinates with \(K\). Tail weight always counts
nonpivot tail coordinates.

Write \(f_t(x)={\bf1}_{Z_t}(x)(-1)^{B_t(x)}\), extended by zero.
Fix initial data meeting the size cuts. For a set \(I\) of \(t\)
distinct tail positions with \(x_I=1\), the expectation of \(f_t(x)\)
times any product of bounded weights, each of modulus at most one
and omitting at least one active prime in \(I\), is at most
\(\exp(-c k^{2J+7})\) in absolute value. Include the initial data
indicator with the **original** denominator. This is the
[one-block estimate (8)](HECKE_GROWING_PAIRINGS.md#uniform-estimate-on-a-face)
with minimum active log size \(e^\eta\). Pivot use is fixed on
the stratum. Individual colour and range tests are permitted for
\(t\ge2\). Weights missing the same prime combine into one.

At every step omit conditioning atoms of mass below
\(\exp(-k^{J+2})\). Their total mass is negligible even relative
to \(2^{-O(n^2)}\). Indeed (1) bounds the number of histories,
including any specified subtable of the current step, by
\(2^{O_J(k^J)}\) including the initial data. At step two, in
every nontrivial character of the off-diagonal tail coefficients
of \(Q\), choose a selected pair. Only evaluation at that pair
uses both primes. Thus these coefficients are jointly fair up
to exponentially small error, retaining all other coefficients.
More precisely one may condition on the other coefficients and
initial data, with the atom cut above, by expanding the indicators
on singletons and pairs. In particular the polar rank exceeds
\(n/3\) with high probability. Use the alternating matrix count
in the [joint restriction proof](HECKE_EXACT_SIXTEEN.md#restrictions-to-a-list-of-spaces).
An \(o(n)\)-codimension restriction loses at most \(o(n)\) rank.

Fix a whole earlier history with this rank. For a sum of evaluations
on \(Z_t\) write \(\lambda\) for the corresponding functional on
\(\mathcal B_t(K)\). The coset lemma says that different expressions
for the same functional differ in their signs by a **known** factor
on this history. If \(\lambda(x_I)=1\) for some \(t\) distinct
tail coordinates, the mean of the sign on this atom is
\(O(\exp(-c' k^{2J+7}))\). To see this, delete the all-ones fibre
of \(I\).

1. Earlier histories can be tested using only evaluations outside.
   At each earlier step \(s\) the difference from the prescribed table
   is a degree at most \(s\) restriction by the lemma (at step two
   directly). Since \(s<t\), that difference must vanish if supported
   on the deleted fibre. Induct starting with the entire quadratic.
2. On \(Z_t\) the kernel of restriction to the outside, for degree
   at most \(t\), is spanned by \(x_I\). Thus \(\lambda\) equals
   one inside evaluation plus outside evaluations on this space.
   An inside point exists by the nonzero value of \(\lambda\).
   This is elementary duality, subtracting an evaluation that agrees
   on the kernel and extending the remaining functional from the
   image of the outside restriction.
3. Use \(f_t\) for that inside point and group all the outside
   tests as legal weights, checking prescribed bits only where
   prescribed to be available. Unavailable signs may be extended
   arbitrarily with modulus at most one in the outside weights.
   All the optional short words in the theorem are outside too.
   Divide by the atom probability.

To finish the proof of universality, the distinct tail products of
degree \(t\) span \(\mathcal B_t(W)\). After deleting \(t-1\)
tail positions the remaining coordinates still span \(W^\vee\),
by the weight condition. Express a monomial as a product of \(t\)
linear forms, repeating factors by Boolean idempotence. Expand one
factor at a time avoiding positions already used. Thus every
nontrivial character on the image in (2) cancels. There are only
\(2^{O_J(k^J)}\) characters to sum. Fourier inversion gives (2),
including consistency on its entire domain. At step two the same
argument uses the independent tail pairs. The coset lemma on \(W\)
makes (2) depend only on the earlier history on \(W\). The model
has precisely that transition because we can condition first on
coefficient precision and then forget it. Successive coupling,
charging the probability of discarded arithmetic histories just once
per height, proves the joint statement.

For a concrete dimension bound choose a random kernel of
\(h=1+\lceil (J+2)\log_2 n\rceil+\#\{\text{small positions}\}\)
binary checks on \(K\). The union bound on words of tail weight
less than \(J\) costs \(O_J(n^{-3})\). The probability that any
fixed nonzero coordinate functional is in the check span is at
most \(2^{h-n}\). This includes the pivot functional when another
colour-one prime occurs, as happens with high probability in the
two-colour sample. Hence suitable choices exist using only the
initial data. For unrestricted prime count use
[concentration at \(\delta L\)](HECKE_GROWING_PAIRINGS.md#typical-conductors-and-the-meaning-of-a-cube)
with \(\delta=1/384\) or \(1/192\) as appropriate. All conclusions
involving the observed \(k\) below have this same interpretation.
\(\square\)

## Why the small primes can be kept in the counts

Pure tail tests leave a possible ambiguity. Two rows can be equal
on every large prime yet differ at small primes. We need an average
for their **difference**, followed by a check that a suitable pair
of survivors actually exists when one conditions on earlier bits.

**Lemma (One small displacement).**
Let \(u\ne0\) be supported on small nonpivot coordinates. Suppose
\(x\) uses only tail coordinates and \(x_I=1\) for \(t-1\)
distinct late positions, \(3\le t\le J\). Then
\(f_t(x)f_t(x+u)\) has the same weighted saving as the one-block
estimate above, with these \(t-1\) active primes.

**Proof.** We spell out the change to the [height-three comparison](HECKE_EXACT_SIXTEEN.md#the-mixed-difference).
Let \(D\) represent \(u\) as a squareclass, including its possible
pivot. Its log size is \(O_{C,J}(e^\eta\log k)\). Use the two curves
\(A,A^{(D)}\) and the restriction of \(A\) from
\(\mathbb Q(\sqrt D)\), all with the common twist represented by
\(x\). The possible shared pivot causes no change to the comparison
isogeny. It can be absorbed as a fixed twist on the three objects.
The sum-and-difference isogeny has adjoint composite \([2]\).
By [the orthogonal comparison (*)](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex),
using [Morgan–Smith, Theorem 1.3(ii) and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5),
the sum of the two bits on their common domain is a height
\(t-1\) form on the restriction, evaluated on lifts orthogonal
to the kernel of coordinate sum. This needs no full survival on
that restriction. It applies to squareclasses since the isogeny
uses only the ratio character.

Partition by all earlier forms through \(t-2\) on this list. The
two remaining availability tests are height \(t-1\) conditions
on the curves. Adding a form pulled back by coordinate sum on
the restriction preserves the tests and the orthogonal choices
and can reverse the sign by taking value one on the plane.
Extend by zero on formal tuples with impossible lifts. Fourier
expansion of this function of the last forms therefore uses only
characters nontrivial under the full translation. This is the first
comparison of the one-block proof, performed **before** averaging.
In particular we have not inserted a separate unrestricted
height-\((t-1)\) sign as a weight.

Now use the [box proof of (8)](HECKE_GROWING_PAIRINGS.md#uniform-estimate-on-a-face)
on the \(t-1\) active positions. For clarity, after each of
\(t-2\) Cauchy–Schwarz steps a new pair of primes gives a new
quadratic direction. Include both twists and the new restriction
for each previous object. The same orthogonal calculation makes
the product odd under the enlarged translation, so all surviving
characters see every direction. Diagonals and collisions have
the same bounds as there. Here are the uniformity checks for the
initial direction \(D\).

* A prime dividing \(D\) other than the pivot interchanges just
  its own two coordinates, as does a prime in each new comparison
  pair. All directions split at the original places. The
  augmentation filtration has bounded length depending only on
  \(J\). At every extra prime the residual graded piece has zero
  local cohomology in degrees zero through two. Allowing all these
  primes does not enlarge global degree-one cohomology of the
  graded piece, by local vanishing and inflation. Exactness then
  bounds the dimensions on the list uniformly as in
  [P14, the moving lists](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex).
* In the final first-pairing calculation keep the common inactive
  tail multiplier in the moving twist. It affects only constants.
  At defining primes the extra term pairs the varying unit with
  a fixed local character, by the
  [local coboundary calculation](HECKE_OVERLAPPING_CUBES.md#reciprocity-on-every-subspace).
  For each reading their product uses a single quadratic character.
  Thus degree remains bounded. For largest duplicated scale \(P\),
  log discriminants are \(O_J(\log P)\), since
  \(\log D+\log p_{\rm pivot}=o(\log P)\) when a pivot occurs.
  Here and below constants may depend on \(C\).
* The nested commutator of the first-form proof uses private inertia
  in each direction and the two dual residual evaluations. Their
  availability is unchanged by the quadratic fields. The product
  of inertia differences is the group norm on the full restriction
  and zero on each shorter one. The final commutator reverses the
  selected character while fixing eligibility and the quadratic
  labels. Every contributing irreducible constituent therefore
  sees the inertia in the largest duplicated box. Pass to its
  faithful quotient. By [Lemke Oliver–Smith, Definition 1.8 and
  Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3), with
  sufficiently small fixed parameter for this degree and discriminant
  bound, at most \(O(P^{1/4})\) fields are exceptional. Each has
  boundedly many ramified primes of that scale. The remaining
  final interval sums save \(\exp(-c_J\sqrt{\log P})\) relatively,
  exactly as in the [faithful quotient estimate](HECKE_GROWING_PAIRINGS.md#the-saving-in-a-box).
  The last scale is at least \(P\) and exceeds the required fixed
  power of the log discriminant.

Taking boundedly many roots and summing boxes with the same
\(O_{C,J}(k^{t-1})\) mass bound proves the saving. \(\square\)

### Keeping enough pairs after conditioning

Identify the small nonpivot space with \(H\) and its coordinate
complement with the tail. Call a history before step \(t\ge3\)
regular if the initial cuts and atom bounds up to then hold, the
tail polar rank exceeds \(n/3\), and the following reserves hold.
For every \(0\ne u\in H\), and every set \(J'\) of at most \(J\)
late positions, there are at least \(c_t 2^{n-\dim H}\) tail
words \(x\) with all these positions one and \(x,x+u\in Z_t\).
Choose \(c_3=2^{-J-4}\), \(c_{t+1}=c_t/8\).

On a regular history let \(\lambda\) be a sign test as before.
Besides pure tail detection, we now have cancellation if all
pure tail \(t\)-values vanish and, for \(t-1\) distinct late
positions \(I\),
\[
 \lambda(x_I)=0,\qquad
             u=(\lambda(x_I x_h))_{h\ {\rm small}}\ne0.        \tag{3}
\]
Indeed pick a reserved pair for \(I,u\). On the kernel of deletion
of this fibre, spanned by \(x_I\) times affine functions by the
lemma, the two evaluations sum to \(\lambda\). All outside factors
omit an active position. Check the prescribed earlier bits outside
the fibre. Through \(t-2\) this suffices. At \(t-1\) the only
possible discrepancy is a multiple of \(x_I\) on \(Z_{t-1}\).
The indicator in \(f_t(x)f_t(x+u)\) forces the prescribed zero
at \(x\), removing that last ambiguity. The small displacement
lemma gives the same exponential conditional cancellation.
Here we do not condition on optional current-step short words.

**Proposition (Pair reserves on live lists).**
We give a relative probability check because a typical-history
argument alone would not justify the threshold below. Fix a
bounded list of linear spaces in direct sum \(U\), \(\dim U=o(n)\),
with minimum nonzero tail weight at least \(J\). Include the
empty list. At step two require the quadratic to vanish on the
listed spaces. At each subsequent step require the same for the
next bit. Under these successive tests, keeping regularity costs
a factor \(1-o(1)\) **relative to the product of the uniform
restriction probabilities**. More explicitly if the dimensions
are \(d_i\), the probability of success through \(s\) and the
regular cuts before all steps through \(s\) is
\[
           (1+o(1))2^{-\sum_i\sum_{t=2}^s m_t(d_i)},\qquad
           m_t(d)=\sum_{a=1}^t\binom da .                       \tag{4}
\]
Spaces here may be chosen by initial stratum, with the same
dimensions. The estimates on each stratum use its original mass,
discarding the global negligible atoms. The relative assertion
after summation uses strata of total mass \(1-o(1)\).
We can impose the next regular cut too if \(s<J\).

At step two the tail pairs span all restrictions simultaneously
by the factor expansion and projection onto summands. The
condition costs \(\sum_i m_2(d_i)=o(n^2)\) bits independently
of every retained coefficient. The tail rank cut loses
\(2^{-\Omega(n^2)}\) before these conditions, hence still has
negligible cost. With high probability every nonzero small word
has polar image of tail weight greater than \(J\). This last cut
uses only retained coefficients, so its original \(o(1)\) loss
is multiplied by the same restriction probability. To verify the
unconditioned cut, the existence of a word of weight \(O_{C,J}(\log n)\)
with polar image of that weight is permutation invariant. Use the
[polar and pivot laws](HECKE_SELMER_ORIGIN.md#removing-the-first-bit-restriction)
as in [the exact cubic proof](HECKE_EXACT_SIXTEEN.md#which-prime-averages-are-needed).
For a uniform alternating matrix a specified nonzero word has image
uniform in its perpendicular hyperplane. The union bound costs
\(2^{-n+O_{C,J}(\log^2 n)}\). Thus the equation
\(Q(x+u)+Q(x)=0\) cuts the chosen tail fibre in half. The
quadratic on that slice has rank at least \(n/3-2(J+1)\), so
half its values up to exponentially small error are zero, by
squaring its sign mean. This gives the first reserves.

At step \(t\ge3\), conditional on any regular earlier history
with the listed spaces alive, the prescribed restrictions cost
\(\sum_i m_t(d_i)\) bits, up to negligible relative error. Indeed
the restrictions of the actual bits are in \(\mathcal B_t\)
by overlap reciprocity and pure tail tests detect all nontrivial
characters. This alone proves the transition cost. To propagate
reserves, take two tail words \(x,y\) from a reserved set. Except
for a fraction \(2^{-\Omega(n)}\) of ordered pairs,

* \(U+\langle x,y\rangle\) is direct with minimum nonzero tail
  weight at least \(J\),
* each word has at least \(J\) late positions missing from the
  other.

For the first exclusion count words at tail distance below \(J\)
from a projection of \(U\), for \(x,y,x+y\). For the second,
the chance of fewer than \(J\) private late positions for independent
uniform tail words is at most \(n^{O_J(1)}(3/4)^{n-O_{C,J}(\log n)}\).
Restriction to a reserved set costs a bounded factor.

For the remaining pairs the four next bits at \(x,x+u,y,y+u\)
are jointly fair to exponential accuracy even after the listed
tests. In a character including those tests, pure tail products
see \(x,x+u\) as one point and \(y,y+u\) as one point. By
the first exclusion and projection they detect every nontrivial
list character or odd selection in either pair. Otherwise a
nonempty choice of whole pairs is detected by (3), taking private
positions of a chosen pair. Fourier inversion proves the claim,
since there are only \(2^{O_J(n^J)}\) characters. The same proof
works with one pair. Thus the fraction of the reserve surviving
in pairs has mean \(1/4+o(1)\) and variance \(2^{-\Omega(n)}\).
Chebyshev and a union bound over polynomially many reserves work
at each step. The tiny atom exclusions cost at most
\(2^{O_J(k^J)}\exp(-k^{J+2})\) in the original measure, negligible
also relative to (4). This proves the assertion and in particular
regularity with high probability.

## Fluctuations on the whole cube

**Theorem (Successive exact counts).**
Write \(R_t=|Z_t|\) and \(N_t=R_t-R_{t+1}\). Thus \(N_t\) counts
the rank-zero twists with exact two-primary Tate–Shafarevich group
\((\mathbb Z/2^t)^2\), by the [radical argument](HECKE_EIGHT_COUNT.md#which-twists-count)
with \(t\) in place of three. For every fixed \(J\ge3\),
\[
 \frac{N_t}{2^n}\xrightarrow{\Pr} 2^{1-t}\quad(2\le t\le J),
 \qquad
 \left(\frac{2N_t-R_t}{\sqrt{R_t}}\right)_{3\le t\le J}
       \Longrightarrow \mathcal N(0,I_{J-2}).                 \tag{5}
\]
Each innovation is asymptotically standard normal conditionally
on the entire earlier history, in probability. In particular
the Gaussian vector is asymptotically independent of the preceding
quadratic count fluctuation, with the latter's parity-dependent
law as in [the quadratic imbalance theorem](HECKE_SELMER_ORIGIN.md#counting-exact-primary-groups-in-the-whole-cube).
The centring in (5) is random. The raw counts need not be
independent or Gaussian.

**Proof.** The quadratic rank gives \(R_3\sim2^{n-1}\) in
probability. At a fixed subsequent step condition on a regular
history with \(R_t\gg_J 2^n\). Expand any fixed moment of the
normalized sum of minus the signs on \(Z_t\). The following
extends the [three-column argument](HECKE_EIGHT_COUNT.md#why-only-paired-rows-contribute-at-leading-order)
of the exact-eight count, related to
[Dalzell et al., Appendix C, Theorem 8](https://arxiv.org/pdf/1805.05224#page=27)
for uniform cubics.

Use \(s\) rows and columns \(c_i\in\mathbb F_2^s\).
For a tuple escaping the pure tail tests the sum of entries
of every product of \(t\) distinct tail columns is zero.
Take a basis among late columns, remove its positions and
repeat, taking \(t\) bases in all. Their spans are nested.
On the final span \(L_0\) the same multilinear test vanishes
even with repetitions by using one basis per slot. Thus
\(L_0\subseteq L_0^\perp\). If its dimension is below \(s/2\),
there are at most \(2^{n\dim L_0+O_{s,C,J}(\log n)}\) tuples,
by specifying the exceptional positions, their columns and
the span. This is negligible after normalization.

At equality the span is self-dual and closed under pointwise
products, by the trilinear test obtained by repetition. It
contains the all-ones vector by even weight. Hence it consists
of all vectors constant on classes of a partition, since
class indicators are products of words or complements.
The classes are even and number \(s/2\), hence are pairs.
Every tail column belongs to this same span by testing it
against \(t-1\) copies of an arbitrary element using bases
avoiding its position. The values on late \((t-1)\)-products
therefore vanish. For every small column, test it against
\(t-1\) distinct late columns. The result is zero by (3)
for an escaping character. Repeating the basis argument puts
that column too in \(L_0\). Thus the rows are paired as
**actual twists**. This last step would fail with pure tail
tests alone.

Paired tuples have sign one. Their normalized count tends to
\((s-1)!!\) for even \(s\), with collisions of pairs costing
\(O_s(1/R_t)\), and is zero for odd \(s\). All detected signs
together contribute at most \(2^{ns}\exp(-c' k^{2J+7})\).
The normal law is moment determinate. This gives the conditional
limit uniformly under the stated size bound. Since
\(R_{t+1}=(R_t-(2N_t-R_t))/2\), the size bound propagates in
probability and \(R_t/2^n\to2^{2-t}\). Successive conditioning
of bounded characteristic functions gives the joint assertion.
\(\square\)

## The exact threshold at every fixed height

**Theorem (Largest surviving spaces).**
Fix \(j\ge3\), take \(J=j\) and put
\[
 g(d)=\sum_{t=2}^j m_t(d),\qquad
 b_j(d)=d+g(d)/d,\qquad d_*=\max\{d\ge1:b_j(d)\le n\}.
\]
Write \(M_j\) for the largest dimension of a linear subspace
contained in \(Z_{j+1}\) and \(L_d\) for the number of such
\(d\)-spaces. Then

* if \(b_j(d_*)<n\), \(M_j=d_*\) with probability tending to one.
* if \(b_j(d_*)=n\), \(L_{d_*}\) tends in total variation to
  \(\operatorname{Poisson}(\mu)\), where
  \(\mu=\prod_{i\ge1}(1-2^{-i})^{-1}=3.4627466\ldots\).
  The corresponding spaces are in direct sum with high probability.
  The maximum is \(d_*\) or \(d_*-1\) with probabilities tending
  to \(1-e^{-\mu}\) and \(e^{-\mu}\), respectively.

The alternatives refer to the indicated subsequences of prime
counts. Infinitely many dimensions are critical at each fixed
height, for instance \(d\equiv1\bmod j!\) gives integral \(b_j(d)\).
At height three this recovers the [16-Selmer theorem](HECKE_EXACT_SIXTEEN.md).
At height four the plane must lift to **32-Selmer**, and
\[
                     b_4(d)=\frac{d^3+2d^2+47d+46}{24}.
\]
Thus \((d,n)=(5,19),(7,34),(11,89)\) are critical sizes.
These small inputs illustrate the rounding rule, without claiming
that the limiting probabilities are accurate there.

**Proof.** We supply the changes to the
[direct-sum count](HECKE_EXACT_SIXTEEN.md#counting-dependencies).
Use \(d=d_*+O(1)\), hence \(n\sim d^{j-1}/j!\). Condition on the
common regular event through the start of step \(j\). Consider a
fixed number of \(d\)-spaces \(W_i\) with span \(U\) of dimension
\(D_0=O(d)\). Write \(r_t\) for the rank of restriction of
\(\mathcal B_t(K)\) to the list. Let \(b\) be the dimension of
the span in \(U\) of words of tail weight below \(j\).
Set \(\ell=\log n\).

For each initial stratum the probability of joint success and
regularity, using the original denominator, is at most the
stratum mass times
\[
  2^{-\sum r_t+O_{C,j}(\ell^2(1+D_0)^{j-2}+\ell b^{j-1})}.    \tag{6}
\]
The implicit constant can also depend on the list length.
Omit the loss when \(b=0\). Negligible additive errors of size
\(O(\exp(-c k^{J+2}))\) are allowed throughout. For direct sums
with \(b=0\) the matching main term after averaging is (4).

To prove the bound, take the stages in order on live lists and
regular earlier histories. At step two use the fair tail pairs.
At later steps a character of the restrictions induces a functional
\(\lambda\) on ambient polynomials, with a possible fixed sign.
Fourier inversion needs only the number of such functionals
escaping cancellation. Each has fraction \(2^{-r_t}\) of the
list characters. There is no need to specify the carry on a list
when the restrictions have dependencies.

For \(b=0\) the distinct tail products span by expansion.
Otherwise the union \(E\) of tail supports of the short words has
size at most \((j-1)b\), by taking a basis of them. For
\(3\le t\le j\), pure tail \(t\)-values of an escaping functional
are zero. Given \(t-1\) distinct tail indices \(I\), the word
\((\lambda(x_I x_h))_h\) belongs to \(U\) because the functional
is a sum of point evaluations there. Its tail is supported on
\(I\), with entries \(\lambda(x_I)\) on \(I\). Hence that bit
vanishes unless \(I\subseteq E\). When \(I\) is late and this
bit vanishes, (3) kills the mixed values with one small position.
This leaves \(O_{C,j}((1+\ell)b^{t-1})\) bits for the exceptional
sets. Degree \(t\) products with at least two nonlate positions
require \(O_{C,j}(\ell^2(1+D_0)^{t-2})\) bits, by fixing two such
positions and reading the remaining polynomial on \(U\).
Shorter products with one small position and all products through
degree \(t-2\) fit this bound too. Step two loses at most
\(O_C((1+\ell)D_0)\) bits when \(b>0\), counting linear terms
and products with a small factor. Multiplying the successive
bounds proves (6).

Average orientations in each initial stratum. For a uniform
orientation the chance of \(b\ge a\) is at most
\(O(1)2^{-a(n-D_0-O_{C,j}(\log n))}\), by containing \(a\)
independent short words from the polynomial-size list.
For \(b\ge1\) the loss in (6) is \(o(nb)\) uniformly since
\(D_0=O(d)\), \(n\asymp d^{j-1}\). Thus exceptional orientations
cost \(o(1)\) relatively. This averaging counts subspaces and
requires no symmetry of the prime sample. For direct sums the
lower estimate (4) applies uniformly on the other orientations,
since only the initial small-word polar cut can have nonuniform
cost by stratum and it is independent of the prescribed tail-pair
tests up to the stated errors. The discarded atom bounds tolerate
all \(2^{O(n^2)}\) lists.

Consequently for \(I_m\) counting ordered successful direct
\(m\)-tuples, \(\mathbb E I_m\sim\nu^m\) at each fixed \(m\),
where \(\nu={n\brack d}_2\,2^{-g(d)}\sim\mu\,2^{d(n-b_j(d))}\).
For the first dependent extension by a distinct \(W\) put
\(a_i=\dim(W\cap W_i)\) and
\(v=\dim(W\cap\sum W_i)-\sum a_i\). The rank loss from the full
\((m+1)g(d)\) is at most
\[
                        (j-1)v+\sum_i g(a_i).
\]
Indeed degree one loses \(v+\sum a_i\) at each stage. For each
higher graded piece the dual is exterior inclusion. Contract a
sum of tensors on the \(W_i\) lying in the exterior power of \(W\)
against any linear form killing \(W\). Independence of the
positive-degree summands forces each contraction to vanish, so
each component lies on \(W_i\cap W\). Summing the graded ranks
bounds actual rank from below. By counting the \(a_i\)-spaces,
then \(v\) more dimensions in the sum modulo them and requiring
containment in \(W\), the probability cost is at most
\[
 O_m(1)2^{\sum_i a_i(d-a_i)-(\sum_i a_i)(n-d)-v(n-(m+1)d)}.
\]
For \(b_j(d)\le n\), after crediting the lost tests, each positive
\(a=a_i<d\) saves at least
\[
             a\left(g(d)/d-g(a)/a-(d-a)\right)=\Omega_j(n)
\]
bits. In fact \(g(s)/s\) is a polynomial with leading term
\(s^{j-1}/j!\). Its divided difference between \(d\) and \(a\)
is at least \(c_j d^{j-2}\) for large \(d\), uniformly. A positive
\(v\) also saves \(\Omega(n)\). There are polynomially many
patterns. Hence
\(\mathbb E[(L_d-m)I_m-I_{m+1}]=o(\nu^{m+1})\).

Now \(b_j(d)\) has denominator dividing \(j!\), so strict
inequalities send \(\nu\) to zero or infinity. Use the first
moment above and the second moment below, with heredity. At
equality the [generating-function argument](HECKE_EXACT_SIXTEEN.md#finishing-the-proof)
applies verbatim. Indeed the derivative of
\(\mathbb E[I_m z^{L_d-m}]\) differs from the next function by
\(o(1)\) uniformly on \([0,1]\), ignoring zero terms. Integration
from one gives the exponential series with limiting remainder
bounded by \(\mu^r/r!\) after \(r\) steps. Tightness gives total
variation and the first-dependent bound gives directness.
Removing the common regularity cut costs \(o(1)\) in probability.
\(\square\)

## A test distinguishing the model from independent binary polynomials

On any nonsingular \(2^t-2\) dimensional linear slice of \(Q\)
with \(t\ge3\), sum \(B_t\) over the surviving points of that
slice. The answer is **one** by the [lowest count bit](HECKE_EIGHT_COUNT.md#a-finite-count-congruence-at-every-height).
Every polynomial of degree at most \(t\) alone would give **zero**.
Indeed the survivor indicator has degree at most \(2^{t-1}-2\)
and \(t+2^{t-1}-2<2^t-2\). Every monomial of less than full
degree sums to zero. Thus dropping the carry would put the next
table in the wrong coset at **every** height from three on.
The rank condition in the universality proof supplies such slices
with high probability for every fixed \(t\).

## Every allowed history in one arithmetic sample

Call a history on \(d\) labelled directions admissible at height \(j\)
if some choice of coefficients in (1) with \(J=j\) produces it.
This is a finite test on a proposed list of nested sets, independent
of arithmetic existence. Equivalently, on words still alive require
the successive congruences \(S(x)\equiv 2^{t-2}B_t(x)\bmod 2^{t-1}\).
These are linear congruences in the integer coefficients with the
indicated divisibilities. They test even low-rank and very atypical
target histories.

**Theorem (Simultaneous realization).**
Let \(U_j\) be the largest dimension in which **every** admissible
history occurs by an injective linear substitution into the same
sampled \(K\). Then \(U_2/n\to1/2\) in probability. For each fixed
\(j\ge3\), with high probability,
\[
 \begin{array}{ll}
 d_*-O(\sqrt{d_*})\le U_3\le M_3\le d_* & (j=3),\\
 d_*-1\le U_j\le M_j\le d_* & (j\ge4\text{ fixed}).
 \end{array}                                                     \tag{7}
\]
Here \(d_*\) uses the indicated height. In particular the sharp
leading constant is \((j!)^{1/(j-1)}\) on the scale \(n^{1/(j-1)}\)
for \(j\ge3\). All dimensions below a successful one work by
ignoring extra variables. At an equality size \(b_j(d_*)=n\)
for \(j\ge4\), the event \(L_{d_*}=0\) forces \(U_j=d_*-1\)
up to a vanishing exception. We do not decide whether a surviving
space at the endpoint suffices for universality.

One application is simultaneous prescription of the first failure
and hence the exact rank-zero primary group at **every stopped
vertex** of any such target, with the same prime supply for every
target. Continuing vertices impose only finite Selmer conditions.
The embeddings may differ between targets. For example, take
\(S=x_1+2x_2+4x_3\) through height four. The eight twists split
into four exact \((4,4)\), two exact \((8,8)\), one exact
\((16,16)\) and the original curve. This and all other admissible
patterns on three directions occur together with high probability.

For comparison, [Kazhdan–Ziegler, Definition 1.1(4) and Theorem 1.4](https://arxiv.org/pdf/1902.00767#page=2)
study universality by affine restriction of field-valued polynomials
under a high nonclassical rank hypothesis. Their opening convention
requires degree below the field size. Here the maps are linear
injections, the control polynomial has values modulo a power of two,
and we need a dimension bound with the leading constant. We give
the probabilistic argument.

**Proof.** The all-zero target gives \(U_j\le M_j\). For the
lower bound take the logarithmic-codimension subspace of the
universality law. In dimension \(N=n-O_{C,j}(\log n)\) it suffices
to prove the result for (1), since containing every history is one
event of the visible table. In this model we prove the stronger
conclusion of containing every **polynomial** (1), with all
coefficient digits. We do not transfer the latter assertion about
unobserved arithmetic lifts.

Here is the amplification step. Reserve several disjoint copies of
the target domain. For each pair of copies use the same free space
to vary a graph of maps. The coefficients involving **both** copies
are private to the pair. Even pairs sharing one copy then give
independent trials after the other coefficients have been exposed.

Fix \(j\ge3\), \(d\sim(j!n)^{1/(j-1)}\). Set
\(r=\lceil B\sqrt d\rceil\) with \(B\) a sufficiently large
constant. Use \(r\) coordinate blocks \(V_i\) of dimension \(d\)
and a common space of dimension \(N-rd\). Expose the entire
quadratic \(Q\). With high probability the common space contains
a subspace \(V\) of dimension \(m\ge N-rd-O(\log n)\) with
nonsingular polar form, by the alternating matrix count. Use this
same \(V\) throughout. We require
\[
                       m-b_j(d)\ge n/d .                       \tag{8}
\]
For \(j\ge4\) take \(d=d_*-1\). The gap between consecutive
\(b_j\)'s is \((j-1+o(1))n/d\) and \(d^{3/2}=o(n/d)\).
For \(j=3\) take \(d=d_*-\lceil B'\sqrt{d_*}\rceil\) with \(B'\)
sufficiently large in terms of \(B\), using
\(b_3(d)=(d^2+9d+8)/6\). These choices give (8).

Expose also all coefficient digits supported on the common space
and at most one block. Ignore terms meeting three or more blocks.
For each block pair \(i,l\) consider the embeddings
\[
              x\longmapsto (Lx,x,x)\in V\oplus V_i\oplus V_l
                                                              \tag{9}
\]
and fix a target polynomial \(T\). The shared data determine the
condition that (9) gives \(T\bmod2\). Completing the quadratic
on \(V\) turns this into
\[
                  Q|_V((L+L_0)x)=q(x)
\]
for a fixed linear map \(L_0\) and a zero-constant quadratic
\(q\). Indeed the polar form represents each cross functional,
and \(Q|_V(L_0 x)\) is absorbed into \(q\). Use only \(L\) with
\(L+L_0\) injective.

There are \((1+o(1))2^{md-m_2(d)}\) such maps, uniformly.
After fixing their restriction to any \(a\)-space, the number
of completions is at most
\((1+o(1))2^{m(d-a)-m_2(d)+m_2(a)}\).
To see both estimates, extend a basis starting with the fixed
space. After \(i\) independent images, the next one has \(i\)
independent polar conditions, then one quadratic value on the
affine slice of rank at least \(m-2i\). Remove at most \(2^i\)
dependent choices. The relative errors are exponentially small
since \(d=o(m)\). This argument also gives \(U_2\ge(1/2-o(1))n\)
at height two by using the nonsingular part of the full space
with no reserved blocks, taking for instance \(d=\lfloor m/2-\sqrt m\rfloor\).
The choice at each step is possible for every target. The upper
bound follows from the quadratic polar rank.

Put \(h(d)=g(d)-m_2(d)\). For an eligible map the private digits
hit \(T\) with probability \(2^{-h(d)}\). For a pair of maps
\(L,L'\), with \(a=\dim\ker(L-L')\), the joint probability is
\[
                       2^{-2h(d)+h(a)}.                        \tag{10}
\]
Here is the required surjectivity check. At precision \(2^{t-1}\),
\(3\le t\le j\), one can add \(2^{t-2}\) times any binary
monomial of degree at most \(t\) meeting both blocks, leaving
all previous digits unchanged. On the two graphs one can add
the same monomial of any positive degree up to \(t\) by using
the two identical projections, repeating a factor when necessary.
To vary the first graph alone, take a monomial vanishing on
\(D=\ker(L-L')\) in domain coordinates adapted to \(D\).
One factor is a linear form vanishing on \(D\), hence of the
form \(b(L-L')x\). Produce it by
\(b(v)+bL'(x_i)\) on the ambient variables. Use the remaining
factors on **both** copies, padding by repeats of domain factors
if necessary so that the total number of factors is at least
three and at most \(t\). Even a linear monomial works by repeating
that same domain form on both copies. Expanding yields only private
monomials. This gives arbitrary changes vanishing on \(D\), since
these monomials span that kernel. Binary forms on \(V\) extend
to the common space. Thus all pairs agreeing on \(D\) are
available at every digit. Any lower-digit carries already agree
there because the two maps coincide there. Independent fair
coefficient bits at successive precisions prove (10).

Let \(Y\) count hits in one block pair. For two independent
eligible maps the proportion agreeing on some \(a\)-space is
at most \(O(1)2^{a(d-a)-ma+m_2(a)}\) by the completion bound
and the Gaussian binomial count. Thus
\[
 \frac{\operatorname{Var}Y}{(\mathbb EY)^2}
 \ll \sum_{a=1}^d 2^{-a(m-d+a)+g(a)}
 \le 2^{-c_j n}.                                                \tag{11}
\]
For \(a=d\) use (8). For \(a<d\) use the divided difference
estimate in the threshold proof. The bound is uniform in all
exposed data satisfying the rank cut and in \(T\).

Conditional on the exposed data different block pairs use disjoint
coefficient digits. Chebyshev and independence bound the miss
probability by \(2^{-c_j n\binom r2}\). There are \(2^{g(d)}\)
possible targets, with \(g(d)\le nd\). Choosing \(B\) large
enough proves simultaneous coverage. The rank cut is charged
only once. This proves (7). \(\square\)

## Finite checks and scope

Run [the finite checker](hecke-slice-profiles/replay/check_lifting_universality.py)
with Python 3 and assertions enabled. It imports the binary rank,
mask and Gaussian-binomial routines from the
[16-Selmer checker](hecke-slice-profiles/replay/check_exact_sixteen.py).
The Python 3.12.3 run verifies 49 Bier bases and 4,686 images of
columns through twelve pairs, 129,024 weighted binomial coefficients
and 288 changes to integral lifts. It tests 72 fibre ranks on six
weighted polynomials at heights three and four, below the conservative
sufficient rank bound. Another 2,120 rank tests through three
domain variables check the two-graph restriction in (10) at
degrees three through five and the failure to separate distinct
graphs at degree two. On \(S=\sum x_{2i-1}x_{2i}\) the six-variable
and fourteen-variable controls give respectively 9 stops among 36
survivors and 945 among 3,132. In each case every allowed binary
perturbation has even sum there.

For a separate model check the mean of \(L_d\) in (1) is exactly
\({n\brack d}_2 2^{-g(d)}\). For two spaces meeting in dimension
\(a\) the second restriction repeats \(g(a)\) bits, by coordinates
adapted to the two spaces. Counting the intersections as in
[the cubic control](HECKE_EXACT_SIXTEEN.md#finite-controls-and-scope)
gives the following finite ratios from integer arithmetic.

| \(j\) | \(n\) | \(d\) | Mean | Second factorial moment divided by squared mean |
|---:|---:|---:|---:|---:|
| 4 | 19 | 5 | 3.355460 | 1.013258 |
| 4 | 34 | 7 | 3.435764 | 1.000007 |
| 4 | 89 | 11 | 3.461056 | 1.000000 |
| 5 | 36 | 6 | 3.408922 | 1.000001 |

These computations test algebra and the control model. They sample
no twisting primes. The arithmetic comparison uses the written
prime averages and the argument with a small displacement. The
height is fixed before \(X\) grows. The law of all marked prime
coordinates, and bounds uniform in growing height, remain separate
questions.
