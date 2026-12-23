# Two marked primes on the same 431 cube

There are two different independence questions. The two tables of
second pairings have **identical quadratic coefficients**. Yet on
the same varying twist, the two events of having rank zero and exact
two-primary group \((\mathbb Z/8)^2\) have joint frequency \(1/16\).
For this last assertion one can even fix the two primes in advance,
for example at 19417 and 2393. The common twist must have enough
moving primes. For all four twists together the sum of the third
bits has a fixed-field description whenever all four are defined.

Use \(A=[1,-1,1,-9,-8]^{(-17447)}\) and
[the first-zero population](HECKE_SELMER_ORIGIN.md#one-quadratic-polynomial)
\(\mathcal P\). Its primes are one modulo eight, nonzero squares
at \(431,73,79,239,743\), with \(X^3-X-8\) irreducible modulo the
prime and first lifting bit zero. Write \(A_m=A^{(m)}\). On this
plane use three outcomes for a product \(m\).

| Outcome | Pairing test | Arithmetic meaning |
|---|---|---|
| 4 | \(B_2(m)=1\) | Rank zero and exact \((\mathbb Z/4)^2\) |
| 8 | \(B_2(m)=0,\ B_3(m)=1\) | Rank zero and exact \((\mathbb Z/8)^2\) |
| \(16+\) | Both zero | The whole plane lifts to 16-Selmer |

The groups are two-primary Tate–Shafarevich groups by the
[radical criterion](HECKE_EIGHT_COUNT.md#which-twists-count).
The last row allows positive rank. All samples below are uniform
on squarefree products up to \(X\) with the specified number of
prime factors, \(L=\log\log X\), and fixed \(C>0\).

## Two fixed primes and one common twist

**Theorem (Simultaneous stopping at two fixed marks).**
Fix distinct \(a,b\in\mathcal P\). Draw \(m\le X\) with \(k\)
prime factors in \(\mathcal P\) outside \(\{a,b\}\). For
\(3\le k\le CL\) the limiting frequencies for \(am,bm\) are

| \(am\) down, \(bm\) across | 4 | 8 | \(16+\) |
|---|---:|---:|---:|
| 4 | \(1/4\) | \(1/8\) | \(1/8\) |
| 8 | \(1/8\) | \(1/16\) | \(1/16\) |
| \(16+\) | \(1/8\) | \(1/16\) | \(1/16\) |

With **two** moving primes the second bits are independent fair
bits in the limit. The union of the two opposite outcomes
\((8,16+),(16+,8)\) has frequency \(1/8\). The proof at that
size gives no split of the \(1/8\) between its two orientations.

When \(k\to\infty\), the displayed frequencies also hold in
probability **inside one sample**, replacing \(m\) by all
\(2^k\) divisors \(x\mid m\) and always using the same \(x\)
on both sides. Both limits hold without specifying \(k\) by
[concentration of the prime count](HECKE_GROWING_PAIRINGS.md#typical-conductors-and-the-meaning-of-a-cube)
at \(L/384\). The fixed exclusions preserve concentration by
the lower construction there. For a common maximum conductor
\(T\), use \(X=\sqrt{T/N(A)}/\max(a,b)\).

### Reducing to three cancellations

Use \(q_d(x)=B_2(dx)\), \(d=a,b\), and let \(s_d(x)\) be the
third sign \((-1)^{B_3(dx)}\) on \(q_d=0\), extended by zero.
By the [quadratic identity](HECKE_PRIME_PAIRING.md#reciprocity-on-all-subproducts)
\[
 q_a(x)+q_b(x)=t_a+t_b+\sum_{p\mid x}\big(M_{ap}+M_{bp}\big),
 \qquad t_d=B_2(d),\quad M_{dp}=B_2(dp)+t_d+t_p .             \tag{1}
\]
The increment is a fair fixed-field bit on \(\mathcal P\) by
[the difference law](HECKE_PRIME_DEPTH.md#the-limits-of-prime-labels).
This is an affine function with multiplicative sign up to a constant.

On the full product the sign in (1) has mean \(o(1)\). For detail,
distinguish a prime with log weights as in the
[product model](HECKE_SHUFFLED_GRAPH.md#a-distinguished-prime).
The fixed-field prime theorem cancels its sign conditionally on
the preceding draws whenever the completion range is at least
\(X^\epsilon\). Exclusions have log weight \(O_{a,b}(\log X)\).
The remaining boundary costs \(O_C(\epsilon+1/L)\). The model
applies also for fixed \(k\) by the same log bias, reciprocal
draws and product lower bound, with two primes removed. On the
divisors the mean is exactly zero unless every prime has zero
increment, an event of probability \(o(1)\) as \(k\to\infty\).
Indeed the first \(k-1\) independent harmonic draws have both
colours with probabilities tending to \(1/2\), before conditioning
of probability bounded away from zero.

For every other required mean use the following tests.

1. For a second sign \((-1)^{q_d(x)}\) use two active primes of \(x\).
2. For a single third sign \(s_d(x)\) use three. To restrict also
   to \(q_{d'}(x)=0\) or \(1\), insert the corresponding test on
   (1), since \(q_d=0\) on the support. Its sign factors prime by
   prime and so is an allowed weight.
3. For \(s_a(x)s_b(x)\) use two active primes and the mixed
   difference below.

The first two use the [one-block estimate (8)](HECKE_GROWING_PAIRINGS.md#uniform-estimate-on-a-face)
with \(d\) fixed in the inactive multiplier. To specify this
application, freeze the selected inactive primes and keep their
product times \(d\) in the common twisting variable. All primes
are admissible and none of the active or duplicated primes divide
this multiplier. It changes only the constants of the final first
forms, exactly as in the uniformity argument there. The additional
exclusions are fixed individual tests. Normalize using the
\(k\)-factor count outside \(a,b\), comparable to the unrestricted
count by [the lower construction](HECKE_GROWING_PAIRINGS.md#counting-products).
No probability of sampling either particular mark is divided out.

### Why the product of two third signs needs only two moving primes

Take \(D=ab\) and \(z=ax\), using squareclasses so \(Dz=bx\).
Use the [mixed difference calculation](HECKE_EXACT_SIXTEEN.md#the-mixed-difference)
with these data. Here is the specialization, including the shared
prime in \(z,D\). On the restriction of scalars from
\(\mathbb Q(\sqrt D)\) the first form is pulled back from
\(q_a+q_b\) by coordinate sum. When the bits agree the whole
space lifts and one can evaluate the second form on fixed preimages
of the plane basis. Denote the bit by \(c(z)\). When both bits vanish
it equals the sum of the two third bits. Thus
\[
 s_a(x)s_b(x)=\tfrac12\sum_{\epsilon=0,1}
       {\bf1}_{q_a=q_b}(-1)^{c(z)+\epsilon q_a(x)} .             \tag{2}
\]
The terms on the right cancel when both second bits are one.
[Overlap reciprocity](HECKE_OVERLAPPING_CUBES.md#reciprocity-on-every-subspace)
applies at \(a,b\), where the local cohomology vanishes.
In particular we retain the local first-form correction there.
[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374)
assumes local triviality at the excluded places. The extra local
calculation is necessary for these products.

Write \(p,q\) for the active primes with dyadic scales \(P\le R\).
Apply Cauchy–Schwarz separately for each \(\epsilon\), duplicating
\(p\) by \(p'\). The two indicators are first-form tests. On
them the sum of the two \(c\)'s is a first form on the double
restriction with directions \(ab,pp'\), by the same comparison
at height two. The extra \(\epsilon\)-term uses the single
restriction for \(pp'\). For \(p\ne p'\) the two directions have
private inertias at \(a,p\), respectively. The commutator
\([[g_p,[g_a,h]],h']\) with dual plane evaluations as in the
mixed difference proof flips just the double sign. In particular
it fixes the two indicators, the extra term and eligibility.
The common inactive multiplier again contributes only constants.
The fields have bounded degree and log discriminant
\(O_{a,b}(1+\log P)\). Killing inertia at \(p\) kills the reversing
element. These are precisely the inputs of the faithful quotient
estimate in that proof. It saves \(\exp(-c\sqrt{\log P})\)
relatively after decreasing \(c>0\), including the diagonal.
No relative size bound on the inactive factors is used.

### Passing from signs to simultaneous counts

For the full product take the last two or three primes as needed.
When \(k\to\infty\) the last half all have \(\log p\ge k^{12}\)
with high probability by [the size cut](HECKE_EXACT_SIXTEEN.md#which-prime-averages-are-needed).
For bounded \(k\) one may instead impose \(\log p\ge L^2\) on
every prime at cost \(o(1)\) by the same product bound (4).
The preceding estimates beat the polynomial box costs in both
ranges. Thus \(q_a,q_b\) have three vanishing nonconstant sign
means in the limit. On their joint zero set we have cancellation
for the product of the third signs, and also for each separately
when three primes move. Fourier inversion gives the table and
the two-prime assertion.

For the empirical version take the second moment of each sign
average over divisors. Two independent uniform subsets \(x,y\)
of the \(k\) positions have at least three positions in
\(x\setminus y\) in the last half except with probability
\(\exp(-\Omega(k))\). Fix the subsets, use those private positions
in the preceding estimates for \(x\), and freeze the whole test
on \(y\). All size cuts are individual and the product constraint
still ranges over the original \(k\) primes. This gives \(o(1)\)
second moments for the three kinds of tests. Equation (1) was
handled directly. This proves convergence in probability of the
joint empirical frequencies. \(\square\)

For \(a=19417,b=2393\) the two first triples on the cycle are
\(000,001\) by [the arithmetic checks](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings).
Both first bits on our plane vanish. With only one moving prime
the [earlier comparison](HECKE_PRIME_SHORTER.md#two-fixed-multipliers)
has different hypotheses and loses the common third sign. Neither
a single-prime law nor an independence assumption about individual
prime spins is used here.

### Keeping the original and doubly marked twists too

In fact at fixed \(a,b\) the law extends to **all four** twists
\(x,ax,bx,abx\). Write \(c=M_{ab}\), and use the same sampling,
with \(x=m\) or all divisors of \(m\) in the growing case.
The second bits are uniform in the limit subject to sum \(c\).
At their zero positions the third bits are independent fair bits
in the limit. In particular all four groups are exact eights with
frequency \(1/128\) if \(c=0\), and never if \(c=1\).

Here are details. Put \(L_d(x)=\sum_{p\mid x}M_{dp}\) for \(d=a,b\).
The four second bits are determined by \(B_2(x),L_a(x),L_b(x)\)
and the three fixed second bits of the nonidentity multipliers.
The two increments are jointly fair on a moving prime by the
[fixed-multiplier calculation](HECKE_PRIME_PAIRING.md#what-the-difference-law-implies-for-one-moving-prime).
Use the log-weight argument on each nonempty sum of increments.
With either or both increment tests inserted, the common second
sign still cancels by the two-position estimate. This proves the
second-bit assertion. To impose the pattern in a nonempty third
character it suffices to impose the two increments and the zero at
one selected face. The increments are products of individual
weights in sign notation.

One and two selected faces are covered by the proof above. For
two, replace \(ab\) in the mixed difference by the symmetric
difference of the two translating products. Either \(a\) or \(b\)
still supplies private inertia.

For **three** faces, use the three-position estimate with the
three fixed base twists together. To spell out the oddness
argument, duplicate the first active prime \(p\) by \(p'\) as
in (2), now on each selected face. Require equality of its two
second bits and take the second reading on the restriction with
direction \(pp'\). Impose the remaining zero tests by expanding
in second signs on the elliptic factors. Then duplicate the next
prime \(r\) by \(r'\) separately in each term. The retained
indicators say the first forms on the single restrictions vanish
on both copies. Hence the sum of the two second readings on each
restriction is a first reading on the double restriction with
directions \(pp',rr'\). The extra elliptic signs become first
readings on single restrictions. Here and below a product such
as \(pp'\) in a direction uses two distinct primes. Collisions
are discarded as in (8).

The same reversing commutator with inertia at \(p,r\) fixes all
single readings and flips each of the **three** double readings,
since they all project onto the same plane basis. Their product
changes sign. The estimates of (8) apply with a bounded list,
adding at most the fixed primes \(a,b\) to the ramification.
Every earlier lift used here is available on the indicators by
[full survival (2)](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height).
If an indicator set is empty its contribution is zero. Otherwise
fixed preimages can be chosen on the common residual spaces.

For **four** faces there is a simpler fixed-field test. Assume
\(c=0\), since otherwise the character has empty support. Some
\(x\) has all four second bits zero by the second-bit law. Put
\[
 R=\operatorname{Res}_{\mathbb Q(\sqrt a,\sqrt b)/\mathbb Q}
                    A_{\mathbb Q(\sqrt a,\sqrt b)}.
\]
At that \(x\), apply full survival first down the two parallel
\(a\)-edges at height three and then along \(b\) at height two.
Thus the coordinate sum on the two-Selmer space of \(R\) is onto
the plane. These residual spaces and maps are independent of
\(x\), by local vanishing at every admissible prime and splitting
at the original places. Choose fixed preimages \(v,w\) of the
plane basis. Whenever all four second bits vanish,
\[
 \sum_{d=1,a,b,ab} B_3(dx)=J(x),\qquad
 J(x)=B_1^{R^{(x)}}(v,w).
\]
The right side exists for **every** \(x\) and its changes add
prime by prime. At a moving prime its increment is a fair bit
even given both lower increments. Indeed use the reversing
commutator above with the two inertia operators at \(a,b\).
It fixes the single restrictions, old first form and quadratic
labels and translates the double first reading by the pairing
of the projected evaluations, which is one. All fields are fixed
here, so ordinary Chebotarev suffices.

Consequently the sign of \(J(x)\) times any increment tests
cancels by the log-weight argument. With a further common second
sign it cancels by the two-position estimate, since all the
fixed-field weights factor. This handles the last character.
The same private-position second moments as above give the
divisor version. In particular the four-way sign alone reduces
to a fixed field on its domain, without giving a fixed field
for one third sign.

## Two random marks and the entire tables

Sample \(k+2\) primes from \(\mathcal P\) with product at most \(X\),
mark a uniform ordered pair \(a,b\) and randomly order the remaining
\(k\) primes. Here \(k\to\infty\), \(k\le CL\). Use one common order
on all four faces \(d=1,a,b,ab\). Regard \(x\) as both a binary
vector and the corresponding subproduct. Write
\[
 q_d(x)=t_d+P(x)+\ell_d(x),\qquad
 P(x)=\sum_{i<j} M_{p_ip_j}x_ix_j,\qquad t_d=B_2(d).
\]
Then \(\ell_1=\sum_i t_{p_i}x_i\) and
\[
 \ell_a=\ell_1+M_a,\quad \ell_b=\ell_1+M_b,\quad
 \ell_{ab}=\ell_1+M_a+M_b,\qquad
 M_d(x)=\sum_i M_{dp_i}x_i\quad(d=a,b).                         \tag{3}
\]
In particular the sum of the four face values at **every** \(x\)
is the one bit \(c=M_{ab}\).

**Theorem (Two marked tables).**
Choose any two different faces from \(a,b,ab\). Jointly with the
numerical values of the marks, the law of the two tables differs
by \(o(1)\) in total variation from the following experiment.

* Keep the actual marks and constants.
* Draw one uniform alternating matrix for \(P\).
* Draw two independent uniform linear terms independently of \(P\).

One may also reveal the unordered set of remaining primes up to
\(Y=\exp(D_*(\log k)^2)\) for sufficiently large fixed \(D_*\),
without their positions. These comparisons average the conditional
distance over the actual revealed data. They do not fix two small
marks in advance.

The distance to two independent quadratic tables with the correct
constants is \(1-2^{-\binom{k}{2}}+o(1)\). Indeed the common-matrix
law conditions the independent model on equality of the matrices.
There are \(2k+\binom k2\) fresh bits in the joint model. A third
translated face would reveal the original linear term by (3).
No uniform law for the latter in the original prime coordinates
is presumed.

**Proof.** We give the joint replacement, since applying the
[one-mark law](HECKE_SELMER_ORIGIN.md#one-quadratic-polynomial)
twice would not justify conditioning on the other mark.

Use the core of primes at most \(Y\), of size \(m=O_C(\log\log k)\)
with high probability. Both marks are outside it with high
probability. We may impose \(ab\le\sqrt X\) at cost \(O(1/k)\)
by averaging \(\log(ab)\). Replace simultaneously

* the unmarked outside-to-outside polar entries,
* the two polar rows from \(a,b\) to the unmarked outside primes,

by fresh independent fair bits, keeping all other polar entries,
the marks, the core identities and **all** singleton bits. For this
step keep the positions too. Order by size and perform the
[decreasing row expansion](HECKE_SELMER_ORIGIN.md#revealing-the-mark-without-revealing-its-incident-edges)
on unmarked rows, putting both marked entries incident to \(q\)
in row \(q\) even if the marks exceed \(q\).

If a character uses a fresh unmarked edge, free its largest
smaller endpoint and \(q\). Freeze both marks. The marked entries
in the character depend only on \(q\), and the earlier rows omit
\(q\). If it uses only fresh marked entries and retained entries,
free \(q\) and **one used mark**. Freeze the other mark. Even
the character using both marks leaves the other edge as a weight
in \(q\) alone. For arbitrary tests of the revealed data, split
by the singleton bit at \(q\) before taking this estimate. Then
the earlier rows, revealed mark values and remaining singleton
list are a weight in the other free endpoint. In each case the
edge sign has the [two-position bound (5)](HECKE_GROWING_PAIRINGS.md#the-saving-in-a-box).
Relative to one mark, the Walsh count per row grows by at most
a factor two and the position choices cost at most an extra
polynomial in \(k\). The lower cut on outside positions and
sufficiently large \(D_*\) absorb these costs as in the one-mark
proof.

Given the retained information, (3) turns the two fresh rows
into either requested pair of linear terms on the outside
coordinates by an invertible binary map and translation. We
can now forget the unmarked outside singleton values. Conditional
on the two marks, the unmarked sample has cutoff \(X'=X/(ab)\)
and avoids the marks. The omissions can be dropped at \(o(1)\)
cost uniformly by the [product cutoff argument](HECKE_SELMER_ORIGIN.md#the-product-cutoff),
applied once per mark. The core-to-outside column argument there
is unchanged. It uses only unmarked polar entries and independent
linear coins. There remain prescribed internal core edges and
two linear bits per core vertex hidden on a uniform injection.
Two injections meeting in \(i\) vertices have likelihood second
moment at most \(2^{2i+\binom i2}\) and probability at most
\((2m^2/k)^i\) of at least \(i\) meetings. The sum over positive
\(i\) tends to zero. This proves the assertion. \(\square\)

### What happens if both marks must be present?

The \(ab\) face alone has the one-mark uniform law, with its own
constant. Alternatively on the full \(a\)-face, keeping \(b\)
as a visible coordinate, one sees the \(a\) and \(ab\) tables.
Their difference is an affine function with uniform linear part
in the comparison. Two such full faces for \(a\) and \(b\) agree
identically on their overlap. At \(k\) free positions, the
unmarked singleton list can be recovered from these two full faces
since they include all three nonempty translations. The distinction
between seeing the overlap and omitting it matters.

### A bound on the number of marks

The same proof works with \(s\le(1-\epsilon)\log_2 k\) uniform
ordered marks in a \(k+s\) sample, observing the \(s\) single-mark
tables, each on the same \(k\) remaining primes. More generally
one may take any invertible binary combinations of the marks as
the translating products. In fact the marked rows receive exactly
that invertible linear change with a common translation by
\(\ell_1\). The probability of a core mark is \(O(sm/k)+o(1)\),
and the product cutoff costs \(O(s/k)\). Average over the ordered
mark positions instead of summing over them. For each fixed
choice the row expansion costs an extra \(2^s\), still polynomial,
and the two-position bound uses a single free mark. The completion
and column estimates use only the \(m\) core rows since the
additional linear coins are already fresh. Finally the overlap
cost becomes \(2^{si+\binom i2}\), still summable against the
same meeting probabilities. The assertion holds for fixed
choices of the invertible combinations or choices depending only
on the revealed marks and core.

The leading constant one is sharp **with the core identities
revealed** if \(k/L\) stays bounded away from zero. For
\(s=\lceil(1+\epsilon)\log_2 k\rceil\) the core is nonempty
with high probability by the [core model](HECKE_SHUFFLED_GRAPH.md#a-distinguished-prime).
Use, for example, its smallest prime. All \(s\) linear values
there are computable from the revealed primes and must occur
as one column of the tables. The reference probability is at
most \(k2^{-s}=o(1)\). This proves distance tending to one.

## Four faces at the same subproduct

**Corollary (A four-way dependence).**
In the random two-mark sample, up to \(o_{\Pr}(1)\) in empirical
frequencies over the same \(x\), use the following experiment.

1. Choose four second bits uniformly with sum \(c=M_{ab}\).
2. On their zero positions draw independent fair third bits.

In particular any two or three distinct faces have the product
outcome law with weights \(1/2,1/4,1/4\). The fraction giving
**four** exact eight groups is
\[
                        {\bf1}_{c=0}/128+o_{\Pr}(1).             \tag{4}
\]
For \(c=1\) simultaneous survival of all four second tests is
impossible for every \(x\). The bit \(c\) itself is asymptotically
fair before the marks are revealed, by the polar law. Thus the
average in (4) is \(1/256+o(1)\), even though this value is
atypical in a single cube.

**Proof.** By the [original polar law](HECKE_SELMER_ORIGIN.md#one-quadratic-polynomial)
the unmarked polar rank is \(k-O_{\Pr}(1)\) and \(M_a,M_b\)
are independent as linear forms with high probability. Fixing
their two values cuts an affine slice of codimension two. The
polar rank drops by at most four, so \(q_1\) is balanced on each
slice up to \(o_{\Pr}(1)\) by the quadratic sign sum. This proves
step 1 by (3), without knowing the law of \(\ell_1\).

Use the [regular history and sign tests](HECKE_EIGHT_COUNT.md#which-signs-cancel)
on the entire \(k+2\) sample, fixing the ordered positions of the
marks independently of the primes. Both positions lie in the
tail with high probability. Given the history, fix a second-bit
pattern and take any nonempty subset of its surviving positions.
Average the sign of the sum of those third bits over \(x\),
multiplying by the pattern indicator and normalizing by \(2^k\).
In its second moment discard pairs \(x,y\) with fewer than three
unmarked tail coordinates in \(x\setminus y\). They cost
\(\exp(-\Omega(k))\) by the binomial tail. On every other pair
the character is detected by a distinct tail triple.

Indeed for an odd number of chosen faces use three private
coordinates. For two faces use a mark distinguishing them and
two private coordinates. For four faces use **both marks and
one private coordinate**. In each case the triple monomial sums
to one on the selected points above \(x\) and to zero above
\(y\). Step 2 follows by the sign estimate and Fourier inversion.
This argument uses actual subproducts on the common coordinates,
without a change of basis. \(\square\)

## How the four separate counts fluctuate

There is more independence in counts than in whole tables.
For a face \(d\) put \(M_d^0=\#\{x:q_d(x)=0\}\), let \(Z_d\)
count its exact eight groups, and define
\[
 D_d=\frac{2M_d^0-2^k}{2^{k/2}},\qquad
 V_d=\frac{4Z_d-2^k}{2^{k/2}} .
\]
Here \(M_d^0\) is a number, while \(M_a,M_b\) in (3) are rows.

**Theorem (Joint fluctuations at two marks).**
For the random marks, use the following limit along each parity
of \(k\). Draw the common polar nullity \(r\) by the
[alternating law (10)](HECKE_SELMER_ORIGIN.md#the-exact-size-of-a-largest-surviving-subspace)
in that parity. On \(\mathbb F_2^r\) draw three independent
uniform vectors \(u_1,u_a,u_b\), and set \(u_{ab}=u_1+u_a+u_b\).
With fresh independent uniform signs \(\sigma_d\) and independent
standard normals \(G_d\) use
\[
                D_d^*=2^{r/2}\sigma_d{\bf1}_{u_d=0},\qquad
                V_d^*=D_d^*+\sqrt2\,G_d.                        \tag{5}
\]
The joint limit of the four pairs \((D_d,V_d)\) is (5).
In particular, exactly three nonzero quadratic imbalances are
impossible, and conditional on \(r\) the chance all four are
nonzero tends to \(2^{-3r}\). For two faces the shifts are
independent given \(r\), but their magnitudes retain the same
random scale. These assertions also hold in averaged conditional
law given the two numerical marks, using total variation for the
discrete variables and bounded continuous tests for the joint
limit.

### Randomizing only the unmarked basis

Here count invariance permits a change of basis on the \(k\)
unmarked coordinates. After a common uniform invertible change,
the four tables have, up to \(o(1)\) in total variation, the
following joint model with the actual marks. Use uniform \(P\),
three independent uniform linear terms \(\ell_1,\ell_a,\ell_b\)
independent of \(P\), and recover \(\ell_{ab}\) by (3).
Keep all four actual constants.

To check the extra linear term, stop after the outside replacement
in the two-mark proof. The two outside polar rows from the marks
are fresh, even retaining the original singleton list, the whole
core and the entries touching the core. On the \(d'=k-m\)
unmarked outside coordinates use the
[stabilizer estimate (8)–(9)](HECKE_SELMER_ORIGIN.md#how-to-erase-prescribed-linear-coefficients)
with external matrix the core rows. Its rank is at most
\(m=O_C(\log\log k)\). The preliminary random basis fixing these
rows erases the outside singleton list in total variation since
the bound is \(O((d')^2 2^{m-d'}+(d')^5 2^{2(m-d')})\).
The independent uniform marked polar rows stay independent
uniform under this operation. Forget the old singleton list.
The core column calculation now applies as before. Hiding the
injection costs \(2^{3i+\binom i2}\) at \(i\) coincidences,
still negligible after weighting. The final uniform basis change
absorbs the preliminary one, and preserves the reference
distribution of a uniform quadratic and two independent linear
differences. This proves the model for counts. We never apply a
separate basis change on each face.

### The discrete part

Conditional on the common polar matrix, split off its radical
of dimension \(r\). The linear restrictions of \(q_d+t_d\)
there have the law of the four \(u_d\) in (5), since adding
the same linear function on the radical to all four preserves
the relation. A nonzero restriction gives zero imbalance.
Otherwise the normalized imbalance is \(2^{r/2}\) times a sign.

On the symplectic complement of dimension \(l=k-r\), choose a
fixed quadratic refinement \(q\) and represent linear shifts by
pairing against vectors \(v_d\). Given the radical data the vectors
\(v_1,v_a,v_b\) are independent uniform with
\(v_{ab}=v_1+v_a+v_b\). Completing the square gives the signs
\((-1)^{q(v_d)}\) up to a common fixed sign and the constants.
Any three of the vectors are independent, with individual sign
mean of absolute value \(2^{-l/2}\). For the product of all four
the exponent reduces to the symplectic pairing of
\(v_1+v_a,v_1+v_b\), two independent uniform vectors, giving
mean \(2^{-l}\). Fourier inversion and tightness of \(r\) give
the asserted independent limiting signs. The impossibility of
exactly three nonzero imbalances in fact follows directly by
restriction to the radical for any sample.

### The continuous part

On a regular history take the four disjoint subsets of the zeros
of the full quadratic given by the four mark patterns. Their
sizes are \(M_d^0\sim2^{k-1}\), since deleting two positions
reduces the polar rank by at most four. The
[selected-subset moments](HECKE_EIGHT_COUNT.md#a-conditional-moment-estimate)
therefore give independent standard normal limits for
\((2Z_d-M_d^0)/\sqrt{M_d^0}\), conditionally on the history.
The desired normalization follows from
\[
              V_d=D_d+2\sqrt{M_d^0/2^k}\,
                         (2Z_d-M_d^0)/\sqrt{M_d^0}.
\]

We give the extra argument for revealing the two prime values.
Use the moment proof with no prescribed third readings. Against
any bounded function of both marks the pure triple cancellation
still holds, since at least one of the three active positions is
omitted by the function. In the mixed cancellation use only late
pairs **neither of which is marked**. In the three disjoint bases
argument choose the bases among unmarked late columns. This costs
only two more exceptional positions in the count below equality.
At equality all tail columns, including marked ones, still belong
to the paired space by the pure triple test. The mixed test with
two unmarked bases then forces pairing on every small column as
before. Use histories where both marks are in the tail.

For each fixed history and tuple of rows, take the bounded test
of the marks to be the sign of the conditional character mean
given the marks and that history. Thus the absolute error for a
detected tuple, **averaged** over the marks given the history,
has the same exponential bound after dividing by the history
mass. There is no division by the mass of a particular large prime.
Sum by the triangle inequality over the moment expansion. The
conditional mixed moments therefore converge in probability
to the Gaussian ones on regular histories with the marks revealed.
By the subsequence criterion and normal moment determinacy the
conditional laws converge weakly in probability. Boundedness
gives the averaged assertion. Combining with the discrete
calculation is legitimate since the imbalances are measurable
from the history and mark positions. \(\square\)

## Computing the mixed bit over a quadratic field

The comparison in the proof of [the quadratic law](HECKE_PRIME_PAIRING.md) also gives
a test on a single field. It needs two classes with independent
traces. There is no need to find rational four-coverings.

**Lemma (A trace basis for a difference of second pairings).**
Let \(K=\mathbb Q(\sqrt u)\), with involution \(\sigma\), and
let \(B/\mathbb Q\) be an elliptic curve with \(B(K)[2]=0\).
Suppose \(B,B^{(u)}\) have the same binary Selmer plane \(S\)
under the identification of their two-torsion, and
\(\operatorname{Sel}_2(B/K)^\sigma=\operatorname{res}S\).
Suppose the first form for \(B\) vanishes. If \(X,Y\) in
\(\operatorname{Sel}_2(B/K)\) trace to a basis of \(S\), the first
form for \(B^{(u)}\) also vanishes and
\[
  B_{1,K}(X,Y)=B_{2,\mathbb Q}(B)+B_{2,\mathbb Q}(B^{(u)}).
\]
On the right the two entries are bits.

**Proof.**
On two-torsion the two traces agree. For either twist the first
pairing on the traced basis is \(B_{1,K}(X,(1+\sigma)Y)\)
by adjunction [Morgan–Smith, Corollary 4.9](https://arxiv.org/pdf/2206.13403#page=14). Restriction and norm
of points preserve the Kummer conditions. Thus both first forms vanish.

Lift the trace of \(X\) to four-Selmer on each rational curve.
Add their restrictions over \(K\), identifying the two curves there.
The doubles agree, so the sum is killed by two. It comes from a
unique binary Selmer class \(Z\) by the Kummer sequence and
\(B(K)[2]=0\). Under ordinary trace the first summand gives
its double and the second gives zero by anti-invariance.
Thus \(\operatorname{Tr}Z=\operatorname{Tr}X\), first in
four-Selmer and hence in binary Selmer. Now \(Z-X\) is invariant,
so it pairs to zero by the invariant hypothesis and
adjunction. Pair the sum with \(Y\) and apply adjunction to each
summand with its own sign. This gives exactly the two second
pairings by their definition. \(\square\)

**Corollary (Four-way frequency at 19417 and 2393).**
For \(a=19417,\ b=2393\) the mixed bit \(M_{ab}\) is zero.
For \(3\le k\le C\log\log X\) in the fixed-mark sample
the four twists by \(m,am,bm,abm\) simultaneously have rank zero
and two-primary group \((\mathbb Z/8)^2\) with limiting frequency
\(1/128\).

**Proof.**
Use \(K=\mathbb Q(\sqrt b)\) with \(B=A,A_a\) in turn.
The local verification for [the restriction sequence](HECKE_PRIME_PAIRING.md) applies. In particular the original
places split, and at \(a,b\) the three-cycle or its square gives
zero local cohomology on two-torsion. Both first bits vanish. We retain all places in both symbol
products, including those above the other mark.
The following calculation gives first bit zero on a trace basis
over \(K\) in each case. Thus \(B_2(b)=B_2(1)=0\) and
\(B_2(ab)=B_2(a)=1\) by the trace lemma and the [point and pencil calculations](HECKE_PRIME_PAIRING.md). Their sum is zero. The fixed-mark law
gives \(2^{-3}2^{-4}=1/128\).

Here is how to check the two bits, using the same conventions in higher degree.
Put \(I=417,\ J=17118\) and \(\phi^3-3I\phi+J=0\).
The model \(y^2=x^3-27Ix-27J\) is the curve of conductor 431
after completing the square, translating and scaling by 6.
Use Fisher's cubic invariants \(z_i=r_i+s_i\phi\)
[§2 and Theorem 3.1](https://arxiv.org/pdf/2208.14977#page=3). The three rows
\((r_i,s_i)\) in [check_trace_pairings.py](hecke-slice-profiles/replay/check_trace_pairings.py) give quartics
\(g=kX^4+cX^2Z^2+lXZ^3+eZ^4\) by
\[
 k=3s_i/4,\quad c=-r_i/(2s_i),\quad
 e=(I-c^2)/(12k),\quad l^2=(6cI-8c^3-J)/(27k).
\]
The program checks both invariants and \(z_1z_2z_3=M^2\ne0\)
in \(K[\phi]\). For twist \(t\) use \(g(X,tZ)/t\).
Replacing \(\phi\) by \(t\phi\) leaves \(z_i\) unchanged.
The norms of the \(z_i\) to \(\mathbb Q(\phi)\) have valuation
parities \(10,01,11\) at the quadratic primes above \(73,239\).
These places split on adjoining \(K\), so the first two norm
classes stay independent upstairs. Multiplication of the cubic
invariants represents addition, hence restriction of trace gives
these norm classes and proves the basis test.

Write \(\gamma=[\phi^2](H_1z_2z_3/M)\) for Fisher's quadratic
form in (4)--(5). Evaluate \((tk_2,\gamma(X,Z))_v\) where
\(t g_1(X,Z)\) is a nonzero square. Indeed the twisted projection
at \((X,Z/t)\) is \(\gamma(X,Z)/t^2\).
Take \(M\) with positive constant coefficient at the first
real embedding in increasing root order. Both real products are positive.
The rational primes with negative product over the places above them are
\[
\begin{array}{c|l}
t& p\\\hline
-17447&7,17,179,239,311,467\\
-17447a&7,23,179,239,311,467 .
\end{array}
\]
The program checks local points on all three quartics at the real
places, above \(2,3,5,7\) and at the supports of the respective
nonzero coefficients and discriminants, including \(tk_2,\gamma\)
for the first quartic. Elsewhere good reduction and the Hasse bound
give a point avoiding the at most four points above the zeros of
\(\gamma\). Hensel lifting gives unit symbol arguments
[Remark 3.3](https://arxiv.org/pdf/2208.14977#page=4). Both products are \(+1\).
\(\square\)

The ternary coefficients \(C(17447m)\) at \(m=a,b,ab\) are
\(120,0,168\), reproduced by the `--theta` option of
[check_two_marks.py](hecke-slice-profiles/replay/check_two_marks.py). The proof above uses no
leading-term formula.

## Reproduction and limits

Run [check_two_marks.py](hecke-slice-profiles/replay/check_two_marks.py)
with Python 3.10 or later and assertions enabled. It enumerates the
32,768 zero-constant quadratic tables on five variables. For each
of the three ways to retain two nonempty faces, all 4,096 signatures
(constants, common polar matrix and two linear terms) have eight
preimages. All three faces together recover the input. The counts
with zero, one, two or four nonzero imbalances are respectively
5,992, 1,344, 21,840 and 3,592.

The checker tests the two inertia differences on the double and
shorter permutation modules, the indicator expansion in (2) and
106 private-coordinate rank increments.
Removing triples containing both marks drops the four-face rank
from four to three. It checks all four-way probabilities in the
finite comparison and the symplectic sign products through
dimension six. These are finite binary controls, not prime samples.

For the arithmetic inputs run
[check_selmer_line.py](hecke-slice-profiles/replay/check_selmer_line.py)
with the `--pairings` option and
[check_prime_pairing.py](hecke-slice-profiles/replay/check_prime_pairing.py)
with no arguments, using Python and PARI/GP. The first checks the
first triples and their changes on 28 pairs. The second includes
the obstruction at 19417 and the point controls at 15193 and
331217. They do not measure the limiting frequencies. The theorem
for fixed marks concerns a common **product**, while the theorem
on entire tables averages over the selection of the marks. There
is no conclusion here about the common third sign at a single
moving prime.
