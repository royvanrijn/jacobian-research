# General position in the binary cube

**Theorem (Bent block rate).** Write $gp(Q_N)$ for the largest number
of binary words of length $N$ with no three distinct words on a geodesic.
Then
$$
 \liminf_{N\to\infty}\frac{\log_2 gp(Q_N)}N
 \ \ge\ R_*=\frac{\log_2 P_*}{126}>0.21368717814.
$$
Here $P_*$ is the [five-class ratio](#two-unions-of-spheres).
This also bounds the limsup $\alpha$ from below. Three classes of
nonquadratic bent functions are shortened at one position. Adding
two unions of spheres around the linear words and their complements
beats the three-class ceiling $0.21367980293$. The corresponding
ceiling for all positive masses and tilts on these five classes is
$0.21368717815$. Both ceilings concern only the specified deletion
calculations. **The target $0.22$ remains open here.**

The simpler [sixteen-centre construction](#sixteen-simultaneous-pairs-of-layers)
gives $0.20901816672$ and [two layers](#two-layers-suffice) already
give $0.20761981$ without a computer search or algebraic geometry.

The benchmark in [the general position survey, p. 19](https://arxiv.org/pdf/2501.19385#page=19)
is $\beta=(3/50)\log_2 11=0.207565897\ldots$, from
[Randriambololona, Theorem 1](https://arxiv.org/pdf/1010.5764#page=2).
We compare with this specific bound. Priority for these constructions
and the optimal exponent remain unsettled here.

## Deletion with repetitions

In a binary interval $[x,y]$, the word $z$ must match the endpoints on
their agreements and is free elsewhere. Equivalently
$(x\oplus z)\mathbin{\&}(y\oplus z)=0$. This is precisely the distance
equality, since each violation contributes two to the triangle slack.

For a nonempty block $C\subseteq Q_n$ of size $M$, let $U$ count ordered
$(x,y,z)\in C^3$ with $z\in[x,y]$, including repetitions, and put $F=U/M^3$.
If $B$ counts distinct bad triples with the endpoints unordered, then
$$
 U=2M^2-M+2B.
$$
Indeed, the repeated cases are $x=z$ or $y=z$. The middle of three
distinct collinear words is unique.

**Lemma (Weighted deletion).** For any integer statistic $h$ on $C$
and $r>0$, set
$$
 V(r)=\sum_{x,y,z\in C,\ z\in[x,y]} r^{h(x)+h(y)-2h(z)}.
$$
Then the liminf above is at least $\log_2(M^3/V(r))/(2n)$.

**Proof.** In $C^m$ take a largest class of words with a common sum of
$h$ over blocks. Its size $L$ is at least $M^m/(1+m(\max h-\min h))$.
Interval membership holds blockwise. Every ordered bad triple from
this class has total weight one, so there are at most $V(r)^m$ of them.
For three independent uniform draws the probability is at most
$p=V(r)^m/L^3$.

The assertion is trivial if $V(r)\ge M^3$. Otherwise take
$K=\lfloor p^{-1/2}\rfloor$ independent samples for large $m$.
The expected number of index triples bad in at least one ordering is
at most $3\binom K3 p\le K/2$. Choose a realization at or below this
bound and remove one index from each bad triple. At least $K/2$ indices
survive. They represent different words, as a repeated pair with any
third index would have been bad. Hence the surviving general position
set has the claimed exponent. Padding by fewer than $n$ zero bits covers
every sufficiently large length.

At $r=1$ the class restriction can be dropped. A finite witness beats
$\beta$ exactly when
$$
 U^{25}11^{3n}<M^{75}. \tag{1}
$$
This is the Cartesian-power argument in
[Klavžar, Patkós, Rus and Yero, Theorem 5.1 and the star example](https://arxiv.org/pdf/1907.04535#page=17),
applied to the ambient cube with the sampling measure supported on $C$.
The union bound on index triples handles coincident samples.
[Yuan and Zhu, Lemmas 2.1 and 3.1](https://arxiv.org/pdf/2611.11262#page=10)
use a related failure probability and parity restriction for perfect
hashing. Here the role of the middle is distinguished, which allows the
asymmetric weights in the lemma.

## Constant compositions and triple entropy

Partition a binary block of length $n$ into nonempty classes $C_i$
of sizes $m_i$. Let $T_{ijk}$ count **ordered** interval triples
with endpoints in $C_i,C_j$ and middle in $C_k$, including coincidences.
For positive per-word masses $q_i$ and tilts $r_i$ set
$$
 Z=\sum_i m_iq_i,\qquad
 V=\sum_{ijk}T_{ijk} q_iq_jq_k\,r_i r_j/r_k^2.
 \tag{2}
$$
The liminf is at least $\log_2(Z^3/V)/(2n)$. Indeed sample a block
word in class $i$ with probability $q_i/Z$ per word. In $b$ blocks
condition each draw on the same most probable vector of class counts.
The conditioning event has probability at least $(b+1)^{-s}$ for $s$
classes. The tilt product on any triple of this composition is one.
The conditional interval probability is thus at most
$(b+1)^{3s}(V/Z^3)^b$. The index deletion and padding proof above
applies without any uniformity assumption on the draws. In particular
one can mark several blocks with a vector of integer statistics and
take $r_i$ to be a product of powers of separate variables. Keeping
all class counts permits every such tilt at once.

Here is the entropy optimization underlying (2). All logarithms in
entropies are binary. For a common class distribution $p$ let
$$
 H_1(p)=H(p)+\sum_i p_i\log_2 m_i,\qquad
 H_3(p)=\max_{\pi}\left[H(\pi)+\sum_{ijk}\pi_{ijk}\log_2 T_{ijk}\right],
$$
where $\pi$ is supported on positive entries of $T$ and has each
of its three marginals equal to $p$. Uniformly distributing each cell
mass among its $T_{ijk}$ triples gives precisely the maximum entropy
of an admissible triple with these class marginals. The deletion
exponent for fixed composition is $(3H_1-H_3)/(2n)$. In fact the type
class has size $2^{bH_1+O(\log b)}$ by the multinomial formula, and
summing the analogous triple counts over polynomially many types
gives the entropy upper bound for the bad count. For rational $p$,
rational feasible tables are dense in this rational polytope
(triangulate using rational vertices). Repeating any such table over
multiples of its denominator realizes its entropy exponent. Rounding
the length down to a fixed multiple and padding costs bounded length.
The upper bound on the bad count alone suffices for deletion.

For the positive tensors used below, optimizing this entropy expression
over compositions gives exactly the supremum from (2). Restrict to
the support of $p$. An entropy maximizer has all cells positive since
mixing with $p^{\otimes3}$ would otherwise gain a term of order
$-\epsilon\log\epsilon$ at the zeros. At a maximum the gradient
annihilates the kernel of the marginal constraints, so is a sum of
three one-index functions. Endpoint symmetry and strict concavity
then give $\pi_{ijk}\propto T_{ijk}a_i a_j b_k$ for some positive
$a,b$ (average the endpoint log multipliers). Equivalently
$$
 H_3(p)=\inf_{a,b>0}\left\{\log_2\sum T_{ijk}a_i a_j b_k
       -\sum_i p_i\log_2(a_i^2 b_i)\right\}.
$$
Every trial is an upper bound by nonnegativity of relative entropy
(or $\ln t\le t-1$), with equality for the displayed maximizer.
In $3H_1-H_3$ we now take two suprema, in either order. For fixed
$a,b$, the best $p_i$ is proportional to $m_i(a_i^2 b_i)^{1/3}$,
again by relative entropy. This gives (2) with $q_i=(a_i^2 b_i)^{1/3}$
and $r_i=a_i/q_i$. Boundary supports follow by limits, and rational
compositions suffice by approximating the positive maximizing $p$
for any fixed trial. For the three shortened bent classes the group is
transitive within each class, so the uniform cell fillings also have
uniform individual word marginals within classes.

## Sixty-four Walsh centres

Index the coordinates by $u\in\mathbb F_2^6$ and use the linear words
$u\mapsto v\cdot u$ as centres. Require distance 28 or 36 to each.
Equivalently the Walsh transform of $(-1)^f$ has entries $\pm8$.
These are the six-variable Boolean bent functions.
[Polujan and Pott, Table IV.1 and Appendix A](https://arxiv.org/pdf/2003.12308#page=8)
give the total 5,425,430,528 and four extended-affine classes for
scalar output. We recover the counts needed here directly. Classification
alone gives no interval count.

To see the effect of the centre system, write the sign word in halves
$X,Y$ of length 32. The 32 centres independent of the last bit only
test $H_{32}(X+Y)$. Thus $(X+Y)/2=H_{32}e/8$ for a sign vector $e$
whose transform has entries $0,\pm8$. There are 16 zeros by Parseval,
each giving two choices for opposite signs. This repeated-pair
system therefore has $14054656\cdot2^{16}$ words. Adding the other
32 centres tests $H_{32}(X-Y)$ as well. In the resulting system the
two half spectra must have complementary supports, each with values
$\pm8$ there, since their sum and difference must both take values
$\pm8$. We use the latter description for counting.

Every retained word has Boolean degree at most three, checked below.
The rank of $v\mapsto$ the quadratic part of $f(u+v)+f(u)$ is invariant
under affine changes of argument and addition of affine functions.
Indeed the map is linear by expanding cubic monomials, and coordinate
changes act invertibly on both the directions and the space of
quadratics modulo lower degree. These transformations preserve the
Walsh test and act on the cube by isometries. Discard rank zero and
number ranks $3,5,6$ by $1,2,3$ respectively. For the representative
column, bit $u$ of each hexadecimal integer is $f(u)$, starting with
the least significant bit.

| Class | Representative | Size before shortening | Stabilizer | Words at distance $\le20$ | Nonzero difference orbits |
|---:|---|---:|---:|---:|---:|
| 1 | 693c5af066ccaa00 | 239984640 | 688128 | 15622869 | 97 |
| 2 | 5a963cf066ccaa00 | 1343913984 | 122880 | 15733077 | 279 |
| 3 | 5a963c66f0ccaa00 | 3839754240 | 43008 | 15617173 | 523 |

The last two columns include all ranks in the search. Pair positions
that differ in the last bit of the argument. Fix a bit to
zero in each of $s$ distinct pairs of positions (one bit per pair),
then erase just those fixed bits. For $0\le s\le3$ every such choice
is equivalent. Distinct lists of at most three points are affinely
independent, so an affine permutation matches any two lists and an
affine function prescribes any bit pattern on them. Each class
therefore loses a factor $2^s$. For $s=1$ the stabilizer of each
representative is transitive on the 64 coordinates, as checked by
the images of zero. Given two shortened words of one class, first
map their full words to each other, then correct the marked position
in the target stabilizer. The resulting isometry fixes the prescribed
bit and induces the asserted class transitivity.

**Shortening matters.** Simply erasing an arbitrary bit can create
an interval. For example, take $z$ equal to the class 3 representative
and the two endpoints 4a973de045cd0189 and 79c2a41ffe76ba32.
All three pass the Walsh test, lie in class 3 and satisfy
$(x\oplus z)\mathbin{\&}(y\oplus z)=2^{26}$. In particular, even
though the weights are multiples of four, pair distances need not be.
The class 1 representative has 4096 words of its own class at distance
14. With shortening, no erased coordinate could have been a violation.

### Counting by the smallest part

**Proposition (Shortened bent counts).** For $s=1$, divide every entry
of $T$ by 23998464 to obtain the following table. Only one order of
the class indices $i,j$ is shown. The reverse order has the same
entry, with no doubling on the diagonal.

| $ij$ | $k=1$ | $k=2$ | $k=3$ |
|---|---:|---:|---:|
| 11 | 2671573295 | 5177774000 | 8901921280 |
| 12 | 8795952200 | 24445230320 | 47297550720 |
| 13 | 20489571200 | 52848942720 | 136238569600 |
| 22 | 22837898720 | 131535348532 | 260837483200 |
| 23 | 50799114240 | 313803628320 | 782463166240 |
| 33 | 121045084160 | 723871861440 | 2397863140720 |

**Proof and enumeration.** Before shortening, replace $(x,y,z)$ by
$(x,y,\bar z)$. The interval condition now means that every column has
an odd one out. Complementation preserves the classes. The three
numbers of positions with the respective odd words are
$$
 (\ell,h,d)=(d_H(y,z),d_H(x,z),64-h-\ell).
$$
In particular $d$ counts original all-equal positions. The three
class-count pairs $(i,\ell),(j,h),(k,d)$ are interchangeable. All
counts are even, since every word has even weight. Some count is at
most 20. This permits the following exhaustive calculation in the
[integer enumerator](replay/check_hypercube_bent.cpp).

1. Split a 32-bit half into two 16-bit quarters with spectra $S,T$.
   To have $S+T,S-T\in\{0,\pm8\}$ pointwise, both entries must be
   multiples of four, equal modulo eight, with absolute values summing
   to at most eight. Conversely these tests suffice. Enumerate all
   $2^{16}$ quarters, group by residue vector and form every passing
   ordered pair. This gives 14054656 halves in 36518 support buckets
   of size at most 896. Join each bucket to the complementary one,
   in both orders. The split is unique.
2. The Boolean coefficient on a monomial is the sum modulo two of
   values on all subsets of its index set, by expanding and cancelling
   proper subsets. Compute by the six successive subset sums. In each
   bucket pair the two zero-extended halves have identical coefficient
   vectors above degree three, so these cancel in every concatenation.
   The cubic coefficients add by XOR. Row reduction on the six
   quadratic differences gives the three displayed sizes and 1777664
   rank-zero words. The distance pass checks every concatenation.
3. For each representative $z$, enumerate affine permutations $p$ for
   which $z(p(u))+z(u)$ is affine, the unique required bit flip.
   Choose $p(0)$ and successively the image of each basis vector outside
   the affine span already filled. The new half of the span and its
   flip values are forced, so reject immediately on disagreement.
   The stabilizer orders times the corresponding class sizes all equal
   $128\cdot64\prod_{j=0}^5(64-2^j)$, the full group order. Since the
   representatives belong to their classes, each is a single orbit.
4. Fix $z$ in turn and list the words $x$ with $h\le20$. Partition
   nonzero $x\oplus z$ by applying the entire stabilizer, which acts
   on differences by permutation alone. For one difference per orbit
   join the half buckets for $y$, keeping precisely those halves of
   $y\oplus z$ disjoint from the corresponding half of $x\oplus z$.
   Require $h\le\ell,d$. Multiply by the orbit size. For $h=0$ take
   $x=z$ and all $y$ directly, using the distance pass. Ignore rank zero
   in the final counts. The C++ accumulators per fixed middle are bounded
   by $6\cdot15733077\cdot5425430528<2^{64}$.
5. Give each retained triple the integer multiplier $6/t$, where
   $t$ counts occurrences of the minimum among $h,\ell,d$. Multiply by
   the size of the middle class. Restore all six permutations of the
   class-count pairs and divide by 12. Indeed for any output triple,
   exactly $2t$ inverse permutations put a minimum in the required
   slot. Count permutations with multiplicity even for repeated words.
   Finally multiply by $(d)_s/(2^s(64)_s)$, with falling factorials.
   This is the fraction of ordered marks at which all three agree
   times the fraction giving zeros, by the affine symmetries above.
   The [rational checker](replay/check_hypercube_rate.py) carries out
   this step and tests the permutation rule on all triples in $Q_3$.

### The three-class certificate

Set $m_i$ equal to half the displayed class sizes. Take
$$
 q=(422998,830999,1000000),\qquad r=(986342,995871,1000000).
$$
In (2) this gives $Z=2529029219770368$ and $P=Z^3/V$.
The checker bounds $\log_2 P/126$ by the rational series below.
For comparison, here are four exact trials. The table gives the
first two entries of each vector with last entry 1000000 and the
rate rounded down. The unweighted column counts ordered triples.

| Marked blocks $s$ | Length | Unweighted count | $q_1,q_2$ | $r_1,r_2$ | Rate |
|---:|---:|---:|---|---|---:|
| 0 | 64 | 943010840694623920128 | 423435,832668 | 1000000,1000000 | 0.21358334282 |
| 1 | 63 | 157168473449103986688 | 422998,830999 | 986342,995871 | 0.21367980292 |
| 2 | 62 | 28215200501749696512 | 513780,854873 | 982980,994774 | 0.21290996855 |
| 3 | 61 | 5253495109417755648 | 580183,873383 | 980073,993822 | 0.21168543761 |

**Why the optimization stops here.** For the length-63 tensor write
$D_k(a)=\sum_{ij}T_{ijk}a_i a_j$. With $a_i=q_i r_i$ fixed,
$V=\sum D_i(a)q_i^3/a_i^2$. Hölder gives
$$
 \max_q Z^3/V=\left(\sum_i m_i^{3/2}a_i/\sqrt{D_i(a)}\right)^2,
$$
attained for $q_i$ proportional to $a_i\sqrt{m_i/D_i(a)}$.
Numerically maximizing this scale-invariant expression suggested
the integer trial above. A global bound needs no assumption about
the numerical search. Fix $r$ at the displayed trial **only as an
auxiliary vector**. By Cauchy–Schwarz the last square is at most
$$
 L(a)\sum_i m_i^2 a_i r_i/D_i(a),\qquad L(a)=\sum_i m_i a_i/r_i.
$$
The checker verifies that this is at most $P(1+10^{-11})$ on the
whole nonnegative simplex. Multiply the difference by $\prod D_i$
to get a homogeneous sextic. Substitute the vertices of a triangle
as columns acting on nonnegative variables. Nonnegative coefficients
certify that triangle. Otherwise split at the three edge midpoints
and test all four children. Doubling all three new columns avoids
fractions without changing signs. Starting at the coordinate simplex
the test succeeds in 189 visits through depth 16. Every $D_i$ is
positive on the simplex. Thus optimizing the common class composition
and triple entropy for these three classes gives a rate strictly
between $0.21367980292$ and $0.21367980293$. This upper bound concerns
only that deletion calculation. Finer partitions or different centre
systems could change it.

### Two unions of spheres

Let $L$ be the 64 linear words on the nonzero points of $\mathbb F_2^6$.
Add to the three shortened bent classes the following two classes.

| Class | Centres | Radius | Size |
|---|---|---:|---:|
| 4 | $L$ | 9 | 1514732148160 |
| 5 | $\overline L$ | 8 | 247865260608 |

The centres have mutual distances 31, 32 or 63, so all spheres are
disjoint and each class has size $64\binom{63}{r}$ for its radius $r$.
Shortened bent words are at distance 28 or 36 from every member of
$L$, hence at least 27 from its complement. In particular these five
classes partition their union.

**Why these classes help.** In (2) keep the three-class trial above
and add just one of $h=4,5$ with $r_h=10^6$ and $q_h=t/m_h$.
The new numerator is $(Z+t)^3$. Write the cost as $V+tW_h+O(t^2)$.
The coefficient $W_h$ is exactly the sum of terms with one index $h$,
evaluated at $q_h=1/m_h$. In both cases
$749/1000<ZW_h/(3V)<3/4$, so either addition increases the ratio for
small positive $t$. The linear test uses just the one-sphere counts
below. The full trial also accounts for all higher powers.

**One sphere.** Use the distance histogram from the $h=0$ pass of the
C++ enumeration. For each representative of class $i$, multiply the
count at distance $d$ in class $j$ by $2m_i(64-d)/128$ to count shortened
ordered pairs $(f,g)$ by the marking argument. For a fixed pair the
distances $(a,b)$ to a common linear centre have multiplicities
$$
\begin{array}{c|rrrr}
(a,b)&(28,28)&(28,36)&(36,28)&(36,36)\\ \hline
\#&36-d/2&d/2&d/2&28-d/2 .
\end{array}
$$
Indeed the Walsh signs of either full word sum to eight by orthogonality
and the value zero at the origin. Their inner product is $64-2d$,
also by orthogonality, so the two signs differ exactly $d$ times.
Translate by the chosen centre. For a sphere word of weight $w=9$ or
$55=63-8$, the choices as middle and as endpoint with $g$ in the middle
respectively number
$$
  \binom{d}{w-(a+b-d)/2},\qquad
  \binom{63-d}{w-(b+d-a)/2}.
$$
The first formula fixes the bits on agreements of $f,g$. In the second,
the sphere word must equal $g$ wherever $f,g$ differ. Out-of-range
binomials vanish. Count the reversed endpoint order separately.

**Two or three spheres.** For one bent word its lists of linear centres
at distances 28 and 36 have sizes 36 and 28. Choose the two indices
independently, accounting for equal indices within each list. Multiply
by the bent class size. For three linear indices the all-equal case,
each specified pair alone equal, and the all-different case have counts
$64,64\cdot63,64\cdot63\cdot62$, respectively. Distinct indices have
distance 32. In either rule replace $d$ by $63-d$ for a pair involving
exactly one class-5 centre.

Use the bent word as a radius-zero centre. Let $d_i$ be the distance
between the other two centres, $p=(d_1+d_2+d_3)/2$. The centre columns
are constant $63-p$ times and have slot $i$ exceptional $p-d_i$ times,
since a nonconstant column contributes to two distances. Complement
columns to make their majority zero. For each column try the six legal
triples, incrementing three exponents by the three bits flipped from
the centre pattern. Multiply these local polynomials, discarding powers
above the requested radii, and take the coefficient at the radii.
The flip counts are exactly the three sphere conditions. This also
gives an alternative calculation for one sphere. The [manuscript](../../unpublished/hypercube-general-position/main.tex)
prints all required pair counts, so the additional calculation can
be checked without repeating the bent enumeration.

**Exact trial and ceiling.** The 125 entries are positive and sum to
$12017617171428112281628402180096$. Use
$$
\begin{aligned}
 q&=(42254700000,83091300000,10^{11},199585,302377),\\
 r&=(986359,995878,1000000,822350,858479).
\end{aligned}
$$
Then $Z=253268998062970978816$ and $P_*=Z^3/V$ in (2). The
[rational checker](replay/check_hypercube_rate.py) gives
$$
 0.21368717814 < \frac{\log_2 P_*}{126}
 < \frac{\log_2(P_*(1+10^{-11}))}{126} < 0.21368717815 .
$$
For the upper bound put $y_i=m_i a_i$ and
$E_k(y)=\sum T_{ijk}y_i y_j/(m_i m_j m_k)$ with the sum over $i,j$.
The same Hölder and Cauchy–Schwarz bounds as above with the new fixed
auxiliary vector $r$ reduce the test to nonnegativity of
$$
 P_*(1+10^{-11})\prod_i E_i
 -\left(\sum_i y_i/r_i\right)\sum_i y_i r_i\prod_{j\ne i}E_j.
$$
Expand this degree-ten form in 1001 monomials. Start at the coordinate
simplex, accepting a simplex when every coefficient in vertex coordinates
is nonnegative. Otherwise bisect a longest edge after scaling coordinates
by $(3,1,1,30,40)$ for the length comparison, taking the lexicographically
last increasing pair on ties. Test both children. Replacing vertex $j$
by its midpoint with $i$ and doubling all vertices substitutes $2x_i+x_j$
for $x_i$, retains $x_j$ and doubles the other variables. The binomial
expansion gives the child coefficients over integers. All leaves pass in
2613 visits through depth 76. The entropy identity applies to fixed
frequencies of the five classes. There is no upper bound here for
subdividing a sphere into more classes or for unrestricted deletion.

## Two layers suffice

Take all 20-bit words of weight 7 or 12. For weights in a set $S$, the
contribution at endpoint weights $i,j$ and middle weight $k$ is
$$
 A_n(i,j,k)=\binom ni\sum_{t=\max(0,i+j-n)}^{\min(i,j,k)}
 \binom it\binom{n-i}{j-t}\binom{i+j-2t}{k-t}.
$$
Choose the two supports with intersection size $t$. The middle contains
that intersection and chooses its remaining ones from the symmetric
difference. Thus $M=\sum_{i\in S}\binom ni$ and $U=\sum_{i,j,k\in S}A_n(i,j,k)$.
For $n=20$ the eight terms, grouping the two endpoint orders when different, give

| Endpoint weights | Middle 7 | Middle 12 |
|---|---:|---:|
| 7, 7 | 1,997,005,510,800 | 25,374,389,040 |
| 7, 12 in both orders | 8,086,316,628,000 | 8,086,316,628,000 |
| 12, 12 | 152,246,334,240 | 8,299,081,847,550 |

So $M=203490$, $U=26646341337630$ and (1) holds. The gain comes from
the small counts when both endpoints occupy one layer and the middle
occupies the other. Two more checks of (1) are

| $n$ | Allowed weights | $M$ | $U$ | Rate at $r=1$ (rounded) |
|---:|---|---:|---:|---:|
| 36 | 14, 21 | 9364199760 | 25854995098755848640433680 | 0.207706671 |
| 43 | $2\bmod 8$ | 1032011954688 | 4627441504692957846715358415360 | 0.207648057 |

The last set imposes three parity conditions. On a weight-$w$ word the
elementary symmetric polynomials of degrees $1,2,4$ modulo two give
the low three bits of $w$, by factoring $(1+T)^w$ over $\mathbb F_2$.
Fix their values to $0,1,0$.

## Sixteen simultaneous pairs of layers

**Theorem (Hypercube rate).** For the largest size $gp(Q_N)$ of a set
with no three distinct words on a geodesic,
$$
 \liminf_{N\to\infty}\frac{\log_2 gp(Q_N)}{N}
 \ \ge\ \frac{1}{94}\log_2
 \frac{423263232^3\cdot56180}{5186376144441519575093847}
 \ >\ 0.20901816672.
$$

The two-layer idea can be imposed from several centres at once.
Index sixteen blocks of three bits by $a\in\mathbb F_2^4$.
Use the sixteen centres constant on each block with value $a\cdot b$
for $b\in\mathbb F_2^4$. Require distance 20 or 28 to **every** centre.
Fix the first bit of block zero to zero and delete it to obtain $C$ of
length 47. Complementing blocks by any linear function of $a$ permutes
the centres and preserves the fixed bit. Thus $C$ is also a union of
cosets of a four-dimensional subspace.

**Proposition (Block counts).** This code has $M=423263232$ and
$U=92319716532523576320$. For $h$ equal to the weight in the two
remaining positions of block zero, the coefficients of $V$ are

| Power | Number of ordered triples |
|---:|---:|
| $-2$ | 11342488435149392640 |
| $-1$ | 20472912882442460160 |
| $0$ | 29247773592317575680 |
| $1$ | 20176939189438940160 |
| $2$ | 11079602433175207680 |

**Proof and finite verification.** Before shortening write $w_a$ for a
block weight, $s_a=3-2w_a$ and $H_{ba}=(-1)^{a\cdot b}$.
The signed correlation $48-2d$ to centre $b$ is $(Hs)_b$.
As $H^2=16I$, the allowed profiles are exactly
$$
 w=(6\mathbf{1}-He)/4,\qquad e\in\{-1,1\}^{16},\qquad
 (He)_a\in\{-6,-2,2,6\}\ \text{for every }a.
$$
The [integer checker](replay/check_hypercube.py) enumerates all $2^{16}$
choices, finding 14336 profiles. Each has ten entries in $\{1,2\}$,
also forced by $\sum s_a^2=64$. Each represents $3^{10}$ words.
Global complementation preserves the set, so shortening halves its size.

For three profiles $x,y,z$ the number of unshortened triples is
$\prod_a A_3(x_a,y_a,z_a)$. There is no ordering restriction between
the profiles. To compute the shortened polynomial directly, replace
the factor for block zero by $A_2(x_0,y_0,z_0)T^{x_0+y_0-2z_0}$,
with impossible weights contributing zero. In either count a block
contributes one of six legal bit patterns at each position, so the
exponent for the marked block after shortening is between $-2$ and $2$.

The following equivalent calculation makes the replay small.

1. For each profile triple sum over all 48 choices of a marked bit
   where the three symbols agree. For $000$ in block $a$ use exponent
   $x_a+y_a-2z_a$. For $111$ negate that exponent, corresponding to
   complementing all words first. For fixed local weights use the numbers
   of such incidences among the $A_3$ local triples in place of that
   factor. The checker tabulates them by looping over $8^3$ triples.
   The final sum is $96V(T)$ by global complementation and coordinate
   transitivity (translate blocks and permute within blocks).
2. This sum is invariant under affine permutations of block indices
   and under complementing all blocks where a linear form is one.
   The former permute centres up to complementation, the latter permute
   centres. Complementing a marked block swaps $000$ with $111$ and
   changes the sign of its weight difference, preserving the contribution.
   The checker closes one first profile under translations, elementary
   shears and the four coordinate forms, checking equality with the full
   list. Thus fix $x$ equal to zero on $\{0,1,2,4,8,15\}$ and two elsewhere
   (indices in binary), multiplying by 14336.
3. For this $x$, use five permutations interchanging adjacent elements of
   the displayed six-point list. The checker verifies each extension is
   affine, bijective and fixes $x$. It partitions the second profiles into
   62 orbits under these permutations. For each representative sum over
   **all** third profiles and multiply by the orbit size. Zero products
   contribute nothing. Otherwise divide out the marked local factor
   exactly before multiplying by its incidence counts. The unmarked
   sum per fixed first profile is 38638274218411095.

This proves the table with repetitions included. In particular
$F=218114188885/179151763563085824$ and $F^{1/47}=0.7484430908\ldots$.
Simple deletion gives $0.2090177360\ldots$. The negative first moment
of the displayed powers suggests taking $r$ slightly larger than one.
Substitution gives
$$
 V(160/159)=5186376144441519575093847/56180 < U.
$$
The weighted deletion lemma proves the length-47 bound. The checker bounds
logarithms by the odd-power series for $2\operatorname{arctanh}((x-1)/(x+1))$
on $1\le x\le2$ with a geometric tail bound.

## A quadratic alternative over 128 symbols

**Proposition (Quadratic encoders).** Injective Boolean encoders of
degree at most two with general position image attain limsup rate at
least $47/225=0.208888\ldots$.

Use all 128 words of the once-shortened Nordstrom–Robinson code.
Their distances are $6,8,10$, so no interval contains a third word
($10<6+6$). The [finite checker](replay/check_hypercube_small.py)
generates the full code by the systematic octacode matrix $[I\mid A]$,
$$
 A=\begin{pmatrix}3&1&2&1\\1&2&3&1\\3&3&3&2\\2&3&1&1\end{pmatrix}
 \quad\text{over }\mathbb Z/4.
$$
For each symbol $a+2b$ use bits $(b,b+a\bmod 2)$. The first eight
coordinates are invertible linear functions of the eight input bits.
The low bit in any output sum is linear. Its high bit adds the high
bits and all pair products of low bits modulo two, since
$\binom t2\bmod2$ is the second bit of $t$. Thus fixing the first
systematic bit to zero gives the stated seven-input quadratic map.

[Randriambololona, pp. 3–4 and Corollary 11](https://arxiv.org/pdf/1010.5764#page=11)
uses 121 of the 128 words for the square alphabet. The corollary
applies over a perfect field to a curve with $N>4g$ rational points,
giving a linear intersecting code of length $N$ and dimension
$\ge (N-g)/2$. The doubling step in Lemma 9 explicitly handles
positive characteristic. The balanced split $7=3+4$ in
[Bassa, Beelen, Garcia and Stichtenoth, Theorems 1.1–1.2](https://arxiv.org/pdf/1202.5922#page=4)
is coprime. Over $\mathbb F_{2^7}$ their tower has growing genera and
limiting $N/g\ge 2/(1/7+1/15)=105/11$ (Corollary 3.2 and (26)).
Consequently $N>4g$ eventually and the outer rate is asymptotically
at least $(1-11/105)/2=47/105$.

For distinct outer words $x,y,z$, the nonzero differences $x-z,y-z$
have a common support position. There the middle symbol differs from
both endpoints. Equal endpoint symbols force a violation, and unequal
ones do too by inner separation. The outer encoder is binary linear
in a basis of $\mathbb F_{128}$, so block substitution preserves degree
at most two. The binary rate bound is $(7/15)(47/105)=47/225$.
The weighted construction does not use either imported theorem.

## Finite obstructions

**Proposition (Unrestricted triple bounds).** For every binary set
with the indicated length and cardinality the following are lower
bounds on $B$, counting endpoint order only once.

| $n$ | $M$ | Lower bound | $M$ | Lower bound |
|---:|---:|---:|---:|---:|
| 12 | 50 | 1 | 64 | 277 |
| 13 | 74 | 1 | 81 | 99 |
| 14 | 111 | 6 | 128 | 367 |
| 15 | 165 | 4 | | |
| 16 | 249 | 10 | 256 | 136 |

Thus $gp(Q_n)\le 49,73,110,164,248$ respectively for $12\le n\le16$
by heredity. To beat a comparison rate $\log_2 A/(2L)$ by ordinary
deletion one needs
$$
 (2M^2-M+2B)^L A^n<M^{3L}.
$$
The table gives the **largest** admissible $B$. A dash means even
$B=0$ fails. Each entry uses the exact comparison, including the
weighted length-47 ratio and $(A,L)=(P_*,63)$.

| $(n,M)$ | Survey $\beta$ | Length 47 | $0.21$ | $R_*$ | $0.22$ |
|---|---:|---:|---:|---:|---:|
| 12, 64 | 84 | — | — | — | — |
| 14, 128 | 2346 | 1827 | 1485 | 255 | — |
| 16, 256 | 18579 | 15917 | 14165 | 7916 | — |

The minimum $M$ passing with $B=0$ is respectively $70,127,229$
against $R_*$ and $78,143,263$ against $0.22$. These are necessary
size tests since $(2M-1)/M^2$ decreases for $M\ge1$. At length 14
the universal lower bound $367$ rules out the new cutoff $255$.
At length 16 the lower bound $136$ leaves $7916$ open, though the
eight-coset obstruction
below rules it out for the indicated kernel. This does not decide
the older unrestricted targets $1827,15917$ or separation at
$(16,169),(17,256)$.

**Proof.** The three-point method is related to
[Schrijver, equations (19) and (24)](https://homepages.cwi.nl/~lex/files/codes.pdf).
Here a direct sum of squares suffices. For independent uniform $X,Y,Z$
write $u=X\oplus Z,v=Y\oplus Z$. Let $a,b,c,d$ count their coordinate
types $10,01,11,00$. Put $i=a+c,j=b+c$.
On $2k$ different uniformly ordered positions, form the product of
the $k$ differences of successive paired entries of $u$. Multiply by
a row value $f_i$ (zero outside $k\le i\le n-k$). Form the same
expression for $v$ with the same positions and row. The expectation
of their product is nonnegative by conditional independence given $Z$
and the positions, as it is an average of squares.

At fixed $u,v$ the average over positions is $f_i f_j P_k$, where
with falling factorials
$$
 P_k=\frac{2^k}{(n)_{2k}}
 \sum_{s=0}^k(-1)^s\binom ks(a)_s(b)_s(c)_{k-s}(d)_{k-s}.
$$
Indeed nonzero pairs use $10,01$ in either order with sign minus or
$11,00$ with sign plus. Also
$(1-M\mathbf{1}_{i=0})w_{a+b}$ has mean zero for arbitrary weights $w$,
since conditional on $X=Z$ the distance between $X,Y$ has its original law.
Hence the expectation of
$$
 \mathbf{1}_{c=0}+(1-M\mathbf{1}_{i=0})w_{a+b}
 -\sum_{\text{rows }(k,f)} f_i f_j P_k
$$
is at most $F$. Symmetrize over all six permutations of $a,b,c$
by exchangeability of the three words. The minimum $L$ over
$0\le a\le b\le c$, $a+b+c\le n$, is a lower bound for $F$.
The [certificates](replay/hypercube_squares.json) give $w$ and the
rows $[k,f_k,\ldots,f_{n-k}]$, with all weights and row entries except
the index $k$ scaled by $10^9$. The finite checker evaluates every
symmetrized value over the rationals and returns
$\lceil(M^3L-2M^2+M)/2\rceil$. Floating point semidefinite optimization
was used only to find rows. No optimality of the bounds is assumed.

## Changing the Nordstrom–Robinson cosets

**Proposition (Eight cosets).** Let $K$ be the translation kernel
$\{v:D+v=D\}$ of either code $D$ below. Among all unions of eight
different cosets of this fixed $K$, the minimum $B$ is attained by $D$.

| $D$ | $n$ | Kernel size | Minimum $B$ |
|---|---:|---:|---:|
| Full Nordstrom–Robinson | 16 | 32 | 32512 |
| Shorten at bit one and puncture bit two in the displayed Gray order | 14 | 16 | 5376 |

In particular neither minimum meets (1). The search includes every
injective encoder $Lx+q(y)$ with $L$ an isomorphism onto the indicated
kernel, $y$ three bits, and $q$ an arbitrary vector of quadratic Boolean
functions. The claim even allows arbitrary functions of those three bits.

**Proof.** Label cosets by a linear quotient map. Let $H(u,v)$ count
ordered pairs of disjoint-support words with those labels. Start at
$(0,0)$ and for each coordinate add its label to neither component,
the first, or the second. These three choices give exactly the table
by induction. For a set $R$ of eight labels the ordered count is
$$
 U=|K|\sum_{x,y,z\in R}H(x+z,y+z).
$$
Indeed, fixing the actual middle word permits these two differences
independently subject to disjointness. For $g(u)=2H(0,u)+H(u,u)$ and
$w=u+v$ minimize
$$
 J=g(u)+g(v)+g(w)+6(H(u,v)+H(v,w)+H(w,u))
$$
over all pairs of distinct nonzero labels $u,v$. These are the three
edge differences of a triangle of labels. Terms with exactly two
equal labels contribute $2g$ per unordered edge, and distinct labels
give twice the parenthesized sum per triangle. Each edge occurs in six
triangles, so
$$
 U/|K|\ge 8H(0,0)+\binom{8}{3}\min J/3.
$$
The finite checker finds $(H(0,0),\min J)=(93,288),(31,132)$ respectively
and tests equality for the actual eight labels of each $D$.

## Replay

From the repository root, with assertions enabled. Internal replay
used GCC 13.3.0 and CPython 3.12.3 on 64-bit Linux. The C++20 program
uses OpenMP only to distribute finite sums. The two Python checkers
for the older results and the new rational checker use the standard
library.

~~~sh
set -eo pipefail
mkdir -p .scratch
d=research/combinatorics/replay
g++ -std=c++20 -O3 -march=native -fopenmp "$d/check_hypercube_bent.cpp" -o .scratch/check_hypercube_bent
OMP_NUM_THREADS=8 .scratch/check_hypercube_bent | python3 "$d/check_hypercube_rate.py"
python3 "$d/check_hypercube.py"
python3 "$d/check_hypercube_small.py"
~~~

The pipeline regenerates 1811 nonzero rows from the three representatives
and the Walsh test, restores all orders, checks the marked tensors,
adds the 98 mixed entries, bounds the three- and five-class optima
and tests the integer cutoffs. The sphere routine is also checked
against literal enumeration for all centre triples up to translation
on the three-cube. The other
commands check the layers, length-47 polynomial, nine universal bounds,
survey cutoffs, inner distances and both complete coset comparisons.
The linked square certificates are the only separate data input.
These are internal checks. Independent replay, formal verification
and external review are outstanding.
