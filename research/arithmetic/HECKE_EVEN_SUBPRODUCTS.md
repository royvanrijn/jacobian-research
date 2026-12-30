# The even subproducts of the 431 prime graph

Take four primes with all six pairs active. Even knowing the rank and
entire two-primary Tate–Shafarevich group on each pair leaves **six
fresh fair bits** in the first pairing on the four-prime twist, in the
growing-base limit below. In fact the successive pairings on the new
curve follow the uniform alternating model all the way to extinction.

With five such primes there is already an exact constraint. On a
fixed pair of basis vectors $x_1,x_2$, the first entries on $12$,
$1234$, $1235$ and $1245$ sum to zero. The first three are jointly
uniform in the limit. The fourth is determined. At the [second pairing](HECKE_EVEN_DEGREE.md)
the four entries become independent when both inputs survive.

The distinction comes from a bit attached to a pair **and a third
vertex**. A triple has three such bits, according to which position
supplies the twist character. Reciprocity permutes a symbol together
with its coefficient map. It does not identify those three maps.

## Sampling and conclusions

Use the [prime graph](HECKE_TWO_RANDOM.md#local-switches-and-the-old-classes)
with $E=[1,-1,1,-9,-8]$, $G_d=E^{(d)}$, $V=E[2]$ and
\[
 Z=\{d>0\text{ squarefree}:d\equiv1\bmod8,\ (d/431)=1,\
                              \operatorname{Sel}_2(G_d)=0\}.
\]
Sample a fixed number $k$ of distinct labelled primes uniformly from
one cell in $(Y,2Y]$. These primes avoid $2\cdot431d$, have
$(p/431)=-1$ and share a residue modulo eight and a Legendre sign
at each prime divisor of $d$ splitting completely on $V$.
Write $x_i=x_{d,p_i}$ for the class obtained by switching just the
Kummer line at $p_i$, keeping the base conditions elsewhere.
Put $\Gamma_{ii}=0$ and let $\Gamma_{ij}$ for $i\ne j$ be the
unramified localization of $x_i$ at $p_j$ in binary coordinates.
This matrix is symmetric. **Active** means $\Gamma_{ij}=0$.

For an even subset $I$ put $D_I=G_d^{(\prod_{i\in I}p_i)}$. In
$U=\mathbb F_2^k$, with coordinate vectors identified with $x_i$, set
\[
 S_I=\ker\Gamma[I],\qquad
 F_{I,j}=2^{j-1}\operatorname{Sel}_{2^j}(D_I/\mathbb Q),\qquad
 C_{I,j}(x,y)=2^{j-1}\langle \widetilde x,\widetilde y\rangle_{\rm CT}
\]
where the kernel is extended by zero, the tildes denote lifts
of $x,y\in F_{I,j}$, and $1/2$ is read as one. Then $F_{I,1}=S_I$.
Indeed the even product is square at two, 431, infinity and the
split divisors. At the other divisors the ramified transposition
line is unchanged or local $H^1$ is zero. Switching all vertices
of $I$ therefore gives exactly the displayed equations, since
subtracting the singleton ramification leaves a base class. The
singleton classes are independent by inertia. Write $X_b=\sum b_i x_i$
for the cocycle obtained using fixed representatives.
By the [lifting rule](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group)
the forms are alternating and $F_{I,j+1}=\operatorname{rad} C_{I,j}$.
Write $C_I=C_{I,1}$ and $B_{ij}=C_{\{i,j\}}(x_i,x_j)$ on active pairs.

**Theorem 1 (First forms on every even subproduct).**
In the [three-colour ranges](HECKE_TWO_RANDOM.md#the-sampling-theorem),
the joint law of $\Gamma$ and **all** $C_I$ tends in total variation
to the following finite model. Fix $a,A>0$, $0<\eta<1$. Outside
$O(X/(\log X)^A)$ bases $d\in Z$ up to $X$, this holds uniformly in
the cell and $X^a\le Y\le\exp(X^{1-\eta})$. It also holds for any
one $Y\ge X^a$ with exceptions allowed to depend on $Y$.

1. Choose the upper entries of $\Gamma$ independently and fairly.
2. Independently take uniform alternating forms $H,H_1,\ldots,H_k$
   on $U$. On $S_I$ use
   \[
     C_I=Q_I+\left.(H+\textstyle\sum_{r\in I}H_r)\right|_{S_I},
     \qquad
     Q_I(b,c)=\frac{b^{\mathsf T}\Gamma c}{2}
                       +\sum_{i<j}\Gamma_{ij}b_i c_j\pmod2.       \tag{1}
   \]
   The numerator uses integer zero-one lifts. It is even since
   $b,c\in S_I$. Changing an input by twice a vector supported on
   $I$ changes the quotient by an even number. This gives bilinearity,
   and the triangular term cancels the diagonal.

The affine support in (1) holds **pointwise**. For the conditional
law keep any prescribed active pair bits. Write
$L_{ij}=H_{ij}+(H_i)_{ij}+(H_j)_{ij}$ and $T_{ij;r}=(H_r)_{ij}$
for $r\ne i,j$. These are independent fair coordinates before
conditioning, and $L_{ij}=B_{ij}$ on active pairs. Before restriction to $S_I$, the random part
of (1) on the coordinates in $I$ has entries
\[
                L_{ij}+\sum_{r\in I\setminus\{i,j\}}T_{ij;r}
                    \qquad(i<j,\ i,j\in I).                       \tag{2}
\]
In fact the conditional model for the first forms remains valid
given the ranks and full two-primary groups of **all** pairs in
the ranges of Theorem 2 below, in the joint total variation sense.
For **each fixed** $d\in Z$ one may instead sample the actual
graph and old bits at scale $Y$, then use (2) with fresh independent
remaining coordinates. The total variation error for all the first
forms tends to zero as $Y\to\infty$. In particular the conditional
law holds on every old pattern of positive lower frequency.
The absolute law of the old bits at fixed base stays open.

**Theorem 2 (Higher forms and groups).**
Use the [entire-group ranges](HECKE_TWO_SHA_GRAPH.md#the-law).
Fix $a>0$, $0<\lambda<1/2$ and $0<A<(1-2\lambda)/3$. Outside
$O(X/(\log X)^A)$ bases as above, uniformly in the cell and
\[
                  X^a\le Y\le\exp\exp((\log X)^\lambda),           \tag{3}
\]
the following statements hold in the limit. For a single common
scale with its own exceptional set one may replace $\lambda$ by
$2\lambda$ in the upper endpoint.

For a fixed list of distinct even sets, test the forms at step
$j$ on wedges $t_I\in\bigwedge^2 F_{I,j}$. Put
\[
       M(t)=(m_0,m_1,\ldots,m_k),\qquad
       m_0=\sum_I t_I,\quad m_r=\sum_{I\ni r}t_I
                           \quad\text{in }\bigwedge^2 U.           \tag{4}
\]
At every fixed $j\ge2$ the sign of $\sum_I C_{I,j}(t_I)$ has mean
$o(1)$ if $M(t)\ne0$, with value zero off the specified graph and
specified history through $j-1$ on that list. A history gives all
earlier forms on their successive domains.

If (4) is injective on the direct sum of the initial wedge spaces,
then given the graph the curves have independent histories, taking
a uniform alternating form on each successive radical. This holds
through every fixed depth and gives convergence in total variation
of the ranks and entire two-primary groups. In the model each rank
is zero. The number of cyclic summands of order $2^j$ is
$\dim F_{I,j}-\dim F_{I,j+1}$.

This applies to **all pairs and any one further even product**,
on every graph. For a nonzero coefficient at $ij$ on the larger
set take $m_r$ for any third vertex of that set. With the larger
wedge zero, the separate pair coordinates in $m_0$ suffice.
More generally, any two distinct larger sets can be included with
all pairs, by distinguishing their supports away from $i,j$.
In particular for $k=4$ this gives every even subproduct at once.

### Four primes

When all six pairs are active, $S_{1234}=U$ and $Q_{1234}=0$.
For example the $12$ entry is $B_{12}+T_{12;3}+T_{12;4}$.
Each of the six entries uses its own two new bits. Conditional on
any of the 64 old bit patterns, each new matrix thus has limiting
probability $1/64$. The Pfaffian is
\[
                    c_{12}c_{34}+c_{13}c_{24}+c_{14}c_{23}.
\]
It is one for $7\cdot4=28$ matrices, by the dot product of two
binary triples. One matrix has rank zero and the remaining 35
have rank two. The probabilities of four-Selmer image dimensions
$0,2,4$ are consequently $28/64,35/64,1/64$.
The image is zero exactly when the rank is zero and
$\operatorname{Sha}[2^\infty]\simeq(\mathbb Z/2)^4$, by Kummer
and the absence of rational two-torsion. Hence the conditional
probability is **$7/16$ in the limit**, also given any fixed six
rank-zero pair outcomes $(\mathbb Z/2^{e_{ij}})^2$, $e_{ij}\ge1$,
in (3). These have positive limiting probability.
For an all-active set of $2s\ge4$ vertices the analogous answer is
$\prod_{i=1}^s(1-2^{1-2i})$ by the
[alternating form count](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero).

[Kim–Yu, Theorem 2 and Corollary 4](https://arxiv.org/pdf/2612.30264#page=3)
give infinitely many twists with large elementary direct summands,
including for elliptic curves without rational two-torsion. Here the
population is restricted and the law specifies the correlations
between twists. The [shared-plane test](HECKE_SHARED_PLANES.md#the-vertex-test)
varies a common auxiliary product with fixed vertices. Its first
translation alone disappears on subtracting the old pair bit from
the corresponding entry on the four-prime curve. We first vary the
vertices themselves.

## Exact relations and the carry at a vertex

We prove that $M(t)=0$ implies
$\sum_I C_I(t_I)=\sum_I Q_I(t_I)$ identically. Here $Q_I$ in (1)
is alternating and bilinear on $S_I$ as checked above.

Expand each $t_I$ into wedges $b\wedge c$ in $S_I$. Define **ordered**
matrices $T_0=\sum bc^{\rm tr}$ and $T_r=\sum_{I\ni r}bc^{\rm tr}$,
summing over the resulting list. All are symmetric by (4).
We can arrange $T_0=0$ by appending pairs $(z,z)$, which contribute
zero to both forms. Indeed the entries of $T_0$ on edges of $\Gamma$
sum to zero at each vertex by $b_v(\Gamma c)_v=0$. As in
[the cancelling-wedge argument](HECKE_PRIME_DEPTH.md#cancelling-wedges),
split this even graph into cycles and split along chords of $\Gamma$,
counting each chord twice. Use the squares $zz^{\rm tr}$ of the
resulting chordless cycle indicators, then of nonedge pairs and
singletons to clear all entries. Each $z$ is in the kernel on its
support. For odd support enlarge that support by one auxiliary prime
of the cell with all incidences zero, extending $z$ by zero.
Choose such a prime even if no odd support arises. It need not lie
in the sampling interval and its coordinate in every input stays zero.
Such a prime exists by [the Frobenius prescription](HECKE_TWO_FRONTIER.md#choosing-the-anchors).
We include this vertex throughout the argument. All $T_r$ remain
symmetric. Since all sets are even, $\sum_r T_r=0$.

### Cochains and the diagonal calculation

Use [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
with the four-torsion sequence, the binary Weil cup product and local
invariants read in bits. Identify all four-torsion groups by twisting.
For each fixed representative $x_i$ choose a global cochain lift $f_i$
to four-torsion. Lift $X_b$ by $f_b=\sum b_i f_i$ with coefficients
zero or one. Writing $\chi_r=\chi_{p_r}$, we have
\[
 \partial_I f_b=\sum_i b_i\partial_{G_d}f_i+
                 \sum_{r\in I}\chi_r\smile X_b
\]
in $V$, since the sign change adds the double. In the sum of all
$\partial_I f_b\smile X_c$ the first terms cancel by $T_0=0$.
Let $q$ on $V$ be one off zero and zero at zero. It is invariant
and has polar form $e$, the binary Weil pairing. For symmetric $T$ put
\[
 P_T(g)=\sum_i T_{ii}q(x_i(g))+
            \sum_{i<j}T_{ij}e(x_i(g),x_j(g)).
\]
The cocycle law gives $\partial P_T=\sum_{ij}T_{ij}x_i\smile x_j$
and $P_{zz^{\rm tr}}=q(X_z)$. Thus for the sum we may use the
single global primitive $\sum_r\chi_r\smile P_{T_r}$.
Its difference from the sum of any individual primitives is a global
Brauer cocycle and has total invariant zero by reciprocity.
With $F_{I,b}$ a local four-Kummer cocycle lifting $X_b$ exactly,
the total local expression is
\[
 \sum (f_b-F_{I,b})\smile X_c+\sum_r\chi_r\smile P_{T_r}.
\]
All lift differences here lie in $V$.

We need a local fact at a transposition, for two twists differing by
an unramified bit $\delta$ and both good or both ramified. For a common
local Kummer cocycle $x$ let $D$ be the difference of two four-Kummer
lifts, so $\partial D=\delta\smile x$. Consider
\[
                 D\smile x+\delta\smile q(x).
\]
Its invariant is independent of lifts by Kummer exactness and isotropy.
Replacing $x$ by $x+\partial P$, add the respective coboundaries
of a half of $P$ to the lifts. Then $D$ changes by $\delta\smile P$.
Since $q(\partial P)=P\smile\partial P$ pointwise and
$P\smile x+e(x,\partial P)=x\smile P$, the expression changes by
$\partial(D\smile P)$. Thus the invariant vanishes on the zero class
and also in the good case by unramified lifts.

For the ramified line it suffices to treat a generator occurring as
localization of a global Selmer class $x$ on one of our curves.
Take two fresh transpositions $s,t$ with $x$ locally zero at both
and $st$ locally square at all old bad places and vertices except
the given place, where it gives the nonsquare unit. Indeed prescribe
the residues at two and the odd primes by quadratic characters,
taking both nonsquare at 431. These are compatible with transpositions
since the residual field's only quadratic subfield is
$\mathbb Q(\sqrt{-431})$. Over the residual and quadratic fields the
evaluation of the nonzero class $x$ fills $V$ by
[the evaluation argument](HECKE_SHARED_PLANES.md#proof-of-the-vertex-test).
Thus we can make its Frobenius values zero and use Chebotarev.
The class belongs to both Selmer groups before and after twisting by
$st$. Compare the two diagonal values with the same global cochain
lift and with primitive for the sum $\chi_{st}\smile q(x)$. Both values
are zero. The contributions at $s,t$ vanish by the coboundary calculation
(which works also for ramified $\delta$), at split places by identical
lifts and elsewhere by unramifiedness. This proves the claimed vanishing
at the given place.

### Local contributions to the relation

At old places with all even products square take the same lifts,
summing individual lifts with integer coefficients. The local terms
cancel by $T_0=0$ and $\sum_r T_r=0$, since the $\chi_r$ agree there.
At a transposition dividing $d$ the twist depends on one unramified
bit. Take individual lifts for its two values. The constant terms
cancel by $T_0=0$. For each $r$ the remaining expression is linear in
$T_r$. Write that matrix as a sum of squares (use basis vectors and
their pairwise sums). On $zz^{\rm tr}$ we obtain the preceding local
calculation with $x=X_z$ and $\delta=\chi_r$ locally. If the ramified
line occurs among the original $x_i$ then a generator occurs globally, by taking a
pair consisting of that singleton and the auxiliary vertex. At three-cycles all classes are
locally zero and the same calculation with coboundaries suffices.
Outside these places and the vertices take unramified cochains and
lifts, giving zero invariant (choose $f_i$ by pointwise sections).

At vertex $v$ write $x_i=\mathbf1_{i=v}x_v+\Gamma_{vi}u+\partial P_i$
locally, with $P_v=0$ and $u$ generating the unramified line.
Write $\eta_v(I)$ for the unit bit from the other primes of $I$.
For its two values take lifts $R_\eta$ of $x_v$ for the ramified twists
and $L_\eta$ of $u$ for the good twists. Use the formal sum
\[
       b_v R_\eta + \Big(\sum_i\Gamma_{vi}b_i\Big)L_\eta
                    +\sum_i b_i\partial_I\widetilde P_i,
            \qquad 2\widetilde P_i=P_i .
\]
For a genuine lift reduce the integer coefficient of $L_\eta$ modulo
two. Indeed when $v\in I$ it is even and otherwise $b_v=0$.
The discarded term in $V$ is the carry
$\lfloor(\Gamma b)_v/2\rfloor u$. Its cup with $X_c$ contributes
$c_v\lfloor(\Gamma b)_v/2\rfloor$ by duality of the two lines.
Summed over vertices this is $b^{\rm tr}\Gamma c/2$ modulo two.

For the formal sums the constant terms again cancel by $T_0=0$.
For $r\ne v$ the variable terms on a square $zz^{\rm tr}$ in $T_r$
have the preceding diagonal expression with $\delta=\chi_r$ and
\[
 D=z_v\Delta R+(\Gamma z)_v\Delta L+\delta\smile\sum_i z_i P_i ,
\]
where the differences are zero for the trivial bit. This follows by
subtracting the lifts for unit bit zero, using that each difference is
$V$-valued. The matrix $T_r$ pairs the functionals $z_v$ and
$(\Gamma z)_v$ to zero by the kernel equations. Hence it is a sum
of squares with one or the other functional zero. Indeed use these
two as the first dual coordinates when independent and expand
symmetric entries by squares as above, with no mixed entry between
them. The zero row case is immediate. On each square $D$ now compares
genuine lifts on one line, so the invariant is zero. The ramified
generator here occurs on the active pair with the auxiliary vertex. For the auxiliary vertex
itself all input coordinates there are zero. For $r=v$,
$T_v$ kills the row of $\Gamma$ by the kernel equations and kills the
coordinate at $v$ by $T_0=0$ using the complementary sum over
$I\not\ni v$. Expand in squares in the common kernel. Only the
coboundary variation $D=\chi_v\smile\sum_i z_i P_i$ remains, again with zero invariant.

Thus only the carries contribute. The upper triangular terms of
$Q_I$ sum to zero by $T_0=0$, proving the relation. By finite duality
the annihilator of $\ker M$ is the image of the dual map, exactly
the translations by $H,H_r$ in (1).

### An odd sum on the Petersen graph

The shift in (1) can be essential. Label the ten vertices by two-element
subsets of $\{1,\ldots,5\}$, writing $uv$ for $\{u,v\}$, and set
$\Gamma_{XY}=1$ for disjoint $X,Y$. Add these hundred first bits.

* Take the thirty active pair bits for intersecting vertices.
* For each ordering $u,v,w,z,h$ up to exchanging $w,z$, take the
  bit on $\{uv,uw,uz,vh\}$ at $e_{uv},e_{uw}+e_{uz}$.
* For $i<j$ take the symmetric difference of the two stars of $i,j$
  (a star consists of the four vertices containing that letter).
  Test on the two star indicators with $ij$ removed from each.

These graphs are two isolated points, a three-vertex path plus an
isolated point, and a six-cycle respectively. Each test is on a basis
of the kernel plane. Each disjoint coordinate $X,Y$ occurs only in
the last family, for one letter from each, giving four occurrences
whose sets sum to zero since each star occurs twice.
At $uv,uw$ the first and last families each contribute once, the
last using the stars of $v,w$. The middle family contributes four
times by choosing the singleton and ordering the two remaining letters
$z,h$. The four sets sum to the indicator of $\{vz,vh,wz,wh\}$,
exactly the sum from the other two families. Thus $M(t)=0$.

Only the cycles contribute to $Q_I$. Their halves are all three,
with even sum. In lexicographic vertex order, each disjoint $X<Y$
contributes to the upper triangular sum once per choice $i\in X$,
$j\in Y$ with $i<j$. This count is odd just for interleaving pairs,
one partition on each of five four-letter subsets. Hence the hundred
bits sum to **one**. An odd number of these twists have rank zero
and two-primary group $(\mathbb Z/2)^2$.

## Three differences on a prescribed graph

For $t$ as in (4) at level one, write $m_r(ij)$ for a coordinate
in the basis $x_i\wedge x_j$. We prove a weighted statement. Fix
$\Gamma$ and suppose
\[
                       m_r(ij)=1\quad (i,j,r\text{ distinct}).     \tag{5}
\]
Put the sign $(-1)^{\sum C_I(t_I)}$ equal to zero off that graph
or on collisions. Its mean multiplied by **any product** of
one bounded weight per pair of positions, each of modulus at most
one, is $O_k(Y^{-\delta})$ for some absolute $\delta>0$ if
$\omega(d)=o(\log Y)$ and the cell size is $Y^{1-o(1)}$.
Here and below the asymptotic size assumptions must hold uniformly
for a uniform bound. They follow in both growing ranges from the
[cell count](HECKE_TWO_RANDOM.md#how-many-primes-are-in-a-cell)
after the stated exceptions, and for fixed $d$ from primes in progressions.

Fix the other $k-3$ vertices. Relabel the three moving slots $1,2,3$.
Let $S$ consist of two, infinity, 431 and all prime divisors of $d$.
Partition each moving slot by the prime's local squareclasses on
$S$ and its singleton's local classes there. Also fix all Legendre
signs between different positions, in both directions. The total
number of parts is $2^{O_k(1+\omega(d))}$ by the local dimensions
in the [switch calculation](HECKE_TWO_RANDOM.md#local-switches-and-the-old-classes).
These restrictions use only individual vertices and pairs.

Within a part, take two choices $p_l,p'_l$ in each moving slot.
Consider the eight corners indexed by $\epsilon\in\{0,1\}^3$, with
bit one selecting the primed vertex. Require all corner tests for the
graph, profiles, signs and distinctness. For now take all six primes
distinct. Put
\[
   \xi_l=\chi_{p_l p'_l},\quad u_l=x_{d,p_l}+x_{d,p'_l},\qquad
   \Phi_l=(\xi_l,u_l)\ \in H^1(\mathbb Q,\mathbb F_2\oplus V).
\]
Here $\chi$ denotes an additive quadratic character. Each $\Phi_l$
is locally zero on $S$, at every fixed vertex and at the primes in
both other slots. For the last two assertions use equality of the two
Legendre signs and equality of the two unramified singleton coordinates.
This works even if those coordinates are both one. There is no test
between the two alternatives **within** a slot.

Use [Koymans–Smith, Definition 2.2, Lemma 2.3 and Proposition 2.4](sources/koymans-smith-cubic-twist-pairing-2405.09311v1.pdf#page=7).
At each bad place at least two of the three inputs vanish as local
classes. Thus one vanishes and all pair cups against local invariants
vanish for *any* of the coefficient maps below. Elsewhere the cups
are unramified. This verifies admissibility, including at two.
Use binary bits for signs, and $e$ for the binary Weil pairing.

### Computing the cube

Consider one term $C_I(b,c)$ of the test with $b,c\in S_I$. A missing
slot gives zero after summing the eight bits. Otherwise use actual
cocycles, chosen once per prime. In the common underlying groups put
\[
 X_\epsilon=X_0+\sum_l\epsilon_l b_l u_l,\qquad
 Y_\epsilon=Y_0+\sum_l\epsilon_l c_l u_l,\qquad
 \xi_\epsilon=\sum_l\epsilon_l\xi_l .
\]
They are the two inputs and the twist relative to corner zero.
In [Morgan–Smith, Definition 3.2](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=11)
take a global cochain lift in four-torsion
$f_\epsilon=f_0+\sum_l\epsilon_l b_l f_l'$ of $X_\epsilon$, using
arbitrary pointwise lifts of $X_0,u_l$ sending zero to zero. This
sum uses integer zero-one coefficients in the four-torsion group.
Writing $\partial_\epsilon$ for the twisted differential, we have
\[
     \partial_\epsilon f_\epsilon
      =\partial_0 f_\epsilon+\xi_\epsilon\smile X_\epsilon
                    \quad\text{in } V.
\]
Indeed a sign change adds the double of the acted-on point.
Summing the differentials of the eight global correcting cochains
therefore gives
\[
  \sum_\epsilon \partial_\epsilon f_\epsilon\smile Y_\epsilon
       =\sum_{l,i,j\ {\rm distinct}} b_i c_j\,
                             \xi_l\smile u_i\smile u_j .          \tag{6}
\]
The two $V$ factors use $e$. Only monomials involving all three
variables survive. We can replace the sum of the eight global
corrections by the sum of symbol primitives on the right, since the
difference is a global Brauer cocycle. This uses reciprocity over
all places, without requiring each individual correction to be binary.

At an old place or fixed vertex the local twist is constant and
each $u_i$ is a coboundary. Use a local four-Kummer lift at zero
plus the corresponding sum of lifted coboundaries. The difference
from $f_\epsilon$ is affine in $V$, so its cup with $Y_\epsilon$
sums to zero. This is the symbol correction with each scalar input
trivialized by zero.

At either prime of slot $l$ the local twist depends only on
$\epsilon_l$. For $i\ne l$ write $u_i=\partial P_i$ locally,
$2\widetilde P_i=P_i$. Use the local lift
\[
       Z_{\epsilon_l}+\sum_{i\ne l}\epsilon_i b_i
                                  \partial_\epsilon\widetilde P_i ,
\]
where $Z_0,Z_1$ are four-Kummer lifts for the two choices with
the other two bits zero. These exist since both are legal corners.
Subtract from $f_\epsilon$. The constant and single-variable
differences are $V$-valued, and the only quadratic terms are
$\epsilon_l\epsilon_i b_i\,\xi_l\smile P_i$. Thus on cupping with
$Y_\epsilon$ and summing, the local result is
\[
                \sum_{i,j\ne l,\ i\ne j}
                         b_i c_j\,\xi_l\smile P_i\smile u_j .
\]
This is exactly the local correction for (6), trivializing the
middle input when the scalar comes from this slot and otherwise
the scalar. Elsewhere unramified local lifts and unit-valued
unramified symbol primitives give zero invariant. If a place
has been added to the minimal bad set of an individual symbol,
one may use the same formula there by
[the unramified argument](HECKE_TWO_FRONTIER.md#local-tests-and-primitives).

Consequently the corner sum is the sum of the bits
$b_i c_j[\xi_l,u_i,u_j]$ over distinct indices. The sign convention
for subtracting the primitive is immaterial for binary symbols.
Use reciprocity to put the slots in order. With $(a_l,v_l)$ in
$\mathbb F_2\oplus V$ the product of the eight
test signs is the single symbol on $\Phi_1,\Phi_2,\Phi_3$ for
\[
  P=\sum_{l=1}^3 m_l(ij)\,a_l e(v_i,v_j),
                       \qquad \{i,j\}=\{1,2,3\}\setminus\{l\}.    \tag{7}
\]
Indeed each orientation contributes to the same exterior coordinate.
Combining maps is legitimate directly in Definition 2.2, by using
one locally trivial slot for the full input at each place and adding
the primitives. In multiplicative notation (7) means $(-1)^P$.

### Applying the trilinear estimate

Use [Koymans–Smith, Notation 3.1 and Theorem 3.2](sources/koymans-smith-cubic-twist-pairing-2405.09311v1.pdf#page=13)
over $\mathbb Q$ with all three modules $\mathbb F_2\oplus V$.
The exceptional set $\{\infty,2,431\}$ is independent of $d$. Outside it the two ramified primes
of $\Phi_l$ are exactly $p_l,p'_l$, with inertia values in
\[
                       M^*=\{(1,v):v\ne0\}.
\]
This follows from the ramification of a singleton at its own prime
and cancellation on $S$. The subset is stable under Galois and
unit scalars. Each height is $p_l p'_l\le4Y^2$. The three inertia
vectors can be conjugated independently. The vectors of the three
Weil values in (7) include
\[
                    000,\quad 011,\quad 101,\quad 110,\quad 111
\]
according as all three nonzero vectors coincide, exactly two coincide,
or all differ. They span $\mathbb F_2^3$. Thus (5) gives precisely
the nontriviality required by their (3.1), even for three coefficients
equal to one.

Let $N$ be the cell size. For one part let $f$ be the sign with all
its graph and part indicators, extended by zero. The eighth power
of the absolute normalized mean with the additional pair weights is
bounded by
\[
            \mathbb E_{p_1,p'_1,p_2,p'_2,p_3,p'_3}
                         \prod_{\epsilon}f(p^\epsilon).
\]
Use independent draws in the original cell. Apply Cauchy–Schwarz
successively, first squaring the average in slot one and dropping
the weight on slots two and three, then duplicating slot two and
finally slot three, dropping the weights missing each new slot.
Any one-variable weights can be placed on incident pairs.

Repeated primes cost $O(1/N)$. On distinct primes the indicator of
all eight legal corners factors into tests on single or paired
**slots**, now with two primes per slot. The scalar projection of
$\Phi_l$ recovers the unordered pair. Split the two orders in each
slot and extend the tests by zero on the full height sets of the
theorem. The unnormalized sum is therefore
\[
       \ll Y^{6-2c}(\log Y)^C
\]
for absolute $c>0,C$, using heights $4Y^2$. The modules, splitting
field and finite list of maps are fixed. Divide by $N^6$, take
eighth roots, sum over $Y^{o(1)}$ parts and average the frozen
vertices. Passing to sampling without replacement costs a factor
$1+O_k(1/N)$. This proves the claimed saving.

The [absolute two-prime formula](HECKE_TWO_FRONTIER.md#a-two-anchor-formula-for-one-absolute-bit)
still has shared rational primes in different arguments of its
scalar symbol. In (7) each entire pair of primes belongs to a
single argument. This is why the height bound saves a power here.

### Recovering the conditional law

Suppose now that (5) fails for every triple. For an inactive pair
$\Gamma_{ij}=1$, on any kernel containing $i,j$ as indices,
$b_j=\sum_{r\ne i,j}\Gamma_{ir}b_r$. Consequently
\[
                  m_0(ij)=\sum_{r\ne i,j}\Gamma_{ir}m_j(ir)=0.
\]
Indeed the formula on wedges uses the $i$ coordinate and that row
equation. Sets omitting $i$ contribute zero, and $m_j$ requires $j$.
Thus $m_0$ is supported entirely on active pairs. Add the old
pair tests with these coefficients. The new $m_0$ is zero, all
distinct-index coefficients stay zero and $m_i(ij)=m_j(ij)=m_0(ij)$.
The exact relation above now evaluates this character entirely
from $\Gamma$ and the old bits.

In model (2) exactly the same characters are constant given these
data. All others average to zero thanks to a free $T_{ij;r}$.
Fourier inversion on the finite product of form spaces gives the
model frequencies times the **actual** old-pattern frequencies,
up to $O_k(Y^{-\delta})$. One may include any product of bounded
pair weights on both sides, since the argument for (5) permits them.
This proves Theorem 1 by the three-colour theorem, or conditionally
for a fixed base by summing absolute errors over the finitely many
patterns. At fixed base every graph has limiting probability
$2^{-\binom{k}{2}}$ by [Proposition 4](HECKE_TWO_RANDOM.md#cancellation-when-both-primes-move)
for the adjacency sign (take $X=Y$, then telescope the indicators).
Thus even at one fixed base, conditional on the six pairs being
active, the new matrix is asymptotically uniform jointly with the
actual distribution of the six old bits.
In particular on a fully active graph the increments for a fixed
$ij$ are a uniform functional on the even subsets of the other
vertices, independently for each $ij$. Two coefficient lists for
this functional differ by a constant vector. This gives the
five-vertex relation in the introduction.

## Higher pairings over growing bases

Fix $t\ge2$, the graph and a history through $t-1$. We bound the mean
of $(-1)^{\sum_I C_{I,t}(t_I)}$, extended by zero off these data.
We assume either $\sum_I t_I\ne0$ in $\bigwedge^2 U$ or
$\sum_{I\ni r}t_I\ne0$ for some vertex $r$. We adapt the
[vertex test](HECKE_SHARED_PLANES.md#proof-of-the-vertex-test)
to [marked base primes](HECKE_TWO_SHA_GRAPH.md#simultaneous-comparison-over-marked-base-primes).
There are two uniformity issues. The auxiliary Selmer lines must be
constructed with small primes, and the glued variety must have bounded
two-Selmer dimension even when the number of bad primes grows.

### Marked primes and exceptions

Write $\mathcal L=\log X$, choose $\lambda<\nu<(1-3A)/2$, and set
$W=\exp(\mathcal L^{2\nu})$, $B_0=(\log\mathcal L)^2$.
Use a dyadic $R$ with $R\le Y<2R$, and let $M$ count all primes
in $(R,4R]$. Fix the vertices there. We allow two vertex-disjoint
copies of the test with no prescriptions between copies.
Use $b=t$ marks in the nonzero total case and $b=t-1$ otherwise,
writing
\[
 d=m\prod_{j=1}^b w_j,\qquad
 w_j\in(U_j,2U_j],\qquad U_j\ge W,\qquad m\prod U_j\le X .
\]
Here $m$ is squarefree with $\omega(m)\le B_0$. Require distinct
three-cycle primes $w_j$ coprime to $2\cdot431m$, $d\in Z$, and
all vertices in the specified cell. Label each mark by its local
squareclasses at $\Sigma$ consisting of $2,431,\infty$, all prime
divisors of $m$ and all vertices. As in the marked-prime proof,
the base and cell tests, singleton classes and graph are fixed per label.
Use the cell prescriptions on the split divisors of $m$ even when
$m$ itself is ineligible as a base.
At possible marks the entire local $H^1(V)$ vanishes. We assume each
cell for $m$ in $(R,2R]$ contains $\gg 2^{-\omega(m)}M$ vertices.
Below we impose this before expanding the nonnegative average.

We claim a bound $\ll\exp(-c\mathcal L^\nu)$ per label for the mean
of the signed test over independent uniform primes in the **full**
boxes with all failures set to zero, provided the fixed vertices avoid
one set of $O(R^{1/4})$ primes. Use exactly the
[faithful character exclusion](HECKE_TWO_SHA_GRAPH.md#faithful-character-sums)
from [Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3).
Allow all Galois fields of degree at most $D$ and discriminant at
most $R^B$, with fixed $D,B$ sufficiently large in terms of $a$,
the list size, $k$ and $t$. All fields below have bounded degree
and ramified prime product $\ll X^2(4R)^{O(1)}$, including after adding
one quadratic label character. The bounded-degree different bound and
$R\ge X^a/2$ suffice. Exclude the primes in $(R,4R]$ dividing a bad
field discriminant, with $0<2B\epsilon<1/4$. Thus each faithful irreducible
on a quotient ramified at a nonexcluded vertex gives normalized prime sums
$\ll\exp(-c\sqrt{\log H})$ on $(H,2H]$ for $H=R$ or $H=U_j$, since
$(B\log R)^{2+D/(2\epsilon)}<W$ for large $X$.

### Realizing auxiliary lines

We can adjoin a bounded number of nonexcluded transpositions in
$(R,2R]$, prescribing their cells and adjacencies to all previous
vertices. Indeed, expand the adjacency conditions at the next prime
in binary characters. The constant term gives the cell size times
$2^{-n}$ for $n$ tests. Each other term evaluates a nonempty sum $x$
of previous singletons in the one-dimensional Frobenius coinvariants.
Expand the cell in quadratic characters, at absolute coefficient cost
one. Each resulting class function, zero off transpositions, uses the
action on $V$, the cocycle $x$ and one quadratic character. These
are unramified outside the enlarged $\Sigma$ since at marks the class
vanishes and the action is unramified. At any vertex in that sum,
products of two conjugates of inertia give all translations on $x$
while fixing the action and character. Indeed the three nonzero
inertia values are conjugate under $S_3$. Thus the function sums to
zero on cosets of that inertia normal closure and every contributing
irreducible has faithful quotient ramified there. The normalized error
$\ll\exp(-c\sqrt{\log R})$ and the cost of deleting prime divisors
of $m$, old vertices and exceptional primes are $o(2^{-B_0})$. The new
singleton is still fixed over the old labels, since changing an unramified twist at the new vertex leaves
the ramified Kummer line unchanged. Iterate, then refine the mark labels
at all added vertices, costing a bounded factor.

For a nonempty support of size $s$ inducing even degrees, let $z$
be its indicator. Attach $s-1$ mutually nonadjacent vertices with
adjacency columns on that support a basis of $z^\perp$ there. Also
attach two vertices adjacent only to each other in this graph. The new
rows force the old coordinates into $\langle z\rangle$ and the old rows force the added coordinates
to vanish, as in [cancelling wedges](HECKE_PRIME_DEPTH.md#cancelling-wedges).
Choose all but one of the new vertices in the original cell, the last
in the cell of $-1$ at two and all split divisors of $m$. Twist $G_d$
by the **negative** of the product of these $2s+1$ vertices.
This is locally square at two and the split divisors, and at 431 since
$(-1/431)=-1$. At infinity $H^1(V)=0$ since complex conjugation
is a transposition. The [local switches](HECKE_TWO_RANDOM.md#local-switches-and-the-old-classes)
therefore give exactly this Selmer line. It lifts at every level by
alternation and the radical rule. All choices depend at most on the
old mark labels and fixed vertices, before averaging within a label.

### Lowering a cancelling test

If the total wedge vanishes, write the test as a sum on pairs $x_i,y_i$
in the corresponding surviving spaces by repeating curves, and use the [self-dual code construction](HECKE_SHARED_PLANES.md#proof-of-the-vertex-test).
Indeed $N=\sum_i x_i y_i^{\rm tr}$ is symmetric. At every vertex $v$,
$\sum_w\Gamma_{vw}N_{vw}=0$ by the kernel equations. So the graph
edges marked by $N$ decompose into cycles. Split along chords modulo
two to get chordless cycles. Subtract $zz^{\rm tr}$ for their supports,
then for the remaining nonedge pairs and singletons. These supports
all induce even degrees. For two copies do this separately.
Append the corresponding pairs $(z,z)$ on the auxiliary lines.
Now $\sum_i x_i y_i^{\rm tr}=0$. Append $(x_i,0),(0,y_i)$ for all pairs
so far on copies of their curves to kill both self-products.
All additions give zero tests and zero vertex wedges.

Pad with a zero pair if needed to reach even length $n$. The rows of the two tuples in
vertex coordinates span a totally isotropic space for the dot product.
Adjoin the all-ones vector and complete modulo it in its perpendicular,
a symplectic space, to obtain a self-dual code $L$. For the product
$P$ of the curves take $\phi:P\to A=P/(V\otimes L)$ with the principal
polarisation descending twice the product polarisation by maximal
isotropy. Write $\psi=\phi^\dagger$. Both tuples die under $\phi$ on
cohomology, since they are sums of singleton classes with rows in $L$.
By [orthogonal reduction](HECKE_SHARED_PLANES.md#lowering-the-pairing)
the test is the level $t-1$ pairing on $A$ on lifts under $\psi$ of
the two tuples, orthogonal to the kernel of $\psi$ on $F_{A,t-1}$.
These exist on the history. Use zero for the **signed function** on
formal histories when lifts fail or the prescribed history fails.
On actual histories this reduction follows by applying adjunction
to level $t$ lifts of both tuples. Their images under $\phi$ are
killed by $2^{t-1}$, and their projections to two-torsion are
orthogonal to the kernel by the same adjunction. Different choices
of orthogonal preimages give the same value.

The module $W_A=A[2]$ fits into
\[
 0\longrightarrow Q=V^n/(V\otimes L)
   \longrightarrow W_A\xrightarrow{\psi} V\otimes L\longrightarrow0 .
\]
The dimension of $\operatorname{Sel}_2(A)$ is bounded.
Here $A$ denotes the variety in this paragraph, independently of
the exponent in the exceptional-set estimate. Its image under
$\psi$ lies in $\operatorname{Sel}_2(P)$, already bounded. Each kernel
class comes from $H^1(Q)$ uniquely since $H^0(V\otimes L)=0$.
Locally its preimage is a projection of two-Kummer data on $P$.
Indeed if the local image is $\delta_2(a)$, then $\psi a=2b$ locally
and $a-\phi b\in\ker\psi$ lifts to a rational local point of $P[2]$
by the split projection $V^n\to Q$. Thus $a=\phi b'$ locally.
Any ambiguity in $H^1(Q)$ comes from a local invariant $u$ of
$V\otimes L$. Lifting $u$ by $\phi R$ with $2R=u$ shows its boundary
is the projection of $\delta_2(u)$ on $P$. Outside the bounded list
of vertices all factors have the same Kummer condition as $G_d$.
Hence in coordinates the preimage belongs to copies of the base
Selmer group relaxed at those vertices. Its dimension per copy is at
most their number by base vanishing and the one-dimensional local
quotients. This proves the bound independently of $m$.

### A translation detected by inertia

In the nonzero total case start with the original curves at height
$b=t$. Choose $p,q$ at a nonzero coordinate of the total wedge.
In the cancelling case start at $b=t-1$ with $A$ and the original
curves recording the history. Choose $p,q$ at a nonzero coordinate
of the vertex sum for $r$. Necessarily $r\ne p,q$, since at an
incident coordinate the vertex sum equals the total. For two copies
use a coordinate of the first copy. Let $h,h'$ be products of two
conjugates of inertia at $p,q$ respectively, with singleton values
$v,v'$ there satisfying $e_V(v,v')=1$ and zero on other singletons.
They fix the residual action and all quadratic characters, hence all
two-torsion modules by [the action formula (3)](HECKE_SHARED_PLANES.md#proof-of-the-vertex-test).
Set $u=h$ in the total case and $u=[g,h]$ otherwise, where $g$
is inertia at $r$ switching its quadratic root.

On every initial variety $B$ translate the last form by
\[
  L_B(x,y)= e_{B[2]}(x(u),y(h'))+e_{B[2]}(x(h'),y(u)).
\]
In the total case this reads the desired wedge coordinate.
In the cancelling case it vanishes on the original curves since
$g$ fixes $V$. On $A$ one has $x([g,h])=(g-1)x(h)$, and
\[
 e_{W_A}((g-1)Z,Z')
 =\sum_{i:\,r\text{ in twist }i} e_V((\psi Z)_i,(\psi Z')_i)
\]
by the same action formula. Thus the translation factors through
$\psi$, preserves the orthogonal lifts and reads exactly the chosen
vertex coordinate. In both cases the signed function is odd on the
entire formal history space.

Apply [the descent of Lemma 3](HECKE_TWO_SHA_GRAPH.md#keeping-one-edge-through-all-comparisons)
to this list. Here are the details ensuring uniformity. Each variety is
a common quadratic twist of a fixed one for the label, since the quotient
commutes with twisting. All two-torsion modules have filtrations by $V$.
Use symmetric forms on auxiliary varieties, including diagonal entries,
as in [the translation argument](HECKE_SHARED_PLANES.md#translation-on-fixed-auxiliary-varieties).
After $j$ comparisons the modules are $B[2][C_2^J]$, $J\subseteq[j]$,
with coordinate sum $\pi_J$. At every three-cycle prime outside $2,431$ both $H^0$ and $H^1$
vanish by the filtration. The comparison fields split at enlarged
$\Sigma$, and outside it and the marks the varieties have good reduction.
Thus the binary local conditions match for each comparison. The
diagonal and sum sequence in [equation (8)](HECKE_TWO_SHA_GRAPH.md#keeping-one-edge-through-all-comparisons)
bounds each first dimension by $2^{|J|}\dim\operatorname{Sel}_2(B)$.

Translate at height $b-j$ by $\pi_J^*L_B$ for $J=[j]$ only.
Expanding odd functions in last-form characters on each earlier
history costs a bounded factor. Squaring in the next mark gives two
instances and their restriction of scalars. The orthogonal reduction
(10) replaces each matched pair of evaluations by the next lower one.
Both instance histories omit the new index, and the added translation
factors through the new sum map, preserving orthogonality and pulling
back the old change. This gives oddness again, with equal choices
costing the reciprocal prime count as in (11).

At the last mark use [the primitive formula (12)](HECKE_TWO_SHA_GRAPH.md#the-last-prime-and-the-two-inertia-groups)
also for diagonal entries. The proof uses local Kummer isotropy,
invertibility of Frobenius minus one at unramified three-cycles and
the local coboundary calculation at comparisons, all valid here.
In detail, for a comparison of the last mark with a reference of
the same label, the ratio character splits on the enlarged $\Sigma$.
At earlier comparison primes the local input is a coboundary
$\partial P$. The local term pairs the unramified ratio with the
character $\gamma+P\smile y$ for $\partial\gamma=x\smile y$,
normalized to be unramified there by adding prime characters.
At the two last alternatives it reads this character on Frobenius.
The latter evaluation uses $P=(g-1)^{-1}x(g)$ and gives a class
function on the three-cycle locus. The normalization removes other
extra odd ramification as in (12).
The actions, cocycles and normalized primitives thus cut out a field
of bounded degree unramified outside enlarged $\Sigma$ and the comparison
primes. In particular it is unramified at the reference prime.
Starting with $u$, commute
successively with inertia at one alternative of each comparison,
then with $h'$. Each such alternative inertia fixes the original
two-torsion modules, including $W_A$ since the twist is common.
Hence on input cocycles the successive differences kill proper $J$
and on full $J$ give the constant vector with entry $(\pi_J x)(u)$.
The last commutator adds precisely $\pi_J^*L_B$ to the primitive
formula on full $J$, fixing actions, input cocycles and quadratic labels.
It lies in both inertia normal closures at $p,q$. Therefore after
expanding the last label in quadratic characters the odd class
function sums to zero on each coset of either normal closure.
Every contributing faithful quotient is ramified at both endpoints.
The exclusion above gives the claimed full-box bound after (11), since
$\sqrt{\log U_j}\ge\mathcal L^\nu$ and the number of comparisons is fixed.

### From marked sums to typical bases

Fix a depth bound $h_0$. As in [the nonnegative average](HECKE_TWO_SHA_GRAPH.md#averaging-the-nonnegative-four-cycle)
restrict to $\omega(d)\le B_0$ and at least $h_0$ three-cycle divisors
above $2W$, losing $O_{h_0}(X/\mathcal L^A)$ bases. By the
[cell count](HECKE_TWO_RANDOM.md#the-sampling-theorem) with a slightly
smaller lower exponent we may require the stated cell lower bound
at every $R$ and the corresponding bound at $Y$ with the same loss.
For each interval within $(R,4R]$ square the signed mean over $k$
independent draws from the full $M$ primes, zero outside that interval
and cell or on collisions. Sum over these bases and cells. By
nonnegativity majorize by all marked decompositions above, dropping
$d\le X$ and the large-divisor count but retaining the cell lower
bound at $R$, which depends on $m$ alone.

Now expand the square. Collisions between copies and exceptional
vertices cost $O_k((1+R^{1/4})/M)$ per average. Otherwise the two-copy
estimate applies after partitioning by labels. There are
$2^{O(1+B_0)}$ labels and cells, $O_{h_0}(\mathcal L^{h_0})$ box tuples,
and at most $X$ unconditioned choices of $m$ and marks per box tuple,
as in (13) there. Thus the sum of squares is $\ll X\exp(-c'\mathcal L^\nu)$.
Round both interval endpoints to blocks of
$\lceil M\exp(-2\mathcal L^\lambda)\rceil$ consecutive primes.
There are $\exp(O(\mathcal L^\lambda))$ tests including dyadic scales,
graphs and histories of fixed size and depth. In the single-scale
extension there is only one dyadic scale and the threshold $W$
still dominates every fixed power of $\log R$ since $\nu>\lambda$. Markov's inequality gives
simultaneously exponentially small means in $\mathcal L^\nu$ on this
mesh outside $O(X\exp(-c''\mathcal L^\nu))$ further bases.
Rounding costs $O_k(\exp(-2\mathcal L^\lambda))$. Passing to ordered
distinct draws in the actual cell costs a factor $2^{O_k(1+B_0)}$,
giving the required uniform $o(1)$.

## Passing to the full groups

By (1) the first tuple is uniform on the full product whenever
(4) is injective. This remains an injectivity statement on every
collection of smaller subspaces. At any prescribed history the
higher sign estimate kills all nonconstant Fourier coefficients
of the next forms (with the zero extension). The constant coefficient
is the frequency of that history. Induction therefore gives the
independent model through each fixed height. This uses only division
by positive limiting graph probabilities.

For a space of even dimension at most $k$, each independent uniform
form has probability at least $2^{-\binom{k}{2}}$ of ending the
process, since a nonsingular form exists. Couple the arrays up to
height $h$. On a match with every model space extinct by $h$, the
[Kummer rule](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group)
already gives the asserted ranks and groups, including the cyclic
multiplicities. Add to the finite-depth error at most the list
length times $(1-2^{-\binom{k}{2}})^h$. This covers nontermination
on the arithmetic side without assuming finiteness of Sha.

For the joint first-form law with all old groups, truncate the old
groups by the first nonzero pair form through $h$. Apply the weighted
estimate in Theorem 1 with the pair-colour indicators for this
truncation, then [the finite-depth graph law](HECKE_TWO_SHA_GRAPH.md#the-finite-depth-problem).
The extra tail is at most $\binom{k}{2}2^{-h-1}$ in the model.
In both arguments one may choose the exceptional sets once for the
limit. First use an exponent $A'>A$ within the stated range. For
each integer $n$ choose a finite height making the model tail less
than $1/n$, then an increasing threshold for $X$ making the error
less than $1/n$ and the exceptional count at most $X/(\log X)^A$.
Use the last threshold reached. The same choice by dyadic blocks
of $d$, letting $k$ increase, $a$ decrease to zero and $\lambda$
increase to $1/2$ sufficiently slowly, gives one relative density-one
subset of $Z$ for (3) with $d$ in place of $X$, as in
[the graph theorem](HECKE_TWO_SHA_GRAPH.md#from-the-cuts-to-the-groups).

In particular, given any fixed six active rank-zero pair outcomes,
write the limiting group for $1234$ as
$(\mathbb Z/2^i)^2\oplus(\mathbb Z/2^j)^2$, $1\le i\le j$.
Then
\[
  \Pr(i,j)=64^{1-i}
       \begin{cases}
           28/64 & i=j,\\
           (35/64)\,2^{-(j-i)} & i<j .
       \end{cases}
\]
Indeed the four-space persists for $i-1$ zero forms, and after
a rank-two form the surviving plane waits a geometric time.
The same is true conditional just on the old pairing bits.

## Evidence and limits

These are internal written arguments. The conditioning concerns
arithmetic outcomes of positive limiting mass. Specifying the primes
themselves would determine every twist. Arbitrary bounded pair weights give an **absolute**
error for first-form tests. They do not give relative control for
arbitrarily sparse events. The [fixed-base absolute edge question](HECKE_TWO_RANDOM.md#the-order-of-limits)
remains open.

On an all-active graph with every earlier form zero, the
[uniform polynomial theorem](HECKE_EVEN_DEGREE.md#law-on-the-vanishing-history)
gives the joint law of **all** level $h$ forms. The entries for
each pair have degree at most $h$ in the extra directions. On five
vertices the four-term sum in the introduction is fair at level two.
The [integral model](HECKE_EVEN_DEGREE.md#a-proposed-law-for-arbitrary-histories)
for arbitrary graphs and histories remains conjectural.
Independent review is due for the vertex carry, the local corrections
in (6), the auxiliary lines, the bound for the glued Selmer space
and the passage from two copies to uniform intervals.

### Finite checks of the examples

Run the following check from the repository root.

~~~sh
sed -n '/^```python$/,/^```$/p' research/arithmetic/HECKE_EVEN_SUBPRODUCTS.md | sed '1d;$d' | python3
~~~

An internal run
with CPython 3.12.3 printed `[(1, 28), (4, 35), (16, 1)] 100 1 0`.
It counts kernel sizes directly and checks the hundred distinct
planes, the offset and the vanishing wedge coordinates. The arithmetic
identities and asymptotic estimates are proved separately above.

```python
from collections import Counter
from itertools import combinations, permutations, product

def kernel(A, I):
    return {frozenset(J) for m in range(len(I)+1) for J in combinations(I,m)
            if all(sum(A[i,j] for j in J) % 2 == 0 for i in I)}

V = range(4)
counts = Counter()
for bits in product(range(2), repeat=6):
    A = {(i,i):0 for i in V}
    for (i,j), b in zip(combinations(V,2), bits):
        A[i,j] = A[j,i] = b
    counts[len(kernel(A,V))] += 1
assert counts == {1:28, 4:35, 16:1}

def p(u,v):
    return tuple(sorted((u,v)))

letters = range(5)
V = list(combinations(letters,2))
A = {(i,j):int(set(i).isdisjoint(j)) for i in V for j in V}
tests = [({i,j},{i},{j}) for i,j in combinations(V,2) if not A[i,j]]
for u,v,w,z,h in permutations(letters):
    if w < z:
        b, c = {p(u,v)}, {p(u,w),p(u,z)}
        tests.append((b | c | {p(v,h)},b,c))
for i,j in V:
    b, c = ({x for x in V if l in x and x != (i,j)} for l in (i,j))
    tests.append((b | c,b,c))
assert len(tests) == len({frozenset(I) for I,b,c in tests}) == 100
parity, odd = 0, set()
for I,b,c in tests:
    assert kernel(A,I) == set(map(frozenset,[set(),b,c,b^c]))
    n = sum(A[i,j] for i in b for j in c)
    assert n % 2 == 0
    parity ^= (n//2 + sum(A[i,j] for i in b for j in c if i<j)) % 2
    for i in b:
        for j in c - {i}:
            for r in I | {None}:
                odd.symmetric_difference_update([(min(i,j),max(i,j),r)])
assert parity == 1 and not odd
print(sorted(counts.items()), len(tests), parity, len(odd))
```
