# Complete first pairing matrices at the counting bound

A vertex choice may depend on the sampled prime. The pool, including
all the alternatives, and the function making the choice are fixed
before the message. There is no auxiliary randomness at sampling time.
This distinction matters even for the last column. At the counting
bound the average final cell has constant size. Concentrating every
cell about its mean would require nearly perfect integer counts.

Use the [431 pairing model](THETA_INTERVALS.md#keeping-a-constant-density-of-moving-primes)
and the [two moving populations](MINOR_HEIGHTS.md#short-primes-for-pairing-entries).
All estimates below use the [Dedekind zeta input and the unramified
prime estimate (3)](THETA_INTERVALS.md#the-analytic-input), with the
import and verification scope there. No zero-free substitute is asserted.

**Theorem (Complete matrices with adaptive vertices).**
Let \(k=\binom t2\), with \(t\) sufficiently large. In either population
take the **first \(2^k\)** moving primes. There is an edgeless pool of
\(O(t)\) fixed vertices of \(O(k)\) bits each, and a deterministic map
from the sample to ordered lists of \(t\) distinct pool vertices.
In the transposition case include 13 as a further, permanent pivot.
On the selected list the **entire actual first Cassels–Tate matrix**
of the corresponding twist, in the marked basis of (16) or (22),
takes each value exactly once. In particular every labelled matrix
has probability \(2^{-k}\) for a uniform prime up to the last sample
prime. The moving bit length is
\[
                        k+\log_2 k+O(1).
\]
The same existence assertion holds separately for matrices of changes.
In the pivot case even the individual four-factor probes agree with
the actual entries in the construction for actual matrices.

The map can be stored as the slot choices for each prime, or recovered
by finite searches and matchings with a fixed tie rule. It uses no
message as an input. Only two possible primes per position are needed
until a bounded number of positions remain. In particular the list
index takes \(O(t)\) bits. A single fixed ordered list for all primes
is a stronger requirement. For that version we give a different
bound below. The adaptive theorem gives neither a fixed multiplier
per output nor an efficient encoder.

**Corollary (Growing Grassmann and exterior codes).**
For any list of planes in dimension \(t\), the same pivot sample
gives the exact uniform law on the evaluation code. For three-spaces
in dimension \(m=t+1\) set \(D=\binom{m-1}2=k,\ b=D+m\).
Use the first \(2^b\) primes of \(\mathcal P_3\), without a pivot test.
One adaptive ordered \(m\)-set per prime gives exactly the law of
[Theorem E3](EXTERIOR_CODES.md#fibres-and-exact-weights), also after
any puncturing. Both transfers use single second coefficient bits
with a common choice of vertices for the word, \(O(t)\) fixed primes,
\(O(t)\) factors per index and \(O(k)\) bits per fixed prime. The
exterior moving cost is \(b+\log_2 b+O(1)\). These statements include
the ordinary comparison and review limits of the two code constructions.

The sample may equally be a specified set of the indicated size in
the population with primes of at most \(5k\) bits, for large \(t\).
One pool can serve up to \(2^{4k}\) such sets with separately
specified choices (one function on their union for disjoint sets).
In particular let \(Q=2^k\) for matrices or planes, \(Q=2^b\) for
three-spaces. Use consecutive blocks of size \(Q\) through the
first \(2^{4k}\) eligible primes. For every event of positive target
mass \(\pi\) the count in **every prefix** of length \(n\) there
satisfies
\[
                        |N_\pi(n)-n\pi|< Q\pi .
\]
Indeed each full block has count exactly \(Q\pi\), and a proper
nonempty partial block has count between zero and \(Q\pi\).
For a general consecutive segment the bound is \(2Q\pi\).
Thus the absolute count error per complete matrix in a prefix
is below one. The [longer samples](#beyond-the-blocks) also have
a pointwise estimate. The bit lengths above refer to the first
block. The fixed-field prime theorem gives those lengths, and even
using all primes requires \(k+\log_2 k-O(1)\) bits for \(2^k\)
different messages. For the complete exterior code or an injective
list, the support has size \((1-o(1))2^b\), giving the analogous
lower bound. Exact frequencies give the corresponding conditional
laws under every nonempty restriction of the support.

### A comparison with fixed vertices

**Proposition (One fixed ordered list).**
For fixed \(\epsilon>0\), \(t\) sufficiently large and
\(g=\lceil\epsilon t\rceil\), a *single* list of \(t\) vertices
of \(O_\epsilon(k)\) bits, with 13 added in the pivot case, gives
every complete matrix probability
\[
                2^{-k}(1+O_\epsilon(2^{-g/8}))
\]
on the first \(2^{k+g}\) moving primes. Thus the moving length here
is \(k+\log_2 k+g+O(1)\). The same estimate holds simultaneously
for all longer prefixes and all dyadic intervals containing at least
that many eligible primes. On the first \(2^{b+g}\) transposition primes
the analogous fixed exterior construction has the stated relative
error against each E3 mass, again including all longer prefixes
and dyadic intervals of at least that sample size. The fixed versions allow fixed coefficient
supports. We do not obtain the bounded additive error in height
for a single fixed list with linear fixed bit lengths.

We prove the assertions together. A joint prime count replaces
separate Walsh estimates for a column. It gives useful moments up
to order proportional to \(t\) at linear fixed height. In the last
few positions we count *options* for each prime. Their incidence
matrix has almost equal column sums and contracts vectors of mean
zero. This gives an exact matching, even after removing a few rows
and columns. For comparison, [Koymans–Smith, Notation 3.1 and
Theorem 3.2](https://arxiv.org/pdf/2405.09311v1) save a
power of the smallest height in a trilinear sum over acceptable
ramification classes with bounded pair weights. That estimate
averages three inputs. We need joint labels for specified moving
primes with the earlier vertices held fixed.

## The joint prime count

Write \(z_i=A_{iq}\) in the transposition population. For a selected
edgeless set \(X\) the relevant space is \(H=X\cap\ker z\), with
\(X\) also denoting the coordinate space. If the row detects a pivot
\(a\), use \(x_i=a_i+z_i a_a\) for the other vertices. For a zero
row use all \(a_i\), restricting to the old space. On the three-cycle
sample use all \(a_i\) and omit the row. When adjoining \(v\), the
following are the new labels.

* With a pivot already detected, take \(z_v\) if required, and one
  bit for each old nonpivot vertex, against \(a_v+z_v a_a\).
* At a zero row take \(z_v\). For \(z_v=0\) take the entries against
  \(a_v\). For \(z_v=1\) make \(v\) the pivot and keep the old matrix
  unchanged.
* For three-cycles take the entries against \(a_v\).

The entries here mean **changes**. To get actual values add the
reference form on the indicated vectors. We ensure that on the
entire pool these reference values come from one alternating matrix
\(C\), so each new vertex costs at most one unknown bit per old
vertex. This will allow even offsets depending on the prime choices.

Fix constants \(A,H,L\). Use at most \(At\) pool vertices. Given
the earlier choices, draw each new prime uniformly from the eligible
primes in \((Y,2Y]\), \(Y=2^{\lceil C_0 k\rceil}\), with \(C_0\)
sufficiently large in terms of these constants. Here eligibility
includes the coherence requirements below and excludes repetitions.
**For any at most \(Ht\) specified distinct moving primes**, the new
labels have total variation distance at most \(2^{-Lk}\) from
independent fair bits, taking the row first and then the indicated
number of bits. For each moving prime we may use the whole earlier
pool, a subset or an independent list of old classes in its row
kernel. Different moving primes may use different pivots. Wherever
only one old pivot per moving prime is used, this gives the labels
to *all* old alternatives simultaneously. In a block of \(O(t)\)
fresh vertices the errors add by successive conditioning. Tests on
a fixed small set of moving primes can ignore the other labels,
since the estimate holds after every history. Freeze the selected
prefixes before such a block.

### Coherence and field sizes

Here are details justifying the count, including the cost of the
fixed primes. Use the zero changes at a third vertex of
[Independent changes](ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing)
or equivalently the [deletion induction](THETA_GRASSMANN.md#deleting-any-core-vertices).
Include 13 from the outset when needed. For new primes require
\(1\bmod8\), a residual transposition, zero adjacency to earlier
vertices and quadratic splitting at them. Only **squareclasses**
at old odd primes are needed in the cited proof. Reciprocity gives
splitting in both directions. The induction also works starting
with 13, which is \(1\bmod4\). Its character at two is unramified,
and new factors are squares there. Specifically, when comparing
insertion of 13 on an old pair, a new factor at two is square,
and when comparing insertion of a new vertex its character splits
at two. At 431 the inserting character gives the unramified
quadratic extension. The unit parameters become squares there.

For clarity, at a step with \(u\) old vertices retain the residual
field, eighth roots of unity, the old square roots and vertex
cocycles, the cup primitives of all old pairs, and the induced
lifts \(b_{p,i}\) for ordered distinct old vertices of the cited
independent-changes proof. Use the singleton base \(i\) for those
lifts. Require zero change on old pairs on inserting the new vertex,
and \(b_{p,i}(\sigma)\in(\sigma-1)V\) at its Frobenius \(\sigma\).
For the former tests one can compare to a fixed vertex of the
required row and local squareclasses by the cochain formula of
[Lemma 8.2](../../unpublished/universal-binary-codes/main.tex).
Equivalently compare to the old twist directly. The old local terms
are fixed on these squareclasses, and at the new prime the varying
bit is the primitive plus the local coboundary term. This saves the degree cost of retaining the full cyclotomic
field of modulus the product of the old primes.
Commutators of old translations give arbitrary old-pair changes.
Commuting an old quadratic unit vector with zero old evaluations
against an arbitrary old translation with zero quadratic vector
changes just its block of ordered lift values. The first commutator can use
translations over all the old square roots. The second leaves the
old-pair changes fixed because its first input has zero vertex
evaluations. The quadratic vectors
and translations are available by separate ramification and
disjointness as in that proof. Thus this conjugacy-stable locus is
nonempty. Its quotient has order \(2^{O((u+1)^2)}\).
The old pair test and the ordered lift tests give zero insertion
changes in all three orders. This proves induction on triples.

Consequently any subset has reference form \(C\) restricted to
it. In the presence of \(q\) the insertion changes on old common
classes are still zero by the same local comparison. At \(q\)
the classes vanish locally, at omitted vertices they vanish by
edgelessness, and at retained vertices the character splits. This
also follows for three-cycles from (16). Hence new vertices never
alter a recorded entry on a surviving old space. In particular a
pivot entry on the full list agrees with its own four-prime probe.

### Joint translations

For each of \(r\le Ht\) moving primes include \(\chi_q\), the
character of \(q\) or \(-q\) as appropriate, its vertex cocycle in
the transposition case, and the lifts (18) for the old basis to be
tested. For a zero old row and \(z_v=0\) use the singleton lift for
\(a_i\). The intersection with the base Selmer line is the line,
by \(z_i=0\), so alternation gives the lift. The calculation of
(19) applies with \(-q\) just as in (22), now without a pivot.
At the new test vertex \(v\) the second input generates the
transverse line. At \(q\) it vanishes locally. The dyadic, real
and 431 comparisons are those of (22). The same proof of (22)
works for any of our pivots since the fixed primes are \(1\bmod4\).
The lifts for sums are obtained by addition when needed.

This enlarges the degree bound by at most \(2^{O(r(u+1))}\).
Ramification is confined to 2, 431, the old vertices and the
specified moving primes, by the unramified conditions on the lifts
and the normalization of the primitives. Thus the log root
discriminant is \(O_{A,H,C_0}(t^3)\) by the different bound of (15).
The row bits of the \(r\) moving vertices are free over the old
data. Indeed the old field is unramified at each \(q\). Inertia
there and its conjugates give all translations of the one vertex
cocycle by irreducibility, fixing the other vertex cocycles. We
have imposed no condition on the moving quadratic labels.

Take inertia \(i_q\) with \(\chi_q(i_q)=1\) and commute it with
\(h\) fixing \(V\). On the old field the commutator is trivial.
On every vertex cocycle it is zero, and (18) translates the lifts
for this \(q\) by the old evaluations \(x(h)\), fixing the other
lift blocks. Those evaluations range over all vectors independently
on independent classes. Thus (19) translates every required entry
independently at fixed row. The choice of local solution in that
formula makes no difference. All the tests are conjugacy invariant.
The uniform group law therefore gives precisely the asserted
independent distribution conditional on eligibility.

Apply (3) of the interval note at both endpoints, summing with class fractions. The
relative error for **any nonempty union** of classes is bounded
by \(Y^{-1/2}2^{O_{A,H}(t^2)} k^{O(1)}\), where the polynomial
constant may depend on \(C_0\). This allows conditioning on the
eligibility locus and summing absolute errors. Taking \(C_0\) large
proves the count. The moving and fixed populations are disjoint.
The field here tests a bounded number of primes per moment term,
not the whole sample simultaneously. In particular its degree bound
is independent of the total sample size.

## Moments and the first positions

Here and below the **independent model** uses fresh independent
labels as in the count, with deterministic reference bits added.
We never condition the joint estimate on these unknown bits.
We prove the required tests for all possible new reference bits
by a union bound. In particular with a fixed detected pivot,
conditional on fresh row bits, adding reference values is just
translation of independent fair entries. In one block fixing
the new part of \(C\) costs \(2^{O(t^2)}\) tests, or \(2^{O(t)}\)
for a bounded number of new primes. The constants here depend
only on the number of vertices allowed, independently of \(H,L\).
Tests involving several slots in a block use the new labels
against all earlier options. The pivot for each moving prime
is fixed before that block, except in the single-position
zero-row test. In the two-option test a detecting alternative
is a pivot only for its own proposed extension.

For example, for two new vertices \(i,j\) and a previously
detected pivot \(a\), the actual bit is the change plus
\[
                 C_{ij}+z_i C_{aj}+z_j C_{ai}.
\]
In the independent model one may expose all the row bits first.
For a fixed choice of \(C\), every used change then has a
deterministic offset. Even if the actual \(C\) is highly
correlated with the changes, failure for it implies failure
for one of the tested deterministic choices.

We spell out the moment estimates. For independent positive
semidefinite real \(d\)-by-\(d\) random matrices \(Z_i\) with
\(\|Z_i\|\le l\), write \(S=\sum Z_i,\ \mu=\|\mathbb E S\|\)
in operator norm. For integral \(h\ge1\) and \(d^{1/h}=O(1)\),
\[
 (\mathbb E\operatorname{tr}(S-\mathbb E S)^{2h})^{1/(2h)}
       \ll \sqrt{hl\mu}+hl.                                     \tag{1}
\]
The implied constant can depend on the bound for \(d^{1/h}\).
This is a matrix Bernstein type bound. Here is a derivation for
this application. For fixed real symmetric \(A_i\), independent
standard Gaussian \(g_i\) and \(G=\sum g_i A_i\), integration by
parts in each Gaussian gives
\[
 \mathbb E\operatorname{tr}G^{2h}
 =\sum_{j=0}^{2h-2}\sum_i
      \mathbb E\operatorname{tr} A_i G^j A_i G^{2h-2-j}
 \le (2h-1)\|\textstyle\sum_i A_i^2\|\,
                     \mathbb E\operatorname{tr}G^{2h-2}.
\]
In an eigenbasis of \(G\) bound the product of absolute eigenvalue
powers by the weighted arithmetic mean of their powers \(2h-2\).
The two sums agree by symmetry, with \(h=1\) immediate.
Iterate to bound the moment by \(d(2h\|\sum A_i^2\|)^h\).
Independent random signs satisfy the same bound times
\((\mathbb E|g_1|)^{-2h}\) by conditioning on the signs and
Jensen's inequality. Convexity of trace of an even power follows
by evaluating in an eigenbasis of the average and using scalar
Jensen twice, first on the random diagonal entries and then on
their eigenvalue decompositions.

Subtract an independent copy \(S'\) instead of the mean by Jensen,
then insert independent signs on \(A_i=Z_i-Z_i'\) by exchangeability.
Now \(\sum A_i^2\preceq2l(S+S')\). If the left side of (1) is \(F\),
the scalar \(L^h\) norm of \(\|S\|\) is at most \(\mu+F\) since
the trace dominates the operator norm to the same even power.
We obtain \(F^2\ll hl(\mu+F)\), proving (1).

In every application \(h=\lceil B t\rceil\) for a fixed sufficiently
large \(B\). We center at the **independent-model** expectation.
If a summand is a function of one moving prime's block of labels,
expand the trace moment before taking expectations. A term uses at
most \(2h\) distinct moving primes. Comparing with the joint count
for \(H>2B+2\) costs in total at most
\[
               O(t)2^{-Lk}d(2nl)^{2h}                         \tag{2}
\]
for \(n\) summands. Indeed the trace of each ordered product of
centered factors is bounded by \(d(2l)^{2h}\). We normalize so
\(nl\le2^{O(t)}\) and \(d\le2^{O(t)}\). Thus (2), even after
division by a threshold to power \(2h\) with reciprocal
\(2^{O(t)}\), can be made \(2^{-Jk}\) for any required fixed \(J\).
Take the pool size constants first, then moment order, then \(L\),
then the height constant. For scalar counts of mean \(n\rho\),
use indicators divided by \(n\rho\). When \(\rho\ge 2^{-O(t)}\)
and \(n\rho\ge2^{ct}\) for fixed \(c>0\), (1), (2) and Markov give
relative error at most \(2^{-ct/4}\) outside probability
\(2^{-Jk}\), with \(B\) chosen large enough.

### Prefix counts

For complete matrices a prefix of \(j\) vertices has
\(\binom j2\) bits. For the exterior law record the row and
the matrix on its kernel. After \(j\) vertices with a nonzero
row this uses \(j+\binom{j-1}2\) bits. With zero row and \(j<m\)
use \(j+\binom j2\) bits. At \(j=m\) a zero row outputs zero
regardless of the entries. The extension probabilities are just
the independent label probabilities above. For instance a first
detection has probability \(1/2\) with no new pairing bit. At
the last step from a zero row **only** the row bit is needed.
Write the target number in a cell as the sample size times its
probability by these rules. Every intermediate target is integral.
For the exterior sample each specified nonzero row and specified
kernel form has final target one, and the zero row has target
\(2^D\).

For the fixed-list proposition choose one vertex at a time testing
the fraction for each child of each actual prefix cell. Test all
consecutive segments among the first \(2^{4k}\) eligible primes
having at least the stated sample size. There are at most \(2^{8k}\)
such segments and these primes have at most \(5k\) bits. Every
child target is at least \(2^g\). Inductively the current sizes
are within factors \(1+O(t2^{-g/5})\) of target, since each step
can achieve relative error \(2^{-g/5}\) by the scalar estimate
(use \(n\rho\ge2^{g-1}\)). The number of tests per step including
all reference choices is \(2^{O(k)}\). This proves the proposition,
including after summing fibres. Its coefficient transfer follows
as at the end of the proof.

For the adaptive result stop first at \(p=t-10\) vertices in the
matrix problem and \(p=m-11\) in the exterior problem. At every
step to that point offer **two** fresh alternatives shared by all
cells. Within each cell of size \(n\) insist that the number with
ordered alternatives \((i,j)\) is between
\((1\pm1/4)n\rho_i\rho_j\), where the \(\rho_i\) are the child
probabilities. The new labels for the second alternative ignore
its edge to the first. The smallest expectation is \(2^{\Omega(t)}\):
at the stopping depth a cell still has at least
\(2^{D-\binom p2}\) primes with \(D=\binom t2\), and each
alternative costs at most \(t+1\) bits. This holds also on the
zero-row branch. Apply the scalar estimate and the same union
bound.

Match each prime to one of its two alternatives to get exactly
the child targets. Indeed a set of children of total probability
\(a\le1/2\) traps at most \((5/4)na^2\le na\) primes with both
alternatives there. For \(a>1/2\) its complement touches at least
\((3/4)n(1-a)(1+a)\ge n(1-a)\) primes. This is Hall's condition
after making \(n\rho_i\) copies of each child. Fix the matching
before the next step. Thus different primes in a prefix cell may
have different selected vertices. The ordered values and, in the
exterior case, the row are the same in that cell.

## Matching the remaining positions

We give details of the small final cells, where applying the
preceding scalar argument directly would fail. Each task below
has an ordered prefix of \(a=t-O(1)\) independent classes, already
fixed for each prime in the cell. Either no row is needed, or
a pivot has already been detected. Adjoin \(s=10\) or \(11\)
more vertices. In the **square** problem each fresh column has
its \(a\) prefix entries, the entries to earlier fresh choices
and optionally its row bit. In the **surplus** problem prescribe
the row bit in every slot and record only the entries. Put
\[
        N=2^{s(a+e)+\binom s2},\qquad
        e=\mathbf1_{\{\text{row bit recorded per slot}\}}.
\]
There are \(N\) desired suffixes. A square task has \(N\) primes.
A surplus task has \(n\) primes with
\((1+\eta)N\le n\le2N\) for a fixed \(\eta>0\), and may leave
unused primes. We will match every suffix to a distinct prime.
The same new options can serve all tasks of a given type. There
are at most \(2^{5k+o(k)}\) tasks including the extra lists.

### Many partial suffixes per prime

Use \(R=100t\) alternatives in each of the first \(s-1\) slots.
In a given row (one moving prime), retain the first alternative
of each distinct \(a\)-bit column to the prefix, first excluding
wrong row bits in a surplus task. If any slot has fewer than
\(R/4\) retained alternatives, give this row zero weight. Otherwise
choose uniformly and independently from the retained lists.
These are weights on possible paths for proving existence. They
will be replaced by a single path for each matched prime.
Write \(v_q\) for the resulting probability vector, or zero, on
the \(M=N/2^{a+e+s-1}\) partial suffixes. There is at most one
path per partial suffix for this prime. In particular
\[
        \|v_q\|_\infty,\ \|v_q\|_2^2\le (4/R)^{s-1}=l.          \tag{3}
\]
In the independent model with any fixed reference bits the chance
of a zero row of weights is \(o(1)\). For prescribed row bits the
number of eligible choices per slot has mean \(R/2\) and variance
\(R/4\) before removing collisions, whose probability is at most
\(sR^2 2^{-a}\). For square tasks a zero weight requires at least
\(3R/4\) repetitions in a slot. Exposing columns in order bounds
its probability by
\[
               s\,2^R(R2^{-a})^{3R/4}\le2^{-50t^2}             \tag{4}
\]
for large \(t\). The expected weight on each partial suffix is
\((1-o(1))/M\) by symmetry of the prefix columns in each slot
and independence of the other bits.

In a square task let \(P\) project off constants in \(\mathbb R^M\).
Then
\[
                 \|P\,\mathbb E(v_qv_q^{\mathsf T})P\|
                            =O(1/(RM)).                         \tag{5}
\]
Draw two paths from the same row. The event that they use a
common alternative in some slot has probability at most
\(4(s-1)/R\), counting zero weights as no draw. Its nonnegative
joint matrix has every row sum \(O(1/(RM))\) by the same symmetry,
so its operator norm is at most that bound. On the disjoint
event the two prefix labels in each slot are uniform ordered
distinct strings, independently between slots, also conditional
on the list sizes. Indeed independent permutations of the string
alphabet in each slot preserve retention and path choice.
All additional bits on the two paths use distinct labels, hence
are independent fair bits. Compared with two uniform partial
suffixes this conditional law excludes equality in each slot's
prefix labels. Its matrix differs from the constant matrix by
absolute row sums \(O(s2^{-a}/M)\), since the excluded fraction
at fixed first path is at most \((s-1)2^{-a}\). This proves (5).

With \(V\) the matrix of rows \(v_q^{\mathsf T}\), we can ensure
simultaneously
\[
 \sum_q v_q(y)=(1+o(1))n/M\quad\text{for all }y,\qquad
 \|P V^{\mathsf T} V P\|=o(n/M)\quad\text{in square tasks}.       \tag{6}
\]
Indeed normalize summands by \(M/n\). Their norm bound is at most
\(M/n=2^{-t+O(1)}\) and the independent expectations of the sums
are bounded by the preceding estimates. Apply (1)–(2) with
threshold \(1/t\), to the individual column sums and the projected
Gram matrix. Here \(h=\lceil Bt\rceil\) gives failure \(2^{-Jk}\)
for arbitrary fixed \(J\). This absorbs all tasks and all new
reference bits. In surplus tasks the \(o(1)\) in (6) may depend
on the fixed \(\eta\).

We can also ensure fewer than \(G=10^5\) zero-weight rows in
each square task. For a fixed task and slot only its entries to
the **prefix** matter for this test. Below we specify the prefix
pool size for this count. If it is at most \(20t\), the relevant
unknown reference values at this slot cost at most \(2^{20tR}\)
possibilities, since the prefix references are already fixed.
For any \(G\) specified primes the chance of failure in that slot
for every one is at most \(2^{-50Gt^2}+O(t)2^{-Lk}\) by (4)
and the joint count. To bound the total over slots one may use
\(\lfloor G/11\rfloor\) in place of \(G\) by pigeonholing.
There are at most \(2^{O(Gt)}\) choices within a task. The union
bound proves the assertion. This argument uses a constant number
of primes per test even though there are exponentially many rows.

### The final vertex

For one attempt use \(r\) fresh alternatives in the last slot,
where \(r\ge100\) is constant and in surplus tasks is large enough
that \((1+\eta)(1-2^{-r})>1+\eta/2\). In square tasks average
uniformly over the alternatives. In surplus tasks use the first
with the prescribed row bit, giving zero weight if none works.
Denote the extended vectors on \(N\) suffixes by \(w_q\), and
the matrix of rows by \(W\). The partial labels remain present,
so (3) still bounds both norms for \(w_q\). We condition on the
entire preceding construction. In the independent model for the
new labels, with any fixed new reference bits,
\[
 \mathbb E\sum_q w_q(y,c)
   =\alpha \frac M N \sum_q v_q(y),\qquad
 \alpha=1\ \text{or}\ 1-2^{-r},
\]
respectively. This uses independence of the new entries on a
specified path, including those to the different earlier slots.
No independence between paths sharing the last vertex is needed.

In a square task write \(P_N\) for projection off constants. Then
\[
       \|P_N\,\mathbb E(W^{\mathsf T}W)P_N\|
                        \le (1+o(1))/r+o(1).                   \tag{7}
\]
Indeed two draws use the same last alternative with probability
\(1/r\). This part of the joint matrix has absolute row sums
at most \((1+o(1))/r\) by (6). For distinct last alternatives
the new columns are independent and uniform conditional on the
two earlier paths. Hence this part is
\((1-1/r)V^{\mathsf T}V\otimes U\) with \(U\) the constant
matrix of entries \((M/N)^2\) of order \(N/M\). On constants
in the last variable it contributes the compression of the old
Gram matrix times \(M/N\), and it kills the orthogonal complement.
Apply (6).

Apply (1)–(2) with the norm bound \(l\) of (3) to each column
sum and in the square case to the projected Gram matrix. At
threshold \(1/t\) the probability of failure for a specified
task is \(2^{-\Omega(t\log t)}\), since \(h=O(t)\) and
\(s\ge10\). This includes all \(N=2^{O(t)}\) column tests and
**all** \(2^{O(t)}\) possible new reference choices for these
\(r\) primes. Now make \(t\) attempts with disjoint fresh
alternatives, keeping the partial paths fixed. The same bound
holds conditional on every earlier attempt, including all
coherence tests. Thus the probability one specified task never
succeeds is \(2^{-\Omega(t^2\log t)}\). A union bound over the
tasks allows a successful attempt for each, possibly different
ones. This amplification only costs \(rt\) vertices.

For a surplus task all column sums now exceed one and each row
sum is at most one. Every set of columns has at least as many
neighbors as its size, so there is an injective matching to
primes. For a square task we have
\[
 \text{column sums }1+o(1),\qquad
 \|W P_N\|\le1/5,\qquad
 \text{row sums one except for fewer than }G\text{ zero rows}.  \tag{8}
\]

### Reserving the exceptional rows

We must still supply distinct outputs to the zero rows in (8).
Even one lost prime could prevent exact uniformity. Use a further
common set of \(F t\) fresh vertices with \(F\) a sufficiently
large absolute integer. A row may use any ordered \(s\) distinct
vertices from this set. We claim in each square task at most
**one** prime has fewer than \(G\) possible suffixes this way.

For two specified primes in the task consider the XOR of their
two **internal** \(\binom s2\) entries on the same ordered tuple.
For changes, in the independent model the XOR labels on the edges
of the entire fresh set are independent fair bits. In the pivot
case this holds conditional on the fresh rows. For actual entries
the reference bit \(C_{ij}\) cancels. The remaining terms for
each prime, with its own pivot \(a\), are
\(z_i C_{aj}+z_j C_{ai}\), so there are at most \(2^{2Ft}\)
choices to allow after fixing the fresh row bits. In the three-cycle
case there are no remaining terms. This cancellation avoids a
union bound over a quadratic number of unknown reference bits.

Greedily pack edge-disjoint complete graphs of order \(s\) in
the fresh set. There are at least \(c_s(Ft)^2\) of them for a
constant \(c_s>0\): each chosen set excludes at most
\(\binom s2\binom{Ft-2}{s-2}\) of the original \(\binom{Ft}s\)
sets. Order each increasingly. If both primes have fewer than
\(G\) suffixes, the XOR patterns on these sets lie in a set
of size at most \(G^2\). Allow all such sets at a constant cost.
For each fixed reference choice the probability in the independent
model is bounded, up to that constant, by
\[
             (G^2/2^{\binom s2})^{c_s(Ft)^2}.
\]
The ratio is strictly below one already at \(s=10\). Use the
joint estimate for two primes over the fresh block, choosing
\(F\) and then \(L\) large enough for all pairs and tasks. This
proves the claim. Assign the possible exceptional prime first,
then the other zero rows greedily. All these suffixes belong to
the correct task, as every earlier entry is preserved.

Delete those rows and their assigned columns from \(W\), leaving
a square matrix of order \(N'\). Its row and column sums are
\(1+o(1)\), by (3), (8) and \(G\) fixed. Its norm on vectors
of mean zero is at most \(1/5\) by extension by zero. The same
norm for the transpose is at most \(1/5+o(1)\): the doubly
projected norm is unchanged by transposition and the component
along constants is bounded by the maximum row sum error. For
a set of \(u\le N'/2\) columns, multiply its indicator by the
remaining matrix. The result has sum \((1+o(1))u\) and squared
norm at most
\[
             (1+o(1))u^2/N'+(1/25+o(1))u .
\]
Indeed separate the mean and mean-zero parts. The cross term
against the constant vector is \(o(u)\) by the column sums,
and the error from the row sums is \(o(u)\) by Cauchy–Schwarz.
Thus the support has size greater than \(u\) for \(u>0\).
The same holds for sets of rows by transposition. A larger
deficient set of columns would force a deficient set on the
row side (if necessary first take \(\lfloor N'/2\rfloor\)
columns to see that fewer than half the rows are missed).
This proves Hall's condition. Choose any witnessing path on
each matched edge. Together with the reserved rows this proves
the exact square matching.

## Assembling the samples

For either complete matrix sample the prefix has \(p=t-10\)
classes. Every cell is a square task with \(s=10,\ a=p,\ e=0\),
including when the pivot is always present and its other row
bits are ignored. The references for actual matrices are used
throughout the matching. For changes omit them throughout.
This proves the adaptive theorem.

For the exterior sample retain the entire row. Stop at \(p=m-11\)
as above. In a cell with detected pivot take \(a=p-1,\ s=11,\ e=1\)
and use the square construction. A zero prefix needs care because
the first detection supplies **no** new entries. Put
\[
           U=2^{D-\binom p2}.
\]
Each such cell has \(2^{11}U\) primes and needs \(U\) per
eleven-bit row continuation. For a nonzero continuation there
are exactly \(U\) possible extensions of the recorded matrix.
The all-zero continuation needs no matrix test.

Draw a common bank of \(4t\) vertices before making the suffix
constructions. In each zero-prefix cell all but \(o(U)\) primes
have both a detected bank vertex and at least eleven undetected
ones. Indeed failure has independent-model probability
\(2^{-4t}(1+\sum_{j=0}^{10}\binom{4t}j)\). Apply (1)–(2) to its
frequency in the cell with threshold \(1/t\). The summand bound
is \(1/(2^{11}U)\) and one may use the upper bound one for the
expectation in (1). This works simultaneously in all cells.
The bank and at most two alternatives per prefix position,
including any initial pivot, stay below \(20t\) vertices as
used in (4).

* Assign \(2^{10}U\) primes with a detection to the continuations
  starting with one. Include all primes having fewer than eleven
  undetected bank vertices. Select a detected pivot in the first
  new position for each. This is a square task with
  \(a=p,\ s=10,\ e=1\).
* From the remaining primes having a detection give each of the
  \(2^{10}-1\) nonzero continuations starting with zero a disjoint
  group of \(\lceil(1+2^{-12})U\rceil\) primes. There is room
  since \((2^{10}-1)(1+2^{-12})<2^{10}\) and the missing count is
  \(o(U)\). For each prime select a detected bank pivot in the
  first one position of that continuation. Fill the ten other
  positions in their labelled order by the surplus construction
  with \(a=p,\ s=10,\ e=0,\ \eta=2^{-12}\), prescribing their
  row bits. The pivot may be selected out of order since all
  prefix row bits vanish. In these coordinates the new basis
  is precisely the corrected basis for that pivot.
* Exactly \(U\) primes are left, including unused surplus primes.
  For each use eleven undetected bank vertices. These give the
  required zero continuation.

All prefix classes paired against a new alternative are independent
in the old row kernel. In the last two nonzero cases the prefix
vectors are uncorrected because their row bits vanish. Thus all
uses of the joint count have their required domain. Construct the
bank first, then the bounded number of types of suffix tasks in
turn using separate common alternatives for each type. Earlier
pool vertices outside a task make no contribution to its unknown
prefix offsets. Constants in all union bounds can therefore be
chosen in the stated order. This proves every desired count.

## Beyond the blocks

Let \(y\) be the \(2^{4k}\)-th eligible prime, so \(y\asymp k2^{4k}\).
Use any one fixed ordered list from the pool after \(y\), keeping
the prescribed pivot when applicable. In the fixed-list result
use its very same list throughout. For a cumulative or dyadic
sample with **upper endpoint** \(x>y\), the relative error for
any positive-mass event is
\[
                  O\left(2^{k+O(t)}(\log x)^2/\sqrt x\right).
\]
Here the event and its target mass refer to the matrix, the plane
code or the exterior law, as appropriate.

Indeed apply the interval note's (3) to the **full** field (17)
or the all-rows field of (22). The degree is \(2^{k+O(t)}\) and
the log root discriminant is \(O(t^3)\). In the exterior case
partition by nonzero row, using any detected pivot on that row.
All corrected pair primitives are retained in the same field on
the \(m\) vertices by the bilinear expansion in (22). The zero
row needs only its indicator. The row probabilities and the
conditional uniform pairing values give the stated group law.
For an event of target mass \(\pi\), sum (3) with the actual class
fractions, which total the population density times \(\pi\).
Apply it also to the population. Hence on any subinterval of
\([2,x]\) the absolute difference from \(\pi\) times the population
count is \(O(\pi\sqrt x\,2^{k+O(t)}\log x)\), absorbing the
polynomial in \(t\). No fixed vertex belongs to the moving sample.
The adaptive part through \(y\) has error at most \(2Q\pi\),
absorbed in the same bound. The total population count in either
sample is \(\gg x/\log x\), proving the estimate. It is at most
\(2^{-k+O(t)}\) in order throughout this range. This proves the
larger-cutoff assertions, including the fixed-list claim since
\(g=O_\epsilon(t)\).

## Single coefficient readings

On the entire pool \(X\) choose a common list of helpers as in
[Theorem E1](EXTERIOR_CODES.md#the-joint-law-and-synchronization)
for all three-spaces of \(X\). If its dimension is \(u\), \(44u\)
rows suffice. For any requested three-space \(K\) use the full
pool and \(u-3\) helpers spanning \(K^\perp\). This avoids requiring
a separate collection of helpers for each possible vertex list.

We record the height check for the helpers. Apply the proof of
[Lemma 8.3](../../unpublished/universal-binary-codes/main.tex)
with quadratic splitting in place of congruence to one at each
old vertex and earlier helper, \(1\bmod8\) and nonsquare modulo
431. Its local argument needs only these squareclasses. Specify
the row, with zero adjacency to earlier helpers, and zero pairing
change on the kernel of the prescribed row in \(X\). Keep the
old and earlier helper cocycles, quadratic labels and the cup
primitives of the core pairs. This costs \(2^{O(u^2)}\) degree.
The row is available by independent translations, and the old
commutators give every form on the kernel at that row, as in
the coherence argument. The same different and prime estimates
supply all helpers at \(O(k)\) bits, increasing the height constant
if necessary. The preservation argument of Lemma 8.3 then works
for every helper subset and every moving prime. Its comparison
at 431 uses the unramified quadratic extension, as above.

In the Grassmann case take the pivot plus each specified plane
in the selected \(t\)-set. By coherence the surviving plane
reads the matched matrix on the prescribed plane, as in
[Theorem 1](THETA_GRASSMANN.md#reading-arbitrary-planes).
Each word in the image of the linear evaluation has the same
number of inverse images. This applies to every dimension and
list sequence in the [puncturing result](THETA_GRASSMANN.md#the-distance-of-a-random-puncturing).

In the exterior case take each prescribed three-space in the
selected \(m\)-set. The helper kernel and the plane rule give
\(z\wedge\widetilde B\) on its basis wedge, including zero on
undetected spaces. Each nonzero row and specified kernel form
occurs once. Thus in units of \(2^{-b}\) the zero word has mass
\(2^D+2^m-1\), every nonzero decomposable tensor has mass seven,
and each remaining tensor has mass one. Indeed two independent
linear divisors force decomposability, when exactly the seven
nonzero forms in their three-space divide the tensor. Sum these
counts on the fibres of any projection. For injective lists
the total variation from support-uniform is exactly
[E3, equation (3)](EXTERIOR_CODES.md#how-close-to-uniform),
asymptotic to \(2^{-m}\). This includes the growing positive-rate
designs of [E5](EXTERIOR_CODES.md#positive-rate-without-discarding-words).
Neither the code nor its distances depend on the matching.

In both transfers the reading is \(2^{-u}c(q\prod_{p\in S_K}p)\)
modulo two with \(2u-2\) factors including \(q\). In the adaptive
case \(K\) is embedded using the **same** selected list for every
coordinate of the word. In the fixed-list proposition the embedding
and the supports are fixed. The laws here are finite sample laws.
They do not assert that a single choice map gives exact balance at
all cutoffs or that the unselected raw matrices have these counts.
