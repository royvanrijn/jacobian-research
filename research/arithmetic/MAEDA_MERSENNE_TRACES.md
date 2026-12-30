# Simultaneous traces in Mersenne dimensions

Keep the notation of [M48–M55](MAEDA_MERSENNE.md). Thus
\(m\) is an odd prime, \(d=2^m-1\), \(k=12d+10\),
\(w=(k-1)/2\) and \(G\) acts on the \(d\) level-one cuspidal
eigenforms. Write \(a_{ij}=a_j(f_i)\), \(\lambda_i=a_{i2}\).
The unique dyadic singleton fixes the orientation of every rational
splitting. This gives one simultaneous test on all odd ranks.

* [M56–M57](#one-test-for-all-odd-ranks) reduce the number of matching
  dyadic subsets from \(2^{(d-1)/2}\) to **less than \(2^{d/16}\)**
  for every prime \(m\ge19\), using the single auxiliary prime 2039.
  The bound counts survivors across all ranks, even at nonsquarefree
  reduction. It uses a finite calculation in weights through 2040 and
  a recurrence valid in all higher even weights.
* [M58](#equal-blocks) bounds the number of matching dyadic partitions
  by \(\exp(o(d))\) under transitivity with a longer trace column.
* [M59](#one-multiplier-for-the-complement-of-the-swap-orbit) gives
  a sufficient test on at most \(\binom d2-1\) residues that handles
  both problems at once. Its converse explains the limit of a
  fixed-weight approximation argument.
* [M60](#two-controls-on-the-trace-tests) gives exact tests in weights
  382 and 94. In weight 382 every two of the three traces pass at
  common ranks. Requiring all three on the same subset excludes them.

**The infinite sequence remains open.** Small lists can still contain
a global witness. No distribution of primes in varying splitting
fields is assumed.

## One test for all odd ranks

Set \(J=\{2,3,5\}\), \(t_j=\operatorname{Tr}_A(T_j)\),
\(B_j(r)=\lfloor 2r j^w\rfloor\), and
\[
 I_j(r)=[-B_j(r),B_j(r)]\cap[t_j-B_j(d-r),t_j+B_j(d-r)].
                                                               \tag{101}
\]
At each tested place \(v\), including two, choose a union \(S_v\) of
decomposition orbits of size in total \(r\), for the same odd
\(1\le r<d\). Require integers \(x_j\in I_j(r)\) with
\[
 x_j\equiv s_j(S_v):=\sum_{i\in S_v}a_{ij}\pmod {v^{h_{vj}}}
                        \quad(j\in J).                         \tag{102}
\]
The exponents may differ. The **selection** at each place must be the
same for all three coordinates. In particular use the trace of the
other part, \(t_j-x_j\), when bounding the complement. One cannot
simply shrink the bound on \(x_j\) to \(B_j(\min(r,d-r))\).

**Theorem M56 (Odd ranks and simultaneous records).**
Intransitivity gives a solution at every choice of finite precisions.
At two the only choices are the singleton together with a proper
subset of the \((d-1)/2\) pairs. The residue of \(x_2\) to \(4d+2\)
bits determines this choice uniquely. Exact rationality of the first
sum \(s_2(S)\) is equivalent to global invariance of \(S\).

Let \(R_p(k)\) count irreducible factors **with multiplicity** of
\(\det(X-T_2\mid S_k)\bmod p\), for an odd prime \(p\).
Suppose \(h_{22}\ge4d+2\) and
\(p^{h_{pj}}>2B_j(d)\) for \(j\in J\).
The total number of matching pairs of local selections at two and
\(p\), including the bounded triples, is at most
\[
                         2^{R_p(k)-1}-1 .                       \tag{103}
\]
Additional tests can only reduce the count of these pairs. The bound
also applies to distinct dyadic survivors. It does not count extra
lifts at further places.

*Proof.* Take the odd side of an invariant proper cut. Its sums are
rational algebraic integers, with (101) by [Deligne as used in
(52)](MAEDA_TRACE_SIEVE.md#what-is-read-at-two) on each side.
Local sums are integral for the same reason over \(\mathbb Q_v\).
The Chinese remainder test of [M28](MAEDA_TRACE_SIEVE.md#putting-the-local-upper-bounds-on-the-same-integers)
is exact for these interval conditions. For a combined residue \(z\)
modulo \(H\) and interval \([l,u]\), test
\(l+((z-l)\bmod H)\le u\).

By [M48 and M50](MAEDA_MERSENNE.md#orders-and-the-highest-slope),
a difference of two distinct geometric subset sums at two has
valuation at most \(4d+1\). Indeed at the first differing slope
the valuation is the slope itself for an ordinary pair or singleton.
At the exceptional pair the extra valuation is at most \(3/2\),
strictly less than the next gap. This proves separation, and applying
each element of \(G\) to an exact rational sum proves invariance.
Every odd local subset contains the singleton. In particular there is
exactly one odd global orbit, and its set is the intersection of all
invariant odd subsets including the whole set. This intersection
statement need not hold for records passing only finite congruences.

At \(p\) take any lift of residue Frobenius. Each cycle of roots
reduces to a Frobenius cycle with a positive integral repetition
number. Counting the repetitions over every residual orbit gives
\(R_p(k)\), so the lift has at most that many cycles. This argument
allows ramification and collisions. A local subset is a union of
cycles. Exactly half the unions have odd size by complementation.
Remove the full set. Each remaining choice determines at most one
bounded triple by the precision at \(p\), hence at most one subset
at two. \(\square\)

The same construction retains the denominator information of M28.
For a global projector \(P\) the odd denominator \(N\) in the Hecke
order divides the odd exponent \(E\) of the normalization quotient.
At every odd \(p\mid E\) keep the exact local denominator exponent
with the three traces, including exponent zero. For each surviving
\((r,x)\) maximize the exponent at each such prime among records
matching that triple. Write \(V\) for the maximum of the resulting
products over all survivors and 1, dropping a triple with an empty
list. Then \(N\le V\le E\) by the same witness argument.
For the split order, \(N=E_B\) since it contains 1 and its
normalization is generated by 1 and \(P\). Hence [M50–M51](MAEDA_MERSENNE.md#a-corank-discount-for-the-index)
give \(\log V\ge(k/2)\log k-O(k)\) in the intransitive case.
In particular along any unbounded sequence, a strict limsup below
\(1/2\) for \(\log V/(k\log k)\) implies eventual transitivity.
A bound on the number of triples alone gives no such estimate.

## A uniform count at one odd prime

[Conrey–Farmer–Wallace, §2, Lemma 1 and Proposition 1](https://arxiv.org/pdf/math/9811179#page=2)
study the periodic factors added at steps of the residual prime minus
one, in particular at level one for an operator prime distinct from
the residual prime. Their Theorem 1 assumes full symmetry at an
index in the given weight. Here we only need multiplicities by
degree. The following calculation uses a different step and needs
initial data only through weight \(p+1\).

**Theorem M57 (Residual degrees and the prime 2039).**
For any prime \(p\ge5\), even weight \(u\ge2\) and \(j>1\), let
\(N_j(u)\) be the number of irreducible degree-\(j\) factors of the
level-one cuspidal \(T_2\) polynomial modulo \(p\), with multiplicity.
Use zero in weight two. For \(u\ge p+3\) and
\(r=(u-2)\bmod(p-1)\), \(0\le r\le p-3\),
\[
 N_j(u)=N_j(u-p-1)+N_j(r+2)+N_j(p+1-r).                         \tag{104}
\]
For \(p=2039\) and \(D=\dim S_u\) one has
\[
 R_p(u)=\frac{10777}{173230}D+O(1),\qquad
 \sum_{j\ge64}jN_j(u)=\frac{65116}{173230}D+O(1).                \tag{105}
\]
For the Mersenne weights, \(R_p(k)<d/16\) for every prime \(m\ge19\).
Thus (103) beats \(2^{d/16}\) throughout this range. Also, for all
sufficiently large such weights, more than \(3d/8\) eigenforms lie
in global orbits of size at least 64.

### Counting before passage to cohomology

Use the usual homogeneous degree-\(n\) polynomial lattice \(V_n\)
over \(\mathbb Z_p\), with right action \(P|g(v)=P(gv)\) on column
vectors, \(n=u-2\). For \(\Gamma=\mathrm{PSL}_2(\mathbb Z)\) use
cocycles on \(\Gamma\), equivalently on \(\mathrm{SL}_2(\mathbb Z)\)
since the central involution acts trivially and 2 is invertible.
As in [M45](MAEDA_DISCRIMINANT_CHARACTERS.md#integral-matrices-and-their-low-rows),
\(\Gamma=C_2*C_3\). Hence for a module \(V\) the cocycles
\(Z^1(\Gamma,V)\) are the two generator values in the kernels of
the corresponding cyclic norms. Each kernel is the image of the
idempotent subtracting the average. Thus taking cocycles is exact on
these modules and commutes with reduction. There is no assumption
that taking invariants or taking cohomology commutes with reduction.

Use the determinant-two representatives
\(\beta_i=\left(\begin{smallmatrix}1&i\\0&2\end{smallmatrix}\right)\)
for \(i=0,1\), and \(\operatorname{diag}(2,1)\).
These are the three left cosets, by triangular reduction of
index-two lattices. If \(\beta_i\gamma=\gamma_i\beta_{j(i)}\),
the operator on cocycles is
\(C\mapsto(\gamma\mapsto\sum_i C(\gamma_i)|\beta_{j(i)})\).
The cocycle identity follows by composing the permutations. The
formula is natural in the coefficient module and integral.
On coboundaries it is induced by \(\sum_i|\beta_i\), by cancellation.
This latter operator is triangular with integer diagonal in the
monomials. Consequently coboundaries contribute only linear factors
in characteristic zero reduced modulo \(p\).

By [Sahu v1, Theorem 1.1, (1.2), (2.2)–(2.3), (4.3) and Proposition 4.3](https://arxiv.org/pdf/2410.20385v1)
on the full modular group in weight \(u\ge2\), ordinary cohomology
over \(\mathbb C\) gives \(M_u\) and the antiholomorphic cusp copy,
Hecke equivariantly. In these conventions the slash sum on forms
is \(2^{u-1}f(2z)+\tfrac12\sum_{i=0}^1 f((z+i)/2)\).
The level-one Eisenstein quotient contributes at most the single
root \(1+2^{u-1}\), by constant terms. Both cusp copies have the same
integral characteristic polynomial. All characteristic polynomials
here can first be taken over the rationals. It follows that the
degree-\(j\) count on cocycles over \(\mathbb F_p\) is exactly
\(2N_j(u)\) for \(j>1\), including \(n=0\) where the cocycles vanish.

### The two low weights in a step

Now work modulo \(p\), with \(n\ge p+1\). Multiplication by
\(X^pY-XY^p\) embeds \(V_{n-p-1}\otimes\det\) into \(V_n\).
The quotient is the space \(W_r\) of functions on nonzero vectors
homogeneous of degree \(r\). Indeed the kernel of evaluation consists
of forms divisible by the linear equation of each rational line,
whose product is the indicated polynomial up to a unit. The quotient
and target both have dimension \(p+1\).

Evaluation embeds \(V_r\) in \(W_r\). Pair \(W_r\) perfectly with
\(W_{p-1-r}\) by summing products over the lines, independent of
representatives. The subspaces \(V_r,V_{p-1-r}\) annihilate each
other. On \((x,1)\) the sum of \(x^i\) is zero for \(0\le i<p-1\)
and \(-1\) for \(i=p-1\), cancelled in the last case by \((1,0)\).
Dimensions give \(W_r/V_r\simeq V_{p-1-r}^*\). For \(a=p-1-r<p\),
\(V_a^*\simeq V_a\otimes\det^{-a}\) by the two-dimensional alternating
pairing and symmetrization using \(1/a!\). A determinant twist
multiplies the cocycle operator by a power of 2, a unit preserving
factor degrees with multiplicities. Add the three counts by exactness
and divide by two to obtain (104). \(\square\) for the recurrence.

### The numerical constants

In \((p-1)/2\) consecutive steps the residue decreases by two and
runs through all even classes. For a weight increment
\(\Delta=(p^2-1)/2\) the increase of each nonlinear count is therefore
\[
 C_j=2\sum_{u=4,6,\ldots,p-1}N_j(u)+N_j(p+1).
\]
Set \(H(u)=\sum_{j>1}(j-1)N_j(u)\), so \(R_p(u)=\dim S_u-H(u)\).
The [checker](check_maeda_mersenne_traces.py) at 2039 gives
\[
 \sum_{u=4,6,\ldots,2038}H(u)=81151,\quad H(2040)=151,\quad
 \sum_{j\ge64}jC_j=65116.
\]
The dimension increases by \(D_0=\Delta/12=173230\) per period
away from the exceptional weight two. The increase of \(H\) is
162453. This proves (105), and \(8\cdot65116>3D_0\).
Each root reducing to degree at least 64 lies on a cycle of length
at least 64 by the proof of M56, proving the orbit assertion.

In the Mersenne progression \(k=12d+10\), the number of whole
periods is \(\lfloor d/D_0\rfloor\). The remaining dimension is
less than \(D_0\), so
\(R_p(k)\le10777d/D_0+D_0<d/16\) for \(d\ge2^{31}-1\).
At \(m=19,23,29\), (104) gives respectively
\(32595,521611,33399924\), each strictly below \(d/16\).
These are all remaining primes in the stated range. \(\square\)

For the finite input use the unit triangular basis
\(\Delta^i E_4^{(u-6e)/4-3i}E_6^e\), \(e=u/2\bmod2\),
through Fourier degree \(2\dim S_u\). The dimension is
\(\max(0,\lfloor(u-6e)/12\rfloor)\). Use the modular row
calculation of [M55](MAEDA_MERSENNE.md#two-exact-certificates)
with the correction \(2^{u-1}\). For each factor the checker
verifies the product with multiplicities, coprimality, the Frobenius
identity and the gcd tests at proper divisors of its degree.

## Equal blocks

Write \(bq=d\), \(b,q>1\), and \(L\) for the least prime divisor
of \(d\). At each place allow only partitions \(\pi\) into \(q\)
blocks of size \(b\) permuted by the decomposition group. Use
\[
 P_\pi(X,U)=\prod_{C\in\pi}\left(X-\sum_{j\in J}U_j s_j(C)\right),
 \qquad
 x_i(\pi)=\sum_{C\in\pi}s_2(C)s_i(C)\quad(1\le i\le d).
\]
Here \(s_i\) uses the same definition as (102) for all Hecke indices.
All coefficients and entries are local integers. Neither an individual
block nor its three sums need be rational over the local base field.
For a global system both displays are integral over \(\mathbb Z\)
and rational. The polynomial keeps the three sums together even if
two blocks have the same \(T_3\) value.

**Theorem M58 (Counting compatible partitions).**
Require a common integer polynomial of coefficient heights at most
\(H=(1+6b\,5^w)^q\) matching \(P_\pi\) at two and \(p\) to precisions
\(2^a,p^c\) with \(a>q(4d+1)\), \(p^c>2H\).
There are at most \(q^{R_p(k)}\) matching pairs of partitions.

Suppose now that \(G\) is transitive. For a dyadic partition use
the following additional test, which also makes sense on its own.
Require \(x\in\mathbb Z^d\), \(x_i\equiv x_i(\pi)\bmod 2^{h+6d}\),
and, with the regular trace matrix \(F\) of M48, require
\[
 Y=\sum_i(F^{-1}x)_i T_i\in\bar A,\qquad
 |\sigma(Y)|\le R=2b\,2^w\quad\text{for all real embeddings}.
                                                               \tag{106}
\]
Here \(\bar A\) is the maximal order. Integrality can be tested by
the characteristic polynomial of multiplication by \(Y\).
For \(h>4d+1\), set \(t=1+\lfloor q\log_2(2R)/h\rfloor\).
If \(t\le q\), the number of dyadic partitions passing (106) is at most
\[
 \frac{\binom{\binom db}{t}}{\binom qt}.
                                                               \tag{107}
\]
In particular the total over all sizes is \(\exp(o(d))\) for
\(h/(k\log d)\to\infty\). For \(h>q\log_2(2R)\) it is enough to
count the \(\binom{(d-3)/2}{(b-3)/2}\) possible fixed blocks at
that size. For
\[
              h>\left(1+\frac{(q-1)L}{L-1}\right)\log_2(2R)    \tag{108}
\]
every passing partition is globally invariant.

*Proof.* Deligne's bound gives the coefficient height by multiplying
the sums of absolute coefficients. The odd partition determines the
integer polynomial. Two distinct dyadic partitions differ by a block
\(C\) absent in the other. Specialize to \(U=(1,0,0)\), \(X=s_2(C)\).
The first polynomial vanishes and the other has valuation at most
\(q(4d+1)\) by M56. Thus at most one dyadic partition can match.
For the Frobenius lift in M56 there are at most \(q!\) possible
permutations of labelled blocks. Once this permutation is fixed,
a map to the blocks is determined by the image of one vertex per
cycle of the lift. Divide the resulting upper bound by \(q!\), since
each actual partition has that many labellings. This proves the
first assertion, with no transitivity hypothesis.

For a genuine block system take the element of \(A\) whose value
at each line \(i\) is \(s_2(C_i)\) for its block \(C_i\), as in
[M32](MAEDA_PAIR_TRACES.md#from-edges-to-integers). Its traces
against the basis are the displayed column. This proves necessity
of (106). Conversely for any passing column, pairing with a dyadic
line projector gives
\[
                    v_2(Y_i-s_2(C_i))\ge h .
\]
Indeed the projector's coefficients have valuations at least
\(-6d\) by [M50 (92)](MAEDA_MERSENNE.md#integral-estimates-for-this-weight)
and unit triangularity. Thus a single \(Y\) specifies at most one
partition by M56.

Since \(A\) is a field, two distinct such \(Y,Y'\) have nonzero
integer difference norm of absolute value at most \((2R)^d\).
If their partitions share \(t\) blocks, at least \(tb\) factors
of that norm have valuation at least \(h\) and none have negative
valuation. This contradicts \(tbh>d\log_2(2R)\). Counting the
\(t\)-element collections of whole blocks gives (107). Its logarithm
is at most
\[
 t b\log(e q)
   \ll d\frac{\log(eL)}L+\frac{d k\log d}{h},
\]
using \(q\ge L\ge2m+1\) and the decreasing function
\(\log(e q)/q\). Sum over at most \(d\) sizes. For \(t=1\) use the
unique fixed block containing the singleton and the ramified pair
by M48.

Finally put \(r=[\mathbb Q(Y):\mathbb Q]\), \(e=d/r\). Each
distinct value occurs \(e\) times, all within one block by M56.
Thus \(e\mid b\). If \(l=b/e>1\) then \(l\ge L\), \(r=ql\), and
each block contains \(l\) distinct values congruent to precision
\(h\). The nonzero integer discriminant of the minimal polynomial
has valuation at least \(r(l-1)h\) and absolute value at most
\((2R)^{r(r-1)}\). Hence
\(h\le (ql-1)\log_2(2R)/(l-1)\), contradicting (108).
So \(e=b\) and the blocks are precisely the fibres of a rational
Hecke element. They are permuted by \(G\). \(\square\)

The bound (107) counts partitions, not the number of integral
columns one might have to search. Already \(h=\lceil k(\log d)^2\rceil\)
gives the subexponential estimate. It need not give (108).

## One multiplier for the complement of the swap orbit

A small positive residue on every member of a list can exclude
*all* its nonempty subsums. The difficulty with using this observation
is that the sum over the full set is itself a rational trace.
At two there is a specific term we can omit.

Let \(E_*\) be the unordered pair exchanged by inertia. On the other
unordered pairs take the decomposition orbits \(D_1,\ldots,D_n\).
For \(j\in J\) put
\[
 u_{ij}=\sum_{\{s,t\}\in D_i} a_{sj}a_{tj}\in\mathbb Z_2,\qquad
 B(c)=4\binom d2\sum_{j\in J}|c_j|j^{k-1}\quad(c\in\mathbb Z^3).
\]
Use least nonnegative residues
\(z_i=(\sum_j c_j u_{ij})\bmod 2^h\).

**Theorem M59 (A simultaneous exclusion with one multiplier).**
The inequalities
\[
               B(c)<\min_i z_i,\qquad
               \sum_i z_i<2^h-B(c)                            \tag{109}
\]
imply \(G=S_d\). For fixed \(k\), if \(G=S_d\) then (109) holds
for some \(h\) and \(c=(a,0,0)\) with \(a>0\).

*Proof.* If the orbit \(G E_*\) contains every edge, the conjugates
of inertia give all transpositions. Otherwise the **complement** of
that orbit is a nonempty union of the \(D_i\). Its sum with the
indicated weights is an integer by global invariance and has absolute
value at most \(B(c)\) by Deligne. Its residue lies strictly between
\(B(c)\) and \(2^h-B(c)\) by (109), impossible. This covers
intransitivity as well as imprimitive actions. One can also apply the
same test to the dyadic pairs of vertices, omitting the singleton and
using \(s_j\) in place of \(u_{ij}\), with bound
\(2d\sum_j|c_j|j^w\). That version excludes intransitivity by
taking the complement of the singleton's global orbit.

For the converse assume full symmetry. Any rational linear combination
of the \(\lambda_i\) that is rational has constant coefficients, by
subtracting the image under a transposition. If a rationally weighted
sum of the \(\lambda_s\lambda_t\) over unordered pairs is rational,
subtract its image under \((a\,b)\) and divide by
\(\lambda_a-\lambda_b\). The coefficients of the resulting linear
relation are zero at \(a,b\) and are the differences of the two edge
weights at every other vertex. They all vanish. Hence all edge weights
are equal. With the weight at \(E_*\) zero this proves that
\(\sum_i l_i u_{i2}\notin\mathbb Q\) for every nonzero integer
vector \(l\).

Write \(M=2^h\), \(B_0=B((1,0,0))\) and take
\(1\le a\le\lfloor M/(8nB_0)\rfloor\).
The points \((a(u_{i2}\bmod M)/M)_i\) modulo one become uniformly
distributed as \(h\) grows at this fixed weight. Indeed for any
fixed \(l\ne0\) the least absolute residue of \(\sum l_i u_{i2}\)
has magnitude tending to infinity. A bounded subsequence would
make the sum an integer. A geometric sum bounds the corresponding
normalized exponential average by
\(M/(2\lfloor M/(8nB_0)\rfloor)\) divided by that magnitude, so it
tends to zero.

For clarity, to hit the box \((1/(4n),1/(2n))^n\) take the product
over coordinates of \(\cos^{2s}(\pi(x_i-3/(8n)))\).
For fixed \(s\) this is a trigonometric polynomial, so its average
tends to its integral \((4^{-s}\binom{2s}s)^n\ge(2s+1)^{-n}\).
Outside the box it is at most \(\cos^{2s}(\pi/(8n))\), smaller
than this lower bound for sufficiently large fixed \(s\).
A point in the box gives (109). \(\square\)

Thus the short list of inequalities has a cost. Its converse uses
full symmetry to exclude rational relations, and gives no independent
estimate in growing weight. A concrete sufficient goal is to find
(109) with \(h\le d^3\) for unbounded prime \(m\). The precision cap
is a stronger target, with no claim that the converse achieves it.

## Two controls on the trace tests

**Proposition M60 (Weight 382 and a dyadic certificate at 94).**
At \(k=382\), use only two as a place, with bit precisions
\((200,310,455)\) for \(T_2,T_3,T_5\) respectively. Of the 32767
proper odd choices, the counts passing (101)–(102) are

| Coordinates | 2 | 3 | 5 | 2,3 | 2,5 | 3,5 | 2,3,5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Choices | 2245 | 6028 | 234 | 419 | 15 | 35 | 0 |

All three two-coordinate lists realize each of the ranks
\(11,13,15,17,21\). Decreasing any one precision by one bit leaves
respectively \(3,6,6\) joint survivors. At \(k=94\), (109) holds
with \(h=130\) and \(c=(2283405,0,0)\). Hence the groups are
\(S_{31}\) and \(S_7\). Both weights are within
[Ghitza–McAndrew, Theorem 1.5](https://arxiv.org/pdf/1207.3480#page=3).
The second also has the odd-prime certificate of M55.

*Proof by exact calculation.* At 382 use the integral Fourier
basis of M48 through degree \(5d\), including the correction term
\(j^{k-1}a_{n/j}\) when \(j\mid n\). Put \(U=T_2\),
\(f=\det(X-U)\) and
\[
 b_j=\operatorname{Tr}(\operatorname{adj}(X-U)T_j),\qquad
 \frac{b_j}{f}=\sum_i\frac{a_{ij}}{X-\lambda_i}.
\]
The checker computes the adjugate coefficients by comparing powers
of \(X\) after multiplication by \(X-U\). For each slope \(s\)
let \(\mu\) be the minimum coefficient valuation of \(f(2^s X)\).
Form \(A=2^{-\mu} f(2^s X)\) and
\(B_j=2^{s-\mu} b_j(2^s X)\). All coefficients are checked integral.
The ratio now has poles at \(2^{-s}\lambda_i\) with the same residues.

Factor \(A=gh\) with \(g\) the monic unit-root factor, lifting its
coprime separation modulo two from the power of \(X\) as in
[the slope routine](check_buzzard_fields.py). The lift allows a drop
in degree of \(h\) modulo two. Since \(h\) is invertible modulo \(g\),
the coefficient of \(X^{\deg g-1}\) in \(B_j h^{-1}\bmod g\)
is exactly the sum of the residues on this slope. Indeed after
division by \(g\) this remainder gives the partial fractions at its
roots, and the coefficient is their sum by expansion at infinity.
This computes all three traces together modulo \(2^{455}\), without
division by the difference of the exceptional roots. The 15 pairs
and the singleton exhaust the 31 lines. Start with the singleton,
adjoin any subset of the pairs except all, and intersect the three
lists by subset index. M56 gives transitivity, and primeness of 31
and the inertia swap give full symmetry.

At 94 the slopes are \(6,14,23,29\) with lengths \(2,2,2,1\).
The second pair is exceptional. Use the same monic factors, writing
\((a,u),(b,v),(c,w')\) for the sums and products of **unit** roots
at the paired slopes, and \(z\) for the last unit. Apart from the
exceptional edge, the nine dyadic orbit sums of products are
\[
 2^{12}u,\ 2^{46}w',\ 2^{20}ab,\ 2^{37}bc,\
 2^{35}za,\ 2^{43}zb,\ 2^{52}zc,\ 2^{29}y_1,\ 2^{29}y_2.
\]
Indeed the two ordinary pairs are swapped simultaneously and the
exceptional pair separately. The two matchings between ordinary
pairs have normalized sums \(y_1,y_2\) with sum \(ac\) and product
\(w'a^2+uc^2-4uw'\) by expansion. This quadratic reduces to
\(X(X+1)\), so lift both roots before restoring the scale.
With \(M=2^{130}\) the checker verifies
\(B(c)<M/500\), \(\min z_i>M/60\) and \(\sum z_i<2M/3\)
for the stated multiplier vector. Here \(B(c)\) refers to the
vector in (109). Apply M59. \(\square\)

### Replay and remaining estimate

From the repository root with CPython 3.12.3, python-flint 0.9.0
and FLINT 3.6.0 run

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_maeda_mersenne_traces.py

The internal run recovered the seed sums, three initial exponents
and both controls. It compared (104) with direct factorization
through weight 1000 for \(p=5,11,17,29\), checked the extra digits
at 94 and the total traces at 382, and rejected a corrupted
singleton length. There is no independent replay, formal verification
or external review.

One route to the sequence is to exclude the remaining odd subsets
in M56 and the partitions of M58 at the same weights. The other
is to construct the multiplier of M59 independently of the group.
Neither the period computation nor the norm estimate forces an
empty list or supplies such multipliers.
