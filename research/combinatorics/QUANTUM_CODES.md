# Quantum stabilizer codes from Cassels–Tate pairings

Fix a binary linear code and let a single prime choose the edges of a
graph on its coordinates. At every positive rate up to the quantum
Gilbert–Varshamov bound, the relative density of primes giving at
least the target distance tends to one as the length grows. The
binary code must itself have at least the target distance.
The graph can be the first Cassels–Tate matrix of **one twist** of
\(E=[1,-1,1,-9,-8]\) over \(\mathbb Q\).

## The arithmetic input

Take \(n\) distinct primes \(p_i\equiv1\bmod4\) with
\((p_i/431)=-1\), pairwise nonadjacent in the
[Selmer graph](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
Write \(P=\prod_i p_i\). Vary the prime \(q\) in
\[
 \mathcal Q_-=\{q\nmid862:\ q\equiv3\bmod4,
                     X^3-X-8\text{ is irreducible modulo }q\}.
\]
This family has density \(1/6\) among primes. Use either matrix below,
with the choice made before sampling.

* Take the matrix of the first Cassels–Tate pairing in the marked basis
  of the two-Selmer group of \(E^{(-qP)}\), with \(1/2\) read as \(1\)
  in \(\mathbb F_2\).
* Take the entry \(ij\) from the corresponding pair twist
  \(E^{(-qp_ip_j)}\). Equivalently, join \(i,j\) just when that twist
  has rank zero and two-primary Tate–Shafarevich group \(C_2^2\).

The [arithmetic interlace law, Theorem 1](ARITHMETIC_INTERLACE.md#one-matrix-for-the-whole-family)
identifies these on pools with all offsets zero, available for every
\(n\). In fact **either** choice works on any edgeless pool.
By the [signed pairing theorem](THETA_THREE_CYCLES.md#signed-three-cycle-twists)
the two matrices change by the same form, so they differ by a fixed
alternating matrix. The pair changes are jointly uniform. Thus \(M=M(q)\)
is uniform on \(\operatorname{Alt}_n(\mathbb F_2)\) in relative natural
prime density, also in a compatible fixed reduced progression. Only
this distribution enters the first theorem.

## Fixing the classical code first

Let \(C\le\mathbb F_2^n\) have dimension \(k\), \(1\le k\le n\),
and set \(L=C^\perp,\ r=n-k\). For a Pauli label \((a,b)\) use
\(X^a Z^b\) up to phase and weight
\(w(a,b)=|\operatorname{supp}a\cup\operatorname{supp}b|\).
Write \(D\) for the quantum distance. Say the code is **pure to**
\(d\) if every nonidentity Pauli of weight below \(d\) anticommutes
with some stabilizer generator. This suffices for \(D\ge d\).

**Theorem 1 (One moving prime).**
For every \(q\), the label space
\[
                   S_q=\{(x,M(q)x):x\in L\}
\]
gives an \([[n,k,D]]\) stabilizer code with \(D\le d(C)\).
For \(1\le d\le d(C)\), the prime-limit mean number of nonzero labels
of weight below \(d\) commuting with the stabilizer is exactly
\[
        2^{-r} B_n(d),\qquad
        B_n(d)=\sum_{j=1}^{d-1}\binom nj(3^j-1).                 \tag{1}
\]
By Markov’s inequality this bounds the probability of failing purity to \(d\), hence also
\(\Pr(D<d)\).

Fix \(0<\delta<1/2\) and put
\[
 h=H_2(\delta)+\delta\log_2 3,\qquad
 H_2(t)=-t\log_2 t-(1-t)\log_2(1-t).
\]
For \(0<R\le1-h\), take \(k=\lfloor Rn\rfloor\) and
\(d=\lceil\delta n\rceil\). For all sufficiently large \(n\) one
can fix such a \(C\) of distance at least \(d\). For **each** such
choice the failure probability is
\[
               O_\delta\!\left(n^{-1/2}2^{-n(1-R-h)}\right).      \tag{2}
\]
First take the prime density at fixed \(n\), then let \(n\) grow.
Thus the relative success density tends to one, including at the
boundary with this rounding. Without a progression the density of
successful eligible primes among **all** primes tends to \(1/6\).
No further selection by pairing values is needed. The bound is uniform
in the fixed choice of \(C\), with no simultaneous guarantee over all
such spaces.

**Proof.** Since \(ZX=-XZ\), commuting two Paulis with labels
\((a,b)\) and \((x,y)\) past one another gives the sign
\((-1)^{a\cdot y+b\cdot x}\). Symmetry of \(M\) makes \(S_q\)
isotropic. Choose Hermitian Pauli representatives for a basis of \(S_q\).
The \(r\) independent labels ensure that no nonempty product is scalar.
The joint positive projector, the product of \((I+g)/2\) over the
generators \(g\), therefore has trace \(2^{n-r}=2^k\).

A label belongs to the symplectic orthogonal precisely when
\[
              (a,b)\in S_q^{\perp_s}
              \quad\Longleftrightarrow\quad b+Ma\in C.           \tag{3}
\]
Anticommuting errors take the code to an orthogonal space. A commuting
Pauli preserves the code and acts as a scalar there exactly for labels
in \(S_q\). Indeed for any other commuting label the trace against
the projector is zero by the same expansion. Thus \(D\) is the
minimum weight on \(S_q^{\perp_s}\setminus S_q\). In particular
\((0,b)\) for \(0\ne b\in C\) is always logical. This proves the
upper bound and explains the necessary classical distance condition.
Under purity to \(d\), the product of two distinct Pauli errors of
weight at most \(\lfloor(d-1)/2\rfloor\) has nonzero label of weight
below \(d\). Their images of the code are therefore orthogonal. One
can measure which image occurred and undo the Pauli, correcting the
whole span of these errors.

For \(a\ne0\), \(Ma\) is uniform on \(a^\perp\). Indeed alternation
gives containment, and for \(y\in a^\perp\) and \(u\cdot a=1\),
the alternating matrix \(yu^t+uy^t\) sends \(a\) to \(y\).
The fibres of this linear map have equal size. The functional
\(y\mapsto a\cdot y\) cuts \(b+C\) in half if \(a\notin L\), and otherwise
is constant there with value \(a\cdot b\). Hence
\[
 \Pr((a,b)\in S_q^{\perp_s})=
 \begin{cases}
  2^{-r} & a\notin L,\\
  2^{1-r}\mathbf1_{a\cdot b=0} & 0\ne a\in L .
 \end{cases}                                                     \tag{4}
\]
In the second case toggle \(b_i\) at any one fixed \(i\) with \(a_i=1\).
This exchanges \(X\) and \(Y\) there, preserving the support and
reversing \(a\cdot b\). Thus the average in either case is \(2^{-r}\)
on every weight shell for the fixed \(a\). Each support of size \(j\)
has \(3^j-1\) labels with \(a\ne0\). The omitted all-\(Z\) label never
commutes for \(0<j<d\). This proves (1) by linearity of expectation.
Counting even low-weight stabilizers as failures gives the stated bound.

For existence, a uniform \(k\)-space contains a given nonzero vector
with probability \((2^k-1)/(2^n-1)\) by symmetry. Its expected number
of nonzero words of weight below \(d\) is at most
\(2^{-r}\sum_{j=1}^{d-1}\binom nj\), exponentially small since
\(1-R\ge h>H_2(\delta)\). Fix any successful space before choosing
\(q\). For (2), successive terms going down from \(j=d-1\) in
\(\binom nj3^j\) have ratio \(j/(3(n-j+1))\), bounded away from
one. Stirling's formula at \(j=\delta n+O(1)\) gives
\(B_n(d)=O_\delta(2^{nh}/\sqrt n)\). Apply (1). No independence
between different errors is required.

## Five qubits at the prime three

**Proposition (A five-cycle).**
Take \(C=\langle11111\rangle\) and use the pair readings. The primes
\[
                 (p_1,\ldots,p_5)=(13,241,269,401,853),\quad q=3
\]
give a pure \([[5,1,3]]\) code. For this \(C\) the relative prime
density of purity to three is exactly \(3/256\).

**Proof.** The fixed primes pass the congruence and symbol tests,
and \(X^3-X-8\) has no root modulo 3. In lexicographic pair order
the second and third components of PARI/GP
[ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
on \(E^{(-3p_ip_j)}\) are
\[
 \begin{array}{c|rrrrrrrrrr}
 ij&12&13&14&15&23&24&25&34&35&45\\ \hline
 r_2&2&0&2&0&2&0&0&0&2&2\\
 s  &0&2&0&2&0&2&2&2&0&0
 \end{array}
\]
Here \(s=\dim(\mathrm{Sha}[2]/2\mathrm{Sha}[4])\) and \(r_2+s\)
is the two-Selmer dimension since the rational two-torsion is zero.
The signed theorem preserves the pair kernels, so dimension two
on all pairs certifies the original pool is edgeless. By the
[four-Selmer radical calculation](ARITHMETIC_INTERLACE.md#one-matrix-for-the-whole-family)
\(s\) is the first pairing rank. The entries \(s/2\) give the cycle
\(1,3,4,2,5,1\). This uses no assertion about offsets on larger sets.

Identify a syndrome in (3) with a subset modulo complementation.
For a vertex \(i\) the \(Z,X,Y\) errors give respectively its singleton,
its pair of neighbours, and the complement of its closed neighbourhood.
These run through the five singletons, five diagonals and five sides.
All fifteen are distinct and nonzero, excluding every commuting error
of weight one or two. The label \((e_i,Me_i)\) commutes, has weight
three and lies outside \(S_q\) since \(e_i\) has odd weight.

Conversely, degrees zero and four give a zero \(X\) or \(Y\) syndrome,
and degrees one and three give a collision with a singleton. Purity
to three therefore forces a simple 2-regular graph on five vertices,
necessarily a cycle. There are \(5!/10=12\) such graphs among
\(2^{10}\), proving the density.

## A simultaneous limit using two Selmer classes at a time

**Theorem 2 (Prime cutoffs).**
In Theorem 1 choose an edgeless pool with \(\log P=O(n^2)\).
Such pools exist with each fixed prime of \(O(n)\) bits by
[the finite supply of columns](MINOR_HEIGHTS.md#a-finite-supply-of-columns)
with \(m=n\), one representative and the empty graph. Use either
matrix, without requiring the two to coincide. Sample uniformly on
\(\mathcal Q_-\) up to \(z\) or in \((z,2z]\), with no progression.
Allow constants also to depend on the bound for \((\log P)/n^2\).
Then (2) holds as \(n\to\infty\) provided
\[
                        \log z\ge A n^3                         \tag{5}
\]
for a sufficiently large constant depending on the pool height bound.
Separately, under Dedekind GRH it suffices that
\[
                    \log_2 z\ge 2(1-R)n+6\log_2 n .             \tag{6}
\]
For just \(O_\delta(n^{-1/2})\) failure one can replace \(1-R\)
by \(h\) in (6). The pools and binary spaces are fixed before
sampling. These are sufficient sizes, with no search-time guarantee.

**Proof.** Put
\[
  \eta=\max_{\substack{x,a\ne0\\
     \operatorname{supp}x\cap\operatorname{supp}a=\varnothing}}
      \left|\mathbb E_q(-1)^{x^tM(q)a}\right|,
\]
taking zero for an empty maximum. The sample mean of the
count in (1) differs from \(2^{-r}B_n(d)\) by at most
\(\eta B_n(d)\). Indeed write (3) as the indicator
\[
               2^{-r}\sum_{x\in L}(-1)^{x\cdot b+x^tMa}.
\]
The nonidentity pure \(Z\) errors below \(d\) contribute zero. For \(a\ne0\)
the term \(x=0\) gives the main term. At fixed \(a\) and weight,
toggling \(b_i\) cancels every term for which \(x_i=a_i=1\)
at some index. The remaining nonconstant terms have disjoint
supports and total absolute coefficient at most one per error.
Thus only these parities need estimates.

For such a parity the [signed Frobenius calculation](THETA_THREE_CYCLES.md#the-joint-distribution)
can be made in degree **384**, independently of \(n\).
Write \(\alpha_i\) for the marked vertex cocycles in \(V=E[2]\).
For each cross pair orient the calculation from the support of \(x\)
to the support of \(a\), so the corrected primitive \(\gamma_{ij}\)
has differential \(\alpha_i\cup_e\alpha_j\) for the binary Weil
pairing \(e\). This choice is allowed separately on each pair by
symmetry. The local corrections are characters. Put
\[
 u=\sum_i x_i\alpha_i,\qquad v=\sum_j a_j\alpha_j,\qquad
 \gamma=\sum_{i,j}x_i a_j\gamma_{ij}
\]
with only cross pairs in the last sum. Then \(d\gamma=u\cup_e v\).
Bilinearity, including linearity of \((\tau-1)^{-1}\) on \(V\)
for a three-cycle \(\tau\), gives the parity up to a fixed bit as
\[
                 \gamma(\tau)+e((\tau-1)^{-1}u(\tau),v(\tau)).
\]
The fixed bit absorbs the reference entries and any change from
the pair matrix to the full twist.

Retain the residual action and \(\sqrt{-1}\) (degree 12), the two
cocycles and this one primitive. In addition to the cocycle rules,
\[
 \gamma(gh)=\gamma(g)+\gamma(h)+e(u(g),g v(h)).
\]
Thus the data multiply using only the retained values and define a
finite Galois quotient by continuity. The two cocycles supply all
\(4^2\) translations over the first field by simultaneous evaluation.
Indeed one vertex in each disjoint nonempty support can supply an
arbitrary value while all other evaluations vanish.
For two lifts of translations
\((U,0),(0,W)\) with \(e(U,W)=1\), the differential gives primitive
value one on their commutator. It fixes all preceding data. Thus
the degree is \(12\cdot4^2\cdot2\), and multiplying by this commutator
reverses the sign on eligible elements while preserving every abelian
character. The sign is a class function there by the pair calculation.

Finite ramification lies over \(862P\), so by the
[different bound](THETA_INTERVALS.md#governing-fields-for-simultaneous-first-pairings)
the log root discriminant is \(O(T)\) for \(T=\log(862P)\).
No eligible prime ramifies. Apply the single-character argument of
[the finite counts (20)–(21)](THETA_INTERVALS.md#finite-counts-for-a-given-pool)
in this quotient. In (20) one uses the cyclic subgroup generated by
each class representative. The log conductor parameter is \(O(T)\)
by conductor–discriminant and bounded degree. The commutator cancels
both the main term and any close exceptional quadratic term, just as
in the signed calculation. For (21) sum the class errors under GRH.
The fixed degree-12 field gives a denominator asymptotic to one
sixth of the logarithmic integral over the interval. With absolute constants this gives
\[
 \eta\ll
 \begin{cases}
  \exp(-c\log z/T)+\exp(-c\sqrt{\log z}) & \log z\ge C_0 T,\\
  \log(2z)(T+\log(2z))/\sqrt z & \text{under Dedekind GRH}.
 \end{cases}
\]
Since \(T=O(n^2)\), (5) or (6) in its respective case gives
\(\eta=O(2^{-(1-R)n})\). For (6) the numerator is \(O(n^3)\)
at the lower endpoint and the bound decreases thereafter. The
weaker cutoff similarly gives \(O(2^{-hn})\). Multiplying by the
volume estimate proves the assertions. The linear bit bound concerns
only the code property. A sample of \(2^{O(n)}\) primes covers
a vanishing fraction of the \(2^{\binom n2}\) graphs.

## Relation to graph codes

[Schlingemann, Theorem IV.1 and Lemma V.2](https://arxiv.org/pdf/quant-ph/0111080)
gives this stabilizer with the two coordinate blocks exchanged.
Take output adjacency \(M\) and an injective input block with image
\(C\), so the kernel of its transpose is \(L\). The five-cycle with
one input joined to every output is the known example of
[Schlingemann and Werner, §IV](https://arxiv.org/pdf/quant-ph/0012111).

[Kovalev, Dumer and Pryadko, §V, (24)–(27)](https://arxiv.org/pdf/1108.5490)
fix a graph, require sufficient graph-state distance and count over
binary codes. Here the classical space stays fixed as the prime varies.
[Khesin, Lu and Shor, Theorems V.6–V.7](https://arxiv.org/html/2411.14448v1)
give the usual quantum bound and study a random graph construction
with control of stabilizer weights for growing sublinear distances.
The present application concerns arithmetic sampling at linear distance.
It makes no claim to a new quantum rate, sparse checks or efficient
decoding.

## Finite checks

Run from the repository root with Python 3 and PARI/GP.

```sh
python3 research/combinatorics/replay/check_quantum_codes.py
```

The [checker](replay/check_quantum_codes.py) uses the displayed
prime list and no curve database. With Python 3.12.3 and PARI/GP
2.15.4 it recovered the five edges and found exactly 12 successes
in 1024 graphs by direct symplectic commutation. It also checked
(4) and the weight counts for \(a\ne0\) on every graph and all
\(2,5,16,67\) subspaces at lengths one through four respectively,
including the zero and full spaces. These internal calculations
test the example and the finite identities. The prime limits and
the bounds in growing dimension use the written proofs.
