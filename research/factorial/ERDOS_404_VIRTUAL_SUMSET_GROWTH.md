# Final digits from repeated sumsets of the free sites

Fix the actual boundary throughout. Short integer relations on the
free sites bound how many different final digits occur **after
matching**, even when a relation would reuse a site. In the proof the
repetition costs an exponent. Each witness counted in the conclusion
uses each site at most once.

At depth nineteen this gives four digits somewhere in each fixed
two-digit class in the original window and eleven somewhere in each
fixed eight-digit class in a wider window. The [two walks](ERDOS_404_DEPTH19_TRANSLATIONS.md)
localize three digits more tightly, to 42 translates preserving fifteen
digits. None of these guarantees puts a requested digit at a prescribed
29-digit label. The uniform base remains [eighteen](ERDOS_404_DEPTH18_UNIFORM.md).

## Growth under one use of a set

Write \(G=\mathbb Z/(pq)\), \(H=qG\) of order \(p\), and
\(\pi:G\to\mathbb Z/q\). For \(A\subseteq G\) write
\(a_x=|A\cap\pi^{-1}(x)|\). Let \(dV\) denote a sum of \(d\) copies
of a nonempty set \(V\), allowing repetition.

**Lemma (Fibre moments from a repeated sumset).**
Suppose \(d\ge1\) and some fibre of \(dV\) contains \(K\) points.
Write \(b_x\) for the fibre sizes of \(A+V\). For every real \(s\ge0\),
\[
 \sum_x b_x^{1+s}\ \ge\
 \sum_{x:a_x>0} a_x^{1+s}\max(1,K/a_x)^{1/d}.                 \tag{1}
\]

We use the minimal-growth argument of
[Petridis, Proposition 2.1 and Theorem 3.1](https://arxiv.org/pdf/1101.3507v3).
The usual assertion for a single minimizing subset does not by itself
sum the contributions of fibres of different sizes. We give the
relative argument and the weighting here.

First take \(s=0\). Partition \(A\) in stages. Given the prefix
\(P\) already taken, choose a nonempty \(X\subseteq A\setminus P\)
minimizing
\[
          \alpha=\frac{|(X+V)\setminus(P+V)|}{|X|}.
\]
Adjoin \(X\) to \(P\) and repeat. The successive ratios \(\alpha_i\)
are nondecreasing, since adjoining two consecutive pieces at once
would give their size-weighted mean. The first is at least one.
For any finite \(C\),
\[
 |(X+C+V)\setminus(P+C+V)|\le
          \alpha |(X+C)\setminus(P+C)|.
\]
Indeed order \(C\), and for each \(c\) take the set \(Y_c\) of \(x\in X\)
for which \(x+c\) is outside \(P+C\) and all earlier \(X+c'\).
The new contribution of \(X+c+V\) avoids both \(P+c+V\) and
\((X\setminus Y_c)+c+V\). Its size is at most
\(\alpha|X|-\alpha|X\setminus Y_c|\) by minimality, also when the
complement is empty. Sum over \(c\). Iterating with \(C=(j-1)V\)
gives an upper bound \(\alpha^d|X|\) for the new contribution to
the sum with \(dV\).

Set \(w(y)=\max(1,K/a_{\pi(y)})^{1/d}\) on \(A\). For every prefix
\(P_i=X_1\cup\cdots\cup X_i\),
\[
 \sum_{y\in P_i} w(y)^d\ \le\ |P_i+dV|\
 \le\ \sum_{j\le i}\alpha_j^d|X_j|.
\]
For the lower bound add just the specified \(K\) points. Different
input fibres stay disjoint, and a fibre of size \(u>0\) gives at
least \(\max(u,K)\) points, at least \(u\max(1,K/a_x)\).
Concavity gives
\[
 w(y)-\alpha_i\le
 (w(y)^d-\alpha_i^d)/(d\alpha_i^{d-1})\qquad (y\in X_i).
\]
The right sides sum to at most zero by the prefix inequalities and
summation by parts, since the positive multipliers are nonincreasing.
Thus \(\sum_{y\in A}w(y)\le\sum_i\alpha_i |X_i|=|A+V|\).

For \(s>0\), apply this result separately to the union of input
fibres of size at least \(t\), for \(1\le t\le p\). Its sum with
\(V\) lies in output fibres of size at least \(t\), since a translate
of the entire input fibre occurs there. Multiply by
\(t^s-(t-1)^s\) and sum. This proves (1).

## Several disjoint groups and a prescribed target

**Proposition (Singleton counts, moments and a target test).**
Let \(T\) cover modulo \(q\), and let \(V_1,\ldots,V_m\) be independent
additional supports, \(m\ge1\). This means the sum of any one choice
from each set and one from \(T\) is legal. Suppose \(d_i V_i\) has
a fibre of size at least \(K_i\). Put
\[
     L=\prod_i K_i^{1/d_i},\qquad
     \rho=1+\sum_{i=2}^m 1/d_i.
\]
Use any ordering, in particular a smallest \(d_i\) first. If \(n_x\)
counts the final digits of \(T+\sum_i V_i\) above \(x\), then
\[
 \frac{|\{x:n_x=1\}|}{q}\le L^{-1},\qquad
 \frac1q\sum_x n_x^\rho\ge L.                                   \tag{2}
\]
These estimates also hold within each fixed coset of a subgroup
of the label group containing all \(\pi V_i\), with the corresponding
denominator.

For the first inequality start at the last group. Lift each singleton
label to its unique output, forming \(E\). Then \(E-V_m\) consists
only of singleton outputs of the preceding sum. Indeed the preceding
support covers all labels, and for each \(v\in V_m\) every possible
predecessor at the required label would give an output over the
singleton. Thus subtraction forces that predecessor uniquely.
Apply (1) with \(A=E\), \(V=-V_m\), \(s=0\). Each occupied input
fibre has size one, so this step multiplies the required number of
singletons by at least \(K_m^{1/d_m}\). Continue back to \(T\),
which has at most \(q\) singletons.

For the moment, thin \(T\) to one witness per label. In (1) use
\(s=0\) for the first group and \(s=\sum_{j=2}^i1/d_j\) for group
\(i\ge2\). Dropping the maximum in favour of \(K_i/a_x\) recovers
the preceding exponent. This gives (2) by induction. Restricting
the starting transversal to a coset proves the local versions.
In particular for \(1\le k<p,\ t\ge\rho\),
\[
 \Pr(n_x>k)\ \ge\ (L-k^t)/(p^t-k^t).                              \tag{3}
\]

Here is how to apply the bounds to a **specified** target with label
\(b\). Let \(Z\) be any further disjoint support and \(z_y\) its
digit counts at the labels \(y\). If the target is missing, then
\(n_{b-y}+z_y\le p\) at every \(y\), by disjointness of two sets
of digits after reflection and translation. Using (2), necessarily
\[
 \frac{\#\{y:z_y\ge p-1\}}q\le 1/L,\qquad
 \frac1q\sum_y (p-z_y)^t\ge L \quad(t\ge\rho).                    \tag{4}
\]
The same comparison works on any family of labels \(y\) for which
the bounds hold on the reflected family \(b-y\). In particular a
palette with \(p-1\) shifts at one label combined with independent
earlier payments reaching **more** than a \(1/L\) fraction of
the labels suffices. For a fixed low payment the fraction is measured
inside the matching class, provided the local bounds hold there.
The payment can have arbitrary final digit. Equations (1)–(4)
require no distribution assumption, no boundary average and no
repeated physical mask. They do require disjointness from the supports
used in computing \(L\).

## The factorial calculation

**Theorem (Multiplicity of matched final digits at depth nineteen).**
Let \(p=257\), \(N>0\), \(p^{19}\mid N\). For a window of \(J\)
layers use \((N-Jp)!\) units and count distinct lifts from precision
\(J+17\) to precision \(J+18\). The following are lower bounds,
strict in both fraction columns. Each applies within **every** fixed
class at the indicated precision, separately at every such boundary.

| Layers \(J\) | Fixed low digits | Fraction with at least two | Higher threshold | Fraction reaching threshold |
|---:|---:|---:|---:|---:|
| 12 | 2 | \(381/481\) | 4 | \(1/1400\) |
| 20 | 8 | \(71/72\) | 11 | \(1/2500\) |

Layer \(j\) consists of the \(p\) consecutive indices starting at
\(N-jp\). Since \(20p<p^2\), the valuations of the layer starts in
these units are \(J-j\). The [depth-eighteen transversal](ERDOS_404_DEPTH18_UNIFORM.md#disjoint-payments)
pays the last twelve layers through local precision 29 with the
496 nonanchors in layers 9 and 10 zero. For \(J=20\) first pay the
eight low digits with the nine ordinary anchors in each of layers
13 through 20. The twelve-layer transversal now contributes at
valuation eight and completes precision 37. These choices give \(T\).

Use the following two disjoint lists of offsets, whose subset sums
of \(i!\) cover modulo \(p\) separately. Each layer starts at a
multiple of \(p\), so the test uses the correct local units.
The first list is the ordinary anchor set.
\[
 \{4,9,43,115,143,165,199,211,234\},\qquad
 \{45,59,71,73,122,130,160,171,181,201\}.
\]
In each of layers 9 and 10 omit the first list, order the remaining
offsets increasingly and deal cyclically into three groups. In each
of layers 13 through 20 omit both lists and deal into two groups.
Take \(V_i\) to be the binary sums of each group. The second list
in the eight extra layers is left unused for now.

In local units at layer \(j\), a signed vector \(c\) on a group
defines
\[
 P_c(X)=\sum_i c_i\prod_{a=1}^i (X-jp+a).
\]
The [literal vectors](erdos404_depth19_virtual.txt) in a group have
\(|c_i|\le R\) and distinct unsigned directions \(v\) satisfying
\[
 P_c(0)\equiv v p^{j+17}\pmod {p^{j+18}},\qquad
 P_c'(0)\equiv0\pmod {p^{j-1}} .
\]
Thus the same congruence for the value holds at \(N\), since
\(19+j-1=j+18\le38\). In the full units the exponent increases by
\(J-j\) and the digits are multiplied by a common unit **within
that group**. This includes all higher valuations of \(N\).

Include the negatives and zero. Add \(R\) to each coefficient of
each vector, giving the same translation to all values. Every
resulting vector belongs to \(2R V_i\), by distributing its
coefficients over \(2R\) binary masks. We get \(K_i\) digit values
in one fibre at cost \(d_i=2R\). This use of coefficients greater
than one is confined to the hypothesis of (1).

| Layer | Pairs \((K_i,d_i)\) in offset order |
|---:|---|
| 9 | (157,18), (169,18), (155,18) |
| 10 | (127,20), (225,22), (185,22) |
| 13 | (159,22), (145,22) |
| 14 | (149,24), (155,24) |
| 15 | (149,26), (141,26) |
| 16 | (171,30), (133,28) |
| 17 | (113,30), (139,32) |
| 18 | (129,34), (195,36) |
| 19 | (179,40), (151,38) |
| 20 | (113,40), (161,42) |

For twelve layers these six groups have \(L>481/100\) and
\(\rho\le63/50\). All shifts preserve two digits. Apply (2) and
(3) with \(k=3\). For twenty layers the 22 groups have \(L>72\)
and \(\rho\le9/5\). First apply (2) and (3) globally with \(k=10\).
For each statistic separately, choose an eight-digit class at least
as good as the global bound. The spare second lists give a payment
for the difference to any desired eight-digit class. Fix one such
payment and translate **all** the witnesses of the chosen class
by this same actual sum. This bijects the labels and preserves
the number of different digits witnessed at each label. Consequently
both fraction bounds hold in every class after allowing the spare
lists. The two statistics need not use the same witnesses.

### Scope for the induction

For example, after prescribing the first eight digits in the
twenty-layer calculation, a disjoint payment reaching more than
\(1/72\) of the remaining label group together with a disjoint
palette of 256 different digits would suffice by (4). The remaining label group
still has order \(257^{29}\). No such payment and palette are
asserted. Also, for larger \(r\) a group in layer \(j<p\) would
need the constant congruence at precision \(j+r-1\), with direction
at position \(j+r-2\). The fixed vectors do not have this property
uniformly as \(r\) grows. If \(j>r+1\) one must also account for
higher Taylor terms. For longer windows all valuation offsets must
be recomputed. The general growth estimate applies unchanged if
these arithmetic and site conditions can be met.

## Why the exact later digits matter

**Proposition (Singleton obstruction preserving nineteen digits).**
In either allocation above take any \(r\ge19\) and any \(N\) divisible
by \(p^r\). Set \(q=p^{J+r-2}\). Replace the auxiliary weights on
the indicated groups, including the spare second lists when present,
by weights agreeing with the actual normalized factorials modulo
\(p^{19}\). There is such a replacement for which **every**
\(d_i V_i\) has all \(p\) digits above one label, with the same
\(d_i\) as in the table, but an arbitrary specified label can still
have just one lift for a suitable coarse transversal \(T\).

This is a counterexample to using just the repeated-fibre guarantees,
the first nineteen digits of these sites, and the coarse-cover
property. It does not preserve the literal high congruences of the
vectors in the factorial calculation, or require \(T\) to be the
actual predecessor.

To construct the weights, let \(a_s\) be the least residue modulo
\(p^{19}\) of each actual weight in the full window units. These
are determined by specializing \(N\) to zero. There are at most
2,480 auxiliary sites including the spare lists. Put \(B=2480p^{19}\).
In each group pair its first six sites in order. Number the pairs
globally by \(l=0,\ldots,3m-1\), where \(m=6\) or \(22\), and
within each group by \(k=0,1,2\). On that pair replace \(a_s,a_t\)
by
\[
             a_s+B4^l,\qquad a_t-2B4^l+q9^k .
\]
Keep \(a_s\) alone elsewhere. All terms added are divisible by
\(p^{19}\).

The [second input](erdos404_depth19_tagged.txt) certifies, within
each group, signed words \(c\) with \(|c_s|\le d_i/2\) satisfying
\[
 \sum_s a_s c_s=0\quad\text{over the integers},\qquad
 c_s=2c_t\quad\text{on each pair},\qquad
 \sum_{k=0}^2 9^k c_{t_k}\bmod p\quad\text{running over }\mathbb F_p .
\]
Thus all the added base-four terms cancel and all multiples of \(q\)
occur. Translating coefficients as before gives the required full
fibre in \(d_i V_i\).

In contrast, a difference of **binary** sums on all these sites
that vanishes modulo \(q\) must vanish modulo \(pq\). Remove its
terms in \(q\). What remains has absolute value less than
\[
  B+3B\sum_{l=0}^{3m-1}4^l=B4^{3m}<p^{J+17}\le q,
\]
so it is zero as an integer. The contribution from the \(a_s\)
has absolute value less than \(B\), hence vanishes separately.
Each coefficient of \(4^l\) is between \(-3\) and \(3\).
Successive reduction modulo four makes each zero. The map
\((x,y)\mapsto x-2y\) on two bits is injective, so the two
binary masks agree on every pair. In particular all their terms
in \(q\) agree too.

Denote the combined auxiliary support by \(V\). For any chosen \(b\)
and a lift \(\xi\), assign the predecessor at \(b-\pi(v)\) the
value \(\xi-v\) for each \(v\in V\). The difference property makes
this consistent. Fill all unused predecessor labels arbitrarily.
The support \(T+V\) now has only \(\xi\) above \(b\). Even retaining
the spare payments cannot force a second digit by these data alone.

More generally, for a fixed \(V\), coverage of **every** target for
**every** transversal \(T\) is equivalent to \(V\) having a complete
fibre. A complete fibre works after any translation by the required
predecessor. Conversely, if each fibre has a hole, fix a target
and choose the predecessor at each requested label to translate
that hole onto the target. Thus any argument that stops at the
coarse-cover property must solve an entire fibre problem on the
auxiliary sites. Exploiting the actual predecessor requires a
restriction on how those translations can vary together.

### Exact replay

Run from the repository root with Python 3.12.

~~~bash
python3 research/factorial/verify_erdos404_depth19_virtual.py
~~~

Each group header gives layer, zero-based group, radius and vector
count. For each vector the decimal direction is followed by one
hexadecimal byte per group offset, encoding \(c_i+R\). The
[checker](verify_erdos404_depth19_virtual.py) checks the anchors,
partitions, modular products and derivatives, and compares rational
enclosures for all powers by integer arithmetic. The vectors were
found by lattice reduction on the constant and linear congruences,
retaining small coordinate bounds. Verification needs only the
literal vectors and the inherited eighteen-digit result.

In the second input each header gives \(J,j\), group, radius and
seed count. Each seed has the same byte encoding with no leading
direction. The checker recomputes the \(a_s\) in the full window
units. It checks the integer and pair equalities of every seed,
then starts at zero and takes up to four rounds of adding one seed
and adjoining negatives, retaining a bounded word per digit. The
equalities are linear and survive these operations. The two
allocations are checked separately.
