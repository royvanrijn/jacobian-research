# Nonlinear codes from every eligible prime

A single moving prime gives a word without a rejection step. The construction
uses the second normalized coefficient bit of the conductor-431 curve. The
word is an evaluation of a trilinear form with a linear factor. The code contains
**all** such forms. The zero form is unusually frequent, but
its excess mass tends to zero as the core dimension grows.

For example, there are binary codes of rate tending to \(1/4\) and relative
distance at least \(1/10\), with full linear span and trivial translation
kernel. Every eligible prime gives a word directly. The limiting prime law
has total variation distance \((1+o(1))2^{-m}\) from uniform on the code,
where the length is of order \(m^2\). Both the fixed pool size and the
factor count per index are \(O(m)\). We first take natural densities for
each fixed design, then let \(m\) grow. For simultaneous prime heights see
[the finite E3 laws with fixed or adaptive supports](COMPLETE_PAIRING_HEIGHTS.md#single-coefficient-readings).

## The joint law and synchronization

Use [Universal Binary Codes in One Modular Form](../../unpublished/universal-binary-codes/main.tex),
§§2, 5, 6, 8 and Appendix A, including its ordinary comparison and review
limits. The curve is
\[
 E_0:\quad y^2+xy+y=x^3-x^2-9x-8.
\]
Write \(c(n)\) for the integral coefficients in the Gross lattice sum
labelled `eq:form` in the source. Let \(\mathcal P_i\)
be the primes \(p\equiv i\bmod4\) with \((p/431)=-1\). Take
\(q\in\mathcal P_3\) and fixed primes in \(\mathcal P_1\).
All spaces and forms are over \(\mathbb F_2\). For \(m\ge3\), put
\(X=\mathbb F_2^m\) and write \(\mathcal G_m\) for its three-dimensional
subspaces. The wedge \([K]\) of a basis of \(K\in\mathcal G_m\) is
independent of the basis.

**Theorem E1 (One pairing for all three-spaces).**
One can fix a pool and a subset \(S_K\) per \(K\in\mathcal G_m\) so that,
simultaneously for **every** \(q\),
\[
 d_K(q)=2^{-m}c\left(q\prod_{p\in S_K}p\right)\bmod 2
       =T_q([K]),\qquad T_q=z\wedge\widetilde B.
 \tag{1}
\]
Each index has \(2m-2\) distinct prime factors. The preceding bit vanishes
identically. The adjacency row \(z\) on the core is uniform on \(X^*\) in relative
natural density. Given \(z\), the first Cassels–Tate pairing \(B\) restricted
to \(H_z=\ker z\) is uniform on \(\bigwedge^2 H_z^*\). Thus each possible
pair \((z,B)\) has mass
\[
                  2^{-m-\binom{\dim H_z}{2}} .
\]
In (1) use **any** extension of this \(B\) to \(X\). Equivalently in
distribution one can generate \(T\) using independent uniform \(z\) and
\(\widetilde B\in\bigwedge^2X^*\). All laws persist in compatible fixed
reduced progressions.

**Proof.** By the arithmetic graph theorem choose \(m\) pairwise
nonadjacent primes as the basis of \(X\). Use Lemma 8.3 of the manuscript
to adjoin a list of helpers with prescribed rows in \(X^*\), preserving
the core pairing. For \(K\) use the whole core and \(m-3\) helpers whose
rows form a basis of \(K^\perp\). If the helper matrix has these rows,
the transpose is injective, so the kernel of the old adjacency matrix
has zero helper coordinates and equals \(K\). In particular
\(|S_K|=2m-3\).

All nonzero rows suffice. In fact \(44m\) helpers suffice for all \(K\)
together. For \(m>3\), sample that many independent uniform rows, allowing
repetitions. For any \(K\) and any hyperplane of \(K^\perp\) a row lies
in \(K^\perp\) outside that hyperplane with probability \(1/16\). There
are fewer than \(2^{4m}\) tests, and \(2^{4m}(15/16)^{44m}<1\).
At \(m=3\) use no helpers. Fix the list before choosing the moving prime.

For \(z|_K\ne0\) the bordered kernel is the plane \(K\cap H_z\) with
zero moving coordinate. For \(z|_K=0\) the nullity is four. The length
formula of §6 and the radical test of §8.1 make the bit zero in the latter
case and the pairing on a basis of the plane in the former. Indeed
\(2v_2(c)=2m-2+\ell\operatorname{Sel}_{2^\infty}\) and length two on
a surviving plane is equivalent to nonsingularity of its first pairing.
This covers vanishing coefficients as well. The preservation lemma gives
the same restriction as the twist on the core and \(q\) alone. Taking a
basis of that plane and a third vector of \(K\) detected by \(z\) gives
(1). For \(z=0\) the exterior product is zero. Otherwise the ambiguity in
the extension is exactly \(z\wedge X^*\), killed by wedging again.

Use the graph theorem for the row and Lemma 8.2 for the single old space
\(X\) to get the conditional pairing law. The translates in that lemma
fill the whole space of forms on \(H_z\). Average over any needed residue
refinements. Restriction of uniform ambient forms is uniform by surjectivity.
Independence in the ambient model describes the law of the observables.
There is no assertion of a canonical independent ambient arithmetic pairing.

**Both residue classes.** If eligibility includes all new odd primes
with \((q/431)=-1\) outside the fixed pool, one can also use the manuscript's
index convention \(n_U\) of §2. Multiply the index in (1) by 3 when
\(q\equiv1\bmod4\), leaving the denominator unchanged. This costs one
extra factor on that class. Here are the details that extend the comparison.
Require every helper to be \(1\bmod3\) as well, possible by the same
progression law. For \(q\in\mathcal P_1\) use the core-and-\(q\) twist
with additional character of \(-3\). Section 6 gives the same graph and
length identity, since at 3 the local cohomology is zero. For the row
comparison of §8.2 keep this character fixed on both sides and refine
the moving progression modulo 3. The comparing character of \(qq_0\)
splits at 3, and the proof elsewhere is unchanged (the extra unit
does not change the transverse line at any switched prime). In the
helper insertion of §8.3 the comparing character splits at 3 by construction,
the two inputs vanish at the helper and at \(q\), and at 431 the extra
unit becomes a square over the same unramified quadratic extension.
All other split and good unramified places work as before. Thus the
original prescription of each helper still preserves the new core pairing.
The two classes give identical laws, so their union does too.
The fixed-multiplier version (1) uses all of \(\mathcal P_3\) with no
exception or case distinction.

### Why independent triples alone can fail

**Proposition E2 (A failed synchronization).**
Take the ordered edgeless core \((101,181,257,281)\) and \(q=7\).
For each \(i\) use just the other three core vertices for the old set.
The following are exact coefficients, in lexicographic pair order and
then in vertex order.

| Index | Coefficients |
|---|---|
| \(3p_i p_j,\ i<j\) | \(-24,0,8,8,0,-4\) |
| \(p_i q\) | \(8,-6,-2,2\) |
| \(q\prod_{j\ne i}p_j\) | \(16,0,32,8\) |

All five primes meet the specified residue tests. The first line divided
by two proves edgelessness modulo two. The next two lines divided by two
and eight give \(z=(0,1,1,1)\) and \(d=(0,0,0,1)\) modulo two. In dimension
four a candidate \(T\) with these four complementary entries would have
\(z\wedge T\) equal to the volume form, since \(\sum z_i d_i=1\).
This rules out **every** common extension for that row. The individual
kernels have the correct dimension. Their pairings on different twists
need not agree. The finite computation is specified below.

## Fibres and exact weights

Put \(h=m-1,\ D=\binom h2,\ M=2^m,\ Q=M2^D\).
Use the Gaussian binomial over \(\mathbb F_2\), denoted by \({v\brack j}_2\).
Let
\[
 N=|\mathcal G_m|={m\brack3}_2
   =\frac{(M-1)(M-2)(M-4)}{168},\qquad
 L_a=a\wedge\bigwedge^2X^*,\qquad
 \mathcal T_m=\bigcup_{a\ne0} L_a.
\]
Each \(L_a\) has dimension \(D\) for \(a\ne0\). The complete code evaluates
\(\mathcal T_m\) on \(\mathcal G_m\). The coordinate triples already recover
every entry, so the evaluation is injective. For a shorter fixed list
\(\mathcal K\) write \(P\) for evaluation on that list and \(C=P\mathcal T_m\).

**Theorem E3 (Support and prime law).**
The complete code has
\[
                 S=1+(M-1)(2^D-1)-6N
\]
words. Its weight table follows. The last column is the probability of
**each** word multiplied by \(Q\). Write \(A_v(r)\) for the number of
alternating forms of rank \(r\) on a \(v\)-space.

| Type | Weight | Words | Mass in units of \(1/Q\) |
|---|---:|---:|---:|
| Zero | \(0\) | \(1\) | \(2^D+M-1\) |
| Decomposable | \(W(2)\) | \(N\) | \(7\) |
| Remaining even ranks \(4\le r\le h\) | \(W(r)\) | \((M-1)A_h(r)\) | \(1\) |

Here rank refers to the two-form on the kernel of a nonzero factor. The formulas are
\[
 W(r)=\frac{2^{3m-7}}3(1-2^{-r}),\qquad
 A_v(r)={v\brack r}_2\prod_{i=1}^{r/2}(2^{2i-1}-1)2^{2i-2}
 \quad(r\ \text{even}).
 \tag{2}
\]
The complete minimum distance is \(2^{3(m-3)}\). The code is linear
through \(m=5\) and nonlinear thereafter. Its linear span is the entire
binary Grassmann code \(C(3,m)\).

**Proof.** A nonzero \(a\) divides \(T\) precisely when \(a\wedge T=0\),
by expanding in a basis starting with \(a\). Two independent divisors
force \(T=a\wedge b\wedge u\). A nonzero such form has exactly the seven
nonzero divisors in their span. Its kernel two-form has rank two for any
divisor, and conversely every rank-two two-form is decomposable by splitting
off a hyperbolic plane. All other nonzero tensors have a unique divisor.
For each nonzero row the two-form on its kernel determines the tensor
bijectively in \(L_a\). The zero row contributes its entire mass to zero.
This proves the table of masses and the support size. For uniform ambient
pairs \((z,\widetilde B)\) multiply the last column by \(2^{m-1}\) to
get actual fibre counts, including at zero. For the unweighted count
of intrinsic pairs \((z,B)\) only the zero entry of the table changes, to
\(2^{\binom m2}+M-1\). Such pairs are not equiprobable across row types.

To count rank \(r\), choose the radical and a nonsingular form on the
quotient. In dimension \(r>0\) choose a nonzero first row in \(2^{r-1}-1\)
ways. Fix a partner and a complement to the first vector inside its
orthogonal hyperplane. The partner has \(2^{r-2}\) free entries there,
and the form on the complement must be nonsingular. This proves (2)
by induction. For the weight, a detected \(K\) is determined by its plane
in \(H_a\) and one of \(2^{m-3}\) cosets outside the hyperplane modulo that
plane. The number of planes pairing to one is
\((2^h-2^{h-r})2^{h-1}/6\) by counting ordered bases. This gives \(W(r)\).

Differences need not have a divisor. For **any** nonzero trilinear
alternating \(T\), take three independent random draws \(x,y,w\) uniform
on \(X\), allowing linear dependence. The first contraction is nonzero
with probability at least \(7/8\), since a triple giving one supplies
three independent contractions. A nonzero contraction has rank at least
two, so the second leaves a nonzero linear functional with probability at
least \(3/4\), then the last succeeds with probability \(1/2\).
Thus the weight is at least \((21/64)2^{3m}/168=W(2)\), attained against
zero. This is the Grassmann minimum in this case. Coordinate monomials
span all trilinear forms. At \(m=3,4,5\) the size \(S\) equals
\(2^{\binom m3}\). From six on, \(e_{123}+e_{456}\) in dual basis notation
has no divisor, since its two products with any linear form have disjoint
monomial supports and their individual annihilators intersect trivially.

### How close to uniform

For the complete code or **any injective** list, the exact total variation
distance to support-uniform is
\[
 \frac12\left(
 \left|\frac{2^D+M-1}{Q}-\frac1S\right|
 +N\left|\frac7Q-\frac1S\right|
 +(S-1-N)\left|\frac1Q-\frac1S\right|\right)
   \sim 2^{-m}.
 \tag{3}
\]
Indeed \(1-S/Q=2^{-m}+(M-2+6N)/Q\), with the latter term
\(o(2^{-m})\). Eventually only the unique-factor words are deficient, and
their fraction tends to one. Each coordinate has prime frequency \(7/16\)
by detection and a fair pairing bit. For large \(m\) its frequency under
support-uniform also tends to \(7/16\), consistent with nonlinearity.
Pointwise relative uniformity fails sharply at zero. Any linear target
code with a nontrivial coordinate would have a fair bit there.

For any fixed list, even one with collisions, the exact probability at
\(y\in C\) is
\[
 \mu(y)=M^{-1}\left(\mathbf1_{y=0}
       +\sum_{a\ne0}\frac{\mathbf1_{y\in PL_a}}{|PL_a|}\right).
\]
In particular \(\mu(0)-1/|C|\ge 2^{-m}(1-1/|C|)\), so (3) is
asymptotically best to first order among growing supports with this
core dimension. Exact uniformity on any nontrivial support is impossible
here.

Every **injective** list for \(m\ge6\) has trivial translation kernel.
The sum of the sign \((-1)^{y_i}\) over distinct words is
\[
       Q/8-2^D-M+2-6N+12W(2).
\]
Indeed the prime sign sum in units of \(1/Q\) is \(Q/8\). Remove the
extra zero fibres and six extra copies of each decomposable tensor.
Exactly \(W(2)\) of the latter tensors have a one at the coordinate, by
the same count in the dual space. The expression is 4880 at six and
positive thereafter since \((2^{m-3}-1)2^D>M+6N\) for \(m\ge7\)
(use \(6N<M^3/28\) and compare successive growth). A translation
preserving the code cannot flip a coordinate with nonzero sign sum.

## Ordered distances, including differences without a factor

**Theorem E4 (Distance distribution).**
The following finite sums compute the full ordered distance enumerator
of the complete code using polynomially many integer operations in \(m\).
In particular, at \(m=6\) the length is 1395 and the 56080 words have
weight enumerator \(1+1395x^{512}+54684x^{640}\). The ordered counts are

| Distance | 0 | 512 | 640 | 688 | 704 | 720 |
|---|---:|---:|---:|---:|---:|---:|
| Pairs | 56080 | 16271280 | 307105344 | 1225635840 | 1259919360 | 335978496 |

**Two different rows.** For independent \(a,b\), split off the two dual
coordinates and let \(Y=\ker a\cap\ker b\), of dimension \(t=m-2\). The
sum \(L_a+L_b\) consists uniquely of the expressions
\[
        a\wedge F+b\wedge G+a\wedge b\wedge u
 \quad(F,G\in\bigwedge^2Y^*,\ u\in Y^*).
 \tag{4}
\]
Extend the data by the chosen splitting. Write \(r,s,l\) for the ranks
of \(F,G,F+G\), \(c\) for the codimension of their common radical, and
\(\epsilon=1\) if \(u\) annihilates this radical, 0 otherwise. Its weight is
\[
  V(r,s,l,c,\epsilon)=\frac{2^{3m}}{168}\frac7{128}
    (9-2^{-r}-2^{-s}-2^{-l}-6\epsilon 2^{-c}).
 \tag{5}
\]
Indeed, project three uniform draws to the two coordinates. Of the 64
possible matrices, one vanishes. Seven have image each given line and
42 have rank two. Conditional on the matrix, change the three columns
invertibly to put their projections in a fixed basis of the image
followed by zeros. The three \(Y\) parts are still independent uniform.
For a line the result is one of \(F,G,F+G\) on two uniform vectors,
of bias \(2^{-r},2^{-s},2^{-l}\) respectively, where bias means the
expected sign. At rank two the bit is
\(F(y,w)+G(x,w)+u(w)\). Averaging over \(x,y\) leaves only \(w\)
in the common radical, giving bias \(\epsilon 2^{-c}\).
The number of bases of a three-space is 168. This proves (5).

**Rank counts.** Let \(J_v(r,s,l)\) count ordered alternating pairs in
dimension \(v\) with the three stated ranks. Compute the character sum
\(K_v(r,j)\) of the rank-\(r\) forms against a fixed rank-\(j\) bivector.
The character at a form is the sign of its evaluation on that bivector.
All ranks in the sums are even and in range, with invalid entries zero.
Use
\[
 \begin{aligned}
 K_v(r,0)&=A_v(r),\\
 K_v(r,j)&=2^r K_{v-2}(r,j-2)-2^{r-2}K_{v-2}(r-2,j-2)\quad(j>0),\\
 J_v(r,s,l)&=2^{-\binom v2}\sum_j A_v(j)K_v(r,j)K_v(s,j)K_v(l,j).
 \end{aligned}
 \tag{6}
\]
For the recurrence split off a coordinate pair of the bivector. Border an
old form \(F_0\) of rank \(k\) by two columns and their mutual bit.
If either column is outside the image, the two choices of bit have equal
rank and opposite signs. Indeed add an old radical vector detected by
one column to the other new basis vector. Otherwise write the columns as
\(F_0 x,F_0 y\) with \(x,y\) in the quotient by the radical. Eliminating
the columns changes the mutual bit by \(F_0(x,y)\). The sign sum of this
correction over both columns is \(2^k\) by nondegeneracy on the quotient.
The remaining bit gives rank \(k\) or \(k+2\) with opposite signs.
For the last identity impose that the three forms sum to zero by character
orthogonality. Finally let \(J^0_v\) require trivial common radical.
For each rank triple use the triangular identity
\[
                J_v=\sum_{c=0}^v {v\brack c}_2 J^0_c
 \tag{7}
\]
by choosing the common radical and passing to its quotient.

**Assembly.** Count each nonzero endpoint through all its linear factors.
Give each representation of kernel rank \(r\) weight \(f_r\), where
\(f_0=0,\ f_2=1/7,\ f_r=1\) for \(r\ge4\). Then each nonzero endpoint
has total weight one. Start the polynomial with 1 for the zero pair and
twice the nonconstant part of the weight enumerator for pairs with one
zero. Add the following terms over all permitted indices.

* Equal rows contribute
\[
 (M-1)J_h(r,s,l)f_rf_s\,x^{W(l)} .
\]
* For distinct rows use a multiplier
\((M-1)(M-2){t\brack c}_2 J^0_c(r,s,l)\). With \(b_0=2^{t-c}-1\), put
\[
 A'_r=2^rf_r+(2^c-2^r)f_{r+2},\qquad B'_r=2^cf_{r+2},
 \quad U=A'_r A'_s+b_0 B'_r B'_s,\quad
 Z=(A'_r+b_0 B'_r)(A'_s+b_0 B'_s).
\]
Multiply by
\[
       U x^{V(r,s,l,c,1)}+(Z-U)x^{V(r,s,l,c,0)},
\]
omitting zero coefficients before evaluating exponents.

To verify this count, write the two endpoints as
\(a\wedge(F+b\wedge v)\) and \(b\wedge(G+a\wedge w)\).
Then \(u=v+w\). Bordering \(F\) by \(v\) preserves rank for
\(v\in\operatorname{im} F\) and raises it by two otherwise, by the
same radical argument. The annihilator of the common radical is the
\(c\)-space \(\operatorname{im}F+\operatorname{im}G\). For the first
endpoint the total representation weight in its zero coset is \(A'_r\)
and in each other coset \(B'_r\). Equal cosets of \(v,w\) give exactly
\(\epsilon=1\), proving the assembly. Denominators in the representation
weights clear after multiplying by 49.

For an arbitrary fixed injective list, one can also recover exact
enumerators without transitivity. For a function \(g\) on the projected
space, summation over distinct words is
\[
 g(0)+\sum_{a\ne0}\ \sum_{T\in L_a\setminus\{0\}}
          f_{r_a(T)}g(PT),
\]
where \(r_a\) is the corresponding kernel rank. Use \(g(y)=x^{|y|}\)
for weights or apply the identity twice to \(x^{|y+y'|}\) for distances.
The minimum distance is the minimum nonzero weight among the linear
images \(P(L_a+L_b)\). The latter statement also holds with collisions,
since these images exhaust all sums. The faster rank counts above use the
complete list.

**Example with 64 readings.** At \(m=6\), order the 1395 basis wedges as
unsigned integers with lexicographic triples in increasing bit positions
(123 in the low bit). Use just the positions \(89i\bmod1395\) for
\(0\le i<64\), counting from zero. These span the 20-dimensional
exterior cube, so all 56080 words survive. The minimum distance is 14
and 23328 ordered pairs attain it. The finite replay below checks the
minimum even on the ambient linear code and counts the pairs on the
nonlinear support by exact autocorrelation. E1 realizes this fixed
example with ten prime factors per index in the original prime classes.

## Positive rate without discarding words

The complete evaluation has rate tending to zero. Instead specify only
\(n\) three-spaces in advance and construct exactly their \(n\) readings
by E1. Every tensor remains represented. Randomness in the following
theorem is only a way to prove existence of a fixed design.

Write \(H(p)=-p\log_2 p-(1-p)\log_2(1-p)\), with \(0\log 0=0\).
For \(s>0\) let \(E_s(\delta)=s(1-H(\delta/s))\) for
\(0\le\delta<s/2\). Put
\[
 \alpha=63/64,\qquad \beta=7/8,\qquad \gamma=7/64,\qquad
 R_*(\delta)=\min\{E_\beta(\delta),\tfrac12 E_\alpha(\delta)\}.
 \tag{8}
\]

**Theorem E5 (Sharp threshold for independent uniform three-spaces).**
Suppose \(m\to\infty\), \(D/n\to R>0\) finite and \(0<\delta<21/64\).
Choose \(n\) independent uniform members of \(\mathcal G_m\).
The probability that **all distinct tensors** have projected distance
at least \(\delta n\) tends to one for \(R<R_*(\delta)\) and to zero
for \(R>R_*(\delta)\). No assertion at equality is needed. Below threshold
the code has rate tending to \(R\), full span with probability tending
to one, trivial translation kernel and law (3). The design can be fixed
with distinct coordinates. At \(\delta=1/10\) the two bounds in (8) are
about 0.42638 and 0.25889, respectively.

For **any** sequence of injective lists with \(m\to\infty\), the limiting
upper relative distance is at most \(21/64\). If the rate tends to \(R\)
and relative distance has lower limit at least \(\delta\), then
\(R\le63/128-\delta\). In particular the supremum of rates with some
positive relative distance in this injective model is \(63/128\).
The threshold (8) at a prescribed positive distance concerns random
lists. It does not assert optimality over deterministic designs.

### Conditional bits and the lower bound

Draw three uniform vectors of \(X\) independently at each coordinate.
The probability that any triple is dependent is at most \(7n/2^m\).
Conditioning on no such failure gives the stated model since the number
of bases is constant. We may thus prove high probability assertions in
the independent vector model. Collisions of three-spaces have probability
at most \(\binom n2/N\) after conditioning.

For every independent pair \(a,b\) expose the projected matrices of (5)
when analysing that pair. Call a sequence typical if the counts of each
of the three image lines, of rank two and of rank zero differ from their
means by at most \(n m^{-1/4}\). With probability tending to one every
pair has typical counts. Indeed a sum of independent indicators has
deviation probability at most \(2\exp(-2n m^{-1/2})\) at this scale,
beating \(2^{2m}\) pairs. For this estimate the log moment generating
function of a centred indicator has second derivative at most \(1/4\)
(the variance under tilting), so it is bounded by the squared argument
divided by eight. Apply the exponential moment bound in both directions.
When conditioning below we fix only the matrices for **one** pair at
a time and bound failure together with typicality for that pair.

Put \(k=\lceil 6\log_2 m\rceil\) and call a rank small if it is below
\(k\). There are \(2^{O(m\log m)}=2^{o(n)}\) small-rank matrices in
dimension at most \(m\), by factorization through a \(k\)-space.
Every difference lies in (4), allowing also a zero endpoint or equal
rows by adjoining any second independent row. Split the three ranks of
(4) into cases.

* With at least two small ranks there are \(2^{o(n)}\) differences
  including the choices of rows and \(u\). Any two of \(F,G,F+G\)
  determine the third. For each nonzero difference, before conditioning,
  the success probability is at least \(21/64\) by E3. The lower tail
  below \(\delta n\) is exponentially small by the same indicator bound.
* With exactly one small rank, ignore its image line along with the zero
  projection. There remain \((\beta+o(1))n\) positions. Each has bias
  at most \(2^{-k}\) since \(c\) is at least the largest rank. There
  are at most \(2^{D+o(n)}\) such differences.
* With no small rank, keep every nonzero projection. There are
  \((\alpha+o(1))n\) positions of bias at most \(2^{-k}\), and at most
  \(2^{2D+o(n)}\) differences.

In each of the last cases the retained bits are independent given the
matrices, and each binary string has probability within a factor
\(1+o(1)\) of fair, uniformly since \(n2^{-k}=o(1)\). For
\(L=(s+o(1))n\) fair bits the probability of weight below \(\delta n\)
is \(2^{-n E_s(\delta)+o(n)}\). Indeed for \(j=\lceil\delta n\rceil-1\)
the last binomial term dominates up to a polynomial factor, and
\(\binom Lj\) lies between \(2^{L H(j/L)}/(L+1)\) and \(2^{L H(j/L)}\)
by taking the modal term at parameter \(j/L\). Ignoring positions can
only decrease weight. The union bounds now give (8) from below.
Injectivity implies the rate since \(\log_2 S=D+m+o(1)\).

### Matching failure probabilities above threshold

For a fixed \(a\ne0\) expose its values on each triple. With probability
tending to one there are \((\beta+o(1))n\) nonzero projections. As in the
line calculation for (5), on those positions each tensor in \(L_a\) is
its kernel two-form evaluated on two independent uniform vectors of
\(H_a\). Count the tensors of kernel rank at least \(k\) with weight
below \(\delta n\). There are \(2^{D}(1-o(1))\) candidates, each with
probability \((1+o(1))p\) for the corresponding fair tail \(p\).
If the sum of two candidates also has rank at least \(k\), the three
sign expectations of the two bits and their sum are at most \(2^{-k}\)
in absolute value. By binary Fourier inversion the joint law at each
position has all entries \((1+O(2^{-k}))/4\). The joint tail is
\((1+o(1))p^2\). The exceptional ordered pairs number at most
\(2^{D+o(n)}\) and contribute at most \((1+o(1))p\) each. For
\(R>E_\beta(\delta)\) the second moment divided by the squared first
moment is \(1+o(1)\). Hence the probability of count zero tends to zero
by the variance inequality.

For the other bound fix one independent pair \(a,b\) and condition on
its typical matrices. Use (4) with \(u=0\) and all three ranks at least
\(k\). Write \(d=\binom{m-2}2=D-O(m)\). There are
\((1-o(1))2^{2d}\) candidates. Use the fair tail \(p\) now on the
\(L=(\alpha+o(1))n\) nonzero projections. The same marginal and joint
estimates hold if the sum has all three ranks large. Sums with at least
two small ranks cost at most \(2^{2d+o(n)}(1+o(1))p\) in the second
moment. This is negligible for \(2R>E_\alpha(\delta)\).

The remaining ordered pairs number at most \(2^{3d+o(n)}\). Only on one
image line, at \(J=(\gamma+o(1))n\) positions, can the sum have large
bias. Put \(v=\delta/\alpha,\ \lambda=v/(1-v)\) and \(b_1=1-2v\).
For bits \(U,V\), expand
\(\lambda^U=(1+\lambda)(1+b_1(-1)^U)/2\).
Both marginal biases are small. Off the exceptional line so is the bias
of the sum. On that line bound the latter by one. The joint lower tail
is therefore at most
\[
 (1+o(1))\lambda^{-2\delta n}
 \left(\frac{1+\lambda}{2}\right)^{2L}(1+b_1^2)^J
 = p^2\,2^{n\gamma\log_2(1+b_1^2)+o(n)}.
\]
The extra exponent is strictly below \(E_\alpha(\delta)/2\), since
\[
 \gamma\log_2(1+b_1^2)\le\gamma b_1^2/\ln 2
 <\alpha b_1^2/(4\ln 2)\le\tfrac12 E_\alpha(\delta).
\]
The last step follows by integrating the second derivative of
\(1-H(v)\), at least \(4/\ln 2\), from its minimum at \(1/2\).
Thus these pairs too contribute \(o(1)\) after normalization when
\(R>E_\alpha(\delta)/2\). The variance argument applies uniformly
over the typical projections. A nonzero short sum always witnesses a
failed pair of distinct input tensors, including when its evaluation
vanishes. This proves the upper half of the threshold.

### Full span and deterministic obstructions

Since the tensors span \(\bigwedge^3 X^*\), full span after evaluation
is equivalent to independence of the \(n\) sampled basis wedges. In the
independent vector model let \(b(T)\) be the bias of \(T(x,y,w)\)
for a trilinear alternating form \(T\) held fixed.
Averaging first in \(y,w\) gives
\(b(T)=\mathbb E_x 2^{-\operatorname{rank}(\iota_x T)}\in[0,1]\).
The expected number of nonempty zero subsums of sampled wedges is
\[
             \mathbb E_T\big[(1+b(T))^n-1\big]
\]
by character orthogonality and independence, with \(T\) uniform on the
**whole** exterior cube. The contribution for \(b(T)\le m^{-4}\) is
\(o(1)\). Otherwise at least a fraction \(m^{-4}/2\) of the contractions
have rank below \(k\) for large \(m\). Their indexing vectors span a
space of codimension at most \(4\log_2 m+1\). Choose a basis starting
with independent such vectors. There are at most \(2^{m^2}\) basis
choices. Specify each of their small-rank contractions in \(O(m\log m)\)
bits and the remaining \(O(\log m)\) contractions in \(O(m^2)\) bits
each. This determines \(T\), so the remaining contribution is at most
\(2^{n+O(m^2\log m)-\binom m3}=o(1)\). Thus full span holds with high
probability. Together with (3), the translation result and the size
strictly below \(2^n\), this proves all the claimed properties.

For an arbitrary injective design, average the projected weight over
nonzero decomposable forms. Every coordinate sees \(W(2)\) ones among
\(N\) such forms. Hence the relative minimum is at most
\(W(2)/N\to21/64\). Next, injection on the union implies linear
injection on every \(L_a+L_b\), since a kernel element there would
identify two endpoints. This linear code has dimension
\(2D-(m-2)=(m-2)^2\) by (4), and every nonzero word is a difference.
For a uniform ordered independent pair \(a,b\), a fixed three-space
is killed by both with probability
\[
            \frac{(2^{m-3}-1)(2^{m-3}-2)}{(M-1)(M-2)}
                    =1/64+o(1).
\]
Choose a pair for which deleting these zero positions leaves length
\(L\le(\alpha+o(1))n\). If its dimension is \(d_0=(m-2)^2\), impose
zero on \(d_0-\lfloor\sqrt{d_0}\rfloor\) independent coordinates and
remove them. The remaining dimension tends to infinity. The mean weight
over nonzero words of a binary linear code of growing dimension is at
most \((1/2+o(1))\) times its length, by averaging each coordinate.
The minimum of the original differences is therefore at most
\((L-d_0)/2+o(n)\). Now \(\log_2 S=d_0/2+O(m)\) and \(n\ge d_0\). This yields the
claimed rate bound, and (8) tends to \(63/128\) as \(\delta\downarrow0\).

## Comparisons and scope

* [Morgan and Smith, §8.2](https://arxiv.org/pdf/2206.13403#page=35),
  (8.2)–(8.4), identify the sum on common Selmer classes with the induced
  module pairing. [Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
  assumes no fixed vectors at the new ramification. The transpositions
  here have a fixed line. The proof of the manuscript's Lemmas 8.2–8.3
  instead uses local vanishing on the surviving inputs. Its §8.4
  specializes to three-spaces through one fixed plane, giving a
  zero-inflated linear code. E1 allows the plane to vary. The comparison
  at 431 and the ordinary length formula retain their internal status.
* [Ghorpade, Patil and Pillai, Proposition 17 and Corollary 18](https://arxiv.org/pdf/0710.5161#page=11)
  give Nogin's Grassmann minimum and its decomposable locus. [Kaipa and
  Pillai, Theorems II.6–II.7](https://arxiv.org/pdf/1203.0290#page=5)
  give the rank formula for two-forms and the contraction method for
  nondegenerate three-forms, with reduction by Proposition II.3.
  Their Theorem IV.4 concerns the whole linear code in dimension seven.
  Here the support is the union of the \(L_a\) in every dimension.
  The counts must remove multiple representations, and distances also
  involve sums outside this union. E3–E4 derive the required counts directly.
* [Guruswami and Mosheiff, Theorem 1](https://arxiv.org/pdf/2109.11725#page=8)
  compares local properties of random puncturings of a sufficiently
  low-bias linear code with those of random linear codes. The span here
  contains words of limiting bias \(11/32\), and the word set is nonlinear.
  The threshold proof conditions on the one- and two-row projections
  and treats small-rank exceptions separately.

These are comparisons, with no priority claim. E5 gives existence without
a fast design or decoding algorithm. The optimal deterministic tradeoff
at fixed positive distance and a simultaneous density estimate with
growing dimension are not determined here.

## Exact replay

Run from the root with Python 3.12.3, then SageMath 10.9 and g++ 13.3.0
(C++17, `-O3`).

```sh
python3 research/combinatorics/replay/exterior_codes.py
sage -python research/combinatorics/replay/exterior_codes.py --arithmetic
```

The [checker](replay/exterior_codes.py) first derives the ordered spectra
from (2), (5)–(7). Passing an integer \(m\ge3\) prints these two exact
enumerators at that dimension. The default control separately enumerates
all three-spaces for \(3\le m\le6\) by triples, with a unique nonzero
binary basis wedge per space. It constructs helper equations for each
one, enumerates the corresponding old kernel, and checks (1) on every
nonzero row and ambient basis two-form against the actual plane computed
in the binary model. Linearity covers all extensions. It enumerates each
row image, counts fibres including the zero row with its correct mass,
and compares all weights and ordered distances by Walsh autocorrelation
on the entire exterior cube. The support sizes are \(2,16,1024,56080\).
The six-dimensional test excludes the sum of disjoint basis triples and
uses the same difference multiplicities on the 64 specified positions.

The arithmetic command checks the prime conditions of E2 and regenerates
the 14 coefficients using the existing [count routine](replay/check_pfaffian_coefficients.py),
[Brandt line](../../unpublished/universal-binary-codes/verify.py)
and [integer lattice counter](../arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp).
For each ternary lattice use the completed first square, take one of the
two nonzero root classes modulo 431 to divide out by sign, and solve
the residual binary quadratic equation with its linear congruence.
All indices are below the counter's \(10^{12}\) limit. This tests the
failure on the unmodified triples. The simultaneous choice of preserving
helpers is proved by the arithmetic argument in E1. Neither the finite
enumeration nor this counterexample proves a density theorem.
