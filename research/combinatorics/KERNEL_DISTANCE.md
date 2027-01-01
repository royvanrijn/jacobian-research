# Translation kernels and distance in four-prime codes

A single quadratic form can see all message directions while contributing
only one bit of variation to each difference. This gives the full binary
Gilbert–Varshamov rate with **one extra parity test on auxiliary minors**.
That test is quadratic in the cross entries. With the original affine
restriction alone, a matching gives a different rate. We determine its
exact threshold for random linear parts among all graphs without isolated
vertices.

Work over \(\mathbb F_2\). Fix \(0<\delta<1/2\), put
\(g=1-H_2(\delta)\), \(k=\lfloor Rn\rfloor\), \(m=n-k\) and
\(d=\lceil\delta n\rceil\). All logarithms are binary. Use the
[mixed prime classes](FIVE_FACTOR_CODES.md#direct-construction).
Both constructions below have the following properties for all sufficiently
large \(n\) in their respective rate ranges.

* The code is systematic, has \(2^k\) words, minimum distance at least
  \(d\), full affine span and translation kernel \(\{0\}\).
* Each output reads \(c(p_i p_h q_j q_l)/4\bmod 2\) at a distinct
  squarefree four-prime index. The pool size is \(2\sqrt n+O(1)\).
  At fixed length the conditional law is uniform. The total selection
  density is \(2^{-(n-k+O(\sqrt n))}\).
* For the specified quadratic parts, a proportion \(1-o(1)\) of all linear
  parts work. Thus at least \((1-o(1))2^{km}/(2^n n!)\) isometry classes
  occur, since the systematic positions identify the linear part and
  the binary Hamming isometry group has order \(2^n n!\).

These are existence results. Exhaustive search over binary matrices
suffices, with no speed or prime height estimate.

## Periods and polar forms

Write \(C=\{(x,xB+Q(x))\}\), with \(Q(0)=0\) quadratic and
\(B\) a binary \(k\)-by-\(m\) matrix. Its translation kernel consists of
the vectors \(v\) with \(C+v=C\). Since zero belongs to the code, each
such vector is a word, and its first part \(u\) forces the input change
\(x\mapsto x+u\). The exact condition is
\[
       P_u(x)=Q(x+u)+Q(x)+Q(u)=0\quad\text{for all }x.
\]
The projection onto \(u\) is a linear isomorphism of the kernel onto
this common radical. Full span means the quadratic parts of the \(m\)
coordinates are linearly independent modulo linear forms, by independence
of squarefree monomials.

For \(Q_G\) with one product \(x_i x_j\) per edge of a simple graph,
the polar coordinate is \(u_i x_j+u_j x_i\). Both endpoints must have
shift zero. Thus the kernel dimension is exactly \(k-s\) for \(s\)
nonisolated vertices. In particular the
[small graph used for full span](FIVE_FACTOR_CODES.md#direct-construction)
leaves \(k-O(\sqrt n)\) independent periods.

Two comparisons explain the choice of construction.
[Borges and Fernández, Theorem 1 and Corollary 2](https://arxiv.org/pdf/0707.3878)
give the sum of the two kernel dimensions for the Plotkin construction
on equal-length binary codes containing zero. Both constituents would
already need trivial kernels. For the Gray image of an additive subgroup
of type \(\mathbb Z_2^a\times\mathbb Z_4^b\),
[Fernández-Córdoba, Pujol and Villanueva, Lemmas 5 and 7](https://arxiv.org/pdf/0807.4247)
give kernel dimension at least \(a+b\), since the words killed by two
supply translations. Neither result gives the simultaneous distance
and kernel assertion here.

## The full rate with one auxiliary parity

**Theorem 1 (One quadratic input equation).** For \(0<R<g\) the stated
properties hold with an affine restriction followed by one scalar
quadratic equation. It can be tested by one parity of auxiliary four-prime
coefficients disjoint from the list of output indices. The largest affine
subspace contained in the code has dimension exactly \(\lceil k/2\rceil\).

**Proof.** Write the message as
\((a_1,\ldots,a_h,b_1,\ldots,b_h)\), \(h=\lfloor k/2\rfloor\),
with one additional left bit \(a_{h+1}\) if \(k\) is odd. Put
\[
       f(x)=\sum_{i=1}^h a_i b_i,\qquad
       Q(x)=f(x)\mathbf1_m+(0,Q_H(x)).
\]
Use \(m-1\) different edges of a complete bipartite graph between
\(O(\sqrt n)\) left and right bits, avoiding all matched pairs.
Include an edge through the extra bit when present. For example take
disjoint index lists of length \(\lceil\sqrt m\rceil\) on the two
sides, including the extra left bit first if needed.

The first parity has polar radical zero for even \(k\), and just the
extra line for odd \(k\). In the latter case the indicated edge removes
that line. Subtract the first parity from the others to check full span.
The resulting distinct monomials have no matched term, whereas \(f\)
does. On any affine subspace in the code the first parity must be affine
in its systematic projection. Taking second differences shows that the
projected direction space is totally isotropic for the polar form of
\(f\). Modulo its radical the dimension is at most \(h\), since an
isotropic space lies in its orthogonal complement in dimension \(2h\).
Setting all right bits to zero attains the upper bound.

For fixed \(u\ne0\) there are at most \(2^{1+|V(H)|}\) offsets
\(Q(x+u)+Q(x)\), counting only the vertices used by \(H\).
The high rank of \(f\) costs a factor of two. With independent fair
entries of \(B\), each \(uB\) is uniform. Summing over the weights of
\(u\) and the remaining parity weights gives failure probability at most
\[
  2^{1+|V(H)|-m}\sum_{i<d}\binom ni
       \le 2^{k-ng+O(\sqrt n)}=o(1).
\]
The entropy estimate follows by multiplying each summand by
\(\delta^i(1-\delta)^{n-i}\ge 2^{-nH_2(\delta)}\).
One may also take \(k=\lfloor ng-C\sqrt n\rfloor\) for a sufficiently
large constant \(C\), giving limiting rate \(g\).

In the prime array first use independent inputs \((x,z)\) and put the
affine entries \((xB)_j+z\) in the parity cells. The extra equation is
\(z=f(x)\). It halves the mass and leaves every \(x\) equally likely.
The [array construction below](#packing-the-readings) realizes the test
without inspecting an output coefficient. This changes the admissible
input set. On the given message bits even the first parity has polar
rank \(2h\), whereas the determinant of a two by two matrix of affine
forms has polar rank at most four, being the sum of two products.
This excludes a direct affine minor for that coordinate when \(h>2\).
It does not exclude other encodings. \(\square\)

## The threshold with affine selection

For \(0<z<1\) set
\[
 A=(1+z)/2,\qquad F=\frac{1+5z+2z^2}{(1+z)^3},\qquad
 T(\delta)=\max_{0<z<1}
 \frac{\delta\log z-\log A}{1+\tfrac12\log F}.
\]
The numerator tends to minus infinity at zero, is positive just below
one, and has maximum \(g\) at \(z=\delta/(1-\delta)\).
Since \(1+5z+2z^2-(1+z)^3=z(1-z)(2+z)>0\), the maximum is
interior and \(0<T(\delta)<g\). Evaluating at the numerator's maximizer
also gives \(T(\delta)/g\to1\) as \(\delta\uparrow1/2\).

**Theorem 2 (Random linear parts).** For \(0<R<\min(2/3,T(\delta))\)
the stated properties hold with only affine selection, for a graph
consisting of a matching and \(O(\sqrt n)\) vertices supporting all
remaining edges. Conversely, for \(R>T(\delta)\) and **any** sequence
of simple graphs on \(k\) vertices with \(m\) edges and no isolates,
the probability that uniform \(B\) gives distance at least \(d\)
tends to zero. The graph is fixed before sampling \(B\).
No such graphs exist eventually for \(R>2/3\).

For example \(T(9/100)>1/2\) and \(T(1/10)>12/25\). At
\(z=1/13\) and \(1/11\) respectively the two strict tests reduce to
\[
 13^9 2^{50}(7/13)^{100}(767/686)^{25}<1,\qquad
 11^5 2^{24}(6/11)^{50}(979/864)^{12}<1 .
\]
Thus affine selection already covers all rates below one half for
\(0<\delta\le9/100\).

### Cancelling the active matching edges

Use \(h\) disjoint pairs as in Theorem 1. Put a different unmatched
product from the small bipartite graph at each of the other \(m-h\)
positions, again covering the extra bit. Here \(m-h\) grows linearly.
The period and span tests above apply directly.

For each fixed nonzero \(u\), a matched pair unchanged by \(u\)
contributes a fair parity difference. An active pair allows either
parity difference by varying the base word. Forget the active parity
positions, and take a union bound over the at most \(2^{O(\sqrt n)}\)
offsets on the other edges. For a fixed such offset the retained parities
are independent fair bits. Summing the probability generating functions
over the four shifts of a matched pair gives
\[
               A+2z+z^2=(1+z)^2 A F.
\]
The terms count respectively the zero shift, the two single changes
and the double change. Thus the failure probability is at most
\[
  2^{O(\sqrt n)}z^{-\delta n}
    (A+2z+z^2)^h(1+z)^{k-2h} A^{m-h}
  =2^{O(\sqrt n)} z^{-\delta n}2^k A^n F^h.
\]
We extended the nonnegative sum by the formal zero-shift term.
Some fixed \(z\) makes the exponent strictly negative by the rate
hypothesis. This calculation allows derivative spaces of dimension
at least \(h\) when every pair changes.

### Why another graph cannot improve this random threshold

For a fixed direction, let \(r(u)=\operatorname{rank}P_u\).
Choose \(r(u)\) parity coordinates on which the polar image projects
bijectively. They can all be cancelled. Conditional on the random
bits there, the remaining \(m-r(u)\) bits after this cancellation
are still independent fair bits. Thus a short difference exists in
this direction with probability at least
\[
          \Pr\{|u|+\operatorname{Bin}(m-r(u),1/2)<d\}.
\]
Here \(|u|\) is Hamming weight. We may decrease \(r(u)\) in this
lower bound.

Cancellation need not minimize the weight. On a three-leaf star,
change all leaves and keep the centre fixed. The polar image consists
of \(000,111\). For parity shift \(100\), cancelling the first bit
leaves weight two although the minimum is one.

Delete edges until the graph is minimal without isolates. Every
remaining edge has a degree-one endpoint, so the components are
stars. Write \(s(u)\) for their combined derivative rank. In a star
with \(l\ge1\) leaves a changed centre gives rank \(l\), by the
independent leaf variables. With unchanged centre the rank is one
if any leaf changes, zero otherwise. Ranks add on disjoint variables,
and projection gives \(s(u)\le r(u)\).

Consider the nonnegative polynomial
\[
 W(z)=\sum_u z^{|u|} A^{m-s(u)}
     =2^k A^n \prod_{\text{stars}} F_l,
 \qquad F_l=p b^l+q+q(b-1)(1-q^l),
\]
where \(p=z/(1+z),\ q=1-p,\ b=1/A\). Factoring out
\((1+z)^k A^m\) leaves the expectation of \(b^{s(u)}\) with
independent Bernoulli \(p\) shifts. This gives the displayed factors
and \(F_1=F\). For each star
\[
 F_{l+1}-F_l=p(b-1)(b^l+q^{l+1})
       \ge p(b-1)F_l,\qquad
 \sqrt F\le 1+\tfrac12(b-1)p(1+q)\le1+p(b-1).
\]
Indeed \(F_l\le b^l\) and \(F=1+(b-1)(1-q^2)\).
Consequently \(F_l\ge F^{(l+1)/2}\), so \(W\ge2^k A^n F^{k/2}\).

### Recovering the lower tail

The generating function comparison needs a lower bound on coefficients
below \(d\). Write \(W=\sum_j w_j z^j\). When \(R>T(\delta)\),
there is a constant \(c>0\) with
\[
             W(z) z^{-\delta n}\ge 2^{cn}\qquad(0<z\le1)
\]
for large \(n\), by the definition of \(T\) and \(k/n\to R\).
Choose fixed \(0<z_0<z_1<1\) as follows. Under the tilted probabilities
\(w_j z^j/W(z)\) let \(J\) denote the exponent. Its mean is the
derivative of \(\log W\) in \(\log z\) and is increasing by convexity
(the second derivative is \((\ln 2)\operatorname{Var}J\)).
Since \(W(1)=2^k\) and \(W(z_0)\ge2^{-m}\), the mean at \(z_0\)
is at most \(n/\log(1/z_0)\). Take this below \(\delta n/2\).
Take \(z_1\) close enough to one that \(W(z_1)\ge2^{Rn/2}\)
by the product lower bound.

Uniformly on this compact interval \(\operatorname{Var}J=O(n)\).
Indeed factor off \(A^{m-\sum l}\) for the deleted edges, leaving
independent star contributions \(|u_{\rm star}|+\operatorname{Bin}(l-s_{\rm star},p)\)
under the tilt, with shifts weighted by \(b^{s_{\rm star}}\) relative
to Bernoulli \(p\). Given a changed centre the contribution is
\(1+\operatorname{Bin}(l,p)\). The probability of an unchanged centre
is at most \(qb/(p b^l)\), exponentially small in \(l\) uniformly.
The contribution is bounded by \(2l+1\), so its second moment about
\(1+lp\) is \(O(l)\). The deleted edges contribute variance at most
\(m/4\).

Choose \(0<\epsilon<\delta/4\) with
\(3\epsilon\log(1/z_0)<c/2\). If the mean at \(z_1\) is below
\((\delta-2\epsilon)n\), Chebyshev gives
\(\sum_{j<d} w_j\ge(1-o(1))W(z_1)\). Otherwise choose \(z\)
in the interval with that mean. All but \(o(1)\) of the tilted mass
lies between \((\delta-3\epsilon)n\) and \((\delta-\epsilon)n\), so
\[
   \sum_{j<d} w_j\ge (1-o(1)) W(z) z^{-(\delta-3\epsilon)n}
            \ge (1-o(1))2^{cn/2}.
\]
In either case the expected number of bad nonzero directions is
exponential, since removing \(u=0\) loses at most one. For distinct
nonzero binary directions \(u,v\), the vectors \(uB,vB\) are independent
by linear independence of \(u,v\). The actual bad-direction indicators
depend only on those respective vectors. Their sum has variance at most
its mean, so the probability of no bad direction tends to zero.
Finally \(2m\ge k\) is necessary to cover all vertices. \(\square\)

### A gap for arbitrary bounded polar ranks

**Proposition 3 (Random systematic encoders).** Let \(Q\) be any fixed
quadratic part in the systematic presentation, with trivial common
radical and each coordinate of polar rank at most a fixed \(D\ge2\).
Set \(\rho=(1-(1-\delta)^D)/D\). If
\[
                        R>g/(1+g\rho),
\]
uniform \(B\) fails with probability tending to one. In particular
\(D=4\) covers all two by two minors affine in the given systematic
bits. Adding arbitrary linear parts need not preserve representability
by such minors. The statement concerns the unrestricted random choice.

**Proof.** Write \(M_i\) for the alternating matrices of the polar
forms. Their images span the dual message space, by the common radical
condition. Take successive images increasing this span by
\(d_i\in[1,D]\) until \(\sum d_i=k\). For a random direction with
independent Bernoulli \(\delta\) entries, the probability that
\(M_i u\) lies in the preceding span is at most \((1-\delta)^{d_i}\).
The corresponding equations have rank \(d_i\), so conditioning on the
other bits prescribes \(d_i\) pivot bits. Every vector outside the
preceding span increases the observed rank. Therefore
\[
 \mathbb E r(u)\ \ge\ \sum_i (1-(1-\delta)^{d_i})\ \ge\ \rho k
\]
by concavity. For any fixed \(0<\alpha<\rho\) a positive proportion
of this probability mass has \(r(u)\ge\alpha k\), since \(r(u)\le k\).
Restrict to \(\big||u|-\delta k\big|\le n^{2/3}\), losing \(o(1)\)
of the mass by Chebyshev. Each such vector has mass
\(2^{-k H_2(\delta)+o(n)}\).

For each of these directions cancel \(t=\lfloor\alpha k\rfloor\)
independent coordinates. The remaining \(m-t\) random bits have
weight below \(d-|u|\) with probability at least
\(2^{-(m-t)g-o(n)}\). Indeed \(m\ge k/D\), so \(m-t\) grows linearly,
and weight \(\lfloor\delta(m-t)\rfloor\) fits with linear slack.
Its binomial coefficient has logarithm \((m-t)H_2(\delta)+o(n)\)
by bounding the sum of logarithms in each factorial by integrals.
The expected bad count is at least \(2^{k-ng+tg-o(n)}\).
Choose \(\alpha\) sufficiently close to \(\rho\) and apply the same
pairwise independence argument. \(\square\)

## Packing the readings

By the [arithmetic graph theorem](../../unpublished/universal-binary-codes/main.tex)
(**thm:graph**), take pairwise nonadjacent fixed row primes from either
class \(1,3\bmod4\) and moving column primes from class \(3\).
All are distinct nonsquares modulo 431. Two rows of opposite classes and
two columns give a four-prime reading. Indeed the product is \(3\bmod4\)
and every matching crosses from rows to columns. The cross matrix is
uniform in the limit at fixed length, by multiplying the column counts
and discarding coincidences of density zero. These facts hold for the
whole array, even where rectangles overlap.

We describe the layout since allocating a separate rectangle per product
would give a larger leading constant. In both arrays reserve a column
of zeros on ordinary rows. To read any ordinary cell unchanged, add a
pivot row of the opposite class with one in the reserved column and
zeros elsewhere. Two pivot rows suffice for all such readings.

### Pairing cells

Here is a common indexing rule. In a block with \(r\) rows and \(L\)
columns, index slots by \(0\le i<r,\ 0\le w<L\). Put
\[
        v=(i+\lfloor wr/L\rfloor)\bmod r,\qquad
        u=(w+\lfloor iL/r\rfloor)\bmod L.
\]
Use the slot to pair a cell \((v,w)\) of an upper block with a cell
\((i,u)\) of a lower block. Each block is used bijectively, by fixing
\(w\) in the first and \(i\) in the second. For each upper row \(v\),
all pivot columns \(u\) lie modulo \(L\) in
\[
                    (vL/r-1,(v+1)L/r).
\]
This follows by comparing \(w+iL/r\) with the two endpoints before
rounding \(iL/r\) down. Reserve those columns in that upper row.
At most \(L+2r\) upper cells are reserved in total. Skip slots whose
upper input would occupy a reserved cell. For the remaining slots a
rectangle has the form
\[
       \begin{pmatrix} X & c\\ D & Y\end{pmatrix},
       \qquad\det=XY+cD,
\]
with \(X\) at \((v,w)\), \(Y\) at \((i,u)\) and the reserved constant
\(c\) at \((v,u)\). Upper and lower rows have classes 3 and 1.
The columns for \(w\) and \(u\) can be the same list or disjoint lists.
In the first case \(w=u\) is automatically skipped.

### The auxiliary test

For Theorem 1 take \(L=\lceil\sqrt n\rceil\) ordinary columns and
\(r=\lceil h/L\rceil+5\) rows in each block. Use the same column list,
with \(c=0\). There are at least \(rL-L-2r\ge h\) usable slots eventually.
Choose \(h\) of them for the inputs \(a_i,b_i\), read individually as
systematic coordinates. The lower cell \(D\) may contain any value,
even another input. The auxiliary minors read exactly \(a_i b_i\).
Put \(z\) and any extra bit in an additional row. Use a separate
identity reading of \(z\) for the test
\[
                   z+\sum_{i=1}^h a_i b_i=0.
\]
The product indices use no identity pivot. Two of their rectangles
cannot agree with the columns reversed since this would put an upper
input at a reserved cell.

Use \(\lceil m/L\rceil\) fresh lower rows of class 1 for the parity
cells with entries \((xB)_j+z\). Read the first by an identity pivot.
On the other cells put left labels on a new boundary column, right
labels on a new class-3 pivot row and one at their intersection. Take
distinct left and right labels on disjoint index lists as in Theorem 1,
including the odd extra bit on an occupied row if needed. The minors
add exactly the specified edge products. There are enough labels
since \(k\) grows linearly. This array has \(n/L+O(1)\) rows and
\(L+O(1)\) columns.

### The matching with affine entries

For Theorem 2 take \(L=\lceil\sqrt n/2\rceil\), two disjoint lists of
\(L\) columns, and \(r=\lceil h/(2L)\rceil+5\). Use one upper row group
and two lower row groups, each of size \(r\). For the first lower group
use the first list for \(w\), the second for \(u\). For the second lower
group interchange the lists. Reserve the indicated pivot cells in both
halves of the upper group with \(c=1\). After skipping conflicts there
are at least \(2(rL-L-2r)\ge h\) slots eventually. Use \(h\) for the
matching. Now \(D\) is at \((i,w)\) in the selected lower group, so
these cells are distinct and disjoint from all lower inputs. Put
the corresponding linear parity forms there. Read \(X,Y\) separately
with the identity pivots, and use the rectangle for the matched parity.

Allow a further row for the odd bit. The other \(m-h\) parity forms
use \(\lceil(m-h)/(2L)\rceil\) new lower rows across both lists with
the same boundary construction as above. The row count is
\[
       3r+\lceil(m-h)/(2L)\rceil+O(1)=n/(2L)+O(1).
\]
There are \(2L+O(1)\) columns. In either construction all output
indices are distinct by the assigned cells and pivot groups. Fix any
unused entries to zero. The array area is \(n+O(\sqrt n)\), and the
prescribed affine entries recover all \(k+1\) or \(k\) initial bits.
This gives the claimed densities after the extra halving in Theorem 1.

## Finite checks

Run the [binary checker](replay/check_kernel_distance.py) from the root
with assertions enabled.

~~~sh
python3 research/combinatorics/replay/check_kernel_distance.py
~~~

An internal run with Python 3.12.3 checked spans and periods by direct
enumeration in three examples at each \(4\le k\le9\), all shifts and
base words on stars with one through six leaves, and the two rational
rate tests. It checked the cell assignments and determinants symbolically
for both layouts at all \(1\le r\le20,\ 1\le L\le31\) (1,240 cases).
These are finite consistency tests. The asymptotic bounds use the proofs
above, and the coefficient identities use the arithmetic graph theorem.
No numerical prime counts are used.

## What remains with affine inputs

**Open question.** Can one attain every \(0<R<\min(1/2,g)\) with
full affine span, trivial translation kernel and a uniform four-prime
reading from one affine restriction on a pool of order \(\sqrt n\)?
Theorem 2 leaves the choice of exceptional linear parts open. It also
leaves room for other quadratic maps and for nonsystematic readings.
The equality case of the random threshold is separate.
