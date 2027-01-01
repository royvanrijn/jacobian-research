# Prime heights for simultaneous minors

For the small determinants in [Section 7.5](../../unpublished/universal-binary-codes/main.tex),
the large catalogue of affine rows can be moved to the **moving** side
by transposition. Only the short side then enters the exponent in
the prime search. The required prime bit length has sharp order
\(\sqrt{Nk}\) for the universal table on \(N=2^k\) words at the
optimal order of minors. The coefficient indices have sharp bit length
of order \(N\). Both conclusions hold without GRH.

## A finite supply of columns

Use the graph \(A\) of Theorem 2.1 of the linked manuscript, on
odd primes with Legendre symbol \(-1\) modulo 431. Write
\(\mathcal P_i\) for the part congruent to \(i\bmod 4\).
Logarithms without a subscript are natural.

**Theorem.** For integers \(m,r\ge1\) put
\[
 u=m+\lceil\log_2(r+1)\rceil,\qquad
 X=\max\{2^{8m+520}u^{22},\ 2^{m+15}r u\}.
\]
There are \(m\) distinct fixed primes in \(\mathcal P_1\) below or
equal to \(X\) inducing any prescribed labelled graph, such that
**every** column of \(m\) bits has at least \(r\) distinct witnesses
in \(\mathcal P_3\) up to \(X\). The pool may depend on \(m,r\) and
the graph. No extra progression is imposed. Taking the graph empty,
all \(m\)-by-\(r\) matrices occur with one common pool and height bound,
without prescribing the edges among the moving vertices.

The bound is effective even for a search by enumeration. To test any
edge, Theorem 2.1 reads the parity of \(c(n)/2\) at the product of its
two primes, with the factor 3 inserted for product \(1\bmod4\).
With the fixed graph empty, every minor of order \(s\) therefore has index at most \(3X^{2s}\)
by Theorem 7.1. In the stated common-pool problem \(r2^m\) distinct
moving primes are necessary just by considering constant-column matrices.

There is also an exact finite sampling rule. Number \(r\) witnesses
in each cell by \(1,\ldots,r\). For position \(j\) use the uniform
distribution on all witnesses numbered \(j\), independently between
positions. This gives distinct primes and an exactly uniform matrix.
Any nonempty affine restriction of codimension \(c\) now has probability
\(2^{-c}\) and uniform conditional law. The lists depend only on
input columns. This finite design does not assert such an equality
for uniform sampling of all primes up to \(X\).

## A sixth moment for splitting sets of primes

Here we keep the size of the exceptional set in the moment method
of the two-moving-vertices lemma in Section 7.3. Averaging over
translations of the box permits six factors instead of nine.

Use the quadratic characters over a cubic field from the proof of that lemma.
In \(K=\mathbb Q(y)\), \(y^3-y-8=0\), each vertex \(q\) has a
positive generator \(z_q\) of its degree-one prime. For each vertex
\(p\) there is a real multiplicative function \(\psi_p\) on
\(\mathcal O_K\), of absolute value at most one, satisfying
\[
 \psi_p(z_p)=0,\qquad \psi_p(z_q)=(-1)^{A_{pq}}\quad(q\ne p).
\]
For distinct \(p,p'\) the product \(\psi_p\psi_{p'}\) is periodic
modulo \(Dpp'\mathcal O_K\), \(D=8\cdot431\), with mean zero over
a full period. These are the algebraic inputs from the lemma.
In particular the fixed bad places are included in the period.

For an integer \(X\ge2\) let \(B\) be any \(b\ge1\) vertices up to
\(X\) and let \(t=\lceil\log_2 X\rceil\). For \(0<\delta<1\) we claim
\[
 \#\left\{p\le X:\ p\in\mathcal P_1\cup\mathcal P_3,\
 \left|\sum_{q\in B}\psi_p(z_q)\right|>\delta b\right\}
 \le 2^{209}t^3\delta^{-12}(X/b)^6 .                         \tag{1}
\]

First bound the box. All conjugates of \(y\) have absolute value
less than three by the cubic equation. The unit \(13-6y\) has norm
one, real value in \((0,1)\) by evaluation at \(2,13/6\), and
real inverse at most \(31^2<2^{10}\) by its complex conjugates.
Adjust the generator by a power of this unit to lie between
\(q^{1/3}\) and \(2^{10}q^{1/3}\) at the real place. Its other
absolute values are at most \(q^{1/3}\) by the norm. Use the integral
basis \(1,y,(y^2-y)/2\). The last element is integral since it
satisfies \(w^3-w^2+6w-8=0\), and the basis discriminant is \(-431\).
The embedding matrix has entries bounded by six and determinant of
absolute value \(\sqrt{431}\), so every row of its inverse has
absolute row sum at most \(3\cdot72/\sqrt{431}<16\).
Products of six generators thus have all coordinates bounded by
\(L=2^{64}X^2\).

Let \(U\) be the exceptional set, \(n=|U|>0\). Expand the sum over
\(p\in U\) of the sixth powers and group ordered products by their
value \(z\), with multiplicity \(d_z\). Equality of products implies
equality of their prime ideal multisets, so
\(\sum d_z^2\le6!b^6\). Cauchy–Schwarz gives
\[
 n^2(\delta b)^{12}\le 6! b^6
 \sum_{z\in[-L,L]^3\cap\mathbb Z^3}
             \left|\sum_{p\in U}\psi_p(z)\right|^2 .
\]
Identify integer triples with elements of \(\mathcal O_K\) throughout.
Let \(W\) be the sum of \(t\) independent uniform integer triples
in \([0,H)^3\), \(H=2^{15}X^2\). For every \(W\), translating
\([-L-tH,L]^3\) by \(W\) covers the original box. Enlarge the
nonnegative sum accordingly and average over \(W\).

For \(p\ne p'\) put \(M=Dpp'\). Each shift is uniform modulo \(M\)
conditional on lying in \([0,M\lfloor H/M\rfloor)^3\). The failure
probability is at most \(3M/H<1/2\). As soon as one shift succeeds,
its average kills the product for every fixed choice of the other
shifts. Thus the absolute cross expectation for any base point is
at most \(2^{-t}\). The expected square there is at most
\(n+2^{-t}n^2\le2n\). The enlarged box has at most
\((2^{66}t X^2)^3\) points. Substitution and \(6!<2^{10}\) give (1).

## Choosing the fixed primes

Each of the two parts up to \(X\) has at least \(X/(8\log X)\)
vertices. Indeed, each consists of 215 reduced classes modulo 1724,
with \(\varphi(1724)=860\). By [Bennett, Martin, O’Bryant and
Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5),
the sum of prime logarithms in each class differs from \(X/860\)
by less than \(X/(840\log X)\) for \(X\ge8\cdot10^9\). The stated
\(X\) exceeds this threshold. Divide the summed lower bound by \(\log X\).

After \(j\) choices, partition the remaining primes of each part
into cells by their columns to the chosen primes. Set \(\delta=1/(8m)\).
At each step choose a prime from the required cell in \(\mathcal P_1\)
that is outside the exceptional set in (1) for every current cell
of both parts. A cell of size \(b\ge8m\) then has each child of size
at least \((b-\delta b-1)/2\ge(1-1/(4m))b/2\), allowing for deletion
of the chosen prime. Inductively all cells have size at least
\[
 b_j=X/(16\cdot 2^j\log X),
\]
since \((1-1/(4m))^m\ge3/4\). In fact \(b_m\ge\max(8m,r)\) by
the two bounds defining \(X\) and \(\log X\le t\le 2^{10}u\).

For \(j<m\), the union of the exceptions over the \(2^{j+1}\) cells
has size at most
\[
 2^{270+7j}t^3m^{12}(\log X)^6 < b_j .
\]
The strict inequality follows from
\(2^{274+8m}t^3m^{12}(\log X)^7\le 2^{374+8m}u^{22}< X\).
This proves that every choice can be made and finishes the theorem.

## Uniform sampling up to a finite cutoff

**Proposition (Finite sampling).** For an integer \(B\ge1\) set
\[
 v=m+\lceil\log_2(rB+1)\rceil,\qquad
 X'=2^{8m+520}v^{22}(rB)^{12}.
\]
There is a choice of the fixed primes up to \(X'\), with any
prescribed graph, for which a uniform ordered tuple of \(r\)
distinct primes from \(\mathcal P_3\) up to \(X'\) gives each matrix
probability between \(2^{-mr}e^{-1/B}\) and \(2^{-mr}e^{1/B}\).
Under **any** nonempty affine restriction the point probabilities are
within factors \(e^{\pm 2/B}\) of conditional uniform probabilities,
regardless of codimension. The same comparison holds for every event
defined on the resulting readings, by summation.

Indeed run the preceding splitting argument with
\(\delta'=1/(8mrB)\). The exceptional set bound grows by
\((rB)^{12}\) at fixed height. This is absorbed by the same factor
in \(X'\), since \(\lceil\log_2 X'\rceil\le2^{10}v\). The lower
bound \(X'/(16\cdot2^m\log X')\) for cell size exceeds both
\(8mrB\) and \(2r^2 B\). Thus the induction still works. In
\(\mathcal P_3\) there is no deletion during splitting, so if \(n\)
is its sample size and \(n_c\) the final size of cell \(c\), then
\[
                 \left|\log(2^m n_c/n)\right|
                 \le 2m\delta'=1/(4rB).
\]
For a matrix with columns \(c_j\) let \(a_j\) count earlier
occurrences of \(c_j\). Its exact probability is
\(\prod_{j=1}^r(n_{c_j}-a_j)/(n-j+1)\). Compared to independent
draws with replacement, the absolute logarithmic change is bounded
by \(\sum_j 2(j-1)/\min_c n_c\le1/(2B)\), since both depletion
fractions lie between zero and \((j-1)/\min_c n_c\le1/2\).
Adding the preceding \(r\) cell errors proves the claim. Conditioning
divides by a probability satisfying the same multiplicative bounds.
The pool can depend on the cutoff. This stronger sampling guarantee
still costs \(O(m+\log(rB+1))\) bits per prime.


## A shorter bound under Dedekind GRH

With \(u\) as above put
\[
 Z=\max\{2^{2m+64}u^6,\ 2^{m+10}r u\}.
\]
Assuming Dedekind GRH, choose all the primes from \((Z,2Z]\).
This version works for any prescribed pool of \(m\) vertices up to
\(2Z\) when only the moving representatives are sought.

Indeed, use the [uniform linear counts](THETA_INTERVALS.md#uniform-counts-and-a-common-interval),
equations (4)–(7), with progression modulus four and \(h=u\).
The analytic estimate in that argument is
[Grenié–Molteni, Corollary 1.2, second inequality](https://arxiv.org/pdf/1709.07609v3#page=3)
for unramified prime counts in finite Galois extensions under GRH.
It is applied to individual parities in fields of degree at most
48. Here \(\log(2Z)\le48u\), using \(u\ge2\) and \(\log_2 r\le u-m\).
Against any \(j\le m\) old primes up to \(2Z\), the absolute error
divided by the full main term is bounded by
\(2^{21}u^3/\sqrt Z\le2^{-m-11}\).
Hence each column in either residue part has at least
\[
 \frac{Z}{8\cdot 2^m\log(2Z)}\ge r
\]
fresh representatives. Choose the fixed graph successively, then
the moving witnesses. The unconditional proof above uses neither
this estimate nor any assumption on zeros.

## Sharp height orders and circuit depth

**Theorem (Worst-case bit lengths).** Let \(N=2^k\), with \(k\) tending to infinity. In the model of
Theorem 7.6 take the worst case over codes of \(N\) words of arbitrary
finite length. Require the largest minor order to be at most
\(C\sqrt{N/k}\) for a sufficiently large absolute constant \(C\).
Measure the largest prime and largest coefficient index needed to
supply witnesses of **all** words, with one common pool and readings.
Their respective minimum worst-case bit lengths have orders
\[
                     \Theta(\sqrt{Nk}),\qquad \Theta(N).
\]

For the upper bounds, pad the single-function determinants of
Section 7.5 to their common order \(s=O(\sqrt{N/k})\). Transpose
the universal array. Take \(m=s\) fixed vertices with no edges, and
\[
                  r=k+s\,2^{(k+1)s}
\]
moving positions, the first \(k\) recording the inputs in row one.
The other columns consist of \(s\) copies of every possible column
of \(s\) affine forms in the inputs. Read each determinant by choosing
its columns with multiplicities, taking distinct copies. Transposition
and column permutation preserve the binary determinant. These affine
conditions can be fixed before the code. Since \(\log_2 X=O(\sqrt{Nk})\),
the bound \(3X^{2s}\) gives the second assertion as well.

For the converse, use the code with one coordinate for each Boolean
function. Distinct columns require distinct minors. With maximal
order \(s\), the count \((m+r+1)^{2s}\ge 2^N\) from Section 7.5
forces \(\log_2(m+r+1)\ge N/(2s)\). Unused positions may equally be
discarded from this count. In any one witness, all used positions
have distinct prime labels. Distinct minors also have distinct
squarefree indices by factorization, since 3 is outside the graph.
Thus one witness already uses \(2^N\) different indices.
These lower bounds concern unrestricted word length.

For a **single** formula with \(d\) binary AND gates and otherwise
XOR, NOT, inputs and constants, the same transposition of Corollary 7.5
takes \(m=d+1,\ r=k+d+1\). This gives \(O(d+1+\log(k+1))\) bits per
prime. A circuit of depth \(D\) with fan-in at most two and these
gates unfolds to a formula with at most \(2^D-1\) gates, counting
depth in gates. One may therefore use \(O(2^D+\log(k+1))\) bits per
prime, or use the truth-table bound if smaller. For one output the
latter uses just \(m=s,\ r=k+s\), giving
\(O(\sqrt{N/k}+\log(k+1))\) bits for \(k\ge4\).
The unfolding can duplicate shared gates. These are height bounds
and a finite sampling construction. They imply neither a fast
search algorithm nor pseudorandomness against circuit tests.
