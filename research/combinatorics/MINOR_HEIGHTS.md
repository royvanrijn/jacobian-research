# Prime heights for simultaneous minors

For the small determinants in [Section 7.5](../../unpublished/universal-binary-codes/main.tex),
the large catalogue of affine rows can be moved to the **moving** side
by transposition. Only the short side then enters the exponent in
the prime search. The required prime bit length has sharp order
\(\sqrt{Nk}\) for the universal table on \(N=2^k\) words at the
optimal order of minors. The coefficient indices have sharp bit length
of order \(N\). Both conclusions hold without GRH.

For [simultaneous pairing entries](#short-primes-for-pairing-entries)
one moving prime of \(k+O(\log k)\) bits suffices with \(O(\sqrt k)\)
fixed primes. The fixed heights depend on the analytic input.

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

## Short primes for pairing entries

Use the [pairing construction and notation](THETA_INTERVALS.md#keeping-a-constant-density-of-moving-primes)
at 431. The message consists of \(k\) distinct entries of **one**
alternating first Cassels–Tate form. There are two versions.

* On the original [pivot sample](THETA_INTERVALS.md#the-original-transposition-family)
  \(\mathcal Q_*=\{q\in\mathcal P_3:A_{13,q}=1\}\), include 13
  as one extra fixed prime. Use the corrected basis of (22).
  One may also take each entry on its own four-prime twist.
* On the fixed set \(\mathcal Q\) of three-cycles \(1\bmod8\)
  there is no pivot and the basis is fixed. Here (16) allows
  the corresponding individual pair twists.

We count both the changes and the actual entries. The reference
terms in the pivot case can depend on the adjacency row. The key
is to test all those offsets while choosing the pool.

**Theorem (Short witnesses for simultaneous pairings).**
Let \(k\ge2,\ 0\le g\le k\) be integers, and put
\[
 m=\lceil\sqrt k\rceil,\quad L=\lceil\log_2 k\rceil,\qquad
 X=2^{k+g}k^{10}.
\]
For all sufficiently large \(k\), one can fix a pairwise nonadjacent
set \(S\subset\mathcal P_1\) of at most \(2m+O(\log k)\) primes
and the \(k\) positions before the message. In the pivot version
require also zero edges to 13. A uniform prime in the chosen population
up to \(z\), or in \((z,2z]\), gives **each** word probability
\[
                       2^{-k}(1+O(1/k)).                        \tag{2}
\]
The following choices have absolute effective constants, uniform in \(g\).

| Input | Bits per fixed prime | Simultaneous cutoffs \(z\) for the same pool |
|---|---:|---|
| Unconditional | \(O(k^2/(g+L))\) | \(X\le z\le 2^{4k}\) |
| Dedekind GRH | \(O(k)\) | every \(z\ge X\) |

Thus even without a zero hypothesis, \(g=\lceil\varepsilon k\rceil\)
for fixed \(0<\varepsilon\le1\) gives linear bit lengths throughout.
At \(g=0\) the moving cost is \(k+10\log_2 k+O(1)\), with a larger
unconditional fixed cost. The [prime counting lower bound](THETA_INTERVALS.md#codewords-and-the-cost-of-the-encoding)
is \(k+\log_2 k-O(1)\). With \(s\) marked basis vertices there are
at most \(\binom s2\) independent entries, so the order of the number
of vertices is sharp in this model. The extra entries of the full
form are left free at this cutoff. For [complete matrices](COMPLETE_PAIRING_HEIGHTS.md)
see the separate fixed-list bound and the exact law with adaptive
vertices. No claim concerns secondary pairings on successive radicals.
The [finite table construction](#exact-uniformity-at-the-counting-bound)
below attains the counting bound with much larger fixed primes.

Summing (2) gives the same relative control on every event and
dividing gives it after any nonempty restriction, even one of very
small mass. This includes affine restrictions and hence readings of
matrices and all their minors by arranging the \(k\) bits as entries.
Exact finite independence is available separately by keeping the same
positive number of representatives of each word. The full sample
need not give exact independence.

### The same parity at many moving primes

Use \(m\) left vertices \(A_0\) and a succession of right vertices
\(b\), all in \(\mathcal P_1\). Require no edges within the whole
pool. Given a nonempty \(J\subseteq A_0\) and any right candidate
nonadjacent to \(A_0\) (and the pivot when present), put
\[
 x=\sum_{a\in J}a_a,\qquad
 u_q=\sum_{a\in J}u_{a,q},\qquad
 f_q(b)=(-1)^{\sum_{a\in J}D_{ab}(q)} .
\]
The global lifts come from (18) in the linked note, separately at
each \(a,q\). The same \(J\) will be used at every factor in a
moment. This keeps the character field small even for large moments.

In the pivot case use (19) as adapted in (22), with \(\chi_q\)
the character of \(\sqrt{-q}\), replacing \(a_a,D_{ab}\) by
\(x_a',D^*_{ab}\). Restrict the moving sample for this test
to either value of \(\sum_{a\in J}z_a\). Then \(x\) is again
a **fixed** nonzero sum of old classes. Include 13 in the support
bounds for \(P_J,P_{A_0}\). We allow multiplication of \(f_q(b)\)
by \((-1)^{\lambda z_b}\) for either fixed bit \(\lambda\).
By symmetry \(z_b=A_{qb}=e(a_q(\sigma),v_\sigma)\) for Frobenius
\(\sigma\) at \(b\). Thus this just adds \(\lambda a_q\) to \(u_q\),
which preserves (18) and adds no new ramification. We may choose
any cocycle representative for \(a_q\).

**Lemma (A quadratic character over a degree-twelve field).**
There is one field \(K_J\) of degree 12 independent of the \(q\)'s.
Each \(q\) gives a quadratic Hecke character \(\xi_q\) of this field.
For each candidate \(b\) one can choose a **single** prime
\(\mathfrak b\mid b\) of norm \(b\) with
\(f_q(b)=\xi_q(\mathfrak b)\) for every \(q\).
For a nonempty finite set \(T\) in that test the product character
is nonprincipal. Its primitive conductor \(\mathfrak f\) satisfies
\[
 |D_{K_J}|N\mathfrak f \le (2\cdot431\cdot192\,P_J P_T)^{24}.
                                                                    \tag{3}
\]
Here \(P\) with a set subscript denotes its prime product, including
the pivot in the old support bound as specified above. The field in
the pivot case is for the fixed value of the row sum.

**Proof.** Fix \(v\ne0\) in \(V\). In the affine group
\(V\rtimes S_3\) for \(x\), take the subgroup fixing the point
zero and the direction \(v\). Its order is two, so its fixed field
\(K_J\) has degree 12 by the [parity field lemma](THETA_INTERVALS.md#a-single-parity-field).
On its inverse image \(x(h)=0,\ hv=v\). By (18)
\(h\mapsto e(u_q(h),v)\) is a character. Use its sign via quadratic
[class field theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf)
(Milne, Chapter V, Theorems 3.5 and 3.27), extended by zero at primes
of the finite conductor. Allow signs at real places.
The Frobenius of \(b\) in the affine group has a fixed point by the
zero row. Conjugate it to fix zero and to have fixed direction \(v\).
This gives a degree-one prime in \(K_J\) by the coset action.
In (19) summed over \(J\), the local solutions sum to a solution
for \(x\), and we can now take it to be zero. This proves the
simultaneous evaluation, including when the quadratic character is nonsplit at \(b\).

Write \(\chi_T=\sum_{q\in T}\chi_q,\ u_T=\sum_{q\in T}u_q\).
The data \((\bar\rho,x,\chi_T,u_T)\) form a Galois quotient by
(18) of order at most \(6\cdot4\cdot2\cdot4=192\), ramified only
at \(2,431,J,T\) and the pivot if present. Take inertia \(i\) at one member of \(T\) with
\(\chi_T(i)=1\) and \(x(i)=0\). For \(h\) fixing \(V\) the
commutator satisfies
\[
        x([i,h])=0,\qquad u_T([i,h])=x(h).
\]
Since \(x(h)\) ranges over \(V\), the character on \(G_{K_J}\)
is nontrivial. Its quadratic extension is a subfield of the
degree-at-most-192 field. Root discriminants decrease on passage
to subfields. Apply the different bound of (15) there and quadratic
conductor–discriminant in degree 24, giving (3). \(\square\)

### An unconditional moment on the right

For any cell \(C\) of \(n\) moving primes up to \(Z\) in
the domain of the lemma and any fixed signs \(w_q\), put
\(W_b=\sum_{q\in C}w_q f_q(b)\). Let \(Y\ge3\), and take any
subset of the above candidates in \(Y/2<b\le Y\). For integers
\(t\ge1\),
\[
 \sum_b |W_b|^{2t}\ll
    Y(\log(2Y))^{12}(2t)^t n^t
      +\sqrt Y\, (C_0 P_{A_0} Z^{2t})^{C_0} n^{2t},              \tag{4}
\]
where \(C_0\) is absolute. Unlike a prime sum estimate this allows
us to discard all candidate restrictions at once.

Indeed majorize by \(e\) times the sum over all nonzero integral
ideals of \(K_J\) with weight \(\exp(-N\mathfrak a/Y)\), replacing
\(f_q(b)\) by \(\xi_q(\mathfrak a)\) **before** expanding the
nonnegative moment. The chosen primes are distinct. All-even
tuples number at most \((2t)^t n^t\) by pairing positions, and
the sum of the weights is \(O(Y(\log(2Y))^{12})\) by the zeta
series at \(1+1/\log(2Y)\), bounded by the twelfth power of
the rational zeta function there.

Every other tuple has a nonempty odd support \(T\). The product
on ideals is the nonprincipal character of (3) with some Euler
factors deleted, including possible deletions from even occurrences.
These primes are over \(2,431,P_J\) and the at most \(2t\) primes in
the tuple. Mellin inversion gives the integral of
\(\Gamma(s)Y^s L(s,\xi)\) times the deleted Euler polynomials, with
factor \(1/(2\pi i)\), on \(\Re s=2\). Move to \(1/2\).
[Zaman, §2.1, Lemma 2.1](https://arxiv.org/pdf/1502.05679#page=7)
at \(\delta=1/2\) gives holomorphy for the nonprincipal primitive
character and the bound
\(\ll (|D_{K_J}|N\mathfrak f)^{1/2}(1+|s|)^6\) in the strip
up to \(3/2\), with absolute convergence farther right.
Each omitted polynomial costs at most two, at most twelve per
rational prime. These factors are bounded by a fixed power of
\(2\cdot431 P_{A_0}Z^{2t}\). Gamma decay and (3) give the second
term of (4). In particular no zero-free estimate for a growing
family of prime sums enters this step.

### Choosing the pool and all the splits

Here are details of the quantifiers in (2). Take \(Z=2^{4k+2}\).
First take the sample up to \(X\) and each dyadic interval
\((u,2u]\) starting at \(u=X,2X,\ldots\) with \(u\le 2^{4k+1}\).
Divide each into \(k\) consecutive blocks with sizes differing by at
most one. There are \(O(k^2)\) blocks. For either fixed prime set
each block has size \(\gg 2^{k+g}k^8\), by the fixed-field prime
theorem (or the unconditional estimate used for the denominator
of (20) in the interval note). The initial set contains \((X/2,X]\) in that population.

Budget the right vertices as follows. With \(R\) bits still to
supply, take
\[
 d=\min(m,\max(1,\lfloor R/4\rfloor)),\qquad
 t=\left\lceil\frac{32 k}{R+g+L}\right\rceil,\qquad
 \delta=1/(8k^2).
\]
Use the next right vertex against the first \(d\) left vertices,
and decrease \(R\) by \(d\). There are at most \(k/m+O(\log k)\)
steps since after the full columns the remainder shrinks
geometrically down to a bounded size. Reducing the column size matters when the
last cells have only polynomially many representatives.

Choose \(H=2^{100m}\) and write
\[
 Y=2^{\lceil C_1 k^2/(g+L)\rceil}
 \quad\text{or, on Dedekind GRH,}\quad Y=2^{\lceil C_1 k\rceil}
\]
with a sufficiently large absolute constant \(C_1\).
Start with vertices in \(\mathcal P_1\) in the two intervals
\((H/2,H]\) and \((Y/2,Y]\). For the pivot version first retain
only nonneighbors of 13 in both. The initial sizes are
\(\gg H/\log H,\gg Y/\log Y\) by the fixed-field prime theorem.
Choose the \(m\) left vertices in the first interval. Each time
retain only nonneighbors in both sets, including deletion of
the chosen vertex. These choices can keep at least a third of
each current set. Indeed use (1) with tolerance \(1/4\) on each
set at **its own** upper bound. After \(j\) choices this excludes
at most \(k^{O(1)}3^{6j}\) exceptional vertices, less than the
remaining left population for \(j<m\). A sum bounded by a quarter
of the cell gives at least \(3/8\) nonneighbors before deletion
of at most one vertex. Thus \(\log P_{A_0}=O(k)\) and the right
set starts with size \(\gg 3^{-m}Y/\log Y\).

At each right step we will exclude fewer than \(2^{-3k}Y\) bad
candidates for the desired splits, counting even candidates outside
the retained right set if they meet the left and pivot requirements.
Also insist on retaining a third of the current right set as
nonneighbors for the next step. By (1) this last requirement costs
at most \(k^{O(1)}3^{6(m+j)}\) exceptions after \(j\) right steps.
The retained size \(\gg 3^{-m-j}Y/\log Y\) dominates both exclusions
since \(m+j=O(\sqrt k+\log k)\). We keep all nonneighbors, testing
the next splits afresh. Thus we need no independence assumption
between the adjacency restrictions and the desired pairing values.

**The test for a split.** In each block use the partition into
words on the \(k-R\) earlier entries. In the pivot version require
success for **all** assignments of the three coefficients per
entry in (22), including on the earlier entries. This handles
changes in the reference form when more fixed primes are chosen.
The changes \(D^*\) themselves are stable by (22). In the
three-cycle case it suffices to use the changes \(D\).
Insist that each new \(d\)-bit string get a fraction
\(2^{-d}(1\pm\delta)\) of the current cell, with the notation
denoting the whole interval between those endpoints. At most
\(k\) such losses give factors \(\exp(\pm2k\delta)\).
Consequently every current cell has size
\[
                            n\gg 2^{R+g} k^8 .                   \tag{5}
\]
This lower bound follows inductively and holds for each of the
coefficient choices.

By Walsh inversion it suffices for every nonempty \(J\) among
the \(d\) positions to have absolute sign sum at most
\(n\delta 2^{-d}\). In the pivot case partition the cell further
by \(\sum_{a\in J} z_a\), so that the cocycle \(x\) in the lemma
is fixed. On each part take the sign including the desired linear
row terms. Require the bound \(n\eta\) there, where
\(\eta=\delta 2^{-d-1}\), **using the size of the original cell**.
The two bounds add. The constants in (22) only change the overall
sign. The factor involving the old \(z_a\)'s is a weight of modulus
one on \(q\), fixed before \(b\). The term involving \(z_b\) is
the optional multiplier in the degree-twelve lemma.
In either population fewer than \(2^{6k}\) tests are needed per step
for large \(k\), allowing the blocks, \(2^{k-R}\) earlier words,
\(2^{3k}\) coefficient choices, \(2^d\) masks and two parts.

**Unconditional estimate.** By (4) and Markov's inequality the
number failing one test divided by \(Y\) is
\[
 \ll (\log(2Y))^{12}\left(\frac{2t}{n\eta^2}\right)^t+
      Y^{-1/2}(C_0 P_{A_0} Z^{2t})^{C_0}\eta^{-2t}.              \tag{6}
\]
Here and in (4) include the pivot in the prime product if present.
One can use \(n\) on the right even for a smaller part. By (5),
\(2d\le R/2+2\) and \(t=O(k)\),
\[
 n\eta^2/(2t)\gg 2^{R/2+g}k^3\ge 2^{(R+g+L)/2}
\]
for sufficiently large \(k\), absorbing the absolute constant.
The first term is at most \(2^{-16k}k^{O(1)}\).
Also \(2t\log_2(1/\eta)=O(k)\) since \(d\le R\) and
\(\log_2(1/\eta)=d+4+2\log_2 k\). The logarithm of the remaining
loss in the second term is \(O(k+kt)=O(k^2/(g+L))\). Choose \(C_1\)
so that this term too is \(\le2^{-16k}\). The union bound proves
the required exclusion.

**Shorter fixed primes on Dedekind GRH.** Sum the same moment
directly over primes in the right interval meeting only the left
and pivot nonadjacency tests. All-even tuples cost at most
\(Y(2t)^t n^t\). For any other tuple use the quotient in the
degree-twelve lemma for its odd support, adjoining \(i\) with
\(i^2=-1\) and all left and pivot cocycles. The order is at most
\(384\cdot4^{m+1}\), and by (15) the log root discriminant is
\(O(m+\log P_{A_0}+t\log Z)=O(k^2)\). The sign function on the
candidate locus is a class function by (19) and the row formula.
Over each residual transposition left multiplication by the
commutator in the lemma preserves all eligibility tests and flips
the sign when \(e(x(h),v_\sigma)=1\). Its mean is zero, including
with the extra row bit. The only possible ramified primes are
excluded already by the two populations and the intervals.
Thus (3) of [the interval note](THETA_INTERVALS.md#the-analytic-input)
bounds the signed sum by \(\sqrt Y\,2^{O(m)} k^{O(1)}\).
After division as in (6) the second term becomes
\(Y^{-1/2}2^{O(m)}k^{O(1)}\eta^{-2t}\). This time
\(\log_2 Y=O(k)\) suffices. The constants in the polynomial factor
can depend on the fixed choice of \(C_1\).

**All stated cutoffs.** On each complete block (2) follows by
multiplying the split fractions. In either sample ending at \(z\)
or \(2z\) there are at most two partial blocks. Each has ambient
block size \(O(z/(k\log z))\) by the fixed-field prime theorem.
Bound its word count between zero and the whole block's count,
which is \(O(2^{-k})\) times that size. The full sample has size
\(\gg z/\log z\), proving (2) through \(2^{4k}\).
On GRH, beyond this point apply (20)–(21) directly with \(b=k\)
and \(O(\sqrt k)\) fixed vertices of \(O(k)\) bits. Even after
multiplication by \(2^k\) the error is at most
\(2^{-k+O(\sqrt k)} k^{O(1)}\) at the boundary and the bound
decreases thereafter. Unconditionally (20) supplies a separate
large-cutoff range. We do not interpolate through the intervening
gap for that pool.

### Exact uniformity at the counting bound

There is another tradeoff if only the moving height is critical.
One can prescribe a whole finite table by reversing the prime
choice in (19). This also gives numerical bounds valid at small
dimensions. The price is much larger fixed primes.

**Proposition (A prescribed finite table).**
Fix \(m\ge2\) and a list of \(N\ge1\) distinct moving primes in
either population. For each of them prescribe an arbitrary alternating
\(m\)-by-\(m\) matrix of **changes**. One common edgeless pool of
\(m\) vertices, plus the pivot when used, realizes the entire table.
In the pivot case all nonpivot row bits may be set to zero.
Thus the table of actual entries is the requested table up to one
fixed translation. At a step with \(j\) nonpivot
vertices already chosen, let \(d=1\) in the pivot case and zero
otherwise. Set
\[
 n_j=24\cdot 4^{j+d+N} 2^N 4^{jN},\qquad
 P_j=13^d\prod_{q\text{ listed}}q\prod_{a\text{ chosen}}a .
\]
The next vertex can be taken at most
\[
                       (862 P_j n_j)^{310 n_j}.                 \tag{7}
\]

**Proof.** Retain \(F,\zeta_8\), the \(j+d\) vertex cocycles, the
\(N\) quadratic characters used in (18), and in the pivot case
the \(N\) moving vertex cocycles. Include the \(jN\) lifts \(u_{a,q}\)
on the old vertices, using \(x=a_a\) since all their nonpivot row
bits are zero. Equation (18) gives a joint Galois quotient of order
at most \(n_j\). It is unramified outside \(2,431,P_j\).
Choose a residual transposition over the identity on \(\zeta_8\).
All required adjacency tests on the new vertex \(b\) can be made
zero at once by simultaneous evaluation, including the moving
vertices in the pivot case. No further quadratic labels are required.

For each listed \(q\), take inertia \(i_q\) there with its own
quadratic bit set. It fixes \(V\) and all the old fixed cocycles,
and has zero bit on the other quadratic characters. Commuting with
an element \(h\) fixing \(V\) leaves every vertex cocycle zero
on the commutator, including those of the moving vertices. By (18)
it translates the lift column at \(q\) by \((a_a(h))_a\) and no
other column. The old evaluations range over \(V^j\), so (19)
permits arbitrary new entries independently in every column.
The desired Frobenius element therefore exists, and all its
conjugates work. By [Kadiri–Wong, Theorem 1](https://arxiv.org/pdf/2105.14181#page=1)
there is an unramified prime for this class at most the absolute
discriminant to power 310. The field contains \(F\ne\mathbb Q\),
and all listed and earlier primes ramify by the characters or
vertex cocycles. The different bound (15) gives (7). Stability
under later insertions is (16) or (22). This completes the induction.

Take \(m\) least with \(\binom m2\ge k\) and the first \(N=2^k\)
primes of the chosen population. Prescribe each \(k\)-bit string
once on any \(k\) positions. At the last prime, the cumulative
sample is **exactly uniform**, also for the absolute readings.
In particular one can take the entire upper triangle for triangular
\(k\). The fixed-field prime theorem gives moving height
\(k+\log_2 k+O(1)\) bits, optimal up to an additive constant.
The fixed bit lengths from (7) are at most \(2^{O(k2^k)}\) since
each step multiplies the current log product plus \(\log(862 n_j)\)
by at most \(1+310 n_j\), and \(\sum_{j<m}\log n_j=O(k2^k)\).
More generally cycle the words through any longer list. In every
consecutive segment of length \(r\) the count of each word differs
from \(r/2^k\) by less than one. This construction fixes the finite
list first and makes no such discrepancy claim past it.

### Effectivity and scope

The bounds are existence estimates with effective constants.
Enumeration suffices. Test the graph by the cubic descent, the
moving populations by Frobenius, and the changes by (19).
For the latter one can enumerate finite Galois quotients and
cocycles for (18), keeping an induced Selmer lift of the specified
class. The quotient for one lift has degree at most 192 and the
support and different bounds above. The projection and cocycle
equations are finite, and Kummer membership over the quadratic
field need only be tested at the bad, dyadic, infinite and ramified
places. For example, on a local elliptic curve enumerate points
in each residue disk to increasing precision until their Kummer
images span the known local dimension. The images are locally
constant, separable division by two gives the cocycles, and the
dimension follows from the local index of doubling. Equivalently
one can test local solubility of the corresponding smooth projective
coverings by lifting smooth local points and ruling out solutions
by compactness in the insoluble case. The singleton lift theorem
guarantees termination. Use of the change as a message only needs
this evaluation. For absolute entries on pair planes the bit is
one exactly when the image of four-Selmer is zero, a finite descent
test. On the full form one can also use Definition 3.2 for
the four-torsion sequence directly. Choose a cochain lift through
multiplication by two and enumerate a primitive of its differential
cupped with the other class in \(\overline{\mathbb Q}^{\times}\).
The definition guarantees existence, and continuous cochains factor
through finite quotients with values in number fields. Outside the
finite support of the curves, the quotient ramification, two and
the values' nonunit places, unramified local lifts and unit cochains
give zero invariant. At the remaining places use local Kummer lifts
and the ordinary local Brauer invariant. The simultaneous tests in
the construction already allow every reference offset. Checking every block is
finite and can be part of the search. No efficient running time or independent arithmetic replay
is asserted.

### A finite pivot example

With pivot 13 and vertices \(137,181,269\), take all three pairs
in lexicographic order, least significant first. For each pair
\(a,b\) use the four-factor probe \(c(13abq)/8\bmod2\). The three
probes use their own twists. The [pivot comparison](THETA_INTERVALS.md#the-original-transposition-family)
identifies these with actual pairing entries using the manuscript's
ordinary comparison. Here are all counts in word order 0 through 7.

| Cutoff | Pivot sample | Counts |
|---:|---:|---|
| 1024 | 21 | 2, 3, 1, 6, 3, 0, 3, 3 |
| 2048 | 37 | 5, 5, 3, 6, 5, 0, 6, 7 |
| 4096 | 69 | 10, 9, 5, 9, 10, 7, 10, 9 |

The first witnesses are \(43,251,331,107,31,2111,67,83\).
Run the [checker](replay/check_pairing_heights.py) from the root
with SageMath 10.9 and g++ 13.3.0.

~~~sh
sage -python research/combinatorics/replay/check_pairing_heights.py
~~~

The internal run checked 147 pair coefficients including the
nonadjacency and pivot tests, and all 207 probe coefficients,
by the [lattice counter](replay/check_pfaffian_coefficients.py).
Separately it enumerated the 192 abstract lift states in (18).
For either value of the quadratic character the 24 states over
transpositions with soluble local equation give twelve ones.
It checks commutator translation, both choices of local solution,
conjugation and restriction to the stabilizer. These are finite
algebra and coefficient controls. They do not compute global
Selmer lifts, verify the ordinary comparison or prove (2).
