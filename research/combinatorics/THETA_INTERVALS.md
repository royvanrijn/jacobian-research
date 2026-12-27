# How large must the primes be in the 431 graph?

Any nonempty parity of edges to a new vertex is read in **one
degree-24 field**. Its root discriminant is at most twice the square
root of the product of 431 and the primes in that parity. Consequently
a single interval of primes of at most \(2h+O(\log h)\) bits suffices
for every pattern on any \(h\) vertices in the interval.

There is a gain if we choose the vertices. We can fix a pool of at most
\(6h\) primes of \(O(h)\) bits before seeing a binary code or its length.
Every word of every code of dimension at most \(h\) then has a moving
prime of **\(h+2\log_2 h+O(1)\) bits**, with the original squarefree
coefficient test. This matches the leading constant in the counting
lower bound. The smaller interval for the moving prime is chosen first.
We construct the data primes to split it successively, while imposing
their mutual nonadjacency. The [same pool](#one-pool-for-all-larger-cutoffs)
also gives relative error of order at most \(1/h\) for every cutoff
from \(2^{h+40}h^7\) onwards.

We use the imported Dedekind ERH theorem in the
[analytic input below](#the-analytic-input). The graph counts only use
the Selmer description. The coefficient interpretation also uses the
internal ordinary comparison at 431 through the [matching rule](THETA_GRAPH.md#reading-the-full-graph).

## A single parity field

Put \(E=[1,-1,1,-9,-8]\), \(V=E[2]\), \(F=\mathbb Q(V)\). Use the
[Selmer graph](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
on \(\mathcal P=\{p\text{ odd prime}:(p/431)=-1\}\), with
\(\mathcal P_i\) denoting the part congruent to \(i\bmod 4\).
Recall the inputs from that proof. The residual image is \(S_3\),
with sign field \(\mathbb Q(\sqrt{-431})\). For each \(p\in\mathcal P\)
there is a class \(a_p\in H^1(\mathbb Q,V)\) ramified at \(p\) and
satisfying the base Kummer conditions everywhere else. At a different
vertex \(q\), its unramified value in the binary line
\(V/(\mathrm{Frob}_q-1)V\) is the edge \(A_{pq}=A_{qp}\).

**Lemma (Degree and exact discriminant of a parity field).**
For nonempty finite \(T\subset\mathcal P\) let \(P_T=\prod_{p\in T}p\)
and take a cocycle \(c_T\) representing \(\sum_{p\in T}a_p\).
The field \(H_T\) cut out by \(g\mapsto(c_T(g),\bar\rho(g))\), where
\(\bar\rho\) is the action on \(V\), has group
\(V\rtimes S_3\simeq S_4\). With absolute discriminants,
\[
 D_{H_T}=2^{24\eta_T}(431P_T)^{12},\qquad
 [H_T(i):\mathbb Q]=48,\qquad
 D_{H_T(i)}=2^{48}(431P_T)^{24}.                              \tag{1}
\]
Here \(i^2=-1\), and \(\eta_T\) is one if the class is ramified
at two, zero otherwise. On transpositions of the residual group the
parity is zero on affine maps having a fixed point and one on those
having none. These alternatives have equal size, also after fixing
any compatible cyclotomic action.

**Proof.** Changing the cocycle by a coboundary conjugates the map by
a translation. Inertia at each \(p\in T\) contributes a nonzero
translation, since \(F\) is unramified there and all other summands
are unramified. The translation kernel over \(F\) is \(S_3\)-stable,
so it is all of the irreducible plane \(V\). The action on its four
points is faithful and the order is 24. For a residual transposition
\(\sigma\), the map \(x\mapsto\sigma x+v\) has a fixed point exactly
when \(v\in(\sigma-1)V\), with two choices of \(v\) on either side.
The two types are transpositions and four-cycles in \(S_4\).
The only nontrivial abelian quotient of \(S_4\) is sign, which already
comes from \(F\). Thus the intersection with any cyclotomic field is
at most the sign field, and all four translations are still available.
In particular \(\mathbb Q(i)\) is disjoint.

For the local calculation use the [base descent](../arithmetic/HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
in \(K=\mathbb Q(y)\), \(y^3-y-8=0\). Write \(z\) for the norm-square
class representing the sum in \(K^\times/K^{\times2}\). Over \(F\)
our extension adjoins the square roots of its three conjugates.
Indeed the permutation module of the three roots is the direct sum
of the constant line and the even-sum plane \(V\). Choosing the three
square roots with rational product gives precisely the even sign
changes for the restricted cocycle. This also describes its local
restrictions.

* At \(p\in T\) inertia is nontrivial and contained in \(V\). It is
  tame, hence cyclic of order two. All other odd primes away from
  431 are unramified.
* At 431 the base condition gives even valuations in both factors
  of \(K\) by the descent. Thus over \(F\) the extra square roots
  are unramified there. The cubic field has discriminant \(-431\),
  so its normal closure has transposition inertia there (one simple
  root and a ramified quadratic pair).
* At two \(F\) splits completely. The base condition gives even
  valuations in all three components, so only square roots of
  dyadic units occur. A unit \(1\bmod4\) gives the trivial or
  unramified extension, by the squareclasses \(1,5\bmod8\).
  A unit \(3\bmod4\) gives a ramified quadratic extension of
  discriminant exponent two. Indeed translating its square root
  by one gives an Eisenstein polynomial with derivative twice a
  unit at the root. Two such units have product \(1\bmod4\).
  Over the unramified part the same Eisenstein calculation applies.
  Thus \(\eta_T\) detects whether any odd part is \(3\bmod4\).
  Adjoining \(i\) forces this ramification and adds no odd ramification.

For a Galois field of degree \(n\), a local different exponent \(a\)
at ramification index \(e\) contributes \(na/e\) to the rational
discriminant exponent, by taking norms at all places over the prime.
Here \(a=1\) at each tame ramified prime and \(a=2\) at two when
ramified, always with \(e=2\). This proves (1).

Set \(H_\varnothing=F,\ P_\varnothing=1\). For every \(T\), including
the empty set, and \(m\ge1\), put \(L=H_T(\zeta_m)\). Then
\[
 [L:\mathbb Q]\le d_m=24\varphi(m),\qquad
 \frac{\log D_L}{[L:\mathbb Q]}\le
 R_m(T):=\log(2m\sqrt{431P_T}).                                \tag{2}
\]
In fact the relative different divides \(m\mathcal O_L\). The
derivative of the minimal polynomial of \(\zeta_m\) over \(H_T\)
at this root is a multiple of the different and divides
\(m\zeta_m^{m-1}\), by factoring \(X^m-1\) over the integers of
\(H_T\). For the first divisibility, the trace dual of the full
integer ring is contained in the trace dual of the power basis
order, the latter being that order divided by the derivative
(by Lagrange interpolation). Take norms in the tower. In particular
there is no dependence on the height of a chosen cocycle representative.

## The analytic input

Use [Grenié–Molteni, Corollary 1.2, second inequality](https://sites.unimi.it/molteni/research/papers-pdf/44-molteni-An_explicit_Chebotarev_density_theorem_under_GRH.pdf#page=3)
and the definition of \(\pi_C\) on p. 1. For a finite Galois extension
\(L/\mathbb Q\) of degree \(n\), a conjugacy class \(C\) of fraction
\(\rho=|C|/n\), and \(x\ge2\), their estimate on Dedekind GRH is
\[
 \left|\rho^{-1}\pi_C(x)-\int_2^x\frac{du}{\log u}\right|
 \le\sqrt x\left[
 \left(\frac1{2\pi}+\frac3{\log x}\right)\log D_L+
 \left(\frac{\log x}{8\pi}+\frac1{4\pi}+\frac6{\log x}\right)n\right].
                                                                    \tag{3}
\]
Here only unramified rational primes are counted. The factor \(\rho\)
on restoring the count matters when summing classes.

We import [OpenAI, Theorem 1.1, revision 0a7d702ba75d](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf),
as in the [existing ERH input](../foundations/extended-geometry/CM_NEWTON_MOVING_SQUARECLASS_SIEVES.md#arithmetic-inputs-and-their-scope).
The theorem covers every number field. In [Sutherland's verification record](https://math.mit.edu/~drew/erh/), the checked declaration
\(\mathrm{OAI.NumberTheory.ERH.extended\_riemann\_hypothesis}\)
quantifies over continuations holomorphic off 1 agreeing with the
Dedekind series to the right of 1. Taking the classical continuation
gives exactly the critical-strip assertion for (3). The record includes
the 12 December checks and the isolated 24 December 2026 rerun.
Only this Dedekind assertion is needed. There is no Artin holomorphy
assumption, local Lean replay or formal verification of this application.

## Uniform counts and a common interval

All unmarked logs are natural. Take \(z\ge e^4\), \(m\ge1\) and a
reduced class \(a\bmod m\), with \((a/431)=-1\) required if \(431\mid m\).
For a finite set \(S\subset\mathcal P\) let the sample consist of
\[
 q\in\mathcal P\setminus S,\quad z<q\le2z,\quad q\equiv a\bmod m.
\]
Write \(x_S(q)=(A_{pq})_{p\in S}\). Define
\[
 \delta_m=\frac{1+\mathbf1_{431\mid m}}{2\varphi(m)},\qquad
 M=\delta_m\int_z^{2z}\frac{du}{\log u},\qquad
 \epsilon=\frac{4d_m\log(2z)}{\sqrt z}
                \big(R_m(S)+\log(2z)\big).                       \tag{4}
\]

**Theorem (Uniform linear readings).**
For any binary linear map \(B\) of rank \(b\)
from \(\mathbb F_2^S\), with arbitrary output length, let \(N_w\) count \(Bx_S(q)=w\).
There are no outputs off the image. On the image,
\[
 \left|N_w-2^{-b}M\right|\le M\epsilon,\qquad
 \sum_{w\in\operatorname{im}B}(N_w-2^{-b}M)^2\le M^2\epsilon^2.   \tag{5}
\]
Every word occurs if \(2^b\epsilon<1\). If \(\epsilon<1\), the
total variation distance between the induced word law for a uniformly
sampled prime and the uniform law on the image is at most
\(2^{b/2}\epsilon/(2(1-\epsilon))\). In particular uniform relative
asymptotics hold whenever \(2^b\epsilon=o(1)\). These tests allow
the modulus, primes, dimensions and map all to vary.

**Proof.** For \(T\subseteq S\), sum
\((-1)^{\sum_{p\in T}A_{pq}}\) over the sample, calling the sum \(U_T\).
Use \(H_T(\zeta_m)\) separately for each \(T\). The compatible
transpositions and cyclotomic action occupy fraction \(\delta_m\)
of its group. Indeed the sign field is cyclotomic of conductor
431, so it lies in \(\mathbb Q(\zeta_m)\) precisely for \(431\mid m\)
(use ramification for necessity). Otherwise half the residual elements
above the specified action are transpositions. The signed function
on this set has average zero there for \(T\ne\varnothing\), by the
lemma. For \(T=\varnothing\) use the constant one there.

For \(x=z,2z\) the coefficients of \(\log D_L,n\) inside the brackets
in (3) are at most \(1,\log(2z)\), respectively. Sum the errors
weighted by the fractions of the classes in the set. By (2) the
two endpoints together cost at most
\[
  (1+\sqrt2)\delta_m d_m\sqrt z\,(R_m(S)+\log(2z)).
\]
Ramified primes are confined to \(2,431,T\) and the divisors of \(m\),
already excluded. Some members of \(S\setminus T\) may have been
counted. Deleting these costs at most \(|S|\le2R_m(S)\), absorbed
in (4) since \(\delta_m d_m\ge12\) and \(M\ge\delta_m z/\log(2z)\).
Thus
\[
        |U_T-\mathbf1_{T=\varnothing}M|\le M\epsilon.            \tag{6}
\]

Each character on the image pulls back to one parity, nonempty
unless the character is trivial. Walsh inversion averages these
\(2^b\) signed counts with coefficients of magnitude \(2^{-b}\).
This proves the first inequality without loss in the absolute
error. Parseval gives the second. Centering instead at the sample
mean per word can only reduce the sum of squares. Apply Cauchy–Schwarz
and use \(U_\varnothing\ge M(1-\epsilon)\). This includes rank zero.
The [earlier Walsh argument](../arithmetic/HECKE_GROWING_PAIRINGS.md#revealing-one-row)
concerns a different graph of second pairings. Here (6) comes directly
from the sum of the singleton classes.

For example, given an arbitrary prefix, double \(z\) starting at
\(64\) until \(2^b\epsilon<1\). This terminates by (4). Start above
the prefix if increasing order is required. Taking \(B=I\) gives
an explicit interval containing every extension. It is also possible
to bound both sides of the construction at once.

**Corollary (A common interval for arbitrary prefixes).**
For \(h\ge1\) put \(Z=2^{2h+64}h^6\). For any set of at most \(h\) vertices \(\le2Z\),
every pattern occurs in \((Z,2Z]\) in each of \(\mathcal P_1,\mathcal P_3\).
In particular all labelled graphs on \(h+1\) vertices occur there,
with either residue prescribed per vertex.

Indeed for \(m=4\), \(d_m=48\), \(\delta_m=1/4\). Whenever
\(\log(2z)\le48h\), \(z\ge e^4\) and there are at most \(3h\)
old vertices \(\le2z\), (4) gives
\[
 \epsilon\le 2^{21}h^3/\sqrt z,                                \tag{7}
\]
since \(R_4(\varnothing)<6\) and
\(192\cdot48\cdot(6+3\cdot48+48)<2^{21}\).
For \(Z\) the log condition follows directly at \(h=1\) and from
\(\log h\le h\) for \(h\ge2\). Thus \(\epsilon\le2^{-h-11}\).
Expose the vertices one at a time, deleting the previous ones as
in (6). For increasing order use the successive intervals for
\(h=1,2,\ldots\), taking the first vertex from the first interval
and the second from the second. These intervals are disjoint.

For \(h\ge2\) one can also put the entire
[universal pool](THETA_GRAPH.md#one-varying-prime) and all the
moving primes in this same interval. Take \(h\) nonadjacent data
primes in \(\mathcal P_1\). Apply (5) against just those primes.
Each column has more than \(5h\) representatives of each residue,
since \(N_w\ge Z/(8\cdot 2^h\log(2Z))>5h\). This allows the repeated
auxiliary columns in that construction. A shorter interval for the
moving primes is possible if we allow larger data primes.

## Selecting the data primes by splitting an interval

**Theorem (A prescribed graph with all short witnesses).**
Fix integers \(h\ge2\) and \(0\le s\le h\). Put
\[
 X=2^{h+4s+40}h^2,\qquad Y=2^{6h+4s+64}h^6,\qquad
 Q=\mathcal P_3\cap(X,2X].                                     \tag{8}
\]
For every labelled graph on \(h\) vertices there are distinct data
primes in \(\mathcal P_1\cap(Y,2Y]\) inducing it, such that every
column \(x\in\mathbb F_2^h\) occurs on \(Q\) with frequency between
\[
               2^{-h}\exp(-6\cdot2^{-s})
        \quad\text{and}\quad
               2^{-h}\exp(6\cdot2^{-s}).                         \tag{9}
\]
Frequency here is the count divided by \(|Q|\). The data primes
can depend on the interval. This is a choice theorem, with a different
quantifier from the common interval corollary.

**Proof.** With empty prefix at \(X\) we have
\(\log(2X)\le20h\) and \(\epsilon\le192\cdot20\cdot26\,h^2/\sqrt X
<1/2\) by (4), using \(h2^{-h/2}\le2\). Thus
\[
              |Q|\ge X/(8\log(2X))\ge 2^{32} h 2^{h+4s}.
\]
At \(Y>2X\), \(\log(2Y)\le48h\), so for any set of at most \(3h\)
vertices \(\le2Y\), (7) gives
\[
                   \epsilon\le E_*:=2^{-3h-2s-11}.               \tag{10}
\]

Suppose \(j<h\) data primes have been chosen. Put \(k=h-j\).
The current columns partition \(Q\) into \(2^j\) cells.
At this step insist that each cell of size \(n\) split into two
parts of sizes between \((1-\delta_k)n/2\) and \((1+\delta_k)n/2\),
where
\[
        \delta_k=2^{-1-s-k/4},\qquad D_k=\log_2\delta_k^{-2}
                         =2+2s+k/2 .
\]
Since \(\sum_{k\ge1}\delta_k<3\cdot2^{-s}\) and
\(|\log(1\pm u)|\le2u\) for \(0\le u\le1/2\), the accumulated
loss is at most the factor in (9). In particular, assuming all
earlier splits succeeded, every current cell has
\[
           n\ge e^{-6}|Q|2^{-j}\ge32h\,2^{k+4s}.                  \tag{11}
\]

Choose a candidate \(p\) uniformly in \(\mathcal P_1\cap(Y,2Y]\)
outside the previous data primes, **conditioned** on the \(j\) edges
demanded by the given graph. The denominator is at least
\(M(2^{-j}-E_*)\) by (5) at \(Y\). For any nonempty
\(U\subseteq Q\) of size at most \(2h\),
\[
 \left|\mathbb E_p\prod_{q\in U}(-1)^{A_{pq}}\right|
                   \le 2^{j+1} E_*.                              \tag{12}
\]
Indeed reverse the edges by symmetry and expand the \(j\) conditions
on \(p\) in Walsh characters. Every term still uses all of \(U\),
disjoint from the previous data. Apply (6) to the union of those
data and \(U\), of size at most \(3h\). None of \(U\) is a candidate.
The coefficients have total absolute value one, and division by
the lower bound for the denominator gives (12).

For a cell \(C\) of size \(n\), set \(W=\sum_{q\in C}(-1)^{A_{pq}}\).
Take \(r=\lceil(j+2)/D_k\rceil\), so \(1\le r\le h\). In the
expansion of \(W^{2r}\) a tuple with all multiplicities even is
covered by a pairing of its positions. There are at most
\((2r)^r n^r\) such tuples. Every other tuple leaves a nonempty
odd support to which (12) applies. Hence
\[
 \Pr(|W|>\delta_k n)
 \le \left(\frac{2r}{n\delta_k^2}\right)^r
              +2^{j+1}E_*\,2^{rD_k}
 \le 2^{-j-2}+2^{-j-6}.                                        \tag{13}
\]
Indeed (11) gives \(n\ge 2r\,2^{2D_k}\), and
\(j+2\le rD_k\le j+2+D_k\le h+4+2s\). The sum of (13) over
\(2^j\) cells is below one. Some candidate therefore makes all
the required splits, even at the last step. This proves (9).
Varying the moment order keeps the exponent in the second term
linear in the dimension even for the more precise early splits.

## Codewords and the cost of the encoding

**Corollary (A universal pool with a short moving prime).**
With \(h,s,X,Y,Q\) as in (8) choose at most \(6h\) primes of
\(\mathcal P_1\cap(Y,2Y]\), before the code, length or word.
For every labelled binary linear code of length \(l\) and dimension
\(b\le h\), products \(M_1,\ldots,M_l\) of \(2h-1\) distinct pool
primes each can be chosen so that
\[
  W(q)=\left(2^{-h}c(M_jq)\bmod2\right)_{j=1}^l
\]
takes only codewords and takes each word on a fraction of \(Q\)
between \(2^{-b}\exp(-6\cdot2^{-s})\) and
\(2^{-b}\exp(6\cdot2^{-s})\). Here \(c\) denotes the coefficients
of the [level-1724 form](CODE_THETA.md#the-form-and-the-uniform-identity).
In particular, \(s=0\) gives \(q\le 2^{h+41}h^2\).
Taking \(s=\lceil\log_2 h\rceil\) gives \(q\le 2^{h+45}h^6\)
with relative error \(O(1/h)\) simultaneously for every word and code.

**Proof.** Choose the empty edge set on the \(h\) data primes in
(9). By (5) and (10), each column against these data occurs more
than \(5h\) times among the remaining \(\mathcal P_1\) primes in
\((Y,2Y]\), by the same lower bound as at \(Z\). Use
[the determinant construction](THETA_GRAPH.md#one-varying-prime)
with these primes. To recall why it works, \(5h-1\) binary vectors
can meet each hyperplane in a spanning set. For independent uniform
columns, the probability of missing some hyperplane minus a subspace
of codimension one in it is at most
\((2^h-1)(2^{h-1}-1)(3/4)^{5h-1}<1\).
Realize that list and one zero column on distinct auxiliary primes.
For each nonzero \(v\), take \(h-1\) columns spanning \(v^\perp\),
and for zero take the extra zero and any \(h-2\) list entries.
The selected primes together with all \(h\) data primes give \(M_v\).

Each matching pairs every data prime across to the other side.
Thus the coefficient bit for \(M_v q\) is the binary determinant
of the selected columns completed by \(x(q)\), namely \(v^t x(q)\).
The index is squarefree and \(3\bmod4\). Take the products for the
columns of a generator matrix padded to height \(h\), allowing
repetitions between products. Each word has \(2^{h-b}\) input
columns, giving the bounds by (9), including the zero code and
empty length. For any one fixed pool the limiting density still
comes from (5). The construction with \(h=2\) covers dimension one
even with zero coordinates.

More generally, (5) applies directly to the
[matching expansion at a moving prime](THETA_GRAPH.md#one-varying-prime)
on arbitrary old sets, using the rank of the resulting map. For
[the four-prime cut test](THETA_CUTS.md#one-comparison-per-edge)
on \(k\) layers of a graph on \(n\) vertices with \(c_0\) components
the rank is \(k(n-c_0)\), by the constant kernel per component and
layer. For finite layers the required graph with centre 17 can be
built by the common interval corollary with \(h\ge kn+1\), including
17 in each prefix. Apply (5) with \(S\) the array entries and
\(m=4,a=3\). A proper-colouring event, viewed as a set of cut tuples,
has absolute frequency error at most the total variation bound.
This does not require estimating each summand in a Tutte expansion.

**Proposition (Counting lower bounds).**
For a fixed decoder whose only word-dependent input is a prime,
some word in a dimension-\(b\) code requires at least \(b+\log_2 b-O(1)\) bits
for \(b\ge1\). For all labelled graphs on \(n\) vertices encoded
by an ordered tuple of \(n\) primes with a fixed reading rule, the
worst-case total is \(\Omega(n^2)\) bits. For a common pool, the
code-dependent description alone takes at least \(b(l-b)\) bits
in the worst case over labelled codes of dimension \(b\) and length \(l\).

**Proof.** There must be \(2^b\) distinct primes. Up to \(2^B\) there
are \(O(2^B/B)\). Indeed primes in \((2^{j-1},2^j]\) divide
\(\binom{2^j}{2^{j-1}}\le 2^{2^j}\), giving \(O(2^j/j)\) for
\(j\ge2\), and summing gives the claim. Inverting proves the first
bound. Likewise there are \(2^{\binom n2}\) graphs. A common cap
of \(B\) bits per vertex forces \(B\ge(n-1)/2+\log_2 n-O(1)\).
Even allowing variable lengths, at most \(2^{2t+n}\) ordered
tuples have total bit length at most \(t\), by encoding each length
in unary followed by the digits. The common interval construction
therefore has optimal order of total length.

The \(2^{b(l-b)}\) matrices \([I_b\mid D]\) have distinct row
spaces, giving the last assertion even with the information
positions fixed. Conversely, after the pool is shared, products
can be specified by \(6h\)-bit masks per label. With \(h=\max(2,b)\)
this has optimal order for \(1\le b\le l/2\). The pool itself
uses \(O(h^2)\) bits and each full coefficient index is bounded by
\((2Y)^{2h-1}2X\). These costs are separate from the moving
prime. The lower bounds neither force quadratic storage for a
universal pool alone nor determine the second term for the shortest
possible witness. No efficient search or evaluation algorithm is
asserted.

## One pool for all larger cutoffs

**Corollary (A single pool for every larger cutoff).**
For \(h\ge2\) the short witness and uniformity for larger samples can be
obtained with **the same pool**. Put
\[
 X_0=2^{h+40}h^2,\qquad A=2^{h+40}h^7,\qquad
 Y'=2^{6h+104}h^{18}.
\]
One pool of at most \(6h\) primes in \(\mathcal P_1\cap(Y',2Y']\) gives (9)
on \(Q(X_0)=\mathcal P_3\cap(X_0,2X_0]\) with \(s=0\) for the
data columns. Simultaneously, for **every real \(z\ge A\)** each
word of every encoded code of dimension \(b\le h\) has relative frequency
\[
                2^{-b}(1+O(1/h))                               \tag{14}
\]
both up to \(z\) and in \((z,2z]\) among \(\mathcal P_3\). The
constant is absolute. One may also prescribe any graph on the data
when proving the column counts. The code application uses the empty
graph on these vertices.

**Proof.** Put \(Q(z)=\mathcal P_3\cap(z,2z]\) and write \(L=\lceil\log_2 h\rceil,\ g=6+2L\).
In addition to \(Q(X_0)\), make a list of samples as follows.
Take \(\mathcal P_3\) up to \(A\), then its part in each
\((u,2u]\) for \(u=A,2A,4A,\ldots\) with \(u\le Y'\).
Split each of these sets in increasing order into \(h\) blocks
whose counts differ by at most one. Require (9) with \(s=L\)
on each block. There are at most \(2^g\) samples altogether,
since \(\log_2(Y'/A)=5h+64+11\log_2 h\le48h\).
Overlap with the extra sample \(Q(X_0)\) is harmless.

For \(z\ge A/2\), (4) at empty prefix gives
\[
             \frac{z}{8\log(2z)}\le |Q(z)|\le\frac{3z}{8\log z}.
\]
Indeed \(\log A\le20h\) gives \(\epsilon<1/2\) at \(A/2\) as at
\(X_0\), and the bound decreases when \(\log(2z)>4\).
The initial sample contains \(Q(A/2)\). Thus every block has
size at least \(A/(16h\log A)-1\ge 96e^6h\,2^{h+4L}\),
using \(2^L\le2h\). The extra sample satisfies this last bound
with \(L\) replaced by zero.

Run the splitting proof with the corresponding \(s\) for each
sample, using \(r=\lceil(j+2+g)/D_k\rceil\le3h\) in each cell.
In (11) replace 32 by 96. This still gives \(n\ge 2r\,2^{2D_k}\).
For (12) one needs at most \(7h\) old primes, all at most \(2Y'\).
The estimate (7) still holds with \(7h\) in place of \(3h\), since
the log product in \(R_4\) has coefficient \(1/2\) and
\(192\cdot48\cdot(6+7\cdot48/2+48)<2^{21}\).
Here \(\log(2Y')\le48h\), using \(\log h\le h/e\). Thus in (10)
we can use
\[
        2^{21}h^3/\sqrt{Y'}=2^{-3h-31}h^{-6}
                        \le2^{-3h-11-2L-2g}.
\]
Since \(j+2+g\le rD_k\le h+4+2s+g\), (13) is now bounded by
\(2^{-j-g-2}+2^{-j-g-6}\). The union bound over all samples and
cells still succeeds. Choose the auxiliary primes as before.

For \(A\le z\le Y'/2\), either sample in (14) consists of whole
blocks and at most two partial blocks. Each boundary block has
size \(O(z/(h\log z))\) by the displayed counts (for the initial
set use the elementary prime upper bound above). The total sample
size is \(\gg z/\log z\), using \(Q(z/2)\) for the cumulative
count. The count of any given word on a partial block lies between
zero and its count on the whole block, which is \(O(2^{-b})\)
times the block size. This gives (14), since the complete blocks
have relative error \(O(2^{-L})\) by (9) and the equal fibres.
For \(z\ge Y'/2\) apply (5) directly on \((z,2z]\) against the data.
For this fixed prefix the bound in (4) decreases with \(z\) here.
At \(Y'/2\) it is at most \(\sqrt2\) times the bound at \(Y'\)
just obtained. Thus even after multiplying by \(2^h\) the error
is \(O(1/h)\), including upon normalizing by \(|Q(z)|\).
For a cumulative count above \(Y'/2\), halve the endpoint until
it is in \((Y'/4,Y'/2]\) and combine the disjoint samples.
This proves both estimates.

## Comparison and checks

[Li, Lemma 2.1 and §4](https://hexagonmath.org/pdf/2611.01475v1)
uses Walsh second moments and character sums for Legendre signs
with varying prime modulus. [Berg, Theorem 1 and §5](https://hexagonmath.org/pdf/2611.01518v1)
uses factorial moments for random translates in a finite field.
Those are comparisons for the distinction between an arbitrary
prefix and a well-chosen one. Here the signs are affine Frobenius
tests. The proof of (13) varies a data prime against a whole cell of
candidate witnesses, with a prescribed graph on the data. Neither
comparison is an input to the bounds. No priority claim is intended.

A small example has data \(13,73,137,829,941\), mutually nonadjacent.
Every one of the 32 columns occurs among the 109 primes of
\(\mathcal P_3\) in \((4096,8192]\), with counts from one to eight.
Sixteen auxiliary primes below 4096 suffice to implement all
32 linear functionals, including zero.

Run the [exact checker](replay/check_theta_intervals.py) from the root
with Python 3.12.3 and PARI/GP 2.15.4.

~~~sh
python3 research/combinatorics/replay/check_theta_intervals.py
~~~

It uses [the cubic routines](../arithmetic/hecke-slice-profiles/replay/check_selmer_line.py)
to form the [singleton representatives](../arithmetic/HECKE_RADO_VALUES.md#exact-examples-without-the-general-bsd-assumption)
and their products \(z\). If the conjugates have elementary symmetric
functions \(a,b,P_T^4\), the four signed sums of their square roots
with product of the signed roots \(P_T^2\) satisfy
\[
           t^4-2at^2-8P_T^2t+a^2-4b=0 .
\]
This follows by multiplication. Adding the first sum to each of
the other three recovers twice the signed roots, with one choice
of signs and ordering. Their squares generate the normal closure
since \(z\) is nonrational by its valuation parities above a support
prime. Thus this quartic splits in exactly \(H_T\). Away from its
polynomial discriminant, the number of roots modulo a fresh vertex
is two for parity zero and zero for parity one.

The internal run checked all 31 splitting fields and their composita
with \(\mathbb Q(i)\) by exact number-field discriminants. Sixteen
of the 31 fields ramify at two. All 3,379 root counts agreed with
the parities from the separate edges, with no excluded reductions.
The checker also tests all 32 determinant readings on the 109 columns.
These are finite controls. They do not prove the uniform estimates
or independently verify the theta identity.
