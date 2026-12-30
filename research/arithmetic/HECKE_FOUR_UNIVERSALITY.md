# How many bits does a second-pairing graph need?

Every labelled graph on \(m\ge1\) vertices can be read from \(m\) increasing
primes of at most
\[
                        4m+2\log_2 m+O(1)
\]
bits each. All the primes can lie in one dyadic interval chosen before
the graph. This bound uses the imported Dedekind ERH theorem. The
[quarter-law estimates](HECKE_FOUR_QUARTER.md) alone give \(O(m^2)\)
bits. Both bounds allow an additional colour for a missing incidence.

The key is to average the **square** of a sum over any set of old
vertices. We can then restrict the new vertex to any candidate set,
even one chosen using earlier second pairings. Only triples of old
vertices enter the prime estimates. Section 4 also counts copies, with
relative error tending to zero a little above the stated bit bound.

## 1. The graph and the bounds

Use \(E_D=[1,-1,1,-9,-8]^{(D)}\), the
[Selmer graph](HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
with incidences \(A_{pq}\) and marked classes \(a_p\), and the first
and second Cassels–Tate forms \(B_D,B_D^{(2)}\) in binary notation.
Take \(d=-7\cdot13\), \(x=a_7,\ y=a_{13}\). For either fixed
\(\tau\in\mathbb F_2\) take the vertex set
\[
 U=\{p\ne13\text{ prime}:p\equiv1\bmod4,\ (p/431)=-1,\
     A_{7p}=A_{13p}=0,\ B_{dp}(x,y)=\tau\}.
\]
As in [the countable graph, Corollary 7](HECKE_FIXED_FOUR.md#9-a-graph-on-one-set-of-primes),
\(A_{7,13}=B_d(x,y)=0\). The insertion identity gives
\(B_{dpq}(x,y)=\tau+\tau+B_d(x,y)=0\) for distinct \(p,q\in U\).
Use the following symmetric colouring.

| Colour | Test | Density parameter \(\pi_c\) |
|---|---|---|
| \(*\) | \(A_{pq}=0\) | \(1/2\) |
| \(1\) | \(A_{pq}=1,\ B^{(2)}_{dpq}(x,y)=1\) | \(1/4\) |
| \(0\) | \(A_{pq}=1,\ B^{(2)}_{dpq}(x,y)=0\) | \(1/4\) |

For both binary colours the two-Selmer group is exactly
\(\langle x,y\rangle\) with zero first form. At \(1\) the rank is
zero and the two-primary Tate–Shafarevich group is \((\mathbb Z/4)^2\).
At \(0\) the plane lifts to eight-Selmer, with no assertion of a finite
stopping height. These are the [successive lifting rules](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group).
At \(*\) the graph kernel has dimension four. We make no second-form
test there. In particular a graph in the sense of Corollary 7 uses
\(1\) on edges and **\(0\) on every nonedge**.

**Theorem 1 (Ordered universality).**
For \(m\ge1\), every assignment of the three colours to the pairs of
\([m]\) occurs on \(p_1<\cdots<p_m\) in \(U\cap(X,2X]\) whenever

* \(X\ge \exp(Cm^2)\), using the averaged Chebotarev input alone, or
* \(X\ge C'16^m m^2\), using Dedekind ERH as in Section 2.

The constants are independent of \(m\), the assignment and the type.
The empty pattern requires no primes. The same conclusions hold for
a prescribed rectangular array on \(r\) rows and \(s\) columns in the
[two matched sets of Theorem 4](HECKE_FIXED_FOUR.md#7-every-finite-pattern-with-one-varying-prime)
with a fixed base nonedge \(a,b\), including \(13,137\), taking
\(m=\max(r,s)\) and constants depending on the base.

Write \(b_2(m), b_3(m)\) for the least bit caps for all binary and
all ternary prescriptions respectively, with increasing labels in
\(U\) and no interval restriction. The leading constant for each
means the infimum of \(c\) allowing \(cm+o(m)\) bits, equivalently
\(\limsup b_i(m)/m\). Sections 5–6 give
\[
\begin{aligned}
 b_2(m)&\ge (2\sqrt2-2)m+(4-2\sqrt2)\log_2 m-O(1),\\
 \liminf b_3(m)/m&>19/20,\qquad
 b_2(m)\le b_3(m)\le 4m+2\log_2 m+O(1).
\end{aligned}                                                     \tag{1}
\]
The lower bounds use the same ERH input. The coefficient 4 is sharp
for a specific guarantee about continuing a greedy choice from the
moment bounds. Its optimality for arithmetic embeddings is unresolved here.

For comparison, [Alon, Theorem 1.1](https://web.math.princeton.edu/~nalon/PDFS/induniv5.pdf#page=2)
gives an unrestricted induced-universal host of order
\((1+o(1))2^{(m-1)/2}\). In this problem every binary copy must first
be a clique in a specified incidence graph. The growing-list estimates
in [the uniform linear readings theorem](../combinatorics/THETA_INTERVALS.md#uniform-counts-and-a-common-interval)
control that graph, but they do not prescribe the absolute second bits.

## 2. Prime averages on a single vertex set

Put \(I_p(q)=A_{pq}\) and let \(f_p(q)\) be zero on absence and
\((-1)^{B^{(2)}_{dpq}(x,y)}\) on presence. Set \(I_p(p)=f_p(p)=0\).
For a pair of distinct old vertices choose once the ordering and old
lifts of [the comparison lemma](HECKE_FIXED_FOUR.md#3-comparing-two-third-primes).
Use its two-entry test \(D_{pt}\) and pairing \(H_{pt}\), and put
\[
 e_{pt}=I_p I_t\,\mathbf1_{D_{pt}=0},\qquad
 h_{pt}=e_{pt}(-1)^{H_{pt}}=e_{pt} f_p f_t .
\]
Use symmetric entries and zeros on the diagonal or when an incidence
fails. For distinct \(p,t,u\), the finite group averages conditional
on \(q\in U\) are
\[
 \mathbb E_* (I_p,I_p I_t,e_{pt},e_{pt}e_{pu},h_{pt}h_{pu})
               =(1/2,1/4,1/16,1/128,0).                          \tag{2}
\]

Here the quarter law needs a change of base. Its original two sets
lie in opposite residue classes. The following checks justify (2)
and uniformity on the common set.

* The row law gives independent incidences even after requiring
  misses at 7 and 13. Apply [the coding lemma on first pairings in
  a row](../../unpublished/universal-binary-codes/main.tex) (Lemma 8.2)
  with the single old subset \(\{7,13\}\) and the whole specified row.
  Its space is the full plane, so the extra label is fair on each
  row. Thus \(U\) has density \(1/32\) among primes.
* Use \(E_{dp},E_{dt}\), the real comparison field
  \(\mathbb Q(\sqrt{pt})\) and the new twist \(+q\). As in
  [Sections 7 and 9](HECKE_FIXED_FOUR.md#why-the-roles-can-be-reversed),
  the old planes have the same first entry. Over the comparison
  field there is good reduction at \(p,t\), and the twist at two is
  unramified on a good curve. At 7 and 13 the same ramified line
  applies if split, and the twisting unit becomes square if inert.
  At 431 the field splits and \(q\) is a **nonsquare**. The unchanged
  Kummer condition uses multiplicative reduction of discriminant
  valuation one here. Real cohomology vanishes. At \(q\) the two
  nonzero unramified incidences give the same diagonal correction
  to the old lifts. The sole equation on the relaxed kernel equates
  the \(p,t\) coordinates. Thus the comparison identity for \(h\)
  applies with these substitutions.
* The [star translations](HECKE_FIXED_FOUR.md#4-a-random-set-of-comparisons)
  fix the type, since its inputs are \(x,y\) alone. Conditional on the
  incidences, the two tests with centre \(p\) pass independently with
  probabilities \(1/4\) when all three vertices are present. The leaf
  translation at \(t\) reverses the signed product while preserving
  both tests. This gives (2) without treating \(f_p\) itself as a
  Frobenius function.
* For \(J\) of size at most three the
  [bounded-field construction](HECKE_FOUR_QUARTER.md#3-uniformity-for-up-to-three-vertices)
  applies with old support \(\{2,7,13,431\}\cup J\). Indeed the old
  cocycles on the two- and four-dimensional modules are unramified
  elsewhere. For each of the boundedly many candidate pairs the cup
  primitive can be made unramified away from that support by removing
  odd inertia with quadratic characters. On the common kernel of the
  actions and cocycles these primitives add only a bounded number
  of binary homomorphisms, with normal joint kernel by their coboundary
  equations. The remaining refinements use \(q\bmod8\) and one square
  class at each old odd prime. The character comparing \(q\) to a
  reference \(q_0\) in the same cell is \(qq_0\) as before. The
  reference contributes only a constant on the cell. Hence a common
  Galois field for (2) has bounded degree and discriminant at most
  \(X^D\) for some fixed \(D\) when \(J\subset(X,2X]\), by the local
  different bound in the same construction. This includes the fixed
  type tests with \(J\) empty.

Write \(V_X=U\cap(X,2X]\), \(N=|V_X|\asymp X/\log X\).
We use two versions of the averages.

**Averaged estimate.** Delete \(O(X^{1/3})\) vertices to obtain
\(V\), and average uniformly on \(V\). Then (2) holds for every
triple in \(V\) with errors \(O(\eta)\), where
\(\eta=\exp(-c\sqrt{\log X})\). Indeed apply
[Lemke Oliver–Smith, Theorems 1.9 and 6.7](https://arxiv.org/pdf/2405.08383#page=39)
as in the quarter law. Take \(2D\epsilon<1/3\), \(0<\epsilon<1\).
Delete the interval primes dividing any bad discriminant up to
\(X^D\) in the bounded degree range. There are \(O(X^{2D\epsilon})\)
such fields and at most \(D\) such primes per field. Every remaining
bad Galois subfield has only fixed ramification and bounded discriminant.
Both endpoints exceed the required fixed power of \(\log(X^D)\).
The logarithmic lower bound in terms of the bad discriminants and
the separation \(1-\beta\ge1/(40\sqrt{\log X'})\) for exceptional
quadratic fields at either endpoint \(X'\) hold eventually by
finiteness. Conditioning costs a bounded factor. The deletion on the
averaging side and the at most three collisions cost
\(O((X^{1/3}+3)/N)=o(\eta)\).

**Dedekind ERH estimate.** Take \(V=V_X\) without deletions.
Use [the imported ERH theorem and Chebotarev inequality](../combinatorics/THETA_INTERVALS.md#the-analytic-input),
namely OpenAI, Theorem 1.1 at revision `0a7d702ba75d`, and
Grenié–Molteni, Corollary 1.2. The latter already gives (2) with
error \(O(X^{-1/2}\log^2 X)\) by subtracting endpoints. We save one
logarithm by majorizing nonnegative squares with a wider average.

For \(z\ge 4\) put \(T_z(n)=(z-|n-3z/2|)_+\). In any Galois field
\(L/\mathbb Q\) of bounded degree with absolute discriminant \(D_L\),
for a conjugacy class \(C\) of fraction \(\rho_C\),
\[
 \sum_{\mathrm{Fr}_q\in C} T_z(q)\log q
   =\rho_C z^2+O\big(z^{3/2}(\log(2D_L)+\log z)\big),              \tag{3}
\]
over unramified rational primes. To see this, use
[Grenié–Molteni, §2 and §4, p. 8](https://arxiv.org/pdf/1906.01994#page=8)
in arXiv:1906.01994v2. Their integral \(\psi^{(1)}(C;v)\) counts prime
powers with weight \((v-n)_+\Lambda(n)\theta(C;n)\), where
\(0\le\theta\le1\). Their identity following (2.4), (3.10) and Lemma 3.2
gives
\[
 \rho_C^{-1}\psi^{(1)}(C;v)
  ={v^2\over2}-\sum_\rho{\epsilon(\rho)v^{\rho+1}\over\rho(\rho+1)}
                   +a_Cv+b_C+R_C(v).
\]
Here the zeros are those of \(\zeta_L\), \(|\epsilon(\rho)|=1\),
and Lemmas 3.4–3.5 give \(R_C(v)\ll v\log v\) for \(v\ge2\) and
\(\sum_\rho|\rho(\rho+1)|^{-1}\ll\log(2D_L)\) under Dedekind ERH.
Take the second difference at \(z/2,3z/2,5z/2\). The affine terms
cancel, the main term becomes \(z^2\), and the zeros cost
\(O(z^{3/2}\log(2D_L))\). Each prime below \(\sqrt{5z/2}\)
contributes at most \(O(z\log z)\) from higher powers. Ramified
primes cost \(O(z\log(2D_L))\) at exponent one. This proves (3).

Use one probability measure on all of \(U\), with masses proportional
to \(T_X(q)\log q\), independent of the old list. By (3) its normalizing
sum is \(X^2/32+O(X^{3/2}\log X)\). Applying (3) away from the listed
primes and restoring the tests there with the collision conventions
costs \(O(X\log X)\) extra. Summing over classes gives (2) for this
single measure with
\[
                         \eta=X^{-1/2}\log X.
\]
Every prime of \(V\) has mass \(\gg 1/N\), since \(T_X\ge X/2\) there.
Thus an upper bound on a nonnegative moment transfers to the ordinary
average on the **whole** dyadic interval. Signed first moments need
not transfer by this argument.

## 3. Discrepancy and the greedy construction

Write \(K_c(p,q)\) for the colour indicator, zero on the diagonal
for every colour. For \(J,T\subseteq V\), let \(e_c(J,T)\) count
ordered pairs of colour \(c\) in \(J\times T\).

**Lemma 2 (Three simultaneous discrepancies).**
In either version of Section 2, for every \(J\) of size \(n\), every
\(T\) of size \(t\), and every colour \(c\),
\[
 \begin{aligned}
 \sum_{q\in V}\left(\sum_{p\in J}(K_c(p,q)-\pi_c)\right)^2
    &\ll N(n+\eta n^2),\\
 |e_c(J,T)-\pi_c nt|
    &\ll \sqrt{Nnt}+\sqrt{N\eta}\,n\sqrt t.                     \tag{4}
 \end{aligned}
\]
The two sets may overlap and the second estimate also holds with
their roles exchanged.

**Proof.** Take the Section 2 expectation, including its wider support
in the ERH case. The first two entries of (2) give
\(\mathbb E(\sum_{p\in J}(I_p-1/2))^2\ll n+\eta n^2\).
For \(n\ge2\) put \(d_p=\sum_{t\in J}e_{pt}\),
\(s_p=\sum_{t\in J}h_{pt}\), and \(\mu=(n-1)/8\).
The products for two distinct leaves in the square of \(d_p-\mu I_p\)
have group mean \(1/128-2/(8\cdot16)+1/(64\cdot2)=0\).
The signed cross terms also have group mean zero. Repeated leaves
cost \(O(n)\) per centre. Thus
\(\mathbb E[(d_p-\mu I_p)^2+s_p^2]\ll n+\eta n^2\).
As in [equation (5) of the quarter law](HECKE_FOUR_QUARTER.md#4-recovering-the-mean-from-two-edge-paths),
\(f_ph_{pt}=e_{pt}f_t\) gives
\[
 \mu\sum_{p\in J}f_p
      =\sum_{p\in J} f_p(s_p-d_p+\mu I_p),\qquad
 \mathbb E\left(\sum_{p\in J} f_p\right)^2\ll n+\eta n^2
\]
by Cauchy–Schwarz and \(\mu\gg n\). The bound is immediate for
\(n=0,1\). These identities still hold at collisions by the zero
conventions. The indicators are
\(K_1=(I-f)/2,\ K_0=(I+f)/2,\ K_*=1-I-\mathbf1_{p=q}\).
The diagonal correction contributes at most \(n\) to the unweighted
sum of squares on \(V\). Transfer the two nonnegative moments to \(V\)
and use Cauchy–Schwarz on \(T\). Symmetry gives the reverse estimate.
\(\square\)

In particular, at most
\[
                  C_0\varepsilon^{-2}N(1/n+\eta)                   \tag{5}
\]
vertices have a colour degree into a nonempty \(J\) outside
\((1\pm\varepsilon)\pi_c n\). This estimate applies to **any** later
candidate set. There is no conditioning of a Chebotarev statement
on previously read second bits.

**Proof of Theorem 1.** More generally, start with any \(W\subseteq V\)
of size \(L\) satisfying
\[
                 L4^{-m}\ge C_1(\sqrt N+N\eta).                    \tag{6}
\]
Split its ordered list into consecutive blocks \(W_i\) of size at
least \(L2^{i-m}/4\), \(1\le i\le m\). This is possible by rounding
down \(L2^{i-m}/2\) and distributing the surplus. We use the
candidate-set argument of [Fox–Sudakov, Lemma 5.1](https://people.math.ethz.ch/~sudakovb/induced-ramsey.pdf#page=19).
Their target has two colours. Here the block sizes and tolerances
vary to keep the losses bounded for three colours.

Initially each candidate set is its whole block. At step \(i\) let
\(r=m-i\), and choose from the current set in block \(i\) a vertex
which splits every later candidate set in the required colour to
relative error at most \(\varepsilon_r=2^{-r/4}/8\).
Keep the corresponding neighbours in each later block.
Since \(\prod_{r\ge1}(1-\varepsilon_r)>0\), after all earlier
successful choices each active set has size at least
\[
        c_0 L2^{i-m}4^{-(i-1)}
                    \ \ge\ c_0 L4^{-m}2^r=:s_r .
\]
For \(r\ge1\), by (5) the fraction excluded in the current set is
at most
\[
   C_2 r2^{r/2}\left({N\over s_r^2}+{N\eta\over s_r}\right)
   \ll r\big(C_1^{-2}2^{-3r/2}+C_1^{-1}2^{-r/2}\big)<1
\]
for a sufficiently large absolute \(C_1\) (depending on the constants
in (4)). At \(r=0\) take any remaining vertex. This proves the
ordered embedding without losses growing with \(m\).

For the rectangular statement pad to an \(m\)-by-\(m\) array.
On the matched sides, (2) in the forward direction is exactly the
quarter-law calculation with the additional row product \(I_p I_t\).
In reverse use [the reverse comparison](HECKE_FIXED_FOUR.md#why-the-roles-can-be-reversed)
with old primes \(q,t\equiv3\bmod4\). Again \(qt\equiv1\bmod4\)
is square at 431, and the varying twist is \(+p\). The same bounded
fields use \(\{2,431,a,b\}\) and at most three old vertices.
Delete exceptional primes on both sides in the averaged version.
Both populations are comparable to \(N\), so the small deletion
is absorbed on either averaging side. Thus (4)–(5) hold from either
side to the other. Split each side separately and choose row \(i\),
then column \(i\), imposing conditions only across sides.
There are at most \(r+1\) tests per choice, and at most \(i\)
earlier cuts on any active set. This changes \(s_r\) by at most
a constant factor. Use the same tolerance also at \(r=0\) and replace
\(r\) by \(r+1\) in the union bound. The same choice of a sufficiently
large constant works.

Finally take the full retained sets. Condition (6) reduces to
\(4^m(N^{-1/2}+\eta)\) sufficiently small. The two thresholds in
Theorem 1 give this by \(N\asymp X/\log X\). Taking the ceiling of
the second threshold and allowing for the endpoint \(2X\) proves
the bit bound. \(\square\)

## 4. Counting copies

**Proposition 3 (Relative counts).**
Let \(W_i\subseteq V\) have sizes \(L_i\ge L2^{i-m}/4\), with no
disjointness requirement. For any ternary pattern \((c_{ij})\),
the number of labelled copies with vertex \(i\) in \(W_i\) is
\[
 (1+O(\lambda))\prod_i L_i\prod_{j<i}\pi_{c_{ij}},\qquad
 \lambda={4^m\sqrt N\over L}+2^m\sqrt{N\eta/L},                   \tag{7}
\]
provided \(\lambda\) is sufficiently small. This includes the ordered
blocks above and, separately, \(W_i=V\) for all \(i\). For the latter
choice under ERH the relative error tends to zero if
\(X/(16^m m^2)\to\infty\).

**Proof.** Take independent uniform choices in the lists. For any
subset \(H\) of pair constraints divide its success probability by
\(P(H)=\prod_{e\in H}\pi_{c_e}\), obtaining \(D(H)\). Write
\(M=\max_H D(H)\), including the empty set. Partial systems allow
collisions at unconstrained pairs. The full system forces distinctness.

Remove constraints in decreasing lexicographic order of \((i,j)\)
with \(i>j\). Just before removing \(e=(i,j)\), the two current
degrees satisfy \(d_i\le j,\ d_j\le i-1\).
Expose every vertex except \(i,j\). Let \(F\) indicate success on
all exposed pairs, and let \(a,b\) be the remaining allowed fractions
of lists \(i,j\) respectively, ignoring \(e\). Apply (4) with
\(n=L_j b,\ t=L_i a\). After dividing by \(L_iL_j\) and averaging,
\[
 |P(H)(D(H)-D(H-e))|
 \ll \sqrt{N/(L_iL_j)}\sqrt{\mathbb E(Fa)\mathbb E(Fb)}
    +\sqrt{N\eta/L_i}\sqrt{\mathbb E(Fb)\mathbb E(Fab)} .
\]
Indeed \(b\sqrt a=\sqrt b\sqrt{ab}\). The three expectations are the
probabilities with all constraints at \(j\), all at \(i\), or only
\(e\) removed, respectively. They are at most \(MP(H)\) times
\(4^{d_j},4^{d_i},4\). The change in \(D\) is therefore
\[
 \ll M\left({\sqrt N\over L}2^{m+(i+j)/2}
          +\sqrt{N\eta/L}\,2^{(m-i)/2+j}\right).
\]
Both double sums are geometric, of total \(O(M\lambda)\).
Telescoping to \(D(\varnothing)=1\) gives \(M\le1+O(M\lambda)\),
hence \(M\le2\) for small \(\lambda\), proving (7). \(\square\)

## 5. Counting the available prime tuples

**Proposition 4 (Arithmetic lower bounds).**
The two lower bounds in (1) hold even if the type is allowed to
depend on the graph. Dropping increasing order leaves both leading
lower bounds unchanged.

**Proof.** Write \(b\) for the bit cap and \(Y=2^b\). We can enlarge
the vertex population to all of \(\mathcal P_1\) for counting
incidences, keeping the rule that a present pair carries just one
binary letter in a genuine tuple. We may suppose \(b\asymp m\)
by the trivial count \(2^{bm}\ge 2^{\binom m2}\) and Theorem 1.

Fix any \(j\) distinct old primes in this population below \(Y\).
For a fresh prime \(q\) let \(y(q)\in\mathbb F_2^j\) record **absence**
at these vertices. Suppose \(w\ge0\), \(w(0)=1\) and its normalized
Walsh coefficients are nonnegative. They sum to one. Uniformly,
\[
 \sum_{\substack{q<Y,\ q\in\mathcal P_1\\q\ \mathrm{fresh}}} w(y(q))
       \ll {Y\over b}\widehat w(\varnothing)+(j+1)\sqrt Y .        \tag{8}
\]
Indeed, for each nonempty Walsh support use the
[degree-48 field with \(i\) adjoined](../combinatorics/THETA_INTERVALS.md#a-single-parity-field).
The parity is balanced over the specified transpositions, and
\(\log(2D_L)\ll (j+1)b\), regardless of the positions of the old
primes. Complementing the incidence bits only changes a character
by a constant sign. Use (3) on each character separately. Omitting
all old primes from a weighted sum costs \(O(jz\log z)\).
The empty support uses the fixed residual and residue fields.
For \(\sqrt Y/2\le z\le Y\) the tent times \(\log q\) is
\(\gg zb\) throughout \((z,2z]\). Expand \(w\) on the full tent
and use its nonnegativity to majorize the interval. This gives
\(O(z\widehat w(\varnothing)/b+(j+1)\sqrt z)\) primes with weights
\(w\). Sum geometrically down to \(\sqrt Y\) and bound smaller
primes trivially by \(w\le1\). This proves (8).

### Binary patterns

Take \(w=\mathbf1_{\{0\}}\), with mean \(2^{-j}\). Every binary
tuple is a clique in the incidence graph. Count all ordered cliques
by successive extensions and then divide by \(m!\) for increasing
order. We need
\[
 2^{\binom m2}\le {1\over m!}\prod_{j=0}^{m-1}
         C\left(2^{b-j}/b+(j+1)2^{b/2}\right).                   \tag{9}
\]
It suffices to consider \(b\le m\). In the base-two logarithm,
replace \(j+1\) by \(m\) and use the larger summand at cost \(O(m)\).
Switching summands at \(j=b/2\) instead of \(b/2-\log_2(bm)\)
costs at most \(O(\log^2 m)\). Thus the logarithm on the right is at
most
\[
          bm/2+b^2/8-b\log_2 m+O(m).
\]
Here the first \(b/2\) factors cost \(-\log_2 b\) each beyond
\(b-j\), the rest gain \(\log_2 m\) beyond \(b/2\), and the
factorial subtracts \(m\log_2 m+O(m)\). Equating quadratic terms
gives \(c=2\sqrt2-2\). The derivative of the quadratic expression
in \(b\) at \(cm\) is \(m(1/2+c/4)\). Monotonicity and substitution
give the logarithmic coefficient \(c/(1/2+c/4)=4-2\sqrt2\) in
(1). Without ordering omit the factorial, affecting only
\(O(m\log m)\) in the logarithm.

### Three colours

Requiring only binary letters near the beginning and allowing ternary
letters later already improves the bound. A stronger count allows
some absences in a growing part of each row. Give a target weight
\(\prod_{j=0}^{m-1}w_j(y_j)\), where \(y_j\) is its absence vector
against the first \(j\) vertices. Its sum over all targets is
\[
       \prod_j A_j,\qquad A_j=\sum_y 2^{j-|y|}w_j(y).
\]
Each target must have a witness. Distinct targets have disjoint
witnesses, so this product is bounded by the product of the bounds
(8) for \(w_j\), even allowing arbitrary prime order.

Let \(h(p)=-p\log_2 p-(1-p)\log_2(1-p)\), with \(0\log 0=0\).
Use the constants
\[
     H=h(7/58),\qquad Q={7h(5/7)+51h(5/51)-10\over58}.
\]
Suppose \(b/m\to c\) along a subsequence with \(c\le19/20\).
We may increase the caps to make \(c=19/20\). Put \(k=b/2\).
For \(j\le k\) use the binary weight. For \(j>k\) put
\(l=58\lfloor(j-k)/(58H)\rfloor\), so \(l\le j\) for large \(m\)
since \(H>21/40\). In the \(j\)-cube let \(S\) consist of vectors
of weight \(7l/58\) supported on the first \(l\) positions. Use
\[
          w_j(y)=|S\cap(S+y)|/|S|.
\]
Its Walsh coefficients are squares divided by \(2^j|S|\), and
\(\widehat w_j(\varnothing)=|S|/2^j\le 2^{Hl-j}\le 2^{-k}\).
This use of sphere intersections is related to
[Kirshner–Samorodnitsky, Corollary 1.9 and discussion](https://arxiv.org/pdf/1909.11929#page=14).
Only the following elementary count is needed. Fix \(u\in S\).
For \(v\in S\) obtained by exchanging \(5l/58\) ones for zeros
and as many zeros for ones, \(|u+v|=10l/58\). Summing those terms
in \(2^j|S|^{-1}\sum_{u,v\in S}2^{-|u+v|}\) gives
\[
  A_j\ge 2^{j-10l/58}
       \binom{7l/58}{5l/58}\binom{51l/58}{5l/58}
       \ge 2^{j+Ql-O(\log m)}.
\]
We used \(2^{nh(a/n)}/(n+1)\le\binom na\le2^{nh(a/n)}\)
by taking a largest term in the binomial law of parameter \(a/n\).
At \(l=0\) the weight is just the binary one.

By (8) the log cost per extension is at most
\(b-\min(j,k)+O(\log m)\). Comparing the products, using
\(A_j=2^j\) for \(j\le k\), yields
\[
 bm\ge\sum_{j=0}^{m-1}\big[2j-(1-Q/H)(j-k)_+\big]-O(m\log m),
 \qquad
 c\ge 1-\tfrac12(1-Q/H)(1-c/2)^2.                                \tag{10}
\]
But \(Q/H>281/441\), making the right side strictly larger than
\(19/20\) there. For exact arithmetic, set
\(A=58^{58}, B=7^7 51^{51}, C=5^{10}2^{12}46^{46}\).
Then \(58H=\log_2(A/B),\ 58Q=\log_2(B/C)\).
The two strict comparisons are the integer inequalities
\(A^{40}>B^{40}2^{21\cdot58}\) and \(B^{722}>A^{281}C^{441}\).
They can be checked directly with Python 3 integer powers.

This excludes even a subsequential limit at or below \(19/20\),
proving the asserted strict liminf. \(\square\)

## 6. Which constant is sharp?

**Proposition 5 (An obstruction to continuing a prefix).**
In the abstract three-colour problem, even exact quarter splits
along an all-stop prefix do not guarantee that the prefix can be
extended by two more all-stop vertices once its common candidate set
has size \(\sqrt N\). This holds under the first inequality of (4)
with \(\eta=N^{-1/2}\).

**Proof.** For \(k\ge1\) put \(d'=2k+1\) and
\[
       V'=\{z\in\mathbb F_4^{d'}:\ \textstyle\sum_i z_i=1\},
                   \qquad N=4^{2k}.
\]
Use the ordinary dot product. Give distinct vertices colour \(1\)
at dot product zero, \(0\) at dot product one, and \(*\) otherwise.
For any nontrivial additive character \(\chi\) the rows of
\((\chi(z\cdot w))_{z,w\in V'}\) are orthogonal. Indeed a nonzero
difference of rows' indices has coordinate sum zero and cannot be
constant since \(d'\) is odd. Its linear functional maps the
sum-zero hyperplane onto \(\mathbb F_4\), giving cancellation.
Fourier expansion of each centred colour indicator therefore gives
the first estimate of (4) even with \(\eta=0\), with the diagonal
removed at squared cost \(O(n)\).

The first \(k\) coordinate vectors give all stops, with successive
common candidate sets \(z_1=\cdots=z_j=0\) of sizes \(N4^{-j}\).
Change all stops inside the last such set to survival. This preserves
the entire prefix and its candidate sets, and destroys every all-stop
continuation by two vertices. For any \(J\) the change in its row
sum is bounded by \(n\) and supported on only \(\sqrt N\) columns,
so its squared norm is at most \(\sqrt N n^2\), as allowed. \(\square\)

Indeed, suppose every prefix choice leaves exactly a quarter of
the current common candidates. After \(j\) choices the remaining
\(N4^{-j}\) vertices support any prescribed pattern on \(m-j\)
more vertices by (6) if \(N4^{-m}\gg\sqrt N\) with a large enough
constant and \(\eta=N^{-1/2}\). All new vertices then meet the
prefix in colour \(1\). This continuation statement ignores ordering,
or requires the remaining candidates to come later. Thus coefficient
4 in \(\log_2 N\) suffices for such histories. The example fails
at \(m=k+2\), \(\log_2 N=4k\), ruling out any smaller coefficient.

There is also a weaker obstruction for embeddings with free choice
of prefix. In the unmodified example
every all-stop clique has Gram matrix the identity since
\(z\cdot z=1\). Its size is at most \(d'\), so even (4) with
\(\eta=0\) cannot by itself force universality below coefficient 2 in
\(\log_2 N\). Neither example gives an arithmetic lower bound.

For perspective the independent model with these colour probabilities
has leading coefficient **one**. At \(N\le2^{(1-\epsilon)m}\) the
expected number of all-stop labelled cliques is at most
\(N^m4^{-\binom m2}=o(1)\). Conversely take \(m^2\) independent
blocks, each with \(m\) successive lists of size \(s=4\cdot2^m\).
For a fixed target count transversal copies in one block. Two choices
sharing \(t\) coordinates have joint probability at most
\(4^{\binom t2}\) times the product and are independent for \(t<2\).
The variance divided by the squared mean is at most
\(\sum_{t=2}^m\binom mt2^{-t(m-t+3)}=o(1)\), by splitting at \(m/2\).
Thus the failure probability per block is eventually below \(1/4\).
The union bound \(3^{\binom m2}4^{-m^2}=o(1)\) proves the assertion.
This argument uses independence on the entire pattern.

**Open question (Optimal prime size).**
Determine the two arithmetic leading constants in (1). In particular,
can one reach \(m+o(m)\) bits, and can one exclude \((1-\epsilon)m\)
bits for each fixed \(\epsilon>0\)? A failed prefix still permits other copies. An improvement could control the number of failed
extensions averaged over actual embeddings of a shorter pattern,
where (5) currently treats each candidate set in isolation.
