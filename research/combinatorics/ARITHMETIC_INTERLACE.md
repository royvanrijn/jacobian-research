# An arithmetic interlace polynomial

One prime chooses a graph. Its edges are detected by rank and
Tate–Shafarevich groups on pair twists. A parity of perfect matchings
then answers the same question on **every** even subproduct.
The fraction of successes has a sharp gap from \(3/4\) to \(1\), but
typically lies near \(0.41942244\), with Gaussian fluctuations on scale
\((\sqrt3/2)^m\) for \(m\) fixed primes followed by a prime limit and
then \(m\to\infty\). We also give simultaneous limits and an integral
calculation over the field of the even products. With five primes
the complete rational graph allows [eleven different two-primary
groups in degree sixteen](#eleven-groups-in-degree-sixteen).

## One matrix for the whole family

Take the elliptic curve \(E=[1,-1,1,-9,-8]\) over \(\mathbb Q\) in
Weierstrass notation. Write \(V=E[2]\), and use the canonical
identifications on two-torsion of quadratic twists. Choose \(m\ge1\)
distinct primes \(p_i\equiv1\bmod4\) with \((p_i/431)=-1\).
Write \(P_T=\prod_{i\in T}p_i\). We use the following pool conditions.

* In the [Selmer graph at 431](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
  these vertices are pairwise nonadjacent. The classes \(a_i\) obtained
  by switching just the Kummer line at \(p_i\) have zero localization
  at every other pool prime. They are independent by inertia.
* In the marked basis, the first Cassels–Tate form on \(E^{(P_T)}\)
  has its \(ij\) entry equal to that on \(E^{(p_ip_j)}\) whenever
  \(i,j\in T\). This is the **zero-offset** condition \(C_T=0\) of
  [the simultaneous Pfaffian formula](THETA_THREE_CYCLES.md#reading-one-form-on-many-supports).
  The even-set claims only require it for even \(T\). The
  [third-vertex insertion lemma](ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing)
  gives pools of every size with the condition on all sets.

Vary an odd prime \(q\nmid862\) in
\[
 \mathcal Q_-=\{q\equiv3\bmod4:\ X^3-X-8
                       \text{ is irreducible modulo }q\}.
\]
It has prime density \(1/6\). Write \(A=E^{(-q)}\), \(A_T=A^{(P_T)}\),
\(X_T=\mathrm{Sha}(A_T/\mathbb Q)[2^\infty]\), and \(C_d=\mathbb Z/d\mathbb Z\).
Call \(T\) good if
\[
        \operatorname{rank} A_T(\mathbb Q)=0,\qquad
        X_T\simeq C_2^{\,|T|}.
\]
Count the empty product. Set \(b=\binom m2\), \(N=2^{m-1}\), and let
\(F_m\) be the number of good even sets divided by \(N\).

**Theorem 1 (The joint law).**
Make a simple labelled graph \(G\) by joining \(i,j\) just when
\(\{i,j\}\) is good. Let \(M\) be its binary adjacency matrix.
For every support \(T\) with zero offset,
\[
 \begin{split}
 \operatorname{Sel}_2(A_T)&=\langle a_i:i\in T\rangle,\\
 d_T:=\dim_{\mathbb F_2}2\operatorname{Sel}_4(A_T)
 &=\nu(M[T])=\operatorname{rank} A_T(\mathbb Q)
                   +\dim_{\mathbb F_2}(2X_T)[2],\\
 |T|-d_T&=\text{multiplicity of }C_2\text{ in the finite part of }X_T .
 \end{split}                                                     \tag{1}
\]
Here \(\nu\) is nullity and the finite part is the quotient by the
maximal divisible subgroup. Thus \(d_T=0\) is equivalent to goodness,
and \(|T|\) is the maximal possible two-rank of \(X_T\).
In the vertex-nullity convention the arithmetic polynomial is
\[
    q_G(1+t)=\sum_{T\subseteq[m]}t^{d_T},\qquad
    NF_m=q_G(1),\qquad
    \mathbf1_{T\ {\rm good}}=\det M[T]\quad\text{as a bit}.         \tag{2}
\]
With only even offsets zero take the even part in \(t\) of the
graph polynomial for the sum on even supports. Odd sets never
contribute to \(q_G(1)\). Equivalently a set qualifies when its
induced graph has an odd number of perfect matchings.

In relative natural prime density on \(\mathcal Q_-\), also in any
compatible fixed reduced progression, **every** labelled graph has
probability \(2^{-b}\). In particular a proposed complete yes/no
table has probability \(2^{-b}\) if it agrees with the matching
rule on the graph of its pairs, and zero otherwise. For partial
tables sum these masses over completions. More explicitly, given
the old table \(b_T\) on \(j-1\) labels, take \(j-1\) fresh fair
bits \(x_i\). Expand the matching at \(j\) to get
\[
              b_{S\cup\{j\}}=\sum_{i\in S}x_i b_{S\setminus\{i\}}
                            \pmod2 \qquad(|S|\text{ odd}).
\]
Thus any specified new tests given that table have probability
zero for an inconsistent linear system, otherwise two to the
negative rank of the system, starting from \(b_\varnothing=1\). An exact
finite law for the counts by dimension is the generating function
\[
  2^{-b}\sum_{M\in\operatorname{Alt}_m(\mathbb F_2)}
   \prod_{j=0}^{\lfloor m/2\rfloor}
     z_j^{\,\sum_{|T|=2j}\mathbf1_{\nu(M[T])=0}}.                  \tag{3}
\]
Equating the variables gives the law of \(NF_m\).
For a labelled family including failures and their lifting
dimensions on the zero-offset supports replace the monomial by \(\prod_T z_{T,\nu(M[T])}\).
Absolute prime densities without a progression are the relative
ones divided by six.

**Proof.** The [signed three-cycle theorem](THETA_THREE_CYCLES.md#signed-three-cycle-twists)
preserves exactly the marked Selmer spaces and translates pairings
consistently on intersections. The zero offsets thus identify every
form with a principal submatrix of the same uniform alternating
matrix. Its radical is the image of four-Selmer under doubling by
[Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
There are no rational residual points, so these Selmer groups identify
with the subgroups killed by two and four in the direct limit.
Kummer gives a divisible point term of corank the Mordell–Weil rank,
with quotient \(X_T\). The sequence splits as groups by injectivity
of divisible groups. A two-primary torsion group with finite subgroup
killed by two is a sum of finitely many Prüfer and finite cyclic groups
(by duality and finite generation over \(\mathbb Z_2\)). Doubling
loses precisely the order-two factors. This proves (1), including
the converse for a possibly infinite group. On a pair the matrix is
invertible exactly when its entry is one. Alternating rank is even
and the determinant is the square of the matching Pfaffian. This gives
(2)–(3). No independence of overlapping subproducts is assumed.

There is also a Fourier reading. With \(c(3)=1\) for the
[level-1724 form](CODE_THETA.md#the-form-and-the-uniform-identity),
\(M_{ij}=c(qp_ip_j)/4\bmod2\), and the good even sets are precisely
those with \(v_2(c(qP_T))=|T|\). This follows from
[(3)–(5) of the theta comparison](THETA_THREE_CYCLES.md#reading-one-form-on-many-supports).
Only this extra reading uses the internal ordinary two-part theorem.

For example, on four labels the numbers of graphs for counts
\(1,2,\ldots,8\) are
\[
                     1,\ 6,\ 12,\ 11,\ 15,\ 18,\ 0,\ 1 .
\]
On the [certified even pool](THETA_THREE_CYCLES.md#an-explicit-four-prime-pool)
\(13,181,241,653\), \(q=23\) has four good pairs, two matching
terms cancelling on the full set, and hence five successes.
Pairwise nonadjacency in the original Selmer graph by itself would
not justify the rule.

## Extremal arithmetic and its exact masses

**Theorem 2 (Spectrum and rigidity).**
Compute \(r=\operatorname{rank}_{\mathbb F_2}(I+M)\) from the good
pairs, and \(J_r=(2^r-(-1)^r)/3\). At each rank \(1\le r\le m\),
\[
 NF_m\le 2^{m-r}J_r .
\]
Equality holds exactly when every principal nullity is at most two,
equivalently when each even twist has \(d_T\le2\) and each odd twist
has \(d_T=1\) under the all-support assumption. Otherwise replace
\(J_r\) in the upper bound by \(J_r-1\). At equality every odd twist
then has one lifting dimension, every failing even twist has exactly
two, and all their remaining dimensions in (1) are order-two factors.

The full list of fractions above \(2/3\), in descending order, is
\[
 \boxed{\quad \frac23(1+2^{-r}),\qquad r=1,3,5,\ldots\le m .\quad} \tag{4}
\]
These are precisely the odd-rank equality cases. The first \(k\)
stabilize at \(m=2k-1\). For \(m\ge2\) the largest count below
\(2^m/3\) is \(\lfloor2^m/3\rfloor\), exactly at equality for the
largest even rank. In particular
\[
       F_m>3/4\iff F_m=1\iff\text{every pair is good}.
\]
The endpoint \(3/4\) occurs for every \(m\ge3\).

Here is the complete test on the pairs for equality at a given rank.

1. At rank one all pairs are good. At rank two partition the primes
   into two nonempty parts, with exactly the within-part pairs good.
2. For \(r\ge3\) take any nonsingular principal block \(B\) of
   \(D=I+M\) of order \(r\), putting those primes first. The off-diagonal
   ones of \(B^{-1}\) must make one cycle on these primes.
   For each remaining prime its column against the first \(r\) in
   \(D\) must be a column of \(B\), with the additional possibility
   \(B\mathbf1\) **only for \(r=5\)**. In particular at \(3/4\)
   the primes form three nonempty cliques arranged as a three-vertex
   path, with every pair good between consecutive parts and none
   between the ends. An even set fails just when both end counts
   are odd and the middle count is even.

Write \({m\brace s}\) for a Stirling number of the second kind.
The relative prime mass of the equality case at \(r\) is
\[
  2^{-b}\left[
    {m\brace r} B_r+
     \mathbf1_{r=5}{m\brace6}B_5\right],\qquad
 B_1=B_2=1,\quad B_r=\frac{(r-1)!}{2}J_r\quad(r\ge3).             \tag{5}
\]
In particular the all-good mass is \(2^{-b}\) and the mass at
\(3/4\) is \(3{m\brace3}2^{-b}\).

**Proof.** Apply [Li–Yan, arXiv:2612.28130v1, Theorems 2 and 4,
Proposition 10 and Corollaries 3 and 12](https://arxiv.org/pdf/2612.28130)
to the simple graph in (2). Their probability is \(F_m/2\).
Their degree test is the maximum nullity by the nonnegative
expansion at \(1+t\). Their proof factors \(D=L^tBL\) with
\(L=[I_r\mid W]\) by taking a coordinate basis modulo its kernel.
Their diagonal-completion argument (Lemma 6, Proposition 7 and
Lemma 9) makes the cycle and column tests necessary and sufficient.
For rank three the three labelled nonsingular completions of the
triangle give the three labelled paths after inversion and diagonal
clearing. Equal columns of \(L\) give identical columns of \(D\),
and conversely by injectivity of \(L^tB\). Thus repetitions replace
a vertex by a clique. In testing a subset, only the parity of each
multiplicity matters for nullity. Indeed \(I+L_T^t B L_T\) has
the same nullity as \(I+B L_T L_T^t\) by exchanging the two factors,
and identical columns cancel in \(L_T L_T^t\). This gives the
stated failure test.

To count, partition the labels by their identical columns in \(D\).
With \(r\) parts there are \(B_r\) labelled possibilities on the
parts. For \(r\ge3\) choose a labelled cycle, then one of its \(J_r\)
nonsingular binary diagonal completions (Li–Yan, Proposition 7).
Inversion gives unit diagonal since for a symmetric invertible
completion \(H\), \(H\mathbf1=\operatorname{diag}H\) and
\(\operatorname{diag}(H^{-1})=H^{-1}\operatorname{diag}H\).
This construction is reversible. With six distinct parts at rank
five, mark the exceptional part in six ways and construct on the
other five, appending the column \(\mathbf1\) of \(L\).
Any five of these six columns are independent, their sum is zero,
and the test holds for every basis. Each answer has six markings.
This proves (5), including the extra \(B_5=132\) possibilities per
six-part partition. All arise arithmetically by Theorem 1.

## Concentration and Gaussian fluctuations

**Theorem 3 (Fluctuation law).**
Take the exact prime-limit law of Theorem 1. Put
\[
  p_{2j}=\prod_{i=1}^j(1-2^{1-2i}),\qquad
  p=\lim p_{2j}=0.41942244\ldots,\qquad \rho=3/4 .
\]
Then
\[
 \begin{split}
 \mathbb EF_m &= N^{-1}\sum_j\binom m{2j}p_{2j}
       =p+\tfrac23p\,\rho^m+O((5/8)^m),\\
 \operatorname{Var} F_m &\sim \tfrac23p^2\rho^m,\qquad
 \frac{F_m-p}{p\sqrt{2/3}\,\rho^{m/2}}\ \Longrightarrow                  \mathcal N(0,1).
 \end{split}                                                     \tag{6}
\]
In particular the probability of deviation from \(p\) by more than
\(\epsilon>0\) is \(O(\epsilon^{-2}\rho^m)\).
These estimates account for the dependence among all \(N\) tests.

### Conditioning on the overlap

Given a uniform alternating block of size \(h\) with radical dimension
\(d\), add \(a\) coordinates with independent fair new entries, with
\(h+a\) even. The conditional success probability is
\[
  f_a(d)=\mathbf1_{a\ge d}
       \prod_{i=0}^{d-1}(1-2^{i-a})\,p_{a-d},                    \tag{7}
\]
interpreted as zero before evaluating a negative subscript.
Indeed eliminate a nonsingular complement of the radical. This
translates the new alternating block by a known matrix given the
cross entries. The \(d\) radical rows against the new coordinates
must be independent. Pair them off with \(d\) new coordinates,
leaving a uniform alternating form of size \(a-d\). The formula for
\(p_{2j}\) follows by exposing the nonzero first row and pairing
off two coordinates, with base \(p_0=1\).

Two even sets with intersection size \(h\) and private sizes \(a,c\)
have joint probability \(\mathbb E_d f_a(d) f_c(d)\) by conditional
independence. Here the exact law of \(d\) starts at zero and takes
\(h\) steps from \(s\) to \(s+1\) with probability \(2^{-s}\),
otherwise to \(s-1\), by restriction of the new column to the radical.
This is also an exact second-moment algorithm by summing with weights
\(\binom m{h,a,c,m-h-a-c}/N^2\) for the admissible triples.

The tail of the product gives \(p_s=p(1+\tfrac23 2^{-s}+O(4^{-s}))\)
for even \(s\ge0\), by summing the omitted factors' deficits and
bounding the higher terms by a constant times their squared sum.
Binomial summation gives the mean in (6). In (7) the other product
is \(1-(2^d-1)2^{-a}+O(4^{d-a})\) when \(d\le a\), by the same
estimate. Thus uniformly, including \(d>a\),
\[
      f_a(d)=p+p2^{-a}(1-2^d/3)+O(4^{d-a}).                     \tag{8}
\]
Let \(K_T=2^{\nu(M[T])}\), \(Z=N^{-1}\sum_{T\ {\rm even}}K_T\).
Given the common block, the conditional mean of \(K_T\) is
\(3+2^{-a}(2^d-3)\), by the one-step recursion above.
All fixed moments of \(2^d\) are bounded uniformly in \(h\).
Indeed the chance of containing a given \(s\)-plane in the kernel
is \(2^{-sh+s(s+1)/2}\) by counting the zero rows in adapted
coordinates. There are at most \(C2^{s(h-s)}\) such planes by counting
ordered bases, with \(C=\prod_{j\ge1}(1-2^{-j})^{-1}\).

Apply (8) to the residual
\(\mathbf1_{T\ {\rm good}}-p+(p/3)(K_T-3)\).
For a pair of sets the absolute expectation of their product is at
most \(C'4^{-a-c}\) by conditioning, using the fourth moment just
bounded. Summing, and dropping parity restrictions in this upper
bound, gives
\[
 \mathbb E\big(F_m-p+(p/3)(Z-3)\big)^2
 \ll 4^{-m}(1+1+1/4+1/4)^m=(5/8)^m .                          \tag{9}
\]
In particular it suffices to study the kernel sizes. Their linear
contribution has the opposite sign.

### A sum indexed by binary planes

For a plane \(U=\langle u,v\rangle\le\mathbb F_2^m\) put
\(W_U=(-1)^{u^t Mv}\) and \(s(U)=|\operatorname{supp}U|\).
This sign is independent of basis. These are distinct nontrivial
Walsh characters, since \(uv^t+vu^t\) has column space \(U\).
They are orthonormal in the uniform graph law.
By summing over \(v\) first,
\[
 K_T=2^{-|T|}\sum_{u,v\in\mathbb F_2^T}(-1)^{u^t Mv}.
\]
The dependent pairs number \(3\cdot2^{|T|}-2\). Each plane has six
ordered bases. Summing over even supersets of its support gives
\[
 Z-\mathbb EZ
   =6\sum_U \left(\rho^m3^{-s(U)}+(-1)^{s(U)}4^{-m}\right)W_U,
 \qquad
 \mathbb EZ=3-2(\rho^m+4^{-m}).                                \tag{10}
\]
The last signed term has squared norm \(O(4^{-m})\) since there are
at most \(4^m\) planes.

Give a column in \(\mathbb F_2^2\) probabilities
\(\pi=(3/4,1/12,1/12,1/12)\), zero first. For any basis array of
\(U\) the product probability \(w_U=\rho^m9^{-s(U)}\) is basis
independent. Six times the sum of \(w_U\) is the probability that
the columns span, which tends to one (a fixed line has mass \(5/6\)).
It follows that \(\operatorname{Var} Z\sim6\rho^m\). By (9)–(10)
the only remaining assertion is
\[
                 \sqrt6\sum_U\sqrt{w_U}\,W_U
                      \ \Longrightarrow\ \mathcal N(0,1).        \tag{11}
\]

### Why only pairings survive

Keep only arrays whose four column frequencies are within
\(m^{-1/4}\) of \(\pi\) in each coordinate. This is basis independent
and removes \(o(1)\) in squared norm by orthogonality and the law of
large numbers with Chebyshev's inequality. We use moments **after**
this truncation.

In a product of \(k\) signs choose a basis for each plane, and group
their columns at each label into a single vector in
\((\mathbb F_2^2)^k\). The expectation is one if the span \(L\) of
the \(m\) columns is totally isotropic for the direct sum of the
determinant forms, and zero otherwise. Indeed the pairwise symplectic
products are exactly the coefficients of the independent edge bits.
Hence \(\dim L\le k\).

We need the following entropy bound. If a random vector
\((Y_1,\ldots,Y_k)\) is supported on such an \(L\), with each
\(Y_i\) distributed as \(\pi\), then, in bits,
\[
       H(Y_1,\ldots,Y_k)\le(k/2)H(\pi).                          \tag{12}
\]
Equality requires \(L\) to be a direct sum of graphs of invertible
maps between paired coordinates. To prove this, project \(L\)
successively onto the first \(j\) coordinates. A dimension increment
of two costs at most \(H(\pi)\) in conditional entropy, and zero
costs nothing. For increment one a nonzero linear functional of
\(Y_j\) is fixed by the preceding variables. Its entropy is
\(h_2(1/6)>H(\pi)/2\), where \(h_2\) is binary entropy, so the cost
is strictly less than \(H(\pi)/2\). In fact the entropy difference
\(h_2(1/6)-H(\pi)/2\) is \((5/12)\log_2(27/25)\).
Summing proves (12).

At equality the dimension is \(k\), all increments are zero or two,
and the \(k/2\) full increments are independent. They parametrize
\(L\) linearly. Every remaining coordinate is a sum of linear images
of those independent inputs. Every nonzero linear functional on a
\(\pi\)-input has sign expectation \(2/3\), so each nonzero output
functional must use exactly one input. The three functionals must
use the same input since two add to the third. The corresponding
map is invertible. Isotropy forces each input to occur an even number
of times, as every invertible binary plane map preserves determinant.
Counting slots forces exactly twice. This proves the equality statement.

For fixed \(k\) there are finitely many possible spans. On spans
not of this paired form, compactness of the probability simplex
and continuity in (12) give a fixed entropy gap below \(kH(\pi)/2\)
for all sufficiently close marginals, or no such distribution.
For each empirical joint distribution \(\lambda\), at most
\(2^{mH(\lambda)}\) arrays have that type, by the multinomial bound.
There are at most \((m+1)^{4^k}\) types and each weight product
is \(2^{-mkH(\pi)/2+o(m)}\) uniformly on the retained arrays.
Thus all nonpaired spans contribute \(o(1)\).

A paired span gives identical planes in each pair. For even \(k\)
each pairing contributes
\((6\sum_{\rm retained}w_U)^{k/2}\to1\), counting all paired
tuples. Repeated planes across pairs cost \(o(1)\) since
\(\max w_U\le\rho^m\), so double counting is negligible.
For odd \(k\) there are no pairings. These are the moments of the
moment-determinate standard Gaussian. This proves (11) and hence
(6), without asserting convergence of arbitrarily high untruncated
moments.

## Growing pools in one prime limit

**Theorem 4 (Uniform transfer).**
Use the uniform prime on \(\mathcal Q_-\) up to \(z\) or in
\((z,2z]\). The pool may vary with \(z\), but must be fixed before
sampling. Put
\[
  n=24\cdot4^m,\quad R=\log(862\,P_{[m]}n),\quad U=n(R+\log n).
\]
For \(m\to\infty\) the total variation distance of the complete
table from (3) and its labelled version tends to zero if
\[
           \log z\ge C\{U m^2+n m^4\}                            \tag{13}
\]
for a sufficiently large absolute constant. In fact this gives
uniform relative error \(o(1)\) even for each nonempty event, and
preserves the bias and variance asymptotics in (6). There are nested
zero-offset pools for which \(m\le c(\log\log z)^{1/3}\) suffices,
for a sufficiently small absolute \(c>0\).

Separately, on Dedekind GRH one can take nested pools with each
fixed prime of \(O(m^2)\) bits. For them
\[
 \log_2 z\ge b+4m+C\log_2(m+2)
\]
suffices for total variation \(o(1)\), hence the Gaussian limit with
the centering and scale in (6). Replacing \(4m\) by \(5m\) suffices
for the displayed leading bias and variance as well. Replacing \(b\)
by \(2b\) in the original bound suffices for uniform relative error
\(o(1)\). A finite sample of \(o(2^b)\) primes cannot even approach
the labelled law in total variation, since each prime yields just
one graph and the pairs recover it.

**Proof.** Write \(N_z\) for the sample size and \(M_z\) for one
sixth of the logarithmic integral over its interval, starting at two
for a cumulative count. We have \(N_z\sim M_z\) from a fixed field.
Apply the [finite counts (20)–(21)](THETA_INTERVALS.md#finite-counts-for-a-given-pool)
with the [signed specialization](THETA_THREE_CYCLES.md#the-joint-distribution).
Each nontrivial Walsh test uses degree \(n\), since a single parity
suffices, and cancels on every abelian fibre. The Euclidean error
of the graph probabilities is at most \((M_z/N_z)\epsilon\), where
\[
 \epsilon\ll \exp(-c_0\log z/U)+
           \exp(-c_0\sqrt{(\log z)/n})
\]
for \(\log z\gg U\), or
\(\epsilon\ll n\log(2z)(R+\log(2z))/\sqrt z\) on Dedekind GRH.
Thus the total variation and maximum relative error are respectively
\(O(2^{b/2}\epsilon)\) and \(O(2^b\epsilon)\). Use the same bounds
after applying any statistic. In (13) the relative error can be made
\(\exp(-\Omega(m^2))\). In the \(5m\) bound the absolute error is
\(o(\rho^m)\) even on bounded moments, since \(2^{-1/2}<\rho\).
The stated bias means the first correction to \(p\).

Here are height details to ensure a genuine simultaneous range.
After \(k\) choices in the insertion lemma, require the new prime
to be \(1\bmod8\), \(13\bmod431\), and a quadratic residue at
each old prime. In that proof the stronger condition of residue
one at the old primes is used only for local squareness. The
reverse local squares follow by reciprocity. To see the field cost,
retain the following data.

* Take the residual field, the fixed cyclotomic field of modulus
  \(8\cdot431\), the \(k\) square roots of old primes and the \(k\)
  vertex cocycles.
* Take one normalized binary cup primitive for each old pair, as in
  [the row comparison](../../unpublished/universal-binary-codes/main.tex)
  (Lemma 8.2). Comparing with a fixed new vertex having the same
  local squares suffices, since the ratio then splits at all old
  places. These cochains test the changes on old pairs.
* For each ordered pair of distinct old vertices retain the induced
  Selmer lift \((a_i,0)+\Delta b_{j,i}\) in the
  [insertion proof](ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing).
  These test the other two positions of the inserted index.
  The lifts are unramified outside \(2,431\) and the old primes,
  because there the module is unramified and the good Kummer
  condition is unramified. The primitives have the same ramification
  bound after the inertia adjustment.

On the kernel of the first data the remaining cochains are
homomorphisms to a bit or to \(V\). Their common kernel is normal
by the stated coboundary equations (the induced lifts are cocycles).
The resulting Galois degree is \(D\le2^{O((k+1)^2)}\).
The commutator choices in the insertion proof give at least one
conjugacy class satisfying all tests, with zero row and all changes
zero. Equivalently project a successful class for the stronger
congruences to this field. No omitted residue is needed for either
test. All excluded primes ramify in the first data.
The [different estimate (15)](THETA_INTERVALS.md#governing-fields-for-simultaneous-first-pairings)
bounds the log discriminant by \(D\log(862 P_{[k]}D)\).
[Kadiri–Wong, Theorem 1](https://arxiv.org/pdf/2105.14181#page=1)
therefore allows
\[
 \log p_{k+1}\le310D\log(862P_{[k]}D).
\]
Iteration gives \(\log P_{[m]}\le2^{O(m^3)}\).
On Dedekind GRH the [single-class estimate (3)](THETA_INTERVALS.md#the-analytic-input)
already gives a prime below \((C D\log(862P_{[k]}D))^6\) for large
absolute \(C\), by domination of its error by the integral. Hence
\(\log p_{k+1}\ll(k+1)^2+\log(2+\log P_{[k]})\), giving
\(\log P_{[m]}=O(m^3)\) by induction. Substitution gives the
claimed ranges.

## Passing to the field of even products

Here the base curve is \(A=E^{(-q)}\). Over
\[
 K=\mathbb Q(\sqrt{p_1p_i}:2\le i\le m),\qquad
 \Gamma=\operatorname{Gal}(K/\mathbb Q)
\]
all the even twists become isomorphic. Put \(X=\mathrm{Sha}(A/K)[2^\infty]\)
and \(\ell=\log_2|\cdot|\) on finite primary groups. Prime valuations
give \([K:\mathbb Q]=N\), with characters \(\chi_T\) indexed by the
even supports. For every odd prime \(l\),
\[
     \mathrm{Sha}(A/K)[l^\infty]\simeq
      \bigoplus_{T\ {\rm even}} \mathrm{Sha}(A_T/\mathbb Q)[l^\infty](\chi_T)
\]
as \(\Gamma\)-modules, without a finiteness assumption. Indeed signed
trace after signed restriction is \(N\) on matching characters and
zero on distinct characters by orthogonality. Summing the composites
in the reverse order gives \(N\) upstairs. This is invertible
on the displayed groups. We make no prediction of their orders.

At \(m=1\) the two-primary group is trivial. Assume \(m\ge2\)
below. The inertia elements
\(g_i\) act by \(\chi_T(g_i)=(-1)^{\mathbf1_{i\in T}}\). Their sole
binary relation is \(\prod_i g_i=1\).

**Theorem 5 (Rigidity over the field).**
For every \(q\) one has
\[
 \operatorname{rank}A(K)=\sum_{T\ {\rm even}}\operatorname{rank}A_T(\mathbb Q)
 \ \le\sum_{T\ {\rm even}}d_T,\qquad
 \dim\operatorname{Sel}_2(A/K)^\Gamma=m.                        \tag{14}
\]
Above \(2/3\) the rank bound is \(2N(1-F_m)\).
If the rank is zero and \(X\) is finite then
\[
             \ell(X)=mN/2+\sum_{T\ {\rm even}}\ell(X_T).          \tag{15}
\]
In this finite rank-zero case (1) gives the further bound
\[
              \ell(X)\ge mN+\sum_{T\ {\rm even}}d_T
                            \ge mN+2N(1-F_m).
\]
The first inequality is sharp exactly when all the rational primary
groups have exponent dividing four. The following are equivalent, with no prior rank or finiteness assumption.

* More than \(3/4\) of the even supports qualify.
* All even supports qualify.
* The field rank is zero and \(|X|=2^{mN}\).

In that case \(X^\Gamma=C_2^m\) in the restricted vertex basis.
The exponent of \(X\) divides \(2N\), and \(NX\) in that basis is the
image of the alternating matrix with off-diagonal entries
\[
                \#\{T\text{ even}: i,j\in T\}\bmod2 .
\]
Thus \(NX\) has dimension two for \(m=2,3\) and vanishes thereafter.
The next section gives **all** invariant factors and a sharper
exponent bound. The order in (15) already differs from the product
of the rational orders by \(2^{mN/2}\).

**Proof.** The field is real, disjoint from the residual \(S_3\)
field with imaginary sign field. There are no residual points even
over \(K\), and residual restriction is injective over every
intermediate field. Rational character decomposition of the point space gives the rank
statement. It also gives finiteness of \(X\) from finiteness on
every character. Indeed the signed restrictions \(i_T\) and traces
\(t_T\) satisfy
\[
      i_Tt_T=\sum_{\gamma\in\Gamma}\chi_T(\gamma)\gamma,\qquad
      \sum_T i_Tt_T=N .
\]
The common trace kernel is killed by \(N\) and finite by finite
descent. Conversely each restriction is injective on the primary
Weil–Châtelet group at rank zero by inflation–restriction and odd
point torsion. The same arguments apply to all intermediate twists.
The pairings on the finite primary groups are perfect alternating,
and signed restrictions and traces are adjoints by
[Morgan–Smith, Theorem 4.5, Example 4.6 and Corollary 4.9](https://arxiv.org/pdf/2206.13403#page=13).
In particular each trace separately is surjective.

For (14), descend invariant binary cohomology. At each \(p_i\)
inertia of the extension kills the possible quadratic tame inertia
of a cocycle on \(V\), so over \(K\) it satisfies the good unramified
condition. Thus all these places are relaxed. At 431 every even
product is square, as at infinity. At \(q\) even the degree-two
residue extension has vanishing residual cohomology, since the
square of a three-cycle remains a three-cycle. Elsewhere good
unramified descent holds, including at the unramified dyadic step.
For clarity, over a good unramified quadratic extension the norm
on points is onto. On the finite reduction group the kernel of the
norm is the image of Frobenius minus one, by solving that equation
over the algebraic closure (the nonzero isogeny is onto and a solution
is fixed by Frobenius squared). Counting gives surjectivity. On
successive formal quotients use the surjective residue trace, then
completeness. Local Tate duality therefore gives injectivity on
Weil–Châtelet groups, which detects Kummer membership. The relaxed
space is precisely the span of the \(a_i\), since killing their
independent inertia coordinates leaves the zero Selmer group of
\(A\). This proves (14).

At rank zero with finite primary groups, the
[signed descent argument](../arithmetic/HECKE_SHA_EXPONENT.md#the-extra-invariant-classes-and-the-order-in-every-degree)
identifies the quotient of invariants by restriction with the direct
sum of local Weil–Châtelet restriction kernels. In detail the
odd point group gives global descent. Prescribed local classes
killed by two lift to local \(H^1\) on two-torsion. Include into
\(2^j\)-torsion for large \(j\). The only obstruction modulo Kummer
images pairs by [Poitou–Tate, (3.7)](https://arxiv.org/pdf/2103.08530v3#page=13)
with the image of \(2^j\)-Selmer under \(2^{j-1}\), zero by
finiteness and rank zero. A global lift is therefore available.
This also gives the equivariant quotient when a subgroup of
\(\Gamma\) is used. At the full extension from \(\mathbb Q\) the
only local kernels for \(A\) are of order two at each \(p_i\).
Indeed factor through the maximal unramified part, whose norm is
onto for good reduction. The ramified quadratic norm gives doubles
on reduction and contains the formal subgroup since two is a unit.
Thus the composite norm gives exactly doubles modulo the formal
group, of index two by transposition Frobenius. As \(X_\varnothing=0\),
this proves the assertion about invariants.

For (15) we include the details when the pool primes are **not**
pairwise quadratic residues. In a quadratic step with involution
\(g\), the kernel of \(1-g\) is the unsigned invariant group and
the image is restriction of the other lower twist by trace
surjectivity. Thus the length equals the sum of the two lower
lengths plus the sum of local kernel dimensions. If a good odd
place ramifies, the downstairs curve there is good or a ramified
quadratic twist of a good curve. Upstairs use that good curve.
The formal subgroup is uniquely two-divisible. On the finite
reduction group the involution acts by \(+1\) or \(-1\), so first
cohomology gives its two-torsion or its quotient by doubles.
The dimension is one at residue degree one over \(p_i\), two at
degree two. After ramification every further local step has good
reduction. Before ramification an unramified quadratic step for
a still ramified twist costs zero as well. Indeed over the unramified
quadratic completion its primary point subgroup is exactly \(V\):
ramified inertia acts by minus one on the good Tate module, and
Frobenius squared fixes \(V\). The remaining quotient of local
points is uniquely two-divisible (use the odd-residue formal
subgroup and finite quotient). On \(V\) the transposition has equal
kernel and image for Frobenius minus one, so first cohomology vanishes.

In a tower from \(\mathbb Q\) let \(p_i\) first ramify at step \(j\).
There are \(2^{j-1}/f\) places just below, with \(f=1\) or \(2\)
their common residue degree. Each costs \(f\) at each of the
\(N/2^j\) nodes. All other places cost zero by the preceding local
arguments, which continue to apply to every lower twist.
This gives \(N/2\) per prime, proving (15).
At rank zero \(\ell(X_T)\ge |T|\), with equality just for a good
set. More precisely each of the \(d_T\) larger factors costs at least
one extra bit, with equality at order four. A nonzero even-support
nullity is at least two. Now \(\sum_{T\ {\rm even}}|T|=mN/2\).
This and Theorem 2 prove the inequalities and the equivalences.

Finally suppose all even sets qualify. Write \(R_0=\langle a_i\rangle\)
inside \(X[2]\) by restriction. Every functional
\(l_x(a_i)=\iota(\langle x,a_i\rangle)\) in binary notation occurs by
perfectness (here \(\iota(1/2)=1,\ \iota(0)=0\)). On an even \(T\) the
matrix \(M[T]\) is the complete graph matrix, its own inverse in
characteristic two. Hence \(t_Tx\) has coordinates \(M[T]l_x|_T\)
by adjunction. Sum the restricted vectors over \(T\). This is
exactly the asserted formula for \(Nx\), and counting gives the
dimensions. In particular at rank zero and full qualification
the rank and order assertions need no odd-primary finiteness.

## Integral structure from proper subfields

**Theorem 6 (Elementary divisors at full qualification).**
Suppose \(F_m=1\). The following table requires no further input.
\[
\begin{array}{c|c|l}
m&[K:\mathbb Q]&X\\\hline
1&1&0\\
2&2&C_4^2\\
3&4&C_8^2\oplus C_4^2\oplus C_2^2\\
4&8&C_8^6\oplus C_4^4\oplus C_2^6
\end{array}                                                       \tag{16}
\]
For every \(m\ge3\), with \(D=mN/2\),
\[
 \dim X[2]\le D,\qquad
          \exp X\mid 2^{\,m-\lceil(m-3)/4\rceil}.                 \tag{17}
\]
Here is an exact formula at arbitrary \(m\ge3\). It uses one local
lift per prime over proper subfields, with no descent or pairing
calculation on \(A/K\). The distinction matters because (2) reads
only the first rational pairings.

Write \(K_i=K^{\langle g_i\rangle}\), \(K_{ij}=K_i\cap K_j\).
Choose an index \(u\ne i\) and work over \(K_i\) on the twist
\(A_{\{i,u\}}\). Let \(\zeta_i\) be a primary Weil–Châtelet class
with just one nonzero localization at one place over \(p_i\).
Take there a generator **as a module on the places** of the
local kernel for \(K/K_i\). For residue degree one take its
unique nonzero element. For residue degree two take any vector
not fixed by residual Frobenius in the two-dimensional quotient
described below. These prescriptions always lift, and one may use
classes killed by \(2N\).

For each \(i\ne j\), express both classes on \(B=A_{\{i,j\}}\)
over their respective fields, writing \(z_i,z_j\) in these
coordinates. This is possible since \(p_jp_u\) becomes square over
\(K_i\) when \(j\ne u\). Fix the signs by making the identifications
over \(K\) with \(A\) commute. Use a basis indexed by \((i,s)\)
with \(s\) running over chosen representatives of
\(\Gamma/\langle g_i\rangle\). Make the \(D\)-square matrix \(Q\)
with zero same-index blocks and other entries
\[
 Q_{is,jt}=\left\langle 2z_i,     \chi_{\{i,j\}}(s^{-1}t)\,(s^{-1}t)
       \operatorname{res}_{K_{ij}}^{K_i}
       \operatorname{cor}_{K_j/K_{ij}} z_j
                   \right\rangle_{B/K_i}\in\mathbb Q_2/\mathbb Z_2 . \tag{18}
\]
The action inside is the ordinary one on \(B\). Both arguments
are locally trivial. Read the nontrivial cyclic orders of the
image of \(Q:\mathbb Z_2^D\to(\mathbb Q_2/\mathbb Z_2)^D\) as
\(2^{e_1},\ldots,2^{e_s}\). Equivalently take a Smith form after
clearing denominators by \(N\), retaining the positive differences
between \(v_2(N)\) and the Smith valuations. Then
\[
 \boxed{\quad X\simeq
   \bigoplus_{\alpha=1}^s C_{2^{e_\alpha+1}}
   \ \oplus\ C_2^{\,mN-\sum_{\alpha=1}^s(e_\alpha+1)} .\quad}     \tag{19}
\]
All multiplicities are even. Formula (19) is a structure theorem
with finite arithmetic inputs. Theorem 7 shows why the
additional information matters at five primes.

### Producing the matrix

Use the perfect alternating pairing on \(X\). The dual of the
coinvariants \(X_\Gamma\) is \(X^\Gamma=R_0\) by Theorem 5. Thus
a lift of each dual coordinate generates \(X\) over the local ring
\(\mathbb Z_2[\Gamma]\) by Nakayama. We show that the restrictions
\(x_i\) of the stated \(\zeta_i\) are precisely such lifts.

In the last quadratic step from \(K_i\), the only ramification is
over \(p_i\), since the \(g_i\) are distinct for \(m\ge3\).
For the negative sign the invariant quotient gives
\[
       \ker(1+g_i)/(1-g_i)X
          \simeq \bigoplus_{v\mid p_i}
             \widetilde A(k_v)/2\widetilde A(k_v).               \tag{20}
\]
Here \(\widetilde A\) is good reduction, \(k_v\) the residue field,
and the sign identifies the upstairs curve with the good one.
Indeed \((1-g_i)X\) is the restricted lower twisted group by trace
surjectivity. The local calculation and global lift are those of
(15). Signs are immaterial on the quotient. In residue degree two
the quotient of the finite reduction group by doubles has a
nontrivial transposition action. To see it, on the good two-adic
Tate module let \(\phi\) be rational Frobenius. The primary reduction
group over the degree-two residue field identifies equivariantly
with \(\operatorname{coker}(\phi^2-1)\) on that lattice, by taking
fixed points on its rational quotient by the lattice. The rational
operator \(\phi^2-1\) is invertible since the reduction group is
finite. Modulo two the cokernel is all of \(V\). In either residue
degree the right side of (20) is therefore one regular binary
module for \(\Gamma/\langle g_i\rangle\), generated as stated.
The prescription can be lifted by the finite duality argument
above with \(2^j=2N\), since the lower primary group is killed by
\(N\) by the character sum over its \(N/2\) rational twists.

The image of \(\ker(1+g_i)\) in \(X_\Gamma\) is dual to
\(R_0/(R_0\cap(1+g_i)X)\), by self-adjointness.
The intersection is exactly the span of \(a_j\) for \(j\ne i\).
Indeed \((1+g_i)X\) is restriction of the untwisted lower group.
Every such \(a_j\) descends on a pair avoiding \(i\).
The class \(a_i\) is ramified over \(K_i\) at \(p_i\), since
\(K_i\) is unramified there, so it cannot lie in the good Kummer
condition. Residual restriction is injective and point groups are
odd, so this test takes place already on lower two-torsion.
Thus the image is exactly the \(i\)-th dual line. Its map factors
through (20), and any module generator maps to the nonzero bit.
This proves the claim and \(\dim X[2]\le D\), as \(g_i x_i=-x_i\).

For any \(\gamma\ne1\),
\(\langle x,(1+\gamma)x\rangle=0\) by alternation on the trace
to the fixed field. Hence \(\langle x,\gamma x\rangle=0\) also.
For distinct indices work on \(B\) as in (18). The signed trace of
\(x_i\) to \(K_i\) is \(2z_i\). That of \(x_j\) is
\(\operatorname{res}\operatorname{cor} z_j\) in (18), since
\(K_i,K_j\) are linearly disjoint over \(K_{ij}\) and compose to
\(K\) (the two cosets in the trace give the base change identity).
Both are traces of locally trivial classes. Transporting a translate
to \(B\) introduces the indicated sign. By adjunction,
\[
         Q_{is,jt}=\langle 2s x_i,t x_j\rangle .
\]
Thus its image is isomorphic to \(2X\) by generation and
perfectness. Raising every cyclic order of this image by one
doubling and using (15) proves (19). Even multiplicities follow
by splitting off paired generators of maximal order in a perfect
alternating group and iterating on their orthogonal complement.

### An integral relation and an exponent saving

For the uniform assertions put
\[
   L=\bigoplus_i L_i,\qquad L_i=\mathbb Z_2[\Gamma]/(1+g_i).
\]
The signed coset bases are orthonormal for the ordinary dot product.
They map onto \(X\) by the generators above. Lift the pulled-back
pairing to a rational skew matrix \(C\) commuting with \(\Gamma\)
and having zero diagonal blocks. Explicitly lift one value per
double coset for \(i<j\), extend by the two negative signs and
translation, then by skew symmetry. There is no sign conflict since
\(\langle g_i\rangle\cap\langle g_j\rangle=1\).
Thus the reduction of \(2C\) is (18).

Over \(\mathbb Q_2\), the character \(T\) occurs once per \(i\in T\),
with vector having components \(\chi_T(s)\) in that coset basis.
In the resulting basis write \(C_T^*\) for the operator block
(the star distinguishes it from the offsets). Its \(ij\) entry
is \(\sum_s \chi_T(s) C_{i1,js}\), with \(s\) ranging over the
cosets of \(g_j\) and the identity as first representative.
Twice this sum modulo the integers is
\(\langle x_i,i_Tt_Tx_j\rangle\), which is \(M[T]_{ij}/2\)
by the trace computation in Theorem 5. Consequently
\(4C_T^*\) is integral and reduces to the complete graph matrix,
so is invertible over \(\mathbb Z_2\) for every nonempty even \(T\).
In particular \(v_2(\det C)=-2D\).

If the rational Smith valuations of \(C\) are \(b_j\), its image
modulo the integral lattice has length \(\sum_j\max(0,-b_j)\).
That image is \(X\) by perfectness, of length \(mN=2D\).
Comparison with the determinant forces every \(b_j\le0\).
Thus
\[
     H=C^{-1}\text{ is integral},\qquad X\simeq L/HL,\qquad
     H_T^*=4U_T,\quad U_T=(4C_T^*)^{-1}\equiv M[T]\pmod2 .       \tag{21}
\]
Indeed the relation lattice is exactly \(C^{-1}L\). The diagonal
blocks of \(H\) vanish by skew symmetry on the character blocks.
For \(i\ne j\), in the \(ij\) block of \(H\) the two cosets
interchanged by \(g_i\) occur with opposite signs in the row
functional on \(L_j\). Therefore
\[
       2(U_T)_{ij}=\sum_{s\in\Gamma/\langle g_i,g_j\rangle}
                             h_s\chi_T(s),\qquad h_s\in\mathbb Z_2, \tag{22}
\]
using fixed representatives and \(T\) containing \(i,j\).
Indeed the row transform is twice the displayed sum, and equals
\(4(U_T)_{ij}\).

We bound denominators on inversion. Regard memberships as binary
variables. On even supports containing \(i,j\), eliminate one other
membership using parity. Every sign in (22) becomes a signed
product of factors \(1-2t_l\) in the \(m-3\) free bits. Thus in
the multilinear expansion of \((U_T)_{ij}\) a term of degree \(a\)
has valuation at least \(a-1\). Use this polynomial also off the
specified slice by ignoring the eliminated bit. Subtract the skew
matrix \(J[T]\) having ones above the diagonal in label order.
Every coefficient of the difference has valuation at least one,
by agreement modulo two and integral Boolean inversion.
Choose the same elimination for opposite entries.

The inverse of \(J[T]\) has entries \((-1)^{v-u}\) above the
diagonal in positions \(u<v\), by multiplication, hence is a
signed character of the intervening membership bits there.
Expand \(U_T^{-1}\) as the convergent geometric series about \(J[T]\).
A term with \(k\) differences of total coefficient valuation \(v\)
has \(v\ge k\) and polynomial degree at most \(v+k\) apart from
sign characters. Summing intermediate indices over all labels
requires at most \(2k\) extra membership factors to keep them in
\(T\). Thus each term is a multiple of \(2^v\) times a signed
character times a monomial of degree at most \(4v\).
On the slice containing the two outer indices, eliminating one
membership in such a monomial may introduce a parity indicator.
Equivalently sum on the original slice: fixing the monomial bits
to one imposes at most \(4v\) linear constraints on its \(m-3\)
free bits. The sum of a character on that affine space is zero
or has valuation at least \(\max(0,m-3-4v)\). This holds also
with any extra Fourier sign. Hence each sum has valuation at least
\[
      v+\max(0,m-3-4v)\ge\lceil(m-3)/4\rceil .
\]
Fourier inversion of \(C_T^*=U_T^{-1}/4\) on a signed coset
module divides the sum by \(4(N/2)=2^m\).
This proves (17).

### The first three nontrivial fields

At \(m=2\) the order and \(NX\) in Theorem 5 give (16).
At \(m=3,4\) the right side of (22) has one or two terms.
All transforms equal two modulo four. With two terms the two
possible signs give the sum and difference up to signs, so both
coefficients are even. With one term this is immediate. Therefore
\(H=2H'\) and \(X\) has exactly \(D\) cyclic factors.
At \(m=3\) the order, exponent and \(NX\) finish the count.

At \(m=4\), \(H'\) has binary rank six. Here are details independent
of the choices in lifting \(C\). Modulo two each \(L_i\) is the
group algebra of \(\Gamma/\langle g_i\rangle\simeq C_2^2\),
filtered by the augmentation ideal, with layer dimensions \(1,2,1\)
(use the two square-zero variables \(1+g\) for a basis of the
quotient). Every off-diagonal block \(ij\) sends the generator
to \(1+g_j\) times a group element in \(L_i\), since exactly one
of the two coefficients \(h_s/2\) is odd. It raises filtration
by at least one. From degree zero to degree one the map on the
four constants \(c_j\) has rows
\(\sum_{j\ne i}c_j\bar g_j\) in the two-dimensional quotient,
using additive notation. The three vectors there are the three
nonzero vectors, so the kernel consists exactly of constants
all equal. This map has rank three. The map from degree one to
two has the same rank by transposition: the dot product pairs
the bottom and top layers perfectly and induces a perfect form
on the middle layer (the orthogonal of the augmentation ideal
is the all-ones line). Thus the rank is at least six and at most
seven, since only the four-dimensional top layer can receive
further image. Alternation makes it six. Hence six factors have
order two. There are sixteen factors of total length 32 and
exponent at most eight by (17), giving the last row of (16).

The field conclusions concern the rigid case. Below full
qualification a positive \(d_T\) does not by itself separate points,
divisible classes and finite higher powers of two. Formula (14)
and the hypotheses on (15) make this distinction explicit.
At five primes we can replace the lower-field readings in (18)
by rational cochains. The first rational graph alone loses information.

## A numerical field and finite controls

**Example.** Take the certified even pool \(13,181,241,653\) and
\(q=7691\in\mathcal Q_-\). In order \(12,13,14,23,24,34\) the
six coefficients \(c(qp_ip_j)\) are
\[
                        -60,\ -60,\ -4,\ -108,\ 212,\ -4 .
\]
They are all four modulo eight. Thus all eight even twists qualify,
and for \(A=E^{(-7691)}\) over
\(\mathbb Q(\sqrt{13\cdot181},\sqrt{13\cdot241},\sqrt{13\cdot653})\)
the rank is zero and
\[
                 \mathrm{Sha}(A/K)[2^\infty]\simeq C_8^6\oplus C_4^4\oplus C_2^6 .
\]
This inference uses the theta comparison for the entries and the
offset certificate. No coefficient at the full product is needed.

From the repository root run

~~~sh
python3 research/combinatorics/replay/check_arithmetic_interlace.py
sage -python research/combinatorics/replay/check_theta_three_cycles.py
sage -python research/combinatorics/replay/check_arithmetic_interlace.py --example
~~~

The [finite checker](replay/check_arithmetic_interlace.py) enumerates
all 33,867 labelled graphs of orders one through six. It compares
rank with matching recursion, checks both extremal bounds and (5),
the four-label histogram, exact first and second raw count moments
from (7), and every Walsh coefficient in (10). The counts of equality
graphs are \(1,2,7,41,373,4649\). It also checks the binary ranks
two and six of the small \(H'\) blocks, including all 64 choices
of off-diagonal translations at \(m=4\).

Internal runs used Python 3.12.3, Sage 10.9 and g++ 13.3.0.
The [offset replay](replay/check_theta_three_cycles.py) counted the
67 indices and retained only the zero offset on the certified pool.
The example option used the same
[direct lattice counts](replay/check_code_theta.py) on the six
indices through \(1,210,355,743\), reproducing the row above.
These are finite controls. In particular they neither prove the
Gaussian limit nor compute the octic group by a separate descent.

## Eleven groups in degree sixteen

Write \(ij\) for the set \(\{i,j\}\), and similarly for larger sets.
Assume \(m=5\) and full qualification. For any family of integral
skew matrices \(W_T\equiv M[T]\pmod2\) indexed by nonempty even
sets define the binary alternating matrix
\[
  \mathcal D(W)_{ij}
    =\frac12\sum_{T\supseteq ij}(W_T)_{ij}\pmod2\quad(i\ne j).
                                                               \tag{23}
\]
There are four terms. This is the mixed second difference divided
by two, since changing the signs of two odd terms does not change
the bit. Equivalently write \(W_T=J[T]+2P_T'\), with \(J\) as
after (22). The bit is the quadratic coefficient of the upper
entry of \(P_T'\bmod2\) on the two free membership bits.

**Theorem 7 (Five primes).**
Take either \(W_T=U_T\) from (21) or
the integral entries modulo four of
[the skew lift (3)](../arithmetic/HECKE_EVEN_SECOND.md#a-skew-lift-of-the-first-matrices)
on the rational twists \(A_T\), constructed below before restriction
to any radical. Both give the same matrices
\[
  R=\mathcal D(W),\qquad S=\mathcal D(W^{-1}).
\]
Inversion here is on each support separately. Set
\(r=\operatorname{rank}_2 R,\ s=\operatorname{rank}_2 S\) and
\(\epsilon=\mathbf1_{R=S,\ R\mathbf1=0}\). Then
\[
 \operatorname{rank}_2 H=r,\qquad
 X\simeq C_2^a\oplus C_4^b\oplus C_8^c\oplus C_{16}^s,\qquad
 \begin{cases}
 a=16-2r-2\epsilon,\\
 c=a+2r-2s,\\
 b=40-r-a-c-s .
 \end{cases}                                                    \tag{24}
\]
The possible pairs are **exactly** the binary alternating matrices with
\[
      R\mathbf1=S\mathbf1,\qquad
      \sum_{i<j}R_{ij}=\sum_{i<j}S_{ij}\quad\text{in }\mathbb F_2.
                                                               \tag{25}
\]
Every pair occurs for infinitely many pools and, on each such
constructed pool, infinitely many \(q\). In fact one can fix the
first four vertices and prescribe \(R\) by choosing the fifth.
Varying \(q\) on that pool then gives every allowed \(S\).

Here are three cases. A cycle denotes its adjacency matrix.

| \(R\) | \(S\) | \((a,b,c,s)\) | \(\dim X[2]\) |
|---|---|---|---|
| zero | zero | \((14,12,14,0)\) | 40 |
| zero | four-cycle | \((16,10,12,2)\) | 40 |
| one edge | same edge | \((12,12,12,2)\) | 38 |

The first two groups occur over the **same field** for different
twists. All eleven groups can also occur for the **same curve**
over different fields. In every case the rational
pair graph is complete, the marked first forms on even supports
are identical and the order upstairs is \(2^{80}\).

To count the types from (24)–(25), the zero graph, a four-cycle
and the complete graph have ranks \(0,2,4\), even degrees and
even edge counts. Thus all six unequal ordered rank pairs occur.
Equal ranks give \(\epsilon=1\) by using the same representative
twice. For equal positive ranks one can instead use one edge
or two disjoint edges twice to obtain \(\epsilon=0\). These
eleven cases are distinct since the group recovers \(r,s\)
and then \(\epsilon\).

For comparison, [Paterson, Proposition 2.2](https://arxiv.org/pdf/2401.08828#page=5)
bounds the binary dimension for a multiquadratic field using
genus theory and a corestriction bound. Here the fixed space has
dimension five and the full trace to the base is zero in every case.
We need the positions of the classes under intermediate traces.

We first compute (24) integrally. We then compare two choices
of lifts over each quadratic field, so that the bits in (23)
can be read by first pairings there. This is what allows us to
prescribe them by choosing primes.

### The two ends of the Smith form

First use \(W=U\). Write \(e_i\) for the identity coset in \(L_i\).
In the signed bases Fourier inversion of (21) gives, for \(i\ne j\),
\[
 (s_0e_i)^tH(t_0e_j)
   =\tfrac12\sum_{T\supseteq ij}\chi_T(s_0t_0)(U_T)_{ij}.
                                                               \tag{26}
\]
This is (22) inverted. The sign is affine in the two free bits
in the exponent, so it changes zero, two or four signs. Every
entry of the block reduces to \(R_{ij}\). Likewise \(16C\) is
integral with the same formula using \(U_T^{-1}\), hence reduces
to constant blocks \(S_{ij}\). Duplicating rows and columns
preserves rank. Thus \(40-r\) factors are nontrivial and exactly
\(s\) have order sixteen, since \(C=H^{-1}\). The total length
is 80, so only \(a\) remains to be computed.

For a family \(W\) as in (23), denote the upper corrections by
\(p_{ij}(T)=(W_T-J[T])_{ij}/2\bmod2\), symmetric in the two
indices. For \(\{u,v\}=[5]\setminus ijk\) put
\[
 d_{ik}(uv;j)=p_{ik}(ijku)+p_{ik}(ijkv).
\]
Expansion of the inverse modulo four gives
\[
  S_{ij}+R_{ij}
       =\sum_{k\notin ij}\big(d_{ik}(uv;j)+d_{jk}(uv;i)\big).    \tag{27}
\]
Indeed \(J[T]^{-1}\) contributes zero to (23) by its character
formula. The correction to the inverse, after division by two,
is \(M[T]p(T)M[T]\). Its \(ij\) entry is \(p_{ij}\) plus
\(p_{ik}+p_{jk}\) for each other member \(k\), since terms with
both indices outside \(ij\) cancel. In (27) one individual
\(p_{ik}(T)\) on a four-set toggles the four edges from \(i,k\)
to the other two vertices of \(T\). This proves necessity in (25).

### Counting factors of order two

On \(B=\ker(H\bmod2)\) the alternating form
\(\beta(x,y)=x^tHy/2\bmod2\) uses arbitrary integral lifts.
Its rank is \(a\). Indeed in separate Smith bases for the left
and right kernels just the valuation-one entries contribute.
Modulo two let \(I_i\) be the augmentation ideal in \(L_i/2\),
\(I=\bigoplus I_i\) and \(I^{(h)}=\bigoplus I_i^h\).
By (26), \(B\) consists of \(I\) and constants
\(\sum c_i e_i\) with \(c\in\ker R\).

Use \(G=\Gamma\) as a binary vector space, writing its inertia
vectors as \(g_i\). Lift a product of differences using factors
\(1-g_l\). With a total of two factors on the two sides of
\(\beta\), at indices \(l,n\), (26) counts modulo two the
supports containing \(i,j,l,n\). For distinct blocks this is
one exactly when these four indices are distinct. With three
or more factors it is zero. In dimension four any four of the
five inertia vectors form a basis, so the two-factor value is
\(\det(g_i,g_j,g_l,g_n)\), also for equal blocks.

Consequently on \(I\) the form is pulled back from the perfect
exterior product on \(\bigwedge^2 G\) by the surjection
\[
 I\longrightarrow\bigwedge^2G,\qquad
     (1-g_l)e_i\longmapsto g_i\wedge g_l,\qquad I^{(2)}\mapsto0 .
\]
Here \(I_i/I_i^2=G/\langle g_i\rangle\) by the square-zero
variable description. This part has rank six. A constant \(c\)
pairs with \(I^{(2)}\) by determinants against \(\sum c_i g_i\).
These tests detect every nonzero vector by completing to a basis.
Hence constants outside the kernel of this last map contribute
twice its rank on \(\ker R\). Explicitly, split off the nonsingular
six-space, then pair a complement in the constants with dual
vectors in \(I^{(2)}\), which is orthogonal to \(I\).

The only possible remaining constant is \(w=\sum e_i\), present
if \(R\mathbf1=0\). It contributes two more to the rank precisely
if its functional on \(I\) does not factor through \(\bigwedge^2G\).
Indeed after the preceding splittings it can pair only with the
remaining radical of \(I\), and it vanishes on \(I^{(2)}\).
Write \(\lambda_{ij}=\beta((1-g_j)e_i,w)\). The diagonal and
row sums vanish. For \(i\ne j\), (26) gives
\[
 \lambda_{ij}=R_{ij}+\sum_{k\notin ij}(1+d_{ik}(uv;j)).
\]
The \(j\)-block counts all four terms, and each other block
\(k\ne i,j\) gives the halved sum of two odd entries. Thus
\(\lambda+\lambda^t=R+S\). Factorisation is precisely symmetry,
since a symmetric zero-diagonal table with zero row sums defines
an alternating form on the five generators modulo their sole
relation. This proves \(a=6+2(5-r)-2\epsilon\) and (24).

### Quadratic fields and compatible traces

For distinct \(u,v\) put \(F_{uv}=\mathbb Q(\sqrt{p_up_v})\).
For \(J_0\subseteq[5]\setminus uv\) take the two even supports
\(T,T'=T\mathbin{\triangle}uv\) agreeing with \(J_0\) outside
\(uv\). Call them a row. Write \(T_{uv}(J_0)\) for binary Selmer
over \(F_{uv}\) of \(A_T\), viewed by Shapiro on
\(V[\operatorname{Gal}(F_{uv}/\mathbb Q)]\), with coordinate
sum \(\pi\) and diagonal \(\Delta\). Let \(B_{uv}(J_0)\) be its
binary first form. This construction also works for the reference
base \(E\) with any consistent first graph, meaning that all
even first forms are principal submatrices of one graph.

We need just the first cut of
[the even-subproduct calculation](../arithmetic/HECKE_EVEN_DEGREE.md#local-conditions-and-the-first-cut).
Here the rational first forms may be nonzero. Their **sum on
the intersection** vanishes by consistency. Hence
[Morgan–Smith, (8.4) and Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=35)
give
\[
  \pi T_{uv}(J_0)=\langle a_i:i\in J_0\rangle,\qquad
  \ker\pi=\Delta\langle a_i:i\in J_0\cup uv\rangle .             \tag{28}
\]
Indeed the global space for the sum of local conditions relaxes
\(u,v\). Subtracting singleton inertia there and on \(J_0\)
leaves a base Selmer class, hence zero. Every listed class works
by nonadjacency. The diagonal is injective by absence of residual
invariants. This gives dimension \(2|J_0|+2\).

Adding a vertex \(k\) to \(J_0\) gives an inclusion of the spaces
and every old class is locally zero at \(k\). To see this, the
two conditions differ only at \(k\). At \(u,v\) both curves have
good reduction after ramification, at two the twists are unramified
and good, at 431 their ratio is square, and at \(q\) residual
cohomology vanishes even in degree two. At any retained ramified
vertex a unit twist preserves the line in residue degree one and
becomes square in degree two. At \(k\) the good and ramified
conditions are transverse of total dimension two **each** over
the places above \(k\), by the norm calculation in the cited
first cut. Relaxation adds at most two and contains the larger
space, proving the assertions by dimension.

Choose \(Y_i^{uv}\in T_{uv}(\{i\})\) tracing to \(a_i\). Put
\(b_{ij}(uv;J_0)=B_{uv}(J_0)(Y_i^{uv},Y_j^{uv})\) for \(ij\subseteq J_0\).
On \(T_{uv}(J_0)\) the difference on adding \(k\) kills
\(\ker\pi\) against the whole space. Indeed adjunction pairs
a diagonal generator with a lift by the rational pairing on a
parent containing that generator, evaluated on the trace. These
bits agree in the two rows. In particular
\[
    b_{ij}(uv;ij)+b_{ij}(uv;ijk)                                \tag{29}
\]
is independent of the lifts. Diagonal versus diagonal always gives
zero because the trace is zero.

### Reading the integral entries on a row

First construct lifts from (21). Fix \(i\in J_0\), put
\(B_0=\operatorname{Gal}(K/F_{uv})\), \(\eta=\chi_T|_{B_0}\)
and \(N_\eta=\sum_{g\in B_0}\eta(g)g\). In \(L_i\) let
\(y_i=(v_{T,i}+v_{T',i})/2\), where \(v_{T,i}\) is the
character vector used in (21). Thus \(y_i\) is the signed sum
over \(B_0/\langle g_i\rangle\). We claim
\[
                   H y_i/2\in N_\eta L .
\]
Indeed its block at \(l\) is the sum of
\((U_T)_{li}v_{T,l}\) and the primed term, omitting absent
terms. For \(l\notin uv\) this sum is even, since both terms
are present or both absent and the parities agree. On such a
block the signed norm image is twice the integral \(\eta\)-space
if \(g_l\) has sign minus, and zero otherwise. For \(l\in uv\)
the action on cosets is free over \(B_0\), so the entire integral
\(\eta\)-space is the norm image. This proves the claim.

By trace surjectivity and restriction injectivity in Theorem 5
this class in \(X[2]\) comes from a unique binary class over
\(F_{uv}\) on the row. Its restriction is independent of \(J_0\),
as \(y_i\bmod2\) is independent and \(HL\) is the relation
lattice. Its trace to \(\mathbb Q\) is \(a_i\). In fact summing
the two translates with the appropriate sign replaces \(y_i\)
by \(v_{T,i}\), and \(Hv_{T,i}/2\) pairs with the generators
\(x_l\) by \(\delta_{il}/2\) since \(HC=1\). This characterizes
the restricted \(a_i\) in the invariant group. Thus these are
lifts \(Y_i^{uv}\) as in (28). To compute their pairing take
\(z\in L\) with \(N_\eta z=Hy_j/2\). Adjunction gives
\[
 \frac{b_{ij}(uv;J_0)}2
 =-\frac{y_i^t z}{2}
 =-\frac{y_i^t H y_j}{32}
 =-\frac{(U_T)_{ij}+(U_{T'})_{ij}}4\pmod{\mathbb Z_2}.           \tag{30}
\]
Here \(N_\eta y_i=8y_i\), and the two character vectors
within a block are orthogonal of squared length eight.
The sign is immaterial for this binary value.

We now prove (30) with \(U\) replaced by the rational skew lift
\(W\) and with a second compatible choice of \(Y\). The restriction
of the second pairing to the surviving radical gives no information
here since every nonempty even first matrix is invertible.

Use [compatible lifts with local errors](../arithmetic/HECKE_EVEN_SECOND.md#compatible-lifts-with-local-errors),
taking the base \(A\). The pointwise construction there needs
only base Selmer vanishing, the vertex switches and the one-bit
local choices. These hold here by Theorem 1 and the local checks
above, including the unramified choice at two and vanishing at
\(q\). In detail choose local eight-Kummer cocycles \(F_{i,w}^T\)
with \(4F_{i,w}^T=a_i\) exactly on representatives. At each other
vertex write \(a_i=dP\) locally with \(P\in V\) and use the
twisted coboundary of a fixed point mapping to \(P\) under four. Elsewhere choose one lift per local twist
bit. Then \(2F_{i,w}^T\) is affine on the slice containing \(i\)
with increments in \(V\). Choose global four-torsion cocycles
\(X_i^T\) doubling to \(a_i\) with errors
\[
           e_{i,w}^T=X_i^T-2F_{i,w}^T
\]
in the base binary Kummer condition in cohomology. Poitou–Tate
as in the cited construction gives these at the origin and unit
neighbours. Interpolate affinely with increments in \(V\).
Changing the sign action in the cocycle equation adds the relative
character cupped with \(a_i\), so the interpolation works on the
entire slice. At a switched vertex \(l\) the unramified error
bit is the rational first entry \(il\), by pairing with \(a_l\).
Choose cochains \(2f_i^T=X_i^T\) in eight-torsion and use exactly
\[
   (W_T)_{ij}/4=\sum_w\operatorname{inv}_w
   (F_{j,w}^T\smile_8 f_i^T-\epsilon_{ij}^T),\qquad
   d\epsilon_{ij}^T=a_j\smile_2 df_i^T                         \tag{31}
\]
from the skew lift. Its doubling is the first entry divided by
two. We need only the upper triangle, completed by skew symmetry.

On the product of the parents use the sum and difference isogeny
\(\phi\) to the Weil restriction, with adjoint \(\psi\) and
\(\psi\phi=2\). In geometric coordinates put
\(Y_i=\phi(X_i^T,X_i^{T'})\). Its sum is \(a_i\), and its two
coordinates in \(V\) are independent of the row for fixed \(i,u,v\)
by affine interpolation. Suppress the place and write tuples
without superscripts. Locally \(Y_i=2\phi F_i+\Delta E_i\),
where \(E_i=e_i^T+e_i^{T'}\). The class of \(E_i\) vanishes
where both parents are switched, by consistent first entries.
Elsewhere it is Kummer on an unswitched parent, so \(\Delta E_i\)
is Kummer. This proves membership. Here \(\phi F_i\) takes values
in four-torsion because \(\phi\) kills the diagonal on \(V\).

For precision about the remaining errors, take a local four-Kummer
lift \(G_i\) doubling to \(\Delta E_i\). Use \(\phi f_i\) globally
and \(\phi F_i+G_i\) locally in
[Morgan–Smith, Definition 3.8 and Lemma 3.9](../arithmetic/sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=15).
Their difference \(D_i=\phi(f_i-F_i)-G_i\) lies in the induced
two-torsion. Its sum \(\pi D_i\) is a cocycle since its
differential before summing is diagonal. The sum of the two
primitives in (31) works since
\(d\phi f_i=\Delta(df_i^T+df_i^{T'})\) and \(\pi Y_j=a_j\).
The \(2\phi F_j\) part of \(Y_j\smile_2 D_i\) equals
\(\phi F_j\smile_4 D_i\). Local Kummer isotropy removes
\(\phi F_i+G_i\) in the latter cup, and
\(\phi F_j\smile_4\phi f_i\) is the sum of the parent eight-cups
in geometric coordinates. Indeed write their parent values
as \((P_0,P_1),(Q_0,Q_1)\) in symplectic coordinates modulo
eight, including the Galois action on the second argument.
Each pair agrees modulo two. The four-torsion coordinates are
\((P_0\pm P_1)/2\) and \((Q_0\pm Q_1)/2\) modulo four.
Adding their two determinant pairings divided by four gives
\((\det(P_0,Q_0)+\det(P_1,Q_1))/8\) modulo one.

The extra cup is \(E_j\smile_2\pi D_i\). It has zero invariant.
At a common switched place \(E_j\) is locally trivial. Otherwise
take an unswitched parent. Since \(\psi\Delta=0\) on binary
points, \(\psi G_i\) is binary and Kummer on each parent, and
\(\psi D_i=(\pi D_i,\pi D_i)=e_i-\psi G_i\).
Thus \(\pi D_i\) and \(E_j\) are both Kummer on the chosen parent.
This proves (30) for (31), including the contributions away from
the radicals.

### Why the choices disappear

Equation (30) says \(b_{ij}(uv;J_0)=1+p_{ij}(T)+p_{ij}(T')\).
Thus (29) equals \(R_{ij}\), for either construction. Moreover
(27) becomes
\[
  S_{ij}+R_{ij}
     =\sum_{k\notin ij}\big(b_{ik}(uv;ijk)+b_{jk}(uv;ijk)\big),
       \qquad uv=[5]\setminus ijk .                              \tag{32}
\]
Here one needs compatible choices across the three directions.

Both constructions satisfy the following identity after restriction
to \(K\) in residual cohomology. For \(u,v,l\) distinct and
different from \(i\),
\[
                Y_i^{uv}+Y_i^{ul}+Y_i^{vl}=a_i .                 \tag{33}
\]
For the integral construction the indicators of the three kernels
of the characters \(uv,ul,vl\) sum to one modulo two on the
cosets of \(g_i\). Apply \(H/2\) as in the trace calculation.
For the cochain construction the first coordinate is \(a_i\)
plus the increment of \(X_i\) in direction \(uv\), and the
three increments sum to zero. Use the identity embedding for
Shapiro throughout.

Two such choices differ at \(i,uv\) by a diagonal combination
of \(a_i,a_u,a_v\) by (28). Write \(h_i^{uv}\) for the sum of
its coefficients. These bits sum to zero on each triangle by (33),
independence and residual restriction injectivity. As the first
graph is complete, the change in \(b_{ik}(uv;ijk)\) is
\(h_i^{uv}+h_k^{uv}\) by adjunction. In (32) the two \(k\)
terms cancel and the other terms sum over triangles. This proves
agreement for \(S\). It also lets us compute (32) with any lifts
satisfying (33).

The interpretation of (29) uses binary data alone. By (8.4)
of Morgan–Smith the sum of the two first pairings on the common
space is the obstruction pairing for adjoining \(\sqrt{p_kp_v}\)
over \(F_{uv}\). Its sequence has diagonal and sum maps on the
induced binary modules. The global intersection is \(T_{uv}(ij)\).
The local sum relaxes at \(k\) and agrees with both parents
elsewhere. The binary **middle** conditions are Kummer
on the biquadratic field. All these conditions on the three
modules are unchanged on replacing \(A\) by \(E\). Indeed at
a vertex with ramification in the field the inducing twist becomes
good, and at other pool vertices use the same unit comparisons
as in (28). At two use good unramified twisting over each completion.
At 431 both roots split and the multiplicative discriminant has
odd valuation. At infinity use the negative discriminant and at
\(q\) use the three-cycle. See the [signed local conditions](THETA_THREE_CYCLES.md#the-local-conditions).
Thus (29) can be prescribed **before** choosing \(q\), even if
the reference pair bits are not all ones. Equivalently, on
\(A_{ij}\) over the biquadratic field \(K_{ij}\), binary Selmer
has dimension \(14-2R_{ij}\). Indeed its trace kernel has dimension
eight by (28) for \(ijk\) and relaxation at \(k\) (the dimension
bound from \(ij\) is already attained). The image has dimension
\(6-2R_{ij}\) by Theorem 8.4 on the common six-space, since the
sum factors through its two-dimensional trace by (29).

### Prescribing all ten entries of R

Work first on \(E\). Use the
[third-vertex insertion lemma](ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing)
to choose four vertices, each \(1\bmod8\), each \(13\bmod431\)
and each \(1\) modulo earlier vertices, with no adjacencies and
all insertion bits zero. At the fifth vertex \(p\) keep these
requirements. The lemma supplies a nonempty Frobenius condition.
We explain how to refine it. In this construction the vertices
split at one another in all the indicated quadratic roots.

We use the following two facts from the insertion proof and the
[local comparison (5)–(6)](../arithmetic/HECKE_SHA_PROGRAMMING.md#the-local-comparison).

* Besides congruences, residual action and the old singleton values,
  the tests at \(p\) use primitives of old singleton cups and
  cocycles on a single quadratic induction of \(V\) with sum
  an old singleton. For the old-pair changes use a reference
  prime with the same labels. For changes with \(p\) an endpoint
  use the induced lifts in the insertion proof.
* For common locally zero inputs \(X,Y\) at two new primes, the
  change of first pairing under the relative twist by their
  product is the sum of the two Frobenius bits
  \[
    \gamma(\sigma)+e(P,Y(\sigma)),\qquad
    (\sigma-1)P=X(\sigma),\qquad d\gamma=X\smile Y .             \tag{34}
  \]
  The ratio must split at the old bad places, as it does here.
  The formula works also on the quadratic induction, with the
  direct sum Weil pairing. Local isotropy gives the primitive.
  Remove extra odd inertia as in the comparison. If \(a,b\)
  fix the module then left multiplication by \([a,b]\) fixes
  all cocycle values and changes the bit by
  \[
                   e(X(a),Y(b))+e(X(b),Y(a)).                   \tag{35}
  \]
  This follows by comparing \(ab\) and \(ba\) in the differential.
  The bit is conjugacy invariant on the stated local locus.

For each old \(i\) take \(f_i\) fixing the residual action and
quadratic characters, zero on all other singletons and with
arbitrary prescribed value on \(a_i\). One may take products of
pairs of conjugates of inertia at \(i\). Each conjugate gives
one of the three nonzero vectors by the residual \(S_3\) action,
and the other singletons are unramified. Let \(\tau_u\) be inertia
switching the root at \(u\). On a cocycle \(Z\) for any of the
binary inductions, if \(f\) acts trivially on the module then
\[
                   Z([\tau_u,f])=(\tau_u-1)Z(f).                 \tag{36}
\]

First treat the four entries with endpoint \(p\). For \(i\)
write \(u,v,l\) for the three remaining old vertices. On the
quadratic induction at \(uv\) choose \(Y_i\) as in (28).
For the extension adjoining \(\sqrt{p_lp_v}\) we can lift it
through block sum to a binary Selmer cocycle \(Z_i\) on the
four coordinates over the biquadratic field, using supports
with outside index \(i\) only (base twist \(iv\)).
Indeed the two quadratic spaces have outside sets \(i,il\),
and the difference of their first pairings kills the diagonal
by (28) and hence factors through a line. It vanishes by
alternation. Theorem 8.4 gives \(Z_i\), chosen before \(p\).

Now change the outside sets to \(ip,ipl\) by twisting by \(p p_v\).
At old vertices the new unit \(p\) is square and the factor \(p_v\)
is absorbed at \(v\) after ramification, with all other unit
comparisons as above. At two and 431 the ratio is square.
Thus \(Z_i\) still satisfies every middle condition except
possibly at \(p\). There \(Y_i\) is locally zero by (28), so
the unramified value of \(Z_i\) modulo Frobenius minus one
is diagonal for the block sum, say \((z,z)\) in two blocks
of two. In the obstruction pairing take the global lift \(Z_i\)
and a local coboundary lift at \(p\). By Definition 3.2 the
only term is the unramified class \(z\) paired with a lift
\(Y_p\) of \(a_p\). We can choose its inertia to be \((m,0)\),
\(m\) the nonzero fixed vector of transposition Frobenius. Indeed
localisation of \(T_{uv}(\{p\})\) fills the two ramified lines
by (28) and transversality, and that inertia forces trace \(a_p\).
Thus \(R_{ip}\) is the bit of the first component of \(z\) in
the one-dimensional coinvariant space. This uses just the perfect
local pairing of the unramified and transverse lines. It is the
split case of [the input calculation (9)–(10)](../arithmetic/HECKE_EVEN_DEGREE.md#the-last-prime-as-input).
Either component gives the same bit by lift independence.

Multiply Frobenius on the left by
\([\,\tau_l,[\tau_u,f_i]\,]\). It fixes all initial tests.
Indeed the inner commutator has zero singleton values, so the
outer one fixes their primitives by (35), and two differences
kill every one-root induction. On \(Z_i\) the two differences
in (36) give the full four-coordinate norm, duplicating
\(a_i(f_i)\) in every coordinate. Choose that value nonzero
in the coinvariants. This flips precisely \(R_{ip}\) among
the four endpoint entries. On another \(Z_j\) the differences
either vanish or give the full norm of a vector with sum
\(a_j(f_i)=0\). We may therefore prescribe the four bits.

For each old pair \(ij\) use its two other old vertices \(u,v\)
in (29), so \(k\) is the new vertex. Fix the two lifts at \(uv\)
before choosing \(p\). They are locally zero at every admitted
\(p\) by (28). The first term of (29) is fixed and the second
varies by (34). Use
\[
                       [[\tau_u,f_i],f_j]
\]
with endpoint values pairing to one. Both inner arguments of
the outer commutator act trivially on every module. It therefore
fixes all \(Z\)'s and the one-root cocycles. It fixes singleton
primitives since \([\tau_u,f_i]\) has zero singleton values.
In (35) the first argument of the pairing has been acted on
by \(\tau_u-1\), the norm on the two coordinates. Pairing this
with the other vector reads the pairing of their sums. Thus only
the two selected endpoints contribute and their bit changes by
one. This prescribes the remaining six entries.

All actions, cocycles, congruences and primitives used for the
moving prime factor through a common finite Galois quotient by
continuity. The comparisons are made within the initial Frobenius
condition, each translation preserving it. One may start from
an admissible prime outside the finite ramification set and apply
Chebotarev after each translation. The calculation of an endpoint
bit is invariant under conjugacy since changes of the selected
place merely permute the two equivalent readings. This gives
infinitely many distinct fifth primes for every \(R\).

### Varying the inverse differences

On a fixed constructed pool choose \(q\in\mathcal Q_-\) giving
the complete first graph by Theorem 1. Fix its congruences at
eight, 431 and the pool primes. As \(q\) varies with these labels,
the binary spaces (28) remain unchanged, as in the comparison
after (33). Keep one system of lifts satisfying (33). At a new
three-cycle prime their local classes vanish, since Frobenius
minus one is invertible also on the two-coordinate induction
(the square still acts by a three-cycle). Thus (34) applies both
to the rational first entries and to every \(b\) in (32).

Choose three distinct vertices \(i,k,u\). Translate Frobenius
by \([[\tau_u,f_i],f_k]\) with singleton values pairing to one.
It fixes the rational graph, since the inner commutator is zero
on all singletons. By (35)–(36) it changes exactly the \(b\)'s
with endpoints \(i,k\) and quadratic direction containing \(u\).
If \(a',b'\) are the other two vertices, (32) therefore toggles
the four edges between \(\{i,k\}\) and \(\{a',b'\}\). In detail,
a term using endpoints \(i,k\) in \(S_{ij}\) has direction the
complement of \(ijk\), so \(j\) can be \(a'\) or \(b'\) and
cannot be \(u\). The same holds starting at \(k\). The matrix
\(R\) stays fixed by (29).

These are all four-cycles. They span precisely the space of
even-degree graphs with even edge count. Indeed the six triangles
through a fixed vertex form a basis for the even-degree space,
by reading the six opposite edges. Even sums of basis triangles
are generated by sums of two sharing an edge, since the graph
of incident pairs on the other four vertices is connected.
Each such sum is a four-cycle. This proves sufficiency in (25)
by Chebotarev in the common finite quotient, and completes (24).

To keep the curve fixed, take any finite list of targets
\((R,S)\) obeying (25), using the same first four primes and a
distinct fifth prime for each. Prescribe the complete graph on
each pool at once. Only the union of their pair lists is needed. The [signed comparison on each pair](THETA_THREE_CYCLES.md#the-joint-distribution)
uses its own singleton primitive. The commutator \([f_i,f_j]\)
flips just that pair, since every other singleton vanishes on
the selected inertia products. The four-cycle translations on
one pool preserve (32) on every other pool. Indeed the private
fifth vertex is either an endpoint \(i,k\) or the omitted
vertex \(u\). In the first case its singleton evaluation is
absent on every other pool, and in the second its inertia acts
trivially on their quadratic directions. Formula (35) then gives
zero. Thus one common negative three-cycle twist realises all
the targets, in particular all eleven types. The fields are
distinct by ramification. This proves
arithmetic nonuniqueness already at the first size beyond (16).
The argument makes no assertion of a classification at \(m\ge6\).

### Finite checks for degree sixteen

Run at the repository root with CPython 3.12.3.

~~~sh
python3 research/combinatorics/replay/check_interlace_five.py
~~~

The [checker](replay/check_interlace_five.py) enumerates all
\(1024\cdot32\) allowed pairs by the four-cycle span and checks
the eleven resulting tuples in the order of (24). For each pair
it also chooses one deterministic integral lift, inverts the
individual blocks modulo four and checks (26) and the Smith
multiplicities directly modulo 32. The internal run passed.
The lift checks sample the lower coefficients. The proof of
realisation is by prime selection above, without a numerical
field descent. No probability law for the unreduced entries of
(31) is used.
