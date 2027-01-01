# Selection costs for planes and higher Pfaffians

One moving prime gives a uniform alternating form on the pivot half of
the primes. Rank two makes a typical coordinate one with probability
close to \(3/8\). Removing rank two costs one block of \(t\) bits in
dimension \(t\) for a linear message space. Removing rank four as well
costs a second block. The price repeats all the way to \(1/2\).
See [S6–S9](#selection-at-every-fixed-pfaffian-order) for higher bits.
The third bit has its first two steps at \(105/256\) and \(3885/8192\)
for random four-spaces. [S10](#exact-third-bit-costs-with-an-affine-restriction-on-inputs)
gives the sharp third-bit costs with arbitrary supports and further
selection inside affine restrictions. General supports can move later steps.

The converse has to explain why an arbitrary selector must pay for
these blocks even when the planes are chosen to favour particular
forms. We find a large subspace of variations supported on too few
coordinates. Few selected words can share one of its cosets. A bound on
the distribution of contraction ranks gives the sharp constant.

## Model and conclusion

Use the [single second-bit model](THETA_GRASSMANN.md#model-and-arithmetic-inputs)
with one moving prime, \(m\) fixed primes, globally vanishing first bits
and one unmodified reading per coordinate. Selection may inspect the
output. Its relative natural density \(\beta>0\) is taken at each **fixed**
finite design among admissible moving primes. The selected law is uniform
on a binary code of length \(n\), size \(2^k\) and minimum Hamming distance
\(d\). Write
\[
 c=-\log_2\beta,\qquad G(x)=1-H_2(x),\qquad
 b_j=(1-4^{-j})/2\quad(j\ge0).
\]
The arithmetic inputs are [Theorems 1–2 and Proposition 4](THETA_GRASSMANN.md).
They give the pivot construction and the finite affine mixture. Their
arithmetic review status is unchanged. No uniform error in prime height
is needed.

**Theorem S1 (Sharp selection cost).**
Fix \(0<\delta<1/2\) and take the unique \(s\ge0\) with
\(b_s<\delta\le b_{s+1}\). For every \(0<R\le G(\delta)\) the minimum
asymptotic cost \(c/\sqrt n\) at \(k/n\to R\) and
\(\liminf d/n\ge\delta\), with \(m=O(\sqrt n)\), is
\[
                              s\sqrt{2R}.                         \tag{1}
\]
More precisely, every such sequence, including nonlinear codes,
has \(c\ge s\sqrt{2k}-O(1)\). This lower bound needs only \(k=\Omega(n)\)
and \(\liminf d/n>b_s\), with the same pool hypothesis. Linear codes
attain \(c=s\sqrt{2k}+O(1)\), with \(k=Rn+O(\sqrt n)\) and \(d/n\to\delta\)
when \(R=G(\delta)\). The construction uses at most
\((4+o(1))\sqrt{2k}\) fixed primes and
\((3/2+o(1))\sqrt{2k}\) prime factors per index.

For a **hard requirement** \(d\ge\lceil\delta n\rceil\) at all large
lengths, instead use \(b_s\le\delta<b_{s+1}\). Formula (1) still holds
with this convention. At \(\delta=b_s>0\) the lower bound is
\(s\sqrt{2k}-O(\log n)\). In particular the following costs differ at
the endpoints.

| Limiting distance required | Minimum leading cost in units of \(\sqrt{2k}\) | Sufficient minimum matrix rank |
|---|---:|---:|
| \(0<\delta\le3/8\) | 0 | 2 |
| \(3/8<\delta\le15/32\) | 1 | 4 |
| \(15/32<\delta\le63/128\) | 2 | 6 |
| \(63/128<\delta\le255/512\) | 3 | 8 |

Thus every fixed positive-rate point on the Gilbert–Varshamov curve
above \(3/8\) costs \(2^{-\Theta(\sqrt n)}\) in density. No fixed
multiple of \(\sqrt{2k}\) suffices for all distances below \(1/2\).
The constants in units of \(\sqrt n\) include the rate factor in (1).
The converse bounds selection even outside the displayed rate range.
It does not bound the rates of exceptional designs by \(G(\delta)\).

## The exact rank restriction

Let \(W=\mathbb F_2^t\), \(K=\binom t2\), \(h=\lfloor t/2\rfloor\) and
\(a=K/h\), equal to \(t\) for odd \(t\) and \(t-1\) for even \(t\).
A restriction \(A\subseteq\operatorname{Alt}(W)\) has rank distance
\(2s+2\) or more if every nonzero **difference** has rank at least
\(2s+2\). For a linear space it suffices to test its nonzero elements.

**Proposition S2 (Exact message counts).**
For \(t\ge2\) and \(0\le s<h\), the maximum number of information bits
under this restriction is
\[
 \begin{array}{ll}
 K-st & \text{for additive sets or their translates},\\
 K-sa & \text{for arbitrary sets}.
 \end{array}                                                       \tag{2}
\]
On the pivot branch the corresponding costs among all admissible
primes are \(1+st\) and \(1+sa\). The first bit of cost selects the
pivot. For example in dimension four the maxima at rank four are
four and eight messages respectively.

**Additive case.** Apply [Paolo Santonastaso, *The Cooperstein conjecture
and additive alternating d-codes*, arXiv:2611.22622v1, Theorem 1.2](https://arxiv.org/pdf/2611.22622v1#page=3)
with field size two, matrix order \(t\) and even distance \(2s+2\le2h\).
Additive subgroups here are binary linear spaces. The exponent is
\(t(t-2s-1)/2=K-st\). For \(s>0\) the upper bound uses the indicator
of rank at most \(2s\) on a subspace. Its degree is at most \(K-st\)
by Proposition 3.1 and Theorem 4.6 there. On a larger binary subspace
the indicator sums to zero modulo two, since every monomial misses
a variable. The zero matrix therefore forces another solution
(Theorems 5.1–5.2). The bound at \(s=0\) counts all forms.

For attainment one can use [Proposition 5.3, equations (27)–(28)](https://arxiv.org/pdf/2611.22622v1#page=19).
In the trace representation \(B(x,y)=\operatorname{Tr}(f(x)y)\) over
\(\mathbb F_{2^t}\), keep the powers \(x^{2^i}\) for
\(s+1\le i\le t-s-1\). Pair coefficients by
\(c_{t-i}=c_i^{2^{t-i}}\), with the middle coefficient in the half-degree
subfield for even \(t\). Paired terms cancel on the diagonal, and
the middle diagonal term has zero relative trace. Distinct indices
give independent coefficients before pairing, by the root bound and
nondegenerate trace. There are \(K-st\) free bits. Precomposing with
the inverse of \(x\mapsto x^{2^{s+1}}\) leaves a nonzero polynomial
of degree at most \(2^{t-2s-2}\) for any nonzero message, as required.

**Arbitrary sets.** The relevant results are Delsarte and Goethals,
*Alternating bilinear forms over GF(q)*, Theorems 4(i) and 9, as
stated and constructed in [K.-U. Schmidt, *Symmetric bilinear forms
over finite fields of even characteristic*, Theorem 6 and §4.1](https://math.uni-paderborn.de/fileadmin-eim/mathematik/AG-Diskrete_Mathematik/Publications-schmidt/bilinear.pdf#page=8).
Here is a binary proof including the parity effect.

Use normalized Fourier coefficients on alternating forms, with characters
indexed by \(T\in\bigwedge^2W\) via the natural pairing. Write
\(z(B)=2^{-\operatorname{rk}B}\). For \(0\le j\le h\) put
\[
 F_j(B)=\prod_{\ell=0}^{j-1}
       \frac{4^h z(B)-4^\ell}{4^j-4^\ell}.
\]
It is nonnegative, vanishing exactly at ranks above \(2(h-j)\).
With the analogous definition on bivectors,
\[
                     \widehat F_j(T)=2^{-aj}F_{h-j}(T).             \tag{3}
\]
Indeed \(z(B)\) is the mean of \((-1)^{B(x,y)}\) on uniform independent
vectors. Thus the transform of \(z^i\) is the law of a sum of \(i\)
independent random wedges. It depends only on rank by change of basis,
vanishes above rank \(2i\), and is positive at rank \(2i\).
By triangularity these transforms through \(i=h-j\) span all functions
of rank supported up to \(2(h-j)\), also with the two spaces exchanged.
Fourier inversion therefore makes \(\widehat F_j\) a polynomial of
degree at most \(h-j\) in \(z(T)\). Its support is confined to rank
at most \(2j\) by the forward transform. The \(h-j\) distinct roots
determine it up to a scalar.

At rank \(2j\), \(F_{h-j}(T)=1\), and only the leading power in \(F_j\)
contributes. A sum of \(j\) wedges giving this \(T\) uses a basis of its
support in which \(T\) is the standard symplectic bivector. There are
\(\prod_{i=1}^j(4^i-1)2^{2i-1}\) such bases, choosing a nonzero vector
and a partner pairing to one for the inverse form, then passing to
the orthogonal complement. Multiplying this count by
\(2^{-2tj}4^{hj}/\prod_{\ell<j}(4^j-4^\ell)\) gives \(2^{-aj}\),
proving (3). Set \(j=h-s\). The sum of \(F_j\) over ordered differences
in \(A\) is \(|A|F_j(0)\). Indeed, writing \(\chi_T\) for the corresponding sign character,
the sum also equals
\(\sum_T\widehat F_j(T)|\sum_{B\in A}\chi_T(B)|^2\).
Every contribution is nonnegative by (3). The constant term alone is
\(|A|^2 2^{-aj} F_{h-j}(0)\). The two values at zero agree by the symmetry
of the product (the Gaussian binomial coefficient), giving (2).

Odd \(t\) is already attained. For even \(t\) put \(u=t-1\),
\(v=h-s-1\). Use Schmidt's (27) and Theorem 12 on \(\mathbb F_{2^u}\),
\[
 B(x,y)=\operatorname{Tr}\left(\lambda_0xy+
 \sum_{i=1}^v\lambda_i(x^{2^i}y+xy^{2^i})\right).
\]
The symmetric matrices have \(u(v+1)=K-sa\) free bits and nonzero
rank at least \(u-2v=2s+1\). Indeed the trace polynomial indices
are \(-v,\ldots,v\) modulo \(u\), distinct and shifted to \(0,\ldots,2v\)
by precomposition with the \(v\)-th Frobenius power. Apply the same
root bound as above. With \(l_B\) the diagonal column, use Schmidt's
map from §2, equation (7),
\[
 \Phi(B)=\begin{pmatrix} B+l_Bl_B^T & l_B\\ l_B^T &0\end{pmatrix}.
\]
This is alternating. For \(D=B+C\), the difference
\(\Phi(B)+\Phi(C)\) is congruent to \(\Phi(D)\) by the shear
\((x,e)\mapsto(x,e+l_B^Tx)\). The first \(u\) columns of \(\Phi(D)\)
have rank at least \(\operatorname{rk}D\), by their last row and upper
block. Even rank gives the required \(2s+2\). Finally the uniform form
on the pivot half assigns mass \(2^{-K-1}\) to each message, proving
the cost assertions.

## What a random puncturing achieves

**Theorem S3 (Typical distance and exact optimal densities).**
Fix \(s\ge0\), let \(K/n\to R\in(0,1)\), and choose either optimal
set in (2) before independently choosing a uniformly random list of
\(n\) distinct planes. The full evaluation map \(E\) is injective with
probability tending to one. The restricted code has
\[
           d/n\ \longrightarrow\ \min(b_{s+1},H_2^{-1}(1-R))        \tag{4}
\]
in probability. In fact (4) holds for every predetermined sequence
of sets with \(K-o(n)\) information bits and minimum rank distance
exactly \(2s+2\).

If \(b_s<\delta<b_{s+1}\) and \(K\le nG(\delta)\), with probability
tending to one the **maximum** density yielding a uniform code with
\(d\ge\lceil\delta n\rceil\) and more than \(2^{2t}\) words in this pivot design is
\[
           2^{-1-st}\quad\text{for linear codes},\qquad
           2^{-1-sa}\quad\text{for arbitrary codes}.                \tag{5}
\]
The maximization allows selection after seeing the planes and use of
both branches. The linear equality only needs \(K-st\le nG(\delta)\).

**Proof.** By (2) with the next rank threshold, each optimal set has a
pair at the stated minimum rank for sufficiently large \(t\). Recall the
[proof of Theorem 3](THETA_GRASSMANN.md#the-distance-of-a-random-puncturing).
It supplies injectivity and permits independent sampling with replacement,
since the collision probability is \(o(1)\). A rank \(r\) difference
has binomial weight with success probability
\[
 p_r=\frac{1-2^{-r}}{2(1-2^{-t})(1-2^{1-t})}.
\]
A minimum-rank pair gives the first upper bound in (4). For the second,
translate one message to zero and greedily pack the translated set,
starting at zero, at rank separation \(L=\lceil4\log_2 n\rceil\).
Each deletion costs at most \(2^{2tL}\) forms by matrix factorization.
After dropping zero there are \(2^{Rn-o(n)}\) nonzero differences from
the chosen message. For any two of them the two ranks and the rank of
their sum are at least \(L\). The three sign means are \(O(n^{-4})\),
so any two prescribed output strings have joint probability
\((1+o(1))4^{-n}\) uniformly. At weight \(\lfloor nx\rfloor\) for
\(H_2^{-1}(1-R)<x<1/2\), the count has exponentially growing mean
and variance at most the mean plus \(o(1)\) times its square. This
proves the second upper bound.

For fixed \(0<x<b_{s+1}\), among all nonzero differences of rank below
\(L\) the means are at least \(b_{s+1}n\). The same count \(2^{2tL}\)
and an exponential binomial tail exclude weights \(\le nx\) with high
probability. At higher ranks the expected number of differences of
weight \(\le nx\) is at most
\[
                 O_x(n^{-1/2})\,2^{K-nG(x)}.
\]
Indeed each string has probability \((1+o(1))2^{-n}\), and the
binomial sum is bounded by a constant times its last term. We counted
**distinct differences**, at most \(2^K\) even for a nonlinear set.
For an additive optimum one can replace \(K\) by \(K-st\).
This proves (4) and the lower bounds in (5), using \(x=\delta\).

Conversely, with high probability every nonzero form of rank at most
\(2s\) has weight strictly below \(\delta n\), by the fixed gap and the
same low-rank count. Thus the inverse image of any eligible code has
rank distance at least \(2s+2\). It is linear if the code is linear.
Theorem 1 of the pivot construction supplies only ranks zero and two
off the pivot. Any code containing a higher rank word gets at most
\(2^{-K-1}\) mass for that word, hence at most \(|C|2^{-K-1}\) total
selected mass by uniformity. Apply (2).

There are fewer than \(2^{2t}\) messages of rank at most two and both
optima in (2) exceed this cutoff eventually. This proves (5).

**Why the size condition matters.** If the only size requirement is
at least two words, (5) has one exception. For odd \(t\), \(s=1\)
and arbitrary codes the optimum with high probability is
\[
             \frac{2^t-5}{3}\left(2^{-K-1}+3\cdot 2^{-2t}\right).
\]
Here arbitrary cardinalities are allowed. Indeed every rank-two message
has the mass in parentheses, counting its six ordered bases off the
pivot. When \(s=0\) even this mass times the total number
\(1+(2^t-1)(2^t-2)/6\) of low-rank messages is below \(1/2\) eventually.
When \(s\ge2\) two such low-rank messages cannot coexist. For \(s=1\)
a code confined to low ranks must omit zero and consist of rank-two
forms whose dual planes meet pairwise only in zero. Their differences
then have rank four and simultaneously clear the distance requirement
with high probability by the same tail bound.

The maximum number of such planes is \((2^t-1)/3\) for even \(t\)
and \((2^t-5)/3\) for odd \(t\), the binary line case of
[Honold, Kiermaier and Kurz, Corollary 1 and the preceding construction](https://epub.uni-bayreuth.de/id/eprint/3244/3/partial_spreads_and_vsp_rev_arxiv.pdf#page=8).
Count nonzero points in triples. A single uncovered point is impossible
since both the whole space and each plane sum to zero. Starting from
one plane in dimensions two and three, split off two dimensions and
identify the complement with \(\mathbb F_{2^{t-2}}\). Keep the previous
planes in the complement and add the graphs of all scalar multiples
of a linear injection of the two-space into the field. This adds \(2^{t-2}\)
disjoint planes. All their words have equal mass, so selecting these
outputs attains the claimed alternative. Comparing with (5) gives the
exception. Its rate tends to zero.

## A lower tail bound for contractions

A deterministic list of planes can weight low ranks unevenly or even
kill some. We need many independent variations **after** evaluation.
For \(M\subseteq\bigwedge^2Y\) a subspace, \(\dim Y=m\), write
\[
 r_M(f)=\dim\iota_f M,\qquad
 \iota_f(x\wedge y)=f(x)y+f(y)x,\qquad f\in Y^\vee .
\]

**Lemma S4 (Contraction ranks).**
Suppose \(r_M(f)\le r\) on a set \(A\subseteq Y^\vee\) of density
\(\rho>0\). Put \(B=\lceil\log_2(1/\rho)\rceil\). Then
\[
               \dim M\le\binom{r+1}{2}+\tfrac32 m(B+2).             \tag{6}
\]
In particular when \(m=O(\sqrt{\dim M})\), outside any prescribed
exceptional fraction \(\eta>0\) the rank is at least
\(\sqrt{2\dim M}-O(1+\log_2(1/\eta))\).

**Proof.** Sample \(f_1,\ldots,f_m\) independently and uniformly in
\(A\), and set \(U_i=\bigcap_{j\le i}\ker f_j\), \(U_0=Y\).
For any fixed space \(V\subseteq Y\) of dimension \(v\),
\[
             \mathbb E\dim(V\cap U_i)\le(v-i)_++B+2.              \tag{7}
\]
In fact while the surviving dimension is \(j>B\) the conditional
probability of no drop at the next step is at most \(2^{B-j}\), by
counting all functionals killing that space. The expected total number
of failures before reaching dimension \(B\), stopped at \(m\) trials,
is at most \(\sum_{\ell\ge1}1/(2^\ell-1)\le2\) by geometric summation.
Until reaching \(B\) every successful trial removes one dimension.
Afterwards the dimension is at most \(B\). This proves (7).

Put \(M_i=M\cap\bigwedge^2 U_i\). Within \(\bigwedge^2 U_i\) the kernel
of contraction by \(f_{i+1}\) is \(\bigwedge^2 U_{i+1}\), by taking
a basis adapted to that kernel in \(U_i\). Consequently
\[
 \dim M_i-\dim M_{i+1}
   =\dim\iota_{f_{i+1}}M_i
   \le\dim\big((\iota_{f_{i+1}}M)\cap U_i\big).
\]
Condition on the **next** functional. Its full image is now fixed,
has dimension at most \(r\), and is independent of the preceding
draws. Apply (7), sum over \(0\le i<m\), and bound the expected
residue by \(\mathbb E\binom{\dim U_m}2\le m(B+2)/2\) using (7)
again. The sum of \((r-i)_+\) is at most \(\binom{r+1}2\).
This gives (6), and taking the first rank quantile of mass at least
\(\eta\) gives the last assertion.

## Proof of Theorem S1

**Converse.** Take \(s\ge1\). As in the
[proof of Theorem 5](THETA_GRASSMANN.md#the-distance-ceiling-and-the-cost-at-the-endpoint),
Proposition 4 supplies an affine component \(b+D\) with
\[
 H=\dim D\ge k-2m-3,\qquad |C\cap(b+D)|\ge(\beta/2)2^H.
\]
Indeed all components below that dimension together cover fewer than
a quarter of the selected words. The remaining selected mass is at
least \(3\beta/4\) among all primes, so some large uniform component
meets the displayed density. This works even for tiny \(\beta\).

Write \(M\) for the span of the live plane wedges in this component,
so \(\dim M=H\) and \(D=M^\vee\) in evaluation coordinates. Draw
\(s\) independent uniform functionals \(f_i\) on \(Y=\mathbb F_2^m\).
Vary the alternating form by all
\(\sum_{i=1}^s f_i\wedge g_i\) with unrestricted \(g_i\). The image
subcode \(D_F\) is supported on the \(A_F\) positions where at least
one \(f_i\) detects the live plane. Each plane is missed with
probability \(4^{-s}\), so
\[
                  \mathbb E A_F\le 2b_s n.                        \tag{8}
\]
No independence across positions is assumed. Use \(U_i,M_i\) as in
the lemma for these draws. The annihilator in \(M\) of all variations
through step \(i\) is exactly \(M_i\), since testing every \(g_j\)
tests the entire contraction. Thus
\[
     \dim D_F=\sum_{i=1}^s r_{M_{i-1}}(f_i),\qquad
     \dim M_{i-1}\ge k-(s+2)m-3 .
\]
Conditional on the past, apply (6) to the lower rank quantile of
mass \(\eta\in(0,1)\). Except with probability at most \(s\eta\),
\[
 \dim D_F\ge s\left(\sqrt{\big[2k-2(s+2)m-6-
                  3m(\lceil\log_2(1/\eta)\rceil+2)\big]_+}-1\right).
                                                                    \tag{9}
\]
Here \([x]_+=\max(x,0)\). Indeed every rank at or above the quantile
satisfies the bound, and the union bound applies to conditional failures.

Suppose \(d/n\ge b_s+\epsilon\) for a fixed \(\epsilon>0\).
By (8) the event \(A_F\le (2b_s+\epsilon)n\) has probability at least
\(\epsilon/(2b_s+\epsilon)\). Choose \(\eta\) constant so that \(s\eta\)
is smaller. Fix a tuple satisfying both estimates. In each coset of
\(D_F\) inside the component the \(N\) selected words satisfy
\[
               \binom N2 d\le A_F N^2/4,\qquad
               N\le\frac{2d}{2d-A_F}=O_\epsilon(1).
\]
The first inequality counts separated pairs in each varying binary
coordinate. Averaging over cosets now gives
\[
             (\beta/2)2^{\dim D_F}\le \max N.                      \tag{10}
\]
Equations (9)–(10) give \(c\ge s\sqrt{2k}-O(1)\). They even give
\(c\ge(s-o(1))\sqrt{2k}\) for \(m=o(k)\) and fixed positive gap.

At \(d\ge b_s n\) require all \(f_i\) to kill one prescribed position.
This event has probability at least \(4^{-s}\). Conditional on this
event they are independent uniform functionals on the corresponding
annihilator, so every other plane is still missed with probability
at least \(4^{-s}\). The conditional mean of \(A_F\) is at most
\(2b_s(n-1)\). Hence the unconditional probability of
\(A_F\le 2b_s n-b_s\) is at least \(4^{-s}/(2n-1)\) by Markov's
inequality. Use \(\eta=4^{-s}/(4sn)\) in (9). Now \(\max N=O_s(n)\),
which gives the claimed logarithmic loss. For \(s=0\) simply use
\(c\ge0\).

**Attainment.** Take the largest \(t\) with \(K-st\le Rn\) and use
the additive construction in S2. Then \(k=K-st=Rn+O(\sqrt n)\),
\(t=\sqrt{2k}+O_s(1)\), and \(c=1+st\) exactly. Select the pivot and
test membership of the common form in this subspace. At injective
puncturings this can also be done by testing the output after the
pivot. Theorem S3 gives the minimum distance in the limit, and gives
the stated rounding for every \(\delta<b_{s+1}\), including the hard
lower endpoint by the same first moment argument. Choose successful
realizations at each length. Theorem 2 of the pivot construction
applies because \(n=O(t^2)\). This proves (1).

## When the target approaches one half

**Corollary S5 (Moving targets).**
Let \(\epsilon=1-2\delta_n\to0^+\) with
\(\epsilon\sqrt n/\log n\to\infty\). Under \(m=O(\sqrt k)\),
\(k\sim nG(\delta_n)\) and \(d\ge\lceil\delta_n n\rceil\), the optimal
cost satisfies
\[
 c_{\rm opt}\sim \tfrac12\sqrt{2k}\log_2(1/\epsilon)
       \sim \frac{\epsilon\log_2(1/\epsilon)}{2\sqrt{\ln 2}}\sqrt n .
                                                                    \tag{11}
\]
This means a lower bound with factor \(1-o(1)\) for every such sequence
and a matching linear construction. In particular the cost along this
part of the moving curve is \(o(\sqrt n)\).

**Proof.** Taylor expansion gives \(G(\delta_n)\sim\epsilon^2/(2\ln2)\).
Put \(s=\lceil\log_4(1/\epsilon)\rceil\), so \(s=O(\log n)=o(\sqrt k)\).
Apply the hard endpoint argument of S1 with \(s-1\), since
\(\delta_n>b_{s-1}\). In (9) the error under the root is
\(O(m\log n)=o(k)\), and (10) loses \(O(\log n)\) bits since
\(b_{s-1}\ge3/8\) eventually. This is the lower bound in (11).

For attainment take the largest \(t\) with
\(K\le nG(\delta_n)-2\log_2 n\). Then \(t\asymp\epsilon\sqrt n\gg\log n\)
with \(t/\log n\to\infty\). Use S2 at rank distance \(2s+2\), so
\(k=K-st\sim nG(\delta_n)\) and \(c=1+st\). For ranks from \(2s+2\)
to below \(L=\lceil4\log_2 n\rceil\), the bit mean exceeds the target
by at least \(3\epsilon/8\), since \(4^{-(s+1)}\le\epsilon/4\).
The tail \(\exp(-2n(3\epsilon/8)^2)\) beats \(2^{2tL}\). At higher
ranks use the entropy bound \(\sum_{i\le n\delta_n}\binom ni\le
2^{nH_2(\delta_n)}\), obtained by weighting by the binomial probabilities
with parameter \(\delta_n\). The expected bad count is at most
\((1+o(1))2^{K-nG(\delta_n)}=o(1)\). Also \(n^2/4^t=o(1)\), so
collisions are negligible. Theorem 1 of the pivot construction works
even when \(n\) is superpolynomial in \(t\). Membership can be tested
using the form itself. This proves (11).

At limiting distance \(1/2\), positive rate is impossible for any
binary code. Fix the values of \(\lceil\gamma n\rceil\) positions in
a largest fibre, for arbitrary fixed \(0<\gamma<1\). The separated-pair
bound on the remaining positions leaves \(O_\gamma(1)\) words there
when \(\liminf d/n\ge1/2\). Thus \(\limsup k/n\le\gamma\).
With no pool bound in terms of the vanishing rate, zero rate is
attained even with the hard distance. In dimension \(u+1\)
take every plane through one line, indexed by nonzero vectors of its
\(u\)-dimensional quotient. The pivot gives the uniform simplex code
of length \(2^u-1\), dimension \(u\) and distance \(2^{u-1}\) on half
the primes. Formula (11) has no claim for faster approaches to \(1/2\).

## Finite checks for the second bit

Run [the binary checker](replay/theta_selection.py) from the repository
root with `python3 research/combinatorics/replay/theta_selection.py`
(Python 3.12.3, standard library, assertions enabled). The internal run
checked (3) by integer Walsh transforms on all forms for \(2\le t\le6\).
For every \(1\le s<\lfloor t/2\rfloor\) through dimension six it built
the trace spaces, tested all pairwise differences and checked failure on
adjoining an elementary rank-two matrix. The linear and lifted sizes
at \(t=6\) were 512 and 1024 at minimum rank four, 8 and 32 at rank six.
In dimension four it enumerated all one- and two-functional tuples on
the full list and on the eight columns \(1,2,3,8,16,24,1,0\) in the
[earlier bit order](THETA_GRASSMANN.md#a-finite-puncturing-and-replay).
It compared actual variation ranks with the contraction increments and
checked the support average on live positions. For the shorter list
the two-functional rank counts in dimensions zero through four were
\(1,3,18,90,144\). These examples test finite identities. The bounds on
tails, the asymptotic statements and the arithmetic inputs rely on the
written arguments. No independent review or formal verification is claimed.

## Selection at every fixed Pfaffian order

There are two different answers to the staircase question. For random
restrictions the steps are exactly the successive rank probabilities.
For arbitrary supports even the **locations** of these steps need not
survive. A four-space containing a common nonsingular pair can carry
a plane code. At the third step this gives a strictly larger distance.

Use the [higher-bit model](PFAFFIAN_DISTANCE.md#model-and-statements)
with its global divisibility, prime population and review limits.
Here \(s\ge1\) is the **order**, bit number \(s+1\), and \(j\) counts
excluded positive ranks \(2,4,\ldots,2j\). Keep \(k=\log_2|C|\),
\(c=-\log_2\beta\), positive lower rate and \(m=O(\sqrt n)\).
Logarithms in the rest of this note are binary. Use \(K,t,a\) from
S2 for the pivot message space. Write \(p_s\) for the Pfaffian,
\(P_s=\prod_{i=1}^s(1-2^{1-2i})\), and
\[
 q_{s,j}=2\sum_{T\ne0}\widehat p_s(T)^2(1-2^{-j\operatorname{rk}T}),
 \quad Q_s=2P_s(1-P_s),\quad
 I_s(x)=H_2(P_s)-P_s H_2\left(\frac{x}{2P_s}\right)
              -(1-P_s)H_2\left(\frac{x}{2(1-P_s)}\right).          \tag{12}
\]
The transform uses uniform averages. By
[the local law and pair comparison](PFAFFIAN_DISTANCE.md#comparing-two-messages),
\(q_{s,j}\) is the disagreement between a uniform local form and its
translate by a sum of \(j\) independent uniform wedges. It increases
strictly from zero to \(Q_s\) by Parseval. In particular
\(q_{1,j}=b_j,\ q_{s,1}=(1-4^{-s})P_s\). In dimension four
\(p_2=x_1x_6+x_2x_5+x_3x_4\) in edge order. Each nonconstant Fourier
coefficient has magnitude \(1/16\) by factoring the sign transform
into three two-variable transforms. There are 35 rank-two and 28
rank-four characters, so
\[
 q_{2,j}=\frac{35(1-4^{-j})+28(1-16^{-j})}{128}.
\]

**Theorem S6 (Random restrictions).**
Fix \(s\), \(0<\delta<Q_s\)
and \(q_{s,j}<\delta\le q_{s,j+1}\). At any limiting rate
\(0<R\le I_s(\delta)\) the optimal leading cost for limiting distance
at least \(\delta\) is \(j\sqrt{2k}+o(\sqrt k)\) in the random design
below. The following table uses limiting lower bounds on distance.

| Third-bit distance | Cost in units of \(\sqrt{2k}\) |
|---|---:|
| \(0<\delta\le105/256\) | 0 |
| \(105/256<\delta\le3885/8192\) | 1 |
| \(3885/8192<\delta\le63945/131072\) | 2 |
| \(q_{2,j}<\delta\le q_{2,j+1}\) | \(j\) |

Take the [zero-change pivot](PFAFFIAN_DISTANCE.md#realizing-the-restrictions)
and independent uniform \(2s\)-spaces in \(W\). For any \(K/n\)
tending to a positive constant, with probability tending to one
**every** selection with a fixed positive distance gap above
\(q_{s,j}\) satisfies
\[
 \beta_{\rm pivot}\le (1+o(1))2^{-1-ja},\qquad
 \beta\le O_{s,j}(2^{-ja}),\qquad c\ge j\sqrt{2k}-O_{s,j}(1).       \tag{13}
\]
Here \(\beta_{\rm pivot}\) is the part of the selected density on
the pivot, measured among all eligible primes. For \(s=2,\ j\ge1\)
and uniform positive-rate outputs the sharper first bound holds for
\(\beta\) itself up to \(1+o(1)\). The pivot bound is attained up
to this factor with high probability for a choice \(K/n\to R\),
even with \(d\ge\lceil\delta n\rceil\) if \(\delta<q_{s,j+1}\).
One can instead retain a power of two of the words at a loss of
less than one bit compared with the surviving set. The statement at equality
\(\delta=q_{s,j+1}\) allows \(d/n\) to approach from below.

### Why an adaptive selector still pays

First work on the pivot. Discard forms of rank below \(t/2\),
a fraction \(2^{-\Omega(t^2)}\) by
[the nullity bound (6)](PFAFFIAN_DISTANCE.md#comparing-two-messages).
For any input there are at most \(2^{4jt}\) differences of rank at
most \(2j\) by factorization. For each nonzero such difference
between remaining inputs the mean distance fraction lies between
\(q_{s,1}-o(1)\) and \(q_{s,j}+o(1)\) by the pair comparison.
With probability \(1-2^{-\Omega(n)}\) the distance is positive and
strictly below the required distance by the binomial tail. For
\(j=0\) the test is empty. The expected **fraction of inputs** incident
to an exception is \(2^{-\Omega(n)}\), so with high probability we
can discard a fraction \(2^{-\Omega(n)}\) and have no exceptions
left. This discarded mass is negligible even compared with \(2^{-ja}\).

On the good inputs the entire preimage of any separated set of
outputs has rank distance at least \(2j+2\). The positive-distance
test matters here because distinct inputs could otherwise give the
same selected word. Now S2 bounds this preimage by \(2^{K-ja}\).
This argument is simultaneous over all selectors, including selectors
that partially retain a fibre.

Off the pivot put \(\lambda=z|_W\) and extend the pairing with \(a\)
on \(\ker\lambda\) to a covector \(\mu\), as in
[the proof of Theorem 1](THETA_GRASSMANN.md#reading-arbitrary-planes).
Here \(a\) in the pairing denotes the pivot vertex. For dependent
covectors all outputs vanish. Otherwise put
\(N=\ker\lambda\cap\ker\mu\). A test on \(V\) vanishes unless the
two covectors remain independent there. Indeed the surviving space
of a detected test is the pivot line plus \(V\cap\ker\lambda\).
Expanding at the pivot leaves precisely the Pfaffian on \(V\cap N\)
in the independent case. Conditional on the two covectors the form
on \(N\) is uniform by the single-space law, since only the pivot
row of the common form was exposed. Helper preservation applies on
both branches.

For fixed independent covectors a random test is live with probability
\(L_s+O_s(2^{-t})\), where \(L_s=(1-4^{-s})(1-2^{1-2s})\),
by sampling a frame. Given success, \(V\cap N\) is a uniform
\((2s-2)\)-space by symmetry. For \(s\ge2,\ j>0\),
\[
                       L_s q_{s-1,j}<q_{s,j}.                    \tag{14}
\]
To see this, condition the original local form \(M\) on being
nonsingular. The two directions of a flip have equal probability.
With \(J\) the standard symplectic matrix of size \(2j\) and \(X\)
an independent uniform \(2s\) by \(2j\) matrix, eliminating either
diagonal block of the matrix with blocks \(M,X,X^t,J\) gives
\[
 q_{s,j}/(2P_s)=1-\mathbb E p_j(J+X^t M^{-1}X).
\]
The added matrix has the law of \(s\) random wedges. By invariance
we may average \(J\) over all nonsingular forms independently.
Thus the subtracted mean is
\(\sum_T\widehat p_j(T)^2\,2^{-s\operatorname{rk}T}/P_j\),
decreasing in \(s\). Use \(P_s/P_{s-1}=1-2^{1-2s}>L_s\).

Consequently the preceding exceptional-fraction argument works on
\(N\) with the same \(j\) and dimension \(t-2\). The exponentially
small failure probabilities permit a union bound over the at most
\(2^{2t}\) covector pairs. All-zero branches account for at most
one word. For \(s=1\) there are only \(2^{2t}\) off-pivot words,
and for \(s=2\) each fixed pair has support size at most
\((L_2+o(1))n\) simultaneously by the same concentration. Here
\(L_2/2=105/256\), so the separated-pair bound of S1 permits only
\(O(1)\) words per pair above that threshold with fixed slack.
Uniformity gives the union of any such short lists at most
\(\beta 2^{2t+O(1)-k}=o(\beta)\) selected mass. This proves (13)
by averaging the branch bounds, since \(a(t-2)=a(t)-2\), and
\(k\le K+O(t)\) by counting possible inputs on the two branches.
The case \(j=0\) uses the trivial mass bounds.

### Attainment by deleting few messages

Take \(t\) largest with \(K\le n(R-n^{-1/8})\). Start with an optimal
arbitrary set in S2, or with the additive set at the additional cost
\(j(t-a)\). Remove the inputs of rank below \(t/2\). They constitute
\(o(1)\) even relative to this set. With \(\epsilon=n^{-1/5}\)
retain only inputs of relative weight within \(\epsilon\) of \(P_s\).
The one-form comparison (or its same character proof) and the binomial
tail give expected relative loss \(o(1)\). Aim for distance fraction
\(x=\delta\) in the strict interior and \(x=\delta-\epsilon\) at
the upper endpoint.

For each remaining input there are at most \(2^{2tD}\) nonzero
differences of rank below \(D=\lceil 5\log_2 n\rceil\). For pairs
in the original rank code surviving the rank cutoff, the probability
of falling below \(x\) is at most \(\exp(-n\epsilon^2/2)\) for
large \(n\), since the minimum mean is \(q_{s,j+1}-O_s(2^{-t/2})\).
This beats the count per input. All probability bounds here are
before conditioning on the sampled weights.

At higher ranks the joint law of a single pair of output bits is
within \(O_s(n^{-5})\) of two independent Bernoulli variables of
mean \(P_s\), by the pair comparison and the wedge transform. Thus
each pair of strings has probability at most \(1+o(1)\) times its
product-model probability. The chance both weights pass and their
distance is below \(xn\) is at most
\[
           (1+o(1))(n+1)^4\,2^{-n(I_s(\delta)-O_{s,\delta}(\epsilon))}.
\]
Indeed for an empirical two-bit table \(u\) there are at most
\(2^{nH(u)}\) strings by evaluating its own product law. Its relative
entropy from the reference law is at least its mutual information
by subtracting the two nonnegative marginal relative entropies.
At fixed margins near \(P_s\) this information decreases with
disagreement up to independence, by convexity along the line of
tables and the zero there. At disagreement \(\delta<Q_s\) and
equal margins \(P_s\) it is (12). All four entries there are
positive, so varying the margins by \(\epsilon\) costs \(O(\epsilon)\).
This also proves \(I_s(\delta)>0\).

Even multiplying by \(2^K\) possible neighbours gives \(o(1)\).
Delete both endpoints of failing pairs. By Markov the surviving
fraction tends to one in probability. On the surviving set the map
is injective and selection on the pivot gives exactly uniform outputs.
All tests can be computed from the pivot and its second-bit entries.
Thus \(k=K-ja+o(1)\) and \(c=1+ja+o(1)\) for the arbitrary optimum,
with \(t=\sqrt{2k}+O_j(1)\). Expurgating an additive set need not
preserve additivity. No linearity of the higher-bit output is used.
The helper pool has size \(O_s(t)\), as in Theorem F.

### Exact densities when each restriction uses every offset

The additive distinction in S2 can also be retained **exactly** at
positive rate in a higher-bit Hamming problem. Use only the pivot,
and for each of \(N\) independent uniform \(2s\)-spaces take all
\(B_s=2^{\binom{2s}2}\) local alternating offsets as separate
coordinates, \(n=NB_s\). In the strict interval
\(q_{s,j}<\delta<q_{s,j+1}\) assume
\[
  0<\lim K/n=R<2(Q_s-\delta)^2/(B_s\ln 2).
\]
With probability tending to one the maximum densities among all
eligible primes for pivot-only selection at \(d\ge\lceil\delta n\rceil\)
are exactly
\[
                 2^{-1-jt}\quad\text{for affine input sets},
            \qquad 2^{-1-ja}\quad\text{for arbitrary input sets}.
\]
An input set here admits its forms on the pivot. This says nothing
about linearity of the resulting Hamming code.

Indeed the distance fraction within a block is the local flip
probability averaged over a uniform base matrix. It depends only
on the difference \(D\). For rank \(2r\) its expectation over the
space is \(q_{s,r}+O_s(2^{-t})\), just by pulling back \(D\) under
a random frame. The \(N\) independent block fractions lie in
\([0,1]\), so either tail at fixed slack \(b>0\) is bounded by
\(\exp(-2Nb^2)\), as the tilted variance is still at most \(1/4\).
Choose a constant rank cutoff above \(2j+2\) large enough for
the slack above \(\delta\) to beat \(2^K\) by the displayed rate
inequality. Below the cutoff there are \(2^{O(t)}\) differences.
Fixed gaps then separate all the positive ranks through \(2j\)
strictly between zero and \(\delta\) in relative distance, and
all higher ranks above \(\delta\), simultaneously. The whole map
is injective. Apply S2, in particular the additive theorem with
distance parameter \(2j+2\). No deletion of individual inputs
is needed.

For the arithmetic implementation use the helpers in Theorem F
and the [matched auxiliary pairs](PFAFFIAN_DISTANCE.md#matched-auxiliary-pairs)
of Theorem G. Choose \(\binom{2s}2+\lceil\log_2(2N)\rceil\)
generator forms on the core, zero on the pivot, whose restrictions
span on each listed space. Independent uniform forms on \(W\) work
with positive probability by a union bound over the nonzero local
characters. Use one complete pair per generator and subset sums to
implement the offsets. Choose the helpers first and require zero
edges from the pairs to the helpers. In the matched-pair comparison
the two classes on the corrected space already satisfy all helper
rows and have zero helper components. The inserting character splits
also at all the helpers, which are earlier vertices. Thus the
prescribed change restricts to that space just as for the whole core.
The edge blocks leave the old nullity unchanged. This costs
\(O_s(t)\) fixed primes, with one coefficient per coordinate.

## A converse without injectivity or random supports

The next argument counts information in a nonlinear map by projecting
its fibres down a random flag. It will give both a general test for a
sharp step and unconditional intervals of sharpness. All entropies
in the proof are Shannon entropies in bits.

**Lemma S7 (Information on random slices).**
Let \(B\) be uniform
on a subset \(S\) of the alternating forms in dimension \(m\to\infty\)
of density \(2^{-c'}\), where \(c'=O(m)\). Let \(Z=F(B)\) be any
map with \(H(Z)\ge k-o(m^2)\), \(k=\Theta(m^2)\). Take \(j\ge1\)
fixed. For a uniform codimension-\(j\) subspace \(U\), independent
of \(B\), suppose that, with probability \(1-o(1)\), \(Z\) belongs
to a list of size \(2^{o(m)}\) determined by \(U,B|_U\). Then
\[
                        c'\ge j\sqrt{2k}-o(m).                    \tag{15}
\]

**Proof.** Write \(N=\binom m2\). We can suppose \(h=m-c'/j\)
is positive, since \(k\le N+o(m^2)\). Use a uniform ordered basis
of dual vectors, writing \(U_i\) for the common kernel of the first
\(i\), and \(B_i=B|_{U_i}\). For each \(i\) let \(L_i\) be the
surprise of \(B_{i-1}\) given \(B_i,Z\), that is, minus the log of
the conditional probability at the observed value, with the flag
also given. Its expectation is the conditional entropy.

With probability \(1-o(1)\) some \(L_i,\ i\le j\), is at least
\(h-o(m)\). Indeed their sum is the surprise of \(B\) given
\(B_j,Z\). There are at most \(2^{\binom{m-j}2+o(m)}\) listed pairs
\((B_j,Z)\) at a fixed flag. Of the \(2^{N-c'}\) possible inputs,
only a vanishing fraction can be in listed fibres smaller than
\(2^{N-c'-\binom{m-j}2-o(m)}\), taking the subtracted error larger
than the list log by \(\sqrt m\). Within each fibre the input is
uniform.

Here is the projection fact needed to use that row later in the flag.
Suppose a random vector \(X\) on a \(d\)-space, given data \(A\), has
surprise at least \(l\) on an event defined by this inequality.
Restrict it as a functional to a uniform \(b\)-subspace of the dual,
independently of \(A,X\). Except on an event of probability \(o(1)\),
wherever the original inequality holds the projected surprise is
at least \(\min(l,b)-o(m)\). This holds even if some of \(A\)
is forgotten when computing projected probabilities, keeping the
projection and the coordinates of the projected vector well-defined.
Indeed, for each fixed input of conditional mass at most \(2^{-l}\)
the expected conditional mass of its projected value is at most
\(2^{-l}+2^{-b}\). Each other vector collides with probability at
most \(2^{-b}\) by counting subspaces. Markov costs a factor
\(2^{\sqrt m}\) with exceptional probability \(2^{-\sqrt m}\).
For forgetting data, the expected ratio of the coarser conditional
mass to the finer one, under the finer law, is at most one by
summing over the support. Another such factor suffices.

Fix \(j\le u\le m\). For each of the first \(j\) covectors \(f_i\)
consider the row exposed if that covector were placed **last**
among the first \(u\). Its surprise given the final restriction
\(B_u,Z\) and the flag is denoted by \(L_i^*\). We claim
\[
       \Pr\big[\max_{i\le j}L_i^*\ge\min(h,m-u)-o(m)\big]=1-o(1)
                                                                    \tag{16}
\]
uniformly in \(u\). To check this, choose a vector \(v\in U_{i-1}\)
with \(f_i(v)=1\) from the prefix through \(i\). Given \(B_i,Z\),
the uncertain row is \(B(v,-)|_{U_i}\), of surprise \(L_i\).
The remaining cuts make \(U_u\) a uniform \((m-u)\)-space in
\(U_i\), independently of these data. Apply the projection fact.
A representative \(v'\) for the last row can be chosen to kill
all the other first \(u\) covectors and have \(f_i(v')=1\).
Since \(v'-v\in U_i\), the projected row changes by a translation
known given \(B_i\) and the flag. Forget down to \(B_u,Z\) and
the flag. This proves (16) by the first paragraph and a union
bound over \(j\) rows.

For clarity, (16) gives a bound for a **typical** last row. By
exchangeability the first \(j\) positions sample \(j\) of the \(u\)
possible last rows without replacement. Permuting these covectors
does not change the last-row surprises assigned to them, since
each uses just the two nested spaces, the output and the input law.
If a fraction \(\theta\) of the \(u\) surprises are below the
threshold in (16), the conditional probability of sampling only
such rows is at least \((\theta-j/u)_+^j\). Hence for \(u\ge\sqrt m\)
the expected bad fraction tends uniformly to zero. Since
\(L_u=L_u^*\), the chain rule gives
\[
 N-c'-H(Z)=H(B\mid Z)
 \ \ge\sum_{u=1}^m\min(h,m-u)-o(m^2)
 = N-\tfrac12(c'/j)^2-o(m^2).
\]
Here the independent flag can be given throughout. Rearrangement
proves (15). In particular no linear approximation to \(F\) or
lower bound on the rank of a differential is required.

### Predicting the bits on a slice

In the [component decomposition](PFAFFIAN_DISTANCE.md#affine-families-in-a-dense-selection)
each live coordinate is \(p_s(M_i)\), \(M_i=B|_{V_i}+A_i\).
We may assume \(c=O(m)\) since \(k\le\binom m2+2m+1\) and
\(m=O(\sqrt n)=O(\sqrt k)\). There are at most \(2^{2m+1}\)
components. Remove from \(C\) the words of unselected conditional
mass above \(2^{-k+2m+3}\) in **any** component. This removes at
most a quarter of the words, hence at most a quarter of the selected
mass. In some component the full preimage \(S\) of the remaining
words has density at least \(\beta/2\). Under its uniform law every
output atom has mass at most \(2^{-k+O(m)}\). These comparisons use
only domination by the unselected law, so selection need not have
a separate limiting density in each component.

Given \(U,B|_U\), predict each bit by any \(y_i\in[0,1]\) using
these data. If for some fixed \(e>0\), with probability \(1-o(1)\),
\[
                   2\sum_i(F_i(B)-y_i)^2 \le d-en,               \tag{17}
\]
then S7 applies. Indeed for any \(b\) distinct words satisfying
(17) on this slice the sum of their squared pair distances is
\(b\) times the sum of squared deviations from their centroid,
at most \(b^2(d-en)/2\) by using \(y\) instead. It is at least
\(b(b-1)d/2\). Thus the list has size at most \(1/e\).

We can always arrange that the scores in (17) concentrate over
random \(U\), **uniformly in the input**, for predictors based on
the local restriction to \(V_i\cap U\). First freeze \(o(m)\)
directions with large incidence. In the current ambient space, if
some nonzero vector belongs to at least \(\gamma n\) live spaces,
fix its entire row to a value maximizing the conditional density
of \(S\). Work on a complement. The dimension sum decreases by
at least \(\gamma n\) if the live tests are rewritten as follows.
On a space containing the direction, its row including the offset
is known. A zero row kills the bit. Otherwise expansion at that
row leaves a Pfaffian on the kernel of the row in a complement
of the direction, of dimension two less. A space missing the
direction projects injectively and simply acquires a fixed offset.
This also works for arbitrary previous offsets, and dimension zero
gives a constant. Density never decreases, and fixing \(o(m)\)
rows loses only \(o(m^2)\) in the output atom exponent, by counting
the possible extensions. Take \(\gamma=o(1)\) with \(1/\gamma=o(m)\).
For bounded orders this requires \(o(m)\) rows.

Afterwards only \(O_s(\gamma n^2)\) ordered pairs meet nontrivially.
Sample \(U\) as the kernel of \(j\) independent uniform functionals,
ignoring the \(o(1)\) probability of dependence. For disjoint
spaces the restricted tuples of functionals are independent.
Consequently the variance of the normalized score for each fixed
\(B\) is \(O_s(\gamma+1/n)\), for any fixed local prediction rule.
The rewritten tests may have **smaller** orders. This is important
in applying the bound.

**Theorem S8 (Arbitrary supports).**
In the same single-reading
model allow arbitrary designs, arbitrary selection and mixed orders
bounded by a fixed \(s\). For a local matrix \(M\) of order \(a\),
write \(J\) for the common kernel of \(j\) uniform independent
covectors on its \(2a\)-space, allowing dependence of their values.
For any local rules \(y_a(J,M|_J)\) put
\[
 D_j=\max_{1\le a\le s,\ M}
                   2\,\mathbb E_J(p_a(M)-y_a(J,M|_J))^2 .
\]
Then \(\liminf d/n>D_j\) forces
\[
                            c\ge j\sqrt{2k}-o(\sqrt k).           \tag{18}
\]
In particular one may take \(D_j=(1-2^{-2sj})/2\) as an upper
bound by predicting exactly when the whole matrix is known and
using \(1/2\) otherwise. Moreover, for
\(E_{s,j}=\max_{1\le a\le s} q_{a,j}\),
\[
                 \liminf d/n>E_{s,j}\quad\Longrightarrow\quad
                 \liminf c/\sqrt k>0.                            \tag{19}
\]
For \(j=1\), \(E_{s,1}=q_{s,1}\). Thus crossing the first ceiling
by any fixed amount costs at least order \(\sqrt k\), including
for the third bit.

**Proof.** For (18) predict constants exactly. Apply the preceding
concentration and (17) after freezing, then (15) in the remaining
dimension, with density cost at most \(c+1\).

For (19) suppose along a subsequence \(c=o(m)\). We can then
regularize the input law too. In addition to the incidence step,
whenever the restriction to the sum of any two live spaces (possibly
equal) is more than \(\eta\) in total variation from uniform under
the current \(S\), choose a restriction value with mass at least
\(1+\eta\) times uniform. Such a value exists by summing the
positive excesses. Freeze the entire rows of a basis of that sum,
taking a refinement of this value with at least the same density
gain by averaging. Use \(\eta=\sqrt{(c+1)/m}\). At most
\((c+1)/\log_2(1+\eta)=o(m)\) such steps are possible. Interleave
the incidence steps until neither operation applies. The dimension
sum never increases, so the total number of rows fixed is \(o(m)\).

Now use the conditional expectation predictor under a **uniform**
local form given its restriction to \(J\). Its expected doubled
squared error under that law is \(q_{a,j}\). Indeed two independent
completions disagree with probability twice the conditional variance.
Their difference is uniform in the kernel of restriction to \(J\),
exactly the law of \(\sum_{\nu=1}^j f_\nu\wedge g_\nu\) for the
given cutting covectors \(f_\nu\) and fresh uniform \(g_\nu\),
by a basis adapted to their span. This proves the identity by (12).
For disjoint spaces the scores are independent under the uniform
joint law. Under \(S\) the means change by \(O(\eta)\) and the
covariances for such pairs are \(O(\eta)\) by the stopping rule.
The variance of the normalized sum is \(O_s(\eta+\gamma+1/n)\).
Thus (17) holds, contradicting (15). This proves (19).

The same proof gives the **full coefficient** in (18) at the
threshold \(E_{s,j}\) if the component after the incidence steps
already has asymptotically uniform one- and two-space marginals
on average (average total variation \(o(1)\) for single tests and
ordered pairs). No further freezing is then needed. The condition
concerns preimages of the separated words. It cannot simply be
deduced from \(c=O(m)\) by the density increment just used.


### A necessary feature of a cheaper design

There is also a test involving only the restriction spaces. Suppose
after the incidence reduction that, for every fixed \(C>0\), every
space \(L\) of bivectors of dimension at most \(Cm\) meets
\(\bigwedge^2 V_i\) nontrivially for only \(o(n)\) live tests,
uniformly in \(L\). Then (18) holds with \(D_j=E_{s,j}\) for
**arbitrary** selection. If every live test has order \(s\) and
the maximal incidence was \(o(n)\) to begin with, no rows need
be frozen and one can even take \(D_j=q_{s,j}\). It suffices to
have the test in the component used in the proof. To impose it
before selection, require it for every possible reduced component.

In fact let \(S'\subset S\) have relative density bounded below.
The alternating form uniform on \(S'\) has entropy deficit \(O(m)\)
in the ambient form space. For any fixed \(\epsilon>0\), only
\(o(n)\) local matrix laws on \(S'\) can differ from uniform by
total variation at least \(\epsilon\). Otherwise choose among the
offending tests a maximal collection whose exterior squares are in
direct sum. Their joint matrix projection on the full input space
is surjective by duality. Hence the sum of their marginal entropy
deficits is bounded by the ambient deficit, by the entropy chain
rule and the size of the kernel of projection. Each costs a positive
constant by compactness, since the dimensions are bounded and
entropy has a unique maximum at uniformity. Their sum of exterior
squares therefore has dimension \(O(m)\). By maximality it meets
every offending exterior square nontrivially, a contradiction.

Use the uniform conditional predictors of (19). On every such
\(S'\) the expected normalized score is at most the specified
threshold plus \(o(1)\). In particular the conditional mean over
cuts at an input cannot exceed the threshold by fixed slack on
a positive fraction of \(S\), by taking those inputs for \(S'\).
Concentration over cuts at fixed input now gives (17). Thus any
fixed saving in the leading coefficient beyond \(E_{s,j}\) requires,
along a subsequence after the incidence reduction, a positive
fraction of tests meeting one \(O(m)\)-dimensional space of
bivectors. This conclusion needs no affine hypothesis on \(S\).

## Which steps are universal?

**Corollary S9 (Sharp intervals for every bounded order).**
For any fixed maximum order \(s\ge2\) put \(E_{s,0}=0\). Then
\[
 E_{s,1}=q_{s,1},\qquad E_{s,2}=3885/8192,\qquad
 E_{s,j}=b_j\quad(j\ge3).                                        \tag{20}
\]
Set
\[
 U_1=\frac{6}{(2+\sqrt3)^2},\qquad U_2=\frac{243}{500},\qquad
 U_j=\frac12-\frac3{19}\,4^{-j}\quad(j\ge3).
\]
For \(s=2\) one may improve \(U_1\) to
\(2/(1/\sqrt{15/16}+1/\sqrt{3/4})^2\).
At limiting distance at least \(\delta\) in
\[
                    U_j<\delta\le E_{s,j+1}                     \tag{21}
\]
the optimal cost is \(j\sqrt{2k}+o(\sqrt k)\), even allowing mixed
orders and arbitrary selectors. Each interval is nonempty. The
converse needs only positive lower rate. Attainment uses just order
\(s\), at any limiting rate \(0<R\le I_a(\delta)\), where \(a\)
is an order attaining \(E_{s,j+1}\) in (20). The same holds for
\(0<\delta\le E_{s,1}\) at cost \(O(1)\) with \(a=s\).
The constructions meet hard rounding inside each interval away
from its upper endpoint.

For example, the following are **unrestricted** third-bit costs,
with the rate qualifications just given. The lower endpoints in the
last three rows are sufficient cutoffs, with no claim of optimality.

| Interval for the requested limiting distance | Leading cost in units of \(\sqrt{2k}\) |
|---|---:|
| \((0,105/256]\) | 0 |
| \((2/(4/\sqrt{15}+2/\sqrt3)^2,\ 3885/8192]\) | 1 |
| \((243/500,\ 63/128]\) | 2 |
| \((1/2-3/1216,\ 255/512]\) | 3 |

**Attainment and the failure of the raw staircase.** For the second
column of (20) use (14)'s calculation with \(j=2\), with the Fourier
coefficients evaluated just after (12). For \(x=4^{-a}\) it gives
\[
                   q_{a,2}=P_a(9/8-5x/8-x^2/2).
\]
The increment on raising \(a\) by one, divided by \(P_a\), is
\(x(-6+35x+x^2)/64\), negative for \(a\ge2\) and positive for
\(a=1\). For \(a\ge2\), \(q_{a,j}< Q_a\le Q_2=63/128=b_3\),
since \(P_a\le P_2<1/2\). The first column follows from monotonicity
of \(\Delta_a\) in the [fixed-order law](PFAFFIAN_DISTANCE.md).
This proves (20).

To implement order \(a<s\) at exactly order \(s\), add a common
\(2(s-a)\)-space \(T\) to the pivot message space and use the tests
\(T\oplus V_i\) from the same construction. On the pivot retain
\(B|_T=A\) nonsingular, at extra cost \(-\log_2 P_{s-a}\).
In the block matrix with diagonal blocks \(A,D\) and cross block
\(X\) the Schur complement
\[
                             D'=D+X^t A^{-1}X
\]
is uniform alternating even given \(A,X\). Indeed \(A^{-1}\) is
alternating by congruence, and this is a translation in \(D\).
Eliminating \(A\) commutes with restricting the other block.
Consequently every actual order-\(s\) bit equals \(p_a(D'|_{V_i})\);
no combination of output coefficients is taken. Apply S6 to \(D'\)
using the entry probes. All extra dimensions are fixed. In particular
\[
            q_{2,3}=63945/131072 < 63/128.
\]
For any distance strictly between these numbers a cost of
\(2\sqrt{2k}+o(\sqrt k)\) suffices for third bits, whereas
unmodified random four-spaces need \(3\sqrt{2k}+o(\sqrt k)\)
by S6 at rates allowed by both constructions. Even distances above
\(Q_2\) and below \(1/2\) are attainable with finite leading cost.
Thus the rank probabilities of the stated order cannot give a
universal staircase for arbitrary supports.

**Converse for one cut.** Use S8. If the cutting covector vanishes,
the bit is known. Otherwise the restriction has odd dimension.
Predict \(y\) on maximal rank and zero elsewhere. A nonsingular
matrix always gives maximal rank there, and a matrix of nullity two
does so exactly when the cut detects its radical. Higher nullities
cannot do so. The risks are therefore at most \(2A(1-y)^2\) and
\(2(3/4)y^2\), with \(A=1-4^{-s}\). Equating the bounds gives
\(2/(1/\sqrt A+1/\sqrt{3/4})^2\). Taking \(A=1\) gives the
order-independent choice.

**Converse for more cuts.** An order-one test already has risk
\(b_j\) in S8. For order \(a\ge2\) put \(N=4^a,\ p=2^{-j}\).
For each plane \(L\) define \(\sigma_L=(-1)^{M|_L}\), evaluating
in any basis, and \(w_L=\sigma_L+(N-4)/(2(N-1)(N-2))\). From the local cut
kernel \(J\) we know
\[
       Y=\sum_{L\subseteq J}w_L,\qquad X=\frac{4Y}{Np}.
\]
Predict the sign \(1-2p_a(M)\) by \(\lambda X+b\), clipped to
\([-1,1]\), and convert back to a bit probability. It suffices to
bound risk at nullities zero and two. Indeed conditional on its
dimension, \(J\) is a uniform subspace. Restrict by successive
uniform hyperplanes. At each cut the nullity goes up or down by
one, with the down step exactly when the cut detects the radical.
Two nullities of the same parity can be coupled to preserve their
order by moving together whenever equal. At fixed dimension \(Y\)
increases with nullity, by counting the ordered independent pairs
with pairing one. Thus with \(\lambda>0\) the clipped predictor's
error on singular matrices is largest at nullity two.

For initial nullity \(h=0,2\), set \(\tau=-1,+1\), respectively.
Then
\[
 \mathbb E X=\tau p,\qquad
 \operatorname{Var}X\le C_h p(1-p)+\tfrac83(1-p)(1-2p),\qquad
                         C_0=\frac9{N-1},\ C_2=12-\frac{27}{N-1}.                      \tag{22}
\]
Here are the counts. There are \((N-1)(N-2)/6\) planes, of which
\((N-2^h)N/12\) pair to one, by choosing a nonradical vector and
one of its \(N/2\) partners. Thus \(\sum w_L=\tau N/4\) and
\(\sum w_L^2\le N^2/6\) since \(|w_L|\le N/(N-1)\). Through each nonzero \(x\)
the weight sum is \(-3N/(4(N-1))\) for a nonradical point and
\(N(2N-5)/(4(N-1))\) for a radical point. Indeed there are
\((N-2)/2\) incident planes and respectively \(N/4\) or zero
of them pair to one. The sum of squares of these point sums divided
by \((N/4)^2\) is \(9/(N-1)\) or
\((3(2N-5)^2+9(N-4))/(N-1)^2\), exactly \(C_h\).
A plane survives with probability \(p^2\). Two distinct planes
survive together with probability \(p^3\) if incident and \(p^4\)
otherwise. Hence the variance of \(Y\) is \(p^3(1-p)\) times
the sum of squared point sums plus \(p^2(1-p)(1-2p)\) times
the sum of squared plane weights. The correction counts a diagonal
plane three times in the point sums. This gives (22).

Clipping only helps. The doubled squared bit loss is bounded in
expectation by
\[
         \tfrac12\left((1-\lambda p-\tau b)^2+
                                  \lambda^2\operatorname{Var}X\right).
\]
For \(j=2\) take \(\lambda=1/9,\ b=(1-3/(N-1))/140\).
This equalizes the two bounds from (22). Their average is
\(\tfrac12((35/36)^2+b^2+(1+(6-9/(N-1))3/16)/81)\),
at most \(385589/793800<243/500\) by setting \(1/(N-1)=0\). For \(j\ge3\),
\(\mathbb E X^2\le8/3+4p-17p^2/3\le19/6\). Take
\(\lambda=6p/19,\ b=0\) to give \(U_j\). Since \(3/19>1/8\)
this is strictly below \(b_{j+1}\). The first two comparisons in
(21) follow directly from the displayed constants. S8 proves the
claimed lower bounds.

### What remains open for arbitrary supports

Literal rank exclusion costs exactly \(ja\) message bits in S2
(\(jt\) for additive restrictions), whether or not a later map is
nonlinear. For Hamming distance, S6 gives the sharp steps on random
restrictions. For arbitrary designs S9 gives intervals of equality.
In the remaining bands
\[
                    E_{s,j}<\delta\le U_j
\]
the proof leaves open whether every selector must pay the full
\(j\sqrt{2k}+o(\sqrt k)\) to leading order. In these bands the
construction still gives that upper bound at the stated rates,
and S9 gives at least the previous step for \(j\ge2\). For \(j=1\)
use (19). In particular the coefficients immediately above the two
third-bit thresholds for **arbitrary** supports are unresolved here.
The difficulty is controlling the selected local law when the cost
is already proportional to the ambient dimension. Freezing that
many rows can consume a positive fraction of the output information.
Nor do these results give the optimal rate, a hard-endpoint
classification like S1 for higher orders, or a uniform theorem for
orders growing with length.

## Exact third-bit costs with an affine restriction on inputs

**Theorem S10 (Affine restrictions with further selection).**
Allow arbitrary supports and offsets of orders at most two. Suppose
in one component, possibly after fixing \(o(m)\) whole rows, there
is a set \(S\) of inputs mapping into \(C\) such that

* its density in the remaining full matrix space is at least
  \(2^{-c-o(m)}\), and its uniform output atoms have mass at most
  \(2^{-k+o(m^2)}\),
* in some affine subspace \(A\) containing it, \(S\) has relative
  density \(2^{-o(m)}\).

Then for every fixed \(j\ge1\),
\[
             \liminf d/n>E_{2,j}
                 \quad\Longrightarrow\quad
             c\ge j\sqrt{2k}-o(\sqrt k).                          \tag{23}
\]
Thus throughout \(E_{2,j}<\delta\le E_{2,j+1}\) the optimal leading
coefficient is exactly \(j\), with the rate range and endpoint
convention of S9. In particular crossing \(105/256\) costs one
unit and crossing \(3885/8192\) costs two. Here a unit is
\(\sqrt{2k}\) bits. There is no restriction on the linearity of the
**outputs**. The hypothesis covers retaining any \(2^{-o(m)}\)
fraction of a pivot affine code with injective evaluation. S6
with its additive starting set gives attainment for \(j=0,1\).
For \(j\ge2\) use the plane construction of S9 and fix the common
pair and its two cross rows in the hypothesis. On that slice the
Schur correction is a fixed translation, with unchanged message
law and loss of only a constant factor in the density comparison.

### A four-dimensional conditional variance bound

Take a uniform matrix \(M\) on a **proper affine** subset \(A_0\)
of the six-bit space. Predict the Pfaffian from its restriction to
a uniform subspace \(J\) of dimension \(u\) by its conditional mean
given \(J,M|_J\). The doubled mean squared loss is at most
\[
 \begin{array}{c|ccccc}
 u&4&3&2&1&0\\ \hline
 \text{upper bound}&0&2/5&17/35&1/2&1/2 .
 \end{array}                                                     \tag{24}
\]
Here is a proof of the two substantive entries. Write \(P\) for the
quadratic Pfaffian, \(P^*\) for the same expression on the dual
coordinates and \(C_M\) for the dual vector of its polar form at
\(M\). Reversing the six coordinates gives \(C_M\), and hence
\(P^*(C_M+T)=P(M)+P^*(T)+T(M)\). The sign \(g=(-1)^P\)
has transform \(2^{-3}(-1)^{P^*}\), by the three factors used
in (12). Write \(L=A_0-A_0\) and \(H=L^\perp\ne0\).

For \(u=3\) the possible differences at fixed restriction lie in
\(L\cap(f\wedge W^\vee)\), with \(f\) the defining nonzero covector
and \(W\) now four-dimensional. The bit is affine on this slice.
It is fixed if \((C_M+T)f=0\) for some \(T\in H\), since then
the polar functional agrees with \(T\) on all \(f\wedge g'\).
For singular \(M\), already \(T=0\) gives at least three such
nonzero \(f\)'s. If any \(T\in H\) has \(P^*(T)+T(M)=1\) on
\(A_0\), it gives at least three for every nonsingular \(M\) too.
Otherwise Fourier inversion gives \(\mathbb E_{A_0}g=|H|/8\),
so at least \(5/8\) of the matrices are singular. For each of
these, \(C_M\) and \(C_M+T\) for a fixed nonzero \(T\in H\) are
distinct singular bivectors. Their radicals together contain at
least five nonzero covectors. Indeed if both ranks are two, identical
radicals would give the same alternating matrix on the binary
two-dimensional quotient. Thus in either case the bit is fixed
with probability at least \(3/15\), proving the hyperplane bound.

For \(u=2\) the observation is a single character indexed by one
of 35 rank-two bivectors \(T\). If the sign mean is nonzero it has
magnitude at least \(1/4\), since its Fourier expression sums an
even number of signs divided by eight. Its square alone exceeds
\(1/35\). Otherwise put \(z_T=\mathbb E_{A_0}g(M)\chi_T(M)\).
Orthogonality gives \(\sum_T z_T^2=64/|A_0|\ge2\). Moreover
\[
 \sum_T(-1)^{P^*(T)}z_T^2
       =8\,\mathbb E_{M,M'\in A_0}(-1)^{P(M)+P(M')+P(M+M')}\ge0 .
\]
Indeed for fixed \(M\) this polar sign averages to zero on \(M+L\)
or is identically one. As \(z_0=0\), the rank-two terms have
squared sum at least one. Prediction of the sign from \(\chi_T\)
retains at least \(z_T^2\) of its squared norm by orthogonal
projection. The doubled bit loss is therefore at most
\((1-1/35)/2=17/35\). This proves (24).

For \(j\) cuts put \(x=2^{-j}\). The probabilities of kernel
dimensions \(4,3,2\) are respectively
\(x^4,15x^3(1-x),35x^2(1-x)(1-2x)\), by choosing the span of
the covectors and counting spanning tuples there. Substitution
into (24) gives exactly \(b_j\) as an upper bound. On a full
four-space matrix law the risk is \(q_{2,j}\) by S8. A plane
uses at most \(b_j\) by predicting \(1/2\) unless known. Thus
every local affine law permits risk at most \(E_{2,j}\).

### From the local affine law to (23)

Maintain an affine space \(A\) and a subset \(S\) as in the
hypothesis, with costs measured in the remaining ambient space.
We can suppose \(c=O(m)\). In the incidence step of S8 choose
the row maximizing the **relative density inside \(A\)**. A
nonempty row fibre of \(A\) has codimension in the remaining
matrix space at most the previous codimension, by restricting
its defining equations. Rewriting the coordinates works exactly
as before. Use the same rule to regularize any one- or two-test
matrix law that differs in total variation by more than \(\eta\)
from its current law under uniform \(A\). Fix the entire rows
on their sum as in (19). With \(c_0=-\log_2(|S|/|A|)=o(m)\)
initially and \(\eta=\sqrt{(c_0+1)/m}\), these operations again
use \(o(m)\) whole rows.

There is one more operation. Each live matrix has a space of entry
functionals on the direction space of \(A\), of dimension at most
six. If a nonzero functional belongs to at least \(\gamma n\)
such spaces, fix its value, keeping the side of greater relative
density in \(A\). This costs at most one extra equation and drops
the sum of entry dimensions by at least \(\gamma n\).
For this count keep the original output functions restricted to
the new affine space. Their rewritten **entry** dimensions cannot
increase on freezing a row, since each surviving matrix is obtained
by restriction and fixed changes of basis and offset. Hence there
are \(O(1/\gamma)=o(m)\) extra equations even when all three
operations are interleaved. At termination the full-space density
is at least \(2^{-c-o(m)}\), and the output atom exponent loses
only \(o(m^2)\), as the ambient dimension dropped by \(o(m)\).

Except for \(O(\gamma n^2)\) pairs, both the live spaces and
their entry functional spaces intersect trivially in their respective
ambient spaces. Under uniform \(A\) the corresponding two local
matrices are independent by linear algebra. The random cuts on
them are independent as well. Use each local conditional predictor
under uniform \(A\), allowed since the affine space is now fixed.
The same covariance estimate as for (19), using (24) and the
stopping rule, gives (17) with probability tending to one.
Lemma S7 proves (23).

### Finite checks for the higher orders

Run `python3 research/combinatorics/replay/pfaffian_selection.py`
from the repository root on CPython 3.12.3 with assertions enabled.
The [checker](replay/pfaffian_selection.py) uses the binary matrix
routines in [the distance replay](replay/pfaffian_distance.py).
It computes the conditional variance in (12) by counting radical
dimensions under successive cuts and independent completions, for
\(1\le a,j\le12\). It checks the first three four-space values,
(14), (20) and the predictor bounds (using a rational one-cut
predictor with bound \(7/16\) in the finite test). For all 64
four-space forms it enumerates all cut tuples through \(j=3\)
and checks (22) at nullities zero and two. It tests all 16,384
six-dimensional forms with a fixed nonsingular first pair. Omitting
the Schur correction gives 6,720 wrong bits. It generates every proper affine set of four-space
forms by successive span extension and coset enumeration. On all
26,386 sets it counts the bit frequencies in the restriction fibres
for each of the 35 planes and 15 hyperplanes. The maximal averaged
losses are \(17/35\) and \(2/5\) as in (24). These internal finite
checks do not validate the entropy argument, asymptotics or arithmetic.
