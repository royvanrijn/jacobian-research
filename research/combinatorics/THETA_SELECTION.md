# The price of exceeding three eighths

One moving prime gives a uniform alternating form on the pivot half of
the primes. Rank two makes a typical coordinate one with probability
close to \(3/8\). Removing rank two costs one block of \(t\) bits in
dimension \(t\) for a linear message space. Removing rank four as well
costs a second block. The price repeats all the way to \(1/2\).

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

## Finite checks and scope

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
