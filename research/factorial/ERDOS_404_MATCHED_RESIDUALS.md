# Matched final-digit residuals for factorial carries

The [residual-support argument](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#iterating-the-carry-set-against-a-nearly-saturated-auxiliary)
uses actual previous-cover masks at the coarse label
specified by each carry. Here the probability law is
formed after that matching.

**Proposition (Exact collision and coarse-coset averaging for matched residuals).**
Put \(Q=pq\) and use a carry law \(\eta\) and a disjoint
witness law \(\lambda\), with \(\lambda\) projecting
uniformly modulo \(q\). Draw the carry \(x\), then draw a
legal witness at the requested coarse label \(b-x\bmod q\).
Write \(\mu_b\) for the conditional law of the high digit
of the sum. The residual digit differs from it by a reflection
and a translation. If \(C_b=\sum_z\mu_b(z)^2<1/(p-1)\),
all \(p\) high digits occur at that target. For equally
weighted witness banks with coarse-uniform laws \(\lambda_i\),
\(\mu_b\) is the equally weighted mixture of the
individual matched laws \(\mu_{i,b}\); exactly
\[
 C_b=\frac1{k}\sum_{i=1}^{k}\|\mu_{i,b}\|_2^2
       -\frac1{k^2}\sum_{i<j}\|\mu_{i,b}-\mu_{j,b}\|_2^2 .
\]
Thus extra bank choices reduce collisions when their
matched laws differ. All choices of the witness for one
representation are alternatives.

To prove the threshold, if only \(p-1\) digits occur,
Cauchy--Schwarz gives \(C_b\ge1/(p-1)\). For the exact
Fourier form take the transform convention
\(\widehat f(a)=\sum_x f(x)e^{-2\pi i ax/Q}\). Then
\(\mu_b(z)=q(\eta*\lambda)(b+qz)\), because the coarse
probability of \(b\) is \(1/q\). For \(1\le t<p\),
\[
 \widehat\mu_b(t)
    =\sum_{s\bmod q} \Omega_t(s)e^{2\pi i(t+ps)b/Q},
 \qquad
 \Omega_t(s)=\widehat\eta(t+ps)\widehat\lambda(t+ps).
\]
Parseval gives \(pC_b-1=\sum_{t=1}^{p-1}|\widehat\mu_b(t)|^2\).
Averaging over the \(L\) labels in
\(b_0+(q/L)\mathbb Z/q\mathbb Z\), \(L\mid q\), gives
the exact mean excess
\[
 \sum_{t=1}^{p-1}\sum_{j\bmod L}
     \left|\sum_{s\equiv j\bmod L}
              \Omega_t(s)e^{2\pi i(t+ps)b_0/Q}\right|^2 .
\]
Only the pairs with \(s-s'\) divisible by \(L\)
survive the averaging. If a disjoint legal mask menu
projects uniformly on a coset of order \(L\), the
shifted matched distributions can be mixed at the
prescribed target. Each menu value merely translates
the final digit after its coarse shift is paid.
Convexity bounds the mixed excess by the displayed
coset mean. A bound less than \(1/(p-1)\) on that mean
is sufficient for the collision test. With
\(L=q\) this is the squared Fourier overlap
\(\sum_{p\nmid a}|\widehat\eta(a)\widehat\lambda(a)|^2\).
The use at growing depth requires a compatible menu
and that overlap estimate at the actual target coset.

## Two-layer measurements

**Proposition (Exact two-layer matched residual calibrations).**
The [replay](verify_erdos404_matched_residuals.cpp) checks
actual width-\(2p\) masks at \(p=101,257,521\), at the
scopes below, with the one-digit collision test.
At depth two it checks every effective boundary
parameter and every coarse target in the stated runs.
At 101, two banks pass all 10,201 cases with 22 carry
bits. At 257, one bank passes all 66,049 cases with
26 carry bits. At 521, four banks pass all 271,441
cases with 26 carry bits, while the first two banks
pass only 87,505 of those cases. The unweighted
support is all \(p\) digits even in the failed
collision tests of these runs.

Take \(N=p^r u\), \(A=N-2p\), \(E=N-p\) and
\[
         U=\frac{E!/A!}{p}.
\]
The guard anchors in the first layer cover modulo \(p\).
On the first indicated number of nonanchor sites take
a fair binary mask conditional on its normalized sum
\(C\) being zero modulo \(p\), and put \(x=(C/p)U^{-1}
\bmod p^r\). The guard and the target determine a fixed
translation of these sums. Both \(U\) and the guarded
sums require the exact first-layer weights modulo
\(p^{r+1}\). The parameter \(u\bmod p\) therefore
accounts for all boundaries in these replays, with
\(u=0\) the higher-valuation class. In the last layer,
weights in \(E!\) units are their constant values
modulo \(p^r\). Each interleaved bank keeps the first
binary representative found for every label modulo
\(q=p^{r-1}\). Processing a site only extends previously
available labels, so each stored value is an actual
binary mask and its sites lie in that bank. The
first-layer masks, guard anchors and terminal banks
use disjoint sites. The replay counts every mask in
its guarded carry law, including coincident values.

Write the scaled excess as
\(p(p-1)(C_b-1/p)\), with threshold one. The table
reports its worst value over the tested cases; the
program compares the unrounded integer counts
\((p-1)\sum_z n_z^2<T^2\). The product in the
Cases column gives the number of boundary
parameters and the number of normalized target
translations tested. A sampled range consists of
0, 1, and evenly spaced labels up to its last label.

| Prime | Depth | Carry bits | Cases | Complete banks | First bank | First two | All complete |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 101 | 2 | 22 | \(101\times101\) | 4 | 1.302953 | 0.430041 | 0.182293 |
| 101 | 3 | 22 | \(101\times257\) | 4 | 0.499313 | 0.216615 | 0.102437 |
| 257 | 2 | 26 | \(257\times257\) | 4 | 0.495581 | 0.249933 | 0.118416 |
| 257 | 3 | 26 | \(17\times17\) | 12 | 0.313473 | 0.161864 | 0.025991 |
| 257 | 4 | 26 | \(9\times17\) | 8 | 0.302243 | 0.158415 | 0.041965 |
| 521 | 2 | 26 | \(521\times521\) | 4 | 4.154020 | 2.349651 | 0.934281 |
| 521 | 3 | 29 | \(17\times17\) | 16 | 0.315743 | 0.156677 | 0.019396 |
| 521 | 4 | 29 | \(5\times9\) | 12 | 0.293611 | 0.153167 | 0.024379 |

In the depth-three comparison the carry populations
divided by \(p^2\) are \(261185/257^2\) and
\(1031176/521^2\). In the 521 layout, pooling only
the first twelve of its sixteen banks changes the
worst excess from 0.019396 to 0.026019, close to
the twelve-bank value 0.025991 at 257. The extra banks
therefore improve the measured law at 521. Their
availability in this finite family gives no
uniform assertion: a single \(p\)-site terminal
layer has at most
\(\lfloor p/\lceil (r-1)\log_2 p\rceil\rfloor\)
disjoint banks each covering \(p^{r-1}\), by the
number of masks per bank. An unbounded-depth
comparison needs the earlier cover in wider
windows and a new estimate on its matched law.

~~~sh
g++ -std=c++20 -O3 -march=native -fopenmp research/factorial/verify_erdos404_matched_residuals.cpp -o /tmp/erdos404-matched
/tmp/erdos404-matched 101 2 22 4 101 101
/tmp/erdos404-matched 101 3 22 4 101 257
/tmp/erdos404-matched 257 2 26 4 257 257
/tmp/erdos404-matched 257 3 26 12 17 17
/tmp/erdos404-matched 257 4 26 8 9 17
/tmp/erdos404-matched 521 2 26 4 521 521
/tmp/erdos404-matched 521 3 29 16 17 17
/tmp/erdos404-matched 521 4 29 12 5 9
~~~

## Actual carry factors at growing depth

**Proposition (Guarded carry strips have joint prefix moments).**
In the [staircase construction](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#a-staircase-width-schedule-for-a-one-digit-terminal-step)
at \(257\), assume the earlier all-divisible covers
and total per-layer inherited charge at most 112.
For all sufficiently large geometric blocks the
compatible carry law can be a convolution of
\(\Omega(r)\) independent factors, up to a fixed
translation. Each factor is indexed by \(\ell_j\)
fair independent bits on one physical strip,
where \(\ell_j\) is proportional to the length
of the strip. One anchor mask works across all
choices. Distinct tuples give distinct coarse
carries. At every admissible resultant frequency
prefix \(a\equiv t\bmod p^b\) and with
\(0\le k_j\le h_{\rm dis}\), their actual transforms
satisfy
\[
 \mathbb E_{a\equiv t\bmod p^b}
       \prod_j|\widehat\eta_j(a)|^{2k_j}
   \ \le\
       \prod_j\left(\frac{\binom{2k_j}{k_j}}{4^{k_j}}\right)^{\ell_j}.
\]
Here take \(h_{\rm dis}\le P_0/16\) in the two-width
resultant comparison and \(b\le\lfloor\min_i F_i/2\rfloor\)
with \(F_i=J(W_i-1)+r\). The selected width is the
one certified for that signed count bound. This result
controls the carry side of the matched-residual
trace at every depth in the construction. The
part involving the predecessor's transform
remains to be estimated.

Use the successful aligned window and cut \(E\)
of the staircase proof. Let \(D=J(E)-J(A)\) in
the original units and split the available prefix
into consecutive strips with reverse distances
from \(E\) between \(L/2\) and \(L\), where \(L\)
halves at each strip and the extremes are rounded
to whole ordinary layers. Keep the strips with
\(L\ge 10^4 r U_{R-1}\). There are \(\Omega(r)\)
such scales since \(m\) has order at least
\(p^{R/2}/\operatorname{poly}(R)\) and the previous
block cap is \(O_p(p^{R/4})\).
The endpoint count in the staircase proof leaves
more than \(0.49L\) unprotected sites in whole
ordinary layers of each strip. Each such layer
can leave 48 ordinary anchor sites and still
provide 97 free sites after the inherited charge.
Thus the strip has \(n_j>.18L\) free bits.

At its first index \(a_j\) all its weights are
divisible by \(p^{J(a_j)-J(A)}\). Its sum modulo
\(p^D\) can assume at most
\(p^{J(E)-J(a_j)}\) labels, with
\(J(E)-J(a_j)\le L/(p-1)+O(r)\) by the reverse
distance valuation identity and Legendre's
formula. Pigeonhole leaves more than \(2^{.8 n_j}\)
masks in a single guard class for each strip.
By the [elementary shatter count](ERDOS_404_FRACTAL_UNCERTAINTY_TRIAL.md#physical-porosity-of-actual-carries),
that family shatters at least \(n_j/10\) free bits
for large \(n_j\). Keep one mask per assignment
there and take those assignments independently
and uniformly. Since the contribution of each
strip modulo \(p^D\) is fixed, the same prefix
anchor mask works across all tuples. The physical
signed-box comparison gives injectivity at the
coarse precision, since it is at least the
comparison precision.

In the mixed moment expansion the signed count
on any physical site is bounded by the order
\(k_j\) of its own strip. Prefix orthogonality
requires the signed sum to vanish at the
comparison precision in the original window
units, so the actual resultant dissociation
forces every site's count to agree. In particular
the independent shattered bits in strip \(j\)
must have matching binomial counts. Their
probability is \(\binom{2k_j}{k_j}/4^{k_j}\)
per bit. This proves the bound, allowing
different moment orders on different strips.
