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

## Choosing predecessor witnesses at the requested labels

**Proposition (A transport bound for target-matched witness choices).**
Fix a target coarse label \(b\bmod q\). Give each legal
carry \(x\) mass \(a_x>0\), with \(\sum_x a_x=1\).
Let \(D_x\subset\mathbb F_p\) be the attainable final digits
after matching \(x\) to a legal predecessor at \(b-\pi(x)\).
The digit includes the coarse overflow. Allow each carry
its own conditional law on \(D_x\), and assume \(D_x\ne
\varnothing\). Define
\[
 e=\max_{Z\subseteq\mathbb F_p}
       \left(\frac{|Z|}{p}-\sum_{x:\,D_x\cap Z\ne\varnothing}a_x\right).
\]
There is a choice of witnesses with \(C_b=\sum_z\mu_b(z)^2
\le 1/p+2e^2\). In particular \(e=0\) is equivalent to the
existence of an exactly uniform mixture, and
\[
                         e<\frac{1}{\sqrt{2p(p-1)}}
\]
suffices for the one-digit collision test.

To see this, send \(a_x\) units from the source to carry
\(x\), allow an edge \(x\to z\) of capacity 2 for each
\(z\in D_x\), and give each digit capacity \(1/p\) to the
sink. The minimum cut has capacity \(1-e\).
Indeed if \(Z\) is the set of digits on its sink side, all
carries incident to \(Z\) must lie on that side in any cut of
capacity at most one. Taking exactly those carries on the
sink side minimizes the cost at that \(Z\).
A maximum flow gives digit submasses \(u_z\le1/p\) totaling
\(1-e\). Assign each carry's unused mass to any allowed digit,
giving increments \(v_z\ge0\) with \(\sum v_z=e\).
The positive and negative parts of \(u_z+v_z-1/p\) each
have total at most \(e\), so
\(\sum_z(u_z+v_z-1/p)^2\le2e^2\). For any selection,
\(\mu_b(Z)\) is at most the total mass of carries
incident to \(Z\), so its total variation distance
from uniform is at least \(e\). Hence \(e\) is the
exact minimum total variation distance.
Each edge uses a single legal witness for the associated carry. Edges not
chosen in that representation impose no mutual site
exclusions. At uniform carry mass on \(n\) carries one may
certify \(e=0\) by integer transport with row sums \(p\)
and column sums \(n\).

**Proposition (Nearly full predecessor fibres can miss one prescribed digit with a small primitive spectrum).**
Let \(G=\mathbb Z/(pq)\mathbb Z\) and let \(X\) be any
carry support on which reduction modulo \(q\) is injective.
Fix \(B\in G\) above coarse label \(b\). In the abstract
group let the allowed predecessor support be
\(D=G\setminus(B-X)\). Take the law \(\lambda\) uniform
on coarse labels and conditionally uniform on their
available witnesses. Every coarse label has at least
\(p-1\) available lifts and
\[
     \max_{p\nmid a}|\widehat\lambda(a)|
                  \ \le\ \frac{|X|}{q(p-1)}.
\]
At \(b\), for every carry law supported on \(X\), the
matched distribution is exactly uniform on the \(p-1\)
digits other than \(B\)'s digit. Its collision is
\(1/(p-1)\). Even the mean normalized collision excess
over all coarse targets is at most \(|X|/[q(p-1)]\).

For a primitive character a full coarse fibre contributes
zero, and each modified fibre contributes minus the phase
of its omitted point, divided by \(q(p-1)\). At \(b\) the
omitted point \(B-x\) omits exactly the requested digit
for every \(x\). For another target \(b'\), write
\(\alpha_{b'}=\Pr(b'-\pi(x)\in b-\pi(X))\).
The nonprincipal digit amplitudes have magnitude at most
\(\alpha_{b'}/(p-1)\), by the same cancellation on each
complete fibre. Since \(0\le\alpha_{b'}\le1\) and
\(\sum_{b'}\alpha_{b'}=|X|\), Parseval gives the asserted
mean excess. This construction is a group comparison,
with no assertion that \(D\) is a factorial support. It
shows why a small global primitive spectrum or a mean
excess bound cannot by itself control the witnesses on
the actual requested labels.

For the uniform carry law on \(X\) the alignment is
explicit. Put \(s=|X|\). At every primitive \(a\),
\[
 \widehat\lambda(a)=-\frac{s}{q(p-1)}
             e^{-2\pi i aB/(pq)}\overline{\widehat\eta(a)}.
\]
At \(b\) the phase in the matched trace is therefore
constant within each primitive alias block. Coarse
injectivity gives
\(\sum_{a\equiv t\bmod p}|\widehat\eta(a)|^2=q/s\).
The trace gives \(|\widehat\mu_b(t)|=1/(p-1)\)
for each \(t\ne0\), regardless of the higher moments
of the carry law. For instance, for \(s=2^\ell\) and
the carry fourth moment bounded by \((3/8)^\ell\),
the sum of squared overlaps on all primitive characters
is at most \(p(3/2)^\ell/[q(p-1)^2]\). This follows by
substitution and the fourth moment over all \(pq\)
characters. Thus even a strong mean bound from actual
carry moments needs an additional restriction on the
predecessor witnesses to yield a prescribed-target bound.

## Which predecessor sites can link different carries?

**Proposition (The old terminal window cannot connect distinct requested carry labels).**
Use the [exponential width schedule](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#a-staircase-width-schedule-for-a-one-digit-terminal-step)
at \(p=257\). Assume the earlier all-divisible covers with
the inherited deletion budgets of that construction.
Let \(A=N-W\) be the successful aligned start, \(E\) the
resultant carry cut and \(B=N-U_{r-1}\) the start of the
largest old terminal window. At every \(N\) divisible
by \(p^r\) with \(r\ge16\), no two distinct resultant
carries can have their requested labels linked by a
signed combination of factorials supported entirely
at or after \(B\). The coefficients of the combination
may be arbitrary integers.

In units of \(A!\) the nonzero difference of two masked
prefixes before \(E\) has valuation less than
\[
              g=\left\lceil
               \frac{\min_i(J(W_i-1)+r)}2
                          \right\rceil
\]
by the signed-box comparison. This remains a distinction
modulo \(p^{g-D}\) after division by \(E!/A!\). Here
\(D=J(E)-J(A)=J(E-A)<g\), since \(A\) is aligned
modulo \(P_0>m>E-A\) and \(J(E-A)\le m/(p-1)\). The requested labels differ by the
negative of that carry difference. On the other hand
the first old-window site has valuation
\(D_B=J(B)-J(A)=J(W-1)-J(U_{r-1}-1)\) in units of \(A!\).
This identity holds also at higher boundary valuations
since each positive reverse distance in the window is
less than \(p^r\). All subsequent sites have valuation
at least \(D_B\).

For the width inequalities, let \(U=U_r\) and use
\(U_{r-1}\le U/4\) and \(W>U(1-1/(8m))\), since the
two widths are within \(2P_0<8prm\) of \(U\) and
\(U\ge64prm^2\). Legendre's formula gives
\[
 D_B-g
 \ \ge\ \frac{W/2-U_{r-1}}{p-1}-\frac{3r+1}{2}
 \ >\ 0 .
\]
Here \(J(W-1)\ge (W-1)/(p-1)-r\), because \(W<p^r\),
and \(g\le (W-1)/(2(p-1))+(r+1)/2\).
Also \(W/2-U_{r-1}>U/5\) for the schedule's \(m\ge8192\).
Thus every change wholly inside the old window vanishes
modulo \(p^{g-D}\) in units of \(E!\). The coarse
precision at the carry cut is at least \(g-D\), proving
the claim. In particular any two complete predecessor
witnesses for distinct requested labels must differ on
intervening sites of valuation less than \(g\) in
the original units. The argument leaves open how the
choices on those sites govern the final digit.


There is a corresponding equality on the spectrum. In
units of \(E!\) put \(Q=p^{J(W-1)+r-D}\) and
\(H=p^{J(W-1)+r-D_B}\). The old terminal support is in
the ideal of size \(H\), so its transform is constant
on frequency classes modulo \(H\). On each such class
\[
 \sum_{a\equiv t\bmod H}|\widehat\eta(a)|^2
                     =\frac{Q}{H}\sum_x\eta(x)^2 .
\]
Orthogonality requires equality of carries modulo
\(Q/H=p^{D_B-D}\), and earlier injectivity then forces
equality of the carries themselves. More generally, for a
moment order within the chosen signed-dissociation bound,
the normalized \(2k\)-th moment on each class equals the
probability of full physical site-count agreement among
two independent \(k\)-tuples of prefix masks. The same
orthogonality now applies to the \(k\)-fold difference,
which forces identical site counts modulo the comparison
precision. Its surviving phases are all one.

In particular, for a uniform carry support of size \(s\)
and a uniform old transversal to its own \(H/p\) coarse
labels, the full sum of squared overlaps on primitive
frequencies, with only this old factor, is exactly
\((Q/H)(p-1)/s\). The factor \(p-1\) is the old
transversal's squared mass on primitive characters in
its local group. The raw alias multiplicity \(Q/H\)
is retained in this identity. The intervening
witnesses are needed to supply the other coarse
labels and can change that squared sum.

## Literal depth-sixteen transport

**Proposition (Exact matched transport for two depth-sixteen targets).**
Take \(p=257\), \(W=6p\) and
\(N\equiv p^{16}\) or \(0\bmod p^{21}\), with \(N>0\).
Work modulo \(p^{21}\) in units of \((N-6p)!\) and put
\[
        U=\frac{(N-3p)!}{p^3(N-6p)!}.
\]
For each of \(T=0,10^{10}\), take the coarse target
\(p^{13}UT\bmod p^{20}\). The uniform law on the
369 retained auxiliary carries admits a compatible
choice of matched predecessor witnesses with exactly
uniform remaining digit in each of the two boundary
classes. The \(0\bmod p^{21}\) class consists of
overdivisible boundaries.

The [certificate](erdos404_prime257_depth16_matched_transport.txt)
gives 625 weighted pairs for each boundary and target
combination, evaluated at \(N=p^{16}\) and \(N=p^{21}\). Its rows
are the physical [first-layer masks](erdos404_prime257_depth16_auxiliary_masks.txt).
Each row has fixed witnesses in layers two and three
that match the target through \(p^{17}\). An edge
adds one mask from each of layers four and five.
The [checker](verify_erdos404_depth16_matched_transport.py)
multiplies literal consecutive factors, verifies all
allowed sites and checks that every edge labeled \(z\)
has total value \(p^{13}UT+p^{20}Uz\bmod p^{21}\).
These five layers are disjoint. The integer row totals
are all 257 and the column totals are all 369.
The resulting collision is \(1/257<1/256\).
A deterministic witness for each of the 369 equally
weighted carries could never pass the collision test.
Its counts have sum of squares at least
\(112\cdot4+145=593\), the minimum from filling the
257 digits as evenly as possible. This gives
\(593/369^2>1/256\). Polynomial evaluation modulo
\(p^{21}\) gives the
boundary progression claim. These are two prescribed
coarse targets, and the known uniform base remains
depth fifteen.

The two lists at \(N=p^{16}\) fail to cover the fine
digits at \(N=p^{16}(1+p^4 h)\) with \(1\le h<p\). All stored
pairs still match their coarse target modulo \(p^{20}\).
The literal derivative recurrence gives their new fine
digit \(z+h\,U^{-1}S'_I(N)\bmod p\), where \(S_I\)
is the normalized total polynomial of that edge and
the derivative is evaluated modulo \(p\). The unit in
the target stays fixed at all required digits, since
the variation of its numerator is divisible by \(p^{20}\)
and division by \(p^3\) loses just three digits.
The deformed support has between 222 and 246 digits
at \(T=0\) and between 223 and 244 at \(T=10^{10}\).
Thus even reweighting all these retained edges cannot
extend the certificate to any of these 256 classes
without introducing new witnesses. This is a statement
about the compact lists of pairs.

Replay with

~~~sh
python3 research/factorial/verify_erdos404_depth16_matched_transport.py
~~~

## Adaptive witnesses across the final boundary digit

**Proposition (A fixed witness law has an affine collision cost across boundary shifts).**
For normalized factorial weights in a width-\(W\)
window write \(F_j(X)=\prod_{i=1}^j(X-W+i)\).
At precision \(p^F\) with \(F\ge2\), change the boundary
from \(N_0\) to \(N_0+p^{F-1}h\), with \(h\bmod p\).
Each stored pair that matches a prescribed coarse
target at \(N_0\) still matches its coarse target if
the target is kept fixed modulo \(p^{F-1}\).
At a fixed affine normalization of the fine digit, its
fine value is \(a+hb\bmod p\). The derivative of a
weight beyond the second factor divisible by \(p\)
vanishes modulo \(p\). Consequently all choices after
that factor, including alternate predecessor masks,
leave the slope unchanged for a fixed choice on the
earlier sites.

Indeed the displacement kills all Taylor terms of
order at least two modulo \(p^F\). In the derivative
of a product at most one factor can be omitted from
each summand. Once two factors are divisible by \(p\),
every derivative summand therefore vanishes modulo
\(p\). A common affine change of the fine digits
only permutes each evaluated support.

Let \(\rho(a,b)\) be a probability law on a finite
set of affine pairs, fixed at every \(h\), and let
\(\mu_h\) be its law under \(a+hb\). Write
\(\rho_b=\sum_a\rho(a,b)\). There is an exact identity
\[
  \sum_{h\bmod p}\left(\sum_z\mu_h(z)^2-\frac1p\right)
     =p\sum_{a,b}\rho(a,b)^2-\sum_b\rho_b^2 .
\]
Two pairs with unequal slopes agree at exactly one
parameter, identical pairs agree at every parameter,
and distinct intercepts with equal slope never agree.
This counts their contributions to the pooled collisions.
In particular, exact uniformity at every parameter
requires every used slope's intercept law to be uniform
on all \(p\) intercepts. If the menu has \(M\) distinct
pairs and at most \(d\) intercepts per slope, then
Cauchy--Schwarz in each slope gives pooled excess
at least \((p-d)\sum_{a,b}\rho(a,b)^2\ge(p-d)/M\).
A pooled lower bound at least \(1/(p-1)\) precludes the
strict collision test at every parameter with one
fixed weighting. Witness weights selected separately
at each parameter are permitted in the lifting step.

**Proposition (Adaptive matched transport across the final depth-sixteen boundary digit).**
Use the depth-sixteen normalization and targets
\(T=0,10^{10}\) of the preceding literal certificate.
For each of \(N_0=p^{16},p^{21}\), all positive
\[
                   N\equiv N_0+p^{20}h\bmod p^{21},
             \qquad h\in\mathbb F_p,
\]
admit exact uniform matched transport for these targets
on the same 369 equally weighted carries. The
predecessor probabilities can be selected at the actual
boundary. For each of the four menus, no single fixed
probability law on its pairs can meet the strict
collision threshold at every \(h\).

The compact [exact-depth menu](erdos404_prime257_depth16_matched_transport_sweep.txt.xz)
and [overdivisible menu](erdos404_prime257_depth16_matched_transport_overdivisible_sweep.txt.xz)
store the physical masks. The [replay](verify_erdos404_depth16_matched_transport_sweep.py)
checks literal products, derivatives, reserved site
exclusions and all coarse matches. Each row has a fixed
choice of the two outer masks, and the two core masks
vary along the edges. All four later masks contributing
to a row have derivative zero modulo \(p\), as checked
for the stored masks. The unit \(U\) in the target can
change only by a multiple of \(p^{17}\) under a shift
by \(p^{20}h\), so its contribution to \(p^{13}UT\)
and to the fine normalization is unchanged. The replay
translates each row's intercept set by its slope times
\(h\bmod p\). At each parameter the integer transport
has row totals 257 and column totals 369, giving
collision exactly \(1/257\).

| Base \(N_0\) | Target \(T\) | Legal edges | Distinct affine pairs \(M\) | Maximal slope size \(d\) | Fixed-law excess lower bound |
|---:|---:|---:|---:|---:|---:|
| \(p^{16}\) | \(0\) | 2,280 | 2,252 | 43 | \(107/1126\) |
| \(p^{16}\) | \(10^{10}\) | 2,305 | 2,280 | 37 | \(11/114\) |
| \(p^{21}\) | \(0\) | 2,275 | 2,253 | 42 | \(215/2253\) |
| \(p^{21}\) | \(10^{10}\) | 2,257 | 2,235 | 33 | \(224/2235\) |

All four lower bounds exceed \(1/256\). The
obstruction allows arbitrary weights on the menu's
affine pairs, so applies in particular with the
carry marginal fixed. These classes already belong
to the earlier all-target depth-sixteen progressions.
Here the fixed two-target tests quantify the role of
adaptive witness selection inside those progressions.
Replay with

~~~sh
python3 research/factorial/verify_erdos404_depth16_matched_transport_sweep.py
~~~

## Removing upper boundary digits with a safe prefix cut

**Proposition (Trimming a safe prefix preserves exponential carry supply and shortens the boundary period).**
Use the exponential width construction at \(p=257\)
with the earlier all-divisible covers and inherited
deletion budgets and with aggregate per-layer charge
at most 112. For sufficiently large \(r\), choose the
resultant-good width \(W\) of the two aligned widths.
Put \(A=N-W\), \(F=J(W-1)+r\), and use the square-root
prefix length \(m\) and its safe carry cut \(E\).
There is an earlier safe cut \(C=A+c\), with
\(m/5\le c\le m/3\), with the following properties.

* For any target, fix one mask before \(C\) to pay
  its first \(d=J(C)-J(A)=J(c)\) digits. There remain
  \(\exp(\Omega_p(m))\) distinct compatible coarse
  carries at \(E\). In \(C!\) units the full and
  signed-box comparison precisions each lose \(d\)
  digits, preserving the range of frequency prefixes
  for the moment estimate.
* In those units the entire matched problem on
  \([C,N)\) has boundary period \(p^{F-d}\).
  Two positive boundaries congruent modulo this
  period have identical legal carry and witness sums
  when their relative deletion patterns and normalized
  targets agree. A matched law at one boundary
  applies at the other with the same collision and
  physical offsets. This removes \(d=\Theta_p(m)\)
  boundary digits for this allocation.

The protected-length bound in the width proof is
\(L/100+0.024m\) in an interval of length \(L\) in
the first \(m\) sites. In \([A+m/5,A+m/3]\) there
remain full unprotected layers and a safe point on
the \(p\)-grid for sufficiently large \(m\). The cut
\(E\) is in the last \(m/20\) sites. The segment
\([C,E)\) thus contains a positive fraction of \(m\)
in unprotected ordinary layers. At each such layer
make 97 undeleted sites available as free bits, using
the theorem allowing up to 209 sites to be excluded
from ordinary digit correction. The smaller reserved
covers serve the intervening jumps.

The earlier local cover induction up to \(C\) gives
a fixed prefix mask for the target modulo \(p^d\).
In \([C,E)\), choose the free bits and finish the
remaining low digits through \(J(E)-J(A)\) using
the available anchors. All subsequent weights are
divisible by \(p^d\) in \(A!\) units. Two distinct
choices of free bits give distinct masks in the first
\(m\) sites. The signed-box comparison gives distinct
values modulo \(p^g\) in \(A!\) units, where
\(g=\lceil\min_i(J(W_i-1)+r)/2\rceil\).
Every signed difference on \([C,E)\) has the factor
\(C!/A!\), of valuation \(d\). Dissociation holds
modulo \(p^{g-d}\) after normalizing at \(C\), with
the same coefficient range for high moments. The
full exponent is now \(F-d\); the difference between
full and comparison exponents is still \(F-g\).
Alignment of \(A\) modulo \(P_0>m\) gives \(d=J(c)\).
Legendre's formula gives \(d=\Theta_p(m)\). In this
width range \(F-d\ge r\) and \(F-d\ge d\).

In \(C!\) units every weight at offset \(j\ge0\)
from \(C\) is the polynomial
\(\prod_{i=1}^{j}(N-W+c+i)\) in \(N\).
All these weights are unchanged modulo \(p^{F-d}\)
when \(N\) changes by a multiple of \(p^{F-d}\).
The relative valuations, safe cuts and reserved
windows are unchanged because both boundaries are
divisible by \(p^r\) and \(W<p^r\). The signed-box
certificate stays valid for the variable masks by
the same congruence in \(C!\) units. To relate targets
in the original units, subtract the value of the
fixed prefix mask, divide by \(p^d\) and multiply by
the inverse of \((C!/A!)/p^d\) modulo \(p^{F-d}\).
This is a bijection of the corresponding low row
onto the suffix target group at each boundary.
Identical suffix targets use identical physical
offset masks, and returning to the original units
permutes the final digit. The earlier finite base
is unchanged. The shortened period still requires
a matched support estimate on its remaining classes.

## Alignment on the initial intervening sites

**Proposition (Every old primitive alias has an aligned lift through the early intervening sites).**
Use an exponential-schedule width at \(p=257\),
with \(A=N-W\), resultant cut \(E\), old-window start
\(B=N-U_{r-1}\), \(D=J(E)-J(A)\),
\(D_B=J(B)-J(A)\), and \(F=J(W-1)+r\).
Write \(E!/A!=p^D V\) with \(V\) a unit.
Suppose \(N\equiv N_0\bmod p^F\) with either
\(N_0=0\) or \(N_0=p^r\). For any fixed
\(0<\epsilon<1\), put
\[
  L=\left\lfloor
       \frac{(1-\epsilon)D_B}{\log_p(|N_0|+W)}
     \right\rfloor .
\]
For every primitive \(t\bmod p^{F-D_B}\) there is
a lift \(a\bmod p^{F-D}\) such that at \(a\) the
squared Fourier modulus of any actual guarded carry
law at \(E\) is \(1-O(W^2p^{-2\epsilon D_B})\).
The same bound holds simultaneously for any mask
law supported in \([E,A+L]\), including laws
selected with inherited exclusions. Here
\(L=\Theta_p(W/r)\) at fixed \(\epsilon\), for large
\(r\), much longer than the square-root prefix.

Take \(a'\) to be the centered representative of
\(V^{-1}t\bmod p^{F-D_B}\) and put
\(a=Va'\bmod p^{F-D}\).
Every weight through position \(L\) in \(A!\) units
is congruent modulo \(p^F\) to its integer value
at \(N_0\). The product formula bounds the absolute
value of the \(j\)-th such weight at \(N_0\) by
\((|N_0|+W)^j\). A sum \(S\) of their specialized
values therefore satisfies
\[
            |a'S|/p^F
               \le (L+1)p^{-\epsilon D_B}/2 .
\]
In \(E!\) units the character at \(a\) gives the
same phases for all allowed intervening masks.
The factor \(V\) cancels and the \(p^D\) accounts
for the denominator change. In the guarded carry
law the fixed target contributes a common phase
and the sign is reversed. For large \(r\),
\(D_B=\Theta_p(W)\) and the carry region lies
within these \(L\) positions. The phases of each
law lie in a centered arc after its common
translation. The real part after that translation
is at least the cosine of the arc's angular radius,
which proves the squared modulus bound.

The lift may depend on the alias, while it works
simultaneously for all laws on the stated sites.
Pointwise contraction on that entire early interval
cannot give a strict uniform loss on every lift.
The weight the later witnesses assign to these
aligned lifts remains an open estimate.
