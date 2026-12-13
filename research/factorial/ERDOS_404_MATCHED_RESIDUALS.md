# Matched final-digit residuals for factorial carries

The [residual-support argument](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#iterating-the-carry-set-against-a-nearly-saturated-auxiliary)
uses actual previous-cover masks at the coarse label
specified by each carry. Here the probability law is
formed after that matching.

At \(257\) the [disjoint earlier-shift construction](ERDOS_404_DEPTH17_UNIFORM.md)
now gives a matched law of final-digit collision \(1/257\) at
**every** prescribed 31-digit label at depth seventeen.
The last two layers alone leave one hole in the retained
catalogue. The earlier shifts choose between two carries at
the same lower label to avoid it. The estimate at arbitrary
depth remains open.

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
coarse targets. The [eight-layer proof](ERDOS_404_DEPTH16_UNIFORM.md)
gives uniform depth sixteen separately.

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

## Hall margins of actual depth-sixteen graphs

**Proposition (The exact depth-sixteen Hall margin is 11/31611).**
In the 1,028 graphs of the adaptive sweep above,
let \(X\) be the 369 physical carry rows and
let \(\Gamma(Z)\) be the rows incident to at
least one digit in \(Z\). For every nonempty
proper \(Z\subset\mathbb F_{257}\),
\[
                   257|\Gamma(Z)|-369|Z|\ge33 .
\]
Equality occurs at \(N=257^{16}+140\cdot257^{20}\),
normalized target \(T=0\), for digits \(224,237\).
Their neighborhoods, with rows indexed from zero,
are \(\{284,358\}\) and \(\{145,284\}\).
Thus for the specified uniform marginals the
minimum probability margin is \(33/(257\cdot369)
=11/31611\).

The [exact replay](verify_erdos404_depth16_hall_margin.py)
reconstructs the legal edges from the physical
mask decoder. Use one saturated integer transport
with row totals \(p\) and digit totals \(n=369\).
In its internal residual graph keep all forward
row-to-digit support edges. Keep each reverse
digit-to-row edge carrying at least 33 units.
The replay checks that all digits can reach one
another. For any cut specified by \(Z\), place
its neighboring rows on the side of \(Z\).
There is no forward support edge entering that
side from a row outside \(\Gamma(Z)\).
An entering path from a digit outside \(Z\) to
one inside must therefore enter on a reverse
edge of capacity at least 33. The sum of the
entering reverse capacities is exactly
\(p|\Gamma(Z)|-n|Z|\), by conservation of the
saturated transport. The checked equality cut
establishes sharpness.

On these unchanged graphs any combined
total-variation perturbation of the original
carry and digit marginals of at most \(11/31611\)
preserves Hall. The perturbation changes the
slack of each cut by at most that amount.
Support deletions can have a larger effect.
At the equality case, deleting the edge from
row 358 to digit 224 leaves every row and
digit represented but gives slack \(-224\).
Across the full sweep the replay finds
2,396 single-edge deletions in 708 graphs
that violate a singleton Hall cut while keeping
every vertex represented. These are deletions
of allowed pairs from the stored graphs.

The same marginals and margins transfer to
\(2p^{13}\) coarse labels at each of the 514
tested boundary classes by independent low
anchors. In the first five layers the nine
ordinary anchor sites per layer fill the first
five digits. The unused final layer supplies
the independent [eight-digit cover](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes),
in units of valuation five. Hence one can
choose a fixed anchor mask for each low label
modulo \(p^{13}\). Adding it translates both
verified coarse labels and uniformly permutes
their fine digits, leaving the transport graph
unchanged up to that permutation. The two
labels are distinct modulo \(p^{20}\), since
their difference is \(p^{13}U10^{10}\) in
the stored units. These labels constitute
a specified collection of matched graphs
within the earlier covered progressions.

The unused terminal sites \(N-20,\ldots,N-1\)
give a further finite amplification. Write
\(w_d=(N-d)!/(N-6p)!\) for their weights. The
ratios \(w_{20-i}/w_{20}\) are congruent to
\((-1)^i19!/(19-i)!\) modulo \(p^{16}\).
The integer identity
\[
  p^8=\sum_{i=0}^{19} b_i\,\frac{19!}{(19-i)!}
\]
holds with
\[
 (b_i)=(-40,-43,-47,-58,-44,-51,-48,-55,-53,-55,
          -53,-53,-58,-58,-55,56,58,58,58,58).
\]
Put \(c_i=(-1)^ib_i\). For \(1\le j\le58\) let
\(A_j\) be the spare mask on sites \(c_i\ge j\)
and \(B_j\) the mask on sites \(c_i\le-j\).
The 58 steps \(A_j-B_j\), interpreted as
differences of values, form a closed walk on
the low labels modulo \(p^{13}\), with full
increment \(p^8w_{20}\bmod p^{20}\).
Each \(A_j,B_j\) is a legal alternative and the
walk is used only in the proof.

For each low label \(b\), let \(L(b)\) be its
fixed anchor witness as above. Write \(D_b\)
for its coarse lifts modulo \(p^{20}\) available
as \(L(b-s)+s\) for the spare masks \(s\)
including zero. Put \(\delta=p^{13}U10^{10}\),
the difference between the two primary fibres.
If \(D_b\cup(D_b+\delta)\) has at most three
points, then \(D_b\) is a singleton or two
\(\delta\)-adjacent points. Indeed \(\delta\)
has order \(p^7>3\), so a nonempty support
of at most three points cannot be invariant.
For a step from \(b\) to \(b+A_j-B_j\), the
same low witness \(L(b-B_j)\), lifted by
\(B_j\) or \(A_j\), gives lifts in both rows
with relative difference \(A_j-B_j\).
If the two rows each give at most three
coarse fibres, these lifts differ from their
respective \(L\) values by \(0,\delta\) or
\(-\delta\). Telescoping along a translate of
the walk confined to such rows gives
\(p^8w_{20}=k\delta\bmod p^{20}\) with
\(|k|\le116\). But the ratio after division
by \(p^{13}\) is
\[
 \frac{\prod_{d=20}^{3p-1}(-d)}{p^2}\,
          (10^{10})^{-1}
       \equiv 22631234867143585 \pmod{p^7}.
\]
It is farther than 116 from zero modulo
\(p^7\). The ratio agrees at every actual
\(p^{16}\)-divisible boundary by reducing
the product before division by \(p^2\).
Every translate of the walk therefore
visits a low row yielding at least four
complete coarse fibres. Counting translates
gives at least \(\lceil p^{13}/58\rceil\)
such rows. Thus the stored matched laws
and the independent low anchors and
spares certify at least
\(2p^{13}+2\lceil p^{13}/58\rceil\) coarse
fibres in each tested boundary class.

~~~sh
python3 research/factorial/verify_erdos404_depth16_hall_margin.py
~~~

## Certifying Hall from two witness moments

**Proposition (Within-carry witness variance bounds every Hall cut).**
Take a reference law \(P_x\) with full support on
the legal digit neighbors of each carry \(x\) of mass
\(\eta(x)\). Write \(v=\sum_x\eta(x)P_x\) for the digit
marginal and \(C=\sum_x\eta(x)P_xP_x^{\mathsf T}\)
for the joint law of two independent digits conditional
on the same carry. Suppose \(0\le\theta<1\) and for every
real \(f\) with \(v^{\mathsf T} f=0\),
\[
         f^{\mathsf T}C f\ \le\
                \theta\sum_z v_z f(z)^2.
\]
For a set \(U\) of digits the carry mass all of whose
neighbors lie in \(U\) is at most
\[
             v(U)^2+\theta v(U)(1-v(U)).
\]
Indeed that carry mass is at most
\(\sum_x\eta(x)P_x(U)^2\); apply the quadratic
bound to \(f=1_U-v(U)\). The right side
increases with \(v(U)\). It can be bounded for
all \(U\) of any size by the sum of that many
largest column masses. To certify Hall, bound the
mass wholly contained in \(U\) by \(|U|/p\) and
take complements. For \(n\) equally weighted
carries it suffices to obtain a strict upper
bound less than \((\lfloor n|U|/p\rfloor+1)/n\).
The estimate uses the two compatible witnesses
on each individual carry, without requiring the
reference law to have uniform marginal.

**Proposition (Two witness moments certify the middle Hall cuts in every depth-sixteen graph).**
For the 1,028 graphs of the depth-sixteen sweep,
three column rescalings with row normalization
give a legal reference law with
\(\theta=819/1024\) in the preceding inequality.
The sorted-column bound certifies integer cut
slack at least 66 when the complement of the
tested digit set has size 3 through 254.
Direct neighborhood counts certify the four
extreme sizes, yielding a Hall verification
without constructing a transport.

The [exact replay](verify_erdos404_depth16_hall_spectral.cpp)
takes the physical graph from the shared factorial
decoder. Write \(n=369\), \(L=2^{20}\), and use
nonnegative integer row weights \(A_{xz}\) of
sum \(L\) on their legal edges. Start with equal
rounded weights. Three times divide the weights
in each column by its column mass using a
\(2^{32}\) numerator scale and rounding down,
then restore each row to \(L\) by floor division
and distributing its remainder in digit order.
All tested legal weights stay positive.
If \(d\) is the vector of final integer column
masses, the replay verifies positive definiteness
of
\[
       K=819 n L\,\operatorname{diag}(d)
                  +1024(dd^{\mathsf T}-n A^{\mathsf T}A).
\]
Dividing by \(1024(nL)^2\) gives
\(\theta\operatorname{diag}(v)-C+vv^{\mathsf T}\),
which proves the required bound on the centered
subspace. The approximate Cholesky step only
proposes a matrix \(T/2^{23}\) with integral \(T\)
for a scaled matrix \(2^{-e}K\).
The exact residual after subtracting
\(TT^{\mathsf T}/2^{46}\) is strictly diagonally
dominant with positive diagonal. This proves
positivity by the quadratic form, irrespective
of floating-point rounding in the proposal.
The cut bounds use integer comparisons of the
sorted column sums. For the extremes, the
minimum row degree is two, every pair of digits
contains at most two complete row supports,
and singleton and pair digit neighborhoods have
sizes at least two and three respectively.

~~~sh
g++ -std=c++20 -O3 -fopenmp research/factorial/verify_erdos404_depth16_hall_spectral.cpp -o /tmp/erdos404-hall-spectral
python3 research/factorial/verify_erdos404_depth16_matched_transport_sweep.py --graphs | /tmp/erdos404-hall-spectral
~~~

## Retaining matched carries with bounded loss of mass

**Proposition (A bounded change of the carry law preserves the resultant moment bounds).**
For the target-matched graph let \(\eta\) be the original
law on physical carries. Fix \(\Lambda\ge1\). There is
a carry law \(\widetilde\eta\le\Lambda\eta\) and a legal
matched law with uniform fine digit if and only if
\[
           \eta(\{x:D_x\cap Z\ne\varnothing\})
                     \ \ge\ |Z|/(p\Lambda)
                   \qquad(Z\subseteq\mathbb F_p).
\]
In particular a lower bound \(\delta>0\) on the carry
mass incident to every individual digit suffices with
\(\Lambda=1/\delta\).

Use the transport network above with source
capacities \(\Lambda\eta(x)\) and digit capacities
\(1/p\). Every digit capacity is filled exactly
when each cut with digit set \(Z\) on the sink
side has capacity at least one, which gives
the stated inequality. The masses used on the
source edges form \(\widetilde\eta\). For the
singleton version, every nonempty \(Z\) has
neighborhood mass at least \(\delta\), and
\(|Z|/p\le1\).

Under the signed-box dissociation hypotheses,
the bound on the \(2k\)-th carry moment on
each valid frequency-prefix class increases by
at most \(\Lambda^{2k}\) under this change.
Indeed orthogonality leaves only pairs of
\(k\)-tuples with identical physical site
counts. Each surviving phase is one, and
the mass of each pair of tuples increases
by at most \(\Lambda^{2k}\). On the exponential
width schedule, if the original law uses \(\ell=\Omega_p(m)\)
independent guarded bits, the first squared
moment bound \(2^{-\ell}\) remains
\(\exp(-\Omega_p(m))\) for
\(\Lambda=p^{O(r)}\). Thus a singleton
neighborhood estimate on the scale \(p^{-O(r)}\)
would suffice for balancing without giving up
the resultant first-moment scale. This does
not supply that estimate for actual witnesses.

## Extra lifts from actual reserve sites

**Proposition (A short factorial word forces additional predecessor lifts in every reserve coset).**
At \(p=257\) use the exponential width schedule,
the safe carry cut \(E\) and the earlier
all-divisible covers with inherited deletions.
For all sufficiently large \(r\) there is a
depth-indexed reserve of 107 actual sites,
at most two per ordinary layer at each depth,
with cumulative charge at most 110 per layer
over the depths. They avoid the frozen base tail,
the protected interior windows and the inherited
deletions. In \(E!\) units put
\[
 e_*=J(N-1)-J(E),\qquad q=p^{e_*+r-1},
 \qquad G=\mathbb Z/(pq)\mathbb Z .
\]
An integer word of length \(K<p^{0.03r}\)
on their weights generates the fine kernel
\(qG\), uniformly at every \(p^r\)-divisible
boundary. The legal reserve menu uses zero
or one site. The integer word serves in the
proof of growth.

Let \(A_{\rm old}\) be any legal predecessor
support on the complement of the pool that
covers modulo \(q\). In each coset of the
subgroup containing the reserve weights and
specified below, adjoining the menu increases
its size by at least the number of incomplete
fibres in that coset divided by \(K\).
The number of singleton fibres is multiplied
by at most \(1-1/K\). In particular, if the
coset contains \(q_C\) coarse labels, the enlarged
support has at least \(q_C/K\) labels with two
or more predecessor lifts there.

Enumerate the ordinary \(p\)-site layers in
increasing reverse distance, omitting the frozen
depth-fifteen tail and all reserved interior
windows. These exclusions are fixed by the
reverse endpoint valuations for endpoints at
positive distance less than \(p^r\). For each
depth \(r\) and \(0\le j\le70\) set the ideal
layer index
\[
       I_{r,j}=\left\lfloor
         0.982r+\frac{2jr}{70p\log_p r}
                    \right\rfloor .
\]
For \(35\le j\le70\) the request has charge two
for adjacent sites. The other requests have
charge one. Start the schedule above an absolute
threshold. Assign the requests in order of ideal
index to available layers, processing at most
110 units of charge per layer and preserving
this order. Each request is assigned to its
ideal layer or the next. To prove this, fix any
interval of \(u\) ideal layers. The function
inside the floor increases by at least \(0.982\)
per depth at fixed \(j\), so the total weight
of requests in that interval is at most
\((107/0.982)u+107\). If a request at ideal
layer \(\ell\) remains after processing
\(\ell+1\), consider the uninterrupted queue
ending there, starting at layer \(a\).
Every layer from \(a\) to \(\ell+1\) processes
at least 109 units of charge before the
request could be placed, since a pending
request has weight at most two. All those
processed requests have ideal indices in
\([a,\ell]\). With \(u=\ell-a+1\) this
contradicts
\[
                   109(u+1)>(107/0.982)u+107 .
\]
For sufficiently large \(r\) the ideal gaps
within each depth tend to infinity. Thus no
actual layer is used for two different
requests of the same depth. At a paired
layer there are at least 145 surviving
sites under the 112 deletion budget.
An adjacent-free subset of 257 sites has
at most 129, so two adjacent survivors
can be chosen. Use the earlier site of a
pair as the principal site. The predecessor
call excludes the entire reserve, with unit
or double charge in each selected layer.
The 110 cumulative charges leave two
further charges within the 112 budget for
the carry construction.

The omitted length in any aligned interval
of length \(u\) in \([0,2pr]\) at reverse
distance is \(u/100+O_p(r^{\log_p4}+1)\)
as an upper bound. Count the endpoints
whose reserved windows meet that interval.
At depth \(j\) there are at most \(u/p^j+3\),
and only \(j\le\log_p(2pr)\) occur. The
density sum is less than \(1/100\), and the
sum of the relevant caps gives the error
term. The error is \(o(r/\log_p r)\) and
the frozen tail contributes only \(15p\).
Consequently all selected sites have reverse
distance \(O_p(r)\), lie after \(E\) and
inside the prior maximum width for large \(r\).
Write \(d_0>\cdots>d_{70}\) for the reverse
distances of the principal sites, using
index \(N-1-d_j\). With \(d=J(d_0)\), the
count just proved gives \(d<0.998r\), since
\[
                d_0\le
                   \left(\frac{0.982p}{0.99}+o(1)\right)r .
\]
All \(d_j\) exceed \(r\). Each consecutive
gap is at most
\((2/(70\cdot0.99)+o(1))r/\log_p r\),
using the ideal gap, the one-layer scheduling
error and the omitted-length estimate.
The first 35 gaps have total at least
\(r/\log_p r-O(p)\), and all 70 have
total at least \(2r/\log_p r-O(p)\).

Normalize at the earliest principal site.
Let \(P_j(N)\) be the principal weight in
these units, so its negative specialization
has absolute value \(a_j=d_0!/d_j!\), with
\(a_0=1\). Each integer radix \(a_{j+1}/a_j\)
has base \(p\) logarithm at most \(0.0293r\)
for sufficiently large \(r\), by the upper gap
bound and \(d_0=O_p(r)\). The lower gap
sums and \(d_j>r\) give
\[
                          a_{35}>p^d,\qquad
                          a_{70}>p^{d+r-1}.
\]
Expand \(p^{d+r-1}\) in the full radices
and insert the specialization signs. This
gives a word in the \(P_j\) with that
constant value and all coefficients of
magnitude at most \(p^{0.0293r}\).
Let \(b\) be its derivative at zero.
Expand the centered representative of
\(-b\bmod p^d\), with signs, in the first
35 radices. The resulting coefficients
express it as a sum of the \(P_j(0)\)
for \(j<35\). For each such \(j\), the
adjacent partner of \(P_j\) has weight
\((N-d_j)P_j\). That weight plus
\(d_jP_j\) is exactly \(NP_j\), with
constant zero and derivative \(P_j(0)\).
Use the derivative coefficients on these
adjacent words. The corrected word has
constant \(p^{d+r-1}\) and derivative
divisible by \(p^d\). Terms of order
at least two vanish modulo \(p^{d+r}\)
at every \(p^r\)-divisible \(N\) since
\(d<r\). Thus the valuation after returning
to \(E!\) units is \(e_*+r-1\).
The total absolute coefficient sum, including
the multiplication by \(d_j=O_p(r)\), is
\(O_p(rp^{0.0293r})<p^{0.03r}\).
This argument includes overdivisible boundaries.

For the growth proof take the subgroup
\(G_0=p^{e_*-J(d_0)}G\); each coset has
\(q_C=p^{r-1+J(d_0)}\) coarse labels.
Write \(S\) for the legal menu, \(D=A_{\rm old}+S\),
and \(\Delta=|D\cap C|-|A_{\rm old}\cap C|\) in a
coset \(C\) of \(G_0\).
Both \(A_{\rm old}\cap C\) and its translate
by any reserve weight are in \(D\cap C\);
their symmetric difference has size at most
\(2\Delta\). The same bound holds for
translation by the negative weight. The
triangle inequality along the word bounds
the difference after translation by \(g\)
by \(2K\Delta\). Each incomplete fibre was
nonempty and is a proper subset of a
\(p\)-cycle under \(g\), so contributes at
least two to that difference.

For singleton fibres let \(L_A,L_D\) be
the sets of their sole elements in \(C\) for
\(A_{\rm old},D\) respectively.
Since \(A_{\rm old}\) covers every coarse
label, \(L_D\subset L_A\cap(L_A+w)\) for
each reserve weight \(w\). The same
triangle argument now gives
\(|L_A\mathbin{\triangle}(L_A+g)|
 \le2K(|L_A|-|L_D|)\).
The left side is \(2|L_A|\), since \(g\)
preserves each coarse label and changes
its fine digit. This proves the claimed
singleton contraction. The resulting
counts average over entire reserve cosets,
and do not bound the carry mass incident
to a prescribed digit.

## Polynomial widths with carries in the old start coset

**Proposition (A polynomial width schedule puts the actual carries in one old start coset).**
Set \(p=257\). Keep \(U_j=pj\) for
\(j\le15\), put \(U_{16}=p^6\), and for \(r\ge17\) set
\[
 \begin{split}
 s_r&=\max\{s\ge1: 4p(s+2)p^{2s}\le U_{r-1}\},\\
 P_r&=p^{s_r},\qquad m_r=\lfloor P_r/2\rfloor,\\
 W^-_r&=(\lceil U_{r-1}/P_r\rceil+1)P_r,\qquad
 W^+_r=W^-_r+P_r,\qquad U_r=W^+_r .
 \end{split}
\]
Assume the earlier all-divisible local covers with
these width caps, at the same-endpoint depth under the
inherited deletion guarantee and at smaller exact interior
depths with empty inherited deletions. The earlier local cover at this endpoint may
choose either of its admissible widths for the given
boundary and inherited exclusions, with coverage at
that width for every target.
For each \(r\ge17\) and every \(N>0\)
with \(p^r\mid N\), the two candidate starts are safe
with respect to all smaller interior reservations.
One of the candidate widths has a family of at least
\(2^{0.08m_r}\) legal prefix masks with the following
properties.

Let \(A=N-W\) be the chosen start, let \(E\) be a safe
grid cut in the last \(m_r/20\) sites of its first
\(m_r\) sites, and let \(B'\) be either admissible start
of the depth-\((r-1)\) window at the same \(N\) when
\(r\ge18\). At \(r=17\) use the base start \(B'=N-p^6\)
for the assumed full support in the depth-sixteen cap.
The variable parts of the prefix masks are before \(E\)
and have one common normalized residue modulo
\(p^{J(B')-J(A)}\). For any target, a single additional
anchor mask in \([A,B')\), disjoint from all the variable
sites, pays the remaining low digits to that precision.
The distinct resulting carries in \(B'!\) units have
distinct labels through the coarse precision of the
depth-\((r-1)\) step, and an earlier witness supported
on \([B',N)\) can be selected independently of the
prefix sites. The same guard class works at either
admissible \(B'\), with the fixed anchor adjusted to
the selected cut and target. One can further retain
\(\Omega(m_r)\) independent shattered bits and the
signed-box prefix moments described below.
The cumulative inherited and current charge on each
ordinary layer is assumed at most 112, and all charged
sites avoid the protected interior windows.
The [protected seed](ERDOS_404_DEPTH16_UNIFORM.md#the-inherited-deletion-seed-and-the-next-step)
provides the depth-sixteen call when the last eight layers are frozen.

**Growth of the widths.**
The set defining \(s_r\) contains 2 at the seed and
thereafter, since \(16p^5<p^6\).
The \(P_r\) are nondecreasing. Write \(U=U_{r-1}\),
\(P=P_r\), and \(m=m_r\). Both widths are aligned
modulo \(P\), and
\[
    P\le W^-_r-U<2P,\qquad 2P\le U_r-U<3P .
\]
Since \(P\le\sqrt U\),
\(\sqrt{U_r}\le\sqrt U+3/2\), so \(U_r=O_p(r^2)\).
Maximality of \(s_r\) gives
\(P\gg_p\sqrt{U/(1+\log r)}\).
The increments of \(\sqrt U\) are therefore
\(\gg_p1/\sqrt{\log r}\), giving
\(U_r\gg_p r^2/\log r\) and \(m_r\gg_p r/\log r\).
The explicit upper bound \(U_j\le(p^3+1.5j)^2\le2p^6j^2\)
for \(j\ge16\) gives \(U_r<p^{r-1}\) for every \(r\ge17\)
by comparison at 17 and monotonicity of \(p^{r-1}/r^2\).
It also gives \(U_j<p^j/j^4\) for every \(j\ge16\), by
comparison at 16 and monotonicity of \(p^j/j^6\). Hence
\[
  \sum_{j\ge2}U_j/p^j
  \le \sum_{j=2}^{15}j/p^{j-1}+\sum_{j=16}^\infty j^{-4}<1/100.
\]

**Safe starts and cuts.**
For either candidate \(A=N-W\), alignment
\(p^{s_r}\mid A\) holds since \(P\mid W\) and
\(s_r<r\). An interior endpoint \(Y=N-d\),
\(0<d<W<p^{r-1}\), has exact depth \(v_p(d)\),
even when \(v_p(N)>r\). Reserve \([Y-U_j,Y)\)
at each such exact depth \(j\ge2\).
A reservation ending strictly after \(A\) at depth
\(j<s_r\) cannot cross \(A\), because the endpoint
distance from \(A\) is at least \(p^j>U_j\).
For \(j\ge s_r\) the endpoint distance is at least
\(P\). In every case \(U_j<P/2\), as follows. Put
\(a=\lfloor\log_p W\rfloor\), so \(j\le a\), and
\(U\ge p^a/2\) since \(W\le U+3\sqrt U\le2U\).
If \(a\le15\) then \(U_a\le15p<P/2\), using
\(P\ge p^2\). If \(16\le a\le63\) then
\(s_r\ge\lfloor a/2\rfloor-1\), because its
threshold inequality follows from
\(8(\lfloor a/2\rfloor+1)\le p\). Here \(P\ge p^7\)
and \(U_a\le(p^3+95)^2<P/2\). If \(a\ge64\),
put \(k=\lfloor a/3\rfloor\ge21\). Since
\(8(k+2)\le p^{k-1}\le p^{a-2k-1}\), we have
\(s_r\ge k\). Also \(U_a\le2p^6a^2<p^k/2\), by
\(a\le3k+2\) and comparison at \(k=21\).
This proves the high-depth reservations miss the
first \(m\) sites and do not cross \(A\).
The same argument at depth \(r-1\) makes its two
candidate starts safe for their own smaller interior
windows. For the seed start \(N-p^6\), the interior
depths are at most five, and their endpoint distances
from that aligned start are at least \(p^j>U_j\).

Only depths \(2\le j<s_r\) can protect sites in the
first \(m\) positions. Their caps sum to less than
\(0.001m\). At \(s_r=2\) the sum is empty.
For \(3\le s_r\le16\) its ratio to \(m\) is at most
\(ps_r^2/(p^{s_r}-1)\), decreasing from less than
\(0.001\) at three. For \(s_r\ge17\) use
\(119p+2p^6s_r^3\), again giving the ratio below
\(0.001\). In any interval of length \(u\) in the
first \(m\) sites the total protected length is at
most
\[
        u/100+2\sum_{2\le j<s_r}U_j < u/100+0.002m
\]
by counting possible endpoints within distance
\(u+U_j\) at each depth. Protected starts and ends
are on the \(p\)-grid. Since \(m\ge33024\), the
last \(m/20\) positions have a safe grid cut \(E\)
and more than \(0.938m\) sites before \(E\) lie in
unprotected whole ordinary layers. Both widths
exceed \(U+m\), so \(E<N-U\le B'\).

**Two-width signed-box comparison.**
Put \(H_0=\lfloor P/16\rfloor\),
\(F_i=J(W_i-1)+r\) and
\(g=\lceil\min_i F_i/2\rceil\).
If both candidates have nonzero signed relations at
degree \(<m\) modulo \(p^g\), with coefficient
magnitudes at most \(H_0\), use their difference
polynomials
\[
       Q_i(X)=\sum_{j<m} c_{ij}
                   \prod_{l=1}^j(X-W_i+l).
\]
Nonzero constants cannot be relations.
Every complex root is within \(H_0+1\) of some
\(W_i-l\), by dividing by the largest product
and geometric dominance. The two root regions
are disjoint because
\(m+2(H_0+1)<P\).
The integer resultant is nonzero and is divisible
by \(p^g\) since both polynomials vanish modulo
\(p^g\) at \(N\). At a root of one polynomial each
factor of the other is bounded by \(2P\).
The evaluation of that other polynomial is at most
\(2H_0(2P)^{m-1}\). With the leading coefficient
also at most \(H_0\),
\[
 \log_p |\operatorname{Res}|
   \le (m^2+2m)(s_r+1) \le P^2(s_r+2)
   \le U/(4p) < g .
\]
The last comparison follows already from counting
multiples of \(p\) up to \(W_i-1\ge U\). This
contradiction selects a good width for the actual
boundary and the whole signed box.

**A common guard and one filling mask.**
In each unprotected layer before \(E\) reserve 97
undeleted sites for free bits. With up to 112
charged sites there are at least 48 other sites
for ordinary digit correction, by the established
209-deletion cover. Write \(n\) for the free bit
count, so \(n\ge0.34m\). Since the earlier
smaller width differs from \(U\) by \(P_{r-1}\le P\)
when \(r\ge18\), both old starts satisfy \(0<B'-A\le4P\).
This bound also holds at the fixed seed start.
Let \(B_*\) be the later of them and
\(D_*=J(B_*)-J(A)\). The reverse valuation identity
and Legendre give
\[
 D_*\le4P/(p-1)+a+1.
\]
Maximality of \(s_r\) gives \(W<5p(s_r+3)p^{2s_r+2}\), so
\(a+1\le3s_r+6\). With \(s_r\ge2\), \(m=(P-1)/2\),
and \(\log_2p<8.01\), the preceding bound gives
\(D_*\log_2p\le0.26m\).
Among the \(2^n\) free masks choose a largest
common residue class modulo \(p^{D_*}\) in
\(A!\) units. It has at least \(2^{0.08m}\)
masks, or at least \(2^{0.23n}\) by
\(D_*\log_2p/n\le0.26/0.34\).
It fixes their contribution modulo
\(p^{d'}\) for either \(d'=J(B')-J(A)\).

The low cover in \([A,B')\) after excluding all
the free bits and the inherited sites follows
by the usual strong induction along valuation
endpoints. At an ordinary outgoing digit at least 48 sites
survive. A layer reserved for a later endpoint
has all its sites available if used at such an
ordinary step. At a
larger outgoing jump of exact depth \(j\)
use its full earlier cover in its protected
interval inside \([A,B')\), paying the lower
digits up to its actual start first. These
intervals do not cross \(A\); the free site
and inherited exclusions miss them. For the
endpoint \(B'\) itself any outgoing jump ends
at \(B'\), and its entire protected interval
likewise lies before \(B'\). No site at \(B'\)
or later is required for this low cover.
Thus choose one fixed anchor mask filling
the target minus the common free residue
through \(d'\). This can be done after the
actual earlier start \(B'\) and any exclusions
in its window have been selected.

Distinct free masks differ only in the first
\(m\) sites, so their differences have
valuation below \(g\) in \(A!\) units.
They are all divisible by \(p^{d'}\).
After paying \(d'\) and dividing by \(B'!/A!\),
they remain distinct modulo \(p^{g-d'}\) in
\(B'!\) units. Here \(d'=O(P)=o(g)\) and
\(g-d'\le F-d'-1\), the old coarse exponent.
An earlier witness on the chosen \([B',N)\)
is disjoint from all the active prefix
masks, and can be found for every requested
coarse label using the earlier all-divisible
depth and the assumed exclusions.

The class has a shattered set of at least
\(\lfloor n/50\rfloor\) coordinates, by
Sauer--Shelah since the binary entropy at
\(1/50\) is less than \(0.23\).
Choose one witness mask per assignment to that set
and use independent fair assignments. For
\(1\le k\le H_0\) the squared \(k\)-th
carry Fourier moment on every frequency
prefix class modulo \(p^b\), \(0\le b\le F-g\),
is at most
\[
           \left(\frac{\binom{2k}{k}}{4^k}\right)^{\lfloor n/50\rfloor}
\]
in \(B'!\) units. Indeed prefix orthogonality
requires the signed count sum in original units
to vanish modulo \(p^{F-b}\), so all physical site
counts must coincide. The fixed anchor cancels.
In particular the independent shattered
counts must coincide, giving the bound.

In the exponential-width construction the predecessor
starts above the comparison valuation, so distinct
carry requests are separated below every old weight.
Here \(J(B')-J(A)=O(P)\) and the guarded family lies
in one coset at that valuation. The intervening
part of the old window can participate in matching
distinct requested labels. An estimate on its
actual witness edges is still required. The very
late reserve sites of the preceding proposition
have valuation at least \(J(N-1)-J(B')-O_p(r)\)
in old-window units, above \(g-d'\) for large \(r\).
Their reserve cosets still separate the distinct
carry requests. The [all-divisible base](ERDOS_404_DEPTH16_UNIFORM.md)
now includes depth sixteen.

## Both portions of the old witness must vary

**Proposition (At the zero specialization both parts of the matched predecessor distinguish the actual carries).**
Use the polynomial-width construction and a fixed
permitted predecessor start \(B'\) and fixed coarse
target. Let \(F=J(W-1)+r\). Suppose the positive
boundary is divisible by \(p^F\). Fix
\(0<\epsilon<1\) and put
\[
 L=\left\lfloor
             (1-\epsilon)(F-1)/\log_p W
       \right\rfloor .
\]
For sufficiently large \(r\), choose any compatible
predecessor witness per carry. Restrict its sites
to \([B',A+L)\) or to \([A+L,N)\). Either
restriction distinguishes all the distinct
carries. In particular any class of exponentially
many carries in \(m\), including a fixed
positive-mass subset under uniform carry choices,
has \(\Omega_p(m/\log r)\) shattered physical
sites in each of the two regions.

For two carries subtract their full coarse
matching equations in \(A!\) units. The fixed
anchor cancels. All relative weights may be
evaluated at zero modulo \(p^F\). Let \(C\)
be the nonzero integer difference of their
free prefix sums at zero. Nonvanishing follows
from signed-box dissociation, and the product
formula gives \(|C|\le2W^m\).
The old witness difference must cancel \(C\)
modulo \(p^{F-1}\).
If the two early restrictions agree, that
difference starts at valuation
\(J(A+L)-J(A)\). This exceeds
\(m\log_p W+\log_p 2\) for large \(r\):
\(L=\Theta_p(W/\log W)\), while
\(m=O_p(\sqrt{W/\log W})\), and the
valuation equals \(L/(p-1)+O(\log_p W)\).
It cannot cancel the actual valuation of \(C\)
through the required precision.

If the late restrictions agree, the old
difference uses only offsets less than \(L\)
and has integer magnitude at most \(2W^L\).
The combined magnitude is below \(p^{F-1}\),
so the congruence would be an integer
equality. Every old term is an integer
multiple of the zero-specialized weight
at offset \(t=B'-A\). Its magnitude is at
least \((W-t)^t>2W^m\) for large \(r\),
since \(2m<t\le4P\) and \(P=o(W)\).
This contradicts \(0<|C|\le2W^m\).
The shatter count applied on at most
\(W=O_p(r^2)\) sites then gives the
stated dimensions in both regions.
The conclusion constrains the physical
choices that can create a Hall deficit
at these boundaries. It does not bound
their joint fine digits.

## Changes within one coarse fibre

**Proposition (Short separated factorial bands cannot change the final digit).**
Let \(p^r\mid N\), \(W<p^r\),
\(A=N-W\) and \(F=J(W-1)+r\). Work
in \(A!\) units. Suppose two binary masks
agree outside bands of consecutive sites
in the window, ordered from earliest to
latest. Write \(e_i\) for the normalized
valuation of the first site in band \(i\),
and \(\ell_i\) for its length. Assume
\[
  2W^{\ell_i-1}<p^{r-1},\qquad
  2W^{\ell_i-1}<p^{e_{i+1}-e_i}
                   \quad\text{for each consecutive pair of bands}.
\]
The second inequality is needed only for a
band with a successor. If the two masks
agree modulo \(p^{F-1}\), they agree
modulo \(p^F\). In particular a single
changed interval of length at most
\((1-\epsilon)r/\log_p W\), at fixed
\(\epsilon>0\) and large \(r\), cannot
change the fine lift at its coarse label.
The assertion holds also at the first
exact-depth and all overdivisible boundaries.

Normalize a signed difference in one band
by its first factorial. Its specialization
at \(N=0\) is an integer of absolute value
at most \(2W^{\ell_i-1}\), since each
factor has absolute value at most \(W\).
The actual normalized difference agrees
with it modulo \(p^r\). The specialized
absolute weights increase by integer
ratios at least two, except that the
last two physical sites of the window
have ratio one and opposite signs.
With binary differences, an absolute
weight strictly dominates the sum of
all earlier weights wherever the ratios
are at least two. Thus a specialized
zero forces the changed sites to be
empty except for the possible cancellation
of those last two opposite weights. That
exception in the actual coefficients is
\(\pm((N-2)!+(N-1)!)=\pm N(N-2)!\).
It vanishes at full precision because
\(J(N-2)=J(N-1)\) and \(p^r\mid N\).

Discard every band of zero specialization,
which changes no full value. If any band
remains, take the earliest. Its nonzero
specialization has valuation strictly below
\(r-1\) and below the gap to the next band,
if one remains. In \(A!\) units its actual
valuation is therefore below \(e_i+r-1\)
and below every later term. Since
\(e_i+r-1\le F-1\), the total difference
cannot vanish modulo \(p^{F-1}\).
This proves the claim. Consequently chains
of coarse-preserving short edits stay in
one fine lift, even when each edit can
choose its allowed sites adaptively.

**Proposition (Sparse coarse witnesses with two erasures give two lifts at every target).**
Let \(\pi:G\to Q\) be the quotient from
\(\mathbb Z/p^{k+1}\) to \(\mathbb Z/p^k\),
with \(k\ge1\). Suppose every coarse label
has a legal sparse mask, with the same
availability after excluding the union of
any two sparse masks. Then each coarse
label has at least two distinct full lifts
from masks which are unions of at most
three disjoint sparse masks.

Indeed, fix a target \(b\) and suppose
such unions gave just one full value
there. Any two sparse masks at the same
coarse \(u\) can be combined separately
with one sparse mask at \(b-u\) avoiding
both. Their values must equal, giving
a unique full value \(s(u)\) for sparse
witnesses at each coarse label.
For every \(u,v\) choose disjoint sparse
masks at \(u,v\) and then a third at
\(b-u-v\) avoiding both. Their sum and a
disjoint two-mask representation using
labels \(u+v,b-u-v\) both give the unique
value at \(b\). Hence
\(s(u)+s(v)=s(u+v)\). A cyclic group of
order \(p^{k+1}\) admits no additive
section of the quotient onto the cyclic
group of order \(p^k\): a lift of a
generator always has order \(p^{k+1}\).
This contradiction works at each \(b\).

At \(p=257\) the certified [sparse depth-two alphabet](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#positive-local-alphabets-for-two-and-three-digits)
uses at most four sites per mask after
47 deletions. Thus in the last \(p\) sites
of every \(p^2\)-divisible boundary,
even after 39 deletions, every label
modulo \(p^2\) has at least two lifts
modulo \(p^3\) using at most twelve sites
each. Its depth-three five-site counterpart
survives 23 deletions. It gives the same
two-lift conclusion modulo \(p^4\) after
13 deletions for every \(p^3\)-divisible
boundary, using at most fifteen sites.
Only the coarse cover hypotheses are
used at these precisions.

**Proposition (A sparse nonzero subgroup of reserve shifts suffices for two lifts with the same protected suffix).**
Keep the cyclic quotient \(\pi:G\to Q\).
Fix a target \(b\in Q\) and a nonzero
subgroup \(H_0\le Q\). Let the sparse reserve
masks, outside the protected suffix, supply
every label in \(H_0\) after excluding
any one sparse reserve mask. Suppose the
predecessor supplies every label in the
coset \(b-H_0\) after exclusion of the
union of any three sparse reserve masks.
Then there are two different full values
over \(b\), each from one predecessor mask
and at most two disjoint reserve masks.

If the legal sums at \(b\) were singleton,
a common predecessor at \(b-u\) avoiding
two reserve alternatives at \(u\) would
force both reserves to have the same value.
Write this value as \(s(u)\), for \(u\in H_0\).
Choose disjoint reserve witnesses for \(u,v\)
and choose an alternative for \(u+v\).
A common predecessor at \(b-u-v\) can
avoid all three masks. The two combined
values at \(b\) force
\(s(u)+s(v)=s(u+v)\). The preimage of
a nonzero \(H_0\) under \(\pi\) is again
a nonsplit cyclic prime-power extension,
giving a contradiction. Only the predecessor
uses the protected suffix, once per actual
representation. This condition can use a
reserve covering just a subgroup of order
\(p\) in the coarse quotient. Constructing
such reserve masks with the required growing
valuation and deletion cost remains open.

**Proposition (Two disjoint coarse sections and one spare give two lifts at every label).**
In the same cyclic quotient suppose two
disjoint pools each supply every coarse
label. Choose one lift \(a(x)\) and \(c(x)\)
from each pool for each label \(x\).
At most one coarse target has singleton
support from the sums \(a(x)+c(b-x)\).
Indeed, if both \(b,b'\) were singleton,
\(c(y+b'-b)-c(y)\) would be the same full
difference for every \(y\). Summing over
the cycle of translation by \(b'-b\) is
impossible: if its coarse order is \(d>1\),
every lift of that difference has order
\(pd\), so \(d\) times the constant is
nonzero. With one spare site of nonzero
coarse value, both \(b\) and its translate
by the negative spare value cannot be this
exception. Use the nonexceptional target
and add the spare when needed.

In any ordinary layer at \(257\),
even after six arbitrary deletions, every
label modulo \(p^2\) therefore has two lifts
modulo \(p^3\) in the layer's own units.
The certified result that [any 125 sites give two digits](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#any-125-sites-in-an-ordinary-layer-cover-two-digits-at-257)
gives the two disjoint pools. At least one
further site remains and all sites are
units modulo \(p\) in these units. This
applies at all ordinary starts, including
ones with any upper boundary parameter.

## Sparse prefix choices in the polynomial width schedule

**Proposition (Sparse guarded carries survive in the polynomial width schedule).**
Use the polynomial-width shared-old-coset
placement at \(p=257\), with seed cap \(U_{16}=p^6\), and
assume its earlier all-divisible and inherited-deletion
covers. At every \(r\ge17\), every \(p^r\)-divisible
boundary, and every prescribed target, retain at least
\(2^{m_r/400}\) of its distinct legal same-coset prefix
carries such that each prefix mask uses at most 35 sites
in any unprotected ordinary layer. In fact all these masks
can use one common anchor mask of at most 13 sites in each
unprotected ordinary layer, with the remaining variable
masks using at most 22 sites per such layer. Protected
windows use their earlier covering masks without a new
sparsity assertion. The separate one-erasure
condition for full predecessors remains open.

**A 13-site ordinary alphabet from any 87 sites.**
At a \(p\)-aligned ordinary layer start the residues of
its normalized factorials modulo \(p\) are
\(0!,1!,\ldots,256!\bmod p\). Their exact multiplicity
histogram is \((95,53,13,3,1)\), indexed by nonzero
multiplicity \(1,\ldots,5\). The sum of the 32 largest
multiplicities is
\[
                        5+3\cdot4+13\cdot3+15\cdot2=86.
\]
Thus any 87 surviving sites yield 33 distinct residues;
choose one site per residue. A 13-element subset of those
sites supplies any requested residue modulo 257. This is
the Dias da Silva--Hamidoune restricted sumset bound,
since \(13(33-13)+1=261\). For this specific instance a
short self-contained argument is available. If a target
\(v\in\mathbb F_{257}\) is missing on 13 distinct residues,
the polynomial
\[
 \prod_{c\in\mathbb F_{257}\setminus\{v\}}
       \left(\sum_{i=1}^{13}x_i-c\right)
       \prod_{i<j}(x_j-x_i)
\]
vanishes on the 13-fold grid from those 33 residues.
Its degree is \(334\). Use distinct exponents
\(t_i\) given by \(16,21,22,\ldots,32\), summing to
334. The coefficient of their monomial, by Vandermonde
expansion of the top homogeneous term, is
\[
  256!\det\!\left[\frac1{(t_i-(j-1))!}\right]_{i,j=1}^{13}
   =\frac{256!\prod_{i<j}(t_j-t_i)}{\prod_{i=1}^{13}t_i!}
   \ne0 \quad\text{in }\mathbb F_{257}.
\]
Choose subsets of the 33-residue set of sizes \(t_i+1\)
in the coordinates. Interpolation gives this coefficient
as the sum of evaluations on the smaller grid divided
by the products of the Lagrange denominators. Indeed
the product of those univariate functionals vanishes on
any monomial with one exponent below \(t_i\), and at
total degree at most \(\sum_i t_i\) the only monomial with
none below is the indicated monomial. All evaluations
are zero, a contradiction.

**The sharper guard cost.**
Write \(P=P_r\), \(m=(P-1)/2\), \(U=U_{r-1}\), and
\(s=\log_pP\). The current candidate widths exceed
\(U\) by less than \(3P\). If \(r=17\), take the assumed
seed start \(N-U_{16}\) directly, so the gap to the old
start is less than \(3P\). If \(r\ge18\) and
\(P_{r-1}=P\), then \(U\) is itself a multiple of \(P\).
The current upper candidate exceeds \(U\) by \(2P\),
and the prior lower candidate is \(U-P\), so the gap
from the current start to either prior start is at most
\(3P\). If \(r\ge18\) and \(P_{r-1}<P\), then both are
powers of \(p\), so \(P_{r-1}\le P/p\) and the maximum
gap is less than \((3+1/p)P\). Thus the valuation of
the guard up to the latest possible old start satisfies
\[
  D_*\le (3+1/p)P/(p-1)+a+1,\qquad
  a=\lfloor\log_p W\rfloor.
\]
The width estimate \(a+1\le3s+6\) in the polynomial
placement still holds. With \(\log_2p<801/100\),
the bound on guard bits per \(m\) is at most
\[
   2\gamma+\frac{\gamma+(801/100)(3s+6)}{(p^s-1)/2}
   <\frac{192}{1000},\qquad
   \gamma=\frac{(801/100)(3+1/p)}{p-1}.
\]
The fraction with the denominator \((p^s-1)/2\)
decreases with \(s\ge2\), and the inequality holds at
\(s=2\) by a rational comparison.

**Counting sparse choices.**
At least \(0.938m/p\) unprotected whole layers
lie before \(E\). In each of them choose 58 of
the at least 145 surviving sites for variable masks;
allow all subsets of size at most 22. Leave the other
at least 87 sites for the ordinary correction just
proved. Any other unprotected ordinary layer of the
low anchor region admits the same 13-site bound;
protected regions use the assumed earlier covers with
no variable sites in them.

There are exactly
\[
 M=\sum_{i=0}^{22}\binom{58}{i}
       =12530657037564856
\]
variable masks in each such layer, and \(M^5>2^{267}\).
Consequently the free entropy before fixing guard is
larger than \((938/1000)(267/5)m/257\) bits.
A largest common guard class modulo \(p^{D_*}\)
preserves at least
\[
  2^{\,[(938/1000)(267/5)/257-192/1000]\,m}
          \ \ge\ 2^{m/400}
\]
masks, since the exponent coefficient is
\(1863/642500>1/400\).
A single fixed anchor mask in the complementary sites
matches the remaining low digits through the selected
earlier start, using the same valuation induction
and protection checks as in the polynomial-width
proof. The chosen guard supplies a common residue through
either old start. Distinct changing masks remain
distinct by the same signed-box resultant, since
they differ only in the initial \(m\) sites. The
combined occupancy is at most \(22+13=35\) on
any unprotected ordinary layer. As before a shattered
set of \(\Omega(m)\) positions can also be retained
if needed for moment bounds: the number of possible
variable positions is at most \(m\) and at least
\((58\cdot0.938/p)m\), and the class contains
\(2^{m/400}\) masks.

The finite arithmetic checks require only an integer
loop for the residues and exact binomial coefficients:

~~~python
from collections import Counter
from fractions import Fraction
from math import comb

p = 257
x = 1
values = Counter()
for j in range(p):
    if j:
        x = x*j % p
    values[x] += 1
assert Counter(values.values()) == {1: 95, 2: 53, 3: 13, 4: 3, 5: 1}
assert sum(sorted(values.values(), reverse=True)[:32]) == 86
assert p**100 < 2**801
gamma = Fraction(801,100) * (3+Fraction(1,p)) / (p-1)
assert 2*gamma + (gamma+12*Fraction(801,100))/((p*p-1)//2) < Fraction(192,1000)
M = sum(comb(58,i) for i in range(23))
assert M == 12530657037564856 and M**5 > 2**267
gain = Fraction(938,1000)*Fraction(267,5)/p-Fraction(192,1000)
assert gain == Fraction(1863,642500) > Fraction(1,400)
~~~

## Independent switches before the previous cover

Let \(p=257\), \(G=\mathbb Z/(pq)\), \(q\) a power of \(p\).
Reserve sites covering modulo \(q\). Use further mutually disjoint
groups of sites outside this cover. For group \(i\), let \(T_i(b)\)
consist of the digits \(z\in\mathbb F_p\) attained by binary masks
of value \(b+qz\) with \(0\le b<q\). Write
\[
 m_i=\max_b |T_i(b)|,\qquad
 D_i=\{\{\delta,-\delta\}:0\ne\delta\in
                         \bigcup_b(T_i(b)-T_i(b))\}.
\]
Thus a direction is unsigned. Different directions may use different
labels. All groups use the same units.

For any one choice of a nonempty fibre per group we can subtract
one representative per fibre from a prescribed target, then settle
the lower residue once with the reserved cover. Changing the
representatives now adds the sumset of the translated fibres in
the final digit. This also works for any subcollections within
the chosen fibres, including a single pair per group. It never
combines two alternative masks on the same sites.

**Proposition (Hall obstruction and direct fibre bound for 23 groups).**
With 23 groups, failure at even one target implies both
\[
 \sum_i(m_i-1)\le255,\qquad
 \exists\, I\ne\varnothing:\quad
                \left|\bigcup_{i\in I}D_i\right|<|I|.
\]
If \(|I|=k\), every fibre in each of these \(k\) groups has
at most \(k\) digits.

Indeed, summing maximum fibres by Cauchy–Davenport gives at least
\(\min(p,1+\sum_i(m_i-1))\) digits. For the other assertion, a
matching of all groups to distinct directions gives 23 switch
increments, nonzero and distinct up to sign. By
[Balandraud, Theorem 3](https://arxiv.org/pdf/1702.06419)
their subset sums, including the empty sum, number at least
\(\min(p,1+23\cdot24/2)=p\). Hence Hall's condition fails.
Explicitly, from an unmatched group of a maximum matching follow
edges to signs and matched edges back to groups. No reached sign
can be unmatched by maximality of the matching size. The reached
groups have one more element than their neighbourhood. Any
nonempty fibre \(T\) there has
\(\min(p,2|T|-1)\le |T-T|\le 2k-1\), as claimed.

A 24-point fibre in each group gives 23 directions per group
and permits greedy matching. In the common-label setting within
each group, **13 points suffice**, even 12 in twenty groups and
13 in three. The lower labels need never agree across groups.
The matching test also applies when no individual fibre is large.

**Proposition (Common progression rigidity at twelve digits per group).**
Suppose every \(m_i\ge12\) and a target fails. There is a single
\(d\in\mathbb F_p^\times\) and there are integers \(a_i\ge11\)
with
\[
 \sum_i(a_i-11)\le2,\qquad
 D_i\subseteq\{\{\pm jd\}:1\le j\le a_i\}.
\]
Every occupied fibre of group \(i\) lies in a translate of
\(d[0,a_i]\). In at least 21 groups the direction set consists
of exactly the first eleven multiples up to sign, and every
12-point fibre in those groups is a full progression of step \(d\).

Choose a 12-point subset \(T_i\) of one fibre per group.
Join \(i,j\) if \(|T_i+T_j|\ge24\). Three disjoint edges would
gain three digits over the Cauchy–Davenport lower bound
\(1+23\cdot11=254\), giving all 257 digits. Delete the endpoints
of a maximal matching. At least 19 groups remain, and every pair
among them has sumset size exactly \(23=12+12-1<257-1\).
[Vosper's critical pair theorem](https://doi.org/10.1112/jlms/s1-31.2.200)
in the [form stated by Jayasuriya, Reich and Wheeler, Theorem 4.1](https://www.mathematics.pitt.edu/sites/default/files/Revised%20Inverse%20EHP%20Finite%20Groups.pdf#page=5)
makes them progressions of a common step up to sign. That step
is unique up to sign since just the two adjacent differences
occur eleven times as ordered differences of a 12-term progression.

For completeness the critical pair step follows by additive
energy. For \(a=|A|\ge b=|B|\ge2\) and
\(|A+B|=a+b-1\le p-2\), induct lexicographically on
\((a+b,b)\). If one summand is an interval in some step,
the first translation by that step adds exactly one point
to the other summand, since each further translation adds
at least one until saturation. Thus the other summand has
one run in that step. This treats \(b=2\). The same conclusion
holds if \(A+B\) is an interval. Its complement \(C\) is
an interval of length at least two and \(C-A\) misses \(B\),
so \(|C-A|=p-b=|C|+a-1\) by Cauchy–Davenport.

For \(b\ge3\) set \(t_x=|A\cap(B+x)|\). If \(2\le t_x<b\),
the pair \(A\cup(B+x),(A-x)\cap B\) has unchanged total
size, smaller minimum and sumset contained in \(A+B\).
Equality follows from Cauchy–Davenport and induction makes
the sumset an interval. Otherwise put \(R=\{x:t_x=b\}\).
Counting equal differences or equal sums gives
\[
 ab+b(b-1)|R|=\sum_x t_x^2
       \ge (ab)^2/(a+b-1).
\]
Thus \(|R|\ge a(a-1)/(a+b-1)>a-b\).
Since \(R+B\subseteq A\), Cauchy–Davenport gives
\(|R|=a-b+1\) and \(R+B=A\). Here \(|R|\ge2\), since for
\(a=b\ge3\) the displayed lower bound on \(|R|\) exceeds one.
Apply induction to \(R,B\) with smaller total size.

Measure differences in units \(d\) of this step. Let \(a_i\) be
the largest circular distance of two points in **any** one
fibre of group \(i\). Thus \(a_i\le128\). If \(a_i\le10\),
centering on a point puts its 12-point set inside \([-10,10]\)
with ordinary diameter at most ten, which is impossible.

Take any three indices to test, whether or not
in the matching. Choose twelve of the at least 19 progression
groups avoiding these three. Their sum is a translate of
\([0,132]\). For each remaining group choose a pair at distance
\(a_i\), orienting its difference positively. Adding that pair
to an interval of length at least 133 extends its length by
\(a_i\) up to saturation, since \(a_i\le128\). Failure forces
\(133+\sum_{\rm remaining}a_i\le256\), so the eleven remaining
groups have total excess over eleven at most two. If the total
excess were larger, three indices could have been chosen
carrying at least three units of it. This proves the bound.
Now \(a_i\le13\), so centering each fibre as above gives the
ordinary interval assertion. For \(a_i=11\) a 12-point subset
fills its interval and gives every asserted sign.

This is sharp as an abstract support test. A reserved transversal
\([0,q-1]\) and eleven independent copies of \(q\) per group
give just 254 final digits. Even two additional copies across
the groups leave one digit missing. This example makes no
factorial claim.

**Proposition (Two directions per part in 129 parts suffice).**
For any partition into \(g\ge129\) disjoint parts in place of
the groups, failure forces at least \(g-128\) parts with at
most one direction each. Separately, at least \(g-128\) parts
have their directions contained in the same two sign classes.

For the first assertion take 129 parts with at least two
directions each, if possible. Repeatedly take triples with
distinct representatives. Each triple has at least seven
subset sums by Balandraud's bound. Suppose \(l\) parts remain.
If \(l\ge3\), all the remaining direction sets equal the same
two-element set. Otherwise some three sets have union of
size at least three and admit distinct representatives by
Hall's condition. Also \(l\) is a multiple of three.

When \(l>0\), write \(a,b\) for the two increments up to sign.
We can realize at least \(\min(p,2l)\) sums. If one is twice
the other up to sign, take one small step and \(l-1\) double
steps, obtaining an interval of length \(2l\) in the small
step. Otherwise blocks of four using \(a,a,b,b\) give nine
distinct sums, since a coincidence would force \(a/b\) to be
one of \(\pm1,\pm2,\pm1/2\). Remainders of one, two or three
give at least two, four or six sums using respectively \(a\),
\(a,b\) or \(a,a,b\). Cauchy–Davenport proves the claim and
combining with the triples gives at least
\(\min(p,6(129-l)/3+2l)=p\). For \(l=0\) the triples alone
suffice.

For the separate assertion greedily take such triples from
all \(g\) parts, with no minimum degree assumption. Failure
permits at most 42 triples. The remaining graph has matching
number at most two. Discard its at most two matched parts.
Every remaining edge ends at a matched sign, proving the bound.

A part with at most one direction has at most two digits per
fibre. Furthermore every two nonzero switches there intersect
in their changed sites. Otherwise cancel the common sites of
each pair and orient both increments as \(a\). Combining
the two disjoint pairs would also give the direction of
\(2a\). Consequently deleting the changed sites of **any**
one switch leaves a cube on which every equality of lower
labels is an equality at full precision.

**Corollary (A common near-unit alias in the obstructing groups).**
On the \(g-128\) parts confined to two common directions,
failure implies a single
\(t\in\mathbb F_p^\times\) such that for every probability law on
the legal masks in each group, and every occupied coarse label,
the conditional final-digit law \(\nu\) satisfies
\[
             |\widehat\nu(t)|^2\ge\cos^2(16\pi/257).
\]
In fact pad the two signs if necessary and choose representatives
\(a,b\ne0\). Among the \(17^2>257\) values
\(bx-ay\bmod257\) with \(0\le x,y\le16\) there is a repeat.
Subtracting the points gives a nonzero vector congruent to
\(t(a,b)\), with both coordinates of magnitude at most 16.
Thus after multiplication by \(t\), any two digits in a
fibre differ by at most 16 in circular distance. Centering at
one digit puts them in \([-16,16]\), where the total span is
at most 16 by the same pairwise bound. Rotate the midpoint
of this arc to the positive real axis and take real parts.

For the unconditioned sum law \(\rho_i\) modulo \(pq\) this implies
\[
 \frac{\sum_{s\bmod q}|\widehat\rho_i(t+ps)|^2}
      {\sum_{s\bmod q}|\widehat\rho_i(ps)|^2}
 \ \ge\ \cos^2(16\pi/257).
\]
Indeed orthogonality in \(s\) forces equal coarse labels in the
two copies. This gives the average of the conditional squares
with weights proportional to the squared lower masses. A
sufficient estimate is therefore to rule out \(g-128\) simultaneous
ratios this large at any one nonzero \(t\), using any fixed
mask law per group. Even the law and lower fibre used to
contradict the conditional bound can depend on \(i,t\).
For a fair mask the numerator and denominator use the actual
products of cosine squares. The constant threshold alone
does not bound those products. Under the twelve-digit
hypothesis, the progression result gives the stronger common
frequency \(t=d^{-1}\) on all 23 whole groups, with lower
bound \(\cos^2(13\pi/257)\) by the same rotation argument.

## Placing the groups at every divisible boundary

**Proposition (A fresh allocation of 23 groups from depth sixteen).**
Use the [uniform base through fifteen](ERDOS_404_DEPTH15_UNIFORM.md)
at \(p=257\). Set the caps in physical sites to
\[
 U_j=pj\quad(1\le j\le15),\qquad
 U_j=p^3\,192^{j-16}\quad(j\ge16).
\]
The following allocation is defined for every \(r\ge16\) and
positive \(N\) divisible by \(p^r\). Use windows of length a multiple of \(p\). At the first
failure of the all-divisible local-cover induction in these caps, the
Hall and direct fibre obstructions hold on this allocation.
It uses one copy of the preceding cover, with no inherited
deletions. In particular excluding the obstruction at all
these depths would give \(f(1,257)=\infty\).

Count layers of \(p\) sites backwards, so layer \(l\) is
\([N-pl,N-p(l-1))\). In the interval of width \(U_r\), mark
the windows \([Y-U_j,Y)\) for interior boundaries
\(Y=N-d\), \(0<d<U_r\), \(j=v_p(d)\ge2\).
Here \(U_r<p^r\), so \(v_p(Y)=j<r\) also at higher valuations
of \(N\). Each reservation is a union of whole layers.
In the last \(L\) layers, \(pL\le U_r\), a reservation
meeting these layers has \(d<pL\). The marked fraction is at most
\[
 \sum_{j\ge2}U_j/p^j
 \le\sum_{j=2}^{15}j/p^{j-1}+
           p^{-13}/(1-192/p)<1/100.
\]
Use the ordinal numbers of the unmarked layers, starting at
one from the terminal end. Put
\[
 t_0=U_{r-1}/p,\qquad
 n_i=\left\lceil (t_{i-1}+r)/4\right\rceil,\qquad
 t_i=t_{i-1}+n_i\quad(1\le i\le23).
\]
Group \(i\) uses the 248 nonanchor sites in each unmarked
layer of ordinal \(t_{i-1}+1,\ldots,t_i\). Exclude offsets
\(4,9,43,115,143,165,199,211,234\) from each layer start.
These [nine anchors](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes)
cover modulo \(p\) in that layer's units since the site residues
are \(j!\bmod p\). Every group is strictly outside the previous
cap in the sense that all its sites are before \(N-U_{r-1}\).

The placement fits, since
\[
 t_{23}\le (5/4)^{23}(t_0+r+4)<170(t_0+r+4)
                              <0.99\,U_r/p .
\]
Indeed \(t_i+r+4\le(5/4)(t_{i-1}+r+4)\), and
\(5^{23}<170\cdot4^{23}\).
For \(r=16\) use \(t_0=15\) and \(U_{16}/p=p^2\).
For \(r\ge17\) use \(U_r/p=192t_0\) and
\((r+4)/t_0\le21/p^2\).
Let \(L_i\) be the actual layer number of unmarked layer
\(t_i\). End the allocation at width \(W=pL_{23}\) and write
\(A=N-W\). No marked window with endpoint strictly inside
\((A,N)\) crosses \(A\), since that would mark layer \(L_{23}\).

Work in \(A!\) units with \(F=J(W-1)+r\) and \(q=p^{F-1}\),
where \(J(d)=v_p(d!)\). We verify the reserved coarse cover
assuming the preceding all-divisible steps. For each interior
multiple \(Y\) of \(p\) after \(A\), cover through precision
\(J(Y)-J(A)\) on \([A,Y)\), avoiding the groups. At an
ordinary step use the nine anchors in the preceding layer,
whether marked or unmarked. At depth \(j\ge2\) use the
earlier cover in its reservation. In both cases use the
already proved prefix coverage through the valuation of
the start factorial of that local cover, with empty prefix
at \(A\). The start is a multiple of \(p\) and rechoosing
the prefix avoids using overlapping reservations twice.
If a cover is shorter than its cap use its actual aligned
start. Finally use the preceding depth-\((r-1)\) cover at
\(N\) itself, inside the untouched last \(U_{r-1}\) sites.
Its start has the same prefix property. This covers through
\(J(N-1)-J(A)+r-1=F-1\). This last step needs coverage at
higher-divisibility endpoints. The base and the asserted
induction both include them.

Thus the 23-group results apply. All directions must
be measured in the **same** \(A!\) units. If \(A_i=N-pL_i\)
and a pair is tested in \(A_i!\) units at exponent
\(F_i=J(pL_i-1)+r\), multiply its final digit by the unit part
of \(A_i!/A!\bmod p\), meaning reduce after removing all
\(p\)-factors. This follows from
\(J(A_i)-J(A)=F-F_i\). Multiplication preserves each separate
direction count, but may permute signs between groups.

Each group has many coincident lower labels counted with
multiplicity. Indeed \(n_i\ge(t_i+r)/5\), \(L_i\le100t_i/99\)
and \(J(pL_i-1)\le pL_i/(p-1)\), so
\[
  248n_i-F_i\log_2 p >
  \left(\frac{248}{5}-\frac{801}{100}
              \frac{257}{256}\frac{100}{99}\right)(t_i+r)
      >41.47(t_i+r).
\]
Here \(\log_2 p<8.01\) follows from \(257^{100}<2^{801}\).
Some lower class therefore contains more than
\(2^{41.47(t_i+r)}\) masks. The coefficient before rounding
is \(41.47748\ldots\), over 287 times the corresponding
\(248/30-(801/100)(257/256)(100/99)\) from division by 29.
Multiplicity alone proves no direction.

In each layer divide the 248 sites into six parts, each with
at least 41 sites. Combine corresponding parts across the
layers of each group. This gives \(g=138\) disjoint parts.
For **every** such partition, failure forces ten parts with
at most one direction each and, possibly on different parts,
ten with the common two-direction obstruction. Each part still
has excess greater than \(0.077(t_i+r)\) bits since \(41/5\)
replaces \(248/5\). A sufficient way to rule out failure is
to find two disjoint nonzero switches per part in any 129
parts. The disjointness is needed only for that particular
test. Two distinct directions in each of those parts suffice
even if their switches intersect within the part.

If the obstruction is excluded at every step, the local
covers give arbitrary anchored precision by prefix induction
over positive multiples of \(p\). At the first boundary the
nine offsets work while keeping \(1!\). Later covers fit
after index 1 since \(U_j<p^j\) for \(j\ge2\), and the
ordinary later layers also start after 1. The
[compactness argument](ERDOS_404_FACTORIAL_SUMS.md#uniform-lifting-obligation)
then applies. An estimate only beyond depth 16 requires
the intervening all-divisible covers with compatible caps.
The required estimate on the actual groups is open.

### Limits of inverse concentration

The elementary rigidity above concerns concentration **conditional**
on equality of coarse labels. For actual factorial weights the
unconditional discrepancy in the usual inverse Littlewood–Offord
test is exponentially small, including under the failure
hypothesis. Take two independent fair masks on a whole group
or one of its six parts. Their difference has independent
coordinates of law \(0,\pm1\) with probabilities
\(1/2,1/4,1/4\). Keep just one site in each unmarked layer
of the group and condition on all the other coordinates.
The \(n_i\) retained sites have different valuations, each
below \(F_i-1\) in local units. Two different retained
words differ at the least changed valuation by a unit times
one of \(\pm1,\pm2\). They give distinct sums even modulo
\(p^{F_i-1}\). Thus every atom at either precision is at most
\(2^{-n_i}\), as is its absolute discrepancy from uniformity.
There are at most \(248n_i\) sites. This rules out the
polynomial lower hypothesis of
[Koenig, Nguyen and Pan, Theorem 1.6](https://people.math.osu.edu/nguyen.1261/cikk/ILO-arXiv.pdf#page=3)
as \(n_i\) grows, even for these lazy Bernoulli differences.
Conditioning on a shared label generally destroys independence
of the mask coordinates.

One can also see exactly where the extra information must
enter. In local units put \(s=248n_i\) and
\(h=1+\lceil\log_p(2s)\rceil\). Replace each of the \(s\)
weights by its least nonnegative representative modulo
\(p^{F_i-h}\). The sum of **all** representatives is below
\(p^{F_i-1}\), so every coarse equality holds at full
precision. These models preserve the factorial recurrence
modulo \(p^{F_i-h}\) on consecutive sites and have the same
multiplicity budget. For large \(r\) they also preserve the
valuations of every site. Indeed a site \(N-d\) in the group
has valuation \(F_i-r-J(d-1)\) in local units and
\(d>U_{r-1}\). Here \(h=O(\log U_r)\) whereas
\(J(d-1)\ge U_{r-1}/p\). Consequently even the unit parts
agree for at least \(r\) digits eventually. This is a
counterexample to reasoning from these truncated data alone.
It does not respect the full factorial recurrence.

## What the actual depth-sixteen switches can do

**Proposition (All fine differences survive one deletion at depth sixteen but the catalogue switches intersect).**
Put \(N=p^{16}u>0\), \(p=257\). Use only layers
\([N-3p,N-2p)\) and \([N-2p,N-p)\), avoiding the nine
anchor offsets in each and using only the first 240
nonanchor sites in the second. In units of \((N-3p)!\)
the first 3,312 masks of a fixed 4,064-mask catalogue
have the following properties, uniformly in \(u\).

* Each value is divisible by \(p^{16}\). Above every
  label \(p^{16}x\bmod p^{17}\) there are at least two
  lifts modulo \(p^{18}\). The total support has size
  at least 3,189.
* For every nonzero \(\delta\bmod p\) there are two
  masks whose difference is \(p^{17}\delta\bmod p^{18}\).
  Even after any one site is excluded, such a switch
  exists on the remaining sites by cancelling the common
  sites of the two masks. Their new common coarse label
  can change.
* At a fixed parameter, every two such switches from
  this list have intersecting symmetric differences.
  Each changes at least 187 sites. In particular these
  switches cannot be taken as independent binary choices
  on disjoint sites.

For a list \(L\) let \(c_L(h,k,x)\) count its distinct fine
digits at label \(p^{16}x\bmod p^{17}\) for \(u=h+pk\bmod p^2\).
The best fibre sizes obey the following exact bounds.

| List | \(\min_{h,k}\max_x c_L(h,k,x)\) | \(\min_h\max_x\min_k c_L(h,k,x)\) |
|---|---:|---:|
| First 3,312 | 19 | 17 |
| All 4,064 | 24 | 24 |

Thus the original list meets the 13-digit test and can fail
the 24-digit test despite giving every direction. With 752
more masks one may choose the label knowing only \(u\bmod p\)
and get at least 24 digits for every remaining parameter digit.
The intersection and deletion checks above refer to the first
3,312 masks.

The [physical input](erdos404_depth16_core_directions.txt)
has two hexadecimal integers per line, one per layer,
with bit zero at the layer start. The masks were selected
from the [depth-sixteen early and middle joins](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md#a-complete-high-fibre-from-three-disjoint-reservoirs)
by matching their sum modulo \(p^{16}\) to zero. The
[checker](verify_erdos404_depth16_core_directions.cpp)
uses only the two literal masks on each line. It recomputes
the constant modulo \(p^{18}\) and derivative modulo \(p^2\)
by multiplying by \(X-3p+j\) from site to site. Since
\(2\cdot16\ge18\), the actual value divided by \(p^{16}\)
is exactly \(a+ub\bmod p^2\), with \(a\) the divided
constant and \(b\) the derivative.

Write \(u=h+pk\bmod p^2\). For each \(h\) group the
masks by \(a+hb\bmod p\). The checker counts distinct next
digits in each row for both list sizes, taking extrema in the
indicated orders over all \(p^2\) parameters. Restrict now to
the first 3,312 masks. Each pair in a group has
fine difference \(z+ks\) where \(z\) is the difference
of the next digits and \(s\) the difference of the
slopes modulo \(p\). Discard identically zero differences.
The checker tests physical intersection for every pair
of remaining switches at each \(h\), even before testing
\(k\). For every \(h,k\) it counts distinct values and
the pairs for each nonzero sign. The minimum pair count
per sign is 99. In every case the intersection of **all**
changed sets for that sign is empty, which proves the
one-deletion claim. Reversing the pair chooses the sign.
The support and individual row minima are exactly 3,189
and two. The parameter check includes \(h=k=0\).

A further consequence is that at least three signs
survive any two site exclusions. Partition the first 3,312
masks by their two bits on the excluded sites. Some
part contains at least \(\lceil3189/4\rceil\) distinct
values. Among its \(p\) possible coarse labels some
label has at least four distinct fine digits. Their
differences give at least seven residues including zero
by Cauchy–Davenport. Again common sites cancel.

This is a test at the actual top digit. Embedding into
the six-layer window multiplies the differences by
\(p^3\) times a unit, giving every nonzero increment
at \(p^{20}\bmod p^{21}\). Both layers lie inside the
depth-fifteen cover. The computation does not supply a
single group of the fresh allocation above or a second
independent copy of this menu. The label yielding 24 digits may vary. The overlap
conclusion applies only to pairs in the first 3,312 masks.

Replay with GCC 13.3.0 on Linux.

~~~sh
src=research/factorial
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  "$src/verify_erdos404_depth16_core_directions.cpp" -o .scratch/d16-directions
OMP_NUM_THREADS=5 .scratch/d16-directions < "$src/erdos404_depth16_core_directions.txt"
~~~

## Paying the lower labels after choosing the rows

Keep the independent groups and reserved coarse cover of the
[23-group argument](#independent-switches-before-the-previous-cover).
Call a collection of nonempty digit sets \(A_b=T_i(b)\) a menu.
We may discard masks and whole rows. Only the sites used by
different groups and by the reserved cover must be disjoint.
On a menu choose a row at random and a probability law \(\nu_b\)
on its digits. Define
\[
 S(t)=\mathbb E_b|\widehat\nu_b(t)|^2,\qquad
 K=\sum_{t\ne0}S(t)^2,\qquad
 \widehat\nu_b(t)=\sum_z\nu_b(z)e^{2\pi itz/p}.
\]
Translating digits separately in each row leaves \(K\) unchanged.
A unit multiplier common to the menu permutes its frequencies.

**Proposition (Four independent row choices before the coarse payment).**
Four groups suffice if \(\prod_{i=1}^4 K_i<1\). With independent
row choices the probability of drawing a tuple covering the
final digit is at least \(1-(\prod_i K_i)^{1/4}\).

Indeed Cauchy–Schwarz followed by Hölder gives
\[
 \mathbb E\sum_{t\ne0}\prod_i|\widehat\nu_{i,b_i}(t)|
 \le\sum_{t\ne0}\prod_i S_i(t)^{1/2}
 \le\prod_i K_i^{1/4}.
\]
Markov's inequality bounds the probability that the absolute
sum reaches one. Below one, Fourier inversion gives positive
convolution on every digit for that fixed tuple. Subtract the
chosen lower labels from the prescribed target and use the
coarse cover **once**. This witness and the carries translate
a full digit set. We never condition the draws on a target.

For uniform measures on distinct digits put \(n_b=|A_b|\).
Assign row mass \(w_b n_b^2/D\) with nonnegative integer
multipliers \(w_b\) and \(D=\sum_b w_b n_b^2>0\). Then
\[
 C(z)=\sum_b w_b\,\#\{(x,y)\in A_b^2:x-y=z\},\qquad
 K=p\frac{\sum_z C(z)^2}{D^2}-1 .
\]
Indeed \(S=\widehat C/D\), so this is Parseval with the zero
frequency subtracted. Repeating a row in the histogram changes
only its probability. Each realization still uses a single mask.

## Three menus by excluding simultaneous translates

For a menu \(\mathcal A\) put
\[
 L(\mathcal A)=\min_{(t_b)}\left|\bigcup_b(A_b+t_b)\right|.
\]
This measures how small one set could be while containing
some translate of every row. It is unchanged by row translations,
a common nonzero multiplier or reflection.

**Proposition (A pair sumset and a lower bound for a union of translates).**
If two groups have rows whose sumset has size at least \(s\)
and a third has \(L>p-s\), some tuple of three rows covers
every digit. Two groups admit such a pair with size at least
\[
             \left\lceil\frac{p}{1+\sqrt{K_1K_2}}\right\rceil .
\]

For the first assertion fix the two rows and let \(H\) be
the complement of their sumset. If each third row \(A_b\)
leaves some digit \(x_b\) missing in the threefold sum, then
\(x_b-A_b\subseteq H\) for every \(b\). This contradicts
\(|H|<L\). For the second assertion draw the first two rows
independently. By Parseval the expected collision probability
of their convolution equals
\[
 \frac{1+\sum_{t\ne0}S_1(t)S_2(t)}p
       \le\frac{1+\sqrt{K_1K_2}}p .
\]
Some pair does at least this well. Its support is at least
the reciprocal of its collision probability by Cauchy–Schwarz.
As before, pay the lower labels after choosing the tuple.

Here is an integer certificate for \(L\) using only a subfamily
of rows. Write \(T=\sum_i |A_i|\) for that family. For \(i<j\)
put
\[
 c_{ij}(d)=\#\{(x,y)\in A_i\times A_j:x-y=d\},\quad
 m_{ij}=\max_d c_{ij}(d),\quad e_{ij}=m_{ij}-c_{ij}.
\]
The actual overlap is \(c_{ij}(t_j-t_i)\). These displacements
add around a triangle. Thus for each \(i<j<k\) the total loss
in overlap from the three separate maxima is at least
\[
 d_{ijk}=\min\left(5,\min_{a,b}
  (e_{ij}(a)+e_{jk}(b)+e_{ik}(a+b))\right).
\]
The cap five permits ignoring any displacement already losing
five. For any collection of **edge-disjoint** triangles let
\(R\) be the sum of their \(d_{ijk}\). Vertices can be reused.
The multiplicity \(f(x)\) of the translated rows satisfies
\[
 \sum_x f(x)^2\le E=T+2\sum_{i<j}m_{ij}-2R .
\]
For \(v=\lfloor E/T\rfloor\ge1\), sum
\((f-v)(f-v-1)\ge0\) over the occupied points. This proves
\[
 L\ \ge\ \left\lceil\frac{(2v+1)T-E}{v(v+1)}\right\rceil .
\]
All these bounds apply to every choice of translations,
even when the shifts of different rows are unrelated.

## Cost replay and the three-menu certificate

**Proposition (Any three independently scaled enlarged depth-sixteen menus suffice as digit sets).**
Take three menus from the 4,064-mask list with arbitrary,
possibly different, parameters \(u\bmod257^2\). Allow any
nonzero multiplier per menu and any translation per row.
Some choice of three rows sums to \(\mathbb F_{257}\).
With two such menus the analogous fixed-tuple assertion
already fails at \(u_1=u_2=0\) with both multipliers one.
This is a statement about digit sets. A lift using it would
require three compatible physical realizations as well as a
coarse cover.

The [same checker](verify_erdos404_depth16_core_directions.cpp)
recomputes the affine data from the literal masks. Write
\(u=h+pk\) as above. The table gives minima of the counts
and maxima of the costs over the 66,049 parameters. Costs are
rounded **upward** to multiples of \(10^{-6}\) with a 128-bit
scaled numerator. A single row with fewer than 16 digits is
ineligible in the single-row tests.

| Statistic | First 3,312 | All 4,064 |
|---|---:|---:|
| Number of rows with at least 17 digits | 19 | 74 |
| Largest unsigned direction count in a row | 97 | 114 |
| Best single row | 1.190952 | 0.796283 |
| Parameters with rounded best single cost at least one | 907 | 0 |
| Single row selected at \(h\) before \(k\) | 1.600125 | 0.979927 |
| Mixture of all rows of size at least 17 | 0.754433 | 0.642174 |
| Best cutoff among all sizes at least 16 | 0.725812 | 0.489027 |

The early row choice takes \(\max_h\min_x\max_k K_{h,k,x}\).
It allows the digits in the row to depend on \(k\). The two
mixtures take \(w_b=1\) on retained rows. Choosing the cutoff
after \(h,k\) is legal. Failure of an upper bound is inconclusive.

For the three-menu assertion sort the enlarged rows by decreasing
size, breaking ties by increasing low digit. Start with an empty
histogram. At each of 60 steps add the histogram of one of
the first 32 rows minimizing the resulting rounded cost,
allowing repeats and breaking ties by the displayed order.
Use the best nonempty prefix. The worst cost is **0.472487**.
Thus even for the four-group test three such costs allow a
fourth cost of \(9.48\), since \(472487^3\cdot948<100\cdot10^{18}\).

The following three checks together avoid a search over triples
of parameters.

1. For every menu the bound on \(L\) is at least 77. Test the
   prefixes of lengths 12 through 28. For each prefix greedily take
   edge-disjoint triangles in decreasing order of \(d_{ijk}\),
   breaking ties by increasing \((k,j,i)\). Use the largest
   certified lower bound. Its minimum over parameters is 77.
2. Call a menu ordinary for this test if its rounded greedy cost
   is strictly below \(77/180\). Two ordinary menus have a pair
   of rows summing to more than 180 digits by the collision bound.
3. Exactly 560 parameters are left. For each unordered pair
   with repetition and each of 256 relative unit multipliers,
   test the largest row of the second against up to the first
   four rows of the first, stopping at size 181. The first
   menu has the smaller parameter, and reversing the pair
   inverts the multiplier. All \(40{,}212{,}480\) tests succeed
   with eight failed row attempts in total. The minimum accepted
   size is 181.

Every triple has either two ordinary or two exceptional menus.
In both cases the corresponding pair leaves at most 76 holes,
so the third menu suffices. For the two-menu limitation the
maximum over all \(257^2\) row pairs at the stated parameters
is 251. This does not preclude changing rows with the target.

The replay command above runs all tests in this section and
the fresh-site tests below. The SHA-256 of the physical input
is `5551f37b92c5ebdc8d5d1e3a8f9f76879b6029bb383736b6e31f926c393dbcef`.
The first 3,312 lines including their line endings hash to
`49bb4b0f674484dfae11bac4ed97387828bc68b1007cdb5bd5da9ed6a0026f5c`.

## A stronger restriction on the 138 parts

**Proposition (Capacitated direction obstruction with the empty parts counted separately).**
At a failed lift in any indicated subdivision into 138 parts,
let \(z\) be the number with \(D_i=\varnothing\).
At least one of the following holds.

* \(z\ge10\).
* At least 53 parts have all directions in one common sign class.
* At least \(105-z\) parts have all directions in two common
  sign classes, when \(z\le9\).

Empty parts count in the last two alternatives. In particular
the third threshold is always at least 96 when needed.

First, giving each sign 43 slots makes a matching of 129
parts sufficient. Put the chosen increments in consecutive
equal-sign blocks and deal cyclically into 43 triples. No
sign repeats in a triple. Each triple contributes at least
six to the Cauchy–Davenport increase by Balandraud's bound.
If the maximum matching has size at most 128, the alternating
paths from all unmatched parts give a family \(I\) with
\(|I|-43|\bigcup_{i\in I}D_i|\ge10\). All neighbouring slots
are matched and the corresponding matched parts are reached.
The union has size at most two, giving thresholds 10, 53, 96.
For 152 parts the same proof gives 24, 67, 110.

For the sharper last threshold, suppose \(z\le9\) and match
all \(n=138-z\) active parts with capacity \(c=52-z\) per
sign. A successful matching deals cyclically into \(c\)
blocks of size two or three since \(2c\le n\le3c\).
The \(n-2c\) triples and \(3c-n\) pairs give an increase of
at least \(6(n-2c)+3(3c-n)=258\) up to saturation.
Thus Hall gives a deficient family of active parts with
\(m\ge1\) neighbouring signs and at least \(cm+1\) members.
Here \(m\le2\) since \(n\le3c\). Adding back the \(z\)
empty parts gives the asserted 53 or \(105-z\).
This reasoning holds for every legal physical partition.

## Four consecutive batches on fresh sites

**Proposition (A fresh-site replay at depth sixteen and its precision limit).**
Merge the 23 groups in consecutive batches of 5, 6, 6 and 6.
This union preserves disjointness and the reserved-cover proof
at every depth. At depth sixteen take \(N=p^{16}u>0\).
The following tests hold for **every** \(u\), including those
divisible by \(p\). They use the actual unmarked sites.

The first test places the two-layer words of the enlarged
catalogue at every adjacent pair of unmarked layers within
one batch, keeping the offset in each layer. The menu includes
each placement as an alternative and the empty mask once.
There are no two distinct words in this menu sharing a coarse
label, even when comparing different placements in the same
batch. All four costs at the required final digit are 256.

| Batch | Closest reverse layer | Local full precision there | Placements | Nonempty words | Maximum extra valuation |
|---|---:|---:|---:|---:|---:|
| 1 | 16 | 31 | 66 | 268,158 | 3 |
| 2 | 83 | 98 | 279 | 1,133,577 | 3 |
| 3 | 366 | 382 | 1,066 | 4,331,158 | 3 |
| 4 | 1,445 | 1,465 | 4,070 | 16,536,410 | 4 |

Indeed the last ordinal is 5,521 and the last physical layer
is 5,563. The only marked layers are \(jp+1,jp+2\) for
positive \(j\) in range. For a placement starting at reverse
layer \(l\), remove the valuation
\(e_l=J(W-1)-J(pl-1)\) of its first site in \(A!\) units.
The local full precision is \(F-e_l=J(pl-1)+16\).
Keep the unit multiplier from \(A!\) to that layer. Every
intervening factor \(N-d\) has valuation at most two, so its
unit after stripping agrees with that at zero modulo \(p^{12}\).
The checker advances the start unit one layer at a time,
stripping the powers of \(p\) from the last factor. Within
a two-layer word it uses the unstripped factors modulo \(p^{12}\).
For each nonempty word it obtains a nonzero residue of extra
valuation \(v\le4\). It sorts by \(e_l+v\) and the next
seven unit digits. Equality modulo \(p^{F-1}\) would imply
equal keys, since \(e_l+12\le F-1\). There are zero repeated
keys among the 22,269,303 nonempty words compared within batches.

This also excludes products of such menus at fixed starts
separated by at least eleven layers. At the earliest differing
start the pair has difference valuation strictly below
\(e_l+11\), whereas subsequent terms have valuation at least
\(e_l+11\). Closer combinations and other masks remain possible.

The second test generates masks directly on the first 44
nonanchor sites of the closest layer of each batch. In that
layer's own factorial units, enumerate **all** masks with
value zero modulo \(p^4\) by joining two lists of \(2^{22}\)
words. For a local precision \(j\) evaluate their digits in
rows modulo \(p^{j-1}\). The columns \(m_j\) give the largest
row size. The sixth-digit cost pools all nonempty rows with
\(w_b=1\). The first twelve digits are independent of \(u\)
by the same specialization.

| Layer | Guarded masks | \(m_5\) | \(m_6\) | \(K_6\) rounded up | \(m_7\) | \(m_8\) | \(m_9\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 16 | 4,019 | 257 | 26 | 0.878440 | 3 | 2 | 1 |
| 83 | 4,000 | 257 | 27 | 0.892922 | 2 | 2 | 1 |
| 366 | 4,107 | 257 | 27 | 0.838141 | 4 | 1 | 1 |
| 1,445 | 4,002 | 257 | 26 | 0.878149 | 3 | 1 | 1 |

Every list is injective modulo \(p^8\). Thus at the actual
coarse cutoffs all its rows are singletons and even optimizing
over all row and digit laws gives \(K=256\) for each batch.
The four sixth digits are at different absolute valuations.
Their costs cannot be combined as a common final-digit test.
Neither experiment bounds the unrestricted supports on the
four batches. A uniform construction at the actual cutoff
remains open.

## A local estimate on matched final digits

Fix one earlier cut \(B'\) and normalize there. Put
\(D=J(N-1)-J(B')\), \(q=p^{D+r-1}\), \(G=\mathbb Z/(pq)\).
Write a bar for reduction modulo \(q\). A carry \(x\in G\)
requests predecessor label \(b-\bar x\) at coarse target \(b\).
For a fixed law \(\eta\) on legal carries, let \(T_x(b)\) be the
set of attainable final digits of the **combined** sum at \(b\).
The predecessor choices may depend on the carry and target.
Keep the same prefix masks throughout this section. In particular
the lower target paid before \(B'\) stays fixed.

**Lemma (A short list of translates tests matched witnesses one erasure at a time).**
Let \(w_i\in G\) be weights after the prefix. For each \(i\)
suppose that after excluding site \(i\) there is still a legal
predecessor witness at every label for each carry. Adding site
\(i\) to such a witness must be legal. The witness used for a
different \(i\) can be different. Suppose a signed word of
length \(K\) in the \(w_i\) sums to a nonzero element of \(qG\).
There is a list of \(K\) coarse shifts \(t_j\), including zero,
independent of the target and carry, such that at **every** \(b\)
\[
 \sum_{j=0}^{K-1}\eta\{x:|T_x(b+t_j)|\ge2\}\ \ge\ 1 .
\]
If \(\mu_b\) is obtained by keeping \(\eta\) and choosing uniformly
among the distinct attainable digits for each carry, then
\[
 \frac1K\sum_{j=0}^{K-1}\sum_z\mu_{b+t_j}(z)^2
 \ \le\ 1-\frac1{2K}.
\]
Thus some translate has at least \(1/K\) of the actual carry
mass with two choices, even if \(\eta\) was concentrated on
one carry.

Use the successive coarse partial sums of the word up to but
excluding its last endpoint. For fixed \(x\), suppose every
vertex on this closed walk has a unique combined lift. For a
positive step \(w_i\), take a predecessor match at the starting
vertex avoiding \(i\), then add \(i\). For a negative step do
this in reverse starting at the other vertex. The unique lifts
must differ by the signed step. Telescoping contradicts the
nonzero total. This proves the first inequality by integration.
Convexity bounds the squared norm of the mixture by the mean
of \(1/|T_x|\), proving the second. Repeated steps are allowed
in the proof. A physical mask on any edge uses its extra site
at most once.

This differs from counting extra lifts over a whole reserve
coset. The same test list works starting **anywhere**, for
arbitrary carry weights, and does not require the predecessor
to survive simultaneous deletion of the list.

## Polynomial length at arbitrary excess valuation

**Proposition (A polynomial matched test at every divisible boundary under single-site availability).**
Use the polynomial widths above at \(p=257,\ r\ge17\).
In reverse distance \(d=N-1-n\) let
\[
 L=p(r+12),\qquad
 I=\{0\le d<L:\ d\bmod p^2\ge8p\}.
\]
In each whole layer of \(I\) allow up to 112 sites to be
absent. Suppose each remaining site separately satisfies the
preceding edge hypothesis. Then at every \(p^r\)-divisible
boundary one may take
\[
 K\le L^{2282}.
\]
If \(s=v_p(N)-r\) is below the last valuation specified
below, one may take \(K\le p^8 L^2\). These are bounds on
the size of the test list. They do not bound the numerical
sizes of its shifts.

The band is inside the predecessor. At \(r=17\) its width is
less than \(p^6\), and each subsequent minimum width grows by
at least \(p^2\). Write \(w_d=(N-1-d)!/B'!\). Then
\[
 v_p(w_d)=D-J(d),\qquad d w_d+w_{d-1}=Nw_d .
\]
These identities use \(0<d<p^r\) and hold at higher valuations
as well. The excluded layers are the last eight before each
multiple of \(p^2\). This fixed exclusion makes the erasure
hypothesis explicit even inside wider reservations.

Let \(d_0>\cdots>d_m\) be the surviving indices and
\(\lambda=J(d_0)\). If \(s<\lambda\), take the first eligible
layer in increasing distance with \(J(d)>s\). The valuation is
constant in the layer. At least 145 sites survive, so some
adjacent \(d-1,d\) survive. Use the word
\[
             p^{J(d)-1-s}(d w_d+w_{d-1}).
\]
Its valuation is \(D+r-1\). The first eligible layer has
valuation eight. Between successive eligible layers at most
nine multiples of \(p\) are crossed, of which at most one is
a multiple of \(p^2\). Hence \(J(d)-1-s\le8+\lfloor\log_p L\rfloor\)
and the length is at most \(p^8L^2\).

If \(s\ge\lambda\), divide by \(w_{d_0}\) as an integer
factor. At precision \(p^{r+\lambda}\) the resulting weights
are exactly the signed integers
\[
 (-1)^{d_0-d_j} a_j,\qquad a_j=d_0!/d_j!.
\]
Here \(a_0=1\). Each gap is at most \(8p+2\cdot112+1=2281\),
so each radix \(a_{j+1}/a_j\le L^{2281}\). Also
\(d_0\ge L-1-8p-112,\ d_m\le8p+112\). Thus
\(d_0-d_m\ge p(r-4)-225>r+L/(p-1)\ge r+\lambda\).
Every factor in \(a_m\) exceeds \(p\).
Expand \(p^{r+\lambda-1}<a_m\) by successive remainders in
these radices and insert the specialization signs. The length
is at most \(mL^{2281}\), and restoring \(w_{d_0}\) gives
valuation exactly \(D+r-1\). This case includes arbitrarily
large excess, where the direct two-term recurrence can give
zero.

One sufficient induction hypothesis for this estimate is
predecessor coverage at the chosen width after any 112
erasures per layer outside the last eight layers before
**every** multiple of \(p^2\), with at most 111 erasures
already inherited there. The additional site is charged only
for its edge. This version permits an erasure inside a long
interior reservation away from its frozen end. It is stronger
than forbidding all charges inside reservations. The polynomial
estimate is conditional on edge availability, and leaves
open both its propagation with the full deletion budget and
coverage at the prescribed unshifted target.

## What is forced at depth seventeen

**Corollary (A local two-choice estimate for the actual depth-seventeen requests).**
For the [protected seed and its prefix masks](ERDOS_404_DEPTH16_UNIFORM.md#the-inherited-deletion-seed-and-the-next-step)
take \(r=17\). The list bounds below hold unconditionally for
the stated at least \(2^{8253}\) distinct requests under the
seed exclusions, or \(2^{27581}\) with no deletions.
Write \(s=v_p(N)-17\).

| Excess | Upper bound on \(K\) |
|---|---:|
| \(0\) | \(259\) |
| \(1\le s\le7\) | \(2313p^{7-s}\) |
| \(s\ge8\) | \(18\cdot2312^{15}\) |
| \(s\ge8\), no deletions | \(18\cdot2074\) |

Indeed the depth-sixteen certificate uses only the first
240 nonanchors and the nine anchors in layer two. The last
anchor offset is 234, so all eight sites at offsets 249
through 256, or \(d=p,\ldots,p+7\), are spare. When \(s=0\),
\(258w_{258}+w_{257}=Nw_{258}\) has valuation \(D+16\).
Thus for uniform carry weights some translate among
\(b+j\bar w_{258}\), \(0\le j\le258\), gives at least
\(\lceil 2^{8253}/259\rceil\) carries with a second lift.

For positive excess use layer nine, \(8p\le d<9p\).
It is an ordinary step of the seed outside every deeper
reservation. One more deletion is legal since \(113\le209\).
In fact the general band above at \(r=17\) stops before the
first interior multiple of \(p^2\) in reverse order. For
\(s\le7\) use the adjacent pair there in layer nine with
\(J(d)=8\). For \(s\ge8\) use 19 survivors with consecutive
gaps at most 15. Otherwise splitting at gaps exceeding 15
gives at least nine runs of at most 18 sites, costing at least
\(8\cdot15>112\) deletions. The 18 radices are at most
\(2312^{15}\), and their product is at least \(2056^{18}>p^{24}\),
the required power. Without deletions take \(2056\) through
\(2074\). These arguments use actual predecessor masks on
either side of every edge, with the original prefix held fixed.

## Why the spare packet alone cannot settle a prescribed target

**Proposition (Eight exact factorial shifts admit cancelling coarse sections).**
At \(r\ge17\) keep the actual weights at \(d=p,\ldots,p+7\)
and allow all 256 of their subset sums. Suppose the carries
are distinct modulo \(p^{D-1}\), as in the depth-seventeen
construction. Fix any target \(b_*\) modulo \(q\). There is
a single abstract predecessor section, one lift per label,
such that even with **all** these shifts and carries the
matched final digit is unique at \(b_*\). Throughout its
coset modulo \(p^{D-1}\) at most two final digits occur
per label. At least \(15\%\) of the labels in that coset
have only one, increasing to at least
\(1-8\cdot264^7/p^r\) when \(p^{r+1}\mid N\).

The section is unrestricted and need not be made of
factorial masks. This tests exactly what follows from coarse
surjectivity, carry separation and the full recurrence on
the spare packet. In particular the two-choice conclusion
on translates cannot be converted to all digits at a fixed
target from just this information.

Divide the subgroup \(p^{D-1}G\) by \(p^{D-1}\), so it has
order \(p^{r+1}\) and its coarse quotient has order \(p^r\).
Write \(g_j=w_{p+j}/p^{D-1}\) for its eight units. We show
there is a unit dilation \(\alpha\) such that the dilated
weights have signed representatives \(a_j\) satisfying
\[
             R=\sum_{j=0}^7 |a_j|<0.85p^r .
\]
When \(p^{r+1}\mid N\) set \(\alpha g_7=1\) and use the exact
recurrence
\[
       g_{j-1}+(p+j)g_j=N g_j .
\]
Then \(|a_j|\le264^{7-j}\), giving the stronger bound.

Otherwise let \(u=N/p^r\) and prescribe
\(\alpha u g_0=14\bmod p\). The centered values
\(t_j=\alpha u g_j\bmod p\) for \(j=1,\ldots,7\) are
\[
          -14,\ 7,\ -88,\ 22,\ 47,\ 35,\ -5 ,
\]
by \(t_j=-t_{j-1}/j\bmod p\). Solve the real equations
\(c_0=0,\ c_{j-1}+(p+j)c_j=t_j\). Summing absolute
bounds gives \(\sum |c_j|\le218/257\). Take \(a_7\)
nearest to \(p^r c_7\) in the prescribed residue class
\(\alpha g_7\bmod p\). This fixes the unit
\(\alpha=a_7/g_7\bmod p^{r+1}\). Put
\(a_{j-1}=p^r t_j-(p+j)a_j\) backwards. These are the
required representatives, with
\[
 \sum |a_j|/p^r\le218/257+4p\cdot264^7/p^r<0.85 .
\]
All inequalities here are rational.

In the dilated coordinates the subset sums are contained
in an integer interval \([l,l+R]\) with both endpoints
attained. Fix any lift \(y_*\) of \(b_*\). For carry \(x\)
take the section on the coset of \(b_*-\bar x\) to be
\(y_*-x\) plus the inverse image under the subgroup
coordinates and dilation of the interval
\[
             [-l-R,\ -l-R+p^r-1].
\]
This covers that coarse coset once. Different carries
specify disjoint cosets, so these choices are compatible
and the section elsewhere can be arbitrary. Adding back
the carry and allowing every spare shift gives in each case
exactly the same interval relative to \(y_*\),
\([-R,p^r-1]\), because the two endpoint translates
already overlap. It contains only one lift of zero and
exactly \(R\) coarse labels with two lifts. In the actual
depth-seventeen family the separation precision \(g-d\)
of the seed is below \(D-1\), so no two carry prescriptions
conflict. A proof of pointwise diversity must constrain the
other predecessor sites or connect those different cosets.

## Comparing actual matches at two boundaries

Here targets and final digits use the normalization at the
**start** \(A=N-W\) of the whole window. Write
\(F=J(W-1)+r\). For \(b\bmod p^{F-1}\), let \(Z_N(b)\)
be the distinct final digits of legal matches, allowing the
prefix carry and its completing mask to vary. A full sum is
\(b+p^{F-1}z\bmod p^F\) with the canonical representative of
\(b\). We keep the same excluded offsets as the boundary moves.

**Lemma (Prescribing a derivative digit while paying an ordinary prefix layer).**
At \(p=257\) suppose the next layer starts at \(n\equiv0\bmod p\)
and ends at \(n+p\) of valuation \(a>0\). Put
\[
 R(X)=\prod_{j=1}^p(X+j),\quad
 H=R'(n)/R(n),\quad
 Y(X)=\sum_{j\in I}\prod_{i=1}^j(X+i),\quad I\subset[0,p-1].
\]
For \(a=1\), retain any 125 sites in this layer. For \(2\le a\le4\)
retain the sites of the one-layer eight-digit certificate.
Given any prescribed value and first derivative \(B,C\)
in these local units, one can choose \(I\) on the retained sites
so that the remaining value and derivative after this layer
are integral in the next units. In formulas,
\[
 B_+=(B-Y(n))/R(n),\qquad
 C_+=(C-Y'(n)-H(B-Y(n)))/R(n)
               \quad\text{belong to }\mathbb Z_p .
\]
Other contributions already fixed in the layer may first be
subtracted from \(B,C\).

Indeed \(H=1/(n+p)+u\) with \(u\in\mathbb Z_p\).
For \(l=H^{-1}\) one has \(v_p(l)=a\) and
\(n-l\equiv-p\bmod p^{2a}\). The single congruence
\[
             Y(-p)\equiv B-l C\pmod{p^{2a}}
\]
gives both conditions. Taylor expansion identifies the left
side with \(Y(n)-lY'(n)\). Reduction modulo \(p^a\)
first gives the value condition, and division of the difference
by \(l\) gives the derivative condition.
For \(a=1\) use the
[arbitrary 125-site theorem](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#any-125-sites-in-an-ordinary-layer-cover-two-digits-at-257)
at positive start \(p^2-p\). For larger \(a\) use the
[eight-digit theorem](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes)
at boundary \(p^8\). Both give precisely the needed negative
specialization. This argument uses a scalar cover in twice
the local jump precision.

For a polynomial mask sum normalized at the original start,
let \(V\) be the factor from that start to the layer, of valuation
\(e\). If the actual remaining value after the layer agrees with
\(B_+\) modulo \(p^a\), then the derivative of the local completion
\(Y+R\,(\text{tail})\) is \(C\bmod p^a\).
Indeed \(R'\) is a unit and the derivative of the tail is
integral. More generally, if the full value matches its target
modulo \(p^k\), the local value error before the layer is divisible
by \(p^{k-e}\). In original units the derivative contains
\(V'\) times this error. The bound
\(k-e\ge e+a\) suffices to ignore it modulo \(p^{e+a}\), and
\(k-e\ge2a\) suffices for the tail comparison. In particular
one can run the integral updates successively through ordinary
layers, specifying the derivative to the total depth traversed,
provided the full value is ultimately matched with this margin.

**Theorem (A depth-seventeen product bound over 128 boundary digits).**
Fix \(p=257,\ r=17,\ p^r\mid N_0\) and the inherited exclusions
of the protected seed. Select the good width \(W=p^6+c p^2\)
at \(N_0\) as in that seed. For
\[
              N_h=N_0+p^{F-128}h,\qquad 0\le h<p^{128},
\]
at every fixed coarse target \(b\bmod p^{F-1}\) and all
distinct \(h,h'\) one has
\[
       Z_{N_{h'}}(b)-Z_{N_h}(b)=\mathbb F_p,
       \qquad |Z_{N_h}(b)|\,|Z_{N_{h'}}(b)|\ge257 .
\]
In particular at most **one** parameter has at most 16 digits.
If a parameter has a singleton, every other parameter has all
257 digits at that same target. In that case the other parameters
admit a matched law with collision \(1/257\) on distinct carries.

The first 128 layers are ordinary and unprotected. In each,
after 112 deletions keep 125 sites for the lemma and take
20 more as arbitrary free bits. Set \(t=127-v_p(h'-h)\).
At \(N_h\), prescribe the full value \(b\) and derivative
\(p^t\beta\) for any \(\beta\in\mathbb F_p\). Run the updates
for these 128 layers starting at \(B=b,\ C=p^t\beta\), with
an arbitrary free word fixed beforehand. The resulting prefix
pays \(b\bmod p^{128}\). The rest of the prefix to \(N_h-p^6\)
can pay all intervening digits by the same seed argument.
In particular its first deeper endpoint is at least
\(p^2-128p>6p\) from this cut. The earlier depth-sixteen
cover now pays through \(p^{F-1}\). With that precision the
derivative is \(p^t\beta\bmod p^{128}\) by the lemma. Equivalently,
after the 128 updates the derivative error is a multiple of
\(p^{128}\) plus the derivative of the whole prefix multiplier
times a value error divisible by \(p^{F-1-128}\).

The same offsets give a legal mask at \(N_{h'}\). Their
normalized sum is an integer polynomial \(P(N)\), so
\[
 P(N_{h'})-P(N_h)
 \equiv p^{F-1}\frac{h'-h}{p^{127-t}}\,\beta\pmod{p^F}.
\]
Here \(2(F-128)\ge F\). The coarse target stays fixed and the
coefficient of \(\beta\) in the final digit is a unit. This
proves the difference-set claim with **paired actual witnesses**.

For each \(\beta\) the \(2^{2560}\) free words give distinct
coarse carry requests at the cut after 128 layers. Indeed
the seed's resultant separation modulo \(p^g\) on the first
\(m_*\) sites persists since \(g\le F-128\). Distinct free
words change the physical mask there. Distinct prescriptions
for \(\beta\) also require distinct prefix masks, since an
identical prefix fixes the derivative modulo \(p^{128}\)
once the full coarse target is fixed. Each request therefore
has a legal match at both boundaries. In the singleton case
take equal mass on the \(p\) prescriptions and equal mass on
their free words. The carried digits at the other boundary
are uniform. This last statement uses the cut after 128
layers and allows the rest of the prefix to respond to the
request.

## Growing boundary comparisons across skipped layers

**Proposition (Packing the small matched supports along translated targets).**
Use the polynomial widths, a fixed candidate \(W\) and a safe
prefix cut \(E\) as above, with the same permitted exclusions
in relative coordinates. Assume the earlier all-divisible
covers needed for the suffix at the boundaries being compared.
Write \(T=J(E)-J(A)\), and let \(\mathcal E\) consist of
the **starting valuations** \(e=J(n)-J(A)\) of the unprotected
whole ordinary layers \([n,n+p)\subset[A,E)\). Then
\[
           |\mathcal E|>0.938m_r/p,\qquad
           \mathcal E\subset[0,T-1].
\]
Write \(N_h=N_0+p^{F-T}h,\ 0\le h<p^T\). For each coarse
label \(b\) there is a slope \(d_b\bmod p^T\), depending
only on \(b\bmod p^{2T}\), such that for
\[
 b_h=b+p^{F-T}h d_b\bmod p^{F-1}
\]
the following hold.

* For every pair with \(e=T-1-v_p(h'-h)\in\mathcal E\),
  \(Z_{N_{h'}}(b_{h'})-Z_{N_h}(b_h)=\mathbb F_p\).
* At most \(p^{T-|\mathcal E|}\) parameters have
  \(|Z_{N_h}(b_h)|\le16\). For each \(h\) the map
  \(b\mapsto b_h\) is a permutation. Consequently the
  proportion of boundary and target pairs with at most
  16 digits is at most \(p^{-|\mathcal E|}\), with the
  same bound when the target modulo \(p^{2T}\) is fixed.

The size bound on \(\mathcal E\) is the safe-cut count.
Here \(3T\le F\) and \(F-T\ge r\). Indeed \(T\le
J(B')-J(A)\le4P_r/(p-1)+3s_r+6\), whereas
\(F-r\ge\lfloor(U_{r-1}-1)/p\rfloor\) and
\(U_{r-1}\ge4p(s_r+2)P_r^2\).
Thus the target translations preserve \(b\bmod p^{2T}\),
giving the permutation assertion. Positions of interior
reservations are unchanged.

For each \(b\bmod p^{2T}\) fix a reference match at \(N_0\)
for its least nonnegative representative, using the earlier
cover after the prefix. Let \(d_b\) be the derivative of
its normalized polynomial at \(N_0\) modulo \(p^T\).
For a tested pair retain its mask strictly before the active
layer of valuation \(e\). At \(N_h\) write the desired full
value as \(b_h\). Subtract the retained prefix and divide by
the multiplier \(V\) at this layer to get the local value
\(B\). This differs from the reference local tail value by
a multiple of \(p^{2T-e}\), since both the input parameter
and the prescribed value agree through \(2T\) digits.
The original derivative of a completion is
\[
           P_{\rm before}'+V' B+V\,(\text{local derivative})
                        \pmod{p^{e+1}} .
\]
The possible error in \(B\) from a full coarse match vanishes
here. The first two terms agree with their reference terms
modulo \(p^{e+1}\). In particular the derivative modulo
\(p^e\) is already \(d_b\).

Choose the local derivative modulo \(p\) to make the displayed
quantity \(d_b+p^e\beta\bmod p^{e+1}\). This is possible
because \(V/p^e\) is a unit. The ordinary-layer lemma uses
only 125 of at least 145 sites. It pays the layer value and
forces this derivative for every subsequent full match.
Such a match exists. No protected window ending later can
cross the active layer, so pay the remaining prefix up to
the selected old start by the same interior induction and
then apply the predecessor cover. These choices do not use
the retained sites again.

Transport the entire mask by offsets to \(N_{h'}\).
After subtracting the target translation the fine difference
is \(\beta(h'-h)/p^{T-1-e}\bmod p\), up to a constant
from the chosen coarse representatives. The quadratic term
vanishes since \(2(F-T)\ge F\). Varying \(\beta\) proves
the first assertion. For the second, fix the base-\(p\) digits
of \(h\) outside positions \(T-1-e\) for \(e\in\mathcal E\),
numbered from zero. Any two distinct words in this class
are a tested pair. Two sets of size at most 16 have at most
256 differences, so each class contains at most one such
parameter. This proves the claimed bound.

At depth seventeen the contiguous first 128 layers permit
zero slope for every target. At growing depths the reference
slope absorbs the gaps and the tested positions need not be
consecutive. Neither result controls a prescribed individual
boundary. Even a full difference set between every two
parameters permits holes. For example all the digit sets
could equal \(\mathbb F_p\setminus\{0\}\) under the difference
test alone. The matched collision threshold or direct
attainment of the required digit is still open.

## Counting parameters with even one missing digit

The construction used for the difference-set estimate gives
more than pairs. At each tested digit it gives one entire
line of forced outputs for each slope, valid on **all**
deeper continuations. Counting with these lines gives an
estimate for complete supports.

**Lemma (Missing digits on a tree with one line of each slope).**
Let \(p=257\). Attach a set of attainable digits to every
leaf of a regular \(p\)-ary tree. At each node of an active
level, for every \(\beta\in\mathbb F_p^\times\) suppose
there is an \(a_\beta\) such that **every** leaf in child
\(i\in\mathbb F_p\) attains \(a_\beta+i\beta\).
The intercepts may depend on the node. No condition is
placed on the other levels. If there are \(L\) active levels,
then
\[
 \Pr(\text{a uniform leaf misses at least one digit})
 \ \le\ V(p)(256/257)^L,\qquad V(p)<1.243 .
\]
For a single prescribed digit the factor \(V(p)\) can be
replaced by one.

For each node let \(U\) be the **union** of missing digits
over its leaves, \(n=|U|\), and let \(U_i\subseteq U\)
be the child unions. At an active node take one line for
each nonzero slope. For \(z\in U\) let \(I_z\) consist of
the child indices at which at least one selected line takes
the value \(z\). Then \(z\notin U_i\) for \(i\in I_z\).
This already proves the single-digit bound, since \(I_z\)
is nonempty. For \(n\ge2\) we claim
\[
 \sum_i(n-|U_i|)\ \ge\ \sum_{z\in U}|I_z|\ \ge\
 D(n):=\max\{16n,\ 256n^2/(n+255)\}.
\]
Indeed for distinct \(z,w\) the differences of their child
indices on the same line run through \((z-w)/\beta\) for
all \(\beta\ne0\). Thus \(|I_z||I_w|\ge256\).
Summing \(|I_z|+|I_w|\ge32\) gives the first bound.
For the other let \(c_{i,z}\) count the selected lines
through \((i,z)\). Summing over \(i\) and \(z\in U\)
gives first moment \(256n\) and second moment at most
\(256n+256\cdot255\), since distinct slopes intersect
only once. Cauchy–Schwarz gives the second bound.

Put \(D(1)=1,\ V(0)=0,\ V(1)=1\) and
\[
             V(n)=V(n-1)D(n)/(D(n)-1)\qquad(2\le n\le p).
\]
Its successive increments are \(V(n)/D(n)\) and decrease,
since \(D(n+1)\ge D(n)+1\). For the rational branch of
the maximum this last inequality follows by subtraction
for \(n\ge1\). Thus for \(n>0\)
\[
 \sum_i[V(n)-V(|U_i|)]
      \ge \frac{V(n)}{D(n)}\sum_i(n-|U_i|)\ge V(n).
\]
At inactive nodes the potential cannot increase.
Iterate on a uniform path and use \(V(n)\ge1\) for
nonempty leaf defects. The rational constants, including
the ones below, can be checked directly.

~~~python
from fractions import Fraction as R
V = R(1)
for n in range(2, 258):
    D = max(R(16*n), R(256*n*n, n+255))
    V *= D/(D-1)
assert V < R(1243, 1000)
for L, upper in [(56, 1000), (128, 755), (256, 459)]:
    assert V*R(256, 257)**L < R(upper, 1000)
~~~

The exponential factor is sharp for this line information.
On the active levels fix one special child per node. A
leaf attains every digit except zero if it never takes a
special child, and all digits otherwise. At each active
node take the lines through output zero at the special
child. Even slope zero can be included by using a constant
nonzero digit. A prescribed path can remain exceptional
at every level.

**Theorem (Complete matched supports on boundary subtrees).**
Under the hypotheses of the growing boundary comparison,
fix \(b\) and the reference slope \(d_b\). For the targets
\(b_h\), the proportion of parameters missing **any**
final digit is at most
\[
          V(257)(256/257)^{|\mathcal E|}.
\]
The same conclusion holds conditionally after fixing
arbitrary parameter digits, counting only the remaining
active positions in the exponent. In particular any 56
free active positions suffice to give a parameter with
all 257 digits. With all active positions free the bound
is \(\exp(-\Omega_p(m_r))\). It is uniform in the initial
boundary, including all higher valuations, subject to the
earlier covers.

Use as origin for the final digit the **unreduced** integer
\(b+p^{F-T}h d_b\). This only translates the digit set
at a leaf. Expose parameter digits from least to most
significant. At a node about to expose position \(j\) with
\(e=T-1-j\in\mathcal E\), choose the continuation \(h_0\)
with zero at \(j\) and any permitted later digits. Use
the construction above there with derivative
\(d_b+p^e\beta\bmod p^{e+1}\) and one actual matching
witness. At every continuation \(h=h_0+p^j i\bmod p^{j+1}\)
of this node the **same physical offsets** are legal.
Subtracting the two unreduced origins, the normalized
output difference modulo \(p^F\) is
\[
   p^{F-T}(h-h_0)(P'(N_{h_0})-d_b)
               \equiv p^{F-1} i\beta\pmod{p^F}.
\]
The omitted Taylor terms vanish as before. This proves
the line hypothesis, including its quantifier over the
later digits. Fixed positions may simply be contracted.
The lemma now applies. The selected mask can change
between different lines, since every representation uses
only one of them.

**Corollary (Complete final digits at depth seventeen in every short boundary block).**
At \(r=17\) in either seed extension \(W=p^6+c p^2\),
\(c=1,2\), use the same inherited exclusions. Let
\(N_0\) be any positive multiple of \(p^{17}\).
For **each** coarse target \(b\bmod p^{F-1}\), more than
\(54.1\%\) of
\[
             N_0+p^{F-256}h,\qquad 0\le h<p^{256},
\]
have all 257 digits over \(b\). Fixing any positions and
keeping 128 free gives more than \(24.5\%\). Keeping just
56 free still guarantees at least one complete parameter.
The target stays fixed. The successful parameter can depend
on the target.

In fact the first 256 layers all have outgoing depth one,
since the start is divisible by \(p^2\). The layer lemma
works even if some of these layers are in a protected
window, since only 125 sites are needed and the charged
sites miss the protected windows. Use these layers once,
with value \(b\) and any derivative modulo \(p^{256}\).
The next layer by itself pays the jump at \(A+p^2\),
of depth six if \(c=1\) and two if \(c=2\). It is protected
and the uniform one-layer result covers those depths.
For \(c=2\) there is one more block of \(p\) layers,
with ordinary steps followed by a single protected
depth-six layer. This reaches the old start, where the
depth-sixteen seed finishes the coarse match. Thus no
ordinary site used in the derivative calculation is
needed again. Now take \(T=256,\ d_b=0\) in the line
argument. The bounds follow from the rational comparison.
No resultant separation is needed for this corollary.

This gives a local estimate for holes even if a failed
target has 256 digits. The tree example shows why the
line argument alone cannot exclude a specified exceptional
path. It makes no claim that such a path is realized by
factorial witnesses. Excluding that possibility at the
actual boundary, or guaranteeing the required digit
there by another argument, remains necessary.

## Keeping many actual carries for every digit

**Corollary (A uniform matched digit law with dispersed carries on the successful subtrees).**
Choose the width with the polynomial resultant separation
at \(N_0\). In the growing boundary comparison let
\(u=|\mathcal E|\). Choose \(1\le a<u\), set \(s=97a\)
and use the cut \(E\). Except on a proportion at most
\[
             V(257)(256/257)^{u-a}
\]
of the parameters, **each** final digit at the translated
target is available from at least \(\lceil 2^s/257\rceil\)
distinct coarse carry requests. In particular taking
\(a=\lfloor u/2\rfloor\) gives exponentially many choices
per digit with an exponentially small exceptional fraction
under the earlier cover assumptions.

At depth seventeen use instead the cut after 128 layers,
\(s=2560\), and the fixed target in the 256-position
corollary. Keep all 256 positions active. On more than
\(54.1\%\) of the parameters each digit has at least
\(\lceil 2^{2560}/257\rceil\) distinct requests. With
no deletions one may use \(s=128\cdot132\).

In both cases the law on compatible carry and witness
pairs may be chosen so that the final-digit law \(\mu_b\)
in the corresponding target coordinates and the carry
law \(\eta\) satisfy
\[
 \sum_z\mu_b(z)^2=1/257,\qquad
 \max_x\eta(x)\le 2^{-\lfloor s/4\rfloor}.
\]
It also satisfies the prefix moment estimate below. These
are selectable laws at the successful parameters. They do
not impose a given marginal on all the original carries.

**Many witnesses on each line.**
In the growing construction use the first \(u-a\) eligible
layers in forward order for the line argument. For every
slope at a tested node use the same reference prefix and
active layer as before. In each of the last \(a\) eligible
layers freely choose 97 bits, leaving at least 48 sites
for ordinary payment by the
[209-deletion theorem](ERDOS_404_PROJECTED_TERMINAL_ROWS.md).
These layers avoid every protected window, so prescribing
all these bits permits the same subsequent completion,
with the correction masks chosen in response to the bits.
The derivative through the tested position is unchanged.
At depth seventeen use the 20 free bits in each of the
first 128 layers, or 132 without deletions. The layer update
works for every assignment, even when the tested position
comes later than the cut.

Thus each slope gives \(2^s\) matches at the node's base
continuation. Keep a most common intercept. At least
\(\lceil2^s/257\rceil\) words give the same entire line.
Their prefix masks are distinct on the free sites, inside
the first \(m_r\) positions. At every descendant these
prefixes pay the same low target through the chosen cut.
Their differences are nonzero modulo \(p^g\) by resultant
separation, which persists since \(F-T\ge g\) for the
parameter block in question (use \(T=256\) for the
depth-seventeen block). Hence they give different coarse
requests. Apply the tree lemma to the digits with such
a whole bank of requests. This proves the claimed proportions
and retains a bank indexed by distinct free words for each
digit on a successful leaf.

**A law with prefix moments.**
Each retained bank realizes all assignments on some
\(d=\lfloor s/4\rfloor\) of its free coordinates. Indeed
the number of coordinate sets on which a binary family
realizes all assignments is at least the family size.
To see this inductively, split at the last coordinate.
Sets realized by the union of the two sections work
without that coordinate, and those realized by the
intersection also work with it. The two family sizes
sum to the original size. The empty and zero-dimensional
cases start the induction. Now
\[
  \sum_{j\le s/4}\binom{s}{j}
       \le 3^{s/4}(4/3)^s <2^s/257
             \qquad(s\ge97),
\]
where the last comparison follows from \((27/16)^{97}>257^4\).
Take one match per assignment. Choose the digit uniformly,
then the assignment uniformly in its bank. Different banks
can use different coordinates. The conditional atom bound
in each bank passes to the mixture.

Let \(T_0\) be the valuation cost to the carry cut,
equal to \(T\) in the growing case and 128 at depth
seventeen. The carry group has order \(p^{F-T_0}\).
For every frequency class \(v\equiv v_0\bmod p^j\),
\(0\le j\le F-g\), and every \(1\le k\le H_0\)
in the polynomial signed box,
\[
 \mathbb E_{v\equiv v_0\bmod p^j}
              |\widehat\eta(v)|^{2k}
      \le \left(\binom{2k}{k}/4^k\right)^d.
\]
Within a bank, orthogonality requires the two \(k\)-fold
physical prefix counts to agree in value modulo \(p^{F-j}\)
after restoring the normalization. The common target
cancels. By the signed-box choice of width they must agree
coordinate by coordinate. Equality on the selected \(d\)
independent coordinates alone gives the displayed probability.
Convexity passes the bound to the mixture. No representation
uses two alternatives on the same sites. What is still
missing is such a law, or just a witness for the required
digit, on a specified exceptional path.

## A prescribed boundary and the full free cube

Throughout the rest of this note fix **one** positive \(N\)
divisible by \(p^r\), \(p=257,\ r\ge17\), and one coarse
target \(b\). No other boundary parameter will be used.
Use the [polynomial width and signed-box comparison](#polynomial-widths-with-carries-in-the-old-start-coset)
at this \(N\). At depth seventeen use the
[protected seed](ERDOS_404_DEPTH16_UNIFORM.md#the-inherited-deletion-seed-and-the-next-step).
At larger depths assume the earlier all-divisible covers with
the specified inherited exclusions. Put
\[
  A=N-W,\qquad F=J(W-1)+r,\qquad q=p^{F-1},\qquad
  G=\mathbb Z/(pq),\qquad w_j=(A+j)!/A!.
\]
For a signed mask \(v\) write \([v]=\sum_j v_j w_j\) in
\(G\), keeping the original offsets even for later masks.

Use the safe cut \(E\) within the first \(m=m_r\) positions.
At depth seventeen take \(E=A+128p\). Put \(T=J(E)-J(A)\).
There are \(L\) unprotected whole ordinary layers before \(E\).
Use \(L=128\) at depth seventeen. In general \(pL>0.938m\).
In each layer choose 145 available sites, 97 for free bits and
48 for correction. The latter cover one digit by the
[209-deletion theorem](ERDOS_404_PROJECTED_TERMINAL_ROWS.md).
There are
\[
                    n=97L\ge0.34m\ge11000
\]
free bits. The entire cube \(\{0,1\}^n\) can be used.

For each word \(x\) let \(U(x)\) be its free mask. Pay
\(b\bmod p^T\) using only other sites before \(E\), in
increasing order. Write \(A(x)\) for these corrections and
\(P(x)=U(x)+A(x)\). Within each unprotected layer use a fixed
table of one 48-site mask per required residue, including
the empty mask if chosen for zero. The table can depend on
all earlier choices, but its dependence on the current free
bits is only through the needed residue. For precision, first
partition the prefix backwards into the earlier covers at
deep endpoints and the intervening ordinary layers. Choose
the physical windows before paying any digits. No deep
window can use an unprotected layer. Apply these covers
forwards. Thus no earlier correction depends on later free
bits. Subtracting the earlier sum and dividing by the next
multiplier retains all carries.

Let \(Y(x)\) be **any** legal mask on \([E,N)\) completing
the coarse target. This includes payment from \(E\) to the
old start and then one predecessor witness. Existence for
each \(x\) follows from safety of \(E\), the interior covers
and the earlier same-endpoint cover. We have
\[
       [P(x)]+[Y(x)]=b+qz(x),\qquad z(x)\in\mathbb F_p .
\]
Keep the canonical lift of \(b\) throughout. Let
\(\mu_b\) be the law of \(z(x)\) for a uniform word, and
\(C_b=\sum_z\mu_b(z)^2\). Write \(g,H_0\) for the signed-box
precision and coefficient allowance. In particular
\(g\le F-1,\ H_0\ge4\). The actual requests at \(E\)
are distinct. All subsequent obstructions must hold for
**every** such choice of tables and completions if one
prescribed digit is missing.

### Energy without extracting a smaller cube

**Proposition (Sharp cube energy for arbitrary banks of matched predecessors).**
For any nonempty \(B\subseteq\{0,1\}^n\) take the uniform
law \(\lambda_B\) on the actual suffix values \([Y(x)]\),
\(x\in B\). Put \(\alpha_k=\log_2\binom{2k}{k}\). For
\(1\le k\le H_0\) and every \(0\le j\le F-g\),
\[
 \mathbb E_{v\equiv v_0\bmod p^j}
               |\widehat\lambda_B(v)|^{2k}
          \ \le\ |B|^{\alpha_k-2k}.
\]
The same bound holds for the prefix law. In particular a
missing digit forces a class of at least \(2^{n-8}\)
prefixes at one common full value. On this class the
bound is at most \((\binom{2k}{k}/4^k)^{n-8}\), and the
two transforms are conjugate up to the phase of the common
value. All \(n\) coordinates are retained.

Indeed the class average uses uniform frequencies in \(G\).
Its expansion requires the two \(k\)-fold sums of suffix
values to agree modulo \(p^{F-j}\). Hence the prefix sums
agree at least modulo \(p^{\min(F-j,F-1)}\) by the matching
equations. This forces equality of the physical prefix
counts, in particular of all free-bit counts, by signed-box
dissociation. Bound the surviving phases in absolute value.
The number of possible ordered tuples is at most
\(E_k(B)\), counting sums of \(k\) words equal as vectors
in \(\mathbb Z^n\). By [Kovač, Corollary 2, equations
(1.2)–(1.3)](https://arxiv.org/pdf/2206.01591v5#page=1),
\(E_k(B)\le |B|^{\alpha_k}\). This sharp exponent applies
to a subset of a binary cube. The preceding implication
to integer counts is essential before using it on modular
sums. Division by \(|B|^{2k}\) proves the estimate. The
class assertion follows by pigeonholing the at most 256
outputs. High moments on this class alone permit exact
cancellation of prefix phases by suffix phases.

## A four-mask test of the actual corrections

Take four free words with
\(x_1+x_2=x_3+x_4\) coordinatewise. At each bit choose
independently one of the six balanced patterns with equal
probability. For any object \(D\) evaluated on a word let
\(\Delta D=D_1+D_2-D_3-D_4\). We will need the probability
that the actual **correction masks** have specified integer
counts under \(\Delta\), without imposing any digit conditions.

**Proposition (Uniform four-mask concentration bound in a surviving layer).**
At a fixed unprotected layer condition on the past of the
four words. For any fixed integer vector \(v\), the chance
that the layer correction difference equals \(v\) is at
most \(21/40\) for any choice of the 97 free sites. They
can be selected among any 145 survivors so that the bound
is
\[
                      \rho=503/5000 .
\]
Choose a split minimizing the mass defined below.
This choice uses only the surviving offsets and works
simultaneously for all histories, all tables and all \(v\).
Consequently any prescribed correction differences on
\(\ell\) selected layers have probability at most
\(\rho^\ell\) with this allocation.

In local units the weights modulo \(p\) are
\(u_j=j!\bmod p\) for offsets \(0\le j<p\).
The four free residues satisfy one linear equation. At
one bit the first three binary entries, doubled and
centered at zero by subtracting one, are uniform on the
three pairs of opposite vectors represented by
\[
               (1,1,1),\quad (1,-1,1),\quad(1,-1,-1).
\]
These vectors are a basis over \(\mathbb F_p\).
By an invertible frequency change, the absolute Fourier
coefficients of the first three free residues are therefore
\[
 \prod_{j\in I} f_j(a,b',c),\qquad
 f_j=\frac{|\cos(2\pi a u_j/p)+\cos(2\pi b' u_j/p)
                         +\cos(2\pi c u_j/p)|}{3}
\]
for the 97 free offsets \(I\). Fourier inversion bounds
each atom by \(p^{-3}(1+R_I)\), with \(R_I\) the sum of
these products off the origin.

The four tables have images \(D_i\subseteq\{0,1\}^{48}\)
of size \(p\), since distinct required residues use distinct
masks. Each correction quadruple specifies at most one
free residue triple given the histories. The number of
quadruples with difference \(v\) is at most
\[
             \prod_{i=1}^4 E_2(D_i)^{1/4}
                       \le p^{\log_2 6}.
\]
For the first inequality extract the coefficient at \(v\)
in the product of two table sums and two conjugate table
sums on the 48-dimensional torus, then apply Hölder.
The second is the same theorem of Kovač for \(k=2\).
Consequently the probability is at most
\((1+R_I)p^{\log_2 6-3}\), with \(p^{\log_2 6-3}<1/10\).

For each nonzero triple sort all 257 factors \(f_j\)
in decreasing order. The product of the first 97 bounds
the term for arbitrary \(I\). For selection, the expected
product on a uniformly chosen 97-subset of the surviving
145 is at most the 97th power of the mean of the largest
145 factors. Indeed the normalized elementary symmetric
mean is maximized at equal entries for fixed sum, as
averaging two entries increases their product and leaves
their sum fixed. Iterating on the largest and smallest
entries converges to the mean. Sum **before** choosing
\(I\), so one choice works for the entire Fourier bound.
These are the two off-origin upper bounds from the
[integer checker](verify_erdos404_balanced_prefix.py).

| Bound | Numerator over \(2^{58}\) | Strict upper bound |
|---|---:|---:|
| Arbitrary 97 offsets | 1,215,102,538,820,691,062 | \(17/4\) |
| Mean for selection from any 145 | 1,604,861,415,969,914 | \(56/10000\) |

Run from the root with CPython 3.

~~~sh
python3 research/factorial/verify_erdos404_balanced_prefix.py
~~~

The checker enumerates triples up to signs and permutations,
with multiplicities summing to \(257^3-1\). It encloses
cosines by monotonicity on \([0,\pi]\), the bounds
\(3.14159<\pi<3.14160\), and the alternating Taylor
polynomials through degrees 18 and 20. The omitted terms
decrease in magnitude at these orders. It rounds outwards
to multiples of \(2^{-30}\), then rounds the nonnegative
products or powers upwards at scale \(2^{58}\).
It checks the exponent comparison with
\(6^{1000}<2^{2585}\) and \(10^{1000}<257^{415}\).
Finally iterate the conditional estimate in physical
layer order. Only the table decisions must be causal.
The matched suffix may depend on the entire free word.

## One signed free change at the prescribed target

**Theorem (A missing digit forces many different compensations of the same signed change).**
Use the selected sites of the four-mask estimate. Suppose
\(b+qz_*\) is missing among all legal masks, and fix any
of the predecessor selectors above. There is one nonzero
signed free word \(h\) and one \(z\ne z_*\) for which
more than
\[
           \frac{(2^{-8}-2^{-19}-2^{-14})^2}{256\rho^L}             \tag{1}
\]
distinct suffix **values** \([Y(x)-Y(y)]\in G\) occur
on pairs with \(x-y=h,\ z(x)=z(y)=z\). They are distinct
even modulo \(p^g\). Each pair gives an exact signed
factorial relation
\[
       [U(h)]+[A(x)-A(y)]+[Y(x)-Y(y)]=0\quad\text{in }G
\]
where \(U\) is extended linearly to signed words. Both the
correction and the suffix differences must vary. In fact
there are more than \(2^{0.63n-22}\) pairs at this same
\(h,z\), with distinct first words and distinct second words.

There is also a **common** set \(B_h\subset p^T G\), of
size greater than \(2^{n/5}\), with the following restriction.
For a signed mask \(D\) let
\(\Sigma(D)=\{[D|_J]:J\text{ a subset of its sites}\}\),
where restriction keeps the signs. For every pair above,
\[
 \left(\Sigma(A(x)-A(y))+\Sigma(Y(x)-Y(y))\right)
   \cap\left(\{\pm q(z_*-z)\}-B_h\right)=\varnothing .       \tag{2}
\]
This exclusion also holds between the first word of
**any** realizing pair and the second word of **any**
other such pair. The two forbidden translates are disjoint,
and the elements of \(B_h\) have distinct coarse labels. Thus the
same forbidden set constrains even the union of all the
signed suffix subsum sets. It is not permissible to add
the suffix sets of different pairs.

At depth seventeen the seed supplies the required covers.
If a digit is missing under the stated exclusions, the
following consequences hold. There are **more than \(2^{400}\)**
distinct compensations, with **more than \(2^{2680}\)**
common coarse requests each forbidding two fine values.
The two families each have more than \(2^{7801}\)
members, and the cross-pairs give more than \(2^{11038}\)
distinct suffix differences avoiding the same translates.
Off the diagonal of this array the entire free difference
can vary outside the support of \(h\).
For an arbitrary split into 97 and 48 sites, replacing
\(\rho\) by \(21/40\) still gives more than \(2^{94}\)
compensations. At growing depths the exponents in the
selected construction are \(\Omega(m_r)\), conditional
only on the earlier covers used for matching.

**Resampling the common bits.**
Use the four balanced words from the preceding proof.
For \(h=x_1-x_3=x_4-x_2\), the coordinates are independent
with probabilities \(1/6,2/3,1/6\) for \(1,0,-1\).
Conditional on \(h\), the ordered pairs
\((x_1,x_3)\) and \((x_4,x_2)\) are independent with the
same law. In each pair the nonzero coordinates are fixed
and the two words agree on the other coordinates, where
their common bits are independent and fair. Let \((x,y)\)
have this conditional pair law. Write
\[
 a_{h,z,v}=\Pr\bigl(z(x)=z(y)=z,\ [Y(x)-Y(y)]=v\mid h\bigr).
\]
If both pairs realize the same suffix difference \(v\),
then \([\Delta Y]=0\). The free bits balance and all masks
match \(b\) coarsely, so \([\Delta A]=0\bmod q\).
This is a signed relation of height at most two inside
the first \(m\) positions. By the resultant comparison
\(\Delta A=0\) as an integer vector. Consequently
\[
       \mathbb E_h\sum_{z,v}a_{h,z,v}^2\le\rho^L.             \tag{3}
\]
Equality of the residue differences alone forced the
physical equality of the corrections. No independence
of the four selected suffix masks was assumed.

The unconditional pair \((x,y)\) has independent bit
positions and changes a bit with probability \(1/3\).
For \(f_z=1_{\{z(x)=z\}}\) use the orthonormal signs
\((-1)^{\sum_{i\in S}x_i}\) on the uniform cube.
The pair expectation of two such signs is zero unless
the index sets agree, in which case it is \(3^{-|S|}\).
Hence
\[
   \mathbb E_h\sum_{z,v} a_{h,z,v}
      =\sum_z\sum_S 3^{-|S|}|\widehat f_z(S)|^2
      \ge C_b .
\]
This is a lower bound at the prescribed \(N,b\) for the
actual matched law. Missing \(z_*\) implies \(C_b\ge1/256\).

**Retaining many common coarse requests.**
Identify a free word with its physical mask in this step.
Let \(s=|\operatorname{supp}h|\) and take
\[
                B_h=\Sigma(U(h))\cap p^T G .
\]
With probability greater than \(1-2^{-19}\) over \(h\),
\[
                  3n/10\le s\le37n/100,\qquad
                  |B_h|\ge 2^{s-20}/p^T.                  \tag{4}
\]
Indeed Markov applied to \((6/7)^s\) bounds the lower
tail by \((20/21)^n(7/6)^{3n/10}<2^{-40}\) for \(n\ge11000\).
Applying it to \((7/6)^s\) bounds the upper tail by
\((19/18)^n(6/7)^{37n/100}<2^{-40}\).
For fixed support the positive set of \(h\) is a uniform
subset. Partition its \(2^s\) possibilities by mask
value modulo \(p^T\). Fewer than or equal to \(2^{s-20}\)
possibilities are in classes smaller than \(2^{s-20}/p^T\).
Subtracting every member of the chosen class from the
positive set gives restrictions of \(U(h)\) with value
zero modulo \(p^T\). Their values are distinct modulo
\(p^g\) by signed-box dissociation. This proves (4)
without assuming a distribution in the lower quotient.
Since \(A\) is aligned modulo \(P_r\) and \(E-A<P_r\),
\(T=J(E-A)\le m/256\). Thus (4) gives
\[
      \log_2 |B_h|\ge 0.3n-20-(8.01)m/256>n/5 .
\]
At depth seventeen \(n=12416,\ s\ge3725,\ T=128\), giving
the asserted stronger numerical bound.

**Counting compensations.**
Call the event (4) good and let \(R_{h,z}\) be the number
of \(v\) with \(a_{h,z,v}>0\). Cauchy–Schwarz and (3) give
the fixed-boundary inequality
\[
         C_b < 2^{-19}
         +\left(\rho^L\,\mathbb E_h
                 1_{\rm good}\sum_z R_{h,z}\right)^{1/2}. \tag{5}
\]
Under the failure assumption at most 256 digits occur.
Discard also each cell \(h,z\) of conditional mass
\(\sum_v a_{h,z,v}\le 2^{-22}\). This costs at most
\(256\cdot 2^{-22}=2^{-14}\) in the expectation before
Cauchy–Schwarz. The remaining mass exceeds
\(2^{-8}-2^{-19}-2^{-14}\). Applying (3) on the retained
cells proves (1) on one good \(h,z\).
The conditional pair law has \(2^{n-s}\) equally likely
possibilities, so this cell contains more than
\(2^{n-s-22}\) pairs. At fixed \(h,z\)
the differences of two realizations have no free component.
If their suffix values agree modulo \(p^g\), subtracting
the two exact relations forces equality of the physical
correction differences by the same signed-box argument.
The full suffix values then agree. This proves the claimed
separation. The numerical comparisons are in the same
integer checker.

**The forbidden signed subsums.**
For any realizing pair take the two complete binary masks
\(M_x,M_y\). Both have full value \(b+qz\). Swapping the
bits on any subset of sites between them gives two legal
masks with changes \(\pm[(M_x-M_y)|_J]\). The excluded
sites stay empty. The free, correction and suffix supports
are disjoint, so the subset can be chosen independently
on those three parts. Neither change may reach the missing
digit. Restricting the free contribution to \(B_h\) gives
(2). All first words agree on the support of \(h\), as
do all second words. Thus for any cross-pair we can swap
only on this support in the free part and still use every
member of \(B_h\). Both endpoints still have digit \(z\).
The same argument gives the full cross exclusion.
Since \(B_h\) is injective modulo \(q\) and \(p\) is odd, the two translates are disjoint. Also the uniform
law on \(B_h\) has every prefix moment from the sharp
cube bound with \(|B|=|B_h|\). Indeed these values are
a translate of the negatives of the binary masks in
the positive set's class used in (4), and one applies
signed-box separation directly to these free masks.

**How many different suffix values occur across the array?**
Write \(K\) for the number of realizing pairs in the cell.
Each side gives \(K\) distinct suffix values even modulo
\(p^g\), since all prefixes are separated there.
The number of coincidences of ordered cross-differences
modulo \(p^g\) is at most \(K^{\log_2 6}\). Indeed each
side has this upper bound on its own additive energy by
the integer-count argument of the sharp cube proposition,
and the mixed count is at most the geometric mean by
Cauchy–Schwarz on the two difference histograms.
A second Cauchy–Schwarz on the \(K^2\) cross-pairs gives
at least \(K^{4-\log_2 6}\) distinct differences.
For \(n=12416\), \(n-s\ge7823\), so \(K>2^{7801}\)
and \(7801(4-\log_2 6)>11038\). For every one of these physical
suffix differences, (2) applies to every signed restriction.

**Limit of the argument.**
Even complete coverage implies \(C_b\ge1/257\). Thus
much of the multiplicity forced by (5) is intrinsic to
matching. The two simultaneous exclusions (2) use the
missing digit essentially. To get a contradiction it
would suffice to show that, for every good \(h\) and
every nonzero \(\delta\), at most (1) distinct signed
suffix values can occur in the displayed exact relation
while avoiding both translates \(\{\pm q\delta\}-B_h\).
The upper bound in (5) by itself loses too much
to certify \(C_b<1/256\) for the selected allocation.
Indeed the same checker gives the stronger layer constant
\(\rho'=0.10056\) for that choice. Put \(e=2^{-19}\)
and \(R=\mathbb E_h1_{\rm good}\sum_z R_{h,z}\).
With no missing-digit hypothesis, (5) with \(\rho'\)
forces \(R>(1/257-e)^2/(\rho')^L\).
Thus the right side with the rounded \(\rho\) is above
\[
           e+(\rho/\rho')^{L/2}(1/257-e)>1/256
                       \quad(L\ge128).
\]
This numerical loss is checked by rational arithmetic.
It says nothing adverse about the true digit law.
A contradiction from the simultaneous exclusions is still
open. Counting signed relations as independent switches
would reuse sites across different alternatives.

## Disjoint copies from one pooled correction error

There is a way to add changes across different witnesses while
using each factorial site at most once. Build a positive mask and
a second, disjoint binary mask paying its negative on ordinary
digits. Record only the **total unpaid error** of all the pairs.
Two tuples with the same total give opposite copies of the
difference of their positive sums. The individual errors can
differ. The word “negative” below describes a requested residue.
Every physical mask is binary.

**Theorem (Eight disjoint pairs with one common error at a prescribed boundary).**
Use the all-divisible covers through [sixteen](ERDOS_404_DEPTH16_UNIFORM.md).
For this construction use separate width caps in sites given by
\[
 U_j=pj\ (1\le j\le15),\quad U_{16}=8p,\quad
 U_r=p^2\,192^{r-17}\quad(r\ge17),\qquad p=257.
\]
At a fixed \(r\ge17\) assume the all-divisible local covers
at earlier depths within these caps at aligned starts. No
inherited deletions are needed on this separate schedule. Fix any
\(N>0\) divisible by \(p^r\) and any coarse target \(b\).
Choose the aligned width \(W\le U_r\) below and write
\[
 A=N-W,\quad D=J(W-1),\quad F=D+r,\quad
 q=p^{F-1},\quad G=\mathbb Z/p^F\mathbb Z.
\]
Use \(A!\) units throughout. There are eight disjoint pairs
of binary mask maps \(P_i(x_i),Q_i(x_i)\), with **all sixteen**
site pools disjoint, and a separate reserve covering modulo \(q\).
We use the same letters for mask values in \(G\). Put
\[
 P(x)=\sum_iP_i(x_i),\quad Q(x)=\sum_i Q_i(x_i),\quad
 T(x)=P(x)+Q(x).
\]
Each input alphabet has \(p^m\) words, with \(P_i\) injective
even modulo \(q\). If the range of \(T\) has size \(R\), then

* at depth seventeen, \(m=232,\ R\le p^{24}\), so some
  **single** error class contains at least \(p^{1832}\) tuples,
* at every \(r\ge18\), \(m>0.964D\) and \(R<p^{0.025D}\).

The counts are for input tuples. They do not measure the number
of distinct sums in a fibre.

For every occurring error \(\tau\), use one reserve mask of
value \(H_\tau\) paying \(b-\tau\bmod q\), and define \(z_\tau\)
by \(H_\tau+\tau=b+qz_\tau\). Then for **every** \(x,y\)
with \(T(y)=\tau\) there is the physical identity
\[
 H_\tau+P(x)+Q(y)=b+qz_\tau+P(x)-P(y).                    \tag{6}
\]
It does not require \(T(x)=\tau\). If also \(T(x)=\tau\),
both signs of the difference work with the same reserve.
In particular, writing \(B=\{P(x)\}\), \(B_\tau=\{P(y):T(y)=\tau\}\),
a missing \(z_*\) forces, simultaneously for every such \(\tau\),
\[
 q(z_*-z_\tau)\notin B-B_\tau,\qquad
 \pm q(z_*-z_\tau)\notin B_\tau-B_\tau.                  \tag{7}
\]
For \(x,y\) in the same class these last two values are also
forbidden for **every signed restriction** of the difference
of their two diagonal masks. Indeed both diagonal masks give
\(b+qz_\tau\), so exchange the bits on the chosen sites.
In particular one can switch the positive components of any
subset of the eight pairs independently. This is a joint
restriction on actual witnesses. No product of eight
independent error-class losses is needed.

### Placement and digit counts

Initially use the entire cap \(U_r\), with temporary start
\(A_0=N-U_r\). Number layers of \(p\) sites from the left.
Set aside the last \(U_{r-1}\) sites and mark all layers
in any interior interval \([Y-U_j,Y)\) with
\(A_0<Y<N\) and \(j=v_p(Y)\ge2\). Use only unmarked layers
outside the set-aside tail. Since \(U_r<p^r\), every interior
\(Y=N-d\) has \(j=v_p(d)<r\) including when \(v_p(N)>r\).
Let \(u=U_r/p\). Counting possible reverse distances divisible
by \(p^j\), the marked fraction is at most
\[
 \sum_{j\ge2} U_j/p^j
 \le (2p-1)/(p-1)^2+8/p^{15}+p^{-15}/(1-192/p)<0.008 .
\]
Start at the first unmarked layer outside the tail. No marked
interval ending strictly inside the resulting window crosses
this start. In each usable layer keep the nine ordinary anchors
for the reserve. Leave all other layers to the reserve, including
the full tail. The reserve covers modulo \(q\) by induction along
the \(p\)-grid. At an ordinary step pay one digit with the nine
anchors or an intact layer. At a deeper interior step use the
earlier aligned window ending there, recomputing the prefix
only up to its start. At \(N\) use the preceding all-divisible
depth \(r-1\) in the tail. These are disjoint concatenations
in a given representation. No second terminal cover or erasure
hypothesis occurs.

Let \(I\) be the starting valuations \(J(n)-J(A)\) of the
usable layers \([n,n+p)\). Each advances one digit. Put
\(L=|I|,\ E=F-L,\ I_*=\{e\in I:e+r\in I\},\ m=|I_*|\).
All positions \(0,\ldots,F-1\) outside \(I\) are called skipped.
Since \(I\subseteq[0,D-1]\) and translation by \(r\) is
injective, \(m\ge L-E\). At depth seventeen no interior
endpoint has depth two or more, and
\[
 W=p^2,\quad D=256,\quad F=273,\quad I=[0,248],\quad
 E=24,\quad I_*=[0,231].
\]
At larger depths \(u\ge192p\) and
\(D\ge L>(1-0.008-1/192)u,\ D\le257u/256\).
Here \(D\ge L\) follows by counting the increments from
\(J(A)\) to \(J(N-1)\). Hence
\[
 E/D \le \frac{1/256+0.008+1/192+18/(192p)}
                    {1-0.008-1/192}<0.018,\qquad
 m\ge D-2E>0.964D .
\]
The term \(r/u\) decreases after eighteen.

### Paying an integer recurrence with binary masks

In a usable layer use the 24 disjoint ten-site lists of the
[checker](verify_erdos404_recurrence_copies.py), grouped in
eight triples. They avoid the nine reserve sites. In each
triple the first list consists of offsets \(j\ge1\) whose
**predecessor** residues \((j-1)!\) have all subset sums
modulo \(p\). For the two other lists the same holds for
\(j!\). Indeed the layer starts at a multiple of \(p\).
The predecessor indices are inputs to arithmetic only.
They need not be free physical sites.

In either ordinary correction list any request \(v\in G\)
can be paid with error \(\epsilon(v)\) having digits only at
skipped positions. Process the \(F\) digits upwards. At an
active position use one mask to match the current digit of
the residual in the layer's units. At a skipped position record
that digit in the error. In both cases subtract the chosen
contribution before continuing. This gives
\(C(v)=v-\epsilon(v)\) in \(G\). The error is a bookkeeping
integer and is never spent as a mask.

For one triple choose a raw letter at each \(e\in I_*\),
one of the \(p\) predecessor residues with a fixed realizing
subset in the first list. Write \(X\) for the corresponding
sum of predecessor weights and \(V\) for the **physical** sum
one site later. For a selected physical index \(n\), put
\(d=N-n,\ w_d=(n-1)!/A!\), so
\[
 n!/A!+d w_d=Nw_d.
\]
Take \(c=0\) at exact depth and \(c=1\) at higher valuations,
so \(a=N+c p^r\) always has valuation \(r\). The first
correction request is the integer
\[
 \sum_{\text{selected }n}(d+c p^r) w_d=aX-V.
\]
Using the two correction lists in order gives
\[
 P_i=V+C_1(aX-V)=aX-\epsilon_1,\qquad
 Q_i=C_2(-P_i)=-P_i-\epsilon_2,\qquad T_i=-\epsilon_2 .
                                                               \tag{8}
\]
Thus the only cost in the **total** is the second error.
The large coefficients have not been treated as physical
multiplicities. At overdivisible boundaries dropping the
\(c p^r\) term would lose the asserted valuation.

The first differing raw letter at \(e\) makes the difference
of the two \(X\)'s have valuation exactly \(e\). Hence the
difference of the two \(aX\)'s has valuation \(e+r\in I\).
Two first errors either coincide or first differ at a skipped
digit. They cannot cancel this leading difference. This
proves injectivity of \(P_i\) even modulo \(q\). In particular
one can vary the raw words after fixing the boundary without
assuming any equidistribution of their higher digits.

Each total \(T=-\sum_i\epsilon_{2,i}\) has at most
\((8(p-1)+1)^E\) possibilities, by counting uncarried digit
sums. Since \(8<p^{3/8}\), this is below \(p^{0.025D}\)
for \(r\ge18\). At seventeen all skipped digits form the
terminal interval, so \(T\in p^{249}G\), giving the better
\(R\le p^{24}\). There are \(p^{8\cdot232}\) tuples.
Pigeonholing, then substituting \(Q(y)=T(y)-P(y)\), proves
the theorem.

If the actual recurrence multiple itself is needed, also
group the inputs by the sum of their first errors. At depth
seventeen some joint class has at least \(p^{1808}\)
tuples. On it the disjoint signed changes are exactly
\[
 P(x)-P(y)=a\sum_i(X_i(x_i)-X_i(y_i))=Q(y)-Q(x).
\]
Without fixing the first error sum, the first equality need
not hold. The smaller conditioning in (6) retains the second
equality on each total-error class.


## The spectrum of the matched pairs

**Proposition (A missing digit forces simultaneous ordinary and error-dependent frequencies).**
Use the preceding theorem with independent uniform raw words.
Take \(\mathcal K\le G\) containing all \(T_i\), of order \(K\).
Use \(p^{249}G\) at seventeen and allow \(G\) itself in general.
Write \(\chi_h(v)=\exp(2\pi i h v/p^F)\). For
\(\psi\in\widehat{\mathcal K}\) set
\[
 f_i(h,\psi)=\mathbb E[\chi_h(P_i)\psi(T_i)],\qquad
 f(h,\psi)=\prod_i f_i(h,\psi),\qquad f_0(h)=f(h,1).
\]
Here \(1\) denotes the trivial character. Define
\[
 L_0=\sum_{p\mid h}|f_0(h)|^2,\quad
 A_1=\sum_{p\nmid h}|f_0(h)|^2,\quad
 A_2=\frac RK\sum_{p\nmid h,\psi}|f(h,\psi)|^2 .
\]
At a missing digit it is necessary that
\[
                         L_0^2\le A_1 A_2 .                \tag{9}
\]
In particular at depth seventeen put
\[
 M_1=\max_{p\nmid h}\prod_{i=1}^{7}|f_i(h,1)|,\qquad
 M_2=\max_{p\nmid h,\psi}\prod_{i=1}^{7}|f_i(h,\psi)|.
\]
Failure requires \(M_1M_2\ge p^{-36}\). Any seven of the
eight triples may be used. The frequencies maximizing the two
products can differ. Inside either product the frequency
must be common to all seven factors.

**Proof.**
Choose independent tuples \(x,y\) conditioned on
\(P(x)\equiv P(y)\bmod q\), an event of probability \(L_0/q\).
Use (6) at the given \(b\). The actual digit is
\[
              Z=z_{T(y)}+(P(x)-P(y))/q\bmod p .
\]
This choice uses every input tuple before matching. In
particular \(T(x)\) is free. For \(0<t<p\) expand the
function \(\exp(2\pi i t z_\tau/p)\) on \(\mathcal K\),
extended by zero off the occurring totals, in the basis
\(\overline{\psi(\tau)}\) with coefficients \(c_t(\psi)\).
Parseval gives \(\sum_\psi|c_t(\psi)|^2=R/K\).
Inserting the coarse equality indicator gives the **exact**
conditional coefficient
\[
 L_0\,\mathbb E e^{2\pi i t Z/p}=
 \sum_\psi c_t(\psi)
       \sum_{h\equiv t\bmod p} f_0(h)\overline{f(h,\psi)} . \tag{10}
\]
Indeed the \(x\)-expectation uses the trivial error character,
and the \(y\)-expectation uses the conjugate of the same full
frequency together with the error character. Thus one may
retain the cancellation inside each inner sum. In particular
the following is sufficient for collision strictly below \(1/256\):
\[
 \frac R K \sum_{t=1}^{p-1}\sum_\psi
    \left|\sum_{h\equiv t\bmod p} f_0(h)\overline{f(h,\psi)}\right|^2
               < L_0^2/256 .                              \tag{11}
\]
This follows from Cauchy–Schwarz in (10) and digit Parseval.
If even one digit is missing, inversion at that digit forces
the sum of the absolute nonprincipal digit amplitudes to be
at least one. Apply Cauchy–Schwarz first in \(\psi\) for
each \(h\) and then across all \(p\nmid h\). This proves
(9), which tests support directly.

At depth seventeen each \(P_i\) is a multiple of \(p^{17}\)
by (8). Divide the \(P_i\)'s by \(p^{17}\) and use only
frequencies modulo \(p^{256}\). This removes a common
factor \(p^{17}\) from \(L_0,A_1,A_2\) and from both sides
of (10). For every \(\psi\), injectivity gives
\[
             \sum_{h\bmod p^{256}} |f_i(h,\psi)|^2
                           =p^{256-232}=p^{24}.
\]
In the reduced sums \(L_0\ge1,\ A_1\le p^{24}M_1^2\)
and \(A_2\le R p^{24}M_2^2\), giving the stated bound.
Without reduction the same proof at larger depths requires
\(M_1M_2\ge p^{m-F}/\sqrt R\) at failure. The proof uses
no estimates on nearby boundary parameters.

**Limit of counting the words.**
Even the exact number of input tuples and the separate
projections of the two arms do not prove the missing
spectral bound. For instance in the reduced group of order
\(p^{256}\), replace each \(P_i/p^{17}\) by
\(0,\ldots,p^{232}-1\), and use its negative in the other
arm. These sections cover all low \(232\) digits, as the
actual arms do by (8), and now the total error is zero.
But \(8(p^{232}-1)<p^{255}\), so coarse matching produces
only the zero difference. This model does not assert the
factorial recurrence. The estimate still needed concerns
the actual high digits of the two ordered corrections in
(8), or their conditional supports in (7).


## A fixed-error replay with physical factorials

**Proposition (Multiplicity and support give different matched collision tests in five disjoint pairs).**
Take \(r=2,\ W=4p,\ p=257\) and separately \(N=p^2,p^3,p^5\).
For each of these boundaries, five of the pairs above and a
single reserve give a matched law of collision below \(1/256\)
for **any** \(b\). In the same finite test uniform matching
words fail this strict inequality despite full support.

Here \(F=5,\ q=p^4\). Use the first three layers for the
pairs and set aside the last layer. The nine ordinary anchors
in each layer cover modulo \(q\). Thus \(I=[0,2]\),
\(I_*=\{0\}\). Use the first five triples. Each has 257
choices and satisfies \(P_i\in p^2G,\ T_i\in p^3G\).
Retain exactly those tuples with
\[
           \sum_i P_i/p^2\equiv\sum_i T_i/p^3\equiv0
                                    \pmod{p^2}.
\]
The two sums here are in their own units. To enumerate,
index the first two inputs by this pair of residues, keeping
all their full positive sums. For each of the \(257^3\)
remaining triples look up the opposite pair. This counts
every matching five-tuple once.

For the resulting counts \(n_j\) of \(P(x)/q=j\bmod p\)
use either \(w_j=n_j\) or \(w_j=1_{n_j>0}\). In the latter
case choose a single actual tuple at each distinct value.
Draw two tuples independently with these weights. The
positive arms of one and negative arms of the other give
the signed difference in (6) since \(T=0\). The reserve
adds the same translation at any chosen \(b\). With
\(C_h=\sum_j w_jw_{j+h}\), collision is
\(\sum_h C_h^2/(\sum_j w_j)^4\).

| \(N\) | Tuples | Distinct \(j\) | Uniform tuples | Uniform distinct \(j\) |
|---|---:|---:|---:|---:|
| \(p^2\) | 241 | 155 | \(13269759/3373402561\) | \(2253999/577200625\) |
| \(p^3\) | 260 | 161 | \(17907840/4569760000\) | \(2620401/671898241\) |
| \(p^5\) | 280 | 172 | \(24059954/6146560000\) | \(3412564/875213056\) |

All three supports exceed \(257/2\), so subtracting each
from itself already gives every digit by intersection.
The last column passes by cross-multiplication. The first
collision column fails in all three cases. This is a test
of the witness weighting at fixed inputs.

Run with CPython 3.12 from the repository root.

~~~sh
python3 research/factorial/verify_erdos404_recurrence_copies.py
~~~

The checker also tests both orders of the physical exchange
at depth seventeen on deterministic words at \(N=p^{17}u\)
for \(u=1,2,p,p^{256}\). It retains the full errors and checks
that ignoring a changed first error would give the wrong
recurrence value. This part checks individual identities and
the placement, without enumerating a depth-seventeen fibre.
The all-divisible claim at seventeen is the construction and
its necessary restrictions. The support conclusion at growing
depths, starting at seventeen, remains open.

## A missing target forces cancellation on the entire predecessor support

Work at one prescribed \(N\) divisible by \(p^r\), including
\(v_p(N)>r\). Here \(p=257\). Use the width caps of the
[eight-pair construction](#placement-and-digit-counts) above.
At seventeen the only terminal input needed is the
[all-divisible depth-sixteen cover](ERDOS_404_DEPTH16_UNIFORM.md).
At greater depths assume the earlier all-divisible covers with
these caps and \(p\)-aligned starts. The construction below uses
a different split of the prefix. It never uses two copies of the
previous terminal cover.

**Proposition (A prescribed hole restricts the Fourier sum on every actual predecessor value).**
Let \(A\) be the aligned start, \(B\) the start of an actual
previous cover at \(N\), and put
\[
 d=J(B)-J(A),\quad s=J(N-1)-J(B)+r,\quad F=d+s.
\]
Use \(A!\) units and the group of order \(p^F\). Let \(T\)
be the distinct legal sums on \([B,N)\) divided by \(p^d\),
in the group of order \(p^s\). The embedding includes the
unit \(B!/(p^d A!)\). In particular \(|T|\ge p^{s-1}\).
We may take all binary masks in defining \(T\).

On \([A,B)\) take independent mask sums of laws
\(\lambda,\kappa,\nu\) on mutually disjoint sites.

* The first is uniform on one representative per class modulo \(p^d\).
* The second is uniform on \(p^{d-g}\) values distinct modulo \(p^d\).
* The third uses independent fair bits on a set \(V\) of spare sites.

Write \(X\) for the total, \(\eta=\lambda*\kappa*\nu\), and
\[
 D(h)=-\log|\widehat\nu(h)|
     =-\sum_{j\in V}\log|\cos(\pi h w_j/p^F)|,\qquad
 w_j=j!/A!.
\]
For \(0\le b<p^d\), use the **actual** carry law
\(\rho_b(c)=\Pr(X=b+p^d c\mid X\equiv b\bmod p^d)\).
Use the negative-sign transform as at the start of this note,
and put \(e_m(x)=\exp(2\pi i x/m)\). For a real cutoff \(L>0\) set
\[
 a_b(\alpha)=
 \sum_{\substack{h\bmod p^F,\ h\equiv\alpha\bmod p^s\\D(h)<L}}
    \widehat\eta(h)e_{p^F}(hb),\qquad
 R_b(c)=\sum_{\alpha\bmod p^s}a_b(\alpha)e_{p^s}(\alpha c).
\]
Here \(a_b(0)=1\). If the target \(b+p^d z\) is missing,
then
\[
 \boxed{\quad
   \frac1{|T|}\sum_{y\in T}|R_b(z-y)|^2
       \le \frac{p^{2s+g}}{|T|}e^{-2L}
       \le p^{s+g+1}e^{-2L} .\quad}                       \tag{12}
\]
This holds simultaneously for every permitted choice of the
prefix laws. The average is over distinct terminal values at the
prescribed target and boundary. No multiplicity assumption on
their masks enters.

**Proof.**
The low residue of \(X\) is uniform by the first law. Expanding its
indicator and dividing by \(p^{-d}\) gives
\[
 \widehat\rho_b(\alpha)=
 \sum_{h\equiv\alpha\bmod p^s}
    \widehat\lambda(h)\widehat\kappa(h)\widehat\nu(h)e_{p^F}(hb).
\]
In each such sum, the squared masses of the first two factors
separately are exactly \(1,p^g\). Indeed summing the phases of
a pair of masks over these \(p^d\) frequencies kills pairs with
different lower values. Every remaining pair is diagonal.
For \(\alpha=0\) the first factor kills every nonzero frequency.
Cauchy–Schwarz bounds the discarded part of each coefficient by
\(p^{g/2}e^{-L}\). Hence
\[
 \frac1{p^s}\sum_c |p^s\rho_b(c)-R_b(c)|^2\le p^{s+g}e^{-2L}.
\]
Absence of the target forces \(\rho_b(z-y)=0\) for **each** \(y\in T\),
since one prefix mask and one terminal mask would be compatible.
Restriction of the squared error proves (12).

For an explicit matched collision test, choose any one terminal
value \(y_i\) above each \(i\bmod p^{s-1}\) and put
\(\ell=\operatorname{Unif}\{y_i\}\). For a prescribed
\(x\bmod p^{s-1}\), draw \(c\) with law \(\rho_b\) and take
\(y_{x-c}\). The digit law of \((c+y_{x-c}-x)/p^{s-1}\)
has nonconstant transform within \(p^{(s-1+g)/2}e^{-L}\)
per frequency of
\[
 U_t=\sum_{\alpha\equiv t\bmod p}
       a_b(\alpha)\widehat\ell(\alpha)e_{p^s}(\alpha x),
 \qquad 1\le t<p.                                       \tag{13}
\]
Indeed the matching law equals the independent sum conditioned
on its lower residue, so the exact formula uses
\(\widehat\rho_b\) in place of \(a_b\). For each \(t\) the
squared mass of \(\widehat\ell\) on the indicated frequencies
is one, by the same diagonal calculation. Thus it suffices that
\[
 \left(\sum_{t=1}^{p-1}|U_t|^2\right)^{1/2}
        +\sqrt{p-1}\,p^{(s-1+g)/2} e^{-L}<1/16.          \tag{14}
\]
Digit Parseval then gives collision strictly below \(1/256\).
A missing digit requires the reverse weak inequality for
**every** such choice of the \(y_i\).

## Four consecutive layers separate lifts at seventeen

**Proposition (One possible prefix of length 270 per 24 frequency digits at depth seventeen).**
Take \(N\) divisible by \(p^{17}\), \(A=N-p^2\), \(B=N-8p\).
Then \(F=273,\ d=249,\ s=24\). Each of the 249 prefix layers
has length \(p\) and advances exactly one digit. For
\(\lambda,\kappa\) respectively take one mask per digit on
the following two sets of offsets in each layer,
\[
 \{4,9,43,115,143,165,199,211,234\},\qquad
 \{0,14,60,64,71,186,208,220,237,246\}.
\]
The remaining 238 sites per layer form \(V\). In both alphabets
the normalized units are \(j!\bmod p\) up to a common unit.
The exact subset test below checks coverage. Independent
uniform letters give \(g=0\) by looking at the first differing
letter. Conditional on the other two draws and the requested
low value \(b\), exactly one sequence of first letters pays
the residual. Thus all choices on the spare cube participate.

Take \(L=73\). In every class \(h\bmod p^{24}\), all retained
frequencies agree modulo \(p^{270}\). Only the last three digits
may vary. In particular a missing target requires the left side
of (12) to be **below \(0.0007\)**. In (14) the additive error
is **below \(0.00165\)**, so \(\|U\|_2\le0.06085\) would suffice.

**Proof.**
For real \(x,y\), the absolute product of the cosines at
\(\pi x,\pi(x+y)\) is at most \((1+|\cos\pi y|)/2\).
Consequently for any two retained frequencies \(h,h'\),
\[
 \sum_{j\in V} f(\|(h-h') w_j/p^F\|)<146,\qquad
 f(x)=-2\log\cos(\pi x/2).
\]
Here \(\|\cdot\|\) denotes distance to the nearest integer.
If \(24\le v_p(h-h')<270\), put \(k=272-v_p(h-h')\).
Then \(3\le k\le248\). Number layers from zero. On layers
\(k-3,\ldots,k\) the difference phase has respective orders
\(p^4,p^3,p^2,p\). Absorb the starting factorial unit in the
primitive numerator. The relative weights are the successive
products starting with the empty product at
\(N-p^2+(k-3)p\), computed modulo \(p^4\). They are exactly
their specialization at \(N=0\), also for higher valuations.
For every \(k\) and every primitive numerator the four layers
alone give a sum **at least 146** by the integer verification
below. This contradicts the strict inequality. The numerical
errors follow from \(p^{25}e^{-146}<0.0007\) and
\(\sqrt{256}\,p^{23/2}e^{-73}<0.00165\).

There is an additional additive restriction on the retained
graph. Any four frequencies of loss at most 16 satisfying
\(h_1+h_2=h_3+h_4\bmod p^{24}\) satisfy the same relation
modulo \(p^{270}\). Indeed
\(-\log|\cos\pi x|\ge\pi^2\|x\|^2/2\) by integration and
\(f(x)\le4(\log 2)x^2\) on \([0,1/2]\), since
\(\tan t/t\) increases there after rescaling. The triangle
inequality for the vector of circular distances bounds the
four-layer penalty of this signed combination by
\(4(\log 2)(4\sqrt{32}/\pi)^2<146\).
The same difference-frequency test applies. Thus even a
selection of very low loss modes at different prefixes must
preserve their two-sum relations.

### An absolute weight bound across the surviving classes

For a fixed \(v\bmod p^{23}\), consider the \(p\) possible
\(\alpha\bmod p^{24}\) above \(v\). Put
\(m_\alpha=\min_{h\equiv\alpha\bmod p^{24}} D(h)\).
For **either** \(f_b=\widehat\rho_b\) or \(f_b=a_b\),
\[
 \sum_{\alpha\equiv v\bmod p^{23}}|f_b(\alpha)|<31.254,\qquad
 \sum_{\alpha\equiv v\bmod p^{23}}|f_b(\alpha)|^2<21.757 .
\]
Indeed \(|f_b(\alpha)|\le e^{-m_\alpha}\) by the two
unit squared masses in the proof of (12). To bound the
largest contributions, take any positive integer \(n\).
Select one minimizing frequency per \(\alpha\) satisfying
\(m_\alpha\le64/n^2\), reducing it modulo \(p^{270}\)
to form a set \(C\). Then
\[
                       n(|C|-1)\le256 .
\]
To see this, compare any two \(n\)-fold sums from \(C\)
with equal residues modulo \(p^{24}\). The bound on their
signed difference penalty is
\(4(\log 2)(2n\sqrt{128}/(n\pi))^2<146\), as above.
They must agree modulo \(p^{270}\). Therefore \(nC\)
projects injectively, and has size at most \(257\) since
all sums have the same residue modulo \(p^{23}\).

For completeness, any nonempty sumset \(X+Y\) projecting
injectively in this way has size at least \(|X|+|Y|-1\).
It cannot contain a whole coset of any nonzero subgroup
since each contains elements of order \(p\) in the kernel.
Proceed by induction on \(|Y|\), starting with a singleton.
If \(|Y|>1\), some \(Y+t\) meets \(X\) without being
contained in it. Otherwise \(X+(Y-Y)\subseteq X\), giving
a forbidden coset. Replace \(X,Y\) by \(X\cup(Y+t)\) and
\(Y\cap(X-t)\). Their sizes still sum to \(|X|+|Y|\),
the second shrinks, and the sumset is contained in the
original one. This proves the bound. Apply it successively
to \(jC\), whose translates lie in \(nC\) for \(1\le j\le n\)
when \(C\) is nonempty.

Ordering the minima from index zero, the one at index \(i>0\)
must thus exceed \(64/(1+\lfloor256/i\rfloor)^2\).
For \(a=1,2\) the numerical bounds above follow by summing
\[
  1+\sum_{i=1}^{256}
  \left(\sum_{j=0}^{22}
   \frac{(64a/(1+\lfloor256/i\rfloor)^2)^j}{j!}\right)^{-1}
\]
as rational numbers. The bounds hold at the prescribed input,
without averaging the low residue \(b\). The restriction is
within each set of 257 characters. The number of these sets
is still \(p^{23}\).

### Exact separation check

The [integer checker](verify_erdos404_alias_separation.cpp)
uses
\[
 f(x)\ \ge\ 2.467x^2+1.014x^4+0.667x^6
 \quad (0\le x\le1/2).
\]
Integrate \(\tan t\ge t+t^3/3+2t^5/15\), obtained by iterating
\(\tan'=1+\tan^2\), and use \(\pi>3.14159\).
For a layer with phase denominator \(p^m\) after removing
its valuation, reveal the numerator digits from low to high.
After \(m\) digits its phases are fixed. Each digit contribution
is rounded down in units \(2^{-32}\) and the additions are
modulo \(2^{32}\). The circular error is at most \(4/2^{32}\).
The table takes the smaller of the unsigned phase and its
bitwise complement, drops 19 low bits, then subtracts one
more grid step with clipping at zero. This underestimates
the true distance on the grid of spacing \(2^{-13}\).
The scaled polynomial is rounded down in units \(2^{-16}\).
Only nonnegative lower bounds are accumulated, so pruning
at 146 is valid for every extension. The first nonzero
digit ranges from 1 to 128 by exact sign symmetry.

| Digits exposed | Prefixes still below the pruning threshold across 246 windows |
|---:|---:|
| 1 | 31,488 |
| 2 | 8,092,416 |
| 3 | 42,217,820 |
| 4 | 0 |

This tests possible **differences** of lifted frequencies.
It does not show that the remaining lift above a given
prefix is absent, or that its weight is small.

## A uniform bound on the number of terms needed per frequency class

**Proposition (Small fourth-root Fourier mass on lifts of any fixed terminal character).**
Use the earlier-cover hypotheses above. For \(r\ge18\) put
\(u=U_r/p=p\,192^{r-17}\). There is a disjoint allocation
as in (12), with
\[
  g<0.00000042u,\qquad s+g<0.005594u,
\]
such that for **every** \(\alpha\bmod p^s\)
\[
 \sum_{h\equiv\alpha\bmod p^s}|\widehat\nu(h)|^{1/4}
        \le p^g \exp(0.000315u).                          \tag{15}
\]
In particular at \(L=0.0157u\) each \(a_b(\alpha)\) uses
fewer than \(p^{0.000766u}\) terms, and a missing target
requires
\[
     \frac1{|T|}\sum_{y\in T}|R_b(z-y)|^2
       \le p e^{-0.00035u}<0.000009.                      \tag{16}
\]
This restricts the exceptional terms at a **fixed** boundary.
They retain the exact phases at that boundary, however large
the valuation of \(N\).

### Allocation and the price of interior jumps

Take \(B\) at the actual start of one earlier cover at \(N\)
of width at most \(U_{r-1}\), which gives the required size of
\(T\). Choose \(A\) by the unmarked-layer rule above, outside
the entire terminal cap. Work backwards from \(B\) to \(A\).
At a current endpoint \(Y>A\) put \(j=v_p(Y)\).
For \(j\le3\) take just the preceding layer. For \(j\ge4\)
take an earlier aligned cover ending at \(Y\) and restart at
its actual beginning. The marks ensure this beginning is at
least \(A\). These blocks are disjoint by construction. The
identity \(v_p(N-t)=v_p(t)\) for \(0<t\le U_r<p^r\) justifies
all counts. In particular these interior depths are strictly
smaller than \(r\).

An interval \([Y-W',Y)\) contributes
\(J(Y)-J(Y-W')=J(W'-1)+j\) digits if \(W'<p^j\).
For a single layer the contribution is \(j\) also at \(j=1\).
In every block use one physical mask per local residue, for
the full block precision, in \(\lambda\). For \(j\le3\) use
a second such alphabet on separate sites in \(\kappa\), and
take **all** remaining sites of that layer for \(\nu\).
For \(j=1\) use the two lists at seventeen. For \(j=2\) take
offsets \(0,\ldots,19\) and \(20,\ldots,39\), and for \(j=3\)
take \(0,\ldots,28\) and \(29,\ldots,56\). The binary
subset-sum replay checks all residues on each list using
\(\prod_{i=1}^{a}(i-p)\bmod p^j\) at offset \(a\).
Indeed \(p^j\mid Y\), and the starting factorial contributes
only a common unit in the divided block.

For deeper blocks leave both \(\kappa\) and \(\nu\) empty.
The total precision of these blocks is \(g\). Independent
uniform letters in the respective blocks have the asserted
injectivity modulo \(p^d\), by their first different block.
In particular no second high-depth alphabet is assumed.

There are at most \(u/p^{j-1}\) endpoints of depth \(j\).
Thus
\[
 \frac gu \le
 \sum_{j\ge4}\frac{J(U_j-1)+j}{p^{j-1}}
 <0.00000042 .
\]
Through \(j=16\) use \(J(U_j-1)\le j-1\). Thereafter
\(J(U_j-1)\le U_j/256\), giving geometric ratio \(192/p\)
for that term and a convergent arithmetico-geometric sum
for \(j/p^{j-1}\). Also
\[
 \frac su\le \frac{257}{256\cdot192}+\frac{18}{192p}
\]
by the preceding cap and the decrease of \(r/u\).
This gives the displayed bound on \(s+g\).

### A positive Fourier majorant for the spare cube

Fix the lower frequency digits and expose the \(j\) digits
of a layer of depth \(j\le3\), from rightmost block to
leftmost. If its starting valuation is \(e\), these are the
digits starting at frequency position \(F-e-j\), numbered
from zero. The spare phases modulo one take the form
\(x_a+c v_a/p^j\), with \(c\bmod p^j\) varying,
\(v_a=\prod_{i=1}^a(i-p)\) up to a common unit. The \(x_a\)
are arbitrary fixed phases. Concavity gives
\[
 |\cos\pi x|^{1/4}\le 1-\tfrac18\sin^2\pi x
     =\tfrac1{32}\big(30+e_1(x)+e_1(-x)\big).
\]
The right hand side is the transform of a positive
three-point law. In the product expansion, summing over \(c\)
kills every term except those with total signed weight zero
modulo \(p^j\). Removing the phases from the remaining terms
can only increase the absolute value. Thus a uniform upper
bound for the sum of fourth roots is
\[
  Z_j=p^j\Pr\left(\sum_a \xi_a v_a=0\bmod p^j\right),
 \quad \Pr(\xi_a=-1,0,1)=(1,30,1)/32
\]
with independent choices on the spare sites. This bound uses
the specialized ratios only in the **difference** of lifts.
It does not specialize the unknown higher phases of a retained
frequency.

The integer replay propagates the walk starting at zero,
rounding each entry upwards in units of \(2^{-56}\) after
each step. It gives the following upper bounds.

| \(j\) | Spare sites | Numerator for \(2^{56}Z_j/p^j\) |
|---:|---:|---:|
| 1 | 238 | 280393964727600 |
| 2 | 217 | 1150596348537 |
| 3 | 200 | 183257600882 |

They give \(\log Z_1+p^{-1}\log Z_2+p^{-2}\log Z_3<0.000315\).
For example the three weighted terms are below
\(0.00005073,0.00020705,0.00005701\), respectively.
Each comparison can use the positive exponential series
through degree 24 on the claimed unweighted upper bound.
The calculation fits unsigned 64-bit arithmetic since even
the unrounded numerator of an update is at most
\(32(2^{56}+257)+31\).
For a block with no spare sites the cost is just the number
of frequency extensions. Iterating the uniform bounds over
the digit tree gives (15). For any retained term the fourth
root exceeds \(e^{-L/4}\), proving the count using
\(\log p>5.54\). For (16) apply (12) with \(\log p<5.55\)
and \(u\ge49344\).

### What the estimates still permit

The per-class bounds alone still permit a missed digit.
Here is a test of the numerical restrictions at seventeen.
In a comparison model put \(m=p^{24}\), choose \(T\) so
\(-T=[0,m/p)\), and let \(\rho\) be uniform on the complement
of \(-T\). This misses zero even though \(T\) is a transversal.
Each nonzero coefficient at its centered integer frequency \(a\)
has modulus bounded by
\[
  \min\{1/256,\ p/(2(p-1)|a|)\},
\]
by the geometric sum on the omitted interval and
\(|\sin(\pi a/m)|\ge 2|a|/m\). Thus the absolute weight
bounds above hold even with the constant term included.

Formally place each nonzero coefficient on the single lift
given by its centered integer frequency, assigning it loss
minus the logarithm of its modulus. The restrictions on
\(n\)-fold sums at loss at most \(64/n^2\) also hold.
For \(n=1\) injectivity is immediate. For \(n\ge4\) only
the constant can qualify. For \(n=2,3\) the displayed
bound gives \(|a|<e^{16}\) on the qualifying set, so
congruence of the two sums modulo \(m\) is integer equality.
This tests the restrictions on the surviving coefficients.
It does not realize the factorial product law. In particular
one cannot finish just by counting these modes or by the
additive restrictions on the smallest losses.

The remaining step is to bound the signed contributions
of the retained lifts with the actual predecessor masks.
At seventeen it would suffice to contradict (12) for the
single surviving prefix per class, with its three free
digits, or prove (14) for a legal section at every request.
At later depths the corresponding pointwise test is (16)
or (14). The frequency count alone does not establish
either conclusion. The [separate twelve-layer proof](ERDOS_404_DEPTH17_UNIFORM.md)
settles the prescribed input at seventeen by changing the allocation.

Run the exact local checks from the repository root with
GCC 13.3.0, C++17 and OpenMP. All assertions must be enabled.

~~~sh
g++ -std=c++17 -O3 -march=native -fopenmp research/factorial/verify_erdos404_alias_separation.cpp -o /tmp/erdos404-separation
OMP_NUM_THREADS=10 /tmp/erdos404-separation
~~~

## A lattice estimate for the actual terminal masks at seventeen

Here is a different way to control the exceptional frequencies.
It uses only the last sixteen layers and works pointwise in \(N\).
The estimate is on integer factorial masks with the lower fifteen
digits paid. The full predecessor request would fix **31** digits.

**Theorem (Uniform terminal support and character contraction at seventeen).**
Let \(p=257\), \(N>0\), \(p^{17}\mid N\), \(C=N-16p\),
\(M=p^{17}\). In \(C!\) units the full group has order \(p^{32}\).
There is a probability law on binary masks of \([C,N)\) which
projects uniformly modulo \(p^{15}\). Write \(X\) for its value
and, for any \(b\bmod p^{15}\), let
\[
  \rho_b=\operatorname{Law}\left(
   (X-b)/p^{15}\bmod M\ \middle|\ X\equiv b\bmod p^{15}\right).
\]
Simultaneously for all such \(b\),
\[
 \max_{\alpha\ne0}|\widehat\rho_b(\alpha)|<0.0000061,
 \qquad
 \sum_{\alpha\ne0}|\widehat\rho_b(\alpha)|^2<0.809 .        \tag{17}
\]
In particular the support has more than \(M/1.809>0.5527M\)
distinct elements. The binary choices in this theorem can overlap
the depth-sixteen certificate. The two are alternative constructions.

### Passing from exact factorials to a lattice

Number the layers from the right, with layer \(j\) starting at
\(N-jp\), \(1\le j\le16\). It has starting valuation \(16-j\).
In layers \(2,\ldots,16\) use the two alphabets of the
[four-layer test](#four-consecutive-layers-separate-lifts-at-seventeen).
The same offset lists are valid because the normalized units
in each layer are \(i!\bmod p\) up to a common factor. In each
alphabet choose one fixed mask per digit, then choose the digit
uniformly and independently. The two products of alphabets each
project bijectively to the low fifteen digits. For **every** layer,
including layer one, list the remaining 238 offsets in increasing
order after excluding the same 19 positions. Use the first 237,
in three successive blocks of 79, as independent fair bits.
Unused sites are set to zero.

Write \(\nu\) for the law of these fair bits alone and
\(w_i=i!/C!\) for an actual factorial weight. As in (12), the
two digit alphabets each have squared Fourier mass one in every
class \(h\equiv\alpha\bmod M\). Cauchy–Schwarz gives
\[
             |\widehat\rho_b(\alpha)|
                \le \max_{h\equiv\alpha\bmod M}|\widehat\nu(h)|.
                                                               \tag{18}
\]
Thus a single choice of a maximizing lift for each nonzero
\(\alpha\) works in the bound for **all** requests \(b\).

In layer \(j\) put \(Q_j=p^{16+j}\) and write
\[
 f_i(Z)=\prod_{\ell=1}^{i}(Z-jp+\ell),\qquad
 a_i=f_i(0),\qquad c_i=f_i'(0)
\]
for the polynomial at offset \(i\). Restrict the two vectors to
one of its 79-site blocks \(I\). Take the real lattice
\[
 \Lambda_I=\mathbb Z^{79}
     + \mathbb Z\,a/Q_j+\mathbb Z\,p^{17}c/Q_j .
\]
The ratio of successive weights is the actual factorial
multiplier. In particular \(f_i(N)=a_i+Nc_i\bmod Q_j\)
since \(16+j\le32<34\). Multiplying by the unit of the
starting factorial and by \(h\) shows that the centered phase
vector \(x_I(h)\) belongs to this lattice. Allowing the two
multipliers in the lattice to vary independently enlarges the
set of possible vectors.

For any choice of one lift per nonzero \(\alpha\), these
vectors are nonzero and distinct **in each block**. Indeed
even one coordinate determines \(h\bmod Q_j\), by its unit
factor in the divided layer, and \(M\mid Q_j\). This allows
summation over the full lattice without a factor for the
number of lifts or parameters.

### A sufficient lattice inequality in any dimension

For a block \(I\) in layer \(j\) define
\[
 g_I=10^{-9}\left\lfloor10^9 p^{-2(15+2j)/79}\right\rfloor,
 \quad G=\sum_I g_I,\quad \gamma_I=g_I/G,\quad
 y_I(h)=\|x_I(h)\|_2^2/g_I .
\]
Use any positive \(R_I\) bounding
\(\|x\|_2^2/g_I\) from below for all nonzero lattice vectors.
For \(0<t_I<\pi^2G\) put
\[
 Z_I=\sum_{x\in\Lambda_I}\exp(-t_I\|x\|_2^2/g_I).
\]
The cosine bound \(|\cos\pi x|\le e^{-\pi^2 x^2/2}\)
for centered \(x\) gives the pointwise upper bound
\(\exp(-\pi^2\sum_I g_I R_I/2)\) in (18).
For the squared sum apply weighted Hölder to the same maximizing
lifts \(h_\alpha\). This gives
\[
 \begin{split}
 \sum_{\alpha\ne0}|\widehat\rho_b(\alpha)|^2
 &\le\prod_I\left(\sum_{\alpha\ne0}
               e^{-\pi^2G y_I(h_\alpha)}\right)^{\gamma_I}\\
 &\le\exp\left(
       \sum_I\gamma_I\big[\log Z_I-(\pi^2G-t_I)R_I\big]
           \right).                                       \tag{19}
 \end{split}
\]
The second line uses injectivity in the block and the lower
bound on \(y_I\). It even allows the zero vector when bounding
the remaining Gaussian sum. This argument applies in other
dimensions whenever the phase vectors have the stated
membership and injectivity properties.

If \(d_i\) are the squared Gram–Schmidt lengths of an ordered
basis, then
\[
 Z_I\le\prod_i\sum_{m\in\mathbb Z}
                      \exp(-t_I d_i m^2/g_I).
\]
Indeed sum over the first integer coefficient with all later
ones fixed, then repeat. In each step the integer variable has
a real shift. The maximum is at zero shift, since the Fourier
coefficients of the periodized Gaussian at integer frequencies
\(k\) are \(\sqrt{\pi/v}\exp(-\pi^2 k^2/v)\) for exponent \(v>0\).
This follows by integrating the Gaussian on the real line.

### Exact evidence for the 48 lattices

The [basis records](erdos404_terminal_bases.txt) encode integer
vectors. Lattice reduction was used to find short bases, with
no reduction quality assumption in the proof. The
[Python verifier](verify_erdos404_terminal_lattice.py) recomputes
the factorial and derivative rows. Modulo \(Q_j\), normalize
the first coordinate of \(a\) to one. For \(j>1\), subtract
the first coordinate of \(c\) times the normalized first row
from \(c\). Its second coordinate is a unit, checked by modular
inversion. Normalize that coordinate to one and multiply the row
by \(p^{17}\). Reduce the second coordinate of the first row
modulo \(p^{17}\) using this row. For \(j=1\) the second row
vanishes. These operations preserve the generated group.
The two pivots give lattice covolume \(p^{-(15+2j)}\), since
the orders modulo the integer lattice are \(p^{16+j}\) and
\(p^{j-1}\), with independent generators.

Records are ordered by increasing layer and block, 79 lines
per basis. The first two integers on each line specify a
combination of these normalized rows. Center modulo \(Q_j\),
divide by \(Q_j\), then add the remaining listed pairs of
zero-based coordinate and integer increment. The verifier
encloses the Gram matrix and its successive Schur complements
with directed rounding on a grid of spacing \(2^{-240}\).
All pivots are positive. Their product is strictly below four
times the squared covolume, so the index is a positive integer
less than two. This certifies the basis property.

Set \(S=2^{23}\), \(k=0,1,2\) in a layer and \(e=1\) for
\((j,k)=(1,2)\), zero otherwise. Use
\[
 R_I=S^{-1}\left\lfloor S(2260-35(j-1)+390e)/1000\right\rfloor,
 \quad t_I=\begin{cases}5.30&e=1,\\5.84+0.06j&e=0.\end{cases}
\]
The [integer enumerator](verify_erdos404_terminal_minimum.cpp)
excludes all nonzero vectors of normalized squared norm
strictly below \(R_I\). Descend from the last basis coefficient
to the first. The \(i\)-th summand in the squared norm is
\[
 (d_i/g_I)\left(z_i+\sum_{k>i}\mu_{ki}z_k\right)^2 .
\]
The diagonal lower bounds have denominator \(S\), and the
approximations to \(\mu_{ki}\) have error at most \(2^{-32}\).
Subtract \(2^{-32}\sum_{k>i}|z_k|\) from the absolute approximate
coordinate, clip at zero and round down to a multiple of \(2^{-14}\).
Round each cost down again to a multiple of \(1/S\).
On either side of the approximate center these lower costs
increase weakly, so the first excluded choice ends that side.
The first nonzero coefficient may be positive by sign symmetry.
Coordinates of magnitude at least eight after rounding already
cost at least four, since the diagonal lower bound is at least
\(1/16\). The search aborts on a coefficient sum above \(10^7\).
With the checked input ranges, the dot products are bounded
by \(2^{32}10^7\), the absolute candidate products by this
bound plus \(12\cdot2^{32}\), and the cost products by
\(32S(8\cdot2^{14})^2<2^{63}\).

For the Gaussian sums the verifier uses the same lower
diagonals. Each exponent coefficient is at least \(1/4\).
The tail from \(|m|\ge16\) is at most \(4\cdot2^{-64}\)
by comparison with \(2^{-4|m|}\). For each remaining term use
\(e^{-x}\le(1+x/2^{30})^{-2^{30}}\), rounding up after
each squaring. For the logarithm of an upper sum \(z\) use
22 terms of \(2\sum_{i\ge0}v^{2i+1}/(2i+1)\), with
\(v=(z-1)/(z+1)\) rounded upwards and a geometric tail bound.

The resulting values satisfy
\[
 G=1.111708329,\qquad
 \sum_I g_I R_I>2.4353,\qquad
 \sum_I\gamma_I[\log Z_I-(\pi^2G-t_I)R_I]<-0.212.
\]
Using \(\pi^2>9.8695\) proves (17), and Cauchy–Schwarz
with Parseval gives the support statement.

### Consequences at a prescribed input

**Corollary (A missing depth-seventeen digit excludes large compatible sumsets).**
Fix \(N,b\) as in (17) and put \(S_b=\operatorname{supp}\rho_b\).
For a requested \(z\bmod M\), let \(H\) be any set of additional
shifts in the divided units, legal with every mask used for \(S_b\).
For example choose earlier masks with a common low payment up to
and including the fifteen lower digits of the terminal window.
Absorb their common representative in the target before defining
\(b,z\). Put \(\epsilon=0.0000061\).

If \(z\notin S_b+H\), then
\[
 |H|<0.4473M,\qquad
 \sum_{\alpha\ne0}|\widehat\omega(\alpha)|>1/\epsilon
\]
for every probability law \(\omega\) supported on \(H\).
In particular, for **every** \(U+V\subseteq H\),
\[
                  |U||V|<\epsilon^2 M^2                  \tag{20}
\]
when both sets are nonempty. The first bound is by disjointness
of \(S_b,z-H\). Fourier inversion at the missing target gives the
second, since the constant term is one and (17) bounds each other
multiplier. Apply it to the convolution of uniform laws on \(U,V\).
Cauchy–Schwarz and Parseval bound its nonconstant absolute mass by
\(\sqrt{(M/|U|-1)(M/|V|-1)}\), proving (20).
The set inclusion suffices. If establishing it by adding two
physical mask pools, their disjointness must be proved.

In particular \(S_b\) meets **every** unit-step arithmetic
progression of length \(p^{15}\) in \(\mathbb Z/M\), including
all translates and all steps prime to \(p\). Otherwise reflect
the missing progression about zero and take \(z=0\). Split the
reflected progression into a sum of two progressions of sizes
\((p^{15}+1)/2\) in its step. Each size exceeds \(\epsilon M\),
contradicting (20). Thus any prescribed lower fifteen digits and
any prescribed **top two digits** can be paid together, with the
fifteen intervening digits free. This excludes the interval hole
of the comparison model above for the law here.

There is also a direct restriction on **actual matched final digits**.
For \(x\bmod p^{16}\) count the attainable last digits above
\(b+p^{15}x\bmod p^{31}\). Their mean over \(x\) is at least
\(|S_b|/p^{16}>142.067\). At least one request has at least 143
lifts, and more than \(10.9\%\) have at least 129 lifts, since
\(128+129\cdot0.109<142.067\). In the 143-lift row each prescribed
nonzero increment occurs in at least 29 ordered pairs of
distinct digits. Indeed the digit set and its translate
intersect in at least \(2\cdot143-257=29\) points. These are
alternative switches and may use common sites. Every request
has at least one lift by the old depth-sixteen cover on the last eight layers
after ordinary correction on the first eight. This argument
takes a union of possible masks and never adds overlapping masks.

For the whole window the support thus exceeds half the group of
order \(p^{32}\). Subtracting it from itself represents every
target with coefficients in \(\{-1,0,1\}\). This does not give
the corresponding binary statement. Nor does (17) bound the
collision of the last digit **after specifying** \(x\). For
example a comparison distribution uniform off one point in
\(\mathbb Z/M\) has every nonconstant amplitude \(1/(M-1)\)
and squared sum \(1/(M-1)\). It misses a digit at one prescribed
lower request. The [compatible shift pairs](ERDOS_404_DEPTH17_UNIFORM.md#steering-around-the-missing-digit)
settle all requests in this window directly. They use a different
terminal law and are not assumed disjoint from the bits used in
(17). At growing depth [earlier masks with distinct pair sums](ERDOS_404_DEPTH17_UNIFORM.md#two-compatible-earlier-sets-at-growing-depth)
give a high-moment bound, with a primitive obstruction to
uniform contraction in the same short window. The terminal
group above has seventeen
digits even when \(v_p(N)>17\). The estimate does not give the
additional digits of a larger jump.

### Replay of the terminal lattice certificate

Run at the repository root with Python 3.12 and GCC 13.3.0
on x86-64 Linux. The Python step verifies the bases and
Gaussian estimates and writes one integer stream. The C++17
step must also pass to certify the norm cutoffs. No lattice
reduction library is needed for either check.

~~~sh
set -e
work=$(mktemp -d)
src=research/factorial
python3 "$src/verify_erdos404_terminal_lattice.py" > "$work/gram"
g++ -std=c++17 -O3 -march=native -Wall -Wextra -fopenmp \
  "$src/verify_erdos404_terminal_minimum.cpp" -o "$work/minimum"
OMP_NUM_THREADS=14 "$work/minimum" < "$work/gram"
~~~

The internal replay visited 182,496,204,229 search nodes and
excluded all nonzero vectors below the respective cutoffs in
the 48 lattices.
