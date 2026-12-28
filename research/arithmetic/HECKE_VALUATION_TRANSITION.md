# A phase transition for central valuations at 431

For \(E=[1,-1,1,-9,-8]\) count positive odd fundamental discriminants
\(D\le X\) prime to 431, uniformly. Use natural logarithms and put
\[
 L=\log\log X,\quad V=v_2(L(E_D,1)/\Omega_{E_D}),\quad
 \mathcal N=\{V<\infty\},\quad A=\Sha(E_D/\mathbb Q)[2^\infty].
\]
The period is the full real Néron period and \(v_2(0)=\infty\).
By the [central comparison and parity (2)–(3)](HECKE_CENTRAL_VALUATIONS.md#the-family-and-its-parity),
on \(\mathcal N\) we have
\[
 V=T+2H,\qquad T=\sum_{p\mid D} b_p,\quad
 b_p=\dim E[2]^{\mathrm{Fr}_p},\qquad H=\tfrac12\log_2 |A|.
\]
Both \(T,V\) are then even. Write
\[
 \Lambda(\theta)=\tfrac12(e^\theta-1)+\tfrac16(e^{2\theta}-1),\qquad
 \theta_c=\tfrac12\log 2,\qquad
 x_c=\Lambda'(\theta_c)=\tfrac{\sqrt2}2+\tfrac23,\qquad
 \sigma_\theta=\sqrt{L\Lambda''(\theta)}.
\]

**Theorem (Transition at a finite central valuation).**
Take even \(v\) with \(v/L\to x>0\). Define
\[
 I(x)=
 \begin{cases}
 \theta_x x-\Lambda(\theta_x),&0<x\le x_c,\quad\Lambda'(\theta_x)=x,\\
 \theta_c x-\Lambda(\theta_c),&x\ge x_c .
 \end{cases}                                                       \tag{1}
\]
For \(I(x)<0.128\) on the upper branch, and for **all** \(0<x\le x_c\),
\[
 \frac1L\log\mathbb P(V=v\mid\mathcal N,F)\longrightarrow -I(x).
                                                                    \tag{2}
\]
Here \(F\) may impose no restriction, or specify one **exact**
cyclotomic degree \(\lambda(E_D)=2+s\) or \(2+s+B\), where
\[
 0.60 L\log_2 L\le s\le C L\log_2 L,\quad s\text{ even},\qquad
 B=2^h,\quad L^4\le B\le\exp(L^{1/3}/2)                             \tag{3}
\]
for fixed \(C\). In particular this covers the usual central window
and its one-large-prime translates. In the following laws condition
on \(V=v,F\). Write \(Z\) for a standard normal.

* If \(x<x_c\), the entire group converges in total variation to
  \(\nu(G)e^{2\theta_x H(G)}/Q(e^{2\theta_x})\). Here \(\nu\) is
  the [even chain law (5)](HECKE_CENTRAL_VALUATIONS.md#joint-laws),
  \(H(G)=\tfrac12\log_2|G|\), and \(Q(z)=\sum q_j z^j\) with
  \(q_j=\nu(H=j)\). In particular \(V-T\) stays tight.
* If \(z_v=(v-x_cL)/\sigma_{\theta_c}\to z\in\mathbb R\), then
  \[
     \frac{2H}{\sigma_{\theta_c}}\ \Longrightarrow\
                   (z-Z\mid Z\le z).                                \tag{4}
  \]
  At \(v=x_c L+o(\sqrt L)\) this is the half-normal \(|Z|\).
  Thus \(H/\sqrt L\) has limiting scale
  \(\tfrac12\sqrt{\sqrt2/2+4/3}\).
* For \(z_v\to+\infty\) in the stated range,
  \((T-x_c L)/\sigma_{\theta_c}\Rightarrow Z\).
  In particular for fixed \(x>x_c\), \(H/L\to(x-x_c)/2\)
  in probability. For \(x=x_c,\ z_v\to-\infty\),
  \(2(\theta_c-\theta_{v/L})H\Rightarrow{\rm Exp}(1)\).

In particular the rate is continuously differentiable, with second
derivative dropping from \(1/\Lambda''(\theta_c)\) to zero. The
critical cost is \(I(x_c)=0.1023401\ldots\). The interval proved
above the transition extends past \(1.44\). Equation (1) is the
infimum of \(I_T(y)+\theta_c(x-y)\) over \(0\le y\le x\), where
\(I_T\) continues the first formula and \(I_T(0)=2/3\).
Indeed \(I_T'(y)=\theta_y\) is strictly increasing. This optimization
by itself gives no arithmetic upper bound.

The main arithmetic issue is the cost of paths still undecided at
the last tested layer. An unspecified power saving in the
[earlier comparison (10)](HECKE_GROWING_SHA.md#quantitative-comparison-of-paths)
does not suffice. We choose the depth **after** seeing the locations
of three-cycle primes and the inertia projections of the first space.
A short supply is charged only on paths that survive that many
transitions. In the final bilinear test even transpositions can
serve as either of the last two primes.

## Two inputs and the sharp equivalents

Use
\[
 Z_F(\theta)=\mathbb E[1_F e^{\theta T}],\qquad
 P_{\theta,F}(D)=1_F e^{\theta T}\mathbb P(D)/Z_F(\theta),\qquad
 a_\theta=e^\theta/2+e^{2\theta}/6 .
\]
Below, uniformity in \(\theta\) means any fixed compact interval
in \((-\infty,\theta_c]\). Put \(S=\lambda(E_D)-2\), and use
\(S=\sum_{p\mid D,\,b_p>0}2^{1+v_2((p^2-1)/8)}\)
from the [cyclotomic formula](HECKE_FIXED_LAMBDA_SHA.md#the-local-contributions).
Let \(P_\theta^*\) use independent Poisson variables of means
\(L e^{b\theta}d_b 2^{-j}\) for types \((b,j)\), \(b=1,2,\ j\ge1\),
where \(d_1=1/2,d_2=1/6\). Each occurrence contributes \(b\) to \(T\)
and \(2^j\) to \(S\). Interpret \(F\) in this model by its condition
on \(S\).

**Proposition (Tilted prime law on exact degrees).**
For a positive continuous \(C_E(\theta)\) given below, \(C_E(0)=1\),
\[
 \begin{aligned}
 Z_F(\theta)&\sim C_E(\theta)e^{L\Lambda(\theta)}P_\theta^*(F),
       &\log P_\theta^*(F)&=o(L),\\
 \sigma_\theta P_{\theta,F}(T=m)
   &=\varphi((m-L\Lambda'(\theta))/\sigma_\theta)+o(1)
                                      &&(m\in\mathbb Z).            \tag{5}
 \end{aligned}
\]
Here \(\varphi,\Phi\) are standard normal density and distribution
function. The local error is uniform. In particular the normalized
variable converges to \(Z\), also on either parity after renormalizing.
The degree factor in (5) may be very small at the critical tilt.
Its retention avoids treating an untilted central degree as central
for every tilt.

**Theorem (Tilted Selmer comparison with an explicit saving).**
Let \(\mathbf n\) be the full sequence of Selmer dimensions in the
[growing group law](HECKE_GROWING_SHA.md#model-calculations) and
\(\Pi_b\) the alternating chain on parity \(b\). Then
\[
 \sum_m \left\|P_{\theta,F}(T=m,\mathbf n\in\cdot)
        -P_{\theta,F}(T=m)\Pi_{m\bmod2}\right\|_1
                 \ll e^{-\gamma L}.                                \tag{6}
\]
The norm sums absolute masses. One can take \(\gamma=0.128\)
for \(-1/2\le\theta\le\theta_c\), and some \(\gamma>0\) on every
indicated compact interval. Thus at any \(m\) within a bounded
number of tilted standard deviations the relative law holds for
**every** path event of model mass at least \(e^{-(\gamma-\epsilon)L}\)
for fixed \(\epsilon>0\), by division in (5). For example this gives
relative order masses through \(j\le0.18L\) on the even branch
throughout the explicit range. There is no relative assertion for
every individual path without a mass condition.

### Passing to the valuation

By (5) each parity has probability \(1/2+o(1)\), by summing on
compact normal windows and then enlarging them. A path reaching
zero gives precisely \(\mathcal N\) and determines \(A\). Thus
\(\mathbb P(\mathcal N,F)\sim Z_F(0)/2\) by (6) at zero.
By the [order formula (14)](HECKE_CENTRAL_VALUATIONS.md#the-exact-excess-over-the-tamagawa-sum),
\[
 q_j=2^{-j}D_j,\quad D_j=\frac{\prod_{i\ge1}(1-2^{1-2i})}
                  {\prod_{i=1}^j(1-4^{-i})}
          =D_\infty+O(4^{-j}),\qquad D_\infty>0.
\]
At even \(v\), in summed absolute error over \(j\ge0\), we have
\[
 \mathbb P(V=v,H=j,F)
     =q_j\mathbb P(T=v-2j,F)+\text{error}_j.                         \tag{7}
\]
For \(\theta\ge0\) in the analysis below use (6) at **zero**,
so the total error is \(O(Z_F(0)e^{-0.128L})\), even for arbitrarily
large \(H\). For a negative saddle \(\theta\), use (6) at that tilt.
The error is then \(O(Z_F(\theta)e^{-\theta v-\gamma L})\), since
the inverse weight contains \(e^{2\theta j}\le1\). These comparisons
also work with the masses split over groups. There is no extra
factor \(1/2\) in (7) since every contributing \(T\) is even.

For \(v/L<x_c\), set \(\theta=\theta_{v/L}\). If
\((\theta_c-\theta)\sqrt L\to\infty\), then
\[
 \mathbb P(V=v\mid\mathcal N,F)
 \sim\frac{2Z_F(\theta)e^{-\theta v}}{Z_F(0)}
                 \frac{Q(e^{2\theta})}{\sqrt{2\pi}\sigma_\theta}.    \tag{8}
\]
Indeed factor \(Z_F(\theta)e^{-\theta v}\) from the sum in (7).
Under weights proportional to \(D_j e^{-2(\theta_c-\theta)j}\),
\(j=o_{\Pr}(\sqrt L)\) by geometric tails. Equation (5) at
\(v-2j\) now gives (8) and the corresponding total variation
comparison to the weighted group law. As the gap tends to zero
the geometric sum, with bounded summable correction to \(D_\infty\),
gives the exponential limit.

For \(z_v\) bounded below and within the theorem's range,
\[
 \mathbb P(V=v\mid\mathcal N,F)
  \sim\frac{Z_F(\theta_c)e^{-\theta_c v}}{Z_F(0)}
                   D_\infty\Phi(z_v).                               \tag{9}
\]
Indeed the remaining weights are now
\(D_j P_{\theta_c,F}(T=v-2j)\). Replacing \(D_j\) by \(D_\infty\)
costs \(O(1/\sqrt L)\) in summed absolute mass by (5).
What remains is the critical law on even \(T\le v\), of mass
\(\Phi(z_v)/2+o(1)\). This proves (4), the supercritical normal
limit and (9). In both calculations (5) gives the asserted logarithmic
rate of the main term. For nonnegative saddles it costs at most
\(I(x_c)\) below the transition and strictly less than \(0.128\)
above, so the error in (7) is negligible. For negative saddles
the relative error is exponentially small directly. Subsequences
cover oscillating approaches to \(x_c\).

The same rate governs the upper tail \(V\ge v\) **on**
\(\mathcal N,F\) for \(x\ge5/6\) in this range. The lower bound
uses (2). For \(x>5/6\) use the unweighted comparison once on
the entire event, and Markov's inequality for the model with
\(0<\theta<\theta_c\), bounded by
\(e^{-\theta v}Z_F(\theta)Q(e^{2\theta})\) before normalization.
Optimize by a limit from below. At the mean use the trivial upper
bound. Negative tilts give the lower tail for \(0<x<5/6\) directly
from \(T\le V\).

### Which part of the group grows?

In every regime above in which \(H\to\infty\) in probability,
one doubled cyclic summand accounts for the growth. Remove one
pair of factors of largest order \(2^J\), leaving \(R\), with
\(J=0,\ R=0\) for the trivial group. Then \(H-J=H(R)\) is tight
and \(R\) tends in total variation to the probability proportional
to \(2^{H(R)}\nu_2(R)\), where the subscript refers to
[the reweighted laws (6)–(8)](HECKE_GROWING_SHA.md#model-calculations).
In particular (4) also holds for \(J\). Indeed, in the model
given \(H=j>0\), put \(h=H(R)\). The mass of a particular
remainder is
\[
 1_{\{j-h\ge1,\ J(R)\le j-h\}}\,
 \frac{c_0'}{c_2'D_j}
 \frac{2^h\nu_2(R)}{1-4^{-1-k_{j-h}(R)}},
\]
interpreted as zero off the indicator. Here \(c_b'\) is the
normalizing constant in that formula and \(k_i\) counts the pairs
of exponent at least \(2^i\). For fixed \(R\) the last denominator
tends to \(3/4\). Domination follows from
\(\nu_2(H=h)\ll 2^{-5h}\). This proves the model assertion,
which passes to (7) by the summed group error and the divergence
of \(H\) in the indicated conditional laws.

### A lower bound beyond the proved transition interval

For \(x>x_c\) with \(\theta_c(x-x_c)<0.128\), even if
\(I(x)\ge0.128\), the left side of (9) divided by its right
side has liminf at least one. More precisely, for any fixed
\(M>0\) the ratio with the numerator event restricted to
\(T\ge x_cL-M\sigma_{\theta_c}\) tends to \(\Phi(M)\).
Apply (6) at \(\theta_c\) to (7) on just this part. After extracting
\(Z_F(\theta_c)e^{-\theta_c v}\), the total error is at most
\[
 O\left(\exp\big(-0.128L+\theta_c(v-x_cL+M\sigma_{\theta_c})\big)\right)
 =o(1).
\]
The remaining even Gaussian mass is \(\Phi(M)/2+o(1)\).
This works with further restrictions on \(T\) as well.
Hence through this larger interval (extending past \(1.74\))
the full equivalent and the supercritical normal law follow
if the remaining left tail is negligible on this scale.
The issue is an excess of twists with **smaller** \(T\) and
larger \(H\) than the critical model predicts.

## The prime law

### A Poisson calculation with an exact degree

We first prove the probability and local assertions needed in the
Poisson model. Without a degree condition, the two Poisson counts
give (5)'s Gaussian law directly by Fourier inversion. At frequency
\(u\in[-\pi,\pi]\) the \(b=1\) component gives modulus
\(\le e^{-cLu^2}\), and at \(u=t/\sigma_\theta\) the centered
logarithm tends to \(-t^2/2\) by Taylor expansion.

For (3) write \(w=2^j\), \(j\ge1\). The combined counts have
means \(a_\theta L/w\), each occurrence independently marked
\(b\) in proportions \(d_b e^{b\theta}/a_\theta\).
Take \(R\) a power of two in \([L^2,2L^2)\).
For any possible even total \(s\le M\le RL^{0.46}\) of the
jumps through \(R\), tilt their means to
\[
 \mu_w=\frac{a_\theta L}w e^{-r w},\qquad
             M=a_\theta L\sum_{w\le R}e^{-rw}.                       \tag{10}
\]
The real solution is unique and the conditional law at \(M\)
is unchanged. Uniformly,
\[
 \begin{split}
 &r>0\ \Longrightarrow\ r\ll L^{-0.60/a_{\theta_c}},\qquad
 r<0\ \Longrightarrow\ |r|R=O(\log L),\\
 &\sum_{w\le R}|\mu_w-a_\theta L/w|=o(\sqrt L).
 \end{split}                                                       \tag{11}
\]
For \(r>0\) the sum of exponentials in (10) is at most
\(\log_2^+(1/r)+O(1)\) by the geometric spacing. Sum the
deficits using \(1-e^{-rw}\le rw\) and \(0.60/a_{\theta_c}>0.57\).
For \(r<0\), \(e^{|r|R}\le M/(a_\theta L)\) and the total increase
is at most \(|r|M\).

Under (10) hitting \(M\) costs at most \(\exp(O(\log^2 L))\)
in reciprocal probability. Take the floors of the means, at
joint cost of this order by Stirling. The missing even amount
is less than \(2R\), so use its binary expansion to add at most
one per size. Each increment has probability ratio
\(\mu_w/(\lfloor\mu_w\rfloor+1)\), with negative logarithm
\(O(\log L)+r_+ w\) where \(r_+=\max(r,0)\).
The extra \(r_+\) times the deficit is \(O(\log^2 L)\) since
each summand is bounded by
\(\min(r_+w,a_\theta L r_+e^{-r_+w})=O(\log L)\).

For \(M=s\), returning to the original means multiplies
this point probability by
\(\exp(r s+\sum_{w\le R}(\mu_w-a_\theta L/w))\).
Its logarithm is bounded below by
\(-O(L^{0.43}\log L+\log^2 L)\) by the same estimates.
Require no jumps above \(R\), except for one \(B\) if prescribed.
This costs at most \(O(1+\log B)\) in the negative logarithm
in the translated case. Consequently \(P_\theta^*(F)\ge
\exp(-L^{0.45})\) eventually. This is only a lower bound. We
do not assume that one \(B\) is typical on the tilted fibre.

Given \(F\), expose all jumps above \(R\), including their marks.
The remaining total \(M\) must be at least \(s\) by congruence
modulo \(2R\), since \(s<2R\). Except with probability smaller
than every inverse power of \(L\), \(M\le RL^{0.46}\) and there
are at most \(L^{0.46}\) exposed jumps. Before conditioning this
follows by exponential Markov at parameter one for the count above
\(R\) and for the sum through \(R\) divided by \(R\). The log
moments are \(O(L/R)\) and \(O(L\log R/R)\) respectively.
The lower bound just proved permits division.

To verify a local normal law uniformly in (10), take \(W\) dyadic
in \([L^{1/4},2L^{1/4})\). Under (10) the portion \(w>W\)
through \(R\) contributes its mean to \(T\) up to
\(O(L^{3/8}\log^2 L)\), and the sum of the \(w\le W\) jumps
is within \(O(\sqrt{LW}\log^2 L)\) of its mean, with exceptions
\(O(\exp(-c\log^4 L))\) **before** conditioning at \(M\).
Indeed the first portion has total intensity \(O(L^{3/4})\) by
(11) and marks at most two. The second has variance \(O(LW)\)
and jumps at most \(W\). Apply the Poisson exponential moment
bound \(e^u-1-u\ll u^2\) for \(|u|\le1\) with parameters of
order \(\log^2 L/L^{3/8}\) and \(\log^2 L/\sqrt{LW}\).
The exceptions stay negligible after conditioning by the floor
estimate.

Fix the portion above \(W\) in these bounds. Impose the remaining
exact sum on \(w\le W\) by a further tilt of the same form to
make that sum the mean. The parameter change is
\(O(\log^2 L/\sqrt{LW})\), since the derivative has magnitude
\(\asymp LW\) throughout a sufficiently large constant times this
interval, by the top dyadic term and (11). The induced change
in the \(T\)-mean is \(O(L\log W\log^2 L/\sqrt{LW})=o(\sqrt L)\).
Thus, adding back both exposed contributions, the mean used for
the normal approximation is \(L\Lambda'(\theta)+o(\sqrt L)\).
The small-jump \(T\)-variance is \(\sim\sigma_\theta^2\).
The covariance of \(T\) with the small sum is \(O(L\log W)\),
hence negligible compared with the product of standard deviations.

Here are inversion details for this last conditional approximation.
Use the small \(T\) and small sum divided by two, both of step one.
At frequencies \(u,v\in[-\pi,\pi]\) the modulus is bounded by
\[
 \exp\{-cL(u^2+\min(Wv^2,|v|))\}.
\]
Indeed the two marks at each size control both \(u^2\) and
\(1-\cos(wv/2)\) by the triangle inequality for unit complex
numbers, since their phases are \(u+wv/2,2u+wv/2\).
Use \(w=W\) for \(|v|\le 2/W\), otherwise a dyadic size with
\(1\le w|v|/2\le\pi\). On standard deviation scales the centered
transform tends to the product of two Gaussian transforms by
Taylor expansion, as the largest normalized jump is
\(O(\sqrt{W/L})\) and the correlation tends to zero. The displayed
bound is integrable uniformly in scaled coordinates, with tails
bounded by a Gaussian in the first coordinate and an exponential
in the second. Invert jointly and marginally at the exact second
mean and divide. This proves the claimed uniform local law
after averaging, since all discarded probabilities are
\(o(L^{-1/2})\). In particular all the estimates allow the
dyadic translates in (3).

### Transfer of the prime counts

We detail the change to the [relative count (6)–(8)](HECKE_LAMBDA_TRANSITION.md#counting-a-prescribed-vector)
needed for (5). Use separate types \(i=(b,j)\) of density
\(\delta_i=d_b 2^{-j}\), or simply \(i=b\) of density \(d_b\)
when \(F\) is unrestricted. Write \(j_i=j\) or \(1\) respectively.
Set \(R_i=\sum_{p\le X,\ p\in i}1/p=\delta_i L+\beta_i(X)\).
The [prime estimate and its proof](HECKE_ST_PETERSBURG.md#reciprocal-prime-sums-with-a-moving-modulus)
apply to each residual class separately, yielding
\(|\beta_i(X)|\ll(j_i+1)\delta_i\), with limits \(\beta_i\)
for fixed types. They give the half-density log-weighted prime
estimate in each odd class modulo four above \(X^{1/L^3}\),
uniformly since the occurring \(j_i\) are \(O_C(L^{1/3}+\log L)\).
Omit \(2,431\) throughout.

For a profile \(c_i\) with \(\sum j_i c_i\le A_1 L\) for fixed
\(A_1\), work on any subsequence \(c_i/L\to l_i\).
Put \(\alpha=1/3+\sum l_i\) and \(Z_0=\prod_{p\le X,b_p=0}(1+1/p)\)
over allowed primes. The count is asymptotic to
\[
 \frac{XZ_0}{2\log X}\prod_i\frac{R_i^{c_i}}{c_i!}\,
 \alpha f(\alpha)
 \prod_i\prod_{p\in i}(1+l_i/(\delta_i p))e^{-l_i/(\delta_i p)},    \tag{12}
\]
where \(f(\alpha)\) is the probability that a Poisson process of
intensity \(\alpha\,du/u\) on \((0,1]\) has point sum at most one.

Indeed draw the zero primes independently with probabilities
\(1/(p+1)\) and each labelled positive draw with weight \(1/(pR_i)\).
The Laplace transform for the normalized log product and the
Poisson collision correction in the cited proof are unchanged.
For clarity, each positive draw has transform deficit
\((\int_0^1(1-e^{-tu})du/u+o(1))/L\) at fixed \(t>0\) by partial
summation. The tail collision bound for \(p\asymp 2^j h\),
\(h>H_0\), is \(O(\sum_i(c_i/L)^2/H_0)\), and draws with
\(h\le H_0,\ j>J\) cost \(O(A_1\log(2H_0)/J)\). Splitting
into two residual classes only changes absolute constants.
For collapsed types use \(\sum_{p>H_0}p^{-2}\ll1/H_0\).
The point sum has no atom at one, and deleting any one draw
leaves the same limits. Distinguish a prime by its logarithm as
in [the count proof](HECKE_LAMBDA_TRANSITION.md#distinguishing-a-prime-by-its-logarithm).
This gives the factor
\(1/3+\sum_i\delta_i c_i/R_i\to\alpha\) before halving for the
sign. The scale of each profile still exceeds
\(X\exp(-O_{A_1}(L\log L))\) by the weighted count bound.
The aggregate discarded \(D<X^{1-1/L}\) or \(\omega(D)>L^2\)
are negligible even with \(e^{\theta T}\), by the divisor bound
below with one additional exponential moment of \(\omega\).

Write \(\alpha_\theta=1/3+a_\theta\) and
\[
 D(\theta)=\alpha_\theta f(\alpha_\theta)
   \exp\left(\sum_i\beta_i e^{b_i\theta}\right)
   \prod_i\prod_{p\in i}(1+e^{b_i\theta}/p)e^{-e^{b_i\theta}/p}.
\]
Take \(C_E(\theta)=D(\theta)/D(0)\). The series and products
converge uniformly, and summing the reciprocal estimates shows
that collapsing types gives the same function. The point sum
argument in (6) of the count proof gives positivity and continuity.

Here one needs (12) even after a local restriction on \(T\).
Under \(P_\theta^*\) the complement of
\(\sum_i j_i|c_i/L-\delta_i e^{b_i\theta}|<\epsilon\) costs
\(O_\epsilon(e^{-c_\epsilon L})\) for every fixed \(\epsilon>0\).
Use Poisson concentration on a fixed initial segment and exponential
Markov with parameter below \(\log 2\) on the weighted tail.
The upper bound from distinguishing a prime, dropping collisions
and the product cutoff, weights the Poisson masses by at most
\[
 O(1+\textstyle\sum c_i/L)\exp(O(\textstyle\sum j_i c_i/L))
\]
after removing \(XZ_0\exp(a_\theta L)/(2\log X)\).
Its second moment is bounded, so the exceptional contribution
is still exponentially small, also after division by \(P_\theta^*(F)\).
On profiles with deviation tending to zero, (12) divided by the
same common factor and the Poisson mass, including the tilt on
the count side, tends uniformly to \(D(\theta)\) by subsequences.
Indeed \(\sum c_i\log(R_i/(\delta_i L))\) tends to the indicated
series up to \(o(1)\) since \(\max j_i=o(L)\) on allowed types.
Equivalently one can take the tolerance to zero sufficiently
slowly for the exceptions to be \(o(P_\theta^*(F)/\sqrt L)\).
Normalize using the unrestricted count at zero. This proves (5),
including its uniform local error since each conditional Poisson
point has mass \(O(L^{-1/2})\).

## The tilted path estimate

### Prime boxes and a cost bound

Use the coordinate \(y(p)=\log\log p\), running up to \(L\).
For uniformly bounded nonnegative prime weights \(g_p\),
\[
 \mathbb E\prod_{p\mid D}g_p\ll \exp\left(\sum_{p\le X}
                                      (g_p-1)/p\right).             \tag{13}
\]
Here primes in the sum are allowed and the constant depends on
the bound. For \(D>\sqrt X\) distinguish a prime by \(\log p\),
bound its weighted log sum through \(X/n\) by \(O(X/n)\), and
sum \(\prod_{p\mid n}g_p/n\) over squarefree \(n\) by the Euler
product. For smaller \(D\) the reciprocal bound times \(\sqrt X\)
suffices. Use the family size \(\asymp X\) and
\(\sum 1/p=L+O(1)\). In particular under \(P_{\theta,F}\),
for a product of additional bounded factors \(h_p\ge0\), (5) gives
\[
  \mathbb E_{\theta,F}\prod_{p\mid D}h_p
  \le \exp\left(o(L)+\sum_{p\le X} e^{\theta b_p}(h_p-1)/p\right).
                                                                    \tag{14}
\]
This only drops the restriction \(F\) in the upper bound.
On any \(y\)-interval in \([0,L]\) the reciprocal masses for
\(b_p=0,1,2\) are its length times \(1/3,1/2,1/6\) respectively
up to \(O(1)\).

Set \(\tau=10^{-5}\), \(\alpha_0=\tau/10\). Freeze primes
below \(y=\alpha_0 L\) as small singletons. Use moving intervals
of ratio \(1+e^{-L^2}\) from there on. Use the left endpoint
for all tests on \(y\) on a moving interval. Replacing a
deterministic boundary by the adjacent interval endpoint in
(14) costs \(O(1)\) in the exponent. Discard \(\omega(D)>A_2 L\)
for sufficiently large fixed \(A_2\), at cost \(O(e^{-L})\)
by (14). Repeated moving intervals and boxes crossing
\(\sqrt X,X\) cost \(O(e^{-L})\) as well, including exclusion
of \(D<\sqrt X\). Indeed before weighting, counting multiples
for pairs costs \(O(Le^{-L^2}+\exp(-\exp(\alpha_0 L)))\),
and products vary by relative \(O(A_2 Le^{-L^2})\).
The remaining tilt and normalization cost \(\exp(O(L))\).
Require a moving three-cycle prime. The failure costs
\(\exp(-(1-\alpha_0)L/3+o(L))\) by (14).

Fix the residual conjugacy class and dyadic residue of each
moving prime. Modulo eight suffices without \(F\), and with \(F\)
take a power of two greater than \(8(s+B)\), using \(B=0\)
in the untranslated case, of logarithm \(o(L)\).
These data recognize contributions exceeding the target and
determine all the others. On complete retained boxes the tilt
and condition are constant. The prime measures are independent
and uniform. Use algebraic prime lifts as in the
[mixed-entry calculation](HECKE_LAMBDA_TRANSITION.md#mixed-entries-and-the-large-block),
first fixing residual representatives. One can choose uniformly
among places in the fixed unpacking field \(A_0=K(V_0)\),
\(K=\mathbb Q(U),\ U=E[2]\), then use one further lift per place.
Choose \(V_0\) as in the [grid proof](HECKE_ST_PETERSBURG_LOCAL.md#passing-to-a-grid).
The number of places over each rational prime with any given
residual representative in its class is constant **if** the
order of Frobenius in \(A_0\) is fixed. Before this last refinement
use uniform rational primes and conditional uniform places, so
the weights per lift can vary by a bounded factor. Splitting
by the full representative in \(A_0\) makes them constant.
Bases of inertia and coinvariants depend only on the residual
representative. The interval estimates for \(A_0\) with the
dyadic field give cardinality at least \(Y\exp(-O(L^2))\)
for each nonempty refined set of upper endpoint \(Y\), by
[Smith II, Theorem 8.6 and Proposition 8.7](https://arxiv.org/pdf/2207.05143v2#page=45).
Indeed degree and log discriminant are \(\exp(o(L))\), and
all quadratic subfields have fixed ramification support.
Use the exceptional-zero parameter \(\exp(\exp(\alpha_0 L/2))\).

### First space and late projections

Call positive positions (\(b_p>0\)) old below \(y=\tau L\)
and large above, putting equality in the large set. Write
\(d_o,d_l\) for the corresponding sums of \(b_p\).
By [base vanishing and the relaxed matrix](HECKE_FIXED_LAMBDA_SHA.md#the-first-random-matrix)
the first space \(F_1\) is the radical in inertia coordinates of
an alternating matrix
\[
                \begin{pmatrix}A_o&B_0\\B_0^t&D_l\end{pmatrix}.
\]
It is important that every positive prime supplies its full
\(b_p\) coordinates. Use the [two Fourier tests for this matrix](HECKE_LAMBDA_TRANSITION.md#mixed-entries-and-the-large-block)
with the following quantitative details.

1. Before fixing full representatives the rectangle \(B_0\) is
   uniform up to summed error \(O(e^{-L^4})\). For any test
   involving a moving old position use the bilinear symbol bound
   there on that position and a participating large one. The
   other entries give separate weights. In a test supported on
   small rows alone, vary one participating large prime. Its
   one or two columns test at most **two linear combinations**
   of the single-prime classes of the small rows. Take a basis
   of these combinations. They are independent by inertia, and
   their joint evaluation image over \(K\) is the full product
   of copies of \(U\), by simplicity, scalar endomorphisms and
   \(H^1(S_3,U)=0\). It remains full over the dyadic field
   since there is no trivial quotient. This gives independent
   uniform evaluations in the coinvariants, so the nonzero
   functional has zero mean in the uniform Frobenius model.
   In particular the field before adjoining roots of unity has
   **bounded degree** regardless of the number of small rows.
   With roots of unity the degree is \(\exp(o(L))\) and the
   log discriminant is at most \(\exp((\alpha_0+o(1))L)\)
   by the different bound, since the new ramification is among
   \(O(L)\) small primes. All quadratic characters factor
   through the fixed residual and dyadic quotient, by the
   same absence of a trivial quotient. Use Smith II as above
   with exceptional-zero parameter \(\exp(\exp(\tau L/2))\).
   The degree times squared log discriminant is \(o(\log Y)\)
   for each large endpoint, and the zero gap times \(\log Y\)
   grows exponentially in \(L\). The interval error is
   \(O(e^{-L^6})\) even after imposing the residue and residual
   representative. Uniform places in the compositum project
   to uniform places in \(A_0\) over a fixed prime. Changing
   a further lift over \(K\) only adds a coboundary in the
   coinvariant evaluation. Thus this argument also covers
   small rows from \(V_0\).
2. On fixing the full representatives, \(D_l\) may be replaced
   by a fresh uniform alternating matrix keeping \(A_o,B_0\),
   with summed error \(O(e^{-L^4})\). A tested internal split
   bit uses its Legendre symbol against a moving three-cycle
   prime. Otherwise use any tested large off-diagonal block.
   In both tests the symbol character is nontrivial by the
   double-coset formula recalled below. All other factors
   separate in the two variables. The fixed-field bilinear
   saving is a power of the smaller endpoint, beating both
   the reciprocal densities and the \(\exp(O(L^2))\) Fourier
   tests in either calculation.

Thus failure of full row rank costs at most \(2^{d_o-d_l}\)
plus the stated errors, averaged before the full refinement.
On full row rank use [the radical projection](HECKE_LAMBDA_TRANSITION.md#consequences-of-full-row-rank).
The radical projects isomorphically to that of a uniform alternating
form on a subspace of the large coordinates of codimension
\(r=\dim\ker A_o\le d_o\). The parity is \(T\bmod2\).
The nullity law at size \(n=d_l-r\) differs from its parity
limit by \(O(2^{-n})\) in summed masses. Indeed in the
[nullity formula](HECKE_GROWING_SHA.md#model-calculations)
the ratio to the limiting mass at \(k\le n\) of the right parity
is \(1+O(2^{k-n})\) by bounding the omitted product tails,
and the limiting first exponential moment is finite.
These first-law errors are negligible by (14), since for
\(u=e^\theta\)
\[
 \mathbb E_{\theta,F}2^{d_o-d_l}\le
 \exp\{[\tau(u/2+u^2/2)-(1-\tau)\rho_\theta]L+o(L)\},
 \qquad \rho_\theta=u/4+u^2/8.                                     \tag{15}
\]

For \(b\in[\tau L,L]\) let \(D(b)\) count large **dimensions**
at positions \(y\ge b\). Say that \(b\) works if projection
of \(F_1\) there stays injective after removing **at most one**
position. Given \(A_o,B_0\) of full row rank in the replacement
model, failure has probability at most
\[
                         O((1+L)2^{d_o-D(b)}).                     \tag{16}
\]
Indeed each projection after deletion has rank at least
\(D(b)-2-d_o\) on the subspace above. Each nonzero vector
there is in the radical with probability \(2^{1-n}\).
Use a union bound including the choice of deletion. This works
even if \(D(b)\) is small. We will combine (16) with a count of
three-cycle primes, fixed already on these boxes.

## Testing a path to an adaptive depth

For a fixed first space call \(d\ge1\) feasible if an integral
\(b\le L\) works and
\[
 b\ge 5d+0.01L,\qquad
 3i+0.002L\le y_i\le b-2d\log 2-0.002L\quad(1\le i\le d)            \tag{17}
\]
for distinct three-cycle positions, in increasing order.
Zero is always feasible. This is a decreasing family of conditions
in \(d\). We show that on the original refined boxes we can run
the alternating transitions from the **actual** first space for
its largest feasible depth with summed absolute error
\(O(e^{-L^3})\). No division by the mass of that space is meant.
Fix a deterministic witnessing cutoff and early positions for
that depth given the space and box. Late positions may also
depend on the test. In particular we never condition a higher
pairing on the actual entries of the random replacement matrix.

### Detecting a test at two arbitrary positive primes

A nonzero \(w\in\bigwedge^2 F_l\subset\bigwedge^2 F_1\)
at step \(l\le d\) can be detected by an alternating cross term
at two distinct positive late positions \(p,q\) with \(y\ge b\).
In fact the coordinate rows there span \(F_1^*\), even omitting
any one position. Contract \(w\) with a row on which contraction
is nonzero, then choose the second row outside that position.
Take the resulting functional on the two inertia spaces, using
the Weil identification of coinvariants with the dual of invariants.

Here we extend the [last two prime calculation](HECKE_CENTRAL_VALUATIONS.md#the-last-two-primes)
to residual transpositions. Recall the reduction explicitly.
Use the first \(l\) early coordinates in (17), and freeze all
other positions except \(p,q\). Partition by the square classes
of the early primes
at \(2,431,\infty\) and every positive position. The labels at
\(p,q\) are individual Legendre symbols. Keeping these indicators
inside the sums, duplicate the early variables in order by
Cauchy–Schwarz. Off the diagonals each duplication produces a
quadratic field of the paired product, split at the comparison
places. The modules after \(i\) duplications are
\(W_J=U[C_2^J]\) for subsets \(J\subseteq[i]\), with total sums
\(\pi_J\) to \(U\). Three-cycle places have zero local first
cohomology even for the paired modules by the filtration with
factors \(U\). Thus the first spaces are fixed on the remaining
labels for fixed \(p,q\), and the sums preserve the needed local
conditions. Use the [common normalized coordinates](HECKE_CENTRAL_VALUATIONS.md#coordinates-during-differencing)
for these spaces.

For precision, in a signed test specify the first space, all
previous forms and a nonzero wedge \(w\) for the next form.
Each duplication at height at least two replaces a pair of forms
by one form a level lower on the quadratic restriction of scalars,
tested on lifts orthogonal to the sum kernel, by the
[sum-and-difference identity (*)](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Include the two separate twists for the previous history tests.
After fixing lower histories, extend by zero on failed tests.
Adding a common form pulled back by total sum to every full-index
form leaves orthogonality and the separate twist tests unchanged.
The sign changes by its evaluation on \(w\). Hence every term
of the Fourier expansion has sum of projected full-index wedges
\(w\), as in [the reduction (18)](HECKE_CENTRAL_VALUATIONS.md#reducing-a-test-to-binary-lifts).
At the last duplication the sum of first forms is the pairing for
\[
 0\longrightarrow W_J\longrightarrow W_{J\cup\{l\}}
                         \longrightarrow W_J\longrightarrow0
\]
with diagonal and sum maps, by [Morgan–Smith, §8.2, (8.2)–(8.4)](https://arxiv.org/pdf/2206.13403#page=35).
The endpoint conditions agree by the labels, local vanishing and
unramified conditions. No middle Selmer space is prescribed.

The splitting group after all pairs is \(S_3\times C_2^l\)
by disjoint ramification. The decomposition groups at \(p,q\)
are \(\langle g_p\rangle,\langle g_q\rangle\) in the first
factor. Use [Smith I, §§3.1 and 5, especially (3.4) and Theorem 5.2](https://arxiv.org/pdf/2207.05674v2#page=20).
For the section from \(p\) evaluated at \(q\), one independent
symbol bit in the uniform sum occurs for each
\[
 (h,\delta)\in
 \big(\langle g_q\rangle\backslash S_3/\langle g_p\rangle\big)
                          \times C_2^l.
\]
It acts by \((h,\delta)\) from invariants at \(p\) to coinvariants
at \(q\), choosing inverse indexing if necessary. This follows
from Propositions 3.16–17 and 3.22, with every \(m_\tau=e_0=2\).
In the reverse direction changes act by the adjoint, represented
by \((h^{-1},\delta^{-1})\). Indeed in the composite of the two
decomposition fixed fields, conjugating one according to the
representative, the two Hilbert symbols at the distinguished
places are reciprocal up to factors at the unpacking set. The
approximate generators have even valuations away from that set
and their respective distinguished primes. Each such prime has
just one extension to the composite since it is inert in the
splitting field over its decomposition fixed field. The unpacking
factors are fixed on the two Smith classes by Notation 3.8.
This also follows by the class comparisons in Proposition 3.16.
There is no multiplication by the order of a decomposition group
in (3.4).

Toggle the bits for a fixed \(h\) and **all** \(\delta\).
This acts trivially on every proper subset module and the trivial
module by even multiplicity, so it preserves the cross unit
square classes too. On the full module it applies \(h\) to the
total sum and repeats the result in every coordinate. As \(h\)
varies the residual maps span
\(\operatorname{Hom}(U^{g_p},U/(g_q-1)U)\).
Indeed the binary span of \({\rm GL}_2(\mathbb F_2)\) is the
full matrix algebra by adding the identity to transvections
and multiplying matrix units. Restrict and project. The maps
are constant on double cosets. Thus a combination realizes the
chosen cross term, including when both fixed spaces are lines.

To see the change in the pairing, decompose global classes as in
[(20) of the two-prime proof](HECKE_CENTRAL_VALUATIONS.md#the-last-two-primes)
by subtracting the two ramification sections. The section inputs
are now **invariants**. The map of middle to endpoint modules
is locally split at either late prime, so these inputs lift to
invariants. Lift the fixed remainder globally as there, using the local preimages
in the exact sequence of Selmer conditions. Its
obstruction is locally zero after subtraction, and the kernel
in degree two is zero by Poitou–Tate since locally trivial dual
classes vanish on the splitting kernel by Chebotarev and then
on the finite group by its normal three-subgroup with no
invariants. Extraneous ramification is removed by kernel sections.
With the separate data fixed, all earlier spaces and endpoint
classes are unchanged by the toggle. This includes intermediate
binary spaces, evaluated at the eventual choices of the unduplicated
primes. By [Morgan–Smith, Definition 3.2 and proof of Proposition 3.5](https://arxiv.org/pdf/2103.08530v3#page=14)
the only changes come from the unramified differences of the
global lifts at \(p,q\). The local pairing reads the coinvariant
against inertia, the perfect unramified and tame pairing at an
odd good prime. For the full-index terms the change on \(x,y\)
is therefore
\[
 e_U(h\pi_J x_p,\pi_J y_q)+e_U(h\pi_J y_p,\pi_J x_q).
\]
Here pairing with an invariant makes the coinvariant choice
immaterial. Summing the selected toggles and terms gives one by
the projected wedge identity. With zero change the same computation
shows dependence only on the separate data and the symbol. Extend
by opposite values on each two-element orbit with one realized
symbol and by zero on unrealized orbits. The uniform sum vanishes.

### Accounting for the field and the square roots

Write \(n=[F':\mathbb Q]=6\cdot2^l\) for the splitting field
in the last test. All polynomial factors in \(L\) below have
fixed exponents. The different bound gives
\[
 \log|\Delta_{F'}|\ll L^{O(1)} n\exp(y_l).
\]
There is a useful improvement over estimating the number of
auxiliary places by the logarithm of the **whole** class number.
In the proof of [Smith I, Proposition 3.12](https://arxiv.org/pdf/2207.05674v2#page=16)
one needs at most \(n\) Frobenius places and generators of
\({\rm Cl}_{F'}/2\). The latter dimension is \(O(n(1+l))\).
Indeed add the \(l\) pairs to the fixed places on \(K\), including
all ramification and the dyadic and infinite places. Binary
characters of \(F'\) unramified outside the resulting set are,
by Shapiro on the Galois groups unramified outside this set,
\(H^1\) over \(K\) of the regular binary module of \(C_2^l\).
Its filtration has \(2^l\) trivial factors. Each contributes
\(O(1+l)\) by the square-class description over the **fixed**
field \(K\) (units, allowed valuations and fixed class group).
This bounds the everywhere unramified characters as required.
The same reasoning applies to any larger set containing the
ramification places. The auxiliary primes can avoid both finite
varying sets by the prime choices in the proposition.

Thus after including all frozen primes and unpacking we have
\(|\Sigma|\ll n L^{O(1)}\). In particular the binary dimension
of the character group for \(F'(\Sigma)/F'\) is \(O(n^2 L^{O(1)})\).
For a single \(W_J\) the global first cohomology unramified
outside \(\Sigma\) also has dimension \(O(n^2 L^{O(1)})\),
now by its filtration over \(\mathbb Q\) with \(O(n)\) factors
\(U\). For \(U\) restrict to \(K\) and use the square-class bound
\(O(1+|\Sigma|)\). The sum of local dimensions has the same
bound by local Euler characteristic and duality.

We spell out the two different counting estimates.

* After \(i\) duplications a variety of index set \(J\) uses
  \(O((1+L)2^{|J|})\) common binary coordinates by the inertia
  and fixed tests above. The total is \(O((1+L)4^i)\), since
  two successors keep the module and one doubles it. Subspaces,
  linear maps, history matrices and Fourier indices through any
  of the \(O(L)\) levels thus use \(L^{O(1)}16^i\) bits, even
  with the early square labels. In particular this estimate is
  independent of the still varying primes. Before duplication
  \(i\) the logarithm of the accumulated loss when raised to
  the \(2^i\)-th power is bounded by
  \(L^{O(1)}\sum_{k<i}2^{i-k}16^k\ll L^{O(1)}16^i\).
  The diagonal in that duplication costs
  \(\exp(-\tfrac12\exp(y_i))\) by the original set size.
  Since \(3>\log 16\), (17) absorbs the losses and the \(i\)
  square roots. More explicitly each diagonal after all earlier
  roots contributes at most
  \(\exp((L^{O(1)}16^i-\tfrac12 e^{y_i})/2^i)\).
  This uses subadditivity of the square root to separate
  diagonals at their own steps.
* Only at the last two primes record the Smith classes and
  [separate data of (20)–(21)](HECKE_CENTRAL_VALUATIONS.md#the-last-two-primes).
  For each module record section restrictions at \(\Sigma\),
  fixed coordinate tests, self-evaluations, evaluations of the
  fixed global space at the varying prime and the local Kummer
  subspaces for both possible other unit classes. Include the
  trivial module comparison for rational square classes. The
  lifts of the fixed remainder can be chosen once on a basis
  of the liftable subspace, and evaluated with the fixed global
  space for the middle module. The only omitted entries are
  cross evaluations, supplied by the symbol. In the nonsplit
  case the local records are in local cohomology, with the
  unramified part in coinvariants and the inertia part in
  invariants. Choosing a Frobenius lift gives these coordinates
  at an odd unramified place for the binary module. Each record
  is a vector, subspace or matrix in dimensions
  \(O(n^2 L^{O(1)})\), **per module**. The projections between
  modules are given by coordinate sums, with no arbitrary maps
  between all pairs to specify. There are \(O(3^l)\) modules
  including intermediate stages. Hence the log number of parts
  is at most \(L^{O(1)}3^l n^4\ll L^{O(1)}48^l\), including
  the classes (record Frobenius in \(F'(\Sigma)\)) and
  at most \(2^n\) symbols.

In Smith I, Theorem 5.2 the lifts used on each side restrict to
distinct places in \(A_0\subset F'(\Sigma)\), and the two intervals
are disjoint. The bound is increasing in the two unnormalized
endpoints, so it applies to all separate parts with the original
endpoints. Its prefactor has logarithm
\(O(n(|\Sigma|+\log\log(2|\Delta_{F'}|))+\log|\Delta_{F'}|)\).
After division by the original set sizes the log error including
the earlier partition losses raised to power \(2^l\) is at most
\[
        L^{O(1)}(48^l+2^l e^{y_l})-\frac{e^b}{3n+2}.                \tag{18}
\]
The two margins in (17) suffice since \(\log 96<5\) and
\(y_l+2l\log2\le b-0.002L\). Even after division of (18)
by \(2^l\) the error is doubly exponentially small.
Fourier inversion on each history now replaces the next form
by a fresh uniform alternating form times the **actual**
preceding mass. For a history of mass \(m\) and next-form space of size \(N\),
the zero frequency contributes \(m/N\) to each atom and the
other frequencies together cost at most the largest absolute
signed-test error per atom. All first spaces, histories, label
choices and next forms at the original level use only \(L^{O(1)}\) bits.
The same bound holds on summing tests, with the choices of
witnessing positions fixed separately for each test. Contract
the errors at successive levels, leaving absorbed paths fixed
and stopping at the depth specified by the first space. This
proves the asserted prefix comparison.

### Averaging the stopping error

From **any** starting dimension the model probability of still
exceeding its parity after \(d\) transitions is \(O(2^{-d})\).
For a uniform alternating matrix of size \(k\) and nullity \(r\),
\(\mathbb E 2^r=3-2^{1-k}\) by counting nonzero radical vectors.
For parity \(a=k\bmod2\),
\(\mathbb E(2^r-2^a)\le(2^k-2^a)/2\), including \(k=0,1,2\).
Use the uniform bound after one step, then contract. Once at
parity the actual path is forced too. Thus it suffices to bound
\(\mathbb E_{\theta,F}2^{-d_*}\) for the largest feasible depth
\(d_*\), calculated with the actual first space. For this bounded
cost we can use the replacement model and discard the first-law
errors already bounded. The prefix comparison itself used the
actual spaces.

Set \(c_0=\log2\), \(d=d_*+1\), and take the largest working
integer \(b\in[\lceil\tau L\rceil,\lfloor L\rfloor]\).
If none works take \(b=\lceil\tau L\rceil-1\).
Unless at the top, \(b+1\) fails. For each possible \(b,d\)
we may therefore charge (16) with \(b+1\), or use the trivial
bound at the top. Equivalently in the latter case \(D(b+1)=0\).
The factor \(2^{-d_*}\) costs \(2e^{-c_0d}\).
There are \(O(L^2)\) choices. Write \(\eta=\tau(u/2+u^2/2)\).

If \(b<5d+0.01L\), (14) bounds this contribution, up to
\(\exp(o(L))\), by
\[
           \exp\{\eta L-c_0 d-\rho_\theta(L-b)\}.
\]
The saving per \(L\) is at least
\(0.99\min(c_0/5,\rho_\theta)-\eta\).

Otherwise the early positions in (17) cannot be chosen. Taking
the \(d\) largest eligible positions below the upper cutoff shows
there is an \(i\in[1,d]\) with fewer than \(d-i+1\) three-cycle
primes in
\[
             [3i+0.002L,\ b-2d c_0-0.002L].
\]
The interval has positive length. For its count \(N_i\) use the
upper bound \(e^{(d-i-N_i)/2}\) on the indicator. This factor
depends only on the box. Combine it with (16) **before** averaging.
By (14) the resulting saving, up to \(o(L)\) in the exponent, is
at least
\[
 \begin{aligned}
 c_0d+\rho_\theta(L-b)-\eta L
       +\kappa(b-2c_0d-3i-0.004L)-(d-i)/2,\qquad
 \kappa=(1-e^{-1/2})/3 .
 \end{aligned}                                                     \tag{19}
\]
The coefficients \(c_0-2c_0\kappa-1/2\) and \(1/2-3\kappa\)
are both positive. For \(\theta\ge-1/2\) in our range,
\(\rho_\theta>0.19,\ \eta<0.00002,\ \kappa>0.131\).
Thus the saving in (19) exceeds \(0.130 L\), and the first case
also exceeds this. On other compact intervals retain \(1/2\) in (19) and shrink
the margins and \(\tau\) by a common factor \(a\in(0,1)\)
so that \(a(0.004\kappa+0.00002)<\min(\kappa,\min\rho_\theta)/2\).
All size estimates only require fixed positive margins, with
\(\alpha_0=\tau/10\). This leaves a positive saving.
Combining with (15), the exclusions and the prefix comparison
proves (6).

## Scope and evidence

This is an internal written argument for 431. It uses the
vanishing base two-Selmer group in the first matrix. The imported
symbol estimate controls separate prime subsets. The arithmetic
exponent here comes from the depth selection and averaging in
(17)–(19). The main review points are the
invariant-to-coinvariant version of the paired symbol, the distinct
costs before and after the last duplication and the local limit
given a rare exact sum in (10). No independent review, formal
verification or priority claim is made.

The existing [ordinary comparison](HECKE_CENTRAL_VALUATIONS.md#evidence)
and [group calculation](HECKE_GROWING_SHA.md#evidence-and-limits)
were rerun alongside the [finite controls for the transition](hecke-slice-profiles/replay/check_valuation_transition.py).
From the repository root with Python 3.12.3 and PARI/GP 2.15.4 run

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_growing_sha.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_valuation_transition.py
~~~

All passed, including the degree-two comparison at 431 and
544 parity and partition cases. The last check tested all 16
ordered active residual pairs (42 double cosets), the norm on
every subset at depths one through seven, 1024 choices of early
positions and depth on a grid with ties, and rational bounds on
the saving margins. For example when both Frobenius elements
are the same transposition the identity pairs a line with
itself and gives zero. A three-cycle takes it to a different
line and gives one. These finite checks do not test the
arithmetic equidistribution or the asymptotics. At fixed minimum degree \(\lambda=2\) one has
\(V=T=H=0\) by the [local argument](HECKE_FIXED_LAMBDA_SHA.md#the-local-contributions).
Thus no uniform assertion over arbitrary degree fibres is possible.

**Open question (Far upper branch).**
For the same family and conditions, prove or disprove (2) and the supercritical normal
law for fixed \(x\) with \(\theta_c x-\Lambda(\theta_c)\ge0.128\).
In the range \(\theta_c(x-x_c)<0.128\) it suffices to show
that the mass at \(V=v,F\)
with \(T<x_c L-M\sigma_{\theta_c}\), divided by
\(Z_F(\theta_c)e^{-\theta_c v}\), tends to zero as first \(L\)
and then \(M\) tend to infinity (use limsup in \(L\)).
Farther out one also needs a relative comparison on the remaining
contributing range. Even a very accurate path
law at the critical tilt alone can lose the factor \(2^H\)
on undoing the tilt. The numerical endpoint here is a proof
bound and carries no prediction of another transition.
