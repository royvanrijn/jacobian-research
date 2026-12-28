# The critical window for normalized first derivatives at 431

Assuming the strong BSD input in (1), there is a half-normal
contribution at \(x_*=\sqrt2+8/3\).
It has the predicted leading constant even though its
logarithmic cost is \(2.1620957\ldots\). We can isolate it either
by an explicit cut on the Tamagawa sum or by asking that the
tested Selmer path has already reached dimension one. Whether
it exhausts the mass at a given derivative valuation is **open**.
We compute the exact exponential cost of the undecided paths
for the depth rule in the [central valuation proof](HECKE_VALUATION_TRANSITION.md).
That cost gives a limitation even if the tested paths were known
exactly under every Tamagawa tilt. A [separate test of one
plane](#testing-one-plane-beyond-the-three-cycle-cutoff)
extends the cutoff to \(H\le0.272L\). The capped moment
(18) is still open at its stated cap. A [signed first moment](#counting-one-class-that-stops-lifting)
isolates the final drop from three without prescribing the preceding
forms. Counting every primitive class that fails to lift gives an
exponentially large error even among the remaining paths.
[Combining the seven tests](#successive-signed-moments-from-the-seven-planes)
proves one-step control below \(0.2974419\ldots L\) and extends
the cutoff in (3) to \(H\le0.3066L\). [Descending differences
at the late primes](#consecutive-lifts-and-a-wider-range-for-the-prime-test)
gives the two-height law through \((0.4083545\ldots-\epsilon)L\)
and the critical cut \(H\le0.4223L\). A [second average over exchanged
primes](#exchanging-primes-and-separating-finite-drops) bounds
pairs of late survivors, including pairs of infinite paths.
The signed difference (65) removes infinite paths exactly.
Its stronger weighted estimate (67) remains open.

## Family and statement

Use \(E=[1,-1,1,-9,-8]\), positive odd fundamental discriminants
\(D\le X\) prime to 431 with uniform probability \(\mathbb P\), and
\(L=\log\log X\). There is **no** condition on cyclotomic degree.
Write
\[
 b_p=\dim E[2]^{\operatorname{Fr}_p},\quad T=\sum_{p\mid D} b_p,\quad
 n_i=\dim_{\mathbb F_2}2^{i-1}\operatorname{Sel}_{2^\infty}
             (E_D/\mathbb Q)[2^i],\qquad n_\infty=\lim n_i .
\]
On \(\mathcal N_1=\{n_\infty=1\}\) put
\[
 H=\sum_{i\ge1}(n_i-1)/2,\qquad J=\max(\{i:n_i>1\}\cup\{0\}),
 \qquad Y=T+2H.
\]
Set \(Y=\infty\) elsewhere. By the
[parity and local formulas](HECKE_CENTRAL_VALUATIONS.md#the-family-and-its-parity)
and the [Selmer description](HECKE_GROWING_SHA.md#model-calculations),
\(n_i\equiv T\bmod 2\) and finite \(Y\) is odd.

**Corollary (Interpretation as a derivative).**
Assume [OpenAI, 25 December 2026, Theorem 1.1 and (1.1), p. 1](sources/openai-strong-elliptic-bsd-2026-12-25.pdf#page=1).
Then \(\mathcal N_1\) is exactly rank one, \(A=\Sha(E_D/\mathbb Q)[2^\infty]\)
has order \(2^{2H}\) and exponent \(2^J\) there, and
\[
 V_1=v_2\left(\frac{L'(E_D,1)}{\Omega_{E_D}\operatorname{Reg}(E_D)}\right)
     =Y\qquad\text{on }\mathcal N_1.                               \tag{1}
\]
Indeed finiteness and Kummer give the corank and elementary divisors.
Use all finite Euler factors, the full minimal real period and the
regulator for \(2[0]\) on an integral basis modulo torsion. The binary
module is unchanged by twisting and has full \(S_3\) image, so rational
torsion has odd order. The old Tamagawa factors are odd and those at
\(p\mid D\) are \(2^{b_p}\). The leading derivative has \(1!=1\).
On odd \(T\) outside \(\mathcal N_1\) the derivative vanishes. No
valuation of the raw first derivative at a rank-zero twist is used.
The rest of the argument works with \(Y\) independently of this input.

Write \(\mathbb P_\theta=e^{\theta T}\mathbb P/Z_X(\theta)\) with
\(Z_X(\theta)=\mathbb E e^{\theta T}\). Set
\[
\begin{gathered}
 \Lambda(\theta)=(e^\theta-1)/2+(e^{2\theta}-1)/6,\quad
 \Lambda'(\theta_y)=y,\quad I_T(y)=y\theta_y-\Lambda(\theta_y)
 \quad(y>0),\\
 \ell=\log 8,\qquad \theta_*=\ell/2,\qquad
 x_*=\Lambda'(\theta_*)=\sqrt2+8/3,\quad
 \sigma_*^2=L\Lambda''(\theta_*)=(\sqrt2+16/3)L,\\
 I_*=\theta_* x_*-\sqrt2-2/3,\quad
 W_v=Z_X(\theta_*)e^{-\theta_*v},\quad z_v=(v-x_*L)/\sigma_*.
\end{gathered}
\]
The [odd chain \(\Pi_1\), (6)–(7)](HECKE_GROWING_SHA.md#model-calculations)
induces the doubled group law \(\nu_1\) with
\[
 q_j=\nu_1(H=j)=8^{-j}D_j,\qquad
 D_j=\frac{\prod_{i\ge2}(1-2^{1-2i})}{\prod_{i=1}^j(1-4^{-i})}
     =D_\infty+O(4^{-j}),\qquad Q_1(t)=\sum_{j\ge0}q_j t^j .
\]
Thus \(e^{2\theta_*}=8\) cancels the group tail exactly.
The analogous cancellation in rank zero is at \(e^{2\theta_c}=2\).
For comparison, [Bhargava–Kane–Lenstra–Poonen–Rains, Theorem 3.11](https://arxiv.org/pdf/1304.3971#page=11)
weights the alternating cokernel at corank one by the reciprocal
group order relative to corank zero, up to normalization.
This is a matrix law. [Smith II, Case 2.13, Theorem 2.14 and §3.1](https://arxiv.org/pdf/2207.05143v2#page=10)
give an absolute path estimate for the favoured twist family with fixed
local conditions. Its error \(\exp(-c\sqrt{\log\log\log X})\) alone
does not control this moving conditioning.

Use the [depth \(d=d(D)\) defined below](#the-tested-depth).
On odd \(T\) write
\[
 R=\{T\text{ odd},\ n_{d+1}=1\},\qquad
 U=\{T\text{ odd},\ n_{d+1}>1\}.
\]
Thus \(R=\{\mathcal N_1,\ J\le d\}\). The constants governing
the error are given by
\[
 \kappa=(1-e^{-s})/3,\qquad s+2\kappa\log 2=\ell,\qquad
 g=0.996\kappa=0.2714474\ldots .                                   \tag{2}
\]
There is a unique positive \(s\) by strict increase. Let \(y_0\)
solve \(I_T(y_0)=I_*-g\) on \((5/6,x_*)\), so
\(y_0=3.814627\ldots\). The derivative \(I_T'(y)=\theta_y\)
is positive there.

**Theorem (Critical mass and the missing tail).**
Take odd \(v\) with \(z_v\to z\in\mathbb R\). Use any one of
\[
 B=R,\qquad B=\{T\ge y L\},\qquad B=R\cup\{T\ge y L\},
 \qquad y_0<y<x_*\ \text{fixed}.
\]
For \(Z\) standard normal with density \(\varphi\) and distribution
function \(\Phi\),
\[
 \begin{aligned}
 \mathbb P(Y=v,B\mid\mathcal N_1)&\sim W_v D_\infty\Phi(z_v),\\
 (2H/\sigma_*\mid Y=v,B)&\ \Longrightarrow\ (z-Z\mid Z\le z).
 \end{aligned}                                                      \tag{3}
\]
In fact for every fixed \(t\ge0\), without imposing \(B\),
\[
 \frac{\mathbb P(Y=v,\ 2H\le t\sigma_*\mid\mathcal N_1)}{W_v}
 \longrightarrow D_\infty\big(\Phi(z)-\Phi(z-t)\big).
\]
In particular the limit in (3) at \(v=x_*L+o(\sqrt L)\) is \(|Z|\).
One may also take \(B=\{H\le0.133L\}\) on \(\mathcal N_1\).
The full point probability has liminf at least one relative to
the first line. Each of the following is equivalent to the others.

* The same sharp mass holds without \(B\).
* The same conditional limit holds without \(B\).
* The laws of \(2H/\sigma_*\) given \(Y=v\) are tight.
* For one (equivalently every) such \(y\),
  \[
   \mathbb P(Y=v,U,T<yL)=o(W_v).                                    \tag{4}
  \]

Thus no additional comparison is needed anywhere with
\(H=o(L)\), or even throughout the stated linear interval.
An estimate of the logarithmic rate alone would leave (4) open.

**Theorem (Two branches on paths reaching one).**
Take odd \(v\) with \(v/L\to x\) and
\(0<x<x_*+0.396\). Then
\[
 -L^{-1}\log\mathbb P(Y=v,R\mid\mathcal N_1)\longrightarrow
 \begin{cases}
 I_T(x),&x\le x_*,\\
 \theta_* x-\Lambda(\theta_*),&x\ge x_* .
 \end{cases}                                                       \tag{5}
\]
Below \(x_*\), put \(\theta=\theta_{v/L}\) and
\(\sigma_\theta^2=L\Lambda''(\theta)\). The sharp equivalent is
\[
  \frac{2Z_X(\theta)e^{-\theta v}}{\sqrt{2\pi}\sigma_\theta}
       Q_1(e^{2\theta}).                                          \tag{6}
\]
The conditional group law given \(Y=v,R\) tends in total variation
to \(\nu_1(G)e^{2\theta_x H(G)}/Q_1(e^{2\theta_x})\). For \(x>x_*\)
the equivalent is \(W_vD_\infty\) and
\((T-x_*L)/\sigma_*\) is asymptotically standard normal. The rate
has matching first derivatives and second derivative dropping from
\(1/\Lambda''(\theta_*)\) to zero. The upper endpoint comes from
the depth rule. For \(0<x\le5/6\) and for \(5/6<x<x_*\) with
\(I_T(x)<g\) (up to \(x=1.76395\ldots\) from below), the subcritical
conclusions hold **without** \(R\).

## The tested depth

Use the [central proof, (16)–(18)](HECKE_VALUATION_TRANSITION.md#testing-a-path-to-an-adaptive-depth).
For precision take the grid of ratio \(1+e^{-L^2}\) starting at
2 and let \(y(p)\) be the log log of the left endpoint for \(p\).
A cutoff \(b\) works if projection of the first Selmer space to
inertia at the positive positions (\(b_p>0\)) with \(y(p)\ge b\)
is injective after deleting at most one such position.
Take the largest integer \(d\ge1\) for which an integer \(b\le L\)
works and \(d\) distinct three-cycle positions, in increasing order,
satisfy
\[
 b\ge5d+0.01L,\qquad
 3i+0.002L\le y(p_i)\le b-2d\log 2-0.002L
 \quad(1\le i\le d).                                              \tag{7}
\]
If none exists put \(d=0\). In particular \(d\le0.198L\).
The definition uses no higher pairing. Rounding the lower boundary
of the moving grid to a grid edge has no effect on the box estimates.

**Theorem (Odd path comparison and sharp stopping cost).**
Uniformly for \(0\le\theta\le\theta_*\),
\[
 \begin{split}
 \sum_{m\ {\rm odd}}
  \|\mathbb P_\theta(T=m,\mathbf n\in\cdot)
       -\mathbb P_\theta(T=m)\Pi_1\|_1
    &\le \exp(-gL+o(L)),\\
 \mathbb P_\theta(U)&=\exp(-gL+o(L)).
 \end{split}                                                       \tag{8}
\]
Here \(\mathbf n=(n_i)_{i\ge1}\) and the norm sums absolute masses.
The exponent is sharp for **stopping**, without asserting a
lower bound on the actual path discrepancy. More precisely, for
odd \(m\) with \(m/L\to y\in[5/6,x_*]\),
\[
 \mathbb P(U,T=m,n_1=3)=\exp(-(I_T(y)+g)L+o(L)).                   \tag{9}
\]
For \(m\) odd in a bounded window of tilted standard deviations the
relative order law
\[
 \mathbb P(\mathcal N_1,H=j\mid T=m)=(1+o(1))q_j
\]
holds uniformly through \(0\le j\le(g/\ell-\epsilon)L\) for any
fixed \(\epsilon>0\). The tilt cancels on this fibre.

### What changes in the tilted comparison

The following prime estimates hold uniformly for real tilts in any
fixed compact interval.
\[
 Z_X(\theta)\sim C_E(\theta)e^{L\Lambda(\theta)},\qquad
 \sigma_\theta\mathbb P_\theta(T=m)=
 \varphi((m-L\Lambda'(\theta))/\sigma_\theta)+o(1)                 \tag{10}
\]
uniformly in \(m\), with parity masses \(1/2+o(1)\).
Here \(C_E\) is the function in the
[prime count (12)](HECKE_VALUATION_TRANSITION.md#transfer-of-the-prime-counts).
We explain the extension past the earlier endpoint. Collapse to
the two types \(b=1,2\), of densities \(1/2,1/6\). The untilted
profile count (12) applies for every fixed linear bound on the
counts. After weighting, its main factor is the independent Poisson
mass with means \(Le^\theta/2,Le^{2\theta}/6\) times a common
factor. On profiles within \(L^{2/3}\) of both means the remaining
factor converges relatively and uniformly to the positive correction
there by the subsequence argument in (12). The upper bound after
(12) costs at most \(O(1+\sum c_i/L)\exp(O(\sum c_i/L))\) on
counts \(c_i\), with bounded Poisson second moment. Poisson tails
therefore allow discarding the other profiles at cost
\(o(L^{-1/2})\) on the normalized scale. Fourier inversion of the
two counts gives (10), since the first count bounds the modulus
by \(e^{-cLt^2}\) for \(|t|\le\pi\) and Taylor expansion gives the
normal transform. Sum on compact windows and enlarge them for parity.
No use is made of the exact-degree tilt in (10)–(11) of the
central proof, whose small-jump bounds would need rechecking.

Here are the precise path inputs from the
[prime boxes and first matrix](HECKE_VALUATION_TRANSITION.md#the-tilted-path-estimate).
Write \(c=\log 2,\ u=e^\theta,\ \rho=u/4+u^2/8,\ \eta=\tau(u/2+u^2/2)\).
Take any sufficiently small **fixed** \(\tau>0\), freeze below
\(\alpha L\) with \(\alpha=\tau/10\), and split old from large
at \(\tau L\). Both thresholds are below every possible early or
late test in (7). Thus \(d\) is unchanged when we decrease \(\tau\).
For a bounded product weight the divisor argument (13)–(14) there gives
\[
 \mathbb E_\theta\prod_{p\mid D} h_p
 \le \exp\left(o(L)+\sum_{p\le X}u^{b_p}(h_p-1)/p\right)
 \quad(0\le h_p\ll1).                                             \tag{11}
\]
Sum only over allowed primes. The reciprocal masses per unit of
\(y(p)\) are \(1/3,1/2,1/6\) up to bounded total errors on any
one interval.

* Exclude \(D<\sqrt X\), boundary boxes, repeated moving intervals
  and \(\omega(D)>A_0L\). The cost is \(O(e^{-K L})\) for **any**
  prescribed \(K\), by taking \(A_0\) large in (11), then using
  the \(e^{-L^2}\) mesh and the bounded tilt per factor. A box
  with no moving three-cycle has \(d=0\) and costs at most
  \(\exp(-(1-\alpha)L/3+o(L))\).
* On the remaining boxes the fixed residual types and residues
  modulo eight determine the weight and the discriminant condition.
  Use the rectangle comparison before full refinement and the
  fresh large alternating block after refinement exactly as in
  the cited proof. Their summed errors are \(O(e^{-L^4})\).
  The full-row-rank failure bound and the first nullity law
  cost \(O(2^{d_o-d_l})\) on averaging, with \(d_o,d_l\) the
  old and large dimensions. Thus the first dimension can be
  replaced by \(p_{T\bmod2}\) with cost at most
  \(\exp((\eta-(1-\tau)\rho)L+o(L))\) in addition to the exclusions.
  These bounds can retain any events specified by the original
  boxes. In particular they retain counts in intervals of \(y(p)\).
* For a given late cutoff \(b\ge\tau L\) the additional cost of
  failure is at most \(O((1+L)2^{d_o-D(b)})\) in the replacement
  model on full row rank, where \(D(b)\) counts late dimensions,
  by (16) there. This is a joint bound with **any** condition on
  three-cycle locations. The two types of weights in (11) then
  have disjoint support.
* From the **actual** first space the joint path through \(n_{d+1}\)
  can be replaced by alternating transitions up to that depth with
  summed error \(O(e^{-L^3})\). This is the prefix calculation through
  (18) there, including its transposition test. It retains the box,
  first space and hence the selected depth. No conditioning on entries
  of the replacement matrix is used. At \(d=0\) the prefix is exact.

In particular the field sizes, the separate-subset estimate
[Smith I, Theorem 5.2](https://arxiv.org/pdf/2207.05674v2#page=35)
and the margins \(3>\log 16,\ 5>\log 96\) in the prefix proof
are unchanged. The tilt is constant within each box. The small-row
prime estimates use \(2\alpha<\tau\) and the same fixed dyadic
field. This explains why the change in tilt affects (11) and the
averages, without introducing a power loss in the prefix.

### Upper bound for the stopping cost

If \(r\) is the nullity of an alternating matrix of odd size \(k\)
over \(\mathbb F_2\), then
\[
 \mathbb E(2^r-2)=1-2^{1-k}\le (2^k-2)/8 .
\]
Indeed each nonzero vector belongs to the radical with probability
\(2^{1-k}\), and the inequality is equality at \(k=1,3\).
After one step the expectation is at most one regardless of \(k\).
Hence survival above one after \(d\) steps costs \(O(8^{-d})\)
uniformly, including \(d=0\). Matching a prefix that has reached
one forces the whole remaining path. Coupling to the full chain
from the actual first dimension and then using the first law thus
bounds both quantities in (8) from above by the preceding errors
and a constant times \(\mathbb E_\theta[1_{T\ {\rm odd}}8^{-d}]\).

For this bounded cost use the replacement model. Let \(h=d+1\)
and take the largest working integer \(b\in[\lceil\tau L\rceil,L]\),
or \(\lceil\tau L\rceil-1\) if none. The failure at \(b+1\)
gives the preceding projection bound, taking \(D(b+1)=0\) at the
top. Sum over \(O(L^2)\) choices. If \(b<5h+0.01L\), (11) saves
at least
\[
  \ell h+\rho(L-b)-\eta L\ge
      (0.99\min(\ell/5,\rho)-\eta)L
\]
in the negative logarithm up to \(o(L)\).
Otherwise (7) fails for the early primes. Choosing the largest
eligible positions shows that for some \(1\le i\le h\) the count
\(N_i\) in \([3i+0.002L,b-2ch-0.002L]\) is at most \(h-i\).
Use \(e^{s(h-i-N_i)}\) to majorize the failure indicator.
Combining with the projection estimate **before** averaging gives
the saving
\[
 \begin{aligned}
 &\ell h+\rho(L-b)-\eta L+\kappa(b-2ch-3i-0.004L)-s(h-i)\\
 &\quad=(g-\eta)L+(\rho-\kappa)(L-b)
          +(\ell-2c\kappa-s)h+(s-3\kappa)i .                       \tag{12}
 \end{aligned}
\]
By (2) the coefficient of \(h\) vanishes, \(s>3\kappa\), and
\(\rho\ge3/8>\kappa\) for \(\theta\ge0\). Also
\(0.99\min(\ell/5,3/8)>g\) and \(1/3>g\).
First take \(L\) large for fixed \(\tau\), then let \(\tau\)
decrease to zero. This proves the upper estimates with \(o(L)\)
in the exponent. On any compact interval extending to negative
tilts a positive saving still holds by the [original averaging
argument](HECKE_VALUATION_TRANSITION.md#averaging-the-stopping-error)
for the **whole path discrepancy**, which allows shrinking the
margins of a separate auxiliary depth. The relative assertion in
(8) follows by (10), dividing the error by
\(\gg L^{-1/2}8^{-j}\).

### Matching lower bound with \(T\) fixed

Fix odd \(m\) with \(m/L\to y\in[5/6,x_*]\) and take
\(\theta=\theta_y\). The upper bound in (9) follows by (8) and
untilting on \(T=m\). For the reverse inequality put
\[
 a=e^{-s}/3,\quad r=\frac{0.996a}{1+2ca},\quad
 w=0.996-2cr,\qquad r=aw.
\]
To test more than \(\lfloor rL\rfloor\) layers one must have
more than \(\lfloor rL\rfloor\) three-cycle primes in
\[
        [0.002L,(1-0.002-2cr)L] .                                 \tag{13}
\]
This follows even with \(b=L\). Prescribe exactly
\(\lfloor rL\rfloor\) such primes and \(T=m\). Their joint cost
under \(\mathbb P_\theta\) is at most
\[
      \exp((\kappa w-sr)L+o(L))
\]
in reciprocal probability.

Here is a lower count establishing this scale, including the exact
lattice condition. Draw distinct primes from \(L^4<p\le X^{1/L^2}\).
Prescribe counts \(k_2=\lfloor e^{2\theta}L/6\rfloor\) for split
primes and \(k_1=m-2k_2\sim e^\theta L/2\) for transpositions.
For three-cycles take \(\lfloor rL\rfloor\) inside (13) and
\(\lfloor(1-w)L/3\rfloor\) outside. Their four reciprocal pools
have sums \(L/6,L/2,wL/3,(1-w)L/3\), respectively, up to \(o(L)\).
For each pool of sum \(M\) and count \(k\) the reciprocal sum of
unordered products is \((1+o(1))M^k/k!\), since the chance of
a collision among independent harmonic draws is at most
\(\binom{k}{2}L^{-4}/M\). The resulting product \(n=X^{O(1/L)}\)
admits \(\gg X/(n\log X)\) final primes in \((X/(2n),X/n]\)
of three-cycle type with \(np\equiv1\bmod4\). Indeed the sign
field \(\mathbb Q(\sqrt{-431})\) differs from \(\mathbb Q(i)\),
so both classes occur by the fixed-field prime estimate used in
[the count proof](HECKE_VALUATION_TRANSITION.md#transfer-of-the-prime-counts).
This last prime lies above (13) and is identifiable as the largest.
Multiply by \(e^{\theta m}/Z_X(\theta)\) and divide the count by
the family size. By Stirling and (10) the positive counts and
the exterior three-cycles have their tilted mean to \(o(L)\).
The resulting rate comes from the interior count alone.
\[
 w/3-r+r\log(3r/w)=\kappa w-sr=g-\ell r.
\]

This cost is strictly below \(g\). We may discard the exceptional
boxes and require \(n_1=3\) at the same exponential scale by the
first law with these counts retained and \(p_1(3)>0\).
Now \(d\le\lfloor rL\rfloor\) on every such box. The probability
in the prefix model of staying at three is \(8^{-d}\), since
a three-dimensional alternating matrix with nullity three is zero. The actual
summed prefix error is negligible. This proves the matching
exponent \(g\) at this \(m\) under \(\mathbb P_\theta\), giving
(9). For \(\mathbb P_\theta(U)\) choose the nearest odd \(m\)
to \(L\Lambda'(\theta)\). The argument is uniform by compactness,
or by working along converging sequences of tilts. This proves (8).

## Relative comparison after undoing the tilt

**Lemma (Weighted comparison on the tested paths).**
Let \(v=O(L)\) be positive odd, let \(\theta\le\theta_*\) vary in
a fixed compact interval, and suppose
\(\limsup(v/L-\Lambda'(\theta))<0.396\). In summed absolute
masses over \(j\ge0\), for some \(\delta>0\),
\[
 \frac{\mathbb P(Y=v,R,H=j)}{Z_X(\theta)e^{-\theta v}}
  = e^{2\theta j} q_j\,\mathbb P_\theta(T=v-2j)
       +\mathrm{error}_j,\qquad
 \sum_j|\mathrm{error}_j|\ll e^{-\delta L}.                        \tag{14}
\]
The bound holds also with each mass split by group. In particular
there is no cost \(e^{I_*L}\) on the critical scale here.

**Proof.** Choose \(0<a_0<0.198\) with \(2a_0\) strictly greater
than the limsup. Then
\[
                   \mathbb P_\theta(d<a_0L)\ll e^{-\delta_1 L}     \tag{15}
\]
for some \(\delta_1>0\). To see this take \(h=\lceil a_0L\rceil\)
and a fixed \(\beta<1\) close enough to one that
\(\beta>5a_0+0.01\) and \(\beta>(3+2c)a_0+0.004\).
Take \(b=\lfloor\beta L\rfloor\). Failure of projection costs
\(\exp((\eta-\rho(1-\beta))L+o(L))\) besides the earlier errors,
exponentially small for small \(\tau\). For each \(i\le h\) the
interval of the shortage test in (12) has length at least
\(3(h-i)+\epsilon L\) for some \(\epsilon>0\). Thus (11) with
a sufficiently small fixed negative exponential parameter on
that count bounds failure by \(O(e^{-\delta_2 L})\), uniformly
in \(i\). A union bound proves (15).

Generate a model path from the actual first space by fresh
alternating transitions, continuing indefinitely. It reaches one
almost surely on odd \(T\). The prefix comparison lets us compute
the left side of (14) in this model retaining \(J\le d\), since
the group is then fully determined. The inverse weight is
\(e^{2\theta j}\le8^j\) and \(j\le v/2\). The \(O(e^{-L^3})\)
error and the arbitrarily small box errors \(O(e^{-K L})\)
are harmless with \(K\) chosen large. On boxes without a moving
three-cycle \(d=0\) and \(R\) requires \(n_1=1,\ j=0\).

For controlling the inverse weight we need two estimates.

1. For a model starting at \(n_1=1+2k\), its probability of
   \(H=j\) is at most \(C8^{k-j}\). Indeed the next nullity
   law is bounded by an absolute multiple of \(p_1\) by the
   [finite nullity formula](HECKE_GROWING_SHA.md#model-calculations)
   (the products in its denominator are bounded below). The
   first dimension contributes \(k\) and the remaining order
   then costs at most \(Cq_{j-k}\) for \(j\ge k\).
2. On retained boxes with a moving three-cycle, for every \(\epsilon>0\)
   and \(K>0\), the actual first dimension exceeds \(\epsilon L\)
   with probability \(O_{\epsilon,K}(e^{-K L})\) under the tilt.
   Take \(\tau\) sufficiently small for this estimate.
   The old dimension exceeds \(\epsilon L/2\) with this saving by
   (11), first taking a sufficiently large fixed exponential moment
   and then shrinking \(\tau\). Always
   \(n_1\le d_o+\operatorname{nullity}(D_l)\), where \(D_l\)
   is the large principal block. Its uniform replacement has
   nullity tail \(O(2^{-\binom{\lceil\epsilon L/2\rceil}{2}})\)
   above \(\epsilon L/2\), with summed replacement error
   \(O(e^{-L^4})\). This estimate uses no full-row-rank exclusion.
   The limiting first law has the same quadratic tail.

For \(j\le a_0L\), \(J\le j\), so omitting the cut \(J\le d\)
can only matter when \(d<a_0L\). For \(j>a_0L\) one needs
\(T\le v-2a_0L\), a fixed linear deviation below the tilted
mean. Its probability is exponentially small by (10) and a
small further negative tilt. Both exceptions therefore have
exponentially small mass **before** the group weight. The same
is true of the first-law error, using small fixed \(\tau\).
Restrict first to \(n_1\le\epsilon L\). Estimate 1 costs at most
\(C8^{\epsilon L/2}\) in weighted mass for each fixed \(T\),
which fixes \(j\). Choose \(\epsilon\) small compared to the
three savings. For larger \(n_1\) use estimate 2 with
\(K>\ell\limsup(v/(2L))+1\) against the trivial weight bound.
The first-law and (15) savings can be fixed uniformly for all
sufficiently small \(\tau\) before choosing \(\epsilon\).
On boxes without a moving three-cycle discard the actual
**restricted** contribution and the ideal \(\Pi_1\) contribution
directly, since \(j=0\) for the former and \(8^jq_j\ll1\)
for the latter. This justifies both removing the cut in the
model and replacing the first dimension by \(p_1\). Splitting
by group costs no more, by positivity in the two estimates.
This proves (14).

## Evaluating the mass and testing the obstruction

By (8) at zero and (10), \(\mathbb P(\mathcal N_1)\sim1/2\).
At \(\theta_*\), (14) weights \(T=v-2j\) by \(D_j\).
Replacing \(D_j\) by \(D_\infty\) costs \(O(L^{-1/2})\)
in summed mass by (10). What remains is the critical law on
odd \(T\le v\), of mass \(\Phi(z_v)/2+o(1)\), by summing
(10) on compact windows and using tightness. Thus the factor
two from conditioning cancels, including at the boundary.
This proves (3) for \(R\) and the upper branch of (5).
For \(x<x_*\), apply (14) with \(\theta=\theta_{v/L}\).
The weights \(e^{2\theta j}q_j\) have a uniform geometric tail.
The local estimate (10) at \(v-2j\) gives (6) and the stated
group limit by dominated convergence. At \(x=x_*\) with
arbitrary \(z_v\), the right side of (14) summed at \(\theta_*\)
is bounded, and its \(j=0\) term has logarithm \(o(L)\)
by (10) tilted back from \(\theta_{v/L}\). This also proves
the rate for unbounded negative \(z_v\).

For full subcritical masses at \(x\le5/6\) use the ordinary
whole-path comparison at \(\theta_{v/L}\), whose inverse group
weight is at most \(\exp(o(L))\) for \(j\le v/2\). For \(x>5/6\)
with \(I_T(x)<g\) use (8) at zero. In either case the error is
negligible relative to (6).

In the critical window, for \(y_0<y<x_*\) use (8) at \(\theta_y\):
\[
 \mathbb P(U,T\ge yL)\le Z_X(\theta_y)e^{-\theta_y yL}
                  \mathbb P_{\theta_y}(U)
       \le e^{-(I_T(y)+g)L+o(L)}=o(W_v).                            \tag{16}
\]
On \(R,Y=v\) the part with \(T<yL\) is negligible by (3)
for \(R\). This proves the other cuts by squeezing, also for
\(H\le0.133L\) since \(x_*-0.266>y_0\). The finite-\(t\) formula follows by (3) on the latter cut,
since it includes the entire bounded window eventually.
Outside the union cut,
\(2H/\sigma_*\ge(v-yL)/\sigma_*\to\infty\). Thus tightness alone
forces the missing fraction to vanish. Conversely (4) gives
the equivalent and the full limit by (3). This proves all four
equivalences.

### What comparison of prefixes cannot decide

**Proposition (Indistinguishable prefixes).**
Given only the prime data and paths through \(n_{d+1}\), even
with the comparisons (8) under every indicated tilt, the full
critical rate is undetermined. Among continuations by admissible
alternating nullities, the lower and upper extremes of the
negative logarithmic rate are \(g\) and \(I_*\).

Indeed all continuations include \(R\) and can add at most
\(\mathbb P(U)\) at the point, giving these bounds by (3) and (8).
Keep the even paths fixed. One continuation keeps every path
in \(U\) at its last dimension forever. This gives rate \(I_*\)
and the half-normal law at the center. For another take \(m\)
nearest odd to \(5L/6\). On \(U,T=m,n_1=3\) the entire observed
path is constant at three. Put \(j=(v-m)/2\), which exceeds
\(d+1\) eventually. Stay at three through \(n_j\) and then
drop to one. The zero form and a rank-two alternating form in
dimension three realize these choices. Now \(Y=v\) on this whole
set of mass \(\exp(-gL+o(L))\) by (9), with \(H=j\) of linear
size. Changing continuations alters the tilted path norm by at
most \(2\mathbb P_\theta(U)\), so (8) still holds. These abstract continuations for each \(X\) show the limits of
the prefix information. Neither gives an arithmetic counterexample.

In fact the cutoff \(y_0\) in (16) is sharp at exponential
resolution for this information. For \(5/6\le y<y_0\) and odd
\(m\) with \(m/L\to y\), the paths in (9) with \(d<j=(v-m)/2\) can be used
in the same way. To verify the depth restriction, retain the
shortage (13) in the lower count. Then \(d\le rL\), and
\(r<0.056<(x_*-y_0)/2\). Their rate \(I_T(y)+g\) is strictly
below \(I_*\). A comparison at \(T\) near its critical tilted
mean misses these possibilities.

**Open question (Continuation of odd paths).**
Does (4) hold for the actual twists? Equivalently, writing
\(j_m=(v-m)/2\), prove or refute
\[
  \sum_{\substack{m<yL\\m\ {\rm odd}}}8^{j_m}
    \mathbb P_{\theta_*}(U,T=m,\mathcal N_1,H=j_m)=o(1).            \tag{17}
\]
A single sufficient estimate, with base **strictly below eight**,
is the following. Put \(y_1=\Lambda'(1)=e/2+e^2/3>y_0\),
\(C=\lceil 2.05L\rceil,\ B_0=31/4\). It would suffice to prove
\[
 \mathbb E_1\!\left[
    1_{U,\mathcal N_1,T<y_1 L}\, B_0^{\min(H,C)}
 \right]\le \exp(o(L)).                                            \tag{18}
\]
Indeed \(\beta=(\log B_0)/2>1\). On the missing event \(H<C\)
eventually and
\[
 T+2\beta H=\beta v-(\beta-1)T
       \ge\beta v-(\beta-1)y_1L .
\]
Thus (18) gives an upper bound with negative logarithmic rate
at least \(I_T(y_1)+\beta(x_*-y_1)>I_*+0.0009\), proving (4).
One can even allow an exponential loss of \(e^{0.0009L}\).
A stronger sufficient version drops \(\mathcal N_1\) and uses
\(\min(C,\sum_{i=1}^C(n_i-1)/2)\) on odd paths. This agrees
with the capped order on paths reaching one and uses only finitely
many layers.

For comparison the capped moment on \(R\) is at most \(e^{o(L)}\)
without any \(T\) restriction. In the prefix model on the good
boxes, estimate 1 in the proof of (14) bounds it by \(O(8^k)\)
since \(B_0<8\). Use estimate 2 with arbitrarily small \(\epsilon\)
and the cap against the exceptional first dimensions and the
prefix error. On \(R,d=0\) the weight is one. This argument
does not control (18), where the relevant path may continue
well beyond the last test.

## Testing one plane beyond the three-cycle cutoff

There is extra information about the paths in \(U\). For a test
on two classes, an early twisting prime need only have **zero
inertia on those two classes**. In particular a transposition
prime works with probability \(1/4\) for two independent uniform
rows of inertia data. We will count these primes jointly with
projection failure. A plane is a two-dimensional
subspace of the first space. In dimension three a nonzero
alternating form has a line as radical. Keeping a plane in the
radical therefore forces the whole form to vanish.

Write \(F_i\) for the space of dimension \(n_i\) in the definition
of \(Y\), \(B_i\) for its alternating lifting form, and \(V=E[2]\).
Use \(c=\log 2\) and \(\delta=10^{-5}\). On odd paths with
\(n_1\ge3\) define \(D_2\) as the greatest \(k\ge1\) for which
one working integer \(b\le L\) as in (7) satisfies
\[
 b\ge 3ck+3\delta L,\qquad
 ci+\delta L\le y(r_i)\le b-2ck-\delta L
                         \quad(1\le i\le k),                       \tag{19}
\]
where **for every plane** in \(F_1\) there must be \(k\) distinct
increasing positions \(r_i\) at which that plane has zero inertia.
They may differ between planes. Take zero when none exists and
put \(D_2=d\) if \(n_1=1\). Then \(D_2\ge d\). Define
\[
 A=\tfrac13+\tfrac e8+\tfrac{e^2}{96},\qquad
 K_2=A(1-e^{-s_2}),\qquad s_2+2cK_2=\ell,\qquad
 G_2=(1-2\delta)K_2=0.54929\ldots .                               \tag{20}
\]
The positive root is unique by monotonicity. On odd paths put
\(H^+=\sum_{i\ge1}(n_i-1)/2\), allowing infinity.

**Theorem (Plane survival and the longer cutoff).**
Under \(\mathbb P_1\), for integer \(1\le j\le C\),
\[
\begin{aligned}
 \mathbb P_1(n_1=3,H^+\ge j,\mathcal A)
 &=8^{1-j}\mathbb P_1(n_1=3,\mathcal A)
       +O(\exp(-G_2L+o(L))),                                      \tag{21}\\
 \mathbb P_1(U,H^+\ge j)
 &\le e^{o(L)}\left(8^{-j}+4^{-j}e^{-gL}+e^{-G_2L}\right).          \tag{22}
\end{aligned}
\]
Here \(\mathcal A\) can be any condition on the original prime boxes
and the marked first space, including the shortage used in (13).
The errors are absolute, uniform in this range. The last error
scale is sharp for the new **stopping event** in the sense that
\[
 \mathbb P_1(n_1=3,n_{D_2+1}=3,T<y_1L)=\exp(-G_2 L+o(L)).           \tag{23}
\]
Consequently (18) holds with \(C\) replaced by
\(\lfloor0.268L\rfloor\), even with \(H^+\) and without the
restrictions on \(T\) and \(\mathcal N_1\) inside \(U\).
The full \(C\) in (18) works on \(n_{d+1}=3,\ n_{D_2+1}=1\).
Both conclusions in (3) hold with \(B=\{H\le0.272L\}\) and
also on adjoining \(R\) to this cut. The interpretation (1)
continues to require the same strong BSD input.

### A signed test with two marked classes

We give details because a comparison of the earlier prefixes
does not imply (21). The [joint test (7)](HECKE_JOINT_PRIMARY.md#a-restricted-simultaneous-grid-test)
has a fixed list and fixed height. In [Smith I, Definition 4.19
and Theorem 6.2](https://arxiv.org/pdf/2207.05674v2#page=42)
the prefix has zero initial ramification up to torsion and (6.2)
costs at least \(3k(k+3)\) on a path of threes against a constant
times \(\log L\). A fixed third mixed moment of initial spaces,
as in [the joint moment calculation (5)](HECKE_SELMER_INVERSE.md#mixed-moments),
does not count the lifts. We instead retain actual cocycles
representing lifts, impose their relations by character orthogonality
and use the bilinear symbol estimate only at the two last primes.

On a complete refined prime box as above fix the first space and
a history of all forms before step \(k\). Take independent
\(x,y\in F_k\) and suppose (19) holds for their plane with a
working \(b\). We claim the mean of
\[
                  (-1)^{B_k(x,y)}                                 \tag{24}
\]
extended by zero off the specifications is \(O(e^{-L^4})\),
normalized by the **original** set sizes. In fact we get a
doubly exponential saving, enough to sum over \(\exp(L^{O(1)})\)
histories and labels. Choose late \(p,q\) detecting \(x\wedge y\)
as in [the two-prime test](HECKE_VALUATION_TRANSITION.md#detecting-a-test-at-two-arbitrary-positive-primes).
Freeze all but \(r_1,\ldots,r_k,p,q\). Use one place per rational
prime, splitting the bounded multiplicities of the initial lifts
into separate lists if needed. All estimates before normalization
use the original endpoints. Fix individual and pairwise labels
giving the first matrix, all pairwise Legendre symbols and the
local twist classes at \(2,431,\infty\). This is possible by
[the relaxed matrix](HECKE_FIXED_LAMBDA_SHA.md#the-first-random-matrix):
the internal bit at a split prime is a single-prime bit plus a
sum of pairwise bits. The label indicators stay inside the sums.
They do not require any loss inverse to their density.

#### Encoding lifts on one free group

Use \(S_0=\{2,431,\infty\}\). For each basis class of each
prescribed \(F_i,\ 1\le i\le k\), take a \(2^i\)-Selmer lift
and then a **global cocycle** lift one digit further, unramified
off \(S_0\) and the chosen twist primes. At the top include \(x,y\)
in the basis. Normalize by zero at a fixed element over a
three-cycle. Its action minus one is invertible at every precision.

Here are existence and multiplicity details. Local Kummer lifts
exist, so the global obstruction is locally zero in \(H^2(\mathbb Q,V)\).
By [Poitou–Tate, Morgan–Smith (3.6)](https://arxiv.org/pdf/2103.08530v3#page=13)
its kernel is dual to everywhere locally trivial \(H^1\) for \(V\).
Restriction to \(\mathbb Q(V)\) vanishes by Chebotarev, and
\(H^1(S_3,V)=0\) by the normal three-subgroup. Remove extraneous
odd good inertia by subtracting residual one-prime classes,
available with any invariant inertia by base vanishing and
[Mazur–Rubin, Lemma 3.2](https://arxiv.org/pdf/0904.3709#page=8).
These same classes show that the dimension of global residual
cohomology with the indicated ramification allowed is its fixed
dimension for \(S_0\) plus \(T\). Thus every normalized lift at
precision \(i\) has the same number of normalized global lifts
at precision \(i+1\) on this box. The first lifting multiplicity
for a prescribed element of \(F_i\) is
\(2^{n_1+\cdots+n_{i-1}}\) by the [lifting rule](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex).
Divide the count by these multiplicities for each basis element.
Test all earlier forms in order, hence their radicals. On success
the multiplicities are the specified ones, and on a failed history
there is no contribution.

One presentation must work **before** choosing the primes. Let
\(S\) contain \(S_0\), all primes of the finite grid and all
auxiliary places for the finitely many fields used below, including
every possible choice of duplicated early primes. Use the quotient
of \(G_{\mathbb Q,S}\) obtained by taking the maximal pro-two
quotient over \(\mathbb Q(V)\). All the actions and cocycles here
factor through it, by the semidirect product with the additive
module, since the image over \(\mathbb Q(V)\) is a two-group at
each finite precision. This includes the binary modules below.

This quotient is generated by a bounded list and one tame inertia
generator \(t_a\) at every \(a\in S\setminus S_0\), in the chosen
places. Indeed include lifts of \(S_3\) and lifts of generators
of the elementary abelian quotient over \(\mathbb Q(V)\) with
ramification restricted to \(S_0\), of bounded dimension by
Kummer theory. The conjugates of the added inertias and the
latter lifts generate the full elementary abelian quotient:
a binary character killing the inertias descends to the smaller
one. Apply the maximal subgroup test in finite two-groups.
Include the normalization element in the bounded list. This is
the [free presentation argument](HECKE_ARBITRARY_RANK_VISIBILITY.md)
with the extra inertias displayed.

Map a free profinite group on this list onto the quotient.
For a cocycle at precision \(i+1\), specify its values in
\((\mathbb Z/2^{i+1})^2\) on the bounded list and the chosen
twist positions, zero at **all other** inertia generators. The
values are labels by position, fixed as the prime there varies.
At each selected inertia the reduction modulo two is the
prescribed first-space coordinate. On the free group these
assignments always define a cocycle. Impose zero on relators.
This also gives the required unramifiedness elsewhere, since
there the action is unramified. Although the list of primes in
\(S\) can be very large, there are only \(L^{O(1)}\) bits of
assignments. For relators it suffices to impose finitely many
equations, by finiteness of the grid and assignments, choosing
a witness for each failure. Their number will not enter the bound.

At every support place and at \(S_0\), record the restriction of
the precision \(i\) cocycle, requiring it to represent a Kummer
class. Choose an allowed lift of this local cocycle one digit
further, once for each such record. One can match cocycles exactly
by lifting a correcting coboundary. Use a tame generator and a
Frobenius lift at good odd places. Wild inertia has zero image
in the relevant two-group. At the fixed places a bounded list
suffices by the same generator argument using finiteness of local
square classes. Choose free words above the local generators
once per prime, using \(t_a\) itself for tame inertia. The words
at a prime are independent of every other choice. At a moving
place both the local twist and the validity of the local records
are single-prime conditions after the pairwise labels are given.
All these records together still take \(L^{O(1)}\) bits.

By [Morgan–Smith, Definition 3.2 and proof of Proposition 3.5](https://arxiv.org/pdf/2103.08530v3#page=14),
the pairing is the sum of local Tate evaluations of the global
minus the allowed local lift against the second residual input.
There is no primitive term for a global cocycle lift. At every
other place the unramified classes pair trivially. In generator
coordinates the difference is a multiple of \(2^i\). Extend
the binary linear functional on residual cocycles to their
coordinate space. Using integer lifts \(\lambda\) of its coefficients,
the local sign at a difference \(z\) is exactly
\[
                   \exp(2\pi\mathrm i\,\lambda z/2^{i+1}).
\]
The coefficients can be fixed in the local labels. At a good
odd place the coefficient on Frobenius reads the Weil pairing
against the second inertia value on unramified cocycles. At
the early positions the top second input is locally zero:
its inertia is zero and the ramified Kummer condition is
transverse to the unramified one. Take the top functional zero
there. Nothing of this kind is required of the other classes.

#### Which terms can use every variable?

Call a function of fewer than all \(k+2\) variables a function
on a proper face. We will factor phases into functions of modulus
at most one on such faces and one remaining phase. On a fixed
word the free cocycle is a sum of acted-on generator values.
Each action consists of a fixed matrix times a product of
individual quadratic signs. Write each sign as \(1-2a\) with
\(a\in\{0,1\}\). Modulo \(2^{i+1}\) at most \(i\) variables
can enter from signs, and at most one more from the generator
value, which at an inertia generator includes the indicator
that the prime was selected. This argument for finite words
applies simultaneously to profinite words by taking approximations
in the finitely many finite semidirect products involved. Evaluating
at the local word of a moving prime allows one further variable,
the prime itself.

In particular every relator value is an **additive** sum on proper
faces, even at \(i=k\). So is every local equality imposed modulo
\(2^i\), since that precision allows only \(i-1\) signs. All
earlier pairing phases factor on proper faces too. Expand all
equality indicators by normalized additive character sums. This
costs one in total absolute coefficient per equality, regardless
of the number of relators. Earlier pairing bits use the analogous
binary expansion. We have thus eliminated the lifting conditions
without assuming anything about how the successful subset varies.

For (24) a term using all the variables at \(q\) must use
the inertia generator of \(p\) and one sign from each early
position. Indeed the only other possible generator values are
at early positions, and those of the first input are even there.
Terms at fixed places miss a variable, and the term at \(p\)
has the reversed description. Only the Frobenius word is relevant,
since the inertia word is the generator itself. In particular the
mixed term has coefficient \(2^k\) and uses just residual values.
This explains the need for zero inertia on both marked classes.

Apply Cauchy–Schwarz successively duplicating the early variables
in increasing order. At each step discard bounded factors missing
that variable before squaring. Keep the labels of each \(r_i\)
at \(p,q\) inside every duplication, so at the end the paired
products are squares there. A proper face missing a late variable
can be kept to the end as a separate weight. After the \(k\)
duplications the only joint phase left is the mixed difference
just described. No assertion that all vertices of a doubled
box lift is used.

#### Evaluating the mixed difference

Off the diagonals write \(\chi_i\) for the additive binary
character of \(r_i r_i'\), and set
\[
 M=V\otimes\mathbb F_2[C_2^k],\qquad
 \Gamma=S_3\times C_2^k,\qquad n=|\Gamma|=6\cdot2^k .
\]
Use the regular action of the paired characters, with standard
generators \(u_i\) of \(C_2^k\). Let \(P\) extract the coefficient
of \(\prod_i(u_i-1)\) in the square-zero variables \(u_i-1\).
On the free group take the \(M\)-cocycle \(f_p\) given by
\(x_p\otimes1\) on \(t_p\), zero on all other generators. Then
the contribution from \(p\) at \(q\) in the mixed difference is
\[
                  e_V(P f_p(\operatorname{Fr}_q),y_q).             \tag{25}
\]
Indeed an occurrence of \(t_p\) in the word with preceding word
\(w\) contributes the residual action of \(w\) times
\(\prod_i\chi_i(w)\) after differencing the \(k\) signs and
dividing by \(2^k\) modulo two. For an inverse letter include
that inverse in \(w\). This product is exactly the coefficient
extracted from \(\prod_i(1+\chi_i(w)(u_i-1))\).
Here \(P\) carries Frobenius coinvariants to residual
coinvariants since all paired characters split at \(q\). The
free word is fixed throughout, even when the cocycle on it has
not been required to descend.
Add (25) with \(p,q\) reversed.

The free cocycle need not descend. To compare it to a genuine
one use the [unpacking argument](HECKE_VALUATION_TRANSITION.md#accounting-for-the-field-and-the-square-roots)
for the splitting field \(F'\) of \(\Gamma\), with an unpacking
set \(\Sigma\) containing \(S_0\), the fixed initial unpacking
set and the early pairs. It has \(O(nL^{O(1)})\) places and can
avoid both late lists by [Smith I, proof of Proposition 3.12](https://arxiv.org/pdf/2207.05674v2#page=16).
The dimension bound for the binary class group in that argument
uses only the paired ramification, irrespective of residual type.
The fields are independent by disjoint new ramification.

Take a representative of Smith's ramification section at \(p\)
on \(x_p\otimes1\), which is invariant there. Its pullback and
\(f_p\) agree on every generator except possibly the bounded list
and inertias in \(\Sigma\). Partition the \(p\)-list by the values
on these exceptions, costing \(O(n^2 L^{O(1)})\) bits. **Within
each part the difference is one fixed free cocycle**, since the
action on \(M\) is now fixed. Its evaluation in (25) is a
\(q\)-only weight. Do the same in reverse. This is why the
presentation was chosen for the whole grid, including all
auxiliary places, and why no bound on its total size is needed.

Now partition by the two Smith classes, also within this bit
bound by the square-class calculation for \(F'(\Sigma)\).
By [Smith I, Propositions 3.16–17 and 3.22, (3.4)](https://arxiv.org/pdf/2207.05674v2#page=20),
the symbol changes the two section evaluations by a residual
map and its adjoint for each double coset, with a separate
bit for each \(\gamma\in C_2^k\). Toggle all \(\gamma\) for a
chosen residual representative \(h\). The group norm equals
\(\prod_i(u_i-1)\), so (25) and its reverse together change by
\[
             e_V(hx_p,y_q)+e_V(hy_p,x_q).
\]
As in the [transposition calculation](HECKE_VALUATION_TRANSITION.md#detecting-a-test-at-two-arbitrary-positive-primes)
these maps span all maps from invariants to coinvariants. Our
choice of \(p,q\) gives a toggle changing the sign. Thus the
uniform symbol sum is zero.

By [Smith I, Theorem 5.2](https://arxiv.org/pdf/2207.05674v2#page=35)
the log error before taking \(2^k\)-th roots is at most
\[
 L^{O(1)}(n^2+n e^{y(r_k)})-e^b/(3n+2).
\]
Here \(\log|\Delta_{F'}|\ll L^{O(1)} n e^{y(r_k)}\).
The original lift lists use distinct primes in \(F'(\Sigma)\)
and the late intervals are disjoint. Separate bounded complex
weights are allowed by integration of subset indicators for
their real and imaginary parts. The log cost includes all
partitions and the original prime densities. The upper constraints
in (19) absorb both positive terms with linear margins on the
log scale. A diagonal at step \(i\) costs at most
\(\exp(-e^{y(r_i)}/2)\) before \(i\) square roots, so the lower
constraint absorbs it as well. This proves (24) with the claimed
saving, including the sum over all original specifications.

### Counting early positions for a plane

We prove
\[
  \mathbb E_1[1_{n_1\ge3,\ T\ {\rm odd}}8^{-D_2}]
                 \le \exp(-G_2L+o(L)).                             \tag{26}
\]
For the first matrix one can now retain boxes without moving
three-cycles, provided there is a moving transposition. In the
test of an internal split bit use the Legendre symbol against
that transposition. Even if the cross block is tested too, its
linear functional cannot cancel the Legendre character. In the
double-coset formula the latter has all coefficients one, whereas
the cross coefficients at \(1,a,a^2\) for a three-cycle \(a\)
sum to zero because \(1+a+a^2=0\) on \(V\). The coefficients
are constant on double cosets. Every other factor separates in
these two primes. This proves the fresh alternating block estimate
with the same errors by [the mixed-entry proof](HECKE_LAMBDA_TRANSITION.md#mixed-entries-and-the-large-block).
The cost of no moving transposition is at most
\(\exp(-(1-\alpha)eL/2+o(L))\) by (11). The rectangle argument is
unchanged. Both this exclusion and row-rank failure have rates
strictly above \(G_2\) for small \(\tau\).

Set \(h=D_2+1\) and choose \(b\) as in the proof of (12),
using \(\tau<\delta\). If \(b<3ch+3\delta L\), projection
failure at \(b+1\) and \(8^{-D_2}\) save at least
\((1-3\delta)\min(\ell/(3c),\rho)L-\eta L+o(L)\).
Otherwise some plane fails the early test. For some \(i\le h\)
it has at most \(h-i\) eligible positions in
\[
                  [ci+\delta L,\ b-2ch-\delta L].                 \tag{27}
\]
The greedy test used in (12) applies since the right endpoints
agree and the left endpoints increase.

Here is the simultaneous cost of these failures. On full row
rank in the replacement model the large projection of the first
space is the radical of a uniform alternating form on a subspace
of dimension \(N\ge d_l-d_o\). Count an ordered basis of the
offending plane and a nonzero vector witnessing late projection
failure after deleting at most one position. At the top, with
no late positions, any nonzero vector suffices. The last vector
is either one of three combinations or gives a third independent
vector. An independent tuple of length \(a\in\{2,3\}\) in the subspace
is in the radical with probability \(2^{-aN+a(a+1)/2}\) by
counting matrix entries. For the upper bound sum instead over
all tuples in the full large coordinate space, including dependent
tuples, with this same multiplier. Thus it suffices to take
independent uniform **draws** there at a cost \(O(2^{3d_o})\).
The specified nonzero linear combination vanishes at the late
coordinates with probability at most \(4\cdot2^{-D(b+1)}\)
for each deletion. Independently across the positions of (27),
the first two draws both vanish with probability \(4^{-b_p}\).
This is independent of the late test even when the witnessing
vector is in the plane.

Majorize the shortage by \(\exp(s_2(h-i-N_i))\) with \(N_i\)
the eligible count. After averaging the draws, each prime in
(27) has factor \(1-(1-e^{-s_2})4^{-b_p}\). Thus (11) gives
exactly \(K_2\) per unit length in the saving. The old factor
\(2^{3d_o}\) costs \(O(\tau L)\) in the logarithm. Including
\(8^{-D_2}\), the lower bound for the saving up to
\(O(\tau L)+o(L)\) is
\[
 \begin{aligned}
 &\ell h+\rho(L-b)+K_2(b-2ch-ci-2\delta L)-s_2(h-i)\\
 &\qquad=G_2 L+(\rho-K_2)(L-b)+(s_2-cK_2)i .
 \end{aligned}
\]
Both remaining coefficients are positive. Sum over the polynomially
many choices and let \(\tau\) decrease to zero. This proves (26).

### Surviving vectors and the accumulated order

Write \(X(n)=2^n-2\), \(a(n)=(n-1)/2\) for odd \(n\). On any
specified history through \(F_i\) with \(i\le D_2\), test for
\(v\ne0\) to be in the next radical by averaging the characters
\((-1)^{B_i(v,w)}\) over \(w\in F_i\). Exactly two terms are
trivial. Thus with \(n=n_i\), \(r=n_{i+1}\) the transition
identities in mass are
\[
 \mathbb E[X(r)]=2^{-n} X(n),\qquad
 4^{a(n)}\mathbb E[X(r)]=X(n)/2.                                  \tag{28}
\]
The expectation notation means the preceding mass times the
right hand side, up to the summed error of (24). It does not
mean a relative estimate on a rare history. In particular the
chance in mass of staying at three is \(1/8\). The aggregate
errors remain negligible against any \(\exp(O(L^2))\) weights
below, since the boxes have \(O(L)\) primes and steps. For first
dimensions \(n_1>\epsilon L\) use the large-block argument in
(14), now with the transposition variant, and discard them with
any prescribed exponential saving on retained boxes. As before
take \(\tau\) sufficiently small. In bounds with \(X(n_1)\)
or \(8^{a(n_1)}\) one can thus pay \(\exp(O(\epsilon L))\) and
finally send \(\epsilon\) to zero. For (21), (22) and (29) we discard boxes without a moving
transposition in **probability**.

For \(n_1=3\) the event \(H^+\ge j\) is exactly \(n_j=3\).
Apply (28) for \(j-1\) steps when \(j-1\le D_2\). Otherwise
both the predicted mass and the actual survival are bounded in
mass by \(8^{-D_2}\) times starting mass, up to the same errors.
This proves (21) by (26). In particular the averaged count of
ordered independent residual pairs in \(F_j\) on this stratum is
42 times the left side of (21). Each such pair has exactly
\(2^{6(j-1)}\) ordered lifts to \(2^j\)-Selmer, since all
dimensions through \(j\) then equal three. More generally (28) gives
\[
     \mathbb P_1(T\ {\rm odd},n_{D_2+1}>1)
                       \le \exp(-G_2 L+o(L))                       \tag{29}
\]
by contraction by at least eight above one. The argument retains
any original box and first-space conditions.

For paths in \(U\) reaching one by \(D_2\), put
\(H_d=\sum_{i\le d}a(n_i)\). If \(n_{d+1}=3\), the remaining
duration has geometric survival in mass by (28). Hence the
contribution to \(\mathbb P_1(H^+\ge j,U)\) here is at most
\(O(8^{-j})\) times the prefix moment of \(8^{H_d}\).
That moment is \(\exp(o(L))\) on retained boxes with the first
dimension truncated. Indeed in the full alternating chain
\(H_d\) is bounded by the eventual order, and estimate 1 in
(14) bounds the weighted mass at each possible order by
\(O(8^{a(n_1)})\). For the truncated prefix moment sum up to
the deterministic \(O(L^2)\) bound for \(H_d\), using the
geometric tail of the eventual order beyond that bound.
The prefix comparison through \(d\) allows this weight.
The same reasoning, summing over at most \(O(L)\) further
durations with weight \(8\) per step, bounds the full \(8^{H^+}\)
moment on this part by \(\exp(o(L))\) on the truncated boxes.
For a capped moment one may discard larger first dimensions
against the cap. For this full cap we also keep the boxes
without a moving transposition. When a three-cycle moves the original large block
works. Otherwise \(d=0\) and this part already requires \(n_1=3\),
so no first-dimension estimate is needed. The test (24) itself
requires neither type of moving prime. The initial geometric box
exclusions can be made arbitrarily small against the cap.

For \(n_{d+1}\ge5\) use a different estimate. In a uniform
alternating transition from \(n\ge5\), the expected number of
ordered independent triples in the radical is
\(\prod_{i=0}^2(2^n-2^i)2^{-3n+6}\le64\). Consequently
\[
 4^{a(n)}\mathbb E[X(r)1_{r\ge5}]
 \le 4^{a(n)}\frac{64}{31\cdot28}\le X(n)/8 .
\]
Through \(d\) this gives a factor \(8^{-d}\) for the weighted
moment with terminal factor \(X(n_{d+1})1_{n_{d+1}\ge5}\).
Its average costs at most \(\exp(-gL+o(L))\) by the bound
for \(\mathbb E_1[1_{T\ {\rm odd}}8^{-d}]\) in (12).
Thereafter use the second identity of (28) up to the last step
before reaching one. On that step \(4^{a(n)}\le X(n)\) for
\(n\ge3\), so summing over the possible last steps costs a
bounded geometric series. Markov's inequality at base four
and (29) prove (22).

### Sharpness of the plane stopping estimate

To prove (23) put
\[
 a=A e^{-s_2},\qquad r=\frac{(1-2\delta)a}{1+2ca},\qquad
 w=1-2\delta-2cr,\qquad r=aw.
\]
Use the interval \([\delta L,(1-\delta-2cr)L]\).
Having only \(\lfloor rL\rfloor\) eligible primes there for
even one plane forces \(D_2\le\lfloor rL\rfloor\).
We detail the lower count to account for the randomness of the
plane itself.

First forbid all primes below \(\tau L\) in the \(y\) coordinate
with \(0<\tau<\delta\). In the replacement model the entire first
matrix is now uniform alternating up to the summed error on boxes with a
transposition.
For odd \(T\to\infty\), \(n_1=3\) has probability bounded below,
and conditional on it the first space is uniform. Choose the
first two members of a uniform basis there. They are two uniform
draws in the ambient space conditioned on independence. Before
this conditioning each prime of type \(b=0,1,2\) is eligible
independently with probability \(p_b=4^{-b}\).

Use the lower count of (13) with the following pools. Per unit
length the three tilted means are
\(\lambda_b=1/3,e/2,e^2/6\), respectively. Inside the interval
take counts within \(O(1)\) of
\[
    wL\lambda_b p_b e^{-s_2},\qquad wL\lambda_b(1-p_b)
\]
for eligible and ineligible primes of each type. Round the
eligible total to \(\lfloor rL\rfloor\) and omit empty pools.
Outside the interval and above the lower cutoff take counts
within \(O(1)\) of \((1-w-\tau)L\lambda_b\), leaving the marks
free. Adjust the outside transposition count by at most one for
parity. There are linearly many such transpositions. The two
draws are independent as vectors with probability \(1-o(1)\)
already on these unrestricted coordinates, so imposing linear
independence loses no exponential factor. Also \(T<y_1 L\)
with linear slack because the eligible positive means decreased.

For clarity, the count is of twists **times** the probability
of the indicated marks. Use primes up to \(X^{1/L^2}\), then
one final three-cycle as in (13). For each interior type the
ordinary reciprocal factor \(M^k/k!\) is multiplied by the
binomial probability of the two marks, giving the product of
the two factorial factors with masses \(Mp_b,M(1-p_b)\).
The collision bound and final prime estimate are unchanged.
By Stirling the cost under the tilt, divided by \(L\), is
\[
 \tau\sum_b\lambda_b+
 w\sum_b\lambda_b p_b(1-e^{-s_2}-s_2 e^{-s_2})+o(1)
 =\tau\sum_b\lambda_b+G_2-\ell r+o(1).
\]
The lower count can be used for the entire box event specified
by the counts and first space, without imposing its auxiliary
product bounds in the comparison. Existence of one suitable
plane is at least as likely as success for the random pair.
The replacement error is negligible. Staying at three through
\(D_2\) costs at most \(\ell rL\) in negative log probability
in the comparison by (28). Letting \(\tau\) decrease to zero
gives (23), with (29) for the other direction.

### Consequences for the missing moment

For example, (21) retains exactly \(\lfloor rL\rfloor\) primes
in (13) with \(r\) as in the original lower count. Under the
unit tilt one can also retain \(T\) at the nearest odd integer
to \(y_1L\). The joint starting mass with \(n_1=3\) is at least
\(\exp(-(g-\ell r)L+o(L))\) by that count. Dividing (21) gives
relative geometric survival through
\(j\le ((G_2-g)/\ell+r-\epsilon)L\) for any fixed
\(\epsilon>0\). This gives an averaged continuation conditional on the
shortage that forced the earlier stop.

Summing (22) against \(B_0^j\) up to \(0.268L\) gives the
claimed capped moment because
\[
  0.268\log B_0<G_2,\qquad 0.268\log(B_0/4)<g .
\]
For the point mass use (22) directly. Write
\(\Delta=I_*-x_*+\Lambda(1)\). A missing point with
\(H=j\le0.272L\) and \(T<y_1L\) has
\(j\ge (x_*-y_1)L/2+o(L)\).
Undoing the unit tilt and dividing by \(W_v\) costs
\(\exp(\Delta L+2j+o(L))\). Each of the three terms is
exponentially negligible, since
\[
 \Delta<\min\left\{(\ell-2)(x_*-y_1)/2,\
                 g-(2-\log4)0.272,\ G_2-2(0.272)\right\}.
\]
Sum over \(j\) and use (16) with \(y=y_1\) for the rest.
On \(R\) the excluded part is negligible by tightness in (3).
This proves the longer cut.

In particular the remaining part of (17) can be restricted to
\(j_m>0.272L\) and the union of
\[
 \{n_{D_2+1}>1\},\qquad
 \{n_{d+1}\ge5,\ n_{D_2+1}=1\}.                                   \tag{30}
\]
Indeed the other part of \(U\) satisfies the full capped moment
by the dimension-three argument above. Use \(y=y_1\) in (17).
For \(n_1=3\) only the first event in (30) matters. The positive
rate in (23) still leaves a large gap to (18) at \(C\).
The six ordered bases of one binary plane test the same
event. The fixed-height companion laws give no uniform error on
the longer interval.

### A limit even with perfect comparisons for each plane

It would still be insufficient to make every test (24) exact
at **every** height allowed by (19), even allowing different
depths for the seven planes in a space of dimension three.
In fact grant fresh uniform forms on every odd path through
\[
             k_0=\lfloor(1-3\delta)L/(3c)\rfloor .
\]
This covers all such tests by \(b\le L\). Keep the actual prime
and first-space distribution. At the largest odd \(m<y_1L\),
the unit tilt gives starting mass \(\gg L^{-1/2}\) with \(n_1=3\)
by (10) and the first law. A fraction \(8^{-k_0}\) still have
dimension three after all these steps. Continue just these paths
to stay at three through \(n_C\), then drop to one. They are in
\(U\) and alone give a lower bound for the left side of (18) of
\[
 \exp\big((2.05\log B_0-1+3\delta)L+o(L)\big).
\]
The same construction at the odd integer nearest \(5L/6\),
now dropping after \(j_m\) instead of \(C\), gives point mass
at least \(\exp(-(1-3\delta)L+o(L))\) under \(\mathbb P\),
since \(j_m>k_0\) eventually. This is exponentially larger
than \(W_v\). Both changes can be made in one abstract model.
They preserve the ordered lift counts through the tested layers.
They give no counterexample for twists. They show that a proof
must control later lifts even if all the comparisons on (19)
are granted without error.

## Counting one class that stops lifting

There is an exact first moment for the part of (17) starting at
three. The obstruction to lifting the marked class itself gives
a **signed** count. The sign matters even if one keeps only the
first event in (30).

Write \(S_i=\operatorname{Sel}_{2^i}(E_D/\mathbb Q)\), \(S_0=0\)
in this section, and \(r(x)=2^{i-1}x\in F_i\) for \(x\in S_i\).
The residual space is \(S_1=F_1\). Use the binary obstruction
\[
 O_i:S_i\longrightarrow S_1^\vee,\qquad
 O_i(x)(w)=\langle x,w\rangle_{\rm CT}
\]
with \(1/2\) read as one. In particular \(w\) needs no chosen
higher lift. Put
\[
 \epsilon(r)=1-2\,1_{r=0},\qquad
 N_i(W)=\sum_{x\in S_i}\epsilon(r(x))\,1_{O_i(x)|_W\ne0}
 \quad(W\subseteq S_1).
\]

**Theorem (A first moment for the final drop).**
On \(n_1=3\), for every \(j\ge1\),
\[
 \begin{aligned}
 N_j(S_1)
 &=\#\{x\in S_j:r(x)\notin F_{j+1}\}\\
 &=6\cdot8^{j-1}1_{H^+=j}.                                        \tag{31}
 \end{aligned}
\]
Thus for odd \(m<yL\) with \(j_m=(v-m)/2\ge1\), the \(n_1=3\)
summand in (17) is exactly
\[
 \frac43\,\mathbb E_{\theta_*}
    [1_{n_1=3,T=m,\,d<j_m}N_{j_m}(S_1)] .                           \tag{32}
\]
More generally, if \(n_{a+1}=3\) for \(a\ge0\), set
\(W=F_{a+1}\), \(H_a=\sum_{i\le a}(n_i-1)/2\) and
\(\lambda=H^+-H_a\). For \(s\ge1\),
\[
 N_{a+s}(W)=6|S_a|8^{s-1}1_{\lambda=s}.
                                                                    \tag{33}
\]
For example on \(n_{d+1}=3\) use \(a=d\), \(s=j_m-H_d\).
When \(s>0\) the corresponding integrand \(8^{j_m}1_{H^+=j_m}\)
equals \((4/3)2^{H_d-d}N_{d+s}(F_{d+1})\), since
\(|S_d|=2^{d+2H_d}\). It vanishes when \(s\le0\).

**Proof.** There is no rational two-torsion. The torsion inclusions
identify \(S_{i-1}\) with the kernel of \(r\) on \(S_i\), by exactness
and the Kummer conditions as in the
[lifting rule](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex).
In particular \(|S_i|=2^{n_i}|S_{i-1}|\). Apply
[Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
to multiplication by two from \(E_D[2^{i+1}]\) to \(E_D[2^i]\),
with the usual Kummer conditions and the principal polarization.
The left kernel is \(2S_{i+1}\) and the right kernel is
\(2^i S_{i+1}=F_{i+1}\). The restriction to \(S_{i-1}\) in the
first input is the preceding pairing, since both are induced on
the images in \(\Sha\). Hence
\[
 O_i(S_{i-1})=F_i^\perp,\qquad
 O_i(x)|_{F_i}=B_i(r(x),\cdot).
                                                                    \tag{34}
\]
The first equality follows by taking annihilators, including
\(i=1\). This is the higher pairing in
[Smith I, Definition 4.11 and (4.6)](https://arxiv.org/pdf/2207.05674v2#page=29).
In particular the obstruction on \(F_i\) detects whether **some**
lift of \(r(x)\) continues. The full obstruction detects whether
\(x\) continues.

Take \(i=a+s\). Until the drop \(F_i=W\), so all lifts of a
residual vector agree on \(W\). At the drop \(B_i\) has radical
a line. The six residual vectors outside it have
\(|S_{i-1}|=|S_a|8^{s-1}\) lifts each, all with positive sign.
Before the drop there is no obstruction on \(W\), including
on a path staying at three forever. After the drop \(F_i\)
is a line and \(F_{i+1}=F_i\). By (34) the two fibres over
this line have identical multisets of functionals on \(S_1\).
Their signs are opposite. This proves (33) and (31). On the
support of (31), membership in \(U\) is exactly \(d<j\), giving
(32). No finiteness assumption on \(\Sha\) enters.

### A sum of local signs with no preceding forms specified

Here is a version that uses only nontrivial characters on
independent residual inputs. On any odd path define
\[
 \begin{split}
 M_i&=\sum_{x\in S_i}\epsilon(r(x))=|S_i|-2|S_{i-1}|,\\
 P_i&=\sum_{\substack{x\in S_i\\r(x)\ne0}}
          \ \sum_{w\in S_1\setminus\langle r(x)\rangle}
                     (-1)^{O_i(x)(w)} .
 \end{split}
\]
Then
\[
 P_i=M_{i+1}-M_i,\qquad
 N_i(F_{a+1})=(7M_i-P_i)/8\quad(i>a,\ n_{a+1}=3).                  \tag{35}
\]
Indeed for fixed \(r\ne0\) in \(F_i\), summing on the fibre of
\(r\) kills every \(w\notin F_i\) by (34). For \(w\in F_i\)
it gives \(|S_{i-1}|(-1)^{B_i(r,w)}\). Summing over \(w\)
and removing \(0,r\) by alternation gives
\[
 P_i=|S_{i-1}|\big[2^{n_i}(2^{n_{i+1}}-1)-2(2^{n_i}-1)\big].
\]
This proves the difference formula. For \(i=a+s\) in (33) we
have \(M_i=6|S_a|8^{s-1}1_{\lambda\ge s}\), giving the second
formula. One check on the dimension restriction is the path
\(5,5,1,\ldots\). There \(8M_1-M_2=8\cdot30-32\cdot30<0\).

To count \(P_i\) directly, take one normalized global cocycle at
precision \(i+1\) whose reduction is Selmer at precision \(i\).
For each independent residual test \(w\), use the product of the
local signs of the differences from Kummer lifts against \(w\).
Divide by the number of global lifts per class, \(2^{b_0+T}\)
where \(b_0\) is the dimension of residual cohomology unramified
outside \(2,431,\infty\). Use the same ramification restriction,
three-cycle normalization and local formula as in
[the free presentation](#encoding-lifts-on-one-free-group).
Thus one imposes the relations at precision \(i+1\) and the
Selmer conditions at precision \(i\) only. There is no division by
\(|S_{i-1}|\) and no need to specify earlier forms. The factor
\(|S_{i-1}|\) in (35) is precisely what this count retains.

Call a plane testable at \(i\) if it alone meets (19) with a
working \(b\). Write \(P_i^{\rm bad}\) for the part of \(P_i\)
where \(\langle r(x),w\rangle\) is untestable. With
\[
 \mathcal B_v=\{n_1=3,\ T<y_1 L,\ j_T>0.272L\},
\]
the entire \(n_1=3\) part of (17) at \(y=y_1\) equals
\[
 \frac16\mathbb E_{\theta_*}\!\left[1_{\mathcal B_v}
       \left(7\sum_{i<j_T}P_i^{\rm bad}-P_{j_T}^{\rm bad}\right)\right]
       +o(1).                                                      \tag{36}
\]
Here and below sums over heights start at one. Indeed the shorter
part is negligible by (3) on the longer cut and (16), and on
\(\mathcal B_v\) we have \(j_T>d\). Telescope (35) from \(M_1=6\)
in (32). The constant term costs \(7\mathbb P_{\theta_*}(\mathcal B_v)=o(1)\)
by (10). For each tested pair, the fibre sum vanishes unless both
inputs survive, in which case \(F_i=S_1\). Its multiplicity is then
\(8^{i-1}\) and (24) applies on the zero history. This use of
(24) is only to discard the tested terms. All weights cost
\(\exp(O(L))\) since \(j_T\le C\) eventually. The initial geometric
box exceptions can be made smaller than this with arbitrary
exponential margin. In particular (36) asks for one signed
average, with neither a supremum over histories nor a uniform
relative estimate on individual boxes.

There is also a single sufficient estimate independent of \(v\).
Set \(t=B_0/8=31/32\) and \(\mathcal A=\{n_1=3,T<y_1L\}\). Then
\[
 \mathbb E_1\!\left[1_{\mathcal A}
       \sum_{i<C}(t^i-t^C)P_i^{\rm bad}\right]\le e^{o(L)}           \tag{37}
\]
is equivalent to the stronger capped bound
\(\mathbb E_1[1_{\mathcal A}B_0^{\min(H^+,C)}]\le e^{o(L)}\).
In fact on \(n_1=3\) one has the exact identity
\[
 B_0^{\min(H^+,C)}
 =1+\frac{B_0-1}{1-t}
   \left(1-t^C+\frac16\sum_{i<C}(t^i-t^C)P_i\right).
\]
Expand the left side in survival indicators, replace each by
\(M_j/(6\cdot8^{j-1})\) and telescope. The tested terms again have
negligible mean. Thus an **upper** bound suffices in (37).
For instance, on this stratum a sufficient bound at each \(i<C\)
would be \(\mathbb E_1[1_{\mathcal A}P_i]\le
\mathbb E_1[1_{\mathcal A}M_i]/31\). By (35) the means of \(M_i\)
would grow by at most \(32/31\) per step, leaving \(O(C)\) in
the capped moment. On survival the ratio \(P_i/(7M_i)\) is
the average of the 42 ordered independent signs. The sufficient
bias is therefore \(1/217\) in the aggregate over survivors.
The signed sum in (37) itself requires no survivor selection.

### Why counting only primitive failed lifts is too large

On \(n_1=3\) put
\[
 A_j=\#\{x\in S_j:r(x)\ne0,\ O_j(x)\ne0\}.
\]
Suppose the drop was at \(h<j\). There is just one nonzero
residual vector left. On its fibre \(O_j\) is uniform on the
four functionals killing the surviving line, by (34). Hence
\[
 A_j=\tfrac34 |S_{j-1}|=\tfrac38\,2^j4^h .                         \tag{38}
\]
For \(h=1,j=2\) this gives six false witnesses and six cancelling
classes over zero. In fact no nonnegative function of the single
pair \((r(x),O_j(x))\) can universally select the drop for
\(j\ge2\) in the abstract three-dimensional model. Every nonzero
\(r\) and nonzero functional killing it occurs after an earlier
drop with surviving line \(\langle r\rangle\), and these include
all true witnesses. The pairs with zero functional or zero vector
at the drop also occur after an earlier drop.

**Proposition (False witnesses on the remaining twists).**
In the critical window, even on the first event in (30),
\[
 \mathbb E_{\theta_*}\!\left[
    1_{\mathcal B_v,\, n_{D_2+1}=3,\, H^+<j_T}\, A_{j_T}\right]
      \ \ge\ \exp(0.036L)                                         \tag{39}
\]
for all sufficiently large \(X\). This is a lower bound for
actual twists using the same arithmetic comparison (24).
Every twist counted here contributes zero to (32).

**Proof.** Write \(c=\log 2\). The factor \(2^{j_T}\) in (38)
changes the tilt from \(\theta_*\) to \(c\), with multiplier
\[
 2^{v/2}Z_X(c)/Z_X(\theta_*)=\exp((\gamma+o(1))L),\qquad
 \gamma=c x_*/2+1-\sqrt2-2/3 .
\]
Under \(\mathbb P_c\) arrange for one plane to fail (19) at
\(k=\lceil0.32L\rceil\) while another passes at \(k\). Then
\(D_2<k\), and the second plane can force a drop at \(D_2+1\).

Here are the first-space costs in detail. Use odd \(T\) in
\([2.3L,2.4L]\), so \(j_T>0.8L\) eventually. At the tilt \(c\)
the prime intensities for \(b_p=0,1,2\) are
\((1/3,1,2/3)\) per unit of \(y(p)\). For fixed small
\(0<\tau<\delta\), exclude primes below \(\tau L\) in this
coordinate and require the indicated counts to within \(O(1)\)
of their means on a fixed fine partition of \([\tau L,L]\).
Include the endpoints \(\delta,0.01,0.53,0.56,0.98\) in the
partition after dividing by \(L\). The cost is at most
\(2\tau L+o(L)\) in negative log probability by the
[lower count for (13)](#matching-lower-bound-with-t-fixed).
Indeed each type and interval gives the same reciprocal factorial
factor, with the sum of omitted means \(2\tau L\). Use one last
three-cycle above \(X^{1/L^2}\) as there, and round the
transposition count for parity. This puts \(T/L\) near
\((1-\tau)7/3\). Use the resulting box event without the
auxiliary product restrictions of that lower count.

There are moving transpositions and three-cycles, and no old
positions. In the first-matrix replacement \(n_1=3\) has probability
bounded below. Draw an ordered basis \(u,v',w'\) of its uniform
space. As in the [proof of (23)](#sharpness-of-the-plane-stopping-estimate),
these are three independent uniform draws conditioned on linear
independence. Take planes \(P=\langle u,v'\rangle\) and
\(Q=\langle u,w'\rangle\). At each transposition with
\(y(p)/L\in[\delta,0.56]\) forbid the one row \((0,0,1)\).
Before conditioning, this costs at most
\(0.56L\log(8/7)+o(L)\) in negative log probability.
The eligibility probabilities there become \(1/7\) for \(P\)
and \(2/7\) for \(Q\). The other prime types are unaffected.
Thus throughout this interval the two respective intensities
of eligible positions are
\[
  1/3+1/7+(2/3)/16=29/56,\qquad
  1/3+2/7+(2/3)/16=37/56 .
\]
The independent rows concentrate about these means on all the
fixed intervals. Above \(0.98L\) there are linearly many untouched
transpositions. Their rows give injectivity even after any one
deletion with probability \(1-o(1)\), by a union bound over
deletions and the seven nonzero combinations. This also supplies
linear independence for the conditioning.

The entire early interval for \(P\) at \(k\) lies inside
\([\delta L,0.56L]\), even with \(b=L\), and
\(0.56(29/56)<0.32\). For \(Q\) take \(b=\lfloor0.98L\rfloor\).
It meets the first constraint in (19) and its upper endpoint
exceeds \(0.53L\). For \(1\le i\le k\) there are at least
\(k-i+1\) eligible positions in \([ci+0.01L,0.53L]\) with
probability \(1-o(1)\), since
\[
   (37/56)(0.52-cz)>0.32-z\qquad(0\le z\le0.32)
\]
with uniform slack. A sufficiently fine fixed partition suffices
by rounding the left endpoints up. Greedy choice from the right
gives (19). Existence of such a pair of planes costs no more than
success for this random basis. The summed first-matrix replacement
and geometric box errors are negligible at this scale.

Now choose a successful \(Q\) by first-space data alone and write
\(D_2=l<k\). Through \(l\) the zero forms have mass \(8^{-l}\)
times starting mass up to the summed errors of (24), by the
seven nontrivial characters of the space of alternating forms.
At \(l+1\), on this history, the single sign for \(Q\) has
negligible mean by (24), since its positions work at every
smaller positive depth too. A negative sign forces the drop.
The comparison retains all the imposed box and first-space
conditions and applies at \(c\) since the tilt is constant on
each box. Thus we get at least half the surviving mass up to the
same negligible errors with \(h=l+1\). These paths lie in \(U\)
and \(n_{D_2+1}=3\). Multiplying by \(4^h\) in (38) leaves
\(4^{l+1}8^{-l}=4\cdot2^{-l}\ge4\cdot2^{-k}\).
The lower limit of the logarithm in (39) divided by \(L\) is
therefore at least
\[
 \gamma-0.32c-0.56\log(8/7)>0.036
\]
on letting \(\tau\) decrease to zero. This proves (39).

The subtraction over zero in (31) removes this entire contribution
before averaging. The unresolved arithmetic step on \(n_1=3\)
is cancellation in (36), or the sufficient upper bound (37).
The local sign representation alone supplies no such estimate
on untestable planes. Formula (33) also covers paths already
at three just after the prefix. Paths still at five or more
there require further control in (30).

## Successive signed moments from the seven planes

Write \(\mu_i=\mathbb E_1[1_{\mathcal A}M_i]\) for the event in
(37). For \(b\ge1\) the proposed block bound is exactly
\[
 \mu_{i+b}\le(32/31)^b\mu_i
 \quad\Longleftrightarrow\quad
 \mathbb P_1(\mathcal A,H^+\ge i+b)
 \le (4/31)^b\mathbb P_1(\mathcal A,H^+\ge i).                     \tag{40}
\]
Indeed \(M_i=6\cdot8^{i-1}1_{H^+\ge i}\) here. On a survivor
there are six copies of each of seven characters. For a nonzero
form precisely four characters are negative, so the sum of the
42 signs is \(-6\), against \(42\) for the zero form. Thus the
one-step bias is \((8p-1)/7\) for conditional survival probability
\(p\). Products of signs at one height are again characters.
Any gain from a block must control the probability of *consecutive
zero forms*, with the survivor weights updated at each step.
In fact the ratio \(\mu_{i+b}/\mu_i\), when defined, is \(8^b\) times
the conditional probability of this event. Iterating (40)
on a progression with fixed spacing \(b\) suffices for (37)
since \(0\le M_{i+r}\le8^rM_i\) for \(0\le r<b\) on this stratum.

We can continue after the first missing character. Five available
characters always contain the three nonzero characters of a binary
plane in the character group. This still gives two bits of control
on the zero form. A single remaining character gives one. The
cost of losing these bits must be counted jointly, since one
prime can serve all seven tests.

Use \(c,\delta\) from (19) and define
\[
 \xi=\tfrac13+\tfrac e{16}+\tfrac{e^2}{384},\qquad
 \nu=\tfrac e{16}+\tfrac{e^2}{128},\qquad \xi+\nu=A .
\]
For \(g=1,2,3\) in order put \(p_g=2^{g-1}\), \(\beta_g>0\) and
\[
 \begin{split}
 k_g&=\xi e^{-\sum_{l<g}\beta_l}(1-e^{-\beta_g})
       +p_g\nu(1-e^{-\beta_g/p_g}),\qquad \beta_g+2ck_g=c,\\
 \Gamma_m&=(1-2\delta)\sum_{g=1}^m k_g,\qquad
 \alpha_0=\Gamma_3/\ell=0.2974419\ldots .                          \tag{41}
 \end{split}
\]
Each equation is strictly increasing from zero to infinity in
its new variable. The three rates are \(0.2324419\ldots\),
\(0.4375703\ldots\), \(0.6185130\ldots\), respectively.

**Theorem (Successive moments and the joint shortage).**
For the actual twists, uniformly for \(0\le N<C\),
\[
 \left|\mu_{N+1}/6-\mathbb P_1(\mathcal A)\right|
 \le\sum_{m=1}^3 \exp(mcN-\Gamma_m L+o(L)).                        \tag{42}
\]
For each fixed \(\epsilon>0\), (40) holds for all sufficiently
large \(X\) whenever \(i+b-1\le(\alpha_0-\epsilon)L\).
Even \(b=1\) works, with exponentially small absolute bias.
On all odd paths, for \(1\le j\le C\),
\[
 \mathbb P_1(U,H^+\ge j)\le e^{o(L)}
 \left(8^{-j}+e^{-\Gamma_3 L}\right).                               \tag{43}
\]
Consequently (37) holds with any integer cap up to
\((\Gamma_3/\log B_0)L=0.3020536\ldots L\), with the same cap
in both weights. The corresponding (18) holds even with \(H^+\)
and no \(T\) restriction inside \(U\). Both conclusions in (3)
hold with \(B=\{H\le0.3066L\}\) or its union with \(R\).
The full range \(i+b\le C\) of (40) for some fixed \(b\) remains
open. The threshold \(\alpha_0\) is sharp for deductions from
the individual test means (24) and the given first-space law alone,
in the sense proved below.

### Three depths for one three-space

Fix a three-space \(W\subseteq F_1\). Order its seven individual
depths under (19) increasingly, with zero for an impossible test.
Let \(R_1(W),R_2(W),R_3(W)\) be entries **one, three and seven**
in this order. The largest working cutoff works for every
feasible test, and feasibility persists downwards. Each depth is
at least \(D_2\).

Suppose \(F_{a+1}=W\) with \(a\le D_2\). For \(N\ge0\), the
mass staying at three for \(N\) more steps is bounded by the
starting mass times
\[
            2^{-\sum_{g=1}^3\min(N,R_g(W)-a)}.                    \tag{44}
\]
As in (28) this is a bound in mass on specified boxes, first
spaces and histories, with negligible summed errors for \(O(L)\)
steps. Indeed, the seven planes correspond to the seven nonzero
elements of \(\bigwedge^2 W\) by wedging any ordered basis.
Through \(R_1\), Fourier inversion gives the exact factor \(1/8\)
up to the errors of (24). Through \(R_2\) at least five tests
remain. Any five contain \(u,v,u+v\) with \(u,v\) independent,
since a set with no such triple is disjoint from its translate
by any member. The indicator that the form kills both \(u,v\)
is the average of the trivial and three tested characters. It
bounds the zero indicator from above. Through \(R_3\) average
the trivial character and one tested character. Afterwards use one. Apply these inequalities
on the history of zero forms since entry into \(W\), then iterate.
No independence between steps is assumed.

### Counting the three shortages together

For \(1\le m\le3\) we claim
\[
 \mathbb E_1\left[1_{T\ {\rm odd}}
  \max_{\substack{W\subseteq F_1\\\dim W=3}}
       2^{-\sum_{g\le m}R_g(W)}\right]
       \le \exp(-\Gamma_m L+o(L)),                                 \tag{45}
\]
with empty maximum zero. Use the first-matrix comparison of
(26). The exclusions there have rates above \(\Gamma_3\), since
\(e/2,\rho=e/4+e^2/8>\Gamma_3\) and \(\tau\) can be arbitrarily
small. Write \(B\) for the largest working integer cutoff as in
(12). Count an ordered basis of \(W\) and a vector witnessing
projection failure at \(B+1\), allowing one deletion. The vector
is one of seven combinations or is independent. As for (26),
for \(a'=3,4\) independent vectors the radical probability in
dimension \(n\) is \(2^{-a'n+a'(a'+1)/2}\) when \(n\ge a'\),
and there are no such tuples otherwise. Bounding the tuple sum
by unrestricted draws in all large coordinates costs
\(O(2^{4d_o})\), hence \(O(\tau L)+o(L)\) in the exponent by
(11). The late vanishing condition costs \(2^{-D(B+1)}\) up
to polynomial factors. It uses disjoint positions from all early
counts. Thus it contributes \(\rho(L-B)\) to the saving.
At the top use any nonzero vector and zero late dimensions.
If there is no working cutoff above \(\tau L\), take
\(B=\lceil\tau L\rceil-1\) as in (12).

Under the independent draws a prime gives \(b_p\) uniform binary
rows of length three. All zero rows serve every plane. Nonzero
rows spanning one line serve just its kernel plane. Rank two
serves none. The respective probabilities for all planes and
for a specified single plane are \(8^{-b_p}\) and
\((2^{b_p}-1)8^{-b_p}\). Summing against \(1/3,e/2,e^2/6\)
gives \(\xi,\nu\). These are the coefficients in the exponent
of (11) after averaging over the rows.

Sum over the orderings and \(h_g=R_g+1\) for \(g\le m\).
If \(B<6\delta L\) the late saving alone suffices. Otherwise
split the first \(2^m-1\) planes into consecutive groups of
sizes \(1,2,4\) up to \(m\). All planes of group \(g\) fail
at \(h_g\). For the initial groups with \(3ch_g+3\delta L\le B\),
choose for each plane \(P\) a witness \(i_P\le h_g\) as in
(27). Write \(w_g=\beta_g/p_g\). Majorize its shortage indicator
by
\[
 \exp\{w_g(h_g-i_P-N_P)\},\qquad
 N_P=\#\{\text{eligible positions in }
 [\delta L+c i_P,B-2ch_g-\delta L]\}.
\]
There are only polynomially many choices. First compute the
saving from the counts with all left endpoints extended to
\(\delta L\). On a common row the weight is the exponential of
minus the sum of the active \(\beta_g\). The right endpoints are
nested, so telescoping \(1-e^{-\sum \beta_g}\) in group order and
adding the single-plane contributions gives exactly
\[
                 \sum_g k_g(B-2ch_g-2\delta L)
\]
up to \(o(L)\), summed over the initial groups. Restoring one
left endpoint loses at most \(c i_P A(1-e^{-w_g})\) since any
other weights are at most one. This is covered by \(w_g i_P\)
as \(cA<1\). Including the depth weight in (45), each such
group therefore saves, up to \(O(1)\),
\[
 ch_g-\beta_g h_g+k_g(B-2ch_g-2\delta L)=k_g(B-2\delta L).
\]
Each remaining group already saves \(ch_g>(B-3\delta L)/3\),
at least \(k_g(B-2\delta L)\) since \(k_g<1/4\) and \(B\ge6\delta L\).
Add the late saving and use \(\rho>\sum k_g\). Letting \(\tau\)
decrease to zero proves (45).

### From the joint count to the moment

On \(\mathcal A\) take \(W=F_1\), \(a=0\). Through \(N\le R_1\)
the scaled survival in (42) agrees with starting mass up to the
summed errors. If exactly \(m>0\) of the depths are below \(N\),
(44) gives the upper multiplier \(2^{mN-\sum_{g\le m}R_g}\)
after scaling by \(8^N\). This is at least one, so also bounds
the absolute discrepancy. Equation (45) proves (42). The minimum
of \(\Gamma_m/(mc)\) is at three, and
\(\mathbb P_1(\mathcal A)\) is bounded below by (10) and the
first law. This proves (40) in the stated range and the bias
bound by (35).

For (43), use the same truncation of \(n_1\) as in (28).
First discard \(n_{D_2+1}\ge5\). While the dimension remains
at least five, (28) contracts \(X(n)\) by at least 32 per step.
The expectation of \(1_{T\ {\rm odd},\,n_1\ge5}32^{-D_2}\)
is \(O(e^{-(\Gamma_3+\eta_0)L})\) for some \(\eta_0>0\).
Indeed repeat (26) with shortage parameter 2 and depth cost
\(5c\). Now \(K=A(1-e^{-2})\) satisfies \(5c>2+2cK\),
\(2>cK\), and \((1-2\delta)K>\Gamma_3\). The geometric
failure saves at least \((1-3\delta)\min(5/3,\rho)L\) before
the old-coordinate loss. This proves the claimed discard after
taking the first-dimension truncation sufficiently small.

Paths in \(U\) reaching one by \(D_2\) contribute at most
\(e^{o(L)}(8^{-j}+4^{-j}e^{-gL})\) by the proof of (22), with
\(g\) from (2). For the others now left, take \(a=d\) if
\(n_{d+1}=3\), otherwise take the first \(a>d\) with
\(n_{a+1}=3\). Thus \(a\le D_2\). Put \(W=F_{a+1}\). Apply
(44) with \(N=\max(0,j-1-H_a)\). This bounds the required
survival even when \(H^+=\infty\).

If \(a=d\), the prefix moment of \(8^{H_a}\) costs \(e^{o(L)}\)
as in (22). If \(a>d\), the proof there through \(d\), followed
by (28) up to \(a\), bounds the moment of \(4^{H_a}\) on these
histories by \(e^{o(L)}8^{-d}2^{-(a-d)}\) times first-space
mass, up to negligible summed errors. These estimates hold
before averaging the first spaces, with \(e^{O(\epsilon L)}\)
for a truncation \(n_1\le\epsilon L\) and then \(\epsilon\downarrow0\).
When none of the three depths is below \(a+N\), use \(8^{-N}\)
for \(a=d\) and \(4^{-N}\) otherwise. Averaging gives the same
two terms as for paths reaching one by \(D_2\).

If \(m\ge1\) depths are below \(a+N\), the multiplier in (44)
is at most
\[
 2^{-(3-m)(j-1)}\,2^{(3-m)H_a+ma}\,2^{-\sum_{g\le m}R_g(W)} .
\]
Since \(H_a\ge a\), the middle factor is at most \(8^{H_a}\)
and also at most \(4^{H_a}2^a\). Thus either prefix estimate
pays for it. Take the maximum in (45) before averaging. Sum
over \(a\), and use \(g>\Gamma_1\). This gives an upper bound of
\[
 e^{o(L)}\left(8^{-j}+\sum_{m=1}^3
              2^{-(3-m)j}e^{-\Gamma_m L}\right).
\]
Since \(\Gamma_m\ge m\Gamma_3/3\), each summand is bounded by
the larger of \(8^{-j}\) and \(e^{-\Gamma_3 L}\). This proves (43).

For the capped moment on \(\mathcal A\) sum (42) against
\((B_0/8)^N\) using survival indicators. For (18) sum (43)
against \(B_0^j\). In both estimates the limiting cap coefficient is
\(\min_m\Gamma_m/(\log B_0-(3-m)c)=\Gamma_3/\log B_0\).
For the point mass use (43) in place of (22) in the
[point estimate](#consequences-for-the-missing-moment).
With \(\Delta=I_*-x_*+\Lambda(1)\) the needed inequalities are
\[
 \Delta<(\ell-2)(x_*-y_1)/2,\qquad
 \Delta+2(0.3066)<\Gamma_3.
\]
This proves the longer cut and restricts (17) at \(y_1\) to
\(j_m>0.3066L\). The same restriction may be used in (36).

### Sharpness for individual plane tests

Keep the actual distribution of the prime boxes and first spaces.
We construct abstract alternating continuations satisfying every
available zero-mean test (24) exactly, even conditional on that
data and each preceding history of positive mass. For every fixed
\(b\ge1\) and \(N/L\to\alpha>\alpha_0\) with \(N+b<C\), the
ratio \(\mu_{N+1+b}/\mu_{N+1}\) in this model tends to \(8^b\).
In particular no fixed block can remove the obstruction using
only those tests. This also makes the shorter cap coefficient
\(\Gamma_3/\log B_0\) sharp for that information.

Here is the first-space event needed for the construction.
In the character group choose a flag
\(0=V_0\subset V_1\subset V_2\subset V_3=\bigwedge^2 F_1\)
with \(\dim V_g=g\) on \(n_1=3\). Group \(g\) consists of the
\(p_g\) planes in \(V_g\setminus V_{g-1}\), using the wedge
identification. Write \(D_*=1-2\delta\). Choose \(z_g\) in
reverse order \(3,2,1\) by setting \(l_g=D_*-2cz_g\) and
\[
 z_g=\int_0^{l_g}
 \left(\xi\exp\left(-\sum_{r:\,x\le l_r}\beta_r\right)
                   +\nu e^{-w_g}\right)\,dx .                     \tag{46}
\]
Concretely, set \(l_4=0\). On \((l_{g+1},l_g]\) the common
intensity is \(u_g=\xi e^{-\sum_{r\le g}\beta_r}\). If \(Z\)
is its integrated mass already assigned up to \(l_{g+1}\),
solve
\[
 z_g=\frac{Z-u_gl_{g+1}+(u_g+\nu e^{-w_g})D_*}
            {1+2c(u_g+\nu e^{-w_g})}.
\]
The three \(z_g\) in increasing order are in
\((0.220,0.221),(0.231,0.232),(0.239,0.240)\). This verifies
the assumed nesting and \(z_3<\alpha_0\).

With \(x=y(p)/L-\delta\), require for each plane of group \(g\)
at most \(\lfloor z_g L\rfloor\) eligible primes in \([0,l_g]\).
Even with the largest possible cutoff \(L\) its test then fails
above \(\lfloor z_g L\rfloor\). The event inside \(\mathcal A\)
that **some** flag meets these bounds has probability at least
\[
           \exp\left(-(\Gamma_3-c\textstyle\sum_g z_g)L+o(L)\right).
                                                                    \tag{47}
\]
Indeed use the lower count for (23) with a uniform ordered basis
of the three-space, hence a flag. Before conditioning the three
draws on independence, mark each prime by its row pattern. Partition
at the endpoints \(0,l_3,l_2,l_1\). On \(0\le x\le l_1\)
multiply each tilted mean for all-zero rows by
\(\exp(-\sum_{g:\,x\le l_g}\beta_g)\). For rows serving a single plane
of group \(g\), multiply by \(e^{-w_g}\) on \([0,l_g]\). Leave
all other means unchanged above the exclusion \(y(p)<\tau L\).
Round counts down separately by type, interval and mark. Equation
(46) gives the required upper counts. Adjust parity outside the
intervals. Linearly many unmodified transpositions there give
independence with probability \(1-o(1)\). Positive means for
\(b_p>0\) have decreased with linear slack in \(T<y_1L\).

For each type and interval the multinomial mark probabilities
split its reciprocal factorial factor into one per mark as in
(23). The final three-cycle is outside the intervals. A mean
\(\lambda L\) changed by a factor \(e^{-t}\) costs
\(\lambda(1-e^{-t}-te^{-t})L+o(L)\) in negative log probability.
Summing the first two terms by nesting, and the last by (46),
gives the rate
\[
 \sum_g k_g l_g-\sum_g \beta_g z_g
     =\Gamma_3-c\sum_g z_g .
\]
As in (23), use the first-matrix comparison on the entire marked
box event. The excluded bottom interval costs \(O(\tau L)\)
in the exponent, and \(\tau\) can decrease to zero. This proves
(47).

Select one such flag on the event in (47). Use fresh uniform
forms up to step \(\lfloor z_1L\rfloor\). At each subsequent
step \(k\) still at three take a uniform form annihilating
\(V_g\) for the largest \(g\) with \(k>\lfloor z_gL\rfloor\).
Every tested character lies outside \(V_g\), so its mean is
zero. This also respects the uniform prefix through \(d\).
Off the event use fresh uniform forms, and at dimension one
use the unique form. After the last threshold the conditional
probability of having stayed at three is exactly
\(2^{-\sum_g\lfloor z_g L\rfloor}\), unchanged at all later
steps. One may force a drop after \(C\) without affecting any
test. Thus for \(\alpha>\alpha_0\) this part of \(\mu_{N+1}\)
is at least \(6\exp((\ell\alpha-\Gamma_3)L+o(L))\) and grows
by \(8^b\) over the block. The complement contributes \(O(1)\).
For a cap \(\lfloor\alpha L\rfloor\le C\) with
\(\alpha>\Gamma_3/\log B_0\), these same paths give a capped
moment at least \(\exp((\alpha\log B_0-\Gamma_3)L+o(L))\).
This gives no counterexample for actual twists
in the range of (37).

### Why an upper limit on the height matters

Without a height limit (40) is false even for actual twists.
Take \(D=6041=7\cdot863\equiv1\bmod4\). For
\(f(x)=4x^3-3x^2-34x-31\) the roots modulo 7 and 863 are
respectively \(5\) and \(12,195,441\). Thus \(T=3\), and
[the local injection (2)](HECKE_FIXED_LAMBDA_SHA.md#the-local-contributions)
gives \(n_1\le3\). On \(Y^2=D^3 f(x/D)\) the points
\[
 (72492,36493681),\qquad (1922764,5325843119),\qquad
 (30646,7297129)
\]
are independent modulo two. Indeed use the
[cubic Kummer coordinates](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
\(x-D\alpha\) with \(f(\alpha)=0\), after dividing \(Y\) by two.
At the simple roots \(D\alpha\equiv1,38,62\) modulo \(13,47,83\)
respectively the three rows of nonsquare bits are \(010,001,100\).
All entries are units. Hence these classes span the first space
and lift to every height by Kummer. This twist belongs to
\(\mathcal A\) for all sufficiently large \(X\). For fixed such
\(X\) the family is finite, so eventually only paths staying at
three forever contribute to \(\mu_i\), and the ratio is \(8^b\).
The one twist has negligible mass against every \(8^{O(L)}\)
weight as \(X\) grows.

## Consecutive lifts and a wider range for the prime test

On \(n_1=n_i=3\), \(i\ge2\), two consecutive forms vanish
starting at \(i\) exactly when \(4:S_{i+2}\to S_i\) is onto.
One alternating matrix modulo four records the obstruction.
If the low digit is zero, the high digit is the next lifting
form. If the low digit is nonzero, a random change of lift basis
already makes the high digit uniform.

We prove a relative law for this event beyond (41), even on
the shortage in (47). The arithmetic gain comes from descending
**differences** at the late primes. This keeps the discriminant
in the off-diagonal term of a high moment. In particular we can
use early primes all the way up to \(b-\delta L\) in place of
\(b-2ck-\delta L\). The field used for cancellation varies with
the paired early primes. We do not obtain a fixed governing field
for the original twists.

Use \(\theta=1\) or \(1.016\), \(u=e^\theta\), and set
\[
 \begin{split}
 \xi_\theta&=1/3+u/16+u^2/384,\qquad
 \nu_\theta=u/16+u^2/128,\qquad D_*=1-2\delta,\\
 K_m(\theta)&=D_*\left[\xi_\theta(1-2^{-m})+
        \nu_\theta\sum_{g=1}^m p_g(1-2^{-1/p_g})\right],
                  \qquad p_g=2^{g-1}.                             \tag{48}
 \end{split}
\]
At unit tilt the three rates are \(0.3750364\ldots\),
\(0.6389847\ldots\), \(0.8491494\ldots\).
Write \(\alpha_1=K_3(1)/\ell=0.4083545\ldots\).

**Theorem (Consecutive lifts and the critical cut).**
For the actual twists, (42) holds with \(K_m(1)\) in place of
\(\Gamma_m\). In particular (40) holds when
\(i+b-1\le(\alpha_1-\epsilon)L\) for any fixed \(\epsilon>0\).
Under \(\mathbb P_1\) on \(\mathcal A\), given \(n_i=3\),
the probability of \(B_i=0\) followed by \(B_{i+1}=0\) is
\[
             \frac{1+O(e^{-\eta L})}{64}
      \qquad (i+1\le(\alpha_1-\epsilon)L).                          \tag{49}
\]
Here \(\eta>0\) can depend on \(\epsilon\). This estimate still
holds on additionally conditioning on the flag event of (47) if
\(i+1\le0.338L\), for some absolute \(\eta>0\).
For \(i\ge2\) all 64 matrices in the random lift basis below
have the same estimate, with the same two ranges. More generally
for \(1\le b\le i\) each matrix (51) has conditional probability
\(8^{-b}(1+O(e^{-\eta L}))\) in the corresponding range with
\(i+b-1\) replacing \(i+1\), even for growing \(b\).

On **all** odd paths and for either tilt, uniformly for \(1\le j\le C\),
\[
 \mathbb P_\theta(T\ {\rm odd},H^+\ge j)
 \le e^{o(L)}(8^{-j}+e^{-K_3(\theta)L}).                            \tag{50}
\]
Thus (37) and the stronger form of (18) with \(H^+\) and no
\(T\) restriction in \(U\) hold through cap
\(\lfloor K_3(1)L/\log B_0\rfloor\), of coefficient
\(0.4146859\ldots\). Both conclusions in (3) hold with
\(B=\{H\le0.4223L\}\), also in union with \(R\).
The interpretation (1) retains its hypothesis. The unrestricted
point estimate remains open.

### A single obstruction and its primitive characters

Even after an earlier drop, on \(n_i=3\) the event is one
lifting condition. With \(O_{i,b}:S_i\to S_b^\vee\) given by
the pairing for multiplication by \(2^b\), we have
\[
 n_{i+b}=3\ \Longleftrightarrow\
 S_i=2^b S_{i+b}+S_{i-1}\ \Longleftrightarrow\
 O_{i,b}(S_i)=O_{i,b}(S_{i-1}).
\]
Indeed applying \(2^{i-1}\) to the indicated subgroup gives
\(F_{i+b}\), and the pairing has left kernel \(2^b S_{i+b}\)
by the exact sequence below. Here \(b\ge1\) is arbitrary.
Short factors matter. For a divisible three-space with a pair
of length one and \(i=b=2\), the residual space stays at three
but multiplication by four misses the short pair.

On \(n_1=n_i=3\), \(S_i\) is free of rank three over
\(\mathbb Z/2^i\), by the lifting rule. Choose an ordered basis
of \(F_1\) from first-space data. For \(1\le b\le i\) lift it
uniformly to a basis \(x_1,x_2,x_3\) of \(S_i\), and put
\[
 C_{i,b}(r,s)=\langle x_r,2^{i-b}x_s\rangle_{\rm CT}
                 \in 2^{-b}\mathbb Z/\mathbb Z\simeq\mathbb Z/2^b .
                                                                    \tag{51}
\]
Use numerator coordinates. By [Morgan–Smith, Theorem 1.3,
Example 1.4 and §6.1](https://arxiv.org/pdf/2103.08530v3#page=5)
this is the pairing for
\(0\to E_D[2^b]\to E_D[2^{i+b}]\xrightarrow{2^b}E_D[2^i]\to0\)
on the indicated inputs. The local Kummer conditions are exact
by reduction of points modulo powers of two. The second inputs
form a basis of \(S_b\), and the pairing on the images in \(\Sha\)
is alternating. Hence \(C_{i,b}=0\) iff \(2^b S_{i+b}=S_i\),
equivalently \(n_{i+b}=3\) by sizes. This is equivalent to \(b\)
consecutive zero forms starting at \(i\).

More precisely, if \(0\le s<b\) and \(n_{i+s}=3\), lift the
basis by \(2^s\) to \(S_{i+s}\). This is possible by the same
size calculation. Moving scalars between the inputs in (51)
shows that \(C_{i,b}\) is divisible by \(2^s\) and
\[
                 2^{-s} C_{i,b}\bmod 2=B_{i+s}.                    \tag{52}
\]
Indeed multiplying the pairing by \(2^{b-s-1}\) gives the pairing
of the lifted basis with its residual basis. In particular the
second bit at a zero first form is intrinsic.

If the first nonzero digit is at \(s\), the higher digits are
uniform **from the basis choice alone**. After dividing by \(2^s\),
a basis change \(1+2^h A\), \(h\ge1\), shifts digit \(h\)
by \(A^t B+BA\) with \(B=B_{i+s}\). This map is onto the
alternating matrices in dimension three. In coordinates with
\(B_{12}=B_{21}=1\) the only nonzero entries, the three shifts
are \(A_{11}+A_{22},A_{23},A_{13}\). Uniform basis lifts are
invariant under all these changes. Applying them one digit at
a time proves the claim. Consequently for any primitive character
of (51), with frequency \(w\) having nonzero reduction \(\bar w\)
in the three upper-triangular coordinates, its basis average equals
\[
             1_{n_{i+b-1}=3}(-1)^{B_{i+b-1}(\bar w)} .             \tag{53}
\]
Read an absent form as a zero contribution. Thus merely enlarging
the torsion module does not bypass the last signed test. For
\(b=2\) the seven nontrivial even frequencies see \(B_i\) and
the 56 primitive frequencies give eight copies of each character
on \(B_{i+1}\) restricted to \(B_i=0\).

[Tong, Theorem 1.1 and §1.3](https://hexagonmath.org/pdf/2612.04853v1)
treat first pairings on a common quotient for a list of curves
with two-division field \(\mathbb Q(\sqrt5)\) and twists in (1.2).
Their relation and realization results concern varying the curve
at one height. Here the residual image is \(S_3\), and (53)
retains the lower zero conditions on a single curve. We need
a quantitative mean for that restricted sign.

### Descending differences at the two late primes

We prove (24) with (19) replaced by
\[
 b\ge 2ck+3\delta L,\qquad
 ci+\delta L\le y(r_i)\le b-\delta L\quad(1\le i\le k).             \tag{54}
\]
As in (19), \(b\) here is a working integer cutoff, and the
positions are increasing and have zero inertia on the tested
plane. When the \(r_i\) are three-cycles we also obtain the test
for **every** nonzero \(w\in\bigwedge^2 F_k\). Indeed write
\(w=\sum_j x_j\wedge y_j\) in basis vectors. All early inertias
vanish, the products of the phases in (24) have the same proper
face bounds and (25) adds over \(j\). Choose late \(p,q\) detecting
the resulting cross term as before. Use the same free presentation
and all the steps through (25), including the early diagonal
estimate. No size bound involving \(b-2ck\) was used there.
We give a different argument from (25) onwards.

Fix the distinct early pairs. Write \(R'=\mathbb F_2[C_2^k]\),
\(M=V\otimes R'\), \(n=6\cdot 2^k\), and \(F'/\mathbb Q\) for the
splitting field in (25). There is a perfect invariant pairing
\[
        [v\otimes a,v'\otimes a']=e_V(v,v')P(aa') .
\]
Indeed \(P\) extracts the coefficient of \(u_1\cdots u_k\) in
the group basis. Its product pairing permutes that basis and
each group element squares to one. Write \(f_p^x\) for the free
cocycle in (25) with value \(x_p\otimes1\). The forward term
there is \([f_p^x(\operatorname{Fr}_q),y_q\otimes1]\).

We can partition each of the two late lists using \(O(nL^{O(1)})\)
bits so that **within** a part
\(f_p^x+f_{p'}^x\) descends to a global cocycle locally trivial
in cohomology on \(S_*=\{2,431,\infty,r_i,r_i':1\le i\le k\}\).
It is unramified away from \(S_*,p,p'\). Make the partition
simultaneously for all the \(x_j,y_j\), also for the other list.

To prove this, in the restricted product of local \(H^1\)'s for
\(M\) take the open subgroup \(U_*\) equal to zero on \(S_*\)
and unramified elsewhere. The quotient by \(U_*\) plus the
global image has binary dimension \(O(n(1+k))\). In fact
[global image orthogonality, Morgan–Smith, proof of Proposition 3.5,
(3.7)](https://arxiv.org/pdf/2103.08530v3#page=13)
identifies its dual with the global image in \(U_*^\perp\).
This is an image of classes unramified outside \(S_*\), since the
unramified conditions there are exact annihilators. Filter \(M\)
by the augmentation ideal powers, refining into \(2^k\) copies
of \(V\). For \(V\) the \(H^1\) bound is \(O(1+k)\) by restriction
to \(\mathbb Q(V)\) and the unit, valuation and class group bound
for square classes. The cohomology sequence on the group unramified
outside \(S_*\) gives the claimed dimension.

Map arbitrary tame invariant data at the late primes to this
quotient by prescribing the singular coordinates and zero elsewhere.
Such local classes exist by the tame presentation, since inertia
acts trivially on \(M\) there. On the kernel choose a linear
section to global cocycles realizing the inertias and locally
trivial on \(S_*\). All these cocycles factor through the quotient
used in the free presentation, since the image over \(\mathbb Q(V)\)
is a two-group. Impose also zero **values** on the bounded list
of generators and on the early inertia generators. This cuts the
kernel by at most \(O(n(1+k))\) further dimensions. Thus there
is a subspace of that codimension bound in the original tame
data whose sparse free assignments descend exactly. At every
other omitted inertia the action is unramified, so the value
is already zero. Partition single-position assignments by their
cosets of this subspace. This proves the assertion, including
the requirement on the actual free representatives.

Fix a pair of parts and reference primes \(p_0,q_0\) in them.
The mixed phase in (25) plus its reverse, modulo separate
\(p\)- and \(q\)-weights, is its rectangle difference at
\((p,p_0)\times(q,q_0)\). Put \(z_p^x=f_p^x+f_{p_0}^x\).
The forward difference sums evaluations of \(z_p^x\) at \(q,q_0\)
against \(y_q\otimes1,y_{q_0}\otimes1\). By global reciprocity
for \(z_q^x,z_p^y\) the reverse difference is the same expression
with \(x,y\) exchanged. Indeed only the four late primes can
contribute. At each the unramified cocycle pairs with the tame
inertia of the other by the displayed pairing, and at \(S_*\)
both classes are locally trivial. The \(q_0\) evaluations are
separate weights. The remaining exponent is
\[
  \sum_j\big([z_p^{x_j}(\operatorname{Fr}_q),y_{j,q}\otimes1]
             +[z_p^{y_j}(\operatorname{Fr}_q),x_{j,q}\otimes1]\big).
                                                                    \tag{55}
\]
We have fixed the residual Frobenius representatives and the
inertia coordinates in these lists. All paired characters split
at both late primes by the retained labels in (25).

Let \(K=(F')^{\langle(g_q,1)\rangle}\), with \(g_q\) the residual
representative. The selected place gives a degree-one prime
\(\mathfrak q\) of \(K\). The test vectors at \(q\) are invariant
under \(G_K\). Thus (55) exponentiates to a quadratic character
\(\chi_p\) of \(G_K\) evaluated at \(\mathfrak q\). It is
unramified away from \(pp_0\) at finite places. In particular
a local coboundary on \(S_*\) pairs to zero after restriction to
\(G_K\), also at conjugate places. By class field theory use the
corresponding ideal character modulo \(pp_0\mathcal O_K\) for
\(p\ne p_0\), allowing infinite signs. This modulus is squarefree
and the odd ramification is tame.

For each \(p\ne p_0\) this character ramifies above \(p\).
Conjugate \(t_p\) by an element above
\((h,u_1\cdots u_k)\in\operatorname{Gal}(F'/\mathbb Q)\).
This inertia lies in \(G_K\) and its value in (55) is
\(\sum_j(e_V(hx_{j,p},y_{j,q})+e_V(hy_{j,p},x_{j,q}))\).
Here the coboundary terms cancel since \(t_p\) acts trivially.
Some \(h\) gives one by the choice of the two positions and
the spanning argument after (25). In particular
\(\chi_p\chi_{p'}\) is nontrivial for distinct nonreference
primes, even if the characters have common ramification above
\(p_0\).

### Keeping the discriminant inside the moment

Relabel the two lists before (55) so their original lower
endpoints are \(P_0\le Q_0\) in the order \(p,q\). Use one lift
per rational prime as in (24). Write \(d_K=[K:\mathbb Q]\le n\),
\(D_K=|\Delta_K|\). Then
\[
 \log D_K\ll L^{O(1)} n\exp(b-\delta L),\qquad \log P_0\ge e^b
\]
by the different bound for \(F'\). We use the smoothed ideal
estimates in [Smith I, proof of Proposition 5.5, (5.3)–(5.4)](https://arxiv.org/pdf/2207.05674v2#page=37)
and the moment argument of §5.2, keeping the original multiplicity
one. We spell out the dependence on the field. Extend \(\chi_p\)
by **zero** on ideals not coprime to \(pp_0\), omitting \(p_0\)
itself from the sum. All \(\mathfrak q\)'s are prime to the moduli.

For separate real weights of modulus at most one, let \(S\) be
the weighted bilinear sum of \(\chi_p(\mathfrak q)\) on these
parts. Complex weights cost a constant by splitting. Put \(t=8n\),
\(Y_0=Q_0^t\). Hölder in \(p\) bounds \(|S|^t\) by
\((2P_0)^{t-1}\) times the sum over \(p\) of the even powers
of the inner sums. Expand and apply Cauchy–Schwarz over products
of \(t\) ideals \(\mathfrak q\). Their norms are in
\([Y_0,2Y_0]\) by the mesh, and the sum of squared coefficients
is at most \(t!(2Q_0)^t\) by unique factorization. The other
squared norm is bounded by the smoothed sum of
\(\left|\sum_p\chi_p(\mathfrak a)\right|^2\) over integral ideals
with majorant \(h_K(Y_0/N\mathfrak a)\) from (5.3). By (5.4)
each diagonal contributes at most
\(e^{O(nL)}Y_0+O(1)^n D_K^{3/4}\). Each off-diagonal is bounded
above by \(O(1)^n D_K^{3/4}(2P_0)^{9n/4}\) by (5.3) with the
squarefree modulus \(pp'p_0\mathcal O_K\), of norm at most
\((2P_0)^{3n}\) and at most \(3n\) prime factors.
In particular
\[
 \left(\frac{|S|}{P_0 Q_0}\right)^{2t}
 \le e^{O(nL)}
       \left(P_0^{-1}+D_K^{3/4} P_0^{9n/4}Q_0^{-t}\right).          \tag{56}
\]
The second term is at most \(P_0^{-2}\) eventually. The important
point is that \(D_K^{3/4}\) multiplies the term with \(Q_0^{-t}\)
only. Indeed \(\log D_K=o(n\log P_0)\), while the net power
of \(P_0\) in that term is at most \(-23n/4\). A single bound with the discriminant outside both terms
would lose the extra range.

Before taking the \(2^k\)-th root, the log of the normalized
bound is at most \(nL^{O(1)}-c_0 e^b/n\), including the
partitions, reference rows and original prime densities, for some \(c_0>0\).
Indeed each omitted row costs \(O(Q_0)\), and the original
list sizes are at least the endpoints times \(e^{-O(L^2)}\).
By (54), \(e^b/n^2\gg e^{3\delta L}\), which also pays for
the root. The early diagonals use the unchanged lower bound in
(54). This proves the claimed upgrade of (24), with summed
errors negligible against \(\exp(L^{O(1)})\) weights. For the
primitive characters in (53) we use \(k=i+b-1\) on the zero
history. The smaller conductors use their own lower heights.

### The new shortage costs

Use the largest working cutoff as in (45). Write \(r(P)\) for
the depth of a plane under (54), and \(R'_g(W)\) for order
statistics \(1,3,7\) of these depths in \(W\). Let \(d_0\) be
the depth in (54) using three-cycles only. Thus all forms have
the full alternating comparison through \(d_0\), and every plane
has depth at least \(d_0\). On \(n_1\ge5\) write \(D'\) for the
**second smallest** depth among all planes of \(F_1\), counting
ties. Use zero for impossible tests.

For each tilt we have (45) with \(R'_g,K_m(\theta)\) in place
of \(R_g,\Gamma_m\), as well as
\[
 \begin{split}
 \mathbb E_\theta[1_{T\ {\rm odd},\,n_1\ge3}8^{-d_0}]
      &\le e^{-g_0L+o(L)},\qquad g_0=7D_*/24,\\
 \mathbb E_\theta[1_{T\ {\rm odd},\,n_1\ge5}(3/80)^{D'}]
      &\le e^{-K' L+o(L)},\\
 K'&=D_*[\xi_\theta(1-3/80)+2\nu_\theta(1-\sqrt{3/80})]
                   > K_3(\theta).                                \tag{57}
 \end{split}
\]
Here and below bounded costs use the first-space replacement
with transpositions in (26). Both exclusion rates there exceed
all the displayed rates for small \(\tau\).

Here are details of the common count. Use \(B\) for the cutoff
as in (45), so the late projection witness saves \(\rho(L-B)\)
up to \(O(\tau L)+o(L)\). In the second line of (57) mark two
distinct planes and use a basis of their span, of dimension three
or four, together with the witness. The same radical estimate
as in (45) applies to up to five independent vectors with cost
\(O(2^{5d_o})\), allowing all boundedly many descriptions of
the planes in the span. For the first line only the witness
is needed. No working cutoff above \(\tau L\) is treated by
the late saving alone.

For a plane of failed height \(h=r(P)+1\), or any larger failed
height satisfying \(2ch+3\delta L\le B\), use the shortage
\[
       N_P([\delta L+ci_P,B-\delta L])\le h-i_P
\]
for some \(1\le i_P\le h\), as in (27). Majorize with weight
\(w>0\) by \(\exp(w(h-i_P-N_P))\). First use the entire interval
\([\delta L,B-\delta L]\) for all these counts. Restoring each
left endpoint costs at most \(ci_P(\xi_\theta+\nu_\theta)(1-e^{-w})\)
in the exponent, covered by \(wi_P\) since
\(c(\xi_\theta+\nu_\theta)<1\). This estimate also works with
intensity \(1/3\) for the three-cycles. All witness sums are
polynomial in \(L\) after the tuple estimate.

* For \(R'_g\), group as in (45), using failed heights \(R'_g+1\)
  with \(w=c/p_g\) per plane. This exactly pays for the \(h\)
  term from the depth weights up to rounding. If the geometry
  works for the first \(s\) groups, all right endpoints now
  agree. All-zero rows cost \(1-2^{-s}\) times their intensity
  and a row pattern serving one plane costs \(1-2^{-1/p_g}\)
  times its intensity. This gives
  \(K_s(\theta)(B-2\delta L)/D_*\), with \(K_0=0\).
  Each remaining group pays at least \((B-3\delta L)/2-O(1)\)
  directly. For \(B\ge10\delta L\) this covers the missing
  increment, since each increment divided by \(D_*\) is below
  \(0.38\). For smaller \(B\) the late saving alone suffices.
* For \(d_0\) use \(w=\ell\) on three-cycle positions, giving
  intensity saving \(7/24\). For \(D'\) use both failing planes
  at \(D'+1\), each with \(w=\tfrac12\log(80/3)\). The single
  eligibility intensity is \(\xi_\theta+\nu_\theta\), and the
  joint intensity is at most \(\xi_\theta\), since the span
  has dimension at least three. In the saving the joint intensity
  has coefficient \(-(1-e^{-w})^2\). This gives at least \(K'/D_*\)
  per unit length. Geometric failure pays respectively
  \(\ell/(2c)\) and \(\log(80/3)/(2c)\) times \(B-3\delta L\)
  up to rounding, enough in both cases for \(B\ge10\delta L\).

Add the late cost, using \(\rho\) larger than each saving per
unit length. Let \(\tau\) decrease to zero. This proves all
the asserted shortage bounds.

### Relative block law and paths of larger dimension

On \(\mathcal A\), repeat (44) and the proof of (42) with the
new depths. The error bound holds with any additional first-space
and box condition, on both terms of the difference. For \(N\)
steps, even requiring a **specified** nonzero form on step \(N\)
after \(N-1\) zeros gives the same estimate up to an absolute
factor, with the predicted mass \(8^{-N}\) times starting mass.
Indeed on \(R'_1\ge N\) use Fourier inversion at every step.
On the other histories bound the actual mass by survival through
\(N-1\), losing at most eight in (44). More explicitly the error
after multiplication by \(8^N\) is at most
\[
           O(1)\sum_{m=1}^3 e^{mcN-K_m(1)L+o(L)} .                 \tag{58}
\]
The three ratios \(K_m(1)/(mc)\) decrease. Divide by the starting
mass, bounded below on \(\mathcal A\), to obtain (40) and (49)
by ratios of survival probabilities. For the further restriction
(47) the negative log of the starting mass divided by \(L\) is
at most \(\Gamma_3-0.690c+o(1)\). For all three \(m\),
\(K_m(1)-0.338mc>\Gamma_3-0.690c\), proving the claim there.
For (51) with \(b=2\), each prescribed nonzero low digit has
probability \(1/8\) up to exponentially small error and then the
high digit is uniform by the basis argument. Each prescribed
matrix with zero low digit is covered directly by (58) with
\(N=i+1\). For general \(b\), a prescribed first nonzero
digit at \(s\) with specified value costs \(8^{-(s+1)}\) with
the same relative error by (58) through \(N=i+s\), divided by
the survival mass to \(i\). The basis choice supplies the remaining
factor \(8^{-(b-s-1)}\) exactly. For the zero matrix take
\(N=i+b-1\) zeros directly.

We give the details for (50) since stopping on the first
unavailable plane would leave too large an error. Write
\(K_m=K_m(\theta)\). It suffices by monotonicity to consider
\(j\le\lceil K_3 L/\ell\rceil<0.42L\) for large \(L\).
Work on the retained first spaces with \(n_1\le\epsilon L\)
as in (28). Losses \(e^{O(\epsilon L)}\) will be absorbed by
letting \(\epsilon\downarrow0\). Ignore the trivial \(n_1=1\)
case. The comparison through \(d_0\) gives the \(8^{H_{d_0}}\)
bound of (22), before averaging first spaces. It also gives
the bound \(e^{o(L)}8^{-d_0}\) on the \(4^{H_{d_0}}\) moment
with terminal factor \(X(n_{d_0+1})1_{n_{d_0+1}\ge5}\), by the
same ordered-triple argument. As before all such comparisons
are in mass with negligible summed errors.

Through step \(D'\), at most one plane is unavailable. At
dimension \(n\ge5\) this changes the first identity in (28)
to the inequality
\[
   \mathbb E X(r)\le 2^{-n}(X(n)+6)
              \le \tfrac65\,2^{-n} X(n).
\]
There are only six ordered pairs on that plane. Thus the
unweighted contraction is at most \(3/80\), and the contraction
with weight \(4^{a(n)}\) is at most \(3/5\). By (57) discard
\(n_{D'+1}\ge5\) on \(n_1\ge5\) with rate at least \(K'>K_3\).

Paths reaching one by \(d_0\) cost \(e^{o(L)}8^{-j}\) by
the first prefix moment. Otherwise take \(a=d_0\) if already
at three there. From dimension at least five at \(d_0+1\),
take the first \(a>d_0\) with \(n_{a+1}\le3\), so \(a\le D'\).
On this latter part the \(4^{H_a}\) moment for given \(a\)
is bounded, relative to the first-space mass up to the summed
errors, by
\[
                   e^{o(L)}8^{-d_0}(3/5)^{a-d_0}.                  \tag{59}
\]
At a last step falling to one use \(4^{a(n)}\le X(n)\) and
absorb the missing contraction by a constant. These drops to
one cost at most \(e^{o(L)}4^{-j}e^{-g_0L}\) after averaging.

For entry to \(W=F_{a+1}\) of dimension three, histories with
\(H_a\ge j-1\) are covered by the same prefix estimates, using
base eight for \(a=d_0\) and four otherwise. For \(H_a<j-1\)
require \(N=j-1-H_a\) further zero forms. In (44) use
\(\min(N,(R'_g(W)-a)_+)\) since one depth may already have
expired. With no expired depth by \(a+N\) use \(8^{-N}\) or
\(4^{-N}\) as before. If \(m\ge1\) depths are below \(a+N\),
dropping the positive parts gives the upper multiplier
\[
  2^{-(3-m)(j-1)}\,2^{(3-m)H_a+ma}\,
                             2^{-\sum_{g\le m}R'_g(W)} .
\]
At \(a=d_0\) the middle factor is at most \(8^{H_a}\).
At \(a>d_0\) we have \(H_a\ge2a\), so it is at most
\(4^{H_a}2^{(2-m)a}\). In (59) this costs at most a constant
for \(m\ge2\) and at most \((6/5)^a\) for \(m=1\), where
\(a\le j/2\le0.21L\).

Take the maximum over \(W\) before averaging as in (45).
The terms just obtained are bounded in total by
\(e^{o(L)}8^{-j}\) in the stated range, since at both tilts
\[
        g_0>K_3/3,\quad K_1-0.21\log(6/5)>K_3/3,\quad
        K_2>2K_3/3.
\]
Here \(K_2\) denotes (48), distinct from the constant in (20).
Summing over \(a\) and using monotonicity proves (50).

Sum (50) at unit tilt against \(B_0^j\) for the capped moment,
and use the identity following (37). For the point estimate take
\(\theta=1.016\), \(\Delta_\theta=I_*-\theta x_*+\Lambda(\theta)\).
Undoing the tilt as after (29) costs
\(\exp(\Delta_\theta L+2\theta j+o(L))\) relative to \(W_v\).
For \(T<y_1L\) the lower bound on \(j\) there is unchanged, and
\[
 \Delta_\theta<(\ell-2\theta)(x_*-y_1)/2,\qquad
 \Delta_\theta+2\theta(0.4223)<K_3(\theta).
\]
This gives exponential negligibility up to the asserted cut.
Use (16) and the tightness on \(R\) to conclude. Equations
(17) at \(y_1\) and (36) can now be restricted to \(j_m>0.4223L\).

### What is still missing after the two-height test

Even for (54) there is an abstract obstruction. In (47) use a
single interval \([\delta L,(1-\delta)L]\) and take instead
\[
 z'_g=D_*(\xi/8+\nu\,2^{-1/p_g}).
\]
These are increasing and below \(0.257\). Multiply the common
intensity by \(1/8\) and the single-plane intensities of group
\(g\) by \(2^{-1/p_g}\) throughout the interval. Require the
corresponding upper counts \(\lfloor z'_gL\rfloor\) for each
plane. These imply failure of (54) above those heights even at
the top cutoff. The marked factorial lower count of (47) applies
unchanged, with linearly many untouched transpositions in the
top interval of length \(\delta L\). Its rate is
\(K_3(1)-c\sum_g z'_g\), since the common rate parameter is
\(3c\) and each single rate parameter is \(c/p_g\).
The flag continuation there with these thresholds obeys all the
new tests, including the full comparison through \(d_0\). The
part that never drops before \(C\) has mass at least
\(\exp(-K_3(1)L+o(L))\). Its scaled moment dominates beyond
\(\alpha_1 L\) by a fixed linear margin, and the block ratio
then tends to \(8^b\) for fixed \(b\) within the cap.

This construction also admits the single lifting description.
On a path dropping at \(h\) use a divisible line and one
hyperbolic pair of length \(h\), with residual coordinates
chosen to give the prescribed nonzero form at \(h\). For an
infinite path use three divisible lines. Thus (51)–(53) alone
cannot provide the remaining cancellation. The obstruction
concerns abstract continuations, with no assertion about the
actual distribution beyond the proved range. In particular the
primitive average in (53) for \(b=2\) still requires a bound
after the last usable prime test, and paths entering three late
or staying above it must also be controlled for (17).

In fact the geometry of (54) alone still allows a wrong point
rate. Give every odd path fresh uniform forms through
\(k_*=\lfloor(1-3\delta)L/(2c)\rfloor\), covering every test
in (54). As in the example before (31), at the nearest odd
\(m\) to \(5L/6\) keep the paths with \(n_1=n_{k_*+1}=3\)
at three until the drop at \(j_m\). This is feasible because
\(j_m/L\to(x_*-5/6)/2>1/(2c)\). It preserves the proved block
laws, yet adds mass at least
\(\exp(-\tfrac32(1-3\delta)L+o(L))\) under \(\mathbb P\), since
\(\mathbb P(T=m,n_1=3)\gg L^{-1/2}\) and survival costs
\(8^{-k_*}\). This exceeds \(W_v\) exponentially. Even perfect
comparison throughout (54) needs new information on later lifts.

## Exchanging primes and separating finite drops

A second average is possible. One of the detecting primes can be
required to lie in a small block. Then a weight depending on
**everything outside the block** is a proper face in the proof
of (24). This gives a bound for two actual late survivors, even
when neither has another test available. There is a distinction
between this bound and cancellation at the next height. We give
an estimate that would suffice for the latter, using a difference
that kills every infinite path before averaging.

We use the same height and local conventions as in (10)–(11).
[Smith I, Theorems 4.18 and 6.2](https://arxiv.org/pdf/2207.05674v2#page=42)
compare paths on ready grid classes and test a character under
(6.2), respectively. The former error is absolute and the latter
height restriction on a path of threes is recalled before (24).
Neither estimate gives the conditional second moment below.

### The pair distribution

Use \(\theta=1\) or \(\theta_*\). Sample a twist under
\(\mathbb P_\theta\), including the place choices for the
refined boxes. Keep the box, the actual first space in inertia
coordinates and the primes with their places outside the following
block \(I\). Call this information \(\mathscr E\). Given
\(\mathscr E\), draw two independent completions \(D,D'\) from
the conditional distribution. Thus both twists have the original
marginal, the same \(T\) and first space, and the same primes
outside \(I\). Write \(\mathbb P_\theta^{(2)}\) for this law.
It weights the exterior by its original mass, without a second
factor for the number of completions.

* On odd \(3\le n_1\le 2\sqrt L\) use the largest working integer
  \(B\) for (54) if \(B\ge3\delta L\). From positions with
  \(y\ge B\) choose at most \(n_1-1\) positions whose coordinate
  rows on \(F_1\) have rank at least \(n_1-1\). Choose greedily
  in a fixed order. In particular **two exchanged primes suffice
  at dimension three**, and one suffices if a chosen position
  alone has rank two.
* Otherwise take just the largest moving position. Use singleton
  fibres on the geometric exclusions following (11)
  (small \(D\), boundary boxes, repeated intervals and excessive
  prime count), choosing their total probability \(O(e^{-20L})\).
  Freeze below \(\delta L\) for this definition. For estimates
  take \(\tau<\delta\) as in (11), allowing more primes to move.
  On each complete finer-grid product all the original subboxes
  are complete. The extra primes are outside the block and
  recorded individually in \(\mathscr E\). Thus the pair law
  stays fixed as \(\tau\) decreases. The extra exclusions for
  the estimates cost \(O(e^{-20L})\) in either marginal.

The probability of \(D=D'\) is \(O(e^{-20L})\). Indeed, on
retained boxes the largest position has \(y\ge L-O(\log L)\)
by the lower product and upper prime-count bounds. For each
possible block and first space, fix the outside positions.
In the original product distribution the sum of the masses of
completions in this cell times their conditional probabilities
of a match is at most the largest original atom of the block
distribution. Here one sums over places above the same rational
primes, of bounded multiplicity per position. This bound follows
from \(\sum a_i^2/\sum a_i\le\max a_i\) for the block masses
in the cell. It is at most
\(\exp(O(L^2)-\exp(\delta L))\) by the
[prime list sizes](HECKE_VALUATION_TRANSITION.md#the-tilted-path-estimate).
There are at most \(\exp(O(L^2))\) choices of block and space
per box. This argument also bounds the chance of any specified
exchanged position remaining unchanged, grouping atoms by that
prime alone.

Use the depths \(R'_g(W)\) of (57). On odd paths put
\[
 \mathcal L=\{\exists W\subset F_1,\ \dim W=3,\
                        W\subset F_{R'_3(W)+1}\},\qquad
 \mathcal T=\mathcal L\ \cup\ \{H^+\ge0.4223L\}.
\]
Thus \(\mathcal L\) asks for a three-space still present after
its last plane test, allowing depth zero. It includes every
infinite survivor since the decreasing spaces stabilize. All
events in this section involving \(H^+\) or \(\mathcal T\)
require odd \(T\). Set
\[
 A_m=D_*\left[\xi_\theta(1-4^{-m})+
     \nu_\theta\sum_{g=1}^m p_g(1-4^{-1/p_g})\right]\quad(1\le m\le3).
                                                                    \tag{60}
\]

**Theorem (Pairs after the last plane test).**
For the actual twists,
\[
 \mathbb P_\theta^{(2)}(D,D'\in\mathcal T)
   =\mathbb E_\theta[\mathbb P_\theta(\mathcal T\mid\mathscr E)^2]
   \le \exp(-A_3 L+o(L)).                                         \tag{61}
\]
Here \(A_3=1.1792884\ldots\) at unit tilt and
\(1.2216872\ldots\) at the critical tilt. The bound includes
two infinite survivors, two finite survivors and mixed pairs.
For **any** \(\mathcal B\subset\mathcal T\) and
\(a>0\), its single-twist mass on exteriors with conditional
\(\mathcal T\)-probability at least \(e^{-aL}\) is at most
\(\exp(-(A_3-a)L+o(L))\), by multiplying (61) by \(e^{aL}\).
At unit tilt this saves exponentially over the error scale in
(50) for every \(a<A_3-K_3(1)\). It rules out a concentration
of that size on exteriors rich in late survivors.

### A test with the exterior fixed in the mean

On the first branch of the block choice, let \(w\ne0\) be a
test in (54) at step \(k\), on a specified history through
\(F_k\). This allows any wedge for the three-cycle test and
a plane wedge otherwise. Contracting \(w\) with some row at
a position \(p\in I\) gives a nonzero vector. Otherwise \(w\)
belongs to the exterior square of the common kernel of those
rows, which has dimension at most one. After deleting \(p\)
the late rows still span \(F_1^\vee\). Hence there is a second
position \(q\ne p\) detecting the contraction. We can use
\(B\) for every test since increasing a working cutoff only
enlarges the early range.

Write \(f\) for the tested sign extended by zero off the
specifications. Then
\[
 \mathbb E_\theta\left|\mathbb E_\theta(f\mid\mathscr E)\right|
 \ll e^{-L^4}.                                                   \tag{62}
\]
Indeed multiply by any function of \(\mathscr E\) of modulus
at most one. With box and first space specified, extend the
weight to all choices of the other primes by zero where necessary.
It misses \(p\), even though it may depend on \(q\) and every
early prime. After duplicating the early primes it is still a
separate weight on the \(q\)-side of (55)–(56). The diagonal
bounds and the original normalization do not change. Take the
sign of the conditional mean for the weight. This proves (62)
without dividing the error by a fibre mass. The doubly
exponential saving of (24) still permits summation over the
specifications. This applies to a testable character in (53)
against **any** bounded function of the other completion,
even its eventual corank, by conditioning that function on
\(\mathscr E\).

All the following conditional inequalities allow additive
errors of negligible total \(L^1\) norm on these boxes. Indeed
we use only (62), linear summation, and upper bounds by
nonnegative quantities, with at most \(\exp(L^{O(1)})\) terms
and factors as in (24). When bounding a conditional probability
by \(Q\ge0\) plus an error, truncate \(Q\) at one before
squaring, so the extra \(L^1\) cost is at most twice the
original error. We discard \(n_1>2\sqrt L\) in probability.
On full row rank the uniform alternating radical has tail
\(O(2^{-\binom{\lfloor2\sqrt L\rfloor}{2}})\) by the finite
nullity formula used in (14). Its rate \(2c\), the
no-transposition rate \(u/2\) and the row failure rate \(\rho\) all exceed \(A_3\) for both tilts, allowing the
\(O(\tau)\) losses. The comparison discards these errors when
averaging bounded functions of boxes and first spaces. No
replacement matrix is part of the conditioning in (62).

### Squaring the shortage weights

For odd \(T\) put \(\mathcal Q_m=\max_W 2^{-\sum_{g\le m}R'_g(W)}\)
over three-spaces in \(F_1\), with empty maximum zero.
If \(n_1\ge5\), use the following three types of collections
\(\mathcal P\) of planes in \(F_1\). Disjoint means zero intersection.

1. Three pairwise disjoint planes.
2. Three distinct planes meeting each other in lines, and a
   fourth plane disjoint from each of the three.
3. All fifteen planes containing a fixed line in a five-space.

Set \(d_\dagger=\min_{\mathcal P}\max_{P\in\mathcal P}r(P)\).
In particular \(d_\dagger\ge d_0\). Put
\(f(h)=1-2^{-8h/15}\) and
\[
 V_\theta=\tfrac13 f(15)+
 \tfrac u4\,\frac{f(15)+15f(7)}{16}
 +\tfrac{u^2}{24}\,\frac{f(15)+45f(7)+210f(3)}{256}.
\]
We need the following estimates, all restricted to odd \(T\).
\[
 \begin{split}
 \mathbb E_\theta \mathcal Q_m^2 &\le e^{-A_mL+o(L)},\\
 \mathbb E_\theta[1_{n_1\ge3}8^{-2d_0}]&\le e^{-G L+o(L)},
                       \qquad G=D_*(1-1/64)/3,\\
 \mathbb E_\theta[1_{n_1\ge5}16^{-2d_\dagger}]&\le e^{-A' L+o(L)},
                     \qquad A'=D_*V_\theta>A_3 .
 \end{split}                                                       \tag{63}
\]

For the first line repeat the count in (57), now charging
\(2c/p_g\) per plane. There is still just **one** common row
process. Its saving on the full interval is \(1-4^{-m}\)
times its intensity. The single-plane savings give the other
terms of (60). For the second line charge \(2\ell\) on
three-cycles. For the last line mark a minimizing collection
failing at \(d_\dagger+1\), and charge \(w=8c/|\mathcal P|\)
per plane. An ordered basis of the span and the late witness
use at most seven independent vectors, so the tuple cost in
(26) is \(O(2^{7d_o})\), again only \(O(\tau L)+o(L)\)
in the logarithm.

Here are the savings per unit length with full intervals. For
a collection of size \(l\) write \(z=1-2^{-8/l}\). If a
prime serves \(h\) planes its saving factor is \(1-(1-z)^h\).
The intensity for serving a specified nonempty subcollection
of span dimension \(r\) is
\[
                    I(r)=1/3+(u/2)2^{-r}+(u^2/6)4^{-r}.
\]
Expand the factor by inclusion-exclusion.

* For type 1 the saving is at least
  \(3zI(2)-3z^2I(4)+z^3I(6)\), since the three planes
  span at most six dimensions.
* For type 2 it is at least
  \[
  4zI(2)-3z^2(I(3)+I(4))+z^3(I(4)+3I(5))-z^4I(5).
  \]
  The first three span at most four dimensions. Each other
  triple spans at most five. If the total span has dimension
  at least five this proves the bound. Otherwise all triples
  span at most four, and replacing \(I(5)\) by \(I(4)\)
  throughout increases the expression.
* For type 3 a prime with \(b\) rows must first vanish on
  the common line, of probability \(2^{-b}\). Then its rows
  on the quotient give a uniform \(b\)-by-four binary matrix.
  Rank \(r\) serves \(2^{4-r}-1\) planes. At \(b=1\) the rank
  counts are \(1,15\), and at \(b=2\) they are \(1,45,210\).
  This gives exactly \(V_\theta\). In particular all fifteen
  eligibility events share the constraint on the common line.

The first two lower bounds exceed \(V_\theta\) at both tilts.
At \(1,\theta_*\) respectively \(V_\theta\) lies in
\((1.184,1.185)\), \((1.227,1.228)\).

For all these counts restoring the left endpoints costs at most
the witness charges, since \(c(\xi_\theta+\nu_\theta)<1\).
For \(B\ge10\delta L\) a group lost to the geometric constraint
in the first count pays at least \(B-3\delta L-O(1)\) from
the depth weight, covering its increment (below \(0.59\) per
unit length). In the next two counts the corresponding factors
on \(B-3\delta L\) are \(3\) and \(4\). Each saving
per unit length is less than \(\rho\), and even
\(\min(\rho,u/2)(1-10\delta)>A'/D_*\) at both tilts.
The late witness alone therefore suffices below \(10\delta L\),
including when the block choice falls back for lack of a
working cutoff. Sum over the polynomially many witnesses and
let \(\tau\) decrease as in (57). This proves (63).

For a fixed \(W\) to survive through its last test, at each step
it must stay in the radical. While it is still present use the
same subgroups of its seven characters as in (44), applied to
the restriction to \(W\), whatever the ambient dimension.
By (62) the conditional probability is at most
\(2^{-\sum_g R'_g(W)}\) up to the summed errors. There are at
most \(2^{3n_1}=e^{o(L)}\) choices on the retained spaces.
Squaring and using (63) proves (61) for \(\mathcal L\).

### Large order including late entry to three

Take \(j=\lceil0.4223L\rceil\). We detail the other event in
(61) since a path can accumulate order while still above three.
Through \(d_\dagger\), in every current space of dimension
\(n\ge5\) there is a nonzero vector \(v\) on **no** unavailable
plane of that space. To prove this, suppose the unavailable
planes cover it. If they all meet pairwise they lie in a
three-space or have a common line. Indeed for two meeting
planes, any plane meeting both but missing their common line
is in their span. A plane outside the span meeting both must
contain the line and cannot meet this third plane. A cover
with a common line includes every plane through it, hence
type 3. Otherwise choose disjoint unavailable planes \(P,Q\).
Absent type 1, all others meet at least one of them. A plane
meeting both is in \(P+Q\). At least sixteen vectors are
outside \(P+Q\), with at most two of them in each covering
plane meeting just one of \(P,Q\). Thus at least four such
planes are disjoint from the same one of \(P,Q\). They meet
pairwise in the absence of type 1, giving type 2. Each case
contradicts the definition of \(d_\dagger\).

Now \(r=n\) forces \(v\) into the radical, an event with mass
bounded above by that of the vector test. The test has probability
\(2^{1-n}\) in conditional history mass by (28) for this one
vector. Thus a step staying at \(n\) contracts by at least a
factor of sixteen and costs at most one with weight \(4^{a(n)}\).
For a strict drop we can afford an absolute constant. Indeed
a maximal pairwise disjoint subcollection of unavailable planes
has size at most two. Every unavailable plane contains one of
their at most six nonzero vectors. There are \(2^{n-1}-1\)
planes through each. Hence, with \(M\) unavailable planes,
\[
 \mathbb E X(r)\le 2^{-n}(X(n)+6M)\le 19\cdot 2^{-n} X(n).
\]
Here \(6M\le36(2^{n-1}-1)=18 X(n)\). This bounds the weighted
transition with terminal factor \(X(r)\) on strict drops to
\(r\ge3\) by a constant times \(X(n)\). For a last drop to
one use \(4^{a(n)}\le X(n)\). There are at most \(2\sqrt L\)
strict drops and only \(e^{o(L)}\) choices of their times
and dimensions through \(O(L)\) steps. Multiplying the
bounds on each dimension history therefore costs \(e^{o(L)}\)
even if we charge sixteen extra at each strict drop to restore
the unweighted contraction. The initial \(X(n_1)\) costs
\(e^{o(L)}\) too.

It follows that paths still above three at \(d_\dagger+1\)
have conditional probability at most \(e^{o(L)}16^{-d_\dagger}\)
on \(n_1\ge5\). Their square is covered by (63).
Through \(d_0\) we have full comparison by (62).
In particular the prefix \(8^{H_{d_0}}\) moment is \(e^{o(L)}\),
and the \(4^{H_{d_0}}\) moment with terminal weight
\(X(n_{d_0+1})1_{n_{d_0+1}\ge5}\) is at most
\(e^{o(L)}8^{-d_0}\), by the argument before (59).

If already at three take \(a=d_0\). Otherwise for paths above
three take the first \(a>d_0\) with \(n_{a+1}\le3\), up to
\(d_\dagger\). For each such \(a>d_0\) the conditional \(4^{H_a}\)
moment on these paths is at most
\[
                 e^{o(L)}8^{-d_0}.                               \tag{64}
\]
The last step costs a constant by \(4^{a(n)}\le X(n)\).
Among paths with \(H^+\ge j\), drops to one by these stopping times, entries to
three with \(H_a\ge j-1\), and continuations with all three
depths available through \(a+j-1-H_a\) when \(H_a<j-1\),
cost together at most
\(e^{o(L)}(8^{-j}+4^{-j}8^{-d_0})\). For the continuations
use (44), taking \(8^{-(j-1-H_a)}\) or its upper bound with
base four.

For the remaining entries take \(m\ge1\) expired depths as
after (59). The multiplier is bounded by
\[
  2^{-(3-m)(j-1)}\,2^{(3-m)H_a+ma}\,\mathcal Q_m.
\]
At \(a=d_0\) pay the middle term with the base-eight moment.
Otherwise \(H_a\ge2a\) bounds it by \(4^{H_a}2^{(2-m)a}\).
Using (64) leaves at most \(2^{j/2}\) for \(m=1\) and
one for the other two values. In total the upper bound for
the conditional tail, apart from the errors, is \(e^{o(L)}\)
times
\[
 1_{n_1\ge5}16^{-d_\dagger}+8^{-j}+4^{-j}8^{-d_0}
 +2^{-3j/2}\mathcal Q_1+2^{-j}\mathcal Q_2+\mathcal Q_3
\]
on \(n_1\ge3\), omitting the first term at three. Squaring
costs at most six times the sum of squares. With \(s=0.4223\)
the needed margins at both tilts are
\[
 \min\{6cs,\ 4cs+G,\ 3cs+A_1,\ 2cs+A_2,\ A'\}>A_3 .
\]
This proves (61) by (63) and the union bound on conditional
probabilities.

### A pair statistic with zero contribution from infinite paths

At \(n_1=3\) let \(Z_k^\circ\) be the mean of the seven signs
in (53) at final height \(k\), zero after the drop. Equivalently
use the primitive average with \(i=k-1,b=2\) for \(k\ge3\),
extended by zero off its starting event. Write
\(S_k^\circ=1_{H^+\ge k}\), \(d_k^\circ=1_{H^+=k}\).
Counting the four negative characters on a nonzero form gives
\[
 Z_k^\circ=S_k^\circ-\tfrac87 d_k^\circ,\qquad
 \Delta_k^\circ=Z_{k-1}^\circ-Z_k^\circ
              =\tfrac17(8d_k^\circ-d_{k-1}^\circ),\quad k\ge2.     \tag{65}
\]
In particular a permanent survivor contributes one to **each**
primitive average and zero to their difference. An arbitrarily
late finite drop contributes \(8/7\) at its height and \(-1/7\)
one height later. The cancellation holds separately on either
member of a pair, without estimating the corank distribution or
taking a limit in \(X\).

For all odd paths define \(Z_k^\circ\) by the first equality
of (65). This still has a finite computation. Stop at the first
\(i\) with \(H_i\ge k\) or \(n_{i+1}=1\), where \(H_i\) is the
accumulated order through step \(i\). Use zero for a stop below
\(k\), one for an overshoot, and
\(1-(8/7)1_{n_{i+1}=1}\) at equality. If the crossing is at
three with equality this is the seven-sign average on \(F_i\).
At larger dimensions it includes the full radical-line test.
There is no assertion that a single plane measures that drop.

Let \(J_0=\lfloor0.4223L\rfloor\). For \(k>J_0\) set
\[
 U_k=\{T\ {\rm odd},\,j_T\ge k\},\qquad
 E_k=\mathbb E_{\theta_*}^{(2)}
       [1_{U_k}\Delta_k^\circ(D)\Delta_k^\circ(D')]
     =\mathbb E_{\theta_*}
       [1_{U_k}\,\mathbb E_{\theta_*}(\Delta_k^\circ\mid\mathscr E)^2].
\]
We get a bound even beyond the last available test.
\[
                 0\le E_k\le \exp(-A_3L+o(L))
                           \qquad(k>J_0).                          \tag{66}
\]
Indeed both twists must have finite order at least \(k-1\),
so (61) applies directly from \(k=J_0+2\). For \(k=J_0+1\)
use (61) with \(j=J_0\), valid by the same strict margins.
Likewise
the bound holds for the second moment of the conditional mean
of \(Z_k^\circ-1_{H^+=\infty}\) at \(k>J_0\).
The unmodified pair of primitive averages has the same upper
bound in absolute value but retains infinite survivors.

A sufficient **open** estimate for (17) at \(y_1\) is
\[
                    \sum_{J_0<k\le C}64^k E_k\le e^{o(L)}.         \tag{67}
\]
One can omit pairs with \(D=D'\) in the left side since
\(64^C e^{-20L}=o(1)\). For just the \(n_1=3\) part of (17)
one can insert that common indicator in \(E_k\).
To see the implication,
iterate (65) to obtain, for \(j=j_T>J_0\),
\[
 8^j d_j^\circ
   =8^{J_0}d_{J_0}^\circ+
        \tfrac78\sum_{J_0<k\le j}8^k\Delta_k^\circ .              \tag{68}
\]
The initial term on these fibres is exponentially negligible.
Indeed \(T\le v-2J_0\). Changing from \(\theta_*\) to
\(\theta=1.016\) and using (50) costs at most
\[
 e^{\Delta_\theta L+2\theta J_0+o(L)}
       (8^{-J_0}+e^{-K_3(\theta)L})=o(1)
\]
by the margins after (59). For the sum, \(U_k\) is exterior
measurable, so its contribution in absolute mean after taking
the conditional means is at most
\[
 \left(\sum_{k>J_0}\mathbb P_{\theta_*}(U_k)\right)^{1/2}
 \left(\sum_{k>J_0}64^k E_k\right)^{1/2}.
\]
The first factor is exponentially small by (10) and a fixed
negative shift of tilt, since \(T\le (x_*-2s+o(1))L\) with
\(s=0.4223\). All sums stop by \(C\). For this upper bound
we dropped the restriction to \(U\). Together with (3) on the
cut this proves sufficiency. A direct estimate in (68) can use
cancellation across exteriors and heights, so we do not claim
necessity of (67).

### Why the second moment bound still leaves a gap

The discrepancy in scales in (66)–(67) is real for these test
means. Use the actual first spaces and boxes at \(\theta_*\).
On \(n_1=3\) repeat the flag construction of (47) on the whole
interval \([\delta L,(1-\delta)L]\), with thresholds
\[
 t_g=D_*\left(\xi_{\theta_*}/64+
           \nu_{\theta_*}4^{-1/p_g}\right),\qquad t=\sum_g t_g.
\]
Multiply the all-zero intensity by \(1/64\) and the intensities
of single-plane marks in group \(g\) by \(4^{-1/p_g}\).
Require the individual upper counts \(\lfloor t_g L\rfloor\).
The proof of (47), with unchanged transpositions in the top
interval, gives an exterior event of mass at least
\(\exp(-(A_3-2ct)L+o(L))\). In fact the common charge is
\(6c\) and the single charges are \(2c/p_g\), giving the
subtracted term \(2ct\) in the factorial count. We can include
\(2.98<T/L<2.99\) in the event. To check this, put
\[
 M_b=1-8^{-b}(1+7(2^b-1))+
      8^{-b}\left(1/64+(2^b-1)\sum_g p_g4^{-1/p_g}\right).
\]
The limiting target for \(T/L\) in that count, as \(\tau\)
decreases, is
\((u/2)(1-D_*+D_*M_1)+(u^2/3)(1-D_*+D_*M_2)\)
with \(u=\sqrt8\), strictly inside the indicated interval.

Select a witnessing flag from the exterior data. Use the
uniform annihilator choices after (47) with these thresholds.
All available tests have zero mean on their histories, even
given the exterior. Indeed a plane in group \(g\) has depth
at most \(\lfloor t_g L\rfloor\), and every available character
is outside the forced subspace. Once past the last threshold
the surviving conditional mass is \(2^{-tL+O(1)}\).
Here \(t_3<0.18\) and \(j_T/L>0.54\) eventually. Continue
that mass either forever or to a drop precisely at \(j_T\).
Use independent abstract path draws given the prime and first
data, and fresh uniform forms off the event. These are models
for the test means. They make no assertion about the actual
completions.

The squared survivor probability on this event alone has
integral at least \(\exp(-A_3L+o(L))\) in either model. In the
finite version the same lower bound holds for
\(\sum_{k>J_0}E_k\) by (65) at \(k=j_T\), while this part
contributes zero there in the infinite version. In the finite
version the contribution to (17) is at least
\[
          \exp\big((0.54\ell-A_3+ct)L+o(L)\big),
                   \qquad 0.54\ell-A_3+ct>0.14 .
\]
Thus the pair estimate is sharp in exponential rate for the
available conditional tests. A bound for the signed differences
on the remaining fibres, or another input distinguishing the
two continuations at the scale of (17), is still needed. The
arithmetic content of (61) is a restriction on how often two
such survivors can share an exterior. Taking its square root
does not improve the single-twist bound (50).

## Evidence and limits

These are internal written deductions. The only derivative input
is the cited preprint, pinned in the [December source record](HECKE_BSD.md#external-inputs-and-their-scope)
at commit 0364b3e06d1c3b91010358658966a9ae79491f15.
Its normalization and the assembly on p. 7 were inspected. No
external proof chain or formal development was replayed. The
arithmetic estimates inherit the first-matrix and growing-field
prefix arguments of the central proof. For the longer cutoff,
review especially the use of one presentation on the whole grid,
the local phase at a moving prime,
the passage from a free cocycle to a section in (25), and the
joint count before (26). The proof of (21)–(30) is internal.
The class identities (31)–(35) use only the lifting kernels and
alternation. The removal of tested terms and the lower bound (39)
use (24). For (39) check in particular the two different eligibility
probabilities and the use of just one sign after the common depth.
Equations (42)–(43) inherit (24) and the first-space comparison.
Check in particular the common-row cost in (45), the prefix
weight on late entry to three, and the simultaneous upper
counts in (47). The sharpness statement concerns the specified
test information. It leaves (37) open at its original cap.
For (48)–(59) review especially the sparse free assignments,
the reversal in (55), the smoothing and powers of the field
degree in (56), and the loss of one plane before (59).
The relative law of lift matrices includes averaging the basis
lifts. The zero-matrix assertion is independent of those choices.

For (60)–(68) check especially the exterior weight in (62),
the covering argument for unavailable planes, the conditional moment at entry
to three and the common first-space cost in the last flag count.
The sufficient estimate (67) remains open.

From the repository root with Python 3.12.3 and PARI/GP 2.15.4 the
following internal checks passed.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_growing_sha.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_valuation_transition.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_derivative_transition.py
~~~

The first three checks have the [earlier finite scopes](HECKE_VALUATION_TRANSITION.md#scope-and-evidence).
The [last check](hecke-slice-profiles/replay/check_derivative_transition.py)
brackets the rates, roots and the margin for (18) by rational
series bounds. It also checks the odd nullity contraction through
dimension 31 and conditional order probabilities through half-length
36 by the bordering recurrence. In dimension three the probability
of half-length \(j\ge1\) given that initial dimension is
\(7\cdot8^{-j}\), including the final drop. The same checker brackets (20)
and the two improved cutoffs, checks the weighted triple estimate
through dimension 31, and tests scalar mixed differences through
four early variables, including a failure with odd early inertia.
It enumerates the classes through height five for a divisible line
with one hyperbolic pair of length one through six, a divisible
three-space, a line with pairs of lengths \((1,3)\) or \((2,2)\),
and a divisible three-space with a pair of length one. It compares
the obstruction with explicit doubling, tests the signed counts,
the difference formula, the discounted identity in dimension three
and the margins in (39). It also enumerates the 42 wedges and all
128 subsets of tests, checks the annihilator distributions and
row counts, brackets (41), (46) and the new cutoffs with rational
arithmetic, and verifies the points, prime factors and residue
tests for 6041. It also checks the two-step image on single hyperbolic pairs,
the 512 basis lifts for each of eight low digits modulo four,
the primitive characters, both tilts in (48) and (57), the flag
margin and the critical cut. It brackets both pair rates, the margins in (63)–(64)
and the critical flag costs. It checks (65) and (68) on odd
paths starting through dimension nine with six steps and constant
continuation, and checks conditional squaring on three unequal
fibres. These checks do not test the Galois argument, the actual
pair distribution, equidistribution, the asymptotics or the
missing moment.
