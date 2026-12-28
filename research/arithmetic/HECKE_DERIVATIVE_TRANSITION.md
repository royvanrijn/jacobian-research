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
exactly under every Tamagawa tilt.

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

## Evidence and limits

These are internal written deductions. The only derivative input
is the cited preprint, pinned in the [December source record](HECKE_BSD.md#external-inputs-and-their-scope)
at commit 0364b3e06d1c3b91010358658966a9ae79491f15.
Its normalization and the assembly on p. 7 were inspected. No
external proof chain or formal development was replayed. The
arithmetic estimates inherit the first-matrix and growing-field
prefix arguments of the central proof. The main additional review
points are the two-sided cost of the shortage in (13) and the
first-dimension truncation before applying the inverse weight.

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
\(7\cdot8^{-j}\), including the final drop. These checks do not
test equidistribution, the asymptotics or the missing moment.
