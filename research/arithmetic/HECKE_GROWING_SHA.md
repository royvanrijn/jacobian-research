# Frequencies of growing two-primary Tate–Shafarevich groups

For the curve \(E=[1,-1,1,-9,-8]\) of conductor 431, take positive
odd fundamental discriminants \(D\le X\) prime to 431, uniformly.
Write
\[
 L=\log\log X,\qquad A=\Sha(E_D/\mathbb Q)[2^\infty],\qquad
 G_j=(\mathbb Z/2^j\mathbb Z)^2,\qquad
 c=\prod_{i\ge1}(1-2^{1-2i}).
\]
For integers \(j\to\infty\), \(j\le C\log L\) with **any fixed** \(C>0\),
\[
 \boxed{\mathbb P(A\simeq G_j)\sim \tfrac{2c}{3}\,2^{-j},\qquad
 \mathbb P(A\simeq G_j\mid L(E_D,1)\ne0)\sim\tfrac{4c}{3}\,2^{-j}.}   \tag{1}
\]
The factor two matters. Almost all occurrences in this range
have rank zero. Among nonvanishing twists with first Selmer
dimension two, the corresponding probability is asymptotic to
\(2^{-j}\). This includes the final drop to zero.

There are two estimates for Selmer paths.
The [shorter proof](#the-logarithmic-range-directly) uses the existing
boxes and suffices throughout \(j\le C\log L\). The
[second estimate](#a-power-of-the-logarithm-in-the-error) gives (1)
up to a small positive multiple of \(L\) itself. The point is that
the late inertia maps need only **span** their space. This allows
first dimensions of order \(\sqrt L\) in the argument.

## Ranges and results

Use the [family, parity and comparison (2)–(3)](HECKE_CENTRAL_VALUATIONS.md#the-family-and-its-parity).
Thus one can take either discriminant sign or their union, with
\(0<|D|\le X,\ D\equiv1\bmod4\) squarefree, \((D,N)=1\).
Use the full real Néron period. The fixed curve satisfies the
finite ordinary criterion there
(odd squarefree conductor \(N>1\), ordinary at two, negative minimal
discriminant with odd bad valuations, full \(S_3\) image at two and
both layer tests). All six examples apply. Put
\[
 \begin{aligned}
 V&=v_2(L(E_D,1)/\Omega_{E_D}),\quad v_2(0)=\infty,\quad
 \mathcal N=\{V<\infty\},\quad (-1)^e=w(E),\quad e\in\{0,1\},\\
 T&=\sum_{p\mid D}\dim_{\mathbb F_2}E[2]^{\mathrm{Fr}_p},\qquad
 S=\lambda(E_D)-\lambda(E),\quad
 \sigma=\sqrt{7L/6},\quad x_m=(m-5L/6)/\sigma .
 \end{aligned}
\]
On \(\mathcal N\), the rank is zero, \(A\) is finite and
\(V=T+2H(A)\) where \(H(G)=\tfrac12\log_2|G|\). Write
\(J(G)=\log_2\operatorname{exp}(G)\) for the logarithm of the largest elementary
divisor, with \(J(0)=0\). Events about \(H,J\) below require finiteness.
Write \(\nu=\nu_0\) for the [even chain law (5)](HECKE_CENTRAL_VALUATIONS.md#joint-laws).

Allow an optional condition \(F=\{S=s\}\) in either of the
following ranges, or take \(F\) to be the whole family. Put \(t=2L/3\).
For any fixed \(M>0\) and integer \(k\), take
\[
 |2k/t-\log_2 t|\le M,\qquad
 s=2k\quad\text{or}\quad s=B+2k,\qquad
 B\text{ a power of two},\quad L^4\le B\le\exp(L^{1/3}/2).          \tag{2}
\]
These prescribe **one exact degree**. The second choice translates
the window by one large prime contribution.

**Theorem (Relative group, order and exponent laws).**
Choose any row of the table. Let \(D_j\)
denote the indicated event and \(a_j\) its exact model mass.

| \(D_j\) | \(a_j\) | Equivalent as \(j\to\infty\) |
|---|---|---|
| \(A\simeq G_j\) | \((4c/3)2^{-j}\) | \((4c/3)2^{-j}\) |
| \(H(A)=j\) | \(c\,2^{-j}/\prod_{i=1}^j(1-4^{-i})\) | \(c\,2^{-j}/\prod_{i\ge1}(1-4^{-i})\) |
| \(J(A)=j\) | \(\nu(J=j)\) | \((7/12)2^{-j}\) |
| \(J(A)\ge j\) | \(\nu(J\ge j)\) | \((7/6)2^{-j}\) |

For some \(\delta_E>0\), uniformly for integers \(1\le j\le\delta_E L\),
\[
 \begin{aligned}
 \mathbb P(D_j\mid\mathcal N,F)&\sim a_j,\\
 \mathbb P(D_j\mid F)&\sim a_j/2\qquad(j\to\infty),\\
 \frac{\sigma}{2a_j}\mathbb P(D_j,V=v\mid\mathcal N,F)
      &=\varphi(x_{v-2j})+o(1)\qquad(v\equiv e\bmod2).
 \end{aligned}                                                      \tag{3}
\]
Here \(\varphi\) is the standard normal density. The last line is
uniform over the **entire** finite lattice. Thus for bounded \(x_v\)
and \(j=O(\sqrt L)\),
\[
 \boxed{\mathbb P(D_j\mid V=v,F)
     \sim a_j\,\frac{\varphi(x_{v-2j})}{\varphi(x_v)}
     =a_j\exp\left(\frac{2j x_v}{\sigma}-\frac{2j^2}{\sigma^2}\right).} \tag{4}
\]
In particular the correction tends to one for \(j=o(\sqrt L)\).
For \(j/\sqrt L\to\infty\) within (3) the same conditional mass
is \(o(a_j)\) in this window. No relative Gaussian estimate in an
unbounded tail is used. On \(\mathcal N,F\), the first line also
holds for **any** group event of model mass at least \(e^{-\delta_E L}\)
after shrinking \(\delta_E\).

The two lines without \(V=v\) hold even for any event \(F\) determined
by the counts of the individual prime payoffs and having probability
at least \(e^{-\delta_E L}\). The central windows in (2) always
qualify. Arbitrarily thin fibres need separate arguments. At 431
the [minimum degree two](HECKE_FIXED_LAMBDA_SHA.md#the-local-contributions)
forces \(A=0\).

**Corollary (Large groups by discriminant).**
There is \(\kappa_E>0\) such that for every sufficiently large \(X\)
there are \(\gg_E X/(\log X)^{\kappa_E}\) nonvanishing twists
with \(A\simeq G_j\) for \(j=\lfloor\kappa_E\log_2\log X\rfloor\).
In particular, on \(\mathcal N\) up to this height,
\[
 \max\operatorname{exp}(A)\gg_E(\log X)^{\kappa_E},\qquad
 \max |A|\gg_E(\log X)^{2\kappa_E}.                                 \tag{5}
\]
Both bounds hold on every fibre (2). If one also prescribes a finite
\(v\equiv e\bmod2\) with bounded \(x_v\), the maximum exponent there
exceeds \(\exp(K\sqrt L)\) for every fixed \(K>0\) eventually.
These are existence bounds with many witnesses. They give no upper
estimate for the maximum.

## Model calculations

Write \(n_i=\dim_{\mathbb F_2}2^{i-1}\operatorname{Sel}_{2^\infty}
(E_D/\mathbb Q)[2^i]\). We use the [parity chains](HECKE_ST_PETERSBURG.md#independence-before-rescaling)
\(\Pi_b\), \(b=0,1\), with starting law \(p_b\) and alternating
nullity transition \(P\). The path tends to \(b\) under \(\Pi_b\).
For an actual path, its limit is the Selmer corank and the
multiplicities \(n_i-n_{i+1}\) describe the cyclic factors of the
[quotient of \(A\) by its divisible part](HECKE_ST_PETERSBURG.md#the-group-and-the-rank).
In particular a finite \(A\) always agrees with this quotient.
We write \(\nu_b\) for the model quotient law.

For \(b=0\), \(p_0(2)=4c/3\). A binary alternating matrix of size
two has just one free bit. Thus a path starting at two, staying
there through \(n_j\) and dropping to zero at \(n_{j+1}\) has
conditional probability \(2^{-j}\). The other rows require more
than this path.

Put \(d_r=\prod_{i=1}^r(1-2^{-i})\), \(u_r=\prod_{i=1}^r(1-4^{-i})\),
with empty products one. For a doubled group \(G\), let \(k_i\)
be half the number of cyclic factors of order at least \(2^i\),
so \(H=\sum k_i,\ J=\max\{i:k_i>0\}\) for nontrivial \(G\).
For \(b\ge0\) integral define
\[
 c_b=\prod_{i>b}(1-2^{1-2i}),\qquad
 \nu_b(G)=c_b\prod_{i\ge1}
       \frac{2^{-k_i(2k_i+2b-1)}}{u_{k_i-k_{i+1}}}.                 \tag{6}
\]
For \(b=0,1\) this follows by telescoping the chain at \(b+2k_i\).
Indeed \(P(n,r)=2^{-\binom r2}d_n/(d_r u_{(n-r)/2})\) for allowed
nullities. Choose the radical (the Gaussian binomial count) and
a nonsingular alternating form on the quotient. In dimension \(2m\)
the nonsingular fraction is \(d_{2m}/u_m\), by counting symplectic
bases, successively choosing a nonzero vector, a partner pairing
to one, then a basis in the orthogonal complement. The terminal
constant is \(c/d_b=c_b\) for these two parities. For general
\(b\), (6) is the probability law obtained by weighting \(\nu_0\)
by \(4^{-bH}\) and normalizing, since the
[order generating function \(Q\)](HECKE_CENTRAL_VALUATIONS.md#the-exact-excess-over-the-tamagawa-sum)
gives \(Q(4^{-b})=c/c_b\). In particular
\[
 \nu_b(H=j)=c_b\,2^{-(2b+1)j}/u_j.                                  \tag{7}
\]

Remove one pair of largest cyclic factors of order \(2^j\).
The residual doubled group \(R\) has \(J(R)\le j\). In (6) one
adds one to each of its first \(j\) column lengths \(k_i(R)\)
to reverse this operation. The only changed denominator is at
\(i=j\). Thus with \(z_b=2^{-(2b+1)}\),
\[
 \nu_b(G_j\oplus R)=
 z_b^j\frac{c_b}{c_{b+2}}\,
 \frac{\nu_{b+2}(R)}{1-4^{-1-k_j(R)}}\qquad(J(R)\le j).              \tag{8}
\]
There is one such \(R\) even for a tie. For instance
\(\nu_0(G_1\oplus G_1)=c\,2^{-6}/u_2=c/45\), also obtained
from \(p_0(4)P(4,0)\) with \(P(4,0)=7/16\). This group
contributes to \(J=1\) and to \(H=2\). Taking \(R=0\) gives
\((4c_b/3)z_b^j\). Summing over \(R\) gives
\[
 \begin{aligned}
 \nu_b(J=j)&=z_b^j\left(\tfrac43(1-z_b)(1-z_b/4)
                           +O_b(z_{b+2}^j)\right),\\
 \nu_b(J\ge j)&=z_b^j\left(\tfrac43(1-z_b/4)
                           +O_b(z_{b+2}^j)\right).
 \end{aligned}                                                      \tag{9}
\]
Indeed the discrepancy from the factor \(4/3\) including the omitted
groups is bounded by \((4/3)\nu_{b+2}(H\ge j)\). The second
line sums a geometric tail. This also shows that given \(J=j\),
the residual group tends in total variation to \(\nu_{b+2}\).
For the valuation shift below it suffices that, under \(\nu_0\)
on **any** row of the table, \(H-j\) is uniformly tight. This
follows already from (7) and the lower bound \(a_j\gg2^{-j}\).

## Quantitative comparison of paths

Let \(C_*=(C_i)_{i\ge1}\) count primes dividing \(D\) with
contribution \(2^i\) to \(S\), so \(S=\sum 2^i C_i\). Put
\(b_m=(e+m)\bmod2\). Denote by \(\mathcal E(m,w)\) the sum
over all paths \(\mathbf r\) of
\[
 \left|\mathbb P(T=m,C_*=w,\mathbf n=\mathbf r)
       -\mathbb P(T=m,C_*=w)\Pi_{b_m}(\mathbf r)\right| .
\]
This keeps the full distribution of the prime data on the right.

**Theorem (Path comparison with a logarithmic saving).**
For some \(\gamma_E>0\),
\[
 \sum_{m,w}\mathcal E(m,w)
  +\sum_w\big|\mathbb E[1_{C_*=w}(-1)^{n_1}]\big|
       \ll_E e^{-\gamma_E L}.                                      \tag{10}
\]
In particular the first estimate keeps the actual parity, while
the second permits fair mixing after forgetting \(T\).

For comparison, [Smith II, v2, Case 2.13, Theorem 2.14 and §3.1](https://arxiv.org/pdf/2207.05143v2#page=10)
give an entire-path absolute error \(\exp(-c'\sqrt{\log\log\log H})\)
for the corresponding favoured twist family with fixed local
conditions and height \(H\). That estimate by itself can exceed
\(2^{-j}\) in (1). In [Smith I, v2, Theorem 6.2](https://arxiv.org/pdf/2207.05674v2#page=42)
condition (6.2) already costs order \(j^2\) for a path of twos.
We use the first moment estimates for multiple copies and the
bilinear theorem in those papers via the local arguments below.
The model comparison is with [Bhargava–Kane–Lenstra–Poonen–Rains,
Theorems 3.9 and 3.11](https://arxiv.org/pdf/1304.3971#page=9)
for \(p\)-adic alternating matrices, here \(p=2\). Equations
(6)–(9) were derived directly from the nullity chain.

### Recovering the first dimension

Here is a quantitative version of the
[parity moment argument](HECKE_ST_PETERSBURG_LOCAL.md#determining-the-distribution).
For \(a\ge0\) put \(J_a(n)=\prod_{l=0}^{a-1}(2^n-2^l)\).
On a box of parity \(b\), suppose that for \(1\le a\le h\),
\[
 \left|\mathbb E_{\rm box}J_a(n_1)-2^{a(a+1)/2}\right|\le \rho\le1.
\]
The target moments are exactly those of \(p_b\), by counting
ordered independent tuples in the radical. Then
\[
 \|\mathcal L_{\rm box}(n_1)-p_b\|_1
 \ll (h+1)\left(2^{-h(h+1)/2}+2^{O(h^2)}\rho\right).               \tag{11}
\]
Indeed use the Lagrange polynomials \(P_i\) of degree \(h\) for
the nodes \(x_l=2^{b+2l}\), \(0\le l\le h\), with
\(P_i(x_l)=1_{i=l}\). The denominator at \(i\) has magnitude
\[
 \prod_{l\ne i}|x_i-x_l|\gg x_i^i\prod_{l>i}x_l
     =2^{bh+h(h+1)+i(i-1)}
\]
by the positive product \(u_\infty^2\). On the remaining parity
nodes \(x=2^n>x_h\) the numerator is at most \(x^h\ll J_h(n)\).
Thus the absolute tail expectation under either law is
\(O(2^{-h(h+1)/2})\). The coefficients in the Newton basis
\(1,(x-1),(x-1)(x-2),\ldots\) are \(2^{O(h^2)}\) in magnitude.
Indeed the order \(a\) divided difference is a sum of the values
at \(2^l\) for \(0\le l\le a\), divided by products
of nonzero integer differences. Each value has this bound by
the product formula for \(P_i\). Comparison of expectations
now bounds each point mass through \(x_h\). The two tail
probabilities are smaller still by \(J_h(n)\gg x^h\) there. This proves (11).
The spacing on a single parity is essential to this estimate.

### The logarithmic range directly

**Proposition (Growing groups on the original boxes).**
Equations (1), (3) and (4) hold for every fixed \(C>0\) through
\(j\le C\log L\) on the fibres (2) or with no degree prescribed.
In particular the maximum exponent on each such family of
nonvanishing twists grows faster than every fixed power of \(L\).

For every fixed \(D_*>0\), on each retained box of the
[growing-depth lemma](HECKE_CENTRAL_VALUATIONS.md#a-quantitative-estimate-on-the-boxes)
the full path differs from \(\Pi_b\) in summed absolute masses by
\(O_{E,D_*}(L^{-D_*})\). In fact take
\(h=\lceil K\sqrt{\log L}\rceil\), \(K\) sufficiently large in
(11). The moment estimate at the start of that proof gives
\(\rho\ll e^{-c_0 L}\) for every fixed \(K\), so (11) costs
\(O(L^{-D_*})\). Apply contraction to replace the initial law
in the lemma at depth \(1+\lfloor K'\log L\rfloor\).
A model path that has not reached \(b\) by this depth has
\(H\ge 1+\lfloor K'\log L\rfloor\), hence probability
\(O(2^{-K'\log L})\) by (7). Choose \(K'\log 2>D_*\).
On matching prefixes that have reached \(b\), both tails are
forced by monotonicity and parity. This proves the claim without
an infinite sum of transition errors.

Consequently for any count event \(F\),
\[
 \sum_{m,w:\,w\in F}\mathcal E(m,w)
   \ll_{E,D_*} L^{-D_*}\mathbb P(F)+o(\exp(-L^{1/3})).              \tag{12}
\]
Here \(w\in F\) abbreviates membership in the defining set of
vectors. Every retained box fixes \(T,C_*\), and each discarded
unit of mass costs at most two. The second sum of (10) is
\(o(\exp(-L^{1/3}))\) by [the parity calculation (15)–(16)](HECKE_ST_PETERSBURG_LOCAL.md#the-lattice-law),
unchanged for either sign as in the
[box argument for signed twists](HECKE_CENTRAL_VALUATIONS.md#proof-of-the-lattice-estimate).
On (2) we have \(\mathbb P(F)\gg_M\exp(-L^{1/3}/2)\)
by the [local limits and their translates](HECKE_CENTRAL_VALUATIONS.md#translates-by-one-large-prime).
So the path errors after division by \(\mathbb P(F)\) are
\(O_{E,M,D_*}(L^{-D_*})\). Taking \(D_*>C\log 2+1\)
absorbs even \(\sigma/a_j\) for \(j\le C\log L\).
This proves the proposition by the [transfer below](#passing-to-rare-events),
using (12) throughout. The maximum assertion follows by taking
\(C\log 2\) above the desired power, since \(X\mathbb P(F)2^{-j}\)
tends uniformly to infinity.
For \(G_j\) alone one can dispense with (11) in this range.
The \(o(1)\) error at the first state two is multiplied by
\(2^{-j}\) before the additive transition error is incurred.

### A power of the logarithm in the error

We prove (10). This requires new choices of cutoffs in the
[prime boxes](HECKE_ST_PETERSBURG_LOCAL.md#partition-into-products-of-prime-intervals)
and in the [binary pairing argument](HECKE_CENTRAL_VALUATIONS.md#coordinates-during-differencing).
We use these boxes only to approximate the path **given the prime
data**. The Gaussian statements still use the original lattice
theorem. In particular we may now fix a small positive fraction of
all prime positions.

Write \(R(a)=\exp(\exp(aL))\). Keep \(U=E[2]\), \(K=\mathbb Q(U)\),
the fixed unpacked set \(V_0\), \(A_0=K(V_0)\), and put
\(g=|\operatorname{Gal}(A_0/\mathbb Q)|\). Choose constants in order
\[
 0<\tau<1/(100g),\qquad 0<\alpha\ll_E\tau,\qquad
 0<\xi\ll_E\alpha .
\]
The degree inequalities below specify how small they need to be.
Use moving primes from \(R(\alpha)\) up, large from left endpoint
\(R(\tau)\) up, the same relative interval width \(\exp(-L^2)\),
and dyadic modulus \(q=2^{\lceil\xi L\rceil+2}\).
Retain distinct moving intervals with all products in
\([\sqrt X,X]\). Require the following, with \(I\) all positions
outside \(V_0\).

* \(0.95L\le |I|\le1.05L\), at most \(2\alpha L\) small positions
  below \(R(\alpha)\), and at most \(2\tau L\) positions below the
  large range, including the small ones.
* For every class \(\mathcal C\) of \(\operatorname{Gal}(A_0/\mathbb Q)\),
  at least \(3|\mathcal C||I|/(4g)\) large positions of this class.
* At least \(L/300\) moving positions acting by three-cycles on
  \(U\) with intervals inside \([R(0.10),R(0.14)]\), and at least
  \(L/(10g)\) identity positions in the full fixed group with
  left endpoint above \(R(0.80)\). Call them early and late.

All these exclusions together cost \(O_E(e^{-\eta_1 L})\) for some \(\eta_1>0\).
For details, use the divisor moment bound in the box proof with
\(r=\lfloor\epsilon L\rfloor,\ Y=X^{1/(10r)}\). For any fixed
positive deviation \(a L\) and mean \(B'=O_E(L)\) the cost is
\[
 \left(\frac{C_0r(B'+r)}{a^2 L^2}\right)^r
       +O\left(\frac{4^rY^{2r}}{X(aL)^{2r}}\right).
\]
Choose \(\epsilon>0\) small enough for all the finitely many
deviations and for the at most \(10r\) larger factors. The
corresponding reciprocal sums through \(Y,R(\alpha),2R(\tau)\)
are \(L+o(L),\alpha L+O(1),\tau L+O(1)\). For the class counts
use \([2R(\tau),Y]\) with mean
\((1-\tau)|\mathcal C|L/g+o(L)\). For the two special sets use
\([R(0.11),R(0.13)]\) and \([R(0.81),Y]\) with means
\(0.02L/3+o(L)\) and \(0.19L/g+o(L)\), by fixed-field Chebotarev.
All cutoffs have a fixed positive margin. Endpoints, duplicate
intervals and restriction to either sign have the same bounds
as in the box proof.

We give the uniformity details for the
[interval estimates](HECKE_ST_PETERSBURG_LOCAL.md#uniform-chebotarev-estimates).
Use \(A_0(\zeta_q)\) on all moving positions and
\(P(\zeta_q)\) with \(P=K(V_0\cup\{\text{small primes}\})\)
on large ones. For each field, its degree and the logarithm
of its absolute discriminant are at most, respectively for the
two choices,
\[
 \exp((C_E\xi+o(1))L),\qquad
 \exp((C_E(\alpha+\xi)+o(1))L).
\]
Indeed the extra binary dimension is \(O_E(1+2\alpha L)\)
in the second field. Its ramified primes have sum of logarithms
\(O_E(1+L\exp(\alpha L))\), while the first has fixed support.
Apply the different estimate in the cited proof. Take
\(C_E(\alpha+\xi)<\tau/10,\ C_E\xi<\alpha/10\).
[Smith II, Theorem 8.6 and Proposition 8.7](https://arxiv.org/pdf/2207.05143v2#page=45)
now apply to these normal fields with exceptional-zero parameters
\(R(\alpha/2),R(\tau/2)\). The possible exceptional radicand
has size at least a constant times the logarithm of the parameter.
In the first case its support cannot lie in the fixed set. In
the second discard small parts containing its support outside
\(V_0\), of probability \(O_E(e^{-\tau L/2})\) by counting
multiples. In both cases for lower endpoint \(Y_0\) the quantity
\(\log Y_0\) exceeds ten times the degree times the squared
logarithmic discriminant. The zero gap times \(\log Y_0\)
and the square root of \(\log Y_0\) divided by the degree
are exponentially large in \(L\). Thus the relative class error
is \(O(e^{-L^6})\) even after interval subtraction and restriction
to a nonempty class and compatible residue.

Refine by the exact class and residue as in the
[grid construction](HECKE_ST_PETERSBURG_LOCAL.md#passing-to-a-grid).
Omit moving contributions above \(2^{\lceil\xi L\rceil}\), costing
\(O(L2^{-\lceil\xi L\rceil}+Le^{-L^6})\). Every remaining box
fixes \(T,C_*\). For the parity estimate use coarse boxes before
class exclusions, fixing also each moving residue modulo four. Conditional on the residue modulo four, the independent
moving marks have mean absolute conditional sign \(2/3\) averaged
over a payoff, by (15) of the grid proof. There are \(\gg L\) moving primes.
Hence their product gives the second bound of (10) after averaging,
with all the stated errors. The choice of representatives still
gives [Smith II, Assumption 7.6](https://arxiv.org/pdf/2207.05143v2#page=39)
since \(2\tau L\le |I|/(8g)\), with room for rounding in the class
counts. Each moving prime set has size at least its upper endpoint
times \(\exp(-O_E(L^2))\). The
[two character maxima (19)](HECKE_ST_PETERSBURG_LOCAL.md#cancellation-after-imposing-the-residues)
remain \(O_E(e^{-L^5})\). The bilinear saving uses the minimum
endpoint \(R(\alpha)\), and the one-variable estimate uses exactly
the second interval field above. The intersections with the dyadic
fields are unchanged. These arguments use a single nontrivial
symbol character even for multiple copies.

### Spanning by late inertia

Separate the late positions deterministically into two halves.
For a first space \(F_1\) write \(M_p:F_1\to U\) for its inertia
map at a late position. These are the tuple coordinates of
the grid proof. The section at this prime has its prescribed
inertia, and the fixed class and all other sections are unramified
there. Normalization by a coboundary leaves this value unchanged
since inertia acts trivially on \(U\). Except on box mass \(O_E(e^{-\eta_2 L})\), the maps in
**each half** span \(\operatorname{Hom}(F_1,U)\).

To prove this and the initial law together, take \(h=\lfloor
\epsilon_1\sqrt L\rfloor\) for a sufficiently small fixed
\(\epsilon_1>0\). For \(1\le a\le h\) use the
[ordered tuple calculation](HECKE_ST_PETERSBURG_LOCAL.md#first-layer-moments-on-each-refined-box)
with \(a\) copies. Before the local equations, the inertia vectors
of a tuple in a given half are independent uniform elements of
\(U^a\). The chance of failure to span is at most
\(2^{2a}\,2^{-\lfloor L/(20g)\rfloor}\), by the union bound
over nonzero linear functionals. The local equations cost at most
\(2^{O_E(a)}\). Spanning implies full ramification. Indeed already
the differences of the translates of each vector by a fixed
three-cycle and the identity give the image under an invertible
operator. Thus full parameters exist and the bad fraction among
them is exponentially small.

By [Smith II, Proposition 7.7](https://arxiv.org/pdf/2207.05143v2#page=39)
with both copy parameters \(a\), corank \(2a\) and trivial
invariants, the error for the whole set or the bad subset is
\[
 \le \exp(-|I|/(8g)+O_E(a^2))+\exp(O_E(aL))O_E(e^{-L^5}).
\]
The absence of cancellable maps and the identification with
independent tuples are as in the ordered tuple calculation,
using that all elements of the fixed group occur. The constant
in the proposition depends only on the starting tuple. Decreasing
\(\epsilon_1\), the bad fraction times \(2^{a(a+1)/2}\) and this
error are both exponentially small. We obtain the hypotheses
of (11) with \(\rho\ll e^{-\eta_3 L}\) for a fixed \(\eta_3>0\)
independent of further decreases in \(\epsilon_1\). Choose it
small enough also to absorb \(2^{O(h^2)}\) in (11). This proves
exponential accuracy for the initial distribution. Moreover
\(\mathbb P_{\rm box}(n_1>h)\ll 2^{-h(h-1)/2}\) by the \(h\)-th
moment. For each possible positive dimension through \(h\), a
basis of a bad space is a bad independent tuple, so summing the
subset bounds proves the spanning assertion. Dimension zero
requires no test.

For two linear maps define the alternating form
\[
 D(M,N)(x,y)=e_U(Mx,Ny)+e_U(My,Nx),
\]
where the Weil pairing is written in binary notation. This is
bilinear in \(M,N\). For rank-one maps \(\ell u,\ell' u'\)
with \(e_U(u,u')=1\) the form is \(\ell\wedge\ell'\).
It follows by expanding in the two spans that **every** nonzero
wedge \(w\) on a surviving space is detected by some
\(D(M_p,M_q)\) with one position in each half. Here we view
\(w\) in \(\bigwedge^2 F_1\). This avoids requiring a specific
map to occur on a basis of growing size.

### Linear depth

Take \(1\le l\le\lfloor\epsilon_2 L\rfloor\) with \(\epsilon_2>0\)
sufficiently small. We check the use of the
[reduction of a signed test](HECKE_CENTRAL_VALUATIONS.md#reducing-a-test-to-binary-lifts)
in this range. Fix the good first space in the common coordinates,
the previous forms and a nonzero wedge \(w\) at level \(l\).
Select \(p,q\) as just proved and \(l\) early positions. The
square-class labels, the repeated quadratic restrictions and
the Fourier expansions through (18) there use only the fixed
inertia maps and the sum projections. For clarity, at each
duplication of height at least two the orthogonal lift identity
lowers the height by one. Translation on all full-index forms
by pullback of a common form \(\beta\) on \(F_1\) preserves the
kernel tests and changes the sign by \((-1)^{\beta(w)}\).
Hence every surviving Fourier term still has sum of projected
full-index wedges \(w\). The last duplication uses the binary
sequence (19) with no condition on its middle space.

In the [last two prime calculation](HECKE_CENTRAL_VALUATIONS.md#the-last-two-primes),
toggle all entries (22) over the residual identity. Proper-index
data are fixed since the norm has even multiplicity there. For
the full index the change in the lift at \(q\) is the unramified
diagonal of the total inertia at \(p\), and conversely. Pairing
with the other input gives, on the sum projections, exactly
\(D(M_p,M_q)\). This calculation precedes the rank-one substitution
in that proof. It therefore changes the combined bit by
\(D(M_p,M_q)(w)=1\) for the actual maps as well. This is the
only change in the algebra of the signed test. Its uniform symbol
sum vanishes.

Here are explicit size margins for the
[uniform error argument](HECKE_CENTRAL_VALUATIONS.md#uniform-errors).
Take \(\epsilon_2<1/300\), decreasing it further below. All estimates
are before division by any specified history probability.

1. At depth \(d\le l\) there are at most \(3^d\) varieties, with
   binary modules of dimension at most \(2^{d+1}\). The common
   coordinates have length \(O_E((1+L)2^{d+1})\) per space.
   Subspaces, linear maps and forms are given by matrices of
   at most quadratic size in the total coordinate length. There
   are at most \(l\) levels of forms, and the initial prime labels
   use \(O_E(lL)\) bits. Thus before the final two-prime partition
   the logarithm of the number of choices per step, including
   Fourier characters, is at most
   \((1+L)^{O(1)}\exp(O(l))\). The same bound with a larger
   constant covers their product over the steps in the sense
   of adding logarithms, even with a factor \(2^l\) for repeated
   squaring. We can make this logarithmic bound \(\le e^{0.04L}\).
2. The splitting field \(F'\) at the final step has degree
   \(n=6\cdot2^l\), ramified only at the fixed places and the
   early pairs. Thus
   \(\log|\Delta_{F'}|\le\exp((0.14+O(\epsilon_2)+o(1))L)\)
   by the different bound. Including \(O_E(L)\) frozen primes
   and unpacking by [Smith I, Proposition 3.12](https://arxiv.org/pdf/2207.05674v2#page=16)
   gives the same bound for \(|\Sigma|\), by the class number
   estimate preceding (5.6) there. By (5.6) it also holds with
   enlarged absolute constants in the \(O(\epsilon_2)\) for
   \(\log[F'(\Sigma):\mathbb Q]\). We may demand that all three
   bounds be \(\le e^{0.17L}\), with \(n,3^l\le e^{0.01L}\).
3. For each module \(W\) the dimension of the fixed global
   space in (20) of the signed test proof is at most
   \(\dim W\log_2[F'(\Sigma):\mathbb Q]\), by evaluation on
   generators. The sum of the local dimensions is
   \(O((1+|\Sigma|)\dim W)\). Including all modules the total
   dimension is at most \(e^{0.21L}\). Recording restriction
   and lift matrices, evaluations, local conditions, classes
   and symbols thus takes at most \(e^{0.5L}\) bits. For the
   classes it suffices to record a Frobenius in \(F'(\Sigma)\).
   This partition occurs after all duplications.
4. [Smith I, Theorem 5.2](https://arxiv.org/pdf/2207.05674v2#page=35)
   applies to the separate subsets. The prime lifts are distinct
   above \(A_0\subset F'(\Sigma)\) in the sense that their
   restrictions to \(A_0\) are distinct. Its prefactor has
   logarithm \(O(n(|\Sigma|+\log\log(2|\Delta_{F'}|))+
   \log|\Delta_{F'}|)\). The late endpoints have logarithms at
   least \(e^{0.80L}\). Summing over the data and normalizing
   by the original sizes therefore costs at most
   \[
        \exp\left(e^{0.55L}-\frac{e^{0.80L}}{3n+2}\right)
              \le \exp(-e^{0.70L}).
   \]
   The positive powers of both endpoints in the unnormalized
   bound allow the original endpoints even for very small subsets.

The rational-prime diagonals under duplication cost at most
\(\exp(-\tfrac12 e^{0.10L})\) by the early prime set sizes and
bounded lift multiplicities. At most \(l\) square roots divide
the negative exponents by at most \(2^l\le e^{0.01L}\). The
losses in item 1 still leave an error \(O(\exp(-e^{0.07L}))\)
for a signed test even summed over first spaces, histories and
next forms. Fourier inversion compares each next form to a
uniform form times the **actual** preceding mass. Summing over
the levels by contraction and restoring the exceptional first
spaces proves a prefix estimate \(O_E(e^{-\eta_4 L})\) including
the starting law, through dimension \(1+\lfloor\epsilon_2 L\rfloor\).
As in (12), (7) makes the probability of a still undecided tail
exponentially small. Averaging over boxes and adding the exclusions
proves (10). All constants in this construction are fixed before
taking \(X\to\infty\).

## Passing to rare events

We prove (3)–(5). Take \(\delta_E>0\) so small that
\(10\delta_E<\gamma_E\). Write \(P_F=\mathbb P(\,\cdot\mid F)\)
and \(\Delta=e^{-\gamma_E L}/\mathbb P(F)\).
By (10), under \(P_F\) the parity masses are \(1/2+O_E(\Delta)\),
and the joint law of \(T\) and the path differs in summed
absolute masses by \(O_E(\Delta)\) from drawing \(T\) with
its actual conditional law and then a path of parity \(b_T\).
In particular
\[
 P_F(\mathcal N)=\tfrac12+O_E(\Delta),\qquad
 P_F(\text{Selmer corank}\ge2)=O_E(\Delta).                          \tag{13}
\]
Indeed on reaching zero the comparison (2) of the central
valuation theorem gives \(\mathcal N\), with the actual group
specified by the path. On reaching one, if \(A\) is finite,
it equals the finite quotient read from the path. Thus for
any set \(\mathcal D\) of finite doubled groups,
\[
 \begin{aligned}
 P_F(\mathcal N,A\in\mathcal D)&=\tfrac12\nu_0(\mathcal D)+O_E(\Delta),\\
 P_F(\mathcal N^c,A\in\mathcal D)&\le\tfrac12\nu_1(\mathcal D)+O_E(\Delta).
 \end{aligned}                                                      \tag{14}
\]
For the four events, \(\nu_1(\mathcal D)\ll 8^{-j}\) by (7)
since \(H\ge j\). In particular
\[
 P_F(A\simeq G_j)=\tfrac{2c}{3}2^{-j}+O_E(8^{-j}+\Delta).
\]
This proves the first two lines of (3),
including the all-twist equivalent for growing \(j\), without
needing to identify the Mordell–Weil rank on the odd branch.
The same reasoning gives \(P_F(n_1=2\mid\mathcal N)=4c/3+O_E(\Delta)\),
so division gives the conditional survival law in the introduction.
At fixed \(j\) the odd term cannot just be dropped.

For the last line of (3) restrict \(F\) again to (2) or no
condition. Since \(V=T+2H\) on absorption at zero, for
\(v\equiv e\bmod2\) comparison of the **joint** measures gives
\[
 P_F(V=v,A\in\mathcal D)=
 \sum_{G\in\mathcal D}\nu_0(G) P_F(T=v-2H(G))+O_E(\Delta).           \tag{15}
\]
The error is paid once, however many groups are in the sum.
Each shift selects the even branch by (3) of the central valuation
theorem. The [lattice estimate (4) and its marginals](HECKE_CENTRAL_VALUATIONS.md#joint-laws)
give \(\sigma P_F(T=m)=\varphi(x_m)+o(1)\) uniformly over all
integers \(m\), using the positive compact lower bound for the
phase density when dividing. Thus the local limit error in
(15) after multiplication by \(\sigma\) is \(o(1)\nu_0(\mathcal D)\).
For a row of the table, \(\sigma\Delta=o(a_j)\), and tightness
of \(H-j\) on the row gives
\[
 \frac1{a_j}\sum_{G\in\mathcal D}\nu_0(G)\varphi(x_{v-2H(G)})
          =\varphi(x_{v-2j})+o(1).
\]
Use uniform continuity first for \(H-j\) bounded, then the
uniform tail. Divide by (13) to obtain (3). Taking all groups
in (15) gives \(\sigma P_F(V=v)=\varphi(x_v)+o(1)\), also
the [common-valuation law (17)](HECKE_CENTRAL_VALUATIONS.md#summation-at-a-common-valuation)
after normalization. The ratio gives (4) and the stated upper
estimate beyond the Gaussian scale. On the original boxes,
(12) works in the same argument for \(j\le C\log L\) on (2)
or with no degree prescribed, using \(O(L^{-D_*})\) in place
of \(O_E(\Delta)\).

Finally choose \(0<\kappa_E<\delta_E\log 2\).
The family size is \(\asymp_E X\) by the
[squarefree count](HECKE_ST_PETERSBURG.md#divisibility-and-the-critical-range).
With \(j=\lfloor\kappa_E\log_2\log X\rfloor\), (14) gives
\(\asymp_E X\mathbb P(F)2^{-j}\) occurrences on \(\mathcal N,F\).
This tends to infinity uniformly on (2), and proves (5).
For a prescribed central \(v\), take
\(j=\lceil (K+1)\sqrt L/\log 2\rceil\).
The count is then \(\gg X\mathbb P(F)2^{-j}/\sigma\) by (3),
with constant depending on the windows, curve and \(K\).
Again it tends to infinity.

## The odd branch

**Corollary (Including the rank-one term).**
Using the [low-corank Selmer converse, Theorem 1.1 at two](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3),
for all count events \(F\) covered by (14) the second line of
(14) holds with equality up to \(O_E(\Delta)\). In particular
\[
 P_F(A\simeq G_j)
    =\frac{2c}{3}2^{-j}+\frac{4c}{3}8^{-j}+O_E(\Delta)
                   \qquad(j\ge1).                                  \tag{16}
\]
The analogous all-twist distribution of \(J\) is the half-sum
of the two laws (8)–(9), in total variation up to \(O_E(\Delta)\).
These absolute errors are uniform even outside the relative range.

Indeed on reaching one, the cited theorem applies to \(E_D/\mathbb Q\)
with full Kummer conditions. It gives rational rank one and finite
Sha, so the path describes the entire group. Equation (13) handles
every remaining path outside coranks zero and one. Apply (8) with
\(R=0\) and \(c_1=2c\) in the notation of (6). In particular
\(P_F(V=\infty)=1/2+O_E(\Delta)\) and on this fibre the group
law is \(\nu_1\) up to the same order of error.

## Evidence and limits

These are internal written proofs. The finite inputs for the six
curves use the [ordinary comparison replay](HECKE_CENTRAL_VALUATIONS.md#evidence).
From the repository root with Python 3.12.3 and PARI/GP 2.15.4 run

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_growing_sha.py
~~~

The first replay passed all six comparisons. The
[second](hecke-slice-profiles/replay/check_growing_sha.py) enumerated
the 33,868 alternating binary matrices of sizes zero through six
and compared with the recurrence from adjoining a row and column.
It used that recurrence through size 25 and exact rational arithmetic
after dividing out \(c_b\) to check (6)–(8) on all 544 pairs of
parity and partition with \(0\le H\le12\). All passed, including
152 ties for which using the untied factor \(4/3\) fails. Neither
check tests the arithmetic asymptotics.

The main points for further review are the uniform moment and
subset estimates, preservation of earlier specifications in the
binary comparison, and the two different partition sizes at linear
depth. The short proof is independent of the change to linear
depth. No independent review, formal verification or priority
claim is made.
