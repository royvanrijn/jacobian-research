# Analytic rank moments and low zeros of products of interval primes

Fix an elliptic curve $E/\mathbb Q$ and a sign $\delta$. Let $P$ be
the product of a uniform $k$-subset of **all** primes in $[X,2X]$,
$D=\delta P$ and $E_D=E^{(D)}$. Use the squareclass even for
$D\equiv3\bmod4$. Write
\[
 L=2k\log X,\qquad
 \theta=\limsup_{X\to\infty}\frac{\log k}{\log X}<\tfrac12,\qquad
 \rho=\tfrac12-\theta .
\]
Here $k\ge1$ may depend on $X$. For $k=X^{o(1)}$ we get $\rho=1/2$.
All statements about the **limiting rank law** or Selmer distribution
also require $k\to\infty$.

The direct proof uses the December Dedekind and elliptic RH
statements as external assumptions. The Dedekind input saves nearly
a square root per selected prime when $k=X^{o(1)}$.
Sampling without replacement matters. Even a small additive collision
error at this step would be multiplied by an exponentially long prime sum.

For $k\to\infty$ the [large sieve argument](#a-large-sieve-alternative-for-growing-subsets)
below dispenses with the direct Dedekind input for the zero statistics
and strengthens their total Fourier support to $(1-\theta)/2$.
The [joint theorem](#conditioning-on-selmer-dimensions) uses the
direct character estimate to compare zeros and Selmer groups.

For convenience, in the range $k\to\infty$, $k=X^{o(1)}$, the
following are the direct inputs from the recent preprints. The last
two rows use the $S_3$ hypothesis of the tower theorem.

| Conclusion | Direct inputs |
|---|---|
| Analytic rank tail (1) with any $c<1/4$ | Dedekind and elliptic RH |
| Same tail with any $c<1/8$ | Elliptic RH |
| Orthogonal densities (3) through total support $1/2$ | Elliptic RH and fixed symmetric-square nonvanishing |
| Rank moments (2) | Elliptic RH and the October low-corank converse |
| Joint densities (14) and mesoscopic limit (16) | Dedekind and elliptic RH, fixed symmetric-square nonvanishing |

These are dependencies of the deductions here. The elliptic preprint
itself invokes Dedekind ERH (Lemma 3.20).

## Conclusions

**Theorem (Analytic rank tail).**
Assume (D) and (E) below. For $r=\operatorname{ord}_{s=1}L(E_D,s)$
and every fixed $0<c<\rho/2$, uniformly in $y\ge2$ for large $X$,
\[
              \Pr(r\ge y)\ll_{E,c,\rho}\exp(-c y\log y).           \tag{1}
\]
This holds even conditional on any feasible profile as defined below.

**Corollary (Analytic Goldfeld moments).**
In addition assume $k\to\infty$, image $S_3$ on $E[2]$ and the
[low-corank converse](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
of OpenAI, Theorem 1.1 at two. With the
[parity weights (8)](HECKE_DYADIC_GOLDFELD.md#the-parity-weights),
\[
 \mathbb E r^\alpha\longrightarrow w_1\quad(\alpha>0),\qquad
 \mathbb E e^{zr}\longrightarrow w_0+w_1e^z
                   \quad\text{locally uniformly in }z\in\mathbb C. \tag{2}
\]
In particular **every fixed positive real moment tends to $1/2$**
for $[1,-1,1,-9,-8]$ and more generally if some odd multiplicative
prime has odd minimal discriminant valuation. The proof needs no
rank equality theorem in large corank.

Use $1+i\gamma$ for zeros of the completed function, with multiplicity,
and $x_\gamma=L\gamma/(2\pi)$. Put $b=(1-W(E_D))/2$, where $W$
is the root number. Remove $b$ copies of the central zero and take
one nonnegative representative $x_j$ from each remaining pair,
including $(r-b)/2$ pairs at zero. Put
\[
 S(x)=\frac{\sin\pi x}{\pi x},\quad S(0)=1,\qquad
 K_b(x,y)=S(x-y)+(-1)^b S(x+y).
\]

**Theorem (Orthogonal densities at every fixed level).**
Assume (D), (E) and (S) below. For every fixed $n\ge1$ and Schwartz
function $F$ on $\mathbb R^n$ even in each variable with
$\operatorname{supp}\widehat F\subseteq\{\sum |u_i|\le\rho\}$,
\[
 \mathbb E\sum_{j_1,\ldots,j_n}^{\rm distinct}
       F(x_{j_1},\ldots,x_{j_n})
 =
 \mathbb E\int_{(0,\infty)^n}
       F(x)\det[K_b(x_i,x_j)]_{i,j=1}^n\,dx+o(1).                  \tag{3}
\]
The sum uses ordered distinct pair indices. The estimate is uniform
over feasible profiles and hence holds separately for each occurring
root sign. It also holds with $\log N(E_D)$ in place of $L$.
These are the $SO(\mathrm{even})$ and $SO(\mathrm{odd})$ laws.
For example with both signs of each pair counted, the one-level
mean after removing the forced zero is
$\widehat f(0)+(-1)^b f(0)/2+o(1)$ at fixed $b$.

In the setting of (2) the two signs have limiting weights $w_0,w_1$.
One may condition instead on rank $b$ when $w_b>0$, and discard
**all** central zeros. For a further conditioning on
$d_1,\ldots,d_{t+1}$ see [the joint law](#conditioning-on-selmer-dimensions).
We do not prove the unrestricted density conjecture.

## Inputs and comparison

* **(D)** is [OpenAI, Dedekind ERH, Theorem 1.1, p. 1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf).
  Use it for bounded-degree fields with varying ramification, through
  [Grenié–Molteni, Corollary 1.2, second inequality](https://sites.unimi.it/molteni/research/papers-pdf/44-molteni-An_explicit_Chebotarev_density_theorem_under_GRH.pdf#page=3).
* **(E)** is [OpenAI, elliptic RH, Theorem 1.1, p. 1](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf)
  for each rational twist. Every zero of the completion has real
  part one. We derive the conductor dependence below since the
  remainder in Corollary 1.4 may depend on the curve.
* **(S)** only asks that $L_2(u)=L(\operatorname{Sym}^2 E,u+1)$
  be holomorphic and nonzero at $u=1$ for the **fixed** curve.
  Definition 1.2 and Theorem 1.3, p. 2 of the same preprint give this
  even for CM. The possible CM poles require $4\mid m$, and the
  gamma factors are regular and nonzero here. No higher powers enter.

[Wong, Main Theorem and §2](https://arxiv.org/pdf/math/0303369v1#page=2)
uses a positive explicit formula to bound moments over integer twists
with a smooth height weight. Our sample has size at most
$X^k(C/(k\log X))^k$ at heights at least $X^k$. That estimate does
not control the conditional average here. We keep the positivity
argument and estimate each nonsquare by extracting one coefficient
per prime cell. We use the trace identities of Hughes–Rudnick below
to identify the resulting moments with Haar statistics.

## A character average without replacement

Fix a Galois field $K/\mathbb Q$ and partition the primes by a
fixed partition of its Frobenius classes. Use $K$ containing the
cyclotomic field of modulus eight times the product of the odd bad
primes, with the cells specifying residues. For the Selmer
applications use exactly the [profile field](HECKE_DYADIC_GOLDFELD.md#the-first-selmer-matrix)
and cells defined there. Include two, three, bad primes and primes
ramifying in $K$ in a fixed set $\Sigma$. A profile prescribes
the cell of each ordered draw before we forget the order. In each
occupied cell we choose a uniform subset of the required size,
independently between cells. Each cell has $\asymp M$ primes,
$M\sim X/\log X$ the interval prime count. Constants may depend on
these fixed data.

The profile fixes $W(E_D)$. At infinity, two and all bad primes of $E$
the local squareclass is fixed. At each new $q\mid P$ the twist of
good reduction has local root number $(-1/q)$ by
[Desjardins, Propositions 3.1 and 3.3, case 2(a)](https://arxiv.org/pdf/1801.05262v2#page=7).
The product depends on $P\bmod4$. Inertia at $q$ acts by a tame
nontrivial scalar on the two-dimensional representation, so the
Euler factor is one and the conductor exponent is two. At every
other finite place away from two and the bad primes of $E$ the twist
has good reduction. Consequently
\[
           \log N(E_D)=2\log P+O_E(1)=L+O_E(k).                   \tag{4}
\]

**Lemma (Subset cancellation).**
For $N$ complex values $|z_i|\le1$ with mean $\mu$, and
$1\le j\le N$, the mean product of $j$ distinct values satisfies
\[
 \left|\binom Nj^{-1}[v^j]\prod_{i=1}^N(1+z_i v)\right|
                 \le \big(C(|\mu|+\sqrt{j/N})\big)^j.             \tag{5}
\]
Indeed $\log|1+z_i v|\le\Re(z_i v)+|v|^2/2$ by $\log x\le x-1$.
On the circle of radius $j/(N|\mu|+\sqrt{Nj})$ the product is at
most $e^{3j/2}$. Apply Cauchy's estimate and $\binom Nj\ge(N/j)^j$.
For instance, balanced binary signs give zero for odd $j$, but
at $j=2$ give $-1/(N-1)$. Replacing the coefficient by $\mu^j$
would lose this contribution.

For odd $m\le\exp(C_0 L)$ composed of primes outside $\Sigma$, write
$\chi_D(m)=(D/m)$ with zero allowed. Under (D), uniformly for
nonsquare $m$ and any profile,
\[
                     |\mathbb E\chi_D(m)|\le X^{-(\rho-o(1))k}.    \tag{6}
\]
In fact the character $q\mapsto(q/m)$ away from $2m$ cuts out a
quadratic field ramified at an odd prime outside $\Sigma$, hence
disjoint from $K$. Its mean on each cell in the Galois group of
the compositum is zero. This field has bounded degree and log
discriminant $O_{K,C_0}(L)$ by the discriminant bound for a
compositum, or the local different bound. The two endpoint counts
of Grenié–Molteni give error $O(\sqrt X(L+\log X))$ per class.
Division by the cell size gives
\[
 |\mu|\ll (k+1)(\log X)^2/\sqrt X
\]
for the values $(q/m)$. The $O(L)$ prime divisors that may have to
be omitted or assigned zero fit in the bound. So do $O(k)$ further
deletions. Apply (5) with the individual cell occupancies and
multiply, using $\sqrt{k/M}\ll (k+1)(\log X)^2/\sqrt X$.
This also gives exponent $-(\rho-o(1))a$ for a draw of $a\le k$
factors, with the same bound on $m$. For a square $m$ with a
bounded number of prime divisors the full expectation is
$1+O(k/M)$ by a union bound, and it always lies in $[0,1]$.

## Explicit formula and positivity

Use $\widehat f(u)=\int f(x)e^{-2\pi iux}\,dx$ and an even
Schwartz function with smooth compactly supported transform.
Set $\lambda_p=a_p(E)/\sqrt p$ at good primes. For $H\ge1$ put
\[
 Z_H(f)=\sum_\gamma f(H\gamma/(2\pi)),\qquad
 A_H(f)=-\frac2H\sum_{p\notin\Sigma}\frac{\lambda_p\log p}{\sqrt p}
                \widehat f(\log p/H)\chi_D(p).
\]
With $u_p=\log p/H$, the formula we use is
\[
 \begin{split}
 Z_H(f)={}&\frac{\log N(E_D)}H\widehat f(0)+ A_H(f)\\
 &-\frac2H\sum_{p\notin\Sigma}
  \frac{(\lambda_p^2-2)\log p}{p}\widehat f(2u_p)\chi_D(p)^2
 +O_{E,\Sigma}\left(\frac{\|\widehat f\|_\infty+
       \int |f(x)|\log(2+|x|)\,dx}{H}\right).                    \tag{7}
 \end{split}
\]

For detail, integrate the logarithmic derivative of the completion
$\Lambda(E_D,1+z)$ against $f(Hz/(2\pi i))$ on the two sides
$\Re z=\pm1$ with the residue normalization. The functional
equation makes the right edge count twice. The order-one bound
follows by the split Mellin integral of the weight-two newform
as in the proof of Lemma 11.13, p. 973 of (E). For each curve,
Jensen gives $O_D(T^2)$ zeros up to height $2T$ (remove a central
power first). One can choose horizontal edges at opposite heights
of magnitude in $[T,2T]$ at distance $\gg_D T^{-3}$ from the ordinates,
using the same count up to $4T$. The Hadamard logarithmic derivative
is polynomially bounded there by summing the near poles and using
$\sum_{\gamma\ne0}|\gamma|^{-2}<\infty$ in the far tail.
Rapid decay on fixed strips kills these edges. No uniformity in
this contour limit is needed.

The conductor and gamma terms shift to $\Re z=0$. The latter,
including $-2\log(2\pi)$ in the numerator, is bounded as in (7)
by the digamma estimate on $\Re s=1$. The absolutely convergent
prime-power series on the right gives
$-2(\log p)b_D(p^j)p^{-j/2}\widehat f(ju_p)/H$ by Fourier inversion,
where $b_D$ is the sum of $j$th powers of the local roots in
unitary normalization.
Hasse gives $|b_D|\le2$, so $j\ge3$ and the fixed primes cost
$O_\Sigma(\|\widehat f\|_\infty/H)$. The first two powers give
(7) including the omitted local factors at primes of $P$.

### A bound for growing orders

Choose a real even nonnegative Schwartz function $g$ with $g(0)=1$,
$\operatorname{supp}\widehat g\subset[-1,1]$ and
$\widehat g(0)<1+\epsilon$. Square the inverse transform of a real
even smooth approximation to the indicator of $[-1/2,1/2]$ supported
inside this interval, and normalize at zero. Plancherel gives the
last inequality. For $A_H(g)=\sum a_p\chi_D(p)$, Chebyshev's bound
$\sum_{p\le x}\log p\ll x$ and partial summation give
\[
 \sum |a_p|^2\ll_g1,\qquad
 \sum |a_p|\ll_g e^{H/2},\qquad
 H^{-1}\sum_{p\le e^H}(\log p)/p\ll1 .
\]
The square term in (7) is thus bounded. By (E) every summand on
the zero side is nonnegative. Taking $H=\log L$ first gives the
deterministic bound $r\ll_{g,E} L/\log L$.

Fix $2c<\beta<\sigma<\rho$, with $\epsilon$ so small that
$(1+\epsilon)\beta<\sigma$. For large $y$ below that deterministic
ceiling choose an even integer $m=\beta y+O(1)$ and $H=\sigma L/m$.
Uniformly $m=o(L)$ and $H\to\infty$. The nonsquare contribution
to $\mathbb E |A_H(g)|^m$ is at most
\[
 X^{-(\rho-o(1))k}(C_g e^{H/2})^m=o(1)
\]
by (6), since $mH=\sigma L$. Every square tuple admits a pairing
of equal primes. Summing the absolute weights over all pairings
bounds the remaining contribution by
$(m-1)!!(\sum |a_p|^2)^{m/2}\le (C_g\sqrt m)^m$.
By (4) and (7), $r\ge y$ forces $|A_H(g)|\ge c' y$ for a fixed
$c'>0$ and all large $X,y$. Markov's inequality gives
$\exp(-(\beta/2)y\log y+O(y))$, proving (1).

The [Selmer tower and rank corollary](HECKE_DYADIC_GOLDFELD.md)
give $r=b$ except on a set of probability tending to zero, with
$\Pr(b=i)\to w_i$ by the functional equation. This uses the
converse only in coranks zero and one. The bound (1) gives uniform
integrability even of $(1+r)^{ar}$ for $0<a<\rho/2$, proving (2)
by truncation. In particular no rate of absorption of the tower is
needed. The symmetric square has not been used.

There is also a separate route to the **power** moments throughout
the wider Selmer ranges (1) of that note. If one imports
[OpenAI, rank equality, Theorem 1.1](sources/openai-elliptic-bsd-rank-2026-12-19.pdf),
then $r=\operatorname{rank}E_D(\mathbb Q)\le d_1$ on every twist.
The first-state moment bounds and the same density result suffice.
In the subpower range this route uses neither RH statement as a
direct input. We keep this additional rank hypothesis separate.

## Uniform control of zero sums

We need bounds even on products whose individual prime sums could
be very large. For every fixed $p\ge1$ we have, uniformly in the
profile,
\[
 \left\|\sum_\gamma (1+|x_\gamma|)^{-2}\right\|_{L^p}\ll_p 1.     \tag{8}
\]
Choose an even integer $m\ge p$ and a nonnegative even Schwartz
function $g$ majorizing one on $[-1,1]$ with transform supported
in $[-\tau,\tau]$, $m\tau<\rho$. Dilate and multiply the function
used for (1). For $g_v(x)=g(x-v)+g(x+v)$ the transform has a
uniform bound. As above, (6) and pairing give
$\mathbb E|A_L(g_v)|^m\ll_m1$. Hence by (7) the count in
$[v-1,v+1]$ has $L^p$ norm $O_p(1+\log(2+|v|))$. Sum over integer
$v$ with reciprocal-square weights. In particular Hölder permits
discarding any event of probability $o(1)$ in fixed products of
Schwartz zero sums. The same moment bounds hold for $A_L(f)$ by
(7) for any fixed band-limited $f$, even beyond the support where
its moments can be evaluated.

## The diagonal and the orthogonal kernels

For $H\to\infty$ the measures
\[
  \frac1H\sum_{p\notin\Sigma}\frac{\log p}p
      \left\{\begin{matrix}1\\\lambda_p^2\end{matrix}\right\}
                \delta_{\log p/H}
\]
both converge vaguely on $[0,\infty)$ to Lebesgue measure. Indeed
their Laplace transforms at $v>0$ equal $1/H$ times
$-\zeta'/\zeta$ and $-\zeta'/\zeta-L_2'/L_2$, respectively,
at $1+v/H$, up to $O_E(1/H)$ for the fixed set and higher powers.
The first symmetric-square coefficient is $\lambda_p^2-1$.
Both transforms tend to $1/v$ by (S) and the simple pole of zeta.
For a direct justification weight each measure by $e^{-u}$ and
push forward by $u\mapsto e^{-u}$. All moments on $[0,1]$ tend
to those of uniform measure, so polynomial approximation applies.
The original measures also have mass $O((1+T)^2)$ on $[0,T]$
by Chebyshev and Hasse, allowing rapidly decreasing tests.

In (7) the omission at $p\mid P$ in the square sum costs at most
$O_f(k\log X/(XH))$. The square contribution tends to
$2\int_0^\infty\widehat f(2u)\,du=f(0)/2$. At $H=L$ this gives
\[
           Z_L(f)=\widehat f(0)+f(0)/2+A_L(f)+o(1)                \tag{9}
\]
uniformly on the sample. We may use (9) in products by (8).

Take even test functions $f_i$ of bandwidths $\sigma_i$ with
$\sum_i\sigma_i<\rho$, meaning $\widehat f_i$ is supported on
$[-\sigma_i,\sigma_i]$. Write $a_{i,p}$ for the coefficient in
$A_L(f_i)$. The nonsquares in the mixed prime moment cost
\[
           O_f\left(X^{-(\rho-o(1))k} e^{L\sum_i\sigma_i/2}\right)
                      =o(1).                                      \tag{10}
\]
On squares replace the character by one with error $O_f(k/M)$
after summation, since the total absolute paired weight is bounded.
The maximum coefficient is $O_f(1/L)$. Tuples containing four
or more copies of a prime have total paired weight $o(1)$ by
bounding two coefficients by this maximum and summing the rest
in pairs. Thus the limit is the sum over pair partitions of the
products of
\[
 \lim\sum_p a_{i,p}a_{j,p}
       =4\int_0^\infty u\,\widehat f_i(u)\widehat f_j(u)\,du
       =:V(f_i,f_j),                                               \tag{11}
\]
using the second measure above. For odd order the sum is zero.
In particular the mixed moments of the $Z_L$ in this range are
Gaussian moments with means $\widehat f_i(0)+f_i(0)/2$ and
covariances (11). This statement restricts the total bandwidth
of **each product**. It does not assert a Gaussian microscopic law.

Take Haar $U\in SO(N)$ with $N\bmod2=b$ and sum the periodization
of $f(Nx/(2\pi))$ on all angles. Its value is
\[
     \widehat f(0)+\frac2N\sum_{j\ge1}\widehat f(j/N)
                              \operatorname{tr} U^j.
\]
By [Hughes–Rudnick, Theorem 3(ii), p. 4](https://arxiv.org/pdf/math/0206289v1#page=4),
joint trace moments equal those of
$\sqrt j\,G_j+1_{2\mid j}$ for independent standard real normals
$G_j$ when the sum of indices with multiplicity is at most $N-1$.
This holds for every term here, even for total support strictly
below one. The Riemann sums give precisely (9)'s means and (11).
Periodization changes the unperiodized sum on $[-\pi,\pi]$ by
$O_A(N^{-A})$ for each $A$ by Schwartz decay, harmless also in
fixed products.

For even $f$ the pair sum is $(Z_L(f)-bf(0))/2$ and similarly
on the Haar side. For the distinct-index sum of a product test,
sum over set partitions, with one pair sum of $\prod_{i\in B}f_i$
for each block $B$ and coefficient
$\prod_B(-1)^{|B|-1}(|B|-1)!$ by Möbius inversion.
The bandwidth after merging is at most the sum of the merged
bandwidths. This transfers every such statistic.

To identify the limit, [Hughes–Rudnick, (1) and Table 1](https://arxiv.org/pdf/math/0206289v1#page=6)
give the Haar kernels on $[0,\pi]$ as
$S_{N-1}(x-y)+(-1)^b S_{N-1}(x+y)$ with
$S_m(z)=\sin(mz/2)/(2\pi\sin(z/2))$.
These are rank $\lfloor N/2\rfloor$ projection kernels, by the
cosine basis starting at zero for even $N$ and the half-integer
sine basis for odd $N$. The full joint density is the determinant
divided by $\lfloor N/2\rfloor!$. Integrating one variable of an
order-$j$ determinant multiplies the smaller determinant by
$\lfloor N/2\rfloor-j+1$, by expansion and the projection identity.
Thus ordered distinct tuples have the corresponding determinant
densities. After rescaling, each kernel entry is bounded by two
and tends to $K_b$. Dominated convergence gives the integral in (3).

For a general test strictly inside the support region, cover its
Fourier support by finitely many open boxes
$\prod_i(-\sigma_i,\sigma_i)$ with $\sum_i\sigma_i<\rho$.
Use a smooth partition there and expand each piece in a Fourier
series inside its box, multiplying by smooth product cutoffs
equal to one on the piece and supported inside the box. Rapid
coefficient decay gives Schwartz convergence after transformation
back and symmetrization. Both sides are uniformly continuous for
these seminorms by (8) and the bounded kernels. Dilation
$F((1-\epsilon)x)$ now gives the closed boundary by the same
estimate. Likewise rescaling by $\log N(E_D)/L=1+O(1/\log X)$
changes the test by a uniformly vanishing amount in these seminorms.
This proves (3). The rank-conditioned assertions follow from (2)'s
density argument and (8) by Hölder.

## A large sieve alternative for growing subsets

**Theorem (Removing the Dedekind input from the zero estimates).**
For $k\to\infty$ and $\theta<1/2$, the zero estimate (3) for
profiles and signs holds under (E) and (S) alone, with total
support $\sum |u_i|\le(1-\theta)/2$. Under (E) alone (1) holds
for $c<\rho/4$. Thus in the subpower range the entire conclusion
(2) follows from (E) and the low-corank converse. The Selmer
input for larger $k$ still uses (D).

Here we replace (10) by an average over the squarefree kernel
$d>1$ of a prime tuple. Suppose first that there are a fixed
number $h$ of prime sums, with $\sum_i\sigma_i=\sigma<(1-\theta)/2$.
Then $d\le X^{2\sigma k}$. For a given $d$ the sum of absolute
tuple weights is
\[
                        \ll_h d^{-1/2}\log d/L                    \tag{12}
\]
with constants depending on the tests. Leave one unpaired position
for each prime dividing $d$, keeping $\log p/L$ on one of them
and bounding it by a constant elsewhere. Each remaining pair sums
absolutely at bounded cost. These bounds are uniform for translates
as in (8).

For cells $C$ of sizes $M_C\asymp M$ let
\[
 \mu_d=\max_C\left|M_C^{-1}\sum_{q\in C}(q/d)\right|,
 \qquad U_d=\max(\mu_d,X^{-\delta_0}).
\]
Choose $\sigma<\delta_0<(1-\theta)/2$ and $\kappa=(1-\epsilon)k$
with $\epsilon>0$ small enough that $\delta_0\kappa>\sigma k$.
The expectation of each tuple character has modulus $\ll U_d^\kappa$.
Indeed the $0,\pm1$ values in a cell are the Jacobi signs with at
most $h$ more entries set to zero by paired factors. If their sum
is $S$ and there are $b'$ opposite pairs, the generating polynomial
is $(1\pm z)^{|S|}(1-z^2)^{b'}$. With $A=M_C U_d+h$, the absolute
coefficient at occupancy $j$ is at most
\[
    \sum_{2i\le j}\frac{A^{j-2i} M_C^i}{(j-2i)!\,i!}
           \le\frac{A^j}{j!}\exp(j^2 M_C/A^2).
\]
Divide by $\binom{M_C}j$ and multiply over cells. The resulting
bound is
\[
      U_d^k\exp\left(O\left(\frac{k^2}{M U_d^2}
                             +\frac{kh}{M U_d}\right)\right).
\]
Even for $h=O(L/\log L)$ the exponent is $O(1)$ if $U_d\ge1/2$
and $o(k)$ otherwise, proving the claim. The threshold term
$X^{-\delta_0\kappa}$ is negligible against the full absolute
weight $O_f(e^{\sigma L/2})$.

For dyadic $T$ put $B(T)=\sum_{T<d\le 2T}\mu_d^\kappa$ over odd
squarefree $d$. The characters $(\cdot/d)$ are primitive real of
conductor $d$. Bound the maximum by summing over the fixed number
of cells. For $T\le X^{1/3}$ use $\mu_d^\kappa\le\mu_d^2$ eventually
and the [ordinary large sieve, Heath-Brown (3), p. 235](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=1)
on the cell indicators. Thus $B(T)\ll (X+T^2)/M\ll\log X$.
With (12) the total on these intervals is $O_h(1/k)$.

For $T>X^{1/3}$ choose $j=\min(\lceil\log_X T\rceil,\lfloor\kappa/2\rfloor)$
and $N=\lceil(2X)^j\rceil$. Use
[Heath-Brown, Corollary 2, p. 238 and §9](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=4)
on the $j$th power of a cell sum. The coefficients count ordered
$j$-tuples with prescribed product, with repetitions. The norm in
that corollary sums over **pairs of products whose product is a
square**. It is at most $(2j)^j M_C^j$ by pairing equal primes in
the $2j$ positions. Since $2j\le\kappa$, for any small $\eta>0$,
\[
 \begin{split}
 B(T)&\ll_\eta (TN)^{\eta/10}(T+N)(Cj/M)^j\\
     &\ll_\eta T^\eta\left(T^\theta+
                    T X^{-(1-\theta)\lfloor\kappa/2\rfloor}\right).
                                                                    \tag{13}
 \end{split}
\]
Indeed $X^j\le TX\le T^4$ and
$(C'j\log X)^j\le T^{\theta+o(1)}$ uniformly. For bounded $j$ this
last exponent can be $o(1)$, and for $j\to\infty$ use
$j\log X\le\log T+\log X$ and $\log j\le(\theta+o(1))\log X$.
If $T>X^j$, then $j=\lfloor\kappa/2\rfloor$ and the factor
$X^{o(j)}$ in $(Cj/M)^j$ can likewise be absorbed. After multiplying
by $T^{-1/2}$ both terms sum to $o(1)$ up to $X^{2\sigma k}$ by
choosing $\eta$ sufficiently small. In particular
$(1+2\eta)\sigma<(1-\theta)(1-\epsilon)/2$ is possible.
This proves the replacement for (10), including the use with
narrow tests in (8). The same endpoint argument applies.

For the tail choose $0<\beta<\sigma<1/4$ and let $h$ be the even
order $\sim\beta y$ in the proof of (1). Use $A_{\sigma L/h}(g)$
with $h=O(L/\log L)$. The preceding threshold estimate still beats
$C_g^h e^{\sigma L/2}$. Choose $\epsilon$ also so that
$X^{2\sigma k}<X^{\lfloor\kappa/2\rfloor}$ eventually.
Thus (13) is $O_\eta(T^{\theta+\eta})$ in the required range.
For $s=\omega(d)\ge1$ replace (12) by
\[
           C^h h^{(h+s)/2}d^{-1/2}\min(1,h\log d/L).
\]
There are at most $h^s$ placements of unpaired primes and
$h^{(h-s)/2}$ pairings, each pair still of bounded cost.
Since $2T\ge d\ge s!$, summing the weight apart from
$C^h h^{(h+s)/2}$ against $B(T)$ gives at most
\[
   O_\eta\left(\frac hk\log(2s!)(s!)^{-1/2}
                        +(s!)^{-\rho+\eta}\right)
\]
for $0<\eta<\rho$, by the small and large interval estimates.
Now $h^s/s!\le e^h$ and $s!\le h^h$. Summing over $s$ and
including square tuples bounds the moment by
$C_\eta^h h^{(1-\rho+\eta)h}$. Taking
$\beta(\rho-\eta)>c$ in Markov's inequality proves the asserted
tail. This argument uses neither the pointwise estimate (6) nor a
uniformity assertion about the large sieve constant as $\eta\to0$.

## Conditioning on Selmer dimensions

**Theorem (Joint densities).**
Assume (D), (E), (S), $k\to\infty$ and $S_3$ image as in
[the tower theorem](HECKE_DYADIC_GOLDFELD.md). Use the residue and residual
type profile of that theorem, without further nonabelian refinements.
For fixed $t\ge1$ one may multiply **both** integrands in (3) by
any bounded function
of the profile and $(d_1,\ldots,d_{t+1})$, uniformly for functions
bounded by one, provided
\[
                      \sum |u_i|\le \frac{\rho}{3\cdot 2^{t-1}}.   \tag{14}
\]
Here the expectations include the profile. Thus any event on these
data with probability bounded below permits conditioning. At 431,
for example, specifying $d_1=2,d_2=0$ still gives the even law for
total support $1/6$ in the subpower range, using the low-corank
converse to read the sign. More generally the same converse allows
conditioning on a fixed rank and doubled two-primary Sha group
of positive limiting mass, with $t$ at least one and at least the
largest cyclic exponent index in that group.

**Proof.** We use the [pair comparisons](HECKE_DYADIC_GOLDFELD.md#pair-comparisons-and-the-dimension-bound)
and refer to equations of that note by a prefix G. The important
order of operations is to square the **weighted** comparison first
and expand the long prime polynomials only at the last step.

Restrict to profiles with $a=(1/3+o(1))k$ auxiliary primes.
For example keep $|a-k/3|\le k^{3/4}$, using the fixed-field
square-root error, binomial variance and $k^2/M=o(1)$.
Also restrict to $d_1\le R$ for fixed $R$. By (8) and the
first-state bound the discarded contribution tends to zero as
$X$ and then $R$ tend to infinity. Freeze the active primes $B$.
For analyzing the $i$th form, $1\le i\le t$, use $i-1$ bundles
of $h=\lceil k/\sqrt{\log X}\rceil+\lceil\sqrt k\rceil=o(k)$
auxiliaries and one last bundle of $a'=a-(i-1)h$ auxiliaries.
Fix the product labels at $B$ separately for each bundle.
The space $F_1$ is fixed. Choose its basis depending only on the
profile, $B$ and the **total** product label, so that earlier
histories are comparable at every $i$.

Draw independently between bundles, without replacement within
each, given the labels. By the argument of
[G(4b)](HECKE_DYADIC_GOLDFELD.md#products-with-prescribed-signs),
each label has probability $(1+o(1))2^{-|B|}$ even with any
$O(k)$ additional deletions. Indeed the single-prime errors here
are $X^{-\rho+o(1)}$, and $h\log X/k\to\infty$. The same holds
after fixing one or two positions, so each prescribed prime at
one position costs $O(1/M)$ conditionally. The true law further
conditions on disjoint bundles, an event of probability
$1-O_t(k^2/M)$. Insert its indicator and divide by that probability.

### Estimates with the last bundle free

Hold all but the last bundle fixed, avoiding any further specified
$O(k)$ primes in it. Each valid completion produces a twist
with exactly $k$ factors. In its prime polynomials one may
omit all frozen and excluded primes in the interval at uniform
cost $O_f(k\log X/(H\sqrt X))=o(1)$ for $H\ge1$.
For a nonsquare tuple of the remaining primes, Fourier-expand the
last label. Every product of its character with the tuple
character still ramifies outside $B\cup\Sigma$. Thus (5)–(6),
with division by the label probability, bound the absolute mean by
\[
                    O(2^k) X^{-(\rho-o(1))a'}.                   \tag{15}
\]
For a square with boundedly many factors use the conditional
one-position estimate. The prime pair sums are unchanged in the
limit by the deletions, by the same absolute bound. In particular
(8) and all fixed moment bounds for $Z_L(f)$ and $A_L(f)$ hold
uniformly here, taking $m\tau<\rho/3$ in the proof of (8).
Moreover the mixed moments of prime sums with total support
strictly below $\rho/3$ have exactly the limits (11) in the sense
of the pair partition formula. These bounds persist if we insert
the avoidance indicator instead of conditioning, since its
probability is $1-o(1)$.

### Carrying the prime sums through the comparisons

Take $Y$ to be a product of the $A_L(f_j)$ of total bandwidth
$\sigma<\rho/(3\cdot 2^{t-1})$. We prove that every nontrivial
Fourier test of $C_i$, multiplied by its earlier history indicator
and by $Y$, has mean $o(1)$ uniformly on the fixed data just
described. As in G(12)–G(14), after $d$ comparisons the test is
odd under the indicated translation of the last forms. It now
carries a product of $2^d$ copies of $Y$ or its conjugate, one
for each choice of a member of each compared pair. Each copy
uses its own completed twist.

To verify the recursion, fix a disjoint prefix and expand only the
bounded history function by earlier indicators and final characters.
There are boundedly many terms by G(11). For each, apply
$|\mathbb E_{\rm rest}\mathbb E_u Z|^2
\le\mathbb E_{\rm rest}|\mathbb E_u Z|^2$ to the next bundle $u$,
where $Z$ includes the analytic weights and validity indicators.
The new independent $u,v$ give two copies of all analytic factors,
one conjugated. Overlap between $u$ and $v$ contributes $o(1)$.
Indeed it has probability $O(h^2/M)$ and each original product,
zero on its own invalid tuples, has bounded second and fourth
moments by conditioning on the last bundle and using Hölder.
No estimate on an invalid twist is needed. On disjoint alternatives
the history factor is precisely the one lowered by G(13), with
the same odd translation as in G(12). No extra history dependence
is introduced by the weights. This proves G(14) with an $o(1)$
diagonal and the indicated extra factors in the remaining averages.

At $d=i-1$ expand the surviving history function as in
[the last bundle calculation](HECKE_DYADIC_GOLDFELD.md#the-last-bundle-and-its-label).
Each odd character factors over the last primes by G(15).
Now expand the analytic factors. A term contributes a bounded
frozen sign or zero, and on the last primes a Jacobi character
$q\mapsto(q/m)$ with $\log m\ll_t L$. Even if $m$ is square or
shares divisors with a label, the single-prime mean in the group
is zero. The commutator realizing G(12) preserves every quadratic
character and changes the odd character's sign. The extra quadratic
fields have bounded total degree and add $O_t(L)$ to the logarithm
of the discriminant. Primes dividing $m$ are assigned zero, at
the same cost as in (6). The new single-prime values are identical
functions within each cell, so (5) applies cell by cell. We get
(15) for **every** term, including label normalization. Here we
delete prefix primes before coefficient extraction and multiply
by the probability of avoiding them. An additive estimate for
collisions at this point would be insufficient.

The total absolute coefficient weight is
$O_f(\exp(2^{i-1}\sigma L/2))$. Since $a'/k\to1/3$, (15) beats
this weight. The last average is $o(1)$ uniformly and so are all
the preceding averages by the finite recursion. This includes
$i=1$ with no squaring.

Inverting each next-form indicator now gives its uniform constant
coefficient times the earlier weighted history probability, up
to $o(1)$. Average the labels before the next inversion. Only the
total label is needed for the basis, so the bundle partition can
be chosen afresh for each $i$. Iteration reduces to $F_1$ alone,
where the last-bundle mixed moment calculation applies directly
with all auxiliary primes in that bundle. The same calculation
for $Y=1$ identifies the unweighted history probabilities.
There are boundedly many histories at fixed $R,t$. Thus weighting
by their dimensions leaves the paired moments unchanged apart
from the mean of the weight, separately for either sign.
Equation (9), merging and approximation as for (3) give (14),
including the boundary. Finally take $R\to\infty$.
For the group assertion use the [rank interpretation](HECKE_DYADIC_GOLDFELD.md#the-rank-interpretation).
Once $d_{t+1}=b$ the future is forced, and the preceding drops
specify the group. The converse identifies these events up to
probability $o(1)$, harmless by (8).

## A limit independent of the whole tower

**Corollary (Mesoscopic fluctuations).**
Under the hypotheses of the joint theorem let $H\to\infty$ with
$H/L\to0$. For any finite list of real even Schwartz functions,
without Fourier restriction, the vector with entries
\[
        Z_H(f)-\frac{\log N(E_D)}H\widehat f(0)-f(0)/2             \tag{16}
\]
converges jointly with the full dimension path to a centered
Gaussian vector of covariance (11), independent of the limiting
path. Here the individual conductor in the centering is important.

**Proof.** Put $B_0=\sqrt{L/H}$. Cut off each transform smoothly
by multiplying by $\xi(u/B_0)$ for a fixed even compactly supported
smooth function equal to one near zero. In every Schwartz seminorm
the change is $O_A(B_0^{-A})$ for each $A$. By (8) the zero-sum
error in every fixed moment norm is $O_A(B_0^{4-A})$, using
$(1+|x|H/L)^{-2}\le (L/H)^2(1+|x|)^{-2}$.
The centering errors also vanish.

Equation (7) for the cutoffs reduces (16) to $A_H$ up to uniform
$o(1)$ by the prime measure argument, whose polynomial mass bound
allows passage to the uncut limit. The squared coefficient sums
are bounded, the maximum is $O_f(1/H)$ and the absolute sums
are $\exp(o(L))$ at worst since $H B_0=o(L)$.
For every fixed moment order (6) therefore gives the same
pair partition calculation, uniformly over profiles. These moment
bounds allow discarding atypical profiles and large first dimensions
by Hölder. For each last-bundle average (15) gives the same bounds.
The weighted comparison applies at every fixed
$t$ since its final coefficient weight is still $\exp(o(L))$.
This proves convergence of all mixed moments against each fixed
dimension prefix indicator. Positive-mass prefixes give Gaussian
limits by moment determinacy, and null prefixes can be discarded
by Hölder. The dimension law is tight in total variation on the
countable set of nonincreasing paths by the tower theorem. Almost
every limiting path is determined by a finite prefix ending at
zero or one. Restricting to finitely many such paths of arbitrarily
large total mass proves the joint convergence and independence.

## Evidence and limits

These are internal written deductions. The imported results were
checked for their statements and the hypotheses used here. Their
proofs and formal developments were not independently replayed.
Independent review should check the growing moment bound, the
two large sieve ranges, and the order of conditioning, squaring
and coefficient extraction in the joint theorem. Beyond the stated
microscopic supports, the absolute nonsquare estimates no longer
give the needed saving. The mesoscopic limit does not remove that
restriction at fixed mean spacing.

For the 431 curve the [Fourier support analysis](HECKE_DYADIC_FOURIER.md)
supplies (S) from Taylor’s Theorem B, gives an exact criterion at
positive real shifts, and isolates the signed prime sums at arbitrary
bandwidth. The sharp obstruction to termwise absolute values for
each sign is unconditional. Unrestricted microscopic densities remain
open.
