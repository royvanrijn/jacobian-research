# Mixed moments beyond total support one half in the interval family

Use $E=[1,-1,1,-9,-8]$, fixed $\delta=\pm1$ and $D=\delta P$ for
a uniform product of $k$ distinct primes in $[X,2X]$,
$k\to\infty$, $k=X^{o(1)}$. Put $B=X^k$, $L=2\log B$ and work
at either root sign $w=(-1)^b$. Use
[the zero density note](HECKE_DYADIC_ZEROS.md) with its equations
prefixed by Z. Write
\[
  U_H(f)=Z_H(f)-\frac{\log N(E_D)}{H}\widehat f(0)-f(0)/2,\qquad
  V(f,g)=4\int_0^\infty u\,\widehat f(u)\widehat g(u)\,du.
\]
Let $\mathcal W$ of a list denote its centered Gaussian moment,
the sum over pairings of products of $V$'s, with empty value one.

We prove three results on the way to
[the half-bandwidth box](HECKE_DYADIC_RIGIDITY.md#consequence-for-interval-twists).

* For growing lists of tests on one twist we reach any limiting
  total support strictly below one, with a relative asymptotic
  for positive Gaussian pairings. Most individual bandwidths shrink.
* For fixed bands anywhere inside the box we obtain cancellation
  when part of the twist is resampled, even if a fixed proportion
  arbitrarily close to one of the selected primes is retained.
* For a single common twist we prove mean-square cancellation
  for the distinct-prime sums throughout the box when translating
  just one test over a sufficiently long interval.

The [December hypotheses](HECKE_DYADIC_ZEROS.md#inputs-and-comparison)
are specified separately. The growing-list proof uses Dedekind
ERH (D), elliptic RH (E) and the symmetric-square RH of
[OpenAI, Theorem 1.3, p. 2](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf)
for the fixed curve. The split estimate on prime sums is
unconditional. Only (E) is used directly for the resampled zero
laws and for translations of the distinct-prime sums.

For comparison, [Hughes–Miller, Theorem 1.3](https://arxiv.org/pdf/math/0507450v3)
obtain Gaussian centered moments for each sign for prime-level
newforms with individual support below $1/n$ at fixed order $n$.
Their averaging family and trace formula differ from ours.
[J. Li, Theorem 1.1 and §1.2](https://arxiv.org/pdf/2612.25932v1)
treats a central second moment of prime-conductor Dirichlet
$L$-functions, shortening the approximate functional equation
and controlling the truncation in mean square. We instead exploit
the size of high Gaussian moments relative to the error in the
character bound, and in the fixed-order estimates split the
**twist** into two shorter variables.

## Growing mixed moments on one twist

**Theorem (Growing orders).**
Let $H=\log L$, $2<a<A$ and $M\sim cL/\log L$ even, $c>0$.
Take $M$ tests $g_i$ from a fixed finite set of real even
Schwartz functions with transforms supported on $a\le |u|\le A$.
Suppose $V(g_i,g_j)>0$
for all types, including pairs of equal types. Also take any
fixed list $h_1,\ldots,h_r$ of real even Schwartz tests with
smooth transforms of finite bandwidths $\sigma_j$, supported
away from zero. Write $s=\sum_j\sigma_j$, allowing $s=0$ for
the empty list. Under the three assumptions above, if
\[
                         s+c(A-1)<1/2,                           \tag{1}
\]
then
\[
  \mathbb E_b\prod_{i=1}^{M} U_H(g_i)\prod_{j=1}^r U_L(h_j)
     =\mathcal W(g_1,\ldots,g_M)
                     \left(\mathcal W(h_1,\ldots,h_r)+o(1)\right). \tag{2}
\]
The error is uniform over the allowed multiplicities.

At microscopic scale the $g_i$ tests have bandwidth at most
$AH/L$. The total bound tends to $s+cA$, which can approach
$1-s$ from below by taking $A$ sufficiently close to two.
In particular with no fixed factors we can take any limiting
total in $(1/2,1)$. For instance $a=2.05$, $A=2.1$, $c=.4$
give $.84$. The restriction $a>2$ keeps collisions between pairs
negligible. For all sufficiently large $X$ the Gaussian expression
on the right is also the orthogonal model moment with these
scaled tests, since total support is below one and the two
frequency ranges are disjoint. Use the
[Haar calculation in Z(11)](HECKE_DYADIC_ZEROS.md#the-diagonal-and-the-orthogonal-kernels)
at each fixed finite list before taking the arithmetic limit.

### Prime and prime-power precision

For $F$ smooth supported in $[\alpha,\beta]\subset(0,\infty)$
and $T\to\infty$ we use, for any fixed $0<\epsilon<1/2$,
\[
 \frac1T\sum_{p\notin\Sigma}\frac{\log p}{p}
      \begin{pmatrix}1\\\lambda_p^2-1\end{pmatrix}
              F(\log p/T)
      =\begin{pmatrix}\int F\\0\end{pmatrix}
                     + O_{F,\epsilon}(e^{-(1/2-\epsilon)\alpha T}). \tag{3}
\]
Indeed use the negative logarithmic derivatives of zeta and
$L_2$ in unitary normalization. Mellin inversion for the full
prime-power sums pairs each derivative at $1+z$ with
$\int F(u)e^{Tzu}\,du$ on $\Re z=1/T$. Shift to
$\Re z=-1/2+\epsilon$ crossing only the zeta pole at $z=0$.
On the new line the transform is
$O_{F,n,\epsilon}(e^{-(1/2-\epsilon)\alpha T}(1+|\Im z|)^{-n})$
by integration by parts. The log derivatives have at most
polynomial growth there and on the intervening strip above
height one. Use the order-one completions as in the
[fixed symmetric-square argument](HECKE_DYADIC_SIGNED.md#power-saving-below-the-transition)
and (D) over $\mathbb Q$ together with fixed symmetric-square RH. In the Hadamard derivative the zeros
up to twice the height have imaginary ordinates in number
$O((1+|\Im z|)^2)$ and distance at least $\epsilon$, and the
regularized tail is bounded using summability of inverse squared
moduli. Gamma terms cost at most logarithms. Powers of exponent
$\ge2$ in this inversion may be removed at the stated cost
by extracting $(p^j)^{-1/2+\epsilon}$ from each $p^{-j}$,
then summing absolutely. The same applies to the fixed omitted
places. This proves (3).

Condition on a residue profile as in Z(6), using residues
modulo eight times the product of the odd primes of $\Sigma$
so that every exceptional local factor is fixed. This is a
fixed cyclotomic refinement with no new ramified primes. Since
$\log L=o(\log X)$, every $p^j\le L^A$ is below $X$. By the
[exact explicit formula behind Z(7)](HECKE_DYADIC_ZEROS.md#explicit-formula-and-positivity)
we have
\[
 U_H(g_i)=e_i+\sum_{p\notin\Sigma} u_{i,p}\chi_D(p),\qquad
 \max_i |e_i|=o(M^{-1/2}),\qquad
 \max_{i,p}|u_{i,p}|\ll L^{-a/2},                                \tag{4}
\]
where $e_i$ is constant on the profile. Here $u_{i,p}$ combines
**all odd powers**, with the $j$th summand
\[
 -\frac{2\log p}{H p^{j/2}}(\alpha_p^j+\beta_p^j)
                       \widehat g_i(j\log p/H)
\]
for the unitary roots of the fixed curve. For the maximum bound
sum a geometric progression starting at the first power
$\ge L^a$. The fixed exceptional primes cost $O(L^{-a/2})$.
The gamma term is $O(e^{-aH})$ since the constant contributions
vanish and the digamma integral gives
$-2\int_0^\infty \widehat g_i(u)/(e^{Hu}-1)\,du$ by the
integral for $\psi(1+z)-\psi(1)$ and Fourier inversion.
The square term equals $g_i(0)/2+O(L^{-(1/2-\epsilon)a/2})$
by (3) at $T=H/2$ and $\lambda_p^2-2=(\lambda_p^2-1)-1$.
Even powers $j\ge4$ cost $O_\epsilon(L^{-(1/4-\epsilon)a})$
by extracting $(p^j)^{-1/4+\epsilon}$ from $p^{-j/2}$.
Choose $\epsilon$ sufficiently small in terms of $a>2$.

Furthermore
\[
  \sum_p u_{i,p}u_{l,p}=V(g_i,g_l)+o(1/M),
       \qquad \sum_p |u_{i,p}|\ll H^{O(1)}L^{A/2}.              \tag{5}
\]
The two first powers give the covariance by (3) at $T=H$
applied to $4u\widehat g_i(u)\widehat g_l(u)$.
The squared norm of the odd powers $j\ge3$ is
$O_\epsilon(L^{-(2/3-\epsilon)a})$ by geometric summation
at each prime and extraction from $p^{-j}$ for $j\ge3$.
A cross term with the first power requires $p\ge L^a$, and
costs $O(\sum_{p\ge L^a}p^{-2})$. The absolute sum bound follows
by summing over integers up to $L^A$ for the first powers
and using absolute convergence for higher odd powers.

For a fixed $h_j$ the same argument gives
$U_L(h_j)=A_L(h_j)+O(e^{-\kappa L})$ for some $\kappa>0$.
Indeed its positive-frequency support is bounded away from zero,
so first and second powers have base primes above $2X$ eventually,
and powers of exponent $\ge3$ cost exponentially little even
absolutely. The $A_L$ use just first powers and have bounded
squared coefficient norms, exponentially small maximum and
absolute sums $O(e^{\sigma_j L/2})$. Their primes are disjoint
from the primes in (4).

### Pair counting at growing order

First replace the $U_L$ by $A_L$. In the expansion of the mixed
moment all nonsquares together cost, by Z(6), at most
\[
       \exp\left[\left(-1/4+(s+cA)/2+o(1)\right)L\right] .       \tag{6}
\]
Here the product of all prime arguments is $\le\exp(O(L))$,
and the constants $e_i$ can be included in the absolute sums.
Unlike the fixed-order argument we can allow (6) to grow, since
\[
       \log\mathcal W(g_1,\ldots,g_M)
               =\tfrac12 M\log M+O(M)=(c/2+o(1))L .             \tag{7}
\]
Indeed each pair covariance lies between two positive constants.
Thus (1) makes (6) negligible relative to (7)'s moment.

Square tuples have character one and pair separately in the two
disjoint prime ranges. The fixed range gives
$\mathcal W(h_1,\ldots,h_r)+o(1)$ by the usual pair calculation,
including zero for odd $r$. In the growing range first omit
the constants $e_i$. For a subset $I$ of the positions of even
size, the square sum is the mixed moment for independent fair
signs at the primes. We show uniformly that it equals
$(1+o(1))\mathcal W((g_i)_{i\in I})$.

To handle signed coefficients, expand the logarithm of the
formal moment generating function as
$\sum_p\log\cosh(\sum_{i\in I}z_i u_{i,p})$. Exponentiation gives
the sum over partitions into even blocks, with pair values
$V'_{il}=\sum_p u_{i,p}u_{l,p}$ and a block $J$ of size $2d\ge4$
having absolute weight at most
\[
        (2d)!\,C^{2d} L^{-a(d-1)} .
\]
This follows by Cauchy's bound for the Taylor coefficients of
$\log\cosh$ at zero, using two squared norm bounds and $2d-2$
maximum bounds. The pair values are uniformly bounded below by
a constant $v>0$ by (5). For any $2d$ specified positions out
of $n$ remaining ones, the pairing sum on the complement divided
by that on all $n$ positions is at most
\[
       C_0^d\,\frac{(n-2d-1)!!}{(n-1)!!}.
\]
Indeed for two specified positions the fraction of pairings
matching them in the weighted pairing law is $O(1/(n-1))$.
Switch their edge with another edge in both possible ways.
Each output not matching them has a unique preimage and the
weight ratio is bounded by the fixed pair bounds. Divide by
the specified edge weight and iterate, with $(-1)!!=1$.

Consequently allowing one distinguished larger block and summing
over its positions costs relative to the pair sum at most
\[
 \sum_{d=2}^{\lfloor n/2\rfloor}
     \binom n{2d}(2d)! C_1^d L^{-a(d-1)}
                  \frac{(n-2d-1)!!}{(n-1)!!}
        \le \sum_{d\ge2}(C_1 M)^d L^{-a(d-1)}=o(1).
\]
Removing successive larger blocks is bounded by the corresponding
geometric series, even counting their orders. Finally the
$o(1/M)$ perturbations in (5) change each pairing by a relative
$o(1)$. This proves the asserted uniform square estimate.

Leaving out $2d$ positions to contribute $e_i$ costs by the
same deletion bound, summed over $d\ge1$, at most a constant
times
$\sum_{d\ge1}(C_2M\max_i|e_i|^2)^d/(2d)!=o(1)$ relatively.
Odd numbers of omissions give no square. This proves (2)
with $A_L$ in the fixed positions. To restore $U_L$, the
already proved case of $M$ copies of any single $g_i$ and no
fixed positions gives by Hölder
$\mathbb E_b|\prod_i U_H(g_i)|\le(C\sqrt M)^M$.
Also $A_L(h_j)=O(L)$ pointwise by positivity with a translated
majorant in Z(7) at scale one, summing over unit height intervals
with Schwartz decay. Thus the exponentially small errors cost
$o(\mathcal W(g_1,\ldots,g_M))$ by (7). The profile estimates
are uniform, so we may average at either sign.

## Splitting a twist into two groups of primes

Let $q/k\to\theta\in(0,1)$, $r=k-q$, and choose disjoint subsets
$Q,R$ of the interval primes of sizes $q,r$ uniformly. Also use
$Q,R$ for their products. For functions $F,G$ of these subsets
take their $L^2$ norms under the separate, unconditioned uniform
laws. Let
\[
        U(Q,R)=\sum_n a_n\left(\frac{\delta QR}{n}\right)
\]
where $n$ ranges over odd squarefree integers with all prime
divisors above $2X$, $B^{2a}\le n\le B^{2A}$, $0<a<A<1/2$,
and $|a_n|\le B^{o(1)}n^{-1/2}$ uniformly. The sum may in
particular group any fixed number of distinct primes by product.

**Theorem (Two groups).**
Unconditionally,
\[
   |\mathbb E_b F(Q)G(R)U(Q,R)|
       \le B^{-\Delta/2+o(1)}\|F\|_2\|G\|_2,\qquad
       \Delta=\min(2a,\theta,1-\theta,1-2A)>0.                  \tag{8}
\]
The expectation uses the uniform disjoint pair law conditioned
on the root sign of the whole twist.

**Proof.** The sign constraint is a linear combination of two
products of bounded functions of the individual subsets, with
bounded coefficients, by [the sign computation](HECKE_DYADIC_FOURIER.md#transfer-between-subset-sizes).
Start with independent subsets. Write $J$ for the number of
interval primes, so conditioning on disjointness costs
$1+O(k^2/J)$ as a normalizing multiplier. Expand the indicator
of disjointness exactly as
$\sum_{S\subseteq Q\cap R}(-1)^{|S|}$. For a fixed $S$ of size
$i$ condition on its inclusion in both subsets. The two
remaining subsets are independent on the complement, and
$(\prod_{p\in S}p)^2$ is coprime to every $n$ so contributes
character one. Write $\|F\|_{2,S}$ for the conditional norm,
and similarly for $G$.

On $T\le n<2T$ apply the
[quadratic large sieve of Heath-Brown, Theorem 1, p. 237](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=3)
to the averages over $Q'=Q\setminus S$. This gives
\[
 \sum_n\left|\mathbb E\left[F(Q)(Q'/n)\mid S\subseteq Q\right]\right|^2
       \le B^{o(1)}
       (1+T/B^{(q-i)/k})\|F\|_{2,S}^2 .
\]
Indeed the products are distinct odd squarefree numbers at
most $(2X)^{q-i}$, and their count
$\binom{J-i}{q-i}=B^{(q-i)/k+o(1)}$ uniformly in $i$.
The same reasoning applies to $R'$. Use Cauchy–Schwarz and
the maximum coefficient. The inclusion probabilities summed
over $S$ of size $i$ are
\[
                \binom qi\binom ri/\binom Ji
                    \le B^{-i/k+o(1)} .
\]
The average over such $S$ of $\|F\|_{2,S}\|G\|_{2,S}$ is at
most $\|F\|_2\|G\|_2$ by Cauchy–Schwarz and uniformity. Thus
the cost at $i$, apart from the two norms, is at most
\[
  B^{o(1)}T^{-1/2} B^{-i/k}
     \sqrt{(1+T B^{-(q-i)/k})(1+T B^{-(r-i)/k})}
   \le B^{o(1)}\sqrt{T^{-1}+B^{-q/k}+B^{-r/k}+T/B}.
\]
Summing over the $O(k)$ intersection sizes and $O(L)$ dyadic
ranges proves (8). This treatment avoids an additive collision
error from replacing subsets by independent draws.

**Corollary (Partial resampling).**
Under (E), for every fixed $f\in\mathcal B$,
\[
        \left\|\mathbb E_b[U_L(f)\mid Q]\right\|_{L^2_b}=o(1).
                                                                    \tag{9}
\]
In particular take any fixed $l\ge2$ and, conditionally on $Q$,
sample $l$ independent completions from the conditional law,
each of size $r$ avoiding $Q$ with the required total sign.
For $f_1,\ldots,f_l\in\mathcal B$ the expected product of one
centered zero sum on each resulting twist tends to zero, with
no total bandwidth constraint. In this section $\mathcal B$
is as in [the box criterion](HECKE_DYADIC_RIGIDITY.md#consequence-for-interval-twists).

**Proof.** First take support away from frequency zero.
Z(9) under (E) for this curve, using the
[fixed symmetric-square argument](HECKE_DYADIC_FOURIER.md),
replaces $U_L(f)$ by $A_L(f)$ up to a uniform $o(1)$.
Apply (8) with $G=1$ and dualize. The law of $Q$ under the
sign condition has density $1+o(1)$ uniformly with respect
to the original uniform law. Indeed the remaining $r$ primes
have product label asymptotically uniform by fixed-modulus
equidistribution, also after deleting $q$ primes, with
replacement costing $O(k^2/J)$ in probability. For general
$f$ cut its transform by a smooth cutoff on $|u|\le2\epsilon$
equal to one below $\epsilon$. The removed low piece has
limiting squared norm $O_f(\epsilon^2)$ by Z(11) since its
doubled bandwidth is small. Conditional expectation contracts
the norm, proving (9). The conditional means have bounded
moments of every fixed order by Z(8) and Jensen. Interpolate
and use conditional independence and Hölder to conclude.

This leaves a precise term in the original two-test problem.
For any fixed $f,h\in\mathcal B$ on **the same** twist,
\[
 \mathbb E_b U_L(f)U_L(h)
     =\mathbb E_b\operatorname{Cov}_b(U_L(f),U_L(h)\mid Q)+o(1).
\]
Thus for every fixed positive fraction resampled the entire
possible discrepancy from $V(f,h)$ is in the conditional
covariance within each completion law.

### Resampling a vanishing fraction

Set
\[
  \omega_B=\frac1{\log_4 B}+\frac{\log(2k\log X)}{\log X},
\]
where $\log_4$ denotes four iterated natural logarithms. For
$|a_n|\ll n^{-1/2}$ the bound (8) holds with
$\theta=q/k$ for **all** $1\le r\le k-1$ and $o(1)$ in the
exponent replaced by $O(\omega_B)$. Indeed
[Z. Liu, Theorem 1, p. 3](https://arxiv.org/pdf/2505.09637v2#page=3)
gives the large sieve loss $B^{O(1/\log_4 B)}$ in these ranges.
For instance in Theorem 1 take the exponent $C'/\log_4 B$
for a sufficiently large absolute $C'$, sum dyadic blocks by
Cauchy–Schwarz and absorb logarithms in the loss. Singleton blocks at product
one can be bounded directly. The factors
$2^k$, $k^{O(k)}$ and $(\log X)^{O(k)}$ from sizes and
binomial coefficients all fit in $B^{O(\omega_B)}$.
The uniform label estimate in the proof of (9) holds even for
$r=1$, since the absolute label mean tends uniformly to zero
and its $r$th power is no larger.

Consequently (9) and the mixed product conclusion still hold
when $r/k\to0$ provided $r/(k\omega_B)\to\infty$.
For example one may take $r=\lceil k\sqrt{\omega_B}\rceil$,
or **just one fresh prime** if $k\omega_B\to0$.
In particular the latter applies for $k=o(\log_4 X)$,
$k\to\infty$. The shared part is retained exactly.

## Translating one test on a common twist

**Theorem (Translations in the half-bandwidth box).**
Assume (E). Take any fixed list $f_1,\ldots,f_l\in\mathcal B$.
In [the distinct-prime identity (5)](HECKE_DYADIC_FOURIER.md#which-signed-prime-sums-are-missing)
replace $f_1$ by
\[
       f_{1,t}(x)=\tfrac12(f_1(x+t/(2\pi))+f_1(x-t/(2\pi))).
\]
Write $D_X(t)$ for the resulting arithmetic left side minus
the model right side. Then
\[
   \sup_{t_0\in\mathbb R}
    \frac1T\int_{t_0}^{t_0+T}|D_X(t)|^2\,dt\longrightarrow0
                    \quad\text{if }\frac{\log T}{\omega_B\log B}
                                          \longrightarrow\infty. \tag{10}
\]
If $f_1$ has bandwidth strictly below $1/4$, any $T\to\infty$
suffices. There is no total bandwidth restriction. The conclusion
concerns the **prime** identity. For translations growing rapidly
the gamma and conductor terms in a zero statistic require
separate centering.

**Proof.** Write $u_p=\log p/L$ and $a_p=a_p(f_1)$ as in
[the one-sided criterion](HECKE_DYADIC_BLOCKS.md).
First let $W(D)$ be any statistic with bounded conditional
$L^2$ norm. For $p\le B$ put $d_p=\mathbb E_b W(D)\chi_D(p)$.
Then
\[
                           \sum_{p\le B,\ p\notin\Sigma}|d_p|^2
                                    \le B^{O(\omega_B)}.          \tag{11}
\]
Apply the explicit quadratic large sieve to the distinct
squarefree products $P\le (2X)^k$ with weights $W(D)$ divided
by the number of products in the sign class. Their squared
weight sum is $O(B^{-1+O(\omega_B)})$ and $(\delta/p)$ is
harmless. This proves (11).

If the first transform is supported away from zero, say
$u_p\ge a>0$ on its positive support, (11) gives
\[
 \frac1T\int_{t_0}^{t_0+T}\left|\sum_p a_p d_p\cos(tu_p)\right|^2dt
            \ll B^{O(\omega_B)}(L/T+B^{-2a}).                    \tag{12}
\]
Indeed majorize the interval by a translated smooth nonnegative
bump of length $O(T)$. Its normalized Fourier kernel is bounded
by $C(1+T|u_p-u_q|)^{-2}$, treating each exponential separately.
In the quadratic form apply $2|a_p d_p a_q d_q|\le
|a_q|^2|d_p|^2+|a_p|^2|d_q|^2$. The supremum over $v$ of
$\sum_p |a_p|^2(1+T|u_p-v|)^{-2}$ is $O(L/T+B^{-2a})$
by counting integers with weight $1/n$ on intervals of log
length $L/T$ and summing the decaying kernel.

For bandwidth below $1/4$, including zero, consider the linear
map from $W$ to $\mathbb E_b W A_L(f_{1,t})$ in the smoothly
weighted $L^2(dt/T)$ space. The kernel of the map times its
adjoint is the prime covariance kernel. Off the prime diagonal
it contributes $o(1)$ uniformly in $t,t'$ by the
[large sieve proof of Z(12)–(13)](HECKE_DYADIC_ZEROS.md#a-large-sieve-alternative-for-growing-subsets)
at twice the first bandwidth. Only absolute tuple weights
enter there, and the cosines are bounded. The diagonal kernel
is the Gram kernel of the vectors with entries
$a_p\cos(tu_p)(\mathbb E_b\chi_D(p)^2)^{1/2}$. Its operator norm
is bounded as in (12), now without the sieve loss and with
$O(1/T+1/L)$ for the local mass. Indeed
$|a_p|^2\ll (\log p)/(Lp)$ and partial summation with Chebyshev
bounds the mass on any interval of $u$-length $1/T$ by that
quantity. This proves the assertion for short bandwidths.
Split off such a piece at zero to cover general $f_1$.

Take $W$ to be the sum over distinct primes for the remaining
tests, before averaging. It has bounded fixed moment norms by
[Z(8) and the formal logarithm argument](HECKE_DYADIC_FOURIER.md#which-signed-prime-sums-are-missing).
The same is true with one prime excluded, uniformly in that prime,
since the linear sums change by bounded terms and all higher
coefficients are bounded absolutely. We must remove collisions
of the first prime with one remaining position $j$. For each
$j$ the resulting cosine sum has coefficients bounded by
$C|a_p(f_1)a_p(f_j)|$ by the preceding observation. Its total
absolute mass is bounded, and its mass on intervals of length
$1/T$ is $O(1/T+1/L)$ by Cauchy–Schwarz. The smooth kernel
estimate again gives a vanishing mean square. This proves that
the arithmetic side in (10) tends to zero in this norm.

The model side tends to zero pointwise as $|t|\to\infty$.
Indeed $V(f_{1,t},f_j)\to0$ by Fourier decay. In each remaining
term the centered translated sum has asymptotically zero
correlation with any fixed polynomial of the other sums.
To see this expand by partitions of the indices. If the
translated factor shares an index with another term, their
product tends to zero in $L^1$ on the half-line. For a separate
index, subtract the product of means. Every remaining determinant
term contains a cross entry between that variable and a fixed
one, tending to zero when their separation grows. Translate the
variable back and apply dominated convergence using the bounded
kernel and integrable Schwartz factors. Deterministic central
terms cancel on centering, and the model mean is exactly
$\mu(f_{1,t})$ on this support. The same bounds give uniform
boundedness in $t$, proving the claim about interval averages.

Neither (9) nor (10) evaluates the missing fixed pair moment
at $t=0$ on a common twist. In the growing-order theorem (2) the list
length and the microscopic bandwidths change together. In the
[sparse block criterion](HECKE_DYADIC_BLOCKS.md) the repeated
test must instead remain fixed.
