# Reflection of balanced coefficient sums in the interval twist family

Use $E=[1,-1,1,-9,-8]$, fixed $\delta=\pm1$ and $D=\delta P$ for
a uniform product of $k$ distinct primes in $[X,2X]$,
$k\to\infty$, $k=X^{o(1)}$. Put $L=2k\log X$, $x_n=\log n/L$,
$w=W(E_D)=(-1)^b$ and use the law conditional on either sign.
We assume [elliptic RH (E)](HECKE_DYADIC_ZEROS.md#inputs-and-comparison)
for the twists. Smooth reflection uses the quadratic large sieve.
The shortening below one also works without a separate Dedekind
ERH assumption. The small-kernel estimate itself is unconditional.
Z refers to the zero density note and S to
[the signed sums note](HECKE_DYADIC_SIGNED.md).
There is no BSD or rank converse input.

Use the primitive character $\chi_d$, coefficients $\mu,\lambda$
of the inverse and ordinary series, and $B_D(s)=L(E_D,1+s)$ of
[S(2)](HECKE_DYADIC_SIGNED.md#arithmetic-and-comparison). For fixed
$r\ge1$ put
\[
  T_D(\Phi)=\sum_{\mathbf m,\mathbf n}
    \Phi(\mathbf x_m,\mathbf x_n)
       \prod_{i=1}^r\frac{\mu(m_i)\lambda(n_i)\chi_d(m_i n_i)}
                              {\sqrt{m_i n_i}},
       \qquad \Phi\in C_c^\infty(\mathbb R^{2r}).
\]
Write $u_i,v_i$ for the inverse and ordinary coordinates and
$R_j$ for reflection $v_j\mapsto1-v_j$ fixing the others.

**Theorem (Smooth reflection).**
For every fixed $1\le p<\infty$
and support in a fixed box, some finite $N$ gives
\[
 \|T_D(\Phi)\|_p+
  (\log X)\|T_D(\Phi)-wT_D(\Phi\circ R_j)\|_p
                     \ll_{p,r,\mathrm{box}}\|\Phi\|_{C^N}.       \tag{1}
\]
There is no inequality between the lengths of the factors.
In particular the sum is small in every fixed moment on tests
satisfying $\Phi\circ R_j=-w\Phi$, including tests supported
entirely in the balanced region of S(11). We give examples
where the same assertion holds with the diagonal removed.
We also show that S(11) on any patch inside $(1/2,1)$ needs
only ordinary coordinates $\le1/2+\epsilon$.

The proof bounds products of ratios on variable contours.
[Rodgers, Theorems 1.4 and 1.7](https://arxiv.org/pdf/1502.05658v3)
gives moment bounds for local zeta ratios under RH and derives a
ratios conjecture with real translations from GUE for vertical zeta averages. We need
estimates for a discrete twist average, with heights in scaled
units that are unbounded in the inversion. We allow the real
parts to increase logarithmically with these heights, and also
to move further right on exceptional events. We need no
identification of the limiting zero law.

## Control of the contours

Here and below constants without subscripts in exponential rates
are independent of the requested tail exponent. We prove that
for every $A\ge1$ one can choose $M=M(A)$ and $V_0=V_0(A,M)$
such that for $V_0\le V\le L$ the following holds outside an
event of probability $\ll_A e^{-AV}$. Set
\[
       B_j=\min(L,V+M\log(2+j))\qquad(j=0,1,\ldots).
\]
On each segment $\Re z=B_j$, $j\le|\Im z|\le j+1$, and the
horizontal connectors to the next segments,
\[
 \left|\log\left|B_D(z/L)/B_D(V/L)\right|\right|
                                         \le C\Re z .             \tag{2}
\]
The bound at $V=L$ is deterministic by absolute convergence,
uniformly at all heights. We can take $M\ge10$ and $V_0\ge10M$.

### Short sums and counts

Fix a sufficiently large $C_0$ for the applications, then take
$c>0$ sufficiently small. For $V\le B\le L$ take $m$ even with
$cB/2\le m\le cB$. Use real weights outside $\Sigma$, supported on
$p\le e^{C_0 L/B}$, with
\[
 |a_p|\le C_0 p^{-1/2}\min(1,Q\log p/L),\qquad
 1\le Q\le e^{C_0 B},\qquad S^2=\sum_p a_p^2 .
\]
Then
\[
     \left\|\sum a_p\chi_d(p)\right\|_m
                       \ll \sqrt m\,(S+m^{1/10}).                \tag{3}
\]
It matters here that the loss $m^{1/10}$ is additive. We keep
the variance weight for every paired position in the moment.

Work on any profile fixing the sign. For the squarefree kernel
$l>1$ of a tuple product, let $\mu_l$ be the maximum absolute
mean of $(q/l)$ over the prime cells. By the coefficient estimate
in [Z(12)–(13)](HECKE_DYADIC_ZEROS.md#a-large-sieve-alternative-for-growing-subsets),
the absolute character mean is $\ll\mu_l^{3k/4}+X^{-k/4}$.
Indeed with $U=\max(\mu_l,X^{-1/3})$ and cell sizes $\asymp J=X/\log X$,
the bound there is $U^k\exp(O(k^2/(JU^2)+km/(JU)))$, still
$O(U^k)$ since $m\le L=X^{o(1)}$. The threshold term costs
$X^{-k/4}(\sum|a_p|)^m\ll e^{-c_1 L}$ since
$\sum|a_p|\le 2C_0 e^{C_0L/(2B)}$ and $c$ is small.
For dyadic $T<l\le2T$ up to $l\le e^{cC_0L}$, the estimates
around Z(13) from [Heath-Brown, (3) and Corollary 2](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=4)
give
\[
 \sum_l\mu_l^{3k/4}\ll
 \begin{cases}
 \log X,& T\le X^{1/3},\\
 T^{1/10},& T>X^{1/3}.
 \end{cases}
\]
Here $2cC_0<1/4$, so $\lceil\log_X T\rceil\le\lfloor3k/8\rfloor$
for large $k$.

For $s=\omega(l)$ leave one position per prime of $l$ unpaired
and pair the remaining positions. There are at most
$m^s m^{(m-s)/2}$ choices. Thus for this $l$ the total absolute
coefficient is at most
\[
 C_0^s m^{(m+s)/2} S^{m-s} l^{-1/2}\min(1,Q\log l/L).
\]
Since $l\ge s!$, summing the last two factors against $\mu_l^{3k/4}$
costs $\ll (1+Q\log X/L)(s!)^{-2/5}$ by dyadic summation,
using $\log(2T)\ll T^{1/10}$ on the small blocks. The prefactor
is at most $C^m$. As $m^s/s!\le e^m$, the contribution at each
$s$ is bounded by $C^m m^{m/2}S^{m-s}m^{s/10}$. Square products
cost at most $m^{m/2}S^m$ by pairing. Sum over $s$ and mix the
profiles to obtain (3).

Write
\[
               J(t,B)=\sum_\gamma
                 \left(1+((L\gamma-t)/B)^2\right)^{-1}
\]
over zeros $1+i\gamma$ with multiplicities. Uniformly for
$\log(2+|t|)\le 2L$,
\[
             \Pr(J(t,B)>C B)\ll e^{-c_2 B\log B}.                \tag{4}
\]
To see this, divide the scaled line into windows of length $B$
starting at $t+lB$, $l\in\mathbb Z$, and majorize each count
by [Z(7)](HECKE_DYADIC_ZEROS.md#explicit-formula-and-positivity)
at $H=L/B$ with a translated fixed nonnegative band-limited
Schwartz majorant, adding its reflection. Sum with weights
$O((1+l^2)^{-1})$. The conductor costs $O(B)$, the gamma term
$O((1+\log(2+|t|+B))/H)$ after summation and prime powers of
exponent at least two cost $O(1)$. The prime term on each
window has (3) with $Q=B$ and $\sum a_p^2\ll1$ by partial summation,
uniformly under translation. The weighted sum has moment norm
$O(m^{3/5})$ by Minkowski, giving (4) by Markov's inequality.

Take (4) simultaneously at $(j,B_j)$ and $(0,B_j)$ for $B_j<L$,
and at $(0,B)$ on the dyadic scales from $V$ through $L$,
including $L$. The failure probabilities sum to $\ll_A e^{-AV}$
on increasing $V_0$. Comparability of the summands extends the
bounds to $|t-j|\le1$, $B_j\le B\le B_{j+1}\le2B_j$ and to
all $V\le B\le L$ at height zero. The paired Hadamard product
of the completion, even or odd by S(2), gives
\[
 \frac{d}{da}\log|B_D(a/L)|
       =J(0,a)/a-r_D/2+O(1/L),\qquad
 r_D=L^{-1}\log(431d^2/(2\pi)^2)=1+O(1/\log X).
\]
Thus comparison from $V$ to $a$ on the real axis costs
$O(a)$, including $a=L$. This proves (2) also for the entire
vertical line $\Re z=L$ on this event.

### Moving in height

Fix $j$ with $B=B_j<L$, $B\le a\le B_{j+1}$ and $j\le t\le j+1$.
Use the even part $f$ of
\[
  \tfrac12\log\frac{a^2+(2\pi x-t)^2}{a^2+(2\pi x)^2},
       \qquad
  \widehat f(u)=-\frac{e^{-a|u|}}{2|u|}(\cos(tu)-1).
\]
Here $\widehat f(0)=0$. Write $\psi=\Gamma'/\Gamma$ and
\[
       \mathcal G(g)=\frac{2}{L}\int_{\mathbb R}
             g(x)\Re\psi(1+2\pi ix/L)\,dx .
\]
Then
\[
       \log |B_D((a+it)/L)/B_D(a/L)|=Z_L(f)-\mathcal G(f).        \tag{5}
\]
Indeed the paired Hadamard product gives $Z_L(f)$ for the
completed ratio, including any central power. The real conductor
term cancels. The log modulus of the gamma ratio is
$\mathcal G(f)$ by differentiating in $a$ and applying the
Poisson formula in the right half-plane to $\Re\psi(1+z)$,
which grows at most logarithmically. The integrated identity
has zero constant at infinity by Stirling and the bound
$|f(x)|\ll_t(a^2+x^2)^{-1}$ for $a>2(1+t)$.

Cut $\widehat f$ by $\zeta_0(Bu)$, with $\zeta_0$ smooth even,
one on $[-1,1]$ and zero outside $[-2,2]$. Call the retained
test $g$. Uniformly for $1\le a/B\le2$,
\[
             |f(x)-g(x)|\ll
             \sum_{y=0,t,-t}(1+((2\pi x-y)/B)^2)^{-1}.
\]
This follows by rescaling $Bu$ in the discarded smooth
exponential tail and separating the translations. Thus (4)
on the preceding event bounds the zero cost by $O(B)$, and
the gamma cost is $O(B)$ since $\log(2+j)\le2L$. For $g$ use
the exact formula underlying Z(7), with gamma integral
$\mathcal G(g)$ and all prime powers. The cusp at zero is
allowed. Multiply $g$ by an even Schwartz cutoff $\varphi(\eta x)$
of compact Fourier support with $\varphi(0)=1$, then let
$\eta\downarrow0$ for fixed parameters. The transforms converge
uniformly on a common compact set. The zero sum and gamma
integral converge by the inverse-square decay and the order-one
zero count. The conductor contribution vanishes in the limit.

Powers of exponent at least three and fixed primes in the
formula cost $O(1)$ by absolute summation, since for $u=h\log p/L$
one has $(\log p/L)|\widehat g(u)|\ll1/h$. Squares cost
$O(1+\log(2+j))$ using
\[
 \sum_{p\le \exp(2L/B)}
            \frac{\min(1,((1+j)\log p/L)^2)}p
                                  \ll 1+\log(2+j) .              \tag{6}
\]
Split at $\exp(L/(1+j))$ and use partial summation, starting
at 2 if the split is lower. The prime terms have coefficients
\[
     \lambda_p p^{-1/2} e^{-au_p}
             (\cos(tu_p)-1)\zeta_0(Bu_p),\qquad u_p=\log p/L.
\]
Their squared norm is $O(1+\log(2+j))$ by (6), and the
coefficient bound in (3) holds with $Q=1+j$.
These bounds hold also after one derivative in either variable
and after the mixed derivative, since $u_p\le2/B$ and the
$t$ derivative retains a factor $\sin(tu_p)$.

On each of $O(1+M)$ rectangles of side lengths at most one
covering the specified $(a,t)$ range, (3) and integration of
the derivatives from one corner bound the $m$-norm of the
supremum of the absolute prime sum by
$C\sqrt{m(1+\log(2+j))}+C m^{3/5}\ll B/\sqrt M$,
taking $V_0\ge M^{5/4}$. The constants here are independent
of $M$. By Markov the probability it exceeds
$B$ anywhere on these rectangles is
$\ll(1+M)(C'/\sqrt M)^m$. Choose $M$ so large that these
probabilities sum over $j$ to $\ll_A e^{-AV}$, then $V_0$
large enough for (4). This finishes (2) by (5), using conjugation
for negative heights.

## Mellin inversion and reflection

Use the transform
$\widetilde\Phi(\mathbf z)=\int\Phi(\mathbf x)e^{\mathbf z\cdot\mathbf x}\,d\mathbf x$
with upward inverse contours and measure $dz/(2\pi i)$. On
lines of real part $L$ one gets the product of $r$ ordinary
$B_D(z/L)$ and $r$ reciprocal factors. By (E) there are no
poles in the open right half-plane. Move all lines to the
contour of (2), a finite deformation for fixed $L$. The
common normalization by $B_D(V/L)$ cancels. On the good event
the product is bounded in modulus by $\prod e^{C\Re z}$.

To reflect one ordinary factor first move its line alone
from $L$ to $-L$, using entireness, vertical polynomial growth
on fixed strips and rapid transform decay. Substitute $z\mapsto-z$,
then apply S(2). Besides $w$, the extra factor is
\[
        e^{r_D z}\frac{\Gamma(1+z/L)}{\Gamma(1-z/L)}.
\]
Replacing it by $e^z$ gives exactly the transform for
$\Phi\circ R_j$. On $0\le\Re z\le L$ the difference is
\[
              O\left(e^{2\Re z}(1+|z|)^3/\log X\right).
\]
Use Taylor for $|z|\le L/2$, the uniform Stirling bound
$O((1+|z|/L)^2)$ for the gamma quotient elsewhere, and the
bound on $r_D-1$. Move the lines as before, now also for the
difference.

For support in $[-R,R]^{2r}$ and either sign of each argument,
integration by parts gives
\[
  |\widetilde\Phi(\pm z_1,\ldots,\pm z_{2r})|
       \ll_{R,r,n}\|\Phi\|_{C^{2rn}}
                \prod_i e^{R\Re z_i}(1+|\Im z_i|)^{-n}
               \qquad(\Re z_i\ge0).
\]
Choose $n>(R+C+2)M+10$. The contour integrals are absolutely
bounded on the good event, giving for both quantities inside
the norms of (1), including the multiplier $\log X$, a bound
$C_{A,r,R}\|\Phi\|_{C^{2rn}} e^{C_{r,R}V}$ with $C_{r,R}$
independent of $A$. Indeed the length per unit of height is
$O(1+M)$ and the extra exponential cost from $M\log(2+j)$
is absorbed by the decay. This holds deterministically for
$V=L$. Choose $A>pC_{r,R}+1$ and use the first successful
$V$ among successive integers from $\lceil V_0\rceil$ and
the endpoint $L$. The probability of reaching a later choice
is bounded by the previous failure probability, without any
independence. Summing proves (1).

## Signed consequences with the diagonal removed

Write $T_D^\circ$ for the sum with $\prod m_i n_i$ nondiagonal
in the sense of S(3), so some prime outside $\{2,431\}$ has
odd valuation.

**Corollary (A signed evaluation).**
For $r=1$, every $F\in C_c^\infty(\mathbb R)$ and every smooth
compact cutoff $\rho$ equal to one on a neighborhood of $[0,1]$,
\[
  T_D^\circ\big(\rho(v) F(1+u-v)\big)
                   = wF(0)+o_{L^p}(1).                          \tag{7}
\]
Indeed by (1) the full sum is $wT_D(\rho(1-v)F(u+v))$
up to $O_{L^p}(1/\log X)$. We may drop $\rho(1-v)$ at the
same cost. The difference on the positive quadrant has
$v>1+\epsilon$ for some $\epsilon>0$. Use a smooth compact
extension supported there and apply (1) again, since reflection
now has negative ordinary coordinate. Without this cutoff
inverse convolution gives exactly $F(0)$. For the original
diagonal the uniform limit by [S(8)](HECKE_DYADIC_SIGNED.md#the-two-diagonal-calculations)
is
\[
            \tfrac12\left(\Phi(0,0)-
                  \int_0^\infty\partial_v\Phi(u,0)\,du\right)=0
\]
for the stated test. This proves (7). The full sum estimate
has error $O_{L^p}(1/\log X)$.

For $r=2$ the limiting diagonal has Laplace transform
\[
       \frac{\prod_{i,j=1}^2(s_i+t_j)}
               {4s_1s_2(s_1+s_2)(t_1+t_2)},                    \tag{8}
\]
where $s_i$ are inverse and $t_j$ ordinary variables. To verify
this, use the diagonal Euler series with shifts $s_i/L,t_j/L$
on scaled lines of real part one. At $p\notin\{2,431\}$,
$p\nmid P$, the coefficients of degree two are

| indices | coefficient |
|---|---|
| repeated inverse | $1$ |
| repeated ordinary | $\lambda_p^2-1$ |
| two different inverse or two different ordinary | $\lambda_p^2$ |
| one of each | $-\lambda_p^2$ |

For a pair of shifts with scaled sum $z$, match $1$ with
$\zeta(1+z/L)$ and $\lambda_p^2-1$ with $L_2(1+z/L)$,
using reciprocals for negative signs. After division the
remaining product is regular and uniformly bounded in a fixed
small polydisk in the unscaled shifts, exactly as for S(8).
Indeed degrees at least four cost $O(p^{-2+4c})$ in radius
$c<1/8$, and the primes of $P$ cost $e^{O(kX^{-1+2c})}$.
The two unrestricted primes have regular local factors.
The symmetric square factors are regular and nonzero near one
by the fixed-curve argument there. The zeta poles yield (8).
The residual analytic multiplier has value one at zero by
putting all shifts equal, when both (8) and the original
series equal one by convolution. Uniform holomorphy on a
slightly larger polydisk gives convergence of that multiplier
to one for fixed scaled shifts. Outside heights $\le\sqrt L$
the polynomial bound in $L$ from absolute Euler products
suffices by transform decay. This proves the claimed limit
uniformly in $D$ after inversion.

In particular the $r=2$ diagonal limit is supported on $v_1=v_2$.
Indeed $1/(t_1+t_2)$ represents integration on the common ray,
the other denominators act on inverse variables only, and the
numerator differentiates. For $r=1$ the support is in $v=0$.
Hence for either $r=1,2$ and $\Phi$ and its reflection supported
away from the respective diagonal support, (1) gives
\[
         T_D^\circ(\Phi)-wT_D^\circ(\Phi\circ R_1)
                                      =o_{L^p}(1).               \tag{9}
\]
For example take small neighborhoods of $(u,v)=(.18,.47)$
or $(u_1,u_2,v_1,v_2)=(.08,.09,.47,.06)$ and their reflections.
Both total sizes lie in $(.60,.80)$ and the complements of
the largest coordinates exceed $.05$. Thus (9) gives signed
cancellation within the two and four factor regions of S(11),
where the long coefficient theorem S(3) does not apply.

## Discarding small kernels for a separated ordinary factor

For $r=1$ write $\kappa(n)$ for the squarefree kernel outside
$S=\{2,431\}$ and $G_D$ for the
[short normalized prime sum](HECKE_DYADIC_PRIME_LOG.md#statements).

**Lemma (Kernels below half support).**
Fix $0<\beta\le1/4$, $0<\epsilon<1/64$ and a smooth compact test
supported on $v-u\ge\beta$ and $u+v\le1$ in the positive quadrant.
In $T_D(\Phi)$ restrict to $\kappa(mn)\le e^{(1/2-\epsilon)L}$.
On either sign, the mean of this restricted sum with any fixed
polynomial weight $q(G_D)$, is $O(e^{-\eta L})$ for some $\eta>0$. This
estimate uses no RH assumption. We estimate the very small kernels
before averaging and use the large sieve for the rest.

First fix $a=\kappa(mn)\le e^{\beta L/64}$ and $m$. Put
$t=\kappa(m)$ and $r=\kappa(am)$, so $t/a\le r\le at$.
The $n$-series is [S(10)](HECKE_DYADIC_SIGNED.md#power-saving-below-the-transition)
with prescribed kernel $r$. That Euler identity and its line
shift use only the fixed symmetric square, independently of
the character estimate S(6). In detail the series in
$\lambda(n)\chi_d(n)n^{-1/2-z}$ is
\[
 B_{D,S}(z)\frac{\chi_d(r)}{r^{1/2+z}}
 \frac{L_2^{(SP)}(1+2z)}{\zeta^{(SP)}(2+4z)}
 \prod_{p\mid r}\frac{\lambda_p}{1+p^{-1-2z}},\qquad S=\{2,431\},
\]
with notation as there. This includes zero if $r$ meets $P$.
Cut the test off smoothly below $v=\beta/2$, retaining it for
$v\ge\beta$, which changes no term on the positive quadrant.
Shift the smooth Mellin inversion to $\Re z=-h_0=-1/16$.
There are no poles and growth in height is polynomial as in
S(10). The transform saves $e^{-h_0L(x_m+\beta)}$ by the support, up to
a polynomial in $L$ and arbitrary height decay. Since
$r^{-1/2+h_0}\le a^{1/2+h_0}t^{-1/2}m^{h_0}$, the sum on this
kernel is bounded, uniformly in the twist, by
\[
 e^{-\beta L/16+o(L)} a^{1/2+1/16}
     \sum_{m\le e^L}\frac{\tau(m)^C}{\sqrt{m\kappa(m)}} .
\]
Here the extra divisor powers of $a$ are $e^{o(L)}$. The sum
is polynomial in $L$ by writing $m=m_S\kappa(m)j^2$ and using
harmonic divisor sums. Thus even summing over all such $a$
saves exponentially since $|q(G_D)|\le e^{o(L)}$
by the prime cutoff and $(3/2+1/16)/64<1/16$.

For $e^{\beta L/64}<a\le e^{(1/2-\epsilon)L}$ we use the sieve.
Expand $q(G_D)$ into terms with characters $\chi_d(l)$, where
$l=e^{o(L)}$ and the total absolute coefficient is $e^{o(L)}$
by the prime cutoff. Fix one such $l$. The kernel $a'=\kappa(al)$
is between $e^{\beta L/75}$ and $e^{(1/2-\epsilon/2)L}$ eventually.
For each $a'$ the original $a$ is determined by $l$, with
$a^{-1/2}\le\sqrt l\,(a')^{-1/2}$. The absolute coefficient
on this kernel is at most $e^{o(L)}(a')^{-1/2}$ by writing
$mn=2^i431^j a z^2$, summing $1/z$ and bounding the
factorizations and coefficients by fixed divisor powers.

Work on cells specifying just the residues modulo $8\cdot431$,
then mix profiles of the required sign. They fix the local
characters on $S$. Use the maximum absolute cell mean $\mu_{a'}$
of $(q'/a')$ over the interval primes $q'$. As in (3), the
additional zeros in the character from square factors number
$O(L)$, which does not affect the coefficient bound since
$L=X^{o(1)}$. Thus for any fixed $\alpha<1/2$, $\alpha>0$,
the absolute character mean is
$\ll\mu_{a'}^k+X^{-\alpha k}$. In fact the bound with
$U=\max(\mu_{a'},X^{-\alpha})$ is
$U^k\exp(O((k^2/U^2+kL/U)\log X/X))$.
For dyadic $T<a'\le2T$ the proof of Z(13) gives
\[
 \sum_{a'}\mu_{a'}^k\ll_\xi
      T^\xi(1+T X^{-\lfloor k/2\rfloor})
\]
for every fixed $\xi>0$. This uses the
[quadratic large sieve, Corollary 2](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=4)
on the $\min(\lceil\log_X T\rceil,\lfloor k/2\rfloor)$-th
power, as in Z(13). Multiplying by $T^{-1/2}$ gives exponential
saving throughout the indicated range for sufficiently small
$\xi$. The threshold term costs $e^{o(L)}T^{1/2}X^{-\alpha k}$
on each block, also exponentially small for
$1/2-\epsilon/2<\alpha<1/2$. This proves the lemma.

## Shortening the factors in the remaining one-level test

**Corollary (Shortening the factors).**
Take $1/2<a_0<b_0<1$ and the parameters and tests of
[S(11)](HECKE_DYADIC_SIGNED.md#a-reduction-to-two-and-four-factors).
Define $Q'_2,Q'_4$ from $Q_2,Q_4$ by the following operations
on the tests, leaving the coefficient sequence and nondiagonal
restriction fixed.

1. Replace $M(n)$ by $\mu(n)H(x_n)$ with $H$ smooth, equal to
   one through $c=b_0/2$ on the positive half-line and zero
   above $c+\eta<\min(1/2,a_0-h_1)$. Absorb $H$, $F$, $W_r$
   and the logarithmic factor in the smooth test $\Phi$ of
   $T_D^\circ$. Here the number of coordinates in $Q_{2r}$ is
   $2r$, with $r=1,2$.
2. Fix $\epsilon>0$. Take a smooth $U$ zero through
   $1/2+\epsilon/2$ and one above $1/2+\epsilon$. Replace
   $\Phi$ by
   \[
        (1-\sum_j U(v_j))\Phi+
                w\sum_j (U(v_j)\Phi)\circ R_j .                 \tag{10}
   \]
   The test before reflection can be extended with compact
   support in a sufficiently small neighborhood of the positive
   quadrant on its supported box. In particular keep each
   ordinary coordinate below one there.

Then the prime sum S(1) satisfies
\[
           A_b(F)=-2\{2Q'_2(F)-Q'_4(F)\}+O(1/\log X).           \tag{11}
\]
Every coordinate now has size $\le1/2+\epsilon$, and all
inverse coordinates have size strictly below $1/2$. Reflected
pieces have total size reduced by at least $\epsilon$. The
complement of every coordinate still has positive size bounded
below by $\min(h_0,1-b_0)$.

**Proof.** Step 1 preserves the convolution decomposition in
the proof of S(11). The convolution difference still has two
factors supported strictly above $e^{cL}$. In the terms discarded
by the cutoff $G$ the distinguished factor cannot be a truncated
inverse since $c+\eta<a_0-h_1$, and the other factors are unchanged
since $h_1<c$.

Here we need only $O(1/\log X)$ in place of the exponential error
of S(11). As in that proof the discarded terms combine to the
nondiagonal part of the mean of $T_D$ with test
$G(u)(u+v)F(u+v)$, where $v-u\ge a_0-2h_1>1/2$ and $u+v\le b_0<1$.
The original diagonal is exponentially small by the lemma
(the case $a=1$ of its first estimate). Reflect the full sum
by (1). The reflected total size is at most $1-a_0+2h_1<1/2$,
and the reflected ordinary coordinate exceeds $u$ by at least
$1-b_0$. Choose $\epsilon$ in the lemma small enough to include
every reflected kernel. Thus its entire mean is exponentially
small and the only larger error is the one in (1). This recovers
the needed reduction without the pointwise hypothesis (D).

For step 2 at most one $U(v_j)$ is nonzero. Put $v=v_j$ and
let $u$ be the sum of all other coordinates. On that piece
\[
                  v-u>1-b_0,\qquad 1-v-u>1-b_0 .
\]
Thus both the original and reflected diagonals are exponentially
small even before averaging. For clarity, fix the other factors
with product $m$ and apply the original diagonal line shift of
[S(10)](HECKE_DYADIC_SIGNED.md#power-saving-below-the-transition)
in the $n_j$ series. If $q$ is the squarefree kernel of $m$
outside $\{2,431\}$, the cost on shifting by $-h$, $0<h<1/8$,
contains $q^h e^{-hLv}$ or $q^h e^{-hL(1-v)}$ and each is
$\le e^{-hL(1-b_0)}$ since $q\le m$. The transform decay is
uniform in the fixed other coordinates. The number of their
factorizations and their coefficients cost at most $\tau(m)^C$.
The remaining sum of $\tau(m)^C/\sqrt{mq}$ costs a polynomial
in $L$ as in that proof. Hence (1) gives (10) with the stated
error after averaging. The size assertions follow from
$v\ge1/2+\epsilon/2$, $1-v\ge1-b_0$ and the original complement
bound. This proves (11).

This reduction still requires $2Q'_2-Q'_4=o(1)$ to give the
one-level law in these bands. In particular (9) does not bound
the component invariant under **signed** reflection. For even sign,
[the triangular test](HECKE_DYADIC_TRIANGLE.md) retains the edge
at $1/2$ and uses at most three factors. The
[half-bandwidth criterion](HECKE_DYADIC_RIGIDITY.md#consequence-for-interval-twists)
requires mixed moments of all orders, which are also open.
