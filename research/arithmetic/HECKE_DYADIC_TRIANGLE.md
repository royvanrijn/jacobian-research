# A triangular prime sum for even central values

Let $E=[1,-1,1,-9,-8]$, $D=\delta P$ for fixed $\delta=\pm1$ and
$P$ the product of a uniform $k$-subset of the primes in $[X,2X]$,
$k\to\infty$, $k=X^{o(1)}$. Put $L=2k\log X$, $V=\log L$ and
$x_n=\log n/L$. Use $\mathbb E_0$ for the even root sign and $d$
for the fundamental discriminant of the squareclass $D$.
The only direct RH assumption here is
[(E) for the elliptic twists](HECKE_DYADIC_ZEROS.md#inputs-and-comparison).
We use the [large sieve specialization at 431](HECKE_DYADIC_FOURIER.md).
Write Z, P, S and B before equation numbers in the
[zero](HECKE_DYADIC_ZEROS.md), [prime logarithm](HECKE_DYADIC_PRIME_LOG.md),
[signed sum](HECKE_DYADIC_SIGNED.md) and [reflection](HECKE_DYADIC_BALANCE.md)
notes. In particular
\[
 G_D= V^{-1/2}\sum_{\substack{(\log X)^{16}<p\le \exp(L/V^2)\\p\notin\Sigma}}
       \frac{\lambda_p\chi_d(p)}{\sqrt p},\qquad
 Z_D=\frac{\log|L(E_D,1)|+V/2}{\sqrt V}.
\]
As in [the central logarithm criterion](HECKE_DYADIC_LOGARITHMS.md),
$\log0=-\infty$, $\Phi$ denotes standard normal measure, and $A$ can
be any event on the full marked data in P(1).

The question is whether **one** conditional prime average has
nonpositive upper limit. We reduce it to two and three factors,
keeping the contribution at exactly $1/2$. In the three-factor
sum every coordinate is at most $3/8$ up to smooth cutoffs. Only
large squarefree kernels survive. **The sign of this remaining
average is open.** We also quantify how much error the central
interval application can tolerate.

## The test and what it would give

Write $Z(f)=\sum_\gamma f(L\gamma/(2\pi))$, counting both members
of each pair and including central multiplicities. Set
\[
 \sigma=3/4,\quad f_a(x)=\left(\frac{\sin\pi ax}{\pi ax}\right)^2,
 \quad F(t)=\widehat f_\sigma(t)=\sigma^{-2}(\sigma-|t|)_+,\qquad
 U_D(F)=-2\sum_{p\notin\Sigma}
       \frac{\lambda_p\chi_d(p)\log p}{L\sqrt p} F(x_p).
\]
For a fixed interval $I$ of positive Gaussian mass, including
the whole line, write $\mathbb E_I$ for further conditioning on
$G_D\in I$ and put
\[
 \Delta_I=\limsup_{X\to\infty}\mathbb E_I U_D(F)
         =\limsup_{X\to\infty}\mathbb E_I Z(f_\sigma)-11/6 .       \tag{1}
\]
The target is $\Delta_I\le0$. Below we give the precise
smooth version supported near $[1/2,3/4]$.

**Theorem (Error allowed in the triangle).**
Under (E), $\Delta_I\le8/9$. This upper bound is sharp for the
restricted moment and reflection data described in the
[polynomial models](HECKE_DYADIC_LOG_MODELS.md).
For the twists put
\[
 c_I=\liminf_{X\to\infty}\Pr_I\big(\text{no pair with }
                    L|\gamma|\le e^{-V^{1/4}}\big).
\]
Then
\[
 c_I\ \ge\ 1/12-\Delta_I/2,\qquad
             \Delta_I<320/1719\quad\Longrightarrow\quad c_I>0.    \tag{2}
\]
If $\Delta_J\le0$ on all fixed intervals $J$, then
\[
 \Pr_0(Z_D\in I)\ge\tfrac1{12}\Phi(I)-o(1),\qquad
 \Pr_0(Z_D\in I,A)\ge(\Pr_0(A)-11/12)_+\Phi(I)-o(1).             \tag{3}
\]
The full marked Gaussian law would immediately imply both
inequalities, since its joint factor is $\Pr_0(A)$.
The second bound is uniform in $A$. It does not give a factor
$1/12$ on every marked event. A common upper bound strictly below
$320/1719$ still gives a positive common factor in the first
bound, with the corresponding subtraction in the second.

### Conditioning and smooth approximation

For even real Schwartz tests $g_i$ whose bandwidths sum to less
than $1/2$, the limiting mixed moments of the $Z(g_i)$ under
$\mathbb E_I$ are Gaussian with
\[
 M(g)=\widehat g(0)+g(0)/2,\qquad
 C(g,h)=4\int_0^\infty u\,\widehat g(u)\widehat h(u)\,du .          \tag{4}
\]
Each product has its own support restriction. To check the
extension of P(3), first multiply the prime sums in Z(9) by
$G_D^j$ for fixed $j$. Their total support, including $j/V^2$,
stays below some fixed $\sigma'<1/2$. The proof using P(5)–(7)
disposes of all nonsquares with kernel above $(\log X)^{16}$.
For smaller nonsquare kernels an unpaired position must come from
one of the Z sums, giving the extra $\log d'/L$ at kernel $d'$
and the same $O(1/k)$ bound as in P(3). On squares the cross
covariances with $G_D$ vanish by P(3), repeated primes of
multiplicity at least four cost $o(1)$ as in P(5), and Z(11)
gives the other pairings. Use P(1), polynomial approximation of
the indicator in Gaussian $L^2$ and the uniform product moment
bounds from Z(8) to condition. In particular the conditioning
probability tends to $\Phi(I)$.

We can use (4) for a single continuous test of bandwidth at most
$1/2$ decaying as $O((1+x^2)^{-1})$. Dilate inward and multiply
by a Schwartz cutoff tending to one with sufficiently small
Fourier support. Z(8) and its unit interval proof give uniform
integrability and a summable majorant for the tails. The same
approximation justifies the explicit formula Z(7) for $f_\sigma$
at each fixed $X$, by uniform convergence of the transforms on
a common compact set. Z(9)'s square term uses only continuity
there. This gives (1) with
$M(f_\sigma)=1/\sigma+1/2=11/6$ and bounded fixed moments for
$U_D(F)$.

Put $a=1/4$. The function
\[
 f_\sigma+2(a/\sigma)^2(1-\cos\pi x) f_a
\]
majorizes $f_\sigma$ and has bandwidth $1/2$. Indeed the shifted
triangles cancel the two outer slopes. Its value at zero is one
and its integral is $1/\sigma+2a/\sigma^2$. This proves the upper
bound $8/9$ on the excess. Equivalently, the missing estimate in
(1) asks for $\liminf\mathbb E_I Z((1-\cos\pi x)f_a)\ge4$.
The added function vanishes on the lattice $2\mathbb Z$.

A pair in the stated window costs at least $2-o(1)$ in
$Z(f_\sigma)$, proving the first inequality of (2). Off this
event [the central approximation (5)](HECKE_DYADIC_LOGARITHMS.md#approximating-the-logarithm)
has loss at most twice the number of pairs with $L|\gamma|\le1$
times $V^{-1/4}$. This tends to zero in probability by Z(8).
Take a fixed interval just inside $I$ and use P(1) there with
$A$. Subtract the entire bad probability on the inner interval
without imposing $A$, then let the inner endpoints approach those
of $I$. This proves (3) and works for any common lower bound on
$c_J$.

### Using the third and fourth moments

The extra room in (2) comes from letting the nonnegative test
depend on the observed zeros. Put $b=1/8$ in this calculation,
write $E_r(x)=\int_{-r}^r e^{2\pi iux}\,du$, and set
\[
 B_a=E_{3/8}+aE_b,\quad
 \widehat K(u,v)=1_{\{|u|+|v|<b\}},\quad
 T(x)=(Z_y-M_y)K(x,y),\quad W(x)=B_a(x)-\lambda T(x).
\]
Here $y$ is the variable summed over zeros. All expressions with
sharp cutoffs mean limits of smooth tests as follows.

Approximate the two intervals in $B_a$ from inside by smooth even
cutoffs between zero and one with bounded variation, tending to
one in the interior. For the diamond use a finite sum of even
smooth tensor products on rectangles $|u|\le r, |v|\le s$ with
$r+s<b$. Take their sum between zero and one and tending to one
in the interior, for instance by a partition on the $v$-axis
with mesh tending to zero and inward cutoffs in $u$. First take
limits in $X$, then remove these approximations. The squared
long term tends to $(9/16)f_\sigma$ uniformly in mean by the
$O((1+x^2)^{-1})$ bound from integration by parts and Z(8).

For fixed approximants every other term of
$\mathbb E_I[Z(W^2)-2W(0)^2]$ uses (4). In $Z(B_aT)$ the total
bandwidth is below $3/8+b$, in $Z(T^2)$ below $2b$, and in
$T(0)^4$ below $4b$. The centered third moments vanish. To see
the contractions explicitly, the $v$-slice of the diamond
transforms back in $x$ to $E_{b-|v|}$. For $0<v<b$, multiplying
this by $B_a$ gives Fourier value $(1+a)2(b-v)$ at $v$.
Thus (4) and dominated convergence on the compact frequency
boxes give
\[
 \begin{aligned}
 \mathbb E_I Z(B_aT)&\to(1+a)\int_0^b4v\,2(b-v)\,dv=(1+a)/384,\\
 \mathbb E_I T(0)^2&\to\int_0^b4v\,4(b-v)^2\,dv=1/3072,\\
 \mathbb E_I[Z(T^2)-2T(0)^2]&\to
        \int_0^b4v\,[2(b-v)-6(b-v)^2]\,dv=13/6144 .
 \end{aligned}
\]
For the last line the outer mean minus two central copies is
the Lebesgue integral minus $3/2$ times evaluation at zero.
These integrals use only interior slices up to null sets.
Using $B_a(0)=(3+a)/4$ and
$\int B_a^2=(3+2a+a^2)/4$ gives the upper limit
\[
 \frac9{16}(\Delta_I-1/6)-\frac a{16}+\frac{5a^2}{32}
 -\frac{2\lambda(1+a)}{384}+\frac{13\lambda^2}{6144}
 =\frac9{16}\left(\Delta_I-\frac{320}{1719}\right)               \tag{5}
\]
at $a=43/191$, $\lambda=288/191$.

On a bad sample the pair contributes at least $2W(0)^2$ up to
an error tending to zero in mean. For fixed approximants, $W$
and its derivative on $[-1,1]$ are bounded by a fixed linear
combination of one and absolute values of finitely many Schwartz
zero statistics, with bounded second moments. On good samples use
$Z(W^2)\ge0$ and Cauchy–Schwarz. Along a sequence realizing
$c_I$ the lower limit is at least $-2\sqrt{K_4 c_I}$, with
$K_4=\mathbb E((3+a)/4-\lambda N)^4$ for $N$ normal of variance
$1/3072$ and mean zero, by (4). This proves the second assertion
of (2) and the uniform dependence on the margin in (5).

## A reduction with at most three factors

All cutoffs below are fixed while $X\to\infty$. Use
$0<\epsilon<1/64$. On $t\ge0$ let $F_\epsilon$ equal $F$ from
$1/2$ through $\sigma-\epsilon$, cutting it smoothly to zero
below $1/2-\epsilon$ and above $\sigma$. Use a fixed smooth step
from zero to one on $[0,1]$, evaluated at $(t-1/2+\epsilon)/\epsilon$
and $(\sigma-t)/\epsilon$, multiplying $F$ by both. In particular
$F_\epsilon(1/2)=4/9$. Write $H(t)=tF_\epsilon(t)$.

Use the unitary coefficients $\lambda$ and their inverse $\mu$ of
S(2). For $D_x a(n)=x_n a(n)$ put $J=\mu*D_x\lambda$ with
Dirichlet convolution $*$. This is supported on prime powers,
with $J(p)=x_p\lambda_p$ off $\Sigma$.
Choose $c=3/8$ and a smooth cutoff $h$ equal to one up to $c$
and zero above $c+\epsilon$. Define
\[
 P_2(u,v)=h(u)H(u+v),\qquad
 P_3(u,r,v)=[h(u+r)-h(u)h(r)]F_\epsilon(u+r+v).
\]
Choose a smooth $U$ zero through $1/2+\epsilon/2$ and one above
$1/2+\epsilon$, and fold the ordinary coordinate by
\[
 P_2^*(u,v)=(1-U(v))P_2(u,v)+U(1-v)P_2(u,1-v).                 \tag{6}
\]
As usual extend the tests compactly and smoothly beyond the
positive quadrant. In the reflected term the original $v$
lies strictly between zero and one.

Write $\kappa(n)$ for the squarefree kernel outside $\{2,431\}$.
A star on either sum below requires
$\kappa(N)>\exp((1/2-\epsilon)L)$, where $N$ is the product of
the displayed factors. Define
\[
 \begin{aligned}
 R_D(\epsilon)={}&
 \sum_{m,n}^{*}\frac{\chi_d(mn)}{\sqrt{mn}}\mu(m)\lambda(n)
                                     P_2^*(x_m,x_n)\\
 &+\sum_{m,l,n}^{*}\frac{\chi_d(mln)}{\sqrt{mln}}
          \mu(m)J(l)\lambda(n)P_3(x_m,x_l,x_n).
 \end{aligned}                                                    \tag{7}
\]
In the triple write $(u,r,v)=(x_m,x_l,x_n)$. Its factors satisfy $u,r\le c+\epsilon$, $u+r>c$ and
$v<c$. In the first sum
\[
 u\le c+\epsilon,\quad v\le1/2+\epsilon,\qquad
 1/2-\epsilon<u+v\le3/4 .
\]
In particular $|v-1/2|\le u+\epsilon$ whenever $u$ is small.
The first sum retains a neighborhood of $(0,1/2)$.
On either sum $N/\kappa(N)\le e^{(1/4+\epsilon)L}$.

**Theorem (Reflected triangular sum).**
Under (E), for every fixed real polynomial $q$,
\[
 \mathbb E_0[q(G_D)U_D(F_\epsilon)]
       =-2\,\mathbb E_0[q(G_D)R_D(\epsilon)]+o(1).                \tag{8}
\]
The desired upper bounds $\Delta_I\le0$ on all fixed intervals
are equivalent to requiring, for every fixed real polynomial $Q$,
\[
 \lim_{\epsilon\downarrow0}\liminf_{X\to\infty}
       \mathbb E_0[Q(G_D)^2 R_D(\epsilon)]\ \ge\ 0 .               \tag{9}
\]
More generally, replacing zero in (9) by
$-\delta_0\,\mathbb E Q(N_0)^2/2$, for $N_0$ standard normal,
is equivalent to $\Delta_I\le\delta_0$ on all intervals.
Thus a lower bound with any fixed $\delta_0<320/1719$ suffices
for positive proportions. The bound proved above gives only
$\delta_0=8/9$.

### Splitting the logarithmic derivative

Let $\nu(n)=\mu(n)h(x_n)$ and $J_h(n)=J(n)h(x_n)$.
With $\mathbf1$ the convolution unit, both $\mathbf1-\nu*\lambda$
and $J-J_h$ vanish through size $c$. Their convolution vanishes
through $2c$. Hence on the support of $F_\epsilon$,
\[
 J=\nu*D_x\lambda-\nu*\lambda*J_h
   =D_x(\nu*\lambda)+(-D_x\nu-\nu*J_h)*\lambda .
\]
Here $J_h$ alone vanishes on the band. Differentiating
$\mu*\lambda=\mathbf1$ gives $-D_x\mu=\mu*J$, so the second
summand has precisely the difference of cutoffs in $P_3$.
This proves the two- and three-factor identity with $P_2$ before
folding, **coefficient by coefficient**. The kernel restriction
can already be imposed. Every prime on the band passes it, no
square does, and powers of exponent at least three contribute
$O(e^{-\eta L})$ for some $\eta>0$. Indeed extract $N^{-1/12}$
from $N^{-1/2}$ and sum the remaining $p^{-5j/12}$ for $j\ge3$.
Primes in $\Sigma$ themselves lie below the band for large $X$.
This proves (8) before folding, using P(1) for the polynomial.

### Why the kernel restriction survives reflection

For the unrestricted sum (6) costs $O_{L^2}(1/\log X)$ by
[B(1)](HECKE_DYADIC_BALANCE.md#mellin-inversion-and-reflection)
at even sign. This is still negligible against $q(G_D)$ by P(1).
The kernel cutoff depends on both factors, so applying B(1)
directly to the restricted sum would be unjustified. We show
that the pieces **changed** in (6) have negligible weighted
mean on the discarded kernels, on both sides. Both are smooth
tests supported where
\[
                         v-u\ge1/4,\qquad u+v\le3/4 .             \tag{10}
\]
Indeed before reflection $v>1/2$ and afterwards $v-u$ is one
minus the original total size. Reflection decreases that size.

Apply [the small-kernel lemma](HECKE_DYADIC_BALANCE.md#discarding-small-kernels-for-a-separated-ordinary-factor)
with $\beta=1/4$ to both tests. It bounds exactly the two
discarded pieces, including their polynomial weights. This
proves (8). In particular no estimate on the cutoff sums
individually in $L^2$ is needed.

### Recovering the single triangle

Subtract $F_\epsilon(|t|)$ from the full transform $F(t)$.
The piece near zero, through the lower cutoff, has bandwidth
at most $1/2$ and inverse transform $O_\epsilon((1+x^2)^{-1})$
by two integrations by parts on the smooth pieces. Its weighted
prime mean tends to zero by (4) and Z(9), also with any fixed
polynomial in $G_D$ as above. The upper endpoint remainder
has width $O(\epsilon)$ and height $O(\epsilon)$. Its inverse
transform is $O(\epsilon^2/(1+\epsilon^2 x^2))$ by scaling and
the bounded variation of the rescaled first derivative. By the
unit interval estimate in Z(8) its zero sum has $L^2$ norm
$O(\epsilon\log(2/\epsilon))$, and its deterministic mean tends
to zero with $\epsilon$. Apply Z(9) first at fixed $\epsilon$.
Consequently the left side in (9) equals
\[
             -\tfrac12\limsup_X\mathbb E_0[Q(G_D)^2 U_D(F)] .    \tag{11}
\]
There is no assertion of a sharp prime cutoff at $1/2$.
A smooth test supported strictly above it would miss the first
[coefficient model](HECKE_DYADIC_LOG_MODELS.md#reflection-and-the-three-quarter-test).

Finally the bounded $L^2$ norm of $U_D(F)$ permits approximation
of interval indicators by squares of polynomials in $G_D$.
Approximate the indicator itself in Gaussian $L^4$, then square
and use Hölder. Polynomials are dense there, since an annihilator
in $L^{4/3}$ would give a signed Gaussian-weighted measure with
entire Laplace transform vanishing to all orders at zero. P(1)
and higher moments pass fixed approximation errors to the limit.
Conversely approximate $Q^2$ by nonnegative interval step functions
in Gaussian $L^2$ and use the same argument. This proves (9) and
its version with slack. No approximation to a marked event was
used in (8)–(11).

## Comparison and remaining estimate

[Radziwiłł–Soundararajan, Theorem 1 and Propositions 2–3](https://arxiv.org/pdf/2308.00169#page=3)
give a factor $1/4$ under GRH for all Dirichlet twists of the
form, averaging over even-sign fundamental discriminants coprime
to twice the level in a dyadic height interval. At height $Y=X^k$
our bandwidth corresponds to $e^{L_{\rm RS}}=Y^{3/2}$. For a
fixed prime moment the extra integer in their Proposition 2
is $Y^{o(1)}$, so the length condition holds and their error
scale is $Y^{7/8+\eta+o(1)}$ for fixed small $\eta>0$. But in
[their (24)–(25)](https://arxiv.org/pdf/2308.00169#page=11)
Poisson summation uses a smooth sum over integers in a progression
after squarefree inversion. The prescribed factorization of $P$
remains inside that sum. Even when $d=D$, the ordinary family
estimate gives no such restriction.

For the next arithmetic step it suffices to bound the signed
combination (7) from below as in (9). In particular one must
control the part unchanged by folding near $v=1/2$ as well as
the interior products. The polynomial examples show the limits
of reflection and short diagonal data, without imposing the
large-kernel character weights of (7). The full marked Gaussian
law still requires a separate argument such as
[the sparse signed estimate (11)](HECKE_DYADIC_LOGARITHMS.md#one-prime-sum-for-both-signs).
