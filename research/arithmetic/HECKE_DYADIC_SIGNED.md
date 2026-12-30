# Signed sums beyond half support for twists of the 431 curve

Let $E=[1,-1,1,-9,-8]$, $P$ the product of a uniform $k$-subset of
the primes in $[X,2X]$, $D=\delta P$ for fixed $\delta=\pm1$,
$k\to\infty$, $k=X^{o(1)}$, and $L=2k\log X$. Write $d$ for the
fundamental discriminant $D$ or $4D$, $\chi_d$ for its primitive
character, $w=W(E_D)=(-1)^b$ and $\mathbb E_b$ for conditioning on
this sign. Put $x_m=\log m/L$.

The target is [the signed one-level identity](HECKE_DYADIC_FOURIER.md#which-signed-prime-sums-are-missing).
For $F\in C_c^\infty((0,\infty))$ put
\[
 A_b(F)=-2\sum_{p\notin\Sigma}\frac{\lambda_p\log p}{L\sqrt p}
                F(x_p)\,\mathbb E_b\chi_d(p).
 \qquad
 A_b(F)\ \stackrel{?}{\longrightarrow}\ -w\int_1^\infty F(t)\,dt. \tag{1}
\]
Here $\lambda_p=a_p(E)/\sqrt p$ at good primes, and $\Sigma$ is
the fixed exceptional set of the [zero density note](HECKE_DYADIC_ZEROS.md).
Use its numbering prefixed by Z and its [December assumptions
(D) and (E)](HECKE_DYADIC_ZEROS.md#inputs-and-comparison).
The following advances leave (1) open in general.

* Under (D) we evaluate a signed sum of an inverse coefficient and
  an ordinary coefficient for $x_n-x_m>1/2$. This gives the entire
  predicted term in (1), including its change at one, in a truncated
  convolution. For a band strictly between $1/2$ and one we obtain
  exponential cancellation in $L$ even with arbitrary divisor-bounded
  weights on the shorter variable.
* Under (D) we reduce (1) on open bands above $1/2$ to products of
  two or four coefficients. All surviving products split into two
  large factors. There is also a separate test for the endpoint.
* Under (E), for odd sign, **actual prime sums** on translates of a
  fixed nonnegative bump attain a lower bound arbitrarily close to
  the predicted positive main term among boundedly many multiples
  of any sufficiently large spacing. The spacing may grow with $X$.
* Under (E) and the December strong elliptic BSD statement we
  prove (1) for bands of width at least $e^{(1/8+\epsilon)L}$ in
  the frequency variable, uniformly in their location.

These are separate direct dependencies. The elliptic preprint itself
uses the Dedekind preprint. Only the broad-band result uses BSD.

## Arithmetic and comparison

Write $\lambda(n)$ and $\mu(n)$ for the unitary coefficients of
$E$ and their Dirichlet inverse. Thus the series at $1+s$ in
classical normalization have terms $\lambda(n)n^{-1/2-s}$ and
$\mu(n)n^{-1/2-s}$. Both coefficients are bounded by the ordinary
divisor function $\tau(n)$ by the local factors and Hasse.
Twisting multiplies each by $\chi_d(n)$ including at the bad places.
As in [the sign computation](HECKE_DYADIC_FOURIER.md#transfer-between-subset-sizes),
$E$ has conductor 431, $w=W(E)(P/431)$, and the twist has conductor
$431d^2$. For $B_D(s)=L(E_D,1+s)$ write
\[
 C_D=431d^2/(2\pi)^2,\quad r_D=(\log C_D)/L=1+O(1/\log X).
 \qquad
 B_D(-s)=w C_D^s\frac{\Gamma(1+s)}{\Gamma(1-s)}B_D(s).          \tag{2}
\]
We use [Mason–Snaith, (4.32)–(4.38)](https://arxiv.org/pdf/1509.05250v2)
only for the coprime twist formula.

[Petrow, Theorem 3](https://arxiv.org/pdf/1208.4069v2)
treats a first derivative moment for newforms of odd level under
GRH, with a smooth weight over squarefree parameters of odd twist
sign. [Shen, Theorems 1.1–1.2](https://arxiv.org/pdf/2103.12284v2)
obtains estimates for smooth squarefree averages for full-level
forms. Neither average includes the present product constraint.
Here we reflect a single long series while retaining the conductor
as a multiplicative weight on the selected primes. The elementary
convolution identity below is related to the splitting of the
von Mangoldt function in [Sedunova, §2.1, p. 104](https://www.numdam.org/item/10.5802/pmb.24.pdf).
We use two copies of a truncated inverse.

## The long coefficient

Call $l$ diagonal if all valuations outside $S=\{2,431\}$ are even.
The primes of $S$ can be left unrestricted since their local characters
are determined by $P\bmod (8\cdot431)$. Use
\[
 T_b(a,\Phi)=\mathbb E_b\sum_{m,n\ge1}
       \frac{a(m)\lambda(n)\chi_d(mn)}{\sqrt{mn}}\Phi(x_m,x_n)
\]
for a fixed smooth compactly supported test on the plane. Write
$T_b^\circ$ for the same sum retaining only nondiagonal $mn$.

**Theorem (Reflection with an inverse coefficient).**
Assume (D). If the support on $u,v\ge0$ lies in $v-u>1/2$, then
\[
 T_b(\mu,\Phi)=T_b^\circ(\mu,\Phi)+o(1)
      =\frac w2\left(\Phi(0,1)+\int_0^\infty
                              \partial_v\Phi(u,1)\,du\right)+o(1). \tag{3}
\]
If also $u+v<1$ on this support, then for any fixed $K$ and
arbitrary deterministic $|a(m)|\le\tau(m)^K$, both
$T_b(a,\Phi)$ and $T_b^\circ(a,\Phi)$ are $O_{\Phi,K}(e^{-\kappa L})$
for some $\kappa>0$. The constants can depend on the separation
of the support from the boundaries. All these statements are for
the sums with their signs.

For example take $F$ supported in $(a_0,b_0)$ with
$a_0>1/2$, and a smooth cutoff $G$ equal to one on $[0,h_0]$
and zero above $h_1$, where
\[
       \max(0,b_0-1)<h_0<h_1<(a_0-1/2)/2 .                    \tag{4}
\]
Use compact smooth extensions whenever only the positive quadrant
is specified. Then
\[
 -2T_b^\circ(\mu,G(u)vF(u+v))=-w\int_1^\infty F(t)\,dt+o(1).     \tag{5}
\]
Indeed the bracket in (3) becomes
$\int_0^\infty(G-G')(u)F(1+u)\,du$ by integration by parts.
Without $G$ the left side equals $A_b(F)+o(1)$ by logarithmic
differentiation, as detailed below. Hence in this range the full
conjectural main term is already present in the short inverse
piece. Estimating the omitted part remains necessary.

### Conductor weights in the character estimate

Fix $\sigma>1/2$. For nondiagonal $l$, with $l,|y|\le e^{C L}$
for fixed $C$, we have under (D)
\[
 \left|\mathbb E_b \chi_d(l) C_D^{\sigma+iy}\right|
          \le \exp\big((\sigma-1/4+o(1))L\big).                 \tag{6}
\]
We give the uniformity argument because partial summation of an
untwisted counting estimate would lose a power of $|y|$.

For a nonprincipal Dirichlet character $\xi$ modulo $Q$, (D)
gives zero-freeness in $\Re s>1/2$ by cyclotomic factorization
and the location of the extra Euler zeros. Uniformly for
$X\le z\le 2X$ and real $T$,
\[
 \sum_{X\le q\le z,\ q\ {\rm prime}}\xi(q)q^{iT}
           \ll \sqrt X\,\log^5(2QX(2+|T|)).
\]
To see this write $\ell=1/\log X$. On
$1/2+\ell\le\Re s\le 1+\ell$ the logarithmic derivative is
$O(\ell^{-2}\log(2Q(2+|\Im s|)))$. Apply Borel–Carathéodory
to the analytic logarithm centered at $2+i\Im s$ on the disk
of radius $3/2-\ell/4$, then Cauchy's estimate inside radius
$3/2-\ell/2$. The value at the center is bounded by the Euler
series and the real part on the disk is bounded above by
$O(\log(2Q(2+|\Im s|)))$ by partial summation of the character
using the trivial bound $Q$ on partial sums.

Use truncated Perron at height $X$ for the negative logarithmic
derivative at $s-iT$ with half-integer endpoints $z'\asymp X$.
The error on the line $1+\ell$ is $O(\log^2 X)$ by summing
$\log n\,(z'/n)^{1+\ell}\min(1,(X|\log(z'/n)|)^{-1})$ near
$z'$ by distance and elsewhere by absolute convergence. Shift to
$1/2+\ell$. The vertical integral costs at most the derivative
bound times $O(\sqrt X\log X)$ and each horizontal side at most
the derivative bound times $O(1)$. Remove prime powers at cost
$O(\sqrt X\log^2 X)$ and remove the logarithmic weights by partial
summation. This proves the estimate.

Split the sign indicator and all factors depending on
$P\bmod(8\cdot431)$ into residue classes, then expand the indicators
in characters of this fixed group. On the other primes the symbol
is $(\delta/l')\prod_{q\mid P}(q/l')$, with $l'$ the part of $l$
prime to $S$. The character of $q$ multiplied by any fixed character
in the expansion is nonprincipal by ramification at a prime of odd
valuation in $l'$. The remaining conductor weight per selected
prime, after factoring out $(2X)^{2(\sigma+iy)}$, is
$(q/(2X))^{2(\sigma+iy)}$, of modulus at most one. Partial
summation for the real power only and the preceding estimate
give mean $X^{-1/2+o(1)}$ on the interval, as $L=X^{o(1)}$.
Apply [the subset bound Z(5)](HECKE_DYADIC_ZEROS.md#a-character-average-without-replacement)
to get $e^{-L/4+o(L)}$. Restoring the conductor costs
$e^{\sigma L+O(k)}$. Both sign probabilities tend to $1/2$
by fixed-modulus equidistribution, proving (6).

### Reflection and the nondiagonal dual terms

We may cut off $\Phi$ below $v=0$ so for all $u\ge0$ its support
has $v-u\ge 1/2+\epsilon$ for some $\epsilon>0$. Use the transform
\[
 \Phi_u^*(t)=\int_{\mathbb R}\Phi(u,v)e^{tv}\,dv,
 \qquad
 \widetilde\Phi(z,t)=\iint_{\mathbb R^2}\Phi(u,v)e^{zu+tv}\,du\,dv .
\]
Write $\int_{(c)}$ for the upward integral on real part $c$
including $1/(2\pi i)$. Mellin inversion in $n$, shifting and
applying (2), gives the following exact expression before averaging,
with $u=x_m$:
\[
 w\sum_m\frac{a(m)\chi_d(m)}{\sqrt m}
 \int_{(\sigma)} L\Phi_u^*(-Ls)
         C_D^s\frac{\Gamma(1+s)}{\Gamma(1-s)}
         \sum_n\frac{\lambda(n)\chi_d(n)}{n^{1/2+s}}\,ds .      \tag{7}
\]
Indeed start with $B_D(s)$ on $\Re s=\sigma$ and move to $-\sigma$.
The twist is entire with polynomial growth in fixed strips by
modularity, absolute convergence on the right, the functional
equation and Phragmén–Lindelöf (finite order as in Z(7)). This
contour step is for each fixed twist.

Take $\sigma>1/2$ sufficiently close to $1/2$. For any $A$ the
transform on this line is bounded by
\[
 |\Phi_u^*(-Ls)|\ll_A
      e^{-\sigma L(u+1/2+\epsilon)}(1+|\Im s|)^{-A}
\]
by integration by parts. The gamma quotient is
$O_\sigma((1+|\Im s|)^{2\sigma})$ by Stirling. Truncating $n$
and $|\Im s|$ at $e^{CL}$ for sufficiently large fixed $C$ costs
$O(e^{-L})$ even with absolute values, by the convergence of
both series with exponent $1/2+\sigma$ and the arbitrary decay.

On nondiagonal dual products (6) thus gives a total at most
\[
 O(e^{-L})+\exp\big((\sigma(1/2-\epsilon)-1/4+o(1))L\big).
\]
Here $e^{-\sigma Lu}=m^{-\sigma}$ pays for the shorter sum.
This is exponentially small. The diagonal must be evaluated
**after** reflection for the full sum. To obtain $T_b^\circ$,
one then subtracts the original diagonal separately.

### The two diagonal calculations

For $a(m)=\mu(m)$ define
\[
 R_D(s,t)=\sum_{mn\ {\rm diagonal}}
       \frac{\mu(m)\lambda(n)\chi_d(mn)}
            {m^{1/2+s}n^{1/2+t}}\qquad(\Re s,\Re t>0).
\]
Let $L_2$ denote the unitary symmetric square as in Z(9).
It is holomorphic and nonzero at one by
[Taylor, Theorem B(2)](https://virtualmath1.stanford.edu/~rltaylor/twugkfin.pdf#page=3)
since $E$ has multiplicative reduction at 431. Near zero,
\[
 R_D(s,t)=
   \frac{\zeta(1+2s)L_2(1+2t)}
        {\zeta(1+s+t)L_2(1+s+t)}\,U_D(s,t)
   =\frac{s+t}{2s}\,V_D(s,t).                                   \tag{8}
\]
The two regular factors are holomorphic and uniformly bounded in
a fixed small bidisk and have value one at zero. In fact for
$p\notin S$ and $p\nmid P$ the degree-two part of the local
factor of $R_D$ is
\[
 p^{-1-2s}+(\lambda_p^2-1)p^{-1-2t}
                              -\lambda_p^2p^{-1-s-t}.
\]
It agrees with the quotient in (8). All higher terms after
division are $O(p^{-2+4c})$ in a bidisk of radius $c<1/8$.
The omitted primes $q\mid P$ cost $e^{O(kX^{-1+2c})}$ and the
two unrestricted primes have regular local factors. At $s=t$
the full diagonal series equals one by inverse convolution
since the restriction depends only on the product. This also
gives the normalization at the origin.

On $\Re z=\Re t=1$, $R_D(z/L,t/L)$ is $O(L^C)$ by absolute
Euler products, uniformly in the heights. In a box
$|\Im z|+|\Im t|\le\sqrt L$, (8) bounds it by
$O(1+|t|)$ and gives the limit $(z+t)/(2z)$ for fixed arguments.
Thus inverting the original diagonal against $\widetilde\Phi(z,t)$
gives, uniformly in $D$,
\[
              \tfrac12\Phi(0,0)-\tfrac12
                        \int_0^\infty\partial_v\Phi(u,0)\,du+o(1).
\]
For the dual diagonal in (7) the integral is
\[
 w\int_{(1)}\int_{(1)}\widetilde\Phi(z,-t)
         e^{t r_D}\frac{\Gamma(1+t/L)}{\Gamma(1-t/L)}
                          R_D(z/L,t/L)\,dt\,dz .                 \tag{9}
\]
Here introduce the $m$ inversion on a line to the right of $L/2$,
then move both scaled lines to real part one by absolute convergence
of the diagonal in positive real parts. For fixed $L$ the transforms
decay rapidly in the heights throughout the shifts and the gamma
ratio has polynomial growth there. On the final lines the ratio is
$O((1+|t|)^2)$ uniformly and tends to one pointwise. In both
inversions the region outside the box is negligible by rapid decay.
Within it apply dominated convergence. In (9) the factor $1/z$
integrates the inverse in $u$ from zero to infinity, and $t$ now
differentiates in $v$ with **positive** sign because the transform
uses $-t$. This proves (3), since the original diagonal limit is
zero on this support.

### Power saving below the transition

Here suppose also $u+v\le 1-\epsilon$ on the contributing
support, reducing $\epsilon$ if necessary. For each fixed $m$
let $r$ be the squarefree kernel of its part away from $S$.
The series in the long variable on the diagonal is
\[
 \sum_{n:\ mn\ {\rm diagonal}}\frac{\lambda(n)\chi_d(n)}{n^{1/2+s}}
 =
 B_{D,S}(s)\,\frac{\chi_d(r)}{r^{1/2+s}}
 \frac{L_2^{(SP)}(1+2s)}{\zeta^{(SP)}(2+4s)}
             \prod_{p\mid r}\frac{\lambda_p}{1+p^{-1-2s}} .      \tag{10}
\]
The superscript deletes $S$ and primes of $P$, and $B_{D,S}$ keeps
only $S$. At a good prime the even generating series is
$(1+z^2)/((1-\alpha_p^2z^2)(1-\beta_p^2z^2))$ for unitary roots
$\alpha_p,\beta_p$. The odd series divided by the even one is
$\lambda_p z/(1+z^2)$, proving (10), including the zero when
$r$ meets $P$.

For clarity the extra analytic fact here is fixed-curve continuation
of $L_2$ with polynomial growth in vertical strips. The normalized
weight-two newform of level 431 has trivial character and is non-CM
since $j(E)=417^3/(-431)$ is not integral, whereas CM $j$-invariants
are algebraic integers. Apply
[Thorner, Theorem 6.1 and §3, pp. 6–7](https://arxiv.org/pdf/2002.10450v5)
with $m=2$. The cuspidal completion is entire of order one with
functional equation. Absolute convergence to the right, Stirling
on the reflected line and Phragmén–Lindelöf give the growth bound.
This step uses no symmetric-power RH.

Move the line in (7) for this diagonal to $\Re s=-h$ with
$0<h<1/8$, and do the same for the original diagonal with
$L\Phi_u^*(Ls)$ and no functional equation factor. There is no
pole by (10), since $\Re(2+4s)>1$ and the local factors are
regular. Removing primes of $P$ costs $e^{O(kX^{-1+2h})}$. Apart
from $r^{-1/2+h}$ the right side is bounded by
$O(\tau(m)^C(1+|\Im s|)^C)$ for a fixed $C$. On the original
line after shifting, $r^h e^{-hLv}\le e^{-hL/2}$ since $r\le m$.
On the reflected line,
\[
       r^h C_D^{-h} e^{hLv}\le e^{-h\epsilon L+O(k)}.
\]
These estimates persist for the transforms with rapid decay in
the height by integration by parts. The remaining sum of
$\tau(m)^{C+K}/\sqrt{mr}$ up to $m\le e^{O(L)}$ is polynomial
in $L$. Indeed write $m=m_S r j^2$ with $m_S$ supported on $S$,
use submultiplicativity and $\tau(j^2)\le\tau(j)^2$, then bound
the harmonic sums of fixed divisor powers by Euler products.
This proves the exponential assertion of the theorem.

## A reduction to two and four factors

For an interval $(a_0,b_0)$ above $1/2$ choose parameters
\[
 b_0/2=c,\qquad
 0<h_0<h_1<\min\{(a_0-1/2)/2,\ a_0-c\}.
\]
Take $G$ smooth, equal to one on $[0,h_0]$ and zero for $u\ge h_1$.
Require additionally either $b_0-1<h_0$ or $h_1<a_0-1$. These
choices are possible locally around every frequency above $1/2$,
including one. For $r=2,4$ put
\[
 M(n)=\mu(n)1_{x_n\le c},\qquad
 W_r=1-\sum_{i=1}^r G(x_N-x_{n_i}),\qquad N=\prod_{i=1}^r n_i .
\]
In each of the following sums retain only nondiagonal $N$.
Set
\[
 \begin{split}
 Q_2(F)&=\sum_{n_1,n_2}
 \frac{\mathbb E_b\chi_d(N)}{\sqrt N}F(x_N)W_2\,
                  M(n_1)\lambda(n_2)x_{n_2},\\
 Q_4(F)&=\sum_{n_1,\ldots,n_4}
 \frac{\mathbb E_b\chi_d(N)}{\sqrt N}F(x_N)W_4\,
                M(n_1)M(n_2)\lambda(n_3)\lambda(n_4)x_{n_4}.
 \end{split}
\]

**Theorem (Balanced products).**
Under (D), for $F\in C_c^\infty((a_0,b_0))$,
\[
                 A_b(F)=-2\{2Q_2(F)-Q_4(F)\}+o(1).             \tag{11}
\]
If $b_0<1$ the error is $O(e^{-\kappa L})$ for some $\kappa>0$.
In every contributing tuple the largest factor is at least
$e^{a_0 L/4}$, and the product of all others is at least
$e^{h_0 L}$. Thus no prime argument $N$ remains. In particular
on bands inside $(1/2,1)$ the missing estimate is exactly
$2Q_2(F)-Q_4(F)=o(1)$.

**Proof.** Write $T(n)=x_n\lambda(n)$, use Dirichlet convolution
$*$ with unit $\mathbf 1_{n=1}$, and put $J=\mu*T$. Its coefficients
are supported on prime powers, and at good primes
$J(p^r)=(\log p/L)(\alpha_p^r+\beta_p^r)$. This is logarithmic
differentiation of the local factor. In the nondiagonal sum with
coefficient $J$ and weight $F$, only primes and their odd powers
outside $S$ occur. Primes in any additional fixed exceptional set
eventually lie below the band. Powers $r\ge3$ have exponentially
small total weight, by extracting $N^{-1/12}\le e^{-a_0 L/12}$
from $N^{-1/2}$ and summing the rest absolutely. Hence this sum
is $-A_b(F)/2$ up to an exponential error.

For $x_N\le b_0$ the exact identity
\[
                 J=2M*T-M*M*\lambda*T
\]
holds. The difference is $(\mathbf 1_{n=1}-M*\lambda)^{*2}*J$,
which vanishes since both copies inside the square are supported
strictly above $e^{cL}$. This gives the two displayed sums with
$W_r$ replaced by one.

At most one cutoff in $1-W_r$ can be nonzero since $2h_1<a_0$.
Its distinguished factor has logarithmic size $>a_0-h_1>c$,
so is a $\lambda$ or $T$ factor. The complementary product $m$
has $x_m<h_1<c$, so all its truncated inverses are exact. When
$T$ is distinguished the combined coefficient of the complement
is $2\mu-\mu*\mu*\lambda=\mu$. When the undifferentiated
$\lambda$ is distinguished it is $-\mu*\mu*T$, equal at $m$ to
$x_m\mu(m)$ by applying the derivation $a(n)\mapsto x_n a(n)$
to $\mu*\lambda=\mathbf 1_{n=1}$. The diagonal restriction depends
only on $N$, so these collapses are exact with that restriction.

Writing $H(t)=tF(t)$, the part removed is therefore
$T_b^\circ(\mu,G(u)H(u+v))$. Its test has $v-u>a_0-2h_1>1/2$.
The bracket in (3) is
\[
           G(0)H(1)+\int_0^\infty G(u)H'(1+u)\,du
                 =-\int_0^\infty G'(u)H(1+u)\,du=0
\]
by the extra condition on the cutoffs. This proves (11) and the
stronger error below one follows from the same theorem. If the
complement of the largest factor has $x_m\le h_0$, the weight
vanishes, proving the size assertions.

### The possible edge term

For the one-level law, (11) on all patches leaves one scalar
test at $1/2$ in addition to the estimates on the balanced products.
More precisely under (D) and (E), assume the right side of (11)
has the limit in (1) for all patches. Then (1) for a single fixed
smooth bump meeting $1/2$ and taking value one there suffices for
the entire one-level law, separately for each sign.

Indeed form the discrepancies of the expected zero counting
measures on the whole line with both signs of each pair and all
central copies retained, against the orthogonal model of
[the real-shift criterion](HECKE_DYADIC_FOURIER.md#an-exact-test-at-real-shifts).
By Z(8) and its proof these have subsequential tempered limits
using weak convergence after weighting by $(1+x^2)^{-1}$.
Each limit has uniformly bounded total variation on unit intervals.
For this last assertion take the limit first for each fixed translate
of a nonnegative band-limited Schwartz majorant of a unit interval,
adding its reflection and using Z(3) with bandwidth below $1/2$.
The model has a bounded density plus a fixed central atom,
so the resulting bound is independent of the translate.

By Z(9), (1) and the patch assumption, a limiting discrepancy
has Fourier support contained in $\{-1/2,1/2\}$, using Z(3) in
the interior and a partition of unity elsewhere. A distribution
with this finite support is a sum of delta derivatives. Indeed
it has finite order on a compact neighborhood, and subtracting the
Taylor jets to that order and cutting off in shrinking neighborhoods
shows that only these jets matter. Its inverse is a sum of two
polynomials times $e^{\pm\pi i x}$. The unit interval bound rules
out positive degree, since the nonzero leading trigonometric
polynomial has positive integral of its absolute value on every
period. Evenness then leaves just a common scalar. The proposed
bump kills this scalar, so every limit vanishes. As in Z(3),
subtract the forced zero and divide by two to recover the pair law.
The bump condition is an open requirement. A smooth test supported
on the closed half interval necessarily vanishes at its endpoint.

## A signed lower bound at unbounded frequencies

Here no inverse coefficients occur. Fix $0<\ell<1/2$ and real
nonnegative $h\in C_c^\infty((0,\ell))$ not identically zero.
Write $\widetilde h(v)=h(-v)$,
$\phi=h*\widetilde h$ for ordinary convolution,
$J_0=(\int h)^2=\int\phi$ and $U_0=\int h^2=\phi(0)$.
For $t\ge 1+\ell$ set
\[
                   S_X(t)=A_1\big(\phi(\,\cdot-t)\big).
\]
The predicted limit for each fixed $t$ is $J_0$.

**Theorem (Odd sign on separated frequencies).**
Assume (E). For every fixed $n\ge2$ and arbitrary real centers
$t_1,\ldots,t_n$ with pairwise distances at least $1+\ell$,
\[
 \frac1{\binom n2}\sum_{i<j} S_X(|t_i-t_j|)
       \ \ge\ J_0-\frac{2U_0-J_0}{n-1}+o(1),                   \tag{12}
\]
uniformly with no upper bound on the centers. In particular for
each $0<\eta<1$ there is a fixed $n$ such that, for large $X$ and
**every** $d_0\ge1+\ell$, at least one of the first $n-1$ positive
multiples of $d_0$ has $S_X(t)\ge(1-\eta)J_0$. With $h$ chosen so
$U_0/J_0<5/2$ the first four multiples already force a strictly
positive lower bound independent of $X,d_0$. For $2/5<\ell<1/2$ such $h$ exist by
smooth approximation of an interval of length between $2/5$ and
$1/2$.

In fact the good multiples have positive lower density uniformly.
With the choice of $n$ for $\eta$ above, for any integer $M\ge n$
at least
\[
                 \frac12\left(\frac{M}{n-1}-1\right)
\]
distinct integers $r$ in $1\le r<M$ satisfy
$S_X(rd_0)\ge(1-\eta)J_0$.

**Proof.** Let $g$ have transform $\sum_i h(\,\cdot-t_i)$ and use
$f=|g|^2$. It is even since the transform of $g$ is real. We have
\[
 \widehat f(u)=n\phi(u)+\sum_{i<j}
    \{\phi(u-|t_i-t_j|)+\phi(u+|t_i-t_j|)\},
 \quad f(0)=n^2J_0,\quad\widehat f(0)=nU_0.
\]
We justify Z(9) uniformly for this moving test. In Z(7) the error
is $O_{h,n}(1/L)$ since $|g|\le n|\mathcal F^{-1}h|$ and the
transforms are uniformly bounded. The conductor contribution is
$nU_0+o(1)$. The square contribution is $n^2J_0/2+o(1)$.
For the fixed term $n\phi$ use Z(9). For the others,
[Taylor, Theorem B(3)](https://virtualmath1.stanford.edu/~rltaylor/twugkfin.pdf#page=3)
and the prime number theorem give
$\sum_{p\le y,p\notin\Sigma}\lambda_p^2\log p=y+o(y)$, since the
mean of $4x^2$ for the semicircle measure there is one. The same
asymptotic holds with $\lambda_p^2$ replaced by one.
Against $y^{-1}\phi(2\log y/L-t)/L$ the error after partial
summation is $o(1)$ uniformly for $t\ge1+\ell$. Indeed the
support starts above $e^{L/2}$ and the integral of $y$ times
the absolute derivative is bounded independently of $t,L$ by
a change of variables. Primes of $P$ are below this support.
This gives the claimed contribution since each translated pair
adds $J_0$ to the square term.

The fixed low-frequency prime term tends to zero by Z(3), Z(9)
and the [431 specialization](HECKE_DYADIC_FOURIER.md). All
remaining prime terms are exactly the sum on the left of (12)
before division. For every odd twist, (E), the forced central
zero and nonnegativity give $Z_L(f)\ge n^2J_0$. Consequently that
sum is at least $n^2J_0/2-nU_0+o(1)$, proving (12).

Choose $n$ making the subtracted fraction strictly less than
$\eta J_0$ and use the uniform error. Taking equally spaced centers
gives the first assertion. For the density bound join two of
$0,\ldots,M-1$ when their distance times $d_0$ is good. No
independent set has $n$ vertices by (12). If $R$ distances are
good, every degree is at most $2R$. Greedily choosing a vertex
and removing it and all its neighbors produces an independent set
of size at least $M/(2R+1)$, as required.

## A signed asymptotic on much wider bands

The next result uses a separate external input, [OpenAI, strong
elliptic BSD, 25 December 2026, Theorem 1.1 and (1.1), p. 1](sources/openai-strong-elliptic-bsd-2026-12-25.pdf).
Use the full real minimal period and the regulator for the
divisor $2[0]$ as there. [Marshall, Theorem 1](https://arxiv.org/pdf/1109.0224v3)
gives the first-zero exponent $-1/4$ relative to $\log|d|$
under RH for rank zero and for rank one with additional conditions
on the odd family. The leading-term input here permits all ranks
and both signs. The point of this application is the resulting
uniformity in the location of a frequency band.

**Theorem (Broad signed averages).**
Assume (E) and the strong BSD input just stated. For any fixed
$\epsilon>0$ and $F\in C_c^\infty((0,\infty))$, put
\[
 F_{V,T}(u)=T^{-1}F((u-V)/T),\qquad V\ge0,\quad
                       T\ge\exp((1/8+\epsilon)L).
\]
Write $A_D$ for (1) with the individual character replacing its
expectation and $r$ for the analytic rank of that twist. Then
\[
 A_D(F_{V,T})=(2r-1)\int F+o(1)                                 \tag{13}
\]
uniformly over the twists, widths and translations. Consequently,
for either sign and every fixed $1\le p<\infty$,
\[
 \left\|\sup_{V,T}\left|A_D(F_{V,T})+w\int F\right|
                                  \right\|_{L^p(\Pr_b)}\to0.     \tag{14}
\]
Thus (1) holds uniformly for these moving tests. Their supports
escape to infinity and their widths grow, so this gives no
convergence for a fixed exterior bump.

### Repulsion in arbitrary rank

Set $R=\log |D|=L/2+O(k)$. We first establish the uniform bounds
\[
 B_D^*(0):=\lim_{s\to0} s^{-r}B_D(s)\gg_E e^{-R/2},
 \qquad
 \sum_{0<\gamma<1/L}\log(1/(L\gamma))\le L/8+o(L).
\]

Here $\gamma$ ranges over positive ordinates of the noncentral
zeros with multiplicity. For the leading coefficient, start with
an integral short model $y^2=x^3+Ax+B$ for $E$. The integral short
twist with coefficients $D^2 A,D^3 B$ has real period a fixed
positive constant for each $\delta$ times $|D|^{-1/2}$ by scaling.
Passage to a minimal integral model multiplies that period by
a positive integer, by the change of invariant differential and
the minimal discriminant valuations. Torsion is uniformly bounded,
for instance by mapping to points of degree at most two on $E$
of canonical height zero and using Northcott finiteness.

For a nontorsion rational point write its coordinates on
$D y^2=x^3+Ax+B$ with $x=a/c$ in lowest terms. Then
\[
                        D\mid c(a^3+Aac^2+Bc^3).
\]
Indeed the nonzero integer on the right is $D(c^2 y)^2$ and
$D$ is squarefree. Hence $\log\max(|a|,|c|)\ge R/4-O_E(1)$.
The height for $2[0]$ equals this logarithmic height up to
$O_E(1)$ by the isomorphism to the fixed curve over
$\mathbb Q(\sqrt D)$, preserving this $x$ coordinate. Explicitly
the fixed degree-four duplication map on the $x$-line gives a
bounded error in $h(x(2Q))-4h(x(Q))$ by the height estimate for
a morphism of the projective line, and the geometric series of
errors converges.

The rank is $O_E(L/\log L)$ by the deterministic positivity bound
in [the proof of Z(1)](HECKE_DYADIC_ZEROS.md#a-bound-for-growing-orders)
and the rank equality in strong BSD. Thus for $r>0$ the regulator
is at least $(c_E R/r)^r\ge1$ for large $X$. In fact the height
lattice has minimum length at least $\sqrt{c_E R}$. Its covolume
is at least the volume of the ball of half that radius by packing,
and that ball contains a cube of side $\sqrt{c_E R/r}$.
Square the covolume to obtain the determinant. The rank-zero
regulator is one. All other numerator factors in the leading-term
formula apart from the period are at least one, proving the first
bound.

For each fixed $a>0$, $\log B_D(a)=o_a(L)$ uniformly. To justify
this, take the branch of $L^{-1}\log B_D(s)$ in $\Re s>0$ fixed
by the Euler product, using (E). These holomorphic functions have
locally bounded real parts from above by absolute convergence on
$\Re s=1$, (2) on $\Re s=-1$ and the strip principle. In detail
one can divide $B_D(s)$ by $(3+s)^4$ in that strip, obtaining
$O(C_D)$ on the sides by Stirling and hence throughout by finite
order. The normalized logarithms tend to zero in $\Re s>1/2$.
Borel–Carathéodory on overlapping disks gives local boundedness,
so every subsequential holomorphic limit is zero by uniqueness.
This proves the claim without any conductor-uniform error assumed
in an external RH statement.

The paired Hadamard product as in [the real-shift proof](HECKE_DYADIC_FOURIER.md#an-exact-test-at-real-shifts)
now gives, for fixed $0<a<1$,
\[
 \sum_{\gamma>0}\log(1+a^2/\gamma^2)
 =\log\frac{C_D^{a/2}\Gamma(1+a)B_D(a)}{a^r B_D^*(0)}
 \le (1/4+a/2+o_a(1))L .
\]
Each ordinate $0<\gamma<1/L$ contributes at least
$2\log(1/(L\gamma))$ eventually. Let $a$ decrease to zero after
the family limsup. This proves the second bound, in particular
$L\gamma\ge\exp(-(1/8+o(1))L)$ for every positive ordinate.

### From repulsion to the prime sum

Use Z(7) with $H=TL$ and even transform
$F(u-V/T)+F(-u-V/T)$, extending $F$ by zero. The test in the
ordinate variable has rapid decay with bounds independent of
$V/T$ by modulation and takes value $2\int F$ at zero. The
conductor term is zero and the error is $O_F(1/H)$. The same
partial summation as in (12), now at scale $H$ and with the
lower support endpoint bounded away from zero, gives square
contribution $\int F+o(1)$ uniformly in $V,T$. The prime term
is exactly $A_D(F_{V,T})$.

All noncentral zeros satisfy $H|\gamma|\ge e^{\epsilon L/2}$
eventually. Also $\sum_\gamma(1+|\gamma|)^{-2}=O_E(L)$
deterministically. This follows by the translated nonnegative
majorant argument of Z(8) at scale $H=1$, where the prime sums
are bounded absolutely and the count per unit interval about $v$
is $O_E(L+\log(2+|v|))$. Rapid decay therefore makes the total
noncentral contribution $o(1)$ uniformly. The central contribution
is $2r\int F$, proving (13).

By the [unconditional Selmer tower](HECKE_DYADIC_GOLDFELD.md#the-rank-interpretation)
the eventual corank is zero or one outside an event of probability
$o(1)$, and the first dimension has bounded moments of every
fixed order. Strong BSD gives finite Sha and rank equality, so
the corank is $r$ by Kummer. Its parity is $b$ and it is bounded
by the first dimension. Since both signs have limiting probability
$1/2$, Hölder gives $\|r-b\|_{L^p(\Pr_b)}\to0$. Apply (13) and
$2b-1=-w$ to conclude (14).

## Scope of the progress

The signed asymptotic (3) and the forbidden large factor in (11)
go beyond the range of termwise absolute bounds. The unresolved
sums in (11) have no single variable to which the same reflection
estimate applies throughout. Equation (12) proves a lower bound
for genuine prime sums in arbitrarily high bands. It does not
specify which distances work or give matching upper bounds.
In particular it does not prove (1) on an open interval beyond
half support. Independent review should check the uniform
conductor weights in (6), the reflected and original diagonals
in (8)–(10), the marked factors in (11), uniformity in (12), and the
height normalization and width threshold in (13)–(14).
