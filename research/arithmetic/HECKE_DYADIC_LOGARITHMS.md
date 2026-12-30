# Central logarithms and a bounded ratio in one prime interval

Fix $E=[1,-1,1,-9,-8]$, $\delta=\pm1$ and let $D=\delta P$ for
the product $P$ of a uniform $k$-subset of the primes in $[X,2X]$,
with $k\to\infty$ and $k=X^{o(1)}$. Write
\[
 L=2k\log X,\quad V=\log L,\quad s=\sqrt V,\quad
 w=W(E_D)=(-1)^b,\quad B_D(u)=L(E_D,1+u).
\]
Use the completed function $\Lambda_D$ in classical normalization.
Expectations with subscript $b$ condition on the root sign.
Both signs have probability tending to $1/2$.
Throughout the arithmetic results in this note assume
[elliptic RH (E)](HECKE_DYADIC_ZEROS.md#inputs-and-comparison)
for the twists. We use the [large sieve route](HECKE_DYADIC_ZEROS.md#a-large-sieve-alternative-for-growing-subsets)
and the [fixed symmetric square at 431](HECKE_DYADIC_FOURIER.md).
No separate Dedekind ERH, BSD or rank converse is needed.

For $t>0$ put
\[
 Q_D(t)=2^b\frac{\Lambda_D(1+t/L)}{\Lambda_D(1+2t/L)},\qquad
 R_D(t)=t^{-b}\frac{\Lambda_D(1+t/L)}{\Lambda_D(1+1/L)}.
\]
Our central variable and its regularization are
\[
 Z_D=\frac{\log|B_D^{(b)}(0)|-(b-1/2)V}{s},\qquad
 Z_D(t)=\frac{\log B_D(t/L)-b\log t+V/2}{s}.
\]
Thus $Z_D$ uses the value for even sign and the first derivative for
odd sign, with $\log 0=-\infty$. The two observations concern
different twists. Positivity to the right follows from (E) and
the Euler product far to the right.

The joint law below concerns the **whole dimension path**
$\mathbf d=(\dim_{\mathbb F_2}2^{j-1}\operatorname{Sel}_{2^j}(E_D))_{j\ge1}$
and the residue and residual type profile $\mathcal P$ of the
[tower theorem](HECKE_DYADIC_GOLDFELD.md). We allow $A$ to be any event on
these data, or on all the [marked data of P(1)](HECKE_DYADIC_PRIME_LOG.md#statements)
including the active primes, total auxiliary label, marked Selmer
spaces and alternating lifting forms. It may vary with $X$. For a variable $Z$ the
joint Gaussian assertion at sign $b$ means, for every fixed
interval $I$,
\[
 \Pr_b(Z\in I,A)=\Pr_b(A)\Phi(I)+o(1)                             \tag{1}
\]
uniformly in $A$, where $\Phi$ is standard normal measure.
The path law starts at $2\pi_r$ on $r\equiv b\bmod2$ and has
transition $T$ of the tower theorem. In particular (1) passes to
each full path of positive limiting mass.

**Theorem (Ratio criterion and Gaussian transfer).**
At either sign, (1) holds for $Z_D(t)$ whenever $0<t\le1$ and
$\log(1/t)=o(s)$. For $Z_D$ the upper bound in (1) holds on
every upper ray. For odd sign the same shifted Gaussian law holds
for $(\log|B_D'(t/L)|-V/2)/s$ when also $t\to0$.
The following are equivalent on each sign.

1. For every fixed $\epsilon>0$,
   $\mathbb E_b Q_D(e^{-\epsilon s})\to1$.
2. With the $b$ forced copies removed, the probability of any
   remaining zero with $L|\gamma|\le e^{-\epsilon s}$ tends to
   zero for each fixed $\epsilon>0$.
3. At the single shift $t=e^{-s}$,
   $\mathbb E_b R_D(t)^{1/s}\to1$.
4. $Z_D(e^{-s})$ converges in law to a standard normal.
5. $Z_D$ converges in law to a standard normal.
6. The central joint law (1) holds for $Z_D$.

In 2, extra central pairs count. With the additional low-corank
converse in the [Goldfeld corollary](HECKE_DYADIC_GOLDFELD.md)
one can equivalently test only **noncentral** zeros. A single
sign-mixed version of any of 1–5, keeping the individual $b$
in the definitions, suffices for both signs. In particular it
suffices to prove just the lower bound
\[
 \liminf_X\frac{\mathbb E\log B_D(e^{-s}/L)+V/2}{s}\ge-1/2.
\]
The reverse upper bound already follows from (5). The next sections
give [explicit lower bounds](#bounds-at-half-support) and a
[single signed prime estimate](#one-prime-sum-for-both-signs)
equivalent to the missing limit. **The limit itself is open.**

## The loss in a ratio

Take $x_j$ as in [Z(3)](HECKE_DYADIC_ZEROS.md#conclusions),
one nonnegative representative per remaining pair including
multiplicities. Put $y_j=2\pi x_j=L|\gamma_j|$. By the
[paired product](HECKE_DYADIC_FOURIER.md#an-exact-test-at-real-shifts)
and [Z(8)](HECKE_DYADIC_ZEROS.md#uniform-control-of-zero-sums),
\[
 \begin{split}
 R_D(t)&=\prod_j\frac{t^2+y_j^2}{1+y_j^2},\qquad
 Q_D(t)=\prod_j\left(1-\frac{3t^2}{4t^2+y_j^2}\right),\\
 U_D&=\sum_j(1+y_j^2)^{-1},\qquad
             \|U_D\|_{L^p(\Pr_b)}\ll_p1\quad(1\le p<\infty).
 \end{split}                                                     \tag{2}
\]
An extra central pair contributes $1/4$ to $Q_D$. One $y_j\le t$
forces $Q_D\le2/5$. With $N_D(r)=\#\{j:y_j\le r\}$, for
$0<t\le r\le1$ this gives
\[
 \frac35\Pr_b(N_D(t)>0)\ \le\ 1-\mathbb E_b Q_D(t)
     \ \le\ \Pr_b(N_D(r)>0)+6(t/r)^2\mathbb E_b U_D .             \tag{3}
\]
For the upper bound use the sum of the factor losses outside $r$.
Taking $r=\sqrt t$ proves 1 $\Leftrightarrow$ 2. At a single $t$
one should allow for zeros just outside the tested window.

In particular the unrestricted one-level density would suffice.
Majorize the indicator of $[0,\eta]$ in $x_j$ by a fixed even
nonnegative smooth function supported on $[-2\eta,2\eta]$, bounded
by one and equal to one on $[-\eta,\eta]$. Its limiting pair mean
is $O(\eta)$ since $K_b(x,x)\le2$. First take $X\to\infty$ in (3)
with $r=2\pi\eta$, then $\eta\downarrow0$. This route needs no
higher correlation functions.

Here is a version measuring the loss on the scale of the central
limit theorem. Write
\[
 M_D(c)=\sum_{y_j\le1}\min\{c,s^{-1}\log(1/y_j)\},\quad c\ge0,
 \qquad M_D(\infty)=\lim_{c\to\infty}M_D(c)
\]
with $\log(1/0)=+\infty$. Uniformly for $c\ge0$,
\[
             -s^{-1}\log R_D(e^{-cs})=2 M_D(c)+O(U_D/s).          \tag{4}
\]
Indeed for $y_j\le1$ replace $e^{-2cs}+y_j^2$ by the larger term,
losing at most $\log 2$ in either logarithm. For $y_j>1$ sum
$O(y_j^{-2})$. The formula extends to infinity when both sides
are finite and both diverge together otherwise.

By tightness of $N_D(1)\le2U_D$, condition 2 is equivalent to
$M_D(\infty)\to0$ in probability. First bound the number of terms,
then choose $\epsilon$ small. The same applies to $M_D(1)$, which
is uniformly integrable. Thus 2 and 3 are equivalent, and also
equivalent to $\mathbb E_b M_D(1)\to0$. This uses the bounded
truncation of each loss. No integrability at the centre is assumed.

## Approximating the logarithm

Use the [prime sum and joint estimates](HECKE_DYADIC_PRIME_LOG.md),
denoting their equations by P(1)–P(8). In particular
\[
 G_D=V^{-1/2}\sum_{\substack{(\log X)^{16}<p\le \exp(L/V^2)\\
                          p\notin\Sigma}}\lambda_p\chi_D(p)/\sqrt p
\]
satisfies (1) unconditionally. We prove under (E)
\[
 \begin{split}
 Z_D(e^{-cs})&=G_D-2M_D(c)+O_{L^2(\Pr_b)}(\sqrt{\log V}/s),\\
 Z_D&=G_D-2M_D(\infty)+O_{L^2(\Pr_b)}(\sqrt{\log V}/s).            \tag{5}
 \end{split}
\]
The error bound holds for the supremum over finite $c\ge0$.
In the second line both variables may be $-\infty$ on excess
rank, where the error can be taken to be zero.

For detail we adapt [the spacing argument at 5603](HECKE_TWIST_LOGARITHMS.md#the-remaining-analytic-question).
Use $v=100/L$, $x=\exp(L/10)$, $A_D(u)=-B_D'(u)/B_D(u)$ and
$F_D(u)=\Lambda_D'(1+u)/\Lambda_D(1+u)=\sum_\gamma u/(u^2+\gamma^2)$
including all central copies. Equation (2) gives
$F_D(v)\ll L(1+U_D)$ and hence $|A_D(v)|\ll L(1+U_D)$ by the
gamma and conductor terms, since $\log N(E_D)=L+O(k)$.
Write $c_D(n)$ for the coefficients of $A_D(u)$ in the powers
$n^{-1/2-u}$. Smoothing with the double pole gives, for $u\ge v$,
\[
 \sum_{n\le x}\frac{c_D(n)}{n^{1/2+u}}\frac{\log(x/n)}{\log x}
 =A_D(u)+\frac{A_D'(u)}{\log x}
  -\frac1{\log x}\sum_\gamma\frac{x^{-u+i\gamma}}{(u-i\gamma)^2}
  +O(x^{-1-u}/\log x).
\]
This is the contour identity in the proof of (8) there after
translating the centre by $1/2$. Integrate $A_D(u+z)x^z/(z^2\log x)$
from a line of absolute convergence and move left. The gamma
factor $\Gamma(1+u)$ gives trivial zeros at $u=-1,-2,\ldots$.
The horizontal limits need no conductor uniformity. Indeed the
real part of the paired logarithmic derivative at real part two
and Stirling bound the number of zeros in a unit height interval
by $O_D(\log(2+|T|))$. Choose heights separated by
$\gg_D1/\log(2+|T|)$ from the zeros. Summing nearby poles and
pairing distant ones gives $O_D(\log^2(2+|T|))$ on fixed strips.
On left lines halfway between trivial zeros use the functional
equation and Stirling.

Integrate in $u$ from $v$ to infinity. The derivative term costs
$|A_D(v)|/\log x$. The absolute zero error is at most
$x^{-v} F_D(v)/(v\log^2 x)$. Both are $O(1+U_D)$.
The integral of $A_D$ is $\log B_D(v)$. The prime term on the
left equals $sG_D+O_{L^2}(\sqrt{\log V})$ by P(2).
The squares contribute
\[
 \frac12\sum_{\substack{p\le\sqrt x\\p\notin\Sigma}}
   \frac{\lambda_p^2-2}{p}\chi_D(p)^2p^{-2v}
                  \left(1-\frac{2\log p}{\log x}\right)
                 =-V/2+O(1)
\]
by P(4) and the prime harmonic sum. Removing the smooth weight
costs $O(L^{-1}\sum_{p\le\sqrt x}(\log p)/p)=O(1)$, and missing
primes of $P$ cost $O(k/X)$. Higher powers and fixed primes are
bounded absolutely. Consequently
$\log B_D(v)=sG_D-V/2+O_{L^2}(\sqrt{\log V})$.

For $0<t\le100$, the logarithm of the completion factor relative
to its value at the centre is bounded uniformly. Also
$\log R_D(100)=O(U_D)$ by (2). Thus $Z_D(1)=G_D+
O_{L^2}(\sqrt{\log V}/s)$ and (4) proves (5), taking $t\downarrow0$
for the central assertion. The leading factorial is one for
both $b=0,1$.

For $\log(1/t)=o(s)$ the deduction in (5) tends to zero in
probability. At odd sign,
\[
 \frac{t}{L}\frac{B_D'(t/L)}{B_D(t/L)}
       =1+2\sum_j\frac{t^2}{t^2+y_j^2}+O(t).
\]
For $t\to0$ the right side is bounded below by $1/2$ and above
by $O(1+U_D)$, yielding the asserted derivative law.

Since $M_D\ge0$, (5) gives the upper-ray bound. If either marginal
in 4 or 5 converges to the same standard normal as $G_D$, every
subsequential joint limit of that marginal and $G_D$ is ordered
and has equal marginals. Integrate a bounded strictly increasing
function to see that the limit is diagonal. This forces the
corresponding deduction to vanish in probability. Conversely a
vanishing deduction transfers (1) by enclosing the interval
boundaries in arbitrarily short neighborhoods. The argument
also works before conditioning on sign. Convergence in probability
then passes to each sign of positive limiting mass. Finally,
by (5), P(1) and $\mathbb E b\to1/2$,
\[
  \frac{\mathbb E\log B_D(e^{-s}/L)+V/2}{s}
       =-1/2-2\mathbb E M_D(1)+o(1).
\]
This proves the claimed sufficiency of the lower bound and completes
the theorem.

## Bounds at half support

**Proposition (Ratio means and central boxes).**
With only (E) as above, for any $a=o(1)$ positive and fixed interval
$I$, including the whole line,
\[
 \liminf_X\mathbb E_b[Q_D(a)1_{\{G_D\in I\}}]
 \ \ge\ \Phi(I)\begin{cases}13/64& b=0,\\7/16& b=1.\end{cases}    \tag{6}
\]
On odd twists,
\[
 \begin{split}
 \liminf_X\Pr_1(Z_D\in I)&\ge\tfrac14\Phi(I),\\
 \Pr_1(Z_D\in I,A)&\ge
          \big(\Pr_1(A)-\tfrac34\big)_+\Phi(I)-o(1).              \tag{7}
 \end{split}
\]
In particular for the entire path $(1,1,\ldots)$ of odd-conditional
mass $p=2\pi_1$, the lower factor **conditional on that path** is
$1-3/(4p)>0$. Indeed consecutive $\pi_r$ have ratio
$2/(2^{r+1}-1)$, so $\pi_3/\pi_1=4/21$ and subsequent odd-state
ratios are at most $4/(15\cdot31)$. The resulting geometric majorant
gives $p>3/4$.

**Proof.** For any $r=o(1)$ positive,
\[
 \limsup_X\mathbb E_b[N_D(r)1_{\{G_D\in I\}}]
             \le (1+w/4)\Phi(I).                                 \tag{8}
\]
Take an even nonnegative Schwartz test $f$, $f(0)=1$, of bandwidth
strictly below $1/2$. Apply P(3) with the interval and subtract
the $b$ forced copies. The remaining zero sum dominates
$2(1-o(1))N_D(r)$ by continuity. We may take $\widehat f(0)$
arbitrarily close to two by squaring the inverse transform of
an even smooth approximation from inside to $1_{[-1/4,1/4]}$
and normalizing at zero. This gives
$(2+1/2-b)/2=1+w/4$.

With $r=\sqrt a$, (2) gives $Q_D(a)\ge 4^{-N_D(r)}-6a U_D$.
On nonnegative integers use the affine minorant of $4^{-n}$
through $n=1,2$ for $b=0$, or through $n=0,1$ for $b=1$.
Their slopes are negative, so (8) and P(1) give (6) by
interpolation at $5/4$ and $3/4$, respectively.

For (7) take $r=e^{-\sqrt s}$. On $N_D(r)=0$ we have
$M_D(\infty)\le N_D(1)/\sqrt s$. Thus by (5) on this event
$|Z_D-G_D|$ exceeds any fixed positive tolerance with probability
$o(1)$. Apply P(1) on an interval slightly inside $I$ and remove
the bad event by (8) **without** $A$. Let the tolerance decrease
to zero. This proves both inequalities. The proof gives the
first line also on every feasible odd profile by the uniform
versions of P(2)–P(3), the prime moments and Z(8). $\square$

The [lattice construction](HECKE_DYADIC_LOG_MODELS.md) realizes
both constants in (6) and the $3/4$ bad probability in (7),
while matching Z(3) at **every** fixed level through the known
total support and having exactly $b$ central copies. In even
sign it has a small pair on every sample. Taking an independent
Gaussian proxy preserves the restricted mixed moments. These
examples bound what follows from those statistics alone.

### Comparison

[Radziwiłł–Soundararajan, Theorem 1](https://arxiv.org/pdf/2308.00169#page=3)
give a lower factor $1/4$ for even central-value intervals of
elliptic twists. [Wong, Theorem 1.1 and Corollary 1.2](https://arxiv.org/pdf/2403.18382#page=2)
use the derivative box coefficient $1-M/4$ for $M=1,2,3$ distinct
newforms on their common odd-sign family, in particular $3/4$
for one elliptic curve. In Wong v2, (1.1) prints the prefactor
$1/(2\pi)$ inside $\Psi_M$ in every dimension, which is normalized
only for $M=2$. We quote $C_M$ separately and use our own
normalized $\Phi$ in (7). Both papers assume GRH for all Dirichlet twists
of the forms and use fundamental discriminants prime to twice the
level in a dyadic height interval. The present product constraint
has density zero in height order, and $D$ represents a squareclass
even when the fundamental discriminant is $4D$. Their estimates
do not restrict to this sample. The subtraction of forced zeros
in (8) explains the sign difference here. At bandwidth $1/2$ it
gives a positive box proportion only for derivatives.

## One prime sum for both signs

There is a way to ask only for cancellation in **one average**
of translates of a fixed bump. No limiting value for any
individual translate is required. Write $u_p=\log p/L$, choose
a real even nonnegative $\phi\in C_c^\infty((-1/4,1/4))$ with
$\int\phi=1$, and put
\[
 A_D^*(t)=-2\sum_{p\notin\Sigma}\frac{\lambda_p\log p}{L\sqrt p}
                \chi_D(p)\phi(u_p-t),\qquad t\ge2.
\]
Use $m=\lfloor s\rfloor$. For large $m$ take a finite set
$\mathcal T_m\subset[e^{\sqrt m},e^m]$ of $m^2$ points separated
by at least one, independent of the twists. Require
\[
 \sup_{|z|\le m}\left|
 \frac1{m^2}\sum_{t\in\mathcal T_m}\cos(tz)
    -\frac1{m-\sqrt m}\int_{\sqrt m}^m\cos(e^u z)\,du
                         \right|\le m^{-1/4}.                    \tag{9}
\]
Such sets exist as shown below. Alternatively use the integral
average itself throughout. Define the **unconditioned** sum
\[
 \mathcal S_X=\frac1{m^2}\sum_{t\in\mathcal T_m}\mathbb E A_D^*(t).
\]
Its exact coefficients at these large $p$ use only the interval
primes, with $J$ their number,
\[
 \mathbb E\chi_D(p)=
   \frac{(\delta/p)}{\binom Jk}
      [z^k]\prod_{X\le q\le 2X,\ q\ {\rm prime}}(1+z(q/p)).
\]
In particular there is no Selmer weight and no root-sign projector.

**Theorem (Sparse signed estimate).**
For any choice satisfying (9),
\[
 \begin{split}
 \frac1{m^2}\sum_{t\in\mathcal T_m} A_D^*(t)
     &=-w+4M_D(1)+o_{L^p}(1)\qquad(1\le p<\infty),\\
 \mathcal S_X&=4\mathbb E M_D(1)+o(1)
            =-\frac2s\mathbb E\log R_D(e^{-s})+o(1).              \tag{10}
 \end{split}
\]
Consequently the single upper estimate
\[
                         \limsup_X\mathcal S_X\le0                \tag{11}
\]
is necessary and sufficient for **both** central joint laws.
We obtain $0\le\liminf\mathcal S_X\le\limsup\mathcal S_X\le4$
and, for every fixed $\epsilon>0$,
\[
 \limsup_X(1-\mathbb E_b Q_D(e^{-\epsilon s}))
       \le\frac{3}{8\min(\epsilon,1)}\limsup_X\mathcal S_X.         \tag{12}
\]
In fact the two sign averages in the first line of (10) can
each exceed their conjectured main term only through the
nonnegative loss. Hence they cannot cancel each other's errors.

**Proof.** To see (9), draw $m^2$ independent points $e^u$ with
$u$ uniform on $[\sqrt m,m]$. The chance of two within one is
$O(m^4 e^{-\sqrt m})$ by the density bound. At each fixed $z$ the
probability of error $>m^{-1/4}/2$ is at most $2e^{-c m^{3/2}}$
by exponential Markov. Indeed for each centered bounded summand
the moment generating function is $1+O(v^2)$ for $|v|\le1$,
and we take $|v|$ a small constant times $m^{-1/4}$. A net of
mesh $e^{-2m}$ suffices since both functions have Lipschitz
constant at most $e^m$. The union bound proves existence.
The same reasoning permits rational points by strict inequalities.

Apply [Z(7)](HECKE_DYADIC_ZEROS.md#explicit-formula-and-positivity)
with $H=L$ and transform $\phi(u-t)+\phi(u+t)$. Uniformly for
$t\ge2$, the conductor term vanishes, the prime term is $A_D^*(t)$
and the squares contribute $1+o(1)$. For the last assertion use
[the translated square estimate in (12)](HECKE_DYADIC_SIGNED.md#a-signed-lower-bound-at-unbounded-frequencies).
By [Taylor, Theorem B(3)](https://virtualmath1.stanford.edu/~rltaylor/twugkfin.pdf#page=3)
and partial summation, the prime sums of
$(2-\lambda_p^2)\log p$ through $z$ are $z+o(z)$.
Against $\phi(2\log z/L-t)/(Lz)$ the support starts beyond
$e^{L/2}$ and the integral of $z$ times the absolute derivative
is bounded uniformly. There are no primes of $P$ here. The other
errors in Z(7) are $O_\phi(1/L)$ since translation only modulates
the inverse transform. Counting both signs of each pair gives
\[
 A_D^*(t)=2b-1+4\sum_j\widehat\phi(x_j)\cos(t y_j)+o(1).           \tag{13}
\]

Uniformly for $z\ge0$, the integral average in (9) is
\[
            \min(1,s^{-1}\log^+(1/z))+O(m^{-1/2})
\]
with value one at zero. Restoring $[0,\sqrt m]$ and rounding
the upper endpoint to $s$ costs $O(m^{-1/2})$. Below $e^u z=1$
replace cosine by one with bounded integrated error. Above one
use boundedness of $\int_1^B(\cos v)\,dv/v$ by integration by
parts. For $0\le y_j\le1$ replacing $\widehat\phi(x_j)$ by one
in the main term costs $O(1/s)$ per pair since
$y^2\log(1/y)$ is bounded. Up to $y_j=m$ the remaining error
after multiplication by $\widehat\phi(x_j)$ sums to
$O_\phi(m^{-1/4} U_D)$. Beyond $m$ use rapid decay and (2).
This proves (10) using $2b-1=-w$, $\mathbb E w=o(1)$ and (4).

For fixed $0<\alpha<1$,
$M_D(1)\le N_D(e^{-\alpha s})+\alpha N_D(1)$.
Apply (8), average signs and let $\alpha\downarrow0$ to get the
upper bound four. Finally for $0<d<\min(1,\epsilon)$, sum the
individual factor deficits in (2) to get
\[
 1-Q_D(e^{-\epsilon s})\le\tfrac34 N_D(e^{-ds})
           +6e^{-2(\epsilon-d)s}U_D,\qquad
 dN_D(e^{-ds})\le M_D(1).
\]
Use the limiting sign mass $1/2$, apply (10) and let
$d\uparrow\min(1,\epsilon)$ to prove (12). $\square$

### What remains

Equation (11) concerns $O(\log L)$ disjoint bands, each of fixed
width in $\log p/L$, with centers at most $e^{\sqrt{\log L}}$.
One can also average over the continuous logarithmic interval in
(9). By (10) the two versions differ by $o(1)$ for the actual
twists. The [broad-band theorem](HECKE_DYADIC_SIGNED.md#a-signed-asymptotic-on-much-wider-bands)
with strong BSD begins at widths $\exp((1/8+\eta)L)$ for fixed
$\eta>0$. It supplies no upper bound of the required precision
here. The remaining task is to bound the signed average (11)
from above. No point-process limit or independent arithmetic
estimate for a mixed Selmer and small-zero moment is required.

These are written deductions. Independent review should check
the label cost and exceptional conductors in P(1), the common
error bound in (5), and the moving transforms and sign cancellation
in (10). No claim of independent replay or formal verification
is made.
