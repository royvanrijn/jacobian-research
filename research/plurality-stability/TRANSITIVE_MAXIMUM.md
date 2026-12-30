# A uniform extreme-height gap for transitive Gaussian scores

For a correlation matrix $R$ on $k$ labels with transitive permutation
symmetry and $R\mathbf1=\mathbf1$, let
\[
 P_R(x)=\Pr\{\max_i X_i\le x\},\quad X\sim N(0,R),\quad
 d=\bar\Phi^{-1}(1/k),\quad A=d^2(R-I),\quad
 D=\|A\|_{\rm F}/k .
\]
Singular $R$ are allowed. For every fixed $L$ there is $c_L>0$ such that
for all sufficiently large $k$ and $x=d+u/d$, $|u|\le L$,
\[
 P_R(x)-\Phi(x)^k\ \ge\
 c_L\begin{cases}
  \min(D^2,1),&D\ge k^{-1/3},\\
  k^{-2}\sum_{ij} h(A_{ij}),&D< k^{-1/3},
 \end{cases}                                                     \tag{1}
\]
where $m=2^{16}$ and
\[
 h(a)=a^2\int_0^1(1-t)\exp\left(\frac{ta}{m+t a/d^2}\right)\,dt .
\]
In particular $h(a)\gtrsim\min(a^2,|a|)$ for $a<0$, and
$h(a)\gtrsim a^2\exp(a/(3m))$ for $a\ge0$. Here and below constants
can depend on $m,L$. We do not optimize them.

The row-sum convention is obtained from any nonconstant transitive unit
score system by subtracting the common mean, scaling each residual to
variance $1-1/k$, and adding an independent common normal of variance
$1/k$. These operations do not change the winning label. This comparison
concerns the **distribution of the maximum** in that convention. Agreement
of winning labels at two correlated inputs is a separate question.

## Reducing the correlations at exact baseline

Put $N=mk$, $B=(R-I)\otimes(\mathbf1_m\mathbf1_m^\top/m)$, so
$\|B\|_{\rm F}=\|R-I\|_{\rm F}$, $B_{ii}=0$ and $B\mathbf1_N=0$.
Every row has the same squared norm and $|B_{ij}|\le1/m$.
A finite iteration of [Mulgund, *Stochastic Domination of Gaussian
Maxima*, v4, Lemmas B.3–B.4](https://arxiv.org/pdf/2607.14087v4)
gives
\[
 P_R(x)^m\ \ge\ P_{I_N+B}(x).                                     \tag{2}
\]
Here is the argument to specify that no centering hypothesis on the
univariate functions is needed in this step. For bounded nonnegative
log-concave $f$ put $Z(f)=E\prod_i f(X_i)$,
\[
 (\mathcal Df)(s)=E f((s+Z)/\sqrt2) f((s-Z)/\sqrt2),
 \qquad Z\sim N(0,1).
\]
Prékopa's theorem gives log-concavity of $\mathcal Df$. Rotate two
independent copies of $X$ to normalized sum and difference, and condition
on the sum. The factors in the difference coordinates are even and
log-concave, so the Gaussian symmetric rectangle inequality applied to
their superlevel sets gives $Z(f)^2\ge Z(\mathcal Df)$. Iterating from
$f=1_{(-\infty,x]}$ gives (2). Indeed $\mathcal D^{16}f(s)$ is the
probability that $m$ iid normals are all at most $x$ conditional on
their normalized sum being $s$, by successive binary splits. Thus the
replicas are
\[
 Y_{ia}=X_i/\sqrt m+Z_{ia}-m^{-1}\sum_b Z_{ib}
\]
with iid standard $Z_{ia}$ independent of $X$. Their covariance is
$I_N+B$. Since $b^m-a^m\le m(b-a)$ for $0\le a\le b\le1$, it suffices
to prove the bounds in (1) for $P_{I_N+B}(x)-\Phi(x)^N$.

## A quadratic test when $D\ge k^{-1/3}$

Given $X$, put $w_i=\Pr(Y_{ia}>x\mid X)$,
$S=m\sum_iw_i$, $\lambda=ES=mk\bar\Phi(x)$. Conditional independence
between rows and the union bound within each row give
\[
 P_{I_N+B}(x)\ge E\prod_i(1-mw_i)_+
       \ge E e^{-S}-C_m k E w_1^2 .
\]
The second inequality follows by telescoping. Two independent draws
from one conditional scalar law have unconditional correlation $1/m$,
so the upper tail bound on their standardized sum gives
$k E w_1^2\le k^{-(m-1)/(m+1)+o(1)}$. This is $o(k^{-2/3})$.
Also $e^{-\lambda}\ge\Phi(x)^N$. Since $\lambda$ stays in a compact
subinterval of $(0,\infty)$, the exponential lies above its tangent
there by at least $c_L(S-\lambda)^2/(1+S)$ on $S\ge0$, as is seen by
Taylor expansion on bounded intervals and linear growth of the
difference at infinity.

Let $F=\|R\|_{\rm F}$,
$D_*=d^2 F/k\ge D$, $H=(\sum_i X_i^2-k)/F$. Then
$EH=0$, $EH^2=2$. Reweighting by $S/\lambda$ amounts to conditioning
on $Y_{ia}>x$ for a uniformly chosen index. Conditional on $Y_{ia}=z$,
$X$ has mean $zv$, covariance $K=R-vv^\top$, $v=R e_i/\sqrt m$,
$\|v\|^2=F^2/(km)$ by transitivity. Therefore
\[
 E[H\mid z]=(z^2-1)\frac{F}{km},\qquad
 \operatorname{Var}(H\mid z)
 =\frac{2\operatorname{tr}K^2+4z^2 v^\top Kv}{F^2}
 \le 2+\frac{4z^2 F}{km}.
\]
Using $E[Z^2-1\mid Z>x]\sim d^2$ and
$E[Z^4\mid Z>x]=O(d^4)$ gives
$E[(S-\lambda)H]\gtrsim D_*$ and $E[(1+S)H^2]\lesssim 1+D_*^2$.
Weighted Cauchy–Schwarz now gives the first line of (1).

## Differentiation for $D<k^{-1/3}$

Write $P(t)=P_{I_N+tB}(x)$ for $0\le t\le1$ and
$F_t$ for the multivariate cdf at general thresholds. At $t<1$ the
covariance is invertible. Differentiating the Gaussian density and
integrating by parts, with all thresholds then equal to $x$, gives
\[
 P'(t)=\tfrac12\sum_{ij} B_{ij}\partial_{ij}F_t,\qquad
 P''(t)=\tfrac14\sum_{ijlh} B_{ij}B_{lh}\partial_{ijlh}F_t .       \tag{3}
\]
In particular $P'(0)=0$ by the row sums. Write $b=\phi(x)\asymp d/k$
and $T=\|B\|_{\rm F}=kD/d^2$. The following estimates keep errors
relative even when $T$ tends to zero arbitrarily fast.

Fix $s\le4$ distinct pinned coordinates $J$. Their density $p_J$ at
$x\mathbf1$ satisfies, uniformly in $t<1$,
\[
 p_J\le C b^s k^{40/m},\qquad
 |p_J-b^s|\le C b^s k^{40/m}d^2\sum_{a,c\in J}|B_{ac}|.
                                                                    \tag{4}
\]
Indeed the pin covariance $M=I+t B_{JJ}$ differs from $I$ in operator
norm by at most $4/m$, so its inverse differs by at most $5/m$.
Use the normal density formula and $x^2\le3\log k$ in the exponent,
and interpolate the pin covariance to get the second estimate. For
one pin derivative the same two estimates hold with an extra factor
$d$ and iid derivative $-xb^s$, by the linear log derivative.

Let $C_J(y)$ be the conditional probability of all unpinned coordinates
being at most $x$ given pin values $y$. At $y=x\mathbf1$ we have
\[
 |C_J-P(t)|\le C k^{250/m}(D+1/k),\qquad
 |\partial^j C_J|\le C d^j k^{250/m}D,\quad j=1,2 .               \tag{5}
\]
Here the latter bound concerns each partial derivative. To see the
first, the conditional residual has fixed covariance and its mean is
$Ly$, $L=tB_{J^c,J}M^{-1}$. Each row has absolute sum at most $5/m$.
Each column has absolute sum $O(T)$ since the absolute sum of a row
of $B$ is at most $\sqrt N(T/\sqrt N)=T$. Couple to random pin values
with unchanged residuals. The cost of the pins exceeding $x$ themselves
is $O(1/k)$, and pin magnitudes above $10d$ have probability $O(k^{-10})$.
Between the remaining thresholds each marginal residual density is
at most $C b k^{200/m}$ since the threshold differs from $x$ by at most
$50d/m$, and the variance is in $[1-10/m^2,1]$. Thus the union bound
costs at most $C b k^{200/m}d T=O(k^{200/m}D)$.

For the derivatives, move $y$ into the thresholds of the residual cdf
$G$. First derivatives of $G$ are bounded by the corresponding marginal
density. Mixed second derivatives at different indices are bounded by
the marginal pair density, at most $C b^2 k^{40/m}$ at the specified
pins, by taking a joint density with the pins and dividing by $p_J$.
For this use the same small-matrix estimate as (4) with up to six
entries, or directly the conditional pair covariance within $3/m$
of $I$ and thresholds within $6d/m$ of $x$ (enlarging $40/m$ to
$100/m$ is harmless). A repeated derivative at index $a$ is
\[
 G_{aa}=-\frac{z_a}{V_{aa}}G_a
        -\sum_{c\ne a}\frac{V_{ca}}{V_{aa}}G_{ac},
\]
where $z$ is the threshold vector and $V$ is the residual covariance.
This follows by conditioning on that coordinate. The absolute column
sum off the diagonal of $V$ is $O(T)$ by its regression formula.
Thus $|G_{aa}|\le C k^{200/m}(db+Tb^2)$. In the chain rule, sum
absolute products of the entries of two columns of $L$ over distinct
indices by $O(T^2)$ and over coincident indices by $O(T)$, using
the bounded entries. Together with $bT\lesssim dD$ this gives (5).
Only the small pin covariances must be uniformly invertible.

We now evaluate (3). For two distinct indices the mixed derivative is
$\partial_i\partial_j(p_{\{i,j\}} C_{\{i,j\}})$ in the pin variables.
The exact term from differentiating only the density is
\[
 \left(\frac{x^2}{(1+tB_{ij})^2}
         +\frac{t B_{ij}}{1-t^2 B_{ij}^2}\right)
 \frac{b^2\exp(x^2tB_{ij}/(1+tB_{ij}))}{\sqrt{1-t^2 B_{ij}^2}}
 C_{\{i,j\}}.
\]
We have $P(t)\ge c_L>0$ uniformly since (3) and (4) bound
$|P'(t)|$ by $C b^2 k^{40/m} NT=O(k^{40/m}D)$, while
$P(0)=\Phi(x)^N$ stays bounded below. Thus (5) gives the same positive
lower bound up to a constant for $C_{\{i,j\}}$. The parenthesis is
$\gtrsim d^2$. Each remaining term is
$O(d^2 b^2 k^{300/m}D)$ by (4)–(5).

For three or four distinct indices, pin once at each distinct index,
and differentiate once more in the repeated pin if present. By (4)–(5)
the respective leading terms are $-xb^3P(t)$ and $b^4P(t)$.
Their per-tuple errors in absolute value are bounded by
\[
 C d^{4-s} b^s k^{300/m}
      \left(D+1/k+d^2\sum_{a,c\in J}|B_{ac}|\right).
\]
The signed sums of $B_{ij}B_{lh}$ on these classes are $-4T^2$ and
$2T^2$, respectively. Indeed the class with three distinct indices
has four ways to identify one endpoint, and
$\sum_{i,j,h\ {\rm distinct}}B_{ij}B_{ih}=-T^2$ by the row sums.
The two-distinct sum is $2T^2$ and the unrestricted sum is zero.
Thus the signed leading terms cost $O(d^2 b^2 T^2/k)$.

For the errors, the absolute product sum is $O(N^{s-2}T^2)$.
With one more factor $|B_{ac}|$ from the error it is
$O(N^{s-3} T^3)$. For three indices this uses the absolute row sum
bound $T$ for a repeated edge and $\operatorname{tr}(|B|^3)\le T^3$
for a triangle, with $|B|$ entrywise absolute value. For four indices
a repeated edge uses $\sum|B_{ij}|\le NT$, and a path of length three
uses the row sum bound twice. The claimed two-factor bounds follow
from the same row sums. Since $d^2 T/N=D/m$ and $N b/d=O_m(1)$,
the total absolute error is $O(d^2 b^2 T^2 k^{300/m}(D+1/k))$.

Consequently
\[
 P''(t)\ \ge\ c_L d^2 b^2 \sum_{ij} B_{ij}^2
       \exp\left(\frac{d^2t B_{ij}}{1+t B_{ij}}\right)
        - C_L d^2 b^2 T^2 k^{-1/4}.
\]
Here $x^2-d^2=O_L(1)$ and the exponential is at least
$\exp(-d^2/(m-1))\gg k^{-1/4}$, so half the positive term absorbs
the error. Integrate with weight $1-t$, first stopping short of one
and then taking the limit by continuity of Gaussian probabilities at
atomless marginal thresholds. Inserting the $m^2$ equal entries per
original pair gives the second line of (1). The stated estimates on
$h$ follow by integrating over $0\le t\le 1/(2+2|a|)$ for negative
$a$, and $1/2\le t\le3/4$ for positive $a$.

## Why negative entries need a different scale

For even $k$, take
\[
 R=\mathbf1\mathbf1^\top/k+(1-1/k)
    \operatorname{diag}\left(
     \begin{pmatrix}1&-1\\-1&1\end{pmatrix},\ldots,
     \begin{pmatrix}1&-1\\-1&1\end{pmatrix}\right).
\]
Then $D^2\sim d^4/k$. In the interpolation from $I$ to $R$ all
negative entries give nonpositive contributions to the first derivative
in (3). The positive entries $1/k$ have pair densities bounded by
$C\phi(x)^2$. Hence $P_R(x)-\Phi(x)^k\le C_L d^2/k$, matching the
order in (1). A universal $D^2$ lower bound in the small-$D$ case
would be false.
