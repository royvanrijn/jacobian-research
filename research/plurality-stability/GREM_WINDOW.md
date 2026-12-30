# Noisy agreement at the two-level Gaussian transition

Let $n,m\to\infty$ in any relative proportions, $k=nm$, and allow
$0<t<1$ to vary. Give the $m$ labels in each of $n$ blocks scores
\[
 T_{ai}=\sqrt t\, Z_a+\sqrt{1-t}\,X_{ai}
\]
with all underlying normals independent and standard. Form a second
column by taking an $r$-correlated copy of each underlying variable,
independently across variables, for fixed $0<r<1$. Write $C$ for the
winner and $S(C)$ for the probability of choosing the same **leaf**
in both columns. Let $s_j=s_j(r)$ be the agreement of the winner
among $j$ independent scores. Use $\Phi_r,\varphi_r$ for the standard
bivariate Gaussian cdf and density at correlation $r$. As in
[EC](TRANSITIVE_CLUSTERS.md), put $\alpha=1/(1+r)$, $\beta=1-\alpha$,
$\sigma=\sqrt{1-r^2}$ and $G_0=\Gamma(\alpha)$.

## The transition

Write $d_j=\bar\Phi^{-1}(1/j)$, $a=d_n$, $b=d_m$, $d=d_k$ and
\[
 \tau=\frac{\log n}{\log k},\qquad
 \omega=\frac{2\sqrt{\tau(1-\tau)}}{d},\qquad
 h=\frac{\sqrt{1-t}\,d-b}{\sqrt t}.
\]
The limits $h\to H$ and $(\tau-t)/\omega\to H$ are equivalent for
every $H\in[-\infty,\infty]$. The following comparisons concern the
linear winner.

**GW1.** If $h\to H>-\infty$, then
\[
 \frac{S(C)}{s_k}\longrightarrow
 R_r(H)=\frac{\Phi_r(H,H)}{\Phi(H)^{2\alpha}}.                 \tag{G1}
\]
This function increases strictly to $R_r(+\infty)=1$. Thus every
bounded window in the scaled coordinate has a relative loss bounded
away from zero. At $t=\tau$ the limit is $2^{2\alpha}\Phi_r(0,0)$.
For the smaller deficit at $+\infty$ and the transfer to nonlinear
rules see [(H15) and (H2)](HIERARCHICAL_SIMPLEX.md).
[TS (16)](TRANSITIVE_SIMPLEX.md) also gives a uniform lower
comparison of the nonlinear and fitted linear deficits.

**GW2.** If $h\to-\infty$, let
\[
 q=\frac{a\sqrt{1-t}}{b\sqrt t},\qquad \varepsilon=1-q .
\]
Then $\varepsilon>0$ eventually, $\varepsilon\min(a,b)\to\infty$,
and
\[
 S(C)\sim s_n s_m
 \left(\frac{\Gamma(\alpha\varepsilon)}
 {G_0\Gamma(\varepsilon)^\alpha}\right)^2,\qquad
 \frac{S(C)}{s_k}\asymp_r
 \left(\frac{d}{ab\varepsilon}\right)^{2\beta}\longrightarrow0 .
                                                               \tag{G2}
\]
This includes approach to the window from above with $q\to1$.

[Bovier and Kurkova, *Derrida's Generalised Random Energy models 1*,
Theorems 1.1–1.3 and (1.15)](https://www.numdam.org/article/AIHPB_2004__40_4_439_0.pdf)
describe extreme point processes for fixed finite hierarchies with
fixed positive variance shares and exponential branching rates.
For two levels, (1.8) reads $1-t\ge 1-\tau$. The one-column intensity
factor is one for strict inequality and $1/2$ at equality. Above the
threshold their grouping separates the levels. We use that change of
scaling below and derive the agreement probabilities directly. Weak
convergence of a one-column process does not control the probability
that a specified leaf wins twice. The nonlinear question is
[Lu v1, Question 40.4](https://arxiv.org/pdf/2612.31389).

### Location and width

Mills' formula gives $d_j^2=2\log j-\log(4\pi\log j)+o(1)$.
In particular $d^2\sim a^2+b^2$ and $d^2-a^2-b^2\to\infty$.
Set $L=\log k$. At the zero $t_*=1-b^2/d^2$ of $h$,
\[
 d^2(t_*-\tau)=\log(4\pi\log m)-(1-\tau)\log(4\pi L)+o(1).
\]
If $\tau\le1/2$, the right side is $O(\tau\log L)+o(1)$.
Otherwise it is $O(1+\log\log m)$, using
$(1-\tau)\log L=O(1+\log\log m)$. Both estimates are
$o(d^2\omega)$ since $d^2\omega\asymp\sqrt{\min(\log n,\log m)}$.
Also $\omega=o(\min(\tau,1-\tau))$. Thus for bounded $z$,
at $t=\tau-z\omega$,
\[
 h=\frac{d(t_*-t)}{\sqrt t(\sqrt{1-t}+\sqrt{1-t_*})}=z+o(1).
\]
Strict decrease of $h$ in $t$ follows by differentiation since $b<d$.
This proves the equivalence, including infinite limits.

## Estimates for maxima and agreement

We record three facts used at both scales.

1. If the probability of a block exceeding a fixed scaled level $u$
   is asymptotic to $K e^{-u}/n$ for every $u$, $K>0$, then the
   probability that the other $n-1$ blocks stay below levels $u,v$
   in the two columns tends to $G_K(u)G_K(v)$,
   $G_K(u)=\exp(-K e^{-u})$. Indeed Gaussian hypercontractivity
   bounds the probability of a hit by a single block in both columns
   by the product of the two marginal probabilities to power $\alpha$.
   This is $o(1/n)$ since $2\alpha>1$. Now use independence of blocks.
   The same argument applies to independent leaves. For the stated
   hypercontractive bound, smooth two event indicators by the
   Ornstein–Uhlenbeck operator $T_{\exp(-s)}$, obtaining $f_s,g_s$.
   The derivative of $E[f_s(X)^\alpha g_s(Y)^\alpha]$ for correlated
   inputs is
   \[
    r\alpha^2 E[f_s(X)^\alpha g_s(Y)^\alpha
     |\nabla\log f_s(X)-\nabla\log g_s(Y)|^2]\ge0 .
   \]
   This follows by Gaussian integration by parts on the joint law,
   using $\alpha(1-\alpha)=r\alpha^2$. One may first add a positive
   constant to both indicators, differentiate at $s>0$ where all
   derivatives are bounded, and pass to the limits at zero and
   infinity by semigroup continuity in $L^2$. Removing the constant
   gives the bound.

2. The one-column cdfs in these limits, in any increasing affine
   height coordinate used below, are log-concave by Prékopa's theorem
   applied to the Gaussian density with linear upper constraints.
   For every fixed $N>0$ they are bounded by $C_N e^{-N u_-}$ for
   $u_-=\max(0,-u)$, eventually on the entire real line. Use the
   upper secant extension to the left of $-M$ for the logarithm,
   with the other endpoint zero. The limiting slope is
   $K(e^M-1)/M$. For a joint cdf use the geometric mean of the
   marginal bounds. Convergence of cdfs to the continuous limiting
   products here is uniform by monotonicity and a finite grid,
   including the tails by marginal tightness.

3. Write $p_j=\varphi_r(d_j,d_j)/d_j^2$. In the two height coordinates
   $d_j+u/d_j,d_j+v/d_j$, the density including Jacobians is
   \[
    p_j e^{-\alpha(u+v)}
      \exp\left(-\frac{u^2-2ruv+v^2}{2\sigma^2d_j^2}\right).
                                                               \tag{G3}
   \]
   For independent leaves, pin the same candidate in both columns
   and multiply by the remaining joint cdf. Parts 1–2 and dominated
   convergence give
   \[
    s_j\sim j p_j G_0^2\sim
       \frac{G_0^2}{\sigma(2\pi)^\beta}\,
       j^{1-2\alpha}d_j^{-2\beta}.
   \]
   Here $\int e^{-\alpha u}G_1(u)\,du=G_0$ by substitution
   $z=e^{-u}$, and the second equivalence uses Mills' formula.

## Proof of GW1

Given a candidate's total score $x=d+u/d$, its private coordinate is
$X=\sqrt{1-t}\,x+\sqrt t\,Y$ with $Y$ standard normal. Under both
pins the two residuals have correlation $r$, by the same orthogonal
change of variables in each column. The candidate wins its block
exactly when $X$ exceeds the maximum $M$ of the other $m-1$ private
coordinates. These coordinates are independent of the pins and
residuals. By the iid maximum limit $M=b+O_P(1/b)$.
For finite $H$, $t\sim\tau$ and $b\sqrt t\to\infty$. Thus at fixed
$u$,
\[
 \frac{M-\sqrt{1-t}\,x}{\sqrt t}\longrightarrow -H
 \quad\text{in probability}.
\]
The one- and two-column probabilities of winning the block under
the pins tend to $\Phi(H)$ and $\Phi_r(H,H)$. These conclusions
also hold for $H=+\infty$. Indeed $\Pr(M\ge x)=O(1/n)$, and for
$M<x$, $x>0$, the displayed threshold increases with $t$. Compare
with $t=\tau-z\omega$ for fixed $z$ and then let $z\to+\infty$.

Let $A(u)$ be the one-column conditional probability just found.
Integrating over the winning height in the block gives
\[
 n\Pr(\text{block maximum}>d+u/d)=
 \int_u^\infty \frac{k\phi(d+v/d)}d A(v)\,dv
 \longrightarrow \Phi(H)e^{-u},
\]
since the density factor is at most $C e^{-v}$. Pin the same
candidate in both columns and multiply its density (G3) by the
conditional two-column probability of winning its own block and
the joint cdf for the other blocks. There are $k$ candidates.
By the preceding estimates dominated convergence applies, and
$\int e^{-\alpha u}G_K(u)\,du=G_0 K^{-\alpha}$ with $K=\Phi(H)$.
This yields (G1).

For strictness put $c=\sqrt{(1-r)/(1+r)}$, so $1+c^2=2\alpha$.
The function $\Phi(cx)/\Phi(x)^{c^2}$ increases strictly. Indeed
$\Phi(cx)/\phi(cx)<\Phi(x)/(c\phi(x))$ by changing variables
$z\mapsto z/c$ in $\int_0^\infty e^{cxz-z^2/2}\,dz$.
Since $\frac{d}{dx}\Phi_r(x,x)=2\phi(x)\Phi(cx)$, integration from
$-\infty$ to $H$ now gives
$\Phi_r(H,H)<\Phi(cH)\Phi(H)/\alpha$ for finite $H$.
This says $R_r'(H)>0$, proving the claim.

## Proof of GW2

Here
\[
 h=\frac ba\left(qd-\sqrt{a^2+q^2b^2}\right).
\]
Since $d^2\ge a^2+b^2$ eventually, negativity requires $q<1$.
If $q\ge1/2$, rationalization gives
$-h\le C(1-q)ab/\sqrt{a^2+b^2}$. For $q<1/2$ we already have
$\varepsilon>1/2$. This proves $\varepsilon\min(a,b)\to\infty$.

Use the parent and leaf coordinates
$x=a(Z-a)$, $v=b(X-b)$, and write $\ell=\log\Gamma(\varepsilon)$.
Ordering the scores is equivalent to ordering
\[
                  w=x+qv-\ell .
\]
First consider the maximum in one block. The density of the largest
private coordinate in $v$ units is
\[
 g_m(v)=\frac{m\phi(b)}b e^{-v-v^2/(2b^2)}
                \Phi(b+v/b)^{m-1}.
\]
Thus $n$ times the probability a block exceeds $w$ is
\[
 \int_{\mathbb R}
 n\bar\Phi(a+(\ell+w-qv)/a)\,g_m(v)\,dv .                       \tag{G4}
\]
For any real $y$,
$n\bar\Phi(a+y/a)\le(n\phi(a)/a)e^{-y}$ by integrating the scaled
density. It is $(1+o(1))e^{-y}$ uniformly for $|y|=o(a)$ by Mills'
formula. On $-M\le v\le M/\varepsilon$, for each fixed $M,w$,
$\ell+w-qv=o(a)$ and $v=o(b)$ uniformly. The private cdf factor
in $g_m$ tends to $G_1(v)$ uniformly and relatively there, since
$G_1(-M)>0$. Hence (G4) on this interval is asymptotic to the
integral there of
\[
               e^{-w-\ell} e^{-\varepsilon v}G_1(v).
\]
Over the full line this integrates to $e^{-w}$. For both integrands
the upper tail beyond $M/\varepsilon$ costs
$O(e^{-w-\ell-M}/\varepsilon)$ and the lower tail below $-M$ costs
$O(e^{-w-\ell-M})$ by the arbitrary exponential cdf bound.
Since $\Gamma(\varepsilon)\asymp1/\varepsilon$ for $0<\varepsilon\le1$,
(G4) tends to $e^{-w}$. The other blocks' joint cdf therefore tends
to $G_1(w)G_1(w')$, with the bounds of part 2 above.

Finally pin one leaf and its parent in each column. The four-variable
density is the product of (G3) for $j=n$ at $x,x'$ and $j=m$ at
$v,v'$. The remaining factors for a common win are the joint cdf
of the $m-1$ siblings at $v,v'$ and that of the other $n-1$ blocks
at $w,w'$. Substitute $x=\ell+w-qv$ and likewise for $x'$.
After dividing by $k p_n p_m e^{-2\alpha\ell}$, the agreement
integral has integrand
\[
 e^{-\alpha(w+w')-\alpha\varepsilon(v+v')}
\]
times the two cdfs and the two quadratic exponential factors in
(G3). On $|w|,|w'|\le M$, $-M\le v,v'\le M/\varepsilon$, those
four factors together are uniformly asymptotic to
$G_1(w)G_1(w')G_1(v)G_1(v')$. The omitted integral is
$O_r(e^{-\alpha M}\varepsilon^{-2})$ by the marginal cdf bounds
and the same tail integrations as in (G4), since the quadratic
exponentials are at most one. This also bounds the omitted integral
of the approximating product. Its full integral is
$G_0^2\Gamma(\alpha\varepsilon)^2\asymp_r\varepsilon^{-2}$.
Taking $M\to\infty$ gives (G2) by part 3 and
$\Gamma(\alpha\varepsilon)/\Gamma(\varepsilon)^\alpha
\asymp_r\varepsilon^{-\beta}$.

The two formulas match when $h\to-\infty$ and $q\to1$. Indeed
$d^2-a^2-b^2=O(\log\min(a,b))=o(\varepsilon a^2)$ by Mills' formula,
so rationalization gives $|h|\sim\varepsilon ab/d$. As $H\to-\infty$,
\[
 R_r(H)\sim\frac{|H|^{-2\beta}}{\sigma(2\pi)^\beta\alpha^2}.
\]
To see this, integrate the density as in (G3) at level $|H|$ over
$u,v\ge0$. The integral after removing the leading density and
Jacobian tends to $\alpha^{-2}$ by domination. Divide by the marginal
tail to power $2\alpha$. Thus (G2) and $\Gamma(x)\sim1/x$ at zero
give $S(C)/s_k\sim R_r(h)$ in this overlap.
