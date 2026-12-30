# Making an exceptional hit survive ordinary competition

Use the notation of [EC, (E1) and (E7)](TRANSITIVE_CLUSTERS.md).
Let $T_i=\langle t_i,U\rangle$ for distinct unit vectors with
transitive Gram matrix $R=(c_{ij})$ and a finite dimensional standard Gaussian input.
Write $d=\bar\Phi^{-1}(1/k)$, $z_{ij}=d^2c_{ij}$ and $x=d+u/d$.
At fixed $B\ge1$ put
\[
 P_i=\{j\ne i:z_{ij}>B\},\qquad
 L_i=\{l\ne i:|z_{il}|\le B\},\qquad
 D=k-1-|L_i|,\qquad m^2=k^{-1}\sum_{l\in L_i} z_{il}^2 .
\]
Call an edge to $P_i$ positive exceptional, and an edge to $L_i$
weak. A trigger for $i$ is $j\in P_i$ with $T_j>T_i$. Put
\[
 \delta(u)=\Pr(i\text{ has a trigger}\mid T_i=x),\quad
 \delta=\delta(0),\qquad A=\delta+D/k+m^2,
\]
\[
 L(u)=\Pr(i\text{ has a trigger and } T_l\le x
                    \text{ for every } l\in L_i\mid T_i=x).
\]
Thus $L$ uses only positive exceptional hits, and is bounded above
by the deletion probability in EC that also allows negative ones.

**S1.** Suppose $A\to0$ and $\delta\ge c_0 A$ for a fixed $c_0>0$.
For any fixed $0<r<1$ and $\xi>0$, eventually
\[
             \int_0^\infty g_k(u)L(u)\,du\ \ge\ A^{1+\xi}.        \tag{S1}
\]
There is no bound on the number of triggers. Here $g_k$ is the
exact iid weight of (E7) for noise correlation $r$. It is
nonnegative on the whole line, so the same lower bound holds
without the lower cutoff.

The argument counts source labels $i$ with a trigger. We move
$i$ and one trigger up together so that $i$ beats the weak
competitors. If a weak competitor moves almost as fast, it is
strongly correlated with the trigger. In that case we count
hits on those stronger edges and start the move again there.

## From the weight to a count

Write $\lambda(u)=k\phi(x)/d$, $F_0(u)=\Phi(x)^k$,
$p_0(u)=\Phi(x)^{k-1}$, and
$K_k(u)=\int k\varphi_r(x,d+v/d)p_0(v)\,dv/(s_k(r)d^2)$
as in (E7). Then $f_k=K_k/\lambda$ is increasing, since it is the
conditional expectation of $p_0$ at the scaled noisy height divided
by $s_k(r)$. Formula (E7) gives
\[
 \frac{g_k(u)}{\lambda(u)}
 =\frac{1}{F_0(u)}
        \int_{-\infty}^u (f_k(u)-f_k(v))\,dF_0(v).
\]
For $u\ge0$ this is at least $F_0(0)g_k(0)/\lambda(0)$,
which has a positive limit by the iid calculation after (E7).
Thus it suffices to bound from below
\[
 \int_0^\infty\lambda(u)L(u)\,du
   =E\#\{i:T_i>d,\ i\text{ has a trigger},\quad
                       T_l\le T_i\text{ for all }l\in L_i\}.      \tag{S2}
\]
We may omit terms of the sequence with $A=0$. Otherwise $D\ge1$
and $A\ge1/k$. Fix $K=4$ and put
\[
 H=\epsilon\log(1/A),\qquad
 0<\epsilon<\min(1/100,\xi/400).
\]
In particular $H\to\infty$ and $H\le d^2/100$ eventually.
We may discard inputs with $\max T_j>Kd$ even when counting all
$k$ sources, at cost at most $k^2\bar\Phi(Kd)=o(A^2)$.

## Estimates for competitors

All the following estimates concern a single Gaussian column.
They apply also to the subset of $P_i$ where $c_{ij}>7/10$.
Denote by $\delta_s(u)$ the trigger probability for this subset
at $T_i=x$ and by $\delta_s$ its value at zero. For large $k$
these edges are all positive exceptional.

First, the shift bound (E4) can be used with exponent $6/5$ in
place of $2$ when the starting thresholds have minimum tending
to infinity. Indeed for starting thresholds $b_j$ and shifts
$h/b_j$, $h\ge0$, the logarithmic derivative bound there is
\[
 \max_j\frac{\phi(b_j-h/b_j)}{b_j\bar\Phi(b_j-h/b_j)}
 \le \max_j(1+b_j^{-2})
\]
by monotonicity of the normal hazard and Mills' inequality.
Here the thresholds $b_j=d\sqrt{(1-c_{ij})/(1+c_{ij})}$ for
$j\in P_i$ have this property since $\bar\Phi(b_j)\le\delta$.
Given $T_i=d+u/d$ at $u\ge0$, the threshold for $T_j>d$
in the standardized transverse coordinate is
$b_j-u c_{ij}/((1+c_{ij})b_j)$. Consequently
\[
 \Pr(\exists j\in P_i:T_j>d\mid T_i=x)\le e^{3u/5}\delta .       \tag{S3}
\]
For the stronger subset the same bound holds with $\delta_s$.
Also for each fixed $C>0$, uniformly for $C\le u\le C+1$,
$\delta(u)\ge c_C\delta$ and $\delta_s(u)\ge c_C\delta_s$.
Indeed apply (E4) backwards from the thresholds $b_j x/d$ to
$b_j$, using shift parameter at most $2(C+1)$ for large $k$.

Next, given $T_i=x$, $C\le u\le C+1$, consider a weak competitor
$l$ with $T_l>x$ and some trigger $j$ for $i$ with $z_{jl}\le B$.
For $x<T_l\le Kd$ the conditional probability of such a trigger,
given both pins, is at most $C_B\delta(u)$, with the constant
independent of the fixed $C$ for large $k$. Indeed the regression
coefficient of $T_j$ on $T_l$ after fixing $T_i$ is
\[
    \frac{c_{jl}-c_{ij}c_{il}}{1-c_{il}^2}\le 3B/d^2 .
\]
Couple back to a random value of $T_l$ given $T_i$, keeping the
remaining residuals fixed. With probability at least $1/2$ this
random value lies in $[-d/2,d/2]$. Thus each such $j$ loses at most
$C_B/d$ on this event, even when the coefficient is very negative.
The chance of some trigger at the lowered threshold given $T_i$
is at most $C_B\delta(u)$ by (E4), since the standardized shift
times $b_j x/d$ is bounded by $C_B$. This proves the assertion
with a change of constant.

Summing over $l$ costs at most $C_B e^{-C}\delta(u)$ conditionally,
since the sum of weak tails given $T_i=x$ is at most $C_B e^{-C}$.
Choose $C$ large enough to keep at least half the conditional
trigger probability, apart from the discarded maximum above $Kd$.
In what follows the fixed interval for a source $i$ means
$C\le d(T_i-d)\le C+1$. By integration against $\lambda$ we
retain expected count
$\gtrsim_{B,C}\delta$. Each remaining source satisfies
\[
 \text{every weak }l\text{ above }i
       \text{ is positive exceptional to every trigger of }i.    \tag{S4}
\]
We will also use this removal for **all** sources in the interval
having a weak $l$ above $d+H/d$ with some trigger $j$ satisfying
$z_{jl}\le B$. Their expected count is $O_{B,C}(e^{-H}A)+o(A^2)$,
by the same proof with the sum of weak tails at $d+H/d$.
Here $H\le d^2/100$ ensures a bounded density ratio for the
$O_B(1/d)$ shifts in weak marginals.

## Multiplicity at a competing label

For fixed $l$ let $N_l$ be the largest size of a set of indices $i$
with $T_i>d$, $i\in L_l$, and $z_{ii'}\le B$ for all distinct
members. For every fixed integer $q\ge2$,
\[
               E(N_l^q\mid T_l=y)\le C_{q,B},
                      \qquad d\le y\le Kd.                        \tag{S5}
\]
To see this, count ordered tuples of distinct members. Conditional
means have size at most $KB/d$, variances are $1-O_B(d^{-4})$,
and standardized pair correlations are at most $2B/d^2$, even
though their negative parts can be large. For a tuple of fixed
length $q$, lower all standardized thresholds to $d-KB/d$, and
interpolate to equicorrelation $2B/d^2$. The orthant probability
increases by the nonnegative two-boundary derivatives of the
Gaussian cdf as in [TC, (C3)](TRANSITIVE_COVARIANCE.md), also
from a singular endpoint by continuity. The new density is bounded
by a constant times the product of normals of variance
$1+2qB/d^2$ by its eigenvalues. The upper tail is thus
$O_{q,B}(k^{-q})$. This bounds the falling factorial moment
and gives (S5).

For any given $l$ count sources $i$ in the fixed interval with
a trigger and $l\in L_i$, $T_l>T_i$, requiring just that **all**
triggers of $i$ are positive exceptional to this particular $l$.
Their number is at most $N_l$. Indeed if two were positive
exceptional to each other, the higher one would be a trigger of
the lower one and weak to $l$, a contradiction. Ties are null.

Write $a=1-1/q$, choosing $q$ so large that $1/q<\epsilon/100$.
Such a count at $l$ requires some positive exceptional neighbor
of $l$ above $d$. Sum first conditionally on $T_l=d+v/d$ using
(S3), (S5) and Hölder. The expected count summed over $l$ with
$d+H/d<T_l\le Kd$ is at most
\[
 C_{q,B}\int_H^\infty e^{-v}(e^{3v/5}\delta)^a\,dv
       \le C_{q,B} A^a e^{-2H/5}=o(A^{1+\epsilon/4}).
\]
Together with the last estimate before (S5), this shows that
**all** sources in the interval with a trigger and some weak
competitor above $d+H/d$ have expected count $o(A^{1+\epsilon/4})$.
In particular, after these removals and (S4), expected count
$\gtrsim_{B,C,c_0,q} A$ remains.

There is a second use of the same conditional count. Among the
remaining sources call $i$ difficult if some weak $l$ above $i$
and some trigger $j$ for $i$ satisfy $c_{jl}>7/10$.
The expected count of difficult sources is bounded by
\[
 C_{q,B}\int_0^\infty e^{-v}(e^{3v/5}\delta_s)^a\,dv
                    \le C_{q,B}\delta_s^a ,                      \tag{S6}
\]
since (S4) supplies the multiplicity bound and this time $l$
has a stronger neighbor above $d$. The conditional count avoids
assuming that there are few possible labels $l$ on a given input.

## Moving a source and a trigger

In all the cases below the source $i$ is in the fixed interval,
the maximum is at most $Kd$, and every weak competitor to $i$
is at most $d+H/d$. For a fixed $i$ and a nonempty specified
subset of $P_i$ containing at least one trigger, maximize over
that subset the quantity
\[
             \frac{T_j-T_i}{1+c_{ij}}
\]
with a deterministic tie convention. Move the input $U$ by
\[
               \frac{10H}{d}\,\frac{t_i+t_j}{1+c_{ij}} .          \tag{S7}
\]
Both $T_i$ and $T_j$ increase by $10H/d$, so $j$ remains a trigger.

For any fixed subset depending only on $i$ the map is injective.
The initial $T_i$ can be recovered from the output. On that slice
the maximizing affine functions in the transverse input have
gradients $w_j=(t_j-c_{ij}t_i)/(1+c_{ij})$. If two transverse
inputs $V,V'$ select $j,j'$ then
$\langle V-V',w_j-w_{j'}\rangle\ge0$ by adding the two maximizing
inequalities. Their images $V+10H w_j/d$ and $V'+10H w_{j'}/d$
therefore have distance at least $|V-V'|$. Each piece is a
translation with Jacobian one. With $h$ the displacement in (S7),
the ratio of Gaussian densities is
\[
 \exp(-\langle U,h\rangle-|h|^2/2)
 \ \ge\ \exp(-20KH-100H^2/d^2)\ \ge\ e^{-100H}.
\]
Thus for each $i$ the image probability is at least $e^{-100H}$
times the source probability. We sum these inequalities over $i$ since (S2) is a
count. Injectivity across different $i$ is unnecessary.

For a source which is not difficult, use (S7) with all $P_i$.
The increment at a weak $l$ divided by $10H/d$ is
$(c_{il}+c_{jl})/(1+c_{ij})<1$, since $c_{il}\le B/d^2<c_{ij}$.
If $l$ was above $i$ this ratio is at most $7/10+B/d^2<4/5$.
Thus every weak competitor is below $i$ after the move.
If the expected count of these sources is at least half the
retained count, (S2) is $\gtrsim e^{-100H} A$.

Otherwise (S6) implies
$\delta_s\gtrsim A^{1/a}\gtrsim A^{1+\epsilon/40}$.
Start again with **all** sources in the fixed interval admitting
a trigger at correlation above $7/10$. The lower bound for
$\delta_s(u)$ after (S3) gives expected count $\gtrsim_C\delta_s$.
The discarded maximum and the removal of weak competitors above
$d+H/d$ cost only $o(A^{1+\epsilon/4})$, as proved for all sources
with a trigger. We need no further restriction (S4) in this step.
Use (S7) on the fixed subset of stronger edges. For every weak $l$
the increment ratio is at most $(1+B/d^2)/(1+7/10)<4/5$.
Again all weak competitors are beaten. In this case (S2) is
$\gtrsim e^{-100H} A^{1+\epsilon/40}$.

Since $100\epsilon+\epsilon/40<\xi$, either estimate implies
(S1) for sufficiently large $k$. This is an internal analytic
lower bound on the positive deletion term in (E7). Combining
it with an agreement expansion requires that expansion's errors
to be small on the same scale.
