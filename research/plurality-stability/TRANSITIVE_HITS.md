# Noisy hits of exceptional neighborhoods

Let $t_i$ be unit vectors with transitive Gram matrix $R=(c_{ij})$,
$X_i=\langle t_i,X\rangle$, and $Y_i=\langle t_i,Y\rangle$.
The input vectors are standard Gaussian in a finite dimensional space,
with cross covariance $bI$, $0\le b<1$ fixed. Use the notation of
[EC, (E1) and (E4)](TRANSITIVE_CLUSTERS.md),
\[
 d=\bar\Phi^{-1}(1/k),\quad z_{ij}=d^2c_{ij},\quad
 \Gamma(i)=\{j\ne i:|z_{ij}|>B\},\quad D=|\Gamma(i)|,
\]
\[
 \delta=\Pr(\exists j\in\Gamma(i):c_{ij}>0,\ X_j>d\mid X_i=d),
 \qquad A=\delta+D/k .
\]
Here $B\ge1$ is fixed, $k\to\infty$ and $A\to0$. Assume distinct
score directions. Write $h_c=\sqrt{(1-c)/(1+c)}$. Uniformly for
positive exceptional edges $d h_c\to\infty$ because
$\bar\Phi(dh_c)\le\delta$. There is no degree restriction.

**H1.** There are constants $C,c>0$ depending only on $b$ such that
for $L\ge B$ and $S_i=\{j\in\Gamma(i):z_{ij}\ge L\}$,
\[
 \Pr(\exists j\in S_i:Y_j>d\mid X_i=d)
 \ \le\ k\Pr(X_i>d,\ \exists j\in S_i:Y_j>d)
 \ \le\ C e^{-cL} A+o_B(A).                                      \tag{H1}
\]
The remainder is uniform in $L$, and the same bounds hold with a
larger $A=o(1)$ on the right. The first inequality is monotonicity in
the pin, since each regression coefficient $bc_{ij}$ is nonnegative.
The last expression is interpreted as zero on indices with $D=0$.
This controls a union. The sum of the individual pair tails can count
many labels together.

The proof increases the noise correlation and uses part of the resulting
increase in the neighbor's score to move its input toward the Gaussian
origin. To control the number of preimages, we first discard pairs with
a nearby exceptional competitor at either end. After the move, all
possible target labels for a given source are pairwise weak. The
argument uses no tree structure.

## Conditional estimates

We recall the Gaussian event bound used below. On standard Gaussian
inputs with cross covariance $aI$, $0\le a<1$, events of marginal
probabilities $p,q$ have joint probability at most $(pq)^{1/(1+a)}$.
Indeed put $h=1/(1+a)$, and for smooth functions $f,g$ bounded above and
away from zero with bounded derivatives let $F,G$ be their Ornstein–Uhlenbeck evolutions at
time $t$ (noise correlation $e^{-t}$). Differentiate
$E[F(X)^h G(Y)^h]$ and integrate by parts in the joint Gaussian law.
The derivative is
\[
 h^2 a E[F(X)^h G(Y)^h
           |\nabla\log F(X)-\nabla\log G(Y)|^2]\ge0 .
\]
Here the two diagonal terms have coefficient $h(1-h)=ah^2$.
Pass to infinite time, then approximate indicators by bounded positive
smooth functions. This bound also applies when either event uses
additional independent randomness, by adjoining extra Gaussian
coordinates with unused partners.

We will use the same calculation at $a=1/3$ with
$f=g=|P|^{4/3}$. By approximation, for bounded $P$ it gives
$\|T_{1/\sqrt3}P\|_2^2=E[P(X)P(Y)]\le\|P\|_{4/3}^2$, where
$T_s$ denotes Gaussian smoothing at correlation $s$. Duality gives
$\|T_{1/\sqrt3}P\|_4\le\|P\|_2$. Inverting the smoothing on degrees
up to $n$ costs at most $3^{n/2}$ in second norm, since it acts
by $3^{-m/2}$ on Hermite degree $m$.

Put $x=d+u/d$, $u\ge0$. Conditional on $X_i=x$, the scalar $Y_i$
has the form $d+v/d$ with
\[
 v=bu-(1-b)d^2+\sigma_b d Z,\qquad
 \sigma_b=\sqrt{1-b^2},\qquad Z\sim N(0,1).
\]
Given this scalar, each positive exceptional neighbor must exceed
the following threshold in its standardized transverse coordinate,
\[
 d h_{c_{ij}}-\frac{c_{ij}}{1+c_{ij}}\frac{v}{d h_{c_{ij}}}.
\]
Thus (E4) bounds the conditional union by $\delta e^{v_+}$.
Negative neighbors together cost at most $D/k$ after averaging over
$Z$, by their nonpositive regression on $X_i$. Consequently
\[
 \Pr(\exists j\in\Gamma(i):Y_j>d\mid X_i=x)
 \le A\left(1+e^{bu-(1-b)^2d^2/2}\right).                       \tag{H2}
\]
This follows from $e^{v_+}\le1+e^v$. The scaled density
$k\phi(x)/d\le C e^{-u}$ gives a total $O_b(A)$ upon integration.
For positive hits the part with $x>(1+\eta)d$ or $|Z|>\eta d$
is $o(A)$ for every fixed $\eta>0$. For the latter restriction retain
the Gaussian tail on the constant one in the preceding expectation.
The estimates also hold for any other fixed noise correlation in
$[0,1)$, with its own constants.

Call a high label ($X_i>d$) isolated at margin $H$ if every
$\Gamma(i)$ neighbor is at most $d-4H/d$. For $0\le H\le d^2/16$
the conditional probability of failure at $X_i=x\ge d$ is at most
$CAe^{8H+u}$, by (E4) with shift parameter $4H+u/2$ for positive
neighbors and the normal hazard bound for the rest. In fact the
extra standardized shift is at most
$4H/((1+c_{ij})d h_{c_{ij}})$ for the positive edges.

## Discarding nonisolated endpoints

For each fixed $a\in[b,1)$ we may couple the transverse parts of
$X,Y$ at correlation $a$ while keeping the scalar law above.
For $a\ne b$ this is a construction for each $i$ separately.
The probability of a hit given $X_i=x$ is unchanged. The event bound
with exponent weakened to any fixed $1/2<h<1/(1+a)$ gives, after summing over $i$ and integrating $u$,
\[
 \sum_i\Pr(X_i>d,\ i\text{ fails isolation},\
                 \exists j\in\Gamma(i):Y_j>d)
 \le C_{a,b} A^{2h} e^{8H}.                                     \tag{H3}
\]
Indeed the two events after the scalar pin use the two transverse
inputs and the second uses $Z$ as well. The integral of $e^{-u+hu}(1+e^{bu})^h$ is finite by $h(1+b)<1$.

The largest size $N(X)$ of a set of high labels pairwise weak
($|z_{ij}|\le B$) has bounded moments of each fixed order, with
constants depending on $B$ and the order. For an integer $q$, count
ordered $q$-tuples of such labels. Their probability per tuple is
$O_{q,B}(k^{-q})$. Indeed their covariance has spectrum
$1+O_q(B/d^2)$, so bound the joint density by a constant times the
product of normal densities of variance $1+C_q B/d^2$ and apply the
normal tail ratio. This controls the falling factorial of $N(X)$,
and hence each fixed power.

Take $b'=(1+b)/2$. For all $H\le \epsilon\log(1/A)$ with $\epsilon>0$
sufficiently small depending only on $b$, (H3) is $O_b(A^{1+\xi})$
for some $\xi>0$, both at $a=b$ and at $a=b'$. Omitting indices with $D=0$, we have
$A\ge1/k$ and can ensure $H\le d^2/16$. In the genuine law $a=b$, reversal of columns
in (H3) bounds the probability that **any** hit has a nonisolated
target by $O_b(A^{1+\xi})$. Its total cost counting source labels
is $o_B(A)$. Indeed nonisolated sources are already covered by
(H3), and isolated ones number at most $N(X)$, so use Hölder with
a sufficiently large fixed moment.

We may therefore restrict to target labels isolated at margin $H$.
This property and the existence of the hit use only $Y$ after fixing
$X_i=x$. Change the transverse correlation to $a=b'$ for each
source, then impose isolation of the source at the same margin by
(H3) once more. Restrict also to $x\le(1+\eta)d$, $|Z|\le\eta d$
using (H2). The total discarded cost is $o_B(A)$, uniformly for the
allowed margins.

## Moving a hit

Fix the source $i$ and use independent standard Gaussians $x,Z$
in one dimension and $W,V$ in $t_i^\perp$. The preceding coupling with transverse correlation $b'$ is
\[
 X=xt_i+b'W+\sigma_{b'}V,\qquad
 Y=(bx+\sigma_b Z)t_i+W .
\]
Let $y=bx+\sigma_b Z$, $y'=b'x+\sigma_{b'}Z$.
Choose $\eta>0$ small enough depending only on $b$ that on the
restricted range $y\le(1-\gamma)d$ and $y'-y\ge\gamma d$ with
$\gamma=(1-b)/4$. For an isolated high target $j\in S_i$ put
\[
 v_j=\frac{t_j-c_{ij}t_i}{\sqrt{1-c_{ij}^2}},\qquad
 W'=W-\frac Hd v_j,\qquad
 X'=xt_i+b'W'+\sigma_{b'}V,\qquad Y'=y't_i+W'.
\]
We use the transformation only for $H\le\gamma z_{ij}$. Then
\[
 X'_i=x>d,\qquad
 Y'_j-Y_j=c_{ij}(y'-y)-\sqrt{1-c_{ij}^2}\,H/d\ge0 .
\]
The source remains isolated at margin zero because $|X'_l-X_l|\le H/d$
for all $l$. Moreover $W\cdot v_j\ge\gamma d$ by $Y_j>d$ and the
bound on $y$. In the independent coordinates the translation has
unit Jacobian and the density at the image divided by that at the
source is
\[
 \exp((H/d)W\cdot v_j-H^2/(2d^2))\ge \exp(\gamma H/2),
\]
reducing $\epsilon$ if necessary. The image is measured using the
standard product law of $x,Z,W',V$. Its output $(X',Y')$ has the
genuine Gaussian law with correlation $b'$ for **every** $i$.
The change of the scalar noise deviation is thus already included.
In particular $Z=(Y'_i-b'X'_i)/\sigma_{b'}$ is recovered exactly.

For any chosen subset of target edges with a common $H$, take the
sum of the image indicators over the corresponding ordered pairs.
For each fixed $i,j$ the transformation is injective. For a fixed
$i$ and output point with possible targets $j,l$, the two original
$Y$ vectors have the same scalar $y$ and differ by at most $2H/d$
in norm. Hence $j,l$ must be weak to each other, since otherwise
isolation of $j$ contradicts the other preimage having $Y_l>d$.
This also holds for $H=0$. Thus the total multiplicity $M$ satisfies
\[
 M\le N(X')N(Y'),\qquad
 \Pr(M>0)\le C_b A.                                               \tag{H4}
\]
The first bound uses isolation at the source in the output, and the
second follows by (H2) at $b'$ summed over sources. The sum over
sources of the probabilities remaining after discards is bounded by
the sum of the ordered-pair probabilities, at most $e^{-\gamma H/2} E M$.
This estimate pays for multiplicity under the new law only.

## Two ranges of the scaled correlation

Write $a_0=\log(1/A)\le\log k$ and fix a sufficiently small absolute
constant $\kappa>0$. For $z_{ij}\ge\kappa a_0$ take
$H=\epsilon\kappa a_0$ with $\epsilon\le\gamma$. By (H4) and Hölder,
$E M\le C_{q,B} A^{1-1/q}$ for each fixed $q>1$. Choose
$1/q<\gamma\epsilon\kappa/2$ to obtain $o_B(A)$ after the density
gain.

For $L\le z_{ij}<\kappa a_0$ take $H=\epsilon L$. We can count the
additional images for a single source by pairs. Conditional on
$X'_i=x\in[d,(1+\eta)d]$, the two distinct possible targets $j,l$
have Gaussian scores with means at most $2\kappa a_0/d$, variances
at most one and covariance
\[
 c_{jl}-(b')^2 c_{ij}c_{il}\le B/d^2 .
\]
Thus, before imposing any image conditions, the chance of both scores
exceeding $d$ is at most
$C_B k^{-2} e^{C\kappa a_0}$ for an absolute $C$. To see this,
standardize both marginals. Their variances are bounded below by
$1/2$ for small $\kappa$, and their thresholds are at least
$d-2\kappa a_0/d$. Increase the standardized correlation to
$2B/d^2$ by the nonnegative bivariate upper-tail derivative
(the bivariate density). The resulting joint density is bounded by
a constant times the product of normals of variance $1+2B/d^2$.
The stated estimate follows by the normal tail ratio.

Sum over at most $D^2$ pairs per source and integrate over
$X'_i>d$ in the indicated range. The sum over sources of the
probabilities of having at least one target is $O_b(A)$ by (H2),
so
\[
 E M\le C_b A+C_B(D/k)^2 e^{C\kappa a_0}
       \le C_b A+o_B(A)
\]
for $C\kappa<1$. Multiplication by $e^{-\gamma\epsilon L/2}$ and
addition of the discarded costs proves (H1).

For thresholds $x=d+u/d\ge d/2$, the conditional positive hit with
both thresholds $x$ is bounded by the right side of (H1) times
$e^{2u_-}$ by (E4) with correlations $bc_{ij}$. A common lower
threshold also suffices for distinct heights in the unconditional
event. In fact for a symmetric collection of allowed pairs, event
probability is bounded by counting the smaller of the two realized
heights once per possible source in either column. Thus if
$J_b(x)=\Pr(\exists j\in S_i:Y_j>x\mid X_i=x)$,
\[
 \Pr(\exists i\in[k],\ j\in S_i:X_i>x,\ Y_j>x)
 \ \le\ 2k\int_x^\infty \phi(t)J_b(t)\,dt
 \ \le\ 2k\bar\Phi(x)J_b(x).                                     \tag{H5}
\]
The last step uses monotonicity of the simultaneous threshold after regression.

## Transport from a lower threshold

**H6.** Under the same assumptions, for each fixed $p>0$ there is
an absolute $c>0$ such that uniformly for $L\ge B$,
\[
 \frac1k\sum_{j\in S_i} z_{ij}^p
       \le C_p e^{-cL}\delta+o_{B,p}(\delta).                    \tag{H6}
\]
If there are no positive exceptional entries take both sides zero.
The scale here uses only the one-column hit probability.

First, the fixed moments of $|z_{ij}|$ are bounded. For completeness
the tensor test of [EC, (E12)](TRANSITIVE_CLUSTERS.md) works here
with isolated high labels in place of winners. Fix $n\ge1$ and a
symmetric tensor $V$ of degree $n$ and norm one. Its normalized
Hermite polynomial $P_V$ has second moment one and conditional mean
$h_n(x)\langle V,t_j^{\otimes n}\rangle$ given $X_j=x$,
where $h_n$ is the orthonormal probabilists' Hermite polynomial.
This follows by expanding in product Hermites in coordinates with
first axis $t_j$. On $[d,d+1/d]$ we have $|h_n(x)|\gtrsim_n d^n$.
The conditional polynomial has degree at most $n$, hence fourth
norm at most $3^{n/2}$ times second norm by Gaussian
hypercontractivity. The conditional probability of failing isolation
at margin zero is $O(A)$, so by Cauchy–Schwarz at least half the
conditional second moment remains on isolation. Sum over labels,
using the moment bound on $N(X)$ and hypercontractivity again,
to obtain
\[
 \frac1k\sum_j |\langle V,(dt_j)^{\otimes n}\rangle|^2
       \lesssim_n E[N(X)P_V(X)^2]\le C_{n,B}.
\]
Thus $\|k^{-1}\sum_j(dt_j)^{\otimes n}\|^2\le C_{n,B}$ by duality.
For even $n$ this squared norm is the row average of $|z_{ij}|^n$
including the diagonal, by transitivity.

For $c_{ij}>2/3$ restrict to $X_j\in[d,d+1/d]$ and require
every other positive exceptional neighbor of $i$ to be at most $d$.
The extra restriction has conditional failure probability $o(1)$.
Positive exceptional neighbors of $j$ cost at most $e\delta$ by (E4),
and all other labels under consideration cost $C_B D/k$ together
by the marginal tails given $X_j$. Also $X_i>3d/5$ with conditional
probability $1-o(1)$. The events with all three restrictions are disjoint over $j$.
Hence the fraction of labels with $c_{ij}>2/3$ is
$O(\bar\Phi(3d/5))=k^{-9/25+o(1)}$. If present, one such edge gives
$\delta\ge\bar\Phi(d/\sqrt5)=k^{-1/5+o(1)}$. Their total contribution
to (H6) is therefore $o(\delta)$, even after multiplying the fraction
by $d^{2p}$.

For $z\ge B$ let $P_z$ be the fraction of the $k$ labels with
$j\in\Gamma(i)$, $z_{ij}\ge z$ and $0<c_{ij}\le 2/3$. Put
$y=d-M/d$. For any such $j$ restrict to $X_j\in[y,y+1/d]$, require
all the other labels counted by $P_z$ to be at most $y$, and require
\[
                  X_i\le d-\frac{M}{d c_{ij}} .
\]
These events are disjoint. Replacing $X_i$ by $d$ with the
transverse vector fixed raises $X_j$ by at least $M/d$, so their
union has probability at most $\delta$. Indeed the transformed
sample has precisely the conditional law at $X_i=d$.

Take first $M=0$, then
$M=\tfrac1{100}\min(z,\log(1/\delta))$ when $P_z>0$.
In both cases the condition on $X_i$ fails with probability $o(1)$
given the indicated $X_j$, by $M\le z/100$ and $c_{ij}\le2/3$.
Omit any label with $c_{jl}=-1$ since it cannot hit.
For the remaining labels with $c_{jl}\le B/d^2$ the conditional
union costs at most $C_B e^M P_z$, since the standardized thresholds
are at least $y-O_B(1/d)$. For the positive exceptional neighbors
of $j$ the total cost is at most $e^{2(M+1)}\delta$ by (E4).
Indeed their thresholds are at least
$d h_{c_{jl}}-(M+1)/(d h_{c_{jl}})$.
When $M=0$ these costs are $o(1)$ since $P_z\le D/k$, giving
$P_z\le C\delta$ by the disjoint events. This in turn makes both
costs $o(1)$ for the second choice of $M$. The interval for $X_j$
has probability at least $c e^{M/2}/k$ by the Gaussian density
and $M\le d^2/100$. We conclude that
\[
 P_z\le C\delta\exp\left(-\tfrac1{200}
                       \min(z,\log(1/\delta))\right).
\]
Integrating the tail up to $\log(1/\delta)$ gives the first term
of (H6), for instance with $c=1/400$. Above that point the fraction
is $O(\delta^{1+1/200})$. Apply Hölder with the bounded even moment
of any fixed order greater than $201p$ to get $o_{B,p}(\delta)$.
This proves (H6).

For a signed consequence put
$m^2=k^{-1}\sum_{j\ne i,\, |z_{ij}|\le B} z_{ij}^2$.
For each odd integer $n\ge3$ the row sum of $z_{ij}^n$ including
the diagonal is nonnegative, by the tensor Gram identity and
transitivity. Hence
\[
 k^{-1}\sum_{c_{ij}<0}|z_{ij}|^n
       \le B^{n-2}m^2+C_{n,B}\delta+d^{2n}/k.                     \tag{H7}
\]
The diagonal term must be retained unless it is negligible on the
scale of comparison. For example, if $D\ge k^\nu$ for fixed $\nu>0$
then $d^{2n}/k=o(A)$. In that case the absolute moment of any fixed
order $p>0$ on $|z_{ij}|\ge L>B$ is bounded by
$C_{n,B} L^{p-n}(m^2+A)$ for any odd $n>\max(2,p)$, by (H6)–(H7).

These are internal analytic estimates for Gaussian scores. They do
not by themselves compare agreement of winners or nonlinear rules.
