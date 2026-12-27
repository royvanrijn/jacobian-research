# A sharp three-label cost on circles and a finite-noise balance inequality

Let \(F,G\) be arbitrary measurable three-colorings of the circle in
turns, with width vectors \(p,q\). Put \(m=\min_i(p_i,q_i)\),
\(\delta=p-q,\ v=|\delta|\) (Euclidean). Define
\[
 D_\ell=\int_{-\ell}^\ell\int_{\mathbb T}
                  1_{\{F(x)\ne G(x+t)\}}\,dx\,dt,\qquad 0<\ell\le1/2.
\]
Let \(D_\ell^*\) be \(2\ell\) minus the sum of the three independently
centered arc pairings. In particular \(D_\ell\ge D_\ell^*\) by
[Christ and Iliopoulou, Theorem 1.1](https://arxiv.org/abs/1808.08368)
on the compact connected group \(\mathbb T\), with the third set the
centered box. The scalar extremizers can overlap across labels.

**EAB1.** If \(m\ge2\ell\) and \(v\le .45\ell\), then
\[
              D_\ell\ \ge\ 3\ell^2+v^2/3=D_\ell^*+v^2/12.       \tag{1}
\]
The bound is attained by consecutive arcs. There is no restriction
on the topology of either input. For larger increments EAB3 gives
a price inequality with a correction through \(v=1.55\ell\) when
\(m\ge5\ell\). EAB4 gives a finite-noise version of the sharp
coefficient used in [UQ1 and UQ5](THREE_CELL_UNIFORM_QUADRATIC_STABILITY.md).
It does not require the maximizer classification or small width
tolerance in [BC1](THREE_CELL_ANGULAR_BOX_CUT_RIGIDITY.md).

## EAB1. A price certificate using three intervals

For the proofs through EAB3 divide all lengths, including \(p,q,v\),
by \(\ell\), and costs by \(\ell^2\). The circumference is now
\(L=1/\ell\), with Lebesgue measure. Write \(D\) for the scaled
disagreement. When all widths are at least 2 and \(|\delta_i|\le2\),
direct integration gives
\[
 D=\sum_i D_i,\quad D_i=p_i+q_i-\int F_i(K*G_i)
       =1+\delta_i^2/4+E_i,\qquad E_i\ge0,                     \tag{2}
\]
where the subscripts on colorings denote indicator functions and
\(K=1_{[-1,1]}\). Indeed the centered single-label cost integrates
\(\max(|t|,|\delta_i|/2)\) over the box. For consecutive arcs
choose the relative displacements of the three corresponding
endpoints to sum to zero. Their successive differences are the
width differences up to sign, so their squares sum to \(v^2/3\).
For \(v\le .45\) each displacement has magnitude below one.
The three mismatch strips at each shift have disjoint interiors
since the boundary motions have magnitude below two and each
width is at least two. This gives the asserted attainment.

Use price \(\lambda=2\delta/3\) and the functional \(D-\lambda\cdot\delta\).
Suppose for now there are three marks, one per color, such that
both colorings equal that color within distance \(1/2\) of its mark.
On a positively oriented gap from mark \(i\) to \(j\), integrate
the vector difference \(F(x-t/2)-G(x+t/2)\) using indicator vectors.
The integral equals the unshifted difference on the gap plus
\(t(e_i-e_j)\), by the constant end pieces. Put
\(d=(\lambda_i-\lambda_j)/2\). Test this vector against
\[
 b_i(t)=\tfrac12\operatorname{sgn}(t+d),\quad b_j(t)=-b_i(t),
 \quad b_k(t)=(\lambda_k-(\lambda_i+\lambda_j)/2)/2
\]
for the remaining color \(k\). The oscillation is at most one, so
the test is bounded by the integrated disagreement. Integrating
in \(t\), the price vector is \(\lambda\) modulo constants, and
the boundary term gives \(1-d^2\). Summing over the three gaps gives
\[
            D-\lambda\cdot\delta\ge3-3|\lambda|^2/4 .           \tag{3}
\]
Prices may be fixed in advance, independently of the actual widths
after recoloring. We only need \(|d|\le1,\ |b_k|\le1/2\).

## EAB2. Paying for the intervals

If \(\sum E_i\ge v^2/12\) we are done. Otherwise set \(E=v^2/12\).
Work separately for each color, calling the larger of its two sets
\(f\) and the smaller \(g\), also denoting their indicators this way.
Write \(P\ge Q\) for their lengths, \(c=1-(P-Q)/2\ge .81\)
since \(|\delta_i|\le\sqrt{2/3}\,v\). Put \(V=K*g\), choose a
maximum as the mark and write \(M=\max V=2-e\). We have
\[
 \begin{split}
 \Delta(t)&=(2-t)(Q-t)-\int(V-t)_+,\\
 E_i&=\Delta(c)+\int\big((V-c)_+-f(V-c)\big),\\
 \Delta(c)&\ge c\,e(Q-2+e)/(2-e).                            \tag{4}
 \end{split}
\]
For the last assertion, \(M\le c\) would give \(\Delta(c)\ge1\).
If \(n=\min V\ge c\) then \(\Delta(c)=c(L-Q-2+c)\ge2c\).
Both contradict \(E_i<E\). On \([n,M]\), \(\Delta\) is concave.
Indeed \(V\) is 1-Lipschitz by sliding the box. Each intermediate
level interval of length \(s\) has preimage of length at least
\(2s\) by following the two paths from a minimum to a maximum.
This makes the derivative \(2t-Q-2+|\{V>t\}|\) nonincreasing.
At \(n\) we have \(\Delta(n)\ge2n\), at \(M\) we have
\(\Delta(M)=e(Q-2+e)\). The chord gives
\(\Delta(c)\ge c\min(2,\Delta(M)/M)\), proving (4).

Set \(R_i=E_i-.81 e^2/2\ge0\). Center coordinates at the mark.
Since \(V(x)-c\ge1-e-|x|\), the missing length of \(f\) on
\([-1,1]\) is at most \(b=2e+2\sqrt{R_i}\), and on either half
at most \(e+\sqrt{2R_i}\). Indeed the integral of
\((1-e-|x|)_+\) on the missing part is at most \(R_i\).
Filling from the outer ends minimizes this integral.

The two slices thus have total missing length at most \(e+b\)
there. Distinct marks have separation at least \(1.5\).
Otherwise their unit neighborhoods overlap by more than \(1/2\)
on each slice. The two missing lengths summed over both marks
and slices must then exceed one. But
\[
 e+b\le\sqrt{(18/.81+4)E_i},\qquad
             2(18/.81+4)E<1 .
\]
Consequently the central half-radius patches at the other marks
never change the interior of this unit neighborhood.

At each mark first fill the central patch of \(f\) with the marked
color. Every changed point sees at least \(1.5-e\) of that color
in the opposite box. Then fill the patch of \(g\). Each such point
sees the entire filled patch and at least the adjacent half-unit
wing on its own side, hence at least \(1.5-e-\sqrt{2R_i}\) of
the color. The decrease of disagreement per changed length in
either step is at least
\[
 1-2e-2\sqrt{2R_i}\ge1-2\sqrt{2(1+1/.81)E}
                  >2\sqrt2\,v/3\ge\operatorname{osc}\lambda .
\]
Thus the priced functional cannot increase. Apply (3) after all
changes and use the original \(\lambda=2\delta/3\) to prove (1).
The auxiliary changes need preserve neither quota.

## EAB3. A second comparison by level sets

Here take **any** zero-sum price with \(\operatorname{osc}\lambda\le1\).
Write \(a_{ij}=1+(\lambda_j-\lambda_i)/2\) for distinct colors,
\(B_{ij}=a_{ij}a_{ji}\), \(T=\max_{i,j}(\lambda_i-\lambda_j)^2/4\).
If \(p_i\ge4+3\lambda_i\) for all colors, then
\[
 D-\lambda\cdot\delta\ge
             3-3|\lambda|^2/4-2T^2/(1+T).                    \tag{5}
\]
One can instead exchange slices and negate prices. No small
increment hypothesis is needed in (5).

On \(F_i\) set \(W(x)=\sum_{j\ne i}a_{ij}(K*G_j)(x)\).
Its integral is the left side of (5). For points of colors \(i,j\)
at distance \(s\),
\[
                     W(x)/a_{ij}+W(y)/a_{ji}\ge 2-s .
\]
On the common part of their boxes either endpoint color contributes
one. The third contributes at least
\((1/a_{ij}+1/a_{ji})/2\ge1\).

Write \(b_i=\inf_{F_i}W\). At level \(u>0\) each color has points
with \(W<b_i+u\), called good points. The closures of these sets
for colors \(i,j\) are separated by at least
\[
 d_{ij}=[2-2u/B_{ij}-b_i/a_{ij}-b_j/a_{ji}]_+ .
\]
The length outside the good sets is at least the minimum cost of a
closed walk through the three colors with these edge lengths. To
see this, replace the distances by shortest-path distances and
identify colors at zero distance. The resulting compact sets of
different classes are positively separated. Traversing the circle
between successive classes crosses complementary gaps of at least
their distances, with only finitely many changes. Shortcut this
walk in the metric and expand the shortest paths. For three colors
the minimum is the smaller of the triangle sum and twice the sum
of the two shortest edges. Repetitions therefore matter.

Replacing the \(b_i\) by zero increases the integrated minimum by
at most
\[
 2\sum_i b_i\sum_{j\ne i} B_{ij}/a_{ij}=\sum_i b_i(4+3\lambda_i).
\]
Indeed each edge is used at most twice in a minimizing walk and
vanishes above \(B_{ij}\). This expense is paid by \(\sum_i p_i b_i\)
in the layer integral for \(W\). With zero offsets the integrated
triangle sum is \(\sum_{i<j} B_{ij}=3-3|\lambda|^2/4\). Its excess
over the integrated minimum is at most
\[
 \int_0^1 [2(1-u)-4(1-u/(1-T))_+]_+\,du=2T^2/(1+T),
\]
by bounding the longest edge above and the other two below.
This proves (5).

Take \(\lambda=2\beta\delta/3\). For \(m\ge5,\ v\le z\) and
\(\tau=2\beta^2 z^2/9\le1/4,\ (2\beta-1)z\le1,\ 1/2\le\beta\le1\),
(2) and (5) give
\[
 D-D^*\ge\frac{v^2}{12}
 \left[1-4(1-\beta)^2-\frac{24\tau^2}{(1+\tau)z^2}\right].     \tag{6}
\]
Here \(z\le2\) is understood. We used \(T\le2\beta^2 v^2/9\)
and monotonicity after division by \(v^2\). The last row of the
checker has \(z=1.55,\ \beta=.68\), retaining over one tenth
of the sharp correction.

## EAB4. A finite-noise price for transporting balance

Return to turns. Let \(k\) be a continuous even nonnegative kernel
decreasing on \([0,1/2]\), and \(P\) the mean of the independently
centered self agreements at \(p,q\) minus the actual cross agreement.
For every \(v\),
\[
 P\ge \sum_i\int_0^{|\delta_i|/2} (|\delta_i|-2t)k(t)\,dt
       +\frac{v^2}{12}[k(v/.45)-k(m/2)]_+.                    \tag{7}
\]
Extend \(k\) constantly beyond \(1/2\) in this formula. Indeed
the independent part is half the kernel energy of each difference
of centered indicators. Its two same-sign pieces have length
\(|\delta_i|/2\) each. Keep their two self terms. For the loss
from independent alignment integrate (1) against \(-dk(\ell)\)
from \(v/.45\) to \(m/2\) when ordered. Outside that band one
can also integrate (6) on eligible boxes. The constant layer has
zero alignment loss.

Fix \(0<w\le1\) and define
\[
 C=\frac{k(w/2)}4+\frac{[k(w/.45)-k(m/2)]_+}{12},\qquad
 A=w k(w/2)/4 .
\]
Then whenever \(C>0,\ |b|\le A\),
\[
                   P\ge b\cdot\delta-|b|^2/(4C).              \tag{8}
\]
For \(v\le w\) use \(P\ge Cv^2\). For \(v>w\) scale \(\delta\)
down to length \(w\) in the first term of (7). Each summand is
convex in the absolute increment and vanishes at zero, giving
\(P\ge Av\). Thus (8) needs **no bound on the actual increment**.
For \(k(t)=e^{a\cos(2\pi t)}/I_0(a)\), \(C/k(0)\to1/3\) as
\(a\to\infty,\ w\sqrt a\to0,\ m\sqrt a\to\infty\).

In the notation of [UQ1](THREE_CELL_UNIFORM_QUADRATIC_STABILITY.md),
choose any bounded antisymmetric vector field \(b(R,S)\) satisfying
the cap in (8) for symmetric choices of \(w\) on each radial pair.
Use the conditional angular kernel with \(a=rRS/(1-r^2)\).
Set \(J(R)=\mathbb E[b(R,S)\mid R]\). For every balanced planar
partition and any constant vector \(c\), the disagreement excess
over the tripod satisfies
\[
 N(A_{\rm part})-N(T)\ge
 \int [2(J(R)-c)\cdot z_R-H_R]\,d\mu(R)
             -\iint |b|^2/(4C)\,d\omega .                     \tag{9}
\]
This follows by symmetry, \(\int z_R\,d\mu=0\) and polarization.
One can use any certified lower bound on \(m\), including zero.
The open task is to dominate the self gain \(H_R\) after optimizing
the field. In a core with a missing color the extra term in (7)
can vanish even for positive increments. An angular comparison alone
does not settle that case.

## EAB5. Directed tests on finite-amplitude obstructions

The table lower bounds the loss from independent alignment, uniformly
in the angular realization of each **specified** profile.

| \(r\) | Annuli | Lower bound | Previously certified aligned gain upper |
| --- | ---: | ---: | ---: |
| .963 | 54 | \(8.575\cdot10^{-6}\) | \(1.612\cdot10^{-7}\) |
| .9613 | 140 | \(5.347\cdot10^{-6}\) | \(1.550\cdot10^{-8}\) |
| .995 | 158 | \(3.564\cdot10^{-5}\) | \(7.604\cdot10^{-5}\) |

The first two [finite-amplitude witnesses](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md)
are excluded by this comparison alone. The third already has a
[separate exclusion ST15](THREE_CELL_BOX_SHAPE_ANGULAR_EXTRACTION.md).
Its aligned excess exceeds \(7.5227\cdot10^{-5}\) by
[OH5](THREE_CELL_PAIR_KERNEL_ONE_HOT_OBSTRUCTION.md). The present
certificate falls short there. The methods spend overlapping parts
of the angular kernel and the bounds cannot simply be added.

Use \(t=R^2/2,\ s=S^2/2,\ d=1-r^2,\ a=2r\sqrt{ts}/d\).
Apply (1) on its band, then (6) in increasing order of \(z\),
each time omitting box radii already used. For a retained interval
of box radii let \(c>e\) be the cosines at its left and right ends.
The raw radial integrand apart from the certified fraction of
\(v^2/(12d)\) is
\[
 \exp(-(t+s)/d+ca)\,(1-\exp(-(c-e)a)).
\]
On each rectangle use the minimum \(a\) in the last factor and
Jensen with uniform area for the first exponential, using the exact
means of \(t,s,\sqrt t,\sqrt s\). Drop the last unbounded annulus.
The first two profiles use whole annuli, the last bisects each finite
annulus in \(t\). Count both orders. The checker uses Arb enclosures
and exact rational checks on the prices and quotas.

[Checker](check_three_cell_exact_angular_box.py) ·
[54 annuli](three_cell_equal_pair_aligned_inputs.json) ·
[140 annuli](three_cell_equal_pair_aligned_refined_inputs.json) ·
[158 annuli](three_cell_signed_two_mode_no_go_995.json)

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_exact_angular_box.py
~~~

## EAB6. Sharing prices across a graph of circles

There is a specific obstruction to using (9) alone.
[AK2–AK3](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md) give a balanced
profile on which even the exact sum of separately optimized angular
pairings beats the tripod. In particular no choice of the field in
(9) proves the global result. The following comparison uses the same
coloring at a vertex for **all** its incident edges. It will recover
a strictly positive part of the lost comparison on that obstruction.

Use a finite connected graph with at least two vertices, edge weights
\(w_e>0\), one circle per vertex and one even probability density
\(K_e\) per edge supported in \([-l,l]\), \(0<l<1/6\). Denote by
\(D_e\) the disagreement averaged with this density. Orient each
edge \(e=uv\) arbitrarily, and use outflow minus inflow for divergence.
Write \(p_u\) for the width vector at vertex \(u\). Choose zero-sum
edge prices \(\lambda_e\) with oscillation at most one. Require, for
each color \(k\), numbers \(c_{e,k}\) with
\[
 |c_{e,k}|\le1/2,\qquad
 \operatorname{div}(w c_{\cdot,k})
       =\operatorname{div}(3w\lambda_{\cdot,k}/2).             \tag{10}
\]
Only the divergence must match. Put
\(g_e(d)=\int|t+d|K_e(t)\,dt\). For each unordered pair \(i,j\)
choose \(d_{e,ij}\) solving \(g'_e(d)=\lambda_{e,i}-\lambda_{e,j}\),
negating it on reversal. Such choices exist in \([-l,l]\). Set
\[
 B=\sum_{e=uv}w_e\left[
 \lambda_e\cdot(p_u-p_v)+\sum_{i<j}
 \big(g_e(d_{e,ij})-d_{e,ij}g'_e(d_{e,ij})\big)\right].
\]
Then \(\sum_e w_e D_e\ge B\) under (11) and (12) below, or the stronger size test specified after (12).

Pick a root \(o\) and a positive-length walk from \(o\) to each
vertex \(u\), including a return walk to \(o\). Let \(b_u>0\) be
a lower bound on the convolution density of the steps of that walk
throughout \([-3l/2,3l/2]\), and set
\[
 Q=\sum_u b_u^{-1}\sum_{e\ {\rm on\ walk\ to}\ u}1/w_e,\quad
 M=\max_e\|K_e\|_\infty,\quad m_o=\min_i p_{o,i}.
\]
Count steps with multiplicity. Require \(m_o>0\) and
\[
             Q\max(B,0)< m_o\min(l,1/(4M)).                   \tag{11}
\]

**Proof.** Suppose the cost is below \(B\). Follow each walk from a
uniform point with independent angular steps. The probability of a
different final color is at most the sum of its edge disagreements.
Thus for each initial color \(i\) there is a point of that color
on the root circle for which the **sum over vertices** of missing
lengths of \(i\) within distance \(3l/2\) is below \(\min(l,1/(4M))\),
by integrating over the root points of color \(i\) and using (11).
Two such marks are more than \(l\) apart by overlap on the root.

Make every circle pure in the corresponding color within \(l/2\)
of each mark. During this operation count a change against each
incident edge at the time its vertex is processed. Other marks
could affect the \(3l/2\) neighborhood, so we verify separation
more precisely. For any one vertex the overlap of two neighborhoods
has length below \(2l\). Summing over the at least two vertices
shows that the overlap length itself is below \(l\). Hence marks
are more than \(2l\) apart. Every changed point therefore sees
at least \(3/4\) of its desired color in every incident kernel.
The cost decreases by at least half the weighted degree per changed
length. By (10), each coordinate of \(\operatorname{div}(w\lambda)\)
is at most one third of the weighted degree in absolute value.
For the following application we require the slightly stronger test
\[
 \operatorname{osc}(\operatorname{div}(w\lambda)_u)
                    \le \tfrac12\sum_{e\ni u} w_e.              \tag{12}
\]
With this additional hypothesis the cost minus the linear width
term cannot increase. Equivalently one can omit (12) throughout by
replacing \(1/(4M)\) in (11) by \(1/(6M)\), since the saving is then
at least two thirds of the degree.

Use the three marked gaps as in EAB1. On a gap \(i\) to \(j\) use
test entries \(\pm\operatorname{sgn}(t+d_{e,ij})/2\) and the constant
\(c_{e,k}\) on the third color. Integration of the boundary term gives
\(g_e(d)-dg'_e(d)\). The mean test has the desired price difference
between \(i,j\). Modulo constants its only error is
\(c_{e,k}-3\lambda_{e,k}/2\) on the third color. Its contribution
to the sum over edges vanishes by (10), since the amount of color
\(k\) on this gap at vertex \(u\) is **the same for every incident
edge**. The resulting lower bound contradicts the strict failure
before recoloring. This proves the assertion with (11) and (12),
or with the strengthened (11) alone.

## EAB7. An exact common optimizer and a strict three-circle test

Suppose \(p_u=(x_u,(1-x_u)/2,(1-x_u)/2)\). Write
\(d_e=(x_u-x_v)/2,\ s_e=g'_e(d_e)\) on \(e=uv\). If a flow \(c\)
with \(|c_e|\le1/2\) satisfies \(\operatorname{div}(wc)=
\operatorname{div}(ws)\), take \(\lambda_e=(2,-1,-1)s_e/3\).
Use \(c\) for color 1 and \(-s_e/2\) for both others. Then (10)
and (12) hold. The result under (11) is
\[
       \min\sum_e w_e D_e=\sum_e w_e [2g_e(d_e)+g_e(0)]         \tag{13}
\]
provided all widths exceed \(2l\) and \(|d_e|\le l\).
Indeed the right side is \(B\), attained by consecutive arcs
with the first centered at zero and the other two meeting at
the antipode. Each gap motion plus shift has magnitude at most
\(2l\), so the mismatch strips do not overlap.

For a concrete triangle \(01,12,02\) use unit weights, the uniform
density on \([-l,l]\), and \(x_j=1/3-.6jl\). Then \(s=(.3,.3,.6)\)
and the constant flow \(.45\) works. For \(0<l<1/4000\) the
two-step walks have density at least \(1/(8l)\) on the required
interval, \(Q\le48l\), \(B<10l\) and \(m_o=1/3\) at root zero.
Thus (13) is exact. On edge 02 alone one can shrink the larger
first arc by \(2u\), inserting that length symmetrically at the
opposite interface of that same circle. The other colors gain and
lose \(u\) each. Its cost becomes
\[
                   2g_{02}(.6l-u)+g_{02}(u)+u .
\]
Indeed the two moving boundaries give the first term. At the
opposite interface a shift \(t\) costs \(2u+(|t|-u)_+\).
The derivative in \(u\) at zero is \(1-2(.6)<0\).
So optimizing the three pairs separately gives strictly less
disagreement, even at finite box radius.

The same improvement survives for Gaussian angles. In turns take
von Mises kernels of concentrations \(\kappa_e\) with
\(2\pi\epsilon\sqrt{\kappa_e}\to1\), \(\epsilon\downarrow0\).
Assume the three first widths converge to a common interior value
in \((0,1)\), and \(d_{01}/\epsilon,d_{12}/\epsilon\to .4\).
The minimum common disagreement divided by \(\epsilon\) tends to
\[
       4g(.4)+2g(.8)+3g(0),\qquad g(t)=\mathbb E|t+Z|,
               \quad Z\sim N(0,1).                             \tag{14}
\]
To see this first truncate at \(l=L\epsilon\) for fixed large
\(L\), normalizing the three kernels to probability. After rescaling,
their densities converge uniformly there to the truncated normal
by the expansion of cosine. They have suprema \(O_L(1/\epsilon)\)
and two-step lower bounds \(\gtrsim_L1/\epsilon\) on the required
interval. Hence \(Q=O_L(\epsilon),\ B=O_L(\epsilon)\), proving
(11) for small \(\epsilon\). In the untruncated limit
\(g'(.4)+g'(.8)\le1.2\sqrt{2/\pi}<1\), so the strict flow test
persists under large truncation and small perturbations. Explicitly
add a common number to the two short flows and subtract it from
the long one to make the maximum short flow equal the long one.
This preserves divergence. Apply (13), multiply by the least
retained probability for the lower bound and let \(L\to\infty\).
Consecutive arcs give the upper bound by dominated convergence,
using the Gaussian density majorant of [AK1](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md)
and the sum of the three absolute boundary motions as a bound.

On the long edge \(g'(.8)\ge\sqrt{2/\pi}(.8-.8^3/6)>1/2\).
The same insertion with \(u\) a sufficiently small fixed multiple
of \(\epsilon\) thus saves at least \(c\epsilon\) for some \(c>0\)
in the separate sum. The conclusion persists uniformly when the
two scaled short increments lie in a small closed neighborhood of
.4 and widths stay in a compact interior interval. This follows
by the same proof along convergent subsequences, with the two
limiting increments and their sum replacing \(.4,.4,.8\).
Reversing the vertex order covers negative increments.

## EAB8. A strict debit on a radial interval

Suppose on some open interval of positive physical radii the actual
widths have the equal-pair form of EAB7 with \(x\) continuously
differentiable, \(0<x<1\) and \(x'\ne0\). Elsewhere they are
arbitrary. For this fixed profile every realization satisfies
\[
                S_r(A)\le {\cal U}_r(p)-c_p\sqrt{1-r^2}         \tag{15}
\]
for some \(c_p>0\) and all sufficiently high correlations.
Here \({\cal U}_r\) is the exact independently optimized pair
envelope in AK3. This includes the translated part of that example.

Indeed take \(h=\sqrt{1-r^2}\), triples \(R,R+hu,R+h(u+v)\) and
\(\epsilon=h/(2\pi R)\). Around an interior \(R_0\) choose a
fixed small compact interval of \(R\) and a fixed small compact
interval of \(u,v\) about \(.4/(\pi R_0|x'(R_0)|)\), all of
positive length. The scaled short increments are uniformly near
\(\pm .4\), and the concentrations \(rRS/h^2\) on each edge
satisfy the scaling of EAB7. Thus the sum of the three nonnegative
edge deficits relative to independent optimization is at least
a constant times \(h\) on each triple.

Integrate in \(dR\,du\,dv\). Each edge projection has density at
most \(C/h\) with respect to the two physical radii by a change
of variables and bounded length of the unused parameter. The true
radial density there is
\[
 RS h^{-2}\exp(-(R^2+S^2)/(2h^2)) I_0(rRS/h^2)\gtrsim 1/h
\]
since the radii stay in a compact positive interval with difference
\(O(h)\), and the angular integral over a window of width \(h\)
already gives the bound. The sum of projected measures is therefore
dominated by a fixed multiple of the true law. This proves (15).
The comparison is against the pair envelope. It does not show
that the debit covers its entire excess over the tripod.
