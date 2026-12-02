# Translation degree forces every maximizing cell to be unbounded

At any positive correlation, an actual planar three-cell
Gaussian noise-stability maximizer with three positive
prescribed masses has a unique balancing translation.
The smoothed mass map has degree one in absolute value on
every centered circle. In particular all three strict-winner
sets are unbounded. Each label occurs with uniformly positive
physical area near every sufficiently large centered circle.

For a balanced actual maximizer with connected strict winners,
the jump network is therefore a single trivalent junction
with three proper rays, one of each pair type. A further
consequence of the same translated energy inequality is
that an exterior limit chain of the maximizing partition
cannot have three cyclically patterned periodic stripes
with the decreasing periods allowed by the pointwise
limit equations alone.

## The unique balancing translation

Fix \(0<r<1\) and a planar actual maximizer \(A\) with volume
vector \(v\) in the interior of the label triangle. Let
\(f=(1_{A_i})_{i=1}^3\), let \(\beta\) be its stationary
winner prices normalized by \(\sum_i\beta_i=0\), and put
\[
 a_q(u)=f(q+u),\qquad M(q)=\int a_q\,d\gamma_2,\qquad
 G(q)=\langle a_q,T_r a_q\rangle-2\beta\cdot M(q).
\]
The translation \(q\) here describes the physical center
of the averaging Gaussian window. In particular
\(M(0)=v\). At \(q+u\), the original winner rule samples
the source window centered at \(rq\) and has score
\(T_r a_{rq}(u)-\beta\). Completing the square in the
Gaussian form gives
\[
 G(q)-G(rq)\ \ge\
 \langle a_q-a_{rq},T_r(a_q-a_{rq})\rangle
                         \ \ge\ |M(q)-M(rq)|^2 .            \tag{TD1}
\]
The second inequality keeps the constant Hermite
component.
[Translated-window energy monotonicity, TG1 and TG10](GAUSSIAN_TRANSLATED_ORBIT_ENERGY.md#monotonicity-on-physical-size-gaussian-windows)

The derivative of \(M\) at zero has the Gaussian
centroids of the three cells as its rows, by
differentiating the Gaussian window densities. This
linear map has rank two for an actual maximizer with
positive masses. Its range is the plane of label
vectors summing to zero. Accordingly, the second-order
Taylor bound of the Gaussian window gives
\(|M(q)-M(rq)|\ge c|q|\) for all small \(q\).
Iteration of (TD1) toward \(0\), retaining an increment
at that small scale, gives
\[
          G(q)-G(0)\ge c_0\min\{|q|^2,1\}
                            \qquad(q\in\mathbb R^2) .        \tag{TD2}
\]
For \(q\) in the small range one uses its own increment.
For a larger \(q\), one contracts until the radius lies
in a fixed positive interval inside the small range.
The constants can be chosen uniformly for balanced
actual maximizers on any compact positive-correlation
band, by strong maximizer compactness, full centroid
rank at every limit, and the uniform Gaussian Taylor bound.
[Full centroid rank for positive masses](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible)
[Uniform rank on compact bands](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#a-uniform-gap-from-conical-geometry)

If \(M(q)=v\), the translated partition has the prescribed
volumes, so its stability is at most \(S_r(A)\).
The price terms at \(q\) and \(0\) agree, making
\(G(q)\le G(0)\). Equation (TD2) then forces \(q=0\).
Thus
\[
                         M^{-1}(v)=\{0\}.                    \tag{TD3}
\]

There is also a quantitative separation from \(v\).
Transfer material from the excessive cells of \(a_q\)
to the deficient ones to produce an ordinary partition
of masses \(v\). Gaussian nonatomicity permits this
with total relabelled mass \(\frac12\|M(q)-v\|_1\).
A change in same-label status for the correlated pair
requires at least one of its two points to have changed
labels. The union bound in the two Gaussian marginals
therefore controls the stability change by
\(\|M(q)-v\|_1\). By maximality of \(A\) at \(v\),
\[
 \begin{aligned}
 G(q)-G(0)
  &\le \|M(q)-v\|_1-2\beta\cdot(M(q)-v)\\
  &\le (1+2\|\beta\|_\infty)\|M(q)-v\|_1 .
 \end{aligned}                                               \tag{TD4}
\]
The centered prices are uniformly bounded: each positive
label wins somewhere, all probability scores are in
\((0,1)\), and hence \(|\beta_i-\beta_j|<1\).
Equations (TD2) and (TD4) give a lower bound
\(c_1\min\{|q|^2,1\}\) on the mass distance.

## Degree on centered circles

Let \(L=\{x\in\mathbb R^3:\sum_i x_i=0\}\) carry either
orientation. The restriction of \(q\mapsto M(q)-v\)
to a small circle winds once around zero in \(L\),
with the sign of the determinant of \(DM(0)\).
This is the local degree of a nonsingular zero, or
follows by straight-line homotopy to \(DM(0)q\)
using the quadratic Taylor remainder. The annular
homotopy from any centered circle to that small
circle avoids zero by (TD3). In particular every
normalized circle map
\[
            q\longmapsto\frac{M(q)-v}{|M(q)-v|},
                          \qquad |q|=R,                    \tag{TD5}
\]
has degree of absolute value one. It must be
surjective onto the unit circle of \(L\), since
omitting a direction would factor it through a
contractible open arc.

Fix a label \(k\). For every \(R>0\), (TD5) attains
the direction \(e_k-v\). Thus at some \(q\) of norm
\(R\),
\[
       M(q)=v+t(e_k-v),\qquad
       t\ \ge\ \frac{c_1\min\{R^2,1\}}{2(1-v_k)}>0 .
                                                               \tag{TD6}
\]
The denominator is \(\|e_k-v\|_1\), and the bound
uses (TD4). In particular \(M_k(q)\ge v_k+c_1/2\)
for every \(R\ge1\). In the balanced case
\(M_i(q)=M_j(q)<1/3\) for the other labels.
If \(v_k\) is fixed, choose \(D>0\) so that
\(\Pr(|Z|>D)<v_k/2\), with \(Z\sim\gamma_2\).
Then
\[
          |A_k\cap B_D(q)|\ \ge\ \pi v_k,                 \tag{TD7}
\]
since the Gaussian window density is at most
\((2\pi)^{-1}\) and \(M_k(q)\ge v_k\).
Here and below the area is ordinary planar area.
This supplies positive label area in every large
centered annulus of width \(2D\). Disjoint such
annuli at fixed radial spacing also give
\(|A_k\cap B_R(0)|\ge c_kR\) for all large \(R\).
All constants in these statements can be chosen
uniformly for balanced actual maximizers on a compact
positive-correlation band.

In particular \(A_k\) cannot be essentially bounded.
The analytically defined strict winners agree with
the cells up to null sets, so every strict-winner
set is unbounded as well. If all three strict winners
are connected, the planar jump-topology theorem
then gives exactly one trivalent junction and one
proper ray of each pair type.
[Topology with three unbounded connected winners](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#three-unbounded-strict-winners)

For a balanced maximizer in this connected class, if the
closure of the actual jump interfaces is semialgebraic,
the partition is the regular simplex. It also suffices
that each of the three proper rays admit a convergent
Puiseux parametrization at infinity. The finite embedded
graph now follows from the connectivity theorem, and the
all-unbounded branch of the algebraic-end argument makes
each proper pair ray straight. The rays share the finite
junction, so translated cone rigidity applies.
[Connected semialgebraic and Puiseux-end classification](THREE_CELL_SEMIALGEBRAIC_NETWORK_RIGIDITY.md)

## The energy floor for limiting exterior chains

Suppose \(A\) is balanced and \(q_m\) escapes to infinity.
Take any simultaneous local weak-* limits
\[
            B_k(u)=\lim_m f(r^k q_m+u),\qquad k\in\mathbb Z ,
\]
on a subsequence. For each fixed \(k\), (TD2) gives
\(G(r^k q_m)\ge S_r(A)+c_0\) for all sufficiently
large \(m\), since the prices are centered.
Local weak-* convergence of the bounded profiles
implies weak \(L^2(\gamma_2)\) convergence by Gaussian
tail approximation. The operator \(T_{\sqrt r}\)
is compact on this space, by its Hermite eigenvalues,
so the adjusted energy is continuous on the
subsequence. Therefore every chart obeys
\[
     \langle B_k,T_r B_k\rangle
        -2\beta\cdot\int B_k\,d\gamma_2
                     \ \ge\ S_r(A)+c_0 .                   \tag{TD8}
\]
[Local limits of exterior contraction chains, EI5–EI6](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md#the-dilation-chain-at-infinity)

In the equal-price periodic chain obtained from
the three nearest-center arcs on a circle, the
\(k\)-th chart labels by phase \(c r^{-k}u_1\)
modulo \(2\pi\), with \(c>0\). As \(k\to+\infty\),
these indicators converge locally weak-* to
\((1/3,1/3,1/3)\). For instance each coordinate
minus its circular mean has a bounded periodic
primitive, and integration by parts after scaling
against a smooth compactly supported test gives
the claimed convergence. Gaussian compactness
then makes the left side of (TD8) tend to \(1/3\),
since equal centered prices vanish. But
\(S_r(A)>1/3\) for any ordinary balanced partition
with positive correlation: the constant Hermite
contribution is \(1/3\), and some nonconstant
Hermite contribution is positive. This contradicts
(TD8). Thus the exact three-label periodic chain
compatible with the pointwise limit equations
cannot arise from an actual balanced maximizing
partition, even along an exceptional escaping
sequence of window centers.
[The three-label periodic limit chain](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md#a-periodic-chain-with-three-labels)

## Higher label counts under full centroid rank

For \(k\ge3\), suppose a stationary \(k\)-cell maximizer
with positive prescribed masses is given in dimension
\(k-1\), and its centroid vectors span that dimension.
Then the proof of (TD1)–(TD4) applies with
\(\gamma_{k-1}\) and the \((k-1)\)-dimensional plane of
label vectors with sum zero. The normalized sphere map
on \(S^{k-2}\) has degree of absolute value one, by the
same nonsingular-zero and annular homotopy argument.
It is surjective, so the direction \(e_i-v\) again occurs
on every centered sphere for each label. Thus every cell
is unbounded under this full centroid rank hypothesis.
