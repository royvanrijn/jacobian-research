# Cyclic variance with shared radial moments through .997

Two families of ordinary balanced planar partitions have a strict
simplex deficit on the intervals below. The hypotheses constrain only
finite linear observations of the circular widths. They allow every
angular arrangement of the labels and place no overall distance
restriction on the widths.

For \(t=|x|^2/2\), let \(d\nu(t)=e^{-t}dt\) and \(p(t)\) be the
three circular label masses. Use one of the two exact balanced step
laws \(q(t)\) listed below. Write \(\delta=p-q\) and use the panel
partition \(\mathscr P_q\) of the stated step law. Define
\[
 \begin{split}
 d_{\rm p}&=\sum_{E\in\mathscr P_q}\Big\|\int_E\delta\,d\nu\Big\|_1,\\
 d_{\rm a}&=\max_{s\in\{1/2,1\}}
              \Big\|\int t^s\cos(\pi q)\odot\delta\,d\nu\Big\|_2,\\
 d_{\rm r}(M)&=\Big(\sum_{j=1}^M\Big\|\int L_j(t)\delta\,d\nu\Big\|_2^2\Big)^{1/2}.
 \end{split}                                                     \tag{MC1}
\]
Here \(L_j\) are the standard orthonormal Laguerre polynomials for
\(\nu\), and \(\odot\) is coordinatewise multiplication. The three
observations are from the same labelled law. For each rate the
three prescribed upper bounds must all hold.

| Reference law | Rate interval | \(d_{\rm p}\) | \(d_{\rm a}\) | \(d_{\rm r}(M)\) | Strict simplex deficit |
| --- | --- | ---: | ---: | ---: | ---: |
| [Cyclic reference](three_cell_d900_transport_winner_tube_0920.json), outside_reference | \([.892,.995]\) | .001 | .002 | .025 | .0012 |
| [High trace reference](three_cell_d900_tilted_trace_0920.json), high_trace | \([.892,.997]\) | .005 | .005 | .045 | .0035 |

Use \(M=24,48,64,128\) on the successive slabs cut at
\(.920,.950,.980\). The lower \(M\) suffices at each shared slab
endpoint. These are direct comparisons on the measured regions,
with no winner, derivative or right-contact assumption.

## The exact mean-constrained cyclic variance

For an integer \(k\ge3\), let \(P_k f\) be the circular average of
the ordinary label indicator vector over rotations by multiples
of \(2\pi/k\). At each radius its values lie in
\(\Lambda_k=\{x\in\Delta_3:kx_i\in\mathbb Z\}\), and its angular
mean is exactly \(p\). Define
\[
 \psi_k(x)=\frac{\{kx\}(1-\{kx\})}{k^2},\qquad
 D_k^*(p)=\int\sum_i\psi_k(p_i(t))\,d\nu(t).
\]
For an integer-valued \(X\) of mean \(m\), the nonnegative product
\((X-\lfloor m\rfloor)(X-\lfloor m\rfloor-1)\) gives variance at
least \(\{m\}(1-\{m\})\). Applying this to each rounded count proves
\[
       D_k^*(p)\ \le\ \|P_k f-p\|_2^2.                           \tag{MC2}
\]
The bound is sharp if only the mean and lattice restriction are
retained. In fact, the fractional parts \(u_i=\{kp_i\}\) lie in
\([0,1]^3\) and have integer sum. Every vertex of the corresponding
cube section has integral coordinates, since a point with two
fractional coordinates can be moved in opposite directions in
those coordinates. A convex decomposition of \(u\) into the
section vertices supplies adjacent-integer rounding of all three
counts with the required mean and exact sum. This is the
one-sum instance of [dependent rounding, (P1)–(P2)](https://www.cs.umd.edu/~srin/PDF/2005/depround-dec05.pdf).

The function \(\psi_k(x)+x^2\) is continuous and piecewise linear
convex. Put \(c_k(x)=(1-2\{kx\})/k\) away from lattice points and
\(c_k(x)=0\) at lattice points. The resulting supporting line gives
\[
 \psi_k(p_i)\ge\psi_k(q_i)+c_k(q_i)\delta_i-\delta_i^2.        \tag{MC3}
\]
The slope \(c_k(q_i)\) is constant on each reference panel and
has absolute value at most \(1/k\).

## The joint radial and angular comparison

Put \(\tau=r^3\), \(a=r-\tau\), \(b=r^2-\tau\), \(c=r^{2M+2}\),
and \(K=\{4,5,6,7,9\}\). Use the explicit cyclic coefficients
\(\lambda_k\) of
[CB2](THREE_CELL_D900_CYCLIC_WIDTH_BAND.md#angular-mass-required-by-cyclic-averages).
They allocate the same nonzero angular Fourier mass to all the
cyclic payments without charging any Hermite component more than
its available deficit. With (MC2), replace \(D_k\) by \(D_k^*\)
in (CB3). For \(h(x)=\sin(\pi x)/\pi\), put
\[
 I_i(q)=\int\sqrt t\,h(q_i)\,d\nu,\qquad
 J_i(q)=\int t\,h(q_i)\,d\nu,\qquad
 \beta_j(q)=\int L_j q\,d\nu .
\]
Keep the first two angular caps of (CB4). Bound all radial
degrees above \(2M\) by \(c\) times their remaining radial
Parseval mass. The resulting upper on stability is
\[
 B_r(p)=\tau+(c-\tau)\|p\|_2^2+
 \sum_{j=0}^M(r^{2j}-c)|\beta_j(p)|^2+
 2a|I(p)|^2+b|J(p)|^2-\sum_{k\in K}\lambda_k D_k^*(p).
                                                                    \tag{MC4}
\]
Radial eigenvalues \(r^{2j}\) and the angular caps all use the same
law \(p\). The balance fixes the \(j=0\) vector.

For \(V=\int|\delta|^2d\nu\), the radial norm term contributes
\(-(\tau-c)V-2(\tau-c)\int q\cdot\delta d\nu\).
Use \(\sum_i\delta_i=0\) and \(0\le q_i\le1\) to subtract \(1/2\)
from each coefficient in its cross term. The cyclic terms in
(MC3) cost at most \(\sum_k\lambda_k(V+d_{\rm p}/k)\).
Thus the net coefficient of \(V\) is
\(-(\tau-c-\sum_k\lambda_k)\). The replay proves it is negative
over every slab. Explicitly, with \(C=r+r^2+r^3+r^4-3\), the
retained positive curvature is
\[
 \tau-c-\sum_k\lambda_k
 =\tau\max\{C/4,\ C-\tfrac34(1-r^6)\}-c .
\]
This follows from \(\lambda_9=\tfrac34\min(\tau C,\tau(1-r^6))\).

The sine function \(h\) is concave on \([0,1]\). Its width tangent
\(h(q_i)+\cos(\pi q_i)\delta_i\) is at least \(h(p_i)\ge0\), so
integration and squaring give valid uppers. For \(e_j=r^{2j}-c\)
the resulting total bound is
\[
 \begin{split}
 S_r(A)-S_r(T)\le{}&B_r(q)-S_r(T)
 -(\tau-c-\sum_k\lambda_k)V\\
 &+\big(\tau-c+\sum_k\lambda_k/k\big)d_{\rm p}
   +2d_{\rm r}(M)\Big(\sum_{j=1}^M e_j^2|\beta_j(q)|^2\Big)^{1/2}
   +(r^2-c)d_{\rm r}(M)^2\\
 &+\big(4a|I(q)|+2b|J(q)|\big)d_{\rm a}
   +(2a+b)d_{\rm a}^2.                                       \tag{MC5}
 \end{split}
\]
The finite predicates require no observed radial trace, no
cyclic-distance lower bound, and no separate angular sine-cap
hypothesis. On the exact fibre the linear and finite-head costs
vanish. A refinement can also retain the displayed negative
width variance in approximate regions.

## Directed replay and attained distant widths

The checker evaluates the finite radial head by exact Laguerre
primitives and the two sine caps by incomplete gamma integrals.
It verifies the cyclic coefficients, curvature, and comparison
on every closed rational rate slab of width \(1/10000\).
The largest directed gain upper is less than \(-.0012348\) for the
first law and less than \(-.0042392\) for the second. The
curvature is greater than \(.00209\) in both replays.

The exact fibre contains widths far from all the older width
hulls and the high-trace ball (TT2). On each panel use the atomless
vector-measure splitting lemma to select a pure radial law
\(p^\sharp\) with the same finite integrals as \(q\). Include
\(1,\sqrt t,t,L_1,\ldots,L_{128}\), and the width components of
every earlier hull anchor and the high-trace reference.
For signed densities use their positive and negative parts.
Every tested measure is finite and atomless. For the finite
splitting lemma see Lemma 2 in the proof of Theorem 4 of
[Dvoretzky, Wald, and Wolfowitz](https://msp.org/pjm/1951/1-1/pjm-v1-n1-p06-s.pdf).

The width law \(p_u=(1-u)q+up^\sharp\) then satisfies all three
linear observations exactly. Its two physical D900 probes
also agree with those of \(q\), since their degrees in \(t\)
are at most \(64\). Consecutive arcs on each circle realize
these widths by an ordinary partition. For each preserved
reference or earlier hull \(g\), the common cross term vanishes
and
\[
 \|p_u-g\|_2^2=\|q-g\|_2^2+u^2(1-\|q\|_2^2).
\]
With the cyclic reference and \(u=2/3\), the squared width
separation exceeds \(.190\). Since each coordinate difference
has magnitude at most one, the ordinary \(L^1\) separation
has the same lower bound. Its TT1 gate exceeds \(1\), and
its ninth-order cyclic distance is less than \(.65\) of the
old reference distance. Thus it fails the ninth-order
condition of (CB6), which required at least \(.8\).

With the high-trace reference and \(u=1/2\), the ordinary
\(L^1\) distance from the high-trace center is exactly
\(2u(1-\|q\|_2^2)>.406\), by the conditional frequencies of
the three vertices on each panel. Its TT1 gate again exceeds
\(1\). This exhibits a family beyond both (TT1) and (TT2) for
which the comparison reaches .997.

[Directed checker](check_three_cell_d900_cyclic_moment_fibre.py)
· [Earlier width and cyclic-distance tests](THREE_CELL_D900_CYCLIC_WIDTH_BAND.md)
· [TT1 and TT2](THREE_CELL_D900_TILTED_TRACE_0920.md).
