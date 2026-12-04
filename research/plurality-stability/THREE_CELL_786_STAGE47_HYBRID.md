# The stage-47 signed-angular gain at \(\rho=393/500\)

The Gaussian radial comparison at \(\rho=393/500\), with live relative
reserve \(1/4000\), admits the gain \(59/20\) at its stage-47 state.
This verifies an intermediate comparison for the active radial proof.
An endpoint proof also requires a terminal comparison and a
continuous correlation join.

## Cell-conditioned negative angular correction

Write \(p\in\Delta_3\) for the radial widths, and take expectations
under the first angular tilt. Set
\[
 R=\mathbb E|p-(1/3,1/3,1/3)|^2,\qquad
 s_i=\mathbb E\sin(\pi p_i),\qquad d_i=\mathbb E[p_i(1-p_i)].
\]
Let \(\ell_i\) be the lower sine endpoints of a normalized price
cell. By FM2, \(d_i\ge\ell_i/4\). Moreover
\[
 \sum_i d_i=\frac23-R,\qquad
 d_i=\sum_{j\ne i}\mathbb E(p_i p_j)\le\frac12\sum_jd_j.
\]
The two resulting raw moment bounds hold simultaneously, giving
\[
 R\le R_{\rm cell}:=
 \min\left(R_{\rm live},\frac23-\frac14\sum_i\ell_i,
                      \frac23-\frac12\max_i\ell_i\right).
\]
Use \(R_{\rm cell}\) in both the raw moment price and the first
alternative of CC7. If \(m_+\) is the live tilted mean cap and
\(m_+\le\sqrt{2/3}/2\), the CC7 coefficient is decreasing in each of
the mean norm and \(R\) on their permitted ranges. Thus
\[
 q_{\rm cell}=\frac43-2\sqrt{2/3}m_++2m_+^2-3R_{\rm cell}
\]
is a lower bound for its negative quartic coefficient. With
\(u=1-q_{\rm cell}/2\), SR23 gives the negative first-sine lower bound
\(N/V\ge2(\sin^2(\pi\sqrt{u}/2)/u-1)\) when \(0<u\le1\).
The case \(V=0\) holds in the original inequality proportional to \(V\).
The directed replay lowers \(q_{\rm cell}\) and raises \(u\)
before evaluating the decreasing function. The simultaneous
substitution in the moment price uses the same valid raw inequality
and a nonnegative multiplier. The signed modal angular blend uses
the negative first-sine gain once.

The high-amplitude cover consists of 726 inherited prices, 2
analytic cells and 237 signed-angular cells, 12 using the
cell-conditioned correction. The normalized rational boxes cover
the full high-amplitude domain above \(173/1000\). The complementary
low branch uses the full tilted resolvent at price 3 with 1400
quadrature panels and 128 raw bins, giving a raw tilted moment
upper bound \(34297/500000\). It verifies the same gain \(59/20\)
through \(173/1000\).

## Directed replay

Copy the checker and compressed receipt beside the earlier hybrid
checkers in the canonical PIS directory. From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_stage47_hybrid_786.py --workers 3
~~~

The checker verifies the exact signed support on the stored
stage-47 state. The live state is obtained by the directed radial
bootstrap using the earlier gains at stages 6, 11, 15, 20, 26, 31
and 41. The stage-47 gain is activated only after comparing the
full live state, including the directed modal and spectral fields,
with the stored state.
