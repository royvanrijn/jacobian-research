# The full adverse radial form in tilted support

The low-amplitude branch of the priced sine comparison can retain the
entire current finite adverse operator. The bound below prices the
tilted raw moment and tilted mean jointly. The modal coordinate,
ordinary balance and all three label coordinates stay in the same
quadratic constraint.

[Priced sine comparison](THREE_CELL_PROFILE_SINE_COMPARISON.md)
· [The flat row and its spectral tail](THREE_CELL_FLAT_ROW_SPECTRAL.md)

## Two constraints in the diagonal inverse metric

Let \(H=L^2(W,dn)\) be the current radial Hilbert space, with \(W\) the
positive lower row. The three deviations are \(z_i=p_i-1/3\).
Ordinary balance is \(\langle B,z_i\rangle_H=0\) for the representer
\(B=1/W\). Let \(\varphi\) be the unit modal trial and write
\(m_i=\langle\varphi,z_i\rangle_H\). Let \(C:\mathbb R^n\to H\)
be the map whose columns are the retained spectral features before
projecting the balance constraint. A hypothetical adverse profile obeys
\[
  \sum_i\|C^*z_i\|^2
       \ge \tau\sum_i\|z_i\|_H^2 .
\]
Here \(\tau\) deducts the omitted tail and the chosen relative reserve
from the critical value. Comparing the finite form against its live
threshold uses the same row for the mode, balance and residual.

Write \(w=d\mu_1/(W\,dn)\), so the first tilted raw moment and mean
are \(R=\sum_i\langle z_i,w z_i\rangle_H\) and
\(\mu_i=\langle w,z_i\rangle_H\). Choose a price \(\lambda>0\) such that
the multiplication operator \(D=\lambda\tau I-M_w\) is bounded
below by a positive constant. Use the two-column map
\(U=[B,\varphi]\) and define
\[
\begin{split}
 G&=U^*D^{-1}U,\\
 R_0&=D^{-1}-D^{-1}U G^{-1} U^*D^{-1},\\
 z_0&=D^{-1}U G^{-1}(0,1)^{\mathsf T},\qquad
 M=I-\lambda C^*R_0C .
\end{split}
\tag{TRF1}
\]
The two probes are linearly independent. On \(H_0=\ker U^*\),
\(R_0\) is the inverse of the compression of \(D\), applied to
the orthogonal projection of the input. The vector \(z_0\) has
\(U^*z_0=(0,1)^{\mathsf T}\), is \(D\)-orthogonal to \(H_0\) and
satisfies \(\langle z_0,Dz_0\rangle_H=(G^{-1})_{22}\).

Assume \(M\succ0\), and set \(v=C^*z_0\), \(\ell=C^*R_0w\).
The inverse of the compression of \(D-\lambda CC^*\) to \(H_0\)
is then
\[
    R_0+\lambda R_0C M^{-1}C^*R_0
\]
on \(H_0\). Positivity follows by conjugating the compressed
form by the positive inverse square root of the compressed \(D\).
The inverse follows by multiplication, or by the finite-rank
inverse formula.

## The joint raw-moment and mean ellipse

Put
\[
\begin{split}
 A_0&=\lambda v^{\mathsf T}M^{-1}v-(G^{-1})_{22},\\
 \chi&=\langle w,z_0\rangle_H+\lambda\ell^{\mathsf T}M^{-1}v,\\
 \nu&=\langle w,R_0w\rangle_H+\lambda\ell^{\mathsf T}M^{-1}\ell .
\end{split}
\]
If \(\nu>0\), every adverse profile has
\[
              R+\frac{|\mu-\chi m|^2}{\nu}\le A_0|m|^2 .
                                                               \tag{TRF2}
\]
Indeed write \(z_i=m_i z_0+\zeta_i\) with \(\zeta_i\in H_0\).
The adverse inequality implies
\(R\le-\sum_i\langle z_i,(D-\lambda CC^*)z_i\rangle_H\).
Completing the square in each \(\zeta_i\) centers it at
\(\lambda m_i R_0C M^{-1}v\). The squared residual norms then sum to
at most \(A_0|m|^2-R\). Apply Cauchy–Schwarz in the compressed
\(D-\lambda CC^*\) form to the probe \(w\) for each label and add.
If \(\nu=0\), the same argument gives the exact equality
\(\mu=\chi m\) and the raw cap \(R\le A_0|m|^2\).
A negative \(A_0\) excludes a nonzero adverse profile.
One may keep the signed center \(\chi m\) when the label directions
are retained by the priced support. At amplitudes \(|m|\le a\)
and a raw bin \(R\in[L,U]\) one can instead use the scalar
\(|\mu|\le|\chi|a+\sqrt{\nu(A_0a^2-L)}\) if the radicand is
nonnegative. A bin with \(L>A_0a^2\) is impossible.

### Joint probes and several tilted reserves

Replace \(w\) in the multiplication operator by
\(w_*=\sum_j\eta_jw_j\) with \(\eta_j\ge0\), so that the raw cost is
\(R_*=\sum_j\eta_j R_j\). For any finite family of linear probes
\(h_\alpha\), write \(H_h\) for the map with those columns and
let \(E_{\alpha i}=\langle h_\alpha,z_i\rangle_H\).
The same computation with \(D=\lambda\tau I-M_{w_*}\) gives
\[
\begin{split}
 \chi_h &= H_h^*(z_0+\lambda R_0 C M^{-1}v),\\
 K_h &= H_h^*(R_0+\lambda R_0 C M^{-1}C^*R_0)H_h,\\
 R_*+\operatorname{tr}\big[(E-\chi_h m^{\mathsf T})^*
          K_h^\dagger(E-\chi_h m^{\mathsf T})\big]
       &\le A_0|m|^2.                                          \tag{TRF3}
\end{split}
\]
Every column of \(E-\chi_h m^{\mathsf T}\) belongs to the range
of \(K_h\). The trace term is the minimum residual energy
realizing those probes in the compressed adverse metric. To
verify it, write each column as the image of its residual under
\(H_h^*\) after changing variables by the square root of the
compressed form. The resulting probe Gram is \(K_h\), and the
least squared norm with those outputs is the pseudoinverse
quadratic form. The three columns sum to zero. This condition
uses a single shared residual budget for the entire probe
matrix. In a priced triangle maximization the dynamically
chosen probe prices therefore charge one norm in this Gram,
including its cross terms. No per-tilt worst-case profile is
needed. The finite replay below specializes to the first tilt.

## Directed evaluation of the full ellipse

In the scaled radial variable \(y\),
\(dn=2y e^{-(1-r^2)y^2}dy\) and \(d\mu_1=4y^2e^{-y^2}dy/\sqrt\pi\).
The interior row at \(y\le10\) is \(W=y e^{-r^2y^2}Q(y)/4\).
The exterior row used by the checker is \(11/25\). For the
finite features \(c_j=\sqrt{d_j}y^j e^{-r^2y^2}/W\), the raw
\(D^{-1}\)-Gram on \(\{B,c_0,\ldots,c_{n-1}\}\) has three
Hankel families. Their integrands on the core are
\[
 \frac{2y^j e^{-\beta y^2}}{\lambda\tau Q(y)/4-2/\sqrt\pi},
 \qquad
 \beta\in\{1-2r^2,1-r^2,1\},
\]
with the corresponding factors \(\sqrt{d_j}\) for the finite
features. All entries use the same live row and the same retained
weights. In the exterior, the denominator lies between
\(\lambda\tau(11/25)-20e^{-100r^2}/\sqrt\pi\) and
\(\lambda\tau(11/25)\). The maximum follows because
\(y e^{-r^2 y^2}\) decreases there. The change to the exterior
measure increases each exponent by \(r^2\) relative to the
corresponding interior family and adds one power of \(y\).
The resulting tails are exact upper gamma integrals divided
by that interval. Both \(U\) and \(w=(2/\sqrt{\pi d_1})c_1\) are
linear combinations in this Gram.

The checker bounds the Gram by composite midpoint quadrature
with a second-derivative error on each panel. Its numerical
Cholesky factor only proposes a dyadic matrix \(P\).
A positive directed Gershgorin bound \(\delta\) for
\(PMP^{\mathsf T}\) proves \(M\succ0\). For any proposed dyadic
solutions \(x,y\) and right sides \(b,c\), it encloses
\(b^{\mathsf T}M^{-1}c\) using center
\(b^{\mathsf T}y+c^{\mathsf T}x-x^{\mathsf T}My\)
and radius \(\|P(b-Mx)\|\|P(c-My)\|/\delta\).
The inverse bounds, residual squares and subsequent comparisons
use finite directed enclosures.

This calculation supplies a branch of the priced comparison.
A gain update must also cover the higher-amplitude region and
verify the input row, threshold and mode against the live
bootstrap. The bound alone gives no new optimality interval.

## Conditional example at \(157/200\)

For the supplied first-tilt state at update nine with reserve
\(1/100000\), price \(79/25\) gives
\[
 A_0<3.477837,\qquad
 0.124657<\chi<0.126787,\qquad
 \nu<0.227113 .
\]
The Gershgorin positivity margin exceeds \(0.99679\).
Applying (TRF2) in 32 bins gives a first sine gain \(23/10\)
through amplitude \(41/200\) and a gain \(12/5\) through
amplitude \(199/1000\). The moment cap and the signed mean
shift derive from the same corrected finite quadratic form.
These are conditional comparisons for the supplied state.
The checker does not replay the preceding stages or the
above-cutoff amplitude regions.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_full_tilted_residual_metric.py
~~~

[Directed ellipse calculation](three_cell_sine_full_resolvent.py)
· [Fixed-state checker](check_three_cell_full_tilted_residual_metric.py)
· [Exact example inputs](three_cell_full_tilted_residual_metric_example.json.xz)
