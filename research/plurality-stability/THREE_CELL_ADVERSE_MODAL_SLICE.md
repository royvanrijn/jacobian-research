# Exact comparison on an entire adverse modal slice at 0.78

Freeze the weight \(W\), measure \(dn\), and normalized scalar mode \(\varphi\) of the profile-sensitive comparison at \(r=39/50\). Let \(H=L^2(W\,dn)\), \(b=\mathbf1/3\), and let \(Q(z)=\langle z,Kz\rangle_H\) denote the positive radial comparison through order 224 with the initial first gain \(12/25\). Both the weight and the positive form use the same initial gain. An adverse balanced width profile necessarily satisfies
\[
  Q(p-b)\ge \frac{999}{500}\|p-b\|_H^2 .
  \tag{AM1}
\]
The initial coefficient is supplied by (SV1). That bound uses the full positive same-label slack and the distinct full negative quartic slack. Here neither remainder is spent again at individual Taylor orders. The omitted positive trace is below \(0.001422\), so the lower threshold \(2-\text{tail}\) from the full-row comparison is above \(999/500\).
[Initial unconditional reserve (SV1)](THREE_CELL_SHARP_VARIANCE_ABSORPTION.md)
[Full-row adverse spectral comparison](THREE_CELL_FULL_ROW_TILT_COMPARISON.md#centering-in-the-full-row-norm)
[Exact frozen mode and scaling convention](THREE_CELL_PROFILE_SENSITIVE_COVER.md)

The receipt specifies an exactly balanced reference \(q\) and its modal vector
\[
 a_q=\langle q-b,\varphi\rangle_H
   \simeq(0.08557700,-0.04712713,-0.03844987),
 \qquad |a_q|\simeq0.10498944.
\]
Every balanced radial profile \(p\) with
\[
  \left|\langle p-b,\varphi\rangle_H-a_q\right|\le 1/2000
\]
satisfies
\[
 S_{\rm arc}(p)+Q(p-b)-\frac{999}{500}\|p-b\|_H^2
  <S_{\rm arc}(b)-\frac1{2000}.
 \tag{AM2}
\]
Thus every profile in this modal neighborhood satisfying the adverse spectral condition (AM1) has strictly smaller aligned-arc stability than the simplex. The comparison allows the entire adverse residual ellipsoid throughout the neighborhood. It has no additional residual-ratio hypothesis. The vector \(a_q\) is defined by the exact reference construction below. The displayed decimal values identify the center of the neighborhood.

## A sign-sensitive upper Taylor estimate

Write \(h=p-q\), and put \(x_u=u q+(1-u)p\). For any pair of radii and a label, the second derivative in the arc pairing is
\[
 \tfrac12 k_+(h+h')^2-\tfrac12 k_-(h-h')^2,
 \qquad k_\pm=\exp(a\cos(\pi(x_u\pm x_u'))).
\]
Here \(k_-\ge k_+\). Use the same profile-sensitive lower bound \(L\le k_-\) and upper bound \(k_+\le U\) as in the profile-sensitive comparison. The following pointwise upper bound preserves the signed product:
\[
 (U+L)hh'+(U-L)_+|hh'|
       -\tfrac12(L-U)_+(h^2+h'^2).
 \tag{AM3}
\]
To see this, maximize over two numbers \(k_+\le U\) and \(k_-\ge \max(k_+,L)\). If \(L\ge U\), the maximum is attained at \(k_+=U,\ k_-=L\). If \(L<U\) and \(hh'\ge0\), use \(k_+=k_-=U\). If \(L<U\) and \(hh'\le0\), use \(k_+=k_-=L\). For the last case the expression increases up to \(k_+=L\) with \(k_-=L\), and decreases once \(k_-=k_+\). These choices give (AM3), including either case when a coefficient vanishes.

Integrate (AM3) with the Taylor weight \(u\,du\) and the radial pairing. Let \(S_i\), \(J_i\) and \(D_i\) denote the resulting signed kernel, absolute kernel and nonnegative diagonal row, respectively. The signed and absolute kernels use \(U+L\) and \((U-L)_+\). The diagonal row uses \((L-U)_+\). Assign half the diagonal to each kernel. This leaves an absolute row bound and a signed operator on the balance and modal complement.

## Directing the projection against balance and the mode

On \([0,16]\) use cells of width \(1/16\). The replay takes dyadic width enclosures of denominator \(128\) and the same 24 interpolation subintervals as in the profile-sensitive comparison. On each cell pair and subinterval it uses an upper constant \(U\) and a lower constant \(L\). The algebra in (AM3) is valid with these constants. Hence the signed kernel can be kept as a constant on the cell pair without losing its sign. The diagonal from these cells is a lower bound. On the outside half-line keep the absolute kernel bound from the previous comparison. Its full norm is below 8 and its outside trace is less than \(7.647\cdot10^{-5}\).

For the signed part take a trial cap \(\kappa_i\). Spend \(1/50\) of the interior squared norm on the cross term with the exterior, and charge \(8\operatorname{tr}_{\rm out}/(1/50)\) times the exterior squared norm. The resulting signed comparison on \(H\) is equivalent to a step-kernel comparison in \(H'=L^2(Ww\,dn)\). On interior cells use \(w=\kappa_i+\tfrac12D_i/W-1/50\), with the directed lower step bound on \(D_i/W\). Outside use \(w=\kappa_i-\operatorname{tr}_{\rm out}-8\operatorname{tr}_{\rm out}/(1/50)\). These weights are positive.

For each interior cell \(C\), let \(e_C=\mathbf1_C/(Ww)\) normalized in \(H'\). The \(e_C\) are orthonormal. The signed step kernel has a finite symmetric matrix \(M\) in these coordinates. The two constraints on \(h\) are scalar orthogonality to
\[
 f_0=\frac1{Ww},\qquad f_1=\frac{\varphi}{w}
\]
in \(H'\). Let \(B_{Cj}=\langle e_C,f_j\rangle_{H'}\) and take a positive matrix \(D\) above the Gram matrix of the residuals of the \(f_j\) on the orthogonal complement of the cell span. If \(h\) has cell coefficients \(v\), then its complementary part has probe moments \(-B^{\mathsf T}v\). Cauchy–Schwarz gives
\[
 \|h\|_{H'}^2\ge |v|^2+v^{\mathsf T}BD^{-1}B^{\mathsf T}v .
\]
Thus the single sufficient matrix condition is
\[
 I-M+BD^{-1}B^{\mathsf T}\succeq0 .
 \tag{AM4}
\]
This test keeps the signed kernel on the correct two-probe complement. It avoids inverting a large projected Gram matrix.

For (AM4) the replay uses the known probe variance within each cell and the exterior probe norms. The first probe is constant in cell coordinates and has no within-cell variance. The second probe has within-cell variance bounded by the squared cell radius times the squared Lipschitz bound on \(\varphi W\), multiplied by the cell moment \(\int dn/(Ww)\). The exterior cross-probe term is bounded by the sum of the two squared terms. Directed trapezoid bounds enclose the probe moments. Midpoints of these enclosures supply point matrices, and the interval discrepancies are absorbed by symmetric row sums and the quadratic bound
\((x+e)^2\ge(1-\delta)x^2-(\delta^{-1}-1)e^2\). The directed LDL pivots in (AM4) are all above \(0.9177\).

The absolute kernel with its remaining diagonal is bounded by positive weighted row sums, then by a two-block estimate using the same outside trace. Combining signed and absolute contributions gives signed-slice upper Taylor coefficients below \(0.663798,\ 0.500288,\ 0.474276\) for the three labels. In particular the upper Taylor coefficient is below \(133/200\) for \(h\) with both probe moments zero. The flat spectral comparison on the same mode bounds the finite positive operator on this complement by \(6/5\). Consequently the augmented objective
\[
  F(p)=S_{\rm arc}(p)+Q(p-b)-\frac{999}{500}\|p-b\|_H^2
\]
has upper Taylor coefficient at most \(-1/10\) on variations in this slice. This applies to every destination profile in the simplex.

## The exact reference and priced conclusion

The receipt specifies dyadic reference widths on 1,024 equal panels in \([0,8]\), with reference \(b\) on the exterior. On its zero-indexed panel 131 subtract each ordinary balance error divided by the measure of that panel. The errors sum to zero. The replay verifies that this exact correction stays within the dyadic width enclosures used for the Hessian comparison. This defines the balanced reference \(q\) and the exact vector \(a_q\).

For every profile on its modal slice use the tangent of \(F\) at \(q\). Subtract the ordinary balance and modal prices from the derivative. Their pairing with \(p-q\) vanishes. Optimize the remaining derivative and the \(-\|p-q\|_H^2/10\) term jointly over the mass triangle at each radius. The concave quadratic support uses exactly the same projection and directed interpolation as in the priced-modal comparison. The finite radial objective \(Q\) and its derivative retain every mode through order 224. The exact-arc value and derivative use polar orders through 96, with the positive tail charged using the absolute kernel norm. The directed upper bound on this priced tangent is below \(-0.00140955\).

## Allowing the modal vector to vary

Keep the same signed and absolute majorants. After using the global row bound for the absolute kernel and charging the signed exterior interaction, their sum with the quadratic part of \(F\) gives a bounded self-adjoint upper form \(T\). The replay bounds its norm by the row sum of the signed step matrix, the sizes of the diagonal charges, and a bound on the positive radial head in the balanced space. The last bound is 3, by directed LDL for the centered radial Gram matrix. All variations here are balanced. On the exact two-probe complement the upper form satisfies \(T\le-0.13I\).

For a balanced \(p\) write \(h=p-q=h_0+\varphi\Delta a\), where \(h_0\) has zero ordinary and modal probe moments. With \(M\ge\|T\|\) the quadratic upper bound becomes
\[
 \langle h,Th\rangle
 \le -0.13\|h_0\|_H^2+2M|\Delta a|\|h_0\|_H+M|\Delta a|^2
 \le -0.1\|h\|_H^2+
       \left(0.1+M+\frac{M^2}{0.03}\right)|\Delta a|^2.
\]
The tangent prices now leave the term \(\pi\cdot\Delta a\), bounded by \(|\pi||\Delta a|\). The same priced triangle support therefore works uniformly on the neighborhood by adding these two explicit modal charges. The directed certificate retains a gap greater than \(1/2000\) there.

The statement is at the single rate \(39/50\) with the initial row. Updating the row with successive retained gains and covering all remaining modal regions are separate obligations.
[Priced triangle support and polar tails](THREE_CELL_PRICED_MODAL_COVER.md)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_adverse_modal_slice.py --verify
~~~

[Checker](check_three_cell_adverse_modal_slice.py)
· [Directed receipt](three_cell_adverse_modal_slice_verification.json.xz)


## Keeping the modal coefficient in the signed matrix

In the same normalization and with the same balanced reference, let
\(\pi\) be the retained dyadic modal price from the tangent check
above and set \(a_*=a_q-3\pi/14\). Every balanced width profile with
\[
           |\langle p-b,\varphi\rangle_H-a_*|\le 24/1000
\]
has aligned-arc stability below the simplex value by more than
\(1/100000\) throughout \([7799/10000,7801/10000]\).
Under the additional condition (AM1), the deficit exceeds \(1/2000\)
at \(r=39/50\) and \(1/3000\) throughout the band.
The shifted ball contains the radius-\(1/100\) ball about the original
center \(a_q\). At the single rate \(39/50\), the larger concentric
ball of radius \(7/250\) has deficit greater than \(1/100000\) with
only ordinary balance. By independent circular rearrangement the
same bounds apply to actual partitions with these widths.

In the proof of (AM4), allow the modal moment \(a\) of a scalar
variation \(h\) to be nonzero. Its ordinary mean remains zero.
For the cell coefficient vector \(v\), the two probe moments of the
component off the cell span now equal \((0,a)-B^\mathsf T v\).
Thus the norm bound in \(H'\) gives
\[
 \|h\|_{H'}^2-\langle v,Mv\rangle
 \ \ge\
 v^\mathsf T(I-M)v+
 \big((0,a)-B^\mathsf T v\big)^\mathsf T D^{-1}
                         \big((0,a)-B^\mathsf T v\big).
                                                               \tag{AM5}
\]
Here \(D\) is the same positive diagonal upper bound on the two-probe
defect used in the replay of (AM4). In particular (AM5) also applies
if the actual two-probe defect is singular. One can see this by
testing the residual against all linear combinations of the two
probes and maximizing the resulting quadratic lower bound on
its squared norm.

Use the same point matrices and interval-error charges in (AM4).
Write \(Z\) for the matrix checked there, \(m_0\) for the point
vector of overlaps of the modal probe with the cell span,
\(d_1\) for its defect bound, and \(\delta=1/20\) for the
rounding loss. The inequality for the perturbed square now has
\(x=a-m_0^\mathsf T v\), while its error remains a linear form in
\(v\). Consequently the same diagonal error suffices. The resulting
test matrix, including a modal charge \(c_i\) for the corresponding label, is
\[
 \begin{pmatrix}
 Z & -(1-\delta)m_0/d_1\\
 -(1-\delta)m_0^\mathsf T/d_1 & (1-\delta)/d_1+c_i
 \end{pmatrix}\succeq0 .
                                                               \tag{AM6}
\]
Its directed LDL pivots are positive for
\(c=(15/16,11/16,11/16)\). Combining with the original absolute
part of the Hessian bound gives an upper Taylor coefficient
\(\kappa_i\|h_i\|_H^2+c_i|a_i|^2\) for each label.
All outside radial errors and the diagonal charges from (AM3)
retain their original bounds.

The variations satisfy \(\sum_i h_i=0\) at each radius, so the
modal coefficients sum to zero as well. If a diagonal weight
has entries \(d_i\), its largest eigenvalue on the centered label
plane is
\(\bar d+\sqrt{\sum_i(d_i-\bar d)^2/6}\), as follows from the
trace and determinant of its compression. Use this formula
on the \(\kappa_i\) and on the \(c_i\) separately. Their
directed centered bounds are below \(0.606\) and \(0.855\),
respectively.

The positive radial head also has a small exact cross coefficient.
For its finite feature operator \(C\), put \(G=C^*C\), and use
the retained trial vector \(u\) giving
\(\varphi=C u/\sqrt{u^\mathsf T G u}\). Writing \(v_0=G u\),
\[
 q_\varphi=\frac{|v_0|^2}{u^\mathsf T G u},\qquad
 \eta=\frac{v_0^\mathsf T G v_0}{u^\mathsf T G u}-q_\varphi^2
       =\|CC^*\varphi-q_\varphi\varphi\|_H^2 .
\]
On the balanced, modal-zero complement use the bound \(6/5\)
for \(CC^*\). Absorb the mixed term by
\(2\sqrt\eta\,|a|\|h-a\varphi\|_H
\le (3/100)\|h-a\varphi\|_H^2+(\eta/(3/100))|a|^2\).
The resulting radial head bound is
\[
 Q(h)\le \tfrac{123}{100}\|h\|_H^2
                  +\bigl(q_\varphi-\tfrac{123}{100}
                            +\eta/(3/100)\bigr)|a|^2 .
\]
The replay bounds the final coefficient by \(22/15\).
The three Hessian estimates and the adverse subtraction therefore
retain the negative quadratic of the priced tangent while charging
the modal deviation directly:
\[
 F(p)-F(q)-dF(q)[p-q]
       \le -\tfrac1{10}\|p-q\|_H^2
                      +\tfrac73\,|\langle p-q,\varphi\rangle_H|^2.
                                                               \tag{AM7}
\]
In particular the coefficient \(7/3\) uses the same modal probe in
the signed kernel and the positive radial head.

Replay the original priced triangle support with penalty \(3/20\).
Write \(b_0\) for its upper bound after subtracting \(S_{\rm arc}(b)\).
Keeping the signed modal price, the resulting upper bound for
\(a=\langle p-b,\varphi\rangle_H\) is
\[
 b_0+\pi\cdot(a-a_q)+\tfrac73 |a-a_q|^2
       =b_0-\tfrac3{28}|\pi|^2+\tfrac73|a-a_*|^2 .
\]
The replay bounds this by less than \(-1/2000\) on the radius-\(24/1000\)
ball. It also checks \(3|\pi|/14+1/100<24/1000\).
Since (AM1) makes \(F(p)\ge S_{\rm arc}(p)\), this proves the
larger conditional deficit at the center rate.

To transfer the result to arbitrary balanced profiles in the
modal ball, put \(X=S_{\rm arc}(p)-S_{\rm arc}(b)\) at the
center rate and \(Y=Q(p-b)-\mu\|p-b\|_H^2\) with \(\mu=999/500\).
The full-row upper bound used for (AM1) gives
\[
 X\le d\bigl[Q(p-b)-(2-\tau)\|p-b\|_H^2\bigr]\le dY,
 \qquad d=1-r^2,
\]
where \(\tau\) is the original omitted positive trace bound.
The common factor \(d\) comes from scaling both radial measures
\(d\nu=d\,dn\) and the original Mehler row's factor \(1/d\).
In particular this inequality holds for the aligned-arc objective
before making any assumption about its sign.
The priced bound is \(X+Y<-1/2000\), so
\((1+1/d)X<-1/2000\). This gives the center-rate deficit
\(d/(2000(1+d))\) on the whole modal ball.
[Signed scalar upper form (GH4)](THREE_CELL_GLOBAL_SCALAR_THROUGH_HALF.md)
· [Full-row bound on the positive trace](THREE_CELL_FULL_ROW_TILT_COMPARISON.md#centering-in-the-full-row-norm)

For a fixed balanced profile the sum of the nonconstant Hermite
weights of the aligned-arc indicators is \(2/3\), as for the
simplex, whether or not those indicators overlap. For
\(r\le781/1000\) each slope is in
\([0,(8/3)(781/1000)^3]\), by maximizing \(m r^{m-1}\).
The absolute difference of the slopes is at most the length
of that interval. In particular the entire radial-width comparison is
bounded above by
\[
 \frac{d}{1+d}\left[b_0-\frac3{28}|\pi|^2
                      +\frac73|a-a_*|^2\right]
              +\frac83(781/1000)^3|r-39/50|
\]
for \(r\le781/1000\). The replay verifies the stated strict
deficits on the band and on the larger center-rate ball.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_adverse_modal_schur.py
~~~

[Modal Schur checker](check_three_cell_adverse_modal_schur.py)
