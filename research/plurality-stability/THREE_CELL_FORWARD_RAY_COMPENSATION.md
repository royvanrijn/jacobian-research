# Weighted compensation on missing Gaussian simplex rays

Fix \(0<r<1\). Let \(A\) be an actual balanced planar
Gaussian noise-stability maximizer that agrees outside a
compact set with a centered regular simplex \(T\).
Suppose \(A\ne T\), that \(A\) ties \(T\) at \(r\), and
that simplex-optimal correlations approach \(r\) from
the right. Then a missing reference pair wall cannot
always regain both incident labels within calibrated
transverse distances from the wall. The weighted length
of the slices that fail this test has to pay for surface
increases on the other slices and for interfaces outside
the test tubes.

This condition allows arbitrary changes off the test
tubes. In particular it can exclude a compact tie
regardless of the total measure of its discrepancy.

## Reference ray weights and crossing costs

Write \(U_i^T=T_r1_{T_i}\) and \(B_i=-r^{-1}\nabla U_i^T\).
In the active plane put
\[
             w_{\ell m}(x)=\phi_2(x)|B_\ell(x)-B_m(x)| ,
\]
where \(\phi_2\) is the standard planar Gaussian density.
Thus \(W_r(A;T)\) is the sum of the integrals of
\(w_{\ell m}\) over the ordinary pair interfaces of \(A\)
using Euclidean arclength. The weighted perimeter bound
at a nonsimplex right contact gives
\[
                  d_r=S'_r(T)-W_r(A;T)>0 .              \tag{RC1}
\]
Moreover \(d_r\) has a uniform positive lower bound over
these contacts on a fixed compact correlation interval.
[The weighted perimeter bound and its uniform deficit](THREE_CELL_WEIGHTED_PERIMETER_CONTACT.md#the-simplex-weight-and-its-equality-case)

For each reference pair \(i,j\) write \(k\) for its
spectator. Let \(\tau_k=-v_k\) be the forward ray
direction, where \(v_k\) is the unit center of \(T_k\).
Use coordinates \(x=s\tau_k+v n_k\) with \(T_i\)
on the \(v>0\) side near the ray. Put \(a_k(s)=w_{ij}(s,0)\)
for \(s>0\), and write
\[
 h_k(s)=U_i^A(s,0)-U_k^A(s,0),\qquad J_k=\{s>0:h_k(s)<0\}.
\]
The full \(i,j\) score equality holds on the ray and
the centered prices are zero. The reference ray remains an
actual \(i,j\) wall on \(\{h_k>0\}\), up to surface-null
sets, and is absent on \(J_k\) because the spectator
strictly wins there. The zeros of \(h_k\) are isolated
by analyticity and its positive far-tail limit.
An isolated equality point contributes zero arclength,
even when the tie is dormant. Therefore, writing
\(W_{\mathrm{off}}\) for the total weight of actual interfaces
away from the three forward reference rays,
\[
 W_r(A;T)=S'_r(T)-\sum_k\int_{J_k}a_k(s)\,ds
                                  +W_{\mathrm{off}}.      \tag{RC2}
\]
Here \(W_r(T;T)=S'_r(T)\) is the reference equality in the
weighted perimeter bound.
[Actual walls and isolated ties on the reference rays](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#genuine-triple-points-on-the-reference-lines)

At any \(s>0\) the three nonzero distances
\(w_{ij}(s,0),w_{ik}(s,0),w_{jk}(s,0)\) satisfy strict
triangle inequalities. The reference \(i,j\) gradients
differ by a nonzero normal vector. The other two
differences \(B_i-B_k\) and \(B_j-B_k\) have equal,
nonzero tangential components. Indeed the pair reflection
makes the tangential derivatives of \(U_i^T,U_j^T\)
equal, whereas
\[
       \partial_s U_k^T(s,0)=\frac r{1-r^2}
        \mathbb E[(Y\cdot\tau_k-rs)1_{T_k}(Y)\mid X=s\tau_k]<0
\]
because \(T_k\subset\{y\cdot\tau_k\le0\}\). Their common
tangential difference from the spectator is nonzero
since the three scores sum to one. Thus the three
vectors \(B_i,B_j,B_k\) form a noncollinear triangle.

Choose a positive measurable width \(\eta_k(s)<s/2\)
and define
\[
 \begin{split}
 m_{\ell m,k}(s)&=\min_{|v|\le\eta_k(s)} w_{\ell m}(s,v),\\
 g_k(s)&=m_{ik,k}(s)+m_{jk,k}(s)-a_k(s).
 \end{split}
\]
Choose the width small enough that the three minimum
weights retain strict triangle inequalities and \(g_k(s)>0\).
Continuity and the strict inequalities at \(v=0\) allow
this for every \(s>0\), for example by choosing the first
dyadic width below \(s/2\) with both properties. On any
compact subinterval of \(s>0\) and compact positive
correlation band a single positive width suffices.
The three forward tubes \(|v|<\eta_k(s)\) about
their respective rays are disjoint because their angular
half-widths are less than \(\arctan(1/2)\).

## The compensation inequality

A slice \(s\in J_k\) is good if label \(j\) has positive
line measure in \(-\eta_k(s)<v<0\) and label \(i\)
has positive line measure in \(0<v<\eta_k(s)\).
Let \(G_k\) be the good missing slices and put
\(D_k=J_k\setminus G_k\). Then
\[
     \sum_k\int_{D_k} a_k(s)\,ds
          \ \ge\ d_r+\sum_k\int_{G_k}g_k(s)\,ds
                                      +W_{\mathrm{out}}, \tag{RC3}
\]
where \(W_{\mathrm{out}}\) is the weight of off-ray
interfaces outside the three test tubes.
One may leave some longitudinal intervals untested.
Their missing slices are then all included in \(D_k\).

To prove (RC3), use coarea on each regular pair arc
with the longitudinal coordinate \(s\), whose tangential
derivative has magnitude at most one. On almost every
good missing slice there are strict points of the
two incident reference labels in the prescribed half
intervals. Moving along the transverse segment between
them traverses a chain of actual pair transitions
from \(j\) to \(i\) that visits \(k\), since \(k\)
strictly wins at \(v=0\). This assertion uses the
strict-winner representative only up to null sets.
On almost every slice the analytic pair contrasts
have isolated zeros on every compact transverse segment.
Slices where a contrast vanishes identically are null,
by analyticity and nonidentity of the planar contrast.
The actual changes of the strict labels contribute
pair-wall crossings for coarea. Genuine junctions and
the critical values of longitudinal projection along
regular arcs can be discarded from the slice calculation.
[Regular pair arcs and genuine triple junctions](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

Every crossing in the tube costs at least the
corresponding \(m_{\ell m,k}\). The triangle inequalities
for these three minima imply that a chain from \(j\)
to \(k\) costs at least \(m_{jk,k}\), and one from
\(k\) to \(i\) costs at least \(m_{ik,k}\).
The total on the slice is therefore at least
\(a_k(s)+g_k(s)\). These crossings are off the
reference rays since the tube meets only its own
ray and the slice is missing that wall. Disjointness
of the tubes gives
\[
           W_{\mathrm{off}}\ge
             W_{\mathrm{out}}+
                       \sum_k\int_{G_k}(a_k(s)+g_k(s))\,ds.
\]
Substitution in (RC2) yields (RC3).
For example, if every missing slice is good up to
null sets, there is no nonsimplex right tie under
this condition. No bound on discrepancy measure
inside or outside the tubes is used.

At an exposed reflected cap, one can choose a uniformly
positive admissible tube width near the terminal point.
The cap width tends to zero there, so the resulting
good-slice gap is strictly positive on a terminal
interval. The compensation must then come from
different slices.
[The forward exposed cap](THREE_CELL_FORWARD_EXPOSED_CAP.md#equality-of-the-two-cap-halves)

## Uniform thickness on a bounded longitudinal range

Fix a compact correlation band \(I\subset(0,1)\) and
let \(d_I>0\) be the uniform lower bound in (RC1).
The weights \(a_k(s)\) are uniformly bounded by a
constant times \(e^{-s^2/2}\), by the uniform bound
on the reference Gaussian score gradients.
Choose \(0<a<b<\infty\) so that the total reference
weight outside \([a,b]\), summed over the three rays,
is less than \(d_I/2\) for every \(r\in I\).
Test only the longitudinal interval \([a,b]\),
using one width \(\eta>0\) small enough for the
crossing comparison throughout the band and for
\(\eta<a/2\). Equation (RC3) then gives
\[
                   \sum_k\int_{D_k\cap[a,b]}a_k(s)\,ds
                                       \ge d_I/2 .       \tag{RC4}
\]
In particular for some reference ray a set of missing
slices of uniformly positive longitudinal measure has
one entire calibrated half-strip assigned away from
the corresponding reference label, up to slice-null
sets. The conclusion refers to absence of a correct
label almost everywhere on that interval, so it does
not require any choice of labels at tie points.

On each such slice, the opposite half-line also
has a definite transverse Gaussian mass of changes.
Indeed the forward reference slice has only labels
\(j,i\) on its negative and positive halves. For
\(f=1_{A_i}-1_{A_j}\), deconvolution gives
\[
    \int_{v>0}(1-f(s,v))g_\sigma(v)\,dv
          =\int_{v<0}(1+f(s,v))g_\sigma(v)\,dv ,
            \qquad \sigma^2=1-r^2 .
\]
An absent correct label on a half-strip of width
\(\eta\) makes the corresponding integral at least
\(\int_0^\eta g_\sigma(v)\,dv\).
The opposite integral counts each change with
weight at most two, so the changed transverse
Gaussian mass there is at least half this amount.
The equality and the mass bounds are for almost
every such slice.
[Exact weighted pair slices, CD1](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)
