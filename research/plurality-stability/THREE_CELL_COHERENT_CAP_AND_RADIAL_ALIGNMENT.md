# Coherent angular poses at the Gaussian noise scale

Angles are measured in turns on the probability circle. For a
three-label coloring \(F\), write \(p\) for its widths. A consecutive
arc coloring of widths \(p\) has a cyclic order and a center pose.
To define the pose, lift its three centers in cyclic order starting
with label 1 and take their mean modulo one. For the reversed order,
lift the labels in order 1, 3, 2 along the positive angular direction. Adding a common
rotation adds the same rotation to the pose.

Let \(D=|p-q|\), \(\kappa=10^{-6}\), and let \(d_{\rm pair}(F,G)\)
be the smallest sum of the two label \(L^1\) discrepancies from a
pair of consecutive arc colorings of widths \(p,q\) with the same
pose and cyclic order. Write \(R_c\) for the nonnegative loss from
the independently centered arc pair for the circular cap of radius
\(c\). If the six widths are at least \(1/4\), \(0<c\le1/5\), and
\(\|p-q\|_\infty\le\eta=\kappa c\), then
\[
 R_c(F,G)\ge \frac{D^2}{12}
           +\frac1{300}\min\bigl(d_{\rm pair}(F,G)^2,\eta^2\bigr).
                                                               \tag{CP1}
\]
Thus the sharp width loss leaves a separate quadratic reserve for
fragmentation and relative phase. Two consecutive colorings with
a common pose and order attain the sharp width loss.

## Retaining the terms in the cap proof

The centered constraint gives \(D^2\le2\eta^2\), for example by
maximizing the square of a centered vector on the six vertices of
the hexagon \(\|p-q\|_\infty\le\eta\). If \(R_c\ge\eta^2/4\),
(CP1) follows immediately. Otherwise every one-label deficit is at
most \(\eta^2/4\). Apply the
[scale-uniform inverse estimate (UC2)–(UC3)](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md#an-inverse-bound-independent-of-the-width-to-cap-ratio)
with \(C=2c,\gamma=c/8,\ell=c/64,\delta=\ell/8\).
The six widths now lie in \([1/4,1/2]\), so \(C+q_i\le9/10\)
and \(p_i+q_i-C\ge1/10>\gamma\). The other ramp margins follow from
\(|p_i-q_i|\le\eta\). The proof of the inverse uses only these
margins and \(c\le\min(C,q_i)\le2c\).

At the adjusted centers \(x_i\) the reference arcs \(P_i,Q_i\)
are within label symmetric difference \(\delta\) of the actual
sets. The half-circles through \(x_i\) each contain exactly
\(p_i/2\) of the first label. Write
\(\tau_i\) for the excess second-label mass on the right half
and \(Q_i'\) for \(Q_i\) translated by \(\tau_i\). It matches both
actual second-label half-masses. As in the original cap proof,
let \(O_{A,i},O_{B,i}\) denote the mismatch outside the \(\ell\)-tubes
at the endpoints of \(P_i,Q_i\). Set
\(e_{A,i}=|A_i\triangle P_i|\), \(e'_{B,i}=|B_i\triangle Q_i'|\).
We have
\[
 |\tau_i|\le\delta,\qquad e_{A,i}\le\delta,\qquad
 e'_{B,i}\le3\delta.
\]

The half-circle cross block cancels. On the endpoint tubes of
the same side the cap is one and on opposite sides it is zero.
Indeed the maximum same-side distance is at most \(\eta/2+2\ell<c\).
The opposite-side distances on a lift belong to
\([1/4-2\ell,1/2+2\ell]\), so their circular distance is at least
\(1/4-2\ell>c\). Hence the cross error is at most
\(\delta(O_{A,i}+O_{B,i})\).

The first one-body loss is at least both \(\ell O_{A,i}\) and
\(e_{A,i}^2/8\). For the second bound, after subtracting the endpoint
score, at most \(4v\) of the mismatch lies within endpoint distance
\(v\). The integral of \((e_{A,i}-4v)_+\) is \(e_{A,i}^2/8\),
and lies in the linear slope region. For the second one-body loss
first charge \(\tau_i^2\) for translating the arc, then apply the
same argument with \(e'_{B,i}\) and subtract the two new endpoint
scores separately on their matched halves. The shift is at most
\(\delta\), so the linear slope region includes all distances
\(v\le e'_{B,i}/4\). The remaining one-body loss is at least also
\((\ell-|\tau_i|)O_{B,i}\). Taking half of each of the two lower
bounds and paying the cross error leaves
\[
 R_c\ge \sum_i\tau_i^2+
       \frac1{16}\sum_i(e_{A,i}^2+(e'_{B,i})^2)
       +\frac{5\ell}{16} O,\qquad O=\sum_i(O_{A,i}+O_{B,i}).
\]
The three span identities of the cap proof remain valid.
The upper span is \((1-1/4)/2+4\delta<1/2\). Parts of the
participating half-circles beyond the span are separated from
their prototypes by at least \(1/8-2\delta-\eta/2>\ell\).
Consequently \(d_{ij}=(p_i+p_j)/2+e^A_{ij}\) and
\(d_{ij}+\tau_j-\tau_i=(q_i+q_j)/2+e^B_{ij}\) for consecutive
centers, with \(|e^A_{ij}|\le\sum_i O_{A,i}\) and
\(|e^B_{ij}|\le\sum_i O_{B,i}\).
Using \(\sum_i\tau_i^2=3\bar\tau^2+
\frac13\sum_{\rm cyclic}(\tau_i-\tau_j)^2\) and
\(\eta\le\ell/16\) gives
\[
 R_c\ge D^2/12+3\bar\tau^2+
                     \tfrac1{16}\sum_i(e_{A,i}^2+(e'_{B,i})^2)+\tfrac\ell4 O.
                                                               \tag{CP2}
\]

To pass to one pose, rectify the centers \(x_i\) to consecutive
centers of widths \(p\), holding their mean pose fixed. All
pairwise displacement differences are bounded by \(O_A=\sum_i
O_{A,i}\) by the span identities. Their sum of absolute values
is at most \(2O_A\), by subtracting their common mean.
Do the same for the shifted centers \(x_i+\tau_i\) of widths
\(q\). They have the same cyclic order since the shifts are
smaller than \(\delta\). The mean poses differ by \(\bar\tau\).
Rotating the second coloring to the first pose costs at most
\(6|\bar\tau|\) in label \(L^1\) distance. Rectifying the two sets
of centers costs at most \(4O\), since translating one interval
changes it by at most twice the displacement. Therefore
\[
 d_{\rm pair}^2\le
  18\sum_i(e_{A,i}^2+(e'_{B,i})^2)+48O^2+108\bar\tau^2.
\]
Here \(O\le6\delta=3\ell/4\), so the second term is at most
\(36\ell O\). The whole right side is at most 288 times the
three reserves in (CP2). This proves (CP1).
For a common pose and order, the width changes shift the three
centers by centered numbers whose pair differences are
\(\pm(p_k-q_k)/2\). Their squared sum is \(D^2/12\).
Each shift stays in the linear score range, giving equality for
the cap pairing.

## A saturated penalty for the same-angle discrepancy

For \(a\ge1\) let \(k_a=e^{a\cos(2\pi t)}/I_0(a)\), let \(R_a\)
be the independent arc loss for the unnormalized exponential,
and put \(\sigma=a^{-1/2}\). For \(u\ge0\) set
\[
       B_\sigma(u)=\min(u^2/\sigma,u),\qquad
       L=\|F-G\|_{L^1(\sigma_{\mathbb T};\ell^1)}.
\]
If all widths are at least \(1/4\), then
\[
       \frac{R_a}{I_0(a)}+ B_\sigma(D)
          \ge 10^{-21}B_\sigma(L).                            \tag{CP3}
\]
This lower bound treats large angular changes linearly.

For the proof first suppose \(D_\infty=\|p-q\|_\infty\le\kappa\sigma/16\).
Use the caps in \([\sigma/16,\sigma/8]\) in (CP1). They lie
below \(1/5\). The kernel drop on this interval is at least
\(e^a/25\). Indeed the decreases in its exponent from \(a\)
are at most \(5/64\) at the left endpoint and at least \(1/8\)
at the right endpoint, using \(8t^2\le1-\cos(2\pi t)\le2\pi^2t^2\).
Their two exponentials differ by more than
\((3/64)e^{-1/8}>1/25\). Since \(I_0(a)\le e^a\sqrt{\pi/(8a)}\),
\[
 \frac{R_a}{I_0(a)}\ \ge\
   \frac1{7500\,\sigma}
           \min\bigl(d_{\rm pair}^2,\kappa^2\sigma^2/256\bigr).
                                                               \tag{CP4}
\]
For consecutive arcs with a common pose, the same-angle
\(L^1\) difference is at most \(\|p-q\|_1\) for the three
independently centered arc pairs, plus twice the sum of the
relative shifts \(|p_j-q_j-p_k+q_k|/6\). It is therefore at
most \(3D\). It follows that \(L\le d_{\rm pair}+3D\).

For larger differences, use the
[directional discrepancy estimate (NC3)](THREE_CELL_NOISE_SCALE_ANGULAR_COHERENCE.md#the-directional-energy-controls-radial-agreement).
It gives \(L\le20 C_a(F,G)\), with \(C_a(F,G)\) the expected
label \(L^1\) discrepancy after the normalized angular noise.
Indeed use \(\ell=(2\pi\sqrt a)^{-1}\) and the upper bound on
\(I_0\) above to get \(\ell\inf_{[-\ell,\ell]} k_a\ge1/8\).
The independent arc discrepancy is at most
\(\|p-q\|_1+6\mathbb E_{k_a}|t|\le2D+6\sigma\).
The second bound follows by integrating
\(|t|e^{-8at^2}\) and using
\(I_0(a)\ge e^{-1/2}e^a/(\pi\sqrt{1+a})\).
Thus if \(L\ge80D+240\sigma\), the loss \(R_a/I_0(a)\)
is at least \(L/80\).

In the complementary range, \(D\ge\sigma\) gives \(L<320D\),
so \(B_\sigma(D)\) suffices. For \(D<\sigma\) we have
\(B_\sigma(L)\le L<320\sigma\).
If \(D\ge\kappa\sigma/16\), use
\(B_\sigma(D)\ge\kappa^2\sigma/256\).
If \(D<\kappa\sigma/16\) but \(d_{\rm pair}\ge\kappa\sigma/16\),
use the truncated term in (CP4).
In the remaining case \(L<\sigma\), and
\(L^2\le2d_{\rm pair}^2+18D^2\). Then (CP4) and the quadratic
width contribution suffice. In all cases the coefficient is
at least \(\kappa^2/10^9=10^{-21}\).

## An integrated deficit budget for competitive partitions

Fix \(9/10\le r<1\). Put \(d=1-r^2\), use \(t=|X|^2/2\),
\(s=|Y|^2/2\), \(x=\sqrt{t/d}\) and \(y=\sqrt{s/d}\).
Use \(z(x)=p(dx^2)-(1,1,1)/3\) and define
\[
       J_*=\int_0^8 x e^{-(x-1)_+^2}|z(x)|^2\,dx .
\]
Suppose the widths are at least \(1/4\) at almost every
\(x>1\), and \(S_r(A)\ge S_r(T)\).
The proof of [(WX1)](THREE_CELL_NONLINEAR_WIDTH_EXCEPTIONS.md#arbitrary-center)
bounds the positive aligned Taylor part by
\(d[16J_*+(1/70-1/100)E_{15}]\). Its comparison implies
\(E_{15}\le1600J_*\), so the entire available pressure is at most
\(24dJ_*\). The exact negative Taylor part and the actual
angular rearrangement loss are both nonnegative. Their sum
cannot exceed that pressure. On \(x,y>1\) and \(a=2rxy\ge1\),
the [saturated width debit](THREE_CELL_NONLINEAR_EXTERIOR_WIDTH_COMPARISON.md#retain-the-exact-negative-taylor-factor)
is at least \((1/24)W e^a\min(D^2,D/\sqrt a)\), using
\(W=d^{-1}e^{-r^2(t+s)/d}\) against \(d\nu(t)d\nu(s)\).
Since \(e^a/I_0(a)\ge\sqrt a\), (CP3) gives
\[
 \iint_{\substack{x,y>1\\a\ge1}}
           W I_0(a) B_{a^{-1/2}}\!\left(
             \|F_x-F_y\|_{L^1(\sigma_{\mathbb T};\ell^1)}
            \right)d\nu(t)d\nu(s)
             \ \le\ 576\cdot10^{21}\,dJ_* .                    \tag{CP5}
\]
Here \(F_x\) is the slice at noise coordinate \(x\).
The bound holds for every competitive balanced partition
with the exterior floor, including actual maximizers satisfying
that floor. No score-chart assumption is required.
