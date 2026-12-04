# What scalar proximity can establish for the width cube

Use \(r\in[.90,.91]\), \(h=\sqrt{1-r^2}\), \(q_0=4\cdot10^{-6}\),
and \(\delta=q_0h\). The conditional width-cube comparison asks
for every angular label mass to be at least \(1/4\) almost everywhere
outside \(B_\delta\). Scalar Gaussian label mismatch cannot imply
this. For a stationary winner, an additional small centered
adjusted-score vector gives an explicit inner certificate.

## An exact balanced obstruction to scalar proximity

Choose the common boundary ray of two reference simplex labels
\(1,2\), and use angles positive into label 1. In \(T_1\) take the
wedge with angles \([\pi/10,3\pi/10]\) from that ray. Its angular
mass is \(1/10\). Reflection in the pair line maps it to the
corresponding wedge in \(T_2\).

Take an arbitrarily thin annulus \(\mathcal R\subset
\{2\delta<R<3\delta\}\), and split its radial interval into
two intervals of the same Gaussian radial mass. On the first
relabel the chosen \(T_1\) wedge as label 2. On the second relabel
its \(T_2\) reflection as label 1. All other labels are unchanged.
The resulting ordinary partition \(A\) is exactly balanced.
Its mismatch \(D\) from \(T\) is \(1/10\) times the radial mass
of \(\mathcal R\), so \(D\) can be arbitrarily small and positive.
On each of the two open intervals one of labels 1,2 has angular
mass \(1/3-1/10=7/30<1/4\). Thus the violation has positive radial
measure, rather than occurring on an exceptional single circle.

These examples can also have arbitrarily small positive stability
deficit. Put \(U_i=T_r1_{T_i}\). The reference pair gradient has
uniform norm at most \((r/h)\sqrt{2/\pi}\) by Gaussian differentiation,
and \(U_1-U_2\) vanishes on the full pair line. The gradient therefore
bounds the reference score loss of every altered point by
\((r/h)\sqrt{2/\pi}\,3\delta\). If \(e=1_A-1_T\) is the
vector of indicator transfers, the exact difference identity gives
\[
 S_r(T)-S_r(A)=2L-\langle e,T_r e\rangle,\qquad
 2L\le6q_0 D ,
\]
where \(L=-\langle e,T_r1_T\rangle\) is the reference score regret.
The last quadratic term is nonnegative.

For strict positivity at sufficiently small \(D\), the pair
normal derivative on \(B_{3\delta}\) is at least \(r/(2h)\).
Its value at zero is \(3r/(2\sqrt{2\pi}h)\), and its variation
is at most \(3r^2\delta/h^2\), by the conditional Gaussian Hessian
bound \(r^2/h^2\). The altered wedges have normal depth at least
\(2\delta\sin(\pi/10)>.6\delta\). Thus \(2L>.6r q_0 D\).
On \(B_{3\delta}^2\) the relative Mehler kernel is bounded by
\(h^{-2}e^{9r q_0^2}<7\), and each transfer vector has norm
\(\sqrt2\). Hence \(\langle e,T_r e\rangle\le14D^2\).
For \(D<q_0/40\), these estimates give
\[
                    0<S_r(T)-S_r(A)\le 2.4\cdot10^{-5}D .
\]
This construction disproves an implication from arbitrarily small
scalar mismatch and small absolute stability loss to the width cube.
It uses ordinary balanced partitions and does not assert that they
are stationary or tied maximizers.

## A necessary adjusted center estimate for actual winners

For an adjusted-score winner write
\[
 H_{ij}(x)=T_r(1_{A_i}-1_{A_j})(x)-(\beta_i-\beta_j).
\]
Its global Lipschitz bound is
\((r/h)\sqrt{2/\pi}\). This follows by conditioning and differentiating
a pair contrast whose values are in \([-1,1]\).

If every label has positive angular mass on almost every circle
arbitrarily close above \(\delta\), then
\[
                  |H_{ij}(0)|\le r\sqrt{2/\pi}\,q_0
                                      \qquad(i\ne j).       \tag{CBW1}
\]
Indeed if \(H_{ij}(0)>0\), find winning points of label \(j\) on
a sequence of such circles tending to \(\delta\).
At them \(H_{ij}\le0\), giving the estimate by the Lipschitz
bound. Use label \(i\) for a negative center difference.
Thus the width-cube hypothesis itself requires adjusted center
differences of order \(3\cdot10^{-6}\) or smaller even before
using its lower bound \(1/4\).

## A conditional certificate for the inner part of the cube

Let \(D\le4\cdot10^{-4}\) be the Gaussian label mismatch
of an adjusted-score winner \(A\) from a centered reference
simplex, and assume
\[
                       \max_{i\ne j}|H_{ij}(0)|\le3.4\cdot10^{-7}.
                                                               \tag{CBW2}
\]
Then each angular label mass is at least \(1/4\) on almost every
circle \(\delta\le R\le .02\).

For the gradient comparison let
\(L_T=3r/(2\sqrt{2\pi}h)\), and let \(n_{ij}\) be the unit
normal into \(T_i\) across the supporting line for the pair.
At zero the reference pair gradient is \(L_T n_{ij}\).
At all points with \(|x|\le R\), the raw perturbation gradient
of the pair is bounded by
\[
          2D\,h^{-2} e^{R^2/2}\left(\frac1{h\sqrt{\mathrm e}}+R\right).
                                                               \tag{CBW3}
\]
To see this, complete the square in the relative
Mehler kernel, obtaining
\(M_r(x,y)=h^{-2}e^{|x|^2/2}
e^{-r^2|y-x/r|^2/(2h^2)}\).
Its derivative in the observation variable has vector factor
\(r(y-rx)/h^2\). The pair-indicator error has magnitude at
most two on the mismatch set. Use
\(\sup_{u\ge0}u e^{-(r/h)^2u^2/2}=h/(r\sqrt{\mathrm e})\)
and \(|x/r-rx|=h^2|x|/r\) to obtain the bound.

For \(R\le.02\), the reference Hessian contribution
\(r^2R/h^2\) is less than \(.074L_T\) on \([.90,.91]\).
Formula (CBW3) is less than \(.006L_T\), using
\(h>.414\), \(\sqrt{2\pi}<2.507\),
\(\sqrt{\mathrm e}>1.64\), and \(e^{.02^2/2}<1.001\).
The whole gradient difference from \(L_T n_{ij}\) is
therefore less than \(.09L_T\). Also (CBW2) divided by
\(L_T\delta=(3r/(2\sqrt{2\pi}))q_0\) is less than .16.
For a point at radius \(R\ge\delta\) in the reference
\(i\)-sector, at angular distance at least \(\pi/12\) from
both boundaries, each reference normal coordinate is at
least \(R\sin(\pi/12)>R/4\). Integrate the gradient along
the segment from zero to the point. Each adjusted contrast
\(H_{ij}\) then strictly favors label \(i\), with the two
possible errors bounded by \((.09+.16)L_T R\).
The interval remaining in the reference sector has angular
length \(2\pi/3-2(\pi/12)=\pi/2\), giving the claimed mass.

## Scope of the bridge

The last pure cone in the directed \(4\cdot10^{-4}\) basin
already has half-angle greater than \(45^\circ\), so it
supplies the far part \(R\ge3.4\) of the cube within that
basin. The inner bound above illustrates the small adjusted
center estimate a proof needs. The scalar posterior and price
bounds of that basin only give errors of order \(D\) at zero,
far above (CBW2) at its upper end. In fact membership in the
known full basin already implies the simplex for an actual
global maximizer. The conditional inner certificate is
therefore a decomposition of what could be used after deriving
an independent score-geometric estimate; it does not exclude
competitors outside the known basin. No implication from
scalar \(D\) alone or a new unconditional rate interval is
claimed.

[Conditional width cube](THREE_CELL_WIDTH_CUBE_COMPARISON.md)
· [Directed larger winner basin](THREE_CELL_LARGER_WINNER_BASIN.md)
