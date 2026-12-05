# Closed type seam energy and balanced orbit exchanges

Consider a balanced planar Gaussian noise-stability maximizer,
at rate \(0<r<1\). Write \(s=\sqrt{1-r^2}\), \(d=s^2\),
\(L=\Delta-x\cdot\nabla\) and \(d\nu=\phi_2\,d\mathcal H^1\)
on its interfaces. The closed-interface comparison below
applies to any bounded Jordan domain \(D\) with regular
analytic boundary carrying a fixed ordered pair of labels.
It permits other interfaces inside \(D\).
In the no-two-equal rotation-orbit branch it applies to a
closed type seam in either nonmerged phase. Use the fixed
adjacent labels of the continued seam and choose the
nonmerged phase once for the whole seam.
[Local type seam continuation](THREE_CELL_CYCLIC_TYPE_SEAM_CONTINUATION.md)

## CS1. Small closed interfaces are excluded by stability

Suppose \(D\) lies in \(B_\delta(x_0)\), and let
\(R_+=|x_0|+\delta,\ R_-=(|x_0|-\delta)_+\).
At a maximizer a necessary inequality for the closed seam is
\[
 4\exp\left[
   \left(\frac12+\frac r{1+r}\right)R_-^2
       -R_+^2-\frac{2r\delta^2}{1-r^2}\right]
     \ \le\ \frac{4r}{e}+\sqrt{\frac2\pi}\,sR_+.             \tag{CS1}
\]
To prove it, orient the binary score difference \(g=T_r(1_i-1_j)\)
so \(-\partial_n g=a>0\) on the seam, taking \(n\) as the
outward normal to \(D\). The adjacent labels are fixed, so the
same choice works on the whole seam. By the augmented second
variation (G1), test with constant speed on this branch and
zero on every other branch. This is allowed without a first-order
volume constraint. The extra-coordinate odd mode in (G1)
takes care of volume. The interface self interactions have
label-vector inner product 2. Thus
\[
 2r\inf_{\partial D\times\partial D}M_r\,\nu(\partial D)^2
 \le \int_{\partial D} a\,d\nu
 =-\int_D Lg\,d\gamma .
\]
Tangencies to other branches do not affect the integral;
one may omit neighborhoods of the finite junctions and pass
to the limit using the bounded-measurable version of (G1).
[Augmented second variation and admissible speeds](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds)

For \(h=1_i-1_j\) with \(|h|\le1\), writing
\(Y=rx+sZ\) and \(Z\sim N(0,I_2)\), differentiation of the
Gaussian density gives
\[
 Lg(x)=\mathbb E\left[\left(
       \frac{r^2}{s^2}(|Z|^2-2)-\frac r s x\cdot Z
                    \right)h(Y)\right].
\]
Since \(\mathbb E|\chi_2^2-2|=4/e\) and
\(\mathbb E|x\cdot Z|=\sqrt{2/\pi}|x|\), the absolute bulk
integral is at most
\(\gamma(D)[(4/e)r^2/d+\sqrt{2/\pi}(r/s)R_+]\).
The first expectation follows by doubling
\(\int_2^\infty\mathbb P(\chi_2^2>t)\,dt=2/e\).
The Gaussian perimeter satisfies, by Euclidean isoperimetry,
\[
 \nu(\partial D)^2\ \ge\
              2 e^{-R_+^2+R_-^2/2}\gamma(D).
\]
Here the boundary density is bounded below by
\((2\pi)^{-1}e^{-R_+^2/2}\), and the area density above
by \((2\pi)^{-1}e^{-R_-^2/2}\).
Finally
\[
  M_r(x,y)=d^{-1}\exp\left[\frac{r(|x|^2+|y|^2)}{2(1+r)}
                               -\frac{r|x-y|^2}{2d}\right].
\]
Use \(|x-y|\le2\delta\), cancel \(\gamma(D)>0\), and multiply
by \(d/r\) to obtain (CS1).

For \(r\in[22/25,97/100]\), (CS1) excludes every
\(\delta\le1/20\) with \(|x_0|\le2\). It suffices to check
\(\delta=1/20\). For \(R=|x_0|\ge\delta\), the exponent on
the left is at least
\[
 -\frac{3}{94}R^2-\frac{185}{47}R\delta
                      -\frac{3}{94}\delta^2-\frac{2r}{d}\delta^2
                    >-\frac{61}{100}.
\]
The lower coefficient \(1/2+r/(1+r)\ge91/94\) and
\(2r/d\le19400/591\) suffice. For \(R<\delta\) the exponent
is at least \(-4\delta^2-(2r/d)\delta^2>-61/100\).
The resulting left side exceeds \(2.15\) by the alternating
cubic bound for \(e^{-61/100}\). The right side is below
\((3/2)r+(41/25)s\), a decreasing function for
\(r\ge22/25\). At \(22/25\), \(s<19/40\) and this bound
is \(2.099\). Thus the exclusion is uniform on the band.
There is no isolation-width assumption or bound on the
number of internal interfaces.

## CS2. A mass floor for closed seams in a bounded window

Suppose \(D\subset B_M\) and \(\ell=\mathcal H^1(\partial D)\).
Set \(h=s/\sqrt r\). Divide the seam into
\(N=\lceil \ell/h\rceil\) arcs of equal arclength.
All pairs on a single arc satisfy \(M_r\ge d^{-1}e^{-1/2}\).
Keeping only those pairs in (G1) gives a stronger bound
when the diameter is large. Indeed
\[
 \sum_{\text{arcs }I}\nu(I)^2\ge
    (2\pi)^{-2}e^{-M^2}\frac{\ell^2}{N}
 \ge \tfrac12(2\pi)^{-2}e^{-M^2}\ell\min(\ell,h).
\]
Use the divergence and generator bound from (CS1) again to get
\[
 \gamma(D)\ \ge\
 \frac{e^{-1/2-M^2}\,\ell\min(\ell,h)}
      {4\pi^2[(4/e)r+\sqrt{2/\pi}\,sM]} .                    \tag{CS2}
\]
For \(M=2\) and \(r\in[22/25,97/100]\), (CS1) forces
\(\operatorname{diam}D>1/20\), by centering at any point in
\(D\). Hence \(\ell>1/10\). Also \(h>6/25\), and (CS2)
implies \(\gamma(D)>1/900000\). The coarse constants
\(e^{-9/2}>1/100\), \(4\pi^2<40\), and the bound \(2.099\)
on the remaining denominator suffice. Thus even a long
thin closed branch wholly inside \(B_2\) must enclose
a positive minimum Gaussian mass on the whole band.

## CS3. Exact whole-orbit exchanges

In this section assume the merged no-two-equal branch.
Let \(D\) consist of three disjoint rotated copies \(D_k=R^kD_0\),
each with all-equal label \(i\). Let \(E\) consist of three
disjoint rotated copies \(E_k=R^kE_0\), with pure cyclic labels
\(\omega^k j\). Assume \(D,E\) are disjoint and
\(\gamma(D)=\gamma(E)\). These assumptions allow both homogeneous
closed islands and measurable subsets. Put \(w_X=i1_X\) and
\(v_X=\sum_{k=0}^2\omega^k j_X1_{X_k}\) for \(X=D,E\),
where \(j_E=j\) and \(j_D\) can be any cubic root.
Let \(U\) denote the cyclic field outside \(E\) and \(W\) the
all-equal field outside \(D\). Use
\(Q(h)=\langle h,T_rh\rangle_{\gamma_2}\) with complex conjugation
in the first slot and write \(B_X=\langle1_{X_0},T_r1_{X_1}\rangle\).
An exactly balanced ordinary competitor converts \(D\) into
\(v_D\) and \(E\) into \(w_E\), keeping everything else.
The pure-to-mono and mono-to-pure volume transfers cancel
because the whole supports have equal mass.

Orthogonality of the trivial and positive rotation characters
removes all mixed terms in the expansion. Each self-energy
difference \(Q(v_X)-Q(w_X)\) is \(-9B_X\):
the diagonal terms are identical, and the six ordered
off-diagonal terms have real root product \(-1/2\) in
the cyclic assignment and \(1\) in the all-equal assignment.
Maximality therefore gives the exact necessary inequality
\[
 9(B_E-B_D)
  +2\operatorname{Re}\big[
   \langle v_D-v_E,T_rU\rangle+
   \langle w_E-w_D,T_rW\rangle\big]\le0.                    \tag{CS3}
\]
One may maximize over the three choices of \(j_D\).
This gives a finite balanced type exchange keeping the
actual exterior interactions and the orbit self-energy
difference in one expression.

In contrast, permuting the pure labels on just \(E\)
does not change any interaction within \(E\), since the
three labels remain distinct there. Interactions with
the all-equal exterior are invariant under every such
permutation: for any all-equal label the three \(E_k\)
have the same integrated interaction by rotation.
The interaction table of the three \(E_k\) against the
three cyclic exterior labels is circulant. The three
cyclic permutations therefore compare the three entries
in its first row. Each of the other three permutations
uses their sum and gives no stronger condition than
requiring the original diagonal entry to dominate the
other two entries. This explains the limitation of
pure orbit permutations without a type change or
outside coupling.

## CS4. A smooth scalar type calibration

Use the adjusted complex scores \(a,b\) of the merged
branch in the notation of (MP1). The smooth rotation-invariant
function
\[
                         H=|a|^2-|b|^2
\]
is strictly positive at strict all-equal points and strictly
negative at strict cyclic points. To prove the first assertion,
normalize the observed all-equal label to 1. Its simultaneous
winner inequalities say
\[
 \operatorname{Re}((1-\bar k)a)>
         \max_{\zeta^3=1}[-\operatorname{Re}((1-\bar k)\zeta b)],
 \qquad k=\omega,\omega^2 .
\]
Rotate \(b\) by a cubic root and, by conjugating both fields
if needed, let \(0\le\theta=\arg b\le\pi/3\).
If \(b=0\), the assertion is immediate. Otherwise set
\(\eta=\min(\theta,\pi/3-\theta)\). The two right sides
are \(\sqrt3|b|\cos(\eta-\pi/6)\) and
\(\sqrt3|b|\cos(\eta+\pi/6)\), by maximizing the three
cosines. Their two boundary lines meet at
\(a_0=|b|e^{-i\eta}\).
Thus \(a-a_0\) lies in the cone
\(\operatorname{Re}(a-a_0)>|\operatorname{Im}(a-a_0)|/\sqrt3\).
The dot product of \(a_0\) with any vector in that cone is
nonnegative, since \(\arg a_0\in[-\pi/6,0]\).
Consequently \(|a|>|a_0|=|b|\).
Rebase the phase variants by their global label rotations
to interchange \(a,b\), proving the cyclic assertion.

On a type seam let the normalized values be \(\bar j b=x+iy\)
and \(\bar i a=x-iy\) as in (MP1), and orient the seam normal
outward from the all-equal region. Write \(a_+,a_-\) for the
two ordinary positive pair-score slopes in the two nonmerged
phases, enumerated as their normalized phases \(\omega,\omega^2\).
Then
\[
      -\partial_n H
        =(x+\sqrt3\,y)a_+ +(x-\sqrt3\,y)a_-\ \ge0.            \tag{CS4}
\]
Indeed set
\(p=\partial_n\operatorname{Re}(\bar j b-\bar i a)\) and
\(q=\partial_n\operatorname{Im}(\bar j b+\bar i a)\).
The ordinary pair gaps have a factor \(2/3\) in the complex
encoding, giving \(a_\pm=p\pm q/\sqrt3\).
Differentiating \(H\) gives the displayed formula, and (MP1)
gives \(x\ge\sqrt3|y|\).
On a bounded all-equal component \(\Omega\) with the locally
finite analytic seams, Gaussian divergence therefore gives
\[
  \int_{\partial\Omega}
       [(x+\sqrt3y)a_++(x-\sqrt3y)a_-]\,d\nu
       =-\int_\Omega L H\,d\gamma .
\]
The analytic function \(H\) is the same through all internal
label changes, so internal all-equal label interfaces do
not enter this identity. Holes are oriented by the outward
normal from \(\Omega\). One may omit small disks about any
finite junctions and pass to the limit by smoothness of \(H\).
This is a weighted type-boundary flux estimate, with the
entire actual all-equal region on the bulk side rather than
the region enclosed by one branch. The weights may vanish
at seam score degeneracies.

## CS5. Ordered exterior sources exclude a closed seam

Let \(\Gamma=\partial D\) have cyclic-side label \(j\), and let
\(C_+,C_-\) denote the cyclic sources with labels \(j\omega\)
and \(j\omega^2\). The normalized imaginary score
\((\sqrt3/2)T_r(1_{C_+}-1_{C_-})\) is constant on \(\Gamma\)
by (MP2). It cannot be constant if there is a vector \(v\ne0\)
such that \(v\cdot y\ge r\sup_{x\in D}v\cdot x\) for
almost every \(y\in C_+\), and \(v\cdot y\le
r\inf_{x\in D}v\cdot x\) for almost every \(y\in C_-\).
The conditional derivative in direction \(v\) then has
strict positive sign on \(D\), by the factor
\((r/d)(v\cdot y-r v\cdot x)\) in the derivative of
the conditional density. The strictness uses the positive
masses of both cyclic labels and the nullity of a hyperplane.
A chord interval across \(D\) in direction \(v\) has both
endpoints on \(\Gamma\), contradicting the constant trace.

If the trace is zero, the weaker separation
\(v\cdot C_+\ge h\ge v\cdot C_-\) for a fixed scalar
threshold \(h\) suffices. Multiplying the score difference by
\(\exp(r^2|x|^2/(2d)-(r/d)h\,v\cdot x)\) preserves the
zero level and makes its \(v\)-derivative strictly positive
by the factor \(v\cdot y-h\) when \(v\) is a unit vector.
The same chord argument applies. The zero-trace hypothesis
holds when the seam passes through a common zero of \(a,b\),
or when (MP2) pins the trace at a different seam with the
same all-equal label.

Large off-origin closed branches with intermingled exterior
sources and noncompact branches remain open. No unconditional
correlation endpoint changes.
