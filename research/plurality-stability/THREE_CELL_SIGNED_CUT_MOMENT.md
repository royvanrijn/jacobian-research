# The first moment of the original cut and the mass correction

Consider the adjusted triple ties of [ACA1–ACA3](THREE_CELL_ANGULAR_CANCELLATION.md)
in \(B_{6.3}\) for an ordinary balanced planar three-cell maximizer.
Use \(0<e=\sqrt{2(1-r)}\le5\cdot10^{-9}\), coordinates \(p+ex\)
at such a tie, and \(f=\phi(0)\) for standard normal density
\(\phi\). Write \(K(q)\) for the ordered unit cut touching the
radius-\(q\) disk. Set
\[
 s=4000,\quad s\le q\le1232000,\quad
 S(q)=K(q)/(2f),\qquad E(q)=S(q)-3q+830 .
\]
Thus \(E\ge0\) by ACA2. Consider **any** three distinct jumps
on the boundary with the three labels in consecutive arcs.
Let \(w\) be the norm of the sum of the three unit jump directions,
and \(T\) their exterior mismatch in [TRF (3)](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range).

**SCM1–SCM2.** The following comparison is uniform over these
traces, without a topology hypothesis on the partition.
\[
                 E(q)+qw^2/12\le1820(1+e^2q^3)+3.28T .         \tag{1}
\]
The sharper bound (8) below retains the constants before
separating the scales. In particular there is no \(eq^2\)
debit in (1). The barycenter comparison of ACA1 absorbs the
angular moment of the replacement. To control the original
cut, a single integral over the inner radii pays both its
first moment and the imbalance of the actual label areas.
Only the imbalance enters the volume correction.

**SCM3.** In ACA2 one can take sorting excess below .179 and
positive signed mixed integral \(I_+<.14\). The improvement
is on the input to the local comparisons. The unrestricted
rate interval of ACA4 is unchanged here.

## SCM1. A common integral on the inner circles

Use the smoothed probabilities \(u_i\), clock scores \(v_i\),
\(U=\sum u_i(1-u_i)\) and
\(M(t)=\int_{\partial B_t}U/(2f)\) of
[SAH2 (4)–(5)](THREE_CELL_SECTOR_ANCHORS.md#a-pointwise-bound-on-circular-energy).
All circle integrals use arclength. By [sharp smoothing](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
\(U/(2f)\) dominates half the sum of the absolute tangential
derivatives of the clocks, pointwise. Also \(\sum v_i\le1\)
and \(1-v_i\le1.2(1-u_i)\).

For \(s\le t\le q\) use the cyclic trace of
[MF4](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md#find-a-good-boundary-trace)
at confidence .95 in the clocks. Take a jump halfway across
each gap between successive different confident runs. This
choice is measurable, for instance by locating the closed
confidence sets on rational subarcs by maxima, then taking
the successive first and last hits. There are finitely many
changes by bounded variation. Let \(T_t\) denote the trace
extended radially and \(B_t^*\) its exterior mismatch.
By TRF (3),
\[
                      \int_s^q B_t^*dt\le74q.                  \tag{2}
\]
Indeed \(K(t)\le3.45t\) by ACA2 through the needed extra 60
units. The integral of \(1-v_{A(x)}\) on the disk is at most
\(2.4K(t)<8.34t\), and the disk variation is below \(4.4t\)
allowing 40 extra units. The arclength and upper radius ratios
are at most 1.005, and \(1.005^2(21f(8.34)+4.4/4)<74\).

Call a radius good if \(M(t)<5\) and there are exactly three
runs with all labels present. Put
\[
 \delta(t)=M(t)-3+300/t,\qquad
 L(q)=\int_{[s,q]\ {\rm good}} t w_t\,dt ,
\]
where \(w_t\) refers to the jumps of \(T_t\).
Then \(\delta\ge0\) always and \(\delta\ge.90\) off the good
set. In fact the mass proof of SAH2 works down to \(s\) since
\(.04(1-20/s)(1-2\phi(8)/8)/(1+20/s)>.038\).
When \(M<5\), the sum of peak deficits of the three clocks
is below \(1.2(2f)5/(.038t)<127/t<.05\), so every label is
confident somewhere. A repeated run gives the extra .90
in SAH2 (5).

### A signed circular comparison

For unit \(n\), on \(\partial B_t\) put \(a(x)=1-n\cdot x/t\)
and \(B(t)=\int_{\partial B_t}aU/(2f)\). At a good radius
\[
                         B(t)\ge3-w_t-610/t .                  \tag{3}
\]
Choose a maximum of each clock in its run. On the positively
oriented interval from the maximum for \(i\) to the next one
for \(j\), use the signed derivative \(d(v_j-v_i)/2\) as
lower bound on half the sum of the absolute derivatives.
Replace the clocks in this signed integral by the step trace
and integrate the difference by parts. The trace contributes
\(a\) at its jump. The total endpoint loss is at most four
times the sum of peak deficits since \(0\le a\le2\).
For \(d\) half the label \(\ell^1\) distance the remaining
loss is at most \(t^{-1}\int d(v,T_t)\). Pointwise
\(d(v,T_t)\le1-v_{T_t}\le1.2U/.05\). Indeed at a confident
point \(u_{T_t}\ge1/2\) by monotonicity and symmetry of the
clock. Use \(1-v_{T_t}\le1.2(1-u_{T_t})\). Elsewhere
\(\sum u_i(1-v_i)\ge.05\). Thus the integral is below 96.
Summing the jump values proves (3). On all circles we have
\(B\ge0\). In particular
\[
    M(t)-B(t)\le4.34\delta(t)+610/t+
                         \mathbf1_{\rm good}(t)w_t ,
\]
using \(1+3/.90<4.34\) on bad radii.

### From smoothed circles to the actual midpoint

Let \(\mathcal M(q)\) be the vector integral of pair midpoints
against the ordered unit cut touching \(B_q\), restricted to
displacements through 32 and divided by \(2f\). Put
\(D=E(q)+250+300\log(q/s)\). Then
\[
      |\mathcal M(q)|\le 4.34qD+615q+4.4s^2+L(q).             \tag{4}
\]
Here are details on the boundary of the smoothing region.
Write \(b=q-40\) and \(V=\int_0^b M(t)dt\). For any unit \(n\),
\[
 n\cdot\mathcal M(q)\le
 (q+16)(S(q)-V)+S(q)+\int_0^b t(M(t)-B(t))dt+10^{-40}.
\]
Indeed integrate the nonnegative weight \(q+16-n\cdot x\)
against \(U/(2f)\) inside \(B_b\). For the two independent
samples of variance \(1/2\) about \(x\), conditioning on the
pair in this Lebesgue integral gives \(x\) Gaussian about its
midpoint with covariance \(I/4\). On retained pairs the
weight at the midpoint is nonnegative. The positive increase
on restriction and averaging is at most the expected absolute
projected deviation, below one. Omitted pairs have displacement
above 32 or a sample farther than 40 from \(x\). The Rayleigh
bounds give the stated tail even with weight \(2q+16\).

For \(b\ge s\), SAH2 (4) gives \(S(q)-V\ge-10^{-40}\) and
\[
             S(q)-V+\int_s^b\delta(t)dt
 \le S(q)-S(s-40)-3(b-s)+300\log(q/s)+10^{-40}<D .
\]
Use \(S(s-40)\ge3(s-40)-830\). The inner part through \(s\)
costs at most \(s\int_0^s M\le4.4s^2\) by \(K(s+40)\le3.45(s+40)\)
and SAH2 (4). Since \(S(q)<4.34q\) and \(q+16<4.34q\),
combining these estimates gives (4). For \(b<s\) simply use
\((q+16)S(q)\le4.4s^2+610q\).

### The same circles control volume

Write \(m_i\) for the unweighted areas of the actual labels
in \(B_q\), and \(\bar m=\pi q^2/3\). Then
\[
  \tfrac12\sum|m_i-\bar m|
     \le \pi s^2+360q+(4.19/.90)qD+4.19 L(q).                   \tag{5}
\]
Indeed on a good radius, every arc angle differs from
\(2\pi/3\) by at most \((4\pi/3)w_t\). For a gap \(\alpha\le\pi\),
\(|2\cos(\alpha/2)-1|\le w_t\). The secant to \(2\cos(\alpha/2)\)
from zero to \(2\pi/3\) and the decreasing derivative thereafter
give the stronger constant \(2\pi/3\). For a gap above \(\pi\)
the extreme vectors on the complementary arc have sum projecting
nonnegatively on the middle vector, giving \(w_t\ge1\).
The half-sum of absolute deviations equals their maximum for
three coordinates of sum zero. Thus the trace contribution
is bounded by \(4.19 L(q)\). The actual-to-clock discrepancy
costs at most \(8.34q\) and clock-to-trace on good radii at
most \(96q\). Pay \(\pi s^2\) on the core and \(80\pi q\)
on the last 40 units. In between, bad radii have length
at most \(D/.90\), and the largest possible absolute deviation
of one label there is \(4\pi t/3\) per radius. This proves (5).

## SCM2. Closing the integral estimate

Set \(x=eq,\ y=x\sqrt q\), and
\[
           H(q)=894+(4200+31(250+300\log(q/s)))x+31e s^2.
\]
We first show
\[
 (1-31x)E(q)+qw^2/12
       \le H(q)+2.62T+9.5e L(q)+480 y^2 .                     \tag{6}
\]
Use the barycenter of the three jumps in ACA1 (1). The same
Taylor estimate holds down to \(s\) since
\(3(\exp(.041)/2+20(1.05)/(6.31s)^2)<1.61\).
Divide cut costs by \(2f\). The weighted original cut is at
least
\[
 S(q)-6.31e|\mathcal M(q)|-.51x^2 S(q)-10^{-40}
\]
by the tangent to the exponential on displacements through
32, where the midpoint radius is at most \(q+16\).
The weighted replacement costs at most
\[
 3q-qw^2/6+1.5(6.31)xqw+1.61(6.31)^2 x^2q
                   +1.041(60+T/f)+10^{-39}.
\]

Use the volume estimate of [SRB2](THREE_CELL_SHARED_RADIAL_BUDGET.md#the-two-endpoint-changes)
on the total variation of the **net** changed mass vector.
In normalized units its cost is at most
\[
 .753e\left(\tfrac12\sum|m_i-\bar m|+2.6wq^2+6.6x\pi q^2\right).
\]
Indeed the centered trace has area imbalance at most
\((2\pi/3)wq^2\) by the angle estimate. Moving its vertex by
\(qw/3\) changes labels only within the three swept triangles
of combined area at most \(wq^2/2\). The marginal density
relative to the midpoint density at \(p\) differs from one
on the disk by at most \(6.6x\). Its log has absolute value
at most \(6.32x\) by the Gaussian formula, including the
variance correction \(O(e^2)\) at the center, bounded by
\(6e^2\). The coefficient is \(.6/(2f)<.753\).
This use of the triangle inequality requires no relation
between the rotations of the inner traces and the test trace.

Insert (4)–(5). The coefficients of \(xD,eL(q),xqw\)
are bounded respectively by
\[
 \begin{split}
 6.31(4.34)+.753(4.19)/.90&<31,\\
 6.31+.753(4.19)&<9.5,\\
 1.5(6.31)+.753(2.6)&<11.5 .
 \end{split}
\]
Use \(11.5xw\le w^2/12+3(11.5)^2 x^2\).
The resulting coefficient of \(y^2\) is at most
\(1.61(6.31)^2+.753(6.6)\pi+.51(4.34)+3(11.5)^2<480\).
This proves (6).

### Integrate before bounding the jump angles

Let \(G(q)=\int_{[s,q]\ {\rm good}} t w_t^2dt\).
Then \(L(t)\le t\sqrt{G(q)/2}\) for \(s\le t\le q\).
Apply (6) to the trace chosen in SCM1 on **each** good inner
radius. Since \(E\ge0,\ 1-31x>.80\), integrating and
using (2) gives
\[
 G(q)/12\le q(H(q)+194)+9.5 e q^2\sqrt{G(q)}/(2\sqrt2)
                                      +120e^2q^4 .
\]
This is a quadratic inequality in \(\sqrt{G(q)/q}\), giving
\[
 \sqrt{G(q)/q}\le Z(q)
       =20.2 y+\sqrt{12(H(q)+194)+1850 y^2}.                  \tag{7}
\]
In particular (6) gives the promised explicit bound
\[
 E(q)+qw^2/12\le
 \frac{H(q)+2.62T+6.72 y Z(q)+480 y^2}{1-31x}.                 \tag{8}
\]
For at most two jumps use (8) with the angle term omitted.
Indeed even the whole disk mass cost and the worst midpoint
weight give a coefficient of \(q\) below three since
\(1.041(2)+.63\pi x/(2f)+6.6x(4.34)<3\).
For (1) use \(\log(q/s)\le\sqrt{q/s}\), hence
\(H\le971+148y\le1045+74y^2\) and \(Z\le122+73y\).
Now \(820y\le410(1+y^2)\) suffices in (8).

## SCM3. Effect on the first fit

The right side of (8) increases in \(q,T,e\). The following
table compares the allowances for \(S(q)-3q\) at the indicated
upper radii, using \(e=5\cdot10^{-9}\). The ACA2 column rounds
its \(B_{13}\) upward.

| Upper radius | Exterior allowance | ACA2 | From (8) |
| ---: | ---: | ---: | ---: |
| 80640 | 210 | 1138 | 750 |
| 112050 | 2000 | 6118 | 5611 |
| 1232000 | 2000 | 128745 | 61181 |

Keep the ACA2 searches. At the final \(q_3\le80640\) the
trace used for the filling may have confidence .85. Equations
(6) and (8) allow arbitrary outer traces, since only the
inner radii in (2) and (7) require .95. Replace \(B_{13}(80640,210)\)
by 750 in [PSC2](THREE_CELL_PAIRED_SECTOR_CHANGES.md#finding-the-first-trace).
This gives \(D<.179\) for the circular sorting excess.
The separated marks and vertex estimates remain valid. In
PSC2 (5) use \(u(B)=\sqrt{(.179-.87B)/1.4}\) now. The
same derivative test gives the maximum bound at zero,
so \(I_+<.14\).

## Checks and limitations

Run with assertions enabled and python-flint installed

    python3 check_three_cell_signed_cut_moment.py
    python3 check_three_cell_angular_cancellation.py

The [directed arithmetic](check_three_cell_signed_cut_moment.py)
checks the scalar inequalities. The proof uses the geometric
and analytic inputs of [ACA1–ACA4](THREE_CELL_ANGULAR_CANCELLATION.md)
and still requires mathematical review. In particular (1)
controls disks centered at the fixed tie. The later recuts
intersect disks with three half-planes and move the fitted
vertex. The signed moment estimate for the circular cut alone
does not remove the area term in ACA3 (4) on those domains.
