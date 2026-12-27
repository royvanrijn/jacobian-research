# A relative Gaussian comparison from circular score levels

For a balanced ordinary measurable Gaussian three-cell partition \(A\)
of the plane let \(p(x)\) be its vector of circular fractions at
physical radius \(\sqrt2 x\), and \(z=p-\mathbf1/3\).
Let \(P\) denote the regular tripod. Throughout put
\[
 .93\le r<1,\qquad d=1-r^2,\quad h=\sqrt d,\quad
 d\nu=2xe^{-x^2}dx,\quad w(x)=\min(1,x).
\]
Each of the following conditions implies \(S_r(A)<S_r(P)\) unless
\(A\) is a regular tripod up to symmetries and null sets.

* **Full range of radii.** Almost everywhere
  \[
                 |z(x)|\le\min(.00625,.028h).                  \tag{1}
  \]
* **Finite cutoff.** Put \(T=\max(12,2.4/h)\). Off a measurable
  set \(B\subset[0,T]\) of Lebesgue length at most \(10^{-5}h^5\),
  require only
  \[
                   |z(x)|\le .12h/T\quad (0\le x\le T).       \tag{2}
  \]
  The exterior and \(B\) are unrestricted.

Here and below the norm is Euclidean. Through .98 the respective
tolerances are at least .00557 and .00197. In (2) one can use
\(T\) as displayed at each rate. The [earlier cutoff](THREE_CELL_RADIAL_CUTOFF.md)
is shorter and permits larger exceptional sets. No angular shape
or continuity in the radius is required. Entry for arbitrary
maximizers is open.

The [absolute polar tests](THREE_CELL_PAIRED_POLAR_FLOW.md#ppf6-a-uniform-obstruction-even-after-price-optimization)
leave an entire neighborhood of equal widths. Here we subtract
the tripod in the angular calculation. Excess crossings of a
sliding score control the cost of choosing three compatible
centers. We then include the loss in the angular exponent in
a change of Gaussian scale. This preserves a quadratic form
with a different correlation and a different balance measure.
An explicit Hermite estimate controls the mismatch of measures
and the remaining error near the origin together.

## RWF1. A single level of a circular score

Use turns on the unit circle and the unnormalized kernel
\(1_{[-c,c]}\), \(C=2c\). For two sets of masses \(p,q\) let
\(I\) be their cap agreement deficit from concentric arcs.
Take the score \(U=1_{[-c,c]}*1_{P_1}\) of the set of mass \(p\),
and write \(Q_1\) for the other set. Assume \(C+p\le1\).
Let \(U_*\) be the arc score, \(H=\min(C,p)\),
\(t=(C+p-q)/2\). Suppose
\[
             \min(t,H-t)\ge3.8D,\qquad I\le D^2/12,\quad D>0 .
\]
Then there is an arc of mass \(q\) within symmetric difference
\(\sqrt{8I}\) of \(Q_1\).

For comparison [Christ and Iliopoulou, Proposition 11.1](https://arxiv.org/abs/1808.08368)
gives a square root estimate for strictly admissible triples,
with constants depending on the margins. The following argument
uses the fact that the kernel itself is an interval. The constants
continue to work when the margins shrink with \(D\).

Define
\[
 A(v)=\int (U_*-v)_+-\int (U-v)_+,\qquad
 E=\int_{Q_1\triangle\{U>t\}}|U-t|.
\]
Then \(I=A(t)+E\) since the arc threshold has mass \(q\).
The score is 1-Lipschitz. On its open range \((a,b)\) its
value distribution dominates twice Lebesgue measure by the two
traversals from minimum to maximum. The arc distribution has
density two on \((0,H)\), with possible endpoint atoms.
Thus \(A\) is concave on \([a,b]\), with
\(A''=2\,dv-U_\# dx\) in the interior. Outside this interval
\(A\ge0\), by equal means and the one-sided tail integrals.
In particular \(A(a)\ge a^2,\ A(b)\ge(H-b)^2\).
This also proves the concentric-arc comparison. The threshold
must be interior since otherwise \(A(t)\ge(3.8D)^2\).
If \(a\) is the nearer endpoint, its chord weight is at least
one half, giving \(a\le\sqrt{2I}\). The other case is symmetric.
Thus \(M=\min(t-a,b-t)>3.39D\).

Put \(A_0=A(t)\) and \(b_0=A_0/(M-D)\).
On \([t-D,t+D]\) the excess of the value distribution over
twice Lebesgue measure is at most \(2b_0\). Indeed the Green
kernel at the center on \([t-M,t+M]\) is
\((M-|v-t|)/2\), and the endpoint chord is nonnegative.
At almost every level with disconnected strict superlevel there
are at least four crossings. To see the measure assertion directly,
the one-dimensional area formula on the inverse image of a level
band bounds the integral of the number of preimages by its length
in the domain, since \(|U'|\le1\). Multiple components give four
distinct endpoints except at local extremal values, a null set
(the values of local maxima and minima occur on a countable
family of closed rational intervals). Hence the bad levels in
this band have total length at most \(b_0\).

Choose \(|v-t|\le b_0\) with a single superlevel arc and no atom.
If \(A_0=0\) use good levels tending to \(t\) and pass to a
limit of arc centers. Concavity gives
\(A(v)\le A_0 M/(M-|v-t|)\) and
\(|A'(v)|\le A(v)/(M-|v-t|)\le2b_0\), since \(b_0<.035D\).
Thus the mass of this arc differs from \(q\) by at most
\(2|v-t|+|A'(v)|\le4b_0\).
The level change costs at most \(2|v-t|+2b_0\le4b_0\).
Also
\[
       |Q_1\triangle\{U>t\}|\le\sqrt{8E}+2b_0 .
\]
Indeed within distance \(s\le D\) in score of \(t\) there is
mass at most \(4s+2b_0\). Integrate the remaining mismatch from
zero to \(s=\sqrt{E/2}\), using a limit when \(E=0\).
Resizing the arc now gives error at most
\(\sqrt{8(I-A_0)}+10b_0\le\sqrt{8I}\), using
\(10/2.39<\sqrt{24}\) and concavity of the square root.

## RWF2. Couple the three half-circle masses

Now let \(p,q\) be the width vectors of two ordinary circular
partitions, each within \(\delta\le.00625\) of equal thirds.
Write \(D=|p-q|\), and let \(R_c\) be the sum of the three
single-label deficits. Then
\[
 R_c\ge D^2/12
     \quad\text{for}\quad D\le c\le1/3-8.42\delta .            \tag{3}
\]
The case \(D=0\) follows from circular rearrangement.
On \([D,4.25D]\) use [CA1](THREE_CELL_CAP_ACTION.md)
with \(\operatorname{osc}(p-q)\le\sqrt2 D\),
\(\min q_i>.328\) and \(D\le.0125\). For each \(b\) in
\[
 .48,.46,.43,.40,.36,.33,.26,.20,.17,.15,.13
\]
take \(\theta=(1-b)/2\) in CA1. The intervals
\([\sqrt2/(3b),.328/(2L\cdot .0125)]\) cover \([1,4.25]\)
in units of \(D\).

Suppose now \(c\ge4.25D\) and \(R_c<D^2/12\).
For each label the endpoint ramp margins in both orders are
at least \(\min(c-|p_i-q_i|/2,(p_i+q_i)/2-c)\ge3.8D\),
and \(2c+\max(p_i,q_i)\le1\), since each coordinate deviation
is at most \(\sqrt{2/3}\delta\). By RWF1 choose a prototype
arc of width \(q_i\) within error \(.817D\) of the second set.
Shift its center by at most half that error to make the actual
right half-circle mass \(q_i/2\). This follows by continuity
since the prototype half-mass varies at unit speed around the
center and discrepancies of masses are bounded by half the
symmetric difference. The new error is at most \(1.634D\).

Take the first prototype concentric at each adjusted center.
Let \(f_i,g_i\) be actual minus prototype indicators in the
first and second slice. Both half-integrals of \(g_i\) vanish.
Write \(\tau_i\) for the right half-integral of \(f_i\).
Order the centers cyclically, and define the centered vector
\(v\) by
\[
      v_i-v_j=(q_i+q_j-p_i-p_j)/2
\]
for consecutive \(i,j\) in that order. Then
\(\sum v_i^2=D^2/12,\ |v_i|<.236D\).
For each error count its absolute mass at distance at least
\(3.8D\) from its own prototype endpoints. Denote the two
counts by \(O_{P,i},O_{Q,i}\), with total \(O\). As in
[UC1](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md#three-label-coupling-and-the-sharp-coefficient),
\[
                  |\tau_i-\tau_j-(v_i-v_j)|\le O.             \tag{4}
\]
Indeed the span between successive centers is at least
\((q_i+q_j)/2-1.634D\) by disjointness and the two missing
masses, and at most \((q_i+q_j)/2+3.268D\) by summing
the other bounds. In particular centers are distinct and
spans are below \(1/2\). In this span the unused portions
of the participating right and left half-circles, and any
intrusion of the third label, are outside the relevant tubes.
The separation is at least \(.328/2-1.634D-D/2>3.8D\).
Subtract the two accounts of its length to get (4).

Here is a priced form of the cap calculation that needs closeness
of only the second slice. For each label its deficit satisfies
\[
 I_i\ge 2v_i\tau_i-v_i^2+.6D(O_{P,i}+O_{Q,i}).                \tag{5}
\]
Suppress the index. The deficit equals the two one-body losses
\(L_P+L_Q\) against the opposite prototypes, less the integral
of \(f K g\), with \(K\) the cap kernel. Each one-body loss
per error point is at least \(\min(s,3.8D)\) at distance \(s\)
from the nearest endpoint by the unit ramps. Subtract the
price \(2v\tau\) from \(L_P\), which subtracts \(v\) on the
right and adds \(v\) on the left in the cost against \(f\).
The minimizing indicator shifts its arc to the right by signed
distance \(v\), by monotonicity on each half. Its minimum is
\(-v^2\) by integrating the two ramps. At \(s>|v|\) an error
therefore still costs at least \(\min(s,3.8D)-|v|\) above
that minimum.

On the first slice at \(s\ge1.06D\) charge the cross term
pointwise by \(\|Kg\|_\infty\le.817D\), retaining more than
\(.6D\) on the counted errors. Elsewhere replace \(K\) by
\(K-1_{\rm same\ half}\) using the half-integrals of \(g\).
The difference vanishes unless the second point has endpoint
distance at least \((3.8-1.06)D\), by the two margins.
For each such second point the difference has fixed weak sign
on each first half. Only one side of each first endpoint can
give a positive product with \(f\) and the given \(g\).
Thus the remaining cross term costs at most \(2(1.06)D\) per
such second error point. Its one-body loss covers this with
more than \(.6D\) left. This proves (5).

By (4) and the centered inner product identity,
\(2v\cdot(\tau-v)\ge-\|p-q\|_1 O/3\ge-\sqrt{8/27}D O\).
Summing (5) contradicts the assumed deficit. This proves (3).

## RWF3. Change the Gaussian scale before estimating the loss

Use \(a=2rxy/d\), \(W=d^{-1}\exp[-r^2(x^2+y^2)/d]\).
The angular kernel before multiplication by \(W\) is
\(\exp(a\cos(2\pi u))\) in turns \(u\). Use a common width
bound \(\delta\le\min(.00625,.028h)\) and define
\[
 q=r(1-79\delta^2),\quad b_0=r/2,\quad b_1=r(.5-4.56\delta),
 \quad c=r(.5-50.5\delta),\quad D=1-q^2,\quad s=D/d .
\]
Here \(q,D,c\) have new meanings. Write \(t=2xy/d\),
\(B(t)=(2e^{-b_0t}+e^{-b_1t})/3,\ C(t)=e^{-ct}\),
\(J(t)=4e^{qt}/3-C(t)/3\).
For two good radii with deviations \(u,v\) from equal thirds,
the actual angular gain over the tripod is bounded by
\[
         [B(t)|u+v|^2-J(t)|u-v|^2]/4.                         \tag{6}
\]
Indeed the [centered-arc formula](THREE_CELL_EXACT_ALIGNED_HESSIAN.md)
is a difference of primitives with second derivative the angular
kernel, evaluated at the sum and difference angles. Taylor's
formula after subtraction of the tripod gives the factor \(1/4\)
on each squared coordinate with Taylor density \(2(1-l)\,dl\)
on \([0,1]\). The linear terms sum to zero. On the sum segment
the cosine is at most \(-1/2+4.56\delta l\). The exponential
secant and the mean \(1/3\) give \(B\). On the difference
segment it is at least \(1-79\delta^2\). Subtract also the
layer-cake credit from (3), at least
\((e^{qt}-C(t))|u-v|^2/12\). Here
\(\cos(2\pi |u-v|)\ge1-8\pi^2\delta^2\) and
\(\cos(2\pi/3-2\pi\cdot8.42\delta)\le-.5+50.5\delta\).
Both reflected estimates use
\(\cos(2\pi/3-l)\le-1/2+\sqrt3\,l/2+l^2/4\) for \(l\ge0\)
in the stated ranges. This proves (6).

Apply the right side of (6) on the **whole** half-line to
a bounded vector field \(Z\), taking \(u=Z(x),v=Z(y)\).
Integrate against \(W\,d\nu(x)d\nu(y)\) and normalize by
\(c_h=3h/(8\sqrt\pi)\). Write \(f=xZ\), \(d\mu_s=e^{-sx^2}dx\),
\(N=\int |f|^2d\mu_s\),
\(T_0(f)=\int e^{-x^2/d}|f|^2dx\). The result is at most
\[
 (1-q)N-.75\mathcal E_q(f)+L T_0(f),\qquad
 L=\tfrac38[1-(2b_0+b_1)/3-(1+c)/3].                         \tag{7}
\]
Here \(\mathcal E_q\) is the even Ornstein–Uhlenbeck Dirichlet
form on \(\mu_s\), with eigenvalues \(1-q^{2j}\). Its symmetric
difference kernel, including the factor \(1/2\), is
\[
 \frac{e^{-(x^2+y^2)/d}}{2\sqrt\pi h}
                (e^{qt}+e^{-qt}).
\]
Indeed \(1-q^2=sd\). Changing the correlation while keeping
the original Gaussian measure would give a different kernel.

To check (7), expand as in
[LO3](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md#an-analytic-comparison-for-all-consecutive-arc-directions).
The normalized integrand with measure \(dx\,dy\) is
\[
 \frac{3 e^{-(x^2+y^2)/d}}{4\sqrt\pi h}
 \left[(J+B) f(x)\cdot f(y)-(J-B)(y/x)|f(x)|^2\right].
\]
The difference square costs at least \(.75\mathcal E_q\), since
\(J+B\ge e^{qt}+e^{-qt}\). For this last inequality
\(B\ge e^{-qt}\) and \(e^{qt}\ge C\).
For the remaining row put
\(H(v)=\pi^{-1/2}\int_0^\infty e^{-y^2+2vy}\,dy\).
Integration by parts in \(y\) cancels the boundary terms
because \(J(0)=B(0)\). The row on \(|f(x)|^2\) divided by
\(e^{-x^2/d}\), with \(X=x/h\), is
\[
 (1-q)H(qX)+\tfrac34
 \left[\frac{2(1-b_0)H(-b_0X)+(1-b_1)H(-b_1X)}3
          -\frac{(1+c)H(-cX)}3\right].
\]
Use \(H(qX)\le e^{q^2 X^2}\), \(c\le b_i\) and
\(H(-cX)\le1/2\), with the resulting coefficient nonnegative.
This proves (7).

## RWF4. The trace estimate and Gaussian balance

Let \(n=\sqrt\pi/2\), \(f=a+u\) with \(a\) the constant
projection in \(\mu_s\), and \(\int u\,d\mu_s=0\). Put
\[
 Q=.75\mathcal E_q(u)-(1-q)\|u\|_{\mu_s}^2,\quad
 m=.75-1/(1+q),\quad
 \epsilon=\frac1{\sqrt{s(2-s)}}-1 .
\]
Then \(Q\ge mD\|u\|^2_{\mu_s}\), with \(m>.23\).
The balance condition is imposed at the **original** scale.
When \(\int f\,d\mu_1=0\),
\[
 \|a\|_{\mu_s}^2\le\epsilon\|u\|_{\mu_s}^2 .                   \tag{8}
\]
Indeed subtract the constant projection from
\(d\mu_1/d\mu_s=e^{(s-1)x^2}\) and use Cauchy–Schwarz.
The three mass integrals are \(n/\sqrt s,n,n/\sqrt{2-s}\).
Without exact balance write \(a=a_*+a_e\), with
\(a_e=\int f\,d\mu_1/n\), and (8) holds for \(a_*\).

We use the following resolvent estimate on the mean-zero space,
where \(v=q-.25\):
\[
 T_0(u)\le\left[\frac1v+
       \frac{.75q^2}{v^2\sqrt D}\,2.56\right] Q.                \tag{9}
\]
In even Hermite degree \(2j,\ j\ge1\), the inverse multiplier
of \(Q\) is bounded by
\[
 \frac1{.75(1-q^{2j})-(1-q)}
 \le\frac1v+\frac{.75q^2}{v^2 D}\frac1{j-\eta},
 \qquad \eta=\frac{q^2}{v(1+q)}\le2/3 .
\]
This follows from \(1/(1-q^{2j})\le1+q^2/(jD)\) by the
binomial inequality. Sandwich the inverse between multiplication
operators by the square root of \(e^{-x^2/d+sx^2}\).
The first term costs at most \(1/v\) in operator norm.
For the positive remainder bound its norm by its trace.
Equivalently apply this argument first to finite Hermite sums,
using equality of the squared norms of an operator and its adjoint.

For the normalized even Hermite polynomial of degree \(2j\)
in \(\mu_s\), its squared integral against \(e^{-x^2/d}dx\)
is the coefficient of \(t^{2j}\) in
\[
 \frac{\sqrt D}{\sqrt{(1-t)(1+(1-2D)t)}} .
\]
This follows by integrating the diagonal Mehler formula in
\(y=\sqrt s\,x\), whose generating factor at the original weight
is \((1-t^2)^{-1/2}\exp(2ty^2/(1+t))\). The half-line
normalization for even degrees gives the same integral as on
the full line. Dividing by \(\sqrt D\), the coefficient is
the uniform angular average of
\((D+(1-D)\cos\varphi)^{2j}\) by the elementary integral of
\(1/(1-Dt-(1-D)t\cos\varphi)\).
It is convex in \(D\) on \([0,1/2]\), with endpoint values
\(C_j={2j\choose j}/4^j\) and \(C_{2j}\le C_j\).
Here \(D<.16\). Finally
\(\sum_{j\ge1} C_j/(j-2/3)<2.56\).
Sum the first 2000 terms and bound the rest by the integral
of \(x^{-3/2}/[\sqrt3(1-2/6000)]\) from 2000, using
\(C_j\le1/\sqrt{3j+1}\) by induction. This proves (9).

Since \(T_0(a_*)=\sqrt D\|a_*\|_{\mu_s}^2\), (8)–(9) give
\[
 (1-q)\|a_*\|_{\mu_s}^2+L T_0(a_*+u)\le \Lambda Q,
\]
\[
 \Lambda=\frac{\epsilon}{(1+q)m}
 +\frac{L}{\sqrt D}
 \left(\sqrt{\frac{\sqrt D}{v}+\frac{.75q^2}{v^2}2.56}
                 +\sqrt{\epsilon/m}\right)^2 .
\]
The following bounds hold on the entire rate range:
\[
 \begin{array}{c|c}
 \delta\le\min(.00625,.028h)&\Lambda<.99\\
 \delta\le .010h&\Lambda<.49 .
 \end{array}                                                 \tag{10}
\]
The [directed scalar checker](check_three_cell_relative_width_flow.py)
uses intervals of length .0001 in \(0\le h\le.368\).
For \(k\) an upper bound on \(\delta/h\), use
\(1\le s\le1+158r^2 k^2\) and
\[
 L/\sqrt D\le L/h
 \le h/[4(1+r)]+(3/8)rk(1.52+50.5/3).
\]
These substitutions include the limiting endpoint without dividing
by zero. In particular \(q>.926,\ s<1.125,\ L<.25h\).

For (1) take \(Z=z\), so balance is exact. Equations (6)–(10)
give normalized gain at most \(-.01Q\). If \(Q=0\), (8)
forces \(f=0\). The [equal-width equality argument](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions)
finishes the proof of (1). In particular this removes any
pointwise restriction on \(x|z(x)|\) at large radii.

## RWF5. Removing the exterior and sparse radii

For (2) put \(J_e=(T,\infty)\), \(H=B\cup J_e\),
\(G=H^c\), \(Z=z1_G\), \(\delta=.12h/T\), and
\(E_H=\int_H w|z|^2d\nu\).
Since \(T\ge12,\ hT\ge2.4\), the second line of (10) applies.
Also \((s-1)T^2\le158(.12)^2<2.28\).
The original balance now gives
\[
 \|a_e\|_{\mu_s}^2
 \le E_H\frac{\int_H d\nu/w}{2\sqrt{\pi s}}
 \le10^{-6}E_H
\]
since \(\int_H d\nu/w\le2|B|+e^{-T^2}\).
In (7) the two positive constant and trace costs are bounded
using \(|b+c|^2\le1.05|b|^2+21|c|^2\) with the error \(a_e\)
in the second term. Since \(1-q+L\sqrt D\le d\), the bound
for the whole surrogate is
\[
           -(1-1.05\cdot .49)Q+.000021d E_H.                 \tag{11}
\]

### Removing the fictitious pairs

On \(G\times H\) and its transpose the surrogate has a
negative diagonal. Removing it costs a row on \(|f|^2d\mu_s\)
of at most
\[
 \frac{1}{\sqrt\pi h x}
  \int_H y e^{-(y-qx)^2/d}\min(1,3xy/d)\,dy .                 \tag{12}
\]
Indeed \(J-B\le(4/3)e^{qt}\min(1,3xy/d)\) by subtracting
the two reflected terms, each with exponent difference at
most \(1.5t\). This estimate uses \(q\) also in the shift
of the completed square. On \(B\) the cost is at most
\(.00004d\), using \(y^2 e^{-(y-qx)^2/d}\le2\) for \(x\le1\)
and \((y/x)e^{-(y-qx)^2/d}\le1+h\) for \(x\ge1\).
The former follows by maximizing at center 1 for \(y\ge1\),
where the critical point is at most \(1+d\).
For \(J_e,\ x\ge1\) use the bound
\[
 \tfrac12\operatorname{erfc}((T-qx)/h)
    +\frac{h}{2\sqrt\pi x}e^{-(T-qx)^2/d}.                    \tag{13}
\]
For \(x<1\), use \((y-qx)^2\ge T^2/2+y^2/4\) on \(J_e\).
Then (12) on \(J_e\) is at most \(6e^{-T^2/(2d)}<10^{-6}d\).

### Actual pairs meeting H

Use [BWP1 (2)](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md#the-two-tails)
on all these pairs. We give the estimates before multiplication
by \(c_h\) unless the row on \(\mu_s\) is specified.
The full diagonal row on \(H\) pays \(.114 w\) on \(B\)
and .86 on \(J_e\) by [RC2](THREE_CELL_RADIAL_CUTOFF.md#arbitrary-pairs-meeting-h).
For the second bound one may use just the other radii \(y\ge4\)
as there, with \(x\ge12\). The positive radial product uses
the kernel \(R=W I_0(2rxy/d)\), where \(I_0\) is the modified
Bessel function of order zero.

For pairs not touching \(B\), meeting \(J_e\), with both
radii at least one, use the BWP1 tilted square. Writing
\(\beta=2/(2-d)\), its row at \(x\in J_e\) costs at most
\(\beta e^{-\beta dT^2/4}<.26\). At \(1\le x\le T\) the
row after normalization on \(|f|^2d\mu_s\) costs at most
\[
 \frac{3h\beta}{4\sqrt\pi x}
 e^{(s-1)x^2-\beta dx^2/4}
 e^{-(T-x)^2/(\beta d)}.                                    \tag{14}
\]
Indeed the tilted planar normal has mean of length
\(\beta rx\le x\) and coordinate variance \(\beta d/2\).
Use the tail of its centered displacement.

For all remaining products charge both orders of
\(B\times[0,\infty)\) and \(J_e\times[0,1]\). The squared
Hilbert–Schmidt integral in weight \(w\,d\nu\) on these two
rectangles is below \(.000062d\) by
[RC2 (6)](THREE_CELL_RADIAL_CUTOFF.md#arbitrary-pairs-meeting-h).
Explicitly the respective bounds are
\(4|B|h^{-3}(\sqrt{\pi/1.86}+h/1.86)\) and
\(4h^{-4}e^{-14/d}\), using \(T\ge12\).
Since \(\int_G w|z|^2d\nu\le 2e^{2.28}N<20N\), these products
cost at most
\[
 2\sqrt{.000062d E_H(20N+E_H)}
       \le .05 E_H+.00125d(20N+E_H).
\]
After normalization the \(N\) cost is below \(.002dN\).
The net diagonal still pays \(.05c_h E_H\).

### Paying the boundary cost

On \(1\le x\le .85T\) the sum of (13) and (14) is at most
\(10\exp(-(.15T)^2/(\beta d))<10^{-6}d\).
On \(x\ge.85T\) inside the cutoff the sum is below .08.
In (13) use \((T-qx)/h\ge hT/2\ge1.2\).
In (14) use \((s-1)x^2\le2.28\) and
\[
 \frac{h}{x}e^{-\beta dx^2/4}
 \le\frac{2.4}{.85\cdot12^2} e^{-(.85\cdot2.4)^2/4}
\]
by monotonicity in \(hT\).

Project \(f=l+u_+\) at even Hermite degree \(.2T^2\) in
\(\mu_s\), putting degrees below the threshold into \(l\).
On \(u_+\) the multiplier in \(Q\) exceeds
\(.75(1-e^{-.1(2.4)^2})-.074>.25\).
The low projection satisfies
\[
 \int_{.85T}^\infty |l|^2d\mu_s \le .0001d N .
\]
Indeed pointwise Cauchy–Schwarz and diagonal Mehler at parameter
\(1/2\) bound the density by
\(2\sqrt{s}\,2^{.2T^2}e^{-sx^2/3}N/(\sqrt\pi\sqrt{3/4})\).
Integrating gives at most \(4e^{-(.85^2/3-.2\log2)T^2}N/(.85T)\);
use \(d\ge(2.4/T)^2\).
The boundary cost is therefore at most
\(.353Q+.0001dN\) by
\(|f|^2\le1.1|u_+|^2+11|l|^2\).

Putting the charges into (11), the normalized gain is at most
\[
       -.13 Q + .003dN - .009h E_H .
\]
Here \(.05c_h>.01h\). Finally
\(N\le(1+2\epsilon)\|u\|_{\mu_s}^2+2\cdot10^{-6}E_H
\le 2Q/(.23d)+2\cdot10^{-6}E_H\).
This gives strict negativity unless \(Q=E_H=0\), which gives
equal widths and finishes (2).

## Replay and scope

Run the [scalar checker](check_three_cell_relative_width_flow.py)
with Python and python-flint, assertions enabled. It checks the
cap interval union, trace sum tail, both continuous rate bounds
and the numerical allowances in the cutoff proof. The cap and
operator arguments are analytic. The check does not verify
arbitrary maximizing partitions satisfy (1) or (2).
