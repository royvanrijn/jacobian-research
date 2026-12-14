# A uniform angular and radial comparison at high correlations

A circular partition that nearly saturates the angular bound at
**one** intermediate cap has a common set of approximate arc centers.
Using the same centers at larger caps recovers the compatible quadratic
form up to a cubic error at the origin and a fourth-order increment
error. Both errors can be charged to the same one-dimensional
Ornstein–Uhlenbeck energy.

## WT1. Two sufficient conditions

Let \(.93\le r<1\), \(d=1-r^2,\ h=\sqrt d\). Use
\(x=|X|/\sqrt2\), \(d\nu=2x e^{-x^2}dx\), and let \(p(x)\)
be the three circular fractions of any balanced measurable Gaussian
partition \(A\) in the plane. Write \(z=p-(1,1,1)/3\),
\(w(x)=\min(x,1)\), and put
\[
 M=10^{-4},\qquad L=20+4\log(1/d),\qquad T=2\sqrt L/h .
\]
Remove any measurable set \(B\subset[0,T]\) with
\[
                 \int_B e^{2x^2}\,d\nu/w(x)\le 10^{-8} d^3.       \tag{1}
\]
Set \(G=[0,T]\setminus B\), \(H=G^c\). On \(G\) assume either

* **Amplitude.** Almost everywhere
  \[
        |z(x)|\le \min(M/2,3Mh),\qquad x|z(x)|\le .015 h ;
                                                                  \tag{2}
  \]
* **Increments.** For almost every pair in \(G^2\)
  \[
           |z(x)-z(y)|\le M\frac{|x-y|+h/10}{(1+x)(1+y)} .        \tag{3}
  \]

There is no angular regularity hypothesis, and no restriction on the
partition on \(H\) apart from the original balance. For the regular
simplex partition \(P\),
\[
 S_r(P)-S_r(A)\ \ge\
 .02 h\int_G x |z(x)|^2\,d\nu + .01\int_H w |z(x)|^2\,d\nu .      \tag{4}
\]
Equality of the stabilities forces a simplex up to orthogonal maps,
label permutations and null sets.

On the entire interval \([.93,.98]\) the single bound
\(|z|\le 1/20000\) on \(G\) implies (2). Both \(h\) and
\(h/T=d/(2\sqrt L)\) are smallest at .98, where
\(h>.198,\ .015 h/T>.000051\).
At **every** rate a Lipschitz bound \(M\) on the width vector as a
function of \(x/(1+x)\) implies (3). This condition is independent
of the energy and does not shrink as \(r\) increases. For instance
take the centered function \(x/(1+x)-\int y/(1+y)\,d\nu(y)\)
times any fixed zero-sum vector of length \(M\), with arbitrary
angular realizations. No separate entrance inequality relating the
Lipschitz constant to the energy is needed.

This is conditional. For example, a disk occupied entirely by one
label need not fit (1), and neither test is automatic for maximizers.
The [local aligned obstruction](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md)
gives strictly positive independently centered gain even at arbitrarily
small uniform amplitude for \(r\ge.9622\). At .98 its bounded
truncations can be scaled to satisfy (2). Thus (4) uses information
which independent centering loses.

## WT2. Transferring one cap estimate across scales

Use two actual three-label circular partitions of widths \(p,q\).
Write \(D=|p-q|\), \(m=\min_i\min(p_i,q_i)\), with \(m\ge.332\)
and \(D\le M\). In turns let \(R_c\) denote the deficit of their
pairing from independently centered arcs for the cap of radius \(c\).
Use \(R_a^{\exp}\) for the corresponding deficit with kernel
\(e^{a\cos(2\pi u)}\). For all \(a\ge0\),
\[
 R_a^{\exp}\ \ge\ \frac{D^2}{12}
 \left(e^{a\cos(4\pi D)}-e^{a\cos(2\pi(m-12D))}\right).            \tag{5}
\]
The cap deficits are nonnegative by circular rearrangement.
The qualitative inverse estimate in
[Christ–Iliopoulou, Proposition 11.1](https://arxiv.org/abs/1808.08368)
assumes strict admissibility with fixed margins and a set close
to a rank-one Bohr set. Here the margin at the upper cap can tend
to zero. We use the explicit inverse argument of
[UC2–UC3](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md) only well
inside the range.

Assume \(D,a>0\). By [CA1](THREE_CELL_CAP_ACTION.md), taking
\(b=\theta=1/3\), we have \(R_c\ge D^2/12\) on
\([2D,.038]\), since \(\operatorname{osc}(p-q)\le2D\)
and \(8.5(.038)<m\). If (5) fails, layer cake with measure
\(-d(e^{a\cos(2\pi c)})\) shows that some \(c\in[.038,.16]\)
has \(R_c<.30D^2\). Indeed the ratio of the mass from .038
to \(m-12D\) to that from .038 to .16 is at most
\[
 \frac{\cos(.076\pi)+1/2}{\cos(.076\pi)-\cos(.32\pi)} < 3.6
\]
by monotonicity of the exponential density in the cosine variable.

### Recover and then improve the centers

At this one cap put \(C=2c\). In each label \(C<q_i\) and
the true ramp margin \(\gamma\ge C-D\) has \(C/\gamma<1.002\).
The single-label deficit \(D_0\) is at most \(R_c\).
Use the UC2 inverse proof with
\(s=2\sqrt{CD_0/\gamma}<1.1D\). It needs \(s\le C/20\)
and uses the prefix estimate with the true ramp margin.
It gives an arc for the second slice with symmetric difference
\(e_Q\le17s<19D\). The guard \(e_Q<\gamma/8\) and
\(D_0<\gamma^2/4\) allow UC3 with the same center, giving
\(e_P\le4e_Q+\sqrt{8D_0}<78D\). Zero deficits follow by a limit.
As in UC1, adjust the center to match both half-masses of the
**second** slice. Its movement is at most \(e_Q/2\), so the new
errors are both below \(\delta=98D\).

At the selected cap use endpoint tubes of radius \(\ell=.0188\).
The one-body losses against the opposite prototype score sum to
at least \((e_P^2+e_Q^2)/8\), now with the adjusted errors.
Indeed the score drops with unit slope at each endpoint out
to distance \(c-D/2\), and at most \(4v\) of each error is
within distance \(v\) of an endpoint. The loss is also at least
\(\ell O\), where \(O\) is the sum of errors outside the tubes
for this label. The cross term between the two errors vanishes
for the kernel indicating membership in the same half-circle by
half-mass matching. The cap agrees with this kernel on the tube
pairs since \(D/2+2\ell<c\) and \(m-2\ell>c\).
Hence the actual cross term costs at most \(\delta O\). Since
\(\delta/\ell<.53\), we get
\[
            .47(e_P^2+e_Q^2)/8\le D_0<.30D^2 .
\]
Both errors are therefore below \(2.3D\) without moving the centers
again.

### Reuse the same centers

For every \(c'\in[.038,m-12D]\) use instead
\(\ell=5.8D,\ \delta=2.3D\). We still have
\(D/2+2\ell<c'\), \(m-2\ell>c'\), and the ramps around the
endpoints extend past \(\ell\). The last assertion uses
\(\min(c'-D/2,m-c')\ge12D\) and \(p_i,q_i\le.336\).
Use the [UC1 half-circle argument](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md#three-label-coupling-and-the-sharp-coefficient)
with the second slice matched. To recall its accounting, if
\(\tau_i\) is the first slice's right-half mass error, translating
its prototype by \(\tau_i\) costs exactly \(\tau_i^2\) by the
linear ramps. The remaining one-body loss outside the tubes
is at least \((\ell-\delta)O_i\). Subtracting the cross error
leaves \(\tau_i^2+(\ell-2\delta)O_i\).
The spans between cyclically consecutive centers lie between
\((q_i+q_j)/2-2\delta\) and \((q_i+q_j)/2+4\delta<1/2\).
They follow by bounding overlaps with the actual disjoint sets
and summing the three spans. Each unused portion of a participating
half-circle and each intrusion by the third label lies outside
the respective endpoint tubes, since \(m/2-2\delta-D/2>\ell\).
Thus the differences \(\tau_i-\tau_j\) equal
\((q_i+q_j-p_i-p_j)/2\) up to errors bounded by
\(O=\sum_i O_i\). Squaring and summing gives
\(\sum_i\tau_i^2\ge D^2/12-DO\). Since \(\ell-2\delta>D\),
every such cap contributes at least \(D^2/12\). This contradicts
failure of (5). The zero cases follow by rearrangement.

## WT3. A relative error test on the retained radii

Use \(Z=z1_G,\ f(x)=xZ(x),\ d\mu=e^{-x^2}dx\) on the half-line.
Write \(N=\int |f|^2d\mu\), \(N_0\) for the squared norm of its
constant projection, and \(E_H=\int_H w|z|^2d\nu\). Define
\[
 \Gamma_s^\pm(x,y)=\exp\left(-\frac{x^2+y^2\mp2sxy}{1-s^2}\right),
\quad
 \mathcal E_s=\frac{\iint(\Gamma_s^++\Gamma_s^-)|f(x)-f(y)|^2dxdy}
                    {2\sqrt{\pi(1-s^2)}},
\quad F=\mathcal E_r+dN_0 .
\]
The even Gaussian semigroup \(P_s\) has eigenvalues \(s^n\)
in even Hermite degrees \(n\), with this Dirichlet form. Thus
\(\mathcal E_{r^2}\le2\mathcal E_r\) and \(F\ge dN\).
On \(G^2\) put \(a=2rxy/d,\ W=d^{-1}e^{-r^2(x^2+y^2)/d}\),
\(D=|z(x)-z(y)|\), and set
\[
 U=\int e^{-x^2/d}|f(x)|^2|Z(x)|\,dx,\qquad
 V=\iint_{G^2} W a e^a D^4\,d\nu(x)d\nu(y).
\]
Under (1), it suffices for (4) that \(m\ge.332,\ D\le M\)
on almost every good pair and
\[
                      109 U+7hV/\sqrt\pi\le .53 F.             \tag{6}
\]
This test can also be used without (2) or (3).

### Pair calculation

Use the [UC5 expansion](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md#layer-cake-and-a-relative-fourth-order-budget)
with (5). For \(u=|z(x)|,\ v=|z(y)|\), the actual pair excess
before multiplication by \(W\) is at most
\[
 Q_{xy}(z)+\frac{26\pi}{3}a(u^3+v^3)+7a e^a D^4 ,
\qquad
 Q_{xy}(z)=\frac{e^{-a/2}}4|z(x)+z(y)|^2
             -\left(\frac{e^a}3-\frac{e^{-a/2}}{12}\right)D^2 .
                                                                    \tag{7}
\]
Indeed the reflected Taylor cosine changes by at most
\(\pi(u+v)\) from \(-1/2\), remaining negative. The upper-cap
cosine changes by at most \(26\pi(u+v)\), also remaining
negative, since \(1/3-m+12D\le13(u+v)\). Bound changes
of the exponentials by \(a\) times those increments and use
\(2(u+v)(u^2+v^2)\le4(u^3+v^3)\).
At the small cap \(\cos(4\pi D)\ge1-8\pi^2D^2\).
The difference Taylor remainder and small-cap error together
cost at most \((\pi^2/48+8\pi^2/12)a e^a D^4<7a e^a D^4\)
when the last factor is positive. Since
\(\int Wa\,d\nu(y)=r\sqrt\pi\, x e^{-r^2 x^2/d}/h\), integrating
the cubic error costs at most \(109\sqrt\pi\, U/h\).

Apply [LO3](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md#an-analytic-comparison-for-all-consecutive-arc-directions)
to the **full** quadratic form at \(Z\), including the zeroed
radii. Its square identity precedes the use of balance there.
The factor \(e^a+\tfrac12e^{-a/2}\ge\tfrac34(e^a+e^{-a})\)
gives
\[
 \iint W Q_{xy}(Z)\,d\nu(x)d\nu(y)
 \le\frac{\sqrt\pi}{h}\left(\frac83(1-r)N-2\mathcal E_r\right)
 \le\frac{\sqrt\pi}{h}(-.61F+2dN_0).                            \tag{8}
\]
Here \(2-8/(3(1+r))>.61\). We keep \(F\) in the error test
instead of immediately using its lower bound.

### Restoring the omitted pairs

One has \(\tau=\int_H d\nu/w\le 2\cdot10^{-8}d^3\)
and \(N_0\le \tau E_H/(2\sqrt\pi)\), by original balance
and \(2\int f d\mu=-\int_H z\,d\nu\).
Use [BWP1 (2)](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md#the-two-tails)
on pairs meeting \(H\), with radial kernel \(R=W I_0(a)\).
The diagonal there loses at least \(.03 E_H\). In fact its
nonnegative row is \(D_*(r^2x^2/d)\) from
[SD2](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md), increasing and at
least \(.26\sqrt t\) for arguments \(t<1/50\). At larger
arguments use its value by continuity at \(1/50\).

Here are bounds for the remaining radial products. Write
\(E=\int w|z|^2d\nu\le 2N+E_H\), and \(J=(T,\infty)\).

* For pairs meeting \(B\), \(R\le e^{x^2}/d\) at the \(B\)
  argument by completing the square. Cauchy–Schwarz and
  \(\int d\nu/w<3\) give at most
  \(2\sqrt{10^{-8}d^3 E_H}\sqrt{3E}/d\).
* Between \(J\) and \(x<1\), the same estimate with
  \(R\le e^{1/d}/d\) costs at most
  \(2e^{1/d-T^2/2}\sqrt{3E E_H}/d\).
* For pairs meeting \(J\) with both arguments at least 1,
  use the [BWP1 tilted square](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md#the-two-tails).
  The charge on \(|z(x)|^2\) has row mass bounded by
  \(2e^{-dx^2/4}\) and tilted law of radius with mean vector
  of length at most \(x\) and coordinate variance at most \(d\).
  Above \(3T/4\) the row costs at most \(2e^{-9L/16}\).
  Below \(3T/4\) the other argument must exceed \(T\), giving
  at most \(2e^{-T^2/(32d)}\) by the planar Gaussian tail.

Together the products cost less than \(.001 h E\).

Finally the full form in (8) includes the mixed quadratic
\(Q_{xy}(Z)=-(e^a-e^{-a/2})|Z(x)|^2/3\) for \(x\in G,y\in H\).
To remove it use \(e^a-e^{-a/2}\le(3/2)a e^a\). On \(B\)
the row of \(W(e^a-e^{-a/2})\) costs at most
\(3x\,10^{-8}d^3/d^2\), using \(y e^{y^2}\le e^{2y^2}/w(y)\).
On \(J\) it costs at most
\[
 \frac{6x}{d^2}\int_T^\infty y^2 e^{-(y-rx)^2/d}\,dy
 \le 24 x d^{-5/2}(1+\sqrt L)e^{-L}<.00001 h x .
\]
Indeed \(y-rx\ge dy/2\), and substituting \((y-rx)/h\)
gives lower limit at least \(\sqrt L\). The final bound uses
\(d(1+\sqrt L)\le1+\sqrt{20}\). The two orders together
cost less than \(.0001 h N\). Combining (6)–(8) and the tail
bounds yields (4) since \(F\ge dN\) and \(\int_G x |z|^2d\nu=2N\).
For \(z=0\) use the
[equal-width equality argument](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions).

## WT4. Paying both errors uniformly

First we prove the trace estimate
\[
             \int_0^\infty e^{-x^2/d}|f(x)|^2 dx\le 7F/h .      \tag{9}
\]
Put \(g=P_r f\). The squared norm of \(f-g\) in \(L^2(\mu)\)
is at most \(\mathcal E_r\), and
\(\int |g'|^2d\mu\le 4\mathcal E_r/d\).
Indeed the normalized Hermite derivative has squared multiplier
\(2n\) for the density \(e^{-x^2}\) (differentiate the generating
function \(e^{2xt-t^2}\)). Use
\(2n r^{2n}\le 2(1-r^n)/(1-r)\) and restrict even functions to
the half-line. The constant projection of \(g\) is the same as
that of \(f\). Subtracting the mean in the fundamental theorem
of calculus gives
\[
 g(x)=\bar f+\int_0^\infty
        (1_{u<x}-\operatorname{erfc}u)g'(u)\,du .
\]
The squared dual norm of the integral kernel is at most
\(xe^{x^2}+1/\sqrt\pi\), since
\(\operatorname{erfc}u\le e^{-u^2}\) and
\(\int_0^\infty\operatorname{erfc}u\,du=1/\sqrt\pi\).
The first inequality follows by shifting the Gaussian tail.
Consequently
\[
 |g(x)|^2\le (6/\sqrt\pi+4x e^{x^2})F/d
\]
by Cauchy–Schwarz on the mean and derivative together. Integrate
and use the triangle inequality with \(f-g\). The factor in
(9) is bounded by \((\sqrt h+\sqrt{3+2h/r^2})^2<7\)
since \(h<.368\). The spectral and evaluation arguments apply
by approximation with even Hermite polynomials, with convergence
of the smoothed functions and derivatives in their weighted norms.

### The amplitude alternative

Equation (9) gives \(U\le21MF\). Let \(b_y=|z(y)|\) on \(G\).
Using \(xy(z(x)-z(y))=y(f(x)-f(y))+(y-x)f(y)\)
and \(D^2\le2(b_x^2+b_y^2)\), symmetry gives
\[
\begin{split}
 V&=\frac{8r}{d^2}\iint_{G^2}\Gamma_r^+ x^2y^2D^4dxdy\\
  &\le\frac{64}{d^2}\iint_{G^2}\Gamma_r^+ b_y^2
       \big[y^2|f(x)-f(y)|^2+(y-x)^2|f(y)|^2\big]dxdy .
\end{split}
\]
Here \(b_y,yb_y\le .015h\). Integrating the second term in
\(x\) on the full line introduces
\(\sqrt\pi h e^{-y^2}(d/2+(1-r)^2y^2)\).
Hence \(hV/\sqrt\pi\le64(.015)^2(2+.5+.14)F\), using
\(dN\le F\). The left side of (6) is below \(.50F\) if \(F>0\).

### The increment alternative

By (3) and global balance, \(|z|\le M+\nu(H)\le1.01M\)
on \(G\) almost everywhere, since \(|z|\le1\) everywhere.
Thus \(m\ge.332\) and \(D\le M\).
Where \(|z|\le3Mh\) the contribution to \(U\) is at most
\(21MF\) by (9). At each remaining good radius compare it to
\(y=hv\) for \(0\le v\le1,\ hv\in G\). Write \(\|\cdot\|_v\)
for the norm with density \(e^{-v^2}\) on this set. Then
\[
        \|x-hv\|_v^2\ge .21x^2,\qquad
        \|x-hv\|_v^2\ge .05h^2,\qquad \|v\|_v<.44 .           \tag{10}
\]
In fact the three full moments of \(1,v,v^2\) on \([0,1]\)
are in \((.7468,.7469),(.3160,.3161),(.1894,.1895)\),
by integrating the alternating exponential series.
The missing length is at most \(e\tau/(2h)<10^{-6}\)
since \(d\nu/w=2e^{-y^2}dy\) here. Completing the square
in either variable proves (10).

Use the same identity for \(f(x)-f(y)\), now separating
\((x-y)z(x)\) from \(y(z(x)-z(y))\). By (3) and (10)
\[
 \|f(x)-f(hv)\|_v
 \ge |z(x)|\left(\frac23-\frac{.44}{30\sqrt{.05}}\right)
          \|x-hv\|_v \ge .274 |f(x)|.
\]
The two signs in \(\Gamma_r^\pm\) together dominate
\(2e^{-x^2/d-v^2}\). Thus the integral on the left of (9)
over these large values is at most
\(\sqrt\pi\,\mathcal E_r/.274^2<24F\).
This gives \(U\le46MF\). It is important here to count the
actual differences on the scale \(h\) before using a spectral gap.

For the fourth moment write
\[
 q=|x-y|/h,\quad s=x+y,\quad A=\frac{h(q+.1)}{(1+x)(1+y)} .
\]
Both \(y^2 A^2/d\) and \((x-y)^2 A^2/d^2\), multiplied by
\(\Gamma_r^+\), are bounded by \(6(\Gamma_r^++\Gamma_{r^2}^+)\).
If \(q\le1+s/2\), use \(1+\min(x,y)\ge(1-h/2)(1+s/2)\)
in the two denominators. Otherwise
\[
 \log(\Gamma_r^+/\Gamma_{r^2}^+)
 =-r q^2/2+\frac{r d s^2}{2(1+r)^2(1+r^2)}
 \le -.39q^2 .
\]
Use \(1.21 q^4 e^{-.39q^2}<6\) in the latter case.
Now \(D\le MA\) and the first line of the formula for \(V\)
give, by the same expansion of \(xy(z(x)-z(y))\),
\[
 \frac{hV}{\sqrt\pi}\le
  96M^2\big[(2+1)+\sqrt2(4+1)\big]F.
\]
Indeed each difference integral costs twice the corresponding
Dirichlet form times \(\sqrt{\pi(1-s_0^2)}\) at rate
\(s_0=r,r^2\), and the other integral costs at most \(dN\)
times the same normalizer. This proves (6) and finishes WT1.
All estimates hold trivially for \(F=0\).

### Scope and checks

The [scalar checker](check_three_cell_width_trace.py) uses
python-flint with assertions enabled to check the numerical
inequalities. Run it from this directory. The proof uses
[CA1](THREE_CELL_CAP_ACTION.md), [UC1–UC5](THREE_CELL_SCALE_UNIFORM_CAP_COMPATIBILITY.md),
[LO3](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md) and
[BWP1](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md). The earlier
[localized pressure conditions](THREE_CELL_LOCALIZED_PRESSURE_WIDTH_BASIN.md)
and [explicit width neighborhood](THREE_CELL_EXPLICIT_HIGH_WIDTH_NEIGHBORHOOD.md)
give other sufficient conditions. In particular (3) requires
neither a lower energy threshold nor an upper rate cutoff.
No part of the proof gives entry for every maximizing partition.
