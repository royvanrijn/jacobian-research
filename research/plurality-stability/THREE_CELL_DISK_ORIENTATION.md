# A sharp asymmetric arc inequality and the orientation of disk masses

Take a balanced measurable planar three-partition. At radius \(\sqrt{2t}\)
let \(p(t)\) be its vector of circular proportions, \(b=\mathbf1/3\),
\(z=p-b,\ B=|z|^2,\ d\nu=e^{-t}dt\). Thus \(\int z\,d\nu=0\).
Let \(X_r\) be the gain over the regular tripod of the three separately
centered arcs of these widths. By [circular rearrangement](THREE_CELL_D900_STOPPING.md#the-same-profile-at-every-rate)
this bounds the ordinary gain from above. The angular arrangement on
each circle is arbitrary. Write
\[
 Z(c)=\int_0^c z\,d\nu,\qquad
 E=\int \min(1,\sqrt t)\,B(t)\,d\nu .
\]
Thus \(Z(c)\) records the excess Gaussian masses of the three labels in
the centered disk of radius \(\sqrt{2c}\).

**DO3.** Suppose a nontripod matches or beats the tripod at some
correlation in a row of the table. For every \(a,c\) in the indicated
cut interval,
\[
 |Z(a)|>0,\qquad
 \frac{Z(a)}{|Z(a)|}\cdot Z(c)>g\sqrt{.2 E}.                      \tag{1}
\]

| Correlation | Disk cuts | \(g\) |
| --- | --- | ---: |
| [.9025,.92] | [.12,.46] | .014 |
| [.92,.95] | [.16,.23] | .003 |

In particular the disk excess vectors make pairwise acute angles.
One fixed label has an excess of constant sign and magnitude above
\(.2g\sqrt{.2E}\) across the entire cut interval. Indeed the directions
lie in the centered label plane. Measured from any one of them the
others lie between \(-90\) and \(90\) degrees, and the total span is
less than \(90\) degrees by pairwise acuteness and compactness.
One of the six signed coordinate projections is within \(30\) degrees
of the bisector and has length \(\sqrt{2/3}\). Use
\(\sqrt{2/3}\cos(75^\circ)>.2\).

**DO4.** On [.9025,.95] every nonconstant balanced width law constant
on each side of one arbitrary radial cut loses strictly. The proof
below also covers a relative neighborhood of every such profile.
This includes the [two-shell obstruction to a blanket prefix bound](THREE_CELL_SPECTRAL_HEADS.md#two-limitations).
Any nontripod competitor through .92 must therefore meet (1),
avoid those neighborhoods and satisfy one of the
[16 higher-degree alternatives](THREE_CELL_SPECTRAL_HEADS.md#the-remaining-degrees).
This does not settle the unrestricted interval above .90365.

## Charging either end of a pair

**DO1.** Take any finite nondecreasing convex \(k\) on \([-1,1]\)
and use the angular kernel \(k(\cos\theta)\) with normalized circular
measure. Denote its total mass by \(M\), its summed aligned pairing
at widths \(p,q\in\Delta_3\) by \(L(p,q)\), and let
\[
 S=L(b,b),\quad H=L(h,h),\quad h=(0,1/2,1/2),\quad
 D=M-6(H-S),\qquad \xi=4H-3S-M .
\]
Then, with \(B_p=|p-b|^2\),
\[
 L(p,q)-S\le M(p-b)\cdot(q-b)
      -D\max(B_p,B_q)-\frac{\xi}{2}|p-q|^2 .                     \tag{2}
\]
The two ordered bounds using \(B_p\) or \(B_q\) hold separately.
The coefficient $D$ is nonnegative on the single caps and the paired sums
used below. The coefficients in (2) are sharp successively at
\(p=q=h\) and at distinct pure widths. The older
[AP1](THREE_CELL_SHARP_ALIGNED_PAIR.md) uses the average of the two
squared deviations in place of their maximum.

Here is the cap proof, including why the larger caps can be used.
A cap of size \(x\) has kernel \(1_{\{|\theta|\le\pi x\}}\), and
\[
 F_x(u)=\tfrac12\big[u^2-(|u|-x)_+^2+(|u|-2+x)_+^2\big],
 \qquad L_x(p,q)=\tfrac12\sum_i[F_x(p_i+q_i)-F_x(p_i-q_i)] .
\]
This follows by integrating the arc endpoints, as in AP1. We have
\(M=x,\ H=x-x^2/2\), and \(S=x-3x^2/4\) for \(x\le2/3\),
\(S=1/3\) thereafter. The [exact polynomial check](check_three_cell_asymmetric_pair.py)
proves the ordered bound for

* each cap \(0\le x\le2/3\),
* the **sum** of the caps \(x\) and \(5/4-x\) for \(2/3\le x\le1\).

For the first case \(D=x-3x^2/2\). For the second, the sum is
\((1-x)(2-3x)+(5/4-x)(1-3(5/4-x)/2)\), positive on the stated
interval. A constant kernel has equality. In the layer integral
of the original kernel the weight of the cap \(x\) is
\(\pi\sin(\pi x) k'(\cos(\pi x))\). Each \(x\in[2/3,1]\)
can be paired with \(5/4-x\in[1/4,7/12]\) since both factors
of this weight are at least as large at the smaller cap.
The map has absolute derivative one and these intervals are disjoint.
The remaining weights are nonnegative on the first range.
The layer formula holds almost everywhere by convexity, including
when the endpoint value at one is immaterial. This proves (2).

### Exact check on the two simplices

Minimize the slack with \(B_p\) in place of the maximum, at fixed
\(x\). It is continuously differentiable in \(p,q\), including at
each hinge. In a coordinate put \(m=p_i+q_i,\ d=p_i-q_i\).
For a cap \(u\) the five pieces are
\[
 L:m\le u,\quad H:m\ge2-u,\quad P:d\ge u,\quad Q:d\le-u,
 \quad M:u\le m\le2-u,\ |d|\le u .
\]
They cover the square since \(|d|\le\min(m,2-m)\). In a cap pair
an L or H at the smaller cap stays L or H respectively. An M
becomes L, H or M. A P becomes L, H, M or P, and likewise for Q.
If just \(p_i\) is positive only P and L are needed, with Q and L
when just \(q_i\) is positive. Both zero gives L. This gives
10 single or 20 paired states including the support masks.
Simultaneous permutations reduce the three coordinates to unordered
triples of states.

Eliminate one positive entry on each side by the unit sum. With \(v\)
the free entries, the slack times 2304 is
\((v,1)^\top A(x)(v,1)\) with integer polynomial entries. The
checker scales cap sizes by 4 and \(H,S,D,\xi\) by 192, multiplies
by 6 and symmetrizes by adding the transpose. At a minimum in the
relative interior of its support face the free gradient vanishes.
The matrix \(C\) obtained by dropping the last row and column has
nonzero determinant polynomial in every nonempty case. Apart from
finitely many \(x\), solve by Cramer's rule. The stationary value of
the scaled slack is \(\det A/\det C\), also for a vertex with
\(\det C=1\).

A negative feasible value requires the same sign for \(\det C\),
\(-\det A\) and all nonzero feasibility numerators, away from their
finitely many roots. Divide out their common polynomial and test
both signs. On an interval \((l/s,h/s)\) substitute
\(x=(l+ht)/(s+st)\) and clear the denominator. One nonzero
polynomial with all coefficients nonpositive excludes simultaneous
positivity. Discard polynomials already strictly positive and bisect
as needed. The checker excludes 193 single and 1487 paired cases,
with respectively 8 and 14 identically zero stationary values and
19 and 39 impossible supports. Continuity for fixed \(p,q\) covers
all omitted parameter values. Interchanging the ordered pair
finishes the proof.

## The radial inequality and its signed form

**DO2.** Set \(d=1-r^2,\ A=2r\sqrt{ts}/d,\ W=d^{-1}e^{-r^2(t+s)/d}\).
Use (2) for \(k(c)=e^{Ac}\) and write \(K=WM,\ J=WD,\ Y=W\xi\).
Thus \(K\) is the ordinary radial Mehler kernel and \(Y\ge0\) by AP1.
Integrals below use \(\nu\) at each radius. Then
\[
 X_r\le \langle z,Kz\rangle-\iint J(t,s)\max(B(t),B(s))
                  -\tfrac12\iint Y(t,s)|z(t)-z(s)|^2 .             \tag{3}
\]
The extra loss over AP4 is \(\tfrac12\iint J|B(t)-B(s)|\).
It holds simultaneously for the full angular expansion.

For the polar powers of \(J\), write
\[
 J(t,s)\,d\nu(t)d\nu(s)=\sum_{n\ge1} b_n D_n\,d\mu_n(t)d\mu_n(s),
 \quad b_n=d(2r)^n\Gamma(1+n/2)^2/n!,\quad
 \mu_n=\operatorname{Gamma}(1+n/2,d)
\]
with scale \(d\), where
\[
 D_n=\frac1{\pi^2}\sum_{\substack{1\le m\le n\\m\equiv n\bmod 2}}
 \frac{2^{1-n}\binom n{(n-m)/2}}{m^2}
 \left(\tfrac{27}2 1_{3\nmid m}-12\,1_{m\ {\rm odd}}\right).
\]
These are the [sharp diagonal coefficients](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)
obtained by expanding the exponential and taking Fourier coefficients
of the cosine powers. The series converges absolutely after integration
since \(b_n\le d(n+1)r^n\) and the angular functionals are bounded.
All \(D_n\) are positive. For even \(n\) keep \(m=2\). For odd
\(n\), before weighting by the decreasing binomial factors the
sequence on odd \(m\) sums to zero over the infinite range, by
\(\sum_{m\ {\rm odd}}(3/2- (27/2)1_{3\mid m})/m^2=0\).
Every partial sum is positive. Immediately after any negative term
the rest groups into triples ending at successive odd multiples
\(j\ge9\) of three, with
\(1/(j-4)^2+1/(j-2)^2<8/j^2\). Each such triple sums to a
negative number. Apply summation by parts.

For a slab \([l,h]\) use \(t_n=(1+n/2)(1-h^2)\).
Take \(\chi_n=1_{t<t_n}\) through \(n_0\) and \(1_{t\ge t_n}\)
afterward. In each of the first 50 powers use
\[
 \max(B(t),B(s))\ge (B(t)+B(s))/2+
 .65(\chi_n(t)-\chi_n(s))(B(t)-B(s))/2 .
\]
Keep the average alone in the rest. The result is the signed
comparison of [AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md#directed-reduction-to-one-radial-probe)
with unchanged positive and negative spectral terms and an increased
or decreased diagonal weight at each radius. Specifically
\[
 X_r\le\langle z,(K+Y)z\rangle-\int w_r B\,d\nu,\qquad
 w_r(t)=\int (J+Y)(t,s)\,d\nu(s)+
 .65\sum_{n=1}^{50}D_n a_n(x)(\chi_n(t)-\mu_n(\chi_n)),
 \quad x=r^2t/d,
\]
where \(a_n(x)=e^{-x}(2\sqrt{x})^n\Gamma(1+n/2)/n!\).
This identity uses \(b_n\,d\mu_n/d\nu=a_n\). The choice of which
endpoint pays can thus vary with the polar order, without changing
the profile in any order.

## A continuum of disk tests

Here are details of the [signed Gram replay](check_three_cell_disk_orientation.py).
The endpoints of the first five slabs are
\(.9025,.906,.9095,.913,.9165,.92\). Continue at
\(.924,.928,.932,.935,.938,.94,.942,.944,.946,.948,.949,.95\).

| Upper rate | \(n_0\) | \(N\) | \(k\) | \(\delta\) | \(\lambda\) | Mesh spacing \(s\) | \(w_{\min}\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| through .92 | 10 | 54 | .96 | .038 | .039 | 1/2000 | .45 |
| above .92 | 16 | 69, 76, 82 | .993 | .0045 | .08 | 1/5000 | .43 |

The last three cutoffs \(N\) run through .932, .942 and .95
respectively. The mesh includes both ends of the specified cut
interval. Use a common lower row \(w\le w_r\) for the slab. Split
the AP7 fine grid in \(l^2t/(1-l^2)\) at every \(t_n\) and mesh
point. The unmodified row uses monotonicity and the first 200 positive
terms at the lower endpoint as in AP7. For the correction the largest
possible \(\mu_n(\chi_n)\) occurs at \(h\) for the lower interval and
\(l\) for the upper interval. Each \(a_n\) increases to \(x=n/2\)
and then decreases. Use the smaller endpoint for positive corrections
and the largest attainable value for negative ones. On the first
panel keep the AP7 degree-one lower bound times \(\sqrt t\), omitting
positive corrections. For \(n>n_0\) bound \(a_n(x)/\sqrt t\)
from above at the upper rate and right endpoint, since there
\(x<(n-1)/2\). Thus \(w\) is a positive step function except for
a multiple of \(\sqrt t\) on the first panel. The replay verifies
\(w>.2\min(1,\sqrt t)\) for \(t>0\) and \(w>w_{\min}\) on the
cut interval up to endpoints of measure zero.

For a balanced scalar function \(f\) use the Hilbert space with
norm \(\|f\|_w^2=\int wf^2\,d\nu\). Let \(L f=\int\Phi f\,d\nu\)
where \(\Phi\) is the AP7 even and odd basis at \(h\), with \(2N\)
coordinates. Its Gram \(G=LL^*\) centers \(\Phi\) against the
reciprocal measure \(d\nu/w\). The AP7 energy matrix \(H\)
uses total degree \(2N\), angular cutoff 96, upper rate for positive
terms and lower rate for negative ones. The reciprocal trace bound
in AP7 verifies tail \(<1-k-\delta\). Consequently with
\(Q=kI-L^*HL,\ U=\int wB\,d\nu\),
\[
 X_r\le-\sum_i\langle z_i,Qz_i\rangle_w-\delta U.                 \tag{4}
\]
On the span of \(L^*\) the form matrix is \(kG-GHG\), and on its
orthogonal complement \(Q=kI\). Directed symmetric elimination
gives exactly one negative pivot and no zero pivot.

Let \(f_c\) represent the disk functional \(\int_0^c f\,d\nu\)
in the balanced space. It is the indicator centered in \(d\nu/w\)
and divided by \(w\). With \(b_c=Lf_c\) the checker verifies at
every mesh cut
\[
 \langle f_c,Q^{-1}f_c\rangle_w
 = k^{-1}\left(\|f_c\|_w^2+
 b_c^\top(kI-HG)^{-1}H b_c\right)<-\lambda .                     \tag{5}
\]
The identity follows by multiplying out the inverse. The disk
moments and Gram entries use the same half-integer integrals on
the split panels. Since the form has negative index one, the
\(Q\)-orthogonal complement of \(Q^{-1}f_c\) is nonnegative.
Subtract the projection onto that vector to obtain
\[
 \langle f,Qf\rangle_w\ge-\lambda^{-1}
                  \left|\int_0^c f\,d\nu\right|^2 .
\]

Now assume competition. Equal widths are covered by
[equal-width rigidity](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences),
so \(U>0\). Choose any cut \(a\), and a unit vector \(e\) parallel
to \(Z(a)\), arbitrary if it vanishes. Use the nearest mesh cut
to \(c\) for the scalar projection along \(e\), and the nearest to
\(a\) for the orthogonal components. At either end Cauchy–Schwarz
bounds the interpolation error by
\(\sqrt{s/(2w_{\min})}\) times the corresponding component norm.
The true orthogonal components at \(a\) vanish. Equations (4)–(5)
and the Euclidean triangle inequality yield
\[
 \sqrt{\delta\lambda U}\le |e\cdot Z(c)|+
                    \sqrt{s/(2w_{\min})}\sqrt U .
\]
The difference of constants exceeds \(g\) in each row. First take
\(c=a\) to prove nonvanishing. Choose \(e=Z(a)/|Z(a)|\) and use
continuity in \(c\) to preserve the positive sign. This proves (1).

## All two-shell widths and a relative neighborhood

Fix \(T>0\), \(p=1-e^{-T},\ q=1-p\). Every such balanced step
has \(z_0=v(1_{t<T}-p)\) for a fixed centered vector \(v\).
Assume \(v\ne0\). Drop the nonpositive last term of (3) and call
the remaining upper bound \(R(z)\). We show
\[
 R(z_0)<-.0015\,\min(1,\sqrt{T/.0005})\|z_0\|_{L^2(\nu)}^2 .      \tag{6}
\]
For \(T\le.0005\) the centered radial energy divided by \(|v|^2\)
is at most \(11T^2\), since \(K\le e^T/d<11\) on the inner square
by \(I_0(A)\le e^A\). The row \(\int J(t,s)\,d\nu(s)\) is
\(D_*(x)\) of SD2. For \(t\le T\) its first term at the lower
rate gives at least \(\sqrt t/2\) by monotonicity of the full row.
Using just the first argument of the maximum gives a loss of at
least \(.33T^{3/2}|v|^2\), since \(q^2>.99\). The net loss exceeds
\(.08T^{3/2}|v|^2\), sufficient for (6).

For \(T\ge5\), use the first radial Laguerre moment \(Te^{-T}\)
of the centered indicator and bound the other radial eigenvalues
by \(r^4\). Relative to \(pq|v|^2\) this gives energy at most
\[
 r^4+(1-r^2)r^2 T^2/(e^T-1)<.86 .
\]
The ratio involving \(T\) decreases there. On the outer shell
\(x>21\), so SD2 gives loss exceeding \(.88p>.87\) in the same units.

For intermediate cuts write \(u_n=\mu_n([0,T])\), \(v_n=1-u_n\),
and \(a_n^0=2^{-n}\binom{n}{n/2}\) for even \(n\), zero otherwise.
Set \(D_0=0\). The exact difference \(pq-R(z_0)/|v|^2\) is
\[
 \sum_{n\ge0} b_n\left[
 a_n^0 u_n v_n+
 D_n\left(q^2u_n^2+p^2v_n^2+
                2\max(p,q)^2u_nv_n\right)\right].               \tag{7}
\]
Indeed the radial energy is \(pq\) minus the probability of an
inner-to-outer crossing, by the Markov property. The maximum uses
the larger squared amplitude on every crossing. This choice is
essential to the lower bound. All coefficients in (7) are
nonnegative.

The [two-shell checker](check_three_cell_two_shells.py) proves (7)
exceeds \(1.003pq\) using only \(n\le200\). Subdivide the rate
interval into 760 equal parts and \(T/d\in[.002,52]\) into 5000
geometric parts. This covers \(.0005\le T\le5\). Each \(b_n\)
has minimum at an endpoint, by unimodality. Gamma probabilities
use the lower endpoint for \(u_n\) and upper for \(v_n\).
For \(p,q\) use the corresponding extremes of the product
\(T=d(T/d)\). The replay rounds the nonnegative factors down in
units of \(10^{-9}\) and upper bounds up, using ball arithmetic
for the initial enclosures. The product grid uses \(10^{-7}\)
units for \(T\) and two tables for its exponential. Signed 64-bit
integer products are bounded before use, in particular each dot
product is below \(5\cdot10^{18}\). The final comparison uses
integer arithmetic on every intersecting box.

For arbitrary balanced widths with
\[
 \|z-z_0\|_2\le .0002\min(1,\sqrt{T/.0005})\|z_0\|_2
\]
the same strict sign holds. Indeed \(K\) is a contraction and the
row of \(J\) lies in \([0,1]\) by SD2. The difference of two maxima
is bounded by the sum of absolute differences in the two arguments,
so \(|R(z)-R(z_0)|\le3\|z-z_0\|_2(\|z\|_2+\|z_0\|_2)\).
This proves DO4.

## Limitation of the comparison

**DO5.** The exact maximum in (3) still leaves a positive upper
bound at .92 for the [48-shell profile](three_cell_aligned_pair_midpoint_obstruction.json)
from [AP6](THREE_CELL_SHARP_ALIGNED_PAIR.md#a-balanced-example-requires-the-midpoint-reserve).
The AP4 bound exceeds .020. The bound (3), including \(Y\), lies
between .0079 and .0082, while the actual aligned gain is below
\(-.010\). The replay integrates the three pair statistics by the
same gamma expansion through 240. For each cosine power the
kernel has absolute value at most one, so \(|M|,|H|,|S|\le1\),
\(|D|\le13,\ |\xi|\le8\). Since \(B\le2/3,\ |p-q|^2\le2\),
40 bounds each absolute coefficient, also for the exact gain.
Sum \(40d(n+1)r^n\) for the discarded terms. Thus even a profile
passing the disk-direction argument for the upper bound can lose
strictly. A full comparison still needs information about the
angular pair beyond the two squared amplitudes and the squared
difference.

## Replay

Run from the repository root with assertions, NumPy and python-flint.

    python3 research/plurality-stability/check_three_cell_asymmetric_pair.py
    python3 research/plurality-stability/check_three_cell_disk_orientation.py --workers 5
    python3 research/plurality-stability/check_three_cell_two_shells.py

The cap proof uses exact integer polynomials. The other checks use
directed arithmetic with the inherited AP7 basis and tail argument,
SD2 row monotonicity, aligned-arc comparison and equality case.
This is internal computer-assisted evidence.
