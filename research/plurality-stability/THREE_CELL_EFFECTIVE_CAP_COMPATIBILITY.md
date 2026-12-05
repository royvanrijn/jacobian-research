# Effective sharp cap comparison from sliding intervals

The sharp three-label cap penalty has an explicit tolerance on
the width differences for every cap range compactly contained
in the permitted interval. The tolerance does not depend on
the von Mises parameter. This gives a relative comparison for
actual partitions near constant radial widths on bands reaching
\(r=.999\), with a bound on the radial moment of the width defect.

The qualitative cap comparison used the common-center theorem
of Christ and Iliopoulou. The sliding-score argument below
gives explicit errors for the particular interval kernels
needed here. [Christ–Iliopoulou, Proposition 11.1](https://preprint.press.jhu.edu/ajm/sites/default/files/AJM-christ-iliop.pdf#page=38)

## A quantitative comparison for a single cap

Use turns on the circle. Let \(P,Q\) have measures \(p,q\).
The cap has total length \(C\in(0,1)\) and convolution kernel
\(1_{[-C/2,C/2]}\). Assume \(C+q\le1\), set \(M=\min(C,q)\),
and suppose
\[
 |C-q|+\gamma\le p\le C+q-\gamma,\qquad \gamma>0 .
\]
Write \(D\) for the excess agreement of concentric arcs over
\(P,Q\), and set \(s=2\sqrt{MD/\gamma}\).
If \(s\le M/20\), there is an arc \(Q_*\) of width \(q\) with
\[
 |Q\mathbin{\triangle} Q_*|\le
           \bigl(12\lceil q/C\rceil+1\bigr)s .                  \tag{EC1}
\]
If this error \(e_Q\) is at most \(\gamma/8\) and
\(D<\gamma^2/4\), the width-\(p\) arc \(P_*\) concentric with
\(Q_*\) satisfies
\[
 |P\mathbin{\triangle}P_*|\le 4e_Q+\sqrt{8D}.                    \tag{EC2}
\]

To prove these estimates, write \(g=1_{[-C/2,C/2]}*1_Q\).
The score is 1-Lipschitz and takes values in \([0,M]\). Its
nonincreasing rearrangement \(w\) is \(1/2\)-Lipschitz.
Indeed between any two levels in the range of \(g\) there are
two traversals on the circle, each using length at least the
difference of levels. The open band between the values of
\(w\) at two ranks has measure at most the difference of the
ranks. This gives the Lipschitz bound, including when a level
set has positive measure.

For an arc of width \(q\), the rearranged score \(w_*\) equals
\(M\) up to rank \(|C-q|\), decreases at slope \(-1/2\)
to rank \(C+q\), and vanishes thereafter. The function \(w_*-w\)
starts nonnegative, is nonincreasing on the middle interval,
and ends nonpositive. Both scores have mean \(Cq\). In
particular the top \(p\) ranks of \(w_*\) dominate those of \(w\).
Write \(d_p=\int_0^p(w_*-w)\), so \(D\ge d_p\).
If the sign change is after \(p\), monotonicity on the ramp gives
\[
 \int_0^1(w_*-w)_+
 \le d_p \left(1+\frac{C+q-p}{p-|C-q|}\right)
 \le \frac{2M}{\gamma}d_p .
\]
If it is before \(p\), apply the reversed argument to the
negative part, which has the same integral. Consequently
\[
                   \|w-w_*\|_1\le 4MD/\gamma=s^2.              \tag{EC3}
\]
This argument gives the concentric-arc upper bound in this
range directly.

For \(s>0\), the measure of any open band \((a,b)\) with
\([a-s,b+s]\subset(0,M)\) is at most \(2(b-a)+5s\).
Couple \(w,w_*\) on their common rank interval and discard the
ranks where they differ by more than \(s\), of measure at most
\(s\). The rest is bounded by the mass of the enlarged band
for \(w_*\). There are points with \(g\le3s\) and
\(g\ge M-3s\). Otherwise the missing interval of values at
one end of the ramp already contributes more than \(s^2\)
to (EC3).

If \(C\ge q\), choose an ascent interval between \(3s\) and
\(M-3s\) without hitting either level in its interior. Since
there is also a descent, its length is at most
\(M-6s+5s<M=q\). Almost everywhere
\(g'(x)=1_Q(x+C/2)-1_Q(x-C/2)\). The translate of the
ascent interval by \(C/2\) thus captures at least \(q-6s\)
of \(Q\). Enlarge it to a width-\(q\) arc.

If \(C<q\), all points with \(g\ge M-3s\) lie in one component
of \(\{g>M-6s\}\). Two such components would give four
traversals of the band \((M-6s,M-3s)\), with length at least
\(12s\) against the band estimate \(11s\). At least
\(q-C-s/3\) of the circle lies in the high set, by integrating
(EC3) over the high plateau of \(w_*\).
Take a subinterval of the component of length
\(\min(q-C,\text{component length})\).
Its union of centered cap windows is an interval of length
at most \(q\) and at least \(q-s/3\). It is covered by at most
\(\lceil q/C\rceil\) of those windows, using successive
centers at distance at most \(C\) and both endpoints.
Each window misses at most \(6s\) of \(Q\).
If the component endpoint is required, use closed
subintervals approaching the stated length and take a limit.
Extend the resulting interval to length \(q\).
In both cases the symmetric difference satisfies (EC1).
When \(D=0\) the same reasoning works with arbitrarily
small positive \(s\) and compactness of the centers gives
the exact arc.

For (EC2), let \(g_*\) be the cap score of \(Q_*\).
Its common value at the endpoints of \(P_*\) separates the
inside and outside scores. On either side of either endpoint
the score changes with unit slope for at least \(\gamma/2\)
turns. With \(e_P=|P\triangle P_*|\), moving this mass against
\(g_*\) costs at least
\[
 \int_0^{\gamma/2}(e_P-4v)_+\,dv.
\]
The cost is at most \(D+e_Q e_P/2\), since \(g-g_*\) has
maximum norm at most \(e_Q/2\) by equal masses, and
\(\int_{P_*}g-\int_Pg\le D\).
If \(e_P\ge2\gamma\), the lower bound is at least
\(\gamma e_P/4\), which is incompatible with the hypotheses.
For \(e_P<2\gamma\) it is \(e_P^2/8\).
Solving this quadratic bound gives (EC2).

## An explicit three-label range

For \(0<c_-<c_+<m\le1/3\) put
\[
 \gamma=\min(c_-,m-c_+),\quad \ell=\gamma/8,\quad
 N=\left\lceil\frac{1-2m}{2c_-}\right\rceil,\quad
 \eta=\frac{\ell\sqrt\gamma}{100(12N+1)} .
\]
For two three-label partitions with widths \(p_i,q_i\ge m\)
and \(\max_i|p_i-q_i|\le\eta\), the cap rearrangement deficit
is at least \(|p-q|^2/12\) for every \(c\in[c_-,c_+]\).
The coefficient is sharp. This is an effective version of
[(AC1)](THREE_CELL_SHARP_CAP_COMPATIBILITY.md) and applies
without connectedness of the slices.

If the claimed bound fails, each individual deficit is below
\(\eta^2/4\). Apply (EC1)–(EC2) with \(C=2c\): indeed
\(C+q_i<1\) and \(p_i\) is at least \(\gamma\) from either
end of the score ramp. Here \(s\le \eta/\sqrt\gamma\),
\(s\le M/20\), and \(e_{Q_i}\le\ell/100\).
Also \(\sqrt{8D_i}\le \ell/100\), so
\(e_{P_i}\le 5\ell/100\).
Shift each common center so that the right half-circle
contains exactly \(p_i/2\) of the first label. The shift is at
most \(e_{P_i}/2\) by continuity and the linear half-mass
formula for the arc. After shifting, both errors are at most
\(\ell/8\).

The endpoint calculation in (AC1) applies with this
\(\ell=\gamma/8\). Its separations hold since on the same side
the two endpoint tubes have distance at most \(\eta/2+2\ell<c_-\),
and on the opposite sides their circular separation is at least
\(m-2\ell>c_+\).
The two decreasing overlap scores have unit slopes within
\(2\ell\) of the endpoints, as the widths have at least
\(\gamma/2\) separation in position from the ends of the ramps.
Let \(d_{ij}\) be the forward span for cyclic neighbors.
The first-slice arc overlaps are at most \(2\delta\), where
\(\delta=\ell/8\), giving
\(d_{ij}\ge(p_i+p_j)/2-2\delta\).
The three spans sum to one, so
\(d_{ij}\le(p_i+p_j)/2+4\delta<1/2\).
In \([x_i,x_j]\), measure the right half of label \(i\) and
the left half of label \(j\). Their parts beyond this span
are separated from their own prototype endpoints by at least
\(m/2-2\delta\). The third prototype has this much separation
from the span because of the same lower bound on both of
its neighboring spans. For the other slice, replace these
separations by \(m/2-2\delta-\eta/2>\ell\).
Thus the span errors charge only off-tube discrepancies.
These are the block-kernel and span conditions of (AC1).
The per-label center-shift cost is \(\tau_i^2\) and the
unused endpoint loss pays at least \(\ell O/2\), with the
half-mass shifts and total off-tube error as in (AC1).
The span inequality gives
\(\sum_i\tau_i^2\ge |p-q|^2/12-\eta O\).
This contradicts the assumed deficit. The consecutive arc
construction of (AC1) attains equality.

## Relative comparison at high correlations

Use \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\), and let
\(z(t)=p(t)-(1,1,1)/3\) be the width defect of an ordinary
balanced planar partition. In addition to
\(\max_i |z_i(t)|\le\epsilon\) almost everywhere suppose
\[
 \int_0^\infty t^{3/2}|z(t)|^2\,d\nu(t)
       \le 10000 \int_0^\infty \sqrt t\,|z(t)|^2\,d\nu(t).
                                                               \tag{EC4}
\]
The partition is strictly suboptimal unless it is a
regular simplex whenever \(r\) and \(\epsilon\) obey one
of the following rows.

| Correlations | Maximum coordinate deviation \(\epsilon\) |
| --- | ---: |
| \([.95,.97]\) | \(1.5\cdot 10^{-9}\) |
| \([.95,.99]\) | \(10^{-10}\) |
| \([.95,.999]\) | \(4\cdot 10^{-12}\) |

All angular shapes are allowed. The bounded moment condition
allows width defects arbitrarily far out if their contribution
is controlled by the weighted total. These are local results.

Write \(d=1-r^2\), \(W=d^{-1}e^{-r^2(t+s)/d}\),
and \(a=2r\sqrt{ts}/d\). The aligned excess differs from its
quadratic part \(H_r(z)\) by at most
\[
 \frac{2\pi\epsilon}{3}\int |z(t)|^2
             \left(\int W a e^a\,d\nu(s)\right)d\nu(t).
\]
In fact the aligned primitives on the two arguments
\(z_i(t)+z_i(s)\) and \(z_i(t)-z_i(s)\) have third derivatives
bounded by \(\pi a e^a\). The sum of the cubes of the absolute
increments is at most \(4\epsilon(z_i(t)^2+z_i(s)^2)\).
The linear terms sum to zero. This uses the unnormalized
version of the [paired-arc identity](THREE_CELL_SHARP_ALIGNED_PAIR.md).

Set \(c_0=1/20\). On caps up to \(c_0\), use
[(CA1)](THREE_CELL_CAP_ACTION.md) with its parameters
\(b=1/50,\theta=2/5\). Its width condition holds at \(c_0\)
in all the rows below. The difference condition holds down
to \(c_{\rm lo}=4\epsilon/(3b)\). On \([c_0,c_+]\) use the
new explicit estimate, with \(2\epsilon\le\eta\).
Layer cake retains the sharp penalty on the union of both
cap intervals. Compared with the full compatible
quadratic loss \(L_r\) in
[(LO3)–(LO4)](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md),
the omitted small caps cost at most
\[
 \frac{1-\cos(2\pi c_{\rm lo})}{3}
             \int |z(t)|^2\left(\int W a e^a\,d\nu(s)\right)d\nu(t).
\]
For the large caps the analogous cost is at most
\(\frac{\zeta}{3}\int |z(t)|^2\int W a\,d\nu(s)\,d\nu(t)\),
where \(\zeta=\cos(2\pi c_+)+1/2\) and \(c_+\ge1/4\).
These bounds follow from the exponential mean-value theorem
and \(|z(t)-z(s)|^2\le2(|z(t)|^2+|z(s)|^2)\).
The radial rows satisfy
\[
 \int W a\,d\nu(s)\le \frac{r\sqrt{\pi t}}{\sqrt d},
 \qquad
 \int W a e^a\,d\nu(s)
     \le \frac{2r\sqrt{\pi t}}{\sqrt d}
                              \left(1+\frac{2r^2t}{d}\right).
\]
The first integral uses the gamma moment of \(\sqrt s\).
For the second, put \(s=y^2\), complete the square about
\(y=r\sqrt t\), and enlarge the integral of the resulting
nonnegative Gaussian quadratic to the full line.

Using (LO4) and (EC4), the actual stability excess is at
most \(\sqrt\pi/(3\sqrt d)\) times
\(\int\sqrt t\,|z|^2d\nu\) times
\[
 -4(1-r)\bigl(\tfrac34(1+r)-1\bigr)
     +r\zeta
     +2r\bigl(2\pi\epsilon+2\pi^2c_{\rm lo}^2\bigr)
                    \left(1+\frac{20000 r^2}{1-r^2}\right).    \tag{EC5}
\]
For upper endpoints \(u=.97,.99,.999\) take respectively
\(h=1/200,1/1000,1/10000\). Set \(c_+=1/3-h\) and
\(m=1/3-h/2\). The first term in (EC5) is increasing on
these bands and the other terms are nonnegative and
increasing. The directed check at the three upper endpoints
establishes strict negativity and all the width conditions.
At zero width defect the usual equal-width equality
argument gives the regular simplex.

## Arbitrary exterior widths through \(.999\)

There is also a version without (EC4). Throughout
\([.95,.999]\) suppose
\(\max_i |z_i(t)|\le 4\cdot10^{-14}\) for \(t\le T=10^6\).
The widths at \(t>T\) are unrestricted. Then the partition
is strictly suboptimal unless it is a regular simplex.

Put \(u=z1_{[0,T]}\), \(v=z1_{(T,\infty)}\),
\(E_c=\int\sqrt t\,|u|^2d\nu\), and \(E_e=\int|v|^2d\nu\).
Use the exact aligned excess identity
\[
 X_r(p)=P_r(z)-\int L_r(t,p(t))\,d\nu(t),
\]
where \(P_r\) is the positive Mehler energy of the
centered-arc indicator changes, and \(L_r\) is the loss
from the pairing of the profile with the constant widths.
This identity also holds for \(b+u\) without ordinary balance.
The full pairing of the actual partition is bounded by the
aligned pairing minus its cap deductions on core pairs.

First compare the aligned pairing of \(b+u\) with the
simplex, retaining the cap deductions from core pairs.
The calculation of (EC5) applies to \(u\) with the following
corrections.

- In (LO3) use the even OU variance rather than the
  squared norm for \(f(x)=x u(x^2)\).
  The extra mean term is \(\sqrt d\,|\int u\,d\nu|^2\).
  Since \(\int u=-\int v\) by ordinary balance, it is
  at most \(e^{-T}E_e\).
- Pairs from the core to the exterior have zero exterior
  argument in \(u\). The full compatible loss from these
  pairs is at most \(\frac14\int_{t\le T}|u(t)|^2
  \int_{s>T}W a e^a\,d\nu(s)\,d\nu(t)\).
  Here the ordered pairs give a factor two and
  \(e^a-e^{-a/2}\le(3/2)a e^a\).
  With \(k=(1-r)/(1+r)\), the inner row is at most
  \[
    \frac{4r\sqrt t}{d^2}\sqrt{2\pi d}\,
                        (d+r^2t)e^{-kT/2}.
  \]
  Indeed \(y=\sqrt s\ge\sqrt T\) implies
  \(y-r\sqrt t\ge(1-r)\sqrt T\).
  Reserve half of the squared displacement for this
  tail and integrate the remaining Gaussian quadratic
  over the full line. The row is less than
  \(10^{-90}\sqrt t\).

In (EC5) one can now use \(T\) in place of \(10000\).
The width bound is one hundredth of that in the last
row, so its contribution to (EC5) is no larger.
The core upper bound including both corrections is
at most \(-E_c/2500+10^{-90}E_c+e^{-T}E_e\).

The exterior one-body loss is at least \(E_e/4\).
In fact (AP1) with the other width vector equal to \(b\)
gives the row \(\int K_0(t,s)(3S_a(b)-2S_a(h))d\nu(s)\),
where \(h=(0,1/2,1/2)\) and \(K_0=W I_0(a)\).
The angular coefficient is nonnegative, since the
difference of the two circular agreement curves
\(3(1-3|x|)_+-2(1-2|x|)_+\) has mean zero and changes
sign once from positive to negative as circular distance
increases. When \(a\ge1000\), it exceeds \(1/2\):
the von Mises mass outside \(|\theta|\le\pi/12\) is bounded
by \(24e^{-a(\cos(\pi/24)-\cos(\pi/12))}<1/25\),
and inside that range the three-sector agreement is at
least \(7/8\). The two-sector agreement is at most one.
Given \(t>T\) the conditional radial law assigns probability
at least \(1-e^{-r^2t/(4d)}>1/2\) to
\(\sqrt s\ge r\sqrt t/2\), by the two-dimensional Gaussian
radial tail. There \(a\ge r^2t/d>1000\), which proves the
one-body loss estimate.

Finally, set \(w(t)=\sqrt t\) for \(t\le T\) and \(w(t)=1\)
outside. The pair kernel on the centered-arc transfers is
bounded by \(W e^a\) times the product of the width defect
norms. Its squared weighted Hilbert–Schmidt integral on
\(\{t>T\}\times[0,\infty)\) is bounded by
\[
 \iint_{\{t>T\}}\frac{W^2 e^{2a}}{w(t)w(s)}\,d\nu(t)d\nu(s)
 \le \frac{e^{-kT}}{k\,d^2}
                   \left(\frac{\sqrt\pi}{\sqrt k}+\frac1k\right)
 <10^{-200}.
\]
Use \(2\sqrt{ts}\le t+s\) and \(1/w(s)\le1+s^{-1/2}\).
Thus adding the exterior widths to \(P_r(u)\) costs at
most \(10^{-100}(E_e+2\sqrt{E_c E_e})\).
The core and exterior losses dominate these errors for
all \(E_c+E_e>0\). Equality at zero width defect is as
in the preceding comparison.

[Directed comparison checker](check_three_cell_effective_cap_compatibility.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_effective_cap_compatibility.py
