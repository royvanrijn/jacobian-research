# Scale-uniform sharp cap compatibility

Let \(A,B\) be any measurable three-label partitions of the
circle, with widths \(p_i,q_i\ge 3/10\). Measure angles in
turns, with normalized Lebesgue measure. Let \(R_c(A,B)\) be
the sum of the three deficits from independently concentric
arc pairs for the kernel \(k_c(x)=1_{\{|x|_{\mathbb T}\le c\}}\).
Put \(c_*=7/25\). For every \(0<c\le c_*\),
\[
 \max_i |p_i-q_i|\le 10^{-6}c
 \quad\Longrightarrow\quad
 R_c(A,B)\ge \frac{|p-q|^2}{12}.                       \tag{UC1}
\]
The coefficient is sharp. The admissible width difference is
linear in the cap radius, uniformly as that radius tends to
zero. There is no connectedness hypothesis on either slice.

The proof refines the sliding-score argument of
[effective cap compatibility](THREE_CELL_EFFECTIVE_CAP_COMPATIBILITY.md).
The proof estimates the missing area by integrating coverage
multiplicities of the overlapping cap windows.

## An inverse bound independent of the width-to-cap ratio

For a single label write \(C=2c\), let \(p,q\) be its two
widths, and let \(P,Q\) be the two label sets. Set
\(M=\min(C,q)\) and \(\gamma=c/8\). The widths lie in
\([3/10,2/5]\), and \(C+q\le 24/25<1\). When
\(|p-q|\le 10^{-6}c\), we have
\[
 |C-q|+\gamma\le p\le C+q-\gamma.
\]
For the lower inequality when \(C\ge q\), use
\(p+q-C\ge 3/5-14/25=1/25>\gamma\). When \(C<q\),
use \(p-q+C\ge 2c-10^{-6}c\). The upper bound follows
from the same estimate with \(p,q\) interchanged.

Let \(D_0\) be the single-label cap deficit, and let
\(g=k_c*1_Q\). The function \(g\) is continuous and
1-Lipschitz, since moving the interval changes its score
at instantaneous rate \(1_Q(x+C/2)-1_Q(x-C/2)\) almost
everywhere. Its nonincreasing rearrangement \(w\) on
\([0,1]\) is \(1/2\)-Lipschitz. Indeed, between any two
levels strictly within the range of \(g\), there are two
disjoint traversals of their open band on the circle, each
with length at least the level difference. For two ranks
\(u<v\), apply this to levels strictly between \(w(v)\) and
\(w(u)\) and let them approach the two endpoints. The band
has measure at most \(v-u\) by the definition of the
rearrangement. This argument includes levels with positive
measure, and a constant score gives a constant \(w\).

For a width-\(q\) arc, the rearranged score \(w_*\) equals
\(M\) up to rank \(|C-q|\), decreases at slope \(-1/2\)
to rank \(C+q\), and vanishes thereafter. This is the
overlap formula for two intervals, with \(C+q\le1\).
The difference \(w_*-w\) is nonnegative on the first
plateau, nonincreasing through the ramp, and nonpositive
on the last plateau. Its integral is zero because both
scores have mean \(Cq\). In particular all prefix
integrals are nonnegative, so \(D_0\ge d_p\ge0\), where
\(d_p=\int_0^p(w_*-w)\). If the sign change is after
\(p\), the positive part after \(p\) is bounded by
\((C+q-p)(w_*-w)(p)\), while
\(d_p\ge (p-|C-q|)(w_*-w)(p)\). If the sign change is
before \(p\), apply the reversed argument to the negative
part, using its equal integral and the suffix from \(p\).
Consequently
\[
 \|w-w_*\|_1\le 4MD_0/\gamma .
\]
The nonnegative prefix comparison itself holds without the
strict margin on \(p\). For caps with \(C+q>1\), it also
implies the ordinary arc rearrangement inequality by
complementing the cap and the set \(Q\): the pairing equals
\(Cp-p(1-q)\) plus the pairing with a cap of length \(1-C\)
and a half-turn of \(Q^c\). These new lengths sum to less
than one.

Write \(s=2\sqrt{MD_0/\gamma}\). We show that when
\(s\le M/20\), there is a width-\(q\) arc \(Q_*\) such
that
\[
                    |Q\triangle Q_*|\le54s .            \tag{UC2}
\]
Assume first \(s>0\). By discarding the ranks where
\(|w-w_*|>s\), of measure at most \(s\), an open score
band \((a,b)\) with \([a-s,b+s]\subset(0,M)\) has
measure at most \(2(b-a)+5s\). There are points with
score at least \(M-3s\) and at most \(3s\). Otherwise
the missing triangular portion of the ramp contributes
at least \(9s^2\) to \(\|w-w_*\|_1\).

If \(C\ge q\), choose an ascent from \(3s\) to \(M-3s\)
which stays in the open band between its endpoints.
A descent with these levels has disjoint interior and
length at least \(M-6s\). By the band bound the ascent
has length at most \(M-s<q\). The integral of \(g'\)
along it is \(q-6s\), so its translate by \(C/2\)
captures at least \(q-6s\) of \(Q\). Enlarge to width
\(q\), giving error at most \(12s\).

Now suppose \(C<q\). A cap window with score at least
\(C-3s\) suffices if \(q-C<8s\): enlarge it to width
\(q\), giving error at most \(22s\). Otherwise all points
with \(g\ge C-3s\) lie in one component \(K\) of
\(\{g>C-6s\}\). Two such components would give four
traversals of \((C-6s,C-3s)\), of total length at least
\(12s\), against the band bound \(11s\). The low score
point makes \(K\) a proper interval of the circle.
The high set has measure at least \(q-C-s/3\), since a
missing portion of the plateau \(w_*=C\) costs at least
\(3s\) per unit rank. The rank length of the larger set
\(\{g>C-6s\}\) is at most \(q-C+14s\). Otherwise, between
ranks \(q-C+12s\) and \(q-C+14s\), the triangular difference
\(w-w_*\) already integrates to more than \(s^2\).
Both ranks lie in the ramp, since \(20s\le C\). Over the
plateau ranks the total charge for \(C-g\) is at most
\(s^2\), and the rest of the larger set has rank length
at most \(14s\) with \(C-g<6s\). Thus
\(\int_K(C-g)\le85s^2\).

Take an interval \(I\) in \(K\) of length
\(\min(q-C,|K|)\), using the component itself if needed.
Its length is at least \(q-C-s/3>7s\). The arc
\(J=I+[-C/2,C/2]\) has length between \(q-s/3\) and \(q\).
Since \(C\ge20s\), each point in \(J\) at distance at least
\(7s\) from both endpoints has covering multiplicity at
least \(7s\) in the windows centered in \(I\).
These lengths can be computed on a lift to the line
because \(|I|+C\le q<1\). Fubini applied to
\(\int_I(C-g)\) bounds the missing area in that eroded
arc by \(85s/7\). The two end strips contribute at most
\(14s\), and enlargement to width \(q\) contributes at
most \(s/3\). The missing area in the enlarged interval
is less than \(27s\), proving (UC2). If \(D_0=0\), the
same proof applies to arbitrarily small positive \(s\)
with \(\|w-w_*\|_1\le s^2\). Compactness of arc centers
then gives (UC2) with zero error.

Let \(P_*\) be the width-\(p\) arc centered with \(Q_*\).
When \(e_Q=|Q\triangle Q_*|\le\gamma/8\) and
\(D_0<\gamma^2/4\), the same linear overlap scores give
\[
                e_P=|P\triangle P_*|\le4e_Q+\sqrt{8D_0}.
                                                               \tag{UC3}
\]
Indeed \(k_c*1_{Q_*}\) has unit slope in absolute value
within \(\gamma/2\) of each prototype endpoint and is
monotone as one moves away from its center. Subtract the
common endpoint score. Only \(4v\) of \(P\triangle P_*\)
can lie within distance \(v\) of the endpoints, so the
one-body loss is at least
\(\int_0^{\gamma/2}(e_P-4v)_+\,dv\).
It is at most \(D_0+e_Qe_P/2\): replace the score by
\(k_c*1_Q\), using its sup-norm difference at most \(e_Q/2\)
by equal masses, then use the arc rearrangement bound on
the pairing of \(P_*\) and \(Q\).
If \(e_P\ge2\gamma\), the lower bound is at least
\(\gamma e_P/4\), contradicting the hypotheses. Otherwise
it is \(e_P^2/8\), which yields (UC3).

## Three-label coupling and the sharp coefficient

Put \(\eta=10^{-6}c\), \(\ell=c/64\), and
\(\delta=\ell/8\). Suppose (UC1) fails. Each single-label
deficit is then strictly below
\(|p-q|^2/12\le\eta^2/4\). We have \(c\le M\le 2c\) and
\(s<4\eta\). Thus (UC2) gives \(e_Q\le216\eta\) and
(UC3) gives \(e_P<866\eta\). Shift each common center to
\(x_i\) so the right half-circle contains exactly \(p_i/2\)
of \(A_i\). The adjustment is at most \(e_P/2\): by equal
masses the actual half-mass differs from that of the
prototype by at most \(e_P/2\) at every tested center, and
the prototype's half-mass changes linearly with slope
\(-1\) at those centers. Continuity gives the claimed
adjustment. The two shifted prototype errors are at most
\(1732\eta<\delta\).

For a fixed label let \(P_i,Q_i\) be the two arcs at the
adjusted center and \(f_i=1_{A_i}-1_{P_i}\),
\(g_i=1_{B_i}-1_{Q_i}\). Use \(O_{A,i},O_{B,i}\) for the
absolute defect masses outside radius-\(\ell\) tubes of
the corresponding endpoints. The integrals of \(f_i\) on
both half-circles vanish. On both endpoint tubes the cap
kernel is one when the endpoints are on the same side of
\(x_i\), and zero when they are on opposite sides. Indeed
same-side distances are at most \(\eta/2+2\ell<c\).
Opposite-side distances are between \(3/10-2\ell\) and
\(2/5+2\ell<1/2\), so there is no wrap, and the lower
endpoint exceeds \(c\). The cross term with this
half-circle block kernel vanishes by half-mass matching
for \(f_i\). Its difference from the actual cross term
has magnitude at most \(\delta(O_{A,i}+O_{B,i})\).

The \(A_i\) one-body loss is at least \(\ell O_{A,i}\)
by the unit slopes and centered monotonicity. Write
\(\tau_i=\int_{\mathrm{right}}g_i\), so
\(|\tau_i|\le\delta\). In the \(B_i\) one-body loss first
translate its prototype by \(\tau_i\). This matches its
two actual half-masses. The translation costs exactly
\(\tau_i^2\) by the linear score near both endpoints,
and on each half the remaining loss is at least
\((\ell-|\tau_i|)O_{B,i}\) in total over the two halves.
Here the local overlap ramps extend at least
\(\gamma/2>2\ell\) around the old endpoints, and the
shifted interval agrees with the old one outside the
endpoint tubes. Together these estimates bound the
single-label deficit below by
\(\tau_i^2+\ell(O_{A,i}+O_{B,i})/2\).

Order the centers cyclically. The forward span \(d_{ij}\)
between consecutive centers satisfies
\[
 \frac{p_i+p_j}{2}-2\delta\le d_{ij}
 \le \frac{p_i+p_j}{2}+4\delta<\frac12.
\]
For the lower bound a span longer than \(1/2\) is
trivial. Otherwise the two arcs' overlap is at least
\(\min(p_i,p_j,[(p_i+p_j)/2-d_{ij}]_+)\) on a lift.
Disjointness of the actual labels limits the overlap
to \(2\delta<3/10\). Summing the three lower bounds
gives the upper bound. In particular centers are
distinct and every span lies in the participating
right and left half-circles. The unused parts of those
half-circles, and the third prototype relative to this
span, are separated from their own adjacent prototype
endpoints by at least \(3/20-2\delta-\eta/2>\ell\).
This follows from the span lower bound on both sides
and applies to both sets of prototypes. Thus the
actual span masses account for the two participating
half-masses up to the summed off-tube errors. With
\(O=\sum_i(O_{A,i}+O_{B,i})\) this gives
\[
 \tau_i-\tau_j=(p_i+p_j-q_i-q_j)/2+e_{ij},
 \qquad |e_{ij}|\le O.
\]
For example, the \(A\)-span differs from
\((p_i+p_j)/2\) only by unused \(A_i,A_j\) half-mass
and intrusion of the third label. These are charged
to the respective \(O_{A,k}\). For \(B\) replace the
half-masses by \(q_i/2+\tau_i,q_j/2-\tau_j\).
Hence
\[
 \sum_i\tau_i^2\ge\frac13\sum_{\rm cyclic}
             (\tau_i-\tau_j)^2\ge\frac{|p-q|^2}{12}-\eta O .
\]
The unused loss \(\ell O/2\) pays for \(\eta O\).
This contradicts failure of (UC1). For consecutive
arcs of the same cyclic order, choose the relative
rotation so that the three center shifts sum to zero.
Their pairwise differences are the displayed differences
with no error, and their squared sum is \(|p-q|^2/12\).
Each shift is within the linear score range and its
cost is its square, proving sharpness.

## Layer cake and a relative fourth-order budget

For the kernel \(e^{a\cos(2\pi x)}\), let \(R_a^{\exp}\)
be the independent-arc rearrangement deficit for the
same two actual partitions, and put
\[
 D=|p-q|,\qquad c_0=10^6\max_i|p_i-q_i|,
 \qquad \beta=\cos(2\pi c_*)=\cos(14\pi/25)<0 .
\]
If \(c_0\le c_*\), integrate (UC1) over
\([c_0,c_*]\) in the layer-cake representation. The
remaining cap deficits are nonnegative by the
single-label prefix comparison above. Thus
\[
 R_a^{\exp}\ge
 \frac{D^2}{12}\big[e^{a\cos(2\pi c_0)}-e^{\beta a}\big].
\]
The result for \(D=0\) follows directly from
rearrangement. For every \(p,q\) in the stated width
floor, including \(c_0>c_*\), one obtains
\[
 \boxed{
 R_a^{\exp}\ \ge\ \frac{D^2}{12}\left[
        e^a(1-2\pi^2\,10^{12}a\max_i|p_i-q_i|^2)
        -e^{\beta a}\right]_+ .}                           \tag{UC4}
\]
For \(c_0\le c_*\) use
\(\cos(2\pi c_0)\ge1-2\pi^2 c_0^2\) and
\(e^{-x}\ge1-x\). For \(c_0>c_*\) the bracket is
nonpositive by \(2\pi^2 c_*^2\ge 1-\beta\) and the
same exponential inequality.

In the radial Gaussian application \(a=2r\sqrt{ts}/(1-r^2)\),
write \(z(t)=p(t)-(1,1,1)/3\).
If \(P(a)\) bounds the positive reflected Taylor factor
of the aligned-arc comparison, combine the exact
negative Taylor factor with (UC4) to get the pointwise
bound on the sum of the three pairing excesses
\[
 \frac{P(a)}4|z(t)+z(s)|^2
 -\left(\frac{e^a}{3}-\frac{e^{\beta a}}{12}\right)D^2
 +\left(\frac{\pi^2}{48}+\frac{\pi^2\,10^{12}}6\right)
                      a e^a D^4 .                         \tag{UC5}
\]
For the Taylor debit, the weighted second moment
\(\int_0^1 2(1-u)u^2\,du=1/6\) gives
\(M_v(a)\ge e^a(1-\pi^2 a v^2/12)\) at each actual
coordinate difference \(v\). In (UC4) drop the
positive-part operation and use
\(\max_i|p_i-q_i|^2\le D^2\).
The small-cap refinement therefore retains the leading
\(e^a\) compatibility debit in a class with a sufficiently
small integrated scaled fourth moment, without freezing
the width differences. Entry of arbitrary Gaussian
maximizers into such a class and dominance of the radial
reflected contribution are separate obligations.

[Earlier cap inverse and endpoint estimates](THREE_CELL_EFFECTIVE_CAP_COMPATIBILITY.md)
· [Sharp cap comparison on compact cap ranges](THREE_CELL_SHARP_CAP_COMPATIBILITY.md)
· [Exact paired-arc width Taylor identity](THREE_CELL_EXACT_ALIGNED_HESSIAN.md)

## A cap reaching within a variable distance of one third

The same argument permits an upper cap closer to the reference
widths. Let \(3/10\le m\le 1/3\), \(0<c_*<m\),
\(0<\tau=m-c_*\le1/8\), and set
\[
                    \kappa=10^{-6}\tau^{3/2}.
\]
For \(p_i,q_i\ge m\), the conclusion of (UC1) holds whenever
\(0<c\le c_*\) and \(\max_i|p_i-q_i|\le\kappa c\).
The estimate (UC4) holds with this \(c_*\), \(c_0=\max_i|p_i-q_i|/\kappa\),
and \(\kappa^{-2}\) in place of \(10^{12}\).
In (UC5) use the same coefficient replacement.

To verify all constants, set
\[
  \gamma=\min(c/8,\tau/2),\qquad \ell=\gamma/8,\qquad
  \delta=\ell/8,\qquad \eta=\kappa c .
\]
Then \(\gamma\ge\tau c\), \(\eta\le10^{-6}\gamma\),
\(C+q\le1-2\tau\), and \(p+q-C\ge2\tau\).
Both ramp margins are at least \(\gamma\), as \(p-q+C\)
and \(q-p+C\) exceed \(c\).
In a putative failure of the three-label conclusion
\(D_0\le \eta^2/4\) for each label, so
\[
 s\le \sqrt{2/\tau}\,\eta < 2\cdot 10^{-6}\gamma .
\]
Here \(c\le M\le 2c\), so \(s\le M/20\).
The bound (UC2) gives \(e_Q<108\cdot10^{-6}\gamma\),
and (UC3) gives \(e_P<434\cdot10^{-6}\gamma\).
After adjusting centers, both errors are at most \(2e_P+e_Q<\delta\).
The same-side distances are at most \(\eta/2+2\ell<c\).
The opposite-side distances are at least \(m-2\ell>c_*\)
and at most \(2/5+2\ell<1/2\).
The slope margin \(\gamma/2\) exceeds \(2\ell\).
The cyclic span proof and the final absorption apply because
\(\eta<\ell/2\). The layer-cake calculation is unchanged.

## A limitation for large scaled width differences

Let \(0<u\le1/60\). Take two disjoint antipodal arcs of widths
\(1/3+u\) for \(A_2,A_3\) and take their complement for \(A_1\).
Shrink each arc by \(u\) at each end to form \(B_2,B_3\), then take
their complement for \(B_1\). All six widths are at least \(3/10\)
and \(D^2=24u^2\). For each label the \(c\)-neighborhood of the
smaller set is contained in the larger when \(0<c\le u\).
Each cap pairing therefore attains \(2c\min(p_i,q_i)\), the
full independently aligned value, so \(R_c=0\) on this interval.
For the remaining caps the bound \(R_c\le1\) gives
\[
          e^{-a}R_a^{\exp}
               \le e^{a(\cos(2\pi u)-1)}
               \le e^{-aD^2/3}.
\]
The two colorings can occupy complementary Gaussian sets of radii
each of mass \(1/2\), giving one ordinary balanced planar partition.
This demonstrates exponential decay of the pointwise angular
reserve for large \(aD^2\) in the class of arbitrary slices.
