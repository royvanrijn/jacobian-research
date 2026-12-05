# Angular compatibility and a radial-width neighborhood of the simplex

Fix a compact interval \(I\subset(1/3,1)\). There is \(\varepsilon_I>0\)
such that every ordinary balanced planar three-cell partition \(A\)
with radial widths
\[
  \sum_i\int |p_i(t)-1/3|^2\,d\nu(t)<\varepsilon_I,\qquad
  t=|x|^2/2,\quad d\nu(t)=e^{-t}dt,
\]
satisfies \(S_r(A)\le S_r(T)\) for every \(r\in I\). Equality holds
only for the regular simplex, up to rotation, relabeling and null
sets. The assumption concerns the three width functions. Individual
slices may be fragmented, and the width deviations may be large on
a radial set of small measure. In this neighborhood there is also a
positive uniform lower bound on the deficit divided by
\(\int w(t)|p(t)-p_*|^2\,d\nu(t)\), for \(w(t)=\sqrt t/(1+t)\).
The radius \(\varepsilon_I\) is qualitative.

The angular ingredient is an exact quadratic penalty for two
genuine circle partitions whose width vectors are close to each other. It keeps the
penalty that is lost when the arcs for distinct labels are centered
independently. This argument gives radial-width growth directly from
circular compatibility and a one-dimensional quadratic form. A qualitative
radial-width neighborhood can also be obtained from compactness and
[the measurable interface comparison (DL1)](GAUSSIAN_SIMPLEX_DIMENSION_FREE_LOCAL_GROWTH.md).
The independently centered relaxation has an
[infinitesimal obstruction above \(0.9622\)](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md).

## A sharp penalty for a circular cap

Use turns on \(\mathbb T=\mathbb R/\mathbb Z\) with its probability
measure. For \(0<c<1/2\), let \(k_c(x)=1_{\{|x|_{\mathbb T}\le c\}}\),
and let \(I_p\) be the centered interval of length \(p\). For two
ordinary circle partitions \(A=(A_i)\) and \(B=(B_i)\) with widths
\(p,q\), set
\[
 R_c(A,B)=
 \sum_i \bigl(\langle1_{I_{p_i}},k_c*1_{I_{q_i}}\rangle
                       -\langle1_{A_i},k_c*1_{B_i}\rangle\bigr).
\]
Fix \(0<c_-<c_+<m\le1/3\). There is \(\eta>0\), depending only
on these parameters, such that if every width is at least \(m\)
and \(\max_i |p_i-q_i|\le\eta\), then
\[
                  R_c(A,B)\ge\frac1{12}|p-q|^2
                  \qquad(c_-\le c\le c_+).                   \tag{AC1}
\]
The bound is attained by consecutive intervals with matching cyclic
order and a suitable relative rotation. The coefficient is independent
of the cap endpoints.

Choose \(\ell=\min(c_-,m-c_+,m)/100\) and initially require
\(\eta\le\ell/10\). Each summand defining \(R_c\) is nonnegative by
circular Riesz–Sobolev. If \(R_c\ge |p-q|^2/12\) there is nothing to
prove. In the complementary case
\(R_c<\eta^2/4\), by the component bounds.
Apply Christ–Iliopoulou's Proposition 11.1 to
\((A_i,-B_i,[-c,c])\). The three lengths are uniformly bounded away
from zero, all triangle inequalities have a strict uniform margin,
and their sum is bounded away from two. In particular
\(p_i+q_i\ge2m>2c_+\) and \(|p_i-q_i|<2c_-\). Thus the proposition gives
a common center for arcs of lengths \(p_i,q_i\) within \(C\eta\)
in symmetric-difference measure of \(A_i,B_i\). The constant can be
chosen independently of \(c,p,q\) in these ranges.
[Christ–Iliopoulou, Proposition 11.1](https://preprint.press.jhu.edu/ajm/sites/default/files/AJM-christ-iliop.pdf#page=38)

Adjust each common center to \(x_i\) so that the right half-circle
from \(x_i\) contains exactly \(p_i/2\) of \(A_i\). In fact if the
first symmetric-difference error of \(A_i\) is \(e_i\), the centered
prototype's right-half mass displaced by \(v\in[-e_i,e_i]\)
is \(p_i/2-v\). The actual right-half mass differs by at most \(e_i\)
and is continuous in the center, so an adjustment of size at most
\(e_i\) suffices. Shifting the prototypes accordingly preserves
closeness to both slices. Reduce \(\eta\) so that each new arc
error is at most \(\delta=\ell/8\).

For label \(i\), denote the arcs centered at \(x_i\) by \(P_i,Q_i\).
Let \(f_i=1_{A_i}-1_{P_i}\), \(g_i=1_{B_i}-1_{Q_i}\). The integrals
of \(f_i\) over both half-circles are zero. The right-half integral
of \(g_i\) is \(\tau_i\) and the left-half integral is \(-\tau_i\),
with \(|\tau_i|\le\delta\). Let \(O_{A,i}\), \(O_{B,i}\) be the
integrals of \(|f_i|\), \(|g_i|\) outside the two radius-\(\ell\)
tubes of the corresponding prototype endpoints. In both sets of
tubes, the cap kernel equals one when the two arguments are on the
same side of \(x_i\), and equals zero on opposite sides. The cross
term for this half-circle block kernel vanishes by the gauge
\(\int_{\mathrm{right}} f_i=0\). Its difference from the actual
cross term therefore has absolute value at most
\(\delta(O_{A,i}+O_{B,i})\).

The score \(k_c*1_{Q_i}\) decreases with distance from \(x_i\) and
has slope \(-1\) close to the right endpoint of \(P_i\). On the left
it has slope \(1\). These identities hold at distance at most
\(2\ell\) from the respective endpoints by the separation assumptions
on \(c_-,c_+\) and the widths. They follow by computing the overlap
of the interval \(Q_i\) with a translate of the cap. The same
facts hold with \(P_i,Q_i\) interchanged. The one-body loss
\(-\langle f_i,k_c*1_{Q_i}\rangle\) is at least \(\ell O_{A,i}\)
by subtracting the common endpoint score and using monotonicity.
For \(B_i\) first translate \(Q_i\) by \(\tau_i\). The resulting
interval matches the right and left half-masses of \(B_i\).
Relative to \(Q_i\) this shift costs exactly \(\tau_i^2\) against
\(k_c*1_{P_i}\), by the two linear score formulas. Within each
half, the remaining loss is at least
\((\ell-|\tau_i|)O_{B,i}\). Indeed the translated interval agrees
with the original one outside its old endpoint tubes, and there
the absolute score difference from the shifted endpoint is at least
\(\ell-|\tau_i|\). Thus the label's contribution to \(R_c\) is at
least \(\tau_i^2+\ell(O_{A,i}+O_{B,i})/2\), after charging the
cross term.

Order the \(x_i\) cyclically and let \(d_{ij}\) be the length of a span
between cyclic neighbors \(i,j\). The prototype \(P_i,P_j\) overlap
by at most \(2\delta\) since the actual labels are disjoint.
The overlap along the shorter arc between centers gives
\(d_{ij}\ge(p_i+p_j)/2-2\delta\). Since the three spans sum to one,
each is also at most \((p_i+p_j)/2+4\delta<1/2\). In the span from
\(x_i\) to \(x_j\), the right half-mass of \(A_i\) and the left
half-mass of \(A_j\) account for its whole length up to the exterior
errors just defined. The third prototype is separated from that
span. The portions of either participating half-circle beyond the
span are separated from its own prototype. These separations exceed
\(\ell\) for both partitions. For instance the span extends at least
\(m/2-2\delta\) beyond the right edge of \(P_i\) and at least
\(m/2-2\delta-\eta/2\) beyond the corresponding edge of \(Q_i\).
For the third prototype, apply the same bound to the neighboring
span on each side. Since the actual cells cover the circle and are
disjoint, it follows that
\[
 \left|d_{ij}-\frac{p_i+p_j}{2}\right|\le \sum_k O_{A,k},
 \qquad
 \left|d_{ij}-\frac{q_i+q_j}{2}-\tau_i+\tau_j\right|
                                          \le \sum_k O_{B,k}.
\]
Writing \(O=\sum_i(O_{A,i}+O_{B,i})\), we have
\(\tau_i-\tau_j=(p_i+p_j-q_i-q_j)/2+e_{ij}\) with
\(|e_{ij}|\le O\). Therefore
\[
 \sum_i\tau_i^2\ \ge\ \frac13\sum_{\rm cyclic}(\tau_i-\tau_j)^2
 \ \ge\ \frac{|p-q|^2}{12}-\frac{O}{3}\sum_i|p_i-q_i|.
\]
The last error is at most \(\eta O\) and is absorbed by the
exterior contribution \(\ell O/2\). This proves (AC1).
For consecutive intervals of the same cyclic order, the differences
between adjacent center shifts are \((p_i+p_j-q_i-q_j)/2\).
Choose the relative rotation so that the center shifts sum to zero.
Their squared sum is \(|p-q|^2/12\), and the losses against the
cap are exactly these squares by the same linear score calculation.

## Full angular kernel and an infinitesimal comparison

Express \(e^{a\cos(2\pi x)}\) as its minimum plus the layer cake of
centered cap indicators. On every pair of slices satisfying the width constraints of (AC1), the sum of the aligned arc pairings minus the
actual pairing is at least
\[
 \frac1{12}\bigl(e^{a\cos(2\pi c_-)}
                -e^{a\cos(2\pi c_+)}\bigr)|p-q|^2 .          \tag{AC2}
\]
Indeed the other cap deficits are all nonnegative, and the interval
\([c_-,c_+]\) in the layer cake has the displayed weight.
This is a full-kernel bound on arbitrary slices.

For comparison, if both slices already consist of three consecutive
intervals, the explicit assumption
\(\max_i(|p_i-1/3|,|q_i-1/3|)\le\eta<1/12\) suffices for the
full-kernel angular loss bound
\[
 \frac1{12}\bigl(e^{a\cos(4\pi\eta)}
                -e^{a\cos(2\pi/3-4\pi\eta)}\bigr)|p-q|^2 .
 \tag{AC3}
\]
In radian units, put \(\alpha=2\pi\eta\) and let \(\phi_i\)
be the relative center shifts reduced to \([-\pi,\pi]\).
For one label the displaced arc pairing is even and decreasing in the
circular shift distance. Its second derivative is
\[
 \frac{k(\phi+\pi(p_i+q_i))+k(\phi-\pi(p_i+q_i))
       -k(\phi+\pi(p_i-q_i))-k(\phi-\pi(p_i-q_i))}{4\pi^2},
 \qquad k(\theta)=e^{a\cos\theta}.
\]
On \(|\phi|\le\alpha\), the two first terms have circular distances
at least \(2\pi/3-4\pi\eta\), and the other terms have distances
at most \(4\pi\eta\). Integrate twice, and use monotonicity outside
this range, to lower bound the loss by the exponential difference
in (AC3) times \(\min(\phi_i^2,\alpha^2)/(4\pi^2)\).
If any shift has magnitude at least \(\alpha\), its truncated square
alone exceeds \(\pi^2|p-q|^2/3\). Otherwise the cyclic orders must
match. In the opposite order, the relative change in the difference
of a pair of centers has circular distance at least
\(2\pi/3-2\pi\eta>2\alpha\). For matching orders the three successive
shift differences have squares summing to
\(\pi^2|p-q|^2\) by the interval length constraints. Thus the three
truncated squares have sum at least \(\pi^2|p-q|^2/3\) in both cases,
giving (AC3).

## An effective width box for bounded angular parameters

If additionally each width belongs to \([1/4,5/12]\),
then for \(0\le a\le M\), (AC2) holds with
\[
           \eta=\frac{\ell}{1000}e^{-M},
 \qquad \ell=\frac1{100}\min(c_-,m-c_+,m).
 \tag{AC4}
\]
To see this, use the same local cap calculation with the common
arc centers supplied directly by the first cosine harmonic. For
\(a>0\), \(e^{a\cos\theta}-a e^{-a}\cos\theta\) is nondecreasing
in \(\cos\theta\). Thus the full loss is at least \(a e^{-a}\)
times the first cosine loss. If the full loss is less than the
right side of (AC2), each label's first cosine loss is at most
\(\gamma=2 e^{2M}\eta^2\), by the mean value theorem and
\(|p-q|^2\le8\eta^2\).

Let \(U,V\) be the two first complex moments of a label and let
\(b_p=\sin(\pi p_i)/\pi\), \(b_q=\sin(\pi q_i)/\pi\).
The cosine loss is \(b_pb_q-\operatorname{Re}(U\overline V)\).
It is at least \(b_q(b_p-|U|)\) and \(b_p(b_q-|V|)\).
Here \(p_i,q_i\in[1/4,5/12]\), so \(b_p,b_q\ge1/5\)
and each single-moment deficit is at most \(5\gamma\).
Aligning a centered interval with the moment direction, the
bathtub comparison gives deficit at least \(3m^2/2\) if its
symmetric-difference mass is \(2m\) with \(m\le1/16\).
Indeed the nearest removal and addition each split their mass
over both endpoints, where the absolute derivative of the
cosine is at least three within \(1/32\) turns.
For larger \(m\) the deficit is at least the same lower bound
at \(1/16\), by the monotonicity of these bathtub costs.
Since \(5\gamma<3(1/16)^2/2\), each label differs from its fitted
arc by at most \(4\sqrt\gamma\).

Both moment moduli are at least \(1/10\). The cosine loss also
bounds \(|U||V|(1-\cos\phi)\), where \(\phi\in[-\pi,\pi]\)
is the relative moment angle. Using \(1-\cos\phi\ge2\phi^2/\pi^2\)
shows that the circular center distance in turns is at most
\(4\sqrt\gamma\). Use the first arc's center for both arcs and
then apply the right-half mass gauge. The two errors are then
at most \(20\sqrt\gamma\le\ell/8\). The local cap proof applies
simultaneously for all \(c\in[c_-,c_+]\), so the layer cake gives
the asserted bound. At \(a=0\) both losses vanish.

## Uniform radial-width neighborhood for actual partitions

Let \(p_*= (1,1,1)/3\) and \(z(t)=p(t)-p_*\). Use
\(w(t)=\sqrt t/(1+t)\) and \(H=L^2(w\,d\nu;\mathbb R^3)\).
For a balanced radial profile, let \(e_i\) be the difference of the
centered arc indicators of widths \(p_i(t)\) and \(1/3\).
Its independently aligned gain is
\[
 X_r(p)=P_r(z)-\int L_r(t,p(t))\,d\nu(t),\qquad
 P_r(z)=\sum_i\langle e_i,T_re_i\rangle .
\]
Here \(L_r\) is minus twice the pair gain when the other radius has
widths \(p_*\), integrated over that radius. In (AP1) set \(q=p_*\).
Then \(L_r(t,p)\ge \mathscr W_r(t)|z|^2\), with the exact positive
row \(\mathscr W_r\) in (AP4). Its first positive polar coefficient
at zero and its monotonicity give
\(L_r(t,p)\ge c_I w(t)|z|^2\) on every compact \(I\subset(0,1)\),
for some \(c_I>0\), uniformly over all widths. On compact annuli its
quadratic coefficient at \(p_*\) is the aligned diagonal
\(D_r^{\rm arc}(t)=\tfrac12\int W(e^a-e^{-a/2})\,d\nu\).
[Sharp positive row (AP4)](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Aligned quadratic coefficient (EA1)](THREE_CELL_EXACT_ALIGNED_HESSIAN.md)

Let \(g_I>0\) be the smaller of \(c_I\) and the uniform quadratic
reserve in units of \(\|h\|_H^2\) from (LO4). If no adequately small
radial-width neighborhood has deficit at least \(g_I\|z\|_H^2/2\),
there are \(r_j\in I\) and partitions with
\(0<\epsilon_j=\|z_j\|_H\to0\) and gain greater than
\(-g_I\epsilon_j^2/2\). Pass to \(r_j\to r\in I\) and
\(h_j=z_j/\epsilon_j\rightharpoonup h\) in \(H\).
Ordinary balance passes to the limit because \(1/w\) is integrable.
The normalized feature energies converge to the quadratic pairing
\(\sum_i\langle h_i,K_r^{\rm arc}h_i\rangle_\nu\) from (EA1).
To justify convergence, the arc Fourier coefficient of frequency
\(m>0\) is \(\sin(m\pi p_i)/(m\pi)\), so its divided difference is
bounded by one and tends to its derivative in measure. For each fixed
polar feature, weighted Cauchy–Schwarz gives convergence against its
radial density after dividing by \(\epsilon_j\). The tails are
uniformly summable after normalization. The polar degree-\(n\)
weight times the squared dual norm of its radial density is
\[
 \frac1{1-r^2}\frac{(2r/(1-r^2))^n}{n!}
 \left(\frac{\Gamma(n+1/2)}{B^{n+1/2}}
             +\frac{\Gamma(n+3/2)}{B^{n+3/2}}\right),
 \qquad B=\frac{1+r^2}{1-r^2}.
\]
It is bounded by a fixed polynomial in \(n\) times
\((2r/(1+r^2))^n\) on \(I\). The angular coefficients at each
polar degree sum to one. This proves the asserted convergence
of the energies.
[Polar expansion and densities](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)

For the one-body loss, subtract \(c_I w|z|^2\) before taking
a lower limit. On each compact annulus the remaining normalized
quadratic weights tend uniformly to
\(D_r^{\rm arc}-c_I w\) on good radii where \(z_j\) is small,
up to an error tending to zero as the small-width threshold
goes to zero. At each fixed positive threshold the bad set has
measure tending to zero, and its restriction of \(h_j\) converges
weakly to zero. Weak lower semicontinuity and exhaustion of the
annuli therefore give
\[
 \liminf_j\epsilon_j^{-2}\int L_{r_j}(t,p_j)\,d\nu
 \ge \int D_r^{\rm arc}|h|^2\,d\nu +c_I(1-\|h\|_H^2).       \tag{AC5}
\]
For the angular loss use (AC2) on pairs of good radii for each
fixed cap interval. On compact pairs of annuli the normalized
difference \((h_j(t)-h_j(s))\) restricted to good pairs converges
weakly to \(h(t)-h(s)\). The kernel factor is bounded there.
Exhaust the annuli and then take nested cap intervals increasing
to \((0,1/3)\). The lower angular limit is at least
\[
 L_r(h)=\frac1{12}\iint W(e^a-e^{-a/2})|h(t)-h(s)|^2\,d\nu(t)d\nu(s).
\]
All loss terms used for these exhaustions are nonnegative.

If the diagonal integral in (AC5) is infinite, the positive feature
term stays finite and the assumed gain is impossible. Otherwise the
combined quadratic bound is exactly the compatible form (LO3).
Its explicit gap (LO4) dominates a positive multiple of
\(\|h\|_H^2\) on \(I\), since for \(f(x)=x h(x^2)\),
\(\|h\|_H^2=2\int |f(x)|^2(1+x^2)^{-1}e^{-x^2}\,dx\).
Together with \(c_I(1-\|h\|_H^2)\), this bounds the upper limit
of the normalized actual gain above by a negative constant depending
only on \(I\), specifically \(-g_I\). This contradicts the choice of
signed gains and proves the claimed relative deficit. Since \(w\le1/2\), the ordinary
\(L^2(\nu)\) neighborhood in the statement follows.
[Compatible ground-state gap (LO3)–(LO4)](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md)

If the widths are identically \(1/3\), equality in the full pairing
requires each label to be an arc with a center independent of the
radius. This follows by extracting a positive first cosine kernel
and using its equality conditions together with circular
rearrangement for the remainder. The three arcs form a regular
tripod. Dimension reduction transfers the radial-width condition to
planar representatives of maximizers in higher dimensions. In
particular, on any compact band above \(1/3\), a nonsimplex maximizer
must stay a positive distance from the constant width profile,
even if it is allowed arbitrary angular fragmentation.
[Equal-width equality and dimension reduction](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
