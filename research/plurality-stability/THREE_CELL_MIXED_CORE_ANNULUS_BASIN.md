# A width basin with an unrestricted central disk at correlation \(0.97\)

Let \(p(t)\) denote the circular widths of a balanced planar Gaussian
three-cell partition, with \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\) and
\(b=(1/3,1/3,1/3)\). At \(r=97/100\), the partition is strictly
suboptimal unless it is a simplex if
\[
 \max_i|p_i(t)-b_i|\le1/200\quad
                     \text{for almost every }t\in[1/10000,4].
\]
The entire inner disk \(t<1/10000\) and exterior \(t>4\)
allow arbitrary widths and arbitrary angular assignments.
No connectedness or regularity of the slices is required.
The interval bounds on the widths are hypotheses of the comparison.

[Angular-compatible sparse-core comparison](THREE_CELL_HIGH_RATE_COMPATIBLE_CORE_BASIN.md)
· [Directed checker](check_three_cell_mixed_core_annulus_basin.py)

Write \(I=[0,1/10000)\), \(C=[1/10000,4]\), \(z=p-b\),
\(d=1-r^2\), \(\kappa=r^2/d\), \(W=d^{-1}e^{-\kappa(t+s)}\)
and \(a=2r\sqrt{ts}/d\). Use the sharp paired-arc
comparison (AP1) except on \(C^2\) and on the two mixed
blocks \(I\times C,C\times I\).
The \(C^2\) bound uses the strengthened angular extraction
below. The mixed blocks allow one width vector outside
the cube and use a separate Taylor bound.

## Tangential estimate for the first angular harmonic

Suppose \(p,q\) both belong to the width cube of half-width \(\delta=1/200\).
Write \(\alpha_i=\sin(\pi p_i)/\pi\), \(\alpha'_i=\sin(\pi q_i)/\pi\),
and let \(a_-\le a_+\) and \(c_-\le c_+\) be the respective bounds
on all six arc norms and cosines. Set \(R=a_+/a_-\), \(D=2R(R-1)\), and
\(a_*=\sqrt3/(2\pi)\). With the same directed Gram enclosure as in
the [combined cap and two-mode comparison](THREE_CELL_HIGH_RATE_COMPATIBLE_CORE_BASIN.md#combined-cap-and-two-mode-extraction-at-097),
the (DG34) matrices have spectra on the label plane between
\(3a_*^2/2-4d_A\) and \(3a_*^2/2+4d_A\), where
\(d_A=\max(a_*^2-a_-^2,a_+^2-a_*^2)\).
The ratio of these bounds has square root less than \(4/3\).
Thus the length multipliers of the matching matrices \(X,X^{-1}\)
are positive and the saturated closing triples give the exact
first-harmonic norm-and-closure deficit \(\Gamma\).
This bounds the loss of the actual first harmonic from below.

Let \(u_i,v_i\) be the unit directions of optimal saturated triples,
with lengths \(\alpha_i,\alpha'_i\). A consecutive arrangement of
the arcs in each slice with the same cyclic order is a feasible trial.
Choose its common rotation so the three differences of center
offsets have mean zero. In turns, the difference between adjacent
offsets is \(-(p_k-q_k)/2\) for the complementary label \(k\).
The three squared offsets sum to \(|p-q|^2/12\) by the zero-sum
identity \(\sum_{i<j}(s_i-s_j)^2=3\sum_i s_i^2\).
Consequently \(1-\cos x\le x^2/2\) gives
\[
 \Gamma=\tfrac12\sum_i\alpha_i\alpha'_i|u_i-v_i|^2
       \le \frac{\pi^2 a_+^2}{6}|p-q|^2,
 \quad
 |u_i-v_i|\le \pi R|p-q|/\sqrt3 .
\]
In the cube, the difference vector has norm at most
\(2\sqrt2\,\delta\), by the vertices of the centered width hexagon.
Write \(d_\mathrm{dir}=\pi R\sqrt{8/3}\,\delta<1\).
Each \(u_i-v_i\) is perpendicular to \(u_i+v_i\). Put \(P_i\)
for the orthogonal projection onto that perpendicular line,
using the same definition for \(u_i=v_i\), and let \(Q_i\)
project onto \(u_i^\perp\). The angle between the lines is
half the angle between \(u_i,v_i\), so
\(\|P_i-Q_i\|\le |u_i-v_i|/2\).

The unit Gram of the \(u_i\) is within \(D\) in operator norm
of the equilateral unit Gram by the cosine rule, as in the
combined comparison. In particular \(\|\sum_i Q_i\|\le3/2+D\).
For a unit direction \(e\), project the closing difference onto
\(e\) and apply Cauchy–Schwarz in the three tangent lines:
\[
 \begin{split}
 \big|\big\langle e,\sum_i(\alpha_i-\alpha'_i)u_i\big\rangle\big|^2
 &=\big|\sum_i \alpha'_i\langle P_i e,v_i-u_i\rangle\big|^2\\
 &\le 2\Gamma\sum_i(\alpha'_i/\alpha_i)|P_i e|^2
 \le 2\Gamma R(3/2+D+3d_\mathrm{dir}/2).
 \end{split}
\]
The lower bound on the same closing difference is
\[
 \left(\tfrac12\sqrt{3/2-D}
        -\max(c_+-1/2,1/2-c_-)\sqrt{3/2+D}\right)|p-q|.
\]
It follows from the mean-value theorem on the arc norms
and the centered-vector lower bound for the unit Gram.
Directed comparison proves \(\Gamma\ge .107\,|p-q|^2\).
The earlier scalar Cauchy bound replaces the tangential frame
by its trace and loses the nearly equilateral frame gain.

The [two-mode tradeoff (GAC20)–(GAC21)](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac8-optimized-monotone-angular-remainder)
has \(K(p,q)\le(c_+/c_-)(1-c_-^2)<.808\).
Extract its supporting polynomial at \(\beta=.202\), so
\(4\beta=.808\). The first mode after paying the possible
second-mode excess supplies the angular penalty
\(.107 a e^{-.202a}|p-q|^2\).
Use the same sharp cap interval \([.015,.054]\) and its
rounded cosines \(c_1,c_2\) as in (CB2), applied to the
nondecreasing remainder of the angular polynomial extraction.
After debiting the extracted polynomial difference across that interval,
add
\[
 Q(a)=\tfrac16(e^{a c_1}-e^{a c_2})
            +A a e^{-\beta a}+B a^2e^{-\beta a},
 \quad
 A=.214-(c_1-c_2)/6,\quad
 B=-(\beta(c_1-c_2)+(c_1^2-c_2^2)/2)/6
\]
to both width-Taylor factors \(k_T,d_T\).
This gives a compatible comparison on pairs of radii in \(C\).
All odd diagonal coefficients are positive. At even \(n\), the
adverse harmonic term is at most \(A n\beta^{n-1}+|B|n(n-1)\beta^{n-2}\).
Relative to \(c^n\) the bound decreases after \(n=2\), because \(3\beta<c\).
The replay bounds the \(n=2\) expression below
\((c^2-(\max_j b_j)^2)/2\), so every diagonal coefficient is positive.
All retained pairing corrections on \(C^2\) are also positive.
The omitted pairing corrections have magnitude less than three,
since \(A<.22,\ |B|<1/80\),
\(\sup_n n\beta^{n-1}=1\), \(\sup_{n\ge2}n(n-1)\beta^{n-2}=2\),
and the AP overlap factor is at most \(4/3\).

## A Taylor bound with one arbitrary slice

Suppose \(p\) is arbitrary and \(q\) belongs to the cube of half-width
\(\delta=1/200\); put \(z=p-b,z'=q-b\).
The exact centered-arc primitive (EA1)–(EA3) expresses the gain as
the positive Taylor remainder in \(z+z'\) and the negative
Taylor remainder in \(z-z'\), each with coefficient \(1/4\)
when the Taylor factor is averaged against \(2(1-u)du\).
Their linear terms cancel by the centered label sum.

Each coordinate of \(z-z'\) has absolute value at most
\(v_-=2/3+\delta\). Consequently the normalized Taylor
factor on the negative remainder is at least \(e^{a c_M}\),
where
\[
 c_M=\frac{2(1-\cos(\pi v_-))}{\pi^2 v_-^2}
\]
by monotonicity of the cosine and Jensen's inequality for the exponential.
Each positive coordinate of \(z+z'\) contributes a factor at most
\(e^{a c_+}\), where \(c_+=\cos(\pi(4/3+\delta))\).
Each negative coordinate has magnitude at most \(v_+=1/3+\delta\).
An upper bound for its Taylor factor is
\[
 R_-(a)=\sum_{j=1}^{32}\omega_j
        \exp\big(a\cos(\pi(2/3-v_+j/32))\big),
 \qquad
 \omega_j=(1-(j-1)/32)^2-(1-j/32)^2 .
\]
This follows from monotonicity on each Taylor panel.
The squared mass of the negative coordinates of a centered
three-vector is at most two thirds of its squared norm:
when there are two negative coordinates the share is at most
one half, and when there is one, its opposite sum is split
over two nonnegative coordinates. The checker verifies
\(\sum_j\omega_j\cos(\pi(2/3-v_+j/32))>c_+\), so \(R_-(a)\)
dominates \(e^{ac_+}\) by Jensen. Hence the positive
Taylor remainder uses the upper factor
\(P_M(a)=2R_-(a)/3+e^{ac_+}/3\).
The mixed pairing and diagonal factors are
\[
 k_M(a)=(e^{ac_M}+P_M(a))/2,\qquad
 d_M(a)=(e^{ac_M}-P_M(a))/2 .
\]
The checker verifies \(c_M\) exceeds the absolute value of all
cosines in \(P_M\), so every nonconstant polar coefficient
of \(d_M\) is positive. Circular rearrangement gives this
bound for all actual angular assignments; the proof uses the
first two angular modes only on \(C^2\).

## Mixed-block norm comparison

Use the symmetric radial pairing and diagonal
\[
 \begin{split}
 K &= W\big[k_{\rm AP}+1_{C\times C}(k_T-k_{\rm AP})
                +(1_{I\times C}+1_{C\times I})(k_M-k_{\rm AP})\big],\\
 D(t)&=\int W\big[d_{\rm AP}+1_{C\times C}(d_T-d_{\rm AP})
                +(1_{I\times C}+1_{C\times I})(d_M-d_{\rm AP})\big]\,d\nu(s).
 \end{split}
\]
The partition excess relative to the simplex is at most
\(\langle z,Kz\rangle-\int D|z|^2\,d\nu\).
Use the first \(210\) polar coefficients of the three positive
diagonal factors, integrating separately on \(I,C,C^c\setminus I\).
The step lower row uses incomplete Gaussian moments and the
width-Taylor secant estimate of (CB2).
For the pairing, retain the signed AP head through Gaussian
degree \(306\) and angular frequency \(111\).
On \(C^2\) use the positive correction through polar degree \(210\).
On the mixed blocks use the correction through degree \(12\).
A mixed term is exactly the product of its \(I\) and \(C\)
moments, with a sign from its polar coefficient. The \(C\)
feature can be shared with the positive \(C^2\) head, so
the mixed signed block requires just \(12\) additional \(I\) features.
It need not be positive. The reciprocal-row Gram matrix
projects ordinary balance before checking the full finite signed
metric.

The omitted AP term is below \(0.002068586\).
On the core and mixed blocks bound the omitted coefficients
by three. The relative correction tails are below \(6.445\cdot10^{-8}\)
and \(4.681\cdot10^{-12}\), respectively, by the Poisson estimate
from (CB2); the maximum mixed argument is only
\((2r/d)\sqrt{4/10000}\).
Directed positive pivots on the \(528\)-dimensional Gram matrix
and the spectral test exceed \(3.6016\cdot10^{-228}\) and
\(3.5815\cdot10^{-228}\), respectively. Including the tails,
the relative coefficient is below \(1993/2000=.9965\).
Hence all nonzero balanced width differences have strictly
negative gain. At constant widths the equal-width equality
argument gives the regular simplex, up to orthogonal transformations,
relabelling and null sets. The strict relative margin also persists
on an open rate neighborhood by the same uniform kernel continuity
argument as for (CB1).

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_mixed_core_annulus_basin.py
