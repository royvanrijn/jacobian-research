# Antipodal score rigidity and parity-preserving comparison

Write \(Rf(x)=f(-x)\), \(f^\pm=(f\pm Rf)/2\), and use the indicator
vector \(f=1_A\) of an ordinary partition. Let \(P_{\rm rad}\) be the
orthogonal projection onto functions of \(|x|\). All projections and
OU operators used below commute with \(R\) and \(P_{\rm rad}\).

## A radial even part forces matched centroid pairs

Let \(d\ge2\) and \(0<r<1\). Suppose a balanced \(k\)-partition obeys
the price-adjusted winner equations for \(T_rf\). If the entire vector
\(f^+\) is radial, its nonzero centroid vectors occur in opposite
pairs, and its centroid matrix has rank at most \(\lfloor k/2\rfloor\).
In particular no actual balanced planar three-cell maximizer has a
radial even part.

For almost every radius \(t>0\), the common value of \(f^+(t\theta)\)
on the unit sphere is either \(e_i\) or \((e_i+e_j)/2\). Fix a distinct
label pair \(\{i,j\}\) for which the second case occurs on a set of
radii of positive measure. Put
\[
 b(t)=T_r(f_i^+-f_j^+)(t e_1)-(\beta_i-\beta_j),\qquad
 w(x)=T_r(f_i^--f_j^-)(x).
\]
On each of these radii, opposite points have opposite labels \(i,j\).
The winner inequalities in the two opposite directions imply
\[
 |w(t\theta)|\ge |b(t)|
\]
for almost every \(\theta\). Indeed, when \(t\theta\) has label \(i\),
the two pair differences are \(b(t)+w(t\theta)\ge0\) and
\(b(t)-w(t\theta)\le0\), and interchanging the labels gives the
other sign. By continuity this absolute inequality holds on the
whole sphere at almost every such radius. The odd continuous
function \(w(t\,\cdot)\) has a zero because the sphere is connected.
Thus \(b(t)=0\) on a set of positive measure. The restriction
\(b(t)\) is real analytic, so it vanishes identically.
Balance gives \(\beta_i=\beta_j\) on integrating the radial pair
contrast against Gaussian measure. Injectivity of \(T_r\) now gives
\(f_i^+=f_j^+\) almost everywhere.

Consider the graph with these nonidentical unordered pairs as edges.
If two edges shared a label, the conclusion would give three
identical even components. Each \(f^+\) has support on at most two
labels, so the three components would vanish, contradicting their
positive means. The edges consequently form a matching.
An unmatched label is invariant under \(R\) and has centroid zero.
For an edge \(\{i,j\}\), equality of the two even components means
that \(f_i+f_j\) is invariant under \(R\), so \(m_i+m_j=0\).
The rank assertion follows. Apply the full centroid rank of actual
balanced planar three-cell maxima to obtain the contradiction.

On every compact positive correlation band, the quantity
\[
 \big\|(I-P_{\rm rad})f^+\big\|_2^2
       =\sum_{m\ge2,\ m\ {\rm even}}
          \big\|(I-P_{\rm rad})\Pi_m f\big\|_2^2
\]
is bounded below by a strictly positive constant on all actual
balanced planar three-cell maximizers. Otherwise take a strongly
convergent maximizing subsequence and use the continuity of the
two orthogonal projections. Their limit would be an actual maximizer
with radial even part. Compactness also makes the absolute Hermite
tails uniformly small, by a finite net argument in \(L^2(\gamma_2)^3\).
Thus the same lower bound, halved, holds with a finite degree
cutoff chosen for the band. This gives existence of a finite even
angular exclusion. The estimate below gives explicit full-spectrum margins under a right-contact hypothesis. An explicit finite cutoff is open.

[Stationary pair scores and second variation,
Heilman–Tarter](https://arxiv.org/abs/2011.05583) ·
[Full planar centroid rank](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)

## Sharp first Hermite bound for a radial even part

The radial even hypothesis gives a quantitative exclusion near
three-quarter correlation without using stationarity. Let \(R=|X|\)
for \(X\sim\gamma_2\), and write
\[
 J(p)=\int_{\{R\ge\sqrt{-2\log p}\}}R\,d\gamma_2
     =p\sqrt{-2\log p}+\sqrt{\pi/2}\operatorname{erfc}
                           (\sqrt{-\log p}),\qquad 0<p\le1,
 \quad J(0)=0.
\]
It is increasing and concave, since its derivative on \((0,1)\) is
\(\sqrt{-2\log p}\). For every ordinary balanced planar three-cell
partition with \(f^+\) radial,
\[
                  W_1(A) \le 2\big[J(2/3)/\pi\big]^2
                      = 0.22827799950159\ldots .                 \tag{AP1}
\]
Equality is possible. Use the innermost disk of Gaussian mass \(1/3\)
as one cell and split its complement by opposite half-planes through
the origin.

To prove this, divide the radii into the three pure types \(i\) and
the three binary types \(e=\{i,j\}\). A pure radius gives zero
centroid. On a binary radius each occupied label has angular mass
\(1/2\), and its angular first moment has norm at most \(1/\pi\)
by choosing a semicircle maximizing the projection onto that
moment's direction. Orient the pair vectors \(d_e=e_i-e_j\)
cyclically. The centroid matrix is \(\sum_e d_e x_e^{\mathsf T}\)
with \(|x_e|\le\pi^{-1}\int_{D_e}R\,d\gamma_2\), where \(D_e\)
is the set of radii of that binary type (also denoting its radial
extension). Let \(\tau_e=\gamma_2(D_e)\) and \(m=\sum_e\tau_e\).
Balance gives \(\tau_e+\tau_f\le 2/3\) for any two distinct types,
since they share a label.

Fix a Frobenius-unit test \(Q\) for the centroid matrix and sort
the three coefficients \(c_e=|Q^{\mathsf T}d_e|\) in descending
order. For each of the nested unions of the first one, two, or three
types, a tail of the same mass gives the largest possible integral of
\(R\). Decomposing the support sum into these nested integrals gives
\[
 \left\langle Q,\sum_e d_e x_e^{\mathsf T}\right\rangle
 \le \frac{(c_1-c_2)J(\tau_1)+(c_2-c_3)J(\tau_1+\tau_2)
              +c_3J(m)}{\pi}.
\]
For \(m\le2/3\) the first two cumulative masses are both at most \(m\),
and \((m,0,0)\) attains both maxima. For \(m\ge2/3\) they are at most
\(4/3-m\) and \(2/3\), respectively. Indeed each type has mass at least
\(m-2/3\) because the sum of the other two is at most \(2/3\).
The masses \((4/3-m,m-2/3,m-2/3)\) attain both maxima.

For \(m\le2/3\), the resulting support bound gives
\(W_1(A)\le2[J(m)/\pi]^2\). For \(m\ge2/3\), let
\[
 x=J(4/3-m)/\pi,\qquad
 y=[J(2/3)-J(4/3-m)]/\pi,\qquad
 z=[J(m)-J(2/3)]/\pi,\qquad A_0=J(2/3)/\pi .
\]
Maximizing the preceding bound over \(Q\) gives the maximum of
\(\|\sum d_e v_e^{\mathsf T}\|_{\rm F}\) over vectors with lengths
\(x,y,z\). This follows by aligning each \(v_e\) with the corresponding
\(Q^{\mathsf T}d_e\) in the linear support problem and exchanging the
two maxima. The value is independent of the order of the lengths.
The cyclic pair vectors satisfy \(d_e\cdot d_f=-1\) for \(e\ne f\),
so the squared norm equals \(3(x^2+y^2+z^2)-|\sum v_e|^2\).
Here \(x\ge y+z\) follows from \(2J(1/3)>J(1)\), which can be
checked directly from the displayed formula for \(J\). The minimum
norm of the vector sum is then \(x-y-z\), attained by collinear
opposing vectors. Concavity of \(J\) gives \(y\ge z\) because the
two adjacent integration intervals have the same length.
The upper bound is consequently
\[
 3(x^2+y^2+z^2)-(x-y-z)^2
    =2\{A_0^2-A_0(y-z)+(y-z)^2\}\le2A_0^2,
\]
as \(0\le y-z\le A_0\). This proves (AP1).

### A quantitative even angular reserve

For a general balanced planar three-cell partition put
\[
 \delta_{\rm even}=\|(I-P_{\rm rad})f^+\|_2^2,\qquad
 q_0=\min(4\delta_{\rm even},1).
\]
For each radius take the most frequent of the six possible antipodal
types, using fixed tie-breaks. The total measure \(q\) of points whose
type disagrees with that choice is at most \(4\delta_{\rm even}\).
Indeed distinct type vectors have squared distances at least \(1/2\).
Writing \(p_\ell\) for the frequencies on a single radius, its
conditional vector variance is at least
\((1-\sum p_\ell^2)/4\ge (1-\max p_\ell)/4\).

Round each exceptional antipodal pair to the chosen type at its
radius. Keep its original orientation whenever it already has that
type. A predetermined half-plane suffices to orient every corrected
binary pair. For the resulting ordinary partition the even part is
radial. Its centroid matrix differs from the original by at most
\(\sqrt2 J(q)\) in Frobenius norm. This follows by integrating the
pointwise difference of two label vectors on the changed set and
then filling the largest \(R\)-tail of mass \(q\).

The rounded masses \(\widehat v_i\) need not balance, but
\(\sum_i(\widehat v_i-1/3)_+\le q\). The total excess of the three
incident binary mass bounds is at most
\(2\sum_i(\widehat v_i-1/3)_+\le 2q\), since for each label its
mass is its pure mass plus half the incident binary mass.
For each excessive label in succession, remove enough of its
incident binary radii to meet the cap \(2/3\). The prior removals
only shrink later excesses, so the total removed radial mass is
at most \(2q\). Arbitrarily reassign all now-pure radii to fill the
three nonnegative missing label masses. This is possible by
nonatomicity of radial measure and keeps every pure contribution
to the centroid zero. The Frobenius centroid cost of the trimmed
binary radii is at most \(\sqrt2 J(\min(2q,1))/\pi\), using the
hemisphere bound on those radii. Applying (AP1) and the triangle
inequality thus gives
\[
 \sqrt{W_1(A)}
 \le
 \sqrt2\left[
      J(2/3)/\pi + J(q_0) + J(\min(2q_0,1))/\pi
      \right].                                               \tag{AP2}
\]

At a right contact, the ordinary absolute spectrum gives the first
degree lower bound
\[
 W_1(A)\ge F(r):=2\{S_r(T)-1/3\}/r-S'_r(T).
\]
Subtract the upper slope from twice the value divided by \(r\); higher
degrees have multipliers \((2-n)r^{n-1}\le0\) for \(n\ge2\).
The function \(F\) is decreasing because the only nonconstant
contributions come from degrees \(n\ge3\), with negative multipliers.
Using the exact simplex correlation formula and directed Arb
arithmetic yields the following three strict reserves:
\[
\begin{array}{c|c|c|c}
\text{maximal }r &\text{forbidden }\delta_{\rm even}
&\text{upper bound from (AP2) on }W_1
&\text{lower bound on }F(r)\\ \hline
751/1000 & \le 1/2000 & 0.245017 &0.246622\\
19/25    & \le 1/4000 & 0.236985 &0.239687\\
77/100   & \le 1/20000& 0.230182 &0.231339
\end{array}
\]
These reserve statements apply only to hypothetical right contacts.
The reserve has a direct radial interpretation. If
\(M=1-\int\sum_i p_i(t)^2\,d\nu(t)\) denotes the circular-mass
mixing statistic, then \(\delta_{\rm even}=M-\sum_{m\ {\rm odd}}W_m(A)\).
Hence (AP2) couples \(M\), the full odd Parseval mass, and the first
Hermite head. No angular normalization or interface topology
hypothesis enters this coupling.


[Directed checker](check_three_cell_antipodal_centroid_reserve.py)
