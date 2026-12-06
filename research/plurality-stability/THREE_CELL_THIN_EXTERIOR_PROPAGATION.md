# Thin binary exterior forces a compact defect at a controlled radius

Let \(9/10\le r<1\), \(e=\sqrt{2(1-r)}\), and
\(\sigma=\sqrt{1-r^2}\). Let \(A\) be an actual balanced planar
Gaussian noise-stability maximizer and \(T\) a centered labeled
regular simplex. Use the outward tangent \(s_j\) and normal
\(t_j\) of each ray of \(T\). Suppose
\[
 0<w\le 4\sigma/5,\qquad \ell>w.
\]
Assume that exterior to \(B_\ell\), every transfer from \(T\) to
\(A\) belongs to one of the strips
\(\{s_j>0,\ |t_j|\le w\}\) and uses the two incident labels of
that ray. The core can have arbitrary topology. The exterior
strips are allowed to meet it, and there is no intervening
annulus of assumed agreement.

Put
\[
                   s_0=(\ell+3\sigma)/r,\qquad
                   R_*=\sqrt{s_0^2+w^2}.
\]
Then every defect is contained in the physical ball \(B_{R_*}\).
In particular, under the additional scalar guard
\[
                        R_*\le10^{-4}e^{1/3},               \tag{XT1}
\]
one has \(A=T\) up to null sets. For example, all the guards
hold with
\[
       0<e\le10^{-9},\qquad \ell=5\cdot10^{-5}e^{1/3},
                       \qquad 0<w\le4\sigma/5 .
\]
This test does not require the centroid rotation gauge or
separate cut balance. Its hypothesis is the stated thin binary
exterior about one centered reference simplex.

## Stationary winner geometry in a full half-plane

Fix one ray and write \(s,t\) in its tangent and normal
coordinates, with the upper and lower incident labels chosen
so that \(T\) has upper label at \(t>0\). The reference spectator
has no points in \(s>0\). Every other ray tube has projection
on this tangent at most \(w\): the tangents make angle
\(120^\circ\), and the normal contribution to the projection
is at most \(w\). Every point in \(s>\ell\) is outside the core.
Therefore this entire half-plane is binary for \(A\), with the
reference upper and lower labels for \(t>w\) and \(t<-w\),
respectively. This remains true for arbitrarily large normal
coordinates.

Write \(b=1_{\rm upper}-1_{\rm lower}\), \(V=T_r b\), and
let \(\beta\) be the constant difference of the two stationary
volume prices in the convention that \(V\ge\beta\) on the
upper-label set and \(V\le\beta\) on the lower-label set.
The stationary winner equation holds almost everywhere for
the actual maximizer. In particular these inequalities hold
on the two pure open regions in the full half-plane above,
and hence everywhere in them by continuity of \(V\).

There is a uniform vertical derivative bound for
\(s\ge s_0\) and \(|t|\le w\). Put \(Y_s=rs+\sigma Z_s\) and
\(Y_t=rt+\sigma Z_t\) with independent standard normals.
Gaussian differentiation gives
\[
                \partial_t V(s,t)=\frac r\sigma
                      \mathbb E[Z_t b(Y_s,Y_t)].
\]
If \(Y_s>\ell\) and \(|Y_t|>w\), the sign of \(b(Y_s,Y_t)\)
is the sign of \(Z_t\), since \(|rt|\le w\).
On all other outcomes use \(|b|\le1\).
Let \(x=(w+rt)/\sigma\), \(y=(w-rt)/\sigma\), and
\(p=\Pr(Y_s\le\ell)\le\Phi(-3)\).
The normal event \(|Y_t|\le w\) corresponds to
\(-x\le Z_t\le y\), where \(x,y\ge0\), \(x+y=2w/\sigma\).
Independence and the signed Gaussian first moment therefore give
\[
 \begin{split}
 \mathbb E[Z_t b(Y_s,Y_t)]
 &\ge \mathbb E|Z_t|-
           2\mathbb E[|Z_t|1_{\{-x\le Z_t\le y\}}]
           -2p\,\mathbb E|Z_t|\\
 &=2\big[\phi(x)+\phi(y)-\phi(0)-2p\phi(0)\big]\\
 &\ge 2\phi(0)\big[2\exp(-16/25)-1-2\Phi(-3)\big]
   >1/40.                                                   \tag{XT2}
 \end{split}
\]
For the last lower bound use
\(\phi(x)+\phi(y)\ge2\phi(0)\exp[-(x^2+y^2)/4]\),
\(x^2+y^2\le(x+y)^2\), and \(w/\sigma\le4/5\).
For instance \(\exp(16/25)<19/10\) and
\(\Phi(-3)<1/500\) suffice for the strict rational margin.

The endpoint inequalities \(V(s,-w)\le\beta\le V(s,w)\)
follow from the pure regions. Equation (XT2) gives a unique
solution \(t=h(s)\) of \(V(s,t)=\beta\) within this interval
for each \(s>s_0\). The derivative and the implicit function
theorem give an analytic \(h\) on the connected interval
\((s_0,\infty)\), also when one endpoint happens to be the
tie. The actual winner labels put the upper label above \(h\)
and the lower label below \(h\), up to a null set. Indeed
there is no spectator on this full half-plane, and the strict
pair comparison holds on both sides within the thin strip.
Outside it the asserted labels are already fixed. Therefore
the graph is a **full-half-plane bounded isolated end** with
the same two labels throughout. Its bound \(|h|\le w\)
implies the uniform sublinear condition of the end theorem.

## Propagate exact straightness inward

The shifted-contour straightening theorem for bounded isolated
ends applies to \(h\) and gives an eventual constant \(b_0\).
The analytic function \(s\mapsto V(s,b_0)\) is equal to
\(\beta\) on an open tail, so it equals \(\beta\) on the
entire real line. Analyticity follows from Gaussian convolution
of a bounded function, including after restriction to this
affine line.

At \(s\to-\infty\), the conditional center
\(r(s\tau+b_0 n)\) points toward the bisector of the spectator
sector of \(T\). Its distance to the nonspectator reference
sectors, the fixed compact core, and any of the three allowed
constant-width exterior strips tends to infinity. In fact the
bisector makes angle at least \(\pi/3\) with each outgoing
strip direction. The conditional probability of either
incident label tends to zero by the Gaussian tail. Hence
the analytic equality on the line forces \(\beta=0\).
At \(s\to+\infty\), the conditional measure sees the eventual
binary half-plane with threshold \(b_0\), up to an error that
tends to zero. This gives
\[
                 \beta=2\Phi((r-1)b_0/\sigma)-1 .
\]
Thus \(b_0=0\). Since \(V(s,0)=\beta\) for the full line
and the solution in \([-w,w]\) is unique on \(s>s_0\),
one has \(h(s)=0\) there. This uses actual constant prices
and analyticity. Small approximate stationarity alone would
not give exact straightness.

Apply the same argument to each of the three ray directions.
The original core and all remaining strip defects now lie in
\(B_{R_*}\). Under (XT1), the compact comparison (WG5)
strictly increases stability unless that defect is null.
There is no intermediate partition whose balance must be
repaired in this last step. The example of guarded scales
follows from \(\ell/e\ge50\), \(w/e\le4/5\), and
\(s_0/\ell\le(1+3/50)/(9/10)<1.18\); these give
\(R_*/\ell<1.2\).

The theorem bypasses an annular-gluing loss once exact
thin binary confinement holds. For arbitrary actual
maximizers, deriving this confinement at the stated radius
remains open.

## Arbitrary label transfers in thinner exterior tubes

At the explicit scales
\[
  0<e\le10^{-9},\qquad \ell=5\cdot10^{-5}e^{1/3},
                       \qquad 0<w\le 2\sigma/5 ,
\]
the incident-label condition can be dropped entirely. Suppose
only that outside \(B_\ell\) the defect lies in the three tubes.
The maximizer then agrees with \(T\).

To control prices, put \(\delta=\gamma_2(A\ne T)\) and let \(B_A\)
be the centered-label centroid matrix with rows
\(\int x1_{A_i}(x)d\gamma_2(x)\).
The support gives
\[
  \delta\le\ell^2/2+3\phi(0)w<10^{-8},\qquad
                   \|B_A-B_T\|_{\rm op}\le2\sqrt\delta .
\]
The support estimate uses the density bound on each normal strip
and the Gaussian mass \(1/2\) of each positive tangent half-line.
For the matrix estimate apply Cauchy--Schwarz to the integral
of the rank-one changes \( (1_A-1_T)(x)x^{\mathsf T}\), whose
pointwise Frobenius norm is \(\sqrt2|x|\) on the defect.
The two singular values of \(B_T\) are \(3/(4\sqrt\pi)>2/5\):
its rows are the unit sector bisectors times
\(\sqrt3/(2\sqrt{2\pi})\). Hence the inverse norm of \(B_A\)
from the centered label plane is less than three.

Use the exact translation identity (TP1) with centered prices
\(\boldsymbol\beta\) and pair midpoint \(M=(X+Y)/2\).
Exchangeability replaces the observation \(X\) in (TP1) by
\(M\). Since \(\mathbb E M=0\) and \(\mathbb E|M|^2=1+r\),
\[
 \big|B_A^{\mathsf T}\boldsymbol\beta\big|
     \le \frac{\sqrt{N_r(A)}}{\sqrt{1+r}},
       \qquad N_r(A)=1-S_r(A)\le N_r(T)\le e .
\]
For the last inequality, each of the three reference rays sees
crossing probability at most \(\arccos(r)/(2\pi)\), by symmetry
of crossings of its full line. A disagreement requires a ray
crossing, and \(\arccos(r)=2\arcsin(e/2)\le\pi e/2\).
Thus the price oscillation is bounded by
\(\sqrt2\|\boldsymbol\beta\|_2<5\sqrt e<1/1000\).

Now in the coordinates of one ray let \(k\) be its foreign
label. In the full half-plane \(s'>\ell\), no other tube can
occur, and label \(k\) can occur only where \(|t'|\le w\).
For \(s\ge s_0=(\ell+3\sigma)/r\), the conditional observation
therefore gives
\[
             T_r1_{A_k}(s,t)\le
                2\Phi(2/5)-1+\Phi(-3)<.322
\]
for every real \(t\), independently of the conditional normal
mean. A winning label has posterior at least
\(1/3-\operatorname{osc}\boldsymbol\beta>.332\),
by summing its adjusted winner comparisons.
This excludes the foreign label almost everywhere on the full
half-plane \(s>s_0\). The pure side labels for \(|t|>w\)
are already known there.

Apply the proof of (XT2) with the binary half-plane starting at
\(s_0\). The resulting bounded analytic graph begins at
\(s_1=(s_0+3\sigma)/r\). The straightening and zero-offset
arguments give exact agreement with \(T\) on every \(s_j>s_1\).
Every defect is now inside \(B_{\sqrt{s_1^2+w^2}}\).
In the stated range \(\ell/e\ge50\), so
\(s_0/\ell\le(1+3/50)/(9/10)\),
\(s_1/\ell\le(s_0/\ell+3/50)/(9/10)\), and \(w/\ell\le1/125\).
These give \(\sqrt{s_1^2+w^2}<1.4\ell\), which is within
the radius of (WG5).

## Dependencies

[Stationary winner prices and analytic scores](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)
· [Straightening full-half-plane bounded isolated ends](THREE_CELL_TAIL_FLATNESS.md)
· [Exact translation pressure identity (TP1)](THREE_CELL_SHARED_TRANSLATION_PRESSURE.md)
· [Explicit compact-core comparison (WG5)](THREE_CELL_WEIGHTED_AVERAGED_GLUING.md)
· [Other finite-amplitude thin exterior comparisons](THREE_CELL_THIN_EXTERIOR_SCHUR.md)
