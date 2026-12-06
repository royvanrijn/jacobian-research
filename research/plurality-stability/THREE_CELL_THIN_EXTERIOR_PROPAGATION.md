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

## Entry from local exterior defect mass

For \(0<e\le10^{-9}\) let \(\ell=5\cdot10^{-5}e^{1/3}\).
Let \(E\) consist of all defects \(A\ne T\) outside
\(B_{4\ell/5}\) and outside the three outward tubes of
half-width \(\sigma/10\). Let \(C\) be the region exterior
to \(B_\ell\) and to the three outward tubes of half-width
\(2\sigma/5\). For any actual balanced planar maximizer \(A\),
\[
         T_r1_E(x)\le 1/50\quad\text{for a.e. }x\in C
                            \quad\Longrightarrow\quad A=T .
                                                               \tag{XT3}
\]
The defects in \(E\) can be unbounded and disconnected.

Integrating the hypothesis and using the Gaussian masses of
the balls and strips gives
\[
 \gamma_2(A\ne T)
 \le \frac1{50}+\frac{\ell^2+(4\ell/5)^2}{2}
                  +3\phi(0)\left(\frac{2\sigma}{5}+\frac{\sigma}{10}\right)
 < .021 .
\]
In fact \(\gamma_2(E)=\int T_r1_Ed\gamma_2\le 1/50+\gamma_2(C^c)\).
The earlier centroid estimate now gives
\(\|B_A-B_T\|_{\rm op}\le2\sqrt{.021}<.29\) and
the smaller singular value of \(B_T\) is \(3/(4\sqrt\pi)>.42\).
Thus the inverse norm of \(B_A\) on the centered label plane
is below eight. The exact translation identity gives price
oscillation below \(12\sqrt e<1/1000\), as above.

At \(x\in C\cap T_i\), the two inward reference normal depths
are at least \(2\sigma/5\), and one is at least \(4|x|/5\).
For the first assertion a point of depth less than \(2\sigma/5\)
would be in the corresponding outward tube. The wrong tangent
sign would give depth at least \(\sqrt3|x|/2\) within that sector.
For the second assertion one of the two ray angles lies
between \(\pi/3\) and \(2\pi/3\).
For the conditional source \(Y=rx+\sigma Z\), let \(G_i\)
be the two-half-plane erosion of \(T_i\) with both inward
depths exceeding \(\sigma/10\). Then
\[
                  \Pr(Y\in G_i)>
                          \Phi(13/50)-1/1000>.589 .
\]
Indeed the shallower mean has depth at least
\((9/10)(2\sigma/5)\), and the deeper mean has depth at
least \((9/10)(4/5)\ell\), where \(\ell/\sigma\ge50\).
The deeper-plane failure probability is below \(\Phi(-4)\).
The erosion excludes both incident narrow tubes. The
nonincident tube does not intersect the sector, since its
outgoing ray has negative tangent projection throughout the
sector. Also \(|rx|-4\ell/5\ge\ell/10\ge5\sigma\), so
\(\Pr(Y\in B_{4\ell/5})\le\exp(-25/2)<1/1000\).
On \(G_i\setminus(B_{4\ell/5}\cup E)\) the actual label is \(i\).
Consequently \(T_r1_{A_i}(x)>.589-.001-.02=.568\).
Every competitor has raw score at most \(1-T_r1_{A_i}(x)\).
Even after subtracting prices, \(i\) wins strictly.
The partition therefore has exact confinement in the wider
tubes exterior to \(B_\ell\). The arbitrary-label result
above completes (XT3).

In particular, for a nonsimplex actual maximizer there is
an \(x\in C\) satisfying
\[
                          |E\cap B_{4\sigma}(rx)|>\sigma^2/10 ,
                                                               \tag{XT4}
\]
where the measure is Euclidean area. If the area were at most
\(\sigma^2/10\) in each such window, the conditional density
bound \(1/(2\pi\sigma^2)\) inside the window and the planar
Gaussian tail \(\exp(-8)\) outside it would give the hypothesis
of (XT3). Thus an unlimited number of sparse patches can be
handled by a local area bound.

## A signed necessary force in an exterior window

In the setting of (XT3), assume separately that
\(\gamma_2(A\ne T)<.021\), and set \(d_i=1_{A_i}-1_{T_i}\).
For almost every \(x\in C\) transferred from reference label
\(i\) to \(j\), actual stationarity implies
\[
  \int_{E\cap B_{4\sigma}(rx)} M_r(x,y)
                (d_j(y)-d_i(y))\,d\gamma_2(y)>\frac16 .    \tag{XT5}
\]
To see this, define \(A^0\) by resetting the labels on \(E\)
to \(T\). The eroded-sector calculation in (XT3) now gives
\(T_r1_{A_i^0}(x)>.588\), before any subtraction for \(E\).
Thus its raw score margin against \(j\) exceeds \(.176\).
Actual winner stationarity and the price bound \(1/1000\)
force \(T_r[(d_j-d_i)1_E](x)>.175\).
Truncating to the displayed window loses at most \(2\exp(-8)\).
This keeps the signed effect of all transfers in the actual
assignment. For example, any defective patch with no positive
driving transfer near its contracted conditional center is
excluded even if unsigned occupancy elsewhere is large.

Neither the total mismatch nor total perimeter excess substitutes
for this local information. For a fixed small rotation angle
\(\theta>0\), use \(T\) inside \(B_L\) and its rotated copy outside.
These partitions are balanced at every radius, and their mismatch,
Gaussian perimeter excess and absolute noise-stability deficit
tend to zero as \(L\to\infty\) for fixed \(r\). The first two
claims follow by Gaussian weighting of the rotated tail and
its joining circle. The third follows by coupling the labels of
the same two observations. Farther than \(2L/r\) their scores
differ from those of the rotated simplex by at most
\(\exp(-L^2/(2\sigma^2))\), since only a conditional observation
in \(B_L\) distinguishes them. Yet the off-tube defect occupies
whole noise-scale windows in the angular wedges of discrepancy.
This example tests inference from global estimates or approximate
winner behavior at infinity. It does not satisfy the exact
winner equations across the joining circle.

## Finite forcing along a chain of isolated defects

Let \(0<e\le10^{-9}\), suppose \(A\) is an actual balanced
maximizer with \(\gamma_2(A\ne T)<.021\), and use the exact
price bound \(\operatorname{osc}\boldsymbol\beta<12\sqrt e\)
proved above from (TP1). Fix one label \(i\), a physical radius
\(a\) and a guard parameter \(D\) with
\[
            \sigma\le a\le \sqrt e/4000,\qquad
                   D=\sqrt{2\log(1000/e)} .
\]
Let \(p_{k+1}=r p_k\) for \(0\le k<N\). At each of
\(p_0,\dots,p_N\) assume \(A_i\) fills the annulus between
radii \(a\) and \(a+D\sigma\), up to null sets. Inside the
ball of radius \(a\) the labels may have arbitrary shapes
and all three labels may occur. Let \(b_k\) be the essential
farthest radius of a non-\(i\) point inside this ball about
\(p_k\), taking \(b_k=0\) if their measure is zero.

If the initial ball has any non-\(i\) label on a set of
positive measure, then every subsequent ball does, and
\[
              b_{k+1}>b_k+\frac{\sigma^2}{80a}
                         \quad (0\le k<N).                   \tag{XT7}
\]
In particular a chain with \(N\ge80a^2/\sigma^2\) cannot
start with a defect. The centers may be arbitrarily far in
the Gaussian tail. There is also a one-ball version: when
\(|p|\le e^{-1/2}\), purity of \(A_i\) on the annulus
between \(a\) and \(a+(D+1)\sigma\) about \(p\) implies
purity of the entire inner ball.

For the proof put \(q=\sigma/(2a)\le1/2\).
Observe a point \(x\) in the \(k\)-th non-\(i\) set
arbitrarily close to its essential farthest radius at which
the winner condition holds. The conditional mean \(rx\)
has radius \(r|x-p_k|\) about \(p_{k+1}\).
The source can have a non-\(i\) label only inside the
\((k+1)\)-st ball of radius \(b_{k+1}\), or beyond its
guard annulus. The latter event has probability at most
\(\exp(-D^2/2)=e/1000\).
If \(b_{k+1}=0\) this already contradicts the winner
condition at \(x\), since a winning non-\(i\) label requires
conditional non-\(i\) probability at least
\((1-\operatorname{osc}\boldsymbol\beta)/2\).

If \(b_{k+1}>0\), orient the first coordinate in the
direction of the mean relative to \(p_{k+1}\).
For the conditional source to lie in its ball one needs
\[
 Y_1\le \sqrt{b_{k+1}^2-\sigma^2 Z_2^2}
                   \le b_{k+1}-\frac{\sigma^2 Z_2^2}{2a} .
\]
When the square root is unavailable the ball event is empty.
It follows that the ball probability is at most
\(\mathbb E\Phi(X-q Z_2^2)\), where
\(X=(b_{k+1}-r|x-p_k|)/\sigma\).
If the claimed growth fails, then at the essential farthest
radius
\[
   \frac{b_{k+1}-rb_k}{\sigma}
       \le \frac{\sigma}{80a}+\frac{(1-r)a}{\sigma}
       < q/20.
\]
Use \(a^2<(1+r)/80\) for the strict inequality.
We may therefore choose the actual winner point close
enough to that radius that \(X\le q/20\).

The elementary normal bound
\[
          \mathbb E\Phi(q/20-qZ_2^2)\le\tfrac12-.04 q
\]
follows by restricting the decrement from \(\Phi(q/20)\)
to \(1\le |Z_2|\le2\). This event has probability greater
than \(1/5\), and the decrement on it is at least
\(q\phi(1/2)>.34q\). Meanwhile
\(\Phi(q/20)\le 1/2+.02q\).
Thus the total conditional non-\(i\) probability is at
most \(1/2-.04q+e/1000\).
Since \(q\ge1800\sqrt e\), this is strictly less than
\((1-\operatorname{osc}\boldsymbol\beta)/2\), the required
winner floor. This proves (XT7).

For the one-ball version use its own center \(p\) as both
the observation and source center. Their conditional radial
means satisfy \(|rx-p|\ge r|x-p|-(1-r)|p|\).
At the essential farthest radius \(b\le a\), the numerator
in \(X\) is therefore at most \((1-r)(a+|p|)\).
The given bounds imply \(a(a+|p|)/(1+r)<1/40\), so again
\(X<q/20\) close enough to that radius. The conditional
mean can move off the ball by at most \((1-r)|p|<\sigma\),
which accounts for the one additional noise length in
the annular guard. The same normal test excludes the defect.

Connected-component topology does not provide these guard
hypotheses. Disjoint components can be arbitrarily close,
and contraction of the observation center can land near a
different component or a principal interface. The argument
applies to a whole cluster of arbitrary topology if its
guard contains a single pure label. It leaves open clusters
that are attached to a principal transition or lack the
stated separation along the chain.

## A bounded-slope obstruction at the linearized level

Fix \(9/10\le r<1\). There are solutions of the exterior
linearized binary winner equation
\[
                         T_rh(x)=r h(x)\qquad(x>S)         \tag{XT6}
\]
that grow at most linearly, have bounded derivative on \(x>S\),
and for which \(h(x)/x\) has at least two distinct accumulation
values at positive infinity. By multiplication their slope
bound and their angular aperture can both be arbitrarily
small. This concerns the *linearized* score equation on a
half-plane with prescribed boundary data. It does not give a
nonlinear stationary partition or an actual maximizing partition.

For the proof take \(S\) large at the fixed \(r\), set
\(v_1=(r+(1-r)/3)S,\ v_2=(r+2(1-r)/3)S\), and let
\(b=(1-r)S/12\). Use left boundary data \(F=S/4\) on
\([v_1-b,v_1+b]\) and zero elsewhere on \(x\le S\).
For the Gaussian autoregression
\(X_{k+1}=rX_k+\sigma Z_k\) started at \(x>S\), let
\(\tau\) be its first entrance time in \((-\infty,S]\).
Put \(h(x)=\mathbb E_x[r^{-\tau}F(X_\tau)1_{\{\tau<\infty\}}]\)
there, and \(h=F\) on \(x\le S\).

This expectation is finite and \(0\le h(x)\le (x-S/3)_+\).
Indeed \(g(x)=(x-S/3)_+\) dominates \(F\) on the left.
If \(x>S\), then
\[
   T_rg(x)\le rx-S/3
      +\sigma\phi((rx-S/3)/\sigma)\le r g(x)
\]
for all sufficiently large \(S\) at the fixed \(r\).
Here the Gaussian tail correction is exponentially small in
\(S^2\), whereas the available margin is \((1-r)S/3\).
The stopped process \(r^{-\min(n,\tau)}g(X_{\min(n,\tau)})\)
is then a nonnegative supermartingale, proving the bound by
Fatou's lemma. The Markov property gives (XT6), so \(h\) is
analytic on this half-line.

Start the chain at \(x=r^{-n}v_i\), \(n\ge1\). At time \(n\)
its law is normal with mean \(v_i\) and variance \(1-r^{2n}\).
The probability of entrance before \(n\) is
\(O_r(\exp(-c_rS^2))\), uniformly in \(n\). In fact at time
\(n-k\) the mean is \(r^{-k}v_i\), whose distance above \(S\)
is at least \(((1-r)S/(3r)) r^{-(k-1)}\). Sum the Gaussian
tail bounds for \(1\le k\le n\). The probability of deviating
from \(v_i\) by more than \(b\) at time \(n\) is also
\(O_r(\exp(-c_rS^2))\). Finally the late entrance contribution,
after multiplying the starting value by \(r^n\), is at most
\(\mathbb E_x[X_n1_{\{X_n>S\}}]=O_r(S\exp(-c_rS^2))\),
by the Markov property and the bound \(h(y)\le y\) for \(y>S\).
The early contribution is bounded by \(S/4\) times the early
entrance probability because \(r^{n-\tau}\le1\) if \(\tau<n\).
Thus uniformly in \(n\),
\[
 \left|\frac{h(r^{-n}v_i)}{r^{-n}v_i}-\frac{F(v_i)}{v_i}\right|
                         \le C_r\exp(-c_rS^2).
\]
Since \(F(v_1)/v_1\ge1/4\) and \(F(v_2)=0\), the two ratios
have distinct accumulation values for large \(S\).

To check the derivative bound write \(u=T_rh-rh\), a bounded
function supported in \(x\le S\), and telescope the Mehler
semigroup:
\[
       h(x)=r^{-n}T_{r^n}h(x)
                       -\sum_{j=0}^{n-1}r^{-j-1}T_{r^j}u(x).
\]
For \(x\) large choose \(n\ge1\) so \(2S\le r^n x<2S/r\).
The derivative of the first term is bounded uniformly in \(x\):
after differentiation the factor \(r^n\) cancels, leaving the
Gaussian convolution derivative with mean in the fixed interval
\([2S,2S/r]\) and variance between \(\sigma^2\) and one.
The linear growth bound on \(h\) suffices for this estimate.
The \(j=0\) term vanishes locally. In the other terms the
differentiation cancels \(r^{-j}\), and the convolution of
\(u\) is evaluated at distance at least \(S r^{-(n-j)}\)
to the right of its support. The derivative tail bounds sum
uniformly since \(\sum_{k\ge1}\phi(Sr^{-k})<\infty\).
On the remaining bounded portion of \(x>S\), the one-step
equation and linear growth bound control \(h'\) uniformly.
This proves the claimed bounded-slope obstruction.

## Dependencies

[Stationary winner prices and analytic scores](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)
· [Straightening full-half-plane bounded isolated ends](THREE_CELL_TAIL_FLATNESS.md)
· [Exact translation pressure identity (TP1)](THREE_CELL_SHARED_TRANSLATION_PRESSURE.md)
· [Explicit compact-core comparison (WG5)](THREE_CELL_WEIGHTED_AVERAGED_GLUING.md)
· [Other finite-amplitude thin exterior comparisons](THREE_CELL_THIN_EXTERIOR_SCHUR.md)
· [Bounded exterior Mehler rigidity and the linearized score](GAUSSIAN_EXTERIOR_LINEAR_RIGIDITY.md)
