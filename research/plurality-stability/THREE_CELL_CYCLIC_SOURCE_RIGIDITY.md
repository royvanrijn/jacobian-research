# Cyclic source cancellation for an actual balanced winner

Let \(A\) be an ordinary balanced planar partition that wins for
its adjusted Gaussian scores at rate \(r\). Align the reference simplex
\(T\) by its centroid matrix as in (B12), and suppose
\(0<D=\gamma_2(A\ne T)\le3/200000\). Choose either cyclic order of the
three labels. The three ordered transfers following that order are
called forward transfers, and the opposite ordered transfers are
called reverse transfers. Orient the coordinates for each pair so
a forward transfer has source depth \(t>0\). The three coordinate
systems are related by successive rotations of \(120^\circ\).

Every nonzero such \(D\) is excluded under any row of the following
conditions. No equality of the three transfer shapes is required.

| Correlation band | Reverse depth cap \(h\) | Forward transfers outside \(B_2\) | Forward mass in \(B_2\) |
|---|---:|---|---:|
| \([.90,.91]\) | \(.005\) everywhere | \(z\ge3,\ 0<t\le.35\) | at most \(D/100\) |
| \([.90,.95]\) | \(.0021\) everywhere | \(z\ge5,\ 0<t\le.35\) | at most \(D/125\) |

In each row, let \(q_e(z)\) be the Gaussian normal-fiber mass of
the **forward transfers outside \(B_2\)** on edge \(e\), let
\(q=(q_1+q_2+q_3)/3\), and set \(G=\{z:q_1(z)q_2(z)q_3(z)>0\}\).
One sufficient support condition is
\[
             \|1_{G^c}q\|_{L^2(\gamma_1)}
                         \le\tfrac15\|q\|_{L^2(\gamma_1)} .
\]
This allows unequal forward heights and at most four percent of
the squared mean-fiber norm at tangent coordinates where some
forward fiber is absent. Alternatively, the common-support
condition can be replaced by
\[
             \|p\|_{L^2(\gamma_1)}\le\tfrac1{100}\|q\|_{L^2(\gamma_1)} ,
\]
where \(p\) is the mean reverse fiber mass on \(z\ge s\) and is
zero elsewhere. The start \(s\) is three or five according to
the row. This second criterion uses exact score ties on the
three tail graphs, including at tangents where a forward
direction is absent. The conditions concern actual label assignments.
[Signed corridor contraction](THREE_CELL_FIRST_DEPTH_CORRIDOR.md)
· [Winner pressure and depth](THREE_CELL_BALANCED_WINNER_DEPTH.md)

A complementary comparison in (CY6) uses only the forward
corridor in the table. It allows a much wider reverse cone, and
its price cancellation does not require common forward support.
It also allows a per-edge relative forward core-mass bound.

## CY1. A cancellation using all three price differences

Put \(a=9/10\) and let \(b\) be the upper band endpoint, with
\(d_a=1-a^2,d_b=1-b^2,\sigma_a=\sqrt{d_a},\sigma_b=\sqrt{d_b}\).
Write \(\sigma=\sqrt{1-r^2}\), \(s=3\) or \(5\) for the start
of the forward corridor, and \(H=7/20\). For almost every
\(z\in G\) take each actual forward fiber at its own essential
supremum \(\tau_e(z)\) of the transferred depths. The score inequality
holds in the limit at this depth by continuity. The reference
gap there is at least \(k_r\tau_e\) with
\[
                  k_r=\Phi(rs/\sigma)\frac{2\Phi(rH/\sigma)-1}{H}.
\]
It follows from the reflection formula as in (FD1).
Adding the three adjusted winner inequalities cancels the three
price differences, even when the candidate lacks cyclic symmetry.

The direct forward contributions at these three points
are bounded by \(2e^{H^2/2}T_r^1(q_e+q_{0,e})(z)/\sigma\).
Here \(q_{0,e}\) is the corresponding forward normal projection
from \(B_2\), and the factor bounds the relative normal kernel
independently of the source coordinates. Each of the other
forward contributions to that same comparison is negative.

To sum the reverse contributions, first put all three query
depths equal to zero. For a reverse-source point \(y=(u,-v)\)
in its own coordinates (\(v\ge0\), \(u\ge-v/\sqrt3\)), its
combined coefficient in the three scores is
\[
 K(x,\mathcal R y)+K(x,\mathcal R^{-1}y)-2K(x,y),\quad x=(z,0).
\]
Here \(K\) is the relative two-dimensional Mehler kernel and
\(\mathcal R\) is rotation through \(120^\circ\). This equality
retains the signs of the reverse source and does not average it
with any unrelated source. If \(u\ge v/\sqrt3\), the angle
between \(x\) and \(y\) is at most \(60^\circ\). Among the three
rotations the own ray therefore maximizes \(x\cdot y\), so the
combined kernel coefficient is nonpositive.

## CY2. The exceptional reverse charge is cubic

A remaining reverse source has \(-v/\sqrt3\le u<v/\sqrt3\);
hence \(|y|\le2v/\sqrt3\). Use (BW1)–(BW2) and the depth
floor (DT1) on this region. Since \(v\le h\), the checker gives
\[
 v\le c_JD,\qquad
 |y|\le c_RD,\qquad
 c_R=2c_J/\sqrt3,\qquad
 c_J=27\ \text{or}\ 45
\]
on the first or second row. Indeed the pressure and kernel
upper bound on the gap is \([P+\exp(2h^2/3)/d_b]D\);
the gap per depth is at least
\([\Phi(2ah/\sigma_a)-1/2]/(2h)\).
The Gaussian mass of the exceptional triangle for one edge is
at most \(c_J^2D^2/(2\pi\sqrt3)\).
Put \(\rho=c_R(3/200000)\).
For \(x=(z,0)\), \(z\ge s\), the kernel maximum on
\(|y|\le\rho\) is bounded by
\[
    M(z)=d_b^{-1}\exp[z^2/2-(z-b\rho)^2/(2d_a)].
\]
Along a segment from \(y\) to its rotation the source derivative
is at most \(b(z+b\rho)M(z)/d_b\). The segment length is
\(\sqrt3|y|\). Both rotations together therefore give a magnitude
bound \(2\sqrt3 c_R D\,b(z+b\rho)M(z)/d_b\).
The factor \((z+b\rho)M(z)\) decreases on \(z\ge s\).
Sum the three source mass bounds and divide by three. The
average reverse charge of the three zero-depth queries is at
most \(B D^3\), where
\[
 B=\frac{2\sqrt3 c_R b(s+b\rho)}{d_b}
         M(s)\frac{c_J^2}{2\pi\sqrt3}.
\]

Next move each query from zero to its own \(\tau_e(z)\).
The absolute normal derivative of its own negative reverse
term is at most
\[
 \frac{2b}{d_b}(h+bH)\,\frac{h\phi(0)}{\sigma_b}.
\]
The conditional normal kernel gives the first factor
\((r/\sigma^2)|y_t-rt|\), and the reverse strip has width \(h\).
The two positive reverse terms on the other rays have disjoint
supports in the tangential halfspace \(z_y\le2h/\sqrt3\)
by the rotated ray geometry in (FD3). Their sum has absolute
normal derivative at most
\[
 \frac b{\sigma_b}\sqrt{\frac2\pi}\,
       \overline\Phi\!\left(\frac{as-2h/\sqrt3}{\sigma_a}\right),
\]
using independence of the tangential and normal conditional
coordinates and the integral of the absolute normal standard
Gaussian coordinate. Denote the two upper derivative bounds
added together by \(\epsilon\). The move of all the queries
can increase their combined reverse score by at most
\(\epsilon\sum_e\tau_e\).

## CY3. From synchronized support to the mean forward mass

Since \(q_e(z)\le\phi(0)\tau_e(z)\), the summed comparison on
\(G\) gives
\[
 \frac{k_r-\epsilon}{\phi(0)}q
   \le \frac{2e^{H^2/2}}{\sigma}T_r^1(q+q_0)+ BD^3,\qquad
 q_0=\tfrac13\sum_e q_{0,e}.
\]
The right-hand side is nonnegative, so it bounds the left
after restriction to \(G\). Use \(k_r\ge
k=\Phi(as/\sigma_a)(2\Phi(aH/\sigma_a)-1)/H\).
By (FD1) the square-integrable norm of the term sourced by
\(q\), after division by the factor on the left, is at most
\(\lambda k/(k-\epsilon)\|q\|_2\), where
\(\lambda=.951\) on the first row and \(.930\) on the second.
Indeed \(q\) and its target lie in \(z\ge s\), and
\(k_r/(k_r-\epsilon)\le k/(k-\epsilon)\).

For the contribution of the core \(q_0\), its tangential
coordinates satisfy \(|u|\le2\). The square of the norm of
\(1_{z\ge s}K_r^1(z,u)\) is
\[
 \frac{\exp(r^2u^2/(1+r^2))}{\sqrt{1-r^4}}\,
 \overline\Phi\left(\frac{s-2ru/(1+r^2)}
                            {\sqrt{(1-r^2)/(1+r^2)}}\right).
\]
This follows by completing the square with \(d\gamma_1(z)\).
The checker bounds its square root by \(C_{\rm mix}\),
using \(u=2\), the upper rate for the prefactor and mean,
and variance \((1-a^2)/(1+a^2)\) for the Gaussian tail.
Consequently \(\|1_{z\ge s}T_r^1q_0\|
\le C_{\rm mix}m_0/3\), where \(m_0\) is the total forward core
mass. Combining with the common-support hypothesis gives
\[
 \left(\sqrt{1-1/25}-\frac{\lambda k}{k-\epsilon}\right)\|q\|_2
 \le \frac{\phi(0)}{k-\epsilon}
   \left[\frac{2 e^{H^2/2}C_{\rm mix}}{3\sigma_b}m_0
         +B D^3\sqrt{\overline\Phi(s)}\right].
\]
The gap on the left is greater than \(.018\) and \(.035\),
respectively. The total forward mass is bounded by
\[
 m_0+3\sqrt{\overline\Phi(s)}\,\|q\|_2
\]
and its signed tangential moment by
\[
 2m_0+3\sqrt{s\phi(s)+\overline\Phi(s)}\,\|q\|_2.
\]

## CY4. The centroid gauge yields the contradiction

The centroid-matrix alignment gives the exact tangential moment
identity
\[
 \sum_e \int_{\mathrm{forward}\ e} z\,d\gamma_2
        =\sum_e \int_{\mathrm{reverse}\ e} z\,d\gamma_2 .
\]
Indeed differentiation under a common rotation in the centroid
alignment objective evaluates the signed moment of every normal
transfer against its tangent coordinate. The coefficient is the
same on each oriented edge. On the right, the negative moment
has absolute value at most \(3c_J^3D^3/(36\pi)\), by integrating
over \(0<v<c_JD\) and \(-v/\sqrt3<u<0\). This negative part
has Gaussian mass at most \(3c_J^2D^2/(4\pi\sqrt3)\).

For reverse points with \(0\le u\le1\), one has \(|y|^2\le1+h^2\).
The same BW1–BW2 and DT1 argument gives \(v\le c_0D\) with
\(c_0=32\) on the first row and \(53\) on the second. Thus the
combined projected Lebesgue density of the positive-tangent
reverse sources at \(0\le u\le1\) is at most \(3c_0D/(2\pi)\).
For total positive-tangent reverse mass \(m_+^-\), the minimum
positive tangent moment is at least
\[
                  \frac{\pi(m_+^-)^2}{3c_0D}.
\]
Indeed the cheapest possibility is to fill this density cap
starting at zero, and it can fit the entire mass \(m_+^-\le D\)
before \(u=1\). Mass beyond \(u=1\) only raises the minimum.

The directed first row gives positive-tangent reverse moment
greater than \(.0317D\), while the forward moment plus absolute
negative-tangent reverse moment is less than \(.0291D\).
In the second row the same quantities are greater than \(.018D\)
and less than \(.0161D\). The centroid identity therefore
contradicts \(D>0\).

## CY5. Tail graph ties in place of common support

Retain the geometric hypotheses of the table. On each edge let \(U_e\)
be the forward reference score difference, \(C_e\) the signed source
whose score closes this gap, and \(\beta_i-\beta_j\) the adjusted
price difference. For \(z\ge s\) and \(-h\le t\le H\), consider
\[
 V_e(z,t)=U_e(z,t)-T_r C_e(z,t)-(\beta_i-\beta_j).
\]
The two candidate labels there are \(i,j\). In fact the spectator
reference sector has negative \(z\), and every transfer on another
pair has tangential coordinate at most \(2H/\sqrt3\) in the current
frame. To see the latter, its own coordinates obey \(u\ge-|v|/\sqrt3\)
and \(|v|\le H\). The forward transfers in \(B_2\) obey this depth
cap by (BW2), and the reverse cap is \(h\le H\). Rotation by
\(\pm120^\circ\) gives the bound on \(z\).

Normalize the normal derivative by \(\sigma/(2r)\). In the
binary halfplane reference, the normalized derivative is
\(\phi(rt/\sigma)\). Replacing it by the tripod costs at most
\(\phi(0)\overline\Phi(as/\sigma_a)\), because the discrepancy
has magnitude at most one and is supported at negative \(z\).
The sources on the other two edges also have magnitude at most
one and disjoint supports. Their normalized derivative is bounded
in absolute value by
\(\phi(0)\overline\Phi((as-2H/\sqrt3)/\sigma_a)\).

The potentially adverse derivative of the positive same-edge
source comes from \(y_t>rt\), and is bounded above by integrating
over the interval \(rt<y_t\le H\). This gives at most
\(\phi(0)-\phi((H+bh)/\sigma_b)\) after normalization.
The magnitude of the same-edge reverse derivative is bounded
after normalization by \((bH+h)h\phi(0)/d_b\), as in (CY2).
Independence of the conditional normal and tangential coordinates
gives each estimate. The checker verifies that
\[
\begin{aligned}
 \frac{\sigma}{2r}\partial_t V_e(z,t)
 &\ge\phi(bH/\sigma_b)-\phi(0)\overline\Phi(as/\sigma_a)\\
 &\quad-[\phi(0)-\phi((H+bh)/\sigma_b)]
       -(bH+h)h\phi(0)/d_b\\
 &\quad-\phi(0)\overline\Phi((as-2H/\sqrt3)/\sigma_a)
 > .035.
\end{aligned}
\]
Just below \(-h\) and above \(H\), the actual labels are the
respective reference labels by the depth caps and pair
separation. Winner signs at the two endpoints follow by
continuity. Hence for almost every \(z\ge s\) the tie is a unique
normal height \(\tau_e(z)\in[-h,H]\). The forward fiber is
\((0,\tau_e)\) when \(\tau_e>0\) and the reverse fiber is
\((\tau_e,0)\) when \(\tau_e<0\).

Sum the three exact ties, now at every tail tangent. For positive
heights the reference score is at least \(k\tau_e^+\). For
negative heights it is bounded below by
\(-k_{\max}\tau_e^-\), where \(k_{\max}=2b\phi(0)/\sigma_b\)
follows from the absolute derivative bound for a label contrast.
Here \(\tau_e^+=\max(\tau_e,0)\) and
\(\tau_e^-=\max(-\tau_e,0)\). The (CY2) change in the reverse
source is at most \(\epsilon|\tau_e|\), using the same derivative
bounds throughout \([-h,H]\). Combine
\(q_e\le\phi(0)\tau_e^+\) and \(p_e\ge\phi(h)\tau_e^-\), where
\(p_e\) is the reverse normal-fiber mass on \(z\ge s\).
With \(p=\frac13\sum_e p_e\), this gives
\[
 \frac{k-\epsilon}{\phi(0)}q
 \le \frac{k_{\max}+\epsilon}{\phi(h)}p
       +\frac{2e^{H^2/2}}{\sigma}T_r^1(q+q_0)+BD^3
 \qquad(z\ge s).
\]
Thus \(\|p\|_2\le\|q\|_2/100\) permits the norm argument
of (CY3), with its \(\sqrt{1-1/25}\) replaced by
\[
 1-\frac{\phi(0)(k_{\max}+\epsilon)}
         {100\phi(h)(k-\epsilon)}.
\]
The checker bounds this factor strictly above
\(\sqrt{1-1/25}\) on both rows. The centroid contradiction in
(CY4) follows with its original estimates.

## CY6. Normalize the winner tests by occupied forward mass

Let \(A\) be an ordinary balanced planar adjusted-score winner,
and let \(T\) be the centroid-aligned simplex. Assume
\(0<D=\gamma_2(A\ne T)\le3/200000\). Choose either cyclic order
of the labels, and call its three ordered transfers forward.
For each edge orient the \((z,t)\) coordinates so forward
transfers have \(t>0\). A reverse source is denoted by \((u,-v)\)
in its own coordinates, where \(v>0\) and \(u\ge-v/\sqrt3\).
Assume all reverse depths are bounded by some finite constant
and satisfy the cone condition
\[
                        v\le u/\sqrt3+4/3 .
\]
In particular, depth at most one everywhere implies this
condition, using the source cone. The finite depth assumption only enters the price sign
argument for an absent forward corridor. It can be omitted
if all three forward corridors have positive mass.

The following hypotheses then exclude \(D>0\). All forward
transfers outside \(B_2\) must lie in their corridor
\(z\ge s,\ 0<t\le7/20\). Let \(m_e\) and \(m_{0,e}\) be the
forward transfer masses outside and inside \(B_2\) on edge \(e\),
and \(m_0=\sum_e m_{0,e}\). On the respective bands assume
either the absolute core bound in the table or the relative
bound \(m_{0,e}\le5m_e\) on each edge.

| Correlations | Tangent start \(s\) | Absolute core bound | Contradiction margin, absolute / relative |
|---|---:|---:|---:|
| \([.90,.91]\) | \(3\) | \(m_0\le D/100\) | \(.003D\ /\ .022D\) |
| \([.90,.95]\) | \(5\) | \(m_0\le D/125\) | \(.003D\ /\ .019D\) |

No common-fiber condition or occupancy requirement on individual
directions is imposed. The margin compares the lower positive
reverse tangent moment with the upper forward plus negative
reverse moment.
[FD1 and FD3](THREE_CELL_FIRST_DEPTH_CORRIDOR.md)
· [BW1–BW2](THREE_CELL_BALANCED_WINNER_DEPTH.md)

### Price sign for an absent forward corridor

For edge \(e=(i,j)\) write \(\Delta_e=\beta_i-\beta_j\).
If \(m_e=0\), then \(\Delta_e\ge0\). To prove this, take its own
coordinates \((z,t)\). At sufficiently large positive \(z\), every
\(t\ge0\) has label \(i\) almost everywhere. The transfer \(i\to j\)
is absent outside \(B_2\), and an \(i\to k\) transfer has depth
\(\sqrt3 z/2+t/2\), exceeding the global depth bounds.
Similarly, on any fixed negative strip \(-V\le t\le0\), the
spectator \(k\) is excluded for sufficiently large \(z\): a transfer
toward it from the reference label \(j\) has depth
\(\sqrt3 z/2+|t|/2\), again exceeding the global depth bounds.
Those bounds are finite by hypothesis for both orientations.

Let \(w_*\) be the supremum of nonnegative widths \(w\) for which
the whole eventual strip \(z\ge Z_w,\ -w\le t\le0\) belongs almost
everywhere to label \(i\), allowing \(Z_w\) to depend on \(w\).
Width zero is allowed, and \(w_*\) is finite by bounded reverse
depth. Fix \(w\) from this set arbitrarily close to \(w_*\). At
\(x=(z,-v)\) the agreement score difference has the lower bound
\[
 T_r(1_{A_i}-1_{A_j})(x)
 \ge
 2\,\mathbb P(Y_z\ge Z_w)\,
              \Phi((w-rv)/\sqrt{1-r^2})-1 .
\]
The bound uses label \(i\) on \(Y_z\ge Z_w,\ Y_t\ge-w\), and
charges every other source point as label \(j\). The conditional
Gaussian coordinates are independent. If \(\Delta_e<0\), choose
\(w\) close enough to \(w_*\) and \(\eta>0\) small enough that
\(2\Phi((w-r(w_*+\eta))/\sqrt{1-r^2})-1>\Delta_e\).
This is possible since the limit at \(w=w_*,\eta=0\) is
nonnegative. As \(z\to\infty\), the displayed score bound
therefore exceeds \(\Delta_e\) uniformly for \(0\le v\le
w_*+\eta\). The assigned label must then be \(i\) on that
eventual strip since the spectator cannot occur there. This
contradicts the definition of \(w_*\).

The three price contrasts sum to zero. Consequently their sum
over occupied corridors \(m_e>0\) is nonpositive.

### Normalize each pressure charge by its own mass

For an occupied corridor let \(q_e(z)\) be its forward normal
Gaussian fiber mass, and let \(q_{0,e}\) be the corresponding
forward projection from \(B_2\). Choose the essential supremum
of the actual forward depth on each occupied fiber. The limiting
winner inequality there and the Gaussian normal density bound
give, with \(H=7/20\),
\[
 \frac{k_r}{\phi(0)}q_e(z)
 \le \Delta_e+\frac{2e^{H^2/2}}{\sigma}T_r^1(q_e+q_{0,e})(z)
                   +C_{\rm x}D,\qquad
 k_r=\Phi(rs/\sigma)\frac{2\Phi(rH/\sigma)-1}{H}.
\]
It suffices to impose this on \(q_e(z)>0\).
The positive own-direction term uses the exact projected source.
Other forward contributions and the own reverse contribution
are negative. The two positive reverse spectator sources have
total mass at most \(2D/3\) by balanced transfer flows (FD3).
Their tangent projections into this query edge are bounded by
\(-u/2+\sqrt3 v/2\le2/\sqrt3\).
Putting \(a=.90\), \(b\) the upper endpoint,
\(d_a=1-a^2,d_b=1-b^2\), the completed-square Mehler bound
uniform for \(z\ge s\), \(t\le H\), gives
\[
 C_{\rm x}=\frac2{3d_b}
      \exp\left[\frac{s^2+H^2}{2}
                    -\frac{(s-2b/\sqrt3)^2}{2d_a}\right].
\]
The exponent decreases for \(z\ge s\).

Multiply each fiber inequality by \(q_e/m_e\), integrate, and
sum over the occupied edges. Their pressure sum is nonpositive
even when the sampled tangents never overlap.
Let \(Q=\overline\Phi(s)\), \(Z_2=s\phi(s)+Q\), and set
\[
 E=\sum_{m_e>0}\frac{\|q_e\|_2^2}{m_e},
 \qquad
 k=\Phi(as/\sqrt{d_a})\frac{2\Phi(aH/\sqrt{d_a})-1}{H},
 \qquad \Gamma=\frac{2e^{H^2/2}}{\sqrt{d_b}}.
\]
Use the (FD1) compression \(\lambda=.951\) for the first row
and \(\lambda=.930\) for the second, and the respective
\(s,H\). This gives
\[
 \frac{k}{\phi(0)}(1-\lambda) E
 \le 3C_{\rm x}D+
    \Gamma\sum_{m_e>0}\frac{\langle q_e,T_r^1 q_{0,e}\rangle}{m_e}.
\]
We have \(\sum m_e\le Q E\) and
\(\sum_e\int zq_e(z)d\gamma_1(z)\le\sqrt{Z_2Q}\,E\)
by Cauchy–Schwarz. If every corridor is empty these inequalities
hold with \(E=0\).

For the absolute core bound, the relative one-dimensional
Mehler kernel for \(z\ge s\), \(|u|\le2\) is at most
\[
 C_\infty=\frac1{\sqrt{d_b}}
       \exp\left[s^2/2-(s-2b)^2/(2d_a)\right].
\]
The exponent decreases on \(z\ge s\). Hence the sum of the
core inner products divided by \(m_e\) is at most
\(C_\infty m_0\). For the relative core bound use the mixed
operator bound \(C_{\rm mix}\) from (CY3), which is the
supremum bound for \(\|1_{z\ge s}K_r^1(z,u)\|_2\), \(|u|\le2\).
Then the same sum is at most
\[
 C_{\rm mix}
 \left(\sum_{m_e>0}m_{0,e}^2/m_e\right)^{1/2}\sqrt E
 \le 5 C_{\rm mix}\sqrt Q\,E.
\]
The checker verifies a positive absorption coefficient after
moving this term to the left. The relative core condition also
gives \(m_0\le5 Q E\), including the missing directions.
Thus both alternatives bound total forward mass by
\(m_0+Q E\) and forward tangential moment by \(2m_0+\sqrt{Z_2Q}E\).

### Apply the centroid balance to the reverse mass

For reverse sources with \(u\le1\), the cone gives \(v<2\).
Combining this with \(u\ge-v/\sqrt3\) yields \(|y|^2\le16/3\).
The BW1–BW2 gap upper bound at that radius is below the DT1
gap at depth \(1/200\) for both rows. So \(v<1/200\) on these
sources. The sharpened BW1–BW2 calculation then gives
\(v\le c_0D\) on \(0\le u\le1\), with \(c_0=32\) or \(53\),
and \(v\le c_JD\) on \(u<0\), with \(c_J=27\) or \(45\),
as in CY4. The negative-tangent reverse mass is at most
\(3c_J^2D^2/(4\pi\sqrt3)\) and its negative moment magnitude
at most \(3c_J^3D^3/(36\pi)\).
The remaining reverse mass \(m_+^-\) has positive tangential
moment at least \(\pi(m_+^-)^2/(3c_0D)\), using the
aggregate density cap on \(0\le u\le1\).
Subtract the forward moment and the negative reverse moment
from this bound. Directed arithmetic yields the stated gaps,
contradicting the exact centroid-gauge identity in CY4.

## CY7. Unbounded reverse depths and a longer forward core

There is a different price estimate that only needs the reverse
angular constraint. It applies throughout \([.90,.95]\). Retain
the setup \(0<D\le3/200000\) and orient the transfers along
either cycle. Assume each reverse source satisfies
\[
           -u/2+\sqrt3\,v/2\le d_*,
           \qquad d_*=\tfrac{57}{20}.
\]
The reverse depths may be unbounded. Split each forward slice
into an inner part \(z\le3\), with arbitrary depth, and a
corridor part \(z\ge5,\ t\le7/20\). Assume these two regions
contain all forward transfers. Put \(m_{0,e}\) and \(m_e\)
equal to their respective masses on edge \(e\).
If \(\sum_e m_{0,e}\le D/160\), or if \(m_{0,e}\le150 m_e\)
for every \(e\), then the winner must have \(D=0\).

To see this, use the mass-normalized argument of (CY6) and
sum the price contrasts on the edges with \(m_e>0\). The three
contrasts sum to zero. Any proper nonempty subset sum is a
single contrast or its negative, so its upper bound is \(26D\)
by (BW2), regardless of the signs on absent edges. The positive
spectator sources have tangential projection at most \(d_*\)
in the queried frame. Their combined mass is at most \(2D/3\).
Thus the bound of (CY6) holds with
\[
 C_{\rm x}=\frac2{3d_b}
      \exp\left[\frac{s^2+H^2}{2}
                    -\frac{(s-bd_*)^2}{2d_a}\right],
 \qquad (s,H,b)=(5,7/20,19/20),
\]
and the term \(3C_{\rm x}D\) in the \(E\) bound becomes
\((3C_{\rm x}+26)D\). The query normal variable is at most
\(H\) and the relative Mehler maximum in its source variable
is \(e^{H^2/2}/\sigma\), so the arbitrary depths of the inner
forward sources preserve the same \(\Gamma\).

For query \(z\ge5\), the one-dimensional Mehler kernel
\(K_r^1(z,u)\) increases in the source coordinate \(u\le3\).
Its derivative in \(u\) has the sign of \(z-ru>0\).
Hence both the pointwise and mixed norm bounds of (CY6) apply
with the extremal source \(u=3\), even if inner locations have
unbounded negative \(u\). Explicitly, with \(v_*=3\),
\[
\begin{aligned}
 C_\infty &=d_b^{-1/2}
       \exp\!\left[\tfrac{s^2}{2}-\tfrac{(s-bv_*)^2}{2d_a}\right],\\
 C_{\rm mix}^2
 &\le \frac{\exp(v_*^2 b^2/(1+b^2))}{\sqrt{1-b^4}}
   \ \overline\Phi\!\left(
      \frac{s-2bv_* /(1+b^2)}{\sqrt{d_a/(1+a^2)}}\right).
\end{aligned}
\]
Here \(C_{\rm mix}\) is the uniform \(L^2(\gamma_1)\) bound of
the restricted kernel. In the relative alternative use
\(m_0\le150 QE\) and
\(150 C_{\rm mix}\sqrt Q E\) for the corresponding core term.
In both alternatives the inner forward moment is at most
\(3m_0\).

It remains to justify the same reverse density caps as in (CY6).
The reverse source cone \(u\ge-v/\sqrt3\) and the new angular
constraint give \(u\ge-d_*/2\) and
\(v\le(u+2d_*)/\sqrt3\). On \(u\in[-d_*/2,0]\) convexity of
\(u^2+(u+2d_*)^2/3\) bounds \(|y|^2\) by \(4d_*^2/3\).
At that radius (BW1) and (BW2) give an upper gap smaller than
the (DT1) lower gap at \(v=1/10\). Hence \(v<1/10\).
The source cone then gives \(|y|\le2/(10\sqrt3)\),
and the same comparison at \(1/200\) gives \(v<1/200\).
For \(0\le u\le1\), first use
\(|y|^2\le1+(1+2d_*)^2/3\).
The reflected score formula bounds the gap at \(v\ge1\)
below by \((2\Phi(a/\sigma_a)-1)/2\), using
\(\Phi(ru/\sigma)\ge1/2\). The upper gap is strictly smaller,
so \(v<1\). Now \(|y|^2\le2\) makes the upper gap smaller
than the lower gap at \(1/200\), giving \(v<1/200\) here
as well. The original \(c_J=45,c_0=53\) then apply using
(BW1), (BW2) and (DT1).

The checker verifies these comparisons and strict centroid
moment margins greater than \(.0004D\) and \(.003D\), for the
absolute and relative inner mass bounds respectively.

## Remaining geometric branches near \(0.90\)

The [score-winner basin](THREE_CELL_SHALLOW_WINNER_ENVELOPE.md),
[shallow-transfer comparison](THREE_CELL_SHALLOW_TRANSFER_RIGIDITY.md)
and the cyclic tests can be imposed simultaneously. On
\([.90,.91]\), an actual nonsimplex maximizer must either have
\(D>3/200000\), or have
\[
  10^{-42}<D\le3/200000,\qquad
  L_{19,\,t>1/200}>3\cdot10^{-8} L_{19}.
\]
Here \(L_{19}\) is all simplex score regret in \(B_{19}\).
The restricted regret in the numerator lies outside \(B_2\)
by (BW2). In the second branch, in each cyclic orientation
at least one (CY7) hypothesis fails. A reverse angular bound
can fail, forward transfers can leave the union of the
inner region and corridor, or both inner-mass tests can fail.
The shorter (CY1) and (CY5) comparisons also apply when their
hypotheses hold. For the larger branch the
[relative exterior comparison](THREE_CELL_EXACT_KERNEL_CORE_PILOT.md)
compresses the required compact core, whose strict comparison
is still open.

Replay with

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_cyclic_source_rigidity.py
~~~

The underlying OU compression constants are the corresponding
two directed rows of the existing FD1 checker.
