# Relative seam absorption on a long actual binary collar

The long observed collar supplies the relative error bound needed by the
hard sections formulation of (MG8). It makes the low-profile comparison
automatic under the linear-regret clock. The high-profile comparison also
uses the fitted rotation gauge.

Let \(10^{-368}\le e=\sqrt{2(1-r)}\le10^{-165}\). Suppose \(A\) is a balanced planar maximizer with \(S_r^{\prime}(A)\le S_r^{\prime}(T)\) and linear regret
\(L_1\le10^{52}e\) from a centered reference simplex. Retain the fitted pose
\(Y=T+p\), the actual maximizer and the common-section split from
[the linear-regret exterior comparison](THREE_CELL_NEAR_ONE_LINEAR_REGRET_EXTERIOR.md). Use the three long collars
proved below with \(b=e^{-3/5}\), and set \(L=b/32\).
Each collar gives an ordinary binary \(\Lambda\)-Lipschitz graph on the
square of half-width \(b\) in its actual tie frame, with \(\Lambda\le10^{-13}\).
The same observed crossing is \(x_0\in B_{1/4}(0)\). The fitted reference
line passes through it with slope \(|a|\le1/5\) in that tie frame. The old
tangent is within \(1/5\) radian of the actual tangent, and the crossing
stands at fitted tangent distance at least \(32eL\) from \(p\). These
guards follow from (CB5)'s slope less than .091, the fitted rotation \(<4\cdot10^{-10}\)
and \(s_0/e\ge 7\cdot10^{11}\sigma^{1/3}/e\), which dominates \(b\).
Use \(Q=q/e\le e^{-1}\).

Write \(J=J_{\rm ph}\), \(P=L_{\rm out}\), and \(\delta=\gamma_2(A\ne Y)\).
The quantities \(D_j\) in (MG8) can be taken to satisfy
\[
  D_j\le10^7 e^{-1}L^{-2}\sqrt P+
                   e^{20}(\sqrt J+\sqrt P+|p|).                 \tag{RS1}
\]
Thus the seam cost is covered by one half of the existing positive
reserves. The argument does not use signed cancellation on an entire
normal fiber in order to pay for a local graph strip.

## Long binary collars using a weighted two-track test

Let \(10^{-368}\le e\le10^{-165}\), and let \(A\) be an
actual balanced planar Gaussian maximizer with coarse mismatch
at most \(10^{-8}\) from a centered simplex and
\(\|\beta\|_2<10^{-5}e\). Take an actual binary pair tie at
\(|x_0|\le1/4\). Use noise coordinates at \(x_0\).
Let \(b\ge1\), \(eb\le10^{-30}\), \(T=100(b+1)\), and let
\(B_{8\cdot10^{93}+8T}\) be binary. Then the square of half-width
\(b\) in the actual tie frame has just one interface graph,
with slope at most \(10^{-13}\). The geometry and pair
labels throughout the square are those of this graph.

The proof is the short-force transport from the 171 comparison
with the following scales. Use a short graph half-width
\(b_0=10^{26}\), \(U_0=10^{93}\), and force cut half-length \(H=1024\).
The \(8U_0+8T\) hypothesis supplies the recentered binary balls.
Since \(10^{34}[100(b_0+1)]^2<U_0\), (QS1) gives slope at
most \(\Lambda=2\cdot10^{-6}\) in each actual tie frame.
Within the track region \(B_{3T}\) all physical centers have norm less than one. The local \(U_0\) gives \(eU_0\le10^{-72}\) and \(e\,10^{25}(1+1)[100(b_0+1)+1]^2<10^{-82}\), as required by (QS1). The conditional score comparison
(AF5), (AF24), using a plateau extension at the short endpoints
and \(L=b_0/4\), gives both forcing errors below \(10^{-160}\)
on \([-L,L]\). For example the terms
\(e|x_0|+ e^2(L+1)+(L+1)\exp(-L^2/2)\) are below this
bound with ample margin. Thus (AF23) gives the coefficient
\[
  \Lambda/(1+L-3H)+3\cdot10^{-160}/\phi(0)<9\cdot10^{-32}.
\]
Within \(B_{3H}\), the resulting ordinary mismatch from the
normal halfplane is below
\(230(9\cdot10^{-32})H^3<2.23\cdot10^{-20}\),
by integrating (AF17) with zero derivative at the actual tie.
Equation (RF2) then compares each normalized short force
to its halfplane force with error below \(3\cdot10^{-18}\).

Use the same normal continuation and two translated side paths
as in the short-force proof at 171. At a first provisional
normal deviation of \(5\cdot10^{-14}\), the shifted joins of
length below \(3T\) still have actual phase depth at least \(H/2\):
they stay in the local short charts with slope
\(2\cdot10^{-6}\), at tangential distance below \(.01H\)
and signed normal depth greater than \(.99H\).
The endpoint adjustments cost at most \(5\cdot10^{-14}H\).
The comparison (RF1) is applied with radius \(2T\).
Its \(e(1+M)(8R+1)\) guard holds since \(eT<2\cdot10^{-28}\).
Its four error terms are bounded using \(eR<4\cdot10^{-28}\),
the stated price bound, and
\[
 R\exp(-(H/2)^2/16)< 400\cdot10^{338}\exp(-16384)<10^{-200}.
\]
They sum to less than \(10^{-20}\) after the \(10^6\) multiplier.
The midpoint weights at the two cuts agree within \(10^{-25}\)
relatively. The difference of calibrated normal forces is
therefore less than \(7\cdot10^{-18}\), ruling out the stopping
point. The arc extends to the indicated length with the claimed
slope bound. Continuation and the local positive normal
intersection test from the 171 proof give the usual dichotomy:
two tracked arcs through \(B_{2b}\) coincide, or their measured
subarcs are separated by more than \(4.2\).

### Weighted upper cut on the long window

The old Euclidean flattening bound before (BP3) imposed an
\(eT^2\) condition. Instead use the exact weighted pair kernel
and the priced repair (SL4), valid for \(eT(1+M)\le10^{-12}\).
Average the two fills of \(B_T\). For any pair with one endpoint
inside \(B_T\) and a binary exterior endpoint, the average
disagreement is \(1/2\). The two orders cancel that factor.
With displacement \(z\), the midpoint weight relative to its
value at \(x_0\) is at most \(\exp(2eT+e|z|)\) when the
first endpoint belongs to \(B_T\). This follows by dropping
the nonpositive quadratic part of the midpoint exponent and
using \(|x_0|\le1/4\). The area of \(B_T\setminus(B_T-z)\)
is at most \(2T|z|\). Hence the crossing part of the averaged
weighted cut is at most
\[
 2T e^{2eT}\int |z|e^{e|z|}G(z)\,dz
      \le 2T e^{2eT}[\sqrt{\pi/2}+3e].
\]
The bound on the derivative of the last integral follows from
\(\mathbb E[|Z|^2e^{10^{-6}|Z|}]<3\) for standard planar \(Z\).
Any exterior spectator is off \(B_{2T}\) and contributes at most
\(2\pi T^2 e^{2eT}\mathbb E[e^{e|Z|}1_{\{|Z|>T\}}]\),
less than \(10^{-10}T\) by the planar Gaussian tail and \(T\ge200\).

The marginal ratio on \(B_T\) is at most two.
The price and the (SL4) repair therefore charge at most
\(4\sqrt2|\beta|\pi T^2+1.5\cdot10^{23}e^3\pi^2T^4\).
Both are below \(10^{-10}T\); this uses \(eT\), not \(eT^2\).
Consequently the weighted touched cut of the candidate is below
\(2.52T\). The two-track measured pairs used in (SC1) have both
endpoints inside \(B_T\) and displacement in its fixed bounded
box. Their midpoint ratio is at least .999, so each contributes
more than \(.999(1.27T)\). Two such tracks exceed \(2.52T\).
This gives a single graph on the full square.

A seam chosen as in the automatic-entry lemma is at
\(s_0\ge7\cdot10^{11}\ell\). Its bounded surroundings
up to a fixed fraction of \(s_0\) are binary by the cone result.
Since \(\ell\ge\sigma^{1/3}\), the hypothesis
\(B_{8\cdot10^{93}+8T}\) holds there for \(b=e^{-3/5}\)
on the entire stated noise range. One may also take \(b\)
up to a sufficiently small fixed fraction of \(s_0/e\),
subject to \(eb\le10^{-30}\). This enlarges the observed chart
and the available averaging interval for a relative seam
estimate. No size relation between the resulting absolute
slope oscillation and the remaining relative reserves follows
from this graph statement alone.

## One-dimensional estimate

Let \(f:{\mathbb R}\to{\mathbb R}\) be Lipschitz, \(w=f'\), \(B\ge\|w-a\|_\infty\),
and let \(k(s,t)\) be symmetric with
\[
 |\phi(s-t)-k(s,t)|\le \kappa(1+(s-t)^2)\phi(s-t),\qquad \kappa\le10^{-5}.
\]
Suppose \(L\ge128\), \(E=\|f(s)-a s\|_{L^2([L/4,3L/4])}\), and
\(|q|\le\eta\) on \((-L,L)\) for \(q(s)=\int k(s,t)(w(s)-w(t))dt\).
Then
\[
 \operatorname{ess\,osc}_{[s-1,s+1]} w
 \le 10^5[B\exp(-3L/80)+E L^{-5/2}+(1+L)\eta]\quad(|s|\le L/2).
                                                                    \tag{RS2}
\]
Apply (AF18) to \(w-a\), with \(K=\phi-k\). Its proof uses symmetry and
the dominating kernel. In its notation \(z=H*(w-a)\), \(z''=-q+C'\),
\(J_1=z+q+E_K(w-a)=(\delta_0-G_0)*(w-a)\) and \(w-a=S*J_1\).
In particular \(\|J_1\|_\infty\le3B/2\). Set
\[
 d(s)=(L-|s|)_+,\quad
 b(s)=B\exp[-\min(d(s),3L/8)/10]+E L^{-5/2}+(1+L)\eta.
\]
If \(B=0\) the assertion is immediate. Otherwise let
\(\mathcal M=\sup_s\operatorname{ess\,osc}_{[s-1,s+1]}w/b(s)\).
The weight obeys \(b(s+t)\le\exp(|t|/10)b(s)\).
The subdivision proof of (AF20) gives a slope difference between
endpoints at distance \(h\) of at most \(\mathcal M b(s)\exp(h/10)(1+h/2)\)
if \(s\) lies between them or at an endpoint, for almost every pair.
Thus \(|E_K(w-a)(s)|,|C(s)|\le100\kappa\mathcal M b(s)\). The required
normal moments are bounded by \(\mathbb E[(1+Z^2)(1+|Z|)\exp(|Z|/10)]\)
and \(\mathbb E[|Z|(1+Z^2)(1+|Z|)\exp(|Z|/10)]/2\). Both are below
100 by Cauchy–Schwarz, using \((1+u^2)(1+u)\le4(1+u^3)\),
\(u(1+u^2)(1+u)\le4(1+u^4)\) and
\(\mathbb E\exp(|Z|/5)\le2\exp(1/50)\).

Let \(\chi_L\) be the mass-one \(C^2\) bump obtained by rescaling
\((35/32)(1-t^2)_+^3\) to \([3L/8,5L/8]\).
Its second derivative norms are below \(5500L^{-5/2}\) in \(L^2\)
and \(2750L^{-2}\) in \(L^1\). These follow by differentiation of the
base bump, whose unscaled second derivative has supremum \(<7\).
Two integrations by parts give \(\int z'\chi_L=\int (H*(f-a\,{\rm id}))
\chi_L''\). For \(f-a\,{\rm id}\) restricted to \([L/4,3L/4]\),
Young's inequality bounds the absolute contribution by
\(2750 EL^{-5/2}\), since \(\|H\|_1=1/2\). Outside that interval
the displacement from the bump is at least \(L/8\).
On its support \(|f(v)-av|\le(2/L)^{1/2}E+BL/2\) by averaging and
the \(B\)-Lipschitz bound. Since \(H\le\phi\), the omitted
convolution is bounded by \(2[(2/L)^{1/2}E+BL]\exp(-L^2/128)\),
using the Gaussian mass and first-moment tails. For \(L\ge128\),
\[
 \left|\int z'\chi_L\right|<10^4(EL^{-5/2}+B\exp(-3L/80)).
\]
For \(d(s)>2\), the segment from any \(x\in[s-1,s+1]\) to the
averaging bump has depth at least \(\min(d(s)-1,3L/8)\), so its
weight is at most \(\exp(.1)b(s)\). Integrate \(z''=-q+C'\)
along that segment and average against the bump. This gives
\(|z'(x)|\le(10002+222\kappa\mathcal M)b(s)\). Hence the oscillation
of \(J_1\) on this window is at most
\((20006+666\kappa\mathcal M)b(s)\). If \(d(s)\le2\), use instead
the global bound on \(\|J_1\|_\infty\). Since \(G_0\le\phi\),
\(\int \exp(|t|/10)G_0(t)dt\le1/2+\mathbb E[|Z|\exp(|Z|/10)]/10<.65\).
It follows that \(\int\exp(|t|/10)dS(t)<3\).
Taking oscillations in \(S*J_1\) gives
\(\mathcal M\le3(20006+666\kappa\mathcal M)\). Thus
\(\mathcal M\le60018/(1-1998\kappa)<10^5\).
For \(|s|\le L/2\) the exponential weight is capped. This proves (RS2).

## Exact Gaussian equation and relative forcing

Use noise coordinates \(x(s)=x_0+e(s,f(s))\) in the actual tie frame,
with \(f(0)=f'(0)=0\), and extend \(f\) as constant beyond its
endpoints at \(\pm2L\). The graph on \([-2L,2L]\) agrees with the
observed graph. Let \(B_f\) be the half contrast of the infinite binary
graph, with values \(+1/2\) above and \(-1/2\) below. Write
\(V_A=(1_{A_i}-1_{A_j})/2\) for the actual contrast, with the positive
label above. Define \(V_Y\) for \(Y\) and \(B_*\) for the binary reference
halfplane of the fitted supporting line. Put \(a_0=\sigma/e\), so
\(a_0^2=(1+r)/2\). Below, derivatives in physical coordinate directions
are multiplied by \(e\).

For \(|s|\le L\), \(B_f\) agrees with \(V_A\) on the radius-\(L\)
noise ball around \(x(s)\). For purposes of the normal derivative
estimate on \(|s|\le2L\), temporarily plateau-extend from \(\pm4L\).
The conditional drift in the noise coordinates is
\(e|x(s)|/2\), with \(|x(s)|\le1/3\).
The graph contrast normal derivative is
\[
 \frac r{a_0}\mathbb E_Z
   \phi\left(\frac{rf(s)-ex_{0,N}/2-
                f(rs-ex_{0,E}/2+a_0Z)}{a_0}\right).
\]
On \(|Z|\le1\) the argument has magnitude below \(.01\) by the
Lipschitz bound. The derivative error from the actual contrast is below
\(.01\) by the Gaussian derivative tail outside the radius-\(L\) ball.
In particular \(\partial_N^{\rm noise}T_rV_A>1/5\) on \([-2L,2L]\).
The price tie makes its derivative along the graph zero.

For \(|g|\le1_D\), \(x\in B_{1/3}\), the exact derivative estimate is
\[
 |\partial_\xi^{\rm noise} T_rg(x)|\le8e^{-2}\gamma_2(D),\quad|\xi|=1.
\]
If \(D\) is outside the physical ball of radius \(ed\) about \(x\),
\(d\ge1\), this holds with an additional factor \(\exp(-d^2/6)\).
Indeed, with \(z=(ry-x)/\sigma\), the Mehler density has form
\(\sigma^{-2}\exp(|x|^2/2-|z|^2/2)\), and its directional
derivative has modulus bounded by
\((e/\sigma^3)(|z|+\sigma|x|)\exp(|x|^2/2-|z|^2/2)\).
On the distant part \(|z|\ge r e d/\sigma-\sigma|x|\ge.99d\).
Use \(e/\sigma^3\le1.01 e^{-2}\) and
\((|z|+1)\exp(-|z|^2/4)\le3\).

The spectator \(V_Y-B_*\) is odd across the fitted ray's line and
vanishes on the forward half-plane in the fitted tangent coordinate.
Let \(t_*,u_*\) be the noisy mean's coordinates relative to \(p\),
divided by \(\sigma\), in the fitted frame. Throughout \([-2L,2L]\),
\(t_*\ge L\), by the age of the ray and the small drift.
For convolution in those normalized mean coordinates, the mixed
tangent-normal derivative of the spectator is bounded in absolute
value by \(\phi(t_*)\mathbb E|Z|\le\exp(-L^2/2)\), by integrating
\(|z_1 z_2|\) over \(z_1\le-t_*\). Its tangent derivative vanishes
at \(u_*=0\), so is bounded by \(\exp(-L^2/2)|u_*|\).
Its normal derivative is bounded by \(\exp(-L^2/2)\).
Also \(|u_*|\le2(|f(s)-as|+e|p|)\).
The fitted tangent is \((E+aN)/\sqrt{1+a^2}\) and kills the smoothed
binary reference. Using the tie derivative, the normal lower bound,
and the derivative bound on \(V_A-V_Y\) gives
\[
 |w(s)-a|\le100e^{-2}\delta+
          100\exp(-L^2/3)(|f(s)-as|+e|p|).
\]
As \(f(0)=0\), \(|f(s)-as|\le2L\|w-a\|_{\infty,[-2L,2L]}\).
Absorbing this term allows
\(B=200(e^{-2}\delta+e\exp(-L^2/3)|p|)\).
The same bound holds for the plateau extension, whose slope is
zero outside, since \(w(0)=0\) and the graph is smooth near the tie
by the normal derivative lower bound.

Write \(\mathcal B(s)=T_r B_f(x(s))\).
Differentiating its exact conditional integral gives
\[
 \frac{\phi_1^{(2)}(x(s))}{r\phi(0)\phi_1^{(2)}(x_0)}
 \mathcal B'(s)
 =\int k_G(s,t)(w(s)-w(t))dt,
\]
where the kernel is symmetric and given by
\[
 k_G(s,t)=\phi(s-t)\exp(-(f(s)-f(t))^2/2)\,
 a_0^{-2}\exp\left(|x_0|^2/2-
               \left|\frac{x(s)+x(t)}2\right|^2/(2a_0^2)\right).
\]
Indeed before marginal multiplication the coefficient is
\(r/a_0^2\) times the product of the two conditional Gaussian
densities in noise coordinates. Completing the square jointly
in their two coordinates gives the stated midpoint factor.
Take \(k=k_G\) when both \(|s|,|t|\le2L\), and
\(k=\phi(s-t)\exp(-(f(s)-f(t))^2/2)\) otherwise.
The logarithm of the \(a_0^{-2}\) Gaussian factor inside the
square has absolute value at most
\(10(e^2+eL|x_0|+(eL)^2)\), since \(|x(s)-x_0|\le3eL\).
With \(eL=e^{2/5}/32\) and \(\Lambda\le10^{-13}\), the kernel
perturbation in (RS2) holds. The forcing of the patched kernel
differs from the normalized derivative by at most
\(10B\exp(-L^2/4)\) on \([-L,L]\). Use \(|w(s)-w(t)|\le2B\)
and that the exact midpoint factor is \(<2\), also for exterior \(t\).

The exact actual score derivative along the graph is zero.
For the forcing of \(\mathcal B\), use
\(B_f-V_A=((B_f-B_*)-(V_A-V_Y))-(V_Y-B_*)\).
On the radius-\(L\) noise ball about \(x(s)\), \(|s|\le L\),
the bracket vanishes since both reference and actual assignments
are binary there and agree with their respective binary fields.
Restrict both bracket terms to its complement. For \(V_A-V_Y\),
the relative Mehler derivative gives \(16e^{-2}\delta\exp(-L^2/6)\)
along the graph. For \(B_f-B_*\), the conditional derivative
density relative to noise-coordinate Lebesgue measure is at most
\(10\exp(-|y-(s,f(s))|^2/4)\), including differentiation along
the graph. This follows from \(.99\le a_0\le1\), displacement of
the mean at most \(e/6\), and bounding the differentiating linear
factor by \(4\exp(|y-(s,f(s))|^2/16)\). Split off the tail
\(\exp(-L^2/8)\) outside the radius-\(L\) ball. The remaining
integral charges the strip width \(|f(t)-at|\le B|t|\) and
\(\int\exp(-(t-s)^2/8)|t|dt\le8+6|s|\).
For \(V_Y-B_*\) the spectator proof above gives the same
reflection cancellation with \(|f-as|\le LB\) and the additional
\(w-a\) normal term at most \(2B\exp(-L^2/2)\).
The marginal normalization is below four. A common forcing bound is
\[
 \eta=10^4(L+1)\exp(-L^2/50)(B+e^{-2}\delta+e|p|).
\]

## Convert to the margins in (MG8)

The exterior graph at \(s\in[L/4,3L/4]\) projects to fitted tangent
increment \(t(s)=e(s+a f(s))/\sqrt{1+a^2}\) with \(t'(s)\ge.9e\).
At that fitted tangent the strip from the fitted line to the graph
has signed height \(h(s)=e(f(s)-as)/\sqrt{1+a^2}\). The strip lies in the
observed binary square and strictly beyond the old hard section.
Indeed for its endpoints the old tangent increment is at least
\(.9 e s\) by the angle guards, and the projection is affine on the
strip. Thus this entire strip contributes to the actual exterior
regret \(P\), regardless of unsorted transfers on the same fiber
outside the observed square. The Gaussian tangential and normal
densities exceed .3 on this strip, which lies in \(B_{1/3}\).
The exact priced binary contrast is at least
\(\min(1,|u|/e)/3\) as shown before (MG1). Use
\(\int_0^H\min(1,u/e)du\ge H^2/(2(e+H))\).
Since \(H=|h(s)|\le eL/4\) and \(L\ge128\),
\(e+H\le eL/2\). Hence for this ray
\[
 P\ge (.3)^2(.9e)\int_{L/4}^{3L/4}\frac{h(s)^2}{3eL}\,ds
       \ge\frac{e^2 E^2}{100L}.
\]
This is an unsigned bound, with no possible signed-mass cancellation.
It gives \(EL^{-5/2}\le10 e^{-1}L^{-2}\sqrt P\).

Also \(Q\le e^{-1}\) and (QJ6) give
\(\delta_{\rm in}\le2000e^{-1/2}\sqrt J\),
using the conversion constants in (MG1), and the exterior layer
bound gives \(\delta_{\rm out}\le\sqrt{18P}<5\sqrt P\).
In (RS2), \(L>10^{97}\), \(L<e^{-1}\) and \(\log(1/e)\le848\).
The factors \(\exp(-3L/80)\), \(\exp(-L^2/50)\), including
all the indicated polynomial prefactors, are bounded by \(e^{25}\)
times the corresponding relative roots.
Returning to the old graph coordinates multiplies the slope
oscillation by at most \(1.1\), by the fractional-linear
slope formula for rotation. Any old interval of length \(2e\)
in the seam collar projects to length at most \(2.1e\) in the
actual tie frame and thus takes at most two overlapping unit
windows (of radius one). The seam is within the central half of the
collar because \(2\Delta/e\ll L/2\). This proves (RS1).

Finally \(e^{-1}L^{-2}=32^2 e^{1/5}\). By \((x+y)^2\le2x^2+2y^2\)
and \((a+b+c)^2\le3(a^2+b^2+c^2)\), the seam cost is at most
\[
 \frac3{10}\,10^{14}32^4 e^{12/5}P+
          \frac9{10}e^{42}(J+P+|p|^2).
\]
On the stated range this costs less than half of
\(8\cdot10^{-6}e|p|^2+(2/5)J+10^{-11}(1-r)P\). The
\(P\) test uses \(e^{2/5}\le10^{-66}\).
This supplies relative seam absorption for all profiles under
the long collar assumptions. It leaves the high-profile rotation
gauge and the clock's unconditional entry as separate obligations.

## Clock and scope audit

Take the stated linear-regret clock \(L_1\le 10^{52}e\), the actual
balanced maximizer, and the right-contact derivative bound. Then
the linear-regret exterior result supplies price bound
\(\|\beta\|_2<10^{-5}e\), coarse mismatch \(<10^{-8}\), \(s_0\ge7\cdot
10^{11}\ell\), \(\ell\ge\sigma^{1/3}\ge(e/2)^{1/3}\), the three binary
cones outside \(8192\ell\), and the height \(|f_j(s_0)|<256\ell\).
Use the slope from (CB5), at most
\(.09/(1-.09^2/2)<.091\), to relate the actual tie frame to the old one.
The weighted long-collar lemma requires a binary ball of physical radius
\(d_{\mathrm{bin}}=e(8\cdot10^{93}+800(b+1))\).
Its first summand relative to \(s_0\) is at most \(2\cdot10^{82}e^{2/3}
\le2\cdot10^{-28}\), and its second is at most
\(3\cdot10^{-9}e^{1/15}\le3\cdot10^{-20}\).
Indeed use \(b+1\le2b\). Thus the ball is within \(s_0/100\) of the
crossing. The two incident labels fill this ball since conical confinement
holds outside \(8192\ell\), the crossing has normal depth less than
\(256\ell\), and the different rays have angle \(120^\circ\).
The weighted long-collar lemma also requires \(eb\le10^{-30}\);
here \(eb=e^{2/5}\le10^{-66}\). It hence gives the whole large observed
square at the same section from the clock and the right-contact derivative bound.

For (RS1), the sum of the relative remainders after the coordinate
change is bounded by \(10^{16}e^{-8}\exp(-L/40)\)
times \(\sqrt J+\sqrt P+|p|\): use the defect bounds and \(L<e^{-1}\)
and \(L>10^{97}\) in the two terms in (RS2).
This is smaller than \(e^{20}\) times that root sum. Even if the
entire seam debit is charged to \(P\), its leading part relative
to \((10^{-11}/2)(1-r)P\) is below
\(1.3\cdot10^{31} e^{2/5}\le1.3\cdot10^{-35}\).
The seam is charged to the translation, compact cut and unsigned binary regret reserves with the shifted pair prices of (MG8).

## Enlarged comparison radius and conclusion

For the common cuts take \(q=8s_0/5\). The clock provides
\(8\cdot10^{11}\sigma^{1/3}\le q<5\cdot10^{-26}\),
\(|p|\le768\ell<10^{-30}\), \(b_{\rm out}=q/4\ge3\sigma\),
and \(Q=q/e\le e^{-1}\). The original invocation of (MG2) and
(MG8) uses \(q=e^{1/3}\); the following substitutions check its
proof at this particular larger \(q\).

The compact bound is the one in the linear-regret exterior result
with its \(q^7/e\) budget in (MP3): its contribution is at least
\(J_{\rm ph}/2-10^{-7}e|p|^2\). The translation reserve (MP1)
uses \(|p|\le10^{-8}\) and is unchanged. For the low-profile (MR4)
calculation one only needs the original \(|p|\le e^{1/3}\) for its
coefficient estimates. At the present scale the same cutoff
\(L_{\rm tail}=\sqrt{2\log(10^{12}/e)}<43\) satisfies
\(|p|(6+2L_{\rm tail})<10^{-28}\) and \(\tau_{L_{\rm tail}}\le
10^{-12}e\). The shifted halfplane estimate (MR3) requires only
\(|a_j|\le |p|\le 1/100\). Also
\(\zeta\le e^{20}\le10^{-11}e\sigma\) and
\(576\exp[-(q/4)^2/(6e^2)]\le(1-r)/20\).
Thus the numerical bound (MR4), including its cubic price term,
holds with the stated \(|p|\) restriction and the same output
constants. In the high branch use the through-tangent-20 bound
from the linear-regret result. With its height bound and
\(\mathfrak g^2\le M_\circ/400\), it retains .048 \(kM_\circ\)
and a stronger \(L_{\rm out}\) reserve than is needed below.

The compact conversion pays even the larger \(300k\eta_{\rm in}^2\)
debit from (MG1). Indeed using
\(\eta_{\rm in}\le e^2 m/(2\pi)\), \(m\le3000 Q^{3/2}\sqrt{J_{\rm in}}\),
\(k\le e\) and \(J_{\rm ph}\ge e^2 J_{\rm in}/10\) gives
\[
 300k\eta_{\rm in}^2\le 7\cdot10^8 e^3Q^3 J_{\rm ph}
       =7\cdot10^8 q^3 J_{\rm ph}<J_{\rm ph}/100.
\]
There is no need to identify \(e^3Q^3\) with \(e\).

For exterior spectator terms use
\(\exp[-q^2/(32e^2)]\le e^{20}\).
The compact-to-outer and distinct-ray separations in (MG2)
hold with the present \(q\), as those are homogeneous geometric
inequalities. Pairs on the same ray with one endpoint outside the
observed seam window have tangent separation at least
\(\Delta=8e\sqrt{\log(1/e)}\), so their exponential factor is
\(\exp[-\Delta^2/(6e^2)]=e^{32/3}\le e^{10}\).
For the other separated pairs use \(q/16\) with
\(\exp[-q^2/(1536e^2)]\le e^{10}\). The latter follows from
\(q\ge8\cdot10^{11}(e/2)^{1/3}\) even with the \(12!\) tail
bound used in (MG2). The scalar core energy bound
\(e^2 C_e\mathscr R_{\rm in}\le 2.4\cdot10^7 Q^2 J_{\rm ph}\)
and hence the old cross estimates still hold. In particular
\(384 e^{10}L_{\rm out}\) fits within
\(10^{-11}(1-r)L_{\rm out}/4\), and
\(4\cdot10^6 e^{10}Q\sqrt{J_{\rm ph}L_{\rm out}}\) fits within
\(J_{\rm ph}/20+10^{-11}(1-r)L_{\rm out}/4\) by \(Q\le e^{-1}\).
These are the Young absorptions in (MG1).
Apply the sign-free seam proof (MG8) to the remaining near pairs
with the same constants, and absorb its debit by (RS1).
This proves, in either branch,
\[
 S_r(T)-S_r(A)
 \ge 4\cdot10^{-6}e|p|^2+\tfrac15 J_{\rm ph}
                    +\tfrac12\,10^{-11}(1-r)L_{\rm out}.
\]
The right side is strictly positive unless \(p=0\) and there are no
core or exterior transfers up to null sets. For the core this follows
from (QJ6), and for the exterior it follows from the positive priced
binary contrast at every nonzero depth.

Every balanced actual maximizer subject to the clock and the
right-contact derivative bound is therefore a centered simplex
if its fitted split has \(M_\circ\le12000|p|^2\). In the
complementary branch the profile size and finite height hypotheses
hold automatically, and the same conclusion follows if
\(\mathfrak g^2\le M_\circ/400\). This last rotation-gauge implication
and establishing the clock outside its current scope are separate
proof obligations. The comparison does not imply a new unrestricted
correlation interval.

## Dependencies

[Common sections (CB5)](THREE_CELL_NEAR_ONE_COMMON_BINARY_COLLARS.md)
· [Linear-regret exterior confinement and comparison](THREE_CELL_NEAR_ONE_LINEAR_REGRET_EXTERIOR.md)
· [Weighted compact cut (SL4)](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md)
· [Short-force transport](THREE_CELL_NEAR_ONE_FORCE_TRANSPORT_171.md)
· [Slope equation and Gaussian primitive (AF18)](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
· [Shifted binary terms and seam (MR3–MR5), (MG8)](THREE_CELL_NEAR_ONE_PRICED_MOVING_POSE_PINNING.md)
