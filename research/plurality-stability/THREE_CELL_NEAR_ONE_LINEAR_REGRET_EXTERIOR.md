# Confinement and short height entry from linear regret

The linear-regret clock bounds both the depth of a wrong winner
in a finite Gaussian window and the adjusted prices needed
to propagate pure exterior seeds. A separate two-scale binary
energy comparison reduces the finite normal-height test to
physical tangent 20. These two steps supply the exterior
geometry of a fitted-pose comparison under the stated clock
and right-contact hypotheses. The
[relative seam comparison](THREE_CELL_NEAR_ONE_RELATIVE_SEAM.md)
uses this geometry to close the low-profile right-contact branch
under the clock. The fitted rotation gauge remains open in the
high-profile branch.

## Entry theorem

Let \(A\) be an actual ordinary balanced planar maximizer at
\(e=\sqrt{2(1-r)}\) with \(10^{-368}\le e\le 10^{-165}\).
Use a centered labeled reference simplex \(T_0\) and its linear
regret \(L_1\) from (LR1). Assume \(L_1\le 10^{52}e\). This clock is a hypothesis
at the larger noise lengths in this statement.
The following geometric and self-term comparisons do not
establish an extension of the unconditional near-one interval.
Put
\[
 \ell=\max\{L_1^{1/3}+\sigma\sqrt{24\log(1/\sigma)},\ \sigma^{1/3}\}.
\]
Then every defect exterior to \(8192\ell\) belongs to one of the
three outgoing cones of aperture \(1/17\), with just the two
incident labels. Moreover any transfer in such a cone within
\(B_{20.1}\) has unsigned normal depth less than \(1/2000\).
At \(|x|\le1/4\), the actual winning label always has linear
score regret less than \(256\ell\).

If in addition \(S'_r(A)\le S'_r(T_0)\), (CB4)–(CB5) give
three common binary graph collars at \(s_0\in[K\ell,2K\ell]\)
with \(K=7\cdot10^{11}\) and \(\alpha=.09\). Use
\(q=8s_0/5\) and make the three fitted sections at the observed
old tangent cuts \(t_j=s_0\). The fitted reference \(T+p\)
has \(|p|\le768\ell\) and rotation angle of absolute value
less than \(4\cdot10^{-10}\) from \(T_0\). The support and
incidence conditions of (MG2) hold in the fitted pose at
this section radius. Its sorted outer profiles satisfy the shortened height
guard below, with no finite height test past tangent 20. The collars contain the full observed seam window of half-length
\(8e\sqrt{\log(1/e)}\).

### Price and phase density

If \(T_0(x)=i\) and \(A(x)=j\ne i\), the positive linear
regret is the distance from \(x\) to their full pair line.
The set within distance \(u\) of the three full pair lines
has Gaussian mass at most \(6\phi(0)u\). For all \(u>0\),
\[
 d(A,T_0)\le 6\phi(0)u+L_1/u .
\]
At \(u=10^{-40}\), this is below \(3\cdot10^{-40}\).
The centered price bound follows from (CF3)–(CF4) directly:
\(\lambda=\sqrt{d(A,T_0)}+e<2\cdot10^{-20}\).
Use \(P=4\cdot10^5\), \(K_{\rm test}=2\cdot10^7\) and the
same tail correction \(819200\exp(-800)\) in (CF4).
The difference of the normalized first variations for
each of the two repair fields is below \(10^{-11}\).
The same inverse volume norm \(2\cdot10^5\) and stationarity
give \(\|\beta\|_2<10^{-5}e<e/500\).
This use of the signed cut estimate needs only the given
maximality and the coarse-aligned volume inverse.

For \(|x_0|\le12\), (DP2) gives the phase density
\(1/16384\) on every physical test ball with radius
\(4e\le a\le10^{-16}\), also for any winning label at
a tie. For \(12\le |x_0|\le21\), the argument of
[weighted exterior seeds](THREE_CELL_WEIGHTED_EXTERIOR_SEED.md)
gives the same density for \(4e\le a\le5\cdot10^{-4}\)
with the prices just estimated. Here are the affected constants.
On the replacement disk the marginal ratio is at most two,
as \(21a\le.0105\). The midpoint density \(\phi_{a_0}^{(2)}(x_0)\)
is below \(10^{-30}\). The correcting parameter remains below
\(1.2\cdot10^6\pi(5\cdot10^{-4})^2\,10^{-30}<10^{-12}\).
The distance to the repair supports is greater than .8,
with widened conditional drift at most \(2e^2(21+1)\).
The proof of the weighted part of (VN7), which retains the
local density factor, therefore gives the same
\(1.5\cdot10^{23}e^3\phi_{a_0}^{(2)}(x_0)m^2\)
for a replacement of noise-coordinate area \(m\).

In the phase recurrence the additional priced and repair
contribution has size at most \(.001eV\), where \(V\)
is the phase area in noise coordinates. Indeed the
first price term is \(4\sqrt2\|\beta\|_2 V\), and the
repair term uses \(e^2V\le\pi(5\cdot10^{-4})^2\).
This is below \(\min(V,\sqrt V)/3600\), using
\(e\sqrt V\le\sqrt\pi(5\cdot10^{-4})\) when \(V\ge1\).
For normalized jumps of size at most five, the midpoint
weight is at least .989, since its physical relative
shift is at most \(5\cdot10^{-4}+2.5e\).
Thus the numerical coefficient in (DP1) remains greater
than .83, as \(.989(1-\exp(-25/2)-1/(2\pi))>.83\).
For all jumps the upper bound \(2\exp(|z|/10)\) remains
valid by the exact midpoint exponent. The original
edge-cut integral bound and the seed \(V(4)\ge1/8\)
now give (DP2) through the larger physical test radius.

### Depth and the global cone

At a point \(x_0\), let \(i=T_0(x_0)\), and let \(j\) be
a winning label other than \(i\). Include ties as in
the phase-density estimate. Write
\(\delta=(c_i-c_j)\cdot x_0>0\).
On \(A_j\cap B_a(x_0)\) the linear regret is at least
\((c_i-c_j)\cdot x\ge\delta-a\), regardless of the labels
of \(T_0\) elsewhere on the disk. If the disk density
is bounded below by \(c\), phase density implies
\[
                   L_1\ge(\delta-a)c\,a^2/16384.
\]
At \(|x_0|\le1/4\), apply this with
\(a=\min(\delta/2,10^{-16})\) and \(c=1/10\).
Whenever \(\delta\ge256\ell\), the test radius is at
least \(4e\). In the first branch the right side is at
least \(\delta^3/(1310720)>L_1\). In the second
it is at least \(10^{-49}/16384>L_1\).
Hence all such winners have depth less than \(256\ell\).

For \(1/4\le |x_0|\le12\), choose \(a=10^{-16}\) and
\(c=10^{-33}\). For \(12\le |x_0|\le20.05\), choose
\(a=1/4000\) and \(c=10^{-89}\).
Each comparison rules out \(\delta\ge 1/2000\)
using \(L_1\le10^{-113}\). The second density bound
uses \(|x|\le20.051\) on the disk. The same density bound is valid up to \(20.1\), since the
actual test disk lies inside \(B_{20.101}\) and
\(20.101^2/2<202.1<88(2.3)\). Use \(\log 10>2.3\)
and \(2\pi<7\).

A point exterior to all aperture-\(1/17\) ray cones
has pair depth at least \(|x_0|/\sqrt{290}>|x_0|/18\)
relative to every competing label. The same lower
bound holds for a spectator competitor in a ray cone,
because its sector is in the opposite tangent half-plane.
Thus the preceding tests exclude all such winners at
\(8192\ell\le|x_0|\le20.1\). For unbounded confinement
use the compact rolling seeds from (CF5).
For a direction outside the cones and \(69/4\le s\le173/10\),
the full closed radius-\(1.01\) ball around \(s v\)
lies within \(B_{18.31}\) at reference depth greater
than \(1/2000\). The latter follows from
\((69/4)/\sqrt{290}-1.01>1/2000\).
The seeds are therefore pure. Iterate (CF5), using
\(\operatorname{osc}\beta<e/200\), and note that
the radial intervals overlap their consecutive dilations.
This gives unbounded agreement off the cones. Apply (EG0) with \(R=20\) and aperture \(1/17\). Its exterior
conical confinement and absence of a foreign label on
\([10,20]\) have just been shown. The centered price bound
\(\|\beta\|_2<10^{-5}e\) gives the needed oscillation
\(\operatorname{osc}\beta<10^{-4}\sigma\), and the same two
central correcting fields have the required inverse volume
bound. Thus all three unbounded cones are binary. The
conclusions about the original labels hold up to null sets.

### The fitted sections and height cap

For the common collars use \(K=7\cdot10^{11}\) and
\(\alpha=9/100\) in (CB5). Their half-width exceeds the
seam scale \(8e\sqrt{\log(1/e)}\), since
\(\alpha\sigma^{11/12}/(30e)\) dominates
\(8\sqrt{\log(1/e)}\) on this noise range.
The outer bounds on \(s_0,\ell\) place the crossings
in \(B_{1/4}\). The just-proved depth test at a
tie, applied to the incident label opposite the
reference sign, gives \(|f_j(s_0)|<256\ell\).
Consequently (MG3) yields \(|p|\le768\ell\) and
\(|\tan\vartheta|\le256/K<4\cdot10^{-10}\).
Pure incident labels fill the remainder of the observed
normal window (up to \(q/8\)), by the depth estimate
and the cone incidence on this bounded region.

Take \(q=8s_0/5\). The geometric transfers from changing
the reference are confined to the same outgoing cones
as in (MG3), and its wider \(1/8\) cones contain all
transfers in the old \(1/17\) cones. For old normal depth
at most \(1/16\) of old tangent, the new projection
satisfies \(s'\ge(\cos\vartheta-|\sin\vartheta|/16)t\)
relative to the Gaussian origin. An exterior transfer
with \(s'\le20\) has \(|x|<20.1\). Its new depth is
less than \(1/2000+20.1|\vartheta|+|p|<.00051\),
including a transfer due only to changing the reference.
This also bounds the mass-matching sorted normal
height. For \(e\ge10^{-368}\), use \(d_0=e^2/2\),
\(\log 10<2.303\) and \(\log 2<.7\) in
\(D=1+\sqrt{2\log(10^6/d_0)}\) to obtain \(D<60\).
Thus \(.00051<1/(16D)\).

For the shifted exterior self terms, the absolute tangent
support starts at \(b=q/4\) in the Gaussian-origin
frame: the new relative tangent is at least \(q/2\),
and \(|p|\le q/4\). Since \(q\ge 8\cdot10^{11}\sigma^{1/3}\),
one has \(3\sigma<b<1\). The separation parameters satisfy
\[
  \exp(-b^2/(6e^2))<e^{20},\qquad
  \zeta=\exp(-(1+r)^2b^2/(2\sigma^2))<e^{20}.
\]
For example, apply \(\exp(-x)\le 16!/x^{16}\) to
\(x=b^2/(6e^2)\), using \(\sigma\ge e/2\) and thus
\(x>10^{21}e^{-4/3}\). This verifies both scalar
separation guards of (MR5). The same estimate applies
to the spectator factor with exponent \(q^2/(32e^2)\).

With this radius \(q\), the compact comparison (MP3) has
an explicit curvature budget. Write \(Q=q/e\) and
\(T_0^{\rm cut}=4\sqrt{\log(1/e)}\).
One has \(L=Q+T_0^{\rm cut}/2\le1.001 Q\),
\(\eta\le.501e^2\), and
\[
 q \le 2.25\cdot10^{12} (10^{52}e)^{1/3}
 \quad\Longrightarrow\quad
 1.3\cdot10^{11}\eta^3 L^5Q^2
       \le1.66\cdot10^{10} q^7/e < .012.
\]
For the other terms, \(q<5\cdot10^{-26}\), \(|p|<10^{-30}\),
\(A_0+B_0\le q^2\), and \(\exp(-(T_0^{
m cut})^2/4)=e^4\).
The remaining losses in the coefficient of \(J\) in (MP3)
have sum less than \(10^{-8}\). The two terms linear in
\(|p|\sqrt J\) have coefficients at most
\(1.2\cdot10^6\sqrt{eq}\log(1/e)\) and
\(10^6 q^{7/2}/\sqrt e\), respectively.
For the second use \(m\le3000 Q^{3/2}\sqrt J\) by (QJ6).
Young's inequality pays \(J/8\) and at most
\[
 4e^2\left[1.44\cdot10^{12} e q\log^2(1/e)+10^{12}q^7/e
ight]|p|^2
       <10^{-7}e|p|^2
\]
after changing to the physical normalization. The compact
coefficient still exceeds one half.

The compact bounds do not pay the same-arrow debit. The
force estimates from a binary collar yield absolute
slope-oscillation controls. Absorption in (MG8) instead
requires a bound relative to the translation, profile, or
compact reserves of this same candidate.

## A high-profile self comparison through tangent 20

Use the three shifted binary exterior rays, prices, and
profile notation of (MR5). Keep its two scalar separation
guards, its exact label balance, its core supported in
\(B_1(0)\), and \(M_\circ\ge10000|p|^2\).
Use \(10^{-368}\le e\le10^{-165}\), \(|p|\le10^{-30}\),
and impose the height guard
\[
                |h_j(s)|\le 1/(16D)\qquad(b\le s\le20).
\]
The gauge residual \(\mathfrak g\) is as in (MG2).
The following proof estimates the **binary self terms**,
with spectator and seam interactions still to be compared.

The reduction uses the normal supporting inequality (XS25) to
test both the inner profile and the outward tangent drift at the
same time. First extend (XS25) to \(|b|\le\sigma/4\) with the
same coefficient \(k_*=19/20\).
Put \(F(x)=2\Phi(x)-1\), \(a=2\phi(0)\), and \(c=(1+r)/a\).
If \(h\) is the half-width of a centered interval of Gaussian
mass \(u\ge0\), then \(h\ge u/a\). The derivative formula for
\(q_\sigma\) in (XS25) gives \(q_\sigma'(u)\ge F(cu/\sigma)\).
For \(0\le z\le1/2\), the conjugate of this lower primitive at
slope \(z\) is \((\sigma/c)\int_0^z F^{-1}(t)\,dt\). Indeed
integrating by parts at the unique maximizing \(u\) gives that
integral of the inverse derivative. The primitive provides a
lower bound on \(q_\sigma(u)\), and enlarging its domain to
\(u\ge0\) only enlarges the conjugate.

Since \(F(x)\ge a(x-x^3/6)\) on \(x\ge0\) and \(F(.7)>.5\),
one has \(F^{-1}(z)\le1.4z\) for \(0\le z\le.5\), using
\(a>.78\) and \(1-.7^2/6\) in the preceding lower bound.
Substituting this into \(F^{-1}(z)\le z/a+F^{-1}(z)^3/6\)
gives \(F^{-1}(z)\le z/a+.458z^3\).
Consequently the conjugate is at most \(1.047\sigma z^2/4\).
For this, factor the integrated upper bound as
\(\sigma z^2[1+.229az^2]/[2(1+r)]\) and use \(a<.8\),
\(z\le.5\), \(r> .999\). Taking \(z=2k_* |b|/\sigma\le.475\)
and allowing either sign proves the extended supporting bound, since
\(1.047 k_*<1\).

Work in centered normal coordinates before applying (MR3).
Let \(\chi,\psi\) be the cosine-sine cutoffs of (XS20), now with
\(R_0=10\), and use
\[
 u_j=\chi m_j,\quad w_j=\psi m_j,\quad
 v_j=\lambda d_0(I-P)^{-1}u_j,\quad \lambda=8/5,
 \qquad
 V_\chi=\sum_j\|u_j\|_2^2,\quad V_\psi=\sum_j\|w_j\|_2^2.
\]
Write \(M=V_\chi+V_\psi=M_\circ\).
Here \(m_j=m_{0,j}\), \(|m_j|\le1/2\), and \(P\) is the same odd
OU operator as in (XS26). Denote by \(\widetilde p(s,t)\) its
nonnegative jump density on the positive half-line, and put
\[
 \kappa(s,t)=1_{\{s,t>0,\ |s-t|\le D\sigma\}}
                       \frac{\widetilde p(s,t)}{p_r(s,t)} .
\]
Then \(0\le \kappa\le1\). Extend \(v_j\) oddly and the
positive-tangent profiles by zero. Bars on scalar profiles
mean the average of their two values at \(s,t\).

In the supporting bound, test the original increment
\(m_j(s)-m_j(t)\) with
\[
 b_j(s,t)=\bar\chi\,\kappa(s,t)(v_j(s)-v_j(t))
       +.24\sigma\,\bar\psi\,(w_j(s)+w_j(t))\operatorname{sgn}(s-t).
\]
The bound on the close jumps of \(v_j\) from the resolvent proof
of (XS26) is \(.053\sigma\): it used
\(\|u_j\|_\infty\le1/(40D)\), \(k=d_0/\sigma\le10^{-4}\), and
\(\lambda(2d_0+1.3D\sigma)/(40D)\).
As \(\bar\chi^2+\bar\psi^2\le1\), this gives
\(|b_j|\le \sqrt{.053^2+.24^2}\,\sigma<\sigma/4\).
Extend the jump part by zero where its \(\kappa\) vanishes.
The pointwise square bound for \(b_j\) uses the same
Cauchy--Schwarz inequality. After integration of the supporting
lower bound on the kinetic term it costs at most
\[
 \frac{k_*}{\sigma}\sum_j\mathcal E(v_j,v_j)
             +2k_*(.24)^2\sigma V_\psi .
\]
Here \(\kappa^2\le\kappa\) gives the inner estimate, and
\(\iint p_r(s,t)(w_j(s)+w_j(t))^2dsdt\le4\|w_j\|_2^2\)
gives the outer one. The second term is at most \(.219k V_\psi\).

For cutoffs write \(C(f)=\sum_j C_f(m_j)\), in the notation of
(XS20). Then
\[
 \sqrt{C(\chi)}\le \frac{1.573 e}{R_0}\sqrt{V_\psi}
                        +\frac{3.5e^2}{R_0^2}\sqrt M,\qquad
 \sqrt{C(\psi)}\le \frac{1.573 e}{R_0}\sqrt{V_\chi}
                        +\frac{3.5e^2}{R_0^2}\sqrt M .
\]
Indeed for \(f=\chi,\psi\), and \(g\) the complementary cutoff,
\(|f'|\le c_0 g\) and \(\operatorname{Lip}(g)\le c_0=\pi/(2R_0)\),
so \(|f(s)-f(t)|\le c_0|s-t|g(t)+(c_0^2/2)|s-t|^2\).
For \(t\le4R_0\) in the profile support the conditional second
and fourth moments of \(s-t\) are less than \(1.00001e^2\) and
\(4e^4\). For \(t>4R_0\), any cutoff change costs conditional
probability at most \(\exp(-R_0^2/(2e^2))\le e^4/R_0^4\).
Apply Minkowski in the direct sum of the three pair spaces.
The constants use \((\pi/2)\sqrt{1.00001}<1.573\) and
\((\pi/2)^2+1<3.5\).

The inner linear term uses (XS26), with
\(\bar\chi(m_j(s)-m_j(t))=u_j(s)-u_j(t)
                 -(\chi(s)-\chi(t))\overline m_j\).
The last part costs at most
\[
  6.8k\sqrt{V_\chi V_\psi}/R_0
                       +16k e\sqrt{V_\chi M}/R_0^2
\]
by Cauchy--Schwarz using the \(C(\chi)\) bound and
\(\sum_j\mathcal E(v_j,v_j)\le\lambda^2 d_0 V_\chi\).
The retained jump term is
\(2k_*\lambda(1-1/500-1/11520)k V_\chi\), as in (XS26).
Its omission bounds still apply: the inner support is in
\([b,2R_0]\) with drift below \(\sigma\), and the reflected
kernel satisfies the scalar separation guards of (MR5).
The odd resolvent square has the coefficient at most \(.61\)
on \(V_\chi\). In the high branch, set
\(B=|p|^2+\eta^2\), and let \(\mathfrak g\) be its permitted
rotation residual. The projected first mode has the budget
\(.4 V_\chi+84B+6\mathfrak g^2+10^{-6}M\)
from (MR5) and its gauge estimate. Its tail Gaussian moments
at \(R_0=10\) still obey \(30G_0+4G_2<10^{-6}\), since
\(G_0\le\phi(R_0)/R_0\) and \(G_2=R_0\phi(R_0)+G_0\).
The dual energy bound attenuates the excess first-mode
terms by \(1-1/(1+r+r^2)\le2/3\).
Thus the net inner linear term and inner square before
the commutator retain more than
\[
  1.55 kV_\chi-137 kB-10k\mathfrak g^2-3\cdot10^{-6}kM .
\]
The numerical coefficient follows from
\(k_*[2\lambda(1-1/500-1/11520)-.61\lambda^2]>1.55\),
and the error coefficients from
\(k_*\lambda^2(2/3)\cdot84<137\) and
\(k_*\lambda^2(2/3)\cdot6<10\).

For the outer linear term, use
\(\bar\psi(m_j(s)-m_j(t))=w_j(s)-w_j(t)
                -(\psi(s)-\psi(t))\overline m_j\).
The main term is \(k_*(.24)\) times
\[
 \iint p_r(s,t)\operatorname{sgn}(s-t)(w_j(s)^2-w_j(t)^2)\,dsdt
 =2\int [2\Phi(d_0s/\sigma)-1] w_j(s)^2\,d\gamma_1(s).
\]
On \(s\ge R_0\), the bracket is at least \(.39eR_0\).
Use its monotonicity and integrate the normal density up to
\(d_0R_0/\sigma=eR_0/(2a_0)\), which lies below \(10^{-50}\).
The outer coefficient is therefore at least \(.353kR_0\),
using \(e/k=2a_0\ge1.99\).
The cutoff term costs at most
\(k_*(.24)\cdot2\sqrt{V_\psi C(\psi)}\).
Use Cauchy--Schwarz, the \((w_j(s)+w_j(t))^2\)
bound used for the square, and
\(\overline m_j^{\,2}\le(m_j(s)^2+m_j(t)^2)/2\).
The resulting cost is at most
\(1.45 k\sqrt{V_\chi V_\psi}/R_0
             +4 k e\sqrt{V_\psi M}/R_0^2\).

The two commutators thus cost at most
\[
 \frac{8.25k}{R_0}\sqrt{V_\chi V_\psi}+10^{-6}kM
             \le.11kV_\chi+1.547kV_\psi+10^{-6}kM .
\]
The diagonal cost on \(V_\chi\) is at most \(1.02 kV_\chi\)
by the original small-height estimate of (XS16).
On \(V_\psi\) use the all-height constant \(4/\pi\) from
(XS14). The centered scalar deficit, summed over the three
rays, is consequently at least
\[
 .419kM-137k(|p|^2+\eta^2)-10k\mathfrak g^2 .
\]
Indeed the respective margins before the tiny \(M\) loss are
\(1.55-.11-1.02=.42\) and
\(.353R_0-.219-1.547-4/\pi>.49\).
The density shift in (MR3) preserves a coefficient of at least
\(.40kM\). With \(L_{\rm tail}=\sqrt{2\log(10^{12}/e)}<43\)
one has \(|p|(6+2L_{\rm tail})<10^{-28}\),
\(2\Phi(-L_{\rm tail})\le10^{-12}e\), and
\(\theta>.99\). The loss term of (MR3) is less than \(.01kM\),
using \(e/k=2a_0\le2\).
The unchanged shifted Schur mixture, weight \(1/5\), leaves
\(.06 kM-(4/5)137k(|p|^2+\eta^2)-8k\mathfrak g^2\)
and \(d_0 L_{\rm out}/5\) in the scalar comparison.
Absorb the translation debit by \(M\ge10000|p|^2\) and
double for two labels. The original cubic price correction
costs less than \(.01kM\). Consequently
\[
 \sum_j{\cal D}^\beta_j
 \ \ge\ \frac{2d_0}{5}L_{a,\mathrm{out}}
       +.088 kM -220 k\eta^2-16k\mathfrak g^2 .
\]
This follows from \(2(.06-.8\cdot137/10000)-.01>.088\).
In particular \(\mathfrak g^2\le M/400\) leaves a
positive \( .048kM\); the bound retains the original
(MR5) constants in the exact rotation gauge. No bound
on the height beyond tangent 20 was used.

## Dependencies and scalar checks

[Phase density (DP2)](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md)
· [Signed cut price bound and seed propagation (CF3)–(CF5)](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Weighted exterior repair and phase density](THREE_CELL_WEIGHTED_EXTERIOR_SEED.md)
· [Far spectator removal (EG0)](THREE_CELL_EXTERIOR_BINARY_GRAPH_PROPAGATION.md)
· [Common cuts (CB4)–(CB5)](THREE_CELL_NEAR_ONE_COMMON_BINARY_COLLARS.md)
· [Compact pinning and fitted seam (MP3), (MG2)–(MG8)](THREE_CELL_NEAR_ONE_PRICED_MOVING_POSE_PINNING.md)
· [Binary supporting inequality and odd resolvent (XS20)–(XS26)](THREE_CELL_THIN_EXTERIOR_SCHUR.md).

The new rational bounds can be replayed with Python's exact
fractions. They check the depth, compact remainder, and
shortened binary comparison constants. The Gaussian estimates
above justify using these constants in the proof.

~~~python
from fractions import Fraction as Q

def ten(k):
    return Q(10) ** k

assert Q(256)**3 > 1310720
assert Q(20101, 1000)**2 / 2 < 88 * Q(23, 10)
assert Q(1, 4000)**3 * ten(-89) / 16384 > ten(-113)
assert Q(1, 2000) + Q("20.1") * Q("4e-10") + ten(-30) < Q(".00051")
assert 2 * (742 * Q("2.303") + Q(".7")) < 59**2
assert Q(".00051") < Q(1, 16 * 60)
assert Q("1.66e10") * Q("2.25")**7 * ten(-15) * Q("2.2") < Q(".012")
assert Q(".78") * Q(".7") * (1 - Q(".7")**2 / 6) > Q(".5")
assert Q(".78") * (1 - Q(".7")**2 / 6) * Q("1.4") > 1
assert Q("1.047") * Q(".95") < 1
assert Q(".053")**2 + Q(".24")**2 < Q(1, 16)
assert 4 * Q(".95") * Q(".24")**2 < Q(".219")
assert Q(".95") * Q(".24") * 2 * Q(".39") * Q("1.99") > Q(".353")
assert Q("8.25")**2 / (100 * 4 * Q(".11")) < Q("1.547")
assert Q(".353") * 10 - Q(".219") - Q("1.547") - 4/Q("3.14") > Q(".49")
assert 2 * (Q(".06") - Q(".8")*137/10000) - Q(".01") > Q(".088")
~~~
