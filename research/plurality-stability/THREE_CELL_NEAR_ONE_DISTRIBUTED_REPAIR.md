# Distributed volume correction along microscopic tripod arms

A compact change near the vertex can be balanced by two long, nearly
flat arms while keeping the central comparison tripod fixed. The
quadratic correction cost is \(O(L^{-3})\). The theorem assumes
actual graph representations on the two correction patches.

## Comparison with prescribed repair patches

Let \(A\) be a Gaussian planar maximizer with prescribed masses at
\(\rho=1-e^2/2\), and rescale it by \(e\) about \(x_0\in B_M\).
Write \(u\) for its ordinary label profile. Use one fixed oriented
regular tripod \(Y\) with apex at the origin of these coordinates.
Let \(R\ge1\), \(L\ge1200R\), and assume
\(3L e(1+M)\le1/100\). On two different rays, use coordinates
\((s,t)\) along and normal to the ray. Assume the actual profile
in each collar
\[
           C_j=\{L/2\le s\le5L/2,\ |t|\le L/4\}
\]
is the corresponding binary graph \(t=f_j(s)\), with the correct
incident labels, \(|f_j|\le H\le L/16\) and Lipschitz constant
at most \(\Lambda\). In particular \(H=\Lambda=0\) allows
the two exact-tripod collars.

Put \(m=|\{u\ne Y\}\cap B_R|\) and
\[
 b=\sup_{|x|\le R}\int_{B_R^c}G(x-y)1_{\{u\ne Y\}}(y)\,dy,
 \qquad
 \kappa_R=(8\cdot10^6 R^3)^{-1}.
\]
Here \(G\) is the standard planar Gaussian density. Set
\(\Lambda_*=\max(\Lambda,4H/L)\) and
\(\mathcal E_R=8Re|x_0|+14R^2e^2\).
There are nonnegative exterior terms \(\eta\le2e^{-L^2/162}\)
and \(Q_L\le\kappa_R/10\), specified below, such that
\[
 \begin{split}
 (\kappa_R-Q_L)m\ \le\ T,\qquad
 T={}&4b+\mathcal E_R+\frac{11\Lambda}{L}+\frac{18H}{L^2}\\
    &+3e\bigl(|x_0|+eH+(|x_0|+eL)\Lambda_*^2\bigr)
      +9\bigl(\eta+e^{-L^2/4}(H+e|x_0|)\bigr).
 \end{split}                                                    \tag{DR1}
\]
For \(m=0\) the assertion is automatic. This estimate uses no
physical remote flow and no score price. It matches all the Gaussian
masses exactly with the two strips.

For example, at the physical center \(x_0=0\), take \(R=5\),
\(L=6000\), and \(e\le10^{-8}\).
Exact collars and \(b\le10^{-13}\) imply \(m<1/2000\).
The same microscopic fit follows from
\(H\le10^{-8},\,\Lambda\le10^{-10},\,b\le5\cdot10^{-14}\)
with the graph hypotheses. The comparison can use \(M=0\)
in these centered examples.
The rank-two score theorem then gives a unique
adjusted triple tie near the fitted vertex.
[The fitted triple-tie theorem](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#a-unique-nondegenerate-tie-from-a-volume-neutral-fit)

### Exact mass matching on the arms

Replace the labels in \(B_R\) by \(Y\) and call the resulting
profile \(B\). Work with the normalized marginal density
\(w(x)=\phi_1(x_0+ex)/\phi_1(x_0)\), using planar densities.
On \(B_{3L}\) it lies between \(0.98\) and \(1.02\).
The central change has a signed mass error vector of sum zero,
with each component of magnitude at most \(1.02m\).
The two chosen rays form a tree on the labels, so use the
leaf labels to determine the two corrections.

Let \(h_L\ge0\) be the triangular profile on \([L,2L]\)
of integral one and height \(2/L\). On arm \(j\) change
\(f_j\) to \(f_j+g_j\) with \(g_j=\alpha_j h_L\).
The weighted signed area is
\(\int_L^{2L}\int_{f_j(s)}^{f_j(s)+g_j(s)} w(s,t)\,dt\,ds\),
with derivative in \(\alpha_j\) in \([.98,1.02]\).
The signs of the amplitudes can be chosen to correct the
two leaf masses. Exact amplitudes exist with
\[
         a_j=|\alpha_j|\le(21/20)m,\qquad
         \sum_j a_j\le (21/10)m .
\]
Indeed the trial amplitudes in this range change the required
amounts, and \(|g_j|\le2a_j/L\).
Since \(m\le\pi R^2\) and \(L\ge1200R\), every trial strip
fits inside \(s\in[L,2L], |t|\le L/8\).
The unweighted changed area on arm \(j\) is \(a_j\).
The two correction strips are at distance at least \(L\)
from each other and disjoint from \(B_R\).
The weighted areas are exactly proportional to the physical
Gaussian mass changes. These statements also hold for the
piecewise linear tents.

### Weighted binary graph cost

Normalize the physical pair density in noise coordinates by
\(e^2\phi_a(x_0)\), where \(a^2=1-e^2/4\) and \(\phi_a\)
is the planar Gaussian density of standard deviation \(a\).
Call the resulting kernel \(K_e\). In the arm coordinates it
factors into scalar kernels \(k_e^\eta\) and \(k_e^\xi\),
where \(\eta=x_0\cdot\tau_j\), \(\xi=x_0\cdot n_j\), and
\[
 k_e^v(t,t')=\phi(t-t')\frac{\phi_a(v+e(t+t')/2)}{\phi_a(v)}
\]
uses scalar densities in the ratio.
Its conditional coordinate has mean
\(\rho t-ev/2\) and standard deviation \(a\), with marginal
factor \(\phi(v+et)/\phi_a(v)\).
This marginal factor is at most \(1.02\) in the ranges
\(|t|\le3L\) used below.

For the unweighted binary cut, integrating in the normal
coordinates gives \(F(g(s)-g(s'))\), with
\(F(c)=\int\phi(h)|c+h|\,dh\). Since \(F''\le2\phi(0)\),
Cauchy–Schwarz on the interval joining \(s,s'\) gives
\(J_{\rm bin}(g)\le\phi(0)\|g'\|_2^2\).
For \(g_j=\alpha_j h_L\), \(\|g_j'\|_2^2=16a_j^2/L^3\).
The weighted comparison can preserve this scaling, even for
increments about a nonzero graph.

Extend \(f_j\) to the whole line by tapering its endpoint values
linearly to zero at \(L/4\) and \(3L\). Denote the extension by
\(f\) and put \(g=g_j\). Then
\(\|f'\|_2\le\sqrt{2L}\Lambda+\sqrt{6/L}H\) and
\(\operatorname{Lip}(f)\le\Lambda_*\).
For the normal binary costs use the exact threshold identity
\[
 C(u,v)=\tfrac12\big(D(u)+D(v)\big)
      +\int_{[\min(u,v),\max(u,v)]^2} k_e^\xi(t,t')\,dt\,dt' ,
 \qquad D(u)=C(u,u).
\]
It follows by expanding the two marginal masses and the two
threshold rectangles as in (P12).

The diagonal derivative is
\[
 D'(u)=2\frac{\phi(\xi+eu)}{\phi_a(\xi)}
                  \left[1-2\Phi\!\left(\frac{e(\xi+eu)}{2a}\right)\right].
\]
The sign is opposite to \(\xi+eu\).
Along any increment from \(f\) to \(f+g\), the portion with
positive change in \(D\) lies where
\(|\xi+eu|\le|\xi+ef|\).
Using the bounds on both marginal factors and \(a\ge\sqrt{7/8}\)
gives a diagonal cost at most \(e(|x_0|+eH)a_j\).
For \(x_0=0\) and \(f=0\), this cost is nonpositive.

For the remaining threshold integral, let \(d=f(s)-f(s')\)
and \(m_0=(f(s)+f(s'))/2\).
First shift its midpoint by
\(\Delta m_0=(g(s)+g(s'))/2\) while keeping interval length \(|d|\).
This changes only the scalar midpoint density in \(k_e^\xi\).
Its logarithmic derivative is at most \(2e(|x_0|+eL/8)\)
throughout the normal range \(|t|,|t'|\le L/8\).
Then change the length to \(|d+g(s)-g(s')|\).
The normal kernel is bounded by
\(P=\phi(0)\exp(e(1+M)L/4)\) there.
The increase from the length change is bounded by
\(P((g(s)-g(s'))^2+2|d||g(s)-g(s')|)\) using nested squares.
The midpoint change costs at most
\(2P e(|x_0|+eL/8)|\Delta m_0|d^2\).

In every nonzero increment pair at least one tangential
coordinate lies in \([L,2L]\). With \(z=s-s'\) and
\(\delta=e(1+M)\), the tangential factor is at most
\(e^{4\delta L}\phi(z)e^{\delta|z|}\).
The bound
\[
 P e^{4\delta L}\int z^2\phi(z)e^{\delta |z|}dz \le .42
\]
follows using \(\delta|z|\le.005z^2+50\delta^2\)
and \(3\delta L\le.01\).
Apply the translation difference inequality to the first
two length terms and \(|d|\le\Lambda_*|z|\) to the midpoint
term. The relative weighted binary cost is at most
\[
 .42\bigl(\|g'\|_2^2+2\|g'\|_2\|f'\|_2\bigr)
       +e\bigl(|x_0|+eH+(|x_0|+eL)\Lambda_*^2\bigr)a_j .
                                                               \tag{DR2}
\]
This derivation uses the exact weighted binary identity and
keeps the centered diagonal cancellation.
[The Gaussian threshold identity (P12)](THREE_CELL_NEAR_ONE.md#a-uniform-comparison-for-graph-deformations-away-from-the-vertex)

### Spectator, exterior and mixed interactions

For each arm let \(Y^{f_j}\) be the tripod with just that
extended graph. The corresponding change of the binary
halfplane is the same label transfer, since the extension
occurs on a positive ray away from the spectator.
Consequently the pair-score difference between the modified
tripod and modified halfplane references is exactly their
original pair-score difference. It comes from the spectator
wedge in \(s'<0\). Its section of pair indicator difference
is odd in \(t'\). A normal Gaussian convolution at mean zero
vanishes on each section and has derivative in the mean of
magnitude at most \(\sqrt{2/\pi}/a<1\).
The tangential conditional mass for \(s'<0\) has mean
\(\rho s-e\eta/2\) and is exponentially small for \(s\ge L\).
Including the marginal factors, the pair-score discrepancy
is at most \(2e^{-L^2/4}(|t|+e|x_0|)\) on the repair strip.
Integrating twice the regret therefore adds at most
\[
             4e^{-L^2/4}\left[(H+e|x_0|)a_j+a_j^2/L\right]
\]
on arm \(j\). There is no linear spectator contribution for
a centered flat reference and exact collar.

The central replacement \(B\) agrees with \(Y^{f_j}\)
throughout \(C_j\). Define \(\eta_j\) as the supremum of
\(\int K_e(x,y)1_{\{B\ne Y^{f_j}\}}(y)\,dy\) over
\(L\le s\le2L, |t|\le L/8\) on arm \(j\).
Only the exterior of that collar contributes. Its distance
from this strip is at least \(L/8\). The conditional Gaussian
shift in two dimensions has norm at most \(\delta\) from \(x\)
and standard deviation \(a\le1\), with marginal factor below
\(1.02\). Thus \(\eta=\max_j\eta_j\le2e^{-L^2/162}\).
This term costs at most \(4\eta\sum_j a_j\).
When the actual entire exterior is the reference tripod,
\(H=\Lambda=0\), \(B=Y\), and \(\eta=0\).

Apply the repairs after making the central replacement.
The two repair influences compare \(B\) to the reference
with its center already replaced, so this comparison has
no separate interaction with the original central defect.
The only remaining mixed repair term is bounded in absolute
value by \(4a_1 a_2 e^{-L^2/2}\exp(6\delta L)/(2\pi)
\le m^2e^{-L^2/2}\), using the distance between the two
strips and the midpoint ratio.
Combining (DR2), the spectator and collar estimates,
\(\|g_j'\|_2^2=16a_j^2/L^3\), and the amplitude bounds
gives the repair cost estimates in (DR1), with
\[
        Q_L=15/L^3+e^{-L^2/2}+9e^{-L^2/4}/L
                                    \le16/L^3\le\kappa_R/10 .
\]

### The central deficit and the comparison

The Gaussian gain of replacing \(u\) by \(Y\) on \(B_R\)
is at least \(\mathcal J(u_{\rm pin})-(\mathcal E_R+4b)m\),
where \(u_{\rm pin}\) is \(u\) inside \(B_R\) and \(Y\) outside.
This uses changed-area flattening before the exterior
pairing, so \(b\) is the ordinary Euclidean exterior interaction.
The polynomial pinned theorem gives
\(\mathcal J(u_{\rm pin})\ge\kappa_R m^2\).
Since the central change together with the two repairs is
exactly Gaussian volume preserving, maximality bounds its
total gain by zero. Subtract the repair costs to obtain
(DR1). The same comparison retains the upper bound
\(\mathcal J(u_{\rm pin})\le(100/81)T^2/\kappa_R\).
[Changed-area flattening](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#the-changed-area-gaussian-error)
[Polynomial pinned coercivity](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#polynomial-coercivity-by-neighboring-fibers)

Volume-adjusting deformations in local perimeter theory also use
independent interface patches. Here the exact Gaussian graph
identity gives the quadratic scaling with the patch length.
[Cicalese–Leonardi–Maggi, volume-fixing variations](https://arxiv.org/abs/1211.3698)


## Quantitative inputs to the near-one chart

The following example budgets make the remaining localization
requirements explicit. The noise scales \(R=5\), \(L=6000\)
in the microscopic comparison are distinct from the physical
cutoff radius in (R17).

| Stage | Sufficient input and consequence |
| --- | --- |
| Coarse localization | The coarse label distance \(10^{-8}\) suffices for the existing R17 and physical repair arguments. The terminating coarse test still needs to be evaluated on arbitrary maximizers. |
| Mesoscopic model and repair patches | At a centered window with \(e\le10^{-8}\), a tripod exterior interaction \(b\le5\cdot10^{-14}\), and two graph collars of heights at most \(10^{-8}\) and slopes at most \(10^{-10}\) in noise coordinates, suffice for (DR1) with \(R=5,L=6000\). The graph and fit hypotheses are still needed. |
| Mass correction | The two amplitudes are bounded by \(21m/20\) each. Exact weighted balance leaves no price term. The price-adjusted correction of (VN7) is a separate option when long microscopic collars are unavailable. |
| Microscopic tripod | The centered example gives mismatch \(<1/2000\). For a larger comparison radius, the pose-relative fit uses a fixed central disk and energy below \((73\,000\,000)^{-2}\) as a sufficient radius-five target, together with central occupancy to locate the apex. |
| Rank two | Mismatch \(1/2000\) on the radius-five noise disk, apex \(|p|\le1\), and \(e(1+M)\le10^{-6}\) suffice for a unique fitted triple tie with contrast singular value \(>3/8\). |
| Pose synchronization | Rank two gives local charts. Their common-axis alignment must reach the post-gauge tolerance of R17. An optional direct jet target on a radius-eleven window takes each error input at most \(10^{-21}\), giving angle error \(<5.2\cdot10^{-18}\) relative to its fitted pose. This estimate itself allows each window its own pose. |
| Confinement and final comparison | At physical cutoff radius nine, R17 requires slope and displacement at most \(2\cdot10^{-17}\), annular heights and slopes at most \(10^{-14}\), exterior aperture \(1/16\), and \(e\le10^{-18}\). Under these chart hypotheses the relative coefficient is at least \(1/512\). |

The unavailable step is a uniform mesoscopic-to-microscopic
estimate supplying the quantitative patch and exterior fits and
aligning their poses. The table gives no numerical unrestricted
near-one threshold.
[Pose-relative rigidity and apex control](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md)
[Conditional relative comparison (R17)](THREE_CELL_NEAR_ONE_WIDE_CHART.md)
[Directed scalar checks](check_three_cell_distributed_repair.py)
