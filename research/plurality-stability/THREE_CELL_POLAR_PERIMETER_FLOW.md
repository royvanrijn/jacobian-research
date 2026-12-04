# Gaussian cluster perimeter with prescribed circular masses

Planar cluster perimeter admits a pointwise lower bound in terms of
the radial derivatives of the three circular masses. The bound is
sharp for a broad class of locally absolutely continuous profiles.
It gives the exact leading near-one value of the full angular
optimization for the [fixed aligned-arc obstruction](THREE_CELL_HIGH_RATE_ANGULAR_MODE_OBSTRUCTION.md).

## Polar flux and a perimeter lower bound

Let \(p_i(r)\) be the mass fraction of label \(i\) on the circle
of radius \(r>0\). Assume \(p:(0,\infty)\to\Delta_3\) is locally
absolutely continuous. Put \(b_i=2\pi r p_i'(r)\) and write
\[
 P_\gamma(A)=\tfrac12\sum_i P_\gamma(A_i),\qquad
 w(r)=\frac{e^{-r^2/2}}{2\pi}.
\]
For \(b\in\mathbf1^\perp\), define the three-cut cost
\[
 F(b)=\min_{\substack{v_1-v_3=b_1,\ v_2-v_1=b_2\\
                      v_3-v_2=b_3}}
                         \sum_{j=1}^3\sqrt{1+v_j^2}.
\]
The cost of a path centered at label \(i\), with other labels \(j,k\),
is \(G_i(b)=\sqrt{4+b_j^2}+\sqrt{4+b_k^2}\).
Define \(H(p,b)\) by the number of positive entries of \(p\):
\[
 H(p,b)=
 \begin{cases}
 0,&\text{one positive entry},\\
 \sqrt{4+b_i^2},&\text{two positive entries, one indexed by }i,\\
 \min\{F(b),G_1(b),G_2(b),G_3(b)\},&\text{three positive entries}.
 \end{cases}
\]
On a.e. radius where a mass is zero its derivative is zero.
In particular the binary expression is independent of the choice of
the active index \(i\). For any ordinary planar partition \(A\)
with profile \(p\),
\[
                       P_\gamma(A)\ge\int_0^\infty w(r)H(p(r),b(r))\,dr .
                                                        \tag{PF1}
\]

Work on a compact annulus away from the origin. A finite Gaussian
perimeter partition there is a Euclidean finite perimeter partition.
Its reduced interfaces are counted once in \(P_\gamma(A)\); a.e.
boundary point is shared by two labels. Orient each interface from
one label \(i\) to its neighbor \(j\) and denote the outer normal of
\(i\) by \(\nu\). At a noncritical intersection with a circle put
\(v=-\nu\cdot e_r/|\nu\cdot e_\theta|\). The coarea factor for the
radius is \(|\nu\cdot e_\theta|\). Thus the contribution per
intersection to the perimeter density before multiplying by \(w(r)\)
is \(\sqrt{1+v^2}\).
The spherical version of Vol'pert slicing identifies these
intersections with the jumps of the circular partition at almost
every radius. It applies on annuli by localizing each finite
perimeter set. The part with \(\nu\cdot e_\theta=0\) projects
onto a radial null set by the rectifiable area formula.
[Cagnetti, Perugini and Stöger, Theorem 3.7 and the coarea formula preceding it](https://link.springer.com/article/10.1007/s00526-020-01786-6)

Testing Gauss–Green on label \(i\) with
\(\eta(r)e_r/r\) gives the radial pushforward formula
\[
 2\pi\,Dp_i
 =r_\#\bigl(r^{-1}e_r\cdot D1_{A_i}\bigr).
\]
Here \(r_\#\) denotes pushforward by the radius. Coarea on
the noncritical part and the null projection of the critical part
give that the signed sum of the \(v\)'s incident to label \(i\)
is \(2\pi r p_i'=b_i\) for almost every \(r\); an edge from \(i\)
to \(j\) contributes \(v\) at \(i\) and \(-v\) at \(j\). This
argument permits arbitrary locally finite perimeter interfaces
and discards only nonnegative critical perimeter.

At a radius where all three labels are present, the cyclic word
of the labels gives a connected multigraph on the three labels.
Each vertex has even degree as the circular word enters and
leaves it the same number of times. If all three edge types are
present, orient by \(1\to2\to3\to1\), and sum the signed \(v\)'s
of each type into \(v_j\). Minkowski's inequality bounds the
cost of a type with \(n_j\) edges below by
\(\sqrt{n_j^2+v_j^2}\ge\sqrt{1+v_j^2}\). The incidence constraints
are precisely those of \(F(b)\). If one edge type is missing,
the two remaining types form a path. Each must occur at least twice,
by the even degrees at the two leaves. Minkowski's inequality at
the leaves gives \(G_i(b)\). For two active labels the two-color
word has at least two boundaries and the same inequality gives the
binary cost. Exhausting the annuli proves (PF1).

## When consecutive arcs attain the bound

Suppose \(F(b)\le\min_i G_i(b)\) almost everywhere that all three
labels are positive, and the integral in (PF1) is finite. A partition
into consecutive arcs, with the same cyclic order across radii,
attains (PF1). Indeed write the three endpoints as
\[
 \theta_0=\varphi,\qquad
 \theta_1=\varphi+2\pi p_1,\qquad
 \theta_2=\varphi+2\pi(p_1+p_2)
\]
on the real line modulo \(2\pi\). Their scaled velocities are a
particular solution of the constraints of \(F\) plus the common
velocity \(r\varphi'\). On three-label radii choose \(r\varphi'\)
to minimize the sum of the three costs. The minimizer is unique,
measurable in \(b\), and between the negatives of the largest
and smallest of the three particular velocities. On two-label
radii a duplicated endpoint is counted once. Choose \(r\varphi'\)
so the two distinct velocities have opposite signs and equal
magnitude \(|b_i|/2\), giving the binary optimum. On one-label
radii choose zero.

Dividing by \(r\) gives a locally integrable \(\varphi'\), so
these choices define one phase across all radii. The endpoint
graphs are locally absolutely continuous and have nonzero radial
tangent almost everywhere relative to their length. An annular
partition bounded by the graphs has locally finite perimeter.
At coincident endpoints the derivatives agree a.e. on the
coincidence set, and circular slicing counts each genuine
boundary once. Thus the constructed partition has the stated
density without a singular radial contribution. The origin adds
no perimeter, by cutting out \(B_\epsilon\) and using the upper
bound \(2\pi\epsilon\) on its additional Euclidean boundary length.

An explicit sufficient condition is
\(\sum b_i^2-\max_i b_i^2\le7\). The mean-zero solution for the
three velocities has squared norm \(\sum b_i^2/3\), so Jensen
gives \(F(b)\le\sqrt{9+\sum b_i^2}\). Each path cost is at least
\(\sqrt{16+\max_i b_i^2}\). Indeed the sum of the absolute leaf
fluxes dominates every vertex flux, and Minkowski applies to its
two edges.

For the equal-pair profiles \(p=(x,(1-x)/2,(1-x)/2)\), write
\(u=\pi r x'(r)\). On \(0<x<1\), the possible velocities in the
triangle are \(v-u,v,v+u\), so convexity and evenness give
\(F=1+2\sqrt{1+u^2}\). The smallest path cost is
\(2\sqrt{4+u^2}\), achieved by centering at label 1.
The triangle is cheaper exactly when \(|u|\le\sqrt{105}/4\).
The corresponding consecutive arcs may be chosen at each radius as
\([-\pi x,\pi x],\ [\pi x,\pi],\ [-\pi,-\pi x]\).
Where \(x=0\) they give two rays, and where \(x=1\) there is one
phase. The sharp leading density for this class is therefore
\[
 \min_{A:p_A=p}P_\gamma(A)=\int_0^\infty w(r)
 \begin{cases}
 2,& x=0,\\
 1+2\sqrt{1+(\pi r x')^2},&0<x<1,\\
 0,&x=1
 \end{cases}\,dr
 \quad\text{if }\ \pi r|x'|\le\sqrt{105}/4\ \text{a.e.}           \tag{PF2}
\]
The pointwise four-cut density is also realizable at any prescribed
\(x,x'\) by placing label 1 in two opposite equal arcs and labels
2 and 3 between them. The perimeter lower bound (PF1) itself does
not charge the cost of switching between these layouts.

## Exact leading stability over all realizations of a profile

For any realizable profile \(p\) with finite infimal perimeter
\(P_{\min}(p)\), let \(S^*_\rho(p)\) be the supremum of stability
of ordinary planar partitions with that profile. Then
\[
 \lim_{\rho\uparrow1}
 \frac{1-S^*_\rho(p)}{\sqrt{1-\rho}}=\frac{2}{\sqrt\pi}P_{\min}(p).
                                                         \tag{PF3}
\]
The same lower bound holds as a liminf for any sequence of
ordinary competitors whose width profiles converge to \(p\)
in radial \(L^1\). If the liminf is finite, restrict to a
sequence with bounded rescaled disagreement. The compactness and
sharp Gaussian perimeter liminf in (P2)–(P3) give a subsequential
planar \(L^1(\gamma)\) limit. The map taking indicators to
circular widths is a conditional expectation and hence \(L^1\)
contractive. The limit therefore has profile \(p\). This proves
the lower bound, including for near-optimizers in (PF3).
The fixed-competitor OU perimeter formula applied to finite
perimeter realizations approaching \(P_{\min}\) gives the upper
bound. The constants agree since \(e=\sqrt{2(1-\rho)}\) in
(P2)–(P3). [Moving-partition compactness and liminf](THREE_CELL_NEAR_ONE.md#compactness-and-the-sharp-perimeter-lower-bound)
· [Fixed-competitor OU perimeter limit](GAUSSIAN_FIXED_PARTITION_CONTACT_BOUNDS.md#each-fixed-shape-has-finitely-many-positive-contacts)

For the fixed profile of (FM1), on \([R,10R]\) we have
\(u=\pi R/(2.7r)\), where \(R=1/1000\). On the balance-repair
interval \([1,2]\) we have \(|u|\le 2\pi\alpha<214\pi R^2\);
thus (PF2) is exact. Put \(c=\pi/2.7\). From (PF2), dropping
the nonnegative cost on the balance-repair interval gives
\[
 2\pi\bigl(P_{\min}(p)-P_\gamma(T)\bigr)
 \ge -R+2e^{-(10R)^2/2}R\int_1^{10}
                         \bigl(\sqrt{1+c^2/z^2}-1\bigr)\,dz
 > R/20.
\]
For the last inequality, use
\(\sqrt{1+y}\ge1+y/2-y^2/8\) for \(y\ge0\). The transition
integral with factor 2 is at least
\(0.9c^2-(1-10^{-3})c^4/12\).
Using \(\pi^2>49/5\), \(\pi^4<100\) and the elementary lower
bound on \(e^{-(10R)^2/2}\) gives a coefficient greater than
\(21/20\). Hence the exact fully compatible optimum for
this profile has
\[
 \lim_{\rho\uparrow1}\frac{S_\rho(T)-S^*_\rho(p)}{\sqrt{1-\rho}}
     =\frac{2}{\sqrt\pi}\bigl(P_{\min}(p)-P_\gamma(T)\bigr)
     > \frac{R}{20\pi^{3/2}}.                                \tag{PF4}
\]
The liminf part of (PF3) also gives a uniform loss of at least
\(R\sqrt{1-\rho}/(40\pi^{3/2})\) in a fixed radial \(L^1\)
neighborhood of this profile for all sufficiently high
correlations. Otherwise one could choose a counterexample
sequence with distances tending to zero and \(\rho\to1\),
contradicting (PF4). The neighborhood and correlation threshold
given by this compactness argument are qualitative.
