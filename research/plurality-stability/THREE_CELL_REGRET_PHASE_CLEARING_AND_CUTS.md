# Phase clearing and common cuts from linear score regret

Let \(A\) be an actual balanced planar Gaussian noise-stability
maximizer at \(39/40\le r<1\). Fix a centered labeled simplex \(T\),
write \(e=\sqrt{2(1-r)}\) and \(\sigma=\sqrt{1-r^2}\), and use
the unit sector bisectors of \(T\) divided by \(\sqrt3\) as
linear scores \(c_i\). Put
\[
  \mathcal L(x)=(c_{T(x)}-c_{A(x)})\cdot x,\qquad
  L_1=\int\mathcal L\,d\gamma_2,\qquad
  \ell=L_1^{1/3}+\sigma\sqrt{24\log(1/\sigma)} .
\]
The integrand is nonnegative by the definition of the
reference simplex.

For \(\ell\le1\), the nonnegative signed cut residual
\(\mathcal E=(1-S_r(A))-\sum_e J_e(A)\) of (NCW2),
with the same cutoff scale \(\ell\), satisfies
\[
           \mathcal E/\sigma\le 110\ell .                   \tag{LR1}
\]
In particular set \(R=5\cdot10^6\ell\).
If \(B_{3R}(p)\subset B_{1/2}\) and
\(\operatorname{dist}(B_{3R}(p),T_i)>\ell\), then the
strict winner \(i\) is absent from \(B_R(p)\).
This is exact phase clearing at the cube root of the
linear-regret scale, without the global
\(\sqrt{\gamma_2(A\ne T)}\) term of (NCW2).

When \(\ell\le10^{-14}\), this also gives simultaneous regular
cuts across all three binary ray corridors in the same simplex
frame, with no microscopic chart hypothesis. In the corridor
\[
        2\cdot10^{12}\ell\le s\le4\cdot10^{12}\ell,\qquad
                        |t|\le w,\quad w=4R+2\ell ,
                                                               \tag{LR2}
\]
there is a common longitudinal position in each half of the
tangent interval where each ray has exactly one active
crossing. At each of these positions the associated centered
triangle meets the interface in one crossing of every pair
tag. The three boundary crossings belong to a single interface
component inside that triangle.

## Separate the conditional normal and tangent cutoffs

Use the notation of (NCW2) with the three reference rays.
For one ray separating \(i,j\), write \(x=(s,t)\) in tangent
and normal coordinates, with normal from \(i\) to \(j\).
The midpoint cutoff is
\(\alpha(M_s)\zeta(M_t)\).
Here \(\alpha\) is zero below \(2\ell\), one above \(3\ell\),
and \(\zeta\) is even, equal to one for \(|t|\le\ell/2\)
and zero for \(|t|\ge\ell\); its Lipschitz constant is
\(2/\ell\).
Conditional on \(X=x\), the displacement
\(W=Y-X\) equals \(-(1-r)x+\sigma Z\).
The signed conditional test factors into
\[
     \mathbb E[\alpha(s+W_s/2)]
                      \mathbb E[\zeta(t+W_t/2)\operatorname{sgn}W_t].
\]
The difference of the tests at \(A\) and \(T\) pairs this
quantity with
\(f_{ij}=(1_{A_i}-1_{A_j})-(1_{T_i}-1_{T_j})\).
The sum of the three absolute pair changes is four at
each mismatch point and zero elsewhere.

If \(s\le\ell\), the conditional midpoint tangent mean is
at most \(\ell\) and its standard deviation is \(\sigma/2\).
The first factor is at most \(\exp(-2\ell^2/\sigma^2)\).
For \(s>\ell\), the reference label must be one of \(i,j\).
At a transfer between these labels, \(\mathcal L(x)=|t|\).
At a transfer to the spectator,
\(\mathcal L(x)=\sqrt3s/2+|t|/2\).
In both cases \(|t|\le2\mathcal L(x)\).

If additionally \(|t|\le\ell/4\), the second factor has
absolute value at most
\[
           \sigma|t|+2\exp[-\ell^2/(8\sigma^2)] .
\]
Indeed the unweighted conditional sign mean is bounded
by \(\sigma|t|\), and the midpoint leaves the constant
part of the even cutoff with at most the displayed Gaussian
tail. If \(|t|>\ell/4\), freeze the cutoff at \(t\) and use
its Lipschitz bound to get
\[
  \left|\mathbb E[\zeta(t+W_t/2)\operatorname{sgn}W_t]\right|
   \le \sigma|t|+\frac{\sigma^2|t|}{\ell}+\frac{\sigma}{\ell}
   \le \frac{12\sigma}{\ell^2}\mathcal L(x).
\]
Here \(\sigma\le\ell\le1\) and
\(1<4|t|/\ell\le8\mathcal L(x)/\ell\).
Multiplying by the pair changes and summing proves
\[
       \left|\sum_e(J_e(A)-J_e(T))\right|
       \le \frac{48\sigma L_1}{\ell^2}
                   +12\exp[-\ell^2/(8\sigma^2)] .
\]
The reference residual in (NCW2) is at most
\(24\ell e+2\exp[-\ell^2/(2e^2)]\).
Maximality and \(e\le2\sigma\) now imply
\[
  \mathcal E/\sigma
      \le48\ell+\frac{48L_1}{\ell^2}
                    +\frac{14}{\sigma}\exp[-\ell^2/(8\sigma^2)] .
\]
The last exponential is at most \(\sigma^3\)
and \(L_1\le\ell^3\). This proves (LR1).

## Clear the phases and select a common collar

The linear regret on an actual label-\(i\) point satisfies
\(\mathcal L(x)\ge\operatorname{dist}(x,T_i)/2\).
In fact the two inequalities defining \(T_i\) have unit
inward normals and each has dot product \(\sqrt3/2\) with
its bisector. Move in that bisector direction by
\(2\mathcal L(x)/\sqrt3\) to reach \(T_i\).
Consequently in \(B_{3R}(p)\) at distance more than
\(\ell\) from \(T_i\) the actual mass of \(i\) is at most
\(2L_1/\ell\le2\ell^2\).
The local raw cut of that label is at most \(2\mathcal E\).
Indeed the two signed cutoffs incident to \(i\) vanish
on this convex ball, so an \(i\)-disagreement with both
endpoints there has residual at least \(1/2\).
The mass bound and \(N_r^i(A;B_{3R}(p))\le220\sigma\ell\)
satisfy (NCW1) for \(R=5\cdot10^6\ell\).
This gives exact phase clearing.

In the corridor (LR2) the spectator is absent, since its
reference sector lies in the opposite tangent half-plane,
and its distance to any collar point is at least \(s\).
The same is true within a \(3\sigma/10\) buffer.
The lateral sides have their respective pure incident
labels by phase clearing, since \(w>3R+\ell\).
All of these observations lie well inside \(B_{1/2-3R}\)
under the stated \(\ell\) guard.

At a regular reverse crossing of an \(s\)-section, let
\(n\) be the actual normal into \(i\), and \(n_{\rm ref}\)
the reference normal from \(i\) to \(j\). Reverse means
\(n\cdot n_{\rm ref}\ge0\). Put
\(v=(n+n_{\rm ref})/|n+n_{\rm ref}|\).
Both scalar products with \(v\) are at least \(1/\sqrt2\).
In the two balls of radius \(\sigma/200\) centered at
\(q\pm(\sigma/40)v\), the actual labels are \(i\) on the
positive side and \(j\) on the negative side.
For this use (LC1): the linear part of the actual pair
contrast is at least
\[
       \frac{r^2}{25}\left(\frac1{40\sqrt2}-\frac1{200}\right)
\]
in magnitude with the indicated sign. Its Taylor error
is at most \(r^2(3/100)^2/2\), using the universal
Hessian bound \(4r^2\phi(1)/\sigma^2<r^2/\sigma^2\).
The linear margin exceeds that error, and the spectator
is absent.

For the conditional Gaussian pair between these two balls,
the reference normal displacement is positive when the
first endpoint belongs to the actual \(j\) side.
Hence its signed residual, in either endpoint order, is
at least \(1/2\): the matching cutoff contributes with
the wrong sign, and either other tag contributes at most
\(1/2\). The joint Gaussian density for these pairs is
greater than \(1/(64\sigma^2)\). Indeed the endpoints
are within distance \(.03\sigma\) of the tie, in
\(B_{1/2}\), and \(|Y-rX|\le .16\sigma\).
Both orders together charge more than
\(\sigma^2/(2\cdot10^{10})\) to \(\mathcal E\).

For each ray choose a maximal \(\sigma/16\)-separated
set of reverse section positions. The tests have disjoint
supports because each extends longitudinally by at most
\(.03\sigma\) on either side. The chosen positions cover
the reverse set by intervals of total length at most
\[
           2.5\cdot10^9\,\mathcal E/\sigma
                         \le 2.75\cdot10^{11}\ell
\]
on each ray. Summing over the three rays leaves a regular
position free of reverse crossings in each half of (LR2).
The positive signed crossing number forced by the pure
lateral labels is one. Therefore there is exactly one
crossing per ray on each selected section. On the other
portions of the three triangle sides the prescribed pure
labels follow from phase clearing, as those points lie
at least \(w\) from the respective ray and at least
\(\sqrt3s/2\) from either of the other rays.
The incidence parity argument in (BCN2) then places the
three boundary crossings on the same interior component.

## Scope of the phase and exterior comparisons

The improved dependence is relative to the signed
cutoff bound (NCW2), which uses \(\sqrt{\gamma_2(A\ne T)}\).
The earlier pointwise phase-depth test (QCG3) already
uses a cube root of a rounded partition's linear regret,
on its own local density and radius guards. The estimate
here acts on the actual maximizing partition and controls
its signed cut residual. This control is what yields the
common cuts without requiring (BP1).

For example, if an existing balanced rounded clock \(B\)
obeys \(L_1(B)\le8400E_B\) and \(d(A,B)\le\Delta\), then
\[
 L_1(A)\le8400E_B+
          \Delta\left(\sqrt{2\log(1/\Delta)}
                         +\frac1{\sqrt{2\log(1/\Delta)}}\right)
\]
for \(0<\Delta<1\), with the last term zero at \(\Delta=0\).
Indeed the score change at a differing point is at most
\(|x|\). Bound its integral on a set of mass \(\Delta\)
by the radial Gaussian tail at radius
\(\sqrt{2\log(1/\Delta)}\).
On the range \(10^{-368}<e\le10^{-172}\) where the
refined clock estimate gives \(E_B\le10^{48}e\) and
\(\Delta\le5\cdot10^{13}e\), this gives \(L_1(A)\le10^{52}e\).
If choosing the rotation by the actual centroid overlap,
this regret only decreases, since that rotation directly
minimizes the linear score regret.

Within the cleared bounded collar, any normal column
restricted to its ray tube has mass-matching threshold
of absolute height at most \(w\). For \(s\ge8w\) that
tube is conical with aperture at most \(1/8\). Therefore
this portion has exactly the geometric and height inputs
of the slope-free exterior comparison (XS23) whenever
\(w\le1/(16D)\) there. The statement clears the spectator
and controls the profile without a column slope condition.
It does not give the needed exterior support to infinity,
or a separated transition from an arbitrary compact core.
In particular the two transverse cuts give exact
single crossings of the actual walls, but do not place
those crossings on the reference rays or make a
defect-free annulus. Also the constant in \(R\) can be
too large for the compact-core support radius even when
the exponents coincide.

## Dependencies

[Balanced island clearing and signed midpoint residual (NCW1)–(NCW2)](THREE_CELL_LOCAL_PHASE_CLEARING.md)
· [Unconditional local binary gradient bound (LC1)](THREE_CELL_LOCAL_CURVATURE_FROM_STABILITY.md)
· [Common crosscut parity (BCN2)](THREE_CELL_BINARY_COLLAR_NETWORK.md)
· [Earlier signed phase-depth test (QCG3)](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_177.md)
· [Refined clock bounds (QCG4)](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_172.md)
· [Slope-free mass-profile comparison (XS23)](THREE_CELL_THIN_EXTERIOR_SCHUR.md)
