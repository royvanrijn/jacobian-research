# Direct quantitative mesoscopic fitting

At mesoscopic scales, nearly minimizing the Euclidean Gaussian cut forces an
ordinary three-label configuration to fit a constant, an affine halfplane, or
a translated and rotated regular tripod. The constants below give a direct
bound on the window size and the kernel length. The argument extracts a
boundary trace with at most three jumps and then uses nonlocal coercivity.
It uses no rounding of a fractional partition inside the comparison disk.

Write \(G_\delta(x)=(2\pi\delta^2)^{-1}\exp(-|x|^2/(2\delta^2))\). For an
ordinary configuration \(f\), use the ordered, normalized cut
\[
 J_\delta(f;B)=\frac1\delta\iint
  1_{\{x\in B\text{ or }y\in B\}}G_\delta(x-y)1_{\{f(x)\ne f(y)\}}\,dx\,dy.
\]
A configuration is \(\eta\)-minimal on \(B_K\) if replacing it on any
measurable subset of \(B_K\) lowers the cut by at most \(\eta\).
There is no volume restriction in this Euclidean statement. For
replacements with bounded support, we use the integrable signed difference
of the ordered cuts, even for reference configurations of infinite cut.

## Explicit fit (MF1)

Set \(K=2053\). Given \(0<\epsilon\le1\), put
\[
 \lambda=\frac{\epsilon^2}{2\cdot10^{20}},\qquad
 w=\frac{\lambda^2}{10^8},\qquad
 t=\frac{\lambda}{10^{11}}.
\]
Suppose \(f\) is \(\eta\)-minimal on \(B_K\), with
\[
 \eta\le\lambda,\qquad 0<\delta\le\frac{\lambda^{5/2}}{10^{22}}.
\]
Then there is a constant label, a binary affine halfplane, or a regular
tripod, with labels \(Y\), for which
\[
 |\{f\ne Y\}\cap B_1|<\epsilon.
 \tag{MF1}
\]
The result at observation radius \(b>0\) has comparison radius \(Kb\),
tolerance \(\eta\le b\lambda\), length \(\delta\le b\lambda^{5/2}/10^{22}\), and area
error \(<\epsilon b^2\), by dilation.

### Smoothing and sharp upper bounds on variation

Write \(c_0=\sqrt{2/\pi}\). Filling \(B_b\) by each constant phase and
averaging leaves expected disagreement \(2/3\) on each pair crossing the
disk. The directional translation bound for \(1_{B_b}\), integrated against
the Gaussian, gives
\[
 J_\delta(f;B_b)\le c_0(4\pi/3)b+\eta
 \quad (b\le K).
 \tag{MF2}
\]
In fact the integral of the symmetric difference of a disk and its
translation by \(\delta z\) is bounded by
\(\delta\int_{\partial B_b}|z\cdot\nu|\,d\mathcal H^1\). This follows by
slicing parallel to \(z\).

Use one-hot vectors for the labels, and use half the coordinate \(L^1\)
norm as the distance between label vectors. Let
\(\zeta(x)=(5/\pi)(1-|x|^2)_+^4\), \(u=\zeta_t*f\), and
\(P_t(B)=\frac12\sum_i\int_B|\nabla u_i|\). Then, for \(1\le b\le2049\),
\[
 \begin{split}
 c_0 P_t(B_b)
 &\le J_\delta(f;B_{b+2t})+4000\pi b^2\delta^2/t^3,\\
 \int_{B_b}\tfrac12\sum_i|f_i-u_i|&\le 1000(b+2)t .
 \end{split}
 \tag{MF3}
\]
For the first inequality test the midpoint difference
\((u(x+\delta z/2)-u(x-\delta z/2))/\delta\), integrate its label norm
over \(B_b\) and \(z\sim G_1\), and apply Jensen to \(\zeta_t\) when
\(|\delta z|\le2t\). The displaced points for \(f\) are in \(B_{b+2t}\).
The other differences cost at most
\(\pi b^2\delta^{-1}\exp(-2t^2/\delta^2)\).
Symmetric Taylor expansion about \(x\) has pointwise remainder at most
\(\delta^2 |z|^3 \|D_{z/|z|}^3\zeta\|_1/(24t^3)\) in each coordinate.
The derivative norm is at most \(1680\), by differentiating
\((1-|x|^2)^4\) on the unit disk, and \(\mathbb E|z|^3<4\).
The full linear term integrates to \(c_0 P_t(B_b)\).
For this tail \(e^{-x}\le2/x^2\) suffices for the stated tail estimates.

For the second inequality, \(\zeta\le17G_1\) and
\(|\nabla\zeta|\le150G_1\) on their support, and \(\int\nabla\zeta=0\).
Thus the distance from \(f\) to \(u_\delta=\zeta_\delta*f\) on a disk
is at most \(17\delta\) times the cut on that disk. The integral of the
half sum of the gradient lengths of \(u_\delta\) on a disk is at most
\(150\) times its \(f\)-cut. Insert \(u_\delta\) and \(\zeta_t*u_\delta\)
between \(f\) and \(u\). The gradient bound controls the middle difference
on shortest translation segments, and Jensen controls the last difference.
This gives a bound \((34\delta+150t)J_\delta(f;B_{b+1})\).
Use \(J_\delta(f;B_{b+1})\le5(b+2)\) from (MF2).
In particular, the first error in (MF3) is below \(\lambda\), the second
is below \(3\cdot10^6t\), and \(P_t(B_{2049})<9000\).

### Find a good boundary trace

On almost every circle of radius \(r\), let \(V(r)\) be the integral of the
half sum of absolute tangential derivatives of \(u\), let \(U(r)\) be the
integral of the label distance \(d(f,u)\), and let \(H(r)\) be the integral
of the half sum of absolute radial derivatives in \(B_{r+2w}\setminus
B_r\). Write \(W(r)=\int_{B_{r+2w}\setminus B_r}d(f,u)\) and set
\(\gamma=1/200\). On each interval \([a,b]\subset[2,2048]\)
of length at least 100,
\[
 \frac1{b-a}\int_a^b
 \left(V(r)+\frac{U(r)/\gamma+H(r)+W(r)/(4w)}{\lambda}\right)dr
 \ \le\ \frac{P_t(B_b)}{b-a}+0.001 .
 \tag{MF4}
\]
Polar integration bounds the integrals of \(V,U,H,W\) by
\(P_t(B_b)\), \(3\cdot10^6t\), \(18000w\), and
\(6\cdot10^6wt\), respectively. The last two estimates use that a
point can lie in the moving shell for at most \(2w\) radii.
The additive contribution is bounded by
\((6.015\cdot10^6t+180w)/\lambda\).

On a circle for which the expression in (MF4) is at most 5,
choose a step trace \(a_r\) agreeing with the label of \(u_i\ge1-\gamma\)
where such a label exists. Consecutive different confident labels
consume at least \(1-2\gamma=0.99\) of the half-sum of tangential
variation. Thus the trace has at most \(\lfloor V(r)/0.99\rfloor\) jumps.
To construct it, take the cyclically ordered runs of confident labels
and put one jump in each neutral gap between distinct runs. Continuity
separates the confident sets for different labels, and the variation
bound makes the number of such runs finite. If all confident points
have one label, or there are none, take a constant trace.
Pointwise, \(d(u,a_r)\le d(f,u)/\gamma\). At a confident point \(a_r\)
is an argmax. At a neutral point \(d(f,u)\ge\gamma\).
Extend the trace radially in \(B_{r+2w}\setminus B_r\). Integrating
the radial derivatives of \(u\), allowing a factor 2 for the
arc-length ratio, shows that the extended trace differs from \(f\)
in the shell by area at most
\[
 W(r)+4w(U(r)/\gamma+H(r))\le20 w\lambda .
 \tag{MF5}
\]

First apply (MF4) on \([128,2048]\). Equations (MF2) and (MF3) give a
circle with criterion below 4.9, hence at most four jumps. Such a trace
admits a piecewise straight filling of disk perimeter at most \(3.85r\),
where perimeter counts each interface once. Zero or two jumps use a
constant or chord and three jumps can be filled by three radii. For four
jumps there are two cyclic patterns, \(ABAB\) and \(ABAC\).
For \(ABAB\), cut off the two arcs of whichever label has total arc
length at most \(\pi r\). For \(ABAC\), if either \(B\) or \(C\)
has arc angle at most \(3\pi/4\), cut both off by chords. The total is
at most \((2+\sqrt{2+\sqrt2})r<3.85r\). Otherwise the two \(A\) arcs
have total angle less than \(\pi/2\). Cut these off with two chords.
In the remaining region, split \(B\) from \(C\) with the segment
joining two of the cap vertices, one on each cap: choose the endpoint
of the first cap adjacent to \(B\) and the endpoint of the second cap
adjacent to \(C\). In cyclic order the boundary arcs of the remaining
convex region connect as cap, \(B\), cap, \(C\). The chosen diagonal
puts \(B\) and \(C\) on different sides. Its length is at most \(2r\),
giving total length at most \((2+\pi/2)r\).

Let \(v\) be the filling with the radial step continuation outside
\(B_r\). For a comparison radius \(s\in[r,r+w]\), replace \(f\) inside
\(B_s\) by \(v\). In the touched-cut estimate for this competitor, the
only change relative to \(J_\delta(v;B_s)\) comes from pairs crossing
\(B_s\) whose exterior endpoint belongs to \(\{f\ne v\}\).
For pairs with exterior endpoint in the shell, integrate over \(s\)
before the pair variables. The length of comparison radii crossed
by the pair is at most \(|x-y|\). After averaging and using (MF5), the
error is at most \(2\mathbb E|Z|\,(21\lambda)\), where \(Z\sim G_1\).
The farther exterior has separation at least \(w\).
For \(v\) itself, directional slicing for displacements of length at
most \(w\) bounds \(J_\delta(v;B_s)\) by \(c_0\) times its perimeter in
\(B_{s+w}\), plus the far tail. To see the coefficient, integrate the
crossings of each interface by translated straight segments. All such
segments with an endpoint in \(B_s\) are in \(B_{s+w}\), and the
expectation of the projected length is \(\delta c_0\).
Using \(e^{-x}\le24/x^4\), the two tails together are at most
\[
 4\pi K^2\delta^{-1}e^{-w^2/(2\delta^2)}
 \le1536\pi K^2\delta^7/w^8 <\lambda .
\]
The radial continuations add at most \(8w\) in length. Monotonicity of
\(J_\delta(f;B_s)\) in \(s\) and \(\eta\)-minimality now give
\[
 J_\delta(f;B_r)\le c_0(3.85r+8w)+70\lambda.
\]
By (MF3), \(P_t(B_{r-2t})\le3.85r+100\lambda\). Apply (MF4) again,
on \([2,r-2t]\). Its average is below 3.95, because \(r\ge128\).
This gives a new radius, denoted \(r\) below, with at most three jumps
and the shell bound (MF5). In particular \(\,2\le r\le2048\).

### Pin the configuration outside a favorable radius

For a zero-jump trace take a global constant \(v\). For a two-jump trace
take the global affine binary partition through the chord. For three
jumps, take the minimizer \(p\) of the sum of distances to the three
jump points. If each angle of the triangle is less than \(120^\circ\),
this minimizer is interior and the segments from it meet at
\(120^\circ\). Indeed, projection into the convex triangle cannot
increase the sum, a nonvertex on an edge admits inward descent, and
at each vertex the inward derivatives have a negative direction
precisely when that angle is less than \(120^\circ\). At an interior
minimizer the three unit vectors sum to zero. Extend the segments as
rays to obtain the global model \(v\).
If the angle at a vertex is at least \(120^\circ\), instead let \(v\)
outside \(B_r\) be the radial continuation of the trace. In this case
the two arcs adjacent to that vertex span at most \(120^\circ\)
together, by the inscribed angle theorem. Thus outside \(B_r\) the
two labels on those arcs lie in \(H^+=\{x:n\cdot x\ge r/2\}\) for
some unit \(n\), and the remaining label is constant in \(H^-\).

In the halfplane and interior-tripod cases the trace of the global
model on radii in \([r,r+2w]\) moves little relative to the radial
continuation. From an endpoint on \(\partial B_r\), a supporting ray
points outward, with a nonnegative radial component. The extra ray
length before reaching radius \(r+2w\) is at most
\(\sqrt{4rw+4w^2}\). The endpoint distance from radial continuation is
at most this plus \(2w\), below \(4\sqrt{rw}\). On each such circle
the arc swept by this endpoint has length at most \(8\sqrt{rw}\),
by the arc to chord bound and monotone angular motion along a straight
ray. The same argument applies to each outward half of the chord.
Integrating the at most three swept arcs over the shell, and using
(MF5), gives
\[
 |\{f\ne v\}\cap(B_{r+2w}\setminus B_r)|
 \le21w\lambda+48w\sqrt{K w}\le22w\lambda .
 \tag{MF6}
\]
It also holds for the constant and degenerate cases.

For \(s\in[r,r+w]\) let \(U_s\) equal \(f\) inside \(B_s\) and \(v\)
outside. Every gain from an interior replacement in \(U_s\) differs
from its gain for \(f\) by at most
\[
 \frac4\delta\int_{B_s\times B_s^c}G_\delta(x-y)
            1_{\{f(y)\ne v(y)\}}\,dx\,dy .
\]
The factor 4 comes from the ordered pairs and the dot product of two
label changes, whose absolute value is at most 2. Average this bound
over \(s\) as in the previous filling argument, now using (MF6).
The shell contributes at most \(4\mathbb E|Z|\,(22\lambda)<132\lambda\).
The exterior tail is bounded by \(\lambda\) as before.
Choose \(s\) for which the bound is no larger than this average.
Every compact replacement in \(B_s\) then gains at most \(200\lambda\)
for \(U_s\), including the original minimality error.

### Convert the gain bound into area closeness

For the tripod take the comparison configuration \(v\) itself. The
pinned-tripod theorem (QJ6) in
[quantitative junction rigidity](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md),
after translating to the apex and dilating by \(\delta^{-1}\), bounds
the gain from below by \(m^2/[8\cdot10^6(s+|p|)^3]\), where \(m\)
is the mismatch area in \(B_s\). In the dilation the normalized cut
is \(\delta\) times the unit-kernel cut, the area is multiplied by
\(\delta^{-2}\), and the radius by \(\delta^{-1}\); the factors of
\(\delta\) cancel. Since \(s+|p|<4100\), we have \(m^2<2\cdot10^{20}\lambda\).

For the other cases, the following one-sided comparison suffices.
Suppose \(H^+\) is an affine halfspace and \(D\subset H^-\cap B_s\).
The gain of removing \(D\) from the binary set \(H^+\cup D\) is at least
\[
 \frac{|D|^2}{20000 s^3}.
 \tag{MF7}
\]
To see this, work first in unit kernel coordinates. On normal
fibers let \(q(a)\) denote the added length on the fiber with
tangential coordinate \(a\). The length of the symmetric difference
of any two shifted fibers is at least the absolute difference of
their signed lengths relative to the reference halfline. Integrating
the normal shifts bounds the cut excess below by
\(\iint\phi(a-b)[F(q(a)-q(b))-F(0)]\,da\,db\), where
\(F(c)=\mathbb E|c+Z_1|\), \(Z_1\sim N(0,1)\).
Since \(F''=2\phi\), this excess is at least
\(\phi(1)\phi(1/2)\) times the QJ7 energy
\(\iint_{|a-b|\le1/2}\Psi(q(a)-q(b))\,da\,db\) with
\(\Psi(z)=|z|\min(|z|,1)\). For \(|z|\le1\) this uses Taylor's
integral remainder, and for \(|z|\ge1\) it uses convexity and the
value at 1. The support and bound of \(q\) in unit coordinates
are \([-s/\delta,s/\delta]\) and \(2s/\delta\), after choosing
the tangential origin at the disk center's projection.
Apply QJ7 with constant \(861(s/\delta)^3\) to \((\int q)^2\).
Use \(\phi(1)\phi(1/2)>1/20\), and undo the dilation as in QJ6.

If \(U_s\) has a default label throughout \(H^-\setminus B_s\), let
\(D\) be its nondefault points in \(H^-\). Recolor all of \(D\) to
the default. The multicolor gain is at least the binary gain after
merging all nondefault labels, since pairs of different nondefault
labels can only increase the gain. This binary removal gain can
only decrease when the unremoved nondefault region in \(H^+\) is
enlarged to the entire halfspace. Equation (MF7) therefore applies.
For the binary chord use both halfspaces, with their respective
default labels, as two separate comparisons against \(U_s\).
For the constant trace put \(B_s\) on the default side. For the
degenerate three-jump case \(H^-\) contains \(B_1\) up to a null set.
In all of these cases the mismatch with the stated model on \(B_1\)
is at most \(2\sqrt{200\lambda\cdot20000 K^3}\).

Both area estimates are less than \(\epsilon\). This proves (MF1).
Both the binary and the nondegenerate tripod model are allowed to
have a free pose throughout the fit.

## Explicit transfer to a Gaussian maximizer (MF8)

Let \(A\) be a balanced planar Gaussian maximizer at
\(\rho=1-e^2/2\), with Gaussian label mismatch at most \(10^{-8}\)
from some centered simplex. At \(|x_0|\le M\), use the rescaled
configuration \(u(x)=1_A(x_0+\ell x)\). Assume
\[
 e(2+M)\le10^{-33},\qquad \ell K(2+M)\le10^{-12},\qquad
 0<\delta=e/\ell\le1 .
\]
Then the Euclidean minimality tolerance in (MF1) can be taken to be
\[
 \eta=(4.56\cdot10^{10}+67(1+M))K^2\ell .
 \tag{MF8}
\]
To prove this, use the weighted, price-adjusted local replacement
inequality (SL4) in
[binary sliding](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md).
That inequality is for an ordinary replacement on a ball and uses
the coarse mismatch and the remote volume-repair patches, independently
of the binary hypothesis in the later sliding theorem. In noise
coordinates its radius is \(K/\delta\) and its changed area is
\(\delta^{-2}\) times the mesoscopic changed area \(m\). The cut change
in (SL4) is multiplied by \(\delta\) to obtain the mesoscopic normalized
cut change. Thus the repair term is at most \(1.5\cdot10^{23}\ell^3m^2\).
The price term is at most
\(4\sqrt2\,\|\beta\|_2m/\delta\), using the label change norm
\(\sqrt2\) and the marginal density ratio at most 2.
The bound \(\|\beta\|_2\le2.56\cdot10^9e\) from (SL4) makes this at
most \(1.45\cdot10^{10}\ell m\). With \(m\le\pi K^2\) the resulting
weighted minimality error is bounded by
\[
 \eta_W=1.45\cdot10^{10}\pi K^2\ell+
          1.5\cdot10^{23}\pi^2 K^4\ell^3
 \le4.56\cdot10^{10}K^2\ell .
\]

Write \(J_\delta^W\) for the corresponding unpriced weighted cut,
using the midpoint density ratio \(W(X)=
\phi_a^{(2)}(x_0+\ell X)/\phi_a^{(2)}(x_0)\), \(a^2=1-e^2/4\).
For any profile \(v\), cutting with one endpoint in \(B_K\),
\[
 |J_\delta^W(v;B_K)-J_\delta(v;B_K)|
 \le\chi J_\delta(v;B_K)+E_0,\qquad
 \chi=2\ell K(M+1),\quad E_0=8\pi K^2\ell(M+1).
\]
For \(x\in B_K,\ y=x+\delta Z\), write \(W((x+y)/2)=
W(x)\exp(-A-B)\). Directly from the exponent,
\(|W(x)-1|\le\chi,\ W(x)\le 2\),
\(|A|\le(2/3)e(M+1)|Z|\) and \(0\le B\le e^2|Z|^2/6\).
Apply \(|\exp(-A-B)-1|\le(|A|+B)\exp(|A|)\).
For \(Z\sim G_1\) the bounds \(\mathbb E|Z|\exp(|Z|/10)<2\)
and \(\mathbb E|Z|^2\exp(|Z|/10)<4\) follow by
\(|Z|/10\le(|Z|^2+1)/20\) and the radial Gaussian moments.
After dividing by \(\delta\), at most twice the integral with
first endpoint in \(B_K\) bounds the weighted tail correction above.

The constant fill selected as in (MF2) has unweighted cost at most
\(c_0(4\pi/3)K\). Weighted minimality and the two flattening bounds
give \(J_\delta(u;B_K)<4 K\).
Only replacements with smaller unweighted cut need to be tested.
For these, the two flattening errors cost at most
\(8K\chi+2E_0\le67K^2\ell(1+M)\).
This proves (MF8).

For example, for \(M=1\) use \(\ell=10^{-42}\) and \(e\le10^{-125}\).
Subject to the coarse mismatch above, at every center in \(B_1\)
this gives an area tolerance \(1/100\) on the unit mesoscopic disk
after rescaling by \(\ell\). In (MF1) one can use
\(\eta=5\cdot10^{-25}\) and \(\delta=10^{-83}\) at that tolerance.

## Scope of the chart input

This replaces the nonquantitative Euclidean extraction in the mesoscopic
entry step of the
[multiscale chart construction](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md).
The constants are conservative and control mesoscopic area fit only.
Applying (R17) also requires compatible arm collars, pose synchronization,
and full exterior confinement for actual Gaussian maximizers.

[Exact scalar checks on the numerical choices](check_three_cell_direct_mesoscopic_fit.py)
