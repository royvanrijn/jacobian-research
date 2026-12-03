# Binary mesoscopic fits from a single sharp trace

A known two-label window allows a shorter mesoscopic fit than
(MF1). The selected circular trace has at most two jumps. Chords near the center have a
linear radial continuation bound, and for far chords one-sided
removal gives a constant phase on the observation disk.

## Binary fit with explicit input scales

Use the cut normalization \(J_\delta\) of (MF1) and let \(A\)
be an ordinary cluster that is \(\eta\)-minimal in \(B_{40}\).
Assume only two labels occur in \(B_{40}\).
For \(0<\epsilon\le10^{-2}\), put
\[
                  \lambda=\epsilon^2/10^{12},
                  \qquad w=\lambda/1000 .
\]
Suppose
\[
  \eta\le\lambda,\qquad
  \delta\le10^{-6}\lambda,\qquad
  10^5\delta^{-1}\exp[-w^2/(2\delta^2)]\le\lambda/10 .
                                                               \tag{FB1}
\]
Then the partition on \(B_1\) differs in area by less than
\(\epsilon\) from a constant phase or a binary affine halfplane.

To prove this, merge all other labels into the second incident
label away from the binary region, and write \(f\) for the first
label indicator. For \(b\le34\), use the two constant fills in
\(B_b\) in the original partition. Except for pairs with exterior
endpoint outside \(B_{40}\), the fills disagree on half the
crossing pairs on average. The disk translation estimate from
(MF2) gives
\[
     J_\delta(f;B_b)\le c_0\pi b+\eta+
              2\pi b^2\delta^{-1}\exp[-(40-b)^2/(2\delta^2)],
                           \qquad c_0=\sqrt{2/\pi}.
\]
The right side bounds the original cluster cut by minimality,
and its merged cut is smaller.

Put \(u=G_{\delta/\sqrt2}*f\) and \(v=F(u)\), using the
scalar composition \(F\) of (CSP1). If \(f\) is not constant,
the conditional centroid bound for the smoothing kernel gives
\[
 c_0|\nabla v|\le 2u(1-u)/\delta .
\]
To integrate on \(B_b\), express \(2u(1-u)\) as the
conditional disagreement of two independent Gaussians of
variance \(\delta^2/2\) centered at the evaluation point.
Their relative displacement is \(\delta Z\) and the independent
midpoint displacement is \(\delta W/2\), for independent
standard planar \(Z,W\). When \(|Z|,|W|\le1/\delta\),
both endpoints of a sample centered in \(B_b\) lie in
\(B_{b+1}\). Integration over the center then costs at most
one, in the unweighted pair integral. The complement costs
at most \(2\pi b^2\delta^{-1}\exp[-1/(2\delta^2)]\).
Consequently \(P_v(B_{32})=\int_{B_{32}}|\nabla v|<104\)
and \(P_v(B_{33})<107\). These strict bounds follow from
\(33\pi<104,\ 34\pi<107\) and the tiny errors in (FB1).
Also
\[
                       \int_{B_{34}}|f-v|\le300\delta .
\]
In fact \(F\) is \(6/5\)-Lipschitz and maps 0 and 1 to
themselves, and \(G_{\delta/\sqrt2}\le2G_\delta\) gives
\(\int |f-u|\le2\delta J_\delta(f;B_{34})\).

For radii \(r\in[2,32]\) use the MF4 variables \(V(r)\)
(tangential variation), \(U(r)\) (trace discrepancy),
\(H(r)\) (radial variation in \(B_{r+2w}\setminus B_r\)),
and \(W(r)\) (discrepancy on that shell).
Their respective integrals are at most
\(104,300\delta,214w,600w\delta\). With \(\gamma=1/100\),
the mean of \(V+(U/\gamma+H+W/(4w))/\lambda\) on this
radius interval is below \(3.6\). Choose a radius with
this bound. The confidence-run construction of (MF4)
gives an ordinary binary trace with at most two jumps:
four jumps would cost at least \(4(1-2\gamma)>3.6\),
and the number is even. The radial continuation of that
trace mismatches \(f\) on its shell in area at most
\(4w(U/\gamma+H+W/(4w))\le15w\lambda\), by the same
radial integration as in (MF5).

For zero jumps take the constant continuation \(v_0\).
For a chord at distance at most \(3/2\) from the origin,
let \(v_0\) be its global affine halfplane.
At radii at least two, each endpoint's angular
derivative has magnitude at most one, from
\(a/(r^2\sqrt{1-(a/r)^2})\) with \(a\le3/2\).
Consequently the halfplane differs from the radial
continuation in the shell by area at most \(300w^2\).
For a chord at distance greater than \(3/2\) keep the
radial continuation. Its smaller arc and its radial
extension belong to the outer halfspace of that chord.

In all cases the area error from the chosen continuation
\(v_0\) outside \(B_r\) on the shell is at most \(16w\lambda\).
Pin to \(v_0\) outside one radius \(s\in[r,r+w]\).
The averaged gluing estimate used in (MF6) bounds the
difference between any compact replacement gain in
the pinned profile and its gain in the original cluster
by \(4\mathbb E|Z|\,(16\lambda)\) and the far
Gaussian tail. Indeed the crossing pair must have a changed
outside endpoint, and the length of radii crossed is
at most the endpoint separation; \(\delta^{-1}\)
times this separation integrates to \(\mathbb E|Z|\).
There is a choice of \(s\) with this common bound for
all replacements. It is at most \(96\lambda+\lambda/10\).
Together with \(\eta\le\lambda\) this gives a replacement
gain upper bound \(100\lambda\).

For the halfplane chord, apply (MF7) to remove each
of the two wrong-label regions on its respective halfspace.
For a far chord apply (MF7) only on the inner halfspace,
where the pinned exterior is the default label and
\(B_1\) is entirely on that side. The same one-sided
test works for a constant continuation. Hence the
area error on \(B_1\) is at most
\(2\sqrt{100\lambda\cdot20000\cdot40^3}<\epsilon\).
This proves (FB1).

## Use in binary stress chains

In a binary collar at scale \(t\), normalize by \(4t\)
and take \(\xi_b=10^{-17},\ \alpha_b=1/100\),
\(\epsilon=\xi_b/16\). The conclusion on \(B_{4t}\)
has area error \(\xi_b t^2\), so the JD1 inclusions
hold on \(B_{2t}\) with depth \(\alpha_b t\).
Use \(S_b=10^{60}\); (FB1) holds whenever \(t\ge S_b\)
and the weighted minimality test (MF8) at physical
normalization \(4et\), with \(K=40\), gives
\(\eta\le\lambda\). This last proof does not depend on
the particular \(K=2053\) from the three-label fit.
The known binary window must contain \(B_{160t}\).

In the annular launch, a pair tie in the measured collar
has outward axial coordinate above \(R/10\) and its
spectator satisfies the opposite axial halfspace
condition. Thus the same winner-set bound makes
\(B_{R/20}(x)\) binary, containing \(B_{160t}\) for
\(t\le R/10^4\).
In the outgoing arm chart comparison about \(p\),
the same argument uses outward axial coordinate
\(>.9s\) and makes \(B_{s/2}(x)\) binary, containing
\(B_{160t}\) at \(t=s/1024\).
In the distant bounded patches the binary window
\(B_{\ell/16e}(y)\) already contains \(B_{160t}\)
at \(t=\ell/(4096e)\).
All local binary cut endpoints, joins, and depth
balls in the consecutive-radius chains remain in
their \(B_{2t}\) comparison windows: a second cut
at \(t'\le2t\) has endpoints at distance at most
\((1/10+\alpha_b)t'\le .22t\) from its center.
The depth budget \(t/10-(2t+t')\alpha_b>t/20\)
is unchanged. For the last outgoing arm comparison
to the \(p\)-tripod use \(t/10-2\alpha s-\alpha_b t\);
it is still above \(s/20000\) with
\(\alpha=10^{-5}\). The original three-label MF1 fit
is used for those \(p\)-tripods, so its coarse scale
remains unchanged.

Consequently the binary launch in (SC2) only needs
\(B=\max(H,10^{60})\) in its support formula.
Likewise the bounded chart uses the initial binary
half-width \(10\cdot10^{60}\), rather than \(10S_0\).
These reductions affect the binary seed windows
only; they do not change the local degree argument,
the common orientation requirement or the final
relative comparison.


## Composed scales

Use the short starting cut of (SC2) with \(H=10^4\) and
\(\Lambda=10^{-12}\). Now the launch support is less
than \(10^{528}\), using \(B=10^{60}\).
For the outer chart keep its original slope tolerance
\(2\cdot10^{-42}\) and half-length \(H=10^7\).
Its seed support with half-width \(10S_b\) is less
than \(10^{570}\). Use \(S_{\rm ch}=10^{570}\),
\(D=10^{575}\), \(b_{\rm ch}=10^{576}\), and launch
radius \(R_{\rm a}=10^{580}\). The original
three-label fit is already valid at \(s\ge D\).
The coarse and chart tolerances \(\ell,d_0,\theta\)
and the physical chart radius do not change.

For \(0<e\le10^{-1330}\), (PSR4) gives \(d\le10^{-378}\);
the physical apex and price bounds are \(10^{-181}\)
and \(10^{-170}e\), by the same arguments as (OL2).
The weighted gluing and near-center force bounds of
(WP3)–(WP5) give the strip fit with target \(h=10^{-55}\).
As in (OL2), the local fit follows on every radius-\(10^8\)
chart disk. The scalar validations of the original
chart's local score and short-cut tests still hold
at this noise length, even with its former larger
observation radius in those upper bounds. The reduced
comparison radii and the support of the new binary
test are checked separately.

The topology and final comparison of (OL2) now give
unrestricted balanced three-cell optimality and
uniqueness for
\[
                     1-\tfrac12\,10^{-2660}\le\rho<1.
                                                               \tag{FB2}
\]
The remaining scalar restriction in this composition is
the coarse \(10^{-378}\) mismatch entrance test of (SP1).

[General mesoscopic fit and replacement estimate (MF1)–(MF8)](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Exact Gaussian smoothing composition (CSP1)](THREE_CELL_SMOOTHED_SCORE_PENALTY.md)
· [Short collar](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)
· [Local orientation chart](THREE_CELL_NEAR_ONE_ORIENTED_LOCAL_CHART.md)
· [Exact scalar replay](check_three_cell_near_one_fast_binary_fit.py)
