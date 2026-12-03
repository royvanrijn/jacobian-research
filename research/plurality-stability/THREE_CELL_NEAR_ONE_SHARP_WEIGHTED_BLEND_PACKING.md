# Sharp ternary smoothing and Gaussian-weighted blend packing

Blend packing needs only one tolerance of the general
mesoscopic fit. The ternary clock-score transformation can
replace its Taylor smoothing step at this tolerance. The original trace and compact-pinning comparisons then apply.

## Replace the mesoscopic smoothing bound

Keep \(K=2053\) and the parameters
\(\epsilon=10^{-17}/256,\ \lambda=\epsilon^2/(2\cdot10^{20})\),
\(w=\lambda^2/10^8,\ t=\lambda/10^{11}\) of (MF1).
Use a normalized Gaussian pair of length
\(\delta\le (16\cdot10^{127})^{-1}\).
The near-minimality assumption is still \(\eta\le\lambda\).

For each label let \(u_i=G_{\delta/\sqrt2}*f_i\)
and \(v_i=F(u_i)\) with the scalar \(F\) of (CSP1).
At every evaluation point the conditional centroid
bound gives
\[
  \sqrt{2/\pi}\ \frac12\sum_i|\nabla v_i|
             \le\delta^{-1}\sum_i u_i(1-u_i).
\]
The right side is the normalized disagreement of two
independent smoothed labels with common evaluation
point. The midpoint factorization and cutoff from
the proof of (FB1), now discarding normalized Gaussian
displacements of size more than \(t/\delta\), give
\[
 \sqrt{2/\pi}\; P_v(B_b)
 \le J_\delta(f;B_{b+2t})
             + 2\pi b^2\delta^{-1}\exp[-t^2/(2\delta^2)] .
\]
This holds in all the balls required by (MF3).
The radius cutoff ensures that the endpoints of
all retained pairs lie inside \(B_{b+2t}\).
The discarded mass is below \(\lambda\), since even
the smaller width \(w\) satisfies the Gaussian
tail test used in (MF6).
Also \(|F(u_i)-f_i|\le(6/5)|u_i-f_i|\), and
\(G_{\delta/\sqrt2}\le2G_\delta\) bounds the
half-sum of mismatches by \((12/5)\delta J_\delta\).
In particular its integral on \(B_{2049}\)
is at most \(3\cdot10^4\delta\).

The proof of (CSP1) gives \(\sum_i v_i\le1\), which suffices for the trace argument. Thus a confident label \(v_i\ge1-\gamma\)
is unique, and between representatives of different
confident labels the variation cost is at least
\(1-2\gamma\). If the trace label is a confident
label, it minimizes the half-sum of distances from
\(v\) among the labels. If there is no confident
label, \(\frac12\sum_i |f_i-v_i|\ge\gamma/2\),
while the discrepancy to any trace label is at
most one. Hence the pointwise trace bound used in
(MF4) has \(2/\gamma\) instead of \(1/\gamma\).
In the averaging criterion replace \(U/\gamma\)
by \(2U/\gamma\). The combined integral of these
mismatch terms and of \(W/(4w)\) is at most
\((6\cdot10^4/\gamma+15000)\delta\).
Because \(\delta\le t/100\), it stays below the
corresponding original \(6.015\cdot10^6 t\) bound.
The shell estimate (MF5) uses the same modified
trace criterion. It retains its constants by
radial integration.

All remaining steps of (MF1) use these perimeter
and trace bounds, the error \(\lambda\) for
flattening and tails, and the same \(w\). The tails
in the two replacements satisfy the direct
inequality
\[
      4\pi K^2 \delta^{-1}\exp[-w^2/(2\delta^2)]<\lambda .
\]
For the stated \(\delta\) this follows, for example,
from \(\exp(-x)\le100!/x^{100}\) rather than the
fourth-power bound used to set the earlier
launch scale. Hence the same fit on \(B_1\) holds
with the shorter kernel length restriction
\(\delta\le (16\cdot10^{127})^{-1}\).
The Gaussian transfer (MF8) is unchanged.

## Weighted blend packing

Work in the noise range \(10^{-1330}<e\le10^{-940}\).
The \(10^{-8}\) example of (UR5) supplies the initial
coarse label distance. Let \(d\) denote the mismatch
to a nearest centered simplex, and write
\(10^{-(n+1)}<e\le10^{-n}\), where \(940\le n<1330\).
Use \(M,\alpha,\xi,L,\ell_0\) from (PSR2) and set \(S_0=10^{127}\).
Use the shorter mesoscopic fit above. The argument excluding
intermediate separation between blended centers is unchanged.
In this range the forbidden separation interval has
lower endpoint \(a=e S_0\), since \(S_0=10^{127}\)
exceeds \(L/\alpha\). Also \(eL+a\le \ell_0/100\).

Choose a maximal \(\ell_0\)-separated set of centers
\(c_j=sx_j\), \(s=\sqrt\rho\), with \(x_j\in B_M\)
blended at threshold \(\eta=e^4\).
The \(a\)-disks centered at \(c_j\) cover all of these
blended centers. There is at most one selected
center in \(B_{\ell_0/4}\). Each other selected center
has a reference simplex sector at distance at least
\(\ell_0/8\), since some sector is at distance at
least \(|c_j|/2\). The conditional score of that
label is above \(e^4\), so there is an actual winner
of the label within \(eL\) of \(c_j\).

The ball of radius \(\ell_0/32\) about that winner lies
outside the reference sector and inside
\(B_{\ell_0/16}(c_j)\). Its physical radius satisfies
(JD1). The Gaussian density in the latter ball is
at least \(\phi_1^{(2)}(c_j)/2\) by the choice of
\(M,\ell_0\). Since the \(\ell_0/16\) disks about the
selected centers are disjoint, (JD1) gives
\[
  \sum_{|c_j|\ge\ell_0/4}\phi_1^{(2)}(c_j)
       \le \frac{2\cdot32^2}{9\cdot10^{-13}}\,
                         \frac{d}{\ell_0^2}
       < 3\cdot10^{15}\frac{d}{\ell_0^2}.
\]
An \(a\)-disk in center coordinates has Gaussian mass
at most \(4\pi a^2\phi_1^{(2)}(c_j)\) in the original
coordinates \(x=c/s\). Indeed \(s^{-2}\le2\),
\(\phi_1^{(2)}(c/s)\le\phi_1^{(2)}(c)\), and on the
\(a\)-disk \(\phi_1^{(2)}(c)\le2\phi_1^{(2)}(c_j)\).
For the at most one near center its mass is at most
\(2a^2\). Hence
\[
 \gamma_2\{\min_i u_i>e^4,\ |x|\le M\}
      \le 4 a^2(1+10^{16}d/\ell_0^2)
      \le 4\cdot10^{254}e^2(1+10^{198}d).                  \tag{ST0}
\]
The remaining mass beyond \(B_M\) is at most \(e^3\)
as in (PSR2).

## Solve the orbit-distance inequality

Use the same clipped clocks, weighted translation, and
profile lower bound as in (PSR4)–(PSR5).
The expected perimeter excess before balance is now at
most \(10^{257}e(1+10^{198}d)\) by (ST0) and the
perimeter density bound \(40/e\) on the triple region.
The binary terms add at most \(10e+8e^4P_*\).
Even with the initial \(d\le10^{-8}\), this is small
enough for \(\mathbb E P_\gamma(B_0)<2\).
The weighted expectation bound \(3\cdot10^{n/100}\)
and the common Markov outcome of (PSR4) hold at
\(n\ge940\); the scalar bounds on \(M\), the tail
and \(W(4\sqrt{n+1})\) have the same limits.

In particular the unbalanced perimeter excess on
the selected realization is at most
\(8\cdot10^{257}e(1+10^{198}d)\), using (PSR5)
to apply Markov's inequality. Exact mass repair
costs at most \(2400\cdot10^{n/100}e\), which is
less than \(10^{257}e\) on the given range.
The translated balanced partition \(B\) therefore obeys
\[
 P_\gamma(B)-P_*\le10^{258}e(1+10^{198}d),
                 \qquad d(A,B)\le10^5e^{99/100}.
\]
The orbit estimate (PSR3) implies
\[
                         d\le 10^{133}\sqrt e
                                       \sqrt{1+10^{198}d}.
\]
Using \(\sqrt{1+x}\le1+\sqrt x\) and Young's inequality
on the \(\sqrt d\) term gives
\[
 d\le 2\cdot10^{133}\sqrt e+10^{464}e
                 \le3\cdot10^{133}\sqrt e .                 \tag{ST1}
\]
The last step holds since \(e\le10^{-940}\).

For \(e\le10^{-1023}\) the bound in (ST1) is less
than \(10^{-378}\). Smaller \(e\le10^{-1330}\) are
already covered by (NT10).

## Composition with the local orientation chart

For this noise length keep the FB1 binary scale
\(S_b=10^{60}\). In the bounded chart use seed
slope tolerance \(2\cdot10^{-34}\) at the same
short half-length \(H=10^7\). The short-cut
mismatch term in (RF2) is then at most
\(1.8\cdot10^{-17}\), and the complete force
transfer gives oriented normal error below
\(10^{-14}\). This is sufficient for the
descending crossing with \(\theta=6\cdot10^{-12}\),
which only requires error below \(\theta/20\).
The changed binary support is less than
\(10^{540}\); take \(S_{\rm ch}=10^{540}\),
\(D=10^{545}\), \(b_{\rm ch}=10^{546}\), and
\(R_{\rm a}=10^{550}\). The original three-cell
MF1 fit needed in the chart still uses \(S_0=10^{203}<D\).

All other fit, weighted pinning, and comparison
guards are the same as in (OL2).
They hold at \(e\le10^{-1023}\), using the
short-force budget in place of the older
sufficient quadratic radius restriction.
The result is unrestricted balanced three-cell
simplex optimality and uniqueness for
\[
                       1-\tfrac12\,10^{-2046}\le\rho<1.
                                                               \tag{ST2}
\]

[General mesoscopic fit](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Exact smoothing composition (CSP1)](THREE_CELL_SMOOTHED_SCORE_PENALTY.md)
· [Clock repair and phase packing (PSR2)–(PSR5)](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md)
· [Local orientation chart](THREE_CELL_NEAR_ONE_ORIENTED_LOCAL_CHART.md)
· [Sharp binary fit](THREE_CELL_NEAR_ONE_FAST_BINARY_FIT.md)
· [Exact scalar replay](check_three_cell_near_one_sharp_weighted_blend_packing.py)
