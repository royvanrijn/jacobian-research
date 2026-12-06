# Finite energy and transport comparison near .920

For a balanced ordinary planar partition \(f=(1_{A_1},1_{A_2},1_{A_3})\),
let \(P_{\le N}f\) be its Hermite head and let \(R_m f\) be the radial
part of degree \(m\). All squared norms below sum over labels. With
\(N=17\), \(M=256\), let \(g\) be the exact balanced consecutive-arc
partition in the [packet](three_cell_d900_energy_transport_0920.json).
Throughout
\[
 [\,23/25-10^{-8},\,23/25+10^{-8}\,],
\]
every balanced actual maximizer with energy at least the simplex value
lies outside the finite head region
\[
 \|P_{\le17}(f-g)\|_2\le10^{-6},\qquad
 \left(\sum_{m=18}^{256}\|R_m(f-g)\|_2^2\right)^{1/2}\le10^{-6}.
 \tag{ET1}
\]
A common rotation of \(f\) is allowed in these inequalities. In the
reference frame the transport first variation divided by two is
greater than \(.0117\) in the verified direction.

At the exact reference head and \(r=23/25\), the same full radial
field and labelled Parseval Gram admit a formal spectral completion
of exactly the simplex energy. It assigns all remaining energy to
the angular blocks of degrees 18 and 19. Thus the transport test
strengthens the energy and Parseval comparison even on a head that
meets the energy floor in that relaxation. The formal completion
imposes membership in the Gaussian Hermite spaces, the balanced
means, label sum, labelled Parseval Gram, exact full radial profile,
and spectral energy. Realizability by disjoint indicator functions
would impose additional conditions.

## High energy constrains the adjacent-degree transport tail

For any odd \(N\ge1\) and even \(M>N\), put \(W_m=\|\Pi_m f\|_2^2\)
and \(U_m=\|\Pi_m f-R_m f\|_2^2\). The unmeasured mass and its
maximal energy budget are
\[
 E=1-\sum_{m=0}^N W_m-\sum_{m=N+1}^M\|R_m f\|_2^2,\qquad
 Q=\sum_{m=0}^Nr^mW_m+\sum_{m=N+1}^Mr^m\|R_m f\|_2^2.
\]
Only the angular part of degree \(N+1\) reaches the largest available
weight \(r^{N+1}\) in the omitted space. Every other omitted mode,
including radial modes above \(M\), has weight at most \(r^{N+2}\).
Let \(F=E-U_{N+1}\). If \(S_r(f)\ge S_r(T)\), then
\[
 r^{N+1}(1-r)F\le Q+r^{N+1}E-S_r(T).
 \tag{ET2}
\]
The right side therefore controls the transport interactions between
the first omitted angular degree and all subsequent degrees.

Use \(A_m=-a_w^*L_J\), \(c_m=(1-r)r^m\), and
\(b_m=|w|m\sqrt{m+1}\) from
[MP1–MP2](GAUSSIAN_MEASURE_PRESERVING_HERMITE_VARIATIONS.md).
The known first variation contains all pairs \(m<N\) and the radial
target in the pair \(m=N\). Its remaining boundary pairing has
absolute value at most
\(c_N\|(I-R_{N+1})A_N\Pi_N f\|\sqrt E\), where \(R_{N+1}\)
acts as the radial projection on the target degree.

For the remaining angular pairings put
\(a=c_{N+1}b_{N+1}\) and \(b=\sup_{m\ge N+2} c_m b_m\).
The \(m=N+1\) term has absolute value at most
\(a\sqrt{(E-F) U_{N+2}}\). Every later angular pairing combined
has absolute value at most \(b\sqrt{F(F-U_{N+2})}\).
Here the tail angular masses sum to at most \(F\), and
Cauchy–Schwarz bounds the sum of their adjacent geometric means.
Another Cauchy–Schwarz inequality, now over these two terms, gives
the bound
\[
 \sqrt{F\left(a^2E+(b^2-a^2)_+F\right)}.
 \tag{ET3}
\]
For radial targets, \(L_J\) kills every radial source.
At an odd source degree \(m=2j-1\), only the two source frequencies
\(-1,+1\) reach the radial target. In the complex creation basis,
their coefficients each have modulus \(|w|\sqrt{j/2}\). Consequently
the norm into the radial target is \(|w|\sqrt{(m+1)/2}\).
Degree \(N+1\) is even and its radial target is therefore zero.
The rest of the radial pairings have absolute value at most
\[
 d\sqrt{F\left(\sum_{m=N+2}^M\|R_m f\|_2^2+F\right)},
 \qquad d=\sup_{m\ge N+2} c_m |w|\sqrt{(m+1)/2}.
 \tag{ET4}
\]
Indeed the unknown radial mass above \(M\) is part of \(F\).
Equations (ET2)–(ET4) use the same coefficient head and spectral
energy. They preserve the first missing degree instead of using
a uniform bound on every missing adjacent pair.

## Directed margins and the formal completion

The checker integrates the complex Hermite coefficients
at the exact 77-panel consecutive-arc reference by the
[directed angular calculation](check_three_cell_d900_transport_winner_tube_0920.py)
and uses the Laguerre antiderivative for the radial block.
It bounds the full radial tail when testing formal feasibility by
subtracting the finite radial squared norms from the exact
piecewise radial squared norm. At \(r=23/25\), placing all available
nonradial mass beyond degree 17 in degree 18 gives an excess greater
than \(4.9\cdot10^{-7}\). Placing it all in degree 19 gives a deficit
greater than \(.001\). Both comparisons keep the exact full radial
field. The residual labelled Parseval matrix is positive semidefinite
because it is formed from the unmeasured angular coefficients of
\(g\). It has rank at most two because the three label columns sum to
zero. Either degree 18 or degree 19 has room for a rank-two
nonradial real Gram factor. Splitting that matrix proportionally
between the two degrees changes stability affinely between the
two energies and realizes equality with the simplex. This also keeps
the full \(3\times3\) matrix of label inner products.

For the entire tube, the changes of \(E,Q\) from the reference bounds
are each charged up to \(4\cdot10^{-6}\). This follows by viewing each
as a sum or complement of two squared Hilbert norms, one at the full
head and the other at the measured radial block. Both projection
norms and their noise-weighted norms are at most one. For
\(w=(9/10,219/500)\) the checker bounds the known first variation
below by \(.03239\), including the prescribed head radii. Its unknown
boundary, angular and radial contributions have upper absolute
values \(.003889,.016629,.000100\), respectively.
The absolute bounds apply to every rate and every input in (ET1).
In particular, the right side of (ET2) gives \(F<.001411\).
The uncomputed operator norm suprema decrease beyond the checked
degrees by the successive ratio in (MP2). This proves the claimed
strict transport margin and rules out stationarity.

The physical first D900 pair of the reference is enclosed near
\((.0870454664,.1305681996)\). This lies outside the first-head
rectangles of the [central](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md),
[positive-ray](THREE_CELL_D900_POSITIVE_RAY_HIGH_0920.md), and
[negative-ray](THREE_CELL_D900_NEGATIVE_RAY_COMPLETE_0920.md)
comparisons. The result is a finite joint comparison on this tube and its
energy-plus-Gram relaxation. The relation to the other width-only
comparisons remains open.

    .venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_energy_transport_0920.py

[Directed replay](check_three_cell_d900_energy_transport_0920.py).
