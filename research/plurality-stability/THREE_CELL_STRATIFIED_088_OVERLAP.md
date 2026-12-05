# Stratified strict continuation above .880

The sharp diagonal row and the existing point reserves prove strict comparison for all nonconstant balanced width profiles throughout
\[
  [.88, .88000028]=[22/25,22000007/25000000].
\]
Combined with the existing result below .88 and the equal-width equality argument, this extends the unconditional Gaussian simplex optimality and uniqueness interval through .88000028. Through .8800008 the same calculation leaves only profiles with D875 probe amplitude in \([.0158,.017]\), outside the fixed-pair D950 basin, as possible nonnegative aligned gains. This is a local continuation at .88.

## Relative angular slope

Let \(p\) be a balanced width profile, \(X_r(p)\) its independently aligned-arc gain over the simplex, and \(E=\int d_{.88}|p-p_*|^2d\nu\) with the fine sharp row at .88. The signed arc transfer gives \(X_r=-2L_r+Q_r\), where \(L_r\) is nondecreasing at fixed physical widths and \(Q_r=\langle e,T_r e\rangle\) for the signed arc defect \(e\). At \(q=.92\), the Hermite spectral expansion and \(\sup_{x\ge0}xe^{-x}=1/\exp(1)\) give
\[
 X'_r \le Q'_r \le \frac{Q_q}{\exp(1)\,.88\,\log(q/.880001)}
 \qquad(.88\le r\le .880001).
\]
Each label defect consists of two opposite-sided equal angular strips about the boundaries of its reference sector. Use \(x=\sqrt t,\ y=\sqrt s,\ d=1-q^2,\ a=(1-q)/(1+q),\ b=q/d\), and \(A=2bxy\). Relative to the maximum angular kernel, same-side pairings cost at most one. For opposite-side pairings, parameterize the strips by \(u,v\in[0,1]\) from their reference endpoints. The circular angle separation is at least \(\pi(2-u-v)/3\), as both positive-side angular parameters obey
\(\pi(1-u)/3\le\theta\le \pi-2\pi(1-u)/3\) and similarly for \(v\). Thus the exponential kernel factor is at most \(\exp(-(2A/9)(2-u-v)^2)\). The density of \(2-u-v\) is at most that coordinate, so averaging bounds its contribution by \(\min(1,9/(4A))\), interpreted as one at \(A=0\). The two types have equal total angular mass because the two strips for each label have equal widths. Taking absolute defect signs gives the kernel upper factor
\[
 H(x,y)=\tfrac12[1+\min(1,9/(4A))].
\]
Use the symmetric radial Schur test in the square-root radius with \(h(y)^2=2y e^{-ay^2}/d_{.88}(y^2)\). On summing labels,
\[
 Q_q/E\le d^{-1}\sup_{x\ge0}\int_0^\infty h(y)^2e^{-b(x-y)^2}H(x,y)\,dy.
\]
At the origin \(d_{.88}(y^2)\) is a positive multiple of \(y\). Elsewhere it has constant positive values on directed row panels. The checker encloses the mass of \(h^2\) by the maximum of \(2y e^{-ay^2}\) on each intersection of the row and integration panels, including its only critical point. It sums all pairs of cells on \([0,12]\) with spacing \(1/40\), retaining both the distance between intervals and the lower value of \(A\). For the unbounded source tail use monotonicity of \(h^2\) there and the Gaussian line integral. For observation \(x\ge12\) use separation at least six for \(y\le6\), and the same monotone source bound for \(y\ge6\). The resulting upper slope is \(129.84027985<130\), proved by Arb.

## Cover of width moments

For the fixed physical D875 probe \(\beta\), the degree-48 radial checker at .880001 against \(d_{.88}\) gives \(Q_r^{\rm rad}\le .869 E+.6627|\beta|^2\) on the same slab. The sharp diagonal deficit is at least \(E\). In particular only \(E\le(.6627/.131)|\beta|^2\) can be competitive. The fixed-pair D950 basin independently handles its full small-moment neighborhood. For \(|\beta|\le.008\) the established relative reserve at .88 is \(.13184\cdot.032E/(.6627+.032)\), more than the slope charge through .8800008. For the other eight annuli, use the larger of the relative reserve and the corresponding absolute reserve formed using the annulus left radius. The right-end improvement from the relative slope is at most \(130(\!.6627/.131)|\beta|^2(r-.88)\) for a competitive profile. For every absolute reserve used, the checker evaluates the Hölder envelope corresponding to that actual reserve and verifies slope debit below .7; it does not reuse the envelope derivative from a different reserve. The outer region \(|\beta|\ge.020\) has absolute reserve greater than \(6\cdot10^{-7}\). These tests pay all branches through .88000028 and all branches other than \(.0158\le|\beta|\le.017\) through .8800008.

The weak annulus has certified relative reserve only \(.00019|\beta|^2\). This slope proof cannot push it significantly farther. Beyond .8800008 the outer absolute reserve needs replacement or stronger profile-sensitive comparison. Neither limitation is evidence of a true radial-envelope obstruction.

## Replay

From the repository root, use the unchanged .88 endpoint and D950 basin receipts and run the attached stand-alone script.

    .venv/bin/python -B research/plurality-stability/check_three_cell_stratified_088_overlap.py

It reads the canonical sharp radial rows and the exact D875 coefficient vector from the existing point witness at \(r=.875\). There are no new optimized input files. The existing reserves are the premises in THREE_CELL_COMPLETE_POLAR_BAND_080.md and check_three_cell_polar_088_overlap.py.
