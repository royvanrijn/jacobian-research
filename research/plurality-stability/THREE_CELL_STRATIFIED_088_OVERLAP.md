# Stratified strict continuation above .880

The sharp diagonal row, a refined width-price test and
a discrete Hermite envelope give strict comparison for all
nonconstant balanced width profiles throughout
\[
  [.88,.88000087]=[22/25,88000087/100000000].
\]
Combined with the existing result below .88 and the equal-width
equality argument, this extends the unconditional Gaussian simplex
optimality and uniqueness interval through .88000087. The balanced
low-influence voting transfer applies at every fixed rate in the
extended interval.
[Full polar comparison and equality](THREE_CELL_COMPLETE_POLAR_BAND_080.md)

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

For the fixed physical D875 probe \(\beta\), the degree-48 radial checker at .880001 against \(d_{.88}\) gives \(Q_r^{\rm rad}\le .869 E+.6627|\beta|^2\) on the same slab. The sharp diagonal deficit is at least \(E\). In particular only \(E\le(.6627/.131)|\beta|^2\) can be competitive. The fixed-pair D950 basin independently handles its full
small-moment neighborhood. For \(|\beta|\le.008\) the established
relative reserve at .88 is \(.13184\cdot.032E/(.6627+.032)\),
more than the slope charge through .88000087.

On the annulus \(.0158\le|\beta|\le.017\), refine the original
D875 endpoint comparison. Use the same signed price and endpoint
coefficients \((c,\tau)=(.86816,.6627)\). The three normalization
scales and their directed relative reserves are as follows.

| Moment interval | Normalization scale | Relative reserve greater than |
|---|---:|---:|
| \([.0158,.01620]\) | .9300 | .0013 |
| \([.01620,.01660]\) | .9325 | .0017 |
| \([.01660,.017]\) | .9350 | .0021 |

The checker applies the same amplitude rescaling as in the
seventh D875 slab to each window, together with the original
signed Gamma variance bounds, 420 subdivisions in the width lattice and
radial density 740. The full weak annulus now has relative
reserve \(.0013|\beta|^2\). The other endpoint annuli and
the exterior keep their previous reserves.
[Seventh D875 slab and signed amplitude bound](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#the-seventh-d875-slab-through-0880)

For each annulus at a competitive profile the upper relative
slope is \(130(.6627/.131)|\beta|^2\). It pays all of the
endpoint relative reserves through .88000087. The absolute
reserve \(6\cdot10^{-7}\) outside \(|\beta|<.020\) uses the
following sharper interpolation at its fixed left anchor.
It also gives an absolute alternative to each annular bound.

## Integer Hermite interpolation for the exterior

Put \(a=.88\), let \(M=2/3\), and write \(B_a\) for the
sum of the positive-degree centered Hermite terms at \(a\).
For a proved absolute reserve \(\epsilon>0\), we have
\(B_a\le S_a(T)-1/3-\epsilon\). The total positive-degree
Hermite mass of the aligned arc indicators is \(M\),
even when these arcs overlap, because each label is
ordinary and their integrals sum to one.
Define \(c=(S_a(T)-1/3-\epsilon)/M\). Here each \(c\)
for the retained reserves is between \(a^4\) and \(a^3\)
by directed arithmetic. Let \(u=(c-a^4)/(a^3-a^4)\).

For \(r\ge a\), the map \(x\mapsto x^{\log(r)/\log(a)}\)
is concave. The line through the adjacent Hermite points
\((a^4,r^4)\) and \((a^3,r^3)\) is a majorant at every
point \(x=a^j,\ j\ge1\). There are no integer-degree
points strictly between these endpoints, and outside
them the extended chord is above the concave function.
The line has positive slope. Averaging over the normalized
Hermite masses and using \(B_a/M\le c\) therefore bounds
the centered aligned stability by
\[
 H_\epsilon(r)=M[ur^3+(1-u)r^4].
\]
Both \(H_\epsilon'\) and \(S_r'(T)\) are increasing, so
\(H_\epsilon'(r)-S_r'(T)\le H_\epsilon'(.880001)-S_a'(T)\).
The directed bound for this last quantity is
\(689/1000\) for each retained reserve.
In particular
\((689/1000)(.88000087-.88)<6\cdot10^{-7}\).
This pays the exterior reserve and joins the entire
point comparison to the right endpoint.

## Replay

The replay uses the retained .88 endpoint and D950 basin receipts.

    .venv/bin/python -B research/plurality-stability/check_three_cell_stratified_088_overlap.py

It reads the canonical sharp radial rows and the exact D875 coefficient vector from the existing point witness at \(r=.875\). There are no new optimized input files. The original point reserves and relative bounds remain the premises in the full polar comparison.
