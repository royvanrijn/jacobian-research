# Wider binary observation at far ties

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-524}\le r<1 .
\]
This covers \(10^{-368}<e\le10^{-262}\), where
\(e=\sqrt{2(1-r)}\). The improvement uses the same binary fit over
a wider observation disk. Its mismatch lower bound tests two
intersecting halfplanes rather than requiring the full disk to lie
on one side of the simplex interface.

## Wide binary phase-depth test

Retain the coarse winner-set depth \(D=10^{-20}\), the far
phase depth \(d_f=1.2\cdot10^{-30}\), and the main far fit scale
\(\ell_f=3.1\cdot10^{-26}\).
At a far actual tie \(x\) in the buffer, fit a binary halfplane
using (WT1) with observation radius
\(b=12d_f\) and noise scale \(t=b/(4e)\).
The fit uses the same parameters \(\xi_b=10^{-6}\),
\(\alpha_b=.129\). Its width is at most \(4\ell_f/4096\),
and \(t>S_b\). The coarse \(D\)-test gives binary purity in the
required comparison window and leaves all density tests
inside \(B_{14.028}\), because \(20b+4D<10^{-3}/4\).
The fitted line is at signed distance of magnitude at most
\(\alpha_b b/4\) from \(x\). The ordinary mismatch on \(B_b(x)\)
is at most \(\xi_b b^2/16\).

Suppose the actual tie has unsigned normal distance greater than
\(d_f\) from its reference line in the far collar. Center coordinates
at \(x\), and let \(n\) be the unit normal into the reference
phase containing \(x\). That phase contains
\(\{z:n\cdot z\ge-d_f\}\cap B_b\).
The fitted phase with the other label contains
\(\{z:u\cdot z\ge\alpha_b b/4\}\cap B_b\) for some unit \(u\).
On every circle centered at \(x\), both cap lengths are
independent of \(u\), and their overlap is at least the sum of
their lengths minus the circumference, or zero if this is
negative. With \(u=-n\) the excluded cap of the reference phase
lies inside the other cap, since \(\alpha_b b/4<d_f\).
This attains the lower bound on each circle. Integrating shows
that the intersection area is minimized for \(u=-n\), when it
is the strip between \(n\cdot z=-d_f\) and
\(n\cdot z=-\alpha_b b/4\) in \(B_b\).

The area of that strip is bounded below by
\(2\sqrt{b^2-d_f^2}(d_f-\alpha_b b/4)\). Subtracting the binary
fit mismatch gives actual wrong-label area at least
\[
 2\sqrt{b^2-d_f^2}(d_f-\alpha_b b/4)-\frac{\xi_b b^2}{16}
                    >14d_f^2 .
\]
The lower Gaussian density on the observation disk is
\(2.9\cdot10^{-44}\), so the orbit distance would exceed
\(5.84\cdot10^{-103}\). The smaller orbit bound below contradicts
this. All far ties therefore have normal distance at most
\(d_f\). The same normal-segment argument as in the original
far phase-depth theorem gives purity outside this slab.
It gives both directions of the depth transfer for the far
force comparison.

## Orbit distance and the final chart

Use the local gradient clock proof and its unchanged count,
balance, and perimeter coefficients. The bound
\(W(4\sqrt{n+1})\le10^{n/64}\) still holds at \(n=262\)
since \(12000^{64}<10^{262}\) and the same derivative guard
passes. At \(e=10^{-262}\), the pre-Young inequality
\[
  d\le 5\cdot10^{13}e+
       \sqrt{1.25\cdot10^{57}e(1+1.25\cdot10^{101}d)}
\]
has right side strictly below \(d_*=3.63\cdot10^{-103}\)
at \(d=d_*\). Monotonicity then gives \(d<d_*\) and
\(\sqrt d<1.91\cdot10^{-51}\). The centered price estimate
gives \(\|\beta\|_2/e<3.2\cdot10^{-47}\) and pivot
\(<4.5\cdot10^{-48}\).

Increase the far orientation disk to \(L=5\cdot10^{-24}\).
The long relative force comparison with \(R_f=2L/e\)
still gives pair normal differences below \(10^{-14}\).
The ratio \(R_f/t\) for the short cut scale \(t=\ell_f/(4096e)\)
is below \(2\cdot10^6\), which is the only change in the Gaussian
tail multiplier. With this longer comparison,
the area test (AA2) now allows mismatch below
\(4.06\cdot10^{-103}\). Use \(\ell_c=5\cdot10^{-41}\)
for the centered patch. Its density, orientation, and
apex-centered transfer tests still hold. The binary fit scale,
the phase depth of its short cuts, the weighted exterior
confinement, and the final chart tolerance are unchanged.

Keep the launch \(R=4.01\cdot10^{164}\), its centered ternary
onset \(10^{156}\), and every shell and cutoff radius from the
local gradient-clock theorem. The replay verifies the
linear pinning coefficient divided by its target below
\(8\cdot10^{-6}\), and the annular error divided by its
squared target below \(10^{-95}\). Both strict relative
comparison coefficients remain positive. This proves the
assertion and uniqueness, with the established scope of
dimension reduction and the balanced voting consequence.

[Local gradient clock](THREE_CELL_NEAR_ONE_GRADIENT_CLOCK_264.md)
· [Far phase-depth transfer](THREE_CELL_NEAR_ONE_BINARY_PHASE_312.md)
· [Long force comparison](THREE_CELL_NEAR_ONE_LONG_FORCE_COLLAR_324.md)
· [Directed checker](check_three_cell_near_one_wide_phase_262.py)
