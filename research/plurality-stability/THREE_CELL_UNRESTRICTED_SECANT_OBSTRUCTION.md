# An obstruction to unrestricted angular width secants

At \(r=19/20\), the unrestricted width secants in the finite
radial interpolation comparison give spurious values above
the simplex throughout the AP7 moment disk \(|\beta|\le.12\).
Exact individual aligned label tests still admit these values
on the smaller disk \(|\beta|\le.04\).

## A balanced step profile for each projection

Use the stored AP7 probe \(\varphi\) at \(r=19/20\), including
its sign. In \(t=|x|^2/2\), take the inner disk
\(D=\{t\le\log(3/2)\}\), of \(\nu\)-mass \(1/3\).
Put \(b=(1,1,1)/3\) and
\[
 P=\int\varphi(t)\bigl(1_D(t)-1/3\bigr)\,d\nu(t).
\]
The replay verifies
\[
 P>.208,\qquad
 C=\langle 1_D,K_0 1_{D^c}\rangle_\nu<.076,\qquad
 S_{19/20}(T)<.852 .
\]
It integrates the probe polynomial against half-integer
Gaussian moments. For the radial cross probability it uses
positive polar weights \((1-r^2)r^{2j}\) with complementary
gamma probabilities. Each product of the probabilities is at
most \(1/4\), which bounds the omitted radial tail.

Given a centered three-vector \(\beta\) with \(|\beta|\le.12\),
set \(a=\beta/P\) and \(p(t)=b+a(1_D(t)-1/3)\).
Each \(|a_i|\le \sqrt{2/3}\,|\beta|/P<.48\).
The widths are simplex-valued, exactly balanced, and realize
the prescribed probe moment. Moreover \(\sum_i|a_i|<.96\),
since one side of the zero-sum relation has only one term.

## Why the full width box remains feasible

For a fixed radial-pair angular kernel \(k\), write \(K_0(k)\)
for its total angular mass and use the even primitive
\(F''(s)=k(\pi s)\), \(F(0)=F'(0)=0\).
The exact centered arc pairing is
\((F(p+q)-F(p-q))/2\).
Periodicity and evenness give \(F(2)=2K_0(k)\).
Consequently the unrestricted secant on \([0,2]\) replaces
\(F(p+q)\) by \(K_0(k)(p+q)\).
Also \(F(v)\le K_0(k)|v|\) for \(|v|\le1\) by convexity
and \(F(1)\le K_0(k)\).

The step profile has a nonzero width difference only across
\(D\times D^c\) and its reverse. The unrestricted secant value
for label \(i\) is at least \(1/3-C|a_i|\).
This survives the
[positive radial interpolation (JI1)–(JI3)](THREE_CELL_RADIAL_JENSEN_INTERPOLATION.md).
Include the boundary of \(D\) among the basis breakpoints
and let the integrated kernel error be \(E\le.001\).
Take the same constant width on every basis support within
each branch of the step profile, including the tail.
The node quotas and weighted nodal probe moment are then
the exact profile values. The row term costs at most \(E\)
and the cross bound increases to \(C+E\). In particular
each label's secant value is above \(.295\) and the sum is
above \(.925\). The individual floors inferred by applying
the same secants to the label stabilities are satisfied,
since each true floor is at most \(S_r(T)/3<.284\) by the
one-label Gaussian halfspace inequality. Keeping the exact
negative difference term already gives these spurious values.

## A smaller disk with the true individual aligned floors

If \(|\beta|\le.04\), the same profile satisfies \(|a_i|<.16\).
For \(a_i\in[-.16,.16]\), the directed replay evaluates
the exact positive polar head for the single width
\(1/3+a_i(1_D-1/3)\), dropping nonnegative terms.
A mesh of \(1/1000\) in \(a_i\) suffices because the
stability for these balanced arcs is \(4/9\)-Lipschitz in
\(a_i\). Their Gaussian symmetric-difference mass is
\(4|a_i-a_i'|/9\). The stability of sets of equal mass has
Lipschitz constant one in that mass by the Mehler bound
\(0\le T_r(1_A+1_B)\le2\).

The resulting exact individual aligned stability exceeds
\(.2770755\). An upper bound on the actual individual floor
is \(.2768536\), using the lower halfspace excess integral
and an upper enclosure of its quantile.
Thus retaining the exact individual aligned floors at these
widths still leaves the full-domain secant value above \(.925\).
A cover using secants needs width refinement or a further
linked constraint on the sum-width term.

[Directed checker](check_three_cell_unrestricted_secant_obstruction.py)
· [AP7 probe](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Individual stability floor](THREE_CELL_RADIAL_FLUX_IMPURITY.md)

    .venv/bin/python -B research/plurality-stability/check_three_cell_unrestricted_secant_obstruction.py
