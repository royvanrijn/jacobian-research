# Coupled sine and higher-phase gains

The scalar minorants below remain valid for their stated moment
constraints. The interval replay used the full undamped first
positive coefficient and supplies no direct comparison until that
extraction is corrected.
[Balanced obstruction, FM6–FM7](THREE_CELL_FIRST_SINE_MOMENTS.md#an-obstruction-to-extracting-the-full-linear-coefficient)
· [Repaired priced comparison](THREE_CELL_PRICED_PHASE_COMPARISON.md)

Use \(p_*,R,V,\mu,F\) from
[the exact first sine moment, FM1](THREE_CELL_FIRST_SINE_MOMENTS.md).
The first scalar slack admits a bound with no panel parameters. It uses
all three widths together before estimating the mean of the sine vector.

## A sharper sine deficit on the triangle

Write \(s=\sqrt3/2\), \(b=\pi/2\), and define
\[
 j(x)=s+b(x-1/3)-\sin(\pi x),\qquad
 c_-=9(s-\pi/6),\quad c_+=3\pi/2,\quad C=6(3s-2).
\]
For \(x\in[0,1]\) and \(p\in\Delta_3\) one has
\[
 c_-(x-1/3)^2\le j(x)\le c_+(x-1/3)^2,\qquad
 \sum_i j(p_i)\ge C|p-p_*|^2.                                  \tag{CP1}
\]
The scalar curvature quotient is concave in \(x\) by the Taylor
integral in (FM2). Its minimum is the endpoint at zero. Its
derivative at \(2/3\) is zero, because
\(j(2/3)=\pi/6\) and \(j'(2/3)=\pi\). This gives the maximum
\(c_+\).

For the second inequality, along \(p=p_*+tv\) with \(|v|=1\)
and \(v\perp\mathbf1\), the same Taylor integral shows that
\(\sum_i j(p_i)/t^2\) is concave in \(t\), extended to zero by
continuity. At zero its value is \(\pi^2s/2>C\). At the other
endpoint take \(p=(0,1/2+x,1/2-x)\), after a label permutation.
The sum of deficits is \(3s-2\cos(\pi x)\) and the squared distance
is \(1/6+2x^2\). For \(|x|\le1/2\),
\(1-\cos(\pi x)=2\sin^2(\pi x/2)\ge4x^2\) by concavity of sine.
The claim follows since \(3s-2=C/6\) and \(C<4\).

Let \(J=(\mathbb E j(p_i))_{i=1}^3\), \(R_i=\mathbb E(p_i-1/3)^2\),
\(m=|\mu|\), and
\[
 \Lambda=\frac{c_-+c_+}{2\sqrt6}+\frac{c_+-c_-}{2\sqrt2}.
\]
By (FM4), \(\|(R_i)\|\le R/\sqrt2\) and the projection of
\((R_i)\) onto \(\mathbf1^\perp\) has norm at most \(R/\sqrt6\).
The coordinate error in replacing \(J_i\) by
\((c_-+c_+)R_i/2\) is at most \((c_+-c_-)R_i/2\).
Consequently \(\|P_{\mathbf1^\perp}J\|\le\Lambda R\)
and \(\|J\|^2\le c_+^2 R^2/2\).
Substituting \(\mathbb E\sin(\pi p)=s\mathbf1+b\mu-J\) in
(FM1) now gives
\[
 F\ge (2sC-11/4)R-\frac{c_+^2}{2}R^2
             -2b\Lambda m R+(5/4-b^2)m^2.                      \tag{CP2}
\]
This bound replaces a competing bound for the full first
coefficient. To verify \(F\ge qV\) under \(R\le R^+\) and
\(m\le m^+\), subtract \(q(R-m^2)\).
For fixed \(m\) the resulting quadratic is concave in \(R\),
so it suffices to check \(R=m^2,R^+\). At \(R=m^2\), divide by
\(m^2\) when \(m>0\) and check the smallest expression at
\(m=m^+\). At \(R=R^+\), check both endpoints in \(m\) and
any admissible interior minimum of the quadratic.
The checker retains the stronger of this bound and the
previous first sine-moment and parabolic bounds.

## Sharper higher-phase gains

For independent \(p,p'\) of the same law, put
\(D=|p-p'|^2\) and \(X=p-\mathbb E p\), with covariance \(\Sigma\).
The exact centered identity is
\[
 \mathbb E[D(1-D/2)]
     =2V-\mathbb E|X|^4-V^2-2\operatorname{tr}(\Sigma^2).
\]
Convexity of squared distance puts \(|X|^2\) below
\(\max_i |e_i-\mathbb E p|^2\le 2/3+m^2+2\sqrt{2/3}\,m\).
Also \(\operatorname{tr}(\Sigma^2)\le V^2\). Thus the quartic
coefficient is at least \(4/3-2\sqrt{2/3}\,m+2m^2-3R\).
For \(R\le1/6\) this decreases in \(m\le\sqrt R\) and yields
\[
 \mathbb E[D(1-D/2)]\ge
             \left(\frac43-2\sqrt{\frac{2R}{3}}-R\right)V.     \tag{CP3}
\]
Use the larger of this bound and the preceding quartic
estimate at each admissible tilted law. The stronger quartic
estimate also increases the available even phase gains.

For each retained odd order \(j\ge3\), let
\(b_{j,h}=\binom{j}{(j-h)/2}/h^2\) for the positive odd
\(h\le j\), and put \(B_j=\sum_h b_{j,h}\). Use the exact
single-difference shape
\[
 \psi_j(u)=\frac{1}{B_j}\sum_h b_{j,h}
            \frac{\sin^2(h\pi u/2)}{u^2}-1,\qquad 0\le u\le1.
\]
At the origin use continuity. Choose finitely many rational
slopes \(\beta\ge0\). For each, the checker lower bounds
\(\psi_j(u)-\beta(1-u^2)\) by a constant \(\alpha\).
It evaluates this difference on exact midpoint panels with a
uniform Lipschitz bound between midpoints. For \(a=h\pi/2\),
\(\sin(au)/u=\int_0^a\cos(tu)\,dt\) has magnitude at most
\(a\) and derivative at most \(a^2/2\) in absolute value.
The squared term has Lipschitz constant at most \(a^3\).
This gives a directed bound uniform all the way to \(u=0\).

Under the weighted law proportional to \((p_i-p'_i)^2\),
a quartic coefficient \(q\) supplies
\(\mathbb E_w u^2\le1-q/2\).
The odd shape coefficient in the normalization of the
[separate odd reserves](THREE_CELL_JOINT_SHIFTED_PHASE_TILTS.md#separate-odd-degree-factors)
is \(2\mathbb E_w\psi_j(u)\). Hence it is bounded below
by \(2\alpha+\beta q\). Use the maximum of these affine
minorants and the preceding validated odd bound.
Every retained coefficient belongs to its own angular power.
The actual angular rearrangement loss remains available.

## Directed correlations

The conditional replay tests \([7543/10000,7601/10000]\) in 46
rate slabs and points. The largest enclosed comparison norm is
\(1.998984811<1.999\).
It uses the exact moment caps in the supplementary receipt,
the current residual ellipsoid and the previously validated
odd and even remainders. Each slab also needs a valid first
positive remainder bound before it can establish global
optimality. A separate [directed angular profile bound near \(0.78\)](THREE_CELL_PROFILE_SENSITIVE_COVER.md)
applies on its specified modal region.


At \(153/200\) a stronger pilot reached a first coefficient of
\(1.24\), while its remaining profile bounds allowed a first raw
moment around \(0.247\). At \(77/100\) the corresponding pilot still
allowed about \(0.315\) at coefficient \(1.03\). These are
diagnostics of a sufficient comparison. In this range the remaining
loss comes from how the modal constraints bound the joint width law.
A profile-specific exact-arc comparison or phase bound that prices
the modal constraints directly can use information discarded by
the separate moment caps.

[Checker](check_three_cell_ellipsoidal_coupled_phase.py)
· [Supplementary moment receipt](three_cell_ellipsoidal_coupled_phase_moments.json)
· [Retained rate receipt](three_cell_ellipsoidal_coupled_phase_verification.json.xz)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_coupled_phase.py --verify-moments
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_coupled_phase.py --verify --workers 4
~~~
