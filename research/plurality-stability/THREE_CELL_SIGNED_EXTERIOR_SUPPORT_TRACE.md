# Signed exterior support and line-trace rigidity

Fix \(r\in[9/10,91/100]\), an ordinary balanced planar partition
\(A\) that wins for its adjusted scores \(T_r1_{A_i}-\beta_i\), and a
reference simplex \(T\). Assume \(D=\gamma_2(A\ne T)\le3/200000\).
Write \(e_i=1_{A_i}-1_{T_i}\), \(\sigma=\sqrt{1-r^2}\), and
\(U_{ij}=T_r(1_{T_i}-1_{T_j})\). In pair coordinates \((z,t)\),
\(z\) points along the reference ray and \(t\) into \(T_i\). A transfer
\(i\to j\) lies in \(t>0,\ z\ge-t/\sqrt3\), up to a null set. Define
the adjusted reference-line trace
\[
H_{ij}(z)=T_r(e_i-e_j)(z,0)-(\beta_i-\beta_j).
\]

The following bounds hold with \(R_0=39/10\). They use the directed
constants in [BW1–BW2](THREE_CELL_BALANCED_WINNER_DEPTH.md).
The source estimates below are signed. A statement about which source
supports are necessary does not assert that candidate distributions
satisfying those estimates are stationary.

## ES1. Exterior conditional mass and tangential derivative moment

For every \(R\ge R_0\) and \(|x|\le R+1/100\), take \(W_1\) along \(x\)
and \(W_2\) orthogonal to \(x\), with independent standard normal
coordinates. For \(E=\{|rx+\sigma W|\ge R\}\),
\[
 \mathbb P(E)<p=59/250,\qquad
 \mathbb E[|W_2|1_E]<q=203/1000.
\]
At \(x=0\) choose any orthonormal coordinates. Indeed, both quantities
increase when the mean length \(r|x|\) increases, by conditioning on
\(W_2\) and comparing the two tails of a shifted centered interval for
\(W_1\). Increase the mean to \((913/1000)R\), since
\((91/100)(1+1/(100R_0))<913/1000\). Then increase the scale to
\(\sigma_a=\sqrt{19/100}\). For each \(W\) this increases the exterior
indicator since the ray starts inside the ball. With this fixed mean
ratio, dividing by \(R\) shows the exterior event decreases when \(R\)
increases, by the same ray argument. It suffices to integrate at \(R_0\).
For \(u=|W_2|\le6\), put \(c(u)=\sqrt{R_0^2-\sigma_a^2u^2}\).
The radial tail is
\[
 \overline\Phi\!\left(\frac{c(u)-(913/1000)R_0}{\sigma_a}\right)+
 \overline\Phi\!\left(\frac{c(u)+(913/1000)R_0}{\sigma_a}\right).
\]
It is increasing in \(u\). Integrate its right endpoint on each
of 2048 equal intervals against \(2\phi(u)\) or \(2u\phi(u)\).
Add the exact full Gaussian tails at 6. The Arb upper bounds are
less than \(0.235864\) and \(0.202907\), respectively.
Also \(\mathbb E[|W_1|1_E]\le\sqrt p\).

## ES2. Signed annular source and projected core

Let \(x=(z,t)\) be an actual transfer \(i\to j\) at
\(R\le |x|\le R+1/100\), where \(R\ge R_0\). Put \(C=e_j-e_i\).
The winner inequality reads
\[
 U_{ij}(x)\le \beta_i-\beta_j+T_rC(x).
\]
Thus the explicit source restriction is
\[
 T_r(1_{B_R\setminus B_2}C)(x)>7/500\quad(t\ge7/20).
\]
When \(7/20\le t\le6/5\) the right-hand side strengthens to \(57/1000\).
In particular, to realize such a transfer the prior annulus \(B_R
\setminus B_2\) must have a positive measure of transfers of depth
greater than \(3/2500=0.0012\), or greater than \(49/10000=0.0049\)
for the stronger case. The inward depth threshold \(0.0012\) exceeds
the \(75D\le0.001125\) available on \(B_2\).

Here is the proof. The pair reflection formula is
\[
 U_{ij}(z,t)=\int_0^\infty
 [\phi_\sigma(u-rt)-\phi_\sigma(u+rt)]
 \Phi((rz+u/\sqrt3)/\sigma)\,du.
\]
For \(t\ge0\), the integrand is nonnegative. At \(z\ge0\) bound the
last factor by \(\Phi(rz/\sigma)\). In the middle range
\(t\in[7/20,6/5]\) on the proposed shell the cone forces
\(z\ge\sqrt{R_0^2-(6/5)^2}\), so the lower gap exceeds \(0.5301109\).
For \(t\ge6/5\) minimize \(z\) at \(-t/\sqrt3\). Integrating the
first term over all \(u\) would give \(1/2\) by symmetry, the discarded
negative \(u\) costs at most \(\overline\Phi(rt/\sigma)\), and the
reflected second term costs at most the same quantity. The lower
gap exceeds \(0.4867763\). The pressure difference is at most \(16D\).
The exterior source satisfies \(T_r(1_{B_R^c}C)(x)\le2p\).
For \(y\in B_2\), \(|x|=s\ge R_0\), the relative Mehler density obeys
\[
 M_r(x,y)\le G(s)=\frac{1}{1-(91/100)^2}
 \exp\left(\frac{4as-a^2(s^2+4)}{2(1-a^2)}\right),\qquad a=9/10 .
\]
The inner maximum is at \(y=2x/|x|\), as \(|x|/r>2\).
The resulting exponent numerator decreases in \(r\) on this range
and is negative, so replacing the numerator by its value at \(a\)
and the denominator by \(2(1-a^2)\) increases the exponent.
The function \(G\) decreases and \(G(R_0)<1/8\). Both signs of \(C\)
have mass at most \(D\) by BW1, so \(|T_r(1_{B_2}C)(x)|<D/8\).
Subtract these upper bounds from the appropriate lower gap. If all
inward transfers are at depths \(\le h\), their support is covered
by the three full strips of half-width \(h\) about the reference
supporting lines. Under the conditional Gaussian each strip has mass
at most \(2h\phi(0)/\sqrt{1-(91/100)^2}\). The factor \(|C|\le2\)
then gives the two asserted depth requirements.

For far transfers \(t\ge6/5\) a stronger necessary condition uses
the assigned label's score. Center the three prices. Then
\(\beta_j\ge-2(16D)/3\), and the winner rule gives
\(T_r1_{A_j}(x)\ge1/3+\beta_j\). The reference \(T_j\) is contained
in the negative normal halfspace, so \(T_r1_{T_j}(x)\le
\overline\Phi(at/\sigma_a)\). The exterior source \(e_j\) has
contribution at most \(p\), and its positive mass on \(B_2\) is at
most \(D/2\), giving core contribution at most \(D/16\). Hence
\[
 T_r(1_{B_R\setminus B_2}e_j)(x)
 \ge \tfrac13-\tfrac23(16D)-\overline\Phi(at/\sigma_a)-p-D/16
 > 9/100.
\]
Only the two incoming transfer half-strips toward \(j\) can supply
positive contrast there. If all those incoming transfers have depth
at most \(h\), their conditional mass is at most
\(2h\phi(0)/\sqrt{1-(91/100)^2}\). Thus the earlier annulus must
contain a positive mass of incoming transfers into that same label
at depth greater than \(23/500=0.046\).

At the first shell \(R=R_0\) the Mehler density from its inward
annulus is \(<8500\). To see this, write the exponent as
\[
 \frac{r}{2(1+r)}(|x|^2+|y|^2)-\frac{r}{2(1-r^2)}|x-y|^2
\]
and bound \(|x|\le R_0+1/100\), \(|y|\le R_0\) and \(r\le91/100\).
Consequently a far transfer in this shell requires more than \(7D/10\)
of incoming mass into its assigned label in the earlier annulus,
because \(9/(100\cdot8500)>7(3/200000)/10\).
This is impossible by balance, which caps that mass at \(D/2\).
A middle-depth transfer in the first shell requires positive
contrast mass \(\int_{B_{R_0}\setminus B_2}(e_j-e_i)_+\,d\gamma_2
>2D/5\). These first-shell numerical mass comparisons do not extend
unchanged to large radii.

There is also a signed source projection at such exterior points.
For each ordered transfer \(u\to v\), push its restriction of
\(\gamma_2\) in \(B_2\) onto its whole pair supporting line, preserving
its signed coefficient \(c_{ij,uv}=(\mathbf e_j-\mathbf e_i)
\cdot(\mathbf e_v-\mathbf e_u)\). Call the signed sum \(\mu_{ij}\).
Uniformly on \(|x|\ge R_0\),
\[
 \left|T_r(1_{B_2}C)(x)-\int M_r(x,y)\,d\mu_{ij}(y)\right|
 \le
 \frac{2D(75D)}{8(1-(91/100)^2)}
     \left[\frac{91}{100}R_0+\left(\frac{91}{100}\right)^2(75D)\right]
 <9\cdot10^{-8}.
\]
In fact the derivative along each projection segment is bounded by
\(G(|x|)(r|x|+r^2(75D))/(1-r^2)\). The segment stays in \(B_2\),
and its normal coordinate has absolute value at most \(75D\) by BW2.
Both \(G(s)\) and \(sG(s)\) decrease for \(s\ge R_0\).
The sum of the core masses times the absolute coefficients is
at most \(2D\). This estimate applies without a graph representation
and retains both signs of each transfer.

## ES3. Shallow shell transfers force an adjusted trace

Now assume all inward annular transfers in \(B_R\setminus B_2\)
have depth at most \(3/2500\). If a shell point \((z,t)\) is
transferred \(i\to j\), ES2 gives \(t<7/20\). Then
\[
                         H_{ij}(z)\le-t/6.
\]
On the path \((z,s)\), \(0\le s\le t\), one has
\(z\ge z_*=\sqrt{R_0^2-(7/20)^2}\). The normal derivative of
the binary reference contrast is \(2r\phi(rs/\sigma)/\sigma\).
Replacing that binary partition by the simplex changes its contrast
only in the spectator, a subset of the negative tangential halfspace.
The conditional normal derivative error is at most
\((r/\sigma)\sqrt{2/\pi}\,\overline\Phi(rz/\sigma)\) by independence
of the two normal coordinates. Thus the reference derivative is
bounded below by
\[
 \frac r\sigma
 \left[2\phi\!\left(\frac{(91/100)(7/20)}{\sqrt{1-(91/100)^2}}\right)
        -\sqrt{2/\pi}\,\overline\Phi\!\left(\frac{az_*}{\sigma_a}\right)\right].
\]
The exterior derivative error is at most
\((2r/\sigma)[q+(7/20)\sqrt p/z_*]\) by ES1, resolving the transfer
normal into radial and tangential directions at \((z,s)\).
The earlier annular strip error is at most
\[
 \frac{12rh}{\sigma\sqrt{1-(91/100)^2}}\,
 \sqrt{\phi(1)^2+(2/\pi)\phi(0)^2},\qquad h=3/2500 .
\]
For this bound, project \(W\) to each strip normal and its orthogonal
complement. The conditional expectation of the absolute transfer-normal
coordinate is bounded by \(|u||W_\parallel|+|v|\sqrt{2/\pi}\)
with \(u^2+v^2=1\). The one-dimensional Gaussian interval length
is at most \(2h/\sigma\). Apply \(|w|\phi(w)\le\phi(1)\),
\(\phi(w)\le\phi(0)\), and Cauchy–Schwarz. Sum over the three strips
and use \(|C|\le2\).
Finally, the core has \(M_r(x,y)<1/7\) on this normal segment, by
the same bound as ES2 with \(s\ge z_*\). Since \(|W\cdot n_{ij}|\le
(2+(91/100)(7/20))/\sqrt{1-(91/100)^2}\) for its source points, its
derivative error is at most \(r/\sigma\) times this last coefficient
times \(2D/7\). The checker gives an adjusted normal derivative
strictly greater than \(1/6\) after all three errors. Integration
from the reference line and the winner inequality prove the trace bound.

## ES4. Rigidity when each reference line has exact trace on an interval

Assume for each pair that \(H_{ij}=0\) on a nontrivial interval of the
reference supporting line. Then \(A=T\) up to null sets. In particular
this excludes a compact defect, a defect supported outside \(B_2\),
and a defect with any full clean radial annulus. Each such assumption
supplies exact ties on open ray intervals by continuity of the scores
and by the presence of the two assigned labels on the two sides.
Real analyticity of the Gaussian scores extends each adjusted tie along
the full reference line.

There are first no transfers in \(B_{R_0}\). The pressure and BW1 give
\(U_{ij}(x)<0.175477\) for a transfer there. A transfer with \(z\ge0\)
and \(t\ge1/4\) has gap greater than \(0.1971375\), by the reflection
formula. If \(z<0\) and \(t\ge1\), the far-depth formula in ES2 gives
gap greater than \(0.46\). If \(z<0,\ t\in[1/4,1]\), then \(|x|^2\le4/3\).
The pressure and BW1 there give an upper gap less than the (DT1)
floor \(g_a(1/4)\), where
\(g_a(t)=[\Phi(2at/\sigma_a)-1/2]/2\).
Thus all remaining transfers in this ball have \(t<1/4\).
The reference gap divided by \(t\) is at least \(g_a(1/4)/(1/4)
>0.6981015\) by concavity. Along the normal path from the projection
of \(x\), the error derivative is bounded by
\[
 2D\,\frac{\exp(R_0^2/2)}{1-(91/100)^2}
 \left[\frac14+\frac{e^{-1/2}}{\sqrt{1-(91/100)^2}}\right]<0.600326.
\]
For the kernel derivative, write
\(\partial_n\log M_r(x,y)=x\cdot n+(r/(1-r^2))(y-x/r)\cdot n\)
and use the completed-square formula for \(M_r\).
The absolute mass of the contrast is at most \(2D\).
The exact trace equality at the projection point therefore forbids
the transfer.

If \(A=T\) in \(B_R\) for \(R\ge R_0\), the inward annular discrepancy
is zero. ES2 excludes all transfers of depth at least \(7/20\) in
the next shell, and ES3 then excludes nonzero-depth transfers since
\(H_{ij}=0\). Therefore \(A=T\) in \(B_{R+1/100}\).
Inducting from \(R_0\) proves the claim without any control of a
putative farthest component.

## ES5. A finite signed-trace test

For \(R=R_0+n/100\) with \(n\ge0\), let
\[
 \epsilon=\max_{i<j}\sup_{-1\le z\le R}|H_{ij}(z)|.
\]
If \(11\epsilon\le3/2500\), every transfer in \(B_R\) has depth
at most \(11\epsilon\), and hence
\[
 D \le 66\phi(0)\epsilon+e^{-R^2/2}<27\epsilon+e^{-R^2/2}
 \quad\text{if }\epsilon>0 .
\]
For \(B_{R_0}\), use the same preliminary depth bound \(t<1/4\)
as in ES4. The difference between the reference gap per unit depth
and the error derivative exceeds \(1/11\). A transfer therefore
requires \(|H_{ij}(z)|>t/11\). Its projection satisfies
\(-1\le z\le R_0\). For each succeeding shell ES2 and ES3 then
imply \(t\le6\epsilon\). This proves the claimed depth bound
through \(B_R\) by induction. Its mismatch is in the three full
strips, whose total Gaussian mass is at most \(66\phi(0)\epsilon\).
The planar radial tail is \(e^{-R^2/2}\).

In particular for \(R=16\) a candidate at \(D\ge10^{-53}\) must
have \(\epsilon>(10^{-53}-10^{-55})/27\) if its trace satisfies the
smallness hypothesis, using the directed \(e^{-128}<10^{-55}\).
If the smallness hypothesis fails this necessary trace lower bound is
automatic. This test couples the full signed trace over a finite
observation range to the label mismatch. It supplies no assertion that
an arbitrary stationary winner has such a small trace.

## Remaining scope

An arbitrary winner in this distance annulus has no known exact trace
on even one reference interval. Near-trace control only yields an
upper bound on the transfer thickness in ES3. The preceding argument
also allows an inward annular transfer thicker than \(0.0012\),
which can source a depth-\(0.35\) exterior transfer. It does not bound
intermediate transfers in \(B_{3.9}\setminus B_2\) sufficiently for a
complete annulus exclusion. The signed projection error, in contrast,
is below \(9\cdot10^{-8}\) everywhere outside \(B_{3.9}\).

Replay from the canonical checkout with
`.venv/bin/python research/plurality-stability/check_three_cell_exterior_support_trace.py`.
The analytic inputs are the pair reflection formula, DT1, and directed
BW1–BW2. The spatial posterior integrals require no numerical optimizer.
