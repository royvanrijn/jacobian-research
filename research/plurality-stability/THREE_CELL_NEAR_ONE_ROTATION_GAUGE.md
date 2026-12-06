# Relative slope current and the fitted rotation gauge

Let \(A\) be a balanced planar Gaussian noise-stability maximizer
with \(S'_r(A)\le S'_r(T)\) for the regular simplex \(T\). Suppose
its linear score regret from a centered simplex is \(L_1\le10^{52}e\).
The [linear-regret exterior comparison](THREE_CELL_NEAR_ONE_LINEAR_REGRET_EXTERIOR.md)
and [relative seam estimate](THREE_CELL_NEAR_ONE_RELATIVE_SEAM.md)
supply the hypotheses and notation below. We prove that \(A\) is the
simplex up to rotation, relabelling and null sets. The noise length is \(e=\sqrt{2(1-r)}\) and
\(\sigma=e\sqrt{(1+r)/2}\). Powers of \(e\) refer to this noise length. In particular
\(10^{-368}\le e\le 10^{-165}\). Write \(s_0\) for the common cut in the old tangent
coordinates, so \(7\cdot10^{11}\ell\le s_0\), \(q=8s_0/5<5\cdot10^{-26}\), and
\(|p|\le768\ell\). The fitted orientation differs from the old one by
\(|\vartheta|<4\cdot10^{-10}\).

## Global outgoing graphs

For each old tangent \(t\in[s_0/2,6.1]\), every actual tie on its outgoing binary tube lies on
one ordinary graph, and its slope has magnitude at most \(1/1000\). To see this, use the
[weighted long-collar
proof](THREE_CELL_NEAR_ONE_RELATIVE_SEAM.md#long-binary-collars-using-a-weighted-two-track-test)
at the tie with actual-tie noise-coordinate half-width \(b=\min(t/8000,10^{-28})/e\), physical
center norm at most seven, and \(T=100(b+1)\). Here the binary support radius
\(e(8\cdot10^{93}+8T)\) is less than \(.11t\), since the first summand relative to \(t\) is at
most \(4\cdot10^{82} e^{2/3}\). This ball remains in the same binary ray neighborhood. The
proof of the weighted long collar uses the same \(b_0,U_0,H\). The RF1 factor
\(eR\le4\cdot10^{-26}\), with \(M+1\le8\), now gives normalized force error less than
\(4\cdot10^{-19}\). The Gaussian weight ratio at the two cuts differs from one by less than
\(10^{-23}\). The RF2 calibration remains below \(3\cdot10^{-18}\), since the first term
dominates and all physical center errors are still below \(10^{-160}\) in AF23. The weighted
one-fill average in the same proof changes its factor from \(\exp(2eT+e|z|)\) to the valid
\(\exp(16eT+8e|z|)\), and its bound \(2.52T\) is unchanged. The local stop and two-track
arguments are therefore unchanged.

Every tie below physical radius \(1/4\) has depth at most \(256\ell\). For ties of radius in
\([1/4,6.2]\), use a test disk of radius \(\min(\delta/2,10^{-16})\) for a tie at depth
\(\delta\). The desired depth bound already holds when \(\delta<8e\). Its density is at least
\(10^{-10}\). The phase-density inequality gives \(L_1\ge 10^{-10}\delta^3/131072\) if
\(\delta\le2\cdot10^{-16}\), and the other branch at radius \(10^{-16}\) is impossible. Thus
the depth is less than \(6\cdot10^{-33}\). Both depth bounds are less than \(10^{-4}eb\) in
their respective ranges. The two graph points at local intrinsic tangent coordinates \(\pm
b/2\) therefore show that the old normal projection of the tie's tangent has magnitude less
than \(3\cdot10^{-4}\). The same comparison applies to all ties. Any two ties on the same old
tangent fiber would be within \(2\cdot10^{-4}eb\). The local graph in the actual tie square
has a single crossing on that old-normal line, because the projection onto the old tangent is
strictly monotone. Existence and consistent orientation follow from the two pure sides of the
binary cone. This proves the claimed finite graph, using uniqueness to patch actual-tie
charts.

The small-radius version of [(EG2)](THREE_CELL_EXTERIOR_BINARY_GRAPH_PROPAGATION.md) then
gives a single graph with slope at most \(1/4\) up to infinity, including any compact
component outside its cutoff. Here take \(R=s_0\), and use the orientation already obtained on
\(2R\le |x|\le8R\). The binary cones outside \(R/2\) were proved in the linear-regret result.
The proof of (EG2) for binary cones is unchanged when \(R\le1\) and \(\sigma/R\) is very
small, for the following quantitative reasons. For \(s\ge7.9R\) its crossing segments have
length bound \(L+\sigma<.66s\) using \(\sigma/R<10^{-20}\), and hence their conditional
positive current is at least \((\pi\sigma)^{-1}\exp[-(.66s)^2/(2\sigma^2)]\). All unflipped
negative same-tag points in the interior are more than \(.7s\) from the conditional mean, and
so are all other tags. On any line of projection coordinate \(a\), choose the actual sign-test
point of (EG1) at distance \(10^4(1+|a|)\) with the indicated sign. Its contrast has modulus
at least \(1/4\) by pure exterior conical geometry and the price bound. The complex Gaussian
growth estimate from (EG1) and Jensen on the disk of radius \(2(10^4(1+|a|)+L)\) give at most
\(10^{10}(1+|a|+L)^2/\sigma^2\) zeros on \([-L,L]\). Thus projected length in a ball of radius
\(u\) is at most \(10^{12}(1+u)^3/\sigma^2\). Conditional annular summation gives the adverse
current bound \(10^{15}\sigma^{-4}(1+s)^3\exp[-(.7s)^2/(2\sigma^2)]\), counting all tags. The
ratio to the positive current is less than
\(10^{16}\sigma^{-3}(1+s)^3\exp[-.02s^2/\sigma^2]<1/10\). For the last step use
\(s/\sigma\ge10^{12} e^{-2/3}\) and, for \(s\ge1\), absorb \((1+s)^3 \le8(s/\sigma)^3\) in
half the exponent. The normalized estimates use no bound \(R\ge20\); that earlier bound was
needed to remove foreign labels, already available here. The exact translation identity and
sign flip of (EG1), followed by positivity of the score's two directional derivatives, give
the unique exterior graph. Its overlap with the finite graph identifies the full outgoing
branch.

In the fitted ray frame write the graph as \(u=f(s)=a+h(s)\), \(a=n\cdot p\). It is a graph
from \(s=c=3s_0/4\) to infinity, by the old global graph and the rotation bound. On this whole
domain its slope has modulus less than \(.26\), and on \([c,6.05]\) it has modulus less than
\(1/500\). The old and new exact crossing at the hard cut has fitted tangent
\(b_*=s_0\cos\vartheta+h_{\rm old}(s_0)\sin\vartheta\), so \(h(b_*)=0\) and
\(|b_*/s_0-1|<3\cdot10^{-19}\).

## Relative estimates on the graph

Put \(J=J_{\rm ph}\), \(M=M_\circ\), and \(\delta=\gamma_2(A\ne Y)\). Define \(w=f'\) and
extend \(f\) to the left of \(c\) by its constant value at \(c\). On every fitted normal fiber
above \(c\), the interval between \(a\) and \(f(s)\) is an actual transfer interval because of
the binary tube and the two pure phases. Write \(m_a^B(s)=-\int_0^{h(s)}\phi(a+u)\,du\) for
this full graph. Then \(\int_c^\infty \phi(s)|m_a^B(s)|\,ds\le\delta\). On the right of a hard
old section, the exterior transfer is a subset of this interval and has its one sign. Thus
\(\delta_{\rm out}\le \sum_j\int \phi |m_{a,j}|\le 3\sqrt M\) by (MR3). The compact pinning
gives
\[
  \eta_{\rm in}\le 2000 q^{3/2}e^{-1/2}\sqrt J,\qquad
  \delta\le 2000 q^{3/2}e^{-1/2}\sqrt J+3\sqrt M. \tag{RGA}
\]
Indeed use \(m\le3000(q/e)^{3/2}\sqrt{J_{\rm in}}\), \(\eta_{\rm in}\le e^2 m/(2\pi)\), and
\(J\ge e^2 J_{\rm in}/10\).

Let \(V_A=(1_{A_i}-1_{A_j})/2\) be the actual tagged pair contrast of the ray. Let \(B_*
=1_{u>a}-1/2\), \(V_Y\) the translated tripod contrast, and \(B_f=1_{u>f(s)}-1/2\). In the
finite graph range the actual adjusted score is constant on \(X(s)=(s,f(s))\), and
\[
 \partial_u T_rV_A(X(s))>1/(5e)\qquad(c\le s\le6.04).
\]
Use the binary graph within distance \(s_0/100\), the normal conditional derivative formula as
in RS1, and \(|Z|\le1\) in the independent tangent conditional. The first contribution is at
least \((r/\sigma)\phi(.01)\Pr(|Z|\le1)>.25/e\). The exterior derivative tail is smaller than
\(.01/e\).

The spectator \(\Xi=V_Y-B_*\) is odd across \(u=a\) and supported behind the fitted apex
\(p_T=\tau\cdot p\) in its tangent coordinate. For every \(u\) and \(s\ge c\), differentiating
the conditional Gaussian gives
\[
 |\partial_u T_r\Xi(s,u)|+e|\partial_s\partial_u T_r\Xi(s,u)|
 \le 10e^{-1}\exp[-s^2/(20e^2)].
\]
For example, the mixed derivative uses the full absolute normal first moment and the truncated
tangent first absolute moment \(\phi((rs-p_T)/\sigma)\). The tangential derivative vanishes at
\(u=a/r\) by oddness. It is consequently bounded at \(X(s)\) by
\(20e^{-2}(|h(s)|+e^2|p|)\exp[-s^2/(20e^2)]\). In the finite window, differentiate the actual
score along the graph, compare \(V_A\) to \(V_Y\), and note that \(B_*\) has zero tangent
derivative. The Gaussian-relative derivative estimate there is at most \(10^8 e^{-3}\delta\)
in physical coordinates. This and the preceding estimates give \(|w(s)|\le 10^9
e^{-2}\delta+100 e^{-1}(|h(s)|+e^2|p|)\exp[-c^2/(20e^2)]\). Since \(h(b_*)=0\), integration
over at most seven units and absorption yield
\[
 |h(s)|+|w(s)|\le D_\infty:=10^{12}e^{-2}\delta+e^{100}|p|\qquad(c\le s\le 6.03). \tag{RGB}
\]
The graph extension satisfies \(\|B_f-B_*\|_{L^1(\gamma_2)}\le \delta+|h(c)|\).

## Exact current and its relative forcing

The tangent derivative of the actual price vanishes. The physical conditional integral for the
graph extension gives
\[
 \gamma_2(X(s))\frac d{ds}T_r B_f(X(s))
 =\int_{\mathbb R} K(s,t)(w(s)-w(t))dt ,
 \qquad K(s,t)=r\,\pi_r(X(s),X(t)).
 \tag{RGC}
\]
Here \(\pi_r\) is the joint planar Gaussian density. To verify the equality, differentiate the
normal conditional CDF after substituting \(t=rs+\sigma z\) in its tangent integral. The
factor \(r/\sigma\) from the derivative and \(1/\sigma\) from the tangent conditional give
\(r/\sigma^2\). In particular \(K\) is symmetric. For any cut \(S\ge .9s_0\), integration
above the cut gives
\[
 \int_{x<S<y} K(x,y)(w(y)-w(x))\,dx\,dy
 =\int_S^\infty \gamma_2(X(s))\frac d{ds}T_r B_f(X(s))\,ds. \tag{RGD}
\]
This sign comes from taking the derivative at the right variable. The integral is absolutely
convergent by the bounded slopes and the joint Gaussian.

The right side has absolute value at most
\[
 10^{30}e^{-6}(\delta+|p|)\exp[-S^2/(40000e^2)]
 \qquad(.9s_0\le S\le6.02). \tag{RGE}
\]
Here are relative bounds for the whole, unbounded integration range. Subtract the constant
actual price, then decompose \(B_f-V_A=g-\Xi\) with \(g=(B_f-B_*)-(V_A-V_Y)\). At \(X(s)\) the
bracket \(g\) vanishes within radius \(s/20\): the graph is actual there since \(s-s/20>c\),
and both reference and actual assignments use their same two labels. Its \(L^1(\gamma_2)\)
norm is at most \(2\delta+D_\infty\). For any such tail-supported \(g\) and unit \(v\),
\[
 \gamma_2(x)|\partial_v T_rg(x)|
 \le 100e^{-3}\exp[-s^2/(20000e^2)]\,\|g\|_{L^1(\gamma_2)} .
\]
Indeed \(M_r(x,y)=\sigma^{-2}\exp(|x|^2/2-|x-r y|^2/(2\sigma^2))\). On the distant support
\(|x-r y|\ge s/25\) and \(|x|\le50|x-r y|\). Differentiating this formula, bounding its linear
factor by a wider Gaussian, and multiplying by \(\gamma_2(x)\) gives the bound including for
unbounded \(s\). The angular graph slope is bounded, so the derivative direction \((1,w(s))\)
loses at most a factor two. Integrating gives (RGE)'s contribution for the bracket.

For the tangential spectator, use \(|h|\phi(a+h)\le2|m_a^B|\), which follows by the minimum
density on the interval with endpoints \(a,a+h\) and \(|a|<10^{-30}\). The term \(e^2 |p|\)
integrates against a Gaussian, and \(\int_c^\infty \phi|m_a^B|\le\delta\). For the normal
spectator factor containing \(w\), define
\[
 Q(s,H)=\int_0^H \gamma_2(s,a+u)\partial_u T_r\Xi(s,a+u)\,du.
\]
Then \(\gamma_2(X(s))w(s)\partial_u T_r\Xi(X(s))=d_s Q(s,h(s))-\partial_s Q(s,h(s))\).
Integrate by parts on \([S,\infty)\). The boundary at infinity vanishes by Gaussian tails. The
boundary at \(S\) is controlled by (RGB) and the spectator tail. The integral of \(\partial_s
Q\) is at most \(20e^{-2}\int_S^\infty (s+1)e^{-s^2/(20e^2)}\phi(s)|m_a^B(s)|ds\), because the
marginal derivative gives a factor \(|s|\). This is bounded by
\(40e^{-2}\delta\exp[-S^2/(40e^2)]\). These computations prove (RGE). The pointwise derivative
in (RGC) in the finite part \([.9s_0,6.02]\) has the same upper bound with
\(\exp[-s^2/(40000e^2)]\) by using (RGB) for the normal spectator term.

## Local inversion with a current bound

For bounded \(\widetilde w\) and a symmetric kernel \(\widetilde k\) on the real line, assume
\[
 |\widetilde k(x,y)-\phi(x-y)|\le \kappa(1+(x-y)^2)\phi(x-y),\quad \kappa\le10^{-5}.
\]
Suppose both \(\widetilde q(s)=\int\widetilde k(s,t)(\widetilde w(s)-\widetilde w(t))dt\) and
the signed current \(\int_{x<s<y}\widetilde k(x,y)(\widetilde w(y)-\widetilde w(x))dxdy\) have
absolute value at most \(\varepsilon\) for \(|s|\le L\), \(L\ge128\). Then
\[
 \operatorname{ess\,osc}_{[s-1,s+1]}\widetilde w
 \le 20 \left(\|\widetilde w\|_\infty\exp[-L/40]+\varepsilon\right)
 \quad(|s|\le L/2). \tag{RGF}
\]
For completeness, write \(K_0=\phi-\widetilde k\) and \(z=H*\widetilde w\) as in (AF18). The
signed current for \(\phi\) equals \(z'\): integrate in the left variable for the \(y\)-term
and in the right variable for the \(x\)-term, using
\(H'(t)=-\operatorname{sgn}(t)\overline\Phi(|t|)\). Thus \(|z'|\le \varepsilon+|C_{K_0}|\)
inside the observed range. In the proof of RS2 use \(b(s)=\|\widetilde
w\|_\infty\exp[-\min((L-|s|)_+,L/4)/10]+\varepsilon\). Its translation inequality and the
neighboring-window chain give \(|E_{K_0}|,|C_{K_0}|\le100\kappa \mathcal M b\), where
\(\mathcal M=\sup\operatorname{osc}(\widetilde w)/b\). Inside depth two the oscillation of
\(J_1=z+\widetilde q+E_{K_0}\) on the two-unit window is at most \((4+450\kappa\mathcal M)b\),
by the inequality for \(z'\). Outside it is at most \(3\|\widetilde w\|_\infty\le4b\) from
\(J_1=(\delta_0-G_0)*\widetilde w\). Invert by the same positive \(S\) with \(\int
\exp(|t|/10)dS(t)<3\). It gives \(\mathcal M\le12+1350\kappa\mathcal M<20\), proving (RGF).

For any physical observation \(s_*\in[.92s_0,6.01]\), let \(4eL=\min(s_0/100,10^{-30})\), use
\(x=(s-s_*)/e\), and normalize \(K\) by the same RS1 factor as in the exact slope equation.
Explicitly the normalized kernel is
\[
 k_G(x,y) =
 a_0^{-2}\phi(x-y)\exp[-(f(s)-f(t))^2/(2e^2)]
 \exp\left[\frac{|X(s_*)|^2}{2}-\frac{|X(s)+X(t)|^2}{8a_0^2}\right],
 \qquad a_0^2=(1+r)/2 .
\]
For both \(|x|,|y|\le2L\), the slope \(|f'|\le1/500\) and small physical window imply
\(|k_G-\phi|\le10^{-5}(1+|x-y|^2)\phi\). Patch the kernel to \(\phi\) when either endpoint is
outside this square, and patch \(w\) to zero outside \([-2L,2L]\). The current and forcing in
\([-L,L]\) are bounded by \(e^{80}(\delta+|p|)\). The exact current equals the integral in
(RGD) divided by \(r\phi(0)\gamma_2(X(s_*))\). The exact forcing uses the corresponding
derivative in (RGC) with a factor \(e\). They have the claimed bound by (RGE). The following
relative tail estimate validates the patches.

For physical \(x<z<y\) with \(|z|\le7\), or for fixed \(|x|\le7\) and arbitrary \(y\),
derivatives of the exact Gaussian formula for \(K\) give
\[
 |K|+|\partial_x K|+|\partial_y K|
 \le 10^{100}e^{-4}\exp[-(x-y)^2/(3e^2)]\min\{\omega(x),\omega(y)\},
 \quad \omega(t)=\phi(t)\min\{\phi(f(t)),\phi(a)\}.
\]
Indeed \(f\) is globally \(.26\)-Lipschitz and \(|f(t)|\le|t|/3+1\), while
\(|x|,|y|\le7+|x-y|\) on the indicated region. Drop the negative midpoint/normal-difference
exponent in \(K=r\pi_r\). The derivative has at most \(C e^{-4}(1+|x|+|y|)\) as factor.
Dividing by \(\omega(t)\) costs a factor at most \(C\exp(100+2(x-y)^2)\), absorbed in the
widened difference Gaussian. This also proves the same estimate with any larger constant used
in the displayed bound.

In the omitted current the endpoints have separation at least \(eL\). Split it into the
rectangles \(x\le s_*-2eL,\ y\ge z\) and \(s_*-2eL\le x\le z,\ y\ge s_*+2eL\). In each
\(w(x)\) or \(w(y)\) term integrate by parts in its own variable with primitive \(h\).
Cut-coordinate values of \(|h|\) are bounded by \(D_\infty\). Infinite endpoints vanish and
\(\int |h|\omega\le \int\phi|m_a^B|\le\delta+D_\infty\). Gaussian tail integration with the
displayed derivative bound gives at most \(10^{110}e^{-8}(\delta+D_\infty)\exp[-L^2/6]\) in
normalized coordinates. The omitted forcing uses the same integration in its far variable, and
uses \(D_\infty\) for the factor fixed at the observation. The patched Gaussian contributes
just a Gaussian tail times \(D_\infty\). Since \(L>10^{97}\), (RGB) and \(e\ge10^{-368}\)
absorb all polynomial factors into the stated \(e^{80}(\delta+|p|)\).

Applying (RGF), then chaining intervals of physical length \(e\), proves for all fitted rays
\[
 |w(s)-w(b_*)|\le e^{50}(\delta+|p|)\qquad(.93s_0\le s\le6). \tag{RGG}
\]
The exponential factor involving \(L\) dominates \(e^{80}\) after (RGB), and there are at most
\(10/e\) neighboring intervals in a chain. All actual slopes here are continuous because the
binary normal derivative is positive.

## Cancellation of the three affine prices

The no-gauge through-tangent-20 estimate retains an explicit debit \(16k\mathfrak g^2\) in the
high-profile branch. Without any geometry of the common angle,
\(\mathfrak g^2\le 5M+3\eta_{\rm in}^2\) in that branch: apply Cauchy--Schwarz to the sum of exterior \(s\)-moments and add the old \(1.4|p|+\eta_{\rm in}\) errors, using \(|p|\le .01\sqrt M\). If \(J\ge10^4eM\) then \(16k\mathfrak g^2\le .01J\) after (RGA), up to a further negligible \(48k\eta_{\rm in}^2\). Thus the relative seam comparison is strict in this case without estimating the angle. In the remaining case \(J<10^4 eM\), (RGA) gives \(\delta\le 4\sqrt M\), since \(q\) is tiny (even the weaker \(2.1\cdot10^5\sqrt M\) would suffice). So (RGG) bounds slope error by \(e^{40}\sqrt M\).

Set \(d_j=w_j(b_j)\) in the fitted frame. Each graph agrees relatively with its affine line
\(f_j^L(s)=a_j+d_j(s-b_j)\), with difference bounded by \(e^{40}\sqrt M |s-b_j|\) for
\(.93s_0\le s\le6\). The full exterior graph transfers occur for \(s\ge2s_0\) in this range,
because their old tangent is on the outer side of the observed hard section. On \([1/2,1]\)
the centered mass magnitude is at least \(.39|h_j(s)|\), so \(|d_j|\le20\sqrt M\). Also
\(|d_j|\le1/500\) absolutely. At the true crossing \(s=b_j\), compare the exact contrast to
this affine line. On the observed neighborhood the conditional normal CDF is
\(1/\sigma\)-Lipschitz and \(\mathbb E|t-b_j|/\sigma\le2\), so the error there is at most
\(2e^{40}\sqrt M\). Outside a ball of radius \(s_0/100\) use the relative Mehler Gaussian
tail, comparing first to the fitted tripod and its horizontal binary halfplane. The difference
of the affine and horizontal binary halfplanes has Gaussian mass \(O(|d_j|)\), and the
spectator from the fitted tripod is odd: its averaged value at the crossing has error
\(O(e|p|\exp[-s_0^2/(100e^2)])\) by the normal conditional mean displacement \(d_0 a_j\).
Hence the total pointwise score error is at most \(e^{35}\sqrt M\).

The exact adjusted binary price of the affine line at its crossing, before subtracting the
actual contrast price, is
\[
 \Phi\left(-k\,\frac{a_j-d_j b_j}{\sqrt{1+d_j^2}}\right)-\tfrac12.
\]
This is the affine normal-offset formula for the upper half contrast. The three actual
contrast prices are cyclic differences, divided by two, hence their sum is zero. Since \(k\ge
e/3\), Taylor expansion and the relative score errors give
\[
 \left|\sum_j\frac{a_j-d_jb_j}{\sqrt{1+d_j^2}}\right|
 \le 10^3 e^2\sqrt M .
\]
The cubic Taylor error is harmless even as \(M\to0\): all three arguments before
multiplication by \(k\) have size at most \(|p|+20q\sqrt M\le .011\sqrt M\). Now \(\sum
a_j=0\), \(|p|/s_0<1.1\cdot10^{-9}\), \(|b_j/s_0-1|<3\cdot10^{-19}\), and
\[
 \frac1{s_0}\sum_j \frac{d_j^2}{2}(|a_j|+|d_j|b_j)
 \le \frac{60\sqrt M}{2}\,\frac1{500}\left(1.1\cdot10^{-9}+\frac{1.001}{500}\right)
 <.00013\sqrt M .
\]
The Taylor error \(10^3e^2/s_0\) and the \(b_j\)-ratio errors are below \(10^{-8}\). This
proves \(|\sum d_j|<.00014\sqrt M\).

On \(2s_0\le s\le6\), use \(m_{a,j}(s)=-\int_0^{h_j(s)}\phi(a_j+u)\,du\). The fitted height
bound below six is \(|h_j|\le10^{-7}\), by the old quantitative depth and the small rotation.
Hence \(|m_{a,j}+\phi(0)h_j|\le 10^{-12}|h_j|\). The small tangential intercepts \(d_j b_j\)
and the missing moments on \(s<2s_0\) cost less than \(10^{-20}\sqrt M\), using \(\|\mathbf
m_a\|_{L^2}\le e^{2|p|}\sqrt M\) and \(\int_0^{2s_0}s^2d\gamma_1=O(s_0^3)\). The tails from
\(s>6\) cost less than \(.0004\sqrt M\) by Gaussian Cauchy--Schwarz. The affine slope sum and
these errors imply
\[
 \left|\sum_j\langle s,m_{a,j}\rangle\right|<.001\sqrt M .
\]
The exact centroid identity now gives \(|\mathfrak g|\le .001\sqrt M+1.4|p|+\eta_{\rm
in}<.016\sqrt M\), so the required \(\mathfrak g^2\le M/400\) follows. The high-profile
estimate now has the required gauge in the small core energy case. The large core energy and
low-profile cases use the separate absorption estimates above and in the relative seam
comparison. Their strict inequalities force the simplex.
