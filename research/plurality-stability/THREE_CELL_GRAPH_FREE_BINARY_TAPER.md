# Ordinary binary taper without graph hypotheses

A thin binary shell about a fitted tripod permits annular gluing even when its
fibers have multiple transitions. The estimate below retains the
\(H^2/L\) error of the graph taper, where \(H\) is the shell's normal half-width
and \(L\) is the tangential taper length. The comparison uses ordinary
binary assignments throughout.

[Graph taper and weighted shell geometry](THREE_CELL_NEAR_ONE_TAPERED_SHELL.md)
· [Weighted tripod pinning](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)
· [Phase clearing](THREE_CELL_REGRET_PHASE_CLEARING_AND_CUTS.md)

## Binary strip estimate

Let \(\phi\) be the standard one-dimensional Gaussian density. Use
tangential coordinate \(s\) and normal coordinate \(u\). For almost every
\(s\), let \(A_s\) be a measurable binary indicator which equals
\(H_0(u)=1_{\{u>0\}}\) outside \([-H,H]\), where \(0<H\le1/10\).
For \(c\in(0,1]\) define \(A_s^c(u)=A_s(u/c)\), and let \(A_s^0=H_0\).
For a symmetric interval \(J\) containing \([-2H,2H]\), let
\[
 D_{s,t}(a,b)=
 \iint\phi(u-v)1_J(u-v)
 \big[|A_s^a(u)-A_t^b(v)|-|H_0(u)-H_0(v)|\big]\,du\,dv .
\]
This is finite because each scaled defect is supported in \([-H,H]\).
The choice \(J=\mathbb R\) is allowed, and \(J\) may depend on \(s,t\).
For \(\theta_s,\theta_t\in[0,\pi/2]\), set \(a=\cos^2\theta_s\) and
\(b=\cos^2\theta_t\). Then
\[
 D_{s,t}(a,b)+D_{s,t}(1-a,1-b)-D_{s,t}(1,1)
 \le13\phi(0)H^2(\theta_s-\theta_t)^2.                   \tag{GT1}
\]
In particular a linear taper of \(\theta\) from \(0\) to \(\pi/2\) on
a tangent interval of length \(L\), constant on either side, yields
\[
 \iint\phi(s-t)\big[D_{s,t}(a,b)+D_{s,t}(1-a,1-b)
                       -D_{s,t}(1,1)\big]\,ds\,dt
 \le 13H^2/L .                                         \tag{GT2}
\]
For \(J=\mathbb R\) the combined integral is finite by cancellation on
pairs with the same pure rule, the uniform bound on the normal fiber
defects, and the finite first moment of \(\phi\). The same argument
applies for the indicated displacement truncations.

Write \(g_s=-\int(A_s-H_0)\), \(H_{g_s}(u)=1_{\{u>g_s\}}\), and
\(z_s=A_s-H_{g_s}\). Then \(|g_s|\le H\), \(\int z_s=0\), and
\((u-g_s)z_s(u)\le0\). Put
\[
 \rho_s(u)=|u-g_s||z_s(u)|,\qquad L_s=\int\rho_s\le4H^2 .
\]
The graph part of \(D_{s,t}(a,b)\) uses heights \(ag_s,bg_t\) and
the even convex function
\[
 F_J(c)=\int_J\phi(h)(|c+h|-|h|)\,dh,\qquad 0\le F_J''\le2\phi(0).
\]
Its contribution to the left side in (GT1) is at most
\(4\phi(0)H^2(\theta_s-\theta_t)^2\) by (TG2).

The remainder \(S(a,b)=D_{s,t}(a,b)-F_J(ag_s-bg_t)\) has two linear
terms and one cross term. Expanding binary disagreement as
\(A+B-2AB\), its term linear in the scaled \(z_s\) is
\[
 2a^2\int \rho_s(u)\int_0^1
             \phi\big(a[g_s+\tau(u-g_s)]-bg_t\big)\,d\tau\,du.
                                                               \tag{GT3}
\]
Indeed, subtract the convolution score at \(ag_s\) using \(\int z_s=0\).
The segment of integration for the score derivative lies within normal
displacement \(2H\) of \(bg_t\), so truncating to \(J\) leaves (GT3)
unchanged. The analogous formula holds for \(t\).

For \(|w|\le2H\) and \(0\le c\le1\),
\[
 c^2\phi(cw)\le c[1-(1-c)/2]\phi(w).
\]
To see this, bound \(c\exp((1-c^2)w^2/2)\) above by
\(c\exp(4H^2(1-c))\). Convexity of the exponential and
\(e^{4H^2}\le3/2\) bound the last expression by
\(c[1+(1-c)/2]\le1-(1-c)/2\).
Consequently the sum of (GT3) for common scales \(a,1-a\) leaves a
margin of at least \(2\phi(2H)a(1-a)L_s\) relative to scale \(1\).
Inserting \(b,1-b\) in place of the second scale moves the arguments
by at most \(H|a-b|\). Using \(|\phi'|\le2H\phi(0)\) on the segment
and \(a^2+(1-a)^2\le1\), this costs at most
\(4\phi(0)H^2|a-b|L_s\). The \(t\) term has the same bound with
\(b(1-b),L_t\).

For the cross term write \(Q(a,b)\) for the integral of the product
of the scaled \(z_s,z_t\) against the truncated normal Gaussian.
The slack contains \(-2Q(a,b)\). Subtract its kernel at both thresholds
using the two zero integrals. Twice applying the fundamental theorem of
calculus gives
\[
 Q(a,b)=\iint \rho_s(u)\rho_t(v)\int_0^1\int_0^1
    a^2b^2 K(a u_* - b v_*)\,d\tau\,d\xi\,du\,dv,
 \quad K(w)=-\phi''(w)=(1-w^2)\phi(w),
\]
where \(u_*=g_s+\tau(u-g_s)\), \(v_*=g_t+\xi(v-g_t)\). The sign follows
from the two inequalities \((u-g_s)z_s(u)\le0\) and
\((v-g_t)z_t(v)\le0\). All intermediate displacements lie in
\([-2H,2H]\). The formula also holds when one scale vanishes.

Here \(0\le K\le\phi(0)\) and \(|K'|\le6H\phi(0)\).
Each partial derivative of \(a^2b^2K(a u_*-b v_*)\) is bounded
in absolute value by \(3\phi(0)\). Comparing both terms to the
nearest complementary corners gives
\[
 |Q(1,1)-Q(a,b)-Q(1-a,1-b)|
 \le6\phi(0)L_sL_t\min(a+b,2-a-b).
\]
With \(p=(a+b)/2\), \(M_a=a(1-a)\), \(M_b=b(1-b)\) and
\(\delta=a-b\), the minimum is at most
\(4p(1-p)=2(M_a+M_b)+\delta^2\).
Combining the two linear costs and the cross term, with
\(L_s,L_t\le4H^2\) and \(\delta^2\le|\delta|\), gives
\[
 \begin{split}
 S(a,b)+S(1-a,1-b)-S(1,1)\le\phi(0)\big[
  &-(2e^{-2H^2}-96H^2)(M_aL_s+M_bL_t)\\
  &+52H^2|\delta|(L_s+L_t)\big].
 \end{split}
\]
The coefficient of the margin is at least one, since
\(2e^{-2H^2}-96H^2\ge 2-100H^2\).
Put \(\Delta=\theta_s-\theta_t\). The identity
\(|\delta|=|\sin(\theta_s+\theta_t)\sin\Delta|\) gives
\(|\delta|\le2\sqrt{M_a}|\Delta|+\Delta^2\), and also the same
bound with \(M_b\). Young's inequality then gives
\(52H^2|\delta|\le M_a/2+(52H^2+5408H^4)\Delta^2\).
The sorting contribution is at most
\[
 8H^2(52H^2+5408H^4)\phi(0)\Delta^2
       -\tfrac12\phi(0)(M_aL_s+M_bL_t).
\]
Thus (GT1) also holds with the last, nonpositive term retained on
its right. Adding the graph contribution proves (GT1), since
\(4+8(52H^2+5408H^4)\le12.4864<13\).
For (GT2) use
\(\int|\theta_{s+h}-\theta_s|^2\,ds\le h^2\int|\theta'|^2\),
\(\int h^2\phi(h)\,dh=1\), and \(\phi(0)\pi^2/4<1\).

## Transfer to a Gaussian weighted tripod shell

Use the shell geometry of (TG3). In noise coordinates let \(Y\) be a
regular tripod of apex \(v\), and let \(u\) be an ordinary partition.
Take a shell of middle radius \(s_*\in[R/4,2R]\) and half-width
\(W_{\rm sh}\) about \(p\), with \(|v-p|\le s_*/8\).
Assume \(u=Y\) off the three outgoing strips of half-width \(H\le1/10\)
in the shell. In each strip require that \(u\) uses only the two labels
of its reference ray. Choose \(D\ge1\) and \(L>8(D+H+1)\) with
\(L+10(D+H+1)<W_{\rm sh}\) and \(1000(L+W_{\rm sh}+D+H+1)<R\).

Use the two pure choices and the taper rectangles of (TG3). In each
rectangle replace the graph interpolation by the binary normal
dilations with scales \(a=\cos^2\theta_s\) for \(U\) and \(1-a\) for
\(V\), where \(s\) is its outgoing tangent coordinate. Off the
rectangles the hard circle uses \(U=u,V=Y\) inside and \(U=Y,V=u\)
outside. Normal dilation keeps changes within the original strip, and
its endpoint rules are exact. Thus the same rectangle and near-pair
geometry applies. These two partitions satisfy
\(m_U=|\{U\ne Y\}|<\infty\), \(m_V=|\{V\ne u\}|<\infty\), with both
change sets contained in \(B_{3R}(v)\).

Use ordered pairs with kernel \(G(x-y)w((x+y)/2)\), where the coordinates
are based at \(v\), \(G\) is the standard planar Gaussian density,
\(w(z)=\exp(-\nu\cdot z-\eta |z|^2)\), \(\eta>0\), and \(\sup w\le2\).
Let \(J_W(U)\) be the weighted cut of \(U\) relative to \(Y\) and
\(G_W(u,V)\) the weighted cut decrease from \(u\) to \(V\). If
\(B=(|\nu|+\eta(H+D))(H+D)\le1/2\), then
\[
 J_W(U)\le G_W(u,V)+78H^2/L+96BH(L+2D)
                    +4(m_U+m_V)e^{-D^2/8}.                   \tag{GT4}
\]
To check the displacement truncation, keep pairs with \(|x-y|\le D\)
and tangent displacement at most \(D/2\) in their common rectangle.
The normal displacement interval then has half-length at least
\(\sqrt3D/2>2H\). Any nonzero contribution from an omitted pair has
\(|x-y|\ge D/2\), since a contributing pair within distance \(D\) is
represented in a common rectangle by the geometry of (TG3).
Use the sum of the endpoint indicators of \(\{U\ne Y\}\) and
\(\{V\ne u\}\) to bound the absolute four-term defect there. The
two orders, the weight bound two and the planar Gaussian tail give
the last term in (GT4).

For retained pairs the contributing tangent positions lie within
the taper interval enlarged by \(D\) at both ends. At each pair of
tangent positions and fixed normal displacement, the four-term
defect has magnitude at most two and is supported where one endpoint
lies in \([-H,H]\). Its integral in the normal midpoint is therefore at
most \(8H\) in absolute variation. On that support the normal
midpoint weight differs from one by at most \(2B\); the tangential
factor is bounded by two. The error on one rectangle is at most
\(32BH(L+2D)\). After flattening the normal weight, apply (GT1) for
each fixed pair of tangent positions and its symmetric normal
displacement interval. The tangential midpoint factor is nonnegative
and at most two. The integral of the nonnegative bound in (GT1) gives
at most \(26H^2/L\) on one rectangle. Sum the three bounds.

Normal dilation splits the signed Lebesgue defect exactly on each
fiber, because \(\int(A_s^c-H_0)=c\int(A_s-H_0)\). This identity
relates the two outputs jointly. Gaussian balance for \(V\) still
requires a volume repair or a signed price estimate. For arbitrary
binary fibers the two absolute change areas in (GT4) can differ.
The shell may contain defects at every comparison radius. To apply
this estimate to arbitrary Gaussian maximizers one still needs
quantitative entry into a common thin binary shell and absorption of
the commutator, weighted flattening and quota errors in the subsequent
core and exterior comparison.


## Signed flattening of the normal Gaussian weight

Keep the geometry and guards of (GT4), including \(B\le1/2\), and set
\(A=|\nu|+2\eta(H+D)\). The normal weight error in (GT4) can be replaced
by a smaller signed bound. In full,
\[
 J_W(U)\le G_W(u,V)+78H^2/L
       +6H^2(17AH+2A^2+4\eta)(L+2D)
       +4(m_U+m_V)e^{-D^2/8}.                                \tag{GT5}
\]
This retains the cancellation of the signed changes at normal
position zero, including on fibers with several transitions.

For retention of pairs use exactly the truncation in (GT4).
Fix the two tangential positions and let \(J\) be the resulting
symmetric normal displacement interval. As in (GT4), \(J\) contains
\([-2H,2H]\) and lies in \([-D,D]\). Let \(w_n(q)=\exp(-\nu_n q-\eta q^2)\),
with \(\nu_n\) the normal component of \(\nu\). The difference from the
flat normal kernel is
\[
 K(u,v)=\phi(u-v)1_J(u-v)\big[w_n((u+v)/2)-1\big].
\]
Write \(d_s=A_s-H_0\), \(d_s^a(u)=d_s(u/a)\) for \(a>0\), and
\(d_s^0=0\). In the relative cut with this difference kernel the cross
term is \(-2\iint d_s^a(u)d_t^b(v)K(u,v)\,du\,dv\).
The terms linear in each defect involve
\(P(u)=\int K(u,v)\operatorname{sgn}(v)\,dv\), up to a sign.
In the complementary difference, the linear term for \(s\) integrates
\((d_s^a+d_s^{1-a}-d_s)P\). The integral of the parenthesis is zero.

In the coordinate \(h=v-u\), differentiation gives, almost everywhere
on \([-H,H]\),
\[
 P'(u)=2\phi(u)[w_n(u/2)-1]
       +\int_J \phi(h)w_n'(u+h/2)\operatorname{sgn}(u+h)\,dh .
\]
This follows also by weak differentiation, using that \(-u\) is
interior to \(J\). On the relevant normal midpoint interval,
\(w_n\le2\), \(|w_n''|\le2(A^2+2\eta)\) and
\(|w_n(q)-1|\le2(|\nu_n|+\eta|q|)|q|\).
In the integral subtract \(w_n'(0)=-\nu_n\) and use
\[
 \left|\int_J\phi(h)\operatorname{sgn}(u+h)\,dh\right|
       \le 2\phi(0)|u|,\qquad
 \int_J\phi(h)|u+h/2|\,dh\le H+1/2 .
\]
With \(H\le1/10\) these inequalities give
\(\|P'\|_\infty\le 4AH+2A^2+4\eta\).

For each linear term change variables in the dilations.
The integrand is now \(d_s(u)[a(P(au)-P(u))+
(1-a)(P((1-a)u)-P(u))]\). Its integral has absolute value at
most \(2a(1-a)\|P'\|_\infty\int |u||d_s(u)|\,du
\le H^2\|P'\|_\infty/2\).
The two linear terms therefore cost at most \(H^2\|P'\|_\infty\).
On the product of the defect supports, \(|K|\le2\phi(0)AH\).
Since each undilated absolute defect mass is at most \(2H\), the
complementary cross difference costs at most
\(32\phi(0)AH^3<13AH^3\). Here the three mass products sum to
at most \(4H^2[ab+(1-a)(1-b)+1]\le8H^2\).
The tangential weight is at most two and the contributing tangent
interval has length at most \(L+2D\). Summing over the three
rectangles proves (GT5). The flat term and the omitted pairs use
the same bounds as in (GT4).

The same linear cancellation applies to the combined volume of
the two outputs. For any differentiable normal volume factor
\(v_n\) on \([-H,H]\), the error on one fiber from summing its two
dilated signed label transfers relative to the original transfer
is bounded by \(H^2\|v_n'\|_\infty/2\). This estimate concerns
their sum. Balance of the individual outputs still requires
another argument.

[Common fitted shell from right-contact geometry (CB4)](THREE_CELL_NEAR_ONE_COMMON_BINARY_COLLARS.md#a-common-tripod-on-a-thinner-shell)
