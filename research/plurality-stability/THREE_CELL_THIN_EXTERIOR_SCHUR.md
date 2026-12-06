# Finite-amplitude thin exterior comparison starting near the junction

Let \(9/10\le r<1\), \(e=\sqrt{2(1-r)}\), and
\(\sigma=\sqrt{1-r^2}\). In physical tangent and normal coordinates
\((s,t)\), let \(H=\{t>0\}\). For a binary set \(A\), put
\[
 d_A=1_A-1_H,\qquad
 L_H=-\langle d_A,2T_r1_H-1\rangle_{\gamma_2}.
\]
Choose \(3\sigma\le a\le1\), and set
\[
 q=a-2\sigma,\qquad \epsilon=(1-r)q/8,\qquad
               0<w\le \sigma\sqrt{q/8}.
\]
If \(A\) differs from \(H\) only in \(\{s\ge a,\ |t|\le w\}\),
then its two-label stability satisfies
\[
                  S_r(H)-S_r(A)\ge 2\epsilon L_H .         \tag{XS1}
\]
There are no balance or regularity hypotheses on \(A\).
A three-ray version below overlaps the radial scale of the
arbitrary-topology compact core comparison. The composable
result includes a separation guard between the two supports.

## A weighted Schur test on the tangential half-line

The compressed one-dimensional Markov operator on \([a,\infty)\)
satisfies
\[
 \left\|1_{[a,\infty)}T_r1_{[a,\infty)}\right\|_{2\to2}
                  \le\kappa:=r-(1-r)q/4 .                   \tag{XS2}
\]
Use the positive test \(f(s)=s-q+(q/4)s^2\) on this half-line,
and extend the polynomial for the following calculation. For
\(Y\sim N(rs,\sigma^2)\), \(s\ge a\), put \(z=(a-rs)/\sigma\).
Since \(q=a-2\sigma\),
\[
 \mathbb E[(Y-q)1_{\{Y<a\}}]
   =\sigma\Phi(z)\big(2-z-\phi(z)/\Phi(z)\big)\ge0.
\]
Indeed \(z\le(1-r)a/\sigma\le1/4\).
The quantity \(z+\phi(z)/\Phi(z)\) is the mean of \(z-Z\)
conditional on \(Z<z\) for a standard normal \(Z\). This mean
is nondecreasing in \(z\) because the conditional density on
\([0,\infty)\) is proportional to \(\exp(zu-u^2/2)\). The mean
at \(z=1/4\) is at most \(1/4+2\phi(0)<2\).
The quadratic part of the polynomial is nonnegative everywhere.
Thus truncating the polynomial to \([a,\infty)\) only
decreases the full conditional expectation. For the full test
the exact difference is
\[
 T_rf(s)-rf(s)=-(1-r)q\left[1-\frac{1+r}{4}+\frac{r s^2}{4}\right]
                      \le -(1-r)q f(s)/4 .
\]
The last inequality uses \(f(s)\le2+r s^2\), which follows
from \(0<q\le1\) and \(r\ge9/10\).
The positive symmetric kernel Schur test now gives (XS2).

## Normal sorting retains the score regret

On a single normal fiber denote the actual set by \(B\), the
upper half-line by \(H_1=(0,\infty)\), and put
\[
 L(B)=-\langle1_B-1_{H_1},2T_r1_{H_1}-1\rangle_{\gamma_1},
 \qquad Q(B)=\langle1_B-1_{H_1},T_r(1_B-1_{H_1})\rangle .
\]
At fixed Gaussian mass, the expression
\(\kappa Q(B)-(1-\epsilon)L(B)\) is maximized by an upper
half-line \(B^*\). Indeed the only terms depending on \(B\)
besides its mass are
\[
 \kappa\langle1_B,T_r1_B\rangle+
             2(1-\epsilon-\kappa)\langle1_B,T_r1_{H_1}\rangle.
\]
Their coefficients are nonnegative, and the same upper half-line
maximizes both by the two-set Gaussian noise stability inequality.
This is a comparison of the complete expression, including the
regret that belongs to the unsorted fiber. If \(B\) differs from
\(H_1\) only on \([-w,w]\), the threshold \(g\) of \(B^*\)
satisfies \(|g|\le w\).

For a threshold \(g\) let \(v=|g|/\sigma\). Reflection and
exchange of the two labels allow \(g\ge0\). The exact derivative
of the scalar threshold stability gives
\[
 Q(B^*)-L(B^*)=
      2\int_0^g \phi(t)\,[\Phi((1-r)t/\sigma)-1/2]\,dt ,
 \qquad
 L(B^*)=2\int_0^g \phi(t)\,[\Phi(rt/\sigma)-1/2]\,dt.
\]
For \(g>0\), bound the numerator cdf difference by
\(\phi(0)(1-r)t/\sigma\) and the denominator from below by
\(\phi(0)(rt/\sigma)\exp[-(rt/\sigma)^2/2]\).
Since \(\exp(v^2/2)\le1+v^2\) for \(0\le v\le1\), this yields
\[
 \frac{Q(B^*)}{L(B^*)}\le\frac{1+(1-r)v^2}{r}.
\]
With \(v^2\le q/8\), multiplication by \(\kappa\) bounds
this ratio by \(1-\epsilon\). At \(g=0\) the resulting
inequality is immediate. Therefore \(\kappa Q(B)\le
(1-\epsilon)L(B)\) for every original fiber.

Finally, tensor (XS2) with the positive normal OU operator.
It gives \(\langle d_A,T_rd_A\rangle\le\kappa\int Q(A_s)d\gamma_1(s)\),
because \(d_A\) vanishes for tangential coordinates below \(a\).
Integrate the normal inequality. The exact two-label deficit
\(2L_H-2\langle d_A,T_rd_A\rangle\) proves (XS1).

## Three arbitrary exterior strips

Let \(T\) be the centered simplex and use outgoing tangent and
normal coordinates on each ray. Suppose an ordinary partition
\(U\) agrees with \(T\) off the three strips
\(\{s\ge a,\ |t|\le w\}\), and every transfer in a strip uses
the two labels incident to its ray. Define the actual simplex
score regret \(L_{\rm out}=-\langle1_U-1_T,T_r1_T\rangle\).
If, in addition,
\[
                     576\exp[-a^2/(6e^2)]\le \epsilon/2,       \tag{XS3}
\]
then
\[
                       S_r(T)-S_r(U)\ge\epsilon L_{\rm out}. \tag{XS4}
\]
The comparison allows arbitrary label masses.

In the strip coordinates, reflection of the exact Gaussian
reference pair score at depth \(|t|\) represents it as
\[
 \int_0^\infty
 [\phi_\sigma(u-r|t|)-\phi_\sigma(u+r|t|)]
              \Phi((rs+u/\sqrt3)/\sigma)\,du.
\]
It is at least \(\Phi(ra/\sigma)\) times the halfplane
score weight \(2\Phi(r|t|/\sigma)-1\), since the normal
density difference is nonnegative. Put
\(\delta_*=\exp[-r^2a^2/(2\sigma^2)]\).
On one strip the simplex score regret \(L_j\) is thus
at least \((1-\delta_*)L_{H,j}\).
The vector transfer has normal binary energy twice the scalar
one. Its contribution to the deficit before other strips
are added is at least
\(2(\epsilon-\delta_*)L_j/(1-\delta_*)\).

For spatially separated defect regions at physical distance \(D\),
the global row and scalar convolution estimates in (WG2) imply
\[
 |\langle d_i,T_rd_j\rangle|
 \le 288\exp[-D^2/(6e^2)]\,\sqrt{L_iL_j}.                    \tag{XS5}
\]
In fact in the noise coordinates the absolute label dot product
is at most two, and
\(\phi_b^{(2)}(z)\le2\exp[-D^2/(6e^2)]\phi_{\sqrt2 b}^{(2)}(z)\)
on the separated pairs. Applying the scalar estimate from
(WG2), with constant \(72\), proves (XS5) after rescaling both
sides to physical units.
The three strips are pairwise at distance at least \(a\):
their supporting rays have mutual angles \(120^\circ\), their
unperturbed tangential positions are at least \(a\), and
\(w\le a/8\). Summing the cross interactions loses at most
\(576\exp[-a^2/(6e^2)]\sum_j L_j\) by arithmetic-geometric mean.
Equation (XS3) also implies \(\delta_*\le\epsilon/4\),
since \(\sigma\le e\) and \(r\ge9/10\).
The sum of the three self margins is at least
\(3\epsilon\sum_jL_j/2\). This proves (XS4).

## Compose with an unrestricted compact core

Let \(R\ge1\), \(R\le10^{-4}e^{-2/3}\), and let
\(\ell=eR<a\). Allow arbitrary ordinary transfers inside
\(B_\ell\) and the three binary exterior strips just described,
with no other transfers. Put \(L_{\rm in}=L(B_\ell)\), and set
\(\mu=4\cdot10^{-8}R^{-2}\). Under (XS3) and the separation
guard
\[
                  288\exp[-(a-\ell)^2/(6e^2)]
                              \le\tfrac12\sqrt{\mu\epsilon},
                                                                  \tag{XS6}
\]
one has
\[
             S_r(T)-S_r(U)\ge
                     \tfrac12\mu L_{\rm in}
                     +\tfrac12\epsilon L_{\rm out}.          \tag{XS7}
\]
Indeed (WG5) gives the core deficit with reserve
\(\mu L_{\rm in}\); (XS4) gives the reserve for the exterior.
Their exact mixed term is at most twice the bound (XS5),
and (XS6) lets arithmetic-geometric mean absorb it.
The result is strict for every nontrivial transfer.

For a concrete overlap of scales, the hypotheses hold for all
\(0<e\le10^{-9}\) with
\[
 \ell=5\cdot10^{-5}e^{1/3},\qquad a=2\ell,\qquad
                w=\sigma\sqrt{(a-2\sigma)/8}.
\]
In fact \(a/e\ge100\), so \(q\ge a/2\).
Write \(u=e/10^{-9}\le1\). Then
\((a-\ell)^2/(6e^2)\ge400u^{-4/3}\),
\(a^2/(6e^2)\ge1000u^{-4/3}\),
\(\epsilon>3\cdot10^{-27}u^{7/3}\), and
\(\sqrt{\mu\epsilon}>2\cdot10^{-19}u^{11/6}\).
The two exponential guards follow from
\(\exp(-x)\le24!/x^{24}\) and \(24!<10^{24}\).
Also \(R=\ell/e\ge50\) and \(R\le10^{-4}e^{-2/3}\).

The overlap avoids a fixed positive physical distance between the
core and the start of the exterior analysis. Applying it to
arbitrary maximizers still requires entry into the thin binary
strips and a way to control transfers between the compact core
and those strips. The separated-support condition is substantial.

## Wider strips with balance and a common rotation gauge

The depth can be increased to \(w=\sigma/4\) when the full
partition is balanced and the reference simplex satisfies the
centroid rotation condition below. Retain \(3\sigma\le a\le1\)
and assume
\[
             576\exp[-a^2/(6e^2)]\le(1-r)/10.              \tag{XS8}
\]
Allow a compact core \(B_\ell\) and three binary exterior strips
as in (XS7). Let the \(c_i\) be the unit sector bisectors of \(T\)
divided by \(\sqrt3\), and let \(J\) be the counterclockwise
quarter-turn. The required gauge is
\[
   \sum_i\int (Jc_i)\cdot x\,(1_{U_i}-1_{T_i})(x)\,d\gamma_2(x)=0 .
\]
For example, the condition holds in a centroid-aligned frame.
Here the condition and the support hypotheses must hold in
the same frame.

Set \(\epsilon_w=(1-r)/2\). With this wider depth and the
gauge, the conclusion (XS7) holds with \(\epsilon_w\) in
place of \(\epsilon\), whenever (XS6) holds with
\(\epsilon_w\). With no core, the simpler conclusion
\(S_r(T)-S_r(U)\ge\epsilon_w L_{\rm out}\) needs no separation
guard beyond the separation of the three strips themselves.
In the explicit overlap above one can now take \(w=\sigma/4\)
for every \(e\le10^{-9}\).

### The leading tangential mode on the three rays

Index the rays cyclically by \(j\), with normal pointing
counterclockwise into label \(j\). On strip \(j\) write the
vector transfer as \(d_j(s,t)(\mathbf e_j-\mathbf e_{j-1})\),
where \(d_j\) is its scalar transfer from the binary halfplane.
Set \(p_j(s)=\int d_j(s,t)d\gamma_1(t)\), which can have
either sign, and extend it by zero to the rest of the
positive tangent half-line. Write \(P_j=\int p_jd\gamma_1\).
Let \(D_{\rm in}=\{U\ne T\}\cap B_\ell\), \(\eta=\gamma_2(D_{\rm in})\),
and \(m_{\rm in}=\int_{B_\ell}(1_U-1_T)d\gamma_2\), the vector
of signed label masses. Balance implies
\[
    \sum_j(P_j-\overline P)^2=|m_{\rm in}|^2/3 .
\]
Indeed the three cycle-incidence columns have Gram matrix
\(3I-\mathbf 1\mathbf 1^{\mathsf T}\), and their linear
combination with coefficients \(P_j\) is \(-m_{\rm in}\).
Also \(\sum_j\langle s,p_j\rangle=M_{\rm in}\), where
\(M_{\rm in}=\int_{B_\ell}J(c_{U(x)}-c_{T(x)})\cdot x\,d\gamma_2(x)\).
This is the gauge because \(J(c_j-c_{j-1})=-\tau_j\) on ray \(j\).
Consequently \(|m_{\rm in}|^2\le2\eta^2\), and
\(|M_{\rm in}|\le\ell\eta\).

On \(s\ge0\), the centered coordinate \(s-\sqrt{2/\pi}\)
has squared \(L^2(\gamma_1)\) norm \((1-2/\pi)/2\).
Subtract the common profile \(\bar p=\sum_jp_j/3\).
Cauchy--Schwarz and \((u+v)^2\le(11/10)u^2+11v^2\) then give
\[
 \begin{split}
 2\sum_j|\langle s,p_j\rangle|^2
 &\le \frac{11}{10}(1-2/\pi)\sum_j\|p_j-\bar p\|_2^2
    +\frac{44}{\pi}\sum_j(P_j-\overline P)^2
    +\frac23M_{\rm in}^2\\
 &\le \frac25\sum_j\|p_j\|_2^2 +11\eta^2 .               \tag{XS9}
 \end{split}
\]
The last step uses \(\ell\le1\).

The tangential kernel on the positive half-line splits as the
odd OU kernel \(M_r(s,t)-M_r(s,-t)\) plus the reflected kernel.
The odd operator is unitarily equivalent to the Gaussian OU
operator on odd functions. Its first eigenfunction on the
half-line is \(\sqrt2\,s\), with eigenvalue \(r\); the remaining
eigenvalues are at most \(r^3\). On \([a,\infty)\) the reflected
kernel has Schur norm at most
\(\zeta=\exp[-(1+r)^2a^2/(2\sigma^2)]\), by the conditional
probability of an observation at or below \(-a\).
Tensor with the positive normal OU operator. With
\(m_j(t)=\sqrt2\int s d_j(s,t)\,d\gamma_1(s)\) and
\(\mathscr Q_j=\langle d_j,T_rd_j\rangle\) in physical
two-dimensional coordinates, this gives
\[
 \mathscr Q_j\le(r^3+\zeta)\int Q(B_{j,s})d\gamma_1(s)
             +(r-r^3)\langle m_j,T_rm_j\rangle_{\gamma_1}.  \tag{XS10}
\]
Here \(B_{j,s}\) is the binary normal fiber with indicator
\(1_{H_1}+d_j(s,\cdot)\).

To bound the last term, let \(p_{j,+},p_{j,-}\) be the masses
of the positive and negative changes on a normal fiber.
They lie on opposite sides of its reference threshold, and
\(p_j=p_{j,+}-p_{j,-}\). Layer cake for their respective
normal first absolute moments gives
\[
       L_{H,j}\ge \frac r\sigma\exp(-1/32)
                     \int(p_{j,+}^2+p_{j,-}^2)\,d\gamma_1 .
\]
Indeed at depth \(|t|\le\sigma/4\) the absolute binary score
is at least \(2\phi(0)r|t|\exp(-1/32)/\sigma\).
For a subset of a half-line with normal mass \(m\), its first
absolute moment is at least \(m^2/(2\phi(0))\) by the density
bound. This proves the displayed inequality without requiring
the two changes to be nested.

On the normal square \(|t|,|u|\le\sigma/4\) one has
\(|M_r(t,u)-1/\sigma|\le .135/\sigma\), by the exact Mehler
exponent, whose magnitude is at most \(1/8\).
Also \((\int|m_j|d\gamma_1)^2\le
\int(p_{j,+}+p_{j,-})^2d\gamma_1\), by Cauchy--Schwarz and
\(\int_0^\infty s^2d\gamma_1=1/2\).
Thus the constant normal kernel keeps the signed integral
\(\int m_jd\gamma_1=\sqrt2\langle s,p_j\rangle\); its error
costs at most \(.27\int(p_{j,+}^2+p_{j,-}^2)d\gamma_1/\sigma\).
Using (XS9), \(p_j^2\le p_{j,+}^2+p_{j,-}^2\), and
\((.4+.27)\exp(1/32)/r<4/5\) gives
\[
              \sum_j\langle m_j,T_rm_j\rangle
                       \le \tfrac45\sum_j L_{H,j}
                                      +11\eta^2/\sigma .    \tag{XS11}
\]

### The wider defect comparison

The unsorted normal fiber bound proved for (XS1), now
with the coefficient of \(Q\) set to one and the score
multiplier increased to \((1+(1-r)/16)/r\), gives
\(Q(B)\le[(1+(1-r)/16)/r]L(B)\). The sorting expansion still
has nonnegative self and cross coefficients. Therefore
(XS10)–(XS11) imply
\[
        \sum_j\mathscr Q_j
        \le [1-(1-r)/3]\sum_j L_{H,j}
                       +22(1-r)\eta^2/\sigma .
\]
For the coefficient use
\(1-r^2-\tfrac45(r-r^3)=(1-r)(1+r)(1-\tfrac45r)
\ge 2(1-r)/5\). The normal ratio adds at most
\((1-r)/16\), and (XS8) gives the reflected cost at most
\((1-r)/2000\). The same row and cross comparisons as in
(XS4) show that the full exterior deficit is at least
\[
                      \epsilon_w L_{\rm out}
                                -44(1-r)\eta^2/\sigma .
\]
Indeed the row loss is at most \((1-r)/5760\), and
the cross loss at most \((1-r)L_{\rm out}/10\).
These estimates leave more than \((1-r)L_{\rm out}/2\)
after doubling the scalar self deficit.

In a compact core, \(\eta\le e^2m_R/(2\pi)\), where \(m_R\)
is its noise-coordinate changed area. Hence the error in
the last display is at most \(e^5 m_R^2\). It is absorbed by
half the area term \(4\cdot10^{-8}e^2 C_e R^{-3}m_R^2\) of
(WG5), since \(e^2R^3\le10^{-12}\). The mixed core/exterior
interaction is absorbed by (XS6) with \(\epsilon_w\), just
as in (XS7). For the prior explicit overlap, both new
exponential guards follow from the corresponding old ones,
since \(\epsilon\le(1-r)/8<\epsilon_w\).
This wider comparison does not imply arbitrary-winner entry
into the strips or control of the separating annulus.

## Dependencies

[Gaussian global score row and compact comparison (WG2), (WG5)](THREE_CELL_WEIGHTED_AVERAGED_GLUING.md)
· [Exact Gaussian binary threshold identity (P12)](THREE_CELL_NEAR_ONE.md#a-uniform-comparison-for-graph-deformations-away-from-the-vertex)
· [Binary fiber rearrangement and exterior geometry](THREE_CELL_EXTERIOR_TUBES.md)
