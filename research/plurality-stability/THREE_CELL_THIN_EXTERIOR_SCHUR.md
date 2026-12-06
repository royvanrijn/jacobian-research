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

## Arbitrary transfer depth with small signed normal margins

A separate cancellation permits arbitrary normal depth inside
a conical strip. Retain \(9/10\le r<1\), \(3\sigma\le a\le1\),
and choose \(0<\alpha\le1/8\). Suppose that the only transfers
use the two incident labels in the three ray tubes
\(\{s\ge a,\ |t|\le\alpha s\}\). For each ray use the scalar
binary transfer \(d_j(s,t)\), with \(1_{\{t>0\}}+d_j(s,t)\)
its modified upper fiber, and define
\[
 m_j(s)=\int d_j(s,t)\,d\gamma_1(t),\qquad
 L_{H,j}=-\int d_j(s,t)\,[2\Phi(rt/\sigma)-1]\,
                              d\gamma_1(s)d\gamma_1(t).
\]
Assume the signed column bound and exterior separation guard
\[
          \sum_j\|m_j\|_2^2\le\frac{\sigma}{4}\sum_j L_{H,j},
      \qquad 576\exp[-a^2/(6e^2)]\le(1-r)/4 .              \tag{XS12}
\]
Then the actual simplex score regret \(L_{\rm out}\) satisfies
\[
               S_r(T)-S_r(U)\ge (1-r)L_{\rm out}.           \tag{XS13}
\]
The bound needs no balance, interface regularity or restriction
to graphs. In particular it applies when the signed Gaussian
mass vanishes on each normal fiber, even if the positive and
negative transfers in that fiber have large depth.

On one normal fiber use \(Q(B),L(B)\) as in (XS1), and put
\(m=\gamma_1(B)-1/2\). The identity
\[
                        Q(B)-L(B)
       =\langle1_B,T_r1_B\rangle-\langle1_{H_1},T_r1_{H_1}\rangle-m
\]
cancels the score pairing with \(H_1\). Borell's inequality
bounds the right side above by its value on the upper half-line
of mass \(1/2+m\), independently of the shape or depth of \(B\).
Its threshold \(g\), reflected if necessary, therefore gives
\[
 Q(B)-L(B)\le
  2\int_0^{|g|}\phi(t)[\Phi((1-r)t/\sigma)-1/2]\,dt
 \le \frac{2(1-r)\phi(0)}{\sigma}\,
                              [\phi(0)-\phi(|g|)].
\]
The scalar inequality
\[
                 \phi(0)-\phi(z)
                    \le4\phi(0)[\Phi(z)-1/2]^2,\qquad z\ge0
\]
follows by differentiating the right side minus the left.
Its derivative divided by \(\phi(z)\) is
\(8\phi(0)[\Phi(z)-1/2]-z\). This expression starts at zero
with positive derivative, is strictly concave on the positive
half-line, and tends to minus infinity. The original difference
vanishes both at zero and in the limit at infinity. Thus it is
nonnegative, which proves
\[
                        Q(B)\le L(B)+
                                  \frac{4(1-r)}{\pi\sigma}\,m^2 .
                                                               \tag{XS14}
\]
All these bounds include the infinite thresholds by continuity.

Tensor (XS2), with \(\kappa\le r\), with the positive normal
OU operator and use (XS14). The sum of the three scalar
self energies is at most
\[
       r\sum_j L_{H,j}+\frac{4r(1-r)}{\pi\sigma}\sum_j\|m_j\|_2^2
       \le [1-2(1-r)/3]\sum_j L_{H,j}.
\]
The reflection comparison in (XS4) holds at every depth in
these tubes, with \(L_j\ge(1-\delta_*)L_{H,j}\) and
\(\delta_*=\exp[-r^2a^2/(2\sigma^2)]\). The ray tubes are
separated by distance at least \(a\): for tangential
coordinates \(s,v\ge a\), the separation of the two ray
points is at least \(\sqrt3(s+v)/2\), and the normal offsets
cost at most \(\alpha(s+v)\).
Thus (XS5) and (XS12) charge the cross terms at most
\((1-r)L_{\rm out}/4\). Also
\(\delta_*\le (1-r)/2304\).
The factor two on a vectorial binary self energy then gives
\[
 S_r(T)-S_r(U)
   \ge\left[2\,\frac{2(1-r)/3-\delta_*}{1-\delta_*}
                               -\frac{1-r}{4}\right]L_{\rm out}
   \ge(1-r)L_{\rm out}.
\]
This proves (XS13). An arbitrary compact core in \(B_\ell\)
can be joined under (XS6) with \(\epsilon=1-r\), using (WG5)
as before. That separated comparison still has no balance
condition.

### Balance and centroid alignment do not supply (XS12)

For a fixed \(r\), take two nonnegative smooth bumps
\(\psi_1,\psi_2\) with disjoint compact tangent supports in
\((a,\infty)\). Choose \(c>0\) so that
\(\int s(\psi_1-c\psi_2)d\gamma_1=0\).
On all three rays use the same increasing binary graph with
signed column mass
\(m(s)=\varepsilon(\psi_1(s)-c\psi_2(s))\), or equivalently
threshold \(g(s)=\Phi^{-1}(1/2-m(s))\).
For small \(\varepsilon>0\) these changes are in the three
conical tubes and are ordinary. Cyclic equivariance makes
the entire partition exactly balanced, also at every radius.
The common centroid rotation derivative vanishes because
\(\sum_j\langle s,m_j\rangle=0\). Since the reference
centroid overlap remains positive for small \(\varepsilon\),
this is its maximizing rotational alignment.

Nevertheless for each ray
\[
                 \frac{\|m\|_2^2}{\sigma L_H}\longrightarrow\frac1r
                      \qquad(\varepsilon\downarrow0).
\]
Indeed \(m^2=\phi(0)^2g^2+o(g^2)\) and the score regret on
each fiber is \(r\phi(0)^2g^2/\sigma+o(g^2)\), uniformly
on the bounded support at the fixed correlation.
The partitions can also have arbitrarily small smooth slopes.
This family shows that the small signed-column hypothesis
needs information beyond exact global balance and the common
rotation gauge. It does not assert stationarity of these
graph deformations. Controlling the normal transport mode
for arbitrary maximizing collars still requires an additional
argument.

## Control by the slope of the mass-matching thresholds

The signed amplitude condition in (XS12) can be replaced by
a slope condition on the three mass-matching thresholds.
Use the same conical tubes, with \(3\sigma\le a\le1\) and
\(\alpha\le1/8\). The actual normal fibers need not be graphs,
and their transfers need no noise-scale depth bound.
Require exact balance and the common centroid rotation gauge
of (XS9) in the same frame as the support assumptions.
An arbitrary compact core in \(B_\ell\) is allowed, as in
(XS7). Write \(\eta\) for the Gaussian mass of its defect.

For some \(M>0\), suppose the signed column masses \(m_j\)
vanish for \(s>M/e\). Let \(g_j=\Phi^{-1}(1/2-m_j)\) be the
corresponding thresholds, extended by zero off their tangent
supports. Put \(d_0=1-r\), and assume
\[
  \max_j\|g_j\|_\infty\le1/10,\qquad
  \max_j\operatorname{Lip}(g_j)\,D\le1/2,\qquad
  D=M+\sqrt{2\log(1000/d_0)},\qquad
  576\exp[-a^2/(6e^2)]\le d_0/8 .
                                                               \tag{XS15}
\]
For the exterior part \(U_{\rm out}\), with the core restored
to \(T\), one then has
\[
      S_r(T)-S_r(U_{\rm out})\ge
             \frac{d_0}{3}L_{\rm out}-\frac{33d_0}{\sigma}\eta^2 .
                                                               \tag{XS16}
\]
With an arbitrary core, (XS6) with \(\epsilon=d_0/3\) and
the usual compact-core radius guard give the conclusion
(XS7). The core error in (XS16) fits inside half of the area
reserve in (WG5).

### Sorting and the threshold kinetic term

On one ray write \(Q_r(d_j)\) for the scalar self energy in
two dimensions, and \(L_{H,j}\) for its halfplane regret.
Their difference is the difference of the single-label
stabilities minus the change of mass, by the same algebra
as (XS14). The mass on each tangential fiber is fixed.
Applying the one-dimensional two-set Borell inequality
to every pair of normal fibers shows that \(Q_r(d_j)-L_{H,j}\)
can only increase when all these fibers are replaced by the
upper half-lines with thresholds \(g_j\).
This preserves all \(m_j(s)\). Only a self comparison on
each ray is used. Interactions between distinct rays will
be bounded for the original assignment.

Let \(f_s(u)=1_{\{u>g_j(s)\}}-1_{\{u>0\}}\) be the sorted
normal transfer and write \(Q^\perp(v)=\langle v,T_rv\rangle\)
in the normal coordinate. For the sorted graph the scalar
deficit equals
\[
 L_{H,j}^{\rm sort}-Q_r(f)
   = \int [L(f_s)-Q^\perp(f_s)]d\gamma_1(s)
     +\tfrac12\iint p_r(s,t)Q^\perp(f_s-f_t)\,ds\,dt ,
\]
where \(L(f_s)=-\langle f_s,2T_r1_{\{t>0\}}-1\rangle\)
and \(p_r\) is the joint tangent Gaussian density.
The threshold derivative from (XS1) gives the diagonal bound
\[
    Q^\perp(f_s)-L(f_s)
     \le\frac{d_0}{\sigma}\phi(0)^2g_j(s)^2
     \le \frac{51d_0}{50\sigma} m_j(s)^2 .
\]
For the last inequality use
\(|m_j(s)|\ge\phi(0)|g_j(s)|\exp(-g_j(s)^2/2)\).

The difference \(f_s-f_t\) is a signed indicator of the
interval between the two thresholds, so its normal quadratic
energy satisfies
\[
 Q^\perp(f_s-f_t)\ge
 \sigma^{-1}\exp\!\left(-\frac{r|g_j(s)-g_j(t)|^2}{2\sigma^2}\right)
                 |m_j(s)-m_j(t)|^2 .
\]
Here the normal Mehler kernel has the displayed difference
exponent and a further nonnegative exponent in the two
absolute normal coordinates. On \(|s-t|\le D\sigma\)
the displayed multiplier excluding \(1/\sigma\) is at
least \(\exp(-1/8)>7/8\).

### Tangential spectral reserve and the core correction

Write \(M_2=\sum_j\|m_j\|_2^2\).
The same odd-OU decomposition as in (XS10), now acting on
the scalar profiles \(m_j\), gives
\[
 \sum_j\langle m_j,(I-T_r)m_j\rangle
 \ge (1-r^3-\zeta)M_2
          -(r-r^3)\,2\sum_j|\langle s,m_j\rangle|^2
 \ge (2d_0-\zeta)M_2-22d_0\eta^2 .
\]
The last step uses (XS9) and
\(1+\tfrac35(r+r^2)>2\). The reflected term
\(\zeta\le\exp[-(1+r)^2a^2/(2\sigma^2)]\le d_0/4608\)
is paid by (XS15).

If \(m_j(s)\ne0\), the conditional tangent mean \(rs\)
differs from \(s\) by at most \(M\sigma\). Thus the outer
tail \(|s-t|>D\sigma\) in the tangent Dirichlet form costs
at most \(d_0M_2/250\):
use \((m_j(s)-m_j(t))^2\le2(m_j(s)^2+m_j(t)^2)\)
and the conditional tail probability
\(2\exp[-(D-M)^2/2]=d_0/500\).
The sorted kinetic debit is therefore at least
\[
       \frac7{8\sigma}
         \big[(2d_0-\zeta-d_0/250)M_2-22d_0\eta^2\big].
\]
The sorting comparison and the diagonal bound imply
\[
 \sum_j[L_{H,j}-Q_r(d_j)]
            \ge \frac{7d_0}{10\sigma}M_2
                                      -\frac{22d_0}{\sigma}\eta^2 .
\]
The separate tensor bound (XS14) gives a lower bound
\(d_0\sum_j L_{H,j}-(4d_0/(3\sigma))M_2\) for the same
scalar deficit. Use three quarters of the kinetic estimate
and one quarter of the latter estimate to retain
\(d_0\sum_j L_{H,j}/4-33d_0\eta^2/(2\sigma)\).

For the original three-ray assignment the reference spectator
changes each \(L_{H,j}\) by at most the factor loss
\(\delta_*\le d_0/4608\), and the cross term is at most
\(d_0L_{\rm out}/8\) by (XS5) and (XS15). Doubling the
scalar self deficit gives (XS16), since
\(2(1/4-1/4608)-1/8>1/3\).
In the compact-core case
\(\eta\le e^2m_R/(2\pi)\), so \(33d_0\eta^2/\sigma\le e^5m_R^2\),
absorbed as after (XS11).
This controls the signed normal mass mode by tangent motion.
It leaves the slope condition on the mass-matching profiles,
their finite outer tangent cutoff, and the geometric tube
entry to be shown for arbitrary actual maximizers.

## Control by profile slope without an outer cutoff

The finite tangent-support assumption in (XS15) can be removed.
Retain its balance and centroid gauge, the conical tubes, the
optional compact core, and \(\max_j\|g_j\|_\infty\le1/10\).
Instead assume
\[
  0<e\le10^{-9},\qquad
  \max_j\operatorname{Lip}(g_j)\,D\le1/2,\qquad
  D=1+\sqrt{2\log(1000/d_0)},\qquad
  576\exp[-a^2/(6e^2)]\le d_0/20 ,                         \tag{XS17}
\]
where \(d_0=1-r\). The signed column profiles and their
mass-matching thresholds can have unbounded tangent support.
The exterior part then satisfies
\[
     S_r(T)-S_r(U_{\rm out})\ge
             \frac{d_0}{3}L_{\rm out}-\frac{52d_0}{\sigma}\eta^2 .
                                                               \tag{XS18}
\]
As before, the compact-core area reserve and (XS6) with
\(\epsilon=d_0/3\) give the full strict comparison for a
separated core. The theorem still assumes tube geometry
and a slope bound for the mass-matching thresholds.

### Retain two parts of the sorted kinetic energy

Use the sorting comparison and exact sorted kinetic energy
from (XS16), and write \(\mathcal K\) for the sum over rays of
the positive tangent-pair term
\(\tfrac12\iint p_r(s,t)Q^\perp(f_s-f_t)\,ds\,dt\).
In addition to its close-pair squared-difference bound,
\[
                 Q^\perp(f_s-f_t)\ge
                     \tfrac1{10}\Psi_\sigma(m_j(s)-m_j(t)),
    \qquad    \Psi_\sigma(v)=\min(v^2/\sigma,|v|).
\]
Indeed \(f_s-f_t\) is the signed indicator of an interval
\(I\subset[-1/10,1/10]\).
If its length is at most \(\sigma\), the normal Gaussian-relative
kernel on \(I^2\) is at least \(\exp(-1/2)/\sigma>.6/\sigma\).
For a longer interval subdivide it into equal lengths between
\(\sigma/2\) and \(\sigma\). Each subinterval has Gaussian
mass at least \(.19\sigma\), because the density on this
normal region exceeds \(.38\). Applying the same kernel
lower bound on each diagonal subinterval gives at least
\(.114\) times the total Gaussian mass of \(I\).

For a scalar profile \(v\) define
\[
 E_D(v)=\tfrac12\iint_{\{|s-t|\le D\sigma\}}
                       p_r(s,t)(v(s)-v(t))^2\,ds\,dt,\qquad
 B(v)=\iint p_r(s,t)\Psi_\sigma(v(s)-v(t))\,ds\,dt .
\]
The two kinetic lower bounds, at respective weights \(9/10\)
and \(1/10\), therefore give
\[
           \mathcal K\ge
        \frac{9}{10}\frac7{8\sigma}\sum_j E_D(m_j)
                                  +\frac1{200}\sum_j B(m_j).
                                                               \tag{XS19}
\]

### Cutoffs and the distant drift

Take the fixed physical \(R_0=10^6\).
Let \(\chi=1,\ \psi=0\) for \(s\le R_0\),
\(\chi=0,\ \psi=1\) for \(s\ge2R_0\), and use
\(\chi=\cos(\pi(s-R_0)/(2R_0))\),
\(\psi=\sin(\pi(s-R_0)/(2R_0))\) in between.
Their Lipschitz constants are below \(2/R_0\).
For \(\omega=\chi,\psi\) let
\[
 C_\omega(v)=\iint p_r(s,t)(\omega(s)-\omega(t))^2v(t)^2\,ds\,dt .
\]
For profiles supported on \(t\ge a\), one has
\[
                    C_\omega(v)\le
                      \frac{9e^2}{R_0^2}\|v\|_2^2.         \tag{XS20}
\]
When \(t\le4R_0\), the conditional second moment of
\(s-t\) is \(\sigma^2+d_0^2t^2\le2e^2\), since
\(eR_0\le10^{-3}\). Apply the Lipschitz bound.
For \(t>4R_0\), the conditional observation must fall below
\(2R_0\) for the cutoff difference to be nonzero.
Its probability is at most \(\exp(-R_0^2/e^2)\le e^2/R_0^2\).
These two estimates give (XS20).

The algebraic cutoff inequalities are
\[
 E_D(m)\ge \tfrac{10}{11}E_D(\chi m)-5C_\chi(m),\qquad
 B(m)\ge \tfrac12 B(\psi m)-C_\psi(m)/\sigma .              \tag{XS21}
\]
For the first write \(\chi(s)m(s)-\chi(t)m(t)\) as the sum
of \(\chi(s)(m(s)-m(t))\) and
\((\chi(s)-\chi(t))m(t)\), and use
\((u+v)^2\le(11/10)u^2+11v^2\). For the second use the same
decomposition with \(\psi\), and
\(\Psi_\sigma(u+v)\le 2\Psi_\sigma(u)+2v^2/\sigma\).
This follows from monotonicity in absolute value and
\(\Psi_\sigma(a+b)\le2[\Psi_\sigma(a)+\Psi_\sigma(b)]\)
for \(a,b\ge0\), splitting at \(\max(a,b)=\sigma\).

To quantify the tail drift let \(v=\psi m_j\) and \(V=\|v\|_2^2\).
It is supported in \(s\ge R_0\) and \(|v|\le1\).
The conditional sign mean is
\[
 \mathbb E[\operatorname{sgn}(S-T)\mid S=s]
        =2\Phi(d_0s/\sigma)-1\ge eR_0/5 \quad(s\ge R_0).
\]
Use monotonicity and the normal density on \([0,1]\) at
\(d_0 R_0/\sigma\le1\).
Exchange the two observations, then split at
\(|v(S)-v(T)|=\sigma\). Cauchy--Schwarz on the smaller
differences and the boundedness of \(v\) on the larger ones give
\[
 \frac{eR_0}{5}V
 \le \frac12\mathbb E[\operatorname{sgn}(S-T)(v(S)^2-v(T)^2)]
 \le \sqrt{\sigma B(v)V}+B(v).
\]
It follows that \(B(\psi m_j)\ge eR_0\|\psi m_j\|_2^2/100\):
inserting a smaller bound on the right would give at most
\(eV[\sqrt{R_0/100}+R_0/100]\), less than \(eR_0V/5\)
for \(V>0\).

### Inner spectral reserve and the final budget

Put \(M_2=\sum_j\|m_j\|_2^2\),
\(V_\chi=\sum_j\|\chi m_j\|_2^2\), and
\(V_\psi=\sum_j\|\psi m_j\|_2^2\), so
\(M_2=V_\chi+V_\psi\).
The leading mode estimate (XS9) for the three inner profiles
becomes
\[
    2\sum_j |\langle s,\chi m_j\rangle|^2
              \le \tfrac25 V_\chi+22\eta^2+10^{-6}M_2 .
                                                               \tag{XS22}
\]
Indeed let \(G_0=\gamma_1([R_0,\infty))\) and
\(G_2=\int_{R_0}^\infty s^2\,d\gamma_1(s)\).
The centered squared means after the cutoff are at most
\(2|m_{\rm in}|^2/3+2G_0M_2\).
The squared sum of the first tangent moments is at most
\(2|M_{\rm in}|^2+6G_2M_2\).
These follow by Cauchy--Schwarz on the removed tails.
Insert them into the first bound of (XS9).
The tail error is at most \((30G_0+4G_2)M_2\).
Since \(G_0\le1/(2R_0^2)\) and \(G_2\le3/(2R_0^2)\),
it is covered by the displayed allowance. The same compact
core bounds as in (XS9) give the \(22\eta^2\) term.

The odd plus reflected tangent decomposition now yields
\[
 \sum_j\langle \chi m_j,(I-T_r)\chi m_j\rangle
     \ge (2d_0-\zeta)V_\chi-44d_0\eta^2-2\cdot10^{-6}d_0M_2.
\]
The inner profiles vanish for \(s>2R_0\), so the lost
\(|s-t|>D\sigma\) part has magnitude at most \(d_0 V_\chi/250\)
by the argument from (XS16), with the conditional drift now
below \(\sigma\).
The guard in (XS17) gives \(\zeta\le d_0/11520\).

Insert these bounds into (XS19)–(XS21). The inner coefficient
on \(d_0V_\chi/\sigma\) is at least
\(\tfrac{63}{88}(2-\tfrac1{11520}-\tfrac1{250})>1.42\).
The tail coefficient is at least \(e R_0 V_\psi/40000
=25 e V_\psi\), which is at least \(1.42d_0V_\psi/\sigma\).
The combined cutoff error is at most
\(36 e^2 M_2/(\sigma R_0^2)\).
The additional exponentially distant gauge error is at most
\(2\cdot10^{-6}d_0M_2/\sigma\).
After subtracting the threshold diagonal cost
\((51/50)d_0M_2/\sigma\) from (XS16), these margins give
\[
 \sum_j[L_{H,j}-Q_r(d_j)]
       \ge .35\,d_0 M_2/\sigma-32d_0\eta^2/\sigma.
\]
Mix four fifths of this bound with one fifth of the
unsigned tangent tensor estimate following (XS14).
This keeps \(d_0\sum_j L_{H,j}/5\), and the combined
coefficient on \(M_2\) is nonnegative.
The spectator loss is at most \(\delta_*\le d_0/11520\)
and the distinct-ray cross loss at most \(d_0L_{\rm out}/20\).
Thus the vector stability deficit obeys (XS18) since
\(2(1/5-1/11520)-1/20>1/3\).
For a compact core, \(52d_0\eta^2/\sigma\le e^5m_R^2\)
as in (XS16), which finishes the comparison.

## Control by profile height without a slope condition

Retain the conical tubes, the balance and centroid gauge of
(XS9), and the optional separated core of (XS17). In place of
its height and slope conditions, assume only
\[
  0<e\le10^{-9},\qquad
  D=1+\sqrt{2\log(10^6/d_0)},\qquad
  \max_j\|g_j\|_{L^\infty([a,\,2R_0])}\le\frac1{16D},\qquad
  576e^{-a^2/(6e^2)}\le d_0/20 .                              \tag{XS23}
\]
Here \(R_0=10^6\) is a fixed physical tangent coordinate.
The three mass-matching thresholds can be arbitrary measurable
functions. Beyond \(2R_0\) they need no height bound.
Put \(d_0=1-r\) and let \(\eta\) be the Gaussian core
defect mass as above. Then
\[
       S_r(T)-S_r(U_{\rm out})\ \ge\
           \frac{d_0}{3}L_{\rm out}
                 -\frac{79d_0}{\sigma}\eta^2 .                \tag{XS24}
\]
With a compact core use (XS6) with \(\epsilon=d_0/3\).
The area reserve of (WG5) absorbs the displayed core term,
giving the full strict comparison (XS7). Thus the exterior
entry requirement concerns the signed normal masses rather
than their oscillations or the geometry of individual fibers.

### A quadratic supporting inequality for the sorted energy

On each ray use the exact binary sorting and decomposition
from (XS16). The difference of two sorted normal fibers
is a signed interval indicator of Gaussian mass
\(|m(s)-m(t)|\). Among intervals of fixed Gaussian mass,
the centered interval minimizes Gaussian noise stability.
To prove this vary the upper endpoint \(b\) and move the
lower endpoint \(a\) to keep the mass fixed. The stability
derivative is
\(2\phi(b)[T_r1_{[a,b]}(b)-T_r1_{[a,b]}(a)]\).
Writing \(h=(a+b)/2\), the difference of the squared
distances of the two conditional means to the midpoint is
\((rb-h)^2-(ra-h)^2=2r(b-a)(r-1)h\).
The conditional interval probability decreases with this
distance. Hence the derivative has the sign of \(h\),
and the midpoint increases with \(b\). Endpoint limits
also allow half-lines.

Let \(q_\sigma(u)\) be the centered-interval stability of
Gaussian mass \(|u|\), so \(Q^\perp(f_s-f_t)\ge q_\sigma(m(s)-m(t))\).
For a centered interval \([-h,h]\) of mass \(u>0\),
\[
 q_\sigma'(u)=
       2[\Phi((1-r)h/\sigma)+\Phi((1+r)h/\sigma)-1].
\]
In particular \(q_\sigma\) is even and convex. For
\(0\le u\le\sigma/10\), the Gaussian mass of \([-1/10,1/10]\)
is greater than \(u\). Thus \(h\le u/(2\cdot19/50)\) by the
density lower bound on that interval.
Differentiating again, and using \(1+r\le2\), gives
\[
 q_\sigma''(u)\ \ge\ \frac{2}{\sigma}e^{-2h^2/\sigma^2}
                 \ \ge\ \frac{2k}{\sigma},\qquad k=19/20 .
\]
Thus for \(|u|\le1\) and \(|b|\le\sigma/10\),
\[
                  q_\sigma(u)\ge
                     \frac{k}{\sigma}(2bu-b^2).               \tag{XS25}
\]
On the small interval use \(q_\sigma(u)\ge ku^2/\sigma\).
Beyond either endpoint the derivative bound and convexity
extend the supporting inequality. This lower bound uses
only small test increments \(b\); the actual profile
increments may exceed the noise scale.

There is also a global lower bound
\(q_\sigma(u)\ge \Psi_\sigma(u)/10\), with no height guard.
Indeed \(h\ge(5/4)u\) and \(r\ge9/10\) give
\(q'_\sigma(u)\ge 2[\Phi(2u/\sigma)-1/2]
                  \ge .48\min(2u/\sigma,1)\) for \(u\ge0\).
Integrate up to \(\sigma/2\) and above it. This proves the
bound for all masses, including intervals that reach a
normal tail.

### A Lipschitz test from the odd Ornstein--Uhlenbeck resolvent

Use the cutoffs \(\chi,\psi\) of (XS20), with \(R_0=10^6\).
Let \(u_j=\chi m_j\), \(M_2=\sum_j\|m_j\|_2^2\), and set
\(V_\chi=\sum_j\|u_j\|_2^2\), \(V_\psi=M_2-V_\chi\).
Norms here are on the tangent half-line with Gaussian measure.
Write \(P\) for the odd Ornstein--Uhlenbeck operator on
that half-line. Its Gaussian-relative kernel is
\(M_r(s,t)-M_r(s,-t)\) for \(s,t>0\). Put
\[
                 \lambda=\frac85,\qquad
                 v_j=\lambda d_0(I-P)^{-1}u_j .
\]
The convergent resolvent in \(L^2\) is the restriction of the
full odd resolvent applied to the odd extension of \(u_j\).
On the full line, subtracting its zeroth summand leaves a
Lipschitz function. Indeed for any bounded odd \(u\) and
integer \(n\ge1\),
\[
 |(T_{r^n}u)'|\le
  \sqrt{2/\pi}\|u\|_\infty\frac{r^n}{\sqrt{1-r^{2n}}}.
\]
The sum of these bounds multiplied by \(d_0\) is at most
\(\sqrt{\pi/2}\|u\|_\infty\). To see this compare the
decreasing positive summand with the integral using step
\(-\log r\); the integral of
\(e^{-t}/\sqrt{1-e^{-2t}}\) on \((0,\infty)\) is \(\pi/2\),
and \(d_0/(-\log r)\le1\).
The smoothed odd summands vanish at zero, ensuring
local uniform convergence of the smooth part. The zeroth
summand has pointwise oscillation at most
\(2\lambda d_0\|u_j\|_\infty\).
By (XS23), \(\|u_j\|_\infty\le1/(40D)\). Thus
\[
          |v_j(s)-v_j(t)|\le \sigma/10
              \quad\text{for } |s-t|\le D\sigma .
\]
For example, the bound is at most
\(\lambda(2d_0+1.3D\sigma)/(40D)\), using
\(d_0/\sigma\le10^{-9}\).

Let \(\mathcal E(v,w)=\langle v,(I-P)w\rangle\) on the
positive half-line. Its jump form uses the positive density
\(\widetilde p(s,t)=p_r(s,t)-p_r(s,-t)\) with a factor \(1/2\)
on the double integral. It also has a killing term
\(\int k_0(s)v(s)w(s)\,d\gamma_1(s)\), with
\(k_0(s)=2\Phi(-rs/\sigma)\).
Let \(\mathcal E_D\) use just the jumps with
\(|s-t|\le D\sigma\). Since \(u_j\) is supported on
\([a,2R_0]\), the omitted killing term is bounded in
absolute value by
\(\lambda d_0\|u_j\|_2^2/11520\), by (XS23) and
\(\|v_j\|_2\le\lambda\|u_j\|_2\).
The omitted jump energy of \(u_j\) is at most
\(d_0\|u_j\|_2^2/250000\). Indeed the absolute conditional
drift is at most \(\sigma\) on \([a,2R_0]\), and the
conditional probability of a jump longer than \(D\sigma\)
is then at most \(2d_0/10^6\); use
\((u(s)-u(t))^2\le2u(s)^2+2u(t)^2\).
Cauchy--Schwarz and
\(\mathcal E(v_j,v_j)\le\lambda^2 d_0\|u_j\|_2^2\)
bound the omitted jump bilinear term. Therefore
\[
  \sum_j\mathcal E_D(u_j,v_j)\ge
     \lambda d_0 (1-1/500-1/11520)V_\chi .
\]
For the dual square retain the sharper aggregate bound
\[
 \sum_j\mathcal E(v_j,v_j)
 \le\lambda^2 d_0
       \bigl(.61 V_\chi+22\eta^2+10^{-6}M_2\bigr).            \tag{XS26}
\]
Here the first odd eigenvalue is \(r\) and the others
are at most \(r^3\). Bound the first-mode mass of the
\(u_j\) by (XS22). If \(t_0=1/(1+r+r^2)\), the coefficient
on \(V_\chi\) is \(t_0+(1-t_0)(2/5)\le.61\).
No regularity of the signed profiles is used.

### Absorb the cutoff and core terms

In (XS25), test the original profile increment
\(m_j(s)-m_j(t)\) with
\(b=(\chi(s)+\chi(t))(v_j(s)-v_j(t))/2\) on the close jumps.
The square term then costs at most
\(\mathcal E(v_j,v_j)\) in the jump integral. For the linear
term write
\[
 \frac{\chi(s)+\chi(t)}2(m_j(s)-m_j(t))
  =u_j(s)-u_j(t)
       -(\chi(s)-\chi(t))\frac{m_j(s)+m_j(t)}2 .
\]
By (XS20) and Cauchy--Schwarz, the sum of the absolute
bilinear errors from the last term is at most
\[
 \left(\sum_j\mathcal E(v_j,v_j)
              \sum_j C_\chi(m_j)\right)^{1/2}
        \le \frac{3\sqrt2\,\lambda}{R_0}d_0 M_2 .
\]
For the last inequality use the bound without the gauge,
\(\sum_j\mathcal E(v_j,v_j)\le\lambda^2 d_0 V_\chi\).
All cutoff integrals can be enlarged to the full density
\(p_r\) in this absolute bound.

Use nine tenths of the kinetic energy for this test,
and one tenth for \(\Psi_\sigma\) as in (XS19).
The latter part provides \(25e V_\psi\) minus at most
\(9e^2 M_2/(200\sigma R_0^2)\), by (XS20)–(XS21)
and the exact distant drift bound. The close-pair test
provides the \(V_\chi\) coefficient
\[
 \frac{9k}{10}
       [\,2\lambda(1-1/500-1/11520)-.61\lambda^2\,]
         >1.395
\]
in units \(d_0/\sigma\). The tail coefficient exceeds
\(1.395\) in the same units. The cutoff and gauge errors,
other than the core term, together cost less than
\(10^{-4}d_0 M_2/\sigma\). The core cost is at most
\(49d_0\eta^2/\sigma\).
Thus the whole kinetic term is at least
\(1.39d_0 V_\chi/\sigma+24eV_\psi-49d_0\eta^2/\sigma\).
Split the diagonal into the same square cutoff weights.
On the support of \(\chi\) use the diagonal cost
\(1.02d_0/\sigma\) from (XS16). For the \(\psi\) part use
the all-height bound \(4d_0/(\pi\sigma)\) of (XS14).
Since \(24e>(4/\pi+.37)d_0/\sigma\), this leaves at least
\(.37d_0 M_2/\sigma-49d_0\eta^2/\sigma\).
Mix four fifths of this bound with one fifth of the
unsigned tensor estimate after (XS14).
The coefficient on \(M_2\) stays nonnegative since
\((4/5)(.37)>(1/5)(4/3)\).
This keeps \(d_0\sum_j L_{H,j}/5\) and costs at most
\((4/5)49d_0\eta^2/\sigma\).

The same spectator and different-ray comparisons as in
(XS18) give (XS24), since
\(2(1/5-1/11520)-1/20>1/3\) and
\(2(4/5)49<79\).
For a compact core, \(79d_0\eta^2/\sigma\le 2e^5m_R^2\),
by \(\eta\le e^2 m_R/(2\pi)\).
This fits into half of the area reserve in (WG5) because
\(e^2R^3\le10^{-12}\), \(e\le10^{-9}\), and
\(C_e=(2\pi r)^{-1}\). The mixed term is then absorbed
by (XS6) as in (XS7).

## Dependencies

[Gaussian global score row and compact comparison (WG2), (WG5)](THREE_CELL_WEIGHTED_AVERAGED_GLUING.md)
· [Exact Gaussian binary threshold identity (P12)](THREE_CELL_NEAR_ONE.md#a-uniform-comparison-for-graph-deformations-away-from-the-vertex)
· [Binary fiber rearrangement and exterior geometry](THREE_CELL_EXTERIOR_TUBES.md)
