# Binary cancellation in the signed annular stress comparison

Use the notation of
[the signed stress transfer](THREE_CELL_SIGNED_STRESS_TRANSFER.md).
In particular \(A\) is a balanced planar Gaussian maximizer at
a right contact, \(B=A_\delta\) is the balanced displacement model
with apex \(p\), \(\delta=|p|\), \(h=\sqrt{1-r^2}\), and
\[
 e=F^A-F^B,\qquad
 m=M_0,\qquad
 w(u)=3+|u|^2.
\]
Use the near-one coarse proximity hypothesis of the
[local density and replacement bounds (WD1) and (WD5)](THREE_CELL_EXTERIOR_TUBES.md#volume-density-and-outgoing-transfers-of-actual-maximizers).
For \(r\) sufficiently high and \(\delta,m\) sufficiently small,
with uniform constants in this model family,
\[
 \boxed{\quad
   \delta\le C\bigl[h^2\log(1/h)+\sqrt{hm}+m^{3/4}\bigr].
       \quad}                                               \tag{SBC1}
\]
Consequently \(m=o(\delta^{4/3})\) along a fitted right-contact
sequence implies \(\delta=o(h)\).
The fit to the displaced balanced model is a hypothesis.
This does not require overlap of noise-scale disagreement strips
or graph representations for the actual maximizer.

## Why the exterior cutoff is binary where it matters

Take
\[
        R\ge C_1\bigl(\sqrt m+h\sqrt{\log(1/h)}\bigr),
\]
with \(C_1\) sufficiently large and \(R\) sufficiently small
in physical coordinates. The model \(B\) is exactly the translated
regular tripod \(Y_p\) in a fixed disk about \(p\). We use the
same radial averaging over comparison circles \(s\in[R,2R]\) as
(ST8)–(ST10).

For any bounded point \(y\) carrying a winning label \(j\) in
\(A\), the label density (WD1) forces
\[
                  \operatorname{dist}(y,B_j)
                           \le C(\sqrt m+h).
\]
Indeed take a disk about \(y\) of half this distance, or the
fixed upper radius in (WD1) if smaller. If the distance is already
of order \(h\) there is nothing to show. Otherwise the disk is in
the radius range of (WD1). All its label-\(j\) mass is a mismatch,
and the weight defining \(m\) is bounded below on this bounded region.
For small \(m\) the fixed upper radius cannot be active.
At any defective \(y\) with \(R\le |y-p|\le r_0\), for a
sufficiently small fixed \(r_0\), this means that the two labels of
\(F^A(y)-F^B(y)\) are the incident labels of the nearby ray of \(Y_p\).
For a regular tripod, each point in one sector that is within
\(\xi |y-p|\) of a different sector lies within an angular
distance \(O(\xi)\) of the common outgoing ray, provided \(\xi\)
is small. This follows by orthogonal projection onto that sector:
outside the angular neighborhood of the common ray the distance
to the sector is bounded below by a fixed positive multiple
of \(|y-p|\). Take \(C_1\) large so the angular neighborhood
and all displacements \(|y-x|\le c_1|y-p|\), for fixed small
\(c_1>0\), are in the pure collar of the same ray. There the
selector in (ST5) is one, its normal is constant, and \(B\)
is the incident binary halfplane partition.
For \(|y-p|>r_0\) keep the ordinary endpoint estimates
from (ST5), which cost \(O(m)\) since \(1/(h+|y-p|)\) is bounded.
Gaussian tails with \(|x-y|>c_1R\) cost \(O(h^3)\) in bounded
regions after increasing \(C_1\). This follows by integrating
\(w(u)\phi_{bI_2}(u)\), since \(|x-y|=h|u|\).
The same bound for a model mismatch outside its fixed
tripod neighborhood uses the fixed positive separation.

## The exact sign on each flat binary collar

For fixed \(y\) in a pure binary tube with reference plus label,
write its positive normal depth as \(d>0\), set \(z=y-x\) and
let \(z_n\) be the normal projection into the plus label.
At a defective endpoint \(y\),
\(e(y)=\mathbf e_--\mathbf e_+\).
Put \(a=\Pr_s(s<|y-p|)\) and
\(c=\Pr_s(s<\min(|x-p|,|y-p|))\). In the notation of (ST10),
\(1-\chi=c\) and \(\eta_R(x,y)=a-c\ge0\).
Split the \(F^A(x)\) in its signed gluing term \(G\) into
\(F^{Y_p}(x)\), the defect \(e(x)\), and a negligible fixed
separation tail where \(B\ne Y_p\).

The linear part \(G_Y+\mathfrak L_{w(1-\chi)}(E_{\rm out})\)
has integrand at such \(y\), after removing the common kernel
and the normalization \(2/h\),
\[
 \begin{split}
 -c\,\operatorname{sgn} z_n+(a-c)\operatorname{sgn}(d-z_n)
 &= -a\,\operatorname{sgn}z_n \\
 &\quad +2(a-c)1_{\{0<z_n<d\}}.                            \tag{SBC2}
 \end{split}
\]
Here the minus sign in \(G_Y\) applies to \(F^{Y_p}(x)\cdot e(y)\).
The formula for the negative-side \(y\) is identical after
reflection and interchange of the two labels.
The second term on the right is nonnegative.
The first integrates to zero against the even displacement
kernel \(w(u)\phi_{bI_2}(u)\) with the midpoint Gaussian held
at \(y\). Restoring the physical midpoint density costs
\(O(m)\) after normalization because its difference from its
value at \(y\) is \(O(h|u|)\) on these bounded neighborhoods.
The cancellation works on the symmetric displacement ball
\(|z|\le c_1 |y-p|\) and its complement is covered by the tail
bound above. If \(|y-p|\ge r_0\), the gluing probability is
zero except on a fixed-separation tail, and the original
(ST5) estimate applies to the remaining linear term.
The same pair argument with the cutoff identically zero
in the inner selector, namely \(a=c=1\), gives
\[
 \left|\mathfrak L_w(E_{\rm out})\right|\le C(m+h^3).          \tag{SBC3}
\]
Here and below the switch \(a=c=1\) means retaining \(\ell\)
without the radius cutoff.

It remains to charge the mixed part of \(G\).
Its absolute value is at most \(4/h\) times the integral of
\(\eta_R(x,y)w(u)\) over pairs with both endpoints defective,
against the Gaussian pair density.
On \(|y-p|\le3R\), use
\(\eta_R(x,y)\le |x-y|/R\) and the finite displacement first
moment under \(w\). The weighted defective area there is \(O(m)\).
For \(|y-p|>3R\) the inside endpoint lies in \(B_{2R}(p)\), so
separation is at least \(R\), giving the Gaussian tail.
It follows from (SBC2) that
\[
 -G-\mathfrak L_{w(1-\chi)}(E_{\rm out})
                              \le C(m+m/R+h^3).               \tag{SBC4}
\]
The term \(m/R\) here can be replaced by the exact localized
mixed annular interaction from (NTC11).

## Flattening at cost of local cut energy

The triangle geometry is unnecessary for the following
flattening estimate. For \(h\le b\le b_0\) and bounded centers,
the touched physical Gaussian cut across \(B_b(p)\), divided
by \(h\), is \(O(b)\) for \(A\), \(B\), and the pinned
configuration used in (ST8). For \(A\), apply (WD5) with
the replacement filling \(B_b(p)\) by a single phase.
The cross cost is \(O(b)\) because the area of starting points
in a disk whose displacement exits the disk is at most
\(2b|z|\), by parallel chord slicing. The support-sensitive
error in (WD5) contributes \(O(b^2)\).
For \(B\) the same geometric bound applies on each reference
supporting line when endpoints are near the ball, since \(B\)
equals \(Y_p\) there, and the far displacement tail is negligible.
For the pinned competitor the touching cross term is bounded
like a constant fill and the inside-inside cut is that of \(Y_p\).

The local unweighted Euclidean normalized cut of \(A\) on
\(B_b(p)\) is also \(O(b)\): for \(|z|\le b\), the midpoint
density is bounded below, and the remaining pairs cost
\(O(b^2h^{-1}e^{-c b^2/h^2})=O(b)\). The same proof works
for \(B\) and the pinned model. The cut weighted additionally
by \(w\) remains \(O(b)\). In fact
\(w(u)\phi_{b_{\rm cov}I_2}(u)\le C\phi_{4b_{\rm cov}I_2}(u)\)
for \(b_{\rm cov}=2/(1+r)\). Split each displacement for
this wider Gaussian into two equal steps. On step length at
most the physical radius \(b\), the one-endpoint cut on
\(B_b\) telescopes into twice the one-endpoint cut on \(B_{2b}\)
for the original Gaussian step. Symmetry gives a factor at
most two for passing from one endpoint to a touched cut.
The longer steps again cost \(O(b^2h^{-1}e^{-c b^2/h^2})=O(b)\).
This uses only cut bounds on a ball with radius at most twice
the original radius and hence holds uniformly at the small
radii in the proof.

On the core pairs with \(|z|\le R\), the pointwise deviation
of the midpoint density from \(\phi_{aI_2}(p)\) is
\(O(R(|p|+R))\) by the Gaussian gradient. Multiply by the
\(O(R)\) cut bounds just established. On longer steps use the
plain tail bound and the lower restriction on \(R/h\).
The flattening error in (ST8) can therefore be taken to be
\[
                    C R^2(|p|+R)+O(h^3).                    \tag{SBC5}
\]
Euclidean nonnegativity in (ST8) remains valid for the
strictly radially decreasing kernel \(w\phi_{bI_2}\)
used there.

## Propagation through the stress identity

Repeat (ST7)–(ST10), using (SBC4) and (SBC5) in the exterior
residual bound. This gives
\[
 \mathcal R_{w(1-\chi)}(A)
       \le C[h^2\log(1/h)+m+m/R+R^2(|p|+R)].
\]
On the support of \(\chi\) use
\(|H|\le C(|p|+R)w\) up to the Gaussian tail.
The global budget \(\mathcal R_w(A)\le C(h+m+M_1)\) of
(ST2) and \(M_1\le C\sqrt m\) bound the inner term by
\(C(|p|+R)(h+\sqrt m)+O(h^3)\).
The linear signed part costs \(C(m+|p|\sqrt m)\) directly
by (ST5), and the model stress residual costs
\(C(h|p|+h^2)\) by (ST4).
Apply (DJ5), absorb the terms with small coefficients of \(|p|\),
and use the exterior residual to pay the absolute outer
signed stress, as in (ST10). Hence
\[
    \delta\le C\bigl[h^2\log(1/h)+
        R(h+\sqrt m)+R^3+m/R+m\bigr].
\]
Write \(k=h+\sqrt m\) and take a sufficiently large
constant multiple of
\(\max(h\sqrt{\log(1/h)},\sqrt{m/k})\) for \(R\).
For small parameters this meets the lower restriction on \(R\),
since \(\sqrt{m/k}\ge\sqrt m\). If the second term defines
the maximum, \(R^2\le Ck\) because \(m\le k^2\), so
\(Rk+R^3+m/R\le C\sqrt{mk}\).
If the first term defines the maximum,
\(m\le Ckh^2\log(1/h)\), and \(m/R\le C\sqrt{mk}\).
Also \(R h=O(h^2\log(1/h))\), \(R^3=O(h^2\log(1/h))\),
and \(R\sqrt m\le C\sqrt{mk}\).
These estimates and
\(\sqrt{mk}\le\sqrt{hm}+m^{3/4}\) give (SBC1).
If \(\delta\) is bounded below by a positive multiple of \(h\)
on a subsequence and \(m=o(\delta^{4/3})\), each term in (SBC1)
is \(o(\delta)\), a contradiction.
