# Fixed-radius pinning across mixed-tag junctions

Let \(r\in[1/(1+10^{-9}),1)\), and let \(T\) be the centered regular three-sector tripod. Suppose an ordinary partition \(A\) agrees with \(T\) outside the physical ball \(B_{1/40000}\). Suppose, for one reference pair of labels \(A_-,A_+\), their occupancies lie in the two respective closed halfplanes of their reference supporting line. The third label can occupy either halfplane, with arbitrary compact defects relative to its reference sector. Then \(S_r(A)<S_r(T)\) unless \(A=T\) almost everywhere. No balance or mirror symmetry assumption is needed.

This comparison controls genuinely mixed-tag defects. For actual maximizers, the orientation argument below removes the separation condition when there is compact exterior agreement.

## Exact product weight and geometry

Use (FP1) with \(e=\sqrt{2(1-r)}\) and \(b^2=(1+r)/(2r)\), then change noise coordinates \(x\) to \(x/b\). The cut difference has the sign of the one with kernel
\[
 K(x,y)=G(x-y)w(x)w(y),\qquad
 w(x)=\exp(-q|x|^2/2),\qquad q=(1-r)/r.
\]
Write \(J_w\) for the corresponding cut difference and \(J\) for its counterpart computed with the unweighted kernel \(G\). Both use ordered pairs and standard plane Gaussian \(G\). Let \(Q=\max\{1,R_{\mathrm{phys}}/(eb)\}\), where \(R_{\mathrm{phys}}=1/40000\). For now assume \(qQ^2\le10^{-9}\).

Take coordinates \((s,u)\) along and normal to the separated reference line, with \(s>0\) along the outgoing pair ray and \(u>0\) toward the plus label. Put \(D=\{u>0\}\), let \(\sigma\) reflect in that line, and write \(K^-(x,y)=K(x,y)\), \(K^+(x,y)=K(x,\sigma y)\) on \(D^2\). The reference spectator restriction on \(D\) is \(m_0=1_{\{g>0\}}\), where \(g(s,u)=-s-u/\sqrt3\).

## Reflection can be imposed after the comparison

For the given partition let \(m,n\) be the third-label indicators on \(D\) and the reflected other side. The two outer labels are determined by these indicators and by separation. In the exact folded agreement the part depending on \(d=m-n\), with \(m+n\) held fixed, is
\[
 \iint (K^- -K^+/2)(x,y)d(x)d(y)\,dx\,dy.
\]
Indeed the two same-side binary contributions are against \(K^-\), and the cross-side agreement is \(2\iint K^+ m(x)n(y)\). The coefficient is strictly positive since \(K^-\ge K^+>0\). Pointwise replacing \((m,n)\) by their maximum and minimum preserves the sum and changes \(d\) to \(|d|\), which cannot decrease agreement.

Now \(d\ge0\). Compare to the two partitions obtained by duplicating \(m\), respectively \(n\), on both sides. The sum of their same-side agreements equals twice the given one, while their summed cross-side agreement minus twice the given one is \(2\iint K^+d(x)d(y)\), strictly positive unless \(d=0\) almost everywhere. Both competitors agree with \(T\) outside the same ball. If every reflection-symmetric separated competitor is strictly inferior to \(T\) unless it equals \(T\), these elementary comparisons imply strict inferiority for every separated competitor with \(d\ne0\) initially as well. If the weight is removed, all agreement comparisons in this paragraph mean the finite differences relative to \(T\). The weighted integrals themselves are finite.

## Quantitative signed calibration for the symmetric case

Assume \(m=n\) now and put \(K_*=2K^-+K^+\), \(P(x)=\int_D K^+(x,y)\,dy\). The exact folded cut difference (the weighted version of J10) is
\[
 J_w=\iint_{D^2} K_*[|m(x)-m(y)|-|m_0(x)-m_0(y)|]
       -2\int_D P(x)(m-m_0)(x)\,dx. \tag{1}
\]
Use the antisymmetric calibration \(z_{xy}=\operatorname{sgn}(g(x)-g(y))\). For a real \(c\), the spectator leaf \(m_c=1_{\{g>c\}}\) comes from translating the whole reference tripod by \(p_c=(-c,0)\), and at \(g(x)=c\) the translated spectator and plus labels tie for every isotropic Gaussian centered at \(x\). In fact \(x\) belongs to their outgoing boundary ray. Let \(D_K(x)=\int_DK_*(x,y)z_{xy}\,dy\). By splitting at \(g(y)=g(x)\) and folding the two full label rows,
\[
 D_K(x)-P(x)=-2(U_{M_c}(x)-U_{+_c}(x)),\qquad c=g(x),
\]
where \(U_L=\int K(x,y)1_L(y)\,dy\). For the unweighted kernel this vanishes identically.

For weighted \(K\), completion of the square gives
\[
 U_L(x)= w(x)r e^{-qr|x|^2/2}\operatorname{\mathbb P}
            (r x+\sqrt r Z\in L),\qquad Z\sim N(0,I_2).
\]
The mean \(p_c+r(x-p_c)\) still lies on the leaf's outgoing tie ray. Its difference from the actual mean \(rx\) is \((1-r)p_c\). The directional derivative of a unit-bounded scalar Gaussian convolution of covariance \(rI\) is bounded by \(\sqrt{2/\pi}/\sqrt r\) (integrate the magnitude of the directional derivative of its density). Applying this to \(1_{M_c}-1_{+_c}\) and using the prefactor at most one gives
\[
 |D_K(x)-P(x)|\le 2\sqrt{2/\pi}\frac{1-r}{\sqrt r}|g(x)|
                    \le 2q|g(x)|.                              \tag{2}
\]
The Euclidean linear score regret \(L_{\rm lin}\) of (RC3) is
\[
 L_{\rm lin}=2\int_D \frac{\sqrt3}{2}|g(x)|\,|m(x)-m_0(x)|\,dx.
\]
Here \((\sqrt3/2)|g|\) is the unsigned normal distance to the spectator/plus supporting line. Thus the additional linear term in (1), after subtracting the calibration, costs at most \(4qL_{\rm lin}\).

Write
\[
 \Psi(x,y)=|m(x)-m(y)|-z_{xy}(m(x)-m(y))\ge0 .
\]
The reference \(m_0\) has zero slack pointwise. Also \(J=\iint K_*^{0}\Psi\), where superscript \(0\) means \(q=0\), by the exact unweighted tie identity. It suffices to retain the weighted slack for pairs in \(B_{Q+T_0}^2\), where it is at least \(e^{-q(Q+T_0)^2}\) times the unweighted slack.

Every positive-slack pair has a changed endpoint \(x\in B_Q\). If its other endpoint \(y\notin B_{Q+T_0}\), then \(m(y)=m_0(y)\) and \(g(y)\) lies between \(0\) and \(g(x)\). This follows by checking the two possible flips of the changed binary endpoint. The direct and reflected distances from \(x\) to \(y\) are both greater than \(T_0\). On either tail \(G_1\le 2e^{-T_0^2/4}G_{\sqrt2}\). The Gaussian mass in the slab between those two levels of \(g\) is at most \(|g(x)|\), since its width is \(\sqrt3|g(x)|/2\) and the maximum one-dimensional Gaussian density of variance 2 is below one. This remains true for the reflected slab. The factors from \(\Psi\le2\), \(K_*=2K^-+K^+\), and ordered pairs give
\[
 \iint_{D^2\setminus B_{Q+T_0}^2}K_*^0\Psi
 \le 24e^{-T_0^2/4}\int_D |g||m-m_0|
 \le24e^{-T_0^2/4}L_{\rm lin}.
\]
Consequently the absolute tail does not need to be compared to the total changed area. Both errors charge only actual linear regret:
\[
 J_w\ge e^{-q(Q+T_0)^2}J
              -[4q+24e^{-T_0^2/4}]L_{\rm lin}.                   \tag{3}
\]

## Constants and stated physical radius

By (RC3), \(L_{\rm lin}\le1.2\cdot10^7Q^2J\) for every compact defect in \(B_Q\), \(Q\ge1\). Choose \(T_0=2\sqrt{\log(10^{11}Q^2)}\le12Q\). The last inequality follows from \(\log(10^{11})<26\) and \(2\log Q\le Q^2-1\). Using \(e^{-z}\ge1-z\), (3) and \(qQ^2\le10^{-9}\) yield \(J_w\ge0.94J\). Strictness for a nonzero compact ordinary defect follows from strict Euclidean tripod pinning (J10–J13, or QJ6).

For the displayed correlation interval and the stated physical radius,
\[
 qQ^2=\max\left\{q,\frac{R_{\rm phys}^2}{1+r}\right\}\le10^{-9}.
\]
For an arbitrary competitor the separation condition is used in the folding identity. For a maximizer, the next argument uses the full-line score identity to justify orientation before applying the comparison.

## Compact-exterior maximizers have automatic separation for the comparison

Suppose now that \(A\) is an actual balanced maximizer and agrees with \(T\) outside the fixed physical disk. No separation or symmetry of \(A\) is imposed. Its stationary score difference for the selected pair of reference labels \(i,j\) equals their constant price difference on the exterior reference ray. To justify the equality, approach each ray point from the two open label sides on which the winner inequalities hold almost everywhere, and use continuity. The restriction of the score difference to the whole line is real analytic, so the equality holds on the whole line. The reference score difference is zero there by reflection. The OU convolution of the compact difference tends to zero as the source point goes to infinity on that line, so the pair price difference vanishes. In tangent and normal coordinates \((s,v)\), the decomposition of the OU conditional density gives
\[
  \int_{\mathbb R}
      (1_{A_i}-1_{A_j})(s,v)\,d\gamma_{1-r^2}(v)=0
     \quad\text{for a.e. }s .
\]
Indeed the bounded function on the left has longitudinal Gaussian convolution zero everywhere. It decays to zero and in fact is compactly supported, since beyond the compact difference the reference pair contrast is odd. Fourier inversion or injectivity of the Gaussian transform proves the displayed equality. This is CD1.

For \(f=1_{A_i}-1_{A_j}\), freeze the third cell. The split-dependent part of stability is \(\langle f,T_rf\rangle/2\). Put \(a=r/(1-r^2)\), and let \(\mu\) be planar \(N(0,(1-r^2)I)\). The kernel factorization for this expression, up to \(1-r^2\), is \( e^{a ss'} e^{a vv'}\) against \(\mu\otimes\mu\). Split \(e^{a vv'}\) into \(1\) and its difference from \(1\). The transverse constant part equals zero for \(f\) by the displayed slice identity. For \(f_*=\operatorname{sgn}(v)|f|\), it is nonnegative, since the kernel \(e^{a ss'}\) is positive semidefinite. For example, expand into the rank-one monomials \((a^k/k!)s^ks'^k\). Absolute convergence under the Gaussian law follows from \(a(1-r^2)=r<1\). The remaining form is the quadratic pairing of \(\operatorname{sgn}(v) f\) against the entrywise nonnegative kernel
\[
 e^{a ss'}(e^{a vv'}-1)\operatorname{sgn}(vv') .
\]
It cannot decrease under replacing \(\operatorname{sgn}(v) f\) by its absolute value. Thus the oriented partition with pair contrast \(f_*\) has stability at least that of \(A\). This is the energy part of CD5, and it does not depend on preservation of the two individual masses. Orientation leaves the same reference exterior because the reference labels are already oriented there. It produces an ordinary separated partition, so the unbalanced comparison proved above bounds its energy by \(S_r(T)\).

For equality, if the original split is misoriented on a positive-measure set, there is also a positive-measure correctly oriented set in the reference exterior. The remaining entrywise-positive form then strictly increases on the two cross products of those sets. Thus if \(A\) is a maximizer, it coincides with its oriented partition, which coincides with \(T\) by strict separated pinning. This proves automatic compact-exterior rigidity at \(r\ge1/(1+10^{-9})\) for the fixed physical radius \(1/40000\).

In particular, the confinement result of Thin Exterior Propagation ending at radius \(R_*=\sqrt{[(\ell+3\sigma)/r]^2+w^2}\) can use \(R_*\le1/40000\) with \(r\ge1/(1+10^{-9})\). Its earlier shrinking radius condition \(R_*\le10^{-4}e^{1/3}\) is unnecessary on this range. The compact theorem does not establish uniform thin-binary-tube entry for arbitrary maximizers.

## Compact theorem across \([.892,1)\) with a smaller fixed radius

At \(r\ge1/(1+10^{-9})\) use the preceding theorem. Otherwise let the physical compact radius be \(10^{-8}\), set \(q=(1-r)/r>10^{-9}\), and use the exact rescaled radius \(Q_0=10^{-8}/(eb)\), without imposing \(Q_0\ge1\). Then
\[
 qQ_0^2=\frac{10^{-16}}{1+r},\qquad Q_0^2<10^{-7}.
\]
It suffices in this range to prove a direct small-support comparison for arbitrary ordinary partitions, without stationarity. Let \(d=1_A-1_T\) and \(m=|\{A\ne T\}|\) in rescaled coordinates. For each changed point \(x\) transferred from reference \(i\) to \(j\), denote its normal distance from the reference supporting line by \(a_{ij}(x)\). Under \(|x|\le Q_0<1/1000\) the unweighted pair score \(F_{ij}(x)\) is at least \(a_{ij}(x)/96\). Indeed, reflect the sources from \(T_j\) onto \(T_i\), and retain only the disk of radius \(1/4\) about the unit bisector of \(T_i\). It lies in \(T_i\). On this disk the normal depth \(y_n\) is greater than \(3/5\), and \(|x-y|\le63/50\). The paired Gaussian difference is
\[
 G(x-y)\,[1-e^{-2 a_{ij}(x)y_n}]
 \ \ge\ (6\pi)^{-1}a_{ij}(x).
\]
Here \(e^{4/5}<3\), \((63/50)^2/2<4/5\), and \(1-e^{-v}\ge(19/20)v\) for \(0\le v\le1/20\). Integrate over the disk of area \(\pi/16\). The exact weighted conical row estimate (FP2) and Gaussian completion bound the weighted pair score below by \(r^3w(x)^2 F_{ij}(x)\); this is at least \(a_{ij}(x)/192\) since \(r\ge.892\) gives \(r^3>7/10\) and \(w^2\ge9/10\).

For each unordered transfer pair, a subset of its transfers within normal depth \(u\) has area at most \(4Q_0u\) by the tangential extent \(2Q_0\). Thus a pair's total area \(m_j\) contributes at least \(m_j^2/(8Q_0)\) to the Euclidean linear regret by integrating the lower bound \(m_j-4Q_0u\) on the area at depth greater than \(u\). Summing over the three unordered pairs yields \(L_{\rm lin}\ge m^2/(24Q_0)\). The quadratic gain term is at most \(m^2/\pi\) since \(|d(x)|\le\sqrt2\), the weights are at most one, and \(\sup G=1/(2\pi)\). Therefore
\[
 J_w\ge \left(\frac1{96}-\frac{24Q_0}{\pi}\right)L_{\rm lin}>0
\]
for a nontrivial defect, using \(Q_0<1/1000\) and \(\pi>3\). Consequently an actual balanced maximizer that agrees with a centered reference outside \(B_{10^{-8}}\) is exactly the reference, for every \(r\in[.892,1)\). This is a geometric entry theorem at those rates rather than an unrestricted comparison.

## A single spectator exterior and one isolated end suffice

The preceding compact-maximizer conclusion applies with less exterior information on \(A\). Let \(r\ge1/(1+10^{-9})\). Suppose the spectator \(A_k\) alone agrees with \(T_k\) outside \(B_{1/40000}\). In the coordinates \((s,v)\) of the pair line opposite that spectator, assume that on some full half-plane \(s>s_*\) the two other labels are exactly the upper and lower sides of a bounded graph \(v=h(s)\), with the reference tag on each side. No restrictions are imposed on their split elsewhere. Then \(A=T\) up to null sets. An exact interface segment on the centered reference pair line also suffices up to relabeling.

Indeed the bounded isolated-end straightening theorem applies to \(h\) and supplies an eventual constant \(b_0\) (the same mechanism as in Thin Exterior Propagation). Its pair-score pressure is constant on the tail of \(v=b_0\); by analytic continuation it is constant on the full line. As \(s\to-\infty\), the conditional center tends to infinity along the interior bisector of \(T_k\), so the probability of either of the other actual labels tends to zero by the hypothesis on \(A_k\). Thus the pressure is zero. As \(s\to+\infty\), ordinary Gaussian tails and the eventual binary constant graph give pressure \(2\Phi((r-1)b_0/\sqrt{1-r^2})-1\). This forces \(b_0=0\). The slicing proof of CD1 then applies although the initial split difference need not be compact: the bounded transverse projection is a tempered distribution, and longitudinal Gaussian convolution is injective on tempered distributions. For example, on the Fourier side its nonvanishing multiplier implies that the projection annihilates each compactly supported smooth test after division by the multiplier and therefore vanishes.

Now orient the pair contrast as above. The oriented \emph{partition} agrees with the full \(T\) outside the fixed disk because its spectator stayed fixed and the other labels are correctly assigned on each side of the reference line. The stability comparison is strict if any wrong-side split occurs, since the properly split original positive-half-plane tail has positive measure. We can apply the unbalanced separated theorem to the oriented partition exactly as before. This argument also applies if there is any open straight interface segment on the centered reference pair line with the two relevant labels on its sides, in place of the bounded graph assumption. Indeed continuation from this segment already gives CD1 after using the spectator in the negative tail, and the segment supplies a correctly oriented set of positive measure if its labels have the reference tags. If the tags are reversed on the segment, the nondecrease proof remains valid. Equality in the orientation comparison with any misoriented set then implies that the original has no correctly oriented points, so is globally reversed relative to its oriented version. In that case equality of the oriented partition with \(T\) still gives a simplex up to the exchange of those two labels.

[Exact product kernel (FP1–FP2)](THREE_CELL_EXACT_PRODUCT_CORE_PINNING.md)
· [Euclidean linear regret (RC3)](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)
· [Full-line identity and orientation (CD1, CD5)](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md)
· [Exterior straightening (XT2)](THREE_CELL_THIN_EXTERIOR_PROPAGATION.md).
