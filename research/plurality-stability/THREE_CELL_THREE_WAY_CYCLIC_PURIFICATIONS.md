# Three-way cyclic purifications tied to the actual radial trace

Let \(f=1_A\) be an ordinary balanced planar three-partition, \(\omega=e^{2\pi i/3}\), and \(R\) the rotation by \(2\pi/3\). On real label fields let \(Gf(x)=L f(R^{-1}x)\), where the cyclic label permutation \(L\) multiplies the complex root encoding by \(\omega\). Put \(P=(I+G+G^2)/3\), \(F=Pf\), \(H=f-F\), \(B=S_r(H)\), and \(\mathcal L=S_r(T)-S_r(F)\). The transported palette at \(x\) is the multiset of labels in \((f(x),Gf(x),G^2f(x))\). Each palette is pure, mixed of type \(2+1\), or all-distinct. Let \(D_2(R_0)\), \(D_3(R_0)\) be the fractions of the latter two types on the physical radius \(R_0\). Then \(M=\frac49D_2+\frac23D_3\) is the actual circular trace of \(|H|^2\). Use the positive radial operators \(K_j\) with the kernel of (CG2), on \(d\nu(R_0)=R_0e^{-R_0^2/2}\,dR_0\).

[Original cyclic trace comparison](THREE_CELL_CYCLIC_PURIFICATION_GAIN.md)

## The three-competitor identity

Choose an ordering of the palette at each orbit representative, with multiplicity, and extend equivariantly. The resulting fields \(g_0,g_1,g_2\) are ordinary cyclic partitions with equal label masses on every circle, and their average is \(F\). Conversely, any such three cyclic ordinary fields with average \(F\) have exactly these local palette multiplicities. Write \(a_j=g_j-F\). Exact expansion yields
\[
 S_r(g_j)=S_r(F)+2\langle a_j,T_rF\rangle+S_r(a_j),\qquad
 \mathcal L\ge \max_j\{2\langle a_j,T_rF\rangle+S_r(a_j)\}
               \ge \tfrac13\sum_j S_r(a_j).
 \tag{PG1}
\]
The cross terms cancel only in the average because \(\sum_j a_j=0\). The individual bound retains them and the three-way comparison. Equal-width circular rearrangement suffices here. If \(S_r(f)\ge S_r(T)\), orthogonality also gives \(\mathcal L\le B\).

For complex encodings \(z_{g_j}=\sum_i\omega^i g_{ji}\), set
\[
 v=\frac13\sum_j\omega^{-j}z_{g_j},\qquad
 w=\frac13\sum_j\omega^j z_{g_j},\qquad
 Q(u)=\langle u,T_ru\rangle_{\mathbb C}.
\]
The slot Fourier transform is unitary with normalized counting measure on the three indices. Its zeroth coefficient is \(z_F\). The real zero-label-sum encoding changes squared norm by \(3/2\), so
\[
 \tfrac13\sum_j S_r(a_j)=\tfrac23\big(Q(v)+Q(w)\big).
 \tag{PG2}
\]

## Two positive radial tests

First sort the palette by the projections of the transported roots onto \(e^{i(\theta+\psi)}\). Denote the outputs by \(g_-,g_0,g_+\), put \(b^\psi=g_0-F\), and put \(a^\psi=(g_+-g_-)/3\). These are the support choices \(a^\psi\) of (CG1). Ties may be broken equivariantly and null sets of \(\psi\) do not affect the averaging. The extreme perturbations are \(-b^\psi/2\pm3a^\psi/2\), so (PG1) gives
\[
 \mathcal L\ge \tfrac32 S_r(a^\psi)+\tfrac12 S_r(b^\psi).
\]
On a mixed orbit the centered middle field is \(b_*=\mathbf e_{\rm majority}-F\), independent of \(\psi\). Put \(b_*=0\) on pure and all-distinct orbits. On an all-distinct orbit \(b^\psi\) selects the middle root and has mean zero in \(\psi\). Its encoding selects a given root on the two arcs of length \(\pi/3\) centered at angles \(\pm\pi/2\) about that root. For \(m\equiv4\pmod6\), the Fourier coefficient in \(\theta+\psi\) is
\[
 \frac{6\sin(m\pi/6)\cos(m\pi/2)}{\pi m}
 =\frac{3\sqrt3}{\pi m}.
\]
All other coefficients vanish, since the middle selection is unchanged under a half-turn of the projection axis and equivariant under rotation by \(2\pi/3\). The two parts of \(b^\psi\) are orthogonal after averaging the quadratic energies over \(\psi\). Use (CG2) on \(a^\psi\) and demodulate and apply Jensen in each positive radial block on the all-distinct part. This gives
\[
 \mathcal L\ge
 \frac{27}{4\pi^2}\sum_{m\equiv1\ (6)}\frac{\langle M,K_{|m|}M\rangle}{m^2}
 +\tfrac12 S_r(b_*)
 +\frac9{\pi^2}\sum_{m\equiv4\ (6)}
      \frac{\langle D_3,K_{|m|}D_3\rangle}{m^2}.
 \tag{PG3}
\]
The residue class sums are over all signed integers in the indicated class.

A complementary ordering optimizes \(v\) in (PG2). On a type \(2+1\) palette let \(\delta\) be the minority root minus the majority root. The three minority slots give \(v=\delta\omega^j/3\) up to a change in the sign of the slot index. Select the choice maximizing \(\Re(e^{-i(\theta+\psi)}v)\). On an all-distinct palette first select the orientation with \(w=0\), then choose \(v\) from the three roots, maximizing its projection on angle \(\theta+\psi-\pi/6\). These choices extend equivariantly since rotating the physical point rotates the palette, the optimizing projection, and the feasible values of \(v,w\) by the same angle.

An equilateral palette of radius \(a\) whose first root has argument \(\vartheta\) gives the coefficient \(3a\sin(m\pi/3)e^{i(1-m)\vartheta}/(\pi m)\) for \(m\equiv1\pmod3\). For type \(2+1\), \(a=1/\sqrt3\), and \(\vartheta\in\pi/6+(\pi/3)\mathbb Z\). For all-distinct \(a=1\) and \(\vartheta=0\) can be used. For \(m\equiv1\pmod6\), the type \(2+1\) phase is \(e^{i(1-m)\pi/6}\), while the all-distinct projection offset contributes \(e^{-im\pi/6}\). After removing the common unit factor, the shared coefficient field is \(c_1D/m\), with
\[
 c_1=3\sqrt3/(2\pi),\qquad D=D_2/\sqrt3+e^{-i\pi/6}D_3 .
\]
Then \(\Re D=(3\sqrt3/4)M\). Positivity in each real radial operator implies that the quadratic form on \(D\) is the sum of those on its real and imaginary parts. Demodulation and Jensen give
\[
 \mathcal L\ge\frac9{2\pi^2}
      \sum_{m\equiv1\ (6)}\frac{\langle D,K_{|m|}D\rangle}{m^2}
 =\frac{243}{32\pi^2}
      \sum_{m\equiv1\ (6)}\frac{\langle M,K_{|m|}M\rangle}{m^2}
 +\frac9{8\pi^2}
      \sum_{m\equiv1\ (6)}\frac{\langle D_3,K_{|m|}D_3\rangle}{m^2}.
 \tag{PG4}
\]
Thus the uniform coefficient in (CG2) improves by \(27/16\), with a separate nonnegative reserve on the all-distinct fraction. The \(27/16\) improvement requires shifting the projection angle on all-distinct palettes. With no shift the relative signs for \(m\equiv7\pmod{12}\) are opposite. Neither trace comparison can reject a formal spectrum paired with an actual cyclic field if the only failure is the realized spectrum of its residual.

## Sector-gauge purifications preserve actual residual moments

Write \(\zeta_b\) for the complex root-encoding component of the original field with \(G\)-eigenvalue \(\omega^b\), for \(b=0,1,2\). Thus \(\zeta_0=z_F\), and \(\zeta_b\) supports angular frequencies \(m\equiv1-b\pmod3\) since \(G e^{im\theta}=\omega^{1-m}e^{im\theta}\). Write \(h_m(R_0)\) for the angular coefficient of \(\zeta_b\) in that class when \(b\ne0\). For an integer \(k\equiv1\pmod3\), positive or negative, set
\[
 \eta_\psi(x)=\left\lfloor\frac{3(k\theta+\psi)}{2\pi}\right\rfloor\bmod3,\qquad
              g_j^\psi(x)=G^{j+\eta_\psi(x)} f(x).
\]
This is well defined because \(k\) is integral. Under \(R\), \(\eta_\psi\) increases by one modulo three, so each \(g_j^\psi\) is equivariant. Its value lies in the same pointwise transported palette, with average \(F\) over \(j\). The \(b\)-th nonzero slot coefficient is \(\omega^{b\eta_\psi}\zeta_b\). The multiplier as a function of \(k\theta+\psi\) has Fourier coefficients only at \(n\equiv b\pmod3\), with squared magnitudes \(27/(4\pi^2 n^2)\), by direct integration on the three arcs of length \(2\pi/3\). Multiplication shifts \(m\) to \(m+kn\), and averaging the energy over uniform \(\psi\) deletes all terms with unequal multiplier frequencies. Parseval and boundedness of \(T_r\) justify the series and the averaging, first for \(L^2\) polynomial projections of the multiplier and the angular fields, then by convergence on the product of \(\psi\) and the physical plane. Thus the exact average of the quadratic perturbation energies in (PG1) has the following form.
\[
 \mathcal L\ge\frac23\sum_{b=1}^2\sum_{m\equiv1-b\ (3)}
      \sum_{n\equiv b\ (3)}\frac{27}{4\pi^2 n^2}
       \langle h_m,K_{|m+kn|}h_m\rangle .
 \tag{PG5}
\]
The actual noncyclic radial coefficients stay the same in the old and new energies. The construction applies to arbitrary measurable balanced assignments at each positive correlation. A common \(k\) couples all retained blocks.

## Finite inequalities on the same polar moments

Set \(d=1-r^2\). The positive Bessel expansion of the original \(m\)-block includes the terms
\[
 b_{m,j}=\frac2{3d}
     \frac{(r/(2d))^{|m|+2j}}{j!(|m|+j)!}
     \left|\int h_m(R_0)R_0^{|m|+2j}
           e^{-r^2R_0^2/(2d)}\,d\nu(R_0)\right|^2,\qquad j\ge0.
\]
Their sum over noncyclic \(m,j\) equals \(B\). For a moment of total polar power \(p=|m|+2j\), a target index \(m'\) of the same parity with \(|m'|\le p\) retains exactly that same moment, multiplying its coefficient by
\[
 \frac{j!(|m|+j)!}{j'!(|m'|+j')!},\qquad
     j'=\frac{p-|m'|}{2}.
\]
This factor is greater than one whenever \(|m'|<|m|\) and their parity agrees. For a reduction in absolute index from \(|m|\) to \(|m|-2\), it is \((|m|+j)/(j+1)\).

For example, use the same \(k=-2\) in every block. The term \(n=1\) reduces \(m=3\) to \(1\), and \(n=-1\) reduces \(m=-4\) to \(-2\). A challenger with \(S_r(f)\ge S_r(T)\) must therefore satisfy
\[
 \frac{27}{4\pi^2}
 \sum_{j\ge0}
       \left[ \frac{3+j}{1+j}b_{3,j}
              +\frac{4+j}{1+j}b_{-4,j}\right]\le B.
 \tag{PG6}
\]
Using \(k=4\) sends \(m=-3,2\) to \(1,-2\), respectively. The second shift has no improvement in absolute index, so its coefficient ratio is one. More generally, each odd noncyclic \(m\) with \(|m|\ge3\) has an admissible \(k\) sending it to \(1\) using \(|n|=1\), and each even noncyclic \(m\) with \(|m|\ge4\) has one sending it to \(-2\). The resulting head concentration caps hold even for profiles whose radial coefficients change sign or phase. For example (PG6) requires \(b_{3,0}/B\le4\pi^2/81<.488\) and \(b_{-4,0}/B\le\pi^2/27<.366\). These exclusions apply at every positive \(r\) and use the exact projected radial moments. They still permit residuals dominated by angular frequencies zero, minus one or two.

The inequalities (PG3), (PG4), and (PG5) can constrain the same actual profile and spectrum by retaining their maximum. Their terms cannot be added across different triples. At a fixed \(\psi\), (PG1) also applies individually. All three are balanced ordinary competitors with the same palette, so their cross terms and higher harmonics need no independent phase choices.


## A compact-core improvement in the type-rich region

Independently of (PG3)–(PG5), the same three palette types sharpen the squared trace localization in (CG5)–(CG6). Let \(\alpha\in[0,1]\) and assume \((2/3)D_3\ge\alpha M\) at almost every radius. For a profile with radii of noncyclic defect at most \(R_*\), the directed bounds below prove \(B=0\) on the respective correlation-wide regions.

To prove this claim, put \(q=(2/3)D_3/M\) whenever \(M>0\). The combined fractional proportion in (CG4) is \(s=(9/4-3q/4)M\). Its first angular coefficient loss there is at least \(g(s)+D_3/2\), with \(g(s)\ge g(1)s^2\) by monotonicity of \((1-\cos t)/t^2\). Since \(M\le2/3\), this improves the coefficient \(a_0\) in (CG4) to
\[
 a_\alpha=g(1)(9/4-3\alpha/4)^2+9\alpha/8 .
\]
Indeed the corresponding expression in \(q\) is increasing on \([0,1]\) because \(g(1)=\sqrt3/(2\pi)<1/3\). For \(\alpha=1\) every fractional palette is all-distinct. Among all sets on the circle with fraction \(s=D_3\), the least possible coefficient loss is
\[
 g_3(s)=\frac3\pi\left[\sin(\pi/3)-\sin\big(\pi/3-\pi s/3\big)\right].
\]
This follows by filling the locations of smallest root maximum nearest the reference sector boundaries. Then \(g_3'(s)\le1\) and \(g_3(s)\ge s/2\), so \(g_3(s)/s^2\) is nonincreasing and \(g_3(s)\ge c_1 s^2\). For \(\alpha=1\) use the stronger \(a_\alpha=9c_1/4\).

The orbit-averaged \(|H|\) equals \(\sqrt2\) times the type \(2+1\) contribution to \(M\), plus \(\sqrt{3/2}\) times its all-distinct contribution. Thus (CG6) improves its leading \(\sqrt2\) to \(\beta_\alpha=\sqrt2[1-(1-\sqrt3/2)\alpha]\). With the \(V_r,k_r,J_r\) of (CG5)–(CG7) and support inside \(R_*\), set
\[
 \overline B=\left[\tfrac23\beta_\alpha\int_0^{R_*}V_r\,d\nu\right]^2,\qquad
 C^2=\frac{\beta_\alpha^2J_r(R_*)}
      {a_\alpha k_r\left(c_1+\sqrt{[c_1^2-\overline B/k_r]_+}\right)} .
\]
The support cap gives \(B\le\overline B\). Cauchy–Schwarz exactly as in (CG7) yields \(\sqrt B\le C\sqrt B\). Thus \(C^2<1\) excludes a nonsimplex challenger by cyclic rigidity.

The checker uses 100 equal rate slabs and 512 equal radial panels, with 100-bit Arb throughout. Lower bounds on the denominator and upper bounds on \(\overline B,J_r\) are used on every rate slab. The following entries hold uniformly throughout \([.90,.91]\).

| Fraction \(\alpha\) | Outer support radius \(R_*\) | Directed upper bound on \(C^2\) |
| --- | --- | --- |
| \(1/4\) | \(.471\) | \(.987\) |
| \(1/2\) | \(.485\) | \(.989\) |
| \(3/4\) | \(.500\) | \(.988\) |
| \(1\) | \(.523\) | \(.995\) |

The cutoff is for the support of \(H\), with no support assumption on \(F\). The type-rich hypothesis is also required throughout the defect support. This compact refinement uses the type-dependent score loss and the exact mean length in the feature upper bound, separately from the angular lower bounds of (PG3)–(PG5).


## Matched numerical comparison

At \(r=.905\) take the same cyclic field \(F_\delta=(T+T_\delta+T_{-\delta})/3\) as in the trace obstruction. An ordinary balanced realization chooses the three radial bands of exactly equal Gaussian mass, cyclically assigning the three templates to the three slots from band to band. Its ordinary noncyclic residual and the purified fields all use the same orbit palette. Midpoint integration in equal-mass radial cells, angular Fourier modes \(|m|\le36\), and 24 sorting phases give the following floating-point results on a \(120\)-ring, \(720\)-angle grid tuned to \(\mathcal L\) near \(.06\).

* \(\mathcal L\simeq .0601204\), \(B\simeq .0110544\), and \(M\simeq .144444\).
* The simple radial lower values are about \(.00798165\) from (CG2) and \(.0134690\) from (PG4).
* The phase-sorted triplets have an average quadratic increase of \(.0541672\). The best individual increase with its cross term is \(.0601204\).
* The optimized-slot triplets have an average quadratic increase of \(.0563830\). The best individual increase with its cross term is \(.0601204\).
* The tested actual-slot sector gauges \(k=-5,-2,1,4,7\) have average quadratic increases between \(.0113\) and \(.0137\), and best individual gains between \(.0273\) and \(.0339\).

Each result uses all three competitors and their actual cross terms. For this actual realization, even the weaker trace-only (PG4) lies above the measured residual. The artificial spectral data paired with \(F_\delta\) in the earlier obstruction cannot be ruled out from its trace and \(F_\delta\) alone. There is also an exact sense in which (PG1) can be sharp on this cyclic field: the three rotated templates are ordinary equilibrated purifications with that average. Each is a simplex with energy \(S_r(T)\), so all three individual bounds in (PG1) attain \(\mathcal L\) for that triplet. The computed \(\mathcal L,B\) and gauge margins are diagnostics rather than certified constraints on other realizations of the cyclic field.


## Optional radial-phase gauge

For any measurable real radial function \(\varphi\), use the same three ordinary competitors as in (PG5), with \(\eta_\psi=\lfloor3(k\theta+\psi+\varphi(R_0))/(2\pi)\rfloor\bmod3\). Rotation still increases the gauge by one modulo three. In the proof of (PG5), its \(n\)-th multiplier coefficient is now multiplied by \(e^{in\varphi(R_0)}\). Hence
\[
 \mathcal L\ge \frac23\sum_{b=1}^2\sum_{m\equiv1-b\ (3)}
      \sum_{n\equiv b\ (3)}\frac{27}{4\pi^2 n^2}
       \left\langle e^{in\varphi}h_m,K_{|m+kn|}(e^{in\varphi}h_m)\right\rangle .
 \tag{PG7}
\]
The same \(\varphi\) is used for all blocks. For any one selected \((m,n)\) in the sum, choose \(\varphi=-\arg h_m/n\) where \(h_m\ne0\) and zero elsewhere. The selected radial coefficient becomes \(|h_m|\). For example \(m=0,k=1,n=1\) gives
\[
 \mathcal L\ge\frac{27}{4\pi^2}\frac23
                  \langle |h_0|,K_1|h_0|\rangle .
\]
This choice of radial phase can remove cancellations from the angularly invariant residual. Inequalities certified using another choice of phase, including \(\varphi=0\) in (PG5), give separate bounds on the same \(\mathcal L\).

For a quantitative use of the last inequality, suppose only the \(m=0\) coefficient is supported on \([0,u]\). Other coefficients may extend farther. Balance gives \(\int h_0\,d\nu=0\). Put \(a=r^2/(2d)\), \(C_* = 27/(4\pi^2)\), and let \(B_0=(2/3)\langle h_0,K_0h_0\rangle\). With \(I_0\) the modified Bessel function,
\[
 \mathcal L\ge
    \frac{C_* (r/(2d))u^2}
         {(e^{au^2}-1)^2+I_0((r/d)u^2)-1}\, B_0 .
 \tag{PG8}
\]
Indeed set \(A=\int R_0e^{-aR_0^2}|h_0|\,d\nu\). The weighted zeroth moment of \(h_0\) has modulus at most \(A(e^{au^2}-1)/u\), using its ordinary mean zero and the monotonicity of \((e^{aR_0^2}-1)/R_0\). A higher moment with power \(2j\) has modulus at most \(A u^{2j-1}\). The Bessel series for \(K_0\) now gives the denominator in (PG8) multiplied by \(2A^2/(3du^2)\). The \(j=0\) term of \(K_1\) in the bound from (PG7) is \(2C_*(r/(2d))A^2/(3d)\). These inequalities prove (PG8), including the case \(A=0\). Its amplification of \(B_0\) is of order \(1/u^2\) at small \(u\) for any fixed \(r\).


The same directed checker uses \(I_0(z)-1\le e^{z^2/4}-1\), by the coefficients of the positive Bessel series, for a bound throughout \([.90,.91]\). It gives factors greater than \(3\), \(2\), and \(1.246\) in (PG8) for support radii at most \(.20\), \(.24\), and \(.30\), respectively. In particular a challenger whose radial residual is supported by \([0,.20]\) must have \(B_0<B/3\), even if its other angular modes are not localized. Here and in the analogous statements for the other radii the all-zero residual is excluded when interpreting a ratio.
The compact radial comparison has a version with leakage. Set
\[
 V_0(R)^2=K_0(R,R)+\frac{1-2e^{-aR^2}}d,\qquad
 E_u=\sqrt{\frac23}\int_{R>u}|h_0(R)|V_0(R)\,d\nu(R),
\]
and let \(c(r,u)\) denote the explicit fraction in (PG8).
Then
\[
             \mathcal L\ge c(r,u)
                        \big(\sqrt{B_0}-E_u\big)_+^2 .
 \tag{PG9}
\]
To see this, write the radial feature as \(\overline\Phi_R\),
the angular mean of the Mehler feature at radius \(R\).
Its inner product with \(\overline\Phi_S\) is \(K_0(R,S)\),
and \(\|\overline\Phi_R-\overline\Phi_0\|=V_0(R)\).
The ordinary mean of the full \(h_0\) is zero, so it can be
paired with this centered feature before splitting the two
radial regions. The norm of the outside contribution is
at most \(E_u\) in the label normalization. On the core,
use the same positive \(K_0\) expansion as in (PG8).
The zeroth weighted moment becomes the centered moment
\(\int_0^u (e^{-aR^2}-1)h_0\,d\nu\) directly, and the higher
power moments are unchanged. This bounds the core feature
norm by \(\sqrt{\mathcal L/c(r,u)}\), since the first positive
\(K_1\) term of the phase-corrected purification pays
\(\left(\int_0^u R e^{-aR^2}|h_0|d\nu\right)^2\).
The triangle inequality for the two contributions proves
(PG9). The same radial trace bounds the tail since
\(\sqrt{2/3}|h_0|=|z|\le\sqrt{3/2}\,M\) by (CH5).

## Localized score-guided purification

Suppose now that \(f\) is an actual balanced maximizer. For a
scalar test let \(P_{\mathrm{sc}}\) average the three physical
rotations. Write \(w=T_rF\), let \(\beta\) be the stationary
mass prices, and define the scalar field
\[
 b=P_{\mathrm{sc}}\big[H\cdot(T_rH-\beta)\big].
\]
The three rotated winner equations give the pointwise identity
\[
 F\cdot w+b=\frac13\sum_{j=0}^2\max_i(T_r G^j f-G^j\beta)_i
                 \ \ge\ \max_i w_i.
 \tag{PG10}
\]
Indeed the three price vectors average to zero after centering,
and averaging the selected score gives the two displayed
terms on the left. Also \(\int b\,d\gamma=B\) by ordinary
balance. On an orbit with pure transported palette, \(H=0\)
on the entire orbit and \(F\) chooses a winner of \(w\).

Let \(0\le\eta\le1\) be invariant under the physical rotation and
satisfy \(\int\eta H\,d\gamma=0\). For any cyclic ordinary
palette purification \(g\), put \(a=g-F\). The fractional
replacement \(f+\eta(g-f)\) preserves the three Gaussian
masses since \(\int\eta a\,d\gamma=0\) by equivariance.
An ordinary maximizer also maximizes over balanced fractional
assignments by weak approximation and compactness of \(T_r\).
For an indicator mask this competitor is already ordinary.
The same mask is used for both terms of the replacement.
Cyclic orthogonality survives multiplication by \(\eta\), so
exact expansion of the agreement gives
\[
 2\int\eta(b-a\cdot w)\,d\gamma
       \ \ge\ S_r(\eta H)+S_r(\eta a).
 \tag{PG11}
\]
A mask supported on physical orbits containing all three
labels satisfies the balance assumption automatically, since
the physical orbit means of \(f\) and \(F\) are both \(p_*\)
there. General masks require the two independent balance
equations.

For any cyclic square-integrable \(v\), set \(q=T_{\sqrt r}v\).
On each orbit choose an available label maximizing \(w_i+q_i\),
and complete the other two slots with the remaining palette.
Use the same masked moments
\(\beta_i^\eta=\int\varphi_i(|x|^2/2)\eta H(x)\,d\gamma(x)\)
for the physical D875 and D900 probes from (CH1).
Completing the square in \(S_r(\eta a)\) and applying (CH1)
to the radial projection of \(\eta H\) yields
\[
 \boxed{
 C(r,\beta^\eta)
 +2\int\eta\big[\max_{i\text{ available}}(w_i+q_i)
                         -F\cdot(w+q)\big]\,d\gamma
 \ \le\ 2\int\eta b\,d\gamma+\|v\|_2^2 .
 }
 \tag{PG12}
\]
The full \(S_r(\eta H)\) can replace \(C(r,\beta^\eta)\).
With that choice, taking the supremum of the left score
term minus \(\|v\|_2^2\) gives the best individual masked
palette comparison exactly. Indeed for any fixed \(g\)
the best \(v\) is \(T_{\sqrt r}(\eta a)\), and optimization
over \(v\) and \(g\) commutes as a supremum.
Thus the linear score term, cyclic residual and local
moment cost all describe the same partition.
[Physical moment Gram (CH1)](THREE_CELL_CYCLIC_RADIAL_HEAD.md#a-shared-radial-energy-ellipsoid)

### A common price for all balanced masks

Let \(q=P_{\mathrm{sc}}H\) be the physical orbit average of
the residual. It is the physical label histogram minus \(p_*\),
so that \(\int q\,d\gamma=0\). For any
\(v_-\in(I-P)L^2\) and \(v_+\in PL^2\) write
\(Q_\pm=T_{\sqrt r}v_\pm\) and define the rotation-invariant
scalar function
\[
 \ell=
 2P_{\mathrm{sc}}[H\cdot Q_-]
 +2\big[\max_{i\text{ available}}(w_i+Q_{+,i})-F\cdot(w+Q_+)\big]
 -2b.
\]
Every actual balanced maximizer satisfies
\[
 \boxed{
 \min_{\lambda\in\operatorname{span}_{\rm ess}q}
        \int (\ell-\lambda\cdot q)_+\,d\gamma
       \le \|v_-\|_2^2+\|v_+\|_2^2.
 }
 \tag{PG13}
\]
It uses the same \(b\) as in the
[posterior transport bound](THREE_CELL_ORBIT_POSTERIOR_CALIBRATION.md#retained-calibration-regret).

To derive it, complete both squared norms in (PG11) using
the indicated \(v_-\) and \(v_+\), and choose the cyclic
palette output maximizing \(w+Q_+\). For each balanced mask
this bounds \(\int\eta\ell\) by the sum of the two squared
norms. Its supremum over masks equals the minimum on the
left in (PG13). In fact the set of attainable
\((\int\eta q,\int\eta\ell)\) is compact and convex by weak-star
compactness of \(0\le\eta\le1\) on the orbit space. The
origin is relatively interior in the mass projection.
The test masks \(\eta=1/2+a\cdot q\) for small \(a\) realize
a neighborhood there, since \(\int qq^{\mathsf T}\) is
positive definite on \(\operatorname{span}_{\rm ess}q\).
A supporting hyperplane at the maximal value over the zero
mass moment yields the two mass prices. For a fixed price,
maximizing over unrestricted masks gives exactly the
positive-part integral.

Conversely, if (PG13) holds for all test fields, fix a
balanced mask and a cyclic palette output \(g=F+a\).
Use \(v_-=T_{\sqrt r}(\eta H)\) and
\(v_+=T_{\sqrt r}(\eta a)\). The positive-part integral is
at least \(\int\eta\ell\) for every price. The maximum in
\(\ell\) is at least the score of \(g\), so the resulting
inequality is (PG11). Thus both statements retain the
same family of masked competitor constraints.

The price space has dimension at most two. If it is
nonzero, put \(s=\inf_{|\lambda|=1,\ \lambda\in
\operatorname{span}_{\rm ess}q}\int|\lambda\cdot q|>0\).
The positive-part integral is at least
\(|\lambda|s/2-\|\ell\|_1\) by \(\int q=0\), so
\(|\lambda|\le4\|\ell\|_1/s\) suffices in the minimum.
The ten physical histogram values of \(q\) make the
price constant on each of ten classes. Within a class
the optimal mask fills an upper level set of \(\ell\),
with fractional filling allowed at a tied level.

A score-only comparison of the full palette may saturate.
Take the fixed cyclic field \(F=(T+T_{-\vartheta}+T_\vartheta)/3\)
for \(0<\vartheta<\pi/6\), where \(T_\theta\) rotates the reference
sectors by \(\theta\). Each circular label field is symmetric
decreasing about its reference bisector. Circular convolution
preserves this order by layer cake over centered arcs, and
so does radial integration in \(T_r\). The reference label is
therefore a score-guided winner in the available palette.
It attains the full individual gain \(\mathcal L\) in (PG1).
This calculation concerns the cyclic field and palette.
A strict exclusion for that field must use information on
the realizing residual \(H\), such as the localized budget
in (PG11).

## Balanced winner iterates on refined rings

An additional test starts from radial bands, parallel strips,
two angular winding templates, and a radial twist. At each
iteration the same discrete Gaussian score is maximized over
ordinary assignments of the equal-mass panels. The balanced
linear response is a transportation linear program with
integer supplies and demands, so a vertex can be chosen
ordinary. The program checks the exact panel counts of every
returned assignment. The \(60\)-ring, \(360\)-angle test uses
36 angular modes in each direction and 12 common purification
phases. All five starts reach fixed points of the discretized
response.

| Discrete fixed point | Cyclic loss | Residual \(B\) | Trace test PG4 | Best average purification increase | Best individual increase with cross term |
| --- | ---: | ---: | ---: | ---: | ---: |
| Radial bands | .46375 | .31162 | .38304 | .41677 | .46375 |
| Parallel strips | .28991 | .24218 | .11034 | .21505 | .28991 |
| Angular winding two | .14095 | \(<10^{-14}\) | \(<10^{-14}\) | \(<10^{-14}\) | \(<10^{-14}\) |
| Angular winding four | .31228 | \(<10^{-14}\) | \(<10^{-14}\) | \(<10^{-14}\) | \(<10^{-14}\) |
| Radial twist | .00000618 | \(<10^{-14}\) | \(<10^{-14}\) | \(<10^{-14}\) | \(<10^{-14}\) |

For the parallel strips, the best individual increase
exceeds the measured \(B\) while the best tested average
stays below it. The comparison uses the score and actual
palette of the same assignment throughout. All statistics
are computed with the discretized kernel. The fixed points
are for this finite model, and the test supplies no claim
of stationarity or optimality for the Gaussian continuum.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cyclic_winner_iterates.py --rings 60 --angles 360 --modes 36 --iterations 36 --phases 12

[Balanced response experiment](experiment_three_cell_cyclic_winner_iterates.py)

The score-guided test selects a palette permutation on one
fundamental wedge and extends the three slots equivariantly.
It alternates exact linear support selections with smoothing.
The individual selection maximizes the score of one slot.
The joint selection maximizes the sum of the three slot scores
under the same permutation constraint. On the radial-band
and parallel-strip fixed points the optimized average increases
from \(.416768\) to \(.463750\) and from \(.215047\) to
\(.229034\), respectively. The second average still lies below
\(B=.242177\). The individual test attains the full cyclic loss
on both fixed points.

Five balanced quadratic initial assignments were also followed
for 30 winner iterations on the same grid. The iterates were
still changing. On the largest-defect iterate the cyclic loss
was \(.049416\), \(B=.042222\), the best phase-sorted individual
gain was \(.048135\), and the score-guided individual gain was
\(.049416\). Its optimized average was only \(.036385\).
On all five sampled iterates the individual search attained
the full cyclic loss to the displayed precision. These are
floating-point comparisons on the discretized model. They
probe the strength of the individual inequalities and do not
certify a uniform bound for actual maximizers.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cyclic_winner_iterates.py --rings 60 --angles 360 --modes 36 --iterations 30 --phases 12 --score-guided


The zero radial phase in (PG5) also charges the actual radial head
in the same inequality as the shifted angular modes.
[Shared head comparison (CH8)](THREE_CELL_CYCLIC_RADIAL_HEAD.md)

    .venv/bin/python -B research/plurality-stability/check_three_cell_three_way_cyclic_purifications.py
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_three_way_cyclic_purifications.py --rings 120 --angles 720 --modes 36 --phases 24

[Directed band constants](check_three_cell_three_way_cyclic_purifications.py)
· [Matched numerical test](experiment_three_cell_three_way_cyclic_purifications.py)
