# The sixth zeta moment: a polynomial ceiling and a central arithmetic test

Use the normalization \(R(T)\), exact degree-19 value \(C_{19}\), selected
scales and chamber notation of the [lower-bound proof](SIXTH_ZETA_MOMENT_LOWER_BOUND.md).
Sections 14–19 concern the balanced sum itself.

* Every finite real polynomial certificate in [Wang v2, Proposition 7.1](sources/wang-sixth-moment-2612.15262v2.pdf)
  on the stated region gives at most \(42-6\pi/715=41.97363698\ldots\).
  The loss on the middle third alone is exactly \(14/6561\).
* A test near a face of cell five gives \(\liminf R(T)>C_{19}\) with the
  matrices fixed. This is a strict, unquantified gain outside the middle
  third. It uses additional information about the physical form.
* In the middle third one can bypass the short-modulus Gram estimate.
  On an explicit open box the continuous and holomorphic spectra save a
  power. A real Maass cusp sum remains uncontrolled at the required
  scale. Section 6 gives a separate one-sided sufficient condition for
  \(\liminf R(T)\ge42\) using only the ordinary ternary divisor function.
* Sections 7–8 reduce that entire pooled sign to large-conductor Maass
  terms, then exchange the marked modulus and the twist. The result
  has both a Dirichlet moment expression (C20) and a second spectral
  expression (C22). Small Dirichlet conductors save a power. The
  remaining signed estimate is open.
* Sections 9–10 open the exchanged coefficients and average over the
  moduli with the induced characters retained. For the lift in (C38)
  every block \(n\ll c\), and every triple with a sufficiently short
  divisor as in (C34), can be removed at the scale of (C26).
* Sections 11–13 sum the lifts exactly and give a second reduction
  of (C14). Two reciprocal modulus bounds and Pascadi’s estimate
  remove short products and a range above the square root. The
  balanced short-shift sum survives in (C48).
* Sections 14–16 give the full reciprocal action on smooth slots.
  Formula (C60) replaces the marked test by a nonnegative smooth
  weight on six unrestricted integers. The centered arithmetic
  kernel has both signs after reciprocity and frequency summation.
  The pooled sign on the prescribed input remains open.
* Section 17 removes a family of near-rational pair ratios including
  the negative examples of §16. Section 18 gives a fixed nonnegative
  profile of **positive physical energy in every open lower middle-third
  box**, including (C10). This excludes complete middle-third deletion
  for the actual sums. Section 19 regroups (C14) over integer products
  with the full divisor weights. The required signed bias is open.

These are internal arguments. Neither the conjectured lower bound nor
the asymptotic follows without further arithmetic.

## 1. What contraction fixes

Write \(\Omega=\{0<x<y<z<1\}\), \(r=x+y+z\), \(k=x+y\),
\(s=r-3/2\), \(Jp=(1-z,1-y,1-x)\). Write \(h_b\) for the profile in
Wang v2 §2.1, \(\Delta(p)=(y-x)(z-x)(z-y)\), \(h_1=\Delta/2\).
For a certificate set \(b_{cj}(u)=f_{cj}(4u-2)\), \(w_c(s)=(4-16s^2)^c\),
\(c=0,1\). Its identity, in the original frequency coordinates, is
\[
 \operatorname{Sym}_6 \sum_{c,j} w_c\Big(\sum u_i-3/2\Big)
       b_{cj}(u)b_{cj}(v)=1,\qquad
       \sum u_i=\sum v_i.                                      \tag{C1}
\]
The six permuted slots are \((u,1-v)\). Its value is
\(42-\int_{E_*}W\), where \(W=9!\sum_{c,j}w_c(s)h_{b_{cj}}^2\).
It is essential that \(W\ge0\) on \(E_*\). No such sign is needed on
the rest of the chamber.

**Theorem CentralMass.** For \(D_t p=\tfrac12\mathbf1+t(p-\tfrac12\mathbf1)\)
and \(0<t\le1\),
\[
                       \int_{D_t\Omega}W=42t^9.                \tag{C2}
\]
In particular every such value is at most \(275548/6561=41.9978661789\ldots\).

**Proof.** [Wang v1, Theorem 1.2 and §5, (4)](sources/wang-sixth-moment-2612.15262v1.pdf)
already gives this law and the \(1/3\) example for finite-height
certificates. Here the identity holds only on a hyperplane and the
weight changes with scale. To handle both facts, integrate functions of
\((u,1-v)\) against
\[
  9!\,dp\,\kappa(p;u)\kappa(p;v)\,du_1du_2dv_1dv_2
\]
on \(p\in\Omega\), with \(u,v\) in the unit cube of common trace \(r\).
This functional has mass 42 and is invariant under all slot permutations.
Indeed its centered Fourier transform is \(9!\int H_a\overline{H_b}\)
for the two triples of shifts, symmetric by Wang v2 Lemma 4.1.
Differentiation at zero suffices for polynomials. Integrating the
unsymmetrized expression in (C1) gives \(\int_\Omega W\).

The profile satisfies \(h_b(D_t p)=t^3 h_{b\circ D_t}(p)\).
The two free coordinates supply \(t^2\) and the kernel supplies \(t\).
Its positive support has all coordinates between the extreme entries
of the shape, so the change of variables loses nothing. With the
Jacobian \(t^3\) in \(p\), the left side of (C2) is therefore \(t^9\)
times the functional applied to (C1) **with all six slots contracted**.
This contracts the trace deviation as well, producing \(w_c(ts)\).
The contraction commutes with both reflection and permutation and
preserves the hyperplane. This proves (C2).

In \(D_{1/3}\Omega\) all coordinates lie in \((1/3,2/3)\).
For \(r<3/2\) this gives \(r>1,\ k>2/3>121/192,\ z-x<1/2\),
\(3x+r>3/2,\ 3z+r<9/2\). These are the surviving fifth-cell
conditions in [§2 of the lower-bound proof](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#2-which-boundary-is-active).
Reflect for \(r>3/2\). The middle plane is null. Thus the loss is at
least \(42/3^9=14/6561\). \(\square\)

## 2. A stronger bound from a sphere in six variables

**Theorem SphericalCeiling.** On Wang v2's \(E_*\) the loss is at
least \(6\pi/715\), uniformly in the degrees and number of rows.
Even if every shape with \(z>x+y\) and its reflection were deleted
from the loss, it would still be at least
\((6\pi/715)(12/17)^{9/2}\).

**Proof.** Center the two triples as \(a=u-\tfrac12\mathbf1\),
\(b=v-\tfrac12\mathbf1\) and put
\[
 \sum a_i=\sum b_i=s,\qquad U=|a|^2+|b|^2 .
\]
Lebesgue measure \(ds\,da_1da_2db_1db_2\) is invariant under permutations
of \((a,-b)\), since it is a constant multiple of Euclidean measure on
the trace plane. On \(U\le R^2=1/8\) every ordered projection of either
triple belongs to \(E_*\) up to null sets. To see this, project the
coefficient vector of each linear form off the all-ones vector in six
slots and apply Cauchy–Schwarz. For the lower half this gives
\[
 |s|\le\sqrt{3/2}R,\quad z-x\le\sqrt2 R,\quad
 x\ge1/2-\sqrt{5/6}R,\quad k\ge1-\sqrt{4/3}R,\quad
 |3p_i+r-3|\le\sqrt{12}R .
\]
Here \(k<1\) by ordering and \(k>1219/2091\), so only cells four
and five occur. In cell four \(f(\sigma)=(25-39\sigma)/86<0.162\)
in Wang A.7, whereas \(x>0.177\). Thus \(x>kf(\sigma)\).
Reflection gives the upper half.

Extend each \(h_{b_{cj}}\) by alternation to the cube. For
\(V=(\partial_2-\partial_1)(\partial_3-\partial_1)(\partial_3-\partial_2)\),
\[
 Vh_g=6\operatorname{Sym}_3g,\qquad
 h_{V\psi}(p)=\sum_{\pi\in S_3}\operatorname{sgn}(\pi)\psi(\pi p).    \tag{C3}
\]
For an exponential these follow from Wang v2 §2.3. Acting on the
alternant with \(V\) cancels the denominator and the permutation signs.
Acting on the input instead cancels just the denominator. Differentiate
in the parameters for polynomials or use Fourier inversion for compact
smooth inputs. In particular \(Vh_1=6\).

Take any smooth \(\eta\) compactly supported in \((0,R^2)\) and put
\(\rho(t)=\int_t^\infty (v-t)^5\eta(v)\,dv/5!\). Multiply (C1) by
\(\rho(U)\) and integrate on the trace plane. Symmetry allows us to
drop the average after symmetrizing each triple individually. Replace
both factors by (C3) divided by 6 and integrate by parts in \(V_a,V_b\).
All derivatives are tangent to fixed \(s\), so the weight is unchanged.
There are no boundary terms. We have
\[
 V_aV_b\rho(U)=64\Delta(a)\Delta(b)\eta(U).
\]
Indeed each third-order operator gives \(8\Delta\) times the third
radial derivative. The remaining polynomial factors are alternating
of degree less than three, hence zero. Compare with the same calculation
for the single row \(g=1,c=0\). Order each triple, cancelling the
two factorials. Writing \(g_{cj}=h_{b_{cj}}/h_1\) on ordered shapes,
we obtain equality of the integrals of
\[
        \sum_{c,j} w_c(s)g_{cj}(p)g_{cj}(p')\quad\text{and}\quad 1
\]
against \(\eta(U)h_1(p)^2h_1(p')^2 ds\,dp_1dp_2dp'_1dp'_2\), with
\(p,p'\) of the stated common trace. Polynomial alternants are
divisible by \(\Delta\), so the quotients extend continuously to ties.

To disintegrate, write
\[
 p=\Big(\tfrac12+\tfrac s3\Big)\mathbf1+
 \sqrt w\left(\frac{(-1,0,1)}{\sqrt2}\cos\theta+
              \frac{(1,-2,1)}{\sqrt6}\sin\theta\right),\quad
 |\theta|<\pi/6 .
\]
Then \(\Delta=w^{3/2}\cos(3\theta)/\sqrt2\) and
\(dp=ds\,dw\,d\theta/(2\sqrt3)\). Thus
\[
 h_1^2 dp=\alpha w^3 ds\,dw\,d\nu,\qquad
 \alpha=\pi/(96\sqrt3),\quad d\nu=(6/\pi)\cos^2(3\theta)d\theta .
\]
The angular measure is a probability. Since \(U=2s^2/3+w+w'\),
the arbitrariness of \(\eta\) gives the equality on each shell
\(U=t\) for \(0<t<R^2\), with \(w'=B-w,\ B=t-2s^2/3>0\).
The resulting integrals are continuous in \(t\) by rescaling the
bounded variables, so this holds also at \(t=R^2\).

The constant side at \(t=R^2\) equals
\[
  \alpha^2\int_{B>0}\int_0^B w^3(B-w)^3\,dw\,ds
  =\frac{\alpha^2}{140}R^{15}\sqrt{3/2}\int_{-1}^1(1-v^2)^7\,dv .
\]
On the other side use \((ww')^{3/2}\le(R^2/2)^3\) on one half of
the radial weight, then \(2|AB|\le A^2+B^2\) on the factors
\(w^{3/2}g_{cj}(p)\) and \((w')^{3/2}g_{cj}(p')\).
The two squared integrals agree by reflection in \(w=B/2\).
The weights \(w_c(s)\) are nonnegative here. Integrating the unused
angle, the result is at most
\(\alpha(R^2/2)^3\int_{E_*}W/9!\). Using
\(\int_{-1}^1(1-v^2)^7dv=4096/6435\) yields
\[
 \int_{E_*}W\ \ge 9!\,\alpha\,\frac8{140}R^9\sqrt{3/2}\,\frac{4096}{6435}
 =\frac{6\pi}{715}.                                            \tag{C4}
\]
For the last assertion take \(R^2=3/34\). The centered linear part of
\(z-x-y\) has projected norm \(\sqrt{17/6}\), so \(z-x-y\le0\)
and the same holds after \(J\). The new pair-sum floor
\(1-\sqrt{2/17}\) exceeds \(121/192\). This whole argument now uses
only the balanced part of cell five and its reflection. The factor
in (C4) changes by \((12/17)^{9/2}\). \(\square\)

As a check, take the null direction \(h_1 H_{110}+H_{100}^2\) of
the earlier certificate, with its symmetric bilinear polarization.
Dividing by \(h_1(p)h_1(p')\) gives
\(32s^2/9-(w+w')/3\) from the formulas in §1 of the earlier note.
Under the shell weight \(w^3(w')^3\,ds\,dw\) the means of \(s^2\)
and \(w\) are \(3R^2/34\) and \(8R^2/17\), respectively, by the
same beta integral. The combination integrates to zero as required.

The contraction and sphere bounds overlap. Adding them would count
some of the same mass twice.

## 3. A strict improvement at the lower face

Work on any of Wang v2's selected scales and windows, with his \(G_3\)
and real defect \(K_T(f,g)=D_T(f(u)g(v))\) in the slots of (C1). Set
\[
 M_T=9!\|\zeta^3\|_T^2,\qquad
 B_T(f,g)=K_T(f,g)+9!\int_{E_*} h_f h_g .
\]
Equations (3)–(7) of Wang give \(M_T-42=K_T(G_3,G_3)+o(1)\),
asymptotic nonnegativity of \(B_T\) on each fixed diagonal, and
vanishing of \(D_T\) on tests supported off the closed set
\[
 \mathcal S=\{\,\textstyle\sum t_i=3,\ |t_i-t_j|\le1/2,\ 1\le t_i+t_j+t_k\le2\ \text{for distinct indices}\,\}.     \tag{C5}
\]
Here \(t=(u,1-v)\). Any compact smooth multiplier equal to one near
the relevant part of \(\mathcal S\) may therefore be inserted.

On a subsequence realizing the local lower limit \(m=\liminf M_T\)
we may suppose \(m\le42\) when seeking a fixed bound below 42.
Write \(\|F\|_{\mathcal A}=\int|\widehat F|\) in Wang §5's inversion
convention. On this subsequence
\[
                 \limsup |D_T(F)|\le84\|F\|_{\mathcal A}.        \tag{C6}
\]
Indeed for each fixed six shifts, Hölder bounds the physical integral
by the geometric mean of six shifted sixth moments. Each equals
\(M_T+o(1)\) after normalization by translation of the window and the
padded estimate. The model is bounded by 42. The polynomial majorant
in Wang §5.1 times the Schwartz transform justifies the integrated
limsup. Only this last majorant may depend on the scale parameters.

**Theorem FaceGain.** With the exact matrices of the lower-bound proof,
\(\liminf_{T\to\infty}R(T)\ge C_{19}+\gamma\) for some fixed
\(\gamma>0\).

**Proof.** At \(p_0=(0.10,0.54,0.56)\) we have \(r=1.20,\ k=0.64\)
and \(3x+r=1.5\), with all other fifth-cell inequalities strict.
Fix a nonzero nonnegative smooth \(\psi_0\) compact in \((-1,1)^3\).
For small fixed \(\epsilon>0\) set
\[
 \psi(p)=\psi_0((p-p_0-2\epsilon e_1)/\epsilon),\quad
 f=V\psi,\qquad g(v)=G_3(v)(v_1-0.4)^8 .
\]
Then \(\psi\) is compact in the fifth cell and \(h_f=\psi\).
If both triples are in the box, \(u_1,1-v_1\) differ by more than
\(1/2\), so \(K_T(f,f)=o(1)\). Hence
\(B_T(f,f)\to9!\epsilon^3\int\psi_0^2\).

For just \(u\) in the box, (C5) implies \(v_i\ge1/2-u_1\ge0.4-3\epsilon\)
and \(\sum v_i\le1.2+5\epsilon\), whence \(v_i\le0.4+11\epsilon\).
In \(K_T(f,g)\) multiply \(g\) by a product of smooth cutoffs
\(\chi((v_i-0.4)/\epsilon)\), with \(\chi=1\) on \([-12,12]\) and
compact support. This costs \(o(1)\) for fixed \(\epsilon\).
The resulting three-variable factor has Fourier \(L^1\) norm
\(O(\epsilon^8)\) by scaling, since \(G_3=1\) there. The first
factor has norm \(O(\epsilon^{-3})\). Thus (C6) bounds the mixed
defect in limsup by \(O(\epsilon^5)\), uniformly in the chosen
window and scale. On the other hand
\[
 \int_{E_*}h_f h_g=\epsilon^3\big(h_g(p_0)\int\psi_0+o_{\epsilon\to0}(1)\big).
\]
Here \(h_g(p_0)>0\) because the nonnegative kernel has positive
integral \(h_1(p_0)\) and the zero line of the polynomial has area
zero. Choose \(\epsilon\) once so that \(\liminf B_T(f,g)\ge b>0\)
on every such subsequence. With \(d=9!\epsilon^3\int\psi_0^2\),
positivity on \(g-(b/d)f\) gives \(\liminf B_T(g,g)\ge b^2/d\).

The polynomial \((v_1-0.4)^8=(X_1/4+0.1)^8\) has coefficient vector
\(a\) in the combined unweighted basis of §1 of the lower-bound proof.
With \(A=A_{00}\oplus A_{01}\), split off \(\lambda aa^\top\),
\(\lambda=1/(2a^\top A^{-1}a)\). The remainder is positive definite
by conjugation with \(A^{-1/2}\). In the proof of Wang Proposition 7.1
use the improved diagonal for this row and the original inequalities
for every other row. Neither the identity nor the cost changes.
This proves the assertion locally with
\(\gamma=\min(\lambda b^2/d,(42-C_{19})/2)\), also if \(m>42\).
Wang §3's disjoint windows give the same global gain. \(\square\)

This does not prove a mixed limit on the box. In particular it does
not settle the different constant-row question (10) in the earlier
note. For a triple in the middle third every partner in the support
of its Schur kernel also has entries in that third. The resulting six
slots automatically satisfy (C5). The above support argument alone
cannot separate the two terms there.

## 4. A marked pairing without a short-modulus hypothesis

Use \(L=\log T,\ \lambda_n=\log n/L\), and take **any** real
\(\psi\in C_c^\infty((0,1)^3)\) supported where \(1<r<3/2,\ k=x+y<1\).
Ordering is unnecessary. Put
\[
 \Psi(r,k,u)=\psi(u,k-u,r-k),\quad m=-\partial_u\Psi,\quad
 B(q;r)=\sum_{de=q}\frac{\varphi(d)}d m(r,\lambda_q,\lambda_d),\qquad
 W_\psi=\sum_n n^{-1/2-it} L^2\sum_q \frac{c_q(n)}q B(q;\lambda_n).
                                                                    \tag{C7}
\]
Here \(c_q\) is the Ramanujan sum. Write \(\Sigma_\psi(u)\) for
[the signed sum (6)–(7)](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#what-remains)
using **this** \(B\), with \(\rho=1\) near the trace support as there.
To distinguish a shift triple from a mark, use \(\mathbf u\) for the
shifts below. In particular
\[
 \Sigma_\psi(\mathbf u)=\sum_q\frac1q\sum_{a\ge1,(a,q)=1}
 E_{\mathbf u}(-a,q;\rho(\lambda_v)B(q;\lambda_v)\Phi(2\pi av/(qT))),
\]
where \(\lambda_v=\log v/L\), \(E\) subtracts the full polar part
and the divisor coefficients at zero shifts are \(d_3\).
Write \(I_\Phi=\int\Phi\).

**Proposition LongMarkedPairing.** In the selected-scale norm,
\(\|W_\psi-P_{V\psi}\|_T=o(1)\). For fixed distinct imaginary shifts
or for \(\mathbf u=0\),
\[
 \left\langle\prod_{i=1}^3\zeta(1/2+it+\mathbf u_i/L),W_\psi\right\rangle_T
 =\int_\Omega h_{\exp(-\mathbf u\cdot a)}h_{V\psi}
    +\frac{2\pi\Sigma_\psi(\mathbf u)}{a_3 TL^7 I_\Phi}+o(1).       \tag{C8}
\]
This is an identity with remainder, including when \(k>r/2\).
It makes no Gram limit assertion for long moduli.

**Proof.** The short-modulus restriction in
[O'Neill, Kirkby, Astra and Fable (OKAF), Lemma 29](sources/oneill-kirkby-sixth-moment.pdf)
separates distinct fractions. It also enters their Proposition 32
through the comparison of two divisor marks. We replace this comparison
by an absolutely summable convolution.

Invert \(F(r,u,v)=m(r,u+v,u)\) in \(u,v\) on \(\Re A=\Re B'=1\)
with exponent \(-Au-B'v\) and transform \(\widehat F_r(A,B')\),
including the inversion constants. Put \(\alpha=A/L,\ \beta=B'/L\).
For a Dirichlet variable \(w\), first with \(\Re w>1\), one has
\[
 \sum_n n^{-w}\sum_q\frac{c_q(n)}q
       \sum_{de=q}\frac{\varphi(d)}d d^{-\alpha}e^{-\beta}
 =\frac{\zeta(w)\zeta(w+\alpha)\zeta(w+\beta)}
        {\zeta(1+\alpha)\zeta(1+\beta)}
    \prod_p\left[1+\frac{(UV-U)(Z/p-p^{-2})}{(1-U/p)(1-V/p)}\right],
                                                                    \tag{C9}
\]
where \(U=p^{-\alpha},V=p^{-\beta},Z=p^{-w}\) locally and \(e\)
is an integer divisor. Indeed after removing \(\zeta(w)\), the
Ramanujan transform for \(q=p^j,\ j>0\), is \(Z^j-Z^{j-1}/p\)
by \(c_q(n)=\sum_{b\mid(q,n)}b\mu(q/b)\). The divisor series is
\((1-Ut/p)/((1-Ut)(1-Vt))\). Substitution gives (C9). Absolute
convergence follows also from \(|c_q(n)|\le(q,n)\) and the
\(q^{-1-1/L}\tau(q)\) majorant before the gcd factor, by summing
over common divisors.

If the final product is \(\sum_j \xi_j j^{-w}\), then
\[
 \sum_j |\xi_j-1_{j=1}|j^{-1/2}\ll (|A|+|B'|)/L .
\]
In this norm the local difference from 1 is
\(O(p^{-3/2}\min(1,(|A|+|B'|)\log p/L))\), since the denominator
has modulus at least \(1/4\). Telescope the product using the
uniformly bounded product of the local norms.

Apply the coefficient identity before substituting \(r=\lambda_n\).
The \(j\)-term after inversion is \(\xi_j j^{-1/2-it}\) times a cubic
with symbol
\[
 \widehat F_{a_1+a_2+a_3+\lambda_j}(A,B')
          e^{-Aa_1-B'a_2}
\]
under the integral with multiplier \(L^2/(\zeta(1+\alpha)\zeta(1+\beta))\).
A common smooth cutoff on the nonnegative log coordinates of sum at
most \(3/2\) is harmless. Only \(0\le\lambda_j\le3/2\) enters.
Every fixed spatial derivative is rapidly decreasing in the two
imaginary parameters, uniformly in \(j,T\), by integration by parts.
Wang A.1 bounds the multiplier polynomially and the cubic norm by
fixed smooth seminorms on that compact set. The latter follows by
integrating the Fourier transform against the polynomial majorant
of §5.3. Hence replacing \(\xi_j\) by \(1_{j=1}\) costs \(O(1/L)\)
in norm. The multiplier tends to \(AB'\), so smooth convergence
gives the symbol \(\partial_u\partial_v F(r,u,v)\) at fixed trace,
namely \(V\psi\). This proves the norm assertion without evaluating
any pair of long Ramanujan polynomials.

For the pairing, cut the source to \(b_{\mathbf u}(n)\rho(\lambda_n)\)
by trace separation as in the earlier proof of (8). The coefficients
in (C7) are \(O_\epsilon(T^\epsilon)\) by the gcd bound and the divisor
bound. With \(X\asymp n,\ H=X/T,\ Q\asymp q\), compact support gives
\(Q/H\gg T^\delta,\ Q,H\ll T^{1-\delta}\) for some fixed \(\delta>0\).
The first Poisson step of OKAF Lemma 36, equation (26), costs
\(\ll T^\epsilon X T^{-1}(1+Q/H)\) per dyadic pair since there are
\(O(1+Q/H)\) effective numerators per modulus up to a \(T^\epsilon\)
factor. This saves a power. It is the **second** use of spacing in
Lemma 29 that would require \(Q^2<X\).

For the polar term, (C7) equals the earlier mark with
\(\lambda_{\ell d}\) in place of \(\lambda_d\), by
\(\sum_{\ell\mid D}\mu(\ell)/\ell=\varphi(D)/D\).
The difference is \(O(L^{-1}\sum_{\ell de=q}\ell^{-1/2})\)
by the mean value theorem. In the normalized polar sum this costs
\(O(1/L)\) by the harmonic square bound in §3 of the lower-bound proof.
The numerator sum has the same power-saving error since \(Q/H\gg T^\delta\).
In OKAF (23) the free-entry length now integrates the mark over
\([x,k-x]\) for \(0<x<k/2\), giving
\(\Psi(r,k,x)-\Psi(r,k,k-x)\). OKAF (30) is an alternant identity
by expansion, valid for arbitrary order of the three coordinates.
Folding the difference first in \(x,k-x\) and then over the six orders
gives exactly the first term of (C8) by (C3). At zero shifts the
common-contour argument in the proof of OneMarkedDirection applies
unchanged since \(q\le T,\ |B(q;r)|\ll\tau(q)\) and \(Q/H\gg T^\delta\).
It continues only the polar limit. The remaining term is precisely
the stated signed error by OKAF Lemma 34. \(\square\)

## 5. What remains on an open central box

Consider
\[
 P=(.334,.335)\times(.336,.337)\times(.664,.665)
           \ \subset D_{1/3}\Omega,\qquad 0\le\psi\in C_c^\infty(P),
                 \quad\psi\ne0.                                \tag{C10}
\]
Here \(k-z>.005\), so \(q^2>X\) by a power. Also
\(.169<\delta=1/2+x-z<.171\). Thus **both** the upper modulus
condition and the spread condition in OKAF Theorem 39 fail.

**Proposition CentralSpectrum.** In (C8) at zero shifts on (C10)
one can replace \(\Sigma_\psi(0)\) by just the Maass cuspidal terms
specified below, with power-saving error in the sum itself. This
includes the exceptional Maass spectrum in the retained terms.
The remaining estimate is open.

**Proof.** Use smooth dyadic partitions in \(X,Q,D\) for the argument
of the divisor weight, the modulus and \(d\) respectively. Put
\[
 r=\log_T X,\quad k=\log_T Q,\quad x=\log_T D,\quad z=r-k,\quad
 H=X/T,\quad A=Q/H,\quad N=Q^3/X,\quad K=Q\sqrt{A/N}=\sqrt T.
\]
The box bounds apply up to \(O(1/L)\). Here \(a\asymp A\) is the
numerator. Use OKAF Lemmas 40–42 and (33)–(35) with their Möbius
label \(\ell=1\), keeping \(\varphi(d)/d\) outside the \(q\)-sum
at fixed \(a,d\). In detail, use the minus sign of the original
arc, all eight dual signs and the weights of (C7)–(C8) in (33).
Group the dual indices as in (34), \(gj=f,\ h_1h_2h_3=f^2n\)
(here \(h_i\) are integer indices). On a smooth dyadic piece \(n\asymp B\),
put
\[
 G=(d,f),\quad m=d/G,\quad M=am,\quad
 K_B=\frac{Q\sqrt A}{f\sqrt B},\qquad B\ll NT^\nu/f^2.
\]
The tail beyond this last cutoff saves arbitrarily many powers by
(33), for any fixed sufficiently small \(\nu>0\). The level is
\(M\asymp AD/G\), with \(m\mid q/f,\ (a,m)=1\).
Use the cusp \(1/m\) with the scaling of Lemma 42. The Bessel
argument is \(\asymp1/K_B\), with \(K_B\gg T^{(1-\nu)/2}\).
In particular \(f\ll\sqrt N T^{\nu/2}\ll Q\) since \(N/Q^2=T^{-z}\).
These steps require neither \(N<Q\) nor \(AD<K\). The two cusps are
inequivalent since \(a\gg T^{.33}\).

Define \(\mathcal M_\psi\) by retaining in (35) only the Maass
cuspidal classes whose primitive conductor \(M_0\mid M\) satisfies
\[
                         M_0\ge T^{-1/200} K_B .                \tag{C11}
\]
Use the original signed transforms, coefficients, block weights and
all old translates of each retained class, without applying absolute
values. In this definition truncate by whole smooth dyadic blocks,
using fixed partitions of unity and including all blocks meeting
\(f^2n\le NT^\nu\). The estimates below give
\(\Sigma_\psi(0)-\mathcal M_\psi=O_\psi(T^{1-c})\) for some \(c>0\).
The constants may depend on the fixed window.

To verify the savings, extract \(1/N\) from \(X/q^3\) in (34).
The comparison size for the remaining sum is \(TN=AQ^2\).
We suppress \(T^{O(\epsilon+\nu)}\) factors, with both constants
chosen sufficiently small after the strict margins below. The smooth
weights have uniformly bounded scaled derivatives before transformation.
Equation (33) and the separation in \(n/B\) in §5.5.3 give the
bounds (36) with rapidly decreasing dependence on the separating
Mellin variable. The multiplier \(\varphi(d)/d\) has modulus at most
one and needs no differentiation.

* **Continuous spectrum.** Write \(b^\flat=\prod_{p^e\Vert b}p^{\lceil e/2\rceil}\).
  OKAF Lemma 46 and (36) bound a block for fixed \(a,d,g,j\) by
  \(Q\sqrt A\,B/(a^\flat m^\flat)\), up to the suppressed factors.
  Indeed the sum of \((n,M^\flat)^{1/2}\) over \(n\asymp B\) is
  \(O(B\tau(M))\), and the coefficients in (34) are bounded by
  \(\tau(j)d_3(n)\). Now \(1/m^\flat\le f/d^\flat\) and
  \(\sum_{b\le Y}1/b^\flat\ll\log^2(2Y)\) by writing \(b=u^2v\)
  with \(v\) squarefree. Sum over \(a,d,B,g,j,f\) using
  \(\sum_{f\ll Q}\tau(f)/f\ll\log^2(2Q)\). Relative to \(AQ^2\)
  the bound is \(N/(Q\sqrt A)=T^{(2k-z-1)/2}\ll T^{-.16}\).
  This verifies the sign of (39) directly.
* **Holomorphic spectrum.** The transform in weight \(l\ge2\) is
  bounded by \(Q\sqrt A\, K_B^{-1} l^{-C}\) for any fixed \(C\),
  up to the suppressed factors. In [Pascadi v3, (3.18), (3.24)–(3.25)](sources/pascadi-large-sieve-2404.04239v3.pdf)
  the Petersson normalization of OKAF leaves the integral of
  \(J_{l-1}(\xi)\) against the test times \(d\xi/\xi\), up to a
  bounded factor. The Bessel power series gives this extra
  \(K_B^{-1}\) on the support. Apply OKAF (37) and Proposition
  45(i) as below with all conductors at level \(M\), using
  Cauchy–Schwarz between the second and fourth moments. This gives
  \(Q\sqrt{AB}\,K_B^{-1}\) per \(a,d,g,j,B\). After summing over
  \(O(AD)\) pairs and using \(\sqrt B\ll\sqrt N T^{\nu/2}/f\),
  the relative bound is \(T^{-1/2}D\sqrt{AN}/Q=T^{x-z}\)
  up to the suppressed factors.
* **Small primitive conductors.** For clarity, (37) bounds one
  class by \(\sqrt B\) times the transform majorant, times
  \[
     |\kappa_{\pi,M}|^2\int \varpi(v)
                   |L(1/2+\epsilon+iv,\pi)|^3\,dv ,
  \]
  with a rapidly decreasing majorant. This uses precisely the
  \(b_{g,j}\) in (34), unchanged at zero shifts. Lemmas 43–44
  and the contour shift leading to (37) concern the \(n\)-sum at
  fixed level and do not use \(N<Q\). Here \(\kappa\) denotes the
  normalized first Fourier coefficient of the primitive vector
  rescaled to level \(M\). Since the Petersson measure is unscaled,
  \[
     |\kappa_{\pi,M}|^2=
       |\kappa_{\pi,M_0}|^2/[\Gamma_0(M_0):\Gamma_0(M)]
       \le(M_0/M)|\kappa_{\pi,M_0}|^2 .
  \]
  This follows by integrating the same vector over coset domains
  and the index formula \(b\prod_{p\mid b}(1+1/p)\).
  Fix \(G\mid f\). Each level \(M\asymp AD/G\) arises from at
  most \(\tau(M)\) pairs since \(a\mid M\) determines \(d\).
  Summing \(M_0/M\) over multiples in this dyadic range costs
  \(O(1)\). On \(M_0\asymp R_0\), use (36) and OKAF Proposition
  45(i),(iii) at the primitive levels. For real parameters, sum
  the second and fourth moments with the rapidly decreasing
  spectral weight. For exceptional parameters use (iii) with
  \(K=K_B\) and \(\theta=7/64\). Take \(0<\epsilon<1/8\) so
  the line of (37) is allowed. Together these give
  \(Q\sqrt{AB}\,R_0(1+(K_B/R_0)^{2\theta})\).
  Dividing by \(AQ^2\) gives
  \[
       \frac1f\left(\frac{R_0}{K_B}
                +\left(\frac{R_0}{K_B}\right)^{1-2\theta}\right).
  \]
  The discarded range saves a power by (C11). Summing over
  \(g,j,G\) and \(f\) costs at most \(\sum_{f\ll Q}\tau(f)^2/f\),
  a logarithmic power. All dyadic partitions also cost only powers
  of \(L\). This finishes the proof. \(\square\)

In particular \(M_0\ge T^{.494}\) for sufficiently small \(\nu\)
and large \(T\). Also \(M_0\le M\ll AD/G\) implies
\(f^2 B\gg N G^2 T^{-2\delta-.01}\), so even the short dual
blocks have disappeared. For the remaining levels the full
majorant in OKAF §5.5.7 still loses \(T^\delta\) from
\(D\sqrt{AN}/Q=AD/K\). The power savings above apply to discarded
terms only.

For one fixed \(\psi\) as in (C10), put \(J_\psi=\int h_1\psi>0\).
An open **sufficient** estimate for a positive constant-row pairing
is, for a fixed \(0\le c_0<1\) on every selected scale and window,
\[
 \liminf\frac{2\pi\Re\mathcal M_\psi}{a_3TL^7 I_\Phi}
                         \ \ge -c_0 J_\psi .                   \tag{C12}
\]
In fact (C8) gives the pairing immediately. This would give a gain
over \(C_{19}\) by the constant-row split of OneMarkedDirection.
For \(f=V\psi\), (C6) bounds \(\limsup B_T(f,f)\) by
\(84\|f\|_{\mathcal A}^2+9!\int\psi^2\) on the subsequences used
in §3. Use this positive upper bound in place of \(d\) in that
argument, and \(9!(1-c_0)J_\psi\) in place of \(b\).
No short-modulus norm asymptotic is needed.

## 6. A zero-shift criterion for the full lower constant

It is possible to ask for a single pooled sign per cutoff instead
of a complete shifted row on every patch. The test must also handle
ties of the three coordinates. Discarding thin strips around ties
inside a physical defect would require a justification.

**Proposition FullLowerCriterion.** Fix a symmetric smooth cutoff
\(0\le\omega\le1\) compact in the open cube and equal to one near
\([1/12,11/12]^3\). For \(0<\epsilon<1/20\) choose a smooth
\(\theta_\epsilon\) supported in \((1+\epsilon,3/2-\epsilon)\),
equal to \(\pi/2\) on \([1+2\epsilon,3/2-2\epsilon]\), and set
\(\chi_\epsilon=\sin^2\theta_\epsilon\). Choose smooth equivariant
weights \(w_i\) summing to one, supported where the \(i\)-th
coordinate is within \(\epsilon/4\) of the largest. For example
normalize \(\prod_j b((p_j-p_i)/\epsilon)\) over \(i\), with a
nonnegative smooth \(b\) equal to one on the negative half-line and
zero on \([1/5,\infty)\). In (C7) use
\[
     \psi_\epsilon(p)=\tfrac12\chi_\epsilon(r)\omega(p)
                                  h_1(p)w_3(p)                  \tag{C13}
\]
with \(h_1=\Delta/2\) on the entire cube. If on each selected scale
and window
\[
 \liminf_{\epsilon\downarrow0}\ \liminf_{n\to\infty}
    \frac{2\pi\Re\Sigma_{\psi_\epsilon}(0)}
                     {a_3 T L^7 I_\Phi}\ \ge0,                 \tag{C14}
\]
then \(\liminf R(T)\ge42\). The same conclusion holds if (C14)
is available along a sequence of positive cutoffs tending to zero.

**Proof.** On the support, \(k\le2r/3+\epsilon/4<1\), so (C8)
applies with a fixed margin before taking the height limit.
Alternating (C13) over the six orders gives
\(\chi_\epsilon\omega h_1\), since each choice of last coordinate
occurs twice. Thus
\(\operatorname{Sym}_3 V\psi_\epsilon=V(\chi_\epsilon\omega h_1)/6\).
On (C5) every slot is in \([1/12,11/12]\) by the mean \(1/2\)
and the five distances to that slot. Hence on a neighborhood of
this set the symmetrized symbol equals \(\chi_\epsilon(r)\) by
(C3) and tangency of \(V\). It follows from Wang (3), (C5), (C8)
and the norm approximation that
\[
 K_T(G_3,\chi_\epsilon(r)G_3)=K_T(G_3,V\psi_\epsilon)+o(1)
      =9!\frac{2\pi\Re\Sigma_{\psi_\epsilon}(0)}
                     {a_3 TL^7 I_\Phi}+o(1).
\]
Reflection gives the identical contribution with \(\chi_\epsilon(3-r)\).

The remaining trace weight is \(q(r)^2\) with
\(q(r)=\cos\theta_\epsilon(r)\cos\theta_\epsilon(3-r)\) since
the two supports are disjoint. By the trace relation Wang (2),
we have \(K_T(G_3,q^2G_3)=K_T(qG_3,qG_3)+o(1)\) since the difference of the
two trace multipliers is divisible smoothly by the trace relation.
Its lower limit is at least \(-9!\int_{E_*}q^2 h_1^2\) by positivity.
The integral is \(O(\epsilon)\) since only strips at traces \(1,3/2,2\) contribute.
Adding the three weights, then taking the two limits in order,
gives \(\liminf M_T\ge42\). The disjoint-window argument finishes
the proof. \(\square\)

Condition (C14) is open. It preserves cancellation across the whole
weight, uses \(d_3\) at zero spectral shifts with the full coalesced
pole, and requires no uniformity in a shrinking cutoff at finite
height. The estimates of §5 alone cover only a subregion.
Even a proof of (C14) would leave the upper bound in the
Conrey–Ghosh asymptotic to establish.

## 7. The signed Maass reduction for the entire pool

The absolute estimates of §5 alone do not suffice. Near the triple
tie the continuous bound can lose almost \(T^{1/4}\), and even the
holomorphic bound can lose a power when \(x>z\). Two uses of the
cusp information remove these losses. In the continuous spectrum
the two first-coefficient bounds are correlated by reflection of
the old translates. In weight two we keep the signs through a
second trace formula and sum a complete variable before estimating
the ternary divisor transform.

**Proposition PooledSpectrum.** For each fixed cutoff in (C13) define
\(\mathcal M_{\psi_\epsilon}\) by §5, including (C11), over **all**
its blocks. For some \(c_\epsilon>0\),
\[
 \Sigma_{\psi_\epsilon}(0)=\mathcal M_{\psi_\epsilon}
                          +O_\epsilon(T^{1-c_\epsilon}).        \tag{C15}
\]
The window is fixed. This is a power saving for the difference only.

Use \(x=\log_T D,\ y=k-x,\ z=r-k\), without ordering. Up to
\(O(1/L)\), \(z\ge\max(x,y)-\epsilon/4\) and \(r<3/2-\epsilon\).
Thus \(k\le2r/3+\epsilon/4<1-5\epsilon/12\) and
\(AD\ll T^{1+\epsilon/4}\). All three coordinates stay in a compact
subset of \((0,1)\). We use the notation and initial transformations
of §5. In particular \(A\) grows by a power and \(f/Q\ll
T^{(\nu-z)/2}\). Blocks with no positive dual index are empty after
truncation. The argument for small primitive conductors in §5
uses only the upper bound on \(B\), the level multiplicity and (C11),
so applies unchanged. Below, \(\ll_*\) allows \(T^{O(\nu+\eta)}\)
for auxiliary \(\nu,\eta>0\) chosen sufficiently small after fixing
\(\epsilon\). All uses of \(\epsilon\) as a small analytic loss in
§5 now use \(\eta\).

### The continuous spectrum

Use [Young, Proposition 4.1, Theorem 8.1 and Proposition 9.1](sources/young-eisenstein-1710.03624v2.pdf)
at weight zero and trivial nebentypus. Write \(M=h^2 U\) with
\(\chi\) primitive of conductor \(h\) and let \(g_0\mid U\),
\(C=(g_0,U/g_0)\). Here \(g_0\) is independent of \(gj=f\).
The basis vector in Young (7.2) is
\(D_{\chi,hg_0}/\sqrt{\varphi(hC)}\) in the cusp basis with the
common \(dt/(4\pi)\) outside. Indeed the pair of primitive characters
is \(\chi_1=\chi_2=\chi\) in his notation, with the conjugation
already in (4.2). The squared length is the number of units
modulo \((hg_0,M/(hg_0))=hC\) by the proof of Theorem 8.1.
This is a change of basis at almost every real \(t\).

At infinity its normalized coefficient at \(n>0\) is a linear
combination of
\[
  \frac{\sqrt b}{\sqrt{uv}}\,1_{b\mid n}\lambda_\chi(n/b,t),
 \quad u\mid g_0,\quad v\mid U/g_0,\quad b=vg_0/u,\qquad
 \lambda_\chi(l,t)=\sum_{ij=l}\chi(i)\bar\chi(j)(j/i)^{it}.
                                                               \tag{C16}
\]
Each multiplier is \(O_\eta(M^{-1/2+\eta}(2+|t|)^\eta)\).
Negative indices add only the parity factor. To check the level
power, (9.5) gives the common factor of modulus
\(\sqrt{C/(Uh\varphi(hC))}\ll_\eta M^{-1/2+\eta}\)
apart from the \(L\)-quotient. The translate in Proposition 4.1
gives \(\sqrt b\). The Gauss sum has absolute value \(\sqrt h\),
and \(|\Gamma(1/2+it)|^2=\pi/\cosh(\pi t)\) gives precisely the
normalization of (35). The remaining inverse Dirichlet
factor \(1/L(1+2it,\chi^2\chi_{0,M})\), with \(\chi_{0,M}\) the
principal character, costs a subpower by [Blomer–Khan (BK), (11.3)](sources/blomer-khan-1706.01245v2.pdf)
applied to the primitive inducing character, with the omitted Euler
factors bounded by \(\prod_{p\mid M}(1-1/p)^{-1}\).

At \(n=1\) only \(u=g_0,v=1\) occurs, gaining \(g_0^{-1/2}\).
At the other cusp use Proposition 9.1 prime by prime. Up to a unit
the vector has index \(g_0'\), obtained by replacing
\(v_p(g_0)\) by \(v_p(U)-v_p(g_0)\) for \(p\mid a\).

* For \(h=1\) the sum over \(n\asymp B\) in (C16) with this new
  index costs \(\ll_* B/\sqrt{g_0'}\), before the common multiplier.
  Indeed \(\sqrt b/(b\sqrt{uv})=1/(v\sqrt{g_0'})\), and the other
  arithmetic coefficients cost only divisor bounds.
  Now \(g_0g_0'\ge a\), so (36) gives \(\ll_* Q\sqrt A B/(M\sqrt a)\)
  per pair. For fixed \(G\mid f\) there are \(O(AD/G)\) pairs.
  Summing and dividing by \(AQ^2\) costs
  \(\ll_* N/(AQ)=Q/T\).
* For \(h>1\) shift the Mellin variable of the smooth \(n/B\)
  weight to \(\sigma=1/2+\eta\). The Euler calculation of OKAF
  Lemma 44 for \(b_{g,j}(bl)\lambda_\chi(l,t)\) gives
  \(L(s+it,\chi)^3 L(s-it,\bar\chi)^3\) times a factor
  \(\ll_*1\) there. At \(p\nmid bjh\) use the two parameters of
  modulus one in (C16), whose product is one. At the other primes
  the coefficients are polynomially bounded in the exponents
  as in Lemma 44, also when both parameters vanish. Neither
  character has a pole. The scale factor
  \(\sqrt b(B/b)^\sigma\) is \(\ll_*\sqrt B\).
  The smooth weights separate as for (37), with rapid decay in
  \(t\) and in the imaginary part of \(s\). Thus the cost per pair
  and character is \(\ll_* Q\sqrt{AB}/M\) times the integral of
  the absolute product against a fixed rapidly decreasing majorant.

For clarity, BK (11.2), with level parameter \(\lceil 2H_0\rceil^2\)
and weight \((1+|t|)^{-15}\), bounds the integrated eighth moment
over **all** primitive characters of conductor at most \(2H_0\) by
\(O_\eta(H_0^{2+\eta})\), adjusting the auxiliary exponent.
The same bound for the integrated sixth moment of nonprincipal
characters at \(\sigma\), with a rapidly decreasing weight, follows
by Cauchy's formula on the lines \(1/2,2\) with kernel
\(e^{(w-s)^2}/(w-s)\). The right line is bounded and the left
line gives a Gaussian convolution of \(1+|L|^8\) by Hölder.
Polynomial growth in fixed strips justifies the horizontal limits.
Bound the product above by the mean of the two sixth powers and
integrate out the other variable. For \(M\asymp R=AD/G\) the
condition \(h^2\mid M\) leaves \(O(R/h^2)\) levels, each with
\(\ll_*1\) pairs. The dyadic character cost after the factor \(1/M\)
is therefore \(\ll_*1\). Relative to \(AQ^2\) the nonprincipal
bound is \(\ll_*1/(f K_B)\) per \(f,g,j,G,B\), summable with a
power saving.

### A second transform in weight two

For \(l\ge4\) the first Bessel bound in §5 improves to \(K_B^{-3}\)
in place of \(K_B^{-1}\), which suffices since \(AD\ll T^{1+\epsilon/4}\).
For \(l=2\) the old bound suffices if \(x<z-\epsilon/8\).
Otherwise \(z\ge y-\epsilon/4,\ x\ge z-\epsilon/8\) imply
\(y\le1/2-\epsilon/8+O(1/L)\). Consequently
\[
                 \sqrt B/(m\sqrt a)\ll_* (G/f)T^{y-1/2}=o(1).
\]
In this range subtract the two signs in [Le Fourn, Proposition 1.3,
(1.1)](sources/le-fourn-petersson-2017.pdf) with level \(am\),
exact divisor \(a>1\) and indices \(1,n\). This is the full space
with unscaled Petersson measure. The diagonal cancels, and the sum
of the weight-two coefficient products in (35) is
\[
 -2\pi\sum_{m\mid c,\ (a,c)=1}
       \frac{S(1,n\bar a;c)}{c\sqrt a}
          J_1\left(\frac{4\pi\sqrt n}{c\sqrt a}\right).
\]
The factor on the coefficient side is \(1/(4\pi\sqrt n)\).
Here \(c\) is a **new** modulus. The Bessel function and any fixed
number of scaled derivatives in \(n\) cost \(O(\sqrt B/(c\sqrt a))\).

For smooth dyadic \(W\) with bounded derivatives we use
\[
 \sum_n b_{g,j}(n) S(1,n\bar a;c) W(n/B)
    \ll_* c^2+B/c,\qquad (a,c)=1,\quad c\le B^{2/3}.           \tag{C17}
\]
To prove this, write
\(b_{g,j}(n)=\sum_{\ell\mid(j,n)}\mu(\ell)\tau(j/\ell)d_3(n/\ell)\)
by checking prime powers in (34). Put \(Y=B/\ell,\ c'=c/(c,\ell)\).
Open \(S\) using \(v\bmod c\) a unit. The twist on \(n/\ell\)
has numerator a fixed unit times \(\bar v\bmod c'\). Its full
polar term from OKAF Lemma 34 is independent of \(v\), and
\(\sum_v^*e(v/c)=\mu(c)\). It costs \(\ll_*Y/c'\ll B/c\)
up to the same losses, by (28) on a small circle of shifts
\((0,\alpha,2\alpha)\) around zero and holomorphy of the sum.

In the dual term of (33)–(34), for \(F\mid c'\) the complete sum
over \(v\) has the form
\[
 \sum_{v\bmod c}^*e(v/c) S(1,\lambda v n';c'/F)
   =\sum_{w\bmod c'/F}^*e(w/(c'/F))
       c_c\big(1+(cF/c')\lambda n'\bar w\big),
\]
with \(\lambda\) a unit modulo \(c'\). It is bounded by
\(\tau(c)c'/F\). Indeed in the divisor bound for the Ramanujan
sum a divisor \(d'\mid c\) must be coprime to \(cF/c'\), hence
divides \(c'/F\), and forces one class of \(w\bmod d'\).
The \(n'\)-sum of the kernel majorant costs
\(\ll_* c'^3/(YF^2)\) by (33), also when this is below one.
Including \(YF/c'^2\) from (34) now gives
\(\ll_* c'^2\sum_{F\mid c'}F^{-2}\). This proves (C17).

For \(c>B^{2/3}\) use Weil's bound instead, giving
\(O_\eta(B^{1+\eta}c^{1/2+\eta}j^\eta)\) for the left side.
Sum the two estimates with the factor \(\sqrt B/(ac^2)\) from
Petersson. After extracting \(\sqrt B\) the resulting bound is
\[
             \ll_* \frac{B^{2/3}}{am}+\frac B{am^3}.
\]
Indeed the tail of \(\sum_{m\mid c}c^{-3/2+\eta}\) above \(B^{2/3}\)
is \(O_\eta(m^{-1}B^{-1/3+2\eta/3})\). The first transform costs
\(Q\sqrt A/K_B\), with the same scaled smoothness in \(n\).
After summing \(O(AD/G)\) pairs and dividing by \(AQ^2\) we get
\[
 \ll_*\frac{1}{f K_B^2}\left(B^{2/3}+\frac{BG^2}{D^2}\right).
\]
Summing uses \(G\le f,\ B\ll NT^\nu/f^2\) and gives
\(\ll_*N^{2/3}/T+N/(TD^2)\). The first exponent is
\(4r/3-2z-1\le-\epsilon/3+O(1/L)\), since \(z\ge r/3-\epsilon/6\).
The second is \(2y-z-1<-\epsilon/4+O(1/L)\) in this range.
This proves (C15), including the ties. \(\square\)

## 8. Exchanging the marked modulus and the twist

Here is a second spectral expression for the **same real sum**
in (C15). The two conductor restrictions apply on different sides
of the identity. They cannot be imposed simultaneously inside one
spectral expansion.

[BK Theorem 1, (1.4)–(1.9)](sources/blomer-khan-1706.01245v2.pdf)
uses a coprime level and Hecke twist, an admissible test and
\(1/2\le\Re s\le\Re w<3/4\). Even with the minimal Eisenstein
series its input includes \(L(w,\pi)\) in addition to
\(L(s,\pi)^3\). The sign in (1.6) tests parity. Our cusp operator
\(W_a\) acts at primes of the level \(am\). Substituting \(a\)
for the coprime twist is invalid.

One can see the sign explicitly even on oldforms. Write
\(M_0=a_0m_0,\ a_0=(M_0,a),\ R_a=a/a_0,\ R_m=m/m_0\).
For \(l=l_a l_m\) with \(l_i\mid R_i\), put \(l^*=R_a l_m/l_a\).
With \(D_l=\operatorname{diag}(\sqrt l,1/\sqrt l)\), the matrix
\(D_l W_a D_{l^*}^{-1}\) is
\[
 a_0^{-1/2}\begin{pmatrix}
 a_0 l_a&l_m\beta\\ M_0 R_m/l_m & a_0(R_a/l_a)\delta'
 \end{pmatrix}
\]
in the notation of OKAF Lemma 42. This is an exact-divisor matrix
at the primitive level. Thus \(W_a\) sends the translate \(u(lz)\)
to \(\omega_\pi(a_0)u(l^*z)\), with the primitive Atkin–Lehner
eigenvalue. With conjugation on the first coefficient the Maass
class factor at positive \(n\) in (35) is
\[
 |\kappa_{\pi,M}|^2\omega_\pi(a_0)
 \sum_{l\mid M/M_0}\left(\sum_\iota\overline{\xi_{\iota1}}\xi_{\iota l}\right)
   \sqrt{l^*}\,1_{l^*\mid n}\lambda_\pi(n/l^*).                \tag{C18}
\]
This follows by expanding both vectors of Lemma 43. Negative
indices add the parity of \(\pi\). For \(M=M_0\) the sum is just
\(\lambda_\pi(n)\). There is no independent sign choice on the
translates.

We use the additive reciprocity step of BK (1.14), (8.7)
before majorizing any of the retained classes. The inverse of the
short numerator must be lifted with the correct distribution.
Dirichlet characters keep track of this distribution and become
the nebentypus on the other side. The price is a family of
ramified Fourier indices.

### A conductor cut before reciprocity

Use real smooth dyadic partitions in \(v\asymp X,\ q\asymp Q\)
in (C7)–(C8) at zero shifts. Write the weight as
\[
 F_q(v,u)=W_q(v)\Phi(2\pi u v/(qT)),\qquad
 W_q(v)=\rho(\lambda_v) B(q;\lambda_v)\times
                         \text{the two partition factors}.
\]
It is supported at \(u\asymp A=QT/X\), with \(1\ll A\ll q\)
by powers. All scaled derivatives in \(v,u\) are
\(O_\epsilon(\tau(q))\). Here \(u\) is the original numerator \(a\).
For \(\chi\bmod q\) set
\[
 F_{q,\chi}(v)=\frac{1}{\varphi(q)}
           \sum_{u\ge1}\overline{\chi(u)} F_q(v,u).
\]
Write \(E(b,c;F)\) for the zero-shift remainder at \(e(bn/c)\)
with (6) subtracted. The real contribution of this block is
\[
 \sum_q\frac1q\sum_{\chi\bmod q,\ \chi(-1)=1}
             \sum_{b\bmod q}^*\chi(b) E(-b,q;F_{q,\chi}).       \tag{C19}
\]
Indeed the character sum symmetrizes \(u\) and \(-u\).
At the principal character one must retain the whole pole.
By (33)–(34), the complete \(b\)-sum on the dual side, with
\(c=q/f\), replaces \(S(1,\pm\bar b n;c)\) by
\(\varphi(q)\mu(c)c_c(n)/\varphi(c)\), by opening the sum.
The weight \(F_{q,1}\) costs \(\ll_* A/Q\). Since
\(\sum_{n\le Y}|c_c(n)|\le Y\tau(c)\), the cost including the
outer \(1/q\) is, per \(q\),
\[
 \ll_* \frac X{q^3}\frac{A}{Q}
       \sum_{f\mid q} f\,\frac{\varphi(q)}{\varphi(q/f)}
                           \frac{q^3}{X f^2}\ll_* A/Q .
\]
The kernel decay handles all dyadic tails. Thus the principal
remainder costs \(\ll_* A\) per block.

For a nonprincipal character write \(q=hR\), with \(\chi\)
induced by the even primitive \(\chi_0\bmod h\). The pole in (C19)
vanishes by orthogonality. Let \(\widehat F_q(s,w)\) be the double
Mellin transform with measure \(v^s u^w\,dv\,du/(vu)\). Put
\[
 \begin{split}
 D_\delta(s)&=\prod_{p^\beta\Vert\delta}\left[(1-Z_p)^3
     \sum_{j\ge0}\binom{j+\beta+2}{2}Z_p^j\right],\qquad
                  Z_p=\bar\chi_0(p)p^{-s},\\
 U_q(w)&=\prod_{p\mid q}(1-\bar\chi_0(p)p^{-w}),\qquad
 \Gamma_{\mathbb R}(w)=\pi^{-w/2}\Gamma(w/2).
 \end{split}
\]
With both vertical lines \(\Re s=\Re w=1/2\) oriented upwards,
the contribution including \(1/q\) is
\[
 \begin{split}
 \mathcal D(q,\chi)={1\over q\varphi(q)}
 \int\!\!\int \widehat F_q(s,w)
 &\,h^{1-w}\frac{\Gamma_{\mathbb R}(1-w)}{\Gamma_{\mathbb R}(w)}
     L(s,\bar\chi_0)^3 L(1-w,\chi_0) U_q(w)\\
 &{}\times\sum_{\delta\mid R}\mu(R/\delta)\chi_0(R/\delta)
           \delta^{1-s}D_\delta(s)\ \frac{ds\,dw}{(2\pi i)^2}.
                                                               \tag{C20}
 \end{split}
\]
Start with both real parts greater than one. In the complete
\(b\)-sum exclude \((b,R)>1\) by Möbius inversion.
The term with \(R/\delta\mid b\) gives
\[
 \mu(R/\delta)\chi_0(R/\delta)\delta\,1_{\delta\mid n}
          \bar\chi_0(n/\delta)\tau(\chi_0)
\]
where \(\tau(\chi_0)\) is the positive-phase Gauss sum. This follows
by summing the \(\delta\) lifts modulo \(h\) and using evenness.
The \(n\)-series has local correction \(D_\delta\) from
\(d_3(\delta l)\), and the \(u\)-series is
\(U_q(w)L(w,\bar\chi_0)\). Move both lines to the center by
entireness, polynomial growth and the rapid Mellin decay. Finally
the primitive Dirichlet functional equation gives
\[
 \tau(\chi_0)L(w,\bar\chi_0)=
 h^{1-w}\frac{\Gamma_{\mathbb R}(1-w)}{\Gamma_{\mathbb R}(w)}
 L(1-w,\chi_0).
\]
Equivalently apply Poisson to the even theta series in residue
classes modulo \(h\), then take Mellin transforms. The zero terms
vanish by primitivity and \(h>1\), and the two Gauss sums multiply
to \(h\). This removes the root number **before** absolute values.

Fix \(0<\alpha<1/10\). The part of (C19) with \(h<T^{1/2-\alpha}\)
saves a power. In fact for nonprincipal \(h\asymp H_0\) we have
\[
               \sum_{q\asymp Q}\sum_{\chi:\,h\asymp H_0}
                  |\mathcal D(q,\chi)|\ll_\eta
                         T^{1/2+\eta} H_0 .                   \tag{C21}
\]
On the two lines the gamma quotient has modulus one, the Mellin
transform costs \(\ll\sqrt{XA}\tau(q)\) times arbitrary decay,
and \(D_\delta,U_q\) cost subpowers since each local series after
multiplication is a quadratic polynomial with coefficients
\(O((\beta+1)^2)\). The complete divisor and conductor factors
cost \(\ll_\eta\sqrt q\,T^\eta\) since \(hR=q\). Thus the prefactor is
\(\ll_\eta T^{1/2+\eta}/Q\), allowing a change of \(\eta\).
By (11.2) of BK as in §7 the integrated product costs
\(\ll_\eta H_0^{2+\eta}\) summed over primitive characters
(use \(|u|^3|v|\le(3|u|^4+|v|^4)/4\)). Each occurs for
\(O(Q/H_0)\) multiples. This proves (C21). No squarefreeness
restriction was made.

### An exchange with the ramified factors retained

**Proposition PooledReciprocity.** In each block put
\[
 J=T^\alpha\max(1,X/Q^2),\qquad
 \Lambda_J(t)=\frac{\lambda(t/J)}
                    {\sum_{j\in\mathbb Z}\lambda((t+j)/J)}
\]
where \(\lambda\ge0\) is smooth, compact in \((1,3)\), and positive
on \([3/2,5/2]\). Use all even characters in (C19) with
\(h\ge T^{1/2-\alpha}\), denoted by \(\sum_\chi'\).
For \(b>0\) let
\[
 W_{\chi,b}(y)=F_{q,\chi}(Xy)e(-Xy/(qb)).
\]
Write \(k_\sigma[W]\) for the kernel in OKAF (33) at zero shifts
with sign vector \(\sigma\in\{\pm1\}^3\) and test \(W\), and
\(\sigma_*=\sigma_1\sigma_2\sigma_3\). Use
\[
 \mathcal A(n,f)=\sum_{gj=f}b_{g,j}(n)
   =\prod_{p^\beta\Vert n f}
       \frac{(i_p+1)(j_p+1)(\beta+2)}2,
       \qquad i_p=v_p(n),\quad j_p=v_p(f).
\]
Indeed the local sum is \(\sum_{i=0}^{i_p}\sum_{j=0}^{j_p}(1+i+j)\).
These are the two-index minimal Eisenstein coefficients of BK (4.2).

Define the exchanged sum by adding over all the original blocks
\[
 \begin{split}
 \mathcal R=\sum_{X,Q}\sum_q\frac1q\sum_\chi'
   \sum_{\sigma}\sum_{f,n\ge1}
    &\mathcal A(n,f)\bar\chi(f)
       \sum_{c\ge1,\ (c,q)=1}\bar\chi(c)\,
                 S(q,-\sigma_* n;c)\,P(fc),\\
 P(b)&=\Lambda_J(b/q)\frac{X f}{b^2}
       k_\sigma[W_{\chi,b}]\left(\frac{X f^2 n}{b^3}\right).
                                                               \tag{C22}
 \end{split}
\]
The remaining indices of \(P\) are implicit. For some \(c_0>0\)
depending on \(\epsilon,\alpha\),
\[
 \Re\mathcal M_{\psi_\epsilon}
    =\Re\Sigma_{\psi_\epsilon}(0)+O(T^{1-c_0})
    =\sum_{X,Q}\sum_q\sum_\chi'\mathcal D(q,\chi)+O(T^{1-c_0})
    =\Re\mathcal R+O(T^{1-c_0}).                                  \tag{C23}
\]
The sum of (C20) is real by pairing conjugate characters. We
only need the real part of (C22).

**Proof.** The first two comparisons are (C15) and (C19)–(C21).
For a retained character the pole at \(q\) sums to zero.
Replace its complete residue variable in (C19) by \(\bar b\bmod q\)
and sum over positive lifts with weight \(\Lambda_J(b/q)\).
The weights sum to one on each progression and are \(O(1/J)\)
with bounded scaled derivatives of the same order. Reciprocity
gives exactly
\[
  \chi(\bar b)e(-v\bar b/q)=
      \bar\chi(b)e(v\bar q/b)e(-v/(qb)),\qquad v\in\mathbb Z.
\]
Thus the new twist has numerator \(+\bar q\bmod b\), and
\(X/(qb)\ll T^{-\alpha}\) on the support. We retain the entire
smooth phase. Apply (33)–(34) at modulus \(b\). They give \(b=fc\),
the factor \(Xf/b^2\) **before** the external \(1/q\), and
\(S(1,-\sigma_*qn;c)=S(q,-\sigma_*n;c)\). This proves (C22)
apart from the new pole. All rearrangements are finite or absolutely
convergent by (33), with \(b\asymp JQ\). For any fixed \(\nu>0\)
one may truncate at \(f^2n\le (JQ)^3 T^\nu/X\) with arbitrarily
large power saving.

It would be expensive to sum the new residues character by character.
For fixed \(v\) define
\(P_q^*(v,b)=\sum_\chi'\bar\chi(b)F_{q,\chi}(v)\) on units.
Then
\[
             \sum_{b\bmod q}^* |P_q^*(v,b)|
                      \ll_\eta A T^\eta .                     \tag{C24}
\]
In fact the input on units is \(F_q(v,u)\) summed on each residue
class, of counting \(L^1\) norm \(\ll A\tau(q)\). Projection onto
characters of conductor dividing \(d\mid q\) averages over the
fibres of reduction to units modulo \(d\), hence is contractive.
Project onto exact conductor by Möbius inversion, select even
characters by averaging with reflection, and permute by inversion.
This costs at most \(\sum_{d\mid q}\tau(d)\) in norm, proving (C24).

By OKAF (28) on a small circle as in (C17) the modulus-\(b\) polar
functional is integration on this support against a density
\(\ll_\eta T^\eta/b\), independently of the unit numerator.
Thus summing lifts and using (C24) bounds all new polar terms on
the block by
\[
       \ll_\eta T^\eta\sum_{q\asymp Q}\frac{XA}{q J Q}
                   \ll_\eta T^{1+\eta}/J .
\]
This saves a power after all blocks. The original pole and this new
one have different treatments. In particular removing the original
pole from individual arcs without the principal calculation in
(C19) would change the argument. \(\square\)

### The second spectrum

In (C22) the old marked divisor \(d\mid q\) is now on the twist.
There is a genuine spectral interpretation of the \(c\)-sum, with
no missing prime factors. Use [Drappeau, Lemmas 4.3 and 4.5](sources/drappeau-1504.05549v4.pdf)
at level \(q\), nebentypus \(\chi\), \(r=q,\ s=1\) in his notation,
with cusps \(\infty,1\) and his scaling matrices. Choose indices
\(1,-\sigma_* nq^2\). His extra phase is one and
\[
 S_{\infty,1}(1,-\sigma_*nq^2;c\sqrt q)
  =\bar\chi(c) S(\bar q,-\sigma_*nq^2;c)
  =\bar\chi(c) S(q,-\sigma_*n;c).
\]
Indeed both classical sums equal \(S(1,-\sigma_*nq;c)\) since
\(q\) is a unit modulo \(c\).
In (4.13) or (4.14) use the compact smooth test
\[
 \phi(\xi)=t\sqrt q\,P(ft),\qquad t=4\pi\sqrt{qn}/\xi .
\]
The measure factor \(1/(c\sqrt q)\) cancels at \(t=c\).
This gives exactly the full right hand side of that formula for
the inner sum, including all its continuous terms and, on the
positive side, the holomorphic terms. Use the spectral formula for
each fixed \(f,n\) before summing, or take the finite truncation
above. The savings of §7 concern the **original** spectrum only.

### What the second cusp removes

There is a further restriction on the cuspidal part of (C22).
Write \(h\) for the conductor of the nebentypus. Among translates
of forms new at \(N_0\mid q\), only
\[
             N_0=h s_0,\qquad s_0\ \text{squarefree},\qquad
                    (s_0,h)=1                                 \tag{C25}
\]
can contribute. On each such translate the extra primes in \(s_0\)
also give a factor \(1/s_0\) in absolute value on removing their
squares from the second index in the normalization below. This is a coefficient
identity, without an estimate for the oldspace Gram matrix.

Here is a trace proof for both weight zero and even holomorphic
weight. Use determinant-one slash operators, \(T_v\) for translation
by \(v\), and \(\mathcal F_N=\left(\begin{smallmatrix}
0&-1/\sqrt N\\ \sqrt N&0\end{smallmatrix}\right)\) for Fricke.
With Drappeau's matrices,
\(\sigma_1=T_1\mathcal F_q T_{1/q}\). Thus the last translation
contributes phase one at the indicated index. For \(u\) new of
level \(N_0\), meaning orthogonal to the translates from proper
divisors carrying the character, we have
\[
       (u|D_l)|\mathcal F_q
        =(u|\mathcal F_{N_0})|D_{q/(N_0l)},\qquad l\mid q/N_0 .
\]
Fricke swaps the character with its conjugate by matrix
conjugation. It preserves newness since it is an isometry and the
same identity at lower levels permutes the old spaces. Put
\(v=u|\mathcal F_{N_0}\). In the normalization
\(r_v(n)=\sqrt{|n|}\rho_{v,\infty}(n)\) using Drappeau's
Fourier coefficients in §4.1.2, a dilation
by \(b=q/(N_0l)\) gives \(\sqrt b\,r_v(-\sigma_*nq^2/b)\) at our
index. In particular its argument is divisible by \(N_0^2\).

Let \(N_0=pM'\) with \(h\mid M'\). Trace \(v|\mathcal F_{N_0}\)
down to \(M'\) with the character. The trace vanishes by
orthogonality, since summing the slash translates with inverse
character over \(\Gamma_0(N_0)\backslash\Gamma_0(M')\) is adjoint
to inclusion by integration on coset domains. If \(p\mid M'\) the representatives are
\[
      \gamma_j=\begin{pmatrix}1&0\\M'j&1\end{pmatrix},
                           \quad 0\le j<p .
\]
They are distinct and exhaustive by the index formula. Conjugation
by \(\mathcal F_{N_0}\) turns them into \(T_{-j/p}\). Hence
\(\sum_j v|T_{-j/p}=0\) and every Fourier coefficient at a
multiple of \(p\) vanishes. This proves (C25), since \(h\mid N_0\)
and a violation supplies just such a prime. In either cuspidal
space the second coefficient annihilates the entire span of the
excluded translates, so one can take an orthonormal basis adapted
to that span within each spectral eigenspace.

If \(p\nmid M'\), choose \(pd'-b'M'=1\). There is one extra
representative \(\left(\begin{smallmatrix}d'&b'\\M'&p\end{smallmatrix}\right)\),
distinguished by the bottom right entry modulo \(p\).
Its conjugate is \(W_pD_p\) where
\[
 W_p=p^{-1/2}\begin{pmatrix}p&-1\\-N_0 b'&pd'\end{pmatrix}.
\]
Thus \(\sum_j v|T_{-j/p}\) equals \((v|W_p)|D_p\) times a unit.
The same trace argument applies to \(v|W_p\). Indeed \(W_p\)
normalizes the group and preserves the character since conjugation
preserves the bottom right entry modulo \(M'\). It interchanges the
two translates of the space at \(M'\) up to units, since
\(W_p D_p^{-1}\in\Gamma_0(M')\) and \(W_p^2\in\Gamma_0(N_0)\).
This preserves the required orthogonality, as does Fricke.
Comparing the coefficients at \(pm\) gives
\[
 |r_v(pm)|=p^{-1/2}|r_{v|W_p}(m)|,\qquad
 |r_v(p^2m)|=p^{-1}|r_v(m)|.
\]
Iterate the second identity over \(p\mid s_0\). For example at
\(q=h\) there is no such factor. At \(q=p^2h\) with \(p\nmid h\),
level \(p^2h\) is excluded and level \(ph\) has the factor \(1/p\).

### The remaining estimate

There is a useful scale check. At \(f^2 n\asymp (JQ)^3/X\) the
new Bessel argument is of order \(\sqrt{JQ^2/X}\), compared with
\(T^{-1/2}\) in the original top blocks. The price of the exchange
includes this change, the conductor of the character and the factor
\(q^2\) in the second index. In (C20) the corresponding oscillation
is explicit since
\[
 \widehat F_q(s,w)=(qT/(2\pi))^w\widehat\Phi(w)\widehat W_q(s-w)
\]
for the usual one-variable Mellin transforms. Estimating absolutely
in (C21) can still lose \(H_0/\sqrt T\) up to subpowers. For example
at \(H_0\asymp Q\) in (C10) the exponent \(k-1/2\) is between
\(0.170\) and \(0.172\).

Thus (C14) is equivalent to the same pooled inequality with
\(\Re\mathcal R\), or with the real sum of (C20) restricted as in
(C23). A remaining task is to bound that signed sum from below
while keeping the factor \((qT/(2\pi h))^{i\Im w}\), the original
mark and the local divisor sum together. The exchange and the two
conductor cuts do not supply this bound.

For a quantitative sufficient target, in one \(X,Q,H_0\) block
let \(\mathcal S\) be the real sum in (C21) **without** absolute
values, with the restriction of (C23). It would suffice to prove
for each fixed cutoff and every \(\eta>0\) that
\[
         \mathcal S\ge -C_{\epsilon,\alpha,\eta,\Phi}
                         T^{1/2+\eta}H_0^{1/2}.                 \tag{C26}
\]
Indeed \(H_0\ll Q\ll T^{1-5\epsilon/12}\), so
\(\eta<5\epsilon/24\) leaves a power saving after the logarithmically
many blocks. This would save a square root of the conductor over
(C21) in the negative direction. It is stronger than (C14), which
permits cancellation between these blocks as well.

## 9. Divisor variables and averaging the exchanged moduli

We work directly with the conductor block \(\mathcal S\) of (C26).
On (C10) the estimates below reach its scale for every block
\(n\ll c\) with the lift \(J=X/Q\), and also for some longer sums.
A separate estimate uses two smooth divisors to remove triples with
one short factor. The three long factors left over are important.

Use either (C10) or (C13) with the fixed smooth partitions above.
Write \(H=H_0\) for the primitive **character conductor scale** in
this section, \(Z=X/Q,\ A=T/Z\), and put
\[
  Y=JQ,\qquad B_0=Y^3/X,\qquad
  f\asymp F,\quad c\asymp C=Y/F,\quad n\asymp B,\qquad
  \rho_0=BF^2/B_0 .
\]
Here \(J\ge\max(1,X/Q^2)\) may be any polynomially bounded lift
length. Use \(\ll_*\) for a loss \(O_\eta(T^\eta)\) for every
\(\eta>0\), with fixed tests, cutoffs and polynomial ranges.
Rapid decay allows \(\rho_0\le T^\nu\) for arbitrarily small
fixed \(\nu>0\), chosen in terms of the allowed loss. We always
retain the cutoff \(h\ge T^{1/2-\alpha}\) inside \(h\asymp H\).

For this one block, let \(\mathcal R_H(J)\) denote (C22) over just
these characters, before cutting \(f,n\). Repeating the lift in §8 gives
\[
  \mathcal S=\Re\mathcal R_H(J)+O_*(T/J).                       \tag{C27}
\]
Indeed \(X/(qb)\ll1\) on \(b=fc\asymp Y\), and (C24) applies
unchanged to this conductor band. Only the new pole costs the
displayed error. All characters are nonprincipal, and neither the
Maass cut nor the small-conductor error is used here. On (C10)
the original \(J=T^\alpha\) makes that bound sufficient for (C14)
but too large for (C26). We will use the freedom in (C27) explicitly.

For fixed \(v\), put \(P_q^*(v,b)=\sum_\chi'\bar\chi(b)F_{q,\chi}(v)\)
as in (C24) with this band restriction. For \((q,b)=1\) it equals
\[
 \sum_{\substack{h\mid q\\h\ {\rm retained}}}
 \sum_{d\mid h}\frac{\mu(h/d)\varphi(d)}{2\varphi(q)}
 \sum_{\varepsilon=\pm1}
 \sum_{\substack{u\ge1,\ (u,q)=1\\bu\equiv\varepsilon\bmod d}}
                       F_q(v,u).                              \tag{C28}
\]
It vanishes off the units. This is orthogonality at conductor
dividing \(d\), followed by inversion and even projection. In
particular both signs count even when they coincide modulo \(d\).

Let \(E_q(b)\) use the absolute arithmetic weights of (C28),
with \(F_q\) replaced by \(1_{u\asymp A}\) on a fixed enlarged
support, and zero off the units. It bounds every fixed scaled
\(v\)-derivative up to subpowers. We have
\[
 \sum_{q\asymp Q} E_q(b)\ll_* A,\qquad
 \sum_{b\bmod q} E_q(b)\ll_* A,\qquad
 E_q(b)\ll_* (H+A)/Q.                                         \tag{C29}
\]
For the first sum fix \(u\). Each \(d\mid bu-\varepsilon\) leaves
\(O(Q/d)\) multiples \(q\), with weight \(\ll_*d/Q\) and subpower
multiplicity. Here \(bu>1\) on the lift support. The second follows
by counting unit lifts, and the third by counting \(u\) in one
progression per sign. The **signed** function \(P_q^*\) has zero
mean over \(b\bmod q\), also after \(v\)-differentiation.

After extracting \(F/B_0\) from (C22), including \(1/q\), all
remaining analytic weights are bounded by \(O_*(E_q(fc))\).
Indeed \(\Lambda_J\ll 1/J\), and (33) of OKAF gives the same
bounds for fixed scaled derivatives in \(n\), or in individual
divisor variables. When differentiating in \(b\) keep the residue
argument of \(P_q^*\) frozen. The other dependence on \(b\) has
bounded scaled derivatives by the same argument. These estimates
also allow a Mellin separation on any of the dyadic intervals,
with arbitrary decay in the separating frequencies.

### Transfer at a composite modulus

At zero shifts the exact opening is
\[
 \mathcal A(n,f)=\sum_{\ell\mid(n,f)}
          \mu(\ell)d_3(f/\ell)d_3(n/\ell),\qquad
                   n=\ell u_1u_2u_3.                          \tag{C30}
\]
At valuations \(i,j\) the difference of the two products of
binomial coefficients is \((i+1)(j+1)(i+j+2)/2\).
Use smooth dyadic partitions on the three \(u_i\), and group the
four factors into \(m n'=n\). At fixed \(\ell\) the separated
coefficients are divisor bounded, with support on multiples of
\(\ell\) on its side. A balanced grouping need not exist.

Write \(\epsilon'=-\sigma_*\), \(s=(m,c),\ c_1=c/s,\ m=sm_1\).
If \((s,c_1)>1\), then \(S(q,\epsilon'mn';c)=0\). At a common
prime \(p\), translation of the unit variable by \(c/p\) leaves
the second phase unchanged and rotates the first by \(e(q/p)\).
Otherwise the Chinese remainder theorem and a change of unit give
\[
 S(q,\epsilon'mn';c)
     =\mu(s) S(q\bar s m_1,\epsilon'n';c_1).                   \tag{C31}
\]
The factor at \(s\) is a unit Ramanujan sum. The multiplier
\(q\bar s\) and the variable \(m_1\) are units modulo \(c_1\).
This also handles \(c_1=1\) with the singleton convention.

**Lemma BalancedTransfer.** When both grouped variables have length
and size \(O(\sqrt c)\), the bound for this bilinear sum at fixed
\(q,c,f,\ell\), after removing the weight majorant, is
\(\ll_* c^{3/2-1/32}\). Consequently a piece with \(B\asymp C\)
and this grouping costs
\[
                     \ll_* A\,\rho_0 C^{3/2-1/32}.             \tag{C32}
\]

Use [Blomer–Pascadi v1, Theorem 1.1, (1.3)](sources/blomer-pascadi-2607.24311v1.pdf)
at modulus \(c_1\). On intervals of length at most
\(\lceil\sqrt{c_1}\rceil\) it gives \(c_1^{1-1/32+o(1)}\) times
the two Euclidean norms. Its joint gcd condition holds by (C31).
The signed second variable is allowed. Split that interval into
\(O(\sqrt s)\) pieces and the first into \(O(1)\). By Cauchy the
product of the summed norms costs
\(\ll_* (\sqrt c/s)^{1/2}s^{1/4}c^{1/4}\) for nonempty \(s\).
Summing over \(s\mid c\) proves the fixed-modulus estimate. Now
use (C29) for each \(fc\), \(O(FC)\) pairs and \(F/B_0\).
This proves (C32). For instance, at \(J=T^\alpha\) on (C10) the
top transition \(B\asymp C,\ \rho_0\asymp1\) has
\(F\asymp Y^2/X,\ C\asymp Z/J\). The exponent of the bound is
\(1-z+(47/32)(z-\alpha)>1\). The saving cannot simply be
multiplied into a different estimate obtained by Cauchy on the
same variables.

### A large sieve across the exchanged moduli

**Proposition ExchangedSieve.** The part with \(F,B\) as above costs
\[
 \ll_* \left[T Q (H+FA)(1+J/F)\frac B{B_0}
                          (1+B/C^2)\right]^{1/2}.              \tag{C33}
\]
The estimate applies also after smooth restrictions on the divisor
variables of (C30) independent of \(q,c,f\) at fixed \(\ell\).

Fix \(\ell\). After Mellin separation, write \(w_{qfc}\) for
the coefficients on the modulus side, including \(d_3(f/\ell)\)
and the condition \(\ell\mid f\). Write \(\beta_n\) for the
remaining \(n\)-coefficients supported on \(\ell\mid n\).
At fixed \(c\), (C29) gives \(\sum_{q,f}|w_{qfc}|\ll_* AF/\ell\).
At fixed \(q,c\) use the product \(fu\asymp FA\) in (C28).
It has divisor-bounded multiplicity and lies in one residue per
sign modulo \(d\). Thus the mass over \(f\) is \(\ll_*(H+FA)/Q\).
In a single residue of \(q\bmod c\) the latter bound acquires a
factor \(O(1+Q/C)\).

Open \(S\) using \(x\bmod c\) a unit. Parseval after folding \(q\)
modulo \(c\) gives
\[
 \sum_{c\asymp C}\sum_{x\bmod c}^*
 \left|\sum_{q,f}w_{qfc}e(qx/c)\right|^2
       \ll_* C^2\frac{AF}{\ell}(1+Q/C)\frac{H+FA}{Q}.
\]
On the other side the points \(\epsilon'\bar x/c\bmod1\) are
distinct and separated by \(\gg C^{-2}\). The corresponding sum
of squares for \(\sum_n\beta_n e(n\epsilon'\bar x/c)\) is
\(\ll_*(C^2+B) B/\ell\). Indeed, average the square of this
trigonometric polynomial on disjoint intervals of radius
\(\asymp C^{-2}\) and add the integral of the absolute derivative
of the square modulus. Parseval and Cauchy bound the latter by
\(O(B\sum|\beta_n|^2)\). Multiplying square roots, inserting
\(F/B_0\) and summing \(1/\ell\) gives (C33). No independence of
the lifts or of characters at different conductors was assumed.

## 10. Two smooth divisors and the remaining sign

**Proposition ShortDivisor.** In (C30), the contribution where one
specified \(t=\ell u_i\) is at most \(U\), \(1\le U\le J\), is
\[
                         \ll_* A+TU/J .                        \tag{C34}
\]
Use dilates of fixed smooth cuts equal to one up to \(U\)
and zero above \(2U\).
The estimate holds on individual \(F,B\) blocks or summed, also
for the union over the three positions by smooth inclusion-exclusion.
On (C10) the same proof covers dyadic \(t\asymp U\) up to
\(U\le JA T^{-\delta}\) for fixed \(\delta>0\).

**Proof.** Write \(n=t m l,\ m\asymp M,\ l\asymp L_1\) and
\(g=(t,c),\ c'=c/g,\ t=gr\). For a smooth compact test \(W\) in
the scaled variables, two Poisson summations give
\[
 \begin{split}
 &\sum_{m,l} S(q,\epsilon'tml;c) W(m/M,l/L_1)\\
 &\quad=\frac{ML_1}{c'}\sum_{a,b'\in\mathbb Z}
      c_c(q-\epsilon'g\bar r a b')
      \widehat W(aM/c',b'L_1/c').                              \tag{C35}
 \end{split}
\]
Here \(\bar r\) is taken modulo \(c'\) and the Fourier transform
uses the negative phase. The prime, unit case is the mechanism of
[Blomer–Fouvry–Kowalski–Michel–Milićević v4, Proposition 2.1 and Lemma 2.2](https://arxiv.org/pdf/1604.07664v4#page=4).
For arbitrary \(c\), open the Kloosterman sum at \(x\bmod c\).
Modulo \(c'\) the two-variable complete transform of
\(e(\epsilon'rml\bar x/c')\) with added phase
\(e((am+b'l)/c')\) is \(c'e(-\epsilon'\bar r ab'x/c')\),
by summing over \(m\) first. Summing \(x\) proves (C35) even for
\(c'=1\). This avoids any unit assumption on the divisor variables.

Take \(W\) from §9 including the projection, with \(F/B_0\)
extracted. For each fixed \(f,t\) there are only divisor-many
choices of \(\ell\mid(f,t)\). All dyadic factors, including
possible cuts on the other two positions, have uniform scaled
derivatives. The transform and its scaled derivatives have rapid
decay in both arguments with the weight bounds of §9.

**Axes.** When \(ab'=0\) the Ramanujan sum is \(\mu(c)\).
Sum an entire axis before estimating it. For example
\[
 \sum_{b'}\widehat W(0,b'L_1/c')=
      \frac{c'}{L_1}\sum_{j\in\mathbb Z}\int W(x,jc'/L_1)\,dx
       \ll_* E_q(fc)
\]
by support away from zero. Treat the other axis likewise and
subtract the origin once. For fixed \(f,t,g\), sum \(q\) by (C29)
and use \(O(C/g)\) multiples of \(g\) for \(c\). Including the
prefactors this costs \(\ll_* f A ML_1/B_0\ll_* A/(ft)\).
Summing over \(g\mid t\) and \(f,t\) costs subpowers.

**Exact equality.** Set \(N=\epsilon'g ab'\ne0\). If \(N=qr\)
then \(g\mid r\), since \((q,g)=1\). In particular \((g,c')=1\)
and the Ramanujan factor is \(\mu(g)\varphi(c')\) by CRT.
At fixed \(q,t,g\) there are divisor-many frequency pairs. By
rapid decay we need only \(B\ll_* C^2/Q\), since
\[
                Qr\ll_* g(c')^2/(ML_1).
\]
Here and in counts with rapidly decaying transforms one can first
truncate each scaled frequency at \(T^\nu\), with an arbitrarily
large power saving by choosing the decay order after \(\nu\).

Sum \(c'\) at fixed \(q,f,t,g,a,b'\). Expand
\(\varphi(c')/c'=\sum_{j\mid c'}\mu(j)/j\) and
\(1_{(c',r)=1}\) by Möbius inversion. On each progression
\(c'=[j,e]k,\ e\mid r\), the projected input
\(P_q^*(v,fg[j,e]k)\) has period \(q\) and mean zero. It vanishes
if the multiplier is a nonunit. Its partial sums, including any
fixed scaled \(v\)-derivatives, are \(\ll_* A\) by (C29).
Partial summation against the remaining smooth weight thus costs
\(\ll_* A\), irrespective of the length. More explicitly, on
the dyadic \(k\)-interval freeze the periodic residue in the
weight, apply the linear transform to the partial sums of the
inputs, and use the same bound on the scaled derivative with
respect to the continuous \(k\)-argument. The kernel bounds after
(C29) apply to both by linearity. The sums over \(e\mid r\) and
\(j\ll C\) with weight \(1/j\) cost subpowers.
Including the \(q\)-sum, the cost per \(f,t,g\) is at most
\[
 \ll_* \frac{f}{B_0}ML_1 QA
 \ll_* \frac{T}{J f t}.
\]
Indeed \(ML_1\asymp B/t\) and \(A Y^2/B_0=T/J\).
This gives \(O_*(T/J)\) for the entire exact equality, even
without a short \(t\) cut. Estimating the projector absolutely
at the start would lose this cancellation.

**Nonzero difference.** Take \(r\asymp V\) with \(g\) fixed, so
\(B\asymp gVML_1\). Put
\[
        D_*=\frac{C^2}{QB},\qquad
        K=\frac{C^2}{g^2 ML_1}\asymp\frac{QV D_*}{g}.
\]
There are \(\ll_* K\) nonzero products \(ab'\) in the truncated
range, each with subpower multiplicity. Open the Ramanujan sum
by \(c_c(x)=\sum_{p\mid(c,x)}p\mu(c/p)\), where \(p\)
ranges over **all** positive divisors. Each contributing \(p\)
is prime to \(g\) since \(q\) is a unit. Thus \(p\mid c'\) and
\((p,rq)=1\). Using (C28), write
\[
  q=dR,\quad fc=pj,\quad pju=dv_1+\varepsilon,\quad
  qr-N=ps,\quad s\ne0,\qquad
  p\asymp E,\ R\asymp R_0,\ j\asymp Y/E,\ v_1\asymp JA R_0.
                                                               \tag{C36}
\]
The remaining arithmetic weight is bounded by \(O_*(E/R_0)\),
including the Ramanujan divisor and the projector. The conductor
choices for fixed \(q\) cost subpowers. Once \(pj\) is given
the choices \(fc=pj\) also cost subpowers. It is essential to
count the \(f\)'s here together.

We claim a total weighted count \(\ll_* JAQ V K g\) in (C36).

* If \(ER_0\le Q\), fix \(r,N,R,v_1\). Then
  \(p\mid Nv_1+\varepsilon Rr\), a nonzero integer since
  \(v_1\gg Rr\) by a power. For each such \(p\), the variable \(s\)
  lies in one residue modulo \(Rr\) in an interval of length
  \(O(QV/E)\), since \(ps+N=dRr\). There are
  \(O(Q/(ER_0))\) possibilities. This determines \(d\), and
  \(pju=dv_1+\varepsilon\) gives only divisor-many choices.
  The weighted count is
  \(\ll_* (E/R_0) VK R_0(JA R_0)Q/(ER_0)=JAQ VK\).
* If \(ER_0>Q,\ D_*\le1\), fix \(j,u,s,N\), where
  \(0<|s|\ll_* QV/E\). Then \(d\mid Nju+\varepsilon s\),
  nonzero since \(ju\asymp JAQ/E\) and \(V\ll JA\) by a
  power. The small truncation loss is taken inside that margin.
  For each \(d\), the **product** \(Rr\) lies in one class
  modulo \(|s|/(s,d)\) if soluble. There are
  \(\ll_*1+R_0V(s,N)/|s|\) choices including factorizations,
  since \((s,d)\mid N\). These fix \(p\). Summing over \(s\)
  costs \(\ll_* QV/E+R_0V\) by the divisor bound for \(N\ne0\).
  The result is
  \(\ll_* (E/R_0)(Y/E)AK(QV/E+R_0V)\ll_* JAQ VK\).
* If \(ER_0>Q,\ D_*>1\), fix \(q,R\mid q,u,j,r,s\), with
  \(0<|s|\ll_* gK/E\). Since \(pju\equiv\varepsilon\bmod d\),
  \(p\) lies in one class modulo \(d\), with \(O(ER_0/Q)\)
  possibilities. This determines \(N\) and hence \(a,b'\) up
  to divisor multiplicity. The bound is
  \[
      \ll_* (E/R_0)QA(Y/E)V(gK/E)(ER_0/Q)=JAQ VKg .
  \]

Multiplication by \((F/B_0) ML_1 g/C\) now gives
\(\ll_* TV/J\), since \(FC=Y\). Summing \(V\ll U/g\) on dyadic
intervals and then \(g\ll U\) proves (C34). The same proof works
for any of the three positions. \(\square\)

### What can now be discarded at the scale of (C26)

Choose
\[
   J=\max(Z,T/H),\qquad U=J\sqrt{H/T}.
\]
This choice is made for **each** block of (C20) before exchanging.
It satisfies (C27) and \(U\ge1\). For (C13) we have
\(z\ge r/3-\epsilon/6+O(1/\log T)>1/3\), so \(A\ll T^{2/3}\),
while \(\sqrt{TH}\gg T^{.7}\). These comparisons hold on (C10)
as well. The new pole, the axes and the exact equality are
therefore all within (C26).

Remove every dyadic \(F,B\) block satisfying
\[
    Q(1+FA/H)(1+J/F)\frac B{B_0}(1+B/C^2)\le 1                \tag{C37}
\]
or the same condition up to a fixed multiplicative constant.
This costs \(O_*(\sqrt{TH})\) by (C33). In particular it includes
**all** \(B\ll C\), since for \(B=C\) the left side is
\[
       (1+1/C)\frac{Z}{J^2 F}(1+FA/H)(1+J/F)
           \ll \frac ZJ(1+A/H)\ll 1.
\]
Use any fixed cutoff constant large enough for \(B\le C\).
In the other blocks apply (C34) to remove smoothly the union
\(\min_i\ell u_i\le U\). With \(\mathcal R_{\rm rem}\) the signed
sum retaining the complementary weights, this proves
\[
     \mathcal S=\Re\mathcal R_{\rm rem}+O_*(\sqrt{TH}).          \tag{C38}
\]
All logarithmic partitions are absorbed by the arbitrary loss.
Thus (C26) is equivalent to its one-sided version on this remainder.
It does not require estimating the positive part.

On (C10) specifically \(H\gg T^{.4}\) and \(J=Z\), so \(Y=X\),
\(B_0=X^2,\ U\gg T^{.364}\). Every \(F\ge T^{.64}\) also meets
(C37) up to constants throughout the effective length. Indeed
\(B/C^2=\rho_0\), and the four terms to bound after removing
\(\rho_0(1+\rho_0)\) are
\[
        Q/F^2,\quad QA/(HF),\quad JQ/F^3,\quad JQA/(HF^2).
\]
Their exponents are at most \(-.608,-.032,-.583,-.008\),
respectively, using \(JA=T\). Take \(\nu\) sufficiently small.

For the original \(J=T^\alpha\) on (C10), one can instead work
at the weaker power-saving scale needed in (C14). For any
\(0<\delta<\alpha\), (C34) removes \(\min_i\ell u_i\le JT^{-\delta}\)
and (C33) removes \(F\ge T^{.173}\). Indeed \(B/C^2=\rho_0 J/Z\)
and \(Q(H+FA)/F^2\ll T^{.998}\) there. These are cuts on a
different lift and must not be intersected with those of (C38).

The outstanding range includes \(F=1,\ B\asymp X^2\) for the
lift \(J=Z\) on (C10), with three factors of size \(X^{2/3}\).
No grouping of the whole product there gives two variables of
order \(\sqrt c\). For example take \(f=\ell=g=1\) and inspect
the terms \(p=c,\ d=q\) in (C36) when \(h=q\). Then
\[
  N=\epsilon'ab',\quad |a|,|b'|\ll_* X^{1/3},\qquad
  qt-N=cs,\quad s\asymp Q/X^{1/3},\qquad
  Nu\equiv-\varepsilon s\bmod q.
\]
Indeed \(cu\equiv\varepsilon\bmod q\) and \(|N|\ll_* X^{2/3}\)
is small compared with \(qt\). The shift length has exponent
\((2k-z)/3\), between \(.225\) and \(.227\) up to endpoint
rounding. In (C34) the loss over \(T\) on this triple is exactly
that length up to subpowers, since \(X^{2/3}/J=Q/X^{1/3}\).
A lower bound for the signed sum over the nonzero differences,
including the other Ramanujan and conductor divisors, is still
needed. The estimates do not prove (C26), (C14), or the lower
constant 42.

**Finite checks.** From the repository root run
`python3 research/arithmetic/check_sixth_exchanged.py`
with Python 3.12.3, standard library only. The
[checker](check_sixth_exchanged.py) uses integer Ramanujan sums
to test vanishing at all primitive roots through sums of squared
moduli. The internal run passed 4,096 cases of (C30) for
\(n,f\le64\), 98 conductor projections for \(q=5,8,9,12,15\),
17,069 transfers for \(c\le18\), and 41,030 complete Fourier
identities underlying (C35) for \(c=1,\ldots,10,12\), including
both signs. For (C40) there were 10,120 fibre checks on the same
five unit groups, over all residues of the product and shift, unit
numerators and divisors \(h>1\) of \(q\). There were 6,898 centered
transform checks of (C42)–(C43) for \(1\le r_0\le12\),
\(1\le m_0\le 2r_0\) prime to \(r_0\) and \(1\le i,-j\le r_0\).
These tests check finite algebra only.

## 11. The lift average and the short shift

We can eliminate the lift for the **whole** of (C27). Work before
the ternary transform (33) in §8, so the Ramanujan divisors in
(C36) are still together. After Poisson in an original divisor the
reciprocity phase cancels exactly. Only the zero Fourier mode in
the lifted modulus survives. Its value is a signed discrepancy.

Fix an \(X,Q\) block. Let \(\mathcal H\) be any set of conductors
excluding 1, for example the retained part of one \(H\)-band in (C27).
Start with this part of (C19). Its full polar term vanishes by
orthogonality. Open \(v=n_1n_2n_3\) and use smooth dyadic partitions
with \(n_i\asymp L_i\), selecting a longest scale \(L_3\) by relabelling.
Put \(N=n_1n_2\) and let \(W(t,u)\) denote \(F_q(Nt,u)\) with the
three cuts included. Write \(\widehat W(\xi,u)\) for its Fourier
transform in \(t\), extended by zero, with negative phase.
This \(N\) plays the role of the frequency product in (C36).

**Proposition LiftAverage.** For one divisor dyad the contribution is
\[
 \sum_q\frac1q\sum_{n_1,n_2}\sum_{\substack{u\ge1\\(u,q)=1}}
 \sum_{s\ne0}\widehat W(s/q,u)\,\Pi_{\mathcal H}(q;N,u,s),       \tag{C39}
\]
where the factor is zero unless \(g=(N,q)=(s,q)\), and otherwise,
with \(r=q/g\), is
\[
 \Pi_{\mathcal H}=
 \frac1{2\varphi(r)}
 \sum_{\substack{h\mid r\\h\in\mathcal H}}
 \sum_{d\mid h}\mu(h/d)\varphi(d)
 \sum_{\varepsilon=\pm1}
  1_{(N/g)u\equiv\varepsilon(s/g)\bmod d}.                       \tag{C40}
\]
The effective shift length is \(Q/L_3\ll Q/X^{1/3}\) up to
subpowers, for every lift length \(J\ge1\).

**Proof.** Denote the full lift \(fc\) by \(c_0\). As in (C22) use
all \(c_0\) prime to \(q\) with weight \(\Lambda_J(c_0/q)\) and
projector \(\bar\chi(c_0u)/\varphi(q)\). The phase at \(t\) is
\[
              e_{c_0}(\bar q Nt)e(-Nt/(qc_0)),
              \qquad e_c(x)=e(x/c).
\]
Poisson in \(t\) gives the frequencies \(i\equiv-\bar q N\bmod c_0\)
at the arguments
\[
       i/c_0+N/(qc_0)=s/q,\qquad qi+N=c_0s .
\]
This is the elimination \(qt-N=c_0s\) with the corresponding signed
product. For each \(s\) the only condition is \(c_0s\equiv N\bmod q\).
Dropping the small phase earlier would leave a dependence on \(c_0\)
in the transform.

Apply Poisson in \(c_0\) on each allowed unit class \(b\bmod q\).
For every \(J\ge1\),
\[
 \sum_{j\in\mathbb Z}\Lambda_J(b/q+j)
     =\sum_{k\in\mathbb Z}\widehat\Lambda_J(k)e(kb/q)=1.
\]
Indeed the defining periodization is identically one, so the Fourier
coefficients are \(1_{k=0}\). This identity for the full lift does
not assert such vanishing on a single \(f\) or Ramanujan divisor.

The allowed units exist precisely under the stated gcd condition.
They are the lifts of \((N/g)\overline{(s/g)}\bmod r\). Summing
\(\bar\chi(bu)\) along this fibre kills every conductor not dividing
\(r\). Otherwise the fibre size is \(\varphi(q)/\varphi(r)\).
Primitive even orthogonality gives (C40), including moduli 1 and 2
in the inner sum. At \(s=0\) the fibre is empty or the whole group,
so contributes zero. The effective length follows by integration by
parts with the scaled derivative bounds of §8. All Fourier series
here converge absolutely. \(\square\)

For \(g=1\) and all even nonprincipal characters the factor is
\(\tfrac12\sum_\pm 1_{Nu\equiv\pm s\bmod q}-1/\varphi(q)\)
when \(s\) is a unit. Thus a mean-zero input in the lifted variable
does not kill its zero mode on the constrained progression.
In particular, changing \(J\) leaves exactly the same short shifts.
The following estimate exploits the subtraction, including at
composite moduli.

## 12. Cancellation from either modulus

For (C14) we can pool **all** nonprincipal conductors in (C39).
Reinstating the small ones costs a power saving by (C21) in the
original blocks. The principal remainder costs \(O_*(A)\) by §8.
These comparisons are made before cutting the divisor variables.
They preserve the original coalesced pole. We do not apply a cut
from one expansion to individual summands of another.

In (C19) replace the complete variable by \(yu\) with \(y\) a unit.
The character on \(u\) cancels. Impose \((u,q)=1\) by
\(\sum_{b\mid(u,q)}\mu(b)\), and put \(u=bw\). Use smooth dyads
on the four positive integers \(w,n_1,n_2,n_3\), of product
\(\asymp QT/b\). Take the two shortest lengths \(B_1,B_2\).
For their integer product \(p\) put \(g=(p,q/b)\), \(p=gm_0\),
\(q=bgr_0\), so \((m_0,r_0)=1\). The other two lengths are \(U,V\).
On any fixed \(b,g\) and dyads put
\[
 R_0=Q/(bg),\qquad M_0=B_1B_2/g,\qquad
 I=R_0/U,\quad K=R_0/V,\quad P_0=IK\asymp R_0 M_0/T .           \tag{C41}
\]
Here \(R_0,M_0\) refer only to integer sizes. Both are below \(T\)
by fixed powers, since \(Q\) is by §7 and \(M_0\ll\sqrt{TR_0/g}\).

Write \(W_2\) for the original cut weight in the two remaining
integers regarded as real variables, with \(u=bw\). Keep the mark
and all partition factors. For a conductor set as in §11 put
\[
 {\cal K}_{r,\mathcal H}(a)=
 \frac1{\varphi(r)}\sum_{\substack{\chi\bmod r,\ \chi(-1)=1\\
                             {\rm cond}(\chi)\in\mathcal H}}
      \sum_{z\bmod r}^*\bar\chi(z)e_r(az).
\]
The exact sum on these pieces is
\[
 \sum_{q=bgr_0}\ \sum_{\substack{\text{chosen pair of product }gm_0\\
                                 (m_0,r_0)=1}}
 \frac{\mu(b)}{qr_0}
 \sum_{ij\ne0}\widehat W_2(i/r_0,j/r_0)
             {\cal K}_{r_0,\mathcal H}(ij\bar m_0).             \tag{C42}
\]
Only characters descending to \(r_0\) survive the average over \(y\).
In the remaining two variables \(x,z\) the complete transform of
\(e_{r_0}(-ym_0xz)\) with added terms \(ix+jz\) is
\(r_0 e_{r_0}(ij\overline{ym_0})\) by summing \(x\) first. Invert
the unit \(y\) to obtain the displayed kernel. Both axes vanish.
For the choice \(w,n_1\) the first of the two Poisson steps,
in \(n_3\), is exactly the short-shift calculation of (C39)
with the unit restriction expanded earlier. In general (C39) and
(C42) agree after summing the associated pieces.

From here take all nonprincipal conductors. Split
\[
 k=(ij,r_0),\quad l=(ij,m_0),\quad
 r_0=kr,\quad m_0=lm,\quad ij=kl a .
\]
We have \((k,l)=(r,l)=(m,k)=(r,m)=(a,rm)=1\). Conversely these
conditions suffice. Reduction of units from \(r_0\) to \(r\) gives
\[
 {\cal K}_{r_0,\mathcal H}(ij\bar m_0)=
        \cos(2\pi a\bar m/r)-\mu(r)/\varphi(r).                 \tag{C43}
\]
Use the singleton convention at modulus 1. Set
\[
          R=R_0/k,\quad M=M_0/l,\quad P=P_0/(kl)\asymp RM/T .
\]
The effective bounds \(|i|\ll_* I,\ |j|\ll_* K\) follow by
integration by parts, so \(P\gg T^{-\nu}\) on nonempty pieces
after a truncation with arbitrarily small \(\nu>0\). As usual
one can shrink the truncation exponent to absorb constant multiples
of it in the allowed loss.

**Proposition TwoModuli.** At fixed \(b,g,k,l\) the part of (C42)
with (C43) costs
\[
       \ll_* \frac{\sqrt T\min(M,R)+M+R}{bgkl}.               \tag{C44}
\]
Consequently one may remove all pieces with
\(\min(M,R)\le T^{1/2-\delta}\), for any fixed \(\delta>0\),
at a power saving over \(T\) on (C10) or (C13). On a smooth
frequency dyad \(|ij|\asymp \rho P_0\) the numerator in (C44)
can be sharpened to \(\sqrt{\rho T}\min(M,R)+\rho(M+R)\).

**Proof.** After extraction of \(1/(bgklP)\), the weights have
bounded scaled derivatives up to subpowers and arbitrary decay in
\(|i|/I,|j|/K\), since \(UV/(qr_0)\asymp1/(bgP_0)\). We detail
the separation because the estimate uses smoothness on **both**
sides of the reciprocal fraction.

* Write \(q=d e\) in (C7). The three products \(de,\ p,\ |ij|\)
  have fixed divisors \(bgk,\ gl,\ kl\), respectively. For any
  such \(D\mid xy\) split \(D=D_1D_2\) by \(D_1=(D,x)\).
  Write \(x=D_1x',y=D_2y'\) and require \((x',D_2)=1\).
  Thus \(r,m,|a|\) are each a product of two variables with
  individual fixed coprimality exclusions. The remaining cross
  conditions are exactly \((m,r)=1,\ (a,mr)=1\).
* For \(d=D_1d'\) in the first split expand
  \(\varphi(d)/d=(\varphi(D_1)/D_1)
      \sum_{j_0\mid d',\ (j_0,D_1)=1}\mu(j_0)/j_0\).
  This extra multiple restriction shortens the corresponding
  smooth length on dividing by \(j_0\), at harmonic total cost.
  If that factor is inverted, \(j_0\) must be a unit and is a
  fixed multiplier.
* Cut the remaining variables into smooth dyads, keeping each
  frequency sign separate. The products of the paired lengths
  are \(O(R),O(M),O_*(P)\), before the extra multiple restriction.
  There are only logarithmically many scales. Fourier inversion
  in their logarithms separates the smooth weight with rapid
  decay in all parameters. Indeed on the scaled compact boxes
  the derivative bounds above hold also in the marked factors
  and in the two chosen integers. Use smooth outer cutoffs equal
  to one there. Differentiating a separated factor costs only
  polynomial growth in the Fourier parameters. Divisor choices
  for fixed labels cost subpowers.

Consider one orientation, fixing \(r\). Expand the exponential in
(C43) in multiplicative characters on units modulo \(r\).
The principal coefficient is \(\mu(r)/\varphi(r)\), exactly the
subtracted term. For a character induced from conductor \(h\mid r\)
the coefficient has modulus at most \(\sqrt h/\varphi(r)\).
In fact the complete Gauss sum is the primitive one times
\(\mu(r/h)\chi_0(r/h)\), up to conjugation, by excluding nonunits
as in (C20). The cosine just averages two signs.

For a smooth dyad of length \(D'\) and \(h>1\) use
\[
 \sum_{\chi\bmod h}^{\rm prim}
       \left|\sum_n W_0(n/D')\chi(n)\right|^4\ll_* h(D')^2 .     \tag{C45}
\]
For \(D'\le\sqrt h\), include all characters and count equal products
modulo \(h\) by orthogonality. Products have divisor multiplicity
and boundedly many representatives in each class. For \(D'>\sqrt h\)
use primitive character Poisson, with factor \(D'/\sqrt h\) in
modulus and dual length \(h/D'\). The zero term is absent. The
short estimate still holds with subpower loss up to
\(T^\nu\sqrt h\) by counting the extra representatives, and rapid
decay handles the tails. Choose \(\nu\) sufficiently small for
the allowed loss. Fixed coprimality exclusions follow by Möbius
inversion and the triangle inequality in fourth norm, since only
divisor-many shorter sums occur. This includes the exclusions at
primes of \(r\) outside \(h\).

To impose \((a,m)=1\) expand over \(j_1\mid(a,m)\) with weight
\(\mu(j_1)\). Allocate \(j_1\) within each pair as above. The
product of the four remaining lengths is at most \(O_*(MP/j_1^2)\).
Any newly introduced fixed exclusions remain individual after the
division, or give an empty sum. Hölder and (C45) now bound the
character contribution at fixed \(r,h,j_1\), before normalization, by
\[
        \ll_* \frac{h^{3/2}}{r}\frac{\sqrt{MP}}{j_1}
        \ll_* \frac{\sqrt{RMP}}{j_1}.
\]
Sum over \(j_1\) harmonically and over \(h\mid r\). At most
\(O_*(R)\) marked pairs occur. On inserting \(1/(bgklP)\) this
gives \(O_*(\sqrt T R/(bgkl))\).

For the other orientation use
\(e_r(a\bar m)=e_m(-a\bar r)e(a/(mr))\).
The last factor has bounded scaled derivatives on our boxes
since \(|a|/(mr)\ll_*1/T\). Repeat the argument fixing \(m\),
now imposing \((a,r)=1\) by inversion. Allocate \(j_1\mid r\)
before applying \(j_0\mid d'\), using the least common multiple
for overlapping restrictions. The length product is at most
\(O_*(RP/j_1^2)\), without charging any further saving for \(j_0\).
This gives
\(O_*(\sqrt T M/(bgkl))\) for the nonprincipal part.
The old and new means cost at most \(O_*((M+R)/(bgkl))\):
their sizes are \(O_*(1/R+1/M)\) on the units and there are
\(O_*(RMP)\) terms before normalization. This proves (C44).
All labels are polynomially bounded, so the four harmonic sums
and the smooth partitions preserve the power saving. On a
frequency dyad use \(\rho P\) for the product of frequency
lengths in the norms and counts, while the prefactor stays
\(1/(bgklP)\). This gives the stated refinement. \(\square\)

For example, on (C10) if the shortest **original** divisor has
length \(\le T^{.16}\), the two shortest among the four variables
have product of lengths at most \(O(T^{.16} A/b)\). Hence
\(M\ll T^{.496}/(bgl)\). Also \(R\ll T^{.672}\), and (C44)
costs \(O_*(T^{.996})\) even after summing these labels. This
is cancellation in the pooled arithmetic sum. It need not hold
for a single Ramanujan divisor of the transformed sum or for
a single shift.

## 13. Testing the Kloosterman-fraction bounds

There is a further cut even when **both** sizes in (C44) are above
the square root. In this section let \(D=\max(M,R), E=\min(M,R)\).
We use [Pascadi v1, Theorem 4.7, (4.11), pp. 41–42](sources/pascadi-kloosterman-fractions-2611.34917v1.pdf)
with multiplier \(1\) or \(-1\), \(\theta=7/64\), dyadic lengths
\(D,E,P\) and free amplifier \(L'\ge1\). The theorem allows arbitrary
complex sequences. Here \(P\) names the length of the numerator
of the fraction. Work with \(E\ge T^{.48}\), as smaller sizes
are already covered by (C44).

The Ramanujan part is negligible as above. Group the three pairs
of variables into coefficients on \(m,r,|a|\), with the smooth
separations in §12. Impose \((a,mr)=1\) by Möbius divisors
\(j_1\mid(a,m),\ j_2\mid(a,r)\). Only coprime \(j_1,j_2\) occur
because \((m,r)=1\) is part of the fraction sum. The three
coefficient norms have product
\(O_*(\sqrt{MRP}/(j_1j_2))\) by divisor multiplicity and support
on multiples of \(j_1,j_2,j_1j_2\), respectively. The harmonic
sums are harmless. Smaller dyads of \(|a|\) use the bound at the
upper length since (4.11) is increasing in that length before
normalization. A bounded dyad including 1 uses the interval
\((1/2,1]\). The two orientations are allowed, or one may
reciprocate as above. We have \(|a|/(mr)\ll_*1/T\).

Including the factor \(1/(bgklP)\), the exponential contribution
is at most \(O_*(T\sqrt{\mathcal D}/(bgkl))\), where
\[
 \begin{split}
 \mathcal D={}&\frac{P^3}{DE}+\frac{DP}{EL'}
       +\frac{\sqrt D\,P^2}{E\sqrt{L'}}
       +\frac{P^{3/2}}{(L')^{3/2}}\\
     &+\frac{P^2\sqrt E}{D}(L')^2
       \left(1+\frac{P D^3}{E^3(L')^8}\right)^{1/8}
       \left(1+\frac{D^3}{E^2(L')^7}\right)^\theta .             \tag{C46}
 \end{split}
\]
The bound follows by multiplying the bracket of (4.11) by
\(P/(DE)\). Use \(P\asymp DE/T\) throughout, allowing subpowers
for the truncation.

**Corollary NearSquareRoot.** For any fixed \(\beta<207/389\) the
pieces with \(D\le T^\beta\) save a power over \(T\) in the pool.

Indeed take \(L'=T^\gamma\max(1,D^2/T)\) with \(\gamma>0\) small.
Since \(P\gg T^{-\nu}\), also \(D^2/T\gg T^{-\nu}\), so using
\(T^\gamma D^2/T\) in the calculation loses at most \(T^{O(\nu)}\).
The first four terms are bounded up to such losses by
\[
    P^2/T,\quad T^{-\gamma},\quad
    D^{3/2}E/T^{3/2},\quad T^{-3\gamma/2}.
\]
The first parenthesis on the second line of (C46) is bounded
up to \(T^{O(\nu)}\), since \(PD^3/E^3\asymp (D^2/T)(D/E)^2\)
and \(D/E\ll T^\nu D^2/T\). The last line is therefore
\[
 \ll T^{2\gamma+O(\nu)}
       \frac{D^5E^{5/2}}{T^4}
              \left(1+\frac{T^7}{D^{11}E^2}\right)^\theta .
\]
This majorant increases in each length. At \(D=E=T^\beta\)
the exponent apart from losses is
\(15\beta/2-4+\theta\max(0,7-13\beta)\), negative in the stated
range. Choose \(\gamma\), then \(\nu\) and the other losses
sufficiently small. This proves the corollary.

### What the test cannot remove

In the dense norm calculation, even just the second term and the
last line of (C46) require \(L'>DP/E\) and
\((L')^2<D/(\sqrt E P^2)\) with power margins. Thus
\[
           DP^4<E^{3/2},\qquad D^5E^{5/2}<T^4                 \tag{C47}
\]
are necessary up to subpowers. Since \(DE\gg T^{1-\nu}\),
one needs \(D<T^{3/5}\) with a power margin. In particular this
direct use cannot cover \(b=g=k=l=1\) throughout the surviving
fifth cell, where \(R=Q>T^{121/192}\). These are limitations of
the bound with the indicated norms, not lower bounds on the sum.

On the balanced original divisor triple of (C10) the two shortest
factors have lengths \(A,X^{1/3}\). With all four labels 1,
\[
 R=Q,\quad M=A X^{1/3},\quad I=K=Q/X^{1/3},\quad P=(Q/X^{1/3})^2 .
\]
Thus \(D=M\) has exponent between .779 and .782 and \(P\)
between .450 and .454, up to rounding. The short trilinear
Theorem 1.2 requires \(P\ll D^{1/14}\), which fails. The bilinear
Theorem 1.1 at fixed numerator allows \(|a|\ll D^{4/3}\), which
holds, but even its balanced saving \(D^{1/12}\) is much smaller
than \(P\). Zero padding to the longer of two unequal lengths
can only worsen this comparison. The unrestricted test (C47)
also fails. The original single shift had length \(Q/X^{1/3}\);
the second Poisson step introduces a second frequency of that
same length here.

For a precise residual version choose, for instance,
\(\delta=1/100,\ \beta=53/100\). Partition the two nonzero
frequencies smoothly into dyads and take \(\rho\) as in §12.
Denote by \({\cal B}_{\rm rem}\) the real sum (C42) with the
cosine in (C43) and all the original signs and weights, retaining only
\[
       \sqrt\rho\,\min(M,R)>T^{1/2-\delta},\qquad
       \max(M,R)>T^\beta .                                      \tag{C48}
\]
The mean in (C43) costs \(O_*((M+R)/(bgkl))\) as above, even
without the two cuts. The frequency truncation has \(\rho\ll T^\nu\)
with \(\nu\) arbitrarily small. Apply (C44) first, then (C46)
on the remaining dyads. Its bound at the upper lengths holds also
on each smaller dyad.
Hence \(\Re\Sigma_{\psi_\epsilon}(0)={\cal B}_{\rm rem}
+O_\epsilon(T^{1-c_\epsilon})\) for some \(c_\epsilon>0\)
on each fixed window. This uses §8 for the principal
remainder and §§11–13 for the rest. It is an alternative reduction
of the same pooled sign as (C38). Cuts from the two formulae
cannot be intersected termwise. The remaining obligation is (C14)
with this signed sum in its numerator. In particular the balanced
range above is still present. Neither the sign nor the lower
constant 42 follows from these estimates.

## 14. The six variables under reciprocity

Changing which variables undergo Poisson summation gives more
symmetry than reordering a fixed tuple of six integers. We describe
both operations. Then §15 realizes the entire group on one arithmetic
sum at the precision of (C14). Section 16 tests positivity.

Write \(C_Q(t)=\cos(2\pi t/Q)-c_Q(t)/\varphi(Q)\). Before any
dyads put \(v=n_1n_2n_3,\ q=de,\ t=\lambda_v,\ x=\lambda_d,\
y=\lambda_e,\ f(t,x,y)=\rho(t)m(t,x+y,x)\) with the mark of (C7).
Exactly,
\[
\begin{split}
 \Re\Sigma_\psi(0)
  ={}&\sum_{d,e,u,n_1,n_2,n_3\ge1}
   \frac{\varphi(d)}{dq}1_{(u,q)=1}
   f(t,x,y)\Phi(2\pi uv/(qT)) C_q(uv)+\mathcal P_{\rm rem},\\
 \mathcal P_{\rm rem}
  ={}&\sum_q\frac1q\sum_{u\ge1,\ (u,q)=1}
  \left[\sum_v d_3(v)\frac{c_q(v)}{\varphi(q)}F_q(v,u)
                 -\mathcal P_0(q;F_q(\cdot,u))\right].           \tag{C49}
\end{split}
\]
Here \(F_q\) is summed over the partitions of §8. The unit condition
gives \(c_q(uv)=c_q(v)\). The last summand is the **whole** common
residue of (6), taken once. The bracket saves a power after summation
by §8. Keep it unchanged in every formula below. Arithmetic means
introduced by changing a modulus are separate from that residue.

**Proposition SixSlotReciprocity.** Take as generators the choice of
any two numerator factors for double Poisson, exchange of the
remaining product with the modulus by additive reciprocity, inverse
double Poisson, and internal reorderings. On the smooth arguments the
complete leading family consists of \(S_6\) and its simultaneous
reflection, with the following arithmetic and error terms.

**Arithmetic labels.** First take finite smooth dyads, inserting
lower cutoffs equal to one on the positive integers and vanishing
below \(1/2\). Keep those cutoffs, including on the free variables
after the following divisions, and the original polynomial bounds
on all labels throughout a word. Expand the unit indicator in (C49) with
\(\mu(b),\ u=bw,\ b\mid q\). Set \(b_1=(d,b), b_2=b/b_1\),
\(d=b_1 d',e=b_2 e'\), so \((d',b_2)=1\). Use
\[
 \frac{\varphi(d)}d 1_{(d',b_2)=1}
 =\frac{\varphi(b_1)}{b_1}
 \sum_{\substack{j\mid d'\\(j,b_1)=1}}\frac{\mu(j)}j
 \sum_{h\mid(d',b_2)}\mu(h).
\]
Put \(d'=[j,h]D,\ e'=E\). Cancel \(b\) by \(C_{bQ}(bN)=C_Q(N)\).
The outer factor is \(\mu(b)\varphi(b_1)\mu(j)\mu(h)/(b b_1 j)\).
The inner summand is
\[
 \frac1Q C_Q(PXZ)\,W,\qquad
 Q=\ell DE,\quad P=c AB,\quad \ell=[j,h],\quad c=1.             \tag{C50}
\]
Here \(A,B,X,Z\) are the four integers \(w,n_1,n_2,n_3\) in
any order. Evaluate **every** old weight at
\(d=b_1\ell D,e=b_2 E,u=bw\) and the original divisor arguments.
This includes the dyads and the mark derivative. There are no other
unit restrictions. The two fixed multipliers \(\ell,c\) will exchange
roles. The sum of absolute outer factors on polynomial ranges is
\(T^{o(1)}\) by divisor bounds and two harmonic sums.

**One generator.** Fix the other four variables, write
\(G=(P,Q), R=Q/G, M=P/G\), and regard \(W=W(X,Z)\) as smooth of
compact support in the positive quadrant. With the negative Fourier
convention of §11,
\[
 \begin{split}
 \frac1Q\sum_{X,Z} W(X,Z) C_Q(PXZ)
 &=\frac1{GR^2}\sum_{ij\ne0}\widehat W(i/R,j/R) C_R(ij\bar M)\\
 &=\frac1P\sum_{X',Z'} W(QX'/P,QZ'/P)\, C_P(QX'Z')+\mathcal E,\\
 \mathcal E&=\frac1{GR^2}\sum_{ij\ne0}\widehat W(i/R,j/R)
     \left[\cos(\delta-\theta)-\cos\theta
              +\frac{c_M(ij)}{\varphi(M)}-\frac{c_R(ij)}{\varphi(R)}
     \right],                                                   \tag{C51}\\
 \delta&=2\pi ij/(MR),\qquad \theta=2\pi ij\bar R/M .
 \end{split}
\]
The complete transform is (C42) for all nonprincipal characters,
or follows by first summing \(X\bmod R\) and then averaging over
unit multipliers. Both axes vanish. Reciprocity gives the displayed
angle. Fourier scaling supplies \((P/Q)^2\) in the second transform.
This proves the identity even for modulus one.

In (C43) language take \(k=(ij,R),l=(ij,M)\).
Upon exchange the labels become \(l,k\), respectively. The reduced
arguments \(r=R/k,m=M/l,a=ij/(kl)\) obey exactly the coprimalities
of §12, and \(\delta=2\pi a/(mr)\). Both mean terms reduce by the
same rule as (C43). Thus one can sum the labels back **before**
choosing another Poisson pair. If frequency cuts are retained, apply
them as multipliers of \(\widehat W(i/R,j/R)\) on both sides of
the kernel identity, including in \(\mathcal E\). Inverse Poisson
then uses the scaled inverse transform of the cut weight on the
whole real plane. In general it no longer has the old support.
In particular (C48) is not a permutation-invariant restriction on
the six original integers.

For \(X,Z\) of scales \(U,V\), with bounded scaled derivatives and
\(PUV/Q\asymp T\), the error per fixed four integers is
\[
               \mathcal E\ll_* 1/Q+1/P+1/(GT).                 \tag{C52}
\]
Indeed the two Fourier lengths are \(R/U,R/V\), whose product
divided by \(MR\) is \(\asymp 1/T\). On any nonzero rectangle
\(0<|i|\le I,0<|j|\le J\), the sum of \((ij,h_0)\) is
\(\ll \tau(h_0)^2 IJ\), by allocating every divisor of \(h_0\)
between \(i,j\). Apply \(|c_{h_0}(ij)|\le(ij,h_0)\) and rapid
Fourier decay. This gives (C52) also for lengths below one.
Summing costs
\(O_*(AB/\ell+DE/c+ABDE/T)\) with products here denoting dyadic
sizes. Thus if both free products are below \(T\) by powers this
step saves a power. The estimate does not give that saving on an
arbitrary intermediate chart.

**Closure.** Put \(H=PXZ/Q\) and form the six positive slots
\[
                 (A,B,X,Z,H/D,H/E).                            \tag{C53}
\]
Their product is \((\ell/c)H^3\). The new numerator factors are
\(D,E,PX/Q,PZ/Q\) in the forward change of real variables, and
the denominator factors are \(A,B\). Both \(H\) and the window
are fixed. The slots become
\((D,E,H/Z,H/X,H/A,H/B)\), exactly reflection \(s\mapsto H/s\)
and a permutation, with \(\ell,c\) exchanged. To evaluate the new
weight, apply the **inverse** slot substitution and then the original
weight rule in (C50). The integer lattices in (C51) are summed anew.

To see completeness, track the two indices designated as denominator
through the permutations. They can move to any disjoint pair, with
all six slots reflected at each move. Any two intersecting pairs
have a common disjoint pair, and a partition into three pairs gives
an odd cycle. Hence either parity reaches every pair. Internal
reorderings finish any prescribed permutation. This gives all
\(2\cdot6!=1440\) formal substitutions and there can be no others
from these generators. For a finite word the exact result is its
last sum plus each (C51) error evaluated on the transported input
at that step, with the outer factors of (C50) and the single
remainder in (C49). \(\square\)

For comparison, fix the six **frequency-side** integers after the
splits of §12 and let \(a\) denote the signed numerator. On
\(N=mr\), the phase divided by \(2\pi\) is
\(a e_r/N\bmod 1\), where \(e_r\) is the idempotent equal to 1
at the prime powers of \(r\) and 0 at those of \(m\). All allowed
repartitions of the four denominator factors group them two and
two without splitting a common prime. Complement replaces \(e_r\)
by \(1-e_r\). Distinct noncomplementary partitions of prime powers
have neither identical phases nor the reciprocal relation, since
\(a\) is a unit. Even allowing numerator reassignments, a relabeling
valid on **all** pairwise coprime inputs must keep the numerator
pair for an identity with the original correction \(a/N\).
Indeed the reduced phase denominator is \(r\), and the complementary
phase has reduced denominator \(m\). Test on six distinct primes.
Once the phase denominator is fixed, let one of its primes
vary. Equality modulo that denominator for all such primes forces
the two rational ratios of the remaining products to agree
(up to the allowed sign). Unique factorization fixes their slots.
Thus universal fixed-tuple relabelings for equality or reciprocity
are just the three within-pair swaps and exchange of the two lower
products (16 choices, ignoring signs). Accidental coincidences
are possible. For an arbitrary relabeling of a sum all arithmetic
indicators must be pulled back along with the weight.

## 15. A nonnegative smooth weight for the entire sign test

There is a way to remove **all** the marking derivatives, unit
restrictions and totient factors together. One must change the
normalization by two logarithms. The reason is that freeing the
numerator integrates the mark once in each divisor variable.

For real \(F(\alpha,p)\) smooth and compactly supported, require
\(p=(x,y,z)\in(0,1)^3,\ x+y<1\) throughout its support. Write
\(\alpha=(\lambda_{n_1},\lambda_{n_2},\lambda_{n_3})\),
\(t=\sum\alpha_i,\ x=\lambda_d,\ y=\lambda_e,\ z=t-x-y\).
Define
\[
 \begin{split}
 S_T[F]&=\sum_{d,e,u,n_1,n_2,n_3\ge1}
       \frac1{de}\Phi(2\pi uv/(deT))\,C_{de}(uv)\,F(\alpha,p),\\
 F^\natural(s)&=F((s_1,s_2,s_3),(1-s_4,1-s_5,1-s_6)).
                                                               \tag{C54}
 \end{split}
\]
In particular \(u\) is **unrestricted**. On the window
\(\lambda_u=1-z+O(1/L)\). The argument in (C54) uses \(1-z\)
exactly for the sixth slot.

**Theorem UnrestrictedPairing.** On each selected scale and window,
\[
       \frac{9!\,2\pi S_T[F]}{a_3 TL^9 I_\Phi}
                        =D_T(F^\natural)+o(1).                 \tag{C55}
\]
Consequently any permutation and simultaneous reflection of the six
slots gives the same normalized sum up to \(o(1)\) if the resulting
test also satisfies the support conditions. It suffices that the two
slot tests agree after the symmetry on the trace hyperplane, by
Wang (2). There is no condition on intermediate modulus sizes.

**Proof.** We give the proof for \(F(\alpha,p)=a(\alpha)B(p)\)
and justify smooth superposition below. Write
\(B_t(x,y)=B(x,y,t-x-y)\). On the support, with \(v\asymp X\)
and \(de\asymp Q\), both \(Q<T\) and \(Q<X\) hold by powers and
\(X\ll T^{2-\delta}\) for some \(\delta>0\).

*The cosine.* Its normalized contribution without \(9!\) is
\(\Re\langle P_a,P_B\rangle_T+o(1)\). Indeed the second cubic
has indices \(d,e,k\). For fixed \(v,d,e\), apply Poisson on the
multiples \(de\,k\) with spacing \(de\). This is the first transform
[OKAF (26)](sources/oneill-kirkby-sixth-moment.pdf), with test
\(B_{\lambda_{de\,k}}(x,y)\), all integer frequencies \(u\), and
factor \(1/(de)\). Fourier inversion gives
\(2\pi e(-uv/(de))B_t(x,y)\Phi(2\pi uv/(deT))\).
Only \(u>0\) occurs. The error before normalization on a block
is \(\ll_\eta T^\eta(X/T+Q)\) as in §4. In detail the Taylor
error per frequency before the spacing factor is
\(O_\eta(T^{-1+\eta}(1+|u|X/(QT))^{-3})\), and there are
\(O_\eta(XQ T^\eta)\) divisor tuples. One may insert a trace
plateau enclosing the second support with the same strict margins,
by rapid decay away from the diagonal.

*The mean and its exact pole.* Separate \(a\) into exponentials
\(e^{-\mathbf u\cdot\alpha}\) with imaginary shifts. On the relevant
trace range these give \(b_{\mathbf u}(v)\) as in (6). In the
Ramanujan part put \(b=(u,de),\ de=bq,\ u=bw\). Now \((w,q)=1\)
and \(c_{bq}(bwv)/\varphi(bq)=c_q(v)/\varphi(q)\). The new mark is
\[
 \begin{split}
 B^\dagger(q;t)
 &=L^{-2}\sum_{b\ge1}\frac1b\sum_{de=bq} B_t(\lambda_d,\lambda_e)\\
 &=\sum_{\ell de=q}\frac{\mu(\ell)}{\ell}
       \sum_{i,j\ge1}\frac{B_t(\lambda_{\ell di},\lambda_{\ell ej})}
                            {ij L^2}.                          \tag{C56}
 \end{split}
\]
For a given final pair \(D,E\) with \(q\mid DE\), the common
weight is \(q/(DE L^2)\) times
\(\sum_{\ell de=q,\ \ell d\mid D,\ \ell e\mid E}\mu(\ell)=1\).
At a prime of exponent \(j_0\) in \(q\), the first count splits
\(j_0\) within the two valuation bounds. The subtracted count
splits \(j_0-1\) with both bounds reduced by one, counting exactly
the adjacent pairs of possible splits in the first interval.
This proves the formula including prime powers.

Put \(Y_{qw}(v)=B^\dagger(q;\lambda_v)\Phi(2\pi wv/(qT))\).
Before multiplication by \(2\pi\), the exact mean equals
\[
 L^2\sum_{q\ge1}\frac1q\sum_{w\ge1,\ (w,q)=1}
 \left(\mathcal P_{\mathbf u}(q;Y_{qw})+
 \frac1{\varphi(q)}\sum_{\beta\bmod q}^*
                    E_{\mathbf u}(\beta,q;Y_{qw})\right).      \tag{C57}
\]
In particular there is no individual residue selection at coincident
shifts. This is the mean of a **new sum**. The principal remainder
of (C49) has not been substituted for it.

Here is a direct uniform estimate of the error in (C57). On moving
the Mellin line to \(1/2\), the Dirichlet series of
\(b_{\mathbf u}(v)c_q(v)/\varphi(q)\) is a product of the three
shifted zetas times a factor \(\ll_\eta q^{-1/2+\eta}\) there.
For \(p^j\Vert q\) the local coefficient multiplier at valuation
\(i\) is 0 for \(i<j-1\), \(-1/(p-1)\) for \(i=j-1\) and 1
thereafter. The local series on the new line therefore costs
\(O((j+1)^2p^{-j/2})\), also after removing the three zeta factors.
The crossed poles are precisely those in (C57) by Lemma 34.
All fixed trace derivatives of \(B^\dagger\) are
\(O(D_0(q))\), \(D_0(q)=\sum_{\ell de=q}1/\ell\), by (C56).
Rapid Mellin decay and polynomial growth of zeta now give a cost
on \(q\asymp Q'\), including \(L^2\), of
\[
 \ll_\eta (1+|\mathbf u|)^C T^{1+\eta}\sqrt{Q'/X}.
\]
Indeed there are \(O(Q'T/X)\) positive \(w\) per modulus and the
Mellin transform costs \(O_*(\sqrt X)\). Since \(Q'\le O(Q)\)
this saves a power.

*The limiting pole.* Define
\[
 G_t(s_1,s_2)=\int_{s_1}^\infty\!\int_{s_2}^\infty
                      B_t(v_1,v_2)\,dv_2\,dv_1 .
\]
Harmonic summation twice in (C56) and translation by
\(\lambda_\ell\) give
\[
 B^\dagger(q;t)=\sum_{\ell de=q}\frac{\mu(\ell)}\ell
            G_t(\lambda_d,\lambda_q-\lambda_d)
    +O\left(L^{-1}\sum_{\ell de=q}\ell^{-1/2}\right).           \tag{C58}
\]
For each variable use \(\sum_{n\le T^a}1/n=La+O(1)\) for \(a\ge0\)
and partial summation. In the first argument the translation costs \(O(\log(\ell)/L)\).
In the second, \(\lambda_q-\lambda_d=\lambda_{\ell e}\) already.
Keep \(q\le T\) throughout since (C56) vanishes above that and
the main term in (C58) does too. The error in the normalized polar integral is \(O(1/L)\) for
fixed shifts by the harmonic square bound in the
[lower-bound proof](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#what-remains).

There is one boundary to check before using (23). Write
\(k=\lambda_q\). For \(k<t-1-\xi\) there are no positive \(w\)
for large \(T\). For \(|k-t+1|\le\xi\) the normalized integral
is \(O_{\mathbf u}(\xi)\), since the count is \(O(qT/v)\)
even at length one. Indeed (6) bounds it by a constant times
\[
 L^{-4}\sum_{q\le T}\frac{D_0(q)^2}q
            \int_{|t-1-\lambda_q|\le\xi}dt .
\]
Above the strip the unit count has main
\(\varphi(q)T I_\Phi/(2\pi v)\) and error \(O_\Phi(\tau(q))\),
saving a power at fixed \(\xi\). Thus the limit uses \(k>t-1\).
Also \(k<t\) with a margin on the support of \(G_t\).
The four-entry limit OKAF Lemma 28 (23) applies up to the
nonnegative coordinate faces by smooth cutoffs and domination.
Indeed its positive majorant with \(|\mu|\) and shifts zero has
the same four zeta factors, since the local change starts at
\(O(p^{-2})\) in the weighted series. The same Fourier inversion
as for (23) gives a constant times Lebesgue measure on the four
entries, hence no mass on a face. This also justifies smoothing
the strip and then letting \(\xi\downarrow0\).

For distinct imaginary shifts integrate out the free entry as in
OKAF Lemma 37. With row margin \(R_1\) and first column margin
\(s\), its length is
\(\int_0^{k/2}1_{x<s,R_1<k-x}\,dx\), where both margins must lie
in the interval. Integrating \(s\) gives the function
\[
             J_t(x,y)=\int_x^y G_t(s,x+y-s)\,ds,\qquad y=k-x .
\]
The remaining row integral and the three residues give the
alternating extension of \(h_a(x,y,t-k)\) by OKAF (30).
Consequently the normalized pole (with \(2\pi\), without \(9!\))
is in the limit
\[
 \int_{\Omega} h_a(x,y,z)
          [J_t(x,y)-J_t(x,z)+J_t(y,z)]\,dx\,dy\,dz ,
             \qquad t=x+y+z.                                   \tag{C59}
\]
Here \(x<y\) before folding, and \(0<t-k<1\) is exactly the
restriction checked above. The bracket equals \(h_B\).
Indeed take \(\Psi(t,k,x)=-\int_0^x G_t(s,k-s)ds\) as in (C7).
Then \(V\psi=\partial_1\partial_2 G_t=B_t\) at fixed trace.
At each interior ordered triple one can multiply \(\psi\) by a
compact cutoff equal to one near the entire cube between its
extreme coordinates. This preserves the profile at that triple
and all six values in (C3). Its alternant is the bracket.

The estimates extend to collisions and smooth superpositions.
For the normalized polar integral they cost at most a polynomial
in the imaginary shifts. To see this in (6), apply the one-variable maximum
principle on
\(\mathbf u+z(1,2,3)\), choosing \(1<|z|<10\) away from the
three moduli of the collision points. On that circle the two
zetas are \(O(L(1+|\mathbf u|)^C)\) each and divisor and power
factors change by bounded multiples. This last argument uses
holomorphy of the total residue and the explicit meromorphic
identity (6) continued over bounded real shifts. The same bound
on a neighborhood gives equicontinuity, so the limiting formula
extends to collisions. The physical estimate uses the smooth
seminorm bound of Wang §5 and A.1. Thus Fourier inversion in
\(\alpha\) against rapidly decreasing coefficients is justified,
also with a smooth compact \(p\)-dependent amplitude \(B\), since
only finitely many of its derivatives entered the bounds. For
complex exponentials take the real linear combinations giving
real symbols. Subtraction and Wang (3) prove (C55). \(\square\)

**Corollary PositiveWeight.** Choose any nonnegative partition
\(w_i\) as in §6 and put
\[
 F_+(\alpha,p)=3G_3(\alpha)\chi_\epsilon(t)\omega(p)w_3(p),
       \qquad t=\sum p_i .
\]
Then for **every** admissible marking in (C13), even a different
one, at fixed cutoff,
\[
 \frac{2\pi\Re\Sigma_{\psi_\epsilon}(0)}{a_3 TL^7 I_\Phi}
   =\frac{2\pi S_T[F_+]}{a_3 TL^9 I_\Phi}+o(1)
   =\|P_{G_3\sin\theta_\epsilon}\|_T^2
                      -\int_\Omega\chi_\epsilon h_1^2+o(1).     \tag{C60}
\]
The trace function in the last symbol is evaluated at the sum of
its arguments. On the arithmetic support \(G_3=1\).
Thus the **same** open sign (C14) can be tested on (C54) with
nonnegative smooth weights, retaining the centered cosine.

Indeed the support margin for \(F_+\) is that of (C13).
Symmetrizing the last triple gives \(G_3\chi_\epsilon\omega\)
exactly. In \(D_T\), insert \(G_3\) on the last triple and remove
\(\omega\) by (C5), as in §6. Apply (C55) and the pairing in §6.
Move one sine to the first triple by the trace relation and use
Wang (3). The positive square therefore has a subtraction of main
order. In the **original** marked pairing the coalesced polar limit
is \(\int_\Omega\chi_\epsilon\omega h_1^2\) by (C3), (C8).
It is the defect, not the two terms separately, that allows removal
of \(\omega\).

There is also local independence of the choice of mark. Multiply
(C13) by any fixed symmetric smooth function of \(p\) and take the
difference for two partitions of unity. Its alternant vanishes,
so (C3) kills the polar limit and the symmetrized cubic symbol.
The latter gives a zero polynomial by relabeling its three factors.
Hence (C8) gives \(o(TL^7)\) for the difference of the remainders.
The derivative in (C7) acts on the entire modified test. This
argument permits a symmetric shape localization, not a cut on an
individual Fourier coefficient. On (C10) even the finite mark is
fixed. Where \(\chi_\epsilon=\omega=w_3=1\) locally, it is
\[
        m(t,x+y,x)=\{2(z-x)(z-y)-(x-y)^2\}/4 .                  \tag{C61}
\]
It is strictly positive on (C10). The conclusion about the leading
pool transfers to (C48) by §13, with the height limit first.
\(\square\)

## 16. Testing the symmetric component

There are three distinct positivity questions. Does the group
average kill the marked smooth factor? Does the arithmetic kernel
become positive semidefinite on two-factor inputs after summing
frequencies? Is the sum nonnegative to leading order on its one
prescribed input? The following tests separate the last question
from the first two.

**The smooth factor.** In (C53) take all labels one and use logs
to base \(H\), so the sum of the six coordinates is 3. In the
height limit the three arguments of the mark are the complements
of the two denominator slots and the slot occupied by \(u\).
Take the uniform average over permutations and reflection of
the mark alone. At either of
\[
       (X,1-X),\qquad X_+=(.45,.45,.45),\quad X_-=(.35,.50,.50),
\]
the multiset is reflection invariant. Both are cubic diagonals
at trace 1.35. Take \(0<\epsilon<.01\). For \(X_+\) the only
nonzero contributions come from permutations of \((.45,.45,.55)\)
with the largest last. They are positive by (C61). Equal triples
have zero derivative. For \(X_-\) only \((.35,.50,.50)\) and its
permutations can contribute. With one of the tied maxima last,
equivariance forces \(w_3=1/2\), and \(\Delta=0\) kills its derivative
term. The mark is \(-(.15)^2/8\). The other orders give zero.
Triples of trace \(3/2\) are outside the cutoff. The inequalities
persist on neighborhoods at fixed cutoff, also for the original
base \(T\) on the window by smoothness. Thus the group average
neither annihilates this factor nor gives a positive semidefinite
cubic kernel. This test alone leaves out the arithmetic weights.

**The original summands.** There is also an exact reindexing test.
Before Möbius inversion write \(H=uv/q\) and use rational slots
\((n_1,n_2,n_3,u,H/d,H/e)\) with product \(H^3\). Sum over positive
rational slots and \(H\), giving zero weight unless the first four
slots and \(H/s_5,H/s_6\) are positive integers and
\((s_4,(H/s_5)(H/s_6))=1\). On this support substitute the six
integers in the full weight in (C49). The centered factor depends
only on \(H\), being
\(\cos(2\pi H)-\mu(\operatorname{den}H)/\varphi(\operatorname{den}H)\).
Thus an orbit sum uses the same centered factor throughout. For
integral \(H\) it vanishes. Otherwise no slot and its reflection
can both be integers, so only permutations within the two groups
are admissible. This explains why the change of lattice by Poisson
in (C51) matters.

For instance take \(B=2^j\) tending to infinity,
\(d=B^7,e=B^{10},n_i=u=B^{10}+l\) with \(l\) odd,
and \(T=2\pi H/t_0\) for \(\Phi(t_0)>0\). The denominator is
\(B^{17}\), the mean vanishes, and both totient ratios are \(1/2\).
The limiting marked triple is \((.35,.50,.50)\) up to the order
of its first two entries. Its limiting derivative is strictly
negative as above. Modulo one,
\[
                    H\equiv 4l^3/B^7+l^4/B^{17}.
\]
For \(l=1\) the cosine tends to 1, and for an odd integer nearest
\(B^{7/3}/2\) it tends to \(-1\). Thus even summing each entire
rational orbit permits either sign with the actual weights.

**Proposition BalancedSigns.** Form the matrix indexed by ordered
pairs of positive integers, with row \((d,e)\), column \((u,n_1)\)
and entry the sum over \(n_2,n_3\) of the centered summand in
(C49) for (C13). Symmetrize by transposition. For every fixed
\(0<\epsilon<.01\), every admissible marking and every window as
in §6, this matrix has zero diagonal and has off-diagonal entries
of both signs at every sufficiently large height. This holds also

* after averaging the two orders inside each pair,
* on the (C48) part with \(w,n_1\) the selected pair, indexed by
  \((u,n_1)=(bw,n_1)\) before expanding the unit condition,
* for the entire unrestricted sum (C54) with \(F_+\), even after
  averaging over all four numerator roles.

In particular the symmetric kernels are indefinite. This includes the selected scales.

**Proof.** When \(q=un_1\), the centered factor is zero. In (C42)
each allowed \(b\) then has \(g=q/b,\ r_0=1\), giving no retained
piece in (C48). We construct entries where both orientations have
the **same** sign after summing all frequencies.

Fix \(t_0\) with \(\Phi(t_0)>0\). For any large \(T\), let \(s\)
be a nearest multiple of 6 to \((T t_0/(18\pi))^{1/20}\), choose
\(\beta=0,1\), and put
\[
 \begin{split}
 Y&=3s^7+1+\beta\,3s^4/4,\qquad K=3s^4,\\
 (d,e)&=(Y-2s^2,Y+2s^2),\qquad (u,n_1)=(Y-s^2,Y+s^2),\\
 q&=de,\qquad p=un_1=q+K,\qquad U=q/K,\qquad U'=p/K=U+1,\\
 t_s&=2\pi pq/(K^2 T)\longrightarrow t_0.                     \tag{C62}
 \end{split}
\]
Here \(pq/K^2\sim9s^{20}\).
We have \(Y\equiv1\bmod 3s\), hence \((q,p)=1\) and the unit
restrictions in both directions hold. Also
\[
 U\equiv 1/K+\beta/2-4/3\pmod 1,\qquad
          \cos(2\pi U)\longrightarrow
           \begin{cases}-1/2&\beta=0,\\1/2&\beta=1.\end{cases}
\]
Indeed \(3s^7\) and \((3s^4/4)^2\) are multiples of \(K\).
The four individual lengths have exponent .35, both products
have exponent .70 and \(U,U'\) have exponent .50. In the forward
direction the cosine on integers \(X=n_2,Z=n_3\) is
\(\cos(2\pi XZ/U)\). In reverse it is \(\cos(2\pi XZ/U')\).
The respective windows are \(\Phi(t_s XZ/U^2)\) and
\(\Phi(t_s XZ/(U')^2)\).

For clarity, let \(W(X,Z)\) include the window and the smooth
mark, keeping \(\varphi(d)/d\) outside. Then
\[
 \sum_{X,Z\ge1} W(X,Z)\cos(2\pi XZ/U)
             =U W(U,U)\cos(2\pi U)+O(1).                      \tag{C63}
\]
The same calculation applies to \(F_+\) and to the reverse entry.
Here are details covering even the elongated boxes. Insert smooth
cutoffs equal to one on the positive integers and zero below
\(1/2\). On a dyad of lengths \(B,C\) with \(BC\asymp U^2\),
ordinary Poisson gives phases \(XZ/U-iX-jZ\). In scaled coordinates
the gradient divided by \(U\) can be small only when
\(iB/U,jC/U\) are positive and comparable to one and \(ij\) is
close to \(XZ/U^2\). This ratio stays in a compact subinterval
of \((1/2,2)\). Thus only \(i=j=1\) at \(X=Z=U\) is stationary.
Away from a fixed small scaled neighborhood of this point, repeated
integration by parts bounds the integrals by
\(O_N(BC(U+|i|B+|j|C)^{-N})\), since all scaled derivatives of
the amplitude are bounded and the phase has second derivatives
\(O(U)\). These bounds sum with arbitrary saving. Near the point
put \(X=U(1+\xi), Z=U(1+\eta)\). The phase is \(U(\xi\eta-1)\).
For a compact smooth amplitude \(A\), integration against
\(e(U\xi\eta)\) gives \(A(0,0)/U+O(U^{-2})\) by Fourier inversion
in \(\eta\) and the mean value theorem in \(\xi\) with rapid
Fourier decay. This gives (C63).

The Ramanujan mean before the factor \(1/q\) is
\(O_*(U^2/q)=o(U)\) by the rectangle count of §14. At the stationary
point the triple tends to \((.35,.35,.65)\), with trace 1.35,
so (C61) gives \(W(U,U)\to .045\Phi(t_0)>0\).
The totient factor is positive. Both orderings and the reverse
direction have the same limits for the smooth factors.
For \(F_+\) the last coordinate can also tend to .50 if the role
of \(u\) is played by a transformed variable. Both triples have
strict largest last and \(F_+=3\) there. Thus averaging all numerator
roles in (C54) preserves the signs.

Finally consider the selected sector in (C48). Here \(b=g=1\)
is forced by coprimality. On a neighborhood of the stationary point
the two selected variables are strictly shortest by powers, so the
sum of the corresponding physical dyad weights equals one there.
The proof of (C63) is unchanged. For either orientation the Fourier
length product is \(\asymp T^{.40}\). On removing the common
factor \(BC/q^2\asymp T^{-.40}\) of §12 on a dyad of lengths \(B,C\), the main size in
(C63) including \(1/q\) is \(\asymp T^{.20}\).
At fixed \(k\mid q,l\mid p\), a frequency dyad has
\(O_*(\rho T^{.40}/(kl))\) pairs by divisor multiplicity.
Failure of the first cut requires
\(\max(k,l)\gg\sqrt\rho\,T^{.21}\), hence costs
\(O_*(T^{.19})\). Failure of the second requires both labels
\(\gg T^{.17}\), costing \(O_*(T^{.06})\). Only divisor-many
labels occur. The removed Fourier mean costs
\(O_*(T^{.40}/q)\) by the same rectangle count. The tails allow
arbitrary saving. These strict margins leave both signs intact.

A real symmetric matrix with zero diagonal and a nonzero entry
has a negative two-by-two principal determinant. This proves the
claimed obstruction to a sum of squares valid on free pair vectors.
\(\square\)

**What is still missing.** Even on the level of slot tests, imposing
all the symmetries of (C55) and positivity of the physical sixth
moment allows the wrong sign. Use the
[middle-third model](SIXTH_ZETA_MOMENT_POSITIVITY.md#3-what-the-support-and-projection-tests-allow)
\(P=F_1-F_{1/3}\) from Theorem ShellMoments. Its physical-minus-model
defect is \(-F_{1/3}\), in the convention of §3 here. It satisfies
the permutation, reflection, support, trace and projection tests.
The value it assigns to the left side of (C60), multiplied by \(9!\),
is
\[
  -9!\int_{D_{1/3}\Omega}\chi_\epsilon h_1^2
               \ \longrightarrow\ -7/6561 .
\]
Indeed the middle third lies on the plateau of \(\omega\), and
reflection halves (C2) in the limit. This is a comparison model,
with no assertion that its values arise from the arithmetic sums.

The explicit negative entries even rule out nonnegativity on every
nonnegative pair vector by taking the sum of the two coordinate
vectors. They give no lower or upper sign for the all-ones vector.
In (C54) the remaining question is whether, **summed with exactly
\(F_+\)**, the cosine falls short of its Ramanujan mean by at most
\(o(TL^9)\) in the iterated one-sided sense of (C14). A further
argument must control interactions between different pairs or exploit
an additional property of this particular input. Neither the lower
constant 42 nor an improvement of the numerical lower bound follows
from the transformations above.

**Internal checks.** From the repository root run
`python3 research/arithmetic/check_sixth_exchanged.py`.
With Python 3.12.3 the integer checks include 46,656 instances of
the phase and mean reductions for \(1\le P,Q\le24,\ |i|,|j|\le4\),
the closure of the 1,440 slot substitutions, 32,768 divisor
multiplicities in (C56) for \(1\le D,E,q\le32\), and the gcd and
phase congruence in (C62) for both choices at the first 100
positive multiples of 6. For §§17–19 the same command checks
(C65) in all 24,556 cases with \(1\le p,q\le24\), coprime
\(1\le a,b\le8\) and \(bp\ne aq\), the determinant in (C69)
at all 729 integer triples in \([-4,4]^3\), and the normalized
mass 1 below trace one by expanding the two determinants.
These checks do not test the analytic limits, stationary phase
errors or the pooled sign.

## 17. Averaging over different pairs near a rational slope

The entries in (C62) have \(p/q\) close to 1. We can discard a
whole family of such entries, even after taking absolute values
**between** entries. The saving comes from varying the pair along an
integer line. The modulus for orthogonality on that line is the
reduced distance numerator, which can be much smaller than either
product.

On a smooth dyad of (C54) use any two numerator factors for
\(p\asymp P\), and write \(q=de\asymp Q\). Write \(X,Z\) for the
two remaining integers of sizes \(U,W\), with \(PUW/Q\asymp T\).
For a fixed choice of the four factors of \(p,q\) let
\[
 E_{p,q}=\frac1q\sum_{X,Z} W_0(X,Z) C_q(pXZ)
\]
include the original smooth weight, window and dyads. The notation
suppresses the individual factors, which are still summed separately.
All scaled derivatives of \(W_0\) are bounded at fixed test. As before
\(\ll_*\) allows \(T^\nu\) for every fixed \(\nu>0\).

**Proposition RationalSlopes.** Suppose \(PQ\ge T\), \(Q\le T\).
Fix \(\eta>0\), \(B,R\ge1\) with \(BP\le T^{1-\eta}\),
\(BR\le Q\), \(R\le BP\). For \(b\asymp B\), positive \(a\)
with \((a,b)=1\), sum over all four factors with
\(0<|bp-aq|\asymp R\). Then
\[
                 \sum_{a,b}\sum |E_{p,q}|
                         \ll_* BR\sqrt{PT/Q}.                  \tag{C64}
\]
The exact lines \(bp=aq\) cost \(O_A(T^{-A})\) for every \(A\)
under the same bound on \(BP\). In particular one may remove the
union of these dyads with \(BR\le T^{-\eta}\sqrt{TQ/P}\) from
(C60) with a power saving, assigning multiple hits arbitrarily.
The choice of numerator pair is fixed on each physical dyad.

**Proof.** Write \(t=bp-aq\ne0\), choose \(a'\) with
\(aa'=1+bk\) and set \(h=(q+a't)/b\). Then
\[
        p=ah-kt,\qquad q=bh-a't,\qquad g=(p,q)=(h,t).
\]
Fix \(b,t,a\) and \(g\mid t\). Write \(m=p/g,\ n=q/g,\ l=h/g,\ s=t/g\).
The variable \(l\) lies in an interval of length \(O(Q/(bg))\),
with \((l,s)=1\). This length bound dominates \(|s|\) up to constants.
There are \(O_*(1)\) representations per \(l\). Put
\[
      H=\frac{PQ}{Tg^2}\asymp\frac{n^2}{UW},\qquad
      D=\frac{R^2 T}{PQ}\asymp\frac{s^2}{H}.
\]

We use the following elementary estimate in both ranges. If a
frequency rectangle \(0<|i|\le I,\ 0<|j|\le J\) has \(IJ\ll |s|\),
then the root mean square over residues of
\(\sum_{ij\ne0} c_{ij}e(vij/s)\) is \(\ll_*\sqrt{IJ}\) for
bounded coefficients on that rectangle. Indeed the products have
divisor multiplicity and \(O(1)\) representatives per residue.
The same upper bound with a subpower loss holds for a rectangle
enlarged by small powers, with the enlargement exponents taken
arbitrarily small. For \(v=l\) or \(\bar l\), Cauchy–Schwarz and
completion to periods thus bound the sum of absolute values over
our interval by \(\ll_* Q\sqrt{IJ}/(bg)\). This remains true for
coefficients depending on the four factors through a bounded smooth
amplitude in the two scaled frequencies, uniformly in those factors.
Insert slightly larger smooth cutoffs and expand in Fourier series
in those two variables. Each mode has a summable uniform bound and
the remaining dependence on the four factors is outside the frequency
sum. Dyadic subdivisions, signs and divisor multiplicities cost
subpowers.

If \(H\le |s|\), use the first transform of (C51) with \(P,Q\)
there replaced by the integers \(p,q\). The prefactor after scaling
is \(\asymp1/(gH)\), and the lengths are \(\asymp n/U,n/W\)
up to rapidly decreasing tails. The exact reciprocal identity is
\[
            \frac{\bar m}{n}\equiv
               -\frac{\bar l}{s}+\frac b{ns}\pmod1 .            \tag{C65}
\]
Indeed \(s\bar m-b=jn\) for an integer \(j\), and
\(\bar m l-a'\) is divisible by \(n\) since \(a'm=l+kn\).
Thus \(jl+1=s(\bar m l-a')/n\). This proof needs no inverse
of \(b\) modulo \(s\). The correction has scaled size
\(O(bP/(T|t|))\), so it preserves the derivative bounds.
The frequency mean costs \(\ll_*1/Q\) per entry by the rectangle
gcd estimate in §14. The root mean square bound for the exponential
has scale \(1/(g\sqrt H)=\sqrt{T/(PQ)}\), which covers this cost.

If \(H>|s|\), use Poisson summation modulo \(b\) on the original
exponential, writing \(p/q=a/b+t/(bq)\). This gives
\[
 \frac1{bq}\sum_{i,j}e(-a'ij/b)
    \iint W_0(X,Z)e\left(\frac{tXZ}{bq}-\frac{iX+jZ}{b}\right)dX\,dZ .
\]
The absolute oscillation parameter \(\Lambda=|t|UW/(bq)\)
is \(\gg T^\eta\). The saddle is \(X=qj/t,\ Z=qi/t\), of phase
\(-qij/(bt)\). Together the two phases give \(e(-lij/s)\).
Up to arbitrary savings the lengths are \(I\asymp RW/Q,\ J\asymp RU/Q\)
with both frequencies nonzero and \(IJ\asymp D\ll |s|\).
Indeed outside fixed enlarged ranges the scaled gradient dominates
\(\Lambda+|i|U/b+|j|W/b\), allowing repeated integration by parts.
Inside, after removing the saddle phase and translating to the saddle
in scaled coordinates, the integral is \(UW\) times an integral
against \(e(\pm\Lambda xy)\). It is \(O(UW/\Lambda)\), also after
scaled frequency derivatives, since these differentiate only the
translated smooth amplitude. Fourier inversion in one variable gives
the bound as in (C63). The prefactor is now \(O(1/R)\), so the
root mean square scale is again \(\sqrt{D}/R=\sqrt{T/(PQ)}\).
The original mean costs \(\ll_*gUW/Q^2\ll_*gT/(PQ)\) per entry
by the same gcd estimate, within this scale since \(H>1\).

In either case multiply the scale by \(Q/(bg)\), sum over \(g\mid t\)
and use \(a\ll BP/Q\). Summing over \(b,t\) proves (C64).
For \(t=0\) the reduced modulus is \(b\) and \(UW/b^2\gg T^\eta\)
since \(b\le q\). Both axes vanish in (C51) and one transform
length is power-small. This proves the assertion. \(\square\)

For \(P,Q\asymp T^{.70}\), the family with \(b=1\) extends to
\(|p-q|\le T^{.50-\eta}\) for small \(\eta>0\), including the
\(T^{.20}\) examples of §16. At \(BR\asymp Q\) the bound would
cost \(\sqrt{PQT}\), too large when \(PQ>T\) by a power.
Thus excision alone leaves a signed sum on other pairs. Restrictions
on the four factors of one entry cannot simply be intersected with
those of another choice of pair inside its \(X,Z\) sum.

## 18. Positive energy inside the middle third

There is a way to distinguish the actual arithmetic weights from the
deletion in §16. A determinant of three one-variable sums can be tested
using **pairwise** correlations. For this we use all common height
translations of the determinant. If it disappeared, three analytic
functions would be linearly dependent. A short Möbius polynomial lets
us test their independence by a Gram matrix using at most two long
factors on each side.

**Theorem MiddleEnergy.** In every nonempty open subset of
\[
          1/3<x<y<z<2/3,\qquad x+y+z<3/2
\]
there is a fixed nonzero nonnegative smooth compact mark \(\psi\)
such that, with \(f=V\psi\),
\[
                       \liminf_{T\to\infty}\|P_f\|_T^2>0.      \tag{C66}
\]
The lower bound can be taken independent of the fixed window of §6.
This includes (C10). On every selected scale each fixed old projection
as in [Fourier energy §2](SIXTH_ZETA_MOMENT_FOURIER_ENERGY.md#2-the-projection-and-the-denominator-range)
tends to zero on this cubic. For (C54) we have
\[
       \liminf_n\frac{2\pi S_T[f\otimes f]}{a_3 TL^9 I_\Phi}
                          >-\int_\Omega\psi^2 .               \tag{C67}
\]
Here the two arguments of \(f\otimes f\) are \(\alpha,p\).
The right side is exactly what complete middle-third deletion would
give. The strict improvement uses no shifted sixth-moment upper bound.

### The mark and its determinant

Choose a point \(c=(c_1,c_2,c_3)\) in the open set, no \(c_i=1/2\).
Use a small interval \(I\) about zero so that the closed translated
box is inside the set and the three intervals \(c_i+I\) are disjoint
and avoid \(1/2\). Choose \(0\le a\in C_c^\infty(I)\) nonzero. Put
\[
                    f(c+v)=-\Delta(v)\prod_{i=1}^3 a(v_i).
                                                               \tag{C68}
\]
It matters that the Vandermonde uses the **local** coordinates.

For the nonnegative primitive use the profile kernel of Wang v2
§2.1, translating all coordinates of \(I\) together into the unit
interval. The kernel and \(V\) are unchanged by this translation.
Define \(\Psi\) by duality on smooth tests \(b\),
\[
 \int \Psi(v)b(v)\,dv
    =\int_{p_1<p_2<p_3,\ p_i\in I}\Delta(p)\prod_i a(p_i)\, h_b(p)\,dp .
\]
This is a nonnegative measure supported in the cube of the closed
convex hull of \(\operatorname{supp}a\), since all profile inputs
lie between the extreme entries. Test with \(Vb\) and use (C3).
Unfolding the alternant gives
\(\int\Psi Vb=\int\Delta(v)\prod a(v_i)b(v)\,dv\), hence
\(V\Psi=-\Delta\prod a\). The measure has a smooth density. Indeed if a compactly
supported distribution has smooth derivative in a fixed nonzero
direction, integrate that derivative along the direction from
minus infinity to recover the distribution. Apply this successively
to the three factors of \(V\). Thus \(\psi(c+v)=\Psi(v)\) is the
required kind of mark and \(h_f=\psi\) on \(\Omega\).

Write \(s=1/2+it\), \(A_g=\sum g(\lambda_n)n^{-s}\) and
\[
       F_i(z)=\sum_n n^{-s} a(\lambda_n-c_i)e^{iz(\lambda_n-c_i)}.
\]
These are entire functions of \(z\). Expanding the determinant gives
\[
 \left|\det[F_i^{(r)}(z)]_{1\le i\le3,\ 0\le r\le2}\right|
                       = |P_f(t-z/L)|\qquad (z\in\mathbb R).    \tag{C69}
\]
Indeed each derivative supplies a power of \(i\) times a local
coordinate, and the common shift contributes only an additional
constant phase. It will suffice to bound the Gram matrix of
the three rows at finitely many real arguments from below on a set
of positive weighted measure.

### A short diagonal with Möbius weights

Here are details of the diagonal estimate used below. In each of two
products take factors of the form
\[
       \sum_{n\ge1} w_i(\lambda_n)\gamma_i(n)n^{-s+i j_i/L},
 \qquad
       (\gamma_i,\sigma_i)=(1,1)\ \text{or}\ (\mu,-1).
\]
The \(w_i\) are fixed smooth compact functions, possibly nonzero
at 0. Each product has sum of signs 3 and sum of upper support
endpoints strictly below 1. Use primed indices for the second
product. Multiply the first by the conjugate of the second, integrate
with \(\Phi(t/T)\), and divide by \(T I_\Phi L^9\). At fixed real
modulations the limit is
\[
 a_3\int \prod_i \widehat w_i(y_i)\prod_l\overline{\widehat w'_l(y'_l)}
   \prod_{i,l}
  \big(2+i(y_i-y'_l-j_i+j'_l)\big)^{-\sigma_i\sigma'_l}\,dy\,dy' .
                                                               \tag{C70}
\]
Use the convention \(w(x)=\int\widehat w(y)e^{-(1+iy)x}dy\).
Both products have length \(\le T^{1-\delta}\) for some \(\delta>0\).
The off-diagonal saves arbitrary powers by smoothness of the window
and the spacing of the logarithms. On the diagonal invert all the
weights. The Euler product converges absolutely for fixed \(T\).
The terms of first degree in \(1/p\) give the factors
\(\zeta(1+(2+i(y_i-y'_l-j_i+j'_l))/L)^{\sigma_i\sigma'_l}\).
After removing them the local factors are \(1+O(p^{-2})\) uniformly,
by the divisor bound for a fixed number of factors at each prime
power. In the limit each side has local generating series
\((1-X)^{-3}\), giving precisely \(a_3\) for the residual product.

The total exponent of the zeta factors is 9. Divide each zeta
by \(L\) before taking its signed power. For real \(u\),
\[
 |\zeta(1+(2+iu)/L)|/L\ll1,\qquad
 L/|\zeta(1+(2+iu)/L)|\ll (1+|u|)^2 .
\]
Use the Laurent expansion for \(|u|\le cL\) with small fixed \(c\),
and the absolute series for zeta and its reciprocal elsewhere.
This proves (C70) by Schwartz decay.

We will separate the factors in (C70) into groups by their modulation.
Write \(d_j,d'_j\) for the sums of signs in group \(j\) on the
two sides. The factors between distinct groups are bounded together
by a polynomial in the integration variables times
\[
                 \prod_{j\ne k}(1+|j-k|)^{-d_j d'_k}.          \tag{C71}
\]
Indeed one can first replace each base by \(2+i(k-j)\). The ratio
in either direction is bounded by \(1+|y_i-y'_l|\) and tends to
one at fixed integration variables as \(|j-k|\to\infty\).
In particular groups having charge zero on both sides decouple
as all distinct modulations separate. This argument concerns the
limiting integral, with the height limit taken first.

### Averaging the three rows

Let \(a_i(u)=a(u-c_i)\). Call a row lower or upper according as
\(c_i<1/2\) or \(c_i>1/2\). Put \(g_i(u)=a_i(u)\) for lower rows
and \(g_i(u)=a_i(1-u)\) for upper rows. All \(g_i\) have support
in \((0,\beta)\) for some \(\beta<1/2\). Take nonnegative real
smooth compact \(b,m\) equal to one near zero and vanishing above
\(\delta>0\), with \(2\beta+5\delta<1\). Put
\[
  B=A_b,\quad M_j=\sum_n\mu(n)m(\lambda_n)n^{-s+ij/L},\qquad
  A_{g,j}=A_{g(u)e^{iju}} .
\]
Use the probability measure \(\nu_T\) proportional to
\(\Phi(t/T)|B|^6dt\). Its normalizing mass divided by \(T I_\Phi L^9\)
tends to \(C_b>0\) by (C70). Indeed each of the nine reciprocal
linear factors there is a Laplace integral on the positive half-line.
Inversion gives \(a_3\) times the integral over nonnegative three
by three matrices of the product of \(b\) on the row and column
sums. The integrand is one near the origin. Ratios involving \(B\)
can be set to zero on its zero set.

For a real short symbol \(g\) supported in \((0,\beta)\), put
\(Y_g(j)=A_{g,j} M_j\). The expectation under \(\nu_T\) of
\(Y_g(j)\overline{Y_h(j)}\) tends, as \(T\to\infty\) followed
by \(j\to\infty\), to
\[
 {\cal I}(g,h)=\int_{x,y\ge0}
       (g'(x)m(y)-g(x)m'(y))(h'(x)m(y)-h(x)m'(y))\,dx\,dy .     \tag{C72}
\]
In fact the pair with signs \(+,-\) at \(j\) separates from the
three \(B\)'s by (C71), cancelling \(C_b\). For the remaining
integral, with Laplace variables \(u,v\) on the first side
and \(u',v'\) on the conjugated side, use
\[
 \frac{(u+v')(v+u')}{(u+u')(v+v')}
   =1+\frac{(u-v)(u'-v')}{(u+u')(v+v')}.
\]
The constant term vanishes since \(g(0)=h(0)=0\), and two Laplace
integrals give (C72). In particular \({\cal I}(g,g)>0\) for
\(g\ne0\) by taking \(y\) near zero.

The empirical averages over \(1\le j\le N\) of
\(Y_g(j)\overline{Y_h(j)}\) converge to (C72) in mean square in
the order \(T\to\infty\), then \(N\to\infty\). To see this,
expand the square. For \(j,k,|j-k|\) all tending to infinity,
the limiting joint moment factors by (C71) into the product of the
two limits. All limiting moments are bounded, also for \(j=k\)
where the merged group is still neutral. The pairs with any of
these three distances bounded have vanishing proportion. All the
diagonals used here satisfy \(3\delta+2(\beta+\delta)<1\).
The same variance argument works with any scalar coefficients of
modulus at most one multiplying the centered terms.

We describe the reflection needed for an upper row. For any fixed
smooth \(w\) compact in \((1/2,1)\), put \(w^*(u)=\overline{w(1-u)}\).
With \(\xi(t)=\exp(i(t-t\log(t/(2\pi))+\pi/4))\) we have
\[
    \mathbb E_{\nu_T}\left|
       \frac{A_w-\xi(t)\overline{A_{w^*}}}{B}\right|^2=o(1).
                                                               \tag{C73}
\]
Here and below the small \(\delta\) is chosen for the indicated
supports. For completeness, on a smooth dyad of length \(D\),
Poisson in \(n\) gives phases \(2\pi kn-t\log n\). Only positive
\(k\asymp T/D\) need be kept by integration by parts. The saddle
\(n=t/(2\pi k)\) gives the summand
\[
 \xi(t) k^{-1/2+it}
      w\left(1-\lambda_k+\log(t/(2\pi T))/L\right)
\]
with its dyad cutoff, and error \(O(\sqrt D\,T^{-3/2})\) per
frequency. Indeed after scaling, the positive second derivative
is comparable to \(T\) on the enlarged compact interval. Near the
saddle the signed square root of twice the phase difference divided
by \(T\) gives a smooth quadratic coordinate with bounded derivatives
and inverse derivatives. The quadratic integral has relative scale
\(T^{-1/2}\) and absolute error \(O(T^{-3/2})\) for a bounded smooth
amplitude, by Fourier inversion and \(|e^{iu}-1|\le |u|\).
Away from this neighborhood use integration by parts, also when
the saddle is outside the support. The summed error saves a power.
To remove the small shift of \(w\), write its difference as
\(L^{-1}\int_0^{\log(t/(2\pi T))}w'(1-\lambda_k+r/L)\,dr\).
Apply Cauchy–Schwarz on a fixed bounded \(r\)-interval. The short
diagonal of \(B^2 A_{\overline{w'(1-\cdot+r/L)}}\) is \(O(T I_\Phi L^9)\)
uniformly there by the proof of (C70), with support margins.
This proves (C73).

Consider the \(N\) rows indexed by \(j\) with three entries
\(M_j F_i(j)\). For fixed \(N\) we may replace these in probability
by
\[
   e^{-ijc_i}Y_{g_i}(j) \quad\text{or}\quad
   \xi(t)e^{ij(1-c_i)}\overline{A_{g_i,j}}\,M_j               \tag{C74}
\]
for a lower or upper column, respectively. Indeed (C73) applies
at each fixed \(j\) and \(B M_j\) is bounded in probability since
\(B^4 M_j\) has a short diagonal of order \(O_j(T I_\Phi L^9)\).

The Gram matrix of (C74) divided by \(N\) tends in mean square
to the positive diagonal \(\operatorname{diag}{\cal I}(g_i,g_i)\).
For two columns of the same type this follows from (C72) and
disjointness of their supports. For opposite types the cross entry,
up to conjugation and a common phase of modulus one, is an average
with unit scalar coefficients of
\[
                       A_{g_i,j} A_{g_l,j}|M_j|^2 .
\]
In its absolute square, for \(j\ne k\), the charges at \(0,j,k\)
are \((3,1,-1)\) on the first side and \((3,-1,1)\) on the second.
Thus (C71) bounds the limiting integral by \(O((1+|j-k|)^{-2})\).
The coincident terms are bounded by merging the groups. On either
side the length exponent is at most \(2\beta+5\delta\). This
proves the assertion including reflected rows such as in (C10).

### From pairwise information to a cubic

Fix \(N\) large so that with probability at least \(3/4\) for
all large heights the Gram matrix for \(M_j F_i(j)\), divided
by \(N\), dominates \(\lambda\,\mathrm{Id}\) for a fixed
\(\lambda>0\). By the fixed-\(j\) bounds choose \(K\) so that
\(\max_{1\le j\le N}|BM_j|\le K\) outside probability \(1/8\).
Thus the three functions \(H_i(z)=F_i(z)/B\) have evaluation Gram
matrix divided by \(N\) at least \(\lambda K^{-2}\mathrm{Id}\)
on their common good set.

These functions are bounded on \(|z|\le N+1\) by a fixed constant
outside probability \(1/8\). Indeed their second moments are bounded
on the disk of radius \(N+2\) by the diagonal for \(B^2 A_w\)
on lower rows and (C73) on upper rows. The estimates are uniform
on this disk since only fixed smooth seminorms enter. Integrate
over the disk and apply the submean inequality and Markov's
inequality. All choices of constants above can be made independently
of the fixed window, since the limiting short diagonals are, and
the onset of every estimate may depend on the window.

On this family of bounded triples with the Gram lower bound,
\[
                \int_{-1}^1 |\det[H_i^{(r)}(z)]|^2\,dz
\]
has a positive infimum. Otherwise take a locally uniformly converging
subsequence on the open disk of radius \(N+1\). Derivatives converge
on compact subsets and the limiting functions are linearly independent
by their evaluation Gram matrix. Their Wronskian cannot vanish
identically. Indeed by row operations take distinct increasing
orders of vanishing at zero. The first coefficient in the determinant
is the product of the three leading coefficients times the nonzero
Vandermonde of these orders. This contradicts zero integral.

The good set has probability at least \(1/2\). Averaging the last
display there, the factor \(|B|^6\) cancels. By (C69) we have
\[
  \int_{-1}^1\int\Phi(t/T)|P_f(t-z/L)|^2\,dt\,dz\gg T I_\Phi L^9 .
\]
Translating the window changes the integral by \(o(T I_\Phi L^9)\).
Indeed its change is \(O_\Phi(1/(TL))\), and the unweighted
integral of \(|P_f|^2\) on the padded interval is
\(O_\nu(T^{3/2+\nu})\). For the latter, majorize the interval by
a smooth window and sum its rapidly decreasing Fourier kernel in
each row, using polynomial length at most \(T^{3/2}\) and squared
coefficient sum \(O_\nu(T^\nu)\) by the divisor bound. This proves
(C66) for arbitrary large \(T\).

Finally the profile is supported in the deleted region of §1, so
Wang v2 Lemma 2.1 and §5.3 give zero limiting pairing with each
fixed old test. Since \(x+y<1\) with room, (C55) and Wang (3)
give (C67), with its entire mean subtraction. \(\square\)

### What remains of the sign question

This excludes the middle-third deletion as the physical limiting
tensor. It also excludes the [filtered shell example](SIXTH_ZETA_MOMENT_POSITIVITY.md#4-a-larger-deficit-with-genuine-remaining-moments).
Every retained face in that representation has width at least \(1/3\), so
both face restrictions of \(\psi\) vanish even before filtering.
For the marks above, the [parity projection (F13)](SIXTH_ZETA_MOMENT_FOURIER_ENERGY.md#4-a-coherent-phase-and-a-relative-lower-bound)
now has strictly positive lower energy against the central cubic
on the squared windows used there.

The sign in (C14) still concerns the specific weight \(F_+\).
Even on \(f\otimes f\), (C67) does not give a nonnegative defect.
For example \(F_1-(1-\alpha)F_{1/3}\), \(0<\alpha<1\), is a convex
combination of the full and deleted tensors. It has strictly positive
energy \(\alpha\int\psi^2\) in the normalization of (C66) for
every such test, yet gives \(-(1-\alpha)7/6561\) in the comparison
of §16. This illustrates the limit of qualitative positivity alone.
The estimate of §17 leaves the other slopes in the actual pool,
and the argument here does not bound the mixed product of this
central cubic with \(\zeta^3\) at zero shift.

## 19. Pooling every factorization of one integer

One can also put the different choices of pairs on a single integer
lattice. In this formula the symmetric component is an ordinary
divisor sum. A comparison with (C60) is essential because the
stationary phase calculation is for the **physical** term.

**Proposition ProductPool.** For \(H=N^{1/3}\) put
\[
  W_\epsilon(N)=\sum_{AB=N}d_3(A)d_3(B)\chi_\epsilon(\lambda_A),
 \qquad
  U_{\epsilon,T}=
   -\frac{2\pi}{\sqrt3\,a_3 T L^9 I_\Phi}
   \sum_N\frac{W_\epsilon(N)}{H}\Phi(2\pi H/T)\sin(6\pi H).
                                                               \tag{C75}
\]
For every admissible original marking, on the selected scales
at fixed cutoff,
\[
 \frac{2\pi\Re\Sigma_{\psi_\epsilon}(0)}{a_3TL^7 I_\Phi}
        = U_{\epsilon,T}-\int_\Omega\chi_\epsilon h_1^2+o(1).
                                                               \tag{C76}
\]
Thus (C14) is equivalent to
\(\liminf_{\epsilon\downarrow0}\liminf_n 9!\,U_{\epsilon,T}\ge20\)
on each scale and window.

**Proof.** By (C60), Wang (2)–(3) and trace preservation of the
profile, the physical term is
\(\Re\langle P_{\chi_\epsilon G_3},\zeta^3\rangle_T+o(1)\).
Here \(G_3\) is the common product plateau and \(\chi_\epsilon\)
is evaluated on the trace. Write
\(\overline{\zeta^3}=e^{6i\theta(t)}\zeta^3\)
and use Wang (1) on the last cube. For each product \(N\) the
remaining integral before the factor \(N^{-1/2}\) is
\[
  \int\Phi(t/T)e^{i(6\theta(t)-t\log N)}\,dt
   =2\pi\sqrt{H/3}\,\Phi(2\pi H/T)e^{-6\pi iH-i\pi/2}
      +O_\Phi(T^{-1/2})
\]
when \(2\pi H/T\) belongs to a fixed compact subinterval of
\((1,2)\) enclosing the window support in its interior. Indeed
Stirling gives \(6\theta(t)=3t\log(t/(2\pi))-3t-3\pi/4+O(1/t)\)
with the same error under scaled derivatives. The leading phase has
saddle \(2\pi H\), second derivative \(3/(2\pi H)\) there and
Gaussian phase \(+\pi/4\). Use the quadratic coordinate as in (C73).
Outside the enlarged interval integration by parts saves arbitrary
powers, enough for the finite plateau sums. On it all six plateau
factors equal one since each integer is at most \(N\ll T^3\).
The integrated error after summation is \(O(TL^5)\) since
\(\sum_{N\ll T^3}d_6(N)\ll T^3 L^5\) by five harmonic sums.
Taking real parts yields the negative sine in (C75).

Reflection gives \(9!\int_{r<3/2}h_1^2=21\). The portion \(r<1\)
contributes 1. In fact integration of \(\Delta^2\) on the positive
octant against \(e^{-r}\) gives
\(3!\det[(i+j)!]_{0\le i,j\le2}=24\) by determinant expansion.
Pass to the ordered simplex by dividing by \(3!\,9!\) using
homogeneity, and divide by four for \(h_1^2\).
Dominated convergence now gives the threshold. \(\square\)

Every permutation of the six integer factors preserves the sine
exactly. Equivalently, on each tuple one may replace the cutoff
by the average over the twenty choices of the first triple. The
resulting weights are nonnegative, so different factorizations
at fixed \(N\) cannot cancel a negative sine contribution. What is
needed here is a **signed bias across products** at order \(TL^9\)
with exactly the weight in (C75). Neither (C64) nor (C66) supplies
that bias. The lower constant 42 and the matching upper bound
remain open.
