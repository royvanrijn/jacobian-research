# The sixth zeta moment: a polynomial ceiling and a central arithmetic test

Use the normalization \(R(T)\), exact degree-19 value \(C_{19}\), selected
scales and chamber notation of the [lower-bound proof](SIXTH_ZETA_MOMENT_LOWER_BOUND.md).
There are three distinct conclusions.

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
height. The spectral savings on (C10) cover only a subregion.
Even a proof of (C14) would leave the upper bound in the
Conrey–Ghosh asymptotic to establish.
