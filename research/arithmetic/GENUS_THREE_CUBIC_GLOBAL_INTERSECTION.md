# A narrow Mestre obstruction and a certified global intersection problem

The geometrically simple exact \([6,6]\) target is supplied by
[HG16–HG17](GENUS_THREE_SIMPLE_SIX_SIX_TORSION.md). The remaining target here
is exact full torsion \((C_3)^3\). This note proves an obstruction to one
additional point in a rational Mestre chart, and constructs an explicit
coefficient family in which geometric simplicity and every torsion upper
bound required for that target already hold. Finding three independent
rational marked norm classes in that family remains open.
The [HG22 local certificates](GENUS_THREE_HG21_LOCAL_MARKED_SOLVABILITY.md)
now establish independent, nondegenerate marked solutions at 5, 13 and 17.
They also give a uniform marked statement on the explicit subfamily
with the stronger congruence \(f\equiv F_*\pmod {5^{46}}\). A global
rational marked solution is still required.

The norm equations and their rational one-row coordinates are
[HG18](GENUS_THREE_CUBIC_MARKED_NORMS.md). The local component-group and
torsion-lifting input is
[HG20](GENUS_THREE_LOCAL_COMPONENT_OBSTRUCTIONS.md), LC1–LC4. The
[checker](verify_genus_three_cubic_global_intersection.py) verifies the new
algebraic, elliptic and finite-field certificates below.

## HG21a. The circle-node chart has no rational point at infinity

Take rational numbers \(a,b,c\), pairwise distinct, with
\[
                  a+b+c=-1,\qquad a^2+b^2+c^2=3,
\]
and put \(m=abc\). The four constants \(1,a,b,c\), together with
\((\sqrt T,-\sqrt T)\), give the sextic
\[
\begin{split}
 p(X,T)&=(X^4-2X^2+(1-m)X+m)(X^2-T),\\
 g(X,T)&=X^2-(T+2)/3,\qquad r=g^3-p.
\end{split}
\]
This is the four-constant-root variant of the construction described in
[Levin–Yan–Wiljanen, Section 5](sources/levin-yan-wiljanen-large-three-rank.pdf).
It is outside the balanced affine obstruction HG15. Direct expansion gives
\[
\begin{split}
 r={}&(m-1)X^3+\left((T^2-2T+4)/3-m\right)X^2\\
     &+(1-m)TX+mT-(T+2)^3/27.                         \tag{1}
\end{split}
\]
Its discriminant is divisible by \((T-1)^2\), and the quotient has degree
seven, with leading coefficient \(4/729\). Thus removing this square
factor can give a genus-three curve; it does not ensure the required
torsion rank.

The projective cubic \(Y^3=r(X,T)\) has a rational point on its line at
infinity exactly when \(m-1\) is a rational cube. No flex property is
needed for this assertion.

**Proposition HG21a.** In the above distinct-constant circle chart,
\(m-1\) is never a rational cube. Consequently this chart has no such
additional rational point at infinity.

The cubic with roots \(a,b,c\) is
\[
                    Z^3+Z^2-Z-m,
\]
whose discriminant is \(-(m-1)(27m+5)\). If \(m-1=w^3\), distinctness
excludes \(w=0\): the case \(m=1\) factors as
\((Z+1)^2(Z-1)\). Since the cubic splits over \(\mathbb Q\), its
discriminant is a rational square \(d^2\). With \(V=d/w\),
\[
 V^2=-w(27w^3+32),\qquad
 x=-8/w,\qquad y=4V/w^2,
\]
give a rational point on
\[
                         E:y^2=x^3-432.                 \tag{2}
\]
The quartic in \((w,V)\) is squarefree and has genus one. Thus this
extra-point condition has a genus-one gate, before any rational-point
search on the original norm scheme.

The exact elliptic calculation with rank databases disabled gives
\[
                  E(\mathbb Q)=\{O,(12,36),(12,-36)\}.
\]
The two affine points force \(w=-2/3\). The required cubic then becomes
\(Z^3+Z^2-Z-19/27\), which is irreducible modulo 5 and hence over
\(\mathbb Q\). This contradicts its three rational roots and proves the
proposition. The rank-zero and complete torsion inputs in (2) are checked
with SageMath 10.9; they are internally executed computational inputs.

### Why the visible three sections do not prove three directions

For \((a,b,c)=(5/7,-11/7,-1/7)\), put
\[
          F_{\rm node}(T)=16\operatorname{disc}_X r/(T-1)^2.
\]
It is squarefree of degree seven, and
\(F_{\rm node}(1)=(663552/117649)^2\). Three explicit section inputs
\((A_i,B_i)\), retained in the checker, satisfy
\[
 B_i^2-F_{\rm node}=(T-1)A_i^3,\qquad
 \deg A_i=3,\quad\deg B_i=5,\quad B_i(1)=s:=663552/117649.
                                                               \tag{3}
\]
They also satisfy \(\gcd(A_i,(T-1)B_i)=1\), and each \(A_i\) is
squarefree. On \(y^2=F_{\rm node}\), let \(P_\pm=(1,\pm s)\), and
set \(h_i=(T-1)(y-B_i)\). Equation (3) and coprimality show
\[
             \operatorname{div}(h_i)
                 =3D_i+2P_++P_--12\infty                \tag{4}
\]
for rational effective degree-three divisors \(D_i\). At \(P_+\),
\(y-B_i\) has a simple zero because its norm has a simple zero at
\(T=1\); at \(P_-\) it is a unit. The remaining zero multiplicities
are three, and the pole order is twelve. This proves (4) directly.

A product \(\prod_i h_i^{e_i}\) has divisor divisible by three if and
only if \(e_1+e_2+e_3\equiv0\pmod3\). This is a two-dimensional space
of exponent vectors. Thus these three functions yield at most two
three-torsion directions. The assertion concerns their multiplicative
combinations; it is not an upper bound on the entire rational
three-torsion group. Neither this calculation nor HG21a excludes a
third class obtained by a different construction.

The specific comparison curve is now settled in
[HG23a–HG23b](GENUS_THREE_GLOBAL_MARKED_OBSTRUCTIONS.md): its exact
rational torsion is \(C_3^2\), its exact torsion over
\(\mathbb Q(\sqrt{-3})\) is \(C_3^3\), and none of its quadratic
twists has three rational three-torsion directions. This is a full
calculation for this fixed curve, beyond the visible-function
restriction above; it is not an exclusion of the whole circle chart
or of the coefficient family below.

## HG21b. A coefficient family with all upper certificates fixed

Write \(R_0=\{a/b\in\mathbb Q:\gcd(b,5\cdot13\cdot17)=1\}\), and set
\[
 M=269775390625=5^{13}\cdot13\cdot17,
\]
\[
\begin{split}
 H(x)={}&x^8+17089843738x^7+124265609308x^6+96695470106x^5\\
       &-95744725807x^4-1436544632x^3-83441992839x^2\\
       &+122197282125x+127999995500.
\end{split}
\]
For \(z_0,\ldots,z_7\in R_0\), define
\[
                    f_z(x)=H(x)+M\sum_{j=0}^7z_jx^j.      \tag{5}
\]

**Proposition HG21b.** Every curve \(C_z:y^2=f_z(x)\) is smooth of
genus three, its Jacobian is geometrically simple, and
\[
       J_z(\mathbb Q)_{\rm tors}\simeq(C_3)^r
                  \quad\text{for some }0\le r\le3.        \tag{6}
\]
Moreover \(J_z(\mathbb Q_5)[3^\infty]\simeq(C_3)^3\).
The proposition does not determine \(r\).

**The 5-adic certificate.** By construction,
\[
 H(x)\equiv F_*(x):=\prod_{i=0}^3((x-i)^2-5^{3(i+1)})\pmod{5^{13}}.
                                                               \tag{7}
\]
This entire coefficient tube preserves the model used in HG20. The four
monic factors \((x-i)^2\) modulo 5 are pairwise coprime. Unique Hensel
factorization therefore writes any \(f_z\) as \(\prod Q_i\) in
\(\mathbb Z_5[x]\), with monic quadratics
\[
 Q_i\equiv(x-i)^2-5^{n_i}\pmod{5^{13}},\qquad n_i=3(i+1).
\]
After completing the square, \(Q_i=(x-a_i)^2-\delta_i\), with
\(a_i\equiv i\pmod5\) and \(\delta_i\equiv5^{n_i}\pmod{5^{13}}\).
Since every \(n_i\le12\), \(v_5(\delta_i)=n_i\). The same unit-square
change at each node as in HG20 gives \(uv=-\delta_i\). Thus the stable
graph has two rational genus-zero vertices and four split edges of
thicknesses \(3,6,9,12\). The component group is \((3,3,150)\), and
the identity group is the split torus \(\mathbb G_m^3\). HG20's lifting
lemma proves the asserted exact local three-primary group. This
argument uses local quadratic factors; (5) imposes no rational
quadratic factorization over \(\mathbb Q\).

**The good reductions.** Define the monic octic
\[
 B(x)=x^8 F_{\rm node}(1+1/x)/F_{\rm node}(1).
\]
The denominator \(F_{\rm node}(1)=s^2\) is a rational square; this is an
isomorphism of smooth projective curves, with
\(T=1+1/x\) and \(y_B=x^4y_{\rm node}/s\). The checker verifies the
square, the transformation and the resulting coefficients. The CRT
choice of \(H\) gives \(H\equiv B\) at both 13 and 17. These
reductions are squarefree, and their Frobenius polynomials are

| Prime | Frobenius polynomial | Jacobian order |
|---|---|---:|
| 13 | \(X^6+3X^5+15X^4+25X^3+195X^2+507X+2197\) | 2943 |
| 17 | \(X^6+6X^5+15X^4-12X^3+255X^2+1734X+4913\) | 6912 |

Their order gcd is 27. In using the usual good-reduction torsion
bound, note also \(13\nmid6912\) and \(17\nmid2943\), which exclude
torsion at each reduction's own residue prime using the other prime.
Thus \(\#J_z(\mathbb Q)_{\rm tors}\mid27\). The exact local group at
5 excludes elements of order nine, proving (6).

The polynomial at 13 is irreducible, with middle coefficient prime to
13. Its root-ratio resultant, after removal of \((Z-1)^6\), is nonzero
at 1 and has no cyclotomic factor \(\Phi_m(Z)\) for any
\(2\le m\le2592\) with \(\varphi(m)\le36\). There are 71 such orders.
This is a complete cutoff: a ratio of two Frobenius roots has degree
at most 36, and \(\varphi(m)^2\ge m/2\). No ratio of distinct roots
is therefore a root of unity. Every positive power of a Frobenius
root retains degree six. By
[Howe–Zhu, Proposition 3(2)](sources/howe-zhu-absolutely-simple-0002205v1.pdf),
the reduction is absolutely simple. A proper geometric abelian factor
in characteristic zero would specialize, after a finite extension, to
a proper factor in this good reduction. This proves geometric
simplicity and the proposition.

## The remaining explicit marked intersection problem

For each \(i=1,2,3\), introduce eight rational coefficients for
\[
 \ell_i=x^2+L_{i1}x+L_{i0},\quad
 r_i=\sum_{j=0}^3 R_{ij}x^j,\quad
 k_i=x^2+K_{i1}x+K_{i0}.
\]
Use remainders modulo \(\ell_i^2\) to form
\[
 b_i=\operatorname{rem}(r_i^2),\quad
 a_i=\operatorname{rem}(r_i^3),\quad c_i=[x^2]b_i,
\]
\[
 \mathcal B_i=
 \frac{(a_i+c_i\ell_i^2 k_i)^2-b_i^3}{\ell_i^2}.            \tag{8}
\]
The numerator in (8) is divisible by \(\ell_i^2\) universally over
the integer coefficient ring. Moreover \(\deg\mathcal B_i=8\) and
\([x^8]\mathcal B_i=c_i^2\). The precise remaining equations are
\[
 [x^j]\mathcal B_i=c_i^2(H_j+Mz_j),
 \qquad i=1,2,3,\quad j=0,\ldots,7.                      \tag{9}
\]
They are 24 explicitly defined polynomial equations in 32 rational
variables, with \(z_j\in R_0\), \(c_i\ne0\), and the HG18 coprimality
conditions. The norm functions are recovered by
\[
 q_i=b_i/c_i,\qquad g_i=a_i/c_i+\ell_i^2k_i.
\]
Require their three HG18 divisor classes to have 27 distinct combinations
after reduction at 13, or equivalently verify independence directly by
an exact Jacobian calculation. Such a solution would have
\(J(\mathbb Q)_{\rm tors}=(C_3)^3\), with geometric simplicity and the
full torsion upper bound already supplied by HG21b.

The coefficient family (5) has rational points and the specified local
Jacobian torsion groups. Its original checker exhibits finite
three-torsion spans of size 27 at 13 and 17.
[HG22](GENUS_THREE_HG21_LOCAL_MARKED_SOLVABILITY.md) supplies the additional
marked solutions of (9), with independent isotropic classes and all
chart conditions, over \(\mathbb Q_5,\mathbb Q_{13},\mathbb Q_{17}\).
It also proves a uniform marked statement on a nonempty subfamily
with modulus \(5^{46}\cdot13\cdot17\). Marked solvability at other places
and a global rational marked point remain open. No local-to-global
implication for (9), or rationality or genus zero/one for a curve cut
out of (9), is asserted.

[HG23c](GENUS_THREE_GLOBAL_MARKED_OBSTRUCTIONS.md) also excludes
lines and conics through the original HG18 seed when all three
quadratic marks are fixed. Varying the marks or finding a curve of
higher degree remains possible. HG23e records a separate four-equation
third-norm problem; no global independent solution is asserted.

## Exact replay

```sh
sage -python research/arithmetic/verify_genus_three_cubic_global_intersection.py
```

The SageMath 10.9 internal replay checks the circle identities and
rank-zero genus-one gate, the retained visible-section norm identities,
the exact CRT coefficients, the two Frobenius polynomials and finite
three-torsion spans, direct point counts \((17,191,2165)\) over
\(\mathbb F_{13^n}\), the complete root-ratio cutoff, and universal
polynomial divisibility in (8). The Hensel, divisor and specialization
arguments are written proof steps above. Independent external replay,
formal verification and external mathematical review are not asserted.

The local graph theory, Hensel factorization and finite-field simplicity
criterion are classical inputs. The contribution here is the explicit
circle-chart obstruction and a coefficient region with all simplicity
and torsion upper certificates fixed, together with the remaining
polynomial intersection problem. It is not a new global maximal-torsion
construction, and no historical-priority claim is made. HG21a excludes
only the displayed extra-point route; it does not extend HG15 to all
Mestre constructions or exclude a hidden third torsion class.
