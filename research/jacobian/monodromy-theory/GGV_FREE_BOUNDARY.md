# Transport with a free boundary value in the cubic and quadratic chart

In the ruled family this calculation applies to \(P,Q\) of degrees
\(3,2\) in \(y\), hence to family parameter **one** in the [ruled chart](OREVKOV_TWENTY_ONE_RULINGS.md#the-branch-at-infinity). Here \(a\)
always means half the cubic coefficient in **minus** the Jacobian.
Use the [free boundary equations (R)](GGV_DIFFERENTIAL.md#free-boundary-values-and-the-triple-component)
with \(d=j+1\ge2\) and characteristic zero. In particular
\[
 -J=xy^4+2ay^3+ny^2+\ell y+k,\qquad
 b=u(0),\qquad \delta=b-a.
\]
A solution with \(k\ne0\) must pass two tests.

* At 3, for \(3\mid j\), a nonzero constant requires \(a\ne0\)
  and \(b\) close to **\(2a\)**. This also holds for \(j\equiv1\bmod3\)
  if \(n=0\).
* At 2, the odd coefficient identity and the outer transition test
  extend to arbitrary \(\delta\). With sufficiently small scaled
  \(a,b\), reaching full degree before the specified balance still
  forces \(d\equiv80\bmod96\). On that branch the odd reduction at
  balance is a single monomial and the odd norm is determined at
  every larger radius.

Neither result proves eventual vanishing. In fact the local residue
and arbitrarily many Taylor equations alone admit \(k\delta\ne0\)
in arbitrarily high degrees. The full [test (S)](GGV_DIFFERENTIAL.md#a-finite-scalar-test-at-all-four-offsets)
includes the global polynomial condition.

## One equation and its local limitations

Write \(D=x\,d/dx,\ v=u_2,\ w=u_3,\ r=A_2\), with subscripts for
coefficients. The equation, including the independent boundary value, is
\[
 \mathcal E=2A DA-3(A-u^2)(A-u^2+2au)
       +nx(A-3u^2)+3\ell x^2u-3kx^3=0.                         \tag{40}
\]
Here \(\deg A=2d,\ \deg u=d,\ u_1=0,\ A_0=b(b-2a),\ A_1=n\), and
\[
 \ell=4a\delta v+\tfrac23(a-2b)r,\qquad
 k=nr/3-2\delta\{b(2aw-A_3)-nv\}.                              \tag{41}
\]
These are exactly (3) after eliminating \(K\), with (R). The
necessary polynomial conditions follow directly from the split
differential. In the ruled chart, coprime leading faces suffice for
the pure endpoints by the order argument after (7) there. In detail,
a vanishing constant of either face would require the sum of the
two orders at zero to be five, forcing a common root. Thus no extra
nonvanishing at the endpoints is being assumed.

For a direct control take the [index-two pair](GGV_DIFFERENTIAL.md#the-boundary-conditions-in-a-ruled-chart).
It has
\[
 a=11,\quad b=3,\quad n=r=\ell=0,\quad
 u=3+x^3,\quad A=-57-2x^3+x^6/3,\quad k=1152.                    \tag{42}
\]
In particular \(nr/3\) misses the entire constant. The same jets
through degree three work for **any** \(u=3+x^3+O(x^4)\). Given
these jets, solve (40) successively for \(A_m,\ m\ge4\). Its multiplier
is
\[
 2b\{(b-2a)m+3a\}=6(33-19m)\ne0.
\]
This follows by varying \(A\) by \(x^m\) and retaining degree \(m\).
Thus the formal solution exists to all orders. For any \(d>3\) take
\(u=3+x^3+x^d\), retain \(A\) through \(2d-1\), and prescribe
\(A_{2d}=\alpha\) with \(3(\alpha-1)^2=4d\alpha^2\).
This gives actual polynomials satisfying (41), all rows below \(2d\)
and the top row \(4d\). The intervening rows are essential. This
construction makes no claim that they vanish.

At either prime work over an algebraic closure of the local field
with \(|p|=1/p\). A characteristic-zero existence problem with
algebraic equations and nonvanishings over the rationals admits
reduction to a number field by adjoining inverses and applying the
weak Nullstellensatz. The restrictions involving norms are placewise.
Use Gauss norms \(|f|_\rho=\max |f_i|\rho^i\), multiplicative by
reduction. Rescale at \(|s|=\rho\) by
\[
 u\mapsto u(sx)/q,\quad A\mapsto A(sx)/q^2,\quad
 (a,b,n,\ell,k)\mapsto(a/q,b/q,ns/q^2,\ell s^2/q^3,ks^3/q^4).
\]
We reuse letters after rescaling. All isolated crossings below are
in the value group by piecewise monomiality.

## The exceptional ratio at three

**Proposition (a necessary boundary ratio).**
Suppose \(k\ne0\). If \(d\equiv1\bmod3\), or if
\(d\equiv2\bmod3\) and \(n=0\), then at every place above three
\[
 a b\ne0,\qquad |b|=|a|,\qquad
             |b-2a|\le |3|^{1/2}|a|.                            \tag{43}
\]
In particular when \(a=0\) the constant vanishes throughout these
two ranges, with \(b\) arbitrary. The strict boundary \(b=a\) also
excludes (43).

*Proof.* Take \(\pi^4=3,\ M=|A|_\rho\). Let \(A_*\) collect all
terms outside the exponent class \(2d\bmod3\). Follow the strict
inequalities
\[
 |A_*|_\rho<M,\quad |\pi a|<M^{1/2},\quad
 |n|\rho<M,\quad |3\ell/\pi|\rho^2<M^{3/2},\quad
 |3k|\rho^3<M^2
\]
from infinity to the first equality. This occurs since \(A\) has
order at least two if \(A_0=A_1=0\), in which case the last inequality
fails near zero. Otherwise the constant or linear term forces failure
of the first or third. Rescale with \(|q|^2=M\). Then \(A\) has norm
one, and \(U=\pi u\) has norm at most one since otherwise its fourth
power strictly dominates (40). Indeed with \(c'=\pi a\) the terms
involving \(U\) in (40) are
\[
 -U^4+2c'U^3+2\pi^2 A(U^2-c'U)-\pi^2 nxU^2+(3\ell/\pi)x^2 U.
\]
Reduce \(A,U,c',n,3\ell/\pi,3k\) to \(H,V,c,N,L,K\). Then
\[
 H(DH-Nx)=-V^3(V-2c)+Lx^2 V-Kx^3 .                              \tag{44}
\]
The largest surviving exponent \(m\) of \(H\) is \(2d\bmod3\)
because it dominates immediately to the right. It is at least two
(the linear term is excluded when \(d\equiv2\bmod3\)). Thus the
left side has degree \(2m\), forcing \(m=2e,\ e=\deg V\ge2\) and
\(e\equiv d\bmod3\).

Write \(V_{[i]},H_{[i]}\) for the classes of exponents modulo three.
The class zero part gives
\[
 V^3(V_{[0]}-2c)=Nx H_{[2]}+Lx^2 V_{[1]}-Kx^3 .
\]
The right side has degree at most \(2e+1<3e\). Hence \(V_{[0]}=2c\).
If \(c\ne0\), then \(\pi b\) reduces to \(2c\), and the bound on
\(b(b-2a)=A_0\) proves (43).

Suppose therefore \(c=0\). If \(e\equiv1\bmod3\), the degrees
\(2e+1,e+2,3\) are distinct and the projections retain the leading
terms, so \(N=L=K=0\). In the second range \(N=0\) by hypothesis.
Since \(V\) has no linear term we get \(K=0,\ L V_{[1]}=0\).
If \(L\ne0\), then \(V=V_{[2]}\) and
\[
 H DH=V(Lx^2-V^3)
\]
has only class two. Its class one equation gives
\(H_{[0]}H_{[1]}=H_{[2]}^2\).
There are \(3e-2\) distinct nonzero simple roots of \(Lx^2-V^3\)
by differentiation and the double zero at the origin. Each must
annul \(H_{[1]}\). Indeed if \(H_{[1]}\ne0\) there, put
\(z=H_{[2]}/H_{[1]}\) locally. Then
\(H DH=H_{[1]}^2(1-z)^3\), impossible at a simple zero.
For \(e>2\), this exceeds degree \(2e\) of \(H_{[1]}\).
For \(e=2\), \(H_{[1]}\) also vanishes at zero, again impossible.
So \(L=0\) in this range as well.

Now \(H DH=-V^4\). Any nonzero root of \(H\) of multiplicity
\(h\) prime to three would give odd order \(2h-1\). Hence \(H\)
is a monomial times a cube, entirely in class \(2d\).
All five inequalities are strict, a contradiction. \(\square\)

The ratio (43) is compatible with genuine zero-constant solutions.
For example choose \(b\ne0,\ 2a=(1-\alpha)b\) with \(\alpha\) as
above, \(u=b+x^d,\ A=\alpha u^2,\ n=\ell=k=0\).
Then (40) reduces to \(4\alpha^2 u^3(Du-d(u-b))=0\) and (41)
holds also when \(d=2\). For \(3\nmid d\) one has
\(|\alpha|=|3|^{1/2}\). Thus the equality case of (43) cannot
be excluded by the leading equation and the constant jet alone.

## The shifted dyadic equation

Now let \(\epsilon=|2|=1/2\), and at each radius take \(|q|=|u|_\rho\)
so that in scaled coordinates \(|u|=1\). There is no normalization
of \(n\) or \(r\). Write \(u=E+O\) by even and odd powers and put
\[
 N=n/2,\qquad R=r/2-\delta v,\qquad
 A=u(E-O-2a)+2(Nx+Rx^2+T),\qquad T=Y+Z
\]
with \(Y\) even and \(Z\) odd. The shift in \(R\) gives
\(\operatorname{ord}T\ge3\), since the coefficient of degree two
in \(u(E-O-2a)\) is \(2\delta v\). Also \(A_3=2Z_3-2aw\).
Use the notation
\[
 \sigma=\max(|a|,|b|),\quad \nu=|N|,\quad o=|O|,\quad l=|E|,
 \qquad F=Y-O^2,\quad C=F+Rx^2,\quad B=E^2-O^2+2(Y+Rx^2).
\]
In particular \(A=B+2(Nx+Z)-2au\).
As the original radius varies, \(N,R\) scale by \(s/q^2,s^2/q^2\)
respectively, \(Z\) by \(Z(sx)/q^2\). These identities matter for
comparing norms at different radii.

Let \(G_a\) denote the right side of
[(13)](GGV_DYADIC.md#normalization-and-the-first-reduction),
using this \(R,T\). Subtracting the old \(\ell,k\) terms from the
new ones gives exactly
\[
 \mathcal E/4=G_a+\Delta,\qquad
 \Delta=2\delta((2a-b)v-R)x^2u
           -\delta\{4Nv+3b(Z_3-2aw)\}x^3 .                     \tag{45}
\]
In particular neither the odd part nor the fourth row can in general
be copied unchanged. Put \(M_0=EDE-O DO\). A useful second expression
for the total correction to \(G_0\) is
\[
 \Psi=G_a-G_0+\Delta
 =-2au(M_0+DT)-aA Du+3auT-2aRx^2u-3au^2O+\Delta .
\]
Thus the exact odd equation, by taking odd terms in \(G_0\), is
\[
 B DZ+Z(DB-6C)+Nx(2EDE+2O DO+2DF-3F)+6EO C+\Psi_{\rm o}=0.     \tag{46}
\]
The term \(-3\delta bZ_3x^3\) in \(\Psi_{\rm o}\) acts on the
third coefficient alone.

Writing \(t=u_4\), the exact fourth row of (45) is
\[
\begin{aligned}
0={}&R^2+3N Z_3+3N(b-2a)w+(6b-4a)Rv\\
 &+4b(2a^2-3ab+b^2)t+(4b^2-6ab)v^2+(4b^2-5ab)Y_4 .
\end{aligned}                                                       \tag{46a}
\]

### Outer transitions and odd transport

**Proposition (free boundary transport).**
Suppose the scaled parameters satisfy
\[
 \sigma<\sqrt\epsilon,\qquad \nu\le\epsilon .                    \tag{47}
\]
Then \(|R|<\sqrt\epsilon,\ |Y|\le\sqrt\epsilon,\ |Z|\le\epsilon\).
Where \(\nu<\epsilon\)
the outer forms (18) with \(f=b=g=0\) of the
[dyadic analysis](GGV_DYADIC.md#the-next-form-on-the-outer-radii)
apply, including the common second binary digit of dominant indices
and the root conditions (21). The \(b\) in (18) denotes a scaled
reduction of \(R\), distinct from \(u(0)\). At \(\nu=\epsilon\)
the endpoint forms with \(f=b=0\) apply.

At any such radius satisfying
\[
 \max\big\{\nu\max(\epsilon |DE|,\epsilon o^2,|F|),\ \sigma o\big\}
                <\epsilon l o |C|,                               \tag{48}
\]
one has \(|Z|=\epsilon l o |C|\). In particular wherever also
\(o>\epsilon^{1/4}\), this becomes
\[
       |Z|_\rho=\epsilon |E|_\rho |O|_\rho^3/|u|_\rho^2           \tag{49}
\]
in the original coordinates. At a tie there with \(o<1\), a jump
of width \(w_0\) in the maximizing indices of \(u\) requires a jump
of at least \(w_0/3\) in the odd indices, rounded up to an even integer.

*Proof.* First show that \(|R|,|T|\le1\). Put
\(S=Nx+Rx^2+T\) and \(P=u(E-O-2a)\). In (40) divided by four
substitute \(A=P+2S\). The quadratic product becomes
\(-3(S-u(O+a))(S-uO)\). The derivative part becomes
\(A(M_0-aDu+DS)\). If \(|S|>1\), then
\(|A|\le\max(1,\epsilon|S|)<|S|\). All the remaining terms have
norm at most \(|S|\), using \(|R|,|Z_3|\le|S|\) in (45) and
\(nx(A-3u^2)/4=Nx(S-u(O+a)-u^2)\).
Thus \(-3S^2\) would strictly dominate. This proves the bounds and
gives \(\bar A=\bar u^2\). In (46a) the only term besides \(R^2\)
of possible norm \(\epsilon\) or greater is \(3NZ_3\), of norm
at most \(\epsilon\). This first gives \(|R|\le\sqrt\epsilon\).
Now \(|\Delta|<\epsilon\) by (45). For clarity, in \(G_a\) the
part at \(N=R=T=0\) has norm at most \(\epsilon\) by (17).
In the even part the square of \(T\) has norm \(|T|^2\), whereas
\(A DT\) has even norm at most \(\epsilon|T|\). All other terms
together are bounded by \(\max(\epsilon,\sqrt\epsilon |T|)\).
This gives \(|T|\le\sqrt\epsilon\), then the whole equation gives
\(|DT|\le\epsilon\) since \(|A|=1\). In particular \(|Z|\le\epsilon\),
so a second application of (46a) gives \(|R|<\sqrt\epsilon\).
Division by two and reduction now give precisely (18), since
\(\Delta/2\) disappears. The deductions (19)–(23) use only those
forms, \(\operatorname{ord}\bar u\ge2\) and the orders of \(Y,Z\).
The inequalities persist strictly outwards because \(|u|_\rho\)
grows at least quadratically once (47) holds.

For the transport assertion the two parts of \(\Psi\) satisfy
\[
\begin{aligned}
 |\Psi_{\rm o}|&\le\max(\sigma |Z|,\sigma o,\epsilon^2\sigma\nu |v|),\\
 |\Psi_{\rm e}|&\le\sigma\max(|DE|,o^2,|Y|,|Z|,\epsilon |R|,
                                          \epsilon\sigma |v|,\nu o).
\end{aligned}                                                       \tag{50}
\]
Indeed \(M_0\) is even, \(A_{\rm o}=2(Nx+Z-aO)\), and \(u^2\)
has odd part \(2EO\). Apply these facts to the displayed formula
for \(\Psi\). Since \(\epsilon|v|\le|DE|\), (48) makes all the
terms in (46) except \(B DZ\) and \(6EO C\) strictly smaller than
the maximum of their norms. Here \(|B|=1,\ |DB|\le\epsilon\)
and \(|DZ|=|Z|\). This proves the asserted equality. When
\(o^2>\sqrt\epsilon\), \(|C|=o^2\). Under (48) here, \(\nu<\epsilon\)
since \(|F|=|C|\). Thus (49) holds around the tie. Taking slopes of
(49) now gives the jump bound since both adjacent dominant indices
are even and the slope of \(\log |Z|_\rho\) cannot decrease. \(\square\)

## Reaching full degree with two small boundary values

**Theorem (full degree before balance).**
Suppose at **one** radius in the value group, after scaling as above,
\[
 0<\nu\le\epsilon,\qquad
 \epsilon o<\nu,\qquad
 \sigma<\min(\epsilon^3,\nu^2),\qquad
                        \deg\bar u=d .                           \tag{51}
\]
Then \(\nu>\epsilon^{3/2}\) already at that radius and
\(v_2(d)=4,\ d\equiv80\bmod96\). At the larger radius where
\(\nu=\epsilon^{3/2}\), one has \(o=\sqrt\epsilon\), and \(O\)
reduced at its own norm is a **single monomial** of degree
\((d+1)/3\). At every larger radius
\[
                 |Z|_\rho=\epsilon^3 |u|_\rho |O|_\rho .          \tag{52}
\]
This test does not require \(r\ne0\) or \(\delta=0\).

*Proof.* Work first at the given radius. The reduction \(V=\bar u\)
has degree \(d\), necessarily even since \(o<1\). Apply (47) and set
\[
                 m=\max(|DE|,\epsilon|R|,\nu o,o^4).
\]
Then \(0<m<1\) and \(\epsilon o^2< m\) for \(o>0\). We claim
\[
                   |F|<m,\qquad |Z|<\nu m .                     \tag{53}
\]
First allow \(m'=\max(m,\epsilon o |R|/\nu)\).
If \(\max(|F|,|Z|/\nu)>m'\), the only terms at the maximal scale
in (46) can be \(B DZ-3NxF\). Indeed \(\epsilon o<\nu\)
on the \(F\) part of \(C\), the \(R\) part costs at most
\(\nu m'\), and (50) applies with \(\sigma<\nu^2\).
They cannot cancel. The first would have reduced degree at least
\(2d+3\), since \(B\) reduces to \(V^2\) and \(Z\) starts in degree
at least three. The second has degree at most \(2d+1\).
Thus \(|F|,|Z|/\nu\le m'\).

The fourth row (46a) now gives \(|R|^2\le\nu^2 m'\). Indeed \(|w|\le o\),
\(\epsilon^2 |t|,\epsilon |v|\le|DE|\), and
\(|Y|\le\max(m',o^2)\le m'/\epsilon\) since
\(\epsilon o^2\le m\). The terms after \(3NZ_3\) are bounded by
\(\max(\sigma,\sigma^2/\epsilon)m'\).
Consequently \(\epsilon o |R|/\nu\le\epsilon o\sqrt{m'}<m'\).
So \(m'=m\) and the same degree argument excludes equality too,
proving (53).

In the even equation the terms of possible norm \(m\) sum to
\[
                  E^3 DE-3O^4+2Rx^2 E^2+3NxEO .                 \tag{54}
\]
To see this use the [even expansion after (28)](GGV_DYADIC.md#full-degree-at-the-inner-endpoint)
plus \(\Psi_{\rm e}\). The correction is strictly smaller by
(50), and \(|R|^2\le\nu^2 m\). We have
\(\epsilon|Y|<m\), \(Y^2-O^4=F(F+2O^2)\) of norm below \(m\),
and \(|DO\pm3O|\le\epsilon o\). The remaining products with \(Z\)
are smaller by (53).

The first, third and fourth terms of (54), when present, have
degrees at least \(3d+2\), exactly \(2d+2\), and at most \(2d\),
respectively. Thus the fourth power must survive and \(m=o^4\ge\nu o\)
with \(o>0\). Hence \(\nu\le o^3<(\nu/\epsilon)^3\), proving
\(\nu>\epsilon^{3/2}\). From here move slightly outwards, so
\(V\) is a monomial. The preceding argument applies at every such
radius while \(\nu>\epsilon^{3/2}\) and \(\nu>\epsilon o\),
since full degree persists and \(\sigma<\epsilon^3\le\nu^2\).
In particular \(m>\epsilon^2\), so the \(R\) term disappears
by \(|R|^2\le\nu^2m\). If \(d\equiv2\bmod4\) the derivative has norm \(\epsilon\)
and a term of degree \(4d\) in (54) at that scale. For \(m=\epsilon\)
this is unmatched, and for \(m>\epsilon\) only the fourth power
could survive since \(\nu o<\epsilon\). Both are impossible.
Thus \(4\mid d\). Any surviving \(DE\) has exponents two modulo
four, so its contribution cannot cancel a fourth power and its degree
is too high for the last term. Hence
\[
           o^3=\nu,\qquad J_*^3\sim xV,\qquad h=(d+1)/3,           \tag{55}
\]
where \(J_*\) denotes reduction of \(O\) at its own norm and
\(\sim\) allows a nonzero scalar. The odd maximizing index is \(h\)
throughout the interval. These equalities persist to its outer
endpoint by continuity of the norms. Since \(\nu\) strictly decreases
to zero, the endpoint has \(\nu=\epsilon^{3/2},\ o=\sqrt\epsilon\).

Take \(\pi^2=2\) at this endpoint and use
\[
 p=\overline{N/(2\pi)},\quad J=\overline{O/\pi},\quad
 H=\overline{DE/4},\quad F_c=\overline{F/4},\quad
 Z_c=\overline{Z/(8\pi)} .
\]
These are defined by the preceding bounds, including
\(|R|\le\epsilon^{5/2}\). The order of \(J\) is \(h\) by the
left slope. To rule out new higher odd terms, reduce the **even**
equation divided by four. It gives
\[
            V^3 H+J^4+V^2 J J_{[1]}+pxVJ=0,                     \tag{56}
\]
where here \([1]\) selects exponents one modulo four. Indeed the
new terms at this scale combine to
\(E^2(DY-O(DO+3O))=E^2(DF+O(DO-3O))\), with
\(|DF|\le\epsilon^3\). All errors from (50) are strictly smaller.
Now \(h\equiv3\bmod4\). In class zero, \(J^4\) has degree
\(4\deg J<4d\), while \(pxVJ_{[3]}\) has degree at most
\(3h+\deg J\). The only possible class zero term from \(H\)
comes from a row of \(E\) divisible by four of unit norm, hence
only at degree \(d\) of \(E\). So it contributes nothing below
\(4d\). It follows that \(\deg J=h,\ J^3=pxV\).

Divide (46) by \(8\pi\) and reduce. Here \(|\Psi_{\rm o}|<
\epsilon^{7/2}\). The result is
\[
                 V^2 Z_c=pxJ^2+(px+VJ)F_c .                    \tag{57}
\]
Indeed in \(2EDE+2O DO+2DF\) only \(2O DO\) survives after
division by four, and \(C/4\) reduces to \(F_c\).
Modulo \(x^{2d+1}\) after division by \(px\), the left side vanishes.
Inverting \(1+VJ/(px)\) gives \(F_c=J^2+V^2\), since the second
term is \(VJ^3/(px)=V^2\), later terms start above \(2d\), and
\(\deg F\le2d\). Thus the leading coefficient of \(Y\) has norm
\(\epsilon^2\), as \(\deg O<d\). This coefficient is
\((\alpha-1)u_d^2/2\), of norm \(|d|^{1/2}\) by the leading
equation and \(|\alpha|=1\). This proves \(v_2(d)=4\) and (55)
gives the claimed residue modulo 96.

Finally \(|F|=\epsilon^2\) persists outwards by its leading term.
The bounds on \(|R|,|DE|,\sigma,o\) persist too by degree and
\(l=1\). Now \(\nu/ o\) strictly decreases since in original
coordinates it equals \(|n/2|\rho/(|u|_\rho |O|_\rho)\).
So \(\nu<\epsilon o\) and (48) holds with
\(|C|=|F|=\epsilon^2\). This proves (52). \(\square\)

## Scope and checks

In (42) the discrepancy is \(-8\) and \(Z_3=10\) by the definition
of \(T\). The term \(-3\delta bZ_3x^3\) in (45) cannot be discarded
in the exact equation. Here \(3\mid d,\ N=0\), so neither (43)
nor (51) applies. For every \(d>3\) prime to three, the polynomials
truncated after (42) must fail at least one of the intervening
rows. They have \(n=0\) and \(|3|_3\ne|11|_3\), contrary to (43)
if all the rows held. This is a polynomial test, with no inference
of geometric realization.

The [GGV normal form](GGV_DIFFERENTIAL.md#exact-differentials-in-the-degree-gcd-16-normal-form)
sets \(\delta=0\) separately. In the ruled family only \(Q\) of
degree two in \(y\) has been treated here. Higher family parameters
give \(Q\) of degree \(3a_{\rm family}-1>2\), outside the involution
used to derive (40). Even for the quadratic chart it remains to
exclude or construct polynomial solutions of (40)–(41) with
\(k\delta\ne0\) for unbounded \(d\). In particular (43) allows a
boundary ratio near two, and (51) requires full degree early and
says nothing when \(n=0\). For family parameter one and
\(6j+3\le120\) we have \(d\le20\), so **no** candidate in this
range can have even one radius satisfying (51). This is a necessary
restriction on its coefficients. It excludes no sheet label outright.

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_ggv_free_boundary.py
~~~

The [symbolic checks](verify_ggv_free_boundary.py) cover the jets,
(42), the two decompositions of (40), the fourth row, the balance
equations and a higher odd row. The valuation arguments are written
proofs. All checks are internal.
