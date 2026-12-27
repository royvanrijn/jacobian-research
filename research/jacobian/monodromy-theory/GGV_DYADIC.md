# Dyadic initial forms of the gcd-16 equation

Consider [equation (5) with its boundary conditions](GGV_DIFFERENTIAL.md#splitting-the-fibre-differential)
in characteristic zero, with \(\deg u=d\ge2,\ \deg A=2d,\ nr\ne0\).
The reduction from Guccione, Guccione and Valqui and the comparison with
the Abel equation are given there. This note uses only (5).
Write \(D=x\,d/dx\), and use \(|2|=1/2\). One may work over
\(\overline{\mathbb Q}_2\) by the same finite-system argument as
[at three](GGV_DIFFERENTIAL.md#a-uniform-obstruction-at-3).

**Theorem (dyadic restrictions).**
Normalize \(n=r=1\). Put
\(U_\rho=\max_i |u_i|\rho^i\), with the same Gauss norm notation
\(|f|_\rho\) for other polynomials. Any solution must satisfy the following.

1. At radius one,
   \[
   |A|_1=U_1^2>2,\qquad |A+u^2|_1\le |2|U_1^2.
   \]
   If \(a=0\), then \(U_1^2>4\).
2. At the outermost radius where
   \[
   U_\rho^2=\max\{|a|^2,2\rho,2\rho^2\},                         \tag{11}
   \]
   the possible reductions are given below. In particular, if either
   \(2\rho\) or \(2\rho^2\) attains this maximum, the largest index
   attaining \(U_\rho\) is even. If \(2\rho^2\) attains it, this index
   is four and the constant term also attains the norm.
   For \(d\equiv2\pmod4\) the largest index at (11) is **strictly
   smaller than \(d\)**, including when only \(|a|^2\) attains the maximum.
   If \(a=0\), retaining degree \(d\) at (11) requires
   \(d\equiv8\pmod{12}\), or \(j\equiv7\pmod{12}\).
3. At every radius where
   \[
   |a|<|2|^{1/2} U_\rho,\qquad
   \rho<|2|^2 U_\rho^2,\qquad
   \rho^2<|2|^{3/2}U_\rho^2,                                      \tag{12}
   \]
   each nonzero root of the normalized reduction of \(u\) has
   multiplicity at least three, and every even such multiplicity
   is divisible by four. In particular a tie of exactly two
   maximizing indices requires their difference to be divisible
   by four. For \(a=0\) this covers every \(\rho\ge1\).

Thus for \(j\equiv1\bmod4\) at least one intermediate term of
\(u\) must strictly dominate its leading monomial at (11). The theorem
does not exclude candidates with such coefficients. In particular it leaves the
[remaining indices](GGV_DIFFERENTIAL.md#exact-differentials-in-the-degree-gcd-16-normal-form)
open.

## Normalization and the first reduction

Under \(x\mapsto sx,\ (A,u)\mapsto(A(sx)/v^2,u(sx)/v)\) the two
parameters become \(ns/v^2,rs^2/v^2\). Taking \(s=n/r,\ v^2=n^2/r\)
makes both one. If \(A,u\) were integral, reducing (5) would give
\(B^2+xB=x^3\) for \(B=\overline{A+u^2}\). The polynomial \(B/x\)
would solve \(Y^2+Y=x\), impossible by degree. We will locate the
larger terms that obstruct this argument.

For the proof at each radius, rescale once more, with \(|s|=\rho\)
and \(|v|=U_\rho\), and reuse the letters for the scaled data. Write
\(N=n/2,\ R=r/2\) **after** this rescaling. Then
\[
 |u|=1,\quad |a|\le1,\quad |N|=2\rho/U_\rho^2,\quad
 |R|=2\rho^2/U_\rho^2.
\]
Here and below the unindexed norm is at one in the scaled coordinates.
We work at radii in the value group. All isolated crossings used here
belong to it by piecewise monomiality. At a radius outside the value group the maximizing index is unique,
so the initial monomial has no nonzero roots.

Suppose \(|N|,|R|\le1\). In the residual of (5),
\[
 2A DA-3(A-u^2)(A-u^2+2au)+nx(A-3u^2)-2arx^2u-nrx^3,
\]
a norm \(|A|>1\) would make \(-3A^2\) strictly dominant.
Reduction then gives \(\bar A=\bar u^2\), so \(|A|=1\).
In fact \(|A+u^2|\le |2|\). Put \(B=A+u^2\) in the residual.
Apart from \(-3B^2\), the terms have norm at most
\(\max(|2|\,|B|,|2|^2)\), since \(D(u^2)=2uDu\).

Split \(u=E+O\) into even and odd exponents and put
\[
 P=u(E-O-2a),\qquad M=(E-a)DE-(O+a)DO,\qquad
 A=P+2(Nx+Rx^2+T).
\]
Thus \(DP=2M\), \(T=(A+u^2)/2-u(E-a)-Nx-Rx^2\) is integral,
\(\deg T\le2d\), and \(T=O(x^3)\) by the prescribed jets.
The letter \(P\) here is auxiliary. Dividing the residual by four
gives the exact identity
\[
\begin{split}
0={}&A(M+DT)+T(-3T+6uO+3au-2Rx^2-3Nx)\\
    &+R^2x^4+2Rx^2u(E+2O-a)+3Nx uO-3u^2O(O+a).                 \tag{13}
\end{split}
\]
Write \(V=\bar u,\ I=\bar E,\ J=\bar O,\ c=\bar a,\ p=\bar N,\
q=\bar R,\ S=\bar T\). Subscripts \({\rm e},{\rm o}\) mean the
even and odd parts. Since \(D\) reduces to odd projection, (13) gives
\[
 S^2+V^2 S_{\rm o}+(cV+px)S=q^2x^4+pxVJ.                          \tag{14}
\]

### Classification at the first contact

Suppose \(e=\deg V\ge2\). The even part of (14) bounds \(\deg S\le e\),
since for larger degree \(S^2\) would be unmatched. Its odd part is
\[
 (V^2+cI)S_{\rm o}+(cJ+px)S_{\rm e}=pxJ^2 .
\]
A nonzero \(S_{\rm o}\) would contribute degree at least \(2e+3\)
against at most \(2e+1\). Thus \(S=S_{\rm e}\). The full list of
possibilities for (14) is as follows.

| Parameters | Consequences |
|---|---|
| \(p\ne0,\ J=0\) | \(q=0,\ S=0\) |
| \(p\ne0,\ J\ne0\) | \(c=q=0,\ S=J^2,\ I=J^3/(px)\) |
| \(p=0,\ q\ne0\) | \(c\ne0,\ J=0,\ S=b x^4,\ V=c+(b/c)x^4,\ b=q^2/c^2\) |
| \(p=q=0\) | \(S=0\) |

Indeed for \(p\ne0,\ J\ne0\), a nonzero \(c\) would give \(cJ+px\)
a nonzero root, which cannot be a root of \(pxJ^2\).
Then \(S=J^2\), and the even equation gives \(J^4=q^2x^4+pxIJ\).
The last term has order at least six. For \(p=0\), if \(c=0\)
then \(S^2=q^2x^4\) forces both zero. Otherwise \(JS=0\), and
\(S(S+cV)=q^2x^4\). Here \(S+cV\) has nonzero constant term, so when \(q\ne0\)
it must be constant.
These facts give the last two rows. In the second row
\(e=3\deg J-1\) is even.

For large \(\rho\) the left side in (11) strictly exceeds the right.
For small \(\rho\) this strict inequality fails. At the outermost
contact the largest maximizing exponent dominates just to the right,
so \(e\ge2\), and the table applies. To prove the bound at one,
suppose \(U_1^2\le2\). If it is strictly smaller, continue outwards to
the last equality \(U_\rho^2=2\rho^2\) with \(\rho>1\).
There \(e\ge2,\ q\ne0\), hence \(|a|^2=2\rho^2>2\) in the original
coordinates, impossible. In the equality case \(U_1^2=2\), if only
the constant term maximizes, then \(U_\rho^2<2\rho^2\) just to the
right and the same argument applies. Otherwise \(e\ge2\) and
\(p,q\ne0\) at one, excluded by the table. This proves the first
bound, including the asserted norms of \(A\) and \(A+u^2\).

## A necessary degree drop

Suppose \(e=d\) at (11), with either \(d\equiv2\bmod4\) or
\(a=0\) in the original equation. The row \(q\ne0\) is impossible
in both situations. The remaining cases all have \(d\) even,
since for \(a=0\) we must have \(p\ne0\).
Thus \(I\) has degree \(d\) and \(\deg J<d\). At least one of
\(p,c\) is nonzero.

We give details of the next reduction, since an estimate using only
(14) would allow \(V=x^d\) in the first row. Denote the right side
of (13) by \(G(T)\), including the dependence of \(A\) on \(T\).
In each case choose \(T_0\) lifting \(S\) of degree less than \(2d\).
For \(K=T-T_0\) we have \(|K|<1\). If \(K\ne0\), divide
\(G(T_0+K)-G(T_0)\) by a scalar of norm \(|K|\) and reduce. With
\(W\) the correspondingly scaled reduction of \(K\), the answer is
\[
 L(W)=V^2 W_{\rm o}+(cV+px)W.                                     \tag{15}
\]
Indeed the change in \(A\) is \(2K\), and the cross term of the
square has a factor two. This linear map has trivial kernel. For
\(p\ne0\) the even and odd equations have determinant
\(c^2 V^2+cI V^2+p^2 x^2\), nonzero by degree if \(c\ne0\).
For \(p=0,\ c\ne0\), divide by \(V\) and use \(I+c\ne0\) in the odd
equation. Consequently if \(|G(T_0)|\le m<1\) then \(|K|\le m\),
and at scale \(m\) we have
\(L(W)=\overline{G(T_0)/\lambda}\) with \(|\lambda|=m\) and
\(W=\overline{K/\lambda}\), allowing \(W=0\).
Always \(W=O(x^3),\ \deg W\le2d\).

**First row, all even degrees.** Here \(V=I,\ p\ne0\).
Take \(T_0=0\) and
\[
 m=\max(|DE|,|O|,|R|^2,|2R|).
\]
This is positive since \(E\) has degree \(d\), and less than one.
In (13), \(M\) has norm at most \(m\). At scale \(m\) its reduction
is \((V+c)Z+cJ_*\), for \(Z=\overline{DE/\lambda}\) and
\(J_*=\overline{O/\lambda}\), since \(DO/\lambda\) reduces to \(J_*\).
The contribution \(V^2 cJ_*\) cancels against the last term of (13).
Hence \(|G(0)|\le m\), and
\[
 L(W)=V^2(V+c)Z+b x^4+l x^2 V(V+c)+px V J_*,
 \qquad b=\overline{R^2/\lambda},\quad l=\overline{2R/\lambda}.
\]
This is even. The odd equation
\(V(V+c)W_{\rm o}=px W_{\rm e}\) forces \(W_{\rm o}=0\) by degrees,
hence \(W=0\). If \(Z\ne0\), the first term has degree at least
\(3d+2\), against at most \(2d+2\) for the others. Then \(Z=0\)
and similarly \(l=0\) by degree \(2d+2\), since \(\deg J_*<d\).
A nonzero \(px V J_*\) has degree at least \(d+4\), so both
\(b,J_*\) vanish, contradicting the maximum.

**The two other cases for \(d\equiv2\bmod4\).**
In these cases \([x^{4d}]G(T_0)=d u_d^4\), by the original residual
and \([x^{2d}]A(T_0)=u_d^2\). This has norm \(|2|\).
Since \(\deg L(W)<4d\), a bound \(m=|2|\) is already impossible.
We show in each case that \(m>|2|\) is impossible too.
For these larger scales it suffices to do algebra modulo the ideal
\((2)\) of the valuation ring **before** dividing by \(\lambda\).
The resulting ring need not be reduced. In this calculation (13)
is the expression
\[
 T^2+u^2 T_{\rm o}+(au+Nx)T+R^2x^4+Nx uO \pmod{2}.                  \tag{16}
\]
All terms discarded have norm at most \(|2|<m\).

**Second row.** Take \(T_0=O^2\) and
\(Z=O^3+Nx E,\ m=\max(|2|,|Z|,|R|^2)\).
Here \(|Z|<1\) and \(|a|\le |Z|\) by the linear coefficient.
By (16) the scaled right side for \(m>|2|\) is
\[
 J Z_*+f V J^2+b x^4,\qquad
 Z_*=\overline{Z/\lambda},\quad f=\overline{a/\lambda},\quad
 b=\overline{R^2/\lambda}.
\]
Its odd part \(fJ^3\) has degree at most \(d+1\).
Thus again \(W_{\rm o}=0\), and the even equation is
\(J(Z_*+f I J)=b x^4\).
Here \(h=\deg J\) satisfies \(3h-1=d\), so \(h\equiv1\bmod4\)
and \(h\ge5\) since \(J=O(x^3)\). Therefore \(b=0\) and
\(Z_*=f I J\). Comparing linear coefficients gives \(pf=0\),
so \(f=0\) and \(Z_*=0\), a contradiction.

**Only the constant parameter survives.** Let \(p=q=0,\ c\ne0\).
Set \(T_0=-Nx O/a\) and \(m=\max(|2|,|R|^2,|N|^2|O|)\).
The shift is even and cancels \(Nx uO\) against \(auT_0\).
For \(m>|2|\) the scaled right side of (16) becomes
\[
 b x^4+x^2 F(J+c),\quad b=\overline{R^2/\lambda},\quad
 F=\overline{N^2 O/(a^2\lambda)}.
\]
Its even and odd parts have degrees at most \(2d\) and \(d+1\),
respectively. If \(W_{\rm o}\ne0\) has
degree \(t\), the odd equation forces
\(cJ W_{\rm e}\) to cancel the term of degree \(2d+t\) from
\(V(V+c)W_{\rm o}\). Hence \(\deg W_{\rm e}\ge d+t+1\).
Now \(c I W_{\rm e}\) has unmatched degree in the even equation.
So \(W_{\rm o}=0\) and \(J W_{\rm e}=x^2 F\).
If \(J\ne0\), then \(F\) is a scalar multiple of \(J\) and
\(W_{\rm e}\) has order at least four, forcing \(F=0\).
For \(J=0\) the same conclusion is immediate. Finally
\(c I W_{\rm e}=b x^4\) gives \(W_{\rm e}=b=0\), again impossible.

This proves the degree drop for \(d\equiv2\bmod4\). For \(a=0\),
full degree would now require the second row, with \(d=3h-1\)
and \(h\) odd. The exclusion of \(d\equiv2\bmod4\) forces
\(h\equiv3\bmod4\), giving \(d\equiv8\bmod12\).

The inequality \(\deg W\le2d\) cannot
be replaced by \(\deg W\le2e\) after a drop. Small coefficients above
\(e\) can reappear when divided by \(\lambda\).

## The next form on the outer radii

Write \(\epsilon=|2|\). Suppose \(|a|,|R|\le\sqrt\epsilon\) and
\(|N|\le\epsilon\), with \(e\ge2\). The term from (13) with
\(N=R=T=0\) is
\[
 P M-3u^2 O(O+a)=
 2u\left[(E-O-2a)\left((E-a)\frac{DE}2-(O+a)\frac{DO-3O}2\right)
             -3(E-a)O(O+a)\right].                                \tag{17}
\]
Both divided derivatives are integral. The even part of (13)
bounds \(|T|\le\sqrt\epsilon\). Indeed \(T^2\) has even part of
norm \(|T|^2\) by reduction after scaling, while \(A DT\) has even
part of norm at most \(\epsilon|T|\), since \(|A_{\rm o}|\le\epsilon\)
and \(|DT_{\rm e}|\le\epsilon|T|\). Apart from the square, the
other terms together have even norm at most
\(\max(\epsilon,\sqrt\epsilon|T|)\) by (17).
Then (13) gives \(|DT|\le\epsilon\), hence \(|T_{\rm o}|\le\epsilon\).

Take \(\pi^2=2,\ H=\overline{T/\pi}\) (even),
\(W=\overline{T_{\rm o}/2}\) (odd), and
\[
 f=\overline{a/\pi},\quad b=\overline{R/\pi},\quad
 g=\overline{N/2}.
\]
Write \(I=I_0+I_2,\ J=J_1+J_3\) by exponents modulo four.
Then \(DE/2\) reduces to \(I_2\), and \((DO-3O)/2\) to \(J_1\).
Dividing (13) by two, using (17) and splitting by parity gives
\[
\begin{split}
 V^2 W &= fJH+gxJ^2+IJ^3,\\
 H^2+f I H+b^2x^4+gxIJ
       &=V^2(I I_2+J J_1)+I^2J^2 .                               \tag{18}
\end{split}
\]
For example, the last summand of (17) contributes \(V I J^2\)
after division and reduction. Its odd part is \(IJ^3\).

### The restriction modulo four

Under (12) we have \(f=b=g=0\). Since \(H^2\) is supported on
multiples of four, the terms of degree \(2\bmod4\) on the right
of (18) sum to zero. Explicitly
\[
 I^2J_3^2+I^2 I_0 I_2+J^2 I_2^2+J^2 J_1 J_3=0.                   \tag{19}
\]
When one parity vanishes, the other is supported in a single class
modulo four by (19).
For both parities together one has the following criterion. In
\(t=x^2\), let \(\delta=t\,d/dt\). Then
\[
 L=\frac{I_0 I+J_1 J}{V^2}\in k(t),\qquad \delta L=0,               \tag{20}
\]
where \(k\) is the residue field. In fact
\(\delta(V^2)=J^2\), and
\(\delta(I_0 I+J_1 J)=I_0 I_2+J_1^2\), using
\(J_1J=x^2(J_1/x)(J/x)\). The numerator of the quotient rule
reduces to the left side of (19). Thus (20) is equivalent to (19).
In particular \(L\) is a rational function in \(x^4\), by the
even-odd decomposition in \(t\).

Let \(\beta\ne0\) be a root of \(V\) of multiplicity \(m\).
If \(m\) is odd, \(J=DV\) and \(I=V+J\) both have order \(m-1\).
The divisibility \(V^2\mid I J^3\) in (18) gives
\(2m\le4(m-1)\), excluding \(m=1\).
If \(m=2s\) is even then \(I,J\) have orders at least \(2s\).
Write
\[
 I=(t-\beta^2)^s i(t),\qquad J=x(t-\beta^2)^s j(t).
\]
Here \(i(\beta^2)+\beta j(\beta^2)\ne0\). If \(s\) is odd then
\(I_0=I+\delta I,\ J_1=x(j_0+\delta j_0)\), with \(j_0=J/x\).
Consequently the coefficient of \((t-\beta^2)^{2s-1}\) in
\(I_0 I+J_1 J\) is
\(\beta^2(i(\beta^2)+\beta j(\beta^2))^2\ne0\), with no lower terms.
This would give \(L\) a simple pole in \(t\), impossible by (20).
Thus \(4\mid m\). In a binomial the multiplicity at each nonzero
root is the largest power of two dividing the exponent difference,
giving the claimed restriction.

The mixed case genuinely allows more initial forms. For example
\(V=x^4(1+x^3)^3\) has terms in all four classes. With
\(H=x^8(x^6+x^{18})\) and \(W=x^{17}(1+x^3)^2\) it satisfies
both equations (18) for \(f=b=g=0\).
This example is only a solution of the reduced equations.

### The sharper bound when \(a=0\)

In this paragraph \(a=0\) and the original normalization is still
\(n=r=1\). Let \(\rho_1\) be the unique radius
where \(|N|=\epsilon\).
Indeed \(2\rho/U_\rho^2\) decreases strictly from infinity to zero
because \(u\) has order at least two. To see that \(|R|<1\) there,
observe that \(2\rho^2/U_\rho^2\) is also strictly decreasing.
If its crossing of one occurred at or outside the crossing of
\(|N|=1\), the table would exclude simultaneous equality and force \(c\ne0\)
otherwise.
Thus the reduction (14) at \(\rho_1\) has \(p=q=0,\ S=0\).

Even before bounding \(|R|\) by \(\sqrt\epsilon\), the odd part
of (13) gives \(|T_{\rm o}|\le\epsilon\). Indeed \(R^2x^4\) is
even, (17) is divisible by two, the odd part of \(T^2\) is
\(2T_{\rm e}T_{\rm o}\), and \(A_{\rm e}\) has norm one.
The coefficient of \(x^4\) of (13) is exactly
\[
 R^2+3N[x^3]T=0
\]
Indeed \(E,O,M\) vanish to orders at least two, three and four,
respectively. The term \(A DT\) contributes \(6N[x^3]T\).
Hence \(|R|\le\epsilon\) and \(\rho_1=|R/N|\le1\).

At equality, (18) applies with \(f=b=0,\ g\ne0,\ [x^3]W\ne0\).
The first equation forces \(J\ne0\). Write \(s=\operatorname{ord}_0 V\)
and \(h=\operatorname{ord}_0 J\). Since \(gx+IJ\) has order one,
\(2s+3=1+2h\), so \(h=s+1\) and \(I\) has even order \(s\ge2\).
In the second equation \(gxIJ\) has order \(2s+2<4s\).
The right side has order at least \(4s\), and \(H^2\) has only
exponents divisible by four. This is impossible since
\(2s+2\equiv2\bmod4\). Thus \(\rho_1<1\), which gives \(U_1^2>4\)
and (12) throughout \(\rho\ge1\) by monotonicity. This completes
the proof. \(\square\)

## What remains

The next step would be to control a change of dominant degree
between (11) and the outer radii. Equation (18) exhibits the extra
terms at the boundary of (12). The multiplicity restriction permits
repeated factors and (15) loses its degree obstruction when high
coefficients reappear. Neither argument yields an integral
Artin–Schreier equation with nonzero right side. No conclusion
\(B>20\) follows.

## Algebra checks

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_ggv_dyadic.py
~~~

The [checker](verify_ggv_dyadic.py) expands (13) from (5), checks
the degree-four jet, the reductions and shifts in (16), (17)–(20)
and the mixed example with and without its odd correction. These
are local symbolic checks. The Gauss bounds, degree arguments and
multiplicity proof are written arguments.
