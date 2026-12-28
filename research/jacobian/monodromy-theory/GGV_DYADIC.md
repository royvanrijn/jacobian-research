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

4. On the whole outer interval (12), **every dominant index on
   an open subinterval** belongs to the same pair of residues
   \(\{0,1\}\) or \(\{2,3\}\) modulo four as \(d\). At each tie this
   holds for both extreme indices. A jump between parities is at
   least three from odd to even and at least five from even to odd.
   Equations (21)–(22) below classify the initial forms in (18)
   on this interval. At its inner endpoint, if the inequality on
   \(a\) remains strict, the reduction is supported on just one
   **even** residue class modulo four.
5. For a nonzero root of odd multiplicity \(m\) under (12), at
   least one of the following holds, with \(\epsilon=1/2\):
   \[
   |a|\ge\epsilon^m U_\rho,\quad
   \rho\ge\epsilon^{2m}U_\rho^2,\quad
   |a|\rho^2\ge\epsilon^{3m}U_\rho^3,\quad
   \rho^3\ge\epsilon^{4m}U_\rho^4 .
   \]
   In particular the inequalities with \(m=d\) all failing rule
   out any further change of parity, since the four ratios on
   the left to the respective powers of \(U_\rho\) decrease.
6. If \(a=0\), every such odd cluster must contain a closed disc
   on which the reduction of \(A\) has degree **exactly two**.
   In the original coordinates the possible (radius, Gauss norm
   of \(A\)) pairs are
   \[
     (\epsilon\rho,\max(\rho,\sqrt\epsilon\,\rho^{3/2}))
     \quad\text{or}\quad (1,2)\quad(1<\rho<2).
   \]
   The parenthetical restriction applies only to the second pair.

Thus for \(j\equiv1\bmod4\) at least one intermediate term of
\(u\) must strictly dominate its leading monomial at (11). The theorem
does not exclude candidates with such coefficients. In particular it leaves the
[remaining indices](GGV_DIFFERENTIAL.md#exact-differentials-in-the-degree-gcd-16-normal-form)
open. The [endpoint congruence](#full-degree-at-the-inner-endpoint)
restricts full degree for \(a=0\). The [direct transition theorem](#excluding-the-direct-jump-from-four-to-twelve)
below excludes the degree-twelve pattern in the final example by
retaining further compatibility conditions.
[Transport of the odd coefficients](#transport-of-the-odd-coefficients)
strengthens the full-degree congruence to \(80\bmod96\) and gives
jump bounds across multiple transitions. The [disc count](#counting-the-terminal-discs)
and [nonzero parameter tests](#the-endpoint-with-nonzero-cubic-coefficient)
use the same reductions.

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

### All transitions on the outer interval

The key point is that \(L\) is **constant**. Write
\(V^{[2]}=[z^2]V(x+z)\) and put \(C=x^2 V^{[2]}/V\).
The numerator is \(I_2+J_3\) by the binomial theorem in
characteristic two. Taking the even part of \(C\) by multiplying
numerator and denominator by \(V\) gives
\[
 L=1+C+x C'.
\]
At a nonzero root of \(V\), \(C\) has at most a double pole.
Differentiation kills its double-pole term, so \(L\) still has
pole order at most two. Both functions are regular at zero and
bounded at infinity. Now (20) forces all pole orders of \(L\) to
be multiples of four, proving constancy.

More precisely, factor \(V=x^s c_*\prod_\beta(x-\beta)^{m_\beta}\)
over the residue field, with \(c_*\ne0\) and \(\beta\ne0\). Put
\(F_\beta=V/(x-\beta)^{m_\beta}\). The double-pole coefficient
of \(L\) at \(\beta\) is
\[
 \beta^2\left(\binom{m_\beta}{2}
        +m_\beta\,\beta\,\frac{F_\beta'(\beta)}{F_\beta(\beta)}\right).
\]
Indeed the two terms come from the double and simple poles of \(C\)
by the product rule for the coefficient of \(z^2\). There is no
simple pole of \(L\), which is a rational function of \(x^2\).
Consequently (18) for \(f=b=g=0\) is solvable in even \(H\), odd
\(W\) if and only if at each such root
\[
 \begin{cases}
 4\mid m_\beta & (m_\beta\text{ even}),\\
 m_\beta\ge3,\quad
 \displaystyle\binom{m_\beta}{2}+s+
   \sum_{\gamma\ne\beta,\ m_\gamma\ {\rm odd}}
       \frac{\beta}{\beta-\gamma}=0 \text{ in }k
     &(m_\beta\text{ odd}).
 \end{cases}                                                       \tag{21}
\]
In fact the pole test is equivalent to constancy. The other test
is \(V^2\mid I J^3\). For odd multiplicity \(m\), both \(J=xV'\)
and \(I=V+J\) have order \(m-1\), requiring \(4(m-1)\ge2m\).
For even multiplicity both orders are at least \(m\), and at
zero they are at least \(s\). Conversely, with these conditions,
the two equations are satisfied by
\[
 W=I J^3/V^2,\qquad H=J^2+(1+L)V^2 .                               \tag{22}
\]
Here \(L(0)=1+\binom{s}{2}\) and \(L(\infty)=1+\binom{e}{2}\),
where \(e=\deg V\), so the constant belongs to \(\{0,1\}\).
The second formula follows on squaring, using
\(II_2+JJ_3=(1+L)V^2\). For \(s\ge2\) the orders of both
polynomials are at least \(2s\). This is sufficiency for (18)
only.

Under (12), \(s\ge2\) since the constant and linear terms are
absent from \(V\). The inequalities persist outwards, since
\(U_\rho\) grows at least quadratically there. At a transition the
incoming and outgoing degrees are \(s,e\). Equality of the two
values of \(L\) gives \(\lfloor s/2\rfloor\equiv\lfloor e/2\rfloor
\bmod 2\). Propagate through the finitely many transitions to the
last degree \(d\). A parity change needs an odd root, so
\(e-s\ge3\), and an even-to-odd change also requires
\(e-s\equiv1\bmod4\). For a binomial each nonzero root has
multiplicity the largest power of two dividing \(e-s\), hence
\(4\mid e-s\).

The terminal value agrees with (6). In characteristic zero
\(3(\alpha-1)^2=4d\alpha^2\), so \(|\alpha|=1\) and
\(|\alpha-1|=\epsilon |d|^{1/2}\). At a monomial of degree \(d\)
the top coefficient of \(T\) is
\((\alpha-(-1)^d)u_d^2/2\). For even \(d\) it survives division by
\(\pi\) and reduction exactly when \(d\equiv2\bmod4\).
For odd \(d\), writing \(z=(\alpha+1)/2\) in (6) gives
\((4d-3)z^2+(6-4d)z+d-3=0\) after division by four
and collecting terms. Thus the same survival occurs exactly when
\(d\equiv1\bmod4\). In both cases the nonzero normalized ratio
reduces to one, as in (22).

The mixed case genuinely allows more initial forms. For example
\(V=x^4(1+x^3)^3\) has terms in all four classes. With
\(H=x^8(x^6+x^{18})\) and \(W=x^{17}(1+x^3)^2\) it satisfies
both equations (18) for \(f=b=g=0\).
This example is only a solution of the reduced equations.

### The inner endpoint of (12)

Take the limit from larger radii. All three inequalities are weak,
with equality in at least one, and \(s\ge2\). Equation (18) applies.
The coefficient of \(x^4\) in its even equation forces \(b=0\),
since \(H\) is even of order at least four, and \(J\) has order
at least three. In particular the endpoint cannot come from the
third inequality. Suppose \(f=0\), so \(g\ne0\).

There is no nonzero root of \(V\) of odd multiplicity \(m>1\).
Otherwise \(IJ+gx\) is a unit there and \(J^2(IJ+gx)\) has
order \(2m-2\), contradicting the odd equation. To deal with a
simple root, the projection used in (19) now reads
\[
 V^4\delta L=g\delta(xIJ).                                        \tag{23}
\]
Indeed \(V^4(1+L)+J^4\) is the right side of the even equation.
At a simple root write \(V=c_1(x-\beta)+c_2(x-\beta)^2+\cdots\).
The odd equation gives \(g=\beta c_1^2\). The double-pole coefficient
above is \(\beta^3c_2/c_1\) for \(L\), so the left side of (23)
evaluates to \(\beta^5 c_1^3 c_2\), using
\((x-\beta)^2=t-\beta^2\). On the right
\[
 \delta(xIJ)=x(IJ+J I_2+I J_3).
\]
Since \(I(\beta)=J(\beta)=\beta c_1\) and
\((I_2+J_3)(\beta)=\beta^2c_2\), the right side has the additional
nonzero term \(\beta^4c_1^4\). This excludes a simple root too.

Thus \(V\) is a monomial times a square. If it is odd the odd
equation forces \(W=gx\), contrary to its order. It is therefore
even and (23) gives \(\delta L=0\). Constancy of \(L=I_0/I\)
leaves a single even class. In particular the outgoing degree is
congruent to \(2\lfloor d/2\rfloor\) modulo four by
propagation on the open interval.

### Recentring at a nonzero root

Work at one radius of (12) in the scaled variables of (13), so
\(|u|=1\) and \(n,r\) here denote the **scaled** parameters. Let
\(\beta\ne0\) have odd multiplicity \(m\) in \(V\). Suppose
\[
 |a|<\epsilon^m,\quad |n|<\epsilon^{2m},\quad
 |ar|<\epsilon^{3m},\quad |nr|<\epsilon^{4m}.                       \tag{24}
\]
We will descend from radius one to radius \(\epsilon\), changing
centre at splits of the roots of \(u\). Put \(B=A-u^2\) in this
section. At radius one \(\overline{B/2}=VJ\), by the definition
of \(T\), (12) and the bounds preceding (18). Its order at
\(\beta\) is \(2m-1\). About a lift of \(\beta\), the norms of
\(u,B\) at radius \(h<1\) sufficiently close to one are therefore
\(h^m,\epsilon h^{2m-1}\), respectively.

On any descendant disc of radius \(h\in[\epsilon,1)\) with centre
\(\xi\) reducing to \(\beta\), put \(U=|u|_{\xi,h}\) and
\(q=\epsilon/h\). Norms here are taken after writing \(x=\xi+c z\)
with \(|c|=h\). We have \(U\ge h^m\) by the unit coefficient of
degree \(m\) in the Taylor expansion of \(u\). Thus (24) implies
\[
 |a|<qU,\quad |n|<qU^2,\quad |ar|<q^2U^3,\quad |nr|<q^2U^4 .
\]
For \(h<1\) and \(|B|_{\xi,h}=qU^2\), choose \(|v|=U\) and set
\[
 F=u/v,\qquad C=B/((2/c)v^2),\qquad H=A/v^2=F^2+(2/c)C .
\]
Dividing the residual
\[
 2xAA'-3B(B+2au)+nx(B-2u^2)-2arx^2u-nrx^3
\]
by \((2/c)^2v^4\) gives on reduction
\[
 \beta\,\bar H\,\bar C'=\bar C^2,                                 \tag{25}
\]
where the prime is now in \(z\). Indeed the differentiated term
before reduction becomes \(xH(cFF'+C')\), and \(|c|<1\).
For \(h=\epsilon\), \(\bar H'\) is a nonzero scalar times
\(\bar C'\). Then \(\bar H\,\bar H'\) is a nonzero square up to
a scalar. This is impossible since \(\bar H'\) is a square in
characteristic two, forcing \(\bar H\) to be a square and its
derivative to vanish.

It remains to justify reaching that terminal disc. Just below one
we have the equality \(|B|_{\xi,h}=qU^2\). Follow the same centre
downwards while this equality persists. If it first stops above
\(\epsilon\), it holds at the stopping radius by continuity. There,
write \(l=\deg\bar F\). The largest maximizing indices are the
slopes of the log norms immediately to the right, so
\(\deg\bar C=2l-1\), in particular \(l>0\). All stopping radii are
in the value group by piecewise monomiality. As \(q<1\),
\(\bar H=\bar F^2\) and (25) shows that the proper rational function
\[
 Z=\bar C/\bar F^2\ne0 \quad\text{satisfies}\quad \beta Z'=Z^2 .
\]
It has a finite pole. Every such pole is simple, since at a pole
of order \(k\) the derivative has order of pole at most \(k+1\).
At that residue, if \(\bar F\) has multiplicity \(l'\), then
\(\bar C\) has multiplicity \(2l'-1\). Move the centre to a lift
of this residue in the current disc. For radii just below \(h\)
the norms are multiplied by \((h'/h)^{l'}\) and
\((h'/h)^{2l'-1}\), respectively, restoring the equality.
If \(l'=l\), both reduced polynomials have only this root and
one can take its lift as centre immediately. To see directly that
there is no infinite sequence of such choices, always take the new
centre to be an actual root of \(u\) in the selected residue class,
also at the initial step. Such roots exist by factoring \(u\) over
the algebraic closure and reducing the normalized linear factors.
There are finitely many centres and finitely many breakpoints for
their two norms. The descent therefore reaches \(\epsilon\), the
contradiction above. This proves part 5 in the original coordinates.

### The terminal disc for \(a=0\)

We can follow the same descent even when (24) fails. The point
is to use the norm of \(A\) and to remove a constant from \(B\)
before testing slopes. Continue with the scaled parameters and
write \(p=|n|,\ t_*=|nr|\). At each centre \(\xi\) choose a root
\(b_\xi\) of
\[
 3b_\xi^2-n\xi b_\xi+nr\xi^3=0 .
\]
Then \(|b_\xi|\le K=\max(p,\sqrt{t_*})<\epsilon\) by (12).
Let \(M=|A|_{\xi,h}\). Start just below one with
\[
 |B-b_\xi|_{\xi,h}=qM,\qquad
 p<qM,\qquad t_*h<q^2 M^2,\qquad q=\epsilon/h<1 .                 \tag{26}
\]
Indeed \(\bar A=V^2\) and \(\overline{(B-b_\xi)/2}=VJ\), of
respective orders \(2m,2m-1\) at \(\beta\).

At a stopping radius use the weak inequalities in (26), retaining
the norm equality. Choose \(|v|^2=M\), set \(H=A/v^2\),
\(F=u/v,\ C=(B-b_\xi)/((2/c)v^2)\), and let \(X=\xi+cz\).
Now \(F\) need not be integral. We have
\[
 K\le qM/\sqrt h,\qquad |F|^2\le\max(1,K/M),\qquad
 h|F|^2\le\max(h,\epsilon/\sqrt h)<1 .
\]
In particular \(\bar H'=\overline{2/c}\,\bar C'\), by differentiating
\(H=F^2+b_\xi/v^2+(2/c)C\). In the residual divided by
\((2/c)^2v^4\), the derivative contributes \(XH(cFF'+C')\) as
before. The terms involving \(6b_\xi C\) and \(2nX u^2\), with
their scaling factors, vanish on reduction since
\(\epsilon K/(qM)\le\epsilon/\sqrt h<1\) and
\(\epsilon p|F|^2/(q^2M)\le h|F|^2<1\).
The remaining constant expression from the shift is
\[
 n(X-\xi)b_\xi-nr(X^3-\xi^3).
\]
Its first term has norm strictly below \(q^2M^2\) because
\(h K/(qM)\le\sqrt h\). Only the linear term in \(X^3-\xi^3\)
can survive. The resulting equation is
\[
 \beta\bar H\bar C'=\bar C^2+P\bar C+T_* z,\qquad
 P=\overline{n\xi/((2/c)v^2)},\quad
 T_*=\overline{3nr\xi^2 c/((2/c)^2v^4)} .                          \tag{27}
\]
Thus \(P,T_*\) detect equality in the two parameter bounds.

While all inequalities are strict, \(\bar H'=0\). The slope
relation gives \(\deg\bar C=\deg\bar H-1\). Hence
\(Z=\bar C/\bar H\) is proper and satisfies \(\beta Z'=Z^2\).
A simple pole gives the next centre as before, now an actual
root of \(A\). Changing the shift at this step does not affect
the reduction. For \(|\xi'-\xi|\le h\), the polynomial defining
\(b_{\xi'}\) evaluated at \(b_\xi\) has norm less than \(q^2 M^2\)
by the same estimates with strict parameter bounds. The linear
coefficient after translation by \(b_\xi\) has norm below \(qM\).
Both roots are therefore within distance strictly less than \(qM\)
of \(b_\xi\). The finite-breakpoint argument applies to the finitely
many roots and shifts. We must reach equality in at least one of
the three inequalities of (26).

At that terminal disc the incoming slopes still give
\(\deg\bar H=\deg\bar C+1\ge2\). The lower bound follows because
the preceding segment has positive even degree for \(A\):
immediately below the initial radius it is \(2m\), and at
every subsequent split \(\bar H\) has only even multiplicities.
Differentiate (27) to obtain
\[
 \beta\,\overline{2/c}\,(\bar C')^2=P\bar C'+T_* .
\]
This polynomial relation is nontrivial at the terminal disc, so
\(\bar C'\) is constant. It cannot be zero since \(\deg\bar C\ge1\)
and \(\bar C^2\) would dominate. Comparing degrees in (27) now
forces \(\deg\bar H=2,\ \deg\bar C=1\).

If \(h=\epsilon\), some parameter must reach equality too, giving
\(M=\max(p,\sqrt{\epsilon t_*})\). Otherwise the differentiated
equation forces both parameters to reach equality, hence
\(h=p^2/t_*=1/\rho,\ M=p/q\). Undoing the scaling multiplies \(h\)
by \(\rho\) and \(M\) by \(U_\rho^2\), giving exactly part 6.
On this disc \(A\) has two roots with multiplicity by factorization.
In addition \(M\ge h^{2m}\) by the Taylor coefficient of degree
\(2m\) at any lift of \(\beta\). Thus the first case requires
\(\epsilon^{2m}U_\rho^2\le\max(\rho,\sqrt\epsilon\,\rho^{3/2})\)
and the second requires \(U_\rho^2\le2\rho^{2m}\).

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
The endpoint argument above gives \(J=0\), hence \(W=0\), impossible.
Thus \(\rho_1<1\), which gives \(U_1^2>4\) and (12) throughout
\(\rho\ge1\) by monotonicity. This completes the proof. \(\square\)

## Full degree at the inner endpoint

For the rest of the proof take \(a=0\). Write \(Y=T_{\rm e}\),
\(Z=T_{\rm o}\), and use
\[
 B=E^2-O^2+2(Y+Rx^2),\qquad C=Y-O^2+Rx^2 .
\]
Thus \(A=B+2(Nx+Z)\). The odd part of (13) is exactly
\[
 B DZ+Z(DB-6C)+Nx\{DB-3(Y-O^2)-4Rx^2\}+6EO C=0.            \tag{28}
\]
In particular \(DB-4Rx^2=2EDE-2O DO+2DY\).
For reference the even part is
\[
\begin{aligned}
0={}& E^3DE-3Y^2-EO^2DE+(E^2-O^2)DY
 +O^3(DO-3O)-E^2O(DO+3O) \\
 &+2(Y+Rx^2)(EDE-O DO+DY)+2(Nx+Z)DZ \\
 &+6YO^2-2Rx^2Y-3Z^2+6ZEO-3NxZ \\
 &+R^2x^4+2Rx^2(E^2+2O^2)+3NxEO .
\end{aligned}
\]

**Theorem (full degree forces a congruence).**
At the inner endpoint of (12) with \(a=0\), if \(V\) has degree
\(d\), then \(d\equiv32\bmod48\). More precisely \(o=|O|=\epsilon^{1/3}\),
and for \(J_*\) the reduction of \(O\) at its own norm, \(xV\) is
a nonzero scalar multiple of \(J_*^3\).

*Proof.* The endpoint results above give \(|N|=\epsilon\),
\(|R|<\epsilon,\ |Y|\le\sqrt\epsilon,\ |Z|\le\epsilon,\ o<1\).
Here \(V=\bar E\) is supported on one even class modulo four, so
\(d\) is even. Put \(D_0=\max(|DE|,o^2)>0\) and \(L=|Y-O^2|\).
The first two terms of (28) together have norm \(|Z|\), with
reduction from \(B DZ\) alone, since \(|B|=1,\ |DB-6C|<1\)
and \(Z\) is odd. We claim
\[
 L\le P_*=\max(\epsilon D_0,o|R|),\qquad |Z|\le\epsilon P_* .
\]
Otherwise, if \(L>P_*\), the term \(-3Nx(Y-O^2)\) dominates
the other terms outside the first two, since
\(|DY|\le\epsilon\max(o^2,L)\). At scale \(\epsilon L\) the
first two terms would have degree at least \(2d+3\) by full
degree of \(V\) and order three or more of \(Z\). This contradicts
the degree bound \(2d+1\) for the term they must cancel. This
proves the bound on \(L\), and (28) gives the bound on \(Z\).
Now \(R^2=-3N Z_3\) gives \(|R|^2\le\epsilon^2 P_*\).
If the second term defines \(P_*\), this implies
\(|R|\le\epsilon^2 o\), so in all cases \(P_*=\epsilon D_0\).

Reduce the even equation at scale
\[
              M=\max(|DE|,\epsilon |R|,\epsilon o,o^4).
\]
The only terms to retain are
\[
           E^3DE-3O^4+2Rx^2E^2+3NxEO .
\]
Indeed \(L\le\epsilon D_0,\ |Z|\le\epsilon^2D_0\) and
\(|Y|\le\max(o^2,\epsilon|DE|)\), so replacing \(Y^2\) by
\(O^4\) costs strictly less than \(M\). Likewise
\(\epsilon D_0<M,\ |DY|\le\epsilon|Y|\) and
\(|DO\pm3O|\le\epsilon o\). The displayed even expansion gives
the assertion, including \(|R|^2<\epsilon |R|\) for \(R\ne0\).

If \(o^4<\epsilon o\), or \(o=0\), the surviving terms have
distinct degrees. The derivative term has degree at least
\(3d+2\), the \(R\) term has degree \(2d+2\), and the last term
has degree at most \(2d\). At least one survives, impossible.
If \(o^4\ge\epsilon o>0\), then \(M\ge\epsilon^{4/3}>\epsilon^2\),
so the \(R\) term disappears. Any surviving \(DE\) has exponents
two modulo four. If \(d\equiv2\bmod4\) we have
\(|DE|=\epsilon\) and \(L\ge\sqrt\epsilon\) from the degree
\(2d\) coefficient of \(Y\) by (6), contradicting
\(L\le\epsilon D_0\). Hence \(V\) is supported on multiples of
four. The derivative term is then in class two, so cannot cancel
a fourth power, and its degree is too high for the last term.
This leaves exactly \(o^4=\epsilon o\) and \(J_*^3\) proportional
to \(xV\). In particular \(d\equiv2\bmod3\). Finally
\(|DE|\le\epsilon^{4/3}\), so
\[
       |d|^{1/2}=|Y_{2d}|\le L\le\epsilon^{5/3}.
\]
Thus \(16\mid d\), giving the asserted congruence. \(\square\)

## Excluding the direct jump from four to twelve

**Theorem (no lift of the direct transition).**
Take \(a=0,\ d=12\) in (5), \(nr\ne0\). Suppose the largest
maximizing index at (11) is four, and the next open interval of
dominance after four has index twelve. This is impossible. The tie radius, the two
leading branches, all intermediate coefficients and the reduction
at the tie are free subject to these hypotheses.

The idea is to bound the low odd coefficients at first contact.
At a later radius the even equation forces a large odd coefficient.
Only degrees nine and eleven can supply it. Their difference is too
small for the multiplicities required by the odd equation at the tie.

*Proof.* Use (13) in coordinates at first contact, then vary the radius by
\(2^t\) from that contact. Denote the tie parameter by \(\tau\).
At contact \(|N|=1,\ |R|<1\) and the table gives \(J=S=0\),
since \(3\deg J-1\) cannot be four. Until and including the tie
the norm of \(u\) is \(2^{4t}\). At each radius normalize again
as in (13). A coefficient of degree \(i\) of \(u\) changes in norm
by \(2^{(i-4)t}\), one of \(T\) by \(2^{(i-8)t}\), and
\[
            |N|=\epsilon^{7t},\qquad |R|=|R(0)|\epsilon^{6t}.
\]
Here \(R(0)\) means the parameter at first contact. The inner endpoint
must precede the tie by the full-degree theorem, since twelve
is not \(32\bmod48\). It is therefore at \(t=1/7\).

At the tie \(V\) has order four and degree twelve. It is supported
on multiples of four. Indeed (21) permits only the partition \(3+5\) of
the eight nonzero roots counted with multiplicity if there is any
odd multiplicity. But the root \(\beta\) of multiplicity three would
require \(1+\beta/(\beta-\gamma)=0\), impossible for the other
nonzero root \(\gamma\). Use (19) with \(J=0\).
Thus at the tie and throughout \(1/7\le t\le\tau\),
\[
 \bar E=V,\quad |O|<1,\quad |Y|<\sqrt\epsilon,\quad |Z|<\epsilon,
 \qquad |R|<\epsilon,\quad |N|\le\epsilon.                         \tag{29}
\]
Indeed (18) gives \(H=W=0\), including at the endpoint.

### Low coefficients from first contact

Work now at \(t=0\) and put
\(m_0=\max(|DE|,|O|,|R|^2,|2R|)<1\).
The first-row linearization (15) with \(p\ne0,c=0\) gives
\(|T|\le m_0\). This estimate uses no full-degree assumption.
If \(m_0>\epsilon\), the right side of the linearized equation is
\(b_*x^4+pxVJ_*\ne0\). The two terms cannot cancel by order.
Consequently \(W_{\rm o}\ne0\) and
\(pxW_{\rm e}=V^2 W_{\rm o}\), so \(\deg W_{\rm e}\ge10\).
Transport this coefficient to the tie and use (29). We obtain
\[
          m_0<\epsilon^{11/14},
\]
since \(1/2+2\tau\ge11/14\). The same strict bound holds if
\(m_0\le\epsilon\).

In the next calculation write \(\simeq\) for an error of norm
strictly below \(\epsilon^{8/7}\) at contact. By parity in (13),
\[
 3NxZ\simeq E^3DE+3NxEO+R^2x^4,\qquad
 3NxY\simeq E^2 Z .
\]
Indeed \(DZ-Z\) and \(DY\) have norms at most \(\epsilon m_0\).
After retaining the displayed terms, errors are bounded by
\(\max(m_0^2,\epsilon m_0,\epsilon|R|)\), and
\(|R|\le\sqrt{m_0}\). Hence
\[
 Y\simeq \frac{E^3}{3Nx}\Theta+
           \frac{R^2 x^2 E^2}{9N^2},\qquad
 \Theta=O+\frac{E^2DE}{3Nx}.                                      \tag{30}
\]
In degrees at least fourteen the left side has norm strictly below
\(\epsilon^{8/7}\) by (29), since \(1/2+6\tau>8/7\).
The second term does too, since the tail of \(E^2\) from degree
twelve has norm at most \(\epsilon^{4\tau}\) at contact.
If \(|\Theta|\ge\epsilon^{8/7}\), the largest maximizing degree
of \(E^3\Theta/x\) is at least \(12+3-1=14\) by multiplication of
reductions. This contradicts (30). Therefore
\[
 |O_3|,|O_5|\le\epsilon,\qquad |O_7|<\epsilon^{8/7},
 \qquad |Y_8|<\epsilon.                                            \tag{31}
\]
Here subscripts are coefficients. In degree eight of \(E^2DE\)
a diagonal square can only multiply \(4E_4\), and cross terms gain
a factor two. In degree six of \(E^2\) there is no diagonal square.
These facts give the last two estimates.

### Two estimates at later radii

At any radius of (29) put \(o=|O|\) and
\(M=\max(\epsilon^2,\epsilon o^2,|N|o)\). Then
\[
                        |DE|,\ |Y|^2\le M.                        \tag{32}
\]
In fact the even part of (13) is \(E^3DE-3Y^2\) up to terms of
norm at most
\(\max(M,o^2|DE|,\epsilon |Y|)\). To check this, combine
\(O^3DO-3O^4\) and \(-E^2O(DO+3O)\) using that \(DO\pm3O\)
has norm at most \(\epsilon o\). The other derivative terms come
from \(-EO^2DE,\ (E^2-O^2)DY,\ 2(Y+Rx^2)(M_{\rm old}+DY)\)
and \(2(Nx+Z)DZ\), where \(M_{\rm old}=EDE-O DO\).
The remaining products satisfy the same bound directly by (29).
If \(\max(|DE|,|Y|^2)>M\), the errors are strictly smaller.
At this scale \(DE\) is supported on degrees two modulo four,
whereas \(Y^2\) reduces on multiples of four. Since \(V\) is supported
on multiples of four there is no cancellation. This proves (32).

At the tie the leading coefficient of \(Y\) in degree 24 has norm
\(\epsilon\) by (6), because \(|12|^{1/2}=\epsilon\).
Thus \(L=|Y-O^2|\ge\epsilon\), since \(\deg O\le11\).
Also \(|C|=L,\ |DB|<\epsilon\) by (29). In (28) the first two
terms together have norm \(|Z|\), with leading reduction from
\(B DZ\) alone if \(Z\ne0\). This follows from \(|B|=1\),
\(|DZ|=|Z|\) and \(|DB-6C|<1\).
If \(|N|>\epsilon o\), divide (28) at scale \(|N|L\).
The left contribution \(V^2\) times the scaled reduction of \(Z\)
must equal a nonzero scalar times \(x\) times the scaled reduction
of \(Y-O^2\). The former, if nonzero, has degree at least 27,
the latter at most 25. Therefore
\[
                          |N|\le\epsilon o.                        \tag{33}
\]
At equality the same calculation at scale \(|N|L\) gives
\[
 V^2 W_*=(p_*x+c_*VJ_*)L_* ,
\]
where \(L_*,J_*\) denote reductions of \(Y-O^2,O\) at their own
norms, and both scalars are nonzero. Here and below \(W_*\) may
vanish if \(Z\) is smaller than the chosen scale. The factor in
parentheses has order one and is coprime to \(V\) away from zero.
So \(V^2/x\) divides \(L_*\). Since \(L_*\) is even of order at
least four, the quotient is odd of order at least one, and degree
at most one. In particular \(L_*\) would be a multiple of \(V^2\).
But \(Z\) has order at least three, so the displayed equation then
fails in order one. Equality in (33) is impossible.

When \(o>\sqrt\epsilon\) at the tie, (32) gives
\(|Y|\le\sqrt\epsilon\,o<o^2\). Thus \(L_*=J_*^2\) up to scale.
Now (28) at scale \(\epsilon o^3\) gives
\[
                         V\mid J_*^3 .                             \tag{34}
\]
Indeed the \(N\) term is strictly smaller, leaving \(V^2 W_*\)
equal to a nonzero multiple of \(VJ_*^3\).

### The intervening radius

Set \(t_*=3/14\), so \(|N|=\epsilon^{3/2}\) there if the tie
has not yet occurred. By (31), for \(0\le t\le t_*\) up to the
tie, the normalized coefficients of \(O\) in degrees three, five
and seven are strictly smaller than \(\sqrt\epsilon\)
(\(8/7-3t_*=1/2\)). If \(\tau\le t_*\), strict (33) forces
\(o>\sqrt\epsilon\) at the tie. Only degrees nine and eleven
can occur in \(J_*\). Its cube has at most six nonzero roots
counted with multiplicity, contradicting (34).

Suppose \(\tau>t_*\). At \(t_*\) we have \(V\) a monomial of
degree four. If \(o<\sqrt\epsilon\), (32) gives
\(|DE|\le\epsilon^2,\ |Y|\le\epsilon\). In degree sixteen of
the even equation at scale \(\epsilon^2\), the only contribution
is \(4E_4^4\), a contradiction. Indeed in the estimate for (32)
the terms involving \(O\) or \(Z\) are now strictly smaller, as
are the terms involving \(R\). Of the remaining terms \(E^3DE\)
gives the indicated coefficient, \(E^2DY\) would require \(8Y_8\),
and \(Y^2\) contributes nothing since \(|Y_8|<\epsilon\) by (31)
and this coefficient has unchanged norm. Thus \(o\ge\sqrt\epsilon\).
Only degrees nine and eleven can attain this norm. Both grow faster
than every lower odd degree until the tie. At the tie \(o>\sqrt\epsilon\), and again (34) is impossible. \(\square\)

## Transport of the odd coefficients

Continue with \(a=0\). There is a second distinguished radius, at which
the two multipliers of \(Y-O^2\) in (28) have the same norm. It is
useful to follow the odd part at **its own** norm, even when it
disappears from \(V\). In the coordinates at each radius put
\[
 b_N=|N|,\quad o=|O|,\quad l=|E|,\quad F=Y-O^2,\quad
 z=\frac{|Z|}{b_N},\qquad \lambda=\frac{o^3}{b_N}.
\]
Thus \(z=|T_{\rm o}|_\rho/(2\rho)\) in the original coordinates.
Its logarithmic slope is at least two and never decreases, since
\(Z_3\ne0\) and \(Z\) starts in degree three. The interval considered
below starts at the inner endpoint \(\rho_1\) of (12). There
\(b_N=\epsilon,\ o<1,\ |R|<\epsilon\), and the last bound persists.

**Theorem (transport and the leading coefficient).**
The odd part is nonzero. There is a unique \(\rho_c>\rho_1\) with
\(b_N=\epsilon o\). The following restrictions allow arbitrary
intermediate rows.

* On \([\rho_1,\rho_c)\) all dominant indices are even.
  The function \(\max(1,\lambda)\) is nondecreasing. Wherever
  \(\lambda>1\), one has \(z=o^2\). At every such tie the reduction
  \(J_*\) of \(O\) at its own norm is divisible by \(xV\).
  In particular a jump of size \(w\) requires a simultaneous jump of
  at least \(w\) in the odd indices. For \(d\equiv2,3\bmod4\) this
  regime occupies the entire interval.
* Wherever \(\lambda=1\) on this interval, either
  \(J_*^3\) is proportional to \(xV\), or
  \(\deg J_*>\deg V\) and \(\lambda\) immediately increases above one.
  Thus on an interval of equality the cubic propagates through
  every interior tie. The jumps there are divisible by twelve.
* If the largest maximizing index reaches \(d\) anywhere in
  \([\rho_1,\rho_c)\), then
  \[
                 v_2(d)=4,\qquad d\equiv 80\pmod{96}.              \tag{35}
  \]
* Beyond \(\rho_c\), wherever \(o>\epsilon^{1/4}\) (or just
  \(o>\sqrt\epsilon\) for \(d\equiv0,1\bmod4\)),
  \[
                       |Z|=\epsilon l o^3.                        \tag{36}
  \]
  On the open pieces there, if \(i,h,k\) are the maximizing
  indices of \(u,E,O\), respectively, then \(h+3k-2i\) is the
  maximizing index of \(T_{\rm o}\). Its values are nondecreasing
  even across gaps between such pieces. At a tie with \(o<1\)
  in this range, a jump \(w\) of \(u\) requires an odd-index
  jump of at least \(w/3\), rounded up to an even integer.

### Norms before the balance

The ratio \(b_N/o=2\rho/(U_\rho |O|_\rho)\), when defined, is
strictly decreasing to zero. Temporarily allow \(O=0\) and use
\(b_N>\epsilon o\) throughout in that case. Before equality we
have \(o<1,\ l=1\), since \(b_N\le\epsilon\). Thus \(V\) is even
and supported on a single class \(0\) or \(2\bmod4\), by the
endpoint argument and (19). Set \(D_0=\max(|DE|,o^2)\).
The estimates used with (28) above give the dichotomy
\[
 \begin{array}{ll}
 |F|\le\epsilon D_0, & z\le\epsilon D_0,\quad\text{or}\\
 |F|=z>\epsilon D_0, & F_*=V^2 K,\qquad \operatorname{ord}K\ge2 ,
 \end{array}                                                       \tag{37}
\]
where a star denotes reduction at the polynomial's own norm,
up to nonzero scalars. Indeed the \(Z\)-terms have norm \(|Z|\)
with initial form from \(B DZ\). Apart from \(-3NxF\), the other
terms divided in norm by \(b_N\) are bounded by
\[
 \max(\epsilon D_0,\epsilon^2 |F|,
      (\epsilon o/b_N)|F|, \epsilon o\sqrt z).
\]
Here \(|R|^2\le b_N^2 z\) by the fourth coefficient. If
\(\max(z,|F|)>\epsilon D_0\), these errors are strictly smaller
than that maximum. The resulting identity \(V^2 Z_*\sim x F_*\)
gives (37) by the order of \(Z\). We write \(\sim\) for equality
up to a nonzero constant in the residue field.

If the class is two, (22) and the endpoint calculation give
\(|Y|=\sqrt\epsilon,\ \overline{Y/\pi}=V^2\).
If \(o^2\le\sqrt\epsilon\), then \(F\) still has this norm and
its scaled reduction still has the term of degree
\(2\operatorname{ord}V\). A square of an odd polynomial has
exponents two modulo four. This contradicts (37).
So \(o^2>\sqrt\epsilon\), giving \(\lambda>1\).

In class zero (32) holds with
\(M=\max(\epsilon^2,\epsilon o^2,b_N o)\) throughout this interval.
Its proof uses only the even expansion, \(|R|<\epsilon\),
\(b_N\le\epsilon\), the class of \(V\) and the bounds on \(Y,Z\)
from (18), all valid here. If \(\lambda>1\), then
\(o^2>\epsilon\) and \(M<o^4\). Thus in either class when
\(\lambda>1\) we have \(|Y|<o^2,\ |F|=o^2>\epsilon D_0\).
Now (37) gives \(z=o^2\) and \(xV\mid J_*\).
On an open piece with indices \(i,k\) this gives \(k\ge i+1\),
so \(o\) increases and \(\lambda\) increases strictly. Continuity
and the finite number of pieces give the asserted monotonicity.
At a tie take degrees minus orders in \(xV\mid J_*\) to get the
jump bound.

### When the cubic propagates

Suppose \(\lambda=1\), necessarily in class zero. Then
\(o^2>\epsilon,\ |DE|\le o^4,\ |Y|\le o^2\) by (32).
At scale \(o^4\) the even equation retains only
\[
                 E^3 DE-3Y^2+3NxEO .
\]
Indeed \(o^4>\epsilon^2,\epsilon o^2\), and the terms involving
\(Z\) are smaller by \(|Z|<\epsilon\). The derivative contributes
only in class two. If \(e=\deg V,\ k=\deg J_*\le e\), the class
zero projection therefore bounds the degree of the reduction of
\(Y\) at scale \(o^2\) by \((1+e+k)/2\). Thus \(|F|=o^2\)
is impossible by (37), which would require degree at least \(2e+2\).
With \(Y\) now reducing to the square of \(J_*\) at this scale,
the class two equation would require \(V^2\mid x(J_*)_1\),
where the subscript selects degree one modulo four. This forces
\((J_*)_1=0\) by degree, and the remaining equation gives
\(J_*^3\sim xV\). If \(k>e\), the right slope of \(\log\lambda\)
against \(\log\rho\) is \(3k-e-1>0\). On an interval of equality the cubic
therefore holds also at interior ties, and the width is divisible
by three as well as by four.

### Reaching full degree

Suppose full degree is attained before the balance. Move slightly
outwards, so that \(V\) is a monomial of degree \(d\), necessarily
even, and \(\deg O<d\). Throughout the remaining interval before
balance, (37) gives \(|F|,z\le\epsilon D_0\) by degree, and
\(|R|\le b_N\sqrt{\epsilon D_0}\). If \(o^3<b_N\), including
\(o=0\), repeat the even expansion at scale
\[
                      \max(|DE|,\epsilon |R|,b_N o,o^4).
\]
As in the full endpoint proof, only \(E^3 DE, -3O^4, 2Rx^2 E^2\)
and \(3NxEO\) can contribute. In particular \(\epsilon D_0\)
is strictly below this scale since \(\epsilon o<b_N\), and
\(|Z|\le b_N\epsilon D_0\). The fourth power disappears and
the other three have distinct degrees as in that proof. This
contradiction also rules out \(O=0\), since it would allow the
interval to extend to full degree. The case \(o^3>b_N\) would
require \(\deg O>d\). Thus \(o^3=b_N\) until balance and
\(d=3k-1\) with the same odd maximizing index \(k\) throughout.

At \(\rho_c\), by continuity,
\[
 o=\sqrt\epsilon,\quad b_N=\epsilon^{3/2},\quad
 |DE|\le\epsilon^2,\quad |F|\le\epsilon^2,\quad
 |R|\le\epsilon^{5/2},\quad |Z|\le\epsilon^{7/2}.
\]
Write \(p=\overline{N/(2\pi)},\ J_c=\overline{O/\pi}\),
\(F_c=\overline{F/4},\ Z_c=\overline{Z/(8\pi)}\).
Here \(V\) is still a monomial. The order of \(J_c\) is \(k\),
since that index dominates immediately to the left. Additional
terms of larger degree are allowed. The coefficient at degree
\(3k\) in \(J_c^3\) equals that in \(pxV\), by the cubic with
these normalizations on the preceding interval. Indeed the
ratio of the two coefficients before reduction is unchanged by
rescaling, since \(3k=d+1\).

Divide (28) by \(8\pi\) and reduce. Since
\(DB-4Rx^2=2EDE+2O DO+2DF\), the result is
\[
                 V^2 Z_c=pxJ_c^2+(px+VJ_c)F_c .                  \tag{38}
\]
After division by \(px\), the left side has order at least
\(2d+2\). The multiplier \(VJ_c/(px)\) has positive order
\(d+k-1\). Inverting \(1+VJ_c/(px)\) through degree \(2d\) gives
\[
                F_c\equiv J_c^2+VJ_c^3/(px)\pmod{x^{2d+1}} .
\]
The second term starts in degree \(2d\), with the coefficient
of \(V^2\). The first has smaller degree. This computation
explains why additional odd rows cannot change the comparison.
Consequently \(|Y_{2d}|=\epsilon^2\), and (6) gives
\(|d|^{1/2}=\epsilon^2\). Combining \(v_2(d)=4\) with
\(d\equiv2\bmod3\) proves (35).

### After the balance

At \(\rho_c\) we have \(l=1\), since \(b_N<\epsilon\). The ratio
\(b_N/(l o)=2\rho/(|E|_\rho |O|_\rho)\) strictly decreases.
Hence \(b_N<\epsilon l o\) afterwards, even when the dominant
index is odd. For \(o>\epsilon^{1/4}\) we have
\(|F|=|C|=o^2>\sqrt\epsilon\). In the additional range
\(\sqrt\epsilon<o\le\epsilon^{1/4}\) with \(d\equiv0,1\bmod4\),
\(V\) is even of class zero. Now (32) gives \(|Y|^2\le
\epsilon o^2<o^4\), so again \(|F|=|C|=o^2>\epsilon\).
In (28), \(B\) has norm one
and \(|DB|\le\epsilon\). Thus \(6EO C\) strictly dominates all
other terms free of \(Z\), proving (36). In original coordinates
this reads
\[
            |T_{\rm o}|_\rho=
            \epsilon |E|_\rho |O|_\rho^3/U_\rho^2 .
\]
Taking slopes proves the assertion, including comparison across
separated pieces since the left side is a single polynomial norm.
When \(o<1\) on the tie, both neighboring indices are even, so
\(\Delta h=\Delta i=w\) and \(3\Delta k\ge w\).
Equivalently (28) gives \(V\mid J_*^3\) there. \(\square\)

The two primes give compatible tests in (35). Indeed \(j=d-1\)
is one modulo three there. For every \(d=80+96t\), \(t\ge0\),
either root of (6) in a number field satisfies the dyadic test
and has \(|\alpha|_3=|3|_3^{1/2}\) at every place above three,
by \(3(\alpha-1)^2=4d\alpha^2\). This verifies compatibility
of the scalar conditions only. The [further even equation](GGV_FREE_BOUNDARY.md#a-further-coefficient-at-balance)
rules out full degree anywhere on \([\rho_1,\rho_c]\), including
at balance. Indeed \(a=b=0\) gives \(\sigma=0\) in (51), and
\(\epsilon o\le b_N\le\epsilon\) on this interval.


## Counting the terminal discs

For \(a=0\) the descent from an odd cluster of multiplicity \(m\)
in (12) can select an **odd** number \(q_\beta\) of disjoint terminal
discs, \(1\le q_\beta\le m\). In fact follow every pole at each
strict split in (27). The proper function \(Z=\bar C/\bar H\)
there has degree difference one, with leading term \(\beta/z\)
at infinity by \(\beta Z'=Z^2\). Each finite pole is simple with
residue \(\beta\) by the same equation. Partial fractions therefore
give an odd number of poles. Each supplies a distinct residue disc
on which the slope relation continues. The finite set of centres
and breakpoints in the descent proves termination along each branch.
An odd sum of odd numbers is odd, starting with one at each terminal
disc. The argument counts the selected discs and does not assert
that all other residue classes are empty.

All selected discs have radius strictly smaller than the absolute
value of their centres. Those arising at different radii of the
original Newton polygon therefore cannot meet. Different residue
classes at the same radius are disjoint too. At each root \(\beta\)
there are \(2m\) roots of \(A\) in the parent class by
\(\bar A=V^2\), and each selected disc accounts for two.
This proves the upper bound. In particular the total over all ties
in (12) satisfies
\[
  \sum q_\beta\le d-i_{\rm in},\qquad
  \sum q_\beta\equiv d-i_{\rm in}\pmod 2 ,
\]
where the sum uses only odd clusters and \(i_{\rm in}\) is the
first dominant index on (12). Indeed the sum of *all* cluster
multiplicities at a tie is its width. There is no nesting between
terminal discs from different transitions and this count alone
never demands more roots than the available widths.

## The endpoint with nonzero cubic coefficient

Return to (18), allowing \(a\ne0\). At the inner endpoint write
\(s=\operatorname{ord}V\ge2\). In the original normalization
\(n=r=1\), compare \(|a|^2\) with \(2\rho\) there. The \(b\)-term
has already been excluded. The three regimes are therefore
\[
 \begin{array}{c|c}
 |a|^2<2\rho & f=0,\ g\ne0\\
 |a|^2=2\rho & f g\ne0\\
 |a|^2>2\rho & f\ne0,\ g=0 .
 \end{array}
\]
The first case is the single even class proved at (23). In both
remaining cases we have
\[
 V\mid H,\qquad
 V\mid J(gx+IJ),\qquad
 J=0\ \Longrightarrow\ V=I_0,\ H\in\{0,fI\},\ W=0.                           \tag{39}
\]
In the middle case every odd multiplicity away from zero is
simple and satisfies \(g=\beta V'(\beta)^2\). In the last case
there are no simple nonzero roots. For a purely odd \(V\) only
the last case is possible, with \(V=J_1\) or \(V=J_3\).

To prove this, add the two equations of (18), obtaining
\[
 H^2+fVH+VJ(gx+IJ)=V^2(II_2+JJ_1+W).
\]
At a root of multiplicity \(m\) of \(V\), the order of \(J=xV'\)
is at least \(m-1\). If \(H\) had order below \(m\), its square
would have strictly smaller order than any other term. Division
by \(V\) proves the second divisibility. At an odd nonzero root
the order of \(J\) is exactly \(m-1\), so \(gx+IJ\) vanishes there.
For \(m>1\) this forces \(g=0\), and for \(m=1\) it gives the
stated nonzero value.

For \(J=0\), put \(K=H/I\), an even polynomial. Then
\(K^2+fK=I I_2\), so \(\deg K\le\deg I\) when nonzero.
Projection to class two gives \(fK_2=I_0 I_2\).
Both parts of \(I\) cannot be present by degree, since neither
has a constant term. If only \(I_2\) occurs then \(K_2=0\) and
the top degree of \(K^2\) is a multiple of eight, whereas that
of \(I_2^2\) is four modulo eight. Thus \(I=I_0\) and \(K=0\)
or \(f\). Both choices of \(H\) satisfy (18) with \(W=0\).

For \(I=0\), (18) gives \(H^2=J^3 J_1\). Projection to class two
gives \(J^2 J_1 J_3=0\), hence \(H=J^2\) or \(0\), respectively.
The odd equation gives \(W=gx+fH/J\), and the order of \(W\)
forces \(g=0\). These are tests of the first reductions only.

## What remains

The earlier tests through (27) allow even jumps. Here is a polynomial
test of their joint scope, including the first linear correction. Use the
coordinates **after** scaling to the contact (11), take \(a=0\),
\(N=1,\ R=2\), and choose \(\lambda,\eta\) of norms
\(2^{-7/4},2^{-4/3}\). Take \(d=12\), either root \(\alpha\) of (6)
and
\[
 \begin{split}
 u&=\lambda x^3+x^4+\eta x^{12},\\
 T&=-4x^3/3+\lambda(x^7+x^{14})+
                  (\alpha-1)\eta^2x^{24}/2 .
 \end{split}
\]
Define \(A\) from \(T\) as in (13). This is the scaling \(x\mapsto
2x\) from \(n=r=1\). The jets, degree-four relation and leading
identity hold. At radius one \(V=x^4\) and \(S=0\). In the
first-row calculation at (15) the maximum is \(|\lambda|\),
\(J_*=x^3\), and \(W=x^7+x^{14}\) indeed gives \(L(W)=x^8\).
The incoming degree on (12) is four. In these coordinates
\(|N|=\epsilon\) first occurs outwards at radius \(2^{1/7}\).
The only further transition is \(4\to12\) at \(2^{1/6}\), with
one nonzero root of multiplicity eight. From \(2^{1/7}\) onwards
the norms of \(T_{\rm e},T_{\rm o}\) divided by the squared
norm of \(u\) are strictly below \(\sqrt\epsilon,\epsilon\):
the degree-fourteen term peaks at \(2^{-3/4}\), the degree-twenty-four
term is at most \(1/2\), and the odd ratios decrease from radius one.
Thus \(H=W=0\) in (18), as required for these class-zero forms.
The bounds at original radius one also hold by the degree-twelve
term. Yet (13) fails, for example in degree five where
\(4R[x^3]T=-32/3\) is the entire coefficient.
The theorem above rules out **all** repairs retaining this direct
transition, even if the contact parameters, the tie radius and the
coefficients of every intermediate row are allowed to vary.

For \(a=0\) the monotonicity before \(\rho_c\) does not force
entry into the cubic relation. A path can also leave that relation
with an odd maximizing index above the current even degree.
After \(\rho_c\) the slope of \(T_{\rm o}\) remains nondecreasing
but (36) need not identify it when the odd part is small. A uniform
obstruction would have to control these coefficients, the paths reaching
full degree only after balance and the mixed endpoint forms for \(a\ne0\).
Even at degree twelve other paths and nonzero \(a\) remain open.
No conclusion \(B>20\) follows.

## Algebra checks

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_ggv_dyadic.py
~~~

The [checker](verify_ggv_dyadic.py) expands (13) from (5), checks
the degree-four jet, the reductions and shifts in (16), (17)–(20)
and the mixed example with and without its odd correction. It also
checks the quotient formulas, the simple-root calculation in (23),
the translated residuals and the leading and failed coefficients of
the degree-twelve example. It also checks (28), the linear terms in
(30), the even expansion used in (32) and controls for (33)–(34).
The transport checks expand (38) after the change to \(F\), test
a higher odd row, reject a missing top coefficient, and check the
combined equation for (39). These are local symbolic checks. The Gauss
bounds, transitions and descents are written arguments.
