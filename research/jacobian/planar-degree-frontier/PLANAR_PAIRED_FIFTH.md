# Comparing two degree-five bases at the same corner

**Theorem PlanarDegree185OneRow.**
If a characteristic-zero plane Keller pair of maximum
total degree at most 185 is noninvertible, a minimal
representative over \(\mathbb C\) has degrees \(135,180\)
and is in row I of the
[degree-180 census](PLANAR_TOTAL_DEGREE_180.md#census-with-earlier-faces-retained).
Its supports are in rectangles with vertices \(u(12,33)\)
present for \(u=3,4\). After centering, its \((3,-1)\)-tops
are proportional to the corresponding powers of
\(y^{-3}t(t-D)^{11}\) with \(t=xy^3,\ D\ne0\).

By the [two-row reduction](PLANAR_ELEVENFOLD_RECIPROCAL.md)
it suffices to exclude row A. Its total degrees \(120,180\)
preclude a direct application of the
[fifth-corner exclusions](PLANAR_TOTAL_DEGREE_179.md#the-triple-root-at-the-fifth-slope).
In particular the standing data of
[Niedbala Giraudin's family F2](sources/niedbala-giraudin-f2-2611.00685v1.pdf)
impose different total degrees. We will use the subtraction
at the fifth face on **two** sides. A square root has a
common polynomial part on both sides. The first coefficient
beyond that part will be decisive.

## The two directions

**Lemma PlanarPairedFifthChart.**
Suppose a complex plane Keller pair has the data of row A.
More precisely, assume the rectangles with vertices \(u(10,50)\)
present for \(u=2,3\) and highest forms proportional to
powers \(u\) of
\[
  y^{-10}t_6^5(t_6-C)^5,\qquad
  y^{-5}t_5 H_4(t_5),\quad t_i=xy^i,\qquad C H_4(0)\ne0
\]
at weights \((6,-1),(5,-1)\), respectively. Here \(H_4\)
is quartic of partition \((2,1,1),(2,2)\) or \((3,1)\).

Then there are polynomials \(U,V,W\) in \(X,Y\), of bidegrees
\((10,10),(15,15),(9,9)\) with coefficients at the upper
vertices \(1,1,w\) respectively, \(w\ne0\), such that
\[
     J_{X,Y}(U,V)=K(X-Y+c)^3,\quad K\ne0,\qquad
     W=V^2-U^3+eU+e_0                                      \tag{1}
\]
with constants \(K,c,e,e_0\).
The \(Y\)-leading base, defined by \([Y^{10}]U=f(X)^2\)
with \(f\) monic, has a simple root. We allow independent
translations in \(X,Y\), changing \(c\).

**Subtraction.** Normalize the outputs to be exact powers
of the second base there, taking the quartic monic. Use the
[polynomial identity at the fifth face](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-polynomial-identity-at-the-corner-520)
with \(a=2,b=3\). It subtracts terms of abstract weights
less than six from the difference of the square and cube.
The result \(W\) has \((5,-1)\)-weight nine, with coefficient
polynomial of degree nine in \(t_5\), the product of the
degree-five base and its degree-four bracket mate.
Completing the square in the second output and translating
the first by a constant gives the expression in (1), with
\(U,V\) still a Keller pair in \(x,y\). These adjustments
preserve both leading faces and the rectangles. Write
\(\kappa=J_{x,y}(U,V)\). Then \(J_{x,y}(U,W)=2\kappa V\).

At the first face \(W\) has weight at least 18, since
\(x^9 y^{36}\) occurs. Its leading form commutes with the
first top of \(U\) since \(20+18-5>30\).
In \(v=1/y,\ t_6=x/v^6\) the top of \(U\) is proportional
to \((v^2 t_6(t_6-C))^{10}\). By the homogeneous bracket
equation and the simple roots of \(t_6(t_6-C)\), the top
of \(W\) is a power \(j\) of the same inner expression up
to scaling. Its term at the lower exponent of \(t_6\)
has fifth weight \(j\), so \(j\le9\). Thus \(j=9\).
In particular \(W\) contains \(x^{18}y^{90}\).

The \(x\)-degrees of \(U,V\) are 20 and 30 with leading
coefficients proportional to \(y^{100},y^{150}\).
If \(d=\deg_x W\ge18\), the leading \(x\)-bracket with
\(U\) vanishes by \(20+d-1>30\). This forces the
\(x\)-leading coefficient of \(W\) to be proportional to
\(y^{5d}\), so \(d\le18\) by the first face. Likewise
\(D=\deg_y W\ge90\) gives a commuting \(y\)-top since
\(100+D-1>150\). Its coefficient is proportional to the
\(D/100\) power of the \(y\)-leading coefficient of \(U\),
hence has \(x\)-degree \(D/5\). Thus \(D=90\).

**Removing earlier shifts.** Follow the weights \((-s,1)\)
from \(s=0\) to five. Until a tie, the three weight values
are \(20(5-s),30(5-s),18(5-s)\). Include a possible tie at
zero. At a first tie \(s<5\) both top brackets with \(U\)
vanish, by
\[
            50(5-s)>1-s,\qquad 8(5-s)>1-s.
\]
Thus the coefficient polynomials in \(xy^s\) are powers
\(10,15,9\) of a common quadratic up to constants. Indeed
the normalized logarithmic derivatives agree, and the
three exponents have gcd one. A tie in any member is a
tie in all three.

A single distinct root forces integral \(s\) by adjacent
terms. Remove this shift in \(x\) and continue, preserving
the two original faces, the upper \(x\)-coefficients
and the bracket identities in the Laurent ring.
For a genuine split the quadratic has two simple roots.
The [opposite rational primitive test](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side)
would require a rational solution of
\[
       B'-\frac{1-s}{10-2s}(F'/F)B=1
\]
for the quadratic \(F\). For \(0\le s<1\) poles are
impossible and comparison at infinity precludes two zeros.
At one only an earlier constant translation is possible,
so the polynomial slope-one residue argument there applies.
Above one a pole requires \((s-1)/(10-2s)\) a positive
integer, and without poles comparison at infinity again
fails. The slope is integral or half-integral by the
quadratic powers with coprime exponents. Up to \(7/2\)
the ratio is less than one, and at \(4,9/2\) it is
\(3/2,7/2\). This exhausts the possibilities.

It follows that
\[
               x=v^5 Z+g(v),\qquad \deg g\le4
\]
gives polynomial outputs in \(Z,v\), by the weight bound
at five. The Jacobian of the first two is \(-\kappa v^3\).
Their ordinary tops and that of \(W\) are proportional to
\((Z(Z-Cv))^{10,15,9}\), meaning the three respective powers.
The degrees in \(v\) at fixed \(Z\) are \(10,15,9\)
by the fifth face.

**The other direction.** At \(Z=Cv\) put \(Z/v=C+\tau\)
and give \(\tau\) weight \(-s\) with \(v\) of weight one.
Right after zero the weights are \(10(2-s),15(2-s),9(2-s)\).
A first tie at \(0<s<1\) would give commuting tops with
\(U\) in both brackets. Indeed the Jacobian in \(\tau,v\)
is proportional to \(v^4\), and \(4(2-s)>5-s\) suffices
for the second bracket, the first being strict as well.
Now the common base is **linear** in the residual variable.
Adjacent powers would force integral \(s\).
Thus the same upper degrees \(10,15,9\) hold at fixed
\(Z-Cv\) by taking \(s=1\).

Use \(X=Z,\ Y=Z-Cv\). The two degree bounds give the
bidegrees, the ordinary tops give the upper vertices,
and the bracket gives (1). The coefficient at \(Y^{10}\)
is proportional to \((X H_4(X))^2\), since the earlier
shifts are smaller than \(v^5\). Scale \(U,V,W\)
compatibly to make the first two vertices monic. This
is possible since their leading square and cube agree
by the degree of \(W\).

## The common square root

**Lemma PlanarPairedFifthRoot.**
Under (1) with the bidegrees and vertices in the chart
lemma, write the formal square root of \(U\) at the
corner with initial term \(X^5Y^5\). Then
\[
       \sqrt U=H+\sum_{i,j<0} d_{ij} X^iY^j
\]
for a polynomial \(H\) of bidegree \((5,5)\).
For \(R_0=U-H^2\) we have bidegree at most \((4,4)\).
The coefficient \([Y^4]R_0\) vanishes unless the
\(Y\)-leading base \(f\) has a triple root. With that
root at zero the coefficient is a constant times \(f/X\).
The same assertions hold with \(X,Y\) exchanged.

**Local data.** Work at large \(Y\) with \(X\) free.
Equation (1) yields leading coefficients \(f^2,f^3\)
for \(U,V\), with \(f\) monic of degree five. Put
\(G=[Y^9]W\). From \(J(U,W)=2K(X-Y+c)^3 V\) we get
\[
       5 f G'-9f'G=K f^2,\qquad
       G=f B,\qquad 5B'-4(f'/f)B=K .                         \tag{2}
\]
At a root of multiplicity \(l\) the order in \(G\)
is \(l+1\), by comparing the first nonzero terms.
In particular \(B\) is polynomial of degree four,
with leading coefficient \(w\). Exchanging variables
preserves \(K\) in (2), since the sign of the Jacobian
and the sign of the leading cube both change.

Here are the local slope details, including the possibility
that the other base has just one root. Translate a root to
\(a\) and use \(X=a+\phi(1/Y)+\xi Y^{-s}\) with earlier
integral shifts in \(\phi\). Put \(E=5-ls\). Until the
first tie the first two weights are \(2E,3E\). Their
bracket requires \(5E\ge4-s\), since the cubic in (1)
has leading term \(-K Y^3\) throughout. At a simple root
the strict inequality up to \(s=5\) gives a linear base
at every earlier tie and only integral shifts. Thus one
can reach \(s=5\) with both weights zero.

For \(l\ge2\) the
[fifth-face argument](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-polynomial-identity-at-the-corner-520)
works as follows. A tie must occur before \(5/l\).
At that tie the weight of \(W\) is at least
\(\omega=E+4-s\) by its term of local degree \(l+1\),
and its leading coefficient has degree at most \(l+1\).
If \(5E>4-s\), the first two tops use powers two and
three of a degree-\(l\) polynomial \(A\). A higher weight
of \(W\) would imply commutation and hence weight at most
\(E(l+1)/l<\omega\). At equality its coefficient \(D\)
satisfies
\[
         D'-(\omega/E)(A'/A)D=\text{const}\cdot A
\]
with nonzero constant. Since \(\omega/E>1\), at every
root of \(A\) of multiplicity \(h\) the order of \(D\)
is at least \(h+1\). There is just one root by degree,
so the shift is integral and restores all three local
monomials. Only finitely many such shifts precede \(5/l\).

At \(5E=4-s\) we have \(s=21/(5l-1)\) and a nonzero
constant weighted bracket on polynomials of degrees
\(2l,3l\). At least one constant term is nonzero.
Thus the denominator divides \(2l\) or \(3l\) by the
integral lattice. For \(l=4,5\) the denominators are
\(19,8\), both impossible. For \(l=2,3\) the slopes
are \(7/3,3/2\), respectively. This proof uses only
the leading term of the cubic Jacobian at each tie.

**Orders of the coefficients.** Expand
\(\sqrt U=\sum_{d\ge0} L_d(X)Y^{5-d}\) with \(L_0=f\).
These coefficients are rational functions with possible
finite poles only at roots of \(f\). After the integral
shifts at a given root the coefficient of \(Y^{10-d}\)
in \(U\) has order at least \(2l-d/s\) in the centered
variable by the slope bound. The square-root recursion
therefore gives order at least \(l-d/s\) for the shifted
\(L_d\), dividing by twice the leading coefficient of
order \(l\) at each step. For \(d\le5\) this lower bound
is strictly greater than \(-1\) for each of the three
slopes. For \(d=6\) only the triple root can give a pole,
of order at most one. These conclusions hold before shifting
as well. Undoing the shift adds only derivatives of earlier
regular coefficients through the indicated index.

The expansion at the corner is the binomial series after
factoring \(X^{10}Y^{10}\) from \(U\), in the two inverse
variables. Grouping by either inverse variable gives the
one-variable square root just used, by uniqueness with
the specified initial term. Since the coefficients at
nonnegative \(Y\)-powers are polynomial in \(X\) and
conversely, both polynomial parts agree with the same
\(H\). Thus \(L_6\) vanishes at \(X=\infty\), and is zero
or a constant divided by \(X\) after centering the triple
root. Now \([Y^4]R_0=2f L_6\). This proves the lemma.

## From the first negative coefficient to a quadratic

**Proposition PlanarPairedFifthExclusion.**
No pair has the data of row A in the chart lemma.

With the preceding notation put
\[
  S_0=V-H^3-\tfrac32 H R_0,\qquad
  T_0=8H S_0-3R_0^2+4e .
\]
In each variable \(S_0\) has degree at most three.
Indeed \(V-U^{3/2}\) has degree at most \(-5\) by (1)
and division by \(V+U^{3/2}\), and expansion of
\((H^2+R_0)^{3/2}\) after the first two terms starts
in degree at most \(2\cdot4-5=3\). Direct expansion gives
\[
 W=\tfrac14 H^2 T_0+\tfrac18 R_0^3+\tfrac38 R_0 T_0
                       -\tfrac12 eR_0+S_0^2+e_0.             \tag{3}
\]
Since \(\deg W=9\) in each variable and \(\deg H=5\),
this gives degree at most two for \(T_0\) in each variable.

**The two triple roots.** If \(\deg_Y R_0\le3\),
(3) forces \(T_0=0\) and \(G=[Y^9]W\) is a cube
up to a scalar. But the first base has a simple root,
giving order two in \(G\) by (2). Therefore this base
has a triple root. Translate it to zero. Write
\[
         f=X^3 h,\quad h=X^2+\alpha X+b,\qquad
         [Y^4]R_0=k X^2 h,\qquad kb\ne0 .
\]
Here \(h\) is squarefree since the other two roots in
this base are simple. In particular \([X^4Y^4]R_0=k\).
Thus the exchanged base also has a triple root by the
common square-root lemma, and the same \(k\) applies
in both directions. Translate the other triple root to
zero. These translations are compatible with taking
the polynomial part since strictly negative powers stay
strictly negative. The other quadratic may at this stage
have a double root.

Put
\[
   R_0=k M,\quad S_0=\tfrac38 k^2 N,\quad T_0=-\tfrac12 k^3 T,
   \qquad \delta=k/6,\quad \epsilon=-4e/(3k^2).
\]
Thus
\[
        HN=M^2-\delta T+\epsilon,\qquad
        M^3-H^2T=\tfrac8{k^3} W+\text{terms of bidegree at most }(6,6).
                                                                    \tag{4}
\]
The top coefficients in \(Y\) are
\[
    H_5=X^3h,\qquad M_4=X^2h,\qquad T_2=h,\qquad N_3=Xh
\]
by the degrees twelve and eight in (4). Also
\[
       D=N^2-MT,\qquad \deg_Y D\le3,\qquad
       D_3=\tfrac8{k^3}\,B/X.                                \tag{5}
\]
Indeed \(H^2D=M(M^3-H^2T)+2M^2(-\delta T+\epsilon)
+(-\delta T+\epsilon)^2\); take degree thirteen.
The same formulas apply with the variables exchanged,
using the corresponding \(h,B\).

**Comparing the quadratics.** We first work in
\(\mathbb C(X)[Y]\). Put
\[
   A=XY+\lambda,\quad L=N-AT,\quad J=M-A^2T-2AL,\quad
   Z_0=H-A^3T-3A^2L-2AJ ,
\]
where \(\lambda=[Y^2](N-XYT)/h\) is regular at \(X=0\).
These substitutions give
\[
     D=L^2-JT,\qquad Z_0 N=(AL+J)^2-\delta T+\epsilon .        \tag{6}
\]
The choice makes \(\deg_Y L\le1\), so \(\deg_Y J\le1\)
by (5), and then \(\deg_Y Z_0\le1\) by (6).
Write
\[
 T=hY^2+tY+t_0,\quad L=lY+m,\quad J=jY+p,\quad Z_0=zY+u.
\]
Every coefficient is regular at zero. From (5) and
the two highest coefficients of the second identity in
(6) we obtain
\[
 -jh=\tfrac8{k^3} B/X,\qquad
 z=Xl^2/h,\qquad
 u=\frac{2l(Xm+\lambda l+j)}{h}
                      -\frac{l^2(Xt+\lambda h)}{h^2}.
\]
In particular \(z(0)=0\). Compare the \(Y^2\) coefficient
of that identity at \(X=0\). There \(u\lambda h\)
equals \((\lambda l+j)^2-\delta h\). Substituting \(u\)
yields \(j(0)^2=\delta b\). Consequently
\[
                \frac{B'(0)^2}{w^2 b^3}
                     =\frac{\delta k^6}{64 w^2}               \tag{7}
\]
is the **same in both directions**.

If \(h\) is squarefree, write \(B/w=Xh(X)(X+d)\)
by (2). The quadratic and linear coefficients of (2)
give \(\alpha+5d=0,\ 6\alpha d+2b=0\).
Thus \(b=3\alpha^2/5\) and the left side in (7) is
\(1/15\). If \(h=(X-a)^2\) with \(a\ne0\), rescaling
\(X\) by \(a\) and retaining monic factors does not
change that ratio, so take \(a=1\).
Here \(B/w=X(X-1)(X^2+dX+e_1)\). Equation (2) gives
\(5d+3=0,\ 2d-10e_1=0\), and the ratio is \(9/625\).
These numbers differ. The first quadratic was squarefree,
so both are squarefree.

**A single polynomial translation.** We can now use
(6) simultaneously in the polynomial ring. First take
\(\lambda=0\) in the definitions. Then \(L\) has
bidegree at most \((2,2)\) since \(N_3=Xh\) and the
same leading cancellation holds on the other side.
The first identity of (6) gives the same bound on \(J\).
Comparing fourth powers of \(Y\) gives \(L_2^2=J_2 h\).
Squarefreeness and degree at most two force \(L_2\)
to be a constant times \(h\). This constant is
\([X^2 Y^2]L\), the same for the exchanged comparison.

Now take this common constant for \(\lambda\), recomputing
\(L,J,Z_0\). They are polynomial and each has bidegree
at most \((1,1)\) by the same degree comparisons in (6).
The formula \(z=Xl^2/h\) requires \(h\mid l^2\) since
\(h(0)\ne0\). But \(l\) has degree at most one, so
\(l=0\). The exchanged formula likewise shows that
\(L\) is constant. The right side in the second identity
of (6) now has bidegree at most \((2,2)\).
As \(N\) has degree three in both variables, \(Z_0=0\).
This gives
\[
                       (AL+J)^2=\delta T-\epsilon .
\]
At \(Y^2\) the right side has coefficient \(\delta h\),
which cannot be a square. This contradiction proves the
proposition and hence the theorem.

## Scope and verification

The reduction leaves row I open. The inversion bound in
this argument remains 179. The local order estimates,
the comparison of two Laurent expansions and the degree
arguments are written proofs. Run **python3 verify_paired_fifth.py**
here with SymPy to check the split list, scalar fractions,
polynomial identities and the two numerical ratios.
These are internal checks of the indicated calculations.
