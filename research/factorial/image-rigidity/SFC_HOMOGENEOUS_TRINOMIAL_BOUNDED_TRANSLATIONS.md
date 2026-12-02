# Signed trinomial remainders with bounded translations

Let the three exponent columns have common total degree \(D=L+H+d\)
and left exponents \(L,L+a,L+d\), with \(L,H\ge0\) real and
\(a,d-a\) positive integers. Write \(S=-R\) for the
[initial signed remainder](SFC_HOMOGENEOUS_TRINOMIAL_SHORT_SPANS.md),
eliminating the last column.

**Theorem.** For every real \(B\ge0\), there is an explicit degree
cutoff above which \(S>0\) for every \(0\le L,H\le B\).
One can take
\[
 A=\left\lceil(\sqrt{B+1}+6)^2\right\rceil,\qquad
 \delta=\frac1{2(A+1)(A+2)},\qquad \lambda=\frac1{32(A+1)^2}
\]
and impose both
\[
 D\ge4A+2,\qquad
 2304 e^{-(D+2)/8}<\frac{\delta^2\lambda^4}{2}.
 \tag{1}
\]
Increasing \(A\) preserves the sufficiency of (1). In particular
this gives a finite exact test in any prescribed box of ordinary
translations. The cutoff on \(D\) in (1) is \(O(B+1)\).

This extends the every-span origin sign to bounded translation boxes
above an explicit threshold. The separate
[effective global degree reduction](SFC_HOMOGENEOUS_TRINOMIAL_AXIS_DEGREE_SIEVE.md)
bounds the degree of a failure for the two-remainder common-zero test.
Here the specific remainder has a strict sign, and the bound is
elementary on the specified box.

## A pair on the same side of the midpoint

Put \(f_e(t)=t^e(1-t)^{D-e}/B(e+1,D-e+1)\), where \(B(\cdot,\cdot)\)
denotes the beta function. For two exponents \(s<t\le A\) with
integer gap \(t-s>0\), assume \(D\ge4A+2\). The functions
\(f_s,f_t\) represent a pair near the left axis. Reflection gives the
same integrals for a right-axis pair. Divide each integral of a
product of \(m\) densities by \((D+2)^{m-1}\), which preserves every
remainder sign. Write
\[
 z=\langle f_s^2\rangle,\quad y=\langle f_t^2\rangle,\quad
 r=\langle f_s^3\rangle,\quad q=\langle f_t^3\rangle,\quad
 u=\langle f_sf_t\rangle,\quad
 v=\langle f_sf_t^2\rangle,\quad w=\langle f_s^2f_t\rangle
\]
for the resulting integrals. The following comparisons hold:
\[
 0<u\le y,\qquad v\le(u/y)q,\qquad w\le(u/z)r,
 \qquad
 Y^3\le Q\le(1-\delta)Y,\quad Y=y/z\le1-\delta,\quad Q=q/r .
 \tag{2}
\]

For the mixed inequalities, write \(g=t-s\). The ratio
\(\langle f_s f_t^{m-1}\rangle/\langle f_t^m\rangle\) is
\[
 \prod_{j=0}^{g-1}\frac{m(t-j)}{mt-j}
 \prod_{j=1}^g\frac{m(D-t)+j}{m(D-t+j)} .
\]
Each factor is at most one and decreases as \(m\) increases.
For \(\langle f_t f_s^{m-1}\rangle/\langle f_s^m\rangle\),
reflect \(t\mapsto D-t,\ s\mapsto D-s\) in this same calculation.
This proves the three mixed bounds.

For a one-step change \(s\mapsto s+1\), put \(h=D-s-1\).
The diagonal ratios at orders two and three are \(F(s)/F(h)\)
and \(G(s)/G(h)\), where
\[
 F(s)=1-\frac1{2(s+1)},\qquad
 G(s)=1-\frac1{s+1}+\frac2{9(s+1)^2}.
\]
This follows from the beta integral and the Gamma recurrence and
holds for real \(s\). In terms of \(x=F(s)\) one has
\(G(s)=g(x)=(8x^2+2x-1)/9\). The function \(g(x)/x^3\)
decreases on \([1/2,1]\), while \(g(x)/x\) has derivative at least
one and is at most one there. Therefore, for \(x\le x'\),
\[
 (x/x')^3\le g(x)/g(x')\le (x/x')(1-(x'-x)).
\]
For each step from \(s\) to \(t\), the current smaller exponent is
at most \(A\), and its complement minus one exceeds it by at least
one. Hence \(F(h)-F(s)\ge1/(2(s+1)(s+2))\ge\delta\).
The one-step square ratio is itself at most \(1-\delta\).
Multiply the ratios over all steps to obtain (2).

## Decoupling the other axis

Set every mixed integral involving the opposite singleton and the
pair to zero, retaining all other integrals. Denote the signed
remainder computed from these data by \(S_{\mathrm{sep}}\).
This operation specifies each retained and changed coefficient
before forming the remainder.

First suppose the singleton is the eliminated third column.
The first two columns are the pair, with pure squares \(z,y\) and
pure cubes \(r,q\). Write \(x,p\) for the singleton square and cube.
Substitution into \(S=C^2D_3+ABG-ACF\), with \(D_3\) the pure
\(X^3\) coefficient, gives
\[
 S_{\mathrm{sep}}=(y+x)^2r+2(z+x)(u+x)q
       -3(z+x)(y+x)v
       +[(z+x)(3y+x-2u)-(y+x)^2]p .
\]
Since \(u\le y\), the bracket is at least \((z-y)(y+x)\).
The first three terms have nonnegative sum: use
\(r/q\ge z/y\) and \(v/q\le u/y\) from (2) to bound that sum divided
by \(q\) below by
\[
 (y+x)^2z/y+(z+x)\bigl(2(u+x)-3(y+x)u/y\bigr).
\]
Its minimum over \(0\le u\le y\) is \(x(y+x)(z/y-1)\).
Thus \(S_{\mathrm{sep}}\ge p(z-y)(y+x)\).

Now suppose the first column is the singleton with square and
cube \(x,p\). The middle and last columns are the pair, and the
last column has the smaller exponent relative to its axis. Their
pure squares are \(y,z\) and pure cubes \(q,r\), respectively.
Put \(C=y+z-2u\). Direct expansion gives
\[
 S_{\mathrm{sep}}=C^2p+(x+z)J-C^2r,\qquad
 J=2(z-u)q+3(y-z)v+6(u-y)w+(3y+z-4u)r .
\]
Use \(v\le(u/y)q,\ w\le(u/z)r\) where their coefficients are
nonpositive. With \(c=u/y\), \(Y=y/z\), \(Q=q/r\), this gives
\[
 \frac{zJ-C^2r}{z^2rY}\ \ge\
 D_*(c,Y,Q):=1-Y-2Yc(1-c)+(Q/Y)(2-3c+Yc).
 \tag{3}
\]
For \(0\le c\le1\) and the parameters in (2), we show
\(D_*\ge\delta^2/2\).

If \(2-3c+Yc<0\), use \(Q/Y\le1-\delta\). At \(Q/Y=1\)
the expression is \((1-c)(3-Y-2Yc)\). Thus it is bounded below
by \(3(1-Y)(1-c)+\delta((3-Y)c-2)\).
This linear lower bound is at least \(\delta^2\) at both endpoints
of \(2/(3-Y)\le c\le1\), since \(1-Y\ge\delta\).
If \(2-3c+Yc\ge0\) and \(Y\le1/2\), dropping the last term of (3)
gives \(1-3Y/2\ge1/4\). In the remaining case use
\(Q/Y\ge Y^2\ge2Y-1\). The resulting quadratic in \(c\) has leading
coefficient \(2Y\) and discriminant
\((Y-1)^2(4Y^2-28Y+9)\). On \(1/2\le Y\le1-\delta\) its minimum
over all real \(c\) is at least \((1-Y)^2/2\). This finishes the
bound in (3). It also gives \(J>0\), so
\(S_{\mathrm{sep}}\ge z^2rY\delta^2/2\).

## Uniform signs above the cutoff

Use the [angular separation theorem](SFC_HOMOGENEOUS_ANGULAR_SEPARATION.md)
if both adjacent angular distances are at least 12. Otherwise one
adjacent pair has smaller coordinates bounded by \(A\), because the
angular coordinate \(\xi_D(e)\) satisfies
\[
 \xi_D'(e)=\sqrt{\frac{D+2}{(e+1)(D-e+1)}}\ge\frac1{\sqrt{e+1}} .
\]
A near left gap from \(L\) to \(L+a\) therefore implies
\(\sqrt{L+a+1}<\sqrt{B+1}+6\); reflect for the right gap.
The singleton has smaller coordinate at most \(B\) on the opposite
side. The assumption \(D\ge4A+2\) makes the pair disjoint in
exponent coordinates from the singleton. The same derivative
is at least \(2/\sqrt{D+2}\), so every angular distance between
the pair and singleton is at least \(2(D-2A)/\sqrt{D+2}\ge\sqrt{D+2}\).

Every scaled pure integral of order two or three on these columns
belongs to \([\lambda,1]\). For the upper bound, let \(t_0\) be
a mode of an unnormalized density \(\phi(t)=t^e(1-t)^{D-e}\).
Along the segment from \(t_0\) to either endpoint, the value at
segment parameter \(s\in[0,1]\) is at least
\((1-s)^D\phi(t_0)\), by bounding each of \(t,1-t\).
Integration shows \(\sup f_e\le D+1\).
For the lower bound, a coordinate of the corresponding beta law
has mean at most \((A+1)/(D+2)\). By Markov's inequality at least
half the mass lies in an interval of length at most
\(2(A+1)/(D+2)\). Hölder gives the scaled lower bound
\(1/(2^{2m-1}(A+1)^{m-1})\) at order \(m\).
The decoupled lower bounds now both give
\(S_{\mathrm{sep}}\ge\delta^2\lambda^4/2\).

The mixed-moment estimate (2) of the angular separation theorem
bounds every deleted scaled integral by \(\varepsilon=e^{-(D+2)/8}\).
All scaled integrals are at most one by Hölder. The sums of the
absolute signed multiplicities in \(A,B,C,D_3,F,G\) are
\(4,8,4,8,24,8\), respectively, for the chart \(f_0-f_2,f_1-f_2\).
They bound the magnitudes of each coefficient and bound the
changes from decoupling after multiplication by \(\varepsilon\).
Telescoping each product of three coefficients therefore yields
\[
 |S-S_{\mathrm{sep}}|
 \le3(4^2\cdot8+4\cdot8^2+4^2\cdot24)\varepsilon
 =2304\varepsilon.
\]
Together with (1), this proves the strict sign.

## A separated singleton at arbitrary translations

**Corollary.** For arbitrary ordinary homogeneous bivariate trinomial
supports of degree \(D\), let \(W\) be the larger of the two consecutive
angular distances. If
\[
 2304 e^{-W^2/8}<\frac1{(D+1)(D+2)^4},
 \tag{4}
\]
the first three factorial moments have no common nonzero coefficient
direction over any characteristic-zero field. This conclusion allows
the other angular distance to be arbitrarily small. The sign
certificate uses the chart eliminating the isolated singleton, with
the remaining columns ordered by decreasing pure square moment.

Use the same scaled moments and decoupling across the gap \(W\).
Put \(z\ge y\) for the scaled pure squares of the pair and \(r,q\)
for their respective cubes. The mixed bounds \(v/q\le u/y\)
hold by the same products as in (2), after reflecting the exponents
if necessary. The first factor of the second product for \(m=2\)
also gives \(u/y\le1-1/(2(D+1))\).
The diagonal ratios satisfy \(r/q\ge z/y\) regardless of the positions
of the two nodes. In fact the log of the unscaled pure square is
a symmetric strictly convex function of the exponent \(e\).
The log of the pure cube divided by the pure square is also
symmetric and strictly convex. The
[Gamma multiplication formula](https://dlmf.nist.gov/5.5.E6)
gives the second derivative of the latter as
\[
 \psi_1(e+1/3)+\psi_1(e+2/3)-\psi_1(e+1/2)-\psi_1(e+1)
\]
plus the same expression with \(e\) replaced by \(D-e\).
Both are positive since the
[trigamma series](https://dlmf.nist.gov/5.15.E1) is strictly
decreasing in its positive argument. For the pure square use
\(\psi_1(e+1/2)-\psi_1(e+1)>0\) plus its reflection.
Both logs thus increase with the distance to the midpoint, giving
the asserted ordering of the ratios.

In the singleton-eliminated formula, the first three terms still
have nonnegative sum by these comparisons. The bracket of \(p\)
can now be bounded below by \(2(z+x)(y-u)\), since the excess over
that expression is \((z-y)(y+x)\ge0\). Hölder on the full unit
interval gives \(p\ge(D+2)^{-2},\ z,y\ge(D+2)^{-1}\).
We obtain \(S_{\mathrm{sep}}\ge1/((D+1)(D+2)^4)\). The mixed
perturbation bound from the preceding proof applies with
\(\varepsilon=e^{-W^2/8}\), since every deleted integral sees
a distance at least \(W\). This gives \(S>0\) in the chosen chart.
The quadratic is positive definite on the real first plane,
so the signed remainder implication again excludes every common
direction, independently of the order of the columns.

### Sign in the original endpoint chart

**Corollary.** For real nonnegative translations and positive integer
gaps, let \(W\) be the larger adjacent angular distance. In the
original chart eliminating the last column, \(S>0\) whenever
\[
 2304 e^{-W^2/8}
 <\frac1{8(D+1)^2(D+2)^4}.                                  \tag{5}
\]
This handles either placement of the isolated singleton.

We use two stronger pair comparisons. For any two pure squares
\(x_h\ge x_\ell\) and their corresponding pure cubes \(p_h,p_\ell\),
\[
 (x_\ell/x_h)^3\le p_\ell/p_h\le(x_\ell/x_h)^2.              \tag{6}
\]
To see this, write \(J_m(e)=\int f_e^m\) before scaling.
For the log of \(J_3/J_2^2\), the Gamma multiplication formula
gives the second derivative as the sum of an expression in \(e\)
and its reflection. Use the trigamma integral obtained by
differentiating [DLMF 5.9.12](https://dlmf.nist.gov/5.9.E12).
In the expression in \(e\), put \(X=e^{-t/6}\).
The kernel multiplying \(te^{-et}/(1-e^{-t})\) is
\(X^2+X^4-2X^3=X^2(1-X)^2\).
Both second derivatives are positive, making the symmetric
log ratio increase with distance from the midpoint.
For \(J_3/J_2^3\) the corresponding polynomial is
\[
 X^2+X^4-3X^3+X^6=X^2(X-1)(X^3+X^2+2X-1).
\]
Its sign changes once, from negative to positive as \(t\) grows.
At \(e=0\) the integral is zero: differentiated multiplication
gives \(\psi_1(1/3)+\psi_1(2/3)+\psi_1(1)=9\psi_1(1)\)
and \(\psi_1(1/2)=3\psi_1(1)\).
For \(e>0\), exponential tilting strictly decreases the positive
portion relative to the negative portion, giving a negative
integral. Thus this symmetric log ratio is concave, proving
the other side of (6).

Put \(\eta=1/(2(D+1))\).
For a mixed square \(u=\langle f_i f_j\rangle\) with corresponding
pure squares \(z,y\), and mixed cube \(v=\langle f_i f_j^2\rangle\)
with pure cube \(q=\langle f_j^3\rangle\), the comparison strengthens to
\[
 u\le(1-\eta)\min(y,z),\qquad (u/y)^2\le v/q\le u/y.        \tag{7}
\]
For the lower bound, use the product at the beginning of the proof.
For \(0\le h<1\), the order-three factor \((1-h)/(1-h/3)\)
is at least the square of the order-two factor \((1-h)/(1-h/2)\).
This follows from \((1-h/2)^2-(1-h)(1-h/3)=h/3-h^2/12\ge0\).
For the factors of the second product the comparison is
\(1-2h/3\ge(1-h/2)^2\) for \(0\le h\le1\).
The \(j=1\) factor of the second product at order two gives
\(u/y\le1-\eta\). Reflection and exchange give the same comparison
to \(z\). The integer gap guarantees both products have a \(j=1\)
second factor.

Write \(x,y,z\) and \(p,q,r\) for the pure squares and cubes of the
first, middle and last column in the original order.
If the singleton is last and \(x\ge y\), the singleton-eliminated
argument of the preceding section gives
\(S_{\mathrm{sep}}\ge2r(x+z)(y-u)\).
If the singleton is last and \(x<y\), then \(z\ge y>x\).
Indeed the middle exponent is farther from the midpoint than
the first one and therefore lies to the right of the midpoint.
Put \(\alpha=x/y,\ \beta=z/y\). As before let \(v\) be the cube
with two middle columns and one first column. Use \(v/q\le u/y\)
in the singleton-eliminated formula, and use (6) to bound
\(p/q\) below by \(\alpha^3\). The bracket multiplying \(r\)
is at least \((y-x)(z+2x-y)\ge0\) by \(u\le x\).
Thus replacing \(r\) by \(q\) there is a lower bound. Replacing
\(u\) by \(x\) in the remaining mixed contribution costs no more
than the true contribution and leaves an extra
\(q(x+z)(1+3z/y)(x-u)\).
After all replacements the lower bound other than this extra term,
divided by \(qy^2\), is
\[
 \begin{split}
 &\alpha^3(1+\beta)^2+(\alpha+\beta)((2-3\alpha)\beta-\alpha)
       +(1-\alpha)(\beta+2\alpha-1)\\
 &\qquad=(1-\alpha)^2
 \big[(\alpha+2)(\beta-1)^2+(4\alpha+5)(\beta-1)+2(2\alpha+1)\big]\ge0 .
 \end{split}
\]
In particular \(S_{\mathrm{sep}}\ge q(x+z)(x-u)\).

If the singleton is first and \(y\le z\), use (3) and put
\(c=u/y\), \(Y=y/z\), \(Q=q/r\) as there. If \(2-3c+Yc<0\),
replace \(Q/Y\) by one to get
\(D_*\ge(1-c)(3-Y-2Yc)\ge2(1-c)^2\).
If \(2-3c+Yc\ge0\) and \(Y\le1/2\), dropping the last term of (3)
gives \(D_*\ge1/4\). Otherwise replace \(Q/Y\) by its lower bound
\(Y^2\). With \(e=1-Y\in[0,1/2]\), \(f=1-c\ge\eta\), the result is
\[
 (2-2e)f^2+(e^3-e)f+2e^2-e^3
 \ \ge\ f^2-ef+\tfrac32 e^2\ \ge\ f^2/2 .
\]
Thus \(S_{\mathrm{sep}}\ge zyr\eta^2/2\) as in the proof of (3).

If the singleton is first and \(y>z\), then \(x\ge y>z\)
by the reflected midpoint argument. In the formula
\(S_{\mathrm{sep}}=C^2(p-r)+(x+z)J\), the term \(C^2(p-r)\)
is nonnegative. Put \(Z=z/y\), \(c=u/z\).
Using \(v/q\ge(u/y)^2\) and \(w/r\le u/z\) in \(J\) gives
\[
 J/(yq)\ge 2Z(1-c)+3(1-Z)Z^2c^2+T\,r/q,\qquad
 T=3+Z-4Zc-6(1-Zc)c .
\]
If \(T\ge0\), the right side is at least \(2Z^2\eta^2\).
If \(T<0\), replace \(r/q\) by the upper bound \(Z^2\).
The right side factors as
\(Z(1-c)(Z+1)(Z+2-3cZ)\), at least \(3Z^2\eta^2\)
because \(Z+2-3cZ=2(1-Z)+3Z(1-c)\).
This gives \(S_{\mathrm{sep}}\ge2qz^2\eta^2\).

In all four cases, the moment lower bounds on the full unit interval
give \(S_{\mathrm{sep}}\ge\eta^2/(2(D+2)^4)\).
The mixed perturbation is at most \(2304e^{-W^2/8}\) in the original
chart as well, proving (5).

## Exact residual for the ordinary box

**Corollary.** The signed remainder is strictly positive in the original
chart for every span when \(L,H\) are integers in \([0,8]\).
For a general integer cap \(B\), the theorem permits the following
exact test of its finite residual.

Use \(A=B+37+12\lceil\sqrt{B+1}\rceil\), which bounds the \(A\)
in (1). If \(k\) is the binary length of the integer
\(4608\delta^{-2}\lambda^{-4}\), take the degree cutoff
\(\max(4A+2,8k-2)\). The bound
\(e^{-(D+2)/8}\le2^{-\lfloor(D+2)/8\rfloor}\) implies (1) at all
degrees at least this cutoff. At \(B=8\) it gives \(D\ge886\).

For lower degrees use the [span-80 sign theorem](SFC_HOMOGENEOUS_TRINOMIAL_SHORT_SPANS.md)
when \(d\le80\). If the left gap satisfies
\(a\ge36+12\sqrt{L+1}\), its angular distance is at least 12
by the derivative estimate. The analogous right criterion is
\(d-a\ge36+12\sqrt{H+1}\).
If both inequalities hold, angular separation supplies the sign.
The [checker](verify_sfc_trinomial_bounded_translations.py)
enumerates the union of the two remaining gap intervals for every
pair of translations and degree. Its bounds use exact integer
square roots and it visits any overlap just once.

For a tuple of columns with left exponents \(e_1,\ldots,e_m\),
the angular integral differs from
\[
 \frac{\prod_i\binom D{e_i}}{\binom{mD}{\sum_i e_i}}
 \tag{8}
\]
by a positive factor depending only on \(m,D\).
Equation (8) lies in \([0,1]\) by Vandermonde's convolution.
The checker rounds each entry down on the grid \(2^{-96}\mathbb Z\)
by one integer division and evaluates the signed remainder of
the rounded entries. The same coefficient and telescoping bounds
give a rounding error of at most \(2304\cdot2^{-96}\).
Every computed remainder exceeds this bound.
With Python 3.12.3, the command
\[
\texttt{python3 research/factorial/image-rigidity/verify\_sfc\_trinomial\_bounded\_translations.py --bound 8}
\]
checked \(7{,}781{,}372\) residual profiles.
The replay, the preceding sign proof and the span and angular
exclusions together cover the whole ordinary box.
The unrestricted signed remainder for arbitrary integer heights
and gaps remains open.
