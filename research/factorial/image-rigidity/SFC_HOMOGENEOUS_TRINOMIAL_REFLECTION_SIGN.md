# Strict remainder sign for reflection-symmetric homogeneous trinomials

For every real \(L\ge0\) and integer gap \(g\ge1\), the
[signed remainder](SFC_HOMOGENEOUS_TRINOMIAL_SHORT_SPANS.md)
satisfies
\[
 R(L,L;g,2g)<0 .
\]
Thus every ordinary initial homogeneous trinomial with the two
outer exponent columns exchanged by reflection and the middle
column fixed by it has a nonzero moment at one of orders \(1,2,3\),
over every characteristic-zero coefficient field.

## The even and odd contrasts

Set \(k=L+g\) and \(s=\log(t/(1-t))\). Normalize each of the
angular functions \(f_-,f_0,f_+\) to have integral one on \((0,1)\),
where their exponent pairs are
\((k-g,k+g),(k,k),(k+g,k-g)\), respectively. The measure
\(\mathbb E_m\) below has density proportional to
\(t^{mk}(1-t)^{mk}\,dt\). For \(0\le x<mk+1\), its symmetry and
the beta integral give
\[
 A_m(x)=\mathbb E_m[e^{xs}]
 =\frac{\Gamma(mk+1+x)\Gamma(mk+1-x)}{\Gamma(mk+1)^2}.
\]
Put \(X=\cosh(gs)\) and \(z=A_1(g)>1\). The even contrast
\(f_-+f_+-2f_0\) and odd contrast \(f_--f_+\) have the common
factor \(2f_0/z\) and remaining factors \(X-z\) and
\(-\sinh(gs)\), respectively. Hence the quadratic and cubic on
the first-zero plane, up to positive row factors, are
\[
 A a^2+B b^2,\qquad C a^3+3Eab^2,
\]
where \(a,b\) are the contrast coefficients and
\[
 \begin{split}
 A&=\mathbb E_2[(X-z)^2],\qquad B=\mathbb E_2[X^2-1],\\
 C&=\mathbb E_3[(X-z)^3],\qquad
 E=\mathbb E_3[(X-z)(X^2-1)] .
 \end{split}
\]
In particular \(A,B>0\). It suffices to show \(CB-3EA<0\).
Indeed in the chart \(x(f_--f_+)+y(f_0-f_+)\) one has
\(a=-y/2,\ b=x+y/2\), so the cubic is congruent modulo the
quadratic to \(K y^3\) with \(K=-(C-3EA/B)/8>0\).
The signed expression \(S=-R\) is unchanged by adding a linear
multiple of the quadratic to the cubic. Evaluated at \(K y^3\)
it is the product of \(K\) and the quadratic coefficients at
\(x^2\) and \(xy\), both equal to \(B>0\). Positive row and
column rescalings preserve this sign.

## A strictly positive mixed cubic coefficient

The [trigamma series](https://dlmf.nist.gov/5.15.E1) integrated
twice gives
\[
 \log A_m(x)=
 \sum_{i\ge1}\frac{x^{2i}}i\,Q_i(mk),\qquad
 Q_i(h)=\sum_{j\ge0}(h+1+j)^{-2i}.
 \tag{1}
\]
In particular \(\log A_m(x)/x^2\) increases with \(x>0\), and
each \(Q_i\) decreases with its argument. By the
[gamma multiplication formula](https://dlmf.nist.gov/5.5#E6),
\(A_m(mg)\) is a product of the \(m\) shifted ratios
\[
 \frac{\Gamma(k+j/m+g)\Gamma(k+j/m-g)}
      {\Gamma(k+j/m)^2},\qquad 1\le j\le m .
\]
Each shifted ratio is at least \(z\) by (1). Thus
\(A_m(mg)\ge z^m\).

Write \(v=A_3(g)\), \(u=A_3(2g)\) and \(w=A_3(3g)\).
Expanding the powers of \(\cosh\) gives
\[
 4E=w-v-2z(u-1),\qquad
 C=\frac{3v+w}{4}-\frac32 z(1+u)+3z^2v-z^3 .
 \tag{2}
\]
With \(T=w^{1/9}\), formula (1) gives \(v\le T,\ u\le T^4\),
while multiplication gives \(z\le T^3\). Therefore
\[
 4E\ge T^9-T-2T^3(T^4-1)=T(T^2-1)^3(T^2+1)>0 .
\]

## When \(z\ge2\)

Put \(U=A_2(2g)\). Since \(A_2(g)\le U^{1/4}\) and
\(U\ge z^2\ge4\), one has
\[
 3A-B=U+2-6z A_2(g)+3z^2
       \ \ge\ U+2-3\sqrt U\ \ge\ 0 .
\]
Also \(u\ge v^4\) by (1), so (2) gives
\[
 E-C\ge zv^4-(1+3z^2)v+2z+z^3 .
\]
The right side is strictly positive even at its minimum over
real \(v\). Its minimum, at \(v^3=(1+3z^2)/(4z)\), is positive
if \(256Y^2(Y+2)^3>27(1+3Y)^4\), with \(Y=z^2\).
The difference factors as
\[
 (Y-1)^2(256Y^3-139Y^2-378Y-27),
\]
which is positive for \(Y\ge4\). In fact the cubic factor is
positive for \(Y\ge2\) by \(256Y^3-139Y^2\ge373Y^2\).
Together \(C<E,\ E>0,\ B\le3A\) prove the required sign.

## When \(z<2\)

For \(g\le40\) the [span-through-80 theorem](SFC_HOMOGENEOUS_TRINOMIAL_SHORT_SPANS.md)
already gives the sign at every nonnegative pair of heights.
Otherwise \(g\ge41\), and (1) gives
\(\log z\ge g^2/(k+1)\), so \(k>2400\) using
\(\log 2<7/10\). We show \(C<0\) whenever \(z<2\) and
\(k\ge200\).

Put \(\sigma=\log v\) and write
\[
 z=e^{3\sigma+\eta},\qquad u=e^{4\sigma+\alpha},
 \qquad w=e^{9\sigma+\beta}.
\]
For \(k\ge40\) and \(z<2\), (1) and the integral estimates
\[
 (h+1)^{-1}\le Q_1(h)\le h^{-1},\qquad
 Q_i(h)\le \frac{h^{1-2i}}{2i-1}
\]
give
\[
 \begin{gathered}
 g^2/k<18/25,\qquad
 \frac{g^2}{4k}\le\sigma\le1/4,\qquad
 |\eta|\le5\sigma/k,\\
 0\le\alpha\le2\sigma^2/k,\qquad
 0\le\beta\le9\sigma^2/k,\qquad
 0\le\beta-6\alpha\le16\sigma^3/k^2 .
 \tag{3}
 \end{gathered}
\]
Here the first inequality follows from \(g^2/(k+1)\le\log z
<7/10\). The upper bound on \(\sigma\) follows by bounding
its series by \((g^2/(3k))/(1-g^2/(9k^2))\).
For \(\eta=\log A_1(g)-3\log A_3(g)\), the absolute discrepancy
of the terms with \(i=1\) is at most \(g^2/k^2\). The remaining
series in \(\log A_m(g)\) is at most \(g^4/[5(mk)^3]\), by summing
the geometric majorant with ratio \(g^2/(mk)^2\le1/40\).
Thus the discrepancy for \(\eta\) is at most
\((1+2/9)g^2/k^2\le5\sigma/k\).
For \(\alpha\) and \(\beta\), the respective series multipliers
are \(4^i-4\) and \(9^i-9\), starting at \(i=2\).
The geometric majorants give
\(\alpha\le 3g^4/(3k)^3\), using
\((16/6)/(1-4/(9\cdot40))<3\), and
\(\beta\le 14g^4/(3k)^3\), using
\((81/6)/(1-1/40)<14\). For \(\beta-6\alpha\)
the \(i=2\) term cancels, and the remaining multipliers are
nonnegative and bounded by \(9^i\).
Their sum is at most
\((g^6/(5k^5))/(1-1/40)<g^6/(4k^5)\).
Substitution of \(g^2\le4k\sigma\) gives (3).

Let \(T=e^\sigma\) and define
\[
 C_T(Z)=\frac{3T+T^9}{4}
        -\frac32 Z(1+T^4)+3Z^2T-Z^3 .
\]
At \(Z=T^3\), the value is
\(-3T(T^2-1)^3(T^2+1)/4\le-12\sigma^3\).
For the perturbation \(\Delta=z-T^3\), (3) gives
\(|\Delta|\le 15\sigma/k\), since \(e^{3\sigma+|\eta|}<3\).
The derivative is
\(C_T'(T^3)=-(3/2)(T^2-1)^2(2T^2+1)\), with magnitude at most
\(73\sigma^2\). Also \(T^3-T\le5\sigma\). The exact cubic
expansion gives
\[
 |C_T(z)-C_T(T^3)|
 \le 73\sigma^2|\Delta|+15\sigma|\Delta|^2+|\Delta|^3
 <1200\sigma^3/k .
\]
The remaining terms in \(C-C_T(z)\) are
\[
 \frac{T^9}{4}(e^\beta-1)-\frac32 zT^4(e^\alpha-1).
\]
Using \(T^9<10,\ T^4<3\), one has
\(T^9-zT^4\le20\sigma+3|\Delta|\le22\sigma\).
Also \(0\le e^\beta-1-\beta\le\beta^2\) for the range of
\(\beta\) in (3), by its Taylor series. Split the linear
part of the correction into the part with \(\beta-6\alpha\)
and the part with \(T^9-zT^4\). As
\(e^\alpha-1-\alpha\ge0\), this bounds the correction above by
\[
 \frac{10}{4}\frac{16\sigma^3}{k^2}
   +\frac32\frac{2\sigma^2}{k}\,22\sigma
   +\frac{10}{4}\frac{81\sigma^4}{k^2}
 <70\sigma^3/k .
\]
All numerical constants here follow from rational estimates.
For example \(e^{1/4}<129/100\) by the Taylor series through
degree two with remaining ratio at most \(1/16\) after the
degree-three term. Its powers bound \(T^2<5/3\), \(T^3<5/2\),
\(T^4<3\) and \(T^9<10\), giving the preceding constants.
Consequently \(C\le-(12-1300/k)\sigma^3<0\) for \(k\ge200\).
Since \(E>0\), this completes the strict remainder inequality.
