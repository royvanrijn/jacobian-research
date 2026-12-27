# Division at a conjugate pair for log-concave moment coefficients

**Theorem.** Take any finite pair of distinct nonnegative integer
exponent columns. Up to simultaneous reversal and insertion of equal
rows suppose the only private row is \((1,0)\). For the unequal
shared rows \((a,b)\), put \(d=|b-a|\) and write
\[
 Y=\sum\frac{d^2}{b},\qquad D_-=\sum_{a>b}d,\qquad
 D_+=\sum_{a<b}d .
\]
If
\[
          Y\le1,\qquad (D_-\ge D_+\ \ \text{or}\ \ D_-=0)            \tag{1}
\]
then the two ordinary factorial moments at every positive pair of
consecutive orders have no common projective zero over any
characteristic-zero field.

In particular the number of opposing rows is unbounded, and
equality at directed curvature one is included. For example take
\(k\) copies each of \((2k-1,2k)\) and \((2k+1,2k)\).
They give \(Y=1,\ D_-=D_+=k\). The third case
\(0<D_-<D_+\) is outside the proof. In particular (1) does not
settle the full interval for one private unit.

[Edo and van den Essen, Theorem 3.2 and Proposition 3.5](https://arxiv.org/pdf/1304.3956#page=10)
give a bivariate coprimality reduction and special profiles.
We use two ideas from the
[reciprocal difference test](MULTIVARIATE_RECIPROCAL_DIFFERENCES.md),
its cosine identity and its falling factorial representation.
Log concavity makes the individual weights in the cosine argument
nonnegative, so only signs of series coefficients are needed.
For mixed rows we divide the falling factorials by a second set of
falling factorials to absorb one increasing factor of the recurrence.
All matrix comparisons in this proof use entrywise nonnegativity.

## A sign test that works in either direction

Let \(U\) have degree \(l\ge2\) and strictly positive log-concave
coefficients. At a nonreal zero \(\xi=r\exp(i\theta)\) the polynomial
\[
               B(x)=\frac{(x+r)U(x)}{(x-\xi)(x-\bar\xi)}
\]
has nonnegative coefficients and strictly positive end coefficients.

Indeed put \(A(t)=U(rt)\), whose coefficients increase weakly
up to a mode \(h\) and then decrease weakly by log concavity.
Now \(r B(rt)\) is the product of \((1-t)A(t)\) with
\[
 \frac{1+t}{(1-t)(1-2t\cos\theta+t^2)}
  =\sum_{j\ge0}\frac{1-\cos((j+1)\theta)}{1-\cos\theta} t^j .
\]
The right side has nonnegative coefficients by geometric summation.
This works through index \(h\). Reversing \(A\) reverses the
resulting polynomial of degree \(l-1\), since the linear and
quadratic factors are reciprocal. This covers the other end
through reversed index \(l-h\). The end coefficients are positive
by the formula for \(B\).

For another polynomial \(V\) of degree \(k\) write
\(V/U=x^{k-l}\sum_{i\ge0} v_i x^{-i}\) at infinity.
If it shares the conjugate pair, \(B V/U\) is a polynomial, so
\[
             \sum_{j=0}^{l-1} [x^j]B\ v_{j+k-l+1}=0,             \tag{2}
\]
with negative indices interpreted as zero. For \(k=l-1\) it
suffices to have \(v_0,\ldots,v_{l-1}\ge0\), with \(v_0>0\),
to get a contradiction. For \(k=l+1\) it suffices to have
\(v_2,\ldots,v_{l+1}\ge0\), with \(v_{l+1}>0\).

## The directed curvature gives log concavity

Normalize the constant term at each order to one. The private
factorial leaves the polynomial \(P_j(s)=\sum_{i=0}^j p_{j,i}s^i\)
with
\[
 p_{j,i}=\frac1{i!}\prod_{a,b}\frac{(ja+(b-a)i)!}{(ja)!},
 \qquad
 \frac{(i+1)p_{j,i+1}}{p_{j,i}}=G_j(i)
 =\prod_{a<b}\prod_{t=1}^d(ja+di+t)
   \prod_{a>b}\prod_{t=0}^{d-1}(ja-di-t)^{-1}.
\]
There are no endpoint roots. Any real common root of two
consecutive moments contradicts positivity of the even power
integral against independent exponential densities, since the
monomials are distinct. We work over \(\mathbb C\), then use
a rational Bézout identity. We may assume the lower order
\(n\ge2\) since the first moment is linear. Set \(m=n+1\).

At either order \(j\), take \(1\le i<j\) and \(u=1/(i+1)\).
For a decreasing factor its contribution to \(G_j(i-1)/G_j(i)\)
is
\[
  1-\frac{d}{ja-d(i-1)-t}\ \ge\ 1-\frac db u
                  \ \ge\ (1-u)^{d/b}.
\]
Here \(ja-d(i-1)-t\ge jb\) and \(d/b\le1\) by (1).
For an increasing factor put \(c=d/b\). We have \(b\ge3d-2\)
since \(b\ge d^2\) and \((d-1)(d-2)\ge0\). Thus
\[
 \frac{d}{ja+di+t}\le \frac{cu}{1-(1-c)u/2}
                   \le 1-(1-u)^c .
\]
Indeed \(ja+di+t\ge(i+1)b-d+1\), and the last bound follows by
averaging \((1-uv)^{c-1}\) over \(0\le v\le1\). Its value at
the midpoint is a lower bound by convexity, and
\((1-u/2)^{1-c}\le1-(1-c)u/2\).
Consequently \(G_j(i-1)/G_j(i)\ge(1-u)^Y\ge i/(i+1)\).
This proves log concavity of \(P_j\) and its reversal.

## A matrix formula for coefficient quotients

On indices \(0,\ldots,N\) let \(S\) be the lower unit shift and
let \(e_0\) be the first coordinate vector. Suppose
\((i+1)p_{i+1}=G(i)p_i,\ p_0=1\) through \(i=N-1\).
We use either of the following two bases for the grid
\(0\le i\le N\), with falling factorials and \(T=\operatorname{diag}(0,\ldots,N)\):
\[
\begin{array}{c|c|c}
 v(i)_j & W & H(w)\\ \hline
 i^{\underline j} & T+S^{\mathsf T} & 1\\
 i^{\underline j}/(C-1+i)^{\underline j}
      &T+C\sum_{l=1}^N(S^{\mathsf T})^l & C+w
\end{array}
\]
In the second line \(C>N\). In both cases \(Wv(i)=i v(i)\)
and \(v(i+1)=e_0+(i+1)S v(i)/H(i)\) for \(i<N\).
For the second eigenvector relation iterate
\((i-j)v(i)_j=C v(i)_{j+1}+(i-j-1)v(i)_{j+1}\).
Hence for any multiplier \(F\) on the grid
\[
 [s^l]\frac{\sum_{i=0}^N F(i)p_i s^i}{\sum_{i=0}^N p_i s^i}
   = e_0^{\mathsf T} F(W) M^l e_0,\qquad
 M=S (G/H)(W),\qquad 0\le l\le N .                             \tag{3}
\]
In fact multiplying \(\sum p_i v(i)s^i\) by \(I-sM\) gives
\(e_0\sum p_i s^i\) modulo \(s^{N+1}\). Invert and apply the
first row of \(F(W)\). Grid functions are defined by interpolation,
since the triangular matrix has distinct eigenvalues.
Values of \(G/H\) at \(N\) can be assigned arbitrarily when
needed, as the coefficient through degree \(N\) uses only the
recurrence through \(N-1\).

## The increasing case

Suppose \(D_-=0\). Use (2) with the reversal of \(P_n\) as
\(U\) and the reversal of \(P_m\) as \(V\). Extend the coefficient
formula for \(P_n\) through \(i=m\), giving
\(\widehat P_n=P_n+p_{n,m}s^m\) with \(p_{n,m}>0\).
The multiplier from \(\widehat P_n\) to \(P_m\) is
\[
              F(w)=\prod_{a<b}\prod_{t=1}^a
                                  (1+dw/(na+t)).
\]
In the first basis of (3) at \(N=m\), both \(F(W)\) and
\(G_n(W)\) are entrywise nonnegative. Thus \(P_m/\widehat P_n\)
has nonnegative coefficients through \(m\). Replacing its
denominator by \(P_n\) adds exactly \(p_{n,m}\) at degree \(m\)
and leaves lower coefficients unchanged. These are precisely the
signs required by (2), even for an empty shared list.

## Mixed rows and the decreasing case

Suppose \(D_-\ge D_+\) and there is a decreasing row.
Take \(U\) to be the reversal of \(P_m\) and \(V\) that of
\(P_n\). Now \(N=n\) in (3) and the multiplier from \(P_m\)
to \(P_n\) through \(n\) is
\[
 F(w)=\prod_{a>b}\prod_{t=0}^{a-1}(1-dw/(ma-t))^{-1}
      \prod_{a<b}\prod_{t=0}^{a-1}(1+dw/(ma-t))^{-1}.             \tag{4}
\]
If all rows decrease, use the first basis again. Every inverse
of \(I-cW\) in either \(F(W)\) or \(G_m(W)\) is nonnegative
by geometric summation, since \(cN<1\). This handles that case.

Otherwise put \(C=\min_{a<b}(ma+1)/d\). For increasing rows
\(a\ge d\), since \(a\ge1\) and \(a+d\ge d^2\).
Thus \(C\ge m>N\). Use the second basis. One factor of \(G_m\)
is a constant times \(C+w\), so \((G_m/H)(W)\) is nonnegative.
We prove the same for \(F(W)\), although the increasing factors
in (4) have poles on the negative axis.

Put \(Z=W(C+W)^{-1}\) with scalars denoting scalar matrices.
Writing \(U_0=S^{\mathsf T}\), we have
\[
 Z=(T+(C-T)U_0)(C+T-TU_0)^{-1}.
\]
Thus \(Z\) is nonnegative and upper triangular with diagonal
\(z_i=i/(C+i)\). For \(f(t)=\log F(Ct/(1-t))\), (4) gives
\[
 f(t)=\sum_{j\ge1} k_j t^j/j,\qquad
 k_j=\sum_{a>b,t'}((1+x)^j-1)
           +\sum_{a<b,t'}((1-x)^j-1),\qquad
 x=\frac{Cd}{ma-t'},\quad 0\le t'<a .                          \tag{5}
\]
For increases \(x\le(ma+1)/(na+1)\le2\). For decreases
\((1+x)z_N<1\) because \(Nd<na+1\). The series therefore
converges at the matrix \(Z\), which has distinct eigenvalues.

We claim \(k_j\ge0\) for \(j\ge2\).
For any first exponent \(a\), convexity and the trapezoid rule give
\[
 0\le\log(m/n)-\sum_{t'=0}^{a-1}\frac1{ma-t'}
                 \le\frac{1}{2amn}.
\]
Use the left sum and the trapezoid sum of \(1/(m-u)\) on the
uniform grid on \([0,1]\). Since \(D_-\ge D_+\),
\(k_1\ge-C\sum_{a>b}d/(2amn)\).
For \(0\le x\le2\), \((1-x)^j\ge1-jx\) by convexity on
\([0,1]\), and by \(1-jx\le-1\) thereafter.
Retaining also the positive quadratic terms from the decreases
gives
\[
  k_j\ \ge\ j k_1+\binom j2\sum_{a>b}\frac{C^2d^2}{a m^2}\ge0
\]
since \(Cd n\ge m\).

The linear term is handled at the first positive node.
Indeed \(F(1)\ge1\). In each decreasing row its factor is
\(\prod_{l=0}^{d-1}(ma-l)/(na-l)\ge(m/n)^d\), and in each
increasing row it is
\(\prod_{l=1}^d(na+l)/(ma+l)\ge(n/m)^d\).
Thus \(f(z_1)\ge0\). If a column \(i\ge1\) is fixed, then
\((Z^j)_{hi}\ge Z_{hi} z_1^{j-1}\), by the paths staying at
\(i\) after one step. In view of (5),
\[
                   f(Z)_{hi}\ge Z_{hi} f(z_1)/z_1\ge0 .
\]
Column zero is zero. Hence \(F(W)=\exp(f(Z))\) is entrywise
nonnegative. Equation (3) now gives all the required nonnegative
coefficients of \(P_n/P_m\), including constant term one, and
(2) proves the theorem.

## Limit of the two sign tests

Take shared rows \((4,5),(4,5),(4,3)\), so \(Y=11/15\)
and \(D_-=1<D_+=2\). At \(n=14\) the coefficient of degree
one of \(P_{14}/P_{15}\) is \(-3359/840\), and that of degree
eleven of \(P_{15}/P_{14}\) is negative as well. These signs
prevent direct use of either sufficient condition following (2).
The two polynomials are coprime by rational division.

The [supplementary checker](verify_multivariate_log_concave_division.py)
uses rational arithmetic on 180 combinations of orders and profiles
in both orientations of (2), including \(Y=1\). The proof does not depend on these samples.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_log_concave_division.py
~~~
