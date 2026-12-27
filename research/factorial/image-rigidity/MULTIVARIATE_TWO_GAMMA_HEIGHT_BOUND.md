# An explicit height bound for two increasing unit gaps

**Theorem.** Suppose the unequal rows, after a possible common reversal,
are \((H,H+1),(K,K+1)\), with \(1\le H\le K\) integers.
The ordinary factorial moments at consecutive positive orders are
coprime as polynomials in the coefficient ratio over every
characteristic-zero field if \(H\le2\) or \(K\ge100000\).
In particular, to settle this family it suffices to check
\[
  3\le H\le17,\qquad H\le K<100000,\qquad
  H+K>40,\qquad 1/H+1/K>1/9.                                 \tag{1}
\]
The [three-coordinate transfer](MULTIVARIATE_TWO_GAMMA_TRANSFER.md) covers (1).

The [two-height specialization](MULTIVARIATE_TWO_HEIGHT_FACTOR_SPECIALIZATION.md)
already gives a finite decision using elimination and an absolute
eventual cutoff. The upper height in (1) is numerical and independent
of the order. The [two-Gamma interpolation and shift theorem](MULTIVARIATE_TWO_GAMMA_VELOCITY.md)
covers \(H=1\) and \(H+K\le40\) and supplies the starting values
below. The [directed reciprocal comparison](MULTIVARIATE_SHARED_RECIPROCAL_MOTION.md#the-path-and-its-orientation)
covers \(1/H+1/K\le1/9\), hence \(H\ge18\).
By the [short orders](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md)
we take \(n\ge14,\ N=n+1\).

We first increase the second Gamma shape in unit steps and track
the relative change under **one** shift of the first shape. A
product estimate for two consecutive steps keeps this ratio bounded
for \(H=2\). For larger \(H\) the first step gives a smaller disk.
A fractional linear transformation then propagates the disk through
the remaining first-shape shifts. The final statement is about
ordinary coprimality. No rescaling of the second moment is used.

## The lower zero

Take \(a=nH+1,\ b=nK+1\). Use
\[
 P_m(z)=\sum_{k=0}^m\binom mk(a)_k(b)_k z^k,\qquad
 D=z\partial_z,\quad \theta=N-D,\quad A_i=a+N+i,\quad B_j=b+N+j
\]
with rising factorials. At a root \(\xi\) of \(P_n\) put \(s=-1/\xi\)
and \(h=1+a+b+\xi P_n''(\xi)/P_n'(\xi)\).
In both ranges to be proved,
\[
 \Re s/n^2\ge K(H-1)-2(H+1),\qquad
 |s|/n^2\le (K+1)(H+1)+3H+1,\qquad |h|\ge0.8 nK.             \tag{2}
\]
Here and below the ranges are \(H=2,\ K\ge39\), and
\(3\le H\le17,\ K\ge100000\).

Indeed use the conjugated matrix for \(s\) in
[the reciprocal-zero bound](MULTIVARIATE_TWO_GAMMA_VELOCITY.md#locating-the-reciprocal-zero)
divided by \(n^2\). Write \(e=1/n,\ x=(j+1)/n\).
The diagonal at \(j\) is
\[
 K(H-1+2x)-H+(2H-2)x+3x^2-e(1-x),
\]
between \(K(H-1)-H-e\) and \((K+1)(H-1+2x)\).
For the upper bound subtract the latter and use convexity at
\(x=0,1\). The squared first superdiagonal is
\[
 (1-x)(H+x+e)(K+x+e)(H+K-1+3x+2e).
\]
On a unit eigenvector let \(\mu\) be the mean of \(x\) under
the squared moduli. By Cauchy–Schwarz on the adjacent coordinates
weighted by \(\sqrt{1-x}\) and \(\sqrt{H+x+e}\), the two
skew first diagonals contribute at most
\(2\sqrt{(K+1)(H+K+2)(1-\mu)(H+\mu)}\) in imaginary modulus.
Since
\[
 (H-1+2\mu)^2+4(1-\mu)(H+\mu)=(H+1)^2,
\]
the modulus including the diagonal is at most
\(\sqrt{(K+1)^2(H+1)^2+4(K+1)(H+1)H}\le(K+1)(H+1)+2H\).
The second superdiagonal costs at most
\((H+1)(K+1)/(H+K-1)\le H+1\). This proves the first two
bounds. For the third, in the [interlacing recurrence](MULTIVARIATE_TWO_GAMMA_VELOCITY.md#interlacing-from-a-quadratic-form)
take \(\lambda=-s\) and put \(L=(K+1)(H+1)+3H+1\).
Inductively each ratio \(c_{j+2}/c_{j+1}\) through \(j=n-1\)
has modulus divided by \(n\) at least
\[
 K+H-\frac{(K+1)(H+1)+L}{0.8 K}-\frac{L}{0.64 K^2}>0.8K .
\]
This follows from the triangle inequality starting at \(a+b+1\).
The last ratio is \(h\) by that proof.

## Two shape indices

Define polynomials \(Z_{0,0}=P_N\) and
\[
 Z_{i+1,j}=(1-\theta/A_i)Z_{i,j},\qquad
 Z_{i,j+1}=(1-\theta/B_j)Z_{i,j}.
\]
The factors commute. The polynomials are nonzero scalar multiples
of the moments with shapes \(a+i,b+j\) at order \(N\).
From here on denote their values at \(\xi\) by the same symbols.
Our goal is \(Z_{H,K}\ne0\). Put
\[
 \rho_{i,j}=1-Z_{i-1,j}/Z_{i,j},\qquad
 \delta_{i,j}=Z_{i,j+1}/Z_{i,j}-1,\qquad
 \ell_i=(a+i-1)/N,\qquad M_i(u)=\frac{1+\ell_i u}{1+\ell_i}
\]
where defined, using \(i\ge1\) for \(\rho,\ell_i,M_i\).
Write \(\ell=\ell_1,\ g=\sqrt\ell\).
The identities below are first used in undivided form to prove
nonvanishing before defining a new ratio.

Since \(\theta P_N=N P_n\), we have
\(Z_{1,0}=Z_{0,0}=\xi h(DP_n)(\xi)\ne0\),
\(\rho_{1,0}=0,\ \delta_{1,0}=s/((1+\ell) B_0 h)\).
Let \(\alpha_j=A_0/B_j\). With
\(\rho_j=\rho_{1,j},\ \delta_j=\delta_{1,j}\) we have
\[
 \begin{split}
 \rho_{j+1}&=\frac{(1-\alpha_j)\rho_j+\delta_j}{1+\delta_j},\\
 \delta_{i,j}&=\frac{s}{B_j B_{j-1}}\,
         M_i(\rho_{i,j-1})\,\frac{Z_{i,j-1}}{Z_{i,j}}
                                  \quad(i,j\ge1),              \tag{3}\\
 \frac{Z_{i+1,j+1}}{Z_{i,j+1}}&=1+
       \frac{s}{A_i B_j}\frac{M_i(\rho_{i,j})}{1+\delta_{i,j}}
                                  \quad(i\ge1,\ j\ge0).        \tag{4}
 \end{split}
\]
The first follows by expressing \(Z_{0,j+1}\) in terms of
\(Z_{0,j},Z_{1,j}\). For the others,
\[
  \theta Z_{i,j+1}=-\frac{s}{A_{i-1}B_j}(N-\theta)Z_{i-1,j}
                 =-\frac{s}{B_j}Z_{i,j} M_i(\rho_{i,j}).
\]
The first equality uses the coefficient identity (5) of the
[two-Gamma proof](MULTIVARIATE_TWO_GAMMA_VELOCITY.md#transfer-to-the-moment)
on \(Z_{i-1,j}\) and the second uses the first-shape shift.

The useful estimate for the first row of ratios retains both
factors in a product. For \(j\ge1\) write
\(\beta=(1-\alpha_j)(1-\alpha_{j-1})\),
\(\gamma_j=s/(B_j B_{j-1})\), \(u=\rho_{j-1}\).
Subtracting \((1-\alpha_j)\rho_j\) in (3) gives
\[
 |\rho_{j+1}-(1-\alpha_j)\rho_j|
 \le |\gamma_j|\frac{|M_1(u)(1-\beta u)|
                  +\alpha_j|\delta_{j-1}||M_1(u)|}
                    {|1+\delta_j||1+\delta_{j-1}|^2}.         \tag{5}
\]
Indeed \(1-(1-\alpha_j)\rho_j=
(1-\beta u+\alpha_j\delta_{j-1})/(1+\delta_{j-1})\).
The cross terms cancel in
\(\ell|1-\beta u|^2+\beta|1+\ell u|^2\), so
\[
 |M_1(u)(1-\beta u)|
 \le\frac{\ell+\beta}{2(1+\ell)\sqrt{\ell\beta}}
                        (1+\ell\beta |u|^2).                  \tag{6}
\]

## The entire second height when H equals two

Here \(29/15\le\ell\le2,\ K\ge39\). For \(0\le j<K\)
we have
\[
  2.85/K\le\alpha_j\le0.08,\quad |\gamma_j|\le3.1/K
  \ (j\ge1),\qquad |\delta_0|\le1.4/K,\quad |\rho_1|\le1.5/K.
\]
Use \(B_{K-1}=(K+1)N\) and (2). In (6) the prefactor is at
most \(0.375\). It decreases in both variables in this range
and \(\beta\ge0.84\).

Let \(r_j=\max_{t\le j}|\rho_t|\). Until \(r_j\) first reaches
\(1.1\), put
\[
 m(r)=\max(0.41,0.342+0.667r),\qquad d(r)=31m(r)/351.
\]
Then \(|\delta_j|\le d(r_j)<0.1\) by induction. Indeed the
initial estimate holds even at \(r_0=0\), and (3) costs at most
\(3.1m(r_j)/(0.9 K)\). Thus each next denominator is nonzero.
Using (5) and (6) gives
\[
 K(r_{j+1}-r_j)\le f(r_j),\qquad
 f(r)=-2.85r+\frac{3.1(0.375(1+2r^2)+0.08m(r)d(r))}
                        {(1-d(r))^3}                         \tag{7}
\]
for \(j\ge1\). Here \(f>0\) even replacing the fraction by
\(3.1\cdot0.375(1+2r^2)\), so (7) also bounds a running maximum.

For \(F(r)=\int_0^r dt/f(t)\), \(F(r_1)\le1.27/K\)
since \(f(0)>1.30\) and the slope of \(f\) is at least \(-2.85\).
By (7) each further step increases \(F\) by at most
\(1/(K-2.85)\), integrating only to the threshold if crossed.
Yet
\[
       1.27/K+(K-1)/(K-2.85)<1.09<F(1.1).
\]
For the last check, the positive fraction in (7) is convex as
a product of nonnegative nondecreasing convex functions.
On 16 equal subintervals the following are lower bounds for
\(1000/f\), obtained by taking the larger endpoint value of \(f\).
\[
 767,\ 893,\ 1031,\ 1170,\ 1304,\ 1413,\ 1473,\ 1406,\
 1287,\ 1141,\ 989,\ 845,\ 718,\ 609,\ 517,\ 441 .
\]
Multiplying their sum by \(1.1/16000\) gives more than \(1.10\).
Thus the induction reaches \(K\).

Finally \(q=A_1 B_{K-1}/s\) has \(\Re q>0,\ |q|\ge0.9\) by
(2). If \(Z_{2,K}=0\), (4) would give
\[
  \frac{\ell}{1+\ell}|\rho_{K-1}|
     =\left|\frac{1}{1+\ell}+q(1+\delta_{K-1})\right|
     \ge0.9|q|\ge0.81,
\]
contradicting \(2\cdot1.1/3<0.81\).

## The first shape shift at large K

Now let \(3\le H\le17,\ K\ge100000\). We have
\(43/15\le\ell\le17,\ 1.69<g<4.13\).
For \(0\le j\le K\) define
\[
  x=\frac{s}{A_0 n(K+1)},\qquad c=\frac{\ell-1}{\ell+1},
        \qquad b_*=\frac{2g}{1+\ell}.
\]
By (2),
\[
                   |x|\le1+3/K,\qquad \Re x\ge c-4/K .         \tag{8}
\]
Indeed \(c=(H-1)/(H+1+2/n)\). For \(j<K\) we have
\(0<\alpha_j\le19/K,\ |\gamma_j|\le(1+3/K)\alpha_j\) when
\(j\ge1\). Also \(|\delta_0|\le2/K\).

Put \(r_j=g\max_{t\le j}|\rho_t|\). As long as \(r_j\le1\),
\(|\delta_j|\le6/K\) by (3), since
\[
  K|\gamma_j|\,\frac{1+g}{1+\ell}
       \le(1+3/K)(1+1/n)(1+g)<5.6 .
\]
This maintains nonvanishing. By (5) and (6),
\[
     r_{j+1}-r_j\le\alpha_j f_*(r_j),\qquad
          f_*(r)=(1-r)^2/2+0.0005,\quad 1\le j<K.              \tag{9}
\]
Indeed after multiplication by \(g\) the product term in (6)
is at most \((1+r_j^2)/(2(1-19/K))\) and
\(g|M_1(u)|\le1.21\). In (5) the combined multiplier
\((1+3/K)/((1-19/K)(1-6/K)^3)\) is at most \(1+42/K\)
and the additive term after division by \(\alpha_j\) costs
at most \(150/K^2\). Subtract \(r_j\) as in (7).

Our initial bound gives \(r_1\le9/K\). The integral of
\(1/f_*\) from zero to \(r_1\) is at most \(20/K\).
Each further step costs at most \(\alpha_j/(1-19/K)\)
by (9) and \(f_*'\ge-1\). The total is less than 20 since
\(\sum_{j<K}\alpha_j\le H+1+2/n\). But the integral to \(0.94\)
exceeds 24, by bounding \(f_*(r)\) above on this interval by
\((1+0.001/0.06^2)(1-r)^2/2\). Thus
\[
           g|\rho_{1,j}|<0.94\quad (0\le j\le K).
\]

## Propagation through the first shape

Set \(r_i^*=1+0.002(i-9)\), so \(0.984\le r_i^*\le1.016\).
We prove, for \(1\le i\le H\),
\[
 \begin{array}{ll}
 Z_{i,j}\ne0,\quad g|\rho_{i,j}|\le r_i^*
                            & (2i-2\le j\le K),\\
 |\delta_{i,j}|\le20/K      & (2i-1\le j<K).
 \end{array}                                                       \tag{10}
\]
The case \(i=1\) was just proved. Once the first line at \(i\ge2\)
is known, the second follows using
\[
 \frac{Z_{i,j-1}}{Z_{i,j}}
     =\frac{1-\rho_{i,j}}{(1-\rho_{i,j-1})(1+\delta_{i-1,j-1})}
\]
in (3). Since \(\ell_i\ge\ell\) and \(1.016/g<1\), this gives
\[
 K|\delta_{i,j}|\le
 \frac{(1+3/K)(1+1/n)}{1-20/K}
       (1+1.016g)\frac{g+1.016}{g-1.016}<20 .
\]
For the last inequality split \(g\) at 3 and use the endpoint
bounds on the two factors separately.

### The disk estimate for one further shift

Assume (10) at \(i<H\) and take \(2i-1\le j<K\).
Write \(r=r_i^*,\ q=r_{i+1}^*,\ P=\ell-q^2>0\). Put
\[
 t=\frac{n(K+1)}{B_j}\frac{A_0}{A_i}\frac{A_0}{A_{i-1}},
 \quad d=1-t,\quad m=\frac{t}{1+\ell},\quad
 R=\frac{g}{1+\ell}\,t\frac{\ell_i}{\ell}.
\]
In (4) the added term has the form
\(w=x(m+R v)/(1+\delta_{i,j})\) with \(v=g\rho_{i,j},\ |v|\le r\).
To get \(1+w\ne0\) and \(g|w/(1+w)|\le q\), it suffices that
\[
 |q^2-P m x|+P|x|Rr+(q^2+qg)|\delta_{i,j}|\ \le\ qg .          \tag{11}
\]
Indeed this gives \(|q^2-Pw|\le qg\) after clearing the
denominator. Squaring yields \(g^2|w|^2\le q^2|1+w|^2\).

Each factor of \(t\) is at least \(14/15\), so
\(0\le d\le0.187\). Also
\[
  1-t\ell_i/\ell\ge\frac{\ell-1}{2\ell}d.                     \tag{12}
\]
In fact \(1/t\ge1+2(i-1)/A_0\) by multiplying the shape factors,
and \(t(\ell_i/\ell-1)=t(i-1)/a\).
Thus the reduction in radius in (12) is linear in \(d\).
The effect of the center displacement on the squared modulus
in (11) is quadratic when \(q=1\).

Here are the constants for (11). Divide by \(g\). Since
\(c^2+b_*^2=1\), (8) gives
\[
 |q^2-P m x|^2\le q^4 b_*^2+(q^2 c-P m)^2+16/K.
\]
Use \(\sqrt{a^2+b}\le a+b/(2a)\) for \(a>0,\ b\ge0\).
Because \(b_* g=2\ell/(1+\ell)\) and
\(q^2c-Pm=(\ell(q^2-1)+P d)/(1+\ell)\), it follows that
\[
 \frac{|q^2-Pm x|}{g}
 \le \frac{2q^2}{1+\ell}
     +0.26(|q^2-1|+d)^2+6/K
 \le \frac{2q^2}{1+\ell}
     +1.6(q-1)^2+0.78d^2+6/K.                                \tag{13}
\]
The coefficients use \(\ell/(4q^2(1+\ell))\le0.26\)
and \((u+v)^2\le1.5u^2+3v^2\).

By (8) and (12) the radius term divided by \(g\) is at most
\[
 \frac{P r}{1+\ell}-0.15d+4/K,
\]
since \(P r(\ell-1)/(2\ell(1+\ell))\ge0.15\).
The last term in (11) divided by \(g\) is below \(33/K\).
Now \(0.78d^2\le0.15d\) and
\[
 \frac{2q^2+P q}{1+\ell}\le q,\qquad
 1.6(q-1)^2+43/K<0.00085<
             \frac{P(q-r)}{1+\ell}.
\]
This proves (11). It gives the first line of (10) at \(i+1\)
for all the required indices \(j+1\), and completes the induction.
In particular \(Z_{H,K}\ne0\). The original moments have rational
coefficients up to nonzero scalars, so rational Bézout identities
give the assertion in every characteristic-zero field.
