# Root radii above directed curvature one

**Theorem.** Take distinct nonnegative integer exponent columns in
any finite dimension. Suppose that after interchanging columns if
necessary the only private row is \((1,0)\). Drop equal rows.
On the unequal shared rows \((a,b)\) put
\[
  d=|b-a|,\qquad Y=\sum d^2/b,\qquad D=\sum(b-a).
\]
For \(m=n+1,\ n\ge1\), the two ordinary factorial moments have no
common projective zero in characteristic zero if
\[
             D\ne1,\qquad Y\le1+\frac1{5n^{1/3}}.                 \tag{1}
\]
Here \(D\ne1\) means unequal total degrees. There is also a test
(3) below for individual profiles with unrestricted \(Y\).

The [logarithmic path theorem](MULTIVARIATE_LOG_MOMENT_PATHS.md)
covers \(Y\le1\), and the [connected graph theorem](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md)
covers \(n\le13\). The issue above one is that the coefficients
may lose log concavity near the end. We need only unimodality
after scaling by the modulus of a root. We prove it by bounding
that modulus. This part for \(n\ge8000\) is independent of \(D\).

For comparison, [Rather, Wani and Dar, Theorem 5 as recalled in their introduction](https://www.math.nthu.edu.tw/~amen/2022/AMEN-211111.pdf)
allows several rescaled leading coefficients in an Eneström–Kakeya
estimate. Here the required disk has the exact radius of the last
coefficient ratio, despite larger ratios in the interior.
We compare the autocorrelations of the positive and negative
parts of the coefficient differences.

## A radius test in every curvature range

Normalize the constant term at order \(j\) to one. Write
\[
 P_j(s)=\sum_{k=0}^j p_{j,k}s^k,\qquad
 p_{j,k}=\frac1{k!}\prod_{a,b}\frac{(ja+(b-a)k)!}{(ja)!},
 \qquad
 r_{j,k}=p_{j,k-1}/p_{j,k},\quad r_j=r_{j,j},\quad
 R_j=\max_{1\le k\le j}r_{j,k}.
\]
In each increasing row use slots \(t=1,\ldots,d\) with sign
\(\epsilon=1\), and in each decreasing row \(t=0,\ldots,d-1\)
with sign \(\epsilon=-1\). Set
\[
 \gamma=\frac{d}{b-\epsilon(d-t)/j},\qquad
 f(x)=\log(1-x)-\sum_{\rm slots}\epsilon\log(1-\epsilon\gamma x).
\]
In an increasing slot \(\gamma<1\). Directly
\[
 \log(r_{j,j-l}/r_j)=f(l/j),\qquad
 (1-x)f'(x)=-1+\sum_{\rm slots}\frac{\gamma(1-x)}{1-\epsilon\gamma x}.
                                                                    \tag{2}
\]
The right side is nonincreasing on \(0\le x<1\). Thus the ratio
list in reverse order increases to a maximum and then decreases,
allowing an empty part. For \(0<r\le r_j\), the reversed scaled
list \(p_{j,j-l} r^{j-l}\) has consecutive ratios
\(r_{j,j-l}/r\) starting at or above one, and is unimodal.
Every root of \(P_j\) has modulus at most \(R_j\), by multiplying
\(P_j(R_j z)\) by \(1-z\) and comparing the last coefficient to
the others for \(|z|>1\).

Here are additional sufficient conditions for coprimality:
\[
 \begin{array}{ll}
 D\le0,\quad R_n\le r_m,\\[2pt]
 \big(D\ge1+3Y/2\ \text{or}\ (D\ge2,\ Y\le1.084)\big),
                      \quad R_m\le r_n.
 \end{array}                                                       \tag{3}
\]
In either line it suffices to bound the modulus of a hypothetical
common root by the rightmost radius.

Indeed the two endpoints are nonzero and real common roots are
excluded by the even power integral. For nonreal roots use (2)
of [log-concave division](MULTIVARIATE_LOG_CONCAVE_DIVISION.md)
on the reversed polynomials. Its proof only needs unimodality
at the candidate modulus, preserved by reversal and reciprocal
scaling. In the first line the denominator comes from \(P_m\)
and \(P_n/P_m\) has nonnegative coefficients through \(n\) by
(1) of the logarithmic path theorem, independently of \(Y\).
In the second line the denominator comes from \(P_n\). We show
that \(P_m/P_n\) has nonnegative coefficients through \(m\),
strictly positive at \(m\). The sign test then applies, and the
rational Bézout identity extends the conclusion from \(\mathbb C\).

### The second quotient

Use (3)–(5) of the [path argument](MULTIVARIATE_LOG_MOMENT_PATHS.md).
For a path of length \(l\le n\), the logarithmic derivative of its
weight with respect to the order \(u\in[n,m]\), times \(u\), is
\((D-1)l+1-E\). Each of the \(l\) blocks has one regular loss per
stay or initial denominator, at most \(c=d/b\) per slot. Each
further denominator after the \(k\)-th down step has loss at most
\(c(l-k)/u\). Since all \(c\le Y\), this gives
\(E\le Yl+Y(l-1)/2\), sufficient when \(D\ge1+3Y/2\).

For \(Y\le1.084\) all \(c\le1/2\), except possibly a single
decreasing row \((2,1)\). This follows from integrality and
\(d^2\le1.084b\). First suppose there is no exception. In block
\(h\) take \(y=h/u\). Each regular loss is at most
\[
              \frac{2cy}{1+y}\le c(2+8y)/9
\]
by the path estimate for an increase and the bound \(cy\) for a
decrease. Summing and charging the extra denominators gives
\[
          E\le Y(2l/3+4/9)+(l-1)/4 < l+1 .
\]
In the exceptional case the loss in that row is bounded by
\(g(y)=y/(2-y)\), with \(y=h/u\) for the initial denominator
and \(y=(l-k)/u\) after down step \(k\). The other regular losses
total at most \(0.084l\). Extra denominators in any row are
bounded by the same \(g\), since \(g(y)\ge y/2\).
Consequently
\[
          E\le0.084l+1+2l\int_0^1g(y)\,dy
            =0.084l+1+2l(2\log 2-1)<l+1
\]
by monotonicity and the left Riemann sum. Thus for \(D\ge2\)
the path weights are nondecreasing. Summing gives nonnegative
coefficients of \(\log(P_m/P_n)\) through \(n\), and (3) of
the path theorem gives strict positivity at \(m\).
Exponentiation proves the claim.

## Comparing the last ratios at the two orders

For the rest assume (1) with \(Y>1,\ n\ge14\), except that
\(D=1\) is also allowed in the single-polynomial estimates.
Thus \(Y\le1.084\). In increasing slots \(d/b\le1/2\) and
\((d-1)/b\le1/4\). For the latter use \(b\ge4\) for \(d=2\),
\(b\ge9\) for \(d=3\), and \(d^2/1.084\ge4(d-1)\) for \(d\ge4\).
Write \(\delta_j=\sum\gamma-1\). Summing the corrections from
the increasing slots and dropping the nonpositive corrections
from the decreases gives
\[
 \delta_j\le Y-1+\frac{Y}{8j(1-1/(4j))}
                    \le Y-1+0.14/j .                            \tag{4}
\]
Also \(\gamma\le0.51\) on increases. Expanding (2) and bounding
each decreasing logarithm by its linear term gives
\[
                  f(x)\le\delta_j x-0.21x^2 .
\]
Indeed the sum of the increasing \(\gamma^2\) is at most
\(0.51(1.084+0.14/14)\), and higher powers only improve the
bound. For \(n\ge1000\) replace \(0.21\) by \(0.24\) using
\(\gamma\le0.501\) on increases and \(Y\le1.02\).

For \(14\le n<8000\) these inequalities give, at both orders,
\[
                 \log(R_j/r_j)<0.86/n .                         \tag{5}
\]
In fact \(n\max f\) is at most
\((0.2 n^{1/6}+0.14/\sqrt n)^2\) divided by \(0.84\) up to
\(n=1000\) or \(0.96\) from \(1000\) onward. Bound the first
term at the upper and the second at the lower end of each range.
Extend \(r_j\) by its product of linear factors to real \(j\).
Then
\[
           j\frac{d}{dj}\log r_j
             =1-D-\sum_{\rm slots}\frac{d-t}{jb-\epsilon(d-t)} .
\]
The sum is at most \(Y/j\), since on increases the average of
\(d-t\) is \((d-1)/2\) and the denominator is at least
\(jb(1-1/(4j))\). For \(D\le0\) we get
\(\log(r_m/r_n)\ge (1-1.084/n)/(n+1)>0.86/n\).
For \(D\ge2\) we have \(\log(r_n/r_m)\ge1/(n+1)\).
This proves (3)'s radius condition on the respective sides.

## A disk from the differences

Let \(n\ge8000\) and \(j=n\) or \(m\). We prove that **every**
zero of \(P_j\) has modulus at most \(r_j\).
Set
\[
 u_l=p_{j,j-l}r_j^{-l}/p_{j,j},\quad 0\le l\le j,\qquad
 u_{-1}=u_{j+1}=0,\qquad
 B_l=(u_l-u_{l-1})_+,\quad C_l=(u_{l-1}-u_l)_+ .
\]
The list starts at \(u_0=u_1=1\) and is unimodal by (2).
If it never exceeds one, \(R_j=r_j\) by (2) and the claim
follows. Otherwise it suffices to prove
\[
 \max u_l<2,\qquad
 \sum_l B_l B_{l+h}\le\sum_l C_l C_{l+h}\quad(h\ge1),              \tag{6}
\]
extending by zero. Indeed \(B(z)-C(z)=(1-z)\sum_l u_l z^l\)
for the generating polynomials. The sums of \(B_l,C_l\) agree.
Expanding squared moduli on the circle and subtracting the
values at one gives \(|B(z)|\ge|C(z)|\) by (6), since
\(\cos(h\theta)-1\le0\). Also \(B_0=1\) dominates the remaining
sum of the \(B_l\). The maximum modulus principle applied to
\(C/B\), which vanishes at zero, excludes any zero of \(B-C\)
inside the unit disk. Reversal gives the asserted radius.

### Bounds for the autocorrelations

In this case \(\delta_j>0\). Put
\[
 \kappa=1-\sum_{\rm slots}\epsilon\gamma^2,\quad
 L=j^{2/3}/\kappa^{1/3},\quad v=\delta_j j^{1/3}/\kappa^{2/3}.
\]
We have \(0.49\le\kappa\le2.02,\ L\ge300,\ 0<v\le0.34\).
Indeed \(Y\le1.01\), \(\sum\gamma\le1.011\),
\(\gamma\le0.501\) on increases, and (4) gives the bound on \(v\).
For \(0\le t\le3\), \(x=tL/j\le0.2\), we have
\[
      vt-t^2/2-0.06t^3\le L f(x)\le vt-0.49t^2.                 \tag{7}
\]
The error below the quadratic is bounded by
\(L x^3/(3(1-x))\), since decreasing slots contribute at least
their quadratic Taylor polynomials. This is at most \(0.06t^3\)
by \(j^{1/3}\ge20\) and \(\kappa\ge0.49\). For the other side
all coefficients from degree three onward in \(f\) are at most
\(0.011\) divided by their degree, since every \(\gamma\le1\).
Thus the upper error is at most \(0.011L x^3/(3(1-x))\).

By (2) and (7), \(B_{l+1}\) can be positive only for
\(l/L<v/0.49\). It follows that
\[
 \max u_l\le \exp\big((0.34/0.49+1/300)\,0.34^2/1.96\big)<1.05 .
\]
For \(h\ge1\), the left side in (6) vanishes if \(h>0.71L\).
In all cases it is at most \(1.05^2 v^2/(1.96L)\), since for
\(i\ge1\), \(B_i\le1.05\,v^2/(1.96 L)\) by \(1-e^{-x}\le x\)
for \(x\ge0\), and \(\sum B_l=\max u_l\).

Take \(v\in[a,b]\) in the table below. For \(t=l/L\) in
\([0.75,3]\), (7) gives
\[
 LC_{l+1}\ge d(t)=0.98(0.49t^2-bt)
    \exp\big(a(t^2/2-t/600)-t^3/6-0.015t^4\big).                \tag{8}
\]
Indeed sum the lower bound in (7) from index zero to \(l-1\)
to estimate \(\log u_l\), using left sums for the negative terms.
For \(1-u_{l+1}/u_l\) use the upper bound in (7) and
\(1-e^{-x}\ge0.98x\) on \(0\le x\le 4.41/300\).
The positive function \(d\) is log concave on this interval by
two differentiations. For \(s=0.75,1,1.25,1.5,1.75,2\), put
\[
 d_s=\min(d(s),d(s+0.25)),\qquad
 e_s=\min(d(s),d(s+0.96)).
\]
There are at least \(L/4-1\) indices with \(l/L\in[s,s+0.25)\).
For \(1\le h\le0.71L\), the two terms in (8) at indices \(l,l+h\)
are bounded below using \(d_s,e_s\) respectively. Therefore
\(L\sum_l C_l C_{l+h}\ge (1/4-1/300)\sum_s d_s e_s\).

| \([a,b]\) | Strict lower bound for this last expression | Strict upper bound for \(1.05^2 b^2/1.96\) |
| --- | ---: | ---: |
| \([0,0.17]\) | 0.059 | 0.017 |
| \([0.17,0.28]\) | 0.063 | 0.045 |
| \([0.28,0.34]\) | 0.067 | 0.066 |

The table uses the degree 31 Taylor polynomial at zero as a lower
bound for the exponential, by the positive even-order remainder.
The [rational checker](verify_multivariate_supercritical_root_radius.py)
reproduces all six comparisons. This proves (6), completing the
radius bound. Applying the quotient tests above proves (1).

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_supercritical_root_radius.py
~~~
