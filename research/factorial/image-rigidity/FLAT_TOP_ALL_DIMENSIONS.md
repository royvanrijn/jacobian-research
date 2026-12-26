# A sharp two-moment theorem for a flat top in every dimension

Let \(K\) be a field of characteristic zero and
\(\Lambda(x^\alpha)=\prod_i\alpha_i!\), extended linearly.
Write \(S=x_1+\cdots+x_n\).

**Theorem (All integer degrees and dimensions).** For \(n\ge1\),
\(D\ge2\) integers and every \(c\in K\), put
\[
                        f=S^D+c x_1 S^{D-2}.
\]
For every positive integer \(m\), at least one of
\(\Lambda(f^m),\Lambda(f^{m+1})\) is nonzero. The uniform window
length two is sharp.

This is a computer-assisted proof. The main step covers infinitely
many orders and dimensions at once. A common root would give a nonreal
point of the unit disc at which a rational function takes a prescribed
real value. We show that after subtracting that value and multiplying
by a real linear polynomial, the imaginary part has a strict sign in
each open half-disc. The key estimates are at points of maximum
modulus of two auxiliary rational functions. Their denominators are
the same, so the *same* logarithmic derivative controls both maxima.
This also gives quantitative control of the Taylor tails.

This argument uses the section and Wronskian from
[the varying-dimension note](FLAT_TOP_UNIFORM_DIMENSION.md), with
their identities derived below. It bypasses the large finite box of
Theorem D there. The low degrees use Theorem B of that note. The
interpolation for the first ten orders follows the argument in
*The two-moment window for a flat top with a linear angular term*,
with a separate implementation here. The result addresses a particular
family with a two-order window. Expansion of the two summands generally
produces many monomials.

## The root disc and the two equations

For \(n=1\) apply [ordinary univariate binomial Strong Factorial](ORDINARY_BINOMIAL_RESIDUAL_REGION.md)
with lower exponent \(D-1\), gap one and terminal \(m+1\).
Assume \(n\ge2\). Put
\[
 r=D-1,\qquad M=m+n-1,\quad q=rm+n,\qquad
 P_m(c)=\sum_{k=0}^m\binom Mk(q)_k c^{m-k},
\]
where \((q)_k\) is rising. The moment is \(m!(q-1)!P_m/M!\),
by expanding and using
\(\Lambda(x_1^i S^j)=i!(i+j+n-1)!/(i+n-1)!\).
In particular \(c=-n(D-1+n)\) annihilates the first moment,
also for \(n=1\), proving sharpness. It suffices to prove
coprimality over \(\mathbb C\), since a rational polynomial gcd
equal to one gives a rational Bézout identity. At a real \(c\)
the even order in the pair has positive moment by integration on the
positive orthant against \(e^{-S}\). Therefore only nonreal \(c\)
need be considered.

Use the coordinates and parameters
\[
 x=1/c,\quad w=\frac{qx}{1+qx}=RW,\quad R=\frac m{M-1},
 \qquad t=1/m,\quad \ell=m/q,\quad \lambda=r\ell.
\]
We have \(0<R\le1,\ 0<\lambda\le1\). Every nonreal lower root gives
a nonreal \(W\) with \(|W|\le1\). Indeed, multiply \(x^m P_m(1/x)\)
by \((1-w)^m\). Its coefficients through degree \(m\) in \(w\)
are those of
\[
 (1-w)^{-(n-1)}\mathbb E(1+wY)^M,\qquad Y=X/q-1,
\]
where \(X\) has Gamma shape \(q\) and rate one. This follows by
completing the binomial before truncation, using
\(\mathbb E X^k=(q)_k\). The moments of \(Y\) are nonnegative by
the generating function
\(\exp(q\sum_{k\ge2}(s/q)^k/k)\).
For the contribution from \(w^i\) in the expectation, the ratio of
the coefficient at \(j-1\) to that at \(j>i\) is
\((j-i)/(n-2+j-i)\le R\) for \(j\le m\). The preceding coefficient
is zero at \(j=i\). The summed coefficients are positive, so
Eneström–Kakeya gives \(|w|\le R\).

### Moving through the unit shifts

For \(0\le j\le r\), write \(s=q+j,\ u=j/q\) and set
\[
 H_j=\sum_{a=0}^M\binom Ma(s)_a x^a,\qquad
 G_j=\sum_{a=0}^m\binom Ma(s)_a x^a,\qquad
 L_j=(M-m)\binom Mm(s)_{m+1}.
\]
Use \(\partial=x\,d/dx=(1-w)W\,d/dW\) and define
\[
 A=(1-w)^M H_j,\quad h_j=\partial H_j/H_j,\quad
 V_j=\frac{G_j\partial H_j-H_j\partial G_j}{L_j x^{m+1}},
 \qquad F_j=\frac{V_j}{(1-w)H_j}.
\]
The polynomial \(A\) in \(W\) depends on \(j\) and \(A(0)=1\).
Terms of index at most \(m\) in both rows cancel in the Wronskian,
so \(V_j\) is a polynomial in \(x\) of degree at most \(M-1\).
In particular \(F_j=(1-w)^{M-1}V_j/A\) is a quotient with numerator
degree at most \(M-1\) in \(W\).

The operator \(x\partial^2+(1+(s-M)x)\partial-Msx\) sends \(H_j\)
to zero and \(G_j\) to \(-L_jx^{m+1}\) by coefficient comparison.
Cross multiplication and subtraction give
\((1+(s-M+m+1)x+x\partial)V_j=H_j\).
On writing \(B_j=G_j/(L_j x^{m+1})\), the identity
\(sG_{j+1}=(s+\partial)G_j\) yields
\[
 B_{j+1}=X_j B_j-\frac{(1-w)F_j}{s+m+1},\qquad
 X_j=\frac{s+h_j}{s+m+1}.
\]
Let \(H_+,G_+\) denote the completed and truncated polynomials at
\((M+1,m+1,q+r)\). Pascal's identity gives
\[
 G_+=G_r+x(s_r+\partial)G_r+\frac{L_r x^{m+1}}{m+1},
 \qquad H_+=H_r+x(s_r+\partial)H_r,\qquad s_r=q+r.
\]
Consequently \(G_0=G_+=0\) requires
\[
 \begin{split}
 \mathcal E(W)&=\ell w F_r+
  (1+(r+h_r)w/q)\sum_{j=0}^{r-1} c_j F_j\prod_{i=j+1}^{r-1} X_i
       =\frac{1}{1+t},\\
 c_j&=\frac{m}{q+j+m+1},\qquad
 X_j=1+c_j(h_j/m-1-t).                                      \tag{1}
 \end{split}
\]
Indeed \(B_0=0\) and the upper equation divided by \(L_r x^{m+1}\)
becomes \((1+x(s_r+h_r))B_r-x(1-w)F_r+1/(m+1)=0\).
For a control without assuming either moment vanishes, the same
substitution gives
\[
 \mathcal E(W)=\frac{1}{1+t}
       -\frac{m(G_+H_0-H_+G_0)}{L_r x^{m+1}H_0}.              \tag{2}
\]
Here \(H_{j+1}/H_j=(s+h_j)/s\), so the coefficient of \(G_0\)
telescopes. All the divisions in (1) at candidate roots will be
justified by the disc estimate below.

## Control at a maximum of a rational function

The relevant comparison is the exterior growth bound recorded in
[Aziz and Rather, equation (7)](https://files.ele-math.com/articles/mia-02-14.pdf),
for \(P/A\) with numerator degree at most the denominator degree and
all poles outside the unit circle. We need the radial derivative at
a maximum, allowing missing degrees in \(A\). Here is a direct proof.

**Lemma (Radial derivative).** Suppose \(A\) has no zero on the
closed disc of radius \(a>0\), and \(\deg P,\deg A\le M\).
If \(g=P/A\) attains its positive maximum modulus on this disc at
\(|W|=a\), then
\[
 d=\frac{Wg'}{g}\in\mathbb R,\qquad
 0\le d\le M-2\Re\frac{WA'}{A}.                              \tag{3}
\]
Indeed the angular derivative of \(\log|g|\) vanishes there, and
its outward radial derivative is nonnegative. Rescale to radius one.
For \(A^*(Z)=Z^M\overline{A(1/\bar Z)}\) in that coordinate, the
function \(P/A^*\) is analytic in the closed exterior, including
infinity, and has the same boundary modulus. Its outward radial
derivative in log modulus is nonpositive at the same point by the
exterior maximum principle. Since
\(\Re(ZA^{*\,\prime}/A^*)=M-\Re(ZA'/A)\) on the circle, this gives
the upper bound.

### Two differential equations

At the fixed shift \(j\), put
\[
 z=\frac{WA'}{M R A},\quad p=1+Rt,\quad k=\ell p,\quad v=R\ell t,
 \qquad h_j/m=p(W+(1-RW)z).
\]
Here \(MR=mp\). Define
\[
 \begin{split}
 B&=kW(1-RW),\\
 D_0&=1+(Ru-k)W+R(k+\ell)W^2,\\
 D_1&=1+(Ru-\ell(1-R))W+\ell R W^2 .
 \end{split}
\]
Using primes for \(W\)-derivatives, we have
\[
 \begin{split}
 (D_0+B Rz)z+vW(1-RW)Wz' &= uW+\ell W^2,\\
 (D_1+B Rz)F_j+vW(1-RW)WF_j' &=1.                           \tag{4}
 \end{split}
\]
For the first identity divide the equation for \(H_j\) by \(H_j\)
and use \(h_j=Mw+(1-w)Y_0\) with \(Y_0=WA'/A\). This gives
\(h_j=Mw+(w/q)((j+h_j)(M-h_j)-\partial h_j)\).
After cancellation of \(1-w\) the equation for \(Y_0\) has right side
\[
 \frac wq\left[Mj+M(M-1)w+
 (M(1-2w)-j+w)Y_0-(1-w)(Y_0^2+WY_0')\right]=Y_0 .
\]
Divide by \(MR\). For the second use the equation for \(V_j\)
with \(V_j=(1-w)H_j F_j\) and \(R(n-2)=m(1-R)\).

### Enlarging the disc

Use the row of this table with the largest \(r_0\le r\).
The analytic part of the proof assumes \(m\ge m_0\).
The decimal entries are exact rationals.

| \(r_0\) | \(m_0\) | \(\rho\) | Taylor degree \(N\) |
|---:|---:|---:|---:|
| 5 | 256 | 1.05 | 600 |
| 6 | 128 | 1.15 | 200 |
| 7 | 64 | 1.23 | 140 |
| 9 | 50 | 1.40 | 94 |
| 12 | 32 | 1.60 | 68 |
| 16 | 11 | 1.70 | 60 |
| 32 | 11 | 2.30 | 40 |
| 64 | 11 | 3.00 | 32 |

The first finite check establishes on \(|W|\le\rho\), for \(s'=0,1\),
\[
 \begin{split}
 \Re(D_0+s'B)&>R|B|+t\rho+\ell\rho^2,\\
 \Re(D_1+s'B)&>R|B|+1/20.                                   \tag{5}
 \end{split}
\]
For reproducibility, let \(X=\Re W,\ Y=2X^2-\rho^2\).
Use \(Y\le\Re W^2\le\rho^2\) and
\[
 R^2|B|^2\le (R k\rho)^2(1-2RX+R^2\rho^2).
\]
With \(a=1+RuX\), the respective lower bounds for the four left
sides, in order \(0,1\) for each row, are
\[
 \begin{array}{ll}
 a+\ell RY+k(RY-X), & a+\ell RY,\\
 a+\ell(RY-(1-R)X), & a+\ell R((1+t)X-Rt\rho^2).
 \end{array}
\]
In each case subtract the last cost in (5), check positivity and
compare squares. The function `discs` uses \(128\) equal intervals in
\(R\in[0,1]\), \(512\) in \(X/\rho\in[-1,1]\), and the full
ranges \(0\le u\le1/m_0,\ 0\le t\le1/m_0,\ 0\le\ell\le1/r_0\).
The product \(RtX\) in its interval for \(a\) covers \(RuX\)
because \(t\) runs through the whole indicated interval.

We claim that \(A\) has no zeros on this disc and
\[
                    |z|<1,\qquad |F_j|<20 .                 \tag{6}
\]
Since \(z(0)=0\) and any zero of \(A\) gives a pole of \(z\), a
failure of the first two claims would give a first radius at which
the maximum modulus of \(z\) equals one, before any pole.
At a maximizing point apply (3). As \(v=k/M\),
the coefficient multiplying \(z\) in (4), after absorbing the
derivative, is \(D_0+B(Rz+d/M)\).
The number \(Rz+d/M\) lies on the segment from \(Rz\) to
\(1-R\bar z\) by (3). The real part of this coefficient exceeds
\(t\rho+\ell\rho^2\) by (5) at both endpoints and hence throughout.
This contradicts the first equation since \(u\le t\).
Now apply (3) at a boundary maximum for \(F_j\) on the full disc.
Its coefficient in (4) has the same segment description with \(D_1\).
The second line of (5) proves the remaining claim.

In particular \(|h_j/m|\le (1+t)(1+2\rho)<8\).
Since \(0<c_j\le\ell\), \(1-c_j(1+t)>0\) and \(r\ell\le1\),
each product in (1) has modulus at most \(e^8\).
It follows that \(\mathcal E\) is analytic on the closed disc and
\[
 |\mathcal E|\le20\ell\rho+20(1+\rho(t+8\ell))e^8<500000.    \tag{7}
\]
Here \(t\le1/11,\ \ell\le1/5,\ \rho\le3\).

## Certifying a strict sign on the semicircle

For each parameter box choose one
\(\gamma\in\{0,1/4,2/5,11/20,3/4,19/20\}\).
The second finite check establishes
\[
 \frac{\Im[(1-\gamma W)(\mathcal E(W)-1/(1+t))]}{\sin\theta}>0,
 \qquad W=e^{i\theta},\quad 0<\theta<\pi .                  \tag{8}
\]
The multiplier allows one test to work even when the unmodified
imaginary part is very small. The imaginary part in (8) is harmonic
on the upper half-disc and zero along the diameter, since the functions
have real coefficients. By the minimum principle it is strictly
positive in the interior. Conjugation handles the lower half-disc.
This excludes (1) at every nonreal candidate in the closed unit disc.

Here are the full checks for (8).

### Coefficients and tail

Keep through degree \(N\) in \(\mathcal E\) before forming the product
in (8), and keep degree \(N+1\) of that product. For \(i\ge1\),
\[
 U_{i-1}(\cos\theta)=\frac{\sin(i\theta)}{\sin\theta}
    =\sum_{j=0}^{i-1}e^{\mathrm i(i-1-2j)\theta},
\]
where \(\mathrm i=\sqrt{-1}\). Thus the absolute value is at most
\(i\), and the derivative in \(\theta\) at most \(i^2\).
By (7) and Cauchy's coefficient bound the cost of all discarded
terms in (8) is at most
\[
 10^6\sum_{i>N}(i+1)\rho^{-i}
  =10^6\rho^{-N}\left(\frac{N+2}{\rho-1}
           +\frac{1}{(\rho-1)^2}\right)<1/100.               \tag{9}
\]
The last comparison uses exact fractions in each row.

Taylor coefficients of \(z,F_j\) follow successively from (4),
starting at \(z_0=0,\ f_0=1\). With \(a=Ru,\ b_i=[W^i]z^2\),
\(g_i=[W^i]zF_j\) and negative indices zero, they are
\[
\begin{split}
 z_i={}&u[i=1]+\ell[i=2]+(k-a-v(i-1))z_{i-1}\\
 &-R(k+\ell-v(i-2))z_{i-2}-kR(b_{i-1}-Rb_{i-2}),\\
 f_i={}&-(a-\ell(1-R)+v(i-1)) f_{i-1}
       -R(\ell-v(i-2))f_{i-2}-kR(g_{i-1}-Rg_{i-2}).
\end{split}                                                  \tag{10}
\]
To reduce interval width the checker substitutes up to ten rows of
the first recurrence before evaluating it. At \(i\ge11\), both
squares involved have index \(h\ge9\), so use exactly
\[
 b_h=2\sum_{d=1}^4 z_d z_{h-d}
      +\sum_{d=5}^{h-5} z_d z_{h-d}.
\]
The last sum is stored separately. A substitution propagates to at
most six previous indices. No coefficient from a later index is used.

For each integer \(5\le r<192\), cover \(0\le R\le1\) and
\(0\le t\le1/m_0\) by bisection. The actual
\(\ell=R/(1+(r-1+2t)R)\) increases in \(R\) and decreases in \(t\),
and \(u=j\ell t\). At each shift calculate (10). Starting at zero,
replace the accumulating polynomial \(T\) by
\(X_jT+c_jF_j\) for \(0\le j<r\). Apply the final multiplier and
addition in (1). All operations can be truncated modulo \(W^{N+1}\).
For \(r=5\) start from 256 equal pieces of the \(R\)-interval.
The first 48 coefficients, when fewer than the full computation,
are only a preliminary test for further subdivision.

### One check for every integer \(r\ge192\)

This step avoids an unbounded loop of unit shifts. Use the independent
ranges \(R,\lambda\in[0,1]\), \(t\in[0,1/11]\),
\(\beta=1/r\in[0,1/192]\). Here \(\ell=\lambda\beta\).
For \(x_0\in[0,1)\) let
\(i=\lfloor r x_0\rfloor,\ j=r-1-i\).
The sum in (1) is the integral over \(0\le x_0<1\) of
\[
 \lambda\frac{F_j}{1+j/q+\ell(1+t)}
       \prod_{a=j+1}^{r-1} X_a.                             \tag{11}
\]
The integrand is constant on each of the \(r\) elementary intervals.
Enclose it instead on 32 equal bins, including either limit at
endpoints by closed bounds. For each bin use
\[
 \begin{split}
 y=i/r&\in[\max(0,x_0-1/r),x_0],\\
 j/q&\in t\lambda[\max(0,1-x_0-1/r),1-x_0],\\
 a/q&\in t\lambda[1-x_0,1]\quad(j<a<r).
 \end{split}
\]
In interval evaluation of \(y\) the subtraction of the whole
\(\beta\)-interval includes the right endpoint \(x_0\).

Factor each \(X_a\) as
\[
 X_a=\frac{1+a/q}{1+a/q+\ell(1+t)}
       (1+\ell B_a),\qquad B_a=\frac{h_a/m}{1+a/q}.
\]
The product of scalar factors is \(e^{-s}\), where
\[
 s=\sum_{a=j+1}^{r-1}\log\left(1+\frac{\ell(1+t)}{1+a/q}\right)
   \in\frac{y\lambda(1+t)}
    {1+t\lambda[1-x_0,1]+[0,\ell(1+t)]}.
\]
This follows by bounding the integral for each logarithm by its
endpoint rectangles. Evaluate the decreasing exponential at the
two enclosing endpoints. The degree-16 Taylor polynomial at zero
with error \(10^{-9}\) suffices since the arguments are in \([0,2]\)
and \(2^{17}/17!<10^{-9}\).

Use (10) with the full indicated range of \(a/q\) to form a common
coefficient interval polynomial \(\mathcal B\) for all \(B_a\).
Its constant term vanishes, and its linear coefficient is exactly
\(p\), since \(z_1=a/q\). The nonscalar product is enclosed
coefficientwise through degree \(N\) by the interval polynomial
\[
 \sum_{d=0}^{N}
 \left(\frac{\lambda^d}{d!}
       \prod_{b=0}^{d-1}\max(0,y-b\beta)\right)\mathcal B^d.   \tag{12}
\]
Indeed the multiplier is \(\binom i d\ell^d\), including zero
for \(d>i\). Each choice of \(d\) factors gives a product enclosed
by the interval power, since separate copies may take different
values. Convexity of each coefficient interval encloses their average.
The zero constant means higher powers cannot contribute. The checker
uses Horner evaluation for (12). Multiplying by the other factors in
(11) and averaging the 32 bin enclosures bounds the integral. The final
shift \(j=r\) in (1) uses \(u=t\lambda\) directly.

### From coefficient intervals to all angles

Write \(a_i\) for the midpoint, rounded toward zero on the fixed-point
grid, of each coefficient interval after the subtraction and linear
multiplication in (8). Let \(e_i\) bound the distance to either endpoint.
For \(i\le72\) evaluate \(\sum_i a_i U_{i-1}\) at the cosines
\[
 \pm\frac{128^2-j^2}{128^2+j^2},\qquad 0\le j\le128.
\]
Every angle in \([0,\pi]\) is within \(1/128\) of such an angle,
by the derivative of \(2\arctan(j/128)\) and reflection.
Charge \(ie_i+i^2|a_i|/128\) for interval and mesh errors.
For \(72<i\le N+1\) simply charge \(i\) times the larger absolute
endpoint. The test requires the minimum mesh sum to exceed these
charges, (9), and the rounding bound below.

The C++ checker encloses all interval endpoints in units
\(\delta=2^{-50}\). It rounds products down and up by signed
integer shifts, and reciprocals of positive intervals by integer
division. Endpoints are bounded by \(2048\) in absolute value.
An excessive bound in a trial box forces a split. Sums of two
stored endpoints fit signed 64 bits, and products use signed 128
bits. Bisection covers both closed halves. At depth 35 an unresolved
box fails the run. No bound on convergence of this search is assumed.

For the mesh table the cosine error is at most \(\delta\).
At that perturbed cosine, still in \([-1,1]\), evaluate the recurrence
\(U_d=2xU_{d-1}-U_{d-2}\) with a rounding error at most \(\delta\)
per step. Each error propagates with multiplier another \(U_h\),
bounded by \(h+1\). The total error through index \(i-1\) from
rounding is at most \(i^2\delta\). Comparing the two exact recurrences
at the two cosines contributes at most \(2i^3\delta\) by the same
estimate with forcing bounded by \(2i\delta\). Thus the table
entries have magnitude below 73 and the charge \(10^8\delta\)
per entry suffices after multiplication by \(|a_i|\le16\).
The integer mesh sums in units of \(\delta^2\) are bounded by
\(72\cdot73\cdot16\cdot2^{100}<2^{127}\).
The error accumulator in units of \(\delta\) uses 128 bits as well.
Only a cost below 100 is converted to the product scale.

## The remaining orders and degrees

For \(1\le m\le10\) the resultant
\(\operatorname{Res}_c(P_m,P_{m+1})\) has nonnegative coefficients
in \(D-2,n-2\) and positive constant term, by exact interpolation.
Indeed assign weight \(i\) to the coefficient at index \(i\) in
each descending row. Rescaling by these weights rescales every root
linearly, so the monic resultant has weight \(d=m(m+1)\).
The individual coefficient has degree at most \(i\) in \(D\) and
\(2i\) in \(n\). Hence grids \(0,\ldots,d\) and \(0,\ldots,2d\)
in the shifted variables suffice. The checker uses forward differences
and the binomial polynomial basis, multiplying by \(d!(2d)!\)
to clear denominators. This establishes positivity throughout the
required quadrant.

For \(5\le r<16,\ 11\le m<m_0\), use the
[one-prime test](FLAT_TOP_UNIFORM_DIMENSION.md#one-prime-tests-every-dimension-at-a-fixed-order).
It applies at any \(m\ge3\) with \(p>D(m+1)\). In brief, after
removing powers of \(c\) the two rows have gcd of degree at most one
for every residue \(n\bmod p\). A nonunit common root in the upper
factorial interval is excluded by the incompatible valuations in the
two rows. In the lower interval it requires equality of the endpoint
ratios in (16) there, also tested for every index. Thus an integral
monic common factor would remain of full degree after reduction and
stripping powers of \(c\), impossible since a common nonreal root
comes with its conjugate. We use exactly the two conditions of that
proof, with new primes for this range. This covers all pairs below
the table. For \(1\le r\le4\) use
[Theorem B](FLAT_TOP_UNIFORM_DIMENSION.md#the-exact-small-degree-argument)
directly. The cases exhaust every positive order and integer degree,
proving the theorem.

## Computational evidence and scope

Run from the root using CPython 3.12.3, python-flint 0.9.0,
NumPy 1.26.4 and g++ 13.3.0 on Ubuntu 24.04.

~~~sh
.venv/bin/python research/factorial/image-rigidity/flat_top_uniform_dimension.py
.venv/bin/python research/factorial/image-rigidity/flat_top_all_dimensions.py
~~~

The first command checks the low-degree input. The
[new driver](flat_top_all_dimensions.py) reuses the prime test in
[that checker](flat_top_uniform_dimension.py) and builds the
[interval certificate](flat_top_angular_certificate.cpp) with
C++20 and assertions enabled. It requires successful exit from
every part. Internal results were as follows.

* Interpolation at 64,866 grid points gave nonnegative coefficients
  and positive constant terms at all ten orders. An extra point per order checks
  evaluation away from the grid. For example \(m=1,n=D=2\) gives
  \(P_1=c+6\), \(P_2=c^2+12c+60\), with resultant 24.
* The 669 successful primes, one for each additional degree and order
  pair, used 358,707 dimension residues. The largest prime was 1549.
* The eight disc and tail checks passed. The numbers of accepted
  boxes were 3,047 at \(r=5\), 18,759 in total at \(6\le r<192\),
  and 78 for all \(r\ge192\). Every accepted box satisfies (8).
* Direct polynomial expansions of (2) agree with the interval
  recurrences through degree 32 at six triples, including \(r=192,999\).
  The sign test accepts a positive linear imaginary part and rejects
  a deliberately reversed one. These controls check the implementation.
  The proof uses the covering checks above.

This is internal evidence. There is no independent replay, formal
verification or external review of this argument. Real nonintegral
top degrees and other lower terms need separate arguments. The
integer shifts in (1) are essential to this proof.
