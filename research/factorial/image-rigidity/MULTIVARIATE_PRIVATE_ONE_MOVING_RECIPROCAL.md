# A reciprocal at the moving zero for one private unit

Orient the private row as \((1,0)\), delete equal rows and write
\((a_i,b_i)\) for the remaining positive integer pairs. Put
\(D_i=|b_i-a_i|\) and \(\gamma=\sum_i D_i^2/b_i\). We study the
finite [shifted recurrence](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#multiplying-the-test-product-by-w-1)
at a root, including a possible multiple root.

At criticality the [reciprocal at one](MULTIVARIATE_SHARED_RECIPROCAL_MOTION.md#the-corresponding-transformation-for-one-private-unit)
leaves a double zero in the symbol at the positive endpoint.
One factor can be removed at the **moving** zero instead.
The reciprocal of the other factor still grows near criticality,
but the source in the finite recurrence contains a difference
which cancels this growth. We give bounds on the series, on
its change between two orders and on the resulting finite
operators. These bounds do not assume simplicity or a bound on
the number of shared rows.

## The finite equations and the result

Let \(m\ge14,\ h=1/m\). For each row set
\(\sigma=\operatorname{sign}(b_i-a_i)\) and take \(D=D_i\)
factors with \(\ell=1,\ldots,D\) if increasing and
\(\ell=0,\ldots,D-1\) if decreasing. In a row use one time
\(0\le t_i\le1\) for all its factors. Define
\[
 G(w)=\prod\left(\frac{a_i+\sigma\ell h+\sigma t_i D w}
                        {a_i+\sigma\ell h+\sigma t_i D}\right)^\sigma,
 \qquad (k+1)p_{k+1}=m p_k G(kh),\qquad p_m=1.
\]
Require positive denominators for the decreasing rows.
This is automatic along the entire path under the bound on
\(\gamma\) below, since \(D^2/b_i\le1+.002m^{-1/3}\) implies
\(b_i\ge D\). At time one the roots \(u\) of \(\sum_{k=0}^m p_k u^k\) are
positive rescalings of the roots of the factorial moment
polynomial, by taking successive ratios. We use both
\(q=G'(1)\) and the mean \(p\) after translating by one mesh step:
\[
 g(w)=G(w-h)/G(1-h)=\prod (1+\sigma c(w-1))^\sigma,\quad
 c=\frac{t_iD}{a_i+\sigma\ell h+\sigma t_iD(1-h)},\quad
 p=g'(1)=\sum c,\qquad v=uG(1-h).
\]
Thus the inverse coefficient ratio at index \(k\) in the
variable \(v\) is exactly \((kh)/g(kh)\), \(1\le k\le m\).

**Theorem.** Suppose either
\[
              q\le 1+.002 m^{-1/3}
       \qquad\text{or}\qquad \gamma\le 1+.002 m^{-1/3}.           \tag{1}
\]
The second condition covers the whole interpolation. At every
root there is a solution \(z\) of \(z=v g(z)\) in the open unit
disk on the branch from zero. Write
\[
 D_z(w)=\frac{g(w)-g(z)}{w-z},\quad
 K(w)=\frac{w-z}{w-vg(w)}=\frac1{1-vD_z(w)},\quad
 B_h(w)=(w-1-h)K(w),\quad
 \lambda=(1-p)_++\sqrt{|1-v|}.
\]
For \(A(w)=\sum A_iw^i\) let
\(\|A\|_R=\sum |A_i|R^i\), with \(R=1\) if omitted. Then
\[
 \lambda\ge .7m^{-1/3},\quad R=1+\lambda/10000,\qquad
 \|K\|_R\le1024/\lambda,\qquad \|B_h\|_R\le 10^6.                \tag{2}
\]
In particular the bound on \(B_h\) is uniform through \(q=1\).
The large numerical constants here allow a single argument for
both signs of every row. At \(p=1,v=1\) itself, \(K\) cannot be
bounded. In the example \(g(w)=1/(2-w)\) we have
\(z=1-\sqrt{1-v}\) and
\(K(w)=(2-w)/(2-z-w)\), so even for real \(v\uparrow1\)
one needs the inverse square root in (2). The example is the
zero-mesh factor of the shared row \((2,1)\).

The [limiting velocity comparison](MULTIVARIATE_PRIVATE_ONE_MIXED_VELOCITY.md#the-inverse-and-the-limiting-velocity)
uses the same inverse equation at zero mesh. Its disk derivative
estimate diverges as the mean increases to one. The estimates
here are on the **actual roots** and take account of the
distance to the positive ray. The exact action of \(B_h\)
and a two-order estimate are given below.

## Bounds for the factor law

The proof works whenever the increasing \(c\)'s are at most
\(.54\) and
\[
           p\le1+.53h+.005m^{-1/3}<1.04.                         \tag{3}
\]
Indeed each \(c\) increases with \(t_i\). Under the condition on
\(\gamma\), a decreasing \(c\) is at most \(D/b_i\). For an
increasing row \(D/b_i\le1/2\) by integrality and \(D^2/b_i\le
1+.002m^{-1/3}\). Its final \(c\) is at most
\((D/b_i)/(1-h/2)\). Hence \(p\le\gamma/(1-h/2)\), which
gives (3).

Under the condition on \(q\), write \(r\) for the contribution
of a factor to \(q\). Then \(c=r/(1-\sigma rh)\).
For an increasing row with \(D=1\), \(c\le1/2\). For \(D\ge2\)
increasing, the largest positive \(r\) of the row divided by
the smallest is at most \(1+(D-1)h\), by their denominators.
Consequently
\[
 r_{\max}\le q\frac{1+(D-1)h}{D+(D-1)h}\le15q/29<.518.
\]
Thus all increasing \(c\)'s are below .54 and
\(p\le q/(1-.518h)\le q+.54h\), sufficient for (3).

Regard \(g\) as the probability generating function of an integer
\(X\), a sum of independent Bernoulli and geometric variables
of means \(c\), the latter supported from zero. Write \(g_i\)
for its coefficients. Put \(e=(p-1)_+,\ \eta=(1-p)_+\) and
\[
 C(w)=\frac{g(w)-1-p(w-1)}{(w-1)^2}
       =\sum_{j\ge0} C_jw^j,\quad
 C_j=\mathbb E(X-1-j)_+,\quad
 b=C(1)=\tfrac12(p^2-\sum\sigma c^2).
\]
In particular \(C_0=p-1+g_0\),
\(g_0\ge\exp(-1.45p)>.22\), by bounding
\(-\log(1-c)/c\) up to .54 and \(\log(1+c)/c\) for geometric
factors. Also \(b\le p^2\) and \(b\ge p(p-.54)/2\).

We will use
\[
 C_{j+1}\le\frac{p}{1+p}C_j,\qquad
 C(r)\ge\frac{b}{1+p(1-r)}\quad(0\le r\le1).                  \tag{4}
\]
Here is a short proof. For a mass function \(a\) on the
nonnegative integers use the upper triangular matrix
\((a_{j-i})_{i,j\ge0}\), with negative subscripts zero.
The matrices for a single Bernoulli or geometric law have
nonnegative minors of order two, directly. Matrix multiplication
implements convolution and preserves this property by the
two-by-two minor expansion. This proves log concavity without
internal zeros. Thus the conditional excess \(X-k\) given
\(X\ge k\) has decreasing likelihood ratio relative to \(X\),
since \(g_{j+k}/g_j\) is nonincreasing. Its mean is at most
\(p\), by pairing the terms of the covariance with \(j\).
Use \(k=j+2\) to get \(C_{j+1}\le p(C_j-C_{j+1})\), also
valid for empty tails. The second assertion follows by comparing
the masses \(C_j/b\) in the same way with a geometric law of mean
\(p\), using the decreasing test \(r^j\). It is trivial if \(b=0\).

## The distance to the positive ray

Put \(s=\sqrt{|1-v|}\) and \(\theta=|\arg v|\le\pi\).
We claim
\[
         s\ge .7m^{-1/3},\qquad s\ge\sqrt{3/m},\qquad e\le .09s. \tag{5}
\]
We give the concentration argument for the translated law so it
also covers intermediate times. On the radius of a root let
\(K_0\) have probabilities proportional to the absolute values
of the terms of the polynomial. Up to an additive constant its
log inverse successive ratios are \(l(k/m)\), where
\(l(x)=\log(x/g(x))\). For \(0<x\le1\),
\[
 l'(x)\ge\frac{.46(1-x)-e}{x(1-.54(1-x))}
             \ge .46(1-x)-1.2e.
\]
Indeed \(xg'(x)/g(x)\le px/(1-.54(1-x))\). A negative numerator
requires \(1-x<.04/.46\), where the denominator is greater
than \(1/1.2\).

Take an independent copy \(K_1\) and condition on their average
\(a\). The signed half-difference has a symmetric law on an
integer or half-integer grid. If \(m-a\le2m^{2/3}\), its second
moment is at most \(4m^{4/3}\). Otherwise the probability ratio
at \(j+1\) to that at \(j\ge0\), when both occur, has logarithm
\[
 l((a-j)/m)-l((a+j+1)/m)\le -.7(2j+1)m^{-4/3}.
\]
This follows by integrating the derivative, using the midpoint
\((a+1/2)/m\) and \(e\le .1m^{-1/3}\) from (3).
Thus the absolute half-difference is dominated by that for
weights \(\exp(-.7j^2/m^{4/3})\) on the entire symmetric grid.
Its second moment is again at most \(4m^{4/3}\). Indeed in the
coordinate \(x=j/m^{2/3}\) the grid spacing is below .18.
The integrals of \(e^{-.7x^2}\) and \(x^2e^{-.7x^2}\) are
\(\sqrt{\pi/.7}>2\) and \(\sqrt{\pi/.7}/1.4<1.6\).
The corresponding rectangle sums times the spacing have errors
at most .18 times the total variations \(2\) and \(4/(.7\exp(1))\),
by integration on each cell.

It follows that \(\operatorname{Var}K_0\le8m^{4/3}\).
The centered cosine expectation vanishes at a root and is at
least \(1-\theta^2\operatorname{Var}K_0/2\), so
\(\theta\ge .5m^{-2/3}\). Positivity also gives
\(\theta\ge\pi/m\) by the open half-plane test.
The distance from 1 to the ray is
\(\sin(\min(\theta,\pi/2))\). Applying \(\sin x\ge x-x^3/6\)
at the two lower bounds proves the first two inequalities in
(5). Finally \(.53/\sqrt{42}+.005/.7<.09\).

## The moving factor

Let \(\rho\) maximize \(x/g(x)\) on \([0,1]\) and
\(\mathcal R=\rho/g(\rho)\). The logarithmic derivative
\(xg'(x)/g(x)\) increases unless \(p=0\), so one takes
\(\rho=1\) for \(p\le1\) and \(l'(\rho)=0\) otherwise. Then
\[
 |v|\le\mathcal R,\qquad
       \log\mathcal R\le1.3e^2,\qquad \mathcal R\le1+1.4e^2 .
\]
For the first bound the coefficients scaled by \(\mathcal R^k\)
are nondecreasing. Multiplying their polynomial by \(1-w\)
shows that for \(|w|>1\) the last term strictly dominates all
others. For the second bound integrate the negative part of the
first lower bound for \(l'\). Its support is within
\(1-x\le e/.46\) and the denominator there is at least .86,
giving \(e^2/(2\cdot.46\cdot.86)\). The last bound follows by
\(e<.04\).

For \(|v|<\mathcal R\), Rouché on the circle of radius \(\rho\)
gives one simple root \(z\) there in the interior, since
\(|g(w)|\le g(\rho)\). At equality and \(v\) off the positive ray, a boundary zero is
impossible. Indeed if \(p>0\)
both \(g_0,g_1\) are positive, so equality of moduli requires
\(w=\rho\) and then \(v=\mathcal R\). For \(p=0\) take \(z=v\)
(the coefficient ratio bound is strict for the exponential
sections at \(m\ge2\), by the same multiplication and equality
in the triangle inequality). This also gives the branch from
zero at every root.

Write \(r=|z|,\ d=1-r,\ y=|1-z|\). The key estimate is
\[
 \delta=1-|v|D_r(1)\ \ge\ (\eta+s+y)/512.                       \tag{6}
\]
The two useful identities are
\[
 1-D_r(1)=1-p+dC(r)\ge (1-p)r+g_0d,\qquad
 s^2\le\frac{\mathcal R}r\big(|1-p|y+b y^2\big).
\]
For the second use \(g(z)-z=(1-p)(1-z)+(1-z)^2C(z)\).
Also \(\delta\ge1-D_r(1)-1.5e^2\), since \(D_r(1)\le p\).
If \(p\le.9\) use \(\delta\ge1-p\). If \(r\le.75\) use
\(\delta\ge.22/4-.04-1.5(.04)^2\).
Both imply (6) since \(\eta+s+y<4.5\).

Otherwise put \(a=r-\Re z\in[0,2]\). A Bernoulli factor
contributes at least \(.46c a\) to \(\log(g(r)/|g(z)|)\),
using the squared modulus ratio \(1-2c(1-c)a/(1-cd)^2\)
of its value at \(z\) to that at \(r\).
A geometric factor contributes
\[
 \tfrac12\log(1+2c(1+c)a/(1+cd)^2)
 \ge\tfrac a4\log(1+4c)\ge .37 c a .
\]
Here \(d\le1/4,\ c\le1.04\), and the first lower bound uses
concavity in \(a\). Since \(2a=y^2-d^2\),
\[
 .185p(y^2-d^2)
  \le \log\mathcal R+\log(g(r)/r)
  \le1.3e^2+(\eta d+b d^2)/r.                                  \tag{7}
\]
If \(p\le1\) this gives \(y^2\le10(\eta+d)^2\) and
\(s^2\le18(\eta+d)^2\). Use
\(\delta\ge.75\eta+.22d\) to conclude.

If \(p>1\), we have \(.23\le b<1.082\), and (7) gives
\[
      y^2\le(1+7.5b)d^2+7.5e^2 .
\]
If \(bd\le.20s\), then
\(b y^2\le ((1/.23+7.5)(.20)^2+7.5\cdot1.082(.09)^2)s^2
<.541s^2\).
This would give
\(s^2\le1.35(.09\sqrt{.541/.23}+.541)s^2<s^2\).
Hence by (4) and (5)
\[
 \delta\ge bd/1.26-e-1.5e^2>.06s.
\]
The same bound gives \(d\le15\delta\), then \(y<60\delta\).
This proves (6).

## A bounded difference of the reciprocal

The coefficient norm of \(D_z\) at radius one is at most
\(D_r(1)\). Majorizing the factors of \(g(1+x)\) by geometric
series gives \(g(1+x)\preceq1/(1-px)\) coefficientwise. For
\(0\le x\le.001\) this gives
\[
  \|D_z\|_{1+x}\le D_r(1)+2x,\qquad
  \|D_z-D_1\|_{1+x}\le 2y.
\]
Indeed each derivative in either argument of a divided
difference costs at most \(g''(1+x)/2<2\), by expanding
the monomials. Thus for \(R=1+\lambda/10000\),
\(|v|\|D_z\|_R\le1-\delta/2\) by (6). The geometric
series proves \(\|K\|_R\le2/\delta\).

For \(p\le.9\) the same comparison gives \(\|K\|_R\le20\).
Otherwise \(C_0>.12\). By (4), for \(a=.52\) the series
\((1-aw)C(w)\) has nonpositive coefficients after the
constant. Its value at \(R\) is at least \((1-aR)C_0\).
Geometric inversion after extracting the constant therefore
gives
\[
 \|C^{-1}\|_R\le\frac{1+aR}{(1-aR)C_0}<28 .
\]
This is the second reciprocal in the argument. Use
\[
 (1-w)C(w)K(w)
 =1+\big(vD_z(w)-D_1(w)-(1-p)\big)K(w).
\]
The term in parentheses has norm at most
\(2s^2+2y+\eta+e\le4(s+y+\eta)\), by (5).
Consequently \(\|(1-w)K\|_R\le28(1+4096)\). Adding
\(h\|K\|_R\) proves (2). At the excluded point \(p=v=z=1\)
the exact identity becomes \((1-w)K=C^{-1}\). Thus the
difference also has a regular interpretation there even
though the unmodified inverse has a pole.

## The exact action on the mesh

Use the unnormalized functional
\(L(f)=\sum p_k u^{k-m} f(kh)\), the products
\(P_j(w)=\prod_{0\le i<j}(w-ih)\), and set
\[
 Y_j=L(P_j),\qquad Z_j=L((w-1)P_j),\qquad
 W=S_++\operatorname{diag}(jh),\qquad E=\operatorname{diag}(jh)
\]
through index \(m\), with the forward shift zero past the end.
The identities of the shifted recurrence before division by
\(L(w)\) are
\[
 Z=(W-I)Y,\quad Z_m=0,\quad S_+Z=uG(W)Z+hS_+Y.
\]
For the last identity shift the coefficient sum in
\(L(w f(w))=uL(G(w)f(w+h))-u f(1+h)\), taking
\(f(w)=(w-1-h)P_j(w-h)\).
Since \([W,E]=hS_+\), these equations give the cancellation
\[
   (W-uG(W))Z=(W-I)EY .                                       \tag{8}
\]
Add \(hZ=h(W-I)Y\) to both sides. Put
\(\chi_j=P_j(1)\), so \(W\chi=\chi\), and subtract
\((1+h)(Y_m/\chi_m)\chi\) from \((E+hI)Y\) to make its last component
zero. Both sides now use only the invariant space supported
through \(m-1\). On that space \(V=W+hI\) has norm one in
the norm \(\max_{j<m}|x_j|/\chi_{j+1}\). Indeed its conjugate
by these weights is
\[
 (T_h x)_j=(j+1)h x_j+(1-(j+1)h)x_{j+1},\qquad 0\le j<m.
\]
Set \(X_j=Z_j/\chi_{j+1}\), \(y_j=Y_j/\chi_j\), and
\(P_j^*=((j+1)h y_j-(1+h)y_m)/(1-jh)\) for \(j<m\).
Then \(y_0=0,\ y_{j+1}-y_j=X_j\).
Writing \(V-vg(V)\) on the translated left side
and using (2) gives
\[
 (T_h-zI)X=B_h(T_h)P^* .                                       \tag{9}
\]
Equation (9) holds also at a multiple root, where \(X_0=0\).
The inversion loses no information since \(1-vD_z(T_h)\)
and \(K(T_h)\) are inverses.

Another consequence, useful near the first indices, is
\[
 |((T_h-zI)X)_j|
 \le C_* h\big((j+1)/\lambda+1/\lambda^2\big)\|X\|_\infty       \tag{10}
\]
with an absolute constant. Indeed before applying \(K\)
the right side in the translated equation, in the conjugated
coordinates, is \(h((j+1)X_j+y_{j+1})\). Each \(T_h^i\)
uses indices at most \(j+i\), and
\(\sum i|K_i|\le\|K\|_R/(R-1)\) by the binomial inequality.
In particular for \(j\le m^{1/3}\) the cost in (10) is
\(O(m^{-1/3})\). The norm on the right is for the full
sequence.

## Changing the order

**Proposition.** Compare two meshes satisfying (1) with the
same rows and times. For this comparison suppose
\(\gamma\le 2\) or all times are one. Use subscripts 1 and 2 for the two sets
of variables, put \(l=\min(\lambda_1,\lambda_2)\), and denote
differences by \(\Delta\). The following bounds use absolute
constants:
\[
 \begin{split}
 |\Delta z|&\lesssim |\Delta v|/l+|\Delta h|,\\
 \|\Delta B_h\|&\lesssim|\Delta v|/l^2+|\Delta h|/l,\\
 |((B_{h_1}(T_{h_1})-B_{h_2}(T_{h_2}))x)_j|
 &\lesssim\left(\frac{|\Delta v|}{l^2}
       +|\Delta h|\left(\frac{j+1}{l}+\frac1{l^2}\right)\right)
             \|x\|_\infty .                                    \tag{11}
 \end{split}
\]
Here \(x\) is any common bounded sequence and \(T_h\) is
extended using the diagonal \(\min((j+1)h,1)\) and its
complement on the superdiagonal. At consecutive orders
\(n,n+1\), the explicit change of operator at \(j\le n^{1/3}\)
therefore costs \(O(n^{-4/3})\) in addition to the term
involving \(\Delta v\).

We give details because losing a square root in the mesh
term would change the comparison. For each
factor, between the two meshes,
\[
 |\partial_h c|=\frac{|\ell-t_iD|}{t_iD}c^2
\]
when \(t_i>0\). For all times one this is at most \(c^2\).
When \(\gamma\le2\), we have \(D/b_i\le2\) and for increasing
rows \(D/a_i\le2\). The latter follows from
\(b_i\ge D^2/2\) for \(D\ge3\), and integrality for smaller
gaps. The denominator of \(c\) is at least \(a_i\) for
increasing factors and \(b_i-Dh\) for decreasing ones.
Thus \(|\partial_h c|\le 3c\). Each \(c\) is monotone, so
summing uses at most the sum of the two endpoint means.
This proves \(\sum|\Delta c|\lesssim|\Delta h|\).
Without the extra hypothesis one can simply retain
\(\sum|\Delta c|\) as an additional mesh cost in (11).

The difference of two individual factors with parameters
\(c,c'\) is \((w-1)(c-c')\) for an increasing factor and
this times both factors for a decreasing one. Telescoping
the product gives
\[
  \Delta g(w)=(w-1)A(w),\qquad \|A\|+\|A'\|\lesssim|\Delta h|,
\]
because each product has norm one and derivative norm bounded
by the sum of the two means. In particular
\(\|\Delta g'\|\lesssim|\Delta h|\).
Subtract the two inverse equations, using \(g_1\) for the
divided difference in \(z\). Its multiplier
\(1-v_1D_{z_1}^{(1)}(z_2)\) has modulus at least \(\delta_1\)
by (6) and the coefficient bound. We may choose 1 so that
\(\delta_1\ge\delta_2\). Then
\[
 |\Delta z|\le
 \big(|\Delta v|+\mathcal R_1 |1-z_2|\|A\|\big)/\delta_1,
\]
giving the first bound of (11) since \(|1-z_2|\le512\delta_2\).
The symbol \(\Delta(vD_z)\) thus has norm
\(O(|\Delta v|/l+|\Delta h|)\), using the divided difference
derivative bound and the bound on \(\Delta g'\).
The exact difference of the two \(K\)'s is
\(K_1\Delta(vD_z)K_2\). Multiplying by \(w-1-h_1\) retains
\(B_{h_1}\) and leaves only one growing factor \(K_2\).
The extra change of the prefactor costs
\(|\Delta h|\|K_2\|\). This proves the second estimate.

For the last estimate telescope the difference of the powers
\(T_{h_i}^k\). In row \(j\) each difference of a diagonal
and its complement costs at most
\(2(j+k)|\Delta h|\) in row sum, with \(k\) possible positions.
The first two absolute coefficient moments of \(B_h\) are
\(O(1/\lambda)\) and \(O(1/\lambda^2)\) by (2), using
\(R^k\ge k(R-1)\) and \(R^k\ge\binom{k}{2}(R-1)^2\).
This gives the last bound.

The operator comparison acts on a common input. The actual
\(P^*\)'s in (9) depend on two different solutions, including
their terminal values. The [linked solution estimate](MULTIVARIATE_PRIVATE_ONE_LINKED_SOLUTIONS.md)
controls them at sufficiently large orders when the translated
means move linearly to a profile with \(\gamma\le1\).
The resulting [angular gap](MULTIVARIATE_PRIVATE_ONE_TRANSPORT.md)
is quantitative in the order and distance from criticality.
The unrestricted [fixed-terminal comparison](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
is still open.
