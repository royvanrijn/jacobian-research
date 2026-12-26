# Finite velocity comparisons for one private unit

Delete equal exponent rows and orient the unique private row as
\((1,0)\). All other rows \((a_i,b_i)\) are unequal pairs of
positive integers. Put \(D_i=|b_i-a_i|\) and give row \(i\)
exactly \(D_i\) masses \(x=D_i/\max(a_i,b_i)\). Write
\[
 S=\sum x=\sum_i D_i^2/\max(a_i,b_i),\qquad X=\max x,\qquad
 Q_m(z)=m!\sum_{k=0}^m\prod_i(ma_i+(b_i-a_i)k)!\,\frac{z^k}{k!}.
\]
An empty list has \(S=X=0\). Equal rows contribute a positive
constant at each order. The private factorial cancels the other
factorial in the binomial coefficient.

**Theorem.** In any finite dimension, if \(S\le17/40\), the
complex roots of \(Q_n,Q_{n+1}\) have disjoint arguments at
every positive starting order. All roots at orders \(m\ge14\)
are simple. For \(n\ge14\) every cross-order pair has smaller
angular distance in radians greater than
\[
                         \frac{1}{300n(n+1)}.                    \tag{1}
\]
In particular SFC(2) holds on these supports over any
characteristic-zero field by rational Bézout identities.

The rows \((3,2),(10,11)\) give \(S=14/33\) and \(X=1/3\).
They illustrate the increase from \(3/8\) in the
[mixed velocity theorem](MULTIVARIATE_PRIVATE_ONE_MIXED_VELOCITY.md),
called M below. We also obtain an [effective paired error](#the-linear-interpolation-of-the-means)
for the interpolation in the
[linked solution theorem](MULTIVARIATE_PRIVATE_ONE_LINKED_SOLUTIONS.md)
on this range. Its constants are coarse. For (1) we integrate
tighter bounds on a different path with the same final arguments.

[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
treats two special bivariate families. The section estimates in
[Kriecherbauer et al., Theorems 4.1 and 4.2](https://arxiv.org/pdf/0709.1213)
concern large orders of the exponential sections. Here we need
a comparison of neighboring orders with explicit constants,
followed by a deformation involving every shared row.

## The paths and the mass lists

Use F for the [factor law proof](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md).
For \(n<14\) use the [short orders](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md).
Henceforth \(N=n+1,\ m=n,N,\ h=1/m,\ \epsilon=1/(nN)\).
For a row \((a,b)\) write \(D=|b-a|,\ \sigma=\operatorname{sign}(b-a)\).
Use the exact normalization in F, with \(\ell=1,\ldots,D\)
for increasing and \(\ell=0,\ldots,D-1\) for decreasing rows,
\[
 \beta=\frac D{a+\sigma\ell h},\qquad
 G_h(w)=\prod\left(\frac{1+\sigma t_i\beta w}
                         {1+\sigma t_i\beta}\right)^\sigma,\qquad
 (j+1)p_{j+1}=mp_jG_h(jh),\quad p_m=1 .
\]
At \(t_i=1\) the roots of \(\sum p_j u^j\) have the arguments
of \(Q_m\) by successive ratios. Set \(t_i=t\) from zero to one,
except that a chosen anchor row stays at 1. Without an anchor
we start at the roots of \(E_m(mu)=\sum_{j=0}^m(mu)^j/j!\).

Put \(s=17/40\). For \(n<256\) use the following table. Choose
a row attaining \(X\) for the anchor whenever specified by its
larger entry and gap. The displayed lists complete the total to
\(s\), allowing zero padding. Anchors use the first \(D\) entries.

| Condition | Anchor | List \(\mathcal X\) |
| --- | --- | --- |
| \(X=1/3\) | \((3,1)\) | \(1/3,s-1/3\) |
| \(X=1/4\) | \((4,1)\) | \(1/4,s-1/4\) |
| \(n<80,\ X=1/5,\ D=1\) | \((5,1)\) | \(1/5,1/5,s-2/5\) |
| \(n<80,\ X>1/6,\ D=2\) | \((d,2),\ d=10,11\) | \(2/d,2/d,s-4/d\) |
| \(n<80,\ X\le1/6\) | none | \(1/6,1/6,s-1/3\) |
| \(80\le n<256,\ X\le1/5\) | none | \(1/5,1/5,s-2/5\) |

Indeed \(Dx\le s\). Above \(1/6\) this permits only \(D=1,2\),
and for \(D=2\) one needs \(4/d\le s,\ 2/d>1/6\).
The remaining masses after any anchor are weakly majorized by
the rest of the list, by their sum and individual cap.
For \(n\ge256\) move all factors. Keep a mass \(1/3\) separate
if present and use the first list, distinguishing its sign.
Otherwise use the second list by weak majorization.

For \(H\ge h,\ H\le1/14\) put \(B_x=x/(1-x)\). Use
\(B=\sum_{\mathcal X} x/(1-(1+H)x)\), except with a mass
\(1/3\) where \(B=\sum_{\mathcal X}B_x\). Then
\[
 \sum\frac{\beta}{1+\sigma t_i\beta w}\le B<.605\quad(0\le w\le1).
\]
For \(1/3\) the distinguished gap is one and every residual
decreasing row of gap at least two has each mass at most
\((s-1/3)/2\), so its denominator \(1-(1+H)x\) is at least
\(1-(s-1/3)\). Otherwise use convexity as in F. The derivative
test \(HB_x\le1/(3D)\) of F still holds since \(Dx\le s,\ x\le1/3\).

## A uniform disk at finite orders

**Lemma.** For arbitrary independent times \(0\le t_i\le1\) all
roots have modulus less than
\[
 U_m=\exp(-c_m/\sqrt m),\qquad
 c_m=.55\quad(14\le m\le255),\qquad c_m=.74\quad(256\le m\le512).
\]

Write \(G_h(1-z)=\prod(1-\sigma c_i z)^\sigma\) where
\(c_i=t_i\beta/(1+\sigma t_i\beta)\). These are at most \(1/3\)
for increasing and \(1/2\) for decreasing factors. Indeed the
only possible mass above \(1/4\) is a single gap-one row.
Put \(P=\sum c_i,\ Q=\sum\sigma c_i^2\). Thus \(0\le P\le.605\)
and \(-P/2\le Q\le P/3\). On \(0\le z\le1\),
\[
 Pz+Qz^2/2\le-\log G_h(1-z)
 \le Pz+Qz^2/2+\frac{Pz^3}{12(1-z/3)} .                         \tag{2}
\]
Use the alternating series for decreasing factors, geometric
summation after the quadratic for increasing factors, and
\(\sum c_i^3\le P/4\).

Reverse the polynomial, putting \(z=U_m/u\). After removing
\(u^m\) we get \(F(z)=\sum_{j=0}^m a_j z^j\), with \(a_0=1\) and
\[
 r_j=a_j/a_{j-1}=\frac{1-(j-1)h}{U_m G_h(1-jh)},\qquad r_{m+1}=0 .
\]
Use (2) to enclose these ratios on each rectangle of \(P,Q\)
and multiply lower and upper endpoints separately for \(a_j\).
For \(b=1-.45/\sqrt m\) the nonconstant coefficients of
\((1-bz)F\) are \(a_{j-1}(r_j-b)\). Take their interval midpoints
and constant 1 to form \(D(z)=\sum d_j z^j\), and let \(E\)
sum the radii. The checker uses a discrete Fourier transform
on \(L\) equally spaced points, taking the first power of two
strictly above \(\max(m+1,32(\lfloor\sqrt m\rfloor+1))\).
For \(\omega=\pi/L\) set
\[
 A=\omega\sum j|d_j|,\qquad B_2=\tfrac12\omega^2\sum j^2|d_j|.
\]
It verifies \(|D|^2>(E+B_2)^2+A^2\) at all grid points, using
conjugation. Adjacent values are at distance at most \(2A\).
The squared norm of their convex combination is the corresponding
average of squared norms minus at most \(A^2\). Hence their
chord stays outside radius \(E+B_2\). Linear interpolation in
angle differs from the curve by at most \(B_2\), by the second
derivative bound. This proves exclusion on the circle, and a
straight homotopy from the polygon to the actual curve avoids zero.

At \(P=Q=0\) the checker also sums the principal arguments of
successive vertex ratios including the closing edge. The absolute
value of this signed sum is less than \(\pi\), so the polygon has winding zero. The same holds
throughout by varying all times from zero to their chosen values.
Since \(1-bz\) has no zero on the closed disk, the argument
principle proves the lemma.

For coverage start with \([0,.605]\times[-1,1]\), intersecting
the second interval with \([-P_{\max}/2,P_{\max}/3]\) at each
step. Discard empty intersections. If the grid test is inconclusive,
bisect the first interval when three times its width exceeds
the second width, and otherwise bisect the second. The checker
requires success by depth 16.

## Starting gaps

At initial roots \(u,v\) of orders \(n,N\) put
\(l=|\log(|u|/|v|)|\) and let \(\delta\) be the smaller angular
distance. We use
\[
                 \delta>k\sqrt{l^2+\delta^2}+b\epsilon.          \tag{3}
\]

| Initial data | \(k\) | \(b\) |
| --- | --- | --- |
| Anchors in the table | .32 | 4.2 |
| Exponential sections, \(14\le n<256\) | .5 | 3.1 |
| Sections, \(n\ge256\), increasing \(1/3\) | .37 | 5 |
| Sections, \(n\ge256\), otherwise | .465 | 2.7 |

For the first two lines use [M(4)](MULTIVARIATE_PRIVATE_ONE_MIXED_VELOCITY.md#starting-gaps-for-the-finite-order-argument)
and the [shifted moment lemma](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#initial-separation-in-logarithmic-coordinates).
The additional \((10,2)\) anchor is checked here in both
orientations through \(n=79\) by isolating all roots and testing
each pair with the unit-circle chord in place of \(\delta\).
The left side minus the right side increases in that variable.

### Two scales for the radial comparison

Suppose (3) fails in either unbounded case. Write
\(s_0=\sqrt{l^2+\delta^2},\ D_*=N-nu/v,\ r=|v|,\ \theta=|\arg v|\).
Use [the radial estimates of F](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#a-stronger-radial-estimate-at-unbounded-orders).
At a section root \(z\) of order \(m=n,N\), with \(d=1-|z|\),
\[
 \sqrt m\,d>1.55,\quad\sqrt m|\arg z|>2.16,\quad
 |1-z|<2.06d,\quad |\Im z|\le1.81d,\quad |z|e^{1-\Re z}>1,
 \qquad |\log|J_N(z)/J_n(z)||<2.7\sqrt m\,d/n
\]
where \(J_j(z)=1-e^{-jz}E_j(jz)\).

First take \(w=.54,\ L=300\). Then \(k\sqrt{1+w^2}+b/L<w\).
For \(l<L/n^2\) substitution gives \(s_0<L\sqrt{1+w^2}/n^2\).
Otherwise \(\delta<wl\), and we use the path from the outer to
the inner root \(z=z_0 e^{(-1+i\mu)t}\) with \(|\mu|\le w\),
\(0\le t\le l\). Along it \(d>1.54/\sqrt n\) and
\(B_1=|\Im z|\le1.81d\) since path length is at most 1.81 times
the radius lost. For the inner order \(j\) use the
[sign and disk bounds](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#the-short-integral)
on \(A_j(z)=(1-z)\int_0^j(1-t/j)^j e^{zt}\,dt\). For \(a=1-\Re z\)
they give
\[
 -j^{-1}\partial_t\log |J_j(z)|=\Re((1-i\mu)(1-z)/A_j(z))
 \ge\begin{cases}
 (a-w B_1)/1.29 & B_1\ge wa,\\
 a(1-w^2-.29(1+w^2))/(1-.29^2) & B_1<wa .
 \end{cases}
\]
Indeed in the first case the imaginary part of \(1/A_j\)
contributes nonnegatively, and in the second use \(|A_j-1|\le.29\).
Retain \(a\ge d+B_1^2/2\) and minimize
\(1-ws+.77s^2/\sqrt n\) at \(s=1.81\) on \([0,1.81]\).
The other case gives more than \(.36d\).
Integrating with \(d\ge1-|z_0|\) gives
\[
 ns_0\le\sqrt{1+w^2}\max\left(\frac L n,
 \frac{1.29\cdot2.7\sqrt{N/n}}{(1-1.81w)\sqrt n+.77(1.81)^2}
 \right)<1.39.
\]
Thus \(s_0<.006,\ |D_*-1|\le ns_0 e^{s_0}<1.41\).
The exponential series gives \(ns_0\le e^{s_0}|D_*-1|\)
since the terms past linear cost at most \(.51s_0^2\).
With \(p=k+.01,\ q=b+.05\) we obtain
\[
 |\Im D_*|\le ne^{s_0}\delta\le p|D_*-1|+q/n<.70 .               \tag{4}
\]

If \(\theta\ge.5\), then \(d\ge\sin(.5)/2.06-.006>.226\)
on the path, by the bound on \(|1-v|\) and the radial change.
Repeat with \(w=.56,\ L=110\). The minimum of
\(1-ws+.226s^2/2\) on the same interval exceeds \(1.29\cdot.27\)
and the second case of the radial estimate also gives more than
\(.27d\). Hence
\[
 ns_0\le\sqrt{1+w^2}\max(110/n,2.7\sqrt{N/n}/(.27\sqrt n))<.73.
\]
This gives \(|D_*-1|<.75,\ |\Im D_*|<.38\). Use the
[exact short integral](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#the-short-integral-between-the-roots)
\[
                     1=\int_0^{D_*}(1-t/N)^n e^{vt}\,dt .
\]
If \(\Re v\le0\), integrating horizontally then vertically gives
at most \((1-e^{-.996X_*})/.996+.38e^{.39-.996X_*}<1\),
where \(X_*=\Re D_*\in(0,1.75)\). Here
\(.38+n(.38)^2/(2(N-1.75)^2)<.39\). Thus \(\Re v>0\).

### Recovering the argument from the short integral

For \(\theta<.5\) we first sharpen (4) using the straight
integration segment. Here \(r>.60\) by \((1-r)^2\le r\theta^2\),
and \(|1-v|<.56\) by maximizing \((1-r)^2+r(.5)^2\) at an
endpoint of \([.60,1]\). Use
\[
 |n\log(1-t/N)+t|\le\frac1N\left(\frac{|t(2-t)|}2+
 \frac{|t|^2}{2N}+\frac{|t|^3}{3(N-|t|)}\right).
\]
Since \(|1-t|\le1.41,\ |t|\le2.41\), the bracket is below 1.54.
Replacing the integrand by \(e^{-(1-v)t}\) costs at most
\(2.41\cdot1.54 e^{.41\cdot.56+.70\cdot.48+1.54/N}/N<7/n\).
With \(D_0=-\log(v)/(1-v)\) this gives \(|D_*-D_0|<8/(nr)\).
Indeed a cost \(C'/n\) gives
\(|e^{-(1-v)D_*}/v-1|\le C'|1-v|/(nr)\), and taking the log
costs a multiplier at most \(1/(1-2C'/(nr))\).
There is no wrap since \(|\Im((1-v)D_*)|\le.56\cdot2.41\)
and \(\theta<.5\). The representation
\(D_0=\int_0^1(1-s(1-v))^{-1}ds\) gives
\[
 |D_*-1|\le\frac{|1-v|}{2(1-|1-v|)}+\frac8{nr}<.70 .
\]

Thus in all cases \(\Re v>0,\ r>1/e>.36,\ |D_*-1|<.75\)
and \(|\Im D_*|<.38\) by (4). On the segment
\(|t(2-t)|\le1+.38^2\) by squaring for \(0\le\Re t\le2\).
The bracket is below .59 and replacement costs less than
\(1.75\cdot.59e^{.38+.59/N}/N<1.53/n\).
Taking the log gives \(|D_*-D_0|\le1.62/(nr)\).
Here \(|\Im((1-v)D_*)|\le1.75+.38\) and \(\theta<\pi/2\).
For \(\theta<.25\) one has \(r>.75,\ |1-v|<.36\), so the
integral for \(D_0\) gives \(|D_*-1|<.30,\ |\Im D_*|<.17\).
Repeating with \(1.30,.17\) in place of \(1.75,.38\) gives
a bracket below .53, cost below \(.83/n\), and error
\(.86/(nr)\).

Use the [ratio bounds in M](MULTIVARIATE_PRIVATE_ONE_MIXED_VELOCITY.md#starting-gaps-for-the-finite-order-argument)
for \(|\Im D_0|\ge k_0 |D_0-1|\). We also have
\[
                  |\Im D_0|\ge\theta/2 .
\]
Indeed after multiplying by \(|1-v|^2\) this reduces to
\(\theta(1-r^2)/2\ge(-\log r)r\sin\theta\), since
\(\sinh(-\log r)\ge-\log r\).
If \(|D_*-D_0|\le C/(nr)\), (4) now requires
\[
                 (1-p/k_0)n\theta/2\le (1+p)C/r+q .
\]
Every row contradicts this already at \(n=256\), using
\(\theta>2.15/\sqrt n\) in the last row.

| \(\theta\) | lower \(r\) | \(k_0\) | \(C\) |
| --- | --- | --- | --- |
| \([1.2,\pi/2)\) | .36 | .60 | 1.62 |
| \([.8,1.2)\) | .36 | .58 | 1.62 |
| \([.5,.8)\) | .45 | .64 | 1.62 |
| \([.25,.5)\) | .60 | .67 | 1.62 |
| \((0,.25)\) | .75 | .68 | .86 |

This proves (3). The scalar tests are in the checker.

## Comparing the finite velocities

Here are the parameters for applying [F(2) through F(9)](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#keeping-the-first-tail-probability)
and [M(5) through M(10)](MULTIVARIATE_PRIVATE_ONE_MIXED_VELOCITY.md#finite-mesh-bounds).
The comparisons control the solution of a recurrence before
dividing by the derivative, so they also prove simplicity.

* For \(14\le n<256\) take the block \(a=n,\ b=n+1\).
  For the decreasing mass \(1/3\) and \(256\le n<512\) use
  \(a=256,264,\ldots,504,\ b=a+8,\ a\le n<b\).
  In these finite blocks use \(H=1/a,\ U=\exp(-c_a/\sqrt b)\).
  The disk lemma applies throughout, including \(m=256\) in
  the last short block.
* Use a uniform comparison starting at \(a=512\) for the
  decreasing mass \(1/3\) and \(a=256\) in the two other
  unbounded cases. Take \(H=1/a,\ U=e^{BH}\) by F.

In a time box ending at \(\tau\) use \(\tau_*=1\) if anchored,
\(\tau_*=\tau\) otherwise. Bound the factor counts by geometric
laws of parameters
\[
 v_\tau(x)=\frac{\tau x}{1-(1-\tau+H)x}
\]
on the moving list, \(v_1(x)\) for anchors. For single anchors
of mass \(1/3,1/4\) use the sharper geometric parameter \(x\)
since \(D=1\). For the moving \(1/3\) use a geometric parameter
\(\tau/3\) if decreasing and a Bernoulli parameter
\(\tau/(2+\tau)\) if increasing. These follow from the exact
factors. The stochastic transfers of F apply on the residual
lists since any pair of geometric parameters has sum at most
\(s/(1-(1+H)/3)<1\). With \(a_0=1-\prod(1-v_i)\) use
\(p=1-(1-a_0)\sum v_i/a_0\) or \(p=a_0/2\) in the Bernoulli
case, checking \(p>v_2\) then. Use F(2) with \(\lambda=a_0/p\).
In F(5) take \(F=\tau_*\sum B_x^2,\ B'=\max B_x\), omitting
only a moving decreasing \(1/3\) from both since \(\ell=0\).

For clarity the [shifted functional recurrence F(3)](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#the-recurrence-with-several-modulus-ranges)
uses
\[
 L(f)=\sum p_k u^{k-m}f(kh),\quad P_j(w)=\prod_{i=0}^{j-1}(w-ih),
 \quad Y_j=L(P_j)/L(w),\quad Z_j=L((w-1)P_j)/L(w).
\]
With \(W_h\) the forward shift plus diagonal \(\min(jh,1)\)
and \(D_{ji}(h)=\prod_{k=i+1}^j(1-\min(kh,1))\), it gives
\[
 Z_0=1,\quad Z_j=0\ (j\ge m),\quad Y_{j+1}=\sum_{i=0}^j D_{ji}Z_i,
 \qquad Z_{j+1}=u(G_h(W_h)Z)_j+hY_{j+1}.
\]
Order the pair with smaller modulus first, using maxima of
the single-root bounds over its modulus interval and all larger
intervals. F(4) through F(7) give
\[
 |Z_j|\le y_j,\quad \Delta Z_j=(u-v)U_j+\epsilon H_j,\quad
              |U_j|\le z^u_j,\qquad |H_j|\le z^h_j .            \tag{5}
\]
We use the specific split of F(7). The indices and boundary
estimates for this application follow.

### Modulus intervals and continuation

Use \(q=\tau_* B\). The pairs below give the upper modulus and
cutoff percentage. In finite blocks stop at the first upper
modulus at least \(U\), replacing it by \(U\).
For the first interval take \(K=b,\ T=0\). Otherwise for
percentage \(p_0\) take
\[
 K=\lfloor(ap_0+55)/100\rfloor+{\bf1}_{a<27,\ p_0<42}.
\]

~~~text
(.30,100) (.46,68) (.59,56) (.69,46) (.76,38) (.82,32)
(.87,26) (.91,21) (.94,17) (.96,13) (.976,10) (U,8)
~~~

In the finite formula for \(T\) in F use \(m=b\) in the products
and summation limit and \(1/a\) in the prefactor. This dominates
both orders since \((m-K-i+1)/(m-qi)\) increases with \(m\).
Use \(b(b-1)\) for the boundary multiplier \(nN\) in F(5).
Use \(\gamma_j=1\) in F(4), diagonal \(\min(jH,(K-1)H)\),
and constant continuation. Even if \(K>m\) the recurrence
continues by zero and the diagonal dominates the capped one.
The bound one on the change of \(hD_{ji}\) per unit mesh still
holds, by the none-minus-one probability identity up to the
cutoff and continuity there.

For the uniform cases use \(K=n+1,\ T=0\) first, then
\(K=\lceil cn\rceil\) with \(c=p_0/100\).

~~~text
(.275,100) (.4,70) (.55,56) (.68,44) (.77,32) (.85,22) (.91,15)
a=256    (.95,12) (U,10)
a=512    (.95,10) (.98,8) (U,6)
~~~

Take \(J=24,\ r=1.30,\ R=1.36\). Use F's uniform boundary
\(T_*\) with \(n_0=a\) and these \(J,r\), and the elimination
of M with its tail inequality checked after the change of slack.
The ratio tests \(r(1+1/J)<R,\ R(1+1/J)<1.49\) both hold.

### Velocity and integration

For \(V=\dot u/u\) write
\[
 |\Delta V|\le v_u|u-v|+v_h\epsilon.
\]
Use the [cancellation in F(8) and F(9)](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#velocity-cancellations)
on the moving list only, with the distinguished signs for a
moving mass \(1/3\). In finite blocks this gives both costs.
Apply the formula first through the actual \(n\), then increase
the order in the nonnegative majorants to \(b-1\), using \(b\)
in the products \(T_j\) and the upper mesh \(H\) in \(B_j\).
This only increases the sums. The cap in \(B_j\) is valid since
\((\ell+t i)h/D\le1\) for decreasing factors through the actual
\(i\le n\). No coefficients past the actual order are needed.

In uniform cases take \(v_h\) from the same formulas with the
geometric tail after 96, using \(r(98/97)^2\) in the quadratic
tail. For \(v_u\) use [M(6) through M(10)](MULTIVARIATE_PRIVATE_ONE_MIXED_VELOCITY.md#error-in-the-limiting-divided-difference)
with the parameters just specified. In particular with the
zero-mesh \(G\), \(\phi(w)=wG(\phi(w))\) on the branch at zero,
\(f(z)=\sum\beta(0)z/(1+\sigma t\beta(0)z)\) and
\(F_t(w)=\int_0^1 f(1-s+s\phi(w))ds\), that argument gives
\[
 |\Delta(V+F_t(u/U))|\le E|u-v|+v_h\epsilon,\qquad
 Uv_u=\frac{\dot\mu}{2(1-\mu)}+UE .
\]
Here \(E\) is M(9), \(\mu=G'(1)\), and \(\beta(0)\) denotes
mesh zero. All undistinguished terms admit mass transfer
by nonnegative power series as in M. We have
\(\mu\le\bar\mu=t\sum_{\mathcal X}B_x<2/3\), replacing the
term for an increasing \(1/3\) by \(t/(2+t)\). This verifies
the inverse derivative bound 3 used in M(8).

Put \(L(t)=\int_0^t Uv_u,\ M_*=\int_0^1e^{L(t)}v_h(t)dt\).
Take 12 equal time boxes for \(n<80\), eight for the remaining
\(n<256\), 16 in the eight-order blocks and 64 in uniform cases.
Use right endpoint upper sums through the current box, integrating
the first term of \(Uv_u\) in the uniform cases as
\(-\log(1-\mu(t))/2\) before replacing \(\mu\) by \(\bar\mu\).
The checker gives \(L(1)<1,\ \sin L(1)<k,\ M_*+.01<b\) with
the constants of (3).

By simplicity, continue any pair of roots and lift their
logarithms with final imaginary difference of absolute value
\(\delta_f\le\pi\). For their difference \(\Delta\) we have
\(|u-v|\le U|\Delta|\) on the straight logarithmic segment.
As in the [logarithmic integration proof](MULTIVARIATE_PRIVATE_ONE_SHIFTED_MOMENTS.md#integrating-logarithmic-differences),
write \(\dot\Delta=A\Delta+q\) with \(|A|\le Uv_u\) and
\(|q|\le v_h\epsilon\) by projection onto a disk.
The integrating factor puts \(\Delta(0)\) within
\(M_*\epsilon+e^{L(1)}\delta_f\) of a line rotated by at most
\(L(1)\) from the real axis. Orthogonal projection and then
reduction to the smaller initial angle give
\[
 \delta\le\sin L(1)\sqrt{l^2+\delta^2}+M_*\epsilon+e^{L(1)}\delta_f .
\]
Indeed the difference of the first two angular terms increases
with the absolute angle. By (3), \(\delta_f>.01\epsilon/e\).
This proves (1).

## The linear interpolation of the means

Here we give explicit finite-order constants for the velocity
part of the [linked solution estimate](MULTIVARIATE_PRIVATE_ONE_LINKED_SOLUTIONS.md#laws-and-conclusions).
Use its factorial specialization on the same supports, \(S\le17/40\).
For each factor put \(C=D/b,\ \alpha=\sigma(\ell-D)/D\) with
\(b\) the second row entry. Thus \(C=x\) for increasing factors,
\(C=B_x\) for decreasing ones and \(\sum C\le.601\) by majorization
by \((1/3,s-1/3)\). Write
\[
 g_h(w)=\prod\left(1+\frac{\sigma t C(w-1)}{1+\alpha h C}\right)^\sigma,
 \quad A_m=1,\quad A_{k-1}/A_k=kh/g_h(kh),\quad g=g_0 .
\]
For a root \(v\) of \(\sum A_k v^k\) let \(u=v e^{-10h^2}\),
\(z=u g(z)\) on the branch at zero, \(f=\partial_t\log g\) and
\[
 E_m=\dot v/v+\int_0^1 f(1-s+sz)\,ds .
\]

**Proposition.** Throughout \(0\le t\le1\) these roots are simple
for \(m\ge14\). For any pair at \(n,n+1\) with common time
and list, write \(\Delta\) for subtraction, \(H=1/n\). Then
\[
 |E_m|\le10^6 h,\qquad
 |\Delta E_m|\le4\cdot10^8 H(|\Delta u|+H),\qquad
 |\Delta(\dot v/v)|\le448|\Delta v|+53000\epsilon .               \tag{6}
\]
The constants here favor a short verification. The estimates
preserve the order of the paired error for arbitrarily close
roots, without an unevaluated starting order.

### The same finite comparisons

We have \(|v|\le1\) since the probability generating function
\(g_h\) has mean below one and hence \(g_h(w)\ge w\) on
\([0,1]\). Thus \(A_k\) is nondecreasing and multiplication
by \(1-v\) excludes \(|v|>1\) by the triangle inequality.
The inverse \(z\) lies in the disk by the argument of M.
Set \(s_h=g_h(1+h)\). In the normalization of (5) take
\[
 u_{\rm old}=s_h v,\qquad G_h(w)=g_h(w+h)/s_h .
\]
The normalized functional has the same \(Z_j,Y_j\) by the
coefficient ratios. Here \(1\le s_h\le2,\ |\partial_h s_h|\le10\)
by differentiating the product with \(C\le1/2,\ \sum C\le.601\).
Each slope replacing \(t_i\beta\) is
\[
 \rho=\frac{t C}{1+\alpha h C-\sigma t C(1-h)}.
\]
It increases from zero to \(\beta\). Thus the radius and single
root comparisons at \(\tau=1\) apply at every time, including
the anchor cases since the geometric upper parameters are still
valid. This proves simplicity.

For the mesh changes, \(|\partial_h\log\rho|\le B_x\) when
\(t>0\), since \(|\alpha+\sigma t|\le1\) and the denominator
is at least \(1+\sigma(\ell-D)h C/D-\sigma C(1-h)\)
for increasing factors, and at least 1 for decreasing factors.
In the latter case \(C=B_x\). More precisely the logarithmic
derivative is bounded by the quotient \(C\) over the denominator
in \(\rho\). For a decreasing factor this quotient at general
\(t\) can be larger than at 1. Its cost in the log of the
constant is bounded by
\[
 \frac{t C^2}{(1+\alpha hC+tC(1-h))(1+\alpha hC-tCh)}
 \le C^2,
\]
since \((1+tC(1-h))(1-tCh)\ge1\).
For increasing factors the cost is at most \(B_x^2\) by the
slope bound. This verifies F(5) with the full
\(F=\sum B_x^2,\ B'=\max B_x\), including a decreasing \(1/3\).
There is no change in the power comparison or the boundary test.

Write \(\|b\|_r=\sup_{j\ge0}|b_j|r^{-j}\).
At the last time box the checker repeats the changes calculation
with these full marks and verifies
\[
 \|y\|_{1.4}<16,\qquad \|z^u\|_{1.4}<16,\qquad \|z^h\|_{1.4}<700.
\]
The continuations have ratios at most 1.36. Thus by (5)
\[
 \|Z\|_{1.4}\le16,\qquad
 \|\Delta Z\|_{1.4}\le32|\Delta v|+860\epsilon .                 \tag{7}
\]

### An operator bound with a change of weight

Let \(T\) be forward shift, \(a=1.4,\ b=1.5\), and define
\[
 R_h=g_h(W_h+hI)-e^{-10h^2}g(T),\qquad R_0=0 .
\]
We claim for \(0\le h,h'\le1/14\)
\[
           \|R_h-R_{h'}\|_{a\to b}\le250|h-h'| .                 \tag{8}
\]
On either space \(V_h=W_h+(h-1)I\) has norm at most 2.5 and
its Lipschitz constant from \(a\) to \(b\) is at most 7 since
\(j(14/15)^j\le6\). A factor before taking its signed power
is \(I+\sigma t C V_h/(1+\alpha h C)\).
Its change costs at most \(9C\) per unit mesh since
\(1+\alpha hC\ge41/42\) for increasing factors and at least 1
otherwise. The increasing factor has norm at most \(e^{3.1C}\).
For decreasing factors use the nonnegative series in \(W_h+hI\)
for the inverse. Its norm is at most
\[
                 1/(1-C(1.5+1/14))\le e^{3.1C}<5
\]
by convexity of the negative logarithm on \(0\le C\le1/2\).
Consequently partial products, even at mixed meshes, cost
at most \(e^{3.1\cdot.601}<8\). In the telescoping difference
of products the inverse difference formula needs at most one
extra factor of 5. Thus the product change costs at most
\(8\cdot5\cdot9\cdot.601\). Also
\(\|g(T)\|_{b\to b}\le g(1.5)\le(.75)^{-2\cdot.601}<1.425\),
by positivity and the same convexity bound on each factor.
The scalar exponential costs less than 2 per unit mesh before
multiplication by \(g(T)\). This proves (8).

Put \(e_j=Z_j-z^j\). The exact recurrence gives \(e_0=0\) and
\[
 e_{j+1}=u(g(T)e)_j+v(R_h Z)_j+hY_{j+1}.
\]
The last source has \(b\)-norm at most \(56h\) since
\(\sum_{i\le j}a^i\le3.5a^j\). Its difference has norm at most
\(3.5H\|\Delta Z\|_a+56\epsilon\) by the bound on \(hD_{ji}\).
For a sequence starting at zero the norm of its shift is \(b\)
times its norm. Hence division by \(1.5-1.425=.075\) gives
\[
 \|e\|_b\le55000 h,\qquad
 \|\Delta e\|_b\le7\cdot10^6 H(|\Delta v|+H).                    \tag{9}
\]
Indeed the first numerator is at most \((250\cdot16+56)h\).
For the second use \(|\Delta u|\le|\Delta v|+2\epsilon\),
\(\|\Delta Z\|_a\le1000(|\Delta v|+H)\). After taking out
\(H(|\Delta v|+H)\) the numerator is at most
\(3\cdot1.425\cdot55000+250(16+16+1000)+3500+56\).

### The velocity as a functional of the shifted moments

Put \(f_h=\partial_t\log g_h\). The Newton coefficients
\(d_j(h)\) of \(f_h(w+h)\) in \(P_j(w)\) are sums of the
following terms, one per factor. With \(A=1+\alpha h C\)
and \(B_i=A+\sigma t C(\min(ih,1)-1)\), they are
\[
             \frac{C(h-1)}{B_1}\quad(j=0),\qquad
             \frac{CA(-\sigma t C)^{j-1}}{\prod_{i=1}^{j+1}B_i}
                    \quad(j\ge1).
\]
This follows by successive divided differences of the linear
fraction. Capping \(ih\) only extends unused coefficients
when \(j\ge m\). At mesh zero these are Taylor coefficients.
The denominators are at least \(1-1/42-1/3>.64\) for increasing
factors and at least 1 otherwise. Thus \(tC/B_i\le.52\)
for increasing factors (use \(1-1/42-1/3\) in the quotient)
and at most .5 otherwise. Summing with \(\sum C\le.601\) gives
\[
 |d_j(h)|\le3(.52)^j,\qquad
 |d_j(h)-d_j(h')|\le10(j+1)^2(.52)^j |h-h'|.
\]
For the latter bound differentiate on each smooth interval,
charging \(C(1+i)/B_i\) for the \(i\)-th denominator and
\(C/A\) for the numerator at \(j\ge1\). The constant term
satisfies the bound directly.

Define the linear functional
\[
 {\cal P}_h Z=\sum_{j\ge0}\frac{d_j(h)}{j+1}
                    \sum_{i=0}^j D_{ji}(h)Z_i .
\]
Then \(\dot v/v=-{\cal P}_h Z\). Indeed differentiation of the
ratios gives the negative normalized functional on the discrete
primitive \(h\sum_{i=1}^k f_h(ih)\) at \(kh\), since constant
tests vanish. Summation sends \(P_j\) to \(P_{j+1}/(j+1)\)
by forward differences. At mesh zero the same formula sends
\(z^\bullet\) to the integral in (6) by termwise integration.
On the \(b\)-space, \(\|{\cal P}_h\|<14\) and the mesh Lipschitz
constant is below 2500. Sum \(3(.78)^j\) and
\(13(j+1)^2(.78)^j\), using \(|\partial_h D_{ji}|\le j(j+1)/2\)
on smooth intervals. Now
\[
             -E_m={\cal P}_0 e+({\cal P}_h-{\cal P}_0)Z .
\]
Use (7) and (9) and then
\(|\Delta v|\le2|\Delta u|+2\epsilon\) to get (6).
The direct velocity difference uses (7) alone with the two
functional bounds.

## Replay and scope

Run with CPython 3.12.3 and python-flint 0.9.0 from the root.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_finite_velocity.py --workers 10
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_finite_velocity.py --workers 10 --extra-bits 128
~~~

The [checker](verify_multivariate_private_one_finite_velocity.py)
uses Arb and Acb with 100 bits for the disk tests, \(3m+128\)
for the anchors and 640 for the scalar and motion tests, before
the optional increase. Both internal replays checked the two
unbounded section gaps, 339,460 anchor pairs, 5,135 successful
disk rectangles across orders 14 through 512 and 9,680 time
boxes, including the three uniform comparisons. The endpoint
tests for (7) run in every motion case. See [M's replay](MULTIVARIATE_PRIVATE_ONE_MIXED_VELOCITY.md#integration-and-replay)
for inherited checks.

The [residual implication](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
still includes one-private-unit and fully shared profiles.
In particular the fixed weights in (8) use \(g(1.5)<1.5\).
At mean one, convexity gives \(g(b)\ge b\) for any \(b>1\)
inside the radius of convergence. A finite comparison there
needs a replacement for the division in (9).
