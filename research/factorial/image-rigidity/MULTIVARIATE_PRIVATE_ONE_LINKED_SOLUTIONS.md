# Linked solutions of the one-private-unit recurrence

We give a two-order estimate for the actual solutions of the
[moving reciprocal equation](MULTIVARIATE_PRIVATE_ONE_MOVING_RECIPROCAL.md).
The small quantity in the angular application is the difference
of **errors** in the limiting velocity. Bounding the two errors
separately would lose a factor of the order.

## Laws and conclusions

Use any finite list of signs \(\sigma_i=\pm1\), masses \(C_i>0\)
and offsets \(-1\le\alpha_i\le1\), with
\[
 \Gamma=\sum C_i\le1,\qquad
 C_i\le1/2\ \ (\sigma_i=+1),\qquad \alpha_i\ge0\ \ (\sigma_i=-1).
\]
The empty list is allowed. At \(0\le t\le1,\ h=1/m\), put
\[
 c_i=\frac{t C_i}{1+\alpha_i h C_i},\quad
 g_h(w)=\prod_i(1+\sigma_i c_i(w-1))^{\sigma_i},\qquad
 \frac{A_{k-1}}{A_k}=\frac{kh}{g_h(kh)},\quad A_m=1.
\]
Let \(v\) be any root of \(\sum A_k v^k\). The path starts
with exponential sections. For the private row \((1,0)\) and
unequal shared rows \((a,b)\), let \(D=|b-a|,\ \sigma=\operatorname{sign}(b-a)\).
Use \(D\) copies with \(C=D/b,\ \alpha=\sigma(\ell-D)/D\), with
\(\ell=1,\ldots,D\) if increasing and \(0,\ldots,D-1\) if
decreasing. These satisfy the hypotheses for \(\sum D^2/b\le1\)
by integrality. At time one the coefficient ratios agree up to
a common positive scale with those of the factorial polynomial.
The interpolation scales the translated means linearly.

Write \(g=g_0\) for the zero-mesh law, \(\eta=1-t\Gamma\),
\(u=v\exp(-10h^2)\), and let \(z=u g(z)\) on the branch at zero.
Use
\[
 \lambda=\eta+\sqrt{|1-u|},\quad
 L(f)=\sum A_k v^{k-m} f(kh),\quad X_0=L(w),\quad \kappa=1/X_0,
 \qquad {\cal L}(f)=\kappa L(f).
\]
Here \(w\) denotes the identity test function. Write
\(D_1 f(w)=(f(w)-f(1))/(w-1)\) with removable values filled in.
Set \(f=\partial_t\log g\), and define
\[
 V(u,t)=-\int_0^1 f(1-s+sz)\,ds,\qquad
 E_m=\dot v/v-V(u,t).
\]

**Theorem.** Uniformly for sufficiently large \(m\), all roots
are simple, \(|u|<1,\ \lambda\gtrsim h^{1/3}\), and
\[
 |X_0|\asymp 1/\lambda,\qquad
 |\kappa-\kappa_*|+|E_m|\lesssim h/\lambda^2,\qquad
 \kappa_*=-\frac{1-u D_1g(z)}u .                                  \tag{1}
\]
For \(m=n,n+1\) with the same list and time, take any two roots,
write \(\Delta\) for subtraction, \(H=1/n,\ l=\min\lambda\), and put
\(D_*=H+|\Delta u|/l^2\). Then
\[
 |\Delta(\kappa-\kappa_*)|+|\Delta E_m|
       \lesssim (H/l^2)D_*,\qquad
 |\Delta\kappa|+|\Delta(\dot v/v)|
       \lesssim |\Delta u|/l+H^2/l^2.                             \tag{2}
\]
For any fixed test \(F\) holomorphic on \(|w|\le1.01\), bounded
there by one, the same single and paired error bounds hold for
\({\cal L}(F)-D_1F(z)\). In particular they hold with a constant
depending on \(j\) for the normalized shifted moments compared
with \(z^j\), as specified below. All implicit constants are
absolute unless indicated. The order threshold is unevaluated.

The [angular application](MULTIVARIATE_PRIVATE_ONE_TRANSPORT.md)
uses the extra factor \(D_*\) in (2). The bound on \(\kappa\)
controls the normalized terminal value since the top summand of
\(L\) is one.

## Uniform preliminaries

Write \(p=g_h'(1)\), \(r=|v|\). The positive-sign means are at
most \(.54\) and \(p\le 1+.53h\) for \(m\ge14\). Thus the
[factor-law proof of (2) under (3)](MULTIVARIATE_PRIVATE_ONE_MOVING_RECIPROCAL.md#bounds-for-the-factor-law)
applies directly to \(g_h,v\). It uses just these inequalities,
the product law and the inverse coefficient ratios. In particular
\(r\le1+1.4(.53h)^2\) and \(|1-v|\ge .49h^{2/3}\).
Also \(r>.27\) for large \(m\). Indeed the
[exponential section bound](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#localization-at-a-zero)
gives this at time zero. Multiply in the binomial basis by each
factor with successive forward ratios \(1-c+ck/m\) or
\(1/(1+c-ck/m)\). The first multiplier has coefficients in that
basis \((B)_k(c/m)^k,\ B=1+m(1-c)/c\), the second
\((B)_{m-k}(m/c)^k/(B)_m,\ B=m/c\), with rising products.
Both have root moduli at least one by
[the Gamma bounds (A2)–(A4)](GAMMA_PRODUCT_SHARP_LOWER_ANNULUS_AND_SHAPE_SEPARATION.md)
and reversal. Apply [disk composition](GAP_TWO_GRACE_GLOBAL_LOCALIZATION.md#1-a-self-contained-closed-disc-convolution-lemma)
to the reversed factors. Zero means can be omitted.

Let \(z_h=v g_h(z_h)\) be the moving inverse, and
\[
 K_h(w)=(1-v D_{z_h}g_h(w))^{-1},\qquad
 D_b G(w)=(G(w)-G(b))/(w-b).
\]
For series use the absolute coefficient norm at \(1+c_0\lambda\)
with a sufficiently small absolute \(c_0>0\). The moving reciprocal
bounds give \(\|K_h\|\lesssim1/\lambda,\ |z_h|<1\). In fact
\[
 1-|v|D_{|z_h|}g_h(1)\gtrsim\lambda,\qquad |1-z_h|\lesssim\lambda.
\]
These follow from (6) there, since replacing \((1-p)_+,v\) by
\(\eta,u\) changes the scale by \(O(h)\). The same estimates
hold for \(z,g,u\) by that proof with \(p\le1\), or by its
coefficient comparison at \(z_h\) and perturbation. For precision,
the inverse at \(u\) exists by Rouché since \(|u|<1\), and
\(g_h-g=(w-1)O(h)\) in coefficient norm even at \(1.1\), with
the same bounds for any fixed number of derivatives on smaller
disks. This follows by telescoping the products using
\(\sum C_i\le1\) and the geometric majorant at \(1.1\).
Subtracting the inverse equations and using \(K_h(z)\) gives
\[
 |z_h-z|\lesssim (h^2+h|1-z|)/\lambda\lesssim h
\]
by absorption, so the two displayed estimates transfer.

When \(D_*=o(1)\) along a sequence, \(\lambda_1\sim\lambda_2\sim l\)
and
\[
 |\Delta z|+|\Delta z_h|\lesssim lD_*,\quad
 \|\Delta K_h\|\lesssim D_*/l,\quad
 |\Delta(z_h-z)|\lesssim H D_* .                                  \tag{3}
\]
Indeed \(|\Delta v|\lesssim|\Delta u|+H^3\) and
\(\Delta g_h=(w-1)O(H^2)\). Use the same subtraction, with the
first moving reciprocal evaluated at the second inverse. For the
series difference use \(K_1\Delta(vD_{z_h}g_h)K_2\), reducing
\(c_0\) to use one common radius. For the last estimate difference
the exact identity
\[
 z_h-z=K_h(z)\big[(v-u)g(z)+v(g_h-g)(z)\big].
\]
The bracket is \(O(Hl)\) with difference \(O(HlD_*)\), and
\(\|K_h'\|\lesssim l^{-2}\) on a smaller radius.

It suffices throughout to prove uniform estimates by sequences.
If a ratio were unbounded we could take a sequence tending to
infinity in that ratio. Further subsequences and constants fixed
on them suffice to contradict this. In the paired **error** estimates
we need only \(D_*=o(1)\), by the single estimates otherwise.
For the last bound of (2), when the scales are comparable use
\(|\Delta z|\lesssim|\Delta u|/l\) by subtraction. If they are
not comparable, \(\max\lambda\lesssim\sqrt{|\Delta u|}\).
The models \(\kappa_*,V\) are uniformly Lipschitz in \(u,z\)
on the needed sets. For \(V\), an increasing pole near \(-1\)
stays away from \(z\). Indeed for any factor with \(tC_i\ge.45\)
and positive sign, \(|z|\le |1-tC_i+tC_i z|\) implies
\(\Re z\ge-(1-tC_i)/(1+tC_i)\) by squaring. The same lower
bound holds along the segment to one. All other denominators
are bounded below directly. These observations and
\(H/l^3\lesssim1\) give the last estimate from the error estimates.

## The comparison away from bounded cubic fields

First suppose \(m\lambda^3\to\infty\). Use
\(P_j(w)=\prod_{i<j}(w-ih)\) starting at \(i=0\),
\(\chi_j=P_j(1)\), \(y_j=L(P_j)/\chi_j\) and
\(X_j=L((w-1)P_j)/\chi_{j+1}\) for \(j<m\).
Then \(y_0=0,\ y_m=1,\ y_{j+1}-y_j=X_j\).
Extend \(X_j=-h/v\) for \(j\ge m\). Let \(T\) have diagonal
\(\min((j+1)h,1)\) and complementary superdiagonal. The
[exact equations before normalization](MULTIVARIATE_PRIVATE_ONE_MOVING_RECIPROCAL.md#the-exact-action-on-the-mesh)
give for \(j<m\)
\[
 \begin{split}
 (1-(j+1)h) X_{j+1}&=v(g_h(T)X)_j+h\sum_{i=0}^j X_i,\\
 ((T-z_h)X)_j&=h(K_h(T)B X)_j,\qquad
 (BX)_j=(j+1)X_j+\sum_{i=0}^j X_i .                              \tag{4}
 \end{split}
\]
The final row has zero superdiagonal. Thus the extension never
enters these identities. The direct formula valid at every index is
\[
 X_j=-\frac h v\sum_{k\ge1} k
        \prod_{i=1}^{k-1}\frac{(1-(j+i)h)_+}{v g_h(1-ih)} .       \tag{5}
\]
Stop at the first zero numerator. This is obtained at deficit
\(k\) by cancelling \(\chi_{j+1}\) against the test product and
the backward coefficient ratios. In particular (5) holds at
\(j=m-1\).

### Controlling the far indices

Pass to a subsequence on which \((1-r)/\lambda^2\to d\in[0,2]\),
common in the paired case. Use scale \(l=\lambda\) for a single
order, and \(H=h\) there. Write
\[
 |X|_a=\sup_j e^{-a l j}|X_j| .
\]
We will use several fixed, sufficiently small \(a>0\). The
following arguments work for any sufficiently small such rate
on this subsequence, so we may use smaller rates as inputs to
estimates with a larger rate.

For \(d>0\) call indices with \(jh\ge 1-r-b l^2\) far, with
\(b=M a^2\) for a sufficiently large absolute \(M\).
For \(d=0\) take \(jh\ge b l^2\) instead, with \(b>0\) chosen
sufficiently small compared with \(a\). Use one member's cutoff
for both orders. On these indices
\[
 e^{-a l j}|X_j|=o(1/l),\qquad
 e^{-a l j}|\Delta X_j|=o(D_*/l).                                \tag{6}
\]

Here are details of the tail estimate. Interpolate the mesh
linearly between the two orders and likewise \(v\). The modulus
changes by \(o(l^2)\), and for \(j\le n+1\) the change of \(jh\)
is \(O(H)=o(l^2)\). Along this segment \(g_h(1-x)\ge .2\)
for \(0\le x\le1\), by the product bound at zero in the moving
reciprocal proof. For nonzero numerators, \(J=jh,\ x=ih\),
\[
 \log\frac{1-J-x}{|v|g_h(1-x)}
 \le \log\frac{1-J}{|v|}+O(H)x-c x^2
\]
with absolute \(c>0\). Indeed the log derivative is at most
\(-1/(1-x)+p/(1-.54x)\le O(H)-.46x\), using
\(p\le1+.53h\). For \(d>0\) the constant term is at most
\(C b l^2\), and for \(d=0\) it is at most \(-b l^2/2\).
Consequently a product of length \(k-1\), even with one factor
omitted, is bounded by
\[
 C\exp(C b l^2 k-c' H^2 k^3)
\]
in the first case, and \(C\exp(-b l^2 k/3)\) in the second.
For the omission, sum the same upper bounds on the retained
indices, using the smallest possible sum of squares. In the
first case this is at most
\(C\exp(C' b^{3/2} l^3/H-b l^2 k)\) by maximizing a cubic.

A differentiated factor along the segment costs
\(O(|\Delta v|+(1+j+i)H^2)\) absolutely. The positive part is
Lipschitz and one can stop after \(n+1\) terms, keeping each
term zero after its first zero factor. Thus (5), using geometric
moments in \(k\), costs at most
\[
 C_b H l^{-4}\exp(C' b^{3/2} l^3/H)
\]
before the weight, with the exponential omitted for \(d=0\).
For the difference multiply by at most
\[
 C_b(H+|\Delta v|/l^2+(1+j)H^2/l^2+H^2/l^4)
          \lesssim_b (1+jl)D_* .
\]
For \(j>n+1\) use the extension directly. When \(d>0\),
\(jl\ge (d/3)l^3/H\) on the far set for small enough \(a\).
Choose \(a\) so \(C'b^{3/2}<ad/12\). The exponential weight
then absorbs the growth and the linear factor. This proves
(6), since \(H/l^3\to0\).

### Controlling the earlier indices

We claim on the whole sequence
\[
 |X|_a\lesssim |X_0|+o(1/l),\qquad
 |\Delta X|_a\lesssim |\Delta X_0|+D_*/l                         \tag{7}
\]
where the second estimate uses the single bound \(|X_0|\lesssim1/l\)
proved below first. Consider a maximum at \(J=j+1>0\) before
the far set. For \(d>0\) use the first line of (4). Dividing by
the exponential weight at \(J\), the multiplier on the maximum is
at most
\[
 r e^{-al} g_h(e^{al})+O_a(H/l)
       \le r+C a^2l^2+o(l^2).
\]
Indeed each \(T\) costs at most \(e^{al}\), the sum costs
\(O_a(1/l)\), and \(p\le1+.53h\). The left coefficient is
\(1-Jh>r+Ma^2l^2\), so there is slack \(\gtrsim_a l^2\).
For differences the additional weighted source is
\(O_a(l D_*)\). In detail the changes of \(v,g_h\) cost
\(O((|\Delta v|+H^2)/l)\). A change in the diagonal or its
complement in a power \(T^i\) costs at most \(2(j+i+1)H^2\)
per position before the weights. Summing with \(g_h\) costs
\(O_a(H^2/l^2)\) using (7) for a smaller single rate to absorb
\(j\). This also covers the change of the left coefficient
and of the sum term. Use \(H\lesssim l^3\).

For \(d=0\) use the second line of (4). Its right side, divided
by the weight at \(J\), costs at most
\[
 C H (J/l+1/l^2)|X|_a .
\]
Indeed for \(a\) small compared with \(c_0\), the absolute
coefficient moments of orders \(i=0,1,2,3\) of \(K_h\) at
\(e^{al}\) are \(O(l^{-1-i})\), by shrinking the series radius.
The left side at a maximum costs **at least**
\((1-Jh-(1+Jh)e^{-al})|X|_a\). Since \(Jh<bl^2\), choosing
\(b\) sufficiently small compared with \(a\) leaves slack
\(\gtrsim a l\). The additional weighted source for differences
is \(O_a(D_*)\). The left side uses (3) and \(O_a(H^2/l^2)\)
for the change of \(T\). On the right, \(B\) costs \(O_a(1/l)\)
between separated weights. The prefactor and series changes
cost \(O_a(H D_*/l^3)\) together by (3). Telescoping the powers
as above costs \(O_a(H^3/l^5)\), using
\(\sum_i |[w^i]K_h|e^{ali}i(j+i+1)\lesssim j/l^2+1/l^3\)
and the smaller input rate. All these estimates are within
the asserted bound. This proves (7) in view of (6) and the
possible maximum at zero.

### Normalization and low moments

From the second line of (4), for \(0\le j<m\),
\[
 X_{j+1}-z X_j=(z_h-z)X_j+
 h\big((K_h(T)BX)_j+(j+1)(X_{j+1}-X_j)\big).                   \tag{8}
\]
To estimate the last increment one may simply use both entries
of \(X\). Iterating from zero gives
\[
 |X_j-z^j X_0|\lesssim_a
   (1+j)^2 e^{alj}(H/l^2)|X|_a \qquad(0\le j<m).
\]
Here and below we use (8) only through row \(m-2\). The identity
\(L(w)=v L(g_h(w+h))-v g_h(1+h)\) follows by shifting \(k\).
For a holomorphic test one has exactly
\[
 L(F)=\big[(D_1 F)(T-hI)X\big]_0 .                               \tag{9}
\]
Indeed multiplication by \(w\) on the products defining \(X\)
uses diagonal \(jh\) and superdiagonal \(1-(j+1)h\).
Absolute convergence for the stated disk follows from the row
sums and a sufficiently small weight. Replacing \(T-hI\) by
the pure shift in row zero of its \(i\)-th power costs
\(O(i^2 H e^{ali})\) times the input norm, by telescoping.
For \(i\ge m-1\) one may instead charge both terms, since
\(i^2 H\ge1\). Consequently
\[
 (1-uD_1 g(z))X_0=-v g_h(1+h)+O_a((H/l^2)|X|_a).
\]
The multiplier has modulus comparable to \(l\), by the
reciprocal bound below and \(1-uD_1g(z)=1-u+u(1-D_1g(z))\)
above. Since \(H/l^3\to0\), (7) gives \(|X_0|\asymp1/l\).
This also justifies normalization and the single input used in
the proof of paired (7).

Put \(x_j=X_j/X_0\). For the pair initially use
\(D'=D_*+l|\Delta X_0|\), so that
\(|x|_a\lesssim1,\ |\Delta x|_a\lesssim D'\).
Equation (8) divided by \(X_0\) gives
\[
 \begin{split}
 |x_j-z^j|&\lesssim_a (1+j)^4 e^{alj} H/l^2,\\
 |\Delta(x_j-z^j)|&\lesssim_a (1+j)^4 e^{alj}(H/l^2)D'.          \tag{10}
 \end{split}
\]
For the second bound use (3) and difference the iterated sum.
In a fixed row \(j\), changing \(K_h\) in \(K_h(T)Bx\) costs
\(O_a(e^{alj}(1+j)D_*/l^2)\), and changing the powers costs
\(O_a(e^{alj}(1+j)^2 H^2/l^4)\) by the same coefficient
moments. Changing \(x\) uses \(D'\), and a power \(z^i\)
changes by at most \(i|\Delta z|\). This gives (10) through
\(j=n-1\). Beyond that, the same bounds follow from the
norms and \(j\ge n\), including the differing extensions.

Applying (9) now proves the test estimates with \(D'\) in
place of \(D_*\). More explicitly expand \(D_1F\) at zero,
with coefficients bounded by \(C(1.005)^{-i}\) by Cauchy.
The shift replacement on \(x\) costs \(O(i^2 H e^{ali})\),
with difference \(O(i^2 H D' e^{ali})\) by telescoping the
two powers and using \(H^2\le HD'\). Take \(a\) small enough
for summability with (10). The conclusion allows varying
tests with uniformly bounded norm on the disk and differences
\(O(D_*)\) there, by linearity.

Use the exact formula
\[
 \kappa=\frac{{\cal L}(g_h(w+h))-1/v}{g_h(1+h)} .
\]
This gives \(|\kappa-\kappa_*|\lesssim H/l^2\) and
\(|\Delta(\kappa-\kappa_*)|\lesssim (H/l^2)D'\).
Indeed the extra test change from \(g\) is \(O(H)\) with
difference \(O(H^2)\), and the scale corrections have these
same bounds. Thus \(l|\Delta X_0|\lesssim
|\Delta\kappa|/l\lesssim D_*+(H/l^3)D'\). Absorbing proves
(10) and the test estimates with \(D_*\).

## Bounded cubic fields

Now suppose \(m\lambda^3=O(1)\), so \(\eta=O(h^{1/3})\)
and \(|\log v|=O(h^{2/3})\) on the local branch.
Put \(b=(1-\sum\sigma_i(t C_i)^2)/2\in[1/4,1]\),
\(s=(b h^2)^{1/3},\ T_0=\eta h/s^2,\ H_0=-\log(v)/s\).
The backward summands in \(L(1)\) are
\[
 U_k=v^{-k}\prod_{i=0}^{k-1}\frac{1-ih}{g_h(1-ih)} .
\]
For \(y=sk\) bounded, uniformly,
\[
 U_k=\exp(H_0 y-T_0 y^2/2-y^3/3+o(1)).
\]
Indeed the log of the ratio without \(v\), at \(x=ih\),
is \(-\eta x-bx^2+O(x^3+hx)\) on \(0\le x\le1/2\).
The tail calculation for (5) with \(J=0\) bounds
\(|U_k|\le C\exp(Cy-cy^3)\). Thus along a converging
subsequence of \(T_0,H_0\), \(sL(1)\) tends to
\(F(T_0,H_0)=\int_0^\infty e^{H_0 y-T_0 y^2/2-y^3/3}dy\)
at the limits, also with any fixed number of field derivatives.
At a root the limit vanishes, and
\(-s^2 X_0/h=s^2\sum k U_k\) tends to \(F_H\ne0\) by
[half-line cubic simplicity](MULTIVARIATE_HALF_LINE_CUBIC_RICCATI_POSITIVITY.md).
In particular \(|X_0|\asymp1/l\).

For the pair \(\Delta U_k\) is bounded by
\(C D_*(1+y)^4\exp(Cy-cy^3)\), using \(s\) at the first
order for the common coordinate. In fact on \(i h\le1/2\)
the derivative of the log ratio in \(x\) is
\(O(\eta+h+x)\), and its explicit mesh derivative is \(O(x)\).
The difference of exponents costs
\[
 O(k|\Delta v|+H^2((\eta+H)k^2+H k^3)).
\]
When a term passes \(ih=1/2\) use the exponential tail for
the entire summand, absorbing \(1/H\) by reducing its decay
constant. Use zero for omitted terms. Hence
\(|\Delta X_0|\lesssim D_*/l\), giving the two claims for
\(\kappa\), since \(H/l^2\asymp l\) in this regime.

For tests with bounded derivatives through order three on
\([0,1]\), subtract \(F(1)+(w-1)F'(1)\) before applying
\({\cal L}\). The remainder costs \(O((kh)^2)\) at deficit
\(k\), with mesh difference \(O(H(kH)^2)\).
Summing and normalizing therefore costs \(O(l)\) with
difference \(O(l D_*)\), as does replacing \(F'(1)\) by
\(D_1F(z)\) for holomorphic tests. For (10) directly, use
\[
 X_j=-h\sum_{k\ge1} k U_k\,
       \frac{\prod_{i=1}^{k-1}(1-(j+i)h)_+}
            {\prod_{i=1}^{k-1}(1-ih)}\quad(j<m,\ k\le m).
\]
For \(j\le n/4,\ k\le n/2\), the quotient differs from one
by \(O(jkH)\), with difference \(O(jkH^2)\), by telescoping
the factors \(1-jh/(1-ih)\). For higher \(k\) use the tail.
For \(j>n/4\) boundedness of \(x_j\) suffices for (10) by
the polynomial weight and \(D_*\ge H\). This proves the
normalized moment estimates also here.

## The logarithmic velocity

Let \(f_h=\partial_t\log g_h\) and
\(F_h(kh)=h\sum_{i=1}^k f_h(ih)\). Differentiating the
coefficient ratios gives
\(\dot v/v=-{\cal L}(F_h)\), since the top normalization
contributes a constant test. The model is
\(-D_1F(z)\) for the primitive \(F'=f,\ F(0)=0\).
To apply the test estimates one must account for the discrete
primitive and for increasing poles close to \(-1\).

### Resolvents near the negative endpoint

In the unbounded \(m\lambda^3\) case extend the test estimates
to \(R_A(w)=1/(w+A)\) for real \(A\ge .98\) when some
increasing \(t C_i\ge.45\). They hold also for its first
\(A\)-derivative near \([.98,1.04]\). Write \(R(A)={\cal L}(R_A)\).
The exact shift of \(L(w R_A(w))\) gives
\[
 -A R(A)=v g_h(-A)R(A+h)+
 v{\cal L}\big((D_{-A}g_h)(w+h)\big)
 -v g_h(1+h)\kappa/(1+h+A).                                    \tag{11}
\]
The model \(R^*(A)=D_1 R_A(z)\) satisfies the same identity
with mesh zero, \(v=u,\ \kappa=\kappa_*\), by \(z=u g(z)\).
For complex \(A\) within .005 of \([.98,1.06]\) the multiplier
\(|v g_h(-A)/A|<.3\) at large orders. Indeed the distinguished
factor has modulus below .15 there, the other positive factors
are bounded by \(1+.07c_i\), and the negative factors by one.
All divided-difference tests in (11) are uniformly holomorphic
and bounded on the test disk by the product bounds.

After subtracting the model, the forcing costs \(O(H/l^2)\)
with difference \(O((H/l^2)D_*)\), by the preceding estimates
and (3). The additional shift \(R^*(A+h)-R^*(A)\) costs
\(O(H)\) with difference \(O(HD_*)\) by its rational formula.
Iterate towards increasing real part until \(\Re A\ge1.03\),
where the original disk test applies. This bounds the single
error on the indicated neighborhood, hence its first derivative
on a smaller neighborhood by Cauchy. For differences, changing
the shift on this single error thus costs \(O(H^2 H/l^2)\).
The same contraction bounds the difference and then its
derivative on a still smaller neighborhood. This proves the
extension. In the bounded cubic case the real test estimate
already applies to these resolvents, using also the model
denominator bound from the preliminaries.

### Summing the primitive

For clarity apply the following calculation to each factor of
\(f_h\) separately, writing it as
\(q_h(w)=d(w-1)/(1+\sigma c(w-1))\), \(d=C_i/(1+\alpha_i h C_i)\),
\(c=td\). For \(t>0\) let \(q_\infty=d/(\sigma c)\).
The discrete primitive is affine plus a sum of translates.
For increasing factors it is
\[
 q_\infty w+h\sum_{j\ge1}(q_h(jh)-q_h(w+jh)),
\]
and for decreasing factors it is
\[
 q_\infty w+h\sum_{j\ge0}(q_h(w-jh)-q_h(-jh)).
\]
Both formulas follow by telescoping at \(w=kh\), with
absolutely convergent differences. Replacing the sum by the
integral over \(s\ge0\) gives the continuous primitive of
\(q_h\), by differentiation. To avoid any loss as \(t\to0\),
first subtract the affine Taylor polynomial in \(w\) at zero
from each summand. Denote the resulting test by \(B_h(s,w)\)
with \(s=jh\), retaining its sign. The linear part of the full
sum, after applying \({\cal L}\), is exactly
\[
 q_\infty \ \mp\ h\sum_j q_h'(\pm jh)
\]
with upper signs for increasing factors. Its integral version
equals \(q_h(0)\). Constant terms vanish.

Here are uniform bounds justifying this procedure. The size of
\(B_h\) in the disk test, or in the extension (11), is at most
\[
                 M(s)=C C_i\,t C_i (1+t C_i s)^{-3}.
\]
The same bound works for a mesh derivative at fixed \(s\) and
for the first \(s\)-derivative. For \(s\)-derivatives of orders
one and two of \(q_h'(\pm s)\) it holds as well, including
one mesh derivative. Indeed with \(a_s=1-\sigma c+cs\)
the remainder is, up to sign,
\(dc\,w^2/(a_s^2(a_s+\sigma c w))\).
Away from increasing poles \(a_s/c<1.03\) the denominator
on the disk is at least a constant times \(1+cs\).
In the exceptional case \(t C_i\ge.45,\ a_s/c\ge.98\) for
large orders, and polynomial division uses (11) and affine
tests with bounded coefficients. The same estimates for two
\(s\)-derivatives of the **model** evaluations follow by
differentiating at \(1,z\), which stay uniformly away from the
poles. All these estimates use \(|\partial_h d|\lesssim d\)
and \(|\partial_h c|\lesssim c\). In particular
\(M(0)+\int_0^\infty M(s)ds=O(C_i)\).

Apply the test error estimates to \(B_h\) at common \(s\).
The errors integrate to \(O(C_i H/l^2)\), with difference
\(O(C_i(H/l^2)D_*)\). Changing the tests between meshes
costs \(O(H^2 M(s))\) before the single error factor. Replacing
these integrals of errors by their respective rectangle sums
costs \(O(C_i H^2/l^2)\) even separately, by the first
\(s\)-derivative estimate for the single error.

It remains to compare the model sums and the linear part with
their integrals. For either endpoint rule the difference is
\(\pm h/2\) times the value at zero plus an error at most
\(h^2\int |b''(s)|ds\) for integrand \(b\), by integrating
linear interpolation on each cell. The integrated second
derivative costs \(O(C_i)\). The endpoint values cost
\(O(C_i)\) and change by \(O(C_i(H^2+|\Delta z|))\).
Finally the continuous primitive with \(q_h\) in place of
\(q_0\) costs \(O(C_i H)\) in model evaluation and its
difference costs \(O(C_i(H^2+H|\Delta z|))\), by integrating
along the segment from one to \(z\). Summing over factors
proves (1) and (2). Continuity at fixed orders gives \(t=0\)
as well.

For \(g=1\) the model gives \(\kappa_*=-1/u\), consistent
with the exact \(X_0=-v\). The bounds apply also to the
critical decreasing factor \(C=1,\alpha=1\), where a fixed
geometric contraction at the endpoint would fail.
