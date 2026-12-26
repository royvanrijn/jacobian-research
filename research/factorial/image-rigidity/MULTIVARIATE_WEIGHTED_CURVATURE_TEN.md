# Consecutive binomial moments at weighted curvature ten

For distinct columns \(a,b\) of nonnegative integers of the same finite
length put
\[
 Q_m(z)=\sum_{k=0}^m\binom mk\prod_i((m-k)a_i+kb_i)!\,z^k.
\]
Delete equal rows. A private row has one zero entry. Suppose that all
private rows, if present, are on the same side. Write \(P\) for the sum
of their positive entries, with \(P=0\) in the fully shared case, and
\[
 S=\sum_{a_ib_i>0}\frac{(b_i-a_i)^2}{\max(a_i,b_i)} .
\]

**Theorem.** If \(S+5P/2\ge10\), the roots of \(Q_n,Q_{n+1}\) have
disjoint arguments for every positive integer \(n\). This allows
independent positive rescalings of the variable. In particular the
polynomials are coprime over every characteristic-zero field.

Thus **private degree four is unrestricted**. For \(P=0,1,2,3\) the
sufficient shared curvatures are \(10,15/2,5,5/2\), respectively.
No bound on the number of shared rows, their sizes or the degree
difference is assumed. The proof uses a single positive recurrence
for the logarithms in all five cases. It applies even when the
binomial Gamma denominator has no private factor to cancel it.

For comparison, [Edo and van den Essen, §3](https://arxiv.org/pdf/1304.3956)
give the two-variable coprimality reduction in Theorem 3.2 and two
support templates in Proposition 3.5. Neither template allows general
shared rows. A related quadratic convolution for a logarithmic
derivative is the Rayleigh recurrence recalled by
[Gupta and Muldoon, (1)–(4)](https://arxiv.org/pdf/math/9910128).
It concerns Bessel zeros. Below we derive a two-stage recurrence for
a finite coefficient majorant directly, including its order derivative.

## Reduction and orientation

The [degree-five](MULTIVARIATE_ONE_PRIVATE_DEGREE_FIVE_ALL_ANGLES.md),
[degree-six](MULTIVARIATE_ONE_PRIVATE_DEGREE_SIX_ALL_ANGLES.md) and
[private entropy](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md) theorems
give \(P\ge5\). The [curvature theorem](MULTIVARIATE_ABSOLUTE_CURVATURE_12.md)
gives \(S+P\ge12\). Use the
[small-terminal angular results](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
through terminal thirteen and the
[terminal-fourteen theorem](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md).
It remains to consider
\[
 0\le P\le4,\qquad s=10-5P/2\le S<12-P,\qquad n\ge14.
\]

Use the [degree-five normalization](MULTIVARIATE_ONE_PRIVATE_DEGREE_FIVE_ALL_ANGLES.md#actual-coefficient-and-first-factor-bounds)
with \(d_i=b_i-a_i\). For real \(m\in[n,n+1]\) the coefficients are
\[
 c_{m,x}=\frac{\Gamma(1+m)}{\Gamma(1+x)\Gamma(1+m-x)}
 \prod_i \frac{\Gamma(1+ma_i+d_i x)}
 {\Gamma(1+ma_i)^{1-x/m}\Gamma(1+mb_i)^{x/m}} .
\]
At either integer order split the normalized polynomial as
\(H_m^+(z)+z^m H_m^-(1/z)\), taking the coefficients up to the
midpoint from each end and halving any central coefficient.

Call an orientation active if every starting exponent is positive.
There are two active halves when \(P=0\). Otherwise orient the active
half from the private side, with private rows \((e_i,0)\), and call
the other half light. In each active orientation set
\[
 X=\sum_{\rm sh}d_i^2/a_i,\quad W=|P-1|+X,\quad
 L=\max(1,\max_{\rm sh}|d_i|/a_i),\quad B_m=c_{m,1}.
\]
Omit empty maxima. We have \(s\le S\le X\le168\). Indeed for every
shared gap \(d>0\) with smaller exponent \(\ell\), its contribution
\(S_i=d^2/(\ell+d)\) satisfies \(d/\ell\le S_i+1\), whence
\(d^2/\ell\le S_i(S_i+2)\). Also \(W\ge3\) and \(L\le W/2\).
A ratio bigger than one contributes at least its square to \(X\).
Now use \(2\sqrt X\le1+X\) for \(P\ne1\) and \(X\ge15/2\) for \(P=1\).

## A directed estimate using the actual first coefficient

Put \(C_t=(1+\frac12\log t)/t\). If \(X\ge x\ge s\), the shared
product at \(k\le m/2\), \(w=k/m>0\), is at most \(\exp(-kJ)\) with
\[
 J=J_p(x,k,m)=\frac{1-w}{2}
 \left[s+(x-s)\frac{2-w-3/m}{3+(1+w)\sqrt x}\right],\qquad p=P.       \tag{1}
\]
This holds for real index and order in the indicated range \(m\ge14\).
The bound \(J_p(s,k,m)\) applies from either end. At fixed \(k\),
\(J\) increases with \(m\) and is nondecreasing in \(x\), by the
monotonicity of \((x-s)/(3+(1+w)\sqrt x)\).

To prove (1), use the [Gamma chord and its Green integral](MULTIVARIATE_ORIENTED_ENDPOINT_PRODUCT_CRITERION.md#a-gamma-chord-bound-in-both-orientations).
For a shared row starting at \(a\), ending at \(b\), the log loss
per index is at least
\[
 \frac{(1-w)(b-a)^2}{2}\,\mathbb E f(a+(b-a)U),\quad
 f(v)=1/v-1/(2mv^2),
\]
where \(U\) has density \(2\min(u,w)(1-\max(u,w))/(w(1-w))\)
on the unit interval. This follows by integrating the lower bound
\((b-a)^2 f(a+(b-a)u)\) for the chord curvature. Its mean argument is
\(y=a+(b-a)(1+w)/3\). Convexity on \(v\ge1\) gives the bound \(f(y)\).
For a decreasing row, \(a-y\ge1/3,\ y/a\ge1/2\), so \(f(y)\ge1/a\).
For an increasing row put \(d=b-a,\ r=d/a\). Then
\[
 \frac{f(y)-1/b}{1/a-1/b}
 =\frac{2-w}{3+(1+w)r}
  -\frac{1+r}{2md(1+(1+w)r/3)^2}
 \ \ge\ \frac{2-w-3/m}{3+(1+w)\sqrt X}.
\]
Here \((1+r)/d\le2\) and \(r\le\sqrt X\). Sum the baseline \(S\)
and this fraction of \(X-S\), then decrease \(S\) to \(s\) and
\(X\) to \(x\). This proves (1).

For integer starting orders \(A\le n\le B\) and \(x\le X\le y\), set
\[
 \begin{split}
 D&=(B+1)\exp(P(C_A-1)-J_p(x,1,A)),\\
 \lambda&=\frac1A\max\left(1,\frac{1}{A}
 \left[\frac{11}{10}y+P(1+\tfrac12\log A)
       +\frac{\max(0,P-1)}{2(1-1/A)}\right]-1\right).
 \end{split}                                                       \tag{2}
\]
Then \(B_m\le D,\ |(\log B_m)'|\le\lambda\).
The [private factorial estimates](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#the-private-factorial-estimates)
bound the private product by \(f_{m,j}^P\) for
\(f_{m,j}=\Gamma(1+j)/\Gamma(1+m)^{j/m}\), with \(j=m-k\)
from the active side and \(j=k\) from the light side.
At \(k=1\), \(f_{m,m-1}\le e^{-1+C_m}\), giving the first bound.

For the derivative, subtract nonnegative losses from \(1/m\).
The [private first-factor calculation](MULTIVARIATE_ONE_PRIVATE_DEGREE_FIVE_ALL_ANGLES.md#actual-coefficient-and-first-factor-bounds)
bounds the sum of private losses by the last two bracketed terms
at \(m\), divided by \(m^2\). For a shared row use the
[positive-start derivative](MULTIVARIATE_ABSOLUTE_CURVATURE_15.md#exact-derivative-at-a-positive-start)
at \(w=1/m\). The integral of \(uL_m''(u)\) from zero to \(w\)
is at most \(d^2/(2m^2a(1-w))\), since \(a+du\ge a(1-u)\)
with signed \(d=b-a\). For \(m|\partial_m L_m(w)|\), bound the
Green kernel by \(w\) and use
\(\partial_m L_m''(u)\le d^2/(2m^2(a+du)^2)\).
The integral of \((a+du)^{-2}\) on the unit interval is \(1/(ab)\).
The total is at most \(11d^2/(10m^2a)\). Each bracketed term
at \(m\) divided by \(m\) decreases, giving (2).

## A positive logarithm majorant

Let \(\eta=A-3/2,\ h=(|P-1|+y)/(2\eta)\) and take an integer \(K\)
with \(1\le K<A/2,\ u=(K-1)h<1\). Through degree \(K\) define
\[
 M_0=1,\quad M_{j+1}=\frac{D M_j}{(j+1)(1-jh)^2},\qquad
 M(z)=\sum_{j=0}^K M_j z^j,\qquad
 T(z)=[\log M(z)]_{\le K}.
\]
Write \(T_j=[z^j]T\) and \(\ell_j(m)\) for the corresponding
formal logarithm coefficients of the actual active half, using the
first \(K\) interpolated coefficients. We claim, for \(1\le j\le K\),
\[
 \boxed{\quad |\ell_j|\le T_j,\qquad
 |\ell'_j|\le\left(j\lambda+
          \frac{j-1}{\eta}\frac{1+u}{1-u}\right)T_j .\quad}        \tag{3}
\]

Put \(F_m(t)=\log(c_{m,t}\Gamma(1+t)/B_m^t)\).
It vanishes at zero and one. For \(r\ge2,\ 0\le t\le K\),
the [cancelled Gamma bounds](MULTIVARIATE_ONE_PRIVATE_CANCELLED_GAMMA_BUDGET.md#cancellation-and-the-derivative-bounds)
give
\[
 |\partial_t^r F_m(t)|\le
 \frac{(r-2)!\, W L^{r-2}}{(A-1/2-t)^{r-1}} .
\]
One extra \(m\) derivative multiplies the bound by
\((r-1)/(A-1/2-t)\). Indeed the centered integral estimate for
each polygamma applies pointwise at \(t\). At \(P=0\) keep the
negative term \(-\log\Gamma(1+m-t)\) and count it in absolute
value with weight one. Otherwise cancellation leaves \(P-1\)
private Gamma terms.

For \(2\le r\le K\) write \(\nu_r=\Delta^r F_m(0)\) and
\(g(t)=-2\log(1-ht)\). The model log moments
\(\log(j!M_j/D^j)\) have first difference \(g(j)\), hence
\(r\)-th difference \(\mu_r=\Delta^{r-1}g(0)\).
Integrate the derivative bound on the unit \(r\)-cube and
replace one integration variable by one in the denominator.
For \(t\) the sum of the others the bound is at most
\[
 g^{(r-1)}(t)=
 \frac{2(r-2)!(h\eta)^{r-1}}{(\eta-h\eta t)^{r-1}},
\]
since \(h\eta\ge W/2\ge L\ge1\).
The same domination holds for the extra derivative by applying
\(-\partial_\eta\) at fixed \(h\eta\) to this display.
Thus \(|\nu_r|\le\mu_r,\ |\partial_m\nu_r|\le-\partial_\eta\mu_r\).

Newton expansion expresses \(e^{F_m(j)}\) as a product of
\(1+(e^{\nu_r}-1)\) over all subsets of size \(r\ge2\) of \(j\)
labels. On expanding, the chosen subsets form a hypergraph.
Decomposition into connected components gives the formal logarithm
as the connected sum with prefactor \(B_m^j/j!\), including the
single vertex. This follows by expanding the exponential over
partitions of the labels. Edge weights are bounded in modulus by
\(e^{\mu_r}-1\), and their derivatives by
\(-\partial_\eta(e^{\mu_r}-1)\). Applying the same expansion to
the model gives \(T_j\ge0\), the first part of (3), and a derivative
bound \(j\lambda T_j-\partial_\eta T_j\) with \(D\) held fixed.

For the remaining estimate write \(\mathcal E=z\partial_z\),
\(C=\mathcal E T\), and
\(U_i=M^{-1}(1-h\mathcal E)^{-i}M\) for \(i=0,1,2\), where the
operator acts on the series \(M\) through degree \(K-1\).
Conjugating the operator and using the model recurrence gives
\[
 U_0=1,\qquad U_i=U_{i-1}+h(\mathcal E+C)U_i,\qquad
 C=DzU_2\pmod {z^{K+1}}.                                       \tag{4}
\]
The first equations are through degree \(K-1\).
For \(j>0\), the coefficient of \(U_1\) is
\(h[CU_1]_j/(1-jh)\), that of \(U_2\) is
\(h[CU_2]_j/(1-jh)+h[CU_1]_j/(1-jh)^2\).
These formulas give nonnegative coefficients successively.
Inductively each term in \([U_i]_j\) contains \(h^j D^j\)
and at most \(2j\) factors \((1-lh)^{-1}\), \(1\le l\le j\).
Each multiplication by \(hC=hDzU_2\) adds one degree and at most
two such factors outside the lower-degree products.
Thus \(-\partial_\eta T_j\) is at most
\((j-1)(1+2u/(1-u))T_j/\eta\), proving (3).

## Tails and the phase test

Write \(R=213/200\). A triple of bounds for a series refers to
the absolute coefficient norms at \(R\) of the series and its
first two Euler derivatives. Put
\[
 \mathcal L(t,v,w)=
 \left(\frac{t}{1-t},\frac{v}{1-t},
       \frac{w}{1-t}+\left(\frac{v}{1-t}\right)^2\right).
\]
For \(t<1\) this bounds the logarithm of one plus the series,
by the log series and differentiation. A geometric tail with ratio
\(q<1\) including the radius, starting at \(j\), contributes
\[
 \frac{q^j}{1-q}\big(1,j+l,(j+l)^2+l(1+l)\big),\quad l=q/(1-q).
\]

For an active half let \(Y_m(t)=c_{m,t}\Gamma(1+t)\), except
at \(P=0\) replace the falling binomial numerator
\(\Gamma(1+m)/\Gamma(1+m-t)\) by \(m^t\) in \(Y_m\).
Thus \(Y_m(1)=B_m\) and \(c_{m,k}\le Y_m(k)/k!\).
On a closed subinterval of \(0<t\le m/2\),
\(eY_m(t)^{1/t}/t\) has its maximum at an endpoint.
This is the [Gamma endpoint argument](MULTIVARIATE_ONE_PRIVATE_DEGREE_FIVE_ALL_ANGLES.md#tail-bounds-in-the-two-orientations).
In both cases the nonaffine terms in \(\log Y_m\) are positive
copies of log Gamma with decreasing argument, or increasing
argument starting at least at one. Thus \(t\) times the derivative
of \(\log(Y_m(t))/t\) is increasing. In particular at \(P=0\)
the replacement removes the term with negative sign.

At the midpoint the endpoint bound is at most
\[
 e^{-s/4}\begin{cases}
 2e & P=0,\\
 2^{2-P}\exp(\max(1,P-1)C_{A/2}) & P>0 .
 \end{cases}                                                     \tag{5}
\]
Indeed for \(P>0,\ t=m/2\), the nonshared part of \(Y_m(t)\)
is at most \(\Gamma(1+2t)^{1-P/2}\Gamma(1+t)^{P-1}\).
Use the upper or lower Stirling estimate according to the sign
of each exponent. At an integer \(k\le A/2\) one has
\[
 Y_m(k)^{1/k}\le Z_k=(B+1)
 \exp\left(P(C_A-1)-J_p(x,k,A)+\frac{|P-1|(k-1)}{2(A-k)}\right).
                                                                    \tag{6}
\]
For \(P>0\), shift the private bound \(f_{m,m-k}^P\) and cancel
one falling product with the binomial numerator. The log cost
from the remaining \(P-1\) products uses
\(-\log(1-j/m)\le j/(A-k)\) for \(0\le j<k\).
At \(P=0\) the last exponent in (6) may just be dropped.

On a light half use
\[
 c_{m,m-k}^{1/k}\le e\, f_{m,k}^{(P-1)/k}e^{-s(1-k/m)/2}.
                                                                    \tag{7}
\]
One private factor cancels the factorial in the binomial and
\(m/\Gamma(1+m)^{1/m}\le e\). Also
\(f_{m,k}^{1/k}\le (k!)^{1/k}e/A\), and by convexity it is at
most \(e^{C_{A/2}}/2\) on the half, using the midpoint.

For clarity, let \(M_*,F_*,G_*\) bound the sum over both halves
of their log triples at each order, and \(A_*,E_*\) the sum of
the mass and first Euler norms of their adjacent log differences.
The [phase comparison](MULTIVARIATE_ONE_PRIVATE_DEGREE_FIVE_ALL_ANGLES.md#from-half-log-bounds-to-phase-separation)
only needs
\[
 M_*<n\log R,\quad F_*<n,\qquad
 E_*+\frac{G_*}{n}\frac{\log R+A_*}{1-F_*/n}<1.                    \tag{8}
\]
Indeed the logs imply nonvanishing of the halves on the disk.
Rouché in both orientations confines all roots to
\(1/R<|z|<R\) by the first inequality. At two roots of common
argument \(0<\theta<\pi\), put \(u_m=\log|z_m|\) and
\[
 J_m(u,\theta)=\log H_m^+(e^{u+i\theta})-
                  \log H_m^-(e^{-u-i\theta}).
\]
Subtract \(m u_m=\Re J_m(u_m,\theta)\) to bound
\(n|u_{n+1}-u_n|\) by \((\log R+A_*)/(1-F_*/n)\).
Integrate in angle from zero at a common radius for the adjacent
difference, and integrate the mixed derivative for the radial
change. The change in imaginary part is bounded by the last
left side of (8) times \(\theta\). The phase equations require
\(\theta\) minus that signed change to be a multiple of \(2\pi\),
but it lies strictly between zero and \(2\theta\).

## The bounded order range

For \(14\le n<5000\) the replay partitions the starting orders
into intervals \([A,B]\), using singletons below 60 and
\(B=\min(4999,A+\lfloor A/10\rfloor)\) thereafter. Partition
\([s,168]\) in quarters by starting at \(i=4s\), taking
\(j=\min(672,i+\max(1,\lfloor i/10\rfloor))\), and using
\([x,y]=[i/4,j/4]\) before replacing \(i\) by \(j\).
In each box choose \(K\) near \(7D+5\), capped to give \(2K<A\)
and \(u\le1/2\). The checker verifies these restrictions exactly.
No optimality of the integer choice is needed.

At \(R\) let \(t=T(R), v=\mathcal E T(R), w=\mathcal E^2T(R)\).
The actual log polynomial \(I_m=\sum_{j=1}^K\ell_j(m)z^j\)
has triple bounded by \((t,v,w)\). By (3) the corresponding
adjacent pair is bounded by
\[
 \left(\lambda v+3(v-t)/\eta,\ \lambda w+3(w-v)/\eta\right).
\]
For the actual half \(H_m\), use
\(V_m=(H_m-e^{I_m})e^{-I_m}\). The difference vanishes through
degree \(K\). The exponential tail beyond \(K\) is bounded by
\[
 e^t(1,v,w+v^2)-\sum_{j=0}^K (1,j,j^2)M_j R^j,                   \tag{9}
\]
since \(e^T\) majorizes \(e^{I_m}\) and agrees with \(M\)
through \(K\). Add the polynomial tail to (9), obtaining
\((a,b,c)\). Multiplication by \(e^{-I_m}\) gives the bound
\[
 e^t(a,b+va,c+2vb+(w+v^2)a)
\]
for \(V_m\). Apply \(\mathcal L\) to this triple for the log
correction and to the light nonconstant part when present.
All required mass bounds are strictly below one.

For \(A<60\) bound the actual polynomial tails of both integer
orders directly by
\(\binom mk f_{m,j}^P\exp(-kJ_p(x,k,m))\), taking the half
weight at a midpoint. Use \(j=m-k\) from \(K+1\) on an active
half and \(x=s,\ j=k\) from one on a light half. Take the
componentwise maximum of the two order triples.
For \(A\ge60\) put \(k_0=\max(K+1,10)\le A/2\).
Use \(Z_k^k/k!\) before \(k_0\) in the active tail, then the
geometric ratio \(R\) times the maximum of \(e Z_{k_0}/k_0\)
and (5). For a light half use the two bounds following (7),
the first through six and the second from seven with \(k/m\le1/2\).

Add the correction triples once for the individual logs and
twice for their differences. At \(P=0\) double the active
bounds and take the maximum of **each component** over all boxes
of \(X\) for the order interval. This allows different \(X\) in
the two orientations. Test (8) with \(n\) replaced by \(A\).

## All larger orders

Take \(A=B=n\ge5000,\ x=y=X\). The scalar bounds are
\[
 \lambda=1/n,\quad D/n<19/1000,\quad
 WD/\eta<q=77/1000,\qquad WD/\eta<1/20\quad(W\ge18).
\]
For the last three tests the ratios decrease in \(n\) by (1)–(2).
Use \(n=5000\), bounding \(D\) at the left endpoint and \(W\)
at the right on intervals of length \(1/10\) from \(s\) to 168.
The threshold \(W=18\) is a partition point.
For the first test use \(X\le168\) in (2). Set
\[
 K=1+\lfloor 3\eta/(5W)\rfloor,\quad
 r_i=28/25,\qquad r_o=11/5.
\]
Then \(u\le3/10,\ K<n/2,\ K\ge18\), and \(K\ge160\) if
\(W\le18\). Also \(D/K\le5q/3\), with \(q\) replaceable by
\(1/20\) when \(W\ge18\).

At the tail endpoint \(K\), the second derivative of
\(\log Y_m(t)\) on \([0,K]\) is bounded above by
\(W/(n-K-1/2)\) by the same centered estimate as in (3).
Summing second differences and using \(Y_m(0)=1,\ Y_m(1)=B_m\)
gives \(eY_m(K)^{1/K}/K\le (eD/K)e^{3/8}\), since
\(n-K-1/2\ge4\eta/5\). Both this bound and (5) are below
\(13/25\). This gives an active geometric tail from \(K+1\).

For the head, (4) gives coefficientwise bounds with
\(h'=10h/7\) and \(Y=h'C\):
\[
 U_1\preceq1+YU_1,\qquad
 U_2\preceq1+(10/7)(U_1-1)+YU_2,\qquad
 U_2\preceq\Phi(Y)=\frac{1+3Y/7}{(1-Y)^2}.
\]
Thus \(C\) is majorized through \(K\) by the solution
\(C^*=Dz\Phi(h'C^*)\) with zero constant term, by induction.
For \((r,y_*)=(r_i,2/25),(r_o,11/50)\) one has
\(h'Dr\Phi(y_*)\le(5q/7)r\Phi(y_*)<y_*\).
Iteration from zero then gives convergence and \(h'C^*(r)\le y_*\).
Since the linear coefficient of \(C\) is \(D\),
\[
 T(r)\le Dr(1+\Phi(y_*))/2,\qquad
 T(r_i)<5D/4,\qquad T(r_o)<77D/25 .
\]
At the inner radius the increasing function
\(y\Phi'(y)/\Phi(y)=3y/(7+3y)+2y/(1-y)\) is less than one
through \(2/25\). Implicit differentiation gives
\[
 C(r_i)\le\mathcal E C(r_i)
 \le\frac{Dr_i\Phi(2/25)}{1-(2/25)\Phi'(2/25)/\Phi(2/25)}
 <9D/5.
\]
The strict scalar tests also hold in a neighborhood, justifying
differentiation there. By (3) the two adjacent head bounds are
each at most \(3(9D/5)/n\), using \(1+13n/(7\eta)<3\).

Bound the mass of \(V_m\) at \(r_i\) by
\[
 (r_i/r_o)^{K+1}e^{(433/100)D}
 +\frac{(13r_i/25)^{K+1}}{1-13r_i/25}e^{5D/4}.                   \tag{10}
\]
Here the first term uses the outer radius for the exponential
tail and the second uses the actual polynomial tail.
Substitute \(D\le5qK/3\) for \(K\ge160\) in the first range
and \(D\le K/12\) for \(K\ge18\) in the second. Both geometric
bases are below one in each range. The log mass bound is
less than \(3/1000\) after applying \(\mathcal L\).
At \(R\) use the multipliers \(1,8,230\) for the three norms,
by maximizing \(t^j e^{-t\log(r_i/R)}\) for \(j=1,2\).

Finally the sum of \(D/n\) over active orientations is at most
\(38/1000\). The checker adds two log correction bounds and
the light log bound from (7) at \(A=5000\), valid for every
larger \(A\). It doubles these errors for adjacent differences,
and verifies (8) with the individual norms divided by \(n\).
This exhausts the starting orders.

The positive real ray has no roots. On the negative real ray
the even moment is strictly positive by integration of an even
power against independent unit exponential variables, since
the monomials differ. Conjugation covers the lower half-plane.
Coprimality over the complex numbers gives a rational Bézout
identity for the integer polynomials and hence coprimality over
every characteristic-zero field.

## Strict interlacing on the compactified family

**Theorem.** Fix \(n\ge14,\ 0\le P\le4\) with at most one private
side. Allow countably many shared integer rows, and multiply the
endpoint-normalized coefficients in both orders by
\(\exp(-\tau k(m-k)/(2m))\) for the same \(\tau\ge0\). Suppose
\[
 10-5P/2\ \le\ S+\tau\ \le\ 12 .
\]
Then the two polynomials have simple roots whose arguments strictly
interlace in \((0,2\pi)\), starting and ending with order \(n+1\).
This includes the [compactified arrays (9)](MULTIVARIATE_FIXED_TERMINAL_COMPACTIFICATION.md#exact-compactified-data)
in this range for every allowed signed center displacement, since
positive rescaling has no effect on the arguments.

First take finitely many shared rows. In the proof of (8) add
\(\tau\) to both \(S\) and \(X\). The upper bound on the resulting
\(X\) is still 168 by \(S(S+2)+\tau\le168\). The estimates use
only this upper bound and the stated lower bound, even if the total
including \(P\) reaches or exceeds twelve. In (1) the Gaussian pays
exactly its baseline \((1-w)\tau/2\) per index. Its loss in (2) is
\(\tau/(2m^2)\). It contributes \(\tau/m\) to the second index
derivative in (3), with mixed derivative \(-\tau/m^2\), and nothing
to the higher derivatives. Thus \(W\) with the added \(\tau\)
suffices. For the endpoint maximum the Gaussian adds
\(\tau t/(2m)\) to the increasing logarithmic derivative
\(t(\log(Y_m(t))/t)'\). Equations (5)–(7) include the Gaussian
loss through (1). This proves (8) with precisely the same bounds.

For infinitely many shared rows, retain a finite initial segment
and add the omitted shared curvature to \(\tau\). The coefficients
converge as the segment grows. Indeed the log loss per shared row
at fixed order is bounded by \(m d^2/(8\ell)\) from the upper
chord curvature \(d^2/\ell\), and \(\sum d^2/\ell\le S(S+2)\).
The extra Gaussian strength tends to zero. Since each half has
constant term one, each coefficient of its formal log converges,
as does each coefficient of the adjacent log difference. The
bounds for the five norms in (8) are uniform at fixed \(n,P\).
Pass first to any finite partial sums of the absolute norms, then
to the full sums. The limiting logs thus converge on the closed
disk of radius \(R\) and exponentiate to the limiting halves by
the formal identity and continuity. The same strict margins in
(8) hold. This step avoids inferring strict separation just from
a limit of disjoint root sets.

To see the angular order, for each real \(\theta\) solve
\(m u=\Re J_m(u,\theta)\) on \([-\log R,\log R]\). The endpoint
signs and strict increase of the difference follow from the first
two tests in (8), so there is a unique \(u_m(\theta)\).
Along this curve put
\[
 b_m(\theta)=m\theta-\Im J_m(u_m(\theta),\theta).
\]
The holomorphic function \(m(u+i\theta)-J_m(u,\theta)\) has
derivative \(v=m-\partial_u J_m\) with positive real part.
Implicit differentiation along its zero real part gives
\(b_m'=|v|^2/\Re v>0\). The phases at zero and \(\pi\) are
zero and \(m\pi\), since the logs are real on the real diameter.
The angular comparison proving (8)'s consequence applies at
every pair of these modulus solutions. It gives
\[
 0<b_{n+1}(\theta)-b_n(\theta)<2\theta\quad(0<\theta<\pi).
\]
By conjugation the phase difference stays strictly between zero
and \(2\pi\) throughout \((0,2\pi)\), taking the value \(\pi\)
at \(\pi\). Each \(b_m\) runs from zero to \(2m\pi\).
The roots correspond exactly to crossings of odd multiples of
\(\pi\), and \(v\ne0\) gives simplicity. At the \(j\)-th crossing
for \(n\), the phase for \(n+1\) lies strictly between its \(j\)-th
and \((j+1)\)-st crossing levels. This proves interlacing.

## A limitation of the absolute norm test

For a fully shared ordinary profile put
\(D_0=\sum_i |d_i|\log(\max(a_i,b_i)/\min(a_i,b_i))\).
At any \(n\ge3\), the first test in (8) at **any** \(R>1\)
requires
\[
                         D_0>2\log(2e).
\]
Indeed the linear coefficients of the two logs are the oriented
first coefficients \(B_n^+,B_n^-\). Their product divided by \(n^2\)
is a product over shared rows of factors
\[
 \prod_{j=1}^{d}\frac{n\ell+j}{n(\ell+d)-j+1}
 \ \ge\ \left(\frac{\ell}{\ell+d}\right)^d ,
 \qquad d=|d_i|,\quad \ell=\min(a_i,b_i).
\]
Thus \(M_*/n\ge2R e^{-D_0/2}\), whereas
\(\log R/R\le1/e\). In particular (8) cannot cover \(S\le2\).
In that case \(r=d/\ell\le2\), since \(d>2\ell\) would give
\(d\ge3\) and \(d^2/(\ell+d)>2d/3\ge2\). The ratio of a row's
contribution to \(D_0\) to its contribution to \(S\) is
\((1+r)\log(1+r)/r\), increasing by \(\log(1+r)<r\).
Consequently \(D_0\le3\log3<2\log(2e)\), where the last
inequality follows from \(e>8/3\).
A uniform argument using these halves must change the absolute
mass estimate or use a separate comparison in this region.

## Replay and scope

Run the [scalar checker](verify_multivariate_weighted_curvature_ten.py)
from the repository root with CPython 3.12.3 and python-flint 0.9.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_weighted_curvature_ten.py
~~~

The internal replay passed the uniform scalar tests and
\(2852,3220,3680,4600,5520\) boxes in order of increasing \(P\).
Arb ball arithmetic encloses the finite polynomial operations,
logarithms and exponentials. The cutoff selection uses a midpoint
only to choose an integer, followed by exact admissibility checks.
For example \(T_2=D^2((1-h)^{-2}-1)/2\) directly from \(M_2\),
in agreement with the single two-vertex edge and (4).

The [residual implication](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
still requires uniform control at smaller shared curvature for
\(0\le P\le3\). The compactified interlacing theorem covers all
signed center shifts in its range. Below the threshold the original
problem needs only the physical shift of the two factorial arrays.
