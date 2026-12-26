# Arbitrary shared rows at private degree three

Let \(a,b\) be distinct nonnegative integer exponent columns in any
finite dimension. Discard equal rows and orient so that \(a_i>0\)
in all remaining rows. A private row is \((e_i,0)\), and a shared
row has \(a_ib_i>0\). Put
\[
 P=\sum_{\rm private}e_i,\qquad d_i=b_i-a_i,\qquad
 S=\sum_{\rm shared}d_i^2/\max(a_i,b_i),\qquad
 Q_m(z)=\sum_{k=0}^m\binom mk\prod_i(ma_i+kd_i)!\,z^k.
\]

**Theorem.** For \(P=3\), the roots of \(Q_n,Q_{n+1}\) have
disjoint arguments at every \(n\ge1\). This allows independent
positive rescalings. It gives coprimality over every
characteristic-zero field by a rational Bézout identity.

There is also a quantitative statement. For \(n\ge14,\ P=3\),
allow countably many shared rows and a common Gaussian strength
\(\tau\ge0\), as in the
[compactified arrays (9)](MULTIVARIATE_FIXED_TERMINAL_COMPACTIFICATION.md#exact-compactified-data).
If \(S+\tau\le5/2\), the endpoint-normalized polynomials have simple
roots with strictly interlacing arguments in \((0,2\pi)\), beginning
and ending with order \(n+1\). With \(N=n+1\), the circular distance
between any two arguments from different orders is at least
\(\pi/(10000N^2)\). For an ordinary pair in this range, set
\(\rho_j(a)=(\prod_i(ja_i)!)^{1/j}\). For every \(u,v\in\mathbb C\),
some \(j\in\{n,N\}\) satisfies
\[
 \left|\Lambda((uX^a+vX^b)^j)\right|\ge
 \frac{(|u|\rho_j(a)+|v|\rho_j(b))^j}{20000 N^2\,8^N}.              \tag{1}
\]
This lower bound can seed [induction on support](SFC_LARGE_MONOMIAL_ADJUNCTION.md).

[Edo and van den Essen, Theorem 3.2 and Proposition 3.5](https://arxiv.org/pdf/1304.3956)
give the two-variable coprimality reduction and the templates
\((a,0),(0,1)\) and \((a,0),(a,1)\).
[Filaseta and Rocks, Theorem 1.1](https://people.math.sc.edu/filaseta/papers/ColloquiumMathPaper2016.pdf)
give a density bound for irreducibility on a single-power template.
Here the shared exponents and the dimension are unrestricted.

The [weighted curvature theorem](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md)
covers ordinary \(S\ge5/2\). The [small terminals](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md)
cover \(n<14\). We prove the quantitative statement on the entire
remaining band including its endpoints. At low orders we keep the
private coefficients exactly and estimate the effect of the shared
rows by finite differences. At large orders we control the
exponential tail by its first omitted coefficient using a positive
convolution. Both comparisons use the relation between the two orders.

## A phase test at the lower roots

Start with finitely many rows. Use the positive normalization
\[
 c_{m,k}=\binom mk e^{-\tau k(m-k)/(2m)}
 \prod_i \frac{\Gamma(1+ma_i+kd_i)}
 {\Gamma(1+ma_i)^{1-k/m}\Gamma(1+mb_i)^{k/m}},
\]
with Gamma interpolation of the binomial at real orders and indices.
At integer \(m=n,N\) split as \(H_m^+(z)+z^mH_m^-(1/z)\),
using half the middle coefficient for each half in even degree.
Call the half from \(a\) active and the other light.

Let \(R\in(1,1.14]\). Use absolute coefficient norms at \(R\).
For a log series with coefficients \(l_j\), take the three sums
with terms \(|l_j|R^j\) times
\[
                  1,\quad j,\quad j\min(j,B)
\]
respectively. Let \(M,F,G\) bound the sums over the two logs in
either order. For the adjacent differences of the logs use weights
\(1,\min(j,B)\) and denote the combined bounds by \(A,E\).
We use \(B=\infty\), or \(B=(n+F_0)/\pi\) for a bound
\(F\le F_0\le 3n/10\). The tests are
\[
 M<n\log R,\quad F\le3n/10,\qquad
 E+G\frac{\log R+A}{n-F}<999/1000 .                              \tag{2}
\]
The estimates below construct logs on the disk with zero constant
term, so the halves are nonvanishing there.

As in the [angular comparison](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#strict-interlacing-on-the-compactified-family)
solve \(m u_m=\Re J_m(u_m,\theta)\), where
\[
 J_m(u,\theta)=\log H_m^+(e^{u+i\theta})-
                  \log H_m^-(e^{-u-i\theta}).
\]
The first two tests give a unique solution with
\(|u_m|<\log R\) for each angle. The phase
\(b_m=m\theta-\Im J_m(u_m,\theta)\) has
\[
 0<b_m'=\frac{|m-\partial_u J_m|^2}{\Re(m-\partial_u J_m)}
 \le (m+F)^2/(m-F)<5m/2 .
\]
It goes from zero to \(2m\pi\), with simple roots of the polynomial
at the odd multiples of \(\pi\). These \(m\) roots exhaust the degree.
The radius difference is bounded by \((\log R+A)/(n-F)\).

At a lower root of argument \(0<\theta\le\pi\),
\(\pi\le b_n(\theta)\le(n+F)\theta\). Thus
\(|\sin(j\theta)|\le\theta\min(j,B)\) even for the finite choice of
\(B\). Apply this to the log difference at a common radius and to
the log-radius derivative during the radius change. By (2),
\[
 \theta/1000 \le b_N(\theta)-b_n(\theta)
                    \le (2-1/1000)\theta .
\]
Hence the upper phase lies strictly between the two neighboring
odd multiples, at distance at least \(\theta/1000\) from each.
Conjugation supplies the other half. This proves interlacing.
Since \(\theta\ge2\pi/(5n)\), division by \(5N/2\) gives the
claimed lower bound on cross-order distances. Within either order
the circular spacing is at least \(4\pi/(5m)\), by periodicity of
the phase increment and the derivative bound.

For (1) assume \(uv\ne0\). In degree \(m\) the normalized variable is
\(z_m=v\rho_m(b)/(u\rho_m(a))\), of common argument for both orders.
In at least one order every root argument is at distance
\(\ge\pi/(20000N^2)\) from this ray. Order these distances increasingly.
For \(i\ge2\) the \(i\)-th is at least \(2\pi(i-1)/(5m)\)
by packing in the centered arc. A root \(\xi\) at distance \(\alpha\)
in argument satisfies
\[
 \frac{|z_m-\xi|}{1+|z_m|}
 \ge\min(1,|\xi|)\sin(\alpha/2)\ge R^{-1}\alpha/\pi .
\]
Multiply for the monic normalized polynomial. The factors after
the first contribute, apart from \(R^{-1}\) per root,
\((2/(5m))^{m-1}(m-1)!\ge 7^{-m}\) by \(m!\ge(m/e)^m\).
Since \(7R<8\), restoring the endpoint factors proves (1).
The cases \(uv=0\) follow directly.

## Orders 14 through 79

Keep the private rows exactly, using the three partitions of three.
Also keep any increasing shared row with \(d_i>a_i\). There is at
most one, and it belongs to
\[
                       (1,3),\quad (1,4),\quad (2,5),\quad (3,7).
\]
Indeed \(d_i^2/b_i>d_i/2\) for such a row.
The gap is at most four, and checking \(1\le a_i<d_i\le4\)
gives the list. Each costs at least \(4/3\).
Every decreasing row has \(|d_i|/a_i\le3/4\), since a larger
ratio would give a gap of at least four and cost \(>3\).

For just the remaining shared rows set
\[
 X=\tau+\sum d_i^2/a_i,\quad S'=\tau+\sum d_i^2/\max(a_i,b_i).
\]
Then \(X\le2S'\). For no exceptional row and for the four listed
rows respectively, the replay uses the upper bounds
\(5,5/2,1/2,3/2,1/2\) on \(X\), by subtracting the exceptional cost
from \(5/2\) and doubling. In a box \(x\le X\le y\), put
\(p=\min(1,y)\), \(q=\min(3/4,y)\). The positive and negative
relative gaps are bounded in magnitude by \(p,q\) respectively,
and \(1/a_i\le p\), since the gaps are nonzero integers.

Let \(c_k^0\) denote the half coefficients of the kept rows alone,
including the binomial and the midpoint convention. Write \(A_m(t)\)
for the remaining shared product in the active orientation, including
the Gaussian. At the light end the corresponding product at distance
\(k\) belongs to
\[
 [\exp(-z y/(1-q)),\ \exp(-z x/(1+\min(1,x)))],\qquad
                  z=k(1-k/m)/2.                                \tag{3}
\]
The lower bound follows from the Gamma chord upper curvature
\(d_i^2/\min(a_i,b_i)\) for the log divided by \(m\).
For the upper bound use the shared loss \(z S'\) from the
[oriented chord proof](MULTIVARIATE_ORIENTED_ENDPOINT_PRODUCT_CRITERION.md#retaining-every-shared-row-improves-the-bounds),
since \(S'\ge X/(1+\min(1,X))\).

In the active orientation set \(t_m=A_m(1)\). Then
\[
 t_m\le Q=\exp\left[-\frac{(1-1/n)x(1-p/(2n))}
                              {2(1+(1+1/n)p/3)}\right],\qquad
 |\log(t_N/t_n)|\le11y/(10n^2).                                 \tag{4}
\]
For the first bound the [Gamma chord integral](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient)
uses \(f(v)=1/v-1/(2mv^2)\), with \(v=a_i+d_i U\),
\(\mathbb E U=(1+1/m)/3\). Jensen gives \(f(\mathbb E v)\).
Since \(\mathbb E v\le a_i(1+(1+1/m)p/3)\) and \(f\) decreases,
this is at least \((1-p/(2m))/(a_i(1+(1+1/m)p/3))\).
The Gaussian has the same baseline bound. The second inequality
is the shared log-derivative estimate in that proof, including
the Gaussian contribution \(\tau/(2m^2)\).

### Finite differences of the shared product

Write \(\nu_j=\Delta^j\log A_m(0)\), with \(\Delta\) the unit
forward difference. For \(2\le j\le d=\lfloor m/2\rfloor\) use
\[
 \begin{split}
 v=\frac{x}{m+p+3p/5}
 &\le\nu_2\le w=\frac ym\left(1+\frac q{m-2q}\right),\\
 |\nu_j|&\le u_j=\frac{(j-2)!y}{m}
 \max\left\{(p/m)^{j-2},
       (q/(m-jq))^{j-2}\frac{m}{m-jq}\right\}\qquad(j\ge3).
 \end{split}                                                     \tag{5}
\]
For the second derivative use
\(1/(z+3/5)\le\psi_1(1+z)\le1/z\) for \(z\ge3\),
from the same Gamma integral bounds \(1/z-1/(2z^2)\) and \(1/z\).
Integrate on the unit square with argument \(z=ma_i+d_i t\),
where \(t\) is the sum of the two coordinates. For the lower bound
use Jensen with \(\mathbb E t=1\) and \(1/a_i\le p\). For the
upper bound use \(m/(m-qt)\le1+qt/(m-2q)\). The Gaussian contributes
\(\tau/m\). The higher bounds follow by integrating on the unit
\(j\)-cube and using the [polygamma estimate](MULTIVARIATE_ONE_PRIVATE_CANCELLED_GAMMA_BUDGET.md#cancellation-and-the-derivative-bounds)
with denominator at least \(ma_i\) for increasing arguments and
\((m-jq)a_i\) for decreasing ones.

Set \(\beta=(v+w)/2,\ u_2=(w-v)/2\) and
\[
 D_k=A_m(k)t_m^{-k}e^{-\beta\binom k2},\qquad
 V_k=\exp\left(\sum_{j=2}^k\binom kj u_j\right).
\]
Then \(D_0=D_1=1\) and
\[
                    |\Delta^j D_0|\le \Delta^j V_0=:w_j
                           \qquad(2\le j\le d).                 \tag{6}
\]
Indeed expand the exponential of the Newton series of \(\log D_k\)
as a product over subsets of the \(k\) labels, with each factor
written as one plus the exponential minus one. The forward
difference on \(j\) labels retains precisely the collections of
subsets covering all the labels, by inclusion-exclusion. Each
subset weight is bounded in absolute value by \(e^{u_i}-1\)
at size \(i\), giving (6). The collections need not be connected.


### Enclosing the Euler derivatives

Absorb the radius into the coefficients, using a variable \(z\)
on the unit disk. At the active end take
\[
 C_k=c_k^0(RQ)^k e^{\beta\binom k2},\qquad \widehat C_k=C_kD_k.
\]
Thus the actual half at \(Rz\) equals \(\widehat C(\sigma_m z)\)
with \(\sigma_m=t_m/Q\le1\). At the light end take \(C_k,U_k\)
equal to the midpoint and half-width of (3) times \(c_k^0 R^k\),
and \(\widehat C\) the actual half at radius \(R\), with \(\sigma_m=1\).

Write \(|p|\) for the polynomial of absolute coefficients, and
\(\mathcal E=z\partial_z\). Take the first 64 terms of the formal
inverse of \(C\) as \(J\), including the constant. Form
\[
 a=|CJ-1|,\quad g=(\mathcal EC)J,\qquad
 P_* = a+
 \begin{cases}
 \sum_{j=2}^d w_j |z^j C^{(j)}J/j!|&\text{active},\\
 U|J|&\text{light}.
 \end{cases}
\]
By Newton expansion of \(D_k\) and (6),
\(|\widehat C J-1|\preceq P_*\) coefficientwise. The replay verifies
\(a(1),P_*(1)<1\), so all three factors are zero-free.
The absolute coefficient norm at one of
\(\mathcal E\log\widehat C-g\) is at most
\[
 \delta=\frac{|g|(1)a(1)+a'(1)}{1-a(1)}
                  +\frac{P_*'(1)}{1-P_*(1)} .
\]
Indeed \(\mathcal E\log C=g/(CJ)\). Add the log derivatives of
\(\widehat C J\) and \(1/(CJ)\) to obtain the desired derivative.

For \(M,F,G\) sum absolute coefficients of \(g\) at \(k\ge1\)
with weights \(1/k,1,\min(k,B)\), and add respectively
\(\delta,\delta,B\delta\). Take the larger bound over the orders
for each half, then sum the two halves. For \(A,E\) use
\[
 |g_N-g_n|+\frac{11y}{10n^2}\mathcal E|g_N|
\]
with weights \(1/k,\min(k,B)/k\), omitting the second term for
the light half. Add \(\delta_n+\delta_N\) for each half in both
bounds. This works since substitution of \(\sigma_m z\) contracts
the norm and \(|\sigma_N^k-\sigma_n^k|\le 11ky/(10n^2)\) by (4).

For each \(14\le n<80\) use \(F_0=\max(4,n/5)\) and
\(R=(b-2\min(x,3))/100\), where \(b=114\) below 16,
113 from 16 through 21 and 111 thereafter. Start with intervals
of width \(1/4\) from zero to the indicated upper bounds on \(X\).
Bisect any inconclusive interval up to depth seven. The checker
verifies (2) on every resulting closed box.

## Orders from 80 onwards

Include **all** shared rows in \(X,S'\) again. The largest positive
relative gap is at most three, hence \(X\le4S'\le10\).
Also \(S'\ge X/(1+\sqrt X)\) since \(d_i/a_i\le\sqrt X\).
For \(a\le n\le b,\ x\le X\le y\), set
\[
 C_t=(1+\tfrac12\log t)/t,\quad
 D=(b+1)\exp\left(3(C_a-1)-
 \frac{(1-1/a)x(1-1/(2a))}{2(1+(1+1/a)\sqrt x/3)}\right),
 \quad\eta=a-3/2,\quad h=(2+y)/(2\eta).
\]
Here \(a,b\) denote order bounds. We have \(c_{m,1}\le D\).
Use the [private first-factor estimate](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient)
and the argument for (4) with \(1/a_i\le1\) and \(d_i/a_i\le\sqrt X\),
then decrease \(X\) to \(x\) by monotonicity of \(X/(1+c\sqrt X)\).
The same source gives \(|\partial_m\log c_{m,1}|\le1/a\) since
\(11+3(1+\tfrac12\log a)+1/(1-1/a)<2a\) at \(a=80\) and the
left side divided by \(a\) decreases. The Gaussian term obeys the
same shared estimate.

Take \(k=K+1<a/2,\ Kh<1/2\), and set
\[
 M_0=1,\quad M_{j+1}=\frac{DM_j}{(j+1)(1-jh)^2},\qquad
 T=[\log M]_{\le K},\quad I_m=[\log H_m^+]_{\le K}.
\]
Through degree \(k\), the model log has nonnegative coefficients
and dominates the actual log in absolute value. Thus \(c_{m,k}\le M_k\).
For \(j\le K\) and \(u=(K-1)h\),
\[
 |[z^j]\partial_m I_m|\le
 \left(\frac ja+\frac{j-1}{\eta}\frac{1+u}{1-u}\right)T_j .       \tag{7}
\]
These are the [positive logarithm majorant](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-positive-logarithm-majorant)
and its derivative bound, applied through \(k\) and \(K\)
respectively. The proof uses \(W=2+X\) and
\(L=\max(1,\max_i |d_i|/a_i)\le W/2\), valid down to \(X=0\).
The Gaussian adds only \(\tau/m\) to the second index derivative,
with order derivative \(-\tau/m^2\), covered by \(X\).

For every active coefficient from \(k\) to the midpoint,
\[
 c_{m,j}\le q^j/\sqrt{6k},\quad
 q=\max\left(\frac{eD}{k(\prod_{l=0}^{k-1}(1-lh)^2)^{1/k}},
       \frac{\exp(2C_{a/2}-x/(4(1+\sqrt x)))}2\right).          \tag{8}
\]
Use the [endpoint maximum](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#tails-and-the-phase-test)
of \(e(c_{m,t}\Gamma(1+t))^{1/t}/t\) on \([k,m/2]\).
The Gaussian adds an increasing affine term to its logarithm,
preserving the increasing log-radius derivative. The first
endpoint uses \(M_k\), the other uses the midpoint bound with
\(S'\ge x/(1+\sqrt x)\). Finally \(j!\ge\sqrt{2\pi j}(j/e)^j\).

Use \(R=1.09,\ B=\infty\). For a series use the triple of absolute
coefficient norms at \(R\) of the series and its first two Euler
derivatives. A triple \((p,v,w)\) with \(p<1\) gives the bound
\[
 \mathcal L(p,v,w)=
 (p/(1-p),v/(1-p),w/(1-p)+(v/(1-p))^2)
\]
for the log of one plus the series. For the light half use
\[
 c_{m,m-j}\le(j!)^2(e^3/m^2)^j e^{-j(j-1)/(2m)}.
\]
Indeed the private product is at most
\((j!/(m!)^{j/m})^3\), and the falling numerator of the binomial
is bounded by \(m^j e^{-j(j-1)/(2m)}\). The envelope decreases
in \(m\ge2j\). Sum with \(m=80\) through \(j=40\), starting
at one. For \(j\ge41\) take \(m=2j\) and bound by the geometric
series with ratio \(R\exp(1+2C_{40}-1/4+1/160)/4\), including
the radius, using the upper Stirling bound. Apply \(\mathcal L\)
to get the light log triple.

### The bounded range from 80 to 3499

Write \((t,v,w)=(T,\mathcal ET,\mathcal E^2T)(R)\). For the
adjacent differences of the two heads use
\[
 v/a+3(v-t)/\eta,\qquad w/a+3(w-v)/\eta
\]
by (7). For the log correction write
\[
 H_m^+=e^{I_m}(1+V_m),\qquad V_m=(H_m^+-e^{I_m})e^{-I_m}.
\]
The difference in parentheses starts at degree \(k\).
Its triple is at most the sum of the geometric triple from (8)
and the exact model tail triple
\[
 e^t(1,v,w+v^2)-\sum_{j=0}^K M_jR^j(1,j,j^2).
\]
Multiply the sum by the triple \(e^t(1,v,w+v^2)\) using the
Euler product rule and apply \(\mathcal L\) to bound the correction.
Add the light log triple and use twice the resulting errors for
the adjacent differences. This is the same [tail subtraction](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#tails-and-the-phase-test)
with a different coefficient bound.

Starting at \(a=80\), take \(b=a\) below 110 and otherwise
\(b=\min(3499,a+\lfloor a/16\rfloor)\), continuing at \(b+1\).
Divide \([0,10]\) into intervals of width \(1/8\) for \(a<200\)
and \(1/4\) thereafter. Choose \(K\) near
\(\min(\lfloor .45/h\rfloor,11+\lfloor8D\rfloor)\), checking its
required inequalities separately. The replay verifies (2) at the
lower order bound \(a\) throughout.

### A convolution bound for every order from 3500

Set \(a=b=n,\ x=y=X,\ r=1.11\). We have
\[
 h\le .002,\quad D/n\le .051,\quad hD\le .053 .
\]
For the last two bounds use the 1000 hundredths of \([0,10]\)
at 3500, taking the left endpoint for \(D\) and right for \(h\).
Both bounds decrease thereafter by the formulas for \(D/n\)
and \(nh\). Take \(K=\lfloor .4/h\rfloor\). Thus \(k\ge200\),
\(k<n/2\) by \(h\ge1/\eta\), \(hk\le .402\), and \(D/k\le .1325\).

With \(h'=5h/3\), the [two recurrences (4)](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-positive-logarithm-majorant)
for \(C=\mathcal E T\) give
\[
 U_1\preceq1+h' C U_1,\qquad
 U_2\preceq1+\tfrac53(U_1-1)+h'C U_2
\]
through degree \(K-1\), by \(1/(1-jh)\le5/3\).
Thus \(C=DzU_2\) through degree \(K\) is majorized by the
nonnegative solution \(C^*=Dz\Phi(h'C^*)\), where
\(\Phi(y)=(1+2y/3)/(1-y)^2\). Iterate from zero. At \(y=.155\),
\(rh'D\Phi(y)<y\), so the series converges at \(r\) with
\(h'C^*(r)\le y\). Its elasticity factor
\[
 e_*=\frac{y\Phi'(y)}{\Phi(y)}
       =\frac{2y}{3+2y}+\frac{2y}{1-y}
\]
is increasing and below one there. Implicit differentiation
(or differentiation of the iterates) yields, **at \(r\)**,
\[
 v\le rD\Phi(y)\le1.72D,\qquad
 w\le rD\Phi(y)/(1-e_*)\le3.2D,\qquad
 t\le(rD+v)/2\le1.42D .
\]
Both adjacent head bounds are at most \(3.4\cdot3.2D/n\)
by (7), since \((1+u)/(1-u)\le7/3\).

In (8), \(rq\le .65\). For the first endpoint use the left
Riemann sum for the increasing function \(-\log(1-t)\),
\[
 -\frac1k\sum_{j<k}\log(1-jh)
 \le 1+(1-z)\log(1-z)/z,\qquad z=.402\ge kh
\]
and \(D/k\le .1325\). For the second drop the shared loss.

The main issue is the tail of \(e^T\). Set
\(b_j=r^j[z^j]e^T,\ a_j=M_jr^j,\ c_i=iT_ir^i\).
Then \(b_j=a_j\) through \(K\), and \(b_k\le a_k\) by positivity
of the next log coefficient. We claim
\[
                 \sum_{l=j}^K a_l\le5e^t a_j \qquad(0\le j\le K).
\]
If \(a_j\ge1\) use the total sum of the \(b_l\). Otherwise
\((rD)^j/j!\le a_j<1\) and AM–GM gives \(j+1>2rD\).
For \(j\le l<K\), the ratio \(rD/((l+1)(1-lh)^2)\) is at
most .8. Indeed at \(z=(l+1)h\le .2\) use \(1/(2\cdot .8^2)\).
For \(.2\le z\le .402\) use \(.053r/(z(1-z)^2)\), maximal at
one of the two ends. Sum the geometric bound.

Write \(L_*=\sum_{j\ge k}b_j\). The identity
\(\mathcal E e^T=(\mathcal E T)e^T\) now gives
\[
 k L_*\le v L_*+\sum_{i=1}^K c_i\sum_{j=k-i}^K a_j
          \le v L_*+5e^t k a_k ,
\]
using \(\sum_i c_i a_{k-i}=k b_k\).
The first endpoint calculation in (8) gives \(a_k\le .65^k\).
This controls the **entire** exponential tail at the same radius.
Consequently the norm of \(V_m\) at \(r\) is at most
\[
 \frac{5(.65 e^{2\cdot1.42\cdot .1325})^k}{1-1.72\cdot .1325}
 +\frac{(.65 e^{1.42\cdot .1325})^k}{.35}.
\]
Both bases are below one. At \(k=200\) the bound already gives
log correction mass below \(1/5000\). At \(R=1.09\) the correction
triple is bounded by \((1,21,1700)/5000\), by maximizing
\(j^l(R/r)^j\) for \(l=1,2\). Add the light triple and twice
the respective errors for adjacent differences. The last scalar
test in the checker is (2) divided through by order in the first
two tests and in numerator and denominator of the \(G/(n-F)\)
factor, using \(D/n\le .051\) and \(1/n\le1/3500\).

## Limits and replay

For countably many rows truncate the shared list and add the
omitted shared curvature to \(\tau\). At fixed order the arrays
converge coefficientwise by the
[compactification](MULTIVARIATE_FIXED_TERMINAL_COMPACTIFICATION.md#exact-compactified-data).
The formal log coefficients therefore converge. At a fixed \(n\)
pass to a subsequence in one of the finitely many certified boxes
with a common radius (or use the uniform bounds above 3499).
Each finite partial norm is bounded by the same upper bounds.
Taking increasing sums gives (2) with the certified margins.
The convergent log series exponentiate to the limiting halves,
so the phase proof still applies.

The internal interval replay uses
[verify_multivariate_private_three.py](verify_multivariate_private_three.py)
and the series and norm routines in
[verify_multivariate_weighted_curvature_ten.py](verify_multivariate_weighted_curvature_ten.py).
From the repository root run

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_three.py
~~~

With CPython 3.12.3 and python-flint 0.9.0 the checks pass on
7,947 short boxes, 5,040 middle boxes and the uniform large-order
inequalities. The boxes cover real intervals. The terminal and
weighted curvature results used outside the quantitative band
have their own proof sources and replays.
