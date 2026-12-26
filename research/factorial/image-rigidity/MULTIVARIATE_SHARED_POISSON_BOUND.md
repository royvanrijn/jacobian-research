# Fully shared binomials by a Poisson bound for the signed factor

Let \(a,b\) be distinct nonnegative integer exponent columns in any
finite dimension. Discard equal rows and assume that both entries of
every remaining row are positive. Write
\[
 d_i=b_i-a_i,\quad D_i=|d_i|,\quad
 S_i=\frac{D_i^2}{\max(a_i,b_i)},\quad S=\sum_i S_i,\qquad
 Q_m(z)=\sum_{k=0}^m\binom mk \prod_i(ma_i+kd_i)!\,z^k.
\]

**Theorem.** The roots of \(Q_n,Q_{n+1}\) have disjoint arguments
for \(n\le13\) and in the following ranges.

| Starting order \(n\) | Sufficient \(S\) |
| --- | --- |
| \(14\le n<90\) | \(7\) or more |
| \(90\le n<240\) | \(27/4\) or more |
| \(n\ge240\) | \(13/2\) or more |

In particular \(S\ge7\) suffices for every starting order. This
allows arbitrary total degrees. The assertion survives separate
positive scalings of the variables in the two polynomials. By the
Euclidean algorithm there is a rational Bézout identity for the
original pair. This proves the two-moment assertion on these supports
over every characteristic-zero field.

[Edo and van den Essen, Theorem 3.2 and Proposition 3.5](https://arxiv.org/pdf/1304.3956)
give a bivariate coprimality reduction and special supports with a
private exponent. Here there are no private exponents. The
[previous two-half theorem](MULTIVARIATE_SHARED_LOG_HALVES.md)
gives \(n\le13\) and \(S\ge8\). Write \(s\) for the applicable
threshold above. For \(n\ge14,\ s\le S\le8\) we prove that the roots
are simple and strictly interlace in argument in \((0,2\pi)\), starting
and ending with order \(N=n+1\).

The difficulty is the factor \(1-v\) in the coefficient ratio.
The [color expansion](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md#a-signed-expansion-for-the-fully-shared-case)
groups signed contributions by component count. Here we combine
the subtraction with the other factors **before** expanding the
logarithm recurrence. An estimate for a sum of independent variables
bounds the cost of taking absolute values after this subtraction.
It leaves enough of the factorial decay to estimate the exponential
of a truncated logarithm all the way through the middle degree.

## The two orientations

Use the [two expansions and phase test](MULTIVARIATE_SHARED_LOG_HALVES.md#the-two-expansions).
In each orientation put
\[
 c_{m,k}=\binom mk\prod_i
 \frac{(ma_i+kd_i)!}{(ma_i)!^{1-k/m}(mb_i)!^{k/m}},
 \quad U_m=c_{m,1}/m,\quad X=\sum_i D_i^2/a_i.
\]
Let \(H_m\) denote the half polynomial through \(L=\lfloor m/2\rfloor\)
with a halved central coefficient if \(m\) is even. The normalized
polynomial is \(H_m^+(z)+z^m H_m^-(1/z)\), using opposite orientations.
Here \(s\le X\le S(S+2)\le80\) by the
[directed row bound](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient).
Also \(D_i/\min(a_i,b_i)\le8\), since a larger ratio requires
\(D_i\ge9\) and \(S_i>8\).

For \(14\le n\le49\) use the
[paired disk argument](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md#paired-disks-for-orders-14-through-30).
Only the center coefficients and coverage change. Start at
\(\binom mk\) and multiply by the exact normalized factors of all
rows with \(D_i/(a_i+b_i)>1/2\). These have \(S_i>2D_i/3\), so
\(3\le D_i<12\). Generate all multisets of cost \(c\le8\), identifying
a multiset with its simultaneous reversal by reversing both
polynomials. Reversal maps the root arguments by reflection and
preserves strict alternation. There are 52 representatives.
The remaining strength is in \([\max(0,7-c),8-c]\).
Use these endpoints for \(s',L\) in the rectangle construction there.
The seven common real parameters, the increment bound and the
Rouché test are unchanged since they only estimate the remaining rows.
In particular the test checks the difference of the two linear
angle displacements for each pair of successive proposed roots.
The [disk replay](verify_multivariate_shared_paired_disks.py) covers
all 36 orders. Henceforth \(n\ge50\).

### The absolute series after multiplication

Let \(h=1/m\). The unhalved coefficient ratio is
\[
 (k+1)c_{m,k+1}=mU_m G_h(kh)c_{m,k},\qquad G_h(v)=(1-v)B_h(v).
\]
Here \(B_h\) contains for each row the following slots.

* If \(d_i>0\), take \(1+\delta v\) for
  \(\delta=D_i/(a_i+l h)\), \(1\le l\le D_i\).
* If \(d_i<0\), take \((1-\delta v)^{-1}\) for
  \(\delta=D_i/(a_i-l h)\), \(0\le l<D_i\).

Write \(\widehat G_h(v)=\sum_j|[v^j]G_h|v^j\).
Define \(P_{m,0}=1\) and use the same coefficient ratio with
\(\widehat G_h\) to define \(P_{m,j}\) through \(L\). Thus
\(P_{m,j}\ge c_{m,j}\). With \({\cal E}=z\partial_z\) and
\(T_m=m^{-1}\log\sum c_{m,j}z^j\) formally, the
[logarithm recurrence](MULTIVARIATE_SHARED_LOG_HALVES.md#the-two-expansions) is
\[
 C={\cal E}T_m=zU_m G_h(h{\cal E}+C)1 .
\]
Each degree on the right uses earlier degrees only. Replacing
\(G_h\) by \(\widehat G_h\) majorizes the absolute coefficients
of \(T_m\) by those of \(\widehat T_m=m^{-1}\log\sum P_{m,j}z^j\),
which are nonnegative through \(L\). These calculations use
convergent slot series on the required diagonal \(0,h,\ldots,(L-1)h\).
For \(K<n/2\) set \(T_{m,K}=[T_m]_{\le K}\). We will use
\[
 \left|[z^j]e^{m T_{m,K}}\right|\le P_{m,j}\quad(j\le L),
 \qquad
 |[z^j]T_m|\le\frac{i+j}{mj}\frac{P_{m,i+j}}{P_{m,i}}
 \quad(1\le j,\ i+j\le L).                                    \tag{1}
\]
The second inequality follows by keeping a single term in
\(({\cal E}\widehat T_m)P=m^{-1}{\cal E}P\).

## The Poisson comparison

Work at \(0<v\le1/2\), allowing real \(m\ge50\) in the slots.
In every inverse slot split off \(e^{\delta v}\). The remaining
series has nonnegative coefficients since its log starts at degree
two with nonnegative coefficients. It suffices to bound the absolute
series ratio for \(1-v\) times
\[
             B(v)=e^{\gamma v}\prod_{\rm increasing}(1+\delta v),
\]
where \(\gamma\) sums the inverse slopes. Multiplication by the
discarded series can only decrease this ratio by the triangle
inequality.

Write \(p_j=[u^j]B(u)v^j/B(v)\). This is the law of \(Y\), a Poisson
variable of mean \(\gamma v\) plus independent Bernoulli variables
\(I_f\) with means \(\pi_f=\delta_f v/(1+\delta_f v)\), all independent.
Set
\[
 \lambda=B'(v)/B(v)=\gamma+\sum_f\delta_f(1-\pi_f)\ge S\ge13/2 .
\]
For an increasing row each summand is at least \(D_i/b_i\) since
\(v+h\le1\), and the inverse slopes give their baselines.
The total negative mass after multiplication by \(1-v\), divided by
\(B(v)\), is
\[
                  Z=\sum_{j\ge1}(vp_{j-1}-p_j)_+.
\]
Consequently \(\log(\widehat G_h(v)/G_h(v))\le2Z/(1-v)\).
To bound \(Z\), distinguish one contribution to \(Y\) to get
\[
 j p_j=v\gamma p_{j-1}
       +v\sum_f\delta_f\,\mathbb E[(1-I_f)\mathbf1_{Y=j-1}].
\]
The Poisson part uses its successive probability ratio. For a
Bernoulli slot, changing one to zero multiplies its probability
by \(1/(\delta_f v)\). Rearrange and take positive parts to find
\[
 Z\le \frac{\mathbb E(Y-\lambda)_+}{\lambda}
  +\frac v\lambda\sum_{\rm increasing\ rows}
       \mathbb E\left(\sum_{f\ {\rm in\ row}}\delta_f(I_f-\pi_f)\right)_+ .
                                                                    \tag{2}
\]

For the first term replace each Bernoulli variable by a Poisson
variable of equal mean. This increases the expectation of any
convex function with at most linear growth. Indeed condition on
all other summands and use the secant through 0 and 1, which lies
below the function at every nonnegative integer. Compare the
more general size-bias condition in
[Daly, Theorem 2.2](https://arxiv.org/pdf/1504.06493). Here replacing
one selected Bernoulli by 1 or adding 1 to the Poisson component
increases the sum by at most one, as in that condition.
If \(Y'\) is Poisson of mean \(\lambda v\), thin with probability
\(6/\lambda\) to get \(Z_6\) of mean \(6v\). Its generating function
is \(\exp(6v(z-1))\), and \(\mathbb E[Z_6/6\mid Y']=Y'/\lambda\).
Conditional Jensen therefore gives the upper bound
\[
 \frac{\mathbb E(Z_6-6)_+}{6}
   =v\Pr(Z_6\ge6)-\Pr(Z_6\ge7).
\]

For one increasing row suppress its index and put
\[
 t=D/a,\qquad E=D^2/a-S_i=Dt^2/(1+t).
\]
The centered positive part in (2) is bounded both by
\(\sum_f\delta_f\pi_f(1-\pi_f)\) and by
\(\tfrac12\sqrt{\sum_f\delta_f^2\pi_f(1-\pi_f)}\).
For the second use zero mean, Cauchy–Schwarz and independence.
Both bounds increase with the slopes. Substitute \(\delta_f\le t\),
divide by \(E\), and use \(D\ge t\) in the second.
We have proved the pointwise estimate
\[
\begin{aligned}
 \log(\widehat G_h(v)/G_h(v))&\le A(v)+\sum_{d_i>0} E_i C(v,t_i),\\
 A(v)&=\frac{2}{1-v}\left(v\Pr(Z_6\ge6)-\Pr(Z_6\ge7)\right),\\
 C(v,t)&=\frac{2v}{(13/2)(1-v)}
  \min\left(\frac{(1+t)v}{(1+tv)^2},
            \frac{(1+t)\sqrt v}{2t(1+tv)}\right).
\end{aligned}                                                       \tag{3}
\]
These functions increase in \(v\), by Poisson addition for \(A\)
and direct differentiation for the two alternatives of \(C\).
At zero take the continuous limits. This monotonicity permits
integral upper bounds for all left sums.

## Curvature available for the row costs

Write
\[
 C_b(t)=\int_0^b C(v,t)\,dv,\qquad
 I(t)=\int_0^1\frac{(1-u)^2}{1+tu}\,du,\qquad
 D_b(t)=\frac{b(1-b)}2\frac{2-b-3/50}{3+(1+b)t}.
\]
The [scalar replay](verify_multivariate_shared_poisson.py) proves
\(\int_0^b A(v)\,dv\le .005b\) for \(0\le b\le1/2\) and
\[
\begin{aligned}
 C_b(t)&\le(1-\chi)D_b(t)
 &&(b\le.3,.4,.5\ \text{with }\chi=.80,.65,.30\ \text{respectively}),\\
 C_b(t)+.04 I(t)&\le D_b(t) &&(.10\le b\le.43).
\end{aligned}                                                       \tag{4}
\]
Here and below decimals specify rationals. For the first two average
bounds check just the stated right endpoints, since the integral
averages increase and \(D_b(t)/b\) decreases.
Use 2048 equal right intervals up to \(1/2\) for \(A\).
Split \(0\le t\le8\) into 320 equal closed intervals \([l,r]\).
For \(C_b\) take 256 equal right intervals in \(v\), bounding the
two terms inside the minimum by
\((1+r)v/(1+lv)^2\) and \((1+l)\sqrt v/(2l(1+lv))\), dropping
the second at \(l=0\). For \(I\) use 256 left intervals at \(t=l\).
In the second line of (4), for \(u\le b\le v=u+.01\) use \(C_v\)
and replace the leading \(b\) in \(D_b\) by \(u\), other occurrences
by \(v\) and \(t\) by \(r\).

For an ordinary row let \(\ell(u)\) be its positive log loss per
degree, so that its normalized factor is \(e^{-m\ell(u)}\).
The [directed Jensen estimate](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient)
gives at \(b\le1/2\)
\[
 \ell(b)\ge\frac{b(1-b)}2 S_i+
 E_i\frac{b(1-b)}2\frac{2-b-3/m}{3+(1+b)t_i}
\]
for increasing rows, and the baseline alone for decreasing rows.
Indeed keep the row ratio \(t_i\) in the denominator of the
increasing-row estimate. For these rows the excess over baseline
at \(a\) is also at most \(E_i a I(t_i)\).
The curvature of the log factor per degree is at most
\(D_i^2/(a_i+d_i u)=S_i+E_i(1-u)/(1+t_i u)\). Integrate against
the chord Green kernel, bounded by \(a(1-u)\).

For a decreasing row the excess loss is nondecreasing on
\([1/m,1/2]\). In fact the log curvature minus \(S_i\), denoted by
\(g(u)\), is increasing by the [Gamma integral](MULTIVARIATE_ABSOLUTE_CURVATURE_15.md#exact-derivative-at-a-positive-start).
It is nonnegative for \(u\ge1/m\) in the left half since, with
\(y=a_i-D_i u\), the lower estimate \(1/y-1/(2my^2)\ge1/a_i\)
follows from \((a_i-y)y/a_i\ge1/(2m)\). The derivative of the
excess at \(v\) is
\(\int_v^1(1-u)g(u)\,du-\int_0^v u g(u)\,du\).
Pair the second integral with the part from \(1-v\) to 1,
leaving a nonnegative middle integral.

Take \(s\le x\le X\le y\). Summing (3) and using (4) gives the
following two bounds. With \(v=j/m\le1/2\), choose the largest
applicable \(\chi\) in (4). Then
\[
 P_{m,j}\le\binom mj\exp\left(.005j-\frac{j(1-v)}2
 \left[s+\chi(x-s)\frac{2-v-3/m}{3+(1+v)\sqrt x}\right]\right).
                                                                    \tag{5}
\]
Indeed \(D_b\) in (4) uses the worst \(m=50\), so at least the
fraction \(\chi\) of each actual Jensen gain remains. Use
\(t_i\le\sqrt X,\ \sum E_i=X-S\), then decrease \(S\) to \(s\)
and \(X\) to \(x\) by monotonicity. For \(i=\lfloor m/25\rfloor\)
and \(.10\le b=(i+j)/m\le.43\),
\[
 \frac{P_{m,i+j}}{P_{m,i}}\le
   \frac{\binom m{i+j}}{\binom mi}
   \exp\left(.005(i+j)-\frac{s j}2(1-(2i+j)/m)\right).            \tag{6}
\]
For the ratio, use the whole correction through \(b\), subtract
the excess at \(i/m\) from the excess at \(b\), and apply the
second line of (4). For decreasing rows use monotonicity just proved.
The baseline difference gives the displayed exponent.

## Low coefficients and their variation

For \(A\le n,\ h_0=1/A\) retain the upper bound
\[
 U_*=\exp\left(-\frac{1-h_0}{2}
 \left[s+(x-s)\frac{2-4h_0}{3+(1+h_0)\sqrt{x}}\right]\right)
\]
on \(U_m\), and use \(0\le-m^2(\log U_m)'\le11y/10\) as in
[the two expansions](MULTIVARIATE_SHARED_LOG_HALVES.md#the-two-expansions).
For the values of the log coefficients replace the ratio model
there by
\[
 M(v)=(1-v/(1-h_0))^{-y},\qquad
                   M(v)-v[M(v)]_{\le5}.                         \tag{7}
\]
To justify the subtraction write \(B_j=[v^j]B_h\), \(M_j=[v^j]M\).
The product gives \(B_j\le M_j\) and
\[
                  jB_j\le\frac{y+j-1}{1-h_0} B_{j-1}.
\]
Indeed to distinguish one unit of degree in a product term,
a linear slot can contribute its slope if unused, and an inverse
slot of current degree \(l\) contributes \((l+1)\delta\).
The sum of slopes is at most \(y/(1-h_0)\), and each inverse
slope is at most \(1/(1-h_0)\). This proves the inequality and
by induction the first comparison. For \(j\le6\) the ratio
\(M_j/M_{j-1}\) is at least two. If \(B_j\ge B_{j-1}\), use the
ratio bound to obtain \(B_j-B_{j-1}\le M_j-M_{j-1}\).
Otherwise \(B_{j-1}-B_j\le M_{j-1}\le M_j-M_{j-1}\).
Higher differences cost at most \(M_j\). Hence (7) majorizes
\(\widehat G_h\) coefficientwise.

Evaluate the log recurrence at \(h_0,U_*\) with (7). This gives
bounds \(t_j\) on \(|[z^j]T_m|\), since the recursion with
nonnegative coefficients increases in the explicit mesh. Use the
original model \((1+v)M(v)\) for \(d_j\), the bound on
\(N|[z^j](T_N-T_n)|\), from (3) of the previous proof. These models
are evaluated only where \((j+1)h_0<1\). In the finite comparison
take \(A=n\) and decrease \(t_j\) by (1), (5) and whenever applicable
(6), using the larger of the two order bounds. We may then decrease
\(d_j\) to \(\min(d_j,2Nt_j)\).

## The finite comparison

For \(50\le n<800\) take \(K=\lfloor .37n+.5\rfloor\). Use
\(R=1.050,1.054,1.061\) for the three ranges in the theorem.
Write \(H,F,G\) for the sums of \(t_j R^j\) weighted by
\(1,j,j^2\) through \(K\), and \(A_0,A_1\) for the first two
sums using \(d_j R^j\). To control
\[
                         E_m=H_m e^{-m T_{m,K}}-1
\]
first bound \(H_m-e^{mT_{m,K}}\). The coefficients through \(K\)
cancel. Let \(P_j\) now denote the right side of (5) weighted by
\(R^j\) for the order \(m\) in question. For \(K<j\le L\) use
\(2P_j\) by (1), valid also at the halved midpoint.

For the tail above \(L\) only the exponential remains. Set
\[
 V=m\sum_{i=1}^K i t_i R^i\sum_{j=L-i+1}^L P_j.
\]
If its absolute weighted tail sums are \(a,b,c\) in increasing
Euler order, the exponential derivative recurrence gives
\[
 (L+1)a\le b\le mFa+V,\qquad
 c\le m(Ga+Fb)+(L+K)V.
\]
Indeed distinguish one head index \(i\) in a coefficient of the
exponential. The remaining index either already exceeds \(L\)
or belongs to the inner sum. In the latter case the total index
is at most \(L+K\). Use \(a\le V/(L+1-mF)\) after checking
the denominator. This avoids applying an unrestricted exponential
tail bound to the entire half.

Add the sums from \(K<j\le L\) and take the componentwise maximum
over both orders, obtaining \((p,q,r)\). Multiplication by
\(e^{-m T_{m,K}}\) costs the triple product with
\(e^{NH}(1,NF,NG+(NF)^2)\). Explicitly the bound for \(E_m\) is
\[
 (u,v,w)=e^{NH}(p,q+NFp,r+2NFq+(NG+(NF)^2)p).
\]
Check \(u<1\) and take
\[
 e=u/(1-u),\qquad f=v/(1-u),\qquad g=w/(1-u)+f^2
\]
for the triple of \(\log(1+E_m)\).

### Phase test used at all larger orders

In either comparison form the five bounds
\[
 \left(H-t_1R+e/A,\ F+f/A,\ G+g/A,\
 A_0+(2+1/A)e,\ A_1+(2+1/A)f\right).
\]
Let \(H_*,F_*,G_*,A_*,D_*\) be twice their componentwise maximum
over all directed intervals, allowing unrelated intervals at the
two ends. With \(h_0=1/A\) check
\[
 R e^{-s(1-h_0)/2}+H_*<\log R,\quad F_*<1,\quad
              F_*+D_*+G_* A_* /(1-F_*)<1 .                     \tag{8}
\]
These are the [two-half phase inequalities](MULTIVARIATE_SHARED_LOG_HALVES.md#the-phase-test).
For clarity, the normalized full root equation becomes
\(e^{mJ_m(z)}=-z^m\) with \(J_m\) the difference of the two
\(T_{m,K}+m^{-1}\log(1+E_m)\), the second evaluated at \(1/z\).
At \(R^{-1}\le|z|\le R\) the two linear terms in the real part
are proportional to the same cosine with opposite signs, giving
the single first term in (8). The equation for the log radius
\(\log\rho=\Re J_m(\rho e^{i\theta})\) has a unique solution.
Its order change is at most \(A_*/(N(1-F_*))\).
The phases \(m(\theta-\Im J_m)\) along those radii are strictly
increasing. Their difference at a common \(0<\theta\le\pi\)
differs from \(\theta\) by at most
\(\theta(F_*+D_*+G_*A_* /(1-F_*))\). This follows by the Euler
norms and \(|\sin(j\theta)|\le |j|\theta\) as in that proof.
Thus the difference is in \((0,2\pi)\), and odd multiples of
\(\pi\) give strictly alternating simple roots by conjugation.

## Uniform comparison from order 800

Use
\[
 A=800,\quad J=108,\quad\beta=.375,\quad K=\lfloor\beta n\rfloor,
 \quad R=1.060,\quad R_1=1.062,\quad P=1.40.
\]
Use (7) and the original variation model through \(J\).
For \(J<j\le K\) use a larger mesh \(h'=w/j,\ w=.38\),
and shift by \(i=\lfloor j/8\rfloor\) steps. Write
\[
 a=ih',\quad b=a+w,\quad z=w/8,\quad
 z-w/(J+1)\le a\le z.
\]
The mesh \(h'\) need not be the reciprocal of an integer.
Freeze \(U_m,G_h\) for real \(n\le m\le N\) and use
\(\widehat G_h\). Increase only the explicit mesh in the positive
log recurrence. As in (1), if
\[
 M_0=1,\qquad M_{k+1}/M_k=
                  \frac{U_m\widehat G_h(kh')}{(k+1)h'},
\]
then the log coefficient at degree \(j\) is at most
\(bM_{i+j}/(jM_i)\). Here \(b<.43\), so all series converge
on the required grid.

### The shifted average

Put \(\psi(v)=\log B_{1/n}(v)\). Since \(U_m\le U_n\), we may
use
\(\log U_n=-n^{-1}\sum_{k=0}^{n-1}\psi(k/n)\)
by endpoint normalization. Also
\(\log B_h(v)\le\psi(v)+800h_0^2\) on the shifted interval.
Only increasing slots can raise their slopes, with total log
change at most \(8X/(nN)\) by their denominators.
The full left sum is at least \(\int_0^1\psi-3S h_0\).
Indeed \(\psi(1)\le3S\) by the
[slot endpoint bound](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md#higher-coefficients-with-a-shifted-grid)
with \(D_i/\min(a_i,b_i)\le8\). The shifted left average is at
most the integral average on \([a,b]\).

The difference of the two integral averages, full minus shifted,
pairs \(\psi'\) with the difference of the corresponding survival
functions. It has total weight \((1-w)/2-a\) with a single sign
change from negative to positive. Each decreasing row has an
increasing derivative at least \(S_i\), hence contributes at
least \(S_i((1-w)/2-a)\).

For an increasing row subtract its constant derivative baseline
\(S_i\). Relative to \(E_i\) the remaining derivative is the
average over slots of
\[
                  \frac{1-v-l/(nD_i)}{1+t_i(v+l/(nD_i))}.
\]
For a prefix \([0,b]\), the difference of the full and prefix
averages, multiplied by \(b\), integrates this derivative against
the chord Green kernel at \(b\). Its mass is \(b(1-b)/2\)
and mean coordinate \((1+b)/3\). Jensen and \(l/(nD_i)\le h_0\)
give a lower bound
\[
 \frac{b(1-b)}2\frac{2-b-3h_0}{3+(1+b+3h_0)t_i}.
\]
At \(a\) the analogous expression before Jensen is bounded above
by \(aI(t_i)\), by the same kernel upper bound as before.
Subtract these two weighted prefix comparisons and divide by
\(w\) for the shifted interval. The scalar replay checks
\[
 C_b(t)+aI(t)
 \le\frac{b(1-b)}2\frac{2-b-3h_0}{3+(1+b+3h_0)t}
\]
throughout, using \(a=z,\ b=w+z\) for the costs,
\(b=w+z-w/(J+1)\) for the leading factor and \(w+z\) for
the other occurrences on the right. Thus the increasing-row
gain covers every \(C\) term of (3) even on the shifted mesh.
The remaining cost per step is at most \(.005(1+1/8)\).

For the product of \((1-kh')/((k+1)h')\), integrate its two
logarithms. The denominator contributes an upper bound by the
right sum of \(-\log v\). The left sum for \(\log(1-v)\) exceeds
the integral average by at most \(-\log(1-w-z)/(2j)\) by the
trapezoid bound for a concave function. Write
\(H_2(v)=-v\log v-(1-v)\log(1-v)\) and
\[
 \eta(a)=\frac{H_2(a+w)-H_2(a)}{w}
                      -s\left((1-w)/2-a-3h_0\right).
\]
This is convex on the indicated interval by twice differentiating,
since \(a+w<1/2\). We obtain
\[
 \log q=\max\{\eta(z),\eta(z-w/(J+1))\}
       +.005(1+1/8)-\frac{\log(1-w-z)}{2(J+1)}+800h_0^2,
 \quad M_{i+j}/M_i\le q^j .
\]
In particular \(t_j=(w+z)q^j/j\) is admissible.

### Variation at unbounded orders

For \(j>J\) we use
\[
             d_j=\left(75+\frac{(11y/10+2250)j}{A}\right)t_j .   \tag{9}
\]
Differentiate the actual recurrence in real order, always through
degree \(K\), separating three sources of variation. With \(h=1/m\)
the operator \(-m^2\partial_m\) differentiates in \(h\).

* Each term is homogeneous of degree \(j\) in \(U_m\), costing at
  most \(11yj/10\) times the absolute model for the scaled derivative.
* For an explicit mesh power \(h^p\), hold the other inputs fixed.
  After taking the positive majorant, the derivative contributes
  at most \(p n^{1-p}\) in place of \(h^p\) for \(p\ge1\).
  Since \(h'\ge(76/75)/n\), the binomial theorem gives
  \(p n^{1-p}\le75n(h')^p\).
* For changes of the slots, mark one occurrence in the recurrence.
  More explicitly take \(D(v)=\sum_k |[v^k]\partial_h G_h|v^k\)
  and use the coefficient of \(\xi\) in the positive recurrence
  with \(\widehat G_h+\xi D\), mesh \(h'\). This majorizes the
  absolute derivative contribution by the product rule. No
  derivative of an absolute value is needed.

For the last step, \(D(v)/\widehat G_h(v)\le2000\) on
\(0\le v\le.43\). Indeed bound \(\partial_h B_h\) in absolute
coefficients by summing the products with one differentiated
slot. For each slope the derivative is bounded by
\(8(D_i/a_i)/(1-h_0)^2\). The relative cost of differentiating
a slot is at most this times \(v/(1-v/(1-h_0))\) for either
type. Summing and bounding the signed factor by \(1+v\) in the
numerator and \(1-v\) in the denominator gives
\[
 \frac{1+v}{1-v}\frac{8Xv}{(1-h_0)^2(1-v/(1-h_0))}<2000 .
\]
The marked coefficient in \(M_{i+j}\) is thus at most
\(2000(i+j)M_{i+j}\). Apply the shifted Euler product in (1)
to the marked series. Retain the term with mark in the log
coefficient of degree \(j\) and unmarked \(M_i\), discarding
only nonnegative terms. This costs at most \(2250j t_j\) since
\(i+j\le9j/8\). The slot expansions and their derivatives converge
on the full grid, and the degree recursion is triangular, justifying
termwise bounds. Integration using \(N\int_n^N m^{-2}dm=1/n\)
proves (9).

### Remainder and phase

At any of the three radii sum the geometric envelope
\((w+z)(q r)^j\) from \(J+1\) for the first Euler norm, dividing
by \(J\) for mass and multiplying by \(j\) for the second.
The replay checks \(Pq<1\). Use (9) for the two adjacent norms.
Let \(u,v\) bound the head masses at \(R_1,P\) respectively and put
\[
 \phi(t)=H_2(t)+t\big(\log R_1+.005-s(1-t)/2\big),\qquad
 \alpha=\max\{\phi(\beta/(1+h_0)),\phi(1/2)\}.
\]
Between the two arguments \(\phi\) is convex because
\(s>1/(t(1-t))\). For \(K<j\le L\), \(t=j/m\) belongs to this
interval. By (1), (5) and
\(\binom mj\le\exp(mH_2(t))\), the absolute sum of the residual
through \(L\) at \(R_1\) is bounded by \(m e^{m\alpha}\).
Indeed there are at most \(m/2\) terms, each costing at most
twice the envelope. Above \(L\), the exponential alone contributes
at most \(e^{mv}(R_1/P)^{m/2}\). Multiplication by the inverse
exponential costs at most \(e^{mu}\). Put
\[
 p=u+\alpha,\qquad l=u+v+\tfrac12\log(R_1/P).
\]
Check \(Ap<-1,\ l<0\), so the error mass at \(R_1\) is at most
\(B=Ae^{Ap}+e^{Al}\) for all these orders. Require \(B<1\).
Then take \(e=B/(1-B), f=C e, g=4 C^2 e\) at \(R\), where
\(C=1/(\exp(1)\log(R_1/R))\), by maximizing \(j^k(R/R_1)^j\)
for \(k=1,2\). The replay verifies (8). This completes the proof.

## Replay and scope

Run with CPython 3.12.3 and python-flint 0.9.0, without optimization,
in the directory containing the [disk checker](verify_multivariate_shared_paired_disks.py)
and [logarithm checker](verify_multivariate_shared_poisson.py).

```sh
python3 verify_multivariate_shared_paired_disks.py --workers 11
python3 verify_multivariate_shared_poisson.py --workers 11
```

Use closed directed intervals in thousandths. Start at \(1000s\). For lower endpoint \(l\) add 100 below 9000, 300 from 9000 to
below 13000, and \(\lfloor l/10\rfloor\) thereafter, clipping at
80000. The disk precision is 128 bits, the scalar tests use 192,
the finite comparison uses \(240+2n\), and the uniform comparison
uses 1024. The replay uses Arb and Acb inequalities, with floating
point only for proposals, ordering candidates and diagnostics.
Both internal runs, at these precisions and with `--extra-bits 128`,
passed with the same coverage.

| Check | Coverage |
| --- | --- |
| Paired disks | 1,872 pairs of order and retained multiset, 47,284 rectangles |
| Finite logarithm comparison | 750 orders, 43,000 directed intervals |
| Uniform comparison | 58 directed intervals, all orders from 800 |

The middle-degree estimate here has an intrinsic limitation.
Even with zero cost in (3) and radius one, the baseline binomial
envelope in (5) has central exponential rate \(\log 2-S/8\)
at \(x=S=s\). It cannot give exponential smallness for
\(S\le8\log2\). Further use of the signed recurrence there would
need cancellation in the middle coefficients themselves or
a different normalization. The [remaining fully shared and one-unit
intervals](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
are still open in general.
