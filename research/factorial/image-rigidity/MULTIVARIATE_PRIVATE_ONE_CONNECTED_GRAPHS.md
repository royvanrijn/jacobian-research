# One private unit by connected graphs and paired root disks

Take distinct nonnegative integer exponent columns in any finite dimension.
Delete equal rows, orient the sole private row as \((1,0)\), and let
\((a_i,b_i)\) denote the shared rows, with \(a_i,b_i>0\). Put
\(d_i=b_i-a_i,\ D_i=|d_i|,\ S_i=D_i^2/\max(a_i,b_i),\ S=\sum S_i\).
Write
\[
 Q_m(z)=\sum_{k=0}^m\binom mk(m-k)!\prod_i(ma_i+kd_i)!\,z^k.
\]

**Theorem.** The roots of \(Q_n,Q_{n+1}\) have disjoint arguments
whenever \(n\le13\) or \(S\ge s\) in the table.

| Starting order \(n\) | \(s\) |
| --- | --- |
| \(14\le n<80\) | 4 |
| \(80\le n<150\) | \(7/2\) |
| \(150\le n<1000\) | \(13/4\) |
| \(1000\le n<1500\) | 3 |
| \(1500\le n<3000\) | \(29/10\) |
| \(n\ge3000\) | \(57/20\) |

Independent positive rescalings preserve this conclusion. Coprimality
over the complex numbers gives a Bézout identity over the rationals
by the Euclidean algorithm. Thus the two consecutive moments cannot
both vanish for arbitrary nonzero coefficients over a characteristic-zero
field on these supports. No restriction on the total degrees is needed.

[Edo and van den Essen, Theorem 3.2 and Proposition 3.5](https://arxiv.org/pdf/1304.3956)
give a bivariate coprimality reduction and special supports. The
[previous one-unit comparison](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md)
covers \(n\le13\), \(S\ge6\), and also \(S\ge4\) for \(n\ge500\).
The main new estimate here expresses a coefficient of the logarithm
as the original coefficient times a connectivity probability, up to
normalization. A second statistic, the number of edges in excess of
a tree, controls its change with order. This avoids applying a single
majorant to the large factorial weights and their connected part.

## Normalization and coverage

Use a common \(\tau\ge0\), put \(\sigma=S+\tau\),
\(X=\tau+\sum D_i^2/a_i,\ Y=\tau+\sum D_i^2/b_i\), and take
\[
 H_m(z)=\sum_{k=0}^m c_{m,k}z^k,\qquad
 c_{m,k}=\frac{(m!)^{k/m}}{k!}e^{-\tau k(1-k/m)/2}
 \prod_i\frac{(ma_i+kd_i)!}{(ma_i)!^{1-k/m}(mb_i)!^{k/m}} .
\]
Both endpoints are one. At \(\tau=0\) this changes \(Q_m\) only
by positive scalings. For \(N=n+1,\ n\ge14,\ s\le\sigma\le6\)
we prove strict angular interlacing in \((0,2\pi)\), with simple
roots beginning and ending with order \(N\). Take finite lists first.
We have \(\sigma\le X,Y\le\sigma(\sigma+2)\le48\), since for
\(D=|a-b|,\ l=\min(a,b)\), \(D/l\le1+D^2/(l+D)\).
In particular \(D/l\le7\).

The two [replays](#replay) use three ranges. Orders 14 through 30
use paired disks. Orders 31 through 499 use connected graph estimates
and a signed phase comparison. From 500 on, use the previous
interlacing theorem for \(\sigma\ge4\) and a modified logarithm
comparison below four.

## Connected weights

Let \(h=1/m,\ U_m=c_{m,1}/m,\ T_m=h\log H_m\) formally, with
\(T_{m,j}=[z^j]T_m\). Use ordered labels \(1,\ldots,j\). At each
vertex allow edges to earlier vertices in the following slots,
where a list has ordered entries and may repeat targets.

* For \(d_i>0\) use one slot for each \(1\le l\le D_i\), empty
  or a single edge of weight \(\rho=D_i/(ma_i+l)\).
* For \(d_i<0\) use one slot for each \(0\le l<D_i\), an arbitrary
  list with weight \(\rho=D_i/(ma_i-l)\) per edge.
* Include a list with weight \((\tau/m)^e/e!\) for length \(e\).

Multiply slot weights. Write \(G_h(v)\) for \(e^{\tau v}\) times
the product of \(1+m\rho v\) for single-edge slots and
\((1-m\rho v)^{-1}\) for the other row slots. At a vertex with
\(i\) predecessors the total weight is \(G_h(ih)\).
The series converge through \(j=m\). The factorial ratio gives
\[
 (k+1)c_{m,k+1}=mU_mG_h(kh)c_{m,k}.
\]
Thus the total graph weight on \(j\) labels times \((mU_m)^j/j!\)
is \(c_{m,j}\). If \(C\) is connectivity ignoring directions, then
under the normalized graph law
\[
                  mT_{m,j}=c_{m,j}\Pr_m(C),\qquad 1\le j\le m.       \tag{1}
\]
Indeed partition the labels into connected components. Restriction
preserves the relative order and every slot, with no merging of lists
at a vertex. The sum over partitions exponentiates the generating
function of connected weights, as a formal identity through degree
\(m\). Compare the simple graph identity in
[Gilbert, Random graphs, §2](https://www.stat.cmu.edu/~brian/780/bibliography/09%20Other%20Models/Gilbert%20-%201959%20-%20Random%20graphs.pdf).
Here the allowed edges and their multiplicities depend on the factorial
rows. In particular all \(T_{m,j}\) through \(m\) are nonnegative.

### A dominating law and the extra edges

Fix \(m=n,\ X\in[x,y]\). Write \(e\) for the total edge count.
Both \(\mathbf1_C\) and \((e-j+1)\mathbf1_C\) are nonnegative and
increase on adding edges. At each vertex, independently, dominate the
edge count to its \(i\) predecessors by the law with generating function
\[
 \left(\frac{1-i/n}{1-iz/n}\right)^{y_*},\qquad y_*=\frac{yn}{n-1}.
\]
Give its edges independent uniform targets. To see the coupling,
a single-edge count has probability \(i\rho/(1+i\rho)\) of one,
at most \(1-e^{-i\rho}\). Use a Poisson count of mean \(i\rho\).
The log generating function for a row list is
\(\sum_{l\ge1}(i\rho)^l(z^l-1)/l\), a sum of independent Poisson
cluster contributions of sizes \(l\). For these rows \(n\rho\le1\)
since \(D_i-1\le n b_i\), and the sum of all \(n\rho\), including
\(\tau\) once, is at most \(y_*\). Thus one can add independent
clusters to reach intensity \(y_*(i/n)^l/l\) for every size.
All original targets conditional on lengths were independent uniform,
so the original edges can be retained. At \(i=0\) all lists are empty.

To compute the two dominating expectations, set
\[
 P_j(z)=\frac1{j!}\prod_{i=0}^{j-1}(1-iz/n)^{-y_*},\qquad
 B_j(z)=[w^j]\log\sum_{l=0}^K P_l(z)w^l .
\]
A length-\(e\) list at a vertex now has weight
\((y_*)^{\overline e}/(e!\,n^e)\) per ordered target list, with
rising factorial in the numerator. The same partition argument gives
the two bounds
\[
 \pi_j=\frac{B_j(1)}{P_j(1)},\qquad
 \epsilon_j=\frac{B_j'(1)-(j-1)B_j(1)}{P_j(1)}.                  \tag{2}
\]
The replay uses the derivative of the series divided by the series.

### Coefficient sizes and changes

Use \(w=j/m\) and the [directed chord bound (1)](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient).
The shared and Gaussian factors at \(j\) are at most
\[
 R_m(j,x)=\exp\left[-\frac{j(1-w)}2
 \left(s+(x-s)\frac{2-w-3/m}{3+(1+w)\sqrt x}\right)\right].       \tag{3}
\]
This holds also from the other end with \(Y\ge x\ge s\).
It extends past \(w=1/2\). The increasing-row calculation there
is unchanged, and for a decreasing row the Jensen argument uses
\(v=a+(b-a)(1+w)/3\), with \((a-v)v/a\ge1/9>1/(2m)\),
so \(1/v-1/(2mv^2)\ge1/a\). The Gaussian contributes exactly
its baseline.

Fix \(K=\lfloor .55n+.5\rfloor,\ M=n-K\). For \(1\le j\le K\)
take
\[
 v=\frac{(n!)^{j/n}R_n(j,x)}{n\,j!},\quad u=v\pi_j,\quad r_j=v\epsilon_j,
 \quad L=1+\tfrac12\log N+11y/10 .
\]
Then \(T_{n,j}\le u\). Put
\[
 A=N(e^{(j-1)\sqrt y/(nN)}-1)u,\qquad
 c=\frac{jL}n+\frac{N(j-1)}{n(n-1)},\qquad
 E=\left(\frac Nn+\frac{N}{n(n-1)}\right)r_j .
\]
The signed estimate is
\[
          -cT_{n,j}-E\ \le\ N(T_{N,j}-T_{n,j})\ \le\ A.          \tag{4}
\]
Indeed a connected term changes by the factor
\((U_N/U_n)^j(N/n)^{j-1}\prod_{\rm edges}\rho_N/\rho_n\)
with \(\tau/m\) used for a Gaussian edge. Use
\(0\le\log(U_n/U_N)\le L/(nN)\) from the
[first coefficient estimate](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md#low-degrees-and-changes-of-order).
For an edge the log of \(N\rho_N/(n\rho_n)\) is between
\(-1/(n(n-1))\) and \(\sqrt y/(nN)\), by integrating the
derivative of \(-\log(1\pm l/(ma_i))\), since \(l/a_i<1\)
for decreasing rows and \(l/a_i\le\sqrt X\) for increasing ones.
Assign the \(j-1\) powers of \(N/n\) to any \(j-1\) edges.
Each unassigned ratio is at most one. For the lower bound charge
the extra edges also \(\log(N/n)\le1/n\) each. Apply
\(1-e^{-t}\le t\) and sum using (1) and (2).

The code takes coefficientwise maxima over intervals for the following
four bounds, writing \(D_j=NT_{N,j}-nT_{n,j}\).
\[
\begin{array}{c|c}
 T_{m,j}&t_j=u+A/N\\
 N|T_{N,j}-T_{n,j}|&a_j=\max(A,\min(cu+E,Nu))\\
 D_j&p_j=u+A\\
 |D_j|&d_j=\max(p_j,\min((c-1)_+u+E,nu)).
\end{array}                                                       \tag{5}
\]
The positive part in the last line precedes substitution of \(u\).

## The opposite endpoint and the phase comparison

Put \(b_{m,j}=c_{m,m-j},\ \lambda_m=b_{m,1}\).
We need bounds \(b_j,\delta b_j,e_j,\delta e_j\) on the sizes
and absolute adjacent differences of \(b_{m,j}\) and
\(f_{m,j}=b_{m,j}-\lambda_m b_{m,j-1}\), \(1\le j\le M\).
Use \(Y\in[x,y]\) independently of the preceding \(X\)-interval.
With \(w=j/n\le1/2\), take
\[
\begin{aligned}
 v&=\max_{m=n,N}\frac{(m!)^{1-j/m}}{(m-j)!}R_m(j,x),\\
 P&=j(1+\tfrac12\log N)+\frac{j(j-1)}{2(1-w)},\qquad
 Q=\frac y2\left(\frac{j^2}{1-w}+j\right),\\
 \Delta&=\min(1,\max(P,Q)/(nN)),\\
 F&=1-\exp\left[-\frac{j-1}n\left(\frac y{1-w}-1\right)\right],\qquad
 B=\frac{j-1}{nN}\left(\frac y{(1-w)^2}+\frac1{1-w}\right).
\end{aligned}
\]
Take maxima over the intervals of
\((v,v\Delta,vF,v\min(F,\Delta F+B))\).

Here are details of the difference bounds. In real order the private
factor is \((m/(m!)^{1/m})^j\prod_{i<j}(1-i/m)\) with Gamma
interpolation. Its log derivative times \(m^2\) is between zero
and \(P\) by the same private first-factor estimate. The shared
derivative has opposite sign. In the
[exact derivative formula](MULTIVARIATE_ABSOLUTE_CURVATURE_15.md#exact-derivative-at-a-positive-start)
put \(v'=j/m\) in place of \(1/m\). For a reversed row starting
at \(b\), ending at \(a\), the log chord per degree \(L_m\) satisfies
\(L_m''(u)\le D^2/(b(1-w))\) for \(0\le u\le v'\).
Thus \(|L_m-v'L_m'|\le D^2(v')^2/(2b(1-w))\).
Also \(0\le\partial_m L_m''(u)\le D^2/(2m^2(b+(a-b)u)^2)\).
Use the chord Green kernel bound \(v'\) and the integral
\(1/(ab)\le1/b\) of the inverse square. This costs at most
\(j D^2/(2m^2 b)\) for \(m|\partial_m L_m|\).
Including the Gaussian gives \(Q\) after multiplication by \(m^2\).
Integration and \(1-e^{-t}\le t\) give the bound for \(\delta b_j\).

The exact log ratio
\[
 l_{m,j}=\log\frac{b_{m,j}}{\lambda_m b_{m,j-1}}
 =\log(1-(j-1)/m)+\log G^{\rm rev}_{1/m}((j-1)/m)
\]
uses the shared factors in reverse orientation. It is nonnegative.
Indeed the shared log slope on this segment is at least
\(\sigma/(1+1/m)\) by the slot formulas, exceeding the falling
product cost \(2\). The increasing slots give at most their
unshifted linear bound and the inverse slots have denominators
at least \(1-w\) after division by the starting exponent times
\(m\). Hence \(1-e^{-l_{m,j}}\le F\). Differentiating each
slot in \(m\) costs at most its unshifted slope times
\((j-1)/(m^2(1-w)^2)\), with the private term costing
\((j-1)/(m^2(1-w))\). Thus the ratio logs differ by at most \(B\).
Use \(f_{m,j}=b_{m,j}(1-e^{-l_{m,j}})\) to conclude.

### Laurent error

Write \(T_{m,K}^{*}=\sum_{j=1}^K T_{m,j}z^j\) and split
\[
 H_m=e^{mT_{m,K}^{*}}+z^m L_m,\quad
 E_m=(1-\lambda_m/z)L_m-1,\quad
 J_m=T_{m,K}^{*}-\frac1m\log L_m .
\]
Here \(L_m\) denotes the Laurent remainder. Let
\(h_{m,j}=[z^{m-j}]e^{mT_{m,K}^{*}}\). For \(1\le j\le M\),
\([z^{-j}]L_m=b_{m,j}-h_{m,j}\ge0\) by (1), zero if
\(j\ge m-K\). The constant coefficient is \(1-h_{m,0}\).
Set \(t(z)=\sum t_j z^j\) and let \(h_j\) be the maximum of
\([z^{m-j}]e^{mt}\) over the two orders. The coefficient at
\(-j\) in \(E_m\) is
\[
                     f_{m,j}-h_{m,j}+\lambda_m h_{m,j-1}.
\]
It lies in \([-u_j,v_j]\), where
\[
 u_1=h_1,\quad u_j=\min(b_1 b_{j-1},h_j)\ (j>1),\qquad
 v_j=\min(b_j,e_j+b_1 h_{j-1}).
\]
Its difference is bounded by
\(\min(u_j+v_j,\delta e_j+h_j+b_1h_{j-1})\) since the two
subtracted or added products are separately nonnegative.
Degree \(-M-1\) costs at most \(b_1 b_M\) also for the difference,
and no lower power occurs.

On \(r\le|z|\le R\) use the Laurent sums with weights
\(\max(r^j,R^j)(1,|j|,j^2)\).
Sum the negative bounds just given and add the two nonnegative
power tails of \(z^{-m}e^{mt}\) using
[exponential tail subtraction](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#replay-of-the-annular-tests).
For their total triple \((P_0,P_1,P_2)\) include the shift by
adding \(q(P_0,P_0+P_1,P_0+2P_1+P_2)\), where \(q=b_1/r<1\).
This can count the shift of the constant twice, which is harmless.
Call the resulting bounds for either \(E_m\) and for the difference
\(v=(v_0,v_1,v_2)\) and \(w=(w_0,w_1,w_2)\), respectively.

Check \(v_0<1\), put \(u=(1-v_0)^{-1}\). The triple for
\(\log L_m=\log(1+E_m)-\log(1-\lambda_m/z)\) is bounded by
\[
 g=\left(\log u-\log(1-q),\ uv_1+\frac q{1-q},\
 uv_2+(uv_1)^2+\frac q{(1-q)^2}\right).
\]
The first two norms of the log difference are bounded by
\[
 x=uw_0+\frac{\delta b_1}{r(1-q)},\qquad
 y=uw_1+u^2w_0v_1+\frac{\delta b_1}{r(1-q)^2}.
\]
Integrate along the segments between the two errors and between
the two first coefficients. The inverse of \(1+E\) along the
segment has mass at most \(u\) and first norm at most \(u^2v_1\).

### Keeping the sign of the adjacent head

Write \((H,F,G)=\sum t_jR^j(1,j,j^2)\),
\(f=F+g_1/n,\ g'=G+g_2/n\). Use the
[two sectors and radial test](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md#two-sectors-for-the-finite-orders).
Check \(f<1\) and the following pairs of strict inequalities.

| Sector | Inner bound \(<-\log r\) | Outer bound \(<\log R\) |
| --- | --- | --- |
| \(0\le\theta\le\pi/3\) | \(t(r)-t_1r+g_0/n\) | \(H+g_0/n\) |
| \(\pi/3\le\theta\le\pi\) | \(t(r)+g_0/n\) | \(H-t_1R/2+g_0/n\) |

These give the unique log radius \(u_m=\Re J_m(e^{u_m+i\theta})\)
in the annulus. At the common angle the log branches agree on
the overlap and uniqueness holds throughout the union by the
derivative bounds. By (5)
\[
 N|u_N-u_n|\le D=\frac{\sum a_jR^j+x+g_0/n}{1-f}.
\]
For the increasing phases \(b_m=m(\theta-\Im J_m(e^{u_m+i\theta}))\)
the replay checks
\[
 |b_N-b_n-\theta|\le\sum d_jR^j+x+fD
 <\begin{cases}1&\text{first sector},\\ \pi/3&\text{second sector}.\end{cases}
\]
Here compare at \(u_n\) first, then move the order \(N\) radius.
Only the lower inequality in the first sector needs more. Since
\(-1/4\le\sin v/v\le1\) for \(v>0\) (use \(v-\pi\) for the
negative sine up to 4), (5) gives
\[
 b_N-b_n\ \ge\
 \theta\left(1-\sum j\max(p_j,d_j/4)R^j-y-g'D\right).
\]
For the last two terms use the first norm of the log difference
and the second norm of \(J_N\) with \(|\sin(j\theta)|\le|j|\theta\).
The parenthesis is checked positive. Thus at \(0<\theta\le\pi\)
the difference lies in \((0,2\pi)\). Odd multiples of \(\pi\)
give the roots, proving strict interlacing by conjugation.

## Unbounded orders

Use the [previous uniform proof](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md#degree-one-at-all-larger-orders)
with the following changes. Each row applies for \(n\ge A\),
\(s\le\sigma\le c\). Use \(K=\lfloor\beta n\rfloor,\ h_0=1/A\).
The rows overlap at their endpoints.

| \(s\) | \(c\) | \(A\) | \(J\) | \(L\) | \(w\) | \(\iota\) | \(\beta\) | \(R\) | \(r\) | \(q\) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3.25 | 4 | 500 | 80 | 30 | .64 | .108 | .60 | 1.15 | .915 | 1 |
| 3 | 3.25 | 1000 | 140 | 38 | .68 | .101 | .64 | 1.15 | .91 | .8 |
| 2.9 | 3 | 1500 | 200 | 60 | .68 | .101 | .64 | 1.16 | .907 | .75 |
| 2.85 | 3 | 3000 | 290 | 60 | .70 | .090 | .66 | 1.15 | .90 | .75 |

### Low and high logarithm coefficients

For \(X\in[x,y]\) take \(b=\min(y,c)\) and replace the previous
low-degree model (3) by
\[
                 e^{(y-b)v}(1-qv/(1-qh))^{-b/q}.
\]
Indeed the total unshifted slope of the decreasing slots is at
most \(\sigma\), and each has \(D_i/a_i\le q\).
For \(q=.8,.75\), exceeding this ratio would require respectively
\(D_i\ge5,4\), giving \(S_i>c\). As in the
[low-degree proof](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md#low-degrees-and-changes-of-order),
freeze the increasing slopes and majorize their product by an
exponential. The reciprocal log per unit slope dominates \(v\)
coefficientwise in \(v,h\), so moving the decreasing allocation
up to \(b\) only enlarges the model and its frozen derivative.
Keep the first-factor and order derivative estimates (4) there
with the full \(y\). This handles \(j\le J\).

For \(J<j\le K\) use the shifted grid \(h'=w/j\ge1.05h\),
now with \(i=\lfloor\iota j\rfloor,\ k=i/j,\ a=wk\).
Let \(\psi(v)=\log G_h(v)\) at the actual order. We claim
\[
 \int_0^1\psi(v)\,dv-\frac1w\int_a^{a+w}\psi(v)\,dv
 \ \ge\ \frac{\sigma}{1+h_0}\left(\frac{1-w}2-a\right).          \tag{6}
\]
Indeed pair \(\psi'\) with the difference \(W\) of the survival
functions of the full and shifted uniforms. It changes sign once
from negative to positive, with integral \((1-w)/2-a>0\).
A decreasing row gives an increasing derivative at least its
baseline \(S_i\), and the Gaussian is constant in the derivative.
For an increasing row divide a slot derivative by \(S_i/D_i\).
It becomes
\[
              \frac{1+t}{1+t(v+lh/D_i)},\qquad t=D_i/a_i\le8 .
\]
Its value at one is at least \(1/(1+h_0)\), and the remainder is a
positive multiple of \((1-v)/(1+t'v)\) for \(0<t'\le8\).
It suffices to integrate this last function against \(W\) at
\(t'=8\), since the ratio to that case is increasing. The worst
shift is \(z=w\iota\) by monotonicity of the survival function.
With
\[
 B(v)=\frac9{512}\big((1+8v)\log(1+8v)-8v\big)-v^2/16
\]
we have \(B''(v)=(1-v)/(1+8v)\), \(B(0)=B'(0)=0\).
The replay checks \(B(1)>(B(z+w)-B(z))/w\), proving (6).

In the [shifted grid argument](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md#higher-coefficients-with-a-shifted-grid)
the full left sum still costs at most \(3\sigma h_0\) in
discretization. Thus the exponent bounding the tilted coefficient
of \(z\partial_z T_m\) is
\[
 \eta(k)=\frac{1+\tfrac12\log A}{A}-\log w
 -(1+k)\log(1+k)+k\log k
 -s\left(\frac{(1-w)/2-wk}{1+h_0}-3h_0\right).
\]
The replay checks positivity of the loss in parentheses. Take
the maximum \(\eta\) at \(k=\iota-1/(J+1),\iota\) by convexity.
As before, \(e^{j\eta}/j\) bounds the head coefficient, and
multiplication by \(10+(3+\log(A+1)+11y/10)j/A\) gives the
adjacent bound. The latter uses the unchanged tilt of at least
\(1.05\) and the explicit-power estimate in that argument.
Sum the geometric envelope from \(J+1\).

### A common factor at the other end

Use \(\lambda=\min(b_{n,1},b_{N,1})\) as in
[the common geometric term](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md#removing-the-common-geometric-term).
For \(1\le j\le L\), put \(v=jh_0\) and
\[
 D=\frac{j(1-v)(2-v-3h_0)}{2(3+(1+v)\sqrt{48})},\qquad
 p=\frac{\exp(1-s/2+h_0/2+(s-1)v/2)}r .
\]
In the earlier (12), drop the final negative square and apply
(3) with \(x=Y\), keeping the extra loss relative to \(s\).
Then \(b_{m,j}/r^j\le p^j e^{-D(Y-s)}\). The first log ratios
differ by at most \(100h_0^2\) by the first coefficient bounds
above (\(Y\le48\), with \(A\) one of the four displayed orders).
Using \(l_{m,j}\) as before and
\(Y e^{-D(Y-s)}\le s+1/(eD)\) gives
\[
 0\le\frac{b_{m,j}-\lambda b_{m,j-1}}{r^j}
 \le p^j\left(100h_0^2+
 \frac{(j-1)h_0}{1-v}\left(s+\frac1{eD}\right)\right).
\]
For \(j\ge L\) use the geometric sums from (12) with upper
fractional indices \(.13,.25,.34,1-\beta+h_0\) and respective
starting indices \(L,\lfloor .13A\rfloor,\lfloor .25A\rfloor,
\lfloor .34A\rfloor\). For each segment, exceeding the preceding
fraction at order \(m\ge A\) implies exceeding its product with
\(A\). These sums include the shifted term at \(L+1\).
Keep the same bound on the subtracted exponential through
degree \(-L\) and the same common logarithm, log corrections and
unpartitioned phase test as in that proof. In particular with head
mass \(H\) the replay checks \(A(\log R-H)>2\), so the bound on
the exponential decreases throughout the unbounded interval.

## Paired disks for orders 14 through 30

Here \(4\le\sigma\le6\). Keep exactly the multiset of rows with
\(p_i=D_i/(a_i+b_i)>1/2\) in the center polynomial.
These have \(D_i>2\min(a_i,b_i)\) and \(S_i>2D_i/3\), hence
\(3\le D_i<9\). The replay generates sorted multisets with cost
\(c=\sum_{\rm kept} S_i\le6\) in both orientations, including
the empty multiset. The remaining strength \(\sigma'\) including
\(\tau\) is in \([s',L]=[\max(0,4-c),6-c]\).
Write \(P=\sum_{\rm remaining} S_i p_i\).

### Seven common real parameters

At fractional index \(w=k/m,\ x=2w-1\), write the remaining
log contribution as \(-k(1-w)h_m(x)\). Let \(C_j\) be the
coefficient of \(x^j\) in the curvature (second derivative in
\(w\)) of the remaining log chord per degree at order \(n\).
The [matched curvature hierarchy (1)](MULTIVARIATE_MATCHED_TANH_ANGULAR_HIERARCHY.md#proof-of-the-curvature-hierarchy)
gives the following row bounds, with \(M_i=(a_i+b_i)/2\).
* Each absolute coefficient is at most \(S_i(1+p_i)p_i^j\),
  and even coefficients are nonnegative. The constant is at least
  \(S_i(1+p_i)(1-p_i/(nD_i))\) by
  \(t/(e^t-1)\ge1-t/2\).
* The order increment has nonnegative curvature pointwise,
  with coefficient magnitudes bounded by
  \((j+1)S_i(1+p_i)p_i^{j+1}/(D_i nN)\), using
  the midpoint increment bound \(D_i^2/(2nN M_i^2)\).
* The Gaussian adds only \(\tau\) to \(C_0\).

Integrating twice with zero endpoint values gives
\[
 h_n(x)=\sum_{j\ge0}\frac{C_j}{(j+1)(j+2)}
                \sum_{l=0}^{\lfloor j/2\rfloor} x^{j-2l}.
\]
Thus \(0\le h_N-h_n\le1.5P/(nN)\) on \([-1,1]\), by the
Green kernel and \((1+\lfloor j/2\rfloor)/(j+2)\le1/2\).
For \(q=.85\), interpolate at \(\pm q\) and write
\[
 h_n(x)=A+Bx+(x^2-q^2)\sum_{j\ge0} r_jx^j,\qquad
 D_j=\sum_{i\ge0}\frac{4^{-i}\sum_{l=0}^i q^{2l}}
                         {(j+1+2i)(j+2+2i)} .
\]
Then
\[
 \sigma'/2+.44P\le A\le1.5D_0\sigma'\le.82\sigma',\qquad
 |B|\le1.5D_1P\le.29P,\qquad
 |r_j|\le1.5\,2^{-j-1}D_{j+2}P.
\]
The lower bound uses the constant term above and \(n\ge14\).
The others follow by summing the even or odd series and dividing
each monomial difference by \(x^2-q^2\). Even \(r_j\) are
nonnegative. The replay sums 32 terms of \(D_j\) and adds
\(2\cdot4^{-32}\) for the tail (the inner sum divided by the
denominator is at most one). The bounds on \(|r_j|/P\) through
\(j=5\) are \(.076,.024,.0081,.003,.0012,.00045\).
Subsequent bounds halve at least, so the tail from 5 costs
\(.00090P|x|^5\), also valid at \(P=0\).

Sweep rectangles in \([s'/2,.82L]\times[-.145L,.145L]\).
With upper \(A\)-endpoint \(y\) take
\[
 P_*= \min(L/2,(y-s'/2)/.44,y/1.44)\ \ge P
\]
since \(\sigma'\ge2P\). Discard only if the \(B\)-interval misses
\([-.29P_*,.29P_*]\). Center \(A,B,r_0,\ldots,r_4\) at interval
midpoints, using the bounds with \(P_*\) and the even signs.
For \(N\) add half the maximal increment to the center of \(h_n\).
The true coefficient equals its center times
\(\exp(-a_k\cdot\xi+u_k)\), with **the same** seven real
\(|\xi_i|\le1\) for the two orders. The vector \(a_k\) uses the
seven radii times their basis functions and \(k(1-w)\).
The bound \(U_k\) on \(|u_k|\) uses the tail times
\(|x^2-q^2|\) plus the increment radius at \(N\), all multiplied
by \(k(1-w)\). Set \(E_k=U_k+\sum_i|a_{ki}|\).

### Root displacements

For a proposed upper root \(z\), let \(v_k\) be the center
coefficient times \(z^k\), \(l_k=k-m/2,\ D=\sum l_kv_k\),
\(g=\sum v_ka_k/D\). Use \(ze^\lambda\) as variable, divide
the polynomial by \(De^{m\lambda/2}\). On \(|\lambda|\le r\)
the result differs from \(\lambda-g\cdot\xi\) by at most
\[
 F(r)=\frac{|\sum v_k|+\sum |v_k|
 \left(U_k+(E_k+|l_k|r)^2(e^b-1-b)/b^2\right)}{|D|},
 \qquad b=\max E_k+mr/2 ,
\]
by the exponential series. Require \(F(r)+\sum|g_i|<r<1\).
Rouché gives exactly one simple root in this log disk and its
angle differs from \(\arg z+\Im g\cdot\xi\) by at most \(F(r)\).
The replay tries up to nine radii, starting at \(1.05\) times
\(\sum|g_i|\) plus the constant error with the quadratic remainder
omitted, with the factor \(1.05\) applied to the whole sum.
It then uses \(1.05(F(r)+\sum|g_i|)\).

Take \(\lfloor m/2\rfloor\) proposed points per order, interleave
by angle starting with \(N\), and adjoin 0 and \(\pi\) with zero
errors and shifts. For every successive pair require
\[
 \arg z'-\arg z>F(r')+F(r)+\sum_i|\Im(g'_i-g_i)|.
\]
This certifies the order even when separate angle bounds overlap.
Conjugation supplies the lower roots. An odd degree also has a
negative real root since the coefficients are positive. Counting
degrees gives simplicity and exhausts the roots. Failed rectangles
bisect the longer edge (second edge on ties) and require both
closed children, with failure beyond depth 25.

## Replay

The interlacing statement also holds for countably many shared rows
of finite total strength. Truncate and transfer the omitted strength
to the Gaussian as in the
[compactification](MULTIVARIATE_FIXED_TERMINAL_COMPACTIFICATION.md#exact-compactified-data).
For each fixed pair of orders the coefficients converge.
For the disks, take a subsequence in one of the finitely many closed
boxes with fixed retained rows. The common parameters and bounded
coefficient errors have convergent subsequences, so the same strict
disk certificates apply. For the phase proof take a fixed directed
box along a subsequence. The head coefficients and finite Laurent
coefficients of the remainder pass to the limit. The norm bounds
persist by finite partial sums and the strict scalar tests are
unchanged.

Run the [paired disks](verify_multivariate_private_one_paired_disks.py)
and [graph and uniform comparisons](verify_multivariate_private_one_graphs.py)
from this directory with CPython 3.12.3 and python-flint 0.9.0,
without optimization.

```sh
python3 verify_multivariate_private_one_paired_disks.py --workers 10
python3 verify_multivariate_private_one_graphs.py --workers 10
```

Arb and Acb enclose the inequalities. Floating point is used only
to propose roots or their ordering and in diagnostics. Disk precision
is 128 bits, finite graph precision \(300+6n\), and uniform precision
\(256+5J\). For the graph test sweep from \(s\) to 48 in thousandths,
increasing integer lower endpoint \(l\) by \(\lfloor l/20\rfloor\)
and clipping at 48000. The same closed intervals are used separately
for each direction. For the uniform test sweep \(X\) from \(s\) to
24 in steps of .05, since \(\sigma\le4\). Internal runs at these
precisions and again with `--extra-bits 128` both passed.

| Test | Coverage |
| --- | --- |
| Paired disks | 510 order and multiset pairs, 10,745 rectangles |
| Graph and signed phase bounds | 469 orders, 25,879 directed intervals |
| Uniform comparisons | 415, 420, 422, 423 directed intervals respectively |

## A signed expansion for the fully shared case

There is a way to retain some cancellation when the binomial
numerator no longer cancels. In this section remove the private
row and replace \((m!)^{k/m}/k!\) in \(H_m\) by \(\binom mk\).
Keep \(U_m=c_{m,1}/m\) with these new coefficients. Work through
degree \(m\). Define the diagonal operator and series
\[
 {\cal D}_m z^j=\frac{(m)_{\underline j}}{m^j}z^j,\qquad
 A_m={\cal D}_m^{-1}H_m,\qquad
 B_m=-\frac1m\log{\cal D}_m(A_m^{-1}),
\]
where the underlined factorial is falling and \(A_m^{-1}\) denotes
the reciprocal series. The positive slot law above gives \(A_m\),
because removing the multiplier removes \(1-k/m\) in the coefficient
ratio.

**Lemma.** The coefficients of \(B_m\) are nonnegative and
majorize the absolute coefficients of \(m^{-1}\log H_m\).
More precisely, for a positive slot graph \(G\) on \(j\) labels
let \(W_m(G)\) be its edge and list weight, \(e\) the edge count
and \(r\) its number of connected components. There are nonnegative
integers \(a_q(G)\), independent of \(m\), such that
\[
 [z^j]\frac1m\log H_m
  =\sum_G(-1)^{r-1}\sum_{q=1}^{j-r+1}
 \underbrace{\frac{U_m^j W_m(G)}{j!}\,a_q(G)
           \frac{(m)_{\underline q}}{m}}_{V_m(G,q)} .           \tag{7}
\]
Removing the displayed sign gives exactly \([z^j]B_m\).
Thus the single reciprocal and diagonal operation sum an absolute
bound after cancellation inside each fixed positive graph.

To prove this, introduce a variable \(t\) marking each connected
component of the positive graph. Its series is
\(\exp(t\log A_m)\). Applying \({\cal D}_m\) amounts to choosing
one of \(m\) independent uniform colors per vertex and requiring
all colors distinct. First require distinct colors within each
component. For a coloring satisfying that condition let \(F\) be
the graph on components joining two if their color sets intersect.
Enforcing the remaining exclusions means summing
\((-1)^{|E'|}\) over edge subsets of \(F\). Taking the log retains
precisely the connected spanning choices on the components.
Indeed the augmented graph factors over its connected pieces,
including the color choices, since different pieces can reuse
colors when no exclusion edge is selected between them.

For this hard exclusion the connected alternating sum equals
\((-1)^{r-1}\) times a nonnegative integer. This is the tree
partition identity in [Fernández and Procacci, Proposition 5](https://arxiv.org/pdf/math-ph/0605041).
Directly, order the edges and group connected choices by their
greedy spanning tree. For a fixed tree the optional edges are
exactly those later than all edges on their tree path. Summation
over the optional edges gives zero unless there are none. For
\(r=1\) the empty tree contributes one.

Group vertex colorings by their partition into \(q\) color classes.
There are \((m)_{\underline q}\) assignments for a fixed partition.
The incidence graph of components and classes has \(r+q\) vertices
and \(j\) edges and must be connected, hence \(q\le j-r+1\).
Sum the surviving tree counts over these partitions to obtain
\(a_q(G)\). The color denominator \(m^j\) cancels the \(m^j\)
in the slot series. Setting \(t=1\) gives (7), and setting \(t=-1\)
and negating gives the asserted majorant.

For an adjacent-order bound take \(n\ge14,\ j\le n\) and
\(X\le y\) in the chosen orientation. For \(V_n>0\) put
\(p=e-q+1\ge0\). Then
\[
 \frac{V_N}{V_n}
 =\left(\frac{U_N}{U_n}\right)^j\frac n{N-q}
                  \prod_{\rm edges}\frac{\rho_N}{\rho_n}.
\]
In particular, with \(C_q=\log(n/(N-q))-(q-1)\log(N/n)\),
\[
 C_q-p\log(N/n)-\frac{11yj}{10nN}-\frac{e}{n(n-1)}
 \ \le\ \log\frac{V_N}{V_n}\
 \le C_q-p\log(N/n)+\frac{e\sqrt y}{nN}.
\]
Use the [shared first-factor derivative](MULTIVARIATE_SHARED_LOG_HALVES.md#the-two-expansions)
and the edge comparison in (4), which needs only \(l/a_i<1\)
on decreasing rows. Zero weights vanish at both orders. Unlike
the unsigned slot estimate, this comparison keeps the number
of distinct colors. It does not bound the cancellation **between**
different component counts sharply enough here to deduce a further
angular range. For one private unit the opposite endpoint estimates
still require a convergent geometric majorant. The
[intermediate intervals](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
remain open in general.
