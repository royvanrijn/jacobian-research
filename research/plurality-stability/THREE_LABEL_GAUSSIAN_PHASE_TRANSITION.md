# A first-order transition for three equal Gaussian cells

The regular tripod loses global optimality while it is still a strict local maximum. The competing partition has a vertex more than one standard deviation from the origin. Its two larger first moments have equal length. The symmetry here is a conclusion of the optimization over **all** measurable partitions.

## 1. Statement

Let $\gamma$ be standard Gaussian measure in any dimension $d\ge2$. For a partition into three cells of mass $p=1/3$ write
$$
 b_i=\int_{A_i}x\,d\gamma,\quad t_i=\|b_i\|^2,\quad
 \mathcal F_c=\sum_i e^{ct_i},\quad V(c)=\sup\mathcal F_c.
$$
Write $\varphi,\Phi$ for the standard normal density and distribution function. Set $u_*=3/(8\pi)$ and $H=\varphi(\Phi^{-1}(2/3))^2$. The tripod has all $t_i=u_*$. Directional thresholding gives $t_i\le H$.

Define $\mathcal A_r$ in a plane with coordinates $(x,y)$ by taking two cells
$$
 \{\pm x>0,\ y>r+|x|\cot\beta\}
$$
and their complement. Here $r\ge0$ and $\beta=\beta(r)$ is the unique angle in $[2\pi/3,\pi)$ giving equal masses. Thus $\mathcal A_0$ is the tripod. Extend along all unused coordinates. Throughout, uniqueness allows orthogonal changes of coordinates, permutations and null sets.

There is a single transition with
$$
 29.660739599<c_*<29.660739600,\qquad
 1.0747633649<r_*<1.0747633650.
$$

| Parameter | All maximizing partitions |
|---|---|
| $0<c<c_*$ | $\mathcal A_0$ |
| $c=c_*$ | $\mathcal A_0$ and $\mathcal A_{r_*}$ |
| $c>c_*$ | $\mathcal A_r$ at the unique $r>r_*$ solving $c(r)=c$ in Section 4 |

The derivative of $V$ jumps upwards at $c_*$. The tripod remains a strict local maximum modulo symmetries in Gaussian symmetric difference up to, but excluding, $c_{\rm loc}\in(37.73158994,37.73158995)$. It fails to be locally maximal at and above that value.

For $m$ equicorrelated observations the relevant parameter is $c=9m^2\rho/2$. In the window $c=c_*+\lambda/m+o(m^{-1})$, asymptotically optimal partitions to error $o(3^{-m}/m)$ select the tripod for $\lambda<\lambda_*$ and the displaced partition for $\lambda>\lambda_*$, where
$$
 305.1838<\lambda_*<305.1841.
$$
Section 6 gives the precise expansion and the meaning of selection. Sections 7–8 show that exact finite maximizers exist, are planar and must have a nonconvex cell on the displaced side for large $m$. The [finite-sample transition](FINITE_THREE_LABEL_GAUSSIAN_TRANSITION.md) gives the unique curved branch, its first displacement and the exact first switch for all sufficiently large $m$.

The [weak-correlation analysis](GAUSSIAN_FINITE_AGREEMENT_AND_TRANSITION.md), Sections 2–3, gives the leading reduction, the tripod bound for small $c$, a single crossing, and strict suboptimality of parallel slabs at any finite $c>0$. The equal-cell first-moment theorem in the [retained source](sources/zhang-equal-gaussian-cells-ebfd905.md), Theorem 1, treats the sum of squared lengths. Its affine assignment argument in Section 2 is useful here. The exponential objective gives **unequal** multipliers, so the rigidity argument for the sum does not settle this problem. We derive the weighted equations below. Two compact ranges require [directed interval calculations](check_three_label_transition.py). This is an internal computer-assisted proof awaiting independent review.

## 2. Why a maximizer is a planar fan

The three moments sum to zero. Rotate their span into a fixed plane and condition the indicators on that plane. The resulting fractions are nonnegative, sum to one, have masses $p$ and retain the same moments. These constraints on fractions define a weakly compact set in the product of three Gaussian $L^2$ spaces, and moments are weakly continuous. Maximize first in this relaxation.

For $c>0$ the objective is strictly convex in the list of moment vectors. At a maximizer the assignment also maximizes the tangent functional $\sum_i v_i\cdot b_i$ with sites $v_i=e^{ct_i}b_i$. Tied sites would have identical moments by radial injectivity. Split their pooled density at a median in any coordinate. This preserves the tangent value and produces different moments, contradicting strict convexity. For distinct sites minimize
$$
 \tfrac13\sum_i d_i+\mathbb E\max_i(v_i\cdot X-d_i)
$$
over prices with $\min_i d_i=0$. The expression is coercive in this gauge since the expected maximum is nonnegative. It is invariant under common shifts. Ties are null, so the derivatives at a minimum give equal masses. Pointwise maximization now forces every optimal tangent assignment to be this deterministic affine partition. This proves attainment in the plane and forces the original indicators to agree almost everywhere with the planar rule.

Collinear sites give parallel quantile slabs, excluded by the repaired tilt in Section 3 of the weak-correlation analysis. Three noncollinear sites give three sectors at a common vertex, each opening strictly between zero and $\pi$. At the origin balance gives exactly the tripod.

Let $f_i$ be the Gaussian line integral on the ray separating $j,k$, and $\omega_i$ the opening of cell $i$. Put $w_i=e^{-ct_i}$. Gaussian integration by parts expresses $b_i$ as the sum of the two inward unit normals times the corresponding line integrals. Thus the Laplacian with edge weights $f_i/\|v_j-v_k\|$ sends the two columns of site coordinates to the corresponding columns of moments. So does
$$
 \operatorname{diag}(w)-ww^\top/\sum_i w_i
$$
since $\sum_i w_i v_i=0$. Both kill the constant vector. These three inputs form a basis, so the matrices agree. Consequently $\|v_j-v_k\|$ is proportional to $f_i w_i$ with the same factor for all three edges. The internal triangle angle at site $i$ is $\pi-\omega_i$. The sine law gives the necessary condition
$$
 \log(f_i/\sin\omega_i)-ct_i=\text{constant}. \tag{1}
$$

## 3. Excluding asymmetric winners

Move the vertex by rotation to $(0,r)$ with $r>0$. Measure angles clockwise from the upward direction. For $0\le\theta\le\pi$, the line integral and angular density are
$$
 \kappa(r)=e^{-r^2/2}/(2\pi),\quad
 f(r,\theta)=\varphi(r\sin\theta)\Phi(-r\cos\theta),\quad
 g(r,\theta)=\kappa(r)-r\cos\theta\, f(r,\theta).
$$
Indeed, integrate $\kappa(r)\exp(-s^2/2-rs\cos\theta)$ for $s\ge0$ for the first, and multiply the integrand by $s$ for the second. Both increase strictly in angle. Direct differentiation gives
$$
 f_\theta=r\sin\theta\,g,\qquad f_r=-r\sin^2\theta\,f-\kappa\cos\theta.
$$
The mass from angle zero to $\theta$ is
$$
 m(r,\theta)=\int_0^\theta g(r,z)\,dz
 =\theta/(2\pi)-\sin\theta\int_0^r f(v,\theta)\,dv.
$$
The second identity follows by differentiating the mass of $x>0,\ y>r+x\cot\theta$ in $r$. Its angular inverse $Q_r$ on $[0,1/2]$ increases in mass and is nondecreasing in radius, with radius derivative $\sin\theta\,f/g$.

Reflect if necessary so the ray nearest the upward direction has nonnegative angle $t$. Equal increments of mass give angles $t,a,-b$ with
$$
 t=Q_r(u),\qquad a=Q_r(1/3+u),\qquad b=Q_r(1/3-u),\qquad 0\le u\le1/6.
$$
Indeed the nearest ray in angle is nearest in mass by reflection symmetry. Since $b\ge t$ and $v=b+t<\pi$, we have $t<\pi/2$ and $u<\Phi(-r)/2$. The sum $b+t$ is nondecreasing in $u$ since its derivative is $1/g(t)-1/g(b)$, suppressing the radius. Put
$$
 h=(a+b)/2,\quad e=t-(a-b)/2,\quad
 S=\sin h,\quad C=-\cos h,\quad w=a-t=h-e,\quad v=h+e.
$$
We have $h\ge2\pi/3$ by the mass formula. Also $e(0)=0$ and $e'>0$ in the interior by the same monotonicity of $g$. Thus $2h-\pi<w\le h$, giving $\sin w\ge S$. Put $l=f(t), F=f(a), G=f(b), L=F+G$. By summing inward normals, the squared moments opposite $-b,a,t$ respectively are
$$
 x=F^2+l^2-2Fl\cos w,\quad z=G^2+l^2-2Gl\cos v,\quad
 q_0=(F-G)^2+4FGS^2.
$$
Assume $u>0$. By (1),
$$
 c(z-x)=\log\frac{F\sin w}{G\sin v},\qquad
 c(x-q_0)=\log\frac{2GSC}{l\sin w}\le\log(2G/l). \tag{2}
$$

To retain strict signs near both symmetry axes define
$$
 D=(F-G)/(ru),\quad E=e/(ru),\quad X=E\,\operatorname{sinc}(e),\quad y=\cos e,
$$
where $\operatorname{sinc}(e)=\sin(e)/e$ with value one at zero. Then
$$
 \begin{aligned}
 n&=(F\sin w-G\sin v)/(ru)=DSy+LCX,\\
 s&=F\sin w+G\sin v=LSy+ruDC\sin e,\\
 \Delta&=(z-x)/(ru)=2lLSX-D(L+2lCy).
 \end{aligned}
$$
Both $n,s$ are positive. The lower bound $\log(A/B)\ge2(A-B)/(A+B)$ for $A>B>0$ forces $\Delta>0$ and $c\ge 2n/(s\Delta)$. For any positive lower bound $k$ so obtained we can exclude a winner by either test
$$
 x>q_0,\quad k(x-q_0)>\log(2G/l)
 \qquad\text{or}\qquad
 \sum_{j\in\{x,z,q_0\}} \exp(k\min(0,j-0.13220479))<2. \tag{3}
$$
Count the three terms with multiplicity. The first contradicts (2). The second bounds the score divided by $e^{cH}$ using $H>0.13220479$ and $j\le H$. Slabs already give $2+e^{-cH}$ in those units.

For $r\ge2$ we have $m(r,b)>0.32$ and $b>\pi/2$. This sector is contained in the halfspace of mass $\Phi(-r\sin b)$, and $\Phi(-1/2)<0.31$. Hence $\sin a\le\sin b<1/(2r)$, $S<1/(2r)$, $C>0.96$, and
$$
 0.34<\varphi(1/2)\Phi(\sqrt{15/4})<G\le F<0.4,\qquad
 \varphi(0)\Phi(-r)\le l\le0.2e^{-r^2/2}.
$$
The last upper bound uses $\cos t\ge0$ in the line integral. Now $w>2h-\pi>\pi/2$, so $x-q_0>0.34^2-0.06^2-4(0.4)^2/16>0.07$. Integration by parts gives $\Phi(-r)\ge\varphi(r)/(r+1/r)$. Therefore
$$
 0.07c<\log(2G/l)\le r^2/2+\log(6(r+1/r))\le1.2r^2
$$
by evaluation at two and differentiation. But $n\ge LCX$, $s\le L$ and $\Delta\le2lLSX$ force $clLS\ge C$, impossible since $clLS<1.38r e^{-r^2/2}<0.96$. These geometric and logarithmic bounds also hold at $u=0$ wherever they do not use (2).

On $0<r\le2$ the interval proof in Section 5 excludes every box by $\Delta\le0$ or (3). Thus every noncentral winner has $u=0$.

## 4. The symmetric family and the jump

Here $a=b=\beta=Q_r(1/3)$, $t=0$, $F=G$, $l=\varphi(0)\Phi(-r)$, $S=\sin\beta$, $C=-\cos\beta$ and $g=\kappa+rCF$. The side moments are $(\pm A,B)$ and the bottom moment is $(0,-2B)$, where
$$
 A=l+CF,\quad B=SF,\quad T=A^2+B^2,\quad Q=4B^2,\quad
 R=T-Q,\quad P=\log(2CF/l).
$$
All primes here denote total radius derivatives. We have
$$
 \beta'=SF/g,\quad F'=\kappa C,\quad l'=-\kappa,\qquad U=F^2/g-\kappa>0.
$$
For the strict sign, write $F^2$ as a double integral and fix the sum $s$ of the two integration variables. On the interior of the segment the sum of their squares is strictly less than $s^2$. Replacing it by $s^2$ gives exactly $\kappa g$ after integrating over the segment. Consequently
$$
 A'=S^2U,\quad B'=-CSU,\quad T'=2l S^2U,\quad Q'=-8CF S^2U,
 \qquad P'=\kappa C/F+S^2 F/(Cg)+\kappa/l>r.
$$
The last inequality follows from $r\Phi(-r)<\varphi(r)$. Both $P,R$ vanish at zero and increase strictly. The derivative of $2e^{cT}+e^{cQ}$ is
$$
 4c l S^2U e^{cQ}\big(e^{cR}-e^P\big).
$$
Thus for $r>0$ its sign is that of $c-c(r)$, with
$$
 c(r)=P/R,\qquad c_{\rm loc}=c(0+)=P'(0)/R'(0),\qquad
 J=P'R-PR'.
$$
The sign of $c'(r)$ is that of $J$. For $r\ge3$ the preceding tail estimates give $P\le1.2r^2$, $R>0.07$ and
$$
 R'=2S^2U(l+4CF)<0.34/r^3
$$
by $U<F/(rC)$ and $l\le0.2e^{-r^2/2}$. Hence $J>0$ there. Also $c(r)\to\infty$ since $R\le H$ and $P'>r$.

On the compact part the interval signs are
$$
 \begin{array}{c|cccc}
 r &[0,0.1]&[0.1,0.6]&[0.6,0.8]&[0.8,3]\\ \hline
 &J''<0&J<0&J'>0&J>0.
 \end{array}
$$
Since $J(0)=J'(0)=0$, there is exactly one positive zero $r_0$ of $J$. The curve decreases to its minimum $28.43812570<c(r_0)<28.43812575$ and then increases. At the minimum parameter the radial score decreases strictly apart from its isolated horizontal tangent. For every larger parameter the only possible global maxima are the center and the unique root on the increasing part. Any root on the strictly decreasing part is a radial minimum.

On the increasing part compare to the center by
$$
 Y(r)=2e^{c(r)(T-u_*)}+e^{c(r)(Q-u_*)}-3.
$$
At $r_0$ this is negative. At any zero with $r>r_0$ the radial derivative at fixed $c$ vanishes. The partial derivative in $c$ is strictly positive by strict convexity of the normalized difference at fixed $r$ and its other zero at $c=0$. Hence $Y'(r)>0$ at every such zero, so there is at most one. The certified opposite signs in Section 5 prove existence. This gives $r_*$ and $c_*=c(r_*)$, all the maximizers in Section 1 and the strict upward jump of the optimal slope.

For local optimality, fix one initial ray direction. Near the tripod a balanced fan depends smoothly on the two coordinates of its vertex, by the positive angular densities and the implicit function theorem. Changing the initial ray cyclically and rotating it back preserves the score. At zero its derivative on vertex coordinates is rotation by $120$ degrees up to sign of the angle. Hence the gradient vanishes and the Hessian is scalar. Its sign for $c<c_{\rm loc}$ is negative by the radial derivative above and $R'(0)>0$. For $c\ge c_{\rm loc}$ the symmetric score increases immediately since $c(r)<c_{\rm loc}$ for small $r>0$.

This local argument extends to measurable competitors. For partitions converging in measure to the tripod the moments and tangent sites converge, by Cauchy–Schwarz. Replace each partition by the balanced affine assignment for its sites, increasing the score weakly by convexity, strictly unless the assignment already agrees almost everywhere. The normalized minimizing prices remain bounded by coercivity. Every limiting price vector minimizes for the regular sites. Their balanced assignment is the tripod, by pointwise optimality at zero prices and uniqueness almost everywhere. Its common vertex forces equal prices. Thus the new fans, in their site planes, have vertices tending to zero. This proves strict local optimality modulo symmetries.

## 5. What the interval proof checks

All rational endpoints and tests are in the [checker](check_three_label_transition.py). The [output](three_label_transition_checks.txt) records accepted strip counts and final enclosures. The only floating-point search proposes angles. Every proposed value is checked by a residual bound.

**Angular quantiles.** For $0\le r\le3$ expand the integral in the mass formula in $z=\cos\theta$. Through degree 95 it is
$$
 \sum_{i=0}^{95}(-z)^i I_i J_i,\qquad
 I_i=\int_0^r \kappa(s)s^i\,ds,\qquad
 J_i=\frac1{i!}\int_0^\infty e^{-x^2/2}x^i\,dx.
$$
Integration by parts gives $I_i=(i-1)I_{i-2}-\kappa(r)r^{i-1}$ and $J_i=J_{i-2}/i$ for $i\ge2$. On $|z|\le2$, completing the square inside the line integral bounds the full analytic function by $3\varphi(0)e^{27/2}<2^{23}$. The Cauchy coefficient estimate bounds the omitted sum on $|z|\le1$ by $2^{24}/2^{96}$. Include this error in the absolute mass residual and divide by $g(r,0)>0$ to enclose the angular error. Monotonicity then encloses angles on boxes by two corners. The cap lower bound uses $\Phi(0.43072730)>2/3$.

**Asymmetry.** Start with strips $[i/M,(i+1)/M]$ of radii at $M=100$ and mass cells $[j/(6N),(j+1)/(6N)]$ at $N=80$. A failed strip is bisected and $N$ doubled for its children. The rest of a strip is skipped only when $u>\Phi(-r)/2$ or $b+t>\pi$ is certified, using monotonicity.

To avoid division by $ru$, enclose $D,E$ by the respective averages over the prefix $[0,u]$ of
$$
 \sin a+\sin b,\qquad
 \frac1{2g(t)}
 \left(\frac{\cos t\,l-\cos a\,F}{g(a)}
       +\frac{\cos t\,l-\cos b\,G}{g(b)}\right).
$$
Indeed, differentiate $F-G$ and $e$ in mass using $f_\theta=r\sin\theta\,g$ and $g=\kappa-r\cos\theta\,f$. Both differences start at zero. In the first cell use the integrand range itself. In later cells take the interval hull of the preceding full prefix average and the average including the full current cell. For any partial cell the weighted average lies in that hull by varying its weight from zero to one with any admissible integrand average. Intersect the resulting $ruE$ enclosure with the direct angle expression. Check positivity of $n,s$. Where $\Delta$ has a positive upper bound, substitute that upper bound in $2n/(s\Delta)$ and round down to obtain $k$ for (3).

**Radial signs.** Start at width $1/100$ and bisect as needed. For each radius interval, enclose $\beta$ at its ends and recursively compute its Taylor coefficients through order three from $\beta'=SF/g$. This encloses the derivatives at every point of the interval. Use truncated series for $P,R$ and read the first three coefficients of $J$ to certify the sign table. Separate endpoint tests give opposite signs, negative then positive, for
$$
 \begin{aligned}
 J &: \quad 0.69647118217,\quad 0.69647118221,\\
 Y &: \quad 1.07476336491,\quad 1.07476336495.
 \end{aligned}
$$
Substitution on the enclosed intervals bounds the minimum and the crossing parameter, using monotonicity for the latter. The remaining comparisons check $c_{\rm loc}$, the constants for the analytic tails and the correction in Section 6.

## 6. Which shape survives in the finite-sample window?

Let $X,Z_1,\dots,Z_m$ be independent standard Gaussian vectors, $Y_j=\sqrt\rho X+\sqrt{1-\rho}\,Z_j$, and $M$ the probability all $Y_j$ have the same label. Write
$$
 D_i=\int_{A_i}(xx^\top-I)\,d\gamma,\qquad
 G_c=\sum_i e^{ct_i}\left(2c^2p\, b_i^\top D_i b_i-ct_i-2c^2t_i^2\right).
$$
For $c=m^2\rho/(2p^2)$ in a fixed bounded nonnegative interval, uniformly over dimensions and partitions,
$$
 3^m M=\mathcal F_c+m^{-1}G_c+O(m^{-2}). \tag{4}
$$

For a single cell suppress the subscript and set $W=m(\Pr(Y_1\in A\mid X)/p-1)$. By the Hermite expansion and concentration argument of Section 2 of the [weak-correlation analysis](GAUSSIAN_FINITE_AGREEMENT_AND_TRANSITION.md),
$$
 W=\alpha+\delta/m+O_{L^2}(m^{-2}),\qquad
 \alpha=\sqrt{2c}\, b\cdot X,\qquad
 \delta=cp(X^\top D X-\operatorname{tr}D).
$$
Indeed the quadratic projection of the indicator is $(X^\top D X-\operatorname{tr}D)/2$, by Gaussian fourth moments. Degrees at least three cost at most $m\rho^{3/2}/p$ in $L^2$. Both $W,\alpha$ have uniform subgaussian tails. The quadratic projection has bounded $L^8$ norm uniformly too. Its $L^2$ bound controls the sum of squares of the eigenvalues of $D$. After diagonalization, expanding the eighth moment of the sum of independent centered terms leaves only multiplicities at least two, each power sum bounded by the corresponding power of the Euclidean norm. Thus interpolating the remainder between $L^2$ and $L^8$ gives $O(m^{-10/9})$ in $L^3$, so $\|W-\alpha\|_3=O(m^{-1})$.

For $v\ge-m$,
$$
 \left|(1+v/m)^m-e^v(1-v^2/(2m))\right|
 \le C e^v(|v|^3+v^4)/m^2.
$$
For $|v|\le m/2$ expand $m\log(1+v/m)-v$ through its quadratic term and use the exponential remainder on the negative axis. Outside, bound $(1+v/m)^m$ by $e^v$. In expectation the remainder is $O(m^{-2})$. Expanding $e^W$ at $\alpha$ costs at second order at most a constant times $\mathbb E[(e^W+e^\alpha)(W-\alpha)^2]=O(m^{-2})$ by Hölder. Replacing $W^2 e^W$ by $\alpha^2 e^\alpha$ costs $O(m^{-1})$ by Cauchy–Schwarz. Thus the correction per cell is $\mathbb E[e^\alpha(\delta-\alpha^2/2)]/m$. Shifting the Gaussian mean by $\sqrt{2c}\,b$ gives (4).

Write $F'_j=\partial_c\mathcal F_c(\mathcal A_j)|_{c_*}$ and $G_j=G_{c_*}(\mathcal A_j)$ for $j=0,r_*$. For $c=c_*+\lambda/m+o(m^{-1})$,
$$
 3^m\sup M=3e^{c_*u_*}+
 \frac1m\max_{j=0,r_*}(\lambda F'_j+G_j)+o(m^{-1}). \tag{5}
$$
To justify the upper bound take partitions within $o(m^{-1})$ of the normalized supremum. By (4) they maximize the limiting objective up to $o(1)$. Rotate the moment planes and pass to a weakly convergent subsequence of fractions as in Section 2. Every limit is a deterministic winner, so weak convergence against its indicators gives convergence in Gaussian symmetric difference to the corresponding cylinders, even when the dimensions vary. Also $b_i^\top D_i b_i$ converges, since it uses only the projected quadratic moments in that plane. Taylor expansion in $c$ is uniform by the moment bounds. Dropping the nonpositive leading deficit now proves the upper bound along each such subsequence. Testing the two fixed partitions gives the reverse inequality. The compactness argument also gives convergence to the maximizing set for any fixed positive limiting $c$ at normalized error $o(1)$.

Since $F'_{r_*}>F'_0$, the switch in (5) occurs at
$$
 \lambda_*=(G_0-G_{r_*})/(F'_{r_*}-F'_0).
$$
For the calculation, the right side cell has
$$
 D_{xx}=CSg,\quad D_{xy}=S^2g,\quad D_{yy}=S(rF-Cg).
$$
Indeed integrate the coordinate times the inward normal against Gaussian line measure. On the inclined ray the coordinates are $(sS,r-sC)$ and the normal is $(C,S)$. The vertical ray contributes zero to the displayed entries using the second normal component for $D_{xy}$. Reflection gives the left cell and the bottom has $D_{yy}$ equal to minus twice the side value. Substitution, dividing both differences by $e^{c_*u_*}$, gives the positive interval in Section 1.

Consequently any sequence achieving (5) to $o(m^{-1})$ in normalized units converges modulo symmetries to the unique selected shape away from $\lambda_*$. At the exact limiting threshold the tripod is selected. At $\lambda_*$ both fixed shapes attain this expansion. Section 9 of the [finite-sample analysis](FINITE_THREE_LABEL_GAUSSIAN_TRANSITION.md) resolves the next scale. This describes asymptotic selection without assuming any finite-sample optimizer is a fan.

## 7. Exact finite optimizers live in the plane

For every finite $m\ge2$ and $0<\rho<1$, the maximum of $M$ exists in each finite dimension. With any $k$ prescribed positive masses, every maximizer depends only on the span of its first moments, hence on at most $k-1$ coordinates. In particular for triples the maximum in every $d\ge2$ equals the planar one.

For $m=2$ compare [Heilman and Tarter, Theorem 1.9 and Lemma 5.5](https://arxiv.org/pdf/2011.05583). We adapt the [bulk translation argument](GAUSSIAN_SPECTRAL_DIMENSION_REDUCTION.md) to a power of a conditional probability. The resulting formula has a positive weight depending on the cell itself.

Put $s=\sqrt\rho$ and $T_s f(x)=\mathbb E f(sx+\sqrt{1-s^2}Z)$ with $Z$ standard Gaussian. For the fractions $f_i$ of a relaxed partition put $P_i=T_s f_i$. Maximize $\sum_i\int P_i^m\,d\gamma$. The relaxation is weakly compact as in Section 2. In fixed dimension $T_s$ is compact and injective by its Hermite eigenvalues $s^j$ with finite multiplicities. Strong $L^2$ convergence after smoothing gives convergence of the powers in $L^1$ by boundedness. Strict convexity forces every optimizer to be extreme, hence ordinary. Indeed two fractions bounded below on a common positive-measure set permit opposite small transfers on equal halves of that set.

The tangent scores divided by $m$ are $H_i=T_s(P_i^{m-1})$. There are prices $d_i$ such that an optimizer chooses pointwise maxima of $h_i=H_i-d_i$. To see this, the optimizer maximizes the tangent assignment for its masses. The best linear value as a function of masses is finite and concave by mixing fractions. A supporting supergradient at the interior prescribed masses supplies the prices, giving unrestricted pointwise maximization.

Let $v$ be perpendicular to all first moments, $D=\partial_v$, and $f_i^t(x)=f_i(x+tv)$. Consider
$$
 \mathcal L(f)=\sum_i\int\big((T_s f_i)^m-m d_i f_i\big)\,d\gamma .
$$
Then $\mathcal L''(0)\le0$ along this translation. Here is the volume repair in detail. Each mass error is $O(t^2)$ by differentiating the shifted Gaussian density. The essential closures of the cells cover the connected ambient space, so their intersection graph is connected. At any meeting point the corresponding continuous adjusted scores tie for the maximum. For each oriented edge of a spanning tree take a bounded patch of positive measure in its source cell where the target score is within $\epsilon$ of the source. Route the mass errors along the tree. The translated patches still have measures bounded below for small $t$, and disjoint subsets of the required masses can be chosen by nonatomicity. Total transfer is $O(t^2)$ independently of $\epsilon$. The translated partition has adjusted scores converging uniformly on these patches to the original ones, since $T_s f_i^t(x)=P_i(x+tv/s)$ and $P_i$ have bounded derivatives. By convexity the change from the repair is bounded below by the tangent change, at least $-O(\epsilon t^2)-o_\epsilon(t^2)$. The repaired partition cannot improve $\mathcal L$. Apply this for both signs of $t$ and let $\epsilon$ decrease to zero.

To compute the derivative, the locally Lipschitz function $\max_i h_i=\sum_i f_i h_i$ has derivative $\sum_i f_i D h_i$ almost everywhere by first-order contact. Thus $\sum_i h_i D f_i=0$ in distributions. With Gaussian pairing and $D^*=v\cdot x-D$, this gives
$$
 \sum_i\langle D^2 f_i,h_i\rangle
 =\sum_i\langle D f_i,D^* h_i\rangle
 =-\sum_i\langle D f_i,D H_i\rangle
 =-(m-1)\sum_i\int P_i^{m-2}(D P_i)^2\,d\gamma .
$$
For the last equality use $D T_s=sT_s D$, self-adjointness, and $T_s D f_i=D P_i/s$. The latter also follows by differentiating the translated convolution. The distributional pairings can be cut off on expanding balls and integrated by parts, since the functions $f_i$ are bounded, the smoothed functions have bounded derivatives of each fixed order and the weight is Gaussian.

The remaining term of the second derivative comes from differentiating the power twice. We obtain
$$
 \left.\frac{d^2}{dt^2}\mathcal L(f^t)\right|_{t=0}
 =m(m-1)(s^{-2}-1)\sum_i\int P_i^{m-2}(D P_i)^2\,d\gamma .
$$
Consequently $D P_i=0$ since $P_i>0$. Injectivity applied to $T_s f_i^t=P_i$ now yields translation invariance along $v$. Applying this in a basis of the orthogonal complement proves the assertion.

## 8. The displaced fan cannot be an exact finite optimizer

For finite $m\ge2$, $0<\rho<1$ and three equal masses in $d\ge2$, **any maximizer with three convex cell representatives is the centered tripod**. This gives a geometric distinction between an exact optimizer and its limiting shape.

By Section 7 work in the plane. Convex representatives descend by taking almost any parallel slice of the cylinders. The following adapts [Heilman, Mossel and Neeman, Lemma 4.1 and Corollary 5.1](https://arxiv.org/pdf/1403.0885#page=11) and the [two-observation convex-cell argument](THREE_CELL_GLOBAL_OBSTRUCTIONS.md) to the conditional unanimity of all remaining observations.

Choose a separating line for each pair of convex interiors. Up to boundaries each cell is the intersection of its two halfplanes, since these intersections have disjoint interiors and contain a full partition. If the lines are parallel we have slabs, excluded by [the strip perturbation](GAUSSIAN_FINITE_AGREEMENT_AND_TRANSITION.md). Otherwise orient the separating forms $L_{12},L_{23},L_{31}$ positively toward the first index. The affine image of the plane under these forms is a plane in three-space missing the two strictly signed orthants where all entries have the same sign. Either orthant would give an open set with no winning label. The image plane must therefore have a normal of one weak sign and offset zero. Indeed a mixed-sign normal meets both orthants at any offset, and a nonzero offset with a one-sign normal meets one of them. Thus the lines concur. Each cell is a sector of opening at most $\pi$, including the possibility of a halfplane.

On each shared ray the difference $H_i-H_j$ is constant by the price condition. Gaussian convolution of a bounded function is real analytic, by extending its shifted kernel locally to complex arguments with an integrable majorant. Thus the difference is constant on the entire supporting line. Now $H_i(x)$ is the probability that all other observations lie in cell $i$ given $Y_1=x$. Their joint conditional law has mean $\rho x$ in each coordinate block and a fixed nonsingular covariance.

If a cell is a halfplane, take one of its two boundary rays shared with a smaller sector. Its own conditional score is constant on the line. The adjacent sector score is positive there but tends to zero going to infinity along the opposite ray, a contradiction. Otherwise both adjacent sectors have angle less than $\pi$. Going backwards along their common line sends both probabilities to zero. Going forwards sends each to the corresponding halfplane probability since the other constraint recedes to infinity. Thus the two halfplane probabilities must be equal. For a line $n\cdot x=a$ with unit normal $n$, the conditional normal displacements have common mean $(\rho-1)a$ and a centered nonsingular Gaussian fluctuation. By reflection and strict monotonicity of the joint upper-tail probability, equality holds only at $a=0$. Every interface line therefore passes through zero. Balance forces the tripod.

In particular, for all sufficiently large $m$ every exact maximizer has **at least one cell with no convex representative** in each of the following regimes.

- If $c$ tends to a finite limit strictly above $c_*$, the limiting score gap excludes the tripod by (4).
- If $c=c_*+\lambda/m+o(m^{-1})$ with $\lambda>\lambda_*$, (5) gives a strict advantage over the tripod.
- If $c\to\infty$ with $c=o(\log m)$, the absolute error in the earlier weak-correlation reduction vanishes and slabs already beat the tripod.
- If $\rho$ is fixed in $(0,1)$, the tripod loses to slabs for large $m$. For a direct check put $\sigma=\sqrt{1-\rho}$ and $a=\sigma/\sqrt\rho$. Choose $\sqrt3/2<q<1$. For a common planar Gaussian of length at most $2qa\sqrt{2\log m}/\sqrt3$, at least one of the two inward projections for a given tripod sector is at most $\sqrt3/2$ times that length. Its conditional cell probability is at most $\Phi(q\sqrt{2\log m})$. The $m$th power decays faster than any power of $m$ by the Gaussian tail bound. The complementary radial probability is $m^{-4q^2a^2/3}$. In contrast, a halfspace of mass $1/3$ contributes at least $m^{-a^2+o(1)}$ by taking the common normal coordinate above $(\Phi^{-1}(2/3)+\sigma\sqrt{2\log m})/\sqrt\rho$. This proves strict loss.

In the first two regimes the exact optimizers nevertheless converge in measure modulo symmetries to the corresponding **convex** displaced fan. Convergence of cells in measure need not preserve nonconvexity.

## Replay and scope

Run `python3 check_three_label_transition.py` in this directory with assertions enabled, CPython 3.12.3, python-flint 0.8.0 and FLINT 3.3.1. The source sets 220-bit precision. A second internal run at 300 bits gave the same output. A bracket ending at $1.07476336492$ instead of $1.07476336495$ failed the crossing test as expected. The checker refuses disabled assertions. The calculations cover the stated interval inequalities. They do not check the analytic reductions or constitute formal verification.
