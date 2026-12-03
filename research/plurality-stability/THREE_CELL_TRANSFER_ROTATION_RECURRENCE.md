# Rotation constraints on the integer-valued transfer spectrum

Let \(f=1_A\) and \(t=1_T\) be balanced three-label indicators and put
\(e=f-t\), \(D=\gamma(A\ne T)\), and \(M=2D=\|e\|_2^2\).
Every component of \(e\) takes values in \(\{-1,0,1\}\) and has
Gaussian mean zero. Write \(V_m=W_m(e)=\|\Pi_m e\|_2^2\) and
\[
  \mathcal E(\theta)=M-Q_{\cos\theta}(e)
           =\sum_{m\ge1}(1-\cos^m\theta)V_m,\qquad
  Q_q(e)=\langle e,T_qe\rangle .
\]
This is half the expected squared transfer change along a Gaussian
rotation through angle \(\theta\).

## Exact constraint and relation to contact scores

For nonnegative angles \(\theta_1,\ldots,\theta_k\) one has
\[
  \mathcal E\!\left(\sum_{j=1}^k\theta_j\right)
                   \le 2\sum_{j=1}^k\mathcal E(\theta_j).          \tag{TR1}
\]
To see this, take independent standard \(X,Z\) and follow
\(X_\theta=\cos\theta\,X+\sin\theta\,Z\). Each step of angle \(\theta_j\)
has the stationary Gaussian pair law of that angle. For each
coordinate the step differences are integers, so the sum of their
squares is at least the sum of their absolute values. The absolute
endpoint change is at most that sum and at most two. Thus the
endpoint square is at most twice the sum of the step squares.
Sum over coordinates and integrate.

For \(0\le \theta\le \pi/(2k)\), this gives the exact linear row
\[
  \sum_{m\ge1}
    [2k\cos^m\theta-\cos^m(k\theta)-(2k-1)]V_m\le0 .               \tag{TR2}
\]
In a finite retained spectrum through degree \(N\), charge the
missing tail coefficient by its lower bound \(-(2k-1)\), since
\(\cos\theta\ge\cos(k\theta)\ge0\). This gives a valid necessary
affine constraint in the same tail mass used for Parseval.
The factor two in (TR1) accounts for the two possible nonzero
signs of a transfer coordinate. The Boolean rotation triangle inequality omits this factor.
[Kindler and O'Donnell, Theorems 2.4 and 2.9](https://www.cs.cmu.edu/~odonnell/papers/gaussian-noise-sensitivity.pdf)

At \(r=9/10\), use three equal steps and \(s=4r^3-3r=27/125\).
Then
\[
 Q_r(e)\le\tfrac56 M+\tfrac16 Q_s(e)
           \le\tfrac{326}{375}M .
\]
At a simplex tie \(Q_r(e)=2L_r\), where \(L_r\) is the simplex
score regret. Since the simplex is optimal at \(s\), \(Q_s(e)\le2L_s\).
The exact signed spatial constraint is therefore
\[
                           6L_{9/10}-L_{27/125}\le5D .
\]
At \(r=19/20\), use five equal rotations to independence.
Their step angle is \(\pi/10<\arccos(19/20)\), as follows from
\(\cos(\pi/10)^2=(5+\sqrt5)/8\).
The function \(\mathcal E\) is nondecreasing on \([0,\pi/2]\),
so \(M=\mathcal E(\pi/2)\le10\mathcal E(\arccos r)\). Consequently
\[
                            Q_{19/20}(e)\le\tfrac9{10}M .
\]
These improve the bounds \(Q_r(e)\le rM\) at the two rates.
They do not require a smooth or connected competitor.

## Retain the sign-reversal probability

For a pair of angle \(\theta\), define
\[
 \mathcal V(\theta)=\tfrac12\mathbb E\sum_i|e_i(X)-e_i(Y)|,
 \qquad
 \mathcal R(\theta)=\sum_i\mathbb P(e_i(X)e_i(Y)=-1).
\]
For coordinates in \(\{-1,0,1\}\) one has
\(\mathcal E(\theta)=\mathcal V(\theta)+\mathcal R(\theta)\).
The ordinary absolute-value triangle inequality gives
\[
 \mathcal E\!\left(\sum_j\theta_j\right)
      -\mathcal R\!\left(\sum_j\theta_j\right)
    \le \sum_j[\mathcal E(\theta_j)-\mathcal R(\theta_j)].
 \tag{TR4}
\]
Here the extra terms are quadratic pair interactions of the actual
positive and negative transfer sets, with the same labels at both
endpoints.

For \(d_i=\gamma(A_i\setminus T_i)=\gamma(T_i\setminus A_i)\),
independence gives \(\mathcal R(\pi/2)=2\sum_i d_i^2\).
Ordinary balance gives \(\sum_i d_i=D\) and \(d_i\le D/2\):
transfers out of and into a label have disjoint support and both are
contained in the discrepancy set. Therefore \(2\sum_i d_i^2\le D^2\).
Take \(k\) with \(\pi/(2k)\le\arccos r\), use \(k\) equal steps to
independence, and use that \(\mathcal E\) is nondecreasing on
\([0,\pi/2]\). Equation (TR4) yields
\[
             k Q_r(e)\le(k-1)2D+2\sum_i d_i^2.                \tag{TR5}
\]
For an alignment minimizing mismatch over labels, \(D\le2/3\) because
the mean matched mass over permutations is \(1/3\).
At \(r=9/10\) take \(k=4\), giving \(Q_r(e)\le(5/6)2D\).
At \(r=19/20\) take \(k=5\), giving \(Q_r(e)\le(13/15)2D\).
The bound with the actual \(d_i\) applies in any orientation.

For three rotations of angle \(\arccos(9/10)\), the terminal correlation
is \(u=27/125\). Write \(q=2/(1+u)=125/76\).
Using \(\mathcal R(\arccos u)=2\sum_i\langle g_i^+,T_ug_i^-\rangle\)
for \(g_i^\pm=1_{\{\pm e_i=1\}}\), Gaussian hypercontractivity
and Cauchy–Schwarz give
\(\mathcal R(\arccos u)\le2\sum_i d_i^q\le4(D/2)^q\).
Equation (TR4) and the optimality anchor at \(u\) now imply, at a
simplex tie of correlation \(9/10\),
\[
                  3L_{9/10}-L_{27/125}
                         \le 2D+2(D/2)^{125/76}.                \tag{TR6}
\]
This test retains the same spatial score losses at the two rates.
[Gaussian hypercontractivity, Gross, Theorem 1.1](https://doi.org/10.1007/BF02392573)

### A uniform bound from two-set Gaussian noise stability

The two sign sets give the identity
\[
           \mathcal V(\arccos u)
              =2D-\sum_{i,\pm}\langle g_i^\pm,T_ug_i^\pm\rangle .
\]
For \(u\ge0\), Borell's inequality bounds the subtracted term by
\(2\sum_i J_u(d_i,d_i)\), with \(J_u\) the bivariate Gaussian
distribution function in Gaussian mass coordinates.
For fixed \(u<1\), the map \(p\mapsto J_u(p,p)\) is convex,
since its derivative is
\(2\Phi(\sqrt{(1-u)/(1+u)}\,\Phi^{-1}(p))\).
The polytope \(\sum_i d_i=D,\ 0\le d_i\le D/2\) has the permutations
of \((D/2,D/2,0)\) as vertices. Thus
\(\sum_i J_u(d_i,d_i)\le2 J_u(D/2,D/2)\).
For equal angles \(\theta=\arccos r\) and \(u=\cos(k\theta)\ge0\),
equation (TR4) therefore gives
\[
                  k Q_r(e)\le (k-1)2D+4 J_u(D/2,D/2).
                                                                    \tag{TR7}
\]
The ratio \(J_u(p,p)/p\) is nondecreasing by convexity and the value at
zero. In a label alignment with \(D\le2/3\), it suffices to evaluate
\(J_u(1/3,1/3)\). The directed checker uses \(k=3\) up to \(r=93/100\)
and \(k=4\) on \([93/100,19/20]\).
In each interval \(\cos(k\arccos r)\) is nonnegative and increases with
\(r\). The resulting bounds on \(Q_r(e)/(2D)\) are \(17/20\)
on \([9/10,93/100]\) and \(87/100\) on \([93/100,19/20]\).
For the point \(r=9/10\) the same test gives \(81/100\).
These estimates apply to all balanced ordinary partitions. They
exclude a tied partition when its exact \(L_r/D\) exceeds the
corresponding bound.
[Borell, Geometric Bounds on the Ornstein–Uhlenbeck Velocity](https://doi.org/10.1007/BF00532234)

## Uniform lower transfer tails and a finite annulus

For every integer \(N\ge1\),
\[
                       \sum_{m>N}V_m\ge\frac{M}{100\sqrt N}.      \tag{TR3}
\]
For \(N\ge2\), take \(x=\sqrt{3/(2N)}\) and \(\theta=x/6\).
For \(m\le N\), set \(u=1-\cos x\). Then \(mu\le3/4\) and
\[
  1-\cos^m x \ge 1-e^{-mu}\ge \tfrac7{10} m u
        \ge \tfrac7{10}\tfrac{15}{16}\tfrac{m x^2}{2}.
\]
The middle inequality uses
\((1-e^{-z})/z\ge(1-e^{-3/4})/(3/4)>7/10\) for \(0<z\le3/4\).
The last uses \(1-\cos x\ge (1-x^2/12)x^2/2\) and \(x^2\le3/4\).
On the other hand \(1-\cos^m\theta\le m\theta^2/2\).
Thus the low-degree multiplier at \(x\) is at least
\(189/8\) times the one at \(\theta\).
Using \(\mathcal E(x)\le12\mathcal E(\theta)\) in (TR1) yields
\[
  \sum_{m>N}V_m\ge\tfrac{31}{756}\mathcal E(x).
\]
Rotation to independence in \(\lceil (\pi/2)/x\rceil\le2\sqrt N\)
steps and (TR1) give \(\mathcal E(x)\ge M/(4\sqrt N)\), proving
(TR3). The step count uses
\(\pi/\sqrt6+1/\sqrt2<2\).
For \(N=1\), use \(x=1,\theta=1/6\).
The multiplier ratio in degree one is at least 33.
The same reasoning gives \(V_{>1}\ge (7/132)\mathcal E(1)
\ge7M/528>M/100\).

At an actual balanced planar right contact of rate \(r\),
\(P_\gamma(A)<\sqrt{S'_r(T)}\) by the existing normal-flux trace
bound (IB2) and the contact derivative. Rotation subadditivity
for an ordinary partition and the fixed-partition Gaussian
heat-content limit give
\[
 N_{\cos\theta}(A)\le \sqrt{2/\pi}\,P_\gamma(A)\,\theta .
\]
In detail divide the rotation into \(k\) steps, bound the endpoint
disagreement by the event at least one step disagrees, then
let \(k\to\infty\) using (HC2)'s heat-content limit. Also
\(\mathcal E(\theta)\le2[N_{\cos\theta}(A)+N_{\cos\theta}(T)]\)
by the squared difference inequality for \(f-t\). For \(K\ge2\),
take \(\theta=\sqrt{2/K}\). Then \(1-\cos^{K+1}\theta\ge
1-e^{-11/12}\), so
\[
 V_{>K}\le
 \frac{4(\sqrt{S'_r(T)}+P_\gamma(T))}
      {\sqrt\pi(1-e^{-11/12})\sqrt K}.
\]
The simplex has \(P_\gamma(T)=3/(2\sqrt{2\pi})\).
The constant in this upper bound is less than \(61/10\)
at \(r=9/10\) and less than \(69/10\) at \(r=19/20\), by the
explicit simplex derivative. Combine with (TR3) to obtain
\[
 \sum_{N<m\le K}V_m\ge
      \frac{D}{50\sqrt N}-\frac{C_r}{\sqrt K},\qquad
 C_{9/10}=61/10,\quad C_{19/20}=69/10 .
\]
For example, if \(D\ge1/10\) and \(N=5\), choosing
\(K=186{,}050{,}000\) for \(r=.90\), or \(238{,}050{,}000\)
for \(r=.95\), forces at least \(D/(100\sqrt5)\) of the
transfer mass into the annulus. These sizes explain why the
scalar tail estimate by itself gives little computational
leverage at those correlations.

## A diffuse-spectrum obstruction to the positive-rate recurrence

The finite-transfer obstruction from the affine-regret note is
excluded by (TR2): for any nonzero finite transfer spectrum,
\(\mathcal E(k\theta)/\mathcal E(\theta)\to k^2\) as
\(\theta\downarrow0\), which exceeds \(2k\) for \(k\ge3\).
A modification shows the positive-rate family (TR2) still
does not by itself enforce spatial realizability.

Use the same absolute Hermite weights, altered only through
degree four by the deficit polynomial
\(\epsilon s(1-s)(s-a)(s-b)\), with \(77/100<a<b\).
Take the same low-degree aligned scalar multiples of the
target, and let \(U_\epsilon=O(\epsilon^2)\) be their transfer
mass. In every degree \(m\ge5\), take an orthogonal copy
\(u_m\) of the target label triple in the angular harmonic of
order three when \(m\) is odd, or six when \(m\) is even.
These dimensions are available: multiply the corresponding
harmonic homogeneous polynomial by the radial monomial of
degree \(m-3\) or \(m-6\), then project onto chaos \(m\).
The leading homogeneous term is retained. Every simplex
sector has zero coefficient in angular orders divisible
by three, so the copies are orthogonal to the entire rotated
target orbit. Take their label Gram matrices equal to those
of the target as in the finite-degree obstruction.
For a common \(c\in(0,1)\) replace \(t_m\) by
\(c t_m+\sqrt{1-c^2}\,u_m\). Choose \(c\) so that
\[
     2(1-c)\sum_{m\ge5}W_m(T)=2\epsilon-U_\epsilon .
\]
This retains all absolute norms, per-label Parseval and the
nonnegative algebraic overlap matrix. Its transfer tail is
proportional to the simplex's absolute tail. The rotated
affine spectral constraints still hold by the same proof:
the new tail contributes at most \(2\epsilon/\sqrt{11}\)
to every normalized trial rate, its modified cross terms
are proportional to the unchanged reference tail, and
\[
 2(1-c)\sqrt{1-q}\sum_{m\ge5}q^m
             [W_m(T)-\langle t_m,t_m^\theta\rangle]\ge0
\]
is subtracted from the perturbation at every angle. Thus
it never spoils the small-angle cross bound from the first
four altered degrees.

For a positive-rate path with terminal angle \(\eta=\sum_j\theta_j\le\pi/2\),
truncating the simplex sensitivity to \(m\ge5\) preserves the
ordinary subadditivity inequality. For \(0\le b<a<1\), the ratios
\((1-b^m)/(1-a^m)\) decrease in \(m\). Indeed, write them as
\((1-b)/(1-a)\) times the ratio of the two length-\(m\) geometric
sums; the latter ratio is a weighted average of the decreasing
terms \((b/a)^j\). It follows that
\((1-\cos^m\theta_j)/(1-\cos^m\eta)\) is nondecreasing in \(m\).
Thus for each step the ratio of its truncated sensitivity to
the truncated terminal sensitivity is at least the corresponding
ratio for the whole spectrum. Sum over the steps and use the
ordinary simplex subadditivity inequality. Angles zero contribute
zero, and the zero terminal angle is trivial.

The truncated simplex sensitivity is bounded below by \(c_0\theta\)
on \((0,\pi/2]\) for some \(c_0>0\). This follows from the
simplex heat-content limit near zero, since discarded terms are
\(O(\theta^2)\), and from positivity and continuity on the rest
of the compact angle interval. In the factor-two recurrence (TR1)
this gives slack at least \(c_0\,2(1-c)\sum_j\theta_j\) from the high
transfer, of order \(\epsilon\eta\). The first four altered degrees
cost at most \(2U_\epsilon\eta^2=O(\epsilon^2\eta)\) on the other side.
Choose \(\epsilon\) small once and this is absorbed simultaneously
for every positive-rate path and any number of steps. Thus this
diffuse abstract profile satisfies (TR1) for every path of terminal
angle at most \(\pi/2\), the exact spectral and overlap bookkeeping,
the affine bound at all rotations, and all contact and correlation
anchor conditions.

The diffuse profile fails pointwise assignment feasibility.
Its per-label Parseval equality would force a simplex-valued
fractional assignment to be ordinary. If ordinary, its absolute
stability deficit from the simplex would be the prescribed finite
polynomial, so its Gaussian noise sensitivity divided by
\(\sqrt{1-s}\) would have the same finite limit as the simplex's.
The Gaussian heat-content characterization then implies finite
Gaussian perimeter equal to the simplex perimeter. For each cell the
bounded heat-content ratio near zero extends to a bound at all times
by the trivial uniform upper bound for the squared indicator difference. Gaussian
multi-bubble uniqueness would force a simplex, contradicting
the strict loss in its first Hermite weight.

[Gaussian heat-content characterization, Ambrosio–Miranda–Pallara, Theorem 3.2](https://cvgmt.sns.it/media/doc/paper/2601/finepropertiesfin.pdf)
· [Face-area bound (IB2)](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md)
· [Fixed-partition heat-content asymptotics (HC2)](THREE_CELL_HERMITE_CONTACT_BOUNDS.md)
· [Finite-transfer affine obstruction](THREE_CELL_POSTERIOR_HEAD_CLIPPING.md#a-right-contact-obstruction-in-the-spectral-relaxation)

[Directed Gaussian score and annulus constants](check_three_cell_transfer_rotation_recurrence.py)
