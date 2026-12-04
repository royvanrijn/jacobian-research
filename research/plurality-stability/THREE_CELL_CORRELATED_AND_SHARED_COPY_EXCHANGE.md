# Correlated and partly shared copies in a complementary exchange

Suppose \(A\) and the simplex \(T\) are balanced planar
global maximizers at the same positive correlation \(r\).
Embed them in one Gaussian space so their two active
planes are distinct. Either take transverse planes with
an arbitrary nonsingular joint law for the projected
coordinates, or let the planes share one coordinate and
take a nonsingular joint law for the two other coordinates
conditional on the shared one.

For the resulting indicator vectors \(a,b\), put \(D=a-b\).
Any complementary exchange of the form (SX5), with
\(\mathbb E[hD]=0\), satisfies
\[
  S_r(c_+)+S_r(c_-)-S_r(A)-S_r(T)
     =\tfrac12[Q_r(hD)-Q_r(D)]\le0.                            \tag{CX1}
\]
The inequality is strict unless the outputs are the original
two embedded partitions in a fixed order, up to null sets.
The equality expansion only uses \(c_\pm=(a+b\pm hD)/2\);
independence between the source observations is unnecessary.

## Strictness in the presence of a shared coordinate

If equality holds in (CX1), both outputs are global
maximizers. Their active spaces have dimension two.
The spatial distributional Fourier argument in (SX5)
works again. The simplex summand of \(a+b\) has Fourier
support equal to its entire active plane \(F\), and the
other source is supported in its distinct plane \(E\).
At points of \(F\setminus E\) there is no cancellation;
closure gives all of \(F\) in the support of the sum.
As that sum is \(c_++c_-\), its Fourier support is contained
in the union of the two output planes. A two-dimensional
linear space contained in two planes equals one of them.
Interchange outputs so \(c_+\) depends on \(F\).

For transverse source planes, the coordinates of the two
source projections form an invertible linear change with
strictly positive Gaussian density. The separated invariant
translation argument in (SX5) gives \(c_-=a,c_+=b\).

For the common-coordinate case, write \(a=a(u,v)\) and
\(b=b(u,w)\), where the joint Gaussian law of \((u,v,w)\)
has positive density. Then
\[
           c_-(u,v,w)=a(u,v)+k(u,w),\qquad k=b-c_+ .
\]
An invariant translation line
\((u_0,v_0,w_0)\) for \(c_-\) implies, for every \(t\), that
\[
             a(u+tu_0,v+tv_0)-a(u,v)
\]
is constant almost everywhere in \(v\), for almost every
\(u\), by Fubini. A nonconstant ordinary label-valued slice
and its translate by a fixed vector can both take values in
the three simplex vertices only if that vector is zero.
Indeed the difference of two distinct basis vectors uniquely
determines the ordered pair of vertices. Also a constant
added to a slice cannot change whether it is nonconstant.

If \(u_0\ne0\), the set of \(u\) with nonconstant \(v\)-slice
is invariant, up to null sets, under every real translation.
It is of positive measure because \(a\) has active rank two,
so it has full measure. The displayed difference then
vanishes for each \(t\), which makes \((u_0,v_0)\) a nonzero
invariant direction of \(a\). This is impossible. If \(u_0=0\),
iterate the identity at each fixed \(t\) and use boundedness
to see the constant must vanish. Full active rank now gives
\(v_0=0\). Thus the invariant line is the \(w\) direction.
Consequently \(k\) depends only on \(u\). Almost every simplex
slice \(w\mapsto b(u,w)\) uses at least two labels, because
the two opposite ray directions of the line cannot both
lie in one sector of width \(120^\circ\). Directions on a
sector boundary yield the same conclusion for \(u\ne0\).
Since \(c_+=b-k(u)\) is ordinary, the elementary vertex
difference argument forces \(k(u)=0\) almost everywhere.
This proves strictness.

## Exact transfer head for shared inputs

In aligned two-dimensional source coordinates choose the
joint observations so coordinate \(j\) in the first
source has correlation \(\kappa_j\) with coordinate \(j\)
in the second source, with zero off-diagonal correlations.
For transverse planes let \(0\le\kappa_j<1\). In the
partly shared case one of the \(\kappa_j\) equals one and
the other is less than one. The candidate and simplex
coordinate orientations can be chosen independently before
forming this joint embedding.

Write \(a_{i,\alpha},b_{i,\alpha}\) for the normalized
Hermite coefficients in the respective source coordinates.
Then the total ambient degree-\(m\) weight of \(D\) is
\[
 W_m(D)=W_m(A)+W_m(T)
       -2\sum_{|\alpha|=m}\sum_i
                     \kappa^\alpha a_{i,\alpha}b_{i,\alpha}.  \tag{CX2}
\]
This follows from the Hermite cross moment of two
standard coordinatewise correlated observations. In
particular, the cancellation of components depending
only on the exactly shared coordinate is preserved, rather
than replaced by two separate squared weights.

Put \(s_N=D\cdot T_r\Pi_{\le N}D\), with the projection in
the common ambient Gaussian space, and minimize
\[
              I_N=\min_p\mathbb E[-s_N+p\cdot D]_+ .
\]
The price may be restricted to the linear span of the
finitely many nonzero occupied directions \(D=e_i-e_j\).
On this span \(\mathbb E|p\cdot D|\) is an equivalent norm,
and since \(\mathbb E D=0\) the objective is coercive.
The subgradient choice can be purified on ties separately
for each occupied value of \(D\), by atomlessness. It gives
a feasible balanced selector \(h=\operatorname{sgn}(s_N-p\cdot D)\)
off ties. Expansion of (CX1) and retaining the quadratic
head give
\[
 I_N+\tfrac14\|T_{\sqrt r}\Pi_{\le N}[(h-1)D]\|_2^2
       \le \tfrac14\sum_{m>N}r^m W_m(D).                       \tag{CX3}
\]
This is a family of finite constraints on the same pair
\(A,T\). For any fixed orientation the right side approaches
the actual transfer-spectrum tail as both \(\kappa_j\to1\).

## Limits of small changes for fixed nonorthogonal embeddings

The small-exchange result (FX3) extends to the fixed
transverse embedding and to generic partially shared
coordinates. To see the required modification, choose the
simplex normal coordinate \(t\) into \(T_j\) for each pair.
In the transverse setting let the base coordinates be
\(X=(x,s)\), where \(s\) is the simplex tangent. In a partially
shared embedding leave only \(X=x\). If the shared axis is
not parallel to this pair normal, the conditional variance
of \(t\) given \(X\) is a positive constant \(\sigma^2\)
in both cases. In these coordinates the common Gaussian
input splits into the marginal base \(X\) and the independent
standardized normal innovation
\((t-\mu(X))/\sigma\).
Call \(w_\mu(t)=\sigma^{-1}\phi((t-\mu)/\sigma)\)
the conditional normal density. The pinning cost and notation
\(R,M_{ij}\) are those in (FX2). In particular
\(G_{ji}\ge c_r\min(t,1)\).

Set \(\alpha=1/(1+r)>1/2\) and \(\theta=2\alpha-1\).
The joint normal density at the two noisy endpoints,
conditional on the base pair, is bounded by
\[
              C_{r,\sigma}\,w_\mu(t)^\alpha
                                    w_{\mu'}(t')^\alpha.
\]
Indeed, for the standardized innovations the inverse
covariance quadratic form is bounded below by
\((u^2+u'^2)/(1+r)\). On \(0\le t\le1\) set
\[
            g(X)=\int_{B_{ij}(X)\cap[0,1]}w_\mu(t)^\alpha\,dt .
\]
The ratio
\[
          \frac{(\sup_{[0,1]} w_\mu)^{2\alpha}}
               {\inf_{[0,1]} w_\mu}
\]
is bounded independently of \(\mu\), since the coefficient
of \(\mu^2\) in the logarithm for large \(|\mu|\) is
\((1-2\alpha)/(2\sigma^2)<0\). Therefore the elementary
packing inequality \(|E|^2\le2\int_E t\,dt\) for
\(E\subset[0,1]\) gives \(\|g\|_2^2\le C_{r,\sigma}R\).
On \(M_{ij}>\eta\), Jensen in the unit normal interval
and then in the marginal \(X\) gives
\[
     \int_{\{M_{ij}>\eta\}}g
          \le\left(\int_{\{M_{ij}>\eta\}}
                  \int_{B_{ij}(X)} w_\mu(t)\,dt\,d\gamma(X)\right)^\alpha
          \le (R/\eta)^\alpha .
\]
Hypercontractivity in the whitened base and the same
\(L^1,L^2\) interpolation as in (FX3) now give, after summing
tags and treating \(t>1\) by the margin bound,
\[
  \frac{Q_r(1_BD)}{R}
    \le C_{r,\sigma}\left[\sigma_A(\eta)^\theta
                     +(R^{2\alpha-1}/\eta^{2\alpha})^\theta
                     +R^\theta\right] .                      \tag{CX4}
\]
When normal variances depend on the pair, use the largest
of the finitely many constants. Choosing
\(\eta=R^{(2\alpha-1)/(4\alpha)}\) proves strict small-exchange
loss. The constants can deteriorate when a normal variance
tends to zero, so this does not establish a uniform bound
as two coupled planes approach identity.

For a partly shared embedding with shared direction exactly
parallel to a simplex pair normal, use the original independent
common coordinate \(u\) instead. For that pair, \(t=|u|\)
on the active simplex sector. If the restriction to \(u=0\)
of the adjusted candidate pair contrast is not identically
zero, write it as \(M_0(v)\). Its zero set is null by
one-dimensional analyticity. Bounded normal score derivative
gives
\[
       |M_0(v)|\le M_{ij}(u,v)+L_r |u|
                    \le C_r(M_{ij}+G_{ji})
\]
on the swap set with \(|u|\le1\). Therefore integrate over
the independent common normal coordinate, using the base
variables \(v,w\), and replace the candidate margin by
\(|M_0(v)|\) in (FX3). The same small-loss conclusion follows.
This leaves the exactly coincident adjusted-score line as an
exception for the shared normal construction. It makes no
gain claim for that exception.
