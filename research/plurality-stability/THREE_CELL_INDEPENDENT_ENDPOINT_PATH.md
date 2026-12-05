# Gaussian paths with an independent endpoint constrain radial variation

Let \(A\) be an ordinary balanced planar three-cell partition,
and let \(T\) be the regular simplex. Write
\[
 N_r(A)=1-S_r(A),\qquad \theta=\arccos r,\qquad 0<r<1 .
\]
Suppose \(S_r(A)\ge S_r(T)\). Let \(p(t)\) be the vector of the
three circular label widths at radius \(t\).

For every integer \(q>\pi/(2\theta)\) there is a Gaussian sequence
\(Y_0,\ldots,Y_q\) in the plane with pair correlation \(r\)
at each step, independent endpoints, and positive joint density.
For \(p_j=p(|Y_j|)\), put
\[
 V_i=\sum_{j=1}^q |p_{ji}-p_{j-1,i}|,\qquad
 C_i=\min(p_{0i}+p_{qi},\,2-p_{0i}-p_{qi}).
\]
Then every such competitive partition satisfies
\[
             \frac12\,\mathbb E\sum_{i=1}^3(V_i-C_i)_+
                      \le qN_r(T)-\frac23 .                    \tag{IP1}
\]
This test retains the entire path of widths inside the positive
part. It can detect profiles whose one-step width cut is feasible
and whose two-step marginal cut vanishes at every triple of radii.

In fact for every \(197/200\le r<1\) there are exactly balanced
profiles with all widths in \([1/4,5/12]\) for which (IP1) excludes
every angular realization. These profiles pass the one-step
width cut at every correlation in \([0,r]\). The same separation
holds uniformly on compact subintervals of \([197/200,1)\), with
one path length and a profile amplitude chosen at each rate.

## Constructing the Gaussian path

Set \(\omega=\pi/(2q)\) and \(\lambda=r/\cos\omega\in(0,1)\).
Use independent standard planar Gaussian vectors
\(X,Z,Z_0,\ldots,Z_q\), and put
\[
       Y_j=\sqrt\lambda(\cos(j\omega)X+\sin(j\omega)Z)
                                           +\sqrt{1-\lambda}\,Z_j.
\]
The covariance between different observations is
\(\lambda\cos((j-k)\omega)I_2\). Thus consecutive observations
have correlation \(r\), and the first and last are independent.
The independent \(Z_j\) terms make the covariance strictly
positive definite. For any balanced partition its expected
endpoint disagreement is exactly \(2/3\), and its mean total
number of switches is \(qN_r(A)\). The mean number of extra
switches beyond the endpoint disagreement is therefore at most
\(qN_r(T)-2/3\).

For a realized label sequence let \(b_{ji}\) indicate label \(i\)
at observation \(j\). The extra-switch count is exactly one half
the sum over \(i\) of
\[
              \sum_{j=1}^q|b_{ji}-b_{j-1,i}|-|b_{qi}-b_{0i}|.
\]
Each summand is nonnegative by the binary triangle inequality.
Conditional on all the radii, common rotational invariance
makes the \(j\)th label marginal equal to \(p_j\). Therefore
the conditional expectation of the sum of step differences is
at least \(V_i\). For the binary endpoint difference the upper
bound is \(C_i\), by the two union bounds using the event and its
complement. Nonnegativity of each summand then gives (IP1).

## Profiles detected only by the longer path

On the Gaussian radial quantile \(v=1-e^{-t^2/2}\in(0,1)\),
use the two width vectors
\[
 p^+=\left(\frac13+\frac b2,\frac13-\frac b2,\frac13\right),
 \qquad
 p^-=\left(\frac13-\frac b2,\frac13+\frac b2,\frac13\right).
\]
Use \(p^+\) on \(\{nv\}<1/2\) and \(p^-\) otherwise, for a
positive integer \(n\), with equal Gaussian radial mass assigned
to the two profiles. For a fixed admissible \(q\), take
\[
        b=2N_r(T)-\frac{2^{-q}}{q}.                            \tag{IP2}
\]
The Gaussian path applied to \(T\) shows
\(qN_r(T)\ge2/3\), so \(b>0\). Also
\(N_r(T)\le3\arccos(r)/(2\pi)\), by the three reference ray
crossing bound. For \(r\ge197/200\),
\(\arccos(r)<\pi/18\), giving \(b<1/6\).
For the last numerical inequality, the fourth Taylor upper
polynomial for \(\cos(3.14/18)\) is less than \(197/200\).
All three widths are in \([1/4,5/12]\). Consequently the
[sharp two-step lower bound \(\Psi\)](THREE_CELL_ANCHORED_ROTATION_TRIPLES.md)
is identically zero at every triple of radii. Indeed each
middle width is below the sum of the two endpoint widths,
and the two endpoint widths sum to less than one.

The approximate independence estimate below shows that the
high and low types in the path converge jointly to independent
fair types as the quantile mesh becomes fine. If \(J\) is the number of changes in the independent
fair type sequence, then \(\mathbb EJ=q/2\) and
\(\Pr(J=0)=2^{-q}\).

In the limiting expectation in (IP1) we have
\(V_1=V_2=bJ,\ V_3=0\). Also \(C_i=p_{0i}+p_{qi}\),
since every width is at most \(5/12\), and \(C_1+C_2=4/3\).
For \(i=1,2\), use \((bJ-C_i)_+\ge bJ-C_i\) and retain
the exact additional \(C_i\) on \(J=0\). The limiting
left side of (IP1) is at least
\[
  \frac{bq}{2}-\frac23+\frac{2}{3}2^{-q}
                    = qN_r(T)-\frac23+\frac{2^{-q}}6 .
\]
It strictly violates (IP1). Thus all sufficiently fine
meshes in this family are excluded, independently of how
the labels are arranged on each circle.

For an adjacent pair at any fixed correlation \(s\in[0,r]\),
its two quantile types also tend to independent fair types.
The lower bound on pair disagreement obtained from widths
alone is \(\mathbb E[\|p(|Y|)-p(|Y'|)\|_1/2]\), which
therefore tends to \(b/2<N_r(T)\le N_s(T)\).
This proves that the family satisfies all the one-step width
bounds on \([0,r]\) for sufficiently fine meshes. The quantitative
bound below is uniform in \(s\in[0,r]\). It is also uniform for
the whole path on any compact \(r\)-band bounded away from
one, choosing a single \(q\) strictly larger than
\(\pi/(2\arccos r)\) throughout. The margins in (IP2) are then
fixed and positive.

## Effective independence of the quantile types

Suppose \(Y=M+\tau Z\) with \(Z\) standard and independent
of a centered Gaussian \(M\) of covariance
\((1-\tau^2)I_2\), where \(0<\tau\le1\).
Let \(g_M(v)\) be the conditional density of the radial
quantile of \(Y\) on \((0,1)\). At \(v(t)=1-e^{-t^2/2}\)
it is the conditional radial density divided by the
unconditional radial density. Integrating their polar
densities gives
\[
 g_M(v(t))=\frac1{\tau^2}\int_{S^1}
                 \exp\left(-\frac{|t\omega-M|^2}{2\tau^2}
                                      +\frac{t^2}2\right)d\sigma(\omega),
\]
with normalized angular measure. Its derivative in \(t\)
has absolute value at most
\(\tau^{-2}(t+|M|)g_M(v(t))\).
The conditional Gaussian law of \(M\) given \(Y=y\)
has mean \((1-\tau^2)y\) and covariance
\(\tau^2(1-\tau^2)I_2\). Thus
\(\mathbb E[\,|M|\mid |Y|=t\,]\le t+2\).
Averaging the derivative bound and integrating in \(t\)
up to \(t_0=\sqrt{2\log n}\) yields
\[
 \mathbb E\int_0^{(n-1)/n}|g'_M(v)|\,dv
 \le (t_0^2+2t_0)/\tau^2.
\]
We used \(\mathbb E g_M(v)=1\) and the conditional mean
bound, which also bounds \(\mathbb E[|M|g_M(v)]\).

The primitive of the centered high-type indicator
\(1_{\{\{nv\}<1/2\}}-1/2\) is zero at mesh endpoints and
has absolute value at most \(1/(4n)\). Integrate by parts
on the first \(n-1\) cells. The last cell costs at most
\(1/(2n)\) in expectation because the unconditional
quantile is uniform. It follows that
\[
 \mathbb E\left|
        \Pr(\{nv\}<1/2\mid M)-\frac12\right|
     \le \frac{2\log n+2\sqrt{2\log n}}{4n\tau^2}+\frac1{2n}.
                                                               \tag{IP3}
\]
If several such observations use independent \(Z\)
conditional on their means, couple each conditional type
to an independent fair type with the error probability
in (IP3). A union bound and averaging give a total
variation estimate for the joint types, by the sum of
these upper bounds. The Gaussian path has this structure
with \(\tau^2=1-\lambda\), and a pair at rate \(s\) has it
with \(\tau^2=1-s\). This proves all uniform convergence
claims above.

## An explicit band and mesh threshold

For \(197/200\le r\le1971/2000\) take \(q=10\) and \(b=4/25\).
Then \(\tau^2=1-r/\cos(\pi/20)>1/500\).
For \(n\ge10^7\), (IP3) with \(t_0^2=2\log n\) bounds
each type error by
\(46/[4\cdot10^7(1/500)]+1/(2\cdot10^7)\).
Here \(\log(10^7)<17\), \(\sqrt{34}<6\), and the
ratios of the logarithm and its square root to \(n\)
decrease for \(n\ge10^7\).

For fair types and \(J=j\),
the two changing-label capacities are both \(2/3\) if
\(j\) is odd. If \(j\) is even they are \(2/3\pm b\),
with their order immaterial. The binomial sum gives
\(1499/7680\) for the mean left side of (IP1).
The tested quantity is between zero and \(qb=8/5\),
so its actual mean differs by at most \(8/5\) times
the eleven-type error bound. By the
[closed simplex formula (D0)](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex),
\(10N_{197/200}(T)-2/3<153/1000\). The resulting
strict exclusion margin exceeds \(3/100\) on the
entire band.

For the pair width bound, \(1-s>1/100\) throughout
\(s\in[0,r]\). The two-type error bound times \(b\)
is below \(1/2000\). Since \(N_{1971/2000}(T)>161/2000\),
these profiles pass every pair width bound for
\(n\ge10^7\) on the same band. All their two-step
marginal lower bounds are still zero. The
[directed checker](check_three_cell_independent_endpoint_path.py)
verifies the scalar reserves and the exact binomial sum.

The cut uses actual simultaneous label consistency along
the path. It leaves profiles of small radial variation, and
in particular the unresolved class of arbitrary distant
maximizers, to other comparisons.
