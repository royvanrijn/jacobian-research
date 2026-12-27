# Independent Gaussian endpoints pay for skew width distributions

Let \(A\) be an ordinary balanced measurable Gaussian partition of
the plane into three cells and \(P\) the regular tripod. At radius
\(\sqrt2 x\) write \(z(x)\) for the vector of circular fractions
minus \(\mathbf1/3\), with Euclidean norm. Put
\[
 .93\le r<1,\quad d=1-r^2,\quad h=\sqrt d,\quad
 L=\sqrt{\log(10^{14}/d^2)/.43},\quad
 \delta=.014h,\quad R=\delta/3,\quad \varepsilon=.001.
\]

**Comparison.** Assume
\[
 |z(x)|\le \varepsilon R \quad (0\le x\le Lh,\ x\notin B),
 \qquad B\subset[0,Lh/5],\quad |B|\le .00005d ,               \tag{1}
\]
where \(|B|\) denotes Lebesgue length. Impose either outer condition.

* For \(x>Lh\), each label fraction is at least
  \[
                 b(x)=.115Lh/x+.037h.                         \tag{2}
  \]
* For \(Lh<x\le5\), \(|z(x)|\le.04\), with arbitrary widths beyond 5.

All conditions hold up to null sets. Then \(S_r(A)<S_r(P)\)
unless \(A\) is a regular tripod up to symmetries and null sets.

Only ordinary Gaussian balance is required. There is no assumption
on the directions of the deviations, the mean after projection,
angular fragmentation or radial runs. In (2) the floor tends to
zero at every fixed positive radius as \(r\to1\). It includes
\(|z|\le.25\) there since \(b<.129<1/3-.25\sqrt{2/3}\).
The inner condition is stringent, with tolerance
\(4.66\ldots\cdot10^{-6}h\). This trades central precision for
removing the mean test of [BPC2](THREE_CELL_BALANCED_PROJECTION.md).
The [BPC4 skew example](THREE_CELL_BALANCED_PROJECTION.md#bpc4-a-balanced-law-that-evades-all-these-centers)
is also covered with its original, shorter central disk by SCP5.

The key is to allow a projection center very close to the boundary
of the set of centers whose disks contain zero. If the best such
projection still has a nonzero mean, only a rare set of radii can
carry the opposing excess. Join independent observations by a path
with the prescribed correlation at each step. The rare set must
pay a transition cost, with a quadratic charge for small steps and
a linear charge for large ones. This covers the full cost of the
projected mean even for very asymmetric width laws.

## SCP1. Concentration on the side opposing the projected mean

Use \(d\nu=2xe^{-x^2}dx\), \(X=x/h\), \(z'=1_{B^c}z\).
Choose \(c\) in the label plane minimizing
\[
 c\cdot\int z'\,d\nu+\frac12\int(|z'-c|-R)_+^2d\nu
               \quad\text{over } |c|\le(1-\varepsilon)R.
\]
Write \(Z=\Pi_{c,R}z'\) for the projection on the closed disk
of radius \(R\) centered at \(c\), and \(p=z'-Z\).
Then \(Z=p=0\) on \(B\), \(p=0\) through \(Lh\) and
\(|Z|\le2R\). Where \(p\ne0\), \(|Z|\ge\varepsilon R\).
The objective is convex with gradient \(\int Z\,d\nu\), by
differentiation of squared distance. Write \(m=|\int Z\,d\nu|\).

For \(m>0\) write \(\int Z\,d\nu=me\) with \(|e|=1\).
First-order optimality gives \(c=-(1-\varepsilon)Re\).
Every projection has component at most \(\varepsilon R\)
along \(e\). On
\[
             D=\{x:g(x)>0\},\qquad g=(-e\cdot p)_+ ,
\]
that component is at most \(-(1-\varepsilon)R\), since the
projection lies along the ray from \(c\) in direction \(p\).
Consequently
\[
  m\le(\varepsilon-\nu(D))R,\quad \nu(D)\le\varepsilon,\quad
  t:=\left(m-\sqrt{|B| E_B}\right)_+\le \int g\,d\nu,\qquad
  E_B=\int_B w_h|z|^2d\nu,\quad w_h=\min(1,X).               \tag{3}
\]
Indeed \(z=Z+p+1_Bz\) has zero mean and \(d\nu/w_h\le dx\).
If \(m=0\) take \(g=t=0,\ D=\varnothing\).
No direction then needs controlling.

## SCP2. Reserve an angular cost on every pair

Use the reversible pair law from [HAP1](THREE_CELL_RADIAL_ANCHOR_CHAIN.md#hap1-keep-the-angular-cost-of-the-projection-error)
\[
 a=2rxy/d,\quad \rho_a=e^{-a}I_0(a),\quad
 d\omega=d\nu(x)K_x(dy),\qquad
 K_x(dy)=2(y/h)e^{-(y/h-rX)^2}\rho_a\,dy/h .
\]
Let \(G\) be the actual conditional gain over \(P\) and \(G_0\)
the [RWF3 (6)](THREE_CELL_RELATIVE_WIDTH_FLOW.md#rwf3-change-the-gaussian-scale-before-estimating-the-loss)
surrogate evaluated at \(Z\) with parameter \(\delta\), divided
by \(I_0(a)\). Write \(D_v=|v(x)-v(y)|\) and \(u=\sqrt a D_z\).
On \(B^c\times B^c\) reserve the following cost, set to zero
on all other pairs:
\[
 C=\begin{cases}
 .15 D_g^2/\rho_a & u\le .3,\\
 .01 D_g         & u>.3 .
 \end{cases}                                                 \tag{4}
\]
For the second outer condition also reserve on pairs with
\(\min(x,y)\ge.65\max(x,y)\) the following cost for
\(w=(|p|-.04)_+\):
\[
 C_w=\begin{cases}
 .10\sqrt a\,D_w^2 & u\le1,\\
 .33 D_w           & u>1 .
 \end{cases}                                                 \tag{5}
\]
Use zero elsewhere. Here \(w=0\) through 5 since \(|p|\le|z'|\)
and \(9<L<5/h\) by monotonicity of \(d\log(10^{14}/d^2)\).
Any pair needing (5) has \(a>200\) and avoids \(B\).

We verify that the negative angular term pays for both reserves
and the negative term of \(G_0\). Pairs with \(p=0\) at both
endpoints outside \(B\) already have \(G\le G_0\) by RWF3.
Write \(H=\max(|z(x)|,|z(y)|)\). By projection,
\[
 D_z^2\ge D_p^2+
 \left(1+\frac{|p(x)|+|p(y)|}{R}\right)D_Z^2 .                \tag{6}
\]
Indeed \(p(x)\cdot(Z(x)-Z(y))\ge |p(x)|D_Z^2/(2R)\)
by expanding \(|Z(y)-c|^2\le R^2\) if \(p(x)\ne0\), and
similarly at the other endpoint. Also \(D_g,D_w\le D_p\).

Work in units before division by \(4\rho_a\).
If \(H\le\delta,\ a\delta^2\le.0065\), apply RWF3 to both
fields. Here \(u\le.3\) and \(J/e^a\ge.78\) in RWF3 by
\(J/e^a\ge(4e^{-79a\delta^2}-e^{-a})/3\) for \(a\ge4\),
and \(J/e^a\ge e^{-79a\delta^2}\) below 4. Thus the remainder
pays \(.78D_p^2\).

Otherwise use the [CWF1 saturated estimate](THREE_CELL_CLIPPED_WIDTH_FLOW.md#proof-of-the-negative-charge).
The cost before subtracting the surrogate is at least
\(D_z^2 M(u)\), where
\(M(u)=\int_0^1 2(1-l)e^{-\pi^2u^2 l^2/2}dl\).
For \(u\le.3\), \(M(u)\ge e^{-\pi^2u^2/12}>.92\).
The surrogate debit is at most
\((4/3)e^{-79a\delta^2}D_Z^2\).
For \(H>\delta=3R\), one excess has norm at least \(R\),
so (6) gives \(D_z^2\ge D_p^2+2D_Z^2\).
For \(a\delta^2>.0065\) the debit coefficient is below .8.
Thus the remainder pays at least \(.92D_p^2\) in either case.
After division even \(.78D_p^2\) pays (4) and (5) since
\(\sqrt a\,\rho_a\le.41\) where (5) is needed.

For \(u>.3\) the debit is at most \(16/(27\cdot79\exp(1)a)\)
by \(D_Z\le2R\). Use \(M(1)>.58\) and monotonicity of \(uM(u)\).
Up to \(u=1\) the remaining coefficient of \(D_z^2\) exceeds
\(.58-.0028/.3^2\). Above 1 the remainder exceeds
\((.58-.0028)D_z/\sqrt a\). After division these pay (4) by
\(\sqrt a\,\rho_a\le\sqrt{\pi/8}<.627\) everywhere, and both
(4) and (5) using .41 where (5) is needed.

## SCP3. A path lower bound for the projected mean

We claim
\[
                         \int C\,d\omega\ge4.1h t^2 .          \tag{7}
\]
Use the [independent endpoint construction](THREE_CELL_INDEPENDENT_ENDPOINT_PATH.md#constructing-the-gaussian-path)
with \(j=\lfloor\pi/(2\arccos r)\rfloor+1\) steps.
Each consecutive pair of scaled radii has law \(\omega\) and
the endpoints have law \(\nu\otimes\nu\). By the triangle
inequality, counting endpoints with just one in \(D\),
\[
 j\int D_g\,d\omega\ge2(1-\varepsilon)\int g\,d\nu .
\]
For \(x\in D,\ X\ge L\), \(K_x(B)\le2|B|/h\) by the density
bound for \(y<x\) from \(\rho_a\le\sqrt{\pi/(8a)}\).
Deleting pairs touching \(B\) therefore costs at most
\(4\eta h\int g\,d\nu\) for \(\eta=.00005\).
Since \(jh\le\pi/2+h\), the remaining integral is at least
\[
             ht\left(\frac{2(1-\varepsilon)}{\pi/2+h}
                       -4\eta\right).                         \tag{8}
\]

Put \(I=\int_{\{x\in D\ {\rm or}\ y\in D\}}\rho_a\,d\omega\).
For \(X\ge9\), the row integral of \(\rho_a\) is at most
\(.41/(1.09X)+e^{-(.28X)^2}<.4/X\).
For \(y\ge.65x\) use the Bessel bound of HAP1, and below
use the planar displacement tail. Hence
\[
 I\le .8h\int_D x^{-1}d\nu\le
 \begin{cases}
 .0507h& h\le.05,\\
 .0018h& h>.05 .
 \end{cases}
\]
The first bound puts the mass \(\varepsilon\) as close to zero
as possible, giving an integral at most
\(2\sqrt{-\log(1-\varepsilon)}\). The second uses \(x\ge9h\).
If (7) fails, Cauchy–Schwarz on the small steps and the linear
charge on the others bound the remaining integral of \(D_g\) by
\[
       \sqrt{4.1ht^2 I/.15}+410ht^2.
\]
This is strictly below (8) in both ranges, since
\(0<t\le \varepsilon R\). This proves (7).

## SCP4. Reflected terms and central exceptions

Use the notation of [CWF3](THREE_CELL_CLIPPED_WIDTH_FLOW.md#cwf3-a-test-retaining-the-actual-cost-of-interior-exceptions)
with \(q=r(1-79\delta^2),\ s=(1-q^2)/d\), so \(1\le s<1.032\).
Put \(c_h=3h/(8\sqrt\pi)\), \(f=xZ\), \(N=\int |f|^2 e^{-sx^2}dx\),
\(n=\sqrt\pi/2\), \(N_e=m^2/(4n\sqrt s)\). Then
\[
 c_h\int (G-G_0+C)d\omega
 \le .0021dN+.045Q+.01dN_e-.023c_h E_B .                    \tag{9}
\]

### The floor varying with radius

On pairs outside \(B\) with some \(p\ne0\), SCP2 leaves the
positive Taylor term for the true slices. Charge an endpoint
\(x\) with \(p(x)\ne0\), counting both possible orders.
Thus \(X\ge L,\ H\le.817\le .817|Z(x)|/(\varepsilon R)\).
In units of \(H^2/\rho_a\), the reflected cost is bounded by
\(e^{-a(1-\cos\pi v)}\) if every summed label width stays
at distance at least \(v\) from 0 and 2 throughout interpolation
from \(2/3\), as in [CWF1](THREE_CELL_CLIPPED_WIDTH_FLOW.md#positive-charge).
For the RWF3 case of SCP2 the bound \(e^{-a}\) suffices by
its reflected coefficient at most one.

If \(y\le Lh\), each label there has fraction above .32, so use
\(v=.32\) to obtain the bound \(e^{-.45a}\).
If \(y>Lh\), use \(v=b(x)+b(y)<.258\) under (2).
Since \(1-\cos\pi v\ge4.6v^2\) in this range,
\[
 a(1-\cos\pi v)\ge .45 L^2+.046xy .
\]
Indeed square the two terms
\(.115Lh(1/x+1/y)\) and \(.074h\) separately, using
\(xy(1/x+1/y)^2\ge4\). Both bounds also hold with exponent
\(a\) in place of \(a(1-\cos\pi v)\).

The factor \(1/\rho_a\) cancels in \(K_x\). Completing the
Gaussian square bounds the sum of the two row estimates by
\[
 (1+2\sqrt\pi X)\left(
 e^{-(1-.55^2)r^2X^2}
 +e^{-.45L^2-(.046r-.023^2d)x^2}\right).
\]
After multiplication by \(e^{(s-1)x^2}\), each exponential is
at most \(e^{-.43L^2}=d^2/10^{14}\). Set
\(\tau=\varepsilon R/h\). The normalized cost relative to
\(dN\) is at most
\[
 8(c_h/h)(1/9+2\sqrt\pi)(.817/\tau)^2/10^{14}<.002 .
\]

### Free exterior

Under the second outer condition use the [BPC3](THREE_CELL_BALANCED_PROJECTION.md#bpc3-arbitrary-widths-outside-a-fixed-disk)
drift argument with (5). It covers all terms with \(H>.25\)
outside \(B\). Indeed the largest endpoint then lies beyond 5,
\(|Z|\le\delta\), and no pair used by the drift touches \(B\).
Its charge exceeds \(1.961\int w^2d\nu/X\), which covers both
the comparable and distant positive terms. On \(H\le.25\)
use the bound \(H^2e^{-.3a}/\rho_a\) from HAP1. The row after
tilting is at most
\((1+2\sqrt\pi X)e^{-(.51r^2-.032d)X^2}\). Thus the normalized
cost relative to \(dN\) is at most
\(4(c_h/h)(1/9+2\sqrt\pi)(.25/\tau)^2/10^{14}<.0001\).

### Pairs touching the exceptional set

For these pairs use [CWF4 (11)–(12) and CWF5 (13)](THREE_CELL_CLIPPED_WIDTH_FLOW.md#cwf4-sparse-radii-on-the-fixed-disk)
through the bound on \(\int V |f|^2 e^{-sx^2}dx\).
The diagonal pays \(.114 E_B\), the product on \(B^2\) costs
\(10\eta E_B\), and the two mixed products use \(.09E_B\).
The surrogate removal and the mixed product with \(Z\) cost
at most \(.045Q+.01dN_e\) after normalization. These bounds
only use \(Z=0\) on \(B\), the prescribed length, and the RWF
scale inequalities with \(s-1\le.107\). For the remaining
product with \(p\) replace the exterior estimate of CWF4.
By Jensen and reversibility its normalized cost is bounded by
\[
 50c_h\int |p(x)|^2 K_x(1_B/w_h)d\nu(x)
 \le 50c_h\int_{X\ge L}|p(x)|^2 X^2e^{-(.73X)^2}d\nu(x).
\]
Indeed for \(v=y/h\le X/5\), the density after division by
\(w_h(y)\) is at most \(2\max(1,v)e^{-(.73X)^2}dv\).
Here \(|p|\le.817|Z|/(\tau h)\) on its support. Since
\(.73^2-.032d>.43+.098\), the last bound relative to \(dN\)
is at most
\[
 100(c_h/h)(.817/\tau)^2\sup_{X\ge9}Xe^{-.098X^2}/10^{14}
       <.0001 .
\]
This proves (9).

## SCP5. Absorption and the skew example

Use CWF3 (8)–(9) on \(Z\) with \(\xi=.54,\ \Lambda=.593\)
by the RWF trace check for .014. In particular
\(N\le2Q/(.23d)+2N_e\). Combining with (9) yields
\[
 S_r(A)-S_r(P)\le
 -.02Q/c_h+3.84h m^2-.023 E_B-\int C\,d\omega .
\]
Indeed the retained fraction of \(Q\) is at least
\(1-1.54\cdot.593-.045-.0042/.23\), and the multiple of
\(dN_e\) is at most \(1+1/.54+.01+.0042\), with
\(d/(4nc_h)=4h/3\). By (3),
\[
 3.84h m^2\le3.84h(1.03t^2+35|B| E_B)
                     \le3.96ht^2+.001E_B .
\]
Now (7) forces \(Q=t=E_B=0\) for any competitive partition.
Then \(m=N=0\), and since zero is interior to the projection
disk this implies \(z=0\) almost everywhere.
[Equal-width rigidity](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions)
finishes the proof.

For BPC4 take \(h=10^{-5},\ B=\varnothing\) and its original
\(L_0=\sqrt{\log(10^9/d^2)/.43}>9\) in place of \(L\).
The actual central field is zero, and all outer deviations are
below .04. The sole estimate needing adjustment is the reflected
term of the free exterior case. Its coefficient relative to
\(dN\) is bounded by
\[
 4(c_h/h)(1/9+2\sqrt\pi)(.25/\tau)^2
            e^{-(.51r^2-.032d)L_0^2}/d^2<.0001.
\]
Thus every angular realization of the skew law is strictly worse
than the tripod at that rate.

Run [the directed scalar checks](check_three_cell_skew_path.py)
with python-flint and assertions enabled, including the imported
[RWF trace calculation](check_three_cell_relative_width_flow.py).
The argument gives no unrestricted interval extension. Automatic
control of the small central widths and of radii with very small
or missing labels remains open. Ordinary balance now suffices for
the mean calculation even when every center allowed in BPC4 fails.
