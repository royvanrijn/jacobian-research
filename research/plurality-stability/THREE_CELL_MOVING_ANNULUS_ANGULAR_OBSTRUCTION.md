# A moving-annulus obstruction with perimeter convergence

Write \(\sigma=\sqrt{1-\rho^2}\). The proposed angular inequality
\[
 I_\rho(p_A)-S_\rho(A)
 \ \ge\ c\,\sigma\,
    \mathbb E\min\{\|p_A(R)-p_A(S)\|^2/\sigma^2,1\}             \tag{MAR1}
\]
cannot have a positive rate-independent constant merely under
uniform Gaussian perimeter or even convergence of the perimeter
to that of the simplex. Here \(R,S\) are the correlated Gaussian
radii and \(I_\rho\) is the independent centered-arc envelope.
The following balanced ordinary partitions also have
\(S_\rho(T)-S_\rho(A)=o(\sigma)\). They still have a definite
radial stability cost, so the example does not produce ties or
show a failure of a comparison using that radial cost.

## Exact radial construction and mixing

Let \(0<w\le1/4\) and \(0<\sigma\le1/10\).
The variable radial interval is
\[
 {\cal I}_\sigma=[1,1+\sigma],\qquad
 m_\sigma=e^{-1/2}-e^{-(1+\sigma)^2/2}.
\]
It has Gaussian mass \(\sigma/2<m_\sigma<\sigma\).
For a trim amplitude in \([a,2a]\), take \(B^j\) to be the
thirds coloring with both non-\(j\) arcs trimmed by that
amplitude at each endpoint and their complement given to \(j\).
The widths at amplitude \(u\) are \(b+4u\) for label \(j\)
and \(b-2u\) for the other two, where \(b=1/3\).
Assume \(2a\le1/12\) for now.

Divide the annulus into five equal radial Gaussian-mass periods,
using the survival coordinate \(x=e^{-R^2/2}\).
At the beginning of each period choose three consecutive subintervals
of relative length \(w/3\), one for each enlarged type \(j\).
Increase its amplitude affinely from \(a\) to \(2a\).
Use the thirds \(T\) on the rest of the period and outside the
annulus. Write \(E_j\) for the rare radial set of type \(j\)
and \(E\) for their union. All three groups have the same
amplitude distribution and Gaussian mass \(m_\sigma w/3\).
At each amplitude the three width displacements sum to zero.
Thus the resulting planar partition is balanced.

Here a fixed five periods, independent of the rate, suffice
for the needed radial mixing. Given \(R\), the conditional polar
radius \(s\) of \(\rho R e_1+\sigma Z\) has density
\[
 p_R(s)=s\int_0^{2\pi}\varphi_{\sigma,2}(s e_\theta-\rho R e_1)
                                                       \,d\theta ,
\]
where \(\varphi_{\sigma,2}\) is the centered two-dimensional
density with covariance \(\sigma^2 I\).
Differentiating inside the integral and taking absolute values
gives
\[
   \int_{{\cal I}_\sigma}|p_R^{\prime}(s)|\,ds
      \le 1+\frac{\mathbb E|Z|}{\sigma}\le1+\frac{2}{\sigma}.
\]
For the radial Jacobian term use \(s\ge1\). For the derivative
of the Gaussian density integrate the absolute directional
projection of \(s e_\theta-\rho R e_1\) against the full planar
density, bounded by its mean norm \(\sigma\mathbb E|Z|\).
The conditional survival density \(g_R\) is
\(p_R(s)e^{s^2/2}/s\) at \(x=e^{-s^2/2}\).
On \({\cal I}_\sigma\) the extra factor and the magnitude of
its derivative in \(s\) are both below two. Change variables
in total variation to obtain
\[
     \int_{e^{-(1+\sigma)^2/2}}^{e^{-1/2}}
                    |g_R^{\prime}(x)|\,dx\le5/\sigma.
\]
The bound holds uniformly in \(R\).

For a measurable amplitude set \(H\subseteq[a,2a]\) and type
\(j\), the relative length of its preimage in every period
is \(f=w|H|/(3a)\). In a cell of survival length \(h=m_\sigma/5\)
the difference between the density integral on that preimage
and \(f\) times the full-cell integral is at most \(fh\)
times the density oscillation on the cell. Subtract the cell
average of \(g_R\), then bound the oscillation by total
variation. Summing uses \(h(5/\sigma)\le1\), and gives
\[
 \Pr(S\in E_j,\ a(S)\in H\mid R)\le\frac{2w}{3a}|H|.            \tag{MAR2}
\]
In particular \(\Pr(S\in E\mid R)\le2w\).

## The upper angular gap and lower width statistic

The nesting calculation for the trimmed angular sections
says that pairs of distinct types, including pairs with one
\(T\), attain the independent aligned overlap on every
shift \(|\theta|\le a\). Same enlarged types with amplitudes
\(u,u_0\) attain it for \(|\theta|\le|u-u_0|\) and otherwise
their raw deficit is at most \(4|\theta|\).
For the conditional von Mises angle at strength
\(\kappa=\rho RS/\sigma^2\), the corresponding deficit is
at most \(3\kappa^{-1/2}e^{-8\kappa(u-u_0)^2}\).
These statements use the whole angular kernel.
[Rare-type angular nesting (RAT2)](THREE_CELL_RARE_RADIAL_SATURATION_OBSTRUCTION.md#angular-nesting)

For a same-type pair in the annulus, \(\kappa\ge\rho/\sigma^2\).
Use (MAR2), followed by integrating the Gaussian upper
bound in the amplitude over the real line. The same-type
contribution is at most
\(\frac{8m_\sigma}{3a}\sqrt{\pi/6}\,w^2\sigma^2\).
For different types, at least one radius lies in \(E\).
If the other radius is at least \(1/2\), use the angular tail
\(6e^{-a^2/\sigma^2}\) as in (RAT4). Otherwise the probability
is at most \(e^{-1/(32\sigma^2)}\) conditionally on the rare
radius, by the Gaussian radial tail. Exchangeability allows
counting both endpoints. Hence
\[
  I_\rho(p_A)-S_\rho(A)
     \le \frac{8m_\sigma}{3a}\sqrt{\frac\pi6}\,w^2\sigma^2
       +2m_\sigma w\big[6e^{-a^2/\sigma^2}
                              +e^{-1/(32\sigma^2)}\big].        \tag{MAR3}
\]
On \(R\in E,S\notin E\), the squared width difference is at
least \(24a^2\). Thus whenever \(24a^2\ge\sigma^2\),
\[
 \sigma\,\mathbb E\min\{\|p_A(R)-p_A(S)\|^2/\sigma^2,1\}
           \ge \sigma m_\sigma w(1-2w).                        \tag{MAR4}
\]
Choose \(a=\sqrt{\sigma}\) for all sufficiently small
\(\sigma\). At fixed \(w>0\), (MAR3) is
\(O(w^2\sigma^{5/2})\) and (MAR4) is at least
\(w\sigma^2/4\). Their ratio tends to zero.
This disproves (MAR1). The failure also holds if one weights
each pair by its angular noise length
\(\sigma/\sqrt{RS}\) and uses the matching width threshold:
the pairs in (MAR4) can be restricted to \(S\in[1/2,2]\)
with exponentially small loss by the same conditional radial
tail bound, and then \(R,S\) are comparable to one.

## Perimeter and noise-disagreement checks

Each of the finitely many radial subintervals has three
or four angular interfaces. Inside the rare subintervals the
angles of the four endpoints are monotone in the amplitude
and change in total variation by at most \(4a\).
For an angular graph \(\theta(r)\) in turns, its Gaussian
length contribution is
\[
  \int\frac{e^{-r^2/2}}{2\pi}
          \sqrt{1+(2\pi r\,\theta^{\prime}(r))^2}\,dr .
\]
Compare to the three straight interfaces and use
\(\sqrt{1+z^2}\le1+|z|\). The extra baseline contribution is
at most \(\sigma/(2\pi)\), and the angle-variation costs are
at most \(24Na\) with \(N=5\), since \(r\le2\) and there
are \(3N\) rare subintervals. At radial cuts, the Gaussian
circle length times the angular mismatch gives the jump
contribution. The mismatch is at most \(16a\) per cut by
comparing both traces to the thirds, and the number of cuts
is at most \(4N+2\). Their cost is therefore at most
\(32a(4N+2)\). The cluster perimeter, counting each
interface once, satisfies
\[
 0\le P_\gamma(A)-P_\gamma(T)
    \le \frac{\sigma}{2\pi}+24Na+32a(4N+2).
\]
The lower bound also follows directly from the angular
graphs: at least three radial-sheet interfaces on each
radius supply the straight-ray baseline, with nonnegative
radial cuts and nonnegative slope increments. In particular
the perimeter converges to the simplex perimeter at fixed
\(w\) for the stated choice of \(a\).

The Gaussian label distance from \(T\) is at most
\(8a m_\sigma w\), since the change on a rare circle is
exactly four times its amplitude. The stability difference
of ordinary partitions is at most twice their label
distance, by the boundedness of the scores. Hence
\[
     |S_\rho(T)-S_\rho(A)|\le16a m_\sigma w=o(\sigma).
\]
For the simplex itself the disagreement is at most
\(3\sigma/2\). A change of winning label implies a sign
change in at least one of the three pairwise linear score
contrasts, each of probability
\(\arccos(\rho)/\pi=\arcsin(\sigma)/\pi\le\sigma/2\).
Thus the constructed partitions have \(O(\sigma)\)
noise disagreement and their difference from the simplex
noise disagreement is \(o(\sigma)\). Neither perimeter
convergence nor this scaled energy closeness supplies
stationarity or the maximizing winner equation.

## The radial cost does exclude this annulus branch

For this branch the angular obstruction coexists with a
strict radial comparison. More generally, suppose a balanced
width profile differs from \(b=(1/3,1/3,1/3)\) only on
\({\cal I}_\sigma\), and all its widths are at least \(1/4\).
Put
\[
 \gamma_0=\Pr(-3\le Z_1\le-2,\ |Z_2|\le1)>0 .
\]
Conditionally on a first radius \(R\in{\cal I}_\sigma\),
that event puts the second radius below \(1\).
Indeed the first Cartesian coordinate lies strictly between
zero and \(1-\sigma\), and the second has magnitude at most
\(\sigma\). Thus the restricted radial Markov kernel on the
annulus has row mass at most \(1-\gamma_0\). Symmetry and
\(2uv\le u^2+v^2\) give its \(L^2\) quadratic-form bound
\((1-\gamma_0)\int|p-b|^2\,d\mu\). Consequently the zero
angular harmonic loses at least
\(\gamma_0\int|p-b|^2\,d\mu\) in its radial variance.

The exact diagonal angular kernel in (DV1) has
\(K_x(c)\le e^{-x}\) when \(c\le0\), directly from the
integral \(e^{-x}\int_0^\infty e^{-u+2\sqrt{x u}c}du\).
Here \(x=\rho^2 R^2/(2\sigma^2)\).
The width assumption puts the Taylor segments from \(1/3\)
inside \([1/4,1/2]\), where the corresponding cosines
are nonpositive. Therefore the summed diagonal gain is
bounded above by \(e^{-x}|p-b|^2\), since the linear
terms cancel. All positive-frequency angular variances
are favorable in (DV2). Integrating gives
\[
 I_\rho(p)-S_\rho(T)
       \le -\big[\gamma_0-e^{-\rho^2/(2\sigma^2)}\big]
                        \int |p-b|^2\,d\mu .                   \tag{MAR5}
\]
This is strict for the annulus branch throughout \(\rho\ge19/20\).
Indeed the escape calculation is valid there because
\(\rho-3\sigma>0\). Convexity of \(\phi\) on \([2,3]\)
and concavity on \([0,1]\) give the lower bound
\[
 \gamma_0\ge \frac{\phi(5/2)}2
                  \big[\phi(0)+2\phi(1/2)+\phi(1)\big].
\]
The bound follows by Jensen on the first interval and by the
two trapezoids of length \(1/2\) on the second interval and
its reflection. The ratio of this bound to \(e^{-361/78}\)
is at least
\[
 \frac{e^{361/78-25/8}}{4\pi}
            \big[1+2e^{-1/8}+e^{-1/2}\big]>1.
\]
For the last inequality use \(361/78-25/8>3/2\),
\(e^{3/2}>1+3/2+(3/2)^2/2+(3/2)^3/6\),
\(e^{-t}\ge1-t\), and \(\pi<22/7\).
Since \(\rho^2/(2\sigma^2)\ge361/78\), strictness follows.
It also applies directly to the constructed profiles for \(2a\le1/24\), where
\(\int |p-b|^2\,d\mu=56m_\sigma w a^2\).
Thus the radial variance exceeds the diagonal gain by a quantity of order at least
\(w\sigma^2\) when \(a=\sqrt{\sigma}\).
The angular loss in (MAR3) is smaller. This leaves open
combined inequalities that pay for that variance, as well
as estimates conditional on actual maximizing geometry.
[Exact diagonal and radial variance (DV1)–(DV3)](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md#exact-diagonal-representation)


## Two support tests from the radial row

There is a simpler outward escape bound on the same annulus.
If \(\rho\ge19/20\), then \((1-\rho)/\sigma\le1/\sqrt{39}<1/6\).
Hence \(Z_1\ge7/6\) gives \(S>1+\sigma\) for any
\(R\in{\cal I}_\sigma\). Its probability exceeds \(1/12\).
Indeed the integral of the convex normal density on \([7/6,13/6]\)
is at least \(\phi(5/3)>1/12\). For the last bound,
\(\sqrt{2\pi}<8/3\), and \(e^{25/18}<9/2\) by using the first
five terms of the exponential series at \(7/5\) and bounding
the remaining terms by a geometric series with ratio \(7/30\).
In particular \(V_0\ge \frac1{12}\int|p-b|^2\,d\mu\) for
all profiles supported there, including widths smaller than \(1/4\).

For arbitrary simplex widths there is a uniform Taylor remainder
bound on \(g_x\) at \(x\ge2401\). For \(1/10\le u\le9/10\),
the coefficient is at most
\[
 e^{-x}+2\sqrt{\pi x}\,e^{-4x/25}<1/1000 .
\]
This follows from (DV1) on the Taylor segment and
\(\sin(\pi/5)\ge2/5\). Both terms decrease on \(x\ge2401\).
Otherwise \(|u-1/3|\ge7/30\). As in (DV4), the scalar
Taylor remainder is at most
\(\mathbb E D+|u-1/3|\Pr(D>1/3)\), where \(D\) is the
circular distance in turns for the diagonal angular law.
There \(\mathbb E D\le1/(\pi\sqrt{\pi x})+e^{-x/4}/2\)
and \(\Pr(D>1/3)\le e^{-x/4}\). Since
\(\pi\sqrt{\pi}>5\) and \(\sqrt{x}\ge49\), the quadratic
coefficient is less than
\[
 19(1/245+10^{-6}/2)+5\cdot 10^{-6}<1/12 .
\]
Summing cancels the three first-order terms. At
\(\rho\ge9999/10000\), \(x\ge\rho^2/(2(1-\rho^2))>2401\)
on the entire annulus. The outward escape thus pays for all
nonconstant balanced profiles supported in this annulus
without a lower bound on the widths. All comparisons are against
the full aligned-arc objective with its nonnegative variances.

More generally, when all widths are at least \(1/4\) on every
radius, (DV3) and \(g_x(p)\le e^{-x}|p-b|^2\) give
\[
 I_\rho(p)-S_\rho(T)
       \le \int (e^{-\rho^2 R^2/(2d)}-d)|p-b|^2\,d\mu,\qquad
       d=1-\rho^2.
\]
Let \(R_*=\sqrt{2d\log(2/d)}/\rho\) and
\(E=\int|p-b|^2\,d\mu>0\). A necessary condition for
\(I_\rho(p)\ge S_\rho(T)\) is
\[
 \int_{R<R_*}|p-b|^2\,d\mu\ge \frac{d}{2-d} E .
\]
Indeed the integrand coefficient is at most \(1-d\)
inside this radius and at most \(-d/2\) outside it.
This condition localizes some width variation to the
small-radius region without requiring either an angular
consistency estimate or a perimeter estimate.

The [width-collision comparison](THREE_CELL_WIDTH_COLLISION_PENALTY.md)
gives an integrated penalty with the same rare-width scaling
and shows that adding radial variance still cannot pay the
original saturated statistic.
