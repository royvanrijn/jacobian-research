# Quantitative exclusion of a cylindrical cell

Fix a correlation \(\rho\in[22/25,97/100]\). For an ordinary balanced
three-cell planar partition \(A\), write \(S_\rho(A)\) for its
Gaussian noise stability, and let \(T\) be the regular simplex.
If some cell is a cylinder based on one linear coordinate, there
is a balanced planar competitor \(B\) for which
\[
 S_\rho(B)\ge S_\rho(A)+\frac{10^{-173}}{4}
 \quad\text{whenever}\quad S_\rho(A)\ge S_\rho(T)-\frac1{1000}.
 \tag{CYL1}
\]
In particular every actual balanced planar global maximizer is
at Gaussian symmetric-difference distance greater than
\(10^{-175}\) from every cylinder, for each individual cell.
The base of the approximate cylinder can have any mass and
any measurable shape.

Here a cylinder in the plane has the form
\(\{(u,y):u\in C\}\) in orthonormal coordinates. This result gives
a directed-scale individual-cell consequence of the
[one-dimensional gap](THREE_CELL_ONE_DIMENSIONAL_BAND.md).
That gap directly excludes whole partitions close to having a
common one-dimensional base. Individual noncylindricity
qualitatively also follows from
[the normal-rank test](GAUSSIAN_MAXIMIZER_ADJACENCY_NORMAL_RANK.md#geometric-exclusions).

## Binary sorting with a fixed spectator

Suppose first that the cylindrical cell is label 3, with base
\(C\subset\mathbb R\) of Gaussian mass \(1/3\).
For a base point \(u\notin C\), let \(p(u)\) be the
conditional mass of label 1 in the \(y\) coordinate.
Replace the fiber by label 1 below \(a(u)=\Phi^{-1}(p(u))\)
and label 2 above \(a(u)\), allowing infinite endpoints.
Leave the spectator fibers fixed. The resulting sorted
partition \(D\) is balanced. At each pair of base coordinates
outside \(C\), the two conditional pair energies at correlation
\(\rho\) increase by the two-set Gaussian noise inequality.
Label 1 uses two lower tails and label 2 uses two upper tails.
For pairs involving \(C\) the agreement probability is unchanged.
The two coordinate pairs are independent, so integration gives
\(S_\rho(D)\ge S_\rho(A)\).
[Mossel–Neeman, Theorem 1.1](https://arxiv.org/pdf/1210.4126)

Let \(P\) denote conditional expectation onto the \(u\) variable
in Gaussian \(L^2\), and define
\[
 E=\int_{C^c}p(u)(1-p(u))\,d\gamma_1(u).
\]
The three functions \(P1_{D_i}\) form a balanced fractional assignment
in one dimension. The residual \(1_D-P1_D\) has sum of squared
norms \(2E\), is orthogonal to the one-dimensional space, and
has zero constant mode. The OU semigroup preserves the two
orthogonal spaces, and all its residual eigenvalues are at
most \(\rho\). Hence
\[
 S_\rho(D)\le S_\rho(P1_D)+2\rho E
           < S_\rho(T)-.007+2E.
\]
If \(S_\rho(A)\ge S_\rho(T)-.001\), then \(E>.003\).

## A uniform directional score difference

Put \(\sigma=\sqrt{1-\rho^2}\), \(R=18/5\), and define the good
set of base points
\[
 G=\{s\notin C:0<p(s)<1,\quad s^2+a(s)^2\le R^2\}.
\]
For \(b\ge0\), \(\Phi(-b)\le \tfrac12e^{-b^2/2}\): the function
\(e^{b^2/2}\Phi(-b)\) is nonincreasing by the Gaussian Mills bound,
which follows from \(b\int_b^\infty\phi(t)dt\le
\int_b^\infty t\phi(t)dt\). For \(|s|\le R\) but outside \(G\),
the mixed fiber variance times \(\phi(s)\) is at most \(\phi(R)/2\).
This also holds when \(p\) is zero or one. For \(|s|>R\) it
is at most \(\phi(s)/4\). Integrating and using Mills again gives
\[
 \int_{C^c\setminus G}p(1-p)\,d\gamma_1
 \le (R+1/(2R))\phi(R)<.0024.
\]
Thus \(\gamma_1(G)>.0024\), and its Lebesgue length is larger
than \(.006\) because \(\sup\phi<2/5\).

Use \(U_i=T_\rho1_{D_i}\). The spectator score \(U_3\) depends
only on \(u\). Gaussian conditioning on \(s\) and differentiation
under the integral give
\[
 -\partial_y U_1(u,y)=\partial_y U_2(u,y)
  =\frac{\rho}{2\pi\sigma^2}
       \int_{C^c}\exp\left(
       -\frac{(s-\rho u)^2+(a(s)-\rho y)^2}{2\sigma^2}
                     \right)\,ds,
\]
with a zero integrand at infinite endpoints. Differentiation
is dominated by the base Gaussian density times a constant,
and \(U_1+U_2\) is independent of \(y\).
For \(|u|\le21/20\), \(|y|\le1/4\), the Euclidean norm of
\(\rho(u,y)\) is less than \(21/20\), so over \(G\) the
exponent is greater than \(-(R+21/20)^2/(2(1-(97/100)^2))>-183\).
The prefactor is larger than \(1/2\) over the whole band.
It follows that, with \(\ell=10^{-83}\),
\[
 -\partial_y(U_1-U_3)>\ell,\qquad
   \partial_y(U_2-U_3)>\ell
 \qquad(|u|\le21/20,\ |y|\le1/4).
\]
Indeed \(.003e^{-183}>10^{-83}\).
In the other direction the Gaussian derivative formula for a function
in \([-1,1]\) gives \(|\partial_u(U_i-U_3)|\le
(\rho/\sigma)\sqrt{2/\pi}<4\).

## A balanced finite swap

Put \(h=\ell/100\). There is a length-\(h\) interval \(I\) centered
in \([-1,1]\) for which \(|I\cap C|, |I\setminus C|\ge h/100\).
To check this, view the normalized Lebesgue occupation in length-\(h\)
windows as a continuous function of their center. Its mean over
centers in \([-1,1]\) is at least half the Lebesgue length of \(C\)
in \([-1+h/2,1-h/2]\), by integrating the window incidence with
the order reversed. That inner interval has \(C\)-mass greater than
\(.01\), by \(2\Phi(-1)<.32\), \(h<1/200\), and \(\sup\phi<.4\).
The mean occupation is therefore greater than \(.0125\).
The same argument for \(C^c\) gives the same lower bound for
its mean occupation. The intermediate value theorem gives the
stated interval, including the case that an individual center
already meets both bounds.

On one half or more of \(I\setminus C\) in Lebesgue length, either
\(a(s)\ge0\) or \(a(s)<0\). In the first case choose label \(i=1\)
and points in those fibers with \(y\in[-1/32,0]\).
For label 3 use the fibers in \(I\cap C\) with
\(y\in[-1/4,-7/32]\). In the second case choose \(i=2\) and the
reflected \(y\) intervals. Each candidate set has Gaussian mass
greater than \(h/96000\), using \(\phi(21/20)>1/5\) and
\(\phi(1/4)>1/3\). For every candidate \(x\) of label 3 and \(x'\)
of label \(i\) the directional score bounds yield
\[
 (U_i-U_3)(x)-(U_i-U_3)(x')>(3/16)\ell-4h>\ell/8.
\]
Exchange equal Gaussian mass \(m=h/10^5\) from the two sets.
This is an ordinary balanced competitor. Expanding its
stability at \(D\) gives twice the signed score gain plus
a nonnegative OU squared norm. The gain is strictly larger than
\(2m\ell/8=\ell^2/(4\cdot10^7)=10^{-173}/4\).
This lower bound implies (CYL1).

For explicit elementary constants, \(\phi(18/5)<1/1600\)
follows from \(\phi(0)<2/5\) and the degree-16 lower
Taylor sum for \(\exp(162/25)\), which exceeds 640.
Also \(e<68/25\) by the Taylor series with its geometric tail,
and \((68/25)^{183}<10^{80}\).
The normal tail bound used for the windows follows by
integrating \(1-t^2/2+t^4/8-t^6/48\) on \([0,1]\)
and using \(\pi<22/7\) in \(\phi(0)\).
The two lower density bounds follow from the same rational
bounds and the alternating Taylor estimate through degree
three for \(e^{-s}\) at \(s=(21/20)^2/2\) and \(s=1/32\).

## Passage to an approximately cylindrical cell

Suppose \(A\) is maximizing and label 3 differs in Gaussian mass
by at most \(\delta=10^{-175}\) from a cylindrical indicator.
Correct the base of the approximate cylinder to mass \(1/3\)
by adding or removing base points with Gaussian mass equal to
its mass imbalance, at most \(\delta\). This corrected cylinder
differs from \(A_3\) by at most \(2\delta\). Transfer the indicated
points into label 3, and send points of the same volume back
to the other two labels in their exact original proportions,
using Gaussian nonatomicity. The result is a balanced
partition \(F\) with a cylindrical cell and label distance at
most \(2\delta\) from \(A\). Since Gaussian agreement changes
only when one endpoint changes labels, the stability decreases
by at most \(4\delta\). In particular
\(S_\rho(F)\ge S_\rho(T)-.001\).
The gain in (CYL1) is larger than \(4\delta\). The improved balanced
partition would beat \(A\), a contradiction.

The argument applies to every label and direction.
