# Joint low-mixing exclusion through correlation \(0.955\)

Write \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\), and let
\(p_i(t)\) be the circular widths of a balanced three-cell partition.
Put \(m(t)=1-\sum_i p_i(t)^2\) and \(M=\int m\,d\nu\).
All profiles with \(M\) at most the indicated threshold have strictly
lower noise stability than the simplex.

| Correlation interval | Mixing threshold | Certified stability deficit greater than |
| --- | ---: | ---: |
| \([.88,.90]\) | .120 | .001996 |
| \([.90,.91]\) | .110 | .000782 |
| \([.91,.925]\) | .087 | .000857 |
| \([.925,.94]\) | .056 | .000615 |
| \([.94,.95]\) | .026 | .000530 |
| \([.95,.955]\) | .007 | .000471 |

The same conclusions hold for the independently aligned-arc stability
of any balanced widths. The proof uses the individual indicator
norms and their radial projections. It therefore applies even when
the independently centered arcs overlap.

## Radial Laguerre levels

Radial projection commutes with the Gaussian noise operator. Its
orthonormal functions \(L_j(t)\) have eigenvalues \(r^{2j}\). Put
\(b_{ji}=\int p_iL_j\,d\nu\) and \(R_{2j}=\sum_i b_{ji}^2\).
The radial Hermite mass beyond the constant is \(2/3-M\), and the
nonradial mass is \(M\), by orthogonal projection. For every real
\(\lambda\), since \(0\le p_i\le1\) and \(\int p_i\,d\nu=1/3\),
\[
 \pm b_{ji}\le \frac{\lambda}{3}
          +\int(\pm L_j(t)-\lambda)_+\,d\nu(t).
\]
The following rational cutoffs verify the indicated caps \(C_j>R_{2j}\).

| Laguerre degree \(j\) | Positive cutoff | Negative cutoff | \(C_j\) |
| --- | ---: | ---: | ---: |
| 1 | .595 | .099 | .2164 |
| 2 | .334 | .463 | .1529 |
| 3 | .251 | .449 | .1239 |
| 4 | .247 | .404 | .1073 |

If \(\sum_i b_{ji}=0\) and each \(b_{ji}\in[-a,b]\), where \(a<2b\)
and \(b<2a\), the maximum squared sum is \(a^2+b^2+(a-b)^2\).
The vertices of the plane section of the box are the permutations
of \((-a,b,a-b)\). The verifier subdivides \([0,32]\) using
interval polynomial evaluation. It integrates each sign-definite piece
using the exponential antiderivative of the polynomial and bounds
the remaining short pieces by their interval upper bounds. Beyond
\(32\) it integrates the polynomial with absolute coefficients.

The first two radial levels admit the stronger joint cap
\[
 R_2+\frac7{10}R_4<\frac{283}{1000}. \tag{LM1}
\]
Write \(a_i=b_{1i}\), \(b_i=b_{2i}\). For each half-integer
\(\eta\in[-6,6]\) and sign \(\epsilon=\pm1\), apply the same
positive-part bound to \(\eta L_1+\epsilon L_2\) at the stored
rational cutoff. Split the directed first-coordinate interval
\([-.366205,.270311]\) into 64 adjoining rational intervals.
On each interval \(I\) subtract \(\min_{a\in I}\eta a\) from
the bound on \(\eta a_i+\epsilon b_i\), taking the minimum
over the prices. Round every resulting conditional bound outward.

For each choice of intervals for \(a_1,a_2\), intersect the interval
for \(a_3\) with the negated sum of those two intervals. Bound
the three squares at the respective endpoints. The three
conditional intervals for \(b_1,b_2,b_3\) intersect
\(\sum b_i=0\) in a polytope. The squared sum is convex, so it
suffices to fix two coordinates at their endpoints and check the
inferred third coordinate. Retain the individual caps on \(R_2,R_4\)
as well. The integer enumeration uses scale \(64{,}000{,}000\) and
checks that the absolute values of the scaled conditional endpoints
are bounded by this scale. The derived coordinate has magnitude at
most twice the scale, so the three-square sum is at most six times
the square of the scale before feasibility testing. The integer
objective in the check is strictly within signed 64-bit range.

## The first nonradial weight

The modulus of each first circular Fourier coefficient is at most
\(\sin(\pi p_i)/\pi\), by maximizing against the cosine aligned to its
phase. Put \(v_i=\sin(\pi p_i)\). The sum of the widths is one, so
\(v_i=\sin(\pi p_j+\pi p_k)\le v_j+v_k\).
Also \(v_i\le4p_i(1-p_i)\). Indeed, for \(x=|2p_i-1|\),
concavity gives \(\sin(\pi x/4)\ge x/\sqrt{2}\), and then
\(\cos(\pi x/2)\le1-x^2\). Thus
\(\sum_i v_i^2\le(\sum_i v_i)^2/2\le8m(t)^2\).
Minkowski in the label coordinates gives
\[
 W_1\le \frac{16}{\pi^2}\left(\int\sqrt{t}\,m(t)\,d\nu(t)\right)^2
 \le U(M):=\frac{16}{\pi^2}M^2\bigl(1+\log[2/(3M)]\bigr).
\]
The last step maximizes the integral of the increasing weight
\(\sqrt t\) under \(0\le m\le2/3\) at fixed \(M\). The maximal
profile sets \(m=2/3\) on the upper tail of \(\nu\)-mass \(3M/2\)
and zero elsewhere. The conditional mean of \(t\) there is
\(1+\log[2/(3M)]\), so use concavity of \(\sqrt t\).
Set \(U(0)=0\).

## Correlation comparison

With \(a=r^2-r^{10}\), \(b=r^4-r^{10}\), inequality (LM1) gives
\[
 a R_2+b R_4
 \le \frac{283}{1000}a+\left(b-\frac7{10}a\right)_+ C_2 .
\]
Bound the remaining radial levels by \(C_3,C_4\) and a tail
eigenvalue \(r^{10}\). The nonradial contribution is at most
\(r^2M+(r-r^2)U(M)\). Combining the contributions gives
\[
 S_r(A)\le \frac13+\frac23r^{10}
     + \frac{283}{1000}a+\left(b-\frac7{10}a\right)_+ C_2
     + (r^6-r^{10})C_3+(r^8-r^{10})C_4
     + (r^2-r^{10})M+(r-r^2)U(M).
\]
The bound increases with \(M\) on \([0,2/3]\). At the indicated
mixing cap it is the maximum of two explicit polynomials in \(r\).
The checker verifies that each polynomial's derivative exceeds
the simplex derivative on each slab and that each polynomial is
strictly below the simplex at the right endpoint.

[Directed checker](check_three_cell_high_rate_joint_low_mixing.py)
· [Simplex formula and rate comparison](THREE_CELL_RADIAL_ANGULAR_CHORDS.md)

    .venv/bin/python -B research/plurality-stability/check_three_cell_high_rate_joint_low_mixing.py
