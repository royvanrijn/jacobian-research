# Continuous separation for the frozen terminal-15 cores

At orders 14 and 15, every exact ordinary core used in the
[frozen near-miss experiment](MULTIVARIATE_TROPICAL_SYLVESTER_TERMINAL_FIFTEEN.md#gaussian-near-miss-experiment)
has disjoint Gaussian reference root arguments for every strength
\(\tau\ge0\). There are 13 distinct cores among the 27 references.
In particular no choice of physical bias or integer drift yields a
Gaussian contact on these cores.

There is also a direct ordinary consequence. Append unequal shared rows
to any of these cores, and put \(\eta=\max_i |b_i-a_i|/\max(a_i,b_i)\)
over the appended rows, with \(\eta=0\) for the empty tail. If
\(\eta\le 2^{-80}\), the two factorial moment polynomials at orders 14
and 15 are coprime. The tail size, signed gap and strength are unrestricted.
The certified tolerance is deliberately fixed and can be improved by
using the slack in the inequalities below.

## Interval certificate

For \(j=14,15\) the ordinary coefficient at \(k\) is
\[
 b_{j,k}=\binom jk\prod_i((j-k)a_i+kb_i)! .
\]
After a positive scalar and argument dilation, the reference polynomial is
\[
 F_j(t,z)=\sum_{k=0}^j a_{j,k}e^{c_{j,k}t}z^k,\qquad
 a_{j,k}=\frac{b_{j,k}}{b_{j,0}}
          \left(\frac{b_{j,0}}{b_{j,j}}\right)^{k/j},\qquad
 c_{j,k}=-\frac{k(j-k)}{2j}.
\]
It suffices to cover \(0\le t\le12\). The
[absolute curvature theorem](MULTIVARIATE_ABSOLUTE_CURVATURE_12.md)
gives separation for \(t\ge12\) including the ordinary core.

On each closed rational strength cell \(|t-t_0|\le h\), let
\(P_m(z)\) be the coefficient of \((t-t_0)^m\) in \(F_j(t,z)\).
For a proposed disk \(|z-z_0|\le r\), set \(V=|z_0|+r\).
Truncate at \(m=7\). The exponential Taylor remainder on the
disk is at most
\[
  \sum_{k=0}^j [z^k]P_0(z)\,
     e^{|c_{j,k}|h}\,\frac{(|c_{j,k}|h)^8}{8!}\,V^k .
\]
The same calculation bounds the effect of replacing every coefficient of
\(F_j(t,z)\) by a real coefficient with relative error at most
\(\epsilon=e^{45\cdot 2^{-80}}-1\). Add the term
\(\sum_k [z^k]P_0(z)\,e^{|c_{j,k}|h}\epsilon V^k\).

Expand each \(P_m\) at \(z_0\). From the resulting error bound
omit the single term \(P_0'(z_0)(z-z_0)\), and bound the absolute
value of every other term of bidegree \((m,l)\) by
\(|P_m^{(l)}(z_0)|h^m r^l/l!\). When their sum and the two error
terms above are strictly less than \(|P_0'(z_0)|r\),
Rouché's theorem supplies exactly one root in the disk for
every strength and coefficient array in the box. Pairwise
disjointness of all \(j\) certified disks gives all the roots.
A disk away from the real axis fixes the sign of the imaginary
part of its root. A real-centered disk with exactly one root
has a real root by conjugation.

The two families each have seven upper-half-plane disks.
Every cross-degree pair of disks with centers \(x,y\) and radii
\(r,s\) satisfies
\[
       |\operatorname{Im}(x\bar y)|>|x|s+|y|r+rs .
\]
The perturbation bound on the product shows that any two roots within
those disks have different arguments. Conjugation gives the lower
half-plane conclusion, and the degree-14 polynomial has no real roots.
Independent positive normalizing dilations preserve all arguments.
In particular the extra relative dilations from physical tail bias
and integer drift do not affect the certificate.

## Ordinary tails and replay

For the ordinary consequence, use the
[uniform exact chord estimate](MULTIVARIATE_DIFFUSE_PHYSICAL_EXCEPTION_POINTS.md#uniform-approximation-of-the-physical-pair).
After the positive endpoint normalization for the tail in each degree,
the tail factor at index \(k\) has log within
\(\eta t k(j-k)/j\) of \(c_{j,k}t\), where
\(t=\sum_i(b_i-a_i)^2/\max(a_i,b_i)\).
For \(t\le12\) and \(j\le15\) the difference is at most \(45\eta\).
It follows that each combined coefficient is in the certified relative
box. The absolute curvature theorem again covers \(t\ge12\), now at
zero Gaussian strength for the full ordinary profile.
A common zero is impossible over \(\mathbb C\), so the coprimality of
the rational ordinary polynomials holds over any characteristic-zero
field.

The [checker](verify_multivariate_terminal_fifteen_gaussian_contacts.py)
reads the exact core rows from the
[frozen input](multivariate_tropical_sylvester_verification.json).
It bisects rational strength cells and uses midpoint-radius ball
arithmetic at 160 bits for the strict comparisons. The midpoint
polynomial root finder proposes dyadic disk centers. The Rouché test
and the disk checks certify these disks for the whole cell.
The arithmetic enclosure model is described in
[Johansson, Sections II–III](https://arxiv.org/abs/1611.02831)
and the [Python-FLINT documentation](https://python-flint.readthedocs.io/en/stable/general.html).

Run from the repository root with Python 3.12 and python-flint 0.9.0
(FLINT 3.6.0 in the internal replay).

~~~sh
python3 research/factorial/image-rigidity/verify_multivariate_terminal_fifteen_gaussian_contacts.py
~~~

The internal replay accepted 2,554 certified cells, with maximum
bisection depth 14. The calculation excludes the 13 frozen cores throughout the physical
range, including the closest reference \(((7,8))\).
The existence of a physical terminal-15 contact for other exact ordinary
cores remains open.
