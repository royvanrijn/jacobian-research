# Positive sums of moments on intervals and unbounded domains

Let \(f_i\) be a finite nonempty list of nonzero complex functions,
each of one of the following types, with the indicated domain \(I_i\).

1. On \([0,1]\), a polynomial, possibly constant.
2. On \([0,\infty)\), \(e^{-a x}P(x)\), \(a>0\), with \(P\) a polynomial.
3. On \(\mathbb R\),
   \[
        e^{-a x^2}H(x),\qquad H(x)=\sum_{j=1}^k P_j(x)e^{b_jx},
        \qquad a>0,\quad b_1<\cdots<b_k\ \text{real},
   \]
   with nonzero polynomial coefficients \(P_j\).

**Theorem.** For any real \(c_i>0\) the sequence
\[
                        \sum_i c_i\int_{I_i} f_i(x)^m\,dx
\]
is nonzero for infinitely many positive integers \(m\). The same
holds restricted to multiples of any fixed positive integer, by
raising every function to that power and collecting equal exponents.

[Müger and Tuset, Theorem 2.1](https://arxiv.org/pdf/1910.12148)
give a positive root limsup for one polynomial on the unit interval.
We adapt their continuation in the reciprocal variable. Here the
functions on unbounded domains have infinitely many possible inverse
branches. We only follow those required at real contour crossings.
The conclusion needed for the [support bound](SFC_HOMOGENEOUS_BINARY_SUPPORT_WINDOW.md)
is absence of an identically zero tail.

## 1. Inverse branches along a ray

Consider one nonconstant function \(f\), extended to the plane.
Choose a ray \(w=r e^{i\theta}\), \(r>0\), simultaneously for the
list, missing all nonzero critical values of each function, finite
endpoint values and constant values. These forbid at most countably
many angles. Also omit the limiting directions of \(f(x)\) at
infinite real ends and on either side of real zeros. These limits
exist by dominance of the extreme term on each tail and by local
factorization. In particular there are only finitely many real
zeros on each domain.

The ray can be taken to meet the real images only transversally.
Indeed \(\operatorname{Im}(f'(x)\overline{f(x)})\) is real analytic.
If identically zero, omit the constant phase on each component
away from the zeros. Otherwise omit the directions at its isolated
zeros. There are finitely many crossings, since they are isolated
and confined to compact sets away from the real zeros and ends.
Several crossings may have the same value of \(w\).

We claim that any local inverse \(v(w)\) with \(f(v)=w\) can be
continued inward along this ray for every \(r>0\), and that
\[
                \frac{w}{f'(v(w))}=O(1)\qquad(r\downarrow0).       \tag{1}
\]
For a polynomial the quotient tends to zero. To justify this,
continue by the local inverse theorem. At a positive limiting
radius a bounded subsequence of inverse values gives a finite
regular preimage and continuation. At radius zero a bounded
subsequence gives a root \(v_0\) of some multiplicity \(d\).
In a small disk around it the boundary values of \(|f|\) are
bounded away from zero. The branch is trapped in that disk
once it enters at sufficiently small radius, and local
factorization gives \(w/f'(v)=O(r^{1/d})\).
These arguments settle the polynomial case and all cases with
a bounded subsequence. In the remaining case \(|v|\to\infty\).

For type 2, \(f'/f=-a+O(1/|v|)\) at infinity.
It remains to show that for type 3, along such an escaping
branch,
\[
                         f'/f=-2av+O(1).                         \tag{2}
\]
The following observation rules out escape through nearly
imaginary arguments, even with cancellation among the exponentials.
For all sufficiently large \(|z|\), some radius \(1/2<\rho<1\)
has
\[
      \min_{|u|=\rho}|H(z+u)|
            \ \ge\ c\max_j |P_j(z)e^{b_jz}|
\]
with a fixed \(c>0\). Otherwise normalize by this maximum along
a sequence with \(|z|\to\infty\) and vanishing best lower bound.
Pass to a convergent subsequence of the normalized coefficients.
Since \(P_j(z+u)/P_j(z)\to1\) uniformly for \(|u|\le1\), the
normalized functions converge on the closed disk to a sum of
exponentials with maximum coefficient modulus one. Distinct real
exponents give linear independence by the Vandermonde determinant.
The limit has a zero-free circle of radius in \((1/2,1)\), a
contradiction.

If \(|\Re z|\le|\Im z|/2\), the Gaussian factor on that circle
has modulus at least \(\exp(c'|z|^2)\) for some \(c'>0\)
and large \(|z|\), whereas the maximum in the lower bound is
at least \(\exp(-C|z|)\). Thus \(|f|\) on the circle exceeds
the starting radius of the ray segment. An escaping inverse
branch cannot visit \(z\), since it would have to cross that
circle. In the complementary region \(|\Re z|>|z|/\sqrt5\)
the extreme exponential dominates every polynomial loss and
\(H'/H=O(1)\). This proves (2).

In both escaping cases \(dv/d\log r=w/f'(v)\) is bounded.
This excludes escape at a positive limiting radius by integration
on a finite log interval, and proves (1) at zero.

## 2. Continuing the integral

For large \(|w|\) use the germ
\[
        J_f(w)=\int_I\frac{f(x)}{w-f(x)}\,dx
               =\sum_{m\ge1} w^{-m}\int_I f(x)^m\,dx .
\]
Each function is bounded and integrable. Off its real contour
image and zero, the integral is holomorphic by local domination.
Starting outside all the images, continue along the chosen ray.
At a crossing, deform the real segment near each preimage by a
small semicircle avoiding the moving pole. The complex inverse
there is simple and the arc can be chosen to keep the pole on
its initial side throughout a neighborhood of the crossing.
On the other side the deformed integral equals the undeformed
one plus a signed residue contribution
\[
                           \pm2\pi i\,w/f'(v(w)).
\]
Disjoint segments handle simultaneous crossings. Continue each
correction by Section 1. Thus at small \(r\) there are only
finitely many corrections, all bounded, and those for
polynomials tend to zero. Constants have no crossings.

To evaluate the undeformed integrals, put \(L=\log(1/r)\).
For small \(r\) we have
\[
           |f(x)/(w-f(x))|\le C\min(1,|f(x)|/r).                 \tag{3}
\]
Indeed near real zeros and on infinite ends the omitted
directions give uniform angular separation, and on the
remaining compact part \(|f|\) is bounded below.
On the unit interval the integral tends to \(-1\) by dominated
convergence. For type 2 substitute \(x=Ly/a\). For type 3
substitute \(x=\sqrt{L/a}\,y\). After extracting the Jacobian,
the integrands converge almost everywhere to minus the
indicator of \(0<y<1\) or \(|y|<1\), respectively.
This follows from the real tail estimates
\(\log|f(x)|=-ax+O(\log(2+x))\) and
\(\log|f(x)|=-ax^2+O(1+|x|)\), respectively.
On \(|y|\ge 2\) in the corresponding domain, (3) gives an
integrable bound \(C e^{-|y|/4}\) for large \(L\), and on the
bounded part (3) suffices. Consequently the continued integrals
have asymptotics
\[
                -1+o(1),\qquad -(1+o(1))L/a,\qquad
                          -(2+o(1))\sqrt{L/a}
\]
in the three cases.

If the positive weighted sum of moments vanished eventually,
the corresponding sum of germs would be a polynomial in
\(1/w\) with zero constant coefficient. This identity persists
along the ray. Positivity prevents cancellation of the largest
displayed scale, so the sum does not tend to zero, yet grows
more slowly than \(1/r\). Neither the zero polynomial nor a
nonconstant polynomial is possible. This proves the theorem.
