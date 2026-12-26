# Joining supports on consecutive factorial moment windows

Let \(\Lambda(X^\alpha)=\prod_i\alpha_i!\), with any finite number of
variables. For a finite nonempty list \(A\) of distinct exponent columns,
put
\[
 g=\sum_{\alpha\in A}u_\alpha X^\alpha,\qquad
 \rho_j(\alpha)=\left(\prod_i(j\alpha_i)!\right)^{1/j},\qquad
 L_j(g)=\sum_{\alpha\in A}|u_\alpha|\rho_j(\alpha).
\]
Say \(A\) has margin \(\mu\in(0,1]\) on an interval \(I\) of
positive integers if, for every complex coefficient vector, some
\(j\in I\) satisfies
\[
                         |\Lambda(g^j)|\ge\mu L_j(g)^j .         \tag{1}
\]
Zero coefficients are allowed. The existence of a positive margin
is equivalent to projective nonvanishing on this interval. Indeed,
minimize the maximum of the normalized absolute moments on the
compact coefficient unit sphere. A singleton has margin one.

[Rocks, Theorem 3.12](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf)
adjoins an independent linear variable at every start. The
recurrence in its proof uses factorization of mixed moments.
Here the two groups can use exactly the same variables. We require
growth separation over the specified orders.

## Joining two groups

**Theorem.** Suppose \(A,B\) have sizes \(r,s\) and margins
\(\mu,\nu\) on \(I=[n,n+r-1]\) and \(J=[n+r,N]\), respectively,
where \(N=n+r+s-1\). Suppose for every \(\alpha\in A,\ \beta\in B\)
and \(j\in I,\ k\in J\),
\[
 \frac{\rho_k(\beta)\rho_j(\alpha)}
      {\rho_j(\beta)\rho_k(\alpha)}
                      \ge \frac{16N^2}{\mu\nu}.                  \tag{2}
\]
Then \(A\cup B\) has margin \(\min(\mu,\nu)/2\) on \([n,N]\).
Thus the length is exactly the sum of the two support sizes.

**Proof.** Write the phase as \(g+h\), with \(h\) supported on
\(B\). Assume each group has a nonzero coefficient, as otherwise
(1) already suffices. Under independent exponential random variables
of mean one the expectation of a polynomial is \(\Lambda\), and
the \(m\)-norm of a monomial is \(\rho_m\). Minkowski and Hölder
therefore give
\[
 |\Lambda((g+h)^m)-\Lambda(g^m)|
                 \le(L_m(g)+L_m(h))^m-L_m(g)^m .
\]
If \(m\) works in (1) and \(L_m(h)/L_m(g)\le\mu/(4N)\), then
\[
 (1+L_m(h)/L_m(g))^m\le e^{\mu/4}\le 1+\mu/3
\]
by the geometric series. The reverse triangle inequality gives
margin at least \((\mu-\mu/3)/(1+\mu/3)\ge\mu/2\) for the union.
The symmetric statement applies to \(h\).

Choose \(j,k\) witnessing the two given margins. Multiplying (2)
by the denominators and summing with absolute coefficient weights
gives
\[
 \frac{L_j(h)}{L_j(g)}\frac{L_k(g)}{L_k(h)}
                            \le\frac{\mu\nu}{16N^2}.
\]
At least one ratio is at most its respective threshold. This
proves the theorem, including coefficients on the projective boundary.

The nonvanishing conclusion holds over every characteristic-zero
field. Any putative coefficient vector would generate a finitely
generated extension of the rationals admitting an embedding into
\(\mathbb C\). The numerical margin is a complex assertion.

## A sufficient degree gap

Write \(D_\alpha=\sum_i\alpha_i\), and put
\[
 E(\alpha,\beta)=\frac12\sum_{\beta_i>\alpha_i}
 \begin{cases}
  1+\log\beta_i & \alpha_i=0,\\
  \log(\beta_i/\alpha_i)&\alpha_i>0 .
 \end{cases}
\]
A sufficient condition for (2) is
\[
 D_\beta-D_\alpha-E(\alpha,\beta)
                    \ \ge\ N\log(16N^2/(\mu\nu))                 \tag{3}
\]
for every cross pair. In particular it suffices to have
\[
 \min_{\beta\in B}D_\beta\ \ge\
       2\max_{\alpha\in A}D_\alpha+2N\log(16N^2/(\mu\nu))
\]
since \(E(\alpha,\beta)\le D_\beta/2\).

To check this, for one coordinate \(v\ge0\) put
\(F(t,v)=\log\Gamma(1+tv)/t\). We have
\[
 \partial_v\partial_t F(t,v)=v\psi_1(1+tv)
               \le 1/t,\qquad
 v\psi_1(1+tv)\ge (1-1/(2v))/t\quad (v,t\ge1)
\]
by the [trigamma bounds](MULTIVARIATE_ORIENTED_ENDPOINT_PRODUCT_CRITERION.md#a-gamma-chord-bound-in-both-orientations).
The upper bound holds also for \(0\le v<1\). Integrate in \(t\)
from \(j\) to \(k\) and in \(v\) between the two exponents. Use
the upper bound for decreases. For increases starting at zero
handle the step to one separately. By AM–GM on \(1,\ldots,l\),
\[
 F(l+1,1)-F(l,1)=
 \frac{\log((l+1)/(l!)^{1/l})}{l+1}
 \ge\frac{\log 2}{l+1}\ge\tfrac12\log(1+1/l).
\]
The last step uses that \((l+1)\log(1+1/l)\) decreases from
\(2\log2\). Summing gives a lower bound for the logarithm on the
left of (2) of
\((D_\beta-D_\alpha-E(\alpha,\beta))\log(k/j)\).
Use \(\log(k/j)\ge1/N\) under (3).

## Computing and propagating margins

Given any projectively nonvanishing block of length \(r=|A|\),
one may extract a certified positive margin by rational linear
algebra. Work in variables \(z_\alpha=u_\alpha\rho_1(\alpha)\).
Write \(H_j(z)\) for the corresponding rational moment forms and
\(d=1+\sum_{j\in I}(j-1)\). By the
[degree-\(d\) multiplication map](SFC_DEAMPLIFICATION_BRIDGES.md#b4-the-precise-missing-finite-dimensional-implication)
there are rational homogeneous forms \(V_{\alpha j}\) with
\[
 z_\alpha^d=\sum_{j\in I}V_{\alpha j}(z) H_j(z).
\]
Take \(\|z\|_\infty=1\) and use the identity at a maximizing
coordinate. With the absolute coefficient norm for \(V\), a valid
margin is
\[
 \mu=\left(\max\left(1,\max_{\alpha}
       \sum_{j\in I}\|V_{\alpha j}\|_1
       \left(\sum_{\gamma\in A}\rho_j(\gamma)/\rho_1(\gamma)\right)^j
                     \right)\right)^{-1}.
\]
Rational upper bounds inside the parentheses suffice. This procedure
certifies a margin when the shorter system is already known to
have no projective zero.

For a new monomial take \(s=1,\ \nu=1\). The
[finite free deletion algebra](FACTORIAL_SUPPORT_DELETION_FINITE_FREE_MOMENTS.md#finite-freeness-and-the-determinant)
then has rank \(\prod_{j=n}^{N-1}j\) after inverting the leading
resultant. Its proof of freeness uses just the stated deletion
window. By the theorem the last moment has nonzero multiplication
determinant under (2). The comparison proves this even when that
algebra is nonreduced.

Two direct ways to start the induction are useful.

* Start with a singleton and adjoin one term at a time. At the
  step from \(r\) to \(r+1\) use \(N=n+r\) and \(\mu=2^{1-r}\).
  Thus the explicit total-degree condition gives examples in every
  support size and every dimension at any prescribed start.
* For \(n\ge14\) take two columns with one private side of degree
  three and shared curvature at most \(5/2\). The
  [angular estimate (1)](MULTIVARIATE_PRIVATE_THREE_ALL_ANGLES.md)
  gives \(\mu=(20000(n+1)^2 8^{n+1})^{-1}\), independent of the
  dimension and exponents. In particular one may adjoin any third
  exponent \(\beta\) satisfying (3) at \(N=n+2\), and iterate with
  the new margin. One can also join two such pairs using their
  respective starting orders.

The bounds depend on the start. For a fixed finite range of starts
one may take the maximum required gap. This leaves unrestricted
supports and the all-start induction open.
