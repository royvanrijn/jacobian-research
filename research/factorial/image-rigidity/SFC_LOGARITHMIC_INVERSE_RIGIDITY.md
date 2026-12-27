# Consecutive coefficients of logarithmic inverses

At order \(m\) let \(Z_m\) be a real centered Gaussian of variance
\(1/m\). For any nonzero complex polynomial \(p\) of degree at most
two, the numbers \(\mathbb E p(Z_m)^m\) cannot vanish at three
consecutive positive integers. The change of variance is essential
to the formula used here. The proof also treats
\([z^m]\exp(mP(z))\) for polynomials of arbitrary degree. These
are the two [limiting systems for homogeneous triples](SFC_HOMOGENEOUS_TERNARY_SHIFTED_GATES.md).

The idea is to truncate the **logarithm** of an inverse, then
exponentiate the truncation. This keeps the number of relevant
critical values small even when polynomial approximations have very
high degree. The perturbation and attracting-basin argument comes
from [Liqsweep, *Polynomial composition rigidity via critical values*](https://hexagonmath.org/pdf/2611.01318v1),
Lemmas 2.1 and 3.1. That argument treats polynomial compositions.
We give the version for limits of rational maps below, accounting
for both exceptional values and for the possibility of exact inversion.

## 1. Contact from a gap

**Theorem 1 (logarithmic inverse).** Let \(R,S\) be complex rational
functions regular at zero with \(R(0)=S(0)=0,\ R'(0)=1\), excluding
\((R,S)=(t,0)\). Put
\[
 f(t)=R(t)e^{-S(t)},\qquad f_N(t)=R(t)(1-S(t)/N)^N .
\]
Suppose for all sufficiently large integers \(N\) that
\(f_N(\infty)\in\{0,\infty\}\) and that \(f_N\) has at most \(d\)
distinct critical values outside \(\{0,\infty\}\), where \(d\ge1\).
Then in every \(d\) consecutive positive orders \(m\), some
\[
          L_m=\operatorname{Res}_{t=0} f(t)^{-m}\,\frac{dt}{t}
\]
is nonzero.

*Proof.* Write \(u=f^{\langle-1\rangle}\) for the local inverse at
zero and \(\log(u(z)/z)=\sum_{m\ge1} c_m z^m\) with zero constant term.
Substitution \(z=f(t)\) gives
\[
       L_m=\operatorname{Res}_{z=0} z^{-m}\frac{u'(z)}{u(z)}\,dz
           =m c_m .
\]
If \(L_n,\ldots,L_{n+d-1}\) vanish, put
\(Q(z)=\sum_{j=1}^{n-1} c_j z^j\) and \(g(z)=z e^{Q(z)}\).
Then \(g-u=O(z^{n+d+1})\), hence
\[
                   F(z)=f(g(z))=z+O(z^{n+d+1}).
\]

First \(F\) cannot be the identity germ. Otherwise logarithmic
differentiation gives
\[
 h(g(z))(1+zQ'(z))=1,\qquad
 h(t)=t(R'(t)/R(t)-S'(t)).
\]
For nonconstant \(Q\), the rational function \(h\) would be
nonconstant, making \(g\) algebraic over \(\mathbb C(z)\).
A polynomial relation for the entire function \(g\) holds everywhere
after clearing denominators. Outside a large disk the leading
coefficient in \(g\) is nonzero and the polynomial root bound gives
at most polynomial growth. This contradicts growth along a ray where
the leading term of \(Q\) is real positive. Thus \(Q=0\) and
\(dS=dR/R-dz/z\) as rational differentials. At any pole of \(S\)
on the sphere the left side would have pole order at least two,
whereas the right side has at most simple poles. Hence \(S=0\),
forcing \(R(t)=t\), excluded above.

Now write \(F(z)=z+c z^{k+1}+O(z^{k+2})\), with \(c\ne0\) and
\(k\ge n+d\ge2\). For small real \(\delta>0\), the map
\((1+\delta^k)F\) has \(k\) distinct nonzero attracting fixed
points close to zero. Indeed at \(z=\delta w\), dividing the
fixed point equation by \(\delta^{k+1}w\) gives
\(1+cw^k+O(\delta)=0\) near each of the \(k\) simple limiting
roots. At the resulting points the multipliers are
\(1-k\delta^k+O(\delta^{k+1})\).

Fix such a \(\delta\). On a sufficiently small fixed neighborhood
of zero, chosen before \(\delta\), the rational maps
\[
    H_N=(1+\delta^k) f_N\circ g_N,\qquad
    g_N(z)=z(1+Q(z)/N)^N
\]
converge locally uniformly to \((1+\delta^k)F\), also in first
derivatives. The neighborhood can be chosen to keep the inner
images away from poles of \(R,S\). The simple attracting fixed
points therefore persist for large \(N\), by Rouché's theorem on
small disjoint disks and the strict multiplier bounds.

Each of these \(k\) basins contains a critical value of \(H_N\).
Here are details on the sphere. Fix one attracting point \(p\)
and a disk \(D\) about it in its full basin. If the basin contains
no critical value, it contains no critical point either, by forward
invariance. For every \(j\ge1\), all preimages of \(D\) under
\(H_N^{\circ j}\) belong to the basin. The restriction above \(D\)
is an unramified finite covering by properness and the chain rule.
As \(D\) is simply connected there is an inverse branch \(v_j\)
fixing \(p\). Another one of the attracting points, \(q\), has a
disk about it disjoint from this basin. Thus \(1/(v_j-q)\) is
holomorphic and uniformly bounded on \(D\), including at poles
of \(v_j\). Its derivative at \(p\) has modulus
\[
               |p-q|^{-2}|H_N'(p)|^{-j},
\]
unbounded as \(j\) grows, contradicting Cauchy's estimate.
A zero multiplier would itself give a critical point.

The basins are disjoint and avoid \(0,\infty\) because this
two-point set is forward invariant. On the other hand \(g_N\)
fixes zero and infinity, and has at most \(n-1\) critical values
outside this set, by the derivative factor
\(1+Q/N+zQ'\). The other derivative factor gives only zeros of
\(g_N\). Critical values of a composition lie among those of the
outer map and images of those of the inner map, also at poles
by local degrees. Thus \(H_N\) has at most \(d+n-1\) critical
values outside the set, contradicting \(k\ge n+d\). This proves
the theorem.

## 2. Rational phases

**Theorem 2 (exponential coefficients).** For nonzero rational
\(P\) regular at zero with \(P(0)=0\), let \(b\) be the order of
its pole at infinity, or zero if it has none. Let \(q_i\) be
the orders of its distinct finite poles. Then
\[
 [z^m]\exp(mP(z))\qquad(m\ge1)
\]
has a nonzero member in every window of length
\(d=b+\sum_i(q_i+1)\). For polynomials of degree \(d\) this
length is sharp, as \(P=z^d\) shows.

*Proof.* Use \(R(t)=t,\ S=P\). The map
\(B_N(z)=z(1-P(z)/N)^N\) sends infinity to infinity for large
\(N\), since even a finite \(P(\infty)\) differs from those \(N\).
At finite poles of \(P\) the image is infinity. Away from poles
and zeros of \(B_N\), critical points must satisfy
\[
                       1-P/N-zP'=0.                         \tag{1}
\]
Multiplying by the product of \((z-p_i)^{q_i+1}\) over the
finite poles \(p_i\) leaves a polynomial of degree at most \(d\),
nonzero at zero. The residue in Theorem 1 is the claimed
coefficient.

## 3. Quadratic Gaussian moments

**Theorem 3 (all starts).** For every nonzero \(p\in\mathbb C[x]\)
of degree at most two and every \(n\ge1\), some
\(\mathbb E p(Z_m)^m\ne0\) for \(n\le m\le n+2\).

*Proof.* A constant is immediate. For \(p(x)=A+B x,\ B\ne0\),
the generating function \(\mathbb E e^{mz p(Z_m)}\) equals
\(\exp(m(Az+B^2 z^2/2))\). Theorem 2 even gives length two.
In degree two divide by the leading coefficient and write
\(p(x)=A+B x+x^2\). Completing the square gives, near zero,
\[
 \mathbb E e^{mz p(Z_m)}
  =\frac{\exp(mP(z))}{\sqrt{1-2z}},\qquad
 P(z)=Az+\frac{U z^2}{2(1-2z)},\qquad U=B^2.                \tag{2}
\]
The root has value one at zero. The formula extends to complex
\(B\) by analyticity. In both cases the required moment is
\(m!m^{-m}\) times the coefficient of \(z^m\).

Use Theorem 1 with
\[
       R(t)=\frac{t}{(1+t/2)^2},\qquad S=P\circ R .
\]
For \(z=R(t)\) we have
\(tR'(t)/R(t)=(1-t/2)/(1+t/2)=\sqrt{1-2z}\).
Thus \(dt/t=dz/(z\sqrt{1-2z})\) and the desired coefficient in
(2) is precisely \(L_m\).

Here \(f_N=B_N\circ R\) sends infinity to zero. The only critical
points of \(R\) are the double pole at \(-2\) and the point \(2\)
with value \(1/2\). For \(U\ne0\), both critical values go to
infinity under \(B_N\) for large \(N\). Equation (1) contributes
at most three remaining critical values, since \(P\) has a single
simple finite pole and at most linear growth at infinity.
This includes cancellation of the linear growth. For \(U=0\)
there is at most one value from (1) and at most one further
finite nonzero value from \(R\). Even when \(P=0\), \(R\) is
nonidentity. Theorem 1 with \(d=3\) now applies in all cases.

Every \(U\in\mathbb C\) has a square root, so this also excludes
the entire two-parameter system (2). The length three is needed
for quadratics. At \(n=1\), take \(A=-1,\ B^2=-3/2\), for which
the first two moments vanish. All the polynomial nonvanishing
statements with rational data extend to characteristic zero by
embedding the field generated by finitely many coefficients over
\(\mathbb Q\) into \(\mathbb C\).
