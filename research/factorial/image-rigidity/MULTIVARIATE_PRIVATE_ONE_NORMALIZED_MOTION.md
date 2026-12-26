# Normalized root motion with one private unit

Delete equal rows, orient the private row as \((1,0)\), and let
the other rows be arbitrary positive integer pairs. Put
\(d_i=b_i-a_i,\ S=\sum_{\rm shared}d_i^2/\max(a_i,b_i)\).
The ordinary moment polynomial is
\[
 Q_m(z)=m!\sum_{k=0}^m\prod_{\rm shared}(ma_i+kd_i)!\,z^k/k!.
\]

**Theorem.** For \(S\le3/20\) the roots of \(Q_n,Q_{n+1}\) have
disjoint arguments for every \(n\ge1\). This allows independent
positive rescaling and gives coprimality over any characteristic-zero
field by a rational Bézout identity. All roots at orders \(m\ge14\)
are simple in this range.

The cases of [Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
have restricted support. Here we permit both signs among the shared
gaps with no bound on dimension. The [earlier motion proof](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md)
gives \(S\le1/50\). We strengthen the starting angular inequality,
vary the individual slopes instead of raising the ratio to a power,
and divide the root functionals by their first moment. This removes
the need to estimate the inverse of that moment throughout the motion.

Use the [short orders](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md)
for \(n<14\). Write \(N=n+1\).

## A stronger initial gap

**Lemma.** For \(n\ge14\), let \(E_m(w)=\sum_{j=0}^m w^j/j!\),
\(E_n(nu)=E_N(Nv)=0\), and let \(\delta\) be the smaller angular
distance of \(u,v\) in radians. Then
\[
                 4\delta>|u-v|+n^{-2}.                         \tag{1}
\]
For \(n<256\) this follows from the [finite chord check](verify_multivariate_private_one_root_flow.py).
For \(n\ge256\) use the [remainder formulas and localization](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#the-remainder-and-its-radial-derivative)
(2) through (7) of the earlier proof. We recall the ingredients.
For order \(m\),
\[
 J_m(z)=1-e^{-mz}E_m(mz),\qquad zJ'_m/J_m=m(1-z)/A_m(z),\qquad
 A_m(z)=(1-z)\int_0^m(1-t/m)^m e^{zt}\,dt .
\]
At either root \(z\) of order \(m=n,N\), with \(r=|z|\),
\[
 r>.27,\quad |\arg z|\ge1-r>1.36/\sqrt m,\quad
 |1-z|<2.3(1-r),\quad
 |\log|J_N(z)/J_n(z)||\le3.2\sqrt m(1-r)/n.
\]
Also \(r e^{1-\Re z}>1\). On the disk \(\sqrt m(1-|z|)\ge1.35\)
we have \(|1-A_m|<.29\).

### The sign of the remainder

On that disk put \(a=1-\Re z,\ b=\Im z\). If \(|b|\le2.08a\),
then \(\Im(1-A_m)\) has the sign of \(b\), allowing zero.
Indeed integration by parts gives
\[
 1-A_m=\int_0^m\frac t m (1-t/m)^{m-1}e^{(1-1/m)t}
                           e^{-(a-1/m)t+ibt}\,dt.
\]
The product of the power and the first exponential is decreasing.
For \(b>0\), scale by \(a-1/m\). The frequency
\(\omega=b/(a-1/m)\) is at most 2.2. All partial integrals of
\(s e^{-s}\sin(\omega s)\) from zero are nonnegative. It suffices
to check the minima at \(L=2k\pi/\omega,\ k\ge1\), where the
integral equals
\[
 \frac{2\omega}{(1+\omega^2)^2}
       \left[1-(1+L(1+\omega^2)/2)e^{-L}\right].
\]
The subtracted term decreases with \(L\ge2\pi/2.2\) at fixed
\(\omega\), and increases with \(\omega\) at fixed \(L\).
The corner gives less than one. Integrating against the decreasing
factor proves the sign. Use conjugation for \(b<0\).

Suppose (1) fails. Write \(l=|\log(|u|/|v|)|\). Since the path
linear in logarithmic coordinates stays in the unit disk,
\(4\delta\le\sqrt{l^2+\delta^2}+n^{-2}\).
If \(l\ge40/n^2\) then \(\delta<.27l\). Starting at the outer
root \(z_0\) of order \(m\), take
\(z=z_0 e^{(-1+i\mu)t},\ 0\le t\le l,\ |\mu|\le.27\).
Throughout, \(|\Im z|\le2.08(1-|z|)\). This holds initially by
squaring the localization bound, and the change is at most the
path length \(\sqrt{1+\mu^2}(|z_0|-|z|)\).
At the inner order \(k\) we obtain
\[
 -\partial_t\log|J_k(z)|
 = k\Re ((1-i\mu)(1-z)/A_k(z))\ge .33 k(1-|z|).
\]
In fact \(1/A_k\) has real part at least \(1/1.29\), and its
imaginary part has the sign of \(b\). When \(|b|\ge.27a\) the
imaginary part of \((1-i\mu)(1-z)\) has the opposite sign, and
\((1-.27\cdot2.08)/1.29>.33\). When \(|b|<.27a\), use the disk of
center \(1/(1-.29^2)\) and radius \(.29/(1-.29^2)\) for \(1/A_k\).

Thus \(.33kl\le3.2\sqrt m/n\). With \(D=N-nu/v=X+iY\) we get
\[
 |D-1|\le n\sqrt{l^2+\delta^2}\exp(\sqrt{l^2+\delta^2})
       <10.2/\sqrt n .
\]
Here \(\sqrt{l^2+\delta^2}<.001\). For \(l<40/n^2\) use
\(\delta\le(l+n^{-2})/3\) for the same conclusion directly,
including the case \(l=0\). Since \(n|u-v|=|v||D-1|\), with
\(r=|v|\) we have
\[
       |Y|\le(n+.64)\delta\le .26(r|D-1|+1/n)<.17 .              \tag{2}
\]

### Comparing the short integral with an exponential

By the [exact integral](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#the-short-integral-between-the-roots),
\[
                  1=\int_0^D (1-t/N)^n e^{vt}\,dt.
\]
Here \(0<X<1.64\). If \(\Re v\le0\), integration along the real
then vertical segments bounds the modulus by
\[
       (1-e^{-.996 X})/.996+.17e^{.18}e^{-.996 X}<1.
\]
Indeed \(n/N>.996\), the vertical factor is at most
\(\exp(|Y|+nY^2/(2(N-X)^2))\), and the bound increases in \(X\).
So \(\Re v>0,\ r>.36\).

Integrate instead along the straight segment. For \(t\) on it,
\[
 |n\log(1-t/N)+t|
 \le N^{-1}\left(|t-t^2/2|+|t|^2/(2N)
                         +|t|^3/(3(N-|t|))\right)<.54/N .
\]
Use \(|t|<1.64\) and \(|t(2-t)|\le1+.17^2\) by squaring for
\(0\le\Re t\le1.64,\ |\Im t|\le.17\).
The integral changes by at most \(1.1/n\) on replacing its
integrand by \(e^{-(1-v)t}\), whose modulus is at most \(e^{.17}\).
With the principal logarithm this gives
\[
 D_0=-\frac{\log v}{1-v}=\int_0^1\frac{ds}{1-s(1-v)},\qquad
                   |D-D_0|\le1.15/(nr).                         \tag{3}
\]
Indeed \(|e^{-(1-v)D}/v-1|\le1.1|1-v|/(nr)\). The logarithm
has modulus at most this bound divided by one minus the bound.
There is no winding ambiguity since
\(|\Im((1-v)D)|\le1.64+.17\) and \(|\arg v|\le\pi/2\), so the
sum is less than \(2\pi\) minus the log error.

Set \(b=|\Im v|,\ \theta=|\arg v|\). From the integral for \(D_0\),
\[
 |\Im D_0|=b\int_0^1\frac{s\,ds}{|1-s(1-v)|^2}
       \ge\max\{b/2,\ b|D_0-1|/|1-v|\}.
\]
Indeed the denominators before squaring are at most one.
The inequality \(r e^{1-\Re v}>1\) gives
\((1-r)^2\le 2r(1-\cos\theta)\). Hence
\(|1-v|\le2\sqrt{2r}\sin(\theta/2)\) and \(b/|1-v|\ge r/2\).
Consequently (2) and (3) force
\[
 .24 b\le |\Im D_0|-.26r|D_0-1|
        \le (1.15/r+.26\cdot2.15)/n .
\]
For \(\theta\ge.25\) use \(b>.36\cdot.247\).
For \(\theta<.25\) use \(r>.75\) and
\(b>.75\cdot.98\cdot1.35/\sqrt n\). Both contradict the display,
proving (1).

## Positive interpolation and normalized functionals

For each shared row put \(\sigma=\operatorname{sign}d\) and take
one slope \(\beta=|d|/(a+\sigma\ell h)\) for each index
\(1\le\ell\le d\) if \(d>0\), or \(0\le\ell<|d|\) if \(d<0\).
Let \(h=1/m\) and for \(0\le t\le1\) use
\[
 G(w)=\prod\left(\frac{1+\sigma t\beta w}
                       {1+\sigma t\beta}\right)^\sigma,\qquad
 (k+1)p_{k+1}=mG(kh)p_k,\qquad p_m=1.
\]
At zero and one the polynomial \(\sum p_k u^k\) has respectively
the roots of \(E_m(mu)\) and a positive rescaling of \(Q_m\).
For \(h\le1/14\),
\[
 S/(1+S/14)\le\sum\beta\le S/(1-S),\qquad
                         |\partial_h\beta|\le\beta^2.
\]
This follows rowwise using \(|d|/\max(a_i,b_i)\le S\). The
logarithmic derivative of \(G\) on \([0,1]\) is bounded by
\(B/(1-B)\) with \(B\ge\sum\beta\) as below. The coefficient
ratio bound in the [earlier proof](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#turning-on-the-factorial-weights)
gives \(|u|\le\exp(B/(14(1-B)))<U=1.016\).

At a root take the sequence \(X\) of [equation (10)](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#a-closed-recurrence-at-a-root).
The same summation, which uses only the coefficient recurrence and
\(G(1)=1\), gives
\[
 X_0=0,\qquad X_{j+1}=D_j+u(G(W_h)X)_j,\quad
 (W_hX)_j=X_{j+1}+\min(jh,1)X_j,\quad
 D_j=\prod_{\ell<j}(1-\min(\ell h,1)).
\]
Here \(X_j=-u^{-1}\sum_{k=0}^m p_k u^{k-m}
\prod_{\ell=0}^{j-1}(kh-\ell h)\), vanishing past \(m\).
Subtract \(D_j\) times the equation at zero. After normalizing
by \(X_1\) we obtain
\[
 Y_0=0,\quad Y_1=1,\quad
 Y_{j+1}=D_j+u\{(G(W_h)Y)_j-D_j(G(W_h)Y)_0\},\quad j\ge1.        \tag{4}
\]
We prove below that this is a contraction in a weighted sequence
norm. Applied before division with initial value \(X_1=0\), the
homogeneous equation would then give \(X=0\), impossible since
\(X_m=-D_m/u\). Thus the normalization is valid and all the roots
are simple by the formula for \(X_1\).

## Sequence bounds and their verification

Use either interval \([S_-,S_+]=[0,.13],[.13,.15]\) and a time
interval \([t_-,t_+]=[(k-1)/64,k/64]\). Put
\[
 B=S_+/(1-S_+),\quad b=t_+ B,\quad
 g=(1+t_- S_-/(1+S_+/14))^{-1},\quad C=Ug .
\]
All bounds below are for that box. For nonnegative sequences define
\[
 (W y)_j=y_{j+1}+\min(j/14,1)y_j,\quad
 A(y)=(I-bW)^{-1}y,\quad (Py)_j=j y_j .
\]
The inverse uses its positive geometric series.
The coefficients \(g_i\) of \(G\) satisfy \(g_0\le g\),
\(0\le g_{i+1}\le b g_i\). Indeed the constant follows by
multiplying the factors at one before normalization. Each
monomial contributing to degree \(i+1\) is obtained from a
degree \(i\) monomial by adding one slope factor. Thus
\(|G(W_h)Y|\le g A(|Y|)\). At \(j=1\) take advantage of
\(D_1=1\) and \((W_h y)_0=y_1\). The difference in braces in (4)
has coefficients \(g_i-g_{i+1}\) on \((W_h^iY)_1\) and is
majorized by \(g A(|Y|)_1\) alone.

### Solving a positive comparison

For nonnegative input \(s\) with \(s_0=0\) and tail ratio
\(r=2.1\) or \(2.4\), construct an upper solution
\[
 y_0=0,\quad y_1=s_1,\qquad
 y_{j+1}\ge s_{j+1}+C(a_j+\mathbf1_{j>1}a_0),\qquad a=A(y).
                                                                  \tag{5}
\]
Retain indices through \(K=32\) and extend \(y\) geometrically
with ratio \(r\) there. Require
\(s_{K+1+i}\le s_{K+1}r^i\) for \(i\ge0\).
Then \(a_K=M_K y_K,\ M_K=1/(1-b(1+r))\), with the same tail
ratio. Increase \(s_K\) by \(2s_{K+1}/(r-CM_K)\) to provide
slack and use equality up to \(j=K-1\). Writing
\(a_j=M_j y_j+P_j+Q_j a_0\) with \(P_K=Q_K=0\) gives
\[
 \begin{split}
 M_j&=(1-b\min(j/14,1)-b C M_{j+1})^{-1},\\
 P_j&=bM_j(P_{j+1}+M_{j+1}s_{j+1}),\\
 Q_j&=bM_j(Q_{j+1}+M_{j+1}C\mathbf1_{j>1}),\\
 a_0&=b(M_1s_1+P_1)/(1-bQ_1).
 \end{split}
\]
These follow by eliminating \(a_{j+1}\) in the inverse recurrence.
Verify positive denominators and (5) strictly at \(j=K\).
The tail then follows by multiplying that inequality by powers
of \(r\). Denote the resulting bound by \(\mathcal S_r(s)\).

For \(s_j=1\) at \(j\ge1\), let \(y=\mathcal S_{2.1}(s)\) and
\(a=A(y)\). The linear part of (4) has norm strictly below one
in \(\sup_{j\ge1}|Y_j|/y_j\). There is strict slack at every
finite index and uniform slack in the geometric tail by the
strict test at \(K\). Thus (4) defines a unique sequence on the
whole disk, bounded by \(y\). This proves the claimed contraction.

### Differences in the root and reciprocal order

For the \(u\) Lipschitz bound take \(y^u=\mathcal S_{2.1}(s^u)\)
with \(s^u_1=0\) and \(s^u_{j+1}=g(a_j+\mathbf1_{j>1}a_0)\).
For \(h\) use
\[
 J=\frac{bB}{1-b}a+bB A(Wa)+bA(Pa),\qquad
 s^h_{j+1}=\binom j2(1+C a_0)+C(J_j+J_0),\quad s^h_1=0,\qquad
 y^h=\mathcal S_{2.4}(s^h).
\]
Indeed \(gJ\) bounds the variation per unit \(h\) of \(G(W_h)\)
at fixed sequence bounded by \(y\). The three terms account
respectively for the constant multiplier, the degree \(i\) slope
products costing \(iB\), and the variation of \(W_h\) bounded by
\(P\). The product rule for powers of \(W_h\) gives the two
resolvents in the last term. The \(D_j\) difference costs
\(\binom j2\). Subtracting (4) and iterating the positive linear
bound (5) proves the stated estimates. For the larger norm the
iteration of the remaining difference still tends to zero since
the original two solutions are bounded by \(y\) and the linear
comparison contracts in the \(y\) norm.
All tails used here are valid upper bounds. After a mark \(P\)
the ratio can be increased from \(2.1\) to \(2.4\) because
\(2.1(1+1/K)<2.4\). The binomial term increases by a factor
at most \((K+1)/(K-1)\) there.

## Integrated comparison

Let \(Z(y)_0=0,\ Z(y)_j=y_{j+1}/(j+1)\) for \(j\ge1\), and
write \(Z=A(Z(y))\) for the resolved sequence in the next bounds.
Its tail can again be enlarged to the input geometric ratio.
For \(V=\dot u/u\), bounds on its modulus and Lipschitz constants
in \(u,h\), respectively, are
\[
 \begin{split}
 v&=B/(1-b)+B Z_1-B,\\
 v_u&=B A(Z(y^u))_1,\\
 v_h&=B^2/(1-b)^2+B A(Z(y^h))_1+B^2 A(Z)_1+Bb A(PZ)_1 .
 \end{split}                                                     \tag{6}
\]
To see this, the weight velocity is
\[
 \partial_t\log G(w)=-c+\sum_{j\ge1}l_j w^j,\quad
 c=\sum\frac{\beta}{1+\sigma t\beta},\qquad
 l_j=\sum\beta(-\sigma t\beta)^{j-1}.
\]
By the [discrete summation identity](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#the-logarithmic-velocity),
\(V=c-\sum_{j\ge1}l_j(W_h^{j-1}Z(Y))_1\). Indeed summation sends
the falling product of length \(i\) to that of length \(i+1\)
divided by \(i+1\), and \(W_h\) at row zero shifts once.
Use \(|l_j|\le B b^{j-1}\), with cost \(jB\) times this bound
for its \(h\) variation. The constant costs \(B^2/(1-b)^2\).
For the first line of (6), separate the constant one in
\(Y_2=1+u\{(G(W_h)Y)_1-(G(W_h)Y)_0\}\).
Then \(|c-l_1/2|\le B/(1-b)-B/2\), while the bound on
\(|Y_2-1|\) is \(y_2-1\). This saves the displayed \(B\).

Let bars denote the sums of the box bounds times \(1/64\)
over time, separately on each curvature interval. The
[checker](verify_multivariate_private_one_normalized_motion.py)
verifies
\[
        M=e^{\bar v}(e^{U\bar v_u}-1)/U<.24,\qquad
                      \bar v_h(1+UM)<.245 .
\]
Indeed for two moving roots and \(\epsilon=1/n-1/N\),
their distance \(d\) has upper derivative at most
\((v+U v_u)d+U v_h\epsilon\). Thus
\(d(t)\le(d(0)+U\bar v_h\epsilon)\exp\int_0^t(v+U v_u)\).
Integrating \(v_u d+v_h\epsilon\) bounds the change of their
lifted angular difference by \(M d(0)+\bar v_h(1+UM)\epsilon\).
All roots continue by simplicity, the disk bound and the nonzero
constant and leading coefficients. By (1) the angular change
cannot take the difference to a multiple of \(2\pi\).

## Replay and limitation

Run from the repository root with python-flint 0.9.0.

```sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_root_flow.py
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_normalized_motion.py
```

The second checker uses 160 bits, checks the new scalar gap
estimates and solves (5) in 128 boxes. Both commands accept
`--extra-bits 128`. The first checker supplies the bounded
part of (1). The proof handles the unbounded orders analytically.

The geometric estimate in (5) needs \(r(1-b(1+r))>C\).
At larger curvature the maximum of the left side over \(r>0\)
can fall below \(C\). For example with the same prescription at
\(S_+=1/4,\ t_+=1\) the maximum is \(1/3\) while \(C>.8\).
Thus changing the geometric ratio alone cannot cover the full
[intermediate interval](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication).
