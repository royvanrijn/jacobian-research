# Directional Gaussian pairing from tilted centroid mirrors

Let \(A\) be an actual planar three-cell Gaussian noise-stability
maximizer at \(0<r<1\) with positive prescribed masses. Let
\(m_k=\int_{A_k}x\,d\gamma_2(x)\), and choose a unit direction \(e\)
perpendicular to \(m_k\). Write \(x=u+ve\), with \(u\in e^\perp\),
and let \(A_\ell^u=\{v:u+ve\in A_\ell\}\). For the two labels \(i,j\)
other than \(k\), put
\[
 B_{ij,e}(q)
   =\int_{e^\perp}
      \Pr\{V\in A_i^u,\ V'\in A_j^u\}\,d\gamma_1(u),
       \qquad -1\le q\le1,                                  \tag{TCP1}
\]
where \(V,V'\) are scalar standard Gaussians of correlation \(q\).
There is \(c>0\) such that
\[
                         B_{ij,e}(q)\ge c\sqrt{1-q}.
                                                               \tag{TCP2}
\]
For balanced maximizers \(c\) can be chosen uniformly on compact
positive-correlation bands. In particular, almost-everywhere
positive-width separation of the two labels along these fibres
is impossible if the width has a uniform positive lower bound.

Writing \(\Sigma_{ij}\) for the regular interface of the two labels,
\[
 \lim_{q\uparrow1}\frac{B_{ij,e}(q)}{\sqrt{1-q}}
       =\frac1{\sqrt\pi}\int_{\Sigma_{ij}}|N_{ij}\cdot e|\,d\nu_2 .
                                                               \tag{TCP3}
\]
In particular the directional surface integral on the right is
strictly positive, uniformly so for balanced maximizers on compact
positive-correlation bands.

There is also a weighted restriction on directional interfaces.
Write \(N_k\) for the outward unit normal to cell \(k\),
\(d\nu_d\) for Gaussian surface measure in dimension \(d\), and
\(M_r^{[d]}\) for the relative Mehler density. Put \(c_0=r/[2(1+r)]\),
\(\sigma=\sqrt{1-r^2}\), and
\[
 \begin{aligned}
 I_{k,e}&=
 \iint_{\substack{x,y\in\partial^*A_k\\
                  N_k(x)\cdot e>0,\ N_k(y)\cdot e<0}}
 M_r^{[2]}(x,y)|N_k(x)\cdot e\,N_k(y)\cdot e|
                                     \,d\nu_2(x)d\nu_2(y),\\
 C_{k,r}&=\frac{\pi}{\sigma^3}
    \int_{\partial^*(A_k\times\mathbb R)} e^{c_0|X|^2}|X|\,d\nu_3(X).
 \end{aligned}
\]
Then
\[
 \mathbb E[|Z|e^{c_0 Z^2}]
 \int_{\Sigma_{ij}} e^{c_0|x|^2}|N_{ij}\cdot e|\,d\nu_2(x)
             \ \ge\ \frac{2r I_{k,e}}{C_{k,r}}>0,            \tag{TCP4}
\]
where \(Z\) is a standard scalar Gaussian.
The pairing is between actual labelled fibres. No assumption on
their connectedness or on a score equality line is required.

## The lifted reflection and its exact pairing

The cylinder \(\widehat A_\ell=A_\ell\times\mathbb R\) is maximizing
in three dimensions by dimension reduction. In coordinates
\((u,v,z)\), reflect it across the centered plane with normal
\(n_\alpha=(\alpha e,\sqrt{1-\alpha^2})\) for \(0<\alpha\le1\).
If \(\alpha=\sin\theta\) and \(\theta\in(0,\pi/2]\), the reflected
base point has the same \(u\) and the scalar coordinate
\[
                v'= \cos(2\theta)v-\sin(2\theta)z .
\]
Under \(\gamma_3\), \(v,v'\) are jointly standard Gaussians of
correlation \(q=1-2\alpha^2\). Take \(H_\alpha\) to be the
positive half-space of the reflecting plane. The Gaussian mass
\(\delta_\alpha\) of the unordered \(i,j\) mismatch type in
\(H_\alpha\) equals \(B_{ij,e}(q)\). Indeed reflection exchanges
the two half-spaces and the two directed \(i,j\) mismatch events.

The finite-swap comparison (CM2) holds in this dimension with
the same factors. Its proof uses only involution invariance of
the marginal, positivity of the reflected difference
\(W_\alpha(X,Y)=M_r^{[3]}(X,Y)-M_r^{[3]}(X,R_\alpha Y)\), and the
Mehler row integral. Distinguish the \(i,j\) type. The retained
types are those involving \(k\), and the two retained signs
\(D_{\alpha,+},D_{\alpha,-}\) are exactly the signs of the
reflected difference of \(1_{\widehat A_k}\). Consequently
\[
 \begin{aligned}
 J_\alpha
   &=\iint_{D_{\alpha,+}\times D_{\alpha,-}}W_\alpha
                                                \,d\gamma_3d\gamma_3\\
   &\le\min_{\varepsilon\in\{+,-\}}
       \iint_{E_\alpha\times D_{\alpha,\varepsilon}}W_\alpha
                                                \,d\gamma_3d\gamma_3
    \ \le\ \frac{\delta_\alpha}{2}.                          \tag{TCP5}
 \end{aligned}
\]
Here \(E_\alpha\) is the distinguished \(i,j\) type in \(H_\alpha\).
The normal components of the three lifted centroids are
\(0,\alpha(m_i\cdot e),\alpha(m_j\cdot e)\) in the indicated
label order. In particular the two retained signs have equal
normal moment.
[Dimension reduction and existence](GAUSSIAN_NEAR_MAXIMIZER_COMPACTNESS.md)
[Finite-swap comparison (CM2)](THREE_CELL_CENTROID_MIRROR_MISMATCH.md#a-finite-swap-inequality-for-any-mirror)

## Rotational control of the gain and loss

The cylinder ignores \(z\), so its reflected difference
agrees with its difference under a rotation \(O_s\) in the
\((v,z)\) plane with angle \(s=-2\theta\), in the orientation
giving the displayed formula for \(v'\). For a nonnegative
radial weight \(w_0\) and a cylinder indicator \(F=1_{\widehat A_\ell}\),
\[
 \int w_0(X)|F(X)-F(O_sX)|\,d\gamma_3(X)
     \le |s|\int_{\partial^*\widehat A_\ell}
                             w_0(X)|X|\,d\nu_3(X).           \tag{TCP6}
\]
For smooth \(F\), integrate its derivative along the rotation
flow, whose generating vector field \(JX\) satisfies
\(|JX|\le|X|\). The Gaussian density and radial weight are
invariant under the flow. For an indicator the same derivative
is the measure with density \(-JX\cdot N_{\widehat A_\ell}\)
against Gaussian surface measure. One can test the flow
difference against smooth compactly supported functions,
integrate the derivative in the flow parameter, and bound
the total variation of the resulting integral of rotated
surface measures. This argument gives (TCP6) with weight \(w_0\)
and also the version with \(|JX\cdot N_{\widehat A_\ell}|\)
in place of \(|X|\). Nonnegative radial weights follow by
approximation or directly from the measure bound.

By polynomial Euclidean interface length in the base plane
and the independent Gaussian factor in \(z\), the weighted
surface integrals in (TCP6) are finite for polynomial weights
times \(e^{c_0|X|^2}\). Their tails vanish uniformly on compact
positive-correlation bands for balanced maximizers. In particular,
using \(2\theta\le\pi\alpha\), every one of these weighted
differences is \(O(\alpha)\), with \(o_R(\alpha)\) tails beyond
\(B_R(0)\).

Take \(w(X)=e^{c_0|X|^2}\) and write
\(\delta_\alpha^w=\int_{E_\alpha}w\,d\gamma_3\). The upper
bound \(M_r^{[3]}(X,Y)\le \sigma^{-3}w(X)w(Y)\) follows by
bounding the positive cross term in the Mehler exponent by the
arithmetic mean of the squares. Each retained sign is contained
in the mismatch set of label \(k\). Therefore (TCP5) and (TCP6)
give
\[
                    J_\alpha\le C_{k,r}\alpha\,\delta_\alpha^w.
                                                               \tag{TCP7}
\]
To bound \(J_\alpha\) from below when \(\delta_\alpha^w\) is
small, put \(t=|m_i\cdot e|>0\) by full planar centroid rank.
Let \(C_0=\sup_{s\ge0}s e^{-c_0s^2}<\infty\). The identity
expressing the normal moment of label \(i\) as the integral
of its reflected difference against \(X\cdot n_\alpha\)
bounds \(\alpha t\) by the retained normal moment plus
\(C_0\delta_\alpha^w\). Thus if
\(\delta_\alpha^w<\alpha t/(2C_0)\), each of the retained signs
has normal moment at least \(\alpha t/4\), since the centroid
equation of \(k\) makes these moments equal. Apply (TCP6) with
\(w_0(X)=|X|1_{\{|X|>R\}}\) and choose \(R\) with weighted
surface tail at most \(t/(8\pi)\). This leaves at least
\(\alpha t/8\) normal moment of each sign inside \(B_R(0)\).

For \(X,Y\in H_\alpha\cap B_R(0)\) the same estimate as in
(CM3) gives
\[
 W_\alpha(X,Y)\ge c_{r,R}^{[3]}
                      (X\cdot n_\alpha)(Y\cdot n_\alpha),
 \qquad
 c_{r,R}^{[3]}=\frac{2a}{\sigma^3}e^{-(a+b)R^2},
\]
where \(a=r/\sigma^2\), \(b=r^2/\sigma^2\). This follows by
factoring into the normal and orthogonal coordinates and
using \(\sinh(s)\ge s\) for \(s\ge0\). Hence
\(J_\alpha\ge c_{r,R}^{[3]}\alpha^2t^2/64\) in the case
\(\delta_\alpha^w<\alpha t/(2C_0)\). Equation (TCP7) gives
\[
 \delta_\alpha^w\ge\alpha\min\left\{\frac{t}{2C_0},
                    \frac{c_{r,R}^{[3]}t^2}{64C_{k,r}}\right\}.
                                                               \tag{TCP8}
\]
The other case satisfies the same bound by its defining
inequality. As \(E_\alpha\) is contained in the mismatch set
of label \(i\), (TCP6) with \(w_0=w1_{\{|X|>L\}}\) bounds its
weighted tail by \(\alpha\) times a quantity tending to zero
as \(L\to\infty\). Choose \(L\) so that at least half the
right side of (TCP8) is inside \(B_L(0)\), where \(w\le
e^{c_0L^2}\). This gives \(\delta_\alpha\ge c'\alpha\).
Since \(\sqrt{1-q}=\sqrt2\alpha\), this proves (TCP2).
The case \(q=1\) is immediate. Uniformity follows from uniform
weighted surface tails and uniform centroid rank.
[Polynomial interface length](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#polynomial-growth-of-the-network)
[Uniform full moment rank](GAUSSIAN_NEAR_MAXIMIZER_COMPACTNESS.md#uniform-full-moment-rank-for-three-cells)

## The small-tilt surface coefficient

Fix compact regular arcs of \(\partial^*A_k\) on which
\(N_k\cdot e\) has fixed nonzero sign, and keep the auxiliary
coordinates \(z,w\) in compact subintervals of \((0,\infty)\).
There is a positive-radius regular tube around each such arc
after shrinking it away from its endpoints and junctions.
On the tube the change of base point under reflection is
\(-2\alpha ze+O(\alpha^2)\) uniformly on the chosen compact
sets. In signed normal coordinates at \(p\) on the arc,
this crosses the interface on a strip of width
\(2\alpha z|N_k(p)\cdot e|+O(\alpha^2)\). The strip is on
the exterior side when \(N_k\cdot e>0\), and on the interior
side when \(N_k\cdot e<0\). It lies in \(H_\alpha\) for small
\(\alpha\). The two choices give opposite retained signs.

Dividing the Gaussian measures of the strips by \(\alpha\)
and using the tubular coordinates gives the limiting measures
\(2z|N_k(p)\cdot e|\,d\nu_2(p)d\gamma_1(z)\). This convergence
holds against every continuous kernel on the fixed compact
sets, by the uniform width expansion and the normal-coordinate
Jacobian. The kernels \(W_\alpha\) converge there to
\[
       M_r^{[2]}(x,y)\,[M_r^{[1]}(z,w)-M_r^{[1]}(z,-w)] .
\]
Restrict \(J_\alpha\) to these strips, whose omitted interaction
terms are nonnegative, and take the limit inferior after
division by \(\alpha^2\). Exhaust the regular interface portions
of each nonzero normal sign and the positive auxiliary axes.
The regular arcs cover the reduced boundary up to surface-null
sets, and the limiting integrands are nonnegative. The auxiliary
factor is
\[
 4\iint_{z,w>0} zw[M_r^{[1]}(z,w)-M_r^{[1]}(z,-w)]
                           \,d\gamma_1(z)d\gamma_1(w)=2r,
\]
because the full scalar pairing \(\langle z,T_r^{[1]}z\rangle\)
equals \(r\) and folds to twice the integral displayed without
its factor four. We obtain
\(\liminf_{\alpha\downarrow0}J_\alpha/\alpha^2\ge2r I_{k,e}\).
Equation (TCP7) consequently gives
\[
       \liminf_{\alpha\downarrow0}\frac{\delta_\alpha^w}{\alpha}
                                  \ \ge\ \frac{2r I_{k,e}}{C_{k,r}}.
                                                               \tag{TCP9}
\]

The signed normal integral \(\int_{\partial^*A_k}N_k\cdot
e\,d\nu_2=-m_k\cdot e=0\) follows by Gaussian integration by
parts. The absolute normal integral is nonzero because every
maximizing cell uses both active directions. Otherwise its
distributional derivative in direction \(e\) would vanish.
Both normal signs therefore occur on positive surface measure,
and the strictly positive Mehler kernel makes \(I_{k,e}>0\).
The integral is finite by the interface-length bound and
\[
 M_r^{[2]}(x,y)\phi_2(x)\phi_2(y)
       \le C_r e^{-(|x|^2+|y|^2)/(2(1+r))}.
\]
[Every maximizing cell uses both active directions](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#each-cell-uses-both-active-directions)
[Regular interface arcs](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

## Exact directional limit of the distinguished pairing

For a cylinder indicator \(F\), the rotation estimate in (TCP6)
with \(|JX\cdot N|\) also gives the exact first-order limit
\[
  \lim_{s\to0}\frac{1}{|s|}\int w_0 |F-F\circ O_s|\,d\gamma_3
       =\int_{\partial^*\widehat A}w_0|JX\cdot N|\,d\nu_3
                                                               \tag{TCP10}
\]
for \(w_0=1\) or \(w_0=w\). The upper bound is the flow estimate
and the lower bound is lower semicontinuity of total variation
under distributional convergence of the difference quotients
to the generator derivative. For the weighted version use
compactly supported test functions for the lower bound, then
exhaust with the nonnegative weight. The upper bound is finite
by the weighted surface integrability already used.

On the full space, the indicator of an unordered \(i,j\)
mismatch equals one half the sum of the absolute increments
of \(F_i,F_j\) minus the absolute increment of \(F_i+F_j\),
where \(F_\ell=1_{\widehat A_\ell}\). Its integral over
\(H_\alpha\) with either radial weight equals half its full
integral by reflection. Taking (TCP10) for these three sets,
the \(i,k\) and \(j,k\) surface contributions cancel. On the
lifted \(i,j\) surface, \(|JX\cdot N|=|z|\,|N_{ij}\cdot e|\).
Using \(2\theta/\alpha\to2\) yields
\[
 \lim_{\alpha\downarrow0}\frac{\delta_\alpha^w}{\alpha}
       =\mathbb E[|Z|e^{c_0 Z^2}]
         \int_{\Sigma_{ij}}e^{c_0|x|^2}|N_{ij}\cdot e|\,d\nu_2(x).
\]
This and (TCP9) prove (TCP4). With \(w_0=1\) the coefficient is
\(\mathbb E|Z|=\sqrt{2/\pi}\); dividing by
\(\sqrt{1-q}/\alpha=\sqrt2\) proves (TCP3).

If the two labels have a uniform positive fibre gap \(d\),
then \(B_{ij,e}(q)\le\Pr(|V-V'|\ge d)\), with
\(V-V'\sim N(0,2(1-q))\). This is exponentially small in
\((1-q)^{-1}\) as \(q\uparrow1\), contradicting (TCP2).
More generally any directional fibre pairing that is
\(o(\sqrt{1-q})\) is excluded. The bound concerns actual
maximizers, including right-contact competitors.
