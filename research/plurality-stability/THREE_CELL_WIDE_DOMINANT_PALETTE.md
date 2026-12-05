# A width chord for one-dominant circular palettes

Fix \(m\in[9/50,11/50]\). Let the circular widths of a
balanced planar Gaussian partition be either equal thirds or
a permutation of \((1-2m,m,m)\) at each radius. The set \(B\)
of radii using the latter option, the identity of the large label,
and the actual angular geometry are arbitrary.
Throughout \(r\in[22/25,9/10]\) the simplex gains at least
\[
             \frac2{375}\int_B D_{\min}\,d\nu,                \tag{WDPA1}
\]
where \(D_{\min}\) is the minimum of the two explicit radial
rows for \(m=9/50,11/50\) below.
The Gaussian radial probability measure is
\(d\nu(R)=R e^{-R^2/2}\,dR\). In particular the comparison is
strict when \(\nu(B)>0\). Otherwise the equal-width uniqueness
argument applies.
This extends the fixed width range of the
[dominant-width palette](THREE_CELL_DOMINANT_WIDTH_PALETTE.md)
with two width endpoints and one rate slab.

## The scalar profile parameter

Fix \(B\) and its ordinary large-label assignments \(J\).
Write
\[
 p=1-2m,\qquad
 h_i(R)=1_B(R)(1_{\{J(R)=i\}}-1/3).
\]
Since \(m\) is fixed across radii and \(1-3m>0\), balance means
\(\int h_i\,d\nu=0\) for each label.
That constraint remains exact throughout the \(m\)-chord.
Also \(\sum_i h_i^2=(2/3)1_B\).

Use \(\Phi_a(p,q)\) for the normalized pairing of aligned
arcs with angular kernel \(e^{a\cos\theta}/I_0(a)\).
Put \(C_T=3\Phi_a(1/3,1/3)\) and define
\[
 \begin{split}
 K_m(a)&=\Phi_a(p,p)+\Phi_a(m,m)-2\Phi_a(p,m),\\
 D_m(a)&= C_T-\tfrac13[\Phi_a(p,p)+4\Phi_a(p,m)+4\Phi_a(m,m)].
 \end{split}
\]
For \(a=rRS/(1-r^2)\), let \(W_r\) be the joint radial density,
\(K_{r,m}=W_r K_m(a)\), and let
\(D_{r,m}(R)=\int W_r(R,S)D_m(a)\,d\nu(S)\).
The proof of (DP3) gives for the independent aligned envelope
\[
 I_{r,m}(h)-S_r(T)
 \le X_r(m):=\sum_i\langle h_i,K_{r,m} h_i\rangle_\nu
                  -\tfrac32\int D_{r,m}\sum_i h_i^2\,d\nu .
                                                               \tag{WDPA2}
\]
The cross term with the equal-width radii is paid in the same
way at every \(m\), by the angular Cauchy--Schwarz inequality
between the one-third arc and the mean of the three other arcs.
It suffices to bound the upper functional \(X_r\) on the chord.

## The two endpoint comparisons

The proof of monotonicity in the correlation from (DP3) applies
at both endpoints. For clarity, write \(j_m(x)\) for the
unnormalized overlap density of \(D_m\) on \(0\le x\le1\),
and use the overlap formula in the dominant-width proof.
On \(x\le\min(2m,1-3m)\), we have
\(j_m(x)=(2/3)(1-3m-x)\). On \(x\le2/3\), \(j_m\) is
nonincreasing: the overlap-sum downward slope has magnitude
at most \(9/2\), while the simplex derivative is \(-3/2\).
On \(x\ge2/3\), \(j_m\le0\) and it is nondecreasing.

The odd fold \(j_m(x)-j_m(1-x)\) is nonnegative.
For \(x\le1/3\), the first term is positive and the
second is negative or zero. For \(1/3\le x\le1/2\), both
arguments lie in the nonincreasing part.
The even fold is decreasing on \([0,1/3]\), starts positive,
and has mean zero on \([0,1/2]\).
It is nonpositive on \([1/3,1/2]\). For \(m\le1/5\)
the whole part up to \(2/3\) lies below the first affine
line, so this is immediate from summing that line.
For \(m\ge1/5\), the density is zero on \([1-3m,2m]\)
and equals \(-(2/3)(x-2m)\) on \([2m,2/3]\).
If \(1/3\le x<1-3m\), the fold therefore equals \(-2m/3\);
otherwise both terms are nonpositive.
Thus all cosine-power moments of \(j_m\) are nonnegative.
The positive part of \(j_m\) is decreasing, so the normalized
angular row is increasing in \(a\), again by likelihood-ratio
ordering as in the dominant-width proof.
The noncentral Gaussian radial argument then freezes the
physical diagonal row at \(r=22/25\). The Loewner ordering of
\(K_{r,m}\), a positive mixture of angular OU blocks with
fixed weights, freezes the kernel at \(r=9/10\).

For each endpoint the checker forms \(D_{*,m}\) by keeping
130 positive cosine-power row coefficients, using panels of
length \(1/200\) in \(R\le4\) and one tail constant.
The tail uses the axial projection comparison and
\(j_m(x)\ge(2/3)(1-3m)-(4/3)x\).
That affine lower bound follows from the minimum slope
\(-4/3\) on the decreasing portion.
The changing sign of the kernel's odd angular fold is handled
by splitting at its zeros. Secants for positive fold densities
and Jensen for negative ones majorize every radial power,
as in (DP4). This permits a signed exponential mixture.
The replay bounds its total variation by \(2(1-3m)^2+1/1000\)
and uses that bound in Hilbert--Schmidt interpolation and
tail estimates.

The rank subtractor is \(\psi(R)=e^{-R^2/2}\) in both cases.
The directed weighted operator, with the factor \(2/3\) and
after removing its rank-one term, has bound \(4/5\) at both
endpoints. The rank coefficients are \(3/5\) and \(7/20\)
at the left and right width endpoints, respectively.
The scalar modal constraints are \(41/200\) and \(29/100\),
with the same factor \(4/3\) on passing to the label plane
as in (DP5). Both operator and modal tests use the same
lower row at their endpoint. These give
\[
 X_r(9/50)\le-\tfrac32\frac9{250}\int D_{*,9/50}\sum_i h_i^2\,d\nu,
 \qquad
 X_r(11/50)\le-\tfrac32\frac{97}{1500}
                       \int D_{*,11/50}\sum_i h_i^2\,d\nu.
                                                               \tag{WDPA3}
\]
Define \(D_{\min}=\min(D_{*,9/50},D_{*,11/50})\), which is
positive away from the origin.

## Joint interpolation in the width parameter

Let \(c_y=\cos(\pi y)\). If \(F_a''(y)=e^{a c_y}\) and
\(F_a(0)=F_a'(0)=0\), the unnormalized arc pairing is
\([F_a(s+t)-F_a(s-t)]/2\).
Differentiating in \(m\), with \(p=1-2m\), gives the identities
\[
 \begin{split}
  I_0(a)\,\partial_m^2 K_m(a)
    &=8e^{c_{2p}a}+2e^{c_{2m}a}-e^{c_{1-m}a}
                                      +9e^{c_{1-3m}a},\\
  I_0(a)\,\partial_m^2 D_m(a)
    &=6e^{c_{1-3m}a}-\tfrac83e^{c_{2p}a}
                        -\tfrac83e^{c_{2m}a}
                        -\tfrac23e^{c_{1-m}a}.
 \end{split}
\]
These derivatives can be integrated. The displayed finite kernels
and their absolute values are bounded by a fixed multiple of the
undifferentiated Gaussian density after division by \(I_0(a)\)
and multiplication by \(W_r\), uniformly on the compact rate band.

Put \(c=934/1000\), \(j=849/1000\),
\(k=489/1000\) and \(b=185/1000\).
The directed scalar calculation over \(m\in[9/50,11/50]\)
verifies
\[
 -c<c_{2p}<0,\quad b<c_{2m},\quad
 -j<c_{1-m}<0,\quad 0<c_{1-3m}<k.
\]
It also verifies that the degree-one coefficient of
\(I_0(a)\partial_m^2 K_m(a)\) is greater than \(-3\).
For its odd terms of degree at least three, the only adverse
term is at \(c_{2p}\), bounded below by the corresponding
coefficient of \(-8\sinh(ca)\). For positive even degrees
the only adverse term is at \(c_{1-m}\), bounded below by
the coefficient of \(-\cosh(ja)\).
The constant coefficient is positive.
Thus a Loewner lower bound on \(\partial_m^2 K_{r,m}\) is
minus the radial kernel obtained from
\[
         U(a)=3a+8[\sinh(ca)-ca]+\cosh(ja)-1
\]
using the same radial factor \(W_r/I_0(a)\).
This is an operator assertion from nonnegative power
coefficients against radial rank-one terms.
For the diagonal derivative use the pointwise upper bound
\(I_0(a)\partial_m^2D_m(a)\le V(a)\), where
\[
 V(a)=6(e^{ka}-1)+\tfrac{10}{3}(1-e^{-ca})
                                      -\tfrac83(e^{ba}-1).
\]
It follows from the displayed identity after canceling the
constant terms.

Write \(A(\eta)\) and \(B(\eta)\) for the two radial rows of
\(U,V\), with \(\eta=rR/\sqrt{1-r^2}\).
The kernel for \(U\) is nonnegative, so
\(|\langle h,K_U h\rangle|\le\int A(\eta)h^2\,d\nu\).
The row of \(e^{za}\) with factor \(W_r/I_0(a)\) is exactly
\[
  e^{-\eta^2/2}
 \left[1+z\eta\sqrt{\pi/2}\,e^{z^2\eta^2/2}
                                \operatorname{erfc}(-z\eta/\sqrt2)\right].
\]
This follows by completing the square in the other radial
variable. It gives the rows of \(\sinh(za)\), \(\cosh(za)-1\)
and \(e^{za}-1\) by addition and subtraction.
The derivative at \(z=0\) gives the row of \(a\).
Using these exact row formulas, the checker proves
\[
       A(\eta)+\tfrac32 B(\eta)<230 D_{\min}(R)
                       \qquad(22/25\le r\le9/10,\ R>0).
\]
On each core panel it divides by \(R\) and encloses the
\(\eta\)-dependent exponential and error-function factors
using the endpoints of its allowed \(\eta\) range.
Outside \(R=4\), the positive exponential products decrease:
each \(\eta e^{-(1-z^2)\eta^2/2}\) is decreasing there,
and the positive error functions are bounded by their full
ranges. The checked core ratio is below \(226.358\), and the
tail ratio below \(18.931\).

Consequently \(X_r''(m)\ge-230\int D_{\min}\sum_i h_i^2\,d\nu\).
The width chord charges at most
\(230(11/50-9/50)^2/8=23/500\) times this common row.
Combining with the smaller endpoint reserve from (WDPA3)
leaves \( (3/2)(9/250)-23/500=1/125\) times
\(\int D_{\min}\sum_i h_i^2\,d\nu\).
Since \(\sum_i h_i^2=(2/3)1_B\), this proves (WDPA1).

The interpolation concerns one fixed \(m\) for each partition.
Its two endpoints are not assigned independently to different
radii. The method retains joint variation in the angular kernel
and in its diagonal row.

## Replay

From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_wide_dominant_palette.py
```

The left and right weighted operator upper bounds are below
`0.799506`. The two directed modal tests give the endpoint
reserves in (WDPA3), and the row curvature test gives the
common reserve in (WDPA1).
