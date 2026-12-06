# An angular-frequency budget obstruction at .920

There is an exact balanced planar three-partition with physical D900
head pairs near \((.22199776,.11099888)\) and
\((.11399984,.06299990)\), in the low positive ray, and Gaussian
perimeter below \(.964\). The partition supplies its full radial
field, angular Hermite blocks through degree two, and the entire
matrix of labelled angular Parseval masses at every frequency.

There is a formal Hermite completion preserving all those data
with simplex stability at \(r=.920\), with
\(r(S'_r(T)-S'_r(f))>.035186\), and with strict simplex deficit
throughout \((0,.892]\) and \((.920,1)\). It preserves the
angular mass of every cyclic average, including the antipodal
average. The formal disagreement obeys the finite-rate upper
bound from the reference perimeter and has the exact endpoint
perimeter limit. A necessary weighted covariance inequality for
an actual angular assignment with the same widths and first
Hermite block excludes this completion.

## An ordinary partition with the prescribed data

Use \(y=e^{-|x|^2/2}\). The [exact knot packet](three_cell_d900_cyclic_frequency_obstruction_0920.json)
gives the widths \(p_i(y)\) by linear interpolation at the 13
knots \(j/12\). Every width is positive, their pointwise sum is
one, and each has exactly \(dy\)-integral \(1/3\).
Take consecutive arcs with lifted boundaries starting at
\(-2\pi(p_1-p_3)/3\) and adding \(2\pi p_i\) in label order.
The three boundary lifts have constant sum. Their speeds
\(v_i=R\theta_i'(R)\) obey the cyclic difference equations
\(v_{i+1}-v_i=2\pi R p_i'(R)\). Hence
\(\sum_i v_i^2=(4\pi^2R^2/3)\sum_i(p_i'(R))^2\). The perimeter upper follows from
the polar length formula and Jensen applied to the three
squared speeds. The directed upper is \(.96316742\), below
both \(.964\) and the right-contact ceiling
\(\sqrt{S'_{.920}(T)}\). For the exact ordinary graph perimeter
\(P\), integrate the separate edge lengths by rationalizing
each excess above a straight ray. This gives
\[
 P=\frac3{2\sqrt{2\pi}}+
 \sum_e\int_0^1
 \frac{R(y)^3 y^2 |\theta'_e(y)|^2}
      {2\pi[1+\sqrt{1+R(y)^4 y^2|\theta'_e(y)|^2}]}\,dy ,
 \qquad R(y)=\sqrt{-2\log y}.
\]
The derivatives in this formula are with respect to \(y\).
Directed integration gives
\(.92756<P<.92802\).
[Perimeter and head normalization](THREE_CELL_D900_CENTRAL_PERIMETER_COMPATIBILITY_0920.md).

At each frequency \(\ell\ge1\), let \(U_\ell\) be the total
squared norm of the angular component and \(K_\ell\) its
matrix of pairwise label inner products. Let \(W_1\) and
\(W_2^{\rm ang}\) be the squared norms in the degree-one and
nonradial degree-two Hermite blocks. Retain the actual matrices
of coefficients in those two blocks. Their traces are
\(W_1>.26399\) and \(W_2^{\rm ang}>.00742\). The omitted
Gram at frequency one has trace
\(U_1-W_1>.09382311\). The omitted Gram at frequency two has
trace \(U_2-W_2^{\rm ang}>.05118\).

## A formal completion preserving every cyclic mass

Every omitted per-frequency Gram is positive semidefinite on
the centered two-dimensional label plane. A planar Hermite
block of specified nonzero angular frequency \(\ell\) and total
degree \(\ell+2j\) has real dimension two. Thus any one omitted
Gram can be assigned entirely to such a block, or split between
several blocks. Choose the following allocation.

| Data | Allocated total degree |
| --- | ---: |
| Radial field and the fixed two angular blocks | Original degrees |
| Omitted frequency one and full frequency three | 3 |
| Full frequency four | 4 |
| Proportion \(\theta\) of omitted frequency two | 4 |
| Proportion \(1-\theta\) of omitted frequency two | 64 |
| Full frequency \(\ell\ge5\) | \(m_\ell=\ell+2\lfloor(c\ell^2-\ell)/2\rfloor\) |

Set \(c=(2\pi P/3)^2\); the replay gives \(15/4<c<4\).
The downward parity rounding obeys \(c\ell^2-2<m_\ell\le c\ell^2\)
and \(m_\ell\ge \ell\) for \(\ell\ge5\).
All allocations use allowable angular degrees. Use a real
Gram factor separately in each block. This preserves the
full labelled Parseval matrix as well as each frequency's
matrix \(K_\ell\). Parity and every cyclic projection retain
their exact original Gram matrices, since these projections
only select sets of angular frequencies. In particular every
charge in [the cyclic width comparison](THREE_CELL_D900_CYCLIC_WIDTH_BAND.md)
survives. [Polar Hermite decomposition](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac6-positive-polar-features-with-an-explicit-compatibility-hierarchy).

Write \(\mathscr S_r(\theta)\) for the corresponding formal
energy. It is affine and strictly increasing in \(\theta\), with
coefficient \((r^4-r^{64})(U_2-W_2^{\rm ang})\).
At \(r=.920\), directed arithmetic verifies
\(\mathscr S_r(0)<S_r(T)<\mathscr S_r(1)\).
The exact parameter attaining equality satisfies
\[
           .482865403385<\theta<.482865409390.
\]
The replay at this parameter gives
\(r(S'_r(T)-\mathscr S'_r(\theta))>.035186\).

## All conditional upper anchors

With that same parameter, the lower anchors \((0,.892]\)
and the upper anchors \((.920,.9996]\) all have
\(\mathscr S_s(\theta)<S_s(T)\). The proof uses the smaller
first weight than the simplex on \((0,.23]\) and directed
closed covers on the rest. On \([.920,.925]\) the directed
comparison is on the derivatives, with equality at the
left endpoint.

For the remaining rates, put \(\delta=1-s\) and
\(\beta=11/3\). All \(\ell\ge5\) have \(m_\ell\ge\beta\ell^2\)
by the lower bound on \(c\) and the rounding error. Set
\(b=\beta\delta\). Then \(1-s^{m_\ell}\ge1-e^{-b\ell^2}\).
Write
\[
 w_\ell(b)=\frac{1-e^{-b\ell^2}}{\ell^2}.
\]
This is decreasing in \(\ell\), as is its continuous extension
to positive real arguments. The integral of that extension on
\([0,\infty)\) is \(\sqrt{\pi b}\), by integration by parts.
Consequently \(\sum_{\ell\ge5}w_\ell(b)\ge\sqrt{\pi b}-5b\).
For \(x\in[\epsilon,1-\epsilon]\), the geometric partial sums
starting at \(\ell=5\) satisfy
\[
  \left|\sum_{\ell=5}^{L} e^{2\pi i\ell x}\right|
      \le\frac{1}{\sin(\pi\epsilon)} .
\]
Summation by parts therefore bounds the absolute oscillatory
sum with weights \(w_\ell(b)\) by \(b/\sin(\pi\epsilon)\), using
\(w_5(b)\le b\). Here \(\epsilon=9/100\). The exact integral
\(B\) of the number of labels with widths in
\([\epsilon,1-\epsilon]\) is greater than \(123/50\). It is
obtained by intersecting the affine width on each panel with
this interval.

Since \(\sin^2(\pi\ell x)=(1-\cos(2\pi\ell x))/2\), these
bounds and the reference angular masses give
\[
\begin{aligned}
 1-\mathscr S_s(\theta)
 &\ge\sum_{\ell\ge5}(1-s^{m_\ell})U_\ell\\
 &\ge\frac{B}{\pi^2}
       \left[\sqrt{\pi b}-b\bigl(5+\csc(\pi\epsilon)\bigr)\right]
 > .689\sqrt{\delta}
\end{aligned}
\]
for \(\delta\le1/2500\). The simplex formula yields
\[
 S'_u(T)=\frac{3}{4\pi^2}
   \left(\frac{2\arccos(-u)}{\sqrt{1-u^2}}
          +\frac{\arccos(u/2)}{\sqrt{1-u^2/4}}\right)
 \le \frac{3}{2\pi\sqrt{1+s}\sqrt{1-u}}+\frac{3}{4\pi\sqrt3}
\]
when \(u\ge s\). Integrating from \(s\) to one bounds the
simplex deficit by \(.679\sqrt{\delta}\) for \(s\ge.9996\).
The checker verifies both coefficient comparisons.

## Perimeter compatibility of the formal spectrum

The limit of the formal disagreement is
\[
 \lim_{s\uparrow1}
 \frac{1-\mathscr S_s(\theta)}{\sqrt{1-s}}
   =\frac{3\sqrt c}{\pi^{3/2}}=\frac{2P}{\sqrt\pi}.
                                                               \tag{CFP}
\]
In fact \(\ell^2 U_\ell=3/\pi^2\) plus an oscillatory term
whose partial sums are uniformly bounded. This follows by
integrating the geometric sum above over all the widths,
which range over a compact subset of \((0,1)\).
Put \(q=-\log s\). Summation by parts with \(w_\ell(cq)\)
shows that the oscillatory contribution to the disagreement
is \(O(q)\). The sum of \(w_\ell(cq)\) differs from its
integral by \(O(q)\), as the weight is decreasing and bounded
by \(cq\). Omitting the first four terms and rounding the
angular degrees also produce \(O(q)\) errors. The radial field
has finite Gaussian Dirichlet integral, so its contribution
to disagreement is \(O(q)\). The remaining finitely many
angular blocks have the same order. This proves (CFP).

The completion also obeys the finite-rate inequality
\[
  1-\mathscr S_s(\theta)
           <\sqrt{2/\pi}\,P\arccos s\qquad (0<s<1).
                                                               \tag{CFL}
\]
For \(s\le .5\), use the formal constant weight \(1/3\).
For \(s\in[.5,.9996]\), the checker compares the two sides
on 20 closed slabs.

For \(s>.9996\), we have \(q=-\log s<1/2000\).
First assign each angular frequency the ideal real degree
\(c\ell^2\). The ideal angular disagreement is at most
\[
 \frac{3\sqrt{cq}}{\pi^{3/2}}+\frac q{10}.
\]
To see this, the Gaussian theta sum
\(\Theta_t(x)=\sum_{n\in\mathbb Z}e^{-tn^2}e^{2\pi i n x}\)
is nonnegative by its periodized Gaussian formula. Thus
\[
 \sum_{\ell\ge1}e^{-t\ell^2}\sin^2(\pi\ell x)
 =\tfrac14(\Theta_t(0)-\Theta_t(x))
 \le\tfrac14\sqrt{\pi/t}\left(1+8t^2/\pi^4\right).
\]
The last estimate follows from the same periodized formula
and \(e^{-u}\le2/u^2\), \(\sum_{n\ge1}n^{-4}<2\).
Integrate from zero to \(cq\), then integrate over the
three label widths with the angular coefficient factor
\(2/\pi^2\). The error is at most
\(24(cq)^{5/2}/(5\pi^{11/2})<q/10\).

For frequencies at least five the downward rounding only
reduces this ideal disagreement. In the first four
frequencies, a low block of degree \(m<c\ell^2\) and mass
\(v\) saves at least
\(q e^{-16c/2000}(c\ell^2-m)v\).
The spill of mass \((1-\theta)(U_2-W_2^{\rm ang})\) to
degree 64 increases the disagreement by at most
\(q(64-4c)\) times that mass. The radial increase is at most
\(q\) times the radial Dirichlet integral
\[
   \int_0^1 2(-\log y)y^2\sum_i |p_i'(y)|^2\,dy .
\]
The directed net saving after both payments exceeds
\(1.10568q\).
Finally, \(\arccos(e^{-q})\ge\sqrt{2q(1-q/2)}\), from
\(1-\cos u\le u^2/2\) and \(1-e^{-q}\ge q-q^2/2\).
The difference between \(\sqrt{2q}\) and this lower bound,
when multiplied by \(\sqrt{2/\pi}P\), is less than \(q/20\).
The calibrated coefficient \(3\sqrt c/\pi^{3/2}=2P/\sqrt\pi\)
and the net saving prove (CFL) on the final interval.

## One missing constraint from the common angular field

At radius \(t=|x|^2/2\), let \(a_i(t)\) be the first complex
Fourier coefficient of label \(i\) of an actual partition
with the same widths. Put \(h_i(t)=\sin(\pi p_i(e^{-t}))/\pi\).
The circle cap gives \(|a_i(t)|\le h_i(t)\). Define
\[
 d\gamma_i(t)=I_i^{-1}\sqrt t\,h_i(t)e^{-t}\,dt,\qquad
 I_i=\int \sqrt t\,h_i(t)e^{-t}\,dt,\qquad
 A_i=\int\sqrt t\,a_i(t)e^{-t}\,dt,
 \qquad
 B_i=\int\sqrt t(2-t)a_i(t)e^{-t}\,dt .
\]
Then \(\gamma_i\) is a probability measure. Write \(\mu_i\)
and \(\sigma_i^2\) for the mean and variance of \(2-t\) under
this measure. Since \(a_i/h_i\) has magnitude at most one
and mean \(A_i/I_i\), centered Cauchy–Schwarz gives
\[
          |B_i-\mu_i A_i|^2
             \le (I_i^2-|A_i|^2)\sigma_i^2.                  \tag{CF1}
\]
The first and third degree blocks therefore consume the same
conditional moment budget, even before coupling the labels.
The weight of angular frequency one in Hermite degree three
is \(\sum_i|B_i|^2\), by the normalized complex Laguerre basis.
The retained vector \(A\) and the ordinary widths give
\[
   \sum_i|B_i|^2\le
   \sum_i\left(|\mu_i A_i|+
              \sqrt{(I_i^2-|A_i|^2)\sigma_i^2}\right)^2
    <.07468701 .
\]
The formal degree-three frequency-one mass is greater than
\(.09382311\), so its excess exceeds \(.01913\).
This identifies a specific missing radial constraint.
Adding this one cap rules out the displayed allocation.
In a separate floating-point spectrum LP, reoptimizing the
allocation subject to the cap still gave a candidate with
slope slack about \(.0284\). Excluding all allocations at this
head requires additional constraints from the same angular
field.

## Directed replay

The checker encloses the radial weights through Hermite
degree 256 with incomplete gamma expressions and bounds the
remaining energy or derivative by the total omitted radial
mass times the corresponding largest weight. It evaluates
the first 64 angular masses by integrating squared sines
of affine widths. For the weighted angular coefficients
with the first two frequencies, it integrates Taylor
polynomials of the complex exponentials of affine boundary
angles against exact incomplete gamma moments. The Taylor
remainder uses the absolute derivative of the exponential
on the real line. Bounds on the exact perimeter enclose each
rounded degree; the remaining angular mass above frequency
64 is charged at the smallest possible remaining degree.

The lower-anchor replay uses 90 closed interval comparisons
on \([.23,.892]\). The upper-anchor replay uses one derivative
comparison and 69 closed interval energy comparisons to
\(.9996\), followed by the analytic comparison through one.
The ordinary reference supplies the specified geometric and
moment data. The formal completion supplies the spectral
contact conditions. Stationarity of the ordinary reference
has not been established.

    .venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_cyclic_frequency_obstruction_0920.py

[Directed replay](check_three_cell_d900_cyclic_frequency_obstruction_0920.py) ·
[Exact knot packet](three_cell_d900_cyclic_frequency_obstruction_0920.json).
