# Interface tilt controls reversed label pairs and local tripod fit

Let \(c_1,c_2,c_3\) be centered vertices of an equilateral triangle
of side one. For a finite-perimeter partition \(A\), put
\(F=\sum_i c_i1_{A_i}\), \(d_{ij}=c_i-c_j\), and orient the
interface normal \(n_{ij}\) into \(A_i\). Count each interface
\(\Sigma_{ij}\) once. Write \(P(D)\) for ordinary perimeter in
\(D\), \(\phi_2\) for the planar Gaussian density, and
\[
  \mathcal T(D)=\sum_{i<j}\int_{\Sigma_{ij}\cap D}
                           (1-d_{ij}\cdot n_{ij})\,d\mathcal H^1,\qquad
  \mathcal T_\gamma=\sum_{i<j}\int_{\Sigma_{ij}}
                         (1-d_{ij}\cdot n_{ij})\phi_2\,d\mathcal H^1 .
\]
Thus \(\mathcal T\) is half the integrated squared normal error in
the prescribed orientation.

Call a pair \((x,y)\) reversed if
\((F(x)-F(y))\cdot(x-y)<0\). For any disk \(B_R\), its reversed
pairs have Lebesgue product measure at most \(2R^3\mathcal T(B_R)\).
On the whole plane their Gaussian product probability is at most
\(\sqrt{2/\pi}\mathcal T_\gamma\). These estimates give a translated
tripod fit of the prescribed orientation on \(B_R\):
\[
 \frac{|\{A\ne Y_p\}\cap B_R|}{R^2}
 \le\left(54+2\sqrt{2P(B_{3R})/R}\right)
               \sqrt{\mathcal T(B_{3R})/R}.
 \tag{TI1}
\]
The three cells of \(Y_p\) are the winners of \(c_i\cdot(x-p)\).
The fit also applies in a disk where a label is absent.

## Counting reversed pairs along lines

Use oriented coordinates \(y=a+s v,\ x=a+t v\), with \(t>s\),
unit \(v\), and \(a\in v^\perp\). In the plane the product
Jacobian is \(t-s\), since the displacement \((t-s)v\) is in
polar coordinates. For almost every such line, slice the
indicator vector of \(A\) along the line. The one-dimensional
functions are locally of bounded variation. Inside a bounded
chord they are piecewise constant with finitely many jumps.
Slicing and the area formula count jumps of a given interface
with weight \(|n_{ij}\cdot v|\) on that interface.
[Ambrosio, Fusco and Pallara, Theorems 3.107–3.108](https://djvu.online/file/YKj4359XUuIAE)

A reversed pair on a line contains at least one decreasing jump
of \(F\cdot v\). The jump across \(\Sigma_{ij}\) is decreasing
exactly when \((d_{ij}\cdot v)(n_{ij}\cdot v)<0\), since \(n_{ij}\)
points into label \(i\). For a jump at coordinate \(u\) in a
chord \([u-A,u+B]\), the weight of all pairs it can account for is
\[
       \int_{u-A}^{u}\int_{u}^{u+B}(t-s)\,dt\,ds
                 =\frac{AB(A+B)}2\le R^3 .
\]
Integrate over the direction of the chord. For two unit vectors
\(d,n\), the sign-disagreement angular intervals have length
\(\arccos(d\cdot n)\) and start at a zero of \(n\cdot v\) in each
of its two sign semicircles. Thus
\[
 \int_0^{2\pi}|n\cdot v|\,
       1_{\{(d\cdot v)(n\cdot v)<0\}}\,d\theta=2(1-d\cdot n).
\]
The union bound over decreasing jumps proves the disk estimate.

For Gaussian product measure the weight on the line is
\((2\pi)^{-2}e^{-|a|^2}e^{-(s^2+t^2)/2}(t-s)\). The full-line
endpoint integral at one jump is
\[
 \int_{s<u<t}e^{-(s^2+t^2)/2}(t-s)\,ds\,dt
       =\sqrt{2\pi}\,e^{-u^2/2}.
\]
It follows from \(\int_u^\infty t e^{-t^2/2}\,dt=e^{-u^2/2}\)
and the analogous integral of \(-s\) below \(u\).
The resulting interface weight at \(a+uv\) is at most
\(\phi_2(a+uv)/\sqrt{2\pi}\). The same angular integration gives
\[
        (\gamma_2\otimes\gamma_2)(\text{reversed pairs})
                        \le \sqrt{2/\pi}\,\mathcal T_\gamma .
 \tag{TI2}
\]
Nonnegativity allows integration over the whole line by
monotone convergence even when only Gaussian perimeter is finite.

## Local fitting and the sum of the three offsets

Scale and translate so the target disk is \(B_1\). On \(B_3\)
choose a pair threshold \(s_{ij}\) for the projection \(d_{ij}\cdot x\)
that equates the two wrongly ordered masses,
\[
    |A_i\cap B_3\cap\{d_{ij}\cdot x<s_{ij}\}|
       =|A_j\cap B_3\cap\{d_{ij}\cdot x>s_{ij}\}|=m_{ij}.
\]
Projection hyperplanes are null, so continuity gives such a
threshold. Set \(s_{ji}=-s_{ij}\) and \(m_{ji}=m_{ij}\).
The two mass sets give \(2m_{ij}^2\) reversed ordered pairs.
The pairs for distinct label pairs are disjoint. The disk estimate
therefore gives
\[
                  \sum_{i<j}m_{ij}^2\le 27\,\mathcal T(B_3).
 \tag{TI3}
\]
The same argument on a disk \(B_L\) and for just one pair gives
\(m_{ij}\le\sqrt{L^3\mathcal T(B_L)}\).

Put \(P_i=\bigcap_{j\ne i}\{d_{ij}\cdot x\ge s_{ij}\}\).
Except on the three lines these regions do not overlap.
The measure \(\delta\) of points in \(B_3\) whose actual label
fails its pair thresholds is at most \(2\sum_{i<j}m_{ij}\).

If some label \(i\) has no positive-measure good part in \(B_1\),
its mass in \(B_1\) is at most \(m_{ij}+m_{ik}\).
Use the separating line for the remaining labels \(j,k\).
The resulting mismatch in \(B_1\) is at most
\(m_{ij}+m_{ik}+2m_{jk}\le2\sum_{i<j}m_{ij}\).
This binary layout is the restriction of a translated tripod.
Choose its vertex on the prescribed pair line and move it far
enough along \(c_i\), which is perpendicular to \(d_{jk}\), to
place the third score below both competing scores on \(B_1\).

Otherwise there is a good point of each label in \(B_1\). Each
threshold has absolute value at most one by testing the two
points of its pair. The pairwise intersections of the three
lines lie in \(B_2\), from the inverse of the two-normal Gram
matrix with entries \(1\) on the diagonal and \(-1/2\) off the
diagonal for cyclically oriented normals. To see the remaining
geometry, set \(f_1=d_{12}\cdot x-s_{12}\),
\(f_2=d_{23}\cdot x-s_{23}\), \(f_3=d_{31}\cdot x-s_{31}\), and
\(S=s_{12}+s_{23}+s_{31}\). Then \(f_1+f_2+f_3=-S\).
Unassigned points require all three signs to agree, so they lie
in the triangle between the three lines. On line \(f_1=0\) the
active separating ray is \(f_2\ge\max(0,-S)\), since the two
adjacent labels require \(f_2\ge0\), \(f_3\le0\). The other two
rays satisfy the cyclic versions of this condition. Each ray
starts in \(B_2\) and crosses every circle of radius \(t>2\)
exactly once. On that circle \(F_P=\sum_i c_i1_{P_i}\) visits the
three labels in cyclic order. Integration by parts around the
circle then gives \(\left|\oint F_P\cdot dx\right|=|S|\),
since each jump contributes its signed pair normal dotted with
the crossing point.

The distributional curl of \(F\) on \(B_3\) has total variation
at most
\[
 \epsilon=\sum_{i<j}\int_{\Sigma_{ij}\cap B_3}|n_{ij}-d_{ij}|\,d\mathcal H^1
             \le\sqrt{2P(B_3)\mathcal T(B_3)} .
\]
Indeed \(DF=(d_{ij}\otimes n_{ij})\,d\mathcal H^1\) on the pair
interface, and its antisymmetric part vanishes when \(n_{ij}=d_{ij}\).
Stokes' identity \(\oint_{\partial B_t} F\cdot dx=\operatorname{curl}F(B_t)\)
holds for almost every \(t\). This follows by smoothing \(F\),
passing to the boundary integral by Fubini, and taking radii
whose boundary carries zero curl measure. Choose \(t\in(2,3)\)
where the length mismatch on the circle is at most \(\delta\),
again by Fubini. The label vectors differ by at most one, so
\(|S|\le\epsilon+\delta\). Replace each cyclic threshold \(s_{ij}\)
by \(s_{ij}-S/3\), making their sum zero. They are then the three
pair differences of one vertex \(p\). The three changed strips
in \(B_1\) have combined area at most \(2|S|\).
The mismatch is at most \(\delta+2|S|\le3\delta+2\epsilon\).
Applying (TI3) and rescaling proves (TI1).

The curl step uses the core of the disk. If only annular tilt is
available, three straight rays with their prescribed normals
can have independent offsets summing to a nonzero number. Place
the triangle between their lines entirely inside the annulus's
inner disk and keep only the three active separating rays in the
annulus. This partition has zero tilt there. Its circulation on
every centered circle in the annulus has magnitude \(|S|\);
every translated tripod has zero circulation since its label
vector is the gradient of \(\max_i c_i\cdot(x-p)\). Integrating
the mismatch bound from circulation over the annulus gives
an area lower bound equal to its radial thickness times \(|S|\).

## Calibrating the Gaussian tilt by perimeter

For an ordinary balanced planar partition \(B\) of finite
Gaussian perimeter, let \(b_i=\int_{B_i}x\,d\gamma_2(x)\),
\(c=3/(2\sqrt{2\pi})=P_\gamma(T)\),
\(\beta=(\sum_i|b_i|^2)^{1/2}\), and \(G=c^2-\beta^2\).
Orient the centroids \(c_i\) by the isometric polar factor of the
matrix with columns \(b_i\) on the centered label plane. Extension
of that factor suffices at rank deficiency. This is the same
orientation used for the \(100\sqrt G\) label-distance estimate
in [(PSR3)](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md#quadratic-gaussian-three-bubble-stability).
Gaussian integration by parts gives
\[
           \mathcal T_\gamma(B)=P_\gamma(B)-\sum_i c_i\cdot b_i.
\]
To bound the tilt, assume \(\beta>0\). The normalized centroid
columns \(b_i/\beta\) have squared norm sum one, and their
Gram matrix on the centered plane has eigenvalues
\((1+t)/2,(1-t)/2\) with \(0\le t\le1\).
Write \(\ell_{ij}\) for their pair distances and \(L=\sum_{i<j}\ell_{ij}/3\).
The score support function bound in (PSR3) gives
\(\beta\le c L\) and \(\sum\ell_{ij}^2=3\). Testing the three
directions in the centered label plane, separated by \(120^\circ\),
gives \(\sum(\ell_{ij}^2-1)^2=3t^2/2\).
Also \(\ell_{ij}\le\sqrt2\), since each difference has coefficient
norm \(\sqrt2\) in a column matrix of Frobenius norm one.
Therefore
\[
 1-L=\frac16\sum(\ell_{ij}-1)^2
                  \ge\frac{t^2}{4(1+\sqrt2)^2}.
\]
The polar alignment gives
\(\sum_i c_i\cdot b_i=\beta(\sqrt{1+t}+\sqrt{1-t})/2\).
As a function of \(t^2\) the factor in parentheses divided by two
is \(\sqrt{(1+\sqrt{1-t^2})/2}\), which is concave. Its chord
implies a loss at most \((1-1/\sqrt2)t^2\le7(1-L)\).
Consequently \(c-\sum_i c_i\cdot b_i\le 8(c-\beta)\le14G\),
including \(\beta=0\). The balanced three-bubble centroid
deficit bound \(G\le600(P_\gamma(B)-P_\gamma(T))\) then gives
\[
      \mathcal T_\gamma(B)\le8401\,[P_\gamma(B)-P_\gamma(T)] .
 \tag{TI4}
\]
[Heilman, Theorem 1.6](https://link.springer.com/article/10.1007/s00526-026-03408-z)
· [Normalization and centroid alignment](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md#quadratic-gaussian-three-bubble-stability)
