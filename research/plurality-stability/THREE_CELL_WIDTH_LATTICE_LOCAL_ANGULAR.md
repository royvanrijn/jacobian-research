# Local angular kernels for width-lattice rigidity

The ordinary cosine extraction compares the full angular kernel
with a global cosine probe. At large angular parameter this pays
an exponential cost. An angular translation chain permits a
shorter probe whose coefficient has polynomial decay after
normalization. A radial decomposition into adjacent scales then
gives a width-lattice comparison with no radial truncation.

[Width-lattice notation and the scalar arc estimate](THREE_CELL_WIDTH_LATTICE_PARITY.md) ·
[Polar Gaussian pairing and circular rearrangement](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md)

## A translated-chain angular comparison

For measurable circular sets \(A,B\) of normalized masses \(p,q\),
put
\[
 c(h)=\frac12\big\{\sigma(A\triangle(B+h))
                    +\sigma(A\triangle(B-h))\big\}.
\]
For concentric arcs with the same masses the value, on \(0\le h\le\pi\),
is
\[
 c_*(h)=\min\{1-|p+q-1|,\ \max(|p-q|,h/\pi)\}.
\]
Indeed the overlap of two arcs is constant while the narrower arc
is contained in the wider one, decreases linearly when their adjacent
endpoints interleave, and then is constant at the smallest possible
overlap. For \(p+q>1\) the same calculation on the complements
gives the cap \(2-p-q\).

For every odd positive integer \(m\),
\[
 c(h)\le m c(h/m).
\]
To see this, compare the successive sets
\(A,B+h/m,A+2h/m,\ldots,B+h\) by the triangle inequality for
symmetric difference, and do the same for \(-h\).
The resulting \(2m\) terms pair into translates of the two opposite
step mismatches. Writing \(\eta_p=|p-1/2|\) and
\(\eta_q=|q-1/2|\), it follows that
\[
 c(h)-c_*(h)\le m[c(h/m)-c_*(h/m)]+m(\eta_p+\eta_q).
\]
For this bound,
\(m c_*(h/m)-c_*(h)\le(m-1)|p-q|+|p+q-1|\).
The first term follows by replacing
\(\max(|p-q|,h/\pi)\) by \(\max(m|p-q|,h/\pi)\).
The second accounts for the upper cap in \(c_*\).

Put \(w(h)=1+\cos h\) and
\(w_m(h)=(1+\cos(mh))1_{\{|h|\le\pi/m\}}\) on the
representative interval \([-\pi,\pi]\).
Integrate the preceding inequality against \(w\,d\sigma\)
and change variables \(h=ms\). This gives
\[
 \int w(h)(c-c_*)(h)\,d\sigma(h)
 \le m^2\int w_m(h)(c-c_*)(h)\,d\sigma(h)
       +m(\eta_p+\eta_q).
\]
The integrals on each side are twice the corresponding overlap
pairing deficits. The constant part of \(w\) integrates to
zero against \(c-c_*\) since the two masses are unchanged.
If \(u_A,u_B\) denote the complex first moments of the two sets
and \(a_p=\sin(\pi p)/\pi\), the broad pairing deficit is
\(a_pa_q-\operatorname{Re}(u_A\overline{u_B})\).

For the von Mises kernel \(k_\kappa(h)=e^{\kappa\cos h}\),
subtract
\[
                   \frac{\kappa e^{\kappa\cos(\pi/m)}}{m^2}\,w_m(h)
\]
from the kernel. The difference is even and nonincreasing on
\([0,\pi]\). On \(0\le h\le\pi/m\) this follows by differentiating
and using \(\sin(mh)\le m\sin h\), which follows by induction from
the sine addition rule and \(|\cos h|\le1\). Outside that interval
there is no subtracted derivative, and the difference is
continuous at its endpoint. Circular rearrangement applies to
this remainder after adding a constant if necessary. Thus the
angular pairing deficit \(P_\kappa(A,B)\) from aligned arcs obeys
\[
 P_\kappa(A,B)\ \ge\
 \frac{\kappa e^{\kappa\cos(\pi/m)}}{m^4}
 \left[a_pa_q-\operatorname{Re}(u_A\overline{u_B})
                  -\frac m2(\eta_p+\eta_q)\right].             \tag{WLA1}
\]
For \(m=1\) the chain is equality and its width-error term can
be dropped. Equation (WLA1) remains valid if the right side is
replaced by its positive part, because circular rearrangement
also gives \(P_\kappa\ge0\). In particular when applying a
positive lower bound on the prefactor, the original signed
bracket can still be used.

## Recovering the even angular mass without tails

Use \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\), and the width-lattice
distance \(\epsilon(t)\) from (WL3). Denote its total by
\(E=\int\epsilon(t)\,d\nu(t)\). Write \(L=L_\rho(f)\) for
the difference between the independently aligned-arc value
and the actual partition's stability. Let
\[
 d=1-\rho^2,\qquad w^2=d/\rho,\qquad
 c_0=\frac{2\rho e^{-2(1+\rho)}}{d^2},\qquad
 c_+=\frac{2\rho}{d^2 m^4 e}
\]
where \(m\) is any odd integer with \(\cos(\pi/m)\ge\rho\).
Then
\[
 \boxed{
 \delta_{\rm even}\le
  8E+
  6\left(\frac{\pi^2L}{c_0}\right)^{1/3}
  +\frac{2\pi}{w}
      \sqrt{3\zeta(2)\left(\frac{L}{c_+}+\frac{mE}{e}\right)} .
 }                                                               \tag{WLA2}
\]
This holds for arbitrary ordinary planar three-cell partitions
and every positive correlation.

Use the same vertex and binary slice replacements as (WL3).
On radii with a selected binary nearest type and \(\epsilon\le1/4\),
choose one active label \(i\) using a fixed order. The width
\(p_i\) lies in \([1/4,3/4]\) and its deviation \(\eta_i\) from
\(1/2\) is at most \(\epsilon\). Let \(b_i(t)\) be the angular
distance in measure to the centered arc of the same width as
the selected label, with center given by the first moment.
Its first-moment deficit is
\(h_i(t)=a_{p_i(t)}-|u_i(t)|\).
The one-slice estimate in (WL3) gives
\(h_i\ge(\sqrt2/\pi)b_i^2\), and the widths give
\(a_{p_i}\ge\sqrt2/(2\pi)\).
The semicircle replacement differs from the original in angle
measure at most \(b_i+2\epsilon\) on these radii. On pure
or remaining radii the replacements in (WL3) cost at most
\(4\epsilon\). Their antipodal average is radial. Consequently
\[
        \delta_{\rm even}\le 8E+
          2\sum_i\int_{\text{selected binary radii for }i} b_i\,d\nu.
\]

Split the whole radial half-line into
\(B_j=[j^2w^2,(j+1)^2w^2)\), \(j\ge0\).
Let \(D_{ij}\) be the selected binary radii for label \(i\) within
\(B_j\), with measure \(\beta_{ij}\).
Use (WLA1) on the squares \(D_{ij}^2\), keeping only the
corresponding label's contribution. All omitted angular pairing
deficits are nonnegative by rearrangement. In these coordinates
the joint radial prefactor, before angular integration with
\(k_\kappa\), is \(d^{-1}e^{-\rho^2(t+s)/d}\), where
\(\kappa=2\rho\sqrt{ts}/d\).

On \(B_j^2\) with \(j\ge1\) the combined coefficient of the
bracket in (WLA1) is at least \(c_+ j^2w^2\). Indeed
\[
 -\rho^2(t+s)/d+\kappa\cos(\pi/m)
 =\frac{\rho(\cos(\pi/m)-\rho)}d(t+s)
  -\frac{\rho\cos(\pi/m)}d(\sqrt t-\sqrt s)^2
 \ge-1,
 \qquad \sqrt{ts}\ge j^2w^2 .
\]
Since \(j^2w^2\beta_{ij}\le j^2w^2\nu(B_j)\le1/e\),
integrating the width charge gives
\[
 \sum_{j\ge1,i}j^2w^2\beta_{ij}\int_{D_{ij}} b_i^2\,d\nu
       \le \pi^2(L/c_++mE/e).
\]
Cauchy–Schwarz on each set and then across the selected sets
bounds their total integrals of \(b_i\) by
\(\pi\sqrt{3\zeta(2)(L/c_++mE/e)}/w\).
The infinite sum is legitimate by nonnegativity and
\(\sum_{j\ge1}j^{-2}=\zeta(2)\).

On \(B_0^2\) use \(m=1\) with its exact zero width error.
Here \(\kappa\le2\) and \(\rho^2(t+s)/d\le2\rho\), giving combined
coefficient at least \(c_0\sqrt{ts}\).
For \(D=D_{i0}\) of measure \(\beta\), the substitution
\(u=1-e^{-t}\) and \(t\ge u\) give
\[
 \int_D\sqrt t\,d\nu\ge\frac23\beta^{3/2},
 \qquad
 \int_Dt^{-1/2}\,d\nu\le2\sqrt\beta .
\]
Indeed the monotone functions of \(u\) attain the respective
extrema for a starting interval of mass \(\beta\).
Since \(0\le b_i\le1\), weighted Cauchy–Schwarz gives
\[
 \left(\int_D b_i\,d\nu\right)^3
 \le 3\left(\int_D\sqrt t\,d\nu\right)
          \left(\int_D\sqrt t\,b_i^2\,d\nu\right).
\]
The integrated angular inequality bounds the sum of the three
products by \(\pi^2 L/c_0\). Applying Hölder to their three
cube roots bounds the sum of the inner integrals by
\(3(\pi^2L/c_0)^{1/3}\). This completes (WLA2).

### A directed test at seven eighths

At \(\rho=7/8\) take \(m=7\). The directed checker verifies that
\[
            E\le 10^{-13},\qquad L_{7/8}(f)\le 10^{-18}
\]
imply \(\delta_{\rm even}<1/30000\) by (WLA2).
Together with the directed joint Hermite cover, these two
inequalities cannot both hold at a hypothetical rightmost
contact at \(7/8\). The bounds are on the actual width distance
and angular deficit of the same partition.

[Directed angular example](check_three_cell_width_lattice_local_angular.py) ·
[Joint Hermite contact reserve](THREE_CELL_ANTIPODAL_JOINT_HEAD.md)


## A mixed harmonic bound for exact half-widths

For a measurable circular set \(A\) of angular mass \(1/2\), write
\(U_n=\int_A e^{in\theta}\,d\sigma(\theta)\). Then
\[
             \pi|U_2|+\pi^2|U_1|^2\le1.                       \tag{WLA3}
\]
Equivalently the sharp support bound in the nonnegative
directions \(a,b\) is
\[
       a|U_1|+b|U_2|
       \le \frac1\pi\max_{0\le s\le1}\{a s+b(1-s^2)\}.
                                                                  \tag{WLA4}
\]
The right side equals \(a/\pi\) when \(a\ge2b\), and
\((b+a^2/(4b))/\pi\) when \(a<2b\).

For (WLA4), choose a phase for each Fourier coefficient to express
the left side as a linear integral over \(A\) of a real
trigonometric polynomial of degree at most two. If the polynomial
is zero the estimate is immediate. Otherwise select its highest
values on a set of mass \(1/2\), by the bathtub principle.
A nonconstant degree-two trigonometric polynomial has at most
four intersections with a fixed level unless it equals that
level identically, since multiplication by \(e^{2i\theta}\)
gives an ordinary polynomial of degree at most four.
Thus the maximizing superlevel set consists of at most two arcs
up to angular null sets. Its two absolute moments bound the
original linear integral in the same direction.

For two arcs with half-lengths \(x,y\), one has \(x+y=\pi/2\).
Their centers have circular distance \(\psi\in[\pi/2,\pi]\).
Put \(z=-\sin(2x)\cos\psi\in[0,1]\). Direct arc integration gives
\[
        \pi^2|U_1|^2=1-z,\qquad \pi|U_2|=z.
\]
Indeed the respective complex integrals of a centered arc
are \(\sin x/\pi\) and \(\sin(2x)/(2\pi)\), and
\(\sin y=\cos x,\ \sin(2y)=\sin(2x)\).
A single arc gives the endpoint \(z=0\).
Every \(z\in[0,1]\) is possible using two equal half-lengths
\(\pi/4\) and a center distance with \(\cos\psi=-z\).
This proves (WLA4) and its sharpness. It implies (WLA3)
by testing the supporting line of the concave function
\(s\mapsto1-s^2\) at \(s=\pi|U_1|\).

For an exact width-lattice partition, pure radii have no
nonradial Hermite head. Binary radii need not have antipodal
half-circle assignments. Nonetheless (WLA4) gives one finite
head comparison retaining their nonradial quadratic moments.
Let \(Q_1,Q_2\) be centered label-by-coordinate matrices for
the linear and the nonradial quadratic probes, and
\(\lambda\in\mathbf1^\perp\) for the radial quadratic probe,
with \(\|Q_1\|_{\rm F}^2+\|Q_2\|_{\rm F}^2+|\lambda|^2=1\).
The orthonormal nonradial quadratic probes are
\(t\cos(2\theta)\) and \(t\sin(2\theta)\).
For a binary type \(e=\{i,j\}\) write
\(c_e=|Q_1^{\mathsf T}d_e|\) and \(k_e=|Q_2^{\mathsf T}d_e|\).
At radius \(t\) the linear support cost is at most
\[
 \rho(t-1)\lambda\cdot p_e+
 \frac1\pi\max_{0\le s\le1}
 \{2\sqrt{\rho t}\,c_e s+\rho t\,k_e(1-s^2)\},
 \qquad p_e=(e_i+e_j)/2 .
\]
The pure type \(i\) still contributes only
\(\rho(t-1)\lambda_i\).
Keeping exact radial balance among the six types gives a
priced support upper bound on the joint head.
Each of \(c_e\) and \(k_e\) independently forms a triangle
of lengths, as in the antipodal support cover.
The mixed term is piecewise quadratic in \(\sqrt t\):
when \(k_e>0\) the change of formula is at
\(t=c_e^2/(\rho k_e^2)\).
This gives a finite integral for each fixed probe and price.
The additional nonradial quadratic directions require a new
global cover. The antipodal support cover alone applies when
these directions are absent.

This width-lattice comparison can also be transferred to
nearby widths. Round each circle by moving its surplus masses
to deficient labels at angular cost \(\epsilon(t)\).
The result has exact width-lattice slices and total positive
label-mass imbalance at most \(E\). As in the antipodal head
repair, transfer a whole donor-label section on selected
radii to a deficient label. The transfer preserves the
width lattice and costs at most another \(E\) in Gaussian
label distance. Thus a balanced exact-width partition lies
within label distance \(2E\). The first and second Hermite
moment errors can be bounded by radial tail integrals over
this changed measure. For the quadratic head the pointwise
norm of its orthonormal basis vector is
\(\sqrt{2t^2-2t+1}\le\sqrt2\,t+1\); a Gaussian radial tail
then bounds the entire quadratic error by
\(\sqrt2\,d\{\sqrt2(1-\log d)+1\}\)
at mismatch mass at most \(d=2E\le1\).


## A full width-only exclusion through seven eighths

The preceding mixed harmonic upper bound gives a complete
directed support certificate at \(b=7/8\). For every balanced
partition whose circular widths are in \(\Lambda\) almost everywhere,
including binary slices with non-antipodal angular shapes, it gives
\[
                 \sqrt{2bW_1(A)+b^2 W_2(A)}<699/1000 .         \tag{WLA5}
\]
The support coefficients \(c_e,k_e\) from (WLA4) each belong to
a triangle cone. Their squared sums are
\(3\|Q_1\|_{\rm F}^2\) and \(3\|Q_2\|_{\rm F}^2\), respectively.
Sort \(c\) by label symmetry. Parametrize the two triangles by
\[
 c=(a+2u+2v,a+u+2v,u+2v),\qquad
 k=(p+q,p+\ell,q+\ell)
\]
with all six variables nonnegative. The second triangle retains
its order relative to the label names in the first. With
\(\lambda=(x,y,-x-y)\), split the signs of \(x,y\) into four
orthants. This gives four eight-ray cones in the metric
\[
      \|D\|^2=(|c|^2+|k|^2)/3+|\lambda|^2.
\]
Every valid support direction appears in these cones.

The dyadic price upper bound is the integral of the maximum
of the six type costs above, after adding the price
\(\beta\cdot(p_i-v)\) or \(\beta\cdot(p_e-v)\), where
\(v=(1/3,1/3,1/3)\). Its integral on balanced assignments
is zero. The two formulas for the binary term are quadratic
polynomials in \(\sqrt t\). The replay encloses all pair
crossings and all binary formula changes. On any interval
avoiding these enclosures the active polynomial for each
type and the ordering of the candidate costs are constant.
The checker evaluates the corresponding integrals against
the exponential radial density by the same tail formulas as
the antipodal support cover. It bounds unresolved root
intervals by coefficientwise maxima. For \(z=\sqrt t\ge10\),
the binary maximum of \(as+b(1-s^2)\) is at most \(a+b\),
so the tail can be bounded directly by the original
coefficient bounds and \(z\le z^2\).

The split trees cover every direction by exact rational ray
subdivision as in the antipodal case. At a terminal cone
let \(e_j\) be its unit generators and \(h_j\) the directed
upper bounds for their support values. The receipt gives
a dyadic combination \(Y=\sum_j \xi_j e_j\). The checker
verifies
\[
          Y\cdot e_j>h_j\quad\text{for every }j,\qquad
          \|Y\|<699/1000 .
\]
Sublinearity then bounds the support on the whole cone
by the linear functional \(Y\cdot D\) on directions \(D\)
in that cone. Cauchy–Schwarz gives (WLA5) on its unit section.
This covector test uses the individual support bounds
and allows much larger cones than the worst-corner test.
The directed replay verifies 79,389 terminal cones and
3,900 priced vertices across the four orthants, preserving
their complete cover. The numerical proposers for the
prices, cone splits and dyadic covectors are outside the
trusted calculation.

Now let an arbitrary balanced partition have width distance
\(E=\int\epsilon(t)\,d\nu(t)\le1/20000\).
Use the balanced width rounding above, with mismatch mass
at most \(M_0=2E\). Its difference in the linear moment
matrix is at most \(\sqrt2 J(M_0)\), and its entire
quadratic moment difference is at most
\(\sqrt2 M_0\{\sqrt2(1-\log M_0)+1\}\).
In the joint norm of (WLA5), the triangle inequality gives an
explicit upper bound on the original partition by adding the
norm of these two head errors. At \(b=7/8\), the checker
verifies that the square of this upper bound lies below
\(C(b)=3(S_b(T)-1/3)-bS'_b(T)\) by more than \(0.0010658\).
As in the antipodal head bound, \(C(r)/r\) is concave
and its \(b\)-endpoint lies below its limit at zero.
Meanwhile \(2W_1+rW_2\) increases with \(r\).
Thus the strict endpoint margin gives the entire conditional
right-contact exclusion
\[
    0<r\le7/8,\quad A\text{ a right-contact maximizer}
      \quad\Longrightarrow\quad
      \int \epsilon(t)\,d\nu(t)>1/20000 .
\]
This test uses the width statistic alone. It leaves profiles
farther from the six lattice values to other comparisons.

[Directed width-only checker](check_three_cell_width_lattice_joint_support.py) ·
[Complete priced cover](three_cell_width_lattice_joint_support_verification.txt.xz) ·
[Antipodal support cover and monotone head comparison](THREE_CELL_ANTIPODAL_JOINT_HEAD.md)
