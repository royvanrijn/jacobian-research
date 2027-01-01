# What a cycle on all 21 factors would have to supply

Write **(V)** for vanishing on the geometric generic quartic of the
alternating primitive projection in [QD1](QUARTIC_DETERMINANT.md#the-universal-test).
We test it on nine-dimensional families through the Fermat point.
Each family separately has algebraic volume. We can make the cost of
building that volume from **all proper powers** arbitrarily large.

Here is the distinction that matters for (V). Work at \(p=29\). At
depth \(d\) the exact ideal of alternating coefficients from integral
Hodge inputs in at most 20 positions is \(p^{2d}\mathbf Z_{(p)}\).
One can even use 21-position inputs with zero alternating part. On
allowing arbitrary 21-position inputs the ideal grows by **exactly
their direct alternating coefficients**. No further gain comes from
combining or contracting them.

For actual cycles the minimum valuation \(m_{21}\) of the nonzero
coefficients is unknown. We give bounds for every representative,
including a reduction to a cycle index \(m_{20}\) on the 20th power,
and a sequence of positive families on which divergence of the
unrestricted section minima is equivalent to (V). The estimates do
not prove this divergence.

## Quartics with a rational complex structure on a summand

Use the Fermat slice, marking and coordinates of
[QG2, equation (9)](QUARTIC_SECTION_GROWTH.md#testing-growth-in-algebraic-directions).
Write \(R=\mathbf Z_{(p)}\). Over \(R\) the primitive lattice splits as
\[
 V=T_S\perp A,\quad T_S=\langle 1,1\rangle,\qquad
 A=B\perp R e_0,\quad B=\langle-1\rangle^{18},\quad (e_0,e_0)=-1.
\]
Indeed use the splitting at 29 in [QG3](QUARTIC_SECTION_GROWTH.md#an-unconditional-obstruction-for-small-input-tensors),
rescaling the norm-four line and changing both norm-eight pairs by
the basis \((1,\pm1)/4\). We also use the letters for the corresponding
rational spaces. Choose quarter turns \(J\) on \(T_S\) and on nine
orthogonal coordinate pairs of \(B\), with \(J\omega=i\omega\)
for a generator of \(H^{2,0}(S)\). Extend by the identity on \(e_0\)
and the polarization \(h\). For \(g\in\mathrm{SO}(A)(\mathbf Q)\)
acting trivially on the other summands, put
\[
 J_g=gJg^{-1},\qquad W_g=g B_+,\qquad
 B_+=\ker(J-i\mid B_{\mathbf C}).
\]
Use the germ with period \([\omega+z]\) for \(z\in W_g\). The quadratic
correction in (9) vanishes by isotropy.

**Proposition QU1 (positive families and their infinitesimal symmetries).**
On each such germ the volume is rationally algebraic and one rank-84
witness as in [QL1](QUARTIC_VOLUME_LIFTS.md#what-lifts-unconditionally)
works near the centre on a smooth algebraic marked branch, allowing
the orientation cover. At a very general point the Picard rank is two.
After transport by \(g^{-1}\), every rational Hodge tensor in primitive
positions there is killed by the unitary Lie algebra on \(T_S\perp B\)
commuting with \(J\) and fixing \(e_0\). Over a splitting field it is
\[
                    U_+\wedge U_-,\qquad
 U_\pm=(T_S\perp B)_{\pm i},                                     \tag{1}
\]
where the displayed wedge denotes the span of mixed bivectors as
skew endomorphisms. Here and below a Lie algebra acts by the sum of
the actions in the individual tensor positions.

**Proof.** The rational isometry \(J_g\) preserves the period line
and hence the Hodge structure. By
[Buskin, Theorem 1.1](https://arxiv.org/pdf/1510.02852v3#page=2)
its degree-two correspondence is algebraic on the projective K3.
Subtract its transpose. The resulting skew tensor is supported on
\(g(T_S\perp B)\), where the operator is \(2J_g\) and invertible.
Its tenth exterior power is nonzero. Adjoin the rational divisor
\(g e_0\), of type \((1,1)\), and alternate. This gives a nonzero
rational multiple of the volume. This argument only needs the square
theorem and gives no bound on denominators.

After clearing a fixed denominator for this \(g\), impose the integral
Hodge endomorphism in the weight-zero variation of endomorphisms.
[Cattani–Deligne–Kaplan, Theorem 1.1](https://arxiv.org/pdf/alg-geom/9402009#page=2)
applies with the norm of the marked tensor. Its local condition is
exactly that the period remain in the \(+i\) eigenspace, since the
eigenvalue cannot change locally and the map is an isometry. Thus
the reduced marked germ is smooth on a finite algebraic Hodge locus.
As in QG2, on the smooth irreducible branch use the countable
projective Hilbert images of QD1, trace on the oriented base, take
closure and apply the bundle construction of QL1. Countably many
proper closed images could not cover the analytic germ. This gives
the asserted single bundle, with bound allowed to depend on \(g\).

By the analytic Hodge condition and countability, a rational tensor
Hodge at a very general point is Hodge throughout the germ. A rational
primitive divisor then pairs to zero with the entire moving period
eigenspace and with its conjugate, so it lies on \(g\mathbf Q e_0\).
For the Lie assertion undo \(g\). On \(U_+\) the infinitesimal Hodge
circles are nonzero fixed multiples of \(i\) times the Hermitian
projections to an open set of positive lines for the form of signature
\((1,9)\). These projections span all self-adjoint operators over
\(\mathbf R\). After multiplying by the norm and the form matrix,
this says that \(vv^*\) for \(v\) in an open cone spans the Hermitian
matrices, by the polynomial identity principle and polarization.
Their multiples by \(i\) give the full skew-Hermitian Lie algebra.
The skew endomorphisms commuting with \(J\) on that summand are
defined over \(\mathbf Q\), so the annihilation equations extend
to any scalar extension. The two eigenspaces are isotropic duals,
giving (1). This proves QU1.

## The exact obstruction through 20 positions

Use the signed integral basis sum \(\epsilon\) of QD1. Alternation
is normalized by \(1/21!\). A primitive tensor in 21 positions has
coefficient \(a(t)\) if \(\operatorname{Alt}(t)=a(t)\epsilon\).
All primitive projections, alternations and the functional \(a\)
are integral over \(R\), since \(4\cdot21!\) is a unit. Allow sums
over \(R\), tensor products, permutations and contractions by the
intersection form with no bound on intermediate lengths. Inputs are
rational Hodge tensors integral over \(R\) at a very general point
of the specified germ. Products are never saturated by division.

Compare [Pineda Montoya–Menđušić, Theorem 2.1 and §4](https://hexagonmath.org/pdf/2612.10045v1#page=2).
For the special orthogonal group on the rank-20 complement of one
fixed vector, their formula at odd unit scale gives the determinant
of the fixed line up to a unit here. Their invariant inputs do not
include all the unitary invariants of (1). For example the skew
correspondence above is an extra invariant after clearing denominators.
We need the bound for this larger input space.

Choose \(i\in\mathbf Z_p\) lifting a square root of \(-1\) modulo 29.
In one pair of \(B\) take integral eigenvectors \(e_+,e_-\)
over \(\mathbf Z_p\), chosen in \(\mathbf Q(i)\), with eigenvalues
\(i,-i\) and \((e_+,e_-)=1\). They give a
basis on this pair since 2 is a unit. For instance use \(u-iv\)
and \(-(u+iv)/2\) if \(Ju=v\) on the negative orthonormal pair.
On the triple \(e_+,e_0,e_-\) use the skew maps
\[
 \begin{array}{c|ccc}
       &e_+&e_0&e_-\\ \hline
 E     &0&e_+&e_0\\
 F     &2e_0&2e_-&0\\
 H     & e_+&0&-e_-
 \end{array}
\]
extended by zero. Then \([E,F]=2H,\ [H,E]=E,\ [H,F]=-F\).
Put \(u_d=\exp(p^{-d}E)=1+p^{-d}E+p^{-2d}E^2/2\).
For integers \(d,L\ge1\) choose a rational rotation \(g\) satisfying
\[
     k=g u_d^{-1}\in\mathrm{SO}(A)(\mathbf Z_p),\qquad
                              k\equiv1\pmod {p^L}.              \tag{2}
\]
There are Zariski dense choices in \(\mathrm{SO}(A)_{\mathbf C}\)
for each pair of integers. Indeed \(1+u_d\) is invertible, so the
inverse Cayley chart takes a neighbourhood to an open set of skew
matrices over \(\mathbf Q_p\). Rational points in this open set are
Zariski dense even over \(\mathbf C\), by taking a product of infinite
rational subsets of small coordinate balls and using the univariate
root bound successively. The Cayley map parametrizes a dense open
of the special orthogonal group.

**Theorem QU2 (exact alternating ideal).**
For any \(g\) in (2), allowing all inputs in at most 20 positions
and a collection \(\mathcal T\) of inputs in 21 positions, the ideal
of output coefficients is
\[
               p^{2d} R+\sum_{t\in\mathcal T}a(t)R .             \tag{3}
\]
In particular the first ideal alone suffices when every added input
has zero alternating projection. For inputs restricted to classes of
cycles the same containment in the right hand side holds. Equality
in (3) uses all lower Hodge inputs.

**Proof.** Write \(t=g x\) for each input, with rotations understood
to act on all positions. Over \(\mathbf Q_p\), \(Hx=0\) by (1).
The \(H\)-weights are integers, counted by occurrences of \(e_+\)
minus occurrences of \(e_-\). The tensor \(k^{-1}t=u_d x\) is
integral. In its expansion by weight the weight-zero part is \(x\)
and the weight-one part is \(p^{-d}Ex\). This follows by expanding
the exponential on each position, or by exponentiating the sum of
the commuting position operators. Consequently
\[
                  x\text{ is integral},\qquad Ex\equiv0\bmod p^d.
                                                                    \tag{4}
\]
The following argument also works with any larger exponent in (4).
Modulo the indicated power of \(p\),
\[
                  E F^j x=j(1-j) F^{j-1}x .
\]
This follows by commuting \(E\) past the \(j\) factors and using
\(Hx=0\). In length \(n\le21\), \(F^{n+1}x=0\) by weight. Descend
from \(j=n+1\) to \(2\). The displayed coefficients are units since
\(n+1<29\), so \(Fx=0\) modulo the same power. The case \(n=0\)
is immediate.

The mixed bivectors (1) with integral entries kill \(x\) exactly.
Together with \(E,F\) they generate the whole integral orthogonal
Lie algebra. Indeed \(E,F\) are unit multiples of \(e_0\wedge e_\pm\).
The matrix units in (1) give by brackets all \(e_0\wedge v\) for
both dual summands. Bracketing the latter gives all bivectors on
their sum since \(e_0\) has unit norm. Thus every skew endomorphism
kills \(x\) modulo \(p^d\).

Here are two elementary consequences over this residue ring. Use
an orthonormal basis, multiplying negative directions by \(i\).
On any coordinate pair the skew rotation multiplied by \(i\)
diagonalizes integrally with eigenvalues \(1,-1\). In a tensor of
length at most 21 every nonzero weight for this rotation is a unit.
Thus only weight zero survives, so simultaneous sign reversal of
the two coordinates fixes the tensor. In each surviving basis word
all 21 multiplicities have the same parity. In odd length below 21
the tensor is therefore zero. In length 21 each label occurs once.
Acting by the skew rotation of two labels and comparing the word
with one label repeated and the other missing forces opposite
coefficients upon interchanging them. Hence the length-21 tensor is
a multiple of \(\epsilon\) modulo \(p^d\). In particular it vanishes
there if its alternating part vanishes.

Subtract \(a(t)\epsilon\) from each length-21 input. Terms using
a subtracted multiple already have coefficient in the second ideal
of (3), by integrality. For the residual terms undo \(g\) on every
input. This does not change the coefficient since contractions are
equivariant and \(\det g=1\). All the resulting tensors \(x\) are
integral by (4). The number of odd-length inputs must be odd since
contractions remove pairs. Each such input is divisible by \(p^d\)
by the preceding paragraph. Two or more give the required bound.

If there is just one odd input \(x\), regard the output coefficient
as a functional of that input. It is pairing with an integral tensor
\(y\) of the same length, formed from the other inputs, the metric
and the volume divided by its unit square \(-4\cdot21!\). By the
derivation rule all skew endomorphisms kill \(y\) modulo \(p^d\).
Below length 21 this gives \(y\equiv0\), and at length 21 it gives
\(y\equiv c\epsilon\) for some \(c\). In the latter case \(x\)
pairs to zero with \(\epsilon\) exactly. In both cases the pairing
is divisible by \(p^{2d}\). This proves the upper containment over
\(\mathbf Z_p\), hence over \(R\).

For equality take
\[
             D=p^d g e_0,\qquad \eta=\iota_D\epsilon ,
\]
where \(\iota_D\) pairs the first position against \(D\).
The vector \(D=k(p^d e_0+e_+)\) is primitive over \(R\), since it
is rational and primitive over \(\mathbf Z_p\). Its square is
\(-p^{2d}\), and it is a divisor over \(R\) by the integral
\((1,1)\) theorem after clearing a denominator prime to \(p\).
Unimodularity at \(p\) makes \(\eta\) primitive as well. Both are
Hodge tensors in proper lengths, and the signed basis convention gives
\[
             \operatorname{Alt}(D\otimes\eta)
                 =\frac{(D,D)}{21}\epsilon
                 =-\frac{p^{2d}}{21}\epsilon .                  \tag{5}
\]
Indeed expanding the exterior product places \(D\) in each of 21
positions, and normalized alternation averages these placements.
Every \(a(t)\) is also attained directly. This proves (3).

For cycles on powers with up to 21 factors one can first separate
the Künneth components. In each factor the complement of the
primitive space has the Tate basis \(1,h,h^2/4\) with unit pairing
determinant at \(p\). Taking its coefficients amounts to pairing
with the dual basis. Thus one has precisely primitive Hodge inputs
of the permitted lengths and integral scalars. The same applies
to cup products in one K3 factor, since two primitive classes
multiply by the pairing times the point class and \(h\) kills them.
All these operations on cycle classes are realized by algebraic
correspondences over \(R\). This proves (3).

### The cost of the contracted class on 20 factors

We give the more precise ideals for smaller inputs. For \(2\le l\le20\)
let \(r=\lfloor l/2\rfloor\) and \(a=\lceil 10/r\rceil\).
With all Hodge inputs in at most \(l\) positions, the exact ideals
of coefficients of \(\eta\) after alternation in length 20 and of
\(\epsilon\) after alternation in length 21, respectively, are
\[
 \begin{array}{c|c}
 20 &p^{(a-1)d}R\\
 21 &p^{(a+\mathbf 1_{\{l\ {\rm even},\,r\mid10\}})d}R .
 \end{array}                                                     \tag{5a}
\]
The alternating line at length 20 follows by identifying
\(\bigwedge^{20}V\) with \(V\) via the metric and volume. QU1 gives
just the divisor line, and \(\eta\) is primitive.

To check the lower bounds, undo \(g\) as in (4), now in an
orthogonal coordinate basis including \(e_0\). In each word with
nonzero coefficient the total number of entries outside \(e_0\)
is even. Indeed the scalar \(-1\) on \(T_S\perp B\) fixes \(x\),
as also follows from weight zero under the centre of (1). Mark an
input word whenever any label occurs an odd number of times.
Every marked word costs a factor \(p^d\), by the simultaneous sign
changes proved after (4) and the length bound 20. A contraction
deletes a pair of identical labels. To contribute to an alternating
word using the 20 labels outside \(e_0\), marked words must therefore
supply all 20, at most \(2r\) per marked word. At least \(a\) are
needed. The target \(\eta\) itself becomes
\(p^d\iota_{e_0}\epsilon\) upon undoing \(g\), costing one power
\(p^d\) in the conversion to its coefficient. For the length-21
target, a marked word must also supply \(e_0\). When \(l=2r\)
and \(ar=10\) this requires one additional word.

For sharpness let \(\theta\) be the skew bivector of \(J\) on the
20-dimensional summand, extended by zero. Its tenth exterior power
is a unit multiple of \(\iota_{e_0}\epsilon\) over \(R\), since it
is the sum up to signs of the ten coordinate area bivectors and
\(10!\) is a unit. Each of
\[
                  p^d g(\theta^{\wedge j}),\qquad
                  p^d g(e_0\wedge\theta^{\wedge j})
\]
is an integral Hodge input when its length is allowed. Indeed before
rotation the forms have weight zero and in any exterior power the
largest \(H\)-weight is one, since \(e_+\) occurs at most once.
Thus the exponential has only the constant and linear terms there,
and \(k\) is integral. Exterior and alternating tensor normalizations
differ only by units. Partition ten into \(a\) positive parts at
most \(r\) and use the even inputs for the first target. For the
second, include \(e_0\) in one part when possible. This works for
odd \(l\), and for even \(l\) if a part is strictly smaller than
\(r\). Otherwise append \(p^d g e_0\) separately. This proves (5a)
and completes QU2. In particular with \(l=19\) the contracted
class already requires a coefficient in \(p^dR\). With \(l=20\)
that obstruction disappears.

## A bound for unrestricted representatives

At a very general point of the germ let \(I_{21}\subset R\) be the
ideal of alternating coefficients of codimension-21 cycles with
coefficients in \(R\). Equivalently these are the \(c\) such that
\(c\epsilon\) itself is a cycle class, by the projector of QD1.
Let \(I_{20}\) consist of the \(c\in R\) for which \(c\eta\) itself
is a codimension-20 cycle class over \(R\) on the 20th power.
Both ideals are nonzero by QU1 and contraction. Write \(I_j=p^{m_j}R\).
These indices refer to **actual cycle classes**. They are constant
at very general points in the marked germ. Indeed for each finite
list of Hilbert polynomials and coefficients, use the fibre product
of the corresponding projective Hilbert schemes as in QD1. The
condition on the sum of classes is constant on components on the
oriented marked base, by flatness of the classes, including \(\eta\).
One can mark \(D\) along with \(J_g\) by clearing its denominator
and using the same Hodge locus. The extra marking leaves the germ
unchanged. Discard the countably many proper images.

Let \(B_g\) be the supremum of \(b_N(\gamma)\) from QG1 over all
orders and all formal arcs in the germ. The minimum defining each
\(b_N\) uses arbitrary bundles and arbitrary nonzero integral
multipliers, separately at every order. QU1 makes \(B_g\) finite.
Use a fixed small compact coordinate ball about the Fermat point
inside a larger marked chart. For an integral cycle \(Z=\sum n_i Z_i\)
on a fibre write \(\|Z\|=\sum |n_i|\deg_H Z_i\) for its mass with
respect to the Segre polarization, combining equal components.

**Theorem QU3 (cycle indices and cost).**
With \(\beta=11\cdot 2^{20}\), one has
\[
 \begin{split}
        m_{20}&\le m_{21}\le m_{20}+2d,\\
        (1+B_g)^\beta&\gg p^{m_{21}},\qquad
                   \|Z\|\gg p^{m_{21}}\quad(a(Z)\ne0).          \tag{6}
 \end{split}
\]
Here \(Z\) is any integral codimension-21 cycle on a very general
fibre of this germ in the ball, and \(a(Z)\) uses its primitive component.
Moreover, writing \(t=P^{\otimes21}\mathrm{cl}(Z)\),
\[
                 t=a(Z)\epsilon\quad\text{or}\quad
                           \|Z\|\gg p^{L/2}.                    \tag{7}
\]
The constants are independent of \(g,d,L\). If the coefficient has
to come from the proper Hodge inputs of QU2, the exponent \(m_{21}\)
in the two size bounds may be replaced by \(2d\) for those witnesses.
For this restricted section bound use \(B_g^{\rm proper}\) defined
by imposing the requirement on the central multiplier at every order
in the minimum. A fixed extra denominator only changes the constants.

**Proof.** Contracting a cycle representing \(c\epsilon\) with the
divisor \(D\) gives \(c\eta\). Conversely (5) gives \(p^{2d}c\epsilon\)
up to a unit from \(c\eta\). Thus
\[
                    p^{2d} I_{20}\subset I_{21}\subset I_{20}.
\]
In particular contracting and then reattaching the divisor uses up
the entire divisibility in QU2.

The functional \(a\) has a fixed denominator dividing \(4\cdot21!\)
on integral cohomology by pairing with \(\epsilon\). Every coordinate
of the marked cohomology class of \(Z\) is \(O(\|Z\|)\). Indeed choose
smooth representatives of the dual basis in a differentiable local
trivialization. Their norms on unit tangent planes for the relative
Segre metric are bounded on the compact family. Integrate over the
smooth parts of the components, whose volumes are fixed multiples of
their degrees, and sum with absolute multiplicities. This is the
degree estimate of [Pineda Montoya–Menđušić, Proposition 4.2](https://hexagonmath.org/pdf/2612.10045v1#page=15)
applied coordinate by coordinate. The coefficient denominator is a
\(p\)-unit, giving the mass bound in (6).

For (7) take the split eigenvectors of the chosen pair in the proof
of QU2 over \(\mathbf Q(i)\), keeping the remaining directions in
a fixed rational orthogonal basis. Complex conjugation exchanges
the two eigenlines, reversing the weights. All coordinates of \(t\)
belong to \(q^{-1}\mathbf Z[i]\) for a fixed integer \(q\) prime
to \(p\), by the fixed basis and the primitive projector. The same
holds for \(a(t)\epsilon\) on enlarging \(q\). In the chosen embedding
at \(p\), the negative weights of \(t\) vanish modulo \(p^L\), since
\(k^{-1}t=u_d x\) has only nonnegative weights and (2) holds.
A nonzero such coordinate has complex absolute value at least
\(p^{L/2}/q\), since its Gaussian integer numerator has nonzero norm
divisible by \(p^L\). This proves the mass alternative if there is
any negative weight. Otherwise conjugation also excludes positive
weights. In this case \(x\equiv t\bmod p^L\) by the weight-zero
identity, and \(p^{-d}Ex\equiv0\bmod p^L\) by weight one. Apply
the argument after (4) modulo \(p^L\). Then \(t\equiv a(t)\epsilon\)
modulo \(p^L\). The same norm estimate applied to the difference gives
(7). The conclusion in the small-mass case concerns the full primitive
component, leaving the components with Tate positions unrestricted.

For the section estimate, the endomorphism Euler characteristic
bound in [QG3, proof of (11)](QUARTIC_SECTION_GROWTH.md#an-unconditional-obstruction-for-small-input-tensors)
gives \(|M|\ll(1+b)^\beta\) for every central witness of cost \(b\).
For a prescribed proper-input expression \(p^{2d}\mid M\) by QU2,
and this already proves the restricted estimate.

For unrestricted jets one must get an actual cycle on a very general
member. Take \(b=B_g\). The boundedness argument of
[QL3](QUARTIC_VOLUME_LIFTS.md#the-missing-uniformity-on-curves)
places all cost-\(\le b\) witnesses on the vector bundle open of one
relative Quot scheme over the smooth marked branch. The common twist
uses only the fixed central variety, polynomial and slope bound.
Among the finitely many components through any such central points,
some component dominates the branch. Otherwise the closures of their
images form a proper closed subset. Choose a nonzero regular function
near the centre vanishing on that subset. Its pullback is nilpotent
on the open obtained by removing the components missing every such
central point, with one exponent by noetherianity. Take a straight
arc in smooth local coordinates on the branch on which the function
has finite order, using a direction outside the zero set of its
initial form. The lifted quotients at all orders along this one arc
contradict nilpotence. This reasoning requires no compatibility between
the chosen quotients.

On a dominant component the Chern character stays \(84+M\epsilon\)
in the oriented family for a multiplier of a witnessing central
point. On any fibre in its open image \(21!\operatorname{ch}_{21}\)
is an integral polynomial in the Chern classes by the Newton identities.
Since \(21!\) is a \(p\)-unit, \(M\in I_{21}\). This proves (6).

For an equivalent way to display the missing input, put
\[
 q_g=\left| I_{21}/(I_{21}\cap p^{2d}R)\right|
                =p^{\max(0,2d-m_{21})}.
\]
Then every such family satisfies
\[
                 (1+B_g)^\beta q_g\gg p^{2d}.                  \tag{8}
\]
Likewise set \(q'_g=p^{\max(0,d-m_{20})}\), the order of the
coefficient quotient for \(\eta\) modulo the 19-position ideal
in (5a). Since \(m_{20}\le m_{21}\), we have simultaneously
\[
                   (1+B_g)^\beta q'_g\gg p^d .
\]
Thus if \(B_g\) stays bounded as \(d\) grows, the resulting
classes on the 20th power must eventually escape even the integral
Hodge constructions on all smaller powers.

The group counted by \(q_g\) measures alternating coefficients modulo
everything obtainable from proper **Hodge** inputs. Using only
proper cycle inputs could give an even larger quotient. A bounded
cost forces almost all of the factor \(p^{2d}\) to occur in this
group. Nothing here bounds its order from above by a smaller power.

## Do these families suffice to test the universal question?

Let \(\delta_g\) be the least Segre degree of an integral subvariety
of codimension 21 with nonzero coefficient at a very general point
of the marked germ. One exists by QU1, since at least one component
of a detecting rational cycle detects. Equivalently minimize the mass
of an integral detecting cycle. The minimum at very general points
is well defined by the countable Hilbert images argument, using top
cycles of schemes and then a detecting component.

**Theorem QU4 (unrestricted tests on positive families).**
For any prescribed \(L_d\ge1\) one can choose rational rotations
\(g_d\) satisfying (2) at depths \(d=1,2,\ldots\) so that
\[
      \mathrm{(V)}
          \quad\Longleftrightarrow\quad B_{g_d}\longrightarrow\infty
          \quad\Longleftrightarrow\quad \delta_{g_d}\longrightarrow\infty .
                                                                    \tag{9}
\]
If (V) fails both sequences are bounded. In particular unbounded
\(m_{20}\) or \(m_{21}\) even on a subsequence would suffice for (V).
The converse for the indices is not asserted.

**Proof.** Arrange that every infinite subsequence of rotations
is Zariski dense in the group. Enumerate the rational polynomials
in the matrix entries that do not vanish identically on the group,
and avoid the first \(d\) at step \(d\) using (2). For rational
points even a complex polynomial relation would give a rational
one, by expanding the coefficients in a rational basis of their
finite-dimensional rational span.

We claim that the union of germs in any infinite subsequence is
Zariski dense in the **algebraic slice**. The qualification matters.
All their period directions lie on a quadric. If a nonzero polynomial
in the slice coordinates vanished on the germs, express it as a
convergent power series in \(z\). Each homogeneous part vanishes on
every corresponding \(W_g\), hence on all rotations of \(B_+\) by
density. They sweep the null cone \((z,z)=0\), by extending an
isometry of isotropic lines and adjusting determinant on an
orthogonal complement to a hyperbolic plane. The polynomial would
then vanish on the entire analytic hypersurface germ
\[
                  (\omega,\mathrm{period})=0 .                 \tag{10}
\]

Here is why no algebraic divisor in this slice can contain (10).
The null quadric germ is irreducible since its quadratic part has
rank 19. Take an irreducible divisor containing it. On a nonempty
open analytic patch of the smooth locus of that divisor the period
lies in \(\omega^\perp\). We may take the patch inside the period
chart, since both hypersurfaces have the same dimension and the
singular locus has smaller dimension. The lines in this patch span
\(\omega^\perp=\mathbf C\omega\oplus A_{\mathbf C}\), by analytic
continuation on the null cone, which spans \(A_{\mathbf C}\).
On the universal cover of the smooth algebraic locus the period
therefore stays in this hyperplane and spans it. Equivariance forces
monodromy to preserve \(\mathbf C\omega\), hence the positive real
plane and its negative definite complement. This integral group is
finite since it lies in a compact subgroup.

Choose a smooth open algebraic curve in the divisor through a point
of the patch with nonzero period derivative, by transverse linear
sections and local Torelli. On a finite analytic cover of this
curve the period is single valued. It has bounded holomorphic
coordinates. Indeed in the component of the initial period, write a
representative as \(\alpha\omega+z+\lambda\bar\omega\). Then
\(|\alpha|>|\lambda|\), since projection of a positive oriented
plane to the initial plane is invertible with constant orientation,
and its determinant has sign that of
\(|\alpha|^2-|\lambda|^2\). Normalize \(\alpha=1\). Positivity gives
\(-(z,\bar z)<(\omega,\bar\omega)(1+|\lambda|^2)\).
The cover compactifies by adding finitely many points, as finite
covers of a punctured disc are unions of power maps. The bounded
coordinates extend and are constant on each compact connected
component. This contradicts the choice of curve and proves the
density claim.

Suppose (V) holds. For any fixed cost \(b\) use the single relative
Quot scheme of QU3 now over the oriented slice itself, with all
witnessing central points of cost at most \(b\). No component of
the vector bundle open through such a point can dominate the slice,
by flatness of its nonzero projection and dominance of the slice
after projective coordinate changes, as in QL3. The finitely many
image closures give one proper algebraic subset of the slice
(the orientation map is finite). Every germ with \(B_g\le b\)
lies in that subset. Otherwise a function cutting out the subset
and nonzero on the germ gives the same arc and nilpotence
contradiction as in QU3. Thus there are only finitely many such
indices in the chosen sequence.

For a fixed degree bound only finitely many Hilbert polynomials
of integral subvarieties in the fixed ambient Segre space occur.
For detail, a reduced irreducible 21-fold of degree at most \(e\)
is cut out set-theoretically by forms of degree \(e\). For any
outside point project to \(\mathbf P^{22}\) from a general centre
disjoint from the join with the point. The projection on the
21-fold is finite since the hyperplane bundle is ample, and its
image is a hypersurface of degree at most \(e\) missing the image
of the point. Pull back its equation and pad the degree by linear
forms nonvanishing at the point. Parametrize tuples of as many forms
as the dimension of the degree-\(e\) space. The reduced fibres of
the projective incidence have finitely many Hilbert polynomials.
Indeed on each irreducible reduced base take the reduction of the
total space. Its generic fibre is geometrically reduced in
characteristic zero. By [Stacks, Lemma 37.26.4](https://stacks.math.columbia.edu/tag/0574)
and generic flatness, shrink to obtain reduced fibres and constant
Hilbert polynomial, then apply noetherian induction to the complement.

Now apply QD1 to that finite list. Under (V) the detecting Hilbert
images form a finite union of proper closed subsets of the slice
by the same dominance argument. This union contains the germ if
\(\delta_g\le e\), so again there are only finitely many such
indices. This proves both divergences.

If (V) fails, the oriented bundle of QL1 works for every germ and
every order. The single dominant projective Hilbert component of
QD1 supplies a detecting top cycle of fixed degree on every fibre,
and therefore an integral detecting component of at most that degree.
This proves (9). The statement on indices follows from (6).

## The outstanding step

The volume itself is an integral Hodge tensor with coefficient one.
It passes every tensor and congruence test above. A bounded family
of actual witnesses could supply it up to a fixed multiple, in which
case (7) would force a small detecting cycle to have purely alternating
primitive component for \(L_d\to\infty\), and (8) would force
\(q_{g_d}\gg 29^{2d}\). Both conditions are consistent with the
calculation. To obtain (V) from the index test it would suffice,
for example, to prove that arbitrarily high powers of 29 are
necessary for **algebraic** realization of the primitive tensor
\(\eta\) on the 20th power along a sequence. Its integrality, its
rational algebraicity and the large denominator in (5) do not imply
such a statement. No exclusion of unrestricted witnesses follows yet.
