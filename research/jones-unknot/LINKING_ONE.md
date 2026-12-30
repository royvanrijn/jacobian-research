# A genus jump at a crossing with linking-one resolution

Let \(P\) have genus and smooth four-ball genus two, and suppose
\([t^2]\Delta_P(t)=0\). Suppose changing a specified crossing gives
a knot of genus at most one. Orient the resolution \(C=C_1\cup C_2\)
accordingly and assume
\[
  \operatorname{lk}(C_1,C_2)=1,\qquad
  a_2(C_1)+a_2(C_2)=0,
\]
where \(a_2\) is the quadratic Conway coefficient.

Then **the top hat knot Floer ranks of \(P\) over both \(\mathbb Q\)
and \(\mathbb F_2\) are at least four**. Neither component is assumed
unknotted. The mirror gives the corresponding assertion at linking
number minus one.

## The complementary manifold

The [coefficient argument](NEARLY_FIBERED.md#coefficients-and-the-three-models)
only uses vanishing of the genus coefficient. In particular Juhász
gives a free summand at the top, Euler characteristic gives even
rational rank and universal coefficients give the mod-two lower
bound from the rational one. If the rational rank were two,
[Li–Ye, v3, Theorems 1.3–1.4, Corollary 1.5, first claim of the
proof and Remark 2.1(1)](https://arxiv.org/pdf/2208.05382v3#page=2)
would give model (M1) for any minimal surface and maximal annulus
system. We use their stated comparison from rational Heegaard
Floer near fibering to instanton near fibering. The other models
have genus coefficient of absolute value two.

By [Scharlemann–Thompson, Theorem 1.4 and Proposition 3.1](https://www.e-periodica.ch/cntmng?pid=com-001%3A1989%3A64%3A%3A37#page=7)
the strict inequality of knot Euler characteristics gives
\(-3=\chi(C)-1\), and a minimal surface for \(P\) is a Hopf
plumbing on a maximal Euler characteristic surface \(F\) for the
specified resolution. Thus \(F\) is connected of genus one.
The arc joins different boundary circles. Either suture of the
cut-open exterior \(M_F\) represents a primitive nonzero class.
Indeed its parallel on \(F\) has surface framing
\(-\operatorname{lk}(C_1,C_2)=-1\), by pushing off the oriented
boundary sum. Linking with that parallel evaluates the suture
class to \(-1\).

We can therefore use [the product disk, two product annuli and
count of product bases](HOPF_PLUMBING.md#a-product-disk-and-two-annuli).
These steps use only the plumbing, primitivity, topology of \(F\)
and model (M1). They give \(M_F\) as a solid torus \(G\) joined
along four longitudinal annuli to products. The obligatory product
disk removes the Hopf summand and the two annuli separate its
suture collars. The count leaves two possibilities for the
product bases. Their external circles are \(C_1,C_2\).

## Two pairs of pants

One pair of pants \(Q\) is isolated, attached on three circles.
The other has both external circles. Take the middle surfaces of
the products. The three boundary circles of \(Q\) are parallel
on \(\partial G\), each of winding one up to sign. Their common
framing relative to the core \(J\) of \(G\) is zero, since
linking the oriented boundary sum with \(J\) gives zero and the
sum of three signs is odd.

In zero surgery on \(J\), cap \(Q\) with three disjoint meridian
disks. The resulting sphere is nonseparating since it meets the
filling core an odd number of times. Hence \(J\) is unknotted
by [Gabai's zero surgery theorem, as stated by Ni, §1](https://arxiv.org/pdf/2201.10613).
Capping the other pair of pants on its one attaching circle gives
an oriented annulus between the two components of \(C\) in the
same surgery. Its two exterior orientations are the boundary
orientations from \(F\) up to simultaneous reversal, since its
product meets both sutures with the same positive face.

This gives a smooth properly embedded annulus in the four-ball
with the original oriented boundary \(C\). Indeed remove a tubular
neighborhood of a standard disk for \(J\) in the ball. The boundary
of the exterior is zero surgery, as the disk normal framing is
zero and the new solid torus is the disk times a circle. It agrees
with the original boundary outside a small neighborhood of \(J\).
Push the annulus interior into this exterior and restore the disk
neighborhood. Attach the oriented saddle from \(C\) to \(P\) in
an outer collar. This gives a genus-one surface, contradicting
\(g_4(P)=2\).

## One and three attachments

Here a product annulus base joins \(C_1\), after relabeling, to
one of the four longitudinal sutures. A four-holed sphere \(Q\)
has exterior boundary \(C_2\) and three attaching circles.
Absorb the annular collar into \(G\). We first show that \(C_1\)
is an unknot. Then we compute the difference of the component
Conway coefficients.

### The surgery group

Fill \(C_1\) at its surface framing \(-1\), obtaining an integral
homology sphere \(Y\). Cap \(F\) at \(C_1\) to obtain a punctured
torus \(\widehat F\). Its cut-open exterior is \(M_F\) with a
two-handle along \(C_1\), since cutting the filling solid torus at
the capping disk leaves precisely this handle.

In \(M_F\), use basepoint on \(C_2\). The three attaching circles
of \(Q\) are edges between the two pieces \(Q\times I\) and \(G\)
in the associated graph of spaces. Label them \(1,2,3\) in
order around \(G\) starting after the annular collar. On one face
the annuli of \(G\) pair the collar with 1 and join 2 to 3.
On the other they pair the collar with 3 and join 1 to 2.
In van Kampen, the handle kills the core generator \(g\) of \(G\).
It thus kills all three hole loops of \(Q\), which freely generate
its group. What remains is the free group on two graph loops
\(x,y\), traversing edges \(1,2\) and \(2,3\) respectively, going
out by the first edge and back by the second. These form a free
basis by taking edge 2 as tree. Each capped face consists of
\(Q\) with one hole capped and its other two holes joined by an
annulus. Its image is therefore cyclic, generated by \(x\) on
one face and \(y\) on the other.

Gluing back along the two faces gives the exterior of \(C_2\) in
\(Y\). Its stable letter through the boundary collar is a meridian
of \(C_2\), killed in recovering \(Y\). Van Kampen applied to
the two generators of the punctured torus now gives
\[
             \pi_1(Y)=\langle x,y\mid x^a=y^b,\ x^c=y^d\rangle.
\]
Abelianization gives \(|ad-bc|=1\). Taking powers in the two
relations gives \(x^{ad-bc}=y^{ad-bc}=1\), so the group is trivial.
By [Kronheimer–Mrowka, Theorem 2](https://arxiv.org/pdf/math/0311489#page=2)
applied to the mirror for the surgery sign, \(C_1\) is an unknot.

### The extreme Alexander terms

Return to \(M_F\) before filling. Use variables \(X,Y\) for the
oriented meridians of \(C_1,C_2\), reusing \(Y\) now as a variable.
Every loop in \(M_F\) has total degree zero, by intersection
with \(F\). Orient \(g\) as the parallel of \(C_1\) on the face.
Its image in the link abelianization is \(X^{-1}Y\), by the
framing and linking numbers.

For either face choose as tree the edge paired with the collar.
Call the other edges \(b,c\), using the same letters for the
corresponding graph generators. Choose disjoint paths from the
basepoint to the three holes in \(Q\), apart from their common
start. The three hole loops become
\[
                   g,\quad bgb^{-1},\quad cgc^{-1}
\]
up to individual inversion, since the attaching annuli are
longitudinal. Eliminating the three hole generators shows that
\(\pi_1(M_F)\) is free on \(g,b,c\). The face group has a free
basis whose images are
\[
                    g,\quad bgb^{-1},\quad bg^k c^{-1}
\]
after orienting the first two loops. Indeed the last loop crosses
the joining annulus and returns along the chosen paths. The
annulus relation eliminates the third hole generator, and the
passage inside \(G\) allows the integer \(k\).

Let \(D_\pm\) be the abelianized Fox matrices of the two face
inclusions. In the displayed bases the first row is \((1,0,0)\),
the second has \(b\)-entry \(1-g\) and zero \(c\)-entry, and the
last \(c\)-entry is \(-bg^k c^{-1}\), with letters evaluated in
the abelianization. Thus
\[
                         \det D_\pm \doteq 1-X^{-1}Y ,
\]
where \(\doteq\) allows a signed Laurent monomial. Choices can
be made separately for the two determinants. A free basis change
has invertible evaluated Fox matrix by the chain rule with its
inverse change, hence unit determinant. These units have total
degree zero since all the paths defining the based loops lie in
\(M_F\).

For the link exterior itself take common bases, and the stable
letter \(m\) at \(C_2\) abelianizing to \(Y\). The presentation
has four generators and three relations
\(m i_+(u)m^{-1}=i_-(u)\) for the face basis, interchanging
labels if necessary. By [Ozsváth–Stipsicz–Szabó, *Grid Homology
for Knots and Links*, Theorem 11.5.3 and Lemma 11.5.7](https://web.math.princeton.edu/~petero/GridHomologyBook.pdf#page=206),
deleting the \(m\)-column gives
\[
                 (Y-1)\Delta_C(X,Y)\doteq\det(YD_+-D_-).
\]
The right side has extreme total degrees three and zero, with
nonzero coefficients up to monomials as computed above.
Consequently the width of \(\Delta_C\) in total degree is two.

Normalize by simultaneous inversion symmetry and value one at
\((1,1)\). This can be done with integral exponents. Indeed the
[Torres specializations, Suciu (10.5)](https://arxiv.org/pdf/1901.01419#page=28)
are the component polynomials up to units since linking is one.
Normalize both at once by powers of \(X,Y\) and the common sign.
The symmetry unit then restricts to one on both axes and hence
is one. Thus the polynomial is
\[
 \Delta_C(X,Y)=U(X,Y)+B(X/Y)+U(X^{-1},Y^{-1}),\qquad
 U(X,Y)=\epsilon(X/Y)^j(X-Y),
\]
with \(\epsilon=\pm1,\ j\in\mathbb Z\) and \(B(z)=B(z^{-1})\).
Here \(U\) is the degree-one part fixed by the top determinant.

On setting \(Y=1\), the two extreme parts contribute
\(\epsilon((j+1)^2-j^2)\) to the quadratic Conway coefficient.
On setting \(X=1\) they contribute
\(\epsilon(j^2-(1-j)^2)\). This uses
\(\Delta''(1)/2=a_2\) and the two terms in each inverse pair.
The middle parts agree. Hence
\[
                       a_2(C_1)-a_2(C_2)=2\epsilon.
\]
Together with the zero sum this forces \(a_2(C_1)=\epsilon\),
contradicting the unknot conclusion. This excludes the last
product configuration and proves the rank bound.

This is an internal written argument. The group calculation and
the two-variable calculation are both needed. The difference
of two alone is compatible with a zero sum.
