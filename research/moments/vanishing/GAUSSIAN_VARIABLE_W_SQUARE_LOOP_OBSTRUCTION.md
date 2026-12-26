# A scalar obstruction for a variable quadratic coefficient of \(W\)

Use the [Gaussian convention and loop lemma WL](GAUSSIAN_W_AFFINE_LOOP_OBSTRUCTION.md).
Consider the original unit \(f(t)=E e^{tP}\) with
\[
 P=\ell(Z)W^2+W(h(Z)+c(Z)Y)+aY^2+u(Z)Y+k(Z)
\]
where \(a\) is constant. This is the architecture of the
[finite image table](GAUSSIAN_QUADRATIC_W_FINITE_IMAGE_CLASSIFICATION.md).
We seek information from the single scalar \(f\).

**Theorem WQ (two regimes for the quadratic coefficient).** Suppose
\(\deg\ell\ge3\). In either of the following regimes \(f,f'\) are
independent over \(K(t)\) in characteristic zero, so in particular
\(P\) cannot be pure.

* The order of \(\ell\) at zero is zero or one.
* The order of \(\ell\) at zero is \(m\ge3\) and \(c(0)\ne0\).

For complex algebraic coefficients \(f\) has radius zero in both
regimes. There are no restrictions at nonzero common roots and
no moving-source condition. The first regime includes the entire
[simple unclean origin](GAUSSIAN_AFFINE_ISOTROPIC_CHART.md#the-actual-kernel-at-an-unclean-simple-origin)
in these degrees, including \(c(0)=h(0)=0\).

## A residue kernel retaining both roots

Use \(d,B,D\) from (1) of the affine note. Put
\(L(t,z)=\ell(z)+t c(z)^2/(2d)\). Define near \((t,y)=(0,0)\)
\[
 R(t,y)=\frac1{2\pi i}\int_{|z|=\eta}
 \frac{D(t,z)}{\sqrt d}
 \frac{z-B(t,z)}{(z-B(t,z))^2-4yL(t,z)}\,dz ,
 \tag{1}
\]
with a small fixed circle. Then
\[
                   f(t)=E_S R(t,tS^2/2).                    \tag{2}
\]
Indeed the completed \(W^2\) coefficient is \(tL\). The coefficient
of \(y^j\) in (1) has factor \(4^j L^j/(z-B)^{2j+1}\).
Multiplication by \(t^j(2j-1)!!/2^j\) gives the Wick residue with
factor \(t^j(2j)!/j!\), as in
[the circular expansion (FR2)](GAUSSIAN_AFFINE_ISOTROPIC_CHART.md#an-exact-wick-residue-identity).
The identity holds coefficientwise also when the denominator and
numerator share a root.

In the first regime use \(t=q^2\) and \(K(q,x)=R(q^2,x^2/2)\)
in WL with \(\nu=1\). Its integrand \(A\) is \(R(q^2,y)/\sqrt y\).
At \(t=0\) the denominator equation is \(z^2=4y\ell(z)\).
For small nonzero \(y\) the two roots near zero are simple.
When \(\ell(0)=0\) one of them is identically zero at \(t=0\)
and is included in the continuation even if its residue vanishes.
The other roots in the discussion below lie on the rational cover
\[
                         y=F(z)=z^2/(4\ell(z))
\]
after cancellation. On each regular inverse sheet of this cover the
unperturbed residue equals \(y z'(y)/z(y)\). This follows by
differentiating the equation, or directly from (1). Near any
nonzero finite point of the cover where \(\ell\ne0\) the perturbed
sheet contributions to \(R/\sqrt y\), pulled back in \(z\), have form
\[
 \frac{D(t,z)}{\sqrt d}\frac{z-B(t,z)}{4\sqrt y\,L(t,z)}\,dz,
 \qquad y=F_t(z)=\frac{(z-B(t,z))^2}{4L(t,z)} .              \tag{3}
\]
In particular the amplitude at a nonzero critical point is a unit.

Let \(N\) be the degree of the reduced cover. It is
\(\deg\ell\) or \(\deg\ell-1\), respectively. The zeros are zero
and infinity of orders \(j, N-j\), where \(j=2\) or \(1\).
There is a critical point with finite nonzero value. In fact for
\(F=z^j/(4M)\) the polynomial \(j M-zM'\) has degree \(N>j\),
is nonzero at zero, and loses exactly \(b-1\) zeros at each root
of \(M\) of multiplicity \(b\). Continue along arbitrary paths
avoiding zero, infinity and the critical values, beginning at small
nonzero \(y\). Any such compact path admits the needed joint
continuation for small parameter by the implicit function theorem.

## Detecting a nonzero leading coefficient

Fix a nonzero finite critical value \(\sigma\), and let \(r\) be the
largest local degree over it. At a base point \(\sigma+\delta\)
label the sheets by continuation and define \(\lambda_i\) to be the
coefficient of \((y-\sigma)^{1/r-1}\) in sheet \(i\)'s unperturbed
residue divided by \(\sqrt y\), on approach from the right.
The entries at each point of degree \(r\) are the \(r\) distinct
multiples by \(r\)-th roots of unity of a nonzero number. All
other entries are zero.

If the original series converged, every accessible selection of
sheets near this circle would satisfy
\[
                 \sum_i \lambda_i e^{-\partial_t F_t(z_i)|_{t=0}}
                   =0 ,                                     \tag{4}
\]
where only entries at points \(z_i\) of local degree \(r\) enter.
To verify (4) take \(t=q^2>0\). Near each point of degree \(b\)
choose \(w\) with \(F-\sigma=w^b\). The lifts of a small circle
join adjacent endpoints in the \(w\)-plane up to \(O(t)\).
As in the affine proof, endpoint changes cost
\(O(e^{-\delta/(2t)})\), and we can integrate on the incoming
and outgoing radial intervals. The perturbed exponential equals
\[
 e^{-w^b/t}\exp\left(-\partial_t F_t(z)|_{t=0}+O(t)\right).
\]
Scaling by \(t^{1/b}\) and applying dominated convergence shows
that degrees \(b<r\) contribute \(o(t^{1/r})\), with regular
sheets giving zero on the loop. For \(b=r\) the common factor on
the limiting coefficient is
\((e^{2\pi i/r}-1)\Gamma(1/r)t^{1/r}\), since the outgoing branch
has precisely that root-of-unity multiplier relative to the incoming
one. The simple fixed root at zero, when present, stays regular
near this disk. Now (2) of WL gives (4).

All the \(\lambda_i\) and exponents in (4) are algebraic for
algebraic data. By Lindemann–Weierstrass, grouping equal exponents
forces
\[
                         \sum_i\lambda_i=0                  \tag{5}
\]
for each accessible selection. When \(j=1\), a single sheet of the
reduced connected cover can reach any entry, accompanied only by
the regular root zero. This contradicts (5).

### The pair of sheets when \(\ell(0)\ne0\)

Make a graph on the \(N\) sheets with edges the monodromy translates
of the original pair. It is vertex-transitive. If disconnected, the
component containing the original pair consists of just those two
vertices. Indeed a loop about zero preserves the pair and is transitive
on the remaining \(N-2\) sheets. Thus the graph is a matching.
Interchanging partners gives a deck involution, since it commutes
with monodromy. It extends over the punctures by local power maps.
It fixes zero, hence also the other zero at infinity. It is therefore
\(z\mapsto-z\). On partnered sheets \(y z'/z\) is identical, and an
edge with nonzero coefficient contradicts (5).

For a connected graph (5) forces all entries to be a single nonzero
value up to sign, opposite across every edge. Thus every point over
\(\sigma\) has degree two and \(r=2\). Consequently
\(\ell(z)-z^2/(4\sigma)=A(z)^2\) for a polynomial with \(N/2\)
distinct nonzero roots \(\alpha\), since the left side has degree
\(N\) and only double roots. Here \(N/2\ge2\).
The two signs of
\[
                  A(z)/z=\pm\sqrt{1/(4y)-1/(4\sigma)}
\]
are opposite on every edge, since they are opposite on the two
small roots near zero and remain so under continuation. At each
\(\alpha\), the derivative of \(A(z)/z\) is \(A'(\alpha)/\alpha\).
Thus the entries of the vector \(\lambda_i\) are one common nonzero
factor times the indicated signs divided by \(A'(\alpha)\).
Using (5) and connectedness now makes \(A'(\alpha)\) constant
over all the roots. A polynomial of degree strictly below \(\deg A\)
taking a common value at all these distinct roots is constant,
impossible here. This finishes the first regime.

## High multiplicity at zero with \(c(0)\ne0\)

Let \(m\ge3\) and \(\ell(z)=z^m L_0(z)\), \(L_0(0)\ne0\). Set
\(t=q^m,\ z=q v\) and form the kernel (1) in \(v\) with
\[
 B_*=B(q^m,qv)/q,\quad
 L_*=v^m L_0(qv)+c(qv)^2/(2d),\quad D_*=D(q^m,qv).
\]
All are analytic at \(q=0\). Call the kernel \(R_*(q,y)\).
Then \(f(q^m)=E_S R_*(q,q^{2m-2}S^2/2)\). Indeed in the \(j\)-th
coefficient of (1) the substitution changes \(L^j\,dz/(z-B)^{2j+1}\)
by a factor \(q^{(m-2)j}\) times the scaled expression, to which
\(t^j=q^{mj}\) is applied. This residue calculation can be done
termwise by expanding in \(B/z\), whose scaled series has positive
\(q\)-order. Use WL with \(\nu=m-1\).

At \(q=0\) the cover is
\[
                y=\frac{v^2}{4(A v^m+C)},\qquad
                   A=L_0(0),\quad C=c(0)^2/2 .
\]
The graph proof for \(j=2\) supplies a critical value and an accessible
pair whose unperturbed leading coefficients have nonzero sum.
All finite nonzero critical points are simple since they satisfy
\((m-2)A v^m=2C\). Hence their critical values \(\sigma_i(q)\)
continue analytically, individually at each point. We explain why
a nonzero sum still suffices despite the higher time power.

On the lifted loop use a local square coordinate depending analytically
on \(q\), with \(F_q-\sigma_i(q)=w^2\), for the scaled map. For a fixed
ray of \(q\) start the loop at \(\sigma+\delta e^{2\nu i\theta}\).
The two ends differ from the reference radial endpoints by \(O(q)\),
so the changes again have exponentially small cost at scale
\(\tau^{-2\nu}\). The Gaussian integral along the two rays gives
a common nonzero factor times
\[
 q^\nu\exp\left(-\frac{\sigma_i(q)-\sigma}{q^{2\nu}}\right)
                   \big(\lambda_i+o(1)\big) .
\]
Indeed the coordinate, differential and endpoints at zero are the
same ones as in the derivation of (4), rotated on both lifts by
\(e^{i\nu\theta}\). Use a small interval of ray angles about zero
and transport the pair continuously. There are at most two nonzero
terms. If their negative Laurent parts in the exponential differ,
choose an angle with nonzero real part for the highest differing
pole, giving strict dominance. Otherwise factor out the common
negative part. The constants in the exponents are algebraic by
implicit inversion. Lindemann–Weierstrass and the nonzero sum of
the \(\lambda_i\) exclude cancellation. The resulting size contradicts
WL because the exponents have pole order strictly below \(2\nu\).

The specialization proof in [WD](GAUSSIAN_W_AFFINE_LOOP_OBSTRUCTION.md#descent-and-the-classification)
now gives rank at least two in both regimes over \(K\), preserving
the stated degree and nonzero jets under specialization. A scalar
\(p e^\psi\) would have rational logarithmic derivative, so even
this more general scalar identity is impossible.

## Angular reduction and remaining scope

**Corollary WJ (common origin).** If \(h(0)=c(0)=0\) and
\(\deg\ell\ge3\), purity and safety are equivalent. Both require
exactly
\[
 a=u(0)=k(0)=0,\qquad z^3\mid\ell,\quad z^2\mid h,\quad z^2\mid c.
\]

For order zero or one apply WQ. For order at least two,
the [zero-weight part](GAUSSIAN_QUADRATIC_W_MIXED_FINITE_IMAGES.md#6-the-common-origin-angular-core-and-all-marker-sufficiency)
with \(S=ZW\) is
\[
         [z^2]\ell\cdot S^2+h'(0)S+c'(0)SY+aY^2+u(0)Y+k(0),
\]
where the first coefficient is taken in \(\ell(z)\) alone.
The [radial scalar criterion](GAUSSIAN_RADIAL_ONE_SIDED_FINITE_IMAGES.md)
applies because all other terms have strictly positive angular
weight. It forces the displayed conditions. Conversely positive
weight gives the cutoff \(\deg_t\Phi[Q]\le\deg Q\).

The [scalar reduction WS](GAUSSIAN_W_SQUARE_SCALAR_REDUCTION.md)
completes the cases beyond WQ and WJ in degree at least three,
including an origin of order two and a higher order displaced
root with \(c(0)=0,\ h(0)\ne0\). It also treats
\(\ell=A Z^2,\ A\ne0\). WQ and WJ here use only their own
hypotheses. This is an internal written argument.
