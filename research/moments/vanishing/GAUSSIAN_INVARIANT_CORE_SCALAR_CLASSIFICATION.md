# The scalar Gaussian criterion for every invariant core

Let \(Z,W\) be one Gaussian Witt pair, \(Y\) an independent ordinary
standard Gaussian, and \(S=ZW\). We use the functional
\[
  E[Z^iW^jY^l]=[i=j]\,i!\,E[Y^l].
\]
In particular \(S,Y\) have the moments of independent mean-one
exponential and standard normal variables. For a polynomial
\(P=P(S,Y)\) give \(S,Y\) degrees \(2,1\), respectively.
Let \(R\) be zero or a polynomial in \(Z,W,Y\) all of whose terms
have strictly positive \(Z\)-degree minus \(W\)-degree, or all
strictly negative. Set
\[
 \Phi[Q]=E[Qe^{t(P+R)}],\qquad f=\Phi[1],\qquad
 M=\sum_{Q\in K[Z,W,Y]} K[t]\Phi[Q].
\]

**Theorem IC (arbitrary parity).** Over every field \(K\) of
characteristic zero the following are equivalent.

1. \(f=p e^\psi\) for \(p\in K[t]\), \(\psi\in tK[t]\).
2. \(M\) is finitely generated over \(K[t]\).
3. \(P=c+bY\) for constants \(c,b\).

Then \(p=1,\ \psi=ct+b^2t^2/2,\ M=e^\psi K[t]\).
Polynomiality of \(f\), purity (\(f=1\)) and safety
(\(\Phi[Q]\) polynomial for every original marker) are equivalent.
They require exactly \(P=0\), and then
\(\deg_t\Phi[Q]\le\deg Q\). In particular a nonzero polynomial
in \(S,Y\) alone cannot have eventually vanishing moments.

**Theorem IG (growth of even moments).** For algebraic coefficients
in \(\mathbb C\), if \(P\) has weighted degree \(D\ge2\), then
\[
  0<\limsup_{n\to\infty}
     \left|\frac{E[P^{2n}]}{(3/2)_{Dn}}\right|^{1/n}<\infty .
                                                               \tag{1}
\]
Here \((a)_n\) denotes the rising factorial. Hence \(f\) cannot be
entire for \(D\ge2\), and has radius zero for \(D\ge3\).
For \(D\ge3\) and arbitrary characteristic-zero \(K\), \(f\) and
\(\Phi[P+R]=f'\) are independent over \(K(t)\).

This extends the [even and constant-plus-odd cases](GAUSSIAN_PARITY_INVARIANT_CORE_FINITE_IMAGES.md).
We use the polynomial path module in Long's
[binary Factorial argument](../../factorial/image-rigidity/sources/long-fc2.tex)
and the [Pakovich–Muzychuk theorem](https://arxiv.org/abs/0710.4085v2).
The previous radial expansion has integer radial decrements. In
mixed parity the first decrement can be a half. Here the original
angular kernel moves with an auxiliary parameter. Its coefficients
are assembled by repeated integration. This lets us keep the
moving critical points until after continuation. The proof of (1)
uses algebraicity. We descend polynomial identities separately.

## The exact transform

For now work over \(\mathbb C\) with algebraic data and \(R=0\).
Use \(S=r(1-x^2),\ Y=\sqrt{2r}\,x\), with \(r\) of Gamma shape
\(3/2\) and rate one and \(x\) uniform on \([-1,1]\), independent.
This follows by polar coordinates in three real dimensions.
Define the polynomial in \(q,\sqrt w,x\)
\[
 L(q,w,x)=q^{2D}
    P\left(\frac{w(1-x^2)}{q^2},\frac{\sqrt{2w}\,x}{q}\right)^2
    =\sum_{j=0}^{2D} q^j w^{D-j/2} A_j(x),\qquad A=A_0 .
\]
Each \(A_j(-x)=(-1)^j A_j(x)\). The leading polynomial \(A\)
is nonzero since radial scaling recovers the top form. Put
\[
 K(q,w)=\frac{\sqrt w}{2}\int_{-1}^1\frac{dx}{1-L(q,w,x)}
        =\sum_{j\ge0}q^{2j}K_{2j}(w).
\]
The integral after removal of \(\sqrt w\) is analytic near
\(q=w=0\) and even in \(q\), by the angular symmetry. Let \(J\)
denote integration in \(w\) from zero along the continuation path.
Then
\[
      \sum_{j\ge0} J^j K_{2j}(w)
       =\sqrt w \sum_{n\ge0}
          \frac{E[P^{2n}]}{(3/2)_{Dn}}w^{Dn}.                 \tag{2}
\]
Indeed in \(L^n\) a term of degree \(2j\) in \(q\) has radial
degree \(Dn-j\), and the odd terms integrate to zero. The
\(j\) primitives on \(w^{Dn-j+1/2}\) supply exactly
\(\Gamma(Dn-j+3/2)/\Gamma(Dn+3/2)\). This proves the coefficient
identity. The same ratios are at most one, so the normalized
moments are bounded by \(C^n\) by absolute coefficient sums on
the angular interval. This also proves the upper bound in (1).

Suppose the limsup is zero. Then the right side is a single-valued
entire function times \(\sqrt w\). Continue \(K\) jointly for small
\(q\) along a fixed finite path avoiding \(w=0\) after the start,
and then around a small positive circle centered at \(\sigma\ne0\)
of radius \(\delta<|\sigma|\). For \(q=\tau e^{i\theta}\) start
the circle at \(\sigma+\delta e^{2i\theta}\). On this lift,
\[
           \int_{\rm circle} e^{-(w-\sigma)/q^2}
                      K(q,w)\,dw=O(e^{-\delta/\tau^2}).        \tag{3}
\]
To see this, continue (2) termwise. The kernel
\((w-v)^{j-1}/(j-1)!\) of \(J^j\) gives normal convergence by
the exponential Cauchy bound for \(K_{2j}\). Integrate (2)
against the exponential around the circle. The right integral
is zero. Integrating by parts \(j\) times on the left gives
\(q^{2j}\) times the integral of \(K_{2j}\) plus endpoint terms.
With \(i\) primitives left, \(1\le i\le j\), these are bounded by
\[
 e^{-\delta/\tau^2}
        C^{j+1}\tau^{2(j-i+1)} L_*^{i-1}/(i-1)!
\]
for fixed \(C,L_*\). Summation gives (3), as in
[WL](GAUSSIAN_W_AFFINE_LOOP_OBSTRUCTION.md#from-the-actual-kernel-to-loops).
For changes in starting angle along a compact arc, append the
corresponding part of the circle to the incoming path. The path
lengths and Cauchy bounds are uniform, so (3) is locally uniform
in angle. We use only paths admitting this joint continuation.
In particular (3) also holds for differences of continued germs.

## Polynomial paths and transport of residues

Here is the algebraic input we use for any nonconstant angular
polynomial \(A\), of degree \(d\). In the target \(u\)-plane take
a finite embedded star centered at a regular \(b\), with leaves
at the distinct values among zero, the endpoint images and all
finite critical values. The inverse tree contains a unique simple
path \(\mu\) from \(-1\) to \(1\). For each leaf \(v\), orient
its arm towards \(b\), label the \(d\) sheets at \(b\), and let
\(n_v\) be the signed use of its lifts by \(\mu\). At each visited
center vertex the enter and exit signs cancel, so
\(\sum_v n_v=0\).

For \(d\ge2\) the rational span of all monodromy translates of
the \(n_v\) contains the top rational component \(U_d\). This is
[Pakovich–Muzychuk, Theorem 3.1 and Proposition 4.1](https://arxiv.org/abs/0710.4085v2)
in the exact signed-path form of
[Long, Proposition with label prop:path-module and Lemma lem:trace](../../factorial/image-rigidity/sources/long-fc2.tex).
The affine change of endpoints and the extra zero leaf are allowed.
The latter contributes no active edges if regular and distinct from
the endpoint images. Removing its vector always preserves the span
by the center identity. The representation statement is over
\(\mathbb Q\). In particular
\[
              \left(1/A'(x_i(u))\right)_{i=1}^d
                           \in U_d\otimes\mathbb C             \tag{4}
\]
for any regular inverse ordering obtained by transport. Indeed
the component is the simultaneous orthogonal complement of
the proper invariant periodic spaces. For each corresponding
decomposition \(A=P_1\circ Q_1\), the sum on a block
\(Q_1(x)=a\) is
\((1/P_1'(a))\sum_{Q_1(x)=a}1/Q_1'(x)=0\), by partial fractions
and \(\deg Q_1\ge2\). Thus every Puiseux coefficient of (4)
and its complex conjugate belong to the complexified path span.

Suppose first that \(A=A_0\) is nonconstant. At \(q=0\) the poles
of the angular integrand solve \(A(x)=u=w^{-D}\).
We detail the application of (3) to the residue vector, since a
restriction to a proper subgroup of monodromy here would change
the argument.

* Replace the initial interval by \(\mu\) for small \(q,w\).
  The integrand is regular in a bounded disk containing both paths
  and their deformation. For \(u\) off the star one may then keep
  \(\mu\) fixed. Along compact paths there, the denominator stays
  away from zero on \(\mu\) for all sufficiently small \(q\).
* At a regular interior point of an arm to \(v\ne0\), continue
  from infinity on the two sides of the arm. Both approaches exist
  since the complement of the star is connected. Pass to the same
  nearby regular parameter on the two determinations by detouring
  the angular contour around the crossing poles. At \(q=0\)
  each crossing is simple, and the same detours work for small
  \(q\). By the residue theorem the difference is, up to a common
  sign and \(2\pi i\), the sum with weights \(n_{v,i}\) of
  \[
       R_i(q,w)=\operatorname{Res}_{x=x_i(q,w)}
                    \frac{\sqrt w\,dx}{2(1-L(q,w,x))}.        \tag{5}
  \]
  The signs are the orientations of the lifted edges. Take the
  differences with the same determination of \(\sqrt w\), allowing
  a common sign correction to the original germ when necessary.
  The original integral is even in \(q\) and changes only by a sign
  under reversal of \(\sqrt w\).
* Continue these two contours to the desired regular base point
  along any chosen path avoiding zero, the endpoint images and the
  critical values in the \(u\)-plane. A finite chain of detours
  suffices, since the finite unperturbed poles along the compact
  path remain simple, bounded and separated from the endpoints.
  Equivalently transport the contour by an isotopy of these finitely
  many points in a large disk fixing the endpoints. Small \(q\)
  preserves the separation on each compact piece. Additional poles
  escaping to infinity stay outside this disk. Only the finite
  roots continued from \(q=0\) occur in (5).
* To attain a fixed terminal \(w\) and square root, lift the chosen
  paths **backwards** by \(u=w^{-D}\), with \(\sqrt w\) also
  continued backwards. Each starting value above large \(u\)
  is available from the initial germ at small \(w\), with either
  square root up to sign. This works separately for each side
  and for each extra monodromy loop. Thus all translates are
  available at the same terminal kernel, even when their winding
  numbers about zero differ.

It follows that the bound (3) applies to any fixed linear combination
of the transported residues with coefficient vector in
\(U_d\otimes\mathbb C\), in the corresponding sheet numbering.
Only finitely many paths are needed for a basis. For a varying
initial angle, continue the numbering along the small circle.

## Nonconstant angular top

### A nonzero critical value

Let \(\lambda\ne0\) be a critical value of \(A\). Choose
\(\sigma^{-D}=\lambda\) and a square root near \(\sigma\).
At a point \(c\) over \(\lambda\) the equation \(L=1\)
gives \(w=W(q,x)\) analytically near \((q,x)=(0,c)\),
because \(L_w=D/\sigma\) there. In particular
\(W(0,x)=A(x)^{-1/D}\) on this branch. Pull (5) back to \(x\).
The differential becomes
\[
           R_i(q,w)\,dw=\frac{\sqrt{W(q,x)}}{2L_w(q,W(q,x),x)}\,dx .
                                                               \tag{6}
\]
It is a unit times \(dx\) even at the moving critical points.

Let \(r\ge2\) be the largest local degree over \(\lambda\).
At each point \(c\) of this degree choose a coordinate \(z\) with
\(W(0,x)-\sigma=z^r\) and write \(x=c+a_c z+O(z^2)\).
All Taylor coefficients are algebraic by inversion of a unit
series. At \(w=\sigma+\delta\), label the local sheets by
\(z=\omega^j\delta^{1/r}\), \(\omega=e^{2\pi i/r}\).
The coefficient vector of \((w-\sigma)^{1/r-1}\) in
\((dx_i/dw)_i\) has entries \(a_c\omega^j/r\) in these clusters
and zero elsewhere. Since \(dx_i/dw=(-D w^{-D-1})/A'(x_i)\),
(4) applies. In (6) the leading amplitudes in \(z\) are
\[
                  h_c=\frac{\sigma\sqrt\sigma}{2D}a_c .
\]
Thus we can use **exactly** the weights \(\overline{h_c}\omega^{-j}\)
in (3), zero on all smaller clusters. This choice uses the unweighted
angular law.

On the lifted circle starting at
\(\sigma+\delta e^{2i\theta}\), the two ends of each such lift
are \(O(q)\) from successive radial endpoints
\(z_j=\omega^j\delta^{1/r}e^{2i\theta/r}\). This follows by regular
inversion along the circle at \(q=0\) and continuation for small
\(q\). Moving back the endpoints costs \(O(e^{-\delta/(2\tau^2)})\).
Within each spatial disk (6) and the exponential are holomorphic,
so the path can then pass through zero along the two rays. The
phase in \(z\) is
\[
              W(q,x(z))-\sigma=z^r+qB_c(z)+q^2 C_c(q,z).
\]
Thus the weighted sum is the sum of adjacent differences in
[Lemma MR](GAUSSIAN_WEIGHTED_RADIAL_CONTOURS.md#the-weighted-rays),
up to exponentially small errors. Local uniformity in angle
follows by the same compact lifts. The bound (3) contradicts MR.
This rules out every nonzero critical value.

### A regular endpoint value

All finite critical values being zero forces \(A=a(x-c)^d\).
Indeed if there are \(k\) distinct roots their multiplicities
account for only \(d-k\) zeros of the derivative, counted with
multiplicity. Here \(A\) is even and nonconstant, so \(c=0\),
\(d\) is even and \(A(1)=A(-1)=a\ne0\). Both endpoints are
regular. Take \(\sigma^{-D}=a\). Choose an incoming route to
the small circle using the exterior of the star. Other sheets at
this value are regular and can be avoided by a fixed contour
in the interior of the angular path.

For each endpoint \(p=\pm1\), let \(w_p(q)\) solve
\(L(q,w,p)=1\) near \(\sigma\). There is a holomorphic simple
pole \(x_p(q,w)\) meeting the endpoint at \(w_p(q)\).
The local angular primitive of its simple fraction gives, up to a
holomorphic term, the contribution
\[
              p R_p(q,w)\log(w-w_p(q))
\]
to \(K\), where \(R_p\) is (5). Indeed \(p-x_p(q,w)\) has
a simple zero there, and the two endpoints have opposite
integration signs. Any added turn around a regular pole contributes
a holomorphic residue on this disk. At the center
\[
       p R_p(0,\sigma)=-\frac{\sqrt\sigma}{2d}\ne0
\]
is the same for both endpoints. These statements can also be
seen by subtracting the two simple fractions on the whole
interval, where at \(q=0,w=\sigma\) there are no other poles.

Cut from each \(w_p(q)\) to the starting point
\(w_*=\sigma+\delta e^{2i\theta}\). Deforming the loop onto the
two logarithmic jumps gives, up to a common nonzero factor, the
sum of the integrals of
\(e^{-(w-\sigma)/q^2}pR_p(q,w)\,dw\) from \(w_p(q)\) to \(w_*\).
This computation is linear in the two logarithms even if the
cuts coincide. Write
\[
 w_p(q)=\sigma+b_p q+c_p q^2+O(q^3).
\]
The integrals have the expansions
\[
         q^2 e^{-b_p/q-c_p}
                    \bigl(-\sqrt\sigma/(2d)+o(1)\bigr).
\]
For example integrate from \(w_p(q)\) parallel to \(q^2\)
for length \(\delta/2\), using \(w=w_p(q)+q^2 s\), and join
to \(w_*\) in the region of exponential decay. If the \(b_p\)
differ choose an angle separating their real exponential rates.
Otherwise \(e^{-c_1}+e^{-c_{-1}}\ne0\) by Lindemann–Weierstrass
and algebraicity. Either conclusion contradicts (3).
This completes the proof for nonconstant \(A\).

## Constant angular top

Now \(A=a\ne0\). Fix \(\sigma^{-D}=a\) and a small disk around
\(\sigma\) excluding all other such points and zero. The initial
integral continues to its circle along a path avoiding all these
points, with the original interval fixed for small \(q\). Inside
the disk there is for every \(x\in[-1,1]\) exactly one root
\(W(q,x)\) of \(L=1\) near \(\sigma\), by uniform simple inversion.
Interchanging the circle integral in (3) with the interval gives
up to a fixed nonzero constant
\[
 I(q)=\int_{-1}^1 e^{-(W(q,x)-\sigma)/q^2}
                   \frac{\sqrt{W(q,x)}}{2L_w(q,W(q,x),x)}\,dx .
                                                               \tag{7}
\]
This is holomorphic on a punctured parameter disk and independent
of the starting angle. The incoming path can be fixed apart from
an arc of bounded length on the circle. The uniform estimate (3)
therefore gives \(I\equiv0\) by Cauchy's formula.

Write \(W(q,x)=\sigma+qB(x)+q^2 C(q,x)\) and
\[
                H(q,x)=e^{-C(q,x)}
                           \frac{\sqrt W}{2L_w(q,W,x)} .
\]
The Taylor coefficients of \(W\) in \(q\) are polynomials in \(x\)
over the algebraic numbers since the initial derivative is the
constant \(D/\sigma\). The functions are jointly analytic on
any fixed compact spatial disk for sufficiently small \(q\).
In particular \(H(0,x)=\sigma\sqrt\sigma\,e^{-C(0,x)}/(2D)\).

If \(B\) is constant, remove \(e^{-B/q}\) from (7) and take the
limit. A nonzero constant times the integral of
\(e^{-C(0,x)}\,dx\) would vanish. The constant exponent case is
immediate. Otherwise apply the single-integral corollary
\(\mathrm{cor:single}\) of
[Long–Le Blanc, EIT I](../../factorial/image-rigidity/sources/long-eit-pinned.tex).
The exponent is polynomial over \(\overline{\mathbb Q}\),
the endpoints are distinct and algebraic, the parameter is 1,
and the differential is unweighted.

If \(B\) is linear nonconstant, choose a ray making \(B'/q\)
positive real. The endpoint \(-1\) contributes
\(e^{-B(-1)/q}(q/B')(H(0,-1)+o(1))\) by linear substitution
and dominated convergence, again impossible.

### A second transform for nonconstant \(B\) of degree at least two

Set
\[
       N(q,s)=\int_{-1}^1\frac{H(q,x)}{s-B(x)}\,dx
               =\sum_{m\ge0} N_m(s)q^m .
\]
On a sufficiently large circle the identity \(I(q)=0\) gives
\(\oint e^{-s/q}N(q,s)\,ds=0\) by residues. Enclose the finite
critical values, endpoint images and the image of the interval
in this circle. As in the
[closed-contour calculation (2)–(3) of WC](GAUSSIAN_W_SQUARE_SCALAR_REDUCTION.md#a-closed-contour-and-a-simple-pole)
with \(p=1\), the function
\[
                    \mathcal B=\sum_{m\ge0}J^m N_m
\]
extends holomorphically inside the circle, now taking primitives
from a fixed point on the circle. This part of that calculation
requires only joint analyticity on its annulus. More explicitly,
multiplying the zero integral by \(e^{z/q}\) and extracting each
positive power of \(q\) kills every jump of the summed primitives
and their boundary terms. Integrating \(\mathcal B\) against
\(s^k\) by parts then gives \(k!(-1)^k\) times the coefficient of
\(q^{-k}\) in the zero integral for all \(k\ge0\). Thus every
negative Laurent coefficient vanishes.

Use the same star argument now for \(B\) in the \(s\)-plane,
with all leaves available. Its star and inverse path can first
be chosen and then the large circle enlarged to contain the star
and the image of an angular deformation disk. The two continued
\(N\) germs differ across each arm by the corresponding signed
sum of \(H(q,x_i(s))/B'(x_i(s))\) times a common nonzero constant,
where \(B(x_i)=s\). The continuation paths and any prescribed
monodromy can be taken inside the large circle. No root moves
with \(q\) here.

At any finite critical value \(\lambda\), continue along a path
ending in a straight segment to that value. On each determination
the sum of the terms \(m\ge1\) in \(\mathcal B\) remains bounded
there. To justify this even at an endpoint image, enclose the
interval and all inverse points over a small target disk in a
large spatial disk. Subtract the simple fractions of
\(H(q,x)/(s-B(x))\) at all inverse points. The remainder on the
interval is uniformly bounded and analytic in \(q\) by the
Cauchy integral on the spatial boundary. Each integrated simple
fraction is a difference of logarithms, with any continued
integer turns fixed on the final segment. The residue at a point
of local degree \(b\) is bounded by a constant times
\(|s-\lambda|^{1/b-1}\). The logarithms cost at most
\(O(1+|\log|s-\lambda||)\) by the inverse Puiseux expansions.
These bounds are integrable and uniform for small \(q\). Thus
\(N_m\) satisfies the same bound times \(C^{m+1}\) by Cauchy's
estimate, and the repeated integral kernel supplies the factorial
for the remaining sum.

Since \(\mathcal B\) is holomorphic, the jump of \(N_0\) must
therefore be bounded on all transported combinations. Take
\(r\ge2\) maximal over \(\lambda\) and let \(\beta_i\) be the
coefficient of \((s-\lambda)^{1/r-1}\) in \(1/B'(x_i(s))\).
The vector is algebraic and nonzero. Its conjugate belongs to
the complex path span by (4). The coefficient of this negative
power in the corresponding jump yields
\[
                \sum_{\beta_i\ne0}|\beta_i|^2
                         e^{-C(0,x_i(\lambda))}=0 .
\]
All exponents are algebraic. Grouping equal ones now contradicts
Lindemann–Weierstrass. A critical value exists by the degree
hypothesis. This rules out (7) and finishes (1).

## From growth to the actual scalar and marked images

For algebraic data, let \(a_n=[t^n]f\). Then the normalized
moments in (1) are
\[
             \frac{(2n)!}{(3/2)_{Dn}}a_{2n}.
\]
For \(D\ge2\) the factorial ratio is bounded by one, and for
\(D\ge3\) its \(n\)-th root tends to zero by the extra
\((D-2)n\) factors. Thus an entire \(f\) for \(D\ge2\), or
convergence in a positive disk for \(D\ge3\), contradicts (1).

Over arbitrary \(K\), a scalar identity in IC with \(D\ge2\)
specializes to algebraic coefficients in \(\mathbb C\). Take
the finitely generated rational coefficient algebra of \(P,p,\psi\)
with one nonzero top coefficient inverted. At a maximal ideal
the residue field is a number field by Zariski's lemma. Each
power-series coefficient equality is polynomial over \(\mathbb Q\)
in these data, so all persist under the same specialization.
The resulting unit would be entire. Likewise for \(D\ge3\)
a dependence gives \(A(t) f'=B(t) f\) with \(A\ne0\).
Include these coefficients and preserve a nonzero coefficient of
\(A\) in the specialization. The specialized logarithmic derivative
is rational and regular at zero since the formal series is a unit.
It would yield a convergent germ. This proves the claimed independence.
The radius assertions have only been made for algebraic coefficients.

Angular balance gives \(f=E[e^{tP}]\) for all the allowed \(R\).
The [finite actual-image theorem, §7](GAUSSIAN_AMPLITUDE_IDEALS_AND_WEIGHT_INVARIANCE.md#7-every-finite-actual-image-and-its-original-fixed-marker-image)
gives \(2\Rightarrow1\) in IC. We just proved \(1\Rightarrow3\).
For \(3\Rightarrow2\), multiplication by a fixed original
marker \(Q\) permits only finitely many powers of \(R\) by angular
weight, as in [the exact angular identities (A4)](GAUSSIAN_ANGULAR_CORE_FULL_IMAGE_INVARIANCE.md#2-two-finite-identities-prove-actual-equality).
Each such coefficient is a polynomial times \(e^{ct+b^2t^2/2}\)
by the shift \(Y\mapsto Y+bt\). The unit itself is this exponential,
giving equality of modules. If also \(f=p e^\psi\), comparing
logarithmic derivatives gives \(p=1\) and the displayed \(\psi\).
A polynomial vacuum requires \(c=b=0\). Conversely, with zero
core only powers of the strict remainder can occur. If its least
absolute weight is \(\gamma>0\), they stop at
\(\lfloor\deg Q/\gamma\rfloor\), and for \(R=0\) the period is
constant. This proves IC including safety.

## Consequences for open cases and support

**Corollary IR (radial coefficients).** For \(A(Y)S^2+H(Y)S+G(Y)\)
the scalar identity of IC holds exactly when \(A=H=0\) and
\(\deg G\le1\), allowing zero. In particular **every** nonzero
\(A\) excludes **every** polynomial exponent, including higher
multiplicities with arbitrary boundary \(G\). For the invariant
sextic family \(Y+aS^3+S^2 A_2(Y)+S H_4(Y)\) with \(a\ne0\),
no such identity or finite actual image exists. The same holds
after replacing \(Y\) there by any affine boundary \(c+bY\).
In both excluded families \(f,f'\) are independent whenever
the weighted degree is at least three. These are direct
applications of IC and IG. They need no uniform relative Airy
frame, and do not supply one. The [single-fibre estimates](GAUSSIAN_RADIAL_FROBENIUS_AND_CUBIC_FIBRES.md#4-uniform-descent-within-each-polynomial-fibre) retain their separate scope.

**Corollary IS (support and recompositions).** A pure phase with
weakly one-sided angular support has zero neutral part, in any
degree and for any number of terms. In particular a nonzero
neutral polynomial cannot be a pure unsafe three- or four-term
example, and any ternary circular failure must use both signs.
This leaves the [mixed-sign maximizing ties](../../foundations/extended-geometry/GAUSSIAN_BALANCED_SUPPORT_RESTRICTIONS.md#consequences-for-four-terms-in-arbitrary-degree)
in the four-term problem. A vacuum \(1-t\) is likewise impossible
with weakly one-sided support. Combining this with
[WT](GAUSSIAN_W_SQUARE_SCALAR_REDUCTION.md#the-full-quadratic-family)
excludes that vacuum also in the constant-\(a\) quadratic-\(W\)
family and its reflection, regardless of angular signs.
The general canonical Wick-power detection problem for such
a vacuum remains open.

For every \(g\in K[T]\), \(g(P+R)\) has invariant part \(g(P)\)
and the remaining terms, if any, have the same strict sign.
Hence it is safe or pure exactly when \(g(P)=0\), and its actual
image is finite exactly when \(g(P)\) is affine in \(Y\) alone.
In particular, for a nonzero core and every integer \(k\ge1\)
the moments with exponents \(kn\) cannot vanish for all sufficiently
large \(n\). Otherwise the vacuum of \((P+R)^k\) would be
polynomial, forcing \(P^k=0\).

For each fixed finite set of distinct core monomials with
independent coefficients, even the ideal of moments of orders
\(kn,\ n\ge N\), for fixed \(k,N\ge1\), has radical the
coefficient maximal ideal. Indeed the preceding conclusion
applies over the algebraic closure, and the zero core satisfies
all equations. Use the Nullstellensatz and contract back to the
ground field. Thus the quotient is finite-dimensional and the
coefficient maximal ideal is nilpotent there. This provides no
numerical nilpotence index or least moment prefix.

## Finite normalization control

For (2), put \(m=Dn\). Here is a stand-alone check of the
angular coefficient and successive primitives for every even
monomial \(S^iY^{2l}\) with \(i+l\le m\le48\). Odd powers of
\(Y\) integrate to zero by symmetry. Running the block directly
with Python 3.12.3 gives 20825 exact equalities. This finite
range tests the normalization only.

```python
from fractions import Fraction as F
from math import comb, factorial
gamma = [F(1)]
for j in range(48):
    gamma.append(gamma[-1] * F(2*j + 3, 2))
count = 0
for i in range(49):
    for l in range(49-i):
        angular = 2**l * sum(F((-1)**k * comb(i,k), 2*(k+l)+1)
                             for k in range(i+1))
        wick = F(factorial(i)*factorial(2*l), 2**l*factorial(l))
        integrated = angular
        for m in range(i+l, 49):
            assert integrated == wick/gamma[m]
            integrated /= F(2*m + 3, 2)
            count += 1
print(count)
```

These are internal written arguments. The analytic continuation,
the simultaneous weighting of critical points and the arithmetic
inputs need independent mathematical review. In particular the
[existing source audit](../../factorial/image-rigidity/LONG_EIT_AND_FC2_AUDIT.tex)
of the pinned Long and Long–Le Blanc manuscripts retains its
original review limits. No bounded experiment or earlier receipt
certifies this mixed-parity extension.
