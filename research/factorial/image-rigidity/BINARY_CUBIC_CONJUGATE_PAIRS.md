# Conjugate pairs in the binary cubic three-moment problem

Put \(f=(x+y)^3+(x+y)(ax+by)\) and
\(\Lambda(x^iy^j)=i!j!\). Call \((a,b)\in\mathbb C^2\) a solution
at \(N\ge2\) if \(\Lambda(f^m)=0\) for \(m=N-1,N,N+1\).

**Theorem 22 (Bounded exceptions to conjugacy).**
The number of distinct ordered solutions with \(b\ne\bar a\) at any
one \(N\) is bounded by an absolute constant. Consequently, for all
sufficiently large \(N\), every solution has the following properties.

* \(K=\mathbb Q(a,b)=\mathbb Q(a)=\mathbb Q(b)\). It has an involution
  interchanging the nodes. Its fixed field is \(\mathbb Q(a+b,ab)\).
* All but a bounded number of embeddings of \(K\) into \(\mathbb C\)
  send the nodes to a nonreal conjugate pair. In particular at least one
  such embedding exists. The field degree is even.
* For \(\alpha=a/b\), the index \([K:\mathbb Q(\alpha)]\) is
  bounded by an absolute constant, and along any growing sequence
  \(\liminf h(\alpha)\ge\frac14\log(9/8)\) for the absolute
  logarithmic height. In particular \(\alpha\) cannot be an
  algebraic integer.
* To exclude solutions at all sufficiently large orders it suffices to
  exclude pairs \(b=\bar a\), \(\operatorname{Im}a>0\), at those orders.

The bound and the threshold here are not numerical. This is a reduction,
leaving an actual real two-variable problem. The [group fibre theorem](FLAT_TOP_LINEAR_FORMS.md#how-many-values-can-be-prescribed)
already gives pairs of consecutive zeros at every start. For example
\(a,b=-4\pm i\sqrt{30}\) have sum \(-8\) and product \(46\).
The first two moments are \(24+3(-8)=0\) and
\(5040+720(-8)+40(64-46)=0\).

The argument compares two exponential terms at the same order. Their
moduli give two local real coordinates along most of the zero arc.
Equal values at two nearby points then force conjugacy or coincidence.
There are two difficulties. One term can be much smaller than the other,
and at an endpoint the two exponents merge. The change of the transfer
ratio over one more order controls the first difficulty. In the second
we compare the **indices** of the Airy zeros selected by the two nodes.

## Elimination without dividing by the polynomial

Use the [exact rows and Theorem 8](FLAT_TOP_LINEAR_FORMS.md#where-a-cubic-triple-would-have-to-lie).
Writing \(n=N\), put
\[
 Z_n(w)=\sum_{j=0}^n\binom nj(2n)_j w^{n-j},\quad
 U(z)=n^{-n} Z_n(nz),\quad V(z)=n^{-n-1}Z_{n+1}(nz),\quad
 W(z)=n^{-n-2} Z_{n+2}(nz).
\]
Here \((s)_j\) is rising. The solution condition equates the three
values at \(z=a/n,\ w=b/n\), with derivatives zero for a repeated
node. Use \(u\) for an unscaled argument. Direct simplification of the
transfer in Theorem 8 gives
\[
 T_n(u)=\frac1{2n(2n+1)}
 \begin{pmatrix}
 n(3n+1)(9n+u+6)& u b_n(u)\\
 -n(n+1)(u-9n-3)&u(n+1)(u-3n-1)
 \end{pmatrix},
 \qquad b_n(u)=(n+1)u-(3n+1)(3n+2).
\]
This matrix acts on \((Z_n,Z_n')^t\) without the factor \(1/n\)
used in Theorem 8. Its determinant is \(u^3(n+1)/(2n(2n+1))\).
A repeated node would require both \(Z_n'=0\) and \(u=9n+3\),
impossible by positivity of the derivative there. Here \(Z_n\)
has simple roots by its differential equation and nonzero constant.

Let \((A,B)\) be the top row of \(T_n(nz)/n\), let \(D\) denote
its bottom right entry, and let \((A_+,B_+)\) be the top row of
\(T_{n+1}(nz)/n\). Then \(V=AU+BU'/n\) and
\[
 BW=(BA_++B_+D)V-B_+\det(T_n(nz)/n)U.                         \tag{1}
\]
Where \(B\ne0\) write this as \(W=C_n V-E_n U\). Thus the common
values satisfy
\[
 [z,w]C_n\ V=[z,w]E_n\ U.                                     \tag{2}
\]
These are divided differences. Locally away from \(0,9\) we have
analytic expansions in \(1/n\), with limits
\[
 A_0=(3z+27)/4,\quad B_0=z(z-9)/4,\qquad
 C=(z^2+27)/4,\quad E=z^3/4 .
\]
In particular when both limiting nodes avoid \(0,9\) and their sum
is nonzero, \(U\ne0\) for large \(n\), since \(U=V=0\) is impossible.
The exact constraint is
\[
 r=\frac VU=\frac{[z,w]E_n}{[z,w]C_n},\qquad
 \delta=r^2-C_n(z)r+E_n(z)=r^2-C_n(w)r+E_n(w).                   \tag{3}
\]
The limit of the rational function for \(r\) is
\((z^2+zw+w^2)/(z+w)\). No estimate of the reciprocal of \(U\)
has entered.

## The two phases and the zero arc

We specify the analytic input. Use [Kuijlaars and McLaughlin, arXiv:math/0204248v1](https://arxiv.org/pdf/math/0204248),
Definitions 3.1 and 3.5, (3.13)–(3.14), Theorem 7.1 and its proof,
Remark 7.2 and Corollary 7.3. We have
\(Z_n(u)=(-1)^n n!L_n^{(-3n)}(u)\), so (7.1) holds with constant
\(A_n=3>1\) and the contours can be fixed. Write \(\Gamma\) for
the arc crossing the negative real axis, with endpoints
\(\beta=-1+2\sqrt2\,i,\bar\beta\). The following formulas use local
branches. Write \(d(z)^2=z^2+2z+9\). The two phase derivatives are
\[
 g_\pm=(z+3\pm d)/(2z).
\]
Off the arc use the branch asymptotic to \(1/z\) at infinity.
For either phase \(G\) put \(t=zG'\), \(q=3-t\). Then
\[
 z=X(q)=\frac{q(3-q)}{q-2},\qquad
 R=A_0+B_0G'=\mathcal R(q)=\frac{q^3}{4(q-2)},\qquad
 \Re G=H(q)=\log|\mathcal R(q)|+2-\Re q.                       \tag{4}
\]
Indeed \(G=\log\mathcal R(q)+2-q\) up to an imaginary constant,
by differentiation and normalization at infinity. The other phase
is its continuation around an endpoint. The roots of
\(R^2-CR+E=0\) are the two values in (4). The selected branch
at infinity has \(q\to2\) and \(\mathcal R(q)/z\to1\), which
fixes the real constant in \(G\).

On a small disc off the arc \(U=P e^{nG}\) with \(P\) analytic,
converging to a nonzero analytic function with error \(O(1/n)\).
Near an interior point of the arc, on a full fixed disc,
\[
 U=P_1 e^{nG_1}+P_2 e^{nG_2},\qquad
 V=R_{1,n}P_1 e^{nG_1}+R_{2,n}P_2 e^{nG_2},\qquad
 R_{j,n}=A+B(G_j'+P_j'/(nP_j)).                               \tag{5}
\]
Both amplitudes have the same type of estimate as \(P\), after
absorbing constant phases of modulus one. In particular analytic
error estimates can be differentiated on smaller discs. For clarity,
these are exact representations with varying amplitudes. In (7.8)
the two amplitudes are the entries of the first row of \(S_n N_{\rm out}\),
where \(N_{\rm out}\) is the outside matrix (5.2) of that paper.
The matrix \(S_n\) continues through the arc by §6 and is \(I+O(1/n)\)
by (7.2). Continue the chosen side of (5.2) locally and apply the
identity theorem. Both limiting entries are nonzero since the fourth
power in (5.3) cannot equal 1. This avoids differentiating any
unspecified pointwise error. On conjugate discs use conjugate data.
At a real crossing the two phases have real derivatives. Amplitudes
there can be taken real on the real axis by averaging each term with
its reflection after making the phases real there. Indeed on the
two real subintervals of strict dominance, reality of \(U\) forces
the imaginary part of the corresponding amplitude to tend to zero.
By compactness and the identity theorem every subsequential limit
is real there, so averaging preserves the nonvanishing estimates.

For any one of these branches, including the single one off the arc,
\[
 R_{j,n}^2-C_nR_{j,n}+E_n
       =-\frac{R_j(R_j-zR_j')}{n}+O(n^{-2}).                    \tag{6}
\]
To see this, on its side of dominance the other term is exponentially
small relative to the selected one on compact subsets, also after
differentiating their quotient.
There \(V/U=R_j+R_{j,1}/n+O(n^{-2})\) by (5), and \(W/V\)
uses the same expansion at order \(n+1\), argument \(nz/(n+1)\),
times \(1+1/n\). Subtract and use (1). The coefficient identity
extends throughout the disc by analyticity. For the real averaging
above the limiting logarithmic derivative is unchanged to \(O(1/n)\)
because the original amplitude is a constant phase times its fixed
nonvanishing limit shape plus \(O(1/n)\), and that shape is real
up to a constant phase. Alternatively (6) follows by substituting the
logarithmic derivative expansion of (16) of Theorem 8 on the dominant
side and continuing its first coefficient.

Along a sequence tending to the arc interior,
\[
 \frac1n\log\|(U,V)\|\longrightarrow H(q),
\]
the same for either saddle at the limit. Indeed their real phases
agree there, and the two columns in (5) stay independent since
\(B_0 d/z\ne0\). Off the arc the same limit holds for the selected
branch, including at 9. At an endpoint it follows without a scalar
lower bound. The vector \((U,U'/n)\) solves a first order system
with norm of the matrix \(O(n)\) locally by the Laguerre equation.
Its log norm divided by \(n\) is uniformly Lipschitz there by
integration in both directions. Use a nearby fixed point off the
arc, then continuity of (4). The change to \((U,V)\) is uniformly
invertible there.

Here are useful geometric details about \(\Gamma\).

1. The arc lies in the closed rectangle of Theorem 8. Indeed every
   interior point is approached by scaled zeros. In (5) solve
   \(n(G_1-G_2)=\log(-P_2/P_1)+2\pi i k\) with the nearest phase
   integer. The derivative of the phase difference is nonzero and
   the logarithm has bounded derivative, so the inverse function
   theorem in the phase coordinate gives a solution within \(O(1/n)\).
2. In the interior \(\Re z<-1,\ |z|<3\). Take \(d\) with positive
   real part in the left half-plane \(\Re z<-1\). The real phase
   difference has differential \(\Re(d\,dz/z)\) up to sign. On
   \(\Re z=-1,\ 0<\Im z<2\sqrt2\) its derivative in the upward
   direction is strictly positive for this choice. On the upper
   circle \(|z|=3,\ \Re z<-1\) its derivative in increasing angle
   is \(-\Im d>0\). It vanishes in value at the endpoint, hence
   cannot vanish again on either segment, including the real ends
   by continuity. Reflect and use the real crossing.
3. At an interior point \(\Re d\ne0\), so the point cannot be
   algebraic. Otherwise equality of the two heights in (4) makes
   \(\exp(2\Re(q_1-q_2))\) algebraic with a nonzero algebraic
   exponent, contrary to [Hermite–Lindemann, §7.6, algebraic-exp-complex-iff](https://isa-afp.org/browser_info/current/AFP/Hermite_Lindemann/outline.pdf).
4. The common height is strictly monotone on the upper half of the
   arc. On the tangent \(iz/d\) its derivative is
   \(-\Im((z+3)/d)/2\), which does not vanish since
   \[
    \Im((z+3)^2/d^2)=4\Im z\,(9-|z|^2)/|d|^4 .
   \]
   The real crossing is unique, since on the negative real axis
   the phase difference is strictly monotone. In particular the
   two real differentials \(\Re(g_j\,dz)\) are independent at
   every nonreal interior point.

## Limiting configurations and a transversality test

Pass to convergent scaled nodes as \(n\to\infty\), using Theorem 8.
They are nonzero and at least one, say \(z\), tends to \(\Gamma\)
by Corollary 7.3(a). We use the same letters for limits when
discussing the limiting equations. The two heights agree. If both
points are on the arc they coincide or are conjugate by monotonicity.

If \(w\) is off the arc, its single term gives \(V/U\to R(w)\)
and \(W/U\to R(w)^2\) by the next order, also for \(w=9\).
Equation (1) at \(z\) forces this \(R(w)\) to be one of the two
values \(R(z)\). In particular \(w=9\) is impossible. It would
give an algebraic \(R(z)\), impossible in the interior by (4),
and at an endpoint \(R(z)=(z^2+27)/8\) is nonreal whereas
\(R(9)=27/2\). Also \(w=-z\) is impossible by subtracting the
two limiting characteristic equations. Thus (3) applies to all
remaining limits.

We will need points with distinct coordinates, equal heights and
a shared characteristic root. Write \(z=X(q), w=X(u)\) for the
corresponding branches of (4). Then
\[
 \mathcal R(q)=\mathcal R(u),\qquad \Re q=\Re u,\qquad
 q=h+is,\quad u=h-is,\quad s\in\mathbb R\setminus\{0\}.
\]
Cancelling \(q-u\) in the first equation gives
\[
                   h^3-3h^2+(h+1)s^2=0.                       \tag{7}
\]
If \(h\) is real then \(w=\bar z\) and \(s^2=h^2(3-h)/(h+1)\),
with \(0<h<3\). Indeed \(s^2>0\) also allows \(-1<h<0\),
but substitution gives \(\Re X(q)=h(h-3)/2\), which would then
be positive. If \(h\) is nonreal let the third root of (7)
be \(-c\). Comparing roots gives
\[
 0<c<1,\quad s^2=\frac{c^2(3+c)}{1-c},\quad
 \Re h=(3+c)/2,\qquad (\Im h)^2=s^2/c-(\Re h)^2 .
\]
An endpoint requires \(\Re q=2\), so cannot occur in this latter
case. It cannot occur in the real case either since its \(R\)
is nonreal. At any remaining point, the real parameter \(h\) or
\(c\) is transcendental by point 3 above. All branches here are
regular algebraic functions of that parameter, over the algebraic
numbers.

On each of these finitely many parameter intervals, the equation
that \(z\) has equal heights on its two sheets has only finitely
many roots and is transverse at every root in question. Here are
details. The other parameter at \(z\) is \(q'=2-2/(q-2)\).
The derivative of
\[
       L=\log|\mathcal R(q)/\mathcal R(q')|-\Re(q-q')
\]
is real algebraic as a function of the parameter and is not
identically zero. Indeed \(\Re(q-q')=\Re(q-2)(1+2/|q-2|^2)\)
is nonconstant. In the real case this follows by varying \(h\)
through 2. In the nonreal case continue to \(c\uparrow1\)
(the positivity condition on \((\Im h)^2\) reduces to
\(c^2+6c-3>0\)). One choice of sign gives \(|\Im q|\to\infty\)
and the real difference tends to zero from below. The other has
\(|\Im q|=O((1-c)^{3/2})\), since
\((\Im h)^2-s^2=-3(3+c)(1-c)/4\), giving an unbounded difference.
A constant \(L\) would make the exponential of twice a nonconstant
real algebraic function algebraic up to a constant. For instance,
evaluate at two algebraic parameters with different real differences
and divide to contradict Hermite–Lindemann. A nonzero algebraic
derivative has only finitely many zeros, all algebraic, by its
minimal polynomial. This proves both assertions by Rolle's theorem.

Locally use \(r,\delta\) from (3) as complex coordinates near such
a point, taking \(\delta=0\) at the limit. Indeed for fixed \(r\)
the limiting equation in \(z\) is
\[
                  z^3-rz^2+4r^2-27r-4\delta=0.
\]
At either point its derivative is nonzero. A repeated root at
\(\delta=0\) requires algebraic \(r\) by the nonzero discriminant
polynomial, whereas \(z\) is transcendental. The two inverse
functions \(z_n(r,\delta),w_n(r,\delta)\) therefore have analytic
expansions with error \(O(1/n)\) from their limits. Conversely
they enforce (3) since \([z,w]C_n\ne0\).

On \(\delta=0\) in the limiting coordinates the height difference
of the two selected branches is \(-\Re(q-u)\). Its differential
does not vanish. Indeed the derivative of \(q-u\) with respect
to \(r\) cannot be zero at transcendental \(r\), as the algebraic
function is nonconstant by (7). A constant difference would fix
\(s\), leaving only finitely many \(h\) and thus finitely many \(r\). Thus the curves just parametrized
are regular level curves there. More explicitly \(dr/dh\) or
\(dr/dc\) is nonzero since \(q\) has nonconstant real part and
the parameter is transcendental. The preceding test gives two
independent real differentials in the \(r\)-plane, for the selected
height difference and for the height difference at \(z\) between
its sheets. In the conjugate case the first vanishes on the real
axis, and the second has nonzero derivative along it.

## Counting points with a small exponential term

Use (5) at \(z\), with label 1 for the selected branch. Set
\[
 p_z=\frac{r-R_{1,n}(z)}{R_{2,n}(z)-R_{1,n}(z)} .
\]
Then the second term is \(p_z U\), the first \((1-p_z)U\).
Near a shared characteristic root \(p_z\to0\). In the coordinates
above,
\[
 p_z=\frac{\delta-K_{z,n}}{(R_{2,n}-R_{1,n})(r+R_{1,n}-C_n)},
 \qquad K_{z,n}=R_{1,n}^2-C_n R_{1,n}+E_n .                     \tag{8}
\]
The denominator is bounded away from zero. By (6),
\(nK_{z,n}\to k_z=-R_1(R_1-zR_1')\) analytically. At \(\delta=0\)
in the limit, \(k_z\ne k_w\) for the two selected branches.
Indeed equality would equate both \(R\) and \(zR'/R\) at distinct
points, excluded by the rational calculation in
[Theorem 8](FLAT_TOP_LINEAR_FORMS.md#excluding-two-regular-nodes).
This calculation works on either branch away from the endpoints.

**One point off the arc.** At \(w\) use the single exact ratio
\(R_{1,n}(w)=V(w)/U(w)\). Then \(\delta=K_{w,n}\) solves for
\(\delta\) analytically as a function of \(r\), of size \(O(1/n)\)
including its first derivative by (6). The factor near the other
root is nonzero, so this enforces \(r=R_{1,n}(w)\).
By (8), \(np_z\) converges locally to a nonvanishing analytic
function. Equate moduli of the first terms at \(z,w\), allowing
the factor \(1-p_z\), and take the modulus ratio of the two terms
at \(z\). After taking logarithms and dividing by \(n\) these
two equations are
\[
 \Re(G_1(z)-G_1(w))=O(1/n),\qquad
 \Re(G_2(z)-G_1(z))=-(\log n)/n+O(1/n).
\]
Here and below the errors in such analytic modulus comparisons are
actual functions. In this case they have first derivatives \(O(1/n)\)
by nonvanishing of the amplitudes and \(np_z\). The limiting
differentials are independent by the transversality test. Hence
at most one solution occurs locally for all large \(n\). On a
small convex disc the Jacobian of the two residuals is uniformly
close to its fixed invertible central limit, which gives injectivity
by integration along segments.

**Two conjugate limits sharing a root.** We count only \(z\ne\bar w\).
Take the two local branches at \(w\) by reflection, so \(p_w\)
is given by (8) there. Write \(v=\bar w\). If
\(n|\delta|\to\infty\) along a subsequence, both small fractions
are comparable in modulus to \(|\delta|\). Their difference after
reflection is \(O(|z-v|)\) by (3), (5) and bounded first derivatives.
The same comparison applies to the large fractions. Since the common
values have the same modulus, comparison of each term now gives
\[
        n|\Re(G_j(z)-G_j(v))|
           \le C |z-v|(1+1/|\delta|),\qquad j=1,2 .
\]
This contradicts independence of the two real differentials at the
nonreal interior point. Thus \(\delta=O(1/n)\) for nonconjugate
solutions approaching these limits.

Equality of the large term moduli gives
\(\Re(G_1(z)-G_1(w))=O(1/n)\). The first transverse differential
above implies \(\Im r=O(1/n)\), hence \(z-v=O(1/n)\).
By (8) and \(k_z\ne k_w\) at least one small fraction has modulus
comparable to \(1/n\). So does the other by (5), since
\(n|z-v|\) is bounded. It follows that
\(\Re(G_2(z)-G_1(z))=-(\log n)/n+O(1/n)\).
In the limiting coordinates at \(\delta=0\), let \(r_n^*\) be
the real point near the limit giving this last height difference
exactly \(-(\log n)/n\). By the second transverse differential,
\[
                  \rho=n(r-r_n^*),\qquad \tau=n\delta
\]
remain bounded.

We justify a uniform count in this bounded box, since shrinking
the box in the original coordinates alone would not suffice.
Use the complex equality of the large terms after division by their
fractions, and the small-to-large ratio at \(z\). They read
\[
 e^{n(G_1(z)-G_1(w))}
    =\frac{P_1(w)(1-p_z)}{P_1(z)(1-p_w)},\qquad
 n e^{n(G_2(z)-G_1(z))}
    =\frac{P_1(z)n p_z}{P_2(z)(1-p_z)} .
\]
On every fixed enlarged box the equations have, along a subsequence,
locally uniform holomorphic limits of the form
\[
       e^{A\rho+B\tau}=c_1,\qquad
       e^{C\rho+D\tau}=c_2(\tau-k_z),
       \qquad A c_1 c_2\ne0 .
\]
Indeed Taylor expand at \((r_n^*,0)\). The moduli of both left
sides at the centre are bounded above and below by the choice of
centre and the \(O(1/n)\) change in the inverse maps. Pass to limits
of these constants and of the amplitudes, and use (8). The first
transverse differential gives \(A\ne0\). On a bounded box the
first limiting equation gives finitely many affine graphs over
\(\tau\). On each graph the second is a nonzero analytic equation,
since an exponential of an affine function cannot equal a nonconstant
affine function identically. Thus only finitely many common zeros
occur on the compact box. Near each, solve the first equation for
\(\rho\) by its simple derivative, also for the converging equations
on a smaller fixed disc (by Rouché on the \(\rho\)-boundary).
Rouché in \(\tau\) bounds the count there by the limiting multiplicity.
Outside these neighborhoods compactness excludes further zeros.
Starting with a subsequence of unbounded counts would contradict
this bound.

## The interior with both terms present

If the scaled limits coincide at \(x\), then \(r\to3x/2\), which
cannot be a characteristic root since
\[
 (3x/2)^2-C(x)(3x/2)+E(x)=-x(x-9)^2/8 .
\]
In the interior, both fractions in (5) are therefore bounded away
from zero. The same holds for distinct conjugate limits without a
shared characteristic root. In fact if \(r\) is characteristic at
one point, (3) makes it characteristic at the other.

For distinct conjugate limits, compare \(z\) with \(v=\bar w\) as
above. The two modulus comparisons now give
\(n|\Re(G_j(z)-G_j(v))|\le C|z-v|\), forcing \(z=v\).
For a common nonreal limit compare \(z,w\) directly on the same
disc to obtain \(z=w\), already excluded.

At a common real limit \(x\), write \(u=(z+w)/2,\ v=(z-w)/2\).
Let \(p_{2,z}=p_z,\ p_{1,z}=1-p_z\), and similarly at \(w\).
Equality of \(U\) gives, for \(j=1,2\),
\[
 \Re\{v\,D_{j,n}(u,v^2)\}=0,\qquad
 D_{j,n}=\frac{G_j(z)-G_j(w)}{z-w}
      +\frac1{n(z-w)}\log\frac{P_j(z)p_{j,w}}{P_j(w)p_{j,z}} .
\]
Use the logarithm near 1. The functions are analytic in \(u,v^2\)
by symmetry, real for real arguments, and converge with derivatives
to the phase divided differences. For \(v=l+im,\ u=s+it\), the two
real equations have the form
\[
   \big(\Re D_{j,n}-2m^2 B_j\big)l-A_j mt=0 .
\]
Here \(\Im D_{j,n}=A_j t+B_j\,2lm\) by integrating along the
imaginary increments from the real arguments. The real coefficients
\(B_j\) are bounded and \(A_j\to g_j'(x)\). The limiting two
columns \(g_j(x),-g_j'(x)\) are independent. Indeed
\(((x+3)/d)'=2(3-x)/d^3\ne0\), and the sum and difference of the
two \(g_j\) have ratio \((x+3)/d\). Thus \(l=mt=0\). Since
\(v\ne0\), this means \(w=\bar z\).

## The Airy endpoints

It suffices by reflection to work at \(\beta\). Compare \(z\) with
\(v=w\) for the same endpoint, or with \(v=\bar w\) for the opposite
one. The limiting \(r\) is separated from the repeated characteristic
root, by the diagonal calculation above or by reality of \(r\)
at opposite endpoints. Thus the required logarithmic derivative
\(h=(r-A)/B\) at \(z\) is separated from \(G_0'=(z+3)/(2z)\),
and likewise at \(v\), reflecting \(r\) in the second case.
The prescribed values of \(h\) differ by \(O(|z-v|)\), using
symmetry and reality of (3) for opposite endpoints.

Use (7.6), (7.10)–(7.12) of Kuijlaars and McLaughlin, on a smaller
fixed disc, in the form
\[
 U(z)=n^{1/6}e^{nG_0(z)}
       \{P(z)\operatorname{Ai}(s)+n^{-1/3}Q(z)\operatorname{Ai}'(s)\},
 \qquad s=n^{2/3}F(z).
\]
Here \(F\) is conformal, \(F(\beta)=0\), and
\(F(F')^2=d^2/(4z^2)\) by the defining Airy coordinate. The factors
in (7.12) after removing powers of \(n\) are analytic units since
\(F\) has a simple zero. The analytic first row of \(S_n\) in the
disc gives \(P,Q\) with uniformly bounded derivatives and \(P\)
bounded away from zero. All these estimates are local on smaller
discs. Constant multipliers can be included in \(P,Q\).

Set \(\epsilon=n^{-1/3}\). By the [Airy equation](https://dlmf.nist.gov/9.2)
the column \((U,U'/n)\) after removing the common factor is
\[
 \begin{pmatrix}
 P & Q\\
 G_0'P+P'/n+FF'Q & G_0'Q+Q'/n+F'P
 \end{pmatrix}
 \binom{\operatorname{Ai}(s)}{\epsilon\operatorname{Ai}'(s)} .
\]
The determinant is bounded away from zero, and so is the first
entry of row two minus \(h\) times row one. Thus at either point
\[
 Y(s)=\operatorname{Ai}(s)/\operatorname{Ai}'(s)=\epsilon M,\qquad
 U=n^{-1/6}e^{nG_0}\,J\operatorname{Ai}'(s)
\]
with \(M,J,1/J\) bounded, and the two \(M\)'s differing by
\(O(|z-v|)\). This uses only analytic matrix operations and the
bound on the difference of the two prescribed derivatives.

Since \(|s|=o(n^{2/3})\), \(Y'=1-sY^2\) gives a zero \(s_0\)
within \(O(\epsilon)\). Indeed in the coordinate
\((s-s_{\rm start})/\epsilon\) the function \(Y/\epsilon\) has
derivative \(1+o(1)\) on any fixed disc by a boundedness bootstrap
along radii, starting at bounded \(M\). On the boundary of a large
enough fixed disc compare with the affine solution by Rouché.
The same estimate holds starting at a zero. The [zeros of Ai](https://dlmf.nist.gov/9.9)
are negative real and simple. In particular two distinct selected
zeros are separated by \(\gg\epsilon\) with the ratio of their
distance to \(\epsilon\) tending to infinity. If the selected
zero is the same, integration of \(Y'=1+o(1)\) between the two
arguments gives
\(n^{2/3}|z-v|\ll\epsilon |z-v|\), forcing \(z=v\).

If they are distinct, then \(n|z-v|\to\infty\), and the direction
of \(z-v\) tends up to sign to that of \(1/F'(\beta)\). In the
\(O(\epsilon)\) discs around the zeros,
\((\log\operatorname{Ai}')'=sY\) changes the log modulus by \(o(1)\)
after integration. For \(u>0\) the real energy
\[
   I(u)=\operatorname{Ai}'(-u)^2+u\operatorname{Ai}(-u)^2
   \quad\text{satisfies}\quad
   0\le I'(u)=\operatorname{Ai}(-u)^2\le I(u)/u .
\]
The selected zeros stay bounded away from zero, so the difference
of their log derivative moduli is at most a constant times their
distance. Hence \(|U(z)|=|U(v)|\) gives
\[
 n|\Re(G_0(z)-G_0(v))|\ll 1+n^{2/3}|z-v| .
\]
This is impossible, since
\((G_0'(\beta)/F'(\beta))^3=1-i/\sqrt2\) has nonzero real part.
This comparison includes growing Airy indices.

## Passing to all embeddings

The compactness argument is uniform. If the number of nonconjugate
ordered solutions were unbounded, take orders tending to infinity
by finiteness of the pair fibres. By Theorem 8 the scaled pairs lie
in a fixed compact set. There would be a limiting pair every
neighborhood of which contains unbounded counts along a subsequence
(by a finite cover otherwise). The cases above either exclude
nonconjugate solutions locally or give a bounded count, a contradiction.

For a solution, its \(d=[K:\mathbb Q]\) embeddings give distinct
ordered solutions since the two nodes generate \(K\). By
[Theorem 13](FLAT_TOP_LINEAR_FORMS.md#a-prime-power-test-in-the-coefficient-field)
\(d\) tends to infinity along any growing sequence of solutions.
This qualitative step does not require the effective radical input
of Theorem 21. Hence there exists a conjugate embedding. Moreover
at most \([\mathbb Q(a):\mathbb Q]\) embeddings can be conjugate,
since the image of \(a\) then determines that of \(b\). This number
exceeds \(d/2\) for large \(N\) and divides \(d\), so equals \(d\).
Interchange \(a,b\) for the second equality. Pulling back complex
conjugation at a conjugate embedding gives the claimed involution.
It fixes \(a+b,ab\) and the quadratic equation for \(a\) shows
the index is exactly two. This gives the first two assertions and
the reduction to conjugate nodes.

## The ratio must have a denominator

We finish the field and height assertions. For each \(n\)
and each prescribed ratio, the number of ordered solutions is bounded
by an absolute constant, uniformly also in the ratio. By the bounded
exception count and reflection it suffices to count pairs with
\(w=\bar z\) and \(z\) in the upper half-plane. They lie on
one ray since \(\arg z\in(0,\pi)\) and the ratio is \(e^{2i\arg z}\).

For a contradiction take a sequence of rays with counts tending to
infinity and angles converging. Any limit of these nodes lies on the
upper arc (including its real end), by Theorem 8, Corollary 7.3(a) and reflection.
There is just one possible limit. On the tangent \(iz/d\) the
derivative of argument is \(\Re(1/d)>0\) in the interior, so the
argument is strictly monotone. At an endpoint the Airy argument also
applies to two different solutions on one ray. Their prescribed
derivatives differ by \(O(|z-v|)\) from (3) with \(w=\bar z\)
and its counterpart with \(v\). The same zero therefore forces
equality, and different zeros would require the radial direction
to be parallel to \(1/F'(\beta)\), impossible since
\((\beta F'(\beta))^3=\beta(\beta+1)/2\) is nonreal.

In the interior, on the given ray compare the modulus ratio of the
two terms in (5) at two such solutions. The radial derivative of
\(\Re(G_2-G_1)\) has magnitude \(|\Re d|/|z|>0\) at the limit,
including the real crossing. When both fractions are bounded away
from zero the difference of the logarithms of the amplitude and
fraction ratios is \(O(|z-v|)\), impossible against the phase
difference multiplied by \(n\). At a shared characteristic root
the count with \(n|\delta|\le M\) is bounded for every fixed \(M\)
by the bounded-box proof following (8), which works for conjugate
pairs too once this inequality is imposed. Thus if counts were
unbounded one could select two distinct solutions with the smaller
of the two \(n|\delta|\) tending to infinity. Now the difference
of the same logarithms is at most \(O(|z-v|/\min|\delta|)\)
by (8) and the Lipschitz bound on the fractions, again impossible.
Together with the bounded exceptions this proves the uniform count.
Embeddings over a fixed image of \(\alpha\) give the index bound.

Put \(m=[\mathbb Q(\alpha):\mathbb Q]\), which therefore tends to
infinity, and let \(A>0\) be the leading coefficient of the primitive
integer minimal polynomial. All \(m\) conjugates are bounded by a
common constant by Theorem 8. All but \(O(1)\) have modulus one and
real part at least \(-7/9-o(1)\), since on the arc
\(\Re z\le-1,\ |z|\le3\), and \(\Re(z/\bar z)=2(\Re z)^2/|z|^2-1\).
The \(o(1)\) is uniform by subsequence compactness.

For any fixed \(0<\eta<2/9\), put \(I=[-14/9-2\eta,2]\),
\(c=|I|/4=8/9+\eta/2<1\). On the good conjugates,
\(X+1/X\in I\) eventually. Let \(P_k\) be the monic degree \(k\)
Chebyshev polynomial for \(I\) with sup norm at most \(2c^k\),
obtained by affine scaling of \(\cos(k\arccos x)\), with \(P_0=1\).
Use the monic polynomials
\[
             X^k P_k(X+1/X),\qquad X^{k+1}P_k(X+1/X)
\]
of degrees \(2k,2k+1\) for the Vandermonde determinant on the
conjugates, stopping at degree \(m-1\). At the exceptional entries
these polynomials are at most \(C^{k+1}\) for a fixed \(C\), by the
product of the factors \(X^2-tX+1,\ t\in I\).
Expanding the determinant gives
\[
 \log|\mathrm{Vdm}|\le (m^2/4)\log c+O(m\log m).
\]
Indeed each permutation uses only \(O(1)\) exceptional entries
and \(\sum_{j<m}\lfloor j/2\rfloor=m^2/4+O(m)\). Since
\(A^{2m-2}\mathrm{Vdm}^2\) is a nonzero integer up to sign,
\[
 h(\alpha)=\frac{\log A+\sum_i\log^+|\alpha_i|}{m}
       \ge-\tfrac14\log c-o(1).
\]
Let \(\eta\downarrow0\). The sum in the numerator is \(O(1)\),
so the same lower limit applies to \(\log A/m\), proving the claim
about integrality.

## Remaining real equations

For \(a=u+iv,\ v>0,\ b=\bar a\), the exact relation (2) reads
\[
 \Im C_n(a/n)\, V(a/n)=\Im E_n(a/n)\,U(a/n).
\]
Near the arc \([z,\bar z]C_n\) is bounded away from zero for all
large \(n\). Thus it remains there to exclude simultaneous reality
of \(U,V\) with (3)'s prescribed real ratio \(r=V/U\).
Equivalently require \(V-rU=0\) and \(\Im U=0\), with \(U\ne0\).
The remaining height comparison with the reflected point is then
automatic. Counting the isolated exceptions to conjugacy does not
bound how many conjugate solutions these phase conditions could
have. No exclusion at the remaining starts, numerical threshold,
independent review or formal verification is asserted.
