# Mixed densities on cyclic pencils

A cancellation between different powers of a transverse variable can
invalidate a descent test applied to just one coefficient. We give an
exact test for all the powers together on a cyclic pencil. It works
over an arbitrary fixed complex curve, including after adjoining
roots to the base of the pencil. It also distinguishes a rational
primitive on a generic level from a primitive polynomial in the
transverse variable.

Let \(K\) be the function field of a connected smooth complex algebraic
curve, \(Z\in K\) nonconstant, \(D=d/dZ\) on \(K\), and \(k\ge2\).
Use the function field
\[
           K(U),\qquad t=Z+U^k,\qquad s=t-Z .
\]
Here \(U\) is transcendental over \(K\). On a generic level we
differentiate over \(\mathbb C(t)\), so \(Ds=-1\).
Over \(K(t)\) the degree is \(k\), by the order at \(t=Z\).
Rational exactness after extending the generic constants descends by
normalized trace. In particular one may work in this field when testing
periods. On an individual smooth complex curve a meromorphic differential
has a rational primitive exactly when its integrals on closed loops
off the poles vanish, by path integration and meromorphic extension.

## Combining all terms of one character

On the generic curve consider the differential specified by
\[
       dt\wedge\omega=H(U)\,dU\wedge dZ,\qquad H\in K[U] .
\]
This includes a time form, or a polynomial multiple of it, whenever
the source area or weighted area in these coordinates has this form.
Write \(H=\sum_{a=1}^k\sum_{i=0}^{M_a} b_{ai}U^{a-1+ki}\),
omitting empty groups. Thus
\[
      \omega_a=\frac1k\sum_i b_{ai} U^{a-k+ki}\,dZ,
                         \qquad \omega=\sum_a\omega_a .
\]
The characters for \(U\mapsto\zeta U\), \(\zeta^k=1\), are distinct.
Projection by averaging shows that all groups must be exact separately.
For \(a=k\) one only needs exactness on the base curve of each
coefficient in \(t\) of \(\sum_i b_{ki}(t-Z)^i\,dZ\). In fact a
primitive of this invariant part projects to \(K(t)\), and comparing
the polynomial part in \(t\) at infinity proves necessity.

**Theorem PlaneMixedCyclicPeriod.**
For \(1\le a<k\), put \(M=M_a,\ \alpha=a/k,\ \lambda=M+\alpha\)
and use the rising factorial \((\alpha)_i\), with \((\alpha)_0=1\).
Define
\[
       B_a=\sum_{i=0}^{M}(\alpha)_i D^{M-i} b_{ai},\qquad
       d=k/\gcd(k,a),\qquad
       \mathcal E_d=\{c\in\mathbb C:(c-Z)^{1/d}\in K\}.
\]
Then \(\omega_a\) is rationally exact on the generic curve if and
only if
\[
 B_a\ \in\
   \mathbb C[Z]+\sum_{c\in\mathcal E_d}
                  (c-Z)^{-\lambda-1}\mathbb C[(c-Z)^{-1}].       \tag{1}
\]
It has a primitive in \(K[U]\) if and only if \(B_a\in\mathbb C[Z]\).
The choice of any available root has no effect on the spaces in (1).

In particular a single simple pole of \(Z\) **on the curve of \(K\)**
removes the entire sum in (1). In general, \(\mathcal E_d\) is finite.
Every multiplicity above \(c\) must be divisible by \(d>1\), so only
branch values of the finite map given by \(Z\) can occur. One must
still check the root in the field. For a fixed \(B_a\) the orders of
its poles bound the powers needed in (1). Indeed at each \(c\) the
largest inverse power has strictly largest pole order over \(c\) and
the other summands are regular there. The polynomial part is bounded
at the poles of \(Z\) in the same way.

### Proof

The first step is integration by parts. Compare
[Grau, Mañosas and Villadelprat, Lemma 4.1](https://arxiv.org/abs/0805.1140)
for a quadratic Hamiltonian and a real oval. Here we compute with
rational differentials over the generic parameter. For \(b\in K\),
\[
 d(b U^{a+ki})=(Db)U^{a+ki}dZ-(\alpha+i)bU^{a-k+ki}dZ .
\]
Consequently modulo derivatives of elements of \(K[U]\),
\[
             \omega_a\equiv
        \frac{B_a}{k(\alpha)_M} U^{a-k+kM}dZ .                    \tag{2}
\]
In particular terms from lower indices can cancel the last one.

Project a primitive of the unscaled form on the right to its character
and write it as \(U^{a+kM}R(t)\) with \(R\in K(t)\). Its equation is
\[
                     (t-Z)DR-\lambda R=B_a ,                    \tag{3}
\]
where \(D\) holds \(t\) fixed. We classify its possible poles **in
the variable \(t\)**, extending \(D\) to algebraic coefficients.
The constant field even over a finite extension of \(K\) is
\(\mathbb C\), since a nonconstant rational function on a complex
curve has nonzero differential.

At \(t=p\) with \(Dp\ne0,\ p\ne Z\), a pole of order \(j>0\) in \(R\)
produces a pole of order \(j+1\) on the left of (3) and is impossible.
At \(t=Z\) the leading pole multiplier is \(j-\lambda\ne0\).
Thus the finite poles can only be at constants. At such a \(c\),
the coefficient \(f\in K^\times\) of the highest pole satisfies
\[
             (c-Z)Df=\lambda f,\qquad f\propto(c-Z)^{-\lambda}.
\]
Taking the \(d\)-th power and using coprimality of \(d\) with
\(d\lambda\) shows that the root in (1) is necessary. For example
\(f^d(c-Z)^{d\lambda}\) is constant, and Bézout's identity recovers
the root up to a constant.

For any allowed \(c\), the operator on the left of (3) sends
\[
                 \frac{(c-Z)^{-\lambda}}{t-c}
                     \quad\text{to}\quad
                    \lambda(c-Z)^{-\lambda-1}.
\]
Differentiate this identity formally \(j-1\) times in \(c\) and divide
by \((j-1)!\). This uses only the binomial expansion at the chosen
\(c\) in a formal displacement, with the original root as constant
term. It requires no roots at other values. The highest pole on the
left before application of the operator now has coefficient
\((c-Z)^{-\lambda}\) at order \(j\), and the right side is a nonzero
constant times \((c-Z)^{-\lambda-j}\). Subtracting these solutions
removes all finite poles, contributing exactly the extra terms in (1).

For polynomial \(R\) write \(R=\sum r_i s^i\). With the remaining
right side denoted by \(B\), equation (3) gives
\[
    -\lambda r_0=B,\qquad
    (\lambda+i)r_i=D r_{i-1}\quad(i>0).
\]
The sequence terminates exactly when a sufficiently high derivative
of \(B\) vanishes, equivalently \(B\in\mathbb C[Z]\), by integrating
constants inductively. Finally, a primitive polynomial in \(U\)
projects to \(U^a K[s]\). Its \(R\) can have a finite pole only at
\(s=0\), already ruled out by (3). Conversely polynomial \(R\)
gives a polynomial primitive. This proves both tests.

For the distinction between exactness and a missing root, take
\(k=2,\ K=\mathbb C(w),\ Z=w^2,\ a=1,\ M=0\). Then \(w^{-3}\) is
allowed in (1), and it has no polynomial-in-\(U\) primitive for the
corresponding differential. One checks directly
\[
             d\!\left(-\frac{2U}{t w}\right)
                          =w^{-3}U^{-1}dZ .
\]
For \(Z=w\) instead, the same \(B_a=w^{-3}\) fails (1).

## A local test without separation

**Proposition PlaneMixedFoldPeriod.**
Take \(k=2\) and a chart on a punctured disk about a point of the
base curve where \(Z-Z_0=z^N,\ N\ge2\). Suppose
\[
              H=\sum_{i=0}^M b_i U^{2i}
                   +\text{odd powers of }U
\]
is polynomial in \(U\) with meromorphic coefficients and each
\(b_i\,dZ\) is holomorphic there, including at the centre.
Use the loop joining adjacent branch points and returning on the
other sheet as in
[PlaneSeparatedPeriod](PLANE_PERIODS_UNDER_SUBSTITUTION.md#a-local-period-that-forces-rational-descent).
Its period vanishes identically near \(Z_0\) if and only if the
meromorphic germ
\[
                    \sum_{i=0}^M (1/2)_i D^{M-i} b_i              \tag{4}
\]
is a function of \(Z\) alone. If this condition fails the period is
nonzero on all sufficiently near punctured levels. The statement
concerns this loop even if the odd terms have poles at the centre.

The odd terms of \(H\) cancel on the return path since
\(\omega=H\,dZ/(2U)\). Write
\(b_i\,dZ=\sum_{j\ge1}c_{ij}z^{j-1}dz\).
Set \(\tau=t-Z_0\), \(\xi=\exp(2\pi i/N)\), and scale by
\(z=\tau^{1/N}v\). As in the separated calculation, integration
out and back gives a factor \(\xi^j-1\) multiplying the radial
integral. For this term the integral, with the power of \(\tau\),
is
\[
       \frac1N\,\mathrm B(j/N,i+1/2)\,\tau^{j/N+i-1/2}.
\]
Here \(\mathrm B\) denotes the Euler beta integral. The detour can
be filled in for these terms, and convergence follows from the
convergent Taylor series and the integrable endpoint of order
\(-1/2\). For a noninteger \(l=j/N+i\) the net coefficient at
\(l-1/2\) vanishes precisely when
\[
              \sum_{j/N+i=l} c_{ij}(1/2)_i\,\Gamma(j/N)=0 .
\]
Indeed the beta integral has the same denominator \(\Gamma(l+1/2)\)
in this group. In (4) the coefficient at the corresponding power
\((Z-Z_0)^{l-M-1}\) is this sum divided by
\(N\Gamma(l-M)\), finite and nonzero as a divisor for nonintegral
\(l\). This follows by differentiating each power
\((Z-Z_0)^{j/N-1}\) exactly \(M-i\) times.
Integral \(l\) never contributes to this loop. This proves the
criterion, including the first nonzero term assertion by convergence.

In particular for \(K=\mathbb C(w)\), nonconstant rational \(Z\)
with a simple zero, and coefficients satisfying the chart hypotheses at
all ramification points over \(\mathbb C^\times\), vanishing on these
loops forces (4) into \(\mathbb C(Z)\) by
[PlaneLocalRationalDescent](PLANE_PERIODS_UNDER_SUBSTITUTION.md#a-local-period-that-forces-rational-descent).
Theorem PlaneMixedCyclicPeriod gives the stronger global exactness
test, which also sees poles.

For an explicit cancellation put \(Z=z^3\) and
\(H=1+z^4-\frac83 z U^2\). Although \(1+z^4\) does not descend,
\(D(1+z^4)-4z/3=0\). In fact the primitive is \(-U(1+z^4)\).
Removing the mixed term gives a nonzero period. Thus testing the
coefficient at \(U=0\) by itself would give a false obstruction.

## A plane application with a moving critical value

**Theorem PlaneShiftedPowerPeriod.**
Let \(P\) be a complex polynomial submersion of the plane with all
fibres irreducible. In some polynomial source coordinates set
\[
   z=1/x,\qquad w=x^\ell y+R(x),\qquad \ell\ge2,\qquad
                    R(0)=0,\quad\deg R<\ell
\]
(allow \(R=0\)). Suppose in this rational chart
\[
       P=A(w)(z-B(w))^k+Z(w),
       \qquad A,B,Z\in\mathbb C(w),\quad A\ne0,\quad k\ge2 .
\]
Then \(P\) is affine linear in one source variable or the time form
has no rational primitive on the generic fibre. In particular every
Keller pair under these hypotheses is invertible. This includes every
quadratic polynomial in \(z\) in the indicated chart, by completing
the square. The chart hypothesis is essential to this proof.

First, if \(P\) is constant on a coordinate line, the level is exactly
that line by irreducibility, with multiplicity one by smoothness.
This gives the affine linear case. Hence we can suppose that both
\(P(0,y)\) and \(P(x,0)\) are nonconstant.

The coefficients of \(P\) in \(z\) are polynomial in \(w\), since the
source ring maps into \(\mathbb C[w,z,z^{-1}]\). Write \(C(w)=P|_{z=0}\)
in that chart. If \(R=0\), then \(P(x,0)\) belongs to both
\(\mathbb C[x]\) and \(\mathbb C[1/x]\), impossible. Thus write
\(r=\operatorname{ord}_0 R\), \(1\le r<\ell\), and \(a=\operatorname{ord}_0 A\ge0\).
Use the expression
\[
            P=C(w)+A(w)\big((z-B(w))^k-(-B(w))^k\big).          \tag{5}
\]
If \(B\) is regular at zero, the highest power \(z^k\) is the
unique lowest-order term of the difference multiplied by \(A\)
as \(x\to0\) at fixed \(y\). Its order is \(ra-k\). A negative order
is impossible and otherwise the restriction to \(x=0\) is constant.
If \(B\) has pole order \(p>0\) and \(rp>1\), the coefficient of
\(z^i\), \(1\le i\le k\), has order \(a-(k-i)p\) at \(w=0\).
After substitution the orders \(r(a-(k-i)p)-i\) are strictly
increasing, with leading coefficients independent of \(y\). The same
contradiction follows.

Thus \(r=p=1\). Polynomiality of the \(z\)-coefficient forces
\(a\ge k-1\). All the nonconstant powers in (5) now have order
\(a-k\), and their leading coefficients are independent of \(y\).
Hence \(a=k-1\), and their simple poles must cancel. After factoring
out \(x^{-1}\), \(y\) enters these regular terms only through
\(w/x=R(x)/x+x^{\ell-1}y\). Nonconstant restriction forces \(\ell=2\).
In particular \(Z=C-A(-B)^k\) has a simple pole at zero.

Suppose first that \(C\) is nonconstant. If there is a generic rational
primitive, [PlaneTimePrimitive](PLANE_PERIODS_AT_INFINITY.md#reduction-to-one-differential)
gives a polynomial companion \(Q\) with Jacobian one. In \(z,w\)
it is Laurent polynomial in \(z\), with \(J_{z,w}(P,Q)=-1\) since
\(dx\wedge dy=-dz\wedge dw\). A pole of order \(j>0\) of \(Q\) at
\(z=0\) would give a pole of order \(j+1\) of the bracket, with top
coefficient \(j C'(w)[z^{-j}]Q\ne0\). Thus \(Q\) is polynomial in \(z\).

Take \(K=\mathbb C(w,A^{1/k})\) and \(U=A^{1/k}(z-B)\).
Now \(P=U^k+Z\), and the area coefficient in \(dU\wedge dZ\) is
\(-A^{-1/k}/Z'\). The primitive \(Q\) belongs to \(K[U]\), so the
polynomial part of PlaneMixedCyclicPeriod with \(a=1,\ M=0\)
requires \(-A^{-1/k}/Z'\in\mathbb C[Z]\). At \(w=0\) its order,
before multiplying by the local ramification index, is
\(2-(k-1)/k>0\). A nonzero polynomial in \(Z\) cannot vanish over
a pole of \(Z\). This is the desired contradiction. The polynomial
part of the criterion matters here, since adjoining the root of \(A\)
can change the pole multiplicity of \(Z\).

If \(C=c\) is constant, the level \(c\) in (5) contains the \(k-1\)
distinct nonzero graphs \(z=(1-\zeta)B(w)\) for
\(\zeta^k=1,\ \zeta\ne1\) on a common dense open of the \(w\)-line.
Thus \(k=2\). Write \(R(x)=b x,\ b\ne0\), \(Y=y/b\) and
\(W=1+w/b=1+x(xY+1)\). Then
\[
                  P-c=F_0(W)/x^2+B_0(W)/x
\]
with polynomial coefficients. Polynomiality on \(x=0\) requires
\(F_0(1)=0,\ F_0'(1)+B_0(1)=0\), since \(W=1+x+x^2Y\).
Hence \(A_0=F_0/(W-1)\) and \(C_0=(A_0+B_0)/(W-1)\) are polynomial.
Apply the [quadratic chart theorem](PLANE_PERIODS_AT_INFINITY.md#a-family-containing-the-briançon-polynomial)
to \(P-c=Y A_0(W)+(xY+1)C_0(W)\). The change of area is a nonzero
constant. This proves the assertion.

### Nonconstant restrictions in unbounded degree

For every odd \(k\ge3\), choose \(\zeta^k=1,\ \zeta\ne1\) and let
\[
 w=x^2y+(\zeta-1)x,\qquad V=xy+\zeta-w^2,\qquad
 P=\frac{w^2+1-V^k}{w}.
\]
This is polynomial since \(V=\zeta\) modulo \(x\) and \(V=1\) modulo
\(xy+\zeta-1\), the two coprime factors of \(w\). On \(xw\ne0\),
\(V=wz+1-w^2\), so this is a shifted power with nonconstant
\(C(w)=(w^2+1-(1-w^2)^k)/w\).
In the coordinates \(w,V\) a critical point would require \(V=0\)
and \(w^2=1\), which would imply \(z=0\) and is absent. On \(x=0\)
the restriction is \(-k\zeta^{k-1}y/(\zeta-1)\). On \(x\ne0,w=0\)
it is \(-k/x\) by the expression in \(w,z\). Thus the submersion
has no extra components on either curve. The levels on the open are
\[
                      V^k=w^2-tw+1 .
\]
They are irreducible for every \(t\), since the order at a root of
the right side is 1 or 2, coprime to \(k\). Indeed the order forces
ramification index divisible by \(k\) after adjoining the root,
hence degree \(k\). Restricting to \(xw\ne0\) removes only finitely
many points. For general \(t\) the time form is \(dw/(kV^{k-1})\),
also visibly holomorphic on the completion, providing a check on
the nonvanishing conclusion.
