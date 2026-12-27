# A formal time primitive with exact linear degree growth

On a special fibre all the differentiated periods can vanish and still
miss the generic obstruction. The coefficients of the formal primitive
can instead be tested for **bounded degree**. We calculate every
coefficient degree for a family containing the
[delayed neck examples](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-degeneration-with-a-late-first-period).
The failure in the [bounded pencil](PLANE_BOUNDARY_DUAL.md#a-matrix-linear-in-the-fibre-parameter)
occurs at order two, regardless of the delay at a different degeneration.

## Formal exactness and the degree condition

**Lemma PlaneFormalTimeCriterion.**
Let \(P\) be monic in \(y\) of
degree \(n=\deg P\ge2\) with smooth irreducible zero level over
\(\mathbb C\). Work modulo \(P-t\), completing in \(t\), and write
a primitive of the time differential as
\[
           R=\sum_{i\ge0} t^i R_i(x,y),\qquad \deg_y R_i<n,
           \qquad J(P,R)=1\bmod(P-t).
\]
Here the Jacobian holds \(t\) fixed. Remove the scalar term from each
\(R_i\). Then there is at most one such solution to each order.
The generic time form is rationally exact if and only if a solution
exists through all orders with uniformly bounded total degrees
\(\deg R_i\).

Indeed monic division gives the displayed representatives at each
finite order, consistently under truncation. For uniqueness, a first
difference gives a polynomial function with zero differential on
the smooth irreducible zero level, hence constant there. Its reduced
representative with scalar term removed is zero. This argument also
applies after restricting to a dense open of that level.

The generic affine level is smooth, since any critical curve has
constant \(P\). A generic rational primitive has no poles on this
affine curve. Thus it can be represented by a polynomial with rational
coefficients in \(t\), reduced in \(y\) and stripped of its scalar
coefficient. A pole in \(t\) at zero would give the same forbidden
nonzero leading difference by the homogeneous equation on \(P=0\).
Its Taylor coefficients therefore have bounded degrees. Conversely,
given a uniform bound, the equation is a finite linear system over
\(\mathbb C(t)\) with a solution over \(\mathbb C((t))\), hence
over \(\mathbb C(t)\) by ranks. For a submersion with every fibre
irreducible, the companion pencil gives the specific sufficient
test through order \(\operatorname{rank} B\) with degree bound \(n+1\).

## A family and its exceptional level

Take \(k\ge2\), a monic polynomial \(F(w)\) of degree \(2k\) with a
simple root at \(1\), and \(B(w)=b(w-\beta)^k\) with
\(F(\beta)\ne0,\ B(1)=-F'(1)\). Here \(B\) denotes a scalar polynomial.
Put
\[
 X=x+y,\quad Y=y,\quad S=XY+1,\quad w=XS+1,
 \quad A=F/(w-1),\quad C=(A+B)/(w-1),\quad P=Y A(w)+S C(w).
\]
This is monic in \(y\) of total degree \(n=6k-2\). On the chart
\(X\ne0\) the inverse is \(Y=(w-1-X)/X^2\), and
\[
           P=F(w)/X^2+B(w)/X,\qquad
           \omega=-dw/(2tX-B(w))\quad\text{on } P=t .
\]
For the form use \(dX\wedge dY=dX\wedge dw/X^2\).
The zero level is smooth and irreducible. On the chart it is the
graph \(X=-F/B\) away from the roots of \(FB\), and on \(X=0\)
the restriction is affine linear with nonzero slope \(A(1)\).

Suppose for some \(\delta\ne0\) that
\[
 f(z)=F(\beta+\delta z)/F(\beta),\qquad
             -\log f(z)=\sum_{j\ge1} d_j z^j,\qquad
                    d_j\ge0,\quad d_1>0.                         \tag{1}
\]
It suffices to check these inequalities through degree \(k-2\)
when \(k>2\), and none is needed when \(k=2\). In the delayed neck
family \(F=(w-1)w^{2k-1},\ \beta=1/(2k),\ \delta=-\beta\), giving
\(f=(1-z)^{2k-1}(1+z/(2k-1))\), which satisfies (1).

**Theorem PlaneFormalTimeGrowth.**
The formal primitive exists through
all orders. For **every** \(F,B\) as above, without (1), the unique
normalized coefficients satisfy
\[
           2i+3(k+1)\le\max_{0\le j\le i}\deg R_j\le n-1+2i .
\]
With (1), they satisfy the sharper equality
\[
                      \deg R_i=n-1+2i\qquad(i\ge0).
\]
Thus the generic time form is always nonexact. The bound \(n+1\)
fails by \(i=\lfloor(3k-4)/2\rfloor+1\) even without (1).
Under (1) the degree bound \(n+1\)
holds at orders zero and one and fails at order two. For the odd
\(k\ge3\) delayed neck family the hypotheses of PlaneCompanionPencil
hold and all derivatives of the time class on the affine zero level
are exact. This special level cannot replace an ordinary level in
the functional constructed in [PlaneFibreDualLift](PLANE_BOUNDARY_DUAL.md#a-functional-on-the-twisted-quotient-from-one-ordinary-level).

### Integrating on the graph

Choose the branch \(X=X(t,w)\) of \(tX^2=BX+F\) with \(X_0=-F/B\).
If \(C_*(z)=1+z C_*(z)^2\) with constant term one, then
\(X=X_0 C_*(-tF/B^2)\). The form on this branch is
\[
    \frac{dw}{B}(1+4tF/B^2)^{-1/2},\qquad
    T(t,w)=\sum_{l\ge0}(-1)^l{2l\choose l}I_l(w)t^l,
      \qquad I_l=\int \frac{F^l}{B^{2l+1}}\,dw .
\]
Each integrand has only the finite pole \(\beta\) and decays as
\(w^{-k}\) at infinity. Integrate its negative powers of \(w-\beta\)
with zero constant. This gives a rational \(I_l\) vanishing at
infinity with pole order at most \((2l+1)k-1\).
In particular all loops on the affine zero fibre, moved off the
finitely many omitted points, have zero time period to every order
under this transport. The expansion converges uniformly on each
compact loop for small \(t\).

We construct polynomials \(Q_i(X,w)\) such that
\[
       T(t,w)=\sum_{i\ge0} t^i Q_i(X(t,w),w),\quad
       \deg_w Q_i<2k,\quad \mathrm{wt}\,Q_i\le (2i+2)k-1,          \tag{2}
\]
where \(\mathrm{wt}(X)=k,\ \mathrm{wt}(w)=1\).
At step \(i\) subtract the earlier terms and take the coefficient
of \(t^i\). This rational function has no finite pole except possibly
at \(\beta\), of order at most \((2i+1)k\), and has growth at
infinity at most \((2i+2)k-1\) in degree. Indeed in \(X(t,w)^j\)
the coefficient at index \(l\) is a constant times
\(X_0^j(F/B^2)^l\), of pole order at most \((j+2l)k\) and growth
at most \(jk\). A previous \(Q_p\) has \(j\le2p+1\).

Remove the pole in blocks by subtracting \(X_0^j a_j(w)\) for
\(j=2i+1,\ldots,1\), choosing \(a_j\) of degree \(<k\) by matching
the first \(k\) coefficients after division by \(X_0^j\) at \(\beta\).
Each subtraction leaves order at most \((j-1)k\). The remainder
is polynomial of degree at most \((2i+2)k-1\). Replace \(X_0\)
by \(X\) in this representation and reduce by \(F+BX\), monic
in \(w\). This preserves the weight bound and gives (2). The
differential equation for this series holds in the completed fibre
ring. Indeed substitution in the graph is injective there, by checking
the first nonzero coefficient on the dense open of the zero level.

For the submersion case there is also a purely algebraic check on the
derivatives. Apply the formal flow of a polynomial vector field taking
\(P\) to \(1\), starting on the zero fibre. The identity \(P=t\) holds
under this flow. Pulling back the primitive coefficientwise gives
regular primitives for all Taylor coefficients of the pulled back
time form. These are the iterated divergence weights divided by the
factorials, by the [period operator calculation](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#a-finite-test-for-the-polynomial-jacobian-equation).

### The coefficient of highest weight

Let \(a_i(w)=[X^{2i+1}]Q_i\), of degree less than \(k\).
We prove that it is nonconstant in general and has degree \(k-1\)
under (1).
Throughout this step equivalence of regular germs means congruence
modulo \((w-\beta)^k\).

Substitute \(t=-z B^2/F\) in (2) with \(z\) a formal variable.
For every coefficient of \(z\), terms with \(X^j\) in \(Q_i\)
for \(j\le 2i\) are regular at \(\beta\). Multiply by \(-B/F\)
to discard them modulo \((w-\beta)^k\). The highest powers now give
\[
   \sum_i (-1)^i F^i a_i z^i C_*(z)^{2i+1}
    \equiv -\frac B F\sum_l {2l\choose l} I_l (B^2/F)^l z^l .
\]
Put \(u=z C_*(z)^2\), so \(C_*=1+u,\ z=u/(1+u)^2\). Divide by
\(1+u\) and take the coefficient of \(u^i\). Thus
\[
 a_i\equiv -\frac{B}{F^{i+1}}
       \sum_{l=0}^i (-1)^l {i\choose l}{i+l\choose l}
                                   I_l(B^2/F)^l .                 \tag{3}
\]
The right hand side is regular at \(\beta\). In fact \(a_i(\beta)=0\),
and if \(F_0=F(\beta)\), its coefficient of \(w-\beta\) is
\[
 F_0^{-i-1}\sum_{l=0}^i
   \frac{(-1)^l {i\choose l}{i+l\choose l}}{(2l+1)k-1}
  = F_0^{-i-1}\int_0^1 v^{k-2} L_i(v^{2k})\,dv ,
\]
using the polynomial \(L_i\) in (4) below. This follows by keeping
only the leading term of each integral. The integral is positive by
the integration by parts below with \(j=k-2\). Thus
\(1\le \deg a_i\le k-1\) with no sign assumption on the input.

For the top coefficient use \(w=\beta+\delta z\) as in (1). Up to the common nonzero
factor \(\delta/F(\beta)^{i+1}\), the coefficient of \(z^{k-1}\)
in (3) is
\[
 [z^{k-2}]\int_0^1 f(zv)^{-i-1}
       L_i\!\left(v^{2k}f(z)/f(zv)\right)\,dv,\qquad
       L_i(u)=\sum_{l=0}^i(-1)^l{i\choose l}{i+l\choose l}u^l .    \tag{4}
\]
Indeed in \(I_l\) the coefficient from \([z^j]f^l\) has denominator
\(j+1-(2l+1)k\). After extracting the overall minus sign, its
reciprocal is represented by integrating \(v^{2lk+k-2-j}\) from
zero to one. The exponent \(k-2-j\) is exactly the degree supplied
by \(f(zv)^{-i-1-l}\) in the product. This proves (4).

Set \(\phi(z)=z f(z)^{-1/(2k)}\), let \(\psi\) be its local inverse,
and change variables to \(\tau=\phi(zv)/\phi(z)\). For real small
positive \(z\) this is increasing between the same endpoints,
by (1) when imposed to all orders. More generally the identity of
power series follows by integrating the transformed convergent
series along the short image path, since each power of \(\tau\)
has a polynomial primitive. In this calculation
\[
 f(\psi(y))^{-i-1}\psi'(y)=\sum_{j\ge0} c_j y^j,\qquad
 c_j=[z^j] f(z)^{(j+1)/(2k)-i-1}.
\]
The last formula follows by changing variable \(y=\phi(z)\) in
the residue for the coefficient. Thus (4) is
\[
 \sum_{j=0}^{k-2} c_j\,
    [z^{k-2-j}] f(z)^{-(j+1)/(2k)}
                    \int_0^1 \tau^j L_i(\tau^{2k})\,d\tau .
\]
The two coefficient factors are positive by (1) and the exponential
series, including in degree zero. For the integral use
\(L_i(u)=(d/du)^i(u^i(1-u)^i)/i!\) by expansion. With
\(p=(j+1)/(2k)\in(0,1)\), integration by parts gives
\[
      \int_0^1 \tau^j L_i(\tau^{2k})\,d\tau
       =\frac{\prod_{l=1}^i(l-p)}{2k\,i!}
                       \int_0^1 u^{p-1}(1-u)^i\,du>0 .
\]
All endpoint terms vanish, at zero by \(p>0\) and at one by the
\(i\)-fold zero. This proves nonvanishing of the highest coefficient.

### Returning to total degree

The coefficient of \(t^i\) remaining before \(Q_i\) is chosen has
growth at infinity at most \(2ik-1\), by the earlier weight bounds
and decay of \(I_i\). Put \(l=\deg a_i\). In \(Q_i(X_0,w)\) the
coefficient polynomial of \(X^{2i}\) must have degree \(k+l\).
Indeed the \(X^{2i+1}\) term has growth \((2i+1)k+l\), while all
powers below \(2i\) have growth at most \((2i+1)k-1\). This forces
precisely the stated degree for cancellation.

Now give \(X,w\) costs \(1,3\) respectively. The maximum cost among
\(Q_0,\ldots,Q_i\) equals \(\max_{j\le i}\deg R_j\). One direction
follows by substituting \(w=X^2Y+X+1\) and reducing by \(P-t\) in
\(y\), which never increases total degree. Conversely substitute
\(Y=(w-1-X)/X^2\) in the \(R_j\). In the Laurent ring this expression
has cost at most one. Divide by the monic polynomial \(F+BX-tX^2\)
in \(w\). Every replacement of \(w^{2k}\) lowers cost, counting \(t\)
as free. The reduced coefficients must agree with the \(Q_j\) up
to scalars. Indeed the completed chart ring is free in the basis
\(1,\ldots,w^{2k-1}\) over the completed Laurent polynomial ring in
\(X\) with parameter \(t\). Equality through order \(i\) follows
from the primitive identity and uniqueness before restricting to the
chart. Scalars cannot affect the positive maximum.

The \(X^{2i}\) term therefore gives a lower bound \(2i+3(k+l)\).
The upper bound \(2i+3(2k-1)\) follows from (2), since only the
power \(2i+1\) has larger \(X\)-degree and its coefficient has
degree below \(k\). This proves both inequalities. Under (1) they
agree with \(l=k-1\). The maximum then increases strictly at every
step, so the stated equality holds for each \(R_i\) individually.

The delayed neck family already has holomorphic nonzero time form on
general levels. Here the point is the exact growth law at the other
level, where even the full series of all periods on the special affine
fibre misses the obstruction.

### Sharpness of the lower bound

For \(F=w^{2k}-1,\ B=-2kw^k,\ \beta=0\) the lower bound is attained
at every order. On the chart \(w\mapsto\zeta w\) for a \(k\)-th root
of unity fixes \(X(t,w)\) and multiplies \(T\) by \(\zeta\).
Indeed the integrals have zero constant at infinity. Therefore each
\(Q_i\) transforms by the same character, by the injectivity on
the formal graph and uniqueness of the reduced \(w\)-basis. Only
\(w,w^{k+1}\) can occur. The top \(X\)-power has coefficient of
degree one and \(X^{2i}w^{k+1}\) has nonzero coefficient. Thus the
maximum cost is \(2i+3(k+1)\), again strictly increasing. This
example is for the formal criterion. No submersion hypothesis on
other levels is asserted.

## Exact controls by monic division

The [checker](verify_plane_formal_time_growth.py) forms the two
Jacobian matrices directly in \(x,y\), without using the integrals,
and solves the successive coefficient systems over the rationals.
It uses reduction modulo 65537 only to select rows of a square block.
The rational solution there is unique and is tested against every
row. From the repository root with Python 3.12.3, SymPy 1.14.0
and python-flint 0.9.0, run

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_plane_formal_time_growth.py
~~~

For the delayed neck formula at \(k=2,3,5\), the cap \(n+1\)
gives degrees \((9,11),(15,17),(27,29)\) respectively and then
inconsistency. With the cap increased to the predicted fifth
coefficient degree at \(k=2,3\), both extremal examples match
through index four. For instance at \(k=3\) the upper sequence
is \(15,17,19,21,23\) and the lower one is \(12,14,16,18,20\).
The coordinate \(y+(x+y^2)^2\) terminates with degree two, as
expected from the companion \(-(x+y^2)\). These are finite checks
of the formulas. The proof at arbitrary order is separate.
