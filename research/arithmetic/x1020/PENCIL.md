# The degree-20 pencil and its ordered sections

The [rank-17 curve](README.md) is the generic fibre of the following
pencil on the [X1020 source](../x948-x1020/README.md). We give the
argument separately because the height and rank checks alone would
not identify a particular pencil or the order of its generators.

[The pencil input](pencil.json) retains four numerators, their quartic
relation, the oriented nodal tangent data and the integral change of
divisor basis. [pencil.py](pencil.py) checks the source geometry.
[maps.py](maps.py) checks the cubic conversion and the section labels.
The code adapts the local expansions, pointed cubic and component traces
of the [archived calculation](README.md). The argument below verifies
base point freeness directly and uses an injective linearization to
identify the lifts.

## Divisors on the source

Write $y^2=x^3+f(t)x+g(t)$ for the original equation and $P=(a,C)$
for its marked point. The degree-24 discriminant, nonvanishing of $f$
at its roots and the split tangent checks give a K3 surface with four
reducible fibres on the minimal resolution. See
[Schütt–Shioda §4.3](https://arxiv.org/pdf/0907.0298) for multiplicative
reduction. Denote the class of a fibre by $F$, the old zero by $O$ and
the chain of components away from $O$ by $\Theta_{i,j}$, in the order
in the following table.

| Location | Type | Component met by $P$ | Coefficients $c_{i,j}$ for $j=1,\ldots,n-1$ |
| --- | --- | ---: | --- |
| $\lambda$ | $I_3$ | 0 | 7, 10 |
| 1 | $I_3$ | 1 | 6, 11 |
| $\mu$ | $I_4$ | 0 | 5, 9, 10 |
| 0 | $I_{10}$ | 5 | 9, 16, 22, 25, 27, 26, 22, 17, 9 |

The two sections meet once, at infinity, since $t^{-4}a$ has a pole of
order two there. In the ordering $F,O+F$, the 16 chain components above,
then $O+3F-P$, the Gram matrix consists of a hyperbolic plane, the four
negative Cartan blocks and a last vector of square $-6$. Its only nonzero
cross terms are $-1$ with the two marked nonidentity components in the
table. Put

$$
 D=40F+19O+P-\sum c_{i,j}\Theta_{i,j},\qquad H=D+O,\qquad
 Z=\Theta_{\mu,1}.
$$

The checker finds $D^2=0$, $D\cdot F=20$, $D\cdot O=3$, $D\cdot Z=1$,
$H^2=4$ and $H\cdot O=1$. The intersection of $D$ with every old
fibre component is strictly positive, including the identity component
obtained by subtracting each chain from $F$.

## Pole bounds and local expansions

The four forms $N_i=A_i(t,x)+yB_i(t,x)$ have entries
`[[t exponent, x exponent, y exponent], coefficient]`. Set
$h_i=N_i/(x-a)$. Their weighted degrees for weights $(1,4,6)$ are at
most 46. At infinity $x-a$ has vertical pole order six, leaving at most
40. At $O$, the first two numerators have pole order at most 21 and
the other two at most 22. Dividing removes two orders there. Each exact
identity $A_i(t,a)=C B_i(t,a)$ cancels the pole along $-P$.
At $P$ the pole is at most simple.

For each marked fibre take $s=t-t_i$, $3\rho^2+f=0$ on the critical
branch through the node, $\delta^2=3\rho$, and $h=\rho^3+f\rho+g$
of order $n$. Locally $UV=h$ with
$U=y+(x-\rho)\sqrt{3\rho+x-\rho}$ and $V$ given by the opposite sign.
At the generic point of component $j$ use $U=s^jz$, $V=h/(s^jz)$.
These are the successive charts of the resolution of $UV=s^n$
after absorbing a unit. The order of $U$ on $P$ gives the marked index
when $P$ passes through the node. Choose the tangent sign at 1 so this
order is one. At 0 it is five for either sign.

Putting $W=(U-V)/2$, formal inversion gives
$$
 y=(U+V)/2,\qquad
 x=\rho+\sum_{k\ge1}\frac1k\binom{-k/2}{k-1}W^k\delta^{2-3k}.
$$
Indeed $W=X\sqrt{3\rho+X}$ for $X=x-\rho$. The checker also substitutes
the expansion back into the surface equation. For each chart it verifies
the order $d$ of $x-a$ and vanishing of every numerator to order at
least $c_{i,j}+d$. It retains the leading restrictions for the trace
calculation. For precision $N=c_{i,j}+d+1$, every term $s^i z^j$
has $|j|\le i$. The substitution $q^{(2N+1)i+j}$ separates all terms
with $i<N$ and truncation at $2N^2$ discards all higher orders.
This proves $h_0,h_1\in L(D)$ and $h_i\in L(H)$ for all four forms.

## The pencil and cubic

The four functions are independent by a rank-four minor at $t=2$
modulo 1013. The first two have no common horizontal fixed component
in $|D|$. To see this, take the norms
$A_i^2-(x^3+fx+g)B_i^2$ of the first two numerators in $x$.
Both have degree 21 with that degree preserved in the same specialization.
Their specialized monic gcd is exactly $x-a(2)$, so the generic gcd,
already divisible by $x-a$, has degree one. At $P$ at least one
numerator is nonzero generically. At $-P$ the simple common norm factor
means that after the cancellation at least one function is nonzero.
The pole order 21 also rules out a fixed $O$.

Any remaining fixed divisor $B$ would be vertical for the old fibration,
so $B^2\le0$ by the fibre intersection matrices and $D\cdot B>0$.
This would imply $(D-B)^2<0$, impossible for a pencil without fixed
components. With $D^2=0$ the two members can have no base point either.
The resulting map $u=N_1/N_0$ has a section $Z$ since $D\cdot Z=1$.
Thus its Stein factor has degree one, and the smooth generic fibre
has genus one by adjunction.

On that fibre the four sections of $H$ restrict to a system of degree
three. The kernel of restriction to any smooth member has dimension
$h^0(O)=1$ because $O^2=-2$. The four independent sections therefore
give the complete plane cubic embedding, with coordinates
$[Z_c:X:Y]=[N_0:N_2:N_3]$. The restriction to $Z$ gives $[1:0:0]$.
Each recorded quartic term is a monomial in $N_0,N_1,N_2,N_3$.
The checker verifies their sum is zero in the source coordinate ring
after reducing $y^2$. Encoding $t=z,\ x=z^{185}$ is faithful here because
the weighted degree is at most 184. Substitute $N_1=uN_0$ and divide by
$N_0$ to obtain

$$
 F_c=Z_c^2L(X,Y)+Z_c Q(X,Y)+C_3(X,Y)=0.
$$

## Conversion to the recovered equation

Write $L=l_1X+l_2Y$. With $X=T-l_2$, $Y=l_1$ on a dense chart and
$V=2LZ_c+Q$, the cubic becomes
$V^2=Q^2-4LC_3=aT^4+bT^3+cT^2+dT+q^2$. Here $q=-Q(-l_2,l_1)\ne0$.
The branch at the origin has this sign since on the cubic
$2LZ_c+Q=-Q-2C_3/Z_c$. Set

$$
 x_0=\frac{2q(V+q)+dT}{T^2},\qquad
 y_0=\frac{4q^2(V+q)+d(V+3q)T+2qcT^2+qbT^3}{T^3}.
$$

Then $y_0^2=x_0^3+cx_0^2+(bd-4q^2a)x_0+q^2b^2+ad^2-4q^2ac$.
The inverse is
$T=(2qy_0+dx_0+2q^2b)/(x_0^2-4q^2a)$,
$V=(x_0T^2-dT-2q^2)/(2q)$ and
$Z_c=(V-Q)/(2l_1T)$. The checker proves the identities after clearing
denominators and reducing modulo the universal quartic. It verifies
that $w=(9x_0+3c)/l_1^2$, $v=27y_0/l_1^3$ give precisely the recovered
Weierstrass equation in $u$, with $Z$ as zero. These substitutions give
the same generic fibre. The minimal K3 surfaces are therefore isomorphic.

`maps.from_source(t,x,y)` evaluates the forward map in the compact
model. Set `original=True` for $(u,w,v)$. The maps are defined on
dense charts and can have poles. `Projection.inverse` returns the
plane cubic coordinates. The full determinant formulas for recovering
old $(t,x,y)$ from a point on the new curve are outside this implementation.

## Identification of all 17 labels

The rows of `transport` are $D,Z+D,v_1,\ldots,v_{17}$ in the source
order above. The matrix is unimodular and the Gram matrix becomes a
hyperbolic plane plus $-G$ for the [verified height matrix](README.md).
The classes $Z+2D+v_i$ have square $-2$, fibre degree one and intersection
zero with $Z$. By K3 Riemann–Roch each is effective, since its negative
has negative fibre degree. The new fibres are irreducible. Any effective
representative consists of a section and possibly fibres, whose presence
would raise its square above $-2$. Thus these are actual sections, unique
in their classes and defined over $\mathbb Q$. Disjointness from $Z$
gives polynomial coordinate bounds $(4,6)$ on the recovered minimal model.

A horizontal curve gives a point by summing its intersections with the
generic fibre using the elliptic group law. Its last 17 coordinates in
the transported basis are the coordinates of this trace under the
section correspondence ([Schütt–Shioda `6 and 11](https://arxiv.org/pdf/0907.0298)).
The checker uses the 16 nonidentity old components except $Z$, adds the
identity component at $\mu$, then adds $O$. The 17 trace rows form a
unimodular matrix. The identity component is parametrized by
$x=z^2-2\rho(0)$, $y=z(z^2-3\rho(0))$. The other component restrictions
come from the expansions above. The trace of $O$ is the sum of a line
section because $H=D+O$. Taking the tangent at the cubic origin gives
twice the origin and the residual point on the branch $T=0,V=-q$.

To check the labels, specialize at $u=0,1,2,4,6,9,10$ modulo 1013.
For component forms $n_i(z)$ the algebra of $n_1-u n_0$ has the expected
degree, is étale and has all the required denominators invertible.
Thus intersection and the elliptic sum specialize at these samples.
The checker writes the resulting divisor as $U(w)=0$, $v=V(w)$ by
verifying that powers of $w$ form a basis. For degree greater than one,
intersect the graph of $V$ with the elliptic equation. The whole intersection
sums to zero, so the original sum equals the negative of the residual sum.
Replace $U$ by the monic associate of $(w^3+A_u w+B_u-V^2)/U$ and $V$
by its negative modulo the new $U$. The checker verifies exact divisions
and strict degree decrease. Applying the inverse trace matrix gives
all 17 stored points at every sample, in particular the first equals
minus the second component of the old $I_{10}$.

Finally, these finite comparisons determine the labels in characteristic
zero. All samples have smooth reduction and affine trace sums after
the basis change. Hence each unknown marked pair takes 1013-integral
values there. The Vandermonde determinant is a unit, so the degree bounds
imply coefficientwise integrality and congruence with the stored pair.
For each reduction the linearization

$$
 (\delta w,\delta v)\longmapsto 2v\,\delta v-(3w^2+A_u)\delta w
$$

has rank 12 on pairs of degrees at most $(4,6)$. If two lifts differed,
divide their difference by the largest common power of 1013 and reduce.
Subtracting the curve equations puts a nonzero pair in this kernel, a
contradiction. Thus the original ordering is certified over $\mathbb Q(u)$.
