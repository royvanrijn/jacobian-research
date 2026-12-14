# The quartic index and the two components at \(r=0\)

Work in [K1's notation and ordering](KISELEV_POLYNOMIAL_WEYL_FAMILY.md).
The parameter satisfies \([p,x]=[z,q]=h\).
Kiselev's [paper, §§4–5 and 7–8](https://github.com/DaniilKi/a2-weyl-self-embedding/blob/50e34dff92d16033adadd4f8f899552b3b240c81/sources/01-A2-self-embedding.tex)
proves index four in characteristic zero and excludes ambient coordinates
from this particular image. Its positive-characteristic discussion leaves
the index open. The [companion computations](https://github.com/DaniilKi/a2-weyl-self-embedding/blob/50e34dff92d16033adadd4f8f899552b3b240c81/checks/modular-index/README.md)
report tests at 29, 31 and 37. We adapt the symbol proof uniformly and
separate two different rank-one restrictions.

## The index in every characteristic above five

**Theorem K4 (uniform quartic index).** Over a field \(k\) of
characteristic zero or \(p>5\), for every \(h\in k^\times\), K1 is
injective with both division indices four. In positive characteristic
its centre map has generic field degree four. At \(h=0\) the commutative
map has generic degree four in the same characteristics.

K1 is defined over \(\mathbb Z[1/30,h]\). All coefficients in its
construction, including integration of the quartic \(b\), lie in this
ring. The pole cancellations and commutators hold there by injection
into the rational calculation. Thus the original identities specialize
even at small primes above five.

Let \(y=2-3xq\), \(r=xy\), \(c=hr^3\), \(H=K-c/(2y)\).
We have \([H,y]=c\). Over the rational position field \(k(r,y)=k(x,q)\)
one may use \(H,D_0\) as differential generators. Indeed \(H\) is
\(-r^2V/3\) plus a function and \(V,D_0\) are the invertible vector
frame in [QEP1, (15)–(17)](EXACT_POSITION_CENTRALIZER_AND_COMPLETION.md).
In particular \(H,y\) generate a Weyl division ring \(L\) over \(k(r)\)
when \(h\ne0\). The variable \(D=D_0+P\) gives a transverse Ore
extension, since \([D_0,r]=h\), \([D_0,y],[D_0,V]\) belong to \(L\)
and \(P\in L\). Powers of \(D\) are left independent over \(L\).
Clear a common left denominator in \(k(r,y)[H]\), then use the top
power in \(D_0\) in the ordered frame \(H^iD_0^j\). This frame is
independent by the invertible linear change of differential symbols
over \(k(r,y)\). In particular no extraction by factorials is required
in characteristic \(p\).

Use weights \(2,3\) on \(H,y\) over \(k(r)\). The relation lowers
weight, so symbols commute and multiply and extend by quotients to
\(L\). For \(\eta,\xi\) the two independent symbols, the symbols of
\(Z,A,B\) are
\[
 u=\eta^2/\xi,\qquad f=u^2+24\eta,\qquad
 g=u^3+36u\eta+216\eta^2/u
   =\frac{-u^4+6fu^2+3f^2}{8u}.
\]
The term \(c/(2y)\) in \(K\) has lower weight. We recover
\(\eta=(f-u^2)/24,\ \xi=\eta^2/u\), and \(g\) is a reduced rational
function of degree four in \(u\) over \(k(r,f)\). Indeed the numerator
and denominator are coprime. Subtracting an indeterminate times the
denominator gives an irreducible polynomial by primitivity and linearity
in that indeterminate. Thus \(f,g\) are independent and \(1,u,u^2,u^3\)
are independent over \(k(r,f,g)\).

Put \(W=k(r)(A,B)\) in division-ring notation. Since
\([A,B]=5184c\), the independence of \(f,g\) gives a PBW basis for
the polynomial algebra on \(A,B\) with this relation. Every fraction
has symbol in \(k(r,f,g)\). Comparing terms tied for maximum weight
gives right and left independence of \(1,Z,Z^2,Z^3\) over \(W\).
Also \(W=k(r)(S,T)\) by the formulas in K1. The independence of the
ordered monomials in \(S,T\) over \(k(r)\), followed by comparison of
transverse powers of \(D\), proves injectivity for the full map.

For spanning, let \(U=HZ\). The four relations from Kiselev §4 take
the following form with \(c=hr^3\).
\[
 \begin{aligned}
 216y&=B-ZA-12U,&72yZ&=A^2-ZB-12HA-288,\\
 HU&=Z+yA-24yH-12c,&72yH&=12yA-HB+UA+12Z+72c .
 \end{aligned}                                                    \tag{1}
\]
They follow by expanding \(A=Z^2+24H+12c/y\),
\(B=ZA+12HZ+216y\) with \(yZ=H^2-1\),
\(ZH=(H+c/y)Z\), \(Zy=yZ+2cy^{-1}H\).
In the right span of \(1,Z,H,U\), (1) puts \(y,yZ,yH,HU\) and
\(H^2\). Hence \(H\) preserves the span and then so does \(y\)
since \(yU=H(yZ)-cZ\). Nonzero left multipliers preserving this finite
space act bijectively. They and their inverses therefore generate all
of \(L\) on the space, giving right dimension four.

The same right index holds for the full extension by \(D\) as in
[W3's Ore argument](WEYL_INDEX_AND_CENTER_DEGREE.md#a-coordinate-in-rank-two).
In positive characteristic the two indices equal the field degree
on the centre by the \(p^{4}\) rank count in W1. In characteristic
zero W1 gives equality of the two indices after normalizing the
parameter to one by rescaling momenta.

For \(h=0\) use the actual variables \(Z,H\), with
\(H=(A-Z^2)/24\) and \(y=(H^2-1)/Z\). Elimination gives
\[
               B=\frac{-Z^4+6AZ^2+3A^2-1728}{8Z}.
\]
The degree is again four since the numerator at zero is nonzero
in \(k(r,A)\). The transverse variable \(D\) is independent and
recovers \(D_0\) by subtraction. This proves the classical assertion.

Consequently even birational changes of source and target **on the
classical fibre** cannot give the canonical Long map of degree three.
This also excludes regular families of coordinate changes with
birational specializations for which the composition specializes.
For singular changes the generic index four alone would allow a drop
to completed index three. The two indices are distinct invariants.

## A rank-one test on the reducible fibre

**Theorem K5 (component indices).** Let \(k\) have characteristic
zero, \(h\in k^\times\). For any polynomial Weyl tuple
\((r,T,D,S)\) with this exact \(r\), let \(N\) be its right division
index. On the components \(x=0\) and \(y=0\), let \(N_x,N_y\) be the
right indices of the pairs induced by \(S,T\) in the respective
component division rings. Then
\[
                              N\ \ge\ N_x+N_y.                 \tag{2}
\]
For K1 these numbers are \(4,1,2\), respectively. For a bounded
exact-\(r\) lift of the canonical Long tuple, \(N_y\ge2\) over the
generic parameter field. Thus if its polynomial rank-one restriction
on \(x=0\) were proper, it would require \(N\ge7\).

Only the centralizer of \(r\) is being restricted. In particular
\([D,r]=h\) prevents a quotient of the full Weyl algebra by \(r\).
By [QEP1, (18)–(19)](EXACT_POSITION_CENTRALIZER_AND_COMPLETION.md),
this centralizer is \(k[x,q][V;h\Delta]\), where
\(\Delta(x)=3x^2,\ \Delta(q)=2-6xq\). Modulo \(r\) the comaximal
ideals of \(x,y\) give the two factors
\[
 k[q][V;2h\partial_q],\qquad
 k[v,v^{-1}][b;h\partial_v],\qquad v=x^{-1},\quad b=-V/3.
\]
Write \(L\) for the division ring of the centralizer and
\(W=k(r)(S,T)\) inside \(L\). The argument by transverse powers in
K4 applies with \(D-D_0\) in the centralizer. It gives
\(N=[L:W]_r\).

Here is a direct independence argument for (2). Take any finite
independent sets in each component division ring over the corresponding
image field. By common left denominators take them in the respective
component algebras. Lift each element to the centralizer with zero on
the other component. In a right dependence over \(W\) clear right
denominators to get coefficients in \(k[r]\langle S,T\rangle\).
Divide out the common maximal power of \(r\), which is central here.
On either component the specialized pair has scalar commutator \(h\)
and thus gives an injective map of the first Weyl algebra by simplicity.
Independence on each side forces every specialized coefficient to
vanish in that abstract algebra, contradicting removal of the common
power of \(r\). This proves (2), even without assuming finiteness of
the component indices in advance.

For K1 the explicit restrictions are
\[
 \begin{array}{ll}
 x=0:& T=q/64,\qquad S=32V+(32805/16)q^2,\\[2pt]
 y=0:& T=-35v/192+v^{-1}b/72-hv^{-2}/144,\qquad
             S-20736T^2=-36v^2.
 \end{array}                                                     \tag{3}
\]
The first row solves polynomially for both generators. In the second,
the image division ring is generated by \(T,v^2\), with
\([T,v]=h/(72v)\). Its right span with basis candidates \(1,v\)
is preserved by \(v,T\), hence exhausts the ambient division ring
since one can recover \(b\). The involution \(v\mapsto-v,\ b\mapsto-b\)
fixes \(T,v^2\) and excludes \(v\), proving index two.
By [W2](WEYL_INDEX_AND_CENTER_DEGREE.md#transfer-with-the-same-number-of-sheets)
no identification of this **whole** division ring with the first Weyl
division ring over \(k\) makes that pair polynomial. The assertion
about the whole ring matters, since the smaller pair by itself
generates an abstract Weyl algebra. W3 also excludes descent by
matching any two polynomial Weyl coordinates for K1. Kiselev §7 gives
a stronger exclusion for the original image by local nilpotence.

Finally take \(k=k_0((h))\) for a bounded exact-\(r\) Long lift.
On \(x=0\) the classical pair is \(S=q,\ T=-V/2+5q^2/2\).
In the canonical grading of [the scalar jet problem](GRADED_LONG_CAP27_FULL_OBSTRUCTION.md)
these are already the exact restrictions. Indeed \(q,V,h\) have
weights \(1,2,3\) there and \(S,T\) have weights \(1,2\).
On \(y=0\), the [Long chart](QUINTIC_PHASE_AND_BRANCH_OBSTRUCTION.md)
has \(r=0,\ a=b/v+3v\) classically. Hence
\[
                   s=4a+2v,\quad t=(-a^2-va)/2,\quad
                   s^2+32t=4v^2.
\]
The classical image is \(k_0(s,v^2)\subset k_0(s,v)\) of index two.
The two lifts \(1,v\) remain independent over the quantum image
division ring. Clear right denominators in a relation, remove the
common minimum \(h\)-valuation of the coefficients in the ordered
\(S,T\) polynomials, and reduce. Algebraic independence of \(s,t\)
gives the contradiction. Thus \(N_y\ge2\), and W2 on the polynomial
component proves the claimed lower bound if that component is proper.
No proper component is exhibited.

## Exact controls

Run
`python3 research/dixmier/dixmier-formal-lifting/check_kiselev_fibres.py`
from the repository root with Python 3.12 and the standard library.
The [checker](check_kiselev_fibres.py) uses K1's Laurent recurrence
over \(\mathbb Q[h]\) to check (1), (3), the brackets on the components
and the classical quartic. It tests a missing quantum correction as a
negative control. The index, reduction and independence arguments are
written proofs. No external formalization is used.
