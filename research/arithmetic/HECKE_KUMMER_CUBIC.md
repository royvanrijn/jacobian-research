# Cubic maps to the 431 gluing curve

For the [original degree-two gluing](HECKE_KUMMER_GLUING.md#two-explicit-curves) write
\[
\begin{gathered}
 F(x)=x^3-139x-634,\qquad x(s)=-19321/2536+s^2/634,\\
 f(s)=8s^3-556s^2-38642s-530029,\qquad g(s)=-f(-s),\\
 D:\quad Y^2=P(s)=F(x(s))=f(s)g(s)/(64\cdot634^3).
\end{gathered}
\]
The two triples of branch points are \(\{r_i\}\) and \(\{-r_i\}\),
where \(f(r_i)=0\). Write \(B\) for their union. The action is the
same full \(S_3\) on both triples since \(f\) is irreducible modulo
three and its discriminant is \(-2^{22}317^2\cdot431\).

**Theorem (Cubic rigidity for the 431 gluing).**
If \(s,t\in\mathbb Q(z)\), \(\deg s=3\), then
\[
          P(s)/P(t)\in\mathbb Q(z)^{\times 2}
          \quad\Longleftrightarrow\quad t=s\ \text{or}\ t=-s .
\]
There is no degree restriction on \(t\). In particular a pair of
maps over \(\mathbb Q\) from a hyperelliptic curve to \(D\), one
of degree three, cannot induce a surjection onto \(JD^2\).

The key constraint comes from counting coincidences of the two maps
upstairs. A match of branch points contributes to **both** choices of
sign of the ordinate. Meanwhile the parity of the correspondence on
two-torsion forces one of the two coincidence counts to be small.
In bidegree \((3,3)\) this leaves just the correspondence matching
each triple in full. The proof for this bidegree uses no finite-field
search. The last two degrees require a reduction argument at 11.

## The odd fibres

Let \(W\) be the places of the parameter line appearing with odd
multiplicity in \(s^*B\). Poles of \(s\) make even contributions to
the divisor of \(P(s)\). Thus \(W\) must also be the odd part of
\(t^*B\). A cubic on the line has total ramification four. Over \(B\)
it has either six fibres of type \(111\), or three of type \(111\)
and a whole triple of type \(21\). Indeed a type \(3\) triple would
already cost six. Hence \(|W|=18\) or \(12\), excluding constant
\(t\). The smooth double cover \(C\) defined by \(y^2=P(s(z))\) has
genus eight or five respectively. The square identity gives maps
\(p,q:C\to D\) of degrees \(3,k=\deg t\) by using \(y\) and a
rational multiple of \(y\). Riemann–Hurwitz for \(q\) gives
\(k\le7\) or \(k\le4\), respectively. In any fibre of \(t\) the
number of odd entries is at most \(k\) and congruent to \(k\) modulo two.

This also covers maps from a given hyperelliptic curve. Each
nonconstant map to \(D\) commutes with the hyperelliptic involutions.
Indeed the images of a conjugate pair have constant class in
\(\operatorname{Pic}^2(D)\), since the genus-zero quotient has constant
map to the Picard variety. The varying divisors must form the canonical
pencil by Riemann–Roch. A degree-three descended map to the line
splits even a genus-zero quotient initially given as a conic, since
a degree-three fibre minus an anticanonical divisor of degree
two gives a rational class of degree one. The two anti-invariant
ordinates have invariant ratio. For \(t=\pm s\) the ordinates agree
up to sign, so \(q\) differs from \(p\) by an automorphism of \(D\).
The Jacobian image then lies in a graph.

Assume from now on that \(t\ne\pm s\). The map \((s,t)\) is
birational onto its image. Otherwise the prime degree of \(s\)
gives \(t=R(s)\) with \(\deg R\le2\). The odd part of \(R^*B\)
must equal \(B\), since a point has an odd-multiplicity preimage under
a cubic. A quadratic has no critical value in \(B\) by Galois
invariance, giving twelve odd points. A linear \(R\) permutes \(B\)
equivariantly. It acts on the first triple as the identity or as
negation, determining it on the line. Both are excluded.

## Two-torsion and coincidences

Record one edge for each \(w\in W\) from the signed label of \(s(w)\)
to that of \(t(w)\). Group the resulting matrix by the two signs.
Each of the four blocks \(M_{\epsilon\eta}\) has constant diagonal
and constant off-diagonal by \(S_3\). With \(I\) the identity, \(J\)
the all-ones matrix of size three and \(U=J-I\), the possible blocks
and their data are

| Block | Row sum | Diagonal entry \(d\) | Scalar \(\beta\) on even vectors modulo two |
|---|---:|---:|---:|
| \(0\) | 0 | 0 | 0 |
| \(I\) | 1 | 1 | 1 |
| \(2I\) | 2 | 2 | 0 |
| \(U\) | 2 | 0 | 1 |
| \(3I\) | 3 | 3 | 1 |
| \(J\) | 3 | 1 | 0 |

Put \(\tau(s,Y)=(-s,Y)\) and let \(\iota\) change the ordinate sign.
On the two elliptic subvarieties of \(JD\), \(\tau\) acts by
\((1,-1)\). The endomorphism \(q_*p^*\) acts by integers \(m,n\),
since the [factors are nonisogenous](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499)
and rational elliptic endomorphisms are scalar. They have the same
parity because the subvarieties intersect in their matched two-torsion.
Thus
\[
                q_*p^*=a+b\tau,\qquad
                a=(m+n)/2,\quad b=(m-n)/2 .
\]
Each triple gives a plane in \(JD[2]\) by even subsets, or equivalently
differences of Weierstrass points within the triple. These two planes
are complementary. Indeed the fifteen unordered pairs yield distinct
nonzero classes by uniqueness of the effective representative of a
noncanonical degree-two class, after subtracting the canonical class.
The involution \(\tau\) interchanges the planes preserving the indices.

On such a difference \(q_*p^*\) is computed by the edge matrix
modulo two. Over a branch label every odd multiplicity contributes
one Weierstrass point modulo hyperelliptic fibres. An even multiplicity
contributes only conjugate pairs, which push to canonical divisors.
Subtracting the two fibres leaves precisely the parity calculation.
In each target triple the resulting subset is even by equality of the
block row sums. On even vectors \(J\) acts as zero. Consequently
\[
 \beta_{++}=\beta_{--}=a\bmod 2,\qquad
 \beta_{+-}=\beta_{-+}=b\bmod 2 .                                \tag{1}
\]

The coincidences of \(q\) with \(p,\iota p\) have respective degrees
\(3+k\mp4a\), and those with \(\tau p,\iota\tau p\) have degrees
\(3+k\mp4b\). For clarity, for two maps \(p',q\) the pullback of
the diagonal has degree
\(\deg p'+\deg q-\operatorname{Tr}(q_*p'^*|H^1(D,\mathbb Q))\).
Over the complex numbers take a symplectic basis \(e_i,f_i\)
of \(H^1\). The mixed part of the diagonal is
\(\sum_i(f_i\otimes e_i-e_i\otimes f_i)\), as is checked by pairing
with basis products. Its pullback integrates to minus the trace by
adjunction. Each elliptic factor contributes twice its scalar.
The four intersections are proper by \(t\ne\pm s\). A diagonal entry
within a block counts three times, once per root, in each relevant
intersection. Hence
\[
 3(d_{++}+d_{--})\le3+k-4|a|,\qquad
 3(d_{+-}+d_{-+})\le3+k-4|b| .                                  \tag{2}
\]

Here is the complete enumeration. We can exchange either pair of
signs by negating one parameter.

* A block \(3I\) would require \(9\le3+k-4\), impossible.
  A short block row \((I,0)\), in the twelve-point case, forces
  the other row to be \((2I,I)\) by (1). Then \(6\le k-1\)
  contradicts \(k\le4\).
* With both row sums three, \((I,2I)\) again forces \((2I,I)\).
  This would require \(12\le3+k\).
* A first row \((J,0)\) forces the other to be \((0,J)\) or
  \((J,0)\). The latter needs \(k=6\) by the column sums. The
  omitted triple would have only even multiplicities under \(t\).
  Sending its three values to \(0,1,\infty\) makes the transformed
  \(t\) and its difference from one squares over \(\overline{\mathbb Q}(z)\).
  This requires \(4\mid k\), since the functions \(T,T-1\) have
  independent squareclasses on the target line.
* A first row \((I,U)\) forces \((I,U)\) or \((U,I)\).
  The former has column sums two and four, the latter sums three
  and three with \(6\le k-1\) by (2).

The remaining arrays, with \(s\) indexing rows, are
\[
 \begin{array}{c|c|c}
  A & \left(\begin{smallmatrix}J&0\\0&J\end{smallmatrix}\right)& k=3,5,7\\
  B_1 & \left(\begin{smallmatrix}I&U\\I&U\end{smallmatrix}\right)& k=4,6\\
  B_2 & \left(\begin{smallmatrix}I&U\\U&I\end{smallmatrix}\right)& k=7 .
 \end{array}                                                     \tag{3}
\]
All eighteen edges now have distinct ordered pairs of labels.
For completeness, the remaining possible partitions over each triple
are shown below. Exponents denote repeated parts.

| Case | Over \(r_i\) | Over \(-r_i\) | Ramification budget after the minimum over \(B\) |
|---|---|---|---:|
| \(A,3\) | \(1^3\) | \(1^3\) | 4 |
| \(B_1,4\) | \(2\,1^2\) or \(3\,1\) | \(1^4\) | 3 |
| \(A,5\) | \(2\,1^3\) | \(2\,1^3\) | 2 |
| \(B_1,6\) | \(2^2\,1^2\) | \(2\,1^4\) | 1 |
| \(A,7\) or \(B_2,7\) | \(2^2\,1^3\) | \(2^2\,1^3\) | 0 |

Indeed \(r\) odd entries in degree \(k\) cost at least
\((k-r)/2\) units of ramification, with equality only for ones
and twos. Any excess costs at least three across an orbit.

## The low degrees

Let \(H(S,T)\) cut out the image on the two parameter lines. Its
bidegree is \((k,3)\) by birationality. We use binary forms in each
variable, displaying them in affine coordinates.

**Array \(A\), \(k=3,5\).** At a root \(r_i\) the row \(H(r_i,T)\)
is proportional to \(f(T)\), and at \(-r_i\) it is proportional to
\(g(T)\). Thus \(H\) modulo the span of \(f(T),g(T)\) has coefficients
of degree at most five vanishing at six values of \(S\). It vanishes
identically in this quotient. The equation is therefore
\[
           h(T)=R(S),\qquad h=f/g,\quad \deg R=k .
\]
There are no common factors of the two coefficients by irreducibility.
The cubic \(h\) has four distinct simple critical values away from
zero and infinity. Indeed \(\operatorname{disc}_S(f(S)-v g(S))\)
is a squarefree quartic with nonzero constant and linear terms.

Over a critical value of \(h\), a point of multiplicity \(e\) for
\(R\) contributes one to the ramification of the projection to \(S\)
exactly when \(e\) is odd. This follows by normalizing the local model
\(u^2=v^e\) on the ramified sheet. With the sums taken over the four
fibres of \(R\), rationality gives
\[
      4=4k-2\sum\lfloor e/2\rfloor
          \ \ge\ 4k-2\sum(e-1)\ \ge\ 4 .
\]
Thus all ramification of \(R\) lies over these four values and is
simple. In particular its zeros and poles are simple. Since
\(P\) has the squareclass of a constant times \(h\), the odd part
of \(R(s(z))\) is \(W\). The cubic \(s\) has only four units of
ramification, so the \(2k\) distinct zeros and poles of \(R\) give
at least \(6k-8\) odd points upstairs. This excludes \(k=5\).

When \(k=3\) the array gives \(R=c h\) for \(c\in\mathbb Q^\times\).
Multiplication by \(c\) permutes the four critical values, so \(c=\pm1\).
The nonzero linear term of the quartic excludes \(-1\). But
\(h(T)=h(S)\) contains the diagonal, contradicting irreducibility.
Indeed its residual component is the
[elliptic ordered fibre](HECKE_KUMMER_TWISTS.md#the-ordered-fibre).
This settles bidegree \((3,3)\).

**Array \(B_1\), \(k=4\).** The two rows at \(S=\pm r_i\) are
proportional to
\[
                    L_i(T)=(T-r_i)\prod_{j\ne i}(T+r_j).
\]
These three cubics are independent by evaluation at \(-r_j\).
The odd part in \(S\) of \(H\) is \(S(V(T)+S^2 W_0(T))\).
The three values of \(V+S^2W_0\) at \(r_i^2\) lie on the respective
lines spanned by \(L_i\). Interpolation gives a linear relation
with all coefficients nonzero among these three values, so all vanish.
The image is invariant under \(S\mapsto-S\), giving a nonidentity
involution on its normalization, the parameter line. In each fibre
\(t=r_i\) it interchanges the two odd points with \(s=\pm r_i\).
Their equal odd multiplicities must be one, leaving a unique double
point of the fibre fixed by the involution. This gives three fixed
points on the line, impossible.

## Why reduction at 11 keeps all the marks

It remains to exclude \((B_1,6),(A,7),(B_2,7)\). We give the
specialization argument since a search over a residue field alone
could lose maps by cancellation. The sextic is separable modulo 11
and \(f\) remains irreducible. Every mark is determined by its pair
of labels in (3), so all marks lie in the unramified cubic extension
of \(\mathbb Q_{11}\) by Hensel lifting the roots of \(f\). The
three marks labelled \((r_i,r_i)\) may be put at \(z=r_i\) by a
unique fractional linear transformation over \(\mathbb Q\), by
Galois equivariance. Use this normalization throughout.

Work over an algebraic closure of \(\mathbb Q_{11}\). A choice of
coordinate up to \(\mathrm{PGL}_2\) over the valuation ring will be
called a chart. Its directions are the residue classes on the
projective line in that coordinate. Write \(t\) by integral binary
forms with a unit coefficient and reduce, cancelling their common
factor. Consider the charts where the resulting map has positive
degree \(e\). If the common factor has multiplicity \(b\) in
a direction, the number of marks there modulo two is the multiplicity
in the reduced pullback of \(B\) modulo two. Indeed the common
factor contributes \(6b\), and specializing a split binary form
adds the multiplicities of its roots in each direction. All
characteristic-zero points outside \(W\) contribute evenly.
Riemann–Hurwitz in the residue field, where \(e\le k<11\), gives at least
\[
                   6e-2(2e-2)=2e+4                              \tag{4}
\]
directions with odd counts. In particular each such chart separates
some three marks. It is the chart given by sending that triple to
\(0,1,\infty\), since a triple with distinct reductions is taken
there by an integral projective transformation of unit determinant.
There are finitely many of these charts. They are defined over the
unramified cubic extension.

We need two elementary bounds for the number \(h_0\) of positive
degree charts and their degrees \(e_v\).
\[
                 \sum_v e_v\ge k,\qquad
                 \sum_v(2e_v+4)\le18+2(h_0-1).                   \tag{5}
\]

For the first bound choose a finite integral target value \(b_0\)
avoiding critical values, with residue distinct from the reduction
of \(t(\infty)\) and from the images under all reduced maps of the
zeros of the respective cancelled factors. These exclude only
finitely many residues. Write \(t=A_0/B_0\) in the initial affine
coordinate. For each of the \(k\) distinct finite roots \(\xi\) of
\(A_0-b_0 B_0\), expand \(A_0-b_0 B_0\) and \(B_0\) around \(\xi\).
For a polynomial with coefficients \(c_i\) in \(z-\xi\) take the
maximum of \(|c_i|\rho^i\). For small radius \(\rho\) the numerator
maximum is strictly smaller than the denominator maximum, and for
large radius it is at least as large by the choice at infinity.
At first equality the radius belongs to the value group, by the
monomial formulas. In the coordinate \((z-\xi)/\lambda\) with
\(|\lambda|=\rho\), the reduced numerator for \(t-b_0\) has
**higher** order at zero than the reduced denominator. Indeed the
smallest maximizing exponent on either side governs the maximum
immediately below equality. After cancellation the map is therefore
nonconstant and sends the direction of \(\xi\) to \(\bar b_0\).
By the choice of \(b_0\) there is no common factor in that direction.
Each chart can account for at most \(e_v\) of the roots, proving the bound.

For the second bound use the tree of residue classes separating the
eighteen marks. Explicitly one can send one mark to infinity and
take the finite closed disks spanned by pairs of the other marks,
ordered by inclusion, with the marks as leaves and infinity attached
at the largest disk. Disks are nested or disjoint. The chart of
a disk is obtained by translating its centre and scaling its radius
to one. The directions containing marks correspond to the incident
branches, including the direction outside the disk. These disks
include every chart separating three marks. Indeed one can use an
integral change of coordinate on the chart taking the distinguished
mark to infinity. The resulting affine coordinate sends some two
other marks to integral points with unit difference, giving exactly
the chart of their disk. In the subtree
spanned by the \(h_0\) selected vertices, the sum of their valencies
is at most \(2(h_0-1)\), as all other vertices of that subtree have
valency at least two. Directions outside the subtree at selected
vertices contain disjoint sets of marks. This gives (5) using (4).

Consequently \(h_0\le8-k\). For \(k=6\), equality with two charts
would force the directions joining them to have odd counts at both
ends. The Galois action on the charts factors through a group of
order three, so both vertices and their joining directions would be
fixed. Each joining direction would map to a Frobenius-fixed point
of \(B\), impossible. Here evaluation after cancellation is equivariant
even when the chart coordinate was chosen over the extension, since
coordinate changes representing the same chart reduce to automorphisms.

Thus there is one chart of full degree. It has at least
sixteen directions with odd counts. Any loss from
eighteen occurs in multiples of three by Frobenius on the six target
labels, so there is no loss. The normalized marks \(r_i\) already
have distinct reductions in the initial chart. Hence that is the
unique positive degree chart, and **all eighteen marks stay distinct**.
The cubic \(s\) also retains its degree. Its constant reduction after
cancellation would be rational over \(\mathbb F_{11}\), hence outside
\(B\), with at most three directions available for marks. A positive
degree drop would give a repeated factor in the reduced sextic
pullback, whose eighteen roots are distinct.

## Finite exclusion and verification

Put \(u\) equal to a root of \(f\bmod11\), \(v=u^{11}\) and
\(w=v^{11}\). All marks are finite because the reduced maps are
rational over \(\mathbb F_{11}\) and no label lies in that field.
Write \(s=A/B_0\) over \(\mathbb F_{11}\) with monic denominator
of degree at most three. Normalization gives
\[
                  A=(zB_0\bmod f)+c f,\qquad c\in\mathbb F_{11}.
\]
Keep coprime pairs of full degree. The two fibres over \(u,-u\)
must split completely with distinct points in \(\mathbb F_{11^3}\).
Order the first with \(u\) first, and order the second arbitrarily.
The resulting six entries \(Z_i\) represent all Frobenius orbits.
For each of the \(2!\,3!\) orders impose \(t(Z_i)=Y_i\) by linear
equations in the numerator and denominator of degree at most \(k\).
The table gives the exact counts over all orders.

| Case | \(Y\) | Nonzero kernel | Coprime, full degree | Square residual |
|---|---|---:|---:|---:|
| \(B_1,6\) | \(u,-v,-w,u,-v,-w\) | 2 | 2 | 0 |
| \(A,7\) | \(u,v,w,-u,-v,-w\) | 7 | 6 | 0 |
| \(B_2,7\) | \(u,-v,-w,-u,v,w\) | 12 | 10 | 0 |

There are 14508 normalized cubics, of which 1089 pass the splitting
test. A coprime pair of full degree must span the kernel. Its cross
product with any solution vanishes at eighteen distinct points and
has degree at most \(2k<18\). For a surviving pair divide its binary
sextic pullback by that of \(s\). The quotient must be square up to
a constant, by the parity of the specialized divisors. Testing the
monic associate suffices. No pair passes. This proves the theorem.
\(\square\)

Run the [exact checker](hecke-slice-profiles/replay/kummer_cubic_431.gp)
with PARI/GP 2.15.4 from the repository root.

    gp -qf research/arithmetic/hecke-slice-profiles/replay/kummer_cubic_431.gp

Require no errors and the final pass message. The checker verifies
the sextic and critical-value inputs and the complete finite table.
It accepts the diagonal cubic as a control and rejects changing one
orbit of its prescribed values. The orbit argument and specialization
bounds are written proofs. Verification is internal. Independent
replay, external review and formal verification remain open.

Together with the [quadratic obstruction](HECKE_KUMMER_TWISTS.md#why-a-quadratic-first-parametrization-cannot-work),
this leaves both degrees at least four for the paired route. The
[parameter criterion](HECKE_KUMMER_TWISTS.md#a-criterion-for-other-primes)
also permits four elliptic maps outside this construction. Neither
individual local density at every sufficiently large prime nor
simultaneous approximation in the full Brauer–Manin set follows here.
