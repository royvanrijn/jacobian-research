# A polynomial Weyl family from Kiselev's second-algebra embedding

Daniil Kiselev's [*A proper self-embedding of the second Weyl algebra*](https://doi.org/10.5281/zenodo.24897505)
gives the counterexample at \(h=1\). We use
[§§1–3 of the source at commit 50e34df](https://github.com/DaniilKi/a2-weyl-self-embedding/blob/50e34dff92d16033adadd4f8f899552b3b240c81/sources/01-A2-self-embedding.tex)
for the operators and the reducible first position. Below the parameter
remains indeterminate. An exact polynomial calculation proves the
relations and cancellation of poles simultaneously. We then specialize
and rescale to address two different boundedness questions. The
calculation uses neither the external Lean files nor any assertion about
division-ring indices.

## The family

**Theorem K1.** In the finite PBW algebra over \(\mathbb Q[h]\) on
\(x,q,p,z\), with \([p,x]=[z,q]=h\) and remaining unordered generator
pairs commuting, the tuple \(F=(r,T,D,S)\) below defines an
endomorphism of spatial degree at most \(68\). Its first coordinate is
\(r=x(2-3xq)\). At \(h=0\) it gives a noninvertible polynomial
symplectic frame of affine four-space.

Use \(y=2-3xq\), \(r=xy\), and set
\[
 V=3x^2p+(2-6xq)z,\qquad
 D_0=\tfrac12(1+3xq)p-3q^2z .
\]
Work initially with rational functions of \(x,q\) as coefficients,
equivalently of \(x,y\) since \(q=(2-y)/(3x)\). The original algebra
injects by the PBW basis. Put
\[
\begin{aligned}
 b&=1-\tfrac{15}4 y^2+\tfrac98y^3-\tfrac{99}{32}y^2(y-2)^2,
 &I&=\int_0^y b(s)\,ds,\\
 K&=b-r^2V/3, &H&=K-hr^3/(2y),\\
 Z&=y^{-1}(H^2-1), & A&=Z^2+24K,\\
 B&=ZA+12HZ+216y, & S&=r^{-2}(A-24),\\
 T&=(5184r)^{-1}B, & f&=9y-\tfrac52 r x^{-1}(2-y)(1-y).
\end{aligned}
\]
All displayed products have the indicated order. Define \(D=D_0+P\)
by left division in
\[
  5r^4P=-r^2fV/3+9yb-15I-Z-4r^3ST+144rT+4hr^3 .
\]
This is the descent expression of §3 with \(h\) restored. In
particular the two explicit corrections in \(H\) and \(P\) carry \(h\).

### Exact calculation for K1

The [checker](check_kiselev_polynomial_family.py) uses the following
finite recurrence. For Laurent powers \(x^u y^w\), the commutator with
\(V\) equals \(3h(u-w)x^{u+1}y^w\), by the two generator brackets
and the inverse rule. Hence in multiplying \(x^iy^j V^kh^l\) by
\(x^uy^w V^a h^b\), the term with \(s\) commutations is
\[
 \binom{k}{s}3^s(u-w)^{\overline s}
 x^{i+u+s}y^{j+w} V^{k+a-s} h^{l+b+s},\qquad 0\le s\le k ,
\]
where the rising product is one at zero. This follows by the Leibniz
rule and induction on \(k\). For the remaining brackets direct
differentiation gives
\[
 [D_0,x]=h(3-y)/2,\quad
 [D_0,y]=h(2-y)(1-y)/(2x),\quad [D_0,V]=9hqV/2 .
\]
Thus the recursion for \([D_0,V^{k+1}]\) is
\([D_0,V^k]V+V^k[D_0,V]\), including the derivative of the coefficient
\(q\) in the second product. Use this rule and the commutator with
\(P\) for the action of \(D\).

Substitution and collection by the four integer exponents give
\[
 [r,S]=[r,T]=[D,S]=[D,T]=0,\qquad [S,T]=[D,r]=h .
\]
For polynomiality first collect like Laurent terms. No negative
\(y\)-exponent remains. Expand each \(y^j=(2-3xq)^j\) in the
coefficients on the left of \(V^k\) and collect again. No negative
\(x\)-exponent remains either. The table reports the counts after this
second collection, the maximum of \(i+j+3k\) for the **new** keys
\(x^i q^j V^k h^l\), the highest \(V\)-power at \(h=0\), and the
largest explicit \(h\)-exponent before expanding \(V^k\).

| Operator | Terms | Spatial bound | Classical \(V\)-degree | Largest \(l\) |
| --- | ---: | ---: | ---: | ---: |
| \(r\) | 2 | 3 | 0 | 0 |
| \(T\) | 363 | 45 | 6 | 6 |
| \(P\) | 1225 | 68 | 10 | 10 |
| \(S\) | 112 | 26 | 4 | 4 |

The spatial estimate follows since \(V,D_0\) each have degree at most
three and normal ordering cannot increase spatial degree. The
recurrences examine every term of a finite expression over the
rationals. No parameter jet or numerical sample is used. To reproduce
the equalities and the table, run
`python3 research/dixmier/dixmier-formal-lifting/check_kiselev_polynomial_family.py`
with Python 3.12 and the standard library. The checker also tests
altered brackets, noncommutative ordering and a spurious pole. This is
internal exact arithmetic. No independent replay or formal verification
of this argument is claimed.

Taking the commutator divided by \(h\) modulo \(h\) gives the canonical
Poisson bracket, by the derivation rule and its generator values.
Consequently \(F_0\) is symplectic. An automorphism of the commutative
polynomial algebra would send the irreducible \(x\) to an irreducible
element. Both factors of \(r\) are nonunits. This finishes K1.
It realizes the [bounded-lift criterion](BOUNDED_REALIZATION.md)
already with unramified parameter, and puts its classical point in
the horizontal locus at bound 68.

## Consequences for two inverse questions

**Corollary K2.** Over every characteristic-zero field and every
nonzero specialization of \(h\), the endomorphism is injective and
nonsurjective. In particular the ordinary rank-two Dixmier assertion
over \(\mathbb C\) is false.

Indeed the Weyl algebra at a nonzero parameter is simple. Directly,
commuting a nonzero element of an ideal repeatedly with generators
differentiates its PBW polynomial up to nonzero scalars. Selecting the
exponents of a term of maximal total degree produces a nonzero scalar.
This proves injectivity for the unital map. Total spatial degree is
additive on products, since the associated graded ring is a polynomial
domain. Hence units are scalars, \(x\) is irreducible, and \(r\) is a
product of two nonunits. The map cannot be an automorphism. This is
Kiselev's factorization argument, here applicable to every nonzero
parameter.

**Corollary K3.** For every \(N\ge2\) there is a rank-two assignment
over \(\mathbb C[[h]]\), equal to the identity modulo \(h^N\), of
spatial degree at most 68, admitting no finite-PBW inverse.

Write \(w=(x,q,p,z)^t\), \(c=F_0(0)\), and \(J=dF_0(0)\). This
constant matrix is symplectic by K1. Introduce a central variable \(t\)
and use the tuple
\[
      G(w,h,t)=J^{-1}\frac{F(tw,t^2h)-c}{t}.
\]
The substitution respects all relations with parameter \(t^2h\).
After subtraction the numerator is divisible by \(t\) coefficientwise
and has linear term \(tJw\). Division in both entries of each bracket
cancels the \(t^2\), and \(J^{-1}\) preserves the commutator matrix.
Thus \(G\) satisfies the relations exactly and is the identity modulo
\(t\). This substitution preserves the spatial bound.

The first row of \(J\) is \((2,0,0,0)\), so the first coordinate of
\(G\) is \(x(1-\tfrac32t^2 xq)\). Set \(t=h^N\). Over
\(\mathbb C((h))\) this is still a product of two nonunits, so K2's
degree argument rules out an inverse there and hence any finite inverse
over \(\mathbb C[[h]]\). The completed inverse exists by the geometric
series for the difference from the identity as a continuous linear
map. If its generator images had bounded spatial degree, they would
already belong to the finite PBW algebra, which is impossible.

## Scope of the comparison

The second position \(T\) has classical momentum degree six. Applying
the invertible linear output normalization in K3 cannot put both
positions in the multiplication algebra. Indeed the classical momentum
degrees of \(T,D,S\) are respectively six, ten and four, which are
distinct and positive by the table. The rescaled tuple at \(h=0\)
with \(t\) independent has the same distinct degrees before applying
\(J^{-1}\). At most one independent row can avoid momenta.
A nonzero classical coefficient of a given spatial PBW monomial
persists after \(t=h^N\), since all contributions to that monomial
from a positive power of \(h\) have strictly higher valuation after
dilation. Hence the [cotangent question](IDENTITY_LIFTS_AND_UNBOUNDED_INVERSES.md)
equivalent to the plane Jacobian conjecture remains separate.

K1 has the same first coordinate as
[the canonical Long frame](../dixmier-audit/verify_long_pbw.py).
The latter's classical \(S\) has momentum degree at most three by
the expression in `long_images()` in which both the auxiliary
\(\beta\) and the auxiliary \(y\) are affine in the momenta.
K1 has degree four there. This rules out literal agreement, leaving
the [specified individual mates](EXACT_POSITION_CENTRALIZER_AND_COMPLETION.md)
and bounded quantization of that particular tuple open. No rank-one
counterexample or affirmative plane Jacobian result follows here.
