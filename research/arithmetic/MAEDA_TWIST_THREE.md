# A congruence at three for positive fundamental discriminants

**Theorem M78 (Comparison with a quadratic class number).**
Let \(D>0\) be fundamental with \(D\equiv2\bmod3\). For every normalized
level-one cusp eigenform \(f\) of weight \(k=2w\ge12\) with \(w\) even,
let \(c_f(n)\) be the Fourier coefficients of a nonzero corresponding
Kohnen plus form of weight \(w+1/2\). At every prime \(\mathfrak p\)
of the Hecke field above three the following ratio is integral and
\[
           \frac{c_f(D)}{c_f(5)}\equiv D\,h(-3D)\pmod{\mathfrak p},
           \qquad h(-3D)=\#\operatorname{Cl}(\mathbb Q(\sqrt{-3D})).
                                                               \tag{152}
\]
In particular if \(3\nmid h(-3D)\) then \(L(f\otimes\chi_D,w)\ne0\)
for **all** such \(f\). This includes \(D=17\), since \(h(-51)=2\).
The residue is one even in the weight classes left by
[the dyadic cancellation test M74](MAEDA_TWIST_NONVANISHING.md#the-companion-at-17).
The modulus is the maximal ideal, so the precision may be less
than one full power of three in a ramified field.

The argument evaluates the odd part of a period on quadratic forms
of determinant one over \(\mathbb Z_3\). A priori the modulus needed
to describe its reduction can grow with the weight. The Manin and
Hecke relations, together with a stabilizer of one quadratic form,
force the reduction to factor through modulus 27. This leaves a
single line of functions. Shintani's formula then reduces the
comparison in all weights to a calculation in weight twelve.

## A period congruence at three

Let \(k=2w\) be divisible by four and \(m=w-1\). Write
\(Q=[a,b,c]=aX^2+2bXY+cY^2\), using **half** the cross coefficient.
Put \(Q*g=(Q\circ g)/\det g\) for the action on the right, and set
\[
 S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 U=\begin{pmatrix}1&-1\\1&0\end{pmatrix},\quad
 R=\operatorname{diag}(-1,1).
\]
For a normalized level-one cusp eigenform \(f\) consider the part
of the period odd in \(b\),
\[
 H(Q)=\frac12\int_0^{i\infty} f(z)
       \big(Q(z,1)^m-Q(-z,1)^m\big)\,dz .
\]

Let \(K_f\) be the Hecke field. The coefficients of the polynomial
\(H\) in \(a,b,c\) span a finite-dimensional \(K_f\)-space of complex
numbers. Choose a \(K_f\)-linear map from this space to \(K_f\)
that is nonzero on
\[
 H(XY)=\int_0^{i\infty} f(z)z^m\,dz
      =i^w(2\pi)^{-w}\Gamma(w)L(f,w).
\]
This period is nonzero by [Xue, Theorem 1.2 for \(D=1\)](https://arxiv.org/pdf/2612.44072).
Denote the image polynomial by \(P\). This choice avoids any need
to identify a complex period with a 3-adic number.

**Lemma M78.1 (The period on forms of determinant one).**
At every place above three one may scale \(P\) so that its values on
\[
 \mathcal Q=\{[a,b,c]\in\mathbb Z_3^3:ac-b^2=1\}
\]
are integral and
\[
                   \overline P([a,b,c])=\phi(b)
                    :=(b-b^5)/3 \pmod3 .
\]
On the right the division takes place in \(\mathbb Z_3\) before
reduction. This normalization concerns values on \(\mathcal Q\),
without any uniform bound on denominators of polynomial coefficients.

*Proof.* The polynomial is nonzero on \(\mathcal Q\). Otherwise
homogeneity gives vanishing on the open set with \(ac-b^2\in1+3\mathbb Z_3\),
since these are square units. Divide by a value of least valuation
on the compact set \(\mathcal Q\). Reduction gives a nonzero locally
constant function \(h\) over the residue field, odd under \(Q\mapsto -Q\).

We record its equations. For \(\ell=2,7\) take the multiset
\[
 \mathcal E_\ell=
 \left\{\begin{pmatrix}1&0\\0&\ell\end{pmatrix}\right\}
 \ \sqcup \bigsqcup_{0\le i<\ell}
 \left\{
   \begin{pmatrix}\ell&-i\\0&1\end{pmatrix} e:
              e\in E(i/\ell)\right\},
\]
where \(E(r)\) is a unimodular edge decomposition from \(r\) to
\(\infty\), each \(e\in\mathrm{SL}_2(\mathbb Z)\) taking the edge
\(0\to\infty\) to the indicated step. We take successive convergents
of the Euclidean continued fraction, traversed in reverse. Then
\[
 \begin{split}
 h(Q*S)&=-h(Q),\qquad h(Q*R)=h(Q),\\
 h(Q)+h(Q*U)+h(Q*U^2)&=0,\qquad
 \sum_{e\in\mathcal E_\ell}h(Q*e)=\overline{\ell^{-m}a_\ell(f)}\,h(Q).
 \end{split}                                                    \tag{A}
\]
The sign at \(R\) uses \(\det R=-1\) and odd \(m\). The first and
third relations follow from reversal and the oriented triangle of
paths. More explicitly, on any edge path the reflected term in
the definition of \(H\) corresponds to reflecting the path
\(r\mapsto-r\) and replacing \(Q\) by \(Q\circ R\).
Indeed the reflected edge has matrix \(ReR\), and
\((Q\circ R)\circ(ReR)=Q\circ eR\).
For the Hecke relation insert
\(\ell^{2m+1}f(\ell z)+\ell^{-1}\sum_i f((z+i)/\ell)\) into
the unprojected integral. Substitution gives respectively the paths
\(0\to\infty\) and \(i/\ell\to\infty\), with polynomials
\(Q(X,\ell Y)^m\) and \(Q(\ell X-iY,Y)^m\).
On an edge the change of variables uses \(k=2m+2\), so the only
additional substitution in the polynomial is \(e\).
The reflected integral gives the same formula with the cross
coefficient negated after the substitution. In detail the reflected
edges give the representatives \(-i\) instead of \(i\), another
complete residue system for the Hecke sum. Thus the same identity
holds on taking the odd part. For a matrix \(g\) of determinant
\(\ell\), \(H(Q\circ g)=\ell^m H(Q*g)\), and in the first
summand before normalizing determinants the factor is
\(\ell^{2m+1}\ell^{-1}\ell^{-2m}=1\).
Thus the eigenvalue for normalized matrices is
\(\ell^{-m}a_\ell(f)\). It is integral at three since \(T_\ell\)
preserves the level-one integral Fourier lattice. The identities
are polynomial identities with coefficients in the period space,
so applying the linear map, scaling and reducing gives (A).

### Why the modulus is bounded

We bound the modulus through which \(h\) factors, uniformly in
\(m\). Lift \(h\) to \(F(g)=h([1,0,1]*g)\) on
\(\mathrm{PGL}_2(\mathbb Z_3)\). This loses no values, since
\[
 [1,0,1]*\begin{pmatrix}a&b\\0&1\end{pmatrix}
     =[a,b,(1+b^2)/a]
\]
and \(a\) is a unit on \(\mathcal Q\). Equations (A) act by
**right** translations on \(F\). On the left \(F\) is invariant
under \(\tau=\left(\begin{smallmatrix}1&3\\-3&1\end{smallmatrix}\right)\).
The proof uses the right equations on arbitrary functions, and only
one consequence of this extra invariance in highest degree.

Choose \(n\ge3\) such that \(F\) factors through
\(G=\mathrm{PGL}_2(\mathbb Z/3^n)\).
Let \(K\) be the kernel of reduction modulo three in \(G\),
\(J\) the augmentation ideal of the residue-field group algebra
of \(K\). Put
\[
 L=\begin{pmatrix}1&0\\3&1\end{pmatrix},\quad
 A=\operatorname{diag}(4,1),\quad
 B=\begin{pmatrix}1&3\\0&1\end{pmatrix}.
\]
Each element of \(K\) is uniquely \(L^y A^x B^z\) for
\(0\le x,y,z<3^{n-1}\). For a representative
\(\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\),
solve \(3y=c/a,\ 3z=b/a,\ 4^x=a^2/(ad-bc)\) modulo \(3^n\).
The last equation uses \(v_3(4^{3^j}-1)=j+1\) by cubing.

In particular \(K\) is a finite 3-group and \(J\) is nilpotent.
For the latter assertion induct on the order using a central
element \(u\) of order three. Such an element exists in a
nontrivial 3-group by the class equation, and the ideal \((u-1)\)
has cube zero. Commutators in \(K\) are the identity projectively
modulo nine. Their three exponents above are multiples of three,
so each commutator differs from 1 by an element of \(J^3\)
by the binomial theorem in characteristic three. Hence
\(\operatorname{gr}_J\) is commutative. The ordered products
\[
                  (L-1)^j(A-1)^i(B-1)^k
\]
with each exponent below \(3^{n-1}\) form a basis by triangular
expansion in group elements. Those of total degree at least \(r\)
span \(J^r\). Indeed \(J/J^2\) is generated by the three displayed
differences, products generate the graded pieces, they may be
reordered there, and each generator has \(3^{n-1}\)-st power zero.
Thus in each degree the specified products span the graded piece.
Subtract representatives in order of increasing degree until the
nilpotent filtration ends.

Say a function has degree at most \(d\) if its pairing with
\(J^{d+1}g\) is zero for every \(g\), extending evaluation linearly.
Equivalently it is annihilated by \(J^{d+1}\) acting by left
translations \(uF(g)=F(u^{-1}g)\), since inversion preserves
each power of \(J\). On each \(Kg\) such a function has an expansion
\[
 F(L^y A^x B^z g)=
 \sum_{i+j+k\le d} u_{ijk}(g)
                    \binom xi\binom yj\binom zk ,
\]
where the coefficients are its evaluations on the corresponding
ordered products times \(g\), and the previous individual bounds
on indices apply. This follows by expanding the three powers.
For \(d\le4\) the functions depend only on \(x,y,z\bmod9\)
by \((1+t)^9=1+t^9\) in characteristic three.

Let \(r\) be the exact degree of \(F\). A nonzero element of
\(J^r F\) is constant on each \(Kg\) and still satisfies all the
right equations. These constants form a space of dimension six
before the triangle relation, using the \(S,R\) signs and the six
right orbits of the four-element subgroup they generate in
\(\mathrm{PGL}_2(\mathbb F_3)\). On these six variables, the
triangle rows have rank three. Adjoining both Hecke equations with
scalars \(1+\ell\) leaves the rank three. Thus the scalars in (A)
must equal \(1+\ell\) in the residue field.

If \(r\ge4\), choose \(\alpha\in J^{r-4}\) with \(\alpha F\) of exact degree
four, possible since \(J^4 J^{r-4}F\ne0\). This function still
satisfies all the right equations, and \((\tau-1)\alpha F\) has degree
at most two. Indeed \((\tau-1)F=0\) and
\([\,\tau-1,\alpha\,]\in J^{r-2}\) by graded commutativity.
In \(J/J^2\) the class of \(\tau-1\) is \((B-1)-(L-1)\).
Therefore the coefficients of \(\alpha F\) on each representative satisfy
\[
                 u_{i,j,k+1}-u_{i,j+1,k}=0\quad(i+j+k=3).
\]
Here inversion in left translation changes the overall sign, and
order of multiplication is immaterial in degree four.

The following ranks over \(\mathbb F_3\) contradict exact degree four.
Use the six representatives just described, with the 35 binomial
coefficients of degrees zero through four on each. Evaluate the
triangle relation at \(L^y A^x B^z g\) with \(x+y+z\le4\) for
all 24 lifts \(g\) given by projectively normalized matrices over
\(\mathbb F_3\) with entries in \(\{0,1,2\}\) and first nonzero
entry 1. For the Hecke equations only use \(g\) among the six
lexicographically first orbit representatives. For each translated
argument remove a right factor \(1,S,R,SR\) to move it to the
representative's coset, accounting for the sign. Compute its three
coordinates modulo nine by the decomposition above modulo 27.

| Equations appended | Cumulative rank on 210 variables |
|---|---:|
| Triangle | 125 |
| At 2 | 175 |
| At 7 | 178 |
| Top relations from \(\tau\) | 186 |
| All degree-four coefficients zero | 186 |

Thus the degree of \(F\) is at most three. It factors modulo 27
by the binomial expansion, hence so does \(h\) by the displayed
triangular representatives of the forms.

Finally impose (A) directly modulo 27, keeping one variable for each
of the 243 forms \([a,b,(1+b^2)/a]\) with \(a\equiv1\bmod3\).
Normalize an output with \(a\equiv-1\bmod3\) by negating the whole
form and the corresponding value. The cumulative ranks for
\(S\), the triangle, \(R\), 2 and 7 are \(113,194,223,241,242\).
The nonzero vector \(\phi(b)\) satisfies all rows and spans the
kernel, also after residue-field extension. Rescaling by a unit
proves the lemma. \(\square\)

## Passing from edges to Shintani cycles

*Proof of M78.* For positive fundamental \(D\equiv2\bmod3\) let
\(C_f(D)\) denote the sum of cycle integrals of \(f(z)Q(z,1)^m\,dz\)
over proper classes of integral forms \(Q=aX^2+BXY+cY^2\) of
discriminant \(D\). In the lemma's notation \(b=B/2\). These
discriminants are nonsquare and all the forms are primitive.
By [Shintani, (0.1) and Theorem 2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/02F0F5D38731ACEF22C82DE0416C2751/S0027763000016706a.pdf/on-construction-of-holomorphic-cusp-forms-of-half-integral-weight.pdf)
at level one with trivial character and even parameter \(w\),
the sums are coefficients of the Hecke-equivariant lift to
the plus space. In (0.1) take \((x_1,x_2,x_3)=(c,-B,a)\),
so the polynomial in the integral is \(Q(z,1)\). The discriminants
give the plus support and the character is trivial since \(w\)
is even. See also the level-one formula on
[pp. 182–183 of Kohnen–Zagier](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.1007/BF01389166/fulltext.pdf#page=9)
before Corollary 8. We use only the description of the lift there.
By the eigenspace decomposition and (1.5) in
[Xue](https://arxiv.org/pdf/2612.44072), if \(C_f(5)\ne0\) then
\[
             C_f(D)=\frac{c_f(D)}{c_f(5)}C_f(5).
\]
The ratio lies in \(K_f\) since the plus form can be chosen over
that field. Nonvanishing of the coefficient at \(D\) is equivalent to
nonvanishing of the twisted central value.

Here are the orientation and projection details. Use
\[
 \gamma_Q=\begin{pmatrix}(t-Bu)/2&-cu\\au&(t+Bu)/2\end{pmatrix},
 \qquad t^2-Du^2=4,
\]
with \(t,u>0\) giving the least unit \((t+u\sqrt D)/2>1\) of norm
one. This is the primitive Pell translation fixing \(Q\).
We integrate from \(\gamma_Q\infty\) to \(\infty\), reversing
all cycles together if necessary. Indeed substitution shows the
differential is invariant under \(\gamma_Q\), so the integral
between a point and its translate is independent of the point.
Taking a limit at a cusp is legitimate by cusp decay. Reversing
the common orientation changes the overall sign only.

Decompose this path into the edges \(E(\gamma_Q\infty)\) above.
Summing the first integral in the definition of \(H(Q\circ e)\)
over the edges gives the cycle, before the factor \(1/2\).
The second gives the reflected path with form \(Q'=Q\circ R\).
Since \(R\gamma_Q R=\gamma_{Q'}^{-1}\), this is the negative of
the cycle for \(Q'\). Reflection permutes the proper classes.
Thus summing \(H(Q\circ e)\) over classes and edges gives
\(C_f(D)\) exactly. In particular these sums lie in the domain
of the linear map used in the lemma.

Choose the unique \(s_D\in1+3\mathbb Z_3\) with \(D s_D^2=-4\)
by simple-root lifting. Then \(s_D Q\in\mathcal Q\).
After applying the linear map and the lemma's scaling, the image of
\(C_f(D)\) is
\[
             s_D^{-m}\sum_{[Q]}\ \sum_{e\in E(\gamma_Q\infty)}
                             P(s_D Q\circ e),
\]
where \(P\) now denotes the scaled polynomial. Indeed the
projection is first applied to the rational edge arguments, and
homogeneity permits scaling by \(s_D\) in the completion.
This expression is integral.
Its residue is a sum of \(\phi\) values depending only on \(D\),
because \(s_D\equiv1\bmod3\).

At \(D=5,17\) there is one proper class, represented by
\(Q=X^2+XY+(1-D)Y^2/4\). To see this, minimize \(|a|\) and
translate to \(|B|\le |a|\). Then \(4a^2\le|B^2-D|\), so
\(4a^2\le D\). At \(D=17,\ |a|=2\) one would have
\(B=\pm1,\ c=-a\), giving a smaller value on \((1,1)\).
Therefore \(|a|=1\) and translation gives \(Q\) or \(-Q\).
The matrices \(S\) for 5 and
\(\left(\begin{smallmatrix}3&-5\\2&-3\end{smallmatrix}\right)\)
for 17 take \(Q\) to \(-Q\) with determinant one.
The first Pell solutions \((t,u)\) are \((3,1)\) and \((66,16)\),
as one checks for \(1\le u\le16\). The evaluations are

| \(D\) | \(s_D\bmod27\) | \(\gamma_Q\infty\) | Edge values of \(\phi\) in convergent order | Sum modulo three |
|---:|---:|---:|---|---:|
| 5 | 19 | 1 | 2 | 2 |
| 17 | 7 | \(25/16\) | 2, 0, 2, 2, 2 | 2 |

In particular the image of \(C_f(5)\) is a unit. The displayed
\(K_f\)-linear relation between cycles survives the projection
and scaling. Dividing by the image at 5 proves the integrality of
the coefficient ratio and its independence of \(f,w\) in reduction.
The two rows alone give the assertion at 17.

## Identifying the residue and counting discriminants

To evaluate the common residue for general \(D\), take \(f=\Delta\).
A generator of the weight \(13/2\) plus cusp space is
\[
 g=\tfrac12 E_4(q^4)\mathcal D\theta
    -\tfrac1{16}\theta\mathcal D(E_4(q^4)),\qquad
 \theta=\sum_{v\in\mathbb Z}q^{v^2},\qquad \mathcal D=q\,d/dq .
\]
This is a scalar multiple of the first Rankin–Cohen bracket.
The weight factors cancel the two extra derivative terms on
transformation, and at every cusp the differentiated factors have
zero constant terms. The support is \(0,1\bmod4\) and the coefficient
at one is 1. The dimension is one by the same correspondence as above.
For nonsquare \(D\) write \(c(n)=[q^n]g\). Direct expansion gives
\(c(5)=120\) and
\[
 \frac{c(D)}3
 =\sum_{v^2+4r=D,\ r>0}(40v^2-20r)\sigma_3(r)
 \equiv D\sum_{v^2+4r=D,\ r>0}\sigma_1(r)\pmod3.
\]
Here \(\sigma_j(r)=\sum_{e\mid r}e^j\), and both signs of \(v\)
are counted. Since \(c(5)/3\equiv1\bmod3\), this gives the
residue of the ratio. By the Siegel formula in
[Zagier, §2, (3) and (7)](https://people.mpim-bonn.mpg.de/zagier/files/scanned/QuadraticToModularFunctions/fulltext.pdf#page=5)
the last sum of divisors is \(-5L(-1,\chi_D)\) for real quadratic
field discriminants.

Finally put \(A_i=\sum_{1\le x\le D,\ x\equiv i\ (3)}\chi_D(x)\).
Evenness and \(x\mapsto D-x\) give \(A_0=A_2=-A_1/2\).
The discriminant \(-3D\) is fundamental, and the imaginary quadratic
[class number formula used in M76](MAEDA_TWIST_NONVANISHING.md#a-positive-density-family-beyond-the-unit-criterion)
gives
\[
 h(-3D)=-\frac13\sum_{x=1}^D\chi_D(x)
                  \sum_{j=0}^2 j\chi_{-3}(x+jD)=A_1 .
\]
Indeed group the first Bernoulli sum by \(x+jD\). The unweighted
inner character sum is zero and the weighted sums are \(1,-2,1\)
for \(x\equiv0,1,2\bmod3\). On the other hand
\[
 L(-1,\chi_D)=-\frac1{2D}\sum_{x=1}^D x^2\chi_D(x)
          \equiv-\frac{A_1+A_2}{2D}\equiv A_1\pmod3
\]
by the second Bernoulli formula and evenness. As \(-5\equiv1\bmod3\)
this proves (152). \(\square\)

**Corollary M79 (Positive lower density).**
Among all positive fundamental discriminants the subset outside
[Xue's (1.10)](https://arxiv.org/pdf/2612.44072) giving complete
nonvanishing has lower natural density at least \(3/16\).
Already among fundamental \(D\equiv17\bmod24\), all outside that
list, the relative lower density is at least \(1/2\).

Both bounds admit finite local conditions. Fix any compatible
specifications of the quadratic algebras at finitely many primes
other than three, allowing sets of local types. Inside this family
the lower proportion outside Xue with complete nonvanishing is
at least \(3/16\), or at least \(1/2\) if we further restrict the
denominator to \(D\equiv2\bmod3\).

*Proof.* The map \(D\mapsto -3D\) bijects positive fundamental
\(D\equiv2\bmod3\) with negative fundamental discriminants of
fields whose completion at three is \(\mathbb Q_3(\sqrt3)\).
Indeed the latter discriminants have valuation one at three with
unit part \(1\bmod3\), and removing the prime discriminant \(-3\)
preserves fundamentality. The extra condition \(D\equiv1\bmod8\)
is equivalent to \(-3D\equiv5\bmod8\), i.e. two inert. Thus in
either family [Bhargava–Varma, Corollary 4(a) and §5.4](sources/bhargava-varma-1401.5875v1.pdf#page=3)
gives mean size two for the 3-torsion subgroup, with fields ordered
by absolute discriminant. That order is unchanged by the constant
factor three. The size is one or at least three, so the lower
proportion of class numbers prime to three is at least half.

For clarity, let \(C=\prod_{q>3,\ q\ {\rm prime}}(1-q^{-2})\).
The number of fundamental \(D\equiv2\bmod3\) through \(X\) is
\((C/8)X+o(X)\). Indeed the odd ones are squarefree \(5\bmod12\),
and the even ones are four times squarefree numbers \(2,11\bmod12\).
Each indicated progression contributes \(C/12\) times its own
cutoff, by inclusion-exclusion over squares coprime to six
(the tail after root \(Y\) is \(O(X/Y)\)). Similarly fundamental
\(17\bmod24\) contributes \(CX/24+o(X)\). For all positive
fundamental discriminants the same count modulo four gives
\(3X/\pi^2+o(X)\), and \(C=9/\pi^2\). Thus the first progression
condition costs a factor \(3/8\). The odd parts of Xue's list
have at most two prime factors, a set of density zero. Indeed
for products of two primes sum \(\pi(X/p)\) over \(p\le\sqrt X\)
prime to get \(O(X\log\log X/\log X)\) by the prime number theorem
and partial summation. Also no odd part \(1\bmod8\) except 1
belongs to that list. Applying M78 gives the first two claims.

For the local assertion, the prescribed squareclasses of \(D\)
are carried to the squareclasses multiplied by \(-3\) at each
specified prime. This is a permutation, including at two. Thus
Corollary 4(a) applies to each resulting local specification with
the same mean, and hence to their disjoint union. To check the
denominator, write \(D=d\) or \(4d\) with \(d\) squarefree
according as \(d\equiv1\) or \(2,3\bmod4\). The conditions on
\(d\) are unions of residue classes modulo a fixed \(M\) coprime
to three. Use 16 at two and \(q^2\) at each prescribed odd prime
\(q\), excluding residues divisible by its square. These moduli
determine the valuation and the unit squareclass. On each allowed
class, squarefree sieving away from \(3M\) gives the same positive
main term for each of the eight allowed lifts modulo \(9M\)
by the Chinese remainder theorem and the same tail estimate.
Exactly three of these eight give \(D\equiv2\bmod3\).
The zero-density exclusion remains negligible in every such fixed
positive-density family. \(\square\)

A zero residue in (152) does not imply vanishing. For example
\(h(-87)=6\) gives zero at \(D=29\), a case covered by Xue.

## What changes when three splits

Take a positive fundamental \(D>1\) with \(D\equiv1\bmod3\).
Now \(s_D^2D=4\), \(s_D\equiv1\bmod3\) puts the forms on
\(ac-b^2=-1\). There is an obstruction to using Lemma M78.1 here.
For every \(r\ge1\) define the following functions over \(\mathbb F_3\)
on this split surface:
\[
 \Psi_r(Q)=b\,{\bf1}_{3^r\mid a},\qquad
 H_r(Q)=\Psi_r(Q)-\Psi_r(Q*S)
       =b({\bf1}_{3^r\mid a}+{\bf1}_{3^r\mid c}).
\]
They are odd under negation and satisfy **all** of (A) with scalars
\(1+\ell\), even allowing every prime \(\ell\ne3\). Yet every
closed cycle evaluates to zero on each \(H_r\).

Indeed an upper triangular matrix with diagonal units \(x,t\) and
upper right entry \(y\) sends \(a,b\) to \(ax/t,b+ay/t\), preserving
\(\Psi_r\). Consequently \(\Psi_r(Q*g)\) depends only on the
endpoint \(g\infty\) for \(g\in\mathrm{GL}_2(\mathbb Z_3)\).
An edge value \(H_r(Q*g)\) is the potential at its end minus the
potential at its start. This proves reversal and the triangle
relation, and the formula gives the \(R\) sign directly. In the
Hecke sum the first edge and each of the \(\ell\) transformed
paths run from zero to infinity. Each contributes \(H_r(Q)\).
A closing matrix fixing \(Q\) gives equal potentials at both ends.
Finally \([0,1,0]\) and \([3^{r-1},1,0]\) agree modulo \(3^{r-1}\)
but their \(H_r\) values differ. This also proves linear independence
by testing the largest index of a finite relation. Thus no uniform
modulus follows from these equations on the split surface.

The obstruction occurs for an actual cusp period. In weight twelve
put \(I_j=\int_0^{i\infty}\Delta(z)z^j\,dz\). Reversal gives
\(I_j=I_{10-j}\) for odd \(j\). In the triangle identity at
\([1,0,0]\) and \([1,0,1]\), expansion gives two linear equations
in \(I_1,I_3,I_5\) with rows \((-20,-240,-252)\) and
\((-340,-1600,-1184)\). They give \(I_1/I_5=12/5,\ I_3/I_5=-5/4\).
Thus the integral polynomial \(P_0=H/(2I_5)\) is
\[
 b\big(12(a^4+c^4)-25ac(a^2+c^2)-50b^2(a^2+c^2)
      +30a^2c^2+80acb^2+16b^4\big).
\]
On the split surface it reduces to \(-H_1\). Indeed if \(b\)
is a unit then \(ac=0\bmod3\) and the parenthesis reduces to
\(1+a^2+c^2\), and otherwise both sides vanish. This reduction
is nonzero on edges but gives no unit on closed cycles.

The weight-twelve coefficient still detects the class number after
division by three. In the Bernoulli calculation above one now has
\(A_0=A_1=-A_2/2\), and the three weighted sums are \(-1,-1,2\).
Hence \(h(-3D)=-A_2\) and
\(L(-1,\chi_D)\equiv-(A_1+A_2)/(2D)\equiv -A_2\bmod3\).
The same bracket calculation gives \(c(D)/3\equiv h(-3D)\bmod3\).
The [twisted comparison M80](MAEDA_TWIST_SPLIT.md) computes the
first two Hecke derivatives on the nonsplit surface. The weight-20
example there excludes a literal extension of (152). The positive
lower bound in all weights increases to \(1/4\) by
[M85](MAEDA_TWIST_RAMIFIED.md#density). The bound \(3/8\) in
all weights remains open. See also [M82–M83 and M86](MAEDA_TWIST_NEGATIVE.md)
for negative discriminants.

## Exact checks

Run the [period checker](check_maeda_twist_three.py) from the
repository root with CPython 3.12.3 and the standard library.

```sh
python3 research/arithmetic/check_maeda_twist_three.py
```

The rank calculations use elimination over \(\mathbb F_3\).
The degree argument in M78.1 is what makes the finite tests sufficient
for arbitrary weights. The checker also verifies the two cycle rows
and compares the bracket, divisor sum and Bernoulli formulas at
\(D=5,8,17,29,44,65,77\), including zero residues. It tests the split calculation at
\(D=13,37,85\) and checks the boundary functions through modulus 27.
These examples do not establish the density claim. This is an internal calculation.

As a second internal check, the full group calculation keeps all 24
cosets and imposes the signs as equations. It uses upper, diagonal,
lower coordinates with diagonal \(\operatorname{diag}(1,4^x)\), and a
different choice of paths at seven. On 840 variables the right
relations have rank 808. The stabilizer raises this to 816 and
killing degree four leaves 816. Using all 486 forms modulo 27
with oddness as equations gives rank 485, increasing to 486 with
the cycle at 17 along \(25/16,14/9,3/2,2,\infty\).
Both calculations use the same elimination routine.
Independent review remains open.
