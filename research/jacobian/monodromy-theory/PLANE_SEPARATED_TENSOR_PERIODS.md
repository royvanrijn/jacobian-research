# Time periods after separating the pencil on a product of curves

Suppose a plane pencil becomes a sum or product of one function on
each of two curves. We allow a dominant generically finite change of
variables. Its area coefficient can be a **finite sum** of separated
terms. The test below reduces exactness to calculation on the two
curves separately. For a single term it often suffices to find one
pole on each curve.

For comparison, [Barlet and Saito, Theorem 4.2](https://arxiv.org/pdf/math/0411406)
give a local Thom–Sebastiani isomorphism for reduced Brieskorn modules
and Gauss–Manin systems of a sum, with an isolated singularity for
one germ. Here the rings are fields of rational functions on curves,
the differentiation operator can also be logarithmic, and the passage
to a plane primitive uses a polynomiality hypothesis on the chart.

## The tensor test

Let \(K,L\) be the function fields of two smooth connected complex
projective curves. Use
\[
 R=K\otimes_{\mathbb C} L\subset \operatorname{Frac}(R)=E .
\]
This is the ring of finite sums of products of one-variable rational
functions, inside the function field of the product. Choose
nonconstant \(f\in K,\ g\in L\). Consider either of the following
rows, using \(\theta_f,\theta_g\) as generators of differentials
on the two curves and \(D_f,D_g\) as their dual derivations.
\[
\begin{array}{c|c|c|c}
 P&\theta_f&\theta_g& D_f,\ D_g\\ \hline
 f+g &df&dg& d/df,\ d/dg\\
 fg &df/f&dg/g& f\,d/df,\ g\,d/dg
\end{array}
\]
View \(K,L\) as modules over \(S=\mathbb C[\partial]\) with
\(\partial\) acting by the corresponding derivation.

**Theorem PlaneSeparatedTensor.**
Let \(P\in\mathbb C[x,y]\) be a submersion with every fibre
irreducible. Suppose \(x,y\) pull back to algebraically independent
elements of \(R\) and \(P\) pulls back to one of the displayed rows.
Write
\[
           G\,dx\wedge dy=H\,\theta_f\wedge\theta_g,\quad
          G\in\mathbb C[x,y],\qquad H=\sum_i a_i\otimes b_i\in R.
\]
Then the following are equivalent.

* \(G\omega\) is rationally exact on the generic fibre of \(P\),
  where \(dP\wedge\omega=dx\wedge dy\).
* \(\sum_i a_i\otimes_S b_i=0\) in \(K\otimes_S L\).

In fact the latter tensor product is the quotient of \(R\) by the
**image as a vector space** of \(D_g-D_f\). The relations for
\(\partial\) imply those for every polynomial in \(\partial\) by
iteration. In the first row the equation \(dP\wedge dQ=G\,dx\wedge dy\)
is exactly \((D_g-D_f)Q=H\). In the second it is
\((D_g-D_f)(PQ)=H\), since \(P\) is killed by the difference and
\(dP=P(\theta_f+\theta_g)\). Here \(P\) is a unit of \(R\).

A generic primitive in the plane gives a polynomial one by
[the denominator removal argument](PLANE_PERIODS_AT_INFINITY.md#reduction-to-one-differential),
also valid for the polynomial weight \(G\). Its pullback belongs to
\(R\). In the other direction a solution in \(R\) gives a primitive
in \(E\). The extension \(E/\mathbb C(x,y)\) is finite separable by
dominance and equality of dimensions. Normalized trace gives a
primitive downstairs, since relative differentiation commutes with
summing conjugates. This proves the equivalence. Without the chart
condition \(x,y\in R\), a primitive could have a denominator mixing
the two curves and the necessity argument would fail.

## Detecting a nonzero tensor

**Lemma PlaneTensorTorsion.**
The \(S\)-torsion in \(K\) is
\[
 T_f=
 \begin{cases}
     \mathbb C[f] &\text{for the sum},\\
     \mathbb C[F,F^{-1}],\quad F^e=f &\text{for the product},
 \end{cases}
\]
where \(e\) is the largest positive integer admitting such a root
in \(K\). There is an \(S\)-linear splitting \(K=T_f\oplus U_f\)
with \(U_f\) torsion-free. The same holds for \(L\).

For the additive derivation a nonzero eigenvector \(a\) satisfies
\(da/a=\lambda\,df\). The left side has at most simple poles,
whereas \(df\) has higher poles, so \(\lambda=0\). A vector killed
by a polynomial in the derivation generates a finite dimensional
invariant space, hence is killed by a power of the derivation.
Integrating constants successively gives \(\mathbb C[f]\).
Project by normalized trace to \(\mathbb C(f)\), then take polynomial
part at infinity. Both operations commute with the derivation.

For the product, \(da/a=\lambda\,df/f\) forces \(\lambda\in\mathbb Q\)
by a residue at a zero of \(f\). If \(\lambda=p/q\) in lowest terms,
then \(a^q/f^p\) is constant. Bézout's identity gives a \(q\)-th root
of \(f\) in \(K\). All allowed orders divide the pole orders of \(f\)
and are closed under least common multiples by combining roots, so
\(q\mid e\). The eigenvector is a constant multiple of \(F^{e\lambda}\).
There are no Jordan blocks of length two, since
\((D_f-\lambda)b=a\) would give \(d(b/a)=df/f\), impossible by
residues. This proves the torsion assertion. Project by normalized
trace to \(\mathbb C(F)\), then take the polynomial part at infinity
plus the strictly polar part at zero. This commutes with
\(F\,d/dF\), hence with \(D_f\). The kernels of both projections
are torsion-free because the projections fix the full torsion.

In particular, for a single nonzero product \(H=a\otimes b\),
nonmembership of \(a,b\) in their respective torsion spaces proves
period nonvanishing. Indeed both images are nonzero over
\(k=\mathbb C(\partial)\), so their pure tensor is nonzero there.
A pole over a finite value of \(f\) suffices for the additive
nonmembership test, and a pole over a finite nonzero value suffices
for the multiplicative test. This argument makes no assertion about
residues on the actual plane level.

## Mixed coefficients and the part killed by localization

**Proposition PlaneTensorFiniteTest.**
The tensor in PlaneSeparatedTensor can be tested using finite
dimensional calculations on the two separate curves. The following
rules also specify the contributions invisible over \(k\).

First split the tensor into the four summands given by the two
projections. On \(U_f\otimes_S U_g\) passage to \(k\) is injective.
Indeed a torsion-free module over a principal ideal domain is flat,
as it is a directed union of finitely generated free submodules.
Tensoring the injection for one factor and then localizing the other
therefore loses nothing.

Here is how to compute all \(k\)-linear relations among the finitely
many entries in this part. Denote the indeterminate in \(k\) by
\(s\), so \(\partial\) acts by \(s\). The localization
\(k\otimes_S K\) is the cokernel of \(D_f-s\) on
\(\mathbb C(s)\otimes_{\mathbb C}K\), by the defining balance relation.
For \(c_i\in k\) solve
\[
        dA-sA\theta_f=\sum c_i a_i\theta_f                         \tag{1}
\]
on the first curve over \(k\). It is permissible to solve in the
whole function field over \(k\). To see this, at a pole of \(A\)
of order \(j>0\), the left side has pole order at least \(j+1\).
At a higher pole of \(\theta_f\) the second term dominates, at a
regular point the derivative dominates, and at a simple pole the
multiplier \(-j-s\operatorname{Res}\theta_f\) cannot be zero.
This also rules out moving poles. Thus if \(m_p\) bounds the pole
orders of all \(a_i\theta_f\) at \(p\), it suffices to take
\[
         A\in k\otimes_{\mathbb C}
             L\left(\sum_p\max(0,m_p-1)p\right) .
\]
Here \(L(D)\) denotes the space of functions with poles bounded by
a divisor, on the curve in question. The space after extension of
constants is obtained by scalar extension, for instance by writing
global sections as a kernel on a finite affine cover and using
flatness. Thus (1) is finite linear algebra over \(k\). Do the same
on the other curve, reduce the lists to bases of their spans and
test the resulting coefficient matrix for zero.

For a **sum**, \(T_f\otimes_S T_g=0\), since each element of the
first factor is killed by a power of \(\partial\) and differentiation
on the second is onto. For the mixed part write the tensor as
\(\sum_{i=0}^M(f^i/i!)\otimes b_i\) with \(b_i\in U_g\). Its test is
\[
                      \sum_{i=0}^M D_g^{M-i} b_i\ \in\
                                        D_g^{M+1} U_g .           \tag{2}
\]
Indeed polynomials through degree \(M\) form the cyclic module
\(S/(\partial^{M+1})\) generated by \(f^M/M!\). Its inclusion
survives tensoring with the flat module \(U_g\). Condition (2) uses
only successive rational primitive tests with multiplication by
\(dg\). At each step project the primitive to \(U_g\), where it is
unique since constants are in \(T_g\). A primitive of a form with
pole order \(m\) has pole order at most \(\max(0,m-1)\).
Reverse the roles for the other mixed part.

For a **product**, a term \(F^j\otimes b_j\) with \(b_j\in U_g\)
is zero exactly when
\[
                     b_j\in(D_g-j/e)U_g .
\]
Test separately for every \(j\), since the torsion is a direct sum
of eigenlines. Use (1) with \(s=j/e\) on the other curve, and project
any solution to \(U_g\). At a simple pole of \(\theta_g\) enlarge
the pole bound to allow a positive integer order
\(-s\operatorname{Res}\theta_g\) if such an integer occurs, since
only then can the leading term cancel. Reverse the roles for
\(U_f\otimes_S T_g\). Finally on \(T_f\otimes_S T_g\) only the pairs
of equal eigenvalues survive, each in its own one-dimensional
summand. These rules prove the proposition.

For example, even with both factors outside the torsion spaces,
\((D_f a)\otimes b-a\otimes(D_g b)\) is zero in the tensor product.
Conversely the product case can retain a nonzero class with a torsion
factor. For example take \(f=u\), \(g=v\), \(K=\mathbb C(u)\)
and \(L=\mathbb C(v,Y)\) with \(Y^2=v^3-v\). The tensor
\(1\otimes v/Y\) survives since \(dR=dv/Y\) has no rational
solution on the elliptic curve. The right side is nonzero
holomorphic, as seen in a square-root parameter at the three
finite branch points and at infinity.

## Two negative powers in a plane chart

**Theorem PlaneTwoPowerPeriod.**
Let \(q>r>0,\ \ell\ge1\) be integers, \(w=x^\ell y+R_0(x)\)
with \(R_0(0)=0,\ \deg R_0<\ell\), allowing zero. Suppose
\[
       P=x^{-q} A(w)+x^{-r} B(w),\qquad
                   A,B\in\mathbb C[w]\setminus\{0\}
\]
is polynomial in \(x,y\), a submersion and has all fibres irreducible.
Then \(P\) is affine linear in a source variable or its time form has
no rational primitive on the generic level. The proof gives an actual
period at infinity when \(a=\operatorname{ord}_0 A>1,\ r>1\).

If \(P\) is constant on a coordinate line it is affine linear in
the defining coordinate, by smoothness and irreducibility. Exclude
this case. Then \(A,B\) have no common root. Otherwise \(w-c\)
divides \(P\) in the localization at \(x\). Irreducibility and reducedness of \(P=0\), and the fact
that \(x\) does not divide \(P\), force
\(P\) to be a constant multiple of the primitive part of \(w-c\)
as a polynomial in \(y\). This part is linear in \(y\), with
coefficient \(x^{\ell-d_0}\) where
\(d_0=\min(\ell,\operatorname{ord}_0(R_0-c))\). Its restriction
at zero is constant unless \(d_0=\ell\), which gives a multiple of
\(y\). Both alternatives were excluded.

If \(R_0=0\), evaluating at \(y=0\) gives a polynomial tending to zero
at infinity and hence identically zero, again excluded. Set
\(d=\operatorname{ord}_0 R_0\) with \(1\le d<\ell\) and \(s=q-r\).
Necessarily \(A(0)=0,\ B(0)\ne0\) by polynomiality at \(x=0\)
and coprimality. At fixed \(y\), the two summands must cancel at
order \(-r\), so \(ad=s\). Their first term depending on \(y\)
occurs at order \(\ell-d-r\) with nonzero linear coefficient from
\(A\), since \(w/x^d\) first varies there after the factor \(x^{-r}\)
is removed. Nonconstant restriction gives
\[
                          \ell=d+r,\qquad s=ad .                 \tag{3}
\]
In particular the restriction is affine linear. For inversion alone
this also gives [Gwoździewicz's one-line criterion](../../hessian/hc4-triangular-graphs/sources/gwozdziewicz-alg-geom-9305008v1.pdf).
We give a period argument independent of that criterion.

### The case with a beta period

Suppose \(a,r>1\). Take \(w=u^d,\ x=u v\). The leading expressions are
\[
   P=u^{-r}\big(g_0(v)+O(u)\big),\quad
   g_0(v)=A_a v^{-q}+B(0)v^{-r},\qquad
   dx\wedge dy=-d\,u^{-r}v^{-\ell}du\wedge dv ,
\]
where \(A_a=[w^a]A\). Over compact paths avoiding the zeros and poles
of \(g_0\), put \(P=T^{-r}\) and use the analytic solution
\(u=T g_0^{1/r}+O(T^2)\) on the root cover. At fixed \(T\),
\[
         \omega=\frac d r\,T\left(
            v^{-\ell}g_0^{1/r-1}+O(T)\right)dv .
\]
These expansions are uniform on the path by the implicit function
theorem. The fixed paths on the cover produce closed paths on the
nearby plane levels by uniqueness of the solution. A nonzero
period on a lifted path suffices even if the chart is not birational.

Set \(z=(A_a/B(0))v^{-s}\). Up to a nonzero constant the leading
differential is
\[
                      z^{1/a-1}(1+z)^{1/r-1}\,dz .               \tag{4}
\]
For instance the power of \(v\) after extracting \(v^{-r}\) from
\(g_0\) is \(v^{-d-1}\). The commutator of positive loops around
\(0,-1\) lifts closed on the cover where \(v\) and \(g_0^{1/r}\)
are defined. Indeed one only needs roots of \(z\) and \(1+z\).
Shrinking the circles onto the segment gives the Euler beta integral
\(\int_0^1 t^{1/a-1}(1-t)^{1/r-1}dt\) times a nonzero phase and
the two factors \(1-\exp(2\pi i/a),1-\exp(2\pi i/r)\), up to sign.
The circular contributions vanish by positivity of the exponents
\(1/a,1/r\), and the four traversals give the two factors by branch
continuation. Thus the original period has nonzero coefficient at
\(T\), proving nonvanishing on every sufficiently large finite level.

### When the leading period degenerates

If \(B\) is constant, differentiation at fixed \(w\) shows that
\(A'\) has no zero away from the roots of \(A\). Otherwise solve
\(x^s=-q A/(rB)\) there to obtain a critical point. Counting the
zeros of \(A'\) gives \(A=A_a w^a\). By (3) and cancellation, the
level zero on \(x\ne0\) is the union of \(a\) distinct graphs
\(w=c_i x^d\), so \(a=1\). Then \(P\) is a multiple of \(y\), by
\(\ell=q\), polynomiality and \(\deg R_0<\ell\).

It remains to consider \(B\) nonconstant and either \(r=1\) or
\(a=1\). On a finite cover of the \(w\)-line take
\[
        \lambda^s=A/B,\qquad x=\lambda v,\qquad
        P=f(w)g(v),\quad f=B/\lambda^r,\quad
        g=v^{-q}+v^{-r}.
\]
Use any field obtained by adjoining one root. The source functions
\(x,y\) belong to the tensor ring. The area coefficient relative to
\(d\log f\wedge d\log g\) is the negative of the product
\[
          h=\lambda^{1-\ell}\frac{f}{df/dw},\qquad
          k=v^{-\ell}\frac{g}{dg/dv}.
\]
Here \(f\) is nonconstant since it has a pole over zero. The function
\(k\) has a pole at \(v^s=-q/r\), where \(g\) is finite and nonzero.
Thus exactness requires \(h\) to be a Laurent polynomial in a root
of \(f\) by the tensor test.

At a root of \(B\) of multiplicity \(j\), \(f\) has positive order
\(qj/s\) and \(h\) has order \(1+(\ell-1)j/s\), measured in the
base parameter before multiplying by the ramification index. Thus the
smallest exponent of \(f\) in that Laurent expression must be
\((\ell-1+s/j)/q\). At zero \(f\) has order \(-r/d\) and \(h\)
has order \(1-(\ell-1)/d\). Thus the largest exponent must be
\((r-1)/r\). For \(r=1\) the largest is zero whereas the smallest
is positive. For \(a=1\) one has \(\ell=q\) and the smallest is
strictly larger than \((q-1)/q>(r-1)/r\). This contradiction finishes
the proof.

The beta period used only the leading terms and (3). It therefore
persists for any other polynomial with the same leading expression
in \(u,v\) in that chart, irrespective of how many lower terms it has.
