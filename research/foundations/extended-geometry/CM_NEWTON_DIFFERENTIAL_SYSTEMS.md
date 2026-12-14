# Counting values of differential systems over finite fields

A system of functions can satisfy many algebraic relations. To use
Stepanov's method it suffices to separate short powers of the input
**after** taking account of all relations over the field of derivative
constants. We give a matrix test for this separation. It avoids both
successive elimination of the functions and a classification of their
relations.

For example, consider the two polynomials
\[
 L_1=\sum_{j=1}^{p-1}x^j/j,\qquad L_2=\sum_{j=1}^{p-1}x^j/j^2.
\]
Every plane curve of bounded degree contains \((L_1(x),L_2(x))\)
for at most \(O(p^{3/4})\) inputs \(x\in\mathbf F_p\). More generally,
for \(r\) successive finite polylogarithms the exponent is
\[
           1-\frac1{\max(r+2,2r)} .                            \tag{1}
\]
For \(r=2,3,4\) this gives \(3/4,5/6,7/8\) in place of
\(4/5,8/9,16/17\) in the [successive resultant proof](CM_NEWTON_TRUNCATED_VALUES.md).
The same improvement holds for the polyexponentials. We also obtain
bounds for finite multiple polylogarithms and mixed systems with
actual relations.

## A test on small matrices

Here is the simplest case to use. Let \(p\) be prime,
\(k=\overline{\mathbf F}_p\) and \(H=(H_1,\ldots,H_r)\) a list of
polynomials over \(k\) of degrees \(O(p)\). Write \(y\) for an
independent variable that will stand for \(x^p\). Suppose
\[
        H'=\sum_{\nu=1}^m
        \frac{A_\nu(x^p)H+b_\nu(x^p)}{x-\alpha_\nu},              \tag{2}
\]
with distinct \(\alpha_\nu\in k\) and coefficients of bounded rational
degree in \(y\). Form the augmented matrices
\[
                N_\nu=\begin{pmatrix}0&0\\ b_\nu&A_\nu\end{pmatrix}.
\]
Check that each \(N_\nu\) and their sum are nilpotent over \(k(y)\).
Strict triangularity in one common basis suffices.

**Corollary (simple poles).** Under these checks, for any polynomial
\(P(y,T)\) of bounded degree over \(k\), either
\(P(x^p,H(x))=0\) identically or
\[
     \#\{u\in\mathbf F_p:P(u,H(u))=0\}
              \ll p^{1-1/\max(r+2,2r)}.                        \tag{3}
\]
In the identity case every input works. In particular every level of
a nonconstant coordinate satisfies the bound. The constants depend
only on the stated bounds, \(r\) and \(m\).

The check for an exceptional target is ordinary polynomial substitution.
For example \(P(y,T)=T_2-yT_1\) vanishes everywhere on the prime
field if \(H_2=x^pH_1\). Retaining \(x^p\) also in the differential
equation is what makes this distinction possible.

## General form

Give \(T_1,\ldots,T_r\) fixed positive integer weights \(w_i\).
Put \(K=k(y)\), \(w=\max w_i\) and let \(V_c\) be the polynomials
in \(K[T]\) of weighted degree at most \(c\). Use \(K\)-derivations
\(C,N_1,\ldots,N_m\) of \(K[T]\) preserving the weight filtration.
This means that their values on \(T_i\) have weight at most \(w_i\).
Assume bounded numerator and denominator degrees in \(y\) on these
generators. Let
\[
      \nabla=\partial_x+C+\sum_{\nu=1}^m\frac{N_\nu}{x-\alpha_\nu}.
                                                                  \tag{4}
\]
For a solution \(H\) we require (4) on \(T_i\), evaluated at
\(y=x^p,T=H\), to be \(H_i'\). We allow rational functions
\(H_i\in k(x)\) of height \(O(p)\), meaning both degrees after
cancellation are \(O(p)\). Only inputs at which all \(H_i\) are
finite are counted.

Use the following two tests over an algebraic closure of \(K\).
Both are on \(V_w\), independently of the size of the auxiliary box.

1. \(C\) is diagonalizable. Write \(E_\lambda\) for its eigenspaces
   and \(\pi_\lambda\) for the corresponding projections. Put
   \(B=\sum_\nu N_\nu\) and \(B_0=\sum_\lambda\pi_\lambda B\pi_\lambda\).
2. The \(\mathbf F_p\)-span of all eigenvalues of the individual
   \(N_\nu\) and of \(B_0\) has zero intersection with \(\mathbf F_p\).
   Equivalently, this span does not contain 1. In particular all these
   eigenvalues may be zero.

For (2) with weights one, \(C=0\) and \(B_0=B\). The action on
linear polynomials uses the transpose convention for coefficient
vectors, which leaves the nilpotence tests unchanged.

**Theorem (differential systems).** Under tests 1 and 2, (3) holds.
The same dichotomy holds for inputs \(u\in k\) satisfying
\(u^p=\phi(u)\) with any fractional linear \(\phi\) over \(k\),
using the condition \(P(u^p,H(u))=0\). To prescribe coefficients
depending on \(u\) instead, substitute \(\phi^{-1}(y)\) in those
coefficients and clear denominators.

One may replace \(r\) in the exponent by any fixed \(s\ge1\) for which
\[
 h(c)=\dim_{k(x^p)}
       \operatorname{span}\{H^\gamma:\ \textstyle\sum_i w_i\gamma_i\le c\}
       \ \le C_0(c+1)^s .                                      \tag{5}
\]
The condition is needed only for \(c\le 2p^{1/\max(s+2,2s)}\).
Taking \(s=r\) is automatic. To improve it, any known relations
giving the required upper bound by monomial reduction suffice.
No generators of the full ideal of relations are required. The
constant in (3) may additionally depend on the weights and \(C_0,s\).

The proof has two parts. A rank calculation over \(K(x)\) separates
the powers of \(x\). A dimension count in the ring generated by
\(x^p,H\) then builds the auxiliary polynomial. All bounds below
are uniform in the locations of the poles and in the coefficients
subject to the specified degree bounds.

## Why the matrix test works

On products and exterior products an operator acts here by the
Leibniz rule, summing its actions on the factors. We use this
convention even for a matrix acting on an exterior power.

**Lemma (constant subspaces).** Suppose \(W\) is a finite-dimensional
\(K\)-space carrying operators \(C,N_\nu\) satisfying tests 1 and 2
on \(W\). A subspace of \(K(x)\otimes_K W\) preserved by (4) is
defined over \(K\) if its maximal minors, as projective coordinates,
admit a polynomial representative of \(x\)-degree less than \(p\).

**Proof.** For dimension \(q>0\), wedge a basis and clear common
factors to get a primitive polynomial vector \(v\) in \(\bigwedge^q W\)
of degree \(j<p\). Stability implies
\[
       v'+Cv+\sum_\nu \frac{N_\nu v}{x-\alpha_\nu}=g(x)v
                                                               \tag{6}
\]
for a rational \(g\), using the induced operators. At every finite
point some component of \(v\) is a unit. Thus \(g\) has at most
simple poles at the indicated points and no others. Its residues
\(\rho_\nu\) are eigenvalues of the induced \(N_\nu\), by taking
residues of (6). At infinity \(g\) is bounded by comparison in
a component of degree \(j\). Write
\(g=\lambda+\sum_\nu \rho_\nu/(x-\alpha_\nu)\).

The leading vector \(v_j\) belongs to the \(\lambda\)-eigenspace
of the induced \(C\). In the next coefficient of (6), projection
onto this eigenspace kills \((C-\lambda)v_{j-1}\), giving
\[
             jv_j+\pi_\lambda Bv_j=(\textstyle\sum_\nu\rho_\nu)v_j .
\]
This comparison also works for \(j=0\) by Laurent expansion.
The part of \(B\) preserving the \(C\)-eigenvalue on a wedge is the
operator induced by \(B_0\). Indeed a term changing one factor's
eigenvalue changes the sum by the same nonzero difference. Each
exterior eigenvalue is a sum of original eigenvalues, by triangularizing
the corresponding operator individually. Thus \(j\) in the prime field
belongs to the span in test 2, so \(j=0\). The Plücker coordinates
are constant. Row reduction at any nonzero maximal minor now gives
a basis over \(K\). The zero space is immediate. \(\square\)

Both tests pass from \(V_w\) to \(V_c\) for every \(c\) and to any
quotient by a common invariant subspace. Indeed restrictions to
\(V_{w_i}\) inherit the tests, since the spectral projections are
polynomials in \(C\). Products of these spaces with the sum of
the indicated weights at most \(c\), together with constants, span
\(V_c\). Use the multiplication map from the direct sum of the
corresponding tensor products. Eigenvalues add under the Leibniz
action. The block-preserving part on a tensor product comes from
\(B_0\) on the factors by the same one-factor argument as above.
The multiplication map intertwines every operator, and passage to
an invariant quotient preserves diagonalizability of \(C\) and
can only remove eigenvalues from each test.

## Separating the powers of the input

Clear denominators in (4) by a nonzero polynomial \(A(x,y)\) equal
to \(\prod_\nu(x-\alpha_\nu)\) times a common denominator in \(y\).
Write \({\cal D}=A\nabla\). Choose \(d\ge1\) bounding the \(x,y\)
degrees of its coefficients separately. It preserves the weight
bound, and one application increases each of the other two degrees
by at most \(d\). We take \(p>d\), so \(A(x,x^p)\ne0\).

Let \(I_c\subset V_c\) consist of all \(G(y,T)\) vanishing on
\(y=x^p,T=H\). Thus \(\dim_K V_c/I_c=h(c)\). The following is the
key separation statement.

**Lemma (separation).** Fix \(a\ge d\) and \(c_*\ge0\), put
\(M=(r+1)h(c_*)\), and assume
\[
                    Ma+dM(M-1)/2 < p .                       \tag{7}
\]
For \(0\le c\le c_*\), if \(F=\sum_{i=0}^a x^i F_i(y,T)\) with
\(F_i\in V_c\) vanishes on substitution, then every \(F_i\in I_c\).
Moreover \(I_c\) is preserved by \(C\) and every \(N_\nu\).

**Proof.** Induct on \(c\). For \(c=0\) use the independence of
\(1,x,\ldots,x^{p-1}\) over \(k(x^p)\). At the next step quotient
\(V_c\) by
\[
           J_c=I_{c-1}+\sum_i T_i I_{c-w_i},
\]
with negative indices interpreted as zero. This subspace lies in
\(I_c\) and is invariant. For the latter assertion, when a derivation
hits \(T_i\), each monomial of its image times an element of
\(I_{c-w_i}\) belongs to \(J_c\). For a nonconstant monomial factor
out one \(T_j\) and use that the remaining product is in \(I_{c-w_j}\).
For the constant monomial use \(I_{c-1}\). The other terms use
induction directly. The dimension of \(W=V_c/J_c\) is at most
\(h(c-1)+\sum_i h(c-w_i)\le M\), since every monomial of weight
exactly \(c\) is a variable times a smaller monomial.

Pass \(F\) to \(W[x]\). If its image is zero the conclusion on its
coefficients holds. Otherwise form the rows
\[
                       F,\ {\cal D}F,\ {\cal D}^2F,\ \ldots
\]
in a fixed \(K\)-basis of \(W\). Stop just before the first dependence
over \(K(x)\), retaining \(q\le M\) independent rows. Their span is
stable under \(\nabla\), since \({\cal D}=A\nabla\) and the next
row is already in the span. All rows evaluate to zero, because
evaluation intertwines \({\cal D}\) with \(A(x,x^p)d/dx\), and the
discarded subspace consists of relations.

Every \(q\)-row minor has degree at most \(qa+dq(q-1)/2<p\) in
\(x\). By the constant subspace lemma the row space has a \(K\)-basis.
A nonzero pivot minor stays nonzero on \(y=x^p\), by independence of
the first \(p\) powers over \(k(x^p)\). Thus pivot reduction is valid
also after substitution. Each constant basis row evaluates to zero
and lies in \(I_c/J_c\). The original row is therefore a polynomial
in \(x\) with all coefficients in \(I_c/J_c\), as is seen by
projecting to the quotient by this constant space.

Finally for \(G\in I_c\), apply the just proved separation to
\({\cal D}G\), whose \(x\)-degree is at most \(d\le a\). Modulo
\(I_c\) the resulting polynomial is zero. Divide by \(A\) and take
partial fractions in \(x\) with \(y\) fixed. The constant term and
each residue give \(CG,N_\nu G\in I_c\). This finishes the induction.
\(\square\)

## Multiplicity in the quotient

**Proof of the differential systems theorem.** Write
\(D_s=\max(s+2,2s)\). Choose
\[
             n=\lfloor\delta p^{1/D_s}\rfloor,\quad
             a=n^2,\quad c_*=2n .
\]
By (5) the left side in (7) is \(O(n^{s+2}+n^{2s})\), so small
fixed \(\delta>0\) suffices. We work for sufficiently large \(p\).
If \(P(x^p,H)\) is identically zero the assertion follows at once.
Otherwise bound both the \(y\)-degree and the weight of \(P\) by a
fixed integer \(b\ge1\).

Write \(R(B,c)\) for the \(k\)-space spanned by
\((x^p)^j H^\gamma\) for \(0\le j\le B,\ w\cdot\gamma\le c\),
and \(h_0(B,c)\) for its dimension. Unlike (5) this counts over
\(k\), with a bound on the powers of \(x^p\). We use
\[
                  h_0(O(n^2),2n)\ll n h_0(n,n).               \tag{8}
\]
To see this cover the interval of \(y\)-exponents by \(O(n)\)
translates of \([0,n]\). Cover the weight ball of radius \(2n\)
by a bounded number of translates of the ball of radius \(n\),
for example by rounding each exponent down to a multiple of
\(\lfloor n/(rw)\rfloor\). Multiplying by the corresponding fixed
monomial cannot increase the dimension of each copy.

Take an auxiliary polynomial \(F(x,y,T)\) with separate degrees at
most \(a,n\) in \(x,y\) and weight at most \(c\in[n,2n]\).
By separation its space of evaluations has dimension exactly
\[
                         (a+1)h_0(n,c).                       \tag{9}
\]
We impose multiplicity \(t=\lfloor\epsilon n^2\rfloor\), for small
fixed \(0<\epsilon<1\). For \(0\le i<t\) first specialize
\({\cal D}^i F\) at \(x=\phi^{-1}(y)\), clearing the linear denominator
to power \(a+di\). Call the result \(G_i(y,T)\). Its \(y\)-degree
is at most \(a+n+2di\) and its weight is at most \(c\).
Choose \(B_c=(2+2d)n^2+c\). Impose
\[
          G_i(x^p,H)\ \in\ P(x^p,H) R(B_c-b,c-b).
\]
Since multiplication by \(P(x^p,H)\) is injective in \(k(x)\), the
number of linear conditions per step is bounded by
\[
        h_0(B_c,c)-h_0(B_c-b,c-b).                             \tag{10}
\]
Here the specializations at \(x=\phi^{-1}(y)\) for imposing
conditions and \(y=x^p\) for testing identities have distinct roles.

Sum (10) over \(n\le c\le2n\). Since \(B_c-b=B_{c-b}\), all but
the end terms cancel, giving at most \(b h_0(B_{2n},2n)\).
By (8) some \(c\) has cost \(O(h_0(n,n))\) per step.
For small enough \(\epsilon\) the total cost is strictly below (9).
We can therefore take \(F\) with nonzero evaluation
\(Q(x)=F(x,x^p,H(x))\). This uses no freeness assumption on the
monomials in \(H\).

At a counted input \(u\), all the \(G_i(u^p,H(u))\) vanish.
Indeed membership is a rational function identity and every term
on its right is regular there. Since \(\phi^{-1}(u^p)=u\) is finite,
the factors used to clear its denominator are units. Away from the
zeros of \(A(u,u^p)\), the first \(t\) iterates starting at zero
of \(A(x,x^p)d/dx\) on \(Q\) thus vanish at \(u\). This gives
multiplicity at least \(t\) by triangularity and \(t<p\).
The excluded inputs cost \(O(1)\), since the poles \(\alpha_\nu\)
are fixed in \(x\) and \(u\mapsto u^p\) is injective.
Clearing the denominators of the \(H_i\) to power \(2n\) gives
a numerator of degree \(O(a+np)=O(np)\) for \(Q\). Hence the
count is \(O(p/n)\), as claimed. The finitely many smaller primes
are absorbed by the graph bound \(p+1\). The simple-pole corollary
follows with \(\phi(x)=x\). \(\square\)

## Checking whether a condition is exceptional

For fixed weight \(b\) and large \(p\) the separation lemma always
applies through \(b\). Thus the space \(I_b\) of relations is stable
under all the generators and their Lie brackets. If their Lie algebra
over \(K\) contains each translation \(\partial_{T_i}\), then
\(I_b=0\). Otherwise a nonzero relation of least ordinary degree in
\(I_b\) would give a smaller one by partial differentiation, since
\(b<p\) and nonzero elements of \(K\) do not vanish on substitution.
This test is optional. Direct substitution is enough even if many
relations occur.

### Finite multiple polylogarithms

For a fixed list \(\mathbf a=(a_1,\ldots,a_l)\) of positive integers,
write \(v=\sum a_i\). Put
\[
 F_{\mathbf a}(x)=
   \sum_{p>n_1>\cdots>n_l>0}
     \frac{x^{n_1}}{n_1^{a_1}\cdots n_l^{a_l}},\qquad F_\varnothing=1 .
\]
This is the strict first-variable convention in
[Sakugawa and Seki, Definition 1.2](https://arxiv.org/pdf/1509.07653).

**Corollary (multiple polylogarithms).** For \(p>l\) every level of
\(F_{\mathbf a}\) has \(O_{\mathbf a}(p^{1-1/\max(v+2,2v)})\)
prime-field inputs. Any bounded-degree polynomial condition on the
\(v\) successive nonempty indices obtained by decreasing the first
entry or deleting it at 1 has this same bound unless the substitution
test gives an identity.

**Proof.** For the tail \(\mathbf b\) the equations are
\[
    F'_{j,\mathbf b}=F_{j-1,\mathbf b}/x\quad(j>1),\qquad
    F'_{1,\mathbf b}
        =\frac{F_{\mathbf b}(x)-x^{p-1}F_{\mathbf b}(1)}{1-x}.
\]
The second equation sums a geometric progression from \(n_2+1\)
to \(p-1\), or from 1 for the empty tail. Replace \(x^{p-1}\) by
\(y/x\). Both residues are strictly triangular on the list ordered
by weight with the constant first. The coefficient at \(x^l\)
comes from a single chain and is nonzero for \(p>l\). Thus a constant
level is never exceptional. \(\square\)

### Mixing logarithms and exponentials

For a nonzero scale \(\lambda\in k\) take initial segments of
\[
 L_i(\lambda x)=\sum_{j=1}^{p-1}\frac{(\lambda x)^j}{j^i}
    \quad(i\ge1),\qquad
 E_i(\lambda x)=\sum_{j=1}^{p-1}\frac{(\lambda x)^j}{j!\,j^i}
    \quad(i\ge0).
\]
Scales within each family are distinct. Denote the total number of
listed polynomials by \(r\).

**Corollary (mixed values).** The bound (1) holds for every
bounded-degree polynomial condition on this list, with the identity
exception. If no two exponential scales are opposite, every nonzero
such condition is nonexceptional for sufficiently large \(p\).
The constants are uniform in the nonzero scales.

**Proof.** Use \(Z_\mu=1+E_0(\mu x)\) as the first exponential
coordinate. For each logarithm chain
\[
 L_1(\lambda x)'=\frac{-\lambda^p y}{x}
       +\frac{\lambda^p y-1}{x-1/\lambda},\qquad
 L_i(\lambda x)'=L_{i-1}(\lambda x)/x\quad(i>1).
\]
Here and below the prime differentiates the whole composite.
For the exponentials Wilson's congruence gives
\[
 Z_\mu'=\mu Z_\mu+\frac{\mu^p y}{x},\qquad
 E_1(\mu x)'=(Z_\mu-1)/x,\qquad
 E_i(\mu x)'=E_{i-1}(\mu x)/x\quad(i>1).
\]
All residues are strictly triangular. The constant operator is
\(C=\sum_\mu\mu Z_\mu\partial_{Z_\mu}\). Dropping terms changing
its eigenvalue leaves \(B_0\) strictly triangular as well. This
verifies the tests.

Each logarithm has a separate residue at \(1/\lambda\) supplying
translation in its first coordinate. Bracketing with the residue
at zero supplies all its successors. On the residue at zero use the
operator \([C,-]\). Besides weight zero its terms have weights
\(-\mu\) from \(\mu^p y\partial_{Z_\mu}\) and \(+\mu\) from
\(Z_\mu\partial_{E_1(\mu x)}\) if present. With no opposite scales,
polynomial interpolation in \([C,-]\) isolates each translation
in \(Z_\mu\). Again brackets with the residue at zero give all
successors. The translation test proves the last assertion. \(\square\)

For one chain of length \(r\) this proves (1), including the plane
curve example in the introduction. For opposite scales there really
are relations. With \(Z_\pm=1+E_0(\pm x)\), \(U_\pm=E_1(\pm x)\),
\[
                  Z_+ Z_- + x^p(U_+-U_-)=1 .                  \tag{11}
\]
Its derivative vanishes by the system. The left side is even of
degree at most \(2p-1\), so is constant for odd \(p\), and its
constant term is 1. The target \(Z_+Z_-+y(U_+-U_-)-1\) thus
vanishes on every prime-field input. For every other condition
passing the nonidentity test one can take \(s=3\) instead of 4 in
(5), since \(U_-\) is expressible in \(Z_+,Z_-,U_+\) over \(k(y)\)
with degree two. This gives exponent \(5/6\) in place of \(7/8\).

### A nonlinear example

For \(p>3\) put \(U=L_1(x)\) and take the polynomial \(V\) with
\(V'=U^2/x\) and no powers divisible by \(p\). This primitive exists
since
\([x^p]U^2=-\sum_{j=1}^{p-1}1/j^2=0\), the only possible obstruction.
Give \(U,V\) weights 1 and 2. The residues are
\(-y\partial_U+U^2\partial_V\) and \((y-1)\partial_U\).
They and their sum act strictly triangularly on
\(1,U,U^2,V\). Two brackets with \(\partial_U\) give
\(2\partial_V\) from the first residue. Thus every nonzero
bounded-degree polynomial condition on \(U,V\) has \(O(p^{3/4})\)
solutions for large \(p\). The weight test counts two variables even
though the vector field is quadratic.

### Nonzero eigenvalues

**Corollary (Gauss and Kummer subfamilies).** Take either of the
following truncations through \(p-1\).
\[
 \begin{array}{ll}
 H={}_2F_1^{(p)}(\alpha,\beta;1;x),&
 \alpha\beta\ne0,\quad 1\notin\mathbf F_p\alpha+\mathbf F_p\beta,\\
 H={}_1F_1^{(p)}(\alpha;\beta;x),&
 \alpha\ne0,\quad 1\notin\mathbf F_p\alpha+\mathbf F_p(1-\beta).
 \end{array}
\]
Every level of \(H\) on the prime field has \(O(p^{3/4})\) points
with an absolute constant.

**Proof.** In both cases the stated conditions ensure no earlier
cutoff, including in the Kummer denominator where either
\(\beta=1\) or \(\beta\notin\mathbf F_p\). Write \(U=H,V=xH'\).
For Gauss the [coefficient recurrence](CM_NEWTON_TRUNCATED_VALUES.md#a-second-order-equation-with-a-retained-top-term)
gives \(C=0\) and
\[
  N_0(U,V)=(V,\kappa y),\qquad
  N_1(U,V)=(0,-\alpha\beta U-(\alpha+\beta)V-\kappa y),
\]
where the subscripts denote pole locations and
\(\kappa=-(\alpha-1)(\beta-1)[x^{p-1}]H\). On linear polynomials
including constants the individual eigenvalues lie in
\(\{0,-\alpha-\beta\}\), and those of their sum are
\(0,-\alpha,-\beta\).

For Kummer the [last coefficient](CM_NEWTON_KUMMER_AND_GAUSS.md#moving-the-last-term-to-degree-p)
gives
\[
   C(U,V)=(0,V+\alpha U),\qquad
   N_0(U,V)=(V,(1-\beta)V+\kappa y),\qquad
   \kappa=-(\alpha-1)[x^{p-1}]H .
\]
In the basis \(1,U,V+\alpha U\), \(C\) is diagonal of eigenvalues
\(0,0,1\). The residue has eigenvalues \(0,0,1-\beta\). Its
block-preserving part has eigenvalues \(0,-\alpha,1-\beta+\alpha\).
This verifies both tests. Neither \(H\) is constant, by its linear
term. Apply the theorem with \(r=2\). \(\square\)

These subfamilies improve the earlier \(4/5\) level exponent where
the span test holds. The earlier theorems have wider parameter
ranges. In particular this test does not handle arbitrary rational
Kummer parameters.

## Limits and antecedents

Both matrix hypotheses have a role. With \(H=x^{(p-1)/2}\) the
single residue is \(-1/2\), and level 1 contains half of
\(\mathbf F_p^\times\) despite the failure of the identity test.
With \(H=x,\ H'=1\), the constant operator is a nonzero nilpotent
translation. The condition \(T-y=0\) holds throughout \(\mathbf F_p\),
yet \(x-x^p\ne0\) as a polynomial. Dropping diagonalizability would
therefore also invalidate the stated criterion.

[Ghosh and Ward, pp. 2–3 and Theorems 1–2](https://arxiv.org/pdf/1210.1893)
use the Stepanov construction for truncated series and obtain
logarithmic savings for the higher chains. Their discussion after
Theorem 2 singles out degree growth. The derivative rows have a
precedent in [Fischler, (1.1) and Theorems 1–2](https://arxiv.org/pdf/1609.09770),
which concern complex Padé remainders with large prescribed orders.
[Zorin, Theorem 1.1 and §1.2](https://arxiv.org/pdf/1103.1174)
studies local multiplicity via stable ideals. Here the determinant
comparison uses prime characteristic and the embedding
\(k(y)\to k(x)\) at \(y=x^p\). The count concerns many inputs even
when the solution satisfies exact polynomial identities. These are
methodological comparisons. No priority claim or external review
is implied.

## Exact test over the coefficient field

The function `matrix_test(C, residues)` in the checker takes the
matrices on \(V_w\) in one common basis over an exact field of prime
characteristic. There is no need to construct a splitting field.
The system identity, weight bounds and heights are separate inputs.
For example the matrices for \(1,L_1,L_2\) can be tested in SageMath
using the following Python after importing the function.

```python
from sage.all import GF, PolynomialRing, matrix
from verify_cm_newton_differential_systems import matrix_test

K = PolynomialRing(GF(101), "y").fraction_field()
y = K.gen()
R = matrix(K, [[0, 0, 0], [-y, 0, 0], [0, 1, 0]])
S = matrix(K, [[0, 0, 0], [y-1, 0, 0], [0, 0, 0]])
assert matrix_test(0*R, [R, S])
```

**Proposition (spectral algorithm).** The following procedure decides
the two tests by exact field operations.

* Check separability of the minimal polynomial of \(C\). If it holds,
  project \(B\) onto the kernel of \(X\mapsto CX-XC\) along the
  image of this map to obtain \(B_0\).
* Take the list of matrices \(R_i=N_1,\ldots,N_m,B_0\), of size \(l\)
  each. Let \(q\) be a power of \(p\) at least \(l\). Form the column
  \(v_j\) by concatenating the entries of all \(R_i^{q p^j}\).
  These are ordinary matrix powers. At the first linear dependence
  \(v_j=\sum_{i<j}c_i v_i\), accept exactly if \(\sum c_i\ne1\).

**Proof.** Separability is equivalent to diagonalizability over the
algebraic closure. In an eigenbasis the commutator multiplies each
matrix entry by the difference of the corresponding eigenvalues,
giving the indicated projection. Raising to \(q\) kills all nilpotent
Jordan parts. After a separate fixed change of basis in each block
the columns therefore list just the powers \(\xi^{p^j}\), with
\(\xi\) ranging over the \(q\)-th powers of the eigenvalues, and
some zero entries. Suppose the \(\mathbf F_p\)-span of the \(\xi\)
has dimension \(u\). Each row is an \(\mathbf F_p\)-combination of
the \(u\) rows for a basis, so \(j\le u\). Conversely
\(Z^{p^j}-\sum_{i<j} c_i Z^{p^i}\) is additive and vanishes on all
\(p^u\) elements of the span, giving \(j\ge u\). Rank is unchanged
by extending the coefficient field. Thus the span is exactly the
root set. It contains 1 precisely when \(\sum c_i=1\), and raising
to \(q\) preserves the test for membership of 1. This includes the
zero span, where the first column vanishes. \(\square\)

## Replay

Run [the companion checker](verify_cm_newton_differential_systems.py)
with `sage -python verify_cm_newton_differential_systems.py` in SageMath
10.9. It checks the differential systems and small instances of the
rank formula, including a quotient with a genuine relation.
For (11) at \(p=8191\) the rank in weight two is 14 out of 15 over
\(k(x^p)\). Allowing \(y\)-degree one gives \(h_0(1,2)=29\)
out of 30 over \(k\), and allowing also \(x\)-degree four gives
\(145=5\cdot29\) out of 150. The sampled coefficient minors certify
the lower bounds and (11) gives the upper bounds. The checker also
tests 150 strict multiple polylogarithms, both failure examples for
the matrix tests, nonsplit coefficients and the two hypergeometric
matrix patterns. These are internal checks. The asymptotic estimates
rely on the written argument.
