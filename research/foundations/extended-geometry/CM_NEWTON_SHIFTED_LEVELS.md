# Quadratic levels under shifts and fractional linear maps

For the quadratic Gauss and Kummer parameters below, one prescribed
value has at most \(O_m(p^{3/5})\) prime-field inputs by the
[fixed-degree theorem](CM_NEWTON_FIXED_DEGREE_LEVELS.md#fixed-extension-degrees).
We study the structure required of a level with more than
\(p^{1/2+\epsilon}\) inputs for fixed \(\epsilon>0\).

We prove that no arithmetic progression, geometric progression or
orbit segment of a fractional linear map contained in one level has
more than \(O_m(\sqrt p)\) distinct inputs. Every subset of a level
with additive or multiplicative doubling \(p^{o(1)}\) has at most
\(p^{1/2+o(1)}\) elements. Two distinct translates of the same
level intersect in \(O_m(p^{5/9})\) points. These estimates are
uniform in the quadratic parameters. They leave the unrestricted
single-level square-root question open.

The key is a version of the differential argument in which each
equation can have its own poles. We bound denominators column by
column in the derivative matrix, and clear them separately on
each starting monomial. This matters when the number of poles
grows as a power of \(p\).

## The families and the estimates

Let \(p>3\), \(k=\overline{\mathbf F}_p\) and \(1\le m<p\)
with \(m\) fixed. Write \(H\) for either truncation
\[
 \begin{aligned}
 G_m(x)&=\sum_{j=0}^{p-m}
       \frac{(m)_j(\alpha)_j}{j!(\beta)_j}x^j,
 &\alpha,\alpha-\beta&\in\mathbf F_{p^2}\setminus\mathbf F_p,
 &\beta&\in\{1\}\cup(\mathbf F_{p^2}\setminus\mathbf F_p),\\
 K_m(x)&=\sum_{j=0}^{p-m}\frac{(m)_j}{j!(\beta)_j}x^j,
 && &\beta&\in\mathbf F_{p^2}\setminus\mathbf F_p .
 \end{aligned}
\]
The rising products have their usual meaning. In particular these
are the same quadratic ensembles as in the earlier theorem.

**Theorem (transformed levels).** Let \(g_1,\ldots,g_r\) be distinct
fractional linear transformations over \(k\), and \(Z_i(x)\) rational
functions over \(k\) of height at most \(h\) (both degrees bounded by
\(h\)). Count \(x\in\mathbf F_p\) at which every argument and target
is finite and
\[
                       H(g_i(x))=Z_i(x)\quad(1\le i\le r).
\]
Write \(N\) for this count. One can use \(s=\lceil r/6\rceil\)
in the following estimate, for every \(1\le c<p\):
\[
                N\ll_{m,h} (c+1)\sqrt p+
                          \frac p{\binom{c+s}{s}}.                \tag{1}
\]
For \(K_m\) one can use \(s=2r\). For \(G_m\) one can also use
\(s=2r\) if the maps are all translations \(x+b_i\), or all
dilations \(\lambda_i x\) with \(\lambda_i\ne0\).

In particular, for either family and arbitrary such maps, if
\(r\ge p^\delta\) for fixed \(\delta>0\), the bound is
\(O_{m,h,\delta}(\sqrt p)\). If \(r\ge6\log_2 p\), it is
\(O_{m,h}(\sqrt p\log p)\). For fixed \(r\) in the \(s=2r\)
cases it is
\[
                        O_{m,h,r}(p^{(2r+1)/(4r+1)}).           \tag{2}
\]
In all these assertions the maps and rational targets may vary
with the prime. For example, take just one equation \(H(g(x))=z\).
If the smallest field of definition of the projective map \(g\)
is \(\mathbf F_{p^e}\), conjugating by powers of the square of
Frobenius fixes \(H\) and supplies \(e/\gcd(e,2)\) distinct maps
with prescribed conjugate targets. Thus \(e\ge p^\delta\) gives
\(O_{m,\delta}(\sqrt p)\) inputs. Here the extension growth is
in the input map, with the original quadratic parameters fixed.

## A differential estimate with separate denominators

Write \(F=k(y)\), with \(y\) constant under differentiation in
\(x\). Let \(T_i(x)\in k[x]\) have degree at most \(p\), for
\(1\le i\le s\). Suppose
\[
 T_i'=q_i(x)T_i+v_i(x,x^p),
 \quad q_i\in k(x),\quad v_i\in F(x).
\]
For each \(i\) let \(A_i\in k[x]\) be nonzero, with
\(A_i,A_i q_i,A_i v_i\) polynomials of degrees at most \(d\)
in \(x,y\) separately, \(d\ge1\). Allow different \(A_i\).
Use the following two tests.

1. For \(q_i\ne q_j\) the difference \(q_i-q_j\) cannot be
   \(f'/f\) for \(f\in F(x)^\times\). For example it suffices to
   find a pole of order at least two, a nonzero polynomial part
   or a residue outside \(\mathbf F_p\).
2. In each group having identical \(q_i=q\), for every nonzero
   vector \((b_i)\) over \(F\), the equation
   \[
                   R'=qR+\sum_{i:q_i=q} b_i v_i                \tag{3}
   \]
   has no solution in \(F(x)\) of \(x\)-height less than \(p\).
   Here \(v_i=v_i(x,y)\) before substitution.

Write \(\mathcal B\) for a nonempty downward closed set of \(M\)
monomials of total degree through \(c<p\) in variables \(U_i\).
Downward closure means that all divisors are included. Define
\[
 \nabla=\partial_x+\sum_i(q_iU_i+v_i)\partial_{U_i}.
\]

**Lemma (column denominators).** Under the two tests the
\(x^j T^\gamma\) for \(0\le j\le a_*,\ \gamma\in\mathcal B\)
are independent over \(k(x^p)\) whenever
\[
              M(a_*+dM)+2dcM^2<p.                              \tag{4}
\]

**Proof.** This refines the [last pivot argument](CM_NEWTON_FIXED_DEGREE_LEVELS.md#fixed-extension-degrees).
Suppose \(P\in F[x,U]\) is a nonzero relation of \(x\)-degree
at most \(a_*\) on these monomials. Take successive rows
\(P,\nabla P,\ldots\) up to just before the first dependence
over \(F(x)\), giving \(l\le M\) independent rows. Their span
is stable. All rows vanish upon substituting \(y=x^p,U=T(x)\).

In column \(\eta\) put
\[
  I_\eta=\{i:\eta_i>0\ \text{or}\ \eta+e_i\in\mathcal B\},
                  \qquad C_\eta=\prod_{i\in I_\eta} A_i .
\]
An original monomial \(\gamma\) can contribute only if
\(\gamma\ge\eta\) coordinatewise. Every index of its support
then belongs to \(I_\eta\), by downward closure. After \(j\)
derivatives the column denominator divides \(C_\eta^j\).
Indeed each step either differentiates a coefficient, increasing
a pole order by at most one, or introduces a factor \(q_i\) or
\(v_i\) from a variable still present. Moreover
\[
           \sum_{\eta\in\mathcal B}|I_\eta|
             \le 2\sum_{\gamma\in\mathcal B}
                             |\operatorname{supp}\gamma|\le 2cM. \tag{5}
\]
For the second kind of incidence charge \((\eta,i)\) to the
nonzero coordinate \(i\) of \(\eta+e_i\).

At infinity every entry grows with degree at most \(a_*+dM\).
All \(l\)-row minors have the common clearing denominator
\(\prod_\eta C_\eta^{l-1}\), of degree at most \(2dcM^2\).
Consequently their cleared degrees are below \(p\) by (4).
Every nonzero cleared minor survives \(y=x^p\), by independence
of the first \(p\) input powers over \(k(x^p)\). Thus pivot
reduction is valid on substitution, all entries of the reduced
rows have height less than \(p\) by ratios of minors, and the
reduced rows still vanish.

Order columns by decreasing total degree. Let \(B\) be the last
nonzero row in reduced echelon form, with pivot \(\gamma\).
It cannot be the constant 1. Put \(q_\eta=\sum_i\eta_i q_i\),
using multi-indices for subscripts on the left. Then
\(\nabla B=q_\gamma B\). Indeed the degree-preserving part acts
diagonally on monomials and there is no lower-degree pivot, so
the difference lies in the span with all pivot entries zero.

Choose \(i\) with \(\gamma_i>0\) and put \(\eta=\gamma-e_i\).
For \(j\) with \(\eta+e_j\in\mathcal B\), the coefficient
\(b_j^*=B_{\eta+e_j}\) satisfies
\((b_j^*)'=(q_i-q_j)b_j^*\). Thus it is zero for \(q_j\ne q_i\)
and belongs to \(F\) otherwise. Indeed a derivative constant in
\(F(x)\) belongs to \(F(x^p)\), and a nonconstant rational function
of \(x^p\) has height at least \(p\). Taking the coefficient at
\(\eta\) now shows that \(R=-B_\eta\) solves (3) for \(q=q_i\)
and \(b_j=(\eta_j+1)b_j^*\), with absent coefficients zero.
Here \(b_i=\gamma_i\ne0\). This contradicts the height bound
and proves the lemma. \(\square\)

**Proposition (many equations).** Under the two tests the
simultaneous equations \(T_i(x)=P_i(x)/Q_i(x)\), with rational
target heights at most \(h\), satisfy (1) with implied constant
depending only on \(d,h\). For each equation one may
also specify a set of \(O_{d,h}(1)\) exceptional inputs on which
that equation need not hold. Only exceptions for the equations
actually used in the proof will be charged.

**Proof.** Put \(L=1+h+d,\ B=(c+1)M\) and first suppose
\[
             M\le\binom{c+s}{s},\qquad 8LB^2\le p .              \tag{6}
\]
Take the first \(M\) monomials in graded lexicographic order.
This uses at most \(M-1\) variables. Put
\(t=\lfloor B/4\rfloor,\ a=L(c+1)B\) and assume \(B\ge8\)
(the smaller case uses the trivial estimate).
For an individual monomial let \(D_\gamma=\prod_{\gamma_i>0} A_i\).
Take the auxiliary polynomial
\[
              \sum_{\gamma\in\mathcal B}D_\gamma^t
                      P_\gamma(x,y)U^\gamma,                    \tag{7}
\]
where the unknown polynomials have bidegrees at most \((a,c)\).
There are \((a+1)B\) coefficients. The \(x\)-degree is at most
\(a_*=a+cdt\), which satisfies (4) by (6).

Apply \(\nabla^j\) for \(0\le j<t\). In each summand the
coefficients stay polynomial and divisible by \(D_\gamma^{t-j}\),
since each step can only lower variable exponents. The degrees in
\(x,y\) are at most \(a_*+dj,c+dj\), respectively.
Substitute \(y=x,\ U_i=P_i(x)/Q_i(x)\) and require the result
to vanish identically. Clearing all target denominators costs
at most \(hcM\) degrees, using the product of the \(Q_i\) to
the maximum exponents occurring in the chosen monomials. The
number of linear conditions is at most
\[
                  t(a_*+c+2dt+hcM+1)< (a+1)B .
\]
Indeed \(cdt+2dt\le a/2\) and \(c+hcM+1\le a\).

Choose a nonzero solution. After \(y=x^p,\ U_i=T_i(x)\), (7)
is nonzero by the lemma and has degree at most \(a_*+2cp\).
Away from zeros of the used \(A_i,Q_i\) and the permitted
exceptions, the imposed identities give vanishing of the first
\(t\) derivatives starting at order zero. Here \(x^p=x\) at the
input and \(t<p\). Thus the number of inputs is
\[
       O_{d,h}(M)+(a_*+2cp)/t\ll_{d,h}p/M .
\]
Take the largest integer \(M\) satisfying (6). If even \(M=1\)
fails, the first term of (1) suffices up to a constant depending
on \(d,h\). This proves the proposition. \(\square\)

## Checking the fractional linear transformations

**Proof of the transformed levels theorem.** First take \(m=1\)
and write \(J=H_1\) for the corresponding first polynomial.
Recall [equations (9) and (10)](CM_NEWTON_SQUARE_ROOT_LEVELS.md#checking-the-hypergeometric-equations).
With \(u=1-\beta,\ h_*= [x^{p-1}]J\), one has
\[
 J'=q_0 J+V(x^p)/A,\qquad
 \begin{array}{c|c|c|c}
       &A&Aq_0&V(y)\\ \hline
   G_1 &x(1-x)&u+\alpha x&-u-(\alpha-1)h_* y\\
   K_1 &x&u+x&-u-h_*y .
 \end{array}
\]
The ratio \(J(x)/V(x^p)\) has just one pole on the projective
line, of order \(p\), by the height check there. Write
\(g=N/D\) with relatively prime linear or constant polynomials
and let \(N^{[p]},D^{[p]}\) denote coefficientwise Frobenius.
Use
\[
 T_g(x)=D(x)^p J(g(x)),\quad
 q_g=g' q_0(g),\qquad
 v_g=\frac{g'}{A(g)}D^{[p]}(y)
                V\left(\frac{N^{[p]}(y)}{D^{[p]}(y)}\right).
\]
The polynomial \(T_g\) has degree at most \(p\), with
\(T_g'=q_g T_g+v_g(x,x^p)\). Denominators \(ND(D-N)\)
for Gauss and \(ND^2\) for Kummer suffice, with \(d=3\).
A particular solution before substitution is
\[
       D^{[p]}(y)V\left(\frac{N^{[p]}(y)}{D^{[p]}(y)}\right)
                      \frac{J(g(x))}{V(g(x)^p)}.                \tag{8}
\]
It has one pole of order \(p\), the inverse image of the
original pole, including the possibility of infinity.

For general \(m\), the [upper-parameter recurrence](CM_NEWTON_SQUARE_ROOT_LEVELS.md#checking-the-hypergeometric-equations)
gives \(H_m(X)=P(X)J(X)+Q(X,X^p)\), with \(P\ne0\) and degrees
bounded in terms of \(m\). At \(x\in\mathbf F_p\) one has
\(g(x)^p=N^{[p]}(x)/D^{[p]}(x)\), even if \(g\) is not over the
prime field. Thus the target for \(H_m(g(x))\) gives a rational
target of bounded height for \(T_g(x)\) with \(O_m(1)\) possible
exceptions per map. When using conjugate conditions, conjugate
all coefficients, including the target, since the input is fixed.

To compare \(q_g\)'s use the differentials \(q_g\,dx\). A
logarithmic derivative gives a differential with at most simple
poles and residues in \(\mathbf F_p\), also at infinity.

* **Kummer.** The differential is \(dg+u\,dg/g\).
  Use all maps and their conjugates. For a difference to be a
  logarithmic differential the two maps must differ by a constant.
  Otherwise their difference has a simple pole, and its differential
  has a double pole. Here if the maps have the same pole its
  principal part either cancels or still has order one.
  The residues outside the prime field at the zeros then force
  the zeros to coincide, so the maps coincide. The two labels
  \(u,u^p\) are distinct modulo \(\mathbf F_p\), since a nonzero
  trace-zero element is outside \(\mathbf F_p\) for odd \(p\).
  Thus the two labels still distinguish coinciding maps. Each
  \(q_g\) itself has a double pole as a differential, so the
  homogeneous equation has no nonzero rational solution. This
  makes (8) unique and proves both tests for \(2r\) equations.
* **Gauss with \(\beta\ne1\).** At the ordered inverse images
  of \(0,1,\infty\) the residues are \(u,-u-\alpha,\alpha\),
  all outside \(\mathbf F_p\). Group the maps by their
  unordered triples. Each triple allows at most six maps.
  Choose one per triple, without conjugation. Distinct triples
  are distinguished by a residue and each (8) is again unique.
* **Gauss with \(\beta=1\).** The two marked points are the
  inverse images of \(1,\infty\), with residues
  \(-\alpha,\alpha\). For each unordered pair keep a more
  frequent ordering, retaining at least half the maps. Different
  pairs are distinguished by a residue. For a fixed ordering
  the differentials coincide, since their difference is regular
  everywhere on the projective line. In this group the poles in
  (8) are the inverse images of 0. They are distinct since any
  third marked point determines the map. Every nontrivial
  \(F\)-linear combination of (8) therefore has height at least
  \(p\). It is the unique solution of (3) since the common
  homogeneous equation has a non-prime-field residue.
* **Gauss translations or dilations.** Use both labels for
  each map. For translations the finite marked points are
  \(-b_i,1-b_i\), or only \(1-b_i\) if \(\beta=1\).
  For dilations they are \(0,1/\lambda_i\), or only
  \(1/\lambda_i\), respectively. Within either list the unordered
  marked sets distinguish the maps (two points cannot be
  interchanged by a nonzero translation in odd characteristic).
  Here the maps are over \(k\). If a conjugate map coincides
  with an original map, the residues at the inverse image of
  infinity are \(\alpha\) and \(\alpha^p\), distinct modulo
  \(\mathbf F_p\). This verifies both tests for all \(2r\) equations.

Applying the proposition gives (1). For polynomially many maps
take fixed \(c\) with \(c\delta\ge1/2\) and use
\(\binom{c+s}s\ge s^c/c!\). For logarithmically many, take
\(c=\lceil(\log_2 p)/2\rceil\) and use the squarefree products of
\(c\) coordinates. For fixed \(r\) in (2) take
\(c=\lfloor p^{1/(4r+1)}\rfloor\). \(\square\)

## How a large level must expand

**Corollary (orbit segments and expansion).** For \(g\) a
fractional linear map over \(\mathbf F_p\), suppose
\(x,g(x),\ldots,g^{n-1}(x)\) are distinct finite inputs at which
\(H\) agrees with a single rational function of height
at most \(h\). Then \(n\ll_{m,h}\sqrt p\).

Let \(S\) be any nonempty subset of such an agreement set,
without an orbit hypothesis. For the multiplicative assertion
take \(S\subseteq\mathbf F_p^\times\). Write \(N=|S|\) and
let \(K=|S+S|/N\) or \(K=|SS|/N\). Then
\[
                   N\ll_{m,h}\sqrt p\,
               \exp\big(O(\sqrt{\log(2K)\log p})\big).          \tag{9}
\]
In particular a subset of size at least \(p^{1/2+\epsilon}\)
has both doubling constants at least \(p^{\Omega(\epsilon^2)}\)
for sufficiently large \(p\) at fixed \(\epsilon>0\).

**Proof.** For the orbit take \(r=\lceil p^{1/4}\rceil\).
If \(n\ge r\), the first \(r\) powers starting at the identity
are distinct maps, and the \(n-r+1\) starting points of successive
windows satisfy their simultaneous targets. Compose the given
rational function with each power, preserving the height bound.
The first assertion follows from (1), including \(n<r\).

For (9), write the operation additively in either group.
Among the \(KN\) points of \(S+S\), each belongs on average
to \(N/K\) of the \(N\) translates \(S+a,\ a\in S\).
For \(2\le r\le N/(2K)\) there exist \(r\) distinct translates
whose intersection has size at least \(KN/(2K)^r\).
Indeed sum the binomial coefficient of the membership count
choose \(r\) and divide by \(\binom Nr\). By discrete convexity
the numerator is at least \(KN\binom{\lfloor N/K\rfloor}r\),
and each factor in the binomial ratio is at least \(1/(2K)\).
The intersection is bounded by (1) with \(s=2r\), using
the inverse translations or inverse dilations and composing
the target with them. Set
\(c=\lceil 2r\,p^{1/(4r)}\rceil\), so
\(\binom{c+2r}{2r}\ge(c/(2r))^{2r}\ge\sqrt p\). Hence
\[
                  N\ll_{m,h}(2K)^r r\, p^{1/2+1/(4r)} .
\]
This holds trivially if \(N<2Kr\) or \(c\ge p\) as well.
Take \(r=\max(2,\lceil\sqrt{\log p/\log(2K)}\rceil)\) and
use \(K\le p\) to obtain (9). \(\square\)

For fixed \(r\), (2) also gives the intersection estimate
directly. For instance, any two distinct translates of a level
have intersection \(O_m(p^{5/9})\). The expansion consequence
does not by itself establish \(p^{1/2+o(1)}\) for an arbitrary
level. Large doubling is compatible with more than \(p^{1/2+\epsilon}\)
points.

An elementary shortcut through uniqueness of ratios fails even
for \(m=1\). Over \(\mathbf F_{41}(w)\) with \(w^2=3\), take
\(\beta=5+9w\). The level \(K_1(x)=26+23w\) contains exactly
\(2,20,32\) in the prime field, with \(32^2=2\cdot20\bmod41\).
The two adjacent ratios in the order \(2,32,20\) coincide.

## A second application modulo \(p^2\)

The separate-denominator argument also applies when rational
particular solutions do not exist. Let
\(\Gamma=\{a^p\bmod p^2:1\le a<p\}\), the Heilbronn subgroup.
For comparison [Shkredov and Vyugin, Corollary 1.2](https://arxiv.org/pdf/1102.1172)
bound intersections of translates of a multiplicative subgroup
of the prime field under size restrictions. Here the group lies
in a different ring. The bridge to the finite logarithm for
two shifted cosets is [Shkredov, Solodkova and Vyugin, Lemma 15,
(37)–(39)](https://arxiv.org/pdf/1302.3839). We include the
calculation to keep track of the simultaneous conditions.

**Corollary (shifted power residues).** Suppose \(a_0,\ldots,a_r\)
are distinct modulo \(p\) and \(b_i\) are units modulo \(p^2\).
For \(1\le c<p\) one has
\[
  \left|\bigcap_{i=0}^r(a_i+b_i\Gamma)\right|
           \ll (c+1)\sqrt p + p/\binom{c+r}r .                   \tag{10}
\]
For fixed \(r\ge1\) this gives \(O_r(p^{(r+1)/(2r+1)})\).
For \(r\ge p^\delta\) the bound is \(O_\delta(\sqrt p)\).

**Proof.** Write \([u]=u^p\bmod p^2\) for the well-defined
multiplicative lift of \(u\in\mathbf F_p\).
Each coset equals \((1+ph_i)\Gamma\) for some \(h_i\in\mathbf F_p\),
by dividing \(b_i\) by the lift of its reduction. Write
\(a_i-a_0=[t_i]+p d_i\) for \(i>0\). A point of the first
translate is \(a_0+(1+ph_0)[u]\) for unique nonzero \(u\).
Let \(L(x)=\sum_{j=1}^{p-1}x^j/j\).
The binomial expansion gives
\[
             [u]-[u-t_i]-[t_i]=-p t_i L(u/t_i)\pmod{p^2}.
\]
Thus membership in every other translate amounts to \(u\ne t_i\)
and
\[
              t_i L(u/t_i)=(h_0-h_i)u+h_i t_i-d_i .
\]
For \(T_i=L(x/t_i)\) the differential coefficients are
\[
       q_i=0,\qquad v_i=-\frac{y/t_i}{x}
                          +\frac{y/t_i-1}{x-t_i}.
\]
Every nontrivial combination has a nonzero residue at some
\(t_i\), since the \(t_i\) are distinct and nonzero.
A rational derivative has zero residues, proving test 2.
Apply the proposition with \(s=r\) and target height one.
The fixed-\(r\) choice is \(c=\lfloor p^{1/(2r+1)}\rfloor\),
and polynomial growth uses fixed \(c\) with \(c\delta\ge1/2\).
\(\square\)

## Internal evidence

Run [the companion checker](verify_cm_newton_shifted_levels.py)
with `sage -python verify_cm_newton_shifted_levels.py`
in SageMath 10.9. At \(p=211\) it verifies three transformed
systems and the scaled finite logarithm. In each list of three
coordinates the products through degree two with input powers
through two have rank 30 over \(k(x^p)\), certified by a
nonzero minor after specialization of \(x^p\). This includes
three identical Gauss logarithmic derivatives with disjoint
particular-solution poles. It also checks two counterexamples to
ratio uniqueness, including \(G_1(1-t)=1\) at \(t=1,5,8\) for
\(\alpha=7+\sqrt2,\ \beta=1\) in characteristic 13.

The checker enumerates small column supports and checks the
dimension inequalities for \(1000\) coordinates, \(c=2\),
\(M=501501,\ t=376125,\ p=100000000000031\). This last test
uses integer arithmetic only. It also verifies the shifted-coset
reduction for all 42232 normalized choices at \(p=5,7,11,13\).
These finite tests support the written proofs. Independent
review and priority remain open.
