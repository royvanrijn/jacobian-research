# Plane Keller maps through total degree 134

**Theorem PlanarTotalDegree134.**
Let \(P,Q\in K[x,y]\) over a field of characteristic zero, with
\(J(P,Q)=P_x Q_y-P_y Q_x\in K^\times\). If both total degrees
are at most \(134\), then \(K[P,Q]=K[x,y]\).

We use an arithmetic test at infinity on every root whose
multiplicity is large enough to give a further corner. Checking
all such roots together can discard a leading polynomial even
if one chain through its roots passes the test. The model for
this step is [Niedbala Giraudin's exclusion of the corner
\((16/3,10)\)](sources/niedbala-giraudin-2611.00709v1.pdf).
We derive our recursion directly from a rational primitive on
each face. For coverage we start from all degree decompositions
after the [common partial-degree theorem](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md).
This avoids assuming completeness of the tables in
[Guccione, Guccione, Horruitiner and Valqui (GGHV), Section 6](https://arxiv.org/pdf/1708.07936v1).

The two substantial surviving cases have total degrees
\((96,128)\) and \((88,132)\). At the former, the row F24 of
GGHV, a trace over all 24 sheets gives a contradiction.
At the latter we prove entry into the finite system of
[Niedbala Giraudin, Section 6](sources/niedbala-giraudin-2611.00724v2.pdf)
and use the exact calculation from that section.

## A recursion on all large roots

**Lemma PlanarAllRootRecursion.**
Work over an algebraically closed characteristic-zero field \(k\)
in \(k[x^{1/\ell},x^{-1/\ell},y]\), with the ordinary bracket
in \(x,y\). Let \(2\le m<n\) be coprime and \(N=m+n\).
Use weights \((1,-s)\). A state consists of
\[
             (a,\ell,b;s_0),\qquad 0<X=a/\ell<b,
\]
with \(a,\ell,b\) positive integers. For \(s\) just above
\(s_0\ge0\), suppose the unique highest exponents in the two
outputs are \(m(X,b),n(X,b)\), respectively. We also allow an
initial state starting just **below** zero, with first tie
permitted at zero. In either case assume the bracket is a
nonzero constant.

The following test is necessary. A successful test means
only that the arithmetic permits the state. Search \(s_0<s<1\)
(or \(0\le s<1\) initially), with \(E=X-sb>0\).

* A scalar face is allowed at
  \[
                 s=\frac{NX-1}{Nb-1}
  \]
  if \(m\ell E\) or \(n\ell E\) is integral.
* Otherwise take integers \(0\le j<b,\ 0\le\Delta<a\)
  with \(s=\Delta/(\ell(b-j))\). Set
  \[
             c=\frac{1-s}{E},\quad
             g=\operatorname{den}(\ell s),\quad L=\ell g.
  \]
  The reduced denominator of \(c\) must exceed one and
  divide \(\gcd(a,b)\). Choose a partition
  \((r_1,\ldots,r_d)\) of \((b-j)/g\). Require
  \[
           2\le {\bf1}_{j>0}+gd\le cb .
  \]
  In the list \(j,r_1,\ldots,r_d\), no entry \(r\) has
  \(cr=1\), and at least one has \(cr\) nonintegral.
  **Every** entry \(r\) with \(cr>1\) must pass the recursive
  test at its own new state
  \[
  \begin{array}{ll}
             (a-\Delta,\ell,j;s) & \text{for the zero root } j,\\
             (L(E+s r),L,r;s) & \text{for a nonzero root } r.
  \end{array}                                                     \tag{1}
  \]
  There is at least one such entry, and each new height is
  strictly smaller than \(b\).

**Proof.**
The weight of a bracket is at most the sum of the weights
minus \(1-s\). As long as the leading monomials persist,
\(NE\ge1-s\). Their bracket vanishes, so a first tie must
occur no later than equality, before \(s=X/b<1\).
At that tie the leading parts have the form
\(x^{mE}p(z),x^{nE}q(z)\) with \(z=x^s y\) and degrees
\(mb,nb\) in \(z\). Terms of higher \(y\)-degree lose weight
faster. At equality the bracket equation reads
\[
                     E(mpq'-np'q)=J(P,Q).
\]
At least one constant term is nonzero and its \(x\)-exponent
is in the lattice. This gives the scalar test.

Before equality the leading bracket vanishes. Hence up to
scalars \(p=f^m,\ q=f^n\) with \(\deg f=b\). The common
factor \(x^Ef(z)\) belongs to the lattice ring by coprimality
and unique factorization. If \(f\) has only one distinct root,
it is nonzero by the tie. The adjacent powers imply
\(\ell s\in\mathbb Z\). Translating \(y\) by this root times
\(x^{-s}\) leaves the same highest monomials alone at this
weight and for slightly larger \(s\). The slope strictly
increases. There are finitely many such lattice slopes below
one, so these steps can be omitted from the test.

Now \(f\) has at least two distinct roots. Write \(j\) for the
multiplicity of zero, possibly zero. The first and last
\(x\)-exponents on this face are \(E+sj>0\) and \(X\).
Their difference is \(\Delta/\ell\), giving the slope in the
test. All exponents of \(f\) are congruent to \(j\bmod g\).
The nonzero roots thus occur in orbits of size \(g\) with the
listed multiplicities.

The [rational primitive argument](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side)
gives \(B\in k(z)\) satisfying
\[
                      B'-c(f'/f)B=1 .                            \tag{2}
\]
Indeed expand the second output at fixed \(z\) in fractional
powers of \(T=P^{1/(mE)}\) at infinity. Up to a constant
\(T\) starts with \(x f^{1/E}\), so formal reversion is over
a finite algebraic extension of \(k(z)\). In
\(\partial_z Q|_P=J(P,Q)x^{-s}/(\partial_x P|_z)\)
the leading coefficient at \(T^{1-s-mE}\) is a nonzero
constant times \(f^{-c}\). Thus this function has an algebraic
primitive. Multiply the primitive by \(f^c\) and take the
normalized field trace to obtain (2).

Since \(c>0\), a pole of \(B\) is impossible by its leading
order in (2). Every root of \(f\) is a zero of \(B\), necessarily
simple, with \(cr\ne1\) for multiplicity \(r\). Comparison at
infinity gives \(\deg B=cb\), since the degree is at least
two. If all \(cr\) are integral then \(f^c\) is polynomial
up to a scalar. Subtracting a multiple from \(B\) would lower
its degree while preserving (2), a contradiction. This also
proves uniqueness, since a nonzero homogeneous solution would
be proportional to \(f^c\). In particular \(c\) is nonintegral.
For a \(g\)-th root of unity \(\eta\), uniqueness gives
\(\eta^{-1}B(\eta z)=B(z)\), hence \(cb\equiv1\bmod g\).
It follows that \(ca=\ell+\ell s(cb-1)\) is integral.

The sum of \(cr\) over distinct roots, counting the actual
orbits, is \(cb\). Since there are at most \(cb\) roots and
none has \(cr=1\), some \(cr>1\). For any such root \(\alpha\)
translate \(y\) by \(\alpha x^{-s}\), adjoining powers of
\(x^{1/L}\) if \(\alpha\ne0\). The bracket is preserved.
The new highest normalized monomial just after this slope is
\((E+sr,r)\), and \(0<E+sr<r\) by \(cr>1\).
This gives (1) separately at every required root. With at
least two distinct roots, each new height is smaller. This
proves the lemma and termination.

## Coverage by total degree

**Proposition PlanarDegree135FirstFaces.**
If a noninvertible pair has maximum total degree at most
\(135\), it admits a normalization in one of the rows below.

Work over the algebraic closure. Minimize the maximum degree
and then the degree sum among counterexamples obtained by
source and target automorphisms. A linear member would give
inversion. Total leading forms commute, so target power
subtraction excludes dividing total degrees. Write the ratio
as \(m:n\) as in the lemma. By the
[positive-weight classification](../../dixmier/dixmier-formal-lifting/WEIGHTED_PLANE_HAMILTONIAN_SLICES.md#positive-weights-and-compatibility-of-exposed-edges)
the ordinary tops are powers of one linear form or products
of powers of two distinct linear forms with unequal exponents.

In the first case take the form to be \(x\). Increase the
weight of \(y\) from one until a first tie, which must occur
since at least one member involves \(y\). The weighted tops
commute, since their summed weights exceed the sum of variable
weights (one has a term involving \(y\) and the other has
degree at least two). Both therefore have a tie with their
original pure \(x\)-terms. The same classification gives
integral weight \(r>1\) and common factor \(y-\lambda x^r\),
with each top a product of powers of this factor and \(x\).
Removing the shift lowers both ordinary degrees. This
contradicts the choice of pair.

In the second case take these two forms as axes. Each support
is in the rectangle with upper vertex its ordinary top.
Otherwise increasing one weight yields a first tied face
containing the top monomial with both coordinates positive.
For instance when the weight of \(y\) increases, the tied
face would have minimal \(y\)-exponent positive, whereas
the classified nonmonomial \(x^i(y-\lambda x^r)^j\) has
minimal exponent zero. The other axis works identically.
Interchange axes to make the normalized vertex \((a,b)\)
with \(0<a<b\), integral by coprimality of \(m,n\).

The partial-degree theorem gives \(na\ge30\), and
\(n(a+b)\le135\). Use all \(3\le n\le45,\ 2\le m<n\)
coprime and all such \(a,b\). Begin just below slope zero.
There are 1,694 initial states through degree 134, and 1,812
through 135. The [exact recursion](verify_total_degree_134.py)
leaves the following table. The last column lists multiplicities
per orbit, omitting the zero root.

| Maximum degree | \((m,n)\) | \((a,b)\) | \(s\) | \(j\) | Partition |
|---:|---|---|---|---:|---|
| 120 | \((2,3)\) | \((10,30)\) | \(1/4\) | 2 | \(6,1\) |
| 128 | \((3,4)\) | \((8,24)\) | \(1/4\) | 0 | \(6\) |
| 132 | \((2,3)\) | \((11,33)\) | \(1/4\) | 1 | \(8\) |
| 132 | \((3,4)\) | \((9,24)\) | \(1/3\) | 0 | \(6,1,1\) |
| 135 | \((2,3)\) | \((12,33)\) | \(1/3\) | 0 | \(6,1^5\) or \(8,1^3\) or \(9,1^2\) |

For example at \((16/3,10)\) after \(s=1/3\) with \((m,n)=(2,3)\)
there is no permitted continuation, as in the degree-126
paper. At slope \(1/2\) with \(j=0\) the orbit multiplicities
sum to five. Only multiplicity three can continue and every
positive multiplicity must continue since \(c=3/2\).
A single path through multiplicity three would miss the problem
with partitioning five. The checker includes this state.

In all table rows the only possible omitted translation before
the displayed face is constant, at \(s=0\). Use these translated
polynomial coordinates. The leading coefficients in \(x\) are
now scalar multiples of \(y^{mb},y^{nb}\). Put \(R=1/s\).
The endpoint of smaller \(x\)-exponent is \((k,j)\) with
\(k=a-(b-j)/R\). In the variable \(t=xy^R\) the common base
is \(y^{-D} t^k H(t)\), with \(D=Ra-b\), and \(H\) has precisely
the nonzero multiplicities in the table.

## Removing the extra rows and constructing the opposite chart

**Proposition PlanarDegree135ScalarReduction.**
Only the degree-128 row, the first degree-132 row and the
partition \(8,1,1,1\) at degree 135 can remain.

Apply the [coprime scalar lemma](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
when \(\gcd(a,k)=1\). For the maximum multiplicity \(r\)
we have \(D/r<R-1\). The denominator of
\[
                        \frac{ND-R+1}{Nr-1}
\]
must divide \(mr\) or \(nr\). At degree 120 the fraction is
\(47/29\), for the second degree-132 row it is \(19/41\),
and at degree 135 it is \(13/29,13/39,13/44\), respectively.
Only the middle degree-135 entry passes among these five.

**Corollary PlanarTotalDegree127.**
Through total degree 127 every planar Keller pair in
characteristic zero is invertible. Indeed each remaining
maximum degree is at least 128, and generation descends by
faithful flatness. This proves the complex degree-124 result
already, independently of the F24 and degree-132 calculations.

**Lemma PlanarFourthSlopeOppositeChart.**
In the degree-128 and remaining degree-132 rows there is a
Laurent polynomial \(g(v)\) of highest exponent at most two
such that for
\[
                   y=1/v,\qquad x=v^3z+g(v)
\]
both outputs are polynomial in \(z,v\). The ordinary top of
the member of ratio \(u=m,n\) is proportional to
\[
              z^{(a-r)u}(z-Cv)^{ru},\qquad C\ne0,
\]
where \(r=6,8\) respectively is the single multiplicity of
\(H(t)\). In particular the full \(z\)-degree survives at
\(v=0\).

Here \(b=3a,\ D=a\), and the primitive base in \(t=xy^4\)
is \(y^{-a} f(t)\) with \(f=t^{a-r}(t-C)^r\).
Use [Guccione, Guccione and Valqui (GGV), Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
as in the [opposite chart at the fifth corner](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#double-roots-and-the-family-f2).
For clarity we check the denominator also at \(a=8\),
where the base is a square. In flipped axes \(X=y,Y=x\)
the direction is \((-1,4)\), of positive value and with
normalized start \((3a,a)\) in both outputs. The homogeneous
mate of GGV Theorem 2.6 has form \(X^{-3}B(t)\), polynomial
in \(t\), and by the mate bracket
\[
                   aB'-3(f'/f)B=\text{nonzero constant}.
\]
It vanishes at both roots, so comparison at infinity gives
\(\deg B=3\). Consequently its start is \((9,3)\), with
reduced proportionality denominator \(a\), since \(3\nmid a\).
The ordinary and \(Y\)-degree ratios are \(m:n\).

Follow the top monomials at weights \((1,-h)\) from ordinary
degree to \(h<3\). They have positive weight on the interval
from the primitive direction to any first tie, including its
endpoints by linearity. The tops at a tie commute since
\(Na(3-h)>1-h\), so a tie of either is a tie of both.
The corollary gives an \(am\)-th power in the first member
with linear base in \(Y\). The translation removing it has
integral exponent \(h\) in \(v\), and removes the tie in
both. It preserves the primitive forms since \(h<4\),
both leading rows and both degree ratios. The corollary
applies again in the Laurent ring. The slopes strictly
increase, leaving weight zero at \(h=3\), as required.
In this chart \(t=z/v+g(v)/v^4\), so the primitive face
gives exactly the indicated ordinary top. The bracket in
\(z,v\) is \(-J(P,Q)v\).

## The degree-128 obstruction

**Proposition PlanarF24TraceExclusion.**
The degree-128 row is impossible.

At a nonzero root \(\alpha\) of the first face in \(x^{1/4}y\),
\(\alpha^4=C\), the state is \((14,4,6;1/4)\). Its only option
is a split at \(3/8\) with zero multiplicity zero and one orbit
of two nonzero roots of multiplicity three. Choose one root
\(\beta\ne0\). The next state \((19,8,3;3/8)\) has coprime
numerator and height, so (2) permits no further split. The
scalar slope is \(25/32\). There is no omitted shift between
\(1/4\) and \(3/8\), and the possible subsequent translations
have exponents \(1/2,5/8,3/4\). Thus with \(x=w^{-32}\) put
\[
 y=\alpha w^8+\beta w^{12}+c_1w^{16}+c_2w^{20}
                       +c_3w^{24}+\xi w^{25}.
\]
Then \(w^3P,w^4Q\) are regular with leading polynomials
\(p(\xi),q(\xi)\) of degrees 9 and 12. The bracket implies
\(3pq'-4p'q\in k^\times\). In particular the roots of
\(p\) are simple. The lattice before the scalar face has
denominator eight, so the two polynomials have powers
congruent to \(1,0\bmod4\) respectively.

### The second moment

We claim that \(M=\sum_{p(\gamma)=0}q(\gamma)^2\ne0\).
For this test scale the argument and both outputs so that
\[
 p=\xi A(\xi^4),\quad q=B(\xi^4),\qquad
 A=t^2+at+1,\quad B=t^3+bt^2+ct+d .
\]
This is possible since \(p\) has a simple zero at zero.
Constancy of \(3tAB'-(A+4tA')B\) gives successively
\[
 b=4a/3,\quad c=2a^2/9+4/3,\quad d=4a(9-a^2)/81,
 \qquad 5a^4-36a^2+54=0 .
\]
By interpolation at the two simple nonzero roots of \(A\)
the normalized moment equals
\[
 d^2+4[t](B^2 A'\bmod A)=4(a^2+6)/135
\]
after reduction by the quartic. It cannot vanish. We now
return to the unscaled \(p,q\).

### Counting all sheets with the same base parameter

On \(P=p_0\) for transcendental \(p_0\), take the trace
\(T(y)\) of \(Q^2\) over the 24 roots in \(x\).
Only zero can give a finite pole. Six sheets have bounded
\(x\), since \(P(x,0)\) has degree six by the first face,
and a generic level has simple roots there.

For each of the nine \(\gamma\), solve \(w^3(P-p_0)=0\)
for \(\xi=\gamma+O(w)\). This yields a series \(y_\gamma(w)\)
with the displayed leading terms. Put \(y=u^8\).
For each choice of \(\lambda^8=\alpha^{-1}\), this equation
has a unique inverse \(w=\lambda u+O(u^2)\) with that
leading term. Keep just two choices of \(\lambda\), with
opposite fourth powers. The resulting 18 series for \(x\)
are distinct. Indeed equality of two \(x\)'s implies the
two \(w\)'s differ by a constant 32nd root of unity.
The ratio has eighth power one by the leading terms in
\(y\), and fourth power one by the \(w^{12}\) term since
\(\beta\ne0\). Thus the chosen leading coefficients agree,
so the ratio is one. Equality at order 25 then forces
the same \(\gamma\). These series and the six bounded
ones exhaust the degree.

On each of the 18 sheets \(yQ^2\) has constant term
\(\alpha q(\gamma)^2\). Hence
\[
                         (yT)|_{y=0}=2\alpha M\ne0 .
\]
The only pole of \(T\) is simple. The
[generic-fibre trace bound](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-trace-bound)
in the opposite chart requires total pole order at least
\(3-1=2\), a contradiction.

## The degree-132 system

**Proposition PlanarDegree132SystemExclusion.**
The remaining degree-132 row is impossible.

The state \((19,4,8;1/4)\) at a root \(\alpha^4=C\) has
coprime numerator and height. Thus its next face after
translations is scalar at \(7/12\). Put
\[
               x=w^{-12},\qquad
               y=\alpha w^3+\delta w^6+\xi w^7 .
\]
Here \(1/2\) is the only possible omitted slope.
The leading coefficients of \(w^2P,w^3Q\) are of degrees
16 and 24, with powers \(1,0\bmod3\) respectively. The
constant scalar bracket forces the coefficients of \(\xi\)
and \(1\), respectively, to be nonzero.

Use the opposite chart and put
\(\zeta=z-Cv-4\alpha^2\delta\). Direct expansion gives
\[
        v\sim\alpha^{-1}w^{-3},\qquad
        \zeta=4\alpha^2\xi w+O(w^2),
\]
since \(z=vxy^4-g(v)/v^3\). At a given order the leading
terms of distinct \(\zeta^i v^j\) have distinct \(\xi\)-powers.
Consequently the transformed pair \(U,V\) satisfies
\[
\begin{array}{c|cc}
     &i+j&3j-i\\\hline
 U &\le22&\le2\\
 V &\le33&\le3
\end{array}
\quad
 J_{\zeta,v}(U,V)=-J(P,Q)v,\qquad
 U_{22}=\lambda\zeta^{16}(\zeta+Cv)^6,\quad\lambda C\ne0 .
\]
The coefficients of \(\zeta v,\zeta^{16}v^6\) in \(U\)
and of \(v\) in \(V\) are nonzero. These are precisely
(S1)–(S3) in [Niedbala Giraudin, Section 6](sources/niedbala-giraudin-2611.00724v2.pdf).
We use only the finite-system result, Lemma 6.1 and
Proposition 6.2, with its [deposited calculation](sources/niedbala-giraudin-2611.00724v2.zip).

For the arithmetic audit, the terms of maximal \(3j-i\)
are scalar multiples of
\(\zeta v\sum_{i=0}^5 a_i(\zeta^3v)^i,\ v\sum_{j=0}^8 h_j(\zeta^3v)^j\),
with \(a_0=h_0=1,\ a_5\ne0\).
In degree \(k=i+j>0\) the bracket gives
\(\sum_i(5i-2k+1)a_i h_{k-i}=0\).
Adjoining \(T=1/a_5\), the ideal with \(a_1=0\) is the
unit ideal. Scale \(\zeta,v\) by \(r,s\) to normalize both
\(a_1\) and \(C\), since the respective multipliers are
\(r^3s,s/r\). Scale the outputs to normalize both leading
multipliers, remove constants, and subtract a multiple of
\(U\) from \(V\) to kill its coefficient at \((16,6)\).
These operations preserve the required support.

The normalized leading algebra has dimension two over
\(\mathbb Q\). The two explicit conjugate solutions of
Lemma 6.1 in \(\mathbb Q(\sqrt{-3})\) exhaust it. Fix
one and impose the degree-22 boundary. At successive
deficits from the maximum weights, each new layer enters
linearly against the known leading coefficients, using
the bracket multiplier \(il-jk\) on indices \((i,j),(k,l)\).
Through deficit twelve only the coefficients of \(V\) at
\((23,8),(24,8),(22,7)\) remain free. The compatibility
conditions at deficits \(8,9,10,11,12,12\) generate the
unit ideal in these three variables, and conjugation gives
the same conclusion for the other leading solution.
The pinned replay verifies these computations, including
the check that dropping the degree-22 boundary allows
the truncated equations to hold.

## Conclusion

The table and the exclusions prove PlanarTotalDegree134.
Generation over the algebraic closure descends to \(K\)
by faithful flatness. In particular this proves the complex
degree-124 implication without using the earlier conditional
degree-pair census or its transcription.

**Corollary PlanarDegree135Residual.**
If a counterexample exists with maximum total degree at most
135, one can choose a normalized one of degrees \(90,135\)
and common partial degrees \(24,36\). At weight \((3,-1)\)
its two tops are proportional to the square and cube of
\[
           x(xy^3-C)^8\prod_{i=1}^3(xy^3-D_i)
\]
with four distinct nonzero constants. This follows from
the degree-135 row and the scalar reduction. This is a
necessary shape only. The two
[degree-135 cases with partial degrees \(18,27\)](PLANAR_PARTIAL_DEGREE_TWENTY_SEVEN.md#conclusion-and-scope)
have different normalized data.

## Verification scope

Run `python3 verify_total_degree_134.py` here. The internal
replay used Python 3.12.3, SymPy 1.14.0, python-flint 0.9
and Singular 4.3.2. The checker enumerates the initial states
and integer partitions, tests the requisite successor states,
verifies the scalar denominators and second moment, and
extracts the pinned degree-132 script to a temporary directory.
It requires all 21 checks, including the three Singular
computations. The primitive argument, geometric normalization,
coverage proof and passage to the finite systems are written
arguments. The partial-degree input retains its own dependencies
including the degree-100 theorem. These results have internal
review only. The full degree-150 coverage question and
unrestricted planar inversion remain open here.
