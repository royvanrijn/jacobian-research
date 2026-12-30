# Residual Hecke systems in Mersenne dimensions

At 2039 **every** residual \(T_2\) value eventually conceals several
different away-from-2039 Hecke systems. There are 86,246 values and
173,375 systems. Yet the exponent in the [M56 selection bound](MAEDA_MERSENNE_TRACES.md#one-test-for-all-odd-ranks)
saves only **two per 173,230 dimensions**. The reason is that
separating two systems of the same residue degree need not change
the number of Frobenius cycles counted with multiplicity.

We use the level-one cusp spaces \(S_u\) in even weight \(u\ge2\).
In applications \(m\) is an odd prime, \(d=2^m-1,\ k=12d+10\).
Keep the notation of [M48](MAEDA_MERSENNE.md#the-only-fixed-block)
and [M61](MAEDA_MERSENNE_RANK.md#one-rank-for-all-block-sizes).
A rational orbit means a Galois orbit of normalized characteristic-zero
eigenforms. Write \(g(k)\) for their number.

* M67 gives the multiset recurrence and the rule for \(T_p\).
* M68 measures the collisions at 2039 and gives
  \(g(k)\le(7475/173230)d+O(1)\).
* M69 restricts the common field recovered from three lines. It
  retains the splitting of each system over each residue field.
* M70 characterizes when residual multisets can force \(g(k)=o(d)\).
  It also shows why the orbit sizes alone leave a possible quadratic
  component even using every prime from 5 through \(4d+1\).

The small-degree estimate in M70, unconditional sublinearity and
transitivity along an unbounded sequence remain open here.

## A multiset recurrence

For \(p\ge5\) prime and a finite set \(J\) of primes away from \(p\),
let \(C_u\) be the multiset of tuples \(x=(a_\ell)_{\ell\in J}\)
over \(\overline{\mathbb F}_p\) obtained by reducing the
characteristic-zero eigenlines at one place. Count repetitions, so
\(|C_u|=\dim S_u\) and \(C_2=0\). Equivalently take the joint
generalized eigenspace dimensions after reduction. Indeed
\[
             \det(X-\textstyle\sum U_\ell T_\ell)
                =\prod_{x\in C_u}(X-\textstyle\sum U_\ell x_\ell)
\]
by simultaneous triangularization and reduction, with independent
indeterminates. This also shows independence of the place.
Write \([x]\) for one copy, \(\tau^i x=(\ell^i x_\ell)_\ell\) and
\(\epsilon(s,t)=(\ell^s+\ell^t)_\ell\). Exponents are read modulo
\(p-1\). These identities extend to all primes away from \(p\)
by finite projection, since finitely many distinct tuples can be
separated on a finite set of coordinates.

[Citro–Ghitza v2, §2.5, Theorem 3](https://arxiv.org/pdf/1102.3321#page=5)
state the Ash–Stevens low-weight result for occurrence up to twist,
allowing noncuspidal forms. The closer multiplicity comparison is
[Bergdall–Pollack v2, §6, Theorem 6.4 and Corollary 6.5](https://arxiv.org/pdf/1710.01572#page=23).
They use localized compactly supported cohomology and obtain
quasi-linearity with period \(p^2-1\) for the indicated dimensions.
Their §6 assumes (No E2), excluding twists of \(1\oplus\omega\).
Here we need all the linear contributions as well, including for
projections which identify unrelated systems. We give the calculation
directly, without a priority claim.

**Theorem M67 (Simultaneous recurrence).**
For \(u\ge p+3\), put
\(a=u-p-1,\ r=(u-2)\bmod(p-1)\) with \(0\le r\le p-3\). Then
\[
 C_u=\tau C_a+C_{r+2}+\tau^r C_{p+1-r}
       +{\bf1}_{a>2,\ r>0}[\epsilon(1,r)].                    \tag{125}
\]
Every addition is multiset addition. The last term matters even
for systems on the entire away-from-\(p\) algebra.

*Proof.* Use the polynomial cocycles of
[M57](MAEDA_MERSENNE_TRACES.md#a-uniform-count-at-one-odd-prime)
in degree \(n=u-2\). For each \(\ell\) take the \(\ell\) matrices
\(\left(\begin{smallmatrix}1&i\\0&\ell\end{smallmatrix}\right)\),
\(0\le i<\ell\), and \(\operatorname{diag}(\ell,1)\). These are
the triangular representatives for index \(\ell\). The cocycle
operators are natural in the module, so the determinant of their
formal linear combination factors over each exact filtration.
We need no commutation on cocycles. Over characteristic zero the
quotient by coboundaries gives \(M_u\) and the antiholomorphic cusp
copy by [Sahu v1, Theorem 1.1, (1.2), (2.2)–(2.3), (4.3) and Proposition 4.3](https://arxiv.org/pdf/2410.20385v1).
The slash sum is
\(\ell^{u-1}f(\ell z)+\ell^{-1}\sum_i f((z+i)/\ell)\).
The two cusp copies give the same tuples by reality. For \(n>0\)
there are no invariant polynomials in characteristic zero (use
the two unipotents), so coboundaries give the entire coefficient
module with the sum of the representative actions. All these sums
are triangular in the same monomials. On \(X^iY^{n-i}\) the diagonal
is \(\ell^i+\ell^{n+1-i}\). The Eisenstein quotient adds the
missing endpoint \(i=n+1\) by constant terms. Hence the reduced
cocycle determinant has multiset \(2C_u+D_u\), with
\[
 D_u=\sum_{i=0}^{u-1}[\epsilon(i,u-1-i)]\quad(u>2),\qquad D_2=0 .
\]
In weight two the cocycles vanish. This comparison uses the integral
cocycle lattice and its exact reduction by the two averaging
idempotents of M57.

The three coefficient subquotients of M57 have degrees
\(a-2,r,p-1-r\) with determinant exponents \(1,0,r\), respectively.
Indeed the first map multiplies by \(X^pY-XY^p\), and the last
quotient is dual to degree \(p-1-r\), giving exponent
\(-(p-1-r)\equiv r\). Every representative is invertible modulo
\(p\), with determinant \(\ell\). All three terms have the same
determinant character after twisting, since their weights plus twice
the twist are \(u\bmod(p-1)\). Factor uniqueness now gives (125)
with correction \((\tau D_a+D_{r+2}+\tau^rD_{p+1-r}-D_u)/2\)
in the free abelian group of tuples, after doubling both sides.

Temporarily use the sum also at weight two. The four index intervals
are \([1,a],[0,r+1],[r,p]\) and the subtracted \([0,a+p]\).
Cancel the first interval and zero. The remaining subtracted
interval \([a+1,a+p]\) is a complete period plus \(r+1\) modulo
\(p-1\), since \(a\equiv r\). After cancellation the two remaining indices are \(1,r\),
giving the same tuple. When \(a=2\) or \(r=0\) the corresponding
spurious weight-two term removes both copies. These cases are
disjoint. This proves the formula including its boundaries. \(\square\)

### Adding the operator at the residual prime

For \(u\ge4\) take \(t=4+((u-4)\bmod(p-1))\).
Compute the joint tuples including \(T_p\) in weight \(t\), and
retain those with \(a_p\ne0\). Remove their away projections with
multiplicity from \(C_u\), append zero at \(p\) to the remainder
and put back the retained tuples. **This gives the full multiset.**
Moreover adjoining \(T_p\) to the entire away system never increases
a Frobenius orbit length, though it can distinguish two copies.

Here is a level-one proof. Write \(H=E_{p-1}\), which has expansion
1 modulo \(p\) by the Eisenstein formula (the Bernoulli recursion
gives \(pB_{p-1}\equiv-1\bmod p\) and earlier Bernoulli numbers
are \(p\)-integral). Over \(\overline{\mathbb F}_p\) use the
graded ring in \(x=E_4,y=E_6\), with expansion injective in each
weight by the unit triangular basis in powers of \(\Delta\).
We check that \(H\) is squarefree. The Serre derivative
\(D f=\theta f-(u/12)E_2 f\) in weight \(u\), \(\theta=q\,d/dq\),
is a derivation with \(Dx=-y/3,\ Dy=-x^2/2\) by the Ramanujan
identities. Thus \(DH\) has expansion \(E_2/12\), and
\(\theta E_2=(E_2^2-E_4)/12\) gives \(D^2H=-xH/144\) in weight
\(p+3\). A repeated irreducible factor \(F\) of multiplicity
\(2\le s<p\) would satisfy \(F\mid DF\) by the term of order
\(s-2\) in \(D^2H\). The quotient would have weight two, so
\(DF=0\). The homogeneous irreducibles are \(x,y,x^3-cy^2\)
with \(c\ne0\), by extracting monomials and factoring a binary
form in \(x^3,y^2\). Only \(x^3-y^2=1728\Delta\) has zero
derivative and it does not divide \(H\).

The operator \(\theta\) raises weight by \(p+1\) modulo \(p\),
as seen from \(H Df+u f DH\). For \(f\) of weight \(u>p+1\)
put \(g=T_pf=U_pf\), and let \(g^{(-1)}\) take inverse Frobenius
on coefficients. Comparing expansions in weight \(pu\) gives
\[
 (g^{(-1)})^p=H^{u-p-1}\big(H^{p+1}f-\theta^{p-1}f\big).
\]
Thus \(H\mid g\) by squarefreeness. Division preserves cuspidality
and multiplication by \(H\) commutes with every operator on
expansions. Iteration puts the entire invertible part of \(U_p\)
in the indicated low weight, and conversely preserves that part.
Finally the first \(\dim S_t<p\) coefficients determine a normalized
eigenform in weight \(t\) by triangularity. They are determined by
the away tuple via the Hecke relations, so any Frobenius fixing it
fixes its ordinary \(a_p\) as well. This proves both assertions.

## The count and the loss of information

For a Frobenius orbit \(x\) of tuples write \(r_x\) for its length
and \(m_x\) for the multiplicity **at each geometric point**. Write
\(R_{p,J}=\sum_x m_x\), counting \(m_x\) copies of size \(r_x\).
Projection to \(T_2\), for \(2\in J\), gives degree \(s_x\mid r_x\).
Even when images coincide, the loss in the cycle bound is exactly
\[
              R_{p,\{2\}}-R_{p,J}
                =\sum_x m_x(r_x/s_x-1).                       \tag{126}
\]
Every cycle of a lift of Frobenius reduces to a tuple orbit repeated
a positive number of times. Thus [M56 and M58](MAEDA_MERSENNE_TRACES.md)
can use \(R_{p,J}\) throughout their cycle counts, with their original
precision conditions unchanged.

Put \(h=(p-1)/2,\ \Delta_p=(p^2-1)/2,\ D_p=\Delta_p/12\).
For \(u\ge4\), increasing weight by \(\Delta_p\) adds to each
twist-invariant additive statistic the statistic of
\[
       2\sum_{t=4,6,\ldots,p-1} C_t+C_{p+1}
                   +\sum_{s=1}^{h-1}[\epsilon(1,2s)].          \tag{127}
\]
Indeed \(h\) steps run through each even \(r\) once. The initial
multiset returns twisted by \(h\). For the actual tuple increment
over **twice** this weight step, normalize by \(\tau^{-(u-2)/2}\).
Take for each low \(C_t\) both twists \(-(t-2)/2\) and
\(h-(t-2)/2\), each with coefficient 2 for \(4\le t\le p-1\)
and 1 for \(t=p+1\). Add \([\epsilon(i,1-i)]\) for
\(0\le i<p-1,\ i\not\equiv0\bmod h\). To see this, at step \(j\)
the twist before the low terms is \(j-(u-2)/2\equiv-r/2\bmod h\).
The reflected term adds \(r\). The two visits differ by \(h\)
and the correction indices are \(r/2\bmod h\). This normalized
increment contains every possible normalized term of (125), including
terminal seeds. Its support is therefore exact for \(u\ge p^2+3\).

**Theorem M68 (Collisions at 2039).**
The following are exact for
the normalized full increment. The first two columns of counts thus
give the support in every even weight at least \(2039^2+3\), up to
a twist. The last column counts copies over a **half** period of
173,230 dimensions.

| Coordinates | Distinct Frobenius orbits | Distinct geometric tuples | Increase of \(R\) |
|---|---:|---:|---:|
| 2 | 4,952 | 86,246 | 10,777 |
| 2, 3 | 5,392 | 86,696 | 10,775 |
| 2, 3, 5 | 5,395 | 86,699 | 10,775 |
| 2, 3, 5, 7 or all away | 10,777 | 173,375 | 10,775 |

The numbers of geometric \(T_2\) values with respectively
\(2,3,4,5,6,8,11\) distinct away systems above them are
\(85888,1,283,3,61,9,1\), exhausting the values. In every weight
the pair \(2,3\) already gives the full cycle bound, even including
\(T_p\). At \(m=19,23,29\) it gives \(32589,521513,33393726\).
For \(m\ge19\) the bound (103) becomes \(2^{R_{p,J}(k)-1}-1\),
still exponential. For rational orbits there is the further bound
\[
  g(k)\le R_{\rm even}+\frac{R_{\rm odd}+1}{2}
        =\frac{7475}{173230}d+O(1),                            \tag{128}
\]
where the subscripts count copies by parity of degree.
This last upper bound is unchanged by passing from \(T_2\) to
all operators at 2039.

*Proof and certificate.* The [checker](check_maeda_mersenne_systems.py)
uses M57's unit triangular basis through degree \(7\dim S_t\) in
each nonzero seed space. With rows of coefficients \(B\) through
degree \(\dim S_t\) and Hecke images \(Y_\ell\) computed by
\(a_{\ell n}+\ell^{t-1}a_{n/\ell}\) (zero for a nonintegral
subscript in the second term), the row action on initial coefficients
is \(B^{-1}Y_\ell\). Use \(A=T_2\) except for \(A=T_2+T_3\) in
weights 132, 1020, 2040 and \(A=T_2+T_5\) in weight 1530.
The columns \(A^i e_1\) for \(0\le i<\dim S_t\) form a basis,
checked by rank. Solving on \(e_1\) gives the polynomial in \(A\)
for each commuting operator, since equality then holds on every
basis column. Thus on each seed **all** Hecke values are determined
by the chosen generating operator.

Factor the characteristic polynomial of \(A\) with multiplicities,
checking the product, pairwise coprimality and irreducibility by
Frobenius powering and gcds. In each resulting residue field, change
generator to the \(T_2\) coordinate by solving on its powers, or
use \(T_3\) when this fails. The only failures occur at weight 2040,
one quadratic over each of \(1232,806\), with respective \(T_3\)
polynomials
\[
                X^2+1234X+1232,\qquad X^2+808X+806 .
\]
Each of these \(T_2\) values also has one linear system. The checker
reconstructs the \(T_2\) polynomial at every weight. Hence (126)
saves exactly 2 in weight 2040 and zero in every other seed,
proving the cycle comparison by (125). The only repeated joint
seed factor is linear of multiplicity two at weight 1980.

For each twist store the generator index, its monic polynomial and
the coordinate polynomials of degree below the field degree. These
are unique on the Frobenius orbit since the generator has all its
conjugates as roots. If its scaling is \(c\), substitute \(X/c\),
restore monicity in the defining polynomial and multiply each
coordinate by its own twist scalar. Equal records are merged by
adding multiplicities. In projecting a quadratic above a linear
value count both geometric points. This gives the table and fibre
counts for the four finite lists. In particular 2, 3 and 5 are
squares modulo 2039 and 7 is a nonsquare. The first three entries
cannot see the quadratic twist.

To justify the last row for **all** away coordinates, check every
coincidence after normalization. Repetitions within a seed at one
twist are already accounted for by cyclicity. Among correction
terms the only identifications interchange \(i,1-i\).
There are precisely two other kinds.

* In weight 1300 the two normalized twists of the Eisenstein
  system each meet a pair of correction terms, of indices
  \(-649,650\) and their translates by \(h\). Indeed the exact
  Bernoulli number \(B_{1300}\) has numerator divisible by 2039
  and denominator prime to it. The normalized Eisenstein series
  with first coefficient 1 reduces to a cusp form (subtract its
  constant times a weight-1300 form of constant 1 before reduction).
  Its eigenvalues \(1+\ell^{1299}\) give precisely those terms.
  Cyclicity identifies the unique seed system at those coordinates.
* In weight 1020 the two twists coincide on 22 geometric systems,
  all with \(a_7=0\). On a basis of the 22-dimensional left
  kernel of \(T_7\) the checker verifies vanishing of every
  coefficient at a nonsquare index modulo 2039 through 173485.
  Therefore \(\theta^{1020} f=H^{1020}\theta f\) for these forms.
  Both sides have weight \(1020+1020\cdot2040\) and the checked
  bound is that weight divided by 12, sufficient by triangularity.
  Thus all nonsquare prime coefficients vanish, giving equality
  after the quadratic twist at every away coordinate.

This proves the support assertion. Finally a rational orbit must
be a union of whole copies at \(p\). There is exactly one odd
rational orbit by M56. Every even one uses an even copy or at
least two odd copies. The half-period increments of the even and
odd counts are \(4175,6600\), giving (128). Replacing a quadratic
by two linear copies leaves (128) unchanged. \(\square\)

Counting submultisets instead gives at most \(\prod_x(1+m_x)\)
residual records, polynomial in the dimension for fixed \(p\).
Distinct characteristic-zero local selections can reduce to the
same record. This polynomial cannot replace the exponential in
(103), where uniqueness uses higher precision.

## Restricting the field recovered from three lines

Assume \(V=0\) at the precisions of [M61](MAEDA_MERSENNE_RANK.md#one-rank-for-all-block-sizes).
If \(\dim W\ge L\), M61 gives a specific field
\(C=W=\{Z\in A:Z_\alpha=Z_\beta=Z_{\beta'}\}\), where now
\(A=\mathbb Q[T_2]\) in weight \(k\). It contains every proper
subfield. Put \(q=[C:\mathbb Q]\), \(b=d/q\).
For each \(v\mid p\) in \(C\) take ramification index \(e_v\),
residue degree \(f_v\) and one residue embedding. Let \(F\) be
\(p\)-power Frobenius. Each orbit \(x\) breaks into
\(g_{vx}=\gcd(f_v,r_x)\) orbits \(D\) under \(F^{f_v}\).

**Theorem M69 (Common residue assignments).**
There must be
nonnegative integers \(n_{vD}\) with
\[
 \sum_x\sum_{D\subset x}\frac{r_x}{g_{vx}} n_{vD}=b\quad(v\mid p),
 \qquad
 \sum_{v\mid p}\frac{e_v f_v}{g_{vx}}
                       \sum_{D\subset x}n_{vD}=m_x\quad(x).     \tag{129}
\]
Here and below \(D\) ranges over those smaller orbits. With the
same integers, for every polynomial \(P\) in the tested operators
with integral coefficients,
\[
 \overline{\operatorname{Tr}_{A/C}P(T)}_v
          =\sum_{x,D}n_{vD}\sum_{a\in D}P(a),\qquad
 \overline{N_{A/C}(X-U\cdot T)}_v
          =\prod_{x,D}\prod_{a\in D}(X-U\cdot a)^{n_{vD}}.     \tag{130}
\]
The \(d\) relative traces in (113) determine these integers
uniquely when \(p>b\). At every \(p\) and integer \(s\ge2\),
\[
             \sum_x r_x\lfloor m_x/s\rfloor
                \ \ge\ b\sum_{v\mid p} f_v\lfloor e_v/s\rfloor. \tag{131}
\]

*Proof.* Extend a fixed local embedding of \(C\) over \(v\) to
the \(b\) embeddings of \(A\) over it. Their reduced multiset is
stable under \(F^{f_v}\) by lifting relative Frobenius. Count its
copies on \(D\). This gives the first equation and (130). Each
residue embedding occurs \(e_v\) times among the embeddings of
\(C\), with the same reduced extension multiset by inertia.
Summing the \(f_v\) translates distributes one \(D\) over the
whole of \(x\) with multiplicity \(f_v/g_{vx}\). This proves the
second equation even at ramified primes. Take floors after division
by \(s\), bound below by moving the floors onto \(e_v\) alone,
multiply by \(r_x\) and sum using the first equation.

By M48 the \(T_i,\ 1\le i\le d\), form an integral basis of the
Hecke order. Hence (113) gives the first functional in (130) on
every polynomial. Extend coefficients after reduction to
\(\overline{\mathbb F}_p\). For each point \(a\), multiply over
the other distinct points \(a'\) the factors
\((X_j-a'_j)/(a_j-a'_j)\), choosing a differing coordinate each
time. The resulting indicator recovers \(n_{vD}\bmod p\), enough
when \(p>b\). The norm retains integer multiplicities in all
characteristics by factorization. \(\square\)

For \(m_x=1\) a single unramified \(v\) with \(f_v\mid r_x\)
is forced for that orbit. More generally, any prime ramifying
in \(C\) must pass (131) at \(s=2\) with left side at least \(b\),
in addition to [M48 (85)](MAEDA_MERSENNE.md#the-only-fixed-block).
For example a lone repeated orbit of multiplicity three and degree
between \(b/2\) and \(b\) gives repetition deficit above \(b\)
but fails this ramification test. Splitting a projected orbit can
only decrease the left side, by superadditivity of the floor on
nonnegative sums. For each candidate \(q\mid d\),
\(1<q<d\), suppose some tested prime rules out (129) for
every local type with \(\sum e_v f_v=q\). Then \(V=0\) implies
\(G=S_d\).
Using only (131) to exclude ramification instead requires covering
all possible ramified primes, since M48 requires at least one.
When (113) is retained, one must test the actual reductions for
the **same** \(C\) at every prime.

## What the orbit counts can force

Let \(S_d\) be any nonempty finite set of primes \(p\ge5\), varying
with \(d\). Use all away coordinates, or equivalently for lengths
include \(T_p\). Denote the resulting count by \(R_p^*(k)\).
Call a partition of \(d\) *compatible* if exactly one part is odd
and, at every \(p\in S_d\), its parts can be formed by grouping
the \(m_x\) copies of size \(r_x\), using every copy once.
The parts have the same sizes at every prime, but their local
contents may vary. Let \(M(d,S_d)\) be the largest number of parts.
This relaxation retains all tuple labels with multiplicity but
imposes no prescribed global trace values or height bounds.

**Theorem M70 (Sublinear criterion and transitivity obstruction).**
Along any unbounded sequence in this family,
\[
 g(k)\le M(d,S_d)\le\min_{p\in S_d}R_p^*(k),\qquad
 M(d,S_d)=o(d)\ \Longleftrightarrow\
                         \min_{p\in S_d}R_p^*(k)=o(d).           \tag{132}
\]
For \(S_d=\{5\le p\le y(d): p\text{ prime}\}\) with
\(y\to\infty,\ y=o(\sqrt d)\), this is equivalent to
\[
 \inf_{p\ge5\ {\rm prime}}\alpha_p=0,\qquad
 \alpha_p=\frac{2\sum_{t=4,6,\ldots,p-1}R_p^*(t)
                         +R_p^*(p+1)+(p-3)/2}{D_p}.           \tag{133}
\]
Thus (133) would prove sublinearity for all the Mersenne weights.
For **every** fixed finite set of primes the maximum is
\(\Theta(d)\). Even using all \(5\le p\le4d+1\), the partition
\(2+(d-2)\) is compatible. For primes uniformly \(o(\sqrt L)\)
every proper block size also passes (129) with some local types
for all sufficiently large \(m\).

*Proof.* The actual orbits give a compatible partition by M56 and
the cycle argument before (126). Conversely suppose that on a
subsequence every tested prime has at least \(\delta d\) copies,
for a fixed \(\delta>0\). Put \(B=\lceil2/\delta\rceil\) and
\(D=\operatorname{lcm}(2,1,\ldots,B)\). At each prime at least
\(\delta d/2\) copies have size at most \(B\), since the larger
ones consume more than \(B\) places each. Group the size-\(j\)
copies separately in lots of \(D/j\). Rounding loses less than
\(BD\) places, leaving at least \(\delta d/(2D)-B\) parts of size
\(D\). Keep \(\lfloor\delta d/(3D)\rfloor\) such parts everywhere
and put everything else in one odd part. At two assign ordinary
pairs to each even part and leave the singleton and exceptional
pair in the odd part. This proves (132), uniformly in the number
of primes.

By (127) and the weight formula for the dimension,
\[
               R_p^*(k)=\alpha_p d+O(D_p)
\]
with absolute implied constant. Indeed remove whole periods down
to \(4\le u<4+\Delta_p\). Both the final dimension and the
remaining count are at most \(D_p+1\), and \(0<\alpha_p\le1\).
This gives (133) and the fixed-set assertion. If (133) holds,
choosing a minimizing prime in this range also makes the number of
matching dyadic selections in M56 at its stated precisions
\(\exp(o(d))\).

For \(7\le p\le4d+1\) the first three steps of (125) all have
lower weight \(>2\), since \(k-3(p+1)\ge4\). At most one of
their three consecutive even residues modulo \(p-1\) is zero.
Thus two linear copies are available. At 5 all seeds are empty
and all copies linear. This supplies a common even part of size
two. More generally the exact individual cut test with the odd
side oriented as in M56 is to intersect the odd exponents in
\[
                 \prod_x(1+z^{r_x}+\cdots+z^{m_xr_x})         \tag{134}
\]
over the primes and delete \(d\). An empty intersection proves
transitivity. The preceding argument leaves \(d-2\) in the
intersection throughout the stated prime range.

Finally every copy has size at most
\(B_p=\max(1,\lfloor(p+1)/12\rfloor)\) by (125), and there are
at least \(\lfloor d/D_p\rfloor(p-3)/2\) linear copies by (127)
in weight \(k=12d+10\). To form \(q\) blocks of size \(b=d/q\)
over a completely split prime of the putative field, place all
nonlinear copies first, in any available block. If a copy cannot
fit, the total free capacity is at most \(q(B_p-1)\). For
\(p=o(\sqrt L)\) this is smaller than the unused linear mass,
since \(b\ge L\), \(q(B_p-1)=O(dp/b)\) and the linear mass is
\(\gg d/p\) uniformly. Fill with linear copies. This gives
(129) with all \(e_v=f_v=1\). The same argument for two bins of
arbitrary sizes shows that (134) eventually permits every odd
rank at every fixed prime. \(\square\)

### A cut eliminated by simultaneous systems

In weight 94 the checker finds \(T_2\) degrees \((1,6)\) at 103
and \((1,1,5)\) at 809. The latter linear factor is \((X+38)^2\).
They leave the common odd rank 1. But \(T_2+T_3\) at 809 has
squarefree degrees \((2,5)\), with quadratic \(X^2+279X+708\).
The sum separates the seven lines, so these are also the joint
degrees. Now (134) at 809 leaves only odd rank 5, incompatible
with 103. Thus the group is transitive, and the prime degree and
dyadic transposition give \(S_7\) as in M61. This is another
certificate at a weight already covered by
[M55](MAEDA_MERSENNE.md#two-exact-certificates).

### A test on low weights alone

There is a direct linear algebra version of the missing estimate.
For \(t=4,6,\ldots,p+1,\ n_t=\dim S_t\) and a positive integer \(B\),
put
\[
 K_{p,t}(B)=\bigcap_{\ell\le n_t\ {\rm prime}}
   \ker\big(T_\ell^{\,p^{B!+1}}-T_\ell^p\big)
              \quad\text{on } S_t(\mathbb F_p).
\]
An empty intersection is the whole space. Since \(n_t<p\), raising
to the \(p\)-th power kills every nilpotent part on each joint
generalized eigenspace. These kernels count its full dimension
precisely when all coordinates lie in \(\mathbb F_{p^{B!}}\).
The listed primes generate the seed algebra by Hecke recursions
and the first \(n_t\) coefficients as in M48. Thus the criterion
is \(r_x\mid B!\).

In particular (133) is equivalent to existence of a **single**
sequence of primes \(p\to\infty\) such that, for every fixed \(B\),
\[
                 \sum_{t=4,6,\ldots,p+1}\dim K_{p,t}(B)
                                      =o(p^2).                 \tag{135}
\]
Indeed the left side is at most \(B!\alpha_p D_p\), and no
bounded prime can realize an infimum zero. Conversely all copies
of degree at most \(B\) contribute their full mass to these
kernels. The remaining copies contribute at most \(D_p/(B+1)\)
to the numerator in (133), with the explicit linear correction
handled separately. Take the limsup then let \(B\) increase.
There is no uniform estimate (135) here. Counting distinct low-weight systems alone omits the generalized
dimensions in this test.

### Realizing the obstruction with abstract fields

The compatible partitions used in (132) and for \(2+(d-2)\)
can even be realized by totally real étale algebras with one
field per part, the prescribed dyadic types and integral labels
reducing to all the tested tuples. For each part at \(p\) take
one unramified field of degree \(r_x\) per assigned copy, with
residue values a point of \(x\). At two use the actual local
factors assigned to the part. For the block obstruction take a
totally real field \(C\) of degree \(q\) with (84) at two and
completely split at the tested primes. Construct a totally real
extension \(E/C\) of degree \(b\) using the preceding unramified
products over the respective primes. Over the degree-one dyadic
place take the singleton, the ramified pair and \((b-3)/2\)
ordinary pairs, and over every other dyadic place split completely.
At one additional place of \(C\) prescribe unramified degrees
\(1,b-1\).

For completeness these prescriptions follow by weak approximation
of monic polynomials over the base field at each stage. Use local
primitive elements translated apart, distinct real roots at real
places and a polynomial irreducible modulo a fresh prime to ensure
global irreducibility. Local types persist under sufficiently small
changes. In a common local splitting field, simple-root Hensel
lifting into disjoint small balls matches the roots equivariantly,
preserving their étale algebra. Real roots persist by sign changes.
Integral labels exist by the Chinese remainder theorem in the
rings of integers, even prescribing arbitrary finite precision
at two. One can choose the label for \(T_2\) to separate all the
embeddings by avoiding finitely many proper linear subspaces in a
full lattice coset. Prescribe each prime label separately and use the Hecke
recursions for composite indices.

In the tower the block stabilizer is transitive on its \(b\)
embeddings and contains a \((b-1)\)-cycle by the extra local type.
Hence it acts doubly transitively on that block and \(E/C\) has
no intermediate field. By the dyadic argument of M48 all proper subfields of \(E\)
identify the three distinguished embeddings. Their equalizer is
proper and contains \(C\), so is precisely \(C\). Thus even this
common-field property survives the local prescriptions. The
construction makes no claim to realize the Hecke order, the
bounded global traces of M56, the ranks at finite precision in
M61 or the actual relative traces in (130).

## Replay and remaining obligations

From the repository root with CPython 3.12.3, python-flint 0.9.0
and FLINT 3.6.0 run

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_maeda_mersenne_systems.py

The internal run recovered the table, fibre sizes, kernel check,
parities, three initial counts and the weight-94 cut test. At \(p=5,7,11,13,17,29\) it
also compared (125) with direct \(T_2+tT_3\) determinants through
even weight \(12p-2\) at \(\dim S_u+1\) distinct values of \(t\),
sufficient by interpolation, checked the nonzero \(T_p\) factors
and the first two prime coefficients of \(\Delta\), and rejected
altered nonempty boundary matrices. Independent replay and review
remain outstanding.

Sublinearity would still permit a single small orbit. To go further,
one can test (134) beyond the proved obstruction range, or retain
the same lifted trace sums at all places in M56. After transitivity,
(129)–(131) impose the common-field restrictions on the three-line
test. No exclusion for an unbounded sequence is inferred.
