# A trace obstruction for ramified roots and plane inversion through degree 143

**Theorem PlanarTotalDegree143.**
Over a field \(K\) of characteristic zero, if \(P,Q\in K[x,y]\)
have nonzero constant Jacobian and maximum total degree at most
143, then \(K[P,Q]=K[x,y]\).

The [remaining case](PLANAR_TOTAL_DEGREE_139.md#remaining-case-and-verification)
has degrees \(84,140\). Its scalar chart can involve a reciprocal
shift. We bypass this shift by summing \(Q^2\) on a generic
first fibre. The two double roots are conjugate under a change
of uniformizer. They contribute the **same** nonzero number
to the leading trace coefficient. The argument works in a
family with unbounded degrees. For degree 144 we also treat
a different configuration with two unrelated triple roots.

Work over an algebraically closed characteristic-zero field
\(k\), and take \(p_0\) transcendental. The trace below is over
\(\overline{k(p_0)}(y)\) in the algebra cut out by \(P-p_0\),
so every conjugate sheet is included. We adapt the double-root
calculation of [Niedbala Giraudin, Lemma 4.3 and Section 6](sources/niedbala-giraudin-f2-2611.00685v1.pdf)
and the [fibre trace bound](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-trace-bound).

## A single orbit of double roots

**Lemma PlanarRamifiedDoubleOrbitTrace.**
Let \(a\ge2,\ b=2a-1\). Suppose a planar Keller pair has
primitive tops at \((\rho,-h)\), \(\rho>h>0\) coprime,
proportional to the powers \(a,b\) of
\[
      y^{-L} f(t),\qquad t=xy^{\rho/h},\quad
      f=t^k H(t^h),\quad H(0)\ne0,\quad
      0<k<i=\deg f,\quad \gcd(i,k)=1 .
\]
Assume the \(x\)-degrees are \(ia,ib\). Suppose the roots
of \(f\) consist of simple roots and one orbit of \(h\)
nonzero double roots under multiplication by \(h\)-th roots
of unity. Put \(g=\rho/h-1\) and assume \(g\le L<2g\).
Write
\[
    s=\frac{(a+b)L-g}{2(a+b)-1},\qquad
    E=L-2s=\frac{2g-L}{2(a+b)-1}.
\]
Suppose \(hs\) has reduced denominator \(b\). For any
integer \(l\ge2\) such that \(d=lbE\) is integral, the trace
of \(Q^l\) has pole order exactly \(d\) at \(y=0\).

Consequently if the \(x\)-leading coefficient of \(P\) is
a monomial in \(y\) and the opposite chart of the fibre trace
bound exists with exponent \(D\), necessarily \(d\ge D-1\).

**Proof.** Scale the outputs to the indicated tops.
At a simple root write \(t=c+\tau\) and follow \(\tau\)
of pole weight \(-r\) with \(y\) of pole weight one.
Before \(r=L\) all ties commute since
\((a+b)(L-r)>g-r\). As in the
[simple-root argument](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#double-roots-and-the-family-f2),
the common base has degree one in \(\tau/y^r\). Remove its
translation and continue. Slopes lie in \(h^{-1}\mathbb Z\)
by the adjacent powers, so there are finitely many such
steps. At \(r=L\) both outputs are bounded in the chart.
The first reduces to a polynomial of degree \(a\). Its generic
level has \(a\) simple roots, giving \(a\) bounded values of
\(Q\) by lifting over a common ramified parameter.

At each double root \(c\), the
[coprime scalar lemma](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
applies since \(L/2<g\). After its translations write \(\xi\)
for the remaining displacement divided by \(y^s\).
The reductions of \(y^{aE}(P-p_0)\) and \(y^{bE}Q\)
have degrees \(2a,2b\). Their exponents are respectively
\(1,0\bmod b\) by the denominator of \(hs\). Thus
\[
       p=B\xi+A\xi^{b+1},\qquad q=G+H_1\xi^b+H_2\xi^{2b},
       \qquad A H_2\ne0 .
\]
The scalar bracket \((a/b)pq'-p'q\) is a nonzero constant,
so \(BG\ne0\). With \(T=A\xi^b/B\), comparison in degrees
\(b,2b\) gives
\[
       q/G=1+\frac{2a}{a-1}T+
                     \frac{2a^2}{(a-1)b}T^2 .
\]
The \(b+1=2a\) roots of \(p\) are simple. The respective
values of \(q\) are \(G\) at zero and \(-G/b\) on \(T=-1\).
Thus the reduction of \(y^d Q^l\) summed over these lifts is
\[
                    \bigl(1+(-1)^l b^{1-l}\bigr)G^l\ne0.      \tag{1}
\]
This uses \(b\ge3,\ l\ge2\) in characteristic zero.

Take \(y=w^M\) with \(M\) a common multiple of the
denominators and of \(h\). The substitution \(w\mapsto\zeta_M w\)
for a primitive root fixes \(y\) and permutes the lifts.
In \(t=xy^{\rho/h}\) it permutes the leading root labels by
a primitive \(h\)-th root (up to inversion). Hence it acts
transitively on the double-root labels. The expression
\(y^d Q^l\) is defined over the base field because \(d\)
is integral, so its constant coefficient summed over a label
is unchanged under this permutation. The total is \(h\)
times (1). We have counted \(ia\) lifts, exhausting the
degree. There are no larger poles. This proves the asserted
order. In the monomial case there is no other finite pole,
so the fibre trace bound gives the final assertion.

## The corner with slope two sevenths

**Theorem PlanarF9DoubleRootExclusion.**
Let \(2\le a<b\) be coprime. A Keller pair cannot have both
the following properties, for \(u=a,b\) respectively.

* The supports lie in the rectangles with upper vertices
  \(u(7,21)\), with these vertices present.
* At \((7,-2)\) the tops are proportional to the powers \(u\)
  of \(x(x^2y^7-C)^2(x^2y^7-D)\), where \(C,D\) are distinct
  and nonzero.

This is the double-root shape at the F9 corner of
[GGHV, Sections 5 and 6](https://arxiv.org/pdf/1708.07936v1).
The hypotheses include the support and root partition.
Numerical degrees alone do not specify them.

**Proof.** Here \(h=2,\ L=7/2,\ g=5/2,\ i=7,\ k=1\).
Put \(N=a+b\). At the double root the scalar lemma requires
the denominator of \((7N-5)/(2N-1)\) to divide \(2a\) or
\(2b\). This odd denominator is \(2N-1\) or \((2N-1)/3\)
since the common divisor divides three. It exceeds \(a\)
and is greater than \(b/2\), so must equal \(b\). Thus
\(b=2a-1\), and \(hs=(7a-4)/b,\ E=1/(2b)\).

The [opposite chart at this corner](PLANAR_TOTAL_DEGREE_139.md#beyond-degree-135)
works for all these ratios. Indeed the mate equation is
\(7B'-5(f'/f)B=\text{nonzero constant}\) where
\(f=t(t^2-C)^2(t^2-D)\). The simple zeros of \(B\) at
the five distinct roots and comparison at infinity give
degree five. Uniqueness gives oddness. In flipped axes the
primitive direction \((-2,7)\) has normalized start
\((21,7)\) and mate start \((15,5)\). The ordinary and
second-degree ratios are \(a:b\) by the rectangles.
[GGV Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
therefore gives powers \(7u\) at ties up to slope three
exclusive. The anchor stays positive and
\(7(a+b)(3-r)>1-r\) on \(-1\le r<3\). The base is linear,
so translations at \(r=0,1,2\) suffice, preserving both
ratios and the primitive direction. This gives
\(x=v^3z+g_0(v),\ y=1/v\) with polynomial outputs.
The \(x\)-leading coefficient of \(P\) is proportional
to \(y^{21a}\) by the rectangle and the primitive face,
so the full \(z\)-degree survives at \(v=0\).

Take \(l=2\). The lemma gives a simple pole, whereas
\(D=3\) requires order at least two. This proves the
exclusion. The [degree-143 residual](PLANAR_TOTAL_DEGREE_139.md#remaining-case-and-verification)
satisfies these hypotheses with \(a=3,b=5,D_{\rm root}=3C/2\)
by the original rectangle normalization. Thus there is no
counterexample through degree 143. Generation descends
to \(K\) by faithful flatness, proving PlanarTotalDegree143.

## Triple roots at degree 144

**Proposition PlanarDegree144TripleExclusion.**
For \(u=3,4\) the normalized corner \(u(8,28)\) in the
degree-144 census below is impossible.

The row has primitive direction \((4,-1)\) with base
\(y^{-4} f(t),\ t=xy^4,\ f=tH(t)\) monic of degree eight,
\(H(0)\ne0\). The listed maximum multiplicities \(r=3,4,6\)
have scalar slopes \(25/(7r-1)\) at the largest root.
The denominator condition excludes four and six. This leaves
one or two triple roots, all others simple. Scale the outputs
to the prescribed powers.

### The order required at infinity

In the flipped axes the primitive direction \((-1,4)\)
has normalized start \((28,8)\). The mate
\(X^{-3}B(t)\) satisfies
\(4B'-3(f'/f)B=\text{nonzero constant}\) and has
\(\deg B=6\) by comparison at infinity, since \(B\) vanishes
at each of at least four distinct roots. Thus its start is
\((21,6)\) and the reduced denominator is four. Apply
[the opposite-side argument for this anchor](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#the-opposite-chart-for-one-root).
Here the ordinary and second-degree ratios are \(3:4\)
and the commuting inequality is \(7(28-8s)>1-s\) for
\(-1\le s<7/2\). The base degree given by GGV Corollary
7.4 is still two. At a genuine split the denominator
of \(s\) divides two. The slope-one and rational primitive
tests leave only \(s=3\) before \(7/2\). In fact
\(\lambda=(1-s)/(7-2s)\) gives no pole at a simple root
for \(s=3/2,2,5/2\), and \(0<2\lambda<1\) for \(s<1\).

Write \(v=1/y\). Without a split, after integral translations
the chart \(x=g(v)+v^{7/2}z\) gives regular outputs in
\(v^{1/2},z\) with the full first degree 24 in \(z\)
on reduction. Indeed the weight at \(7/2\) is zero, and
the first leading coefficient in \(x\) is a multiple of
\(y^{84}\). In the split case take each of the two roots
at slope three separately. After centering one root the new
normalized anchor is \((16,4)\). The power corollary from
the same primitive direction gives base degree one for any
tie strictly between three and four, which would require an
integer in that interval. Thus the chart
\(x=g_i(v)+v^4z\) has regular outputs and first degree 12
in \(z\) on reduction by this anchor. These charts account
for disjoint sets of sheets by the different coefficients
of \(v^3\) in the two centers.

In each chart the generic level has simple reductions. On
every lift the derivative of \(Q\) with respect to \(v\)
is \(-J(P,Q)v^{D-2}/\widehat P_z\), as in the trace lemma,
with \(D=7/2\) or 4. Thus \(Q\) is constant modulo terms of
order at least \(5/2\) or 3. This also follows by differentiating
in \(v^{1/2}\) in the first case. As the trace is rational
in \(v\), \(R=\operatorname{Tr}(Q^2)\) is constant modulo
\(v^3\) at infinity in both cases. Its only possible finite
pole is at \(y=0\).

### The moment at the triple roots

Each simple root contributes three bounded sheets as above.
At a triple root \(c\), let \(U\) be the coefficient of
\((t-c)^3\) in \(f\). The scalar slope \(5/4\) gives
\(E=1/4\). By the scalar lemma, with \(T=\xi^4\) the
two reductions of \(y^{3/4}(P-p_0),yQ\) are
\[
             U^3 \xi p(T),\quad U^4 q(T),\qquad
 p=T^2+AT+B_0,\quad q=T^3+c_2T^2+c_1T+c_0 .
\]
The Jacobian identity, dividing out \(U^7\), reads
\[
            3Tp q'-(p+4Tp')q=k_0,\qquad
                      U^7 k_0=J(P,Q)
\]
up to a fixed bracket sign. Hence \(\xi p(\xi^4)\) has
nine simple roots. These counts exhaust all 24 sheets.
In particular \(R\) has at most a double pole at zero,
so it is constant by the order at infinity. The sum of
the contributions to \((y^2 R)|_{y=0}\) must vanish.

Write \(q^2\bmod p=r_0+r_1T\). The contribution \(M_c\)
of the nine sheets and its scale-invariant ratio \(W_c\)
satisfy
\[
 M_c=U^8 S,\qquad S=c_0^2+4(2r_0-Ar_1),\qquad
 W_c=\frac{S^5}{k_0^6}=\frac{M_c^5 U^2}{J(P,Q)^6},
 \qquad 100W_c^2-60W_c+3=0 .                              \tag{2}
\]
Indeed comparison in degrees four through two determines
\(c_2,c_1,c_0\) successively, and degree one gives
\(5A^4-36A^2B_0+54B_0^2=0\). Reducing the last equation
of (2) after clearing \(k_0^{12}\) gives zero modulo this
relation. In particular a single triple root is impossible.

For two such roots scale \(t\) so
\(f=t(t-1)^3(t-D)^3(t-E_0)\), rescaling outputs as needed.
Put \(g=(t-1)(t-D),\ h=t-E_0\).
The mate \(B\) is proportional to \(tghH_2\) with \(H_2\)
monic quadratic. Its equation requires
\[
        (gh-5tg'h+tg)H_2+4tgh H_2'=\text{nonzero constant}.
\]
The positive coefficients with \(DE_0(1-D)(1-E_0)(D-E_0)\)
and the constant inverted give by lexicographic elimination
\[
       D^4-6D^3+13D^2-6D+1=0,\qquad
       9E_0=2D^3-14D^2+31D-7 .
\]
Here \(U_D^2/U_1^2=V_0/U_0\) for
\(V_0=D^2(D-E_0)^2,\ U_0=(1-E_0)^2\).
Cancellation would require \(W_D=-V_0 W_1/U_0\).
But the resultant in \(W\) of
\[
        100W^2-60W+3,\qquad
        100V_0^2W^2+60V_0U_0 W+3U_0^2
\]
is coprime to the quartic in \(D\) after substituting \(E_0\).
This proves noncancellation algebraically.

## Coverage through degree 144

**Corollary PlanarDegree144Residual.**
If a counterexample exists with maximum total degree at most
144, one may choose a normalized one of degrees \(96,144\),
common partial degrees \(24,36\), with vertex \(u(12,36)\)
for \(u=2,3\) and one of the following five rows. Notation
is that of the [all-root recursion](PLANAR_TOTAL_DEGREE_134.md#a-recursion-on-all-large-roots).
The partition lists multiplicities per nonzero orbit.

| Slope | Zero multiplicity | Partition |
|---:|---:|---|
| \(1/4\) | 0 | \(8,1\) |
| \(1/4\) | 0 | \(9\) |
| \(2/7\) | 1 | \(4,1\) |
| \(1/4\) | 24 | \(2,1\) |
| \(1/4\) | 24 | \(3\) |

Indeed for \(n(a+b)=144\), \(na\ge30,\ 0<a<b\), with
\(2\le m<n\) coprime in the degree normalization, the
[checker](verify_total_degree_143.py) enumerates 139 additional
states. The recursion leaves \((8,28),(9,27)\) for \(3:4\)
and \((12,36)\) for \(2:3\). The first has slope \(1/4\),
zero multiplicity zero and partitions
\(3+1^4,3+3+1,4+1^3,4+3,6+1\), just excluded.

The other two anchors can have a split at slope zero.
Every permitted such split has a root of multiplicity
24 or 33 respectively. Center it. The next positive slope
is \(1/3\), with zero multiplicity zero. At \((9,24)\)
the partition \(6,1,1\) fails the scalar test \(19/41\).
At \((12,33)\) only \(8,1,1,1\) passes the scalar test,
as in the [degree-135 reduction](PLANAR_TOTAL_DEGREE_134.md#removing-the-extra-rows-and-constructing-the-opposite-chart).
These tests use the primitive faces and \(x\)-degrees,
which are unchanged by the extra lower roots at slope zero.

In the latter case the [degree-135 polynomial argument](PLANAR_TOTAL_DEGREE_139.md#the-polynomial-case)
still applies, for the following reason. The actual ordinary
vertex is \(u(12,36)\). The primitive mate and its proportionality
denominator three are unchanged, as the primitive start in
flipped axes is \(u(33,12)\). Follow the actual ordinary
vertex in those axes. The ordinary and second-degree ratios
are \(2:3\). Up to slope three exclusive the base degree
at a tie is four with exponent \(12-4s\), by the same
power corollary and the inequality \(15(12-4s)>1-s\).
For a split before one we have \(0<4(1-s)/(12-4s)<1\).
Slope one is excluded by the residue test in the
[chart lemma](PLANAR_TOTAL_DEGREE_139.md#the-degree-135-chart).
For \(1<s<3\) the orbit and pole test with
\((s-1)/(12-4s)\) gives no split. Thus integral shifts
of slopes zero through two give polynomial outputs at
slope three. The primitive and scalar weights yield exactly
(1) of that chart lemma, with the same quartic restriction.
The polynomial exclusion uses only these data and the bracket,
so it gives a contradiction here as well.

For positive initial slopes there is no remaining split at
\((9,27)\), and precisely the displayed possibilities at
\((12,36)\). This proves the corollary. These are necessary
first faces only. We do not assert that any admits a Keller
completion.

## The two cube faces

**Corollary PlanarDegree144CubeFaces.**
Of the five necessary rows in the table, only the partitions
with a single part, 9 or 3, can remain. Thus the primitive
base, up to scale, must be one of
\[
              y^{-12} t^3(t-C)^9,\qquad
              y^{-12} t^9(t-C)^3,\qquad t=xy^4,\quad C\ne0.
\]

Here is the small extension of the coprime scalar lemma needed
to see this. Its denominator test works when the gcd of
**all** root multiplicities of \(f\) is one, and it also works
at the zero root. Indeed the only use of coprimality of
\(i,k\) in the scalar proof is to make the power \(w/L\)
integral when \(f^{w/L}\) is polynomial up to a scalar.
Taking orders at every finite root suffices. The resulting
subtractions, mate equation and simple zeros therefore hold
unchanged. At the selected root the change \(t=c+\tau\)
is allowed equally for \(c=0\). The proof uses the order
of the mate there, comparison of degrees in the translated
variable, and the lattice of the coefficients, all valid
also at zero. In particular any earlier pure translations
still have slopes in \(h^{-1}\mathbb Z\).

Each discarded row has a simple root. In the notation of
that lemma, with \(N=5\), the necessary reduced denominator of
\(hs=h(5L-g)/(5r-1)\) divides \(2r\) or \(3r\).

| Row by partition | \(k\) | \(h\) | \(L\) | \(g\) | Tested multiplicity \(r\) | \(hs\) |
|---|---:|---:|---:|---:|---:|---:|
| \(8,1\) | 3 | 1 | 12 | 3 | 8 | \(19/13\) |
| \(4,1\) | 2 | 2 | 6 | \(5/2\) | 4 | \(55/19\) |
| \(2,1\) | 9 | 1 | 12 | 3 | 9 at zero | \(57/44\) |

In each case \(L/r<g\), and all three denominators fail.
For the two remaining faces the gcd of the multiplicities
is three. The argument does not establish the integral-power
subtraction there.

## Verification

Run `python3 verify_total_degree_143.py` here. It checks the
double-root identities symbolically in \(a\), the additional
census, the opposite split lists, (2), the two-root mate
elimination, the resultant gcd and the last three scalar cuts. It imports the earlier
[recursion](verify_total_degree_134.py) and
[split test](verify_total_degree_139.py). The internal run
used Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.
The lifting, orbit action, coverage and geometric arguments
are written proofs. No external review or formal verification
is claimed. Unrestricted planar inversion and the full
degree-150 census remain open here.
