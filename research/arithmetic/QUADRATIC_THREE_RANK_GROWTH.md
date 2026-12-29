# Two routes to unbounded quadratic three-ranks

Write \(K_t=\mathbb Q(\sqrt t)\) and \(r(t)=\dim_{\mathbb F_3}
\mathrm{Cl}(K_t)[3]\) for ordinary class groups. The goal is to
make the **smaller** rank of a real and imaginary mirror pair
arbitrarily large. By [reflection, (6)](HECKE_THREE_SELMER_QUADRATIC_CLASS_GROUPS.md#the-two-characters-and-the-fixed-set-of-places),
the imaginary rank is the real rank or one larger. Neither construction
below currently gives unboundedness.

* For \(y^2=x^3+1\), twist rank \(2h+2\) suffices for both ranks to
  be at least \(h\). The threshold drops by one on many squareclasses.
  The same descent allows varying Mordell curves with controlled
  split primes.
* For a hyperelliptic double cover of the rational line, subtract
  the minimum rank of a matrix of local valuations from the rational
  Jacobian three-rank. Unbounded growth of the difference suffices. This allows
  curves without a rational Weierstrass point and varying elliptic
  quotients.

The [doubling problem](HECKE_THREE_SELMER_QUADRATIC_CLASS_GROUPS.md#the-single-pair-and-the-split-case-of-mazurrubin)
asks for more, namely unbounded differences between ranks at \(t\)
and \(2t\). No comparison of these two fields is needed here.

## Twist rank and the split primes in descent

For any **fixed** \(A/\mathbb Q\) with a rational three-isogeny of
kernel character \(\chi_a\), let \(S\) consist of 3 and the bad primes
of \(A\). The Kummer injection of \(A^{(d)}(\mathbb Q)/3\) into the
full three-Selmer group and the
[uniform comparison, (1)](HECKE_THREE_SELMER_QUADRATIC_CLASS_GROUPS.md#the-two-characters-and-the-fixed-set-of-places)
give
\[
 \operatorname{rank} A^{(d)}(\mathbb Q)
 \le r(ad)+r(-3ad)+1+2|S|.
\]
Thus unbounded twist rank for any one such curve suffices. The
comparison gives an equivalence with unbounded **Selmer** dimension.
The quotient by the Kummer image is the three-torsion of the
Tate–Shafarevich group, so the reverse implication for ranks does not follow.

Here is a version that also controls variation of the curve.
For \(k\in\mathbb Q^\times\) with both \(k,-3k\) nonsquares put
\(E_k:y^2=x^3+k\). Define
\[
 S_k=\{p:\ k\in\mathbb Q_p^{\times2},\quad
                      3\nmid v_p(4k)\},\qquad
 b_k=\dim\ker\left(\mathbb F_3^{S_k}\longrightarrow
       \mathrm{Cl}(K_k)/3,\quad e_p\longmapsto[\mathfrak p]\right)
\]
where \(\mathfrak p\) is either prime above \(p\). Switching the
choice negates a column. Write \(b=b_k+b_{-27k}\).

**Proposition R1 (Mordell descent).**

If \(R=\operatorname{rank}E_k(\mathbb Q)\) and \(r_+,r_-\) are the
real and imaginary three-ranks among \(K_k,K_{-3k}\), then
\[
 R\le r_++r_-+1+b,\qquad
 r_+\ge\left\lceil\frac{R-b-2}{2}\right\rceil,\qquad
 r_-\ge\left\lceil\frac{R-b-1}{2}\right\rceil.                 \tag{1}
\]
In particular for \(k=d^3\), \(d\) a signed squarefree integer other
than \(1,-3\), one has \(b\le\mathbf1_{d\equiv1\bmod4}\).
When there is a split dyadic prime the correction is one precisely
if its ideal class in the split field is divisible by three.
Rounding up in (1), \(R\ge2h+1+\mathbf1_{d\equiv1\bmod4}\) suffices
for both ranks to reach \(h\).

*Proof.* We give the descent calculation to keep the local loss
explicit. Compare [Top, §4, especially Lemma 4.1](https://www.math.rug.nl/~top/3rank.pdf)
and [Gu, Lemma 5 and Theorem 3](sources/gu-quadratic-three-rank-2612.01297v1.pdf#page=4).
For \(q=k,-27k\) the map
\[
 E_q(\mathbb Q)\longrightarrow K_q^\times/K_q^{\times3},
 \qquad (x,y)\longmapsto y+\sqrt q,\qquad O\longmapsto1
\]
is a homomorphism. The factors at opposite points multiply to
\(-x^3\). On a line \(y=ax+b_0\) the product over the three
intersections, including multiplicities, is \((b_0+\sqrt q)^3\),
by evaluating \(x^3+q-(ax+b_0)^2\) at \(-(b_0+\sqrt q)/a\)
when \(a\ne0\). Horizontal lines are immediate.

The map kills the image of
\[
 \psi_q:E_{-27q}\longrightarrow E_q,\qquad
 (X,Y)\longmapsto
 \left(\frac{X^3-108q}{9X^2},\frac{Y(X^3+216q)}{27X^3}\right)
\]
since \(y+\sqrt q=((Y+9\sqrt q)/(3X))^3\) there.
Conversely if \(y+\sqrt q=(a+b_0\sqrt q)^3\), then
\(3a^2b_0+q b_0^3=1\), \(x=a^2-q b_0^2\), and
\((3/b_0,9a/b_0)\) is a preimage. These formulas are identities
by substitution. The maps extend to morphisms between smooth proper
curves, sending infinity to infinity, hence are homomorphisms.
They have degree three from the abscissas. After identifying
\(E_k\) with \(E_{729k}\) by scaling coordinates by \(9,27\), their
composite on \(E_k\) is multiplication by three. Indeed each
\(\psi_q\) pulls \(dx/(2y)\) back to \(3\,dX/(2Y)\), the scaling
contributes \(1/3\), and in characteristic zero the difference from
\([3]\) with zero differential is the zero homomorphism.
By [Mordell–Weil](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf#page=69)
the index of the subgroup of triples is at least \(3^R\). Thus the two
image dimensions sum to at least \(R\), by factoring
the index of \(3E_k(\mathbb Q)\) through \(\psi_k E_{-27k}(\mathbb Q)\).
This needs only the surjection of the other isogeny cokernel onto
that intermediate group modulo \(3E_k(\mathbb Q)\).

The norm is \(x^3\). At a nonsplit prime this forces the valuation
to vanish modulo three. At a split prime write \(z,z'\) for the
two factors in \(\mathbb Q_p^\times\). If their valuations agree
they too vanish modulo three. Otherwise their minimum is
\(v_p(z-z')=v_p(4q)/2\). This proves the claimed support including
at two and three, also with denominators. At each prime of \(S_q\)
the valuations are opposite modulo three, say \(a_p,-a_p\).
The principal ideal relation forces
\(2\sum a_p[\mathfrak p]=0\) modulo three. Thus the valuation image
has dimension at most \(b_q\). Its kernel maps to
\(\mathrm{Cl}(K_q)[3]\) by taking cube roots of principal ideals,
with kernel contained in the units modulo cubes. The two unit
dimensions sum to one since neither field can be
\(\mathbb Q(\sqrt{-3})\). This gives (1) by reflection.

For \(k=d^3\), every odd-prime valuation of \(4k\) and \(-108k\)
is divisible by three. At two, one of \(d,-3d\) is a local square
exactly when \(d\equiv1\bmod4\), by the odd unit test modulo eight.
In that case exactly one is a square. This proves the last assertion.
The model \(E_{d^3}\) twists \(E_1\), on which the rational point
\((0,1)\) generates a three-isogeny kernel by the horizontal flex.
\(\square\)

For \(k=-4m\), \(m>0\) squarefree, \(m\equiv1\bmod4\), \(3\nmid m\),
both support sets are empty. Two ramifies on both sides, odd
divisors of \(m\) ramify, and the valuations at three are 0 and 3.
This recovers Gu's bound and explains the thresholds \(9,8\) at
rank 18. [Gu's Theorem 1](sources/gu-quadratic-three-rank-2612.01297v1.pdf#page=2)
certifies nine imaginary directions directly. See also the
[repository calculation for that pair](HECKE_THREE_SELMER_DOUBLING.md).
That Mordell coefficient is not a rational cube. More generally
unbounded \(R-|S_k|-|S_{-27k}|\) suffices even as \(k\) varies.
For \(k=16d^3\) the split-prime sets are always empty, giving
the bound of Top, §5, p. 9, on the nonexceptional squareclasses.
The factor 16 changes the dyadic calculation.

## Specialization without a rational branch point

Let \(C\) be the smooth projective model of \(y^2=f(t)\) with
\(f\in\mathbb Q[t]\) squarefree of degree \(2g+1\) or \(2g+2\),
\(g\ge2\). The quotient line is defined over \(\mathbb Q\).
Write \(\iota\) for the involution and let \(V=J_C(\mathbb Q)[3]\)
have dimension \(m\).

Each class has a rational degree-zero divisor representative \(D\).
Indeed pass to a field of degree one or two where \(C\) has a point
\(P\), using a fibre. Adding the smallest nonnegative multiple of
\(P\) making the geometric class effective gives a unique effective
representative, since two independent sections would allow one
vanishing at \(P\). Existence follows from Riemann–Roch. The unique
divisor descends. Subtract the multiple of \(P\), and in the quadratic
case take the negative of the trace of the resulting divisor, since
\(-2=1\) on \(V\). Choose \(h\) rational with
\(\operatorname{div}h=3D\) by descent of principal divisors
(equivalently use the one-dimensional space of sections of \(-3D\)).
Replace \(h\) by \(\iota h/h\). Its norm is one and its divided
divisor still represents the class, since \(\iota\) acts by \(-1\)
on the Jacobian by the degree-two pencil. The norm-one function
is unique modulo cubes. Indeed any two differ by a cube times a
rational constant whose square must be a cube. Thus this construction
is linear modulo cubes.

Choose functions \(h_i\) for a basis. Exclude branch values, infinity
and images of their zeros and poles. At each finite prime \(p\),
vary \(t_p\) over the remaining \(\mathbb Q_p\)-parameters. Form
the following set \(\mathcal R_p\) of possible rows on \(V\).

* A nonsplit fibre gives the zero row. The norm-one condition forces
  valuation zero there.
* For a split fibre choose either point \(P_p\) and take the row
  \((v_p(h_i(P_p))\bmod3)_i\). The other choice negates it.

Define
\[
 \lambda(C)=\min_{\rho_p\in\mathcal R_p}
            \dim_{\mathbb F_3}\langle\rho_p:p\text{ finite}\rangle,
 \qquad M(C)=m-\lambda(C).                                    \tag{2}
\]
Only finitely many \(\mathcal R_p\) contain any nonzero row. Indeed
locally on the curve each \(h_i\) is a cube times a regular unit
by the divisor identity. Spread a finite such cover and its unit
identities over a proper model after inverting finitely many primes.
The charts cover after removing finitely many more primes, by
properness applied to the closed complement. Elsewhere every local
point extends over its valuation ring, so the valuations vanish
modulo three. Each allowed row occurs on an open ball up to sign,
by continuity of the local squareclass and, in the split case, of a
local choice of square root and the nonzero functions. Hence deleting
a further finite set of parameters is harmless. This proves independence
of the representatives and basis for the given double cover.

**Theorem R2 (optimal valuation loss).**

On every allowed quadratic fibre the subspace of \(V\) specializing
to elements with all valuations divisible by three has dimension at
most \(M(C)\). For either sign attained by \(f\) on a real open
interval, there are
\[
                  \gg_C X^{1/(g+1)}/(\log X)^2
\]
distinct quadratic fields \(K=\mathbb Q(\sqrt{f(t)})\) of
that sign and absolute discriminant at most \(X\) attaining equality,
with the full evaluation on \(V\) injective modulo cubes. In these
pairs the imaginary class rank is at least \(M(C)\) if the chosen
fibre is imaginary. In all cases both mirror ranks are at least
\(M(C)-1\). Optimality concerns valuations of the marked functions.
It gives no upper bound for the class group.

*Proof.* The subspace in question is the kernel of the rows at the
chosen parameter. Realize minimizing choices in (2) by local balls.
For a nonzero vector \(e\in\mathbb F_3^m\) put \(h=\prod h_i^{e_i}\)
using integer lifts. It is not a geometric cube by independence of
the divided divisors. The polynomial
\[
                  Z^3-3Z-(h+h^{-1})\in\mathbb Q(t)[Z]
\]
is irreducible even over \(\mathbb Q(C)\). A cube root \(z\) of
\(h\) gives the root \(z+z^{-1}\), which must have degree three
as \(z\) has degree at most two over it. If \(h\) evaluates to a
cube on a quadratic fibre, its cube root has norm one and its trace
gives a rational root. Omit the thin images of the rational points
of these finitely many cubic covers, together with exceptional
parameters of the models. This ensures injectivity simultaneously.

Apply [Kulkarni–Levin, Theorem 1.2 and §3](sources/kulkarni-levin-hilbert-irreducibility-2111.15582.pdf#page=2)
to the degree-two map, these exclusions, the minimizing balls and
a real interval of the chosen sign. A rational translation by weak
approximation places smaller neighborhoods at zero, preserving
thinness and changing heights by a bounded factor. Thus height \(H\)
gives \(\gg_C H^2/(\log H)^2\) distinct quadratic fields. Clearing
denominators by a fixed square, at \(t=a/b_0\) use the integral
binary form \(b_0^{2g+2}f(a/b_0)\), so absolute discriminants are
\(O_C(H^{2g+2})\). Omit \(\mathbb Q(\sqrt{-3})\). The cube-root
ideal map in R1 loses at most one unit dimension for real fibres and
none for imaginary fibres. Reflection gives the remaining assertion.
\(\square\)

## How to choose the next family

**Corollary R3 (sufficient growth conditions).**

Either of the following would give unbounded three-ranks in both
signatures.

1. There exists a fixed elliptic curve over \(\mathbb Q\) with a
   rational three-isogeny and unbounded quadratic twist ranks. It
   would suffice to prove this for \(y^2=x^3+1\).
2. Among the double covers in R2, \(M(C)\) is unbounded. It suffices
   that \(m\) minus the number of primes where **every** allowed
   local fibre splits is unbounded, when these counts are finite.
   Only primes with \(0\notin\mathcal R_p\) need actually be counted.

For the first assertion use the uniform comparison or (1). For the
second, choose zero rows wherever possible and use R2, taking one
curve at a time. No uniformity of the counting constants in genus is
needed. In particular a rational branch point allows nonsplit fibres
near it at every prime by varying the parity of the valuation of a
local parameter on the line. Then \(\lambda=0\). In this case
[W1–W2](WEIERSTRASS_CUBIC_SPECIALIZATION_AND_MIRROR_PAIRS.md)
give the stronger simultaneous bound \(m\) on both sides by imposing
local cubes at three on imaginary fibres. Compare
[Levin–Yan–Wiljanen, Theorems 2, 3 and 5](sources/levin-yan-wiljanen-large-three-rank.pdf#page=3).
Theorem 2 requires a rational Weierstrass point. Theorem 3 uses a
specific Mordell image and additional local hypotheses. Theorem 5
gives a specialization bound with an \(S\)-unit term. The row rank
here records which combinations actually have cube valuations.

The two genus-three examples show the range of this loss.

| Curve | \(m\) | \(\lambda\) | \(M(C)\) | Reason |
|---|---:|---:|---:|---|
| [First gluing, HG1–HG3](GENUS_THREE_THREE_MARKED_ELLIPTIC_QUOTIENTS.md#two-independent-valuation-obstructions) | 3 | 2 | 1 | At 2 and 5 different basis coordinates are forced, and HG2–HG3 attain the resulting kernel. |
| [Second gluing, MO1–MO2](QUADRATIC_MIRROR_CLASS_RANK_FOUR_FROM_MARKED_OCTIC.md#three-virtual-classes-on-the-original-parameter-line) | 3 | 0 | 3 | One slice makes all three directions virtual. |

The cited functions have cube norms. Replacing them by the norm-one
ratios above preserves their classes modulo cubes. The first example
also exhibits a surviving element coming from a real unit. The
[rational three-torsion paper](../../results/genus-three-rational-three-torsion/README.md)
concerns this first gluing.

The [tower theorem T2](HYPERELLIPTIC_THREE_POWER_COVERS.md#the-marked-octic-at-every-scale)
bounds \(M\) by four after **any** sequence of scaled cubings of
the second parameter. For the [Levin–Yan–Wiljanen decic and the translations
in T3](HYPERELLIPTIC_THREE_POWER_COVERS.md#the-levinyanwiljanen-decic-and-translations),
the corresponding ceiling is five, attained at every level for
\(c=-2a\). A different construction is needed for
unbounded \(M\). For a tower with simple rational zeros and poles,
test the first boundary map and the first deck action over the real
cubic subfield of \(\mathbb Q(\zeta_9)\) before increasing the genus.
A failure of the stabilization test alone proves no unbounded growth.
These are internal arguments. Review of the descent, the minimum over
local rows and the tower certificate remains open.
