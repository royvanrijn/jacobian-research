# Five cubic classes on an arithmetic progression of the degree-ten curve

The four ratios in [LY2](LEVIN_YAN_WILJANEN_DEGREE_TEN_MIRROR_SLICE.md#a-uniform-local-slice)
are independent and locally cubic at three. A fifth direction is already
available on a **fixed-denominator progression**. Keep the valuation of
the common leading term divisible by three at every pole of the parameter,
make its unit part a cube at three and a noncube at seven. The last
condition separates the fifth class from all four ratios.

The model and functions are those of
[Levin–Yan–Wiljanen, Theorem 9, pp. 12–14](sources/levin-yan-wiljanen-large-three-rank.pdf).
Their degree-ten Jacobian has the four ratio markings. The fifth
function below is used only after arithmetic specialization. The
argument gives no fifth rational three-torsion point on that Jacobian.

## The progression and the fifth direction

**Theorem LY9.** On a fixed arithmetic progression of degree-ten LY2
parameters, every quadratic fibre has real ordinary class three-rank at
least four and imaginary mirror class three-rank at least five. The
mirror admits an everywhere unramified elementary abelian extension of
degree \(3^5\) split above three.

Use \(y^2=f(t)\), \(a=11285328049647162\), and the five polynomials
\(y_i\) of [LY1](LEVIN_YAN_WILJANEN_DEGREE_TEN_MIRROR_SLICE.md).
Write \(\gamma_i=y-y_i(t)\) and \(\alpha_i=\gamma_i/\gamma_5\)
for \(1\le i\le4\), with \(\gamma_5=y-y_5(t)\). The precise inputs
are the squarefree positive decic \(f\) with leading coefficient
\(a^2\), the common leading term \(at^5\) of the \(y_i\), and the
identities \(y_i^2-f=x_i^3\) in LY1. Each norm is a nonzero cube on
a quadratic fibre.

Let \(S\), \(k_p\), and \(q,t_q\) be as in LY2 (3)–(5). Set
\[
 c=-2a,\qquad B=S\cup\{7\},\qquad
 b=\prod_{p\in B}p^{v_p(c)+1},\qquad t=c n/b^3.
\]
Choose positive integers \(n\) satisfying
\[
 \begin{split}
 n&\equiv 1\pmod 9,\qquad n\equiv2\pmod 7,\\
 n&\equiv 1\pmod p\quad(p\in B\setminus\{3,7\}),\\
 n&\equiv t_q b^3/c\pmod q\quad(q=73,79,97,103).
 \end{split}
 \tag{1}
\]
The four primes \(q\) are outside \(B\) by LY2, so (1) is one nonempty
progression by the Chinese remainder theorem. In particular \(n\) is
a unit throughout \(B\). For \(p\in B\) put \(e=v_p(c)\). Then
\[
 v_p(t)=-2e-3,\qquad c t^5=(c^2/b^5)^3 n^5 .
 \tag{2}
\]
Thus all the actual LY2 conditions (5) hold. They are conditions on
\(t\) itself. The sufficient coordinate representatives (8) used to
count a different subset in LY3 are unnecessary.

By LY2 the four ratios are independent virtual units. For every
\(p\in B\) the field splits and each ratio is a cube on both branches.
Here is the local calculation including the extra prime seven.
At \(z=1/t\) let \(y^*=z^5y\) and \(y_i^*=z^5y_i(1/z)\).
Use the branch \(y^*=-av\) with \(v\) near one. As in LY2 (7),
\(v_p(v-1)\ge v_p(z)-2v_p(a)-v_p(2)\), also at two since there
\(v_p(z)-2v_p(a)\ge5\). Hence for each \(i\)
\[
 \frac{\gamma_i}{c t^5}
   =\frac{y^*-y_i^*}{c}
   =1+\frac{a(1-v)-(y_i^*-a)}{c}
   \in 1+p^3\mathbb Z_p .
 \tag{3}
\]
Indeed the error has valuation at least \(v_p(z)-2e=3\). It follows
that the quotient in (3) is a cube, and all ratios are cubes.
The norm identities give the inverse classes on the other branch.

Equations (2)–(3) give \(\gamma_5\) valuations divisible by three on
both branches over \(B\). At every other prime \(t\) is integral.
If \(f(t)\) is a unit, at least one of \(y-y_5,y+y_5\) is a unit
above that prime, and the product is \(-x_5^3\). Otherwise \(y_5(t)\)
is a unit, since simultaneous vanishing of \(y_5\) and \(f\) modulo
the prime forces \(x_5=0\) and then \(f'=0\) there, contradicting
good discriminant. This is the integral case of LY2 and proves
virtuality everywhere.

At three, \(n^5\equiv1\bmod9\), so \(\gamma_5\) is a cube in both
completions. At seven, its class on the chosen branch is that of
\(2^5\equiv4\bmod7\), a noncube since the nonzero cubes are \(1,-1\).
Here one first removes the rational cube in (2). In any relation
among the four ratios and \(\gamma_5\), localization at seven thus
kills the exponent of \(\gamma_5\) modulo three. LY2 kills the
remaining four exponents. This gives five independent virtual classes,
all cubes above three. Also \(t/c=n/b^3\) is not a rational cube, so
these parameters are outside the cubic parametrization of LY4.

The virtual-unit exact sequence in [MO7](QUADRATIC_MIRROR_CLASS_RANK_FOUR_FROM_MARKED_OCTIC.md#the-real-unit-line-is-the-remaining-arithmetic-loss)
loses at most one dimension to real units. This gives real rank at
least four without deciding whether the original ratio space meets
the unit line. For clarity, write \(K=\mathbb Q(\sqrt D)\) for the real
field of fundamental discriminant \(D\), \(k=\mathbb Q(\sqrt{-3D})\).
The five classes stay independent over \(M=K(\zeta_3)\) by the norm
of the quadratic extension. Adjoining their cube roots gives a
\(C_3^5\)-extension of \(M\), unramified away from three by virtuality
and split above three by (3). As in LY2, the involution of \(M/k\)
inverts both the marked classes and the roots of unity, so acts
trivially on the radical group. The resulting central extension
has an involutory lift, since squaring is bijective on the kernel.
Its fixed field is a \(C_3^5\)-extension of \(k\). Ramification
indices, and local degrees above three, divide both two and \(3^5\).
Unramified class field theory proves the mirror assertion.

## Counting distinct fields and cutting the towers

**Corollary LY10.** There are \(\gg X^{1/10}/\log X\) distinct LY9
pairs with \(D\le X\) and \(|\operatorname{disc} k|\le3X\).

Write the progression as \(n=n_0+Lj\), \(L>0\). Then
\[
              P(j)=b^{30} f\big(c(n_0+Lj)/b^3\big)
\]
is an integral squarefree polynomial of degree ten. Here squarefree
means without repeated polynomial factors over \(\mathbb Q\). Its
values are positive and represent the required squareclasses.
By [Chebotarev, Fact 2.1 and Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf)
applied to the identity class in the splitting field, together with
the prime number theorem, \(\gg H/\log H\) primes in \([H,2H]\)
give simple roots modulo the prime. Exclude the finitely many bad
primes, including those dividing the leading coefficient or discriminant.

For each such prime \(p\), take a root \(0\le j_0<p\). At least one of
\(j_0,j_0+p\) gives \(v_p(P(j))=1\), by the first-order Taylor
identity modulo \(p^2\). Thus the field is quadratic and \(p\mid D\).
We have \(j<4H\) and \(D\le4P(j)\ll H^{10}\). The same discriminant
can occur for at most ten primes so chosen once \(H\) is large,
since eleven distinct primes at least \(H\) would give \(D\ge H^{11}\).
Take \(H\) a sufficiently small fixed multiple of \(X^{1/10}\).
Two and three split in \(K\), so \(D\equiv1\bmod8\), \(3\nmid D\),
and \(\operatorname{disc} k=-3D\). This proves the count for the pairs
and for either projection, after constant rescaling.

**Corollary LY11.** On the same pairs the imaginary field admits
an infinite everywhere unramified pro-\(3\) extension, Galois over
\(\mathbb Q\), with full three-primary class group as abelianization
and complete splitting above \(2,3,5,11\). In particular the count
of such imaginary fields of absolute discriminant at most \(X\) is
\(\gg X^{1/10}/\log X\).

Indeed \(2,3,5,11\) all lie in \(S\) as in LY4. In the mirror the
primes \(2,5,11\) are inert and three ramifies. As in LY6 the four
prime classes have trivial three-primary part. Apply
[MP6](MIXED_THREE_POWER_CLASS_GROUPS_FROM_TWO_PRIME_FIBRES.md#infinite-towers-with-prescribed-moving-prime-decomposition)
to these conjugation-stable cuts. With \(d\ge5\) the mirror three-rank,
\(1-ds+ds^3+4s^2=(205-42d)/125<0\) at \(s=2/5\). Rescale LY10 by three.

## What remains open

[Levin–Yan–Wiljanen, Theorem 1](sources/levin-yan-wiljanen-large-three-rank.pdf)
and [Kulkarni–Levin, Theorem 1.5](sources/kulkarni-levin-hilbert-irreducibility-2111.15582.pdf)
give separate real rank-four and imaginary rank-five counts with
exponents \(1/30\) and \(1/15\), respectively. LY10 improves on those
displayed bounds for these ranks. This comparison carries no claim
of priority or independent review.

The degree-ten LY2 infinitude question is answered. Does real rank
at least four with mirror rank at least four hold on
\(\gg X^{1/5}/(\log X)^2\) distinct LY2 fields, the scale of LY3?
Requiring cube valuations at moving denominator primes restricts
the present method.

**Proposition LY12.** At most \(O(H^{4/3})\) reduced fractions
of height at most \(H\) can give a quadratic LY2 field with
\(\gamma_5\) virtual. Indeed, at any prime outside \(S\) dividing
the reduced denominator, \(v_p(t)<0\) and \(2a\) is a unit. The
reciprocal equation splits and \(y^*-y_5^*\equiv-2a\bmod p\)
on the negative branch. Hence \(3\mid5v_p(t)\). The reduced
denominator is therefore a cube times a cube-free number supported
on \(S\), with at most \(3^{|S|}\) choices of the latter. There are
\(O(H^{1/3})\) possible denominators and \(O(H)\) numerators.
This bounds the size of the usual parameter box only. It gives no
upper bound on the number of fields of discriminant below \(X\)
represented using parameters of unrestricted height.

A separate intermediate target is to count the same five directions
for variable denominators.
More precisely take \(t=c n/(b v)^3\), \(v\equiv1\) at sufficient
precision at every prime in (1), and \(\gcd(n,v)=1\).
The proof of LY9 still works. At a new prime dividing \(v\) the
negative branch has \(v_p(\gamma_5)=5v_p(t)\in3\mathbb Z\)
and the cube norm handles the other branch. There are two different
height ranges \(n\ll H\), \(v\ll H^{1/3}\). Can one obtain
\(\gg X^{2/15}/(\log X)^2\) distinct pairs with the LY11 splitting
conditions from this range with \(H=X^{1/10}\), up to a fixed scaling?
The size of the parameter box alone gives no such lower bound.
The real rank-five question on LY4 and the marked octic questions
also remain separate.
