# Fractional termination and a partial ordinary density bound

There is a fixed threefold with independent real-cubic factors on
which ramification produces actual missing coefficients and the
resulting divisibility beats the other places in a product formula.
The conclusion concerns one specified factor.

Let \(D_7(X)=X^7-7X^5+14X^3-7X\), so
\(D_7(x+x^{-1})=x^7+x^{-7}\). Consider
\[
 C_z:\quad Y^2=D_7(X)+2-4z,\qquad A=\operatorname{Jac}(C_2),
 \qquad F=\mathbf Q(\zeta_7+\zeta_7^{-1}).
\]
Use the smooth complete models. Label the factors by \(r=7-2i\)
for \(i=1,2,3\) as in the differential calculation below. Let
\(\mathcal S\) consist of rational primes \(p\equiv\pm1\bmod 7\),
excluding bad primes. For a set of primes \(E\) write
\(\theta_E(x)=\sum_{p\le x,\,p\in E}\log p\).
Let \(\mathcal O_1\) consist of primes of \(\mathcal S\) at which
the \(r=1\) factor is ordinary.

**Theorem (one specified label).** The geometric endomorphism
algebra of \(A\) is \(F\), and the connected derived monodromy
has three independent \(\mathrm{SL}_2\) factors over a splitting
field. With
\[
 S(a)=\sum_{j\ge1}\left(\frac1j-\frac1{j+a}\right),\qquad
 C=\tfrac52\log 2+\tfrac76\log 7+
             \tfrac13\big(S(3/14)+S(5/14)\big),
\]
one has
\[
 \liminf_{x\to\infty}
 \frac{\#\{p\le x:p\in\mathcal O_1\}}{\#\{p\le x:p\in\mathcal S\}}
       \ \ge\ \frac{13-3C}{14}\ >\ 0.01525 .
\]
Equivalently this tests the differential specified below at degree-one
places of \(F\), with the same bound after counting the three places
over each split prime. The label is defined by a differential over
\(\mathbf Q\), not by selecting the best component after reduction.
No density transfer to a further prescribed level field is used.
The bound does not imply a positive density of simultaneous
ordinarity.

The decisive window is **before** \(p\). A failure makes the first
block terminate at about \(p/14\). A short coefficient interval
starting at \(n\) then detects failures over almost the entire
range \(n<p<14n\), without paying for poles of the other two labels.
For the product formula to close one must also use the short supports
of denominator blocks at nonsplit primes **below** \(n\).

## The family and the parameter

This is [Tautz–Top–Verberkmoes, Theorem 1 and §3.1](https://doi.org/10.4153/CJM-1991-061-x)
and the minus family in [Darmon, (3)–(5) and the proof of Theorem 1.10](https://www.math.mcgill.ca/darmon/pub/Articles/Research/24.Rigid-local/pub24.pdf).
Put \(a=2z-1\). On the double cover
\[
 y^2=x(x^{14}-2ax^7+1),\qquad X=x+x^{-1},\qquad Y=y/x^4,
\]
the involution sends \(x\) to \(1/x\) and fixes \(Y\).
Take the Hodge differentials
\[
           \omega_i=(x^i-x^{-i})\,\frac{dx}{xY}.
\]
These descend, being polynomials of degrees \(i-1\) in \(X\)
times \(dX/Y\). Rotation by \(\zeta_7\) on \(x\), fixing \(Y\),
plus its inverse gives the three eigenvalues
\(\zeta_7^i+\zeta_7^{-i}\). More precisely the sum of the two
induced operators commutes with the involution and is self-adjoint
by inversion under Rosati. The action is defined over \(F\) and
the Hodge lines above are rational over \(\mathbf Q\). The cover
and its quotient have good reduction at \(z=2\) for every \(p\nmid14\).
Indeed \(a^2-1=8\) and the two roots in \(x^7\) are distinct
nonzero units. Equivalently the quotient polynomial has no multiple
root since the only critical values of \(D_7\) are \(\pm2\).
The same descriptions work on the integral disk about 2.

Write
\[
 \alpha=r/14,\quad q=\alpha(1-\alpha),\quad L=z(1-z).
\]
With primes denoting Gauss–Manin derivatives in \(z\),
\[
                  L\omega_i''+L'\omega_i'-q\omega_i=0.             \tag{1}
\]
To see this put \(h=x^7,\ E=h\partial_h,\ g=1/Y\).
Direct differentiation gives
\(E^2g=\tfrac14g+2a\partial_a g+(a^2-1)\partial_a^2 g\).
Against \(x^{\pm i}dx/x\), integration by parts twice replaces
\(E^2\) by \(i^2/49\). These identities can be checked on cycles
avoiding branch points, transported locally with fixed projected
paths. Equivalently the discarded terms are exact meromorphic
differentials on the cover. Changing from \(a\) to \(z\) gives (1).

The scalar equation has no invariant solution line. At each of
0 and 1 the exponents are \(0,0\), while at infinity they are
\(\alpha,1-\alpha\) in \(1/z\). Thus a preserved line would
give eigenvalue one at infinity by the loop relation. These
regular singular exponent calculations use the
[usual indicial convention](CM_NEWTON_INDICIAL_WINDOWS.md).
The nonzero periods therefore span the two-dimensional solution
space. Their Wronskian is a nonzero constant divided by \(L\),
so \((\omega_i,\omega_i')\) is a frame at every finite smooth point
and the partial Kodaira–Spencer coordinate is nonzero.
The local monodromy at infinity has exact order 14 for each label.

Use \(t=z-2\). On the pullback to a fine neat level cover of the
smooth base, every pole of this function has ramification divisible
by 14, since the finite local monodromy becomes unipotent. One
can take a full sufficiently high auxiliary level and compactify
a connected component. It is étale at the base point in
characteristic zero. Thus this is a ramified parameter in the
[coefficient span test](CM_NEWTON_INDICIAL_WINDOWS.md), even
though the calculation downstairs uses the original coordinate.
The coefficient series are rational and can be priced over
\(\mathbf Q\) without adjoining the level.

## The three failure tests and independence

For odd \(p\ne7\), define \(k=k_r(p)\) to be the smaller of the
representatives in \([0,p-1]\) of \(-\alpha,\alpha-1\) modulo \(p\).
Use the polynomial
\[
 H_{r,p}(z)=\sum_{j=0}^k
             \frac{(-k)_j(k+1)_j}{(j!)^2}z^j\pmod p ,
\]
where the rising products start with 1 at \(j=0\). For split
primes,
\[
 k=\begin{cases}
 r(p-1)/14 & p\equiv1\bmod14,\\
 r(p+1)/14-1 & p\equiv-1\bmod14.
 \end{cases}                                                       \tag{2}
\]
At those primes the label fails exactly when \(H_{r,p}(2)=0\).

Indeed apply [Achter–Howe, §3.1](https://arxiv.org/pdf/1710.10726v5)
to the cover, with basis \(x^{j-1}dx/y\), \(1\le j\le7\).
For \(j=4\pm i\) the only possible output row \(l\) satisfies
\(lp-j\equiv(p-1)/2\bmod7\). The two rows are fixed or exchanged
according to the sign of \(p\bmod7\). By reciprocity both
coefficients are
\[
       [s^k](1-2as+s^2)^{(p-1)/2}.
\]
This follows by taking the smaller of the complementary exponents
\((lp-j-(p-1)/2)/7\) and \(p-1\) minus that number. In degrees
below \(p\) the binomial exponent can be replaced by \(-1/2\)
for this coefficient. The resulting Legendre polynomial in \(a\)
is \((-1)^k H_{r,p}(z)\), by expanding
\(((1+s)^2-4zs)^{-1/2}\).
The antisymmetric combination contributes only a further sign.
Cartier commutes with pullback, and its restriction tests the
[partial Hasse invariant](CM_NEWTON_SPLIT_PROJECTIVE_P_CURVATURE.md).
This derivation works at the actual fiber. Compare
[Bogo–Li, (10)–(13)](https://arxiv.org/html/2601.16929v1)
on the degree of partial Hasse polynomials and expansions at a cusp.

The following exact calculations are reproduced by the
[checker](verify_cm_newton_fractional_termination.py). Entries
are \(H_{r,p}(2)\) in order \(r=1,3,5\).

| \(p\) | \(r=1\) | \(r=3\) | \(r=5\) |
|---:|---:|---:|---:|
| 13 | 1 | 0 | 9 |
| 127189 | 0 | 66296 | 60552 |

Each prime has exactly one failed factor. By the
[one-failure Frobenius calculation](CM_NEWTON_FROBENIUS_RAMIFICATION_AND_DENOMINATORS.md)
at a degree-one place over each, the powers of the six roots stay
distinct and the geometric endomorphism algebra of the reduction
is the quadratic field \(F(\sqrt{\Delta_p})\) over \(F\), with
\(\Delta_p=a_p^2-4p\) for relative trace \(a_p\). Indeed the
centralizer of each Frobenius power on the rational Tate module has
dimension six, already attained by the Frobenius field, as in the
[full image example](CM_NEWTON_SPLIT_FAILURE_WITH_FULL_RESIDUAL_IMAGE.md).
This field ramifies over \(p\) at the failed factor.
But \(13\mid N_{F/\mathbf Q}\Delta_{13}\) and
\(0<|N_{F/\mathbf Q}\Delta_{13}|\le(4\cdot13)^3<13\cdot127189\).
The first field is unramified above 127189. Geometric
endomorphisms specialize injectively, preserving \(F\), by extension
over good reduction and [Yu, Lemma 2.11](https://www.numdam.org/article/AIF_2003__53_7_2105_0.pdf).
Hence the geometric endomorphism algebra is exactly \(F\).
All endomorphisms are defined over \(F\), so
[Lombardo, Theorem 1.4](https://arxiv.org/pdf/1411.1703)
gives the common-determinant image at large auxiliary split primes,
as required.

## Termination and the arithmetic cost

Write the horizontal vector through \(\omega_i(2)\) as
\(u\omega_i+w\omega_i'\), and set \(v=w/L\).
In the coordinate \(t=z-2\), (1) gives
\[
 u'=-qv,\quad v'=-u/L,\quad u(0)=1,\quad v(0)=0,\quad
 Lu''=qu,\quad (Lv')'=qv .                                         \tag{3}
\]
Here zero denotes the center \(t=0\). The rational coefficients
\(u_n=[t^n]u\) satisfy
\[
 -2(j+1)(j+2)u_{j+2}
 =3j(j+1)u_{j+1}+(j+\alpha-1)(j-\alpha)u_j .                       \tag{4}
\]
In particular no consecutive pair vanishes in characteristic zero.
The two roots in the last factor are \(\alpha,1-\alpha\).

**Proposition (first block).** At a large split prime with a failure
of the chosen label, \(u\) through degree \(p-1\) reduces to a
polynomial of degree exactly \(k+1\), and \(w\) to one of degree
\(k+2\). For \(k+2\le n\le p-k\) with \(n+1<p\),
\[
                  \min(v_p(u_n),v_p(u_{n+1}))=1 .
\]
For \(p-k<n<p-1\) the lower bound one still holds.

**Proof.** The polynomial \(H=H_{r,p}\) satisfies \((LH')'=qH\)
by its coefficient recurrence. A zero at 2 must be simple by
ordinary-point recursion below degree \(p\). Hence for some
nonzero scalar \(c\), the solution \((u,v)=c(-LH',H)\) has
the specified initial values modulo \(p\). Uniqueness through
degree \(p-1\) gives the assertions about degrees. If both members
of the indicated pair vanished modulo \(p^2\), the recurrence
could be run backwards to make \(u_{k+2},u_{k+3}\) vanish modulo
\(p^2\). Indeed the only exceptional backward indices modulo \(p\)
are \(k+1,p-k\). At \(j=k+1\) the last multiplier in (4) has
valuation exactly one by (2), and \(u_{k+1}\) is a unit. This is
a contradiction. \(\square\)

For example at 127189 the first label has \(k=9084\). The checker
verifies the adjacent-pair equality all the way through index
\(p-1\) in this example. The proof below needs only divisibility.
For a tensor version take independent orders in \([n,n+2]\)
with the exact sum register, retaining the vector coordinates.
For \(k+3\le n\) and \(n+2<p\), the failed label supplies a
factor \(p\) throughout and the other labels are integral. The
same divisibility holds after summation. The interval deliberately
excludes the poles at degree \(p\).

**Lemma (support at the other primes).** Fix \(r=1\), hence
\(q=13/196\), and take \(n\) large. For \(2\sqrt{n+2}<p\le n+1\)
a denominator in \(u_m\), \(m=n,n+1\), costs at most one \(p\)
and is possible only if
\[
                m\bmod p\le k_1(p)+1 .                              \tag{5}
\]
At split primes with the first label failed it costs nothing.
All primes \(p\le2\sqrt{n+2}\) except 2 and 7 cost \(o(n)\)
in total positive log norm of the pair.

**Proof.** First take the whole de Rham crystal as in the
[horizontal bound at nonsplit places](CM_NEWTON_ADELIC_JET_COMPARISON.md).
For every \(p\nmid14\) the degree \(N\) denominator through that
degree in an integral frame costs at most
\(p^{\lfloor\log_p N\rfloor}\). Iterate the Frobenius identity
that many times, using Verschiebung for the inverse at zero and
integrality of the remaining terms below degree \(p\).
This bound works even when Frobenius permutes the labels.

Here is why passing to (3) adds at most a fixed local constant
at finitely many primes. Both \(\omega_i\) and
\(\nabla_{\partial_z}\omega_i\) are integral sections on the smooth
disk for \(p\nmid14\), using the explicit differentials on the
quotient and the integral Gauss–Manin connection. The horizontal
polarization pairing of these sections is \(c_i/L\), with fixed
\(c_i\in\mathbf Q^\times\), by (1), orthogonality of the summands
and the Wronskian. Pairing the transported section against each
of them therefore recovers its two coordinates with at most
a fixed cost at primes dividing \(c_i\). Also \(L(2)=-2\).
Summing these bounds for the small primes gives
\(O(\sqrt n\log n)\). At the large primes the bound applies
with one \(p\) through degree \(n+1+2p<p^2\) for \(n\) large.
For a split failed label the
[denominator staircase](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
gives integrality through this range, since the partial
Kodaira–Spencer coordinate is nonzero and the frame and initial
vector are good outside a fixed finite set. One may use an auxiliary
level extension here without changing the rational coefficients.

For the support assertion reduce \(pv\) modulo \(p\) in consecutive
blocks of \(p\) coefficients. The operator \(b\mapsto (Lb')'-qb\) preserves these blocks in
characteristic \(p\). It commutes with multiplication by \(t^p\)
and preserves polynomials of degree below \(p\). We have retained
enough extra coefficients for the last block as well. Each block
with its initial power \(t^{jp}\) removed thus solves the equation
as a polynomial. In the coordinate \(z\), coefficients \(b_j\)
satisfy
\[
      (j+1)^2 b_{j+1}=(j+\alpha)(j+1-\alpha)b_j .
\]
Through \(j=p-2\) this determines every coefficient and forces
termination at \(k_1(p)\). Since \(pu=-L(pv)'\), each block of
\(pu\) has support through \(k_1(p)+1\). This proves (5).
\(\square\)

## Proof of the density bound

Take the nonzero rational pair \((u_n,u_{n+1})\) and write
\(R_v=\max(|u_n|_v,|u_{n+1}|_v)\), with \(|p|_p=p^{-1}\).
We have \(0\le\sum_v\log R_v\) by using any nonzero coordinate.
At infinity Cauchy on every fixed radius less than one gives
\(\limsup n^{-1}\log R_\infty\le0\), since the nearest singularity
is \(z=1\). There is no base-change multiplier.

At 2 and 7 use \(b_j=j!u_j\). Then
\[
 -2 b_{j+2}=3j b_{j+1}+(j(j-1)+q)b_j.
\]
Induction gives \(v_2(b_j)\ge-3j/2,\ v_7(b_j)\ge-j\).
The factorial adds at most \(j\) and \(j/6\) to the respective
denominator exponents. Thus these places together cost at most
\((\tfrac52\log 2+\tfrac76\log 7)(n+1)\).

For nonsplit primes the two congruence pairs \(p\equiv\pm5\)
and \(p\equiv\pm3\bmod14\) give respectively
\(k_1(p)=3p/14+O(1)\) and \(5p/14+O(1)\), by inverting 14
modulo \(p\) in the two roots. Each pair has prime weight \(1/3\).
For a fixed \(j=\lfloor m/p\rfloor\ge1\), (5) restricts \(p\)
to
\[
        \frac{n-O(1)}{j+a}\le p\le\frac{n+1}{j},
        \qquad a=3/14\ \text{or}\ 5/14.
\]
This covers **both** coefficients at once. Sum first for
\(j\le J\) by the prime number theorem in arithmetic progressions.
The omitted union is contained in \(p\le(n+1)/J\), of weight
\(O(n/J)\). Taking the limit and then \(J\to\infty\) gives the
two series in \(C\). In particular one cannot discard the inert
rational primes by counting degree-one primes in \(F\).

At split primes \(p\le n+1\) the upper cost is
\(\theta_{\mathcal O_1}(n+1)+o(n)\), by the lemma. Above \(n+1\)
everything is integral. By (2) and the proposition, each split
failure for \(n+1<p\le14(n-3)\) gives \(\log R_p\le-\log p\).
Hence
\[
\begin{aligned}
 0\le\sum_v\log R_v
 &\le Cn+\theta_{\mathcal O_1}(n+1)
       -\big(\theta_{\mathcal S}-\theta_{\mathcal O_1}\big)
                    \big|_{n+1}^{14(n-3)}+o(n)\\
 &= Cn+\theta_{\mathcal O_1}(14(n-3))-\tfrac{13}3 n+o(n).
\end{aligned}
\]
The two occurrences of the unknown count at the lower endpoint
cancel. Taking \(n=\lfloor x/14\rfloor+3\) and bounding each
ordinary prime's weight by \(\log x\) proves the stated relative
lower density by the same prime number theorem.

The checker bounds \(C<4.2622\) by taking 1000 summands and
bounding each tail by \(a/1000\). For the logarithms it uses
64 terms of \(2\operatorname{arctanh}((x-1)/(x+1))\) and a
geometric upper bound for the rest. All comparisons are rational.

## Scope of the construction

The unequal exponents are essential to this numerical result.
For \(r=3,5\) the same pre-pole window reaches only \(14n/r+O(1)\).
Even the two bad-place upper costs already exceed the entire
available split mass \((14/r-1)n/3\) in this argument. Moreover
a failure at another label is compatible with the first one
being ordinary, as 13 illustrates. This construction establishes
neither density-one ordinarity nor a better lower constant for
the three-factor denominator ideal. It does not provide a map
from an arbitrary given real-cubic threefold to this family.
No disk continuation estimate or hypothesis on zeta zeros enters.

Run `python3 verify_cm_newton_fractional_termination.py`
in this directory. It computes the two reductions both from
multinomial coefficients on the cover and from the Hasse recurrence,
checks the long example modulo \(p^2\), tests nonsplit support on
exact rational coefficients through degree 400, and verifies the
constant. The finite support tests are separate from the proof for
all large primes.
