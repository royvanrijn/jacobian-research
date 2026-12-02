# Exact valuation test for two common roots

Fix two coefficient weight arrays \(a_{j,k}\in\mathbb Q\),
\(0\le k\le j\), for polynomials of degrees \(n,N\), with \(n,N\ge2\).
A lift of the arrays has every coefficient nonzero with the prescribed
valuation. The test below decides whether some lift has two distinct
common roots over \(\overline{\mathbb Q}_p\), with \(v(p)=1\). There is
a parallel test over the complex Puiseux field. In the ordinary
factorial application a common root forces two distinct common roots
because the even moment is strictly positive on the real axis. Thus
an empty lift menu is a coprimality certificate determined by the
coefficient valuations.

A common root valuation must be the negative of a shared lower
Newton slope. With no shared slope there is no common root in any
lift. With two distinct shared slopes there is always a lift with
two common roots. Use the
[two-face interpolation](MULTIVARIATE_TROPICAL_SYLVESTER_TERMINAL_FIFTEEN.md#two-obstructions-to-a-unique-minimum)
at prescribed roots of the two valuations. For the mixed-characteristic
case choose the already prescribed coefficients with generic unit
residues. Each normalized equation has at least one such coefficient
at the face minimum, so its right-hand side can be made a unit.
The residue field is infinite, allowing both finitely many
nonvanishing conditions at once. The only remaining case is one
shared root valuation \(s\).

## The two evaluation equations

Write
\[
  w_{j,k}=a_{j,k}+ks-\min_\ell(a_{j,\ell}+\ell s).
\]
Choose one element \(\varpi_s\) of valuation \(s\). Any two candidate
roots of valuation \(s\) can be taken to be \(\varpi_s,\varpi_s u\)
with \(u\ne1\) a unit. Indeed a further unit scaling of the variable
sends the first root to \(\varpi_s\) and preserves every coefficient
valuation. After fixing \(u\), the evaluation equations in each
degree have columns
\[
   \varpi_{w_{j,k}}\binom{1}{u^k}
\]
and require a kernel vector whose coordinates are all units.
Their rank is two since all indices are present and \(u\ne1\).

For any such rank-two array of columns over a valued field with
infinite residue field, the kernel contains a vector with every
coordinate a unit if and only if the intersection of all index
pairs attaining the least finite determinant valuation is empty.
To see this, a minimum pair generates the integral column
module by Cramer's rule. If one minimum pair avoids index \(k\),
write column \(k\) in its integral span to obtain an integral
relation with coefficient one at \(k\). Conversely, if column \(k\)
is an integral combination of the other columns, substituting
that combination into a minimum determinant involving \(k\)
shows that a minimum pair avoiding \(k\) exists. Otherwise all
terms of the resulting determinant sum have strictly larger
valuation. After obtaining an integral relation with a unit
coordinate at each position, take a linear combination with
coefficients in the valuation ring whose residues avoid the
finitely many resulting proper hyperplanes. This gives one
relation with every coordinate a unit.

This is the rank-two evaluation form of an initial-matroid test
for a tropical linear space. [Speyer, arXiv version, Propositions
2.3 and 4.2](https://arxiv.org/pdf/math/0410455) describes
tropicalization by the loop-free condition for the matroid of
minimum bases. Here the columns describe equations, and avoiding
an index in some minimum pair is the corresponding loop-free
condition for the dual matroid. The integral-basis argument
supplies the lift directly. For our evaluation equations the
weights of the determinant pairs are
\[
        w_{j,i}+w_{j,k}+v(u^{k-i}-1),\qquad i<k.               \tag{1}
\]
Both degrees test the same \(u\).

If both faces contain three or more supported indices, a generic
unit residue for \(u\) makes the pair of minimum evaluation weights
attainable by any two distinct face indices in each degree. The
intersection is empty in both degrees. If either face has width
one, the Newton polygon already excludes two roots at \(s\).
Otherwise it remains to test the case where at least one face
is binomial, with width \(d\). Reducing the evaluations on that
face gives \(\bar u^d=1\).

## The complete finite menu at \(p\)

Let \(r\) be the order of \(\bar u\). It is prime to \(p\) and must
divide every binomial face width. Write \(u=\zeta U\), where
\(\zeta\) is the Teichmüller lift of \(\bar u\) and \(U\equiv1\).
For \(r\nmid k-i\) the last term of (1) is zero. Otherwise the
term equals \(v_p(U^{p^h}-1)\) with \(h=v_p(k-i)\). Raising a
unit congruent to one to an exponent prime to \(p\) preserves the
valuation of its difference from one, by the geometric-sum
factorization.

Let \(B\) be the largest integer with \(p^B\le\max(n,N)\).
Choose a closest element \(\xi_*\in\mu_{p^B}\) to \(U\),
put \(D=v_p(U-\xi_*)\) and let \(p^b\) be the order of
\(\xi_*\). For \(\xi\in\mu_{p^B}\),
\[
        v_p(U-\xi)=\min(D,v_p(\xi_*-\xi)).
\]
When the two valuations on the right are equal, maximality of
\(D\) gives the upper bound for the left side, while the
ultrametric inequality gives the lower bound. For a primitive
\(p^c\)-th root of unity the valuation of its difference from
one is \(\rho_c=1/(p^{c-1}(p-1))\). The primitive roots all have
the same valuation because the geometric sum relating two
primitive powers is a unit. Their product of differences is
\(\Phi_{p^c}(1)=p\).

It follows by factoring \(U^{p^h}-1\) that
\[
 \chi_h(b,D)=v_p(U^{p^h}-1)=
 \begin{cases}
     p^h\min(D,\rho_b),& h<b,\\
     D+\displaystyle\sum_{c=1}^h\varphi(p^c)\min(D,\rho_c),&h\ge b .
 \end{cases}                                                  \tag{2}
\]
In the first case every \(\xi\in\mu_{p^h}\) has quotient of
order \(p^b\) with \(\xi_*\). In the second case the quotients
range over all of \(\mu_{p^h}\). This also gives the formula at
\(D=+\infty\).

Every \(0<D\in\mathbb Q\) is available for each \(b\in[0,B]\).
Fix \(\xi_*\) of order \(p^b\) and set
\(U=\xi_*+\varpi_D e\), with \(e\) a unit whose residue avoids
the finitely many equality cancellations against other roots
at distance of valuation \(D\). Then \(\xi_*\) is a closest
root with the required depth. For \(D=+\infty\) simply take
\(U=\xi_*\). Exclude \(r=1,b=0,D=+\infty\), which gives \(u=1\).
For every other menu choice the rank-two criterion with (1)
and (2) is necessary and sufficient for some lift with two
distinct common roots.

To decide existence with rational operations, group pairs in
(1) by whether \(r\mid k-i\) and, when it does, by \(h\).
Keep the minimum of \(w_{j,i}+w_{j,k}\) in each group and the
intersection of its minimizing index pairs. On the finitely
many depth intervals cut by the \(\rho_c\), the group minima
are affine. Their ordering can change only at intersections
of finitely many lines. Test the positive endpoints, one point
in each resulting open interval, and \(D=+\infty\) separately.
The intersection of the retained compulsory positions for the
tied minimum groups gives the required test in each degree.

Over the complex Puiseux field a binomial face requires \(r>1\).
Its reduction has only simple nonzero roots, so the two scaled
roots cannot have the same residue. At two unit roots with the same
residue the divided difference of the normalized polynomial would
reduce to its nonzero face derivative, contradicting its vanishing.
For \(r\nmid k-i\) the last
term in (1) is zero, while for \(r\mid k-i\) it is the common
depth \(D=v(u/\zeta-1)\) or \(+\infty\) when the quotient is
exactly \(\zeta\). This gives an analogous finite test. For a
binomial face and any \(r>1\) dividing its width, the allowed
depths are particularly simple. Let \(C\) be the least \(w_{j,k}\)
outside the class of the face endpoints modulo \(r\). The
on-class minimum is \(D\), achieved at the endpoint pair. The
off-class minimum is \(C\), achieved by joining an endpoint
to any smallest-weight off-class index. The test allows \(D=C\)
in all cases, and \(D>C\) precisely when at least two off-class
indices attain \(C\). No \(D<C\) works.

## Terminal-fifteen comparison

The [checker](verify_multivariate_valued_root_pairs.py) reuses the
[frozen 324 profiles](multivariate_tropical_sylvester_verification.json)
and their full profile-dependent coefficient prime supports.
The mixed-characteristic test adds 32 certificates at the
15,939 prime/profile tests that pass the old Newton even-degree
menu. Seven of the 32 are also outside the reach of all
\(28\times28\) tropical Sylvester minors at that prime. Nine
pass the first residual degree test, including five where both
the first residual and all tropical minors are inconclusive.
Three other tests admit a mixed-characteristic lift after the
complex Puiseux test excludes one. Thus the complex test cannot
replace the mixed-characteristic test in the coprimality argument.
The full [evidence](multivariate_valued_root_pairs_verification.json)
identifies the exact profile parameters and primes.

For a small control, weights \((0,3,0)\), \((0,1,0,2)\) have
no mixed-characteristic two-root lift at \(p=2\). If the two
common roots are scaled to \(1,u\), the quadratic gives
\(v_2(1+u)=3\). The cubic must be
\((z-1)(z-u)(b_0+b_1z)\) where \(v_2(b_0)=0\) and \(v_2(b_1)=2\).
Its linear coefficient \(u b_1-(1+u)b_0\) would have valuation
two instead of one. Changing the first weights to \((0,1,0)\)
permits the explicit pair \((z-1)(z-5)\),
\((z-1)(z-5)(1+4z)\).

## An infinite progression where all three earlier tests are inconclusive

Keep the core \((2,5),(7,3)\), and let
\(t=64+244853228919u\) for integers \(u\ge0\). Add \(t+1\)
increasing unit-gap rows with larger endpoint
\[
    \operatorname{round}(2000000(t+1)/428259)+1
\]
and \(t\) decreasing unit-gap rows with larger endpoint
\[
    \operatorname{round}(2000000t/571741)-1 .
\]
The added signed gap is one. The curvature and bias tend to
\(1/2,-71741/10^6\), respectively, with maximum relative gap
tending to zero. This is a Gaussian near-miss target of the
earlier experiment.

**Claim.** At \(p=2\) the mixed-characteristic lift test excludes
coprimality failure throughout the progression. The Newton and
first residual degree tests admit degree eight, and no
\(28\times28\) tropical Sylvester minor has a unique minimum.

At \(t=64\) the two larger heights are \(305,223\). The period
is the least common multiple of the two rounding denominators.
Both height increments are divisible by a higher power of 2
than any factor in their terminal-14 and terminal-15 ramps at
the start. Hence all ramp valuations are constant on the
progression and the constant-normalized coefficient valuations
are affine in \(t-64\). The checker verifies the exact affine
arrays by Legendre's formula. Every initial Newton edge remains
supporting because its margin at each other index has
nonnegative derivative in \(t\). No unmatched slopes become
equal, as their initial nonzero difference and slope derivative
have the same weak sign. The unique shared slope is \(-3/8\);
both faces have precisely the two supported indices \(3,11\).
Their first residues are \(1+x^8\), since all units at 2 reduce
to one. Width eight is even and is a multiple of the slope
denominator.

For this slope \(r=1\), since both binomial widths are eight.
Use group number \(h=v_2(k-i)\) in (1). The minima of
\(w_{j,i}+w_{j,k}\) in the two degrees satisfy
\[
\begin{array}{c|rrrr}
   &h=0&h=1&h=2&h=3\\ \hline
   14 &\ge1017/8 &\ge251/4 &5/2 &0\\
   15 &37/8 &\ge263/4 &3/2 &0 .
\end{array}
\]
At the displayed fixed minima each group has a compulsory
index, namely \(7\) for group 2 in both degrees, \(2\) for
group 0 in degree 15, and both endpoints for group 3.
These facts follow from the initial minimum pairs and the
nonnegative derivatives of their weight sums. At each fixed
minimum at least one minimizing pair has derivative zero, and
any surviving minimizing pair was already minimal at the start.

For \(b=3\), the values \(\chi_0,\chi_1,\chi_2\) are at most
\(1/4,1/2,1\), respectively. Groups 0 and 1 therefore cannot
minimize against group 2. Each degree would require a tie between
groups 2 and 3. This forces two different values, \(5/2\) and
\(3/2\), for \(\chi_3-\chi_2\). Infinite \(D\) also fails
because then group 2 is the only minimum. For \(b<3\) and
finite \(D\), equation (2) gives
\(\chi_3-\chi_2=4\min(D,1/4)\le1\), so group 2 cannot minimize.
The group-1 weight in degree 15 exceeds the group-0 weight
because its intercept is larger and \(\chi_1\ge\chi_0\).
The only possible tie in degree 15 would require
\(\chi_3-\chi_0=37/8\). The two degree-14 intercepts for groups
0 and 1 exceed \(37/8\), so group 3 is the unique minimum
group there. At infinite \(D\) with \(0<b<3\), groups 2 and 3
have infinite weight while group 0 uniquely minimizes in
degree 15. The remaining \(b=0,D=+\infty\) would give \(u=1\)
and is excluded. Thus no shared pair is possible.

For the tropical statement the checker recomputes all 841
delete-row/delete-column minimum assignments at \(t=64\)
and on one auxiliary integral array. Write a permutation cost
as \(A+(t-64)B\) with integral \(A,B\). On the auxiliary array
take \(t-64\) strictly larger than the largest possible
difference of two intercepts \(A\). The comparison of all
permutations then depends only on lexicographic order of
\((B,A)\) and stays the same for every larger \(t\). The
finite comparison finds all minors tied both initially and
on the auxiliary array. The progression's first positive
step is larger than this lexicographic threshold. The test
thus covers every term of the stated progression.

## Reproduction and scope

Run with Python 3.12.3 and the standard library from the
repository root.

~~~sh
python3 research/factorial/image-rigidity/verify_multivariate_valued_root_pairs.py
~~~

The calculation decides the existence of lifts with two
distinct common roots for arbitrary coefficients of the
specified valuations. A surviving lift need not have the
actual factorial unit coefficients, or a common rational
factor of positive even degree. Exact coprimality follows
when the lift menu is empty. General adaptive-prime coverage
remains open.
