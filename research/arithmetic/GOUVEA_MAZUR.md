# Optimal Gouvêa–Mazur stability at two

Write \(S(k)\) for the multiset of slopes of \(U_2\) on
\(S_k(\Gamma_0(2))\) with trivial character. Use \(v=v_2\), \(v(2)=1\),
and algebraic multiplicities. We take even weights \(k\ge4\).
Agreement through \(h\) includes equality at \(h\).

**Theorem GM1 (Classical stability and the exact threshold).**
For integers \(m\ge0\), if \(k\equiv k'\pmod{2^m}\) and
\(k,k'\ge h+2\), the two multisets agree through every \(0\le h\le m\).
More precisely, under the same congruence and weight condition they
agree through any \(0\le h<B(m)\). At \(h=B(m)\) there are exceptions
with both weights arbitrarily large. The first values are

| \(m\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(B(m)\) | 3 | 3 | 4 | 5 | 8 | 9 | 11 | 15 | 16 | 17 | 21 | 23 | 30 |

Here is the formula for \(m\ge5\). Put \(p=m-2,\ M=2^p\). For
\(r\ge1,\ q\in\{1,2,3\},\ 0\le j<r/2\), set \(n=r-2j,\ x=q-1+3j\)
and write \(\sigma\) for the binary digit sum. Define
\[
 E_j=2n+1+\sigma(x)+\sigma(n)+\sigma(n-1)-\sigma(3n+x),
 \qquad
 L(r,q)=\max_{1\le l\le\lceil r/2\rceil}
                 \frac1l\sum_{j=0}^{l-1} E_j.                  \tag{1}
\]
Then
\[
 B(m)=\min_{\substack{1\le r\le p,\ q=1,2,3\
                   3r+2q-2\le M,\ L(r,q)>p}}
        \big(6r+4q-4+p-L(r,q)\big).                           \tag{2}
\]
Any minimizing pair gives witnesses. Put \(t=3r+2q-2\) and take
\[
 k=4(t+Mu)+2,\qquad k'=4(t+2Mu')+2                            \tag{3}
\]
for arbitrary positive odd \(u,u'\). Their difference has valuation
exactly \(m\).

**Theorem GM2 (Sharp linear and logarithmic terms).**
For \(m\ge5\),
\[
 3m-4-3\lfloor\log_2 m\rfloor\ \le B(m)\le 3m-2.
 \tag{4}
\]
In particular the inclusive range \(3m-5-3\lfloor\log_2 m\rfloor\)
is valid, and
\[
 \lim_{m\to\infty}\frac{B(m)}m=3,\qquad
 \limsup_{m\to\infty}\frac{3m-B(m)}{\log_2 m}=3 .
 \tag{5}
\]
For \(N\ge2,\ r=2^N-1,\ m=2r+N+1\) the first failure is exactly
\(6r-1\). These mergers force a logarithmic loss. The
[QF3 mergers](BUZZARD_FIELDS.md#an-iterated-merger) give a separate
family attaining the leading constant in both weight classes (GM3).

## Scope and comparison

The conventional range follows even with the smaller weight cutoff
in [Buzzard, p. 3 and Question 4.11](https://www.numdam.org/article/AST_2005__298__1_0.pdf#page=15).
He reports a conditional argument at two from his recursive conjecture.
Here the input is the repository's [classical polygon BC1](BUZZARD_CALEGARI.md)
and [its consequences BC2 and BC4](BUZZARD_SLOPES.md). No identification
with Buzzard's recursion is needed. The weight condition also covers
the \(2h+2\) formulation in [Buzzard–Calegari, §1 and Theorem 2.1](https://www.numdam.org/item/10.1016/j.crma.2004.03.016.pdf),
whose counterexample uses \(p=59\), weights 16 and 3438.

[Ren, v2, Theorems 1.3 and 2.3](https://arxiv.org/pdf/2206.11577)
compares localized multiplicities at \(m-4\) and ghost multisets up to
\(m-4\). [Liu–Truong–Xiao–Zhao, v4, Theorems 1.19 and 8.10](https://arxiv.org/pdf/2302.07697)
give the corresponding sequence comparison for \(m\ge4\), weights
at least \(m-2\) and weight difference divisible by \(p^m\) in their
specified components. The modular statements require \(p\ge11\),
absolute irreducibility and genericity on inertia. Their strategy
of controlling weight-dependent polygons motivates the comparison.
Here all arguments after BC1–BC4 are elementary. No other tame level,
prime, equivalence of recipes or priority claim is intended.

## A polygon that includes both old slopes

The reason for the factor three is that an interval of span \(r\)
can still move at depth about \(2r\), and its lowest possible center
is \(6r\). To make this precise we must bound the **first** slope of
the entire interval. Previous mergers can change that slope.

Write \(k=4K+2e,\ e\in\{0,1\}\). For every positive integer \(t\) put
\[
 d_t=\lfloor(t-e)/3\rfloor,\quad a_t=d_t+1,\quad b_t=t-a_t,
 \quad c_t=2t-1+e,\quad T_t(i)=\max(0,\min(i-d_t,b_t-i)).
\]
For integer center \(K\) and depth \(s\ge1\) take the partial sums
\(P_s(i)\), starting at zero, of [BC1 (11)](BUZZARD_CALEGARI.md#refining-the-weight-disc).
With \(f_i=\lfloor(i-1+e)/2\rfloor\), their increments are
\[
 \lambda_i=4i-1+e-f_i+
 \sum_{u=2i+1}^{3i+e-1}v_s(K-u)
 -\sum_{u=\lfloor(3i-e)/2\rfloor+1}^{2i-1}v_s(K-u),
 \qquad v_s(z)=\min(s,v(z)).
 \tag{6}
\]
The coefficient of \(v_s(K-t)\) in \(P_s(i)\) is precisely \(T_t(i)\),
by differencing the two linear sides. Thus heights can only rise.
Let \(P_\infty\) be their pointwise limit, allowing \(+\infty\).
All sums at a fixed index involve finitely many offsets. The base
increments are at least \(3i\), so the heights grow at least quadratically.

We show that the lower hull of \(P_\infty\) for \(K\ge1\) has exactly
\(S(k)\) below \(w=k-1\). This will allow a comparison even when an
old slope above the central group lies in the requested range.

* Through \(d_K\) the increments are the classical ones of BC1.
  Their grouped slopes are the level-one \(T_2\)-slopes, all below
  \(c_K\) by BC2. An empty list requires no assertion.
* From \(d_K\) to \(b_K\) the chord has slope \(c_K\) if nonempty.
  Indeed, for \(a_K\le i<K/2\), the increments at \(i,K-i\) sum
  to \(2c_K\) at sufficiently large finite depth by BC1 (10)–(11).
  Only the zero and pole at \(K\) still vary. A middle singleton
  has valuation \(c_K\) by BC1 (9). All strictly interior heights
  tend to infinity by \(T_K\).
* For \(j\ge K-d_K\), the two sums in (6) use offsets above \(K\).
  The factorial ratio contributing to them is
  \[
   \frac{(3j+e-1-K)!\,\lfloor(3j-e-2K)/2\rfloor!}
        {(2j-K)!\,(2j-1-K)!}.
  \]
  Using \(v(l!)=l-\sigma(l)\) gives
  \[
   \lambda_j=4j+e+\sigma(2j-K)+\sigma(2j-1-K)
       -\sigma(3j-e-2K)-\sigma(3j+e-1-K).                    \tag{7}
  \]
  Here \(\sigma(\lfloor y/2\rfloor)=\sigma(y)-(y\bmod2)\).
  Substitution at \(j=K-i,\ 1\le i\le d_K\), gives
  \(w-\lambda_i\) by [BC2 (20)](BUZZARD_SLOPES.md#from-factorials-to-digit-sums).
  Reversing and subtracting from \(w\) preserves the hull grouping
  with the slopes reflected, since a final part of a block has mean
  at most the block mean. These slopes are strictly between \(c_K\)
  and \(w\), using positivity from the base heights.
* Equation (7) gives \(\lambda_K=w\). For \(l\ge1\) it gives
  \(\lambda_{K+l}=w+\lambda_l(-K,1-e)\), since the same factorial
  calculation applies at negative center \(-K\). All partial sums
  of the added increments are strictly positive by the base bound
  and the nonnegative \(T_t\). Thus no later point lowers this hull.

The concatenation is convex, and [BC4 (26)](BUZZARD_SLOPES.md#the-full-level-two-spectrum)
identifies its first \(K-1\) slopes. For \(4\le k<12\) the same
basis and dimension argument in BC4 gives \(K-1\) cusp forms in a
basis, level one is empty, and the trace gives only the central group.
This proves the assertion without a classicality or Fredholm comparison.
In particular \(k\ge h+2\) suffices. For the full holomorphic
space in these weights the same conclusions hold, since the Eisenstein
slopes \(0,w\) of BC4 add only one zero in this range.

## What can change after the common digits?

Suppose \(m\ge5\). Both weights have the same \(e\), and their
\(K\)'s agree modulo \(M=2^p\). Let \(1\le t\le M\) be the common
representative, \(u_0=t+M\) and \(D=d_{u_0}\). Both polygons start
from the same \(P_p\). Up to \(D\) the only possible further change is
\[
             P_\infty(i)=P_p(i)+(v(K-t)-p)T_t(i),\quad i\le D, \tag{8}
\]
where a zero coefficient of an infinite valuation contributes zero.
Indeed the next possible offset \(u_0\) has \(d_{u_0}=D\).
Also \(b_t\le D\). To see this put \(a=a_t,\ b=b_t,\ q=3a+e-t\),
so \(1\le q\le3\). Then \(3b+e=2t-q+2e\le t+M\), since the
only possible exception \(t=M,\ q=e=1\) would give \(3\mid M\).

The cut after \(D\) is a vertex of the common hull, by the protected
classical cut of [BC1](BUZZARD_CALEGARI.md#returning-to-the-classical-space)
with center \(u_0\) at depth \(p\). Its height is unchanged in (8).
A supporting line through a fixed contact survives raising any other
heights. In particular both strict cuts and lower bounds on the
following slope at such a cut persist.

**The tail.** The negative interval of (6) has length \(f_i\).
At level \(z\le p\) it costs at most \(f_i/2^z+1\), hence
\(\lambda_i\ge3i-p\). For \(i>D\) this gives at least \(M+1-p\),
strictly greater than \(3p+4\) for \(p\ge5\), and at least 13 for
\(p=4\). For \(p=3\) the bound is at least 9 for \(i\ge4\).
The only smaller possible index is \(i=3,e=1\), where (6) gives
at least \(11+1-3=9\). The same bounds apply to every tail slope
by the cut at \(D\) and the supporting line observation.

**The moving interval.** If \(r=b-a\le0\), the tent \(T_t\) vanishes.
Otherwise
\[
 a=r+q-e,\qquad t=3r+2q-2e,\qquad c_t=6r+4q-3e-1 .
\]
At depth \(p\), \([a,b]\) is a union of whole blocks. Indeed take
center \(t\) for the next step of BC1, from \(p\) to \(p+1\).
Its interval is precisely \([a,b]\), since \(Q_a(t)=[q,q+3r)\)
contains no multiple of \(2M\), and extending to the left when
possible introduces zero. BC1 (13)–(14b) gives both boundary cuts
already at the beginning of that step. They are unchanged in (8).

For indices \(a\le i\le b\), all offsets of (6) other than \(t\)
have distance strictly less than \(M\) from \(t\), by \(3b+e\le t+M\)
and positivity of the offsets. Thus at depth \(p\) the valuation of
every other factor is already final at center \(t\).
BC1 (7), (9)–(10) give the increments in reflected pairs
\[
 \lambda_{a+j}=c_t+p-E_j,\qquad
 \lambda_{b-j}=c_t-p+E_j,\qquad 0\le j<r/2,                   \tag{9}
\]
with middle increment \(c_t\) if present. In fact the valuation
in BC1 (7) is
\[
 n+v((3n+x)!)-v(x!)-v(n!)-v((n-1)!),
\]
which is (1). In (8) replace \(p\) in (9) by \(s=v(K-t)\) for
finite \(s\). The infinite case retains just the endpoint chord.

The first slope is the least prefix average. After subtracting
\(c_t\), complementary prefix lengths have identical sums by
reflection. A negative sum gives a smaller average at the shorter
length, and the total is zero. Hence the first slope is exactly
\[
                    c_t-\max(0,L(r,q)-s).                     \tag{10}
\]
Both endpoint heights are fixed by (8), so the remaining parts of the
polygon through \(D\) stay unchanged. If \(L\le p\) the whole interval is already straight and stays so.
If \(L>p\), the first slope at \(s=p\) is lost for **every** \(s>p\).
Earlier slopes agree and are strictly smaller by the left cut.
Also \(L\) is then integral. Take \(K=u_0\) at depth infinity.
Equation (8) preserves the polygon through \(D=d_K\), so (10)
at \(s=p\) is an integral classical slope by BC1.

For example \(r=9,\ q=1\) gives \(E_0=18,\ E_1=20,\ L=19\).
The first pivot alone would incorrectly predict stability at depth 18.

## The minimum and the conventional range

First allow all \(r\) with \(t\le M\) in (2). For each \(r,q\),
the choice \(e=1\) gives the smaller \(c_t\) and is available whenever
\(e=0\) is. Thus (10) gives that minimum as the earliest possible
change before the tail. It is attained by (3), taking \(s=p,p+1\).
The weights there exceed the needed cutoff by the bounds below.

For every \(r,q\), \(E_0\ge2r\). The product of \(3r\) consecutive
positive integers is divisible by \((3r)!\), which is divisible by
\((2r)!\,r!\), and \(v((2r)!)=r+v(r!)\). Taking
\(r=\lfloor p/2\rfloor+1,\ q=1\) gives \(3r\le M\), \(L>p\) and
cost at most \(4r+p\le3p+4\). For \(p=3,4\), use respectively
\((1,2)\) with \(L=4\) and \((2,1)\) with \(L=5\), giving 9 and 11.
Thus the tail never lowers the minimum, even in the tie at \(p=3\).

For a quick lower estimate, \(\sigma(x)\le 2j+\sigma(q-1)\) and
\(\sigma(n)+\sigma(n-1)\le n\) for \(n\ge1\). For the latter, pair
\(2d,2d-1\) or \(2d+1,2d\) and use \(\sigma(d)\le d\).
Equation (1) gives \(E_j\le3r+\sigma(q-1)\) since \(3n+x>0\).
Every cost is therefore at least \(3r+p\). This removes \(r>p\)
and gives \(B(m)\ge p+3=m+1\). This proves the conventional range
and (2) for \(m\ge5\).

For smaller depths, compare each weight to \(4(t+8)+2e\) with
\(1\le t\le8,\ t\equiv K\bmod8\). The result at \(m=5\) applies
through 8, since (1)–(2) give \(B(5)=9\). The following are the
lists through 8 at those representatives, truncated through \(h\)
when the original weight requires it.

| \(e\backslash t\) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| 0 | 3 | 3,7 | 3,8 | 3,7 | 3 | 3,7 | 3,8 | 3,7 |
| 1 | 5,8 | 4 | 6,6 | 4,8 | 5 | 4 | 6,6 | 4,8 |

These entries follow by (6) through \(d_{t+8}\le5\) and BC4.
For instance \(e=1,t=3\) gives increments \(7,5,13\).
At \(m=0,1\) the rows first differ at 3. At \(m=2\) fix the row,
at 3 fix also the parity of \(t\), and at 4 fix \(t\bmod4\).
The first differences are respectively 4, 5 and 8. The residue
classes can be lifted arbitrarily high by the \(m=5\) result.
This finishes GM1. \(\square\)

## A sharp prefix bound

Put \(h_r=1+\lfloor\log_2 r\rfloor,\ \delta=\sigma(q-1)\).
We claim
\[
                        L(r,q)\le2r+h_r+\delta.                \tag{11}
\]
Individual interior \(E_j\)'s can be larger. Set \(H=2^{h_r}\),
\(A=H-1-r\). The complements of \(n,n-1\) in \(h_r\) bits are
\(A+2j,A+2j+1\). Also
\[
 (3n+x)+(3(A+j)+3-q)=3H-1 .
\]
The low \(h_r\) bits are complementary and the high parts sum to
two. Hence the two digit sums add to at least \(h_r+1\).
Substitution in (1), with \(\sigma(x)\le 2j+\delta\), gives
\[
 E_j\le 2r+h_r+\delta-2j
 +\sigma(3(A+j)+3-q)-\sigma(A+2j)-\sigma(A+2j+1).
\]
On a prefix of length \(l\) the subtracted terms use \(2l\)
consecutive arguments. Pair the two halves. By
[BC2 (23)](BUZZARD_SLOPES.md#pairing-the-two-halves-of-a-suffix)
with \(N=A+j,\ m=l,\ c=3-q\), the last three terms sum over
the prefix to at most \(l\lceil\log_2 l\rceil\).
The average loss from \(-2j\) is \(l-1\), proving (11).

Now a candidate in (2) requires \(p+1\le L\le2r+h_r+\delta\).
Its cost is at least \(4r+p+4(q-1)-h_r-\delta\).
If \(2r\le p\), this is at least \(3p+2-3h_r\), since
\(4(q-1)\ge3\delta\), and \(h_r\le\lfloor\log_2 m\rfloor\).
If \(2r>p\), use \(2r\ge p+1,\ r\le p\) to obtain at least
\(3p+2-(1+\lfloor\log_2 m\rfloor)\). Both give (4).

Take \(r=2^N-1,\ N\ge2,\ q=1\). Then
\(\sigma(r)=N,\ \sigma(r-1)=N-1,\ \sigma(3r)=N\), by
\(3r=2^{N+1}+(2^N-3)\). Thus \(E_0=2r+N\), attaining (11).
Set \(p=2r+N-1\). No smaller span can qualify even with \(\delta=1\).
At this or a larger span \(R\) the cost is at least
\(4R+p-h_R\), strictly increasing in \(R\).
The choice \(r,1\) gives exactly \(6r-1\) and realizes the minimum.
Here \(3m-B(m)=3N+4\) and \(m=2^{N+1}+N-1\), proving (5).
For example \(r=3,m=9\) gives weights 550 and 1062 with first
difference 17, just before the merger at 18. \(\square\)

## The QF3 pairs

**Proposition GM3 (One digit before the QF3 merger).**
Let \(r_1=1,\ r_{i+1}=r_i+2^{2r_i}\), and take \(r=r_i\).
For \(e=0,1,\ t=3r+2-2e,\ p=2r-1\), compare
\[
         4(t+2^p u)+2e,\qquad 4(t+2^{p+1}u')+2e
\]
with positive odd \(u,u'\). Their weight difference has valuation
\(m=2r+1\) and their first slope discrepancy is \(6r+2-3e\).

*Proof.* For \(r\ge5\), \(t\le 2^p\). By
[QF3 (6)–(7) and the geometry proof](BUZZARD_FIELDS.md#geometry-with-translated-indices),
\(E_0=2r\) for \(q=1\) and the whole interval at depth \(2r\)
is one block. By (10) this says \(L(r,1)=2r\).
The first weight therefore has first interval slope \(c_t-1\)
and the second has \(r+1\) copies of \(c_t\). All earlier slopes
agree. The first slope in the interval has multiplicity
\(r_{i-1}+1\) at the first weight, since the leftmost block in
QF3 (6) persists from depth \(2r_{i-1}\) until the last merger.
For \(r=1\) the small table gives the same first differences
8 and 5, each simple at the first weight. The QF3 pairs establish
sharpness of the leading constant on their own. They need not
minimize (2), as \(r=5,e=1\) gives first difference 29 at \(m=11\)
while \(B(11)=23\). \(\square\)

## Exact controls and review

Run [the finite controls](check_gouvea_mazur.gp) from the repository root
with PARI/GP 2.15.4.

~~~sh
gp -q -f -s 512M < research/arithmetic/check_gouvea_mazur.gp
~~~

The internal run passed the following checks using exact arithmetic.

* Compare (7), the old reflection and the shift by \(w\) against (6)
  for \(1\le K\le64\), both \(e\), \(K-d_K\le j\le K+16\).
* Test (11) for \(1\le r\le128\) and all three \(q\), including
  the failure of the first-pivot shortcut at \(r=9\).
  For \(5\le m\le66\) compare (10) with the least prefix average of
  the classical increments BC2 (20) for every candidate in (2) at
  the two depths in (3) with \(u=u'=1\). Also check both weight
  classes of the QF3 pairs with \(r=5,1029\), including the lengths
  of their first segments. These are local interval computations.
* Compute the full level-two cusp characteristic polynomials for
  all 63 even weights from 4 through 128 with PARI's Hecke matrices.
  Check the small table through \(\min(8,k-2)\) and compare all
  distinct pairs through \(\min(B(v(k-k'))-1,k-2,k'-2)\).
* Compute the level-one \(T_2\) matrices at 550 and 1062 from the
  triangular Fourier basis of BC1 through order \(2d_K\), without
  using its polygon prediction. The first seven slopes are respectively
  \(5,8,17,18,18,19,29\) and \(5,8,18,18,18,18,29\).
  The old quadratic gives these same low slopes at level two.

These checks are finite. The unrestricted conclusions use the written
proofs, including the internal BC1 argument. External review remains
open, particularly for the boundary cuts in BC1, the transfer at the
classical weight, and the prefix bound. No independent replay or
formal verification is claimed.
