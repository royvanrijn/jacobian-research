# Five squares and an independent divisibility test at eleven

On the integer sphere of radius \(p\), count the points at which
\(z_1+z_2\) is congruent to \(\pm p\) modulo 11. Count separately
those at which it is congruent to \(\pm2p\) or \(\pm3p\). These
two counts test a necessary condition for a zero of \(\tau(p)\).
On the part with all coordinates nonzero they test precisely the
residual equality of [K3](LEHMER_E8_EXCEPTIONAL.md#a-sum-with-five-nonzero-coordinates)
modulo 11, once the exceptional term is supplied.

The test has independent variation even after fixing that term and
the earlier branch and angular measurements to arbitrarily high
**fixed** precisions as specified in F4. The prime sieve at 11 is
classical. The geometry here gives the counts, the cost of the
second digit and a way to separate the interior from the boundary.
No fixed precision settles Lehmer nonvanishing.

## Restoring the coordinate hyperplanes

Put \(Q(z)=\sum z_i^2,\ F(z)=\sum z_i^4,\ H=7F-3Q^2\) in five
variables. The Laplacians of \(F,Q^2\) are \(12Q,28Q\), so \(H\)
is harmonic. Use ordered, signed points including zeros, and put
\[
 X(m)=\{z\in\mathbb Z^5:Q(z)=m\},\qquad
 A(m)=\frac1{40}\sum_{X(m)} H(z).
\]
There are ten unit vectors of value four, so \(A(1)=1\).

**Proposition F1 (Full lift and boundary).**
For all positive integers \(n\),
\[
 \tau(n)=\sum_{\substack{d\mid n\\d\ {\rm odd}}}d^5 A((n/d)^2).
 \qquad\text{In particular}\qquad
 \boxed{A(p^2)=\tau(p)-p^5}\quad(p\text{ an odd prime}).          \tag{1}
\]
For \(p\equiv-1\bmod24\) prime let \(Z_p\subset X(p^2)\) denote
the points with no zero coordinates. With \(E\) the full exceptional
sum of [K1](LEHMER_E8_EXCEPTIONAL.md#an-exact-evaluation-including-intersections),
\[
 \frac1{40p^4}\sum_{X(p^2)\setminus Z_p} H(z)=1+\frac E{144}.
                                                                    \tag{2}
\]
The term 1 comes from the ten points on the axes. All other boundary
points together supply the second term, counting each point once.

### Why the lift is the discriminant form

Write \(q=e^{2\pi i w}\), \(\theta=\sum_{l\in\mathbb Z}q^{l^2}\).
Use the normalized weight-six form \(a=\sum_{m\ge1}a_mq^m\) of K1,
whose proof after (5) gives the one-dimensional space
\(S_6(\Gamma_0(4))\). In four coordinates its polynomial is
\((F-Q^2/2)/4\). Omitting the \(i\)-th coordinate and summing
the five *undivided* polynomials gives
\(4F-(3Q^2+F)/2=H/2\). Hence
\[
                  \sum_{m\ge1} A(m)q^m=\theta a.                 \tag{3}
\]
This is a weight-\(13/2\) cusp form with principal character
modulo four. Indeed the theta multiplier has order dividing four on
\(\Gamma_0(4)\), so its first and thirteenth powers agree, and
\(a\) vanishes at all cusps.

In [Purkait, Theorem 2 and (2), p. 4](https://arxiv.org/pdf/1205.7086#page=4)
the parameters are \(k=13,\lambda=6,N=4,t=1\). The character
\(\psi_1\) is one on odd integers and zero on even ones. The lift
is in \(S_{12}(\Gamma_0(2))\). Its first two coefficients are
\(1,-24\), since \(X(4)\) has ten axis points of value 64 and
80 points of value \(-20\). Thus it is \(\Delta\) by the
[weight-twelve cusp order bound following E3](LEHMER_E8_INCIDENCES.md#what-the-design-would-require).
This uses no eigenform hypothesis on (3). The plus-space
example of [Borcherds, §11, p. 21](https://math.berkeley.edu/~reb/papers/cdm/cdm.pdf#page=21)
has coefficient \(-56\) at four and uses **all** divisors.
Here \(A(2)=2\), so the plus-space support condition fails.

There is also a direct proof of (1) without the general lifting
theorem. The change \(w\mapsto 2w\) conjugates \(\Gamma_0(4)\)
to \(\Gamma(2)\), as seen by doubling the upper right entry and
halving the lower left. Each cusp of the latter has width two,
by normality and the width at infinity. Thus \(\Delta(2w)\) has
order two at each of the three cusps in the local parameters.
The difference \(a^2-\Delta(2w)\) has orders at least \(3,2,2\)
since both leading coefficients at infinity are one. This exceeds
the level-four weight-twelve budget six by the coset product argument
of K1. Consequently \(a^2=\Delta(2w)\), so the unique square
root starting with \(q\) is \(q\prod_{j\ge1}(1-q^{2j})^{12}\).
In particular \(a\) has only odd indices.

For odd positive \(r,s\), the Hecke formula gives
\[
 a_ra_s=\sum_{d\mid(r,s)}d^5a_{rs/d^2}.
\]
Indeed the upper triangular representatives of determinant \(r\)
have diagonal \(d,r/d\) and upper right entry modulo \(r/d\).
The integral matrices of this determinant with lower left entry
divisible by four are stable under the level group on both sides.
Row reduction to the representatives uses a bottom row
\((-c/g,a'/g)\) for first column \((a',c)^t\) of gcd \(g\mid r\).
Use the slash with factor \(\det(M)^3(cw+d)^{-6}\) for bottom
row \((c,d)\). Thus the sum of weight-six slashes times \(r^2\) preserves the
cusp space. Summing over the upper right entries kills indices
not divisible by \(r/d\) and gives the displayed right side at
index \(s\). The eigenvalue is \(a_r\) by the first coefficient.
Now sum over \(r+s=2n\) to get \(\tau(n)\). For fixed \(d\) write
\(r/d=n/d-l,\ s/d=n/d+l\). The inner sum is exactly (3) at
\((n/d)^2\), since terms with even index vanish and \(a_0=0\).
This proves (1), including even \(n\).

By (10) of K3, \(R_{-1}=(9/5)\sum_{Z_p}H(z/p)\). Using (7) of
[K2](LEHMER_E8_EXCEPTIONAL.md#cancellation-on-the-remaining-blocks)
and subtracting from (1) gives (2). In particular the restored
strata have a specified value independent of the unknown interior
sum.

We also use \(|X(p^2)|=10(p^3-p+1)\) for odd primes. To see it,
apply the slice counts in [K3](LEHMER_E8_EXCEPTIONAL.md#counting-the-fibres)
for \(0<|l|<p\), allowing zeros in the other four coordinates.
Only the counts are needed. Jacobi's four-square formula and
coprimality of the odd parts of \(p\pm l\) give the factor 24
for every odd prime, with no restriction on \(-1\) modulo \(p\).
From the \(240(1+p^3)\) points of the
[glued shell](LEHMER_E8_INCIDENCES.md#the-two-residue-types)
remove \(48(p+1)\) at the ends and \(192(p+1)^2\) in the middle.
Divide by 24 and restore two endpoints and \(8(1+p+p^2)\) middle
points on the five-square side, giving the count.

## Two parallel families of slices

For an odd prime \(p\ne11\) let \(Y=X(p^2)\), or take \(Y=Z_p\)
when \(p\equiv-1\bmod24\). Set
\[
 B_Y=\begin{cases}
 p & (Y=X(p^2)),\\
 p+1+E/144 &(Y=Z_p),
 \end{cases}\qquad
 \frac{\tau(p)}{p^4}=B_Y+\frac1{40}\sum_{z\in Y}H(z/p).           \tag{4}
\]
All denominators are units at 11. Write \(N=|Y|\) and count
\(t=(z_1+z_2)/p\) on \(Y\) in the indicated residue ring.

**Theorem F2 (Unweighted tests).**
Let \(U\) count \(t\in\{\pm1\}\) and \(V\) count
\(t\in\{\pm2,\pm3\}\) modulo 11. Then
\[
 \boxed{\quad \tau(p)/p^4\equiv B_Y+2U-V-3N/20\pmod{11}.\quad}  \tag{5}
\]
For the next digit put \(w=(1,12,23,3,33,55)\). For each \(t\)
modulo 121 take the least integer mask \(0\le m<64\) such that
\[
                 \sum_{j=0}^5 w_j\,{\rm bit}_j(m)
                      \equiv t^4+t^2+3\pmod{121},
\]
where bit zero is the units bit. Such a mask always exists.
Let \(L_j\) count the points where bit \(j\) is set. Then
\[
 40\tau(p)/p^4\equiv40B_Y+70\sum_{j=0}^5 w_j L_j-262N
                                                   \pmod{121}.    \tag{6}
\]
These are six possibly overlapping unweighted counts, with the
sets defined once for all primes.

For \(x=z/p\), form the twenty values \(s=x_i\pm x_j\), \(i<j\),
including multiplicities. Denote the sum of a function on them
by \(Df(x)\). Write \(S_j=D(t^j)\) and \(G=\sum x_i^6\).
Expanding on \(Q=1\) gives
\[
 S_0=20,\quad S_2=8,\quad S_4=2F+6,\quad S_6=30F-22G.            \tag{7}
\]
In particular the sixth moment loses its independent term modulo
11. The function \(f(t)=2t^2+7t^4+6t^6\) has values
\(0,4,-2,-2,0,0\) at \(0,\pm1,\ldots,\pm5\) respectively
modulo 11. By (7), \(Df=H+6\) there. Signed permutations preserve
\(Y\), so each direction has the same total as the marked one.
Summing gives \(40(2U-V)=\sum_Y H(z/p)+6N\) modulo 11.

For (6), \(D(t^4+t^2+3)=2F+74\), so multiplying by \(7/2\)
and subtracting 262 gives \(H\). To check the masks, the image of
\(t^4+t^2+3\) consists of all lifts of \(1,4,5\bmod11\)
and the two values \(3,33\) modulo 121. Equivalently one can
check the inclusion directly by the following finite calculation
(the sets have sizes 35 and at most 64).
~~~python
sums = {0}
for w in (1, 12, 23, 3, 33, 55):
    sums |= {(s+w) % 121 for s in sums}
assert {(t**4+t*t+3) % 121 for t in range(61)} <= sums
~~~
This proves (6). For arbitrary \(11^k\) one may instead count
the bits of the least nonnegative representative of \(t^4+t^2+3\)
and use the corresponding powers of two in (6). This gives an
upper bound of \(\lceil k\log_2 11\rceil\) counts.

## The cost of the second digit

**Theorem F3 (Optimality for a single pair direction).**
Work modulo \(m=11\) or \(121\). Allow an even function
\(f(t)=c+\sum_{j=1}^r b_j1_{T_j}(t)\), with sign-stable
residue sets \(T_j\) and coefficients in \(\mathbb Z/m\).
Require \(Df=uF+v\) at **every** \(x\) with \(Q(x)=1\bmod m\),
with \(u\) a unit. The least \(r\) is respectively **two and six**.
Thus the two sets in (5) do not by themselves lift to a pointwise
linear rule at the next precision, even if replaced by arbitrary
sets at that precision. This is a restriction on identities before
summing. It gives no minimality for nonlinear tests, other directions
or identities specific to actual prime shells.

For 11 interpolate \(f\) as a polynomial of degree at most five in
\(t^2\), which takes six distinct square arguments. The columns
\(1,H,S_8,S_{10}\) at \(00001,00222,01113,01233\) give the rows
\[
 (1,4,8,8),\ (1,3,8,4),\ (1,2,6,6),\ (1,7,6,8).
\]
Their determinant is nonzero modulo 11. Thus by (7) only a cubic
or lower in \(t^2\) is possible. A nonconstant such polynomial with
only two values on the squares would be cubic with two triples as
fibres. They would have equal sums by the quadratic coefficient.
The six squares \(0,1,3,4,5,9\) sum to zero modulo 11 and no
triple sums to zero. This proves the first lower bound.

For 121 let \(M\) have a row for each of the following 1954 tuples
and columns \(j=0,\ldots,60\). Use
\[
 1\le x_1\le\cdots\le x_5\le31,\qquad
 11\nmid x_1\cdots x_5,\qquad Q(x)\equiv1\bmod121 .
\]
Entry \(j\) counts the twenty directions with \(s\equiv\pm j\)
(count zero only once per occurrence). The following small
finite certificate is part of the proof. Over \(\mathbb F_{11}\),
\[
             \operatorname{rank} M=59,\qquad
             \operatorname{rank}(M\mid G)=60.                   \tag{8}
\]
To reproduce the lower bounds, append \(G(x)\) last, visit rows
lexicographically, subtract multiples of the stored rows in insertion
order to zero their pivots, and store any nonzero remainder divided
by its first nonzero entry. The pivot columns are \(0,\ldots,58,61\)
as a set, starting at zero. See
[rank_certificate](check_lehmer_five_squares.py). The upper bounds
follow from two independent null vectors on the first 61 columns,
\[
       h_2=5t^2-2,\qquad h_6=t^6-15t^4+9/2.
\]
Indeed \(Dh_2=0,\ Dh_6=-22G\) modulo 121 by (7), and independence
modulo 11 follows by interpolation.

If \(Dg=0\bmod121\), (8) gives \(g=a h_2+b h_6+11e\) for some
lifts of \(a,b\) and some even function \(e\). Dividing the
identity by 11 yields \(Me=2bG\bmod11\), so \(11\mid b\).
Then \(e\) modulo 11 again belongs to the two-dimensional kernel.
Conversely \(h_2,11h_6\) are null functions modulo 121. This
classifies the kernel, since the finite rows impose the necessary
conditions and (7) proves sufficiency on the entire sphere.

Scale \(f\) by a unit and shift it by a constant so \(Df=S_4\).
The kernel calculation, allowing another constant shift, gives
\[
          f(t)=t^4+b t^2+11c(t^6-15t^4)\pmod{121}.              \tag{9}
\]
Every such function takes at least 35 values. Modulo 11 complete
the square with \(r=-b/2\), so the map on square arguments is
\(y\mapsto (y-r)^2-r^2\). For \(r=0,1,2\) respectively the
numbers of values attained at regular \(t\) are \(5,3,4\), and
those attained only at critical \(t\) are \(1,2,0\). This follows
by inserting the six squares above, with critical condition
\(t=0\) or \(t^2=r\). Scaling \(y,r\) by the same nonzero square
covers all cases. Each regular value has eleven lifts by varying
\(t\) by multiples of 11 in (9). The lower bound is therefore
\(\min(56,35,44)=35\). Five indicators give at most 32 values.
Together with F2 this proves F3.

## What varies independently

[Serre, §§3.5 and 4.1–4.3](https://www.numdam.org/item/SDPP_1967-1968__9_1_A13_0.pdf#page=9)
already describes the full residual image at 11 and variation of
\(\tau(p)\bmod11\) in progressions under the representation
hypotheses then available. [Derickx–van Hoeij–Zeng, p. 2 and
Corollary 1.2](https://arxiv.org/pdf/1312.6819#page=2) use 11
among several auxiliary primes for Lehmer's conjecture. The
additional issue here is **conditioning on other modular forms
at 11 itself**. Ramification at disjoint primes alone cannot
separate these.

**Theorem F4 (Conditional distribution).**
Use the weight-four branch form \(h\) of
[B1](LEHMER_BRANCH_PRECISION.md#the-second-trace), the weight-six
form \(a\) of K1 and the weight-eight and weight-ten forms \(C,D\)
of [E1](LEHMER_E8_INCIDENCES.md#four-traces-at-two).
Fix \(p\bmod11=d\ne0\). Impose any combination of the following
fixed conditions giving a set of positive relative natural
density among primes. Frobenius conditions are always invariant
under conjugation.

* A reduced progression and any Frobenius conditions in a finite
  Galois extension unramified at 11.
* Residues of \(h(p),a_p,C_p,D_p\) modulo arbitrary fixed powers
  of 11.

For each fixed \(k\ge1\), the relative natural density in that
set of primes passing the zero test modulo \(11^k\) is
\[
 \boxed{\displaystyle
       \frac{11^{1-k}}{11-\left(\frac{-d}{11}\right)}.}           \tag{10}
\]
Here passing means that (4), evaluated by F2 to that precision,
gives zero. This includes the interior test for \(p\equiv-1\bmod24\),
even after fixing \(E\bmod11^k\) by K1. This is a union of the stated
conditions after refining the progression, since K1 uses only \(p,a_p,D_p\)
and denominators prime to 11. The earlier dyadic tests use finite
quotients unramified at 11, as do the other fixed prime-power
tests on \(\Delta\) away from 11. With only
conditions unramified at 11 and no prescribed \(d\), (10) averages
to \(11^{2-k}/120\). In particular the fractions passing on the
[E1 survivors](LEHMER_E8_INCIDENCES.md) in \(-1\bmod691\cdot2^{14}\)
are \(11/120\) and \(1/120\) for the first two precisions.
The average need not be taken uniformly if lower traces at 11
are prescribed without fixing \(d\).

### Separating the five representations

Apply Deligne's theorem in [Edixhoven, Theorem 1](https://math.uni.lu/nt/summerschool2018/bas.pdf#page=2)
to \(h,a,C,D,\Delta\), rational normalized newforms of respective
levels \(8,4,2,2,1\), all with trivial character. Use stable
lattices at 11, available by compactness. At arithmetic Frobenius
outside \(2,11\) the trace is the prime coefficient and the
determinant is \(p^{w-1}\) in weight \(w\). The determinant
character is \(\chi^{w-1}\) for the 11-adic cyclotomic character
by density on finite quotients. We use
[Serre, §1, (1.4) and its following proposition](https://www.numdam.org/item/SDPP_1974-1975__16_1_A15_0.pdf)
for Chebotarev throughout.

Let \(N_0\) be the joint kernel of the first four representations
modulo 11. At 3 their traces and that of \(\Delta\) are
\(-4,-12,12,-156,252\) by the series in B1, (3) and its proof,
E1 and the product for \(\Delta\). The five discriminants
\(t^2-4\cdot3^{w-1}\) modulo 121 are
\[
                     29,\quad19,\quad108,\quad54,\quad88 .
\]
The first four matrices modulo 11 have distinct eigenvalues
in \(\mathbb F_{121}^\times\), so their 120th powers are the
identity. The last has a repeated eigenvalue but is nonscalar
modulo 11, since a scalar reduction makes the discriminant
\((a-d)^2+4bc\) divisible by 121. Its 120th power is a nonidentity
transvection. On \(\Delta\) alone Frobenius at 2 has discriminant
\((-24)^2-4\cdot2^{11}\equiv7\bmod11\), a nonsquare. Conjugation
by it moves the transvection's fixed line and preserves \(N_0\)
by normality. Powers then give all upper and lower shears in
a basis of the two lines. These generate \(\mathrm{SL}_2(\mathbb F_{11})\)
by elimination.

Write \(K\) for the kernel of the auxiliary finite Galois data
unramified at 11. It contains inertia at 11. Its image
on \(\Delta\bmod11\) contains a nonscalar \(A\), since the
determinant on inertia is onto \(\mathbb F_{11}^\times\) by
total ramification of \(\mathbb Q(\zeta_{11})\) (translate the
cyclotomic polynomial by one). Scalars have square determinant.
Commuting \(A\) with the shears from \(N_0\) puts a noncentral
element in the image of \(N_0\cap K\). Indeed if all these
commutators were central, conjugation would fix each shear up to
sign, hence exactly by trace, forcing \(A\) scalar.

For clarity, any subgroup normal under \(\mathrm{SL}_2(\mathbb F_{11})\)
containing such a noncentral determinant-one element \(B\)
contains the whole special linear group. Choose a basis \(v,Bv\)
with the two vectors independent. Then \(B\) conjugates the upper shear
of parameter 1 to the lower shear of parameter \(-1\). Their
commutator in the sense \(BUB^{-1}U^{-1}\) has trace 3 and
discriminant 5, a nonzero square. In an eigenbasis its commutators
with upper shears give every upper shear, and conjugation gives
the lower ones. These changes of basis preserve the special
linear group.

Impose also any higher fixed precisions on the four lower forms
and the cyclotomic conditions, including any desired precision
at 11. On the preceding intersection the additional quotient is
solvable, by the successive elementary abelian congruence kernels
and abelian cyclotomic image. The special linear group is perfect
since commuting a diagonal \((2,2^{-1})\) with shears gives all
shears. Hence it remains in the residual image of the joint
kernel. Take the cyclotomic precision at least \(k\), so the
image of this kernel on \(\Delta\bmod11^k\) has determinant one.

### Successive digits

This image is the full \(\mathrm{SL}_2(\mathbb Z/11^k)\).
Indeed lift \(I+T\), \(T=e_{12}\), to \(I+T+11X\). Its eleventh
power is \(I+11T\bmod121\), since the error after division by
11 is
\(\sum_{j=0}^{10}(I+jT)X(I+(10-j)T)=0\bmod11\)
by sums of powers through degree two. The conjugates of \(T\)
span the trace-zero matrices, as seen by interchanging the axes
and conjugating by a lower shear. Raising \(I+11^iY\) to the
eleventh power gives \(I+11^{i+1}Y\bmod11^{i+2}\) for \(i\ge1\).
Thus the image fills each successive kernel, whose leading matrices
are trace-zero by the determinant. This proves the assertion by
induction.

Over any fixed element of the auxiliary finite image, \(\Delta\)
therefore runs uniformly over a determinant fibre. This is counting
in the joint group. All imposed prime conditions and the trace test
are conjugation invariant, so Chebotarev applies to their union
of fibres. Modulo 11 the determinant is \(d^{11}=d\). There are
\(11(11^2-1)\) matrices in the fibre. For trace zero count
\(bc=-a^2-d\), with ten choices for nonzero right side and 21
for zero, giving \(11(11+(\frac{-d}{11}))\) matrices. Each is
nonscalar. At every further step the trace changes in the new
digit by \({\rm tr}(MY)\) for \(Y\) trace-zero and \(M\) the
residual matrix. This is a nonzero linear functional because
the orthogonal complement of trace-zero matrices consists of
scalars. Thus each additional zero digit costs a factor \(1/11\).
This gives (10). For the unconditioned average, total ramification
makes the field of eleventh roots of unity disjoint from all the
unramified data, so the ten residues are equally frequent.

## Examples and scope

For \(p=23\) the full shell has \(121450\) points and
\((U,V)=(21020,44840)\). The interior has \(100800\) points and
\((U,V)=(17344,37424)\). The raw sums of \(H\) on the interior
and boundary are \(-3512167680\) and \(4000444840\). Hence
\(A(529)=12206929\), and adding \(23^5\) gives \(18643272\).

At \(p=887\equiv-1\bmod24\), the full counts
\(1268791692,2537466808\) pass (5). The six counts in (6) are
\[
 (2307004040,2535552604,2770235228,4441078514,4035749148,2306725476).
\]
They give \(\tau(887)\equiv110\bmod121\). This illustrates the
second digit, without requiring the example to pass other sieves.

Run from the root with CPython 3.12.3, standard library only.

~~~sh
python3 research/arithmetic/check_lehmer_five_squares.py
~~~

The [checker](check_lehmer_five_squares.py) verifies the finite
matrix ranks in (8) and the mask inclusion, checks all 64 single
indicators modulo 11 and all 1331 cases of (9), and checks the
five discriminants. A signed three-coordinate convolution followed
by both marked coordinates checks (1) against the product for
\(\Delta\) at \(n=1,2,3,4,5,6,7,9,11,15,19,23\). At 19 and 23
it compares a second enumeration of the triple by sorted absolute
values, restoring signs and permutation multiplicities. This latter
algorithm also tests both counts at 887. At 23 it checks (2) and the
interior sum against the [K1–K3 controls](LEHMER_E8_EXCEPTIONAL.md#exact-controls).
The finite calculations passed internally. A second internal
elimination in column order also gave ranks 59 and 60.
Only the finite linear algebra and the residue identities enter
the proofs. External review and independent replay remain open.

**Open question (uniform exclusion).**
For the remaining primes, can one prove that a digit in (4)
is nonzero, at a precision allowed to depend on \(p\)? In
particular, can one control the multiplicities of the parallel
slices on \(Z_p\) beyond their signed-permutation relations?
F3 concerns pointwise linear identities. F4 leaves positive
density at every fixed depth on the earlier progression and
does not control a depth growing with \(p\). The tests recover
divisibility of the same trace measured in K2. They separate
it from the lower-weight data, without supplying an independent
obstruction after that trace itself is prescribed.
