# An exact three-Selmer gap of seventeen

Put \(E:y^2=x^3+16\), \(K_t=\mathbf Q(\sqrt t)\), \(r(t)=\dim\mathrm{Cl}(K_t)[3]\)
and \(s(t)=\dim\mathrm{Sel}_3(E^{(t)}/\mathbf Q)\), with dimensions over
\(\mathbf F_3\). Take
\[
 m=94574786321691514818630542453164741573,\qquad D=4m,\qquad d=-m.
\]
These are the parameters of [Gu, Theorem 1 and Table 2](sources/gu-quadratic-three-rank-2612.01297v1.pdf).
The multiplier-two partner has **one** three-class direction. Its real mirror has none.

**Theorem (The record pair).**

| Parameter \(t\) | Field discriminant | Class number | \(r(t)\) | \(r(-3t)\) | \(s(t)\) |
|---|---|---|---:|---:|---:|
| \(-m\) | \(-4m\) | 2755289051405732304 | 9 | 8 | 18 |
| \(-2m\) | \(-8m\) | 11664341538353053008 | 1 | 0 | 1 |

The table is unconditional, subject to the integer computations below.
Gu proves the lower bound nine without GRH and uses GRH for the equalities
in Corollary 4. We give a short computation of the missing class-number
upper bound on the imaginary side, and use a local noncube to determine
the real rank. This also removes the GRH condition from the rank-18
conclusion for Li's Mordell curve. That curve is distinct from the twists
whose **Selmer** dimensions occur in the table.

## The local condition at three

**Proposition (Twists by a three-adic unit).**

Suppose \(t\) is a nontrivial rational squareclass represented by a 3-adic
unit. Set \(e=\mathbf1_{t>0}\), \(v=-3t\). Then
\[
 s(t)=
 \begin{cases}
  2r(t)+e &3\text{ inert in }K_t,\\
  2r(v)+1-e &3\text{ split in }K_t .
 \end{cases}                                                     \tag{1}
\]
In particular the error in replacing \(s(t)-s(2t)\) by
\(2(r(t)-r(2t))\) has absolute value **one** when neither field is
trivial and \(t\) is a 3-adic unit.

*Proof.* Use the [two-character comparison](HECKE_THREE_SELMER_QUADRATIC_CLASS_GROUPS.md#the-two-characters-and-the-fixed-set-of-places),
including its proof at ramified primes. On \(y^2=x^3+16t^3\) the points
\(T=(0,-4t\sqrt t)\), \(Q=(-4t,4t\sqrt v)\) span the lines \(M_t,M_v\).
In the coordinate **on** \(M_v\) the Kummer map is given up to inversion by
\(f_T=y+4t\sqrt t\). On \(M_t\) it is given by
\(f_Q=y+2\sqrt v(x+2t)\). These are tangent functions with divisors
\(3(T)-3(O)\), \(3(Q)-3(O)\). To see the projection rule, work over
the field of the chosen point \(A=T,Q\). Pulling its tangent back by
\([3]\) gives the cube of a function with divisor
\([3]^*((A)-(O))\), principal since its class is \(3A\). Normalize at
\(O\) using the leading coefficient of \(y\) in \(-x/y\), which is
\(-1\), a cube. Translation by \(E[3]\) multiplies the cube root by
the Weil character paired with \(A\), up to inversion, by the function
definition of the pairing. Evaluating at a third of a point gives the
claimed Kummer cocycle. Restriction over a quadratic extension is
injective. One may use the negative point at a zero of a tangent.

At 3, replace \(t\) by \(-1\) or \(1\) by a square scaling, which scales
the functions by cubes. For \(-1\) take \(x=2,\ y^2=-8,\ y\equiv1\bmod9\).
Then \(f_Q=y\) is a cube, whereas \(f_T=y-4\sqrt{-1}\) has eighth
power \(1-3\sqrt{-1}\bmod9\). A unit cube in the unramified quadratic
extension has eighth power 1 modulo 9. The local image has dimension
one by (4) of the comparison. It is the entire \(M_v\) coordinate,
since the minus part of the unramified quadratic field's multiplicative
group modulo cubes has dimension one (the minus line in the principal
units modulo 9).

For \(1\), integral \(x\) must be divisible by 3. The other residues give
a nonsquare modulo 3 or valuation one in \(x^3+16\). Choose the sign
\(y\equiv4\bmod9\), so \(y+4\) is a cube. For nonintegral \(x\) its
valuation is even and at most \(-2\). Both \(y^2/x^3\) and
\((y+4)/y\) belong to \(1+9\mathbf Z_3\), hence are cubes.
The image therefore lies on \(M_t\), and fills it by dimension two,
using local reciprocity for the trivial character.

Write \(S(K_t)=\{[\beta]\in K_t^\times/K_t^{\times3}:(\beta)=\mathfrak a^3\}\).
It is entirely anti-invariant by the norm and has dimension \(r(t)+e\).
On \(M_v=\mu_3\otimes\chi_t\) the condition away from 3 is precisely
divisibility of valuations by three there. Indeed cube roots of units
exist over the maximal unramified extension away from 3, and restriction
on inertia across a quadratic extension detects vanishing. Since \(v\)
is locally nonsquare at 3, its unramified local cohomology is zero. Thus
\[
 r(v)=\dim\ker\big(S(K_t)\to (K_t\otimes\mathbf Q_3)^\times/
                 (K_t\otimes\mathbf Q_3)^{\times3}\big)
     =r(t)+e-\epsilon,                                           \tag{2}
\]
where the image dimension \(\epsilon\le1\) uses the minus unit line.
At an inert prime all allowed 3-adic valuations are automatically zero
modulo three by anti-invariance. Here the two Selmer summands are the
unramified character space of \(K_t\) and \(S(K_t)\), proving the first case.

At a split prime the \(M_v\) summand is the kernel in (2). The \(M_t\)
summand consists of anti-invariant cubic characters of \(K_t\) unramified
off 3. Its dimension is \(r(t)+1-\epsilon\). In detail, by
[Milne, Class Field Theory 4.03, V.1.7 and V.3.5–8](sources/milne-cft403.pdf),
the characters factor through the ray class group modulo 9, since higher
principal units are cubes. The kernel of the ray group onto the class
group is the residue units modulo global units. Passing to quotients by
cubes further kills the connecting image of \(\mathrm{Cl}[3]\).
Lifting an ideal prime to 3 with cube \((\beta)\) sends its class to
the residue of \(\beta\) up to inversion. Together with units these
are precisely the local images in (2), since one can choose each
representative ideal prime to 3. On the minus part this removes
\(\epsilon\) from a one-dimensional residue space. Adding the two
summands proves (1). Exactly one of \(t,2t\) is split, so the two
corrections relative to \(2r\) differ by \(1-2\epsilon\) up to sign. \(\square\)

## The nine cocycles and the two mirrors

Take \(\omega=\sqrt{-m}\). For Li's first nine points
\((X_i/Z_i^2,Y_i/Z_i^3)\) on \(y^2=x^3-D\) put
\[
 \beta_i=Y_i+2Z_i^3\omega,\qquad
 \mathfrak a_i=(X_i,u_i+\omega),\quad
 2Z_i^3u_i\equiv Y_i,\quad u_i^2\equiv-m\pmod{X_i}.
\]
The [form checker](hecke-slice-profiles/replay/three_selmer_record.gp)
contains the integers and recovers \(u_i\). As in Gu, Lemma 5 and
Proposition 6, the norm is \(X_i^3\). Away from 2 common divisors with
the conjugate would have to divide \(m\) or \(Z_i\), excluded by
squarefreeness and coprimality. At 2 there is just one prime. Thus
\((\beta_i)=\mathfrak a_i^3\), since \(\mathfrak a_i\) has norm \(X_i\),
contains \(\beta_i\), and at split primes only one side occurs.
Use the form convention \((X_i,2u_i,(u_i^2+m)/X_i)\) throughout.
Composition and reduction give \(3^9=19683\) distinct classes.

Here is an explicit transport, avoiding any identification of ideal
classes with their dual. For \(\sigma\in G_{K_d}\), take the cocycle
\[
  \sigma\longmapsto
  \log_{\zeta_3}\left(\frac{\sigma(\sqrt[3]{\beta_i})}
                               {\sqrt[3]{\beta_i}}\right) Q
\]
where the logarithm just reads the exponent \(0,1,2\) and a primitive
cube root is fixed. Descend the class by twice corestriction, which
inverts restriction on invariants. The norm condition gives this
invariance with the indicated twist. Since \(3\) is inert, (1) puts
all nine in the full group. Units contribute zero and the classes are
independent. For Gu's original Table 1, use products of the \(\beta_i\)
with exponent rows printed by `verify_basis`. It finds each form among
the 19683 products and checks the matrix has rank nine. The complementary
summand is the unramified character dual. There is no assertion that
these cocycles come from rational points on the quadratic twist.

The first \(\beta_i\) satisfies \(\beta_1^8\equiv1+6\omega\bmod9\),
so \(\epsilon=1\). On the doubled side put
\[
 \gamma=38002295055619112283374826773+3386715265\sqrt{-2m}.
\]
Its norm is \(15345591179242912059^3\). Its coefficients are coprime
and its norm odd, so split primes cannot divide both conjugates and the
ideal is a cube (at nonsplit primes the residue degree is prime to 3).
At the split embedding \(\sqrt{-2m}\equiv2\bmod9\) it is 4 modulo 9,
a noncube. Thus \(\epsilon=1\) here too. Given the class numbers below,
(2) gives \(r(3m)=8,\ r(6m)=0\), and (1) gives the table. The real
discriminants are \(12m,24m\), outside the odd-discriminant sample in
the [mixed moment](QUADRATIC_MIXED_CUBIC_MOMENT.md).

## Certifying both class numbers

We follow [Elkies, §3](https://antsmath.org/ANTSXVI/papers/Elkies.pdf)
in seeking an upper bound less than three times a known subgroup order.
We bound a long character sum by grouping the **small** prime factors
of every integer. This avoids evaluating a character at each term.

For \(k=1,2\) the discriminant is \(-kD\), since \(m=401\cdot1201\cdot
196375809688292829164869970064773\) is squarefree and \(m\equiv1\bmod12\).
The checker proves primality. Use forms \((a,b,*)\) with third
coefficient determined by the discriminant.

| \(k\) | \(a\) | \(b\) | exact order \(N\) |
|---|---:|---:|---:|
| 1 | 13399 | −5904 | 104987389552116 |
| 2 | 14843674429858921043 | 13176085324570883882 | 2916085384588263252 |

For each row the checker verifies the \(N\)-th power and excludes
\(N/p\) for every prime divisor. Both \(N\)'s have 2-valuation two
and 3-valuation one. Adjoin the two ambiguous classes \((401,0,*)\)
and \((2,2(2-k),*)\). The three classes are independent modulo squares
by the three Legendre symbols of a represented prime-to-\(p\) value
at the three odd ramified \(p\)'s. These are characters because such
a value is an ideal norm in the class up to inversion, and a principal
norm of valuation zero at a ramified odd prime is a square modulo it.
The checker uses the first or last coefficient and verifies rank three.
This gives order \(4N\), and the index is odd. Indeed every two-torsion
class has a conjugation-stable ideal representative, by Hilbert 90
applied to the principal ratio with its conjugate (positive norm one).
Such classes are generated by the four ramified primes, with a nonempty
relation from \((\sqrt{-km})\). Thus the dimension modulo squares is at
most three. In row one, adjoining the nine classes gives an order
multiple of \(H_1=4N\cdot3^8\) by the 3-valuation of \(N\). Set
\(H_2=4N\) in row two. Each class number is an odd multiple of \(H_k\).

Write \(q=kD,\ \chi(n)=(-q/n)\) in Kronecker notation. By the
[analytic class number formula](sources/sutherland-analytic-class-number.pdf#page=9)
the class number is \(\sqrt q\,L(1,\chi)/\pi\).
The checker verifies \(3\pi H_k/\sqrt q>1.33,3.99\), respectively,
using just \(\pi>3.14\). Take \(z=2^{26},\ T=z^3\). Truncating at
\(T\) costs less than \(0.023\). Indeed Fourier inversion for a
primitive character gives each nonzero frequency coefficient at most
\(q^{-1/2}\) in absolute value (unit frequencies have equal magnitude,
nonunits vanish by primitivity, then use Parseval). The geometric
progression at frequency \(a\) has size at most
\(q/(2\min(a,q-a))\). Thus partial sums are bounded by
\(\sqrt q(1+\log q)\), and partial summation costs at most twice
this divided by \(T\), using \(q<2^{130}\).

Write \(n=ab\) with all primes of \(a\) at most \(z\) and all primes
of \(b\) greater. For the smooth sum \(S_k(t)=\sum_{a\le t}\chi(a)/a\)
with this restriction the integer certificate below gives
\[
 |S_1(t)|\le1,\quad |S_1(t)|\le1/2\ (t\ge128),\qquad
 |S_2(t)|\le8/5\qquad (1\le t\le T).
\]
For \(26\le i<j\) the sum of prime reciprocals on \((2^i,2^j]\)
is at most \(P(i,j)=\log(j/i)+0.004\), by
[Rosser–Schoenfeld, Theorem 5, (3.17)–(3.18)](sources/rosser_schoenfeld_1962.pdf#page=7).
Only \(1\), primes and semiprimes occur as \(b\le T\). Hence
\[
 \sum_b 1/b \le 1+P(26,78)+\tfrac12(P(26,52)^2+1/z)<2.35.
\]
For \(b>T/128\) this sum is at most
\(P(71,78)+P(26,39)P(32,39)<0.20\). For a semiprime first fix its
smaller prime \(p\le2^{39}\). The other lies in
\((2^{71}/p,2^{78}/p]\), with log-endpoint ratio at most \(39/32\).
Consequently summing \(|S_k(T/b)|/b\) and adding the tail gives
upper bounds \(1.298,3.783\), both sufficient. This proves the
class numbers.

### Integer certificate for the smooth sums

The [smooth-sum checker](hecke-slice-profiles/replay/three_selmer_smooth.cpp)
uses the mesh \(b_0=241/240\). At each odd prime up to \(z\) with
nonzero character, replace \(\log_{b_0}p\) by its floor for upper
bounds and its ceiling for lower bounds. For \(j=\lfloor\log_{b_0}t\rfloor\)
the resulting prefixes through degree \(j\) enclose the true sums of
**positive** and **negative** weights separately. The prime 2 has
character zero. Integer enclosures for mesh powers at scale \(2^{40}\)
verify every prime bin and the stopping point.

For either choice of degrees \(d_p\) use the generating series
\(\prod_p(1-e_{\chi(p)}X^{d_p}/p)^{-1}=\sum C_jX^j\)
in the group ring of the signs. Logarithmic differentiation gives
\[
 jC_j=\sum_{i=1}^j K_i C_{j-i},\quad
 K_i=\sum_{h d_p=i}d_p e_{\chi(p)^h}/p^h,\quad C_0=e_+ .
\]
All structure constants are nonnegative. Round each kernel summand
and each new coefficient outwards at scale \(W=2^{44}\), then subtract
the opposite lower prefix from the upper prefix for each sign. Once
\(p^h>Wd_p\), all later individual bounds are 0 and \(1/W\).
The mesh recurrence fits in 128 bits since the last multiplication
is bounded by \(2^{119}\cdot241\). The code checks fewer than 20000
bins and each kernel cell and coefficient below \(2^{54}\) in scaled
units, so a convolution sum is below \(40000\cdot2^{108}\). The largest
numerators over \(W\) in the 13003 bins are

| \(k\) | All bins | From the bin containing 128 |
|---|---:|---:|
| 1 | 17592186044416 | 8276215209294 |
| 2 | 27342971014360 | 24246873143475 |

## Rank of the source curve

Gu's Theorem 3 applies since \(m\) is squarefree, \(1\bmod4\) and
prime to 3. Its two isogeny descents bound the rank of \(y^2=x^3-D\)
by \(1+r(-m)+r(3m)=18\). For a separate lower check the form checker
uses the 18 [ICARM points on curve 5643](https://elliptic-rank.icarm.cloud/curve/5643).
For \(\theta^3=D\) the map \(P\mapsto x(P)-\theta\) modulo squares
is a homomorphism, taking \(O\) to 1. Substitution of \(\theta\) in the
intersection polynomial of any nonvertical line gives a square for the
product of the three images, and opposite points have equal images.
There is no rational two-torsion since \(D\) is not a cube. For primes
\(5\le p\le500,\ p\nmid D\) and roots \(a^3=D\bmod p\) use the signs
of \(X_i-aZ_i^2\) modulo \(p\), skipping any row containing zero.
The simple roots give degree-one places and the denominator is a
square. The 86 rows have binary rank 18. Hence the points are
independent modulo doubling, giving rank 18, also on the isogenous
curve \(y^2=x^3+27D\).

## The parameter line behind the record

**Proposition (Asymmetry before specialization).**

On the parameter line of [ICARM 5641](https://elliptic-rank.icarm.cloud/curve/5641)
the genus-two curves \(C_i:w^2=-3i f(T)\), \(i=1,2\), have rational
Jacobian three-ranks **two and zero** respectively, where
\[
 f=6174784T^6-12102720T^5+10989213T^4-5815388T^3
       +1819860T^2-334464T+36352 .
\]
There are explicit progressions giving infinitely many distinct imaginary
fields of three-rank at least two on the first side. The partner rank
after specialization is uncontrolled in general.

*Proof.* The [sextic checker](hecke-slice-profiles/replay/three_selmer_sextic.gp)
substitutes \((-7/8,-5/8,-1/4,3/16)\) in
[Li's formula at ICARM 5569](https://elliptic-rank.icarm.cloud/curve/5569).
The result is \((13/512)^6 f\), and
\(f(2822744/6978815)=2^8 3^9m/6978815^6\).
Hence \(-3f\) specializes to the squareclass \(-m\).
The sextic is separable and positive on the real line by Sturm's test.

Set
\[
\begin{aligned}
 g_1&=2016T^3-1971T^2+1458T-288,& u_1&=4(49T^2-32T+10),\\
 g_2&=-235440T^3+375381T^2-201258T+36288,&
 u_2&=2(1322T^2-1405T+380).
\end{aligned}
\]
On \(C_1\) the functions \(b_i=3(g_i+w)\) have norm
\((3u_i)^3\) since \(g_i^2+3f=3u_i^3\).
Their divisors are multiples of three by coprimality of \(g_i,u_i\)
and the poles of order three at infinity. A relation between the
divisors divided by three would make the corresponding product of
functions a cube up to a rational constant. A rational principal
divisor has a rational function by descent, and taking norms shows
the constant is a cube. The independent residue tests below rule
this out already at \(T=14\), where both functions are units.

For good primes the point counts \(N_1,N_2\) over the prime field and
its quadratic extension give \(\#J=(N_1^2+N_2)/2-p\) by counting effective
degree-two divisors. Only the canonical class has a pencil, by
Riemann–Roch. For \(C_1\) at 17 the counts are \(18,340\), giving
315, and for \(C_2\) at 37 they are \(42,1348\), giving 1519.
The checker counts both points at infinity over the quadratic extension
and tests the leading coefficient over the prime field. Prime-to-\(p\)
torsion injects under good reduction, since the kernel is pro-\(p\).
This gives the matching upper bounds.

For integer \(t\), impose
\[
 t\equiv0,6\bmod8,\qquad t\not\equiv1\bmod3,\qquad
 \gcd(g_i(t),u_i(t))\text{ a power of two for both }i.
\]
Only \(2,3,7,13,19,31,43\) divide the two resultants collectively.
Here \(f(t)\equiv1\bmod3\), and \(-3f(t)\equiv512,768\bmod1024\)
by the complete residue test. Thus 2 and 3 ramify in
\(K=\mathbf Q(\sqrt{-3f(t)})\). The specialized \(b_i\) generate
ideal cubes by their norms and coprimality at every other prime.
The following rows specify \((p,w\bmod p,\zeta_3\bmod p)\) twice.
The last column gives the two rows of exponents of \(b_i^{(p-1)/3}\)
in these roots of unity.

| \(t\) | First test | Second test | Rows |
|---:|---|---|---|
| 8 | (37,15,10) | (61,2,13) | (2,0), (1,2) |
| 14 | (7,2,2) | (19,3,7) | (1,0), (2,1) |
| −16 | (13,5,3) | (67,20,29) | (2,2), (2,0) |

Take any one row and keep \(t\) congruent to it modulo
\(8\cdot3\cdot7\cdot13\cdot19\cdot31\cdot43\) times both test primes.
Both residues of \(w\) are nonzero and the indicated matrix has
rank two in each case. Thus a product that is a cube has both
exponents zero modulo three. The first progression keeps
\(f(t)\equiv3\bmod7\), the next two keep
\(f(t)\equiv20,39\bmod43\), respectively. These are nonsquares,
so \(K\ne\mathbf Q(\sqrt{-3})\) and units contribute no dimension.
Each progression gives infinitely many distinct fields. Indeed, take
fresh primes dividing values of the polynomial on the progression,
omitting its discriminant and the modulus. There are infinitely many
by Schur's argument. After translating to nonzero constant \(a\),
substitute \(a\) times the product of any proposed finite prime list
times a variable and divide by \(a\). The result is 1 modulo the list
and unbounded. At each fresh prime choose a lift modulo its square
of valuation exactly one. This forces new ramification. \(\square\)

Here are exact specializations, with ordinary class numbers in the
middle columns. The checker enumerates reduced forms for each negative
fundamental discriminant \(\Delta\) by \(0\le b\le\sqrt{|\Delta|/3}\)
of the correct parity and \(a\mid (b^2-\Delta)/4=ac,\ b\le a\le c\).
Use both signs except at \(b=0,b=a,a=c\). At 8 it also exhibits three
independent classes of order three and a cyclic subgroup of order 27
in the partner. These saturate the respective 3-parts.

| \(t\) | \(\Delta\) | Partner discriminant | \(h\) | Partner \(h\) | Ranks |
|---:|---:|---:|---:|---:|---|
| 8 | −59261663316 | −118523326632 | 68256 | 92448 | (3,1) |
| 14 | −1893313189092 | −3786626378184 | 537696 | 877280 | (2,0) |
| −16 | −5485818131832 | −685727266479 | 808956 | 812410 | (2,0) |

In particular the zero generic rank does not prevent an extra
specialized class at 8. The construction controls the first side
and removes generic rational three-torsion on the other. Proving
small partner rank infinitely often, or increasing the forced rank
without bound, needs additional input.

## Replay and scope

From the repository root with PARI/GP 2.15.4 and GCC 13.3.0 on
64-bit Ubuntu, run

```sh
r=research/arithmetic/hecke-slice-profiles/replay
mkdir -p .scratch
gp -q -f -s 128M "$r/three_selmer_record.gp" </dev/null
g++ -std=c++17 -O3 "$r/three_selmer_smooth.cpp" -o .scratch/three_selmer_smooth
.scratch/three_selmer_smooth
gp -q -f -s 128M "$r/three_selmer_sextic.gp" </dev/null
```

Check the terminal success lines of both GP programs and the two
numerator rows. The preliminary class-group search used `quadclassunit`
to find candidates only. The certificates above use no conjectural
class-group output. ICARM's Elliptic Curve Rank Leaderboard (NSF
DMS 2425401) supplies the point and family data. All checks here are
internal. The [unbounded doubling gap](HECKE_THREE_SELMER_QUADRATIC_CLASS_GROUPS.md#the-single-pair-and-the-split-case-of-mazur-rubin)
remains open.
