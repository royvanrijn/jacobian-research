# Square-zero reductions and the support of a Hecke projector

Let \(k=4K\ge12\), \(d=\lfloor k/12\rfloor\). Use the level-one
cuspidal Hecke order \(\mathbb T\) with basis \(T_1=1,\ldots,T_d\)
and rational algebra \(A\) of [M1](MAEDA_PERIOD_ORDERS.md).
Write \(T_p^{\rm loc}=\mathbb T\otimes\mathbb Z_p\) to distinguish
this ring from the operator \(T_p\). Ranks refer to multiplication
on the algebra, equivalently to the action on cusp forms by M1 and
duality. All traces are regular.

For a nontrivial idempotent \(P\) write \(m\) for its last nonzero
Hecke index. The main gain over [M11](MAEDA_PROJECTORS.md) is that
in weights \(k=2^a\) **even a two-adic projector has \(m>d/1024\)**.
Consequently any rational splitting in these weights satisfies
\[
             \log M(P)_{\rm odd}\ \ge\ (k/2)\log k-O(k).
\]
Here \(M(P)\) is the least positive denominator in \(\mathbb T\).
A uniform odd upper estimate with leading constant strictly below
\(1/2\) now suffices for eventual one orbit. Such an upper estimate
remains open.

At odd primes the square-zero equation admits false positives even
at the exact normalization exponent. We give a rank-sensitive Smith
bound, an exact finite lifting test and an example removing 13 at
weight 64. At two we use the equation before reducing it. A short
combination of odd operators has large rank modulo two, whereas a
power of \(T_2\) maps to progressively fewer rows. This distinguishes
the successive powers of \(T_2\) even after a loss of precision.

## The trace kernel and its translates

Let \(G=(\operatorname{Tr}(T_iT_j))_{i,j\le d}\) and \(R_l\) be
its first \(l\) columns. Write \(t_i(l)\), \(1\le i\le l\), for the
positive Smith factors of \(R_l\) in divisibility order. They are
nonzero by positive definiteness. Put \(t_i=t_i(d)\).

**Proposition M21 (Simultaneous Smith bounds).**
For \(P\in A\) a nontrivial idempotent, put \(M=M(P)\),
\(Y=MP\) and \(r=\min(\operatorname{rank}P,d-\operatorname{rank}P)\).
For \(1\le j\le\lfloor d/m\rfloor\),
\[
             M\mid t_{jm-j+1}(jm).                              \tag{40}
\]
For \(p\mid M\), let \(e=v_p(M)\), let \(m_p\) be the last unit
index of \(Y\) at \(p\), and set \(q=\operatorname{rank}_{\mathbb F_p}
(\bar Y)\) in the regular representation. Then
\[
 \bar Y^2=0,\qquad \lfloor\sqrt d\rfloor<m_p\le m,\qquad
 \lfloor d/m_p\rfloor\le q\le r.
\]
In fact \(Y^2=0\bmod p^e T_p^{\rm loc}\). For \(p\) odd and
\(a_i=v_p(t_i)\),
\[
              2e\le a_{d-2q+i}+a_{d+1-i}\qquad(1\le i\le q).    \tag{41}
\]
One can replace \(q\) here by any positive lower bound for it.
For \(q=1\) this recovers the last pair in
[M20](MAEDA_DYADIC_EXPONENT.md).

*Proof.* The equality \(Y^2=MY\) gives the square-zero assertion.
Minimality gives \(\bar Y\ne0\) at every denominator prime.
When \(m_p^2\le d\), the \(T_{m_p^2}\) coefficient of the square
modulo \(p\) is the square of a unit by the Hecke product formula.
Also the vectors \(YT_i\bmod p\) for \(i\le d/m_p\) have distinct
last indices \(i m_p\). The two integral operators \(Y\) and
\(Y-M\) reduce to the same operator, so its rank is at most \(r\).

All traces of \(P\mathbb T\) are integers, since the eigenvalues
are algebraic integers and the traces rational. In particular
\(R_m[Y]=0\bmod M\) in coefficient coordinates. More generally
\(YT_1,\ldots,YT_j\) are supported through \(jm\) and lie in the
kernel of \(R_{jm}\bmod M\). In Smith coordinates a vector killed
modulo \(p^e\) reduces modulo \(p\) into the span of coordinates
whose Smith valuations are at least \(e\). Independence forces at
least \(j\) such coordinates, proving (40).

Choose \(q\) translates independent modulo \(p\). They pair with the
order into \(p^e\mathbb Z_p\) and with each other into
\(p^{2e}\mathbb Z_p\), since \(P^2=P\). Diagonalize \(G\) over
\(\mathbb Z_p\) as in M20 with entries \(p^{a_i}u_i\), \(u_i\)
units. For an integer \(0\le b<e\), split the indices into
\[
  a_i\le b,\qquad b<a_i<2e-b,\qquad a_i\ge2e-b .
\]
Write \(l,h\) for the sizes of the middle and last blocks. In the
first, each vector has coordinates divisible by \(p^{e-a_i}\),
so these terms of every mutual pairing vanish modulo \(p^{2e-b}\).
The last block also contributes zero there. At least \(q-h\)
dimensions remain on reduction of the middle projections.

If their rank is \(w\), choose \(w\) independent projections and
extend them to a basis of the middle lattice. The top \(w\times w\)
block of its Gram matrix is zero modulo \(p^{2e-b}\). Replacing this
block by zero leaves a nonsingular matrix over \(\mathbb Q_p\).
Indeed the original inverse has denominators dividing \(p^{2e-b-1}\),
so after factoring out the original matrix the change is zero modulo
\(p\). Hence \(2w\le l\), giving
\[
           2q\le \#\{a_i>b\}+\#\{a_i\ge2e-b\}.
\]
The last \(q\) valuations are at least \(e\). If (41) failed at \(i\),
take \(b=a_{d-2q+i}<e\). The two counts would be at most \(2q-i\)
and \(i-1\). This proves (41), and choosing fewer translates proves
the last assertion. \(\square\)

## How much precision detects a local projector?

For a general order \(T\) over \(\mathbb Z_p\) in a commutative
étale algebra of dimension \(d\), call an element primitive if it
is outside \(pT\). If the normalization \(O\) has quotient exponent
\(p^e>1\), choose \(x\in O\) with \(y=p^e x\) primitive in \(T\).
Then \(y^2\in p^e T\) automatically since \(p^e x^2\in T\), and
\(\operatorname{Tr}(yT)\subseteq p^e\mathbb Z_p\).
Even the residual rank bound \(q\le\lfloor d/2\rfloor\) is automatic.
Thus these three tests alone cannot improve the actual normalization
exponent at full support when the proposed rank is unrestricted.

**Proposition M22 (Finite lifting and rank).**
Fix \(p\) odd, \(e,h\ge1\) and a proposed rank \(s\).
The reductions modulo \(p^h T\) of \(p^e P\) for local rank-\(s\)
idempotents of exact denominator \(p^e\) are exactly the reductions
of primitive solutions
\[
 y^2-p^e y\in p^{2e+h}T,\qquad
 \chi_{y/p^e}(X)\equiv X^{d-s}(X-1)^s\pmod p .                  \tag{42}
\]
Here \(\chi\) denotes the characteristic polynomial of multiplication.
Use any lift of a residue modulo \(p^{2e+h}T\) to evaluate the test.
In particular \(2e+1\) digits suffice to decide the rank and exact
denominator existence question without a support restriction.

*Proof.* Necessity follows by taking \(y=p^eP\). Conversely, put
\(u=y/p^e\), \(v=u^2-u\in p^hT\). Then \(u\) is integral since
it solves a monic equation over \(T\). The series
\[
  z=(1+4v)^{-1/2}=\sum_{i\ge0}(-1)^i\binom{2i}{i}v^i
        \ \in 1+p^hT
\]
converges and \(P=(1+(2u-1)z)/2\) squares to itself.
Now \(p^eP-y=(y-p^e/2)(z-1)\in p^h T\), so primitivity is
preserved. Also \(P-u\in p^h O\), so the two characteristic
polynomials agree modulo \(p\), by computing on \(O\). The
multiplicities of the two distinct roots determine the rank even
when \(p\le d\). Changing the chosen lift changes \(u\) by an element
of \(p^{e+h}T\), which preserves this test. \(\square\)

Starting from a square-zero class \(y_0\bmod p^e\), the first lift
\(y_0+p^e z\) to precision \(2e\) requires just the linear equation
\[
          2y_0 z\equiv y_0-y_0^2/p^e\pmod{p^e T}.
\]
In the Hecke application rescale \(Y\) locally by the inverse of
\(M/p^e\). At precision \(h\) one may impose vanishing of the
coordinates beyond \(m\) modulo \(p^h\) in (42). This tests support
to that precision only.

There is even a finite cutoff for **exact** support through \(m\).
Let \(D=\det G\) and \(C=\max_i D\sqrt{d(G^{-1})_{ii}}\).
Choose \(h>e\) with \(p^{h-e}> C^{\binom ds}\).
Indeed any geometric rank-\(s\) projector is a sum of \(s\)
geometric lines. Its coefficients \(c_i\) satisfy
\(D c_i\) algebraic integral by the trace equations and the adjugate.
Each has at most \(\binom ds\) conjugates, bounded in absolute value
after multiplication by \(D\) by \(C\), by the trace norm as in M11
on every conjugate subset. View the local subset in an algebraic
closure via an embedding of the splitting field. If \(v_p(c_i)\ge h-e\)
and \(c_i\ne0\), the nonzero integer norm of \(D c_i\) from its own
field is divisible by \(p^{h-e}\) since the other conjugates are
integral. This contradicts the archimedean bound. This cutoff establishes finiteness and can be very large.

## Odd primes of trace corank one

**Proposition M23 (The quadratic factor).**
Suppose the regular trace form of \(T\) in M22 has corank one
modulo \(p\). There is a unique nonreduced residual factor. Its lift
has the form \(\mathbb Z_p[x]/(x^2-u)\) with \(0\ne u\in p\mathbb Z_p\).
Write \(a=v_p(\det G)=v_p(u)\) for the trace discriminant valuation
of the order. The normalization exponent has valuation
\(\lfloor a/2\rfloor\). The maximum denominator valuation of local
idempotents is
\[
 \begin{cases}
 a/2 &\text{if \(a\) is even and \(p^{-a}u\) is a square modulo \(p\)},\
 0   &\text{otherwise}.
 \end{cases}                                                     \tag{43}
\]
In the first case a nonintegral projector takes one of the two lines
and any union of the remaining field factors. In particular its rank
is one plus a subset sum of their degrees.

*Proof.* The finite algebra \(T/pT\) is the product of its Artinian
local rings. Its nilradical pairs to zero because multiplication by
a nilpotent has zero trace. A reduced algebra would be a product of
finite separable fields and have perfect trace. Thus the nilradical
is exactly one-dimensional, has square zero and lies in one factor.
Its residue field acts faithfully on this line and hence is
\(\mathbb F_p\). That factor has dimension two.

The product decomposition lifts over \(\mathbb Z_p\). For any lifted
residual idempotent apply the series of M22 with \(u\) there equal
to the lift. The resulting integral idempotent is unique since
idempotents in \(pT\) vanish by repeated squaring, applied also to
\(E(1-F)\) and \(F(1-E)\) for two lifts. Thus orthogonality and the
sum are preserved. Each factor has rank its residual dimension.
Factors with field reduction have unit discriminant, hence are
maximal by the index-square formula and are fields after inverting
\(p\) by absence of nontrivial idempotents.

In the exceptional factor lift a generator of the radical and
subtract half its trace to get \(x\). The pair \(1,x\) remains a
basis modulo \(p\), hence is a basis. Cayley–Hamilton gives the
asserted equation and the discriminant is \(4u\). In the generic
algebra an element \(b+cx\) is integral precisely when its trace
\(2b\) and norm \(b^2-u c^2\) are integral. Thus the normalization
has basis \(1,p^{-\lfloor a/2\rfloor}x\). The factor splits precisely
under the first condition of (43), by lifting a simple square root
of the unit. Its two line projectors are \((1\pm x/\sqrt u)/2\).
This proves all assertions. \(\square\)

### A lost prime at weight 64

At \(k=64\), \(d=5\), the [exact calculation](check_maeda_square_zero.py)
gives the following rectangular data. Each entry is the valuation
of the **last** Smith factor of \(R_m\).

| \(m\) | 3 | 5 | 7 | 13 |
|---:|---:|---:|---:|---:|
| 3 | 8 | 2 | 0 | 0 |
| 4 | 8 | 2 | 2 | 0 |
| 5 | 14 | 2 | 2 | 2 |

The full valuations at 13 are \(0,0,0,0,2\). For
\(f=\chi_{T_2}\) one has
\[
 f\bmod13=(X+3)(X+4)(X+7)(X+5)^2,\qquad
 \operatorname{disc}(f)\equiv 5\cdot13^2\pmod{13^3}.
\]
Thus the power basis has the same local discriminant valuation as
the full order, so it generates the latter integrally at 13. The
three simple factors lift to rank-one factors. The remaining
quadratic discriminant is \(4u\), up to a square unit from the
basis change. Since 5 is a nonsquare modulo 13, (43) gives **zero**
for all projector denominator valuations at 13, against **one** for
the normalization. The product
\((T_2+3)(T_2+4)(T_2+7)(T_2+5)\) reduces to a nonzero radical
generator. It passes the trace, square-zero and rank-one tests.
Even precision \(2e\) for the equation alone can mislead. In the
quadratic block take \(y=x+13/2\), zero elsewhere. Its defect is
\(u-13^2/4\in13^2T\), and its reduction is primitive.

Combining this exclusion with [M15](MAEDA_PROJECTORS.md) leaves
\(3^7\cdot5\cdot7\) as an odd upper multiple for any rational
projector here. M15 already rules out a rational split. This local
calculation uses neither that conclusion nor rational irreducibility.

## Linear support in the dyadic weights

From now on \(k=2^a\), \(a\ge4\), \(v=v_2\), \(U=T_2\) and
\(h_i=\Delta^i E_4^{K-3i}\). Matrices have output rows and input
columns in this integral basis. We first need a rank estimate for
short **odd-index** sums. Primitivity of such a sum means at least
one coefficient is a unit.

**Lemma M24 (Rank on initial powers).**
Suppose \(1\le n\le D/1024\), \(D\le d\), with \(D,n\) integers.
On the reduction of the span of \(h_1,\ldots,h_D\), any primitive
\(\mathbb Z_2\)-combination of odd \(T_i\) with \(i\le n\) has
rank \(>7D/10\). A product of two such combinations, possibly equal,
has rank \(>53D/100\).

*Proof.* Write \(\delta=\Delta\bmod2\). The reduced inputs are
\(\delta^i\), and the odd operators preserve each subspace with
fixed \(v_2(i)\). In fact \(T_3,T_5\) lower odd degree and commute
with Frobenius by [Nicolas–Serre, §2, (4)–(7)](https://arxiv.org/pdf/1204.1036).
The odd operators are polynomials in these two over \(\mathbb Z_2\)
by [M2](MAEDA_PERIOD_ORDERS.md).

For odd \(i=1+2s(b)+4s(c)\), with \(s\) spreading the binary digits
to the even positions, write \(H_i=b+c\). By [M13](MAEDA_PROJECTORS.md)
we have \(H_i\le(3/2)\sqrt{i-1}\).
[Nicolas–Serre, Theorem 5.1(ii)](https://arxiv.org/pdf/1204.1036)
kills \(\delta^i\) by every monomial of degree \(>H_i\) in
\(T_3,T_5\). For each primitive combination choose a polynomial
representing its reduction in these two variables. Its least
total degree is at most \((3/2)\sqrt n\). Indeed if \(i\le n\)
is the largest unit index then the first Fourier coefficient of
its action on \(\delta^i\) is one, by triangularity.

For \(t=1,2\) such factors the product polynomial has least degree
\(z\le(3t/2)\sqrt n\) by multiplication of the lowest homogeneous
parts in \(\mathbb F_2[X,Y]\). For a real \(L\le D\) let \(V_L\)
be the span of the odd powers through \(L\), and set
\(N=1+\max_{i\le L,\ i\ {\rm odd}}H_i\) for \(L\ge1\).
As in [M7](MAEDA_PERIOD_FIBRES.md), the dual of \(V_L\) is a
cyclic module over \(\mathbb F_2[X,Y]/(X,Y)^N\). Indeed the first
coefficient generates, since composing with the odd operators
gives all odd coefficients and these separate the odd powers.
Here \(X,Y\) act by the transposes of \(T_3,T_5\).

On this dual the cokernel of the product has dimension at most
\(zN\). If \(z<N\), multiplication of its representing polynomial
by all monomials of degree \(<N-z\) gives \(\binom{N-z+1}2\)
independent vectors in the truncated polynomial ring by lowest
terms. Subtract this count from \(\binom{N+1}2\) before passing
to the cyclic quotient. For \(z\ge N\) the bound is immediate.
Transposing preserves the rank.

Use just the four layers \(v_2(i)=j\), \(0\le j<4\). By Frobenius
each is equivalent to \(V_L\) with \(L=D/2^j\ge128\), so
\(N\le1+(3/2)\sqrt L\le(8/5)\sqrt L\).
Together they have dimension \(D-\lfloor D/16\rfloor\).
Since \(\sum_{j=0}^3 2^{-j/2}<8/3\), the rank is at least
\[
 \frac{15D}{16}-\frac{32t}{5}\sqrt{nD}
 \ \ge\ \left(\frac{15}{16}-\frac{t}{5}\right)D.
\]
This gives both strict bounds. \(\square\)

**Theorem M25 (Linear support at two).**
Every nonzero proper idempotent \(P\in A\otimes\mathbb Q_2\)
satisfies
\[
                            m>d/1024 .                           \tag{44}
\]

*Proof.* Suppose \(m\le d/1024\). Write \(c\) for the least
nonnegative integer with \(Y=2^cP\in T_2^{\rm loc}\).
Expand
\[
        Y=\sum_{j=0}^{\lfloor\log_2 m\rfloor} U^j A_j,\qquad
        A_j\in\sum_{i\le m/2^j,\ i\ {\rm odd}}\mathbb Z_2 T_i . \tag{45}
\]
Indeed \(T_{2^l i}=T_{2^l}T_i\) for odd \(i\), and \(T_{2^l}\)
is a monic integral polynomial of degree \(l\) in \(U\).
Let \(b_j\) be the minimum coefficient valuation of \(A_j\), with
\(+\infty\) for zero.

Two estimates will be used throughout. By [M13, (22)](MAEDA_PROJECTORS.md),
a step \(l\to i\) of \(U\) of finite valuation \(w\) satisfies
\(i\le l/2+w/6\). Thus
\[
       (U^j)_{il}\ne0,\quad w=v((U^j)_{il})
                 \quad\Longrightarrow\quad i\le l/2^j+w/6 .     \tag{46}
\]
Indeed some path has cost at most \(w\), and summing the halved
indices gives the bound. In particular for any integral matrix
\(B\), the rows of \(U^j B\) above index \(d/2^j+b/6\) vanish
modulo \(2^{b+1}\) for integral \(b\ge0\). Modulo two \(U^j\)
maps onto the first \(\lfloor d/2^j\rfloor\) inputs by halving.

For the other estimate, use the lines \(P_s\) and slopes
\(\beta_s\) of [M18–M19](MAEDA_DYADIC_EXPONENT.md). Set
\(F_s(l)=a_1(P_s h_l)\). By (36)–(37) there,
\(-v(F_s(i))\le4i-5+\sigma(i)-v(i)\le5i\), with \(\sigma\)
the binary digit sum. The left eigenvector equation for \(U^j\)
and (46) give for every \(j\ge0\)
\[
 \begin{split}
 \lambda_s^j F_s(l)&=\sum_i F_s(i)(U^j)_{il},\
                 -v(F_s(l))&\le j\beta_s+5l/2^j .              \tag{47}
 \end{split}
\]
Indeed \(5i-w\le5l/2^j-w/6\). The first-coefficient functional of
\(P\) vanishes on \(h_l\) for \(l>m\). Its values on \(l\le m\)
determine \(c\) by integral triangularity. Since \(P\) is a sum
of line projectors, taking \(j=0\) gives \(c\le5m\).

### The constant term in \(U\)

The full equation \(Y^2=2^cY\) implies
\[
                   A_0(A_0-2^c)=UB
\]
for an integral operator \(B\). If \(b_0<c\), divide the two
factors on the left by \(2^{b_0}\) each. Both are primitive. The
same holds when \(b_0=c\) unless \(A_0/2^c\equiv1\bmod2\) in its
odd coefficients. In either primitive case M24 gives rank
\(>53d/100\) modulo two after division. But (46) with \(b=2b_0\)
allows nonzero rows only through
\[
                      d/2+b_0/3\le d/2+5m/3<53d/100 .
\]
Thus, after replacing \(P\) by \(1-P\) if necessary, \(b_0>c\).
The replacement preserves both \(m\) and \(c\) since \(m>1\).
We use (45) for this choice from now on.

Let \(\beta\) be the largest slope selected by \(P\). Evaluating
(45) on its line gives \(\beta\le c\), since all \(A_j\) have
integral eigenvalues and the constant term is divisible by \(2^{c+1}\).
Also \(\operatorname{rank}P\le\beta\) because the slopes are distinct
positive integers. Define
\[
             N=\lceil\log_2(5m/\beta)\rceil\ge0 .
\]
Using (47) with \(j=N\) on every selected line gives
\[
                      c\le N\beta+5m/2^N\le(N+1)\beta .         \tag{48}
\]

### The higher coefficients

Put \(D_j=\lfloor d/2^j\rfloor\). For all indices in (45) with
\(D_j\ge16\beta\), we claim
\[
                              b_j\ge D_j/2 .                     \tag{49}
\]
Induct upwards from \(j=0\). If \(b=b_j<D_j/2\), the earlier
terms vanish modulo \(2^{b+1}\) by induction. The later terms are
of the form \(U^{j+1}B\) for integral \(B\). Discard the rows with
indices at most \(d/2^{j+1}+b/6\). On the retained rows, divide
\(Y\) by \(2^b\) and reduce modulo two. By (46) the result agrees
there with
\[
                           (A_j/2^b)U^j\bmod2.
\]
The product before row restriction has rank
\(>7D_j/10\) by halving and M24, since
\(1\le\lfloor m/2^j\rfloor\le D_j/1024\). We removed at most
\(7D_j/12+1/2\) rows. Thus the retained rank is greater than
\(7D_j/60-1/2>\beta\), using \(D_j\ge16\beta\) and \(\beta\ge1\).
The integral retained matrix is a row restriction of a scalar
multiple of \(P\), so its reduced rank is at most \(\beta\).
This contradiction proves (49).

Finally \(2^N<10m/\beta\), so \(d/2^{N+1}>51\beta\).
For \(j\le N+1\) occurring in (45),
\(D_j\ge 51\beta\,2^{N+1-j}\). Hence (49) gives
\(b_j\ge (N+2-j)\beta\), using \(2^l\ge l+1\) for \(l\ge0\).
For \(j>N+1\) the factor \(U^j\) alone contributes at least
\((N+2)\beta\) on the selected line of slope \(\beta\).
Evaluating (45) there now gives \(c\ge(N+2)\beta\), contrary to
(48). \(\square\)

## The remaining odd estimate

**Corollary M26 (An odd denominator criterion).**
For \(k=2^a\), \(a\ge4\), every nontrivial rational projector
satisfies, with \(e_2(k)\) as in [M19](MAEDA_DYADIC_EXPONENT.md),
\[
   M(P)_{\rm odd}>
        \frac{\sqrt2\,e^{-0.35k}}{2^{e_2(k)}}
                   (d/1024)^{(k-1)/2}.                         \tag{50}
\]
In particular along any sequence of such splittings tending to
infinite weight the liminf of \(\log M(P)_{\rm odd}/(k\log k)\)
is at least \(1/2\).

*Proof.* Base change to \(\mathbb Q_2\) preserves the support. Apply
(44) to the second inequality of [M11, (17)](MAEDA_PROJECTORS.md),
then divide by the dyadic upper bound from M19. Now \(d\sim k/12\)
and \(e_2(k)=O(k)\). \(\square\)

Here is a sufficient upper estimate in terms of local data only.
For each \(1\le r\le d/2\) and \(m\) allowed by (16) and (44), form
\(U_{m,r}\) as a product of odd prime powers. At each odd prime
start with the minimum of the bounds (40), (41) with
\(q=\lfloor d/m\rfloor\), and the M20 bound. Use valuations and
round down. Keep the largest positive \(e\) up to this cap for
which (42) admits a rank-\(r\) solution supported through \(m\),
using the exact cutoff or any smaller precision \(h\ge1\).
Take exponent zero if there is none. One can first remove the
primes excluded by (43) and impose the residual rank and support
tests from M21 on the very same solution. The product is finite
since (40) divides a fixed integer for the given \(k,m\).

Replacing a rational projector by its complement preserves the
denominator, so its odd denominator divides the corresponding
\(U_{m,r}\). Therefore
\[
       \limsup_{a\to\infty}
       \frac{\log\max(\{1\}\cup\{U_{m,r}\})}{2^a\log(2^a)}
                   <\frac12                                    \tag{51}
\]
would give one orbit eventually, hence irreducibility for \(T_2\)
by M18. The maximum uses one common support cap and rank across
all primes. It may still combine incompatible local subsets.
Even at trace corank one, split quadratic factors can contribute
the full M20 allowance. Bounding their total contribution and
that of higher coranks, or bounding just the part realized by
rational projectors, remains open. This leaves the symmetric
group assertion of [Maeda's conjecture, Conjecture 1.1](https://arxiv.org/pdf/1207.3480)
separate.

## Replay and limits

From the repository root with CPython 3.12.3, python-flint 0.9.0
and FLINT 3.6.0 run

    .venv/bin/python research/arithmetic/check_maeda_square_zero.py

The checker builds \(T_2,T_3,T_5\) by [M15's Fourier routines](check_maeda_projectors.py),
takes \(T_4=T_2^2-2^{63}\) and rechecks the weight-64 lattice
certificate. It computes the rectangular Smith forms, the polynomial
and discriminant residues, and the rank, square and trace pairings of
the displayed radical generator.

For \(p=3,\ e=1,\ x^2=9u\) it exhausts primitive \(a+bx\)
at precisions two and three for \(u=1,2\). Both survive precision
two. Only \(u=1\) survives three, with the two rank-one reductions
predicted by \((3\pm x)/2\). On two copies of that split order the
trace valuations are \(0,0,2,2\). Selecting one line in each gives
\(q=2\), for which (41) cuts the M20 valuation bound from two to one.

For M24 the first cutoff allowing \(T_3\) is \(D=3072\).
Using \(\delta=\sum_{l>0,\ l\ {\rm odd}}q^{l^2}\) as in M7,
the checker forms the first \(D\) powers through \(q^{3D}\),
applies the odd coefficient formula and eliminates in the triangular
basis through \(q^D\). Binary elimination gives ranks 2946 and 2822
for \(T_3\) and its square. This covers all primitive choices at
\(n=3\) since \(1+T_3\) is invertible by lowering. These are internal
checks. The uniform support and growth assertions use the proofs,
and no independent replay or external review is claimed.
