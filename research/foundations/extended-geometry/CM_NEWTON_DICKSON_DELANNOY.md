# Central Delannoy numbers detect Dickson failures

Write \(D_n\) for the number of paths from \((0,0)\) to \((n,n)\) with
steps \((1,0),(0,1),(1,1)\). To distinguish the Dickson polynomial, write
\(d_7(X)=X^7-7X^5+14X^3-7X\). Fix
\[
 A=\operatorname{Jac}(Y^2=d_7(X)-6),\qquad R=\{1,3,5\},\qquad
 N_s(r)=\left\lfloor\frac{rp^s}{14}\right\rfloor,\quad k_r=N_1(r).
\]
Here \(p\) is a rational prime other than 2 and 7. A split prime means
\(p\equiv\pm1\bmod 7\), equivalently \(p\equiv\pm1\bmod14\).

**Theorem (split failures).**
At a split prime the differential labelled \(r\in R\) fails exactly when
\(p\mid D_{k_r}\). Thus the number of failed labels is the number of zero
entries modulo \(p\) in
\[
 \left(D_{\lfloor p/14\rfloor},\,D_{\lfloor3p/14\rfloor},\,
       D_{\lfloor5p/14\rfloor}\right).
\]
For \(p=14h+1\) the indices are \(h,3h,5h\), and for \(p=14h-1\)
they are \(h-1,3h-1,5h-1\). At 13 these are \(0,2,4\), giving
\(1,13,321\). At 127189 they are \(9084,27254,45424\), giving residues
\(0,66296,60552\). Only the middle label fails at 13, only the first at 127189.

## From paths to Hasse values

**Lemma (digits and reflection).**
Put \(F_n(u)=\sum_j\binom nj^2 u^j\), with \(0\le j\le n\). Then
\(D_n=F_n(2)=P_n(3)\), where \(P_n\) is the Legendre polynomial with
\(P_n(1)=1\). For any odd prime, if \(n=\sum_i a_i p^i\) in base \(p\),
\[
 D_n\equiv\prod_i D_{a_i},\qquad D_{p-1-a}\equiv D_a\pmod p
 \quad(0\le a<p).
\]
If \(p\mid D_a\), also \(F'_{p-1-a}(2)\equiv F'_a(2)\pmod p\).

**Proof.** Taking the diagonal coefficient of
\[
 \frac1{1-X-Y-XY}=\sum_{j\ge0}\frac{(2XY)^j}{(1-X)^{j+1}(1-Y)^{j+1}}
\]
gives \(F_n(2)\). Also \(F_n(u)\) is the constant term of
\(((1+x)(1+u/x))^n\). Summing the geometric series and taking equal
powers of \(x\) and \(x^{-1}\) gives
\[
 \sum_{n\ge0}F_n(u)t^n=
 \big((1-(1+u)t)^2-4ut^2\big)^{-1/2}.
\]
At \(u=2\) this is the Legendre series at 3. See also
[Alekseyev et al., §2, equation (3) and p. 4](https://arxiv.org/pdf/2505.08935v1).
Factoring
\((1+x)^n\) modulo \(p\) into \(\prod_i(1+x^{p^i})^{a_i}\)
gives the digit formula for each binomial coefficient, hence for its
square weighted by \(2^j\) since \(2^p\equiv2\).
Compare [Pan, (1.3), (1.4) and (1.6)](https://arxiv.org/pdf/1508.02046v1).

Through degree \(p-1\) in \(t\), replace the exponent \(-1/2\) by
\((p-1)/2\) modulo \(p\), since the relevant factorials are units.
The quadratic inside the power is \(1-2(1+u)t+(1-u)^2t^2\).
Reversing the coefficients of its power gives
\[
 F_{p-1-a}(u)\equiv(1-u)^{p-1-2a}F_a(u)
 \quad\text{for }0\le a\le(p-1)/2 .
\]
Evaluation at 2 gives reflection. Differentiating there gives the
derivative assertion at a zero, with the larger index covered by
interchanging the two. \(\square\)

**Proof of the split test.** By the
[Cartier calculation, equation (2)](CM_NEWTON_FRACTIONAL_TERMINATION.md#the-three-failure-tests-and-independence)
the Hasse degree is \(k_r\) in both residue classes. The normalization is
\[
 H_{r,p}(2)=P_{k_r}(1-2\cdot2)=(-1)^{k_r}D_{k_r}\pmod p .
\]
The sign comes from Legendre parity and disappears in the zero test.
In particular \(k_1=0\) at 13 causes no exception. \(\square\)

**Corollary (nondivisibility density).**
Among split primes the relative lower natural density of
\(p\nmid D_{\lfloor p/14\rfloor}\) is at least \((13-3C)/14>0.01525\),
with \(C\) as in the [one-label theorem](CM_NEWTON_FRACTIONAL_TERMINATION.md).
Indeed the prime sets agree term by term. The same bound holds with
\(\lfloor p^s/14\rfloor\) for any \(s\ge1\) since long division at a split prime
gives only the first digit or its complement, as shown below.

**Corollary (finite interval).**
Of the 2409 split primes from 45442 to 127223 inclusive, the only
divisibility among these triples occurs at \((p,r)=(127189,1)\).
This follows from the [squarefree gcd computation](CM_NEWTON_FAILURE_ENCODING.md)
and the split test. In particular this interval supplies no asymptotic
bound. For this fiber it remains to show that exactly one entry
vanishes at relative density zero among split primes. Even positive
lower density of simultaneous nonvanishing remains open here.

## Cartier iterates at primes away from 2 and 7

For a unit \(v\bmod14\), write \(v\equiv\epsilon(v)[v]\) with
\([v]\in R\) and \(\epsilon(v)\in\{1,-1\}\).
Use column vectors in the differential basis of the split test,
ordered by \(r\), over \(\mathbf F_p\).

**Proposition (Cartier iterates).**
For every \(s\ge1\), row \(r\) of the matrix of Cartier to the power
\(s\) vanishes outside column \([rp^s]\). Its entry there is
\[
                 \epsilon(rp^s)D_{N_s(r)}\pmod p .                  \tag{1}
\]
Thus at every \(p\nmid14\) the threefold is ordinary exactly when
\(p\nmid\prod_{r\in R}D_{k_r}\). At a nonsplit prime this is equivalent
to the single test \(p\nmid D_{\lfloor p^3/14\rfloor}\). If this test
fails, Cartier cubed is zero even if just one row vanishes at the first
step.

**Proof.** The [degree-two cover](CM_NEWTON_FRACTIONAL_TERMINATION.md#the-family-and-the-parameter)
has equation \(y^2=xQ(x^7)\) with \(Q(t)=1-6t+t^2\).
Both models are smooth after completion since \(p\nmid14\) and
the discriminant of \(Q\) is 32. Write \(e_j=x^{j-1}dx/y\)
for \(1\le j\le7\). The basis at label \(r\) pulls back to
\(e_{8-h}-e_h\), \(h=(1+r)/2\). Use
[Achter–Howe, §§2.2, 2.5 and 3.1, corrected v5](https://arxiv.org/pdf/1710.10726v5).
For a squarefree hyperelliptic model over \(\mathbf F_p\) the entry
in row \(h\), column \(j\) is the coefficient of \(x^{hp-j}\)
in the right side raised to \(M=(p-1)/2\). Here this is
\[
        [t^{(hp-j-M)/7}]Q(t)^M ,
\]
zero for a nonintegral exponent. This specializes
[Novoselov, Theorem 4 and (6)](https://arxiv.org/pdf/1902.05992v1)
on the genus-seven cover with \(g=7,a=-6,b=1\).

Write \(rp=14k_r+v\) with \(1\le v<14\). The sole possible
column is \(j=(1+v)/2\), with exponent \(k_r\). Simultaneously
replacing \(h,j\) by \(8-h,8-j\) complements the exponent to
\(p-1-k_r\) and leaves the coefficient unchanged. The coefficient is
\(D_{k_r}\) modulo \(p\) by the generating series. Passing to the
differences of basis vectors gives a minus sign exactly when \(v>7\).
Cartier commutes with the separable pullback (use the same separating
variable in the two function fields). This proves (1) for \(s=1\).

For long division put \(t_i\) equal to the least positive remainder of
\(rp^i\) modulo 14, starting with \(t_0=r\).
The \(s\) digits of \(N_s(r)\), most significant first, are
\(\lfloor pt_i/14\rfloor\) for \(0\le i<s\), allowing initial zeros.
Each is \(k_{[t_i]}\) or its complement to \(p-1\). Thus the product
of the successive row coefficients without signs is \(D_{N_s(r)}\)
modulo \(p\) by the lemma. The signs multiply to \(\epsilon(rp^s)\) by successively
reducing the labels up to sign. All entries lie in \(\mathbf F_p\),
so no coefficient twists remain.

Over \(\mathbf F_p\), §2.5 of Achter–Howe gives the Frobenius
characteristic polynomial modulo \(p\) as \(T^3\det(TI-B)\) for
Cartier matrix \(B\). Hence there are three unit roots counted with
multiplicity precisely when \(B\) is invertible. In the nonsplit case
multiplication by \(p\) modulo sign cycles the three labels, so
\[
 D_{N_3(r)}\equiv D_{k_1}D_{k_3}D_{k_5}\pmod p
\]
for every starting row. The three-step test follows. For instance at
89 the first residues are \(0,68,55\), so the one-step rank is two
and the stable rank is zero. \(\square\)

## What two adjacent marked digits contribute

For any odd prime, mark a base-\(p\) digit \(a\) when \(p\mid D_a\).
For instance, 2 and 10 are marked at 13. The valuation formula of
[Alekseyev–Amdeberhan–Shallit–Vukusic, Theorem 3](https://arxiv.org/pdf/2505.08935v1)
assumes the Legendre argument has positive \(p\)-adic valuation. For
the fixed argument 3 this only covers \(p=3\).

**Lemma (two digits).**
If \(0\le a,b<p\) are marked digits, then \(F'_a(2),F'_b(2)\) are units and
\[
           \frac{D_{a+pb}}{p}\equiv-\frac{F'_b(2)}{F'_a(2)}
                        \pmod p.                                  \tag{2}
\]
In particular the right side is \(-1\) if \(b=a\) or \(b=p-1-a\).

**Proof.** Write \(H_j=\sum_{i=1}^j1/i\), \(H_0=0\), and set
\[
 G_a(u)=\sum_{c=0}^a\binom ac^2(H_{a-c}-H_c)u^c.
\]
For \(0\le c\le a\), \(0\le d\le b\) the factorials give, modulo \(p^2\),
\[
 \binom{a+pb}{c+pd}\equiv\binom ac\binom bd
 \big(1+p(bH_a-dH_c-(b-d)H_{a-c})\big).
\]
Indeed each full block of nonmultiples of \(p\) in \((pb)!\)
contributes \((p-1)!\) modulo \(p^2\) by pairing \(i\) and \(p-i\) in
\(H_{p-1}\equiv0\). The tail contributes \(a!(1+pbH_a)\).
Terms with \(c>a\) have binomial square zero modulo \(p^2\) by the
digit formula for binomials.

Square the displayed expansion and multiply by
\(2^{c+d}(1+d(2^{p-1}-1))\) modulo \(p^2\).
The constant term in the correction expansion sums to \(D_aD_b\).
The first-order terms depending on just one digit sum to multiples of
\(pD_a\) or \(pD_b\). The remaining term gives
\[
 D_{a+pb}\equiv 2pG_a(2)\sum_{d=0}^b d\binom bd^2 2^d
             =4pG_a(2)F'_b(2)\pmod{p^2}.
\]
To evaluate this factor, work over the rationals. With
\(\theta=u\,d/du\), both \(F_a\) and \(F_a\log u+2G_a\) solve
\((\theta^2-u(\theta-a)^2)y=0\). Indeed the coefficient ratio for
\(F_a\) is \((a-c+1)^2/c^2\), and the difference of consecutive
harmonic weights is \(-1/(a-c+1)-1/c\). This cancels the terms from
differentiating the logarithm through degree \(a\), and the last
factor \((\theta-a)^2\) kills \(u^a\) and \(u^a\log u\).
The Wronskian satisfies \(W'/W=-1/u-2a/(1-u)\) with \(uW\) equal
to 1 at zero. Thus
\[
 F_a^2+2u(F_aG'_a-F'_aG_a)=(1-u)^{2a}.
\]
The denominators are prime to \(p\). At \(u=2\) this gives
\(-4F'_a(2)G_a(2)\equiv1\pmod p\), and likewise for \(b\).
Substitution gives (2). \(\square\)

**Theorem (even runs of marked digits).**
Suppose every maximal run of marked digits in \(n\) has even length.
Pair the digits within each run from the low end, denoting a pair by
\((a,b)\) with \(a\) less significant. If there are \(m\) pairs, then
\[
 v_p(D_n)=m,\qquad
 \frac{D_n}{(-p)^m}\equiv
 \prod_{i:\,p\nmid D_{a_i}}D_{a_i}
 \prod_{(a,b)}\frac{F'_b(2)}{F'_a(2)}\pmod p .                      \tag{3}
\]

**Proof.** We give the one-variable specialization of the block
decomposition of [Mellit–Vlasenko, Lemma 1 and §§2–4](https://arxiv.org/pdf/1306.5811v1).
Here \(\Lambda=(1+x)(1+2/x)\) has exponent interval \([-1,1]\)
with sole interior integer 0. For a Laurent polynomial \(f\) over
the integers let
\[
 R_0(f)=f,\qquad
 R_j(f)(x)=f(x)^{p^j}-f(x^p)^{p^{j-1}}\quad(j\ge1).
\]
All coefficients of \(R_j\) are divisible by \(p^j\), by Frobenius
modulo \(p\) and lifting a congruence by one power upon taking
\(p\)-th powers. In \(\Lambda^n\) expand the factor for digit \(i\)
by telescoping into the sum over \(0\le j_i\le i\) of
\(R_{j_i}(\Lambda^{a_i})(x^{p^{i-j_i}})\).

For each choice, mark the \(j_i\) gaps just below digit \(i\).
Cut at every unmarked gap. A cut before digit \(h\) separates a lower
product with absolute exponents at most \(\sum_{i<h}a_ip^i<p^h\)
from an upper product in \(x^{p^h}\). Their constant terms therefore
multiply. Within each block every gap must be marked, and all choices
doing so are independent between blocks after shifting indices.
Hence \(D_n\) is the sum over consecutive block partitions of the
products of their block weights \(c(w)\), the sums of constant terms
for choices covering all internal gaps in the digit word \(w\).
For a block of length
\(\ell\), the marks force \(\sum j_i\ge\ell-1\), so
\(p^{\ell-1}\mid c(w)\). In particular
\(c(a)=D_a\) and \(c(a,b)=D_{a+pb}-D_aD_b\).

A block containing \(z\) marked digits has weight of valuation
at least \(z/2\). Equality is possible only for an unmarked singleton or a
pair of marked digits, since \(\ell-1>\ell/2\) for \(\ell>2\).
With even runs there is exactly one partition attaining the minimum.
Its pairs have leading terms (2), and every other partition vanishes
modulo \(p^{m+1}\). This proves (3). \(\square\)

## Prime powers at a split label

**Theorem (split prime powers).**
Fix \(p\equiv\pm1\bmod14\) and \(r\in R\), and put \(U_s=D_{N_s(r)}\).
An ordinary label gives \(U_s\equiv U_1^s\ne0\bmod p\) for every \(s\ge1\).
For a failed label and every \(m\ge0\),
\[
 U_{2m}\equiv(-p)^m\pmod{p^{m+1}},\qquad
 v_p(U_{2m+1})\ge m+1 .                                             \tag{4}
\]
In fact the first possible odd residue is
\[
 \frac{U_{2m+1}}{p(-p)^m}\equiv
 (1-m)\frac{U_1}{p}-m\frac{U_3}{p^2}\pmod p .                       \tag{5}
\]

**Proof.** Long division of \(r/14\) gives the repeated digit \(a=k_r\)
if \(p\equiv1\), and alternating digits \(a,b=p-1-a\), starting with
\(a\), if \(p\equiv-1\). Set \(b=a\) in the repeated case.
Reflection gives the ordinary assertion. In the failed case all
digits are marked, and the derivative ratios in (3) are one.
The block bound gives the odd lower bound by rounding up.

For odd length \(2m+1\), equality in that bound requires pairs and
exactly one singleton or one triple. Indeed the excess over half
the block length is at least \(1/2\) for a singleton or triple and
at least 1 for longer blocks. Reading from the low end, the exceptional
block is \(a\) in \(m+1\) positions or \((a,b,a)\) in \(m\) positions.
In the length-three expansion the two pair weights are \(-p\bmod p^2\)
and the three-singleton term vanishes modulo \(p^3\). Consequently
\[
 c(a,b,a)\equiv U_3+2pU_1\pmod{p^3}.
\]
For \(m\ge1\) sum \((m+1)(-p)^mU_1+m(-p)^{m-1}c(a,b,a)\)
modulo \(p^{m+2}\) to obtain (5). The case \(m=0\) is immediate.
\(\square\)

At \(p=13,r=3\), \(U_1=13\) and \(U_3=D_{470}\equiv9\cdot13^2\bmod13^3\).
Thus the normalized residue in (5) is \(1-10m\bmod13\). The odd
valuation exceeds \(m+1\) precisely for \(m\equiv4\bmod13\).
In particular equality in the odd lower bound can fail.

One can also recover the entire failed set from a single path count.
Form \(n\) with base-\(p\) digits, **low end first**, consisting of
two copies of \(k_1\), four of \(k_3\) and eight of \(k_5\).
Equation (3) gives
\[
                v_p(D_n)=\sum_{r\ {\rm failed}}2^{(r-1)/2}.
\]
Even adjacent failed blocks pair within their own boundaries. This
encoding concerns a single prime, with an index much larger than
those in the original three tests.

## Finite checks

Run `python3 verify_cm_newton_dickson_delannoy.py` in this directory
(CPython 3.12.3, standard library). The [checker](verify_cm_newton_dickson_delannoy.py)
uses the exact recurrence
\[
 nD_n=3(2n-1)D_{n-1}-(n-1)D_{n-2},\qquad D_0=1,\quad D_1=3
\]
from differentiating the generating series. It compares with lattice
recursion through 109 and checks (2) for all 115 ordered pairs of
marked digits at odd primes through 109. It checks (3) on mixed runs
at 3, 13 and 31. For \(p\nmid14\) through 109 it computes
the matrix of Cartier directly on the genus-three polynomial in the
basis \(X^2-1,X,1\) times \(dX/Y\), checking (1) at \(s=1\) and
also \(s=2,3\) through 31. It reproduces the finite interval directly
from the path counts and tests (4)–(5) at \(p=13,r=3\) through \(s=5\).
These internal checks do not establish the unrestricted formulas.
