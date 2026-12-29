# The largest slope and the distribution of classical slopes at two

[BC1](BUZZARD_CALEGARI.md) identifies the level-one Hecke polygon with a
factorial polygon. Its last slope is controlled by a binary addition
inequality **across each suffix**. The resulting bound is sharp in every
weight class modulo twelve. Long segments also occur. They force a
logarithmic loss in any uniform discrepancy estimate.

Throughout, \(k=4K+2e\ge12\) is even, \(e\in\{0,1\}\), and
\[
 K=3d+e+z,\qquad z\in\{0,1,2\},\qquad k=12d+6e+4z,\qquad w=k-1.
\]
Write \(\sigma\) for the binary digit sum, including \(\sigma(0)=0\).
Let \(s_1\le\cdots\le s_d\) be the valuations, with \(v_2(2)=1\) and
algebraic multiplicity, of the eigenvalues of \(T_2\) on
\(S_k(\mathrm{SL}_2(\mathbb Z))\). Statements about their maximum and
empirical measure require \(d>0\), excluding \(k=14\).

## Scope and precedents

[Gouvêa, *Where the Slopes Are*, §§1–2, pp. 5–9](https://arxiv.org/pdf/math/0009046)
uses the two old slopes per level-one eigenform, divided by \(k-1\).
He asks about convergence and support and records the predicted bound
at two. [Buzzard, Questions 4.9–4.10, pp. 13–14](https://www.numdam.org/article/AST_2005__298__1_0.pdf#page=14)
asks for consequences of his recursive Conjecture 2.1. He already
describes the bound for \(p=2,N=1\) and the expected central atom
for the full cuspidal space. We obtain the spectral conclusions in
this case directly from BC1. We do not identify the recursive algorithm
with the factorial polygon or treat other primes and tame levels.

[Bergdall–Pollack, *Slopes of modular forms and the ghost conjecture, II*,
§§2–3, Theorem 3.1 and Corollaries 3.2–3.3](https://arxiv.org/pdf/1710.01572)
give linear asymptotics with logarithmic error on the first range and
a limiting law for **abstract ghost slopes** under (G), (ND) and (LG).
Their level example flags the restriction \(pN>3\) on p. 3.
Here the input identifying actual eigenvalue valuations is the
[internal proof of the classical polygon](BUZZARD_CALEGARI.md).
The literature comparison makes no claim of priority.

## Sharp upper bound

**Theorem BC2 (Largest slope).**
Put \(B=d+e+z\). Then
\[
 s_d\le H:=4d-1+e+\sigma(z)\le\left\lfloor\frac{k-1}{3}\right\rfloor.
 \tag{18}
\]
Equality \(s_d=H\) holds exactly when
\[
 \sigma(3B-1-z)=\sigma(B-1)+\sigma(B).
 \tag{19}
\]
In this case the top slope is simple. For each of the six choices of
\((e,z)\), equality occurs whenever \(d+e=2^a\), \(a\ge2\).
The second bound in (18) is attained precisely when \(e=z=0\)
and adding \(d-1\) to \(2d\) produces no binary carries.
In particular it is attained at every \(k=12\cdot 2^a\), \(a\ge0\).

### From factorials to digit sums

Let \(\lambda_i\) be the valuation of the \(i\)-th factor of BC1 (1).
Set \(x=K-3i-e,\ n=i+e,\ b=x+n\). By BC1 (11) at the classical
parameter the positive product runs from \(x+1\) to \(b-1\) and
the negative product from \(b+1\) to \(b+\lfloor(n-1)/2\rfloor\).
Applying \(v_2(m!)=m-\sigma(m)\), obtained by summing
\(\lfloor m/2^j\rfloor\) for \(j\ge1\), gives
\[
 \lambda_i=4i-1+e+\sigma(x)+\sigma(2x+3n-1)
                         -\sigma(b)-\sigma(b-1).               \tag{20}
\]
Indeed \(2x+3n-1=2(b+\lfloor(n-1)/2\rfloor)+((n-1)\bmod 2)\),
so the low bit absorbs the parity term. All arguments are nonnegative.
Writing \(j=d-i\) gives the useful form
\[
 \lambda_{d-j}=4(d-j)-1+e+\sigma(3j+z)+\sigma(3(B+j)-1-z)
                  -\sigma(B+2j)-\sigma(B+2j-1).                \tag{21}
\]

The last slope of the lower hull of partial sums is
\[
 s_d=\max_{1\le m\le d}\frac1m\sum_{j=0}^{m-1}\lambda_{d-j}.    \tag{22}
\]
The supporting line of the last segment bounds every suffix average
from above, with equality at the start of the segment. An individual
increment can overshoot. For \(k=372\) the last two are \(124,118\),
and the last slope is \(121\) while \(\lfloor w/3\rfloor=123\).

### Pairing the two halves of a suffix

For \(N\ge0,\ m\ge1,\ c\in\{0,1,2\}\) put \(h=\lceil\log_2 m\rceil\).
We claim
\[
 \sigma(3N+c)\le \sigma(N)+\sigma(N+m)+h.                       \tag{23}
\]
First take \(m=1\). For \(c=1,2\) use the sums \(2N+(N+1)\)
and \(N+2(N+1)\), respectively, and subadditivity of digit sum.
For \(c=0\) use \(3N=N+2N\) when \(N\) has at most one trailing
one, since then \(\sigma(N)\le\sigma(N+1)\). Otherwise
\(3N\equiv1\bmod4\) and adding two increases its digit sum by one.
The case \(c=2\) suffices.

Now write \(N=2^h q+r,\ 0\le r<2^h\). The high part of \(3N+c\)
is \(3q+c'\) with \(0\le c'\le2\), and its low part has at most
\(h\) ones. If \(r+m\ge2^h\), the two high parts on the right are
\(q,q+1\), so use the first case. Otherwise both high parts are
\(q\). In this case \(\sigma(3q+c')\le2\sigma(q)+1\), and the
nonzero low part \(r+m\) pays for the extra one. This proves (23).
In either case there is slack of at least \(\sigma(r)\).

In (21) the negative terms over a suffix of length \(m\) use each
integer from \(B-1\) to \(B+2m-2\) once. Pair the two halves by
taking \(N=B+j-1\) and \(N+m\) for \(0\le j<m\).
Equation (23) with \(c=2-z\) now controls the entire second positive
sum. For the first use
\(\sigma(3j+z)\le 2\sigma(j)+\sigma(z)\le2j+\sigma(z)\). Hence
\[
 \sum_{j=0}^{m-1}(\lambda_{d-j}-H)
 \le mh-2\sum_{j=0}^{m-1}j=m(h-m+1)\le0 .
\]
If \(m>1\), then \(h\ge1\) and at least one of the consecutive
values of \(N\) is odd, giving strict inequality by the slack in (23).
Thus only the one-term suffix can attain \(H\), precisely under (19).
If the last segment had length greater than one it would also give
an attaining longer suffix. This proves simplicity at equality.

For \(d+e=2^a,\ a\ge2\), both sides of (19) are respectively
\(a+1,3,4\) for \(z=0,1,2\), by binary expansion. Finally
\(\lfloor w/3\rfloor-H=e+\lfloor(4z-1)/3\rfloor+1-\sigma(z)\)
equals \(e+z\) for these three residues. When \(e=z=0\),
(19) is exactly the no-carry condition stated above. \(\square\)

## Individual slopes, multiplicities and discrepancy

**Theorem BC3 (Quantitative distribution).**
Let \(L=\lceil\log_2(k/2)\rceil\), \(A=L+13/3\).
For \(d>0\), write \(M(k)\) for the largest slope multiplicity, and
\(\nu_k=d^{-1}\sum_{i=1}^d\delta_{s_i/w}\).
Write \(U_-\) and \(U_+\) for uniform probability on
\([0,1/3]\) and \([2/3,1]\), respectively. Then
\[
 |s_i-(4i-1+e)|\le L,\qquad
 M(k)\le 1+\left\lfloor\tfrac12\log_2(K-2)\right\rfloor,\qquad
 D(\nu_k,U_-)\le\frac{3A}{w}=\frac{3L+13}{k-1}.               \tag{24}
\]
Here \(D\) is the supremum of the absolute difference of cumulative
distribution functions. For arbitrary intervals the bound doubles.
Moreover
\[
 \limsup_{k\to\infty}\frac{\max_i|s_i-4i|}{\log_2 k}=1,\quad
 \limsup_{k\to\infty}\frac{M(k)}{\log_2 k}=\frac12,\quad
 \limsup_{k\to\infty}\frac{kD(\nu_k,U_-)}{\log_2 k}=3.           \tag{25}
\]
In particular the uniform order of the discrepancy in (24) is sharp.

*Proof.* The four digit sums in (20) compare **two additions with
the same total**. Write \(C(u,v)\) for the number of carries in
binary addition, counting each outgoing carry once. Summing the
column equations gives
\(C(u,v)=\sigma(u)+\sigma(v)-\sigma(u+v)\).
As \(x+(2x+3n-1)=(b-1)+2b=3b-1\), we have
\[
 \lambda_i-(4i-1+e)=C(x,2x+3n-1)-C(b-1,2b).
\]
The total \(3b-1\le3K-7<2^{L+1}\) precludes a carry into bit
\(L+1\) or higher, counting bits from zero. Both counts lie in
\([0,L]\), so their difference has absolute value at most \(L\).

On a segment with indices \(a,\ldots,b\) and mean \(\mu\), the hull
condition gives \(\lambda_b\le\mu\le\lambda_a\). Consequently
\(4b-1+e-L\le\mu\le4a-1+e+L\), giving the same error at each index.
For \(a<b\), BC1 (14a) and its estimate for \(E_a\) further give
\[
 2(b-a)\le E_a(a+b)\le v_2(K-a-b)\le\log_2(K-2).
\]
Here \(2\le a+b\le2d<K\). The cut after \(d\) is protected and
collinear pieces are joined in BC1, so this bounds every multiplicity.

Couple \(s_i/w\) to \(u/3\) for \((i-1)/d<u\le i/d\), with \(u\)
uniform on \([0,1]\). Then
\[
 4i-1+e-wu/3=4(i-du)-1+e-(6e+4z-1)u/3.
\]
The last two terms together range from \(-1+e\) to
\(-(2+3e+4z)/3\) as \(u\) goes from zero to one. Both endpoints
lie in \([-13/3,0]\), and \(0\le4(i-du)<4\).
The two random variables differ by at most \(A/w\). Translating
any half-line by that amount changes its uniform probability by at
most \(3A/w\), proving (24).

To see why long segments are unavoidable, take any \(r\ge1\) and set
\[
 t=3r+2,\quad a=r+1,\quad b=2r+1,\quad
 l=1+\lfloor\log_2(3r)\rfloor,\quad p=2r+1+3l,\quad
 K=t+2^p,\quad k=4K .
\]
In the step from depth \(p-1\) to \(p\) of BC1, the interval at \(t\)
is exactly \([a,b]\). Its set \(Q_a(t)=[1,3r+1)\cap\mathbb Z\)
misses all multiples of \(2^p\), and extending it includes zero.
Also \(b\le d\). For \(a\le i<t/2\) let \(R=t-2i\). The \(3R\)
consecutive integers of \(Q_i(t)\) contribute at most \(3R+l\)
to the valuation sum, by counting multiples at no more than \(l\)
binary levels. Thus BC1 (7) gives
\[
 E_i(t)\le 2R+1+l+\sigma(R)+\sigma(R-1)\le p.
\]
By BC1 (14), at depth \(p\) every left pivot is at least the
midpoint and every right pivot is its reflection. All initial sums
relative to the midpoint are nonnegative and the total is zero.
The boundary cuts in BC1 therefore give one segment on this interval.
Later steps only merge blocks, and the classical cut persists.
This gives \(M(k)\ge r+1\) with \(\log_2 k=2r+O(\log(r+1))\).
On these same segments \(\max_i|s_i-4i|\ge2r\), since the slopes
at \(a,b\) agree. A jump of size \(M(k)/d\) forces distance at least
\(M(k)/(2d)\) from any continuous distribution function. As
\(k/d\to12\), these three lower bounds match the respective upper
limits in (24), proving (25).
\(\square\)

## The full level-two spectrum

**Theorem BC4 (Old and full distributions).**
Let \(D_2=K-1\), \(n=D_2-2d\), \(c_K=(k-2)/2\).
On \(S_k(\Gamma_0(2))\) with trivial character the complete list of
\(U_2\)-slopes, with multiplicities, is
\[
 s_1,\ldots,s_d,\quad
 \underbrace{c_K,\ldots,c_K}_{n},\quad
 w-s_d,\ldots,w-s_1.                                         \tag{26}
\]
The two middle eigenvalues \(+2^{c_K},-2^{c_K}\) have multiplicities
\((n+\epsilon)/2,(n-\epsilon)/2\), respectively, with
\(\epsilon=(-1)^{e+1}\mathbf1_{2\mid K}\).
For \(d=0\) only the middle group occurs. On \(M_k(\Gamma_0(2))\)
adjoin eigenvalues \(1,2^w\).

Normalize by \(w\) and count with equal mass per slope. On the old
subspace for \(d>0\), Gouvêa's measure has distance \(D\) at most
\(3A/(2w)\) from \((U_-+U_+)/2\). On the full cusp space let the
measure be \(\xi_k\). Then
\[
 \xi_k\ \Longrightarrow\ \xi=\tfrac13(U_-+\delta_{1/2}+U_+).
 \tag{27}
\]
For \(d>0\) the following bound holds for every real 1-Lipschitz \(f\)
on \([0,1]\), equivalently in Wasserstein distance of order one,
\[
 \left|\int f\,d(\xi_k-\xi)\right|
 \le \frac{2d}{D_2}\frac{A}{w}
      +\frac{n}{2wD_2}+2\left|\frac{d}{D_2}-\frac13\right|
 =O\left(\frac{\log k}{k}\right).                              \tag{28}
\]
However, \(D(\xi_k,\xi)\to1/3\). The moving atom prevents uniform
convergence of distribution functions.

### The dimension and the two degeneracy maps

Use \(B,A,G,W\) in the sense of [BC1, The matrix and its reflected
boundary](BUZZARD_CALEGARI.md#the-matrix-and-its-reflected-boundary)
in this argument. The \(K-1\) cusp forms \(B^K A^e G^j\),
\(1\le j<K\), have distinct initial orders at infinity. For the upper
bound, if a nonzero cusp form \(f\) had order at least \(K\) there,
the product \(f(f|S)(f|ST)\) over the three cosets would be a
nonzero level-one form of weight \(3k\) and order at least \(K+1\).
Indeed the two factors from the cusp zero each contribute at least
\(1/2\) by its width two. This exceeds \(\lfloor3k/12\rfloor=K\).
The level-one bound follows by division by powers of \(\Delta\)
and the absence of holomorphic forms of negative weight. Thus the
displayed forms are a basis. By BC1 the trace of \(W\) in this basis
is \((-1)^e\mathbf1_{2\mid K}\).

Write \(Vf(z)=f(2z)\). The level-one subspaces with maps \(1,V\)
have trivial intersection. A level-one form in the intersection has
period \(1/2\). Its weight-\(k\) stabilizer then contains the upper
unipotent of entry \(1/2\), the lower unipotent of entry \(-2\)
and inversion \(S\). Multiplying the upper, lower, upper and \(S\)
in that order gives \(\operatorname{diag}(1/2,2)\). Invariance would
force the first positive Fourier order to agree with one quarter of
itself, impossible for a nonzero cusp form. This gives old dimension
\(2d\). On these two copies \(W\) interchanges the summands since
\(f|W=2^{k/2}Vf\) and \(W^2=1\) in the slash action.

The level-one slopes are nonnegative since \(T_2\) is integral in
the unscaled triangular Fourier basis of BC1.
The Fourier formulas \(Uf=T_2 f-2^w Vf,\ U(Vf)=f\) give the old
characteristic polynomial
\[
 X^d P(X+2^w/X),\qquad P(X)=\det(X-T_2).
\]
Each eigenvalue \(\alpha\) of \(T_2\) contributes the two roots
of \(X^2-\alpha X+2^w\). By (18) the middle point of its Newton
polygon is strictly below the endpoint chord. The two slopes are
\(v_2(\alpha)\) and \(w-v_2(\alpha)\), strictly separated by \(c_K\).

On the quotient by the old space, the identity
\(\operatorname{Tr}(f|W)=f|W+2^{-c_K}Uf\) from BC1 (3)
gives \(U=-2^{c_K}W\). The involution on the quotient has the
same trace as on the whole space, since its old trace is zero.
This proves both sign counts and (26) without a semisimplicity
assumption on \(T_2\).

For the holomorphic space the quotient by cusp forms has dimension
at most two by the two constant terms. The normalized Eisenstein
series \(E_k,VE_k\) have constant terms \(1,1\) at infinity and
\(2^{k/2},2^{-k/2}\) after \(W\), so they span this quotient.
The divisor sum coefficients give \(T_2 E_k=(1+2^w)E_k\) by
\(\sigma_{k-1}(2m)=(1+2^w)\sigma_{k-1}(m)-2^w\sigma_{k-1}(m/2)\),
with a zero last divisor sum for odd \(m\). The same quadratic
therefore gives the two additional eigenvalues.

### Which distance detects convergence?

Write \(\nu_k^*\) for reflection of \(\nu_k\) by \(x\mapsto1-x\).
The old measure is \((\nu_k+\nu_k^*)/2\). Its two halves have
disjoint supports by (18), and reflection preserves \(D\) by taking
left limits. The old distance is thus exactly \(D(\nu_k,U_-)/2\),
with scaled limsup \(3/2\) by (25). The full measure is
\[
 \xi_k=\frac{d}{D_2}(\nu_k+\nu_k^*)+
       \frac{n}{D_2}\delta_{1/2-1/(2w)} .
\]
When \(d=0\) omit the first term. Couple each outer component as
in (24) and move the center to \(1/2\). Changing the resulting
weights to thirds costs at most \(2|d/D_2-1/3|\) times the
oscillation of \(f\), at most one. Since
\(D_2=3d+e+z-1\), this proves (28) and hence weak convergence
by uniform approximation by piecewise linear functions. Adding the
two Eisenstein slopes changes a probability average of such tests by
at most \(2/(D_2+2)\).

If the atom is first moved to \(1/2\), the resulting measure tends
to \(\xi\) in \(D\) by (24) and convergence of the weights. This
move alone has distance exactly \(n/D_2\), as seen between the two
locations. The triangle inequality gives the claimed limit for \(D\).
\(\square\)

## Exact controls and review

Run [the finite checker](check_buzzard_slopes.gp) from the repository
root with PARI/GP 2.15.4.

~~~sh
gp -q -f -s 512M < research/arithmetic/check_buzzard_slopes.gp
~~~

The internal run passed 49,152 instances of (23) for
\(0\le N<512,\ 1\le m\le32,\ 0\le c\le2\). The example
\((N,m,c)=(2,2,1)\) requires the extra bit. It also checked the
prefix sums of (21) against the mean \(2t-1\) in the 32 examples
\(1\le r\le32\) of (25). These tests use just the indicated intervals
in those large weights.

For all even weights 4 through 128 and \(148,192,198,200,372\), the
checker uses PARI's level-one Hecke matrix, compares (20) to direct
factorials and explicit binary carries, checks all suffix bounds,
equality, multiplicities and
both sides of every empirical jump. For the 64 weights through 148
in this list it also compares the **actual characteristic polynomials**
on the level-two cusp and holomorphic spaces with the old, signed
middle and Eisenstein factors, and checks the ordered slopes.
The small weights below 12 have empty level-one cusp space.
At 14 the cusp polynomial is \(X^2-4096\), detecting an incorrect
choice of two equal signs. At 372 the last two increments test the
failure of a termwise maximum estimate.

These are finite checks. The results rest on the written proofs and
BC1. External mathematical review remains outstanding, especially of
the block induction in BC1, the suffix pairing and the lower-bound
family in (25). No publication, independent replay or formal verification
is claimed.
