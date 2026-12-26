# Two consecutive factorial moments in varying dimension

Write \(S=\sum_{i=1}^n x_i\) and \(\Lambda(x^\alpha)=\prod_i\alpha_i!\).
The coefficient field has characteristic zero. All three indices \(n,D,m\)
are integers, with \(n,D\ge2,\ m\ge1\). Put
\[
 f=S^D+c x_1S^{D-2}.
\]

**Theorem A (Finiteness at each top degree).** For every fixed \(D\),
only finitely many pairs \((m,n)\) can have both \(\Lambda(f^m)=0\)
and \(\Lambda(f^{m+1})=0\) for some \(c\). In particular there is an
order threshold depending only on \(D\), valid simultaneously in all
dimensions. A finite containing box is computable from \(D\). Its size
is not evaluated here.

**Theorem B (Degrees two through five).** For \(D=2,3,4,5\) there are no
such pairs. This assertion uses the finite certificate below.

**Theorem C (An explicit bound at each order).** The pair is
coprime whenever \((D-1)m+n\ge10^9m^2\). This holds also for the
moment polynomials with real \(D\ge2\). Thus at any fixed order the
integer degrees and dimensions that could fail are bounded together.

**Theorem D (Uniform finite reduction).** For integer degrees the pair
is coprime whenever \((D-1)m+n\ge10^{15}m\). Consequently all
triples \((D,m,n)\) that can fail lie in one computably bounded
finite set. This set has not been evaluated or exhausted.

The main arithmetic observation is that even a prime smaller than the
dimension can constrain a common factor. Enough prime powers force it
to divide a polynomial of degree \(D-2\). The possible nonreal limiting roots
stay outside the disc containing the zeros of the completed Laguerre
polynomial in the scaling limit. This makes its logarithmic derivative
accessible there. The lost low terms in the completion give a second
evaluation of the same exponential growth rate. Equality would make
the exponential of a nonzero algebraic number algebraic.

Theorem C uses a different argument. After a fractional linear change
of variable, a bound for the zeros of a binomial section survives
Gamma averaging. We compare the resulting equation to evaluation at
the means, controlling the imaginary part even close to the real axis.
Theorem D keeps the same root bound and controls an exact sum over
the shifts through the Wronskian of a section and its completion.
This removes the quadratic dependence on the order for integer degrees.

The shift and completion are adapted from the project notes
*The two-moment window for a flat top with a linear angular term* and
*Large orders for a flat top with a linear angular term in every dimension*.
All the needed reductions are proved below. The earlier finite computations
are not used. For comparison, Kuijlaars
and McLaughlin, [Theorem 7.1 and Corollary 7.3](https://arxiv.org/pdf/math/0204248),
study the full \(L_k^{(\alpha_k)}(kz)\) for real parameters with
\(-\alpha_k/k\to A>1\). Our completion has this form in the proportional
limit. Localization of its zeros alone does not address equality with
its discarded terms at two orders. The only imported quantitative prime
bounds used below are those of Dusart. No novelty or outside review is
claimed.

## Moment polynomials and the shift

Let \(r=D-1,\ M=m+n-1,\ q=rm+n,\ \sigma=M+q\) and use rising
factorials \((q)_k\). Write a plus subscript for replacement of \(m\)
by \(m+1\), holding \(n,D,c\) fixed. Then
\[
 P(c)=\sum_{k=0}^m\binom Mk(q)_k c^{m-k},\qquad
 \Lambda(f^m)=\frac{m!(q-1)!}{M!}P(c).
\]
Indeed \(\Lambda(x_1^i S^j)=i!(i+j+n-1)!/(i+n-1)!\), by expanding
or integrating against the density \(e^{-S}\) on the positive orthant.
The same integral is strictly positive on even powers of the nonzero
real polynomial \(f\) for real \(c\). Thus any common monic irreducible
factor \(g\) over the rationals has integer coefficients, even degree
\(d\ge2\), and no real roots. Coprimality over the rationals suffices
over every characteristic-zero field. Every root satisfies
\[
 \frac{n(Dm+n-1)}m \ \le |c|\le M q . \tag{1}
\]
Indeed the successive ratios of the descending coefficients are
\((M-k)(q+k)/(k+1)\), decreasing for \(0\le k<m\). The extreme ratios
bound the moduli by Eneström–Kakeya. To see the upper bound directly,
multiply by \(c-Mq\) and compare the leading term with the remaining
terms, all nonpositive in coefficient, using equality at \(c=Mq\).
Apply the same argument to the reciprocal for the lower bound.

Use the completion
\[
 H=\sum_{k=0}^M\binom Mk(q)_k c^{M-k}=c^{n-1}P+T,\qquad
 T=\sum_{i=0}^{n-2}\binom Mi(q)_{M-i}c^i .
\]
Define two sequences of polynomials \(a_j,b_j\) with initial pairs
\((a_0,b_0)=(1,-1),\ (a_1,b_1)=(-q,\sigma+1)\), both satisfying
\[
 x_{j+1}=(c-\sigma-j-1)x_j+c(q+j-1)x_{j-1}\quad(j\ge1).
\]
Set \(a=a_r,\ b=b_r\). Then
\[
 (-1)^r(q)_r H_+=(ca-\sigma b)H+cbH'. \tag{2}
\]
For a direct proof let \(X\) have density \(x^{q-1}e^{-x}/(q-1)!\)
on the positive half-line. Then \(H=E(X+c)^M\). The quantities
\(F_j=(-1)^j E[X^j(X+c)^{M+1}]\) satisfy the displayed recurrence
by integrating the derivative of \(x^{q+j-1}e^{-x}(x+c)^{M+2}\)
for \(j\ge1\). Write \(I_j=(-1)^j F_j\).
One obtains \(I_{j+1}=(\sigma+j+1-c)I_j+c(q+j-1)I_{j-1}\).
Also \(F_0=(c+\sigma)H-cH'\) and
\(F_1=-(\sigma+1)F_0+c(M+1)H\) by integration by parts.
These give (2) since \(F_r=(-1)^r(q)_r H_+\).
For \(r\ge2\), \(b\) has degree \(r-1\) and leading coefficient
\(M+1\), by the recurrence starting at
\(b_2=(M+1)c-(\sigma+1)(\sigma+2)\).

## Prime powers in the upper factorial interval

Call a prime usable if it divides some \(q+j,\ 0\le j\le m\),
and either \(p>Dm\) or \(q<p\le q+m\). In this section take
\(m\ge D\). Such a prime exceeds \(m+D-1\) and the index \(j\)
is unique. Put \(e=v_p(q+j)\), and let \(W\) be the product of
\(p^e\) over all usable primes, each counted once.

**Lemma (Divisibility at a usable prime).** If \(g\) exists, every
root of \(g\) is a \(p\)-adic unit and \(g\) divides \(b\) modulo
\(p^e\) for every usable prime. In particular, if
\[
 W > \max_{|c|\le Mq}|b(c)|, \tag{3}
\]
then \(g\mid b\) in \(\mathbb Z[c]\).

To prove this, the factors \(n,\ldots,n+m\) in the two binomial rows
are units. For \(p>Dm\) compare each with \(q+j\), the difference
lying between \(0\) and \(Dm\). The sole possible equality is
\(D=2,\ j=0,\ n+m=q\). For \(p>q\) the claim follows directly.
In the exceptional case the valuations of the descending coefficients
after the leading one are all \(e\) in each row, from \(q\) in the
lower rising factorial and from \(M+1=q\) in the upper binomial.
Positive root valuations are then \(e/m\) and \(e/(m+1)\), and there
are no unit roots. This already excludes \(g\).

Otherwise the valuations in the first row are zero through index
\(j\), then \(e\). In the second row they are zero throughout if
\(j<r\), and otherwise zero through \(j-r\), then \(e\).
Consequently a positive root valuation would have to be both
\(e/(m-j)\) and \(e/(m+D-j)\) whenever both exist. This follows by
requiring the minimum term valuation to occur twice. Thus every common
root is a unit.

Modulo \(p\), \(P=c^{m-j}G\), where
\(G=\sum_{k=0}^j\binom jk(-M)_k c^{j-k}\) by symmetry of
\((-M)_k(q)_k\). Its nonzero roots are simple since
\(cG''-(c-M+j-1)G'+jG=0\) by coefficient comparison. A repeated
nonzero root would annihilate every derivative through \(G^{(j)}=j!\).
Hence \(cP'\) is invertible modulo \(p\) in \(\mathbb Z[c]/g\)
and stays invertible modulo \(p^e\) by a finite geometric series.
Every coefficient of \(T\) and \((q)_r T_+\) contains \(q+j\).
Reducing (2) modulo \(g,p^e\) now gives \(c^n bP'=0\), as required.

In particular \(W^d\) divides the integer \(\prod_{g(\theta)=0}b(\theta)\)
by taking the norm of the remainder of \(b\) modulo the monic \(g\).
Under (3) the product must vanish, proving the lemma.

## Why the reduction works at all sufficiently large orders

We use [Dusart, *Estimates of some functions over primes without R.H.*](../../arithmetic/sources/dusart-primes-1002.0442v1.pdf),
Theorem 5.2 and Theorem 6.9 (6.6), in the forms
\[
 |\vartheta(x)-x|<0.2x/\log^2 x\quad(x\ge3594641),\qquad
 \pi(x)\le x/(\log x-1.1)\quad(x\ge60184).
 \tag{4}
\]
Here \(\vartheta\) sums the natural logarithms of primes. The estimates,
including their underlying finite computations, are imported.

For fixed \(D\) the recurrence bounds the right side of (3) by
\(C_D q^{2r}\) for a constant \(C_D\), since \(M\le q\).
For \(q\le A m\) with any fixed \(A\), the actual primes in
\((q,q+m]\) give \(\log W\ge m-o(m)\) by (4).
For larger \(q\) use the following deletion bound:
\[
 W\ge q^{m+1-\pi(Dm)}/m! . \tag{5}
\]
For each prime at most \(Dm\) dividing the interval product delete
one entry of highest valuation at that prime. Its valuation in each
survivor is bounded by the valuation of the distance from the deleted
entry. These distances multiply, over all other entries, to
\(j!(m-j)!\) for deletion at index \(j\). Hence the small-prime part
of the surviving product divides \(m!\). All remaining prime powers
contribute to \(W\). This proves (5), even when several primes call
for the same deletion.

For sufficiently large \(m\), \(m+1-\pi(Dm)-2r>0\). At \(q=A m\),
the logarithm of the right side of (5) divided by \(q^{2r}\)
is at least \(m(\log A-D-o(1))\), using \(m!\le m^m\) and (4).
Take \(A=e^{D+1}\) and use monotonicity in \(q\). Thus (3) holds
for all sufficiently large \(m\), uniformly in \(n\).

## The limiting shift

Suppose now that \(m\to\infty\) along failures with \(D\) fixed.
We have \(g\mid b\). For \(D=2,3\) the degree alone contradicts this,
so take \(D\ge4\). Choose a root \(c\) of each \(g\). Then
\(|c|=O_D(q)\): the polynomials \(q^{-r}b(qz)\) have bounded
coefficients by the recurrence, and leading coefficient
\((M+1)/q\ge1/r\). By (1), \(n/m\) is bounded. Pass to a subsequence
with \(n/m\to t\ge0,\ c/m\to C\), and set
\[
 B=1+t,\quad Q=D-1+t,\quad L=D+t,\quad U=B+Q=D+2t.
\]
Thus \(|C|\ge tL\). The limits \(A_j(z),B_j(z)\) of
\(m^{-j}a_j(mz),m^{-j}b_j(mz)\) satisfy
\[
 (A_0,B_0)=(1,-1),\quad (A_1,B_1)=(-Q,U),\qquad
 X_{j+1}=(z-U)X_j+QzX_{j-1}.
\]
In particular \(B_r(C)=0\), so \(C\ne0\).

**Lemma (Location of the limiting root).** \(C\) is nonreal and
\(|C|>U\).

Indeed, let \(\lambda,\mu\) solve \(x^2-(z-U)x-Qz=0\).
When they are distinct,
\[
 B_r(z)=\frac{(U+\mu)\lambda^r-(U+\lambda)\mu^r}{\lambda-\mu}.
 \tag{6}
\]
For negative real \(z\) the roots straddle \(-U\) and are both
negative, so the numerator cannot vanish. For \(z>0\) put
\(y=-\mu\) for the negative root. Then \(Q<y<U\),
\(z=y(U-y)/(y-Q)\) and \(\lambda=Q(U-y)/(y-Q)>0\).
There is no zero for odd \(r\). For even \(r\), equality in (6)
requires
\[
 B\,y^{r+1}(y-Q)^{r-1}= Q^r(U-y)^{r+1}.
\]
The two sides have derivatives of opposite strict signs, and \(z\)
has strictly negative derivative in \(y\). All positive zeros are
therefore simple. A real limit of the two distinct conjugate roots
\(c/m,\bar c/m\) would be a multiple root, by convergence of the
polynomials and their divided differences. This proves nonreality.

Now \(B_r(z)/U\) is the tridiagonal determinant of size \(r-1\)
with first diagonal entry \(Bz/U-U\), remaining entries \(z-U\)
on the diagonal and \(i\sqrt Q\sqrt z\) on both adjacent diagonals.
This follows by expansion, starting with \(B_2=Bz-U^2\).
Divide the matrix at \(C\) by \(\sqrt C\), taking the branch with
positive real part. Pair it against a unit null vector \(v\).
The off-diagonal part contributes only an imaginary number.
Taking real parts yields
\[
 |C|\big(1-Q|v_1|^2/U\big)=U.
\]
The first component cannot vanish by the successive rows. This gives
strict inequality.

## Keeping the discarded terms

At any common root of \(P,P_+,b\), the polynomial
\[
 R=(ca-\sigma b)T+cbT'-(-1)^r(q)_rT_+
\]
vanishes by (2). In addition \(c^{n-1}\mid R\) identically by (2).
It follows that only a bounded number of coefficients of the
discarded terms matter for this condition, however large \(n\) is.

Write \(z=c/m\), and denote the leading term of \(T\) by
\(E=\binom M{m+1}(q)_{m+1}c^{n-2}\). In \(T/E=\sum d_i z^{-i}\)
one has \(d_0=1\) and
\[
 d_i=\prod_{j=0}^{i-1}
 \frac{(n-2-j)(q+m+1+j)}{m(m+2+j)}.
\]
The formula also gives zero beyond the end of the sum.
Put \(A^{(m)}=m^{-r}a(mz),\ B^{(m)}=m^{-r}b(mz)\) and write
\([\ ]_{>0}\) for the strictly positive powers of \(z\). Exactly,
\[
 \frac R{E m^{r+1}}=
 \left[\sum_{i=0}^{r}d_i z^{-i}
  \left(zA^{(m)}-\frac{\sigma-n+2+i}{m}B^{(m)}\right)\right]_{>0}.
 \tag{7}
\]
Indeed \(T_+/E\) contributes no positive powers, and every power on
the left is positive by divisibility. Degrees in the parentheses
are at most \(r\).

For fixed \(i\), \(d_i\to(tL)^i\). With
\(G(z)=z A_r(z)-L B_r(z)\), the limiting right side is
\[
 \frac{z(G(z)-G(tL))}{z-tL},
\]
by applying the positive-power operation to each monomial.
The values \(tL A_j(tL)-L B_j(tL)\) start at \(BL,-BL^2\) and
satisfy the shift recurrence with characteristic root \(-L\).
Thus \(G(tL)=(-1)^r B L^D\). Since \(C\) is nonreal, (7) gives
\[
 C A_r(C)=(-1)^r B L^D.                                      \tag{8}
\]
The discriminant \((C-U)^2+4QC\) has its two zeros on \(|C|=U\).
Thus (6) applies. At a zero of \(B_r\),
\[
 C A_r(C)=(U+\mu)\lambda^r=(U+\lambda)\mu^r .
\]
Indeed \(A_r+B_r=B(\lambda^r-\mu^r)/(\lambda-\mu)\) and
\((U+\lambda)(U+\mu)=BC\). Multiplying the equal values gives
\[
 (-Q)^r C^D=B L^{2D}.                                        \tag{9}
\]

In particular \(t\) is algebraic and nonzero. To see this, eliminate
\(C\) between \(B_r(C)=0\) and (9) by their resultant in \(C\).
At \(t=0\) the degrees stay fixed, \(B_r\) is monic integral and
(9) requires \(C^D=D^{2D}/(1-D)^{D-1}\), a nonintegral rational
number. An algebraic integer cannot have this power. Thus the
resultant is a nonzero polynomial in \(t\) which does not vanish at
zero. Also \(C\) is algebraic by (9).

## The exponential rate outside the Laguerre disc

The zeros of \(H\) lie in \(|c|\le\sigma-1\).
Here is a short matrix proof. Put
\(G_k=\sum_{j=0}^k\binom kj(\sigma-k)_j c^{k-j}\).
Coefficient comparison gives
\(G_{k+1}=(c+\sigma-1-2k)G_k+k(\sigma-k)G_{k-1}\),
with \(G_0=1,\ G_1=c+\sigma-1\).
Hence \(H=G_M\) is the characteristic polynomial of the symmetric
tridiagonal matrix with diagonal \(2k+1-\sigma\), \(0\le k<M\),
and adjacent entries \(i\sqrt{k(\sigma-k)}\) at the edge \(k-1,k\).
For a unit eigenvector with \(\nu=\sum k|v_k|^2\), the eigenvalue
has real part \(2\nu+1-\sigma\) and imaginary part bounded in modulus by
\(2\sqrt{\nu(\sigma-1-\nu)}\) by Cauchy–Schwarz on the adjacent
entries. This proves the bound.

For \(|z|>U\), \(H'(mz)/H(mz)\) tends locally uniformly to \(h(z)\)
given by
\[
 zh^2-(z+U)h+B=0,\qquad h(z)\sim B/z\quad(z\to\infty).
 \tag{10}
\]
Indeed the partial fractions are locally bounded there for large \(m\),
as are their derivatives in \(z\). Every subsequential analytic limit
satisfies (10) by dividing
\(cH''-(c+\sigma-1)H'+MH=0\) by \(mH\) at \(c=mz\).
The differential equation follows by coefficient comparison.
The partial fractions give \(M/(mz)+O_D(|z|^{-2})\) uniformly near
infinity along the sequence (with a constant depending also on the
bound on \(n/m\)). This selects one solution, unique by analytic
continuation, proving convergence by normal families.

At \(z=C\) put \(h=h(C),\ u=Ch,\ w=t-u\). Neither \(h\) nor \(1-h\)
vanishes by (10), and all three quantities \(h,u,w\) are algebraic.
Integration of the real logarithmic derivative gives
\[
 \lim \frac1m\log |H(c)/m^M|
   =\Re u-B+B\log |B/h|-Q\log|1-h|.                          \tag{11}
\]
In detail, for variable \(z\) the differential of the right side is
\(\Re(h\,dz)\), since \(z-B/h+Q/(1-h)=0\).
Both normalizations agree at infinity after subtraction of
\(B\log|z|\) in the limit. Indeed for the finite polynomial the
difference from \((M/m)\log|z|\) is \(O(1/|z|)\) uniformly there by
the zero bound. Integrate first on any fixed exterior path from a
large radius to \(C\), use local uniformity for the moving endpoint,
then let the radius tend to infinity.

To use \(T\) for a growth rate we need only a polynomial loss.
The ratio of term \(i-1\) to term \(i\) in \(T\) is
\(i(\sigma-i)/((M-i+1)c)\). Its modulus increases up to \(i=n-1\)
since \(n-1<M<\sigma/2\). At that index it is at most \(m/(m+1)\)
by (1) and \((n-1)(Dm+n)\le n(Dm+n-1)\).
Write \(T/E=\sum_{k\ge0}e_k\xi^k\), where \(\xi=|c|/c\),
\(1=e_0\ge e_1\ge\cdots\ge0\), with zero padding.
Then
\[
 \Re((1-\xi)T/E)=\sum_{k\ge0}(e_k-e_{k+1})(1-\Re\xi^{k+1})
 \ge\frac{1-\Re\xi}{m+1}.
\]
In particular \((1-\Re\xi)/(2(m+1))\le |T/E|\le n\).
Nonreality of \(C\) and Stirling's formula on \(E\) now yield
\[
 \lim \frac1m\log |T(c)/m^M|
 =B\log B-t\log t+L\log L-Q\log Q-1+t\log|C|.                 \tag{12}
\]
From (10),
\[
 h=\frac{1+w}{L+w},\qquad C=\frac{(t-w)(L+w)}{1+w}.
\]
The two roots in (6) may be labeled
\(\mu=u-U,\ \lambda=C-u\). Then \(U+\lambda=B/h\).
Substituting in (8) gives
\[
 (1+w/L)^D=1+w.                                               \tag{13}
\]
Subtracting (12) from (11) and using \(H=T\) first gives
\[
 0=-\Re w+U\log|L+w|-L\log L-B\log|1+w|+t\log(t/|C|).
\]
Insert the formula for \(C\) and (13) to obtain
\[
 \exp(\Re w/t)=\left|\frac{1+w/L}{1-w/t}\right| .             \tag{14}
\]
The right side is algebraic. By Hermite–Lindemann, the exponential
of a nonzero algebraic number is transcendental (see the
[statement and proof development](https://isa-afp.org/browser_info/current/AFP/Hermite_Lindemann/outline.pdf),
§7.6, corollary `algebraic-exp-complex-iff`).
Thus \(\Re w=0\), and (14) with \(L>t>0\) forces \(w=0\).
This gives \(C=tL\), contrary to nonreality.

This excludes unbounded orders. Finally for fixed \(D,m\) as
\(n\to\infty\), \(P(n^2z)/n^{2m}\) tends coefficientwise to
\(J_m(z)=\sum_{k=0}^m z^{m-k}/k!\) and likewise at \(m+1\).
The limits are coprime since \(J_{m+1}-zJ_m=1/(m+1)!\).
Continuity of the resultant excludes unbounded dimensions at fixed
order. This proves the finiteness assertion of Theorem A.

## Computing a finite containing box

Here are details making the compactness argument effective. They
specify a terminating search. They do not predict a practical running
time.

First, the cutoffs up to and including (5) are effective. For example
use \(A=2^{2D+2}\), and majorize \(C_D\) by summing absolute
coefficients in the recurrence after inserting \(|c|\le q^2\),
\(M\le q,\ q\ge1\). On \(q\le Am\) use the explicit lower bound
\(m(1-0.2(2A+1)/\log^2 m)\) for \(\log W\), taking \(m\ge3594641\).
On \(q\ge Am\) use
\[
 \log A-\frac{D\log(Am)}{\log(Dm)-1.1}
 -\frac{(2r-1)\log(Am)+\log C_D}{m}>0
\]
with \(C_D\ge1\). This suffices at the lower endpoint and implies
a positive exponent of \(q\) in the comparison. The subtracted terms
decrease for large \(m\), as does
\((\log C_D+2r\log(Am))/m\) in the first test.
Search by doubling with outward bounds until the strict tests hold.
Likewise an integer \(K\) with \(|c|\le Kq\) at a root of \(b\)
comes from the absolute coefficient bounds on \(q^{-r}b(qz)\)
and the leading coefficient lower bound above. By (1),
\(t=n/m\le K\) since \(Dm+n-1\ge q\).
Thus \(|z|=|c/m|\le K(r+K)\).

For this search let \(v=1/m\), and use \(t,z\) for the actual scaled
values as well as coordinates of the closed box. Two necessary
equations are \(B^{(m)}(z)=0\) and vanishing of the right side of
(7). Include also
\[
 \frac{B^{(m)}(z)-B^{(m)}(\bar z)}{z-\bar z}=0
\]
expanded as a polynomial divided difference. These tests are rational
in \(v,t,\Re z,\Im z\), regular at \(v=0\) after scaling. At \(v=0\)
they force nonreality, \(|z|>U\), (8) and \(t>0\), by exactly
the limiting shift proof. The divided difference rules out a simple
real zero even on the closed box. Subdivide the bounded \((t,z)\)
box, using \(0\le v\le 2^{-j}\) at stage \(j\) and mesh tending
to zero. Discard boxes on which any equation excludes zero by rational
interval arithmetic. On the survivors certify fixed positive rational
lower bounds for
\[
 t,\quad |z|-U,\quad |\Im z|,\quad 1-\Re z/|z|.
\]
This succeeds at some stage, by compactness: otherwise nested
refinements or a convergent subsequence of undecided points give
a zero of the limiting tests violating a strict inequality.
Use these bounds on all further subdivisions. In particular we may
fix \(\rho<1\) rational above \(U/|z|\) there.

It remains to decide a strict inequality of rates with a rigorous
error. For the zeros \(\lambda_i\) of \(H\) put
\(s_k=v\sum_i(\lambda_i/m)^k\). Compute these expressions by Newton
identities from the monic coefficients
\(\binom Mj(q)_j/m^j\) for \(j\le k\).
The resulting Laurent polynomials in \(v\) with polynomial coefficients
in \(t\) have no negative powers. Indeed at each positive rational
\(t\), along multiples of its denominator they stay bounded by
\((1+t)U^k\) by the Laguerre disc. Thus every negative coefficient
vanishes on all those rationals. For \(m\ge J\),
\[
 \left|\frac1m\log |H(c)/m^M|-
 \left((1+t-v)\log|z|-\Re\sum_{k=1}^J\frac{s_k}{kz^k}\right)\right|
 \le\frac{(1+K)\rho^{J+1}}{(J+1)(1-\rho)}.
\]
At \(v=0\) the series gives the rate (11), by the uniform tail
and the polynomial limits, taking integer sequences approaching
any point in the exterior.

For \(T\), use the bounds for \(|T/E|\) before (12). For a factorial
\(k!\) in \(E\), replace \(m^{-1}\log(k!)\) by
\((k/m)\log m+(k/m)\log(k/m)-k/m\) with error at most
\((1+\log(k+1))/m\) by integral comparison. The factorial arguments
in numerator and denominator are \(M,q+m\) and \(m+1,n-2,q-1\)
respectively. The extra factor \(c^{n-2}/m^M\) cancels the remaining
\(\log m\) terms exactly. For sufficiently small \(v\), all the
ratios \(k/m\) are bounded away from zero on the retained boxes.
The total error is bounded by an explicit multiple of
\(v(1+\log(1/v))\), since \(n\le Km\) and \(1-\Re z/|z|\)
has a certified lower bound. This increasing function on \(0<v<1\)
can be bounded at the current upper endpoint. The continuous main
expression at \(v=0\) is (12).

Enumerate truncations \(J\), subdivision depths and precisions
together, imposing \(2^j\ge J\). Use ordinary rational enclosures
for square roots and logarithms, for instance bisection and the
series for \(2\operatorname{arctanh}((x-1)/(x+1))\) with geometric
tail for \(\log x\), \(x>0\). Stop when every box is excluded by an
equation or by disjoint rate intervals. A fixed sufficiently large
\(J\) and then sufficiently fine boxes must suffice: on the compact
limiting zero set the two continuous rates differ everywhere by
(14) and its contradiction, hence have a strictly positive minimum
absolute difference if the set is nonempty. The series tail is
uniform, and for fixed \(J\) interval widths of all finite expressions
tend to zero. This argument requires no quantitative transcendence
bound. For the remaining finitely many \(m\) compute the resultant
in \(n\), nonzero by the fixed-order limit, and use any rational
Cauchy root bound. This gives a computable box and hence a finite
decision procedure for each input \(D\).

## The exact small-degree argument

For \(m=1\) parity of the common factor suffices. For \(m=2\) it
would require \(P\mid P_+\). More generally normalize both constant
terms to 1 and put \(V=Dm+n-1\). Their coefficients of \(c^i\) are
\[
 l_i=\frac{m^{\underline i}}{(n)_i V^{\underline i}},\qquad
 l_i^+=\frac{(m+1)^{\underline i}}{(n)_i(V+D)^{\underline i}},
 \tag{15}
\]
with falling factorials underlined. A linear quotient requires
\(l_2^+-l_2-(l_1^+-l_1)l_1=0\). Multiplying by
\(n^2(n+1)V^2(V-1)(V+D)(V+D-1)/m\) and using \(Dm=V-n+1\)
gives instead
\[
 (n^2+nD-3n+1)V^2+(n^2+n(D-1)^2+D-2)V+(n^2-1)(D-1)>0 .
\]

### One prime tests every dimension at a fixed order

For \(3\le m<200\) at \(D=2,3,4\), and \(3\le m<500\) at \(D=5\),
use a prime \(p>D(m+1)\) with two properties.

1. For every residue of \(n\) the gcd modulo \(p\) after removing
   powers of \(c\) from both rows has degree at most one.
2. For every \(1\le s\le m\),
   \[
   (m+1)(Dm-2s+1)_D\ne(m+1-s)(Dm-s+1)_D\pmod p.              \tag{16}
   \]

We verify why (16) suffices for the missing roots. The upper and
lower coefficient products involve only the integers in
\([n,n+m]\) and \([q,q+m+D-1]\). Their union has at most one
multiple of \(p\). If it lies in the upper interval at \(q+j\)
with \(j\le m\), the proof of the prime-power lemma applies directly
(the only size conditions used there are \(p>Dm\) and \(p>m+D-1\)).
If \(j>m\) the lower row has unit constant term. At \(n+m\) alone
the same is true. The overlap \(n+m=q\) has already been treated.

Suppose then that \(p\mid n+s-1\), \(1\le s\le m\), with valuation
\(e\). In ascending order of powers, the unnormalized coefficients
in both polynomials have valuation \(e\) for \(i<s\), zero thereafter.
A common nonunit root \(\theta\) must have valuation \(e/s\).
In (15) evaluated at \(\theta\) only the constant term and term
\(s\) have valuation zero, all other terms have positive valuation.
Thus \(l_s^+/l_s\) reduces to 1. This ratio equals
\[
 \frac{m+1}{m+1-s}\frac{(V-s+1)_D}{(V+1)_D}.
\]
Substitute \(V\equiv Dm-s\) to contradict (16). All denominators
in the ratio are units. Thus every root of \(g\) would be a unit,
and property 1 contradicts \(d\ge2\).

### Long orders

Take \(2\le D\le4,\ m\ge200\) or \(D=5,\ m\ge500\).
It suffices to show
\[
                         W>100q^7.                           \tag{17}
\]
Indeed on \(|c|\le Mq\le q^2\) all of \(|b_1|,\ldots,|b_4|\)
are smaller than \(100q^7\). Use \(M+1\le q,\ \sigma+4\le3q\),
the previous formulas and
\[
 \begin{split}
 b_3={}&(M+1)c^2-2(M+1)(\sigma+2)c+(\sigma+1)_3,\\
 b_4={}&(M+1)\{c^3-(3\sigma-q+6)c^2+3(\sigma+2)_2 c\}
                 -(\sigma+1)_4 .
 \end{split}
\]
These follow by two more steps of the shift recurrence.
Thus \(g\mid b\). For \(D\le3\) this is impossible by degree.

For \(D=4,5\), use \(R\) of (7), divisible by \(c^{n-1}\).
We need only its top coefficients. Let \(e=[c^{n-2}]T>0\).
For \(D=4\), \(a_2=q(\sigma+2)\) and
\(a_3=q(M+1)c-q(\sigma+2)_2\), so
\([c^n]R=-(m+1)(M+1)e\), with no higher terms.
Then \(R/c^{n-1}\) is linear over the rationals and cannot vanish
at a nonreal common root.

For \(D=5\), \(a_4=q(M+1)(c^2-(2\sigma+6)c)+q(\sigma+2)_3\).
Consequently
\[
 \frac R{-(m+1)(M+1)e\,c^{n-1}}
       =c^2-5(3m+n+1)c+\text{constant}.
\]
In fact the coefficients of \(c^{n+1},c^n\) in \(R/((M+1)e)\)
are \(-(m+1)\) and
\[
 -q(2\sigma+6)+(q+m+1)(11m+5n+3)-(n-2)(q+m+1)
 =5(m+1)(3m+n+1).
\]
The last subtraction uses \([c^{n-3}]T/e=(n-2)(q+m+1)/(m+2)\),
with coefficient zero for \(n=2\). The nonreal pair in \(g\)
would therefore have sum \(5(3m+n+1)\). But the three roots of
\(b_4\) have sum \(11m+5n+3\), forcing the third root to be
\(-4m-2\). Every term of \(b_4\) is negative at that point.

### Proof of the prime product bound

Put \(X=2^{24},\ Y=2^{30}\). The following finite assertions
are checked by the program below.

* For \(200\le m<500\), \(X^{m-6-\pi(4m)}>100m!\).
  For \(500\le m<2^{17}\), \(Y^{m-6-\pi(5m)}>100m!\).
  Thus (5) proves (17) for \(q\ge X\) in the first range
  and for \(q\ge Y\) in the second.
* For \(m\ge200,\ q<X\), the program certifies \(W\ge2^{175}\),
  exceeding \(100q^7\). For \(200\le m<16384\) choose
  \(a=200\cdot2^i\) with \(a\le m<2a\). For \(a\le q<10a\)
  count actual primes in \((q,q+a]\). For \(10a\le q<X\)
  take the largest prime factor above \(10a\) of each integer of
  \([q,q+a]\) having one. Those primes are usable and distinct
  since \(Dm<10a\). For \(m\ge16384,\ q\ge16384\), count
  actual primes in \((q,q+16384]\). In each case sum
  \(\lfloor\log_2 p\rfloor\) for the selected primes.
* For \(500\le m<2^{17},\ X\le q<Y\), mark multiples of primes
  \(655360<p<X\). Each complete block of 250 consecutive integers
  starting at \(X+250j,\ j\ge0\), below \(Y+500\) contains at least
  12 marked entries. One such block fits in \([q,q+m]\), and a
  chosen prime from each of 12 distinct entries is usable and
  different from all the others since \(5m<655360\).
  Thus \(W>2^{19\cdot12}>100Y^7\).
* For \(m\ge2^{17},\ X\le q<2^{27}\), use the blocks of \(2^{16}\)
  consecutive integers starting at \(X+2^{16}j,\ j\ge0\), below
  \(2^{27}+2^{17}\). One fits in \((q,q+m]\) and each has at least
  nine primes. Thus \(W\ge2^{24\cdot9}>100q^7\).

It remains to consider \(q\ge2^{27},\ m\ge2^{17}\).
For \(q\le1500m\) use the row \(\eta_2=0.05,\ x_2=122568683\)
of Dusart's Theorem 5.2 in place of the first estimate in (4).
Since \(\log q>18\),
\[
 \log W\ge\vartheta(q+m)-\vartheta(q)
 > m-0.05\cdot3001m/18^2>m/2>\log(100(1500m)^7).
\]
The last comparison holds at \(2^{17}\) and increases in margin.
If \(q\ge1500m\), set \(k=m-6-\pi(5m)\), positive by (4).
By (5) and \(m!\le((m+1)/2)^m\), it suffices to have
\(k\log(1500m)>m\log((m+1)/2)+\log100\).
After division by \(m\) it suffices that
\[
 \log\frac{3000m}{m+1}>
 5\frac{\log(1500m)}{\log(5m)-1.1}+
 \frac{6\log(1500m)+\log100}{m}.
\]
The left side exceeds \(8\). The right side decreases and is
below \(7.78\) at \(2^{17}\). This finishes (17) and Theorem B.

## A simultaneous bound at every order

We now prove Theorem C. This argument uses only the moment formula
and positivity from the first section. It also works for real \(D\ge2\)
in the polynomial pair, since the radial integral defining the moment
then uses \(\Gamma(q)\) in place of \((q-1)!\).
To spell this out, \(x_i=S u_i\) separates the radial density
\(S^{n-1}e^{-S}\) from uniform simplex measure. The simplex integral
of \(u_1^i\) is \(i!/(i+n-1)!\) by applying this substitution to
\(x_1^i\). Expanding \(f^m\) now gives the same formula and even-order
positivity. Take \(m\ge2\), as a common zero for \(m=1\) is impossible.

Suppose that \(q\ge10^9m^2\) and a common nonreal root \(c\) exists.
Let
\[
 z=q/c,\quad w=z/(1+z),\quad R_0=m/(M-1),\quad W_0=w/R_0,\qquad
 F(z)=\sum_{k=0}^m\binom Mk z^k.
\]
At the two orders let \(X\) have the Gamma distribution of scale one
and shape \(q\) and \(q+r\), respectively. Denote the two expectations
by \(E_0,E_1\) and set \(y=X/q-1\) in both. The means of \(y\)
are 0 and \(\delta=r/q\le1/m\). The lower equation reads
\(E_0 F(z(1+y))=0\).

First \(|W_0|\le1\). For the unaveraged section compare
Janson and Norfolk, [proof of Theorem 2.1, (2.5)](https://arxiv.org/pdf/0903.3866).
Here the same outer bound survives the Gamma average.
Multiplying by \((1-w)^m\), the transformed lower polynomial has
the same coefficients through degree \(m\) as
\[
 (1-w)^{-(n-1)}E_0(1+wy)^M
\]
by completing the binomial before truncation. All moments of \(y\)
here are nonnegative since its moment generating function is
\(\exp(q\sum_{k\ge2}(s/q)^k/k)\). In each summand with a fixed
power \(w^i\) from the expectation, the ratio of coefficient \(j-1\)
to coefficient \(j\) for \(i\le j\le m\) is
\((j-i)/(n-2+j-i)\) for \(j>i\), and zero at \(j=i\).
It is at most \(R_0\). Summing and applying the upper root bound
as in (1) proves the claim.

### An equation with a controlled imaginary part

Write \(K=(M-m)\binom Mm\) and
\[
 J(y)=(1+wy)^M\int_0^y\frac{(1+s)^m}{(1+ws)^{M+1}}\,ds.
\]
The following is a polynomial identity:
\[
 F(z(1+y))=(1+wy)^M F(z)-\frac{Kz^{m+1}}{1+z}J(y).
\]
Indeed \((1+z)F'(z)-MF(z)=-Kz^m\) by coefficient comparison.
Integrate after multiplying by the integrating factor. The substitution
\(s/(1+ws)=uy/(1+wy)\) in \(J\), first for real parameters near
zero and then by polynomial continuation, gives
\[
 J(y)=y\int_0^1(1+y(w+(1-w)u))^m
                     (1+wy(1-u))^{M-m-1}\,du.
\]
The upper section is \((1+z)F(z)+K z^{m+1}/(m+1)\) by Pascal's rule.
Thus eliminating \(F(z)\) between the two averaged equations gives
\[
 \mathcal D(W_0)=
 E_1\left[\frac{(1+y)^{m+1}}{m+1}-(1+wy)J(y)\right]
 + E_1(1+wy)^{M+1}\frac{E_0 J(y)}{E_0(1+wy)^M}=0.             \tag{18}
\]
We bound the denominator away from zero in the error estimate. Replacing the
variables by their means gives the comparison function
\[
 \mathcal D_0(W_0)=\frac{(1+\delta)^{m+1}}{m+1}
 -\int_0^\delta (1+s)^m
       \left(\frac{1+w\delta}{1+ws}\right)^{M+1}\,ds .
\]

On \(|W_0|\le1\), if \(\delta\le1/(10m)\) the integral is at
most \(\delta\exp(m\delta+(M+1)R_0\delta)\le e^{0.4}/(10m)\)
in modulus. Here the maximum modulus of the fractional linear
ratio is \((1+R_0\delta)/(1+R_0s)\) by direct squaring.
Thus \(|\mathcal D_0|>1/(2m)\).

Otherwise let \(v_s=(1+w\delta)/(1+ws)\). Its range is a disc
of center \((1-R_0^2\delta s)/(1-R_0^2s^2)\) and radius
\(R_0(\delta-s)/(1-R_0^2s^2)\), as follows by solving for \(w\).
Consequently \(|\arg v_s|\le\arcsin(1/(M-1))\),
\(|v_s|\ge1-1/(M-1)\) and
\[
 (M+1)|\arg v_s|\le 2\pi/3,\qquad
 |v_s|^M\ge1/8,\qquad
 |\Im v_s|\ge\frac49 R_0(\delta-s)|\Im W_0|.
\]
For the angle use \(\arcsin x\le\pi x/3\) for \(0\le x\le1/2\).
The modulus bound follows from monotonicity of \((1-1/k)^k\)
for \(k\ge2\) and \(1-1/k\ge1/2\).
The imaginary parts of \(v_s^{M+1}\) all have the same weak sign,
and the absolute values of those imaginary parts are at least
\((M+1)|v_s|^M|\Im v_s|/3\) by concavity of sine up to \(2\pi/3\).
Integration yields
\[
 |\Im\mathcal D_0|\ge\frac{m\delta^2}{108}|\Im W_0|
 >\frac{|\Im W_0|}{10800m}.                                  \tag{19}
\]

### The centered error

On the larger disc \(|W_0|\le3/2\), each of the polynomials
\((1+wy)^M,(1+wy)^{M+1},(1+y)^{m+1}\) is majorized coefficient
by coefficient in absolute value by \(\exp(4my)\), since
\((M+1)|w|\le3m\). Both \(J(y)\) and \((1+wy)J(y)\)
are majorized by \(y\exp(4my)\), using the polynomial integral
and \(|w+(1-w)u|\le1+|w|\).

For either mean \(d=0,\delta\), let
\[
 \Phi(s)=E\exp(s(y-d))=
 \exp\left((1+d)q\sum_{k\ge2}(s/q)^k/k\right).
\]
The centered moments are nonnegative. At \(s=4m\),
\(\log\Phi(s)\le (1+d)s^2/(2q(1-s/q))\le24m^2/q\),
so \(\Phi(s)-1\le48m^2/q\) and
\(\Phi'(s)=\Phi(s)(1+d)s/(q-s)\le24m/q\).
Thus the error of replacing an expectation by evaluation at \(d\)
is bounded, for the two majorants respectively, by
\[
 e^{4md}(\Phi(4m)-1),\qquad
 e^{4md}\{d(\Phi(4m)-1)+\Phi'(4m)\}.
\]
Indeed expansion at \(d\ge0\) preserves the majorization and the
constant term cancels. In particular \(|E_0(1+wy)^M|\ge1/2\),
\(|E_0J(y)|\le24m/q\), and \(|E_1(1+wy)^{M+1}|<56\).
In (18) the first term inside the brackets incurs error at most
\(55\cdot48m/q\), the second at most \(55\cdot72m/q\).
The quotient contributes at most \(56\cdot48m/q\). Hence
\[
 \sup_{|W_0|\le3/2}|\mathcal D-\mathcal D_0|<10000m/q .
\]
By Cauchy's derivative estimate the derivative of this error is
bounded by \(20000m/q\) on the unit disc. Since the error is real
on the real diameter, its imaginary part is bounded by
\((20000m/q)|\Im W_0|\) by vertical integration. This is strictly
smaller than (19) under the assumed lower bound on \(q\).
The absolute error also excludes the small-\(\delta\) case.
Thus (18) is impossible, proving Theorem C.

## A uniform cutoff in the top degree

We prove Theorem D. The key is to follow the section through the
\(r\) successive unit shifts of the Gamma shape. We keep its Wronskian
with the full polynomial. After the same fractional linear change as
in Theorem C, a first order equation bounds the Wronskian relative to
the full polynomial, even when \(m^2/q\) is large.

Suppose \(q\ge10^{15}m\). For \(m<10^6\) Theorem C applies directly.
Hence assume \(m\ge10^6\), and set
\[
 \epsilon=10^{-6},\qquad \ell=m/q\le10^{-15},\qquad \lambda=r\ell\le1.
\]
At a common root put \(x=1/c,\ w=qx/(1+qx),\ W=w/R_0\) with
\(R_0=m/(M-1)\) as before. By the transformed section bound in
Theorem C, \(|W|\le1\), and \(W\) is nonreal.

### The unit shifts

For \(0\le j\le r\), set \(s_j=q+j\). In calculations at a single
index abbreviate \(s=s_j\) and use the polynomials
\[
 H_j=\sum_{k=0}^M\binom Mk(s)_k x^k,\qquad
 G_j=\sum_{k=0}^m\binom Mk(s)_k x^k,
 \qquad L_j=K(s)_{m+1},\qquad K=(M-m)\binom Mm .
\]
Thus \(H_j\) is the reciprocal completion at shape \(s\). Write
\(\partial=x\,d/dx\), and put
\[
 h_j=\partial H_j/H_j,\quad
 V_j=\frac{G_j\partial H_j-H_j\partial G_j}{L_j x^{m+1}},
 \qquad F_j=\frac{V_j}{(1-w)H_j}.
\]
In fact \(V_j\) is a polynomial of degree at most \(M-1\).
The terms with both indices at most \(m\) cancel in its numerator.
The differential operator
\(x\partial^2+(1+(s-M)x)\partial-Msx\) sends \(H_j\) to zero
and \(G_j\) to \(-L_jx^{m+1}\) by coefficient comparison.
Subtract the two equations after cross multiplication to obtain
\[
 (1+(s-M+m+1)x+x\partial)V_j=H_j.                            \tag{20}
\]
As \(\partial=(1-w)W\,d/dW\) and \(x=w/(q(1-w))\), this gives
\[
 F_j+\frac wq\left((j-n+2+h_j-w)F_j+(1-w)W F_j'\right)=1,     \tag{21}
\]
where the prime is differentiation in \(W\).

Put \(B_j=G_j/(L_j x^{m+1})\). The identity
\(s G_{j+1}=(s+\partial)G_j\) gives
\[
 B_{j+1}=\frac{s_j+h_j}{s_j+m+1} B_j
             -\frac{(1-w)F_j}{s_j+m+1}\qquad(0\le j<r).
\]
The lower moment gives \(B_0=0\). By Pascal's rule the upper one
gives
\[
 0=G_r+x(s_r+\partial)G_r+\frac{L_r x^{m+1}}{m+1}.
\]
Substitute the recurrence to find that a common root requires
\[
 \begin{split}
 \frac{m}{m+1}=\mathcal E(W)
  &:=\ell w F_r+
       \left(1+\frac{(r+h_r)w}{q}\right)
       \sum_{j=0}^{r-1}\ell\,\frac{q F_j}{s_j+m+1}
                   \prod_{i=j+1}^{r-1} X_i,\\
 X_i&=\frac{s_i+h_i}{s_i+m+1}.
 \end{split}                                                  \tag{22}
\]
We justify all divisions by \(H_j\) next.

### Bounds for the completed polynomial

The tridiagonal matrix used for (10), now at \(\sigma=M+s\),
shows that the \(M\) zeros \(\xi\) of \(c^M H_j(1/c)\) satisfy
\[
 |\xi+s|\le M+2\sqrt{M(s+M)},\qquad \sum \xi=-Ms.
\]
Indeed adding \(sI\) leaves diagonal entries of absolute value
at most \(M\), and we use the maximum absolute row sum. Define
\[
 A_j(W)=(1-w)^M H_j(x)=\prod_\xi(1-\alpha_\xi W),\qquad
 \alpha_\xi=R_0(1+\xi/q).
\]
We have \(M\le q,\ MR_0=m+R_0\le2m,\ s+M\le3q\).
Consequently
\[
 \max|\alpha_\xi|\le 1/m+2\ell+2\sqrt{6\ell}<1/100,\qquad
 \left|\sum\alpha_\xi\right|\le 2m\epsilon,\qquad
 \sum|\alpha_\xi|^2\le6/m+156m\ell\le m\epsilon .
\]
For the last estimate square the three summands in
\(R_0(1/m+M/q+2\sqrt{3M/q})\) and multiply their sum by \(3M\).
In particular \(A_j\) has no zeros on \(|W|\le4\).
The formulas for \(F_j\) and \(h_j\) extend across \(w=1\),
using the degree bound on \(V_j\) and
\[
 h_j=Mw+(1-w)W A_j'/A_j .
\]
For a power series in \(W\) use the sum of absolute coefficients
weighted by \(2^k\) in degree \(k\), denoted by \(\|\cdot\|_2\).
Expanding the logarithmic derivative, the linear term in
\(W A_j'/A_j\) costs at most \(4m\epsilon\) and higher terms
at most \(4m\epsilon/(1-2/100)\). Thus
\[
             \|h_j-mW\|_2\le30m\epsilon,\qquad
             \|h_j\|_2\le3m.                                  \tag{23}
\]

### Bounds for the Wronskian

To bound the high coefficients of \(F_j\), first observe that
\[
 0\le [x^k]V_j \le \binom{2M}k (6q)^k.
\]
Indeed take indices \(a=m+1+i\) from \(H_j\) and \(b\le m\)
from \(G_j\), with \(i+b=k\). After division by \(L_j\) the
factor from differentiation and the first binomial normalization
is \((a-b)/(m+1)\le1+k\le2^k\). The ratio
\(\binom Ma/\binom M{m+1}\) is at most \(\binom Mi\) by counting
extensions of subsets. The \(k\) remaining rising factors are
at most \(3q\) each. Sum over \(i+b=k\).
Thus for \(|W|\le4\),
\[
 |(1-w)^{M-1}V_j|\le(1+4R_0)^{M-1}(1+24R_0)^{2M}\le e^{104m}.
\]
Also \(|A_j|^{-1}\le\exp(8\sum|\alpha_\xi|)\le e^{96m}\)
since \(|\alpha_\xi|\le6R_0\). Cauchy's coefficient bound on
this disc shows that the contribution of degrees above \(J=500m\)
to \(\|F_j\|_2\) is at most \(e^{200m}2^{-J}<\epsilon\).

In the quotient by \(W^{J+1}\) the same weighted norm of the
truncation is submultiplicative and \(W\,d/dW\) has norm at most
\(J\). The operator added to the identity in (21) has norm there
at most
\[
 \frac{2R_0}q\big(r+n+2+3m+2+3J\big)
 \le 2/m+3010m/q+8/q <3\epsilon
\]
using \(nR_0\le m\). Hence in the quotient
\(\|F_j-1\|_2\le3\epsilon/(1-3\epsilon)\).
Restoring the tail proves
\[
                  \|F_j-1\|_2\le5\epsilon.                   \tag{24}
\]

### An integral separating the two orders

On \(|W|\le2\) compare the right hand side of (22) to
\[
                    I(W)=\int_0^\lambda e^{u(W-1)}\,du.
\]
We give explicit error estimates. By (23),
\[
 |X_i-1-\ell(W-1)|\le 40\epsilon\ell,
 \qquad |X_i-e^{\ell(W-1)}|\le41\epsilon\ell.
\]
For the first inequality use
\(X_i-1=(h_i-m-1)/(s_i+m+1)\) and
\((i+m+1)/q\le1/m+2\ell\). The exponential remainder is at most
\(9\ell^2 e^{3\ell}/2\). Both factors being compared have modulus
at most \(e^{4\ell}\). Telescoping therefore gives
\[
 \left|\prod_{i=j+1}^{r-1} X_i-e^{(r-1-j)\ell(W-1)}\right|
 \le41\epsilon r\ell e^4<2300\epsilon .
\]
By (23) and (24) the two multipliers \(1+(r+h_r)w/q\) and
\(qF_j/(s_j+m+1)\) differ from 1 by at most \(3\epsilon\)
and \(7\epsilon\) respectively. Their combined error costs at most
\(11\epsilon e^4\) after summation since \(r\ell\le1\).
The separate term \(\ell wF_r\) costs at most \(4\ell\).
The resulting left endpoint sum for the integral has error
at most \(3e^3\ell\) by the derivative in \(u\). In total
\[
             \sup_{|W|\le2}|\mathcal E(W)-I(W)|<4000\epsilon .
\]

On \(|W|\le1\), if \(\lambda\le1/2\) then \(|I|\le1/2\),
contradicting (22). Otherwise,
\[
 |\Im I(W)|\ge\int_0^\lambda e^{-2}\frac{u|\Im W|}{2}\,du
 >\frac{|\Im W|}{128}
\]
for nonreal \(W\). The integrand has constant imaginary sign and
\(|\sin v|\ge |v|/2\) for real \(|v|\le1\).
As in Theorem C, Cauchy's derivative estimate followed by vertical
integration bounds the imaginary error by \(4000\epsilon|\Im W|\),
strictly smaller. This contradicts (22), proving Theorem D.

There are now only finitely many integer degrees left, and for each
one Theorem A gives an algorithm for finding a finite box. The union
is computably bounded. Within it, ordinary polynomial gcds over the
rationals decide the question exactly. This is a finite reduction.
The cutoff is very large and the test over the union has not been run.

## Finite evidence and limits

Run from the root with CPython 3.12.3, python-flint 0.9.0 and
NumPy 1.26.4.

```sh
.venv/bin/python research/factorial/image-rigidity/flat_top_uniform_dimension.py
```

The [checker](flat_top_uniform_dimension.py) compares (2) and (7)
with direct integer polynomial expansions at all 60 combinations of
\(m=1,3,10\), \(n=2,3,7,15\) and \(D=2,3,4,5,9\), including the
leading coefficients used at degrees four and five. These controls passed.
They play no role in the proof of Theorem A.
For Theorem B the program searches by trial division
for the first successful prime below 3000 for each of the 1088 short
cases. It computes the polynomials by the ratios of the descending
coefficients, with denominators \(1,\ldots,m+1\) inverted modulo \(p\),
and takes finite-field gcds. Direct binomial expansion checks that
recurrence in both rows at \(D=4,m=3,p=23\). The negative control
\(D=4,m=2,s=2\) gives equality in (16) and the test rejects \(p=17\).
For the long orders the sieves use Eratosthenes up to \(X+16384-1\) and
\(2^{27}+2^{17}-1\).
Overwriting in increasing order keeps the largest eligible factor.
For the 250-entry blocks, chunks of 500000 blocks keep the memory
bounded. Marking starts at the first multiple in each chunk. The integer
prefix sums are below \(25(X+16384)<2^{63}\), and the
power comparisons use arbitrary-precision integers. There is no
floating-point test. The internal run checked 40881, 61669, 81449 and 629543
residues for the successful primes at the four degrees respectively.
The largest selected primes were 401, 607, 809 and 2503. All deletion
inequalities passed. The minimum bit sums were 220 and 220 in the
two dyadic tests and 21413 for the long prime-only test. The additional block minima
were 23 marked entries and 3404 primes respectively. There has
been no independent replay, formalization or external review.

For \(n=1\) the polynomial is \(x^{D-1}(x+c)\), already included
in the univariate result. For \(n\ge3,\ D\ge6\) the all-order
assertion remains open beyond the established ranges. Theorems A and D
bound all possible failures together. What remains is to exclude
the finite exceptional set or find a genuine failure. One possible
shortcut is to eliminate \(c\)
between \(b\) and the analogue of \(R/c^{n-1}\), keeping the
multiple-root condition on the resultant in \(n\) forced by the
conjugate pair. The two-variable theorem and the earlier explicit
large-degree estimates remain useful in their own ranges.
