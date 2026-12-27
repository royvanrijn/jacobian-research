# How long can a genuine factorial frequency stay small?

The [distant run count](ERDOS_404_DISTANT_RUNS.md) leaves open
whether the prescribed units linking the runs are exceptional.
Here we keep **every intervening factorial multiplier**. We obtain
a deterministic exclusion for a range of phase sizes, and examples
with genuine units showing how long that exclusion can take.

Write \(p=257\). Use \(R=19,19^3,19^9,\ldots\),
\(R\le r<R^3\), \(W=p^{\lceil9\log_p R\rceil}\), and
\(p^r\mid N>0\). Put \(v=v_p(N)\), \(A=N-W\),
\(J(j)=v_p(j!)\), \(D=J(W-1)\). Choose any \(R\le t\le r\)
and a unit \(z\bmod p^{D+t}\). For a run starting at
\(m=N-c-1\) in the first half of the window, set
\[
 a=m+1=N-c,\quad u=t+J(c),\quad q=p^u,\quad
 y_j=\left\langle \frac{z(m+j)!}{p^{D+t}A!}\right\rangle .
\]
Brackets take centered representatives in turns. We have
\(W/2-O(1)\le c<W,\ u\sim c/(p-1)\), and \(y_0\) has exact
denominator \(q\). Indeed \(W<p^r\) and \(v_p(N-i)=v_p(i)\)
for \(1\le i\le W\). All logarithms are natural unless indicated.

The length that matters will be
\[
 L=\max\left\{
       \frac{u}{v}\frac{\log W}{\log(2+u/v)},\
       \frac{\min(v,u)\log p}{\log W}
       \right\}.                                                \tag{1}
\]
For each fixed \(\epsilon>0\), every run of
\(\lceil(1+\epsilon)L\rceil\) sites has a phase larger in magnitude
than \(\exp(-C_\epsilon\sqrt{W\log W})\) for large \(R\). In fact
a matrix of the phases has rank at least a positive fraction of the
run length **without any size assumption**. This applies to every
prescribed boundary including higher valuations and every fine
character.

* At \(v=r\), the length is of order \(W/r\). At each prescribed
  offset there exist boundaries of this exact valuation and a unit
  frequency passing the small phase test for
  \(\lfloor(1-\epsilon)L\rfloor\) consecutive sites.
* At \(v\ge u\), the sharp length is \(u\log p/\log W\).
  The estimate below also tracks the last partial group of \(v\)
  digits when \(v\) is large and below \(u\).

The cutoff is very small. A [missed binary target under the earlier
cover hypothesis](ERDOS_404_RECIPROCAL_DEFICIT.md#the-arithmetic-test-has-to-link-different-intervals)
allows total distance \(W^{0.63+o(1)}\). The rank conclusion thus
restricts any such path, while the size conclusion alone leaves
room for it. No change of physical weights, payment choices or
earlier covers is assumed in the proofs here.

## The product of integer evaluations

Write \(R_0=1,\ R_j(X)=X(X+1)\cdots(X+j-1)\). For \(H\) sites
define a rational functional \(\ell(R_j)=y_j\) for \(0\le j<H\).
For \(1\le d<H/4\) use the matrix
\[
             B_{ij}=\ell(X^iR_j),\qquad
          0\le i\le d,\quad 0\le j<H-d.                         \tag{2}
\]
The starting point is the rising-factorial functional and small
minor argument in [Short consecutive products cover every residue,
Section 1](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/hankel/).
Its run lemma allows nonunits and gives length at most
\(3d+d(4d+1)(1+\log_2 q)\) at its stated cutoff. Its subset-sum
theorem assumes unit terms and a longer segment. Here we use all
columns of (2) at once. Complementary minors let us charge the
whole product of **primitive integer** evaluations to a single
denominator. They account even for a nonmonic primitive polynomial
and for losses of rank along the interval.

**Lemma (Product from a rank loss).** Suppose \(y_j\ne0\),
\(|y_j|\le 1/2\), \(y_0\) has exact denominator \(q\), and
\(y_{j+1}\equiv(a+j)y_j\bmod1\) on the run, with \(a\) integral.
If (2) has rank below \(d+1\), put \(T=H-3d\).
There are a product \(P\) of at most \(d\) factors \(X+j\), \(0\le j<T\),
with repetitions allowed, and a primitive integer polynomial \(f\) of
degree \(s\ge0\) with \(\deg P+s\le d\), such that
\[
 q\mid P(a)f(a),\qquad
         1\le\prod_{j=0}^{T-1}|f(-j)|
                  \le q\,s!\,(2H)^{ds}.                      \tag{3}
\]

**Proof.** Integrality in the rising basis gives
\[
       \ell(U)\equiv y_0 U(a)\pmod1
           \qquad(U\in\mathbb Z[X],\ \deg U<H).               \tag{4}
\]
Consequently any square minor formed from entries
\(\ell(U_i V_j)\) with integral test polynomials and these degrees
has denominator dividing \(q\). The fractional part matrix is
congruent to a rank-one outer product times \(y_0\). In the
multilinear expansion at most one column can use that product.

A row dependence in (2) gives a monic rational polynomial \(G\)
of degree \(k\le d\) with \(\ell(G X^j)=0\) for \(j<H-d\).
Here \(k\ge1\) since \(y_0\ne0\). Use this recurrence and the first
\(k\) monomial moments to extend to a functional \(\Lambda\) on
all rational polynomials. It agrees with \(\ell\) at least through
degree \(H-d-1\), by successive monic division. Let \(G_0\) be
the monic generator of the ideal of polynomials \(U\) such that
\(\Lambda(UV)=0\) for every \(V\). It divides \(G\).
Take \(P\) to be the product of **all** the linear factors
\(X+j\) of \(G_0\) for \(0\le j<T\), including their full
multiplicities. Let \(f\) be the primitive integer multiple of
\(G_0/P\) with positive leading coefficient. Now
\(\ell(Pf)=0\), proving the divisibility by (4). If \(f=1\)
this already proves (3). Otherwise \(s\ge1\) and
\(f(-j)\ne0\) at every indicated step.

Use the \(s\) by \(T+s\) matrix
\[
             M_{ij}=\Lambda(P X^i R_j),
        \qquad 0\le i<s,\quad 0\le j<T+s .
\]
Its entries agree with the original functional since the largest
degree is at most \(T+2d-2\). The first \(s\) columns are
independent. Indeed the annihilator of \(V\mapsto\Lambda(PV)\)
is generated by \(f\) over the rationals. A dependence would
give a nonzero polynomial of degree below \(s\) annihilating the
first \(s\) moments, hence all of them by division by \(f\).

The coefficient rows of \(R_j f\), \(0\le j<T\), in the rising
basis give a \(T\) by \(T+s\) matrix \(C\) spanning the kernel of
\(M\). These rows stay independent modulo **every** prime by
primitivity of \(f\), independence of the monic \(R_j\), and
injectivity of multiplication by a nonzero polynomial over a
field. Thus the gcd of the maximal minors of \(C\) is one.

For every set \(I\) of \(s\) columns,
\[
                 q\det M_I=\pm b\det C_{I^c}                   \tag{5}
\]
with a single nonzero integer \(b\). For proportionality over
the rationals reduce the two matrices by row operations to
\([I_s\ U]\) and \([-U^{\mathsf T}\ I_T]\). Complementary
minors then expand to the same minor of \(U\) up to sign.
The left sides of (5) are integers by (4), so the gcd gives
integrality of the proportionality constant.

Take the **last** \(s\) columns of \(M\). The first \(T\)
columns of \(C\) are triangular with diagonal \(f(-j)\),
by expanding \(R_j f\) in \(R_j,R_{j+1},\ldots\) and evaluating
after division by \(R_j\) at \(-j\). This proves the product
bound since each entry of \(M\) has absolute value at most
\((2H)^d\). Indeed \(X R_j=R_{j+1}-jR_j\), and each of the
at most \(d\) factors in \(P X^i\) increases coefficient
one-norm by at most \(2H\) on the degrees used here. \(\square\)

## Deterministic rank and phase bounds

**Theorem (Rank at the prescribed boundary).** Fix \(0<\epsilon<1\)
and \(H=\lceil(1+\epsilon)L\rceil\) in (1). For some
\(\delta_\epsilon>0\), for all sufficiently large \(R\),
matrix (2) has full row rank for every
\(1\le d\le\delta_\epsilon H\), uniformly in \(m,t,z,N\) above.

**Proof.** Otherwise take a sequence of failures with \(d=o(H)\).
We have
\[
       \sqrt{W/\log W}\ll_p H\ll_p W/\log W .
\]
For \(v\le u\) use the geometric mean in (1) for the lower bound,
and \(v\ge r\gg_p W^{1/9}\) for the upper. For \(v>u\) the
second term dominates. In particular \(H=o(W)\). No factor
\(a+j=N-(c-j)\) of the product \(P(a)\) can have valuation
exceeding \(\log_p W\). Thus (3) gives
\[
              v_p(f(a))\ge u-d\log_p W=(1-o(1))u .            \tag{6}
\]
In particular \(s\ge1\). This is where a polynomial consisting
entirely of factors lost inside the run is excluded.

We bound both the degree and the size of the coefficients at
the **actual shift** \(-c\). From \(0,\ldots,T-1\) discard an
index nearest to \(-\lambda\) for each complex root \(\lambda\)
of \(f\). Discard extra indices if needed to leave \(B=T-s\)
indices. For each root the \(i\)-th remaining distance in
increasing order is at least \(i/2\), since a disk of radius
\(x\) contains at most \(2x+1\) integers. The omitted values
of \(f\) are nonzero integers. From (3) we get
\[
 s\log(B!/2^B)\le \log q+O(sd\log H),
 \qquad
 s\le(1+o(1))\frac{\log q}{H\log H}.                           \tag{7}
\]
Indeed \(B\sim H\), so the error can be absorbed on the left.

Put \(C_*=\|f(X-c)\|_1\) in the monomial basis.
For each remaining distance \(x=|\lambda+j|\),
\[
 \frac{x}{1+|\lambda+c|}\ge \frac{x}{1+W+x}.
\]
In sorted order the right hand side is at least \(i/(6W)\).
Also \(C_*\le |\operatorname{lc}(f)|\prod_\lambda(1+|\lambda+c|)\).
Multiply over the remaining indices and roots to obtain
\[
 C_*^B (B!/(6W)^B)^s \le q\,s!\,(2H)^{ds}.
\]
By (7) and \(d=o(H)\) this gives
\[
 \log C_*\le (1+o(1))\,\frac{\log q}{H}
                       \frac{\log W}{\log H}=o(\log q).        \tag{8}
\]
In fact the extra term beyond \((\log q)/B\) is at most
\(s\log(6eW/B)+O(sd\log H/B)\).

If \(C_*\ge p^v\), (8) implies
\[
           H\log H\le (1+o(1))(u/v)\log W .
\]
Here \(u/v\gg H\) since \(\log H\gg\log W\), and
\(\log H\ge\log(2+u/v)-O(1)\) by the choice of \(H\).
This contradicts the first term of (1).

If \(C_*<p^v\), write \(f(X-c)=\sum_i b_i X^i\) and let \(j\)
be the first nonzero coefficient index. The \(j\)-th term at
\(X=N\) has valuation \(jv+v_p(b_j)<(j+1)v\).
All later terms have strictly higher valuation. Hence by (6)
and (8),
\[
       (1-o(1))u\le jv+\log_p C_*,
       \qquad s\ge j\ge (1-o(1))u/v .
\]
Factoring \(f(X)\) by \((X+c)^j\) in the integers gives
\(|f(-i)|\ge(c-i)^j\) for \(0\le i<T\).
The right side of (3) has log at most \((1+o(1))\log q\)
by (7). Thus \(H\le(1+o(1))v\log p/\log W\).
Also \(s\ge1\) in (7) implies \(H\log H\le(1+o(1))\log q\),
so \(H\le(1+o(1))u\log p/\log W\) by inversion, since
\(u\asymp_p W\). These bounds contradict the second term.
\(\square\)

**Corollary (Escape with all multipliers prescribed).**
On every such run,
\[
                 \max_{j<H}|y_j|>
                   \exp(-C_\epsilon\sqrt{W\log W}) .           \tag{9}
\]
At exact depth \(r\) there are \(\gg_p r\) disjoint intervals
in the first half on each of which (9) holds, taking a fixed
\(\epsilon\). At every higher valuation there are at least
\(\gg_p\log W\) such intervals.

**Proof.** Take \(d=\lfloor c_\epsilon\sqrt{W/\log W}\rfloor\)
with \(c_\epsilon>0\) small enough for the theorem. A nonzero
maximal minor of (2) has absolute value at least \(1/q\)
by (4). If \(Y=\max |y_j|\), the entries have size at most
\((2H)^dY\), hence
\[
             1/q\le(d+1)!\big((2H)^dY\big)^{d+1}.
\]
Taking logs gives (9). For the counts use consecutive intervals
of the maximum required length over starting offsets, taking the
prescribed prefix of each. At \(v=r\), (1) is \(O_p(W/r)\)
since \(r<W^{1/3}\). In general it is \(O_p(W/\log W)\).
\(\square\)

## Genuine long runs

The next construction shows why the first term of (1) contains
the factor \(\log W/\log(u/v)\). Simply using \(N=p^v\) and
a reciprocal denominator at the start gives length about \(u/v\).
We instead construct a boundary with a short polynomial relation,
then find a **unit** frequency using the whole solution lattice.

**Theorem (Sharp length at exact depth and nearby valuations).**
Fix \(0<\epsilon<1\), \(R\le t\le r\), and any first-half offset
\(c\) as above. For \(r\le v=o(\sqrt{W\log W})\), there exist
\(N\) of valuation exactly \(v\) and a unit frequency with
\[
  \max_{0\le j<\lfloor(1-\epsilon)L\rfloor}|y_j|
       \le \exp\left(-\frac{\epsilon}{2}
                         \frac{u\log W}{v}\right) .           \tag{10}
\]
The right hand side is smaller than the threshold in (9) for
any fixed \(C_\epsilon\) and sufficiently large \(R\). In
particular this holds for \(v=r\). The example uses one frequency
on one run.

**Proof.** Put \(b=\lceil v\log p/\log c\rceil+2\).
We need a monic polynomial \(g\) irreducible over the rationals
of degree \(b\), with zero coefficient of \(X^{b-1}\), other
lower coefficients \(O(W)\), and
\[
            v_p(g(-c))=v,\qquad p\nmid g'(-c).                \tag{11}
\]
Choose an integer \(k\) prime to \(p\) with
\[
    kp^v\equiv(-c)^b+2\bmod 4,\qquad |kp^v-(-c)^b|\le 8 p^v .
\]
This uses two consecutive choices in a progression of step four.
Represent \((kp^v-(-c)^b-2)/4\) by a polynomial \(E\) at
\(-c\) of degree at most \(b-2\) with coefficients \(O(c)\).
Indeed its magnitude is \(O(p^v)=O(c^{b-2})\), and the usual
base-\(c\) digits with alternating signs suffice. Set
\[
 g(X)=X^b+2+4E(X)+4\eta(X+c),\qquad \eta\in\{0,1\}.
\]
One choice gives (11) since the derivatives differ by four.
For large \(R\) this leaves the \(X^{b-1}\) coefficient zero.
Eisenstein at two gives irreducibility. Successively lift the
simple root \(-c\bmod p^v\) to \(a\bmod q\), using
\(g(a+p^i h)\equiv g(a)+p^i h g'(a)\bmod p^{i+1}\) at step \(i\).
The first correction digit is nonzero. Taking a positive
representative \(a\) large enough, \(N=a+c\) has exact valuation
\(v\).

Let \(T_0\) act on \(b\)-vectors by shifting the coordinates
one place left and appending \(-\sum_{i<b}g_i x_i\), with
\(g_i=[X^i]g\) and indices starting at zero. Put
\(e=(1,a,\ldots,a^{b-1})^{\mathsf T}\). Then \(T_0 e\equiv a e\bmod q\).
The lattice
\[
             \mathcal L=\{x\in\mathbb Z^b:x\bmod q
                                      \in(\mathbb Z/q)e\}
\]
is preserved by \(T_0\). It has a nonzero vector \(w\) of
maximum norm at most \(3q^{1-1/b}\). Indeed put the \(q\)
distinct multiples of \(e\bmod q\) in the cube \([0,q)^b\)
and use \(\lfloor q^{1/b}/2\rfloor\) intervals per coordinate,
then subtract two in the same box. Here \(q^{1/b}\to\infty\).

This pigeonhole step alone gives no unit guarantee. However
\(w,T_0w,\ldots,T_0^{b-1}w\) are independent over the rationals,
since \(g(T_0)=0\) and every nonzero polynomial of degree below
\(b\) is coprime to \(g\). The maximum row sum of \(T_0\)
is \(O(bW)\), so all these basis vectors of the real space have
maximum norm \(\le q^{1-1/b}\exp(O(b\log W))\).
Express \(e/p\) in this basis and round each coefficient to
the nearest integer. Subtract \(p\) times the resulting integer
combination from \(e\). This gives \(w_*\in\mathcal L\) with
\[
   \|w_*\|_\infty\le q^{1-1/b}\exp(O(b\log W)),\qquad
                   w_*\equiv e\pmod p .                        \tag{12}
\]
Thus \(w_*\equiv z_0 e\bmod q\) for a unit \(z_0\). We can
choose a unit \(z\bmod p^{D+t}\) with \(y_0\equiv z_0/q\bmod1\)
by inverting the unit part of \(m!/A!\). For every \(j\), the
first coordinate of \(R_j(T_0)w_*\), divided by \(q\), represents
the **same** character at site \(m+j\), by the exact recurrence.

Take \(Z=C\sqrt W\) for a sufficiently large absolute constant.
In the norm \(\max_{i<b}|x_i|Z^{-i}\), the operator norm of
\(T_0\) is at most \(Z\), since
\(\sum_{i<b}|g_i| Z^i\le Z^b\) by the missing penultimate term.
With \(H=\lfloor(1-\epsilon)L\rfloor\), (12) gives
\[
 \log\max_{j<H}|y_j|\le
           -(\log q)/b+O(b\log W)+H\log(H+Z).
\]
Here \(L\sim(u/v)\log W/\log(u/v)\),
\(\log(H+Z)\sim\log(u/v)\) since \(u/v\gg\sqrt{W/\log W}\),
and \(b\log W=O(v)=o(u\log W/v)\).
Also \((\log q)/b\sim u\log W/v\), proving (10). \(\square\)

## The residual precision at high valuations

**Proposition (Last partial block).** Suppose
\(v/\sqrt{W\log W}\to\infty\). Put
\(k=\lceil u/v\rceil\) and \(h=u-(k-1)v\).
If \(H\) consecutive phases starting at \(m\) have magnitude
at most \(\rho=\exp(-C\sqrt{W\log W})\) for fixed \(C>0\), then
\[
                   H\le k+\frac{h\log p}{\log(W/3)} .         \tag{13}
\]
When \(h/\sqrt{W\log W}\to\infty\), runs of length
\(\lfloor(1-\epsilon)h\log p/\log W\rfloor\) exist at the
specified offset and valuation for each \(0<\epsilon<1\).
For \(v\ge u\) this lower bound works for every such \(N\).

**Proof.** Use the [variable order elimination](ERDOS_404_BROKEN_LINKS.md#how-many-breaks-are-necessary-for-the-very-small-phases)
but measure the denominator after \(k-1\) operations. It suffices
to work with \(k\le H\le\lfloor W/8\rfloor\), by truncating if
necessary since the bound is \(o(W)\). Define
\((Ly)_i=y_{i+1}+(c-i)y_i\), using \(L\) here only as an
operator. Then \((L^j y)_i\equiv N^j y_i\bmod1\) where defined.
The entries through order \(k\) have magnitude at most
\((W+1)^k\rho<1\), since \(k\log W=o(\sqrt{W\log W})\).
All denominators divide \(q\), so \(L^k y=0\) on its domain.
The initial entry of \(L^{k-1}y\) has exact denominator \(p^h\).
Its magnitude grows by a factor at least \(W/3\) at each of
\(H-k\) steps. This gives (13).

Conversely take \(N=p^v\) and choose \(y_0=1/q\) by unit
inversion. In \(R_j(N-c)\), terms of degree at least \(k\)
in \(N\) vanish modulo \(q\). The coefficient one-norm of
\(R_j(X-c)\) is at most \((W+1)^j\) in the range used.
Hence \(|y_j|\le (W+1)^j p^{-h}\), enough at the stated length.
For \(v\ge u\) only the constant term survives at every
allowed boundary. \(\square\)

## What remains at a missed target

At exact depth a genuine frequency can satisfy **all** the
integer probes of [test (9) of the reciprocal deficit argument](ERDOS_404_RECIPROCAL_DEFICIT.md#the-arithmetic-test-has-to-link-different-intervals)
on a run of order \(W/r\), even allowing any fixed polynomial
coefficient bound. Indeed the run length times that bound
times (10) tends to zero. This also covers a pair of distant
tests whenever both fit inside that run. It gives no freedom
to choose another frequency on the next run of the same path.

In the opposite direction the sum of the lower bounds from
(9) on disjoint runs can still tend to zero. Even full rank
on all these runs is compatible with the elementary minor size
bound at polynomial phase sizes. To preclude a missed target
one still needs to exclude a common path at the much larger
total distance budget, or use additional properties of the
matched factorial witnesses. The [binary base through depth
eighteen](ERDOS_404_DEPTH18_UNIFORM.md) leaves a finite bridge
to any sufficiently-large-depth theorem. No such all-depth
lifting assertion follows here.
