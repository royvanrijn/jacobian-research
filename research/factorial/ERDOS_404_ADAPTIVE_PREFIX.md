# How much of an earlier carry distribution survives a factorial payment?

At a prescribed divisible boundary at 257 we can keep the **original
probability of every earlier mask**, adapt the later mask to it and
bound the collision of the resulting high digits. The new input is
a count of possible sums of \(k\) matched masks. On the critical
window of \(B\) sites it grows as \(k^B\) up to factors exponential
in \(B\), through \(k=B\). The
[collision moments of independent masks](ERDOS_404_CRITICAL_MOMENTS.md#the-critical-width)
give only \(k^{B/2}\) on this scale.

In particular, suppose the earlier conditional collision scale is
\(p^{-\alpha r}\), \(0<\alpha<1\). Under the earlier-cover
hypothesis the new payment decreases this by a factor at least
\(\exp(c_\alpha B^{1-\alpha})\). The exponent is sharp for general
input sets at this scale. Attaining the worst case with **actual**
earlier factorial carries is a separate question.

## From sums with repetition to a single legal continuation

Write \(C(\eta)=\sum_x\eta(x)^2\) for the collision probability of
a law on a finite abelian group \(G\). A row \(x\) may go to any
\(x+v\), \(v\in S\), where \(S\) is a nonempty subset of \(G\).
Its mass is \(\eta(x)\). Write \(kS\) for the sum of \(k\) copies
of \(S\), allowing repetition.

**Lemma (Collision under adaptive addition).**
There is an output law \(\mu\), obtained by choosing the addition conditionally on
the row, such that for every integer \(k\ge1\)
\[
                 C(\mu)\le C(\eta)^{1-1/k}|kS|^{-1/k}.             \tag{1}
\]
Only one element of \(S\) is added per outcome.

**Proof.** Minimize collision on the compact set of feasible
transports. If a positive contribution from \(x\) reaches \(z\),
then
\[
             \mu(z)=m_x:=\min_{v\in S}\mu(x+v).
\]
Otherwise shifting a sufficiently small part of that contribution
to a lighter neighbour strictly lowers the objective. Consequently
\[
          C(\mu)=\sum_x\eta(x)m_x
               \le C(\eta)^{1/2}(\sum_x m_x^2)^{1/2}.             \tag{2}
\]
For \(k=1\) use the feasible addition uniform on \(S\), whose
maximum atom is at most \(1/|S|\).

For \(k\ge2\) put \(d=k/(k-1)\) and \(L=|kS|\).
For nonempty \(X\subseteq G\), put \(a=|X+S|/|X|\).
[Petridis, Theorem 3.1](https://arxiv.org/pdf/1101.3507v3)
applied to \(X,S\) gives a nonempty \(X'\subseteq X\) with
\(|X'+kS|\le a^k|X'|\). The left side contains a translate of
\(kS\). Rearranging gives
\[
                   |X|\le L^{-1/(k-1)} |X+S|^d .                 \tag{3}
\]
The bound also holds at the empty set. Take
\(X=\{x:m_x>t\}\). Its whole neighbourhood lies in
\(\{z:\mu(z)>t\}\). Thus
\[
 \sum_x m_x^2
   \le L^{-1/(k-1)}\int_0^\infty 2t\,|\{z:\mu(z)>t\}|^d\,dt
   \le L^{-1/(k-1)}\left(\sum_z\mu(z)^{2/d}\right)^d .
\]
For the last inequality order the masses \(v_i\) decreasingly
from \(i=1\). The integral equals
\(\sum_i(i^d-(i-1)^d)v_i^2\). The \(i\)-th term is bounded
by the increase in \((\sum_{j\le i} v_j^{2/d})^d\), since the
preceding partial sum is at least \((i-1)v_i^{2/d}\) and
the power is convex. Finally \(1\le 2/d\le2\), so interpolation
with total mass one gives
\((\sum_z\mu(z)^{2/d})^d\le C(\mu)^{2-d}\).
Insert this in (2) to get (1).

Two features matter for application. First there is no prefactor
in (1). For example if \(kS=G\), the logarithm of normalized
collision contracts by at least the fraction \(1/k\).
Second the transport can adapt even within one lower label.
Independent addition of a fixed law on \(S\) would instead give
a bound using its own \(k\)-fold collision in place of
\(1/|kS|\), by the
[Fourier moment inequality](ERDOS_404_MATCHED_PHASE_LAW.md#from-many-copies-to-one-positive-law).
Attainability of all points in \(kS\) need not make that
convolution close to uniform.

## Steering how often each physical site is used in the proof

**Lemma (Integer sums from boxes of possible means).**
Let \(A_1,\ldots,A_k\subseteq\{0,1\}^m\) be nonempty. Suppose
\(\operatorname{conv}(A_i)\) contains
\(c_i+[-1/8,1/8]^m\) for every \(i\). The centres may differ.
Then, for an absolute \(c_0>0\),
\[
                  |A_1+\cdots+A_k|\ge(c_0 k)^m                  \tag{4}
\]
in the integer lattice.

**Proof.** The case \(m=0\) is immediate. Fix a vector
\(v\in[-1/16,1/16]^m\) and put \(\delta=1/16\). Start at
\(D_0=0\). At step \(i\) choose a random \(X_i\in A_i\)
with conditional expectation
\[
              c_i+v-\delta\,\operatorname{sgn}(D_{i-1}),
 \qquad D_i=D_{i-1}+X_i-c_i-v .
\]
Use coordinatewise sign with zero at zero. Such a law exists by
the box inclusion. No independence of coordinates is needed.

In any coordinate the increment is bounded by one in absolute
value and has mean towards zero of magnitude \(\delta\) when the
error is nonzero. Put \(\lambda=\delta/2\). For a current error
\(x\) with \(|x|\ge1\), the sign cannot reverse. Thus the
conditional expectation of \(\exp(\lambda|x_{\rm new}|)\) is at
most
\[
       e^{\lambda|x|}(1-\lambda\delta+\lambda^2)
          =e^{\lambda|x|}(1-\delta^2/4)
\]
by \(e^y\le1+y+y^2\) for \(|y|\le1\). At \(|x|<1\) it is at
most \(e^{2\lambda}\). Iteration gives expected exponential at
most \(1+4e^{2\lambda}/\delta^2\) in each coordinate. In
particular some outcome has \(\|D_k\|_1\le C_0m\) with an
absolute \(C_0\).

As \(v\) varies, the cube of side \(k/8\) about \(\sum_i c_i\)
is covered by the \(\ell^1\) balls of radius \(C_0m\) about
attainable sums. Each has volume \((2C_0m)^m/m!\le(2e C_0)^m\)
by integration on the orthants. Comparing volumes proves (4).

## The factorial sumsets at a prescribed boundary

Use \(p=257\) and the
[critical cut and hypotheses](ERDOS_404_CRITICAL_MOMENTS.md#the-critical-width).
For clarity let \(R_0=19,\ R_{i+1}=R_i^3,\ R=R_i\),
\(R\le r<R^3\). Assume binary all-label coverage through \(R-1\)
in the [polynomial caps](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
at every divisible boundary. Take \(r\) sufficiently large,
\(p^r\mid N>0\), \(0\le s\le\exp(\sqrt{\log r})\) integral.
Write
\[
 n=\max\{j:(j-1)!\le p^r\},\quad B=n-O_p((\log r)^9)\le n,
 \quad D_B=v_p((B-1)!),\quad q=p^{D_B+s},\quad M=p^{r-s}.
\]
Use the specific aligned length \(B\) in the critical cut proof,
so \(r=B\log_p B+O_p(B)\). On \([N-B,N)\) use weights
\(i!/(N-B)!\). For each \(0\le b<q\), let \(S_b\subseteq
G=\mathbb Z/M\) be the high parts of legal binary sums \(b+qz\)
modulo \(qM\). We allow the full sites. Alternatively omit
template 5 on the active sites in the
[four-group construction](ERDOS_404_MATCHED_HIGH_MOMENTS.md#four-groups-at-a-local-request),
leaving those sites free for **independent** additional shifts.
Use the same placement in every row. Set \(m=B\) for the full
version or \(m=\lfloor(228/257)B\rfloor\) with that reserve.

**Theorem (Sums of differently matched factorial sections).**
There is \(c>0\) depending at most on \(p\) such that at every
such \(N\), for all integers \(1\le k\le B\) and arbitrary
labels \(b_1,\ldots,b_k\),
\[
     (ck)^m\le |S_{b_1}+\cdots+S_{b_k}|\le(k+1)^B.                \tag{5}
\]
This holds also when \(v_p(N)>r\). The upper bound counts the
possible numbers of uses of the individual sites. Each column
is a valid mask on its own. The sum of columns here is a counting
device.

**Proof.** Follow the critical cut proof through the unmarked
blocks, marked pieces and terminal interval. The omitted length
from the startups, marks and terminal interval is at most
\(B^{0.63+o(1)}\). On each unmarked block, at **any** incoming
request, the convex hull of legal active bit vectors contains
a box as in (4). To see this, fix the four startup labels supplied
by the common phase shift proof. In each of the first three
groups use its law uniformized on the lifts. In the fourth
use its raw law conditioned on the startup label. Denote the
resulting marginal means at active sites by \(a_j\) before
conditioning on the total.

Designate any one group as the probe. In that group keep a
witness to its startup label and set the active bits arbitrarily.
They do not change that label. Draw the other groups independently
as above and condition on the block total. There are still at
least two groups uniform on their lifts. Thus the probability
of matching is positive and is unchanged when any one of the
other groups is exposed. Each nonprobe group retains its full
marginal law. This remains true if the probe bits are randomized
arbitrarily. Now choose the probe group uniformly among the four.
At site \(j\) the resulting mean can be set to
\(3a_j/4+t_j/4\) for arbitrary \(t_j\in[0,1]\), simultaneously
at all active sites. The required box has centre
\(3a_j/4+1/8\) in each coordinate. Removing template 5 changes
only the fourth group's active sites.

Advance the \(k\) columns together in physical order. Their
initial requests are \(b_i\) modulo \(q\). At each block fix
the histories so far, hence all \(k\) local requests. Apply (4)
to the active sites with these possibly different requests.
For each attainable count vector keep one set of realizing
masks, then advance with the actual residuals and multiplier
units. The next boxes may depend on the entire history. Every
branch continues by the local payment property, using the
earlier covers on marks and at the terminal interval. Distinct
branches have distinct count vectors on the sites already
exposed. Thus the numbers of choices multiply. The active
dimension summed over the blocks is \(m+O_p(B^{0.63+o(1)})\),
since the reserve removes 29 sites per usable layer. As
\(\log k\le\log B\), we have at least \(k^m\exp(-O_p(B))\)
distinct full vectors of counts in \([0,k]^B\).

It remains to pass from counts to distinct **values**. For a
fixed sum of the high parts the total factorial sum modulo \(qM\)
is fixed, since \(\sum_i b_i\) is fixed. Reduce further modulo
\(p^r\). At every allowed boundary the site constants here are
\[
             v_j=(-1)^j (B-1)!/(B-1-j)!,\qquad 0\le j<B.
\]
The possible integer values \(\sum_j d_j v_j\), \(0\le d_j\le k\),
in this residue number at most \(1+6k\), since
\(\sum |v_j|<3(B-1)!\le3p^r\).
For a fixed integer value read the counts in increasing order
of \(j\). The first count is fixed modulo \(B-1\).
Subtract it and divide by \(-(B-1)\). Continuing fixes each new
count modulo its next radix, with the last count determined by
the final equality. Thus the multiplicity is at most
\[
            \prod_{d=1}^{B-1}(1+k/d)
                    \le \binom{2B-1}{B-1}<4^B .
\]
This handles also the last radix one. Absorb the loss into \(c^m\),
since \(m\) is proportional to \(B\). This proves (5).

## A collision gain with the earlier probabilities fixed

Use any probability law on actual prefix choices before \(N-B\)
that have paid the required lower precision through \((N-B)!\).
Subtract that fixed lower representative and divide by the actual
factorial multiplier to \((N-B)!\) units, including its unit.
Write the carry thus obtained as \(y+qx\bmod qM\), \(0\le y<q\).
The same argument permits additional shifts from the omitted
sites in the reserve version. They must be disjoint from the
terminal masks used in (5).

Fix the desired low residue \(b_*\bmod q\) in these units.
Let \(w_y\) be the earlier label probabilities and \(\eta_y\)
the conditional laws of \(x\) on their nonempty labels. Define
\[
                    D=\left(\sum_y w_y\sqrt{C(\eta_y)}\right)^2 .
\]
This is at most the ordinary weighted mean of the conditional
collisions. Its inverse measures how spread the earlier high
residues already are within those labels.

**Theorem (Adaptive payment of a prescribed low residue).**
Keeping the earlier law exactly as given, one can choose a
conditional law of a single terminal binary mask so that the
total has label \(b_*\) and its high law \(\mu\) satisfies
simultaneously for \(1\le k\le B\)
\[
                     C(\mu)\le D^{1-1/k}(ck)^{-m/k}.              \tag{6}
\]
In particular there are constants \(c_1,c_2>0\) such that
\[
       D^{-1/m}\le c_1 B
         \quad\Longrightarrow\quad
       C(\mu)\le D\exp(-c_2 m D^{1/m}).                            \tag{7}
\]
With all sites, for \(D=p^{-\alpha r+O_p(B)}\) and fixed
\(0\le\alpha<1\) the gain in negative log collision is at least
\(\Omega_{p,\alpha}(B^{1-\alpha})\), allowing dependence on the
constant in the error. With the reserve the corresponding
exponent is \(1-257\alpha/228\) for \(0\le\alpha<228/257\).

**Proof.** Independently at each nonempty label \(y\) take the
transport of (1) on \(\eta_y\) with
\(S=S_{b_y}\), \(b_y=(b_*-y)\bmod q\) in \([0,q)\).
The low carry \((y+b_y-b_*)/q\) translates the output.
Each allowed edge has a realizing terminal mask, usable
with **every** earlier mask in that row. Sample on these edges
after the earlier realization. By the triangle inequality for
the Euclidean norm of the translated mixture,
\[
 \sqrt{C(\mu)}
   \le\sum_y w_y C(\eta_y)^{(1-1/k)/2}|kS_{b_y}|^{-1/(2k)}
   \le D^{(1-1/k)/2}(ck)^{-m/(2k)}
\]
by (5) and concavity, reading the exponent zero as one for
\(k=1\). This proves (6). Decrease \(c\) to at most one.
Put \(h=D^{-1/m}\ge1\). Choose \(k=\lceil 2h/c\rceil\le B\)
if \(h\le cB/4\) and \(B\ge2\). Then
\(C(\mu)/D\le(h/(ck))^{m/k}\le 2^{-cm/(3h)}\).
Use \(r=B\log_p B+O_p(B)\) for the asserted exponents.

For comparison, independent addition within a label using just
the [critical moment curve](ERDOS_404_CRITICAL_MOMENTS.md#the-critical-width)
in the full-site version replaces \(k\) by \(\sqrt k\)
inside the last factor of (6), up to constants. This follows by
Hölder on the Fourier side. Optimizing that bound gives a gain
on scale \(B^{1-2\alpha}\). In particular (7) still gives a
growing gain for \(1/2<\alpha<1\).

### Sharpness and the unresolved range

For any one of the full-site sections \(S=S_b\) and integer
\(1\le l\le B/2\), (5) implies
\[
          \prod_{j=l}^{2l-1}\frac{|(j+1)S|}{|jS|}
                  \le ((2l+1)/(cl))^B .
\]
For some such \(j\), \(X=jS\) has \(|X|^{1/B}\) between
\(cl\) and \(2l+1\), and \(|X+S|/|X|\le\exp(O_p(B/l))\).
For a uniform input on \(X\) every possible output is supported
on \(X+S\). Its gain in negative log collision is therefore
at most \(O_p(B/l)\) by Cauchy–Schwarz. Taking
\(l=\lfloor B^\alpha\rfloor\) gives the same order as (7) for
an abstract input law with
\(-\log_p D=\alpha r+O_p(B)\). This is a test of bounds based
only on the input collision and the section. We do not know
that the earlier factorial sites can produce these test inputs.

The result gives no uniform coverage at the last digit.
In (7) the exponent no longer grows when \(D^{-1/B}\)
is comparable to \(B\), and the side condition may fail.
Also the transport is for the high group of size \(M\), with
one specified label through \(D_B+s\). To force full coverage
by collision one needs \(C(\mu)<1/(M-1)\), or a separate
argument at the requested high target. One cannot read (6)
as a bound on the final digit after conditioning on the other
\(r-s-1\) high digits. Any improvement beyond the abstract
sharpness example must use extra information, for instance
the actual distribution of earlier carries. The
[base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md) still
requires a finite bridge to an effective asymptotic induction.

## A finite test separating adaptive and independent additions

**Proposition (Uniform transport with sixteen fixed earlier masks).**
Use \(p=257\), \(N>0\) divisible by \(p^2\), and two layers
\([N-2p,N-p)\), \([N-p,N)\). With the lists below, at every
such boundary a uniform choice among sixteen fixed earlier masks
can be continued using 118 terminal alternatives to make the
last digit exactly uniform at the prescribed label. No independent
law on those alternatives works. Deleting the last alternative
leaves two missing parameter and digit pairs.

In \((N-2p)!\) units put \(H=(N-p)!/(N-2p)!\), of valuation
one. Write \(E\) for an earlier mask sum in the same units,
and \(V\) for a terminal sum in \((N-p)!\) units. The required
congruence, for variable \(z\bmod p\), is
\[
                 E+HV\equiv H(42+pz)\pmod {p^3}.                \tag{8}
\]
Throughout, a mask is ordered by its unsigned integer, with
bit zero the first site in its layer.

* Among masks on the first 20 earlier sites take the first
  16 with \(E\equiv127H\bmod p^2\). There are 24 before
  truncation.
* On the first 16 terminal sites use \(V\equiv172\bmod p\).
  Keep only the first mask for each distinct \(V\bmod p^2\),
  then the first 118 of those 167 masks. The last kept mask
  is 38104.

Both lists are independent of \(N\) since all their selection
tests use precision at most two. The two labels sum to
\(299=42+p\), so there is a compulsory carry of one.
To evaluate (8) only \(u=N/p^2\bmod p\) matters. The
[integer checker](verify_erdos404_adaptive_prefix.py) uses
\(N=p^2 u\) for \(1\le u<p\) and \(N=p^3\) for \(u=0\).
It computes all products at their actual precisions and
checks (8) even after computing the digits by division.

For an earlier row set \(I\) let \(T(I)\) be the union of
its attainable digits. The minimum over all parameters and
all nonempty proper \(I\) of
\[
                      16|T(I)|-257|I|
\]
is 241. The full row set reaches every digit. These are all
\(257(2^{16}-1)=16\,842\,495\) nonempty cuts. By the
[matched transport argument](ERDOS_404_MATCHED_RESIDUALS.md#choosing-predecessor-witnesses-at-the-requested-labels)
the inequalities give exact uniformity. Equivalently, give
each row 257 copies and each digit 16 slots and apply the
marriage theorem, since a subset of row copies uses at most
257 copies per incident row. With only 117 alternatives,
the exact missing pairs \((u,z)\) are \((111,45),(170,245)\).
This is minimality along this ordering only.

To see the obstruction to independence, let \(P\) denote
the cyclic shift of order 257 on digit vectors. Up to the
compulsory translation, independent addition applies the
matrix \(A/16\) to the terminal probability vector, where
\(A\) is the sum of the sixteen powers of \(P\) determined
by the earlier rows, with multiplicity. Modulo 257,
\(A^{257}=16I\) by commutativity and the prime characteristic.
Thus \(A\) has nonzero integer determinant. The only possible
input giving uniform output is uniform on all 257 digits.
The terminal list omits digits, so no such input is available.

Run with assertions enabled from the repository root.

    python3 research/factorial/verify_erdos404_adaptive_prefix.py

The internal check used CPython 3.12.3. It tests a fixed
two-layer allocation and the prescribed payment, independently
of the asymptotic estimates. It supplies no growing-depth cutoff.
