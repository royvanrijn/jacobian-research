# A factorial recurrence inside a prescribed low label

At \(p=257\) and every **exact** depth \(r\ge4\), there is a
binary payment on the last two layers that removes at least
\[
                        \frac{\sin^2(\pi/p)}{(p+1)^2}
\]
of the variation within last-digit fibres, at every prescribed
low label through four digits in two-layer units. The fraction
is independent of depth. The mask is sampled once, independently of
the earlier high value. We also obtain a bound at a range of higher
valuations and a different estimate at **all** divisible boundaries
that charges for the distribution of earlier low labels.

The [adjacent factorial relation](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#the-size-of-an-edge-set-needed-for-a-cycle-argument)
has an integer coefficient larger than one. We realize it as a
path of differences, with both endpoints of **every step** in the
required low class. This avoids an assumption that several copies
of a factorial can be selected. As in the
[fixed shift comparison](ERDOS_404_FIXED_DIGIT_SHIFTS.md#one-terminal-payment-and-a-prescribed-list-of-shifts),
we only use the path to compare translations.

## Two disjoint payments

Let \(J(n)=v_p(n!)\), \(p^r\mid N>0\), \(r\ge4\). Take
\(W\le p^4\) a positive multiple of \(p\), \(A=N-W\),
\(D=J(W-1)=J(N-1)-J(A)\). Use
\[
  w_d=(N-1-d)!/A!\qquad (0\le d<W),\qquad
  q=p^{D+s},\quad M=p^{r-s},\quad Q=qM,\quad 0\le s\le3.
\]
Here and below \(s\) is integral. Thus \(v_p(w_d)=D-J(d)\).
All sites lie in \([A,N)\).

**Lemma (Two separate low payments avoiding the layer endpoints).**
Each of the following sets of offsets, used in every layer of
\(p\) consecutive sites starting at a multiple of \(p\), covers
modulo \(q\) on its own by binary masks:
\[
                      2,\ldots,30 \qquad 47,\ldots,75 .
\]
Both omit offsets \(0,p-1\).

**Proof.** In units of the factorial at the start of a layer ending
just before \(Y\), its weight at offset \(i\) is
\(\prod_{k=1}^i(Y-p+k)\). When \(p^j\mid Y\), reduction modulo
\(p^j\) gives the weight \(v_i=\prod_{k=1}^i(k-p)\).
The [integer check](verify_erdos404_matched_recurrence.py)
gives \(16\,974\,593=p^3\) distinct sums for each list modulo
\(p^3\). It starts with bit zero set. At each site it takes the
union of the old bits and their cyclic shift by \(v_i\), exactly
the two alternatives for the new bit. Reduction proves the same
coverage through one or two digits.

Every interior layer end \(Y\) has depth \(j=v_p(N-Y)\le3\).
Pay \(j\) digits there and \(s\) on the last layer, proceeding
from the left. At each transition subtract the chosen sum and
divide by the multiplier to the next layer in the remaining
modulus, including the inverse of its unit. The interior depths
sum to \(D\). \(\square\)

Run `python3 research/factorial/verify_erdos404_matched_recurrence.py`
from the repository root. In addition to the template check, the
program tests the following path at all \(p\) low labels when
\(s=0\) and \((r,N/p^r)=(4,1),(19,3),(40,256)\).
Those sample paths are regression checks. The universal claim uses
only the template computation and the proof below.

## A pure last-digit displacement

Let \(S_b\subseteq\mathbb Z/M\) consist of all \(x\) for which a
binary sum is \(b+qx\bmod Q\), \(0\le b<q\).
For a law \(\eta\) on this high group let \(V(\eta)\) be the
squared counting norm after subtracting the mean in every fibre
modulo \(M/p\). Equivalently,
\[
 V(\eta)=M^{-1}\sum_{a\bmod M,\ p\nmid a}|\widehat\eta(a)|^2,
 \qquad \widehat\eta(a)=\mathbb E\exp(2\pi i aX/M).
\]

**Theorem (Uniform primitive loss at exact depth and bounded excess valuation).**
Write \(v_p(N)=r+e\). Suppose
\[
        0\le e<J(p^4-1)=p^3+p^2+p-3.
\]
Choose the smallest \(d\) with \(J(d)\ge e+1\), put
\(a=J(d)-e-1\), and use \(W=d+p\). Require \(r-s\ge a+1\), automatic at
exact depth or when \(r\ge6\). For every \(b\) a law
\(\nu_b\) on at most \(2(d+1)\) legal binary payments at \(b\)
satisfies
\[
   V(\eta*\nu_b)\ \le\
    \left(1-\frac{\sin^2(\pi/p)}{p^{2a}(d+1)^2}\right)V(\eta)     \tag{1}
\]
for every earlier high law \(\eta\) compatible with those payments.
The same law on masks works for every \(N\) with the indicated
\(r,e\). In particular \(d=p,\ a=0\) at exact depth, and the
guaranteed fraction there exceeds \(2\cdot10^{-9}\).

**Proof.** The first crossing \(d\) is a multiple of \(p\) at
most \(p^4-p\), so \(D=J(d)\) and \(0\le a\le2\). Both \(w_d\)
and \(w_{d-1}\) avoid the two lists since their offsets are
\(p-1,0\). The identity
\[
                     d w_d+w_{d-1}=Nw_d
\]
is exact and \(v_p(Nw_d)=r+e=D+r-1-a\).
This is at least \(D+s\) by the hypothesis on \(r-s\).
Take the list \(v_1,\ldots,v_{d+1}\) consisting of \(d\) copies
of \(w_d\) and one \(w_{d-1}\). Set
\(x_i=\sum_{j\le i} v_j\bmod q\), with \(x_0=x_{d+1}=0\).
Let \(R(x),C(x)\) be fixed payments at \(x\bmod q\) on the two
lists. For step \(i\) use the pair
\[
     R(x_{i-1})+v_i+C(b-x_i),\qquad R(x_i)+C(b-x_i).
\]
Each is binary and pays \(b\). In high units their differences
sum to \(Nw_d/q\) modulo \(M\), by cancellation of the \(C\)
terms and telescoping the \(R\) terms. Repeating the path \(p^a\)
times produces a nonzero multiple of \(M/p\).

The comparison length is \(L=p^a(d+1)\).
A uniform random step followed by a fair choice between its two
endpoints defines \(\nu_b\). For every primitive character \(\chi\),
the product of the character ratios along the path is a nonidentity
\(p\)-th root of unity. Thus, writing \(u_i,u'_i\) for the high
endpoints including repetitions,
\[
 4\sin^2(\pi/p)\le L\sum_{i=1}^{L}|\chi(u_i)-\chi(u'_i)|^2
                 \le 4L^2(1-|\widehat\nu_b(\chi)|^2).
\]
The first inequality telescopes a product of unit phases. The
second retains the conditional variance within each pair.
Parseval proves (1). Since \(q\mid N\), all entries modulo \(q\) are
independent of the choice of boundary, and we can make the same
choices of masks throughout. For the numerical bound use
\(\sin(\pi/p)\ge 3/p\) by concavity on \([0,\pi/6]\). \(\square\)

The same estimate applies in a longer window if a disjoint prefix
can pay the digits strictly below the valuation of \((N-W)!\).
Freeze that prefix, divide by the actual transition factor, and
apply the theorem at the new request. The unit in the change of
scale permutes primitive characters. The two-layer assertion at
\(e=0\) only needs labels through precision \(1+s\) in its own
units. The bound at \(e>0\) uses the displayed width and can
require many more layers. There is no uniform assertion for
unbounded \(e\) from this path.

## Every divisible boundary with a cost for earlier labels

For arbitrary \(p^r\mid N\) use the
[earlier polynomial cap hypothesis](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
only through \(\log_p W\), taking \(r\) large and
\[
   W=p^{\lceil\log_p(4r/\log_p r)\rceil},\quad A=N-W,\quad
   D=J(W-1),\quad 0\le s\le3,\quad q=p^{D+s},\quad M=p^{r-s}.
\]
Thus \(D=o(r)\). Keep the same \(Q=qM\) and \(w_d\) definitions.
This time two full copies of the low cover are unnecessary.

**Theorem (A contraction after paying one prescribed target with a label cost).**
After paying any digits below \(A!\), let the earlier carry in
\(A!\) units have law \(\rho\) on \(\mathbb Z/Q\). Assume the
earlier witnesses are disjoint from the window. Write \(w(y)\)
for its low probabilities modulo \(q\), and \(\eta_y\) for the
conditional law of its high part \((X-y)/q\bmod M\).
For each prescribed low target \(b\bmod q\) a single binary
continuation preserving the earlier law gives an output high
law \(\mu_b\) with
\[
  V(\mu_b)\ \le\ (1-\delta_r)\,q\sum_y w(y)^2 V(\eta_y),
       \qquad \delta_r\ge \exp(-O_p((\log r)^{10})).              \tag{2}
\]
Zero-mass terms are omitted. In particular with uniform earlier
low labels this contracts the **average** input variation at
every prescribed target, including when \(Q\mid N\).
No distribution of the boundary is used.

**Proof.** Partition the layers backwards, leaving the last one
for the \(s\) digits. At each current layer end \(Y<N\) of
depth \(j=v_p(N-Y)\ge2\) take the earlier payment of width
\(U_j\) ending there, and resume at its start. This fits since
\(Y-A\) is a positive multiple of \(p^j\) and \(U_j\le p^j\).
At ordinary ends take a single layer. On each such layer and the
last, reserve the first template of the lemma for payment and
leave offset zero for an independent bit. Thus on the reserved
sites alone every label modulo \(q\) can be paid by forward
subtraction. No independent bits are used inside the wider
payments.

The longest consecutive run of wider payments has length
\(O_p((\log W)^9)\). Indeed write \(L\) for its length and
\(a=\log_p W\). At most one endpoint in the run has depth
greater than \(\log_p L\), by spacing, and its cost is at most
\(p a^9\). The other endpoints have total cost at most
\[
  L\sum_{j\ge2}U_j/p^j+\sum_{2\le j\le\log_p L}U_j
           \le 0.01 L+O_p((1+\log L)^{10}).
\]
Here the first sum uses \(U_j=pj\) through eighteen and
\(U_j\le p^{\lfloor j/2\rfloor}\) thereafter, with unused
depths omitted. The last term is \(o(L)\) as \(L\) grows.
This proves the assertion, including the first run.

List the independent sites by decreasing distance
\(d_0>\cdots>d_m\), in the convention of \(w_d\).
Their maximum gap is \(O_p((\log W)^9)\),
\(d_0=W-O_p((\log W)^9)\), and \(d_m=p-1\).
In particular \(J(d_0)\le r\), and for large \(r\)
\[
 \log_p(d_0!/d_m!)\ge(4-o(1))r\ge r+J(d_0)
\]
by the width and Stirling's formula. Apply the
[sparse factorial phase escape lemma](ERDOS_404_SPARSE_PHASE.md#a-recurrence-with-no-unknown-boundary-parameter)
with \(E=D\) and \(t=r\). For every primitive character of
\(\mathbb Z/Q\) at least one independent phase has distance
from an integer at least \(1/(8 B^3)\), where
\(B\le(1+d_0)^{\max_i(d_i-d_{i+1})}\).
Thus for the sum law \(\sigma\) of the independent fair bits,
\[
        |\widehat\sigma(k)|^2\le 1-1/(16B^6)
                         \quad(p\nmid k),
\]
by the squared cosine product and \(\sin(\pi x)\ge2x\) on
\([0,1/2]\). Use \(\delta_r=1/(16B^6)\).

For a law on \(\mathbb Z/Q\) subtract its fibre averages modulo
\(Q/p\), and denote the result by a superscript \(\circ\).
For \(\rho\) this gives
\(\|\rho^\circ\|_2^2=\sum_y w(y)^2 V(\eta_y)\).
By Fourier orthogonality the preceding estimate contracts
this squared norm by \(1-\delta_r\) under convolution with
\(\sigma\). Now for each resulting low value \(y'\) pay
\(b-y'\bmod q\) by a fixed reserved mask. On that slice this
only translates high coordinates, including the carry. The
centred output is the sum of those translated slices of
\((\rho*\sigma)^\circ\). Cauchy–Schwarz bounds its squared
norm by \(q\) times the sum of their squared norms. This proves
(2). \(\square\)

A concentration of the earlier labels can use up this saving.
For example, the factor \(q\) is uncompensated when the earlier
law occupies one low label. The first theorem accepts one such
label but its recurrence displacement vanishes modulo \(Q\)
when the excess valuation reaches \(D\) in a fixed window.

## Scope of the gain

Even the constant in (1) controls an average of squared deviations,
not a minimum over target probabilities. For example, a single
earlier atom at exact depth followed by the displayed two-layer
law has at most \(2(p+1)\) outputs whatever \(r\) is. No argument
here permits repeated independent payments on those same sites.
The remaining problem is to give the prescribed target positive
mass using the actual earlier witnesses, at every required depth.
The finite all-divisible base for full payments remains
[depth eighteen](ERDOS_404_DEPTH18_UNIFORM.md).
