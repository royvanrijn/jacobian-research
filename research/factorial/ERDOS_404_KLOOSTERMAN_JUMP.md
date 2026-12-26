# A Kloosterman sum at the largest internal factorial jump

Write \(p=257,\ W=p^a\). The [polynomial-window proof](ERDOS_404_POLYNOMIAL_WINDOWS.md)
charges two free digit strings of length \(g\) at the largest
internal jump. We can save an exponential factor in the critical
range. The scalar sliding cost exponent falls from \(2/3\) to
\(63/100\), uniformly inside **each prescribed interval**.
At a failed binary lift in the polynomial schedule this gives at least
\(\gg_p \sqrt W/(\log W)^6\) distinct signed states predicting
the actual boundary digits off a common set of jumps of total length
\(O_p(W/\log W)\). A contradiction to those predictions is open.

The local calculation has two parts. Change the boundary coordinate
to include the varying factorial unit. The quadratic term then
carries the inverse of the frequency numerator. A large common
divisor in the resulting Kloosterman sum forces a third Taylor
congruence on the *same* pair of masks.

## A complete sum with a prescribed incoming frequency

A block of \(x\) sites, \(p\mid x,\ x\le pa\), ends just before
the multiple \(Y\) of depth \(g\). Use
\[
 j=\lceil\log_p(2ap)\rceil+1,\quad
 d=J(x-1),\quad C(Y)=p^{-d}\prod_{i=1}^{x-1}(Y-i),\quad
 L=u+g+d,\quad h=L-2g .
\]
Here \(J(n)=v_p(n!)\), and \(u\ge1\) is the precision on the
suffix starting at \(Y\). Assume
\[
              g>j,\quad d\le g-j,\qquad 0<h,\qquad L\le 3g-2j.             \tag{1}
\]
Thus all factors before the jump have the same valuations as
at zero, at most \(j\). In particular \(C_0=C(0)\) is a unit.
Use one of the eight independent template laws of the
[three-coordinate construction](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#the-finite-third-coordinate),
with block sum polynomial \(V(Y)\) in \((Y-x)!\) units. Its
coefficients are random with a law independent of the boundary.

For a prescribed unit \(\beta\bmod p^u\) write
\[
 \mathcal T=\sum_{\substack{Y,\alpha\bmod p^L,\ v_p(Y)=g,\ p\nmid\alpha\\
              \alpha (Y/p^g) C(Y)=\beta\bmod p^u}}
                 \left|\mathbb E e\left(\alpha V(Y)/p^L\right)\right|^2,
                    \qquad e(t)=\exp(2\pi i t).
\]
We use the usual additive character also on \(p\)-adic fractions
modulo \(\mathbb Z_p\). The summation may include centers outside
the original interval. It bounds the contribution at **any one**
incoming state \((Y\bmod p^u,\beta)\) by nonnegativity. This
enlargement is made before expanding the square.

**Lemma (Reciprocal frequency from a moving factorial unit).**
For the difference \(D(Y)=V(Y)-V'(Y)\) of two independent
masks, use subscripts for polynomial coefficients in \(Y\).
Put
\[
       B=p^{2g} C_0^{-2}(D_2-D_1 C_1/C_0).
\]
Then \(\mathcal T\) is exactly the expectation of
\[
 p^d\,1_{p^d\mid D_1}\,
 e\left(\frac{p^g\beta D_1}{C_0p^L}\right)
 S(D_0,\beta^2 B;p^L),                                           \tag{2}
\]
where \(S(A,B;m)=\sum_{\alpha\bmod m}^{*}
 e((A\alpha+B\alpha^{-1})/m)\) sums over units.

**Proof.** The coefficients \(C_i\) have valuation at least
\(-ij\) by expanding the normalized product. On \(p^g\mathbb Z_p\)
the map \(Y\mapsto T=YC(Y)\) is a bijection modulo \(p^L\)
preserving valuations. Indeed its divided differences are units
congruent to \(C_0\bmod p\), so the map is well-defined and
injective on this finite set. Modulo \(p^L\),
\[
 Y\equiv T/C_0-C_1 T^2/C_0^3.
\]
To see this, \(T=C_0Y+C_1Y^2\bmod p^{3g-2j}\) and
\(Y^2=(T/C_0)^2\bmod p^{3g-j}\). These precisions suffice
by (1).

Set \(w=\alpha T/p^g\bmod p^{u+d}\). For each unit \(\alpha\)
the possible \(w\)'s are exactly \(\beta+p^u z\) for \(z\bmod p^d\),
once each. The phase numerator becomes
\[
        \alpha D(Y)
          \equiv \alpha D_0+p^g w D_1/C_0+w^2 B/\alpha
                                                     \pmod {p^L}.
\]
As \(v_p(B)\ge2g-j\) and \(d\le g-j\), one may replace \(w^2\)
by \(\beta^2\) in the last term. The linear term summed over
\(z\) gives the indicator in (2), and summing over \(\alpha\)
gives the claimed complete sum.

## The cost of the common divisor

**Proposition (Quadratic saving through an internal jump).**
Put \(\theta=1/p+1/(p-1)\) and \(m=\min(h,d)\). Under (1),
\[
                \mathcal T\le p^{u+g-m/2+3\theta d+O_p(j)}.       \tag{3}
\]

**Proof.** In (2) we may also impose \(p^{2g-j}\mid D_0\).
Otherwise, dividing out the smaller valuation \(v_p(D_0)\)
leaves a unit linear coefficient and a nonunit inverse coefficient
at precision at least two. The sum vanishes by varying the
top digit of the unit numerator, since the inverse term then
stays fixed.

Use [Iwaniec and Kowalski, Corollary 11.12, equation (11.16)](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf)
for arbitrary integer arguments, taking residues modulo \(p^L\).
It gives
\[
 |S(A,B';p^L)|\le (L+1)p^{L/2}\gcd(A,B',p^L)^{1/2}.
\]
On \(p^d\mid D_1\) the term \(D_1C_1/C_0\) has valuation at least
\(d-j\). Put \(m_0=\max(0,m-j)\) and
\(v=\min(m_0,v_p(D_2))\), with \(v_p(0)=\infty\).
If \(v<m_0\) the inverse coefficient in (2) has valuation exactly
\(2g+v\), since \(\beta\) is a unit. If \(v=m_0\) use the
trivial bound. In either case
\[
                  |S|\le (L+1)p^L p^{-(m_0-v)/2}.                \tag{4}
\]

We claim, for every \(0\le w\le m_0\), that
\[
 \Pr(p^{2g-j}\mid D_0,\ p^d\mid D_1,\ p^w\mid D_2)
               \le p^{-2d-w/2+3\theta d+O_p(j)}.                \tag{5}
\]
Specialize the polynomials at \(Y=0\). Before the last layer
the total valuation is \(J(x-p)=d\), with each jump at most
\(j\). Negative arguments here are polynomial evaluations only.
Use the nested factorial ideals in
\(\mathcal O_l=\mathbb Z_p[\epsilon]/(\epsilon^l)\)
from [the interval proof, (2) and (4)](ERDOS_404_BOUNDARY_FREQUENCY_TREE.md#translation-with-a-derivative-frequency).
Take cuts of cumulative valuation \(d_3,d_2\) as large as
possible through \(w-2j,d-j\), respectively, with zero allowed
for a negative threshold. They satisfy
\[
                  d_3\ge w-3j,\quad d_2\ge d-2j,\quad d_3\le d_2.
\]
At either positive cut of dimension \(l=3,2\), the prefix
product ideal contains \(p^{d_l+(l-1)j}\mathcal O_l\).
The three congruences imply equality of the two masks modulo
the first such ideal in dimension three, and modulo the second
in dimension two, since \(2g-j\ge d\). All sites after a cut,
including those in the last layer, drop out of its quotient.

Fix the second mask. Reveal the first through the first cut in
dimension three, then through the second in dimension two. Each
next layer has at most one required class in its local ideal
quotient, by cancellation of the earlier multiplier. At ordinary
layers the allowed probabilities are at most \(13p^{-3}\)
and \(p^{-2}\) respectively by the eight-template bound.
Charge probability one at the other layers. In the first
\(x/p-1\le d\) layers the total jump length \(G\) at jumps
of size at least two is at most \(\theta d\), by counting
multiples of \(p^2\) twice and higher powers once in the
distances \(p,2p,\ldots,x-p\). Thus the probability is at most
\(13^{d_3}p^{-2d_2-d_3+3G}\). This proves (5) since \(13<\sqrt p\).

Use (5) with \(w=v\) on each stratum in (4), multiply by
\(p^d\) as in (2), and sum. The two savings add to \(m_0/2\),
and \(L+d-2d=u+g\). All polynomial factors in \(a\) cost
\(p^{O_p(j)}\). This proves (3).

## Three choices of the sliding cut

**Theorem (A scalar sliding exponent below two thirds).**
In the [sliding proposition for one large jump](ERDOS_404_POLYNOMIAL_WINDOWS.md#the-cost-of-the-largest-jump-in-a-short-test)
the common costs may be chosen so that
\[
           \sum_t b_t\le p^{(63/100)a+O_p(\mathcal L(a))},
          \qquad \mathcal L(a)=(1+a)^{99/100}\log^3(2+a).         \tag{6}
\]
The bound holds for every prescribed aligned interval there
and dominates the clipped relative increments after the first
\(a\) digits of **every** aligned subinterval.

**Proof.** Use the same initial cuts and profiles. Absent,
initial and final large jumps cost at most
\(p^{a/2+O_p(\mathcal L(a))}\) per profile by spacing and
the two-lift bound there. Consider a strictly internal jump
at \(Y\) of depth \(g>j\), with incoming precision \(u\)
on the suffix starting at \(Y\). The original test length in
digits is
\[
           l=d_*+g+u,\qquad a-j<l\le a ,
\]
where \(d_*\) counts all the earlier jumps. The other jumps
are at most \(j\). There are polynomially many profiles as
before. On a given profile all cuts used below move by fixed
offsets and fixed digit counts. Take the smallest clipped
sum of the eight template tests over the cuts used. They
are all at or to the right of the original cut and before
the tested digit, so each dominates the required increments.

First we have the following four upper bounds on a profile,
up to \(p^{O_p(\mathcal L(a))}\):
\[
                p^{a-g},\qquad p^{2g},\qquad
                p^{g+u},\qquad p^{a-u}.                           \tag{7}
\]
The first two are the original spacing and lift counts.
For the third, at most \(p^u\) lifts of \(Y\bmod p^u\)
to modulus \(p^{u+g}\) are divisible by \(p^g\), and each
admits \(p^g\) numerator lifts. As before the runs of small
jumps on both sides cost only the common factor. For the
fourth bound take the new cut **at** \(Y\). The suffix alone
has only small jumps, so its primitive square sum over
distinct starts modulo \(p^u\) costs the common factor by
the same two-lift argument, beginning at a small last jump.
Allow \(O_p(p^{a-u})\) repetitions. The initial start of
this suffix can have arbitrarily large valuation since it
is omitted from its factorial multiplier.

If any exponent in (7) is at most \(0.63a\), we are done.
Otherwise
\[
   0.315a<g<0.37a,\qquad 0.26a<u<0.37a,\qquad
         0.26a-j<d_*<0.37a .
\]
Shorten the part to the left of the jump, retaining its
last layer ending at \(Y\). Choose \(x\) in whole layers
as large as possible within this part with
\[
                d=J(x-1)\le\min(d_*,g-4j,2g-u-4j).
\]
Here \(x\le pa\) and moving the cut one layer changes \(d\)
by at most \(j\), since all preceding jumps are small.
At the original cut \(J(x_{\rm original}-1)=d_*\) because
\(p^g\mid Y\) and \(x_{\rm original}<p^g\). Consequently
\[
 d\ge0.26a-O(j),\qquad h=u+d-g\ge0.26a-O(j).
\]
For the second inequality use
\(u+d_*-g=l-2g\), \(u\), and \(g\) for the three possible
limiting values before rounding and the \(4j\) slack. Thus
(1) holds for large \(a\).

Use the cut \(Y-x\) with precision \(L=u+g+d\).
For each incoming residue of \(Y\bmod p^u\) and unit
numerator on the suffix, the sum of the **new** squared
amplitudes is bounded by (3). The suffix amplitude is fixed
on these lifts by the exact factorial multiplication law.
First sum over the actual incoming states using the
short-jump bound for that suffix. For the whole test allow
\(O_p(p^{a-L})\) repetitions, since the shortened starting
position still ranges through an interval of length at most
\(pW\), with at most one digit per position in the profile.
This costs at most
\[
        p^{a-d-\min(h,d)/2+3\theta d+O_p(\mathcal L(a))}.
\]
The leading coefficient of \(a\) is at most
\[
             1-0.26-0.13+3\theta\cdot0.37
                   =814051/1315840<0.63.
\]
Summing over the profiles proves (6).

## Consequences at one target

**Corollary (Fewer unpaid digits and a logarithmic loss for common predictions).**
In each of the four disjoint families of the polynomial-window
note the number of unpaid positions among the first \(n\)
can be bounded by \(n^{63/100+o(1)}\), with the corresponding
exponent for the number of sites requiring logarithmic
multiplicities. These statements are unconditional.

Under the [polynomial binary caps](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
through \(R-1\), let \(R\le r<R^3,\ W=p^a\) in that schedule.
At a missed target for any positive \(p^r\)-divisible boundary,
the following hold for large \(a\).

* There are \(\gg_p W^{1/3}/a^3\) matched paths on distinct
  roots with full-window phase energy \(O_p(W^{2/3}/a^3)\).
* At least \(\gg_p\sqrt W/a^6\) distinct signed states at
  one common order predict the actual next boundary digits
  except on one set of layer ends of total jump length
  \(O_p(W/a)\) before the terminal section.

Indeed the [unpaid-digit argument](ERDOS_404_POLYNOMIAL_WINDOWS.md#the-cost-of-the-largest-jump-in-a-short-test)
uses only the total cost times polynomial factors, so (6)
gives the first conclusion. In the [interior payment](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
the startup exponent and the polynomial caps leave the same
\(O_p(\mathcal L(a))\) overhead. Thus both the logarithmic
collision cost and the negative log normalized payment at
scale \(a\) are at most \(p^{0.63a+O_p(\mathcal L(a))}\).
In the [matched pruning proof](ERDOS_404_POLYNOMIAL_WINDOWS.md#many-paths-after-matching-at-the-prescribed-target)
erase at most \(K=\lfloor P/a^3\rfloor\) roots,
\(P=p^{\lceil a/3\rceil}\). The same pool suffices for large
\(a\). The bound in (4) there at the full window becomes
\[
           p^{0.63a+O_p(\mathcal L(a))}+O_p(P+PK)
                         =O_p(W^{2/3}/a^3).
\]
This holds with the signed matched-mass cost included.
The strict saving below \(2/3\) allows this polylogarithmic
trade in the filter. Use \(K\) of the surviving paths in
[the mixed-order proof](ERDOS_404_POLYNOMIAL_WINDOWS.md#signed-predictions-at-different-orders).
Its atom bound is \(O_p((a/K)^{3/2})\), and the exceptional
length is \(O_p(a^4\log W)\) times the sum of path energies.
Substitution gives the stated two bounds, including when
\(N\) has valuation larger than \(r\).

This still permits simultaneous agreement. The Kloosterman
saving acts across the different internal positions of the
**same** window. It does not average a free digit of its
prescribed terminal boundary. An estimate excluding the
remaining matched paths and a finite bridge from the
[base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md)
are still required for this route to infinity.

## Exact checks

Run the [integer checks](verify_erdos404_kloosterman_jump.py)
from the root.

    python3 research/factorial/verify_erdos404_kloosterman_jump.py

The checker compares all original and transformed phases at three
small-prime parameter choices, including the cyclotomic identity
after the linear and constant restrictions. For these local
arithmetic tests use \(j=1\), the actual maximum valuation
of a nonzero offset in each block. This suffices in (1)–(2).
At 257 it checks six centers on 771 factorials each and tests
three additional quadratic coefficients. The toy polynomials
isolate the algebra of the phase and make no claim of mask
availability. The estimates in (3) and (6) use the analytical
proofs above.
