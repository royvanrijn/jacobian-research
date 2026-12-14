# Smaller visitors after the shared binary digits run out

A single smaller choice can persist [through a whole shared parity
segment](COLLATZ_BUDGET_BOUNDARY.md). At its end, a difference of
\(2^m\) has become a power of three. Here we put **additional**
powers of three in that difference. This lets us time exactly when
a smaller visitor can first win, allowing the higher bits to be
chosen in the visitor's favor.

There are two costs. An inverse must first use up the prescribed
ternary digits. If it has reached a source too large to count, it
then has to shrink that source. The second cost multiplies the excess
of the first by a fixed factor in the total bill. We also bound how
often the excess can be small, simultaneously over the original
clock and all choices of higher bits.

## Setup

Write \(T(x)=x/2\) on evens and \((3x+1)/2\) on odds, with \(q_m(x)\)
the number of odd inputs before time \(m\). All sources are positive
integers. Fix \(b\), put \(x_m=T^m b,\ k=q_m(b)\), and let
\(g_m=3^k/2^m\). Consider meetings
\[
           T^d s=x_m,\qquad
           r'=q_d(s)-k,\qquad \delta=d-m,\qquad
           \lambda=2^\delta/3^{r'} .
\]
Call a date \(m\) protected if every meeting has \(\lambda\ge1\)
and a tie requires \(s\ge b\). This is the gain and offset comparison
at the integer endpoint in the [merger tree](COLLATZ_MERGER_TREE.md).
Only use protected dates with \(3\nmid x_m\), denoted by \(\mathcal M\).
For \(r\ge1\) set
\[
 F_m(r)=\min\{\delta:\text{a meeting has }r'=r\},\qquad
 L_m(r)=2^{F_m(r)}/3^r>1 .
\]
A meeting here need not be a first arrival. In particular cuts of a
longer inverse are allowed. The minimum exists as shown below.

Put \(\alpha=\log_2 3,\ \kappa=1+1/\log_2(3/2)=\log_{3/2}3\).
For \(w\ge1\) the start and the target of the copied segment are
\[
     X=b+2^m3^r w,\qquad Q=T^m X=x_m+3^{k+r}w.
\]
Let \(D_m(r)\) be the least lag \(j-m\) such that for **some**
integer \(w\ge1\) there is a positive \(y<X\) with \(T^j y=Q\).
In particular, a lower bound holds for every multiplier, including
\(w=1\).

[Weaver, paper 207, Theorems 1 and 2](https://rstation.ai/problems/collatz/papers/207)
studies the original deadline and lists of visitors with extra time
on \(b+2^m\). The [ternary concentration argument](COLLATZ_MERGER_TREE.md#keeping-the-ternary-digits-too)
cuts an inverse at \(k+r\) odd letters and sums probabilities over
depths for a random ternary source. We use that cut with a worst-case
integer multiplier. No probability on multipliers is used.

## The exact delay

**Theorem (first possible lag).** For fixed \(b\), all sufficiently
large \(r\), uniformly in \(m\in\mathcal M\),
\[
 \boxed{\quad D_m(r)=F_m(r)+\left\lceil\log_{3/2} L_m(r)\right\rceil
       =\left\lceil \alpha r+\kappa\log_2 L_m(r)\right\rceil .\quad}       \tag{1}
\]
If \(a=\lceil\log_{3/2}L_m(r)\rceil\), a whole residue class of
\(w\bmod 3^a\) attains this lag for all sufficiently large members.
For each fixed \(r\), (1) also holds for all sufficiently large
protected \(m\).

**Proof.** From any unit modulo three one can perform one odd inverse
and stay a unit in at most four shortcut steps. Choose \(1\le e\le4\)
with \(2^e x\equiv4,7\bmod9\), use \(e-1\) doublings and then
\(v\mapsto(2v-1)/3\). The two good exponents in the six-cycle
have gaps two and four. Let \(m_0\) be the first date with unit state.
It exists since even factors eventually run out, and units stay units.
Follow the native inverse from \(m\) to \(m_0\), then take
\(q_{m_0}(b)+r\) odd inverses this way. Thus
\(\alpha r<F_m(r)\le4r+O_b(1)\). Strictness follows from protection
and unique factorization.

Consider an inverse from \(Q\). Through its first \(k+r\) odd letters
it is legal also at \(x_m\), since each odd inverse consumes one
factor of three in the difference. All inverse iterates at the
integer root are positive. After \(d\) steps with \(k+r'\) odd
inverses, \(r'\le r\), the two sources are \(s\) and
\[
                        s+\lambda\,2^m3^r w.                    \tag{2}
\]
This follows by multiplying the difference by 2 at an even inverse
and \(2/3\) at an odd one.

No such initial part can already give a smaller visitor for the
ranges asserted. If \(\lambda=1\) use the tie condition. Otherwise
\(\lambda>1\) and we need \((\lambda-1)2^m3^r\ge b\).
For either sign of nonzero \(r'\) use
[the all-height bound, Theorem 1.6](https://aixiv.online/pdf/2612.00003)
\[
     |p\log 2-n\log 3|\ge\log(4/3)n^{-\nu},
     \qquad n\ge1,\quad p\in\mathbb Z,\quad \nu=4.054323765,      \tag{3}
\]
with natural logarithms. Indeed \(-m\le r'\le r\), so for
\(\lambda>1\) the gap is at least a constant times
\((m+r+1)^{-\nu}\), also for \(r'=0\) by integrality of \(\delta\).
Exponential growth of \(2^m3^r\) suffices.

Now cut at exactly \(k+r\) odd inverses. Here \(\delta\ge F_m(r)\)
and \(\lambda\ge L_m(r)\). If the remaining length is \(l\), the
forward bound \(T(z)+1\le(3/2)(z+1)\) and \(y+1\le X\) give
\[
       (3/2)^l X\ \ge\ s+1+\lambda 2^m3^r w .
\]
For \(l<a\), \(\log L_m(r)-l\log(3/2)\) is positive and is at least
\(\log(4/3)(r+l)^{-\nu}\) by (3), taking \(p=F_m(r)+l\).
Since \(a=O_b(1+r)\), this exceeds
\(\log(1+b/(2^m3^r w))\) for \(m+r\) large. This contradicts the
display, proving the lower bound. Only a polynomial separation is
needed.

Conversely, take a minimizing meeting and extend (2) by \(a\) odd
inverses in succession. This requires
\[
                     s+2^d w+1\equiv0\pmod{3^a},
\]
one residue class since 2 is a unit. The resulting integer
\(y=(2/3)^a(s+2^d w+1)-1\) is positive for large \(w\). Its slope
in \(w\) is strictly below \(2^m3^r\), since
\((3/2)^a>L_m(r)\) by unique factorization. Hence \(y<X\).
The second form of (1) is algebra. \(\square\)

## A bound across all depths and dates

**Theorem (few short delays).** Write \(\theta=H_2(\log_3 2)\),
with entropy in bits. For some absolute \(\gamma>0\), for \(H\ge0\),
\[
 \#\{r\ge1:\ \exists m\in\mathcal M,\ D_m(r)\le\alpha r+H\}
          \ll_b (1+H)2^{(\theta-\gamma)H/\kappa}.               \tag{4}
\]
On an escaping component the factor \(1+H\) may be omitted.
In particular the excess over \(\alpha r\) tends to infinity,
uniformly over protected dates. Outside a set of natural density
zero the excess is at least \(c\log_2 r\) for any
\(c<\kappa/(\theta-\gamma)\). One can take \(c=2.85\).

There is an elementary version with exponent \(1\) replacing
\(\theta-\gamma\) if one counts the distinct integer cut sources
directly and accepts the separation input (3) for rounding.
The stricter exponent uses [Weaver, paper 28 v3, Theorem A (P1)](https://rstation.ai/problems/collatz/papers/28).
We import the labelled image bound, including its ineffective
power saving, without independently replaying its entropy proof.
We likewise use (3) as an external estimate.

**Proof.** First
\[
           P=\sup_{m\in\mathcal M} x_m/g_m<\infty               \tag{5}
\]
when the set is nonempty. On a nonrepeating orbit the product
\(b\prod_{i<m,\ T^i b\ {\rm odd}}(1+1/(3T^i b))=x_m/g_m\)
is bounded by the reciprocal packing argument in the
[merger tree](COLLATZ_MERGER_TREE.md#keeping-the-ternary-digits-too).
On an eventually periodic orbit the gain per lap is strictly below
one, by the positive affine offset. Thus \(g_m<1\) eventually,
and comparison with the empty inverse excludes all such dates.

Apart from \(O_b(1)\) small depths, (1) gives a meeting with
\[
    1<\lambda=L_m(r)\le B=2^{H/\kappa},\qquad
    1\le s\le \lambda x_m/g_m\le PB.
\]
The bound on \(s\) uses the nonnegative forward offset. Choose one
such witness per depth. Set \(N=\lceil PB\rceil\) and
\(h=\lceil\log_2 N\rceil^2\). By (P1) the pairs
\((T^h s,q_h(s))\) take \(O(N^{\theta-\gamma})\) distinct values.
This is where preserving the count in compression matters.

Suppose two witnesses have the same pair. Continue each meeting by
the same number of steps on its two sides until its source clock
is at least \(h\). This preserves both differences \(r,\delta\).
Now the two source paths coincide at equal dates with equal counts.
Continuing both to the same sufficiently late source date \(J\) gives
\[
 T^{J-\delta_1}b=T^{J-\delta_2}b,\qquad
 r_1-r_2=q_{J-\delta_2}(b)-q_{J-\delta_1}(b).                  \tag{6}
\]
On an escaping orbit (6) forces identical differences. On an
eventually periodic orbit, let the least lap have length \(p\)
and odd count \(n\). Then
\((\delta_1-\delta_2,r_1-r_2)=z(p,n)\) for an integer \(z\).
The corresponding ratio of \(\lambda\)'s is \((2^p/3^n)^z\).
The base exceeds one, so only \(1+\lfloor\log B/\log(2^p/3^n)\rfloor\)
different depths can occupy one pair. This proves (4), also giving
the weaker version with \(h=0\) and at most \(N\) pairs. For the
density assertion count depths up to \(R\) using \(H=c\log_2 R\).
\(\square\)

## Consequences for convergence

**Corollary (a necessary obstruction to escape).** If any component
escapes, there exists a positive \(b\) for which all dates after its
first unit date are protected. For this \(b\), for all but density
zero of the depths \(r\), **every** \(m\ge m_0\) and **every**
\(w\ge1\) satisfy
\[
  T^j y\ne T^m(b+2^m3^r w)
  \quad(0<y<b+2^m3^r w,\ 0\le j\le m+\alpha r+2.85\log_2 r).  \tag{7}
\]
Conversely, if every \(b\) admits violations of (7) on a set of
depths of positive upper density, all positive orbits are bounded.
It is enough that for each \(b\) the number of violating depths
through \(R\) divided by \(R^{2.85\theta/\kappa}\) has positive
limsup. One may restrict to \(w=1\)
in these sufficient tests.

**Proof.** In an escaping component minimize
\((\Phi(s),s)\) lexicographically, where \(\Phi\) is the infinite
product in (5) with start \(s\). Such a minimum exists since
\(\Phi(s)\ge s\). At every meeting \(\Phi(s)=\lambda\Phi(b)\),
so all dates are protected. Now use (4). A bounded orbit gives
violations even for every sufficiently large depth. Indeed take
a fixed \(m\ge m_0\) with \(g_m<1\), use \(w=1\), and the target
itself is smaller than the lifted source for large \(r\), giving
\(j=0\). \(\square\)

For \(w=1\) the deadline in (7) exceeds the bit length of the
lift by \(2.85\log_2 r+O_b(1)\). A finite search for a smaller
visitor at that deadline can be made entirely on the inverse tree.
A failure to find one at finitely many depths proves no unboundedness.
The claim advances the deadline in [paper 207](https://rstation.ai/problems/collatz/papers/207)
at the cost of changing the lift and requiring many depths, and
does not establish the needed supply of visitors.

There is also a direct check at a least hypothetical failure \(b>1\).
It must be odd, and every visitor to \(x_1=(3b+1)/2\) is at least
\(b\). A strictly higher gain would require a source below
\(b+1/3\), hence equal to \(b\). A return to \(x_1\) from this
source after the first step adds complete laps of gain below one.
Time zero has gain one and the one-step gain is already the native
one. Thus date one is protected, including for a possible cycle basin.

This last restriction alone cannot distinguish failure. For example
7 reaches 1 but no positive integer below 7 ever visits 7, as seen
by following \(1,\ldots,6\) to the trivial cycle. Date zero at 7
is protected. At date one, \(T(7)=11\) is also missed by all six,
so the same argument gives protection. Both dates obey (4).
The distinction for escape is persistence across **all** original
dates. Excluding a nontrivial cycle requires another argument.

## A single higher word

The freedom to pick \(w\) in (1) can be removed within three steps
if we are allowed to choose the date on an escaping orbit.

**Proposition (fixed multiplier).** Suppose every \(m\ge m_0\) is
protected. For each fixed \(r\), \(F_m(r)\) stabilizes to a value
\(F(r)\). Put \(L=2^{F(r)}/3^r\) and \(D=F(r)+\lceil\log_{3/2} L\rceil\).
With \(w=1\), no lag below \(D\) works at sufficiently late dates,
and a lag at most \(D+3\) works on an infinite arithmetic progression
of dates.

**Proof.** Continuing both sides of any meeting preserves the
differences of the two clocks and counts, so the integer \(F_m(r)\)
is nonincreasing and bounded below. Fix a minimizing source \(s\)
after stabilization. It works thereafter at clock \(m+F(r)\).
The lower bound follows from (1). For the upper bound, after the cut
at \(s+2^{m+F(r)}\), take \(e=0\) or \(1\) even inverses so
\(2^e s+1\) is prime to three. Then take
\(a'=\lceil\log_{3/2}(2^e L)\rceil\) odd inverses. The condition is
\[
             2^{m+F(r)+e}\equiv-1-2^e s\pmod{3^{a'}} .
\]
Powers of 2 enumerate the units with period \(2\cdot3^{a'-1}\),
since \(v_3(4^{3^i}-1)=i+1\) by induction by cubing.
On this progression the resulting source is positive and smaller
for large \(m\), by the same strict slope comparison as in (1).
The extra cost is at most \(1+\lceil\log_{3/2}2\rceil=3\).
\(\square\)

## A supply of visitors at a longer deadline

**Theorem (many successful dates).** There is an absolute
\(\epsilon>0\) such that for every fixed \(b\) and every sufficiently
large \(r\), even with \(w=1\), one can achieve
\[
                        j-m\le(\kappa-\epsilon)r               \tag{8}
\]
on at least \(2^{0.4r}\) distinct date classes modulo a common
period at most \(2^{1.125r}\). Each of these classes works for all
\(m\ge m_0\) in the class. Also, for each fixed \(m\ge m_0\) there
are at least \(2^{0.4r}\) successful multiplier classes modulo a
common power of three at most \(2^{1.125r}\), with the same lag.
There is no protection or orbit hypothesis.

**Proof.** Use the [inverse word count](COLLATZ_PRESCRIBED_CLOCKS.md#the-arithmetic-input-and-its-scope)
based on [Weaver and Wren, paper 48 v2, Section 9, Lemma 7, (76)](https://rstation.ai/problems/collatz/papers/48).
The cited floor itself is on one cylinder at central totals. The
extension to all units and a small linear interval of totals in the
linked proof is important here. We take that external floor as input.

Put \(u=x_{m_0}\), \(n=r+q_{m_0}(b)\), and let
\(d=\lfloor(2-\eta)n\rfloor\) for a sufficiently small fixed
\(\eta>0\). Request total \(d\) and
\(\beta_n\equiv u-3^n2^{-d}\pmod{3^{n+1}}\), where
\(\beta_n=\sum_{i=1}^n3^{i-1}2^{-(e_1+\cdots+e_i)}\) for positive
inverse gaps \(e_i\). The requested class is a unit. The count gives
at least
\[
        c\,2^d3^{-n-1}n^{-1/2}\exp(-C\eta^2 n-O(1))
                            \ \ge\ 2^{0.4r}
\]
words for large \(r\), since \(2-\alpha>0.4\).
The inverse steps \(v\mapsto(2^{e_i}v-1)/3\) are legal by successive
reduction of the congruence, and give odd sources
\[
                 s=2^d3^{-n}(u-\beta_n)\equiv1\bmod3 .
\]
They are distinct because the forward odd departure times and the
known final clock recover all gaps, even for an even target.
Each gives a meeting with differences \(\delta=d-m_0,r\) at every
\(m\ge m_0\), by continuation.

Set \(\lambda=2^\delta/3^r\) and
\(a=\lceil\log_{3/2}\lambda\rceil+1\). Extend the inverse from
\(s+2^{m+\delta}w\) by \(a\) odd letters when
\[
                   2^{m+\delta}w\equiv-1-s\pmod{3^a}.         \tag{9}
\]
The right sides are units, distinct even modulo \(3^a\). Indeed
\(0<s<2^d3^{-n}u=O_b(\lambda)\) and
\(3^a\asymp\lambda^\kappa\) with \(\lambda\to\infty\).
Each gives one multiplier class for fixed \(m\), or one date
class modulo \(2\cdot3^{a-1}\) for \(w=1\). Every such choice works
for large \(r\). The source plus one is
\((2/3)^a(s+1+2^{m+\delta}w)\), at most
\(O_b(1)+(2/3)2^m3^r w\), and legality ensures positivity.
Finally
\[
    \delta+a=\big(\kappa-\kappa\eta\big)r+O_b(1),
    \qquad
    \log_2(3^a)=\kappa(2-\alpha-\eta)r+O_b(1).
\]
Here \(\kappa(2-\alpha)=1.12454\ldots<1.125\). This proves (8)
after decreasing the saving. \(\square\)

The supply argument gains many choices of date but pays a linear
excess over \(\alpha r\). It does not reach (7). In this construction
the same odd inverses that shrink the cut source also prescribe the
date modulo a long period. Counting more dates alone cannot remove
their time cost.

## Exact small cases

Run `python3 research/arithmetic/verify_collatz_ternary_delay.py`
from the repository root. The [checker](verify_collatz_ternary_delay.py)
independently searches the original inverse tree for \(F_m(r)\) and
the lifted one for the earliest lag **over all positive multipliers**.
Each row of the lifted search carries the current source and the
multiplier as affine functions of a common nonnegative integer.
An odd inverse keeps a whole row, drops it, or restricts that integer
to one class modulo three. On each row a strict affine inequality
has a solution exactly when it holds at zero or its slope eventually
makes it true. Every winning witness is checked forwards.

| \(b\) | \(m\) | Lags in order for \(r=1,\ldots,7\) |
|---|---|---|
| 1 | 0 | 3, 6, 9, 11, 14, 17, 19 |
| 7 | 0 | 3, 11, 14, 14, 17, 22, 25 |
| 7 | 1 | 3, 9, 11, 14, 17, 17, 22 |

These cases agree with (1). They do not prove any uniform onset
or test a hypothetical escaping component.
