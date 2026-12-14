# How long can a smaller Collatz visitor take?

For the shortcut \(T\), let
\[
 D_b(h)=\min\{d\ge0:T^d y=T^h b,\ 1\le y<b\},
 \qquad B(b)=\lfloor\log_2 b\rfloor+1.
\]
Use infinity for an empty minimum. The delay \(D_b(h)-h\) cannot
increase with \(h\), since a visitor can follow the same future.

The [six-step example](COLLATZ_SIX_STEPS.md) leaves open whether a
fixed extra allowance finds a smaller visitor once the input bits run
out. We prove two obstructions.

* For arbitrarily large \(a\), explicit Mersenne starts have delay
  between \(a\log_2 3\) and \(2a+\lceil3a/4\rceil\) throughout a
  prescribed finite window extending arbitrarily far beyond their
  bit length. In particular the delay is finite.
* For every sufficiently large multiple \(m\) of ten, at least
  \(c2^m/m^2\) distinct \(b\in[2^{10m},2^{13m})\) have
  \[
       D_b(h)>h+m/2\qquad (0\le h\le B(b)+m).
  \]
  Thus even searching through \(14B(b)/13\) with an extra \(B(b)/26\)
  visitor steps can fail. The second assertion places no upper bound
  on the first successful delay.

These conclusions concern meetings of actual positive integers. They
give no counterexample to convergence. In particular a later descent
could supply the missing visitor with arrival clock zero.

## Reduction to a long odd run

We adapt the signed comparison and the cut after a prescribed number
of odd inverses from [Lean Assurance Lab, paper 230, §§2–4](https://rstation.ai/problems/collatz/papers/230).
There the visitor budget counts extra odd steps, and the optimization
in §4 uses starts divisible by a power of three. Here we bound the
whole clock. In the first construction our ternary reference is 1.
In the second we allow the initial odd run to shorten and finally
select a minimum among arrivals in a finite time interval.

Use the shifted coordinate \(X=x+1\). In it the odd and even steps are
\(O(X)=3X/2\) and \(E(X)=(X+1)/2\). Write the affine action of a
word \(W\) of length \(r\) and odd count \(p\) as
\[
                    X\mapsto(3^p X+A(W))/2^r .
\]
Appending \(O\) triples \(A\), appending \(E\) adds \(2^r\).
Thus \(0\le A(W)\le3^r\) by induction (the first letter is immediate
and \(3^r+2^r\le3^{r+1}\)). Also \(A(W)/3^p\le 2^{r-p}-1\),
since the even letter with \(i\) prior evens and \(j\) prior odds
adds \(2^i(2/3)^j\) to this normalized quantity. If the two ends of
an affine word are integers the forward parities are forced by
reduction modulo two and induction.

Take real \(m\ge20\), integral \(n=12m,\ 0\le r\le2m,\ 0\le C\le3m/5\)
and a positive odd integer \(u\). Start at \(2^n u-1\), take \(n\)
odd steps to \(3^n u-1\), then the actual word \(W\) of length \(r\)
to \(q\). Put
\[
 M=\max\{j(U): |U|=r,\ A(U)=A(W)\},\quad
 N=n+p-M,\quad x=2^N u-1,\quad H=N+r,
\]
where \(j\) counts odd letters. Taking the \(N\) odd steps from \(x\)
and then a maximizing word reaches \(q\) at \(H\), since
\[
                    q+1=(3^{N+M}u+A(W))/2^r.              \tag{1}
\]
In particular \(N\ge10m\).

**Lemma (cut and delay).** If \(1\le y\le x\) reaches \(q\)
in \(d\le H+C\) steps, then its last \(r\) letters \(U\) have
\(A(U)=A(W)\). With \(\sigma=M-j(U)\ge0\), it goes through
\(3^{N+\sigma}u-1\) just before those letters. There are nonnegative
integers \(f,w\) and an odd integer \(1\le R\le2^f\) such that
\[
 V=T^w y=2^{\sigma+f}(x+1)-R,\qquad d-H=\sigma+f+w.          \tag{2}
\]
In particular a strictly smaller source requires positive delay.

To prove this, write \(j,z\) for the total odd and even counts of
the visitor. Each shifted odd step multiplies by \(3/2\) and even
steps cannot increase a positive integer input. Thus
\[
 (3/2)^j\ge(q+1)/(x+1)\ge(3/2)^{N+M}2^{-(r-M)} .
\]
As \(\log_{3/2}2<7/4\), \(j\ge n-7r/4\), and also
\(z\le 11r/4+C\le 6.1m\). Hence \(2^z<x+1\). The normalized
offset bound gives
\[
 \frac{3^{N+M}}{2^H}\le\frac{q+1}{x+1}
 \le \frac{3^j}{2^d}\left(1+\frac{2^z-1}{x+1}\right)
 <2\,\frac{3^j}{2^d}.
\]
It follows that \(z\le r-M+C\log_3(3/2)+\log_3 2
\le 9m/4+1\), using \(\log_3(3/2)<2/5\).

Reverse the visitor from \(q+1\) and in parallel from the formal
shifted value \(A(W)/2^r\). The difference in (1) allows division
by three on the latter through \(J=\min(j,N+M)\) odd inverses,
because each uses one ternary digit and even inverses use none.
After reversing the last \(r\) letters \(U\) with \(k=j(U)\)
odd letters, the formal value is therefore the integer
\[
                      Z=(A(W)-A(U))/3^k .
\]
If nonzero it stays a nonzero integer up to the cut at \(J\).
An odd inverse multiplies the absolute value by \(2/3\), and
\(Z\mapsto 2Z-1\) increases it by a factor at most three. At the
cut it is at most
\[
 3^{r-k}3^{z-(r-k)}(2/3)^{J-k}
 \le 3^{9m/4+1}(2/3)^{13m/2}<1 ,
\]
using \(J-k\ge n-11r/4\) and \(m\ge20\). Thus \(Z=0\).
The actual value at this point after reversing just \(U\) is
\(3^{N+M-k}u\) in shifted coordinates.

Write \(K=N+\sigma\). To reach \(3^K u-1\) from \(y\le x\)
takes at least \(K\) odd steps by shifted growth. Reverse to the
\(K\)-th odd inverse from there, using \(f\) doublings. In unshifted
coordinates this same reverse path is legal at \(-1\), since the
difference is divisible by \(3^K\). The negative value ends at
\(-R\) with \(R\) odd, positive and at most \(2^f\), since odd
inverses never increase its magnitude. Transporting the difference
gives (2), where \(w\) steps remain to be reversed. At delay zero,
\(R=1\) forces \(y=x\).

## A guaranteed visitor with unbounded delay

**Theorem (finite delays).** Fix \(a\ge1\) and \(L\ge0\), and put
\(t=\lceil 3a/4\rceil\). Infinitely many odd \(n\) have \(b=2^n-1\)
satisfying
\[
     a\log_2 3 < D_b(h)-h\le 2a+t
                    \qquad(0\le h\le n+3+L).               \tag{3}
\]
Here \(B(b)=n\).

Choose \(n\) arbitrarily large satisfying
\[
 2^n\equiv 2-2\cdot3^a4^{-a}\pmod{3^{a+t}},\qquad
 3^{n+1}\equiv-7\pmod{2^{L+3}}.                            \tag{4}
\]
Indeed for \(n=2i+1\) these prescribe \(4^i\) in the group of
units congruent to one modulo three and \(9^{i+1}\) in that of
units congruent to one modulo eight. The orders of 4 and 9 are
\(3^{a+t-1}\) and \(2^L\), respectively. Cubing and squaring raise
the respective valuations of the difference from one by one.
Both groups are generated and the periods are coprime. We can
require \(m=n/12\ge20,\ r=3+L\le2m,\ C=2a+t\le3m/5\).

For the upper bound write \(b=1+3^a v\). The two-step word \(OE\)
fixes 1. Its \(a\)-fold lift gives
\[
             T^{2a}(1+4^a v)=b .
\]
By (4), \(3^t\mid 2+4^a v\), so
\(y=2^t(2+4^a v)/3^t-1\) reaches \(1+4^a v\) by \(t\) odd steps.
It is positive and smaller than \(b\), since
\((3/2)^t>(4/3)^a\) by \((3/2)^3>(4/3)^4\). Continue from \(b\).

For the lower bound apply the lemma with \(u=1\). The word from
\(3^n-1\) starts \(EOE\) since \(3^n\equiv3\bmod8\). The shifted
value after these steps is \((3^{n+1}+7)/8\), divisible by \(2^L\).
Thus \(W=EOE O^L\). The offset is \(7\cdot3^L\), odd, forcing
a first \(E\) in any representation. The only candidate with more
odd letters is \(EO^{L+2}\), whose offset is \(9\cdot3^L\).
Hence \(M=p\), \(N=n\), \(x=b\).

Consider a visitor \(y<b\) through \(H+C\) at \(q\). In (2) put
\(F=\sigma+f\) and \(V_0=2^{F+1}-R\). Thus \(2^F\le V_0<2^{F+1}\)
and \(V=V_0+2^F 3^a v\). Reverse the first \(w\) forward steps
from \(V\) and \(V_0\) in parallel. If there are only \(i\le a\)
odd inverses in them, we get a positive integer \(s\) at the
reference point and
\[
            y=s+2^{F+w}3^{-i}(b-1).
\]
Since \(y<b\), \(2^{F+w}<3^i\). But the forward gain from \(s\)
gives \(1\le s\le 2^w V_0/3^i<2\). Thus \(s=1\), whose only
positive orbit values are 1 and 2. Since \(V_0\) is odd it must
be 1, forcing \(F=0\). A return to 1 has gain at most one,
contrary to \(2^w<3^i\).

Therefore the arm has more than \(a\) odd inverses. Stop at the
\(a\)-th, after \(\ell<w\) steps. The positive reference preimage
now gives \(3^a\le2^\ell V_0<2^{\ell+F+1}\). Thus
\(d-H=F+w>a\log_2 3\). This proves the lower bound at \(H\),
and continuation gives it at every earlier date.

## A linear extra allowance can fail

**Theorem (linear window).** For every sufficiently large multiple
\(m\) of ten, at least \(c2^m/m^2\) distinct positive integers
\(2^{10m}\le b<2^{13m}\) satisfy
\[
          D_b(h)>h+m/2\quad\text{for all }0\le h\le B(b)+m. \tag{5}
\]
The constant \(c>0\) is absolute.

Take \(n=12m,\ r=2m,\ C=3m/5\). Let \(u\) range over the odd
integers in \([2^{m-1},2^m)\). Use \(q,N,x,H\) as in (1), allowing
them to depend on \(u\). We first exclude, for most \(u\), **every**
arrival at \(q\) from a source \(y\le x\) whose delay from \(H\)
is in \([m/10,C]\). Shorter arrivals are allowed.

Fix a possible \(N\) in \([n-r,n]\) and fix \(\sigma,f,R,w\)
from (2). The first \(w\) forward steps of the visitor have a
word with \(i\) odds and gain \(g=3^i/2^w\). Since \(w\le C\),
the normalized offset estimate and (2) give
\[
     2^{\sigma+f}x\le V\le V+1\le g(y+1+2^w)
                         \le 2g(x+1).
\]
In fact \(V+1\ge 2^{\sigma+f}(x+1)-2^f+1\), so the displayed
bound suffices for \(g\ge 2^{\sigma+f}/4\).

For each fixed word its inverse requires \(V\) in one class
modulo \(3^i\), since the coefficient of \(V\) after clearing the
denominator is \(2^w\). Since \(V=2^{N+\sigma+f}u-R\), this costs
at most \(2\cdot3^{-i}\) as a fraction of the allowed odd \(u\),
using \(3^i\le3^{3m/5}\le2^{m-2}\) for large \(m\). We drop all
further restrictions on \(u\), including those which selected \(N\).
This is important because \(N\) itself depends on the later bits.

Weighting by \(g^{3/2}\) and summing over all words of length \(w\)
bounds the fraction at these fixed parameters by
\[
  16\,2^{-3(\sigma+f)/2}
    \sum_{i=0}^w\binom wi 3^{-i}(3^i/2^w)^{3/2}
   =16\,2^{-3(\sigma+f)/2}\chi^w,\qquad
          \chi=\frac{1+\sqrt3}{2\sqrt2}<1 .
\]
This is a finite interval version of the inverse word counting
argument in [Weaver, paper 178, §2](https://rstation.ai/problems/collatz/papers/178).
The number of suffix words \(U\) does not enter. Their only relevant
effect on \(V\) is the integer \(\sigma\), and the signed inverse
part contributes at most \(2^f\) possibilities for \(R\).
After paying those possibilities, both \(2^{-3/2}\) and
\(2^{-1/2}\) are below \(\chi\). Summing over the \(r+1\) candidate
values of \(N\) and triples with \(m/10\le\sigma+f+w\le C\)
therefore excludes at most \(O(m^4\chi^{m/10})=o(1)\) of the list.

For each remaining \(u\), let \(b\) be the least positive source
reaching \(q\) by time \(H+C\), and \(d_0\) one arrival time from
\(b\) within this budget. The known source \(x\) gives \(b\le x\).
The lemma and the excluded interval force
\[
                    H\le d_0<H+m/10 .
\]
If a smaller source visited \(T^h b\) at any \(h\le d_0\) by
\(h+m/2\), continuing it would reach \(q\) by \(d_0+m/2<H+C\),
a contradiction. This selection of a minimum *after* excluding
the late arrivals turns the count into a deterministic obstruction.
Since \(B(b)\le N+m\) we have \(B(b)+m\le H\). Also (2) and
shifted growth give
\[
 b+1\ge(2/3)^w(V+1)\ge(2/3)^{m/10}x>2^{10m}+1
\]
for large \(m\). The upper bound \(b<2^{13m}\) follows from \(b\le x\).

Finally a given \(b\) can be selected by only \(O(m^2)\) different
\(u\). There are \(O(m)\) choices for \(d_0\), fixing \(q=T^{d_0}b\),
and \(O(m)\) for \(p\). These determine \(u\) by dividing
\(2^r(q+1)\) by \(3^{n+p}\) and taking the integer part in (1),
since \(0\le A(W)\le3^r<3^{n+p}\). This proves (5).

## What the tests establish

The [earlier binary test](COLLATZ_MERGER_TREE.md) and arbitrary
positive lifts do not enter (5). We exclude *all* smaller-source
certificates in the stated time range, even ones using information
from both bases. The argument allows a later visit or a much longer
incoming trajectory. In particular it cannot exclude a deterministic
criterion with different time bounds.

[Weaver, paper 180, Theorem 1](https://rstation.ai/problems/collatz/papers/180)
also uses a start close to 1 in the ternary coordinate. It controls
a first meeting at a specified shorter clock in a density statement,
including unrestricted incoming time. Here the two conclusions
separate a finite delay on an explicit sequence from a lower bound
with both clocks growing past the bit length. No external asymptotic
result is used.

Run `python3 research/arithmetic/verify_collatz_long_delays.py`.
It checks the congruence construction, the exact minimum within a
bounded inverse tree on selected Mersenne examples, signed cuts and
interval selection on small inputs. The small intervals do not test
the asymptotic exceptional fraction in the proof.
