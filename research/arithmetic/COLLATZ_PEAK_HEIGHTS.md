# Prime valuations and descent between Collatz peaks

On positive odd integers use \(T(n)=(3n+1)/2^{v_2(3n+1)}\).
All densities below are natural densities **among odd starting
values** for a single step \(n\mapsto T(n)\). There is no assumption
about frequencies along an individual orbit.

## A five-step obstruction

A strict descent function cannot rank coprime products by adding
separate contributions from their prime powers. Indeed
\[
  19\cdot5=95\longmapsto143\longmapsto215\longmapsto323=19\cdot17,
  \qquad 17\longmapsto13\longmapsto5 .
\]
The two paths demand opposite rankings of 5 and 17 if multiplication
by 19 preserves their order. This excludes every function of the form
\(C+\sum_{p\mid n}f_p(v_p(n))\), even with arbitrary real contributions.
Even adding an arbitrary function of \(v_2(3n+1)\) to such a sum
fails. Use \(13\cdot11=143\to215\to323\to485\to91=13\cdot7\)
and \(7\to11\). All four endpoints have that valuation equal to one.

## Encoding a rising run

Write \((n+1)/2=2^k u\) with \(u\) odd. Set \(P(n)=3^k u\)
and \(k(n)=k\). If \(k>0\), the next odd step replaces one
factor of 2 in \((n+1)/2\) by a 3. Thus there are exactly \(k\)
rises to the peak \(2P(n)-1\), where a peak means a value congruent
to 1 modulo 4, including 1 as an absorbing state. The peak parameter
\(P\) is odd. From a peak define its successor by
\(R(P)=P(T(2P-1))\), where the \(P\) on the right is the function
of an odd starting value.

For any fixed \(L\ge1\) set \(P_0=P(n)\), \(P_{j+1}=R(P_j)\) and
\[
           V_L(n)=\left(\prod_{j=0}^{L-1}P_j\right)^2+k(n)-1.
\]
It is a nonnegative integer, zero exactly at 1. For example
\(7,11,17,13,5,1\) gives \(82,81,80,48,8,0\) at length one.
But \(41\to31\) raises the same height from 440 to 6564.

**Theorem.** Every rise decreases \(V_L\) by one. The density
\(\delta_L\) of inputs where \(V_L(T(n))\ge V_L(n)\) satisfies
\[
 \frac{8^{-L}}2\le\delta_L\le\frac{\rho^L}2,\qquad
 \rho=\frac{\sqrt3}{4(1-2^{-3/2})(2-\sqrt{3/2})}<0.865 .
\]
Every fixed length has explicit exceptions.

**Proof.** Rises preserve the product and decrement \(k\). At a
peak \(n\), put \(a=v_2(3n+1)\ge2,\ b=k(T(n))\ge0\). Then
\[
  R(P)=\frac{3^b(3P+2^{a-1}-1)}{2^{a+b}} .
\]
The new product divided by the old is \(P_L/P_0\).
If the product decreases, the difference of the squares exceeds
\(b\), since the new product is at least \(3^b\). Thus a failure
of strict descent is exactly \(P_L\ge P_0\) at a peak.

For uniform odd inputs in the sense of residue densities, half are
peaks. Conditional on a peak the pair \((a,b)\) has mass \(2^{-a-b}\),
and consecutive pairs are independent for any fixed finite word.
In fact the exact pair condition is
\[
           3n+1=2^a(2^{b+1}u-1),\qquad u\text{ odd}.
\]
It selects one class modulo \(2^{a+b+2}\) inside \(1\bmod4\).
Increasing \(n\) by this period increases the next peak
\(2\cdot3^b u-1\) by \(4\cdot3^{b+1}\), uniform among peaks
modulo every power of two. Iterate this argument. Compare
[Tao, (1.1) and Proposition 1.9](https://arxiv.org/pdf/1909.03562)
on Syracuse valuations for approximately uniform starting residues.
Only the elementary fixed-word count above is needed.

On each word \(P_L\) is affine in \(P_0\) with positive intercept
and slope \(\prod 3^{b+1}/2^{a+b}\), which cannot equal one.
For density we may test just whether the slope exceeds one.
Each fixed word has at most finitely many discrepancies. To justify
the countable sum, take finitely many words of total conditional
mass arbitrarily close to one and bound the whole complement by
its remaining mass. Consequently
\[
  \delta_L=\tfrac12\Pr(3^{L+B}>2^{2L+A+B}),
  \qquad A=\sum(a-2),\quad B=\sum b .
\]
Here \(A,B\) are independent with the same mass
\(\binom{L+j-1}j2^{-L-j}\) at \(j\ge0\), by weak compositions.
The expectation of the square root of one slope factor is \(\rho\)
by two geometric sums. Markov's inequality gives the upper bound.
Repeating \((2,1)\) gives slope \((9/8)^L\) and the lower bound.
Explicitly \(n=4\cdot8^L-7\) has this word, since
\(P_j=2\cdot9^j8^{L-j}-3\) for \(0\le j\le L\).
For \(j<L\) this is 13 modulo 16, which forces the indicated pair
and gives the next value by the displayed affine formula. \(\square\)

## Reproduction and limitation

Run `python3 verify_collatz_peak_heights.py` in this directory.
It verifies the finite paths and computes densities by summing
over \(B\le4L+100\) with rational arithmetic and bounding the
omitted tail by its probability. In particular \(\delta_1\) is
approximately \(0.14313725\), and \(\delta_{100}\) approximately
\(1.53258\cdot10^{-8}\). The command
`python3 verify_collatz_peak_heights.py 41 --length 1 --steps 7`
shows a trajectory.

The length is fixed before counting inputs. Raising it changes
the function and requires looking farther into the orbit. Arbitrarily
small exceptional density therefore gives no universal descent.
In particular the argument does not rule out a cycle or a divergent
orbit. An orbitwise bound on the repeated increases would require
additional information.
