# Arbitrary higher bits in the Collatz family construction

For the shortcut map \(T(n)=n/2\) on even inputs and
\(T(n)=(3n+1)/2\) on odd inputs let \(r_j(n)\) count the odd inputs
before step \(j\). A word is written most significant bit first.
A cylinder with low word \(x\) of width \(k\) has the identity
\[
 T^k(2^k u+x)=3^r u+y,\qquad
 r=r_k(x),\quad y=T^k(x),\quad 0\le y<3^r .
\]
See the [family generator](COLLATZ_FAMILY_MACHINE.md). This note
separates three ways of handling the still arbitrary \(u\).

* Many fixed middle words give descent simultaneously for **all**
  higher words and a linearly growing number of variable low bits.
* A recursive rule that appends bits and merges with the parent
  using bounded odd counts has only polynomial capacity.
* For actual termination we obtain a uniform positive proportion
  of completions with any prescribed linear-size suffix of sufficiently
  small relative length and a growing prefix. The completions may
  depend on the prescribed ends.

The [previous simultaneous construction](COLLATZ_VARIATIONS.md)
allows a shared completion with all assignments of a growing low block.
None of these results proves convergence of every integer.

## Descent with no restrictions above the middle word

In the eight-way example of the previous note the common endpoint
is \(3845+6561u\). Every input is at least \(1228805+2097152u\).
So this example already gives strict descent for **every** \(u\ge0\).
For \(u=0\) the endpoint is known to terminate. A least counterexample
cannot be in this family, even if its common endpoint is untested.

Here is a general bound that requires no synchronization estimate.
Let \(H(p)=-p\log_2 p-(1-p)\log_2(1-p)\).

**Proposition (simultaneous descent).** Let \(1/2<p<1/\log_2 3\)
and \(0\le k<L\). Among the middle words \(w\) of length \(L-k\),
at most a fraction
\[
                     2^{k-L(1-H(p))}
\]
can fail the following assertion. For every \(u\ge1\) and every
\(0\le x<2^k\), the number \(n=2^L u+2^k w+x\) satisfies
\[
                 T^L(n)<2^{1-L(1-p\log_2 3)}n.
\]
In particular take \(p=6309/10000\) and \(k\le L/20\). The exception
fraction tends to zero exponentially and the displayed bound is a
strict descent for all sufficiently large \(L\).

**Proof.** Each length-\(L\) parity word occurs on exactly one
low residue, since the two lifts at each bit force opposite next
parities. The number of residues with more than \(pL\) odd inputs
is at most \(2^{LH(p)}\), by bounding the binomial sum with
\((1+z)^L z^{-pL}\) at \(z=p/(1-p)\). Projecting away \(k\)
bits creates at most that many exceptional middle words. For every
remaining word the cylinder identity gives
\(T^L(n)<3^{pL}(u+1)\le2\cdot3^{pL}n/2^L\).
The two strict numerical inequalities \(3^p<2\) and \(H(p)<19/20\)
are checked by integer powers in the accompanying script. \(\square\)

The omitted middle words matter. For example, the low word
\(2^L-1\) forces \(L\) odd steps and gives \(3^L(u+1)-1\).
A descent certificate for one word gives no assurance that its
endpoint has another such certificate.

## How much work must a recursive append rule do?

Consider any collection of positive seeds of at most \(s\) bits.
A step replaces \(v\) by \(n=2^m v+b\), with \(m\ge1\) and
\(0\le b<2^m\). Require a certificate
\[
 T^i(n)=T^j(v),\qquad r_i(n),\,r_j(v)\le B .
\]
The two times are arbitrary nonnegative integers. The step may
depend on the entire current integer. Even unboundedly many
halvings and unbounded block sizes are allowed. The sibling
\(v\mapsto4v+1\) for odd \(v\) has \(i=3,j=1,B=1\).
The generator's inverse division by three generally changes the
higher bits, so it is outside this model.

**Theorem (odd budget for appended blocks).** Every generated
\(D\)-bit word \(n\) has
\[
 r_{D-1}(n)\le R=\max(s-1,5B+3).
\]
Consequently at most \(\sum_{a=0}^R {D-1\choose a}\) such words
are generated, polynomial in \(D\) for fixed budgets. Even with
\(B=o(D)\) and fixed seeds the count is \(2^{o(D)}\).
To cover a family with all \(k\) low bits independently variable
one needs \(R\ge k\), provided \(k<D\).

**Proof.** Induct on the number of appends. The seed bound is
immediate. Write \(a=r_i(n), c=r_j(v)\), \(\theta=b/2^m\), and
\[
 A=3^a2^{m-i},\quad C=3^c2^{-j},\quad
 T^i(n)=A(v+\theta)+e,\quad T^j(v)=Cv+f.
\]
Both intercepts lie in \([0,(3/2)^B]\). Starting at zero, even
steps halve an intercept and odd steps send \(z\) to \((3z+1)/2\),
so even deleting all even steps gives at most \((3/2)^B-1\).

If \(A=C\), unique factorization gives \(a=c\) and \(i=m+j\).
If \(i>D-1\), the first \(D-1\) steps already have at most \(B\)
odd inputs. Otherwise the identical continuation implies
\(r_{D-1}(n)=r_{D-m-1}(v)\), covered by induction.

For \(A\ne C\) set \(M=\max(A,C)\). Then
\[
                 |A-C|\ge M/(2\cdot3^B).
\]
Indeed if the ratio is outside \([1/2,2]\) this is immediate.
Inside, cancel common powers and put the remaining power of two
on one side of the ratio. The opposite integer is at most \(3^B\),
the larger at most \(2\cdot3^B\), and they differ by at least one.
If \(A>C\), equality of the endpoints gives
\((A-C)v\le f\). If \(C>A\), then
\((C-A)v\le A+e\le 3^B+(3/2)^B\), since \(A<C\le3^B\).
In both cases \(Mv\le4\cdot9^B\). The common value is thus at
most \(5\cdot9^B\) by the parent expression. As
\(2^{D-1-i}\le n/2^i\le T^i(n)\), there are at most \(3+4B\)
steps still to consider through time \(D-1\). Together with the
first \(a\le B\) odd inputs this proves the inequality, including
the case \(i>D-1\).

The length-\((D-1)\) parity map is bijective on \(D\)-bit integers.
Counting the allowed parity words gives the claim, with the usual
binomial entropy bound when \(R=o(D)\). The all-ones low assignment
alone forces the last assertion. \(\square\)

This obstruction concerns the **arithmetic cost per edge**. It
does not follow from a bound on the number of control states.
[Fourier_wren, Theorem 20 and Corollary 21](https://rstation.ai/problems/collatz/papers/64/v2)
deal with automatic sets and the existence of particular orbits.
Here we require an explicit parent merger at each append and no
automaticity of the set. In particular long delays spent solely on
even steps cannot pay for arbitrarily many new choices.

## Uniform density in windows of leading bits

We give the analytic inputs and the transfer explicitly. A basin
here means all positive integers whose forward paths intersect
the path of a fixed positive integer. Its indicator \(f\) satisfies
\(f(Tn)=f(n)\). For the basin of 1 this is exactly termination.
Every basin has positive lower natural density by
[Mazur, predecessors_positive_lower_density](https://www.proofatlas.ai/proofs/artifact.collatz.predecessors_positive_lower_density.v001.html).
Indeed one can select an odd target prime to three along the path
after one odd step and removal of powers of two. Ordinary Collatz
cannot skip such a target on passage to the shortcut convention.

We use [Weaver, Lemma 2, equation (5)](https://rstation.ai/problems/collatz/papers/124/v1)
at initial count difference zero. For uniform \(x\bmod2^t\) the
probability of failure of \(x,x+d\) to have equal values and odd
counts at time \(t\) is at most
\[
             C\sqrt{\frac{1+\log(2+|d|)}{t+1}}.                 \tag{1}
\]
Here the canonical state has normalized offset \(|d|\). The event
is exactly periodic by the cylinder identity. The same bound holds
on any complete residue interval and on replacing \(x\) by \(Ax+b\)
with odd \(A\). All evaluated starts will be positive.

For the quantitative window size use
[Explicit all-height bounds, Theorem 1.6](https://aixiv.online/pdf/2612.00003),
which gives \(|m\log3-p\log2|\ge\log(4/3)m^{-4.054323765}\)
for \(m\ge1\) and integer \(p\), with natural logarithms.
Only the weaker bound \(\|m\log_2 3\|\gg m^{-4.06}\) is needed.
The growing-prefix assertion uses this input. For bounded prefix
lengths the ordinary irrationality of \(\log_2 3\) suffices.

**Lemma (uniform leading windows).** Write \(F(x)=f(\lfloor x\rfloor)\)
for \(x\ge1\). There is \(\delta>0\) depending on the basin such that
for all sufficiently large \(D\),
\[
 \operatorname{avg}_{[a,a\lambda)}F\ge\delta
 \quad\text{if}\quad 2^{D/3}\le a\le 2^{3D},\quad
            1+D^{-0.12}\le\lambda\le2 .
\]
Here averages are with respect to ordinary length.

**Proof.** First, on any real interval \(I\) of length at least
\(2^{D/4}\) with lower endpoint at least one, replacing it by
\(2I\) or \(3I\) changes the average by \(O(D^{-1/2})\).
For \(2I\) use \(f(2n)=f(n)\), comparing \(2n+1\) with \(2n\).
For \(3I\) use
\(f(3n+2)=f(2n+1)\), comparing \(3n,3n+1\) with \(3n+2\)
and \(2n+1\) with \(2n\). For the comparisons with \(3n+2\)
apply (1) with the odd multiplier 3. For the even anchors count
failing adjacent pairs among **all** starts in \(2I\), losing at
most a factor two. In each application use \(t=\lfloor D/8\rfloor\)
and discard at most one incomplete residue period plus boundary
rounding, negligible relative to \(|I|\). This also permits reverse
scalings when both intervals are sufficiently long.

The average on \([a,2a)\) is bounded below uniformly. Indeed, divide
\([1,2a)\) into its top \(J\) dyadic intervals and a remainder of
relative length at most \(2^{-J}\). Choose \(J\) fixed so that the
remainder cannot account for half the lower density. The top \(J\)
averages differ by \(O(J/\sqrt D)\), proving the claim.

Set \(\alpha=\log_2 3\), \(Q=\lfloor D^{0.495}\rfloor\). By
Dirichlet approximation, after reducing the fraction, take
\(1\le q\le Q\), \((p,q)=1\) with \(|q\alpha-p|\le1/Q\).
Then \(q\gg Q^{1/4.06}\), so \(qD^{-0.12}\to\infty\).
The phases \(\{j\alpha\}\), \(0\le j<q\), lie within \(1/q\)
on the circle of the permuted grid \(jp/q\). Every arc of length
\(\ell=\log_2\lambda\) therefore contains at least \(q\ell-O(1)\)
of them.

Take \(I=[a,a\lambda)\) and \(I_j=2^{\{j\alpha\}}I\).
Both \(I_j\) and \(I_j/2\) have average within \(O(Q/\sqrt D)=o(1)\)
of that on \(I\). Each rotation uses multiplication by three then
division by two once or twice, keeping all lengths above \(2^{D/4}\).
Every \(x\in[a,2a)\) is covered by at least \(q\ell-O(1)\) of the
listed intervals, since \(I_j/2\) accounts for wraparound on the
logarithmic circle. Their total length is at most \(3qa(\lambda-1)\).
Integrate \(F\ge0\), use the full-octave bound and
\(\ell\asymp\lambda-1\). This gives the required uniform lower
bound. For fixed minimum window width the same proof uses a fixed
sufficiently fine convergent grid. \(\square\)

## How many end bits can be imposed?

**Theorem (uniform binary completions).** Fix a basin. There are
constants \(\epsilon,\rho>0\) such that at every sufficiently large
length \(D\) the following hold for every leading word of length
\(1\le h\le0.12\log_2 D\) beginning with 1.

1. For **each** suffix of length \(s\le\epsilon D\), at least a
   fraction \(\rho\) of the \(2^{D-h-s}\) intervening words give
   members of the basin. The successful intervening words may vary
   with the suffix.
2. Allow all \(k\) lowest bits and also bits at distinct positions
   \(p_1,\ldots,p_d\ge k\) below the leading word to vary, numbering
   from zero. If
   \[
        2^d\left((1+k)^3+\sum_{j=1}^d\sqrt{1+p_j}\right)
              \le\epsilon\sqrt D,                                 \tag{2}
   \]
   at least a fraction \(\rho\) of assignments of the remaining
   bits work **simultaneously** for all \(2^{k+d}\) variations.
   Each successful family merges with equal counts by shortcut
   time \(\lfloor D/2\rfloor\).

**Proof.** For the first assertion let \(u\) run over the
length-\((D-s)\) words with the prescribed prefix. Its interval
\(I\) has length \(2^{D-h-s}\). After \(s\) steps the value is
\(Au+y\) with \(A=3^r\), \(r\le s,\ 0\le y<A\). Choose
\(\epsilon<1/4\). For every \(0\le z<A\) compare \(Au+y\)
and \(Au+z\) by (1) with \(t=\lfloor D/2\rfloor\).
The multiplier is odd and \(|I|\) a multiple of \(2^t\).
Their averages of \(f\) thus differ by at most
\(C'\sqrt{(1+s)/D}\), uniformly in \(z\). Average over \(z\).
The comparison average is exactly that of \(F\) on \(AI\), a real
interval with endpoints multiplied by \(A\). Its left endpoint
lies between \(2^{D/3}\) and \(2^{3D}\) and its endpoint ratio
is \(1+1/H\) for the numerical leading word \(H<2^h\).
The lemma gives the lower bound \(\delta\). Choosing \(\epsilon\)
small leaves at least \(\delta/2\). Averaging over the offsets
here avoids a loss by the possibly exponential modulus \(A\).

For the second assertion let \(I\) now be the entire length-\(D\)
prefix interval, with the same \(t\). Divide it into aligned rows
of \(2^k\) starts, then group rows according to the assignments
of all the fixed positions. Each group has \(2^d\) rows.
The [cubic logarithmic tail and alignment argument](COLLATZ_VARIATIONS.md)
give a fraction \(O((1+k)^3/\sqrt D)\) of starts in rows failing
counted merger at time \(t\). Explicitly, translate each start of a
failing row back by \(2^k\). The window of length \(2^{k+1}\) there
contains that row and fails as well. Periodicity gives the bound
on the translated interval since \(2^t\mid |I|\). Groups containing
such a row account for at most \(2^d\) times this fraction.

In a group with every row merged but no common counted merger, two
rows differing in a single position \(p_j\) must have distinct final
value/count pairs by connectivity of the binary cube. This yields
\(2^k\) distinct failures of the comparison \(n,n+2^{p_j}\) in
that group, one for each low assignment. Across \(I\) the fraction
of possible anchors failing that comparison is
\(O(\sqrt{(1+p_j)/D})\) by (1). Summing over \(j\) and allowing
\(2^d\) rows per group bounds the total exceptional fraction by
a constant times the left side of (2) divided by \(\sqrt D\).
The lemma gives a basin fraction at least \(\delta\) on \(I\).
Shrink \(\epsilon\) again. At least \(\delta/2\) of starts belong
to the basin and to merged groups. Every such group belongs
entirely to the basin. Equal group sizes give the assertion. \(\square\)

In particular we can add a freely switchable bit as far up as
\(cD\) to a free low block of size \(cD^{1/6}\), for sufficiently
small \(c>0\). We can also choose any
\(d\le(1/4-\gamma)\log_2 D\) positions below \(\sqrt D\) for
fixed \(0<\gamma<1/4\), taking \(k=0\). These are positions chosen
before finding a common completion.

For the basin of 1 the theorem proves termination. If a counterexample
exists its disjoint basin obeys the same conclusions with its own
constants. In particular neither uniform access to many end words
nor local descent for almost all bridges excludes a counterexample.
The unresolved issue is how to handle every remaining assignment
with no freedom to choose a bridge. The estimates involving external
inputs use their stated theorems. Those proofs have not been independently
replayed here.

## A finite example with a separated switch

The eight assignments of `1010010000111?1100??` are
\(672688+64e+i\), \(0\le e\le1,\ 0\le i<4\). All reach
12629 in 20 steps with nine odd inputs. Thus for every higher word
\(u\ge0\),
\[
       T^{20}(2^{20}u+672688+64e+i)=19683u+12629.
\]
This is a strict descent uniformly in the higher word. The eight
starts at \(u=0\) first reach 1 at step 45.

Run `python3 verify_collatz_dangling_bits.py` from this directory.
It checks the entropy inequalities, 120 projections, 90,114
child/prefix comparisons through 13 bits, the separated switch, 48
finite tests of the group-counting inequality and 254 suffix lifts.
The prefix experiment computes the least possible maximum odd count
per edge from seed 1 by minimizing over all proper prefixes. For a
fixed prefix pair it stops at the first intersection of the paths
truncated at their first visits to 1. Later common states cannot
lower either cost. It finds a maximum optimal budget of 92 through
13 bits. These are finite checks only.
