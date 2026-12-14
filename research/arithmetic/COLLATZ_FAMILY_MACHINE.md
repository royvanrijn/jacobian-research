# A binary generator for the Collatz families

Separate the problem of spelling every binary integer from reaching
it by moves that certify convergence. Both use the suffixes \(0\)
and \(01\). The second problem allows a proof of coverage at both
ends of a binary string, with a free middle.

## Three states for spelling

Begin with \(1\). Track the number of trailing zeros capped at two.
One may stop in any state. Use these output transitions.

| State | Append \(0\) | Append \(1\) | Append \(01\) |
|---|---|---|---|
| 0 | 1 | 0 | 0 |
| 1 | 2 | forbidden | forbidden |
| 2 | 2 | 0 | forbidden |

Every positive integer is spelled exactly once. Between consecutive
ones, a gap of zero zeros uses the single \(1\) transition, a gap
of one zero forces \(01\), and a longer gap forces individual zeros
followed by \(1\). Terminal zeros are unique as well. The single
\(1\) transition is an extra spelling rule and gives no Collatz
certificate. With just doubling and odd \(n\mapsto4n+1\), the
words from 1 would be exactly \(1(01)^*0^*\), missing even \(11\)
(the integer 3).

## A generator with certified edges

Use an unbounded binary word holding the integer. One move is a
finite-state transduction of that word. Iteration rewrites the word,
so this is a different computational model from a finite automaton
reading its input once.

Begin at 1. At a positive integer \(y\) generate the following children.

* Always output \(2y\).
* For odd \(y\) output \(4y+1\).
* For odd \(y\) also try \((2^e y-1)/3\) for \(e=1,2\).
  Keep integral outputs other than 1. Use \(e=1\) for \(y=2\bmod3\),
  \(e=2\) for \(y=1\bmod3\), neither for \(y=0\bmod3\).

For the last rule feed the bits of \(2^e y\) from right to left,
starting with carry 1. Each table entry gives the output bit and
next carry. Accept only with final carry zero and discard leading
zeros on the result.

| Carry | Read 0 | Read 1 |
|---|---|---|
| 0 | 0, 0 | 1, 1 |
| 1 | 1, 2 | 0, 0 |
| 2 | 0, 1 | 1, 2 |

Indeed \(3b+c=d+2c'\) for output \(b\), old carry \(c\), input
\(d\), new carry \(c'\). Summing with place weights gives
\(3x+1=2^e y\) when the carry clears. Parity forces each bit.
The table needs three carry states. Choosing the rule, checking
oddness and excluding the self-loop are separate finite controls.

**Proposition (unique parent).** The generator visits each integer
in the basin of 1 exactly once, and no others. Thus coverage of
all positive integers by this generator is equivalent to Collatz.

**Proof.** Write \(S(n)\) for the odd part of \(3n+1\) on odd inputs.
The second rule preserves \(S\) because
\(3(4y+1)+1=4(3y+1)\). The third has \(S(x)=y\). Thus every edge
preserves convergence. Each \(x>1\) has exactly one possible parent.

| \(x\) | Parent |
|---|---|
| even | \(x/2\) |
| \(5\bmod8\) | \((x-1)/4\) |
| \(3\bmod4\) | \((3x+1)/2\) |
| \(1\bmod8\) | \((3x+1)/4\) |

For odd \(x\), the second row applies exactly when \(v_2(3x+1)\ge3\).
It decreases that valuation by two and leaves the next odd destination
unchanged. The remaining rows for odd \(x\) perform the actual next
odd step. If stripping brings us to 1, stop there. Consequently every
convergent start reaches 1 by the parent operation. Reverse the path
for existence. Uniqueness follows from the forced parent and the
absence of a parent at 1. No monotonicity of the parent in ordinary
integer size is asserted. \(\square\)

## What can be proved about binary coverage

Put \(T(n)=n/2\) for even \(n\) and \(T(n)=(3n+1)/2\) otherwise.
Reaching 1 for \(T\) is equivalent to reaching 1 for ordinary
Collatz. [Monks, Theorem 1.1](https://monks.scranton.edu/content/pubs/SufficiencyRev4.pdf)
shows every nonconstant arithmetic progression meets every merging
class. In particular every finite suffix occurs in the basin of 1.
The construction below also prescribes the total length and leading
digits. It adapts the leading-word and filler argument in the
[proof of Theorem 20, v2](https://rstation.ai/problems/collatz/papers/64/v2)
to this special case. We give the proof directly.

**Theorem (two ends at every sufficiently large length).** Fix a
positive target \(b\) prime to 3, a nonempty binary prefix beginning
with 1, and a nonempty binary suffix. For every sufficiently large
length there is a positive integer of exactly that binary length,
with those ends, whose \(T\)-orbit passes through \(b\).
For \(b=1\) each such integer is generated from 1.

**Proof.** Let the suffix have length \(k\) and value \(0\le x<2^k\).
Put \(y=T^k(x)\) with \(T(0)=0\), and let \(r\) be the number of
odd steps used. For \(s\ge0\),
\[
 T^k(x+2^k s)=y+3^r s,\qquad 0\le y<3^r .
\]
Indeed the difference loses a factor 2 at each step and gains 3
at an odd step, so the first \(k\) parities agree. The size bound
follows by maintaining \(T^j(x)<2^{k-j}3^{r_j}\), with \(r_j\)
odd steps so far. If \(r>0\), the last odd step and subsequent
halvings show \(3\nmid y\).

For the suffix alone, take \(b=1\). If \(r>0\), choose large
\(t\) with \(2^t=y\bmod 3^r\) and set \(s=(2^t-y)/3^r\).
If \(r=0\) take \(s=1\). Powers of 2 exhaust the units modulo
\(3^j\) for \(j\ge1\), since 2 has order two modulo 3 and
\(v_3(4^{3^i}-1)=i+1\) by successive cubing.

For both ends, first find a fixed \(m\) prime to 3 reaching \(b\)
such that the normalized binary mantissa of
\[
                  \alpha=2^k m/3^{r+1}
\]
lies strictly inside the desired prefix interval. For a prefix
of length \(h\) and value \(H\), this means
\(H<2^{h-1-e}\alpha<H+1\) with \(e=\lfloor\log_2\alpha\rfloor\).
Starting at \(m_0=b\), choose successively
\(m_{i+1}=(2^{d_i}m_i-1)/3\) integral and prime to 3 with
\(4\le d_i\le9\). The six exponents cover the units modulo 9,
so this is possible. Each new value reaches its predecessor
in \(d_i\) shortcut steps and grows by at least a factor five.
Now
\[
 \log_2 m_j=\log_2 b+\sum_{i<j} d_i-j\log_2 3
      +\sum_{i<j}\log_2(1-2^{-d_i}/m_i).
\]
The last sum converges absolutely. The fractional parts are dense
by irrational rotation, which remains dense under a convergent
additive perturbation. Thus the search for \(m\) terminates.

Let the requested bit length be \(D\) and put \(a=D-e-1\).
Set \(M=2\cdot3^r\). Choose \(0\le c<M\) so that
\[
                    2^c\equiv 2^a m-3y\pmod{3^{r+1}} .
\]
The right side is a unit. For large \(D\), \(a>c\) and
\[
 N=x+2^k\frac{2^a m-2^c-3y}{3^{r+1}}
\]
uses a nonnegative integer quotient. Its first \(k\) steps take
it to \(2^c(2^{a-c}m-1)/3\). After \(c\) halvings, one odd step
and \(a-c-1\) further halvings it reaches \(m\). Meanwhile
\(N=2^a\alpha+O(1)\) with error bounded independently of \(D\),
since \(c<M\). This gives both the prefix and length.

For an explicit cutoff the absolute error is below \(2^{k+M+2}\).
The distance of the leading term to either prefix boundary is at
least \(2^{a-\max(0,h-1-e)}/3^{r+1}\) by clearing denominators.
It suffices to take
\(a\ge k+M+3+\operatorname{bitlength}(3^{r+1})+\max(0,h-1-e)\).
\(\square\)

This leaves the middle digits free. If a counterexample exists,
its orbit contains a target prime to 3 after an odd step. The same
theorem then supplies **nonconvergent** starts for all the same ends
and all sufficiently large lengths. Testing bounded ends therefore
cannot settle exact coverage.

## Running the machine

Run `python3 verify_collatz_family_machine.py` in this directory.

| Option | Result |
|---|---|
| `--spell 6` | Unique binary spellings through six bits |
| `--depth 5` | First six levels of the generator from 1 |
| `--suffix 111` | A power-of-two certificate for a suffix |
| `--ends 101 011 --length 32` | A witness with both ends and specified length |
| `--check 1000000` | Check bit rules, constructions and finite reachability |

The last command checks all suffixes through ten bits, 600 two-end
examples and every start from 1 through one million. It follows
forced parents, verifies each edge in the forward generator and
caches depths only for certified vertices. Intermediate values
may exceed one million. Maximum depth in this finite range is
232, first attained at 837799. This depth counts generator edges.
