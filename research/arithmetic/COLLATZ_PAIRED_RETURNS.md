# Exact paired returns for the directed Collatz test

Let \(T(x)=x/2\) for even \(x\) and \(T(x)=(3x+1)/2\) for odd
\(x\). Write \(q_i\) for the number of odd inputs before time \(i\).
We use the two branches
\[
 A(t)=81t+2,\qquad B(t)=729t+20=9A(t)+2,\qquad t\ge0.
\]
We seek a **single** parameter \(t\) for which both arms reach the
corresponding arms at \(m\), with the same shortcut time \(H\) and
the same odd count \(N\). Put \(W=2^H/3^N\).

The target quantifier is important. For all large \(N\) and
\(|H-2N|\le\sqrt N\) we obtain at least \(W/N^C\) such parameters
per target on at least a fraction \(N^{-C}\) of the target classes
modulo \(3^N\), with simultaneous first arrival from above.
The qualifying classes depend on the budgets. We do not obtain this
for an arbitrary previously chosen \(m\).

[Lean Assurance Lab, paper 345](https://rstation.ai/problems/collatz/papers/345)
studies the implication for reach-one indicators on these arms and
gives smaller witnesses outside an exceptional set.
[Paper 348](https://rstation.ai/problems/collatz/papers/348), in
“A shared short interval for the two colors”, gives separate large
ancestor sets and identifies the need for exact pairing. Its scale
comparison at the end also limits the use of any single window.
The [prescribed-clock obstruction](COLLATZ_PRESCRIBED_CLOCKS.md)
excludes pairing at equal scale in the two narrow windows there.
Here we allow an offset above two on the second arm.

For an arm starting at \(x\) and ending at \(a\), write
\(a=x/W+\xi\), where \(\xi\) is the affine intercept of its
parity word. With the second arm starting at \(9x+2\), the exact
condition on the second intercept is
\[
                    \zeta=2+9\xi-2/W.                         \tag{1}
\]
We enforce it by returning to the same affine relation in forward
time. This also supplies inverse identities with integral states.
The key to counting returns is to control the difference and the sum
of the odd counts on two separate random walks.

## A finite set of exact returns

A word below gives the chronological input parities of the first arm.
At each step its next parity can be prescribed by one more bit of
\(t\). Indeed, adding \(2^i\) to \(t\) changes the value at time
\(i\) by \(81\cdot3^{q_i}\), an odd integer. The second arm also has
odd coefficient \(729\cdot3^{q_i(B(t))}\) on the free suffix.
Consequently these words biject with \(t\bmod2^H\), each with
probability \(2^{-H}\) on a uniform residue.

**Lemma (return words).** Each row gives the simultaneous identity
\[
  (T^h A(t),T^h B(t))=(A(m),B(m)),\qquad
  t=t_0+2^h u,\quad m=m_0+3^n u\quad (u\ge0)
\]
with \(n\) odd inputs on each arm.

| Word | First-arm parities | \(h\) | \(n\) | \(t_0\) | \(m_0\) |
|---|---|---:|---:|---:|---:|
| \(U\) | `0111011100000000` | 16 | 6 | 33804 | 376 |
| \(V\) | `01110100101000000` | 17 | 6 | 21580 | 120 |
| \(G\) | `011101111010001011110101011100000000` | 36 | 18 | 57931812108 | 326602763 |

All three words return an input pair \((x,9x+2)\) to the same
relation and force the new first entry to be \(2\bmod81\), even
if the old one had another ternary residue. In \(U\) we may insert
any number of ones after letter 14, increasing both counts and
the time by the number inserted and retaining the relation. After
such an insertion we use a subsequent unmodified word to ensure the
ternary residue. Every nonempty suffix of \(G\), on either arm, acts
as \(z\mapsto az+b\) with \(0<a<1\) and \(b/(1-a)<62\).

**Proof.** The second-arm words in row order are
`0000001011001101`, `00000001011001101` and
`000000100110111101101111011000011100`.
Substitution at \(t_0\) gives the displayed endpoints. Increasing
the first input by \(2^h v\) shifts the final pair by
\((3^nv,9\cdot3^nv)\), proving both the identities and the
residue assertion since \(n\ge4\). After letter 14 of \(U\) the
pair is \((z,3z+2)\). An odd \(z\) gives two odd steps preserving
that relation. For the suffix checks start with \((P,Q,C)=(1,1,0)\)
and prepend bits \(w\) from right to left by
\[
             (P,Q,C)\longmapsto(2P,3^wQ,2C+wQ).
\]
The map is \((Qz+C)/P\). The minimum \(P/Q\) over the two lists
of nonempty suffixes is \(134217728/129140163\), and the maximum
\(C/(P-Q)\) is \(309942511/5077565\). These finite substitutions
are reproduced by the [checker](verify_collatz_paired_returns.py).
\(\square\)

For \(G\), the offsets are \(1682856865/34359738368\) and
\(2608680251/1073741824\), about \(0.049\) and \(2.429\).
This is an exact realization of (1). In parameter coordinates
the contraction is
\[
 m=\tau+\lambda(t-\tau),\qquad
 \lambda=3^{18}/2^{36},\qquad
 \tau=-1645659244/68332056247 .
\]
The denominator of \(\tau\) is a unit at both 2 and 3. Consequently
\(G^j\) works on exactly the source class \(t\equiv\tau\bmod2^{36j}\)
and reaches the target class \(m\equiv\tau\bmod3^{18j}\).
Indeed the formula transports these congruences one step at a time.
Conversely for any positive \(m\) in the latter class the inverse
\(\tau+\lambda^{-j}(m-\tau)\) is a positive integer in the former.
Every intermediate parameter is positive in this inverse construction.

## Steering the counts

Let \(X_i=T^i A(t),\ Y_i=T^i B(t)\) with counts \(p_i,r_i\).
Put
\[
                 k_i=2+r_i-p_i,\qquad S_i=p_i+r_i-i.
\]
As long as \(k_i\ge0\), write \(Y_i=3^{k_i}X_i+c_i\).
The slopes on the free suffix cancel, so \(c_i\) is a
prefix-measurable integer. Initially \((k,c)=(2,2)\).
For parity bits \(a,b\) of \(X,Y\), whenever \(k,k'\ge0\),
\[
 k'=k+b-a,\quad S'=S+a+b-1,\quad
 c'=((1+2b)c+b-3^{k'}a)/2.                                    \tag{2}
\]
At a positive gap a negative \(c\) stays negative even on the
step down to zero. A mixed step occurs precisely when \(c\) is odd.
Until the first tie we can generate the pair using two independent
fair sign sequences. At mixed steps take the next sign for \(k\)
and leave \(S\) fixed. At equal steps take the next sign for \(S\)
and leave \(k\) fixed. The choice of sequence is made before the
fresh bit is read. Equation (2) then determines that bit uniquely.

For comparison, [Weaver, paper 13](https://rstation.ai/problems/collatz/papers/13/v1)
uses the mixed walk and controls physical time conditional on
excursion length in Theorem 3. Here we need simultaneous control
of both sign sums at a physical deadline. We give the estimates
directly.

**Lemma (two sign sequences).** Fix \(D>0\). Start a block with
\(s\le k\le2s\) at large integer \(s\), arbitrary \(c,S\), and take
\(s^2\le L\le 10s^2\) physical steps. For \(s'=2s\) or \(s/2\)
and any \(v\) with \(|v-S|\le Ds\), with probability at least
\(p_D>0\) the gap stays positive and ends in \([s',2s']\),
while \(S\) ends within \(s'\) of \(v\). Throughout, each coordinate
moves at most \(C_D s\) from its starting value.

**Proof.** First, except for probability \(o(1)\), on paths staying
positive through the block each sign sequence is used at least
\(M=\lfloor s^2/100\rfloor\) times. We detail both bounds since
the two random times are adaptive.

At a positive level \(j\) the waiting time \(R\) in equal steps
before the next mixed step satisfies
\[
  \Pr(R\ge l\mid\text{entry})\le\min(1,2^{e_j-l}),
  \qquad e_j=v_2(3^j-1)\le2+v_2(j).
\]
Indeed agreement on \(l\) parities is agreement modulo \(2^l\)
by the parity bijection. This requires
\((3^j-1)X+c\equiv0\bmod2^l\) for a fresh uniform \(X\).
The valuation bound follows by factoring successive differences
of squares. Thus the sum of \((R-e_j)_+\) through the first \(M\)
mixed moves, stopped at a tie, is at most \(3M\) except with
exponentially small probability. Conditional exponential moments
are bounded by those of a geometric variable of mean one, and
we pad with zeros after stopping.

For the unrestricted mixed walk \(J_i\) starting at \(k\), with
probability tending to one
\[
          \sum_{0\le i<M,\ J_i>0}v_2(J_i)\le 2M .
\]
For each fixed \(l\ge1\), the proportion of visits to multiples
of \(2^l\) tends in probability to \(2^{-l}\) by the finite
irreducible chain occupation law, uniform in the initial residue.
For the tail \(l>l_0\) the binomial mass function is unimodal
with maximum \(O(1/\sqrt{i+1})\). Its sum on one progression is
at most \(2^{1-l}+O(1/\sqrt{i+1})\) by spacing on the parity
lattice and comparing each side of the mode with its integral.
Only \(l\le\log_2(2s+M)\) contribute for positive positions.
Thus the expected normalized tail is
\(O(2^{-l_0}+M^{-1/2}\log M)\). Apply Markov and let \(l_0\)
grow. In particular the first \(M\) mixed moves or an earlier
tie take at most \(8M\) steps with high probability.

In the opposite direction, at a mixed move at positive **even**
\(k\), the two candidate next offsets \((3c+1)/2\) and
\((c-3^{k-1})/2\) have opposite parities. The next step is
therefore equal with probability \(1/2\). The mixed levels
alternate parity. If fewer than \(M\) equal steps occur with
no tie, there are at least \(5M\) mixed steps. Among the first
\(5M-1\) there are at least \(2M\) even-level trials. For a strict
margin take \(\lfloor 9M/4\rfloor\) such trials for large \(M\).
Their fair outcomes follow by successive conditioning, padding
after a tie with fresh coins. Fewer than \(M\) successes has
exponentially small probability.

Finally prescribe straight-line motion on the first \(M\) signs
of the two unrestricted walks toward \(3s'/2\) and \(v\),
respectively, and constant position thereafter through \(L\)
signs. Each walk stays within \(s/8\) of its prescribed path
with probability bounded below uniformly. Here is an elementary
justification. Divide the first \(M\) and the remaining \(L-M\)
signs separately into a sufficiently large fixed number \(J\)
of nearly equal pieces. On each, require the displacement to
match the desired increment within \(s/(64J)\), and the maximal
absolute partial sum from the piece start to be below \(s/32\).
The desired increment is \(O_D(s/J)\). For large fixed \(J\)
and then large \(s\), central binomial estimates give probability
at least \(c_D/\sqrt J\) for the endpoint condition, whereas the
maximal violation has probability at most \(2e^{-cJ}\) by the
exponential walk bound. Summing endpoint errors and bounding
within-piece fluctuations gives the stated tube. Independence
gives a positive lower bound for both walks together. The mixed
tube itself precludes a tie. Subtract the two exceptional
probabilities above without conditioning on the tubes. Both walks
then finish in their constant portions at the physical deadline.
\(\square\)

## Closing on a prescribed schedule

**Theorem (paired returns).** There are absolute \(C,F,\epsilon>0\)
and a fixed integer \(j_0\) such that, for large \(N\),
\(|H-2N|\le\sqrt N\) and \(j_0\le j\le N/36\), at least
\[
                        2^{H-36j}N^{-C}                        \tag{3}
\]
distinct residues \(0\le t_0<2^H\) give the identity
\[
 \begin{split}
 t&=t_0+2^H u,\quad m=m_0+3^N u,\quad 0\le m_0<3^N,\\
 (X_H,Y_H)&=(A(m),B(m)),\qquad p_H=r_H=N
 \end{split}                                                    \tag{4}
\]
for every integer \(u\ge0\). The words end in \(G^j\), with
\(m_0\equiv\tau\bmod 3^{18j}\). Both affine intercepts are at most
\(F\). On either arm, every nonempty suffix has slope at most
\(1-\epsilon\) and intercept at most \(F\). Thus for all sufficiently
large \(m\) these are simultaneous first arrivals from above, also
at time \(H+N\) on the ordinary map.

**Proof.** Reserve \(G^j\) and a fixed number \(L_0\) of steps
immediately before it. The main part has length
\(P=H-36j-L_0\asymp N\). Write \(d=2N-H\), so \(|d|\ll\sqrt P\).
The constants in the construction can be chosen independently of
the fixed \(L_0\) by increasing the onset in \(N\).

*Reaching bounded gaps and count errors.* Start with a both-odd
step to get \(k=2,c=-1,S=1\). Take \(s_0-2\) mixed upward steps
to get \(k=s_0\), still \(c=-1,S=1\), for a sufficiently large
fixed integer \(s_0\). Let \(R\) be the largest \(2^a s_0\)
with \(2R^2\le P\). Use the two-sign lemma at successive scales
\(s_0,2s_0,\ldots,R/2\) going up, then \(R,R/2,\ldots,2s_0\)
going down. Each block at scale \(s\) takes \(s^2\) steps, with
all spare steps assigned to the block at \(R\). This is possible
since the sum of the squares is \(5(R^2-s_0^2)/3\) and \(P<8R^2\).
Use \(v=0\) going up and \(v=d\) going down. At the changeover
\(|d|\ll R\), so a fixed \(D\) suffices everywhere.

Each block succeeds with a uniform positive conditional probability.
There are \(O(\log N)\) blocks, hence at least \(2^P N^{-C}\)
successful prefixes after absorbing fixed costs. At time \(P\)
we have
\[
       s_0\le k_P\le2s_0,\qquad |S_P-d|\le s_0,\qquad c_P<0.
\]
At every time \(i\le P\) the same construction gives
\[
              |S_i-d|+k_i\ll s_0+\sqrt{P-i}.                   \tag{5}
\]
Indeed on the rising side there remains the whole block of
length at least \(R^2\). On the falling side there remains a
block of length \((s/2)^2\) except at the last fixed scale.
The within-block bounds supply (5).

For either arm the final \(l\) steps of this prefix have odd count
\(l/2+O(s_0+\sqrt l)\) by subtracting the two count coordinates.
Their slope is bounded by
\[
             D_l=(\sqrt3/2)^l\,3^{C_1(s_0+\sqrt l)} .
\]
This sequence is summable. The intercept of any such suffix
is at most \(\frac12\sum_{l\ge0}D_l\) by transporting each additive
term through the steps after it. In particular \(c_P\) is bounded
since it equals the second intercept minus \(3^{k_P}\) times
the first plus \(2\cdot3^{r_P}/2^P\), the last term coming from
the initial offset. Thus only finitely many \((k_P,c_P)\) occur.

*Returning the two labelled arms to their original relation.*
While \(k>0\), for even negative \(c\) take two even inputs,
halving \(c\). For odd negative \(c\) take \(X\) odd and \(Y\)
even, reducing \(k\) by one and retaining negative \(c\).
At \(k=0\) write \(Y=X-b\), \(b>0\). Halve even \(b\) by an
even step. For odd \(b>1\), take \(X\) even. The new gap is one
and the offset is \(-(3b-1)/2\). Remove its factors of two by
even steps and take the mixed downward step. The new difference
at zero gap is
\[
              \frac{1+\operatorname{oddpart}((3b-1)/2)}2
                      \le (3b+1)/4<b .
\]
We reach \(Y=X-1\). This is exactly the relation after the
first three steps of \(U\). Use its remaining 13 letters to
return to \(Y=9X+2\). This portion may reverse which arm has
more odd inputs. Its validity for any \(X\) with the specified
parities follows from the affine identity for that suffix,
as the two inputs there differ by \(-1\). The entire closing
time \(l\) is bounded by a fixed constant.

*Fitting both budgets.* At \(P+l\) the two counts agree, say
at \(q\), since the ratio of the free-suffix slopes is again nine.
Let \(h=L_0-l,\ n=N-18j-q\) be the remaining budgets before
\(G^j\). The error \(h-2n=S_{P+l}-d\) is bounded independently
of \(L_0\). Choose a fixed positive integer \(a\) so large that
\(4a\) exceeds this bound. Insert \(a\) copies of \(U\) with
\(4a-(h-2n)\) extra both-odd steps in the first copy as allowed
by the lemma. This realizes the desired difference of time and
twice the count. The remaining time is even. By choosing \(L_0\)
sufficiently large it is a sum of 20's and 22's, with at least
one summand, since 10 and 11 are coprime. A 20 is \(U\) with
four insertions and a 22 is \(V\) with five insertions. For \(V\)
the relation \(Y=3X+2\) occurs after letter 15, by its last three
parities or direct substitution. To ensure an unmodified last word
before \(G^j\), reserve one unmodified \(U\) from the \(a\) copies
(take \(a\ge2\)) and put it after all these balanced words.
This gives \(X_{H-36j}\equiv2\bmod81\).

*The record at the end.* Append the prescribed \(G^j\).
There is a unique extension of the input bits for every choice
of further first-arm parities, so distinct prefixes still give
distinct residues. Their count gives (3). The suffixes through
the end of the fixed \(L_0\) steps have uniformly bounded slopes
and intercepts by (5) and the bounded extension length.
For suffixes lying in \(G^j\) the finite lemma and geometric
summation bound the intercepts, and all nonempty suffix slopes
are at most a fixed constant below one. Any earlier suffix
has its prior slope multiplied by \(\lambda^j\), and its prior
intercept contracted by the same factor. Choose \(j_0\) large
enough to give the asserted uniform bounds. If the endpoint is
larger than \(F/\epsilon\), solving the affine equation shows
that every previous value exceeds it. The additional ordinary
steps insert values \(3x+1\) which also exceed the endpoint.

Finally \(X_H\equiv2\bmod81\) and the pair relation determines
\(m_0\) at \(t_0\). Positivity gives \(m_0\ge0\). To see the upper
bound, initially \(A(t_0)<81\cdot2^H\). Induction gives
\(X_i<81\cdot2^{H-i}3^{p_i}\), using the integer slack before
each step. Hence \(m_0<3^N\). The free slopes give (4) and the
last \(j\) parameter contractions give its congruence. \(\square\)

## How many target parameters get many pairs?

**Corollary (target classes).** Under the same conditions, put
\(W'=W\lambda^j\). Among the \(3^{N-18j}\) classes modulo \(3^N\)
inside \(m\equiv\tau\bmod3^{18j}\), at least a fraction
\(N^{-C}\) each have at least \(W'/N^C\) distinct paired starts
for every sufficiently large positive representative \(m\).
All lie in
\[
           \big|t-W(m-\tau)-\tau\big|\le C W'.                 \tag{6}
\]
For \(j=j_0\) this gives the opening assertion. Increasing \(j\)
localizes the pairs further around the same center, with an
explicit restriction on the target digits.

**Proof.** Just before \(G^j\) the parameter is
\(m'=\tau+\lambda^{-j}(m-\tau)\). The earlier steps have inverse
scale \(W'\) and bounded first intercept \(b'\) by the proof above.
Thus \(81t+2=W'(81m'+2-b')\), giving (6) since \(W'\) grows
exponentially. For any one \(m_0\), the number of words is at most
\(C_2 W'\) by the length bound at \(m_0\) itself and distinctness
of \(t_0\). The average over the stated classes is at least
\[
          \frac{2^{H-36j}N^{-C}}{3^{N-18j}}=W'N^{-C}.
\]
Discard classes below half this lower average and use the upper
bound on the remainder. Each retained word lifts to every
nonnegative representative by (4). The first-arrival threshold
is absolute. \(\square\)

## Clusters of directed failures

Write \(R\) for the reach-one indicator and call \(t\) a failure
if \(R(A(t))=1,\ R(B(t))=0\). For a positive integer \(Z\), let
\(M(Z)\) be the largest number of failures in any interval of
\(Z\) consecutive nonnegative parameters.

**Corollary (local clusters).** If \(R\) is nonconstant, for all
sufficiently large \(Z\)
\[
                 \frac{Z}{(\log Z)^C}\le M(Z)
                    \ll \frac{Z}{\sqrt{\log Z}}.                \tag{7}
\]
The lower count can be realized arbitrarily far out with all the
counted failures hitting **one common failed pair** from above at
the same time and count. We use the directed separation theorem of
[Lean Assurance Lab, paper 225 v1](https://rstation.ai/problems/collatz/papers/225)
for the lower bound. The upper bound holds regardless of convergence.

**Proof.** The external input, “Directed separation”, applies to
two distinct affine branches obtained from equal-length binary
prefixes for the plus-sign map and a nonconstant invariant binary
coloring. It gives arbitrarily large positive completions with the
ordered colors \((1,0)\). We only use this qualitative consequence.
The reach-one indicator is exactly invariant, including at 1.
The paper uses its two slope directions to control variations of
dyadic siblings under sparse directed disagreement, then invokes
the positive lower density of both colors. We take the written
theorem as input, including that density dependency.

For any \(0\le m_0<3^N\), the functions of \(u\)
\[
         A(m_0)+3^{N+4}u,\qquad B(m_0)+3^{N+6}u
\]
are such distinct branches. Indeed, for \(0<v<3^a,\ 3\nmid v\),
invert \(a\) odd departures starting at \(v\), choosing \(e\)
at each step so \(2^e v\equiv4\) or \(7\bmod9\) for the current
value. Some \(1\le e\le6\) works, and the next value
\((2^e v-1)/3\) is again a positive unit. With total \(l\) the
resulting prefix \(p\) satisfies \(0<p<2^l v_{\rm initial}/3^a<2^l\)
and \(T^l(p+2^l u)=v_{\rm initial}+3^a u\).
Prepend even steps by multiplying the shorter prefix by the
appropriate power of two. This equalizes the lengths. The two
intercepts are units and strictly below their respective slopes.
Thus for **each fixed** \(N,m_0\) the class has arbitrarily
large failed representatives, under the hypothesis.

Take \(j=j_0,\ H=2N\) and a qualifying target class in the
preceding corollary. Choose a sufficiently large failed
representative \(m\). All its paired starts are failures by
invariance. Equation (6) puts them in an interval of length
at most \(C_3(4/3)^N\). Choose \(N\) maximal with this bound
at most \(Z-1\). Then \(W\asymp Z\), giving the lower estimate
after enlarging the exponent.

For the upper bound put \(x=8A(t)=648t+16\). Three shortcuts
from \(x,x+1\) give \(A(t),B(t)\) respectively. At a failure the
adjacent pair cannot fuse. For \(l=\lfloor\log_2 Z\rfloor\ge3\),
the [block tail proposition](COLLATZ_VARIATIONS.md) bounds the
fraction of residues modulo \(2^l\) failing counted fusion by
\(O(1/\sqrt l)\). Restriction to \(x\equiv0\bmod8\) costs at
most a factor eight. The progression traverses these residues
once every \(2^{l-3}\) parameters. Cover the interval by complete
periods of total length at most \(2Z\). This proves (7).
\(\square\)

A uniform power saving for \(M(Z)\) even along an unbounded
sequence would therefore suffice for convergence. The location
of the lower-bound clusters is uncontrolled. The comparison
exponent in paper 225 can depend on the entire chosen class.
In particular one cannot place these clusters at polynomial
distance from a least failure by this argument. The width
limitation pointed out in paper 348 also remains.

For a prescribed \(m\) the remaining question is control of the
multiplicity at its particular depth-\(N\) residue. The last
\(j\) words already require \(m\equiv\tau\bmod 3^{18j}\).
In fact no fixed nonnegative \(m\) allows this for unbounded
\(j\), since the numerator of \(m-\tau\) is a nonzero integer.
The two-walk estimate counts binary prefixes before this ternary
selection. It provides no assertion of independence from the
output digits.

## Exact checks

Run `python3 research/arithmetic/verify_collatz_paired_returns.py`
from the repository root. The checker enumerates all \(131070\)
parameter residues over times 1 through 16. The only simultaneous
equal-count return to the parameter form there is the \(U\) row.
It also tests the three base words, their suffix conditions for
\(G\), 62 padded examples, three concatenations and 12,303 closing
transitions. The unrestricted proof uses the finite identities
and the estimates above. The enumeration does not certify the
probabilistic argument. No priority or external review is claimed.
