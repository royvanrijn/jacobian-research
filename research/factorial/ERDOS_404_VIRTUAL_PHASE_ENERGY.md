# Virtual weights and exceptional Fourier phases for Erdős #404

The [dense-fibre note](ERDOS_404_DENSE_PRIMARY_FIBRES.md) gives
target-conditioned Fourier lifting criteria. Its growing-shell
estimate controls a fraction of the characters. Here the
quantity being bounded is the **absolute** primitive mass
\(\sum_{p\nmid a}\Phi(a)\) at a specified conductor \(Q=p^\ell\),
where
\[
  \Phi(a)=\prod_j\cos^2(\pi a w_j/Q),\qquad
  E(a)=\sum_j\sin^2(\pi a w_j/Q).
\]
Thus \(\Phi(a)\le e^{-E(a)}\). A virtual weight is an integer
linear combination of physical weights used to bound these
phases. It need not occur as an independent binary mask choice.

## Phase-energy transfer

**Proposition (Layer separation and overlap-safe virtual energy).**
For one valuation layer with units \(u_j\) modulo \(p\),
fix the earlier frequency digits and let the next digit \(d\)
vary in \(\mathbb F_p\). Write
\[
 E(d)=\sum_j\sin^2(\theta_j+\pi d u_j/p),\qquad
 \Delta(c)=\sum_j(1-|\cos(\pi c u_j/p)|).
\]
If \(d_0\) minimizes \(E(d)\) and \(m=E(d_0)\), then
\[
 E(d_0+c)\ge \max(m,\Delta(c)-m).
\]
Indeed \(\sin^2 x+\sin^2(x+y)\ge1-|\cos y|\).
In particular, at most one digit has energy strictly
below \(\Delta/2\), where \(\Delta=\min_{c\ne0}\Delta(c)\).
For \(\lambda>0\) the sum of \(e^{-\lambda E(d)}\) is at most
\[
 \max\{1+(p-1)e^{-\lambda\Delta},\,p e^{-\lambda\Delta/2}\}.
\]
For \(m\le\Delta/2\) maximize the convex expression
\(e^{-\lambda m}+(p-1)e^{-\lambda(\Delta-m)}\) over that
interval. For \(m\ge\Delta/2\) use the second bound.
The full profile gives the sharper majorant
\[
  \sup_{m\ge V}\left[
    e^{-\lambda m}+\sum_{c\ne0}e^{-\lambda\max(m,\Delta(c)-m)}
  \right]
\]
when \(V\) is a lower bound for every digit energy.
Only \(V\) and the breakpoints \(\Delta(c)/2\) above \(V\)
need to be tested. The expression is convex between
breakpoints and decreases after the last breakpoint.
One can also split the exponent using \(E(d)\ge V\), giving
\(e^{-\lambda V/2}\) times the unconditioned bound at
\(\lambda/2\). The rational lower profile is
\(\Delta(c)\ge2\sum_j\|cu_j/p\|^2\), by the concavity
bound for \(\sin(\pi x/2)\) for \(0\le x\le1/2\).

For a row \(C=(c_j)\) and \(v=\sum_j c_jw_j\) one has
\[
 |\sin(\pi a v/Q)|\le \sum_j |c_j|\,|\sin(\pi a w_j/Q)|.
\]
This follows by repeated sine addition and includes
arbitrary integer coefficients. In particular
\(E(a)\ge \sin^2(\pi a v/Q)/\|C\|_2^2\).
Disjoint rows can be summed. Overlap is permitted if
nonnegative row weights \(\omega_i\) satisfy
\(\sum_i\omega_i\|C_i\|_1|c_{ij}|\le1\) for each site \(j\):
weighted Cauchy–Schwarz then bounds
\(\sum_i\omega_i\sin^2(\pi a v_i/Q)\) by \(E(a)\).
The centered-distance version for a matrix \(A\) is
\(\sum_i\|a(Aw)_i/Q\|^2\le
\|A\|_{\rm op}^2\sum_j\|a w_j/Q\|^2\).
Take centered representatives before applying \(A\).
Distance to the nearest integer can only decrease.

A promoted row has valuation above the source layer,
so its energy is fixed before the source digit is
exposed and can be used as \(V\). In a binary forest
with disjoint source sets for siblings, a merged row
\(c_1 C_1+c_2 C_2\) has squared norm
\(c_1^2\|C_1\|_2^2+c_2^2\|C_2\|_2^2\).
Use the maximum of its own available bound and the
sum of the two children's bounds. This charges no
physical energy twice. A collection of virtual
weights all divisible by \(p^e\) only sees the
frequency modulo \(p^{\ell-e}\), so using that
collection alone on a primitive shell still incurs
the exact multiplicity \(p^e\).

**Proposition (Exact digit transfer by grouping promoted mask differences).**
For a layer with \(n\) physical sites, summing its
squared Fourier factor over one digit gives at most
\(p C_{\mathrm{layer}}(1)\), where the collision
probability is that of its unit residues modulo \(p\).
Expand each cosine square into modes \(0,\pm1\),
with weights \(1/2,1/4,1/4\). Summation over the
digit keeps exactly the signed patterns of total
slope zero, and taking absolute values makes their
contributions equal to the zero-intercept sum.
Thus this upper bound retains the exact one-digit
collision profile even at nonzero intercepts.

Suppose a block of \(s\) sites has a signed row
with coefficients in \(\{\pm1\}\) and zero unit sum
modulo \(p\), so its virtual value \(v\) is promoted.
In the slope-zero coefficient, group the zero
pattern with the two orientations of that row.
Their complex sum is nonnegative real, with deficit
\(4\cdot4^{-s}\sin^2(\pi a v/Q)\) from the sum of
their absolute weights. All other coefficients
are at most their zero-intercept values in absolute
value. Hence for disjoint blocks the digit sum is
bounded by \(p\) times the zero coefficient of the
convolution of the corresponding signed-digit laws,
each reduced at its zero coefficient by its own
deficit. The reduced coefficients remain
nonnegative. The exact replay computes this bound
by inclusion–exclusion with collision counts of
the remaining sites and outward integer rounding.

For disjoint equal- or opposite-unit pairs there
is a direct multiplicative form. Reorient the two
slopes to the same unit \(u\). Put
\(s=|\cos(\pi a v/Q)|\) and \(d_0=(1-s)/2\).
The absolute slope coefficients of the pair are
those of \((\cos^2(\pi u d/p)-d_0)^2\):
\(3/8-(1-s^2)/4,\ s/4,\ 1/16\) at modes
\(0,\pm u,\pm 2u\), respectively.
The envelope is pointwise nonnegative and has
nonnegative coefficients. Replace the pair
envelopes one at a time in the zero-intercept
product. The remaining convolution has its
maximum coefficient at zero by orthogonality and
pointwise nonnegativity. The loss at zero is at
least \((1-s^2)/4\) times that coefficient, which
is at least the previous entire zero coefficient
since the old pair's coefficients sum to one.
Consequently
\[
          T(a)\le p C_{\mathrm{layer}}(1)
                          \prod_{\rm pairs}(1-\sin^2(\pi a v/Q)/4).
\]
One can average the resulting exponential bounds
geometrically over matchings to use overlapping
candidate pairs with their marginal matching weights.

Alternatively, let \(\alpha_c\) be the sum of
the complex mask weights \(2^{-n}\) in slope bucket
\(c\). Each mask phase here is evaluated at the
earlier frequency prefix. Then the digit sum is
\(p\sum_c|\alpha_c|^2\). If bucket \(c\) has
\(m_c\) masks,
\[
 |\alpha_c|^2=\frac{m_c^2-4\sum_{\{I,J\}\text{ in }c}
                 \sin^2(\pi a(w_I-w_J)/Q)}{4^n}.
\]
Dropping any of these unordered pair terms gives
an upper bound. These pairs can overlap physically
and even share masks, since the identity counts
pairs rather than independent choices. Pairing
disjoint entries within a bucket also gives
\[
 |\alpha_c|\le 2^{-n}
               \left(m_c-\sum_{\rm matched\ pairs}\sin^2(\pi a(w_I-w_J)/Q)\right)
\]
by the triangle inequality and
\(2(1-|\cos x|)\ge\sin^2 x\).
In both bounds the differences in the bucket have
higher valuation. The computation compares these
bounds with the short signed-row convolution at
the same prefix.

## Virtual valuations for genuine factorial weights

**Proposition (Small integer rows miss the intermediate valuation band).**
Fix \(p\), use \(W=O(r)\) with \(W\le p^r\) and
\(D=J_p(W-1)\le r\), and take \(N\ge W\) divisible
by \(p^r\). Consider a nonzero integer row \(C\)
with \(\|C\|_1=H\) and specialized weights \(F_j(N)\).
For every \(\epsilon>0\), if
\[
           H\le (1-\epsilon)\frac{\log r}{\log\log r},
\]
then a virtual value of valuation at least \(D\)
either has valuation \(D+o(r)\) or has valuation
at least \(D+r-o(r)\), uniformly in \(N\).
In particular no such row, even with arbitrary
spacing, reaches a fixed interior fraction of the
band from \(D\) to \(D+r\).

Let \(d\) be the earliest support site's distance
from \(N-1\). Its weight has valuation \(D-J_p(d)\).
At zero,
\(F_j(0)=(-1)^j(W-1)!/(W-1-j)!\).
If a prefix of the row vanishes at zero and \(d>0\),
divide by \((W-1)!\) and multiply by \(d!\).
Every term after the first is divisible by \(d\).
Thus \(d\) divides the first coefficient and
\(d\le H-1\) for any cancellation. If the full
constant vanishes, factor out the earliest weight.
The remaining integer polynomial is divisible by
\(N\), so the genuine valuation is at least
\(D+r-J_p(H-1)\). This branch may give identically
zero phase, for example when \(H\le p\).

For the other branch assume \(d\ge H\), since a
smaller \(d\) already gives a short tail. No prefix
vanishes at zero. Let \(0=l_1<\cdots<l_k\) be the
relative support positions after the first.
Factor the earliest weight from each partial sum.
The normalized integer specialization of the
\(i\)-th prefix has magnitude at most \(H d^{l_i}\).
The actual prefix sum is divisible by the next
site's weight valuation, since the total and all
remaining terms have at least that valuation.
The normalized congruence transfers to zero:
its required precision is at most \(D\le r\).
The increase of the factorial valuation through
\(l_{i+1}\) factors is at least
\(\lfloor l_{i+1}/p\rfloor\). It follows that
\[
 l_{i+1}+1\le A(l_i+1),\qquad A=p(2+\log_p H+\log_p d).
\]
The full row's normalized congruence at precision
\(J_p(d)\) gives \(d\le A(l_k+1)\) by the same
estimate. Hence \(d\le A^k\le A^H\).
Here \(A=O_p(\log r)\) and
\(d\le r^{1-\epsilon+o(1)}\).
The full nonzero specialization has valuation at most
\(\log_p H+d\log_p(\max(d,1))=o(r)\) after normalization,
so that valuation transfers exactly to the actual sum.
This gives the first branch. If \(H\le p\), a nonzero
virtual weight modulo \(p^{D+r}\) necessarily lies
in the first branch. The gap concerns its valuation.
It leaves joint phase constraints on older digits open.

Small rows still give concrete promotions. At an
interior carry \(B\) of valuation \(a\), set \(x=B-1\)
and use the weight \(w\) for \((B-2)!\).
The sums \(w(1+x+x(x+1))=w B^2\) and
\(w(1+x+x(x+1)(x+2))=w B^3\)
gain exactly \(2a\) and \(3a\) in valuation.
At \(p=257\) the final interior carry \(B=N-p\)
gives valuations \(D+1,D+2\) if its four sites
are available. On a shell \(\ell>D+3\) the two
virtual weights then constrain two successive
digits. Conditional on the earlier digits, the
event that all four source phases are within
\(\eta\) of integers has fraction at most
\(((\lfloor6p\eta\rfloor+1)/p)^2\).
Each promoted phase must be within \(3\eta\) and
its next digit moves through a translated \(p\)-point
grid. For \(\eta=1/200\) the factor is \((8/257)^2\).
At earlier interior carries \(B=N-t\), the cubic
excess is at most \(3a-J_p(t+1)\); for \(p=257\) it
never exceeds two. These fixed short rows therefore
supply only a bounded extension of the exposed digits.

**Proposition (Factorial-radix phase comparison on higher shells).**
At \(N\) divisible by \(p^r\), take the last \(L\)
physical sites, with \((L-1)!\ge p^r\), within the
window. Write \(e_0=D-J_p(L-1)\) for their first
valuation. For every primitive character modulo
\(p^\ell\), \(e_0<\ell\le D+r\), put
\(b=\max(0,\ell-e_0-r)\). The product over those
physical sites satisfies
\[
                  \Phi(a)\le \exp\bigl(-3/(p^{2b}L^2)\bigr).
\]
The same bound holds for any larger product including
them. The final consecutive sites must all be available
to the product being estimated.

For the proof divide these weights by the earliest
weight \(w_0\). The ratios modulo \(p^r\) are
\((-1)^j A_j\), \(A_j=(L-1)!/(L-1-j)!\),
by the factorial recurrence evaluated at zero.
Choose auxiliary independent digits \(U_j\) uniformly
from \(0\) through \(L-2-j\), \(0\le j\le L-2\).
The ratio \(A_{j+1}/A_j=L-1-j\) shows that
\(\sum_j A_j U_j\) is uniform on the interval of
length \((L-1)!\) beginning at zero. Use virtual
coefficients \((-1)^j p^b U_j\) on the physical
weights. At a primitive frequency the resulting
oscillation is that of this short interval modulo
\(p^\kappa\), with \(\kappa=\ell-e_0-b\in[1,r]\)
and a unit numerator. The geometric series bounds
its characteristic magnitude above by
\(p^\kappa/(2(L-1)!)\le1/2\).

Let \(\theta_j\) be the centered physical phases.
Centering \(\sum_j(-1)^j p^b U_j\theta_j\) changes
only a common phase factor. Its real transform is
at least one minus \(2\pi^2\) times the variance.
The variance is at most
\(p^{2b}L^2\sum_j\theta_j^2/12\) by independence,
and the absolute transform is at most \(1/2\).
Thus \(\sum_j\theta_j^2\ge3/(\pi^2p^{2b}L^2)\).
Use \(\cos^2(\pi\theta)\le e^{-\pi^2\theta^2}\).
These auxiliary digits are used only for the phase
comparison. All physical choices remain binary.

For the minimal \(L\), Stirling gives
\(L\sim r\log p/\log r\). The first
\(r-J_p(L-1)\) higher shells have \(b=0\); the last
\(O_p(r/\log r)\) have \(b\le J_p(L-1)\).
This is a pointwise bound on a growing range of
actual factorial conductors. The exponent is too
small to sum the shell, so stronger aggregation
or a bound on the weighted exceptional frequencies
is still needed.

## Exact phase-energy experiments

**Proposition (Uniform order-\(257^2\) virtual-pair bound in one ordinary layer).**
Use the 248 nonanchor offsets of an ordinary layer at
\(p=257\). Pair their units in each same-or-opposite
residue class, taking consecutive available offsets.
There are 94 disjoint pairs. After normalizing by
the first weight, every layer starting at a multiple
of \(p\) has weights
\(\prod_{i=1}^j(i-kp)\bmod p^2\) for one \(k\bmod p\).
The
[exact checker](verify_erdos404_pair_alias_layer_257.py)
computes \(p C_{\mathrm{layer}}(1)\) by subset-sum
convolution, then applies the multiplicative signed-pair
bound at each nonzero low digit. For a promoted pair
of unit \(v/p\bmod p\), use
\(\sin^2(\pi av/p^2)/4\ge\|a(v/p)/p\|^2\).
The integer bounds use
\(e^{-x}\le(1+x/1024)^{-1024}\)
with upward rounding throughout. For all 257 actual
starting classes the resulting absolute primitive
mass is below \(1/5\). The largest computed bound
rounds to \(0.161838312\) at \(k=234\).
This concerns one full nonanchor layer.

**Proposition (Exact separation and promotion profiles at prime 257).**
The
[phase-energy checker](verify_erdos404_virtual_phase_energy.cpp)
reproduces the ten rational \(\Delta\) numerators
\[
 159984,\ 180630,\ 156486,\ 174356,\ 160162,\ 157790,\
 90252,\ 153968,\ 152622,\ 172040
\]
over denominator \(66049\) for the alternating split.
In a fixed seeded search of 20,000 swaps preserving
reservoir sizes, lexicographically improving the sorted
list of these numerators raises the minimum from
\(90252\) to \(197090\). The largest measured
\(p C(2)/C(1)\) changes from about \(1.00329\) to
\(1.00554\), using actual negative-specialized weights
modulo \(p^2\). The optimized split is a separation
experiment and does not optimize the collision ratio.

On all 248 free offsets there are 240 eligible
same/opposite-unit pairs. Write the layer start as
\(pk\). For offsets \(i<j\) in such a pair, divide
out the earlier weight and put
\[
           P(k)=\prod_{m=i+1}^j(pk+m)-\sigma,
                   \qquad \sigma\in\{1,-1\}.
\]
Here \(\sigma\) is the product residue modulo \(p\).
The quotient \(P/p\) is an integer polynomial.
Modulo \(p\) its derivative is
\(\sigma\sum_{m=i+1}^j m^{-1}\).
In 235 cases this derivative is nonzero, giving
one simple root modulo \(p\) and a unique lifted
class modulo \(p^{a-1}\) for each promotion of
size at least \(a\). The other five have constant
nonzero quotient modulo \(p\), so always promote
exactly one digit. The numbers of layer classes
modulo \(p\) having \(0,1,2,3,4\) pairs promoting
at least twice are \(109,77,56,14,1\), respectively.
Thus even an adaptive split of the free offsets
has no first-round pair with gain two in 109
of the 257 layer classes.

**Proposition (Certified virtual-energy screening of finite exceptional shells).**
The
[phase table driver](verify_erdos404_virtual_phase_energy.py)
encloses \(\sin^2(\pi x)\) at a rational grid of
spacing \(2^{-15}\), using the certified
[primitive-root construction](erdos404_certified_cyclic_fourier.py).
Monotonicity on \([0,1/2]\) encloses each measured
phase. The checker exposes the numerator's digits
from low to high. It evaluates a physical layer
when that layer's final digit is known. Before then
it can charge a virtual phase from any promoted row
whose phase is determined. A forest of disjoint
pairings within each layer is chosen with coefficient
bounds six or eight in the displayed runs, and
recursive rows use squared coefficient norms at
most 4096. Each node uses the maximum of its row
and its disjoint children. Strict energy
exclusion prunes a whole subtree. Bounds on the
remaining exceptional counts and masses use outward
integer rounding on every branch.

The full primitive-shell mass is computed independently
by exact subset-sum counts and Parseval:
\[
   \sum_{p\nmid a}\Phi(a)=Q C(\ell)-(Q/p)C(\ell-1).
\]
The three experiments keep the same site layout and
compare valuation-only weights \(p^{e_j}\), truncations
at \(Q/p\) which keep the valuations and all lower
conductors, and the original factorial weights.
If a weight has only one visible unit digit it is
retained in the truncated model. The two truncated
and full models in each test agree below the last
conductor. The tables display rounded values of
the exact counts or certified intervals.

| Prime and window | Tested conductor | Valuation-only mass | Truncated mass | Full factorial mass |
|---|---:|---:|---:|---:|
| 257, 514 sites, \(N=257^2\), group 6 of 10 | \(257^3\) | \(213144.27651\) | \(40.491649369\) | \(2.555019153\times10^{-9}\) |
| 41, 123 sites, \(N=41^3\), group 3 of 4 | \(41^4\) | \(20878.890197\) | \(7.6691897251\) | \(0.2099681388\) |
| Same prime 41 window and group | \(41^5\) | \(856034.49809\) | \(14.357531129\) | \(6.6903010894\) |

At 257 and energy cutoff 5, truncation leaves 126
exceptional primitive frequencies and mass in
\([40.42785,40.45614]\); the exact weights leave
none. At prime 41 and cutoff 4, the deeper full
shell has between 68 and 70 exceptional frequencies,
of mass at most \(0.317922\). The deeper truncated
shell has 218 such frequencies and mass above 8.23.
For this full shell the raw tree visits 829,287
nodes; the recursive virtual tree visits 507,683
and retains the same final exceptional interval.

The last-digit upper bound at \(41^4\) drops from
\(1.149309\) with zero-intercept transfer to less
than \(0.934457\) with two disjoint short rows.
Allowing overlapping physical differences from up to
twice the mask count in the same-slope catalogue
reduces the bound below \(0.445292\).
Refining just the 64 heaviest conjugate prefixes
gives \(0.294773\) as an upper bound.
At \(41^5\) the catalogue bound still exceeds one.
At 257 the improved separation assignment actually
increases the true mass of the tested group on the
final shell from about \(2.56\times10^{-9}\) to
\(4.80\times10^{-9}\). Separation and mass are
distinct measurements.

Use GCC 13.3.0 and CPython 3.12.3 from the
repository root. Group numbering starts at zero.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_virtual_phase_energy.cpp \
  -o .scratch/verify_erdos404_virtual_phase_energy
src=research/factorial
python3 "$src/verify_erdos404_pair_alias_layer_257.py"
python3 "$src/verify_erdos404_virtual_phase_energy.py" layout 20000
python3 "$src/verify_erdos404_virtual_phase_energy.py" scan 257 2 2 3 1 10 6 5 8 0
python3 "$src/verify_erdos404_virtual_phase_energy.py" scan 41 3 3 4 1 4 3 4 6 0
python3 "$src/verify_erdos404_virtual_phase_energy.py" scan 41 3 3 5 1 4 3 4 6 0
python3 "$src/verify_erdos404_virtual_phase_energy.py" scan 257 2 2 3 1 10 6 5 8 20000
~~~

These finite comparisons isolate an effect of the
actual factorial digits on absolute mass. Bounded
rows alone cannot populate the long intermediate
valuation band. A uniform estimate at growing
precision must control the combined phase constraints
or attain useful losses from larger rows and mask
catalogues.

## Cross-layer phase alignment

**Proposition (Large primitive mass with exact short-block ratios).**
Fix \(p\) and windows of width \(W=\Theta(r)\), with \(D=J_p(W-1)\) and
\(F=D+r\). Partition the sites into consecutive blocks of length at most
\(L\), where \(L(\log(L+2))^2=o(r)\). Put
\[
 h=\lceil\log_p(64W^{L+1})\rceil,\qquad J=F-h.
\]
There are integer polynomial surrogate weights with the following
properties.

- At every boundary \(N\ge W\) divisible by \(p^r\) they agree with the
  factorial weights modulo \(p^J\) and retain the first \(r-1\) digits
  of every normalized unit.
- The factorial recurrence holds identically inside every block.
  At each boundary, the entire labeled phase distribution of each
  block on every primitive shell through \(p^F\) is unchanged.
- At the allowed boundary \(N=p^F\), at least
  \(W-\lfloor W/p\rfloor\) primitive numerators at conductor \(p^F\)
  have squared Fourier product greater than \(0.99\), even with all
  sites in the product.

Write \(F_j(X)=\prod_{i=1}^j(X-W+i)\), \(0\le j<W\), and
\(e_j=J_p(W-1)-J_p(W-1-j)\).
Choose a union of terminal blocks of length between \(T\) and \(T+L\),
where \(T=O_p(L\log(L+2)+\log W)\) is large enough that
\[
             d^{L-1}p^{-d/p}\le \frac{1}{64W^2}\qquad(d\ge T).
\]
Such a choice follows by bounding \((L-1)\log d\) above by
\(d\log p/(2p)\) for \(d\ge C_p L\log(L+2)\).
Leave the terminal blocks unchanged. Pick a unit \(\alpha\) modulo
\(p^F\) that inverts the unit part of the first unchanged specialized
weight \(F_s(0)\). For each earlier block starting at \(s'\), put
\(c=\max(J,e_{s'}+r-1)\) and let \(S\) be the least signed residue of
\(\alpha F_{s'}(0)\) modulo \(p^c\).
Choose an integer \(t\equiv \alpha^{-1}S-F_{s'}(0)\pmod{p^F}\).
In this block set
\[
 \widetilde F_j(X)=(F_{s'}(X)+t)
                        \prod_{i=s'+1}^j(X-W+i).
\]
Since \(p^c\mid t\) and the valuations of the factors at \(N\) equal
those at zero, the weight change at \(j\) is divisible by both
\(p^J\) and \(p^{e_j+r-1}\). At any such \(N\), the entire block has a
common unit multiplier modulo \(p^{F-e_{s'}}\), congruent to one
modulo \(p^{c-e_{s'}}\), relative to the genuine weights. Multiplying
the character numerator by that unit permutes primitive characters.
The labeled block phase law stays unchanged even with the numerator
fixed modulo \(p^b\) for \(b\le c-e_{s'}\).

At \(N=p^F\), evaluate the integer polynomials at zero modulo \(p^F\).
After scaling by \(\alpha\), an unchanged terminal weight has a
representative of height at most \(p^{e_s}(T+L)^{T+L}\).
Its height divided by \(p^F\) is \(o(W^{-2})\), since \(e_s\le D\)
and \((T+L)\log(T+L)=o(r)\).
In an earlier block starting at distance \(d=W-1-s'\) from the
terminal site, the scaled representative is \(S\) times at most
\(L-1\) factors of magnitude at most \(d\). Its height divided by
\(p^F\) is at most
\[
 \tfrac12 W^{L-1}p^{-h}
       +\tfrac12 d^{L-1}p^{-1-J_p(d)}
 \le \frac{1}{64W^2}.
\]
The first term uses the definition of \(h\) and the second uses
\(J_p(d)\ge d/p-1\) and the choice of \(T\).
For a primitive numerator \(a=m\alpha\bmod p^F\) with \(1\le m\le W\),
all centered phases have magnitude at most \(1/(64W)\).
The squared product is at least
\(1-W\pi^2/(64W)^2>0.99\), by the sine bound and the product
inequality for factors in \([0,1]\).

The scaled subset sums also lie in an integer interval of length
at most \(p^F/(64W)\), since this length bounds the total absolute
height. For any lower class modulo \(p^n\), the corresponding
upper support has size at most
\(1+\lfloor p^{F-n}/(64W)\rfloor\). Multiplication by the unit
\(\alpha\) permutes lower classes and preserves their support sizes.
Thus the same data allow failure of support coverage.

Equal-sized consecutive blocks can preserve \(W-O(W/L)\) exact
recurrence edges, every short-block marginal spectrum at full
conductor, and every global shell below the final \(O(L\log W)\)
digits. These data allow unbounded absolute primitive mass.
Preserving the labeled joint phase law at each adjacent pair
forces global agreement of the squared product up to a frequency
permutation. To see this, condition the first cosine square in
a pair on its primitive maximum. If its weight has valuation
\(e<F\), its normalized phase numerator is then
\(\pm1\bmod p^{F-e}\). The second cosine square determines the
successive weight ratio modulo \(p^{F-e}\) up to sign. Reassign
site signs successively to align these ratios. A unit scaling
the first weight then scales every later weight by the same ratio
modulo \(p^F\), by induction on the recurrence. Site signs leave
the squared Fourier factors invariant.

The countermodel can also preserve overlapping finite moment
tests. Consider all intervals of at most \(k\) sites and mixed
moments with power at most \(m\) at each site. Require
\(mkW^{k-1}<p^{r-h-b}\), where the frequency numerator is fixed
to a primitive prefix of \(b\ge1\) digits. Increase the genuine tail
to length at least \(m+k+2\), subject to
\((T+L)\log(T+L)\le(1-\epsilon)r\log p\) for a fixed
\(\epsilon>0\). This weaker bound still makes its scaled height
\(o(W^{-2})\). Below or at conductor \(p^J\), the weights
coincide. On a shell \(p^\ell\) above it, an interval crossing
a changed cut has specialized cofactors of magnitude at least
\(m+2\). The nonzero modes of the moment expansion are signed
integer combinations with coefficients of magnitude at most
\(m\). On dividing by its first weight, the last nonzero term
dominates all earlier terms and the specialization has magnitude
at most \(mkW^{k-1}\), by the argument in the
[conditional moment estimate](#exponential-bound-for-low-energy-characters-on-short-blocks).
After restoring that first weight of valuation \(e\le D\),
the combination has valuation below \(J-b<\ell-b\).
The surrogate agrees modulo \(p^J\), so averaging over the
unfixed frequency digits kills the same nonzero modes in both
models. Intervals wholly within a block or the genuine tail
have the full conditional phase law, for \(b\le r-1\).
For fixed \(L\) one may take both \(k\) and \(m\) proportional
to \(r/\log r\), with sufficiently small constants, and \(b\)
a positive fixed fraction of \(r\). Thus even overlapping
tests of these lengths and moment orders at full conductor
leave the absolute mass obstruction.

The first distinguishing order can be located for a single
changed edge at the affine-zero boundary. Divide out the earlier
weight of valuation \(e\), so the genuine ratio modulo
\(p^{F-e}\) is \(-d\) with \(1\le d<W\), and the surrogate
ratio \(c'\) agrees modulo \(p^{J-e}>2d\). Rescale the primitive
numerator by the earlier unit in each model. In the mixed moment
with powers \(a\) and \(1\) of the two squared cosine factors, the
frequencies have the form \(n+c's\) with \(|n|\le a\) and
\(s=0,\pm1\). For \(a<d\), any nonzero mode has a nonzero
representative \(n-ds\) modulo \(p^{J-e}\), so it averages to zero
even on the primitive shell. At \(a=d\) the two modes
\((n,s)=(d,1),(-d,-1)\) average to one in the genuine model.
If the ratio has changed modulo \(p^{F-e}\), their primitive
means in the surrogate are either zero or \(-1/(p-1)\) by
subtraction of the nonprimitive characters. Their coefficients
are \(4^{-(d+1)}\) each. Thus this first distinguishing mixed
moment detects the exact edge, with a difference of order
\(4^{-d}\) when the multiplier is large.

An [exact large-conductor replay](verify_erdos404_block_phase_counterexample.py)
uses \(p=257\), \(r=5000\), \(W=4010\), \(D=15\), and blocks of
length four. It retains all weights through \(257^{5006}\), the
first \(r-1\) unit digits, and 3607 of the 4009 exact recurrence
edges. On the 3995 primitive frequencies \(m\alpha\), \(1\le m\le W\),
the surrogate total mass is at least \(3995(1-90/128^2)\).
The integer height check bounds the sum of absolute centered
phases by \(3/128\) at each such frequency. For the genuine weights,
checking only the first 512 sites gives at least 215 phases at
distance at least \(1/4\) from an integer for each of the same
frequencies. Their genuine mass is therefore at most
\(3995\cdot 2^{-215}\). The comparison is on this explicit subset
of the shell, whose full order is \(257^{5015}\). Run
\(\texttt{python3 research/factorial/verify_erdos404_block_phase_counterexample.py}\)
from the repository root with CPython 3.12.3.

**Proposition (Exact effect of relative rotations at \(257^3\)).**
For \(W=514\) and \(N=257^2u\), consider the ten alternating
reservoirs with the nine ordinary anchors excluded per layer.
For each reservoir and \(u=0,1\), multiply the later layer by a
unit \(v\bmod 257^2\), keeping the earlier layer fixed.
The [exact replay](verify_erdos404_cross_layer_rotations.cpp)
bounds the primitive shell mass below \(1/40000\) for all 65,792
rotations in each of the 20 cases. The narrower set \(v\equiv1\bmod
257\) preserves the full weights modulo \(257^2\) and gives mass
below \(1/900000\) in each case.

For the replay let \(A(x)\) count early ordered mask pairs with
difference \(p x\bmod p^3\), and let \(B(y)\) count late ordered
pairs with difference \(p y\bmod p^3\).
If \(A_0,B_0\) are the folds of these arrays to \(p\), the primitive
mass at rotation \(v\) is
\[
 4^{-n}\left(p^3\sum_{y\bmod p^2} A(-vy)B(y)
             -p^2\sum_{y\bmod p}A_0(-vy)B_0(y)\right).
\]
The arrays are symmetric. On each nonzero valuation class write
the unit as a power of a generator; rotating then becomes cyclic
correlation in the exponent. The checker uses packed integer
multiplication to obtain every coefficient and also evaluates the
original expression directly at every rotation congruent to one
modulo \(p\) and at additional spaced exponents.
The recurrence uses \(N-W+j\) at offset \(j\), with no truncation
of the factorial ratios.

Selected exact results, rounded for display, for the rotations
that preserve the lower conductor are as follows. Rank counts
rotations with strictly smaller mass, out of 257.

| Group (zero-based), \(u=1\) | Genuine mass | Median rotated mass | Maximum rotated mass | Genuine rank |
|---:|---:|---:|---:|---:|
| 3 | \(2.78463\cdot10^{-9}\) | \(7.79067\cdot10^{-9}\) | \(9.11189\cdot10^{-8}\) | 1 |
| 6 | \(2.55502\cdot10^{-9}\) | \(4.59497\cdot10^{-9}\) | \(1.65390\cdot10^{-7}\) | 25 |
| 8 | \(2.35640\cdot10^{-7}\) | \(2.50414\cdot10^{-8}\) | \(2.56819\cdot10^{-7}\) | 255 |

For group 6, the earlier sitewise truncation at \(p^2\) gives mass
above 40 even though every ratio-preserving rotation here gives
mass below \(1.7\cdot10^{-7}\) in the same lower conductor class.
The genuine alignment varies from near the minimum to near the
maximum as the reservoir changes. This finite comparison separates
the effect of changing local factorial ratios from rotating
intact layers. The large-conductor countermodel above allows a
joint alignment with much greater primitive mass.

Replay with GCC 13.3.0 and GMP from the repository root.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_cross_layer_rotations.cpp \
  -lgmpxx -lgmp -o .scratch/verify_erdos404_cross_layer_rotations
for u in 0 1; do
  for group in {0..9}; do
    .scratch/verify_erdos404_cross_layer_rotations "$group" "$u" || exit
  done
done
~~~

**Proposition (Joint top-digit rotations of three factorial layers at 41).**
Take the width-\(123\) window at \(N=41^3u\), \(u=0,1\),
and the four alternating reservoirs with the six ordinary
anchors excluded in each layer. At conductor \(Q=41^\ell\),
\(\ell=4,5\), keep the earliest layer fixed. Independently
multiply the other two layers, of valuations 1 and 2, by
\(1+41^{\ell-2}s\) and \(1+41^{\ell-3}t\), respectively.
Every choice preserves all weights modulo \(Q/41\) and
preserves the full factorial ratios inside each layer.

The [integer replay](verify_erdos404_three_layer_rotations.cpp)
counts signed mask differences with weights \(1,2,1\)
at signs \(-1,0,1\). Condition the three layer differences
on summing to zero modulo \(Q/41\), and tabulate the top
digit of this sum together with the unit-coordinate
residues \(y,z\bmod41\) of the last two layer differences.
The rotations change only the top digit, by \(sy+tz\).
The histogram thus gives the exact full collision count
for each of the 1,681 choices of \((s,t)\) in one pass
over its entries. A separate cyclic convolution modulo
\(Q/41\) verifies the sum of the histogram. For \(n\)
physical mask sites the shell is \(Q C(\ell)-(Q/41)C(\ell-1)\).
The diagonal mask pairs imply the rotation-independent
lower bound
\[
          Q\,2^{-n}-(Q/41)C(\ell-1).
\]

At \(41^4\) the mass is below \(1/3\) for every tested
rotation of every reservoir. At \(41^5\), the 24-site
reservoir has a diagonal lower bound above 5.6 for both
boundary parameters. For \(u=1\), the genuine mass is
\(6.69030108935\) and the minimum over rotations is
\(6.40765597714\), rounded. Thus rotating intact layers
cannot address the failure of this reservoir at the
deeper conductor. For the other three reservoirs at this
conductor, each with 27 sites, the genuine masses at \(u=1\)
are approximately \(0.842,0.872,0.784\).
The number of passing reservoirs depends on the physical
allocation. Rotating which reservoir gets eight sites in
each layer balances the totals to \(26,26,27,26\). Every
rotation of each 26-site reservoir then has mass strictly
between \(3/2\) and \(2\) for both tested boundary parameters.

Replay with GCC 13.3.0.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_three_layer_rotations.cpp \
  -o .scratch/verify_erdos404_three_layer_rotations
for u in 0 1; do
  for group in {0..3}; do
    for ell in 4 5; do
      .scratch/verify_erdos404_three_layer_rotations "$ell" "$group" "$u" || exit
    done
    .scratch/verify_erdos404_three_layer_rotations 5 "$group" "$u" --balanced || exit
  done
done
~~~

## Exponential bound for low-energy characters on short blocks

**Proposition (Conditional high moments across separated factorial blocks).**
Let \(p^r\mid N\), \(N\ge W\), \(W\le p^r\), and work at conductor
\(p^\ell\). Take ordered disjoint consecutive intervals of sites
from later to earlier, with starting valuations \(e_1>\cdots>e_t\).
Choose any subset of \(m_i\) sites in interval \(i\), of length \(L_i\).
Put \(b_0=1\), \(b_i=\ell-e_i\), and require \(b_i>b_{i-1}\).
For an integer \(K\ge1\), assume every specialized factor inside
the intervals has magnitude at least \(K+2\) and
\[
         K L_i W^{L_i-1}<p^{\min(r,b_i-b_{i-1})}.
\]
Let \(E(a)\) be the phase energy of a reservoir containing the
selected sites. Uniformly conditional on any nonzero first
frequency digit, the fraction of characters with \(E(a)\le T\)
is bounded by
\[
    2^{KT}\left(\frac{\pi}{2K}\right)^{\frac12\sum_i m_i}.
\]
The mean of \(\Phi(a)^K\) has the same bound without \(2^{KT}\).

Set \(g(x)=1-\tfrac12\sin^2(\pi x)\).
For one interval the conditional mean of
\(\prod_{j}g(aF_j(N)/p^\ell)^K\) given the previous
\(b_{i-1}\) digits is exactly \((\int_0^1g(x)^K\,dx)^{m_i}\).
To show this, expand in Fourier modes, with coefficients
indexed by \(|c_j|\le K\). Divide the linear combination of
weights by the interval's first weight, leaving a combination of
integer factorial ratios. At \(N=0\) the largest nonzero term
dominates the sum of all earlier terms in magnitude. Indeed, the
ratios increase in magnitude by a factor at least \(K+2\) at
each step, so the earlier absolute sum is strictly less than
\(K/(K+1)\) times the last ratio. The combination is thus a
nonzero integer of absolute size at most \(K L_i W^{L_i-1}\)
and valuation less than \(\min(r,b_i-b_{i-1})\). Replacing zero by
\(N\) preserves this valuation because the ratios are integer
polynomials and \(p^r\mid N\). Averaging over the unknown frequency
digits annihilates each such term by orthogonality at precision
\(p^{\ell-b_{i-1}}\). Only the all-zero mode remains. Each
earlier-conditioned product is measurable at its own precision
\(p^{b_i}\), so iterating the conditional equalities multiplies
these moments across the intervals.

On \([-1/2,1/2]\), \(g(x)^K\le e^{-2Kx^2}\), giving the stated
integral bound. Concavity of \(\log(1-y/2)\) for \(0\le y\le1\)
gives \(g(x)\ge 2^{-\sin^2(\pi x)}\). Thus a character of energy
at most \(T\) contributes at least \(2^{-KT}\) to the moment.
Finally \(\cos^2(\pi x)\le g(x)\) yields the claim for \(\Phi^K\).

At a final shell \(\ell=D+r\) with \(W=\Theta(r)\) and \(D=r+o(r)\),
one can use two intervals of length
\(\lfloor(1-\delta)r\log p/\log W\rfloor\) for fixed
\(0<\delta<1\). Place one near the end, omitting the last
\(\lceil 2r^\beta+2\rceil\) sites, and the other near the start.
For \(K=\lfloor r^\beta\rfloor\), \(0<\beta<1\), their
starting valuations are \(D-o(r)\) and \(0\). The two available
digit gaps are \(r+o(r)\) and \(r-o(r)\) respectively.
If the reservoir occupies at least a fraction \(\rho\) of
the sites in each interval, the fraction of characters of
energy at most \(T=O(\log r)\) is at most
\(p^{-(\rho(1-\delta)\beta+o(1))r}\).
This yields an exponential estimate for the very low-energy
band using the exact factorial factors. It leaves exponentially
many frequencies in the absolute bound, since the shell has
\(\Theta(p^{D+r})\) characters. Applying the layerwise
unique-digit estimate on the same exposed digits would need
a further joint argument.

## Pointwise contraction at the final conductors

**Proposition (Sparse factorial-radix estimate with the exact boundary term).**
Fix \(p\), \(N\ge W\), \(p^r\mid N\), and \(W\le p^r\). Write
\(D=J_p(W-1)\) and \(s=v_p(N)\). Retain sites
\(j_0<\cdots<j_m\) in the last \(L=W-j_0\) positions of the
window, with
\[
 j_{i+1}-j_i\le g<p,\qquad
 e_m=D,\qquad
 A=\frac{(W-1-j_0)!}{(W-1-j_m)!}\ \ge\ p^{D+r-e_0}.
\]
Here \(e_i=v_p(F_{j_i}(N))\) and \(F_j(X)=\prod_{k=1}^j(X-W+k)\).
For every \(e_0<\ell\le D+r\) and every primitive numerator \(a\)
modulo \(p^\ell\), the product over the retained sites satisfies
\[
 \Phi(a)\ \le\
 \begin{cases}
  \exp(-3/L^{2g}), & \ell-e_0\le s,\\[2mm]
  \exp\big(-4/(L^2(1+L^{2g}))\big), & \ell-e_0>s .
 \end{cases}
\]
The bound also applies to a larger physical product containing
the retained sites.

If \(\lambda=\ell-e_0\le s\), divide by the first weight and
specialize the integer ratios at \(N=0\) modulo \(p^\lambda\).
The positive ratios \(R_i\) between consecutive retained sites
are products of their intervening cofactors at zero, up to sign.
They satisfy \(R_i\le L^g\) and \(\prod_iR_i=A\).
Choose independent integer digits \(U_i\) uniformly from
\(0,\ldots,R_i-1\), multiplying each by the sign of its
specialized weight. The resulting integer linear combination
of the specialized normalized weights is uniform on
\(0,\ldots,A-1\). At the primitive character its Fourier
magnitude is at most \(p^\lambda/(2A)\le1/2\), by the geometric
series. For the actual centered phases \(\theta_i\), the same
characteristic function is that of an independent digit sum,
with variance at most \(L^{2g}\sum_i\theta_i^2/12\).
Centering the sum and applying \(\cos x\ge1-x^2/2\) gives
\(\sum_i\theta_i^2\ge3/(\pi^2L^{2g})\). The first bound follows
from \(\cos^2(\pi\theta)\le e^{-\pi^2\theta^2}\).

If \(\ell-e_0>s\), choose the consecutive retained sites with
\(e_i<\ell-s\le e_{i+1}\). They exist because
\(\ell-s\le D=e_m\). Their intervening factors form a polynomial
\(R(X)\). Exactly one specialized cofactor \(-d\) is divisible
by \(p\), since the gap is less than \(p\) and the site valuations
increase. Hence \(R'(0)\) is a unit. The exact factorial ratio
gives
\[
      F_{j_{i+1}}(N)-R(0)F_{j_i}(N)
          =(R(N)-R(0))F_{j_i}(N),\qquad v_p(R(N)-R(0))=s.
\]
At a primitive numerator the phase of this virtual weight has
denominator \(p^{\ell-s-e_i}\le p^{v_p(d)}\le L\).
Its sine square is at least \(4/L^2\), using
\(\sin(\pi x)\ge2x\) on \([0,1/2]\).
The virtual row has squared coefficient norm
\(1+R(0)^2\le1+L^{2g}\). The phase-energy row inequality gives
the stated decay. This uses the genuine boundary dependence
in precisely the case where specialization is too short.

More precisely, put \(k=D+s-\ell\). Just before and after the
crossed factor \(N-d\), the valuations are
\(D-J_p(d)\) and \(D-J_p(d-1)\). Hence
\(J_p(d-1)\le k<J_p(d)\) and \(d\le p(k+1)\).
Each of the at most \(g\) specialized cofactors has magnitude at
most \(d+g\). Therefore the second branch gives the sharper bound
\[
  \Phi(a)\le \exp\left(-\frac{4}{d^2(1+(d+g)^{2g})}\right).
\]
At an exact jump \(s=r\), the highest shell \(\ell=D+r\) crosses
\(d=p\). The exponent is then bounded below by a positive constant
depending only on \(p,g\). The final \(O(\log r)\) shells have
inverse-polylogarithmic exponents. This branch needs only the
two retained sites across the crossed carry.

At fixed \(p,g\), the height condition follows for all
sufficiently large \(r\) once
\(L\ge(1+\varepsilon)r\log p/\log r\), provided the last
retained site is in the terminal \(p\)-term layer.
Indeed \(D-e_0=J_p(L-1)\), the last site's distance from the
end is less than \(p\), and
\(\log((L-1)!)-J_p(L-1)\log p=L\log L+O_p(L)\).
Thus in a linear window the short retained tail can have
\(L=\Theta_p(r/\log r)\). The resulting inverse-polynomial
exponent applies through the highest conductor, even when
the actual boundary has exactly valuation \(r\). This
pointwise bound alone leaves the absolute mass sum open.

## Transfers through certified interior carries

**Proposition (Combined terminal moments and interior digit separation).**
At \(p=257\), take \(W=\Theta(r)\) divisible by \(p^2\) and a
positive boundary \(p^r\mid N\). For the fair-mask phase energy
of all physical sites, the number of primitive numerators at
conductor \(p^{D+r}\) of energy at most \(T=O(\log r)\) is at most
\[
           p^{r/2+G+o(r)},\qquad
           G\le\frac{W}{(p-1)p^{13}} .
\]
This combines the terminal moment estimate with digit
constraints on a disjoint portion of the frequency prefix.

First consider a block whose minimum valuation is \(e\), with
\(n\) physical sites and subset sums covering the normalized
group of order \(p^g\). At conductor \(p^\ell\), fix the
frequency through \(\ell-e-g\) digits and vary the next \(g\)
digits as \(d\bmod p^g\). For any two distinct extensions, the
difference character on the normalized group is nonprincipal.
Its image contains a phase at distance at least \(1/3\) from
an integer. Choose a subset of the block realizing such a
phase difference. With normalized weights \(u_j\) and extension
difference \(c\), the triangle inequality and Cauchy–Schwarz
give \(\sum_j\|cu_j/p^g\|^2\ge1/(9n)\). The layer separation
inequality then gives energy sum at least \(2/(9n)\) for
the two extensions. At most one extension has block energy
strictly below \(1/(9n)\). For
\(g_0(x)=1-\tfrac12\sin^2(\pi x)\), the sum of the block
\(g_0^K\) products over all children is at most
\(1+p^g\exp(-K/(18n))\).

Partition the earlier physical sites into disjoint interior
windows and untouched ordinary layers. At an interior carry of
size \(a\ge2\) use the available width for \(c=\min(a,13)\),
at most \(4p\) by the
[uniform local certificates](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes).
These windows are disjoint because such carries are separated
by at least \(p^2>4p\). They fit at the left end because the
window starts at a multiple of \(p^2\). Pick the starting
point of the terminal moment interval on the ordinary layer
grid, outside any reserved interior window. This costs \(O(p)\)
sites. For a reserved block of local valuation span \(D_0\),
the valuation difference to the start of the next later block
is \(D_0+a\). The covered precision is \(g=D_0+c\).
When exposing frequency digits from low to high, allow
\(a-c\) free digits, then use the block transfer on the next
\(g\). The untouched ordinary layers have \(g=1\) and no free
digits. The total \(G\) is at most
\(\sum_{j\ge14}\#\{B:\ p^j\mid B,\ N-W<B<N\}\).
Counting the interior multiples gives
\(G\le W\sum_{j\ge14}p^{-j}=W/((p-1)p^{13})\).

Take \(K=\lfloor r/(\log r)^2\rfloor\) and a terminal moment
interval of length
\(\lfloor(r\log p-4\log r)/\log W\rfloor-O(p)\),
omitting the last \(2K+2\) positions. Its first valuation is
\(e_0=D-o(r)\), so its entire moment uses a prefix of
\(b=r+D-e_0=r+o(r)\) digits. Its length is
\((1+o(1))r\log p/\log W\); the exact conditional moment
hypotheses hold since all its cofactors exceed \(K+1\)
and \(K L W^{L-1}<p^{r-1}\).
The sum of its \(g_0^K\) product over primitive prefixes is
at most
\[
       (p-1)p^{b-1}(\pi/(2K))^{L/2}=p^{r/2+o(r)}.
\]
Extend each such prefix using the earlier disjoint windows.
Their transfer costs multiply to at most
\((1+p^{16}e^{-K/(72p)})^{O(r)}=1+o(1)\), since
their sizes and covered precisions are at most \(4p\) and
16 respectively. The free digits cost \(p^G\).
A character of energy at most \(T\) contributes at least
\(2^{-KT}\) to the moment product and \(KT=o(r)\). This yields
the claimed absolute count. Omitting \(2^{KT}\) gives the
same bound on the \(K\)-th moment of the squared Fourier
product. The estimates leave the absolute first moment open.

**Proposition (Exact absolute digit transfer with disjoint anchor laws).**
Suppose two disjoint physical reservoirs in the same valuation
block each cover modulo \(p^g\) in the normalization of that
block. In each, choose the lower label uniformly and any
probability law on the actual witnesses of that label.
For an already fixed frequency prefix \(a_0\) of length
\(\ell-e-g\), put \(a_d=a_0+p^{\ell-e-g}d\), where \(e\) is
the common starting valuation. For law \(i\), let
\(\phi_{i,x}\) be the Fourier expectation at \(a_0\) in label
\(x\bmod p^g\). Fourier orthogonality in the new digits gives
\[
 \sum_d|\widehat\mu_i(a_d)|^2
       =p^{-g}\sum_x|\phi_{i,x}|^2\le1,\qquad
 \sum_d|\widehat\mu_1(a_d)\widehat\mu_2(a_d)|
       \le \prod_{i=1}^2\left(p^{-g}\sum_x|\phi_{i,x}|^2\right)^{1/2}.
\]
Indeed \(\widehat\mu_i(a_d)\) is the normalized discrete
Fourier transform of \((\phi_{i,x})_x\), and the second
inequality is Cauchy–Schwarz. With one witness per label the
first inequality is equality. A spread of higher phases in a
label gives a strict decrease without increasing the cost of
transferring other digits.

For two one-witness laws, the deficit from one also equals
\(\tfrac12\sum_d(|\widehat\mu_1(a_d)|-|\widehat\mu_2(a_d)|)^2\),
because both child amplitude vectors have squared norm one.
Write
\[
        A_i(z)=p^{-g}\sum_x\phi_{i,x+z}\overline{\phi_{i,x}}.
\]
The squared child magnitudes are the normalized discrete
Fourier transform of \(A_i\). Since the amplitudes are in
\([0,1]\), Parseval bounds the deficit below by
\((8p^g)^{-1}\sum_z|A_1(z)-A_2(z)|^2\).
A complementary contraction can therefore come from different
normalized differences even with a single witness per label.

At \(p=257\), two such reservoirs fit disjointly in one
ordinary layer through depth six. The base allocations
\(0\)–\(36\) and \(128\)–\(164\) cover \(p^4\) each.
On \(37\)–\(89\) and \(165\)–\(217\), the generated masks
vanish modulo \(p^4\) and cover all \(p^2=66{,}049\) upper
shifts independently in each allocation.
At every boundary divisible by \(p^6\), the residues agree
with the specialization at zero. Reduction gives the two
covers at every smaller depth, including at a boundary
of that exact smaller valuation. These families may therefore
be used in every interior \(p\)-term layer, with
\(g=\min(v_p(B),6)\) before its terminating boundary \(B\).
Iterating the absolute transfer from earlier groups back to
a fixed terminal prefix costs only \(p^{G_6}\), where
\(G_6\le W/((p-1)p^6)\) counts the unfilled valuation digits.
This gives an exact non-increasing transfer on the covered
digits for chosen mask laws. An estimate on their strict
losses at growing precision remains open.

The [base checker](verify_erdos404_prime257_paired_anchor_base.cpp)
uses exact cyclic bitsets modulo \(p^4\).
The [deterministic join](generate_erdos404_prime257_paired_depth6.cpp)
matches the opposed lower \(p^4\) residues of 26-site and 27-site
halves. It finds all upper shifts after 822,434 and 705,875
matches, respectively. The
[direct arithmetic replay](verify_erdos404_prime257_paired_depth6.py)
checks all 132,098 masks using integer factorial ratios and
verifies the site exclusions. The generated catalogue has
SHA-256 d527e893da1eba264b783430277dfb8a29dd0954984c6d4c17d0885e129161d8.

~~~sh
src=research/factorial
for task in verify_erdos404_prime257_paired_anchor_base generate_erdos404_prime257_paired_depth6; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra "$src/$task.cpp" -o ".scratch/$task"
done
.scratch/verify_erdos404_prime257_paired_anchor_base
.scratch/generate_erdos404_prime257_paired_depth6 .scratch/erdos404_prime257_paired_depth6_masks.txt
python3 "$src/verify_erdos404_prime257_paired_depth6.py" .scratch/erdos404_prime257_paired_depth6_masks.txt
~~~


## Exact relations in the final conductor shells

**Proposition (Operator-norm limit for exact-zero virtual relations).**
Let \(v_p(N)=r\), and take \(1\le W<p^r\) with
\(N>W\). In reverse order write the normalized
terminal weights as
\[
           w_d(N)=\frac{(N-1-d)!}{(N-W)!},
               \qquad 0\le d<W .
\]
Regard \(w_d(X)\) as the corresponding integral product
and put \(F=J(W-1)+r\). All integral relations among the
specialized weights \(w_d(0)\) are generated freely by
\[
           b_d=d\,\mathbf e_d+\mathbf e_{d-1},
                          \qquad 1\le d<W .
\]
Moreover, if the rows of a nonzero matrix \(A\) belong
to this relation lattice, then at conductor \(p^{F-h+1}\)
with \(1\le h\le F\), for every unit numerator \(a\),
\[
 \frac{\sum_i\|a(Aw(N))_i/p^{F-h+1}\|_{\mathbb R/\mathbb Z}^2}
      {\|A\|_{\rm op}^2}
          \ \le\ \sum_{d\ge(p-1)h}d^{-2}.
\]
This is \(O_p(1/h)\), including when the virtual relations
reuse sites with arbitrary integer coefficients.

Indeed \(w_{d-1}(X)=(X-d)w_d(X)\) and
\(w_d(0)=(-1)^dw_0(0)/d!\), so the rows \(b_d\)
are relations. In any relation whose last nonzero
coordinate is \(d\), multiplying its normalized sum by
\(d!\) shows that its last coefficient is divisible by
\(d\). Cancel it with the corresponding multiple of
\(b_d\) and descend. The rows are independent by their
last coordinates.

Let \(B\) have rows \(b_d\), and write \(A=LB\) with
\(L\) integral. Put \(T=\operatorname{diag}(1,\ldots,W-1)\).
Discarding coordinate zero, a row vector \(y\) maps
under \(T^{-1}B\) to the vector with entries
\(y_d+y_{d+1}/(d+1)\), where \(y_W=0\). The shift part
has norm at most \(1/2\), so \(\|LT\|_{\rm op}\le
2\|A\|_{\rm op}\). At the actual boundary
\(b_dw(N)=Nw_d(N)\), whose valuation is \(F-J(d)\).
This uses \(v_p(N-j)=v_p(j)\) for \(1\le j<W\).
If \(\theta_d\) is the centered phase of
\(aNw_d(N)/p^{F-h+1}\), then \(\theta_d=0\) whenever
\(J(d)<h\). Reduction modulo integers in the
coordinates of \(L\theta\) can only decrease the
Euclidean norm. Therefore
\[
 \frac{\sum_i\|(L\theta)_i\|_{\mathbb R/\mathbb Z}^2}
      {\|A\|_{\rm op}^2}
           \le 4\sum_d \theta_d^2/d^2
           \le \sum_{d\ge(p-1)h}d^{-2},
\]
using \(|\theta_d|\le1/2\) and \(J(d)\le d/(p-1)\).

In particular, these relations can access every final
shell for which \(J(W-1)\ge h\). Take the least \(d\)
with \(J(d)\ge h\) and multiply \(b_d\) by
\(p^{J(d)-h}\); the resulting virtual weight has
valuation \(F-h\). Here \(d\le ph\) and
\(J(d)-h<v_p(d)\), so its largest coefficient is at
most \(ph^2\). The bound above shows that this access
alone gives a vanishing certified phase contribution
at growing \(h\) by the centered-distance operator
inequality. It leaves open larger contributions from
the physical phases or from virtual rows whose constants
are nonzero multiples of high powers of \(p\).


**Corollary (A short terminal interval cannot supply a fine palette).**
Fix \(p\), \(h\) and \(r\ge h\), and use the last \(L\)
sites with \(1\le L<p^r\) at a boundary \(p^r\mid N\).
In units of \((N-L)!\) put \(D=J(L-1)\).
If \(3(L-1)!<p^{r-h}\), any two masks with equal
sums modulo \(p^{D+r-h}\) agree modulo \(p^{D+r}\).
If the palette is required at every \(p^r\)-divisible
boundary, this also precludes a nontrivial palette
when \(3(L-1)!/p^D<p^{r-h}\).

The signed difference of their specialized constants
is at most \(\sum_{j=0}^{L-1}(L-1)!/j!<3(L-1)!\)
in absolute value. Equality modulo \(p^{D+r-h}\) at
\(N\) implies its divisibility by \(p^{r-h}\) at zero,
so under the first inequality it is exactly zero.
The integral kernel above implies that a nonzero
relation with ternary coefficients can have no
coordinate past \(d=1\), since its last coefficient
is divisible by \(d\). It must then be the terminal
pair with the same coefficient on both sites.
Its actual value is \(Nw_1(N)\), up to sign, and has
valuation \(D+r\). For the stronger necessary
inequality, use a positive boundary with valuation
at least \(D+r\). All weights then specialize
through full precision and the guard at zero gives
divisibility by \(p^{D+r-h}\) directly. By Stirling's
formula, for fixed \(p,h\) a nontrivial uniform palette
within such a terminal interval needs
\(L\ge(\log p-o(1))r/\log r\).
