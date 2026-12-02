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
