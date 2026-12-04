# Projected terminal rows for factorial lifting

A movable buffer supplies several possible targets at
the start of the terminal interval. Its carry set is large
in the first \(k\) digits of that interval, so it suffices to
bound the number of projected rows containing a missing lift.
The [buffer construction](ERDOS_404_TARGET_BUFFERS.md#collision-bounds-for-mixed-taylor-buffers)
specifies the number of rows that can be tolerated.
The estimates here concern a prescribed boundary and
probability laws on its mask choices. The
[resultant bridge](ERDOS_404_RESULTANT_BRIDGE.md) gives
a larger uniform supply of carries at an actual safe cut.

## Conditional averaging after projection

**Proposition (Projected conditional collision bound with middle anchors).**
Let \(P=p^k\mid K=p^n\mid Q=p^F\), put \(M=Q/K>1\), and
take \(m\ge2\) physically disjoint primary reservoirs.
Reserve independent middle anchors whose support modulo
\(K\) is \(P\mathbb Z/K\mathbb Z\).
For a primary reservoir let \(w_i(b)\) be its lower
probability modulo \(K\), \(c_i(b)\) the collision
probability conditional on that label, and
\[
  \lambda_i(b)=\frac{w_i(b)^2}{C_i(n)},\qquad
  d_i(b)=Mc_i(b)-1
\]
on nonempty classes. Denote the pushforwards to
\(\mathbb Z/P\mathbb Z\) of \(\lambda_i\) and \(\lambda_i d_i\)
by \(l_i\) and \(e_i\). Put
\[
 W=l_1*\cdots*l_m,\qquad
 D_i=e_i*\mathop{*}_{j\ne i}l_j,\qquad
 \delta_i=\frac{M C_i(F)}{C_i(n)}-1,\qquad
 T_i=D_i-\delta_i W .
\]
An independent anchor law modulo \(P\) may also enter
by convolution in both \(W\) and all \(D_i\).
A projected row \(x\) is wholly covered if \(W(x)>0\) and
\[
               \sum_i\frac{W(x)}{W(x)+D_i(x)}
                            > 1+\frac{m-2}{p}.
\]

Draw the actual \(K\)-labels according to \(\lambda_i\)
and condition only their projected sum on \(x\), including
the optional anchor label. The conditional mean of \(d_i\)
is \(D_i(x)/W(x)\). The size of the high support,
divided by \(M\), is at least \(1/(1+d_i)\) by
Cauchy–Schwarz. This is a convex function of \(d_i\).
Jensen's inequality therefore gives a tuple with enough
total support for the
[sharp Kneser criterion](ERDOS_404_DENSE_PRIMARY_FIBRES.md#many-high-digit-reservoirs).
In detail, if a sumset in the high cyclic group is
proper with stabilizer \(H\), Kneser's theorem gives
\(\sum_i |S_i|\le |S_1+\cdots+S_m|+(m-1)|H|
\le M+(m-2)M/p\). Thus the chosen tuple fills the high
group. Its \(K\)-labels are fixed. The difference
between their sum and any desired lower target in row
\(x\) is in \(P\mathbb Z/K\mathbb Z\), accounting also for
the chosen optional anchor witness. Choose the middle
witness to absorb that difference. Its high digit and
the carry of the lower labels give one translation of
the full high sumset. The disjoint witnesses then
realize the original target.

For \(0<\epsilon<1\) and \(\tau_i>0\), suppose
\[
        \sum_i\frac{1}{1+\delta_i+\tau_i/(1-\epsilon)}
                   >1+\frac{m-2}{p}.
\]
It suffices at row \(x\) that \(P W(x)\ge1-\epsilon\) and
\(P|T_i(x)|\le\tau_i\) for each \(i\). With the
unnormalized Fourier transform on \(\mathbb Z/P\mathbb Z\),
the number of bad rows is at most
\[
  P\sum_{t\ne0}\left[
    \frac{|\widehat W(t)|^2}{\epsilon^2}
       +\sum_i\frac{|\widehat T_i(t)|^2}{\tau_i^2}\right].
\]
Indeed each projection that fails either tolerance
contributes at least its squared threshold to the sum
of squared deviations from the mean. Parseval gives
the bound after summing the failure counts. The
projections of the squared masses must be taken after
squaring at precision \(K\). Squaring at precision \(P\)
would include pairs in different \(K\)-classes.

If independent low anchors cover modulo \(P\), choose
one witness per residue with equal mass. Their law is
exactly uniform modulo \(P\). Convolving with this law
makes \(W=1/P\) and \(D_i=\delta_i/P\). All the
nonprincipal squared errors then vanish for every
boundary, and it suffices that
\(\sum_i(1+\delta_i)^{-1}>1+(m-2)/p\).
An equivalent allocation uses a uniform low transversal
inside one primary, with the rest of that primary's
weights divisible by \(P\). For each projected label
its conditional law is a translate of the same
higher law. Its projected squared mass is uniform
and its projected excess is proportional to that mass.
Every centered defect again vanishes after convolution.

## Safe cuts for disjoint anchor intervals at 257

**Proposition (Disjoint low and middle anchors at a movable cut).**
Fix \(p=257\). Suppose every exact jump \(2\le j<r\)
has a uniform cover in a window of width at most \(U_j\),
with the covering widths multiples of \(p\), where
\[
 U_j=pj\quad(2\le j\le15),\qquad
 U_j=\max(pj,p^{\lfloor9j/10\rfloor})\quad(j\ge16).
\]
Assume the established depth-fifteen cover, including
its version at boundaries divisible by higher powers.
For every sufficiently large \(r\) and each exact
depth-\(r\) boundary \(N\), there is a cut \(C\)
after a movable buffer with the following properties.

* The buffer length differs by \(o(r)\) from the length
  in the [mixed Taylor buffer theorem](ERDOS_404_TARGET_BUFFERS.md#collision-bounds-for-mixed-taylor-buffers).
  With \(D\) its valuation gain and \(k=r-D\), a projection
  at \(k'=k-o(r)\) still has at least \(p^{2r/5}\) distinct
  compatible carries for every target.
* Disjoint low anchors occupy \([C,T)\) and cover modulo
  \(p^{k'}\) in units of \(C!\). Middle anchors in \([T,N)\)
  have all their weights divisible by \(p^{k'}\) and
  cover \(p^{k'}\mathbb Z/p^n\mathbb Z\) for any
  \(k'\le n\le J(N-1)-J(C)+15\).
* Reserving both anchor sets leaves a fraction at least
  \(1-9/p-1/100-o(1)\) of the terminal sites available
  for primary reservoirs.

Here \(J(n)=v_p(n!)\), and the losses and the choice of
length are uniform over \(N\). The statement places no
condition on the primary collision excesses.

### Avoiding interior covering windows

Put \(a=\lfloor9r/10\rfloor\) and let \(B_0\) be the
buffer length in the mixed Taylor theorem. Take \(p^s\)
to be the least power strictly above \(B_0\). Candidate
starts are \(A=N-W\) for \(W=p^s,2p^s,\ldots,p^a\).
For each interior smaller jump at \(Y<N\) of depth \(j\ge2\),
declare the whole interval \([Y-U_j,Y)\) reserved.
A cut is safe if it belongs to the interior of none
of these intervals. Endpoints are allowed. The true
cover is a subset of its reservation interval.

Use the auxiliary sizes
\[
     h_0=\left\lfloor\frac{21}{20}\log_p r\right\rfloor,
       \qquad L=p\left\lceil r^{49/50}/p\right\rceil .
\]
For large \(r\), \(h_0\ge s\) and
\(\sum_{j\le h_0}U_j=O_p(h_0^2+r^{189/200})=o(L)\).
Also \(\sum_{j\ge2}U_j/p^j<1/100\) by the envelope
estimate for the movable buffer. In a length-\(L\)
interval, depth-\(j\) covering windows can strike at most
\[
  (L/p^j+U_j/p^j+2)(U_j/p+1)
\]
of its \(p\)-grid points. Indeed such endpoints lie
on the \(p^j\)-grid in an enlargement by \(U_j\),
and each window contributes at most \(U_j/p+1\)
grid points. Summed through \(h_0\) this is at most
\(2(L/p)\sum_j U_j/p^j+O(\sum_{j\le h_0} U_j/p)\),
so a safe \(p\)-grid point exists against all these depths.

First choose a multiple \(B\) of \(p\) in
\([B_0-2L,B_0-L]\) so \(C=A+B\) avoids all reservations
of depths \(j<s\). Their placement relative to \(A\)
is fixed on the candidate grid, and the count just
proved gives such a \(B\). For depths \(s\le j\le h_0\)
the first possible endpoint to the right of \(C\) is
at least \(A+p^s\), at distance at least \(L\). The
windows at such depths have width \(o(L)\) and cannot
cross \(C\).

Exclude \(W<p^a/4\). For a larger candidate, also exclude
any reservation of depth \(j>h_0\) that meets
\([C,C+2pr]\). Every possible such endpoint lies before
\(N\) and after \(A\), hence has depth \(j<a\), since
\(N\equiv0\bmod p^r\) and \(W\le p^a\).
At that depth the endpoint condition requires some
multiple of \(p^j\) at distance between \(B\) and
\(B+2pr+U_j\) from \(A\). On the candidate grid
\(A\bmod p^j\) is uniform among multiples of \(p^s\).
The fraction that can be excluded for this depth is at
most \((2pr+U_j+p^s)/p^j\).
Summing over \(j>h_0\) costs \(o(1)\), since
\(p^{h_0}\gg_p r^{21/20}\) and the tail of
\(\sum_j U_j/p^j\) tends to zero.
Thus \(C\) is safe for every unexcluded placement.

### Carry supply, anchors and free sites

The proof of the mixed Taylor buffer theorem still
applies with \(B\) as just chosen and the original grid
modulus \(p^s>B\). The relative cover reservations inside
the buffer depend only on offsets from \(A\), so the
same mixed-template mask law is available at all its
candidate starts. It gives the collision bound
\(C_W(r)\le 4p^{s-2l}\) at at least half the placements,
where \(l\) is the number of unprotected ordinary layers.
Its proof uses \(2l\le2D\le a\), \(r-G\ge a\), and
\(G=D-l\le D/64\), all of which still hold. Now
\(D=9r/20-o(r)\). The bound on compatible carries
at their original projection \(p^k\) is at least
\[
         \tfrac14 p^{2l-D-s}\ge p^{(279/640)r-o(r)} .
\]
The safe-cut exclusions remove at most \(1/4+o(1)\)
of all candidates, so at least one such placement
has this carry supply and the required safety.

For a remaining placement set
\(T_0=C+p\lfloor(p-1)k/p\rfloor\). Choose a safe
\(p\)-grid point \(T\) in \([T_0-2L,T_0-L]\) by the
same reservation count. This interval lies wholly
inside \([C,C+2pr]\), so depths above \(h_0\) need
no further exclusions. Let \(k'=J(T)-J(C)\).
Counting multiples of \(p^j\) for \(j\le h_0\) gives
\(k'=(T-C)/(p-1)+O_p(\log r)\).
There are no higher jumps between \(C\) and \(T\).
Thus \(k'\le k\) and \(k-k'=O_p(L)=o(r)\).
Projection from \(p^k\) to \(p^{k'}\) loses at most
the factor \(p^{k-k'}\) in distinct carries. The
remaining exponent exceeds \(2r/5\) for large \(r\).

Use ordinary anchors and protected smaller covering
windows between \(C\) and \(T\) for the low anchors.
The cut \(C\) is safe, so every smaller cover ending
after \(C\) can be taken from sites at or after \(C\).
Induction over the successive boundaries fills through
\(J(T)-J(C)=k'\). The same proof from \(T\), which is
also safe, reaches \(J(N-1)\) in absolute valuation
with disjoint sites. The existing \(5p\)-term depth-fifteen
cover fits after \(T\) and extends that relative coverage
by fifteen digits. For any one target the induction
chooses the prefix strictly before the window it uses
at a jump. This allows reservation intervals inside
one anchor region to overlap. All terms at or after
\(T\) have valuation at least \(k'\) after normalizing
by \(C!\), which gives the required middle subgroup.

Across the two anchor regions there are at most
\(9(W-B)/p\) ordinary anchor sites. The count of
depth-\(j\) reservations is at most
\((W-B)/p^j+1\); the final cover adds only \(5p\)
sites. Since \(W\ge p^a/4\), the endpoint charge
\(\sum_{j<a}U_j\) is \(o(W)\). This yields the stated
free fraction.

The projected \(L^2\) requirement can therefore be
met exactly on this allocation with the independent
low anchors. For these safe cuts the outstanding
asymptotic requirement is to attain the fine collision
budget on the remaining primary sites, or to obtain
the needed fine support directly. The upper cutoff
\(n=J(N-1)-J(C)+15\) still leaves \(r-15\) fine digits.
A substantially shallower fine group would require
further middle coverage.

### A shorter fine group under the stronger induction hypothesis

Suppose additionally that the earlier construction at
depth \(j=r-h\) covers its prescribed \(j\) missing
digits at *every* \(p^j\)-divisible boundary, including
the current boundary of exact depth \(r\). Here
\(2\le h<r-15\). Use that terminal window in place
of the depth-fifteen terminal cover. Its width is at most
\(U_{r-h}\). With the same \(W\ge p^a/4\),
\[
 \frac{U_{r-h}}W
   \le 4 p^{\lfloor9(r-h)/10\rfloor-\lfloor9r/10\rfloor}
          + O_p(r/p^a).
\]
The right side is at most \(4/p+o(1)\) for \(h\ge2\).
Consequently the entire earlier terminal window fits
after \(T\). The middle anchors now reach
\(n=J(N-1)-J(C)+r-h\), leaving \(M=p^h\).
For \(h\) growing logarithmically with \(r\), the
additional reservation is an \(o(1)\) fraction of
the terminal interval. Even a fixed \(h=2\) costs
at most \(4/p+o(1)\) in this count.

This changes the fine group and the physical
allocation together. In particular, the primary
sites exclude the whole chosen terminal window.
The collision ratios for the remaining sites have
to be estimated at the new, deeper \(K\)-cutoff.
Coarse-anchor coverage alone gives no such estimate.

## Exact projected calibration

**Proposition (Exact projected collision tests in five factorial allocations).**
The four displayed allocations at primes 41 and 257
have zero bad projected rows by the exact \(L^2\) test.
The shortened prime-41 allocation fails the fine
density budget at the tested depth.

The [count generator](verify_erdos404_conditional_averaging.cpp)
computes normalized factorial weights at the actual
boundary and checks the reserved ordinary middle
anchor in its own valuation layer. The
[projected replay](verify_erdos404_conditional_averaging.py)
pushes the integer squared masses and collision
excesses to the smaller group. It computes the
Parseval sums from the exact integer profiles. For
example, if \(Z\) is the common normalizer, the coarse
term is \(P\sum_x W_{\rm int}(x)^2/Z^2-1\).
The centered profile for \(i\) uses the numerator and
denominator of the exact rational \(\delta_i\).
All scores and bad-row comparisons use integers or
rational numbers. Only the displayed decimals are rounded.

The exact replays use \(K=p^2\) and \(P=p\) in the
selected units. The last case first takes a common
class modulo the first anchor digit and uses the
three-layer normalization after division by that
digit. No uniform low-anchor factor is used in the
reported Fourier masses.

| Prime | Number of layers | Actual jump | Sites per primary | High order | Minimum score | Squared mass of \(W\) | Largest squared mass of \(T_i\) | Exact \(L^2\) upper bound on bad rows |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 41 | 3 | 2 | \(4\times25\) | \(41^2\) | 3.68768232 | \(2.136\cdot10^{-11}\) | \(9.768\cdot10^{-13}\) | 0 |
| 41 | 3 | 3 | \(4\times26\) | \(41^3\) | 1.49451252 | \(4.277\cdot10^{-13}\) | \(1.014\cdot10^{-12}\) | 0 |
| 257 | 2 | 2 | \(10\times25\) | \(257\) | 6.76013157 | \(1.465\cdot10^{-45}\) | \(5.825\cdot10^{-45}\) | 0 |
| 257 | 3 | 2 | \(10\times30\) | \(257\) | 2.45112064 | \(6.436\cdot10^{-41}\) | \(1.083\cdot10^{-37}\) | 0 |

Shortening the depth-three prime-41 allocation to
\(4\times25\) gives squared coarse mass
\(2.136\cdot10^{-11}\), while the minimum score is
\(0.99181090\), below the required \(43/41\).
This separates the two obligations in an actual
factorial window even at small precision.

Use GCC 13.3.0 and CPython 3.12.3 from the repository root.

~~~sh
src=research/factorial
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  "$src/verify_erdos404_conditional_averaging.cpp" -o .scratch/projected-averaging
python3 "$src/verify_erdos404_conditional_averaging.py" \
  .scratch/projected-averaging --project-digits 1 all
~~~

## Boundary-averaged fine collision excess on disjoint mixed templates

**Proposition (Complete fine fibres on most boundary parameters without interior covers).**
Let \(p=257\), \(r\ge15\), and take \(W=p^a\) to be the
least power of \(p\) at least \(4pr\), so \(a<r\).
Write \(D=J(W-1)\) and \(F=D+r\).
Use one mixed-template law in each nonterminal
ordinary layer. Omit all other layers, and use one
fixed witness per Taylor label, as in the
[boundary-digit transfer](ERDOS_404_BOUNDARY_AVERAGING.md#removing-a-layer-while-averaging-over-a-boundary-digit).
There are eight mutually disjoint choices of such a
reservoir. For each of them, in its \(D\)-digit lower
group,
\[
 \mathbb E_{u\bmod p^D,\ p\nmid u}\delta_i(u)
 \le \frac{p}{p-1}\,r\,p^{r-D+2G}\le p^{-2r},
\]
where \(G\) sums the valuation increments at the
skipped nonterminal layers. No smaller carry covers
are required for this estimate.

For clarity, the one-layer transfer bounds
\(\sum_{v,z}|L(v,z)|^2\le1\) for **each** mixed law
by Parseval in the actual boundary digit \(v\) and its
matching frequency lift \(z\). Consequently each active
ordinary layer costs at most \(1/p\) in the averaged
primitive squared mass when the remaining conductor
exceeds \(p^r\). At lower conductors the single lift
digit and uniform scalar label give cost at most one.
A skipped increment \(g\) costs \(p^g\). At conductor
\(p^\ell\) for \(D<\ell\le D+r\), the final count of
primitive numerators is at most \(p^{\ell-D}\), and
at least \(\ell-r-G\) active layers gain the factor
\(1/p\). Apply this transfer first over all multiples
of \(p^r\) and condition on exact units at the end.
The squared mass per high shell before that conditioning
is at most \(p^{r-D+2G}\).

Counting intervals that end at depth at least two
gives \(G\le 2W/p^2+W/[p^2(p-1)]\le(D+1)/64\).
Parseval yields
\[
  \delta_i(u)
    =\frac{\sum_{\operatorname{ord}(t)>p^D}
                 |\widehat\mu_i(t)|^2}{p^D C_i(D)}.
\]
Use \(p^D C_i(D)\ge1\), \(D\ge4r-1\), and sum the
\(r\) high shells to obtain the asserted mean. In
particular, outside a proportion at most \(8p^{-r}\)
of the exact boundary classes each reservoir has some
complete \(p^r\)-element fibre. A row missing one fine
residue has conditional excess at least \(1/(p^r-1)\).
If the mean excess in one reservoir is less than this
threshold, some row is complete. Markov's inequality
and a union bound over the eight reservoirs prove the
proportion claim.

These fine fibres and the safe-cut result address
different distributions. The present average ranges
over actual boundary units. The safe-cut construction
needs a compatible fine estimate at the one prescribed
boundary, even when it belongs to the exceptional set
of this average.

## Compatible carries on a polynomial projection

**Proposition (Polynomial projection with a polynomial exceptional-row allowance).**
Under the hypotheses of the safe-cut proposition,
the buffer and the two safe cuts can instead be chosen
with a projection of order
\(P=p^{k'}=r^{\Theta(1)}\).
For every target the compatible carry projections
occupy at least a fraction
\[
                         r^{-1/64-o(1)}
\]
of that group. The bounds on the anchors and free
sites, including the optional shorter fine group,
continue to hold. Thus the projected exceptional-row
fraction needed for this version is only polynomially
small in \(r\).

### Choosing the two cuts at logarithmic valuation distance

Keep \(a,L,h_0\) as in the safe-cut proof. This time
set
\[
 B_0=p\left\lfloor\frac{(p-1)a}{p}\right\rfloor,\quad
 K_0=10\lceil\log_p r\rceil,\quad
 \ell_0=p\left\lfloor\frac{(p-1)K_0}{p}\right\rfloor .
\]
Take \(p^s\) least strictly above \(B_0\) and choose
a multiple \(B\) of \(p\) in \([B_0-2L,B_0-L]\).
The cuts are now \(C=A+B\), \(T=C+\ell_0\).
Choose \(B\) so both cuts avoid reservations of depths
less than \(s\). The earlier \(p\)-grid count, also
applied to the translated interval for \(T\), excludes
at most \(4\%\) plus \(o(1)\) of the \(B\)-grid.
Both cuts are at least \(L-\ell_0\) below
\(A+p^s\), so depths \(s\le j\le h_0\) are
harmless. The same \(o(1)\) exclusion in the
\(W\)-grid handles larger depths. As before discard
\(W<p^a/4\). All the anchor and free-site conclusions
follow from safety.

Since \(B+\ell_0<p^s\), the valuations up to both
cuts are fixed in the \(A\)-grid. Put
\(D=J(B)\), \(k'=J(B+\ell_0)-J(B)\) and \(t=D+k'\).
Floor counts give \(k'=K_0+O(s)\) with error at most
\(s+2\), so \(k'\ge s\) for large \(r\).
Here \(s=\log_p r+O_p(1)\) and
\(D=a-\Theta_p(L)\), hence \(t\le a\).

### Bounding collisions in only those digits

Use the independent \((x,d)\) labels with fixed
second value digit on each unprotected ordinary layer.
For a prefix ending at a \(p\)-grid offset \(y\),
let \(G(y)\) be its valuation span minus the number
of unprotected layers completed in the prefix.
Charge the whole length of a protected window
if it starts before \(y\). A depth-\(j\) window
ending at offset \(q\) has \(q\ge p^j\) and
\(U_j\le p^j/100\le q/100\). Thus a window charged
before \(y\) has \(q\le 100y/99\). The number of
protected layers in the prefix is at most
\((100y/(99p))\sum_j U_j/p^j\).
The valuation increments above one per layer
total at most \(y/[p(p-1)]\). Together these imply
\[
                         G(y)\le J(y)/64.
\]
If the first differing unprotected layer of two
masks is numbered \(j\) from zero and starts at
valuation \(e_j\), this gives \(e_j\le64j/63\).

A pair that collides modulo \(p^t\) somewhere on
the \(A\)-grid has a normalized signed polynomial
\(P_0(X)\) after dividing out the common factorial
product up to that layer. The simple-root proof
gives \(P_0'(0)\) a unit. Since \(t-e_j\ge s\),
the collision also requires \(P_0(0)\equiv0\bmod p^s\).
For any potentially colliding pair its probability
of collision over the full grid is at most
\(p^{s-t+e_j}\), since \(t\le a\).

There is an extra probability cost for the congruence
at zero. Condition on the preceding labels agreeing,
on the first mask, and on all derivative digits of
the second. The second mask's scalar digits at all
unprotected layers starting at valuations in
\([e_j,e_j+s)\) are then determined if the congruence
holds. In fact the first difference between two
possible scalar vectors would be visible at its
starting valuation in the normalized polynomial.
If this interval has \(n_j\) active layers,
the pair probability is therefore at most
\(p^{-2j-n_j}\).

For \(j\le2s\) the last boundary needed to cross
\(e_j+s\) exists before the buffer ends, since
\(D\) is much larger. If it is at offset \(y_*\),
then \(J(y_*-p)<e_j+s\) and
\(y_*\le p(e_j+s+1)\). Its valuation jump is
\(O_p(\log(s+2))\). The prefix charge there yields
\[
           n_j\ge s-\frac{e_j+s+O_p(\log(s+2))}{64}.
\]
Use that bound for \(j\le2s\), and discard the extra
cost for \(j>2s\). Summing over the first differing
layer bounds the average collision probability by
\[
 p^{-2l}
 +p^{s-t}\sum_{j\le2s}p^{-2j+e_j-n_j}
 +p^{s-t}\sum_{j>2s}p^{-2j+e_j}
                \ \ll_p\ p^{-t+s/64+O_p(\log(s+2))}.
\]
The two sums converge with the stated bound because
\(-2j+(65/64)e_j\le-61j/63\) and
\(-2j+e_j\le-62j/63\). The diagonal \(p^{-2l}\)
is smaller, since \(l\ge63D/64\) and \(t=D+O(\log r)\).

At least half the \(W\)-grid has collision probability
at most twice this average. Intersect with the safe
placements, which exclude at most \(1/4+o(1)\) of
the grid. The common-class Cauchy–Schwarz argument
for the movable buffer gives
\(p^{k'-s/64-O_p(\log(s+2))}\) distinct compatible
carries at a selected cut. This proves the claimed
fraction. For tolerances bounded below, a squared
Fourier sum smaller than this fraction would be
sufficient in the projected-row criterion, provided
the fine collision budget also passes. The absolute
number of good rows is not enough on its own: it is
their bad complement that must be compared with the
carry supply at the same cut.


## Scalar buffer labels through jump five

**Proposition (A sharper polynomial projected carry allowance).**
Fix \(p=257\). Use the smaller-jump cover hypotheses of
the safe-cut proposition, with the tighter width bounds
\[
  U_j=pj\quad(2\le j\le15),\qquad
  U_j=\max(pj,p^{\lfloor j/2\rfloor})\quad(j\ge16).
\]
For every sufficiently large \(r\) and every positive
\(N\) divisible by \(p^r\), there are disjoint buffer,
low-anchor and middle-anchor intervals as in the
polynomial projection proposition. Their lookback width
satisfies \(W\le p^{\lfloor r/2\rfloor}\). For every target
the buffer supplies at least the following fraction of the
projected group as distinct compatible carries:
\[
                      r^{-1/80\,000\,000\,000-o(1)} .
\]
The same conclusion holds with the shorter fine group if
the additional all-divisible cover hypothesis at depth
\(r-h\) holds in this tighter width envelope, for \(h\ge2\). The
terminal target is at absolute precision \(J(N-1)+r\).

### Two scalar packets on separate sites

**Lemma (Disjoint five- and six-digit scalar packets at 257).**
The same formal \(257\)-site layer has disjoint site sets
covering modulo \(257^5\) and \(257^6\), respectively.

In the formal \(p\)-site layer starting at \(-p\), use the
weights \(\prod_{k=1}^j(k-p)\) for \(0\le j<p\).
Offsets \(0,\ldots,80\) cover modulo \(p^5\), and the
separate offsets \(81,\ldots,109\) and \(118,\ldots,189\)
jointly cover modulo \(p^6\). The first packet is the
existing four-digit prefix and fifth-digit repair. In the
second packet the first range covers modulo \(p^3\)
and the second gives all \(p^3\) shifts divisible by \(p^3\)
modulo \(p^6\). The
[integer verifier](verify_erdos404_large_prime_blocks.cpp)
splits that second range into four 18-site lists. It first
joins each pair with sum zero modulo \(p^2\), giving
\(1\,040\,766\) and \(1\,040\,513\) masks counted with
multiplicity. It then joins the two quotient menus
with sum zero modulo \(p\). The first \(313\,321\,907\)
matches already give all \(16\,974\,593\) desired shifts.

~~~sh
g++ -std=c++20 -O3 -Wall -Wextra \
  research/factorial/verify_erdos404_large_prime_blocks.cpp -o /tmp/erdos404-scalar
/tmp/erdos404-scalar
~~~

On a layer ending at a jump of depth \(1\le g\le5\),
write \(n_0\) for the relative start in the buffer, so
\(n_0+p=p^g v\) with \(p\nmid v\).
The first packet covers the outgoing \(g\) digits,
since its weights specialize to the formal weights
modulo \(p^g\). In the second packet fix one mask
for each value \(x+p^g z\bmod p^{g+1}\) at \(-p\),
where \(x\bmod p^g\) and \(z\bmod p\) are independent
uniform digits or digit blocks. It is the formal layer
that supplies the extra digit. The actual layer is only
asserted to reproduce \(x\bmod p^g\).

### A unit derivative from the extra scalar digit

Take \(a=\lfloor r/2\rfloor\) in the earlier polynomial
cut construction. Choose \(A=N-W\ge2\) on the same
\(p^s\)-grid, with \(p^a/4\le W\le p^a\). This choice
keeps \(s=\log_p r+O_p(1)\), \(D=J(B)=a-\Theta_p(L)\)
and \(t=D+J(B+\ell_0)-J(B)=D+k'\le a\), with \(k'>s\)
for large \(r\). The smaller envelope improves all the
safe-cut exclusions. For \(p^r\mid N\) and \(0<d<W<p^r\)
one has \(v_p(N-d)=v_p(d)\). The relative depths of
interior endpoints therefore agree for every such \(N\),
and \(A=N-W\) still runs through all classes \(0\bmod p^s\)
modulo \(p^a\). The buffer and low-anchor cuts occur at
relative offsets \(B,B+\ell_0<p^s\), so their valuation
gains are \(J(B),J(B+\ell_0)\), irrespective of the exact
valuation of \(N\). All comparisons in the buffer are
modulo \(p^t\) with \(t\le a\). Only the terminal cover
invoked at the endpoint \(N\) requires the all-divisible
hypothesis at its smaller depth. In the buffer reserve only the
windows for depths \(g>5\), and mark every \(p\)-site
layer meeting a reservation as protected. On all other
layers use both scalar packets. Prefix induction through
ordinary packets and the protected covers supplies every
residue modulo \(p^D\) on sites disjoint from the free
packets. The entire protected interval can also supply
the shallow anchor at any jump of depth at most five
ending in a protected layer. The low and middle anchors
after the cut use the previous allocation. In the shorter
fine-group version, the final window costs at most
\(4p^{\lfloor(r-h)/2\rfloor-\lfloor r/2\rfloor}+o(1)\)
of the terminal interval.

Consider a pair of free masks whose first difference
occurs on a layer starting at \(n_0\), at valuation \(e\)
in units of \(A!\). Factor out the prefix product through
that start, and call the resulting signed difference
polynomial \(P_0(X)\), evaluated at \(X=A\).
A collision modulo \(p^t\) implies \(P_0(A)=0\bmod
p^{t-e}\). As \(t-e\ge k'>s\), it requires
\(P_0(0)=0\bmod p^s\).

Let \(\Delta f(Y)\) be the local difference polynomial
on the first differing layer, where the weights in a
layer starting at \(Y\) are \(\prod_{k=1}^j(Y+k)\).
The low label \(x\) must agree, since later layers
start at a valuation at least \(e+g\).
The high digit \(z\) differs. Write
\[
 \alpha=\Delta f(n_0)/p^g\bmod p,\qquad
 d=\Delta f'(n_0)\bmod p,\qquad
 U=\prod_{k=1}^{p-1}(n_0+k)\bmod p .
\]
As \(n_0+p=p^g v\), Taylor expansion at \(n_0\) gives
\(\Delta f(-p)/p^g\equiv\alpha-vd\ne0\bmod p\).
If \(q\) is the local signed sum modulo \(p\) on the
immediately following physical layer, use \(q=0\) when
that layer is absent or protected. At \(X=0\) its
prefix multiplier has value \(p^g vU\bmod p^{g+1}\)
and derivative \(U\bmod p\). Every farther multiplier
has at least two factors divisible by \(p\), so its
value is zero modulo \(p^{g+1}\) and its derivative is
zero modulo \(p\). It follows that
\[
       \alpha+vUq=0,\qquad
       P_0'(0)\equiv d+Uq=d-\alpha/v\ne0\bmod p .
\]
Thus any potentially colliding pair has at most one
root class modulo \(p^{t-e}\) in the \(p^s\)-grid, by
simple-root lifting. This uses the exact factorial factors
across the boundary between the two layers.

### Prefix charging and the projected count

For \(y\) on the \(p\)-grid, let \(G(y)\) be the total
outgoing valuation increments of the protected layers
completed by \(y\). A reservation of depth \(j>5\)
ending at offset \(q\) covers at most \(U_j/(p-1)+j\)
outgoing digits. In fact \(q\equiv0\bmod p^j\) and
the sum of the interior valuations in that window is
\(J(U_j-1)\). If its start is before \(y\), then
\(q\le 100y/99\) since \(U_j\le q/100\).
Using \(y\le pJ(y)\) and counting endpoints on the
\(p^j\)-grid gives
\[
 \begin{split}
 G(y)&\le\gamma J(y),\\
 \gamma&=\frac{100}{99}\sum_{j\ge6}
              \frac{pU_j/(p-1)+pj}{p^j}
              <\frac1{80\,000\,000\,000}.
 \end{split}
\]
For the last comparison one can bound the linear part
using \(\sum_{j\ge6}j/p^{j-1}=(6p-5)/(p^4(p-1)^2)\)
and the exponential part by
\(\sum_{j\ge16}p^{-j/2}<(16/15)p^{-8}\).

Number the unprotected layers from zero, and let \(e_j\)
be the valuation at the start of layer \(j\). There are
\(e_j-G_j+j\) independent base-\(p\) digits before
this layer, where \(G_j\) is the prefix charge at its
start. The probability of pairwise agreement there is
\(p^{-(e_j-G_j+j)}\). The root condition then costs
at most \(p^{s-t+e_j}\) on the \(A\)-grid. For \(j\le
2s\) one more cost follows from \(P_0(0)=0\bmod
p^s\). Fix the first mask and all extra digits \(z\)
of the second. Its remaining low labels in the interval
\([e_j,e_j+s)\) have prescribed digits wherever the
layer is unprotected. Indeed a first change in an
unprotected label changes the sum at that valuation
before any later layer can contribute. In the final
crossing layer only the prescribed low part of its label
is used. The number of constrained digits is at least
\[
                         s-\gamma(e_j+s+O_p(\log(s+2))).
\]
To see the last error bound, the number of unprotected
layers completed in a prefix of valuation \(e\) is
at least \((1-1/(p-1)-\gamma)e\), by counting the
outgoing increments beyond one per layer. Hence
\(e_j=O_p(s)\) for \(j\le2s\), and the grid offset
where \(e_j+s\) is crossed is \(O_p(s)\). A jump there
has size \(O_p(\log(s+2))\).

The early-layer collision terms are therefore at most
\[
   p^{-t+\gamma s+O_p(\log(s+2))}
       \sum_{j\le2s}p^{2\gamma e_j-j}.
\]
For \(j>2s\) the extra scalar condition can be
discarded, giving at most \(p^{s-t}\sum_{j>2s}p^{G_j-j}\).
Both sums are bounded using
\(j\ge(1-1/(p-1)-\gamma)e_j\);
in particular \(2\gamma e_j-j\le-3j/4\).
The diagonal term is \(p^{-(D-G(B)+l)}\), where \(l\)
is the number of unprotected layers. It is
\(o(p^{-t})\) by the same prefix count. Consequently
at least half the placements have collision probability
\(O_p(p^{-t+\gamma s+O_p(\log(s+2))})\), and the
safe-cut exclusions discard at most \(1/4+o(1)\).

At such a placement, Cauchy–Schwarz bounds the full
free-mask support modulo \(p^t\) below by the inverse
collision probability. Some class modulo \(p^D\)
then contains at least \(p^{k'-\gamma s-O_p(\log(s+2))}\)
distinct residues. One anchor mask completes that
common class to a prescribed target modulo \(p^D\).
Subtracting the resulting sums from the target and
dividing by the common factorial factor at \(C\)
preserves distinctness modulo \(p^{k'}\).
Since \(p^s=\Theta_p(r)\), this proves the allowance.

The required terminal estimate is still pointwise in \(N\):
on this same allocation the bad projected rows must
occupy less than the available carry fraction. Agreement
with the factorial weights through the buffer comparison
precision leaves the projected carry supply intact, so
the [prescribed-target obstruction](ERDOS_404_TARGET_BUFFERS.md#why-the-anchored-target-still-needs-exact-high-digits)
still rules out using truncated recurrence alone for that
estimate. No fine-support estimate is asserted here.


### Refinement for sparse missing coarse labels

**Corollary (A finer carry projection can avoid sparse vertical holes).**
Use the scalar buffer above, with terminal modulus \(Q\)
and a lower cutoff \(K\) divisible by \(P'=Pp^c\), where
\(P=p^{k'}\) and \(0\le c\le a-D-k'\).
Call a label modulo \(K\) bad if some full terminal target
in that class is absent from the terminal support. If at
the selected cut at most \(H\) bad labels lie over each
class modulo \(P\), then the buffer lifts every target
provided
\[
                 HP<p^{k'+c-\gamma s-O_p(\log(s+2))}
\]
with the loss constant of the buffer proof. In particular
any fixed polynomial bound on \(H\) suffices with a
suitably large constant multiple of \(\log_p r\) extra
digits, when that choice satisfies \(P'\mid K\).
The full comparison interval allows \(c=\Theta_p(L)\)
when \(K/P\) is large enough.

Indeed the proof can compare masks at
\(t=D+k'+c\), still at most \(a\). The root-grid
bound changes only by the extra factor \(p^{-c}\).
Since \(t\le a=D+O_p(L)\), the diagonal remains
negligible, and scalar-prefix forcing stays at \(s\)
digits. Thus the compatible
carries modulo \(P'\) have the cardinality on the right.
The projection of the set of all bad labels modulo
\(P'\) has size at most \(HP\). A carry outside this
projection is a full target in a complete \(K\)-class.

Here is one sufficient condition for \(H=1\). Suppose
two independent middle reservoirs, with all weights
divisible by \(P\), each cover \(P\mathbb Z/K\mathbb Z\).
Choose one mask per middle class in each, divide by
\(P\), and reduce modulo \(pK/P\). If \(pK\mid Q\),
the resulting sets \(A_1,A_2\) are transversals for
reduction from \(\mathbb Z/(pK/P)\mathbb Z\) onto
\(\mathbb Z/(K/P)\mathbb Z\). Their sum has at most one
singleton fibre in this reduction. In fact if the
entire fibre at \(x\) is the singleton \(z\), then
for each \(a\in A_1\) the unique \(b\in A_2\) over
\(x-a\) satisfies \(b=z-a\), so \(A_2=z-A_1\).
Two singleton fibres over distinct classes would give
two such translates and a period \(d\) of \(A_2\)
with nonzero reduction modulo \(K/P\). Multiplying \(d\)
by the order of its reduction gives a nonzero vertical
period, which is impossible for a transversal.

Assume additionally a disjoint low anchor cover
modulo \(P\) and a disjoint palette in one class modulo
\(K\) whose high support omits residues in at most one
class modulo \(p\). For any target modulo \(P\) fix
one low witness to match it after the common palette
representative is included. Each nonsingleton middle
fibre then supplies two different shifts modulo \(p\)
in the high group. The two translates of the palette's
missing set are disjoint, so together these shifts
fill the entire high group above that \(K\)-class.
Only the singleton middle fibre can give a bad
\(K\)-label over the prescribed \(P\)-row. This argument
requires the two middle covers and the palette on
disjoint physical sites. Their coexistence at all
sufficiently large actual boundaries is open.


## Sparse defects from disjoint sumsets

**Proposition (A projected sumset bound for sparse middle defects).**
Let \(G=\mathbb Z/(qp^h)\mathbb Z\), where \(q\) is a power
of \(p\), and let \(A\subseteq G\) cover modulo \(q\).
Let \(S\) be a nonempty palette in the kernel of reduction
modulo \(q\), and let \(B_1,\ldots,B_m\) be nonempty sets.
For \(1\le j\le h\), let \(\pi_j\) be reduction modulo
\(qp^j\) and \(s_j=|\pi_j(S)|\).
The sum \(A+S+\sum_i B_i\) has at most \(b\) incomplete
classes modulo \(q\) if
\[
            |\pi_j(A+S)|+\sum_i|\pi_j(B_i)|-m
                      \ \ge\ qp^j-b
                       \qquad(1\le j\le h).
\]
In particular \(|\pi_j(A+S)|\ge qs_j\), with equality
when \(A\) is a transversal modulo \(q\).

If the sum is proper, its stabilizer cannot contain the
full fine subgroup, since the sum projects onto the entire
middle group. The subgroups of \(G\) are nested, so the
quotient by its stabilizer is one of the groups of order
\(qp^j\) in the hypothesis. In this quotient the sum is
aperiodic. Each partial sum is also aperiodic, since any
period of a partial sum is a period of the full sum.
Iterating Kneser's theorem gives the claimed lower bound
in the quotient. [DeVos, Theorem 1](https://arxiv.org/pdf/1303.3539) Each
missing quotient point describes one missing stabilizer
coset and lies above a single middle label. Consequently
at most \(b\) middle labels are incomplete.

One can test only \(j=1\) when the selected \(S\) consists
of full fibres of reduction modulo \(qp\), since that
kernel is a period of \(S\). Conversely, for \(h=2\),
when \(S\) projects onto all \(p\) first fine digits, a
proper sum must have trivial stabilizer and only \(j=2\)
needs testing. With \(d\) omitted fine shifts and a
transversal \(A\), the latter test is
\(\sum_i|B_i|\ge dq+m-b\).

For factorial masks, this applies to auxiliaries in
one chosen lower class each modulo \(P\), after subtracting
their common representatives and dividing by \(P\).
The selected lower classes can be arbitrary. The low
anchor witness absorbs their lower sum and shifts the
middle and fine targets. With \(K=Pq\), this gives at most
\(bP\) bad labels modulo \(K\). If the conditional collision
ratio of a reservoir is \(R_i=C_i(\log_p Q)/C_i(\log_p P)\),
the same selected class gives simultaneously
\[
          |\pi_j(B_i)|\ge
          \left\lceil \frac{1}{p^{h-j}R_i}\right\rceil .
\]
Indeed a class with full support at least \(1/R_i\) exists
by the squared-mass collision argument, and a projected
point has at most \(p^{h-j}\) preimages. For a periodic
palette one may work at its quotient precision from the
start.

There is also a test with no conditioning. The disjoint
low and middle covers together cover modulo \(K\), by
choosing the low witness first. Choose their joint
transversal and use the proposition on the full group
of order \(Q\), with \(q=K\). The unconditioned auxiliary
supports can then prove a global bound of \(bP\) bad
labels, without any individual bound for a prescribed
low row. The carry buffer requires only this global
bound, since projection cannot increase the number of
bad labels. These two forms use the same physical
disjointness condition.

### Differences of auxiliary sums

**Proposition (Doubled auxiliary differences exclude sparse defects).**
Let \(A\subseteq G\) cover modulo \(q\), let \(S\) be a
palette as above, and let \(B=\sum_i B_i\) be the total
auxiliary support. Write \(T\) for the set of missing
palette shifts within the fine subgroup. Let \(D\) be
the set of middle differences \(d\bmod q\) for which
the fibre of \(B-B\) above \(d\) is not contained in any
translate of \(T-T\) in \(G\). If \(E\) is the set of
incomplete middle labels of \(A+S+B\), then
\[
                         (E-E)\cap D=\varnothing .
\]
In particular \(0\in D\) gives complete coverage. If
\(E\ne\varnothing\), its size is at most \(q-|D|\).
If a middle set \(L_0\) has all its nonzero differences
in \(D\), then \(|E||L_0|\le q\), since the translates
\(E+\ell\), \(\ell\in L_0\), are disjoint. In particular
one can use a subgroup \(H_0\) with
\(H_0\setminus\{0\}\subseteq D\).

For \(x,y\in E\) choose respective missing targets
\(\xi_x,\xi_y\). For any pair \(\beta,\beta'\in B\)
with \(\beta'-\beta\) projecting to \(y-x\), choose one
\(a\in A\) over \(x-\bar\beta=y-\bar\beta'\). The two
differences \(\xi_x-a-\beta\) and
\(\xi_y-a-\beta'\) must belong to \(T\). Subtracting
shows that the entire difference fibre above \(y-x\)
lies inside \(\xi_y-\xi_x+(T-T)\), as required.
The bounds follow by fixing one \(x\) and by considering
cosets of \(H_0\), respectively. The signed differences
are used only to count defects. Each actual representation
uses one original mask from each physical reservoir.

If the palette omits a single fine shift, then \(D\)
contains every middle difference which has two distinct
lifts in \(B-B\). If it omits shifts only in one class
modulo \(p\), two distinct lifts in the order-\(qp\)
quotient suffice. In either case, two masks in the same
middle class can eliminate all defects even if the
auxiliary support is much smaller than \(q\). In the
order-\(qp\) quotient with a palette consisting of
\(p-1\) full fine classes, and a transversal \(A\), the
defective rows are exactly the singleton fibres of
\(A+B\).

For that quotient, another sufficient condition is that
each of two disjoint auxiliary reservoirs have signed
difference support \(B_i-B_i\) projecting onto the
middle group. Select a transversal from each difference
support. Their sum has at most one singleton fibre by
the preceding transversal argument. The full difference
support \(B-B\) contains their sum, so \(|D|\ge q-1\)
and at most one middle label is defective. This route
uses signed difference covers and does not require full
binary covers on the auxiliary sites.

In the abstract cyclic model, even one auxiliary
partial transversal of size \(O(\sqrt{q\log q})\) can
give two lifts for every nonzero middle difference
modulo \(qp\), leaving at most one bad row in this
palette regime. To see this, for sufficiently large
\(q\) at fixed \(p\), sample each middle label with
probability \(\alpha=4\sqrt{\log q/q}\) and give it an
independent uniform lift. For fixed nonzero \(d\), the
cycles of translation by \(d\) provide at least \(q/3\)
disjoint ordered edges. Each edge has both endpoints
selected and difference outside a prescribed lift
with probability \(\alpha^2(1-1/p)\). The chance that
all differences over \(d\) lie at that prescribed lift
is at most \(q^{-8/3}\). A union bound over the
nonzero \(d\) and their \(p\) possible lifts, together
with Markov's inequality for the selected size, gives
the claim. This establishes the scale possible for
arbitrary sets. It gives no distribution estimate for
factorial masks.

### The two-digit induction

**Corollary (A two-digit lifting induction with a polynomial defect bound).**
Fix \(p=257\). Suppose the earlier local covers at every
smaller depth are all-divisible in the scalar buffer's
width envelope. At the selected safe cut \(C\) for
\(p^r\mid N\), take
\[
       K=p^{J(N-1)-J(C)+r-2},\qquad Q=p^2K .
\]
The low and middle anchors give a complete cover
modulo \(K\), using one terminal cover at depth \(r-2\).
Suppose the remaining sites supply disjoint auxiliaries
and palette as in either proposition with at most
\(O_p(r^d P)\) bad labels modulo \(K\), for some fixed
\(d\), uniformly at the selected cut for every \(N\).
Then the local lift at depth \(r\) is all-divisible in
width \(p^{\lfloor r/2\rfloor}\) for all sufficiently
large \(r\).

Indeed choose \(c\) a sufficiently large constant
multiple of \(\log_p r\) when selecting the scalar
buffer. The resulting comparison \(t=D+k'+c\) stays
at most \(a\), and the projection divides \(K\), since
\(\log_p K\ge r-2\). The carry count is greater than
the number of bad labels and therefore also greater than
their projected count. This gives a local representation
at precision \(J(N-1)+r\) in the corresponding factorial
units. The same proof applies to \(v_p(N)>r\). Strong
induction would follow from the uniform auxiliary
hypothesis and a finite all-divisible bridge through the
threshold. The current finite certificates do not establish
the auxiliary hypothesis at growing precision or provide
that full bridge.


### Calibration on depth-sixteen mask streams

**Proposition (A one-hole factorial palette repaired by a doubled difference).**
At \(p=257\) use the
[depth-sixteen site allocation](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md#extending-the-progression-by-two-independent-terminal-palettes)
and its streams at \(N=2p^{16}\). Above the \(p^{13}\)
anchor cutoff, work modulo \(p^4\) and set \(q=p^2\).
Use the old outer palettes as the middle cover. Form
the fine palette from the first \(220\,000\) records
in each of the initial early shard and the middle
stream, joining only pairs whose low \(q\)-labels sum
to zero. After including the carries and dividing by
\(q\), the resulting palette contains \(66\,048\) of
the \(66\,049\) fine shifts, omitting only \(10\,803\).
The \(387\) mixed auxiliary masks are disjoint from
these sites and the outer cover. They include two
values \(9\,539\,866\) and \(10\,728\,748\bmod p^3\)
with common middle label \(28\,810\bmod q\).
Their difference therefore repairs every middle
label. The repair still works if the palette is
restricted to complete first-digit classes by
discarding its class \(10\,803\bmod p=9\).

In the last version, the Kneser cardinality test at
\(j=1\) requires \(b\ge q+1-387=65\,663\) if the
middle cover is counted as a transversal. The
difference test instead gives \(b=0\). The following
exact counts use only the \(387\) mixed masks, treating
each \(p^e\) as a separate middle-group order.

| \(e\) | Distinct points modulo \(p^{e+1}\) | Occupied middle labels | Middle differences attained | Doubled differences | Zero doubled |
|---:|---:|---:|---:|---:|:---:|
| 1 | 386 | 183 | 257 | 257 | yes |
| 2 | 387 | 386 | 59,191 | 43,277 | yes |
| 3 | 387 | 387 | 148,731 | 648 | no |
| 4 | 387 | 387 | 149,379 | 4 | no |
| 5 | 387 | 387 | 149,383 | 0 | no |
| 6 | 387 | 387 | 149,383 | 0 | no |
| 7 | 387 | 387 | 149,383 | 0 | no |

At \(q=p^3\), the nonzero differences of
\(\{0,7\,741\,445,2\,031\,104\}\) lie in \(D\); at
\(q=p^4\) the set \(D\) contains a unit. Wherever a
palette of the same one-missing-class shape is
available at these cutoffs, these facts would bound
the number of bad labels by \(\lfloor q/3\rfloor\)
and \(\lfloor q/2\rfloor\), respectively.

The displayed 4-digit correction takes place at total
precision \(p^{17}\) in the \(1542\)-site normalization.
The early and middle masks are evaluated modulo
\(p^{14}\) in their trailing core normalization.
Their membership and values at this precision transfer
to all \(p^{16}\)-divisible boundaries by the integral
factorial product formula. The mixed shifts modulo
\(p^4\) transfer by their affine formula and the
embedding unit is fixed at this precision. The
outer-palette projection and the anchors already
transfer by the depth-sixteen proof. This is a
calibration inside that allocation, short of its
full precision \(p^{21}\). At the corresponding
two-digit cutoff for full precision, \(q=p^6\), the
\(387\cdot386\) ordered nonzero differences are already
distinct modulo \(q\). These six digits of the mixed
values are independent of \(N/p^{16}\). Thus this
catalogue alone supplies no doubled differences at
that cutoff, including at the untested boundary
parameters.

[Replay the exact calculation](verify_erdos404_sparse_defect_calibration.py)
with the existing \(u=2\) streams. It reads only the
two stated prefixes and the shift file.

~~~sh
work=.scratch/p257-depth16-first/u2
python3 research/factorial/verify_erdos404_sparse_defect_calibration.py \
  "$work/early/tile_0.bin" "$work/middle.bin" "$work/shifts.bin"
~~~

| Replay input | SHA-256 |
|---|---|
| First 220,000 records of early tile zero | 1428059f004530a57a9b5cc08e03f69b77a58bfd40918db841586a9e0f516adb |
| First 220,000 middle records | 58ff5559f4aeffea9e08ccc34794192d0bb4747c7125b3364fc4518f6a5f4365 |
| Mixed auxiliary shifts at the representative | 4573f45da01436a7f64acf7aed54b7dd389ce32a479bf6bafb6c1dfff19dd8b8 |


### Unused sites in the retained layouts

**Proposition (Singleton guard fibres on the unused depth-fifteen sites).**
In the \(1285\)-site depth-fifteen allocation, the
28 unused sites in the last two layers are offsets
\(249,\ldots,256\) of the penultimate layer and
\(237,\ldots,256\) of the last layer. At every boundary
divisible by \(257^{15}\), each occupied class of their
mask sums modulo \(p^{12}\) has a single lift modulo
\(p^{19}\). The same sites relative to the endpoint in
the original \(1542\)-site depth-sixteen allocation
have singleton \(p^{13}\)-class fibres modulo \(p^{21}\)
at every \(p^{16}\)-divisible boundary. The eight
penultimate-layer sites alone retain this property
when the new terminal palettes occupy the entire last
layer.

For depth fifteen all these sites have valuation at
least three in the \(1285\)-site normalization, and
for depth sixteen at least four in the \(1542\)-site
normalization. In each case divide the guard by this
common power, leaving modulus \(p^9\). The guard
residues at the actual boundary agree with their
values at zero, computed from the exact factorial
products. At full precision the sum of the last
two weights is \(N\) times the penultimate weight,
which vanishes modulo \(p^{19}\) or \(p^{21}\),
respectively. Their signed difference contribution
can therefore be compressed to one coefficient in
\(\{-2,-1,0,1,2\}\) on the penultimate weight.
The other 26 signed coefficients are ternary. Split
these coordinates into two lists and count matching
guard residues. The
[integer verifier](verify_erdos404_unused_guard_fibres.cpp)
finds only the all-zero compressed combination at
both guards. At the smaller test modulus \(p^4\) in
the divided units it finds \(3\,169\) combinations
for each. Site disjointness and the input masks are
those of the existing layouts. This test excludes an
independent correction from the unused sites at these
guards. It leaves reallocations of the existing
sites open.

~~~sh
g++ -std=c++20 -O3 -Wall -Wextra \
  research/factorial/verify_erdos404_unused_guard_fibres.cpp -o /tmp/erdos404-unused-guards
/tmp/erdos404-unused-guards
~~~

## Auxiliary masks sharing an anchor pool

**Proposition (Pairwise anchor availability suffices for the difference test).**
Keep the fine palette \(S\) on independent sites,
and let the auxiliary masks \(I_c\), of values \(c\in B\),
use sites that can also occur in middle anchor masks.
Representations must use one auxiliary mask and a
middle witness disjoint from it. Count \(c'-c\) in
the difference test if the middle pool after omitting
\(I_c\cup I_{c'}\) still covers modulo \(q\). In the
doubled-difference proposition, the same conclusions
hold with the fibres of \(B-B\) replaced by these
qualified difference fibres.

For a pair of bad labels \(x,y\), use the same common
middle class \(x-\bar c=y-\bar c'\) as in the
disjoint proof. The hypothesis gives one middle
witness realizing that class and avoiding both
auxiliary masks. Its sum with either auxiliary and
any palette mask is legal. The same relation with
the omitted-palette difference set \(T-T\) follows.
It suffices that the witness exists for the common
label involved. The test only counts differences
with verified anchor witnesses and can pool them
over overlapping choices of auxiliary sites.

The same qualified difference also works if a common
anchor is available after deleting just the symmetric
difference of the two masks. Remove their common sites
from both auxiliary choices. Their difference in value
is unchanged and both required coarse residual labels
receive the same translation. The witness for the
translated label, with either reduced auxiliary mask
and the palette, is a legal representation. For several
auxiliaries sharing a coarse witness the same argument
removes their common intersection.

**Proposition (Ordinary factorial covers after arbitrary site deletions).**
In one full ordinary valuation layer at \(p=41,101,257\),
the surviving factorial sites cover the outgoing
digit after any deletion of at most \(26,71,209\)
sites, respectively.

Normalize by the factorial at the start of the layer.
The \(p\) site values reduce to \(j!\bmod p\) for
\(0\le j<p\), since the start index is divisible by
\(p\). Let \(C_i\) be the multiplicities of the sign
classes \(\{a,-a\}\), in descending order. For any
surviving sublist let \(m_i\) be its sorted multiplicities,
padded by zeros. Replacing a weight by its negative
just translates the support. Orient each sign class
consistently, then place one of its weights in each
of the first \(m_i\) tiers. Tier \(t\) has
\(d_t=\#\{i:m_i\ge t\}\) elements with no opposite
pair. Its subsum support has size at least
\(\min(p,1+d_t(d_t+1)/2)\). Cauchy–Davenport combines
the tiers and gives support at least
\(\min(p,1+\sum_t d_t(d_t+1)/2)=\min(p,1+\sum_i i\,m_i)\).
[Balandraud, Theorem 3](https://arxiv.org/pdf/1702.06419)

The sorted \(m_i\) satisfy \(m_i\le C_i\). For any
fixed number of surviving sites, minimizing
\(\sum_i i\,m_i\) under these upper bounds is achieved
by filling the largest \(C_i\) first, because their
indices have the smallest costs. The exact guarantee
reaches \(p\) with \(15,30,48\) sites, respectively.
The successive scores below and at those guaranteed
sizes are \(36,41\) at \(41\), \(93,100\) at \(101\),
and \(247,258\) at \(257\).

~~~python
from collections import Counter
from itertools import accumulate

for p, keep, below, at in [(41, 15, 36, 41), (101, 30, 93, 100), (257, 48, 247, 258)]:
    weights = Counter()
    value = 1
    for j in range(p):
        weights[min(value, p-value)] += 1
        value = value * (j+1) % p
    costs = [i for i, count in enumerate(sorted(weights.values(), reverse=True), 1)
             for _ in range(count)]
    scores = list(accumulate(costs, initial=0))
    assert scores[keep-1] == below < p-1 <= at == scores[keep]
~~~

In the movable-cut allocation, an auxiliary pair at
\(257\) may therefore use any union of at most 209
sites in an unprotected ordinary layer without fixing
nine anchor sites beforehand. For a shallower jump
\(2\le g\le5\) it can instead use sites from just one
of the two disjoint scalar packets between them,
leaving the other for \(g\) outgoing digits. Preserve
the designated deeper interior windows and the
earlier terminal cover. The same prefix induction
then constructs the common middle witness after the
sites are omitted. This supplies a uniform rule for
which signed differences can be counted. Obtaining
the needed high-digit diversity among those differences
remains open.

### Ordinary-layer doubled differences under deletions

**Proposition (Singleton differences double every ordinary direction after deletions).**

Let \(p=257\). Take any \(A\equiv0\bmod p\) and its ordinary
\(p\)-site valuation layer \([A,A+p)\). Normalize by \(A!\).
After deletion of any 51 sites, let \(X\) consist of the empty
mask and every remaining singleton mask. For every nonzero
residue \(d\bmod p\), \(X-X\) contains at least two residues
modulo \(p^2\) above \(d\).

The weight at offset \(j\) is \(P_j(A)\) for
\(P_j(X)=\prod_{\ell=1}^{j}(X+\ell)\).
With \(u=A/p\bmod p\), Taylor expansion gives
\[
           P_j(A)\equiv w_j+p u s_j\bmod p^2,
           \qquad w_j=P_j(0),\quad s_j=P'_j(0).
\]
Use the recurrences \(w_j=jw_{j-1}\) and
\(s_j=w_{j-1}+j s_{j-1}\), with moduli \(p^2,p\),
respectively. The empty option has both values zero.

Fix a nonzero coarse difference \(d\). The ordered edges are all
pairs of vertices with coarse values \(x+d,x\). This is the
blow-up of the directed \(p\)-cycle of coarse step \(d\), where
\(m_x\) is the multiplicity of \(x\) in the undeleted choices.
For any starting coarse class \(x_0\), match sites between each
of these disjoint pairs of coarse classes:
\[
      (x_0+2kd,\,x_0+(2k+1)d),\qquad 0\le k<(p-1)/2.
\]
There are \(\min(m_{x_0+2kd},m_{x_0+(2k+1)d})\) matching
edges in each pair. The best starting class gives a matching
of size \(M_d\) in the full graph, with all edges disjoint
at actual mask vertices.

At the actual \(u\), label each edge by the high digit of
its difference modulo \(p^2\). If its constant difference is
\(d+p c\bmod p^2\) and its slope difference is \(s\bmod p\),
its high color is exactly \(c+us\bmod p\).
Let \(D_{d,u}\) be the largest size of a high color class among
all full-graph edges. Deleting any one color removes at most
\(D_{d,u}\) edges of the matching. For all \(d=1,\ldots,p-1\)
and \(u=0,\ldots,p-1\), the exact replay gives
\[
             M_d\ge60,\qquad M_d-D_{d,u}\ge52.
\]
Thus at least one of the matching's edges of an alternative
color survives any 51-site deletion. Because this holds for
every designated color, the surviving graph cannot have only
one color. Treating the empty choice as a deletable vertex in
the bound only weakens the guarantee.

The replay also certifies finer quantitative counts. If \(E_d\)
is the full edge count and \(\Delta_d\) the maximum degree,
then deletion of \(k\) sites leaves at least
\[
                  \max(E_d-k\Delta_d,M_d-k)
\]
edges. Dividing by \(D_{d,u}\) and rounding up gives the
following uniform lower bounds for the number of distinct
high colors:
\[
\begin{array}{c|rrrrrrrrrrr}
k&0&4&8&12&16&20&24&32&40&48&51\\ \hline
\#\text{colors}&23&21&18&15&12&9&6&4&3&2&2 .
\end{array}
\]

The [replay](verify_erdos404_ordinary_affine_doubled.py) uses CPython 3.12.3.

~~~sh
python3 research/factorial/verify_erdos404_ordinary_affine_doubled.py
~~~
The script checks all 65,792 ordered choices of \((d,u)\).

#### Combining ordinary layers

The result propagates through any consecutive chain of ordinary
layers, even with separate allowed deletions in the different
layers. Use at most one auxiliary site per layer, or none.
If the chain has \(L\) layers with successive valuation
increments one, write their relative multipliers as \(p^j v_j\)
with units \(v_j\), \(0\le j<L\). For any nonzero coarse
direction modulo \(p^L\), process its difference
from the low layer to the high. When the current residual
has zero low digit, take the zero difference until the
first nonzero low digit. When the current residual has a
nonzero low digit, two local lifts differ by \(p\) times
a unit. Subtracting these choices and dividing by \(p\)
gives distinct next residuals modulo \(p\), so at least one
remains nonzero. Continue that branch and retain the two
lifts at the last layer. The unit \(v_j\) only permutes
coarse digits and does not change the nonzero difference
of the next options. Both physical masks use at most one
site per layer because the layers are disjoint.

The boundary parameters \(u\) need not match across layers.
The coarse weights can be arbitrarily rescaled by the
different units \(v_j\), and the sets of high colors can vary. The construction uses consecutive
occupied valuations. Larger jumps still require a transfer
through their missing valuations.

### Doubled differences across a two-digit jump

**Proposition (Two-site masks double every nonzero two-digit direction after deletions).**

Let \(p=257\), and let \(N\) be any positive multiple of
\(p^2\). Normalize the terminal layer \([N-p,N)\) by
\((N-p)!\). Even after deleting any 49 of its sites, differences
of masks using at most two sites each attain at least two
distinct residues modulo \(p^3\) above each nonzero direction
modulo \(p^2\).

For the weight at offset \(j\), set
\[
  P_j(X)=\prod_{i=1}^{j}(X-p+i),\qquad
  a_j=P_j(0)\bmod p^3,\qquad b_j=P'_j(0)\bmod p.
\]
With \(N=p^2 u\), the exact evaluation modulo \(p^3\) is
\(P_j(N)=a_j+p^2u b_j\). The coefficient recurrences
\(a_j=(j-p)a_{j-1}\) and
\(b_j=a_{j-1}+(j-p)b_{j-1}\) start at \((1,0)\).
For a difference of two masks with constant residue
\(d+p^2 c\bmod p^3\) and slope \(b\bmod p\), its high
color is \(c+u b\bmod p\). Reversing the ordered pair
negates the difference, so one may check the
\((p^2-1)/2=33{,}024\) directions up to sign.

The [integer replay](verify_erdos404_depth2_affine_doubled.cpp)
groups every mask of size at most two by its constant residue
modulo \(p^2\). For each tested direction it greedily selects
56 ordered mask pairs from buckets separated by that
direction. After cancelling sites common to the two masks of
one pair, the signed supports are pairwise disjoint across the
56 witnesses. For all 257 parameter residues, the replay
checks that the largest high color multiplicity is six.
Consequently 49 arbitrary site deletions can remove at most
49 witnesses, leaving at least seven. These witnesses have
at least two high colors. The replay uses GCC 13.3.0.
The proof includes \(u=0\), and
thus applies to every boundary of higher valuation at the
same three-digit precision.

~~~sh
g++ -std=c++20 -O3 research/factorial/verify_erdos404_depth2_affine_doubled.cpp -o /tmp/erdos404-depth2-doubled
/tmp/erdos404-depth2-doubled
~~~

**Corollary (Mixed chains of one- and two-digit jumps).**
Consider consecutive valuation layers whose outgoing
jumps have sizes \(h_j\in\{1,2\}\). Allow arbitrary
deletions up to 51 sites in a one-digit layer and up to 49
in a two-digit layer. For \(s=\sum_j h_j\), the auxiliary
differences from these layers attain two distinct lifts
modulo \(p^{s+1}\) of every nonzero direction modulo
\(p^s\). Each mask uses at most \(h_j\) physical sites in
layer \(j\), so the union of a pair uses at most two or
four sites per layer, respectively.

Indeed, the normalized multiplier of a layer is a unit
times \(p\) to the sum of the preceding jump sizes.
Read the target in blocks of \(h_j\) digits, absorbing
the layer unit into the local target. While the next block
is zero, take the zero difference. At the first
nonzero block, the two distinct lifts give residuals
differing by a unit after division by \(p^{h_j}\).
At least one residual is nonzero modulo \(p\), so the next
block is again nonzero. Choose such a residual at every
subsequent stage and keep both lifts at the final layer.
The disjoint layers guarantee the occupancy bound. The
local parameters in the layers can vary independently.

### Positive local alphabets for two and three digits

**Proposition (Sparse positive covers at depths two and three).**
At \(p=257\), let \(N\) be a positive boundary divisible by
\(p^h\), with \(h=2\) or \(3\). Normalize the terminal
layer \([N-p,N)\) by \((N-p)!\). Every residue modulo
\(p^h\) has a positive mask in this layer with the following
uniform guarantees:

| Depth | Tolerated deletions | Sites per mask | Sites in a union of two masks |
| --- | ---: | ---: | ---: |
| 2 | 47 | 4 | 8 |
| 3 | 15 | 10 | 20 |

The normalized weights are exactly
\(\prod_{i=1}^{j}(i-p)\bmod p^h\) for offsets
\(0\le j<p\), because \(N\equiv0\bmod p^h\).
This includes boundaries of larger exact valuation at the
stated precision. For two digits, group all masks of size
at most two by their residue. For each nonzero target
the replay joins pairs whose residues add to the target.
It accepts 48 witnesses with pairwise disjoint physical
supports. The deletion of a site can destroy at most one
witness, so at least one remains. The empty mask realizes
zero.

For three digits, use the even and odd offsets as two disjoint
pools. Their sizes are 129 and 128. For the masks of exactly
five sites, the full integer collision counts modulo \(p^3\)
are respectively \(4{,}738{,}269{,}214\) and
\(4{,}386{,}551{,}768\). If a pool of size \(n\) loses
\(u\) sites and its full ordered collision count is \(C\),
its remaining support has at least
\[
           \left\lceil (\binom{n-u}{5})^2/C\right\rceil
\]
elements by Cauchy–Schwarz, since deleting masks can only
decrease the collision count. The minimum sum of the two lower
bounds over the 16 allocations of 15 deletions is
\(17{,}348{,}206>p^3=16{,}974{,}593\). Hence each target
occurs in the sum of the two supports by the finite-group
intersection argument. Smaller deletion sets leave at least
as many choices.

~~~sh
g++ -std=c++20 -O3 research/factorial/verify_erdos404_positive_coarse_alphabets.cpp -o /tmp/erdos404-positive-coarse
/tmp/erdos404-positive-coarse
~~~

The [integer replay](verify_erdos404_positive_coarse_alphabets.cpp)
checks offsets, disjoint joins and collision sums. Choosing
one surviving mask per residue gives a uniform projected law
at each of these depths. This supplies a positive local
alphabet for the
[Fourier digit mass calculation](ERDOS_404_FRACTAL_UNCERTAINTY_TRIAL.md#unnormalized-mass-of-positive-local-alphabets).
Its physical compatibility still requires the separate
site-union allowance at the actual boundary.

**Proposition (Five-site positive masks survive twenty-three deletions at depth three).**
At \(257\), for every positive \(p^3\)-divisible boundary,
the last \(257\) sites in their starting-factorial
normalization cover modulo \(p^3\) with five sites per
mask after any 23 deletions. A pair of masks excludes
at most ten sites.

Use the same specialization \(P_j(0)\bmod p^3\) as in
the positive local alphabet. The
[integer replay](verify_erdos404_depth3_five_masks.cpp)
groups all \(54{,}870{,}480\) four-site masks in the first
192 offsets by residue. For each of the \(16{,}974{,}593\)
targets, it visits every candidate fifth site in the last
65 offsets unless it has already found 24 witnesses.
For each such site it searches the one residue bucket for a
four-site mask avoiding all previously used sites for the
target. The accepted witnesses have disjoint supports.
The replay uses up to 12 deterministic rotations of the
singleton and bucket orders. Every target has 24 disjoint
witnesses in a single rotation, so 23 deletions leave a witness.

~~~sh
g++ -std=c++20 -O3 research/factorial/verify_erdos404_depth3_five_masks.cpp -o /tmp/erdos404-five-masks
/tmp/erdos404-five-masks
~~~

Both positive three-digit replays use a fixed local
precision. Their raw overlap relevance is the exact
transversal factor \(p^{-3}\) in the
[alias mass calculation](ERDOS_404_FRACTAL_UNCERTAINTY_TRIAL.md#unnormalized-mass-of-positive-local-alphabets).

**Proposition (Any 125 sites in an ordinary layer cover two digits at 257).**
For every positive \(A\equiv0\bmod257\), choose any 125 sites
in \([A,A+257)\). Their factorials, normalized by \(A!\),
cover every residue modulo \(257^2\) by binary subset sums.
Thus two disjoint pools in the same layer each supply an
independent two-digit alphabet while leaving seven sites available.
This applies at arbitrary ordinary layer starts, including the
last layer at all boundaries divisible by \(257^2\).

Write \(p=257\), \(q=p^2\). The normalized weights modulo \(q\)
are \(w_j=\prod_{k=1}^j(A+k)\) for \(0\le j<p\).
They depend only on \(A/p\bmod p\). For the fair mask law on
a retained set \(I\), the absolute Fourier amplitude at \(a\)
is \(\prod_{j\in I}\cos(\pi x_j)\), where
\(x_j=\|a w_j/q\|\) is the distance to the nearest integer.
On \(0\le y<\pi/2\), integrating
\(\tan y\ge y+y^3/3+2y^5/15\) gives
\(-\log\cos y\ge y^2/2+y^4/12+y^6/45\). The tangent inequality
follows by iterating \(\tan'(y)=1+\tan^2 y\).
Using \(\pi>223/71\) yields the lower penalty
\(4.93x_j^2+8x_j^4+21x_j^6\).

The [exact replay](verify_erdos404_prime257_robust_two_digits.cpp)
rounds each of the three penalties down in units of \(2^{-28}\).
It takes the 125 smallest centered distances over the entire layer,
which gives a lower bound on the total penalty for any retained
set of size 125. If \(S\) is the sum of the scaled penalties,
the amplitude is at most \((127/128)^k\) for
\(k=\min(8192,\lfloor127 S/2^{28}\rfloor)\), since
\(\log(128/127)<1/127\). The checker rounds each iterative
multiplication by \(127/128\) up in units of \(2^{-46}\).
It checks every start and every nonprincipal character, using
symmetry of the antipodal pair \(a,-a\).
The [largest resulting sum bound](erdos404_prime257_robust_two_digits.txt)
is \(59385976441506/70368744177664<1\). Fourier inversion then gives
positive probability at every residue. The seven spare sites or
larger deletion budgets in ordinary layers can be charged to
separate compatible allocations, according to the number of copies
required. The statement covers only two digits.

**Proposition (Two parity alphabets survive 38 deletions at depth three).**
At \(p=257\) and any positive \(p^3\)-divisible endpoint,
split the last \(p\) sites into the even and odd offsets
from the start of the layer. After up to 38 arbitrary
deletions in either pool, each pool independently covers
every residue modulo \(p^3\) in starting-factorial units.
The same holds if a total of 38 deleted sites is allocated
arbitrarily between the pools.

Use the fixed specialization \(\prod_{i=1}^{j}(i-p)\)
modulo \(p^3\) for the offset-\(j\) weight. At each character,
retain the 91 or 90 smallest centered distances in the
relevant parity, according to its original size. The
lower polynomial penalty from the two-digit Fourier proof
is monotone in distance, so this gives an upper bound on
the amplitude for every permitted retained set.

With \(x\) denoting a centered distance divided by \(p^3\)
and \(S_i=\sum x^i\), that penalty sums to
\(4.93 S_2+8 S_4+21 S_6\). The replay uses the exact
second and fourth powers and \(S_6\ge S_4^2/S_2\) by
Cauchy–Schwarz. With \(A=2^{20}\), put
\(s_i=\lfloor A S_i\rfloor\) for \(i=2,4\).
In units of \(1/A\) the sixth term can use
\(\lfloor s_4^2/(s_2+1)\rfloor\) as a lower bound for
\(A S_6\). The same rounded rational exponential table
as in the two-digit replay bounds the total nonprincipal
amplitude. Its largest bound is
\(66809059289172/70368744177664<1\). Fourier inversion
therefore gives both full three-digit alphabets, with
independent physical pools after the deletions.
The [integer replay](verify_erdos404_prime257_robust_two_digits.cpp)
uses the `--depth3-parities 38` mode.

### Inherited deletions with one earlier terminal cover

**Proposition (Pairwise terminal witnesses with bounded inherited deletions).**

Fix a prime \(p\) for which an ordinary valuation layer
covers the outgoing digit after any \(a_0\) site deletions.
At \(257\) one may take \(a_0=209\).
Fix a certified all-divisible base depth \(R\), such as
\(R=15\) at \(257\), and monotone \(p\)-multiple width caps
\(U_j\) from the one-digit induction. Use a safe window
of width \(W\in[U_r/4,U_r]\) containing the entire
\(U_{r-1}\) terminal interval and the earlier carry cut.

Index each ordinary layer \(\ell\) by its reverse distance
from the endpoint \(N\). Since \(N\) and the \(U_j\) are
multiples of \(p\), the label
\[
 j(\ell)=\min\{j:\ell\subseteq [N-U_j,N)\}
\]
is unchanged by passing to a shorter window at the same
endpoint. Choose nonnegative integer budgets \(d_k(\ell)\)
depending only on depth \(k\) and on the reverse layer.
Require
\[
 d_k(\ell)=0\quad\text{if }j(\ell)\le R\text{ or }j(\ell)>k,
 \qquad
 \sup_\ell\sum_{k>R}d_k(\ell)<a_0.
\]
At depth \(r\) let \(b_r(\ell)=\sum_{k>r}d_k(\ell)\).
The strengthened depth-\(r\) claim requires binary
coverage in a window with a safe aligned start at every
\(p^r\)-divisible endpoint after any inherited deletion
\(F\) with \(|F\cap\ell|\le b_r(\ell)\).
Require \(F\) to avoid the reservations \([Y-U_j,Y)\)
at smaller exact-depth-\(j\) interior endpoints
\(Y\in[N-U_r,N)\). The layers in the \(U_R\) tail
have zero budget, so the existing finite base applies.

At depth \(r\) choose the auxiliary law and the fine
palette after the carry cut. Both avoid \(F\) and the
interior reservations. The union of any two auxiliary
masks with the entire palette site pool may use at most
\(d_r(\ell)\) sites per layer. For each such pair
\(I,I'\), put
\[
 F'=F\cup I\cup I'\cup\{\text{palette sites}\}.
\]
Inside the maximum width of the prior depth at this same
endpoint, this satisfies
\[
     |F'\cap\ell|\le b_r(\ell)+d_r(\ell)=b_{r-1}(\ell).
\]
Its protected interior endpoints also belong to the current
maximum terminal interval. Thus the inductive strengthened
claim supplies a depth-\((r-1)\) witness after excluding
both auxiliaries and the palette. The lower target in
this terminal region can be chosen arbitrarily, because
the previous claim holds at every divisible boundary.

At other interior endpoints use prior covers with empty
inherited deletion, since their reservations avoid \(F'\).
At an ordinary unreserved layer the total deletion is
at most \(a_0\). The selected start of the prior terminal
window is safe for the current reservations. Any interior
endpoint that could make this start unsafe would lie to its
right inside the maximum prior window. There the prior
claim already required a safe start. Prefix induction
therefore gives a common coarse witness for \(I,I'\).
Each actual representation uses one earlier terminal
witness, with its mask choices allowed to depend on
the excluded pair.

The square-root-scale carry supply survives. In each
unreserved ordinary layer before the carry cut, choose
\(a_0-\sup_\ell\sum_k d_k(\ell)>0\) undeleted sites
for free bits before choosing anchors. The remaining
sites still cover the outgoing digit. The protected
interior windows retain all their sites. The resultant
prefix safety count leaves a positive fraction of
unreserved layers, giving \(n=\Omega_p(m)\) free bits
in the dissociated prefix. The distinct carry count
and the higher moments retain their square-root scale
with this \(n\).

For example, for fixed \(T,d\) with \(Td<a_0\), give
budget \(d_k(\ell)=d\) at the \(T\) ages
\(j(\ell)\le k\le j(\ell)+T-1\) if \(j(\ell)>R\).
Then \(b_r(\ell)=d\max(0,j(\ell)+T-1-r)\) on nonfrozen
layers. More general schedules may also give a layer
one or several nonconsecutive ages.

A terminal defect bound, uniform over the allowed
inherited deletions and over actual boundaries, would
therefore complete the strengthened inductive step.
It must use legal auxiliary masks and a compatible
palette, or provide a direct support test under the same
allocations.

### Shared budgets for blocks of depths

**Proposition (Block-aged deletion budgets for multi-digit lifting).**
Partition the depths beyond the certified base into successive
intervals \([R_i,R_{i+1})\), with \(R_0=R+1\).
At depth \(r\in[R_i,R_{i+1})\) always call the earlier
cover at depth \(s=R_i-1\) at the same endpoint.
Give the whole interval one site budget \(d_i(\ell)\) per
reverse layer, with \(\sup_\ell\sum_i d_i(\ell)<a_0\) and
zero budget in the frozen base tail. Inherited deletions
have budget \(b_i(\ell)=\sum_{j>i}d_j(\ell)\).
For a group of auxiliary choices, require that the union
of their sites with the palette uses at most \(d_i(\ell)\)
in each layer and misses the protected interior windows.
Then all of those choices can share a coarse witness through
depth \(s\). The unresolved fine group has order \(p^{r-s}\).

For \(i=0\) the earlier terminal call uses the frozen base,
where no sites may be deleted. For \(i>0\), its depth
belongs to the preceding interval, with budget
\(b_{i-1}=b_i+d_i\). Its protected smaller interior windows
are also protected by the current call. At another endpoint,
the corresponding reserved interval avoids the deleted sites
and one calls the cover with empty inherited deletion. Strong
induction in the numerical depth still handles interior
boundaries from the current interval. In the prefix before
the selected earlier terminal window, unreserved ordinary
layers supply their digit after the allowed deletions.
The window starts and carry cut are safe as in the
one-digit schedule.

At logarithmic interval lengths, \(r-s=O(\log r)\).
In the carry argument the comparison exponent
\(F-1\) becomes \(F-(r-s)\), still a positive constant
fraction of \(U_r\) in the two width envelopes.
The resultant comparison and guarded prefix masks
therefore supply \(\exp(\Omega_p(\sqrt{U_r/r}))\)
distinct compatible coarse carries. The high moment
bound on full carry frequencies continues to hold.

### A staircase width schedule for a one-digit terminal step

**Proposition (Using the depth immediately below the requested one).**
At \(p=257\), keep \(U_j=pj\) and the all-divisible base for
\(j\le15\). Use blocks starting at \(R=16\cdot4^{i-1}\).
For \(R\le r<4R\) put
\[
 V=p\left\lfloor\frac{p^{R-1}}{R^4}\right\rfloor,
 \qquad m=\left\lfloor\sqrt{\frac{V}{256pR}}\right\rfloor,
 \qquad P_0\text{ the least power of }p\text{ at least }4Rm,
\]
and take the width cap
\[
             U_r=P_0\left(\left\lceil\frac{V}{2P_0}\right\rceil
                              +4(r-R)+4\right).
\]
Assume the earlier strengthened all-divisible covers with these
caps and the per-depth deletion budgets of the preceding
one-earlier-cover proposition. At every boundary divisible by
\(p^r\), the square-root resultant bridge supplies
\(\exp(\Omega_p(m))\) distinct compatible carries at a safe cut
before the full maximum-width interval of the depth-\((r-1)\)
cover. The suffix witnesses therefore leave just one fine digit.

In fact \(V/2\le U_r\le V<p^R\). The upper bound follows from
\((12R+1)P_0\le (12R+1)V/(64m)<V/2\), using
\(P_0<4pRm\) and \(V\ge256pRm^2\). For this schedule the
[geometric bridge estimates](ERDOS_404_RESULTANT_BRIDGE.md#geometric-depth-blocks-and-an-older-terminal-cover-below-the-buffer-scale)
give \(m\ge p^{R/2}/(64\sqrt p R^{5/2})\) and
\(4R U_{R-1}<10^{-4}m\). They apply with the present \(m\)
because it is the lower width parameter at \(r=4R\) and the
preceding-block cap is at most that block's geometric envelope.
For \(R=16\) the preceding cap is the base value \(15p\).
In particular \(m>R\) on all these blocks. The caps increase
within a block by \(4P_0\) and increase across blocks. Also
\(\sum_{j\ge2}U_j/p^j<1/100\) by the same upper envelopes.

Use the two widths \(W=U_r-P_0\) and \(W=U_r\).
Both exceed \(U_{r-1}+m\), by the within-block increment
or by the smaller preceding-block bound. Thus \([A,A+m]\),
where \(A=N-W\), lies before the maximum old terminal interval.
The increment leaves only \(O(P_0)=O_p(rm)\) of new prefix
space in a within-block step. The carry construction needs just
\(m\) of that space.

Since \(P_0<p^R\), the two starts are aligned modulo \(P_0\).
Every interior endpoint has exact depth less than \(R\), since
its positive reverse distance is less than \(p^R\). At depths
below \(\log_p P_0\) no reservation can cross an aligned start,
as \(U_j<p^j\). At higher depths the first endpoint after that
start is at distance at least \(P_0\), and its reservation has
width at most \(U_{R-1}\). Such a reservation misses the first
\(m\) sites. In any interval of length \(L\) in this prefix,
the total protected length is bounded by
\(L\sum_j U_j/p^j+3rU_{R-1}\). This follows by counting
the possible endpoints of the reservations intersecting the
interval. Reservations start and end on the \(p\)-grid, so the
same estimate gives a safe grid cut \(E\) in the last \(m/20\)
sites and leaves a positive fraction of unprotected ordinary
layers before it.

The signed-box resultant estimate at the two widths uses
spacing \(P_0\), degree less than \(m\), and coefficient bound
\(P_0/16\). Its logarithmic height is at most \(2m^2r\le V/(32p)\).
The comparison exponent \(g=\lceil\min_W(J(W-1)+r)/2\rceil\)
is at least \(V/(4p)-1\), and is below both coarse exponents
\(J(W-1)+r-1\). Here \(P_0+m+P_0/16+3<p^r\), as in the
geometric bridge bound, so the same root separation and
height comparison apply. After inherited deletions, with
aggregate per-layer budget \(\beta<209\), each unprotected
ordinary layer can give \(209-\beta\) sites to the free bits
and still provide its outgoing digit. Protected intervals use
the corresponding earlier covers with empty inherited deletion.
Completing the low digits and dividing by the factorial at
\(E\) then gives the stated distinct coarse carries.

At the same endpoint, the call at \(r-1\) uses its own cap
\(U_{r-1}\), even when it belongs to the current geometric
block. This cap is relevant only to window placement.
Auxiliary and reserved masks may occupy sites inside the old
terminal interval. To obtain a common witness, add their site
union to the inherited deletions, within the charge
\(b_{r-1}(\ell)=b_r(\ell)+d_r(\ell)\) on each layer \(\ell\).
The strengthened earlier cover is then invoked on the
complement of that union. Its chosen start is safe for the
current reservations: any endpoint whose reservation could
cross that start lies to its right, inside the earlier maximum
interval, so it was already protected there. The prefix
between \(E\) and the chosen old start uses ordinary anchors
and the unchanged protected covers. Thus each common witness
is legal under the per-depth budget. The maximum width of an
earlier cover need not be disjoint from auxiliary sites.

**Proposition (The newly exposed staircase strip cannot supply a fixed-cutoff switch at small representatives).**
In a within-block staircase step \(R<r<4R\),
use either allowed width \(W=U_r-P_0\) or \(W=U_r\).
Put \(D=J(W-1)\) and work in units of \((N-W)!\).
Suppose \(N\equiv N_0\bmod p^{D+r}\), and put
\(H_0=|N_0|+W+1\). For all sufficiently large blocks,
if \(\log_p H_0\le 4m/p\), any two binary masks
confined to the newly exposed sites before the
old width \(U_{r-1}\) and agreeing modulo
\(p^{D+r-1}\) already agree modulo \(p^{D+r}\).
More generally an integer word on this strip with
coefficient magnitude at most \(B\) cannot give a
nonzero fine shift if \(2B H_0^{4P_0}<p^{D+r-1}\).

Indeed the strip has length at most \(4P_0<16pRm\).
Polynomial evaluation at \(N_0\) preserves the
full congruence. A signed combination of its
products, with coefficient bound \(B\), has
integer magnitude less than \(2B H_0^{4P_0}\)
by the geometric sum of the degree bounds.
For the binary case take \(B=1\). Since
\(W\ge V/2\), we have
\(D\ge V/(2p)-2\ge128Rm^2-2\), whereas
\(4P_0\log_p H_0\le64Rm^2\).
A specialized difference that vanishes through
the coarse guard is therefore the zero integer.
The condition includes the first boundary
\(N=p^r\) and sufficiently overdivisible boundaries
by taking \(N_0=0\). It also rules out gaining fine
residual diversity by changing only this strip
while holding the older mask fixed.
The argument leaves changes on the previous
terminal interval available.


**Corollary (A moving reserved site and the empty-palette cap).**
In the staircase schedule, enumerate the unprotected ordinary
layers outside the frozen base tail in increasing reverse
distance, and give layer number \(r-15\) to depth \(r\).
This list is independent of the actual boundary in the range
used, because an endpoint at positive reverse distance
\(a<p^r\) has exact depth \(v_p(a)\). The assigned distance
\(d_r\) is \(O_p(r)\). Indeed, for \(T\) divisible by \(p\),
the \(T/p\) whole layers up to reverse distance \(T\) lose
at most length \(T\sum_{j\ge2}U_j/p^j+\sum_{j\le\log_p T}U_j\)
to reservations, since a depth-\(j\) reservation can only
intersect these layers if its endpoint is at reverse distance
at most \(T\). The frozen tail costs at most another \(15p\).
The first term is below \(T/100\); in the sum, the base terms
are at most \(119p\), and the rest are at most
\(\frac{p}{p-1}T/16^4\). With \(T=2p(r+151)\), more than
\(r-15\) layers survive, and \(T<V/2-m\) throughout the
schedule. This puts \(d_r+p\) after the carry cut at all
\(r\ge16\). Give this layer one additional charge
at depth \(r\), and reserve one surviving site. Different
depths are charged on distinct layers, and all charges on the
frozen base tail remain zero.

Write \(e_*=J(N-1)-J(E)\), \(q=p^{e_*+r-1}\) and
\(H=qG\) in the suffix group \(G\) of order \(pq\).
With no separate fine palette, suppose the union of any at
most \(p\) auxiliary masks with the reserved site fits the
depth-\(r\) charges and avoids the protected intervals.
The preceding common-witness construction applies to the
whole union. If all carries fail despite the reserved
singleton choices, \(S-(X-\{0,w\})\) has at most \(p-1\)
points per coarse fibre.
Indeed, \(p\) distinct points in one fibre admit a common
witness for the opposite coarse label, after excluding all
their auxiliary masks and the reserved site. One of the \(p\)
choices then attains its carry in the full group. This
argument uses the simultaneous union of up to \(p\) masks.

For the site of weight \(w\) in the assigned layer,
\(v_p(w)=e_*-J(d_r)\) at every all-divisible boundary.
Therefore \(p^{r-1+J(d_r)}w\) generates \(H\). The
[reserved-site defect test](#iterating-the-carry-set-against-a-nearly-saturated-auxiliary)
applies with \(t=p-1\) and this word length, including at
overdivisible boundaries. A genuine reserved binary switch
with nonzero fine difference would make a single
\((p-1)\)-element fibre sufficient by the closed-walk test.
The singleton reserve supplies a word, and the proof still
needs the required auxiliary fibres along its coarse walk
or a separate shorter switch. In both tests the old witness
depends on the union of excluded masks.

**Proposition (An exponential width schedule leaves a proportional fresh strip).**
At \(p=257\), keep the all-divisible base caps
\(U_j=pj\) for \(j\le15\). For each \(r\ge16\) use
\[
 U_r=p4^{r+2},\qquad
 m=\left\lfloor\sqrt{U_r/(64pr)}\right\rfloor,
 \qquad P_0\text{ the least }p\text{-power at least }4rm.
\]
Assume the earlier strengthened all-divisible covers
within these caps and the per-depth deletion budget.
At every boundary divisible by \(p^r\), the two-width
resultant construction gives a safe cut and
\(\exp(\Omega_p(m))\) compatible carries. The
depth-\((r-1)\) cover is available after this cut.
Between the cut and its maximum window there
are \(\Omega_p(U_r)\) sites, with a positive fraction
in unprotected ordinary layers. Thus physically
independent auxiliary masks can use a proportional
strip while the previous cover supplies the
one-digit predecessor precision.

Write \(U=U_r\), take the two greatest multiples
of \(P_0\) not exceeding \(U\), and use one of them
as \(W\). We have \(P_0<4prm\),
\(U\ge64prm^2\), and \(m\ge8192\).
Consequently both widths are in \([U/2,U]\), and
both exceed \(U_{r-1}+m\) because
\(U_{r-1}\le U/4\). The starts are aligned modulo
\(P_0\). Also \(U<p^r\) and
\(\sum_{j\ge2}U_j/p^j<1/100\), so every
interior endpoint has depth below \(r\) and the
valuation and protection lists are uniform at all
\(p^r\)-divisible boundaries.

For the safe cut, put \(a=\lfloor\log_p U\rfloor\)
and \(\sigma=v_p(P_0)\).
The earlier caps are increasing and the largest
interior reservation is at most \(U_a<P_0-m\).
To check this, \(\log_p4<1/4\) gives
\(a\le1+(r+2)/4\). If \(a\le15\), use \(U_a\le15p\);
otherwise \(r\ge58\) and
\(U_a\le p\,2^{7+r/2}<P_0-m\), using
\(P_0\ge4rm\ge2^r\sqrt r\).
Reservations at depth at least \(\sigma\) thus
miss the first \(m\) sites. A reservation of
smaller depth \(j\) cannot cross the start and
can reach those sites only if
\(p^j-U_j\le m\). In particular \(p^j\le100m/99\).
Writing \(l=\lfloor\log_p(100m/99)\rfloor\), the
sum of all such caps is bounded by
\[
                           \sum_{2\le j\le l} U_j \le 0.008m .
\]
For \(2\le l\le15\), use \(m\ge0.99p^l\) and
\(\sum_{j=2}^l j\le l(l+1)/2-1\); the ratio is
largest at \(l=2\). For \(l\ge16\), use
\(119p+(4/3)p4^{l+2}\) for the sum, whose ratio
to \(0.99p^l\) decreases from well below
\(0.008\). In an interval of length \(L\) in
the first \(m\) sites the total protected length
is at most \(L/100+3\sum_{2\le j\le l}U_j\).
This gives a safe \(p\)-grid cut in the last
\(m/20\) sites: for \(l\ge2\) the unprotected
length of that interval exceeds \(p\), and for
\(l<2\) the interval is unprotected and
\(m/20>p\). There are \(\Omega_p(m)\)
unprotected layers before this cut.

The signed-box resultant comparison at the two
widths has height at most \(2m^2r\le U/(32p)\)
in base-\(p\) logarithms and comparison exponent
at least \(U/(4p)-1\), exactly as for the
staircase. The coefficient range \(P_0/16\) fits
since \(P_0+m+P_0/16+3<p^r\).
Completing the low digits and invoking the
earlier same-endpoint cover on the complement
of the charged sites gives the stated carries
and one-digit cutoff. The reserved complement
uses the same per-depth identity
\(b_{r-1}(\ell)=b_r(\ell)+d_r(\ell)\).
The chosen earlier start is safe since any
reservation crossing it would have its endpoint
inside the earlier maximum-width interval.

Finally the strip from the cut to the preceding
maximum window has length at least \(U/4-m\).
The same endpoint count bounds its protected
length by its length divided by 100 plus
\(3\sum_{j\le a}U_j=o(U)\), since
\(\sum_{j\le a}U_j=O_p(4^a+1)=O_p(U^{\log_p4}+1)\).
Distinct requested depths at the same endpoint
have disjoint newly exposed strips by their caps.
This placement avoids the
[short staircase strip obstruction](#a-staircase-width-schedule-for-a-one-digit-terminal-step).
A suitable auxiliary law on the larger strip is
still needed to fill the final digit.


### Limits on a short terminal palette

**Proposition (Sparse signed changes cannot supply a fine shift in a short tail).**
Fix \(p\), \(1\le B<p\), \(A>0\), \(0<\alpha\le1\) and
\(\epsilon>0\).
At a positive boundary with \(p^r\mid N\), a signed
combination of factorials using coefficients of magnitude
at most \(B\) in the last \(r^A\) sites cannot be zero modulo
\(p^{J(N-1)+s}\) and nonzero modulo \(p^{J(N-1)+r}\)
for \(r^\alpha\le s<r\), unless it has at least
\[
                (\alpha-\epsilon)\frac{\log r}{\log\log r}
\]
changed sites, for all sufficiently large \(r\).
The bound is uniform in the actual boundary parameter.

Write the reverse distances from \(N-1\) as
\(m=d_1>\cdots>d_k\ge0\), with nonzero coefficients \(c_i\).
Normalize by \((N-1-m)!\) and specialize at \(N=0\).
The signed values then are
\[
                   c_i(-1)^{m-d_i}\frac{m!}{d_i!}.
\]
The assumed coarse vanishing implies their sum is zero
modulo \(p^s\): the actual valuation above the normalizing
factorial is at least \(J(m)+s\), and the integer polynomial
values agree modulo \(p^r\).
If \(m\le B<p\) the specialized sum has bounded height, so
it must be zero as an integer. In that case the normalized
polynomial has factor \(N\) and \(J(m)=0\), so its actual
value also vanishes through full precision.

For \(m>B\), every nonempty specialized prefix is
nonzero. All terms except the first are multiples of
\(m\), and the first coefficient has magnitude at most
\(B\). For the prefix \(S_t\) through \(d_t\), write
\(L_t=m-d_t\). The integer height bound gives
\[
 v_p(S_t)\le L_t\log_p m+\log_p(Bk).
\]
Every subsequent term has valuation at least
\(J(m)-J(d_{t+1})\ge L_{t+1}/p-1\).
While the prefix bound is below \(s\), the assumed
vanishing of the full specialized sum forces
\[
 L_{t+1}\le p\bigl(L_t\log_p m+\log_p(Bk)+1\bigr).
\]
Otherwise that prefix has strictly smaller valuation
than every subsequent term.
Starting at \(L_1=0\), the resulting prefix valuation
bounds are \(O_{p,B}\bigl((1+\log k)(p\log_p m)^{k-1}\bigr)\).
With \(m\le r^A\) and
\(k\le(\alpha-\epsilon)\log r/\log\log r\), all are
\(r^{\alpha-\epsilon+o(1)}<s\). The recurrence applies
through the final prefix, contradicting its divisibility.

**Corollary (A site-budget obstruction to palettes built from independent switches).**
Suppose the bounded inherited schedule has total budget
at most \(a_0\) per layer. With a one-depth schedule,
at only \(o(R)\) of the depths in \([R,2R]\) can a
nontrivial fine palette fit inside the last
\(L(r)=o(r\log r/\log\log r)\) sites, for nondecreasing
\(L\). The same statement holds for producing a doubled
coarse difference using auxiliaries supported entirely in
that tail, for \(p\ge3\).

Indeed the sum of all the charged tail sites over
\([R,2R]\) is at most \(a_0\lceil L(2R)/p\rceil\).
A palette needs a difference with coefficients in
\([-1,1]\) surviving above the coarse guard.
Two distinct lifts of a difference give one with
coefficients in \([-2,2]\), using at most twice the
pairwise charged site count. Apply the sparse bound
with \(s=r-1\) and \(\alpha=1/2\) in both cases.

There is also a block-aged version. Let the block
length \(h_i=R_{i+1}-R_i\) be \(o(R_i)\), with
\(r_i=R_{i+1}-1\). Suppose a palette of at least
\(p^{\theta h_i}\) fine shifts, for fixed \(\theta>0\),
comes from adding independent, disjoint menus of at
most a fixed \(B_0\ge2\) options each, in a single
coarse fibre, at the deepest request \(r_i\) of each
block. At least \(\theta h_i\log_{B_0}p\) menus must
contribute two or more distinct fine options. Holding
the other choices fixed shows that each such menu has
a fine difference preserving the coarse guard at
\(s_i=R_i-1\). If its sites lie in the polynomial
terminal radius \(L(r_i)\), it needs
\(\Omega(\log r_i/\log\log r_i)\) distinct sites
by the sparse bound with \(\alpha=1/2\).
The disjoint menus therefore charge
\(\Omega(h_i\log r_i/\log\log r_i)\) sites to the block.
Complete blocks with \(r_i\in[R,2R]\) have lengths
summing to \(R+o(R)\). Charging by reverse layer shows
that a uniform such schedule requires
\(L(2R)=\Omega(R\log R/\log\log R)\).

For \(p\ge3\), the same sparse bound gives a restriction
on correlated palettes. Choose one witness mask per distinct fine shift
in a fixed coarse fibre at \(r_i\). On \(n_i\) charged
sites, these masks have Hamming distance at least
\(D_i=\Omega(\log r_i/\log\log r_i)\) from one another.
If the palette omits at most one fine shift, then disjoint
Hamming balls give
\[
 (p^{h_i}-1)\sum_{j=0}^{\lfloor(D_i-1)/2\rfloor}\binom{n_i}{j}
       \le 2^{n_i}.
\]
For \(L(r)\le Cr\), even correlated one-hole palettes
require \(C>p\log_2(p)/a_0\). To see this, sum the
logarithmic inequality over complete blocks up to a block
endpoint \(r\). The binary lengths total at most
\(a_0\lceil Cr/p\rceil\), while the terms
\(h_i\log_2 p\) total \(r\log_2 p-O(1)\).
The ball term eventually grows without bound in each
block, while \(\log_2(1-p^{-h_i})\) is bounded below.
The cumulative packing penalty excludes equality as well.

## Spectral bounds for missing targets

**Proposition (A Fourier defect bound with compatible auxiliary masks).**
Let \(G=\mathbb Z/(qM)\mathbb Z\), let \(H\) be the kernel
modulo \(q\), and let \(T=H\setminus S\) be the omitted
shifts of an independent fine palette. Suppose the
auxiliary mask law \(\nu\) is supported on choices for
which every pair can share a middle witness as in the
pairwise anchor proposition. For a nonempty symmetric
set \(V\subset H\setminus(T-T)\) put
\[
 \rho(\chi)=|\widehat\nu(\chi)|^2,\qquad
 c(\chi)=\bigl(-\textstyle\sum_{v\in V}\chi(v)\bigr)_+\rho(\chi).
\]
If \(E\) is the set of incomplete middle labels, then
\[
             |E|\le \frac q{|V|}
                    \sum_{t\ne1}\max_{\chi:\,\chi|_H=t}c(\chi).
\]
In particular when \(T\) is a singleton this gives
\(|E|\le q\max_{\chi|_H\ne1}|\widehat{\nu}(\chi)|^2\).
If the omissions all lie in one first-fine class,
one may restrict to the complete classes and use
this version in the quotient with \(M=p\).

Select one missing target over each bad label and
write \(f\) for their indicator on \(G\). For any
available auxiliary difference \(d\), any two selected
targets differing by \(d+v\) with \(v\in H\) would force
\(v\in T-T\). This is the common-witness subtraction.
It forbids all differences \(d+v\) with \(v\in V\).
Writing \(\mu=\nu*\widetilde\nu\), Fourier inversion
of the resulting zero sum gives, with unnormalized
transform for \(f\),
\[
 0=\sum_\chi \Bigl(\sum_{v\in V}\chi(v)\Bigr)
                 \rho(\chi)|\widehat f(\chi)|^2 .
\]
The symmetry of \(V\) makes its character sums real.
The principal term is \(|V||E|^2\). All characters
trivial on \(H\) have nonnegative terms. For each
fixed character \(t\) of \(H\), the \(q\) extensions
are the twists by the characters of the middle
quotient. Their squared \(f\)-coefficients sum to
\(q|E|\) by Parseval on that quotient, since there is
one selected point per label. Bounding the negative
terms by their maximum over each extension family
proves the formula. When \(V=H\setminus\{0\}\) the
nontrivial character sums are all \(-1\).

Two variations can be used without estimating the
largest exceptional coefficient. If \(L\mid q\),
select one bad label per occupied class modulo \(L\)
and one missing target above it. For each coset
\(\mathcal C\) of the character subgroup of order
\(L\), the squared \(f\)-coefficients sum to
\(L|\pi_L(E)|\) by the same twisted Parseval argument.
Consequently
\[
 |\pi_L(E)|\le \frac{L}{|V|}
       \sum_{\mathcal C:\,\chi|_H\ne1\text{ on }\mathcal C}
                          \max_{\chi\in\mathcal C}c(\chi).
\]
Also an exceptional list \(J\) of frequencies costs
at most \(|E|^2\sum_{\chi\in J}c(\chi)\), because
\(|\widehat f|\le |E|\). If this sum of coefficients
is less than \(|V|\), subtract it from the principal
coefficient before applying the same bound to the
other frequencies. Both arguments allow convex
combinations of the difference laws
\(\nu_i*\widetilde\nu_i\). Compatibility is then
required within each law separately.

If the auxiliary support is injective modulo \(q\),
the same twisted Parseval applied to \(\nu\) gives
\(\sum_{\chi:\chi|_H=t}\rho(\chi)=q\sum_b\nu(b)^2\)
for each \(t\). Hence the maximum is at least the
reciprocal of the auxiliary support size. An
auxiliary partial transversal can certify defects
by the doubled-difference test even when it is too
sparse for the maximum-coefficient bound.

With the \(209\)-site union allowance one can choose
104 sites uniformly out of the \(n\ge104\) sites
of an unprotected ordinary layer and use independent
fair bits on the chosen sites. If the phases are
\(\theta_j=aw_j/Q\), Jensen's inequality bounds the
squared Fourier amplitude by the mean over the
chosen sets of \(\prod_j \cos^2(\pi\theta_j)\).
Maclaurin's inequality bounds this mean by
\[
 \left(1-\frac1n\sum_j\sin^2(\pi\theta_j)\right)^{104}
              \le \exp\left(-\frac{104}{n}
                                \sum_j\sin^2(\pi\theta_j)\right).
\]
The bounds multiply across independently chosen
layers. The available factorial phases at the last
conductors still need a pointwise estimate, or a
bound on the weighted exceptions.

The condition \(T-T\ne H\) is a weaker palette target
than a single omitted class. It follows, for example,
whenever \(|T|(|T|-1)+1<M\). This condition need only
be verified in the final group of order \(p^2\), or
in the order-\(p\) quotient if the palette is periodic.

In the truncated depth-sixteen calibration, keep
only \(158\,538\) records from each of the same two
streams. Their palette has 204 holes distributed
across 145 first-fine classes. The two retained mixed
shifts \(2\,725\,474\,746\) and \(2\,930\,358\,744\)
have the same middle label modulo \(p^2\); their
difference divided by \(p^2\) is \(3102\).
The integer replay checks \(T\cap(T+3102)=\varnothing\).
With one fewer record in each stream the translated
intersection contains \(36\,583\). The repair uses
the same disjoint physical reservoirs and is at the
same truncated precision \(p^{17}\) as before.

**Proposition (Pairwise spectral calibration for the 204-hole palette).**
For the preceding actual \(u=2\) truncated palette the
set \(V\) of forbidden fine differences has 35,288
elements. The [exact replay](verify_erdos404_sparse_defect_calibration.py)
bounds every nonprincipal Fourier coefficient of its
indicator in absolute value by 950. Consequently the
pairwise fine-fibre cap is
\(\lfloor66049\cdot950/(35288+950)\rfloor=1731\).
In particular the weighted ratio threshold with
pairwise witnesses is \(66049/1731-1\).

For the spectral bound, let \(c=1_V^{*32}\) on the
fine cyclic group. Parseval gives the nonprincipal
moment of order 64 as
\[
                66049\sum_z c(z)^2-|V|^{64}.
\]
The verifier squares cyclic counts by packed integer
multiplication. Its packing base exceeds the sum of
the product coefficients, so no carry can corrupt the
extraction. The exact moment is between \(949^{64}\)
and \(950^{64}\), with the upper bound giving the
claimed cap by the pairwise spectral argument below.
This tests the actual palette holes in the retained
boundary class.

The full-precision adaptive switch illustrates the
difference between the two tests. The equal-weight
law on its two masks has squared Fourier amplitude
\(\cos^2(\pi a\delta/p^2)\) at a primitive numerator
\(a\), where \(p^{19}\delta\) is the signed
difference and \(\delta\) is a unit. Its maximum
is \(\cos^2(\pi/p^2)\). The direct difference test
can repair a palette missing one projected fine
class even though this two-mask law has large
individual Fourier coefficients. The exact
[switch certificate](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md#an-adaptive-switch-at-the-two-digit-cutoff)
uses sites compatible with its stated core layout.

The [global surrogate](ERDOS_404_GLOBAL_RECURRENCE_OBSTRUCTION.md#earlier-sites-and-sparse-exact-recurrence-errors)
also limits what can be deduced about this spectrum
from a truncated recurrence. At its blocked boundaries
\(N=p^r\) let \(Q_0=p^{J(N-1)+r}\). Its construction
gives positive scaled representatives before \(N-2p\)
whose total is at most \(Q_0/(p-1)+o(Q_0)\), including
any old sites. For a law confined to those sites the
corresponding primitive character has all mask phases
on an arc of length at most \(2\pi/(p-1)+o(1)\).
The real part after rotating to the midpoint is at
least \(\cos(\pi/(p-1)+o(1))\).
This gives a squared-amplitude lower bound near one
for every such auxiliary law in the surrogate. In
the current epoch the retained unit precision is
\(r\) digits, while only \(O_p(r^2)\) recurrence
edges fail. The estimate for the actual factorial
coefficients needs information beyond those two controls.

### Simultaneous witnesses with a smaller fine palette

**Proposition (A fine-fibre collision bound with multiple compatible auxiliaries).**
Work in the group of order \(Q=qM\) with fine subgroup
\(H\) of order \(M\). Let \(S\subset H\) be a palette
of size \(M-t\), \(1\le t<M\), on independent sites.
Suppose any \(t+1\) auxiliary masks share a coarse
witness at every coarse label after excluding those masks
and the palette. Let \(\nu\) be a probability law on those
masks. If every target in the support of a carry law
\(\eta\) is missing, then
\[
 \sum_{\chi|_H\ne1}|\widehat\eta(\chi)\widehat\nu(\chi)|^2
  \ \ge\ \left(\frac Mt-1\right)
          \sum_{\chi|_H=1}|\widehat\eta(\chi)\widehat\nu(\chi)|^2.
\]

In fact the support of \(\theta=\eta*\widetilde\nu\)
has at most \(t\) distinct lifts over each coarse label.
Given \(t+1\) values \(z_i=x_i-a_i\) over one label,
choose a common witness \(w\) for that label avoiding
the auxiliary masks \(a_i\) and the palette. If
\(z_i-w\in S\), then \(w+a_i+(z_i-w)\) represents the
missing \(x_i\). Thus the \(t+1\) distinct shifts
\(z_i-w\) would lie in \(H\setminus S\), which has only
\(t\) points. This proves the support bound.
By Cauchy–Schwarz in each fibre, the full collision of
\(\theta\) is at least \(1/t\) times the collision of its
coarse projection. Parseval gives the displayed inequality.

For example, if \(E\) is the set of incomplete coarse
labels, take \(\eta\) uniform on one missing target per
label. The principal term on the right is one and
twisted Parseval bounds the unweighted fine sum of
\(\eta\) by \((M-1)q/|E|\). Therefore
\[
 |E|\le
  \frac{t(M-1)}{M-t}\,q
  \max_{\chi|_H\ne1}|\widehat\nu(\chi)|^2 .
\]
Alternatively use the actual carry law and its
[frequency-prefix moments](ERDOS_404_RESULTANT_BRIDGE.md#high-fourier-moments-on-frequency-prefix-classes)
to seek a weighted upper bound below \(M/t-1\).

For \(S=\{0\}\) the palette uses zero sites and \(t=M-1\).
The common witness then has to avoid \(M\) auxiliaries.
A fixed auxiliary site pool within the deletion budget
satisfies this availability requirement, since all the
masks can be excluded simultaneously. A sufficient
Fourier upper bound for the actual carry law is
\(1/(M-1)\) on the sum on the left. The estimate on the
actual factorial mask laws is still needed.

**Proposition (A constant spectral bound suffices to obtain one full fibre).**
Work in a group \(G\) of order \(Mq\) with fine subgroup
\(H\) of order \(M>1\). Suppose an earlier mask family
covers the quotient \(G/H\). Choose its uniform law
\(\lambda\) on one representative per coarse label.
Use a disjoint reserve with any mask probability law
\(\rho\). Put
\[
  W_f=\sum_{\chi|_H\ne1}
            |\widehat\lambda(\chi)\widehat\rho(\chi)|^2.
\]
If \(W_f<1/(M-1)\), the actual combined mask support
contains a complete fine fibre. In particular it
suffices that \(\max_{\chi|_H\ne1}|\widehat\rho(\chi)|^2
<1/(M-1)^2\). The laws and bound can also be taken
in a local subgroup if the earlier support covers
one coarse coset within it and the reserve stays
in that subgroup.

The projection of \(\lambda*\rho\) is uniform, so
its coarse Fourier mass is one. On an incomplete
coarse fibre, Cauchy--Schwarz gives squared mass
at least \((1/q)^2/(M-1)\); on a complete fibre it
gives at least \((1/q)^2/M\). Parseval therefore bounds
the fraction of incomplete fibres by \((M-1)W_f\).
For the pointwise sufficient bound, the transversal
has \(Mq\sum_z\lambda(z)^2=M\), so its fine squared
mass is exactly \(M-1\).
The old-cover sites are used in this full fibre.
An application to the prescribed carry still needs
a matching coarse label or a further witness
compatible with the fibre masks.


### Pairwise witnesses for larger omitted sets

**Proposition (Pairwise witnesses and difference bounds for palette holes).**
In the fine-fibre collision test let \(T=H\setminus S\) be
the omitted shifts of the palette, and assume each auxiliary
mask is disjoint from the palette. It is enough to require
a common coarse witness for every collection of one or two
auxiliary masks if
every subset \(J\subset H\) with \(J-J\subset T-T\) has at
most \(K\) points. If all carries are missing, the weighted
fine sum is then at least \(M/K-1\) times the weighted coarse
sum.

Indeed take two possible values \(z_i=x_i-a_i\) of
\(\eta*\widetilde\nu\) above the same coarse label. Their
common witness \(w\) gives \(z_i-w\in T\), since a palette
choice would otherwise represent \(x_i\). Thus the
differences within every fibre lie in \(T-T\). Its cardinality
is at most \(K\), and Cauchy–Schwarz in each fibre followed
by Parseval gives the claim. This also applies to complex
weights on the legal mask support.

If \(T\) lies in a cyclic interval of \(t\) consecutive
fine values, with \(2t-1<M\), one may take \(K=t\). To see
this, translate a point of \(J\) to zero. All its other
points have representatives in \([-(t-1),t-1]\).
Whenever \(-u\) is present, \(1\le u\le t-1\), the
positive representative \(t-u\) is forbidden, since
their difference \(t\) is outside the allowed interval
of differences modulo \(M\). These exclusions are distinct.
If the image of the omitted set lies in such an interval
in a quotient of \(H\), the quotient cap is multiplied by
the size of the kernel.

More generally, put \(V=H\setminus(T-T)\) and suppose
it is nonempty. If \(|\sum_{v\in V}\chi(v)|\le L\) for
all nonprincipal characters \(\chi\) of \(H\), one may take
\[
                         K=\left\lfloor \frac{ML}{|V|+L}\right\rfloor .
\]
The indicator of \(J\) has zero quadratic form against
the adjacency operator with shifts in \(V\). On constants
the operator acts by \(|V|\), and on the orthogonal
complement its eigenvalues are at least \(-L\).
Decomposing the indicator into these two parts gives
\(0\ge |V||J|^2/M-L(|J|-|J|^2/M)\), which proves the bound.

**Proposition (Pairwise defects with a weighted compatibility error).**
Let \(G\) have order \(Q=qM\), let \(H\) be the fine
subgroup of order \(M\), and put \(V=H\setminus(T-T)\) for
the omitted shifts \(T\) of an independent fine palette.
Let \(L\) bound the absolute values of the nonprincipal
Fourier coefficients of \(1_V\) on \(H\). Draw two
independent carry and auxiliary mask pairs \((X,I)\)
and \((X',I')\) from the product of their probability laws.
Write \(Z=X-a_I,\ Z'=X'-a_{I'}\), where \(a_I\) is the
actual auxiliary value. Write \(\pi\) for the coarse
projection. For \(\pi Z=\pi Z'\), call the pair compatible
if a common witness at the coarse label
\[
             \pi Z+\pi(a_{I\cap I'})
\]
can avoid \(I\triangle I'\) and the palette sites.
Let \(\epsilon\) be the probability of incompatibility
conditioned on \(\pi Z=\pi Z'\), and let \(W_f,W_c\)
be the fine and coarse squared Fourier masses of \(Z\)
with the unnormalized transform. If every carry fails,
then
\[
                 L W_f \ \ge\ (|V|-M\epsilon) W_c .
\]
This test allows a prescribed probability of incompatibility
among the pairs that actually collide in the coarse quotient.

Indeed for a compatible pair choose the shared witness
\(w\) at the displayed label. Appending \(I\setminus I'\)
or \(I'\setminus I\) to \(w\) uses distinct sites.
The two fine residuals are
\(Z-w+a_{I\cap I'}\) and \(Z'-w+a_{I\cap I'}\).
They lie in \(T\) if both targets fail, so \(Z'-Z\notin V\).
In particular a robust prior witness can test compatibility
by the per-layer sizes of the symmetric difference,
regardless of the number of sites the masks share.

For the estimate let \(r_b(z)\) be the unnormalized
probability of \(Z\) at fine lift \(z\) above coarse label
\(b\), and \(\alpha_b=\sum_z r_b(z)\).
The quadratic form of the adjacency operator with shifts
in \(V\) on \(r_b\) is at least
\[
  |V|\alpha_b^2/M
    -L\left(\sum_z r_b(z)^2-\alpha_b^2/M\right).
\]
Its sum over \(b\) is the probability that \(Z'-Z\in V\).
Under failure this is at most
\(\epsilon\sum_b\alpha_b^2\).
Parseval gives \(W_c=q\sum_b\alpha_b^2\) and
\(W_f=Q\sum_{b,z}r_b(z)^2-W_c\), proving the claim.
For singleton omissions \(|V|=M-1\) and \(L=1\).
For the 204-hole calibration, \(|V|=35288\), \(M=66049\)
and \(L=950\). As one example, an overlap ratio below 36
is still sufficient there with \(\epsilon\le1/100\).
A growing-depth estimate on the conditional incompatibility
is a separate requirement.


### The size of an edge set needed for a cycle argument

**Proposition (Sparse auxiliary directions allow defects in every projected class).**
Consider only missing-target edge constraints whose
nonzero middle directions belong to a set \(D\) in
\(\mathbb Z/q\mathbb Z\). Assume there is no contradictory
constraint at middle direction zero. If \(L\mid q\) and
\[
                     q/L> 2|D|(L-1),
\]
then those edge constraints alone allow an assignment
of missing-target lifts in every class modulo \(L\).
Indeed choose one label in each class in turn. The
previous choices rule out at most \(2|D|(L-1)\) points
in the new class. The selected labels have no edges
between them, so arbitrary fine lifts satisfy every
constraint. This argument concerns the edge equations.
The actual defects of a factorial sumset still need
not realize these assignments.

At \(p=257\) with the wide scalar-buffer schedule,
\(\log_2 q=(\log_2 p)W/256+O_p(r)\) by Legendre's
formula. If the directions tested are induced by
signed differences using at most \(m\le W/384\)
physical sites, then
\[
 |D|\le\sum_{i\le m}2^i\binom Wi
        \le(m+1)(6\cdot384)^{W/384}
        <(m+1)2^{W/32}.
\]
Here \(2^i\binom Wi\le(6W/i)^i\), increasing in this
range. Since \(\log_2 257>8\), the gap in the exponents
implies the greedy criterion for every projection of
order \(p^{O(r)}\). Thus the entire system of cycles
on these directions permits defects in every projected
class, in the absence of a contradictory zero
direction or additional constraints.

For the adjacent recurrence, with full precision
\(F=J(W-1)+r\) and \(v_p(N)=r+s\), the exact relation
\(dw_d+w_{d-1}=Nw_d\) has valuation \(F+s-J(d)\).
Its two-digit middle displacement vanishes when
\(J(d)\le s+2\), and its fine displacement is nonzero
only for \(J(d)=s+1,s+2\). For a periodic palette
tested in the first fine digit, only \(J(d)=s+2\)
contributes. At an exact jump these are all within
the last \(3p\) sites. A full previous terminal cover
must have unbounded width even at these boundaries.
For fixed \(L\) and large \(r\), the support on the
last \(L\) sites agrees modulo \(p^{r-2}\) with
its integer specialization at zero, whose height
is less than \(3(L-1)!\). Hence reserving an entire
previous terminal window takes these adjacent edges
for all sufficiently large exact jumps. At
\(s\ge J(W-1)\), every exact zero-specialization
relation vanishes through full precision at the
boundary. Modular relations with nonzero specialized
constants are needed to use cycles there.

## A shorter buffer with an exponential allowance

**Proposition (Exponential defect allowance from a shorter scalar buffer).**
Fix \(p=257\) and choose \(\kappa=1/2\) or \(9/10\).
In the scalar-buffer hypotheses replace
\(\lfloor j/2\rfloor\) in the width envelope for
\(j\ge16\) by \(\lfloor\kappa j\rfloor\). For all
sufficiently large \(r\), uniformly at every positive
\(p^r\)-divisible boundary, there is an admissible
safe cut within \(W\le p^{\lfloor\kappa r\rfloor}\).
At a projected order \(Pp^c\) the buffer reaches
at least \(Pp^{c-\gamma s-O_p(\log(s+2))}\) distinct
compatible carries per target, with
\[
   P=p^{k'}=r^{\Theta(1)},\qquad
   c=\frac{199}{399}\kappa r-O_p(r^{49/50}),\qquad
   \gamma<1/10\,000.
\]
The available low and middle anchors are as in the
scalar-buffer theorem. With one earlier all-divisible
depth-\((r-2)\) terminal cover, any bound of
\(Pp^{\beta r}\) bad labels modulo \(K\), for a
constant \(\beta<(199/399)\kappa\), suffices for
the two-digit lift.

Set \(a=\lfloor\kappa r\rfloor\), \(\alpha=399/200\),
and replace the earlier nominal buffer length by
\[
       B_0=p\left\lfloor\frac{(p-1)a}{p\alpha}\right\rfloor.
\]
Keep \(s\) as the least exponent with \(p^s>B_0\),
and use the same search \(B\in[B_0-2L,B_0-L]\) on
the \(p\)-grid, with \(L=p\lceil r^{49/50}/p\rceil\).
The safe-cut count requires only that the total
reservation fraction is below \(1/100\),
\(\sum_{j\le h_0}U_j=o(L)\), and \(B+\ell_0\)
lies at least \(L-\ell_0\) below \(p^s\).
These all hold in either width envelope, with the
same \(h_0=\lfloor(21/20)\log_p r\rfloor\) and
the same logarithmic gap \(\ell_0\) between cuts.
In fact \((21/20)(9/10)=189/200<49/50\).
Depths above \(h_0\) exclude an \(o(1)\) fraction
of the start grid by the previous estimate. The
valuation gains are still independent of the start
on this grid because \(B+\ell_0<p^s\).

Write \(D=J(B)\) and \(k'=J(B+\ell_0)-J(B)>s\).
Then \(D=a/\alpha-\Theta_p(L)\) by the floor
counts. Compare sums now at
\(t=\lfloor\alpha D\rfloor\le a\).
At any first-differing layer of valuation \(e_j\)
this still gives \(t-e_j>s\), and the root-grid
probability is \(p^{s-t+e_j}\). Each of the early
first-difference terms has the same \(s\)-digit
scalar-prefix requirement as before. The bound
for their sum and the late terms is still
\(O_p(p^{-t+\gamma s+O_p(\log(s+2))})\), where
\(\gamma\) is the same prefix charge with the
chosen width envelope.

For the larger envelope, use
\(\max(pj,p^{\lfloor9j/10\rfloor})\le
pj+p^{\lfloor9j/10\rfloor}\) in that charge.
The exponential part of the sum is bounded using
\[
 \sum_{j\ge16}p^{\lfloor9j/10\rfloor-j}
                  =\frac{5}{p^2}+\frac{10}{p^2(p-1)} .
\]
Together with the linear part bounded earlier,
this gives \(\gamma<1/10\,000\), and
\(1/(p-1)+2\gamma<1/200\). The smaller envelope
keeps its stronger bound on \(\gamma\).
The number of free scalar digits is
\(D-G(B)+l\ge(2-1/(p-1)-2\gamma)D>\alpha D\).
Thus the diagonal remains negligible despite the
larger comparison precision. The previous
Markov and safe-cut intersection argument gives
a single placement with the required collision bound.

Comparing through \(p^t\) then yields at least
\(p^{t-D-\gamma s-O_p(\log(s+2))}\) distinct carries
by the common-class argument. Here
\(c=t-D-k'=(199/399)a-O_p(L)\).
All estimates use \(p^r\mid N\), including at
higher exact valuations. In the shortened fine
group, \(p^{k'+c}\mid K\) since \(k'+c<r-2\)
for large \(r\). The earlier depth-\((r-2)\) cover
still fits after the safe cuts, because
\(\lfloor\kappa r\rfloor-\lfloor\kappa(r-2)\rfloor\ge1\).
The number of bad labels therefore can grow
exponentially in \(r\) while remaining smaller
than the number of carried choices.

For a single omitted fine shift, the spectral
criterion now suffices with
\(\max_{\chi|_H\ne1}\rho(\chi)\le p^{\beta r}/q\).
The corresponding energy goal for the 104-site
law is \((257/104)(\log q-\beta r\log p)\).
This still requires an estimate on the actual
weights at growing precision.

### Depth-sixteen high-conductor calibration

**Proposition (Certified finite Fourier comparisons at the depth-sixteen conductor).**
Use \(p=257\), window \(W=1542\) and full conductor
\(p^{21}\) in units of \((N-W)!\). For the fair
binary law on the 88 terminal pre-cancellation sites,
there is a primitive frequency with energy less than
8 and squared Fourier amplitude greater than
\(0.0000724554714875\), at every \(p^{16}\)-divisible
boundary. Its \(p^5\) primitive aliases together
have mass greater than \(81\,000\,000\).

At the zero specialization use effective conductor
\(p^{16}\) and numerator
\[
                101740567466335849907307987949439837537.
\]
All 88 weights have valuation five in the full
normalization. In the last layer, the local ratios
modulo \(p^{16}\) are independent of \(N/p^{16}\).
The effective frequency at another boundary differs
by the inverse change of the common embedding unit.
It gives the same phases. The full conductor has
exactly \(p^5\) lifts of this effective frequency,
all primitive. This tests the fair law on the
physical sites; the guarded terminal catalogue is
a different mask law.

On the earliest layer let the 248 nonanchor sites
be available. At the zero specialization, the
[interval verifier](verify_erdos404_prime257_depth16_high_conductor.py)
compares the fair law on the first 104 available
sites with the law that first selects 104 out of 248
uniformly and then uses fair bits. Both have alias
multiplicity one. On the full primitive row
\(a=1+d p^{20}\), \(0\le d<p\), their certified
maximum squared amplitudes are bounded as follows.

| Auxiliary law | Upper bound on maximum in this row |
|---|---:|
| Fixed first 104 sites | \(4.20681081905\cdot10^{-43}\) |
| Uniform 104-site allocation | \(1.90797849476\cdot10^{-51}\) |
| Fair bits on all 248 nonanchor sites | \(1.50962923426\cdot10^{-113}\) |

The adaptive law has strictly lower amplitude at
132 row frequencies and strictly higher amplitude
at 125. All three bounds are on the displayed row.
The maximum over all primitive frequencies of
these earliest-layer laws remains unestimated.

The 248-site law is physically compatible with
the palette-free allocation. The nine ordinary
anchors of its layer fill the first digit, and
the trailing five-layer all-divisible depth-fifteen
cover completes the coarse precision \(p^{20}\).
The fair law on the remaining 248 sites satisfies
the strict one-digit pointwise threshold
\(p^{-20}/(p-1)^2\) on this entire tested row.

The replay evaluates the complex phases using
640-bit scaled integers. A Machin interval encloses
\(\pi\); quadrant reduction keeps the Taylor
arguments below one in absolute value. The
alternating remainder and the fixed-point recurrence
bound each phase coordinate. A fair bit contributes
\((1+\chi(w_j))/2\). For the adaptive law the
average product over size-\(k\) subsets of the first
\(j\) factors obeys the exact recurrence
\[
 A_{j,k}=\frac{j-k}{j}A_{j-1,k}
              +\frac{k}{j}\frac{1+\chi(w_j)}2 A_{j-1,k-1}.
\]
The verifier propagates a coordinate error bound
for these rounded updates before squaring.

~~~sh
python3 research/factorial/verify_erdos404_prime257_depth16_high_conductor.py --calibrate
~~~

## A one-digit lift without a separate fine palette

**Proposition (A squared Fourier defect bound without a fine palette).**
Let \(G=\mathbb Z/(qM)\mathbb Z\), with fine subgroup
\(H=\ker(G\to\mathbb Z/q\mathbb Z)\), \(M\ge2\).
Let \(\alpha\) be any law of legal anchor masks with
uniform projection modulo \(q\). Let \(\nu\) be a
law of masks on disjoint sites. Put
\[
       \mathcal D(\alpha,\nu)=
          \sum_{\chi|_H\ne1}|\widehat\alpha(\chi)|^2
                                      |\widehat\nu(\chi)|^2 .
\]
Then the sum support has at most
\[
              q(M-1)\mathcal D(\alpha,\nu)
         \ \le\ q(M-1)^2\max_{\chi|_H\ne1}|\widehat\nu(\chi)|^2
\]
incomplete labels modulo \(q\).

Indeed the law \(\lambda=\alpha*\nu\) gives each
middle row total mass \(1/q\). A row with any missing
point is supported on at most \(M-1\) points. By
Cauchy–Schwarz its contribution to the squared
distance to uniform is at least
\[
        \frac1{q^2}\left(\frac1{M-1}-\frac1M\right).
\]
The Fourier coefficients of \(\lambda\) on the
nonprincipal coarse characters are zero. Hence the
total squared distance to uniform is
\(\mathcal D(\alpha,\nu)/(qM)\) by Parseval. The
same argument for \(\alpha\) gives
\(\sum_{\chi|_H\ne1}|\widehat\alpha(\chi)|^2\le M-1\),
because the mass \(1/q\) in each row has squared
mass at most \(1/q^2\). This proves both estimates.

A single previous local cover supplies \(\alpha\)
by choosing one physical anchor mask per middle
label. Independent anchor choices in disjoint
valuation blocks also work, since at each block
the preceding choices just translate its target.
The first inequality permits large coefficients
of \(\nu\) where the anchor law already contracts.
It also applies to a mixture of legal sum laws
obtained from different anchor allocations. In
this case replace \(\mathcal D(\alpha,\nu)\)
by the fine squared Fourier mass of the mixture,
which by convexity is at most the mean of the
individual masses.

For the factorial allocation, let \(P\) be the
low projection and \(K\) the full coarse cutoff.
One may take the joint low and middle anchors as
\(\alpha\) on the group of order \(Q=MK\), with
uniform projection modulo \(K\). With the
exponential carry allowance \(Pp^{\beta r}\),
a sufficient global estimate is
\[
     \mathcal D(\alpha,\nu)
          \le\frac{Pp^{\beta r}}{K(M-1)} .
\]
For \(M=p\), a stronger sufficient estimate uses
fair bits on the remaining fixed sites. If the
sum of their phase energies at each primitive
character is at least
\[
        \log(K/P)-\beta r\log p+2\log(p-1),
\]
then the maximum-coefficient bound suffices.
In an ordinary layer the reserved nine-site
anchor leaves 248 possible fair bits. The target
energy per site of the window, at leading order
for an exponentially wide window, is now
\(\log(p)/(p-1)\), about \(0.02167\) at \(257\).
The physical allocation uses no separately
reserved high palette. It still requires a
uniform estimate on the actual factorial phases
or on their weighted fine Fourier mass.

**Proposition (Unrounded widths leave one fine digit).**
Use \(p=257\). At each smaller depth \(j\le15\)
use the previous width bound \(pj\). At \(j\ge16\)
take either of the width envelopes
\[
 U_j=\max(pj,p\lceil p^{0.9j-1}\rceil)
      \quad\text{or}\quad
 U_j=\max(pj,p\lceil p^{j-1}/j^4\rceil).
\]
Assume the smaller covers and the all-divisible
terminal cover at depth \(r-1\) in the chosen
envelope. At every \(p^r\)-divisible boundary the
scalar buffer and one previous terminal cover
can leave just one fine digit, with cutoff
\[
                   K=p^{J(N-1)-J(C)+r-1},\qquad Q=pK .
\]
For sufficiently large \(r\) there is a cut
within \(W\le U_r\) tolerating \(Pp^{\beta r}\)
bad labels at this cutoff for any fixed
\(\beta<597/1330\) in the first envelope or
\(\beta<239/479\) in the second.

Write \(a=\lfloor\log_p U_r\rfloor\) and use
the shorter-buffer construction, with comparison
factor \(\alpha=399/200\) in the first envelope
and \(479/240\) in the second. Use margins
\(L=p\lceil r^{49/50}/p\rceil\) and
\(p\lceil r/(p\log r)\rceil\), respectively.
For the larger depths in the safe-cut count
take \(h_0=\lfloor(21/20)\log_p r\rfloor\) in
the first envelope and
\(\lfloor\log_p(r\log r)\rfloor\) in the second.
In the latter case the geometric growth of
\(p^j/j^4\) gives
\(\sum_{j\le h_0}U_j=O_p(h_0^2+r/\log^3 r)=o(L)\).
The first envelope uses the earlier exponent
\(189/200\) in this check. Also
\(r/p^{h_0}+\sum_{j>h_0}U_j/p^j=o(1)\) in both cases.

Use the \(p^s\)-grid of widths up to \(U_r\).
A residue class of this grid modulo \(p^b\),
\(s\le b\le a\), has at most \(2p^{s-b}\) of
the grid points, because it contains at least
one full period. Thus the unsafe-placement
estimate and the Hensel collision estimate incur
at most a fixed factor of two. This includes
interior endpoints of depth \(a\), now possible
when \(W\) exceeds \(p^a\). As before discard
\(W<U_r/4\). The previous terminal window then
takes at most \(4p^{-0.9}+o(1)\) of the lookback
in the first envelope and \(4/p+o(1)\) in the
second. In particular it fits after the cuts
regardless of rounding at an individual depth.

For the prefix charge the tail
\(\sum_{j\ge16}p^{-j}(U_j-pj)_+\) is bounded
in the first envelope by
\[
    \frac{(7/12)^{16}}{1-7/12}+\frac1{p^{14}(p-1)}
\]
using \(p^{-1/10}<7/12\). In the second,
replace its first term by
\(16^{-4}+(3\cdot16^3)^{-1}\) by integral
comparison. These bounds give a total
reservation fraction below \(1/100\). In the
prefix charge formula they give
\(\gamma<0.000437460\) and \(\gamma<0.000097997\),
respectively, so \(2-1/(p-1)-2\gamma>\alpha\)
in each case. The diagonal is negligible at
comparison \(t=\lfloor\alpha D\rfloor\le a\).
The remaining collision and common-class
arguments give extra carry digits
\[
    c=(1-\alpha^{-1})a-O_p(L).
\]
Here \(a=0.9r+O(1)\) or
\(a=r-4\log_p r+O(1)\), yielding the two
stated exponents. All factorial valuation
comparisons remain valid since \(U_r<p^r\).

Together these propositions reduce this
one-copy induction route to a single uniform
fine spectral estimate on compatible, disjoint
factorial supports. It concerns only the
primitive conductor when \(Q=pK\).

### More carry choices from increasing scalar precision

**Proposition (Increasing scalar precision gives a larger one-digit defect allowance).**
In the preceding two width envelopes, the comparison
can be made so that the extra carry digits satisfy
\[
        c=\tfrac{57}{100}a+O_p(L),\qquad
        a=\lfloor\log_p U_r\rfloor ,
\]
with the same polynomial fractional loss and one
previous all-divisible depth-\((r-1)\) cover.
In particular any bad-label budget \(Pp^{\beta r}\)
with fixed \(\beta<513/1000\) in the first envelope,
or \(\beta<57/100\) in the second, suffices.

Use the same safe cuts with
\(B_0=p\lfloor43(p-1)a/(100p)\rfloor\),
so \(D=J(B)=0.43a-O_p(L)\), and now take the
comparison precision \(t=a\). Keep the anchor
packet and the protected covers exactly as before.
For unprotected layer \(i\), let \(e_i\) be its
starting valuation and \(g_i\le5\) be its outgoing
jump. Use the existing independent scalar packet
at the formal local start \(-p\), selecting a uniform
scalar label modulo \(p^{\max(d,g_i+1)}\). Take
\(d=2,3,4,5,6\) in the successive ranges of
\(e_i/a\) cut at \(0.34,\ 0.385,\ 0.40,\ 0.41\).
All of these labels occur in the certified six-digit
packet.

Here is the root estimate for the later stages.
After dividing out the common prefix, write \(R(X)\)
for the signed difference with first differing
layer at relative offset \(n_i\). Put \(b=t-e_i\).
If a collision is possible on the \(p^s\)-grid,
then \(R(0)=0\bmod p^s\). At \(X_*=-n_i-p\)
every term after this layer vanishes exactly,
because it includes the factor \(X+n_i+p\).
The remaining value is the difference of the
two distinct scalar labels at \(-p\).
Thus \(R(X_*)\ne0\bmod p^{j_0}\) with
\(j_0=\max(d,g_i+1)\), and \(v_p(X_*)=g_i\).
Some coefficient \(R_k\) of positive degree
satisfies \(v_p(R_k)+g_i k<j_0\).
One has \(k\le d-1\), and
\(v_p(R_k)+sk\le(d-1)s\): for \(j_0=d\) this
follows from \(g_i\ge1\); for \(j_0=g_i+1>d\)
one must have \(k=1\) and \(R_1\) a unit.

Divide \(R(p^s Z)\) by the common coefficient
power \(p^v\). Then \(s\le v\le(d-1)s\)
and the largest index \(k_0\) with a unit
coefficient is at most \(d-1\). If it is zero
there is no root. Otherwise the \(k_0\)-th
divided difference at distinct integral points
is a unit: the coefficient of degree \(k_0\)
enters unchanged, and each higher monomial has
an integral divided difference with a coefficient
divisible by \(p\). If \(k_0+1\) roots lay in
distinct classes modulo
\(p^{\lceil(b-v)/k_0\rceil}\), the interpolation
formula would instead make that difference
divisible by \(p\). Indeed each product of
\(k_0\) pairwise denominators would have valuation
less than \(b-v\). Hence the relative root count
on the start grid is at most
\[
           2(d-1)p^{s-(t-e_i)/(d-1)} .
\]
The modulus of each root class in \(Z\) is at
most \(p^{a-s}\), since \(v\ge s\), so the
unrounded grid count applies.

For the first stage the simple-root and
scalar-prefix estimates still apply. The
valuation interval needed for the additional
\(s\) forced digits is within the first stage
whenever \(i\le2s\). The later-index part of
that stage uses the previous geometric bound
with the prefix agreement probability. For
stages \(d\ge3\), let \(\mathcal L(e)\) be the
number of free digits before valuation \(e\).
The prefix charge bounds the number of valuation
levels without an active start by \(\delta e\),
where \(\delta=1/(p-1)+\gamma<0.0044\).
If every valuation level were active, integrating
the successive rates \(2,3,4,5,6\) would give an
ideal digit count. The actual count is at least
that ideal minus \(6\delta e+O(1)\).
The probability of prior agreement is
\(p^{-\mathcal L(e)}\). At the successive
stage starts the lower bounds for
\((\mathcal L(e)+(a-e)/(d-1))/a\),
before the \(O(1/a)\) rounding loss, are
\(1.001024,\ 1.009836,\ 1.01444,\ 1.032176\).
They increase within each stage. The last
stage gives \(\mathcal L(D)/a>1.03\) for large
\(r\). Thus the late collisions and the
diagonal are negligible compared with the
earlier collision bound.

The same safe-grid averaging, and the same
common-class selection of carried sums, now
give at least \(p^{a-D-\gamma s-O_p(\log(s+2))}\)
distinct carry projections. Subtracting the
low projection digits \(k'=O_p(\log r)\)
leaves the displayed \(c\). Every factorial
comparison still holds throughout the
all-divisible boundary classes.

**Proposition (A short exposed block cannot supply the terminal correction).**
At depth \(r\), suppose the terminal cover ends a
distance \(\ell\) or more after all auxiliary sites
in a single block of reverse indices
\(\ell\le d\le m\). Assume \(1\le\ell\le m<W<p^r\).
At a boundary divisible by \(p^{r+J(W-1)}\),
a nontrivial switch at the one-digit cutoff in
this block requires
\[
        (m-\ell)\log_p m>J(m)+r-1-\log_p 2 .
\]
At the first boundary \(N=p^r\) and for \(W=o(p^r)\),
the corresponding necessary bound is
\((m-\ell)r>J(m)+r-1-\log_p 2\).

Divide the weights in the block by \((N-1-m)!\).
At the more divisible boundary they specialize
through full precision to
\((-1)^{m-d}m!/d!\). The signed difference has
absolute height less than \(2m!/\ell!\).
To give a shift it must be nonzero and divisible
by \(p^{J(m)+r-1}\), which gives the first
inequality. At \(N=p^r\) the same normalized
weights are products of positive factors less
than \(p^r\), and their sum is less than
\(2p^{r(m-\ell)}\) since the ratios exceed two.
This gives the other inequality.

The same calculation controls the spectrum of
an arbitrary law on masks in the block. Choose
a primitive frequency that removes the unit of
the common factorial multiplier. In the more
divisible case all mask phases then lie on an
arc of length at most
\(2\pi\cdot 2m!/(\ell!\,p^{J(m)+r})\).
If \(m-\ell=o(m/\log m)\), this arc shrinks and
the Fourier magnitude tends to one. In
particular, assigning only a short block
outside an exponentially wide reserved suffix
cannot establish the required uniform spectral
bound. The argument allows separated auxiliary
sites with a large total span.

**Proposition (Separated auxiliary blocks give no edges between actual carry labels).**
Let \(p^r\mid N\) and \(A=N-W\ge2\), with \(W<p^r\).
In units of \(A!\) write the weights as
\[
 F_i(N)=\prod_{j=1}^i(N-W+j),\qquad F=J(W-1)+r.
\]
The buffer ends at \(C=A+B\), with \(0\le B<W\).
Put \(D=v_p(F_B(N))\)
and \(U=F_B(N)/p^D\).
Write \(S_I\) for the value of a buffer mask \(I\) on
offsets \(0,\ldots,B-1\). Compatible buffer masks have
\(S_I\equiv X_0\bmod p^D\) for the given target \(X_0\).
Their carry is \(y_I=U^{-1}(X_0-S_I)/p^D\bmod p^{F-D}\).
Use middle modulus \(K=p^{F-D-h}\), where \(1\le h<F-D\).

Allow auxiliaries on offsets \(B,\ldots,m\) and at
any later offsets of valuation at least \(g\) in
units of \(A!\), with \(B-1\le m<W\) and \(1\le g\le F-h\).
Suppose \(N_0\equiv N\bmod p^g\) is an integer with
\[
       3\le |N_0-W+i|\le R \quad(1\le i\le m),
                  \qquad 4R^m<p^g .
\]
The compatible buffer masks give distinct middle
labels. No difference between two distinct such labels
can be an auxiliary difference modulo \(K\).
An auxiliary difference with middle label zero
must use identical masks on offsets \(B,\ldots,m\).

Multiply a proposed difference equality by \(p^D U\).
With a suitable sign convention it requires
\[
 S_I-S_{I'}-\sum_{i\ge B}\delta_i F_i(N)
              \equiv0\pmod{p^{F-h}},
          \qquad \delta_i\in\{-1,0,1\}.
\]
Reduce modulo \(p^g\). The later terms vanish and
the early terms specialize at \(N_0\). The signed
coefficient vector on offsets through \(m\) is
ternary because the buffer and auxiliary sites are
disjoint. In fact distinct ternary vectors on
these offsets have distinct values modulo \(p^g\).
Their difference has coefficients of magnitude at
most two, so growth by a factor at least three
gives strict dominance of the last nonzero term,
and absolute value less than \(4R^m\).
The proposed equality therefore forces agreement
of the buffer and early auxiliary masks.

If \(t\) additional sites are allowed in the intervening
interval, the graph on the actual carry labels with
these auxiliary directions has degree at most \(3^t-1\).
For a fixed buffer mask and fixed signed vector on the
extra sites, reduction modulo \(p^g\) prescribes the
early signed vector uniquely. It determines at most one
other buffer mask. The all-zero intervening vector gives
no edges. An independent set contains at least a
fraction \(3^{-t}\) of the actual compatible labels.
A direction with middle label zero may still give
a fine correction.

At the first boundary \(N=p^r\), take \(N_0=N\) and
\(R=p^r\) for an exponential width \(W=o(p^r)\).
At a boundary divisible by \(p^g\), take \(N_0=0\)
and \(R=W\) when \(m\le W-3\).
For either choice, \(B=O_p(r)\), fixed \(h\), and any
fixed \(0<\eta<1\), one may include early auxiliary
sites through \(m=\lfloor\eta W/[4(p-1)r]\rfloor\)
and arbitrary later sites from \(\lceil\eta W\rceil\).
Take \(g=\lfloor\eta W/(2(p-1))\rfloor\).
The late sites have valuations at least
\(\eta W/(p-1)+O_p(r)\) by Legendre's formula and
the valuation identity \(v_p(N-i)=v_p(i)\).
The height inequality holds for all sufficiently
large \(r\). Thus this obstruction permits many
auxiliary masks and retains the actual buffer labels.

**Proposition (A primitive Fourier outlier suppressed by an independent layer).**
At \(p=257\) and \(W=10p=2570\), use \(r=16\) and
\(N=p^{16}u\), where \(u=77845938229076950718\)
is a unit. The depth-sixteen modulus in units of
\((N-W)!\) is \(Q=p^{25}\), with coarse cutoff \(K=p^{24}\).
Let \(\nu_0,\nu_1\) be independent fair-bit laws on
the 248 nonanchor sites of the first and second
ordinary layers. Both allocations are disjoint from
the nine anchors in each layer and the trailing
depth-fifteen cover. At the primitive numerator
\[
 a=1720785906052565905912263808544637873656532594042593490031954
\]
the certified bounds are
\[
 767<K(p-1)^2|\widehat\nu_0(a)|^2<768,\qquad
 K(p-1)^2|\widehat\nu_0(a)\widehat\nu_1(a)|^2<10^{-150}.
\]
The first-layer law fails the one-digit sufficient
test based on the maximum coefficient with defect
budget one. The second layer suppresses this
particular exception. The two-layer assertion
concerns the displayed frequency.

The [fixed-point verifier](verify_erdos404_prime257_depth16_high_conductor.py)
forms the actual factorial products at the stated
boundary and encloses each squared Bernoulli
factor as in the six-layer comparison. It multiplies
the intervals for the two layers before rounding
to retain the bound at the smaller scale.

## Independent early-layer corrections at 257

**Proposition (A repaired two-digit palette in the 1799-term window).**
Let \(p=257\), \(W=7p\), and \(p^{16}\mid N\). Normalize by
\((N-W)!\). The first ordinary layer has a palette on its
248 nonanchor sites whose sums are \(p^{12}z\bmod p^{14}\)
for 65,943 distinct \(z\bmod p^2\). The 106 omitted shifts
have no pair at difference \(1\) or \(245\). Two masks on the
second ordinary layer, also avoiding its anchors, have a common
lower class modulo \(p^{12}\) and upper difference \(245\).
In combination with those anchors and the trailing five-layer
depth-fourteen cover, these sites cover modulo \(p^{14}\).

Every normalized weight is an integer polynomial in \(N\).
Modulo \(p^{14}\) it specializes at \(N=0\) throughout these
boundary classes. The
[retained masks](erdos404_prime257_width1799_earlier_palette_masks.txt.xz)
and [archive lines 153 and 121](erdos404_prime257_depth16_mixed_auxiliary_masks.txt)
are checked by exact modular products. The two archive masks
agree modulo \(p^{12}\) in class \(7753103798783828362774775832\).
The two sets of omitted shifts separated by \(245\) are
disjoint, so the pair of translations covers the fine group.
The verifier checks both sets of nine ordinary anchors up to
\(p^2\). The [trailing uniform cover](ERDOS_404_DENSE_PRIMARY_FIBRES.md)
supplies multiples of \(p^2\) modulo \(p^{12}\), since the
normalization multiplier to the third layer has valuation two.
After accounting for the common class of the second-layer masks,
choose anchors and trailing masks for the target modulo \(p^{12}\).
The palette and the binary choice supply the two remaining digits
with disjoint sites.

**Proposition (A uniform two-layer promotion modulo the sixteenth power).**
In the \(1799=7p\)-term normalization at \(p=257\),
there are disjoint families on the first two layers
whose paired sums realize every \(p^{14}z\bmod p^{16}\)
for \(z\bmod p^2\), uniformly at all boundaries divisible
by \(p^{16}\). Both families avoid the ordinary anchors
of their own layers. The first is drawn from the existing
65,943-mask bank modulo \(p^{14}\); the second is newly
constructed. Each selected pair has both of its
values divisible by \(p^{12}\).

The [exact replay](verify_erdos404_prime257_width1799_promoted_palette.py)
evaluates both constituent masks in the \(7p\)-term units.
The stored first-layer labels are looked up in the
[earlier bank](erdos404_prime257_width1799_earlier_palette_masks.txt.xz),
and each [paired certificate row](erdos404_prime257_width1799_promoted_palette_masks.txt.xz)
supplies one second-layer mask. Matching opposite labels
modulo \(p^2\) after division by \(p^{12}\) promotes the
guard to \(p^{14}\), with the resulting quotient checked
modulo \(p^2\). The replay checks every pair and site
exclusion. The normalized weights are integer polynomials
in \(N\), so their values modulo \(p^{16}\) are their
constant values at every allowed boundary. The support
is thus uniform. The two-digit promotion is at precision
\(p^{16}\); the full depth-sixteen lift in the \(7p\)-term
normalization is at precision \(p^{22}\).
These second-layer masks can use sites of the
three-step reserve in the \(6p\)-term normalization.


The Cartesian product of the two retained banks has
at most 13 physical mask pairs in any class modulo
\(p^{16}\), even allowing nonzero lower complements.
The maximum is one at lower complement zero.
To replay this bound, [the counter](verify_erdos404_promoted_alternative_classes.cpp)
uses the verified residues divided by \(p^{12}\).
For each low target modulo \(p^2\), a second-bank
value has at most one matching first-bank value,
because the earlier bank has unique low labels.
The counter groups the resulting high labels,
including the integer carry from the low digits.
This covers all complementary classes of the
retained banks, so the two banks alone can give at
most 13 distinct next-digit lifts in any one
\(p^{16}\) fibre. Further promotion needs
additional masks.

~~~sh
g++ -std=c++20 -O3 -fopenmp research/factorial/verify_erdos404_promoted_alternative_classes.cpp -o /tmp/erdos404-bank-count
python3 research/factorial/verify_erdos404_prime257_width1799_promoted_palette.py --residues | /tmp/erdos404-bank-count
~~~


With [22 selected masks on the fourth layer](erdos404_prime257_width1799_promotion_late_shifts.txt),
the same two retained banks jointly cover all four
digits above \(p^{12}\) modulo \(p^{16}\).
The verifier checks each fourth-layer value as
\(p^{14}\) times its stored shift and checks its
anchor exclusions. Thus the shifts translate only
the upper two digits in the units of \(p^{12}\).
In each low-two-digit class the counter first forms
the actual high support of the two banks, whose
smallest size is 41,350. It rotates that row by
each of the 22 verified shifts and checks the
union of all translations. All \(p^2\) rows are
complete. This uses the Cartesian product of the
two banks at the lower guard, where each pair is
still an alternative within its own layer. The
fourth-layer masks are compatible with these two
banks; they may overlap their old outer-palette
role.


**Proposition (An early switch at the full depth-sixteen cutoff).**
In the same window, take \(N=p^{16}u\). Two fixed masks on
the first ordinary layer, disjoint from all later sites and
from the nine anchors of the first layer, have signed difference
\[
 p^{16}\cdot129215844579380\,(u-103447163968772)\pmod{p^{22}}.
\]
The slope after division by \(p^{16}\) is a unit. The
difference has exact valuation 20 when
\(u\equiv4265820260\bmod p^4\) except when
\(u\equiv300913807528\bmod p^5\). It has exact valuation 21
on this latter progression except when
\(u\equiv103447163968772\bmod p^6\). At
\(u=300913807528\) the last digit of the difference
is \(198\). The signed constant and derivative are verified
directly. Taylor terms of degree at least two are divisible
by \(p^{32}\), so the verified affine expression determines
the valuations over the stated progressions.

From the repository root, replay both propositions with

~~~sh
python3 research/factorial/verify_erdos404_prime257_width1799_depth16_earlier_palette.py
~~~

The [generator](generate_erdos404_prime257_width1799_depth16_earlier_palette.cpp)
takes an output mask path. The retained catalogue came from
seven processed strips with 416,149 root matches, using GCC
13.3.0 with `-std=c++20 -O3 -march=native -pthread -Wall -Wextra`.
The generated text has SHA-256
`39fb66643d9edd212cbd0f3494374abe9eea6c5c0ce60475a71526a8b3000efc`.
The repaired palette is a lower-precision calibration. At full
depth-sixteen precision \(p^{22}\) the two-digit guard is
\(p^{20}\), and a uniform palette at that guard remains open.

## Carry weights within frequency fibres

**Proposition (A pointwise carry test using exact alias averages).**
Let \(G=\mathbb Z/Q\mathbb Z\), \(Q=pK\), and take \(L\mid K\)
and \(H=Q/L\). Let \(\alpha_0\) be a law on legal early masks
with uniform projection modulo \(L\). On disjoint sites
let the later mask law have values in \(L G\), and let
\(\lambda_1\) be its law after division by \(L\), on
\(\mathbb Z/H\mathbb Z\). Assume \(\lambda_1\) is uniform
modulo \(H/p\). If the set \(\mathcal B\) of compatible
terminal carries is distinct modulo \(L\), then a
sufficient condition for at least one of its members
to have an actual terminal representation is
\[
        \sum_{\substack{t\bmod H\\p\nmid t}}
             |\widehat\lambda_1(t)|
                  < \sqrt{|\mathcal B|/L}.
\]

Put \(\eta\) uniform on \(\mathcal B\). The correlation
of the terminal law with \(\eta\) is positive if the
nonprincipal Fourier contribution has magnitude less
than the principal contribution. The terminal law is
uniform modulo \(K\), so only primitive characters and
the principal character contribute. Group the primitive
frequencies by \(a\equiv t\bmod H\). Orthogonality of
the \(L\) lifts gives
\[
  \sum_{a\equiv t\bmod H}|\widehat\alpha_0(a)|^2\le1,
  \qquad
  \sum_{a\equiv t\bmod H}|\widehat\eta(a)|^2
                    =L/|\mathcal B|.
\]
For the first inequality only pairs of mask values in
the same class modulo \(L\) survive, and their signed
contribution is bounded by the squared mass \(1/L^2\)
of that class times \(L\). For the second, the carries
have no surviving off-diagonal pairs. The factor
\(\widehat\lambda_1(t)\) is common to the lifts. Applying
Cauchy–Schwarz in each fibre gives the claimed absolute
bound. The factor \(1/\sqrt{|\mathcal B|}\) uses the
actual carry set even when its lifts inside \(G\) vary.

There is an exact residual formulation. Draw \(y\) from
\(\eta\), then draw \(x\) from \(\alpha_0\) conditioned
on \(x\equiv y\bmod L\). Write \(\eta_{\rm res}\) for the
law of \((y-x)/L\bmod H\). Orthogonality gives
\[
 \widehat\eta_{\rm res}(t)
      =\sum_{a\equiv t\bmod H}
                     \widehat\eta(a)\overline{\widehat\alpha_0(a)}.
\]
The two-terminal-law correlation with \(\eta\) is
\(1/L\) times the correlation of \(\lambda_1\) with
\(\eta_{\rm res}\). In particular \(|\widehat\eta_{\rm res}(t)|\le1\)
always. The unweighted Cauchy bound above improves the
bound obtained by ignoring the original carry distribution
in the alias sum, but the trivial residual bound one
already gives the ordinary inversion threshold
\(\sum_{p\nmid t}|\widehat\lambda_1(t)|<1\). Further
savings require dispersion of the residual carries or
an additional reservoir.

More generally, on any frequency fibre of this form,
a probability law on lifts with mass at most \(A/L\)
per lift has carry-square expectation at most \(A/|\mathcal B|\).
There is an exact weighted version for a third law \(\rho\)
on independent physical sites. Suppose no difference of two
distinct carries is a difference of two \(\rho\)-support
points modulo \(L\). Expanding both squares shows that
\[
 \sum_{a\equiv t\bmod H}|\widehat\rho(a)|^2|\widehat\eta(a)|^2
       =\frac{1}{|\mathcal B|}
          \sum_{a\equiv t\bmod H}|\widehat\rho(a)|^2.
\]
Orthogonality forces a match of the two differences modulo
\(L\), and the hypothesis leaves only diagonal carry pairs.
Thus, after adding this reservoir, a sufficient test is
\[
 \sum_{p\nmid t}|\widehat\lambda_1(t)|
       \left(\sum_{a\equiv t\bmod H}|\widehat\rho(a)|^2\right)^{1/2}
       <\sqrt{|\mathcal B|}.
\]
The separated-block calculation above gives the no-match
condition for certain actual factorial
reservoirs with \(L\) equal to the middle modulus of that
calculation. This supplies exact damping on those allocations.
The unweighted mass of the remaining laws still enters the test.

The following obstruction shows why a count of exceptional
prefixes alone cannot replace a bound on the distribution of
their lifts.

**Proposition (Two exceptional frequencies can miss the entire actual carry set).**
Fix \(p=257\). Use \(A=N-W\ge2\) and a buffer on offsets
\(0,\ldots,B-1\), where \(B=O_p(r)\), \(p^r\mid N\),
and \(W<p^r\) grows exponentially with \(r\).
In units of \(A!\) write
\[
 F_i(X)=\prod_{j=1}^i(X-W+j),\quad F=J(W-1)+r,\quad
 D=v_p(F_B(N)),\quad U=F_B(N)/p^D.
\]
Take \(Q=p^{F-D}\), \(K=Q/p\), and let \(\mathcal B\)
be any nonempty collection of actual compatible carries
distinct modulo \(K\). At \(N=p^r\), or at
\(N\equiv0\bmod p^F\), every prescribed primitive
prefix modulo \(p^b\) for \(b=O(r)\) admits a lift \(a\)
for which all the carries have phase differences
\[
    |e^{2\pi i a(y-y')/Q}-1|
              \le \delta=p^{-F+O_p(r^2)}
              \qquad(y,y'\in\mathcal B).
\]
There exists a coarse-uniform law that misses every
carry, with absolute Fourier mass off its principal
character and \(\pm a\) at most \(p^{-2F+O_p(r^2)}\).
This is a countermodel for tests using arbitrary
coarse-uniform laws.

For prefix \(t\bmod p^b\), choose the integer
\(0<n<p^b\) satisfying \(Un\equiv t\bmod p^b\), and
set \(a=Un\bmod Q\). With \(S_I\) the buffer sum, the
carry is \(y_I=U^{-1}(X_0-S_I)/p^D\bmod Q\).
Thus the character on \(y_I-y_{I'}\) is
\[
              \exp\bigl(-2\pi i n(S_I-S_{I'})/p^F\bigr).
\]
At the first boundary the integer difference has
height at most \(B p^{rB}\). In the overdivisible
case specialize the polynomials at zero modulo \(p^F\);
the congruent difference has height at most \(BW^B\).
This proves the phase bound.

Fix \(y_*\in\mathcal B\). The nonnegative law
\[
             \lambda_0(x)=
       \frac{1-\Re \exp(2\pi i a(x-y_*)/Q)}{Q}
\]
is uniform modulo \(K\) and supported in Fourier space
on \(0,\pm a\). Its mass at any \(y\in\mathcal B\)
is at most \(\delta^2/(2Q)\). Move this mass to \(y+K\).
That destination is outside \(\mathcal B\), so the new
law \(\lambda\) has every required carry missing and
the same coarse projection. The sum of the Fourier
errors is at most \(Q\) times the \(\ell^1\) norm of the
change in physical space, hence at most \(|\mathcal B|\delta^2\).
Here \(|\mathcal B|\le 2^B=p^{O_p(r)}\).
The example also works with \(2^T\) integer counts in
each coarse row, keeping zero counts on the
missing carries. On each row, subtract one for each
positive cell from the budget, round its probabilities
to counts with that budget, then restore one at each
positive cell. This changes the conditional law in
\(\ell^1\) by at most \(3p\,2^{-T}\). Taking \(T=25F\)
makes the added Fourier error \(O(p^{-2F})\).

Signed interpolation on the carries also has a
conditioning cost. Any weights summing to one and
killing both characters \(\pm a\) must have
\(\ell^1\) norm at least \(2/\delta^2\). Indeed their
weighted sum of \(1-\Re \exp(2\pi i a(y-y_*)/Q)\)
is one, and each summand before weighting is at most
\(\delta^2/2\).

There is a coarser sufficient spread condition for actual lift
laws. After the same rescaling by \(U\), the carry-square
function is a trigonometric polynomial with frequencies
\((S_I-S_{I_*})/p^D\), using specialized sums in the overdivisible
case. They are distinct integers of height \(H_B=p^{O_p(r^2)}\).
The function has integral \(1/|\mathcal B|\) and Lipschitz
constant at most \(4\pi H_B\) on the real circle. Partition
the circle into \(M\ge H_B|\mathcal B|\) equal intervals.
If an actual lift law assigns each interval mass at most
\(C/M\), its carry-square expectation is \(O(C/|\mathcal B|)\):
sum cell suprema, each bounded by its mean plus the
Lipschitz constant divided by \(M\). This only asks for
spread on \(p^{O_p(r^2)}\) real intervals at exponential
width. The actual weighted factorial lift laws still
need this or another complementary estimate.

## Growing thin fibres with one previous cover

Let \(G=\mathbb Z/(pq)\mathbb Z\), \(q=p^m\), \(m\ge1\),
and \(\pi:G\to\mathbb Z/q\mathbb Z\). Let \(2\le k\le p\).
The fibre of a set at \(x\) means its inverse image above
\(x\) under \(\pi\). Call an output fibre small if it has fewer than
\(k\) elements.

### A full last transversal

**Proposition (Few fibres with fewer than one lift per reservoir).**

Suppose \(A_1,\ldots,A_{k-1}\) and \(C\) are nonempty,
\(|\pi(A_i)|\ge q-b_i\), and \(\pi(C)=\mathbb Z/q\mathbb Z\).
Put \(B=\sum_{i<k}b_i\) and assume \(B+k-2<q\).
Then \(A_1+\cdots+A_{k-1}+C\) has at most
\[
                         \max\{1,\,2(B+k-2)\}
\]
small output fibres. One may replace \(C\) by a transversal,
since enlargement cannot increase the defect count.

If there is a small output fibre \(x_0\), every fibre of
\(S=A_1+\cdots+A_{k-1}\) has at most \(k-1\) elements.
A nontrivial stabilizer of \(S\) would contain the order-\(p\)
fine subgroup. This would give at least \(p\) elements in each
nonempty fibre, so \(S\) is aperiodic. The two-set form of [Kneser's theorem](https://arxiv.org/abs/1303.3539v1),
Theorem 1 in DeVos's proof, gives the iterated bound below. Every intermediate sum has trivial
stabilizer, since a period of an intermediate sum would be a period
of \(S\).
\[
           |S|\ge (k-1)q-B-k+2.
\]
At most \(e\le B+k-2\) fibres of \(S\) have fewer than \(k-1\)
elements. Call the other fibres good. They are nonempty by
the hypothesis. Every small output fibre has exactly \(k-1\)
elements, since it receives a translate of each good \(S\)
fibre.

Write \(c(t)\) for the element of \(C\) over \(t\), and let
\(T_d\) be the output fibre over \(x_0+d\) for a small output.
For every good \(S\) fibre over \(z\) we have
\(T_d=S_z+c(x_0+d-z)\) by equality of the cardinalities.
In particular \(T_d=T_0+\delta_d\). This translation is
unique, since a period of \(T_0\) would have to be fine and
its nonempty size is \(k-1<p\).
Let \(E=\{x_0-z:S_z\ \text{is not good}\}\). Then for
each small displacement \(d\),
\[
             c(t+d)-c(t)=\delta_d\qquad(t\notin E).
\]
If there are at least two small outputs, fix \(d_0\ne0\)
among their displacements and define
\(\xi(t)=c(t+d_0)-c(t)-\delta_{d_0}\).
This is supported on \(E\) and is nonzero. Indeed, summing
around a coarse \(d_0\)-cycle of length \(\ell\) would otherwise
give \(\ell\delta_{d_0}=0\) in \(G\). A lift of a nonzero
coarse element has order \(p\ell\) in \(G\).

If \(t,t+d_0\notin E\), applying the equation for \(d\) at
both positions gives \(\xi(t+d)=\xi(t)=0\).
Choose \(t_*\) with \(\xi(t_*)\ne0\).
Every small-output displacement \(d\) has
\(t_*-d\in E\cup(E-d_0)\), so there are at most \(2e\).
For \(B=0\), any nonzero bad difference is a coarse unit:
each coarse cycle for that difference must meet \(E\),
and \(e\le k-2<p\). This also bounds the small-output count
by \(p\). For \(k=2\) and \(B=0\), at most one singleton
fibre is possible.

### A partial last transversal

**Proposition (Thin fibres with partial projections in every reservoir).**

The last set \(C\) may instead project onto at least \(q-b\)
labels. Continue to write \(B=\sum_{i<k} b_i\), and assume
\[
              q>B+(p-k+4)b+k-2 .
\]
Then the number of small output fibres is at most
\[
 \max\{1,e(e+2)\},\qquad e=B+(p-k+3)b+k-2.
\]
Again one may select a partial transversal within \(C\).
For a small output \(x_0\), write \(D_0=x_0-\pi(C)\) and
let \(b_0=q-|D_0|\le b\). Each \(S\) fibre on \(D_0\) has
size at most \(k-1\). If at least one such fibre is
nonempty, \(S\) is aperiodic. If all are empty, this would
imply \(|\pi(S)|\le b\), whereas
\(|\pi(S)|\ge q-\max_{i<k}b_i>b\) because the sum includes
a translate of each nonempty reservoir. Kneser therefore
again gives \(|S|\ge(k-1)q-B-k+2\).
At most \(b\) fibres can exceed \(k-1\), and their excess
is at most \((p-k+1)b\). Hence at most
\(B+(p-k+1)b+k-2\) fibres lie below \(k-1\). Let \(E\)
contain all nongood fibres and the complement of \(D_0\).
Its size is at most \(e\).

For every small displacement \(d\), the sets
\(x_0-\pi(C)\) and \(x_0+d-\pi(C)\) intersect in a good
\(S\) fibre, by the bound on \(q\). Thus the output
fibres \(T_0,T_d\) have size \(k-1\) and are translates
\(T_d=T_0+\delta_d\) with unique \(\delta_d\). On each
\(z\notin E\), write \(S_z=T_0+\lambda_z\) and select the
element \(a_z=t_0+\lambda_z\) for a fixed \(t_0\in T_0\).
For any small displacement \(d\) and \(z,z+d\notin E\),
adding \(c(x_0-z)\) to the two good \(S\) fibres gives
\[
                         a_{z+d}-a_z=\delta_d.
\]

If some nonzero \(d_0\) is small, follow a coarse \(d_0\)-cycle
with at least one good vertex and divide it into gaps between
consecutive good vertices. At least one such gap
\(z,z+d_0,\ldots,z+\ell d_0\) has nonzero lift anomaly
\[
                a_{z+\ell d_0}-a_z-\ell\delta_{d_0}.
\]
Otherwise summing the gap relations gives that the order
of \(d_0\) times \(\delta_{d_0}\) vanishes in \(G\), which is
impossible. The anomalous gap has at most \(|E|+2\) vertices,
as only its endpoints are good and its length is at most the
cycle length. For any small displacement \(d\), this gap
translated by \(d\) must meet \(E\). If it misses \(E\),
the endpoint translation relations and the ordinary
\(d_0\)-edges along the new gap make the original anomaly
zero. Thus all small displacements lie in
\(E-\{z,z+d_0,\ldots,z+\ell d_0\}\), giving the bound.

These two bounds are global counts of bad coarse labels.
For the one-digit factorial decomposition one can add an
independent fine palette of cardinality \(p-k+1\), which
fills each fibre of at least \(k\) elements by the elementary
intersection argument. What remains is an actual factorial
construction of the nearly complete auxiliary projections
and the palette at growing jump sizes.

### A deterministic sparse doubled difference template

**Proposition (Order-sharp doubled differences in a cyclic prime-power group).**

For every fixed prime \(p\) and \(q=p^m>1\), there is a
partial transversal \(X\subset C_{pq}\) of size \(O_p(\sqrt q)\)
for which the difference fibre \(X-X\) above every
nonzero coarse \(d\in C_q\) contains two distinct lifts.
The order \(\sqrt q\) is necessary, since distinct
ordered pairs produce at most one lift and every one
of \(q-1\) directions needs two:
\[
                    |X|(|X|-1)\ge2(q-1).
\]

For odd \(p\) write \(q=pq'\), and split \(q'=st\) into
powers of \(p\) with \(s\le t\) and exponents differing by at most one.
Set
\[
       A=\{0,\ldots,s-1\},\quad
       B=\{s,2s,\ldots,(t-1)s\},\quad
       \Omega=A\cup B .
\]
Each nonzero residue modulo \(q'\) lies in \(A-B\) or
\(B-A\): the latter covers integer differences from
\(1\) through \(q'-s\), and the former covers the negatives.
Define \(c(u)=1\) on \(A\) and \(c(u)=2\) on \(B\). The lifts
are
\[
  X=\{v+pu+q\,c(u)v^2 \bmod pq:
                    0\le v<p,\ u\in\Omega\}.
\]
For \(d=p d'\ne0\), take a cross-type difference \(u-u'=d'\)
modulo \(q'\) and use the same low representative \(v\)
in both endpoints. The fine value varies by
\((c(u)-c(u'))v^2\), which takes two different values.

For a nonzero low digit \(e=d\bmod p\) choose one
\(\Delta\in\{e,e-p\}\) allowing the most representatives
\(v,v+\Delta\in[0,p)\). Choose fixed \(u,u'\in\Omega\)
whose difference equals \((d-\Delta)/p\) modulo \(q'\).
The high coefficient, apart from a fixed carry, is
\[
                         c(u)(v+\Delta)^2-c(u')v^2.
\]
It is nonconstant of degree at most two. If \(p\ge5\),
there are at least three eligible \(v\). A nonconstant
quadratic cannot be constant on three distinct arguments.
For \(p=3\), choose \(\Delta=1\) for \(e=1\) and evaluate
at \(v=0,1\), giving difference \(-c(u')\ne0\).
For \(e=2\), choose \(\Delta=-1\) and \(v=1,2\), giving
difference \(c(u)\ne0\). Thus the construction works
for odd \(p\). Its size is \(p(s+t-1)\).

For \(p=2\) and \(q\ge8\), take \(q=8q'\), and use the same
split \(q'=st\) into powers of two. Use \(\beta(v,u)\) in
place of \(c(u)v^2\), where
\[
                 \beta(v,u)=1[v=7]+1[v=2]\,1[u\in B]
                  \pmod2,\qquad 0\le v<8.
\]
The lifts are \(v+8u+q\beta(v,u)\) modulo \(2q\).
For nonzero \(d\) with low residue zero modulo 8, choose
opposite types internally and compare \(v=0,2\).
For nonzero low residue choose an actual signed difference
of magnitude at most four. By reversal it suffices to
check positive \(\Delta=1,2,3,4\). For every choice of
the two types, the high differences
\(\beta(v+\Delta,u)-\beta(v,u')\) attain both bits.
The pair with \(v=7-\Delta\) gives one unless one of
the endpoints is 2. That endpoint does not occur
since \(7-\Delta\ge3\), so the bit is one for all types.
For a zero choose any \(v\) other than \(7-\Delta\)
whose two endpoints avoid 2. Among \(8-\Delta\ge4\)
values at most three are excluded. This proves the
claim with size \(8(s+t-1)\). For \(q=2,4\), the
full integer interval \([0,q-1]\) suffices as a
transversal because the two ordinary differences
\(d\) and \(d-q\) are both available for each
\(1\le d<q\).

With a fine palette omitting one residue, the doubled
difference lemma bounds incomplete rows by one for this
abstract choice of the auxiliary set. The remaining obligation is to realize the interval and grid
projections and their lifts with compatible factorial masks.

**Proposition (A disjoint factorial doubled-difference template at 257).**

Let \(p=257\) and \(p^4\mid N\) with \(N>0\). In the
\(p\)-site layer before \(N\), normalize by \((N-p)!\).
At coarse modulus \(q=p^3\) and full modulus \(pq=p^4\),
binary masks give the interval and grid construction with a
quadratic tag. Its differences have two lifts above every
nonzero residue modulo \(q\). An independent coarse cover
and a fine palette of \(p-1\) shifts occupy sites disjoint
from the auxiliary masks. The resulting restricted sumset
has at most one incomplete coarse label. One further
disjoint factorial site completes the full cover.

Remove the nine ordinary anchors
\(4,9,43,115,143,165,199,211,234\) and the reserved offsets
\(0,1,256\), measured from \(N-p\). Assign the remaining
offsets in increasing order to six consecutive pools of
ranks \([0,40),[40,80),[80,110),[110,140),[140,176)\)
and \([176,216)\), with ranks starting at zero.
The first two pools supply the tags
\[
       v+q(cv^2\bmod p)\pmod{pq},
                   \qquad 0\le v<p,\quad c=1,2.
\]
The next two pools have projected supports containing
\(p v\) and \(p^2v\bmod q\), respectively, for \(0\le v<p\).
Use the first prefix with \(c=1\) and the nonzero grid prefix
with \(c=2\). The high residue of a prefix witness is fixed
when the low tag \(v\) varies. It therefore translates the
high differences without changing the quadratic separation
in the preceding construction with \(q'=p^2\) and \(s=t=p\).
All auxiliary points combine two masks on disjoint sites.

The fifth pool covers all \(p^3\) coarse residues.
The sixth supplies shifts \(qz\) for \(0\le z\le p-2\).
Both pools are disjoint from all four auxiliary pools, so
the same coarse witness is available after excluding any
pair of auxiliary masks. The nine ordinary anchors remain
available on their own sites and cover modulo \(p\).
The doubled-difference lemma then gives the claimed bound
with the one omitted fine shift.

The site of rank 216 gives a nonzero shift modulo \(q\).
If a target has an incomplete coarse label, subtracting
this weight sends it to a different coarse label, which
is complete. The recovered sum can include the extra site
because all six pools avoid it.

The [exact replay](verify_erdos404_prime257_doubled_differences.cpp)
checks each physical mask and all \(16{,}974{,}592\)
nonzero projected differences. The tag joins visit
\(380{,}315\) and \(475{,}189\) pairs, respectively.
Each prefix has 256 nonzero projected values.
The coarse bitmap occupies \(16{,}974{,}593\) residues
and the fine palette finds 256 shifts after \(1{,}779\)
joins. The positive boundary products at \(N=p^4\) and
\(N=p^5\) agree with the specialized products
\(\prod_{i=1}^{j}(i-p)\) modulo \(p^4\). The product
formula gives the same congruence for every \(p^4\)-divisible
boundary. The verified moduli are those of this one layer.

~~~sh
g++ -std=c++20 -O3 -Wall -Wextra \
  research/factorial/verify_erdos404_prime257_doubled_differences.cpp \
  -o /tmp/erdos404-prime257-doubled
/tmp/erdos404-prime257-doubled
~~~

**Proposition (Pairwise reuse of coarse anchor sites in one layer at 257).**
In the same depth-four normalization, a single family of
auxiliary masks, each of size at most two, gives two lifts over
every nonzero coarse direction. The auxiliary sites are also
the coarse anchor sites. After excluding any two auxiliary
masks, the remaining sites still cover modulo \(p^3\).
Together with the independent one-hole palette, one spare
ordinary site then gives full coverage modulo \(p^4\) at
every \(p^4\)-divisible boundary.

Continue to exclude the nine ordinary anchors and the offsets
\(0,1,256\). Reserve ranks \([176,216)\) among the other
245 sites for the palette as before. In the remaining sorted
list of 205 sites, place each rank into its group modulo five.
Each group has 41 sites and covers modulo \(p^3\).
Use all masks of size zero, one or two on those 205 sites for
auxiliary values. A pair deletes at most four sites, so at
least one of the five coarse covers survives intact. Its
witness may be chosen at any prescribed coarse label after
both auxiliary masks have been excluded.

The [replay](verify_erdos404_prime257_doubled_differences.cpp)
also checks this allocation, including all five coarse bitmaps.
It enumerates the \(21{,}116\) auxiliary masks and obtains
\(21{,}116\) distinct values modulo \(p^4\).
The \(222{,}932{,}170\) unordered pairs give doubled
differences in all \(16{,}974{,}592\) nonzero coarse directions
after including reversal. The cutoff and boundary specialization
are unchanged. With the independent 256-shift palette,
the doubled-difference lemma leaves at most one incomplete
coarse label. The spare site at offset \(4\) has nonzero
projection modulo \(p^3\), and its inclusion or omission
repairs the possible defect. The command above with GCC
13.3.0 verifies both allocations.

## Testing the actual bridge carries

The [weighted uncertainty trial](ERDOS_404_FRACTAL_UNCERTAINTY_TRIAL.md)
gives a porous carry law, a test of the two-frequency obstruction,
and an exact alias estimate for a sparse compatible suffix.

**Proposition (A weighted frequency-prefix test for the bridge carries).**
Let \(G=\mathbb Z/Q\mathbb Z\), \(Q=qM\), and use a palette and
pairwise-compatible auxiliary law as in the
[Fourier defect bound](#spectral-bounds-for-missing-targets). Write
\(V\) and \(c(a)\) for its permitted shifts and negative weights.
Let \(\eta\) be any law of compatible carries for the prescribed
target. If every carry of positive mass is missing, then
\[
                        |V|\le\sum_{a\bmod Q} c(a)|\widehat\eta(a)|^2.
\]
Indeed the forbidden-difference identity applies with \(f=\eta\):
the summands in physical space still vanish whenever both
endpoints have positive mass. Its principal term is \(|V|\);
discarding all other positive terms gives the inequality. The
condition uses the missing target itself, with its fine digit.
There is no selection of a different missing lift over its label.

Suppose \(Q\) is the bridge's full terminal modulus and \(\eta\)
is its [binary carry law](ERDOS_404_RESULTANT_BRIDGE.md#high-fourier-moments-on-frequency-prefix-classes).
Use its moment theorem with \(h\ge2\). Choose \(b\le b_*\) and
let \(A_t=\sum_{a\equiv t\bmod p^b}c(a)\).
Set \(H_b=Q/p^b\). When \(A_t>0\), let
\(\varpi_t(a)=c(a)/A_t\) on this frequency-prefix class. For each
such class one can choose an integer \(2\le k_t\le h\) separately.
The following inequality suffices for a legal representation:
\[
 \sum_{t:\,A_t>0}
     A_t(k_t+1)^{-n/(2k_t)}
     \left[\frac1{H_b}\sum_{a\equiv t\bmod p^b}
       (H_b\varpi_t(a))^{k_t/(k_t-1)}\right]^{(k_t-1)/k_t}
     < |V|.
\]
This follows by applying the bridge's conditional moment and
Hölder on each frequency-prefix class.

One can also use a direct exception budget in the same test.
For any \(\beta>0\) the fraction of lifts in a class with
\(|\widehat\eta|>e^{-\beta}\) is at most
\(e^{2k\beta}(k+1)^{-n/2}\).
If the actual negative weights place mass at most \(E_t\)
on this exceptional set, their contribution from the class
is at most \(A_te^{-2\beta}+E_t\). In particular a bound
\(H_b\varpi_t\le D_t\) gives
\(E_t\le A_tD_t e^{2k\beta}(k+1)^{-n/2}\).
For \(\beta=O(r)\), choose the bridge with \(h=\lfloor p^s/16\rfloor\)
and use \(k=\lfloor n/r\rfloor\) at large \(r\). The exceptional
fraction is then \(\exp(-\Omega_p(rn))\). The weight of these exceptions
under the actual terminal law remains to be bounded.

For a terminal law \(\lambda\) with uniform projection modulo
\(q\), one can instead test the carry directly. If its support
misses the support of \(\eta\), Fourier inversion gives
\[
  1\le \sum_{a:\,\chi_a|_H\ne1}|\widehat\lambda(a)|\,|\widehat\eta(a)|.
\]
The same prefix test applies with \(c(a)=|\widehat\lambda(a)|\)
for those characters, principal threshold \(1\), and the factor
\((k_t+1)^{-n/(4k_t)}\). The density moment has exponent
\(2k_t/(2k_t-1)\) with outer power \((2k_t-1)/(2k_t)\).
This is Hölder with the same \(2k_t\)-th bridge moment. This
version requires a legal coarse-uniform terminal law.

## Iterating the carry set against a nearly saturated auxiliary

**Proposition (Large carry sumsets force auxiliary defects).**
Use the simultaneous-witness setting in a cyclic \(p\)-group.
Let \(H\) be the fine subgroup of order \(M\), with coarse
group of order \(q\) and palette omitting
\(1\le t<M\) values. Let \(X\) be a nonempty set of actual carries.
Let \(S\) be a set of auxiliary values with at most \(t\) values
in each coarse fibre, and fix one legal auxiliary mask per value.
Suppose any collection of at most \(t+1\) such masks shares a
coarse witness at each label after excluding those masks and
the palette.
Let \(L\) be any upper bound on the number of coarse labels
occupied by \(S-X\), for example \(q\). Write \(B=tL-|S|\)
and take a positive integer \(k\) with
\[
       \frac{kB}{tL}<\min\left(\frac12,1-\frac{t}{M}\right).
\]
If every carry in \(X\) is missing, then
\[
                        |kX|\le M/p+2kB .
\]
For \(t=1\) the term \(M/p\) improves to \(1\).
Here \(kX\) is the iterated sumset in the full group.
The sums of \(k\) carries are only used in the proof.

The simultaneous-witness support argument gives at most \(t\)
points of \(S-X\) above each coarse label. Hence
\(|S-X|\le tL\). Put \(\beta=tL/|S|\). By the
[Plünnecke inequality in Petridis, Theorem 3.1](https://arxiv.org/pdf/1101.3507v3),
some nonempty \(S'\subset S\) has \(|S'-kX|\le\beta^k|S'|\).
Writing \(\delta=B/(tL)\), Bernoulli's inequality yields
\[
                 \beta^k\le(1-k\delta)^{-1}
                       \le 1+2k\delta,\qquad \beta^k<M/t.
\]
Let \(K\) be the stabilizer of \(S'-kX\). If it contains
\(H\), each occupied coarse label has all \(M\) values.
A translate of \(S'\) lies in \(S'-kX\) and has at least
\(|S'|/t\) coarse labels, giving \(|S'-kX|\ge M|S'|/t\),
a contradiction. Since the group is cyclic of prime-power
order, \(K\) must then have order at most \(M/p\).
When \(t=1\), any nontrivial \(K\) would give at least \(p\)
values over every occupied coarse label, contradicting
\(|S'-kX|<2|S'|\). Thus \(K\) is trivial in that case.
By [Kneser's theorem](https://arxiv.org/pdf/1303.3539),
\[
   |kX|-|K|\le |S'-kX|-|S'|
           \le(\beta^k-1)|S'|\le 2kB .
\]

**Corollary (A resultant-scale deficit allowance after sumset iteration).**
For the [geometric resultant bridge](ERDOS_404_RESULTANT_BRIDGE.md#high-fourier-moments-on-frequency-prefix-classes),
let \(n_f\) be its free bit count and \(k\) be any positive
integer in its signed-box range. Then the actual carry set \(X\)
satisfies
\[
                            |\pi_q(kX)|\ge(k+1)^{n_f}.
\]
Indeed, to realize any vector of free-site counts in
\(\{0,\ldots,k\}^{n_f}\), place each free site in the indicated
number of the \(k\) masks and fill each guard with its anchor
witness. A collision of the resulting carry sums modulo \(q\)
implies equality of all free-site counts by the signed-box
proof at the coarse cutoff. These \(k\)-fold sums need no
simultaneous mask compatibility because they do not represent
the target.

For \(L=q\), take \(k=\lfloor p^\sigma/16\rfloor\) in the geometric schedule,
where \(\sigma=\lceil\log_p(mr)\rceil\). For all sufficiently
large blocks the stated witness conditions and
\[
                  B<\frac{(k+1)^{n_f}-M/p}{2k}
\]
suffice for a successful carry. The numerator may use \(1\)
in place of \(M/p\) for \(t=1\). The side condition of the
proposition follows because \(\log_p((k+1)^{n_f})=O_p(rm)\),
\(\log_p M=O(r)\), and \(\log_p q=\Theta_p(U_r)\).
With \(n_f=\Omega_p(m)\), the admissible absolute defect
scale is \(\exp(\Omega_p(rm))\), including at the higher
valuations covered by the geometric schedule. The remaining
physical requirement is a compatible auxiliary with \(t\)
lifts per coarse label up to this deficit budget. For the
empty-mask palette \(t=M-1\), this still requires a nearly
saturated auxiliary support.

The auxiliary may instead occupy a single smaller coarse
coset. Set \(j=\lfloor n_f/(4\log_2 p)\rfloor\) and retain
the largest common residue class of \(X\) modulo \(p^j\).
It contains at least \(2^{3n_f/4}\) free masks. By the
[shattering argument](ERDOS_404_FRACTAL_UNCERTAINTY_TRIAL.md#physical-porosity-of-actual-carries),
it contains one legal carry for every assignment on a fixed
subset of \(n'\ge \lfloor n_f/10\rfloor\) free bits, for
large \(n_f\). The same count-vector construction gives
\((k+1)^{n'}\) distinct coarse sums of the retained carries.
If the compatible auxiliary projects into any one class
modulo \(p^j\), their differences occupy at most
\(L=q/p^j\) coarse labels. The deficit bound applies with
\(B=tq/p^j-|S|\) and \(n'\) in place of \(n_f\).
Its side condition still holds since \(j=O(m)\). This
reduces the number of required labels by \(p^{\Omega_p(m)}\)
while retaining a deficit allowance of
\(\exp(\Omega_p(rm))\) within that smaller coset.

**Proposition (The defect allowance from a reserved factorial site).**
Use the same simultaneous-witness assumptions in the group of
order \(qM\). Reserve a further site after the carry cut, disjoint
from the palette and auxiliary masks, and exclude it from each
common coarse witness. Let \(w\) be its normalized weight and
\(\eta\) any law on the actual carries \(X\). Write \(\eta'\) for
the law of a sample from \(\eta\) minus an independent fair choice
between \(0\) and \(w\). Put \(B=tq-|S|\). If every carry in \(X\)
fails even with the reserved site available, and \(kw\) generates
\(H\) for some positive integer \(k\), then
\[
                          B\ge \frac{|S|}{tk}.
\]
Whether or not such a \(k\) exists, failure also implies
\[
 B\;\ge\;(1-t/M)|S|
       \min_{\chi|_H\ne 1}(1-|\widehat{\eta'}(\chi)|^2).
\]

Indeed, all translated carries \(X'=X-\{0,w\}\) must then fail
with the reserved site excluded. The common-witness argument gives
\(|S-X'|\le tq\). For any \(x,y\in X'\) the two translates
\(S-x\) and \(S-y\) each have size \(tq-B\) inside \(S-X'\).
Thus \(|S\mathbin{\triangle}(S+(x-y))|\le 2B\). In particular
this applies to \(x-y=w\). The triangle inequality under
translation gives \(|S\mathbin{\triangle}(S+kw)|\le 2kB\).
If \(kw\) generates \(H\), every occupied fibre of \(S\) is
a nonempty proper subset of a cycle of length \(M\) under
that translation. Each thus contributes at least two points
to the symmetric difference. There are at least \(|S|/t\)
occupied fibres, giving the first inequality.

Alternatively, average the symmetric difference over independent
samples from \(\eta'\). With the unnormalized transform on
\(1_S\), Parseval gives
\[
 B\ge \frac1{qM}\sum_\chi |\widehat{1_S}(\chi)|^2
                          (1-|\widehat{\eta'}(\chi)|^2).
\]
The energy on characters trivial on \(H\), divided by \(qM\),
is \(M^{-1}\sum_c |S\cap\pi_q^{-1}(c)|^2\le t|S|/M\).
The stated bound follows.

The same argument permits pairwise witnesses if \(t\)
is an upper bound on the size of any fine difference
clique with differences in \(T-T\), for the omitted
palette \(T\). The pairwise difference argument then
gives \(|S-X'|\le tq\) directly. Shared auxiliary sites
can be cancelled using the shifted coarse witness
in the weighted pairwise test above. The reserved site
must still be excluded from every such witness.

At prime \(257\), use the geometric block schedule and write
\(e_*=J(N-1)-J(E)\) at the suffix cut \(E\). A site
\(N-1-d\) has normalized valuation \(e_*-J(d)\), including
at overdivisible boundaries. Since \(q=p^{e_*+s_i}\), take
\(k=p^{s_i+J(d)}\) to get \(v_p(kw)=v_p(q)\), so \(kw\)
generates the fine subgroup.

For all sufficiently large blocks, choose the site in the
disjoint reverse intervals used in the
[moving reverse chain](ERDOS_404_VIRTUAL_PHASE_ENERGY.md#a-phase-test-uniform-also-at-overdivisible-boundaries).
Each lies outside the frozen tail and after the carry cut,
and contains unprotected ordinary layers. Choose one surviving
site there after inherited deletions, charge its exclusion to
the block, and choose the other masks from its complement.
This consumes one additional deletion charge in the chosen
layer, provided the inherited schedule has that spare charge.
The reverse distance is \(O_p(r/\log r)\), so a defect
\(B<(|S|/t)p^{-s_i-J(d)}\) is sufficient. If the entire
fixed moving-chain pool can be charged instead, replace the
fair site by its translation menu. The spectral inequality
still holds and the cited proposition gives a fine-character
gap of \(p^{-O_p(r/\log r)}\).
Both estimates still require an auxiliary support near the
stated saturation level and the compatible palette.

**Proposition (A short nonzero fine translation detects a remainder in the fibre cap).**
Suppose all carries \(X\) fail with the reserved singleton
choices \(0,w_1,\ldots,w_\ell\) available. As in the
reserved-site test, assume a palette and the available
common witnesses bound \(S-(X-\{0,w_1,\ldots,w_\ell\})\)
by \(t\) points per coarse fibre. Take any coset \(C\)
of a subgroup containing \(H\) and all the reserved
weights, and any \(U\subseteq (S-X)\cap C\). Let \(q_C\)
be the number of coarse labels in \(C\) and put
\(B=tq_C-|U|\). Suppose an integer combination
\(g=\sum_j c_j w_j\) belongs to \(H\), has order \(d\),
and has word length \(K=\sum_j|c_j|\). If \(a=t\bmod d>0\),
failure forces
\[
                            B\ge\frac{q_C}{K+1/a}.
\]

Both \(U\) and \(U+w_j\) are in the same capped set
inside \(C\), so their symmetric difference has at most
\(2B\) elements. This bound also holds for translation
by \(-w_j\). Hence
\(\lvert U\mathbin{\triangle}(U+g)\rvert\le2KB\).
Translation by \(g\) preserves the coarse labels.
A fibre that changes contributes at least two elements
to the symmetric difference, so at most \(KB\) fibres
change. Every invariant fibre is a union of
\(d\)-cycles, and therefore has size at most \(t-a\).
At most \(B/a\) fibres can be invariant. Summing the
two counts gives the inequality. In particular with
the empty-mask palette \(t=M-1\), every nonzero
fine translation qualifies since its order is a power
of \(p\) greater than one.

**Corollary (A polynomial word and local defect allowance with a lagged cover).**
In the geometric schedule at \(p=257\), let \(R=R_i\)
and \(R\le r<4R\). Suppose the earlier same-endpoint
cover depth \(s\) satisfies \(s\le R/3\), as with
\(s=R_{i-1}-1\) when the preceding two depth blocks
are available. For all sufficiently large \(R\) and
every \(p^r\)-divisible boundary, one reserved site
per selected unprotected layer gives a fine
translation of order at least \(p^{r-s-\lceil R/32\rceil+1}\)
with word length \(O_p(R^{2p+1})\).
The layers used by different geometric blocks for
this construction are disjoint. The result uses one
additional charge in the selected layers and assumes
that charge is available.

Set \(X_0=p\lfloor R/(2p\log_p R)\rfloor\) and use
the reverse band \([X_0,2X_0)\), well after the earlier
carry cut and beyond the frozen tail. The geometric
reservation count leaves at least \(0.98 X_0/p\)
unprotected whole ordinary layers there. Select one
surviving site in each. Let \(d_0>\cdots>d_m\)
be the chosen reverse offsets and write
\(A_j=d_0!/d_j!\), so \(A_0=1\).
Every gap \(u_j=d_j-d_{j+1}\) gives the integer radix
\(A_{j+1}/A_j\ge X_0^{u_j}\). Use digit bounds
\(0\le c_j<X_0^{\min(2p,u_j)}\) for \(0\le j<m\)
and set the last digit to zero. The resulting integer
sums \(\sum_j c_j A_j\) are distinct and in
\([0,A_m)\) by the divisibility chain.

The sum of the truncated gaps is
at least \(mp-(p-1)\). Indeed if two successive
selected layers differ by \(b\) in their layer numbers,
then \(u_j\le (b+1)p-1\), and the loss on truncation
is at most \((b-1)p\). Subtract these losses from the
span between the extreme sites, which is at least
\(p\) times the difference of the extreme layer
numbers minus \(p-1\). Consequently the number of
sums is at least \(p^{0.485R}\) for large \(R\),
while \(A_m\le(2X_0)^{X_0}\le p^{0.51R}\).

In the units of the earliest selected factorial,
the coarse precision is \(p^k\) with \(k=s+J(d_0)\).
Put \(a=\lceil R/32\rceil\).
If all pairs of sums agreeing modulo \(p^k\)
also agreed modulo \(p^{k+a}\), they could occupy
at most \(p^k\) classes of the latter modulus. Their
total count would then be at most
\(p^k+A_m/p^a<p^{0.485R}\), since
\(J(d_0)=O_p(R/\log R)\) and \(s\le R/3\).
Thus two sums differ with valuation in \([k,k+a)\).
Use the corresponding signed digit differences,
adjusted by \((-1)^{d_0-d_j}\), as coefficients on the
physical weights. After normalizing by the earliest
selected factorial, the exact weights agree with
\((-1)^{d_0-d_j}A_j\bmod p^r\), and \(k+a<r\).
The integer difference therefore gives the same
valuation at every actual boundary, including the
overdivisible ones. The word length is bounded by
\(mX_0^{2p}\).

The subgroup containing all reserved weights can be
taken to be \(p^{e_*-J(d_0)}G\). A coset of it has
\(q_C=p^k=p^{s+O_p(r/\log r)}\) coarse labels. For a
compatible support with empty-mask palette, or any
cap \(t\) with \(p^{r-s-a+1}\nmid t\), the proposition
allows a deficit less than \(q_C/(1+K)\) in just
one such coset. The earlier theorem requires a
simultaneously available coarse witness or its
pairwise-clique variant in that coset. The
construction of a support within this deficit
remains open.


**Corollary (An adaptive earlier depth gives a polynomial generator).**
In block \(i\ge2\) take the preliminary depth
\(s_0=R_{i-1}\) in the preceding block and construct
the polynomial word above independently of the final
coarse cutoff. Its actual valuation in suffix units
is \(e_*+s\), with
\[
           s_0\le s<s_0+\lceil R_i/32\rceil<R_i.
\]
Use that depth \(s\) for the earlier same-endpoint
cover. The word now generates the fine group itself.
The previous-block width and inherited deletion budget
are the same at all candidate depths \(s\). The
safe-window construction and signed-box comparison
can therefore use this adaptive cutoff: the older
window remains within the same cap, and \(F-(r-s)\)
still exceeds the comparison exponent. This uses all
the earlier-depth covers in the preceding block
under the required inherited deletions.

In the local coarse coset of order
\(q_C=p^{s+J(d_0)}\), a compatible support within
\(q_C/(K+1/t)\) of the cap \(tq_C\) now forces a lift
for any \(1\le t<M\), with \(K=O_p(R_i^{2p+1})\).
Indeed the reserved word has order \(M=p^{r-s}\),
so the remainder in the fibre-cap test is \(t\).
The auxiliary supports and common witnesses must use
the resulting cutoff. The improved tolerance uses
only singleton choices on the reserved sites.


**Proposition (Short fine generators on a local coarse coset).**
Use the geometric block schedule at \(p=257\), with
\(s_i=R_i-1\), suffix cut \(E\), and
\(e_*=J(N-1)-J(E)\). In every sufficiently large block,
uniformly over positive \(p^r\)-divisible boundaries and allowed
inherited deletions, a reserved pool of actual factorial sites
after the cut supplies a signed integer combination of valuation
\(e_*+s_i\) and coefficient sum in absolute value at most
\(K=p^{O_p(r/(\log r)^4)}\). It uses at most two sites in
any ordinary layer, with each layer charged to at most one block.
It requires the corresponding spare deletion charges. All pool
weights lie in \(G_0=p^{e_*-J(d_0)}G\) for a reverse site
distance \(d_0=O_p(r/\log r)\).

Keep the common-witness assumptions of the reserved-site
proposition, excluding the whole new pool from the witnesses,
auxiliary masks and palette. If all actual carries fail, then for
any \(X_0\subset X\), any coset \(C\) of \(G_0\), and any
\(U\subset (S-X_0)\cap C\),
\[
       t p^{s_i+J(d_0)}-|U|\ \ge\ \frac{|U|}{tK}.
\]
The same statement holds with \(C=G\) and \(q\) in place of
\(p^{s_i+J(d_0)}\).

An ordinary layer at reverse layer distance \(d\in p\mathbb Z\)
is \([N-d-p,N-d)\). A site \(n\) in this layer has reverse
site distance \(d'=N-1-n\in[d,d+p-1]\), so \(J(d')=J(d)\).
List the unprotected ordinary layers beyond the frozen tail
in order of increasing \(d\). The list is defined by the schedule
in reverse distances. A protected interval at endpoint distance
\(t'\) can affect only layers with \(d\ge t'\), and its depth
is \(v_p(t')\) throughout the relevant range \(t'<p^r\).
Thus the list up to that range agrees for all actual boundaries
and blocks that include it.

Assign the layer of list index \(\ell\ge1\) to block \(i\) if
\[
 \ell\equiv 2^k+2^{k+1}(i-2^k)\pmod{2^{2k+1}},
 \qquad k=\lfloor\log_2 i\rfloor .
\]
The lowest nonzero binary digit forces \(k\), and the next
\(k\) digits force \(i\), so the assignments are disjoint.
A block's layers recur at gaps of at most \(2i^2\) in the list.

Take \(X_i=16R_i/\log_p R_i\), rounded to a multiple of \(p\).
For any interval of reverse distances of length \(L\) in
\([0,3X_i]\), the excluded length is at most
\[
 L\sum_{j\ge2}\frac{U_j}{p^j}
 + O_p\!\left(1+\sum_{2\le j\le\log_p(3X_i+p)} U_j\right).
\]
Indeed, for each depth \(j\) the possible endpoints of
overlapping reservations lie in an interval of length
\(L+U_j+O(p)\) and are spaced by at least \(p^j\).
The frozen tail adds a fixed length to the error. The
reservation fraction is below \(1/100\), and the envelope
\(U_j\le p^j/j^4\) beyond the finite base bounds the error by
\(O_p(1+X_i/(\log X_i)^4)\). The block's layers therefore
have gaps, including the initial gap from zero, at most
\[
                  G_i=O_p(X_i/(\log X_i)^4+i^2+1)
\]
in this range. They are after the carry cut and have ample
surviving sites under the inherited deletion allowance.

Choose one surviving site in each such layer in \([X_i,2X_i]\),
with reverse site distances \(d_0>d_1>\cdots>d_L\). Write
\(w_d=(N-1-d)!/E!\) for a site's normalized weight.
Set \(u=v_p(N)-s_i\). If \(u>J(d_0)\), use the weights
of this chain. The constant of the polynomial ratio
\(w_{d_j}/w_{d_0}\) is
\[
            a_j=(-1)^{d_0-d_j}d_0!/d_j! .
\]
The numbers \(|a_j|\) form a divisibility chain beginning at
one. Its final member exceeds \(p^{s_i+J(d_0)}\), since the
span of reverse distances is \(X_i-O_p(G_i+p)\) and each
factor in that span is at least \(X_i\). Integer mixed-radix
division therefore writes \(p^{s_i+J(d_0)}=\sum_j c_j a_j\)
with \(\sum_j|c_j|\le L\max_{j<L}|a_{j+1}/a_j|\).
The logarithm base \(p\) of this bound is
\(O_p(\log X_i+(G_i+p)\log X_i)=O_p(r/(\log r)^4)\).
Each actual polynomial ratio agrees with its constant modulo
\(p^{v_p(N)}\), and \(s_i+J(d_0)<v_p(N)\). Thus
\(\sum_j c_jw_{d_j}\) has valuation \(e_*+s_i\).

If \(u\le J(d_0)\), use the first layer assigned to the block
with \(J(d)\ge u\). Its layer distance is at most the layer
distance of \(d_0\), and \(J(d)-u=O_p(G_i+\log X_i)\) by
the gap bound and Legendre's formula. This also covers the
first assigned layer by comparing to \(J(0)=0\). At least
seven sites survive there. Two have distinct harmonic prefixes
by the finite harmonic count in the
[seven-site proposition](ERDOS_404_VIRTUAL_PHASE_ENERGY.md#counting-low-energy-frequencies-with-the-available-valuation-covers).
Order their weights so that \(w_b/w_a=R(N)\) for an integer
polynomial \(R\). All factors of \(R(0)\) are units, and
the difference of the harmonic prefixes gives \(R'(0)\) a
unit. Therefore \(v_p(R(N)-R(0))=v_p(N)\). The combination
\[
                p^{J(d)-u}\bigl(w_b-R(0)w_a\bigr)
\]
has valuation \(e_*+s_i\) and coefficient sum at most
\(p^{J(d)-u}(1+(d+p)^{p-1})\). This meets the same bound on
\(K\). The pool need only contain the sites used in the
chosen branch, and all have reverse valuation distance
\(J(d')\le J(d_0)\).

For the local defect conclusion, let \(V\) be the subset-sum
menu of the reserved pool. If all carries fail then so do all
members of \(X-V\) on its complement. Hence every coarse
fibre of \(S-(X-V)\) has at most \(t\) values. For each
reserved weight \(w\), both \(U\) and \(U+w\) lie in its
intersection with \(C\). This gives
\(|U\mathbin{\triangle}(U+w)|\le2(t|G_0|/M-|U|)\).
Triangle inequalities along the integer combination produce
the same bound multiplied by \(K\) for translation by the
primitive fine generator. Every occupied fibre of \(U\) is
proper and hence contributes at least two points to this
last symmetric difference. There are at least \(|U|/t\)
occupied fibres, which proves the bound.

**Proposition (One closed walk of full fibres suffices).**
Let \(A\subseteq S-X\) be a set of auxiliary-minus-carry
values, and let \(V\) consist of all binary masks on a
reserved pool disjoint from the other sites. Suppose
failure of all carries would bound \(A+V\) by \(t\)
points in each coarse fibre, by the available common
witnesses and palette. Let
\[
              g=\sum_{j=1}^L(v_j-v'_j),\qquad v_j,v'_j\in V,
\]
be a fine element of order \(d\) with \(d\nmid t\).
It suffices for \(A\) to have at least \(t\) points in
each fibre along one translated coarse walk with
successive steps \(\pi(v_j-v'_j)\).

Indeed in case of failure those fibres each have
exactly \(t\) points, since \(0\in V\). For a step from
\(b\) to \(b'\), the translates \(A_b+v_j\) and
\(A_{b'}+v'_j\) are in the same fibre of \(A+V\), so
they are equal. Hence \(A_{b'}=A_b+v_j-v'_j\).
The walk returns to its initial coarse label.
Its equations make that initial \(t\)-element fibre
invariant under translation by \(g\), which would
make its cardinality a multiple of \(d\).

An integer combination of the reserved weights with
maximum coefficient magnitude \(L\) gives a walk with
at most \(L\) steps. In step \(j\) use the positive
and negative coefficients of magnitude at least \(j\)
for the two masks. This only uses legal masks on the
same reserved pool. If all reserve weights lie in
a subgroup containing \(H\), one can translate the
walk within a coset of that subgroup with \(q_C\)
coarse labels. For a support capped at \(t\) per
fibre, a total deficiency \(B<q_C/L\) in the coset
suffices for some translate: at most \(B\) labels
have incomplete fibres, and each of the at most
\(L\) distinct walk labels can exclude at most
\(B\) starting positions.

**Corollary (A constant-length walk with an adaptive cutoff).**
At \(257\), under the geometric width and
earlier-cover hypotheses, for every sufficiently
large block \(R=R_i\) and every \(p^r\)-divisible
boundary \(R\le r<4R\), there is an adaptive depth
\(s<R/6\) and a reserved pool with a generating
fine walk of length at most \(p^2-1=66\,048\).
The same-endpoint earlier cover must be used at
this resulting \(s\). Each selected layer costs one
site in the block-aged budget. Layers used by
different blocks in this construction are disjoint.

Take \(X_0=p\lfloor R/(8p\log_p R)\rfloor\) and
use reverse offsets in \([X_0/3,X_0]\).
These bands are disjoint for large blocks since
the ratio of successive \(X_0\)'s tends to four.
As in the polynomial construction choose one
available site per unprotected ordinary layer.
There are \(n\ge0.98(2X_0/3)/p\) such sites for
large \(R\). In units of the earliest selected
factorial the absolute specialized weights are
\(A_j=d_0!/d_j!\), beginning at \(A_0=1\).
Successive radices exceed \(p^2\) for large \(R\)
because each is at least \(X_0/3\).
Thus the \(p^{2n}\) combinations with integer
digits \(0,\ldots,p^2-1\) are all distinct over
the integers. Their span is at most
\(n p^2 X_0^{2X_0/3}\), which is less than
\(p^{R/6}\) for large \(R\).

Set \(s_0=\lfloor X_0/(10p)\rfloor\).
The count of combinations exceeds
\(p^{s_0+J(d_0)}\), since
\[
  2n\ \ge\bigl(0.98\cdot4/3\bigr)X_0/p
     \quad\text{and}\quad
  s_0+J(d_0)\ \le(1/10+p/(p-1))X_0/p.
\]
There are two distinct integer sums with the
same coarse residue. Their difference has
valuation \(J(d_0)+s\) for \(s_0\le s<R/6\).
The actual normalized weights agree, up to their
individual signs, with the integer specialization
modulo \(p^r\), so these signed digits give a
primitive fine shift at the chosen depth \(s\)
even at overdivisible boundaries.

The older width is bounded by the preceding-block
cap. Use the actual earlier block \(j<i\)
containing \(s\), with inherited budget
\(b_j=\sum_{k>j}d_k\), which includes \(b_i+d_i\).
The selected sites avoid all current interior
reservations. The old terminal start is safe
because an interior endpoint within its maximum
width \(U_s<p^s\) has depth less than \(s\).
Thus the square-root carry window and the
earlier-cover comparison remain available. Once the auxiliary
support and palette supply the walk's \(t\)-element
fibres, the proposition closes the step. The
constant bound is on the number of specified
coarse fibres, rather than on the number of
fine representatives needed in each fibre.


**Corollary (A genuine binary switch reduces the walk to one fibre).**
If the selected layers in the constant-word
construction can each spare 16 sites, use those
sites instead of one and use binary digits.
Their distinct reverse distances give successive
absolute specialized weight ratios at least
\(X_0/3>2\), so all binary sums are distinct over
the integers. With \(n\) unprotected layers there
are \(2^{16n}\) sums, still greater than
\(p^{s_0+J(d_0)}\), since \(2^{16}>257^{19/10}\)
and \(n\ge0.98(2X_0/3)/p\). Their span is again
less than \(p^{R/6}\). The same collision and
choice of \(s\) therefore give two physical masks
in one coarse class whose difference generates
\(H\). The earlier-width and inherited-charge
conditions are as above. The whole reserved pool
now costs 16 sites per selected layer, and the
union of these two masks costs no more.

With this pool a single \(t\)-element fibre of
\(S-X\) suffices under the same cap on \(S-(X-V)\).
Its two translates by the selected masks have
the same coarse label and cannot be equal: equality
would make a nonempty proper subset invariant
under a generator of \(H\). This variant supplies
a physically legal binary switch uniformly at its
adaptive cutoff. Constructing that \(t\)-element
fibre with compatible witnesses and palette
is still required.


[Exact replay](verify_erdos404_reserved_words.py) checks
the normalized mixed-radix and harmonic rows at
valuations 4096, 4412, 4413 and 4423. It also checks
the counting inequalities on the adaptive bands at
\(R=65\,536\) and \(R=262\,144\). These counting checks
certify a collision by pigeonhole at the tested
parameters. The uniform existence statements use
the band and specialization arguments above.

**Corollary (A compatible auxiliary fibre at a shared adaptive cutoff).**
Use the band and earlier-cover hypotheses of the adaptive binary
switch. Put \(N_b=\lfloor X_0/(8p)\rfloor\) and \(L_b=p^{N_b}\).
After inheriting the stated deletions, if 16 sites per selected
ordinary layer are available, there is an auxiliary family
of at least \(L_b\) distinct values in one coarse class at depth
\(s_0\). If 32 sites per layer are available, there is a cutoff
\(s_0\le s<R/6\) with both a disjoint binary reserve switch generating
the fine subgroup and an auxiliary family of at least \(L_b\)
distinct values in one coarse class. The site charges are in
addition to those of the independent palette and other pools.

For one bank, take 16 surviving sites in each of the \(n\)
unprotected layers. Let \(d_*\le X_0\) be the largest reverse
distance in that bank and use units of \((N-1-d_*)!\). The
\(2^{16n}\) specialized integer mask sums are distinct by the same
greatest-term dominance as for the binary switch. The span is
less than \(p^{R/6}\). Partition the mask sums modulo
\(p^{s_0+J(d_*)}\), and keep a largest class. Its size is at least
\[
 \frac{2^{16n}}{p^{s_0+J(d_*)}}
 \;>\;p^{X_0/(8p)}\;\ge\;L_b,
\]
since \(2^{16}>p^{19/10}\), \(n\ge0.98(2X_0/3)/p\), and
\(s_0+J(d_*)\le(1/10+p/(p-1))X_0/p\). The difference of any two
of these distinct sums has valuation less than \(R/6\), so its
valuation is unchanged at the actual boundary by the congruence
modulo \(p^r\). In suffix units the retained masks have distinct
values and one common residue modulo \(p^{e_*+s_0}\).

For two banks split the 32 sites per layer into disjoint banks
of 16 and perform that construction in each. Let \(e_*+s_b\)
be the least valuation of a difference within the retained
class of bank \(b\), in suffix units. Then
\(s_0\le s_b<R/6\). Take \(s=\min_b s_b\) and use as the
reserve switch two masks from a minimizing bank whose difference
attains the minimum. Its difference generates the fine subgroup
at cutoff \(p^{e_*+s}\). Every retained mask in the other bank
still has the same coarse label at that cutoff. Its values
remain distinct. The earlier same-endpoint cover uses depth
\(s\) and the inherited budget of the earlier block containing
it, as in the adaptive cutoff above.

For one bank, if the compatible witnesses and palette give
a fine-fibre cap \(t<L_b\), take more than \(t\) auxiliary values
from the bank. For any one actual carry \(x\), their differences
with \(x\) lie in one coarse fibre and contradict the cap if all
carries fail. This uses no additional reserve switch. For two
banks, choose \(t\le L_b\) values in the auxiliary bank. Subtract
one actual carry from them to obtain a \(t\)-element fibre of
\(S-X\). Translation by the two reserve masks gives two
\(t\)-element sets in one coarse fibre of \(S-(X-V)\). They
differ because their relative shift generates the fine group
and \(1\le t<M\). Their union contradicts the cap under failure.
In both uses the palette and the fixed bank pools must be
compatible with the common witnesses. The remaining requirement
is a palette giving the stated cap at the growing cutoff.

**Proposition (Residuals of the earlier cover can supply the auxiliary fibre).**
Let \(D\) be an available mask support covering the coarse
quotient \(G/H\). Let \(v_0,v_1\) be values of two reserve
masks with the same coarse label, and let \(P\subset H\)
be a fine palette whose omitted set \(T=H\setminus P\)
has size \(1\le t<M=|H|\). The sites for \(D\), the
reserve masks, and \(P\) must permit combining one choice
from each. In particular \(D\) can be the earlier same-endpoint
cover after imposing the required inherited exclusions.
For the actual carries \(X\), put
\[
 {\cal R}=\{x-d-v_0:\ x\in X,\ d\in D,\
                        \pi(d)=\pi(x-v_0)\}\subset H .
\]
If \(|{\cal R}|\ge t\) and the order of \(v_1-v_0\)
does not divide \(t\), some carry lifts. Thus this variant
can use the earlier cover itself to supply the residuals,
without a second coarse witness for its masks.

Indeed failure with both reserve choices forces
\({\cal R}\subseteq T\) and
\({\cal R}-(v_1-v_0)\subseteq T\).
If \(|{\cal R}|\ge t\), both inclusions are equalities.
The residual support would be invariant under
\(v_1-v_0\), making its size a multiple of that
element's order. Each successful choice in this
argument uses one mask from \(D\).
For an empty-mask palette \(t=M-1\), every nonzero
fine difference qualifies. At the staircase cutoff
\(r-1\) the required residual count is \(p-1=256\).
Those residuals must come from matching the actual
carries, or from extra available lifts of the earlier
cover in their matched labels. The
[matched-residual collision replays](ERDOS_404_MATCHED_RESIDUALS.md)
test these distributions directly with one or several
compatible witness banks.

More generally suppose \(D\) covers through the next
\(j\) digits above the coarse cutoff, so
\({\cal R}\) meets every coset of \(H'=p^jH\)
for any one carry. Write \(\delta=v_1-v_0\).
It suffices that \(P\cup(P+\delta)\) contain a
complete coset of \(H'\): a residual in that coset
then lifts with the matching reserve choice.
The cardinality criterion can directly use
\(|{\cal R}|\ge p^j\), with no separate auxiliary
allocation. In particular an inherited depth-\((r-1)\)
cover supplying \(j=r-1-s\) at an adaptive cutoff
\(s\) suffices for the cardinality argument whenever
\(t\le M/p\) and \(\delta\) is primitive.

A binary switch at the fixed cutoff exists if masks
from an earlier coarse cover may be used for it.
Indeed exclude one site of weight \(w\) from a coarse
transversal \(d_b\in D\). Along a complete orbit
\(b\mapsto b+\pi(w)\), the differences
\[
                        d_{b+\pi(w)}-d_b-w
\]
sum to \(-\operatorname{ord}(\pi(w))w\).
If this is nonzero in \(H\), at least one edge
gives two actual masks of equal coarse label and
different fine value. At a one-digit cutoff the
nonzero difference is primitive. These masks use
the earlier cover's sites. Using the residual test
with a further earlier-cover witness requires that
witness to remain available after excluding the
switch sites, or after cancelling shared template
choices. This argument alone gives no such deletion
bound.


**Proposition (A uniform three-step reserve at depth sixteen).**
Take \(p=257\), \(W=1542=6p\), and normalize by
\((N-W)!\) at any positive boundary with \(p^{16}\mid N\).
The full modulus is \(p^{21}\), and the depth-fifteen
cover in the trailing \(5p\) sites together with the
nine earliest anchors supplies coarse witnesses
modulo \(p^{20}\).
There is a reserved pool of 86 sites in the earliest
layer, avoiding those anchors and the trailing cover,
whose binary menu gives a three-step coarse walk
with primitive fine displacement \(215p^{20}\).

In the [integer certificate](verify_erdos404_depth16_three_step.py)
the 86 signed coefficients have magnitude at most three.
For the corresponding mask-difference polynomial \(F(X)\),
the checker verifies
\[
           F(0)\equiv 215p^{20}\pmod{p^{21}},
             \qquad F'(0)\equiv0\pmod{p^5}.
\]
Putting \(X=N\) kills the derivative term modulo
\(p^{21}\), and all higher terms are multiples of
\(p^{32}\). Thus the displacement holds also at
all higher-valuation endpoints. Decompose the integer
combination into three differences of binary masks
by sign and coefficient magnitude. Their projected
steps form a closed walk modulo \(p^{20}\).
The reserve is entirely in the newly exposed layer
of the [six-layer construction](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md),
so it costs no deletion from the earlier terminal
cover. Compatible auxiliary fibres of 256 points
along a translate of this walk would suffice with
the empty palette. The checker verifies the walk
and the location of its sites.


**Proposition (Cycle completion from one coarse auxiliary coset).**
Work in \(\mathbb Z/(qM)\mathbb Z\), where \(q,M\) are
powers of \(p\) and \(M>1\). Suppose a fine palette omits
one value in the kernel of reduction modulo \(q\).
Let \(S\) be a legal auxiliary family on sites disjoint
from the palette. Suppose every pair of its masks shares
a coarse witness at every label after excluding both
masks and the palette. Suppose the
projection of \(S\) contains all but at most \(B\) members
of one coset modulo \(p^k\) in the coarse group, with
\(0\le k\le v_p(q)\).
Let \(\lambda\) be the least nonnegative integer for which
\(p^\lambda>B\). There are at most \(p^{k+\lambda}\)
incomplete coarse labels.

If \(k+\lambda\ge v_p(q)\) this bound is immediate.
Suppose two distinct incomplete labels \(c,c'\) are
congruent modulo \(p^{k+\lambda}\). Fix missing targets
\(x,x'\) above them and let \(\Delta=c'-c\).
Whenever two auxiliary values \(s,s'\) differ by
\(\Delta\bmod q\), a common witness \(w\) for the label
\(c-s=c'-s'\bmod q\) makes both \(x-s-w\) and
\(x'-s'-w\) equal the one omitted palette value. Hence
every such auxiliary difference is the same full lift
\(x'-x\) of \(\Delta\).

Translation by \(\Delta\) partitions the coarse auxiliary
coset into \(p^{v_p(\Delta)-k}\) cycles, all of length
\(d=q/p^{v_p(\Delta)}\). At least one cycle is complete
in the projection because the number of cycles exceeds
\(B\). Choose a legal auxiliary representative at each
point of that cycle. Their successive differences must
all equal \(x'-x\), which would give \(d(x'-x)=0\).
But every full lift of \(\Delta\ne0\) has order \(dM\)
in the cyclic group. This proves that there is at most
one incomplete label in each class modulo
\(p^{k+\lambda}\).

The same proof in the quotient of order \(qp\) works
when the missing palette shifts are contained in one
coset of \(pH\), where \(H\) is the original fine
subgroup. This requires all lifts above every other
class in \(H/pH\). Applied to the geometric
resultant bridge, a carry family with more than
\(p^{k+\lambda}\) distinct coarse labels must then
meet a successful lift at the actual boundary.
The auxiliary masks can reuse sites from the earlier
cover when their pairwise deletion charge fits.
The complete coset and the compatible palette still
have to be supplied at growing depth.

**Corollary (Local cycle completion with incomplete witness availability).**
In the cycle criterion, allow common witnesses only on
a set \(U\) of coarse labels, available at every label in
that set for any specified pair. Assume \(0\le k_1,k_2\le v_p(q)\).
Suppose \(U\) misses at most
\(B_1\) members of \(u_0+p^{k_1}\mathbb Z/q\mathbb Z\)
and the auxiliary projection misses at most \(B_2\) members
of \(s_0+p^{k_2}\mathbb Z/q\mathbb Z\). Keep the palette
and pairwise disjointness conditions. Put \(k_-=\min(k_1,k_2)\),
\(k_+=\max(k_1,k_2)\), and let \(p^\lambda>B_1+B_2\)
with \(\lambda\) minimal. In the coarse coset
\(u_0+s_0+p^{k_-}\mathbb Z/q\mathbb Z\) there are at most
\(p^{k_+-k_-+\lambda}\) incomplete labels.

For an incomplete \(c\) in that coset, intersect the auxiliary
coset with \(c\) minus the witness coset. The intersection
is a coset of \(p^{k_+}\mathbb Z/q\mathbb Z\).
At most \(B_1+B_2\) of its members fail either the auxiliary
or the witness condition. If another incomplete \(c'\) is
congruent to \(c\bmod p^{k_++\lambda}\), the intersection
contains a full translation cycle of \(c'-c\) avoiding
both types of holes. Each successive pair in this cycle
uses a common witness from \(U\), so the constant-lift
contradiction in the proposition applies. Thus each finer
class in the stated coarse coset contributes at most one
incomplete label. If \(k_++\lambda\ge v_p(q)\), the size
of the entire coarse coset already gives the bound.
