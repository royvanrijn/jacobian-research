# Which terminal exceptions can earlier carries avoid at 257?

At depth seventeen [two distinct carries](ERDOS_404_DEPTH17_UNIFORM.md)
avoid the one missing output of a particular terminal catalogue.
Two issues change on widening the window.

* At **each fixed divisible boundary** the earlier sites can give all
  carry residues, even through a number of digits linear in the depth.
  Four disjoint sets of sites can do this at the same cut. With the
  earlier induction hypotheses, each projected residue has many
  distinct compatible requests to the predecessor cover.
* The same terminal lists already have a hole above **every** first
  digit at depth eighteen. This holds for every value of the shared
  three-digit guard. The lists still cover the predecessor precision
  at guard zero. A count of first digits alone cannot repair these lists.

The unrestricted terminal support is larger. The comparison for that
support remains open. All probabilities in the placement proof below
are over positions **inside** a window ending at the prescribed integer
\(N\). No exceptional boundary parameters are discarded.

## Four disjoint covers at a movable cut

**Theorem (Full projected carry sets at prescribed divisible boundaries).**
Let \(p=257\), \(J(n)=v_p(n!)\), \(r\ge18\), and \(p^r\mid N>0\).
Use the width caps
\[
 U_j=pj\quad(1\le j\le17),\qquad
 U_j=p^2\left\lfloor p^{j-2}/j^4\right\rfloor\quad(j\ge18).
\]
Put \(U=U_r\), \(a=r-\lceil4\log_p r\rceil\), and start with
\(b=\lceil0.51a\rceil+1\), increasing it by one if it is
\(-1\bmod p\). Write \(B=pb\). On the grid
\[
          W=p^2,2p^2,\ldots,U,\qquad A=N-W,\qquad C=A+B,
\]
more than \(95\%\) of the grid positions have \(C<N\) and
the following properties. Put \(D=J(C)-J(A)\), \(h=a-D\). Then
\[
        h\ge 0.485a-4,\qquad h\ge1 .
\]
Each of four disjoint families of sites in \([A,C)\) by itself
covers all residues modulo \(p^a\) by sums of \(i!/A!\). In
particular, for **every** prescribed \(T\) and **every**
\(x\bmod p^h\), a mask of any one of these families realizes
\[
                      T-(C!/A!)x\pmod{p^a}.
\]
After paying the first \(D\) digits and dividing the residual by
\(C!/A!\), the requested carry is \(x\bmod p^h\). The placement
and the projected cover can be chosen independently of the higher
digits of \(N\). No hypotheses on smaller carry covers enter this theorem.

### Controlling the valuation jumps

First take \(A\) uniformly over multiples of \(p^2\bmod p^a\).
We have \(a\ge15\), \(p^a\le U<p^r\). Write
\(g_i=v_p(A+ip)\), \(1\le i\le b\), testing valuations only
up to \(a\). Reject a placement if for some \(3\le j\le a\)
there is a \(g_i\ge j\) with
\(i<p^{\lceil(j-1)/2\rceil}\). Indeed \(p\mid i\) is necessary
and for such \(i\) the chance is \(p^{2-j}\). The union bound costs
at most
\[
             \sum_{j\ge3}p^{-\lfloor(j-1)/2\rfloor}
                 =2/(p-1).
\]
On every surviving prefix of \(t\le b\) layers the jumps are
strictly below \(s_t=2\lfloor\log_p t\rfloor+2<a\). Thus the
truncation is harmless. The restrictions involving the first \(t\)
layers can be tested modulo \(p^{s_t}\), since a jump at least
\(s_t\) there is already forbidden. Put
\[
 D_t=\sum_{i\le t}g_i,\quad O_t=t-\lfloor t/p\rfloor,\quad
 G_t=D_t-O_t .
\]
There are exactly \(O_t\) jumps of size one. For \(t<p\) we
have \(G_t=0\). For \(t\ge p\), putting \(d=\lfloor\log_p t\rfloor\),
\[
 G_t\le 2\lfloor t/p\rfloor+\sum_{j=3}^{2d+1}(t/p^{j-1}+1)
     \le 2t/p+t/[p(p-1)]+2d-1<t/80.
\]
Here \(2d-1\le t/p\). Similarly \(D_t\le1.008t\) by counting the
second digit only once. These bounds give the stated estimates on
\(h=a-D_b\), and \(h\ge s_b\). For \(b<p\) use \(D_b=b\) and
\(a\ge15\). For \(b\ge p\) use \(s_b\le b/50\) and
\(b\le0.51a+3\).

### Summing the Fourier mass down to the lowest conductor

Use the [eight disjoint mixed Taylor templates](ERDOS_404_BOUNDARY_AVERAGING.md#two-taylor-labels-on-an-ordinary-layer)
in every layer, paired as \(0,1\), \(2,3\), \(4,5\), \(6,7\).
For a given pair, use independent uniform witnesses for the labels
at zero, fixed across the starts. Each template has uniform scalar
residue modulo \(p^2\) at every layer start divisible by \(p\).
We use the actual weights, including on layers ending at larger jumps.

For the resulting law modulo \(p^a\), let \(Z_\ell\) sum its absolute
Fourier coefficients of exact conductor \(p^\ell\), with the Fourier
transform of a probability law equal to one at zero. Put
\(t=\min(\ell,b)\). Sites after these \(t\) layers, if any, are
invisible at this conductor. Condition on \(A\bmod p^{s_t}\),
retaining only the prefix restrictions just proved. The remaining
digits of \(A\) are uniform. We can drop later restrictions when
upper bounding a nonnegative expectation.

Strip layers starting on the left. At remaining precision \(c\)
a jump of size one costs at most \(1/p\) in the sum over frequency
lifts averaged over the next start digit if \(c>s_t\). For
\(2\le c\le s_t\) it costs at most one. These are precisely the
[ordinary-layer transfer bounds](ERDOS_404_BOUNDARY_AVERAGING.md#removing-a-layer-while-averaging-over-a-boundary-digit).
The current start is \(A+(i-1)p\), so its top variable digit
runs through a full period as required. At a jump \(g_i>1\) use
the bound \(p^{g_i}\) for the number of lifts, ignoring the
amplitudes. The suffix sees the numerator multiplied by the unit
part of the removed factorial quotient, reduced modulo
\(p^{c-g_i}\). Its normalized weights need only the start to
this reduced precision. If \(c\le g_i\), stop, bounding the
number of remaining numerators by \(p^{g_i}\). A layer reached
with \(c=1,2\) actually has zero amplitude by the scalar labels.

For \(\ell\le D_b\) the conductor dies in the prefix. If \(t<p\)
the shell vanishes exactly. Otherwise at least
\(\ell-s_t-G_t\) ordinary steps receive the averaged saving,
since the nonordinary steps can consume at most \(G_t\) digits.
Hence the expected contribution, with failed placements counted
as zero, is at most
\[
               p^{s_t+2G_t-\ell}\le p^{-0.95\ell}.
\]
This handles low shells without reserving any smaller cover. For
\(\ell>D_b\) the final numerator count is at most \(p^{\ell-D_b}\).
At least \(\min(D_b,\ell-s_b)-G_b\) ordinary steps save \(1/p\).
Thus the conditional mean of that shell is at most
\[
 p^{\max(s_b,\ell-D_b)+2G_b-D_b}
          \le p^{a-2O_b}.
\]
The case distinction is known at the conditioning precision.
For \(\ell\le b\) only the first case is possible, and for
\(\ell>b\) the fixed residue determines all of \(D_b\).

The expected nonconstant mass on surviving placements for one pair
is therefore at most
\[
 \sum_{\ell\ge p}p^{-0.95\ell}+a p^{a-2O_b}<1/1000.
\]
Indeed \(2O_b\ge2(1-1/p)(0.51a+1)>1.016a+1.99\), and
\(a p^{-0.016a}\) decreases for \(a\ge15\). By Markov and the union
bound, the cost of requiring mass below one for all four pairs is
at most \(4/1000\). Fourier inversion then gives positive probability
at every output of every pair.

On the actual grid each residue occurs at most twice its uniform
share since \(U\ge p^a\). The loss is at most
\(2(2/(p-1)+4/1000)\), plus at most \(B/U<1/1000\) for \(C\ge N\).
This proves the claim. In particular the coverage assertion is
about the start of an earlier block, whose position can move even
when the terminal boundary cannot.

## Many different matched requests in every projected class

**Theorem (Simultaneous projected coverage and distinct predecessor requests).**
Keep the preceding notation. Assume that for \(18\le j<r\) every
positive multiple \(Y\) of \(p^j\) has a \(p\)-aligned cover of
width at most \(U_j\). This means that in units of its starting
factorial \(Z!\) it covers through precision
\(J(Y-1)-J(Z)+j\). Use the established covers through
[depth sixteen](ERDOS_404_DEPTH16_UNIFORM.md) and
[depth seventeen](ERDOS_404_DEPTH17_UNIFORM.md) for the smaller \(j\).
In particular the hypotheses at \(r=18\) use just the finite base.

Put
\[
 m=p^2\left\lfloor p^{-2}\sqrt{U/(64pr)}\right\rfloor,\quad
 X=A-m,\quad F=J(N-1)-J(C)+r .
\]
For at least a fifth of the original grid, \(U/4\le W\le3U/4\),
\([X,N)\) fits the cap, and the following hold simultaneously.

1. The suffix \([C,N)\) covers modulo \(p^{F-1}\) in units of
   \(C!\) using one previous terminal cover.
2. For every full target \(T\) in \(X!\) units and every
   \(x\bmod p^h\), masks before \(C\) give at least \(2^{0.91m}\)
   **distinct requests modulo \(p^{F-1}\)** reducing to \(x\).
   Each is the reduction of an actual full request modulo \(p^F\)
   and has a compatible predecessor witness.
3. In every projected class the requests contain a translate of
   the same injective sum of two independent sets of earlier
   shifts, of product size greater than \(2^{0.84m}\). Each set
   has size greater than \(2^{0.42m}\). These shifts preserve the
   projection and use separate physical sites.

The choice of cut may depend on \(N\) but works for all \(T\).
The number of requests in item 2 is a lower bound **within**
each class, in addition to having all \(p^h\) classes.

### Placement and site accounting

There is ample room even at the first new depth. For \(r\ge18\),
\(U\ge p^{0.8r}\), \(m<U/1000\), \(m>10^4pr\), and
\(U_{r-1}<U/100\). For the first inequality use
\(p^{0.2r}>2r^4\) at eighteen and the increasing ratio thereafter.
The next two follow by substitution, allowing \(p^2\) for rounding
down. For the last inequality use \(U_{17}=17p\) at eighteen,
and \(2(r/(r-1))^4/p<1/100\) thereafter. In particular
\(L=m+B<2m\).

Mark \([Y-U_j,Y)\) for every \(N-U<Y<N\) of exact depth
\(j\ge2\). These depths equal \(v_p(N-Y)<r\), even when
\(p^{r+1}\mid N\). We have
\[
 \rho=\sum_{j\ge2}U_j/p^j
 \le (2p-1)/(p-1)^2+1/(3\cdot17^3)<0.008 .
\]
There are at most \(U/p^j\) such endpoints of depth \(j\), so
the total marked length is at most \(\rho U\).

Keep \(W\) in the middle half of the grid. Require \(X,A,C\)
to lie in the interior of no marked window. At depth two this
holds automatically. Indeed \(X,A\) are multiples of \(p^2\)
and \(b\not\equiv-1\bmod p\) prevents a crossing at \(C\).
At depths \(j\ge3\), each window forbids at most
\(U_j/p^2+1\) placements for a specified cut. The loss per cut,
as a fraction of the full grid, is at most
\(\sum_{j\ge3}(U_j/p^j+p^{2-j})<0.005\).
Also require that at most \(0.04m\) sites in \([X,A)\) are
marked. Any one marked site lies in at most \(m/p^2\) such
intervals on the grid, so this costs at most
\(\rho/0.04<0.2\). Together with the projected-cover exclusions
these losses leave more than \(0.23\) of the grid.

On \([X,A)\) use the marked layers and the nine ordinary anchors
in every other layer. They cover modulo \(p^e\), \(e=J(A)-J(X)\).
To see this, induct on endpoints on the \(p\)-grid. At an ordinary
step use the nine sites or the entire marked layer. At a larger
step first cover to the start of its smaller window, which lies
at or after \(X\) by safety, then use that window. Overlaps among
marks do not demand simultaneous witnesses. There are at least
\((1-0.04-9/p)m>0.924m\) free bits. The same induction starting
at \(C\) pays through the start of the depth-\((r-1)\) window
ending at \(N\), which fits since \(W-B>U_{r-1}\). At the final
step use that window, invoking divisibility by \(p^{r-1}\).
This proves item 1.

### Keeping the carries distinct

Use the [two-width resultant argument](ERDOS_404_RESULTANT_BRIDGE.md#completing-the-masks-without-collisions)
at the fixed boundary \(N\). Put \(g=\lfloor U/(5p)\rfloor\).
A collision of any two masks on \([X,C)\) modulo \(p^g\) in
\(X!\) units gives a nonzero polynomial
\[
       Q_W(Z)=\sum_{i<L}\epsilon_i\prod_{k=1}^i(Z-W-m+k),
        \qquad \epsilon_i\in\{-1,0,1\},\qquad p^g\mid Q_W(N).
\]
Its leading coefficient is a unit up to sign, in fact \(1\) or
\(-1\). Every complex root lies within distance two of a centre
\(W+m-k\), since otherwise the last term strictly dominates all
preceding terms. Two colliding placements separated by more than
\(L+4\) therefore give polynomials with no common root. Their
nonzero integer resultant is divisible by \(p^g\) by the integral
Bézout identity. Evaluating one polynomial at the roots of the
other gives the incompatible bound
\[
 |\operatorname{Res}|\le (2(2U)^L)^L<p^g .
\]
Indeed \(2U<p^r\) and \(L+rL^2<g\) by \(L<2m\) and the definition
of \(m\). Thus **all** colliding placements lie in an interval
of length at most \(L+4\). Removing them costs less than \(0.01\)
of the grid. This leaves more than the claimed fifth.

For a fixed free assignment in \([X,A)\), use the reserved sites
there to pay \(T\bmod p^e\). Divide the remaining request by
\(A!/X!\). Use the short cover to request the specified \(x\) at
\(C\). Writing \(V\) for the entire earlier sum in \(X!\) units,
the full request is
\[
                   y=(T-V)/(C!/X!)\pmod{p^F}.
\]
Division here and above removes the known power of \(p\) and
inverts the unit at the remaining precision. If two such requests
agreed modulo \(p^{F-1}\), their earlier sums would agree through
precision
\[
         e+D+F-1=J(W+m-1)+r-1\ge g ,
\]
where the equality uses \(W+m<p^r\) and the inequality counts
multiples of \(p\). This contradicts the removal of collision
placements whenever the free assignments differ. Item 2 follows.

For item 3 split the free sites into two sets as equally as possible.
In each take a largest class of sums modulo \(p^{e+a}\) in \(X!\)
units. Since \(e\le m/(p-1)+r\) by counting multiples in a
length-\(m\) interval with all valuations below \(r\), each class
has size at least
\[
             2^{0.462m-1}p^{-(e+a)}>2^{0.42m}.
\]
Fix a reference mask in each. For any \(T,x\) pay the reference
pair once with the reserved sites and short cover. Replacing the
references by any pair in these classes preserves both payments
through the projection. The negative differences divided by
\(C!/X!\) are the two fixed shift sets. Distinctness follows by
the same resultant argument. The witnesses after \(C\) may be
chosen separately for each resulting request.

## What one failed lift would force

**Corollary (A necessary pattern of holes at a first failed depth).**
In the preceding setting let \(\mathcal S_C\) be the actual
terminal support modulo \(p^F\) and put
\[
 E_h(C)=\{x\bmod p^h:\ \exists y\equiv x\bmod p^h,\
                                     y\notin\mathcal S_C\}.
\]
If one target in the chosen whole window fails, then
\(E_h(C)=\mathbb Z/p^h\mathbb Z\). Moreover, above **each** \(x\)
there must be at least \(2^{0.91m}\) distinct labels modulo
\(p^{F-1}\) missing a last digit. The omitted full requests must
include the translated sumsets of item 3. For a failure of all
allowed windows this must hold at every surviving cut.

Indeed every earlier mask used in item 2 leaves a full request
outside \(\mathcal S_C\) or the target would be represented.
All the masks are compatible with the suffix and the coarse
requests are distinct. The same argument applies after reduction
of the projection to any \(1\le h'\le h\), giving at least
\(p^{h-h'}2^{0.91m}\) defective predecessor labels **per** residue
modulo \(p^{h'}\). In particular a single residue modulo 257 with
fewer defects suffices. For a count of projected rows alone,
even one complete row in any of these projections suffices.

Ruling out this pattern at one surviving cut per prescribed
boundary, for all \(r\ge18\) under the earlier hypotheses, would
prove the all-divisible induction. The [anchored construction](ERDOS_404_DEPTH17_UNIFORM.md)
and [compactness argument](ERDOS_404_FACTORIAL_SUMS.md) would then
give \(f(1,257)=\infty\). The estimates above do not bound how many
of these **specific requests** can be omitted by the full suffix.

## The fixed terminal lists have every first row exceptional

**Proposition (A uniform bucket obstruction to one-digit repair of the old lists).**
Use the [two raw terminal lists](ERDOS_404_DEPTH17_UNIFORM.md#two-terminal-pools-with-a-shared-guard)
from layers one and two, including zero keys. For every
\(r\ge18\), every \(p^r\)-divisible boundary and **any** fixed
three-digit guard, all \(257\) possible next digits have a
missing higher lift. This conclusion still holds on discarding
any subcollection of pairs. At the zero guard the original
nonzero-key pairs alone cover the four digits following the
guard at every such boundary.

Indeed, in units of \(p^{10}(N-p)!\) write the summands
as \(L,R\) in the notation of the depth-seventeen calculation.
Modulo \(p^4\) their sum is exactly \(L+R\), since the
boundary-dependent part already vanishes at this precision.
For a guard \(c\bmod p^3\) and a first digit \(x\bmod p\)
the bucket is \(t=c+p^3x\bmod p^4\). Let \(l(z),s(z)\)
count the two lists separately modulo \(p^4\), retaining
multiplicities. At every \(t\), Cauchy–Schwarz bounds the
number of available pairs by
\[
  \sum_z l(z)s(t-z)\le
      \sqrt{\sum_z l(z)^2\sum_z s(z)^2}.
\]
The [exact counter](verify_erdos404_depth17_projection.cpp)
gives the following integers.

| Layer | Records | Ordered collisions modulo \(p^4\) |
|---|---:|---:|
| 1 | 4,141,390,730 | 10,144,038,936 |
| 2 | 668,550,612 | 771,000,738 |

The integer upper bound is \(2\,796\,616\,081\). The bucket
needs \(p^{r-14}\ge p^4=4\,362\,470\,401\) different outputs.
In particular at least \(1\,565\,854\,320\) outputs are missing
per first digit at eighteen. At guard zero the four preceding
digits after the guard are covered by the depth-seventeen
calculation with \(N/p^{17}=0\bmod p\). Its sole exceptional
parameter was \(231\). Thus even a catalogue covering the
predecessor precision can have all first rows defective.

Here the comparison is made separately at **each fixed guard**.
Changing the guard in response to a request, using the higher
digits of the earlier carry, or enlarging the terminal support
could still repair a target. Nothing in this count rules out a
full lift at eighteen. In particular these lists are a restricted
terminal payment, distinct from the unrestricted suffix at the
movable cut.

### Replay of the bucket obstruction

With GCC 13.3.0 on little-endian Linux, generate the two streams
as in the [depth-seventeen replay](ERDOS_404_DEPTH17_UNIFORM.md#last-two-layers).
Check both hashes against that replay. No repacking or GPU step
is needed for the collision counts.

~~~bash
set -eu
src=research/factorial
d=$(mktemp -d)
export OMP_NUM_THREADS=12 OMP_STACKSIZE=6M
g++ -O3 -march=native -std=c++20 -Wall -Wextra -fopenmp \
  "$src/generate_erdos404_depth17_terminal.cpp" -o "$d/gen"
for j in 2 1; do "$d/gen" "$j" "$d/z$j"; done
sha256sum "$d/z1" "$d/z2"
g++ -O3 -march=native -std=c++20 -Wall -Wextra \
  "$src/verify_erdos404_depth17_projection.cpp" -o "$d/proj"
"$d/proj" "$d/z1" "$d/z2"
~~~

The counter strips the slope bit before reduction, validates the
layer-two slopes and fails on a byte-count overflow, truncation or
extra records. The collision sums fit in 64 bits since they are at
most 255 times the list length. The product and the square-root
comparisons use unsigned 128-bit integers.
